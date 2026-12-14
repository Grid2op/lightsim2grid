# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""GridDelta.to_topo_action: the topology part of a delta as a TopoAction."""

import unittest

import numpy as np

from lightsim2grid.network import GridDelta
from lightsim2grid.scenarioSweep import ScenarioSweepCPP
from _grid_delta_fixture import build_case14_full
from lightsim2grid.tests._slack_helpers import leave_slack_gen


def _topology(grid):
    """the statuses and the (stored) buses of what a TopoAction can touch"""
    res = []
    for container in (grid.get_loads(), grid.get_generators(), grid.get_storages()):
        res.append([el.connected for el in container])
        res.append(list(container.get_bus_id()))
    for container in (grid.get_lines(), grid.get_trafos()):
        res.append([(el.connected_global, el.connected1, el.connected2) for el in container])
        res.append(list(container.get_bus_id_side_1()))
        res.append(list(container.get_bus_id_side_2()))
    return res


def _other_busbar(grid, bus):
    n_sub = grid.get_n_sub()
    return bus % n_sub + ((bus // n_sub + 1) % grid._max_nb_bus_per_sub) * n_sub


def _random_topology(base, rng):
    """moves, disconnections and reconnections of loads, generators, storage units, lines and
    transformers (never one branch end alone)"""
    grid = base.copy()
    for _ in range(int(rng.integers(1, 6))):
        what = int(rng.integers(6))
        if what == 0:
            i = int(rng.integers(len(grid.get_loads())))
            if grid.get_loads()[i].connected:
                grid.change_bus_load(i, _other_busbar(grid, grid.get_loads()[i].bus_id))
        elif what == 1:
            i = int(rng.integers(len(grid.get_loads())))
            if grid.get_loads()[i].connected:
                grid.deactivate_load(i)
            else:
                grid.reactivate_load(i)
        elif what == 2:
            i = int(rng.integers(len(grid.get_lines())))
            if grid.get_lines()[i].connected_global:
                grid.deactivate_powerline(i)
            else:
                grid.reactivate_powerline(i)
        elif what == 3:
            i = int(rng.integers(len(grid.get_lines())))
            el = grid.get_lines()[i]
            if el.connected_global:
                grid.change_bus1_powerline(i, _other_busbar(grid, el.bus1_id))
        elif what == 4:
            i = int(rng.integers(len(grid.get_trafos())))
            if grid.get_trafos()[i].connected_global:
                grid.deactivate_trafo(i)
            else:
                grid.reactivate_trafo(i)
        else:
            grid.deactivate_storage(0) if grid.get_storages()[0].connected else grid.reactivate_storage(0)
    return grid


class TestToTopoAction(unittest.TestCase):
    def test_same_topology_as_apply(self):
        base = build_case14_full()
        nb_checked = 0
        for seed in range(60):
            with self.subTest(seed=seed):
                rng = np.random.default_rng(seed)
                g1 = _random_topology(base, rng)
                g2 = _random_topology(g1, rng)
                delta = GridDelta.from_grids(g1, g2)
                act = delta.to_topo_action(g1)
                grid = g1.copy()
                act.check_validity(grid)
                act.apply_to_gridmodel(grid)
                self.assertEqual(_topology(grid), _topology(delta.apply(g1, copy=True)))
                nb_checked += 1
        self.assertEqual(nb_checked, 60)

    def test_setpoints_not_part_of_it(self):
        g1 = build_case14_full()
        g2 = g1.copy()
        g2.change_p_load(0, 12.)
        act = GridDelta.from_grids(g1, g2).to_topo_action(g1)
        self.assertTrue(act.is_do_nothing())

    def test_scenario_sweep_row(self):
        """a ScenarioSweep row played from it matches a single solve on apply(g1, d)"""
        g1 = build_case14_full()
        # one slack participant: with a distributed slack, a topological row of a sweep
        # currently changes the result of the other rows (a ScenarioSweep matter, not this one)
        leave_slack_gen(g1, 1)
        n_sub = g1.get_n_sub()
        g2s = []
        g = g1.copy()
        g.deactivate_powerline(3)
        g2s.append(g)
        g = g1.copy()
        g.deactivate_trafo(2)
        g2s.append(g)
        g = g1.copy()
        # two loads moved together to the second busbar of their substation, with a line
        load = g.get_loads()[4]
        g.change_bus_load(4, load.bus_id + n_sub)
        line = [el for el in g.get_lines() if el.sub1_id == load.sub_id or el.sub2_id == load.sub_id][0]
        if line.sub1_id == load.sub_id:
            g.change_bus1_powerline(line.id, line.bus1_id + n_sub)
        else:
            g.change_bus2_powerline(line.id, line.bus2_id + n_sub)
        g2s.append(g)
        actions = [GridDelta.from_grids(g1, g2).to_topo_action(g1) for g2 in g2s]

        V0 = np.full(g1.total_bus(), 1.04, dtype=complex)
        sweep = ScenarioSweepCPP(g1)
        nb_load = len(g1.get_loads())
        load_p = np.tile([el.target_p_mw for el in g1.get_loads()], (len(actions), 1))
        sweep.modify_load_p(load_p.reshape(len(actions), nb_load))
        sweep.set_topo_actions(actions)
        sweep.compute(V0.copy(), 30, 1e-8)
        for row, g2 in enumerate(g2s):
            with self.subTest(row=row):
                ref = GridDelta.from_grids(g1, g2).apply(g1, copy=True)
                V_ref = ref.ac_pf(V0.copy(), 30, 1e-8)
                self.assertGreater(V_ref.shape[0], 0)
                self.assertTrue(sweep.converged_mask()[row])
                buses = np.asarray(ref.id_ac_solver_to_me(), dtype=int)
                np.testing.assert_allclose(sweep.get_voltages()[row][buses], V_ref[buses], rtol=1e-7, atol=1e-7)


class TestToTopoActionRefusals(unittest.TestCase):
    def setUp(self):
        self.g1 = build_case14_full()
        self.g2 = self.g1.copy()

    def _refused(self, pattern):
        with self.assertRaisesRegex(ValueError, pattern):
            GridDelta.from_grids(self.g1, self.g2).to_topo_action(self.g1)

    def test_sgen(self):
        self.g2.deactivate_sgen(0)
        self._refused("static generator 0")

    def test_shunt(self):
        self.g2.change_bus_shunt(0, _other_busbar(self.g2, self.g2.get_shunts()[0].bus_id))
        self._refused("shunt 0")

    def test_svc(self):
        self.g2.deactivate_svc(0)
        self._refused("SVC 0")

    def test_dcline(self):
        self.g2.deactivate_dcline(0)
        self._refused("HVDC line 0")

    def test_one_end_alone(self):
        # with synch_status_both_side the other end would follow
        self.g1.set_synch_status_both_side(False)
        self.g2 = self.g1.copy()
        self.g2.deactivate_powerline_side1(2)
        self._refused("line 2 has one end opened alone")

    def test_busbar_of_a_disconnected_element(self):
        self.g1.deactivate_load(1)
        self.g2 = self.g1.copy()
        self.g2.change_bus_load(1, _other_busbar(self.g2, self.g2.get_loads().get_bus_id()[1]))
        self._refused("load 1 changes busbar but is disconnected")

    def test_busbar_of_a_disconnected_branch(self):
        self.g1.deactivate_powerline(0)
        self.g2 = self.g1.copy()
        self.g2.change_bus1_powerline(0, _other_busbar(self.g2, self.g2.get_lines().get_bus_id_side_1()[0]))
        self.g2.deactivate_powerline(0)
        self._refused("line 0 changes busbar but is disconnected")


if __name__ == "__main__":
    unittest.main()
