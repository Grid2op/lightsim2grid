# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The rows of a batch that act on the units regulating a voltage: each is what a one-off solve of the
same grid gives."""

import unittest
import warnings

import numpy as np
import pandapower as pp
import pandapower.networks as pn

from lightsim2grid.algorithm import AlgorithmType, ReactiveLimits, ShuntVoltageControl, TransformerVoltageControl
from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP
from lightsim2grid.elements import TerminalKind
from lightsim2grid.lightsim2grid_cpp import ElementType, LimitViolationType, TopoAction
from lightsim2grid.network import init_from_pandapower, init_from_pypowsybl
from lightsim2grid.scenarioSweep import ScenarioSweepCPP

try:
    import pypowsybl  # noqa: F401
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False

N_SUB = 14
OUTER = "NROuter_SparseLU"
TOL = 1e-10
# the elements of each keyword of add_contingency, and what disconnects one
TRIPS = {"load_ids": lambda grid, el_id: grid.deactivate_load(el_id),
         "gen_ids": lambda grid, el_id: grid.deactivate_gen(el_id),
         "storage_ids": lambda grid, el_id: grid.deactivate_storage(el_id),
         "svc_ids": lambda grid, el_id: grid.deactivate_svc(el_id),
         "shunt_ids": lambda grid, el_id: grid.deactivate_shunt(el_id),
         "branch_ids": lambda grid, el_id: (grid.deactivate_powerline(el_id) if el_id < len(grid.get_lines()) else
                                            grid.deactivate_trafo(el_id - len(grid.get_lines())))}


class _Base(unittest.TestCase):
    """IEEE 14, two busbars per substation, every generator with a reactive set-point of its own
    (what a suspended one injects)"""
    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            net = pn.case14()
            for _ in range(N_SUB):
                pp.create_bus(net, vn_kv=net.bus["vn_kv"].iloc[len(net.bus) - N_SUB], in_service=False)
            # a storage unit on a bus without generator
            pp.create_storage(net, 11, p_mw=3., max_e_mwh=10., q_mvar=-2.)
            net.gen["min_q_mvar"] = -60.
            net.gen["max_q_mvar"] = 60.
            self.grid = init_from_pandapower(net, n_sub=N_SUB, n_busbar_per_sub=2)
        self.V0 = np.ones(self.grid.total_bus(), dtype=complex)
        self.gens = [gen.id for gen in self.grid.get_generators() if not gen.is_slack]
        for k, gen_id in enumerate(self.gens):
            self.grid.change_q_gen(gen_id, 4. + 3. * k)
        gen_buses = {gen.bus_id for gen in self.grid.get_generators()}
        self.remote_loads = [ld.id for ld in self.grid.get_loads() if ld.bus_id not in gen_buses | {11}]

    def bus_of_load(self, load_id):
        return self.grid.get_loads()[load_id].bus_id

    def regulates(self, gen_id, load_id, target=1.01):
        self.grid.set_gen_regulated_element(gen_id, TerminalKind.LOAD, load_id, target)

    def one_off(self, contingency, masked=False):
        """the grid of a row, solved on its own"""
        grid = self.grid.copy()
        for kind, el_ids in contingency.items():
            for el_id in el_ids:
                TRIPS[kind](grid, el_id)
        if masked:
            grid.consider_only_main_component()
        V = grid.ac_pf(1. * self.V0, 30, TOL)
        self.assertGreater(len(V), 0, "the one-off solve diverged")
        return grid, V

    def analysis(self, contingencies, masked=False, algo=None, nb_thread=1):
        ca = ContingencyAnalysisCPP(self.grid, True)
        if algo is not None:
            ca.change_algorithm(algo)
        ca.nb_thread = nb_thread
        ca.handle_disconnected_grid = masked
        ca.compute_gen_results = True
        for contingency in contingencies:
            ca.add_contingency(**contingency)
        ca.compute(1. * self.V0, 30, TOL)
        return ca

    def sweep(self, contingencies, algo=None, nb_thread=1):
        sweep = ScenarioSweepCPP(self.grid)
        sweep.nb_thread = nb_thread
        if algo is not None:
            sweep.change_algorithm(algo)
        sweep.compute_gen_results = True
        setters = {"load_ids": (sweep.set_contingency_loads, len(self.grid.get_loads())),
                   "gen_ids": (sweep.set_contingency_gens, len(self.grid.get_generators())),
                   "storage_ids": (sweep.set_contingency_storages, len(self.grid.get_storages())),
                   "shunt_ids": (sweep.set_contingency_shunts, len(self.grid.get_shunts()))}
        nb_line, nb_trafo = len(self.grid.get_lines()), len(self.grid.get_trafos())
        lines = np.zeros((len(contingencies), nb_line), dtype=bool)
        trafos = np.zeros((len(contingencies), nb_trafo), dtype=bool)
        for row, contingency in enumerate(contingencies):
            for el_id in contingency.get("branch_ids", []):
                if el_id < nb_line:
                    lines[row, el_id] = True
                else:
                    trafos[row, el_id - nb_line] = True
        sweep.set_contingency_lines(lines)
        sweep.set_contingency_trafos(trafos)
        for kind, (setter, nb_el) in setters.items():
            mask = np.zeros((len(contingencies), nb_el), dtype=bool)
            for row, contingency in enumerate(contingencies):
                mask[row, contingency.get(kind, [])] = True
            if mask.any():
                setter(mask)
        sweep.compute(1. * self.V0, 30, TOL)
        return sweep

    def check_row(self, batch, row, contingency, masked=False):
        self.assertEqual(batch.get_batch_unsupported_reasons()[row], "")
        self.assertTrue(batch.converged_mask()[row], f"{contingency} diverged")
        grid, V = self.one_off(contingency, masked)
        V_row = np.asarray(batch.get_voltages())[row]
        # (the angle reference of a batch may be another bus)
        turn = V[0] / V_row[0] / abs(V[0] / V_row[0])
        live = np.asarray(grid.get_bus_status(), dtype=bool)
        np.testing.assert_allclose(V_row[live] * turn, V[live], rtol=0., atol=1e-7, err_msg=str(contingency))
        q = [gen.res_q_mvar for gen in grid.get_generators()]
        np.testing.assert_allclose(np.asarray(batch.get_gen_results())[row, :, 1], q, rtol=0., atol=1e-4,
                                   err_msg=str(contingency))
        return grid

    def check(self, *contingencies, **kwargs):
        """each contingency, in a ContingencyAnalysis of its own and in one ScenarioSweep"""
        for contingency in contingencies:
            ca = self.analysis([contingency], **kwargs)
            self.check_row(ca, 0, contingency, kwargs.get("masked", False))
        if kwargs.get("masked", False):
            return
        # (an empty row first and last: nothing is left of the others)
        rows = [{}, *contingencies, {}]
        sweep = self.sweep(rows, kwargs.get("algo"))
        for row, contingency in enumerate(rows):
            self.check_row(sweep, row, contingency)

    def refused(self, contingency, reason, **kwargs):
        ca = self.analysis([contingency], **kwargs)
        self.assertIn(reason, ca.get_batch_unsupported_reasons()[0])
        self.assertFalse(ca.converged_mask()[0])
        self.assertIn(LimitViolationType.BATCH_UNSUPPORTED, [v.violation_type for v in ca.get_violations()[0]])


class TestTappedAndSections(_Base):
    """the tap changers and the shunt sections an outer loop moves"""
    def _grid_of(self, net, loop):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pypowsybl(net, gen_slack_id="B1-G", sort_index=False, buses_for_sub=False)
        self.V0 = np.ones(self.grid.total_bus(), dtype=complex)
        self.grid.change_algorithm(OUTER)
        self.grid.clear_outer_loops()
        self.grid.add_outer_loop(loop)

    def setUp(self):
        if not HAS_PYPOWSYBL:
            self.skipTest("pypowsybl is not installed")

    def test_a_control_another_one_hid(self):
        """a tap changer or a shunt does nothing on a bus a generator regulates. A row that trips the
        generator would have to start it: left out of the batch. It used to be
        solved without."""
        from test_transformer_voltage_control import _net as with_taps
        from test_shunt_voltage_control import _net as with_shunts
        for net, loop in ((with_taps("T5-6-1", 12.6, 0.1), TransformerVoltageControl()),
                          (with_shunts("B6", 12.6), ShuntVoltageControl())):
            with self.subTest(loop=loop.name()):
                self._grid_of(net, loop)
                gen = next(g for g in self.grid.get_generators() if g.name == "B6-G")
                self.refused({"gen_ids": [gen.id]}, "another control held", algo=OUTER)
                self.check_row(self.analysis([{"load_ids": [0]}], algo=OUTER), 0, {"load_ids": [0]})


class TestTrippedUnits(_Base):
    """a row that trips a regulating unit, or one on the bus of a regulating unit"""
    def test_group_at_its_limits(self):
        """ReactiveLimits: a unit held at its limit regulates again once its group needs it. The other
        unit of the group, tripped by the row, used to count as holding it."""
        for gen in self.grid.get_generators():
            self.grid.set_gen_q_limits(gen.id, -15., 15.)
        load = self.remote_loads[2]
        self.regulates(self.gens[0], load, 1.02)
        self.regulates(self.gens[1], load, 1.02)
        self.grid.clear_outer_loops()
        self.grid.add_outer_loop(ReactiveLimits())
        self.grid.change_algorithm(OUTER)
        self.check({"gen_ids": [self.gens[0]]}, algo=OUTER)

    def test_set_point_of_a_tripped_generator(self):
        """modify_gen_v: a generator of a group the row trips has no say in what the group holds"""
        load = self.remote_loads[0]
        for off, on in (self.gens[:2], self.gens[1::-1]):
            self.setUp()
            self.regulates(off, load)
            self.regulates(on, load)
            sweep = ScenarioSweepCPP(self.grid)
            gen_v = np.array([[gen.target_vm_pu for gen in self.grid.get_generators()]])
            gen_v[0, off], gen_v[0, on] = 0.98, 1.03
            mask = np.zeros(gen_v.shape, dtype=bool)
            mask[0, off] = True
            sweep.modify_gen_v(gen_v)
            sweep.set_contingency_gens(mask)
            sweep.compute(1. * self.V0, 30, TOL)
            self.assertTrue(sweep.converged_mask()[0])
            self.assertAlmostEqual(abs(np.asarray(sweep.get_voltages())[0, self.bus_of_load(load)]), 1.03, places=8)

    def test_reactive_power_next_to_a_tripped_storage_unit(self):
        """the generator regulating with it takes the whole of their bus' reactive power"""
        gen = self.grid.get_generators()[self.gens[1]]
        self.grid.change_bus_storage(0, gen.bus_id)
        self.grid.set_storage_q_limits(0, -60., 60.)
        self.grid.change_v_storage(0, gen.target_vm_pu)
        self.grid.set_storage_voltage_regulator_on(0, True)
        self.check({"storage_ids": [0]}, {"load_ids": [0]})

    def test_unit_without_control_on_the_bus_of_a_group(self):
        """it counts in the share its bus takes of the group's reactive power, which the batch keeps
        for every row: one that trips it, or that brings one, was solved with the shares of the others"""
        first, second, third = self.gens[:3]
        self.grid.change_bus_gen(third, self.grid.get_generators()[first].bus_id)
        self.grid.set_gen_voltage_regulator_on(third, False)
        load = self.remote_loads[0]
        self.regulates(first, load)
        self.regulates(second, load)
        self.refused({"gen_ids": [third]}, "cannot change the shares")
        # one bus left in the group: nothing is shared any more
        self.check({"gen_ids": [third, second]}, {"gen_ids": [second]})
        # brought there by an action (from the other busbar of its substation)
        self.setUp()
        own = self.grid.get_generators()[third].bus_id
        line = next(el for el in self.grid.get_lines() if own in (el.bus1_id, el.bus2_id))
        (self.grid.change_bus1_powerline if line.bus1_id == own else self.grid.change_bus2_powerline)(line.id, own + N_SUB)
        self.grid.change_bus_gen(third, own + N_SUB)
        self.grid.set_gen_voltage_regulator_on(third, False)
        self.grid.change_bus_gen(first, own)
        self.regulates(first, load)
        self.regulates(second, load)
        action = TopoAction()
        action.add_element(ElementType.gen, third, 1)
        sweep = ScenarioSweepCPP(self.grid)
        sweep.set_topo_actions([action])
        with self.assertRaisesRegex(RuntimeError, "change the shares of their control group"):
            sweep.compute(1. * self.V0, 30, TOL)


if __name__ == "__main__":
    unittest.main()
