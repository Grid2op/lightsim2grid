# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Disconnecting an element opens its breakers, and its substation follows its switches: a bus without
busbar section left with one feeder is no bus any more, and that feeder is disconnected too. The rows
of a batch, which keep the buses of the base grid, have to do the same (step 5 of
docs/dev_notes/detailed_topology.md)."""

import unittest

import numpy as np

from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP
from lightsim2grid.elements import SwitchKind, TerminalKind, TopologyKind, VoltageRegulatorState
from lightsim2grid.lightsim2grid_cpp import ElementType, LimitViolationType, TopoAction
from lightsim2grid.network import LSGrid
from lightsim2grid.scenarioSweep import ScenarioSweepCPP
from lightsim2grid.tests._slack_helpers import join_slack_gen

TOL = 1e-10
COUPLER = 15  # of substation 3
TRIPS = {"load_ids": lambda grid, el_id: grid.deactivate_load(el_id),
         "gen_ids": lambda grid, el_id: grid.deactivate_gen(el_id),
         "branch_ids": lambda grid, el_id: grid.deactivate_powerline(el_id) if el_id < 6 else grid.deactivate_trafo(el_id - 6),
         "shunt_ids": lambda grid, el_id: grid.deactivate_shunt(el_id),
         "hvdc_ids": lambda grid, el_id: grid.deactivate_dcline(el_id),
         "branch_ids_side1": lambda grid, el_id: grid.deactivate_powerline_side1(el_id),
         "branch_ids_side2": lambda grid, el_id: grid.deactivate_powerline_side2(el_id)}


def make_grid(more=False, bare_load=False):
    """Five substations and six lines, a breaker per feeder but where said:

    - 0: one section, a generator, lines 0, 1 and 5
    - 1: no section, lines 0 and 2
    - 2: one section, a generator, a load, lines 1, 2, 3 and 4
    - 3: sections A (line 3) and B (line 5), a closed coupler, and load 1 between two breakers, one per section
    - 4: no section, line 4, load 2 and load 3

    `more`: in substation 4 a shunt, a storage unit, a static generator and a static var compensator,
    and a sixth one without section, a transformer from substation 2 and an HVDC line from substation 0

    `bare_load`: load 3 is on section B of substation 3, behind a disconnector and no breaker
    """
    load_sub = np.array([2, 3, 4, 3 if bare_load else 4], dtype=np.int32)
    nb_sub = 6 if more else 5
    grid = LSGrid()
    grid.set_sn_mva(100.)
    grid.set_init_vm_pu(1.0)
    grid.init_bus(nb_sub, 2, np.full(2 * nb_sub, 138.), 0, 0)
    ids = lambda *vals: np.array(vals, dtype=np.int32)  # noqa: E731
    from_, to_ = ids(0, 0, 1, 2, 2, 0), ids(1, 2, 2, 3, 4, 3)
    grid.init_powerlines(np.full(6, 0.01), np.array([0.1, 0.12, 0.09, 0.1, 0.11, 0.2]),
                         np.full(6, 0.06j), from_, to_)
    grid.init_loads(np.array([50., 30., 6., 4.]), np.array([10., 8., 2., 1.]), load_sub)
    grid.init_generators_full(np.array([20., 25.]), np.array([1.02, 1.01]), np.array([0., 5.]), [True, True],
                              np.array([-1000., -1000.]), np.array([1000., 1000.]), ids(0, 2))
    join_slack_gen(grid, 0, 1.)
    grid.set_load_to_subid(load_sub)
    grid.set_gen_to_subid(ids(0, 2))
    grid.set_line_to_sub1_id(from_)
    grid.set_line_to_sub2_id(to_)
    # (substation, node 1, node 2) of each breaker
    breakers = [(0, 0, 1), (0, 0, 2), (0, 0, 3), (0, 0, 4),
                (1, 0, 1), (1, 0, 2),
                (2, 0, 1), (2, 0, 2), (2, 0, 3), (2, 0, 4), (2, 0, 5), (2, 0, 6),
                (3, 0, 2), (3, 2, 1), (3, 0, 3), (3, 0, 1), (3, 1, 4),
                (4, 0, 1), (4, 0, 2), (4, 0, 3)]
    nb_nodes = [5, 3, 7, 5, 4]
    if more:
        four = ids(4)
        grid.init_shunt(np.array([0.]), np.array([-7.]), four)
        grid.init_storages(np.array([3.]), np.array([1.]), four)
        grid.init_sgens(np.array([4.]), np.array([1.]), *[np.array([lim]) for lim in (0., 50., -50., 50.)], four)
        grid.init_svcs([1], np.array([1.01]), np.array([0.]), np.array([0.]), np.array([-10.]), np.array([10.]), four)
        grid.init_trafo(np.array([0.01]), np.array([0.1]), np.zeros(1, dtype=complex), np.array([1.]), np.array([0.]),
                        [True], ids(2), ids(5), False)
        grid.init_dclines(ids(0), ids(5), np.array([8.]), np.zeros(1), np.zeros(1), np.array([1.02]), np.array([1.01]),
                          np.full(1, -100.), np.full(1, 100.), np.full(1, -100.), np.full(1, 100.))
        for setter in (grid.set_shunt_to_subid, grid.set_storage_to_subid, grid.set_sgen_to_subid, grid.set_svc_to_subid):
            setter(four)
        grid.set_trafo_to_sub1_id(ids(2))
        grid.set_trafo_to_sub2_id(ids(5))
        grid.set_dcline_to_sub1_id(ids(0))
        grid.set_dcline_to_sub2_id(ids(5))
        nb_nodes = [6, 3, 8, 5, 8, 3]
        breakers += [(0, 0, 5), (2, 0, 7), *[(4, 0, node) for node in range(4, 8)], (5, 0, 1), (5, 0, 2)]
        breakers.sort(key=lambda breaker: breaker[0])
    if bare_load:
        breakers.remove((4, 0, 3))
        breakers.insert(breakers.index((4, 0, 1)), (3, 1, 5))
        nb_nodes[3] += 1
    kinds = [int(SwitchKind.DISCONNECTOR if breaker == (3, 1, 5) else SwitchKind.BREAKER) for breaker in breakers]
    nb = len(breakers)
    grid.init_detailed_topology(ids(*nb_nodes), ids(0, 2, 3, 3), ids(0, 0, 0, 1),
                                ids(*[b[0] for b in breakers]), ids(*[b[1] for b in breakers]), ids(*[b[2] for b in breakers]),
                                kinds, [False] * nb, [True] * nb)
    grid.set_gen_to_node_id(ids(1, 1))
    grid.set_load_to_node_id(ids(2, 2, 2, 5 if bare_load else 3))
    grid.set_line_to_node1_id(ids(2, 3, 2, 5, 6, 4))
    grid.set_line_to_node2_id(ids(1, 3, 4, 3, 1, 4))
    if more:
        for node, setter in enumerate((grid.set_shunt_to_node_id, grid.set_storage_to_node_id, grid.set_sgen_to_node_id,
                                       grid.set_svc_to_node_id)):
            setter(ids(4 + node))
        grid.set_trafo_to_node1_id(ids(7))
        grid.set_trafo_to_node2_id(ids(1))
        grid.set_dcline_to_node1_id(ids(5))
        grid.set_dcline_to_node2_id(ids(2))
    grid.project_switches()
    return grid


class _Base(unittest.TestCase):
    def setUp(self):
        self.grid = make_grid()
        self.V0 = np.ones(self.grid.total_bus(), dtype=complex)

    def one_off(self, contingency, action=None):
        grid = self.grid.copy()
        for kind, el_ids in contingency.items():
            for el_id in el_ids:
                TRIPS[kind](grid, el_id)
        if action is not None:
            action.apply_to_gridmodel(grid)
        V = grid.ac_pf(1. * self.V0, 30, TOL)
        self.assertGreater(len(V), 0, "the one-off solve diverged")
        return grid, V

    def analysis(self, contingencies, algo=None, fallback=False, nb_thread=1, max_iter=30):
        ca = ContingencyAnalysisCPP(self.grid, True)
        if algo is not None:
            ca.change_algorithm(algo)
        ca.nb_thread = nb_thread
        ca.batch_unsupported_fallback = fallback
        ca.compute_gen_results = True
        for contingency in contingencies:
            ca.add_contingency(**contingency)
        ca.compute(1. * self.V0, max_iter, TOL)
        return ca

    def sweep(self, contingencies, actions=None, algo=None):
        sweep = ScenarioSweepCPP(self.grid)
        if algo is not None:
            sweep.change_algorithm(algo)
        sweep.compute_gen_results = True
        masks = [("branch_ids", sweep.set_contingency_lines, 6), ("load_ids", sweep.set_contingency_loads, 4),
                 ("gen_ids", sweep.set_contingency_gens, 2)]
        if any("hvdc_ids" in contingency for contingency in contingencies):
            masks.append(("hvdc_ids", sweep.set_contingency_hvdcs, 1))
        for kind, setter, nb_el in masks:
            mask = np.zeros((len(contingencies), nb_el), dtype=bool)
            for row, contingency in enumerate(contingencies):
                mask[row, [el_id for el_id in contingency.get(kind, []) if el_id < nb_el]] = True
            setter(mask)
        if any(6 in contingency.get("branch_ids", []) for contingency in contingencies):
            sweep.set_contingency_trafos(np.array([[6 in contingency.get("branch_ids", [])] for contingency in contingencies]))
        if actions is not None:
            sweep.set_topo_actions(actions)
        sweep.compute(1. * self.V0, 30, TOL)
        return sweep

    def check_row(self, batch, row, grid, V, msg=""):
        """every element, on its bus: the row keeps the bus numbers of the base grid"""
        self.assertEqual(batch.get_batch_unsupported_reasons()[row], "", msg)
        self.assertTrue(batch.converged_mask()[row], f"{msg} did not converge")
        V_row = np.asarray(batch.get_voltages())[row]
        base = self.grid
        ends = [(el, ref) for one, other in ((base.get_loads(), grid.get_loads()), (base.get_generators(), grid.get_generators()))
                for ref, el in zip(one, other)]
        for el, ref in ends:
            if el.connected:
                np.testing.assert_allclose(V_row[ref.bus_id], V[el.bus_id], rtol=0., atol=1e-7, err_msg=msg)
        amps = np.asarray(batch.compute_flows())[row]
        for branch_id, el in enumerate([*grid.get_lines(), *grid.get_trafos()]):
            expected = el.res_a1_ka if el.connected1 and el.connected2 else 0.  # (as the batches have it)
            np.testing.assert_allclose(amps[branch_id], expected, rtol=0., atol=1e-7, err_msg=f"{msg}, branch {branch_id}")
        q = [gen.res_q_mvar for gen in grid.get_generators()]
        np.testing.assert_allclose(np.asarray(batch.get_gen_results())[row, :, 1], q, rtol=0., atol=1e-4, err_msg=msg)

    def check(self, *contingencies, **kwargs):
        for contingency in contingencies:
            self.check_row(self.analysis([contingency], **kwargs), 0, *self.one_off(contingency), str(contingency))
        rows = [{}, *contingencies, {}]
        sweep = self.sweep(rows, **kwargs)
        for row, contingency in enumerate(rows):
            self.check_row(sweep, row, *self.one_off(contingency), f"sweep, {contingency}")

    def refused(self, contingency, reason):
        ca = self.analysis([contingency])
        self.assertIn(reason, ca.get_batch_unsupported_reasons()[0])
        self.assertIn(LimitViolationType.BATCH_UNSUPPORTED, [v.violation_type for v in ca.get_violations()[0]])
        sweep = self.sweep([{}, contingency])
        self.assertIn(reason, sweep.get_batch_unsupported_reasons()[1])
        self.assertEqual(list(sweep.converged_mask()), [True, False])


class TestLoneFeeder(_Base):
    def test_the_one_off_solve(self):
        """what the rows are compared with: the feeder left alone goes"""
        grid, _ = self.one_off({"branch_ids": [0]})
        self.assertEqual([line.connected_global for line in grid.get_lines()], [False, True, False, True, True, True])
        self.assertEqual(grid.get_substation_topology_kind(1), TopologyKind.NODE_BREAKER)

    def test_line_alone(self):
        self.check({"branch_ids": [0]}, {"branch_ids": [2]}, {"branch_ids": [1]}, {"branch_ids": [0, 2]},
                   {"branch_ids": [0, 5]}, {"branch_ids": [0], "load_ids": [0]})

    def test_loads_without_a_line(self):
        """two loads and no line are no bus either: they go, nothing is islanded"""
        self.check({"branch_ids": [4]}, {"load_ids": [2]}, {"load_ids": [2, 3]}, {"branch_ids": [4], "load_ids": [2]})
        self.assertFalse(self.one_off({"branch_ids": [4]})[0].get_loads()[3].connected)
        self.assertFalse(self.one_off({"load_ids": [2, 3]})[0].get_lines()[4].connected_global)

    def test_every_kind_of_element(self):
        """all that a bus without section holds, once its line is gone; a transformer"""
        self.grid = make_grid(more=True)
        self.V0 = np.ones(self.grid.total_bus(), dtype=complex)
        grid, _ = self.one_off({"branch_ids": [4]})
        for units in (grid.get_shunts(), grid.get_storages(), grid.get_static_generators(), grid.get_svcs()):
            self.assertFalse(units[0].connected)
        self.check({"branch_ids": [4]}, {"hvdc_ids": [0]}, {"branch_ids": [4], "hvdc_ids": [0]}, {"branch_ids": [0]})
        # (an HVDC line keeps the station that still has a bus)
        dcline = self.one_off({"branch_ids": [6]})[0].get_dclines()[0]
        self.assertEqual([dcline.connected1, dcline.connected2], [True, False])
        self.refused({"branch_ids": [6]}, "not its other end")
        ca = self.analysis([{"shunt_ids": [0], "load_ids": [2, 3]}])
        self.check_row(ca, 0, *self.one_off({"shunt_ids": [0], "load_ids": [2, 3]}))

    def test_ends_not_synched(self):
        """one end of a line is opened alone, and the feeder left alone keeps its other end"""
        self.grid.set_synch_status_both_side(False)
        for contingency in ({"branch_ids_side2": [0]}, {"branch_ids_side1": [0]}, {"branch_ids_side1": [2]}, {"branch_ids": [0]}):
            self.check_row(self.analysis([contingency]), 0, *self.one_off(contingency), str(contingency))
        lines = self.one_off({"branch_ids_side2": [0]})[0].get_lines()
        self.assertEqual([lines[0].connected1, lines[0].connected2, lines[2].connected1, lines[2].connected2],
                         [True, False, False, True])
        # (the masks of a ScenarioSweep open both ends)
        reasons = self.sweep([{"branch_ids": [0]}]).get_batch_unsupported_reasons()
        self.assertIn("not its other end", reasons[0])

    def test_one_end_of_synched_ends(self):
        """no switch opens one end alone: the substations leave theirs, and the feeder stays"""
        ca = self.analysis([{"branch_ids_side2": [0]}])
        for sub_id in (0, 1):
            self.grid.set_substation_topology_kind(sub_id, TopologyKind.BUS_BREAKER)
        self.grid.set_synch_status_both_side(False)
        self.check_row(ca, 0, *self.one_off({"branch_ids_side2": [0]}))

    def test_threads(self):
        contingencies = [{"branch_ids": [k]} for k in range(6)]
        ca = self.analysis(contingencies, nb_thread=3)
        for row, contingency in enumerate(contingencies):
            self.check_row(ca, row, *self.one_off(contingency), str(contingency))

    def test_outer_loops(self):
        self.check({"branch_ids": [0]}, {"branch_ids": [4]}, algo="NROuter_SparseLU")

    def test_dc(self):
        ca = ContingencyAnalysisCPP(self.grid, True)
        ca.change_algorithm("DC_SparseLU")
        ca.add_contingency(branch_ids=[0])
        ca.add_contingency(branch_ids=[4])
        ca.compute(1. * self.V0, 30, TOL)
        self.assertEqual(list(ca.converged_mask()), [True, True])
        flows = np.asarray(ca.compute_power_flows())
        for row, line_id in enumerate([0, 4]):
            grid = self.grid.copy()
            grid.deactivate_powerline(line_id)
            self.assertGreater(len(grid.dc_pf(1. * self.V0, 30, TOL)), 0)
            np.testing.assert_allclose(flows[row], [line.res_p1_mw for line in grid.get_lines()], rtol=0., atol=1e-7)

    def test_bus_breaker(self):
        """without its switches, the substation keeps the feeder where it is"""
        self.grid.set_substation_topology_kind(1, TopologyKind.BUS_BREAKER)
        self.check({"branch_ids": [0]})
        self.assertTrue(self.one_off({"branch_ids": [0]})[0].get_lines()[2].connected_global)

    def test_nothing_is_left_behind(self):
        """a second compute, other masks: what the first rows added is gone"""
        sweep = self.sweep([{"branch_ids": [0]}, {"branch_ids": [4]}, {}])
        for kinds in ([{}, {"branch_ids": [2]}, {"branch_ids": [1]}], [{}, {}, {}]):
            mask = np.zeros((3, 6), dtype=bool)
            for row, contingency in enumerate(kinds):
                mask[row, contingency.get("branch_ids", [])] = True
            sweep.set_contingency_lines(mask)
            sweep.compute(1. * self.V0, 30, TOL)
            for row, contingency in enumerate(kinds):
                self.check_row(sweep, row, *self.one_off(contingency), str(contingency))

    def test_masks_of_the_injections(self):
        """the loads are set on their own, after a first compute"""
        sweep = self.sweep([{}, {}])
        sweep.set_contingency_loads(np.array([[False] * 4, [False, False, True, True]]))
        sweep.compute(1. * self.V0, 30, TOL)
        self.check_row(sweep, 1, *self.one_off({"load_ids": [2, 3]}))
        sweep.set_contingency_loads(np.zeros((2, 4), dtype=bool))
        sweep.compute(1. * self.V0, 30, TOL)
        self.check_row(sweep, 1, *self.one_off({}))

    def test_what_the_row_reports(self):
        """the feeder is one of the branches the row disconnects, not one the user registered"""
        ca = self.analysis([{"branch_ids": [0]}])
        self.assertEqual(ca.my_defaults(), [[0]])
        self.assertEqual(ca.is_grid_connected_after_contingency().tolist(), [1])
        sweep = self.sweep([{"branch_ids": [0]}])
        self.assertEqual(list(sweep.get_row_disconnected_branches(0)), [0, 2])

    def test_algorithm_without_masks(self):
        ca = self.analysis([{"branch_ids": [1]}, {"branch_ids": [0]}], algo="GaussSeidel", max_iter=20000)
        self.assertEqual(list(ca.converged_mask()), [False, True])
        self.assertIn("cannot mask", ca.get_batch_unsupported_reasons()[0])
        ca = self.analysis([{"branch_ids": [0]}], algo="GaussSeidel", max_iter=20000, fallback=True)
        grid, V = self.one_off({"branch_ids": [0]})
        self.assertTrue(ca.converged_mask()[0])
        np.testing.assert_allclose(np.asarray(ca.get_voltages())[0, 2], V[2], rtol=0., atol=1e-6)
        # the reason goes with the algorithm
        ca = self.analysis([{"branch_ids": [0]}], algo="GaussSeidel", max_iter=20000)
        ca.change_algorithm("NR_SparseLU")
        ca.compute(1. * self.V0, 30, TOL)
        self.check_row(ca, 0, grid, V)


class TestSplit(_Base):
    def test_an_element_that_holds_two_sections(self):
        """opening the two breakers of load 1 parts the sections once their coupler is open"""
        self.check({"load_ids": [1]})
        self.grid.set_switch_open(COUPLER, True)
        self.check({"branch_ids": [3]}, {"load_ids": [0]})
        self.refused({"load_ids": [1]}, "splits")
        ca = self.analysis([{"load_ids": [1]}], fallback=True)
        self.assertFalse(ca.converged_mask()[0])
        # nor when the refusal was settled before: the connectivity first, or a second compute
        for _ in range(2):
            ca.is_grid_connected_after_contingency()
            ca.compute(1. * self.V0, 30, TOL)
            self.assertFalse(ca.converged_mask()[0])
            self.assertIn("splits", ca.get_batch_unsupported_reasons()[0])
        # the same with the masks
        sweep = self.sweep([{"load_ids": [1]}])
        for _ in range(2):
            self.assertFalse(sweep.converged_mask()[0])
            sweep.compute(1. * self.V0, 30, TOL)


class TestRegulated(_Base):
    def test_on_the_feeder_left_alone(self):
        """its voltage control is suspended, as if the row had tripped it"""
        self.grid.set_gen_regulated_element(1, TerminalKind.LINE_SIDE_1, 2, 1.0)
        self.check({"branch_ids": [0]}, {"branch_ids": [2]}, {"branch_ids": [1]})
        self.assertEqual(self.one_off({"branch_ids": [0]})[0].get_generators()[1].voltage_regulator_state,
                         VoltageRegulatorState.SUSPENDED)


class TestActions(_Base):
    """the contingency, then the action"""
    def action(self, **kwargs):
        act = TopoAction()
        for kind, entries in kwargs.items():
            for args in entries:
                getattr(act, kind)(*args)
        act.check_validity(self.grid)
        return act

    def check_actions(self, *rows):
        sweep = self.sweep([cont for cont, _ in rows], [act for _, act in rows])
        for row, (contingency, action) in enumerate(rows):
            self.check_row(sweep, row, *self.one_off(contingency, action), f"row {row}")

    def test_disconnection(self):
        off = self.action(set_line_status=[(0, -1)])
        self.check_actions(({}, off), ({"branch_ids": [4]}, off), ({"branch_ids": [2]}, off), ({}, self.action()))

    def test_the_action_takes_the_substation_off_its_switches(self):
        """its buses stay as the contingency, played first, left them: split"""
        self.grid = make_grid(bare_load=True)
        self.grid.set_switch_open(COUPLER, True)
        off = self.action(add_element=[(ElementType.load, 3, -1)])
        lines = self.one_off({"load_ids": [1]}, off)[0].get_lines()
        self.assertNotEqual(lines[3].bus2_id, lines[5].bus2_id)
        sweep = self.sweep([{"load_ids": [1]}, {}, {"branch_ids": [0]}], [off] * 3)
        self.assertIn("splits", sweep.get_batch_unsupported_reasons()[0])
        self.check_row(sweep, 1, *self.one_off({}, off))
        self.check_row(sweep, 2, *self.one_off({"branch_ids": [0]}, off))

    def test_reconnection(self):
        """closing the breakers of line 0 brings line 2 back, which the action does not say"""
        self.grid.deactivate_powerline(0)
        back = self.action(set_line_status=[(0, 1)])
        self.assertTrue(self.one_off({}, back)[0].get_lines()[2].connected_global)
        sweep = self.sweep([{}, {}], [back, self.action()])
        self.assertIn("connect LINE_SIDE_1 2 too", sweep.get_batch_unsupported_reasons()[0])
        self.check_row(sweep, 1, *self.one_off({}))


if __name__ == "__main__":
    unittest.main()
