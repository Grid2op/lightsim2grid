# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""A voltage regulator regulates an element, not a bus: the regulated bus is the one the element is
on, and the control is suspended while it has none (LSGrid.set_gen_regulated_element).

On case14, generator ``GEN`` regulates load ``LOAD`` (another substation, held by nobody else). The
switches and the comparisons with OpenLoadFlow are in test_detailed_topology_pypowsybl and
test_remote_control_disconnected_target."""

import copy
import os
import pickle
import tempfile
import unittest
import warnings

import numpy as np
import pandapower as pp
import pandapower.networks as pn

from lightsim2grid.algorithm import AlgorithmType
from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP
from lightsim2grid.elements import TerminalKind, VoltageRegulatorState
from lightsim2grid.lightEnv import ElementType, TopoAction
from lightsim2grid.lightsim2grid_cpp import LimitViolationType
from lightsim2grid.network import LSGrid, init_from_pandapower
from lightsim2grid.scenarioSweep import ScenarioSweepCPP

ON, OFF, SUSPENDED = VoltageRegulatorState.ON, VoltageRegulatorState.OFF, VoltageRegulatorState.SUSPENDED
N_SUB = 14
TARGET = 1.03


class _Base(unittest.TestCase):
    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            net = pn.case14()
            for _ in range(N_SUB):  # the second busbar of each substation
                pp.create_bus(net, vn_kv=net.bus["vn_kv"].iloc[len(net.bus) - N_SUB], in_service=False)
            self.grid = init_from_pandapower(net, n_sub=N_SUB, n_busbar_per_sub=2)
        # a generator away from the slack, and a load of a bus without generator nor transformer:
        # every line there can be moved
        gen_buses = {gen.bus_id for gen in self.grid.get_generators()}
        self.GEN = next(gen.id for gen in self.grid.get_generators() if not gen.is_slack)
        trafo_buses = {b for tr in self.grid.get_trafos() for b in (tr.bus1_id, tr.bus2_id)}
        self.LOAD = next(ld.id for ld in self.grid.get_loads() if ld.bus_id not in gen_buses | trafo_buses)
        self.LOAD_BUS = self.grid.get_loads()[self.LOAD].bus_id
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.LOAD, self.LOAD, TARGET)
        self.V0 = np.ones(self.grid.total_bus(), dtype=complex)

    def gen(self, grid=None):
        return (self.grid if grid is None else grid).get_generators()[self.GEN]

    def solve(self, grid=None):
        V = (self.grid if grid is None else grid).ac_pf(1. * self.V0, 30, 1e-10)
        self.assertGreater(len(V), 0, "diverged")
        return V

    def line(self):
        """a line of the load's bus, without which the grid still solves"""
        return [el for el in self.grid.get_lines() if self.LOAD_BUS in (el.bus1_id, el.bus2_id)][-1]

    def move_substation(self, grid):
        """everything on the load's bus goes to the other busbar"""
        new_bus = self.LOAD_BUS + N_SUB
        for line in grid.get_lines():
            if line.bus1_id == self.LOAD_BUS:
                grid.change_bus1_powerline(line.id, new_bus)
            if line.bus2_id == self.LOAD_BUS:
                grid.change_bus2_powerline(line.id, new_bus)
        for load in grid.get_loads():
            if load.bus_id == self.LOAD_BUS:
                grid.change_bus_load(load.id, new_bus)
        return new_bus

    def like_turned_off(self, V, grid):
        """a suspended generator is PQ: what its regulator turned off gives"""
        off = grid.copy()
        off.set_gen_voltage_regulator_on(self.GEN, False)
        self.assertEqual(self.gen(off).voltage_regulator_state, OFF)
        np.testing.assert_allclose(V, self.solve(off), atol=1e-9)


class TestFollowsTheElement(_Base):
    def test_it_regulates(self):
        gen = self.gen()
        self.assertEqual((gen.regulated_type, gen.regulated_id, gen.regulated_bus_id), (TerminalKind.LOAD, self.LOAD, self.LOAD_BUS))
        self.assertEqual(gen.voltage_regulator_state, ON)
        self.assertAlmostEqual(abs(self.solve()[self.LOAD_BUS]), TARGET, places=9)

    def test_moved(self):
        V = self.solve()
        new_bus = self.move_substation(self.grid)
        self.assertEqual(self.gen().regulated_bus_id, new_bus)
        V_moved = self.solve()  # warm: what was cached for the old bus is not used again
        self.assertAlmostEqual(abs(V_moved[new_bus]), TARGET, places=9)
        # the same grid, one bus renamed
        V[new_bus], V[self.LOAD_BUS] = V[self.LOAD_BUS], V[new_bus]
        kept = [b for b in range(N_SUB) if b != self.LOAD_BUS] + [new_bus]
        np.testing.assert_allclose(V_moved[kept], V[kept], atol=1e-8)

    def test_separated_from_its_bus(self):
        """the load leaves with one line: its own bus is regulated, no longer the one it was on"""
        line = next(el for el in self.grid.get_lines() if self.LOAD_BUS in (el.bus1_id, el.bus2_id))
        new_bus = self.LOAD_BUS + N_SUB
        self.solve()
        self.grid.change_bus_load(self.LOAD, new_bus)
        (self.grid.change_bus1_powerline if line.bus1_id == self.LOAD_BUS else self.grid.change_bus2_powerline)(line.id, new_bus)
        V = self.solve()
        self.assertAlmostEqual(abs(V[new_bus]), TARGET, places=8)
        self.assertGreater(abs(abs(V[self.LOAD_BUS]) - TARGET), 1e-4)

    def test_disconnected_then_back(self):
        V = self.solve()
        self.grid.deactivate_load(self.LOAD)
        gen = self.gen()
        self.assertEqual((gen.voltage_regulator_state, gen.regulated_bus_id), (SUSPENDED, -1))
        self.assertTrue(gen.voltage_regulator_on)  # still asked for
        self.assertEqual((gen.regulated_type, gen.regulated_id), (TerminalKind.LOAD, self.LOAD))
        self.like_turned_off(self.solve(), self.grid)
        self.grid.reactivate_load(self.LOAD)
        self.assertEqual(self.gen().voltage_regulator_state, ON)
        np.testing.assert_allclose(self.solve(), V, atol=1e-9)

    def test_each_kind_of_branch_end(self):
        line = self.line()
        side_1 = line.bus1_id == self.LOAD_BUS
        kind = TerminalKind.LINE_SIDE_1 if side_1 else TerminalKind.LINE_SIDE_2
        self.solve()
        self.grid.set_gen_regulated_element(self.GEN, kind, line.id)
        self.assertEqual(self.gen().regulated_bus_id, self.LOAD_BUS)
        self.assertAlmostEqual(abs(self.solve()[self.LOAD_BUS]), TARGET, places=9)
        self.grid.deactivate_powerline(line.id)
        self.assertEqual(self.gen().voltage_regulator_state, SUSPENDED)
        self.like_turned_off(self.solve(), self.grid)
        self.grid.reactivate_powerline(line.id)
        self.assertAlmostEqual(abs(self.solve()[self.LOAD_BUS]), TARGET, places=9)

    def test_turned_off_and_on_while_suspended(self):
        self.grid.deactivate_load(self.LOAD)
        self.grid.set_gen_voltage_regulator_on(self.GEN, False)
        self.assertEqual(self.gen().voltage_regulator_state, OFF)
        self.grid.reactivate_load(self.LOAD)
        self.assertEqual(self.gen().voltage_regulator_state, OFF)
        self.grid.deactivate_load(self.LOAD)
        self.grid.set_gen_voltage_regulator_on(self.GEN, True)
        self.assertEqual(self.gen().voltage_regulator_state, SUSPENDED)

    def test_itself_follows_the_unit(self):
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.GEN, self.GEN, 1.01)
        self.assertEqual((self.gen().regulated_type, self.gen().regulated_id), (TerminalKind.ITSELF, -1))
        own = self.gen().bus_id
        self.assertEqual(self.gen().regulated_bus_id, own)
        self.grid.change_bus_gen(self.GEN, own + N_SUB)
        self.assertEqual(self.gen().regulated_bus_id, own + N_SUB)

    def test_nothing_moved_analyzes_nothing(self):
        """what does not touch a regulated element keeps the factorization's symbolic part"""
        self.solve()
        other = next(ld.id for ld in self.grid.get_loads() if ld.id != self.LOAD)
        before = self.grid.get_algo().get_linear_solver_stats().nb_analyze
        self.grid.deactivate_load(other)  # its bus keeps other elements
        self.solve()
        self.assertEqual(self.grid.get_algo().get_linear_solver_stats().nb_analyze, before)


class TestAngleReference(_Base):
    """the user's angle reference follows its element the same way"""
    def setUp(self):
        super().setUp()
        self.grid.set_angle_ref_element(TerminalKind.LOAD, self.LOAD)

    def _check_on(self, grid, bus):
        self.assertEqual((grid.get_angle_ref_bus(), grid.get_angle_ref_bus_by_user()), (bus, True))
        self.assertAlmostEqual(np.angle(self.solve(grid)[bus]), 0., places=12)

    def test_follows(self):
        self.assertEqual(self.grid.get_angle_ref_element(), (TerminalKind.LOAD, self.LOAD))
        self._check_on(self.grid, self.LOAD_BUS)
        self._check_on(self.grid, self.move_substation(self.grid))

    def test_out_of_service_then_back(self):
        flows = lambda: np.asarray(self.grid.get_line_res1()[0]).copy()
        self.solve()
        ref = flows()
        self.grid.deactivate_load(self.LOAD)
        self.assertFalse(self.grid.get_angle_ref_bus_by_user())
        rule = self.grid.get_angle_ref_bus()
        self.solve()
        self.assertEqual(self.grid.get_angle_ref_bus(), rule)
        by_rule = self.grid.copy()
        self.assertEqual(by_rule.choose_angle_ref_bus(), rule)
        self.assertEqual(by_rule.get_angle_ref_element(), (TerminalKind.NONE, -1))
        self.grid.reactivate_load(self.LOAD)
        self._check_on(self.grid, self.LOAD_BUS)
        np.testing.assert_allclose(flows(), ref, atol=1e-7)

    def test_stored(self):
        for grid in (self.grid.copy(), pickle.loads(pickle.dumps(self.grid))):
            self.assertEqual(grid.get_angle_ref_element(), (TerminalKind.LOAD, self.LOAD))
            self._check_on(grid, self.move_substation(grid))

    def test_refused(self):
        for kind, el_id, exc in ((TerminalKind.ITSELF, -1, RuntimeError), (TerminalKind.NONE, -1, RuntimeError),
                                 (TerminalKind.LOAD, 1000, IndexError), (TerminalKind.BUSBAR_SECTION, 0, IndexError)):
            with self.assertRaises(exc):
                self.grid.set_angle_ref_element(kind, el_id)
        self._check_on(self.grid, self.LOAD_BUS)

    def test_a_bus_forgets_the_element(self):
        self.grid.set_angle_ref_bus(0)
        self.move_substation(self.grid)
        self._check_on(self.grid, 0)


class TestStored(_Base):
    def _copies(self):
        yield "copy", self.grid.copy()
        yield "deepcopy", copy.deepcopy(self.grid)
        yield "pickle", pickle.loads(pickle.dumps(self.grid))
        with tempfile.TemporaryDirectory() as path:
            path = os.path.join(path, "grid.lsb")
            self.grid.save_binary(path)
            yield "binary", LSGrid.load_binary(path)

    def test_round_trips(self):
        for suspended in (False, True):
            if suspended:
                self.grid.deactivate_load(self.LOAD)
            for name, grid in self._copies():
                with self.subTest(name=name, suspended=suspended):
                    gen, ref = self.gen(grid), self.gen()
                    for attr in ("regulated_type", "regulated_id", "regulated_bus_id", "voltage_regulator_state"):
                        self.assertEqual(getattr(gen, attr), getattr(ref, attr), attr)
                    np.testing.assert_allclose(self.solve(grid), self.solve(), atol=1e-9)
                    # the copy follows the element too
                    grid.deactivate_load(self.LOAD)
                    self.assertEqual(self.gen(grid).voltage_regulator_state, SUSPENDED)
                    grid.reactivate_load(self.LOAD)
                    self.assertEqual(self.gen(grid).voltage_regulator_state, ON)


class TestSetters(_Base):
    def test_a_bus_is_refused(self):
        for setter, unit in ((self.grid.set_gen_regulated_bus, "set_gen_regulated_element"),
                             (self.grid.set_svc_regulated_bus, "set_svc_regulated_element")):
            with self.assertRaisesRegex(RuntimeError, unit):
                setter(0, 1)

    def test_none_is_refused(self):
        with self.assertRaises(RuntimeError):
            self.grid.set_gen_regulated_element(self.GEN, TerminalKind.NONE)

    def test_another_nominal_voltage_needs_the_target(self):
        """a set-point is in pu of what is regulated"""
        vn = self.grid.get_bus_vn_kv()
        other = next(ld for ld in self.grid.get_loads() if vn[ld.bus_id] != vn[self.LOAD_BUS])
        with self.assertRaisesRegex(RuntimeError, "target_vm_pu"):
            self.grid.set_gen_regulated_element(self.GEN, TerminalKind.LOAD, other.id)
        self.assertEqual(self.gen().regulated_id, self.LOAD)  # untouched
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.LOAD, other.id, 1.02)
        self.assertEqual((self.gen().regulated_id, self.gen().target_vm_pu), (other.id, 1.02))

    def test_a_refused_setter_changes_nothing(self):
        V = self.solve()
        for kind, el_id in ((TerminalKind.LOAD, 1000), (TerminalKind.BUSBAR_SECTION, 0)):
            with self.assertRaises(IndexError):
                self.grid.set_gen_regulated_element(self.GEN, kind, el_id)
        self.assertEqual((self.gen().regulated_type, self.gen().regulated_id), (TerminalKind.LOAD, self.LOAD))
        np.testing.assert_allclose(self.solve(), V, atol=1e-10)


class TestBusbarSections(_Base):
    """declared without their switches (LSGrid.init_busbar_sections)"""
    def setUp(self):
        super().setUp()
        sub = self.LOAD_BUS
        self.grid.init_busbar_sections(np.array([sub, sub]), np.array([self.LOAD_BUS, self.LOAD_BUS + N_SUB]), ["A", "B"])

    def test_regulated(self):
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.BUSBAR_SECTION, 0)
        self.assertEqual(self.gen().regulated_bus_id, self.LOAD_BUS)
        self.assertAlmostEqual(abs(self.solve()[self.LOAD_BUS]), TARGET, places=9)
        # the section stays where it is: nothing is left there once everything moved
        self.move_substation(self.grid)
        self.assertEqual(self.gen().voltage_regulator_state, SUSPENDED)
        self.like_turned_off(self.solve(), self.grid)

    def test_of_a_bus_that_comes_to_life(self):
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.BUSBAR_SECTION, 1)
        self.assertEqual(self.gen().voltage_regulator_state, SUSPENDED)
        self.solve()
        new_bus = self.move_substation(self.grid)
        self.assertEqual((self.gen().voltage_regulator_state, self.gen().regulated_bus_id), (ON, new_bus))
        self.assertAlmostEqual(abs(self.solve()[new_bus]), TARGET, places=9)


class TestBatches(_Base):
    """A row that trips what a unit regulates suspends its control, as a one-off solve does (see
    test_batch_regulated_element); one that moves it is not solved by the batch yet."""
    def _analysis(self, fallback=False, **contingency):
        ca = ContingencyAnalysisCPP(self.grid, True)
        ca.handle_disconnected_grid = True
        ca.batch_unsupported_fallback = fallback
        ca.add_contingency(**contingency)
        ca.compute(1. * self.V0, 30, 1e-10)
        return ca

    def test_contingency_on_the_element(self):
        ca = self._analysis(load_ids=[self.LOAD])
        self.assertEqual(ca.get_batch_unsupported_reasons()[0], "")
        self.assertTrue(ca.converged()[0])
        self.grid.deactivate_load(self.LOAD)
        np.testing.assert_allclose(ca.get_voltages()[0][:N_SUB], self.solve()[:N_SUB], atol=1e-8)

    def test_an_algorithm_that_cannot_suspend_it(self):
        """the row is left out, and says why; the fallback solves it"""
        own = next(ld.id for ld in self.grid.get_loads() if ld.bus_id == self.gen().bus_id)
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.LOAD, own, 1.01)
        self.grid.change_algorithm(AlgorithmType.FDPF_XB_SparseLU)
        for fallback in (False, True):
            ca = ContingencyAnalysisCPP(self.grid, True)
            ca.change_algorithm(AlgorithmType.FDPF_XB_SparseLU)
            ca.batch_unsupported_fallback = fallback
            ca.add_contingency(load_ids=[own])
            ca.compute(1. * self.V0, 200, 1e-8)
            self.assertRegex(ca.get_batch_unsupported_reasons()[0], f"LOAD {own}.*generator {self.GEN} regulates")
            self.assertEqual(bool(ca.converged()[0]), fallback)
            if not fallback:
                self.assertEqual([v.violation_type for v in ca.get_violations()[0]], [LimitViolationType.BATCH_UNSUPPORTED])

    def test_contingency_on_one_end(self):
        line = self.line()
        side_1 = line.bus1_id == self.LOAD_BUS
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.LINE_SIDE_1 if side_1 else TerminalKind.LINE_SIDE_2, line.id)
        here, there = ("branch_ids_side1", "branch_ids_side2") if side_1 else ("branch_ids_side2", "branch_ids_side1")
        for contingency, trip in (({here: [line.id]}, self.grid.deactivate_powerline_side1 if side_1 else
                                   self.grid.deactivate_powerline_side2), ({"branch_ids": [line.id]}, self.grid.deactivate_powerline)):
            ca = self._analysis(**contingency)
            self.assertEqual(ca.get_batch_unsupported_reasons()[0], "")
            trip(line.id)
            self.assertEqual(self.gen().voltage_regulator_state, SUSPENDED)
            np.testing.assert_allclose(ca.get_voltages()[0][:N_SUB], self.solve()[:N_SUB], atol=1e-8)
            self.grid.reactivate_powerline_side1(line.id)
            self.grid.reactivate_powerline_side2(line.id)
            self.grid.reactivate_powerline(line.id)
        ca = self._analysis(**{there: [line.id]})  # the regulated end stays
        self.assertEqual(ca.get_batch_unsupported_reasons()[0], "")
        self.assertAlmostEqual(abs(ca.get_voltages()[0][self.LOAD_BUS]), TARGET, places=8)

    def test_unit_out_as_well(self):
        """nobody regulates the element any more: solved, like a one-off"""
        ca = self._analysis(load_ids=[self.LOAD], gen_ids=[self.GEN])
        self.assertEqual(ca.get_batch_unsupported_reasons()[0], "")
        self.grid.deactivate_load(self.LOAD)
        self.grid.deactivate_gen(self.GEN)
        V = self.solve()
        np.testing.assert_allclose(ca.get_voltages()[0][:N_SUB], V[:N_SUB], atol=1e-8)

    def test_regulator_off_or_already_suspended(self):
        self.grid.set_gen_voltage_regulator_on(self.GEN, False)
        self.assertEqual(self._analysis(load_ids=[self.LOAD]).get_batch_unsupported_reasons()[0], "")
        self.grid.set_gen_voltage_regulator_on(self.GEN, True)
        self.grid.deactivate_load(self.LOAD)
        ca = self._analysis(load_ids=[self.LOAD])
        self.assertEqual(ca.get_batch_unsupported_reasons()[0], "")
        np.testing.assert_allclose(ca.get_voltages()[0][:N_SUB], self.solve()[:N_SUB], atol=1e-8)

    def test_tripping_a_suspended_svc(self):
        """it holds no voltage: an algorithm that cannot take a controller out of a row still can trip it"""
        own_bus = self.line().bus1_id if self.line().bus1_id != self.LOAD_BUS else self.line().bus2_id
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.ITSELF, -1, 1.01)
        self.grid.init_svcs([1], np.array([1.02]), np.zeros(1), np.zeros(1), np.array([-10.]), np.array([10.]),
                            np.array([own_bus], dtype=np.int32))
        self.grid.set_svc_regulated_element(0, TerminalKind.LOAD, self.LOAD, TARGET)
        self.grid.deactivate_load(self.LOAD)
        self.assertEqual(self.grid.get_svcs()[0].voltage_regulator_state, SUSPENDED)
        self.grid.change_algorithm(AlgorithmType.FDPF_XB_SparseLU)
        ca = ContingencyAnalysisCPP(self.grid, True)
        ca.change_algorithm(AlgorithmType.FDPF_XB_SparseLU)
        ca.add_contingency(svc_ids=[0])
        ca.compute(1. * self.V0, 200, 1e-8)
        self.assertEqual(ca.get_batch_unsupported_reasons()[0], "")
        self.assertTrue(ca.converged()[0])

    def test_masks(self):
        """also when they are set again between two compute()"""
        sweep = ScenarioSweepCPP(self.grid)
        sweep.compute_limit_violations = True
        mask = np.zeros((2, len(self.grid.get_loads())), dtype=bool)
        sweep.set_contingency_loads(mask)
        for row in (None, 0, 1, None):
            mask[:] = False
            if row is not None:
                mask[row, self.LOAD] = True
            sweep.set_contingency_loads(mask)
            sweep.compute(1. * self.V0, 30, 1e-10)
            self.assertEqual(list(sweep.get_batch_unsupported_reasons()), ["", ""])
            self.assertTrue(np.all(sweep.converged_mask()))
            vm = np.abs(np.asarray(sweep.get_voltages())[:, self.LOAD_BUS])
            self.assertEqual([abs(v - TARGET) < 1e-8 for v in vm], [i != row for i in range(2)])

    def _with_action(self, *set_bus):
        action = TopoAction()
        for kind, el_id, local_bus in set_bus:
            action.add_element(kind, el_id, local_bus)
        sweep = ScenarioSweepCPP(self.grid)
        sweep.set_topo_actions([action])
        sweep.compute(1. * self.V0, 30, 1e-10)
        return sweep

    def test_actions(self):
        line = self.line()  # goes with the load, which would be cut off
        end = ElementType.line_or if line.bus1_id == self.LOAD_BUS else ElementType.line_ex
        self._with_action((end, line.id, -1))  # nothing to do with the load
        for actions in ([(ElementType.load, self.LOAD, 2), (end, line.id, 2)], [(ElementType.load, self.LOAD, -1)]):
            with self.assertRaisesRegex(RuntimeError, f"LOAD {self.LOAD}, whose voltage generator {self.GEN} regulates"):
                self._with_action(*actions)
        self.grid.deactivate_load(self.LOAD)  # suspended: put back, it would regulate
        with self.assertRaisesRegex(RuntimeError, f"LOAD {self.LOAD}, whose voltage generator {self.GEN} regulates"):
            self._with_action((ElementType.load, self.LOAD, 1))

    def test_action_on_a_unit_regulating_a_neighbour(self):
        """local as long as they share a bus, remote once the unit moved"""
        own = self.gen().bus_id
        neighbour = next(ld.id for ld in self.grid.get_loads() if ld.bus_id == own)
        line = next(el for el in self.grid.get_lines() if own in (el.bus1_id, el.bus2_id))
        end = ElementType.line_or if line.bus1_id == own else ElementType.line_ex
        self.grid.set_gen_regulated_element(self.GEN, TerminalKind.LOAD, neighbour, 1.01)
        with self.assertRaisesRegex(RuntimeError, f"places generator {self.GEN}, which regulates"):
            self._with_action((ElementType.gen, self.GEN, 2), (end, line.id, 2))

    def test_dc(self):
        """no voltage control there"""
        ca = ContingencyAnalysisCPP(self.grid, True)
        ca.change_algorithm(AlgorithmType.DC_SparseLU)
        ca.add_contingency(load_ids=[self.LOAD])
        ca.compute(1. * self.V0, 30, 1e-10)
        self.assertEqual(ca.get_batch_unsupported_reasons()[0], "")
        self.assertTrue(ca.converged()[0])


if __name__ == "__main__":
    unittest.main()
