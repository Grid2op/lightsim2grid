# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""``prebalance_active_power`` on ContingencyAnalysis / ScenarioSweep.

With it, the active power a row loses (a generator contingency, an island cut off with
``handle_disconnected_grid``) is shared on the remaining slack units BEFORE the solve,
OpenLoadFlow-style, with their ``[min_p, max_p]`` bounds, the saturated units leaving
that row's distributed slack. The batch must then land exactly where the one-off path
does: a copy of the grid, the elements really removed,
``consider_only_main_component(True)`` / ``prebalance_active_power``, ``ac_pf``.
"""

import unittest
import warnings
import numpy as np
import pandapower as pp
import pandapower.networks as pn
from lightsim2grid.tests._slack_helpers import join_slack_gen, leave_slack_gen

with warnings.catch_warnings():
    warnings.filterwarnings("ignore")
    from lightsim2grid.gridmodel import init_from_pandapower
    from lightsim2grid.lightsim2grid_cpp import ContingencyAnalysisCPP, ScenarioSweepCPP, SlackStatus
    from lightsim2grid.algorithm import AlgorithmType

# bus 7 of case14 is a leaf (degree 1) with a generator (synchronous condenser) on it
_LEAF_BUS = 7
_LEAF_P_MW = 40.
_MAX_IT = 30
_TOL = 1e-10


def _angles_rel(V, ref_bus=0):
    return np.angle(V) - np.angle(V[ref_bus])


class _Base(unittest.TestCase):
    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.net = pn.case14()
            self.grid = init_from_pandapower(self.net)
        gens = self.grid.get_generators()
        self.n_gen = len(gens)
        self.n_line = len(self.grid.get_lines())
        self.leaf_gen = [g.id for g in gens if g.bus_id == _LEAF_BUS][0]
        # the (only) branch to the leaf bus, in ContingencyAnalysis numbering (lines then trafos)
        branch = [l.id for l in self.grid.get_lines() if _LEAF_BUS in (l.bus1_id, l.bus2_id)]
        branch += [self.n_line + t.id for t in self.grid.get_trafos() if _LEAF_BUS in (t.bus1_id, t.bus2_id)]
        assert len(branch) == 1
        self.leaf_branch = branch[0]
        # distributed slack on every generator, the leaf one producing something
        for g in gens:
            join_slack_gen(self.grid, g.id, 1.)
        self.grid.change_p_gen(self.leaf_gen, _LEAF_P_MW)
        self.targets = np.array([g.target_p_mw for g in self.grid.get_generators()])
        self.V0 = np.ones(self.grid.get_bus_vn_kv().shape[0], dtype=complex)
        self.solved = np.array([b for b in range(self.V0.shape[0]) if b != _LEAF_BUS])

    def _limits_two_clamped(self, extra=(3., 3.)):
        """two of the units that stay can only take `extra` MW more"""
        others = [g for g in range(self.n_gen) if g != self.leaf_gen]
        max_p = np.full(self.n_gen, np.inf)
        min_p = np.full(self.n_gen, -np.inf)
        for g, e in zip(others[:2], extra):
            max_p[g] = self.targets[g] + e
        self.grid.set_gen_p_limits(min_p, max_p)
        return others[:2], max_p

    def _one_off_island(self, dc=False):
        ref = self.grid.copy()
        if self.leaf_branch < self.n_line:
            ref.deactivate_powerline(self.leaf_branch)
        else:
            ref.deactivate_trafo(self.leaf_branch - self.n_line)
        report = ref.consider_only_main_component(True)
        V = ref.dc_pf(1. * self.V0, _MAX_IT, _TOL) if dc else ref.ac_pf(1. * self.V0, _MAX_IT, _TOL)
        assert V.shape[0] > 0, "the one-off reference diverged"
        return V, report, ref

    def _assert_same_state(self, V_batch, V_ref, buses, dc=False):
        if not dc:
            np.testing.assert_allclose(np.abs(V_batch[buses]), np.abs(V_ref[buses]), rtol=0., atol=1e-6)
        # the angle reference may differ between the two paths (the batch picks its own
        # reference slack bus; the one-off moves it when the first slack unit saturates)
        np.testing.assert_allclose(_angles_rel(V_batch)[buses], _angles_rel(V_ref)[buses], rtol=0., atol=1e-6)


class TestContingencyAnalysisRedistributeSlack(_Base):
    def _ca(self, dc=False, redistribute=True, physical=False):
        ca = ContingencyAnalysisCPP(self.grid)
        if dc:
            ca.change_algorithm(AlgorithmType.DC_SparseLU)
        ca.add_n1(self.leaf_branch)
        ca.handle_disconnected_grid = True
        ca.prebalance_active_power = redistribute
        if physical:
            ca.compute_physical_violations = True
        ca.compute(1. * self.V0, _MAX_IT, _TOL)
        self.assertTrue(ca.converged_mask()[0], "the contingency did not converge")
        return ca

    def test_flag_default_off(self):
        ca = ContingencyAnalysisCPP(self.grid)
        self.assertFalse(ca.prebalance_active_power)
        ca.prebalance_active_power = True
        self.assertTrue(ca.prebalance_active_power)

    def test_matches_one_off_no_limits(self):
        ca = self._ca()
        V_ref, report, _ = self._one_off_island()
        self.assertAlmostEqual(report.mismatch_mw, _LEAF_P_MW, places=9)
        self._assert_same_state(ca.get_voltages()[0], V_ref, self.solved)
        self.assertEqual(np.abs(ca.get_voltages()[0][_LEAF_BUS]), 0.)

    def test_matches_one_off_with_saturation(self):
        clamped, max_p = self._limits_two_clamped()
        ca = self._ca(physical=True)
        V_ref, report, ref = self._one_off_island()
        self.assertEqual(report.nb_saturated, 2)
        self._assert_same_state(ca.get_voltages()[0], V_ref, self.solved)
        # the saturated units sit at max_p and are not reported above it
        viol = ca.get_physical_violations()[0]
        self.assertEqual([v for v in viol if "HIGH_P" in str(v.violation_type)], [])
        self.assertEqual([v for v in viol if "LOW_P" in str(v.violation_type)], [])

    def test_matches_one_off_with_saturation_dc(self):
        self._limits_two_clamped()
        ca = self._ca(dc=True, physical=True)
        V_ref, report, _ = self._one_off_island(dc=True)
        self.assertEqual(report.nb_saturated, 2)
        self._assert_same_state(ca.get_voltages()[0], V_ref, self.solved, dc=True)
        viol = ca.get_physical_violations()[0]
        self.assertEqual([v for v in viol if "HIGH_P" in str(v.violation_type)], [])

    def test_reference_slack_saturates(self):
        # the batch's reference slack bus is the first generator's (bus 0, fewest
        # strandings, equal weights): make it the one that saturates
        max_p = np.full(self.n_gen, np.inf)
        max_p[0] = self.targets[0] + 1.
        self.grid.set_gen_p_limits(np.full(self.n_gen, -np.inf), max_p)
        ca = self._ca()
        V_ref, report, _ = self._one_off_island()
        self.assertEqual(report.nb_saturated, 1)
        self._assert_same_state(ca.get_voltages()[0], V_ref, self.solved)

    def test_off_is_bit_identical_to_before(self):
        self._limits_two_clamped()
        ca_off = self._ca(redistribute=False)
        ca_plain = ContingencyAnalysisCPP(self.grid)
        ca_plain.add_n1(self.leaf_branch)
        ca_plain.handle_disconnected_grid = True
        ca_plain.compute(1. * self.V0, _MAX_IT, _TOL)
        np.testing.assert_array_equal(ca_off.get_voltages(), ca_plain.get_voltages())
        # ... and differs from the redistributed one (the limits bite)
        ca_on = self._ca(redistribute=True)
        self.assertGreater(np.max(np.abs(ca_on.get_voltages()[0] - ca_off.get_voltages()[0])), 1e-6)

    def test_nothing_lost_is_unchanged(self):
        # a contingency that islands nothing: the option changes nothing at all
        self._limits_two_clamped()
        other_branch = 0 if self.leaf_branch != 0 else 1
        res = []
        for redistribute in (False, True):
            ca = ContingencyAnalysisCPP(self.grid)
            ca.add_n1(other_branch)
            ca.handle_disconnected_grid = True
            ca.prebalance_active_power = redistribute
            ca.compute(1. * self.V0, _MAX_IT, _TOL)
            res.append(ca.get_voltages())
        np.testing.assert_array_equal(res[0], res[1])


class TestContingencyAnalysisHvdcIsland(unittest.TestCase):
    """the island cut off holds an HVDC converter station: its setpoint is part of what
    the row loses (the one-off path counts it too, the two must agree)"""
    _PSP = 30.

    def setUp(self):
        import os
        import sys
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from _aux_make_hvdc import make_case14_hvdc
        # side 2 (the leaf bus) rectifies: it draws _PSP from the grid it is cut off from
        self.net, self.grid = make_case14_hvdc(3, _LEAF_BUS, converters_mode=1, p_setpoint=self._PSP)
        gens = self.grid.get_generators()
        self.n_gen = len(gens)
        n_line = len(self.grid.get_lines())
        branch = [l.id for l in self.grid.get_lines() if _LEAF_BUS in (l.bus1_id, l.bus2_id)]
        branch += [n_line + t.id for t in self.grid.get_trafos() if _LEAF_BUS in (t.bus1_id, t.bus2_id)]
        assert len(branch) == 1
        self.leaf_branch = branch[0]
        self.n_line = n_line
        for g in gens:
            join_slack_gen(self.grid, g.id, 1.)
        # a bound that the share of the lost consumption reaches on one unit
        targets = np.array([g.target_p_mw for g in gens])
        min_p = np.full(self.n_gen, -np.inf)
        producing = [g.id for g in gens if g.target_p_mw > 0. and g.bus_id != _LEAF_BUS]
        min_p[producing[0]] = targets[producing[0]] - 2.
        self.grid.set_gen_p_limits(min_p, np.full(self.n_gen, np.inf))
        self.V0 = np.ones(self.grid.get_bus_vn_kv().shape[0], dtype=complex)
        self.solved = np.array([b for b in range(self.V0.shape[0]) if b != _LEAF_BUS])

    def test_matches_one_off(self):
        ref = self.grid.copy()
        if self.leaf_branch < self.n_line:
            ref.deactivate_powerline(self.leaf_branch)
        else:
            ref.deactivate_trafo(self.leaf_branch - self.n_line)
        report = ref.consider_only_main_component(True)
        self.assertAlmostEqual(report.mismatch_mw, -self._PSP, places=9)
        # the clamped unit, plus the synchronous condensers (0 MW, they cannot go below)
        at_zero = sum(1 for g in self.grid.get_generators() if g.target_p_mw == 0. and g.bus_id != _LEAF_BUS)
        self.assertEqual(report.nb_saturated, 1 + at_zero)
        V_ref = ref.ac_pf(1. * self.V0, _MAX_IT, _TOL)
        self.assertGreater(V_ref.shape[0], 0, "the one-off reference diverged")

        ca = ContingencyAnalysisCPP(self.grid)
        ca.add_n1(self.leaf_branch)
        ca.handle_disconnected_grid = True
        ca.prebalance_active_power = True
        ca.compute(1. * self.V0, _MAX_IT, _TOL)
        self.assertTrue(ca.converged_mask()[0], "the contingency did not converge")
        V_batch = ca.get_voltages()[0]
        np.testing.assert_allclose(np.abs(V_batch[self.solved]), np.abs(V_ref[self.solved]), rtol=0., atol=1e-6)
        np.testing.assert_allclose(_angles_rel(V_batch)[self.solved], _angles_rel(V_ref)[self.solved], rtol=0., atol=1e-6)
        # ... and it is not what the unbounded slack gives
        ca_off = ContingencyAnalysisCPP(self.grid)
        ca_off.add_n1(self.leaf_branch)
        ca_off.handle_disconnected_grid = True
        ca_off.compute(1. * self.V0, _MAX_IT, _TOL)
        self.assertGreater(np.max(np.abs(ca_off.get_voltages()[0] - V_batch)), 1e-6)


class TestScenarioSweepRedistributeSlack(_Base):
    def setUp(self):
        super().setUp()
        # a non-slack generator with some power too (gen on bus 2), for the "lost power
        # of a machine that took no part in the slack" case
        self.non_slack = [g.id for g in self.grid.get_generators() if g.bus_id == 2][0]
        leave_slack_gen(self.grid, self.non_slack)
        self.grid.change_p_gen(self.non_slack, 20.)
        self.targets = np.array([g.target_p_mw for g in self.grid.get_generators()])
        self.slack_gen = [g.id for g in self.grid.get_generators() if g.bus_id == 1][0]
        # every bus of the grid is in the solved system. (Not `id_ac_solver_to_me()`: the
        # grid was never solved here, and that list is empty -- nothing would be compared)
        self.all_buses = np.arange(self.grid.total_bus())

    def _reference(self, gen_off, row_p=None):
        ref = self.grid.copy()
        lost = 0.
        if row_p is not None:
            for g in range(self.n_gen):
                ref.change_p_gen(g, float(row_p[g]))
            # what the row's own set-points take out of the balance of the grid's targets
            lost += float(np.sum(self.targets - row_p))
        lost += float(row_p[gen_off]) if row_p is not None else float(self.targets[gen_off])
        ref.deactivate_gen(gen_off)
        report = ref.prebalance_active_power(lost)
        V = ref.ac_pf(1. * self.V0, _MAX_IT, _TOL)
        assert V.shape[0] > 0, "the one-off reference diverged"
        return V, report

    def _sweep(self, gen_mask, gen_p=None, redistribute=True):
        sweep = ScenarioSweepCPP(self.grid)
        sweep.set_contingency_gens(gen_mask)
        if gen_p is not None:
            sweep.modify_gen_p(gen_p)
        sweep.prebalance_active_power = redistribute
        sweep.compute(1. * self.V0, _MAX_IT, _TOL)
        return sweep

    def test_slack_gen_off_with_saturation(self):
        others = [g for g in range(self.n_gen) if g not in (self.slack_gen, self.non_slack)]
        max_p = np.full(self.n_gen, np.inf)
        max_p[others[0]] = self.targets[others[0]] + 2.
        self.grid.set_gen_p_limits(np.full(self.n_gen, -np.inf), max_p)
        gen_mask = np.zeros((1, self.n_gen), dtype=bool)
        gen_mask[0, self.slack_gen] = True
        sweep = self._sweep(gen_mask)
        self.assertTrue(sweep.converged_mask()[0])
        V_ref, report = self._reference(self.slack_gen)
        self.assertEqual(report.nb_saturated, 1)
        np.testing.assert_allclose(sweep.get_voltages()[0][self.all_buses], V_ref[self.all_buses],
                                   rtol=0., atol=1e-6)

    def test_non_slack_gen_off(self):
        others = [g for g in range(self.n_gen) if g != self.non_slack]
        max_p = np.full(self.n_gen, np.inf)
        max_p[others[0]] = self.targets[others[0]] + 1.
        self.grid.set_gen_p_limits(np.full(self.n_gen, -np.inf), max_p)
        gen_mask = np.zeros((1, self.n_gen), dtype=bool)
        gen_mask[0, self.non_slack] = True
        sweep = self._sweep(gen_mask)
        self.assertTrue(sweep.converged_mask()[0])
        V_ref, report = self._reference(self.non_slack)
        self.assertAlmostEqual(report.mismatch_mw, 20.)
        self.assertEqual(report.nb_saturated, 1)
        # the same solution up to the angle reference: the row keeps the reference bus of the
        # base case, the one-off solve takes its own once the saturated unit left the slack
        V = sweep.get_voltages()[0]
        np.testing.assert_allclose(np.abs(V[self.all_buses]), np.abs(V_ref[self.all_buses]), rtol=0., atol=1e-6)
        np.testing.assert_allclose(_angles_rel(V)[self.all_buses], _angles_rel(V_ref)[self.all_buses],
                                   rtol=0., atol=1e-6)

    def test_row_setpoints_are_the_rows_own(self):
        # modify_gen_p: the lost power (and the units' starting points) are the ROW's, and
        # the row's own imbalance against the grid's targets is shared too
        others = [g for g in range(self.n_gen) if g not in (self.slack_gen, self.non_slack)]
        max_p = np.full(self.n_gen, np.inf)
        max_p[others[0]] = self.targets[others[0]] + 2.
        self.grid.set_gen_p_limits(np.full(self.n_gen, -np.inf), max_p)
        gen_p = np.vstack((self.targets, 1.1 * self.targets))
        gen_mask = np.zeros((2, self.n_gen), dtype=bool)
        gen_mask[:, self.slack_gen] = True
        sweep = self._sweep(gen_mask, gen_p=gen_p)
        for row in range(2):
            with self.subTest(row=row):
                self.assertTrue(sweep.converged_mask()[row])
                V_ref, _ = self._reference(self.slack_gen, row_p=gen_p[row])
                np.testing.assert_allclose(sweep.get_voltages()[row][self.all_buses], V_ref[self.all_buses],
                                           rtol=0., atol=1e-6)

    def test_off_is_bit_identical_to_before(self):
        gen_mask = np.zeros((1, self.n_gen), dtype=bool)
        gen_mask[0, self.slack_gen] = True
        sweep_off = self._sweep(gen_mask, redistribute=False)
        sweep_plain = ScenarioSweepCPP(self.grid)
        sweep_plain.set_contingency_gens(gen_mask)
        sweep_plain.compute(1. * self.V0, _MAX_IT, _TOL)
        np.testing.assert_array_equal(sweep_off.get_voltages(), sweep_plain.get_voltages())


class TestScenarioSweepInjectionChange(_Base):
    """``prebalance_active_power`` on a ScenarioSweep also shares what the row's own injections
    (``modify_gen_p`` / ``modify_load_p``) take out of the balance of the grid's targets:
    sum(target - row) on the generators, minus the same on the loads."""

    def setUp(self):
        super().setUp()
        self.non_slack = [g.id for g in self.grid.get_generators() if g.bus_id == 2][0]
        leave_slack_gen(self.grid, self.non_slack)
        self.grid.change_p_gen(self.non_slack, 20.)
        self.targets = np.array([g.target_p_mw for g in self.grid.get_generators()])
        self.load_targets = np.array([l.target_p_mw for l in self.grid.get_loads()])
        self.n_load = self.load_targets.shape[0]
        self.n_trafo = len(self.grid.get_trafos())
        # every bus of the grid is in the solved system. (Not `id_ac_solver_to_me()`: the
        # grid was never solved here, and that list is empty -- nothing would be compared)
        self.all_buses = np.arange(self.grid.total_bus())
        # a unit, neither the reference slack (generator 0) nor the leaf one, that the
        # shares below push past a bound
        self.clamped = [g for g in range(1, self.n_gen) if g not in (self.leaf_gen, self.non_slack)][0]

    def _limit(self, lo=-np.inf, hi=np.inf):
        min_p = np.full(self.n_gen, -np.inf)
        max_p = np.full(self.n_gen, np.inf)
        min_p[self.clamped] = self.targets[self.clamped] + lo
        max_p[self.clamped] = self.targets[self.clamped] + hi
        self.grid.set_gen_p_limits(min_p, max_p)

    def _sweep(self, gen_p=None, load_p=None, gen_off=None, island=False, dc=False, redistribute=True):
        sweep = ScenarioSweepCPP(self.grid)
        if dc:
            sweep.change_algorithm(AlgorithmType.DC_SparseLU)
        if gen_p is not None:
            sweep.modify_gen_p(gen_p)
        if load_p is not None:
            sweep.modify_load_p(load_p)
        n_rows = (gen_p if gen_p is not None else load_p).shape[0]
        if gen_off is not None:
            mask = np.zeros((n_rows, self.n_gen), dtype=bool)
            mask[:, gen_off] = True
            sweep.set_contingency_gens(mask)
        if island:
            if self.leaf_branch < self.n_line:
                mask = np.zeros((n_rows, self.n_line), dtype=bool)
                mask[:, self.leaf_branch] = True
                sweep.set_contingency_lines(mask)
            else:
                mask = np.zeros((n_rows, self.n_trafo), dtype=bool)
                mask[:, self.leaf_branch - self.n_line] = True
                sweep.set_contingency_trafos(mask)
            sweep.handle_disconnected_grid = True
        sweep.prebalance_active_power = redistribute
        sweep.compute(1. * self.V0, _MAX_IT, _TOL)
        return sweep

    def _reference(self, gen_p, load_p, gen_off=None, island=False, dc=False):
        """the one-off path: the row's set-points on a copy of the grid, the elements
        really removed, the total lost power redistributed, then the powerflow"""
        ref = self.grid.copy()
        for g in range(self.n_gen):
            ref.change_p_gen(g, float(gen_p[g]))
        for l in range(self.n_load):
            ref.change_p_load(l, float(load_p[l]))
        lost = float(np.sum(self.targets - gen_p)) - float(np.sum(self.load_targets - load_p))
        if gen_off is not None:
            lost += float(gen_p[gen_off])
            ref.deactivate_gen(gen_off)
        if island:
            if self.leaf_branch < self.n_line:
                ref.deactivate_powerline(self.leaf_branch)
            else:
                ref.deactivate_trafo(self.leaf_branch - self.n_line)
            ref.consider_only_main_component(False)
            # the leaf bus only holds the leaf generator
            if gen_off != self.leaf_gen:
                lost += float(gen_p[self.leaf_gen])
        report = ref.prebalance_active_power(lost)
        self.assertAlmostEqual(report.mismatch_mw, lost, places=9)
        V = ref.dc_pf(1. * self.V0, _MAX_IT, _TOL) if dc else ref.ac_pf(1. * self.V0, _MAX_IT, _TOL)
        self.assertGreater(V.shape[0], 0, "the one-off reference diverged")
        return V, report

    def _check_rows(self, sweep, gen_p, load_p, buses, **kwargs):
        for row in range(gen_p.shape[0]):
            with self.subTest(row=row):
                self.assertTrue(sweep.converged_mask()[row])
                V_ref, _ = self._reference(gen_p[row], load_p[row], **kwargs)
                self._assert_same_state(sweep.get_voltages()[row], V_ref, buses, dc=kwargs.get("dc", False))

    def _load_rows(self):
        loads = np.vstack([self.load_targets] * 3)
        loads[1, 1] += 15.
        loads[2, 3] -= 10.
        return loads

    def test_load_change_is_shared(self):
        # +15 MW of load: the clamped unit can only take 2 of its share
        self._limit(lo=-2., hi=2.)
        load_p = self._load_rows()
        gen_p = np.vstack([self.targets] * load_p.shape[0])
        sweep = self._sweep(load_p=load_p)
        self._check_rows(sweep, gen_p, load_p, self.all_buses)
        # ... and it is not what the unbounded slack gives
        sweep_off = self._sweep(load_p=load_p, redistribute=False)
        self.assertGreater(np.max(np.abs(sweep_off.get_voltages()[1] - sweep.get_voltages()[1])), 1e-6)
        # a row that changes nothing is left as it was
        np.testing.assert_array_equal(sweep_off.get_voltages()[0], sweep.get_voltages()[0])

    def test_load_change_is_shared_dc(self):
        self._limit(lo=-2., hi=2.)
        load_p = self._load_rows()
        gen_p = np.vstack([self.targets] * load_p.shape[0])
        sweep = self._sweep(load_p=load_p, dc=True)
        self._check_rows(sweep, gen_p, load_p, self.all_buses, dc=True)

    def test_gen_change_is_shared(self):
        # the non-slack machine produces 30 MW more: the slack units take it back, the
        # clamped one only down to 2 MW below its target
        self._limit(lo=-2.)
        gen_p = np.vstack([self.targets] * 2)
        gen_p[1, self.non_slack] += 30.
        load_p = np.vstack([self.load_targets] * 2)
        sweep = self._sweep(gen_p=gen_p)
        self._check_rows(sweep, gen_p, load_p, self.all_buses)

    def test_balanced_row_is_unchanged(self):
        self._limit(lo=-2., hi=2.)
        gen_p = self.targets.reshape(1, -1).copy()
        gen_p[0, self.non_slack] += 10.
        load_p = self.load_targets.reshape(1, -1).copy()
        load_p[0, 2] += 10.
        res = []
        for redistribute in (False, True):
            sweep = self._sweep(gen_p=gen_p, load_p=load_p, redistribute=redistribute)
            self.assertTrue(sweep.converged_mask()[0])
            res.append(sweep.get_voltages())
        np.testing.assert_array_equal(res[0], res[1])

    def test_injection_change_with_island_and_gen_off(self):
        # one row: the leaf generator islanded, the non-slack one disconnected, a load
        # raised and the generators' set-points moved
        self._limit(lo=-3., hi=3.)
        gen_p = 1.05 * self.targets.reshape(1, -1)
        load_p = self.load_targets.reshape(1, -1).copy()
        load_p[0, 1] += 12.
        sweep = self._sweep(gen_p=gen_p, load_p=load_p, gen_off=self.non_slack, island=True)
        self._check_rows(sweep, gen_p, load_p, self.solved, gen_off=self.non_slack, island=True)


class TestPrebalanceOnLoadsAndStaticGenerators(unittest.TestCase):
    """Step 3b of the slack refactor: the pre-pass (``LSGrid.prebalance_active_power`` and the
    batches' ``prebalance_active_power``) shares on every unit that can join, loads and static
    generators included, as the Newton-Raphson does since step 2b. It moved generators and
    storage units only. A load shares within the sign rule (it never crosses 0 MW), a static
    generator within its ``[min_p, max_p]``; a unit that saturates is held at its bound and
    takes no share in the solve that follows, the batch row's as the one-off's."""

    _SGEN_ROOM_MW = 2.

    def _grid(self):
        """case14, its generators unable to join; the loads can (weight 1), and so can a static
        generator with little room above its target"""
        net = pn.case14()
        pp.create_sgen(net, bus=4, p_mw=10., q_mvar=0., min_p_mw=0., max_p_mw=10. + self._SGEN_ROOM_MW)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        for el in grid.get_generators():
            grid.set_gen_can_join_slack(el.id, False)
        for el in grid.get_loads():
            grid.set_load_can_join_slack(el.id, True)
            grid.set_load_slack_weight(el.id, 1.)
        grid.set_sgen_can_join_slack(0, True)
        grid.set_sgen_slack_weight(0, 1.)
        return grid

    def test_lsgrid_shares_on_loads_and_sgens(self):
        grid = self._grid()
        load_p = np.array([el.target_p_mw for el in grid.get_loads()])
        sgen_p = grid.get_static_generators()[0].target_p_mw
        n_load = load_p.shape[0]
        mismatch = 30.
        report = grid.prebalance_active_power(mismatch)
        self.assertEqual(report.nb_participants, n_load + 1)
        self.assertEqual(report.nb_saturated, 1)
        self.assertAlmostEqual(report.not_distributed_mw, 0., places=9)
        # the static generator stops at its max_p, and is held there
        sgen = grid.get_static_generators()[0]
        self.assertAlmostEqual(sgen.target_p_mw, sgen_p + self._SGEN_ROOM_MW, places=9)
        self.assertEqual(sgen.slack_status, SlackStatus.AT_UPPER_BOUND)
        # the loads take the rest alike: they consume less (load convention)
        new_load_p = np.array([el.target_p_mw for el in grid.get_loads()])
        np.testing.assert_allclose(load_p - new_load_p, (mismatch - self._SGEN_ROOM_MW) / n_load,
                                   rtol=0., atol=1e-9)
        for el in grid.get_loads():
            self.assertNotIn(el.slack_status, (SlackStatus.AT_UPPER_BOUND, SlackStatus.AT_LOWER_BOUND))

    def test_load_stops_at_0_mw(self):
        grid = self._grid()
        small = min(grid.get_loads(), key=lambda el: el.target_p_mw)
        # more than the smallest load consumes per load: it stops at 0 MW, held there
        n_load = len(grid.get_loads())
        report = grid.prebalance_active_power(n_load * (small.target_p_mw + 1.))
        self.assertEqual(report.nb_saturated, 2)
        load = grid.get_loads()[small.id]
        self.assertEqual(load.target_p_mw, 0.)
        # 0 MW is its upper bound in the generator convention the pre-pass works in
        self.assertEqual(load.slack_status, SlackStatus.AT_UPPER_BOUND)

    def test_sgen_without_active_limits_is_unbounded(self):
        """PR #353 review: a pandapower static generator whose ``min_p_mw`` / ``max_p_mw`` is NaN
        (the columns exist because another static generator sets them) was loaded with a range
        of [0, 0] MW. Nothing read it before; the pre-pass now does, and held such a unit as
        beyond its 0 MW max, leaving the imbalance undistributed. A NaN limit is no bound."""
        net = pn.case14()
        pp.create_sgen(net, bus=4, p_mw=10., q_mvar=0., min_p_mw=0., max_p_mw=12.)
        pp.create_sgen(net, bus=9, p_mw=10., q_mvar=0.)   # no limits: NaN in both columns
        self.assertTrue(np.isnan(net.sgen.loc[1, "max_p_mw"]))
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        for el in grid.get_generators():
            grid.set_gen_can_join_slack(el.id, False)
        grid.set_sgen_can_join_slack(1, True)
        grid.set_sgen_slack_weight(1, 1.)
        mismatch = 5.
        report = grid.prebalance_active_power(mismatch)
        self.assertAlmostEqual(report.not_distributed_mw, 0., places=9)
        sgen = grid.get_static_generators()[1]
        self.assertAlmostEqual(sgen.target_p_mw, 10. + mismatch, places=9)
        self.assertNotIn(sgen.slack_status, (SlackStatus.AT_UPPER_BOUND, SlackStatus.AT_LOWER_BOUND))

    def test_gen_results_with_a_saturated_load_on_its_bus(self):
        """PR #353 review: a batch row's ``get_gen_results`` split a bus' share of the slack
        between the units there by their weights, the loads and static generators the row's
        pre-pass saturated (out of the row's Newton share) still counted. A generator sharing
        its bus with such a load published only part of what it absorbed. The row must publish
        what the one-off solve publishes (the generator removed, prebalance_active_power,
        ac_pf), for a ScenarioSweep and a ContingencyAnalysis row alike."""
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(pn.case14())
        gens = grid.get_generators()
        # case14's bus 1 holds a generator and a load: the only two units sharing, weight 1 each
        share_gen = next(el.id for el in gens if el.bus_id == 1)
        share_load = next(el.id for el in grid.get_loads() if el.bus_id == 1)
        trip_gen = next(el.id for el in gens if el.bus_id == 2)
        for el in gens:
            grid.set_gen_can_join_slack(el.id, el.id == share_gen)
        grid.set_gen_slack_weight(share_gen, 1.)
        grid.set_load_can_join_slack(share_load, True)
        grid.set_load_slack_weight(share_load, 1.)
        # what the trip loses is more than twice the load: the pre-pass sheds it to 0 MW
        lost = 3. * grid.get_loads()[share_load].target_p_mw
        grid.change_p_gen(trip_gen, lost)
        V0 = np.ones(grid.total_bus(), dtype=complex)

        ref = grid.copy()
        ref.deactivate_gen(trip_gen)
        report = ref.prebalance_active_power(lost)
        self.assertEqual(report.nb_saturated, 1)
        self.assertEqual(ref.get_loads()[share_load].slack_status, SlackStatus.AT_UPPER_BOUND)
        V_ref = ref.ac_pf(1. * V0, _MAX_IT, _TOL)
        self.assertGreater(V_ref.shape[0], 0)
        p_ref = np.array([el.res_p_mw for el in ref.get_generators()])
        # the generator absorbs the losses alone
        self.assertGreater(abs(p_ref[share_gen] - ref.get_generators()[share_gen].target_p_mw), 1.)

        mask = np.zeros((1, len(gens)), dtype=bool)
        mask[0, trip_gen] = True
        sweep = ScenarioSweepCPP(grid)
        sweep.set_contingency_gens(mask)
        ca = ContingencyAnalysisCPP(grid)
        ca.add_contingency_gen([trip_gen])
        for name, batch in (("ScenarioSweep", sweep), ("ContingencyAnalysis", ca)):
            with self.subTest(batch=name):
                batch.change_algorithm(AlgorithmType.NR_SparseLU)
                batch.prebalance_active_power = True
                batch.compute_gen_results = True
                batch.compute(1. * V0, _MAX_IT, _TOL)
                self.assertTrue(batch.converged_mask()[0])
                np.testing.assert_allclose(batch.get_voltages()[0], V_ref, rtol=0., atol=1e-8)
                np.testing.assert_allclose(batch.get_gen_results()[0, :, 0], p_ref, rtol=0., atol=1e-6)

    def test_scenario_sweep_matches_one_off(self):
        """a row tripping a generator: its pre-pass shares the loss on the loads and the static
        generator, holds the static generator at its max_p, and the row lands where the one-off
        path does (the generator removed, prebalance_active_power, ac_pf)"""
        grid = self._grid()
        gen_id = next(el.id for el in grid.get_generators() if el.bus_id == 1)
        lost = grid.get_generators()[gen_id].target_p_mw
        V0 = np.ones(grid.total_bus(), dtype=complex)
        n_gen = len(grid.get_generators())
        mask = np.zeros((1, n_gen), dtype=bool)
        mask[0, gen_id] = True
        sweep = ScenarioSweepCPP(grid)
        sweep.change_algorithm(AlgorithmType.NR_SparseLU)
        sweep.set_contingency_gens(mask)
        sweep.prebalance_active_power = True
        sweep.compute(1. * V0, _MAX_IT, _TOL)
        self.assertTrue(sweep.converged_mask()[0])
        ref = grid.copy()
        ref.deactivate_gen(gen_id)
        report = ref.prebalance_active_power(lost)
        self.assertEqual(report.nb_saturated, 1)
        V_ref = ref.ac_pf(1. * V0, _MAX_IT, _TOL)
        self.assertGreater(V_ref.shape[0], 0)
        V = sweep.get_voltages()[0]
        np.testing.assert_allclose(np.abs(V), np.abs(V_ref), rtol=0., atol=1e-6)
        np.testing.assert_allclose(_angles_rel(V), _angles_rel(V_ref), rtol=0., atol=1e-6)


class TestRedistributeSlackNeedsADistributedSlack(_Base):
    """A single-slack algorithm (NRSing_*, Gauss-Seidel) ignores the slack weights: every
    imbalance lands on the reference bus. The pre-pass would still write its bounded
    set-points and saturations, which the solve then does not use -- the voltages come
    out exactly as without the option while compute_physical_violations reads the
    pre-pass targets, so a unit pushed past its limit is no longer reported. The batch
    refuses the combination instead of answering for a state it did not solve."""
    def setUp(self):
        super().setUp()
        self._limits_two_clamped()

    # Gauss-Seidel needs far more iterations than the Newton-Raphson to converge
    _SINGLE_SLACK = ((AlgorithmType.NRSing_SparseLU, _MAX_IT), (AlgorithmType.GaussSeidel, 10000))

    def _check_refused(self, computer, max_iter):
        computer.prebalance_active_power = True
        with self.assertRaises(RuntimeError) as cm:
            computer.compute(1. * self.V0, max_iter, _TOL)
        self.assertIn("prebalance_active_power", str(cm.exception))
        self.assertIn("distributed slack", str(cm.exception))
        # without the option, the same algorithm runs as before
        computer.prebalance_active_power = False
        computer.compute(1. * self.V0, max_iter, _TOL)

    def _sweep(self, algo):
        sweep = ScenarioSweepCPP(self.grid)
        sweep.change_algorithm(algo)
        load_p = np.tile([l.target_p_mw for l in self.grid.get_loads()], (2, 1))
        load_p[1, 1] += 15.
        sweep.modify_load_p(load_p)
        return sweep

    def test_contingency_analysis(self):
        for algo, max_iter in self._SINGLE_SLACK:
            with self.subTest(algo=algo):
                ca = ContingencyAnalysisCPP(self.grid)
                ca.change_algorithm(algo)
                ca.add_n1(self.leaf_branch)
                self._check_refused(ca, max_iter)

    def test_scenario_sweep(self):
        for algo, max_iter in self._SINGLE_SLACK:
            with self.subTest(algo=algo):
                self._check_refused(self._sweep(algo), max_iter)

    def test_distributed_slack_algorithms_accepted(self):
        for algo in (AlgorithmType.NR_SparseLU, AlgorithmType.DC_SparseLU):
            with self.subTest(algo=algo):
                sweep = self._sweep(algo)
                sweep.prebalance_active_power = True
                sweep.compute(1. * self.V0, _MAX_IT, _TOL)


class TestRedistributeSlackRefactorFallback(unittest.TestCase):
    """A row whose pre-pass saturates a slack unit solves with that unit's weight at 0,
    a value the "n" factorization had non-zero. With KLU, whose refactorization keeps the
    pivot sequence of the base case, that zero can be a pivot: the row then failed, while
    SparseLU (it re-pivots) solved it. The batch must fall back to a numeric factorize,
    as it does for masked buses and PV / PQ switches.

    l2rpn_case14_sandbox, NR_KLU: generator 1 joins the slack of generator 5 with 2 MW of
    room each way. KLU's pivot order for this grid is what makes generator 1 the one that
    hits it (generator 0 does not)."""
    def setUp(self):
        import grid2op
        from grid2op.Parameters import Parameters
        from lightsim2grid import LightSimBackend
        if AlgorithmType.NR_KLU not in ScenarioSweepCPP(init_from_pandapower(pn.case14())).available_default_algorithms():
            self.skipTest("KLU is not available in this build")
        param = Parameters()
        param.NO_OVERFLOW_DISCONNECTION = True
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.env = grid2op.make("l2rpn_case14_sandbox", test=True, backend=LightSimBackend(), param=param)
        self.env.reset(seed=0, options={"time serie id": 0})
        self.V0 = 1. * self.env.backend.V
        grid = self.env.backend._grid.copy()
        grid.change_algorithm(AlgorithmType.NR_KLU)
        join_slack_gen(grid, 1, 1.)
        gens = grid.get_generators()
        targets = np.array([g.target_p_mw for g in gens])
        min_p = np.full(len(gens), -np.inf)
        max_p = np.full(len(gens), np.inf)
        min_p[1] = targets[1] - 2.
        max_p[1] = targets[1] + 2.
        grid.set_gen_p_limits(min_p, max_p)
        self.grid = grid
        self.load_targets = np.array([l.target_p_mw for l in grid.get_loads()])

    def tearDown(self):
        self.env.close()

    def _load_rows(self):
        # a plain row, then a load change that saturates generator 1 in either direction
        load_p = np.vstack([self.load_targets] * 3)
        load_p[1, 2] -= 20.
        load_p[2, 2] += 20.
        return load_p

    def _reference(self, load_p):
        ref = self.grid.copy()
        for load_id, p in enumerate(load_p):
            ref.change_p_load(load_id, float(p))
        lost = -float(np.sum(self.load_targets - load_p))
        if lost != 0.:
            self.assertEqual(ref.prebalance_active_power(lost).nb_saturated, 1)
        V = ref.ac_pf(1. * self.V0, _MAX_IT, 1e-8)
        self.assertGreater(V.shape[0], 0, "the one-off reference diverged")
        return V, np.asarray(ref.id_ac_solver_to_me(), dtype=int)

    def _check(self, nb_thread):
        load_p = self._load_rows()
        sweep = ScenarioSweepCPP(self.grid)
        sweep.change_algorithm(AlgorithmType.NR_KLU)
        sweep.modify_load_p(load_p)
        sweep.prebalance_active_power = True
        sweep.nb_thread = nb_thread
        sweep.compute(1. * self.V0, _MAX_IT, 1e-8)
        for row in range(load_p.shape[0]):
            with self.subTest(row=row, nb_thread=nb_thread):
                self.assertTrue(sweep.converged_mask()[row], f"row {row} did not converge")
                V_ref, buses = self._reference(load_p[row])
                got = sweep.get_voltages()[row]
                np.testing.assert_allclose(np.abs(got[buses]), np.abs(V_ref[buses]), rtol=0., atol=1e-6)
                np.testing.assert_allclose(_angles_rel(got)[buses], _angles_rel(V_ref)[buses], rtol=0., atol=1e-6)

    def test_single_thread(self):
        self._check(nb_thread=1)

    def test_threads(self):
        self._check(nb_thread=2)


class TestContingencyAnalysisPythonToggle(unittest.TestCase):
    """The python ``ContingencyAnalysis`` keeps the results of its last computation: an
    option changed after it must not hand them back unchanged. l2rpn_case14_sandbox: the
    generator of the leaf substation produces 40 MW, which its only line strands; four
    generators share the slack, one of them with 2 MW of room."""
    def setUp(self):
        import grid2op
        from lightsim2grid import LightSimBackend
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.env = grid2op.make("l2rpn_case14_sandbox", test=True, backend=LightSimBackend())
        self.env.reset(seed=0, options={"time serie id": 0})
        env = self.env
        degree = np.bincount(np.concatenate([env.line_or_to_subid, env.line_ex_to_subid]), minlength=env.n_sub)
        leaf_sub = int(np.nonzero(degree == 1)[0][0])
        self.leaf_line = int(np.nonzero((env.line_or_to_subid == leaf_sub) | (env.line_ex_to_subid == leaf_sub))[0][0])
        leaf_gen = int(np.nonzero(env.gen_to_subid == leaf_sub)[0][0])

        self.backend = env.backend
        grid = self.backend._grid
        grid.change_p_gen(leaf_gen, 40.)
        gens = grid.get_generators()
        targets = np.array([g.target_p_mw for g in gens])
        slack = [g.id for g in gens if g.id != leaf_gen and targets[g.id] > 0.]
        for gen_id in slack:
            if not gens[gen_id].is_slack:
                join_slack_gen(grid, gen_id, 1.)
        max_p = np.full(len(gens), 1e4)
        max_p[slack[0]] = targets[slack[0]] + 2.
        grid.set_gen_p_limits(np.zeros(len(gens)), max_p)

    def tearDown(self):
        self.env.close()

    def _ca(self, handle_disconnected_grid=True, prebalance_active_power=False):
        from lightsim2grid import ContingencyAnalysis
        ca = ContingencyAnalysis(self.backend)
        ca.handle_disconnected_grid = handle_disconnected_grid
        ca.prebalance_active_power = prebalance_active_power
        ca.add_single_contingency(self.leaf_line)
        return ca

    def test_redistribute_slack_changed_after_a_run(self):
        _, _, v_off = self._ca(prebalance_active_power=False).get_flows()
        _, _, v_on = self._ca(prebalance_active_power=True).get_flows()
        self.assertGreater(np.abs(v_on - v_off).max(), 1e-6, "the option changes this contingency")
        ca = self._ca(prebalance_active_power=False)
        ca.get_flows()
        ca.prebalance_active_power = True
        _, _, v_toggled = ca.get_flows()
        np.testing.assert_allclose(v_toggled, v_on, rtol=0., atol=1e-10)

    def test_handle_disconnected_grid_changed_after_a_run(self):
        _, _, v_skipped = self._ca(handle_disconnected_grid=False).get_flows()
        _, _, v_solved = self._ca(handle_disconnected_grid=True).get_flows()
        self.assertGreater(np.abs(v_solved - v_skipped).max(), 1e-6, "the option changes this contingency")
        ca = self._ca(handle_disconnected_grid=False)
        ca.get_flows()
        ca.handle_disconnected_grid = True
        _, _, v_toggled = ca.get_flows()
        np.testing.assert_allclose(v_toggled, v_solved, rtol=0., atol=1e-10)


if __name__ == "__main__":
    unittest.main()
