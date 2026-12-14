# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""
Post-contingency remedial actions in ContingencyAnalysis ("strategies", pypowsybl's operator
strategies): a strategy is one of the registered contingencies with one remedial action
played on top of it, solved in a second batch after the contingencies.

The oracle throughout is a plain, one-off powerflow on a copy of the grid: the action really
applied (``TopoAction.apply_to_gridmodel``), then the contingency's elements disconnected --
in that order, so an element both touch ends up out: the contingency wins. With
``strategy_warm_start`` the one-off solve starts where the strategy does: from the
contingency's own solve, its voltages and, with outer loops, its loops' state
(``set_outer_resume_point``).

Covered with a plain Newton-Raphson and with an algorithm running outer loops.
"""

import copy
import itertools
import os
import sys
import time
import unittest
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import grid2op  # noqa: E402
from grid2op.Parameters import Parameters  # noqa: E402

import test_outer_batch as tob  # noqa: E402
from lightsim2grid import LightSimBackend  # noqa: E402
from lightsim2grid.algorithm import DistributedSlack, ReactiveLimits  # noqa: E402
from lightsim2grid.contingencyAnalysis import (ContingencyAnalysis, OperatorStrategyResult,  # noqa: E402
                                               StrategyCondition)
from lightsim2grid.lightEnv import TopoAction, topo_action_from_grid2op  # noqa: E402
from lightsim2grid.lightsim2grid_cpp import ContingencyAnalysisCPP, ScenarioSweepCPP  # noqa: E402
from lightsim2grid.tests._slack_helpers import join_slack_gen


def _apply_strategy(grid, cont, topo):
    """the strategy's grid: the action, then the contingency (which therefore wins)"""
    act = topo
    act.check_validity(grid)
    act.apply_to_gridmodel(grid)
    _apply_contingency(grid, cont)


def _apply_contingency(grid, cont):
    n_line = len(grid.get_lines())
    for br in cont.get("branch_ids", []):
        if br < n_line:
            grid.deactivate_powerline(br)
        else:
            grid.deactivate_trafo(br - n_line)
    for gen_id in cont.get("gen_ids", []):
        grid.deactivate_gen(gen_id)
    for load_id in cont.get("load_ids", []):
        grid.deactivate_load(load_id)


def _branch_flows_ka(grid):
    return np.concatenate([grid.get_line_res1()[3], grid.get_trafo_res1()[3]])


def _line_topo(*line_ids):
    act = TopoAction()
    for line_id in line_ids:
        act.set_line_status(line_id, -1)
    return act


class _Case14Sandbox(unittest.TestCase):
    """the l2rpn_case14_sandbox grid, a plain Newton-Raphson"""

    def setUp(self):
        param = Parameters()
        param.NO_OVERFLOW_DISCONNECTION = True
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.env = grid2op.make("l2rpn_case14_sandbox", backend=LightSimBackend(), param=param, test=True)
        self.env.reset(seed=0, options={"time serie id": 0})
        self.grid = self.env.backend._grid
        self.Vinit = 1. * self.env.backend.V
        self.max_it = self.env.backend.max_it
        self.tol = 1e-10
        self.n_line = len(self.grid.get_lines())

    def tearDown(self):
        self.env.close()

    def _act(self, dict_):
        return topo_action_from_grid2op(self.env.action_space(dict_))

    def _actions(self):
        """a line opened, a busbar split, two lines opened"""
        return [
            _line_topo(7),
            # substation 4: two branches moved together to busbar 2, the power passes through it
            self._act({"set_bus": {"lines_or_id": [(6, 2)], "lines_ex_id": [(1, 2)]}}),
            self._act({"set_line_status": [(12, -1), (14, -1)]}),
        ]


class TestStrategiesPlainNR(_Case14Sandbox):
    """each strategy row is the one-off solve of its own grid"""

    CONTS = [{"branch_ids": [3]}, {"branch_ids": [5]}, {"branch_ids": [2], "gen_ids": [1]},
             {"branch_ids": [9], "load_ids": [4]}]
    # (contingency, action) pairs, deliberately not in the contingencies' order
    PAIRS = [(1, 0), (0, 2), (2, 1), (0, 0), (3, 2), (1, 1), (2, 0)]

    def _ca(self, warm=True, pairs=None, conts=None, actions=None, grid=None, nb_thread=1):
        ca = ContingencyAnalysisCPP(self.grid if grid is None else grid)
        conts = self.CONTS if conts is None else conts
        for cont in conts:
            ca.add_contingency(**cont)
        ca.set_remedial_actions(self._actions() if actions is None else actions)
        for c, a in (self.PAIRS if pairs is None else pairs):
            ca.add_strategy(a, **conts[c])
        ca.strategy_warm_start = warm
        ca.nb_thread = nb_thread
        ca.compute(self.Vinit, self.max_it, self.tol)
        return ca

    def _cont_row(self, ca, cont):
        """the row of contingency `cont` in the c++ batch (its contingencies are a sorted set)"""
        key = self._cpp_key(cont)
        return [self._cpp_key_of(c) for c in ca.my_contingencies()].index(key)

    @staticmethod
    def _cpp_key(cont):
        return tuple(tuple(sorted(cont.get(k, []))) for k in ("branch_ids", "shunt_ids", "load_ids", "gen_ids"))

    @staticmethod
    def _cpp_key_of(c):
        return tuple(tuple(sorted(c[i])) for i in range(4))

    def _reference(self, cont, topo, warm, grid=None):
        grid0 = self.grid if grid is None else grid
        if warm:
            grid_c = copy.deepcopy(grid0)
            _apply_contingency(grid_c, cont)
            v_start = grid_c.ac_pf(1. * self.Vinit, self.max_it, self.tol)
            self.assertGreater(v_start.size, 0)
        else:
            v_start = 1. * self.Vinit
        grid = copy.deepcopy(grid0)
        _apply_strategy(grid, cont, topo)
        V = grid.ac_pf(v_start, self.max_it, self.tol)
        if V.size == 0:
            return None, None, grid
        return V, _branch_flows_ka(grid), grid

    def _check(self, warm):
        ca = self._ca(warm=warm)
        rows = np.asarray(ca.get_strategy_rows())
        self.assertEqual(rows.shape[0], len(self.PAIRS))
        self.assertTrue(np.all(rows >= 0))
        self.assertTrue(all(r == "" for r in ca.get_strategy_skip_reasons()))
        sweep = ca.get_strategy_sweep()
        Vs = sweep.get_voltages()
        flows = sweep.compute_flows()
        actions = self._actions()
        nb_diverged = 0
        for k, (c, a) in enumerate(self.PAIRS):
            with self.subTest(strategy=k, contingency=c, action=a):
                ref_V, ref_flows, ref_grid = self._reference(self.CONTS[c], actions[a], warm)
                # strategy (2, 1) has no solution: the batch says so as the one-off solve does
                self.assertEqual(sweep.converged_mask()[rows[k]], ref_V is not None)
                if ref_V is None:
                    nb_diverged += 1
                    continue
                buses = np.asarray(ref_grid.id_ac_solver_to_me(), dtype=int)
                np.testing.assert_allclose(Vs[rows[k]][buses], ref_V[buses], rtol=0., atol=1e-8)
                np.testing.assert_allclose(flows[rows[k]], ref_flows, rtol=1e-7, atol=1e-8)
        self.assertEqual(nb_diverged, 1)
        return ca

    def test_cold_start_matches_one_off(self):
        self._check(warm=False)

    def test_warm_start_matches_one_off(self):
        self._check(warm=True)

    def test_warm_and_cold_reach_the_same_solution(self):
        warm = self._ca(warm=True).get_strategy_sweep()
        cold = self._ca(warm=False).get_strategy_sweep()
        ok = np.asarray(cold.converged_mask(), dtype=bool)
        np.testing.assert_array_equal(np.asarray(warm.converged_mask(), dtype=bool), ok)
        np.testing.assert_allclose(warm.get_voltages()[ok], cold.get_voltages()[ok], rtol=0., atol=1e-7)

    def test_warm_and_cold_same_angles_with_a_distributed_slack(self):
        """PR #334: a distributed slack holds the angle of one bus, the reference, at where the
        row starts. A warm strategy started from its contingency's solution, whose angles are
        measured from the contingency analysis' reference, while the strategies' batch may
        pick another angle reference as its own: there the warm row kept its contingency's angle,
        the cold one the batch seed's, and the whole solution came out turned by a constant
        angle. Same flows, other voltages: not "the same solution" the docs promise."""
        from lightsim2grid.algorithm import AlgorithmType
        acts = [_line_topo(7), _line_topo(12, 14)]
        pairs = [(c, a) for c in range(len(self.CONTS)) for a in range(len(acts))]
        # each slack bus in turn has the largest weight
        for w0, w5 in ((2., 1.), (1., 2.)):
            with self.subTest(w0=w0, w5=w5):
                grid = copy.deepcopy(self.grid)
                grid.change_algorithm(AlgorithmType.NR_KLU)
                join_slack_gen(grid, 0, w0)
                join_slack_gen(grid, 5, w5)
                warm = self._ca(warm=True, pairs=pairs, actions=acts, grid=grid).get_strategy_sweep()
                cold = self._ca(warm=False, pairs=pairs, actions=acts, grid=grid).get_strategy_sweep()
                self.assertTrue(np.all(cold.converged_mask()))
                self.assertTrue(np.all(warm.converged_mask()))
                np.testing.assert_allclose(warm.compute_flows(), cold.compute_flows(), rtol=0., atol=1e-7)
                np.testing.assert_allclose(warm.get_voltages(), cold.get_voltages(), rtol=0., atol=1e-7)

    def test_the_contingencies_are_unchanged(self):
        """adding strategies does not change what the contingencies give"""
        with_strat = self._ca()
        without = ContingencyAnalysisCPP(self.grid)
        for cont in self.CONTS:
            without.add_contingency(**cont)
        without.compute(self.Vinit, self.max_it, self.tol)
        np.testing.assert_array_equal(with_strat.get_voltages(), without.get_voltages())

    def test_one_symbolic_analysis_for_all_strategies(self):
        ca = self._ca()
        self.assertEqual(ca.get_strategy_sweep().get_linear_solver_stats().nb_analyze, 1)

    def test_strategy_registers_its_contingency(self):
        """a strategy on a contingency not yet registered adds it"""
        ca = ContingencyAnalysisCPP(self.grid)
        ca.add_contingency(branch_ids=[3])
        ca.set_remedial_actions(self._actions())
        ca.add_strategy(0, branch_ids=[5])
        self.assertEqual(len(ca.my_contingencies()), 2)
        self.assertEqual(ca.nb_strategies(), 1)
        ca.add_strategy(0, branch_ids=[5])  # twice: once
        self.assertEqual(ca.nb_strategies(), 1)
        ca.compute(self.Vinit, self.max_it, self.tol)
        self.assertGreaterEqual(ca.get_strategy_rows()[0], 0)

    def test_contingency_wins(self):
        """an action touching an element the contingency trips leaves it out, the rest applies"""
        line_c = 3
        # PR #334: for the reconnection, line_c is out in the base grid. In service, putting it
        # back changes nothing: resolving the action against the grid drops it before the
        # contingency is looked at, and the sub-test passed whatever the contingency did of it.
        grid_off = copy.deepcopy(self.grid)
        grid_off.deactivate_powerline(line_c)
        cases = [
            # reconnect what the contingency opens, and open another line
            (grid_off, self._act({"set_line_status": [(line_c, 1), (7, -1)]})),
            # move the contingency's line end to busbar 2, along with another branch
            (self.grid, self._act({"set_bus": {"lines_or_id": [(6, 2), (line_c, 2)], "lines_ex_id": [(1, 2)]}})),
        ]
        conts = [{"branch_ids": [line_c]}]
        for a, (grid, act) in enumerate(cases):
            with self.subTest(action=a):
                ca = self._ca(warm=False, pairs=[(0, 0)], conts=conts, actions=[act], grid=grid)
                sweep = ca.get_strategy_sweep()
                row = ca.get_strategy_rows()[0]
                self.assertTrue(sweep.converged_mask()[row])
                ref_V, ref_flows, ref_grid = self._reference(conts[0], act, warm=False, grid=grid)
                buses = np.asarray(ref_grid.id_ac_solver_to_me(), dtype=int)
                np.testing.assert_allclose(sweep.get_voltages()[row][buses], ref_V[buses], rtol=0., atol=1e-8)
                self.assertEqual(sweep.compute_flows()[row][line_c], 0.)
                np.testing.assert_allclose(sweep.compute_flows()[row], ref_flows, rtol=1e-7, atol=1e-8)

    def test_contingency_wins_on_a_busbar_it_empties(self):
        """PR #334: the action moves every element of a busbar to the other one, the end of the
        line the contingency trips included. The tripped end stays out, so the busbar is left
        empty, as in the one-off solve. It was counted as still standing there: the busbar,
        cut off with nothing on it, read as a split and the strategy was not simulated."""
        cases = {
            # substation 9: load 6, line 12's origin, line 10's extremity
            "the rest of the action applies": (
                {"branch_ids": [12]},
                self._act({"set_bus": {"loads_id": [(6, 2)], "lines_or_id": [(12, 2)], "lines_ex_id": [(10, 2)]}})),
            # substation 7: generator 4 and line 18's extremity, both tripped: nothing of the
            # action is left, the busbar is emptied all the same
            "nothing of the action is left": (
                {"branch_ids": [18], "gen_ids": [4]},
                self._act({"set_bus": {"generators_id": [(4, 2)], "lines_ex_id": [(18, 2)]}})),
        }
        for name, (cont, act) in cases.items():
            with self.subTest(name):
                ca = self._ca(warm=False, pairs=[(0, 0)], conts=[cont], actions=[act])
                row = ca.get_strategy_rows()[0]
                self.assertGreaterEqual(row, 0)
                sweep = ca.get_strategy_sweep()
                ref_V, ref_flows, ref_grid = self._reference(cont, act, warm=False)
                self.assertIsNotNone(ref_V)
                self.assertTrue(sweep.converged_mask()[row])
                buses = np.asarray(ref_grid.id_ac_solver_to_me(), dtype=int)
                np.testing.assert_allclose(sweep.get_voltages()[row][buses], ref_V[buses], rtol=0., atol=1e-8)
                np.testing.assert_allclose(sweep.compute_flows()[row], ref_flows, rtol=1e-7, atol=1e-8)

    def test_contingency_wins_over_a_half_open_branch_put_back(self):
        """PR #334: the action puts back a line open at one end in the base grid, which the
        contingency trips. Closing that end is not supported, but the contingency wins: the line
        stays out and the rest of the action applies. The placement was checked on the action
        before the contingency was looked at, and the whole compute() raised."""
        half_open = 5
        grid = copy.deepcopy(self.grid)
        # one end opened alone: with synch_status_both_side the other end would follow
        grid.set_synch_status_both_side(False)
        grid.deactivate_powerline_side2(half_open)
        grid.set_synch_status_both_side(True)
        self.assertTrue(grid.get_lines_status()[half_open])
        conts = [{"branch_ids": [half_open]}]
        act = self._act({"set_line_status": [(half_open, 1), (7, -1)]})
        ca = self._ca(warm=False, pairs=[(0, 0)], conts=conts, actions=[act], grid=grid)
        row = ca.get_strategy_rows()[0]
        sweep = ca.get_strategy_sweep()
        self.assertTrue(sweep.converged_mask()[row])
        ref_V, ref_flows, ref_grid = self._reference(conts[0], act, warm=False, grid=grid)
        buses = np.asarray(ref_grid.id_ac_solver_to_me(), dtype=int)
        np.testing.assert_allclose(sweep.get_voltages()[row][buses], ref_V[buses], rtol=0., atol=1e-8)
        np.testing.assert_allclose(sweep.compute_flows()[row], ref_flows, rtol=1e-7, atol=1e-8)

    def test_an_action_the_batch_cannot_play_leaves_only_its_strategy_out(self):
        """PR #334: an action the strategies' batch does not support yet raised out of compute(),
        losing the contingencies and every other strategy. Only its own strategy is left out now:
        reported BATCH_UNSUPPORTED with the reason, as a contingency the batch does not support
        is. Two such actions, refused at two stages of the batch: one puts a generator back on
        the angle reference bus, the other puts a generator back on a bus another one holds at
        another magnitude. (Moving a generator that takes part in the slack was the first one
        until the slack refactor's step 3a: it is played now.)"""
        ref_grid = copy.deepcopy(self.grid)
        ref_bus = ref_grid.get_angle_ref_bus()
        on_ref = [g for g in range(len(ref_grid.get_generators())) if ref_grid.get_generators()[g].bus_id == ref_bus]
        self.assertTrue(on_ref)
        others = [g for g in range(len(ref_grid.get_generators())) if g not in on_ref]
        join_slack_gen(ref_grid, others[0], 0.5)  # a unit left to take the balancing
        ref_grid.deactivate_gen(on_ref[0])
        back_on_ref = self._act({"set_bus": {"generators_id": [(on_ref[0], 1)]}})
        # generators 2 and 3 share a bus: 3 off, with a set-point of its own
        vm_grid = copy.deepcopy(self.grid)
        vm_grid.change_v_gen(3, vm_grid.get_generators()[2].target_vm_pu + 0.02)
        vm_grid.deactivate_gen(3)
        back = self._act({"set_bus": {"generators_id": [(3, 1)]}})
        for name, grid, act, why in (("generator back on the angle reference", ref_grid, back_on_ref, "angle reference"),
                                     ("two set-points on a bus", vm_grid, back, "one magnitude")):
            with self.subTest(name):
                self._check_left_out(grid, act, why)

    def _check_left_out(self, grid, refused, why):
        conts = [{"branch_ids": [3]}, {"branch_ids": [5]}]
        acts = [refused, _line_topo(7)]
        pairs = [(0, 0), (1, 1), (0, 1)]
        ca = self._ca(warm=False, pairs=pairs, conts=conts, actions=acts, grid=grid)

        # the contingencies: as without strategies
        alone = ContingencyAnalysisCPP(grid)
        for cont in conts:
            alone.add_contingency(**cont)
        alone.compute(self.Vinit, self.max_it, self.tol)
        np.testing.assert_array_equal(ca.converged_mask(), alone.converged_mask())
        np.testing.assert_allclose(ca.get_voltages(), alone.get_voltages(), rtol=0., atol=1e-12)

        rows = ca.get_strategy_rows()
        self.assertTrue(all(r >= 0 for r in rows))
        self.assertTrue(all(r == "" for r in ca.get_strategy_skip_reasons()))
        sweep = ca.get_strategy_sweep()
        # the refused one
        self.assertFalse(sweep.converged_mask()[rows[0]])
        self.assertIn(why, sweep.get_batch_unsupported_reasons()[rows[0]])
        # the others: the one-off solves
        for k in (1, 2):
            c, a = pairs[k]
            self.assertEqual(sweep.get_batch_unsupported_reasons()[rows[k]], "")
            self.assertTrue(sweep.converged_mask()[rows[k]])
            ref_V, ref_flows, ref_grid = self._reference(conts[c], acts[a], warm=False, grid=grid)
            buses = np.asarray(ref_grid.id_ac_solver_to_me(), dtype=int)
            np.testing.assert_allclose(sweep.get_voltages()[rows[k]][buses], ref_V[buses], rtol=0., atol=1e-8)
            np.testing.assert_allclose(sweep.compute_flows()[rows[k]], ref_flows, rtol=1e-7, atol=1e-8)

    def test_condition_any_violation(self):
        """only the strategies of a contingency that converged and left a violation are solved"""
        watched = 4
        probe = ContingencyAnalysisCPP(self.grid)
        for cont in self.CONTS:
            probe.add_contingency(**cont)
        probe.compute(self.Vinit, self.max_it, self.tol)
        amps = np.abs(np.asarray(probe.compute_flows())[:, watched])
        # a limit half of the contingencies exceed
        limit = float(np.sort(amps)[len(amps) // 2]) * (1. - 1e-6)
        grid = copy.deepcopy(self.grid)
        n_trafo = len(grid.get_trafos())
        lim = np.full(self.n_line, np.nan)
        lim[watched] = limit
        grid.set_line_current_limit_side1(lim)
        grid.set_line_current_limit_side2(np.full(self.n_line, np.nan))
        grid.set_trafo_current_limit_side1(np.full(n_trafo, np.nan))
        grid.set_trafo_current_limit_side2(np.full(n_trafo, np.nan))

        ca = ContingencyAnalysisCPP(grid, True)
        for cont in self.CONTS:
            ca.add_contingency(**cont)
        ca.set_remedial_actions(self._actions())
        for c, a in self.PAIRS:
            ca.add_strategy(a, **self.CONTS[c])
        ca.strategy_condition = StrategyCondition.ANY_VIOLATION
        ca.compute(self.Vinit, self.max_it, self.tol)
        violations = ca.get_violations()
        rows = np.asarray(ca.get_strategy_rows())
        reasons = ca.get_strategy_skip_reasons()
        nb_sim = 0
        for k, (c, _) in enumerate(self.PAIRS):
            cont_row = self._cont_row(ca, self.CONTS[c])
            expected = bool(ca.converged_mask()[cont_row]) and len(violations[cont_row]) > 0
            with self.subTest(strategy=k):
                self.assertEqual(rows[k] >= 0, expected)
                self.assertEqual(reasons[k] == "", expected)
            nb_sim += expected
        self.assertGreater(nb_sim, 0)
        self.assertLess(nb_sim, len(self.PAIRS))
        # the strategies solved there are the ones ALWAYS solves
        ca.strategy_condition = StrategyCondition.ALWAYS
        ca.compute(self.Vinit, self.max_it, self.tol)
        rows_all = np.asarray(ca.get_strategy_rows())
        V_all = ca.get_strategy_sweep().get_voltages()
        ca.strategy_condition = StrategyCondition.ANY_VIOLATION
        ca.compute(self.Vinit, self.max_it, self.tol)
        V_some = ca.get_strategy_sweep().get_voltages()
        for k in np.where(rows >= 0)[0]:
            np.testing.assert_allclose(V_some[rows[k]], V_all[rows_all[k]], rtol=0., atol=1e-10)

    def test_any_violation_needs_the_violations(self):
        ca = ContingencyAnalysisCPP(self.grid)
        ca.add_contingency(branch_ids=[3])
        ca.set_remedial_actions(self._actions())
        ca.add_strategy(0, branch_ids=[3])
        ca.strategy_condition = StrategyCondition.ANY_VIOLATION
        with self.assertRaises(RuntimeError):
            ca.compute(self.Vinit, self.max_it, self.tol)

    def test_single_side_contingency_is_skipped(self):
        ca = ContingencyAnalysisCPP(self.grid)
        ca.set_remedial_actions(self._actions())
        ca.add_strategy(0, branch_ids_side1=[3])
        ca.add_strategy(0, branch_ids=[5])
        ca.compute(self.Vinit, self.max_it, self.tol)
        rows = ca.get_strategy_rows()
        reasons = ca.get_strategy_skip_reasons()
        self.assertEqual(rows[0], -1)
        self.assertNotEqual(reasons[0], "")
        self.assertGreaterEqual(rows[1], 0)

    def test_no_strategy_no_sweep(self):
        ca = ContingencyAnalysisCPP(self.grid)
        ca.add_contingency(branch_ids=[3])
        ca.compute(self.Vinit, self.max_it, self.tol)
        self.assertFalse(ca.has_strategy_sweep())
        with self.assertRaises(RuntimeError):
            ca.get_strategy_sweep()

    def test_an_action_id_out_of_range_is_refused(self):
        ca = ContingencyAnalysisCPP(self.grid)
        ca.set_remedial_actions(self._actions())
        with self.assertRaises((RuntimeError, IndexError, ValueError)):
            ca.add_strategy(len(self._actions()), branch_ids=[3])
        ca.add_strategy(2, branch_ids=[3])
        with self.assertRaises((RuntimeError, IndexError, ValueError)):
            ca.set_remedial_actions(self._actions()[:1])  # strategy 0 names action 2

    def test_invalid_action_is_refused(self):
        ca = ContingencyAnalysisCPP(self.grid)
        with self.assertRaises((RuntimeError, ValueError, IndexError)):
            ca.set_remedial_actions([_line_topo(self.n_line + len(self.grid.get_trafos()) + 5)])

    def test_dc_is_refused(self):
        from lightsim2grid.algorithm import AlgorithmType
        ca = ContingencyAnalysisCPP(self.grid)
        ca.set_remedial_actions(self._actions())
        ca.add_strategy(0, branch_ids=[3])
        ca.change_algorithm(AlgorithmType.DC_SparseLU)
        with self.assertRaises(RuntimeError):
            ca.compute(self.Vinit, self.max_it, self.tol)

    def test_two_threads(self):
        one = self._ca()
        ca = ContingencyAnalysisCPP(self.grid)
        for cont in self.CONTS:
            ca.add_contingency(**cont)
        ca.set_remedial_actions(self._actions())
        for c, a in self.PAIRS:
            ca.add_strategy(a, **self.CONTS[c])
        ca.nb_thread = 2
        ca.compute(self.Vinit, self.max_it, self.tol)
        np.testing.assert_allclose(ca.get_strategy_sweep().get_voltages(),
                                   one.get_strategy_sweep().get_voltages(), rtol=0., atol=1e-10)

    def test_two_threads_when_the_contingencies_take_out_every_action(self):
        """PR #334: each strategy's action only moves, to an empty busbar, the line its own
        contingency trips, so nothing of it is left. The busbars the actions name are still in
        the solver labelling, empty, masked by the member algorithm alone: the batch did not run
        the masked loop, and the workers of a multi-threaded run never masked them -- singular."""
        conts = [{"branch_ids": [3]}, {"branch_ids": [5]}]
        acts = [self._act({"set_bus": {"lines_or_id": [(3, 2)]}}),
                self._act({"set_bus": {"lines_or_id": [(5, 2)]}})]
        for nb_thread in (1, 2):
            with self.subTest(nb_thread=nb_thread):
                ca = self._ca(warm=False, pairs=[(0, 0), (1, 1)], conts=conts, actions=acts, nb_thread=nb_thread)
                sweep = ca.get_strategy_sweep()
                for k in range(2):
                    row = ca.get_strategy_rows()[k]
                    self.assertTrue(sweep.converged_mask()[row])
                    ref_V, ref_flows, ref_grid = self._reference(conts[k], acts[k], warm=False)
                    buses = np.asarray(ref_grid.id_ac_solver_to_me(), dtype=int)
                    np.testing.assert_allclose(sweep.get_voltages()[row][buses], ref_V[buses], rtol=0., atol=1e-8)
                    np.testing.assert_allclose(sweep.compute_flows()[row], ref_flows, rtol=1e-7, atol=1e-8)

    def test_clear_strategies(self):
        ca = self._ca()
        ca.clear_strategies()
        self.assertEqual(ca.nb_strategies(), 0)
        ca.compute(self.Vinit, self.max_it, self.tol)
        self.assertFalse(ca.has_strategy_sweep())


class TestRowSeeds(_Case14Sandbox):
    """ScenarioSweep.set_row_seeds: a row started from its own solution has nothing left to do"""

    def test_a_row_seeded_with_its_solution(self):
        acts = self._actions()
        sweep = ScenarioSweepCPP(self.grid)
        sweep.set_topo_actions(acts)
        sweep.compute(self.Vinit, self.max_it, self.tol)
        Vs = sweep.get_voltages()
        nb_it_cold = np.asarray(sweep.get_row_nb_iter())

        seeded = ScenarioSweepCPP(self.grid)
        seeded.set_topo_actions(acts)
        from lightsim2grid.lightsim2grid_cpp import BatchRowSeed
        seeds = []
        for row in range(len(acts)):
            seed = BatchRowSeed()
            seed.V = Vs[row]
            seeds.append(seed)
        seeded.set_row_seeds(seeds, list(range(len(acts))))
        seeded.compute(self.Vinit, self.max_it, self.tol)
        np.testing.assert_allclose(seeded.get_voltages(), Vs, rtol=0., atol=1e-10)
        self.assertTrue(np.all(np.asarray(seeded.get_row_nb_iter()) < nb_it_cold))

    def test_a_seed_hole_starts_from_the_n_solve(self):
        """PR #334: a bus a seed gives no value for starts from the batch's seed, which with
        init_from_n_powerflow is the "n" solve's voltages. The seeds were put on the solver
        labelling before that solve replaced the caller's Vinit, so such a bus started from the
        caller's Vinit instead. A seed with no value at all must start its row where an
        unseeded row starts: same iterations, same voltages."""
        from lightsim2grid.lightsim2grid_cpp import BatchRowSeed
        # two rows, both the "n" case: one started from the "n" solve has nothing left to do
        sweep = ScenarioSweepCPP(self.grid)
        sweep.init_from_n_powerflow = True
        seed = BatchRowSeed()
        seed.V = np.full(self.grid.total_bus(), np.nan + 1j * np.nan)
        sweep.set_row_seeds([seed], [-1, 0])
        # a flat start: far from the "n" solve
        sweep.compute(np.ones(self.grid.total_bus(), dtype=complex), self.max_it, self.tol)
        self.assertTrue(np.all(sweep.converged_mask()))
        nb_it = np.asarray(sweep.get_row_nb_iter())
        self.assertEqual(nb_it[1], nb_it[0])
        np.testing.assert_allclose(sweep.get_voltages()[1], sweep.get_voltages()[0], rtol=0., atol=1e-12)


class TestStrategiesOuterLoops(unittest.TestCase):
    """the same, with an algorithm running outer loops (ReactiveLimits and DistributedSlack on
    case14 short of reactive power): a warm strategy resumes its contingency's loops"""

    MAX_IT = tob.MAX_IT
    TOL = tob.TOL
    # tight: a resumed solve and a cold one stop at the same point
    P_MISMATCH_MW = 1e-6
    CONTS = [{"branch_ids": [3]}, {"branch_ids": [5]}, {"branch_ids": [2], "gen_ids": [1]},
             {"branch_ids": [9], "load_ids": [4]}]
    PAIRS = [(1, 0), (0, 2), (2, 1), (0, 0), (3, 2), (2, 2), (3, 0)]

    def _make_grid(self):
        grid = tob._grid(distributed=True)
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=self.P_MISMATCH_MW))
        grid.add_outer_loop(ReactiveLimits())
        return grid

    def setUp(self):
        self.grid = self._make_grid()
        self.v0 = tob._v0(self.grid)

    @staticmethod
    def _actions():
        return [_line_topo(7), _line_topo(12, 14), _line_topo(15)]

    # whether the batch shares what a contingency loses before its first solve
    # (prebalance_active_power): a warm strategy then must not share its contingency's loss again
    REDISTRIBUTE = False

    def _ca(self, warm, nb_thread=1):
        ca = ContingencyAnalysisCPP(self.grid)
        ca.prebalance_active_power = self.REDISTRIBUTE
        for cont in self.CONTS:
            ca.add_contingency(**cont)
        ca.set_remedial_actions(self._actions())
        for c, a in self.PAIRS:
            ca.add_strategy(a, **self.CONTS[c])
        ca.strategy_warm_start = warm
        ca.nb_thread = nb_thread
        ca.compute_gen_results = True
        ca.compute(self.v0, self.MAX_IT, self.TOL)
        return ca

    def test_the_batch_runs_outer_loops(self):
        ca = self._ca(warm=True)
        self.assertTrue(ca.get_algo_name().startswith("NROuter"))
        sweep = ca.get_strategy_sweep()
        self.assertTrue(sweep.get_algo_name().startswith("NROuter"))
        self.assertGreater(sum(r.nb_outer_iterations for r in sweep.get_outer_results()), 0)

    def _reference(self, cont, topo, warm):
        if warm:
            grid_c = self._make_grid()
            _apply_contingency(grid_c, cont)
            v_start = grid_c.ac_pf(1. * self.v0, self.MAX_IT, self.TOL)
            self.assertGreater(v_start.size, 0)
            point = grid_c.get_outer_resume_point()
            grid = grid_c
            act = topo
            act.check_validity(grid)
            act.apply_to_gridmodel(grid)
            _apply_contingency(grid, cont)
            grid.set_outer_resume_point(point)
        else:
            v_start = 1. * self.v0
            grid = self._make_grid()
            _apply_strategy(grid, cont, topo)
        V = grid.ac_pf(v_start, self.MAX_IT, self.TOL)
        self.assertGreater(V.size, 0, "the reference itself diverged")
        return V, grid

    def _check(self, warm, nb_thread=1):
        ca = self._ca(warm=warm, nb_thread=nb_thread)
        rows = np.asarray(ca.get_strategy_rows())
        self.assertTrue(np.all(rows >= 0))
        sweep = ca.get_strategy_sweep()
        Vs = sweep.get_voltages()
        gens = sweep.get_gen_results()
        actions = self._actions()
        for k, (c, a) in enumerate(self.PAIRS):
            with self.subTest(strategy=k, contingency=c, action=a):
                self.assertTrue(sweep.converged_mask()[rows[k]])
                ref_V, ref_grid = self._reference(self.CONTS[c], actions[a], warm)
                buses = np.asarray(ref_grid.id_ac_solver_to_me(), dtype=int)
                np.testing.assert_allclose(Vs[rows[k]][buses], ref_V[buses], rtol=0., atol=1e-6)
                ref_p = np.asarray(ref_grid.get_gen_res()[0])
                got_p = np.asarray(gens[0][rows[k]]) if isinstance(gens, tuple) else np.asarray(gens[rows[k]])[:, 0]
                on = np.isfinite(ref_p) & (np.abs(ref_p) > 0.)
                np.testing.assert_allclose(got_p[on], ref_p[on], rtol=0., atol=1e-6)

    def test_cold_start_matches_one_off(self):
        self._check(warm=False)

    def test_warm_start_matches_one_off_resumed(self):
        self._check(warm=True)

    def test_warm_start_two_threads(self):
        self._check(warm=True, nb_thread=2)

    def test_warm_and_cold_reach_the_same_solution(self):
        warm = self._ca(warm=True).get_strategy_sweep()
        cold = self._ca(warm=False).get_strategy_sweep()
        np.testing.assert_allclose(warm.get_voltages(), cold.get_voltages(), rtol=0., atol=1e-5)

    def test_warm_start_does_less_work(self):
        warm = self._ca(warm=True).get_strategy_sweep().get_outer_results()
        cold = self._ca(warm=False).get_strategy_sweep().get_outer_results()
        self.assertLess(sum(r.nb_nr_iterations for r in warm), sum(r.nb_nr_iterations for r in cold))

    def test_lost_power_not_shared_twice(self):
        """a contingency tripping a generator: its strategy, resumed, does not re-share the lost
        power its contingency's loops already shared -- the total production matches the cold
        strategy's"""
        warm = self._ca(warm=True)
        cold = self._ca(warm=False)
        k = self.PAIRS.index((2, 1))
        rw = warm.get_strategy_rows()[k]
        rc = cold.get_strategy_rows()[k]
        gw = warm.get_strategy_sweep().get_gen_results()
        gc = cold.get_strategy_sweep().get_gen_results()
        pw = np.asarray(gw[0][rw]) if isinstance(gw, tuple) else np.asarray(gw[rw])[:, 0]
        pc = np.asarray(gc[0][rc]) if isinstance(gc, tuple) else np.asarray(gc[rc])[:, 0]
        self.assertAlmostEqual(float(np.nansum(pw)), float(np.nansum(pc)), delta=1e-2)


class TestStrategiesOuterLoopsRedistributeSlack(TestStrategiesOuterLoops):
    """the same with prebalance_active_power: the contingency's loss is shared before its first
    solve; a strategy resumed from it starts with that loss already shared"""
    REDISTRIBUTE = True

    @staticmethod
    def _shares_lost_p(outer_results):
        return [dict(r.decisions_taken).get("DistributedSlack/SHARE_LOST_P", 0) > 0 for r in outer_results]

    def test_a_warm_strategy_does_not_share_the_loss_again(self):
        """the load contingency's loss is shared by its own row; its strategies, resumed from
        it, start with it shared -- the cold ones share it themselves"""
        k = self.PAIRS.index((3, 0))
        warm = self._ca(warm=True)
        self.assertTrue(any(self._shares_lost_p(warm.get_outer_results())))
        row = warm.get_strategy_rows()[k]
        self.assertFalse(self._shares_lost_p(warm.get_strategy_sweep().get_outer_results())[row])
        cold = self._ca(warm=False)
        row = cold.get_strategy_rows()[k]
        self.assertTrue(self._shares_lost_p(cold.get_strategy_sweep().get_outer_results())[row])


class TestStrategiesPython(_Case14Sandbox):
    """the grid2op-facing ContingencyAnalysis"""

    def _ca(self):
        ca = ContingencyAnalysis(self.env, compute_limit_violations=True)
        ca.add_single_contingency(5, name="five")
        ca.add_single_contingency(3, name="three")
        ca.add_contingency(lines=[2], gens=[1], name="two_and_gen")
        return ca

    def _g2op_actions(self):
        return [self.env.action_space({"set_line_status": [(7, -1)]}),
                self.env.action_space({"set_bus": {"lines_or_id": [(6, 2)], "lines_ex_id": [(1, 2)]}}),
                self.env.action_space({"set_line_status": [(12, -1), (14, -1)]})]

    def test_run_reports_the_strategies(self):
        ca = self._ca()
        ca.set_remedial_actions(self._g2op_actions())
        ca.add_strategy(0, 1, name="s0")
        ca.add_strategy("three", 0)
        ca.add_strategies([2, 2], [2, 0])
        ca.add_strategy(0, 1)  # again: ignored
        self.assertEqual(ca.nb_strategies, 4)
        res = ca.run()
        strat = res.operator_strategy_results
        self.assertEqual(len(strat), 4)
        self.assertTrue(all(isinstance(s, OperatorStrategyResult) for s in strat))
        self.assertEqual([s.contingency_index for s in strat], [0, 1, 2, 2])
        self.assertEqual([s.contingency_name for s in strat], ["five", "three", "two_and_gen", "two_and_gen"])
        self.assertEqual([s.action_id for s in strat], [1, 0, 2, 0])
        self.assertEqual(strat[0].strategy_name, "s0")
        self.assertTrue(all(s.simulated and s.converged for s in strat))

        mws, amps, vs = ca.get_strategy_flows()
        self.assertEqual(vs.shape[0], 4)
        # strategy 1: line 3 out, then line 7 out
        grid = copy.deepcopy(self.grid)
        _apply_strategy(grid, {"branch_ids": [3]}, _line_topo(7))
        V = grid.ac_pf(1. * self.Vinit, self.max_it, self.tol)
        buses = np.asarray(grid.id_ac_solver_to_me(), dtype=int)
        np.testing.assert_allclose(vs[1][buses], V[buses], rtol=0., atol=1e-6)
        np.testing.assert_allclose(amps[1], 1e3 * _branch_flows_ka(grid), rtol=1e-5, atol=1e-5)

    def test_bad_references_are_refused(self):
        ca = self._ca()
        ca.set_remedial_actions(self._g2op_actions())
        with self.assertRaises(RuntimeError):
            ca.add_strategy(3, 0)
        with self.assertRaises(RuntimeError):
            ca.add_strategy("nope", 0)
        with self.assertRaises(RuntimeError):
            ca.add_strategy(0, 3)
        with self.assertRaises(RuntimeError):
            ca.add_strategies([0, 1], [0])

    def test_actions_given_as_a_generator(self):
        """PR #334: set_remedial_actions read `actions` once to convert them, then stored
        `list(actions)`. A one-shot iterator was exhausted by then: the c++ side held every
        action, the Python side none, and add_strategy refused them all."""
        ca = self._ca()
        ca.set_remedial_actions(act for act in self._g2op_actions())
        self.assertEqual(len(ca.remedial_actions), len(self._g2op_actions()))
        ca.add_strategy(0, 0)
        ca.add_strategy(1, 2)
        res = ca.run()
        self.assertEqual([s.action_id for s in res.operator_strategy_results], [0, 2])
        self.assertTrue(all(s.simulated and s.converged for s in res.operator_strategy_results))

    def test_registering_strategies_scales_linearly(self):
        """PR #334: registering a strategy compared it with every strategy already registered,
        in Python and again in C++, so registering n strategies took a time growing as n^2 --
        minutes for the every-contingency x every-action grid add_strategies' docstring shows.
        4x more strategies must take about 4x longer, not about 16x: the ratio is checked
        against twice the linear one, on the fastest of three runs."""
        conts = list(itertools.combinations(range(self.n_line), 2))

        def python_side(nb_act):
            ca = ContingencyAnalysis(self.env)
            for cont in conts:
                ca.add_contingency(lines=list(cont))
            ca.set_remedial_actions([_line_topo(a % self.n_line) for a in range(nb_act)])
            c_idx, a_idx = np.meshgrid(np.arange(len(conts)), np.arange(nb_act), indexing="ij")
            beg = time.perf_counter()
            ca.add_strategies(c_idx.ravel(), a_idx.ravel())
            res = time.perf_counter() - beg
            self.assertEqual(ca.nb_strategies, len(conts) * nb_act)
            return res

        def cpp_side(nb_act):
            ca = ContingencyAnalysisCPP(self.grid)
            ca.set_remedial_actions([_line_topo(a % self.n_line) for a in range(nb_act)])
            args = [list(cont) for cont in conts]
            beg = time.perf_counter()
            for cont in args:
                for a in range(nb_act):
                    ca.add_strategy(a, branch_ids=cont)
            res = time.perf_counter() - beg
            self.assertEqual(ca.nb_strategies(), len(conts) * nb_act)
            return res

        for name, register, nb_act in (("python", python_side, 20), ("c++", cpp_side, 40)):
            with self.subTest(name):
                small = min(register(nb_act) for _ in range(3))
                big = min(register(4 * nb_act) for _ in range(3))
                self.assertLess(big / small, 8., f"{name}: {small:.4f}s, then {big:.4f}s for 4x more strategies")

    def test_condition_as_string(self):
        ca = self._ca()
        ca.strategy_condition = "any_violation"
        self.assertEqual(ca.strategy_condition, StrategyCondition.ANY_VIOLATION)
        with self.assertRaises(ValueError):
            ca.strategy_condition = "sometimes"

    def test_a_skipped_strategy_is_reported(self):
        ca = self._ca()
        ca.set_remedial_actions(self._g2op_actions())
        ca.add_strategy(0, 0)
        ca.add_strategy(1, 0)
        ca.strategy_condition = StrategyCondition.ANY_VIOLATION
        # simulated: the strategies of a contingency that left a violation, whichever they are
        res = ca.run()
        n_viol = [len(r.limit_violations) for r in res.post_contingency_results]
        for s in res.operator_strategy_results:
            expected = n_viol[s.contingency_index] > 0
            self.assertEqual(s.simulated, expected)
            self.assertEqual(s.skip_reason == "", expected)
        _, _, vs = ca.get_strategy_flows()
        for s in res.operator_strategy_results:
            if not s.simulated:
                self.assertTrue(np.all(np.isnan(vs[s.strategy_index])))

    def test_clear(self):
        ca = self._ca()
        ca.set_remedial_actions(self._g2op_actions())
        ca.add_strategy(0, 0)
        ca.clear_strategies()
        self.assertEqual(ca.nb_strategies, 0)
        self.assertEqual(ca.run().operator_strategy_results, [])
        ca.add_strategy(0, 0)
        ca.clear()
        self.assertEqual(ca.nb_strategies, 0)
        self.assertEqual(ca.remedial_actions, [])


if __name__ == "__main__":
    unittest.main()
