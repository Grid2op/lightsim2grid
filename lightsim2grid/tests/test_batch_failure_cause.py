# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""issue #314: a batch row whose solve ran and did not converge was reported as
``LimitViolationType.DIVERGENCE`` whatever the reason -- a state the outer loops' realistic-voltage
check rejected (the Newton converged), an outer loop that failed, a linear solver failure. The
row's GRID entry now names the cause the algorithm gave (UNREALISTIC_STATE, OUTER_LOOP_FAILED,
SOLVER_FAILED), DIVERGENCE being kept for a genuine non-convergence; an unrealistic state also
names the buses outside the band; and ``get_row_errors()`` gives the algorithm's ErrorType per
row, without the limit violations."""

import os
import sys
import unittest
import warnings

import numpy as np
import pandapower.networks as pn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lightsim2grid.network import init_from_pandapower
from lightsim2grid.algorithm import ErrorType
from lightsim2grid.lightsim2grid_cpp import (ContingencyAnalysisCPP, ScenarioSweepCPP, DistributedSlack,
                                             LimitViolationType, ViolationElementType, ViolationCategory)
from lightsim2grid.tests._slack_helpers import set_gens_can_join

try:
    from lightsim2grid.algorithm import NROuter_KLU  # noqa: F401
    OUTER = "NROuter_KLU"
    PLAIN = "NR_KLU"
except ImportError:
    OUTER = "NROuter_SparseLU"
    PLAIN = "NR_SparseLU"

MAX_IT = 30
TOL = 1e-8
# the lowest voltage of case14's "n" solve is above it, the one of its line 2 contingency is not
MIN_REALISTIC = 0.97
TRIPPED_LINE = 2


def _case14(algo):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        grid = init_from_pandapower(pn.case14())
    grid.change_algorithm(algo)
    return grid


def _v0(grid):
    return np.full(grid.total_bus(), 1.04 + 0j)


def _unrealistic_grid(min_realistic=MIN_REALISTIC):
    grid = _case14(OUTER)
    drv = grid.get_outer_loop_driver_params()
    drv.min_realistic_voltage = min_realistic
    grid.set_outer_loop_driver_params(drv)
    return grid


def _as_tuples(violations):
    # NaN (the GRID entries' value and limit) as None, so that equal lists compare equal
    def num(x):
        return None if np.isnan(x) else x
    return [(v.element_type, v.element_id, v.side, v.violation_type, num(v.value), num(v.limit)) for v in violations]


class TestUnrealisticStateInContingencyAnalysis(unittest.TestCase):
    """The case of the issue: line 2 tripped leaves a bus below the realistic band, the Newton
    having converged. The one-off solve says ErrorType.UnrealisticState; the batch row said
    DIVERGENCE."""

    def setUp(self):
        self.grid = _unrealistic_grid()
        self.V = self.grid.ac_pf(_v0(self.grid), MAX_IT, TOL)
        self.assertGreater(self.V.shape[0], 0)
        # the same contingency, solved on its own
        self.one_off = self.grid.copy()
        self.one_off.deactivate_powerline(TRIPPED_LINE)
        self.assertEqual(self.one_off.ac_pf(self.V.copy(), MAX_IT, TOL).shape[0], 0)
        self.assertEqual(self.one_off.get_algo().get_error(), ErrorType.UnrealisticState)
        self.rejected = self.one_off.get_algo().get_outer_loop_stats().unrealistic_voltages

    def _batch(self, nb_thread=1, handle_disconnected_grid=False):
        ca = ContingencyAnalysisCPP(self.grid)
        ca.compute_limit_violations = True
        ca.nb_thread = nb_thread
        ca.handle_disconnected_grid = handle_disconnected_grid
        # a row that converges around the one that does not
        ca.add_contingency([1])
        ca.add_contingency([TRIPPED_LINE])
        ca.add_contingency([5])
        ca.compute(self.V, MAX_IT, TOL)
        return ca

    def test_the_one_off_solve_names_the_buses(self):
        stats = self.one_off.get_algo().get_outer_loop_stats()
        self.assertTrue(stats.unrealistic_state)
        self.assertGreater(len(self.rejected), 0)
        vm = np.abs(self.one_off.get_algo().get_V())
        to_solver = {int(me): s for s, me in enumerate(self.one_off.id_ac_solver_to_me())}
        for u in self.rejected:
            self.assertEqual(u.limit_pu, MIN_REALISTIC)
            self.assertLess(u.vm_pu, MIN_REALISTIC)
            self.assertEqual(u.vm_pu, vm[to_solver[u.bus_id]])
        # a state that passes names none
        self.grid.ac_pf(_v0(self.grid), MAX_IT, TOL)
        self.assertEqual(len(self.grid.get_algo().get_outer_loop_stats().unrealistic_voltages), 0)

    def _check_row(self, ca):
        self.assertEqual(list(ca.converged_mask()), [True, False, True])
        row = ca.get_violations()[1]
        # one GRID entry naming the cause, first, and the only GRID one of the row
        self.assertEqual(row[0].element_type, ViolationElementType.GRID)
        self.assertEqual(row[0].violation_type, LimitViolationType.UNREALISTIC_STATE)
        self.assertTrue(np.isnan(row[0].value) and np.isnan(row[0].limit))
        self.assertEqual(sum(v.element_type == ViolationElementType.GRID for v in row), 1)
        # then the buses the check rejected, in kV, as the one-off solve rejected them
        buses = row[1:]
        self.assertEqual([v.element_id for v in buses], [u.bus_id for u in self.rejected])
        vn_kv = np.asarray(self.grid.get_bus_vn_kv())
        for v, u in zip(buses, self.rejected):
            self.assertEqual(v.element_type, ViolationElementType.BUS)
            self.assertEqual(v.violation_type, LimitViolationType.UNREALISTIC_STATE)
            self.assertAlmostEqual(v.value, u.vm_pu * vn_kv[u.bus_id], places=9)
            self.assertAlmostEqual(v.limit, MIN_REALISTIC * vn_kv[u.bus_id], places=12)
            self.assertLess(v.value, v.limit)
        for v in row:
            self.assertEqual(v.category, ViolationCategory.SOLVER)
        # the algorithm's error per row, and the outer loops' own record
        self.assertEqual(list(ca.get_row_errors()),
                         [ErrorType.NoError, ErrorType.UnrealisticState, ErrorType.NoError])
        res = ca.get_outer_results()
        self.assertTrue(res[1].unrealistic_state)
        self.assertEqual([u.bus_id for u in res[1].unrealistic_voltages], [u.bus_id for u in self.rejected])
        for u, ref in zip(res[1].unrealistic_voltages, self.rejected):
            # the batch refactorizes: the same state up to rounding
            self.assertAlmostEqual(u.vm_pu, ref.vm_pu, places=9)
            self.assertEqual(u.limit_pu, ref.limit_pu)
        self.assertEqual(len(res[0].unrealistic_voltages), 0)

    def test_the_row_names_the_cause_and_the_buses(self):
        self._check_row(self._batch())

    def test_two_threads(self):
        ca = self._batch(nb_thread=2)
        self._check_row(ca)
        self.assertEqual([_as_tuples(r) for r in ca.get_violations()],
                         [_as_tuples(r) for r in self._batch().get_violations()])

    def test_handle_disconnected_grid(self):
        # the rows go through the masked path
        self._check_row(self._batch(handle_disconnected_grid=True))

    def test_lsgrid_get_violations_says_the_same(self):
        ca = self._batch()
        one_off = _as_tuples(self.one_off.get_violations())
        batch = _as_tuples(ca.get_violations()[1])
        self.assertEqual([t[:4] for t in one_off], [t[:4] for t in batch])
        self.assertEqual([t[5] for t in one_off], [t[5] for t in batch])
        for a, b in zip(one_off[1:], batch[1:]):
            self.assertAlmostEqual(a[4], b[4], places=7)  # kV


class TestUnrealisticStateOfTheNCase(unittest.TestCase):
    """A ScenarioSweep whose "n" solve is rejected stamps the cause on get_violations_n() and on
    every row, as it stamped DIVERGENCE."""

    def test_n_sentinel(self):
        grid = _unrealistic_grid(min_realistic=1.2)
        ss = ScenarioSweepCPP(grid)
        ss.compute_limit_violations = True
        load_p = np.asarray(grid.get_load_target_p())
        ss.modify_load_p(np.vstack([load_p, load_p]))
        ss.compute(_v0(grid), MAX_IT, TOL)
        viol_n = ss.get_violations_n()
        self.assertEqual(viol_n[0].element_type, ViolationElementType.GRID)
        self.assertEqual(viol_n[0].violation_type, LimitViolationType.UNREALISTIC_STATE)
        self.assertGreater(len(viol_n), 1)
        self.assertTrue(all(v.element_type == ViolationElementType.BUS for v in viol_n[1:]))
        self.assertTrue(all(v.value < v.limit for v in viol_n[1:]))
        for row in ss.get_violations():
            self.assertEqual(_as_tuples(row), _as_tuples(viol_n))


class TestOuterLoopFailed(unittest.TestCase):
    """A row whose DistributedSlack loop fails (nothing can take the mismatch, fail_on_residue)
    is OUTER_LOOP_FAILED, not DIVERGENCE."""

    def test_row(self):
        grid = _case14(PLAIN)
        V = grid.ac_pf(_v0(grid), MAX_IT, TOL)
        self.assertGreater(V.shape[0], 0)
        # the slack unit's target at what it produces: the "n" case leaves nothing to share
        slack = [i for i, gen in enumerate(grid.get_generators()) if gen.is_slack][0]
        grid.change_p_gen(slack, grid.get_generators()[slack].res_p_mw)
        nb_gen = len(grid.get_generators())
        set_gens_can_join(grid, [False] * nb_gen, np.ones(nb_gen))
        # the slack unit keeps its flag and takes part (#336): at its max_p, it takes no more
        gens = grid.get_generators()
        max_p = np.array([gen.max_p_mw for gen in gens])
        max_p[slack] = gens[slack].target_p_mw
        grid.set_gen_p_limits(np.array([gen.min_p_mw for gen in gens]), max_p)
        grid.change_algorithm(OUTER)
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=1., fail_on_residue=True,
                                             run_without_participant=True))
        load_p = np.asarray(grid.get_load_target_p())
        heavier = load_p.copy()
        heavier[0] += 20.
        ss = ScenarioSweepCPP(grid)
        ss.compute_limit_violations = True
        ss.modify_load_p(np.vstack([load_p, heavier]))
        ss.compute(_v0(grid), MAX_IT, TOL)
        self.assertEqual(list(ss.converged_mask()), [True, False])
        self.assertEqual(len(ss.get_violations()[0]), 0)
        self.assertEqual(_as_tuples(ss.get_violations()[1])[0][:4],
                         (ViolationElementType.GRID, -1, 0, LimitViolationType.OUTER_LOOP_FAILED))
        self.assertEqual(len(ss.get_violations()[1]), 1)
        self.assertEqual(list(ss.get_row_errors()), [ErrorType.NoError, ErrorType.OuterLoopFailed])
        self.assertEqual(ss.get_outer_results()[1].failed_loop, "DistributedSlack")


class TestDivergenceIsKept(unittest.TestCase):
    """A row that runs out of iterations is still DIVERGENCE, and get_row_errors() is filled
    for an algorithm without outer loops too."""

    def test_row(self):
        grid = _case14(PLAIN)
        load_p = np.asarray(grid.get_load_target_p())
        ss = ScenarioSweepCPP(grid)
        ss.compute_limit_violations = True
        ss.modify_load_p(np.vstack([load_p, 6. * load_p]))
        ss.compute(_v0(grid), 10, TOL)
        self.assertEqual(list(ss.converged_mask()), [True, False])
        self.assertEqual(list(ss.get_row_errors()), [ErrorType.NoError, ErrorType.TooManyIterations])
        self.assertEqual([v.violation_type for v in ss.get_violations()[1]], [LimitViolationType.DIVERGENCE])
        # without the limit violations
        ss = ScenarioSweepCPP(grid)
        ss.modify_load_p(np.vstack([load_p, 6. * load_p]))
        ss.compute(_v0(grid), 10, TOL)
        self.assertEqual(list(ss.get_row_errors()), [ErrorType.NoError, ErrorType.TooManyIterations])


if __name__ == "__main__":
    unittest.main()
