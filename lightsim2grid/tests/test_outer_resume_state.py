# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""A resumed solve's outer loops start from the end state the solve before left the elements in
(part D of ``docs/dev_notes/outer_loop_result_status.md``): an ``OuterResumePoint`` holds, by
element id, the statuses that solve published, and each loop resuming from it re-applies them --
ReactiveLimits holds again a unit held at a limit (the robust mode's holds included),
VoltageMonitoring switches its SVCs back on, AcHvdcAcEmulationLimits restores its regimes. A unit is
held again wherever it stands now, and a loop that sat out the solve resumed from starts from the
grid."""

import os
import sys
import unittest
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import test_outer_batch as tob  # noqa: E402
from test_result_status import _svc_feeder, OFF_MODE  # noqa: E402
from lightsim2grid.algorithm import DistributedSlack, HvdcAcEmulationLimits, ReactiveLimits  # noqa: E402
from lightsim2grid.elements import VoltageControlStatus, SlackStatus, StandbyStatus, HvdcDroopStatus  # noqa: E402

try:
    import pypowsybl  # noqa: F401
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False

MAX_IT, TOL = tob.MAX_IT, tob.TOL
# both outer families: around a single-slack Newton and around a distributed-slack one
ALGOS = (tob.OUTER, tob.OUTER.replace("NROuter", "NROuterDist"))
KEEP = -1  # OuterEndState::KEEP: no loop set a status
HELD = (int(VoltageControlStatus.AT_MIN_Q), int(VoltageControlStatus.AT_MAX_Q), int(VoltageControlStatus.AT_TARGET_Q))


def _v0(grid):
    return np.full(grid.total_bus(), 1.0 + 0j)


def _solve(grid, V=None):
    V = grid.ac_pf(_v0(grid) if V is None else V, MAX_IT, TOL)
    return V, grid.get_algo().get_outer_loop_stats()


def _taken(stats, loop=None):
    """the decisions the loops acted on, as "loop/action" (one loop's only, when given)"""
    return [d.loop + "/" + d.action for d in stats.decisions
            if d.taken and (loop is None or d.loop == loop) and d.action != "SETTLED"]


def _case14(algo):
    """case14 short of reactive power, its generators sharing the slack (test_outer_batch's)"""
    grid = tob._grid(distributed=True)
    grid.change_algorithm(algo)
    grid.clear_outer_loops()
    grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=1e-4))
    grid.add_outer_loop(ReactiveLimits())
    return grid


def _check_published(test, point_statuses, published):
    """the point holds, for every element a loop set a status for, the one the solve published;
    and every unit the solve published held at a limit is in it"""
    point_statuses = np.asarray(point_statuses, dtype=int)
    published = np.asarray(published, dtype=int)
    if point_statuses.size == 0:
        test.assertFalse(np.isin(published, HELD).any())
        return
    test.assertEqual(point_statuses.size, published.size)
    set_ = point_statuses != KEEP
    np.testing.assert_array_equal(point_statuses[set_], published[set_])
    test.assertTrue(set_[np.isin(published, HELD)].all())


class TestThePointHoldsTheEndState(unittest.TestCase):
    def test_held_and_parked_units(self):
        for algo in ALGOS:
            with self.subTest(algo=algo):
                grid = _case14(algo)
                V, _ = _solve(grid)
                self.assertGreater(V.size, 0)
                point = grid.get_outer_resume_point()
                gens = grid.get_generators()
                _check_published(self, point.gen_voltage_control_status, gens.get_res_voltage_control_status())
                self.assertTrue(np.isin(np.asarray(point.gen_voltage_control_status), HELD).any())
                slack = np.asarray(point.gen_slack_status, dtype=int)
                self.assertGreater(slack.size, 0)
                set_ = slack != KEEP
                np.testing.assert_array_equal(slack[set_], np.asarray(gens.get_res_slack_status())[set_])
                # nothing of the other kinds
                self.assertEqual(len(point.svc_standby_status), 0)
                self.assertEqual(len(point.storage_voltage_control_status), 0)


class TestResumedFromTheStatuses(unittest.TestCase):
    def test_held_units_stay_held(self):
        """resumed from its own point, nothing changed: every unit held at a limit is held from
        the start, and the loops have nothing to do"""
        for algo in ALGOS:
            with self.subTest(algo=algo):
                grid = _case14(algo)
                V, _ = _solve(grid)
                held = np.asarray(grid.get_generators().get_res_voltage_control_status()).copy()
                grid.set_outer_resume_point(grid.get_outer_resume_point())
                V2, stats = _solve(grid, V)
                self.assertGreater(V2.size, 0)
                self.assertEqual(stats.nb_outer_iterations, 0)
                self.assertEqual(_taken(stats), [])
                np.testing.assert_array_equal(grid.get_generators().get_res_voltage_control_status(), held)

    def test_a_held_unit_moved_to_another_bus(self):
        """case14's generator of bus 8 (index 7), held at its upper limit, moved to bus 7 (index 6)
        before the resumed solve: it is held again there from the start (the loop keeps the bus
        frozen, KEPT_PQ, where it would switch it PV -> PQ if it read the frozen buses off the
        point's own), and the solve finds the cold solution"""
        gen_id, new_bus = 3, 6
        for algo in ALGOS:
            with self.subTest(algo=algo):
                grid = _case14(algo)
                V, _ = _solve(grid)
                self.assertEqual(grid.get_generators()[gen_id].bus_id, 7)
                self.assertEqual(grid.get_generators()[gen_id].res_voltage_control_status, VoltageControlStatus.AT_MAX_Q)
                point = grid.get_outer_resume_point()
                grid.change_bus_gen(gen_id, new_bus)
                cold = grid.copy()
                _, cold_stats = _solve(cold)
                self.assertIn("ReactiveLimits/PV_TO_PQ", _taken(cold_stats))

                grid.set_outer_resume_point(point)
                V2, stats = _solve(grid, V)
                self.assertGreater(V2.size, 0)
                self.assertEqual(_taken(stats, "ReactiveLimits"), [])
                kept = [d.element_id for d in stats.decisions if d.loop == "ReactiveLimits" and d.action == "KEPT_PQ"]
                self.assertIn(new_bus, kept)
                self.assertEqual(grid.get_generators()[gen_id].res_voltage_control_status, VoltageControlStatus.AT_MAX_Q)
                np.testing.assert_allclose(grid.get_V(), cold.get_V(), rtol=0., atol=1e-5)


class TestRobustMode(unittest.TestCase):
    @unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
    def test_the_robust_holds_are_kept(self):
        """a remote controller the robust mode stopped (at its target Q, AT_TARGET_Q: a status that
        does not say on which side of its realistic band its bus was) is stopped again from the
        start of a solve resuming from that one"""
        from test_remote_voltage_control import _ieee14_remote, _ls, _with_range
        for algo in ("NROuter_SparseLU", "NROuterDist_SparseLU"):
            with self.subTest(algo=algo):
                grid = _with_range(_ls(_ieee14_remote(14.2)), 0.8, 1.2)
                grid.change_algorithm(algo)
                V = grid.ac_pf(np.ones(grid.total_bus(), dtype=complex), 30, 1e-10)
                self.assertGreater(V.shape[0], 0)
                b6 = [g.name for g in grid.get_generators()].index("B6-G")
                at_target_q = int(VoltageControlStatus.AT_TARGET_Q)
                self.assertEqual(int(grid.get_generators()[b6].res_voltage_control_status), at_target_q)
                self.assertIn("ReactiveLimits/PV_TO_PQ_UNREALISTIC", _taken(grid.get_algo().get_outer_loop_stats()))
                point = grid.get_outer_resume_point()
                self.assertEqual(point.gen_voltage_control_status[b6], at_target_q)

                grid.set_outer_resume_point(point)
                V2 = grid.ac_pf(V, 30, 1e-10)
                self.assertGreater(V2.shape[0], 0)
                stats = grid.get_algo().get_outer_loop_stats()
                self.assertEqual(_taken(stats), [])
                self.assertEqual(stats.nb_outer_iterations, 0)
                self.assertEqual(int(grid.get_generators()[b6].res_voltage_control_status), at_target_q)
                np.testing.assert_allclose(V2, V, rtol=0., atol=1e-8)


class TestSwitchedOnSvc(unittest.TestCase):
    """the 4-bus feeder of test_result_status, its SVC a voltage monitor switched on below its low
    threshold (as test_outer_batch_status')"""

    def _grid(self, algo, b_max):
        grid = _svc_feeder(OFF_MODE, b_min=-1., b_max=b_max)
        grid.change_algorithm("NR_SparseLU")
        vm = abs(grid.ac_pf(_v0(grid), MAX_IT, TOL)[2])
        grid.set_svc_standby(np.array([True]), np.array([vm + 0.01]), np.array([vm + 0.05]),
                             np.array([vm + 0.02]), np.array([vm + 0.06]))
        grid.reset_outer_loops()
        grid.change_algorithm(algo)
        return grid

    def test_switched_on_again(self):
        for algo in ALGOS:
            for b_max, held in ((1., VoltageControlStatus.REGULATING), (0.05, VoltageControlStatus.AT_MAX_Q)):
                with self.subTest(algo=algo, b_max=b_max):
                    grid = self._grid(algo, b_max)
                    V, stats = _solve(grid)
                    self.assertGreater(V.size, 0)
                    self.assertIn("VoltageMonitoring/SWITCH_ON", _taken(stats))
                    point = grid.get_outer_resume_point()
                    self.assertEqual(point.svc_standby_status[0], int(StandbyStatus.ON_AT_LOW_SETPOINT))
                    self.assertEqual(point.svc_voltage_control_status[0], int(held))

                    grid.set_outer_resume_point(point)
                    V2, stats = _solve(grid, V)
                    self.assertGreater(V2.size, 0)
                    self.assertEqual(_taken(stats), [])
                    svc = grid.get_svcs()[0]
                    self.assertEqual(svc.res_standby_status, StandbyStatus.ON_AT_LOW_SETPOINT)
                    self.assertEqual(svc.res_voltage_control_status, held)
                    # held at a limit, it is held at the limit the resumed voltage gives: the one
                    # it ended at, to within the loop's own tolerance on that limit
                    atol = 1e-8 if held == VoltageControlStatus.REGULATING else 1e-3
                    np.testing.assert_allclose(V2, V, rtol=0., atol=atol)


class TestHvdcRegime(unittest.TestCase):
    """an angle-droop hvdc line of case14 saturated by the loop (as test_outer_batch_status')"""

    def _grid(self, algo):
        from _aux_make_hvdc import make_case14_hvdc
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            _, grid = make_case14_hvdc(3, 9, loss_factor1=0.011, loss_factor2=0.011, droop_enabled=True, p0=10.,
                                       droop_mw_per_deg=5., pmax12=15., pmax21=300.)
        grid.change_algorithm(algo)
        grid.clear_outer_loops()
        grid.add_outer_loop(HvdcAcEmulationLimits())
        return grid

    def test_restored(self):
        saturated = int(HvdcDroopStatus.SATURATED_1TO2)
        for algo in ALGOS:
            with self.subTest(algo=algo):
                grid = self._grid(algo)
                V, stats = _solve(grid)
                self.assertGreater(V.size, 0)
                self.assertIn("AcHvdcAcEmulationLimits/SATURATE", _taken(stats))
                point = grid.get_outer_resume_point()
                self.assertEqual(point.hvdc_status[0], saturated)

                grid.set_outer_resume_point(point)
                V2, stats = _solve(grid, V)
                self.assertGreater(V2.size, 0)
                self.assertEqual(_taken(stats), [])
                self.assertEqual(grid.get_dclines().get_res_status_droop()[0], saturated)

    def test_a_loop_that_sat_out_starts_from_the_grid(self):
        """resuming its own last solve, in which the line was out (the loop not needed): the line
        starts in its linear regime, not in the one an older solve left the loop in"""
        for algo in ALGOS:
            with self.subTest(algo=algo):
                grid = tob._resume_on(self._grid(algo))
                V, stats = _solve(grid)
                self.assertIn("AcHvdcAcEmulationLimits/SATURATE", _taken(stats))
                grid.deactivate_dcline(0)
                V2, stats = _solve(grid, V)
                self.assertGreater(V2.size, 0)
                self.assertEqual(stats.loop_iterations, [])  # the loop sat out
                self.assertIsNotNone(grid.get_outer_resume_point())
                grid.reactivate_dcline(0)
                V3, stats = _solve(grid, V2)
                self.assertGreater(V3.size, 0)
                # saturated again by a check: it did not start saturated
                self.assertIn("AcHvdcAcEmulationLimits/SATURATE", _taken(stats))
                self.assertEqual(grid.get_dclines().get_res_status_droop()[0], int(HvdcDroopStatus.SATURATED_1TO2))


if __name__ == "__main__":
    unittest.main()
