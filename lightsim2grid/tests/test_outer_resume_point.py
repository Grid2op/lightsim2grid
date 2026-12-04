# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""A whole-grid ac_pf resumed from an OuterResumePoint (LSGrid.set_outer_resume_point), as a batch
row seeded from its "n" solve is: on the grid the point was taken on (in place), or on a copy of
a grid kept unsolved. The units start from the targets the point's loops moved them to, unless
their input changed since; the voltages are read on the solve's own buses; the point is used by
one solve. Also: change_algorithm to the algorithm in place keeps it as it is."""

import copy
import os
import pickle
import sys
import unittest
import warnings

import numpy as np
import pandapower.networks as pn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import test_outer_batch as tob  # noqa: E402
from lightsim2grid.algorithm import DistributedSlack, ReactiveLimits  # noqa: E402
from lightsim2grid.network import init_from_pandapower  # noqa: E402
from lightsim2grid.lightsim2grid_cpp import OuterResumePoint  # noqa: E402

MAX_IT, TOL = tob.MAX_IT, tob.TOL
# two generators of case14 that share the slack and are not on the slack bus
GEN_MOVED, GEN_OTHER = 1, 2
# what DistributedSlack leaves on the slack bus: tight, so that a resumed solve and a cold one
# end at the same point (OpenLoadFlow's default leaves up to a megawatt there, either way)
P_MISMATCH_MW = 1e-4


def _grid(loops=("DistributedSlack", "ReactiveLimits")):
    """case14 short of reactive power, every generator sharing the slack with the same weight"""
    grid = tob._grid(distributed=True)
    grid.clear_outer_loops()
    for name in loops:
        grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=P_MISMATCH_MW)
                            if name == "DistributedSlack" else ReactiveLimits())
    return grid


def _solve(grid, V=None):
    V = grid.ac_pf(tob._v0(grid) if V is None else V, MAX_IT, TOL)
    stats = grid.get_algo().get_outer_loop_stats()
    return V, stats


def _more_load(grid, load_id=0, mw=5.):
    grid.change_p_load(load_id, float(grid.get_load_target_p()[load_id]) + mw)


def _gen_p(grid):
    return np.asarray(grid.get_gen_res()[0], dtype=float)


class TestTheHandle(unittest.TestCase):
    def test_none_before_a_converged_solve(self):
        grid = _grid()
        self.assertIsNone(grid.get_outer_resume_point())
        V, _ = _solve(grid)
        self.assertGreater(V.size, 0)
        point = grid.get_outer_resume_point()
        self.assertIsInstance(point, OuterResumePoint)
        self.assertEqual(point.loop_names, ["DistributedSlack", "ReactiveLimits"])
        self.assertEqual(len(point.bus_grid), point.V.size)
        # the slack was shared: the units it moved, and the inputs they had
        moved = ~np.isnan(np.asarray(point.gen_target_p))
        self.assertTrue(moved.any())
        np.testing.assert_array_equal(~np.isnan(np.asarray(point.gen_input_p)), moved)
        np.testing.assert_allclose(np.asarray(point.gen_input_p)[moved],
                                   np.asarray(grid.get_gen_target_p())[moved])
        self.assertIn("OuterResumePoint", repr(point))

    def test_immutable_and_not_picklable(self):
        grid = _grid()
        _solve(grid)
        point = grid.get_outer_resume_point()
        self.assertIs(copy.copy(point), point)
        self.assertIs(copy.deepcopy(point), point)
        with self.assertRaises(Exception):
            pickle.dumps(point)
        with self.assertRaises(AttributeError):
            point.gen_target_p = []

    def test_a_plain_algorithm_has_none(self):
        grid = _grid()
        _solve(grid)
        point = grid.get_outer_resume_point()
        grid.change_algorithm(tob._plain(tob.OUTER))
        self.assertIsNone(grid.get_outer_resume_point())
        with self.assertRaises(RuntimeError):
            grid.set_outer_resume_point(point)
        grid.set_outer_resume_point(None)  # clearing is always fine
        self.assertFalse(grid.has_outer_resume_point())

    def test_a_point_of_another_grid(self):
        grid = _grid()
        _solve(grid)
        point = grid.get_outer_resume_point()
        net = pn.case30()
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            other = init_from_pandapower(net)
        other.change_algorithm(tob.OUTER)
        with self.assertRaises(ValueError):
            other.set_outer_resume_point(point)
        self.assertFalse(other.has_outer_resume_point())


class TestResumeInPlace(unittest.TestCase):
    def test_nothing_changed(self):
        """resumed from its own last solve, a grid that changed nothing has nothing to do"""
        grid = _grid()
        V, _ = _solve(grid)
        p_before = _gen_p(grid)
        grid.set_outer_resume_point(grid.get_outer_resume_point())
        V2, stats = _solve(grid, V)
        self.assertGreater(V2.size, 0)
        self.assertEqual(stats.nb_outer_iterations, 0)
        np.testing.assert_allclose(V2, V, rtol=0., atol=1e-8)
        np.testing.assert_allclose(_gen_p(grid), p_before, rtol=0., atol=1e-6)

    def test_used_by_one_solve(self):
        grid = _grid()
        V, _ = _solve(grid)
        grid.set_outer_resume_point(grid.get_outer_resume_point())
        self.assertTrue(grid.has_outer_resume_point())
        _solve(grid, V)
        self.assertFalse(grid.has_outer_resume_point())

    def test_more_load_shares_only_the_new_imbalance(self):
        """the units start from the targets the point moved them to: what the DistributedSlack loop
        shares is the load added, not the whole imbalance again, and the solution is the one a
        cold solve finds"""
        grid = _grid()
        V, _ = _solve(grid)
        point = grid.get_outer_resume_point()
        _more_load(grid)

        cold = grid.copy()
        _, cold_stats = _solve(cold)

        grid.set_outer_resume_point(point)
        V2, stats = _solve(grid, V)
        self.assertGreater(V2.size, 0)
        self.assertLessEqual(sum(stats.nr_iterations), sum(cold_stats.nr_iterations))
        # every unit shares the same weight: each took the same part of the load added
        moved = _gen_p(grid) - np.asarray(point.gen_target_p)
        self.assertAlmostEqual(moved[GEN_MOVED], moved[GEN_OTHER], places=4)
        self.assertGreater(moved[GEN_MOVED], 0.)
        np.testing.assert_allclose(_gen_p(grid), _gen_p(cold), rtol=0., atol=1e-3)

    def test_a_target_changed_on_the_grid_wins(self):
        """a unit whose target was changed since the point starts from its new target, not from
        the one the point's loops moved it to (with which the change would be lost: the resumed
        solve would find what the point's did)"""
        def resumed(change):
            grid = _grid(loops=("DistributedSlack",))
            V, _ = _solve(grid)
            point = grid.get_outer_resume_point()
            self.assertFalse(np.isnan(point.gen_target_p[GEN_MOVED]))  # the loop moved it
            change(grid)
            grid.set_outer_resume_point(point)
            V2, _ = _solve(grid, V)
            self.assertGreater(V2.size, 0)
            return grid, _gen_p(grid)

        _, p_same = resumed(lambda grid: None)
        bump = 20.
        _, p_changed = resumed(
            lambda grid: grid.change_p_gen(GEN_MOVED, float(grid.get_gen_target_p()[GEN_MOVED]) + bump))
        # the unit produces most of what was added to it, the others produce less to make room
        self.assertGreater(p_changed[GEN_MOVED] - p_same[GEN_MOVED], bump / 2.)
        self.assertLess(p_changed[GEN_OTHER], p_same[GEN_OTHER])

    def test_a_topology_change_in_between(self):
        """a bus leaves the solve between the point and the resumed solve: the solver labelling
        shifts, the voltages are read on the new one, and the solve finds the cold solution"""
        grid = _grid()
        V, _ = _solve(grid)
        point = grid.get_outer_resume_point()
        # case14's bus 8 (index 7) hangs off bus 7 through a transformer, with a generator on it
        trafo = [i for i, t in enumerate(grid.get_trafos()) if 7 in (t.bus1_id, t.bus2_id)]
        gens = [i for i, g in enumerate(grid.get_generators()) if g.bus_id == 7]
        self.assertEqual(len(trafo), 1)
        for t in trafo:
            grid.deactivate_trafo(t)
        for g in gens:
            grid.deactivate_gen(g)
        cold = grid.copy()
        _solve(cold)

        grid.set_outer_resume_point(point)
        V2, _ = _solve(grid, V)
        self.assertGreater(V2.size, 0)
        self.assertNotIn(7, grid.get_outer_resume_point().bus_grid)
        np.testing.assert_allclose(grid.get_V(), cold.get_V(), rtol=0., atol=1e-6)

    def test_other_loops_raise_and_clear_the_point(self):
        grid = _grid()
        V, _ = _solve(grid)
        point = grid.get_outer_resume_point()
        grid.clear_outer_loops()
        grid.add_outer_loop(ReactiveLimits())
        grid.set_outer_resume_point(point)
        with self.assertRaises(RuntimeError):
            grid.ac_pf(V, MAX_IT, TOL)
        self.assertFalse(grid.has_outer_resume_point())
        # and the grid solves on its own afterwards
        V2, _ = _solve(grid)
        self.assertGreater(V2.size, 0)


class TestResumeOnACopy(unittest.TestCase):
    def test_a_copy_of_a_kept_grid(self):
        """the integration's warm mode: a grid kept unsolved, each run solving a copy of it from
        the previous run's point. The kept grid takes the changes, never a solve."""
        kept = _grid()
        first = kept.copy()
        V, _ = _solve(first)
        point = first.get_outer_resume_point()

        _more_load(kept)
        second = kept.copy()
        self.assertFalse(second.has_outer_resume_point())  # not copied
        second.set_outer_resume_point(point)
        V2, stats = _solve(second, V)
        self.assertGreater(V2.size, 0)

        cold = kept.copy()
        _, cold_stats = _solve(cold)
        self.assertLessEqual(sum(stats.nr_iterations), sum(cold_stats.nr_iterations))
        np.testing.assert_allclose(_gen_p(second), _gen_p(cold), rtol=0., atol=1e-3)
        self.assertIsNone(kept.get_outer_resume_point())  # never solved


class TestChangeAlgorithmInPlace(unittest.TestCase):
    def test_reselecting_keeps_the_resume_flag_and_the_state(self):
        """an NROuter_* algorithm has no AlgorithmType value: re-selecting it by name used to make
        it anew, dropping its resume_outer_state flag and what its loops carried. ReactiveLimits
        alone, so that a resumed solve of an unchanged grid has nothing to do (resume_outer_state
        does not carry the targets a DistributedSlack loop moved, which then shares again)."""
        grid = _grid(loops=("ReactiveLimits",))
        grid.set_resume_outer_state(True)
        V, _ = _solve(grid)
        grid.change_algorithm(tob.OUTER)
        self.assertTrue(grid.get_resume_outer_state())
        self.assertIsNotNone(grid.get_outer_resume_point())
        _, stats = _solve(grid, V)
        self.assertEqual(stats.nb_outer_iterations, 0)

    def test_another_algorithm_still_resets(self):
        grid = _grid()
        grid.set_resume_outer_state(True)
        _solve(grid)
        other = "NROuter_SparseLU" if tob.OUTER != "NROuter_SparseLU" else "NROuterDist_SparseLU"
        grid.change_algorithm(other)
        self.assertFalse(grid.get_resume_outer_state())
        self.assertIsNone(grid.get_outer_resume_point())


# the AC algorithms that run no outer loop: the Newton the outer one wraps, a fast-decoupled and a
# Gauss-Seidel (which needs many more iterations than a Newton)
_NO_OUTER = ((tob._plain(tob.OUTER), MAX_IT), ("FDPF_XB_SparseLU", MAX_IT), ("GaussSeidel", 10_000))


class TestUnsupportedAlgorithms(unittest.TestCase):
    """an algorithm that has no outer loop to resume, or a DC solve, around a resume point:
    nothing breaks, the point is used by the next AC solve that can use it or dropped by the
    one that cannot, and a throw before the solve still clears it"""

    def _with_a_pending_point(self):
        grid = _grid()
        V, _ = _solve(grid)
        grid.set_outer_resume_point(grid.get_outer_resume_point())
        return grid, V

    def test_no_point_from_an_algorithm_without_outer_loops(self):
        grid = _grid()
        _solve(grid)
        point = grid.get_outer_resume_point()
        for algo, max_it in _NO_OUTER:
            with self.subTest(algo=algo):
                other = grid.copy()
                other.change_algorithm(algo)
                self.assertFalse(other.get_algo().supports_outer_loops())
                with self.assertRaises(RuntimeError):
                    other.set_outer_resume_point(point)
                self.assertFalse(other.has_outer_resume_point())
                V = other.ac_pf(tob._v0(other), max_it, TOL)
                self.assertGreater(V.size, 0, other.get_algo().get_error())
                self.assertIsNone(other.get_outer_resume_point())

    def test_a_pending_point_is_dropped_by_an_algorithm_without_outer_loops(self):
        """the point was set, then an algorithm without outer loops selected: its solve is the
        one it makes without a point, and clears the point"""
        for algo, max_it in _NO_OUTER:
            with self.subTest(algo=algo):
                grid, V = self._with_a_pending_point()
                grid.change_algorithm(algo)
                self.assertTrue(grid.has_outer_resume_point())  # the algorithm drops it, not the selection
                cold = grid.copy()
                self.assertFalse(cold.has_outer_resume_point())
                V_cold = cold.ac_pf(V, max_it, TOL)
                V2 = grid.ac_pf(V, max_it, TOL)
                self.assertGreater(V2.size, 0, grid.get_algo().get_error())
                self.assertFalse(grid.has_outer_resume_point())
                np.testing.assert_array_equal(V2, V_cold)

    def test_selected_away_and_back_before_solving(self):
        """an algorithm without outer loops in between, never solved with: the point is still
        there for the outer-loop algorithm selected back, a fresh one, which resumes from it"""
        grid, V = self._with_a_pending_point()
        grid.change_algorithm(tob._plain(tob.OUTER))
        grid.change_algorithm(tob.OUTER)
        self.assertTrue(grid.has_outer_resume_point())
        self.assertIsNone(grid.get_outer_resume_point())  # a fresh algorithm: no solve of its own
        V2, stats = _solve(grid, V)
        self.assertGreater(V2.size, 0)
        self.assertEqual(stats.nb_outer_iterations, 0)
        np.testing.assert_allclose(V2, V, rtol=0., atol=1e-8)
        self.assertFalse(grid.has_outer_resume_point())

    def test_dc_pf_neither_uses_nor_clears_the_point(self):
        grid, V = self._with_a_pending_point()
        dc = grid.copy()
        V_dc_ref = dc.dc_pf(tob._v0(dc), MAX_IT, TOL)
        V_dc = grid.dc_pf(tob._v0(grid), MAX_IT, TOL)
        self.assertGreater(V_dc.size, 0)
        np.testing.assert_array_equal(V_dc, V_dc_ref)
        self.assertTrue(grid.has_outer_resume_point())
        # the next AC solve is the one that resumes, from the AC voltages
        V2, stats = _solve(grid, V)
        self.assertGreater(V2.size, 0)
        self.assertEqual(stats.nb_outer_iterations, 0)
        np.testing.assert_allclose(V2, V, rtol=0., atol=1e-8)
        self.assertFalse(grid.has_outer_resume_point())

    def test_a_dc_algorithm_selected(self):
        """a DC algorithm takes the DC slot: the AC algorithm, its point and a pending one are left
        as they are, re-selecting the same DC algorithm included"""
        grid = _grid()
        V, _ = _solve(grid)
        point = grid.get_outer_resume_point()
        dc_algo = "DC_SparseLU"
        grid.change_algorithm(dc_algo)
        V_dc = grid.dc_pf(tob._v0(grid), MAX_IT, TOL)
        self.assertGreater(V_dc.size, 0)
        grid.set_outer_resume_point(point)
        grid.change_algorithm(dc_algo)  # the one in place: kept
        np.testing.assert_array_equal(grid.dc_pf(tob._v0(grid), MAX_IT, TOL), V_dc)
        # dc_pf left the AC algorithm alone: its point is still the one of its last solve
        still = grid.get_outer_resume_point()
        self.assertEqual(still.loop_names, point.loop_names)
        np.testing.assert_array_equal(still.V, point.V)
        np.testing.assert_array_equal(np.asarray(still.gen_target_p), np.asarray(point.gen_target_p))
        self.assertTrue(grid.has_outer_resume_point())
        V2, stats = _solve(grid, V)
        self.assertGreater(V2.size, 0)
        self.assertEqual(stats.nb_outer_iterations, 0)
        self.assertFalse(grid.has_outer_resume_point())

    def test_a_throw_before_the_solve_clears_the_point(self):
        """ac_pf checks its input before it solves: a throw there clears the point too. The next
        solve runs other loops than the point's, which a point still pending would refuse."""
        throws = {
            "Vinit of the wrong size": lambda grid, V: grid.ac_pf(V[:-1], MAX_IT, TOL),
            "a negative iteration count": lambda grid, V: grid.ac_pf(V, -1, TOL),
            "a negative tolerance": lambda grid, V: grid.ac_pf(V, MAX_IT, -1.),
        }
        for what, bad_call in throws.items():
            with self.subTest(what=what):
                grid, V = self._with_a_pending_point()
                with self.assertRaises(Exception):
                    bad_call(grid, V)
                self.assertFalse(grid.has_outer_resume_point())
                grid.clear_outer_loops()
                grid.add_outer_loop(ReactiveLimits())
                V2, _ = _solve(grid, V)
                self.assertGreater(V2.size, 0)


if __name__ == "__main__":
    unittest.main()
