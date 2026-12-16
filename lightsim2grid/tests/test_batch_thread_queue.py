# Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The rows of a multi-threaded batch are handed out from a queue, and the result matrix is
zeroed by the workers, row by row, instead of on the calling thread.

- any number of threads gives the rows one thread gives, the rows that split the grid
  included (with and without handle_disconnected_grid);
- every worker solves at least one row (worker t starts with row t), so each builds its
  solver once, however fast the others drain the queue;
- a row that is not solved reads back as zeros, in a fresh result matrix (uninitialised
  memory) as in one a previous compute() filled (its storage is reused when Python holds
  no view of it any more);
- the continuation powerflow, which writes only the solver buses of each point, reads
  zeros at a bus no element uses;
- a compute() that throws after sizing the result matrix, before any row ran, leaves it
  reading zeros, not the uninitialised memory it was sized on.
"""

import gc
import unittest
import warnings

import numpy as np

from lightsim2grid.algorithm import AlgorithmType
from lightsim2grid.continuationPowerflow import ContinuationPowerFlow
from lightsim2grid.lightsim2grid_cpp import ContingencyAnalysisCPP

try:
    import pandapower as pp
    import pandapower.networks as pn
    from lightsim2grid.network import init_from_pandapower
    PP_AVAILABLE = True
except ImportError:
    PP_AVAILABLE = False

MAX_IT = 10
TOL = 1e-8


@unittest.skipUnless(PP_AVAILABLE, "needs pandapower")
class TestBatchThreadQueue(unittest.TestCase):
    def setUp(self):
        warnings.filterwarnings("ignore")
        self.grid = init_from_pandapower(pn.case118())
        self.n_branch = len(self.grid.get_lines()) + len(self.grid.get_trafos())
        self.v0 = np.ones(self.grid.total_bus(), dtype=complex)

    def _analysis(self, nb_thread, handle_disconnected_grid=False, branches=None):
        sa = ContingencyAnalysisCPP(self.grid)
        sa.change_algorithm(AlgorithmType.NR_KLU)
        sa.handle_disconnected_grid = handle_disconnected_grid
        sa.add_multiple_n1(list(range(self.n_branch)) if branches is None else branches)
        sa.nb_thread = nb_thread
        return sa

    @staticmethod
    def _by_branch(sa, values):
        rows = np.argsort([int(d[0]) for d in sa.my_defaults()])
        return np.asarray(values)[rows]

    def test_threads_give_the_rows_of_one_thread(self):
        for hdg in (False, True):
            sa1 = self._analysis(1, hdg)
            sa1.compute(self.v0, MAX_IT, TOL)
            conv1 = self._by_branch(sa1, sa1.converged_mask()).astype(bool)
            V1 = self._by_branch(sa1, sa1.get_voltages())
            # some rows split the grid: without handle_disconnected_grid they are skipped
            self.assertGreater(conv1.sum(), 0)
            if not hdg:
                self.assertLess(conv1.sum(), conv1.size)
            self.assertTrue(np.all(V1[~conv1] == 0.))
            for nb_thread in (2, 3, 8):
                with self.subTest(handle_disconnected_grid=hdg, nb_thread=nb_thread):
                    sa = self._analysis(nb_thread, hdg)
                    sa.compute(self.v0, MAX_IT, TOL)
                    conv = self._by_branch(sa, sa.converged_mask()).astype(bool)
                    V = self._by_branch(sa, sa.get_voltages())
                    np.testing.assert_array_equal(conv, conv1)
                    self.assertTrue(np.all(V[~conv] == 0.))
                    np.testing.assert_allclose(V, V1, rtol=0., atol=1e-10)

    def test_every_worker_solves_a_row(self):
        # as many workers as rows: each one solves exactly its own, so the batch analyses the
        # Jacobian once for the base case and once per worker
        branches = [0, 1, 2, 3, 4, 5]
        sa = self._analysis(len(branches), branches=branches)
        sa.compute(self.v0, MAX_IT, TOL)
        self.assertTrue(np.all(np.asarray(sa.converged_mask(), dtype=bool)))
        self.assertEqual(sa.get_linear_solver_stats().nb_analyze, 1 + len(branches))

    def _rows_that_fail(self, sa, keep_view):
        """a compute() whose rows converge, then one on the same batch where they cannot (a
        single Newton iteration towards a tolerance no iteration reaches): the second one's
        rows must read back as zeros"""
        sa.compute(self.v0, MAX_IT, TOL)
        conv = np.asarray(sa.converged_mask(), dtype=bool)
        self.assertGreater(conv.sum(), 0)
        V_first = sa.get_voltages()
        self.assertTrue(np.any(V_first != 0.))
        if not keep_view:
            # no view left: the next compute() writes into the same storage
            del V_first
            gc.collect()
        sa.compute(self.v0, 1, 1e-30)
        conv = np.asarray(sa.converged_mask(), dtype=bool)
        V = np.asarray(sa.get_voltages())
        self.assertFalse(np.any(conv))
        self.assertTrue(np.all(V == 0.))

    def test_rows_not_solved_read_zero(self):
        for nb_thread in (1, 4):
            for hdg in (False, True):
                for keep_view in (False, True):
                    with self.subTest(nb_thread=nb_thread, handle_disconnected_grid=hdg, keep_view=keep_view):
                        self._rows_that_fail(self._analysis(nb_thread, hdg), keep_view)



@unittest.skipUnless(PP_AVAILABLE, "needs pandapower")
class TestThrowBeforeTheRows(unittest.TestCase):
    """PR #360: the result matrix is sized without being zeroed, the rows zeroing themselves as
    they are solved. A compute() that throws after the sizing and before any row ran left the
    whole matrix as malloc handed it over, and get_voltages() returned that memory as if it
    were solved voltages. It must read zeros, as a row that was not computed does."""

    NB_ROWS = 10

    def setUp(self):
        warnings.filterwarnings("ignore")
        self.grid = init_from_pandapower(pn.case14())
        self.v0 = np.ones(self.grid.total_bus(), dtype=complex)

    def _analysis(self, algo, keep_jacobian):
        sa = ContingencyAnalysisCPP(self.grid)
        sa.change_algorithm(algo)
        sa.add_multiple_n1(list(range(self.NB_ROWS)))
        sa.keep_jacobian = keep_jacobian
        return sa

    def _poison_the_heap(self):
        # freed, non zero, blocks of the size of the result matrix: what an uninitialised
        # one is then made of
        junk = [np.full((self.NB_ROWS, self.grid.total_bus()), 7. + 7.j) for _ in range(200)]
        del junk

    def _check_zero_after_throw(self, sa, max_iter, tol):
        self._poison_the_heap()
        with self.assertRaises(Exception):
            sa.compute(self.v0, max_iter, tol)
        V = np.asarray(sa.get_voltages())
        self.assertEqual(V.shape, (self.NB_ROWS, self.grid.total_bus()))
        self.assertTrue(np.all(V == 0.), "uninitialised memory read back as voltages")

    def test_throw_after_the_base_case(self):
        # the base case converges (Gauss-Seidel), then keep_jacobian is refused: Gauss-Seidel
        # builds no Jacobian. The throw comes after _finish_preprocessing sized the matrix.
        for _ in range(3):
            sa = self._analysis(AlgorithmType.GaussSeidel, keep_jacobian=True)
            self._check_zero_after_throw(sa, 10000, 1e-6)

    def test_throw_in_the_base_case(self):
        # the base case solve itself throws (the fast decoupled one, which a contingency
        # analysis does not set up: an older, separate problem). Skipped once it no longer throws.
        sa = self._analysis(AlgorithmType.FDPF_XB_KLU, keep_jacobian=False)
        self._poison_the_heap()
        try:
            sa.compute(self.v0, 30, 1e-8)
        except Exception:
            V = np.asarray(sa.get_voltages())
            self.assertTrue(np.all(V == 0.), "uninitialised memory read back as voltages")
        else:
            self.skipTest("the fast decoupled base case no longer throws in a contingency analysis")


@unittest.skipUnless(PP_AVAILABLE, "needs pandapower")
class TestContinuationUnusedBus(unittest.TestCase):
    def test_bus_with_no_element_reads_zero(self):
        warnings.filterwarnings("ignore")
        net = pn.case14()
        pp.create_bus(net, vn_kv=135.)
        grid = init_from_pandapower(net)
        unused = grid.total_bus() - 1
        cpf = ContinuationPowerFlow(grid)
        for _ in range(2):
            # freed, non zero, memory of about the size of the curve: what an
            # uninitialised result matrix would be made of
            junk = [np.full((300, grid.total_bus()), 7. + 7.j) for _ in range(50)]
            del junk
            res = cpf.run(loading_factor=4.0)
            self.assertTrue(res.success, res.msg)
            self.assertTrue(np.all(res.V[:, unused] == 0.))
            self.assertTrue(np.all(np.abs(res.V[:, :unused]) > 0.))


if __name__ == "__main__":
    unittest.main()
