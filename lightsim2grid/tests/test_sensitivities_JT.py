# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""LSGrid.sensitivities_JT against the row-by-row assembly around LSGrid.solve_JT."""

import unittest
import warnings

import numpy as np

try:
    import pandapower.networks as pn
    PP_AVAILABLE = True
except ImportError:
    PP_AVAILABLE = False


@unittest.skipUnless(PP_AVAILABLE, "needs pandapower")
class TestSensitivitiesJT(unittest.TestCase):
    ALGO = "NR_SparseLU"

    def setUp(self):
        from lightsim2grid.network import init_from_pandapower
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pandapower(pn.case118())
        self.grid.change_algorithm(self.ALGO)
        self.V = self.grid.ac_pf(np.ones(self.grid.total_bus(), dtype=complex), 30, 1e-10)
        self.assertEqual(self.V.size, self.grid.total_bus())
        rng = np.random.default_rng(0)
        nb_bus = self.grid.total_bus()
        self.grad_V = rng.standard_normal((5, nb_bus)) + 1j * rng.standard_normal((5, nb_bus))
        self.xbar = rng.standard_normal((2, self.grid.dim_J()))

    def _row_by_row(self, grad_v=None, xbar_row=None):
        grid, V = self.grid, self.V
        if grad_v is not None:
            th, vm = np.asarray(grid.get_theta_col_of_bus()), np.asarray(grid.get_vm_col_of_bus())
            xb = np.zeros(grid.dim_J())
            b = np.flatnonzero(th >= 0)
            xb[th[b]] = (np.conj(V[b]) * grad_v[b]).imag
            b = np.flatnonzero(vm >= 0)
            xb[vm[b]] = (np.conj(V[b] / np.abs(V[b])) * grad_v[b]).real
        else:
            xb = xbar_row
        lam = np.asarray(grid.solve_JT(xb[None, :]))[0]
        gen_bus = np.array([gen.bus_id for gen in grid.get_generators()])
        p_row = np.asarray(grid.get_p_row_of_bus())[gen_bus]
        dp = np.where(p_row >= 0, lam[p_row] / grid.get_sn_mva(), 0.) + np.asarray(grid.gen_p_indirect_grad(lam))
        dv = np.asarray(grid.gen_v_indirect_grad(lam)).copy()
        if grad_v is not None:
            target = np.asarray(grid.get_gen_v_target_bus())
            share = np.asarray(grid.get_gen_v_share())
            live = np.flatnonzero(target >= 0)
            vt = V[target[live]]
            dv[live] += (np.conj(vt / np.abs(vt)) * grad_v[target[live]]).real * share[live]
        return dp, dv

    def test_same_as_row_by_row(self):
        d_p, d_v = self.grid.sensitivities_JT(self.grad_V, self.xbar)
        nb_gen = len(self.grid.get_generators())
        self.assertEqual(d_p.shape, (7, nb_gen))
        self.assertEqual(d_v.shape, (7, nb_gen))
        for r in range(7):
            if r < 5:
                dp, dv = self._row_by_row(grad_v=self.grad_V[r])
            else:
                dp, dv = self._row_by_row(xbar_row=self.xbar[r - 5])
            np.testing.assert_allclose(d_p[r], dp, rtol=1e-10, atol=1e-12)
            np.testing.assert_allclose(d_v[r], dv, rtol=1e-10, atol=1e-12)

    def test_xbar_is_optional(self):
        d_p, d_v = self.grid.sensitivities_JT(self.grad_V)
        d_p_all, d_v_all = self.grid.sensitivities_JT(self.grad_V, self.xbar)
        np.testing.assert_allclose(d_p, d_p_all[:5], rtol=0., atol=1e-13)
        np.testing.assert_allclose(d_v, d_v_all[:5], rtol=0., atol=1e-13)

    def test_solve_converged_without_an_iteration(self):
        """PR #357: an ac_pf that rebuilds its algorithm (here a fresh one) and converges in
        zero iterations, because it starts from a solution, never analyzed the Jacobian.
        solve_JT then refactorized a linear solver that held no analysis of it: SparseLU read
        a symbolic factorization that did not exist. It must give the multipliers of the
        same solve reached with iterations."""
        from lightsim2grid.network import init_from_pandapower
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(pn.case118())
        grid.change_algorithm(self.ALGO)
        V = grid.ac_pf(self.V, 30, 1e-8)
        self.assertEqual(V.size, grid.total_bus())
        self.assertEqual(grid.get_algo().get_nb_iter(), 0)
        np.testing.assert_allclose(np.asarray(grid.solve_JT(self.xbar)),
                                   np.asarray(self.grid.solve_JT(self.xbar)), rtol=1e-8, atol=1e-10)
        d_p, d_v = grid.sensitivities_JT(self.grad_V, self.xbar)
        d_p_ref, d_v_ref = self.grid.sensitivities_JT(self.grad_V, self.xbar)
        np.testing.assert_allclose(d_p, d_p_ref, rtol=1e-8, atol=1e-10)
        np.testing.assert_allclose(d_v, d_v_ref, rtol=1e-8, atol=1e-10)

    def test_refused_without_a_solve(self):
        self.grid.change_p_load(0, 1.)
        with self.assertRaises(RuntimeError):
            self.grid.sensitivities_JT(self.grad_V)


class TestSensitivitiesJTKLU(TestSensitivitiesJT):
    ALGO = "NR_KLU"


if __name__ == "__main__":
    unittest.main()
