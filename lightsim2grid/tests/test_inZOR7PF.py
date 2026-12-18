# Copyright (c) 2020-2026, RTE (https://www.rte-france.com) and contributors
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

import unittest
import warnings

import numpy as np

from lightsim2grid import (
    inZOR7PFContingencyAnalysis,
    inZOR7PFParams,
    inZOR7PFRouter,
    make_inzor7pf_router,
    run_contingency_analysis_inzor7pf,
)
from lightsim2grid.lightsim2grid_cpp import (
    ContingencyAnalysisCPP,
    DistributedSlack,
    ReactiveLimits,
)

try:
    import pandapower as pp
    import pandapower.networks as pn
    from lightsim2grid.network import init_from_pandapower

    HAS_PANDAPOWER = True
except ImportError:
    HAS_PANDAPOWER = False

try:
    import grid2op
    from lightsim2grid import LightSimBackend, inZOR7PFBackend

    HAS_GRID2OP = True
except ImportError:
    HAS_GRID2OP = False


def _kcl_max_mva(gm, V):
    Y = gm.get_Ybus_solver()
    S = gm.get_Sbus_solver()
    pv = set(int(i) for i in gm.get_pv_solver())
    pq = set(int(i) for i in gm.get_pq_solver())
    mis = V * np.conj(Y @ V) - S
    sn = float(gm.get_sn_mva())
    err = 0.0
    for idx in pv:
        err = max(err, abs(mis[idx].real) * sn)
    for idx in pq:
        err = max(err, abs(mis[idx].real) * sn, abs(mis[idx].imag) * sn)
    return err


class TestInZOR7PF(unittest.TestCase):
    def test_params_defaults_and_updates(self):
        p = inZOR7PFParams()
        self.assertTrue(p.use_static_pivot)
        self.assertTrue(p.use_chord)
        self.assertEqual(p.chord_min_bus, 30)
        self.assertEqual(p.every_n_val, 2)
        self.assertTrue(p.use_outer_dist)
        self.assertTrue(p.use_outer_resume)
        self.assertTrue(p.use_damped_rescue)

        p.chord_min_bus = 50
        p.use_chord = False
        self.assertEqual(p.chord_min_bus, 50)
        self.assertFalse(p.use_chord)

    @unittest.skipUnless(HAS_PANDAPOWER, "pandapower required")
    def test_loopfree_sequential_and_corrupted_warmstart(self):
        for cname, expect_chord in (("case14", False), ("case118", True), ("case300", True)):
            net = getattr(pn, cname)()
            gm = init_from_pandapower(net)
            n_bus = int(gm.total_bus())
            V_flat = np.ones(n_bus, dtype=complex)
            V_nom = gm.ac_pf(V_flat.copy(), 20, 1e-6)
            self.assertEqual(V_nom.shape[0], n_bus)

            router = make_inzor7pf_router(gm, V_nom, max_iter=15, tol=1e-6, outer_mode=False)
            self.assertEqual(router.chord_allowed(), expect_chord)
            self.assertFalse(router.outer_mode())

            loads = gm.get_loads()
            base_p = [float(l.target_p_mw) for l in loads]
            base_q = [float(l.target_q_mvar) for l in loads]

            for t in range(10):
                sc = 1.0 + 0.025 * np.sin(0.4 * t)
                for i in range(len(base_p)):
                    gm.change_p_load(i, base_p[i] * sc)
                    gm.change_q_load(i, base_q[i] * sc)
                V = router.solve_step(gm)
                self.assertEqual(V.shape[0], n_bus)
                self.assertTrue(np.all(np.isfinite(V)))
                self.assertLessEqual(_kcl_max_mva(gm, V), 1e-3)

            # Corrupted warm-start memory must be rejected and recovered cleanly
            V_bad = np.full(n_bus, 5.0 + 3.0j, dtype=complex)
            V_rec = router.solve_step_mem(gm, V_bad)
            self.assertEqual(V_rec.shape[0], n_bus)
            self.assertTrue(np.all(np.isfinite(V_rec)))
            self.assertLessEqual(_kcl_max_mva(gm, V_rec), 1e-3)

            router.reset()
            self.assertEqual(router.n_seen(), 0)

    @unittest.skipUnless(HAS_PANDAPOWER, "pandapower required")
    def test_cold_iid_mode2(self):
        net = pn.case118()
        gm = init_from_pandapower(net)
        n_bus = int(gm.total_bus())
        V_flat = np.ones(n_bus, dtype=complex)
        V_nom = gm.ac_pf(V_flat.copy(), 20, 1e-6)

        router = make_inzor7pf_router(gm, V_nom, max_iter=15, tol=1e-6, outer_mode=False)
        loads = gm.get_loads()
        base_p = [float(l.target_p_mw) for l in loads]
        base_q = [float(l.target_q_mvar) for l in loads]

        gm_ref = gm.copy()
        for sc in (0.95, 1.03, 1.07):
            for i in range(len(base_p)):
                gm.change_p_load(i, base_p[i] * sc)
                gm.change_q_load(i, base_q[i] * sc)
                gm_ref.change_p_load(i, base_p[i] * sc)
                gm_ref.change_q_load(i, base_q[i] * sc)
            V_7 = router.solve_step_cold(gm, V_flat)
            V_ref = gm_ref.ac_pf(V_flat.copy(), 20, 1e-6)
            self.assertEqual(V_7.shape[0], n_bus)
            self.assertFalse(router.last_used_fb())
            self.assertLess(np.max(np.abs(V_7 - V_ref)), 1e-6)

    @unittest.skipUnless(HAS_PANDAPOWER, "pandapower required")
    def test_industrial_outer_loops_and_discrete_flag(self):
        net = pn.case118()
        gm = init_from_pandapower(net)
        n_bus = int(gm.total_bus())
        V_flat = np.ones(n_bus, dtype=complex)

        gm.clear_outer_loops()
        gm.add_outer_loop(DistributedSlack())
        gm.add_outer_loop(ReactiveLimits())
        V_nom = inZOR7PFRouter.solve_nominal_industrial(gm, V_flat, max_iter=50, tol=1e-6)
        self.assertEqual(V_nom.shape[0], n_bus)

        router = make_inzor7pf_router(gm, V_nom, max_iter=40, tol=1e-6, outer_mode=True)
        self.assertTrue(router.outer_mode())
        self.assertTrue(router.chord_allowed())

        loads = gm.get_loads()
        base_p = [float(l.target_p_mw) for l in loads]
        base_q = [float(l.target_q_mvar) for l in loads]
        for sc in (0.98, 1.02, 1.04):
            for i in range(len(base_p)):
                gm.change_p_load(i, base_p[i] * sc)
                gm.change_q_load(i, base_q[i] * sc)
            V = router.solve_step(gm)
            self.assertEqual(V.shape[0], n_bus)
            self.assertTrue(np.all(np.isfinite(V)))

        # Discrete outer-loop flag must disable Chord automatically
        r_disc = inZOR7PFRouter(V_nom, inZOR7PFParams(), 40, 1e-6, 100.0, True, True, True)
        self.assertFalse(r_disc.chord_allowed())

    @unittest.skipUnless(HAS_PANDAPOWER, "pandapower required")
    def test_zero_loss_n1_contingency_analysis(self):
        net = pn.case118()
        gm = init_from_pandapower(net)
        n_bus = int(gm.total_bus())
        V_flat = np.ones(n_bus, dtype=complex)
        V_nom = gm.ac_pf(V_flat.copy(), 20, 1e-6)

        line_ids = list(range(min(40, len(gm.get_lines()))))
        ca_ref = ContingencyAnalysisCPP(gm)
        ca_ref.nb_thread = 2
        ca_ref.add_multiple_n1(line_ids)
        ca_ref.compute(V_nom, 15, 1e-5)
        mask_ref = np.array(ca_ref.converged_mask(), dtype=bool)
        V_ref = np.array(ca_ref.get_voltages(), copy=True)

        V_7, mask_7, dt_s, _ = run_contingency_analysis_inzor7pf(
            gm, V_nom, line_ids, n_threads=2, max_iter=15, tol=1e-5
        )
        self.assertGreaterEqual(dt_s, 0.0)
        # Zero-loss guarantee: every contingency converged by baseline must converge in inZOR7PF
        self.assertTrue(np.all(mask_7[mask_ref]))
        self.assertLess(np.max(np.abs(V_7[mask_ref] - V_ref[mask_ref])), 1e-5)

        # Reusable object path
        ca_obj = inZOR7PFContingencyAnalysis(gm, line_ids, n_threads=2)
        V_7b, mask_7b, _ = ca_obj.compute(V_nom, max_iter=15, tol=1e-5)
        self.assertTrue(np.array_equal(mask_7, mask_7b))
        self.assertLess(np.max(np.abs(V_7[mask_7] - V_7b[mask_7])), 1e-9)

    @unittest.skipUnless(HAS_GRID2OP, "grid2op required")
    def test_grid2op_backend_equivalence(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            env_ref = grid2op.make("l2rpn_case14_sandbox", test=True, backend=LightSimBackend())
            env_7 = grid2op.make("l2rpn_case14_sandbox", test=True, backend=inZOR7PFBackend())
        try:
            env_ref.seed(0)
            env_7.seed(0)
            obs_r = env_ref.reset()
            obs_7 = env_7.reset()
            self.assertLess(np.max(np.abs(obs_r.a_or - obs_7.a_or)), 1e-6)
            self.assertLess(np.max(np.abs(obs_r.gen_p - obs_7.gen_p)), 1e-6)

            for _ in range(25):
                obs_r, _, done_r, _ = env_ref.step(env_ref.action_space())
                obs_7, _, done_7, _ = env_7.step(env_7.action_space())
                self.assertEqual(done_r, done_7)
                if done_r:
                    break
                self.assertLess(np.max(np.abs(obs_r.a_or - obs_7.a_or)), 1e-6)
                self.assertLess(np.max(np.abs(obs_r.gen_p - obs_7.gen_p)), 1e-6)

            # Verify copy() and reset()
            b_copy = env_7.backend.copy()
            self.assertIsNotNone(b_copy)
            obs_7_r = env_7.reset()
            self.assertEqual(obs_7_r.a_or.shape, obs_r.a_or.shape)
        finally:
            env_ref.close()
            env_7.close()


if __name__ == "__main__":
    unittest.main()
