# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""LSGrid.set_setpoint_change_tol: the smallest change a set-point setter acts on."""

import os
import pickle
import tempfile
import unittest
import warnings

import numpy as np

from lightsim2grid.network import LSGrid, init_from_pandapower

DEFAULT_TOL = 1e-7
SMALL = 5e-8  # below the default tolerance


def _case14():
    import pandapower as pp
    import pandapower.networks as pn
    net = pn.case14()
    pp.create_sgen(net, bus=4, p_mw=3., q_mvar=1.)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        return init_from_pandapower(net)


def _solve(grid):
    V = np.full(grid.total_bus(), 1.04, dtype=complex)
    V = grid.ac_pf(V, 10, 1e-8)
    assert V.shape[0] > 0, "the powerflow diverged"
    return V


# (name, the setter, the stored value it writes)
SETTERS = [
    ("load_p", lambda g, v: g.change_p_load(0, v), lambda g: g.get_loads()[0].target_p_mw),
    ("load_q", lambda g, v: g.change_q_load(0, v), lambda g: g.get_loads()[0].target_q_mvar),
    ("gen_p", lambda g, v: g.change_p_gen(1, v), lambda g: g.get_generators()[1].target_p_mw),
    ("gen_v", lambda g, v: g.change_v_gen(1, v), lambda g: g.get_generators()[1].target_vm_pu),
    ("sgen_p", lambda g, v: g.change_p_sgen(0, v), lambda g: g.get_static_generators()[0].target_p_mw),
    ("sgen_q", lambda g, v: g.change_q_sgen(0, v), lambda g: g.get_static_generators()[0].target_q_mvar),
    ("shunt_p", lambda g, v: g.change_p_shunt(0, v), lambda g: g.get_shunts()[0].target_p_mw),
    ("shunt_q", lambda g, v: g.change_q_shunt(0, v), lambda g: g.get_shunts()[0].target_q_mvar),
    ("trafo_ratio", lambda g, v: g.change_ratio_trafo(0, v), lambda g: g.get_trafos()[0].ratio),
    ("trafo_shift", lambda g, v: g.change_shift_trafo(0, v), lambda g: g.get_trafos()[0].shift_rad),
]


class TestSetpointChangeTol(unittest.TestCase):
    def test_default(self):
        grid = LSGrid()
        self.assertEqual(grid.get_setpoint_change_tol(), DEFAULT_TOL)

    def test_refused(self):
        grid = LSGrid()
        for bad in (-1e-9, np.nan, np.inf):
            with self.assertRaises(RuntimeError):
                grid.set_setpoint_change_tol(bad)
        self.assertEqual(grid.get_setpoint_change_tol(), DEFAULT_TOL)

    def test_default_skips_a_small_change(self):
        grid = _case14()
        for name, setter, getter in SETTERS:
            with self.subTest(name):
                old = getter(grid)
                setter(grid, old + SMALL)
                self.assertEqual(getter(grid), old)

    def test_zero_writes_a_small_change_and_the_solve_sees_it(self):
        for name, setter, getter in SETTERS:
            with self.subTest(name):
                grid = _case14()
                # a shift below 1e-7 is no shift at all for the model: start from one
                grid.change_shift_trafo(0, 0.1)
                _solve(grid)
                grid.set_setpoint_change_tol(0.)
                old = getter(grid)
                new = old + SMALL
                setter(grid, new)
                self.assertEqual(getter(grid), new)
                # a stale Ybus / Sbus would differ from the ones a cold copy builds by the
                # effect of the change (more than 1e-10 here); the same inputs give them to
                # the last bits
                V = _solve(grid)
                ref = grid.copy()
                _solve(ref)
                np.testing.assert_allclose(grid.get_Ybus().toarray(), ref.get_Ybus().toarray(),
                                           rtol=0., atol=1e-13)
                np.testing.assert_allclose(grid.get_Sbus(), ref.get_Sbus(), rtol=0., atol=1e-13)
                if name == "gen_v":
                    # in neither: the voltage of the bus it holds
                    bus = grid.get_generators()[1].bus_id
                    self.assertAlmostEqual(abs(V[bus]), new, delta=1e-12)

    def test_zero_writes_one_ulp(self):
        grid = _case14()
        grid.set_setpoint_change_tol(0.)
        for name, setter, getter in SETTERS:
            with self.subTest(name):
                old = getter(grid)
                new = np.nextafter(old, np.inf)
                setter(grid, new)
                self.assertEqual(getter(grid), new)
        weight = grid.get_generators()[0].slack_weight
        grid.add_gen_slackbus(0, np.nextafter(weight, np.inf))
        self.assertEqual(grid.get_generators()[0].slack_weight, np.nextafter(weight, np.inf))

    def test_slack_weight(self):
        grid = _case14()
        weight = grid.get_generators()[0].slack_weight
        grid.add_gen_slackbus(0, weight + SMALL)
        self.assertEqual(grid.get_generators()[0].slack_weight, weight)
        grid.set_setpoint_change_tol(0.)
        grid.add_gen_slackbus(0, weight + SMALL)
        self.assertEqual(grid.get_generators()[0].slack_weight, weight + SMALL)

    def test_nan_always_counts(self):
        # a change from or to NaN is a change, whatever the tolerance
        grid = _case14()
        grid.change_p_load(0, np.nan)
        self.assertTrue(np.isnan(grid.get_loads()[0].target_p_mw))
        grid.change_p_load(0, 1.)
        self.assertEqual(grid.get_loads()[0].target_p_mw, 1.)

    def test_dcline_p(self):
        from lightsim2grid.tests._exotic_elements_case_ls import build_exotic_elements_case_grid
        grid = build_exotic_elements_case_grid()
        old = grid.get_dclines()[0].target_p1_mw
        grid.change_p_dcline(0, old + SMALL)
        self.assertEqual(grid.get_dclines()[0].target_p1_mw, old)
        grid.set_setpoint_change_tol(0.)
        grid.change_p_dcline(0, old + SMALL)
        self.assertEqual(grid.get_dclines()[0].target_p1_mw, old + SMALL)
        # the stations, the sides of the line, follow the grid's tolerance too
        grid.set_setpoint_change_tol(DEFAULT_TOL)
        grid.change_p_dcline(0, old)
        self.assertEqual(grid.get_dclines()[0].target_p1_mw, old + SMALL)

    def test_kept(self):
        grid = _case14()
        grid.set_setpoint_change_tol(0.)
        others = [grid.copy(), pickle.loads(pickle.dumps(grid))]
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "grid.lsb")
            grid.save_binary(path)
            others.append(LSGrid.load_binary(path))
        for other in others:
            self.assertEqual(other.get_setpoint_change_tol(), 0.)
            # pushed to the containers, not only remembered by the grid
            old = other.get_loads()[0].target_p_mw
            other.change_p_load(0, old + SMALL)
            self.assertEqual(other.get_loads()[0].target_p_mw, old + SMALL)

    def test_binary_format_22_reads_the_default(self):
        from test_binary_serialization import FIXTURE_PATH_22
        grid = LSGrid.load_binary(FIXTURE_PATH_22)
        self.assertEqual(grid.get_setpoint_change_tol(), DEFAULT_TOL)

    def test_compared(self):
        from lightsim2grid.network.compare_lsgrid import compare_network_input
        grid = _case14()
        other = grid.copy()
        other.set_setpoint_change_tol(0.)
        res = compare_network_input(grid, other)
        self.assertIn("grid_settings", res)
        self.assertIn("setpoint_change_tol", res["grid_settings"])


if __name__ == "__main__":
    unittest.main()
