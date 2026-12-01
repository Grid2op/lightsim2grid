# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The Newton step scaling OpenLoadFlow would use with some pypowsybl loadflow parameters
(``stateVectorScalingMode`` and its parameters), as the AC algorithm's step-scaling policy
(issue #315)."""

import os
import unittest
import warnings

import numpy as np

from lightsim2grid.algorithm import AlgoConfig, ScalingPolicyType

try:
    import pypowsybl as pp
    import pypowsybl.loadflow as lf
    from lightsim2grid.network import (init_from_pypowsybl, olf_step_scaling, OlfStepScaling,
                                       set_olf_algo_config)
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False

MAX_VOLTAGE_CHANGE = {
    "stateVectorScalingMode": "MAX_VOLTAGE_CHANGE",
    "maxVoltageChangeStateVectorScalingMaxDv": "0.3",
    "maxVoltageChangeStateVectorScalingMaxDphi": "0.7",
}


def _params(**provider):
    return lf.Parameters(provider_parameters=provider)


def _grid(parameters=None, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return init_from_pypowsybl(pp.network.create_ieee14(), olf_parameters=parameters, **kwargs)


def _scaling(grid):
    """(policy, max_dVa, max_dVm, ls_max_iter, ls_rho) of the grid's AC algorithm"""
    cfg = grid.get_ac_algo_config()
    ip, rp = list(cfg.int_params), list(cfg.real_params)
    return ScalingPolicyType(ip[0]), rp[0], rp[1], ip[2], rp[3]


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestOlfStepScaling(unittest.TestCase):
    def test_max_voltage_change(self):
        res = olf_step_scaling(_params(**MAX_VOLTAGE_CHANGE))
        self.assertIsInstance(res, OlfStepScaling)
        self.assertEqual(res.policy, ScalingPolicyType.MaxVoltageChange)
        self.assertEqual(res.max_dVa, 0.7)  # rad
        self.assertEqual(res.max_dVm, 0.3)  # pu

    def test_none(self):
        self.assertEqual(olf_step_scaling(_params(stateVectorScalingMode="NONE")).policy,
                         ScalingPolicyType.NoScaling)

    def test_line_search(self):
        res = olf_step_scaling(_params(stateVectorScalingMode="LINE_SEARCH",
                                       lineSearchStateVectorScalingMaxIteration="7",
                                       lineSearchStateVectorScalingStepFold="2"))
        self.assertEqual(res.policy, ScalingPolicyType.LineSearch)
        self.assertEqual(res.ls_max_iter, 7)
        self.assertEqual(res.ls_rho, 0.5)  # the step is divided by the step fold

    def test_unset_is_olf_default(self):
        # a key left unset is OpenLoadFlow's default, not lightsim2grid's NoScaling
        defaults = lf.get_provider_parameters("OpenLoadFlow")["default"]
        if "stateVectorScalingMode" not in defaults.index:
            self.skipTest("this pypowsybl has no stateVectorScalingMode")
        expected = {"NONE": ScalingPolicyType.NoScaling,
                    "MAX_VOLTAGE_CHANGE": ScalingPolicyType.MaxVoltageChange,
                    "LINE_SEARCH": ScalingPolicyType.LineSearch}[defaults["stateVectorScalingMode"]]
        for parameters in (None, lf.Parameters()):
            res = olf_step_scaling(parameters)
            self.assertEqual(res.policy, expected)
            self.assertEqual(res.max_dVa, float(defaults["maxVoltageChangeStateVectorScalingMaxDphi"]))
            self.assertEqual(res.max_dVm, float(defaults["maxVoltageChangeStateVectorScalingMaxDv"]))
            self.assertEqual(res.ls_max_iter, int(defaults["lineSearchStateVectorScalingMaxIteration"]))
            self.assertAlmostEqual(res.ls_rho, 1. / float(defaults["lineSearchStateVectorScalingStepFold"]))
        # only the mode given: its limits are still OpenLoadFlow's defaults
        res = olf_step_scaling(_params(stateVectorScalingMode="MAX_VOLTAGE_CHANGE"))
        self.assertEqual(res.max_dVm, float(defaults["maxVoltageChangeStateVectorScalingMaxDv"]))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            olf_step_scaling(_params(stateVectorScalingMode="NOT_A_MODE"))
        with self.assertRaises(ValueError):
            olf_step_scaling(_params(stateVectorScalingMode="LINE_SEARCH",
                                     lineSearchStateVectorScalingStepFold="1"))

    def test_apply_to_keeps_the_rest(self):
        grid = _grid(_params(stateVectorScalingMode="NONE"))
        grid.change_algorithm("NROuter_KLU")
        before = grid.get_ac_algo_config()
        scaling = olf_step_scaling(_params(stateVectorScalingMode="LINE_SEARCH",
                                           lineSearchStateVectorScalingMaxIteration="7",
                                           lineSearchStateVectorScalingStepFold="4",
                                           **{k: v for k, v in MAX_VOLTAGE_CHANGE.items()
                                              if k != "stateVectorScalingMode"}))
        res = scaling.apply_to(before)
        ip_b, rp_b = list(before.int_params), list(before.real_params)
        ip, rp = list(res.int_params), list(res.real_params)
        # the input is left alone
        self.assertEqual(list(before.int_params), ip_b)
        self.assertEqual(ip[0], int(ScalingPolicyType.LineSearch))
        self.assertEqual(ip[2], 7)
        self.assertEqual(rp[:2], [0.7, 0.3])
        self.assertEqual(rp[3], 0.25)
        # everything else as it was: the refactor policy, the ordering, ls_c, Iwamoto's,
        # the rgrowth threshold, and the NROuter's own resume flag at the end
        for idx in (1, 3, 4, 5):
            self.assertEqual(ip[idx], ip_b[idx])
        for idx in (2, 4, 5, 6):
            self.assertEqual(rp[idx], rp_b[idx])
        self.assertEqual(len(ip), len(ip_b))
        self.assertEqual(len(rp), len(rp_b))
        with self.assertRaises(ValueError):
            scaling.apply_to(AlgoConfig())


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestSetOlfAlgoConfig(unittest.TestCase):
    def test_init_maps_it(self):
        # the issue's reproduction: init(olf_parameters=...) used to leave NoScaling
        grid = _grid(_params(**MAX_VOLTAGE_CHANGE), olf_rules=True)
        self.assertEqual(_scaling(grid)[:3], (ScalingPolicyType.MaxVoltageChange, 0.7, 0.3))

    def test_init_default(self):
        # olf_parameters=None: the installed OpenLoadFlow's defaults, as for the outer loops
        expected = olf_step_scaling(None)
        policy, max_dva, max_dvm, ls_max_iter, ls_rho = _scaling(_grid())
        self.assertEqual(policy, expected.policy)
        if expected.max_dVa is not None:
            self.assertEqual((max_dva, max_dvm), (expected.max_dVa, expected.max_dVm))

    def test_after_change_algorithm(self):
        params = _params(**MAX_VOLTAGE_CHANGE)
        grid = _grid(params)
        # the configuration belongs to the algorithm: a change of algorithm resets it...
        grid.change_algorithm("NROuter_KLU")
        self.assertEqual(_scaling(grid)[0], ScalingPolicyType.NoScaling)
        grid.set_resume_outer_state(True)
        # ... and the helper puts it back, the rest of the configuration kept
        set_olf_algo_config(grid, params)
        self.assertEqual(_scaling(grid)[:3], (ScalingPolicyType.MaxVoltageChange, 0.7, 0.3))
        self.assertTrue(grid.get_resume_outer_state())
        # kept with the grid
        self.assertEqual(_scaling(grid.copy())[:3], (ScalingPolicyType.MaxVoltageChange, 0.7, 0.3))

    def test_not_a_newton(self):
        grid = _grid(_params(stateVectorScalingMode="NONE"))
        for algo in ("GaussSeidel", "FDPF_XB_SparseLU"):
            grid.change_algorithm(algo)
            with self.assertRaises(ValueError):
                set_olf_algo_config(grid, _params(**MAX_VOLTAGE_CHANGE))

    def test_damps_the_solve(self):
        # small limits: the damped Newton takes more, shorter, steps to the same solution
        damped = {"stateVectorScalingMode": "MAX_VOLTAGE_CHANGE",
                  "maxVoltageChangeStateVectorScalingMaxDv": "0.02",
                  "maxVoltageChangeStateVectorScalingMaxDphi": "0.05"}
        res = {}
        for mode, provider in (("none", {"stateVectorScalingMode": "NONE"}), ("damped", damped)):
            grid = _grid(_params(**provider))
            V = grid.ac_pf(np.ones(grid.total_bus(), dtype=complex), 50, 1e-8)
            self.assertEqual(V.shape, (grid.total_bus(),), f"{mode}: no convergence")
            res[mode] = V, grid.get_algo().get_nb_iter()
        np.testing.assert_allclose(res["damped"][0], res["none"][0], atol=1e-7)
        self.assertGreater(res["damped"][1], res["none"][1])


try:
    import grid2op  # noqa: F401
    from lightsim2grid import LightSimBackend
    HAS_GRID2OP = True
except ImportError:
    HAS_GRID2OP = False


@unittest.skipUnless(HAS_PYPOWSYBL and HAS_GRID2OP, "pypowsybl or grid2op is not installed")
class TestBackendSetOlfAlgoConfig(unittest.TestCase):
    def test_backend(self):
        from grid2op.Exceptions import BackendError
        path = os.path.join(os.path.dirname(os.path.realpath(__file__)), "case_14_iidm")
        backend = LightSimBackend(loader_method="pypowsybl", gen_slack_id=0,
                                  loader_kwargs={"use_buses_for_sub": True, "double_bus_per_sub": False})
        with self.assertRaises(BackendError):
            backend.set_olf_algo_config(_params(**MAX_VOLTAGE_CHANGE))  # no grid yet
        type(backend)._clear_grid_dependant_class_attributes()
        backend.set_env_name("case_14_iidm_TestBackendSetOlfAlgoConfig")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            backend.load_grid(path, "grid.xiidm")
            backend.load_storage_data(path)
            backend.load_redispacthing_data(path)
            backend.assert_grid_correct()
        backend.set_olf_algo_config(_params(**MAX_VOLTAGE_CHANGE))
        self.assertEqual(_scaling(backend._grid)[:3], (ScalingPolicyType.MaxVoltageChange, 0.7, 0.3))
        # remembered: re-applied by reset() and kept by copy()
        backend.reset(path, "grid.xiidm")
        self.assertEqual(_scaling(backend._grid)[:3], (ScalingPolicyType.MaxVoltageChange, 0.7, 0.3))
        self.assertEqual(_scaling(backend.copy()._grid)[:3], (ScalingPolicyType.MaxVoltageChange, 0.7, 0.3))


if __name__ == "__main__":
    unittest.main()
