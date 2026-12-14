# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The NROuter_* algorithms (OpenLoadFlow's outer loops around a single-slack Newton), seen
from python. The driver itself is tested in C++ (src/tests/test_outer_loop_driver.cpp) with
scripted loops; each loop has its own test file."""

import copy
import pickle
import os
import sys
import unittest
import warnings

import numpy as np
import pandapower.networks as pn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lightsim2grid.network import init_from_pandapower
from lightsim2grid.algorithm import ErrorType, OuterLoopStatus, DistributedSlack, ReactiveLimits

try:
    from lightsim2grid.algorithm import NROuter_KLU  # noqa: F401
    OUTER, SING, DIST = "NROuter_KLU", "NRSing_KLU", "NROuterDist_KLU"
except ImportError:
    OUTER, SING, DIST = "NROuter_SparseLU", "NRSing_SparseLU", "NROuterDist_SparseLU"


def _grid(algo):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        grid = init_from_pandapower(pn.case118())
    grid.change_algorithm(algo)
    return grid


def _solve(grid):
    return grid.ac_pf(np.full(grid.total_bus(), 1.04 + 0j), 30, 1e-8)


class TestNROuter(unittest.TestCase):
    def test_without_loop_it_is_the_single_slack_newton(self):
        V_ref = _solve(_grid(SING))
        grid = _grid(OUTER)
        grid.clear_outer_loops()
        V = _solve(grid)
        self.assertEqual(V.shape, V_ref.shape)
        self.assertTrue(np.array_equal(V, V_ref))
        stats = grid.get_algo().get_outer_loop_stats()
        self.assertEqual(stats.status, OuterLoopStatus.STABLE)
        self.assertEqual(stats.nb_outer_iterations, 0)
        self.assertEqual(len(stats.nr_iterations), 1)
        self.assertTrue(grid.get_algo().supports_outer_loops())

    def test_one_analysis_over_several_solves(self):
        grid = _grid(OUTER)
        for _ in range(3):
            self.assertGreater(_solve(grid).shape[0], 0)
        self.assertEqual(grid.get_algo().get_linear_solver_stats().nb_analyze, 1)

    def test_loop_list(self):
        grid = _grid(OUTER)
        default = grid.get_outer_loops()
        grid.clear_outer_loops()
        self.assertEqual(grid.get_outer_loops(), [])
        grid.reset_outer_loops()
        self.assertEqual([l.name() for l in grid.get_outer_loops()], [l.name() for l in default])
        with self.assertRaises(RuntimeError):
            grid.add_outer_loop(None)

    def test_config_holds_only_the_resume_flag(self):
        grid = _grid(OUTER)
        cfg = grid.get_ac_algo_config()
        # the Newton's 5 + 7 parameters (the 7th real one its rgrowth_threshold), then
        # resume_outer_state: the driver's OpenLoadFlow parameters are the grid's
        self.assertEqual(len(cfg.int_params), 6)
        self.assertEqual(len(cfg.real_params), 7)
        self.assertEqual(cfg.int_params[5], 0)
        ip = list(cfg.int_params)
        ip[5] = 1
        cfg.int_params = ip
        grid.set_ac_algo_config(cfg)
        self.assertEqual(grid.get_ac_algo_config().int_params[5], 1)
        # a copy keeps the algorithm and its configuration
        grid2 = grid.copy()
        self.assertTrue(grid2.get_algo().supports_outer_loops())
        self.assertEqual(grid2.get_ac_algo_config().int_params[5], 1)
        self.assertEqual(copy.deepcopy(grid).get_ac_algo_config().int_params[5], 1)

    def test_driver_parameters(self):
        from lightsim2grid.algorithm import OuterLoopDriverParams
        grid = _grid(OUTER)
        # OpenLoadFlow's own defaults (OpenLoadFlowParameters, v2.3.0) on a grid not read
        # from pypowsybl
        self.assertEqual(grid.get_outer_loop_driver_params(),
                         OuterLoopDriverParams(max_outer_iterations=20, voltage_remote_control_robust_mode=True,
                                               min_realistic_voltage=0.5, max_realistic_voltage=2.,
                                               min_nominal_voltage_realistic_check=0.))
        params = OuterLoopDriverParams(max_outer_iterations=7, min_realistic_voltage=0.7)
        grid.set_outer_loop_driver_params(params)
        for other in (grid.copy(), copy.deepcopy(grid), pickle.loads(pickle.dumps(grid))):
            self.assertEqual(other.get_outer_loop_driver_params(), params)
        # handed to the algorithm with the loops
        self.assertGreater(_solve(grid).shape[0], 0)
        with self.assertRaises(RuntimeError):
            OuterLoopDriverParams(min_realistic_voltage=2., max_realistic_voltage=1.5)
        with self.assertRaises(RuntimeError):
            grid.set_outer_loop_driver_params(OuterLoopDriverParams(max_outer_iterations=-1))
        # the cap is the grid's: none at all stops after the first solve
        grid.set_outer_loop_driver_params(OuterLoopDriverParams(max_outer_iterations=0))
        _solve(grid)
        self.assertEqual(grid.get_algo().get_outer_loop_stats().nb_outer_iterations, 0)

    def test_unrealistic_state(self):
        from lightsim2grid.algorithm import OuterLoopDriverParams
        grid = _grid(OUTER)
        # nothing is realistic any more, at any nominal voltage
        grid.set_outer_loop_driver_params(OuterLoopDriverParams(min_realistic_voltage=1.2, max_realistic_voltage=1.3,
                                                                min_nominal_voltage_realistic_check=0.))
        self.assertEqual(_solve(grid).shape[0], 0)
        self.assertEqual(grid.get_algo().get_error(), ErrorType.UnrealisticState)
        self.assertTrue(grid.get_algo().get_outer_loop_stats().unrealistic_state)

    def test_saved_loop_list(self):
        import os
        import tempfile
        from lightsim2grid.network import LSGrid
        grid = _grid(OUTER)
        # the default list is saved as such, a list of the grid's own loop by loop
        for other in (pickle.loads(pickle.dumps(grid)), copy.deepcopy(grid)):
            self.assertEqual([l.name() for l in other.get_outer_loops()], [l.name() for l in grid.get_outer_loops()])
        grid.clear_outer_loops()
        grid.add_outer_loop(ReactiveLimits(max_pq_pv_switch=5, min_realistic_voltage=0.7))
        grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=2.))
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            grid.save_binary(path)
            from_file = LSGrid.load_binary(path)
        for other in (pickle.loads(pickle.dumps(grid)), copy.deepcopy(grid), from_file):
            loops = other.get_outer_loops()
            self.assertEqual([l.name() for l in loops], ["ReactiveLimits", "DistributedSlack"])
            self.assertEqual(loops[0].max_pq_pv_switch, 5)
            self.assertEqual(loops[0].min_realistic_voltage, 0.7)
            # what the loop leaves to the driver stays so
            self.assertTrue(np.isnan(loops[0].max_realistic_voltage))
            self.assertIsNone(loops[0].robust_mode)
            self.assertEqual(loops[1].slack_bus_p_max_mismatch_mw, 2.)
        grid.clear_outer_loops()
        self.assertEqual(pickle.loads(pickle.dumps(grid)).get_outer_loops(), [])

    def test_saved_grid_settings(self):
        # what the outer loops read off the grid besides the loops themselves: a grid read
        # back without it solves to another state
        import tempfile
        from lightsim2grid.network import LSGrid
        grid = _grid(OUTER)
        n_gen = len(grid.get_generators())
        grid.set_keep_vinit_at_group_controlled_buses(True)
        grid.set_hold_frozen_regulators(True)
        grid.set_dc_distribute_slack_on_can_participate(True)
        grid.set_reactive_dispatch_olf(True)
        grid.set_reference_slack_bus(3)
        grid.set_gen_reactive_range_max(np.arange(n_gen, dtype=float))
        grid.set_gen_raw_target_q(np.full(n_gen, np.nan))
        grid.set_gen_capability_curves(np.array([0, 0, 2], dtype=np.int32), np.array([50., 0., 10.]),
                                       np.array([-20., -10., -5.]), np.array([30., 10., 5.]))
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            grid.save_binary(path)
            from_file = LSGrid.load_binary(path)
        for other in (pickle.loads(pickle.dumps(grid)), copy.deepcopy(grid), from_file):
            self.assertTrue(other.get_keep_vinit_at_group_controlled_buses())
            self.assertTrue(other.get_hold_frozen_regulators())
            self.assertTrue(other.get_dc_distribute_slack_on_can_participate())
            self.assertTrue(other.get_reactive_dispatch_olf())
            self.assertEqual(other.get_reference_slack_bus(), 3)
            np.testing.assert_array_equal(other.get_gen_reactive_range_max(), np.arange(n_gen, dtype=float))
            self.assertTrue(np.all(np.isnan(other.get_gen_raw_target_q())))
            self.assertEqual(other.get_gen_raw_target_q().shape, (n_gen,))
            self.assertEqual(other.get_station_reactive_range_max(1).shape, (0,))
            self.assertEqual(other.gen_limits_at(0, 25.), (-15., 20.))
            self.assertEqual(other.gen_limits_at(1, 25.), (None, None))
        # the defaults read back as such
        fresh = pickle.loads(pickle.dumps(_grid(OUTER)))
        self.assertFalse(fresh.get_keep_vinit_at_group_controlled_buses())
        self.assertEqual(fresh.get_reference_slack_bus(), -1)
        self.assertEqual(fresh.get_gen_reactive_range_max().shape, (0,))

    def test_same_results_after_load_binary(self):
        # a grid built with OpenLoadFlow's loading rules and its outer loops, saved before any
        # solve: read back, it solves to the very same state
        try:
            import pypowsybl as pp
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        import tempfile
        from lightsim2grid.network import LSGrid
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl, OlfLoadingParameters
        net = pp.network.create_ieee300()
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, sort_index=False, buses_for_sub=False,
                                       keep_half_open_lines=True, fuse_zero_impedance_branches=True,
                                       olf_rules=OlfLoadingParameters(reactive_limits=True))
        grid.change_algorithm(OUTER)
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack())
        grid.add_outer_loop(ReactiveLimits())
        grid.set_keep_vinit_at_group_controlled_buses(True)
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            grid.save_binary(path)
            from_file = LSGrid.load_binary(path)

        def solve(model):
            model.set_dc_distribute_slack_on_can_participate(True)
            flat = np.full(model.total_bus(), 1.0 + 0j)
            V0 = np.exp(1j * np.angle(model.dc_pf(flat, 30, 1e-10)))
            return model.ac_pf(V0, 30, 1e-9)
        V = solve(grid)
        self.assertGreater(V.shape[0], 0)
        self.assertGreater(grid.get_algo().get_outer_loop_stats().nb_outer_iterations, 0)
        np.testing.assert_array_equal(solve(from_file), V)
        np.testing.assert_array_equal(from_file.get_gen_res()[1], grid.get_gen_res()[1])

    def test_resume_outer_state_from_the_grid(self):
        # issue #258: set without going through int_params of the AC AlgoConfig
        grid = _grid(SING)
        self.assertFalse(grid.get_resume_outer_state())
        with self.assertRaises(RuntimeError):
            grid.set_resume_outer_state(True)
        grid.change_algorithm(OUTER)
        self.assertFalse(grid.get_resume_outer_state())
        cfg_before = grid.get_ac_algo_config()
        grid.set_resume_outer_state(True)
        self.assertTrue(grid.get_resume_outer_state())
        # the algorithm's own flag, the Newton's parameters untouched
        cfg = grid.get_ac_algo_config()
        self.assertEqual(list(cfg.int_params[:-1]), list(cfg_before.int_params[:-1]))
        self.assertEqual(list(cfg.real_params), list(cfg_before.real_params))
        self.assertEqual(cfg.int_params[-1], 1)
        # kept with the algorithm's configuration
        self.assertTrue(grid.copy().get_resume_outer_state())
        self.assertTrue(pickle.loads(pickle.dumps(grid)).get_resume_outer_state())
        grid.set_resume_outer_state(False)
        self.assertFalse(grid.get_resume_outer_state())
        self.assertEqual(grid.get_ac_algo_config().int_params[-1], 0)
        # the algorithm's configuration is what the grid reads
        cfg = grid.get_ac_algo_config()
        cfg.int_params = list(cfg.int_params[:-1]) + [1]
        grid.set_ac_algo_config(cfg)
        self.assertTrue(grid.get_resume_outer_state())
        # a change of algorithm starts from the new one's (off)
        grid.change_algorithm(SING)
        self.assertFalse(grid.get_resume_outer_state())

    def test_standalone_algorithm(self):
        from lightsim2grid import algorithm
        algo = getattr(algorithm, OUTER)()
        algo.resume_outer_state = True
        self.assertTrue(algo.resume_outer_state)
        self.assertEqual(algo.get_outer_loop_driver_params().max_outer_iterations, 20)
        self.assertEqual(algo.get_outer_loop_stats().nb_outer_iterations, 0)


class TestDistributedSlack(unittest.TestCase):
    """OpenLoadFlow's DistributedSlack loop, from python, on pypowsybl's IEEE 14-bus grid built
    with OpenLoadFlow's loading rules (which flag the units taking part in the slack)."""

    @staticmethod
    def _net():
        import pypowsybl as pp
        net = pp.network.create_ieee14()
        gen = net.get_generators()
        net.update_generators(id=list(gen.index), min_p=[0.] * len(gen), max_p=[300.] * len(gen),
                              target_p=list(gen["target_p"].where(gen["target_p"] > 0., 10.)))
        return net

    def _grid(self, **kwargs):
        try:
            from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            return init_from_pypowsybl(self._net(), olf_rules=True, **kwargs)

    def test_in_the_default_list(self):
        from lightsim2grid.algorithm import DistributedSlack
        grid = self._grid(gen_slack_id="B1-G")
        self.assertEqual([loop.name() for loop in grid.get_outer_loops()],
                         ["DistributedSlack", "AcHvdcAcEmulationLimits", "VoltageMonitoring", "ReactiveLimits"])
        loop = DistributedSlack(slack_bus_p_max_mismatch_mw=2., fail_on_residue=False,
                                p_residue_eps_mw=1e-2, moved_fraction=0.5)
        self.assertEqual(loop.slack_bus_p_max_mismatch_mw, 2.)
        self.assertFalse(loop.fail_on_residue)
        self.assertEqual(loop.p_residue_eps_mw, 1e-2)
        self.assertEqual(loop.moved_fraction, 0.5)
        # set at construction only
        with self.assertRaises(AttributeError):
            loop.slack_bus_p_max_mismatch_mw = 3.
        with self.assertRaises(RuntimeError):
            DistributedSlack(p_residue_eps_mw=-1.)

    def test_same_as_the_newton_distributed_slack(self):
        from lightsim2grid.algorithm import DistributedSlack
        gen_ids = list(self._net().get_generators().index)
        # every unit has the same key here (max_p / default droop), as the in-Newton slack's
        ref = self._grid(gen_slack_id={gen_id: 1. for gen_id in gen_ids})
        ref.change_algorithm(SING.replace("NRSing", "NR"))
        V_ref = _solve(ref)
        grid = self._grid(gen_slack_id="B1-G")
        grid.change_algorithm(OUTER)
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=1e-6))
        V = _solve(grid)
        self.assertEqual(V.shape, V_ref.shape)
        stats = grid.get_algo().get_outer_loop_stats()
        self.assertEqual(stats.status, OuterLoopStatus.STABLE)
        self.assertGreater(stats.nb_outer_iterations, 0)
        self.assertEqual(grid.get_algo().get_linear_solver_stats().nb_analyze, 1)
        # the loop stops at OpenLoadFlow's residue (1e-3 MW)
        self.assertLess(np.abs(V - V_ref).max(), 1e-5)
        p = np.array([gen.res_p_mw for gen in grid.get_generators()])
        p_ref = np.array([gen.res_p_mw for gen in ref.get_generators()])
        self.assertLess(np.abs(p - p_ref).max(), 2e-3)

    def test_run_without_participant(self):
        """No unit can join the slack (#269, regression baseline 12): the generator the loader
        made the slack no longer can once the caller says so, since a loader writes
        ``can_join_slack`` and the old API's mark (cause 9) is gone. Nothing then takes the
        mismatch, whatever the unit's limits: with run_without_participant and fail_on_residue the
        loop fails at its first check, as OpenLoadFlow with distributedSlack on and nothing to
        share on; otherwise the solve converges, the mismatch left on the angle reference
        (ActivePowerUnbalanced)."""
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
        net = self._net()
        net.update_loads(id="B3-L", p0=150.)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, gen_slack_id=0)
        n_gen = len(grid.get_generators())
        self.assertTrue(grid.get_generators()[0].can_join_slack)
        grid.set_gen_can_participate_slack([False] * n_gen, np.ones(n_gen))
        self.assertFalse(any(gen.can_join_slack for gen in grid.get_generators()))
        min_p = np.array([gen.min_p_mw for gen in grid.get_generators()])
        max_p = np.array([gen.max_p_mw for gen in grid.get_generators()])
        at_max_p = max_p.copy()
        at_max_p[0] = grid.get_generators()[0].target_p_mw
        for algo in (OUTER, DIST):
            for capped, run, fail, expected in ((False, False, True, OuterLoopStatus.STABLE),
                                                (False, True, True, OuterLoopStatus.FAILED),
                                                (True, False, True, OuterLoopStatus.STABLE),
                                                (True, True, False, OuterLoopStatus.STABLE),
                                                (True, True, True, OuterLoopStatus.FAILED)):
                with self.subTest(algo=algo, capped=capped, run=run, fail=fail):
                    grid.set_gen_p_limits(min_p, at_max_p if capped else max_p)
                    loop = DistributedSlack(slack_bus_p_max_mismatch_mw=1., fail_on_residue=fail,
                                            run_without_participant=run)
                    self.assertEqual(loop.run_without_participant, run)
                    self.assertEqual(pickle.loads(pickle.dumps(loop)).run_without_participant, run)
                    grid.change_algorithm(algo)
                    grid.clear_outer_loops()
                    grid.add_outer_loop(loop)
                    V = _solve(grid)
                    stats = grid.get_algo().get_outer_loop_stats()
                    self.assertEqual(stats.status, expected)
                    self.assertEqual(V.shape[0] > 0, expected == OuterLoopStatus.STABLE)
                    if expected == OuterLoopStatus.FAILED:
                        self.assertEqual(grid.get_algo().get_error(), ErrorType.OuterLoopFailed)
                        self.assertEqual(stats.failed_loop, "DistributedSlack")
                        self.assertEqual(stats.nb_outer_iterations, 0)
                    else:
                        self.assertEqual(grid.get_algo().get_error(), ErrorType.ActivePowerUnbalanced)
                        self.assertGreater(abs(grid.get_active_power_mismatch()), 1.)

    def test_residue_below_the_threshold_is_no_failure(self):
        """Every unit at its max_p, more load than their targets: what they cannot take is a
        failure (fail_on_residue) only above slack_bus_p_max_mismatch_mw, as OpenLoadFlow does not
        share a mismatch below it. Around the distributed-slack Newton the check failed whatever
        the threshold."""
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
        net = self._net()
        net.update_loads(id="B3-L", p0=150.)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, olf_rules=True, gen_slack_id="B1-G")
        gens = grid.get_generators()
        grid.set_gen_p_limits(np.array([gen.min_p_mw for gen in gens]), np.array([gen.target_p_mw for gen in gens]))
        for algo in (OUTER, DIST):
            for threshold, expected in ((1e6, OuterLoopStatus.STABLE), (1., OuterLoopStatus.FAILED)):
                with self.subTest(algo=algo, threshold=threshold):
                    grid.change_algorithm(algo)
                    grid.clear_outer_loops()
                    grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=threshold, fail_on_residue=True))
                    V = _solve(grid)
                    self.assertEqual(grid.get_algo().get_outer_loop_stats().status, expected)
                    self.assertEqual(V.shape[0] > 0, expected == OuterLoopStatus.STABLE)

    def _olf_and_ls(self, net_fun, names):
        """OpenLoadFlow's P of `names` on `net_fun()`, and lightsim2grid's with NR_*, NROuter_*
        and NROuterDist_* on the same network loaded with OpenLoadFlow's rules and outer loops."""
        import pypowsybl as pp
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
        params = pp.loadflow.Parameters()
        net = net_fun()
        self.assertEqual(pp.loadflow.run_ac(net, params)[0].status.name, "CONVERGED")
        olf = (-net.get_generators()["p"]).loc[names].to_numpy(float)
        res = {}
        for algo in (SING.replace("NRSing", "NR"), OUTER, DIST):
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                grid = init_from_pypowsybl(net_fun(), olf_rules=True, olf_parameters=params)
            cfg = grid.get_ac_algo_config()
            grid.change_algorithm(algo)
            grid.set_ac_algo_config(cfg)
            V = grid.ac_pf(np.full(grid.total_bus(), grid.get_init_vm_pu() + 0j), 30, 1e-8)
            p = dict(zip([gen.name for gen in grid.get_generators()], grid.get_gen_res()[0]))
            res[algo] = (V.shape[0] > 0, grid.get_algo(), np.array([p[name] for name in names]))
        return olf, res

    def _check_shared_on_the_slack_bus(self, olf, res):
        for algo, (converged, algo_obj, p) in res.items():
            with self.subTest(algo=algo):
                self.assertTrue(converged)
                if algo != SING.replace("NRSing", "NR"):
                    stats = algo_obj.get_outer_loop_stats()
                    self.assertEqual(stats.status, OuterLoopStatus.STABLE)
                    # a move on the slack bus changes no equation: its re-solve takes no Newton
                    # iteration and settles the loop (#264), it does not cycle to the budget
                    self.assertLessEqual(stats.nb_outer_iterations, 1)
                # OpenLoadFlow leaves at most its slackBusPMaxMismatch on the slack bus
                self.assertLess(np.abs(p - olf).max(), 1.)
                self.assertLess(abs(p.sum() - olf.sum()), 1e-2)

    def test_units_on_the_slack_bus_take_part(self):
        """Issue #336 without hvdc: every unit OpenLoadFlow shares the slack on sits on the slack
        bus (two of them here). They were left out of the DistributedSlack loop, which then found
        no participant at all and failed (FAIL_RESIDUE) on a mismatch those units can take; flagged
        "can participate in the slack", they take it, as with OpenLoadFlow."""
        def net_():
            net = self._net()
            gen = net.get_generators()
            net.create_generators(id="B1-G2", voltage_level_id="VL1", bus_id="B1", min_p=0., max_p=300.,
                                  target_p=50., target_v=gen.loc["B1-G", "target_v"], voltage_regulator_on=True)
            net.update_generators(id="B1-G", target_p=gen.loc["B1-G", "target_p"] - 50.)
            # more load than the targets: a mismatch above slackBusPMaxMismatch
            net.update_loads(id="B3-L", p0=net.get_loads().loc["B3-L", "p0"] + 10.)
            gen = net.get_generators()
            net.create_extensions("activePowerControl", id=list(gen.index), droop=[4.] * len(gen),
                                  participate=[gen_id in ("B1-G", "B1-G2") for gen_id in gen.index])
            return net
        try:
            olf, res = self._olf_and_ls(net_, ["B1-G", "B1-G2"])
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        self._check_shared_on_the_slack_bus(olf, res)

    def test_issue_336(self):
        """Issue #336: on pypowsybl's four-substation network with LINE_S3S4 open, the units
        sharing the slack in the main synchronous component (GH1, GH2, GH3) all sit on its slack
        bus. NROuterDist_* failed (FAIL_RESIDUE) where OpenLoadFlow and NR_* converge."""
        def net_():
            import pypowsybl.network as pn_
            net = pn_.create_four_substations_node_breaker_network()
            net.disconnect("LINE_S3S4")
            return net
        try:
            olf, res = self._olf_and_ls(net_, ["GH1", "GH2", "GH3"])
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        self._check_shared_on_the_slack_bus(olf, res)

    def test_changed_target_shared_as_a_loaded_one(self):
        """A unit's target changed on the grid (change_p_gen, what the grid2op backend does every
        step) is shared like the same target loaded from the network: the unit, flagged "can
        participate in the slack" for the loop, does not become a slack unit of the Newton."""
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
        grid = self._grid(gen_slack_id="B1-G")
        grid.change_algorithm(OUTER)
        gen_id = [gen.name for gen in grid.get_generators()].index("B2-G")
        new_p = grid.get_gen_target_p()[gen_id] + 5.
        grid.change_p_gen(gen_id, new_p)
        V = _solve(grid)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_outer_loop_stats().status, OuterLoopStatus.STABLE)

        net = self._net()
        net.update_generators(id="B2-G", target_p=new_p)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            ref = init_from_pypowsybl(net, olf_rules=True, gen_slack_id="B1-G")
        ref.change_algorithm(OUTER)
        V_ref = _solve(ref)
        self.assertGreater(V_ref.shape[0], 0)
        self.assertLess(np.abs(V - V_ref).max(), 1e-8)
        self.assertLess(np.abs(np.asarray(grid.get_gen_res()[0]) - np.asarray(ref.get_gen_res()[0])).max(), 1e-6)
        # every solve after a move iterates: the units the loop moved are not slack buses
        self.assertNotIn(0, grid.get_algo().get_outer_loop_stats().nr_iterations[1:])

    def test_target_q_follows_the_moved_p(self):
        # a unit that does not regulate asks more than it can absorb: OpenLoadFlow clamps its
        # target Q into its limits at its CURRENT target P (forceTargetQInReactiveLimits),
        # which the slack moves
        import pypowsybl.loadflow as lf
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl, OlfLoadingParameters
        from _olf_reference import reference_parameters

        def net_():
            net = self._net()
            net.update_generators(id="B3-G", voltage_regulator_on=False, target_q=-80.)
            net.create_curve_reactive_limits(id=["B3-G", "B3-G"], p=[0., 300.], min_q=[-10., -70.],
                                             max_q=[40., 40.])
            net.update_loads(id="B3-L", p0=net.get_loads().loc["B3-L", "p0"] + 150.)
            return net

        net = net_()
        params = reference_parameters(
            provider={"slackBusSelectionMode": "NAME", "slackBusesIds": net.get_generators().loc["B1-G", "bus_id"],
                      "outerLoopNames": "DistributedSlack", "newtonRaphsonConvEpsPerEq": "1e-10",
                      "slackBusPMaxMismatch": "1e-4"},
            distributed_slack=True, use_reactive_limits=True, read_slack_bus=False,
            balance_type=lf.BalanceType.PROPORTIONAL_TO_GENERATION_P_MAX)
        self.assertEqual(lf.run_ac(net, params)[0].status.name, "CONVERGED")
        olf = net.get_generators().loc["B3-G"]

        vm_olf = (net.get_buses()["v_mag"] / net.get_voltage_levels()["nominal_v"].reindex(
            net.get_buses()["voltage_level_id"]).to_numpy()).to_numpy()
        # the Newton sharing the slack itself (DIST) differs from OpenLoadFlow by at most the
        # residue OpenLoadFlow leaves on the slack bus (1e-4 MW here)
        for algo in (OUTER, DIST):
            with self.subTest(algo=algo):
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore")
                    grid = init_from_pypowsybl(net_(), gen_slack_id="B1-G", sort_index=False, buses_for_sub=False,
                                               olf_rules=OlfLoadingParameters(reactive_limits=True),
                                               olf_parameters=params)
                self.assertEqual([l.name() for l in grid.get_outer_loops()], ["DistributedSlack"])
                self.assertEqual(grid.get_outer_loops()[0].slack_bus_p_max_mismatch_mw, 1e-4)
                grid.change_algorithm(algo)
                V = grid.ac_pf(np.full(grid.total_bus(), 1.0 + 0j), 30, 1e-10)
                self.assertGreater(V.shape[0], 0)
                gen = {g.name: g for g in grid.get_generators()}["B3-G"]
                self.assertAlmostEqual(gen.res_p_mw, -olf["p"], places=3)
                self.assertAlmostEqual(gen.res_q_mvar, -olf["q"], places=3)
                # at its min Q at the new P, not the initial one
                self.assertAlmostEqual(gen.res_q_mvar, grid.gen_limits_at(gen.id, gen.res_p_mw)[0], places=6)
                self.assertNotAlmostEqual(gen.res_q_mvar, gen.target_q_mvar, places=1)
                self.assertLess(np.abs(np.abs(V) - vm_olf).max(), 1e-6)

    def test_detection(self):
        from lightsim2grid.lightsim2grid_cpp import LimitViolationType
        grid = self._grid(gen_slack_id="B1-G")
        grid.change_algorithm(SING)
        self.assertGreater(_solve(grid).shape[0], 0)
        found = [v for v in grid.get_physical_violations()
                 if v.violation_type == LimitViolationType.SLACK_MISMATCH]
        self.assertEqual(len(found), 1)
        slack_gen = grid.get_generators()[0]
        self.assertAlmostEqual(found[0].value, slack_gen.res_p_mw - slack_gen.target_p_mw, places=6)
        # no unit flagged to share it: reported with OpenLoadFlow's loops (distributedSlack on,
        # its loop runs whatever the participants, #269)...
        grid.set_gen_can_participate_slack([False] * len(list(grid.get_generators())),
                                           np.zeros(len(list(grid.get_generators()))))
        grid.set_storage_can_participate_slack([], np.zeros(0))
        self.assertTrue(next(loop for loop in grid.get_outer_loops()
                             if loop.name() == "DistributedSlack").run_without_participant)
        self.assertGreater(_solve(grid).shape[0], 0)
        self.assertEqual(len([v for v in grid.get_physical_violations()
                              if v.violation_type == LimitViolationType.SLACK_MISMATCH]), 1)
        # ... but a single slack set up on purpose (the loop's default) is not
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack())
        self.assertFalse([v for v in grid.get_physical_violations()
                          if v.violation_type == LimitViolationType.SLACK_MISMATCH])

    def test_detection_slack_unit_alone_past_its_limit(self):
        """The slack unit, the only one left to share the slack, absorbs enough to leave its
        active range: sharing the mismatch on itself would change nothing, so it is no
        SLACK_MISMATCH -- the unit past its limit is a LOW_P of its own. Unless the loop runs
        without a participant, as OpenLoadFlow's (#269): the whole mismatch is then reported."""
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
        from lightsim2grid.lightsim2grid_cpp import LimitViolationType, ViolationElementType
        net = self._net()
        target_p = net.get_generators().loc["B1-G", "target_p"]
        # the slack absorbs more than 10 MW less than its target here
        net.update_generators(id=["B1-G"], min_p=[target_p - 10.])
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, olf_rules=True, gen_slack_id="B1-G")
        grid.change_algorithm(SING)
        nb_gen = len(list(grid.get_generators()))
        # B1-G alone can join: the loader writes can_join_slack, so the other units leave the
        # slack here and B1-G is kept in it explicitly
        grid.set_gen_can_participate_slack([gen_id == 0 for gen_id in range(nb_gen)], np.ones(nb_gen))
        grid.set_storage_can_participate_slack([], np.zeros(0))
        self.assertGreater(_solve(grid).shape[0], 0)
        self.assertEqual(len([v for v in grid.get_physical_violations()
                              if v.violation_type == LimitViolationType.SLACK_MISMATCH]), 1)
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack())
        violations = grid.get_physical_violations()
        self.assertFalse([v for v in violations if v.violation_type == LimitViolationType.SLACK_MISMATCH])
        low_p = [v for v in violations if v.violation_type == LimitViolationType.LOW_P]
        self.assertEqual(len(low_p), 1)
        self.assertEqual(low_p[0].element_type, ViolationElementType.GENERATOR)
        self.assertEqual(low_p[0].element_id, 0)
        self.assertLess(low_p[0].value, target_p - 10.)


class TestDistributedSlackInNewton(unittest.TestCase):
    """NROuterDist_*: the Newton shares the slack on the units flagged "can participate", the
    DistributedSlack loop only caps the units that sharing pushes past a limit."""

    _net = staticmethod(TestDistributedSlack._net)
    _grid = TestDistributedSlack._grid

    def test_same_as_the_newton_distributed_slack(self):
        from lightsim2grid.algorithm import DistributedSlack
        gen_ids = list(self._net().get_generators().index)
        ref = self._grid(gen_slack_id={gen_id: 1. for gen_id in gen_ids})
        ref.change_algorithm(SING.replace("NRSing", "NR"))
        V_ref = _solve(ref)
        grid = self._grid(gen_slack_id="B1-G")
        grid.change_algorithm(DIST)
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack())
        V = _solve(grid)
        self.assertEqual(V.shape, V_ref.shape)
        stats = grid.get_algo().get_outer_loop_stats()
        self.assertEqual(stats.status, OuterLoopStatus.STABLE)
        # no unit at a limit: the first solve is the answer
        self.assertEqual(stats.nb_outer_iterations, 0)
        self.assertEqual(grid.get_algo().get_linear_solver_stats().nb_analyze, 1)
        self.assertLess(np.abs(V - V_ref).max(), 1e-9)
        p = np.array([gen.res_p_mw for gen in grid.get_generators()])
        p_ref = np.array([gen.res_p_mw for gen in ref.get_generators()])
        self.assertLess(np.abs(p - p_ref).max(), 1e-6)

    def test_capped_as_olf_caps_it(self):
        """the units give up the surplus; one of them would go below its min_p: OpenLoadFlow's
        DistributedSlack stops it there and shares the rest on the others"""
        import pypowsybl.loadflow as lf
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
        from _olf_reference import reference_parameters

        def net_():
            net = self._net()
            net.update_generators(id="B3-G", min_p=8.)
            return net

        net = net_()
        params = reference_parameters(
            provider={"slackBusSelectionMode": "NAME", "slackBusesIds": net.get_generators().loc["B1-G", "bus_id"],
                      "outerLoopNames": "DistributedSlack", "newtonRaphsonConvEpsPerEq": "1e-10",
                      "slackBusPMaxMismatch": "1e-4"},
            distributed_slack=True, use_reactive_limits=False, read_slack_bus=False,
            balance_type=lf.BalanceType.PROPORTIONAL_TO_GENERATION_P_MAX)
        self.assertEqual(lf.run_ac(net, params)[0].status.name, "CONVERGED")
        olf = net.get_generators()
        self.assertAlmostEqual(-olf.loc["B3-G", "p"], 8., places=3)
        vm_olf = (net.get_buses()["v_mag"] / net.get_voltage_levels()["nominal_v"].reindex(
            net.get_buses()["voltage_level_id"]).to_numpy()).to_numpy()

        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net_(), gen_slack_id="B1-G", sort_index=False, buses_for_sub=False,
                                       olf_rules=True, olf_parameters=params)
        self.assertEqual([l.name() for l in grid.get_outer_loops()], ["DistributedSlack"])
        grid.change_algorithm(DIST)
        V = grid.ac_pf(np.full(grid.total_bus(), 1.0 + 0j), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        stats = grid.get_algo().get_outer_loop_stats()
        self.assertEqual(stats.status, OuterLoopStatus.STABLE)
        self.assertGreater(stats.nb_outer_iterations, 0)
        self.assertEqual(grid.get_algo().get_linear_solver_stats().nb_analyze, 1)
        p = {g.name: g.res_p_mw for g in grid.get_generators()}
        self.assertAlmostEqual(p["B3-G"], 8., places=6)
        for gen_id in olf.index:
            self.assertAlmostEqual(p[gen_id], -olf.loc[gen_id, "p"], places=3)
        self.assertLess(np.abs(np.abs(V) - vm_olf).max(), 1e-6)


class TestHvdcAcEmulationLimits(unittest.TestCase):
    """OpenLoadFlow's AcHvdcAcEmulationLimits loop, from python: an angle-droop hvdc line on
    case14 whose linear flow (from bus 3 to bus 9) is above what its converters transmit."""

    LF = 0.011

    def _model(self, **kwargs):
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from _aux_make_hvdc import make_case14_hvdc
        params = dict(loss_factor1=self.LF, loss_factor2=self.LF, droop_enabled=True, p0=10.,
                      droop_mw_per_deg=5., pmax12=15., pmax21=300.)
        params.update(kwargs)
        _, model = make_case14_hvdc(3, 9, **params)
        return model

    def _outer(self, **kwargs):
        from lightsim2grid.algorithm import HvdcAcEmulationLimits
        model = self._model(**kwargs)
        model.change_algorithm(OUTER)
        model.clear_outer_loops()
        model.add_outer_loop(HvdcAcEmulationLimits())
        return model

    def test_saturates_the_line(self):
        from _aux_make_hvdc import recv_mw
        model = self._outer()
        V = _solve(model)
        self.assertGreater(V.shape[0], 0)
        stats = model.get_algo().get_outer_loop_stats()
        self.assertEqual(stats.status, OuterLoopStatus.STABLE)
        self.assertEqual(stats.loop_iterations, [("AcHvdcAcEmulationLimits", 1)])
        self.assertEqual(model.get_algo().get_linear_solver_stats().nb_analyze, 1)
        line = model.get_dclines()[0]
        self.assertAlmostEqual(line.res_p1_mw, -15., places=8)
        self.assertAlmostEqual(line.res_p2_mw, recv_mw(15., self.LF, self.LF), places=8)
        # the regime is the algorithm's: the line's own is untouched
        self.assertEqual(model.get_status_droop_hvdc(0), 0)

        # the same as a single-slack Newton with the line saturated by hand
        ref = self._model()
        ref.change_algorithm(SING)
        ref.set_status_droop_hvdc(0, 1)
        V_ref = _solve(ref)
        self.assertLess(np.abs(V - V_ref).max(), 1e-8)

    def test_saturates_in_the_reverse_direction(self):
        model = self._outer(p0=-60., pmax12=300., pmax21=20.)
        self.assertGreater(_solve(model).shape[0], 0)
        self.assertEqual(model.get_algo().get_outer_loop_stats().status, OuterLoopStatus.STABLE)
        self.assertAlmostEqual(model.get_dclines()[0].res_p2_mw, -20., places=8)

    def test_inside_its_limits(self):
        model = self._outer(pmax12=300.)
        V = _solve(model)
        stats = model.get_algo().get_outer_loop_stats()
        self.assertEqual(stats.nb_outer_iterations, 0)
        ref = self._model(pmax12=300.)
        ref.change_algorithm(SING)
        self.assertTrue(np.array_equal(V, _solve(ref)))

    def test_not_needed_without_ac_emulation(self):
        model = self._outer(droop_enabled=False)
        self.assertGreater(_solve(model).shape[0], 0)
        self.assertEqual(model.get_algo().get_outer_loop_stats().loop_iterations, [])

    def test_detection(self):
        from lightsim2grid.lightsim2grid_cpp import LimitViolationType
        model = self._model()
        model.change_algorithm(SING)
        self.assertGreater(_solve(model).shape[0], 0)
        found = [v for v in model.get_physical_violations()
                 if v.violation_type == LimitViolationType.HIGH_P]
        self.assertEqual(len(found), 1)
        self.assertGreater(found[0].value, 15.)


class TestVoltageMonitoring(unittest.TestCase):
    """OpenLoadFlow's VoltageMonitoring loop, from python, against OpenLoadFlow itself: a
    standby SVC on load bus 9 of pypowsybl's IEEE 14-bus grid."""

    def _net(self, low_pu, high_pu, b0=0.):
        try:
            import pypowsybl as pp
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        net = pp.network.create_ieee14()
        vn = float(net.get_voltage_levels().loc["VL9", "nominal_v"])
        net.create_static_var_compensators(id="SVC9", voltage_level_id="VL9", bus_id="B9",
                                           connectable_bus_id="B9", b_min=-0.5, b_max=0.5,
                                           regulation_mode="VOLTAGE", target_v=vn, target_q=0.,
                                           regulating=True)
        net.create_extensions("standbyAutomaton", id="SVC9", b0=b0, standby=True,
                              low_voltage_threshold=low_pu * vn, high_voltage_threshold=high_pu * vn,
                              low_voltage_setpoint=0.98 * vn, high_voltage_setpoint=1.02 * vn)
        return net

    @staticmethod
    def _params(net):
        from _olf_reference import reference_parameters
        return reference_parameters(
            provider={"slackBusSelectionMode": "NAME",
                      "slackBusesIds": net.get_generators().loc["B1-G", "bus_id"],
                      "outerLoopNames": "VoltageMonitoring", "svcVoltageMonitoring": "true",
                      "newtonRaphsonConvEpsPerEq": "1e-12", "maxNewtonRaphsonIterations": "50"},
            distributed_slack=False, use_reactive_limits=False, read_slack_bus=False)

    @staticmethod
    def _olf(net):
        import pypowsybl.loadflow as lf
        from lightsim2grid.network.from_pypowsybl._olf_compare import iidm_bus_voltages
        res = lf.run_ac(net, TestVoltageMonitoring._params(net))[0]
        return res, iidm_bus_voltages(net)["vm_pu"], net.get_static_var_compensators().loc["SVC9", "q"]

    def _ls(self, net):
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl, OlfLoadingParameters
        from lightsim2grid.network.from_pypowsybl._olf_compare import lightsim_bus_to_iidm
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, gen_slack_id="B1-G", sort_index=False, buses_for_sub=False,
                                       olf_rules=OlfLoadingParameters(reactive_limits=False),
                                       olf_parameters=self._params(net))
        self.assertEqual([l.name() for l in grid.get_outer_loops()], ["VoltageMonitoring"])
        grid.change_algorithm(OUTER)
        V = grid.ac_pf(np.full(grid.total_bus(), 1.0 + 0j), 30, 1e-12)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_linear_solver_stats().nb_analyze, 1)
        to_iidm = lightsim_bus_to_iidm(grid, net)
        vm = {to_iidm[i]: abs(V[i]) for i in range(V.shape[0]) if i in to_iidm}
        svc = next(svc for svc in grid.get_svcs() if svc.name == "SVC9")
        return grid, vm, svc

    def _same_as_olf(self, low_pu, high_pu, b0=0.):
        net = self._net(low_pu, high_pu, b0)
        grid, vm, svc = self._ls(net)
        res, olf_vm, olf_q = self._olf(self._net(low_pu, high_pu, b0))
        self.assertEqual(res.status.name, "CONVERGED")
        self.assertLess(max(abs(vm[b] - olf_vm[b]) for b in vm if b in olf_vm.index), 1e-9)
        # OpenLoadFlow reports the SVC's Q, b0 included, in the load convention
        self.assertAlmostEqual(svc.res_q_mvar, -olf_q, places=5)
        return grid, vm, svc

    def test_switched_on_above_the_high_threshold(self):
        grid, vm, svc = self._same_as_olf(0.90, 1.00)
        self.assertAlmostEqual(vm["VL9_0"], 1.02, places=9)
        stats = grid.get_algo().get_outer_loop_stats()
        self.assertEqual(stats.loop_iterations, [("VoltageMonitoring", 1)])
        # the SVC itself is untouched
        self.assertEqual(svc.regulation_mode, 0)
        self.assertTrue(svc.standby)

    def test_switched_on_below_the_low_threshold(self):
        _, vm, _ = self._same_as_olf(1.10, 1.20)
        self.assertAlmostEqual(vm["VL9_0"], 0.98, places=9)

    def test_idle_inside_the_thresholds(self):
        grid, _, svc = self._same_as_olf(0.90, 1.20)
        self.assertEqual(grid.get_algo().get_outer_loop_stats().nb_outer_iterations, 0)
        self.assertAlmostEqual(svc.res_q_mvar, 0., places=9)

    def test_b0(self):
        # a fixed susceptance carried by the SVC, idle and switched on
        _, _, svc = self._same_as_olf(0.90, 1.20, b0=0.05)
        self.assertGreater(svc.b0_pu, 0.)
        self.assertGreater(svc.res_q_mvar, 0.)
        self._same_as_olf(0.90, 1.00, b0=0.05)

    def test_in_the_default_list(self):
        grid, _, _ = self._ls(self._net(0.90, 1.20))
        grid.reset_outer_loops()
        self.assertEqual([loop.name() for loop in grid.get_outer_loops()],
                         ["DistributedSlack", "AcHvdcAcEmulationLimits", "VoltageMonitoring", "ReactiveLimits"])


class TestReactiveLimits(unittest.TestCase):
    """OpenLoadFlow's ReactiveLimits loop, from python, against OpenLoadFlow itself on
    pypowsybl's IEEE 300-bus grid (every unit regulates its own bus)."""

    def _net(self):
        try:
            import pypowsybl as pp
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        return pp.network.create_ieee300()

    def test_same_as_olf(self):
        import pypowsybl.loadflow as lf
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl, OlfLoadingParameters
        from lightsim2grid.network.from_pypowsybl._olf_compare import iidm_bus_voltages
        from lightsim2grid.network.from_pypowsybl._aux_add_slack import _default_distributed_slack
        net = self._net()
        gen = net.get_generators()
        # the unit the comparison harness (utils/olf_outer_compare.py) takes as the slack
        slack_gen = next(iter(_default_distributed_slack(net, gen)))
        from _olf_reference import reference_parameters
        params = reference_parameters(
            provider={"slackBusSelectionMode": "NAME", "slackBusesIds": gen.loc[slack_gen, "bus_id"],
                      "outerLoopNames": "ReactiveLimits",
                      "newtonRaphsonConvEpsPerEq": "1e-9", "maxNewtonRaphsonIterations": "50"},
            distributed_slack=False, use_reactive_limits=True, read_slack_bus=False)
        res = lf.run_ac(net, params)[0]
        self.assertEqual(res.status.name, "CONVERGED")
        olf_vm = iidm_bus_voltages(net)["vm_pu"]
        olf_q = net.get_generators()["q"]

        net = self._net()
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, gen_slack_id=slack_gen, sort_index=False, buses_for_sub=False,
                                       keep_half_open_lines=True, fuse_zero_impedance_branches=True,
                                       olf_rules=OlfLoadingParameters(reactive_limits=True), olf_parameters=params)
        self.assertEqual([l.name() for l in grid.get_outer_loops()], ["ReactiveLimits"])
        # OpenLoadFlow's maxReactivePowerMismatch: its newtonRaphsonConvEpsPerEq
        self.assertEqual(grid.get_outer_loops()[0].max_reactive_power_mismatch, 1e-9)
        grid.change_algorithm(OUTER)
        # OpenLoadFlow's DC_VALUES start: the angles of a DC load flow, 1 pu
        flat = np.full(grid.total_bus(), 1.0 + 0j)
        V0 = np.exp(1j * np.angle(grid.dc_pf(flat, 30, 1e-12)))
        V = grid.ac_pf(V0, 30, 1e-9)
        self.assertGreater(V.shape[0], 0)
        stats = grid.get_algo().get_outer_loop_stats()
        self.assertGreater(stats.nb_outer_iterations, 0)
        self.assertEqual(grid.get_algo().get_linear_solver_stats().nb_analyze, 1)
        # through the result view: a bus merged by fuse_zero_impedance_branches reads the
        # voltage of the bus it was merged into
        from lightsim2grid.network.from_pypowsybl import LightsimResultNetwork
        ls_bus = LightsimResultNetwork(grid, net).get_buses()
        nominal = net.get_voltage_levels()["nominal_v"]
        ls_vm = (ls_bus["v_mag"] / ls_bus["voltage_level_id"].map(nominal)).dropna()
        common = ls_vm.index.intersection(olf_vm.index)
        self.assertGreater(len(common), 290)
        self.assertLess((ls_vm[common] - olf_vm[common]).abs().max(), 1e-8)
        # the units frozen at a limit publish it
        compared = 0
        for g in grid.get_generators():
            if g.name in olf_q.index and g.connected and np.isfinite(olf_q[g.name]):
                self.assertAlmostEqual(g.res_q_mvar, -olf_q[g.name], places=4)
                compared += 1
        self.assertGreater(compared, 50)

    def test_resumed_solve_from_its_own_solution(self):
        # issue #258: with resume_outer_state, solving again from the voltages the previous
        # solve returned, nothing changed, takes no Newton iteration. The buses frozen at a
        # limit start from their solved magnitude, not from the set-point the grid seeds them at
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl, OlfLoadingParameters
        net = self._net()
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, sort_index=False, buses_for_sub=False,
                                       olf_rules=OlfLoadingParameters(reactive_limits=True))
        grid.change_algorithm(OUTER)
        grid.clear_outer_loops()
        grid.add_outer_loop(ReactiveLimits())
        grid.set_resume_outer_state(True)
        tol = 1e-8
        V = grid.ac_pf(np.full(grid.total_bus(), 1.0 + 0j), 30, tol)
        self.assertGreater(V.shape[0], 0)
        # some buses end frozen, which is what the re-solve has to resume
        self.assertGreater(grid.get_algo().get_outer_loop_stats().nb_outer_iterations, 0)
        for _ in range(2):
            V2 = grid.ac_pf(V, 30, tol)
            self.assertGreater(V2.shape[0], 0)
            stats = grid.get_algo().get_outer_loop_stats()
            self.assertEqual(stats.nb_outer_iterations, 0)
            self.assertEqual(list(stats.nr_iterations), [0])
            self.assertLess(np.abs(V2 - V).max(), 1e-12)
            V = V2

    def test_detection_is_olf_first_round(self):
        # a plain solve reports exactly the buses OpenLoadFlow switches PV -> PQ first
        import re
        import pypowsybl.loadflow as lf
        import pypowsybl.report as rp
        from lightsim2grid.lightsim2grid_cpp import LimitViolationType
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl, OlfLoadingParameters
        from lightsim2grid.network.from_pypowsybl._aux_add_slack import _default_distributed_slack
        from lightsim2grid.network.from_pypowsybl._olf_compare import lightsim_bus_to_iidm
        from _olf_reference import reference_parameters
        net = self._net()
        slack_gen = next(iter(_default_distributed_slack(net, net.get_generators())))
        params = reference_parameters(
            provider={"slackBusSelectionMode": "NAME", "slackBusesIds": net.get_generators().loc[slack_gen, "bus_id"],
                      "outerLoopNames": "ReactiveLimits", "newtonRaphsonConvEpsPerEq": "1e-9"},
            distributed_slack=False, use_reactive_limits=True, read_slack_bus=False)
        report = rp.ReportNode()
        lf.run_ac(net, params, report_node=report)
        first = re.split(r"\n\s*\+ (?=\d+ buses switched PV -> PQ)", str(report))
        self.assertGreater(len(first), 1)
        olf = set(re.findall(r"Switch bus '([^']+)' PV -> PQ", first[1]))

        net = self._net()
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, gen_slack_id=slack_gen, sort_index=False, buses_for_sub=False,
                                       keep_half_open_lines=True, fuse_zero_impedance_branches=True,
                                       olf_rules=OlfLoadingParameters(reactive_limits=True), olf_parameters=params)
        grid.change_algorithm(SING)
        flat = np.full(grid.total_bus(), 1.0 + 0j)
        V0 = np.exp(1j * np.angle(grid.dc_pf(flat, 30, 1e-12)))
        self.assertGreater(grid.ac_pf(V0, 30, 1e-9).shape[0], 0)
        to_iidm = lightsim_bus_to_iidm(grid, net)
        # OpenLoadFlow's maxReactivePowerMismatch (1e-9 pu of 100 MVA)
        ours = {to_iidm[v.element_id] for v in grid.get_physical_violations(True, 1e-7, 0.)
                if v.violation_type in (LimitViolationType.LOW_Q, LimitViolationType.HIGH_Q)}
        self.assertGreater(len(olf), 0)
        self.assertEqual(ours, olf)

    def test_curve_limits(self):
        # a generator's limits read on its capability curve, as OpenLoadFlow reads them
        grid = _grid(SING)
        grid.set_gen_capability_curves(np.array([0, 0, 0], dtype=np.int32), np.array([0., 50., 100.]),
                                       np.array([-10., -20., -10.]), np.array([10., 30., 10.]))
        self.assertEqual(grid.gen_limits_at(0, 25.), (-15., 20.))     # interpolated
        self.assertEqual(grid.gen_limits_at(0, 120.), (-6., 2.))      # extrapolated
        self.assertEqual(grid.gen_limits_at(0, 150.), (-5., -5.))     # crossed: their mean
        self.assertEqual(grid.gen_limits_at(1, 25.), (None, None))    # no curve
        self.assertEqual(grid.copy().gen_limits_at(0, 25.), (-15., 20.))

    def test_parameters(self):
        from lightsim2grid.algorithm import ReactiveLimits
        loop = ReactiveLimits(max_pq_pv_switch=5, max_reactive_power_mismatch=1e-6, mismatch_base_mva=10.,
                              realistic_voltage_margin=1.05, robust_restart_vm_pu=0.95)
        self.assertEqual(loop.max_pq_pv_switch, 5)
        self.assertAlmostEqual(loop.max_reactive_power_mismatch, 1e-6)
        self.assertEqual(loop.mismatch_base_mva, 10.)
        self.assertEqual(loop.realistic_voltage_margin, 1.05)
        self.assertEqual(loop.robust_restart_vm_pu, 0.95)
        # set at construction only
        with self.assertRaises(AttributeError):
            loop.max_pq_pv_switch = 2
        with self.assertRaises(RuntimeError):
            ReactiveLimits(max_pq_pv_switch=-1)
        with self.assertRaises(RuntimeError):
            ReactiveLimits(mismatch_base_mva=0.)


class TestReactiveDispatch(unittest.TestCase):
    """LSGrid.set_reactive_dispatch_olf: the reactive power of a bus held by several units is
    split between them as OpenLoadFlow does, against OpenLoadFlow itself (no outer loop)."""

    def _net(self):
        try:
            import pypowsybl as pp
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        net = pp.network.create_ieee14()
        gen = net.get_generators()
        bus = net.get_bus_breaker_view_buses().query("voltage_level_id == 'VL2'").index[0]
        # a high set-point: the bus needs a lot of reactive power
        target_v = 1.06 * net.get_voltage_levels().loc["VL2", "nominal_v"]
        net.update_generators(id="B2-G", target_v=target_v)
        # three units on bus 2, one with a narrow range it has to stop at
        for gen_id in ("B2-G2", "B2-G3"):
            net.create_generators(id=gen_id, voltage_level_id="VL2", bus_id=bus, target_p=10., min_p=0.,
                                  max_p=100., target_v=target_v, voltage_regulator_on=True)
        # the narrow unit's range is lopsided: its share of the bus exceeds what it can produce
        net.create_minmax_reactive_limits(id=["B2-G", "B2-G2", "B2-G3"], min_q=[-40., -10., -30.],
                                          max_q=[50., 2., 60.])
        return net

    def test_same_split_as_olf(self):
        import pypowsybl.loadflow as lf
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl, OlfLoadingParameters
        net = self._net()
        from _olf_reference import reference_parameters
        params = reference_parameters(
            provider={"slackBusSelectionMode": "NAME", "slackBusesIds": net.get_generators().loc["B1-G", "bus_id"],
                      "outerLoopNames": "", "newtonRaphsonConvEpsPerEq": "1e-10"},
            distributed_slack=False, use_reactive_limits=True, read_slack_bus=False)
        res = lf.run_ac(net, params)[0]
        self.assertEqual(res.status.name, "CONVERGED")
        olf_q = net.get_generators()["q"]

        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(self._net(), gen_slack_id="B1-G", sort_index=False, buses_for_sub=False,
                                       olf_rules=OlfLoadingParameters(reactive_limits=True))
        self.assertTrue(grid.get_reactive_dispatch_olf())
        grid.change_algorithm(SING)
        self.assertGreater(grid.ac_pf(np.full(grid.total_bus(), 1.0 + 0j), 30, 1e-10).shape[0], 0)
        ls_q = {g.name: g.res_q_mvar for g in grid.get_generators()}
        for gen_id in ("B2-G", "B2-G2", "B2-G3"):
            self.assertAlmostEqual(ls_q[gen_id], -olf_q[gen_id], places=5)
        # the narrow unit stopped at its limit
        self.assertAlmostEqual(abs(ls_q["B2-G2"]), 2., places=6)

        # off: the former split, by reactive range at the target P, no limit
        grid.set_reactive_dispatch_olf(False)
        self.assertGreater(grid.ac_pf(np.full(grid.total_bus(), 1.0 + 0j), 30, 1e-10).shape[0], 0)
        self.assertGreater(abs({g.name: g.res_q_mvar for g in grid.get_generators()}["B2-G2"]), 2.)


if __name__ == "__main__":
    unittest.main()
