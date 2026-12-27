# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Where a solve left each element an outer loop can act on, besides its p, q and v: the
``res_voltage_control_status``, ``res_slack_status``, ``res_standby_status``,
``res_min_q_mvar`` / ``res_max_q_mvar`` and ``res_status_droop`` result fields (see
``docs/dev_notes/outer_loop_result_status.md``).

Most tests cover what the solve itself says: what each algorithm family held and shared. The
``TestOuterLoopEndState`` ones cover what the ``NROuter_*`` loops leave on top of it (their end
state, ``BaseAlgo::get_outer_end_state``).
"""

import sys
import os
import unittest
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from lightsim2grid.network import LSGrid  # noqa: E402
from lightsim2grid.elements import VoltageControlStatus, SlackStatus, StandbyStatus, HvdcDroopStatus  # noqa: E402
from lightsim2grid.lightsim2grid_cpp import LimitViolationType  # noqa: E402
from lightsim2grid.tests._slack_helpers import join_slack_gen, join_slack_storage
from _regulated_element import gen_regulates_bus, init_svcs_regulating

try:
    import pandapower.networks as pn
    from lightsim2grid.network import init_from_pandapower
    PP_AVAILABLE = True
except ImportError:
    PP_AVAILABLE = False

REGULATING = int(VoltageControlStatus.REGULATING)
NOT_REGULATING = int(VoltageControlStatus.NOT_REGULATING)
AT_MIN_Q = int(VoltageControlStatus.AT_MIN_Q)
AT_MAX_Q = int(VoltageControlStatus.AT_MAX_Q)
SHARING = int(SlackStatus.SHARING)
NO_SHARE = int(SlackStatus.NO_SHARE)
AT_LOWER_BOUND = int(SlackStatus.AT_LOWER_BOUND)
AT_UPPER_BOUND = int(SlackStatus.AT_UPPER_BOUND)
OUTER = ("NROuter_SparseLU", "NROuterDist_SparseLU")
NO_DROOP = int(HvdcDroopStatus.NO_DROOP)

# the algorithms by how they share the slack. NROuterDist_* runs its outer loops around a
# distributed-slack Newton, which shares as NR_* does; on case14 no loop changes a thing (no
# unit at a reactive limit, none parked), so it reads the same. PR 338 review: it read NO_SHARE
# for every unit, OuterLoopAlgo not forwarding distributes_slack() to its Newton.
DISTRIBUTING = ("NR_SparseLU", "NR_KLU", "FDPF_XB_SparseLU", "FDPF_BX_SparseLU",
                "NROuterDist_SparseLU")
SINGLE_SLACK = ("NRSing_SparseLU", "NRSing_KLU", "GaussSeidel")

# SvcContainer.RegulationMode
OFF_MODE, VOLTAGE_MODE, REACTIVE_POWER_MODE = 0, 1, 2


def _case14():
    """case14, with generator 0 joining the external grid's generator (the last one) in the
    slack: two slack units on two buses, the other units regulating their own bus."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        grid = init_from_pandapower(pn.case14())
    join_slack_gen(grid, 0, 1.)
    return grid


def _ac(grid, algo="NR_SparseLU"):
    grid.change_algorithm(algo)
    V = grid.ac_pf(np.full(grid.total_bus(), 1.04 + 0j), 10000, 1e-8)
    assert V.shape[0] > 0, f"{algo} did not converge"
    return V


def _dc(grid):
    V = grid.dc_pf(np.full(grid.total_bus(), 1.0 + 0j), 10, 1e-8)
    assert V.shape[0] > 0, "the DC did not converge"
    return V


def _moved(grid):
    """which generators the solve moved off their target: the ones it shared the slack on"""
    p, _, _ = grid.get_gen_res()
    target = np.array([gen.target_p_mw for gen in grid.get_generators()])
    return np.abs(p - target) > 1e-6


@unittest.skipIf(not PP_AVAILABLE, "pandapower is not installed")
class TestBeforeAnySolve(unittest.TestCase):
    def test_nothing_regulates_nor_shares(self):
        grid = _case14()
        gens = grid.get_generators()
        np.testing.assert_array_equal(gens.get_res_voltage_control_status(), NOT_REGULATING)
        np.testing.assert_array_equal(gens.get_res_slack_status(), NO_SHARE)
        self.assertTrue(np.all(np.isnan(gens.get_res_min_q_mvar())))
        self.assertTrue(np.all(np.isnan(gens.get_res_max_q_mvar())))
        gen = gens[0]
        self.assertEqual(gen.res_voltage_control_status, VoltageControlStatus.NOT_REGULATING)
        self.assertEqual(gen.res_slack_status, SlackStatus.NO_SHARE)
        self.assertTrue(np.isnan(gen.res_min_q_mvar))

    def test_enum_values(self):
        # the integers the vectors hold, and what the Info fields compare with
        self.assertEqual([int(v) for v in (VoltageControlStatus.NOT_REGULATING, VoltageControlStatus.REGULATING,
                                           VoltageControlStatus.AT_MIN_Q, VoltageControlStatus.AT_MAX_Q,
                                           VoltageControlStatus.AT_TARGET_Q)], [0, 1, 2, 3, 4])
        self.assertEqual([int(v) for v in (SlackStatus.NO_SHARE, SlackStatus.SHARING,
                                           SlackStatus.AT_LOWER_BOUND, SlackStatus.AT_UPPER_BOUND)], [0, 1, 2, 3])
        self.assertEqual([int(v) for v in (StandbyStatus.NO_STANDBY, StandbyStatus.IDLE,
                                           StandbyStatus.ON_AT_LOW_SETPOINT,
                                           StandbyStatus.ON_AT_HIGH_SETPOINT)], [0, 1, 2, 3])


@unittest.skipIf(not PP_AVAILABLE, "pandapower is not installed")
class TestVoltageControlStatus(unittest.TestCase):
    def test_every_regulating_unit_holds_its_bus(self):
        for algo in DISTRIBUTING + SINGLE_SLACK:
            with self.subTest(algo=algo):
                grid = _case14()
                _ac(grid, algo)
                gens = grid.get_generators()
                np.testing.assert_array_equal(gens.get_res_voltage_control_status(), REGULATING)
                self.assertTrue(all(gen.res_voltage_control_status == VoltageControlStatus.REGULATING
                                    for gen in gens))

    def test_input_not_regulating(self):
        grid = _case14()
        grid.set_gen_voltage_regulator_on(1, False)
        _ac(grid)
        status = grid.get_generators().get_res_voltage_control_status()
        self.assertEqual(status[1], NOT_REGULATING)
        self.assertTrue(np.all(np.delete(status, 1) == REGULATING))

    def test_disconnected(self):
        grid = _case14()
        grid.deactivate_gen(2)
        _ac(grid)
        gen = grid.get_generators()[2]
        self.assertEqual(gen.res_voltage_control_status, VoltageControlStatus.NOT_REGULATING)
        self.assertEqual(gen.res_slack_status, SlackStatus.NO_SHARE)
        self.assertTrue(np.isnan(gen.res_min_q_mvar))
        self.assertTrue(np.isnan(gen.res_max_q_mvar))

    def test_remote_control_through_the_controller_list(self):
        # a generator regulating another bus is held by the Newton's voltage-control rows,
        # not by the pv path: its own bus is PQ, its status is read off the controller list
        grid = _case14()
        gen_bus = grid.get_generators()[1].bus_id
        remote = 3 if gen_bus != 3 else 4
        gen_regulates_bus(grid, 1, remote)
        _ac(grid)
        self.assertEqual(grid.get_generators()[1].res_voltage_control_status, VoltageControlStatus.REGULATING)

    def test_dc_holds_no_voltage(self):
        grid = _case14()
        _dc(grid)
        np.testing.assert_array_equal(grid.get_generators().get_res_voltage_control_status(), NOT_REGULATING)

    def test_dc_after_ac_clears_it(self):
        grid = _case14()
        _ac(grid)
        _dc(grid)
        gens = grid.get_generators()
        np.testing.assert_array_equal(gens.get_res_voltage_control_status(), NOT_REGULATING)
        self.assertTrue(np.all(np.isnan(gens.get_res_min_q_mvar())))

    def test_frozen_unit_reads_its_limit(self):
        # ReactiveLimits freezes generator 0 at its upper limit, switching its bus to PQ inside
        # the algorithm, out of sight of the pv list compute_results reads: the loop's end state
        # says so. Before it did (part A of docs/dev_notes/outer_loop_result_status.md), the unit
        # read REGULATING although its bus is off its target.
        net = pn.case14()
        net.gen.loc[0, ["min_q_mvar", "max_q_mvar"]] = [-1., 1.]  # pandapower gen 0 -> generator 0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            grid = init_from_pandapower(net)
        for algo in OUTER:
            with self.subTest(algo=algo):
                V = _ac(grid, algo)
                gen = grid.get_generators()[0]
                self.assertAlmostEqual(gen.res_q_mvar, gen.max_q_mvar, places=6)
                self.assertGreater(abs(abs(V[gen.bus_id]) - gen.target_vm_pu), 1e-3)
                self.assertEqual(gen.res_voltage_control_status, VoltageControlStatus.AT_MAX_Q)
                # the others still hold their bus
                status = grid.get_generators().get_res_voltage_control_status()
                self.assertTrue(np.all(np.delete(status, 0) == REGULATING))


@unittest.skipIf(not PP_AVAILABLE, "pandapower is not installed")
class TestSlackStatus(unittest.TestCase):
    def test_sharing_is_what_moved_the_units(self):
        # the solve shares the imbalance on the units it reads SHARING, and on no other: by
        # weight on both slack units (NR, fast decoupled), or on the reference bus alone (NRSing,
        # Gauss-Seidel)
        for algo in DISTRIBUTING + SINGLE_SLACK:
            with self.subTest(algo=algo):
                grid = _case14()
                _ac(grid, algo)
                status = grid.get_generators().get_res_slack_status()
                np.testing.assert_array_equal(status == SHARING, _moved(grid))

    def test_per_family(self):
        # NRSing_* shares on the angle reference alone, the external grid's bus (generator 4)
        # (SLACK REFACTOR, step 2b)
        expected = {"NR_SparseLU": [0, 4], "NRSing_SparseLU": [4], "FDPF_XB_SparseLU": [0, 4],
                    "NROuterDist_SparseLU": [0, 4]}
        for algo, sharing in expected.items():
            with self.subTest(algo=algo):
                grid = _case14()
                _ac(grid, algo)
                status = grid.get_generators().get_res_slack_status()
                self.assertEqual(np.flatnonzero(status == SHARING).tolist(), sharing)
        # one slack unit only: the reference bus'
        grid = _case14()
        _ac(grid, "GaussSeidel")
        self.assertEqual(int(np.sum(grid.get_generators().get_res_slack_status() == SHARING)), 1)

    def test_dc_shares_by_weight(self):
        grid = _case14()
        _dc(grid)
        status = grid.get_generators().get_res_slack_status()
        self.assertEqual(np.flatnonzero(status == SHARING).tolist(), [0, 4])

    def test_single_slack_outer_loops_read_the_loop(self):
        # Around a single-slack Newton (NROuter_*) the Newton shares on the reference bus' unit
        # alone; the DistributedSlack loop moved generator 4 too, and its end state says so:
        # generators 0 and 4 SHARING, as around NROuterDist_* (see DISTRIBUTING). Part A of
        # docs/dev_notes/outer_loop_result_status.md read the reference bus' unit alone.
        grid = _case14()
        _ac(grid, "NROuter_SparseLU")
        self.assertEqual(np.flatnonzero(_moved(grid)).tolist(), [0, 4])
        status = grid.get_generators().get_res_slack_status()
        self.assertEqual(np.flatnonzero(status == SHARING).tolist(), [0, 4])

    def test_storage_unit(self):
        grid = _case14()
        grid.init_storages(np.array([10.]), np.array([0.]), np.array([9], dtype=np.int32))
        join_slack_storage(grid, 0, 0.5)
        _ac(grid)
        storage = grid.get_storages()[0]
        self.assertEqual(storage.res_slack_status, SlackStatus.SHARING)
        self.assertEqual(int(grid.get_storages().get_res_slack_status()[0]), SHARING)
        # it does not regulate (init_storages)
        self.assertEqual(storage.res_voltage_control_status, VoltageControlStatus.NOT_REGULATING)


@unittest.skipIf(not PP_AVAILABLE, "pandapower is not installed")
class TestStorageVoltageControl(unittest.TestCase):
    def test_regulating_storage(self):
        grid = _case14()
        grid.init_storages_full(np.array([12.]), np.array([0.]), [True], np.array([1.035]),
                                np.array([-50.]), np.array([50.]), np.array([9], dtype=np.int32))
        grid.tell_solver_need_reset()
        _ac(grid)
        storages = grid.get_storages()
        self.assertEqual(storages[0].res_voltage_control_status, VoltageControlStatus.REGULATING)
        self.assertEqual(storages[0].res_slack_status, SlackStatus.NO_SHARE)
        np.testing.assert_array_equal(storages.get_res_voltage_control_status(), [REGULATING])


@unittest.skipIf(not PP_AVAILABLE, "pandapower is not installed")
class TestReactiveLimits(unittest.TestCase):
    def test_fixed_limits(self):
        grid = _case14()
        _ac(grid)
        gens = grid.get_generators()
        np.testing.assert_array_equal(gens.get_res_min_q_mvar(), [gen.min_q_mvar for gen in gens])
        np.testing.assert_array_equal(gens.get_res_max_q_mvar(), [gen.max_q_mvar for gen in gens])

    def test_curve_without_a_moved_target(self):
        # no outer loop moved the target P: the limits are min_q / max_q, what the ReactiveLimits
        # loop reads for such a unit
        grid = _case14()
        grid.set_gen_capability_curves(np.array([0, 0], dtype=np.int32), np.array([0., 100.]),
                                       np.array([-10., -30.]), np.array([10., 30.]))
        _ac(grid)
        gen = grid.get_generators()[0]
        self.assertEqual(gen.res_min_q_mvar, gen.min_q_mvar)
        self.assertEqual(gen.res_max_q_mvar, gen.max_q_mvar)

    def test_curve_at_the_moved_target(self):
        # the DistributedSlack loop moves the target P of the slack units: the limits follow the
        # curve at the target it moved the unit to. Generator 0 is not on the reference bus (the
        # external grid's, generator 4's), so its res_p_mw is that target, without a share of a
        # bus residual on top.
        grid = _case14()
        grid.set_gen_capability_curves(np.array([0, 0], dtype=np.int32), np.array([0., 400.]),
                                       np.array([-10., -30.]), np.array([10., 30.]))
        _ac(grid, "NROuter_SparseLU")
        gen = grid.get_generators()[0]
        moved = gen.res_p_mw
        self.assertNotAlmostEqual(moved, gen.target_p_mw, places=3)
        self.assertAlmostEqual(gen.res_min_q_mvar, -10. - 20. * moved / 400., places=9)
        self.assertAlmostEqual(gen.res_max_q_mvar, 10. + 20. * moved / 400., places=9)


def _svc_feeder(svc_mode=VOLTAGE_MODE, b_min=-1., b_max=1.):
    """the 4-bus radial feeder 0-1-2-3 (80 MW / 60 MVAr load on bus 3), gen 0 the slack on bus 0,
    one SVC on bus 2 (as test_svc_standby)"""
    nb_bus = 4
    grid = LSGrid()
    grid.set_sn_mva(100.)
    grid.set_init_vm_pu(1.0)
    grid.init_bus(nb_bus, 1, np.full(nb_bus, 138.), 0, 0)
    grid.init_powerlines(np.full(3, 0.01), np.full(3, 0.1), np.zeros(3, dtype=complex),
                         np.array([0, 1, 2]), np.array([1, 2, 3]))
    grid.init_loads(np.array([80.]), np.array([60.]), np.array([3]))
    grid.init_generators_full(np.array([0.]), np.array([1.02]), np.array([0.]), [True],
                              np.array([-1e3]), np.array([1e3]), np.array([0]))
    join_slack_gen(grid, 0, 1.)
    init_svcs_regulating(grid, [svc_mode], np.array([1.0]), np.array([0.]), np.array([0.]),
                   np.array([b_min]), np.array([b_max]), np.array([2], dtype=np.int32),
                   np.array([2], dtype=np.int32))
    grid.tell_solver_need_reset()
    return grid


class TestSvc(unittest.TestCase):
    def test_voltage_mode_regulates(self):
        grid = _svc_feeder(VOLTAGE_MODE)
        V = _ac(grid)
        svc = grid.get_svcs()[0]
        self.assertEqual(svc.res_voltage_control_status, VoltageControlStatus.REGULATING)
        self.assertEqual(svc.res_standby_status, StandbyStatus.NO_STANDBY)
        # its range at its own bus' voltage
        v2_sn = abs(V[2]) ** 2 * 100.
        self.assertAlmostEqual(svc.res_min_q_mvar, -1. * v2_sn, places=9)
        self.assertAlmostEqual(svc.res_max_q_mvar, 1. * v2_sn, places=9)
        np.testing.assert_allclose(grid.get_svcs().get_res_min_q_mvar(), [-v2_sn])

    def test_reactive_mode_does_not(self):
        grid = _svc_feeder(REACTIVE_POWER_MODE)
        _ac(grid)
        svc = grid.get_svcs()[0]
        self.assertEqual(svc.res_voltage_control_status, VoltageControlStatus.NOT_REGULATING)
        self.assertTrue(np.isfinite(svc.res_min_q_mvar))

    def test_standby_idle(self):
        # without the VoltageMonitoring loop, an SVC in standby is never switched on
        grid = _svc_feeder(OFF_MODE)
        grid.set_svc_standby(np.array([True]), np.array([0.95]), np.array([1.05]))
        _ac(grid)
        svc = grid.get_svcs()[0]
        self.assertEqual(svc.res_standby_status, StandbyStatus.IDLE)
        self.assertEqual(svc.res_voltage_control_status, VoltageControlStatus.NOT_REGULATING)
        np.testing.assert_array_equal(grid.get_svcs().get_res_standby_status(), [int(StandbyStatus.IDLE)])

    def test_switched_on_svc_reads_the_loop(self):
        # VoltageMonitoring switches the SVC on above its high threshold, by value, as a held
        # controller the controller list compute_results reads leaves out: the loop's end state
        # says it regulates, at its high set-point. Part A of
        # docs/dev_notes/outer_loop_result_status.md read NOT_REGULATING and IDLE.
        grid = _svc_feeder(OFF_MODE)
        vm = abs(_ac(grid)[2])
        high_target = vm - 0.02
        grid.set_svc_standby(np.array([True]), np.array([vm - 0.05]), np.array([vm - 0.01]),
                             np.array([vm - 0.06]), np.array([high_target]))
        grid.reset_outer_loops()
        for algo in OUTER:
            with self.subTest(algo=algo):
                V = _ac(grid, algo)
                self.assertAlmostEqual(abs(V[2]), high_target, places=6)
                svc = grid.get_svcs()[0]
                self.assertEqual(svc.res_voltage_control_status, VoltageControlStatus.REGULATING)
                self.assertEqual(svc.res_standby_status, StandbyStatus.ON_AT_HIGH_SETPOINT)

    def test_range_holds_the_b0_output(self):
        # PR 338 review: res_q_mvar holds the output of the SVC's fixed susceptance b0, so its
        # range does too. Without it, an SVC within its range published a res_q_mvar above its
        # res_max_q_mvar. Here the regulating part needs less than b_max, the total more.
        grid = _svc_feeder(VOLTAGE_MODE, b_min=-1., b_max=0.6)
        grid.set_svc_b0(np.array([0.3]))
        V = _ac(grid)
        svc = grid.get_svcs()[0]
        v2_sn = abs(V[2]) ** 2 * 100.
        self.assertGreater(svc.res_q_mvar, 0.6 * v2_sn)  # beyond b_max alone: b0 is needed
        self.assertAlmostEqual(svc.res_min_q_mvar, (-1. + 0.3) * v2_sn, places=9)
        self.assertAlmostEqual(svc.res_max_q_mvar, (0.6 + 0.3) * v2_sn, places=9)
        self.assertLessEqual(svc.res_min_q_mvar, svc.res_q_mvar)
        self.assertLessEqual(svc.res_q_mvar, svc.res_max_q_mvar)

    def test_b0_raises_no_reactive_violation(self):
        # the physical check reads the regulating part alone, b0 out of both sides: an SVC whose
        # published res_q_mvar is beyond b_max only because of b0 is within its range ...
        q_types = (LimitViolationType.LOW_Q, LimitViolationType.HIGH_Q)
        grid = _svc_feeder(VOLTAGE_MODE, b_min=-1., b_max=0.6)
        grid.set_svc_b0(np.array([0.3]))
        _ac(grid)
        self.assertEqual([v for v in grid.get_physical_violations() if v.violation_type in q_types], [])
        # ... and one whose regulating part needs more than b_max is reported, b0 or not
        grid = _svc_feeder(VOLTAGE_MODE, b_min=-1., b_max=0.2)
        grid.set_svc_b0(np.array([0.3]))
        _ac(grid)
        self.assertEqual([v.violation_type for v in grid.get_physical_violations() if v.violation_type in q_types],
                         [LimitViolationType.HIGH_Q])

    def test_standby_status_follows_set_svc_standby(self):
        # PR 338 review: set_svc_standby did not touch the standby status, so an SVC put in
        # standby read NO_STANDBY until the next solve, and one taken out of it kept IDLE.
        # NO_STANDBY means "no automaton", whatever was solved since.
        grid = _svc_feeder(OFF_MODE)
        self.assertEqual(grid.get_svcs()[0].res_standby_status, StandbyStatus.NO_STANDBY)
        grid.set_svc_standby(np.array([True]), np.array([0.95]), np.array([1.05]))
        self.assertEqual(grid.get_svcs()[0].res_standby_status, StandbyStatus.IDLE)
        np.testing.assert_array_equal(grid.get_svcs().get_res_standby_status(), [int(StandbyStatus.IDLE)])
        _ac(grid)
        self.assertEqual(grid.get_svcs()[0].res_standby_status, StandbyStatus.IDLE)
        grid.set_svc_standby(np.array([False]), np.array([0.95]), np.array([1.05]))
        self.assertEqual(grid.get_svcs()[0].res_standby_status, StandbyStatus.NO_STANDBY)
        # the other results of that solve are kept, as a setter keeps them
        self.assertTrue(np.isfinite(grid.get_svcs()[0].res_min_q_mvar))

    def test_dc(self):
        grid = _svc_feeder(VOLTAGE_MODE)
        _dc(grid)
        svc = grid.get_svcs()[0]
        self.assertEqual(svc.res_voltage_control_status, VoltageControlStatus.NOT_REGULATING)
        self.assertTrue(np.isnan(svc.res_min_q_mvar))
        self.assertTrue(np.isnan(svc.res_max_q_mvar))


@unittest.skipIf(not PP_AVAILABLE, "pandapower is not installed")
class TestHvdc(unittest.TestCase):
    def _grid(self, **kwargs):
        from _aux_make_hvdc import make_case14_hvdc
        _, grid = make_case14_hvdc(**kwargs)
        return grid

    def test_regulating_stations(self):
        grid = self._grid(vreg1=True, vreg2=False)
        _ac(grid)
        hvdc = grid.get_dclines()
        line = hvdc[0]
        self.assertEqual(line.station1.res_voltage_control_status, VoltageControlStatus.REGULATING)
        self.assertEqual(line.station2.res_voltage_control_status, VoltageControlStatus.NOT_REGULATING)
        np.testing.assert_array_equal(hvdc.get_res_voltage_control_status_side_1(), [REGULATING])
        np.testing.assert_array_equal(hvdc.get_res_voltage_control_status_side_2(), [NOT_REGULATING])

    def test_status_droop_is_the_input(self):
        grid = self._grid(droop_enabled=True)
        self.assertEqual(grid.get_dclines()[0].res_status_droop, 0)
        _ac(grid)
        self.assertEqual(grid.get_dclines()[0].res_status_droop, 0)
        grid.set_status_droop_hvdc(0, 1)
        _ac(grid)
        line = grid.get_dclines()[0]
        self.assertEqual(line.status_droop, 1)
        self.assertEqual(line.res_status_droop, 1)
        np.testing.assert_array_equal(grid.get_dclines().get_res_status_droop(), [1])

    def test_enum_keeps_the_input_encoding(self):
        # res_status_droop stays an integer, comparable with status_droop as it is
        self.assertEqual([int(v) for v in (HvdcDroopStatus.SATURATED_2TO1, HvdcDroopStatus.LINEAR,
                                           HvdcDroopStatus.SATURATED_1TO2, HvdcDroopStatus.NO_DROOP)],
                         [-1, 0, 1, 2])

    def test_half_open_line_has_no_droop(self):
        # PR 338 review, with #337: a droop line left half-open loses its angle droop and
        # publishes its fixed set-point, but res_status_droop read its input regime, as if its
        # flows were the saturated droop's. It reads NO_DROOP; the input is left as it is.
        grid = self._grid(droop_enabled=True)
        grid.set_status_droop_hvdc(0, 1)
        _ac(grid)
        self.assertEqual(grid.get_dclines()[0].res_status_droop, 1)
        grid.deactivate_dcline_side2(0)
        _ac(grid)
        line = grid.get_dclines()[0]
        self.assertEqual(line.status_droop, 1)
        self.assertEqual(line.res_status_droop, NO_DROOP)
        np.testing.assert_array_equal(grid.get_dclines().get_res_status_droop(), [NO_DROOP])

    def test_line_without_droop(self):
        # a line with no angle droop in the input publishes its set-point: NO_DROOP, before any
        # solve as after one (its status_droop, 0 by default, says nothing about its flows)
        grid = self._grid(droop_enabled=False)
        self.assertEqual(grid.get_dclines()[0].res_status_droop, NO_DROOP)
        _ac(grid)
        self.assertEqual(grid.get_dclines()[0].res_status_droop, NO_DROOP)
        np.testing.assert_array_equal(grid.get_dclines().get_res_status_droop(), [NO_DROOP])


@unittest.skipIf(not PP_AVAILABLE, "pandapower is not installed")
class TestLifetime(unittest.TestCase):
    def test_divergence_resets(self):
        grid = _case14()
        _ac(grid)
        V = grid.ac_pf(np.full(grid.total_bus(), 1.04 + 0j), 0, 1e-8)  # no iteration: not converged
        self.assertEqual(V.shape[0], 0)
        gens = grid.get_generators()
        np.testing.assert_array_equal(gens.get_res_voltage_control_status(), NOT_REGULATING)
        np.testing.assert_array_equal(gens.get_res_slack_status(), NO_SHARE)
        self.assertTrue(np.all(np.isnan(gens.get_res_min_q_mvar())))

    def test_getter_is_a_view(self):
        # the vector handed out is refreshed in place by each solve, as get_gen_res' are
        grid = _case14()
        status = grid.get_generators().get_res_voltage_control_status()
        np.testing.assert_array_equal(status, NOT_REGULATING)
        _ac(grid)
        np.testing.assert_array_equal(status, REGULATING)

    def test_copy_keeps_them(self):
        grid = _case14()
        _ac(grid)
        other = grid.copy()
        np.testing.assert_array_equal(other.get_generators().get_res_slack_status(),
                                      grid.get_generators().get_res_slack_status())


def _decisions(grid):
    return [(d.loop, d.action) for d in grid.get_algo().get_outer_loop_stats().decisions if d.taken]


@unittest.skipIf(not PP_AVAILABLE, "pandapower is not installed")
class TestOuterLoopEndState(unittest.TestCase):
    """what the NROuter_* loops leave on top of the Newton's reading: the units DistributedSlack
    shared the mismatch on or parked, the units ReactiveLimits held at a limit, the SVCs
    VoltageMonitoring switched on. Around NROuter_* (single-slack Newton) and NROuterDist_*
    (distributed-slack Newton) alike."""

    # case14 needs more production than its targets give (see _case14): positive mismatch, the
    # slack units go up
    def test_parked_at_the_upper_bound(self):
        for algo in OUTER:
            with self.subTest(algo=algo):
                grid = _case14()
                grid.set_gen_p_limits(np.array([0., 0., 0., 0., np.nan]), np.array([43., 100., 100., 100., np.nan]))
                _ac(grid, algo)
                status = grid.get_generators().get_res_slack_status()
                np.testing.assert_array_equal(status, [AT_UPPER_BOUND, NO_SHARE, NO_SHARE, NO_SHARE, SHARING])

    def test_parked_at_the_lower_bound(self):
        # generator 4 well above what the grid needs: negative mismatch, the slack units go down,
        # generator 0 to its min_p ...
        for algo in OUTER:
            with self.subTest(algo=algo):
                grid = _case14()
                grid.change_p_gen(4, 300.)
                grid.set_gen_p_limits(np.array([30., 0., 0., 0., np.nan]), np.array([140., 100., 100., 100., np.nan]))
                _ac(grid, algo)
                status = grid.get_generators().get_res_slack_status()
                np.testing.assert_array_equal(status, [AT_LOWER_BOUND, NO_SHARE, NO_SHARE, NO_SHARE, SHARING])

    def test_stopped_at_zero_reads_the_lower_bound(self):
        # ... or, without a min_p, to 0 MW: a producing unit never goes across it, and 0 is its
        # lower bound
        for algo in OUTER:
            with self.subTest(algo=algo):
                grid = _case14()
                grid.change_p_gen(4, 400.)
                _ac(grid, algo)
                status = grid.get_generators().get_res_slack_status()
                self.assertEqual(int(status[0]), AT_LOWER_BOUND)
                self.assertEqual(int(status[4]), SHARING)

    def test_storage_stopped_at_zero_reads_the_upper_bound(self):
        # a storage unit charging (consuming, load convention) and taking a large share of a
        # positive mismatch: it charges less, down to 0, which is its upper bound in generator
        # convention. The NR, without a loop, takes it across 0.
        for algo in OUTER:
            with self.subTest(algo=algo):
                grid = _case14()
                grid.init_storages(np.array([10.]), np.array([0.]), np.array([9], dtype=np.int32))
                join_slack_storage(grid, 0, 5.)
                grid.change_p_gen(4, 150.)
                grid.tell_solver_need_reset()
                _ac(grid, algo)
                storage = grid.get_storages()[0]
                self.assertAlmostEqual(storage.res_p_mw, 0., places=6)
                self.assertEqual(storage.res_slack_status, SlackStatus.AT_UPPER_BOUND)
                self.assertEqual(int(grid.get_storages().get_res_slack_status()[0]), AT_UPPER_BOUND)

    def test_below_the_threshold(self):
        # a mismatch below slack_bus_p_max_mismatch_mw: around NROuter_* the loop shares
        # nothing and the reference bus' unit (generator 4, the external grid's) takes it all,
        # around NROuterDist_* the Newton shares it on the loop's units whatever its size
        from lightsim2grid.algorithm import DistributedSlack, ReactiveLimits
        expected = {"NROuter_SparseLU": [4], "NROuterDist_SparseLU": [0, 4]}
        for algo, sharing in expected.items():
            with self.subTest(algo=algo):
                grid = _case14()
                grid.clear_outer_loops()
                grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=100.))
                grid.add_outer_loop(ReactiveLimits())
                _ac(grid, algo)
                self.assertEqual(np.flatnonzero(_moved(grid)).tolist(), sharing)
                status = grid.get_generators().get_res_slack_status()
                self.assertEqual(np.flatnonzero(status == SHARING).tolist(), sharing)

    def test_distributed_newton_without_the_loop(self):
        # no DistributedSlack loop: the Newton of NROuterDist_* shares on the reference bus
        # (generator 4's, the external grid's) alone, as NROuter_*'s does, and generator 0 -- a
        # slack unit with a weight -- takes nothing. It reads NO_SHARE, not SHARING by its weight.
        from lightsim2grid.algorithm import ReactiveLimits
        for algo in OUTER:
            with self.subTest(algo=algo):
                grid = _case14()
                grid.clear_outer_loops()
                grid.add_outer_loop(ReactiveLimits())
                _ac(grid, algo)
                self.assertEqual(np.flatnonzero(_moved(grid)).tolist(), [4])
                status = grid.get_generators().get_res_slack_status()
                np.testing.assert_array_equal(status == SHARING, _moved(grid))

    def test_next_solve_starts_over(self):
        # the loop's state is the last solve's: a unit parked once, no longer at its bound the
        # next time, shares again; a solve without loops reads the Newton alone
        for algo in OUTER:
            with self.subTest(algo=algo):
                grid = _case14()
                grid.set_gen_p_limits(np.array([0., 0., 0., 0., np.nan]), np.array([43., 100., 100., 100., np.nan]))
                _ac(grid, algo)
                self.assertEqual(int(grid.get_generators().get_res_slack_status()[0]), AT_UPPER_BOUND)
                grid.set_gen_p_limits(np.array([0., 0., 0., 0., np.nan]), np.array([140., 100., 100., 100., np.nan]))
                _ac(grid, algo)
                self.assertEqual(int(grid.get_generators().get_res_slack_status()[0]), SHARING)
                grid.set_gen_p_limits(np.array([0., 0., 0., 0., np.nan]), np.array([43., 100., 100., 100., np.nan]))
                _ac(grid, algo)
                _ac(grid, "NR_SparseLU")  # no loop: by weight, beyond the bound
                self.assertEqual(int(grid.get_generators().get_res_slack_status()[0]), SHARING)

    def test_frozen_at_min_q(self):
        # generator 2 needs less reactive power than its min_q: frozen at it, its bus PQ
        grid = _case14()
        _ac(grid)
        q_needed = grid.get_gen_res()[1][2]
        for algo in OUTER:
            with self.subTest(algo=algo):
                grid = _case14()
                grid.set_gen_q_limits(2, q_needed + 5., q_needed + 20.)
                _ac(grid, algo)
                self.assertIn(("ReactiveLimits", "PV_TO_PQ"), _decisions(grid))
                gen = grid.get_generators()[2]
                self.assertAlmostEqual(gen.res_q_mvar, q_needed + 5., places=6)
                status = grid.get_generators().get_res_voltage_control_status()
                np.testing.assert_array_equal(status, [REGULATING, REGULATING, AT_MIN_Q, REGULATING, REGULATING])

    def _monitor(self, b_max=1.):
        """the SVC feeder, its SVC a voltage monitor switching on below a low threshold above
        the voltage of its bus"""
        grid = _svc_feeder(OFF_MODE, b_min=-1., b_max=b_max)
        vm = abs(_ac(grid)[2])
        low_target = vm + 0.02
        grid.set_svc_standby(np.array([True]), np.array([vm + 0.01]), np.array([vm + 0.05]),
                             np.array([low_target]), np.array([vm + 0.06]))
        grid.reset_outer_loops()
        return grid, low_target

    def test_switched_on_at_the_low_setpoint(self):
        grid, low_target = self._monitor()
        for algo in OUTER:
            with self.subTest(algo=algo):
                V = _ac(grid, algo)
                self.assertAlmostEqual(abs(V[2]), low_target, places=6)
                svc = grid.get_svcs()[0]
                self.assertEqual(svc.res_voltage_control_status, VoltageControlStatus.REGULATING)
                self.assertEqual(svc.res_standby_status, StandbyStatus.ON_AT_LOW_SETPOINT)
                np.testing.assert_array_equal(grid.get_svcs().get_res_standby_status(),
                                              [int(StandbyStatus.ON_AT_LOW_SETPOINT)])

    def test_switched_on_then_held_at_a_limit(self):
        # switched on by VoltageMonitoring, then held at its upper limit by ReactiveLimits: the
        # two fields say both, whichever order the loops run in (a hold wins over REGULATING)
        from lightsim2grid.algorithm import ReactiveLimits, VoltageMonitoring
        grid, low_target = self._monitor(b_max=0.05)
        for order in ((VoltageMonitoring, ReactiveLimits), (ReactiveLimits, VoltageMonitoring)):
            grid.clear_outer_loops()
            for loop in order:
                grid.add_outer_loop(loop())
            for algo in OUTER:
                with self.subTest(algo=algo, order=[loop.__name__ for loop in order]):
                    V = _ac(grid, algo)
                    self.assertLess(abs(V[2]), low_target - 1e-4)  # not at its set-point
                    self.assertIn(("ReactiveLimits", "PV_TO_PQ"), _decisions(grid))
                    svc = grid.get_svcs()[0]
                    self.assertEqual(svc.res_voltage_control_status, VoltageControlStatus.AT_MAX_Q)
                    self.assertEqual(svc.res_standby_status, StandbyStatus.ON_AT_LOW_SETPOINT)

    def test_loop_dropped_reports_nothing(self):
        # the SVC out of standby: VoltageMonitoring has nothing to do, is dropped from the solve
        # and says nothing; the SVC reads the Newton's labelling (off: NOT_REGULATING)
        grid, _ = self._monitor()
        _ac(grid, "NROuter_SparseLU")
        self.assertEqual(grid.get_svcs()[0].res_standby_status, StandbyStatus.ON_AT_LOW_SETPOINT)
        grid.set_svc_standby(np.array([False]), np.array([0.95]), np.array([1.05]))
        _ac(grid, "NROuter_SparseLU")
        svc = grid.get_svcs()[0]
        self.assertEqual(svc.res_standby_status, StandbyStatus.NO_STANDBY)
        self.assertEqual(svc.res_voltage_control_status, VoltageControlStatus.NOT_REGULATING)


if __name__ == "__main__":
    unittest.main()
