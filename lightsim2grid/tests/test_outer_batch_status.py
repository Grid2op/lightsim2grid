# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Where a batch row's outer loops left the units (part C of
``docs/dev_notes/outer_loop_result_status.md``): an ``OuterRowResult`` lists, by element id, the
statuses a single solve of the row's own grid publishes (``res_voltage_control_status``,
``res_slack_status``, ``res_standby_status``) where they say more than the row's input -- a unit
held at a reactive limit or a slack bound, an SVC switched on -- and the hvdc regimes that are not
the line's own."""

import os
import sys
import unittest
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import test_outer_batch as tob  # noqa: E402
from test_result_status import _svc_feeder, OFF_MODE  # noqa: E402
from lightsim2grid.elements import VoltageControlStatus, SlackStatus, StandbyStatus, HvdcDroopStatus  # noqa: E402
from lightsim2grid.lightsim2grid_cpp import ContingencyAnalysisCPP, InjectionSweepCPP, TimeSeriesCPP  # noqa: E402

MAX_IT, TOL = tob.MAX_IT, tob.TOL
# both outer families: around a single-slack Newton and around a distributed-slack one
ALGOS = (tob.OUTER, tob.OUTER.replace("NROuter", "NROuterDist"))

# what the row's input alone gives: never listed
_INPUT = {
    "voltage_control": {int(VoltageControlStatus.NOT_REGULATING), int(VoltageControlStatus.REGULATING)},
    "slack": {int(SlackStatus.NO_SHARE), int(SlackStatus.SHARING)},
    "standby": {int(StandbyStatus.NO_STANDBY), int(StandbyStatus.IDLE)},
}
_LISTS = ("gen_voltage_control_status", "storage_voltage_control_status", "svc_voltage_control_status",
          "station_1_voltage_control_status", "station_2_voltage_control_status",
          "gen_slack_status", "storage_slack_status", "svc_standby_status", "hvdc_regime")


def _listed(statuses, kind):
    return [(el_id, int(s)) for el_id, s in enumerate(np.asarray(statuses)) if int(s) not in _INPUT[kind]]


def _expected(grid):
    """what an OuterRowResult lists for the last solve of `grid`, read off its published results"""
    gens, storages, svcs, hvdcs = grid.get_generators(), grid.get_storages(), grid.get_svcs(), grid.get_dclines()
    status_droop = np.asarray(grid.get_status_droop_hvdc_vect())
    res_droop = np.asarray(hvdcs.get_res_status_droop())
    no_droop = int(HvdcDroopStatus.NO_DROOP)
    return {
        "gen_voltage_control_status": _listed(gens.get_res_voltage_control_status(), "voltage_control"),
        "storage_voltage_control_status": _listed(storages.get_res_voltage_control_status(), "voltage_control"),
        "svc_voltage_control_status": _listed(svcs.get_res_voltage_control_status(), "voltage_control"),
        "station_1_voltage_control_status": _listed(hvdcs.get_res_voltage_control_status_side_1(), "voltage_control"),
        "station_2_voltage_control_status": _listed(hvdcs.get_res_voltage_control_status_side_2(), "voltage_control"),
        "gen_slack_status": _listed(gens.get_res_slack_status(), "slack"),
        "storage_slack_status": _listed(storages.get_res_slack_status(), "slack"),
        "svc_standby_status": _listed(svcs.get_res_standby_status(), "standby"),
        # a line whose droop set no flow reads NO_DROOP; the loop has no regime for it
        "hvdc_regime": [(h, int(r)) for h, r in enumerate(res_droop)
                        if int(r) != no_droop and int(r) != int(status_droop[h])],
    }


def _row(result):
    return {name: [(el_id, int(s)) for el_id, s in getattr(result, name)] for name in _LISTS}


class _RowsAreTheirGrids:
    """each row of a batch lists what a single solve of the row's own grid publishes"""

    def _check(self, algo, batch, row_grids, v0):
        batch.change_algorithm(algo)
        batch.compute(v0, MAX_IT, TOL)
        converged = np.asarray(batch.converged_mask(), dtype=bool)
        results = batch.get_outer_results()
        self.assertEqual(len(results), len(row_grids))
        listed = {name: 0 for name in _LISTS}
        for i, grid in enumerate(row_grids):
            grid.change_algorithm(algo)
            V = grid.ac_pf(v0, MAX_IT, TOL)
            with self.subTest(algo=algo, row=i):
                self.assertEqual(bool(converged[i]), V.size > 0)
                if V.size == 0:
                    continue
                expected, got = _expected(grid), _row(results[i])
                self.assertEqual(got, expected)
                for name in _LISTS:
                    listed[name] += len(got[name])
        return listed


class TestHeldAndParkedUnits(_RowsAreTheirGrids, unittest.TestCase):
    """case14 short of reactive power (ReactiveLimits holds generators at a limit), a generator
    sharing the slack with little room above its target (DistributedSlack leaves it at its upper
    bound), one line out per row"""

    GEN_CAPPED = 1

    def _grid(self):
        grid = tob._grid()
        nb_gen = len(grid.get_generators())
        max_p = np.full(nb_gen, 300.)
        max_p[self.GEN_CAPPED] = grid.get_generators()[self.GEN_CAPPED].target_p_mw + 1.
        grid.set_gen_p_limits(np.zeros(nb_gen), max_p)
        return grid

    def test_contingency_analysis(self):
        for algo in ALGOS:
            base = self._grid()
            batch = ContingencyAnalysisCPP(base)
            rows = []
            for line_id in range(tob.N_ROWS):
                batch.add_n1(line_id)
                grid = self._grid()
                grid.deactivate_powerline(line_id)
                rows.append(grid)
            listed = self._check(algo, batch, rows, tob._v0(base))
            # the case is the one meant: units held at a limit, the capped one at its bound
            self.assertGreater(listed["gen_voltage_control_status"], 0)
            self.assertGreater(listed["gen_slack_status"], 0)
            parked = [dict(r.gen_slack_status).get(self.GEN_CAPPED) for r in batch.get_outer_results()]
            self.assertIn(SlackStatus.AT_UPPER_BOUND, parked)

    def test_held_values(self):
        # the statuses keep their type: a VoltageControlStatus, a SlackStatus
        base = self._grid()
        batch = ContingencyAnalysisCPP(base)
        batch.add_nk([])
        batch.change_algorithm(tob.OUTER)
        batch.compute(tob._v0(base), MAX_IT, TOL)
        result = batch.get_outer_results()[0]
        held = dict(result.gen_voltage_control_status)
        self.assertTrue(held)
        for status in held.values():
            self.assertIsInstance(status, VoltageControlStatus)
            self.assertIn(status, (VoltageControlStatus.AT_MIN_Q, VoltageControlStatus.AT_MAX_Q))
        self.assertEqual(dict(result.gen_slack_status), {self.GEN_CAPPED: SlackStatus.AT_UPPER_BOUND})
        self.assertEqual(sorted(dict(result.gen_voltage_control_status)),
                         [el_id for el_id, _ in result.gen_voltage_control_status])  # sorted by id

    def test_a_row_left_alone_lists_nothing(self):
        # enough reactive power and room for every unit: no hold, no bound
        grid = tob._grid()
        nb_gen = len(grid.get_generators())
        for gen_id in range(nb_gen):
            grid.set_gen_q_limits(gen_id, -1000., 1000.)
        batch = ContingencyAnalysisCPP(grid)
        batch.add_nk([])
        for algo in ALGOS:
            with self.subTest(algo=algo):
                batch.change_algorithm(algo)
                batch.compute(tob._v0(grid), MAX_IT, TOL)
                self.assertEqual(_row(batch.get_outer_results()[0]), {name: [] for name in _LISTS})


class TestSwitchedOnSvc(_RowsAreTheirGrids, unittest.TestCase):
    """the 4-bus feeder of test_result_status, its SVC a voltage monitor switched on below its low
    threshold, set above the voltage the 80 MW load gives and below the one a lighter load gives;
    with a small range, then held at its upper limit"""

    def _grid(self, b_max, load_mw):
        grid = _svc_feeder(OFF_MODE, b_min=-1., b_max=b_max)
        grid.change_algorithm("NR_SparseLU")
        vm = abs(grid.ac_pf(np.full(grid.total_bus(), 1.0 + 0j), MAX_IT, TOL)[2])
        # thresholds read on the 80 MW load (as test_result_status' _monitor)
        grid.set_svc_standby(np.array([True]), np.array([vm + 0.01]), np.array([vm + 0.05]),
                             np.array([vm + 0.02]), np.array([vm + 0.06]))
        grid.reset_outer_loops()
        grid.change_p_load(0, load_mw)
        return grid

    def _batch(self, b_max, loads, kind):
        base = self._grid(b_max, loads[0])
        batch = kind(base)
        gen_p = np.outer(np.ones(len(loads)), [g.target_p_mw for g in base.get_generators()])
        batch.modify_gen_p(gen_p)
        batch.modify_load_p(np.asarray(loads, dtype=float).reshape(-1, 1))
        return batch, [self._grid(b_max, p) for p in loads]

    def test_switched_on(self):
        loads = [70., 75., 80.]
        for algo in ALGOS:
            batch, rows = self._batch(1., loads, InjectionSweepCPP)
            listed = self._check(algo, batch, rows, np.full(rows[0].total_bus(), 1.0 + 0j))
            self.assertGreater(listed["svc_standby_status"], 0)
            on = [dict(r.svc_standby_status).get(0) for r in batch.get_outer_results()]
            self.assertEqual(on[0], None)  # below the low threshold only with the 80 MW load
            self.assertEqual(on[-1], StandbyStatus.ON_AT_LOW_SETPOINT)

    def test_switched_on_then_held(self):
        loads = [70., 80.]
        for algo in ALGOS:
            batch, rows = self._batch(0.05, loads, InjectionSweepCPP)
            self._check(algo, batch, rows, np.full(rows[0].total_bus(), 1.0 + 0j))
            last = batch.get_outer_results()[-1]
            self.assertEqual(dict(last.svc_standby_status), {0: StandbyStatus.ON_AT_LOW_SETPOINT})
            self.assertEqual(dict(last.svc_voltage_control_status), {0: VoltageControlStatus.AT_MAX_Q})


class TestHvdcRegime(_RowsAreTheirGrids, unittest.TestCase):
    """an angle-droop hvdc line of case14 whose linear flow is above what its converters
    transmit (as test_outer_loops' TestHvdcAcEmulationLimits): saturated in every row"""

    def _grid(self, **kwargs):
        from _aux_make_hvdc import make_case14_hvdc
        params = dict(loss_factor1=0.011, loss_factor2=0.011, droop_enabled=True, p0=10.,
                      droop_mw_per_deg=5., pmax12=15., pmax21=300.)
        params.update(kwargs)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            _, grid = make_case14_hvdc(3, 9, **params)
        return grid

    def _rows(self, **kwargs):
        base = self._grid(**kwargs)
        batch = ContingencyAnalysisCPP(base)
        rows = []
        for line_id in range(4):
            batch.add_n1(line_id)
            grid = self._grid(**kwargs)
            grid.deactivate_powerline(line_id)
            rows.append(grid)
        return base, batch, rows

    def test_saturated(self):
        for algo in ALGOS:
            base, batch, rows = self._rows()
            listed = self._check(algo, batch, rows, np.full(base.total_bus(), 1.0 + 0j))
            # a contingency can bring the flow back within the limit: not every row
            self.assertGreater(listed["hvdc_regime"], 0)
            for r in batch.get_outer_results():
                self.assertIn(r.hvdc_regime, ([], [(0, int(HvdcDroopStatus.SATURATED_1TO2))]))

    def test_released_is_the_lines_own(self):
        # a time series: row 1 resumes from row 0's saturated line, its lighter load brings the
        # flow back, the loop releases it to its linear regime -- the line's own, not listed
        # (it used to be, as (0, 0))
        from lightsim2grid.algorithm import HvdcAcEmulationLimits
        grid = self._grid()
        grid.change_algorithm(tob.OUTER)
        grid.clear_outer_loops()
        grid.add_outer_loop(HvdcAcEmulationLimits())
        scales = [1.0, 0.2]
        ts = TimeSeriesCPP(grid)
        ts.modify_gen_p(np.outer(np.ones(len(scales)), [g.target_p_mw for g in grid.get_generators()]))
        ts.modify_load_p(np.outer(scales, np.asarray(grid.get_load_target_p())))
        ts.change_algorithm(tob.OUTER)
        ts.compute(np.full(grid.total_bus(), 1.0 + 0j), MAX_IT, TOL)
        self.assertTrue(np.all(ts.converged_mask()))
        first, second = ts.get_outer_results()
        self.assertEqual(first.hvdc_regime, [(0, int(HvdcDroopStatus.SATURATED_1TO2))])
        self.assertIn(("AcHvdcAcEmulationLimits/RELEASE", 1), second.decisions_taken)
        self.assertEqual(second.hvdc_regime, [])

    def test_inside_its_limits(self):
        # the loop runs, leaves the line linear: the line's own regime, not listed
        base, batch, rows = self._rows(pmax12=300.)
        self._check(tob.OUTER, batch, rows, np.full(base.total_bus(), 1.0 + 0j))
        for r in batch.get_outer_results():
            self.assertEqual(r.hvdc_regime, [])


class TestTimeSeries(unittest.TestCase):
    """a chained batch: each row lists where its own solve left the units, a row resuming from the
    previous one's held units included"""

    def test_each_row_lists_its_own(self):
        base = TestHeldAndParkedUnits()._grid()
        load_p = np.asarray(base.get_load_target_p())
        loads = np.outer(1. + 0.05 * np.arange(tob.N_ROWS), load_p)
        gen_p = np.outer(np.ones(tob.N_ROWS), [g.target_p_mw for g in base.get_generators()])
        ts = TimeSeriesCPP(base)
        ts.modify_gen_p(gen_p)
        ts.modify_load_p(loads)
        ts.change_algorithm(tob.OUTER)
        ts.compute(tob._v0(base), MAX_IT, TOL)
        Vs = ts.get_voltages()
        # the reference: one grid solved row after row, its loops resuming from the previous solve
        grid = tob._resume_on(TestHeldAndParkedUnits()._grid())
        for i, result in enumerate(ts.get_outer_results()):
            for load_id, p in enumerate(loads[i]):
                grid.change_p_load(load_id, float(p))
            V = grid.ac_pf(tob._v0(grid) if i == 0 else Vs[i - 1], MAX_IT, TOL)
            self.assertGreater(V.size, 0)
            with self.subTest(row=i):
                self.assertEqual(_row(result), _expected(grid))


if __name__ == "__main__":
    unittest.main()
