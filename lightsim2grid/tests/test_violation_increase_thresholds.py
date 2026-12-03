# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""`set_violation_increase_thresholds` (issue #302, PR #311), on ContingencyAnalysis and on
ScenarioSweep: get_violations() leaves out the violations the base case already has and that a
row does not make worse by more than the thresholds. By default nothing is left out."""

import unittest
import warnings

import numpy as np

from lightsim2grid.lightsim2grid_cpp import (ContingencyAnalysisCPP,
                                             ScenarioSweepCPP,
                                             ViolationElementType,
                                             LimitViolationType)
from test_ContingencyAnalysis_limit_violations import _set_tight_limits

NAMES = ("flow_prop", "flow_abs", "high_voltage_prop", "high_voltage_abs", "low_voltage_prop", "low_voltage_abs")
DEFAULT = {name: -np.inf for name in NAMES}
# per kind of violation: the names of its thresholds, +1 when a larger value is worse
KINDS = {LimitViolationType.CURRENT: ("flow", 1.),
         LimitViolationType.HIGH_VOLTAGE: ("high_voltage", 1.),
         LimitViolationType.LOW_VOLTAGE: ("low_voltage", -1.)}


def _key(v):
    return (v.element_type, v.element_id, v.side, v.violation_type)


def _sig(violations):
    """(key, value) per violation; NaN (the grid-level entries) compares equal"""
    return [(_key(v), repr(v.value)) for v in violations]


def _keys(batch):
    """what each row of a computed batch reports, without the values"""
    return [[_key(v) for v in row] for row in batch.get_violations()]


def _all_kinds(val):
    """the same two values for the three kinds of violation"""
    prop, abs_ = val
    return {name: (prop if name.endswith("_prop") else abs_) for name in NAMES}


def _expected(row, n_values, thresholds):
    """the rule, written again from its documentation"""
    res = []
    for v in row:
        if v.element_type != ViolationElementType.GRID and _key(v) in n_values:
            kind, sign = KINDS[v.violation_type]
            prop, abs_ = thresholds[f"{kind}_prop"], thresholds[f"{kind}_abs"]
            if not np.isneginf(prop):
                base = n_values[_key(v)]
                if not sign * (v.value - base) > min(abs_, prop * base):
                    continue
        res.append(v)
    return res


class _Base(unittest.TestCase):
    def setUp(self):
        import grid2op
        from lightsim2grid import LightSimBackend
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.env = grid2op.make("l2rpn_case14_sandbox", test=True, backend=LightSimBackend())
        self.env.reset(seed=0, options={"time serie id": 0})
        self.backend = self.env.backend
        self.grid = self.backend._grid
        # every branch violates in the base case, so what a row changes is only how far above
        # its limit an element sits. Half of the buses are too high, the other half too low.
        _set_tight_limits(self.grid)
        vn = np.array(self.grid.get_bus_vn_kv())
        vmin = np.full(vn.shape[0], np.nan)
        vmax = np.full(vn.shape[0], np.nan)
        vmax[::2] = vn[::2]
        vmin[1::2] = 1.5 * vn[1::2]
        self.grid.set_bus_voltage_limits(vmin, vmax)

    def tearDown(self):
        self.env.close()

    def _make(self, nb_thread=1):
        raise NotImplementedError()

    def _compute(self, batch):
        batch.compute(self.backend.V, self.backend.max_it, self.backend.tol)
        return batch

    def _run(self, nb_thread=1, **thresholds):
        batch = self._make(nb_thread)
        if thresholds:
            batch.set_violation_increase_thresholds(**thresholds)
        return self._compute(batch)

    def test_default(self):
        batch = self._run()
        self.assertEqual(batch.get_violation_increase_thresholds(), DEFAULT)
        n_keys = {_key(v) for v in batch.get_violations_n()}
        # the three kinds are there, and the complete state repeats the base case's violations
        self.assertEqual({k[3] for k in n_keys}, set(KINDS))
        self.assertTrue(any(_key(v) in n_keys for row in batch.get_violations() for v in row))
        explicit = self._run(**DEFAULT)
        self.assertEqual([_sig(row) for row in batch.get_violations()],
                         [_sig(row) for row in explicit.get_violations()])

    def test_rule(self):
        full = self._run()
        n_values = {_key(v): v.value for v in full.get_violations_n()}
        settings = [_all_kinds((0., 0.)),
                    _all_kinds((1e-6, np.inf)),
                    _all_kinds((np.inf, 1e-5)),
                    _all_kinds((0.1, 0.001)),  # the smaller of the two, depending on the element
                    _all_kinds((np.inf, np.inf)),  # a violation of the base case is never reported
                    dict(flow_prop=0.1, flow_abs=np.inf),
                    dict(high_voltage_prop=1e-3, high_voltage_abs=0.01),
                    dict(low_voltage_prop=1e-3, low_voltage_abs=0.01)]
        for setting in settings:
            with self.subTest(setting=setting):
                thresholds = {**DEFAULT, **setting}
                batch = self._run(**setting)
                self.assertEqual(batch.get_violation_increase_thresholds(), thresholds)
                # the base case itself is reported in full
                self.assertEqual(_sig(batch.get_violations_n()), _sig(full.get_violations_n()))
                self.assertEqual(len(batch.get_violations()), len(full.get_violations()))
                nb_dropped = 0
                for row_full, row in zip(full.get_violations(), batch.get_violations()):
                    self.assertEqual(_sig(row), _sig(_expected(row_full, n_values, thresholds)))
                    nb_dropped += len(row_full) - len(row)
                self.assertGreater(nb_dropped, 0)

    def test_each_kind_all_kinds_ways(self):
        # for each kind, some violations of the base case are kept because they got worse and
        # some are left out: not a filter on what the base case does not have
        full = self._run()
        n_keys = {_key(v) for v in full.get_violations_n()}
        kept = self._run(**_all_kinds((1e-6, np.inf)))
        for kind in KINDS:
            with self.subTest(kind=kind):
                nb_full = sum(v.violation_type == kind and _key(v) in n_keys
                              for row in full.get_violations() for v in row)
                nb_kept = sum(v.violation_type == kind and _key(v) in n_keys
                              for row in kept.get_violations() for v in row)
                self.assertGreater(nb_kept, 0)
                self.assertLess(nb_kept, nb_full)

    def test_rows_with_no_solution(self):
        full = self._run()
        batch = self._run(**_all_kinds((np.inf, np.inf)))
        def nb_grid(rows):
            return [sum(v.element_type == ViolationElementType.GRID for v in row) for row in rows]
        self.assertGreater(sum(nb_grid(full.get_violations())), 0)  # some row splits the grid
        self.assertEqual(nb_grid(batch.get_violations()), nb_grid(full.get_violations()))

    def test_threads(self):
        ref = self._run(1, **_all_kinds((1e-3, 0.01)))
        par = self._run(3, **_all_kinds((1e-3, 0.01)))
        self.assertEqual(_keys(par), _keys(ref))

    def test_change_then_recompute(self):
        # the base case is kept between these calls: the rows must still be compared with it,
        # and not with the last row of the previous call
        setting = _all_kinds((1e-6, np.inf))
        ref = _keys(self._run(**setting))
        batch = self._run()
        full = _keys(batch)
        batch.set_violation_increase_thresholds(**setting)
        self.assertEqual(len(batch.get_violations()), 0)  # the results were dropped
        self._compute(batch)
        self.assertTrue(batch.base_case_was_reused())
        self.assertEqual(_keys(batch), ref)
        batch.set_violation_increase_thresholds(**setting)  # the same: nothing dropped
        self.assertEqual(len(batch.get_violations()), len(full))
        batch.set_violation_increase_thresholds()  # back to the default
        self.assertEqual(batch.get_violation_increase_thresholds(), DEFAULT)
        self._compute(batch)
        self.assertEqual(_keys(batch), full)

    def test_refused(self):
        batch = self._run()
        for name in NAMES:
            for bad in (-1., np.nan):
                with self.subTest(name=name, bad=bad), self.assertRaisesRegex(RuntimeError, name):
                    batch.set_violation_increase_thresholds(**{**_all_kinds((0., 0.)), name: bad})
            # one threshold of the pair alone would do nothing
            with self.subTest(name=name), self.assertRaisesRegex(RuntimeError, "go together"):
                batch.set_violation_increase_thresholds(**{name: 0.1})
        self.assertEqual(batch.get_violation_increase_thresholds(), DEFAULT)
        self.assertGreater(len(batch.get_violations()), 0)  # a refused call drops nothing


class TestContingencyAnalysis(_Base):
    def _make(self, nb_thread=1):
        batch = ContingencyAnalysisCPP(self.grid, True)
        batch.nb_thread = nb_thread
        batch.add_all_n1()
        return batch

    def test_python_class(self):
        from lightsim2grid.contingencyAnalysis import ContingencyAnalysis
        sa = ContingencyAnalysis(self.env, compute_limit_violations=True)
        self.assertEqual(sa.get_violation_increase_thresholds(), DEFAULT)
        sa.add_single_contingency(4)
        full = sa.run()
        sa.set_violation_increase_thresholds(**_all_kinds((1e-6, np.inf)))
        self.assertEqual(sa.computer.get_violation_increase_thresholds(), _all_kinds((1e-6, np.inf)))
        reduced = sa.run()
        self.assertEqual(len(reduced.pre_contingency_result.limit_violations),
                         len(full.pre_contingency_result.limit_violations))
        self.assertLess(len(reduced.post_contingency_results[0].limit_violations),
                        len(full.post_contingency_results[0].limit_violations))
        with self.assertRaises(RuntimeError):
            sa.set_violation_increase_thresholds(flow_prop=0.1)


class TestScenarioSweep(_Base):
    def _make(self, nb_thread=1):
        batch = ScenarioSweepCPP(self.grid)
        batch.compute_limit_violations = True
        batch.nb_thread = nb_thread
        n_line, n_trafo = len(self.grid.get_lines()), len(self.grid.get_trafos())
        # every line and transformer in turn, and the loads that grow from a row to the next
        mask = np.eye(n_line + n_trafo, dtype=bool)
        load_p = np.array(self.grid.get_load_target_p())
        batch.modify_load_p(load_p * np.linspace(0.9, 1.1, n_line + n_trafo)[:, None])
        batch.set_contingency_lines(mask[:, :n_line])
        batch.set_contingency_trafos(mask[:, n_line:])
        return batch

    def test_python_class(self):
        from lightsim2grid.scenarioSweep import ScenarioSweep
        sweep = ScenarioSweep(self.env)
        sweep.compute_limit_violations = True
        self.assertEqual(sweep.get_violation_increase_thresholds(), DEFAULT)
        # only the loads change: `compute` raises when a row has no solution
        load_p = np.array(self.grid.get_load_target_p())
        sweep.modify_load_p(load_p * np.linspace(0.9, 1.1, 5)[:, None])
        sweep.compute()
        nb_full = sum(len(row) for row in sweep.get_violations())
        sweep.set_violation_increase_thresholds(**_all_kinds((1e-6, np.inf)))
        self.assertEqual(sweep.get_violation_increase_thresholds(), _all_kinds((1e-6, np.inf)))
        sweep.compute()
        nb_reduced = sum(len(row) for row in sweep.get_violations())
        self.assertGreater(nb_reduced, 0)
        self.assertLess(nb_reduced, nb_full)
        with self.assertRaises(RuntimeError):
            sweep.set_violation_increase_thresholds(flow_prop=0.1)


del _Base  # not a test by itself

if __name__ == "__main__":
    unittest.main()
