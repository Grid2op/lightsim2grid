# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""How a unit takes part in balancing the active power (steps 2a and 2b of the slack refactor):
every generator, storage unit, load and static generator carries ``can_join_slack``, one raw
``slack_weight`` and ``slack_status`` (held at an active limit, or not), each with its own
``LSGrid`` setter, kept by a copy, a pickle and the binary format. A connected unit that can join,
with a positive weight and not held, takes its share in the Newton-Raphson solve, wherever it
sits and whatever its kind."""

import copy
import os
import pickle
import tempfile
import unittest
import warnings

import numpy as np
import pandapower as pp
import pandapower.networks as pn

from lightsim2grid.algorithm import AlgorithmType, DistributedSlack, ErrorType
from lightsim2grid.lightsim2grid_cpp import LSGrid, SlackStatus
from lightsim2grid.network import init_from_pandapower
from lightsim2grid.tests._slack_helpers import join_slack_gen, join_weight, leave_slack_gen, set_gens_can_join

try:
    from lightsim2grid.algorithm import NROuterDist_KLU  # noqa: F401
    OUTER_DIST = "NROuterDist_KLU"
except ImportError:
    OUTER_DIST = "NROuterDist_SparseLU"

# the four kinds of unit, by the prefix of their setters and the getter of their infos
KINDS = {"gen": "get_generators", "storage": "get_storages", "load": "get_loads", "sgen": "get_static_generators"}


def _grid():
    """case14 with a storage unit and a static generator"""
    net = pn.case14()
    pp.create_storage(net, bus=3, p_mw=-5., max_e_mwh=100., min_p_mw=-20., max_p_mw=20.)
    pp.create_sgen(net, bus=4, p_mw=8., q_mvar=0.)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        return init_from_pandapower(net)


def _state(el):
    return (el.can_join_slack, el.slack_weight, el.slack_status)


def _V0(grid):
    return np.ones(grid.total_bus(), dtype=complex)


class TestState(unittest.TestCase):

    def test_defaults(self):
        grid = _grid()
        for kind, getter in KINDS.items():
            for el in getattr(grid, getter)():
                with self.subTest(kind=kind, el=el.id):
                    self.assertEqual(el.slack_status, SlackStatus.NO_SHARE)
                    if kind in ("load", "sgen"):
                        self.assertEqual(_state(el), (False, 0., SlackStatus.NO_SHARE))
                    else:
                        # a slack unit can join, with its weight; the others cannot, with none
                        self.assertEqual(el.can_join_slack, el.is_slack)
                        self.assertEqual(el.slack_weight > 0., el.is_slack)

    def test_set_and_kept_by_copy_pickle_and_binary(self):
        grid = _grid()
        expected = {}
        for k, (kind, getter) in enumerate(KINDS.items()):
            el_id = len(getattr(grid, getter)()) - 1
            getattr(grid, f"set_{kind}_can_join_slack")(el_id, True)
            getattr(grid, f"set_{kind}_slack_weight")(el_id, 1.5 + k)
            getattr(grid, f"set_{kind}_slack_status")(el_id, SlackStatus.AT_LOWER_BOUND)
            expected[kind] = (el_id, (True, 1.5 + k, SlackStatus.AT_LOWER_BOUND))
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            grid.save_binary(path)
            others = {"grid": grid, "copy": grid.copy(), "deepcopy": copy.deepcopy(grid),
                      "pickle": pickle.loads(pickle.dumps(grid)), "binary": LSGrid.load_binary(path)}
            for how, other in others.items():
                for kind, (el_id, state) in expected.items():
                    with self.subTest(how=how, kind=kind):
                        self.assertEqual(_state(getattr(other, KINDS[kind])()[el_id]), state)

    def test_refused(self):
        grid = _grid()
        for kind, getter in KINDS.items():
            nb = len(getattr(grid, getter)())
            with self.subTest(kind=kind):
                for bad in (-1., np.nan, np.inf):
                    with self.assertRaises(RuntimeError):
                        getattr(grid, f"set_{kind}_slack_weight")(0, bad)
                for setter, value in (("can_join_slack", True), ("slack_weight", 1.),
                                      ("slack_status", SlackStatus.AT_UPPER_BOUND)):
                    for bad_id in (-1, nb):
                        with self.assertRaises(IndexError):
                            getattr(grid, f"set_{kind}_{setter}")(bad_id, value)

    def test_sharing_stored_as_not_held(self):
        # SHARING is a result: a solve's res_slack_status can be fed back as it is
        grid = _grid()
        grid.set_load_slack_status(0, SlackStatus.SHARING)
        self.assertEqual(grid.get_loads()[0].slack_status, SlackStatus.NO_SHARE)

    def test_weight_kept_where_it_cannot_join(self):
        grid = _grid()
        gen = next(el for el in grid.get_generators() if not el.is_slack)
        grid.set_gen_slack_weight(gen.id, 2.)
        gen = grid.get_generators()[gen.id]
        self.assertEqual(gen.slack_weight, 2.)
        self.assertFalse(gen.can_join_slack)
        self.assertEqual(join_weight(gen), 0.)   # what it shares with: nothing
        grid.set_gen_can_join_slack(gen.id, True)
        self.assertEqual(join_weight(grid.get_generators()[gen.id]), 2.)
        grid.set_gen_can_join_slack(gen.id, False)
        self.assertEqual(grid.get_generators()[gen.id].slack_weight, 2.)

    def test_slack_unit_without_weight_takes_no_share(self):
        """A weight of 0 is a valid input (check_grid accepts it): the unit takes no share, and
        with nothing else to take it the solve reports the mismatch."""
        grid = _grid()
        grid.change_algorithm(AlgorithmType.NR_SparseLU)
        gen = next(el for el in grid.get_generators() if el.is_slack)
        grid.set_gen_slack_weight(gen.id, 0.)
        grid.check_grid()
        gen = grid.get_generators()[gen.id]
        self.assertTrue(gen.can_join_slack)
        self.assertFalse(gen.is_slack)
        V = grid.ac_pf(_V0(grid), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_error(), ErrorType.ActivePowerUnbalanced)
        self.assertEqual(grid.get_generators()[gen.id].res_p_mw, gen.target_p_mw)
        self.assertGreater(abs(grid.get_active_power_mismatch()), 0.1)


class TestSetterDocs(unittest.TestCase):
    """PR #350 review: the docstrings of the twelve ``set_{kind}_{field}`` setters named their
    first parameter ``el_id``, while each setter takes it as ``gen_id``, ``storage_id``,
    ``load_id`` or ``sgen_id``: called with the keywords its docstring gives, a setter raised a
    TypeError. Each setter is called here with exactly those keywords."""

    VALUES = {"can_join_slack": True, "slack_weight": 1.5, "slack_status": SlackStatus.AT_LOWER_BOUND}

    @staticmethod
    def _documented_params(doc):
        """the names in the "Parameters" section of a numpydoc docstring"""
        lines = doc.splitlines()
        start = next(k for k, line in enumerate(lines) if line.strip() == "Parameters")
        indent = len(lines[start]) - len(lines[start].lstrip())
        names = []
        for line in lines[start + 2:]:
            if not line.strip():
                continue
            if len(line) - len(line.lstrip()) != indent:
                continue   # a description line
            name, sep, _ = line.strip().partition(":")
            if not sep:
                break      # the next section
            names.append(name.strip())
        return names

    def test_called_with_the_documented_keywords(self):
        for kind, getter in KINDS.items():
            for field, value in self.VALUES.items():
                with self.subTest(kind=kind, field=field):
                    grid = _grid()
                    setter = getattr(grid, f"set_{kind}_{field}")
                    names = self._documented_params(setter.__doc__)
                    self.assertEqual(len(names), 2)
                    setter(**{names[0]: 0, names[1]: value})
                    self.assertEqual(getattr(getattr(grid, getter)()[0], field), value)


class TestLoadsAndSgensJoin(unittest.TestCase):
    """Step 2b: a load or a static generator that can join takes its share as a generator does,
    by weight, and keeps its voltage role (a PQ bus). A load takes it in the load convention: it
    consumes less when the units must produce more."""

    LOAD, SGEN = 2, 0     # the load on bus 3 and the sgen on bus 4: no generator on either
    W_LOAD, W_SGEN = 3., 1.

    def setUp(self):
        grid = _grid()
        gen_buses = {gen.bus_id for gen in grid.get_generators()}
        self.assertNotIn(grid.get_loads()[self.LOAD].bus_id, gen_buses)
        self.assertNotIn(grid.get_static_generators()[self.SGEN].bus_id, gen_buses)

    def _grid(self, algo=AlgorithmType.NR_SparseLU):
        grid = _grid()
        grid.change_algorithm(algo)
        grid.set_load_can_join_slack(self.LOAD, True)
        grid.set_load_slack_weight(self.LOAD, self.W_LOAD)
        grid.set_sgen_can_join_slack(self.SGEN, True)
        grid.set_sgen_slack_weight(self.SGEN, self.W_SGEN)
        return grid

    def _shares(self, grid):
        """(each unit's share per unit of weight, generator convention) of the ext_grid, the
        load and the sgen, and the ext_grid's id"""
        ext = next(el for el in grid.get_generators() if el.is_slack)
        load = grid.get_loads()[self.LOAD]
        sgen = grid.get_static_generators()[self.SGEN]
        return ((ext.res_p_mw - ext.target_p_mw) / ext.slack_weight,
                -(load.res_p_mw - load.target_p_mw) / self.W_LOAD,
                (sgen.res_p_mw - sgen.target_p_mw) / self.W_SGEN), ext.id

    def test_shared_by_weight(self):
        grid = self._grid()
        V = grid.ac_pf(_V0(grid), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_error(), ErrorType.NoError)
        load = grid.get_loads()[self.LOAD]
        sgen = grid.get_static_generators()[self.SGEN]
        self.assertTrue(load.is_slack)
        self.assertTrue(sgen.is_slack)
        self.assertEqual(load.res_slack_status, SlackStatus.SHARING)
        self.assertEqual(sgen.res_slack_status, SlackStatus.SHARING)
        np.testing.assert_array_equal(grid.get_loads().get_res_slack_status()[self.LOAD], int(SlackStatus.SHARING))
        (ext, per_load, per_sgen), ext_id = self._shares(grid)
        self.assertGreater(abs(ext), 1e-2)
        self.assertAlmostEqual(per_load, ext, places=6)
        self.assertAlmostEqual(per_sgen, ext, places=6)
        # the balancing is what they took, all of it
        ext_w = grid.get_generators()[ext_id].slack_weight
        total = ext * (ext_w + self.W_LOAD + self.W_SGEN)
        self.assertAlmostEqual(grid.get_active_power_balancing(), total, places=5)
        self.assertEqual(grid.get_active_power_mismatch(), 0.)
        # their buses are in the slack ids, after the reference
        ids = list(grid.get_slack_ids())
        self.assertEqual(ids[0], grid.get_angle_ref_bus())
        self.assertIn(load.bus_id, ids)
        self.assertIn(sgen.bus_id, ids)

    def test_the_only_unit_that_joins(self):
        """A load alone takes the whole balancing; its bus stays PQ."""
        grid = _grid()
        grid.change_algorithm(AlgorithmType.NR_SparseLU)
        ext = next(el for el in grid.get_generators() if el.is_slack)
        leave_slack_gen(grid, ext.id)
        grid.set_load_can_join_slack(self.LOAD, True)
        grid.set_load_slack_weight(self.LOAD, 1.)
        V = grid.ac_pf(_V0(grid), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_error(), ErrorType.NoError)
        self.assertEqual(grid.get_active_power_mismatch(), 0.)
        load = grid.get_loads()[self.LOAD]
        self.assertAlmostEqual(load.target_p_mw - load.res_p_mw, grid.get_active_power_balancing(), places=6)
        self.assertEqual(grid.get_generators()[ext.id].res_p_mw, ext.target_p_mw)
        # the angle reference is not tied to the balancing: it stays on the ext_grid's bus,
        # which no unit balances any more
        ref = grid.get_angle_ref_bus()
        self.assertFalse(grid.get_angle_ref_bus_by_user())
        self.assertEqual(ref, ext.bus_id)
        self.assertEqual(np.angle(V[ref]), 0.)

    def test_nrsing_shares_on_the_reference_only(self):
        grid = self._grid(AlgorithmType.NRSing_SparseLU)
        V = grid.ac_pf(_V0(grid), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_error(), ErrorType.NoError)
        load = grid.get_loads()[self.LOAD]
        sgen = grid.get_static_generators()[self.SGEN]
        self.assertEqual(load.res_p_mw, load.target_p_mw)
        self.assertEqual(sgen.res_p_mw, sgen.target_p_mw)
        self.assertEqual(load.res_slack_status, SlackStatus.NO_SHARE)
        self.assertEqual(sgen.res_slack_status, SlackStatus.NO_SHARE)

    def test_fdpf_and_gauss_seidel_keep_its_bus_pq(self):
        """The fast-decoupled algorithms distribute as NR_* does, Gauss-Seidel puts the whole
        balancing on the reference as NRSing_* does; for all of them the load's bus keeps a
        free voltage magnitude (it used to be made PV with the other slack buses)."""
        for algo, same_as, max_it in ((AlgorithmType.FDPF_XB_SparseLU, AlgorithmType.NR_SparseLU, 100),
                                      (AlgorithmType.FDPF_BX_SparseLU, AlgorithmType.NR_SparseLU, 100),
                                      (AlgorithmType.GaussSeidel, AlgorithmType.NRSing_SparseLU, 10000)):
            with self.subTest(algo=algo):
                ref = self._grid(same_as)
                V_ref = ref.ac_pf(_V0(ref), 30, 1e-10)
                self.assertGreater(V_ref.shape[0], 0)
                grid = self._grid(algo)
                V = grid.ac_pf(_V0(grid), max_it, 1e-8)
                self.assertGreater(V.shape[0], 0)
                np.testing.assert_allclose(V, V_ref, rtol=0., atol=1e-6)
                load = grid.get_loads()[self.LOAD]
                self.assertGreater(abs(abs(V[load.bus_id]) - 1.), 1e-3)
                self.assertAlmostEqual(load.res_p_mw, ref.get_loads()[self.LOAD].res_p_mw, places=4)

    def test_dc(self):
        grid = self._grid()
        V = grid.dc_pf(_V0(grid), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        (ext, per_load, per_sgen), _ = self._shares(grid)
        self.assertGreater(abs(ext), 1e-2)
        self.assertAlmostEqual(per_load, ext, places=6)
        self.assertAlmostEqual(per_sgen, ext, places=6)

    def test_flags(self):
        """can_join is a pattern change, the weight a value change, for every kind of unit"""
        grid = self._grid()
        self.assertGreater(grid.ac_pf(_V0(grid), 30, 1e-10).shape[0], 0)
        for kind, el_id in (("load", self.LOAD), ("sgen", self.SGEN)):
            with self.subTest(kind=kind):
                getattr(grid, f"set_{kind}_slack_weight")(el_id, 2.)
                self.assertTrue(grid.get_ac_algo_controler().has_slack_weight_changed())
                self.assertFalse(grid.get_ac_algo_controler().has_slack_participate_changed())
                self.assertGreater(grid.ac_pf(_V0(grid), 30, 1e-10).shape[0], 0)
                getattr(grid, f"set_{kind}_can_join_slack")(el_id, False)
                self.assertTrue(grid.get_ac_algo_controler().has_slack_participate_changed())
                self.assertGreater(grid.ac_pf(_V0(grid), 30, 1e-10).shape[0], 0)
        # the same as a grid that never solved with them
        fresh = _grid()
        fresh.change_algorithm(AlgorithmType.NR_SparseLU)
        V_fresh = fresh.ac_pf(_V0(fresh), 30, 1e-10)
        np.testing.assert_allclose(grid.ac_pf(_V0(grid), 30, 1e-10), V_fresh, rtol=0., atol=1e-10)


class TestLoadsAndSgensJoinBatch(unittest.TestCase):
    """PR #351 (slack refactor, step 2b): a load or a static generator that can join shares in the
    Newton, batches included. A batch row tripping one (a ContingencyAnalysis contingency, a
    ScenarioSweep mask) left its share of the balancing on its base bus, where nothing took it:
    the row solved another grid than the one-off powerflow with that unit disconnected. A row
    tripping a generator of the slack had its weights re-derived without it; a load and a static
    generator now get the same."""

    LOAD, SGEN, GEN = TestLoadsAndSgensJoin.LOAD, TestLoadsAndSgensJoin.SGEN, 1
    W_LOAD, W_SGEN = TestLoadsAndSgensJoin.W_LOAD, TestLoadsAndSgensJoin.W_SGEN

    def _grid(self):
        return TestLoadsAndSgensJoin._grid(self)

    def _one_off(self, grid, kind, el_id):
        grid = grid.copy()
        {"load": grid.deactivate_load, "sgen": grid.deactivate_sgen, "gen": grid.deactivate_gen}[kind](el_id)
        V = grid.ac_pf(_V0(grid), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_error(), ErrorType.NoError)
        return V

    def test_contingency_analysis(self):
        from lightsim2grid.lightsim2grid_cpp import ContingencyAnalysisCPP
        grid = self._grid()
        for kind, el_id in (("gen", self.GEN), ("load", self.LOAD), ("sgen", self.SGEN)):
            with self.subTest(kind=kind):
                ca = ContingencyAnalysisCPP(grid)
                ca.change_algorithm(AlgorithmType.NR_SparseLU)
                if kind == "gen":
                    ca.add_contingency_gen([el_id])
                elif kind == "load":
                    ca.add_contingency_load([el_id])
                else:
                    ca.add_contingency([], [], [], [], [], [], [el_id])
                ca.compute(_V0(grid), 30, 1e-10)
                np.testing.assert_allclose(ca.get_voltages()[0], self._one_off(grid, kind, el_id),
                                           rtol=0., atol=1e-8)

    def test_scenario_sweep_masks(self):
        from lightsim2grid.lightsim2grid_cpp import ScenarioSweepCPP
        grid = self._grid()
        n_load, n_sgen = len(grid.get_loads()), len(grid.get_static_generators())
        load_off = np.zeros((3, n_load), dtype=bool)
        sgen_off = np.zeros((3, n_sgen), dtype=bool)
        load_off[1, self.LOAD] = True
        sgen_off[2, self.SGEN] = True
        sweep = ScenarioSweepCPP(grid)
        sweep.change_algorithm(AlgorithmType.NR_SparseLU)
        sweep.set_contingency_loads(load_off)
        sweep.set_contingency_sgens(sgen_off)
        sweep.compute(_V0(grid), 30, 1e-10)
        Vs = sweep.get_voltages()
        V_base = grid.copy().ac_pf(_V0(grid), 30, 1e-10)
        np.testing.assert_allclose(Vs[0], V_base, rtol=0., atol=1e-8)
        np.testing.assert_allclose(Vs[1], self._one_off(grid, "load", self.LOAD), rtol=0., atol=1e-8)
        np.testing.assert_allclose(Vs[2], self._one_off(grid, "sgen", self.SGEN), rtol=0., atol=1e-8)
        # the masks are injections, changed between two compute() of the same sweep
        sweep.set_contingency_loads(np.zeros((3, n_load), dtype=bool))
        sweep.set_contingency_sgens(np.zeros((3, n_sgen), dtype=bool))
        sweep.compute(_V0(grid), 30, 1e-10)
        for row in range(3):
            np.testing.assert_allclose(sweep.get_voltages()[row], V_base, rtol=0., atol=1e-8)


class TestHeld(unittest.TestCase):

    def _grid_two_slacks(self):
        grid = _grid()
        grid.change_algorithm(AlgorithmType.NR_SparseLU)
        others = [el.id for el in grid.get_generators() if not el.is_slack and el.target_p_mw > 1.]
        join_slack_gen(grid, others[0], 1.)
        return grid, others[0]

    def test_held_slack_unit_takes_no_share(self):
        grid, gen_id = self._grid_two_slacks()
        target = grid.get_generators()[gen_id].target_p_mw
        V = grid.ac_pf(_V0(grid), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        self.assertGreater(abs(grid.get_generators()[gen_id].res_p_mw - target), 1e-3)
        grid.set_gen_slack_status(gen_id, SlackStatus.AT_UPPER_BOUND)
        gen = grid.get_generators()[gen_id]
        self.assertFalse(gen.is_slack)
        self.assertTrue(gen.can_join_slack)
        V = grid.ac_pf(_V0(grid), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        self.assertAlmostEqual(grid.get_generators()[gen_id].res_p_mw, target, places=6)
        # released, it shares again
        grid.set_gen_slack_status(gen_id, SlackStatus.NO_SHARE)
        self.assertTrue(grid.get_generators()[gen_id].is_slack)

    def test_held_status_reported_without_a_distributed_slack_loop(self):
        """PR #353 review: an ``NROuterDist_*`` solve with no ``DistributedSlack`` loop shares on
        the reference bus alone, and reported every unit elsewhere as NO_SHARE -- the units the
        pre-pass holds at a bound included, which ``NR_*`` reports at that bound. A load or a
        static generator the pre-pass holds (step 3b), or a held generator, keeps its bound in
        ``res_slack_status``; the units that would have shared still read NO_SHARE."""
        statuses = {}
        for algo in ("NR_SparseLU", OUTER_DIST):
            grid = _grid()
            for el in grid.get_generators():
                grid.set_gen_can_join_slack(el.id, False)
            for el in grid.get_loads():
                grid.set_load_can_join_slack(el.id, True)
                grid.set_load_slack_weight(el.id, 1.)
            grid.set_sgen_can_join_slack(0, True)
            grid.set_sgen_slack_weight(0, 1.)
            grid.set_sgen_limits(0, 0., grid.get_static_generators()[0].target_p_mw + 1., -1e5, 1e5)
            small = min(grid.get_loads(), key=lambda el: el.target_p_mw)
            # more than the smallest load consumes per unit: it stops at 0 MW, the sgen at max_p
            grid.prebalance_active_power(len(grid.get_loads()) * (small.target_p_mw + 1.))
            # and a generator held at a bound by hand
            gen_id = next(el.id for el in grid.get_generators() if not el.is_slack)
            grid.set_gen_can_join_slack(gen_id, True)
            grid.set_gen_slack_weight(gen_id, 1.)
            grid.set_gen_slack_status(gen_id, SlackStatus.AT_LOWER_BOUND)
            held = {"load": (small.id, SlackStatus.AT_UPPER_BOUND), "sgen": (0, SlackStatus.AT_UPPER_BOUND),
                    "gen": (gen_id, SlackStatus.AT_LOWER_BOUND)}
            for kind, (el_id, status) in held.items():
                self.assertEqual(getattr(grid, KINDS[kind])()[el_id].slack_status, status)
            if algo.startswith("NROuter"):
                grid.change_algorithm(algo)
                grid.clear_outer_loops()
            else:
                grid.change_algorithm(getattr(AlgorithmType, algo))
            V = grid.ac_pf(_V0(grid), 30, 1e-8)
            self.assertGreater(V.shape[0], 0)
            statuses[algo] = {kind: getattr(grid, KINDS[kind])()[el_id].res_slack_status
                              for kind, (el_id, _) in held.items()}
            with self.subTest(algo=algo):
                for kind, (el_id, status) in held.items():
                    self.assertEqual(statuses[algo][kind], status, f"{kind} {el_id}")
                # a load that is not held took no share: the reference bus took it all
                if algo.startswith("NROuter"):
                    other = next(el for el in grid.get_loads() if el.id != small.id)
                    self.assertEqual(other.res_slack_status, SlackStatus.NO_SHARE)


class TestOuterLoopReservedBuses(unittest.TestCase):
    """PR #350 review: the DistributedSlack loop of an ``NROuterDist_*`` algorithm reserves, once
    per topology, a place in the Newton's share for the bus of each unit it may share on. It
    reserved the units that can join with a positive weight only, while a weight change is a
    value change that rebuilds nothing (the dev note's cache table): a unit that could join with
    a weight of 0, given a positive one after a solve, took no share in the Newton of the next
    solves, and the loop made up for it pass after pass. A unit that can join holds its place
    whatever its weight: the warm grid takes the passes a fresh one takes, to the same
    dispatch."""

    # case14's generator on bus 8 (7 here): off the slack bus, alone on its bus
    GEN_BUS = 7

    def _grid(self, weight):
        """case14, every generator sharing the slack within [0, 300] MW; the one on `GEN_BUS`
        (returned with the grid) can join with the weight `weight`"""
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(pn.case14())
        nb_gen = len(grid.get_generators())
        grid.set_gen_p_limits(np.zeros(nb_gen), np.full(nb_gen, 300.))
        set_gens_can_join(grid, [True] * nb_gen, np.full(nb_gen, 300.))
        gen_id = next(el.id for el in grid.get_generators() if el.bus_id == self.GEN_BUS)
        grid.set_gen_slack_weight(gen_id, weight)
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=1e-6, p_residue_eps_mw=1e-6))
        grid.change_algorithm(OUTER_DIST)
        return grid, gen_id

    @staticmethod
    def _solve(grid):
        V = grid.ac_pf(np.full(grid.total_bus(), 1.04 + 0j), 30, 1e-8)
        stats = grid.get_algo().get_outer_loop_stats()
        return V, [(d.loop, d.action, d.element_id) for d in stats.decisions]

    def test_weight_given_after_a_solve(self):
        warm, gen_id = self._grid(0.)
        self.assertTrue(warm.get_generators()[gen_id].can_join_slack)
        V, _ = self._solve(warm)
        self.assertGreater(V.size, 0)
        warm.set_gen_slack_weight(gen_id, 300.)
        V, decisions = self._solve(warm)
        self.assertGreater(V.size, 0)

        fresh, _ = self._grid(300.)
        V_fresh, decisions_fresh = self._solve(fresh)
        self.assertGreater(V_fresh.size, 0)
        self.assertEqual(decisions, decisions_fresh)
        np.testing.assert_allclose(warm.get_gen_res()[0], fresh.get_gen_res()[0], rtol=0., atol=1e-6)


class TestOuterLoopToleranceOnTheReference(unittest.TestCase):
    """PR #351 review: with ``NROuter_*``, the angle reference on a bus without a unit that can
    join takes what the units leave. A ``DistributedSlack`` loop accepts what is left there within
    its own tolerance (``slack_bus_p_max_mismatch_mw``, OpenLoadFlow's slackBusPMaxMismatch), and
    leaves an imbalance already within it where it is, sharing nothing. The solve was flagged
    ``ActivePowerUnbalanced`` against ``max_active_power_mismatch_mw`` (0 by default) unless the
    loop had shared on a unit: an imbalance a little below the loop's tolerance was flagged, a
    larger one, shared down to a residual below it, was not. Both are accepted now; without the
    loop, the threshold applies as before."""

    TOL_MW = 1.

    def _grid(self, extra_mw, with_loop=True):
        """case14 under ``NROuter_*``, every generator able to join, the angle reference on a bus
        without one; the ext_grid's generator given `extra_mw` more"""
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(pn.case14())
        grid.change_algorithm("NROuter_SparseLU")
        unit_buses = {el.bus_id for el in grid.get_generators()}
        grid.set_angle_ref_bus(next(b for b in range(grid.total_bus()) if b not in unit_buses))
        for el in grid.get_generators():
            grid.set_gen_can_join_slack(el.id, True)
        grid.clear_outer_loops()
        if with_loop:
            grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=self.TOL_MW))
        gen = next(el for el in grid.get_generators() if el.is_slack)
        grid.change_p_gen(gen.id, gen.target_p_mw + extra_mw)
        return grid

    @staticmethod
    def _solve(grid):
        V = grid.ac_pf(np.full(grid.total_bus(), 1.04 + 0j), 30, 1e-8)
        return V, grid.get_algo().get_error(), grid.get_active_power_mismatch()

    def _losses_mw(self):
        """what the units have to take on top of their targets: the losses"""
        grid = self._grid(0.)
        V, err, _ = self._solve(grid)
        self.assertGreater(V.size, 0)
        self.assertEqual(err, ErrorType.NoError)
        return grid.get_active_power_balancing()

    def test_within_the_loop_tolerance(self):
        losses = self._losses_mw()
        self.assertGreater(losses, 4. * self.TOL_MW)
        # an imbalance the loop shares: what it leaves on the reference is within its tolerance
        V, err, mismatch = self._solve(self._grid(losses - 4. * self.TOL_MW))
        self.assertGreater(V.size, 0)
        self.assertEqual(err, ErrorType.NoError)
        self.assertLessEqual(abs(mismatch), self.TOL_MW)
        # one within that tolerance from the start: the loop leaves it there, and accepts it
        for left in (0.5 * self.TOL_MW, -0.5 * self.TOL_MW):
            with self.subTest(left=left):
                V, err, mismatch = self._solve(self._grid(losses - left))
                self.assertGreater(V.size, 0)
                self.assertEqual(err, ErrorType.NoError)
                self.assertGreater(abs(mismatch), 0.1 * self.TOL_MW)   # reported all the same
                self.assertLessEqual(abs(mismatch), self.TOL_MW)

    def test_without_the_loop_the_threshold_applies(self):
        losses = self._losses_mw()
        V, err, mismatch = self._solve(self._grid(losses - 0.5 * self.TOL_MW, with_loop=False))
        self.assertGreater(V.size, 0)
        self.assertEqual(err, ErrorType.ActivePowerUnbalanced)
        self.assertGreater(abs(mismatch), 0.1 * self.TOL_MW)


class TestOuterLoopsAndLoadsThatJoin(unittest.TestCase):
    """Step 3b of the slack refactor (transient bug 6 in docs/dev_notes/slack_handling_refactor.md):
    the ``DistributedSlack`` loop of the ``NROuter*_*`` algorithms shares the balancing on every
    unit that can join, loads and static generators included. It shared on generators and storage
    units only: with loads (or static generators) alone able to join, both outer variants left the
    balancing on the reference and reported ``ActivePowerUnbalanced``, where ``NR_*`` shared it on
    those units. With no bound in the way, they now end where ``NR_*`` does: ``NROuterDist_*`` to
    the solver's tolerance, ``NROuter_*`` up to what its loop accepts on the reference."""

    # what the DistributedSlack loop accepts on the reference (slack_bus_p_max_mismatch_mw), MW
    _ACCEPTED_MW = 1.

    @staticmethod
    def _grid(algo, family):
        """case14 under `algo`, the units of `family` alone able to join -- the loads weighted by
        their consumption, so that none is pushed to 0 MW; three static generators added for
        "sgen", with room to take their share -- and the angle reference on a bus without one"""
        net = pn.case14()
        if family == "sgen":
            for bus in (4, 9, 13):
                pp.create_sgen(net, bus=bus, p_mw=10., q_mvar=0., min_p_mw=0., max_p_mw=500.)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        grid.change_algorithm(algo if algo.startswith("NROuter") else getattr(AlgorithmType, algo))
        for el in grid.get_generators():
            grid.set_gen_can_join_slack(el.id, False)
        units = list(getattr(grid, KINDS[family])())
        for el in units:
            getattr(grid, f"set_{family}_can_join_slack")(el.id, True)
            getattr(grid, f"set_{family}_slack_weight")(el.id, abs(el.target_p_mw) if family == "load" else 1.)
        unit_buses = {el.bus_id for el in units}
        grid.set_angle_ref_bus(next(b for b in range(grid.total_bus()) if b not in unit_buses))
        return grid

    @staticmethod
    def _solve(grid):
        V = grid.ac_pf(np.full(grid.total_bus(), 1.04 + 0j), 30, 1e-8)
        return V, grid.get_algo().get_error(), grid.get_active_power_mismatch()

    @staticmethod
    def _res_p(grid, family):
        return np.array([el.res_p_mw for el in getattr(grid, KINDS[family])()])

    @staticmethod
    def _unpublished_mw(grid):
        """what the published injections leave out: production - consumption - losses"""
        gen = sum(el.res_p_mw for el in grid.get_generators() if el.connected)
        gen += sum(el.res_p_mw for el in grid.get_static_generators() if el.connected)
        load = sum(el.res_p_mw for el in grid.get_loads() if el.connected)
        losses = sum(el.res_p1_mw + el.res_p2_mw for el in list(grid.get_lines()) + list(grid.get_trafos()))
        return load + losses - gen

    def _check_family(self, family):
        # NR_* shares on the units that can join, whatever their kind
        ref = self._grid("NR_SparseLU", family)
        V, err, _ = self._solve(ref)
        self.assertGreater(V.size, 0)
        self.assertEqual(err, ErrorType.NoError)
        p_nr = self._res_p(ref, family)
        targets = np.array([el.target_p_mw for el in getattr(ref, KINDS[family])()])
        self.assertTrue(np.all(np.abs(p_nr - targets) > 0.1))
        for algo, tol in (("NROuter_SparseLU", self._ACCEPTED_MW), ("NROuterDist_SparseLU", 1e-6)):
            with self.subTest(algo=algo):
                grid = self._grid(algo, family)
                V, err, mismatch = self._solve(grid)
                self.assertGreater(V.size, 0)
                self.assertEqual(err, ErrorType.NoError)
                # the reference keeps what the loop accepts at most, and the injections add up
                self.assertLessEqual(abs(mismatch), self._ACCEPTED_MW)
                self.assertAlmostEqual(mismatch, self._unpublished_mw(grid), places=6)
                np.testing.assert_allclose(self._res_p(grid, family), p_nr, rtol=0., atol=tol)
                for el in getattr(grid, KINDS[family])():
                    self.assertEqual(el.res_slack_status, SlackStatus.SHARING)

    def test_outer_loops_share_on_loads(self):
        self._check_family("load")

    def test_outer_loops_share_on_static_generators(self):
        self._check_family("sgen")

    def test_batch_row_shares_on_loads(self):
        """a ContingencyAnalysis row tripping a generator, under an outer variant: its
        DistributedSlack loop shares what the row loses on the loads, as a one-off solve of the
        tripped grid does"""
        from lightsim2grid.lightsim2grid_cpp import ContingencyAnalysisCPP
        for algo in ("NROuter_SparseLU", "NROuterDist_SparseLU"):
            for redistribute in (False, True):
                with self.subTest(algo=algo, prebalance_active_power=redistribute):
                    grid = self._grid(algo, "load")
                    gen_id = next(el.id for el in grid.get_generators() if el.bus_id == 1)
                    V0 = np.full(grid.total_bus(), 1.04 + 0j)
                    ca = ContingencyAnalysisCPP(grid)
                    ca.change_algorithm(algo)
                    ca.add_contingency_gen(gen_id)
                    ca.prebalance_active_power = redistribute
                    ca.compute(V0, 30, 1e-8)
                    self.assertTrue(ca.converged_mask()[0])
                    ref = grid.copy()
                    ref.deactivate_gen(gen_id)
                    V_ref, err, _ = self._solve(ref)
                    self.assertEqual(err, ErrorType.NoError)
                    V = ca.get_voltages()[0]
                    # NROuter_*: each solve leaves up to what its loop accepts on the reference
                    atol = 1e-6 if algo == "NROuterDist_SparseLU" else 1e-3
                    np.testing.assert_allclose(np.abs(V), np.abs(V_ref), rtol=0., atol=atol)
                    np.testing.assert_allclose(np.angle(V) - np.angle(V[0]), np.angle(V_ref) - np.angle(V_ref[0]),
                                               rtol=0., atol=atol)


class TestPseudoOff(unittest.TestCase):
    """a generator at 0 MW is pseudo-off (turnedoff_no_pv: it holds no voltage) whatever its
    part in the slack"""

    def test_slack_unit_at_0_mw(self):
        res = {}
        for in_slack in (False, True):
            grid = _grid()
            gen = next(el for el in grid.get_generators() if not el.is_slack and el.voltage_regulator_on
                       and el.target_p_mw > 1.)
            others_on_bus = [el.id for el in grid.get_generators() if el.bus_id == gen.bus_id and el.id != gen.id]
            self.assertEqual(others_on_bus, [])
            grid.turnedoff_no_pv()
            grid.change_p_gen(gen.id, 0.)
            if in_slack:
                join_slack_gen(grid, gen.id, 1.)
            V = grid.ac_pf(_V0(grid), 30, 1e-10)
            self.assertGreater(V.shape[0], 0)
            res[in_slack] = (abs(V[gen.bus_id]), grid.get_generators()[gen.id].target_vm_pu)
        # its bus is not held at the generator's set-point, in the slack or not
        for in_slack, (vm, target) in res.items():
            with self.subTest(in_slack=in_slack):
                self.assertGreater(abs(vm - target), 1e-4)


if __name__ == "__main__":
    unittest.main()
