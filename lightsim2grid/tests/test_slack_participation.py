# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""How a unit takes part in balancing the active power (step 2a of the slack refactor): every
generator, storage unit, load and static generator carries ``can_join_slack``, one raw
``slack_weight`` and ``slack_status`` (held at an active limit, or not), each with its own
``LSGrid`` setter, kept by a copy, a pickle and the binary format."""

import copy
import os
import pickle
import tempfile
import unittest
import warnings

import numpy as np
import pandapower as pp
import pandapower.networks as pn

from lightsim2grid.algorithm import AlgorithmType, DistributedSlack
from lightsim2grid.lightsim2grid_cpp import LSGrid, SlackStatus
from lightsim2grid.network import init_from_pandapower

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
        self.assertEqual(gen.can_participate_slack_weight, 0.)   # what it shares with: nothing
        grid.set_gen_can_join_slack(gen.id, True)
        self.assertEqual(grid.get_generators()[gen.id].can_participate_slack_weight, 2.)
        grid.set_gen_can_join_slack(gen.id, False)
        self.assertEqual(grid.get_generators()[gen.id].slack_weight, 2.)

    def test_slack_unit_without_weight_refused_by_check_grid(self):
        grid = _grid()
        gen = next(el for el in grid.get_generators() if el.is_slack)
        grid.set_gen_slack_weight(gen.id, 0.)
        with self.assertRaises(RuntimeError):
            grid.check_grid()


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


class TestNoSolveReadsLoadsAndSgensYet(unittest.TestCase):
    """step 2a: loads and static generators carry the state, the Newton shares on them with
    step 2b only"""

    def test_same_solve(self):
        ref = _grid()
        V_ref = ref.ac_pf(_V0(ref), 30, 1e-10)
        self.assertGreater(V_ref.shape[0], 0)
        grid = _grid()
        for kind in ("load", "sgen"):
            getattr(grid, f"set_{kind}_can_join_slack")(0, True)
            getattr(grid, f"set_{kind}_slack_weight")(0, 3.)
        V = grid.ac_pf(_V0(grid), 30, 1e-10)
        np.testing.assert_allclose(V, V_ref, rtol=0., atol=1e-12)


class TestHeld(unittest.TestCase):

    def _grid_two_slacks(self):
        grid = _grid()
        grid.change_algorithm(AlgorithmType.NR_SparseLU)
        others = [el.id for el in grid.get_generators() if not el.is_slack and el.target_p_mw > 1.]
        grid.add_gen_slackbus(others[0], 1.)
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
        grid.set_gen_can_participate_slack([True] * nb_gen, np.full(nb_gen, 300.))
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
                grid.add_gen_slackbus(gen.id, 1.)
            V = grid.ac_pf(_V0(grid), 30, 1e-10)
            self.assertGreater(V.shape[0], 0)
            res[in_slack] = (abs(V[gen.bus_id]), grid.get_generators()[gen.id].target_vm_pu)
        # its bus is not held at the generator's set-point, in the slack or not
        for in_slack, (vm, target) in res.items():
            with self.subTest(in_slack=in_slack):
                self.assertGreater(abs(vm - target), 1e-4)


if __name__ == "__main__":
    unittest.main()
