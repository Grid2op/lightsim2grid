# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Distributed slack across the boundary of ``consider_only_main_component``.

When islanding strands a generator of the distributed slack, ``consider_only_main_component``
deactivates it. Its (now disconnected) bus used to be listed as a slack bus, and the next
``ac_pf`` threw "One of the slack bus is disconnected". A disconnected slack unit now takes no
share, as in OpenLoadFlow, which only distributes the slack on the main component, and it
stays in the slack: reconnecting it gives it its share back.

With ``prebalance_active_power=True`` (the default) it also shares the power the islanding took
out on the remaining slack units as OpenLoadFlow's ``DistributedSlack`` outer loop does,
with their ``[min_p, max_p]`` bounds and without crossing 0 MW
(``prebalance_active_power``): the tests below check it against a plain Python
re-implementation of that loop.
"""

import unittest
import warnings
import numpy as np
import pandapower as pp
import pandapower.networks as pn

from lightsim2grid.lightsim2grid_cpp import SlackStatus
from lightsim2grid.algorithm import ErrorType
from lightsim2grid.tests._slack_helpers import forget_user_angle_ref_bus, join_slack_gen, join_slack_storage, join_weight, leave_slack_gen, set_gens_can_join, user_angle_ref_bus

with warnings.catch_warnings():
    warnings.filterwarnings("ignore")
    from lightsim2grid.gridmodel import init_from_pandapower

# bus 7 of case14 is a leaf (degree 1) with a generator (synchronous condenser) on it
_LEAF_BUS = 7
_LEAF_P_MW = 40.


def olf_distribute(injection, weight, min_p, max_p, mismatch, eps=1e-6):
    """OpenLoadFlow's GenerationActivePowerDistributionStep, in plain Python.
    Returns (new injections, saturated flags, remaining)."""
    new = np.array(injection, dtype=float)
    active = np.ones(new.shape[0], dtype=bool)
    sat = np.zeros(new.shape[0], dtype=bool)
    lo = np.where(np.isfinite(min_p), min_p, -np.inf)
    hi = np.where(np.isfinite(max_p), max_p, np.inf)
    # "we don't want to change the generation sign": 0 is a bound on the other side
    lo = np.where(new < 0., lo, np.maximum(lo, 0.))
    hi = np.where(new < 0., np.minimum(hi, 0.), hi)
    remaining = float(mismatch)
    while active.any() and abs(remaining) > eps:
        factor_sum = weight[active].sum()
        done = 0.
        for k in np.flatnonzero(active):
            cand = new[k] + remaining * weight[k] / factor_sum
            if remaining > 0. and cand >= hi[k]:
                cand = max(hi[k], new[k])
                active[k] = False
                sat[k] = True
            elif remaining < 0. and cand <= lo[k]:
                cand = min(lo[k], new[k])
                active[k] = False
                sat[k] = True
            done += cand - new[k]
            new[k] = cand
        remaining -= done
    if not active.any():
        sat[:] = False
    return new, sat, remaining


class TestMainComponentSlack(unittest.TestCase):
    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.net = pn.case14()
            self.model = init_from_pandapower(self.net)
        # distributed slack on every generator
        for gen in self.model.get_generators():
            join_slack_gen(self.model, gen.id, 1.)
        self.leaf_gen = [gen.id for gen in self.model.get_generators() if gen.bus_id == _LEAF_BUS]
        assert len(self.leaf_gen) == 1
        self.n_gen = len(self.model.get_generators())

    def _isolate_leaf(self):
        for line in self.model.get_lines():
            if _LEAF_BUS in (line.bus1_id, line.bus2_id):
                self.model.deactivate_powerline(line.id)
        for trafo in self.model.get_trafos():
            if _LEAF_BUS in (trafo.bus1_id, trafo.bus2_id):
                self.model.deactivate_trafo(trafo.id)

    def _ac_pf(self):
        return self.model.ac_pf(np.ones(self.net.bus.shape[0], dtype=np.complex128), 30, 1e-10)

    def _targets(self):
        return np.array([gen.target_p_mw for gen in self.model.get_generators()])

    def _slack_flags(self):
        return np.array([gen.is_slack for gen in self.model.get_generators()])

    def _give_leaf_power(self):
        """the leaf generator is a synchronous condenser (P = 0): give it some power, so
        that islanding it loses something"""
        self.model.change_p_gen(self.leaf_gen[0], _LEAF_P_MW)

    def test_stranded_gen_takes_no_share(self):
        gens = self.model.get_generators()
        assert gens[self.leaf_gen[0]].is_slack
        nb_slack = sum(gen.is_slack for gen in gens)
        self._isolate_leaf()
        self.model.consider_only_main_component()
        gens = self.model.get_generators()
        self.assertFalse(gens[self.leaf_gen[0]].connected)
        self.assertTrue(gens[self.leaf_gen[0]].is_slack, "the stranded generator stays in the slack")
        self.assertEqual(sum(gen.is_slack for gen in gens), nb_slack)
        V = self._ac_pf()
        self.assertGreater(V.shape[0], 0, "ac_pf diverged after islanding a slack generator")
        self.assertEqual(self.model.get_generators()[self.leaf_gen[0]].res_p_mw, 0.)

    def test_only_slack_stranded_keeps_the_largest_component(self):
        # the leaf generator is the only slack: islanding it must not keep the leaf alone
        for gen in self.model.get_generators():
            if gen.id != self.leaf_gen[0]:
                leave_slack_gen(self.model, gen.id)
        self.model.adopt_angle_ref_bus(_LEAF_BUS)   # the angle reference on its bus, the rule's
        self._isolate_leaf()
        report = self.model.consider_only_main_component(False)
        gens = self.model.get_generators()
        self.assertFalse(gens[self.leaf_gen[0]].connected)
        self.assertEqual(sum(gen.connected for gen in gens), self.n_gen - 1)
        # no unit of the main component is made to join the slack: the angle reference moves
        # there by the rule, and the report says so
        self.assertEqual(sum(gen.is_slack for gen in gens if gen.connected), 0)
        self.assertTrue(report.angle_ref_moved)
        self.assertEqual(report.angle_ref_bus, self.model.get_angle_ref_bus())
        self.assertFalse(self.model.get_angle_ref_bus_by_user())
        self.assertEqual(report.angle_ref_bus, self.model.copy().choose_angle_ref_bus())
        V = self._ac_pf()
        self.assertGreater(V.shape[0], 0)
        # nothing takes the balancing: the solve converges and reports it
        self.assertEqual(self.model.get_algo().get_error(), ErrorType.ActivePowerUnbalanced)
        self.assertGreater(abs(self.model.get_active_power_mismatch()), 1.)
        self.assertEqual(int(self.model.get_slack_ids()[0]), report.angle_ref_bus)
        # every bus but the leaf solved
        to_solver = np.asarray(self.model.id_me_to_ac_solver())
        self.assertLess(to_solver[_LEAF_BUS], 0)
        self.assertEqual(int((to_solver >= 0).sum()), self.net.bus.shape[0] - 1)

    def test_stranded_forced_reference_is_cleared(self):
        self.model.set_angle_ref_bus(_LEAF_BUS)
        self._isolate_leaf()
        report = self.model.consider_only_main_component()
        self.assertEqual(user_angle_ref_bus(self.model), -1)
        # the grid's rule picks the reference in the main component: the report says which
        self.assertTrue(report.angle_ref_moved)
        self.assertNotEqual(report.angle_ref_bus, _LEAF_BUS)
        V = self._ac_pf()
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(int(self.model.get_slack_ids()[0]), report.angle_ref_bus)

    def test_half_open_branch_of_the_main_component_stays(self):
        """PR #370: an open end holds no bus. The one it last had can be outside the main component
        without the branch being cut off: it stays connected at its other end, in the main one."""
        self.model.set_synch_status_both_side(False)
        nb_checked = 0
        for els, off_1, off_2 in ((self.model.get_lines, self.model.deactivate_powerline_side1, self.model.deactivate_powerline_side2),
                                  (self.model.get_trafos, self.model.deactivate_trafo_side1, self.model.deactivate_trafo_side2)):
            for el in els():
                if _LEAF_BUS not in (el.bus1_id, el.bus2_id):
                    continue
                leaf_is_1 = el.bus1_id == _LEAF_BUS
                (off_1 if leaf_is_1 else off_2)(el.id)
                self.model.consider_only_main_component(False)
                el = els()[el.id]
                self.assertTrue(el.connected_global)
                self.assertEqual((el.connected1, el.connected2), (not leaf_is_1, leaf_is_1))
                nb_checked += 1
        self.assertEqual(nb_checked, 1)
        self.assertFalse(self.model.get_generators()[self.leaf_gen[0]].connected)
        self.assertGreater(self._ac_pf().shape[0], 0)

    def test_reference_out_of_range_is_refused(self):
        # consider_only_main_component indexes its per-bus flags with the reference: an id
        # past the last bus must be refused when it is set, not read out of bounds there
        nb_bus = self.model.total_bus()
        for bad in (nb_bus, nb_bus + 10_000, -2):
            with self.assertRaises(RuntimeError):
                self.model.set_angle_ref_bus(bad)
            self.assertEqual(user_angle_ref_bus(self.model), -1)
        self.model.set_angle_ref_bus(nb_bus - 1)
        forget_user_angle_ref_bus(self.model)
        self.assertEqual(user_angle_ref_bus(self.model), -1)

    def test_nothing_stranded_unchanged(self):
        self.model.set_angle_ref_bus(_LEAF_BUS)
        nb_slack = sum(gen.is_slack for gen in self.model.get_generators())
        targets = self._targets()
        report = self.model.consider_only_main_component()
        self.assertEqual(sum(gen.is_slack for gen in self.model.get_generators()), nb_slack)
        self.assertEqual(user_angle_ref_bus(self.model), _LEAF_BUS)
        self.assertEqual(report.angle_ref_bus, _LEAF_BUS)
        self.assertFalse(report.angle_ref_moved)
        # nothing lost: nothing redistributed
        self.assertEqual(report.mismatch_mw, 0.)
        self.assertEqual(report.nb_rounds, 0)
        np.testing.assert_array_equal(self._targets(), targets)

    # ---- redistribution of the lost power ----------------------------------------
    def test_redistribute_sum(self):
        self._give_leaf_power()
        targets = self._targets()
        self._isolate_leaf()
        report = self.model.consider_only_main_component(True)
        self.assertAlmostEqual(report.mismatch_mw, _LEAF_P_MW, places=9)
        self.assertEqual(report.nb_participants, self.n_gen - 1)
        self.assertEqual(report.nb_saturated, 0)
        self.assertEqual(report.nb_rounds, 1)
        self.assertFalse(report.all_saturated)
        new = self._targets()
        others = np.arange(self.n_gen) != self.leaf_gen[0]
        # the lost 40 MW are on the other generators, by weight (all equal here)
        self.assertAlmostEqual(new[others].sum(), targets[others].sum() + _LEAF_P_MW, places=9)
        np.testing.assert_allclose(new[others] - targets[others], _LEAF_P_MW / (self.n_gen - 1))
        # the stranded generator is out: its target is not touched
        self.assertEqual(new[self.leaf_gen[0]], targets[self.leaf_gen[0]])
        # ... and nobody left the slack
        self.assertEqual(self._slack_flags()[others].sum(), self.n_gen - 1)
        V = self._ac_pf()
        self.assertGreater(V.shape[0], 0)

    def test_redistribute_false_is_old_behaviour(self):
        self._give_leaf_power()
        targets = self._targets()
        self._isolate_leaf()
        report = self.model.consider_only_main_component(False)
        # the loss is still reported, nothing is moved
        self.assertAlmostEqual(report.mismatch_mw, _LEAF_P_MW, places=9)
        self.assertEqual(report.nb_rounds, 0)
        np.testing.assert_array_equal(self._targets(), targets)
        V = self._ac_pf()
        self.assertGreater(V.shape[0], 0)

    def test_saturation(self):
        self._give_leaf_power()
        targets = self._targets()
        others = np.flatnonzero(np.arange(self.n_gen) != self.leaf_gen[0])
        # two of the remaining units can only take 3 MW (instead of their 10 MW share)
        max_p = np.full(self.n_gen, np.inf)
        min_p = np.full(self.n_gen, -np.inf)
        clamped = others[:2]
        max_p[clamped] = targets[clamped] + 3.
        self.model.set_gen_p_limits(min_p, max_p)
        self._isolate_leaf()
        report = self.model.consider_only_main_component(True)
        self.assertEqual(report.nb_saturated, 2)
        self.assertFalse(report.all_saturated)
        self.assertGreaterEqual(report.nb_rounds, 2)
        self.assertAlmostEqual(report.not_distributed_mw, 0., places=9)
        new = self._targets()
        flags = self._slack_flags()
        for g in clamped:
            self.assertAlmostEqual(new[g], max_p[g], places=9)
            self.assertFalse(flags[g], "a saturated unit leaves the distributed slack")
        free = [g for g in others if g not in clamped]
        for g in free:
            self.assertAlmostEqual(new[g] - targets[g], (_LEAF_P_MW - 6.) / len(free), places=9)
            self.assertTrue(flags[g])
        self.assertAlmostEqual(new[others].sum(), targets[others].sum() + _LEAF_P_MW, places=9)
        # the plain Python OLF loop says the same
        exp, sat, remaining = olf_distribute(targets[others], np.ones(others.size),
                                             min_p[others], max_p[others], _LEAF_P_MW)
        np.testing.assert_allclose(new[others], exp, atol=1e-9)
        V = self._ac_pf()
        self.assertGreater(V.shape[0], 0)
        # a saturated unit produces its clamped target and takes no share of the losses
        res_p = np.array([gen.res_p_mw for gen in self.model.get_generators()])
        for g in clamped:
            self.assertAlmostEqual(res_p[g], max_p[g], places=6)

    def test_large_limits_equal_no_limits(self):
        self._give_leaf_power()
        self._isolate_leaf()
        # (on a copy: limits far away)
        with_limits = self.model.copy()
        with_limits.set_gen_p_limits(np.full(self.n_gen, -1e4), np.full(self.n_gen, 1e4))
        rep_a = self.model.consider_only_main_component(True)
        rep_b = with_limits.consider_only_main_component(True)
        self.assertEqual(rep_b.nb_saturated, 0)
        self.assertEqual(rep_a.nb_saturated, 0)
        np.testing.assert_allclose(np.array([g.target_p_mw for g in with_limits.get_generators()]),
                                   self._targets(), atol=1e-12)

    def test_all_saturated_keeps_slack(self):
        self._give_leaf_power()
        targets = self._targets()
        others = np.flatnonzero(np.arange(self.n_gen) != self.leaf_gen[0])
        max_p = targets + 1.  # nobody can take more than 1 MW
        self.model.set_gen_p_limits(np.full(self.n_gen, -np.inf), max_p)
        self._isolate_leaf()
        report = self.model.consider_only_main_component(True)
        self.assertTrue(report.all_saturated)
        self.assertEqual(report.nb_saturated, others.size)
        self.assertAlmostEqual(report.not_distributed_mw, _LEAF_P_MW - others.size, places=9)
        new = self._targets()
        np.testing.assert_allclose(new[others], max_p[others], atol=1e-12)
        # every unit is at its bound: they all stay in the slack, the powerflow still has one
        self.assertEqual(self._slack_flags()[others].sum(), others.size)
        V = self._ac_pf()
        self.assertGreater(V.shape[0], 0)

    def test_stranded_slack_bus_not_reference_keeps_reference(self):
        # the leaf is a slack bus but not the reference: islanding it leaves the reference where it was
        assert self._ac_pf().shape[0] > 0
        ref = int(self.model.get_slack_ids()[0])
        assert ref != _LEAF_BUS
        self._isolate_leaf()
        report = self.model.consider_only_main_component()
        self.assertEqual(report.angle_ref_bus, ref)
        self.assertFalse(report.angle_ref_moved)

    def test_prebalance_active_power_standalone(self):
        # no islanding at all: share 30 MW then -25 MW on the slack units, with limits
        targets = self._targets()
        rng = np.random.default_rng(0)
        weights = rng.uniform(0.5, 2., self.n_gen)
        for g in range(self.n_gen):
            leave_slack_gen(self.model, g)
            join_slack_gen(self.model, g, float(weights[g]))
        max_p = targets + rng.uniform(2., 12., self.n_gen)
        min_p = targets - rng.uniform(2., 12., self.n_gen)
        max_p[1] = np.nan  # unbounded above
        # 30 MW over weights in [0.5, 2]: a share is at least 2 MW, so these two saturate
        max_p[0] = targets[0] + 1.
        max_p[2] = targets[2] + 1.5
        self.model.set_gen_p_limits(min_p, max_p)

        report = self.model.prebalance_active_power(30.)
        exp, sat, remaining = olf_distribute(targets, weights, min_p, max_p, 30.)
        self.assertAlmostEqual(report.mismatch_mw, 30.)
        self.assertEqual(report.nb_participants, self.n_gen)
        self.assertEqual(report.nb_saturated, int(sat.sum()))
        self.assertAlmostEqual(report.not_distributed_mw, remaining, places=9)
        np.testing.assert_allclose(self._targets(), exp, atol=1e-9)
        np.testing.assert_array_equal(self._slack_flags(), ~sat)
        self.assertGreater(int(sat.sum()), 0, "this test wants at least one saturation")

        # second call, the other way: the saturated units are out of the slack, but they
        # can still join the slack (can_join_slack): the pre-pass moves them down, away
        # from their max_p, as OLF lets a capped unit take a share of a mismatch of the
        # other sign. Its own moves do not bring them back into the slack.
        still_in = ~sat
        targets2 = self._targets()
        report2 = self.model.prebalance_active_power(-25.)
        exp2, sat2, remaining2 = olf_distribute(targets2, weights, min_p, max_p, -25.)
        self.assertEqual(report2.nb_participants, self.n_gen)
        np.testing.assert_allclose(self._targets(), exp2, atol=1e-9)
        np.testing.assert_array_equal(self._slack_flags(), still_in & ~sat2)
        self.assertAlmostEqual(report2.not_distributed_mw, remaining2, places=9)
        V = self._ac_pf()
        self.assertGreater(V.shape[0], 0)

    def test_zero_crossing_generator(self):
        # a generator with min_p < 0 < max_p (a pumped-storage machine, say) injecting a little:
        # a negative mismatch stops it at 0 MW, not at its min_p
        targets = self._targets()
        small = int(np.argmin(np.where(targets > 0., targets, np.inf)))  # the smallest producer
        self.assertGreater(targets[small], 0.)
        min_p = np.full(self.n_gen, -np.inf)
        max_p = np.full(self.n_gen, np.inf)
        min_p[small] = -100.
        max_p[small] = 100.
        self.model.set_gen_p_limits(min_p, max_p)
        mismatch = -(targets[small] * self.n_gen + 10.)  # its equal share would take it below 0
        report = self.model.prebalance_active_power(mismatch)
        new = self._targets()
        self.assertAlmostEqual(new[small], 0., places=9)
        self.assertFalse(self._slack_flags()[small], "stopped at 0 MW, the unit leaves the slack")
        exp, sat, remaining = olf_distribute(targets, np.ones(self.n_gen), min_p, max_p, mismatch)
        self.assertTrue(sat[small])
        # (the synchronous condensers, at 0 MW already, take no share of a negative mismatch)
        self.assertEqual(report.nb_saturated, int(sat.sum()))
        np.testing.assert_allclose(new, exp, atol=1e-9)
        self.assertAlmostEqual(new.sum(), targets.sum() + mismatch, places=9)

    def test_zero_crossing_storage(self):
        # a storage unit whose range straddles 0: discharging, a negative mismatch stops it at
        # 0 MW; charging, a positive one does. Its [min_p, max_p] alone would let it through.
        for p_mw, mismatch in [(-5., -40.), (5., 40.)]:  # pandapower: p_mw > 0 is charging
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                net = pn.case14()
                pp.create_storage(net, bus=3, p_mw=p_mw, max_e_mwh=100., min_p_mw=-20., max_p_mw=20.)
                model = init_from_pandapower(net)
            if len(model.get_storages()) == 0:
                self.skipTest("this pandapower converter has no storage unit")
            for gen in model.get_generators():
                join_slack_gen(model, gen.id, 1.)
            join_slack_storage(model, 0, 1.)
            n_gen = len(model.get_generators())
            model.set_gen_p_limits(np.full(n_gen, -1e4), np.full(n_gen, 1e4))
            model.set_storage_p_limits(np.array([-20.]), np.array([20.]))
            gen_targets = np.array([g.target_p_mw for g in model.get_generators()])
            inj_sto = -model.get_storages()[0].target_p_mw  # generator convention
            report = model.prebalance_active_power(mismatch)
            sto = model.get_storages()[0]
            self.assertAlmostEqual(sto.target_p_mw, 0., places=9, msg=f"storage at {p_mw} MW, mismatch {mismatch}")
            self.assertFalse(sto.is_slack)
            exp, sat, remaining = olf_distribute(np.concatenate((gen_targets, [inj_sto])), np.ones(n_gen + 1),
                                                 np.concatenate((np.full(n_gen, -1e4), [-20.])),
                                                 np.concatenate((np.full(n_gen, 1e4), [20.])), mismatch)
            self.assertTrue(sat[-1])
            self.assertEqual(report.nb_saturated, int(sat.sum()))
            np.testing.assert_allclose(np.array([g.target_p_mw for g in model.get_generators()]),
                                       exp[:n_gen], atol=1e-9)
            V = model.ac_pf(np.ones(net.bus.shape[0], dtype=np.complex128), 30, 1e-10)
            self.assertGreater(V.shape[0], 0)

    def test_prebalance_active_power_with_storage(self):
        # a battery takes part in the slack like a generator, in generator convention:
        # its target_p is in load convention, its limits in generator convention
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            net = pn.case14()
            pp.create_storage(net, bus=3, p_mw=-5., max_e_mwh=100., min_p_mw=-20., max_p_mw=20.)
            model = init_from_pandapower(net)
        if len(model.get_storages()) == 0:
            self.skipTest("this pandapower converter has no storage unit")
        for gen in model.get_generators():
            join_slack_gen(model, gen.id, 1.)
        join_slack_storage(model, 0, 1.)
        n_gen = len(model.get_generators())
        sto = model.get_storages()[0]
        inj_sto = -sto.target_p_mw  # 5 MW injected
        # generator limits: huge; the battery cannot inject more than 8 MW
        model.set_gen_p_limits(np.full(n_gen, -1e4), np.full(n_gen, 1e4))
        model.set_storage_p_limits(np.array([-20.]), np.array([8.]))
        gen_targets = np.array([g.target_p_mw for g in model.get_generators()])

        report = model.prebalance_active_power(50.)
        inj = np.concatenate((gen_targets, [inj_sto]))
        exp, sat, remaining = olf_distribute(inj, np.ones(n_gen + 1),
                                             np.concatenate((np.full(n_gen, -1e4), [-20.])),
                                             np.concatenate((np.full(n_gen, 1e4), [8.])), 50.)
        self.assertTrue(sat[-1], "the battery must saturate at 8 MW")
        self.assertEqual(report.nb_participants, n_gen + 1)
        self.assertEqual(report.nb_saturated, 1)
        np.testing.assert_allclose(np.array([g.target_p_mw for g in model.get_generators()]),
                                   exp[:n_gen], atol=1e-9)
        sto = model.get_storages()[0]
        self.assertAlmostEqual(-sto.target_p_mw, 8., places=9)  # load convention in the model
        self.assertFalse(sto.is_slack)
        V = model.ac_pf(np.ones(net.bus.shape[0], dtype=np.complex128), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)


class TestMainComponentWithoutUnit(unittest.TestCase):
    """The main component is the largest one, slack or not, and the angle reference needs no
    unit: consider_only_main_component keeps it even when it holds no generator nor storage
    unit, and moves the reference there by the rule. Nothing there holds a voltage: the solve
    fails."""

    def setUp(self):
        # buses 0-1 (the slack, a load) and 2-3-4-5 (loads only), joined by the line 1-2
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            net = pp.create_empty_network()
            buses = [pp.create_bus(net, vn_kv=138.) for _ in range(6)]
            pp.create_ext_grid(net, buses[0], vm_pu=1.02)
            for b, p in zip(buses[1:], (20., 15., 10., 8., 5.)):
                pp.create_load(net, b, p_mw=p, q_mvar=0.2 * p)
            for b1, b2 in ((0, 1), (2, 3), (3, 4), (4, 5), (1, 2)):
                pp.create_line_from_parameters(net, buses[b1], buses[b2], length_km=1.,
                                               r_ohm_per_km=1., x_ohm_per_km=10.,
                                               c_nf_per_km=0., max_i_ka=1.)
            self.net = net
            self.model = init_from_pandapower(net)
        self.tie = [line.id for line in self.model.get_lines()
                    if {line.bus1_id, line.bus2_id} == {1, 2}]
        assert len(self.tie) == 1

    def _snapshot(self):
        m = self.model
        return ([g.connected for g in m.get_generators()], [g.is_slack for g in m.get_generators()],
                [ld.connected for ld in m.get_loads()], [(li.connected1, li.connected2) for li in m.get_lines()],
                user_angle_ref_bus(m))

    def test_kept_without_any_unit(self):
        self.model.deactivate_powerline(self.tie[0])
        report = self.model.consider_only_main_component(False)
        self.assertTrue(report.angle_ref_moved)
        # every bus is at the same voltage level: the most meshed of the main component (bus 3
        # and bus 4 have two lines each), then the lowest id
        self.assertEqual(self.model.get_angle_ref_bus(), 3)
        self.assertEqual(report.angle_ref_bus, 3)
        self.assertFalse(self.model.get_angle_ref_bus_by_user())
        self.assertFalse(self.model.get_generators()[0].connected)
        self.assertEqual([ld.connected for ld in self.model.get_loads()], [False, True, True, True, True])
        V = self.model.ac_pf(np.ones(self.net.bus.shape[0], dtype=np.complex128), 30, 1e-10)
        self.assertEqual(V.shape[0], 0)


class TestSlackRejoin(unittest.TestCase):
    """The slack a grid solves with must not drift away from the one it was given. A slack
    unit stranded by ``consider_only_main_component`` stays in the slack and takes its share
    again once reconnected (what the grid2op backend does every step). A unit held at one of
    its active limits (``slack_status``) is released when its set-point moves strictly
    inside its range: a slack unit is then back in the slack; a unit that can only join
    stays out of it (moving a set-point never tags a unit)."""
    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.net = pn.case14()
            self.model = init_from_pandapower(self.net)
        for gen in self.model.get_generators():
            join_slack_gen(self.model, gen.id, 1.)
        gens = self.model.get_generators()
        self.leaf_gen = [gen.id for gen in gens if gen.bus_id == _LEAF_BUS][0]
        # a generator in the main component, producing something
        self.other = [gen.id for gen in gens if gen.id != self.leaf_gen and gen.target_p_mw > 1.][0]
        self.n_gen = len(gens)
        # read once: a disconnected branch no longer reports its buses
        self.leaf_lines = [line.id for line in self.model.get_lines() if _LEAF_BUS in (line.bus1_id, line.bus2_id)]
        self.leaf_trafos = [trafo.id for trafo in self.model.get_trafos() if _LEAF_BUS in (trafo.bus1_id, trafo.bus2_id)]

    def _leaf_branches(self, action):
        for line_id in self.leaf_lines:
            getattr(self.model, f"{action}_powerline")(line_id)
        for trafo_id in self.leaf_trafos:
            getattr(self.model, f"{action}_trafo")(trafo_id)

    def _gen(self, gen_id):
        return self.model.get_generators()[gen_id]

    def _ac_pf(self):
        V = self.model.ac_pf(np.ones(self.net.bus.shape[0], dtype=np.complex128), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)

    def test_every_slack_unit_can_participate(self):
        for gen in self.model.get_generators():
            self.assertTrue(join_weight(gen) > 0.)
            self.assertEqual(join_weight(gen), 1.)

    def test_stranded_unit_takes_its_share_again_when_reconnected(self):
        # the leaf generator sits at 0 MW, on its min_p: stranded, it must come back as it
        # was (in the slack), not be judged by that limit as a unit the bake capped
        self._leaf_branches("deactivate")
        self.model.consider_only_main_component(False)
        gen = self._gen(self.leaf_gen)
        self.assertFalse(gen.connected)
        self.assertTrue(gen.is_slack)
        self._ac_pf()
        self.assertEqual(self._gen(self.leaf_gen).res_p_mw, 0.)
        self._leaf_branches("reactivate")
        self.model.reactivate_gen(self.leaf_gen)
        gen = self._gen(self.leaf_gen)
        self.assertTrue(gen.is_slack)
        self.assertEqual(gen.slack_weight, 1.)
        self._ac_pf()
        gen = self._gen(self.leaf_gen)
        self.assertGreater(abs(gen.res_p_mw - gen.target_p_mw), 1e-3, "it takes a share of the slack again")

    def test_saturated_unit_rejoins_when_moved_off_its_limit(self):
        target = self._gen(self.other).target_p_mw
        max_p = np.full(self.n_gen, 1e4)
        max_p[self.other] = target + 2.
        self.model.set_gen_p_limits(np.full(self.n_gen, -1e4), max_p)
        self.model.prebalance_active_power(30.)
        gen = self._gen(self.other)
        self.assertAlmostEqual(gen.target_p_mw, target + 2., places=9)
        self.assertFalse(gen.is_slack)
        self.assertTrue(join_weight(gen) > 0.)
        self.model.change_p_gen(self.other, target + 2.)   # still on its limit
        self.assertFalse(self._gen(self.other).is_slack)
        self.model.change_p_gen(self.other, target - 5.)   # off it
        self.assertTrue(self._gen(self.other).is_slack)
        self.assertEqual(self._gen(self.other).slack_weight, 1.)
        self._ac_pf()

    def test_capped_unit_released_when_moved_off_its_limit(self):
        # what the bake does to a unit OLF capped at its max_p: out of the slack, able to
        # join it, held at that limit
        target = self._gen(self.other).target_p_mw
        leave_slack_gen(self.model, self.other)
        flags = np.zeros(self.n_gen, dtype=bool)
        flags[self.other] = True
        set_gens_can_join(self.model, flags, np.where(flags, 0.5, 0.),
                          keep=[g for g in range(self.n_gen) if g != self.other])
        self.model.set_gen_slack_status(self.other, SlackStatus.AT_UPPER_BOUND)
        max_p = np.full(self.n_gen, 1e4)
        max_p[self.other] = target
        self.model.set_gen_p_limits(np.full(self.n_gen, -1e4), max_p)
        self.assertTrue(join_weight(self._gen(self.leaf_gen)) > 0., "the slack units keep their flag")
        self.model.change_p_gen(self.other, target)
        self.assertEqual(self._gen(self.other).slack_status, SlackStatus.AT_UPPER_BOUND)
        self.model.change_p_gen(self.other, target - 5.)
        gen = self._gen(self.other)
        self.assertEqual(gen.slack_status, SlackStatus.NO_SHARE)
        self.assertTrue(gen.is_slack)    # released: it can join with a positive weight, it shares
        self.assertTrue(gen.can_join_slack)
        self.assertEqual(gen.slack_weight, 0.5)

    def test_explicitly_removed_unit_stays_out(self):
        target = self._gen(self.other).target_p_mw
        leave_slack_gen(self.model, self.other)
        self.assertFalse(join_weight(self._gen(self.other)) > 0.)
        self.model.change_p_gen(self.other, target - 5.)
        self.model.deactivate_gen(self.other)
        self.model.reactivate_gen(self.other)
        self.assertFalse(self._gen(self.other).is_slack)

    def test_storage_rejoins(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            net = pn.case14()
            pp.create_storage(net, bus=3, p_mw=-5., max_e_mwh=100., min_p_mw=-20., max_p_mw=20.)
            model = init_from_pandapower(net)
        if len(model.get_storages()) == 0:
            self.skipTest("this pandapower converter has no storage unit")
        for gen in model.get_generators():
            join_slack_gen(model, gen.id, 1.)
        join_slack_storage(model, 0, 1.)
        n_gen = len(model.get_generators())
        model.set_gen_p_limits(np.full(n_gen, -1e4), np.full(n_gen, 1e4))
        # generator convention: injecting 5 MW, can inject up to 7
        model.set_storage_p_limits(np.array([-20.]), np.array([7.]))
        model.prebalance_active_power(40.)
        sto = model.get_storages()[0]
        self.assertAlmostEqual(sto.target_p_mw, -7., places=9)
        self.assertFalse(sto.is_slack)
        self.assertTrue(join_weight(sto) > 0.)
        model.change_p_storage(0, -7.)     # load convention: still injecting its max
        self.assertFalse(model.get_storages()[0].is_slack)
        model.change_p_storage(0, -3.)
        self.assertTrue(model.get_storages()[0].is_slack)
        model.deactivate_storage(0)
        model.consider_only_main_component(False)
        model.reactivate_storage(0)
        self.assertTrue(model.get_storages()[0].is_slack)



class TestBranchlessGrid(unittest.TestCase):
    """PR #351 review: the main component was the largest by its number of buses, an empty bus
    counting as a component of one, and a tie went to the component reached first. On a grid
    with no branch every component has one bus, so the main one was the empty busbar 1 of the
    substation when everything sat on busbar 2: ``choose_angle_ref_bus`` found "no bus
    connected", and ``consider_only_main_component`` (the reference on that empty busbar)
    disconnected every element before raising. A component is now as large as its connected
    buses: an empty bus counts for none."""

    @staticmethod
    def _grid():
        """one substation with two busbars: busbar 1 empty, a slack generator and a load on
        busbar 2"""
        net = pp.create_empty_network()
        pp.create_bus(net, vn_kv=20.)
        bus = pp.create_bus(net, vn_kv=20.)
        pp.create_ext_grid(net, bus, vm_pu=1.0)
        pp.create_load(net, bus, p_mw=1., q_mvar=0.2)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net, n_sub=1, n_busbar_per_sub=2)
        assert [el.bus_id for el in grid.get_generators()] == [1]
        assert [el.bus_id for el in grid.get_loads()] == [1]
        return grid

    def test_choose_angle_ref_bus(self):
        grid = self._grid()
        self.assertEqual(grid.choose_angle_ref_bus(), 1)
        self.assertFalse(grid.get_angle_ref_bus_by_user())

    def test_consider_only_main_component(self):
        grid = self._grid()
        grid.set_angle_ref_bus(0)   # the empty busbar: the rule chooses again
        grid.consider_only_main_component()
        self.assertTrue(grid.get_generators()[0].connected)
        self.assertTrue(grid.get_loads()[0].connected)
        self.assertEqual(grid.get_angle_ref_bus(), 1)
        V = grid.ac_pf(np.ones(grid.total_bus(), dtype=complex), 10, 1e-8)
        self.assertGreater(V.size, 0)


class TestSlackRejoinBackend(unittest.TestCase):
    """The same, through the grid2op backend, which calls consider_only_main_component on
    its own grid after every topology change: the generator of the leaf substation
    stranded by one step must take its share of the slack again once a later step
    reconnects it."""
    def test_reconnected_generator_is_back_in_the_slack(self):
        import grid2op
        from lightsim2grid import LightSimBackend
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            env = grid2op.make("l2rpn_case14_sandbox", test=True, allow_detachment=True,
                               backend=LightSimBackend(automatically_disconnect=True))
        try:
            env.reset(seed=0, options={"time serie id": 0})
            degree = np.bincount(np.concatenate([env.line_or_to_subid, env.line_ex_to_subid]),
                                 minlength=env.n_sub)
            leaf_sub = int(np.nonzero(degree == 1)[0][0])
            leaf_line = int(np.nonzero((env.line_or_to_subid == leaf_sub) |
                                       (env.line_ex_to_subid == leaf_sub))[0][0])
            leaf_gen = int(np.nonzero(env.gen_to_subid == leaf_sub)[0][0])
            grid = env.backend._grid
            for gen in grid.get_generators():
                if not gen.is_slack:
                    join_slack_gen(grid, gen.id, 1.)
            # the backend solves with NR_*, which shares on every unit that can join
            self.assertNotIn("NRSing", grid.get_algo_type().name)

            _, _, done, info = env.step(env.action_space({"set_line_status": [(leaf_line, -1)]}))
            self.assertFalse(done, info["exception"])
            gen = env.backend._grid.get_generators()[leaf_gen]
            self.assertFalse(gen.connected)
            self.assertTrue(gen.is_slack)

            _, _, done, info = env.step(env.action_space({"set_bus": {"lines_or_id": [(leaf_line, 1)],
                                                                       "lines_ex_id": [(leaf_line, 1)],
                                                                       "generators_id": [(leaf_gen, 1)]}}))
            self.assertFalse(done, info["exception"])
            gen = env.backend._grid.get_generators()[leaf_gen]
            self.assertTrue(gen.connected)
            self.assertTrue(gen.is_slack)
            self.assertEqual(gen.slack_weight, 1.)
            self.assertGreater(abs(gen.res_p_mw - gen.target_p_mw), 1e-3, "it takes a share of the slack again")
        finally:
            env.close()


class TestStrandedSlackBackend(unittest.TestCase):
    """PR #351 (slack refactor, step 2b): consider_only_main_component no longer gives the main
    component a unit to take the active power balancing. When a step cuts off the only unit that
    can take it, the solve converges flagged ErrorType.ActivePowerUnbalanced, and the backend
    returned its flows as a success: grid2op went on with a grid whose production no longer
    met the load and the losses. The step must fail instead, as a powerflow that did not
    balance the active power."""
    def test_stranded_slack_unit_fails_the_step(self):
        import grid2op
        from lightsim2grid import LightSimBackend
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            env = grid2op.make("l2rpn_case14_sandbox", test=True, allow_detachment=True,
                               backend=LightSimBackend(automatically_disconnect=True))
        try:
            param = env.parameters
            param.MAX_LINE_STATUS_CHANGED = 99
            param.NO_OVERFLOW_DISCONNECTION = True
            env.change_parameters(param)
            env.reset(seed=0, options={"time serie id": 0})
            grid = env.backend._grid
            slack = [gen.id for gen in grid.get_generators() if gen.can_join_slack]
            self.assertEqual(len(slack), 1, "this test wants a single unit that can take the balancing")
            sub = int(env.gen_to_subid[slack[0]])
            lines = np.nonzero((env.line_or_to_subid == sub) | (env.line_ex_to_subid == sub))[0]

            # a step that keeps a unit able to take the balancing goes through
            _, _, done, info = env.step(env.action_space({}))
            self.assertFalse(done, info["exception"])

            # cutting off the substation of the only one strands it
            _, _, done, info = env.step(env.action_space({"set_line_status": [(int(l), -1) for l in lines]}))
            self.assertEqual(grid.get_algo().get_error(), ErrorType.ActivePowerUnbalanced)
            self.assertTrue(done, "a powerflow that does not balance the active power is no success")
            self.assertTrue(any("ActivePowerUnbalanced" in str(exc) for exc in info["exception"]), info["exception"])
        finally:
            env.close()


if __name__ == "__main__":
    unittest.main()
