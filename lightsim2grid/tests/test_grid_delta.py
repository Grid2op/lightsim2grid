# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""GridDelta: apply(g1, from_grids(g1, g2)) equals g2, field for field, with
compare_network_input (an independent implementation) as the oracle."""

import pickle
import re
import unittest

import numpy as np

from lightsim2grid.lightsim2grid_cpp import GridDeltaCPP, SlackStatus
from lightsim2grid.network import GridDelta
from lightsim2grid.network.compare_lsgrid import compare_network_input
from _grid_delta_fixture import MUTATIONS, PHASE_TAP_TRAFO, RATIO_TAP_TRAFO, build_case14_full, build_exotic_full, reported
from test_compare_lsgrid_fields import SETPOINT_LISTS
from lightsim2grid.tests._slack_helpers import forget_user_angle_ref_bus, join_slack_gen, join_slack_storage, leave_slack_gen

try:
    import pypowsybl.network as pypo_network
    from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False


def _one_side(kind_key, extra):
    res = {"status": (kind_key, "connected"), "bus": (kind_key, "bus_id")}
    res.update({nm: (kind_key, attr) for nm, attr in extra.items()})
    return res


def _two_sides(kind_key, extra):
    res = {"status": (kind_key, "connected_global"), "status1": (kind_key, "connected1"),
           "status2": (kind_key, "connected2"), "bus1": (kind_key, "bus1_id"), "bus2": (kind_key, "bus2_id")}
    res.update({nm: (kind_key, attr) for nm, attr in extra.items()})
    return res


_STATION = {"p": "target_p_mw", "q": "target_q_mvar", "min_q": "min_q_mvar", "max_q": "max_q_mvar",
            "power_factor": "power_factor", "can_be_pv": "can_be_pv", "reactive_range_max": "reactive_range_max",
            "voltage_regulator_on": "voltage_regulator_on"}

# each field of a delta, and where compare_network_input reports it: the two lists name the
# same fields, the delta after the per-field switches, the comparison after the element infos
FIELD_TO_ATTR = {}
for _kind, _fields in {
    "load": _one_side("loads", {"p": "target_p_mw", "q": "target_q_mvar", "can_join_slack": "can_join_slack", "slack_weight": "slack_weight", "slack_status": "slack_status"}),
    "sgen": _one_side("static_generators", {"p": "target_p_mw", "q": "target_q_mvar", "min_p": "min_p_mw",
                                            "max_p": "max_p_mw", "min_q": "min_q_mvar", "max_q": "max_q_mvar",
                                            "can_join_slack": "can_join_slack", "slack_weight": "slack_weight", "slack_status": "slack_status"}),
    "gen": _one_side("generators", {"p": "target_p_mw", "q": "target_q_mvar", "v": "target_vm_pu",
                                    "min_q": "min_q_mvar", "max_q": "max_q_mvar", "min_p": "min_p_mw",
                                    "max_p": "max_p_mw", "can_be_pv": "can_be_pv", "reactive_key": "reactive_key",
                                    "reactive_range_max": "reactive_range_max", "raw_target_q": "raw_target_q",
                                    "voltage_regulator_on": "voltage_regulator_on", "regulated_bus": "regulated_bus_id",
                                    "can_join_slack": "can_join_slack", "slack_weight": "slack_weight", "slack_status": "slack_status"}),
    "storage": _one_side("storages", {"p": "target_p_mw", "q": "target_q_mvar", "v": "target_vm_pu",
                                      "min_q": "min_q_mvar", "max_q": "max_q_mvar", "min_p": "min_p_mw",
                                      "max_p": "max_p_mw", "voltage_regulator_on": "voltage_regulator_on",
                                      "can_join_slack": "can_join_slack", "slack_weight": "slack_weight", "slack_status": "slack_status"}),
    "shunt": _one_side("shunts", {"section_count": "section_count", "p": "target_p_mw", "q": "target_q_mvar",
                                  "min_section_count": "min_section_count", "regulating": "regulating",
                                  "target_vm": "target_vm_pu", "target_deadband": "target_deadband_pu",
                                  "regulated_bus": "regulated_bus"}),
    "svc": _one_side("svcs", {"v": "target_vm_pu", "q": "target_q_mvar", "slope": "slope_pu", "b_min": "b_min",
                              "b_max": "b_max", "standby": "standby", "standby_low_vm": "standby_low_vm_pu",
                              "standby_high_vm": "standby_high_vm_pu", "standby_low_target_vm": "standby_low_target_vm_pu",
                              "standby_high_target_vm": "standby_high_target_vm_pu", "b0": "b0_pu",
                              "can_be_pv": "can_be_pv", "regulation_mode": "regulation_mode",
                              "regulated_bus": "regulated_bus_id"}),
    "line": _two_sides("lines", {"limit1": "limit_a1_ka", "limit2": "limit_a2_ka", "r": "r_pu", "x": "x_pu",
                                 "g1": "h1_pu", "b1": "h1_pu", "g2": "h2_pu", "b2": "h2_pu"}),
    "trafo": _two_sides("trafos", {"limit1": "limit_a1_ka", "limit2": "limit_a2_ka",
                                   "r": "neutral_r_pu", "x": "neutral_x_pu", "g1": "neutral_h1_pu",
                                   "b1": "neutral_h1_pu", "g2": "neutral_h2_pu", "b2": "neutral_h2_pu",
                                   "neutral_ratio": "neutral_ratio",
                                   "ratio_tap": "ratio_tap_position", "phase_tap": "phase_tap_position",
                                   "ratio": "ratio", "shift": "shift_rad", "ratio_regulating": "ratio_regulating",
                                   "ratio_target": "ratio_target", "ratio_deadband": "ratio_deadband",
                                   "ratio_regulated_bus": "ratio_regulated", "phase_regulation_mode": "phase_regulation_mode",
                                   "phase_regulating": "phase_regulating", "phase_target": "phase_target",
                                   "phase_deadband": "phase_deadband", "phase_regulated_side": "phase_regulated"}),
    "dcline": _two_sides("dclines", {"converters_mode": "converters_mode", "p_setpoint": "p_setpoint_mw",
                                     "v1": "target_vm1_pu", "v2": "target_vm2_pu", "droop_p0": "droop_p0_mw",
                                     "droop_k": "droop_k_mw_per_rad", "pmax_1to2": "pmax_1to2_mw",
                                     "pmax_2to1": "pmax_2to1_mw", "droop_enabled": "droop_enabled",
                                     "status_droop": "status_droop", "ac_emulation_frozen": "ac_emulation_frozen"}),
    "bus": {"vmin": ("buses", "vmin_kv"), "vmax": ("buses", "vmax_kv")},
    "grid": {"angle_ref_bus": ("grid_settings", "angle_ref_bus"),
             "angle_ref_bus_by_user": ("grid_settings", "angle_ref_bus_by_user")},
}.items():
    for _nm, _where in _fields.items():
        FIELD_TO_ATTR[f"{_kind}_{_nm}"] = _where
for _side in (1, 2):
    for _nm, _attr in _STATION.items():
        FIELD_TO_ATTR[f"dcline_station{_side}_{_nm}"] = ("stations", _attr)
# compared, but in the header of a delta (both grids' values), not in its sections
HEADER_SETTINGS = {("grid_settings", "ignore_status_global"), ("grid_settings", "synch_status_both_side")}

# the mutations a delta can carry (the line-status flags it refuses to apply)
MUTS = [m for m in MUTATIONS if (m[0], m[1]) not in HEADER_SETTINGS]


# the fields a setter writes from a flag, which go with that flag (see GridDelta.filtered)
_FOLLOWERS = {"slack_weight": ("can_join_slack",),
              **{nm: ("standby",) for nm in ("standby_low_vm", "standby_high_vm", "standby_low_target_vm",
                                            "standby_high_target_vm")}}


def _follows_a_flag(delta, field, off_fields):
    """whether `field`, switched off, may still be applied: it follows a flag of its element
    the delta changes and that is not switched off (an over-approximation: per kind, not per
    element)"""
    kind, nm = field.split("_", 1)
    flags = {f"{kind}_{flag}" for flag in _FOLLOWERS.get(nm, ())}
    return bool(flags & (set(delta.fields()) - set(off_fields)))


def _random_grid(base, rng, nb_max):
    grid = base.copy()
    done = []
    for _ in range(int(rng.integers(1, nb_max + 1))):
        key, field, mutate = MUTS[int(rng.integers(len(MUTS)))]
        try:
            if mutate(grid, rng):
                done.append((key, field))
        except Exception:
            # a mutation the grid refuses in its current state (an LCC asked to regulate...)
            pass
    return grid, done


class TestFieldLists(unittest.TestCase):
    def test_delta_fields_are_compare_setpoints(self):
        """the delta's field list and compare_lsgrid.py's set-point lists cannot drift apart"""
        self.assertEqual(set(FIELD_TO_ATTR), set(GridDelta.all_fields()))
        compared = {(key, attr) for key, attrs in SETPOINT_LISTS.items() for attr in attrs}
        self.assertEqual(set(FIELD_TO_ATTR.values()), compared - HEADER_SETTINGS)

    def test_switch_names(self):
        names = GridDelta.switch_names()
        for name in GridDelta.all_fields() + ["load", "gen", "topology", "status", "injections", "slack", "limits",
                                              "parameters"]:
            self.assertIn(name, names)
        self.assertEqual(set(GridDelta.switch_fields("parameters")),
                         {f"{kind}_{nm}" for kind in ("line", "trafo") for nm in ("r", "x", "g1", "b1", "g2", "b2")}
                         | {"trafo_neutral_ratio"})
        self.assertEqual(set(GridDelta.switch_fields("topology")),
                         {nm for nm in GridDelta.all_fields() if nm.endswith(("_bus", "_bus1", "_bus2"))
                          and "regulated" not in nm} - {"grid_angle_ref_bus"})


class TestAngleReference(unittest.TestCase):
    """PR #351 (slack refactor, step 2b): the angle reference is a bus kept with whether the user
    chose it. A delta recorded, and compare_network_input compared, the user's choice of
    reference alone, which is -1 for a reference the rule chose (choose_angle_ref_bus, a
    reference re-chosen once its bus left the grid). Two grids
    whose rule-chosen references differ were reported equal, and the delta between them was
    empty: applied, it left the first grid's reference, every angle of the next solve measured
    from another bus. Both now carry the bus and whether the user chose it."""

    def _rule_chosen(self):
        """two grids differing only by a reference the rule chose, on two different buses"""
        g1 = build_case14_full()
        bus = g1.choose_angle_ref_bus()
        g2 = g1.copy()
        other = next(gen.bus_id for gen in g2.get_generators() if gen.connected and gen.bus_id != bus)
        g2.set_angle_ref_bus(other)
        forget_user_angle_ref_bus(g2)   # forgets the user's choice, the bus stays the rule's
        self.assertFalse(g1.get_angle_ref_bus_by_user())
        self.assertFalse(g2.get_angle_ref_bus_by_user())
        self.assertNotEqual(g1.get_angle_ref_bus(), g2.get_angle_ref_bus())
        return g1, g2

    def _round_trip(self, a, b):
        grid = GridDelta.from_grids(a, b).apply(a, copy=True)
        self.assertEqual(grid.get_angle_ref_bus(), b.get_angle_ref_bus())
        self.assertEqual(grid.get_angle_ref_bus_by_user(), b.get_angle_ref_bus_by_user())
        self.assertEqual(compare_network_input(grid, b, tol=0.), {})

    def test_compared(self):
        g1, g2 = self._rule_chosen()
        self.assertIn("grid_settings", compare_network_input(g1, g2, tol=0.))
        # the same bus, the user's choice on one grid and the rule's on the other
        g3 = g1.copy()
        g3.set_angle_ref_bus(g1.get_angle_ref_bus())
        self.assertIn("grid_settings", compare_network_input(g1, g3, tol=0.))

    def test_round_trip(self):
        g1, g2 = self._rule_chosen()
        self._round_trip(g1, g2)
        self._round_trip(g2, g1)
        g3 = g1.copy()
        g3.set_angle_ref_bus(g1.get_angle_ref_bus())
        self._round_trip(g1, g3)
        self._round_trip(g3, g1)
        self._round_trip(g2, g3)
        self._round_trip(g3, g2)


class TestRoundTrip(unittest.TestCase):
    def _check(self, g1, g2):
        delta = GridDelta.from_grids(g1, g2)
        grid = delta.apply(g1, copy=True)
        self.assertEqual(compare_network_input(grid, g2, tol=0.), {})
        return delta

    def _check_each_mutation(self, base):
        rng = np.random.default_rng(0)
        for key, field, mutate in MUTS:
            with self.subTest(key=key, field=field):
                g2 = base.copy()
                if not mutate(g2, rng):
                    continue
                delta = self._check(base, g2)
                self.assertGreater(len(delta), 0)
                self._check(g2, base)

    def test_each_mutation_case14(self):
        self._check_each_mutation(build_case14_full())

    def test_each_mutation_exotic(self):
        self._check_each_mutation(build_exotic_full())

    def _check_random(self, base, nb_trials):
        for seed in range(nb_trials):
            with self.subTest(seed=seed):
                rng = np.random.default_rng(seed)
                g1, _ = _random_grid(base, rng, 4)
                g2, _ = _random_grid(g1, rng, 10)
                self._check(g1, g2)
                self._check(g2, g1)

    def test_random_case14(self):
        self._check_random(build_case14_full(), 60)

    def test_random_exotic(self):
        self._check_random(build_exotic_full(), 60)

    def test_same_grid(self):
        g1 = build_case14_full()
        delta = GridDelta.from_grids(g1, g1.copy())
        self.assertEqual(len(delta), 0)
        self.assertEqual(delta.fields(), [])
        self.assertEqual(compare_network_input(delta.apply(g1, copy=True), g1, tol=0.), {})

    def test_below_the_setpoint_tolerance(self):
        g1 = build_case14_full()
        g2 = g1.copy()
        g2.set_setpoint_change_tol(0.)
        g2.change_p_load(0, np.nextafter(g2.get_loads()[0].target_p_mw, np.inf))
        g2.set_setpoint_change_tol(g1.get_setpoint_change_tol())
        self._check(g1, g2)


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestNoRegulatedBus(unittest.TestCase):
    """A regulated bus of -1 (regulates no bus) is what the pypowsybl converter gives a
    disconnected generator, and a disconnected SVC, which may still be in VOLTAGE mode.
    apply could not write it: the setters refused -1, and an SVC's mode and regulated bus,
    written one after the other, could pass through a state set_regulation_mode refuses.
    Each case below is a change between such a grid and one where the element is back."""

    def setUp(self):
        net = pypo_network.create_ieee14()
        net.update_generators(id="B2-G", connected=False)
        net.update_lines(id="L4-5-1", connected1=False, connected2=False)
        net.create_static_var_compensators(id="SVC", voltage_level_id="VL3", bus_id="", connectable_bus_id="B3",
                                           regulation_mode="VOLTAGE", regulating=True, target_v=135.,
                                           target_q=0., b_min=-0.01, b_max=0.01)
        # gen 1 and SVC 0 disconnected, each with -1 as its bus and its regulated bus, and a
        # line with -1 as the bus of both its ends
        self.off = init_from_pypowsybl(net, gen_slack_id=None, sort_index=True)
        self.line = [el.id for el in self.off.get_lines() if el.name == "L4-5-1"][0]

    def _both_ways(self, g1, g2):
        for a, b in ((g1, g2), (g2, g1)):
            grid = GridDelta.from_grids(a, b).apply(a, copy=True)
            self.assertEqual(compare_network_input(grid, b, tol=0.), {})

    def test_generator(self):
        self.assertEqual(self.off.get_generators()[1].regulated_bus_id, -1)
        on = self.off.copy()
        bus = on.get_generators()[1].sub_id   # the first busbar of its substation
        on.change_bus_gen(1, bus)
        on.reactivate_gen(1)
        self.assertEqual(on.get_generators()[1].regulated_bus_id, bus)
        self._both_ways(on, self.off)

    def test_svc_off_mode_with_a_bus(self):
        svc = self.off.get_svcs()[0]
        self.assertEqual((svc.regulated_bus_id, int(svc.regulation_mode)), (-1, 1))
        on = self.off.copy()
        on.change_bus_svc(0, on.get_svcs()[0].sub_id)
        on.reactivate_svc(0)
        on.set_svc_regulation_mode(0, 0)
        self._both_ways(on, self.off)

    def test_line(self):
        el = self.off.get_lines()[self.line]
        self.assertEqual((el.connected_global, el.bus1_id, el.bus2_id), (False, -1, -1))
        on = self.off.copy()
        on.change_bus1_powerline(self.line, el.sub1_id)
        on.change_bus2_powerline(self.line, el.sub2_id)
        on.reactivate_powerline(self.line)
        self.assertTrue(on.get_lines()[self.line].connected_global)
        self._both_ways(on, self.off)
        # and with one end only opened in the end
        half = on.copy()
        half.deactivate_powerline_side1(self.line)
        self._both_ways(half, self.off)

    def test_status_switched_off(self):
        """With the status switched off, an element connected in g1 and disconnected in g2 stays
        connected: the "no bus" (-1) g2 gives it cannot be written, and is dropped, as its bus
        stays what it was. A delta of a disconnected element's bus alone is still applied."""
        on = self.off.copy()
        on.change_bus_gen(1, on.get_generators()[1].sub_id)
        on.reactivate_gen(1)
        el = on.get_lines()[self.line]
        on.change_bus1_powerline(self.line, el.sub1_id)
        on.change_bus2_powerline(self.line, el.sub2_id)
        on.reactivate_powerline(self.line)
        delta = GridDelta.from_grids(on, self.off)
        grid = delta.apply(on, copy=True, status=False)
        gen, line = grid.get_generators()[1], grid.get_lines()[self.line]
        self.assertTrue(gen.connected)
        self.assertEqual(gen.bus_id, on.get_generators()[1].bus_id)
        self.assertTrue(line.connected_global)
        self.assertEqual((line.bus1_id, line.bus2_id), (el.sub1_id, el.sub2_id))
        # what is left between the result and g2 is the statuses and these buses, nothing else
        self.assertEqual(sorted(GridDelta.from_grids(grid, self.off).fields()),
                         ["gen_bus", "gen_status", "line_bus1", "line_bus2",
                          "line_status", "line_status1", "line_status2"])

    def test_status_switched_off_dense_sections(self):
        """PR #327: the same with the generators' status or busbar section stored dense (an
        entry per generator, no ids), as a delta read from a file may be: the "no bus" of the
        generator whose status is not written is dropped all the same. ``filtered`` read the
        ids only, and a dense section has none."""
        on = self.off.copy()
        on.change_bus_gen(1, on.get_generators()[1].sub_id)
        on.reactivate_gen(1)
        sparse = GridDelta.from_grids(on, self.off)
        expected = sparse.apply(on, copy=True, status=False)
        self.assertTrue(expected.get_generators()[1].connected)
        # what the grid it leads to holds, for every generator
        gens = self.off.get_generators()
        values = {"gen_status": [int(el.connected) for el in gens],
                  "gen_bus": [el.bus_id // self.off.get_n_sub() + 1 if el.connected else -1 for el in gens]}
        for fields in (["gen_status"], ["gen_bus"], ["gen_status", "gen_bus"]):
            with self.subTest(dense=fields):
                state = list(sparse.__getstate__())
                meta, ids, ints = list(state[4]), [list(v) for v in state[5]], [list(v) for v in state[6]]
                for name in fields:
                    sec = sparse.fields().index(name)
                    meta[3 * sec + 2], ids[sec], ints[sec] = 1, [], values[name]
                state[4], state[5], state[6] = meta, ids, ints
                dense = GridDelta()
                dense.__setstate__(tuple(state))
                self.assertEqual(compare_network_input(dense.apply(on, copy=True), self.off, tol=0.), {})
                grid = dense.apply(on, copy=True, status=False)
                self.assertEqual(compare_network_input(grid, expected, tol=0.), {})

    def test_bus_of_a_disconnected_element_status_off(self):
        # disconnected in both grids, its bus forgotten in g2: no status change, the bus is written
        g1 = self.off.copy()
        g1.change_bus_gen(1, g1.get_generators()[1].sub_id)
        self.assertFalse(g1.get_generators()[1].connected)
        grid = GridDelta.from_grids(g1, self.off).apply(g1, copy=True, status=False)
        self.assertEqual(compare_network_input(grid, self.off, tol=0.), {})

    def test_svc_mode_only(self):
        # disconnected throughout: VOLTAGE with no regulated bus is what the converter gives
        other = self.off.copy()
        other.set_svc_regulation_mode(0, 0)
        self._both_ways(other, self.off)

    def _with_a_bus_and_no_regulated_bus(self):
        """gen 1 and SVC 0 still disconnected and regulating, each with a bus of its own again
        and no regulated bus"""
        grid = self.off.copy()
        gen_bus, svc_bus = grid.get_generators()[1].sub_id, grid.get_svcs()[0].sub_id
        grid.change_bus_gen(1, gen_bus)   # a local regulator: its regulated bus follows...
        grid.change_bus_svc(0, svc_bus)
        grid.set_gen_regulated_bus(1, -1)  # ... and is taken away again
        grid.set_svc_regulated_bus(0, -1)
        gen, svc = grid.get_generators()[1], grid.get_svcs()[0]
        # (the stored bus: an element's info shows none while it is disconnected)
        self.assertEqual((gen.connected, gen.voltage_regulator_on, grid.get_generators().get_bus_id()[1],
                          gen.regulated_bus_id), (False, True, gen_bus, -1))
        self.assertEqual((svc.connected, int(svc.regulation_mode), grid.get_svcs().get_bus_id()[0],
                          svc.regulated_bus_id), (False, 1, svc_bus, -1))
        return grid, gen_bus, svc_bus

    def test_reconnecting_a_regulator_with_no_regulated_bus_is_refused(self):
        """PR #327: -1 is accepted as the regulated bus of a disconnected generator or SVC, but
        the element could then be reconnected as it was, regulating the voltage of no bus: the
        grid was left invalid, and only the next powerflow said so, far from the call.

        Checks that the reconnection is refused, with the setter to call in the message, that the
        element is left disconnected, and that it reconnects once it has a regulated bus or no
        longer regulates."""
        grid, gen_bus, svc_bus = self._with_a_bus_and_no_regulated_bus()
        with self.assertRaisesRegex(RuntimeError, r"set_gen_regulated_bus\(1, gridmodel_bus_id\) before"):
            grid.reactivate_gen(1)
        with self.assertRaisesRegex(RuntimeError, r"set_svc_regulated_bus\(0, gridmodel_bus_id\) before"):
            grid.reactivate_svc(0)
        self.assertFalse(grid.get_generators()[1].connected)
        self.assertFalse(grid.get_svcs()[0].connected)
        # with a regulated bus: reconnected
        with_bus = grid.copy()
        with_bus.set_gen_regulated_bus(1, gen_bus)
        with_bus.set_svc_regulated_bus(0, svc_bus)
        with_bus.reactivate_gen(1)
        with_bus.reactivate_svc(0)
        self.assertTrue(with_bus.get_generators()[1].connected)
        self.assertTrue(with_bus.get_svcs()[0].connected)
        # not regulating: reconnected too, it needs no regulated bus
        not_regulating = grid.copy()
        not_regulating.set_gen_voltage_regulator_on(1, False)
        not_regulating.set_svc_regulation_mode(0, 2)
        not_regulating.reactivate_gen(1)
        not_regulating.reactivate_svc(0)
        self.assertTrue(not_regulating.get_generators()[1].connected)
        self.assertTrue(not_regulating.get_svcs()[0].connected)

    def test_reconnecting_then_giving_a_bus_still_works(self):
        """PR #327: the refusal above is not for an element with no bus of its own either, as
        the converter gives one disconnected in its source grid. LightSimBackend and TopoAction
        reconnect such an element, then give it a bus, and its regulated bus follows."""
        grid = self.off.copy()
        gen_bus, svc_bus = grid.get_generators()[1].sub_id, grid.get_svcs()[0].sub_id
        self.assertEqual((grid.get_generators().get_bus_id()[1], grid.get_svcs().get_bus_id()[0]), (-1, -1))
        grid.reactivate_gen(1)
        grid.change_bus_gen(1, gen_bus)
        grid.reactivate_svc(0)
        grid.change_bus_svc(0, svc_bus)
        gen, svc = grid.get_generators()[1], grid.get_svcs()[0]
        self.assertEqual((gen.connected, gen.bus_id, gen.regulated_bus_id), (True, gen_bus, gen_bus))
        self.assertEqual((svc.connected, svc.bus_id, svc.regulated_bus_id), (True, svc_bus, svc_bus))

    def test_apply_reconnects_a_regulator_that_had_no_regulated_bus(self):
        """PR #327: apply writes a status before a regulation. A generator or an SVC it
        reconnects, regulating no bus in the grid it starts from, is given the regulation it
        ends with first: the reconnection would be refused otherwise."""
        off, gen_bus, svc_bus = self._with_a_bus_and_no_regulated_bus()
        # back, each regulating its own bus
        on = off.copy()
        on.set_gen_regulated_bus(1, gen_bus)
        on.set_svc_regulated_bus(0, svc_bus)
        on.reactivate_gen(1)
        on.reactivate_svc(0)
        self._both_ways(on, off)
        # back, no longer regulating, still with no regulated bus
        on = off.copy()
        on.set_gen_voltage_regulator_on(1, False)
        on.set_svc_regulation_mode(0, 2)
        on.reactivate_gen(1)
        on.reactivate_svc(0)
        self.assertEqual((on.get_generators()[1].regulated_bus_id, on.get_svcs()[0].regulated_bus_id), (-1, -1))
        self._both_ways(on, off)


class TestSolve(unittest.TestCase):
    """the grid's setters raise the flags: a solver warm before apply solves g2"""

    def test_warm_solver(self):
        base = build_case14_full()
        V0 = np.full(base.total_bus(), 1.04, dtype=complex)
        nb_same = 0
        for seed in range(40):
            with self.subTest(seed=seed):
                rng = np.random.default_rng(seed)
                g2, _ = _random_grid(base, rng, 5)
                grid = base.copy()
                grid.ac_pf(V0.copy(), 30, 1e-10)
                GridDelta.from_grids(base, g2).apply(grid)
                try:
                    V_ref = g2.copy().ac_pf(V0.copy(), 30, 1e-10)
                except RuntimeError as exc:
                    # a combination the solver refuses (two controllers holding a bus at two
                    # set-points...): refused the same way
                    with self.assertRaisesRegex(RuntimeError, re.escape(str(exc))):
                        grid.ac_pf(V0.copy(), 30, 1e-10)
                    continue
                V = grid.ac_pf(V0.copy(), 30, 1e-10)
                self.assertEqual(V.shape, V_ref.shape)
                if V.shape[0]:
                    nb_same += 1
                    np.testing.assert_allclose(V, V_ref, rtol=0., atol=1e-8)
        self.assertGreater(nb_same, 20)


def _trafo_neutral(grid, trafo_id):
    trafos = grid.get_trafos()
    return tuple(getattr(trafos, f"get_neutral_{nm}")()[trafo_id] for nm in ("r_pu", "x_pu", "h1_pu", "h2_pu", "ratio"))


def _branch_values(grid):
    """every line's r, x, h1, h2, every transformer's neutral values and its values at its taps"""
    lines = [(el.r_pu, el.x_pu, el.h1_pu, el.h2_pu) for el in grid.get_lines()]
    trafos = [_trafo_neutral(grid, i) + (el.r_pu, el.x_pu, el.h1_pu, el.h2_pu, el.ratio, el.shift_rad)
              for i, el in enumerate(grid.get_trafos())]
    return lines, trafos


class TestBranchParameters(unittest.TestCase):
    """A branch's impedance and shunt admittances are fields of a delta (``line_r``, ...,
    ``trafo_b2``), and so is a transformer's neutral ratio: two real grid snapshots whose rows
    differ in a branch's impedance were otherwise two different structures, and needed a base
    grid each. A transformer's fields are its neutral values, which its taps apply to, so that a
    delta moving a tap and changing an impedance gives both."""

    def setUp(self):
        self.base = build_case14_full()
        # tap tables that scale the impedance, off their neutral step
        pct = [-5., 0., 5., 10., 15.]
        self.base.set_trafo_ratio_tap_changer(RATIO_TAP_TRAFO, -2, 1, [0.95, 0.975, 1., 1.025, 1.05], pct, pct, pct, pct)
        self.base.set_trafo_phase_tap_changer(PHASE_TAP_TRAFO, -1, 1, [1., 1., 1.], [-2., 0., 2.], pct[:3], pct[:3],
                                              pct[:3], pct[:3])

    def _new_parameters(self, grid):
        el = grid.get_lines()[2]
        grid.update_one_powerline_parameters(2, el.r_pu * 1.1, el.x_pu * 0.9, el.h1_pu + 1e-3j, el.h2_pu + 2e-4)
        for trafo_id in (RATIO_TAP_TRAFO, PHASE_TAP_TRAFO, 2):
            r, x, h1, h2, ratio = _trafo_neutral(grid, trafo_id)
            grid.update_one_trafo_parameters_full(trafo_id, r * 1.1 + 1e-3, x * 0.9, h1 + 1e-4j, h2 + 3e-4)
            grid.change_trafo_neutral_ratio(trafo_id, ratio * 1.01)

    def _round_trip(self, g1, g2):
        for a, b in ((g1, g2), (g2, g1)):
            delta = GridDelta.from_grids(a, b, tol=0.)
            for grid in (delta.apply(a, copy=True), GridDelta.from_arrays(a, _as_arrays(delta)).apply(a, copy=True),
                         GridDelta.from_arrays(a, GridDelta.read_arrays(b)).apply(a, copy=True)):
                # bit for bit, the values at the taps included
                self.assertEqual(_branch_values(grid), _branch_values(b))
                self.assertEqual(compare_network_input(grid, b, tol=0.), {})

    def test_fields(self):
        for kind in ("line", "trafo"):
            for nm in ("r", "x", "g1", "b1", "g2", "b2"):
                self.assertIn(f"{kind}_{nm}", GridDelta.all_fields())
        self.assertIn("trafo_neutral_ratio", GridDelta.all_fields())

    def test_round_trip(self):
        g2 = self.base.copy()
        self._new_parameters(g2)
        delta = GridDelta.from_grids(self.base, g2, tol=0.)
        self.assertTrue({"line_r", "line_x", "line_b1", "line_g2", "trafo_r", "trafo_x", "trafo_b1", "trafo_g2",
                         "trafo_neutral_ratio"} <= set(delta.fields()))
        self._round_trip(self.base, g2)

    def test_written_as_neutral_values(self):
        """a transformer off its neutral step: the delta holds and writes its neutral values, the
        taps scale them as in the grid the delta was made from"""
        g2 = self.base.copy()
        self._new_parameters(g2)
        values = GridDelta.read_arrays(g2)
        for trafo_id in (RATIO_TAP_TRAFO, PHASE_TAP_TRAFO):
            r, x, h1, h2, ratio = _trafo_neutral(g2, trafo_id)
            self.assertEqual(values["trafo_r"][1][trafo_id], r)
            self.assertEqual(values["trafo_b1"][1][trafo_id], h1.imag)
            self.assertEqual(values["trafo_neutral_ratio"][1][trafo_id], ratio)
            self.assertNotEqual(g2.get_trafos()[trafo_id].r_pu, r)  # at the taps
        self._round_trip(self.base, g2)

    def test_with_a_tap_moved(self):
        """moving a tap and changing an impedance in one delta give both, whatever the order"""
        g2 = self.base.copy()
        self._new_parameters(g2)
        g2.change_trafo_ratio_tap(RATIO_TAP_TRAFO, 2)
        g2.change_trafo_phase_tap(PHASE_TAP_TRAFO, -1)
        delta = GridDelta.from_grids(self.base, g2, tol=0.)
        self.assertTrue({"trafo_ratio_tap", "trafo_phase_tap", "trafo_r"} <= set(delta.fields()))
        self._round_trip(self.base, g2)
        # the tap alone, then the impedance alone, give the same grid
        grid = delta.select(["trafo_ratio_tap", "trafo_phase_tap", "trafo_ratio", "trafo_shift"]).apply(self.base, copy=True)
        delta.drop(["trafo_ratio_tap", "trafo_phase_tap", "trafo_ratio", "trafo_shift"]).apply(grid)
        self.assertEqual(_branch_values(grid), _branch_values(g2))

    def test_a_ratio_set_point_kept(self):
        """a ratio given apart from the taps (change_ratio_trafo) is a set-point of its own: a new
        neutral ratio does not overwrite it"""
        g2 = self.base.copy()
        g2.change_ratio_trafo(RATIO_TAP_TRAFO, 0.93)
        g3 = g2.copy()
        g3.change_trafo_neutral_ratio(RATIO_TAP_TRAFO, g3.get_trafos().get_neutral_ratio()[RATIO_TAP_TRAFO] * 1.01)
        g3.change_ratio_trafo(RATIO_TAP_TRAFO, 0.93)
        self._round_trip(g2, g3)

    def test_from_arrays(self):
        ids = np.array([2, 0])
        r = np.array([0.0123, 0.0456])
        phase = np.array([PHASE_TAP_TRAFO])
        # (its phase tap changer's rho is 1 at every step: its ratio at the taps is its neutral ratio)
        grid = GridDelta.from_arrays(self.base, {"line_r": (ids, r), "trafo_x": (np.array([RATIO_TAP_TRAFO]), np.array([0.21])),
                                                 "trafo_neutral_ratio": (phase, np.array([1.03])),
                                                 "trafo_ratio": (phase, np.array([1.03]))}
                                     ).apply(self.base, copy=True)
        self.assertEqual([grid.get_lines()[i].r_pu for i in ids], r.tolist())
        self.assertEqual(grid.get_trafos().get_neutral_x_pu()[RATIO_TAP_TRAFO], 0.21)
        self.assertEqual(grid.get_trafos().get_neutral_ratio()[PHASE_TAP_TRAFO], 1.03)
        expected = self.base.copy()
        r0, x0, h1, h2, _ = _trafo_neutral(expected, RATIO_TAP_TRAFO)
        expected.update_one_trafo_parameters_full(RATIO_TAP_TRAFO, r0, 0.21, h1, h2)
        expected.change_trafo_neutral_ratio(PHASE_TAP_TRAFO, 1.03)
        for i, val in zip(ids, r):
            el = expected.get_lines()[i]
            expected.update_one_powerline_parameters(int(i), val, el.x_pu, el.h1_pu, el.h2_pu)
        self.assertEqual(_branch_values(grid), _branch_values(expected))

    def test_neutral_ratio_alone(self):
        """given alone, a new neutral ratio keeps the ratio at the taps the grid has, a set-point
        of its own (as a tap position given alone does): its taps apply to it from the next move"""
        phase = np.array([PHASE_TAP_TRAFO])
        ratio = self.base.get_trafos()[PHASE_TAP_TRAFO].ratio
        grid = GridDelta.from_arrays(self.base, {"trafo_neutral_ratio": (phase, np.array([1.03]))}).apply(self.base, copy=True)
        self.assertEqual(grid.get_trafos().get_neutral_ratio()[PHASE_TAP_TRAFO], 1.03)
        self.assertEqual(grid.get_trafos()[PHASE_TAP_TRAFO].ratio, ratio)
        grid.change_trafo_phase_tap(PHASE_TAP_TRAFO, 0)
        self.assertEqual(grid.get_trafos()[PHASE_TAP_TRAFO].ratio, 1.03)

    def test_switch(self):
        g2 = self.base.copy()
        self._new_parameters(g2)
        g2.change_p_load(0, 12.)
        delta = GridDelta.from_grids(self.base, g2)
        # (a new neutral ratio moves the ratio at the taps, a set-point of its own)
        self.assertEqual(_branch_values(delta.apply(self.base, copy=True, parameters=False, trafo_ratio=False)),
                         _branch_values(self.base))
        self.assertEqual(_branch_values(delta.apply(self.base, copy=True, load=False)), _branch_values(g2))

    def test_solve(self):
        """the setters raise the flags: a solver warm before apply solves the new impedances"""
        g2 = self.base.copy()
        self._new_parameters(g2)
        V0 = np.full(self.base.total_bus(), 1.04, dtype=complex)
        for solve in ("ac_pf", "dc_pf"):
            with self.subTest(solve=solve):
                grid = self.base.copy()
                V_before = getattr(grid, solve)(V0.copy(), 30, 1e-10)
                GridDelta.from_grids(self.base, g2).apply(grid)
                V = getattr(grid, solve)(V0.copy(), 30, 1e-10)
                V_ref = getattr(g2.copy(), solve)(V0.copy(), 30, 1e-10)
                self.assertGreater(np.abs(V_ref - V_before).max(), 1e-6)
                np.testing.assert_allclose(V, V_ref, rtol=0., atol=1e-10)

    @unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
    def test_two_snapshots(self):
        """two snapshots of a grid, a line's and a transformer's impedance changed in the second
        (the transformer's taps moved too), loaded on their own: the delta between them"""
        net = pypo_network.create_four_substations_node_breaker_network()
        g1 = init_from_pypowsybl(net, gen_slack_id=None, sort_index=True)
        line = net.get_lines().index[0]
        net.update_lines(id=line, r=net.get_lines().loc[line, "r"] * 1.5 + 0.1, b1=1e-5)
        trafo = net.get_2_windings_transformers().index[0]
        net.update_2_windings_transformers(id=trafo, x=net.get_2_windings_transformers().loc[trafo, "x"] * 1.2)
        rtc = net.get_ratio_tap_changers()
        tap, low = int(rtc.loc[trafo, "tap"]), int(rtc.loc[trafo, "low_tap"])
        net.update_ratio_tap_changers(id=trafo, tap=low if tap != low else low + 1)
        g2 = init_from_pypowsybl(net, gen_slack_id=None, sort_index=True)
        delta = GridDelta.from_grids(g1, g2, tol=0.)
        self.assertIn("line_r", delta.fields())
        self.assertIn("trafo_x", delta.fields())
        self._round_trip(g1, g2)


class TestApi(unittest.TestCase):
    def setUp(self):
        self.g1 = build_case14_full()
        self.g2 = self.g1.copy()
        self.g2.change_p_load(0, 11.)
        self.g2.change_v_gen(1, 1.03)
        self.delta = GridDelta.from_grids(self.g1, self.g2)

    def test_in_place(self):
        grid = self.g1.copy()
        res = self.delta.apply(grid)
        self.assertIs(res, grid)
        self.assertEqual(grid.get_loads()[0].target_p_mw, 11.)

    def test_copy(self):
        before = self.g1.copy()
        res = self.delta.apply(self.g1, copy=True)
        self.assertIsNot(res, self.g1)
        self.assertEqual(compare_network_input(self.g1, before, tol=0.), {})
        self.assertEqual(res.get_loads()[0].target_p_mw, 11.)

    def test_len_fields_eq(self):
        self.assertEqual(len(self.delta), 2)
        self.assertEqual(self.delta.fields(), ["load_p", "gen_v"])
        self.assertEqual(self.delta, GridDelta.from_grids(self.g1, self.g2))
        self.assertNotEqual(self.delta, GridDelta.from_grids(self.g2, self.g1))
        self.assertIn("2 values", repr(self.delta))

    def test_pickle(self):
        other = pickle.loads(pickle.dumps(self.delta))
        self.assertEqual(other, self.delta)
        self.assertEqual(compare_network_input(other.apply(self.g1, copy=True), self.g2, tol=0.), {})

    def test_switch_named_grid(self):
        """the switch of the grid-level fields is named like apply's first argument"""
        g2 = self.g2.copy()
        g2.set_angle_ref_bus(g2.get_generators()[1].bus_id)
        delta = GridDelta.from_grids(self.g1, g2)
        self.assertIn("grid_angle_ref_bus", delta.fields())
        grid = delta.apply(self.g1, copy=True, grid=False)
        self.assertEqual(grid.get_angle_ref_bus(), self.g1.get_angle_ref_bus())
        self.assertEqual(grid.get_loads()[0].target_p_mw, 11.)

    def test_tolerance_restored(self):
        grid = self.g1.copy()
        grid.set_setpoint_change_tol(1e-3)
        self.delta.apply(grid)
        self.assertEqual(grid.get_setpoint_change_tol(), 1e-3)


class TestRefusals(unittest.TestCase):
    def setUp(self):
        self.g1 = build_case14_full()
        self.g2 = self.g1.copy()
        self.g2.change_p_load(2, 5.)

    def test_no_substation_id(self):
        from lightsim2grid.tests._exotic_elements_case_ls import build_exotic_elements_case_grid
        raw = build_exotic_elements_case_grid()
        with self.assertRaisesRegex(RuntimeError, "no substation id"):
            GridDelta.from_grids(raw, raw.copy())

    def test_other_structure(self):
        # a tap table (the impedances are set-points, see TestBranchParameters)
        self.g2.set_trafo_phase_tap_changer(PHASE_TAP_TRAFO, -1, 0, [1., 1., 1.], [-3., 0., 3.], [0.] * 3, [0.] * 3,
                                            [0.] * 3, [0.] * 3)
        with self.assertRaisesRegex(RuntimeError, f"structure of trafo {PHASE_TAP_TRAFO}"):
            GridDelta.from_grids(self.g1, self.g2)

    def test_other_elements(self):
        delta = GridDelta.from_grids(self.g1, self.g2)
        other = build_exotic_full()
        with self.assertRaisesRegex(RuntimeError, "other elements"):
            delta.apply(other)

    def test_line_status_flags(self):
        self.g2.set_synch_status_both_side(not self.g1.get_synch_status_both_side())
        delta = GridDelta.from_grids(self.g1, self.g2)
        with self.assertRaisesRegex(RuntimeError, "not supported yet"):
            delta.apply(self.g1, copy=True)

    def test_target_line_status_flags(self):
        delta = GridDelta.from_grids(self.g1, self.g2)
        target = self.g1.copy()
        target.set_ignore_status_global(not target.get_ignore_status_global())
        with self.assertRaisesRegex(RuntimeError, "line-status flags"):
            delta.apply(target)

    def test_id_out_of_range(self):
        delta = GridDelta.from_grids(self.g1, self.g2)
        state = list(delta.__getstate__())
        # the counts of the header say 1 load more than the grid has: the state is consistent,
        # the target is not
        header = list(state[1])
        header[0] += 1
        state[1] = header
        other = GridDelta()
        other.__setstate__(tuple(state))
        with self.assertRaisesRegex(RuntimeError, "the grid has"):
            other.apply(self.g1, copy=True)

    def test_inconsistent_state(self):
        delta = GridDelta.from_grids(self.g1, self.g2)
        state = list(delta.__getstate__())
        ids = [list(v) for v in state[5]]
        ids[0] = [10_000]
        state[5] = ids
        with self.assertRaises(RuntimeError):
            GridDelta().__setstate__(tuple(state))
        state = list(delta.__getstate__())
        state[2] = [0] * len(state[2])  # REAL where the table says otherwise is fine for load_p...
        state[4] = [0, 0, 0] * len(state[2])  # ... but load_status is a BOOL
        with self.assertRaisesRegex(RuntimeError, "value type"):
            GridDelta().__setstate__(tuple(state))

    def test_names(self):
        with self.assertRaisesRegex(RuntimeError, "store_names"):
            GridDelta.from_grids(self.g1, self.g2).apply(self.g1, copy=True, names_robust=True)

    def test_integer_out_of_range(self):
        """PR #327: a tap position, a number of sections or a mode the element cannot take
        (a delta read from a file, or made for another grid) is refused before anything is
        written, as an id out of range is. It used to be refused by the setter, once the
        earlier fields of the delta were already on the grid."""
        VT_INT = 1  # GridDelta::ValueType::INT
        seen = set()
        for build in (build_case14_full, build_exotic_full):
            base = build()
            rng = np.random.default_rng(0)
            for key, field, mutate in MUTS:
                g2 = base.copy()
                if not mutate(g2, rng):
                    continue
                g2.deactivate_load(0)  # a status: written before any of the integer fields
                delta = GridDelta.from_grids(base, g2)
                self.assertIn("load_status", delta.fields())
                state = delta.__getstate__()
                for sec, vtype in enumerate(state[2]):
                    if vtype != VT_INT:
                        continue
                    name = delta.fields()[sec]
                    for bad in (1000, -1000):
                        with self.subTest(grid=build.__name__, field=name, value=bad):
                            ints = [list(v) for v in state[6]]
                            ints[sec] = [bad] * len(ints[sec])
                            other = GridDelta()
                            other.__setstate__(tuple(state[:6]) + (ints, ) + tuple(state[7:]))
                            grid = base.copy()
                            with self.assertRaisesRegex(RuntimeError, f"cannot be given the {name.split('_', 1)[1]} {bad}"):
                                other.apply(grid)
                            self.assertEqual(compare_network_input(grid, base, tol=0.), {})
                            seen.add(name)
        self.assertEqual(seen, {"shunt_section_count", "shunt_min_section_count", "svc_regulation_mode",
                                "trafo_ratio_tap", "trafo_phase_tap", "trafo_phase_regulation_mode",
                                "trafo_phase_regulated_side", "dcline_converters_mode", "dcline_status_droop",
                                "load_slack_status", "sgen_slack_status", "gen_slack_status", "storage_slack_status"})
        delta = GridDelta.from_grids(self.g1, self.g2, store_names=True)
        self.assertTrue(delta.has_names)
        delta.apply(self.g1, copy=True, names_robust=True)
        renamed = self.g1.copy()
        renamed.set_load_names([f"other_{i}" for i in range(len(renamed.get_loads()))])
        with self.assertRaisesRegex(RuntimeError, "named 'load_2'"):
            delta.apply(renamed, names_robust=True)
        # nothing was written
        self.assertEqual(renamed.get_loads()[2].target_p_mw, self.g1.get_loads()[2].target_p_mw)


class TestSelectDrop(unittest.TestCase):
    """GridDelta.select / drop: part of a delta by field and by element, for counterfactual
    studies of topological actions (some changes of g2 applied to g1, or all but some).
    Line 2 goes from substation 1 to substation 2; load 0 is at substation 1, load 1 at 2."""
    LINE, SUB1, SUB2 = 2, 1, 2

    def setUp(self):
        self.g1 = build_case14_full()
        self.n_sub = self.g1.get_n_sub()

    def _check(self, grid, expected):
        self.assertEqual(compare_network_input(grid, expected, tol=0.), {})

    def _g2(self, g1):
        """injections changed, load 0 (at substation 1) and load 1 (at 2) on busbar 2, both
        ends of line 2 on busbar 2, line 5 opened"""
        g2 = g1.copy()
        g2.change_p_load(0, 11.)
        g2.change_q_load(1, 3.)
        g2.change_p_gen(1, g2.get_generators()[1].target_p_mw + 5.)
        g2.change_bus_load(0, self.SUB1 + self.n_sub)
        g2.change_bus_load(1, self.SUB2 + self.n_sub)
        g2.change_bus1_powerline(self.LINE, self.SUB1 + self.n_sub)
        g2.change_bus2_powerline(self.LINE, self.SUB2 + self.n_sub)
        g2.deactivate_powerline(5)
        return g2

    def test_fields_alone_as_filtered(self):
        delta = GridDelta.from_grids(self.g1, self._g2(self.g1))
        for fields in (["load_p"], ["gen", "load_q"], ["topology"], ["status"], ["injections"]):
            with self.subTest(fields=fields):
                chosen = {f for name in fields for f in GridDelta.switch_fields(name)}
                self.assertEqual(delta.select(fields), delta.filtered(**{f: f in chosen for f in GridDelta.all_fields()}))
                self.assertEqual(delta.drop(fields), delta.filtered(**{f: False for f in chosen}))

    def test_one_line(self):
        g2 = self._g2(self.g1)
        delta = GridDelta.from_grids(self.g1, g2)
        expected = self.g1.copy()
        expected.deactivate_powerline(5)
        self._check(delta.select(elements={"line": [5]}).apply(self.g1, copy=True), expected)
        # the topology only, of one line: the same here
        self._check(delta.select(["topology", "status"], elements={"line": [5]}).apply(self.g1, copy=True), expected)

    def test_one_substation(self):
        g2 = self._g2(self.g1)
        delta = GridDelta.from_grids(self.g1, g2)
        part = delta.select(["topology", "status"], substations=[self.SUB1], grid=self.g1)
        expected = self.g1.copy()
        expected.change_bus_load(0, self.SUB1 + self.n_sub)
        expected.change_bus1_powerline(self.LINE, self.SUB1 + self.n_sub)  # its end at substation 1 only
        self._check(part.apply(self.g1, copy=True), expected)

    def test_select_then_drop_is_the_whole(self):
        g2 = self._g2(self.g1)
        delta = GridDelta.from_grids(self.g1, g2)
        for kw in ({"fields": ["topology"]}, {"elements": {"line": [5], "load": [1]}},
                   {"fields": ["topology", "status"], "substations": [self.SUB1, self.SUB2], "grid": self.g1},
                   {"fields": ["injections"], "substations": [self.SUB2], "grid": self.g1}):
            with self.subTest(kw=list(kw)):
                for first, second in (("select", "drop"), ("drop", "select")):
                    grid = getattr(delta, first)(**kw).apply(self.g1, copy=True)
                    # the grid given is the one the part is applied to
                    getattr(delta, second)(**(dict(kw, grid=grid) if "grid" in kw else kw)).apply(grid)
                    self._check(grid, g2)

    def test_one_end_of_a_branch(self):
        """line 2 opened in g2, split: its statuses at substation 1 only are those of opening its
        side 1 with the grid's setters, whatever the line-status flags say"""
        for synch in (True, False):
            with self.subTest(synch_status_both_side=synch):
                g1 = self.g1.copy()
                g1.set_synch_status_both_side(synch)
                g2 = g1.copy()
                g2.deactivate_powerline(self.LINE)
                delta = GridDelta.from_grids(g1, g2)
                expected = g1.copy()
                expected.deactivate_powerline_side1(self.LINE)
                part = delta.select(["status"], substations=[self.SUB1], grid=g1, cut_branches="split")
                self._check(part.apply(g1, copy=True), expected)
                # dropping substation 1 keeps its side 2
                expected = g1.copy()
                expected.deactivate_powerline_side2(self.LINE)
                part = delta.drop(["status"], substations=[self.SUB1], grid=g1, cut_branches="split")
                self._check(part.apply(g1, copy=True), expected)

    def _a_b(self, synch):
        """grid_a: line 2 closed, both its ends on busbar 2; grid_b: line 2 open at both ends"""
        grid_a = self.g1.copy()
        grid_a.set_synch_status_both_side(synch)
        grid_a.change_bus1_powerline(self.LINE, self.SUB1 + self.n_sub)
        grid_a.change_bus2_powerline(self.LINE, self.SUB2 + self.n_sub)
        grid_b = grid_a.copy()
        grid_b.deactivate_powerline_side1(self.LINE)
        grid_b.deactivate_powerline_side2(self.LINE)
        line = grid_b.get_lines()[self.LINE]
        self.assertEqual((line.connected1, line.connected2, line.connected_global), (False, False, False))
        return grid_a, grid_b

    def test_line_opened_as_a_whole(self):
        """a line opened at both ends from grid_a to grid_b, cut by a substation: switched as in
        the delta ("delta") or left as in the grid ("grid"), never half open"""
        topo = ["topology", "status"]
        for synch in (True, False):
            with self.subTest(synch_status_both_side=synch):
                grid_a, grid_b = self._a_b(synch)
                a_to_b, b_to_a = GridDelta.from_grids(grid_a, grid_b), GridDelta.from_grids(grid_b, grid_a)
                for sub in (self.SUB1, self.SUB2):
                    # every change but those at sub: the line opened, or left closed
                    self._check(a_to_b.drop(topo, substations=[sub], grid=grid_a).apply(grid_a, copy=True), grid_b)
                    part = a_to_b.drop(topo, substations=[sub], grid=grid_a, cut_branches="grid")
                    self.assertEqual(len(part), 0)
                    # the changes at sub only: the line closed on the busbars of grid_a, or left open
                    self._check(b_to_a.select(topo, substations=[sub], grid=grid_b).apply(grid_b, copy=True), grid_a)
                    part = b_to_a.select(topo, substations=[sub], grid=grid_b, cut_branches="grid")
                    self.assertEqual(len(part), 0)
                    # the same with the line-status fields named one by one, or a kind
                    for fields in (["line"], ["line_status", "line_status1", "line_status2", "topology"], None):
                        part = b_to_a.select(fields, substations=[sub], grid=grid_b)
                        self._check(part.apply(grid_b, copy=True), grid_a)
                    # the line counted with the changes at sub: both constructions agree
                    g1 = a_to_b.drop(topo, substations=[sub], grid=grid_a, cut_branches="grid").apply(grid_a, copy=True)
                    g2 = b_to_a.select(topo, substations=[sub], grid=grid_b, cut_branches="delta").apply(grid_b, copy=True)
                    self._check(g1, g2)
                    # a part and its complement both switch it: one after the other, the whole delta
                    for cut in ("delta", "split"):
                        grid = a_to_b.select(topo, substations=[sub], grid=grid_a, cut_branches=cut).apply(grid_a, copy=True)
                        a_to_b.drop(topo, substations=[sub], grid=grid, cut_branches=cut).apply(grid)
                        self._check(grid, grid_b)

    def test_line_split_on_request(self):
        """cut_branches="split", or a field naming one end alone: one end only, the global status
        following the grid's setters (synch_status_both_side off: closed at substation 1 only)"""
        grid_a, grid_b = self._a_b(False)
        b_to_a = GridDelta.from_grids(grid_b, grid_a)
        expected = grid_b.copy()
        expected.reactivate_powerline_side1(self.LINE)
        expected.change_bus1_powerline(self.LINE, self.SUB1 + self.n_sub)
        line = expected.get_lines()[self.LINE]
        self.assertEqual((line.connected1, line.connected2), (True, False))
        part = b_to_a.select(["topology", "status"], substations=[self.SUB1], grid=grid_b, cut_branches="split")
        self._check(part.apply(grid_b, copy=True), expected)
        part = b_to_a.select(["line_status1", "line_bus1"], substations=[self.SUB1], grid=grid_b)
        self._check(part.apply(grid_b, copy=True), expected)
        with self.assertRaisesRegex(ValueError, "cut_branches"):
            b_to_a.select(["status"], substations=[self.SUB1], grid=grid_b, cut_branches="whole")

    def test_drop_forward_or_select_backward(self):
        """g_t + (delta(t -> t+h) but the topology at a substation) equals g_t+h + (the topology
        at that substation of delta(t+h -> t)), when no branch has its statuses split"""
        g_t = self.g1
        g_th = g_t.copy()
        g_th.change_p_load(0, 11.)
        g_th.change_bus_load(0, self.SUB1 + self.n_sub)
        g_th.change_bus1_powerline(self.LINE, self.SUB1 + self.n_sub)
        # a line opened away from both substations: its statuses are not split
        far = [el.id for el in g_t.get_lines() if {el.sub1_id, el.sub2_id}.isdisjoint({self.SUB1, self.SUB2})][0]
        g_th.deactivate_powerline(far)
        fwd, back = GridDelta.from_grids(g_t, g_th), GridDelta.from_grids(g_th, g_t)
        for sub in (self.SUB1, self.SUB2):
            with self.subTest(sub=sub):
                a = fwd.drop(["topology", "status"], substations=[sub], grid=g_t).apply(g_t, copy=True)
                b = back.select(["topology", "status"], substations=[sub], grid=g_th).apply(g_th, copy=True)
                self._check(a, b)

    def test_refusals(self):
        delta = GridDelta.from_grids(self.g1, self._g2(self.g1))
        with self.assertRaisesRegex(RuntimeError, "needs the grid"):
            delta.select(substations=[self.SUB1])
        with self.assertRaisesRegex(RuntimeError, "unknown element kind"):
            delta.select(elements={"lines": [0]})
        with self.assertRaisesRegex(RuntimeError, "does not exist"):
            delta.select(elements={"line": [10 ** 6]})
        with self.assertRaisesRegex(RuntimeError, "substation 99 does not exist"):
            delta.select(substations=[99], grid=self.g1)
        with self.assertRaisesRegex(ValueError, "unknown switch"):
            delta.select(["no_such_field"])
        # one end's status alone, without the grid
        g2 = self.g1.copy()
        g2.deactivate_powerline(self.LINE)
        with self.assertRaisesRegex(RuntimeError, "keeps some of its statuses"):
            GridDelta.from_grids(self.g1, g2).select(["line_status1"])
        # a grid of another size
        other = build_exotic_full()
        with self.assertRaises(RuntimeError):
            delta.select(substations=[0], grid=other)

    def test_names_kept_for_what_it_writes(self):
        delta = GridDelta.from_grids(self.g1, self._g2(self.g1), store_names=True)
        part = delta.select(elements={"line": [5]})
        self.assertTrue(part.has_names)
        self._check(part.apply(self.g1, copy=True, names_robust=True), part.apply(self.g1, copy=True))


def _entries(delta):
    """{(kind, field, element): value} of a delta (a bus: its (substation, busbar) pair)"""
    st = delta._cpp._get_state()
    header, meta, ids, ints, reals = st[1], st[4], st[5], st[6], st[7]
    out = {}
    for i in range(len(meta) // 3):
        kind, field, dense = meta[3 * i], meta[3 * i + 1], meta[3 * i + 2]
        els = range(header[kind]) if dense else ids[i]
        vals = list(reals[i]) if len(reals[i]) else list(ints[i])
        width = len(vals) // max(len(els), 1)
        for n, el in enumerate(els):
            val = tuple(vals[n * width:(n + 1) * width])
            out[(kind, field, el)] = val[0] if width == 1 else val
    return out


def _same(x, y):
    return x == y or (isinstance(x, float) and isinstance(y, float) and np.isnan(x) and np.isnan(y))


class TestWithout(unittest.TestCase):
    """d_b.without(d_a): the changes of d_b that d_a does not make as well, both from the same
    reference grid. Line 2 goes from substation 1 to substation 2; load 0 is at substation 1,
    load 1 at 2."""
    LINE, SUB1, SUB2 = 2, 1, 2

    def setUp(self):
        self.ref = build_case14_full()
        self.n_sub = self.ref.get_n_sub()

    def _check(self, grid, expected):
        self.assertEqual(compare_network_input(grid, expected, tol=0.), {})

    def _sub1(self, g):
        """the topology of substation 1 changed: load 0 and the end of line 2 there on busbar 2"""
        g.change_bus_load(0, self.SUB1 + self.n_sub)
        g.change_bus1_powerline(self.LINE, self.SUB1 + self.n_sub)

    def _sub2(self, g):
        g.change_bus_load(1, self.SUB2 + self.n_sub)
        g.change_bus2_powerline(self.LINE, self.SUB2 + self.n_sub)

    def test_one_substation_beyond_the_other(self):
        """A changes substation 1, B substations 1 (as A does) and 2: B without A is substation 2,
        on the reference as on A; A without B is empty"""
        grid_a, grid_b, only_2 = self.ref.copy(), self.ref.copy(), self.ref.copy()
        self._sub1(grid_a)
        self._sub1(grid_b)
        self._sub2(grid_b)
        self._sub2(only_2)
        d_a, d_b = GridDelta.from_grids(self.ref, grid_a), GridDelta.from_grids(self.ref, grid_b)
        r = d_b.without(d_a)
        self._check(r.apply(self.ref, copy=True), only_2)
        self._check(r.apply(grid_a, copy=True), grid_b)
        self.assertEqual(r, GridDelta.from_grids(self.ref, only_2))
        self.assertEqual(len(d_a.without(d_b)), 0)
        # a GridDelta like any other
        self._check(r.select(["topology", "status"]).apply(d_a.apply(self.ref, copy=True)), grid_b)

    def test_setpoints(self):
        """a set-point both change to the same value is left out, one they change differently is not"""
        grid_a, grid_b = self.ref.copy(), self.ref.copy()
        grid_a.change_p_load(0, 11.)
        grid_b.change_p_load(0, 11.)
        grid_b.change_q_load(1, 3.)
        d_a, d_b = GridDelta.from_grids(self.ref, grid_a), GridDelta.from_grids(self.ref, grid_b)
        self.assertEqual(d_b.without(d_a).fields(), ["load_q"])
        grid_b.change_p_load(0, 13.)
        r = GridDelta.from_grids(self.ref, grid_b).without(d_a)
        self.assertEqual(sorted(r.fields()), ["load_p", "load_q"])
        self.assertEqual(r.apply(self.ref, copy=True).get_loads()[0].target_p_mw, 13.)

    def test_connection_taken_whole(self):
        """load 0 disconnected in the reference; A reconnects it on busbar 2, B only moves it
        there: A without B reconnects it on busbar 2, not on the busbar of the reference"""
        ref = self.ref
        ref.deactivate_load(0)
        grid_a, grid_b = ref.copy(), ref.copy()
        grid_a.reactivate_load(0)
        grid_a.change_bus_load(0, self.SUB1 + self.n_sub)
        grid_b.change_bus_load(0, self.SUB1 + self.n_sub)
        self.assertFalse(grid_b.get_loads()[0].connected)
        d_a, d_b = GridDelta.from_grids(ref, grid_a), GridDelta.from_grids(ref, grid_b)
        self.assertEqual(d_b.fields(), ["load_bus"])
        self.assertEqual(sorted(d_a.fields()), ["load_bus", "load_status"])
        r = d_a.without(d_b)
        self.assertEqual(sorted(r.fields()), ["load_bus", "load_status"])
        self._check(r.apply(ref, copy=True), grid_a)
        self.assertEqual(len(d_b.without(d_a)), 0)

    def test_fields_written_together(self):
        """the fields one setter writes are taken together: the reactive limits of a static
        generator, a slack participant's weight with its flag"""
        grid_a, grid_b = self.ref.copy(), self.ref.copy()
        sgen = self.ref.get_static_generators()[0]
        grid_a.set_sgen_limits(0, sgen.min_p_mw, sgen.max_p_mw, -10., 10.)
        grid_b.set_sgen_limits(0, sgen.min_p_mw, sgen.max_p_mw, -20., 10.)
        d_a, d_b = GridDelta.from_grids(self.ref, grid_a), GridDelta.from_grids(self.ref, grid_b)
        r = d_b.without(d_a)
        self.assertEqual(sorted(r.fields()), ["sgen_max_q", "sgen_min_q"])
        self._check(r.apply(self.ref, copy=True), grid_b)
        # generator 2 joins the slack in A and in B, with different weights: B without A makes
        # it a participant, with B's weight
        grid_a, grid_b = self.ref.copy(), self.ref.copy()
        join_slack_gen(grid_a, 2, 0.3)
        join_slack_gen(grid_b, 2, 0.6)
        self.assertFalse(self.ref.get_generators()[2].is_slack)
        d_a, d_b = GridDelta.from_grids(self.ref, grid_a), GridDelta.from_grids(self.ref, grid_b)
        r = d_b.without(d_a)
        self.assertIn("gen_can_join_slack", r.fields())
        self._check(r.apply(self.ref, copy=True), grid_b)

    def _one_end_then_both(self, synch):
        ref = self.ref
        ref.set_synch_status_both_side(synch)
        grid_a, grid_b = ref.copy(), ref.copy()
        grid_a.deactivate_powerline_side1(self.LINE)
        grid_b.deactivate_powerline_side1(self.LINE)
        grid_b.deactivate_powerline_side2(self.LINE)
        return ref, grid_a, grid_b

    def test_line_opened_at_one_end_or_both(self):
        """A opens one end of line 2, B both: B without A opens it at both ends ("delta"), leaves
        it closed ("grid"), or opens its other end only ("split")"""
        ref, grid_a, grid_b = self._one_end_then_both(False)
        d_a, d_b = GridDelta.from_grids(ref, grid_a), GridDelta.from_grids(ref, grid_b)
        self._check(d_b.without(d_a).apply(ref, copy=True), grid_b)
        self._check(d_b.without(d_a, cut_branches="delta").apply(ref, copy=True), grid_b)
        self.assertEqual(len(d_b.without(d_a, cut_branches="grid")), 0)
        expected = ref.copy()
        expected.deactivate_powerline_side2(self.LINE)
        self._check(d_b.without(d_a, grid=ref, cut_branches="split").apply(ref, copy=True), expected)
        with self.assertRaisesRegex(RuntimeError, "keeps some of its statuses"):
            d_b.without(d_a, cut_branches="split")
        # with synch_status_both_side, opening one end opens the other: nothing left
        ref, grid_a, grid_b = self._one_end_then_both(True)
        self.assertEqual(len(GridDelta.from_grids(ref, grid_b).without(GridDelta.from_grids(ref, grid_a))), 0)

    def test_random_grids(self):
        """the set-points of d_b that d_a does not hold with the same value are in B without A;
        every set-point it holds is d_b's; it applies to the reference"""
        names = GridDelta.all_fields()
        connection = {i for i, nm in enumerate(names) if nm.split("_", 1)[1] in
                      ("status", "status1", "status2", "bus", "bus1", "bus2")}
        # the fields are listed kind after kind, in the order of the kinds
        offsets, seen = {}, []
        for i, nm in enumerate(names):
            if nm.split("_", 1)[0] not in seen:
                seen.append(nm.split("_", 1)[0])
                offsets[len(seen) - 1] = i
        for seed in range(30):
            with self.subTest(seed=seed):
                rng = np.random.default_rng(seed)
                grid_a, _ = _random_grid(self.ref, rng, 8)
                grid_b, _ = _random_grid(grid_a if seed % 2 else self.ref, rng, 8)
                d_a, d_b = GridDelta.from_grids(self.ref, grid_a), GridDelta.from_grids(self.ref, grid_b)
                r = d_b.without(d_a, grid=self.ref)
                e_a, e_b, e_r = _entries(d_a), _entries(d_b), _entries(r)
                # what d_a does not hold with the same value is there; a field it does hold the
                # same can come along with another field written by the same setter
                for key, val in e_b.items():
                    if offsets[key[0]] + key[1] in connection:
                        continue
                    if key not in e_a or not _same(e_a[key], val):
                        self.assertIn(key, e_r)
                for key, val in e_r.items():
                    if offsets[key[0]] + key[1] not in connection:
                        self.assertIn(key, e_b)
                        self.assertTrue(_same(val, e_b[key]))
                r.apply(self.ref, copy=True)
                self.assertEqual(len(d_b.without(d_b)), 0)
                self.assertEqual(d_b.without(GridDelta.from_grids(self.ref, self.ref)), d_b)

    def test_refusals(self):
        d = GridDelta.from_grids(self.ref, self.ref)
        other = build_exotic_full()
        with self.assertRaisesRegex(RuntimeError, "same structure"):
            d.without(GridDelta.from_grids(other, other))
        with self.assertRaises(TypeError):
            d.without(self.ref)
        with self.assertRaisesRegex(ValueError, "cut_branches"):
            d.without(d, cut_branches="whole")
        flags = self.ref.copy()
        flags.set_synch_status_both_side(not flags.get_synch_status_both_side())
        with self.assertRaisesRegex(RuntimeError, "same structure"):
            d.without(GridDelta.from_grids(flags, flags))


class TestSwitches(unittest.TestCase):
    def test_switched_off_fields_are_what_is_left(self):
        """compare_network_input(apply(g1, d.filtered(S)), g2) reports the fields switched
        off, and nothing switched on"""
        base = build_case14_full()
        names = GridDelta.switch_names()
        for seed in range(40):
            with self.subTest(seed=seed):
                rng = np.random.default_rng(seed)
                g2, _ = _random_grid(base, rng, 8)
                delta = GridDelta.from_grids(base, g2)
                off = {str(nm): False for nm in rng.choice(names, size=int(rng.integers(1, 4)), replace=False)}
                grid = delta.apply(base, copy=True, **off)
                res = compare_network_input(grid, g2, tol=0., what="setpoints")
                off_fields = {f for nm in off for f in GridDelta.switch_fields(nm)}
                allowed = {FIELD_TO_ATTR[f] for f in off_fields}
                # a busbar is written with its status (the coupling), and a station's target
                # follows its line's set-point: reported or not, both are allowed
                for key, attr in list(allowed):
                    if key == "dclines" and attr in ("converters_mode", "p_setpoint_mw"):
                        allowed.add(("stations", "target_p_mw"))
                    # an element's info shows no bus while disconnected: a status left as it
                    # was shows as a bus difference too
                    if attr in ("connected", "connected_global", "connected1", "connected2"):
                        allowed.update({(key, "bus_id"), (key, "bus1_id"), (key, "bus2_id")})
                for key, val in res.items():
                    for el, diffs in val.items():
                        for attr in diffs:
                            attr = attr.replace("stored_", "")
                            if key == "dclines" and "_station_side_" in el:
                                key_attr = ("stations", attr)
                            else:
                                key_attr = (key, attr)
                            self.assertIn(key_attr, allowed, f"{key_attr} reported but not switched off ({off})")
                # each field switched off that the delta holds is still to be applied
                for field in set(delta.fields()) & off_fields:
                    key, attr = FIELD_TO_ATTR[field]
                    if field.endswith(("_bus", "_bus1", "_bus2")) and "regulated" not in field:
                        continue  # may have been carried by a status
                    if _follows_a_flag(delta, field, off_fields):
                        continue  # carried by the flag it follows (GridDelta.filtered)
                    self.assertTrue(reported(res, key, attr), f"{field} switched off but applied ({off})")

    def test_status_on_busbar_off(self):
        """an element whose status changes keeps its busbar"""
        g1 = build_case14_full()
        g2 = g1.copy()
        n_sub = g2.get_n_sub()
        bus1 = g2.get_loads()[0].bus_id
        g2.change_bus_load(0, bus1 + n_sub)
        g2.deactivate_load(0)
        bus3 = g2.get_loads()[3].bus_id
        g2.change_bus_load(3, bus3 + n_sub)       # only moved
        grid = GridDelta.from_grids(g1, g2).apply(g1, copy=True, topology=False)
        self.assertFalse(grid.get_loads()[0].connected)
        self.assertEqual(grid.get_loads().get_bus_id()[0], bus1 + n_sub)
        self.assertEqual(grid.get_loads()[3].bus_id, bus3)

    def test_status_off_busbar_on(self):
        """an element stays as it was, connected or not, and gets the busbar"""
        g1 = build_case14_full()
        g2 = g1.copy()
        n_sub = g2.get_n_sub()
        bus = g2.get_loads()[0].bus_id
        g2.change_bus_load(0, bus + n_sub)
        g2.deactivate_load(0)
        grid = GridDelta.from_grids(g1, g2).apply(g1, copy=True, status=False)
        self.assertTrue(grid.get_loads()[0].connected)
        self.assertEqual(grid.get_loads()[0].bus_id, bus + n_sub)
        # and the other way: disconnected in g1, moved and reconnected in g2: it stays off
        g3 = g1.copy()
        g3.deactivate_powerline(0)
        g4 = g3.copy()
        g4.reactivate_powerline(0)
        g4.change_bus1_powerline(0, g4.get_lines()[0].bus1_id + n_sub)
        # the three statuses of the line (switching off some only may ask for a state the
        # line-status flags do not allow: with synch_status_both_side, an end follows the other)
        grid = GridDelta.from_grids(g3, g4).apply(g3, copy=True, line_status=False, line_status1=False,
                                                  line_status2=False)
        self.assertFalse(grid.get_lines()[0].connected_global)
        self.assertEqual(grid.get_lines().get_bus_id_side_1()[0], g4.get_lines()[0].bus1_id)

    def test_dense_status_and_busbar_sections(self):
        """PR #327: a section that lists every element of its kind may be stored dense, without
        ids. from_grids never does it for a status or a busbar, but a delta read from a file or
        a pickle may: ``filtered`` read the ids only, so a dense status lost the coupling with
        the busbar and a dense busbar was dropped whole. Every load is moved and disconnected,
        so each section has an entry per load and the dense form says the same as the sparse."""
        g1 = build_case14_full()
        g2 = g1.copy()
        n_sub = g2.get_n_sub()
        nb_load = len(g2.get_loads())
        for load_id in range(nb_load):
            g2.change_bus_load(load_id, g2.get_loads()[load_id].bus_id + n_sub)
            g2.deactivate_load(load_id)
        sparse = GridDelta.from_grids(g1, g2)
        self.assertEqual(sparse.fields(), ["load_status", "load_bus"])

        def densified(delta, fields):
            state = list(delta.__getstate__())
            meta, ids = list(state[4]), [list(v) for v in state[5]]
            for name in fields:
                sec = delta.fields().index(name)
                self.assertEqual(ids[sec], list(range(nb_load)))
                meta[3 * sec + 2], ids[sec] = 1, []
            state[4], state[5] = meta, ids
            res = GridDelta()
            res.__setstate__(tuple(state))
            return res

        for fields in (["load_status"], ["load_bus"], ["load_status", "load_bus"]):
            dense = densified(sparse, fields)
            self.assertEqual(compare_network_input(dense.apply(g1, copy=True), g2, tol=0.), {})
            for switches in ({"topology": False}, {"status": False}):
                with self.subTest(dense=fields, switches=switches):
                    expected = sparse.apply(g1, copy=True, **switches)
                    grid = dense.apply(g1, copy=True, **switches)
                    self.assertEqual(compare_network_input(grid, expected, tol=0.), {})
                    self.assertEqual(sorted(dense.filtered(**switches).fields()), sorted(sparse.filtered(**switches).fields()))
        # what the two switches give, in the sparse form: the busbar goes with the status ...
        grid = sparse.apply(g1, copy=True, topology=False)
        self.assertFalse(any(el.connected for el in grid.get_loads()))
        np.testing.assert_array_equal(grid.get_loads().get_bus_id(), g2.get_loads().get_bus_id())
        # ... and is written alone
        grid = sparse.apply(g1, copy=True, status=False)
        self.assertTrue(all(el.connected for el in grid.get_loads()))
        np.testing.assert_array_equal(grid.get_loads().get_bus_id(), g2.get_loads().get_bus_id())

    def test_slack_weight_goes_with_its_membership(self):
        """PR #327: with only part of a unit's slack fields kept (a switch, or the fields of
        ``select`` / ``drop``), a unit the delta puts into the slack was left a member with no
        weight, and one it takes out the other way round.

        Checks that the weight of such a unit follows its membership (``can_join_slack``): kept if
        it is, dropped if it is not, whatever its own switch;
        that a weight changing alone still obeys its own switch; that every way of taking that
        part of the delta gives the same grid; and that the grid it gives is valid."""
        g1 = build_case14_full()
        joins, stays, leaves = 0, 1, 4

        def state(el):
            return (el.is_slack, el.can_join_slack, el.slack_weight)

        before = {gen.id: state(gen) for gen in g1.get_generators()}
        self.assertEqual([before[g][0] for g in (joins, stays, leaves)], [False, True, True])
        self.assertFalse(g1.get_storages()[0].can_join_slack)
        sto_before = state(g1.get_storages()[0])
        g2 = g1.copy()
        join_slack_gen(g2, joins, 0.3)
        join_slack_gen(g2, stays, before[stays][2] + 0.3)   # its weight only
        leave_slack_gen(g2, leaves)
        join_slack_storage(g2, 0, 0.2)
        g2.change_p_load(0, g1.get_loads()[0].target_p_mw + 1.)  # written before the slack
        after = {gen.id: state(gen) for gen in g2.get_generators()}
        sto_after = state(g2.get_storages()[0])
        delta = GridDelta.from_grids(g1, g2)

        def slack(grid):
            res = {f"gen {gen.id}": state(gen) for gen in grid.get_generators() if gen.id in (joins, stays, leaves)}
            res["storage"] = state(grid.get_storages()[0])
            return res

        cases = {
            # the memberships without the weights: who is in the slack changes, each with the
            # weight that makes it so; the unit that stays in keeps its own weight
            ("gen_slack_weight", "storage_slack_weight"): {
                f"gen {joins}": after[joins], f"gen {stays}": before[stays], f"gen {leaves}": after[leaves],
                "storage": sto_after},
            # the weights without the memberships: nobody joins or leaves, the unit that stays
            # in gets its new weight
            ("gen_can_join_slack", "storage_can_join_slack"): {
                f"gen {joins}": before[joins], f"gen {stays}": after[stays], f"gen {leaves}": before[leaves],
                "storage": sto_before},
        }
        for off, expected in cases.items():
            switches = {name: False for name in off}
            kept = [field for field in delta.fields() if field not in off]
            ways = {"apply": lambda: delta.apply(g1, copy=True, **switches),
                    "filtered": lambda: delta.filtered(**switches).apply(g1, copy=True),
                    "drop": lambda: delta.drop(fields=list(off)).apply(g1, copy=True),
                    "select": lambda: delta.select(fields=kept).apply(g1, copy=True)}
            for way, run in ways.items():
                with self.subTest(off=off, way=way):
                    grid = run()
                    self.assertEqual(slack(grid), expected)
                    self.assertEqual(grid.get_loads()[0].target_p_mw, g2.get_loads()[0].target_p_mw)
                    grid.check_grid()

    def test_standby_thresholds_go_with_the_flag(self):
        """An SVC's standby thresholds are written from its standby flag (set_svc_standby stores
        them NaN where the flag is off): with the flag changing and a threshold switched off,
        the delta asked for a combination no setter writes, and apply raised once the grid
        was partly written. The thresholds now go with the flag, as a unit's slack weight goes
        with its membership."""
        g1 = build_case14_full()
        self.assertTrue(g1.get_svcs()[0].standby)
        g2 = g1.copy()
        g2.set_svc_standby([False], np.full(1, np.nan), np.full(1, np.nan), np.full(1, np.nan), np.full(1, np.nan))
        thresholds = ["svc_standby_low_vm", "svc_standby_high_vm", "svc_standby_low_target_vm",
                      "svc_standby_high_target_vm"]

        def standby(grid):
            svc = grid.get_svcs()[0]
            return (svc.standby, svc.standby_low_vm_pu, svc.standby_high_vm_pu,
                    svc.standby_low_target_vm_pu, svc.standby_high_target_vm_pu)

        for g_from, g_to in ((g1, g2), (g2, g1)):
            delta = GridDelta.from_grids(g_from, g_to)
            for off in thresholds:
                with self.subTest(standby_to=g_to.get_svcs()[0].standby, off=off):
                    # the flag kept: every threshold goes with it
                    grid = delta.apply(g_from, copy=True, **{off: False})
                    np.testing.assert_equal(standby(grid), standby(g_to))
                    # the flag switched off: none does
                    grid = delta.apply(g_from, copy=True, **{off: False, "svc_standby": False})
                    np.testing.assert_equal(standby(grid), standby(g_from))

    def test_slack_fields_written_together_by_without(self):
        """B without A keeps a unit's slack fields whole when one of them differs: the unit
        joins with B's weight, not A's, and with B's membership"""
        ref = build_case14_full()
        grid_a, grid_b = ref.copy(), ref.copy()
        grid_a.set_load_can_join_slack(0, True)
        grid_a.set_load_slack_weight(0, 0.3)
        grid_b.set_load_can_join_slack(0, True)
        grid_b.set_load_slack_weight(0, 0.6)
        grid_b.set_load_slack_status(0, SlackStatus.AT_LOWER_BOUND)
        d_a, d_b = GridDelta.from_grids(ref, grid_a), GridDelta.from_grids(ref, grid_b)
        r = d_b.without(d_a)
        self.assertEqual(sorted(r.fields()), ["load_can_join_slack", "load_slack_status", "load_slack_weight"])
        load = r.apply(ref, copy=True).get_loads()[0]
        self.assertEqual((load.can_join_slack, load.slack_weight, load.slack_status),
                         (True, 0.6, SlackStatus.AT_LOWER_BOUND))

    def test_unknown_switch(self):
        g1 = build_case14_full()
        with self.assertRaisesRegex(Exception, "unknown switch"):
            GridDelta.from_grids(g1, g1.copy()).filtered(load_x=False)



def _as_arrays(delta):
    """What `delta` holds, as GridDelta.from_arrays takes it: {field: (ids, values)}, a
    (substation, busbar) pair as the grid bus id it stands for"""
    _, header, vtypes, _, meta, ids, ints, reals = delta._cpp._get_state()[:8]
    counts, n_sub = header[:11], header[11]
    res = {}
    for sec, name in enumerate(delta.fields()):
        kind, dense = meta[3 * sec], meta[3 * sec + 2]
        el_ids = np.arange(counts[kind]) if dense else np.asarray(ids[sec])
        vtype = vtypes[sec]
        if vtype == 0:  # REAL
            vals = np.asarray(reals[sec], dtype=float)
        elif vtype == 4:  # BUS: (substation, busbar) pairs
            pairs = np.asarray(ints[sec]).reshape(-1, 2)
            vals = np.where(pairs[:, 1] < 0, -1, pairs[:, 0] + (pairs[:, 1] - 1) * n_sub)
        else:
            vals = np.asarray(ints[sec])
        res[name] = (el_ids, vals)
    return res


class TestFromArrays(unittest.TestCase):
    """GridDelta.from_arrays: the values from_grids finds, given as arrays, make the same delta"""

    def _check(self, g1, g2):
        expected = GridDelta.from_grids(g1, g2)
        delta = GridDelta.from_arrays(g1, _as_arrays(expected))
        self.assertEqual(delta, expected)
        self.assertEqual(compare_network_input(delta.apply(g1, copy=True), g2, tol=0.), {})

    def _check_each_mutation(self, base):
        rng = np.random.default_rng(0)
        for key, field, mutate in MUTS:
            with self.subTest(key=key, field=field):
                g2 = base.copy()
                if not mutate(g2, rng):
                    continue
                self._check(base, g2)
                self._check(g2, base)

    def test_each_mutation_case14(self):
        self._check_each_mutation(build_case14_full())

    def test_each_mutation_exotic(self):
        self._check_each_mutation(build_exotic_full())

    def test_random(self):
        for build in (build_case14_full, build_exotic_full):
            base = build()
            for seed in range(30):
                with self.subTest(grid=build.__name__, seed=seed):
                    rng = np.random.default_rng(seed)
                    g1, _ = _random_grid(base, rng, 4)
                    g2, _ = _random_grid(g1, rng, 10)
                    self._check(g1, g2)

    def test_set_points_as_the_setters_give_them(self):
        g1 = build_case14_full()
        g2 = g1.copy()
        g2.change_p_load(3, 12.5)
        g2.change_p_load(1, 7.)
        g2.deactivate_gen(2)
        g2.change_bus2_powerline(4, g2.get_lines()[4].bus2_id + g2.get_n_sub())
        sub2 = g2.get_lines()[4].sub2_id
        delta = GridDelta.from_arrays(g1, {
            "load_p": (np.array([3, 1]), np.array([12.5, 7.])),  # any order
            "gen_status": (np.array([2]), np.array([False])),
            "line_bus2": (np.array([4]), np.array([2])),
        })
        self.assertEqual(delta.fields(), ["load_p", "gen_status", "line_bus2"])
        self.assertEqual(len(delta), 4)
        self.assertEqual(g2.get_lines()[4].bus2_id, sub2 + g2.get_n_sub())
        self.assertEqual(compare_network_input(delta.apply(g1, copy=True), g2, tol=0.), {})

    def test_numpy_dtypes(self):
        """ids of any integer dtype, values of any numeric or boolean dtype, Python lists too"""
        grid = build_case14_full()
        expected = GridDelta.from_arrays(grid, {"load_p": (np.array([1, 3]), np.array([2., 5.])),
                                                "gen_status": (np.array([0, 2]), np.array([True, False])),
                                                "trafo_ratio_tap": (np.array([1]), np.array([0]))})
        for ids_dtype in (np.int8, np.int32, np.int64, np.uint16, np.uint64):
            for p_dtype, status_dtype, tap_dtype in [(np.float32, np.int8, np.int32), (np.int64, bool, np.float64)]:
                with self.subTest(ids=ids_dtype, p=p_dtype, status=status_dtype, tap=tap_dtype):
                    delta = GridDelta.from_arrays(grid, {
                        "load_p": (np.array([1, 3], dtype=ids_dtype), np.array([2, 5], dtype=p_dtype)),
                        "gen_status": (np.array([0, 2], dtype=ids_dtype), np.array([1, 0], dtype=status_dtype)),
                        "trafo_ratio_tap": (np.array([1], dtype=ids_dtype), np.array([0], dtype=tap_dtype)),
                    })
                    self.assertEqual(delta, expected)
        lists = GridDelta.from_arrays(grid, {"load_p": ([1, 3], [2., 5.]), "gen_status": ([0, 2], [True, False]),
                                             "trafo_ratio_tap": ([1], [0])})
        self.assertEqual(lists, expected)

    def test_columns_of_a_time_series(self):
        """the values of one step as a time series holds them: a row of a 2-d array, or a column,
        a strided view of it, the same as their contiguous copies"""
        grid = build_case14_full()
        n = len(grid.get_loads())
        ids = np.arange(n)[::-1]
        p_by_step = np.arange(3. * n).reshape(3, n)  # step x load
        p_by_load = np.asfortranarray(p_by_step.T)   # load x step
        for step in range(3):
            with self.subTest(step=step):
                expected = GridDelta.from_arrays(grid, {"load_p": (ids.copy(), p_by_step[step].copy())})
                self.assertFalse(p_by_step[:, step].flags.c_contiguous)
                self.assertEqual(GridDelta.from_arrays(grid, {"load_p": (ids, p_by_step[step])}), expected)
                self.assertEqual(GridDelta.from_arrays(grid, {"load_p": (ids, p_by_load[:, step])}), expected)
                applied = expected.apply(grid, copy=True)
                p = np.empty(n)
                p[ids] = p_by_step[step]  # load ids[k] takes the k-th value
                self.assertEqual([el.target_p_mw for el in applied.get_loads()], p.tolist())

    def test_ids_that_are_not_int32_are_refused_not_cast(self):
        grid = build_case14_full()
        for ids, message in [(np.array([0.0]), "are float64, not integers"),
                             (np.array([True]), "are bool, not integers"),
                             (np.array([2 ** 32]), "names id 4294967296, out of range"),
                             (np.array([2 ** 63], dtype=np.uint64), "out of range")]:
            with self.subTest(ids=ids):
                with self.assertRaisesRegex(RuntimeError, message):
                    GridDelta.from_arrays(grid, {"load_p": (ids, np.ones(len(ids)))})

    def test_every_element_is_dense_but_statuses_and_busbars(self):
        grid = build_case14_full()
        n = len(grid.get_loads())
        delta = GridDelta.from_arrays(grid, {"load_p": (np.arange(n), np.ones(n)),
                                             "load_status": (np.arange(n), np.ones(n))})
        _, _, _, _, meta, ids, _, _ = delta._cpp._get_state()[:8]
        self.assertEqual(meta[2::3], [0, 1])  # load_status, load_p: in the order of the field table
        self.assertEqual(ids[0], list(range(n)))

    def test_nothing(self):
        grid = build_case14_full()
        for values in ({}, {"load_p": (np.array([]), np.array([]))}):
            delta = GridDelta.from_arrays(grid, values)
            self.assertEqual(len(delta), 0)
            self.assertEqual(compare_network_input(delta.apply(grid, copy=True), grid, tol=0.), {})

    def test_made_for_its_grid(self):
        grid = build_case14_full()
        delta = GridDelta.from_arrays(grid, {"load_p": (np.array([0]), np.array([1.]))})
        with self.assertRaisesRegex(RuntimeError, "other elements"):
            delta.apply(build_exotic_full())
        flipped = grid.copy()
        flipped.set_ignore_status_global(not grid.get_ignore_status_global())
        with self.assertRaisesRegex(RuntimeError, "line-status flags"):
            delta.apply(flipped)

    def test_refusals(self):
        grid = build_case14_full()
        n_load = len(grid.get_loads())
        n_busbar = grid._max_nb_bus_per_sub
        n_bus = grid.get_n_sub() * n_busbar
        for values, message in [
            ({"load_x": (np.array([0]), np.array([1.]))}, "no field is named 'load_x'"),
            ({"load_p": (np.array([0, 1]), np.array([1.]))}, "load_p has 2 ids and 1 values"),
            ({"load_p": (np.array([n_load]), np.array([1.]))}, f"names load {n_load}, the grid has {n_load}"),
            ({"load_p": (np.array([-1]), np.array([1.]))}, "names load -1"),
            ({"load_p": (np.array([2, 0, 2]), np.array([1., 2., 3.]))}, "gives load 2 twice"),
            ({"load_status": (np.array([0]), np.array([2]))}, "is not a boolean"),
            ({"shunt_section_count": (np.array([0]), np.array([1.5]))}, "is not an integer"),
            ({"shunt_section_count": (np.array([0]), np.array([np.nan]))}, "is not an integer"),
            ({"trafo_ratio_tap": (np.array([0]), np.array([2.0 ** 31]))}, "is not an integer"),
            ({"load_bus": (np.array([0]), np.array([0]))}, "is not a busbar"),
            ({"line_bus1": (np.array([0]), np.array([n_busbar + 1]))}, "is not a busbar"),
            ({"gen_regulated_bus": (np.array([0]), np.array([n_bus]))}, "is not a bus of the grid"),
            ({"gen_regulated_bus": (np.array([0]), np.array([-2]))}, "is not a bus of the grid"),
        ]:
            with self.subTest(values=values):
                with self.assertRaisesRegex(RuntimeError, message):
                    GridDelta.from_arrays(grid, values)

    def test_no_substation_id(self):
        from lightsim2grid.tests._exotic_elements_case_ls import build_exotic_elements_case_grid
        with self.assertRaisesRegex(RuntimeError, "no substation id"):
            GridDelta.from_arrays(build_exotic_elements_case_grid(), {})

    def _off(self, grid):
        """load 0 and line 1 disconnected, with no busbar"""
        return GridDelta.from_arrays(grid, {
            "load_status": (np.array([0]), np.array([0])), "load_bus": (np.array([0]), np.array([-1])),
            "line_status": (np.array([1]), np.array([0])), "line_status1": (np.array([1]), np.array([0])), "line_status2": (np.array([1]), np.array([0])), "line_bus1": (np.array([1]), np.array([-1])),
        }).apply(grid, copy=True)

    def test_an_end_connected_without_a_busbar_is_refused_by_apply(self):
        """from_grids never makes one (a connected end has a busbar), given values can: a
        reconnection without a busbar connected the element nowhere, a busbar of -1 on a
        connected end left the grid partly modified"""
        grid = build_case14_full()
        off = self._off(grid)
        self.assertEqual(off.get_loads()[0].bus_id, -1)
        self.assertEqual(off.get_lines()[1].bus1_id, -1)
        all_on = {"line_status": (np.array([1]), np.array([1])), "line_status1": (np.array([1]), np.array([1])), "line_status2": (np.array([1]), np.array([1]))}
        for base, values, message in [
            (off, {"load_status": (np.array([0]), np.array([1]))}, "load 0 would be connected with no busbar"),
            (grid, {"load_bus": (np.array([0]), np.array([-1]))}, "load 0 would be connected with no busbar"),
            (off, all_on, r"line 1 would be connected with no busbar \(its bus1 is -1\)"),
            (grid, {"trafo_bus2": (np.array([0]), np.array([-1]))}, "trafo 0 would be connected with no busbar"),
        ]:
            with self.subTest(values=values):
                target = base.copy()
                delta = GridDelta.from_arrays(target, {**values, "load_p": (np.array([2]), np.array([1.]))})
                with self.assertRaisesRegex(RuntimeError, message):
                    delta.apply(target)
                self.assertEqual(compare_network_input(target, base, tol=0.), {})
        # with their busbars, the same reconnections are fine
        back = GridDelta.from_arrays(off, {"load_status": (np.array([0]), np.array([1])), "load_bus": (np.array([0]), np.array([1])),
                                           **all_on, "line_bus1": (np.array([1]), np.array([1]))}).apply(off, copy=True)
        self.assertTrue(back.get_loads()[0].connected)
        self.assertTrue(back.get_lines()[1].connected1)

    def test_a_field_its_setter_cannot_reach_is_refused_and_nothing_changes(self):
        """a branch's three statuses are written together: one given alone keeps the others
        of the grid, a combination its setters may not reach from there. apply used to throw
        once part of the delta was written"""
        grid = build_case14_full()
        off = self._off(grid)
        for base, values in [(grid, {"line_status": (np.array([1]), np.array([0]))}),
                             (off, {"line_status1": (np.array([1]), np.array([1])), "line_bus1": (np.array([1]), np.array([1]))})]:
            with self.subTest(values=values):
                target = base.copy()
                delta = GridDelta.from_arrays(target, {"load_p": (np.array([2]), np.array([1.])), **values})
                with self.assertRaisesRegex(RuntimeError, "could not be given its value.*Nothing was changed"):
                    delta.apply(target)
                self.assertEqual(compare_network_input(target, base, tol=0.), {})

    def test_a_value_the_element_cannot_take_is_refused_by_apply(self):
        grid = build_case14_full()
        delta = GridDelta.from_arrays(grid, {"load_p": (np.array([0]), np.array([3.])), "trafo_ratio_tap": (np.array([0]), np.array([1000]))})
        before = grid.copy()
        with self.assertRaisesRegex(RuntimeError, "cannot be given the ratio_tap 1000"):
            delta.apply(grid)
        self.assertEqual(compare_network_input(grid, before, tol=0.), {})


class TestReadArrays(unittest.TestCase):
    """GridDelta.read_arrays: every field of every element, as from_arrays takes them"""

    def test_every_field_of_every_element(self):
        grid = build_exotic_full()
        values = GridDelta.read_arrays(grid)
        self.assertEqual(sorted(values), sorted(GridDelta.all_fields()))
        for kind in GridDeltaCPP.kind_names():
            sizes = {len(values[f"{kind}_{field}"][0]) for field in GridDeltaCPP.kind_fields(kind)}
            self.assertEqual(len(sizes), 1, kind)
            for field in GridDeltaCPP.kind_fields(kind):
                ids, vals = values[f"{kind}_{field}"]
                np.testing.assert_array_equal(ids, np.arange(len(ids)))
                self.assertEqual(len(vals), len(ids))

    def test_the_values_from_grids_finds(self):
        """the values a delta from_grids(g1, g2) holds are those read_arrays reads in g2"""
        for base in (build_case14_full(), build_exotic_full()):
            rng = np.random.default_rng(0)
            for key, field, mutate in MUTS:
                g2 = base.copy()
                if not mutate(g2, rng):
                    continue
                with self.subTest(key=key, field=field):
                    read = GridDelta.read_arrays(g2)
                    for name, (ids, vals) in _as_arrays(GridDelta.from_grids(base, g2)).items():
                        np.testing.assert_array_equal(read[name][1][ids], vals, err_msg=name)

    def _check(self, g1, g2):
        delta = GridDelta.from_arrays(g1, GridDelta.read_arrays(g2))
        self.assertEqual(compare_network_input(delta.apply(g1, copy=True), g2, tol=0.), {})

    def test_from_arrays_of_a_grid_turns_another_into_it(self):
        for base in (build_case14_full(), build_exotic_full()):
            rng = np.random.default_rng(0)
            for key, field, mutate in MUTS:
                g2 = base.copy()
                if not mutate(g2, rng):
                    continue
                with self.subTest(key=key, field=field):
                    self._check(base, g2)
                    self._check(g2, base)

    def test_random(self):
        for build in (build_case14_full, build_exotic_full):
            base = build()
            for seed in range(30):
                with self.subTest(grid=build.__name__, seed=seed):
                    rng = np.random.default_rng(seed)
                    g1, _ = _random_grid(base, rng, 4)
                    g2, _ = _random_grid(g1, rng, 10)
                    self._check(g1, g2)
                    self._check(g2, g1)

    def test_its_own_values_change_nothing(self):
        grid = build_exotic_full()
        before = grid.copy()
        GridDelta.from_arrays(grid, GridDelta.read_arrays(grid)).apply(grid)
        self.assertEqual(compare_network_input(grid, before, tol=0.), {})


class TestParameters(unittest.TestCase):
    """GridDelta.parameters: per element, what a delta cannot change and from_grids requires the same"""

    def test_one_entry_per_element(self):
        grid = build_exotic_full()
        values = GridDelta.read_arrays(grid)
        parameters = GridDelta.parameters(grid)
        self.assertEqual(sorted(parameters), sorted(GridDeltaCPP.kind_names()))
        for kind, (offsets, vals) in parameters.items():
            nb = len(values[f"{kind}_{GridDeltaCPP.kind_fields(kind)[0]}"][0])
            self.assertEqual(len(offsets), nb + 1, kind)
            self.assertEqual(offsets[0], 0)
            self.assertTrue((np.diff(offsets) >= 0).all())
            self.assertEqual(offsets[-1], len(vals))

    def _differ(self, g1, g2):
        """{kind: elements whose parameters differ}"""
        res = {}
        p1, p2 = GridDelta.parameters(g1), GridDelta.parameters(g2)
        for kind, (o1, v1) in p1.items():
            o2, v2 = p2[kind]
            ids = [i for i in range(len(o1) - 1)
                   if not np.array_equal(v1[o1[i]:o1[i + 1]], v2[o2[i]:o2[i + 1]], equal_nan=True)]
            if ids:
                res[kind] = ids
        return res

    def test_set_points_are_not_parameters(self):
        for build in (build_case14_full, build_exotic_full):
            base = build()
            for seed in range(10):
                with self.subTest(grid=build.__name__, seed=seed):
                    g2, _ = _random_grid(base, np.random.default_rng(seed), 10)
                    self.assertEqual(self._differ(base, g2), {})

    def test_what_from_grids_refuses(self):
        g1 = build_case14_full()
        g2 = g1.copy()
        g2.set_trafo_ratio_tap_changer(RATIO_TAP_TRAFO, -2, 0, [0.9, 0.95, 1., 1.05, 1.1], *([[0.] * 5] * 4))
        with self.assertRaisesRegex(RuntimeError, f"structure of trafo {RATIO_TAP_TRAFO}"):
            GridDelta.from_grids(g1, g2, tol=0.)
        self.assertEqual(self._differ(g1, g2), {"trafo": [RATIO_TAP_TRAFO]})

    def test_branch_impedances_are_not_parameters(self):
        """a branch's impedance and shunt admittances, and a transformer's neutral ratio, are
        fields of a delta (see TestBranchParameters)"""
        grid = build_case14_full()
        offsets, vals = GridDelta.parameters(grid)["line"]
        self.assertEqual(len(vals), 0)
        g2 = grid.copy()
        el = g2.get_lines()[3]
        g2.update_one_powerline_parameters(3, el.r_pu * 1.1, el.x_pu, el.h1_pu, el.h2_pu)
        trafos = g2.get_trafos()
        g2.update_one_trafo_parameters_full(RATIO_TAP_TRAFO, trafos.get_neutral_r_pu()[RATIO_TAP_TRAFO] * 1.1,
                                            trafos.get_neutral_x_pu()[RATIO_TAP_TRAFO],
                                            trafos.get_neutral_h1_pu()[RATIO_TAP_TRAFO],
                                            trafos.get_neutral_h2_pu()[RATIO_TAP_TRAFO])
        g2.change_trafo_neutral_ratio(PHASE_TAP_TRAFO, trafos.get_neutral_ratio()[PHASE_TAP_TRAFO] * 1.01)
        self.assertEqual(self._differ(grid, g2), {})

    def test_without_substations(self):
        """the substations are the grid's to give (get_subid ...): not among the parameters"""
        grid = build_case14_full()
        offsets, vals = GridDelta.parameters(grid)["load"]
        self.assertEqual(len(vals), 0)
        self.assertEqual(offsets.tolist(), [0] * (len(grid.get_loads()) + 1))


if __name__ == "__main__":
    unittest.main()
