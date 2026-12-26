# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""`init_from_pypowsybl(detailed_topology=...)`: the switches of a pypowsybl
grid, read into the model, must put every element exactly where pypowsybl's
bus view puts it -- when the grid is loaded and after any switch is operated
on both sides."""

import os
import pickle
import tempfile
import unittest
import warnings

import numpy as np
import pandas as pd
import pypowsybl.network as pn

from lightsim2grid.network import init_from_pypowsybl, LSGrid
from lightsim2grid.network.compare_lsgrid import compare_network_input
from lightsim2grid.network.from_pypowsybl._aux_add_detailed_topology import _aux_scan_detailed_topology
from lightsim2grid.elements import SlackStatus, SwitchKind, TerminalKind


def _load(net, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return init_from_pypowsybl(net, **kwargs)


def _flat(grid):
    return np.full(grid.total_bus(), grid.get_init_vm_pu(), dtype=complex)


def _element_buses(grid, net):
    """{(kind, pypowsybl id): (connected, bus)} as the model sees it and as
    pypowsybl's bus view sees it. The model's elements are in sorted-id order
    (sort_index=True), like the frames here."""
    ls, pp = {}, {}
    for kind, els, df in [("gen", grid.get_generators(), net.get_generators()),
                          ("load", grid.get_loads(), net.get_loads()),
                          ("shunt", grid.get_shunts(), net.get_shunt_compensators()),
                          ("svc", grid.get_svcs(), net.get_static_var_compensators()),
                          ("storage", grid.get_storages(), net.get_batteries())]:
        df = df.sort_index()
        assert len(els) == df.shape[0], kind
        for el, (pid, row) in zip(els, df.iterrows()):
            ls[(kind, pid)] = (bool(el.connected), int(el.bus_id))
            pp[(kind, pid)] = (bool(row["connected"]), str(row["bus_id"]))
    for kind, els, df in [("line", grid.get_lines(), net.get_lines()),
                          ("trafo", grid.get_trafos(), net.get_2_windings_transformers())]:
        df = df.sort_index()
        assert len(els) == df.shape[0], kind
        for el, (pid, row) in zip(els, df.iterrows()):
            ls[(kind + "1", pid)] = (bool(el.connected1), int(el.bus1_id))
            ls[(kind + "2", pid)] = (bool(el.connected2), int(el.bus2_id))
            pp[(kind + "1", pid)] = (bool(row["connected1"]), str(row["bus1_id"]))
            pp[(kind + "2", pid)] = (bool(row["connected2"]), str(row["bus2_id"]))
    df_dc = net.get_hvdc_lines().sort_index()
    stations = pd.concat([net.get_vsc_converter_stations(), net.get_lcc_converter_stations()])
    for el, (pid, row) in zip(grid.get_dclines(), df_dc.iterrows()):
        for side, st_id in ((1, row["converter_station1_id"]), (2, row["converter_station2_id"])):
            st = stations.loc[st_id]
            ls[(f"hvdc{side}", pid)] = (bool(getattr(el, f"connected{side}")), int(getattr(el, f"bus{side}_id")))
            pp[(f"hvdc{side}", pid)] = (bool(st["connected"]), str(st["bus_id"]))
    return ls, pp


def _check_same_partition(test, grid, net, what="", synched=False):
    """Every element is connected on both sides or on neither, and the buses
    of the model are the buses of pypowsybl, up to a renaming.

    pypowsybl keeps a branch half-open (one end connected, the other not);
    lightsim2grid does too with ``keep_half_open_lines=True``, but by default
    (``synched``) it mirrors the two ends and a branch with one end off is off
    on both -- the rule the topology vector already applies."""
    ls, pp = _element_buses(grid, net)
    ls2pp, pp2ls = {}, {}
    for key in ls:
        kind, pid = key
        expected = pp[key][0]
        if synched and kind[:-1] in ("line", "trafo"):
            expected = pp[(kind[:-1] + "1", pid)][0] and pp[(kind[:-1] + "2", pid)][0]
        test.assertEqual(ls[key][0], expected, f"{what}: {key} connected in the model: {ls[key][0]}, expected {expected} (pypowsybl: {pp[key][0]})")
        if not ls[key][0]:
            continue
        b_ls, b_pp = ls[key][1], pp[key][1]
        test.assertEqual(ls2pp.setdefault(b_ls, b_pp), b_pp, f"{what}: model bus {b_ls} holds two pypowsybl buses ({key})")
        test.assertEqual(pp2ls.setdefault(b_pp, b_ls), b_ls, f"{what}: pypowsybl bus {b_pp} is split in the model ({key})")
    return ls2pp


def _operable(grid):
    return [sw for sw in grid.get_switches() if sw.kind != SwitchKind.INTERNAL_CONNECTION]


class TestFourSubstations(unittest.TestCase):
    """The node-breaker example grid (5 voltage levels, 59 switches, 6 busbar
    sections, HVDC lines, an SVC, a shunt). Two synchronous islands, so the
    main-component clean-up is off: every element is compared."""

    def setUp(self):
        self.net = pn.create_four_substations_node_breaker_network()
        # half-open branches kept, as pypowsybl keeps them: the per-side comparison is exact
        self.grid = _load(self.net, detailed_topology=True, only_main_component=False, keep_half_open_lines=True)

    def test_declared(self):
        grid, net = self.grid, self.net
        assert grid.has_detailed_topology()
        assert len(grid.get_switches()) == net.get_switches().shape[0]
        assert len(grid.get_busbar_sections()) == net.get_busbar_sections().shape[0]
        assert len(grid.get_substations()) == net.get_voltage_levels().shape[0]
        # switch and busbar-section names are the pypowsybl ids
        assert sorted(sw.name for sw in grid.get_switches()) == sorted(net.get_switches().index)
        assert sorted(b.name for b in grid.get_busbar_sections()) == sorted(net.get_busbar_sections().index)
        # each switch belongs to its voltage level, in voltage-level order
        vls = list(net.get_voltage_levels().sort_index().index)
        sw = net.get_switches()
        for s in grid.get_switches():
            assert vls[s.sub_id] == sw.loc[s.name, "voltage_level_id"]
            assert s.open == bool(sw.loc[s.name, "open"])
        # every terminal of a node-breaker grid is described
        assert all(el.node_id >= 0 for el in grid.get_generators())
        assert all(el.node1_id >= 0 and el.node2_id >= 0 for el in grid.get_lines())
        assert all(el.node1_id >= 0 and el.node2_id >= 0 for el in grid.get_dclines())
        assert all(el.node_id >= 0 for el in grid.get_svcs())

    def test_initial_state_matches_bus_view(self):
        _check_same_partition(self, self.grid, self.net, "initial state")

    def test_busbar_sections_match(self):
        ls2pp = _check_same_partition(self, self.grid, self.net)
        pp_bbs = self.net.get_busbar_sections(all_attributes=True)
        for b in self.grid.get_busbar_sections():
            assert b.connected == bool(pp_bbs.loc[b.name, "connected"]), b.name
            if b.connected and b.bus_id in ls2pp:
                assert ls2pp[b.bus_id] == pp_bbs.loc[b.name, "bus_id"], b.name

    def test_capacity(self):
        scan = _aux_scan_detailed_topology(self.net, True)
        buses_per_vl = self.net.get_buses().groupby("voltage_level_id").size().max()
        expected = max(int(scan.bound_per_vl.max()), int(buses_per_vl))
        assert self.grid.get_substations()[0].nb_max_busbars == expected
        # the bound is what the rule allows: sections + branch ends, capped by the feeders
        assert expected >= buses_per_vl
        # a capacity below it is refused
        with self.assertRaises(RuntimeError):
            _load(self.net, detailed_topology=True, n_busbar_per_sub=1)

    def test_random_switches_follow_pypowsybl(self):
        grid, net = self.grid, self.net
        rng = np.random.default_rng(0)
        switches = _operable(grid)
        state = {sw.id: sw.open for sw in switches}
        for it in range(50):
            sw = switches[int(rng.integers(len(switches)))]
            new_open = not state[sw.id]
            assert grid.set_switch_open(sw.id, new_open)
            net.update_switches(id=sw.name, open=new_open)
            state[sw.id] = new_open
            _check_same_partition(self, grid, net, f"iteration {it}, switch {sw.name} open={new_open}")

    def test_mirrored_ends_by_default(self):
        """Without keep_half_open_lines, a branch whose one end loses its bus
        goes off on both ends (as with the topology vector); pypowsybl keeps
        the other end. The comparison knows the rule."""
        net = pn.create_four_substations_node_breaker_network()
        grid = _load(net, detailed_topology=True, only_main_component=False)
        rng = np.random.default_rng(3)
        switches = _operable(grid)
        state = {sw.id: sw.open for sw in switches}
        for it in range(30):
            sw = switches[int(rng.integers(len(switches)))]
            new_open = not state[sw.id]
            grid.set_switch_open(sw.id, new_open)
            net.update_switches(id=sw.name, open=new_open)
            state[sw.id] = new_open
            _check_same_partition(self, grid, net, f"iteration {it}, switch {sw.name} open={new_open}", synched=True)
        # and one concrete case: the far end's disconnector of a line
        net = pn.create_four_substations_node_breaker_network()
        grid = _load(net, detailed_topology=True, only_main_component=False)
        sw = [s for s in grid.get_switches() if s.name == "S3VL1_BBS_LINES3S4_DISCONNECTOR"][0]
        grid.set_switch_open(sw.id, True)
        net.update_switches(id=sw.name, open=True)
        line = [el for el in grid.get_lines() if el.name == "LINE_S3S4"][0]
        assert not line.connected_global and not line.connected1 and not line.connected2
        pp = net.get_lines().loc["LINE_S3S4"]
        assert bool(pp["connected1"]) != bool(pp["connected2"])  # half-open in pypowsybl

    def test_bulk_update(self):
        grid, net = self.grid, self.net
        switches = _operable(grid)
        chosen = switches[::7]
        has_changed = np.zeros(len(grid.get_switches()), dtype=bool)
        new_open = np.zeros(len(grid.get_switches()), dtype=bool)
        for sw in chosen:
            has_changed[sw.id] = True
            new_open[sw.id] = not sw.open
            net.update_switches(id=sw.name, open=not sw.open)
        grid.update_switches(has_changed, new_open)
        _check_same_partition(self, grid, net, "bulk update")

    def test_pickle_binary_then_switch(self):
        grid, net = self.grid, self.net
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            grid.save_binary(path)
            others = [pickle.loads(pickle.dumps(grid)), LSGrid.load_binary(path), grid.copy()]
        coupler = [sw for sw in grid.get_switches() if sw.name == "S1VL2_COUPLER"][0]
        assert not coupler.open
        net.update_switches(id="S1VL2_COUPLER", open=True)
        for g in [grid] + others:
            assert g.set_switch_open(coupler.id, True)
            _check_same_partition(self, g, net, "coupler opened after a round trip")
            assert g.get_node_bus().tolist() == grid.get_node_bus().tolist()


def _states_by_terminal(grid):
    """{(kind, element id): (substation, local bus or -1)} of every terminal the switches describe"""
    n_sub = grid.get_n_sub()
    res = {}
    for kind, els in ((TerminalKind.LOAD, grid.get_loads()), (TerminalKind.GEN, grid.get_generators()),
                      (TerminalKind.SHUNT, grid.get_shunts()), (TerminalKind.SVC, grid.get_svcs()),
                      (TerminalKind.STORAGE, grid.get_storages())):
        for el in els:
            res[(kind, el.id)] = (el.sub_id, el.bus_id // n_sub + 1 if el.connected else -1)
    for kind1, kind2, els in ((TerminalKind.LINE_1, TerminalKind.LINE_2, grid.get_lines()),
                              (TerminalKind.TRAFO_1, TerminalKind.TRAFO_2, grid.get_trafos()),
                              (TerminalKind.HVDC_1, TerminalKind.HVDC_2, grid.get_dclines())):
        for el in els:
            res[(kind1, el.id)] = (el.sub1_id, el.bus1_id // n_sub + 1 if el.connected1 else -1)
            res[(kind2, el.id)] = (el.sub2_id, el.bus2_id // n_sub + 1 if el.connected2 else -1)
    return res


class TestPreview(unittest.TestCase):
    """`preview_switches` announces what `update_switches` then does."""

    def test_random_switches(self):
        rng = np.random.default_rng(0)
        net = pn.create_four_substations_node_breaker_network()
        for half_open in (False, True):
            grid = _load(net, detailed_topology=True, only_main_component=False, keep_half_open_lines=half_open)
            operable = [sw.id for sw in _operable(grid)]
            for _ in range(60):
                has_changed = np.zeros(len(grid.get_switches()), dtype=bool)
                has_changed[rng.choice(operable, size=4, replace=False)] = True
                new_open = rng.random(has_changed.shape[0]) < 0.4
                before = _states_by_terminal(grid)
                targets = {(t.kind, t.el_id): (t.sub_id, t.local_bus) for t in grid.preview_switches(has_changed, new_open)}
                assert _states_by_terminal(grid) == before
                grid.update_switches(has_changed, new_open)
                self.assertEqual(_states_by_terminal(grid), {**before, **targets})


class TestMetrixSixBuses(unittest.TestCase):
    """The other node-breaker example (6 voltage levels, 141 switches, 12
    busbar sections), a single synchronous component that solves."""

    def setUp(self):
        self.net = pn.create_metrix_tutorial_six_buses_network()
        self.grid = _load(self.net, detailed_topology=True, only_main_component=False, keep_half_open_lines=True)

    def test_initial_state_matches_bus_view(self):
        assert self.grid.has_detailed_topology()
        assert len(self.grid.get_switches()) == self.net.get_switches().shape[0]
        _check_same_partition(self, self.grid, self.net, "initial state")
        assert len(self.grid.ac_pf(_flat(self.grid), 30, 1e-8)) > 0

    def test_random_switches_follow_pypowsybl(self):
        grid, net = self.grid, self.net
        rng = np.random.default_rng(1)
        switches = _operable(grid)
        state = {sw.id: sw.open for sw in switches}
        for it in range(30):
            sw = switches[int(rng.integers(len(switches)))]
            new_open = not state[sw.id]
            assert grid.set_switch_open(sw.id, new_open)
            net.update_switches(id=sw.name, open=new_open)
            state[sw.id] = new_open
            _check_same_partition(self, grid, net, f"iteration {it}, switch {sw.name} open={new_open}")

    def test_results_equal_a_fresh_import(self):
        """After switches moved, the projected grid solves to the same
        element results as the modified network imported from scratch."""
        grid, net = self.grid, self.net
        rng = np.random.default_rng(2)
        switches = [sw for sw in _operable(grid) if not sw.open]
        compared = 0
        for it in range(6):
            sw = switches[int(rng.integers(len(switches)))]
            grid.set_switch_open(sw.id, True)
            net.update_switches(id=sw.name, open=True)
            _check_same_partition(self, grid, net, f"iteration {it}")
            V = grid.ac_pf(_flat(grid), 30, 1e-8)
            fresh = _load(net, detailed_topology=False, only_main_component=False, keep_half_open_lines=True)
            V_fresh = fresh.ac_pf(_flat(fresh), 30, 1e-8)
            assert (len(V) > 0) == (len(V_fresh) > 0), f"iteration {it}: one converged, not the other"
            if len(V) == 0:
                continue
            compared += 1
            for get in ("get_generators", "get_loads", "get_lines", "get_trafos"):
                for a, b in zip(getattr(grid, get)(), getattr(fresh, get)()):
                    if hasattr(a, "connected"):
                        assert a.connected == b.connected, (get, a.name)
                    else:
                        assert (a.connected1, a.connected2) == (b.connected1, b.connected2), (get, a.name)
                    for attr in ("res_p_mw", "res_q_mvar", "res_p1_mw", "res_q1_mvar", "res_p2_mw"):
                        if hasattr(a, attr):
                            assert abs(getattr(a, attr) - getattr(b, attr)) < 1e-5, (get, a.name, attr)
            # the busbar sections read their bus' voltage
            for b in grid.get_busbar_sections():
                if b.connected:
                    assert b.has_res
                    assert abs(b.res_v_kv - grid.get_Vm()[b.bus_id] * grid.get_bus_vn_kv()[b.bus_id]) < 1e-9
        assert compared > 0


class TestBusBreakerGrids(unittest.TestCase):
    def test_auto_leaves_a_bus_breaker_grid_alone(self):
        net = pn.create_ieee14()
        plain = _load(net)
        auto = _load(net, detailed_topology="auto")
        assert not auto.has_detailed_topology()
        assert compare_network_input(plain, auto) == {}

    def test_synthetic_node_model(self):
        """A bus-breaker grid asked for its detailed topology gets one node per
        bus, one breaker per terminal, and behaves like the plain import."""
        net = pn.create_ieee14()
        plain = _load(net)
        grid = _load(net, detailed_topology=True)
        assert grid.has_detailed_topology()
        nb_terminals = (net.get_generators().shape[0] + net.get_loads().shape[0]
                        + net.get_shunt_compensators().shape[0]
                        + 2 * net.get_lines().shape[0] + 2 * net.get_2_windings_transformers().shape[0])
        assert len(grid.get_switches()) == nb_terminals
        assert all(sw.kind == SwitchKind.BREAKER for sw in grid.get_switches())
        assert len(grid.get_busbar_sections()) == net.get_bus_breaker_view_buses().shape[0]
        _check_same_partition(self, grid, net, "ieee14")
        # one bus per voltage level here: the numbering is the plain one
        V = grid.ac_pf(_flat(grid), 30, 1e-8)
        V_plain = plain.ac_pf(_flat(plain), 30, 1e-8)
        assert len(V) > 0 and len(V_plain) > 0
        assert np.abs(V[:14] - V_plain[:14]).max() < 1e-10
        # and a load's breaker opened is the load disconnected
        sw = [s for s in grid.get_switches() if s.name == "B2-L"][0]
        grid.set_switch_open(sw.id, True)
        net.update_switches(id="B2-L", open=True) if "B2-L" in net.get_switches().index else net.disconnect("B2-L")
        _check_same_partition(self, grid, net, "load B2-L disconnected")

    def test_refusals(self):
        net = pn.create_four_substations_node_breaker_network()
        with self.assertRaises(RuntimeError):
            _load(net, detailed_topology=True, buses_for_sub=True)
        with self.assertRaises(RuntimeError):
            _load(net, detailed_topology=True, fuse_zero_impedance_branches=True)
        with self.assertRaises(RuntimeError):
            _load(net, detailed_topology=True, convert_dangling_lines=True)
        with self.assertRaises(ValueError):
            _load(net, detailed_topology="yes")
        # "auto" with a refused option silently stays off
        assert not _load(net, detailed_topology="auto", buses_for_sub=True).has_detailed_topology()


def _element_state(grid):
    """{kind: [(connected, bus) of every terminal]}, the bus of a disconnected one being -1"""
    res = {kind: [(el.connected, el.bus_id) for el in els]
           for kind, els in (("gen", grid.get_generators()), ("load", grid.get_loads()),
                             ("shunt", grid.get_shunts()), ("svc", grid.get_svcs()),
                             ("storage", grid.get_storages()))}
    for kind, els in (("line", grid.get_lines()), ("trafo", grid.get_trafos()), ("hvdc", grid.get_dclines())):
        res[kind] = [(el.connected1, el.bus1_id, el.connected2, el.bus2_id) for el in els]
    return res


def _check_like_a_fresh_load(test, grid, net, what="", **kwargs):
    """Whatever the switch changes it went through, the grid is the one a fresh load of the same
    network gives: the same statuses and buses, and the same powerflow."""
    fresh = _load(net, detailed_topology=True, **kwargs)
    state, expected = _element_state(grid), _element_state(fresh)
    for kind in expected:
        test.assertEqual(state[kind], expected[kind], f"{what}: the {kind}s differ from a fresh load")
    V, V_fresh = grid.ac_pf(_flat(grid), 30, 1e-8), fresh.ac_pf(_flat(fresh), 30, 1e-8)
    test.assertEqual(len(V), len(V_fresh), f"{what}: one powerflow converges, not the other")
    if len(V):
        test.assertLess(np.abs(V - V_fresh).max(), 1e-8, f"{what}: the voltages differ from a fresh load")


def _operate(grid, net, names, is_open):
    """Operate the same switches in the grid and in the network."""
    ids = {sw.name: sw.id for sw in grid.get_switches()}
    for name in names:
        grid.set_switch_open(ids[name], is_open)
    net.update_switches(id=list(names), open=[is_open] * len(names))


class TestBranchOnOneBus(unittest.TestCase):
    """With ``olf_rules``, a line or a transformer with both ends on the same bus is disconnected,
    as OpenLoadFlow discards it. The switches still connect it: their projection undid the rule,
    which made the load itself fail (the loader checks that the projection moves nothing)."""

    COUPLER = "S1VL2_COUPLER"
    KWARGS = {"olf_rules": True, "only_main_component": False}

    @staticmethod
    def _net():
        """A line between the two busbar sections of a voltage level, whose coupler is closed.
        And another one so that the whole network is a single synchronous component."""
        net = pn.create_four_substations_node_breaker_network()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            pn.create_line_bays(net, id="LOOP", r=1., x=10., g1=0., b1=1e-5, g2=0., b2=1e-5,
                                bus_or_busbar_section_id_1="S1VL2_BBS1", position_order_1=200, direction_1="TOP",
                                bus_or_busbar_section_id_2="S1VL2_BBS2", position_order_2=210, direction_2="TOP")
            pn.create_line_bays(net, id="TIE", r=1., x=20., g1=0., b1=1e-5, g2=0., b2=1e-5,
                                bus_or_busbar_section_id_1="S1VL2_BBS1", position_order_1=220, direction_1="TOP",
                                bus_or_busbar_section_id_2="S2VL1_BBS", position_order_2=200, direction_2="TOP")
        return net

    @staticmethod
    def _loop(grid):
        return [el for el in grid.get_lines() if el.name == "LOOP"][0]

    def test_bus_breaker(self):
        net = pn.create_ieee14()
        line = net.get_lines(all_attributes=True).iloc[0]
        vl, bus = line["voltage_level1_id"], line["bus_breaker_bus1_id"]
        net.create_lines(id="LOOP", voltage_level1_id=vl, voltage_level2_id=vl, bus1_id=bus, bus2_id=bus,
                         r=1., x=10., g1=0., b1=1e-5, g2=0., b2=1e-5)
        net.create_2_windings_transformers(id="LOOP_T", voltage_level1_id=vl, voltage_level2_id=vl,
                                           bus1_id=bus, bus2_id=bus, rated_u1=135., rated_u2=135.,
                                           r=1., x=10., g=0., b=0.)
        grid = _load(net, detailed_topology=True, **self.KWARGS)
        loop_t = [el for el in grid.get_trafos() if el.name == "LOOP_T"][0]
        for el in (self._loop(grid), loop_t):
            assert not el.connected_global and not el.connected1 and not el.connected2
        plain = _load(net, **self.KWARGS)
        assert _element_state(grid) == _element_state(plain)
        # another switch of the voltage level moves: its projection leaves them disconnected
        sw = [s for s in grid.get_switches() if s.sub_id == loop_t.sub1_id and "LOOP" not in s.name][0]
        grid.set_switch_open(sw.id, True)
        grid.set_switch_open(sw.id, False)
        assert _element_state(grid) == _element_state(plain)

    def test_follows_the_switches(self):
        """Disconnected while its ends are on one bus, connected when the coupler separates them."""
        for half_open in (False, True):
            with self.subTest(keep_half_open_lines=half_open):
                kwargs = dict(self.KWARGS, keep_half_open_lines=half_open)
                net = self._net()
                grid = _load(net, detailed_topology=True, **kwargs)
                for names, is_open, connected in [([], True, False),
                                                  (["S1VL2_LD2_BREAKER"], True, False),
                                                  (["S1VL2_LD2_BREAKER"], False, False),
                                                  ([self.COUPLER], True, True),
                                                  ([self.COUPLER], False, False)]:
                    if names:
                        _operate(grid, net, names, is_open)
                    what = f"{names} {'open' if is_open else 'closed'}"
                    loop = self._loop(grid)
                    assert (loop.connected1, loop.connected2) == (connected, connected), what
                    # the rule moves the line, never its switches
                    assert all(not sw.open for sw in grid.get_switches()
                               if sw.name in ("LOOP1_BREAKER", "LOOP2_BREAKER"))
                    _check_like_a_fresh_load(self, grid, net, what, **kwargs)

    def test_only_with_olf_rules(self):
        grid = _load(self._net(), detailed_topology=True, only_main_component=False)
        assert not grid.get_projection_discards_same_bus_branches()
        loop = self._loop(grid)
        assert loop.connected1 and loop.connected2 and loop.bus1_id == loop.bus2_id

    def test_part_of_the_state(self):
        net = self._net()
        grid = _load(net, detailed_topology=True, **self.KWARGS)
        assert grid.get_projection_discards_same_bus_branches()
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            grid.save_binary(path)
            others = [pickle.loads(pickle.dumps(grid)), LSGrid.load_binary(path), grid.copy()]
        for other in others:
            assert other.get_projection_discards_same_bus_branches()
            other.project_switches()
            assert not self._loop(other).connected_global


class TestMainComponent(unittest.TestCase):
    """A grid loaded with ``only_main_component`` (the default) has everything outside its main
    component disconnected. A switch change used to connect again what is in its substation (and
    ``project_switches`` the whole grid), and the powerflow then diverged."""

    def setUp(self):
        # two synchronous components: the first two voltage levels are out of the main one
        self.net = pn.create_four_substations_node_breaker_network()
        self.grid = _load(self.net, detailed_topology=True)

    def _tie(self):
        """Whether the two largest components have the same size: the grid then keeps the one of
        its angle reference, where a fresh load has no reference yet."""
        sizes = self.net.get_buses()["synchronous_component"].value_counts().to_numpy()
        return len(sizes) > 1 and sizes[0] == sizes[1]

    def test_a_switch_outside_the_main_component(self):
        before = _element_state(self.grid)
        assert not [el for el in self.grid.get_loads() if el.name == "LD2"][0].connected
        _operate(self.grid, self.net, ["S1VL2_LD2_BREAKER"], True)
        _check_like_a_fresh_load(self, self.grid, self.net, "open")
        _operate(self.grid, self.net, ["S1VL2_LD2_BREAKER"], False)
        assert _element_state(self.grid) == before
        assert len(self.grid.ac_pf(_flat(self.grid), 30, 1e-8)) > 0

    def test_project_switches(self):
        before = _element_state(self.grid)
        self.grid.project_switches()
        assert _element_state(self.grid) == before
        assert len(self.grid.ac_pf(_flat(self.grid), 30, 1e-8)) > 0

    def test_every_switch(self):
        """Each switch opened then closed: what it isolates, in its substation or in others, is
        cut off, and is back once it is closed."""
        before = _element_state(self.grid)
        compared = 0
        for sw in _operable(self.grid):
            if sw.open:
                continue
            _operate(self.grid, self.net, [sw.name], True)
            if not self._tie():
                _check_like_a_fresh_load(self, self.grid, self.net, f"{sw.name} open")
                compared += 1
            _operate(self.grid, self.net, [sw.name], False)
            assert _element_state(self.grid) == before, f"{sw.name} closed again"
        assert compared > 20

    def test_bulk_update(self):
        """Two switches in one call, each cutting a part of the grid off."""
        names = ["S3VL1_LINES3S4_BREAKER", "S2VL1_GTH1_BREAKER"]
        before = _element_state(self.grid)
        ids = [sw.id for sw in self.grid.get_switches() if sw.name in names]
        has_changed = np.zeros(len(self.grid.get_switches()), dtype=bool)
        has_changed[ids] = True
        self.grid.update_switches(has_changed, has_changed)
        assert _element_state(self.grid) != before
        self.grid.update_switches(has_changed, ~has_changed)
        assert _element_state(self.grid) == before

    def test_part_of_the_state(self):
        """The copies know what was cut off before they were made, and bring it back."""
        before = _element_state(self.grid)
        _operate(self.grid, self.net, ["S3VL1_LINES3S4_BREAKER"], True)
        assert _element_state(self.grid) != before
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            self.grid.save_binary(path)
            others = [pickle.loads(pickle.dumps(self.grid)), LSGrid.load_binary(path), self.grid.copy()]
        _operate(self.grid, self.net, ["S3VL1_LINES3S4_BREAKER"], False)
        ids = {sw.name: sw.id for sw in self.grid.get_switches()}
        for other in others:
            assert other.get_projection_keeps_main_component()
            other.set_switch_open(ids["S3VL1_LINES3S4_BREAKER"], False)
            assert _element_state(other) == before

    def test_bus_actions_elsewhere_are_kept(self):
        """Only what the clean-up cut off is projected again: an element the user disconnected in
        a substation of the main component stays so when a switch moves in another one."""
        load = [el for el in self.grid.get_loads() if el.name == "LD6"][0]
        assert load.connected
        self.grid.deactivate_load(load.id)
        _operate(self.grid, self.net, ["S1VL2_LD2_BREAKER"], True)
        _operate(self.grid, self.net, ["S1VL2_LD2_BREAKER"], False)
        assert not self.grid.get_loads()[load.id].connected

    def test_only_with_only_main_component(self):
        grid = _load(self.net, detailed_topology=True, only_main_component=False)
        assert not grid.get_projection_keeps_main_component()
        before = _element_state(grid)
        grid.project_switches()
        assert _element_state(grid) == before
        assert [el for el in grid.get_loads() if el.name == "LD2"][0].connected

    def test_everything_open(self):
        """Opening every switch leaves no main component: the grid is empty, nothing raises, and it
        is whole again once they are closed."""
        before = _element_state(self.grid)
        moved = np.zeros(len(self.grid.get_switches()), dtype=bool)
        moved[[sw.id for sw in _operable(self.grid) if not sw.open]] = True
        self.grid.update_switches(moved, moved)
        assert not any(el.connected for el in self.grid.get_loads())
        self.grid.update_switches(moved, ~moved)
        assert _element_state(self.grid) == before


class TestSwitchReconnectionReleasesTheSlack(unittest.TestCase):
    """A unit held at a bound of the active power balancing, its set-point strictly inside its
    range, is released when a switch reconnects it -- as reactivate_gen and update_topo
    release it."""

    def _held_gen(self):
        grid = _load(pn.create_four_substations_node_breaker_network(), detailed_topology=True,
                     only_main_component=False)
        gen_id = [g.id for g in grid.get_generators() if g.name == "GH2"][0]
        nb_gen = len(grid.get_generators())
        grid.set_gen_p_limits(np.zeros(nb_gen), np.full(nb_gen, 1e4))
        grid.set_gen_can_join_slack(gen_id, True)
        grid.set_gen_slack_weight(gen_id, 1.)
        grid.set_gen_slack_status(gen_id, SlackStatus.AT_UPPER_BOUND)
        sw = [s for s in grid.get_switches() if s.name == "S1VL2_GH2_BREAKER"][0]
        return grid, gen_id, sw.id

    def test_reference_reactivate_gen(self):
        grid, gen_id, _ = self._held_gen()
        grid.deactivate_gen(gen_id)
        grid.reactivate_gen(gen_id)
        assert grid.get_generators()[gen_id].slack_status == SlackStatus.NO_SHARE

    def test_set_switch_open(self):
        grid, gen_id, sw_id = self._held_gen()
        grid.set_switch_open(sw_id, True)
        assert not grid.get_generators()[gen_id].connected
        # disconnected, a held unit stays held
        assert grid.get_generators()[gen_id].slack_status == SlackStatus.AT_UPPER_BOUND
        grid.set_switch_open(sw_id, False)
        assert grid.get_generators()[gen_id].connected
        assert grid.get_generators()[gen_id].slack_status == SlackStatus.NO_SHARE

    def test_update_switches(self):
        grid, gen_id, sw_id = self._held_gen()
        nb_sw = len(grid.get_switches())
        has_changed = np.zeros(nb_sw, dtype=bool)
        has_changed[sw_id] = True
        grid.update_switches(has_changed, np.ones(nb_sw, dtype=bool))
        assert grid.get_generators()[gen_id].slack_status == SlackStatus.AT_UPPER_BOUND
        grid.update_switches(has_changed, np.zeros(nb_sw, dtype=bool))
        assert grid.get_generators()[gen_id].slack_status == SlackStatus.NO_SHARE

    def test_a_connected_unit_stays_held(self):
        """A switch that leaves the unit connected (another feeder's breaker) releases nothing."""
        grid, gen_id, sw_id = self._held_gen()
        other = [s for s in grid.get_switches()
                 if s.sub_id == grid.get_generators()[gen_id].sub_id and s.id != sw_id
                 and s.kind == SwitchKind.BREAKER and not s.open and "GH2" not in s.name][0]
        grid.set_switch_open(other.id, True)
        grid.set_switch_open(other.id, False)
        assert grid.get_generators()[gen_id].connected
        assert grid.get_generators()[gen_id].slack_status == SlackStatus.AT_UPPER_BOUND


class TestBackendPassThrough(unittest.TestCase):
    def test_loader_kwargs(self):
        try:
            from lightsim2grid import LightSimBackend
            import grid2op  # noqa: F401
        except ImportError:
            self.skipTest("grid2op is not installed")

        # grid2op keeps the grid's description (n_sub, sub_info, load_to_sub_pos, ...)
        # as CLASS attributes of the backend: loading a grid on the base LightSimBackend
        # would leak them into every environment made later in the same process
        # (grid2op.make isolates through _add_to_name; a bare load_grid does not).
        # A private subclass, cleared afterwards, keeps this test to itself.
        class _LightSimBackendDetailedTopology(LightSimBackend):
            pass

        dir_path = os.path.dirname(os.path.realpath(__file__))
        path = os.path.join(dir_path, "case_14_iidm")
        backend = _LightSimBackendDetailedTopology(
            loader_method="pypowsybl",
            loader_kwargs={"detailed_topology": True, "use_buses_for_sub": False})
        try:
            type(backend)._clear_grid_dependant_class_attributes()
            backend.set_env_name("case_14_iidm_detailed_topology")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                backend.load_grid(path, "grid.xiidm")
            assert backend._grid.has_detailed_topology()
            assert len(backend._grid.get_switches()) > 0
        finally:
            type(backend)._clear_grid_dependant_class_attributes()


if __name__ == "__main__":
    unittest.main()
