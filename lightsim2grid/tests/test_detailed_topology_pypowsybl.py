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

from lightsim2grid.network import GridDelta, init_from_pypowsybl, LSGrid
from lightsim2grid.network.compare_lsgrid import compare_network_input
from lightsim2grid.network.from_pypowsybl._aux_add_detailed_topology import _aux_scan_detailed_topology
from lightsim2grid.elements import (SlackStatus, SwitchKind, TerminalKind, TerminalTarget, TopologyKind,
                                    VoltageRegulatorState)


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
    for kind1, kind2, els in ((TerminalKind.LINE_SIDE_1, TerminalKind.LINE_SIDE_2, grid.get_lines()),
                              (TerminalKind.TRAFO_SIDE_1, TerminalKind.TRAFO_SIDE_2, grid.get_trafos()),
                              (TerminalKind.HVDC_SIDE_1, TerminalKind.HVDC_SIDE_2, grid.get_dclines())):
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


def _groups(states):
    """the terminals of `_states_by_terminal` bus by bus, and the disconnected ones: the numbers left out"""
    buses = {}
    for key, (sub_id, bus) in states.items():
        buses.setdefault((sub_id, bus) if bus != -1 else -1, set()).add(key)
    off = buses.pop(-1, set())
    return off, set(frozenset(el) for el in buses.values())


class TestSwitchesFromBuses(unittest.TestCase):
    """`switches_from_buses` finds switches for some buses. pypowsybl, given these positions, agrees."""

    def setUp(self):
        self.net = pn.create_four_substations_node_breaker_network()
        # (the ends of a branch each on their own, as the switches of a substation only decide there)
        self.grid = _load(self.net, detailed_topology=True, only_main_component=False, keep_half_open_lines=True)
        self.operable = [sw.id for sw in _operable(self.grid)]
        self.nb_sw = len(self.grid.get_switches())

    def _random_positions(self, rng, nb):
        has_changed = np.zeros(self.nb_sw, dtype=bool)
        has_changed[rng.choice(self.operable, size=nb, replace=False)] = True
        return has_changed, rng.random(self.nb_sw) < 0.4

    def test_buses_of_other_positions(self):
        """asked for the buses that some positions give, from other positions"""
        rng = np.random.default_rng(0)
        names = [sw.name for sw in self.grid.get_switches()]
        for i in range(40):
            with self.subTest(i=i):
                goal = self.grid.copy()
                goal.update_switches(*self._random_positions(rng, 8))
                targets = [TerminalTarget(TerminalKind(kind), el_id, bus)
                           for (kind, el_id), (_, bus) in _states_by_terminal(goal).items()]
                before = _states_by_terminal(self.grid)
                has_changed, new_open = self.grid.switches_from_buses(targets)
                assert _states_by_terminal(self.grid) == before
                now, asked = ([sw.open for sw in grid.get_switches()] for grid in (self.grid, goal))
                self.assertLessEqual(has_changed.sum(), np.sum(np.array(now) != np.array(asked)))
                assert (new_open[~has_changed] == np.array(now)[~has_changed]).all()
                self.grid.update_switches(has_changed, new_open)
                self.assertEqual(_groups(_states_by_terminal(self.grid)), _groups(_states_by_terminal(goal)))
                moved = np.flatnonzero(has_changed)
                self.net.update_switches(id=[names[sw] for sw in moved], open=[bool(new_open[sw]) for sw in moved])
                _check_same_partition(self, self.grid, self.net)

    def test_nothing_to_move(self):
        """every substation, nothing asked: no switch moves, whatever is off and why"""
        rng = np.random.default_rng(1)
        all_subs = list(range(self.grid.get_n_sub()))
        for kwargs in ({}, {"only_main_component": False, "keep_half_open_lines": True}):
            grid = _load(self.net, detailed_topology=True, **kwargs)
            for _ in range(20):
                grid.update_switches(*self._random_positions(rng, 4))
                has_changed, new_open = grid.switches_from_buses(sub_ids=all_subs)
                assert not has_changed.any()
                assert new_open.tolist() == [sw.open for sw in grid.get_switches()]

    def test_the_other_elements_stay(self):
        """one element asked: the others of its substation are together as they were"""
        load = [el for el in self.grid.get_loads() if el.connected][0]
        before = _states_by_terminal(self.grid)
        key = (TerminalKind.LOAD, load.id)
        self.grid.update_switches(*self.grid.switches_from_buses([TerminalTarget(*key, -1)]))
        after = _states_by_terminal(self.grid)
        assert after.pop(key)[1] == -1
        before.pop(key)
        self.assertEqual(_groups(after), _groups(before))

    def test_back_to_the_switches(self):
        """a substation a bus action took off its switches goes back to them, with the buses it has"""
        grid = self.grid
        sub_id = [sub.id for sub in grid.get_substations() if sub.name == "S1VL2"][0]
        n_sub = grid.get_n_sub()
        moved = [el for el in grid.get_loads() if el.sub_id == sub_id and el.connected][:2]
        assert len(moved) == 2
        free = max(bus for sub, bus in _states_by_terminal(grid).values() if sub == sub_id) + 1
        for el in moved:
            grid.change_bus_load(el.id, sub_id + (free - 1) * n_sub)
        assert grid.get_substation_topology_kind(sub_id) == TopologyKind.BUS_BREAKER
        before = _groups(_states_by_terminal(grid))
        has_changed, new_open = grid.switches_from_buses(sub_ids=[sub_id])
        # all of its switches, and them only
        self.assertEqual(set(np.flatnonzero(has_changed)), {sw.id for sw in _operable(grid) if sw.sub_id == sub_id})
        grid.update_switches(has_changed, new_open)
        assert grid.get_substation_topology_kind(sub_id) == TopologyKind.NODE_BREAKER
        self.assertEqual(_groups(_states_by_terminal(grid)), before)

    def test_operable(self):
        load = [el for el in self.grid.get_loads() if el.connected][0]
        target = [TerminalTarget(TerminalKind.LOAD, load.id, -1)]
        moved = np.flatnonzero(self.grid.switches_from_buses(target)[0])
        operable = [True] * self.nb_sw
        operable[moved[0]] = False
        assert not self.grid.switches_from_buses(target, operable=operable)[0][moved[0]]
        with self.assertRaisesRegex(RuntimeError, "LOAD"):
            self.grid.switches_from_buses(target, operable=[False] * self.nb_sw)

    def test_refused(self):
        grid = self.grid
        load = grid.get_loads()[0]
        for targets, kwargs, error, why in (
                ([TerminalTarget(TerminalKind.LOAD, 1000, 1)], {}, IndexError, "does not exist"),
                ([TerminalTarget(TerminalKind.BUSBAR_SECTION, 0, 1)], {}, RuntimeError, "only the elements"),
                ([TerminalTarget(TerminalKind.LOAD, load.id, 0)], {}, RuntimeError, "cannot be on bus 0"),
                ([TerminalTarget(TerminalKind.LOAD, load.id, bus) for bus in (1, 2)], {}, RuntimeError, "two buses"),
                ([], {"sub_ids": [grid.get_n_sub()]}, IndexError, "does not exist"),
                ([], {"operable": [True]}, RuntimeError, "one per switch")):
            with self.assertRaisesRegex(error, why):
                grid.switches_from_buses(targets, **kwargs)
        with self.assertRaisesRegex(RuntimeError, "detailed topology"):
            _load(self.net).switches_from_buses([])


class TestBusActions(unittest.TestCase):
    """The mutators and the topology vector on a grid that follows its switches."""

    def setUp(self):
        self.net = pn.create_four_substations_node_breaker_network()
        self.grid = _load(self.net, detailed_topology=True)

    def test_every_element_by_its_breakers(self):
        """Disconnected by its breakers then reconnected, an element leaves the grid as it was, and
        in between the grid is the one pypowsybl gives for these switches."""
        grid = self.grid
        start = _states_by_terminal(grid)
        nb_done = 0
        for kind, els, off, on in ((TerminalKind.LOAD, grid.get_loads(), grid.deactivate_load, grid.reactivate_load),
                                   (TerminalKind.GEN, grid.get_generators(), grid.deactivate_gen, grid.reactivate_gen),
                                   (TerminalKind.LINE_SIDE_1, grid.get_lines(), grid.deactivate_powerline, grid.reactivate_powerline)):
            for el_id, connected in [(el.id, el.connected if kind != TerminalKind.LINE_SIDE_1 else el.connected1) for el in els]:
                if not connected:
                    continue
                breakers = grid.get_own_breakers(kind, el_id)
                assert breakers, f"{kind} {el_id}"
                off(el_id)
                assert _states_by_terminal(grid)[(kind, el_id)][1] == -1
                assert all(grid.get_switches()[sw].open for sw in breakers)
                assert all(sub.topology_kind == TopologyKind.NODE_BREAKER for sub in grid.get_substations())
                on(el_id)
                assert not any(grid.get_switches()[sw].open for sw in breakers)
                self.assertEqual(_states_by_terminal(grid), start, f"{kind} {el_id}")
                nb_done += 1
        assert nb_done > 5

    def test_grid_delta(self):
        """A bus action of the second grid stays one: its substation ends off its switches in both, and
        these did not move (for the switches, see test_grid_delta_switches.py)."""
        after = self.grid.copy()
        load = [el for el in after.get_loads() if el.connected][0]
        after.set_substation_topology_kind(load.sub_id, TopologyKind.BUS_BREAKER)
        after.deactivate_load(load.id)
        delta = GridDelta.from_grids(self.grid, after)
        delta.apply(self.grid)
        assert not self.grid.get_loads()[load.id].connected
        kinds = [sub.id for sub in self.grid.get_substations() if sub.topology_kind == TopologyKind.BUS_BREAKER]
        assert kinds == [load.sub_id]
        assert not self.grid.get_switches()[self.grid.get_own_breakers(TerminalKind.LOAD, load.id)[0]].open
        self.grid.project_switches()
        assert _states_by_terminal(self.grid) == _states_by_terminal(after)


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

    def test_nothing_to_read(self):
        """No voltage level is node-breaker: asking for the switches is an error."""
        with self.assertRaisesRegex(RuntimeError, "node-breaker"):
            _load(pn.create_ieee14(), detailed_topology=True)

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


class TestFictitiousSwitch(unittest.TestCase):
    def test_read(self):
        """the flag is read, and changes nothing to where the elements are"""
        net = pn.create_four_substations_node_breaker_network()
        ref = _load(net, detailed_topology=True)
        assert not any(sw.fictitious for sw in ref.get_switches())
        net.update_switches(id="S1VL2_GH1_BREAKER", fictitious=True)
        grid = _load(net, detailed_topology=True)
        assert [sw.name for sw in grid.get_switches() if sw.fictitious] == ["S1VL2_GH1_BREAKER"]
        assert [el.bus_id for el in grid.get_generators()] == [el.bus_id for el in ref.get_generators()]


def _add_bus_breaker_part(net):
    """A bus-breaker voltage level of two buses joined by a closed switch, with a load,
    at the end of two lines from the first substation of the network. And a line that makes
    the rest of it a single synchronous component, the main one with or without that part."""
    net.create_substations(id="S_BB")
    net.create_voltage_levels(id="VL_BB", substation_id="S_BB", topology_kind="BUS_BREAKER", nominal_v=400.)
    net.create_buses(id=["BB_1", "BB_2"], voltage_level_id=["VL_BB", "VL_BB"])
    net.create_switches(id="SW_BB", voltage_level_id="VL_BB", bus1_id="BB_1", bus2_id="BB_2",
                        kind="BREAKER", open=False, retained=True)
    net.create_loads(id="LOAD_BB", voltage_level_id="VL_BB", bus_id="BB_2", p0=10., q0=1.)
    for name, node, bus in (("LINE_BB1", 500, "BB_1"), ("LINE_BB2", 510, "BB_2")):
        vl = "S1VL2"
        net.create_switches(id=f"{name}_BREAKER", voltage_level_id=vl, node1=0, node2=node, kind="BREAKER", open=False)
        net.create_lines(id=name, voltage_level1_id=vl, node1=node, voltage_level2_id="VL_BB", bus2_id=bus,
                         r=1., x=10., g1=0., b1=1e-5, g2=0., b2=1e-5)
    net.create_lines(id="TIE", voltage_level1_id="S1VL2", node1=520, voltage_level2_id="S2VL1", node2=520,
                     r=1., x=20., g1=0., b1=1e-5, g2=0., b2=1e-5)
    net.create_switches(id=["TIE1", "TIE2"], voltage_level_id=["S1VL2", "S2VL1"], node1=[0, 0], node2=[520, 520],
                        kind=["BREAKER", "BREAKER"], open=[False, False])
    return net


class TestMixedGrid(unittest.TestCase):
    """Node-breaker and bus-breaker voltage levels in one network."""

    def setUp(self):
        self.net = _add_bus_breaker_part(pn.create_four_substations_node_breaker_network())
        self.grid = _load(self.net, detailed_topology="auto", only_main_component=False)
        self.sub = [sub.id for sub in self.grid.get_substations() if sub.name == "VL_BB"][0]
        self.sw = {sw.name: sw.id for sw in self.grid.get_switches()}

    def test_no_switches_to_find(self):
        with self.assertRaisesRegex(RuntimeError, "has no switches"):
            self.grid.switches_from_buses(sub_ids=[self.sub])

    def _line(self, name):
        return [el for el in self.grid.get_lines() if el.name == name][0]

    def test_loaded_without_nodes(self):
        sub = self.grid.get_substations()[self.sub]
        assert sub.topology_kind == TopologyKind.BUS_BREAKER
        assert sub.nb_nodes == 0 and sub.nb_switches == 0 and sub.nb_busbar_sections == 0
        assert "SW_BB" not in self.sw
        assert all(other.topology_kind == TopologyKind.NODE_BREAKER
                   for other in self.grid.get_substations() if other.id != self.sub)
        _check_same_partition(self, self.grid, self.net, "mixed grid")
        with self.assertRaises(RuntimeError):
            self.grid.set_substation_topology_kind(self.sub, TopologyKind.NODE_BREAKER)

    def test_switches_of_the_border(self):
        """The end in the bus-breaker voltage level goes off with the other, and is back with it."""
        for only_main in (False, True):
            with self.subTest(only_main_component=only_main):
                self.grid = _load(self.net, detailed_topology=True, only_main_component=only_main)
                start = _element_state(self.grid)
                both = ["LINE_BB1_BREAKER", "LINE_BB2_BREAKER"]
                for name in both:
                    self.grid.set_switch_open(self.sw[name], True)
                assert not self._line("LINE_BB1").connected2 and not self._line("LINE_BB2").connected2
                load = [el for el in self.grid.get_loads() if el.name == "LOAD_BB"][0]
                assert load.connected != only_main  # cut off from the main component
                for name in both:
                    self.grid.set_switch_open(self.sw[name], False)
                assert _element_state(self.grid) == start

    def test_line_disconnected_as_a_whole(self):
        """No breaker at one end: the substation of the other leaves its switches too."""
        line = self._line("LINE_BB1")
        assert self.grid.get_own_breakers(TerminalKind.LINE_SIDE_1, line.id) == [self.sw["LINE_BB1_BREAKER"]]
        assert self.grid.get_own_breakers(TerminalKind.LINE_SIDE_2, line.id) == []
        self.grid.deactivate_powerline(line.id)
        assert self.grid.get_substation_topology_kind(line.sub1_id) == TopologyKind.BUS_BREAKER
        self.grid.deactivate_powerline_side1(self._line("LINE_BB2").id)
        assert not self.grid.get_switches()[self.sw["LINE_BB2_BREAKER"]].open


def _element_state(grid):
    """{kind: [(connected, bus) of every terminal]}, the bus of a disconnected one being -1"""
    res = {kind: [(el.connected, el.bus_id) for el in els]
           for kind, els in (("gen", grid.get_generators()), ("load", grid.get_loads()),
                             ("shunt", grid.get_shunts()), ("svc", grid.get_svcs()),
                             ("storage", grid.get_storages()))}
    for kind, els in (("line", grid.get_lines()), ("trafo", grid.get_trafos()), ("hvdc", grid.get_dclines())):
        res[kind] = [(el.connected1, el.bus1_id, el.connected2, el.bus2_id) for el in els]
    return res


def _check_like_a_fresh_load(test, grid, net, what="", same_ref=True, **kwargs):
    """Whatever the switch changes it went through, the grid is the one a fresh load of the same
    network gives: the same statuses and buses, and the same powerflow. `same_ref`: with the angle
    reference the fresh load chooses too."""
    fresh = _load(net, detailed_topology=True, **kwargs)
    if not same_ref:
        fresh.adopt_angle_ref_bus(grid.get_angle_ref_bus())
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


class TestWhatAProjectionPutsBack(unittest.TestCase):
    """PR #370: opening then closing a switch gives the grid back, and not only its statuses and
    buses. A projection used to connect everything, then cut off what is outside the main component,
    in place: what the cut displaced (the angle droop of an HVDC line, the angle reference) was
    lost, and an analysis of the matrix was needed even when nothing had moved in the end."""

    TIE = "TIE1_BREAKER"   # cuts the first two voltage levels off
    RADIAL = "S3VL1_LINES3S4_BREAKER"  # cuts the last one off

    def setUp(self):
        self.net = TestBranchOnOneBus._net()
        self.net.create_extensions("hvdcAngleDroopActivePowerControl", id="HVDC1", p0=10., droop=20., enabled=True)

    def _load(self, **kwargs):
        grid = _load(self.net, detailed_topology=True, **kwargs)
        self.V = self._pf(grid)
        return grid

    def _pf(self, grid):
        V = grid.ac_pf(_flat(grid), 30, 1e-8)
        self.assertGreater(len(V), 0, "the powerflow diverged")
        return V.copy()

    def _others(self, grid):
        """the grid and its copies: what was displaced is part of the state"""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            grid.save_binary(path)
            return [grid.copy(), pickle.loads(pickle.dumps(grid)), LSGrid.load_binary(path), grid]

    @staticmethod
    def _hvdc(grid):
        return [el for el in grid.get_dclines() if el.name == "HVDC1"][0]

    def test_hvdc_droop(self):
        """The droop needs both stations: off while one of them is cut off, back with it."""
        for switch in (self.TIE, "S1VL2_VSC1_BREAKER"):  # the grid is split / the station alone is out
            for only_main in (True, False):
                if switch == self.TIE and not only_main:
                    continue  # nothing is cut off
                with self.subTest(switch=switch, only_main_component=only_main):
                    grid = self._load(only_main_component=only_main)
                    assert self._hvdc(grid).droop_enabled
                    _operate(grid, self.net, [switch], True)
                    assert not self._hvdc(grid).droop_enabled
                    _operate(grid, self.net, [switch], False)
                    for other in self._others(grid):
                        assert self._hvdc(other).droop_enabled
                        self.assertLess(np.abs(self._pf(other) - self.V).max(), 1e-8)

    def test_hvdc_droop_part_of_the_state(self):
        grid = self._load()
        ids = {sw.name: sw.id for sw in grid.get_switches()}
        grid.set_switch_open(ids[self.TIE], True)
        for other in self._others(grid):
            other.set_switch_open(ids[self.TIE], False)
            assert self._hvdc(other).droop_enabled

    def test_hvdc_droop_cut_off_at_load(self):
        """Loaded with the switch open: closing it gives what a fresh load does."""
        self.net.update_switches(id=self.TIE, open=True)
        grid = self._load()
        assert not self._hvdc(grid).droop_enabled
        _operate(grid, self.net, [self.TIE], False)
        assert self._hvdc(grid).droop_enabled

    def test_hvdc_droop_turned_off_by_the_user(self):
        """What the user says of the droop in between wins."""
        grid = self._load()
        _operate(grid, self.net, [self.TIE], True)
        grid.set_hvdc_droop_enabled(self._hvdc(grid).id, False)
        _operate(grid, self.net, [self.TIE], False)
        assert not self._hvdc(grid).droop_enabled

    def test_angle_reference(self):
        """The reference has to move when its bus is cut off, and is back with it: the user's
        choice as well as the grid's own."""
        for by_user in (True, False):
            for only_main in (True, False):
                with self.subTest(by_user=by_user, only_main_component=only_main):
                    grid = self._load(only_main_component=only_main)
                    bus = [el for el in grid.get_loads() if el.name == "LD6"][0].bus_id
                    if by_user:
                        grid.set_angle_ref_element(TerminalKind.LOAD, [el.id for el in grid.get_loads() if el.name == "LD6"][0])
                    else:
                        grid.adopt_angle_ref_bus(bus)
                    V = self._pf(grid)
                    ids = {sw.name: sw.id for sw in grid.get_switches()}
                    # every way out of the substation, so that its bus leaves the grid in both cases
                    names = [self.RADIAL, "S4VL1_LINES3S4_BREAKER", "S4VL1_LD6_BREAKER", "S4VL1_SVC_BREAKER"]
                    for name in names:
                        grid.set_switch_open(ids[name], True)
                    self._pf(grid)
                    assert grid.get_angle_ref_bus() != bus
                    for other in self._others(grid):
                        for name in names:
                            other.set_switch_open(ids[name], False)
                        assert other.get_angle_ref_bus() == bus
                        assert other.get_angle_ref_bus_by_user() == by_user
                        self.assertLess(np.abs(self._pf(other) - V).max(), 1e-8)

    def test_angle_reference_chosen_meanwhile(self):
        """A reference the user chooses while the first one is cut off is kept."""
        grid = self._load()
        loads = {el.name: el for el in grid.get_loads()}
        with self.assertRaisesRegex(RuntimeError, "set_angle_ref_element"):
            grid.set_angle_ref_bus(loads["LD6"].bus_id)  # its switches may give this id to another bus
        grid.set_angle_ref_element(TerminalKind.LOAD, loads["LD6"].id)
        _operate(grid, self.net, [self.RADIAL], True)
        bus = loads["LD1"].bus_id
        grid.set_angle_ref_element(TerminalKind.LOAD, loads["LD1"].id)
        _operate(grid, self.net, [self.RADIAL], False)
        assert grid.get_angle_ref_bus() == bus and grid.get_angle_ref_bus_by_user()

    def test_no_analysis_when_the_pattern_stays(self):
        """Taking a load off does not change the pattern of the matrix, and what is outside the main
        component does not take part: no new analysis, as on a grid without anything cut off."""
        self.net.update_switches(id=self.TIE, open=True)
        grid = self._load()
        self._pf(grid)
        nb_analyze = grid.get_algo().get_linear_solver_stats().nb_analyze
        for is_open in (True, False):
            _operate(grid, self.net, ["S4VL1_LD6_BREAKER"], is_open)
            control = grid.get_ac_algo_controler()
            assert not control.has_dimension_changed()
            assert not control.has_pv_changed()
            assert not control.ybus_change_sparsity_pattern()
            self._pf(grid)
            assert grid.get_algo().get_linear_solver_stats().nb_analyze == nb_analyze

    def test_half_open_line_to_an_isolated_substation(self):
        """PR #370: the far end of the only line to a substation opens. The substation is cut off,
        the line stays connected at its other end, as in a fresh load."""
        kwargs = {"keep_half_open_lines": True}
        grid = self._load(**kwargs)
        _operate(grid, self.net, ["S4VL1_LINES3S4_BREAKER"], True)
        line = [el for el in grid.get_lines() if el.name == "LINE_S3S4"][0]
        assert line.connected1 and not line.connected2
        _check_like_a_fresh_load(self, grid, self.net, "open", **kwargs)

    def test_an_outage_isolating_a_substation(self):
        """The user disconnects the only line to a substation, or an element of a substation that a
        switch then isolates: switches moving elsewhere do not connect it again."""
        grid = self._load()
        line = [el for el in grid.get_lines() if el.name == "LINE_S3S4"][0]
        grid.deactivate_powerline(line.id)
        for is_open in (True, False, True):
            _operate(grid, self.net, ["S1VL2_LD2_BREAKER"], is_open)
            assert not grid.get_lines()[line.id].connected_global
        self.net.update_switches(id="S1VL2_LD2_BREAKER", open=False)
        grid = self._load()
        load = [el for el in grid.get_loads() if el.name == "LD6"][0]
        grid.deactivate_load(load.id)
        for is_open in (True, False):
            _operate(grid, self.net, [self.RADIAL], is_open)
            assert not grid.get_loads()[load.id].connected


class TestTerminalsWithoutNode(unittest.TestCase):
    """PR #370: a grid built by hand may leave some terminals without a node. What the rules of a
    projection switched off there never came back, a projection only visiting the described ones."""

    @staticmethod
    def _without_node(grid, els, setter, name, attr="node_id"):
        """forget the node of the terminal of that element, returns the element's id"""
        nodes = np.array([getattr(el, attr) for el in els], dtype=np.int32)
        el_id = [el.id for el in els if el.name == name][0]
        nodes[el_id] = -1
        setter(nodes)
        return el_id

    def test_cut_off_from_the_main_component(self):
        net = TestBranchOnOneBus._net()
        for switch, els, setter, attr, name in (
                ("S3VL1_LINES3S4_BREAKER", "get_loads", "set_load_to_node_id", "node_id", "LD6"),
                ("S3VL1_LINES3S4_BREAKER", "get_svcs", "set_svc_to_node_id", "node_id", "SVC"),
                ("TIE1_BREAKER", "get_trafos", "set_trafo_to_node1_id", "node1_id", "TWT")):
            with self.subTest(els=els):
                grid = _load(net, detailed_topology=True)
                el_id = self._without_node(grid, getattr(grid, els)(), getattr(grid, setter), name, attr)
                before = _element_state(grid)
                connected = "connected_global" if els == "get_trafos" else "connected"
                switch_id = [sw.id for sw in grid.get_switches() if sw.name == switch][0]
                grid.set_switch_open(switch_id, True)
                assert not getattr(getattr(grid, els)()[el_id], connected)
                grid.set_switch_open(switch_id, False)
                assert getattr(getattr(grid, els)()[el_id], connected)
                assert _element_state(grid) == before

    def test_branch_on_one_bus(self):
        net = TestBranchOnOneBus._net()
        net.update_switches(id=TestBranchOnOneBus.COUPLER, open=True)
        for only_main in (True, False):
            with self.subTest(only_main_component=only_main):
                grid = _load(net, detailed_topology=True, olf_rules=True, only_main_component=only_main)
                self._without_node(grid, grid.get_lines(), grid.set_line_to_node1_id, "LOOP", "node1_id")
                before = _element_state(grid)
                assert TestBranchOnOneBus._loop(grid).connected_global
                switch_id = [sw.id for sw in grid.get_switches() if sw.name == TestBranchOnOneBus.COUPLER][0]
                grid.set_switch_open(switch_id, False)
                assert not TestBranchOnOneBus._loop(grid).connected_global
                grid.set_switch_open(switch_id, True)
                assert TestBranchOnOneBus._loop(grid).connected_global
                assert _element_state(grid) == before


class TestUnitsConnectedByASwitch(unittest.TestCase):
    """PR #370: who takes part in the active power balancing was decided at load among the units
    in service. One that a switch connects later never took its share, a fresh load gives it one."""

    @staticmethod
    def _slack(grid):
        return [(el.name, el.connected, el.can_join_slack, el.slack_weight)
                for els in (grid.get_generators(), grid.get_storages()) for el in els if el.connected]

    @staticmethod
    def _shares(grid):
        assert len(grid.ac_pf(_flat(grid), 30, 1e-8)) > 0
        return [round(el.res_p_mw, 5) for els in (grid.get_generators(), grid.get_storages()) for el in els]

    def test_like_a_fresh_load(self):
        for olf_rules in (False, True):
            # an island that is connected, the breaker of a unit, both
            for names in (["TIE1_BREAKER"], ["S3VL1_GTH2_BREAKER"], ["TIE1_BREAKER", "S1VL2_GH1_BREAKER"]):
                with self.subTest(olf_rules=olf_rules, names=names):
                    net = TestBranchOnOneBus._net()
                    net.create_batteries(id="BAT", voltage_level_id="S1VL2", node=900, min_p=-50., max_p=50.,
                                         target_p=10., target_q=0.)
                    net.create_switches(id="BAT_BREAKER", voltage_level_id="S1VL2", node1=0, node2=900,
                                        kind="BREAKER", open=False, retained=False)
                    net.update_switches(id=names, open=[True] * len(names))
                    grid = _load(net, detailed_topology=True, olf_rules=olf_rules)
                    # until then they change nothing
                    without = _load(net, olf_rules=olf_rules)
                    assert self._shares(grid) == self._shares(without)
                    _operate(grid, net, names, False)
                    self.assertEqual(self._slack(grid), self._slack(_load(net, detailed_topology=True, olf_rules=olf_rules)))
                    _check_like_a_fresh_load(self, grid, net, f"{names} closed", same_ref=False, olf_rules=olf_rules)

    def test_only_what_is_in_service_is_reported(self):
        """The generators init_from_pypowsybl says are the slack are the ones in service."""
        net = TestBranchOnOneBus._net()
        net.update_switches(id=["TIE1_BREAKER"], open=[True])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gen_sub = [init_from_pypowsybl(net, detailed_topology=detailed, return_sub_id=True)[1][0]
                       for detailed in (True, False)]
        assert gen_sub[0]["desired_slack"].tolist() == gen_sub[1]["desired_slack"].tolist()

    def test_not_without_the_clean_up(self):
        """With both islands in service, only the main one takes part, as before."""
        net = TestBranchOnOneBus._net()
        net.update_switches(id=["TIE1_BREAKER"], open=[True])
        grid = _load(net, detailed_topology=True, only_main_component=False)
        plain = _load(net, only_main_component=False)
        self.assertEqual(self._slack(grid), self._slack(plain))


class TestRegulatedBusCutOff(unittest.TestCase):
    """PR #370: a switch cuts off the bus a unit regulates from elsewhere. OpenLoadFlow discards the
    control then, and so does a load with ``olf_rules``. The grid kept it, and the powerflow raised."""

    KWARGS = {"olf_rules": True}

    def _generator(self):
        net = TestBranchOnOneBus._net()
        net.update_static_var_compensators(id="SVC", regulating=False)
        net.update_generators(id="GTH2", regulated_element_id="S4VL1_BBS", target_v=400.)
        return net, "S4VL1_LINES3S4_BREAKER", lambda grid: [el for el in grid.get_generators() if el.name == "GTH2"][0]

    def _svc(self):
        net = TestBranchOnOneBus._net()
        # next to the regulated bus, and nothing else regulates there
        net.update_generators(id=["GH1", "GH2", "GH3"], voltage_regulator_on=[False] * 3, target_q=[0.] * 3)
        net.update_vsc_converter_stations(id="VSC1", target_q=0., voltage_regulator_on=False)
        net.create_static_var_compensators(id="SVC2", voltage_level_id="S1VL2", node=900, b_min=-0.05, b_max=0.05,
                                           regulation_mode="VOLTAGE", target_v=225., regulating=True)
        net.create_switches(id="SVC2_BREAKER", voltage_level_id="S1VL2", node1=0, node2=900,
                            kind="BREAKER", open=False, retained=False)
        net.update_static_var_compensators(id="SVC2", regulated_element_id="S1VL1_BBS")
        return net, "S1VL1_TWT_BREAKER", lambda grid: [el for el in grid.get_svcs() if el.name == "SVC2"][0]

    @staticmethod
    def _regulates(el):
        return el.voltage_regulator_state == VoltageRegulatorState.ON

    def test_like_a_fresh_load(self):
        for build in (self._generator, self._svc):
            for only_main in (True, False):
                with self.subTest(unit=build.__name__, only_main_component=only_main):
                    kwargs = dict(self.KWARGS, only_main_component=only_main)
                    net, switch, unit = build()
                    # without the clean-up, everything has to leave the bus
                    names = [switch] if only_main else [sw for sw in net.get_switches().index
                                                        if sw.startswith(switch[:6]) and sw.endswith("_BREAKER")]
                    grid = _load(net, detailed_topology=True, **kwargs)
                    assert unit(grid).connected and self._regulates(unit(grid))
                    V = grid.ac_pf(_flat(grid), 30, 1e-8).copy()
                    assert len(V) > 0
                    _operate(grid, net, names, True)
                    self.assertGreater(len(grid.ac_pf(_flat(grid), 30, 1e-8)), 0)
                    assert unit(grid).connected and not self._regulates(unit(grid))
                    _check_like_a_fresh_load(self, grid, net, "open", same_ref=False, **kwargs)
                    with tempfile.TemporaryDirectory() as tmp:
                        path = os.path.join(tmp, "grid.lsb")
                        grid.save_binary(path)
                        others = [grid.copy(), pickle.loads(pickle.dumps(grid)), LSGrid.load_binary(path), grid]
                    ids = {sw.name: sw.id for sw in grid.get_switches()}
                    for other in others:
                        for name in names:
                            other.set_switch_open(ids[name], False)
                        assert self._regulates(unit(other))
                        self.assertLess(np.abs(other.ac_pf(_flat(other), 30, 1e-8) - V).max(), 1e-8)

    def test_turned_off_by_the_user(self):
        """What the user says of the control in between wins."""
        for build, turn_off in ((self._generator, lambda grid, el: grid.set_gen_voltage_regulator_on(el.id, False)),
                                (self._svc, lambda grid, el: grid.set_svc_regulation_mode(el.id, 0))):
            net, switch, unit = build()
            grid = _load(net, detailed_topology=True, **self.KWARGS)
            _operate(grid, net, [switch], True)
            turn_off(grid, unit(grid))
            _operate(grid, net, [switch], False)
            assert not self._regulates(unit(grid))

    def test_without_olf_rules_too(self):
        """The control is suspended whatever the loading rules, by the switch as by a fresh load."""
        for build in (self._generator, self._svc):
            net, switch, unit = build()
            grid = _load(net, detailed_topology=True)
            _operate(grid, net, [switch], True)
            for each in (grid, _load(net, detailed_topology=True), _load(net)):
                assert unit(each).voltage_regulator_state == VoltageRegulatorState.SUSPENDED
                assert unit(each).voltage_regulator_on
                self.assertGreater(len(each.ac_pf(_flat(each), 30, 1e-8)), 0)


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

        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        path = tmp.name
        pn.create_four_substations_node_breaker_network().save(os.path.join(path, "grid.xiidm"), format="XIIDM")
        backend = _LightSimBackendDetailedTopology(
            loader_method="pypowsybl",
            loader_kwargs={"detailed_topology": True, "use_buses_for_sub": False})
        try:
            type(backend)._clear_grid_dependant_class_attributes()
            backend.set_env_name("four_substations_detailed_topology")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                backend.load_grid(path, "grid.xiidm")
            assert backend._grid.has_detailed_topology()
            assert len(backend._grid.get_switches()) > 0
        finally:
            type(backend)._clear_grid_dependant_class_attributes()


if __name__ == "__main__":
    unittest.main()
