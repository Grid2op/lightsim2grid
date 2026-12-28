# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""GridDelta and compare_network_input on grids with a detailed topology.

A delta used to give the buses of the elements and to say nothing of the switches: applied, it left
the grid's elements and its switches in disagreement (or its substations off their switches), and
the comparison did not see it. It now holds the switches that move and whether each substation
follows its own (step 4 of docs/dev_notes/detailed_topology.md)."""

import os
import pickle
import tempfile
import unittest

import numpy as np
import pypowsybl.network as pn

from lightsim2grid.elements import SwitchKind, TerminalKind, TopologyKind
from lightsim2grid.network import GridDelta
from lightsim2grid.network.compare_lsgrid import compare_network_input
from test_detailed_topology_pypowsybl import _add_bus_breaker_part, _flat, _load

NB, BB = TopologyKind.NODE_BREAKER, TopologyKind.BUS_BREAKER


def _four_substations(**kwargs):
    kwargs.setdefault("only_main_component", False)
    return _load(pn.create_four_substations_node_breaker_network(), detailed_topology=True, **kwargs)


def _mixed(**kwargs):
    """with a voltage level without switches"""
    return _load(_add_bus_breaker_part(pn.create_four_substations_node_breaker_network()), detailed_topology="auto", **kwargs)


def _positions(grid):
    return [sw.open for sw in grid.get_switches()]


def _kinds(grid):
    return [sub.topology_kind for sub in grid.get_substations()]


def _breaker(grid, kind=TerminalKind.LOAD, el_id=0):
    return grid.get_own_breakers(kind, el_id)[0]


def _operable(grid, sub_id=None):
    return [sw.id for sw in grid.get_switches()
            if sw.kind != SwitchKind.INTERNAL_CONNECTION and sub_id in (None, sw.sub_id)]


def _containers(grid):
    return {"load": grid.get_loads(), "gen": grid.get_generators(), "shunt": grid.get_shunts(), "svc": grid.get_svcs(),
            "powerline": grid.get_lines(), "trafo": grid.get_trafos(), "dcline": grid.get_dclines()}


def _random_action(grid, rng):
    """one action on the switches, the buses, the statuses, the kind of a substation or a set-point.
    Returns whether the grid took it"""
    what = int(rng.integers(8))
    name = list(_containers(grid))[int(rng.integers(7))]
    nb = len(_containers(grid)[name])
    if nb == 0:
        return False
    el_id = int(rng.integers(nb))
    two_sides = name in ("powerline", "trafo", "dcline")
    try:
        if what <= 2:
            switches = _operable(grid)
            grid.set_switch_open(switches[int(rng.integers(len(switches)))], bool(rng.integers(2)))
        elif what == 3:
            side = ("", "_side1", "_side2")[int(rng.integers(3))] if two_sides else ""
            getattr(grid, f"{'de' if rng.integers(2) else 're'}activate_{name}{side}")(el_id)
        elif what == 4:
            side = int(rng.integers(1, 3)) if two_sides else ""
            el = _containers(grid)[name][el_id]
            sub_id = getattr(el, f"sub{side}_id" if two_sides else "sub_id")
            getattr(grid, f"change_bus{side}_{name}")(el_id, sub_id + grid.get_n_sub() * int(rng.integers(2)))
        elif what == 5:
            grid.set_substation_topology_kind(int(rng.integers(grid.get_n_sub())), NB if rng.integers(3) else BB)
        elif what == 6:
            grid.change_p_load(int(rng.integers(len(grid.get_loads()))), float(rng.integers(10)))
        else:
            grid.consider_only_main_component(False)
    except RuntimeError:
        return False  # a substation off its switches, too many buses, no bus to go back to, nothing left
    return True


def _random_grid(base, rng, nb_max):
    grid = base.copy()
    for _ in range(int(rng.integers(1, nb_max + 1))):
        _random_action(grid, rng)
    return grid


class TestCompare(unittest.TestCase):
    """what compare_network_input says of the switches"""

    def setUp(self):
        self.grid = _four_substations()

    def test_a_switch(self):
        """a switch that moves no element, which nothing else tells"""
        other = self.grid.copy()
        self.assertEqual(compare_network_input(self.grid, other, tol=0.), {})
        load = self.grid.get_loads()[0]
        for grid in (self.grid, other):
            grid.set_substation_topology_kind(load.sub_id, BB)
        sub = other.get_substations()[load.sub_id]
        positions = np.array([sw.open for sw in other.get_switches()])
        moved = np.array([sw.sub_id == sub.id and sw.kind != SwitchKind.INTERNAL_CONNECTION for sw in other.get_switches()])
        breaker = _breaker(other)
        positions[breaker] = True
        other.update_switches(moved, positions)
        other.set_substation_topology_kind(load.sub_id, BB)
        other.change_bus_load(0, load.bus_id)
        other.reactivate_load(0)
        res = compare_network_input(self.grid, other, tol=0.)
        self.assertEqual(res["switches"], {f"{breaker}": {"open": (False, True)}})
        self.assertEqual(compare_network_input(self.grid, other, tol=0., what="setpoints"), res)
        self.assertEqual(compare_network_input(self.grid, other, tol=0., what="structure"), {})

    def test_kind_of_a_substation(self):
        other = self.grid.copy()
        other.set_substation_topology_kind(1, BB)
        self.assertEqual(compare_network_input(self.grid, other, tol=0.), {"substations": {"1": {"topology_kind": (NB, BB)}}})

    def test_with_and_without(self):
        other = _load(pn.create_four_substations_node_breaker_network(), only_main_component=False)
        res = compare_network_input(self.grid, other, tol=0., what="structure")
        self.assertEqual(res["grid_structure"]["has_detailed_topology"], (True, False))
        self.assertIn("size", res["switches"])
        self.assertIn("node_id", res["loads"]["0"])

    def test_declaration(self):
        """a switch more between the same two nodes: another structure"""
        net = pn.create_four_substations_node_breaker_network()
        sw = net.get_switches(all_attributes=True).iloc[0]
        net.create_switches(id="ZZZ", voltage_level_id=sw["voltage_level_id"], node1=int(sw["node1"]), node2=int(sw["node2"]),
                            kind="DISCONNECTOR", open=True)
        other = _load(net, detailed_topology=True, only_main_component=False)
        res = compare_network_input(self.grid, other, tol=0., what="structure")
        self.assertIn("nb_switches", next(iter(res["substations"].values())))
        with self.assertRaisesRegex(RuntimeError, "switch"):
            GridDelta.from_grids(self.grid, other)

    def test_what_a_projection_left(self):
        """the end of a line without switches, put off with the other end: closing the switch again
        brings it back, unless the user opened it too"""
        grid = _mixed(only_main_component=False)
        line = [el for el in grid.get_lines() if el.name == "LINE_BB1"][0]
        grid.set_switch_open(_breaker(grid, TerminalKind.LINE_SIDE_1, line.id), True)
        other = grid.copy()
        other.deactivate_powerline_side2(line.id)
        self.assertEqual(list(compare_network_input(grid, other, tol=0.)), ["projection"])


class TestRoundTrip(unittest.TestCase):
    def _check(self, g1, g2):
        delta = GridDelta.from_grids(g1, g2)
        grid = delta.apply(g1, copy=True)
        self.assertEqual(compare_network_input(grid, g2, tol=0.), {})
        self.assertEqual(_positions(grid), _positions(g2))
        self.assertEqual(_kinds(grid), _kinds(g2))
        self.assertEqual(len(GridDelta.from_grids(grid, g2)), 0)
        return delta, grid

    def test_one_switch(self):
        """the grid follows its switches after the delta: the one it opened, closed, brings the load back"""
        g1 = _four_substations()
        g2 = g1.copy()
        g2.deactivate_load(0)
        delta, grid = self._check(g1, g2)
        self.assertEqual(set(_kinds(grid)), {NB})
        # neither the status nor the bus of the load: its switch says them
        self.assertEqual(delta.fields(), ["switch_open"])
        self.assertEqual(len(delta), len(g1.get_own_breakers(TerminalKind.LOAD, 0)))
        grid.set_switch_open(_breaker(grid), False)
        self.assertTrue(grid.get_loads()[0].connected)
        self._check(g2, g1)

    def test_off_its_switches(self):
        """a substation a bus action took off its switches, and back"""
        g1 = _four_substations()
        g2 = g1.copy()
        load = g1.get_loads()[0]
        g2.change_bus_load(0, load.sub_id + g1.get_n_sub() * (1 - load.bus_id // g1.get_n_sub()))
        self.assertEqual(g2.get_substation_topology_kind(load.sub_id), BB)
        delta, _ = self._check(g1, g2)
        self.assertEqual(delta.fields(), ["load_bus", "substation_topology_kind"])
        delta, _ = self._check(g2, g1)
        self.assertEqual(delta.fields(), ["substation_topology_kind"])

    def test_sections_off_their_switches(self):
        """the bus a busbar section keeps in a substation off its switches is part of the grid"""
        g1 = _four_substations()
        g2 = g1.copy()
        for grid in (g1, g2):
            grid.set_substation_topology_kind(1, NB)
        sections = [el for el in g1.get_busbar_sections() if el.sub_id == 1]
        coupler = [sw.id for sw in g2.get_switches() if sw.sub_id == 1 and sw.kind == SwitchKind.BREAKER]
        for sw in coupler:
            g2.set_switch_open(sw, True)
        for grid in (g1, g2):
            grid.set_substation_topology_kind(1, BB)
        self.assertNotEqual([g1.get_busbar_sections()[el.id].bus_id for el in sections],
                            [g2.get_busbar_sections()[el.id].bus_id for el in sections])
        delta, _ = self._check(g1, g2)
        self.assertIn("busbar_section_kept_bus", delta.fields())
        self._check(g2, g1)

    def test_same_result(self):
        """a solver warm before the delta gives what the second grid gives"""
        g1 = _four_substations(only_main_component=True)
        g2 = g1.copy()
        g2.deactivate_load(0)
        load = g2.get_loads()[1]
        g2.change_p_load(1, load.target_p_mw + 5.)
        self.assertGreater(g1.ac_pf(_flat(g1), 30, 1e-10).shape[0], 0)
        GridDelta.from_grids(g1, g2).apply(g1)
        V1, V2 = g1.ac_pf(_flat(g1), 30, 1e-10), g2.ac_pf(_flat(g2), 30, 1e-10)
        self.assertGreater(V2.shape[0], 0)
        np.testing.assert_allclose(V1, V2, atol=1e-9)

    def _check_random(self, base, seeds):
        """any grid from any other, both ways; then the same actions on both keep them equal"""
        for seed in seeds:
            with self.subTest(seed=seed):
                rng = np.random.default_rng(seed)
                g1 = _random_grid(base, rng, 6)
                g2 = _random_grid(g1, rng, 8)
                self._check(g2, g1)
                _, grid = self._check(g1, g2)
                for step in range(5):
                    state = rng.bit_generator.state
                    took = _random_action(grid, rng)
                    rng.bit_generator.state = state
                    self.assertEqual(_random_action(g2, rng), took)
                    self.assertEqual(compare_network_input(grid, g2, tol=0.), {}, f"step {step}")

    def test_random(self):
        self._check_random(_four_substations(), range(40))

    def test_random_half_open(self):
        self._check_random(_mixed(only_main_component=False, keep_half_open_lines=True), range(40))

    def test_random_mixed(self):
        self._check_random(_mixed(only_main_component=False), range(40))

    def test_random_main_component(self):
        self._check_random(_mixed(only_main_component=True), range(40))

    def test_random_main_component_half_open(self):
        self._check_random(_mixed(only_main_component=True, keep_half_open_lines=True), range(40, 80))

    def test_another_grid(self):
        """a delta applied to a grid it was not made from, or a substation of it alone: the switches of
        that grid do not say what those of the first did, and what the delta gives must still be
        possible (the two ends of a branch, an end held off that now follows its switches, the bus
        of a section in a substation that follows them)"""
        for name, base in (("four", _four_substations()), ("half_open", _mixed(only_main_component=False, keep_half_open_lines=True)),
                           ("main", _mixed(only_main_component=True, keep_half_open_lines=True))):
            for seed in range(120):
                with self.subTest(grid=name, seed=seed):
                    rng = np.random.default_rng(seed)
                    g1 = _random_grid(base, rng, 12)
                    delta = GridDelta.from_grids(g1, _random_grid(g1, rng, 12))
                    grid = delta.apply(_random_grid(base, rng, 12), copy=True)
                    # what it gives is there: a second time, no end put off by the first comes back
                    self.assertEqual(compare_network_input(delta.apply(grid, copy=True), grid, tol=0.), {})
                    sub_id = int(rng.integers(base.get_n_sub()))
                    try:
                        part = delta.select(substations=[sub_id], grid=g1)
                    except RuntimeError as exc:
                        self.assertIn("cut", str(exc))
                        continue
                    part.apply(g1, copy=True)

    def test_an_island_left_alone(self):
        """a bus action cuts a part of the grid off and nothing cleans it up, which a projection does:
        the delta says where these elements are, and the substations keep their switches"""
        g1 = _mixed(only_main_component=True)
        g2 = g1.copy()
        g2.deactivate_powerline_side2([el for el in g1.get_lines() if el.name == "TIE"][0].id)
        g2.set_substation_topology_kind(0, BB)
        _, grid = self._check(g1, g2)
        self.assertEqual(_kinds(grid), _kinds(g2))


class TestRefusals(unittest.TestCase):
    def test_with_and_without(self):
        """one grid with a detailed topology and not the other: said so, and not that their
        substations differ"""
        g1 = _four_substations()
        g2 = _load(pn.create_four_substations_node_breaker_network(), only_main_component=False)
        with self.assertRaisesRegex(RuntimeError, "detailed topology"):
            GridDelta.from_grids(g1, g2)
        other = g2.copy()
        other.change_p_load(0, 1.)
        with self.assertRaisesRegex(RuntimeError, "detailed topology"):
            GridDelta.from_grids(g2, other).apply(g1)

    def test_other_projection(self):
        """the same switches do not give the same grid"""
        g1 = _four_substations()
        g2 = g1.copy()
        g2.set_projection_keeps_main_component(not g1.get_projection_keeps_main_component())
        with self.assertRaisesRegex(RuntimeError, "projected"):
            GridDelta.from_grids(g1, g2)
        other = g1.copy()
        other.deactivate_load(0)
        with self.assertRaisesRegex(RuntimeError, "projected"):
            GridDelta.from_grids(g1, other).apply(g2)
        self.assertIn("projection_keeps_main_component", compare_network_input(g1, g2, tol=0.)["projection"])


class TestParts(unittest.TestCase):
    """select, drop, without and the keyword switches: the topology of a substation goes whole"""

    def setUp(self):
        self.g1 = _four_substations()
        self.g2 = self.g1.copy()
        loads = self.g1.get_loads()
        self.load = loads[0]
        self.other = next(el for el in loads if el.sub_id != self.load.sub_id)
        self.g2.deactivate_load(self.load.id)
        self.g2.deactivate_load(self.other.id)
        self.g2.change_p_load(self.load.id, 3.)
        self.delta = GridDelta.from_grids(self.g1, self.g2)

    def _connected(self, delta):
        grid = delta.apply(self.g1, copy=True)
        grid.project_switches()
        return [grid.get_loads()[el.id].connected for el in (self.load, self.other)]

    def test_one_substation(self):
        for fields in (None, ["topology"], ["topology", "status"], ["switch"]):
            with self.subTest(fields=fields):
                part = self.delta.select(fields, substations=[self.load.sub_id], grid=self.g1)
                self.assertEqual(self._connected(part), [False, True])
                rest = self.delta.drop(fields, substations=[self.load.sub_id], grid=self.g1)
                self.assertEqual(self._connected(rest), [True, False])
        whole = part.apply(rest.apply(self.g1, copy=True))
        self.assertEqual(compare_network_input(whole, self.g2, tol=0.), {})
        part = self.delta.select(elements={"substation": [self.load.sub_id]}, grid=self.g1)
        self.assertEqual(self._connected(part), [False, True])
        with self.assertRaisesRegex(RuntimeError, "needs the grid"):
            self.delta.select(elements={"substation": [self.load.sub_id]})

    def test_an_element_alone(self):
        """refused for its connection, which its substation gives"""
        elements = {"load": [self.load.id]}
        for fun in (self.delta.select, self.delta.drop):
            for fields in (None, ["load_status"], ["topology"]):
                with self.assertRaisesRegex(RuntimeError, f"substations=\\[{self.load.sub_id}\\]"):
                    fun(fields, elements=elements, grid=self.g1)
            with self.assertRaisesRegex(RuntimeError, "needs the grid"):
                fun(fields, elements=elements)
        part = self.delta.select(["load_p"], elements=elements)
        self.assertEqual(part.fields(), ["load_p"])
        # one whose substation does not change can be named
        elsewhere = next(el for el in self.g1.get_generators() if el.sub_id not in (self.load.sub_id, self.other.sub_id))
        self.assertEqual(len(self.delta.select(elements={"gen": [elsewhere.id]}, grid=self.g1)), 0)

    def test_a_switch_alone(self):
        g2 = self.g1.copy()
        bays = [sw for sw in g2.get_switches() if sw.sub_id == self.load.sub_id and sw.kind == SwitchKind.BREAKER][:2]
        for sw in bays:
            g2.set_switch_open(sw.id, True)
        delta = GridDelta.from_grids(self.g1, g2)
        with self.assertRaisesRegex(RuntimeError, "whole"):
            delta.select(elements={"switch": [bays[0].id]}, grid=self.g1)
        with self.assertRaisesRegex(RuntimeError, "needs the grid"):
            delta.select(elements={"switch": [bays[0].id]})
        both = delta.select(elements={"switch": [sw.id for sw in bays]}, grid=self.g1)
        self.assertEqual(_positions(both.apply(self.g1, copy=True)), _positions(g2))

    def test_without(self):
        """one substation in common, the other not"""
        g3 = self.g1.copy()
        g3.deactivate_load(self.load.id)
        common = GridDelta.from_grids(self.g1, g3)
        with self.assertRaisesRegex(RuntimeError, "needs the grid"):
            self.delta.without(common)
        left = self.delta.without(common, grid=self.g1)
        self.assertEqual(self._connected(left), [True, False])
        self.assertEqual(len(common.without(self.delta)), 0)
        # a second switch in the substation: all of it, the common switch included
        extra = next(sw.id for sw in g3.get_switches() if sw.sub_id == self.load.sub_id and not sw.open
                     and sw.kind == SwitchKind.BREAKER)
        g3.set_switch_open(extra, True)
        left = GridDelta.from_grids(self.g1, g3).without(self.delta, grid=self.g1)
        self.assertEqual(_positions(left.apply(self.g1, copy=True)), _positions(g3))

    def test_keyword_switches(self):
        grid = self.delta.apply(self.g1, copy=True, topology=False)
        self.assertEqual(_positions(grid), _positions(self.g1))
        self.assertTrue(grid.get_loads()[self.load.id].connected)
        self.assertEqual(grid.get_loads()[self.load.id].target_p_mw, 3.)
        # the switches say the statuses
        grid = self.delta.apply(self.g1, copy=True, status=False)
        self.assertEqual(compare_network_input(grid, self.g2, tol=0.), {})
        grid = self.delta.apply(self.g1, copy=True, topology=False, switch=True)
        self.assertEqual(_positions(grid), _positions(self.g2))
        with self.assertRaisesRegex(RuntimeError, "whole"):
            self.delta.filtered(substation=False)

    def test_statuses_only_of_a_substation_off_its_switches(self):
        """the connection of its elements is theirs: it goes without the switches, as a bus action"""
        g2 = self.g1.copy()
        g2.set_substation_topology_kind(self.load.sub_id, BB)
        g2.deactivate_load(self.load.id)
        delta = GridDelta.from_grids(self.g1, g2)
        part = delta.select(["load_status"], elements={"load": [self.load.id]}, grid=self.g1)
        grid = part.apply(self.g1, copy=True)
        self.assertFalse(grid.get_loads()[self.load.id].connected)
        self.assertEqual(grid.get_substation_topology_kind(self.load.sub_id), BB)


class TestToTopoAction(unittest.TestCase):
    def test_where_the_switches_lead(self):
        """the action puts every element where the delta does"""
        base = _four_substations()
        nb_done = 0
        for seed in range(60):
            rng = np.random.default_rng(seed)
            g2 = base.copy()
            switches = _operable(base)
            for sw in rng.choice(switches, 3, replace=False):
                g2.set_switch_open(int(sw), bool(rng.integers(2)))
            delta = GridDelta.from_grids(base, g2)
            try:
                act = delta.to_topo_action(base)
            except ValueError as exc:
                self.assertRegex(str(exc), "shunt|SVC|HVDC|static|end")
                continue
            grid = base.copy()
            act.check_validity(grid)
            act.apply_to_gridmodel(grid)
            for get in ("get_loads", "get_generators"):
                self.assertEqual([(el.connected, el.bus_id) for el in getattr(grid, get)()],
                                 [(el.connected, el.bus_id) for el in getattr(g2, get)()])
            for get in ("get_lines", "get_trafos"):
                self.assertEqual([(el.connected1, el.connected2, el.bus1_id, el.bus2_id) for el in getattr(grid, get)()],
                                 [(el.connected1, el.connected2, el.bus1_id, el.bus2_id) for el in getattr(g2, get)()])
            nb_done += not act.is_do_nothing()
        self.assertGreater(nb_done, 5)

    def test_refused(self):
        """what the switches do to an SVC is no part of a TopoAction"""
        g1 = _four_substations()
        g2 = g1.copy()
        g2.deactivate_svc(0)
        with self.assertRaisesRegex(ValueError, "SVC 0"):
            GridDelta.from_grids(g1, g2).to_topo_action(g1)


class TestSaved(unittest.TestCase):
    def test_pickle_and_binary(self):
        g1 = _mixed(only_main_component=True)
        g2 = _random_grid(g1, np.random.default_rng(3), 8)
        delta = GridDelta.from_grids(g1, g2)
        self.assertIn("switch_open", delta.fields())
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "delta.lsd")
            delta.save_binary(path)
            for other in (pickle.loads(pickle.dumps(delta)), GridDelta.load_binary(path)):
                self.assertEqual(other, delta)
                self.assertEqual(compare_network_input(other.apply(g1, copy=True), g2, tol=0.), {})


if __name__ == "__main__":
    unittest.main()
