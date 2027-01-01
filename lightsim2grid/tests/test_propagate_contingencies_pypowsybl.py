# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""`propagate_contingencies`: a contingency also takes down what stands on the same piece of
a node-breaker substation, up to the breakers.

The four-substations network has a breaker on every feeder, so nothing propagates on it as
delivered. The tests hang extra equipment on the feeder of LINE_S2S3 (node 6 of S2VL1, behind
the breaker between nodes 5 and 6; the busbar section is node 0) to make it do so.

`TestFromLSGrid` propagates from the detailed topology of an `LSGrid`, against the pypowsybl network
it was loaded from.
"""

import unittest
import copy
import json
import os
import pathlib
import pickle
import tempfile
import warnings

import numpy as np

try:
    import pypowsybl.network as pn
    from lightsim2grid.network import (ContingencyPropagator, propagate_contingencies,
                                       group_equivalent_contingencies, init_from_pypowsybl)
    from lightsim2grid.elements import TopologyKind
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False


def _net_with_stuff_on_the_feeder(kind="DISCONNECTOR", is_open=False):
    """LOAD_FEEDER hangs on the line's terminal through one switch; LOAD_BEHIND_BREAKER
    hangs on the busbar side of the line's breaker (node 5)."""
    net = pn.create_four_substations_node_breaker_network()
    net.create_loads(id=["LOAD_FEEDER", "LOAD_BEHIND_BREAKER"], voltage_level_id=["S2VL1", "S2VL1"],
                     node=[20, 21], p0=[1., 1.], q0=[0., 0.])
    net.create_switches(id=["SW_FEEDER", "SW_BEHIND"], voltage_level_id=["S2VL1", "S2VL1"],
                        node1=[6, 5], node2=[20, 21], kind=[kind, "DISCONNECTOR"],
                        open=[is_open, False])
    return net


def _net_with_a_transformer_bay(line_has_breaker):
    """A substation S5: S5VL1 holds a busbar section, the bay of line L5 (to S3VL1, with or
    without a breaker at S5VL1) and the bay of transformer T5 (behind a breaker); S5VL2, the other
    side of T5, is connected to S2VL1 by line L6, and L7 joins S3VL1 and S2VL1."""
    net = pn.create_four_substations_node_breaker_network()
    net.create_substations(id="S5", country="FR")
    net.create_voltage_levels(id=["S5VL1", "S5VL2"], substation_id=["S5", "S5"],
                              topology_kind=["NODE_BREAKER"] * 2, nominal_v=[400., 400.],
                              high_voltage_limit=[440., 440.], low_voltage_limit=[360., 360.])
    net.create_busbar_sections(id=["S5VL1_BBS", "S5VL2_BBS"], voltage_level_id=["S5VL1", "S5VL2"], node=[0, 0])
    switches = [("S5VL1", "S5_L5_D", 0, 4 if line_has_breaker else 1, "DISCONNECTOR")]
    if line_has_breaker:
        switches.append(("S5VL1", "S5_L5_B", 4, 1, "BREAKER"))
    switches += [("S5VL1", "S5_T5_D", 0, 2, "DISCONNECTOR"), ("S5VL1", "S5_T5_B", 2, 3, "BREAKER"),
                 ("S5VL2", "S5b_T5_D", 0, 2, "DISCONNECTOR"), ("S5VL2", "S5b_T5_B", 2, 1, "BREAKER"),
                 ("S5VL2", "S5b_L6_D", 0, 4, "DISCONNECTOR"), ("S5VL2", "S5b_L6_B", 4, 3, "BREAKER"),
                 ("S3VL1", "S3_L5_D", 0, 60, "DISCONNECTOR"), ("S3VL1", "S3_L5_B", 60, 61, "BREAKER"),
                 ("S2VL1", "S2_L6_D", 0, 60, "DISCONNECTOR"), ("S2VL1", "S2_L6_B", 60, 61, "BREAKER"),
                 ("S3VL1", "S3_L7_D", 0, 62, "DISCONNECTOR"), ("S3VL1", "S3_L7_B", 62, 63, "BREAKER"),
                 ("S2VL1", "S2_L7_D", 0, 62, "DISCONNECTOR"), ("S2VL1", "S2_L7_B", 62, 63, "BREAKER")]
    net.create_switches(id=[s[1] for s in switches], voltage_level_id=[s[0] for s in switches],
                        node1=[s[2] for s in switches], node2=[s[3] for s in switches],
                        kind=[s[4] for s in switches], open=[False] * len(switches))
    net.create_lines(id=["L5", "L6", "L7"], voltage_level1_id=["S5VL1", "S5VL2", "S3VL1"], node1=[1, 3, 63],
                     voltage_level2_id=["S3VL1", "S2VL1", "S2VL1"], node2=[61, 61, 63],
                     r=[1.] * 3, x=[10.] * 3, g1=[0.] * 3, b1=[0.] * 3, g2=[0.] * 3, b2=[0.] * 3)
    net.create_2_windings_transformers(id="T5", voltage_level1_id="S5VL1", node1=3, voltage_level2_id="S5VL2",
                                       node2=1, rated_u1=400., rated_u2=400., r=0.1, x=10., g=0., b=0.)
    return net


def _net_with_lines_at_s2(switches, lines, loads=()):
    """Lines from S2VL1 to S3VL1, at the S2VL1 nodes given and in a bay of their own at S3VL1;
    `switches` (node1, node2, kind) and `loads` (id, node) at S2VL1. Node 5 of S2VL1 is on the
    busbar side of LINE_S2S3's breaker."""
    net = pn.create_four_substations_node_breaker_network()
    net.create_switches(id=[f"SW_{a}_{b}" for a, b, _ in switches], voltage_level_id=["S2VL1"] * len(switches),
                        node1=[a for a, _, _ in switches], node2=[b for _, b, _ in switches],
                        kind=[kind for _, _, kind in switches], open=[False] * len(switches))
    for pos, (line, node) in enumerate(lines):
        bay = 70 + 2 * pos
        net.create_switches(id=[f"S3_{line}_D", f"S3_{line}_B"], voltage_level_id=["S3VL1"] * 2, node1=[0, bay],
                            node2=[bay, bay + 1], kind=["DISCONNECTOR", "BREAKER"], open=[False] * 2)
        net.create_lines(id=line, voltage_level1_id="S2VL1", node1=node, voltage_level2_id="S3VL1", node2=bay + 1,
                         r=0.1, x=1., g1=0., b1=0., g2=0., b2=0.)
    for load, node in loads:
        net.create_loads(id=load, voltage_level_id="S2VL1", node=node, p0=1., q0=0.)
    return net


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestPropagateContingencies(unittest.TestCase):
    def test_nothing_to_propagate_with_a_breaker_on_every_feeder(self):
        net = pn.create_four_substations_node_breaker_network()
        res = propagate_contingencies(net, [["LINE_S2S3"], ["GH1"], ["LINE_S3S4", "LD5"]])
        self.assertEqual(res, [["LINE_S2S3"], ["GH1"], ["LINE_S3S4", "LD5"]])

    def test_equipment_on_the_feeder_goes_down_with_the_line(self):
        res = propagate_contingencies(_net_with_stuff_on_the_feeder(), [["LINE_S2S3"]])
        # the load behind the breaker is on the busbar side: it stays
        self.assertEqual(res, [["LINE_S2S3", "LOAD_FEEDER"]])

    def test_the_other_side_of_the_line_is_walked_too(self):
        net = _net_with_stuff_on_the_feeder()
        net.create_loads(id="LOAD_S3", voltage_level_id="S3VL1", node=30, p0=1., q0=0.)
        net.create_switches(id="SW_S3", voltage_level_id="S3VL1", node1=2, node2=30,
                            kind="DISCONNECTOR", open=False)
        res = propagate_contingencies(net, [["LINE_S2S3"]])
        self.assertEqual(res, [["LINE_S2S3", "LOAD_FEEDER", "LOAD_S3"]])

    def test_equipment_tripped_on_the_way_is_walked_out_of(self):
        # LINE_X hangs on the feeder of LINE_S2S3 (a breakerless tee), LOAD_X on the far end of
        # LINE_X: tripping either end of the chain takes the whole chain down
        net = pn.create_four_substations_node_breaker_network()
        net.create_switches(id=["SW_X2", "SW_X3"], voltage_level_id=["S2VL1", "S3VL1"],
                            node1=[6, 31], node2=[23, 32], kind=["DISCONNECTOR", "DISCONNECTOR"],
                            open=[False, False])
        net.create_lines(id="LINE_X", voltage_level1_id="S2VL1", node1=23, voltage_level2_id="S3VL1",
                         node2=31, r=0.1, x=1., g1=0., b1=0., g2=0., b2=0.)
        net.create_loads(id="LOAD_X", voltage_level_id="S3VL1", node=32, p0=1., q0=0.)
        res = propagate_contingencies(net, [["LINE_S2S3"], ["LOAD_X"], ["LINE_X"]])
        self.assertEqual(res, [["LINE_S2S3", "LINE_X", "LOAD_X"],
                               ["LOAD_X", "LINE_X", "LINE_S2S3"],
                               ["LINE_X", "LINE_S2S3", "LOAD_X"]])
        unique, inverse = group_equivalent_contingencies(res)
        self.assertEqual(inverse, [0, 0, 0])

    def test_a_load_break_switch_is_not_a_breaker(self):
        res = propagate_contingencies(_net_with_stuff_on_the_feeder(kind="LOAD_BREAK_SWITCH"), [["LINE_S2S3"]])
        self.assertEqual(res, [["LINE_S2S3", "LOAD_FEEDER"]])

    def test_a_breaker_stops_the_walk(self):
        # the walk stops at the load's breaker. The line's node then holds only breakers: powsybl
        # opens none of them and only disconnects the line's terminal, so the load stays fed from
        # the busbar through that node
        res = propagate_contingencies(_net_with_stuff_on_the_feeder(kind="BREAKER"), [["LINE_S2S3"]])
        self.assertEqual(res, [["LINE_S2S3"]])
        # the same with the load also fed from the busbar section (node 0) behind its breaker
        net = _net_with_stuff_on_the_feeder(kind="BREAKER")
        net.create_switches(id="SW_BBS_FEEDER", voltage_level_id="S2VL1", node1=0, node2=20,
                            kind="DISCONNECTOR", open=False)
        self.assertEqual(propagate_contingencies(net, [["LINE_S2S3"]]), [["LINE_S2S3"]])

    def test_breakers_right_at_the_terminal_stay_closed(self):
        # (OpenLoadFlow's security analysis reports the same disconnected elements and opens no
        # switch on these networks)
        # X's node holds only breakers, to the busbar side and to M: M stays fed through X's node
        net = _net_with_lines_at_s2([(5, 40, "BREAKER"), (40, 41, "BREAKER")], [("X", 40), ("M", 41)])
        propagator = ContingencyPropagator(net)
        propagator.add_contingencies([["X"], ["M"]])
        self.assertEqual(propagator.propagate_contingencies(), [["X"], ["M"]])
        self.assertEqual(propagator.opened_sides(), [{}, {}])
        self.assertEqual(propagator.dead_ends(), [{}, {}])
        # the same behind a disconnector: X's node holds it alone, the node after it only breakers
        net = _net_with_lines_at_s2([(40, 42, "DISCONNECTOR"), (5, 42, "BREAKER"), (42, 41, "BREAKER")],
                                    [("X", 40), ("M", 41)])
        self.assertEqual(propagate_contingencies(net, [["X"], ["M"]]), [["X"], ["M"]])
        # X and M joined by a breaker and nothing else: each is left at a dead end by the other
        for link in ([(40, 41, "BREAKER")], [(40, 42, "DISCONNECTOR"), (42, 41, "BREAKER")]):
            with self.subTest(link=link):
                net = _net_with_lines_at_s2(link, [("X", 40), ("M", 41)])
                propagator = ContingencyPropagator(net)
                propagator.add_contingencies([["X"], ["M"]])
                self.assertEqual(propagator.propagate_contingencies(), [["X"], ["M"]])
                self.assertEqual(propagator.opened_sides(), [{}, {}])
                self.assertEqual(propagator.dead_ends(), [{"M": 1}, {"X": 1}])

    def test_a_junction_of_breakers_is_walked_through(self):
        # X's node also holds a disconnector (to load W), so its breaker is not left closed; the
        # node behind it holds only breakers: powsybl walks through and opens the next ones, which
        # leaves M alone right behind its breaker (OpenLoadFlow's security analysis reports it so)
        net = _net_with_lines_at_s2([(40, 43, "DISCONNECTOR"), (40, 42, "BREAKER"), (5, 42, "BREAKER"),
                                     (42, 41, "BREAKER")], [("X", 40), ("M", 41)], [("W", 43)])
        propagator = ContingencyPropagator(net)
        propagator.add_contingencies([["X"]])
        self.assertEqual(propagator.propagate_contingencies(), [["X", "W", "M"]])
        self.assertEqual(propagator.opened_sides(), [{"M": 1}])

    def test_an_open_switch_stops_the_walk(self):
        res = propagate_contingencies(_net_with_stuff_on_the_feeder(is_open=True), [["LINE_S2S3"]])
        self.assertEqual(res, [["LINE_S2S3"]])

    def test_tripping_the_load_takes_the_line(self):
        # the walk from the load goes through the disconnector to node 6, where the line stands:
        # the line is equipment on the way, so it is tripped (powsybl does the same)
        res = propagate_contingencies(_net_with_stuff_on_the_feeder(), [["LOAD_FEEDER"]])
        self.assertEqual(res, [["LOAD_FEEDER", "LINE_S2S3"]])

    def test_order_duplicates_and_independence_between_contingencies(self):
        net = _net_with_stuff_on_the_feeder()
        res = propagate_contingencies(net, [["LINE_S2S3", "LOAD_FEEDER", "LINE_S2S3"], ["GH1"], []])
        self.assertEqual(res, [["LINE_S2S3", "LOAD_FEEDER"], ["GH1"], []])

    def test_hvdc_line_and_stations(self):
        net = pn.create_four_substations_node_breaker_network()
        self.assertEqual(propagate_contingencies(net, [["HVDC1"]]), [["HVDC1", "VSC1", "VSC2"]])
        self.assertEqual(propagate_contingencies(net, [["VSC1"]]), [["VSC1", "HVDC1", "VSC2"]])

    def test_busbar_section_is_walked_through(self):
        # tripping a busbar section opens the breakers around it: each feeder of that section is
        # left alone behind its breaker, so it is disconnected; the coupler leads to the other
        # section, still energized, so that section and its feeders stay
        net = pn.create_four_substations_node_breaker_network()
        self.assertEqual(propagate_contingencies(net, [["S1VL2_BBS1"]]),
                         [["S1VL2_BBS1", "SHUNT", "GH3", "GH2", "GH1", "TWT"]])

    def test_equipment_left_alone_behind_an_opened_breaker(self):
        # S5VL1: a busbar section, the bay of L5 and the bay of T5 (behind its breaker); T5's
        # other side is connected through L6, so nothing is islanded (OpenLoadFlow's security
        # analysis reports the same disconnected elements on this network)
        for line_has_breaker, expected in (
                (True, [["L5"], ["T5"], ["S5VL1_BBS", "T5", "L5"]]),
                # L5 has no breaker at S5VL1: its walk takes the busbar section, whose breakers
                # open, which leaves T5 alone in its bay
                (False, [["L5", "T5"], ["T5"], ["S5VL1_BBS", "L5", "T5"]])):
            with self.subTest(line_has_breaker=line_has_breaker):
                net = _net_with_a_transformer_bay(line_has_breaker)
                self.assertEqual(propagate_contingencies(net, [["L5"], ["T5"], ["S5VL1_BBS"]]), expected)

    def test_opened_sides(self):
        # what is cut off behind an opened breaker is disconnected at that end only (as
        # OpenLoadFlow opens the side of each terminal it disconnects); what the walk meets, and
        # the contingency itself, at all ends
        for line_has_breaker, expected in (
                (True, [{}, {}, {"T5": 1, "L5": 1}]),
                (False, [{"T5": 1}, {}, {"T5": 1}])):
            with self.subTest(line_has_breaker=line_has_breaker):
                net = _net_with_a_transformer_bay(line_has_breaker)
                propagator = ContingencyPropagator(net)
                propagator.add_contingencies([["L5"], ["T5"], ["S5VL1_BBS"]])
                self.assertEqual(propagator.opened_sides(), expected)
        # the line itself, met by the walk: opened at both ends
        net = _net_with_stuff_on_the_feeder()
        propagator = ContingencyPropagator(net)
        propagator.add_contingencies([["LOAD_FEEDER"]])
        self.assertEqual(propagator.propagate_contingencies(), [["LOAD_FEEDER", "LINE_S2S3"]])
        self.assertEqual(propagator.opened_sides(), [{}])

    def test_a_branch_left_at_a_dead_end(self):
        # L5 has no breaker at S5VL1: its walk takes the busbar section and opens T5's breaker.
        # With T5 further behind it (a disconnector, a fictitious breaker or an internal
        # connection in between), powsybl only opens the breaker: T5 stays in service, fed from
        # S5VL2, with a bus of its own at S5VL1 (OpenLoadFlow's security analysis reports it so)
        for link in ("DISCONNECTOR", "BREAKER", "INTERNAL_CONNECTION"):
            with self.subTest(link=link):
                net = _net_with_a_transformer_bay(line_has_breaker=False)
                net.remove_elements(["T5"])
                if link == "INTERNAL_CONNECTION":
                    net.create_internal_connections(voltage_level_id="S5VL1", node1=3, node2=30)
                else:
                    net.create_switches(id="S5_T5_X", voltage_level_id="S5VL1", node1=3, node2=30, kind=link,
                                        open=False, fictitious=(link == "BREAKER"))
                net.create_2_windings_transformers(id="T5", voltage_level1_id="S5VL1", node1=30,
                                                   voltage_level2_id="S5VL2", node2=1, rated_u1=400.,
                                                   rated_u2=400., r=0.1, x=10., g=0., b=0.)
                propagator = ContingencyPropagator(net)
                propagator.add_contingencies([["L5"], ["T5"]])
                self.assertEqual(propagator.propagate_contingencies(), [["L5"], ["T5"]])
                self.assertEqual(propagator.opened_sides(), [{}, {}])
                self.assertEqual(propagator.dead_ends(), [{"T5": 1}, {}])
                # simulated opened at that side, which tells it apart from L5 alone
                self.assertEqual(group_equivalent_contingencies([["L5"], ["L5"]], propagator.dead_ends()[:1] + [{}]),
                                 ([["L5"], ["L5"]], [0, 1]))
                self.assertEqual(propagator.group_contingencies(), ([["L5"], ["T5"]], [0, 1]))
        # an open switch on T5's node does not count: T5 is still right behind its breaker
        net = _net_with_a_transformer_bay(line_has_breaker=False)
        net.create_loads(id="LD_X", voltage_level_id="S5VL1", node=31, p0=1., q0=0.)
        net.create_switches(id="S5_X", voltage_level_id="S5VL1", node1=3, node2=31, kind="DISCONNECTOR", open=True)
        propagator = ContingencyPropagator(net)
        propagator.add_contingencies([["L5"]])
        self.assertEqual(propagator.propagate_contingencies(), [["L5", "T5"]])
        self.assertEqual(propagator.opened_sides(), [{"T5": 1}])
        self.assertEqual(propagator.dead_ends(), [{}])

    def test_group_tells_the_opened_sides_apart(self):
        unique, inverse = group_equivalent_contingencies([["A", "B"], ["B", "A"], ["A", "B"]],
                                                         [{"B": 1}, {"B": 1}, {}])
        self.assertEqual(unique, [["A", "B"], ["A", "B"]])
        self.assertEqual(inverse, [0, 0, 1])

    def test_a_fictitious_breaker_is_walked_through(self):
        # powsybl does not open a fictitious breaker: L5's is then as if L5 had none
        net = _net_with_a_transformer_bay(line_has_breaker=True)
        net.update_switches(id="S5_L5_B", fictitious=True)
        self.assertEqual(propagate_contingencies(net, [["L5"]]), [["L5", "T5"]])

    def test_what_is_left_behind_an_opened_breaker(self):
        # L5 has no breaker at S5VL1, so the walk takes the busbar section and opens T5's breaker
        # and the breakers of the other feeders
        net = _net_with_a_transformer_bay(line_has_breaker=False)
        # a load next to T5, behind its breaker: still fed through T5, both stay
        net.create_loads(id="LD_T5", voltage_level_id="S5VL1", node=10, p0=1., q0=0.)
        net.create_switches(id="S5_LDT5_D", voltage_level_id="S5VL1", node1=3, node2=10,
                            kind="DISCONNECTOR", open=False)
        self.assertEqual(propagate_contingencies(net, [["L5"]]), [["L5"]])

        # a feeder holding only injections: nothing feeds them any more, they are disconnected
        net = _net_with_a_transformer_bay(line_has_breaker=False)
        net.create_switches(id=["S5_INJ_B", "S5_INJ_D1", "S5_INJ_D2"], voltage_level_id=["S5VL1"] * 3,
                            node1=[0, 20, 20], node2=[20, 21, 22], kind=["BREAKER", "DISCONNECTOR", "DISCONNECTOR"],
                            open=[False] * 3)
        net.create_loads(id="LD_INJ", voltage_level_id="S5VL1", node=21, p0=1., q0=0.)
        net.create_generators(id="G_INJ", voltage_level_id="S5VL1", node=22, target_p=1., min_p=0., max_p=10.,
                              target_v=400., voltage_regulator_on=False, target_q=0.)
        self.assertEqual(sorted(propagate_contingencies(net, [["L5"]])[0]), ["G_INJ", "L5", "LD_INJ", "T5"])

    def test_bus_breaker_network_does_not_propagate(self):
        net = pn.create_eurostag_tutorial_example1_network()
        names = list(net.get_lines().index[:1]) + list(net.get_generators().index[:1])
        self.assertEqual(propagate_contingencies(net, [names]), [names])

    def test_internal_connection(self):
        # a load joined to the line's terminal by an internal connection (no switch on it)
        net = pn.create_four_substations_node_breaker_network()
        net.create_loads(id="LOAD_IC", voltage_level_id="S2VL1", node=22, p0=1., q0=0.)
        net.create_internal_connections(voltage_level_id="S2VL1", node1=6, node2=22)
        expected = [["LINE_S2S3", "LOAD_IC"]]
        self.assertEqual(propagate_contingencies(net, [["LINE_S2S3"]]), expected)
        self.assertEqual(propagate_contingencies(net, [["LINE_S2S3"]], internal_connections=True), expected)
        self.assertEqual(propagate_contingencies(net, [["LINE_S2S3"]], internal_connections=False),
                         [["LINE_S2S3"]])

    def test_internal_connection_to_a_node_above_the_others(self):
        # the node behind an internal connection may be above every node with a switch or an
        # element: it was mistaken for a node of the next voltage level, whose equipment went
        # down with the load (S1VL2 comes right after S1VL1)
        def network():
            net = pn.create_four_substations_node_breaker_network()
            net.create_loads(id="LOAD_IC", voltage_level_id="S1VL1", node=22, p0=1., q0=0.)
            return net
        first = int(network().get_switches(all_attributes=True)[["node1", "node2"]].max().max()) + 1
        for node in range(first, first + 5):
            with self.subTest(node=node):
                net = network()
                net.create_internal_connections(voltage_level_id="S1VL1", node1=22, node2=node)
                self.assertEqual(propagate_contingencies(net, [["LOAD_IC"]]), [["LOAD_IC"]])

    def test_group_equivalent_contingencies(self):
        net = _net_with_stuff_on_the_feeder()
        propagated = propagate_contingencies(net, [["LINE_S2S3"], ["GH1"], ["LOAD_FEEDER"], ["GH1"]])
        # tripping the line or the load on its feeder ends in the same grid
        unique, inverse = group_equivalent_contingencies(propagated)
        self.assertEqual(unique, [["LINE_S2S3", "LOAD_FEEDER"], ["GH1"]])
        self.assertEqual(inverse, [0, 1, 0, 1])
        self.assertEqual([unique[i] for i in inverse], [propagated[0], propagated[1], propagated[0], propagated[1]])

    def test_group_ignores_order_and_keeps_the_first(self):
        unique, inverse = group_equivalent_contingencies([["B", "A"], ["A", "B"], ["A"], []])
        self.assertEqual(unique, [["B", "A"], ["A"], []])
        self.assertEqual(inverse, [0, 0, 1, 2])
        self.assertEqual(group_equivalent_contingencies([]), ([], []))

    def test_unknown_name_and_bad_input(self):
        net = pn.create_four_substations_node_breaker_network()
        with self.assertRaises(ValueError):
            propagate_contingencies(net, [["NOT_AN_ELEMENT"]])
        with self.assertRaises(ValueError):  # a switch is not an element to trip
            propagate_contingencies(net, [["S2VL1_LINES2S3_BREAKER"]])
        with self.assertRaises(TypeError):
            propagate_contingencies(net, ["LINE_S2S3"])



@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestContingencyPropagator(unittest.TestCase):
    def test_add_in_several_goes_propagate_and_group(self):
        propagator = ContingencyPropagator(_net_with_stuff_on_the_feeder())
        self.assertEqual(propagator.propagate_contingencies(), [])
        self.assertEqual(propagator.group_contingencies(), ([], []))
        propagator.add_contingencies([["LINE_S2S3"], ["GH1"]])
        self.assertEqual(propagator.propagate_contingencies(), [["LINE_S2S3", "LOAD_FEEDER"], ["GH1"]])
        propagator.add_contingencies([["LOAD_FEEDER", "LOAD_FEEDER"], ["GH1"]])
        self.assertEqual(propagator.contingencies, [["LINE_S2S3"], ["GH1"], ["LOAD_FEEDER"], ["GH1"]])
        self.assertEqual(propagator.propagate_contingencies(),
                         [["LINE_S2S3", "LOAD_FEEDER"], ["GH1"], ["LOAD_FEEDER", "LINE_S2S3"], ["GH1"]])
        unique, inverse = propagator.group_contingencies()
        self.assertEqual(unique, [["LINE_S2S3", "LOAD_FEEDER"], ["GH1"]])
        self.assertEqual(inverse, [0, 1, 0, 1])

    def test_same_result_as_the_function(self):
        net = _net_with_stuff_on_the_feeder()
        conts = [["LINE_S2S3"], ["HVDC1"], ["VSC1"], ["LOAD_FEEDER"], []]
        propagator = ContingencyPropagator(net)
        propagator.add_contingencies(conts)
        self.assertEqual(propagator.propagate_contingencies(), propagate_contingencies(net, conts))

    def test_returned_lists_are_copies(self):
        propagator = ContingencyPropagator(_net_with_stuff_on_the_feeder())
        propagator.add_contingencies([["LINE_S2S3"]])
        propagator.propagate_contingencies()[0].append("X")
        propagator.contingencies[0].append("X")
        self.assertEqual(propagator.propagate_contingencies(), [["LINE_S2S3", "LOAD_FEEDER"]])
        self.assertEqual(propagator.contingencies, [["LINE_S2S3"]])

    def test_bad_input_adds_nothing_and_clear(self):
        propagator = ContingencyPropagator(pn.create_four_substations_node_breaker_network())
        propagator.add_contingencies([["GH1"]])
        with self.assertRaises(ValueError):
            propagator.add_contingencies([["LINE_S2S3"], ["NOT_AN_ELEMENT"]])
        with self.assertRaises(TypeError):
            propagator.add_contingencies(["LINE_S2S3"])
        self.assertEqual(propagator.contingencies, [["GH1"]])
        propagator.clear()
        self.assertEqual(propagator.contingencies, [])
        self.assertEqual(propagator.propagate_contingencies(), [])


def _networks():
    """The networks of the tests above, by name."""
    d, b = "DISCONNECTOR", "BREAKER"
    res = {"four_substations": pn.create_four_substations_node_breaker_network(),
           "feeder": _net_with_stuff_on_the_feeder(),
           "feeder_breaker": _net_with_stuff_on_the_feeder(kind=b),
           "feeder_load_break_switch": _net_with_stuff_on_the_feeder(kind="LOAD_BREAK_SWITCH"),
           "feeder_open": _net_with_stuff_on_the_feeder(is_open=True),
           "bay": _net_with_a_transformer_bay(True),
           "bay_no_breaker": _net_with_a_transformer_bay(False),
           "breakers_at_the_terminal": _net_with_lines_at_s2([(5, 40, b), (40, 41, b)], [("X", 40), ("M", 41)]),
           "breakers_behind_a_disconnector": _net_with_lines_at_s2([(40, 42, d), (5, 42, b), (42, 41, b)],
                                                                   [("X", 40), ("M", 41)]),
           "dead_ends": _net_with_lines_at_s2([(40, 41, b)], [("X", 40), ("M", 41)]),
           "junction_of_breakers": _net_with_lines_at_s2([(40, 43, d), (40, 42, b), (5, 42, b), (42, 41, b)],
                                                         [("X", 40), ("M", 41)], [("W", 43)])}
    net = _net_with_a_transformer_bay(True)
    net.update_switches(id="S5_L5_B", fictitious=True)
    res["fictitious"] = net
    net = pn.create_four_substations_node_breaker_network()
    net.create_loads(id="LOAD_IC", voltage_level_id="S2VL1", node=40, p0=1., q0=0.)
    # through a node above all the others
    net.create_internal_connections(voltage_level_id=["S2VL1"] * 2, node1=[6, 41], node2=[41, 40])
    res["internal_connection"] = net
    net = pn.create_four_substations_node_breaker_network()
    net.create_batteries(id="BATT", voltage_level_id="S2VL1", node=22, max_p=10., min_p=-10., target_p=0., target_q=0.)
    net.create_switches(id="SW_BATT", voltage_level_id="S2VL1", node1=6, node2=22, kind=d, open=False)
    res["battery"] = net
    return res


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestFromLSGrid(unittest.TestCase):
    """The detailed topology of an `LSGrid` gives what the pypowsybl network gives."""

    @staticmethod
    def _load(net, **kwargs):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return init_from_pypowsybl(net, detailed_topology=True, **kwargs)

    def _check_same(self, net, grid):
        """Every element of the network (busbar sections included) tripped alone, then with the next one."""
        names = [name for getter in ("get_lines", "get_2_windings_transformers", "get_generators", "get_loads",
                                     "get_shunt_compensators", "get_static_var_compensators", "get_batteries",
                                     "get_hvdc_lines", "get_vsc_converter_stations", "get_lcc_converter_stations",
                                     "get_busbar_sections") for name in getattr(net, getter)().index]
        conts = [[name] for name in names] + [list(two) for two in zip(names[:-1], names[1:])]
        ref = ContingencyPropagator(net, internal_connections=True)
        res = ContingencyPropagator(grid)
        ref.add_contingencies(conts)
        res.add_contingencies(conts)
        for cont, expected, found in zip(conts, ref.propagate_contingencies(), res.propagate_contingencies()):
            self.assertEqual(found[:len(cont)], cont)
            self.assertEqual(sorted(found), sorted(expected), msg=str(cont))
        self.assertEqual(res.opened_sides(), ref.opened_sides())
        self.assertEqual(res.dead_ends(), ref.dead_ends())
        self.assertEqual(res.group_contingencies()[1], ref.group_contingencies()[1])
        return ref

    def test_same_as_the_network(self):
        propagated, opened, dead = 0, 0, 0
        for name, net in _networks().items():
            with self.subTest(network=name):
                ref = self._check_same(net, self._load(net))
                propagated += sum(len(p) > len(c) for p, c in zip(ref.propagate_contingencies(), ref.contingencies))
                opened += sum(len(el) for el in ref.opened_sides())
                dead += sum(len(el) for el in ref.dead_ends())
        # the comparison is worth something: each rule is met
        self.assertGreater(min(propagated, opened, dead), 0)

    def test_same_with_the_rules_of_the_loader(self):
        # an element the loader disconnects still stands on its node
        for name, net in _networks().items():
            with self.subTest(network=name):
                self._check_same(net, self._load(net, olf_rules=True))

    def test_the_switches_are_read_where_they_are_now(self):
        for name, net in _networks().items():
            grid = self._load(net)
            switches = {sw.name: sw.id for sw in grid.get_switches() if sw.name}
            table = net.get_switches()
            for sw_name in table.index[::7]:
                with self.subTest(network=name, switch=sw_name):
                    was_open = bool(table.loc[sw_name, "open"])
                    grid.set_switch_open(switches[sw_name], not was_open)
                    net.update_switches(id=sw_name, open=not was_open)
                    self._check_same(net, grid)
                    grid.set_switch_open(switches[sw_name], was_open)
                    net.update_switches(id=sw_name, open=was_open)
        # and only when the propagator is built
        net = _net_with_stuff_on_the_feeder()
        grid = self._load(net)
        sw_feeder = next(sw.id for sw in grid.get_switches() if sw.name == "SW_FEEDER")
        propagator = ContingencyPropagator(grid)
        propagator.add_contingencies([["LINE_S2S3"]])
        grid.set_switch_open(sw_feeder, True)
        self.assertEqual(propagator.propagate_contingencies(), [["LINE_S2S3", "LOAD_FEEDER"]])
        self.assertEqual(propagate_contingencies(grid, [["LINE_S2S3"]]), [["LINE_S2S3"]])

    def test_a_copied_or_saved_grid(self):
        grid = self._load(_net_with_stuff_on_the_feeder())
        conts = [["LINE_S2S3"], ["HVDC1"], ["VSC1"], ["S1VL2_BBS1"]]
        expected = propagate_contingencies(grid, conts)
        self.assertEqual(expected[:2], [["LINE_S2S3", "LOAD_FEEDER"], ["HVDC1", "VSC1", "VSC2"]])
        self.assertEqual(propagate_contingencies(copy.deepcopy(grid), conts), expected)
        self.assertEqual(propagate_contingencies(pickle.loads(pickle.dumps(grid)), conts), expected)

    def test_a_substation_off_its_switches(self):
        # its switches say nothing of its buses any more: nothing propagates there, and it is said
        net = _net_with_stuff_on_the_feeder()
        grid = self._load(net)
        sub_id = next(sub.id for sub in grid.get_substations() if sub.name == "S2VL1")
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self.assertEqual(propagate_contingencies(grid, [["LINE_S2S3"]]), [["LINE_S2S3", "LOAD_FEEDER"]])
        grid.set_substation_topology_kind(sub_id, TopologyKind.BUS_BREAKER)
        with self.assertWarnsRegex(UserWarning, "do not follow their switches"):
            res = propagate_contingencies(grid, [["LINE_S2S3"], ["S1VL2_BBS1"]])
        self.assertEqual(res[0], ["LINE_S2S3"])
        self.assertEqual(sorted(res[1]), sorted(["S1VL2_BBS1", "SHUNT", "GH3", "GH2", "GH1", "TWT"]))
        # back on its switches
        grid.set_substation_topology_kind(sub_id, TopologyKind.NODE_BREAKER)
        self.assertEqual(propagate_contingencies(grid, [["LINE_S2S3"]]), [["LINE_S2S3", "LOAD_FEEDER"]])

    def test_refused_grids(self):
        net = _net_with_stuff_on_the_feeder()
        with self.assertRaisesRegex(ValueError, "no detailed topology"):
            ContingencyPropagator(init_from_pypowsybl(net))
        grid = self._load(net)
        names = [load.name for load in grid.get_loads()]
        grid.set_load_names(names[:-1] + [""])
        with self.assertRaisesRegex(ValueError, "has no name"):
            ContingencyPropagator(grid)
        grid.set_load_names(names[:-1] + ["LINE_S2S3"])
        with self.assertRaisesRegex(ValueError, "name of another element"):
            ContingencyPropagator(grid)

    def test_names_are_checked(self):
        propagator = ContingencyPropagator(self._load(_net_with_stuff_on_the_feeder()))
        for name in ("NOT_AN_ELEMENT", "SW_FEEDER", ""):
            with self.assertRaises(ValueError):
                propagator.add_contingencies([[name]])

    def test_station_names(self):
        net = pn.create_four_substations_node_breaker_network()
        grid = init_from_pypowsybl(net)
        table = net.get_hvdc_lines()
        self.assertEqual({el.name: (el.station1.name, el.station2.name) for el in grid.get_dclines()},
                         {name: (row["converter_station1_id"], row["converter_station2_id"])
                          for name, row in table.iterrows()})
        with self.assertRaises(RuntimeError):
            grid.set_dcline_station_names(["A"], ["B", "C"])


def _documented_n1_example():
    """The code of the full N-1 example of docs/network.rst (the block that follows "A full
    N-1 of the lines and transformers"), or None when the docs are not next to the package."""
    import os
    path = os.path.join(os.path.dirname(__file__), "..", "..", "docs", "network.rst")
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    start = next(i for i, line in enumerate(lines) if "A full N-1 of the lines and transformers" in line)
    start = next(i for i in range(start, len(lines)) if lines[i].strip() == ".. code-block:: python") + 1
    code = []
    for line in lines[start:]:
        if line.strip() and not line.startswith("    "):
            break
        code.append(line[4:])
    return "\n".join(code)


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestDocumentedN1Example(unittest.TestCase):
    def test_the_example_runs_and_opens_one_end_where_the_propagation_does(self):
        from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP
        code = _documented_n1_example()
        if code is None:
            self.skipTest("docs/network.rst is not available")
        # L5 has no breaker at S5VL1: its contingency cuts T5 off at side 1 only, and T5 is
        # given a charging admittance so that this differs from tripping it
        net = _net_with_a_transformer_bay(line_has_breaker=False)
        net.update_2_windings_transformers(id="T5", b=1e-4)
        propagator = ContingencyPropagator(net)
        propagator.add_contingencies([["L5"]])
        self.assertEqual(propagator.opened_sides(), [{"T5": 1}])
        grid = init_from_pypowsybl(net)
        v_init = np.ones(grid.total_bus(), dtype=complex)
        namespace = {"net": net, "v_init": v_init, "max_iter": 10, "tol": 1e-8}
        exec(compile(code, "docs/network.rst", "exec"), namespace)
        V = namespace["V"]
        conts = [[name] for name in net.get_lines().index] + \
                [[name] for name in net.get_2_windings_transformers().index]
        self.assertEqual(V.shape[0], len(conts))

        branch_id = {name: i for i, name in enumerate(list(grid.get_line_names()) + list(grid.get_trafo_names()))}

        def ref_V(**kwargs):
            ca = ContingencyAnalysisCPP(grid)
            ca.handle_disconnected_grid = True
            ca.add_contingency(**kwargs)
            ca.compute(v_init, 10, 1e-8)
            return ca.get_voltages()[0]

        row_l5 = conts.index(["L5"])
        opened = ref_V(branch_ids=[branch_id["L5"]], branch_ids_side1=[branch_id["T5"]])
        tripped = ref_V(branch_ids=[branch_id["L5"], branch_id["T5"]])
        self.assertGreater(np.abs(opened - tripped).max(), 1e-6)
        np.testing.assert_allclose(V[row_l5], opened, atol=1e-10, rtol=0.)
        # every other row is a plain branch trip
        for k, cont in enumerate(conts):
            if k == row_l5:
                continue
            np.testing.assert_allclose(V[k], ref_V(branch_ids=[branch_id[cont[0]]]), atol=1e-10, rtol=0.,
                                       err_msg=str(cont))


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestContingencyFile(unittest.TestCase):
    """The contingencies as powsybl writes them, propagated then grouped."""
    POWSYBL_LIST = [{"id": "by_line", "elements": [{"id": "LINE_S2S3", "type": "LINE"}]},
                    {"id": "by_bbs", "elements": [{"id": "S1VL2_BBS1", "type": "BUSBAR_SECTION"}]}]

    def _check(self, given):
        propagator = ContingencyPropagator(pn.create_four_substations_node_breaker_network())
        propagator.add_contingencies(given)
        self.assertEqual(propagator.contingencies, [["LINE_S2S3"], ["S1VL2_BBS1"]])
        self.assertEqual(propagator.contingency_ids, ["by_line", "by_bbs"])
        self.assertEqual(propagator.propagate_contingencies(),
                         [["LINE_S2S3"], ["S1VL2_BBS1", "SHUNT", "GH3", "GH2", "GH1", "TWT"]])

    def test_a_list_of_powsybl_contingencies(self):
        self._check(self.POWSYBL_LIST)

    def test_a_powsybl_contingency_list(self):
        self._check({"type": "default", "version": "1.0", "name": "list", "contingencies": self.POWSYBL_LIST})

    def test_a_json_file(self):
        with tempfile.TemporaryDirectory() as dir_:
            path = os.path.join(dir_, "contingencies.json")
            with open(path, "w", encoding="utf-8") as f:
                json.dump(self.POWSYBL_LIST, f)
            self._check(path)
            self._check(pathlib.Path(path))
            net = pn.create_four_substations_node_breaker_network()
            self.assertEqual(propagate_contingencies(net, path)[0], ["LINE_S2S3"])

    def test_names_are_still_checked(self):
        propagator = ContingencyPropagator(pn.create_four_substations_node_breaker_network())
        with self.assertRaises(ValueError):
            propagator.add_contingencies([{"id": "typo", "elements": [{"id": "NOT_THERE", "type": "LINE"}]}])
        with self.assertRaises(ValueError):
            propagator.add_contingencies({"name": "no contingencies in there"})
        self.assertEqual(propagator.contingencies, [])
        self.assertEqual(propagator.contingency_ids, [])

    def test_plain_lists_have_no_id(self):
        propagator = ContingencyPropagator(pn.create_four_substations_node_breaker_network())
        propagator.add_contingencies([["LINE_S2S3"]])
        self.assertEqual(propagator.contingency_ids, [None])
        propagator.clear()
        self.assertEqual(propagator.contingency_ids, [])

    def test_a_busbar_section_does_not_tell_two_contingencies_apart(self):
        # two sections going down with the same equipment end in the same grid; the one at the
        # end of the file is represented by the first
        self.assertEqual(group_equivalent_contingencies([["BBS1", "L1", "L2"], ["BBS2", "L2", "L1"], ["BBS2", "L3"]],
                                                        ignored={"BBS1", "BBS2"}),
                         ([["BBS1", "L1", "L2"], ["BBS2", "L3"]], [0, 0, 1]))
        # without saying so, the names count
        self.assertEqual(group_equivalent_contingencies([["BBS1", "L1"], ["BBS2", "L1"]])[1], [0, 1])
        net = _net_with_a_transformer_bay(True)
        propagator = ContingencyPropagator(net)
        propagator.add_contingencies([["S5VL1_BBS"], ["L5", "T5"]])
        # the same two branches, but the section leaves each opened at that end only
        self.assertEqual(propagator.group_contingencies()[1], [0, 1])


if __name__ == "__main__":
    unittest.main()
