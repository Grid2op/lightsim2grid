# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""What each loader writes of the slack model (``docs/dev_notes/slack_handling_refactor.md``,
"Loaders"): which units can join the active power balancing, with one ``slack_weight`` each, on
one scale, and which bus is the angle reference -- the file's choice, held as the rule's
(``LSGrid.adopt_angle_ref_bus``), so that it is re-chosen when its bus leaves the grid.

A loader writes ``can_join_slack`` / ``slack_weight`` directly: no unit carries the old API's
mark (removed with that API), so a caller saying which units can join is obeyed for the slack
unit too (cause 9 of the note), and no second pass writes a weight on another scale over the
first (transient bug 2)."""

import unittest
import warnings

import numpy as np
import pandapower.networks as pn

from lightsim2grid.network import init_from_pandapower, init_from_matpower

try:
    import pypowsybl as pypo
    from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
    from lightsim2grid.network.from_pypowsybl import _olf_rules
    PYPO_AVAILABLE = True
except ImportError:
    PYPO_AVAILABLE = False

from test_init_from_matpower import _toy_mpc
from lightsim2grid.tests._slack_helpers import set_gens_can_join


def _ac(grid):
    V = grid.ac_pf(np.full(grid.total_bus(), 1.0, dtype=complex), 30, 1e-8)
    assert V.shape[0] > 0, "the AC powerflow did not converge"
    return V


def _slack(grid, units):
    return [(el.can_join_slack, el.slack_weight) for el in units]


def _pp_grid(net, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return init_from_pandapower(net, **kwargs)


class TestPandapowerLoader(unittest.TestCase):
    def test_ext_grid_is_the_reference(self):
        # case14: no generator on the ext_grid bus, one is added for it
        grid = _pp_grid(pn.case14())
        gens = grid.get_generators()
        self.assertEqual(_slack(grid, gens), [(False, 0.)] * 4 + [(True, 1.)])
        self.assertEqual(gens[4].bus_id, 0)
        self.assertEqual(grid.get_angle_ref_bus(), 0)
        self.assertFalse(grid.get_angle_ref_bus_by_user())

    def test_slack_generator_is_the_reference(self):
        net = pn.case14()
        net.gen.loc[1, "slack"] = True
        grid = _pp_grid(net)
        # the ext_grid is not read when a generator is the slack
        self.assertEqual(len(grid.get_generators()), 4)
        self.assertEqual(_slack(grid, grid.get_generators()), [(False, 0.), (True, 1.), (False, 0.), (False, 0.)])
        self.assertEqual(grid.get_angle_ref_bus(), int(net.gen.loc[1, "bus"]))
        self.assertFalse(grid.get_angle_ref_bus_by_user())

    def test_one_weight_per_unit(self):
        """Transient bug 2: a NaN among the slack units' weights reset them all to 1, and
        slack_weight_can_participate then wrote the raw weights over some of them only. Each
        unit now has its own weight, on the raw scale: the NaN one is 0 (it can join, it takes no
        share), the others keep theirs."""
        net = pn.case14()
        net.gen.loc[0, ["slack", "slack_weight"]] = [True, 2.]
        net.gen.loc[1, ["slack", "slack_weight"]] = [True, np.nan]
        net.gen.loc[2, "slack_weight"] = 3.
        grid = _pp_grid(net, slack_weight_can_participate=True)
        self.assertEqual(_slack(grid, grid.get_generators()),
                         [(True, 2.), (True, 0.), (True, 3.), (False, 0.)])
        _ac(grid)
        gens = grid.get_generators()
        share = np.array([grid.get_gen_res()[0][i] - gens[i].target_p_mw for i in range(4)])
        self.assertGreater(abs(share[0]), 1., "the test needs a real share of the slack")
        self.assertAlmostEqual(share[0] / share[2], 2. / 3., delta=1e-8)
        self.assertAlmostEqual(share[1], 0., delta=1e-8)
        self.assertAlmostEqual(share[3], 0., delta=1e-8)

    def test_slack_unit_without_weight_beside_weighted_ones(self):
        """A slack unit with a slack_weight of 0 takes no share when another unit that can join
        has a weight (pandapower's distributed_slack=True), and the whole balancing when none
        has."""
        net = pn.case14()
        net.gen.loc[0, ["slack", "slack_weight"]] = [True, 0.]
        net.gen.loc[2, "slack_weight"] = 3.
        grid = _pp_grid(net, slack_weight_can_participate=True)
        self.assertEqual(_slack(grid, grid.get_generators()),
                         [(True, 0.), (False, 0.), (True, 3.), (False, 0.)])
        grid = _pp_grid(net)
        self.assertEqual(_slack(grid, grid.get_generators()),
                         [(True, 1.), (False, 0.), (False, 0.), (False, 0.)])

    def test_slack_unit_carries_no_old_mark(self):
        """Cause 9: the slack unit made through the old API kept joining whatever the caller
        said of who can join. Loaded, it obeys like any other unit."""
        grid = _pp_grid(pn.case14())
        n_gen = len(grid.get_generators())
        set_gens_can_join(grid, [False] * n_gen, np.ones(n_gen))
        self.assertFalse(any(gen.can_join_slack for gen in grid.get_generators()))


class TestPowerModelsLoader(unittest.TestCase):
    def test_reference_bus(self):
        grid = init_from_matpower(_toy_mpc(gen_status_row3=0))
        gens = grid.get_generators()
        # the two generators of the reference bus (10) in service, the third one is not
        self.assertEqual(_slack(grid, gens), [(True, 1.), (True, 1.), (False, 0.), (False, 0.)])
        self.assertEqual(grid.get_angle_ref_bus(), gens[0].bus_id)
        self.assertFalse(grid.get_angle_ref_bus_by_user())


class TestUpdateSlackWeights(unittest.TestCase):
    """What LightSimBackend calls every step (``dist_slack_non_renew``, ``gen_slack_id``), on
    the model of set_gen_can_join_slack: a unit it leaves out keeps its slack_weight."""

    def test_weights_and_who_joins(self):
        grid = _pp_grid(pn.case14())
        n_gen = len(grid.get_generators())
        grid.change_p_gen(1, 20.)
        mask = np.zeros(n_gen, dtype=bool)
        mask[[0, 1, 2]] = True
        grid.update_slack_weights(mask)
        # |target_p| among the candidates, the ones at 0 MW left out; the ext_grid unit leaves
        # with its weight
        self.assertEqual(_slack(grid, grid.get_generators()),
                         [(True, 40.), (True, 20.), (False, 0.), (False, 0.), (False, 1.)])
        _ac(grid)
        # the same call again changes nothing
        grid.update_slack_weights(mask)
        self.assertEqual(_slack(grid, grid.get_generators()),
                         [(True, 40.), (True, 20.), (False, 0.), (False, 0.), (False, 1.)])
        grid.update_slack_weights_by_id(np.array([4]))
        ext_grid_p = grid.get_generators()[4].target_p_mw
        self.assertGreater(ext_grid_p, 1.)
        self.assertEqual(_slack(grid, grid.get_generators()),
                         [(False, 40.), (False, 20.), (False, 0.), (False, 0.), (True, ext_grid_p)])


@unittest.skipIf(not PYPO_AVAILABLE, "pypowsybl is not installed")
class TestPypowsyblLoader(unittest.TestCase):
    @staticmethod
    def _grid(net, **kwargs):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return init_from_pypowsybl(net, sort_index=False, **kwargs)

    @staticmethod
    def _gen_bus(grid, name):
        return [gen.bus_id for gen in grid.get_generators() if gen.name == name][0]

    def test_default_is_openloadflow_distributed_slack(self):
        """OpenLoadFlow's participants with its raw key (max_p / droop, the grid normalises),
        and its slack bus: the network's slackTerminal extension (B1-G's on IEEE 14), not a
        heuristic of the loader's."""
        net = pypo.network.create_ieee14()
        grid = self._grid(net)
        key = _olf_rules.generator_participation_weight(net, net.get_generators()).to_numpy(float)
        self.assertEqual([gen.can_join_slack for gen in grid.get_generators()], list(key > 0.))
        np.testing.assert_allclose([gen.slack_weight for gen in grid.get_generators()], key, rtol=0, atol=1e-12)
        self.assertEqual(grid.get_angle_ref_bus(), self._gen_bus(grid, "B1-G"))
        self.assertFalse(grid.get_angle_ref_bus_by_user())

    def test_reference_without_slack_terminal(self):
        net = pypo.network.create_ieee14()
        net.remove_extensions("slackTerminal", ["VL1"])
        grid = self._grid(net)
        # the grid's rule (applied when the loader keeps the main component)
        self.assertEqual(grid.get_angle_ref_bus(), grid.copy().choose_angle_ref_bus())
        self.assertNotEqual(grid.get_angle_ref_bus(), self._gen_bus(grid, "B1-G"))
        self.assertFalse(grid.get_angle_ref_bus_by_user())

    def test_explicit_slack(self):
        grid = self._grid(pypo.network.create_ieee14(), gen_slack_id="B2-G")
        self.assertEqual([(gen.name, gen.slack_weight) for gen in grid.get_generators() if gen.can_join_slack],
                         [("B2-G", 1.)])
        self.assertEqual(grid.get_angle_ref_bus(), self._gen_bus(grid, "B2-G"))
        self.assertFalse(grid.get_angle_ref_bus_by_user())

    def test_olf_rules_one_scale(self):
        """Transient bug 2: with olf_rules, the units an explicit slack made join kept their
        normalised weights beside OpenLoadFlow's raw keys. OpenLoadFlow's participants alone
        can join now, with its key; the explicit slack sets the angle reference."""
        net = pypo.network.create_ieee14()
        # B3-G, at 0 MW, is no participant of OpenLoadFlow's
        grid = self._grid(net, gen_slack_id={"B3-G": 1., "B1-G": 1.}, olf_rules=True)
        key = _olf_rules.generator_participation_weight(net, net.get_generators()).to_numpy(float)
        self.assertEqual(key[list(net.get_generators().index).index("B3-G")], 0.)
        self.assertEqual([gen.can_join_slack for gen in grid.get_generators()], list(key > 0.))
        for gen, weight in zip(grid.get_generators(), key):
            if gen.can_join_slack:
                self.assertEqual(gen.slack_weight, weight)
        self.assertEqual(grid.get_angle_ref_bus(), self._gen_bus(grid, "B3-G"))


if __name__ == "__main__":
    unittest.main()
