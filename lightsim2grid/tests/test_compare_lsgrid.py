# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

import unittest
import warnings

import numpy as np
import pandapower as pp
import pandapower.networks as pn

from lightsim2grid.network import init_from_pandapower
from lightsim2grid.network.compare_lsgrid import compare_network_input


class TestCompareNetworkInput(unittest.TestCase):
    """`compare_network_input` must report every difference of structure or setpoint
    between two grids: it is the oracle used to check that two grids are the same
    (binary / pickle / deepcopy round trips, and later a grid rebuilt from another one)."""

    def setUp(self):
        net = pn.case14()
        # case14 has neither a static generator nor a storage unit
        pp.create_sgen(net, 3, p_mw=1.)
        pp.create_storage(net, 4, p_mw=1., max_e_mwh=10.)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid1 = init_from_pandapower(net)
        self.grid2 = self.grid1.copy()
        self.nb_bus = len(net.bus)

    def _other_bus(self, bus_id):
        return (bus_id + 1) % self.nb_bus

    def test_same_grid(self):
        assert compare_network_input(self.grid1, self.grid2) == {}

    def test_sgen_reported_when_gens_equal(self):
        """The static generators' differences were kept only when the generators had some
        too (the result tested the generators' dict instead of the static generators')."""
        self.grid2.change_p_sgen(0, 5.)
        res = compare_network_input(self.grid1, self.grid2)
        assert "static_generators" in res
        assert res["static_generators"]["0"]["target_p_mw"] == (1., 5.)

    def test_sgen_not_reported_when_equal(self):
        """... and an empty entry for the static generators was added whenever the
        generators differed."""
        self.grid2.change_p_gen(0, 10.)
        res = compare_network_input(self.grid1, self.grid2)
        assert "generators" in res
        assert "static_generators" not in res


if __name__ == "__main__":
    unittest.main()
