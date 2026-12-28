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
from _regulated_element import init_svcs_regulating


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
        # ... nor an SVC: one in voltage mode, regulating its own bus
        svc_bus = np.array([5], dtype=np.int32)
        init_svcs_regulating(self.grid1, [1], np.array([1.0]), np.array([0.]), np.array([0.]),
                             np.array([-1.]), np.array([1.]), svc_bus, svc_bus)
        self.grid2 = self.grid1.copy()
        self.nb_bus = len(net.bus)

    def _other_bus(self, bus_id):
        return (bus_id + 1) % self.nb_bus

    def test_same_grid(self):
        assert compare_network_input(self.grid1, self.grid2) == {}

    def test_one_side_bus_compared(self):
        """A load, a generator, a static generator, a storage unit or a shunt moved to
        another bus was reported as no difference: their bus, status and substation were
        never compared (only their setpoints were)."""
        for key, getter, mover in [
            ("loads", "get_loads", "change_bus_load"),
            ("generators", "get_generators", "change_bus_gen"),
            ("static_generators", "get_static_generators", "change_bus_sgen"),
            ("storages", "get_storages", "change_bus_storage"),
            ("shunts", "get_shunts", "change_bus_shunt"),
        ]:
            with self.subTest(key=key):
                grid2 = self.grid1.copy()
                bus1 = getattr(self.grid1, getter)()[0].bus_id
                bus2 = self._other_bus(bus1)
                getattr(grid2, mover)(0, bus2)
                res = compare_network_input(self.grid1, grid2)
                assert key in res, f"{key}: a bus change is not reported"
                assert res[key]["0"]["bus_id"] == (bus1, bus2)

    def test_one_side_status_compared(self):
        """A load disconnected in one grid only was reported as no difference."""
        self.grid2.deactivate_load(0)
        res = compare_network_input(self.grid1, self.grid2)
        assert "loads" in res
        assert res["loads"]["0"]["connected"] == (True, False)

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

    def test_nan_against_number(self):
        """A value left unset (NaN) in one grid and set in the other was reported as no
        difference: `abs(nan - x) > tol` is False. Two NaN must still compare equal."""
        # storage p limits are NaN unless set
        assert np.isnan(self.grid1.get_storages()[0].min_p_mw)
        assert compare_network_input(self.grid1, self.grid1.copy()) == {}  # NaN == NaN
        self.grid2.set_storage_p_limits(np.array([-2.]), np.array([2.]))
        res = compare_network_input(self.grid1, self.grid2)
        assert "storages" in res
        assert "min_p_mw" in res["storages"]["0"]
        assert "max_p_mw" in res["storages"]["0"]

    def test_tol_zero(self):
        """A difference below `tol` is not reported, and `tol=0.` reports any difference."""
        # (above the setters' own threshold, below which they keep the old value)
        self.grid2.change_p_sgen(0, 1. + 1e-6)
        assert compare_network_input(self.grid1, self.grid2, tol=1e-5) == {}
        res = compare_network_input(self.grid1, self.grid2, tol=0.)
        assert "static_generators" in res

    def test_stored_bus_of_disconnected_load(self):
        """A disconnected element keeps the bus it is reconnected on, but the element
        info reports `bus_id` only while connected: two grids whose disconnected load
        would be reconnected on different buses were reported as identical."""
        self.grid1.deactivate_load(0)
        self.grid2.deactivate_load(0)
        assert compare_network_input(self.grid1, self.grid2) == {}
        bus1 = int(self.grid1.get_loads().get_bus_id()[0])
        bus2 = self._other_bus(bus1)
        self.grid2.change_bus_load(0, bus2)
        res = compare_network_input(self.grid1, self.grid2)
        assert "loads" in res
        assert res["loads"]["0"]["stored_bus_id"] == (bus1, bus2)
        # and once reconnected, it is on that bus
        self.grid2.reactivate_load(0)
        assert self.grid2.get_loads()[0].bus_id == bus2

    def test_stored_bus_of_disconnected_line(self):
        """Same for the end of a disconnected powerline."""
        self.grid1.deactivate_powerline(0)
        self.grid2.deactivate_powerline(0)
        assert compare_network_input(self.grid1, self.grid2) == {}
        bus1 = int(self.grid1.get_lines().get_bus_id_side_1()[0])
        bus2 = self._other_bus(bus1)
        self.grid2.change_bus1_powerline(0, bus2)
        self.assertFalse(self.grid2.get_lines()[0].connected_global)
        res = compare_network_input(self.grid1, self.grid2)
        assert "lines" in res
        assert res["lines"]["0"]["stored_bus1_id"] == (bus1, bus2)
        assert "stored_bus2_id" not in res["lines"]["0"]

    def test_stored_bus_of_disconnected_svc(self):
        """Same for an SVC, whose container did not expose its buses (`get_bus_id`)."""
        bus_id = self.grid1.get_svcs().get_bus_id()
        assert bus_id.shape == (1,)
        assert bus_id[0] == self.grid1.get_svcs()[0].bus_id
        self.grid1.deactivate_svc(0)
        self.grid2.deactivate_svc(0)
        assert compare_network_input(self.grid1, self.grid2) == {}
        bus1 = int(self.grid1.get_svcs().get_bus_id()[0])
        bus2 = self._other_bus(bus1)
        self.grid2.change_bus_svc(0, bus2)
        res = compare_network_input(self.grid1, self.grid2)
        assert "svcs" in res
        assert res["svcs"]["0"]["stored_bus_id"] == (bus1, bus2)

    def test_line_status_flags(self):
        """The two grid-level flags deciding how a branch end's status is handled
        (`ignore_status_global`, `synch_status_both_side`) were not compared."""
        self.grid2.set_ignore_status_global(not self.grid1.get_ignore_status_global())
        self.grid2.set_synch_status_both_side(not self.grid1.get_synch_status_both_side())
        res = compare_network_input(self.grid1, self.grid2)
        assert "grid_settings" in res
        assert res["grid_settings"]["ignore_status_global"] == (self.grid1.get_ignore_status_global(),
                                                                self.grid2.get_ignore_status_global())
        assert res["grid_settings"]["synch_status_both_side"] == (self.grid1.get_synch_status_both_side(),
                                                                  self.grid2.get_synch_status_both_side())


if __name__ == "__main__":
    unittest.main()
