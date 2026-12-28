# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""compare_network_input(..., what=...): every set-point field is reported under "setpoints"
and never under "structure", every structure field the other way round."""

import unittest

import numpy as np

from lightsim2grid.network import compare_lsgrid as cmp
from lightsim2grid.network.compare_lsgrid import compare_network_input
from _grid_delta_fixture import MUTATIONS, build_case14_full, build_exotic_full, reported


# the set-point lists, by the key the result reports them under
SETPOINT_LISTS = {
    "loads": cmp.ATTR_LOADS_SETPOINTS,
    "static_generators": cmp.ATTR_SGENS_SETPOINTS,
    "generators": cmp.ATTR_GENS_SETPOINTS + [nm for _, _, nm in cmp.GRID_VECTORS_GENS],
    "storages": cmp.ATTR_STORAGES_SETPOINTS,
    "shunts": cmp.ATTR_SHUNTS_SETPOINTS,
    "svcs": cmp.ATTR_SVC_SETPOINTS,
    "lines": cmp.ATTR_LINES_SETPOINTS,
    "trafos": cmp.ATTR_TRAFOS_SETPOINTS + cmp.ATTR_TRAFOS_NEUTRAL,
    "dclines": cmp.ATTR_DCLINE_SETPOINTS,
    "stations": cmp.ATTR_STATION_SETPOINTS + ["reactive_range_max"],
    "buses": [nm for _, _, nm in cmp.GRID_VECTORS_BUSES],
    "grid_settings": cmp.ATTR_GRID_SETTINGS,
}


class TestFieldLists(unittest.TestCase):
    def test_parts_disjoint(self):
        for structure, setpoints in [(cmp.ATTR_1SIDE_STRUCTURE, cmp.ATTR_GENS_SETPOINTS),
                                     (cmp.ATTR_SHUNTS_STRUCTURE, cmp.ATTR_SHUNTS_SETPOINTS),
                                     (cmp.ATTR_LINES_STRUCTURE, cmp.ATTR_LINES_SETPOINTS),
                                     (cmp.ATTR_TRAFOS_STRUCTURE, cmp.ATTR_TRAFOS_SETPOINTS),
                                     (cmp.ATTR_DCLINE_STRUCTURE, cmp.ATTR_DCLINE_SETPOINTS),
                                     (cmp.ATTR_STATION_STRUCTURE, cmp.ATTR_STATION_SETPOINTS)]:
            self.assertEqual(set(structure) & set(setpoints), set())

    def test_every_setpoint_has_a_mutation(self):
        mutated = {(key, field) for key, field, _ in MUTATIONS}
        for key, fields in SETPOINT_LISTS.items():
            for field in fields:
                self.assertIn((key, field), mutated)

    def test_bad_what(self):
        grid = build_exotic_full()
        with self.assertRaises(ValueError):
            compare_network_input(grid, grid, what="topology")


class TestSetpointsReported(unittest.TestCase):
    """one modified grid per field: reported under "setpoints" and "all", not "structure" """

    def _check_grid(self, base):
        rng = np.random.default_rng(0)
        self.assertEqual(compare_network_input(base, base.copy(), tol=0.), {})
        nb_applied = 0
        for key, field, mutate in MUTATIONS:
            with self.subTest(key=key, field=field):
                grid = base.copy()
                if not mutate(grid, rng):
                    continue
                nb_applied += 1
                res = compare_network_input(base, grid, tol=0., what="setpoints")
                self.assertTrue(reported(res, key, field), f"{key}.{field} not reported: {res}")
                self.assertTrue(reported(compare_network_input(base, grid, tol=0.), key, field))
                self.assertEqual(compare_network_input(base, grid, tol=0., what="structure"), {})
        return nb_applied

    def test_case14(self):
        nb = self._check_grid(build_case14_full())
        # everything applies there except what needs an angle-droop line
        self.assertGreater(nb, len(MUTATIONS) - 6)

    def test_exotic(self):
        self._check_grid(build_exotic_full())


class TestBusCount(unittest.TestCase):
    def test_other_bus_count_reported_under_setpoints(self):
        """PR #327: the voltage limits of the buses cannot be compared between two grids that
        do not have the same number of buses. Under ``what="setpoints"``, which does not look
        at the structure, they were skipped and nothing said so: two such grids compared equal."""
        import warnings
        import pandapower as pp
        import pandapower.networks as pn
        from lightsim2grid.network import init_from_pandapower

        def build(n_busbar_per_sub):
            net = pn.case14()
            n_sub = len(net.bus)
            for _ in range(n_busbar_per_sub - 1):
                for bus in range(n_sub):
                    pp.create_bus(net, vn_kv=net.bus.loc[bus, "vn_kv"])
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                return init_from_pandapower(net, n_sub=n_sub, n_busbar_per_sub=n_busbar_per_sub)

        two, three = build(2), build(3)
        nb_two, nb_three = two.total_bus(), three.total_bus()
        self.assertNotEqual(nb_two, nb_three)
        self.assertEqual(compare_network_input(two, three, tol=0., what="setpoints"), {"buses": {"size": (nb_two, nb_three)}})
        self.assertEqual(compare_network_input(two, three, tol=0.)["buses"], {"size": (nb_two, nb_three)})
        # the number of buses is not a set-point: "structure" reports it its own way
        res = compare_network_input(two, three, tol=0., what="structure")
        self.assertNotIn("buses", res)
        self.assertIn("n_busbar_per_sub", res["grid_structure"])
        # same number of buses: the limits are compared, as before
        other = build(2)
        other.set_bus_voltage_limits(np.full(nb_two, 1.), np.full(nb_two, 1000.))
        self.assertIn("buses", compare_network_input(two, other, tol=0., what="setpoints"))


class TestStructureReported(unittest.TestCase):
    """the structure fields: reported under "structure" and "all", not "setpoints" """

    def _check(self, mutate, key, setpoints_follow=False):
        base = build_case14_full()
        grid = base.copy()
        mutate(grid)
        res = compare_network_input(base, grid, tol=0., what="structure")
        self.assertIn(key, res)
        self.assertIn(key, compare_network_input(base, grid, tol=0.))
        setpoints = compare_network_input(base, grid, tol=0., what="setpoints")
        if setpoints_follow:
            # a station's active target is re-derived from its line's parameters
            self.assertEqual({nm for val in setpoints.get("dclines", {}).values() for nm in val}, {"target_p_mw"})
        else:
            self.assertEqual(setpoints, {})
        return res[key]

    def test_names(self):
        def mutate(grid):
            grid.set_load_names([f"other_{i}" for i in range(len(grid.get_loads()))])
        self.assertIn("name", self._check(mutate, "loads")["0"])

    def test_sub_id(self):
        def mutate(grid):
            sub = np.array([el.sub_id for el in grid.get_static_generators()])
            sub[0] = (sub[0] + 1) % grid.get_n_sub()
            grid.set_sgen_to_subid(sub)
        self.assertIn("sub_id", self._check(mutate, "static_generators")["0"])

    def test_dcline_parameters(self):
        def mutate(grid):
            el = grid.get_dclines()[0]
            grid.set_hvdc_dc_line_parameters(0, el.r_ohm + 1., el.nominal_v_kv + 10.)
        self.assertIn("r_ohm", self._check(mutate, "dclines", setpoints_follow=True)["0"])

    def test_loss_factors(self):
        def mutate(grid):
            grid.set_hvdc_loss_factors(0, 0.01, 0.02)
        res = self._check(mutate, "dclines", setpoints_follow=True)
        self.assertTrue(any("loss_factor" in val for val in res.values()))

    def test_capability_curve(self):
        def mutate(grid):
            grid.set_gen_capability_curves(np.array([1, 1]), np.array([0., 100.]),
                                           np.array([-40., -20.]), np.array([40., 30.]))
        self.assertIn("capability_curve", self._check(mutate, "generators")["1"])

    def test_sn_mva(self):
        def mutate(grid):
            grid.set_sn_mva(2. * grid.get_sn_mva())
        self.assertIn("sn_mva", self._check(mutate, "grid_structure"))


class TestTapDependentImpedance(unittest.TestCase):
    """A transformer whose tap table scales its impedance: r_pu and x_pu follow the tap position,
    a set-point, so moving the tap is no structure change (and a GridDelta between the two grids
    exists); changing the table is one. Found on real grid snapshots, where a phase shifter's tap
    moved and compare_network_input(what="structure") reported its r and x."""

    def setUp(self):
        from _grid_delta_fixture import PHASE_TAP_TRAFO
        self.trafo = PHASE_TAP_TRAFO
        self.base = build_case14_full()
        self._table(self.base, [-5., 0., 5.])

    def _table(self, grid, pct):
        grid.set_trafo_phase_tap_changer(self.trafo, -1, 0, [1., 1., 1.], [-2., 0., 2.], pct, pct, [0.] * 3, [0.] * 3)

    def test_tap_moved(self):
        from lightsim2grid.network import GridDelta
        grid = self.base.copy()
        grid.change_trafo_phase_tap(self.trafo, 1)
        self.assertNotEqual(grid.get_trafos()[self.trafo].x_pu, self.base.get_trafos()[self.trafo].x_pu)
        self.assertEqual(compare_network_input(self.base, grid, tol=0., what="structure"), {})
        setpoints = compare_network_input(self.base, grid, tol=0., what="setpoints")["trafos"][f"{self.trafo}"]
        self.assertIn("phase_tap_position", setpoints)
        self.assertNotIn("x_pu", setpoints)
        self.assertIn("x_pu", compare_network_input(self.base, grid, tol=0.)["trafos"][f"{self.trafo}"])
        applied = GridDelta.from_grids(self.base, grid).apply(self.base, copy=True)
        self.assertEqual(compare_network_input(applied, grid, tol=0.), {})

    def test_table_changed(self):
        grid = self.base.copy()
        self._table(grid, [-4., 0., 4.])
        res = compare_network_input(self.base, grid, tol=0., what="structure")
        self.assertIn("phase_tap_table", res["trafos"][f"{self.trafo}"])


class TestBranchParameters(unittest.TestCase):
    """A branch's impedance and shunt admittances (a transformer's neutral ones, which its taps
    apply to) are set-points, which a GridDelta changes; its admittances follow them (derived)"""

    def _check(self, mutate, key, num, field, derived):
        base = build_case14_full()
        grid = base.copy()
        mutate(grid)
        self.assertEqual(compare_network_input(base, grid, tol=0., what="structure"), {})
        setpoints = compare_network_input(base, grid, tol=0., what="setpoints")[key][num]
        self.assertIn(field, setpoints)
        self.assertNotIn(derived, setpoints)
        self.assertIn(derived, compare_network_input(base, grid, tol=0.)[key][num])

    def test_line(self):
        def mutate(grid):
            el = grid.get_lines()[0]
            grid.update_one_powerline_parameters(0, el.r_pu * 1.1, el.x_pu, el.h1_pu, el.h2_pu)
        self._check(mutate, "lines", "0", "r_pu", "yac_11")

    def test_trafo(self):
        def mutate(grid):
            el = grid.get_trafos()[2]
            grid.update_one_trafo_parameters_full(2, el.r_pu, el.x_pu * 1.1, el.h1_pu, el.h2_pu)
        # compared on its neutral value: x_pu, at the taps, is derived
        self._check(mutate, "trafos", "2", "neutral_x_pu", "x_pu")

    def test_trafo_neutral_ratio(self):
        def mutate(grid):
            grid.change_trafo_neutral_ratio(2, grid.get_trafos().get_neutral_ratio()[2] * 1.01)
        self._check(mutate, "trafos", "2", "neutral_ratio", "yac_11")


class TestDerived(unittest.TestCase):
    def test_trafo_admittance_follows_ratio(self):
        base = build_case14_full()
        grid = base.copy()
        grid.change_ratio_trafo(2, grid.get_trafos()[2].ratio + 0.01)
        res = compare_network_input(base, grid, tol=0.)
        self.assertIn("yac_11", res["trafos"]["2"])
        self.assertNotIn("yac_11", compare_network_input(base, grid, tol=0., what="setpoints")["trafos"]["2"])

    def test_solver_settings_under_all_only(self):
        base = build_case14_full()
        grid = base.copy()
        grid.set_setpoint_change_tol(0.)
        self.assertIn("setpoint_change_tol", compare_network_input(base, grid)["grid_settings"])
        self.assertEqual(compare_network_input(base, grid, what="setpoints"), {})
        self.assertEqual(compare_network_input(base, grid, what="structure"), {})


if __name__ == "__main__":
    unittest.main()
