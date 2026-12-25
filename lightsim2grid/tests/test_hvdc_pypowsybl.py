# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""HVDC parity against PowSyBl OpenLoadFlow through the pypowsybl converter.

Covers the four regimes: angle-droop linear, fixed setpoint (VSC), fixed setpoint
(LCC inverter side) and forced saturation. Skipped when pypowsybl is unavailable.
"""

import contextlib
import unittest
import warnings
import numpy as np

from lightsim2grid.lightsim2grid_cpp import LimitViolationType, ViolationElementType

try:
    import pypowsybl as pp
    from lightsim2grid.network import init_from_pypowsybl
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False


def _build_net(max_p=300.0, droop_enabled=True, lcc=False, target_p=50.0):
    n = pp.network.create_empty()
    n.create_substations(id=["S1", "S2"])
    n.create_voltage_levels(id=["VL1", "VL2"], substation_id=["S1", "S2"],
                            topology_kind=["BUS_BREAKER"] * 2, nominal_v=[400.0, 400.0])
    n.create_buses(id=["B1", "B2"], voltage_level_id=["VL1", "VL2"])
    n.create_lines(id="L", voltage_level1_id="VL1", voltage_level2_id="VL2",
                   bus1_id="B1", bus2_id="B2", r=1.0, x=20.0, g1=0.0, b1=0.0, g2=0.0, b2=0.0)
    n.create_vsc_converter_stations(id="VSC1", voltage_level_id="VL1", bus_id="B1", loss_factor=1.1,
                                    voltage_regulator_on=True, target_v=400.0, target_q=0.0)
    if lcc:
        n.create_lcc_converter_stations(id="LCC2", voltage_level_id="VL2", bus_id="B2",
                                        loss_factor=1.1, power_factor=0.9)
        cs2 = "LCC2"
    else:
        n.create_vsc_converter_stations(id="VSC2", voltage_level_id="VL2", bus_id="B2", loss_factor=1.1,
                                        voltage_regulator_on=True, target_v=400.0, target_q=0.0)
        cs2 = "VSC2"
    n.create_hvdc_lines(id="HVDC", converter_station1_id="VSC1", converter_station2_id=cs2,
                        r=1.0, nominal_v=400.0, converters_mode="SIDE_1_RECTIFIER_SIDE_2_INVERTER",
                        target_p=target_p, max_p=max_p)
    n.create_generators(id="G", voltage_level_id="VL1", bus_id="B1",
                        target_p=100.0, target_q=0.0, target_v=400.0,
                        voltage_regulator_on=True, max_p=1000.0, min_p=0.0)
    n.create_loads(id="LD", voltage_level_id="VL2", bus_id="B2", p0=100.0, q0=0.0)
    if droop_enabled:
        n.create_extensions("hvdcAngleDroopActivePowerControl", id="HVDC",
                            p0=20.0, droop=180.0, enabled=True)
    return n


def add_operator_range(n, opr_from_cs1_to_cs2, opr_from_cs2_to_cs1):
    n.create_extensions("hvdcOperatorActivePowerRange", id="HVDC",
                        opr_from_cs1_to_cs2=opr_from_cs1_to_cs2, opr_from_cs2_to_cs1=opr_from_cs2_to_cs1)
    return n


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestHvdcPypowsybl(unittest.TestCase):
    def setUp(self):
        self.params = pp.loadflow.Parameters(distributed_slack=False, use_reactive_limits=False)
        # OLF carries its own floating-point noise in the loss formulas: ~1e-6 is the
        # achievable parity, not 1e-8.
        self.tol_v = 5e-6
        self.tol_a = 5e-6

    def _run_ls(self, n):
        n.per_unit = False
        model = init_from_pypowsybl(n, gen_slack_id="G", sort_index=True)
        nb_bus = len(model.get_bus_status())
        V = model.ac_pf(np.ones(nb_bus, dtype=np.complex128), 30, 1e-10)
        self.assertGreater(V.shape[0], 0, "lightsim2grid diverged")
        return model, V

    def _compare(self, n, name):
        ref = pp.loadflow.run_ac(n, parameters=self.params)
        self.assertEqual(ref[0].status, pp.loadflow.ComponentStatus.CONVERGED)
        n.per_unit = False
        buses_si = n.get_buses()
        vlevels = n.get_voltage_levels()
        model, V = self._run_ls(n)
        for i, (bus_id, row) in enumerate(buses_si.iterrows()):
            nominal_v = vlevels.loc[row["voltage_level_id"], "nominal_v"]
            v_olf = row["v_mag"] / nominal_v
            a_olf = np.deg2rad(row["v_angle"])
            self.assertLess(abs(abs(V[i]) - v_olf), self.tol_v, f"{name}: V at {bus_id}")
            self.assertLess(abs(np.angle(V[i]) - a_olf), self.tol_a, f"{name}: angle at {bus_id}")
        return model

    def test_droop_linear(self):
        model = self._compare(_build_net(max_p=300.0), "droop-linear")
        h = model.get_dclines()[0]
        self.assertTrue(h.droop_enabled)
        self.assertEqual(model.get_status_droop_hvdc(0), 0)

    def test_fixed_vsc(self):
        model = self._compare(_build_net(droop_enabled=False), "fixed-vsc")
        self.assertFalse(model.get_dclines()[0].droop_enabled)

    def test_fixed_lcc(self):
        model = self._compare(_build_net(droop_enabled=False, lcc=True), "fixed-lcc")
        self.assertEqual(model.get_dclines()[0].station2.converter_type, 1)

    def test_saturated_droop(self):
        # OLF saturates the droop at max_p; we reproduce the single saturation switch the
        # python outer loop would perform and re-check parity.
        n = _build_net(max_p=10.0)
        ref = pp.loadflow.run_ac(n, parameters=self.params)
        self.assertEqual(ref[0].status, pp.loadflow.ComponentStatus.CONVERGED)
        n.per_unit = False
        buses_si = n.get_buses()
        vlevels = n.get_voltage_levels()
        model, _ = self._run_ls(n)
        h = model.get_dclines()[0]
        raw = h.droop_p0_mw + h.droop_k_mw_per_rad * np.deg2rad(h.res_theta1_deg - h.res_theta2_deg)
        self.assertGreater(raw, h.pmax_1to2_mw)  # the linear solve overshoots the cap
        model.set_status_droop_hvdc(0, 1)
        nb_bus = len(model.get_bus_status())
        V = model.ac_pf(np.ones(nb_bus, dtype=np.complex128), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        for i, (bus_id, row) in enumerate(buses_si.iterrows()):
            nominal_v = vlevels.loc[row["voltage_level_id"], "nominal_v"]
            self.assertLess(abs(abs(V[i]) - row["v_mag"] / nominal_v), 1e-6, f"saturated V {bus_id}")
            # In the saturated regime the reference angle comes from OLF's droop-saturation +
            # loss formulas, whose last digits depend on the pypowsybl/OLF build: locally the
            # agreement is ~1e-13, but other environments (CI) drift to ~1e-6. Allow that band
            # for the angle so the test tracks parity rather than a single build's rounding.
            self.assertLess(abs(np.angle(V[i]) - np.deg2rad(row["v_angle"])), 5e-6, f"saturated ang {bus_id}")

    def test_operator_range_is_the_limit(self):
        # OLF saturates an angle-droop line at its hvdcOperatorActivePowerRange, one value
        # per direction, and only falls back on max_p without the extension
        model, _ = self._run_ls(_build_net(max_p=300.0))
        h = model.get_dclines()[0]
        self.assertEqual(h.pmax_1to2_mw, 300.0)
        self.assertEqual(h.pmax_2to1_mw, 300.0)
        model, _ = self._run_ls(add_operator_range(_build_net(max_p=300.0), 12.0, 8.0))
        h = model.get_dclines()[0]
        self.assertEqual(h.pmax_1to2_mw, 12.0)
        self.assertEqual(h.pmax_2to1_mw, 8.0)

    def test_vsc_curve_reactive_limits(self):
        # a station whose reactive limits are a capability curve has NaN min_q / max_q:
        # its limits are the curve at its target P (as for a generator), not "unlimited"
        n = _build_net(droop_enabled=False)
        n.create_curve_reactive_limits(id=["VSC2", "VSC2"], p=[0.0, 200.0],
                                       min_q=[-40.0, -40.0], max_q=[30.0, 30.0])
        self.assertEqual(n.get_vsc_converter_stations().loc["VSC2", "reactive_limits_kind"], "CURVE")
        model, _ = self._run_ls(n)
        st = model.get_dclines()[0].station2
        self.assertEqual(st.min_q_mvar, -40.0)
        self.assertEqual(st.max_q_mvar, 30.0)

    def test_vsc_reactive_limits_under_copy_on_write(self):
        # pandas copy-on-write (the default from pandas 3) hands out read-only arrays: the
        # station limits must be read into arrays the converter may write to
        import pandas as pd
        n = _build_net(droop_enabled=False)
        n.create_curve_reactive_limits(id=["VSC2", "VSC2"], p=[0.0, 200.0],
                                       min_q=[-40.0, -40.0], max_q=[30.0, 30.0])
        try:
            ctx = pd.option_context("mode.copy_on_write", True)
        except (KeyError, ValueError, pd.errors.OptionError):
            ctx = contextlib.nullcontext()  # no such option: copy-on-write is always on
        with ctx:
            model, _ = self._run_ls(n)
        st = model.get_dclines()[0].station2
        self.assertEqual(st.min_q_mvar, -40.0)
        self.assertEqual(st.max_q_mvar, 30.0)

    def test_compare_sees_the_frozen_flag(self):
        # two grids that differ only by the hvdc lines flagged frozen are not the same input
        from lightsim2grid.network.compare_lsgrid import compare_network_input
        model, _ = self._run_ls(_build_net(max_p=300.0))
        other = model.copy()
        self.assertEqual(len(compare_network_input(model, other)), 0)
        other.set_hvdc_ac_emulation_frozen([True])
        self.assertGreater(len(compare_network_input(model, other)), 0)

    def test_frozen_line_release_is_reported(self):
        # baked at a 100 MW load, OLF saturated the line at its 12 MW operator range: the bake
        # froze it there. Lightening the load at its receiving end brings the flow its droop
        # asks for below 12 MW, which OLF leaves in AC emulation -- reported exactly then.
        from lightsim2grid.network import bake_outer_loops
        def make(load_mw):
            n = add_operator_range(_build_net(max_p=300.0), 12.0, 8.0)
            n.update_loads(id="LD", p0=load_mw)
            return n
        n = make(100.)
        pp.loadflow.run_ac(n)
        res = bake_outer_loops(n, return_details=True)
        self.assertEqual(list(res.hvdc_ac_emulation_frozen), ["HVDC"])
        n.per_unit = False
        for load_mw in (100., 10., 5.):
            ref = make(load_mw)
            pp.loadflow.run_ac(ref)
            olf_saturated = abs(ref.get_vsc_converter_stations().loc["VSC1", "p"] - 12.) < 1e-6
            model = init_from_pypowsybl(n, gen_slack_id="G", sort_index=True,
                                        hvdc_ac_emulation_frozen=res.hvdc_ac_emulation_frozen)
            h = model.get_dclines()[0]
            self.assertTrue(h.ac_emulation_frozen)
            self.assertFalse(h.droop_enabled)
            self.assertEqual(h.droop_p0_mw, 20.0)
            model.change_p_load(0, load_mw)
            V = model.ac_pf(np.ones(len(model.get_bus_status()), dtype=np.complex128), 30, 1e-10)
            self.assertGreater(V.shape[0], 0)
            viols = [el for el in model.get_physical_violations(True, 0., 0.)
                     if el.violation_type == LimitViolationType.HVDC_AC_EMULATION_RELEASE]
            self.assertEqual(len(viols) == 1, not olf_saturated, f"load {load_mw} MW")
            for el in viols:
                self.assertEqual(el.side, 1)
                self.assertEqual(el.limit, 12.0)
                self.assertLess(el.value, 12.0)

    def test_frozen_flag_follows_the_setpoint(self):
        # the flag says "frozen at its limit by an outer loop": once the caller moves the line's
        # set-point away from that limit it no longer holds, and its release is not checked
        # (against the limit of whatever direction the new set-point points to)
        from lightsim2grid.network import bake_outer_loops
        n = add_operator_range(_build_net(max_p=300.0), 12.0, 8.0)
        n.update_loads(id="LD", p0=100.)
        pp.loadflow.run_ac(n)
        res = bake_outer_loops(n, return_details=True)
        n.per_unit = False

        def release(model):
            V = model.ac_pf(np.ones(len(model.get_bus_status()), dtype=np.complex128), 30, 1e-10)
            self.assertGreater(V.shape[0], 0)
            return [el for el in model.get_physical_violations(True, 0., 0.)
                    if el.violation_type == LimitViolationType.HVDC_AC_EMULATION_RELEASE]

        model = init_from_pypowsybl(n, gen_slack_id="G", sort_index=True,
                                    hvdc_ac_emulation_frozen=res.hvdc_ac_emulation_frozen)
        model.change_p_load(0, 5.)
        self.assertEqual(len(release(model)), 1)
        # the same set-point again (as a caller re-applying its targets does): still frozen
        model.change_p_dcline(0, model.get_dclines()[0].target_p1_mw)
        self.assertTrue(model.get_dclines()[0].ac_emulation_frozen)
        self.assertEqual(len(release(model)), 1)
        for new_p1 in (-6., 5.):  # off its limit, then reversed
            other = model.copy()
            other.change_p_dcline(0, new_p1)
            self.assertFalse(other.get_dclines()[0].ac_emulation_frozen, f"p1 {new_p1}")
            self.assertEqual(len(release(other)), 0, f"p1 {new_p1}")

    def test_beyond_operator_range_is_reported(self):
        # in its linear regime the line transmits more than its operator range (but less
        # than max_p): a physical violation against the operator range
        model, _ = self._run_ls(add_operator_range(_build_net(max_p=300.0), 12.0, 8.0))
        h = model.get_dclines()[0]
        self.assertGreater(-h.res_p1_mw, 12.0)
        self.assertLess(-h.res_p1_mw, 300.0)
        viols = [el for el in model.get_physical_violations(True, 0., 0.)
                 if el.element_type == ViolationElementType.HVDC]
        self.assertEqual(len(viols), 1)
        self.assertEqual(viols[0].violation_type, LimitViolationType.HIGH_P)
        self.assertEqual(viols[0].side, 1)
        self.assertAlmostEqual(viols[0].limit, 12.0, places=9)


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class TestVscRemoteRegulation(unittest.TestCase):
    """Remote regulation by a station is not modelled: it must not be loaded as local."""
    def _net(self, regulated_element_id, **kwargs):
        n = pp.network.create_four_substations_node_breaker_network()
        n.update_static_var_compensators(id="SVC", regulating=False)
        n.update_vsc_converter_stations(id="VSC2", target_v=402., target_q=50., voltage_regulator_on=True,
                                        regulated_element_id=regulated_element_id, **kwargs)
        return n

    def _solve(self, n):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            grid = init_from_pypowsybl(n, gen_slack_id="GTH2", sort_index=False)
        messages = [str(w.message) for w in caught if "VSC converter stations" in str(w.message)]
        V = grid.ac_pf(np.ones(grid.total_bus(), dtype=complex), 30, 1e-8)
        self.assertGreater(V.shape[0], 0)
        return V, messages

    def test_remote_station_is_pq(self):
        V, messages = self._solve(self._net("LD5"))
        self.assertEqual(len(messages), 1)
        self.assertIn("VSC2", messages[0])
        # same grid as with the station's regulation off, which OpenLoadFlow agrees with
        n = self._net("LD5")
        n.update_vsc_converter_stations(id="VSC2", voltage_regulator_on=False)
        V_pq, messages = self._solve(n)
        self.assertEqual(messages, [])
        np.testing.assert_allclose(V, V_pq)
        pp.loadflow.run_ac(n, pp.loadflow.Parameters(
            distributed_slack=False, use_reactive_limits=False,
            provider_parameters={"slackBusSelectionMode": "NAME", "slackBusesIds": "S3VL1_0"}))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            grid = init_from_pypowsybl(n, gen_slack_id="GTH2", sort_index=False)
        station_bus = next(el for el in grid.get_dclines() if el.name == "HVDC1").bus2_id
        olf_kv = n.get_buses().loc[n.get_vsc_converter_stations().loc["VSC2", "bus_id"], "v_mag"]
        self.assertAlmostEqual(abs(V[station_bus]) * grid.get_bus_vn_kv()[station_bus], olf_kv, delta=1e-3)

    def test_local_station_unchanged(self):
        V, messages = self._solve(self._net("VSC2"))
        self.assertEqual(messages, [])
        n = pp.network.create_four_substations_node_breaker_network()
        n.update_static_var_compensators(id="SVC", regulating=False)
        n.update_vsc_converter_stations(id="VSC2", target_v=402., target_q=50., voltage_regulator_on=True)
        V_default, _ = self._solve(n)
        np.testing.assert_array_equal(V, V_default)


if __name__ == "__main__":
    unittest.main()
