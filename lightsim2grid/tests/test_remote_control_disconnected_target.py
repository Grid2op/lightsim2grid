# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""A *connected* generator or SVC can regulate the voltage of an element that is itself
disconnected (found on a real grid snapshot: busbar sections in a de-energized voltage level).

OpenLoadFlow discards such a voltage control: the unit is PQ, at its reactive set-point. So does
lightsim2grid, which suspends it (``VoltageRegulatorState.SUSPENDED``): it regulates again by itself
once the element is back. The loader used to fall back to local regulation instead, on the wrong
belief that OpenLoadFlow does."""

import unittest
import warnings

import numpy as np

try:
    import pypowsybl.loadflow as lf
    import pypowsybl.network as pn
    from lightsim2grid.network import init_from_pypowsybl
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False
from lightsim2grid.elements import TerminalKind, VoltageRegulatorState


def _net(load_connected, reference=True):
    """G0 (or the SVC) at one end of a line regulates LD_TARGET at the other end, and with
    `reference` G1 holds the voltage of a third bus: it is the slack."""
    net = pn.create_empty()
    net.create_substations(id=["S1", "S2", "S3"])
    net.create_voltage_levels(substation_id=["S1", "S2", "S3"], id=["VL1", "VL2", "VL3"],
                              nominal_v=[225.] * 3, topology_kind=["BUS_BREAKER"] * 3)
    net.create_buses(voltage_level_id=["VL1", "VL2", "VL3"], id=["B1", "B2", "B3"])
    net.create_lines(id=["L12", "L23"], voltage_level1_id=["VL1", "VL2"], bus1_id=["B1", "B2"],
                     voltage_level2_id=["VL2", "VL3"], bus2_id=["B2", "B3"],
                     r=[0.1] * 2, x=[5.] * 2, g1=[0.] * 2, b1=[0.] * 2, g2=[0.] * 2, b2=[0.] * 2)
    net.create_loads(id=["LD1", "LD_TARGET"], voltage_level_id=["VL2"] * 2, bus_id=["B2"] * 2,
                     p0=[50., 0.], q0=[10., 0.])
    if reference:
        net.create_generators(id="G1", voltage_level_id="VL3", bus_id="B3", target_p=40., target_v=226.,
                              min_p=0., max_p=100., voltage_regulator_on=True)
    net.update_loads(id="LD_TARGET", connected=load_connected)
    return net


def _with_generator(load_connected, **kwargs):
    net = _net(load_connected, **kwargs)
    net.create_generators(id="G0", voltage_level_id="VL1", bus_id="B1", target_p=10., target_v=228., target_q=3.,
                          min_p=0., max_p=100., voltage_regulator_on=True)
    net.update_generators(id="G0", regulated_element_id="LD_TARGET")
    return net, lambda grid: next(g for g in grid.get_generators() if g.name == "G0")


def _with_svc(load_connected):
    net = _net(load_connected)
    net.create_static_var_compensators(id="SVC", voltage_level_id="VL1", bus_id="B1", regulation_mode="VOLTAGE",
                                       regulating=True, target_v=228., b_min=-1., b_max=1.)
    net.update_static_var_compensators(id="SVC", regulated_element_id="LD_TARGET")
    return net, lambda grid: grid.get_svcs()[0]


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is required")
class TestRegulatedElementOutOfService(unittest.TestCase):
    PARAMS = dict(distributed_slack=False, use_reactive_limits=False)

    def _load(self, net):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            return init_from_pypowsybl(net, sort_index=False, gen_slack_id="G1")

    def _solve(self, grid):
        V = grid.ac_pf(np.ones(grid.total_bus(), dtype=complex), 30, 1e-10)
        self.assertGreater(len(V), 0)
        return np.abs(V) * 225.

    def _olf(self, net):
        params = lf.Parameters(provider_parameters={"slackBusSelectionMode": "NAME", "slackBusesIds": "VL3_0"},
                               **self.PARAMS)
        self.assertEqual(lf.run_ac(net, params)[0].status, lf.ComponentStatus.CONVERGED)
        return net.get_buses()["v_mag"].loc[["VL1_0", "VL2_0", "VL3_0"]].to_numpy()

    def test_like_openloadflow(self):
        for build in (_with_generator, _with_svc):
            with self.subTest(unit=build.__name__):
                net, unit = build(False)
                grid = self._load(net)
                el = unit(grid)
                self.assertTrue(el.connected and el.voltage_regulator_on)
                self.assertEqual(el.voltage_regulator_state, VoltageRegulatorState.SUSPENDED)
                self.assertEqual((el.regulated_type, el.regulated_bus_id), (TerminalKind.LOAD, -1))
                np.testing.assert_allclose(self._solve(grid), self._olf(net), atol=1e-4)

    def test_regulates_again_once_it_is_back(self):
        for build in (_with_generator, _with_svc):
            with self.subTest(unit=build.__name__):
                net, unit = build(False)
                grid = self._load(net)
                target = next(ld.id for ld in grid.get_loads() if ld.name == "LD_TARGET")
                own_bus, other_bus = unit(grid).bus_id, 1
                self._solve(grid)
                grid.change_bus_load(target, other_bus)
                grid.reactivate_load(target)
                self.assertNotEqual(unit(grid).regulated_bus_id, own_bus)
                self.assertEqual(unit(grid).voltage_regulator_state, VoltageRegulatorState.ON)
                V = self._solve(grid)
                np.testing.assert_allclose(V, self._olf(build(True)[0]), atol=1e-4)
                self.assertAlmostEqual(V[other_bus], 228., places=6)

    def test_nothing_else_regulates(self):
        """no voltage reference is left: neither computes anything"""
        net, _ = _with_generator(False, reference=False)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net, sort_index=False)
        self.assertEqual(len(grid.ac_pf(np.ones(grid.total_bus(), dtype=complex), 30, 1e-8)), 0)
        self.assertEqual(lf.run_ac(net, lf.Parameters(**self.PARAMS))[0].status, lf.ComponentStatus.NO_CALCULATION)


if __name__ == "__main__":
    unittest.main()
