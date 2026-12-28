# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Storage units and VSC converter stations regulating the voltage of another element (issues #282 and
#368): alone, sharing a bus with a generator, at their reactive limits, suspended, and tripped in a
batch. The reference is OpenLoadFlow, which runs the three as the same kind of generator."""

import os
import pickle
import tempfile
import unittest
import warnings

import numpy as np

from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP
from lightsim2grid.elements import TerminalKind, VoltageRegulatorState
from lightsim2grid.network import LSGrid
from lightsim2grid.scenarioSweep import ScenarioSweepCPP

try:
    import pypowsybl.loadflow as lf
    import pypowsybl.network as pn
    from lightsim2grid.network import init_from_pypowsybl
    from _pypowsybl_compat import set_battery_voltage_regulation, set_station_voltage_regulation
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False

SUSPENDED = VoltageRegulatorState.SUSPENDED
TOL_KV = 1e-3
TOL_MVAR = 1e-2


def _four_substations():
    """Issue #368: the converter station VSC2 is the only one to regulate a voltage, that of the load LD5."""
    n = pn.create_four_substations_node_breaker_network()
    n.update_static_var_compensators(id="SVC", regulating=False)
    n.update_generators(id=["GTH1", "GTH2"], voltage_regulator_on=[False, False])
    set_station_voltage_regulation(n, "VSC2", 402., "LD5")
    return n


def _meshed(group=("BAT", "VSC2"), q_max=300.):
    """The buses B1 (slack generator), B2, B3 and B4 at 400 kV, B5 at 225 kV with the load LD5. The generator
    G3, the battery BAT and the station VSC2, each on its own bus, regulate LD5 if they are in ``group``."""
    n = pn.create_empty()
    ids = range(1, 6)
    n.create_substations(id=["S1", "S2", "S3", "S4"])
    n.create_voltage_levels(id=[f"VL{i}" for i in ids], substation_id=["S1", "S2", "S3", "S4", "S4"],
                            topology_kind=["BUS_BREAKER"] * 5, nominal_v=[400., 400., 400., 400., 225.])
    n.create_buses(id=[f"B{i}" for i in ids], voltage_level_id=[f"VL{i}" for i in ids])
    ends = [(1, 2), (1, 3), (2, 3), (2, 4), (3, 4), (1, 4)]
    n.create_lines(id=[f"L{a}{b}" for a, b in ends],
                   voltage_level1_id=[f"VL{a}" for a, _ in ends], voltage_level2_id=[f"VL{b}" for _, b in ends],
                   bus1_id=[f"B{a}" for a, _ in ends], bus2_id=[f"B{b}" for _, b in ends],
                   r=[1.] * 6, x=[20.] * 6, g1=[0.] * 6, b1=[0.] * 6, g2=[0.] * 6, b2=[0.] * 6)
    n.create_2_windings_transformers(id="T45", voltage_level1_id="VL4", bus1_id="B4", voltage_level2_id="VL5",
                                     bus2_id="B5", rated_u1=400., rated_u2=225., r=0.1, x=4., g=0., b=0.)
    n.create_loads(id=["LD5", "LD4"], voltage_level_id=["VL5", "VL4"], bus_id=["B5", "B4"], p0=[250., 50.], q0=[90., 5.])
    n.create_generators(id=["G1", "G3"], voltage_level_id=["VL1", "VL3"], bus_id=["B1", "B3"], target_p=[150., 60.],
                        target_q=[0., 8.], target_v=[400., 226.], voltage_regulator_on=[True, "G3" in group],
                        min_p=[0., 0.], max_p=[1000., 200.])
    n.update_generators(id="G3", regulated_element_id="LD5")
    n.create_batteries(id="BAT", voltage_level_id="VL2", bus_id="B2", min_p=-200., max_p=200., target_p=30., target_q=7.)
    set_battery_voltage_regulation(n, "BAT", "BAT" in group, 226., "LD5")
    # (a station on a bus of its own: the own bus of a unit regulating elsewhere has to be free)
    n.create_voltage_levels(id="VL6", substation_id="S1", topology_kind="BUS_BREAKER", nominal_v=400.)
    n.create_buses(id="B6", voltage_level_id="VL6")
    n.create_lines(id="L64", voltage_level1_id="VL6", voltage_level2_id="VL4", bus1_id="B6", bus2_id="B4",
                   r=1., x=20., g1=0., b1=0., g2=0., b2=0.)
    n.create_vsc_converter_stations(id=["VSC1", "VSC2"], voltage_level_id=["VL1", "VL6"], bus_id=["B1", "B6"],
                                    loss_factor=[1., 1.], target_v=[400., 226.], target_q=[0., 6.],
                                    voltage_regulator_on=[False, "VSC2" in group])
    n.update_vsc_converter_stations(id="VSC2", regulated_element_id="LD5")
    n.create_hvdc_lines(id="HVDC", converter_station1_id="VSC1", converter_station2_id="VSC2", r=1., nominal_v=320.,
                        max_p=300., target_p=40., converters_mode="SIDE_1_RECTIFIER_SIDE_2_INVERTER")
    n.create_minmax_reactive_limits(id=["G1", "G3", "BAT", "VSC2"], min_q=[-900., -100., -200., -300.],
                                    max_q=[900., 100., 200., q_max])
    return n


@unittest.skipUnless(HAS_PYPOWSYBL, "pypowsybl is not installed")
class _Base(unittest.TestCase):
    def load(self, n, **kwargs):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(n, gen_slack_id=self.SLACK, sort_index=True, **kwargs)
        self.V0 = np.ones(grid.total_bus(), dtype=complex)
        return grid

    def solve(self, grid):
        V = grid.ac_pf(1. * self.V0, 30, 1e-10)
        self.assertGreater(len(V), 0, "diverged")
        return V

    def olf_params(self, n, **kwargs):
        slack = n.get_generators(attributes=["bus_id"]).loc[self.SLACK, "bus_id"]
        # (the main synchronous component, as lightsim2grid: pypowsybl 1.17 solves the others too by default)
        return lf.Parameters(distributed_slack=False, component_mode=lf.ComponentMode.MAIN_SYNCHRONOUS,
                             **{"use_reactive_limits": False, **kwargs},
                             provider_parameters={"slackBusSelectionMode": "NAME", "slackBusesIds": slack,
                                                  "newtonRaphsonConvEpsPerEq": "1e-9"})

    def olf(self, n, **kwargs):
        res = lf.run_ac(n, self.olf_params(n, **kwargs))
        self.assertEqual(res[0].status, lf.ComponentStatus.CONVERGED)

    def check(self, grid, n):
        """every terminal of the solved grid, as OpenLoadFlow has it"""
        kv = n.get_buses()["v_mag"]
        # (the results of a generator are in the generator convention, pypowsybl's in the load one)
        for els, table, sign in ((grid.get_loads(), n.get_loads(), 1.), (grid.get_generators(), n.get_generators(), -1.),
                                 (grid.get_storages(), n.get_batteries(), 1.)):
            for el in els:
                row = table.loc[el.name]
                if not row["connected"] or np.isnan(kv[row["bus_id"]]):
                    continue  # (out of service, or out of the main component)
                self.assertAlmostEqual(el.res_v_kv, kv[row["bus_id"]], delta=TOL_KV, msg=el.name)
                self.assertAlmostEqual(el.res_q_mvar, sign * row["q"], delta=TOL_MVAR, msg=el.name)
        stations = n.get_vsc_converter_stations()
        lines = n.get_hvdc_lines()
        for line in grid.get_dclines():
            for side, v_kv, q in ((1, line.res_v1_kv, line.res_q1_mvar), (2, line.res_v2_kv, line.res_q2_mvar)):
                name = lines.loc[line.name, f"converter_station{side}_id"]
                if name not in stations.index:
                    continue  # (an LCC one)
                row = stations.loc[name]
                if row["connected"] and not np.isnan(kv[row["bus_id"]]):
                    self.assertAlmostEqual(v_kv, kv[row["bus_id"]], delta=TOL_KV, msg=line.name)
                    self.assertAlmostEqual(q, -row["q"], delta=TOL_MVAR, msg=line.name)


class TestIssue368(_Base):
    SLACK = "GTH2"

    def test_like_openloadflow(self):
        # issue #368: the station held its own bus at the target meant for the bus of LD5
        n = _four_substations()
        grid = self.load(n)
        self.solve(grid)
        self.olf(n)
        self.check(grid, n)
        load = next(el for el in grid.get_loads() if el.name == "LD5")
        self.assertAlmostEqual(load.res_v_kv, 402., delta=1e-6)

    def test_naming_itself_is_local(self):
        n = _four_substations()
        n.update_vsc_converter_stations(id="VSC2", regulated_element_id="VSC2")
        line = next(el for el in self.load(n).get_dclines() if el.station2.voltage_regulator_on)
        self.assertEqual((line.station2.regulated_type, line.station2.regulated_id), (TerminalKind.ITSELF, -1))
        self.assertEqual(line.station2.regulated_bus_id, line.bus2_id)

    def test_suspended_while_its_element_is_out(self):
        for olf_rules in (None, True):
            with self.subTest(olf_rules=olf_rules):
                n = _four_substations()
                n.update_loads(id="LD5", connected=False)
                grid = self.load(n) if olf_rules is None else self.load(n, olf_rules=True)
                line = next(el for el in grid.get_dclines() if el.station2.regulated_type == TerminalKind.LOAD)
                self.assertEqual(line.station2.voltage_regulator_state, SUSPENDED)


class TestSharedGroup(_Base):
    SLACK = "G1"
    GROUPS = (("BAT",), ("VSC2",), ("BAT", "VSC2"), ("G3", "BAT"), ("G3", "VSC2"), ("G3", "BAT", "VSC2"))

    def test_like_openloadflow(self):
        # the target is relative to 225 kV, the nominal voltage of what they regulate, not to their own 400 kV;
        # the reactive power is shared by the ranges, whatever the kind of unit
        for group in self.GROUPS:
            with self.subTest(group=group):
                n = _meshed(group)
                grid = self.load(n)
                self.solve(grid)
                self.olf(n)
                self.check(grid, n)
                load = next(el for el in grid.get_loads() if el.name == "LD5")
                self.assertAlmostEqual(load.res_v_kv, 226., delta=1e-6)

    def test_the_rules_keep_them(self):
        # none is discarded: their regulated bus was read as their own one, and their target out of its range
        for group in self.GROUPS:
            with self.subTest(group=group):
                grid = self.load(_meshed(group), olf_rules=True)
                self.assertEqual(grid.get_generators()[1].voltage_regulator_on, "G3" in group)
                self.assertEqual(grid.get_storages()[0].voltage_regulator_on, "BAT" in group)
                self.assertEqual(grid.get_dclines()[0].station2.voltage_regulator_on, "VSC2" in group)

    def test_suspended_and_back(self):
        n = _meshed()
        grid = self.load(n)
        load = next(el for el in grid.get_loads() if el.name == "LD5")
        grid.deactivate_load(load.id)
        n.update_loads(id="LD5", connected=False)
        self.assertEqual(grid.get_storages()[0].voltage_regulator_state, SUSPENDED)
        self.assertEqual(grid.get_dclines()[0].station2.voltage_regulator_state, SUSPENDED)
        self.solve(grid)
        self.olf(n)
        self.check(grid, n)

        grid.reactivate_load(load.id)
        n.update_loads(id="LD5", connected=True)
        self.solve(grid)
        self.olf(n)
        self.check(grid, n)

    def test_pickle_copy_and_binary(self):
        grid = self.load(_meshed(("G3", "BAT", "VSC2")))
        V = self.solve(grid)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "grid.lsb")
            grid.save_binary(path)
            others = [pickle.loads(pickle.dumps(grid)), grid.copy(), LSGrid.load_binary(path)]
        for other in others:
            self.assertEqual(other.get_storages()[0].regulated_type, TerminalKind.LOAD)
            self.assertEqual(other.get_dclines()[0].station2.regulated_type, TerminalKind.LOAD)
            np.testing.assert_array_equal(self.solve(other), V)

    def test_setters(self):
        """the loaded grid, from the setters; then back to the own bus"""
        ref = self.load(_meshed(("BAT", "VSC2")))
        grid = ref.copy()
        load = next(el for el in grid.get_loads() if el.name == "LD5")
        grid.set_storage_regulated_element(0, TerminalKind.ITSELF, target_vm_pu=1.)
        grid.set_hvdc_station_regulated_element(0, 2, TerminalKind.ITSELF, target_vm_pu=1.)
        self.solve(grid)
        self.assertAlmostEqual(grid.get_storages()[0].res_v_kv, 400., delta=1e-6)
        self.assertAlmostEqual(grid.get_dclines()[0].res_v2_kv, 400., delta=1e-6)
        grid.set_storage_regulated_element(0, TerminalKind.LOAD, load.id, 226. / 225.)
        grid.set_hvdc_station_regulated_element(0, 2, TerminalKind.LOAD, load.id, 226. / 225.)
        np.testing.assert_allclose(self.solve(grid), self.solve(ref), rtol=0., atol=1e-9)

    def test_setters_refuse(self):
        grid = self.load(_meshed())
        for args in ((1, TerminalKind.LOAD, 0, 1.), (0, TerminalKind.LOAD, 7, 1.)):
            with self.assertRaises((RuntimeError, IndexError)):
                grid.set_storage_regulated_element(*args)
        for args in ((0, 3, TerminalKind.LOAD, 0, 1.), (1, 2, TerminalKind.LOAD, 0, 1.), (0, 2, TerminalKind.LOAD, 7, 1.)):
            with self.assertRaises((RuntimeError, IndexError)):
                grid.set_hvdc_station_regulated_element(*args)


class TestReactiveLimits(_Base):
    SLACK = "G1"

    def test_like_openloadflow(self):
        """the station reaches its limit, the others of its group take over"""
        for group in (("BAT", "VSC2"), ("G3", "BAT", "VSC2"), ("VSC2",)):
            with self.subTest(group=group):
                n = _meshed(group, q_max=10.)
                grid = self.load(n, olf_parameters=self.olf_params(n, use_reactive_limits=True))
                grid.change_algorithm("NROuter_SparseLU")
                self.solve(grid)
                self.olf(n, use_reactive_limits=True)
                self.assertAlmostEqual(-n.get_vsc_converter_stations().loc["VSC2", "q"], 10., delta=1e-2)
                self.check(grid, n)


class TestBatches(_Base):
    SLACK = "G1"

    def _ca(self, grid, **contingency):
        ca = ContingencyAnalysisCPP(grid)
        ca.add_contingency(**contingency)
        ca.compute(1. * self.V0, 30, 1e-10)
        return ca

    def _check_row(self, grid, trip, **contingency):
        ca = self._ca(grid, **contingency)
        self.assertTrue(ca.converged_mask()[0], ca.get_batch_unsupported_reasons())
        ref = grid.copy()
        trip(ref)
        np.testing.assert_allclose(np.asarray(ca.get_voltages())[0], self.solve(ref), rtol=0., atol=1e-8)

    def test_trips_a_unit(self):
        for group in (("BAT",), ("VSC2",), ("G3", "BAT", "VSC2")):
            with self.subTest(group=group):
                grid = self.load(_meshed(group))
                self.solve(grid)
                self._check_row(grid, lambda g: g.deactivate_storage(0), storage_ids=[0])
                self._check_row(grid, lambda g: g.deactivate_dcline(0), hvdc_ids=[0])
                self._check_row(grid, lambda g: g.deactivate_powerline(0), branch_ids=[0])

    def test_refuses_what_it_regulates(self):
        # the base case's regulated bus would be kept
        for group in (("BAT",), ("VSC2",)):
            with self.subTest(group=group):
                grid = self.load(_meshed(group))
                self.solve(grid)
                load = next(el for el in grid.get_loads() if el.name == "LD5")
                ca = self._ca(grid, load_ids=[load.id])
                self.assertFalse(ca.converged_mask()[0])
                self.assertIn("storage unit 0" if group == ("BAT",) else "station", ca.get_batch_unsupported_reasons()[0])

    def test_scenario_sweep(self):
        grid = self.load(_meshed(("G3", "BAT", "VSC2")))
        self.solve(grid)
        sweep = ScenarioSweepCPP(grid)
        mask = np.zeros((2, 1), dtype=bool)
        mask[1, 0] = True
        sweep.set_contingency_storages(mask)
        sweep.compute(1. * self.V0, 30, 1e-10)
        self.assertTrue(np.all(sweep.converged_mask()))
        V = np.asarray(sweep.get_voltages())
        np.testing.assert_allclose(V[0], self.solve(grid), rtol=0., atol=1e-8)
        ref = grid.copy()
        ref.deactivate_storage(0)
        np.testing.assert_allclose(V[1], self.solve(ref), rtol=0., atol=1e-8)


if __name__ == "__main__":
    unittest.main()
