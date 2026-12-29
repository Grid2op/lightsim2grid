# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The rows of a batch that act on what a unit regulates: each is what a one-off solve of the same
grid gives, whose regulator follows its element, and is suspended while that has no bus."""

import unittest
import warnings

import numpy as np
import pandapower as pp
import pandapower.networks as pn

from lightsim2grid.algorithm import AlgorithmType, ReactiveLimits, ShuntVoltageControl, TransformerVoltageControl
from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP
from lightsim2grid.elements import TerminalKind, VoltageRegulatorState
from lightsim2grid.lightsim2grid_cpp import ElementType, LimitViolationType, TopoAction
from lightsim2grid.network import init_from_pandapower, init_from_pypowsybl
from lightsim2grid.scenarioSweep import ScenarioSweepCPP

try:
    import pypowsybl  # noqa: F401
    HAS_PYPOWSYBL = True
except ImportError:
    HAS_PYPOWSYBL = False

SUSPENDED = VoltageRegulatorState.SUSPENDED
N_SUB = 14
OUTER = "NROuter_SparseLU"
TOL = 1e-10
# the elements of each keyword of add_contingency, and what disconnects one
TRIPS = {"load_ids": lambda grid, el_id: grid.deactivate_load(el_id),
         "gen_ids": lambda grid, el_id: grid.deactivate_gen(el_id),
         "storage_ids": lambda grid, el_id: grid.deactivate_storage(el_id),
         "svc_ids": lambda grid, el_id: grid.deactivate_svc(el_id),
         "shunt_ids": lambda grid, el_id: grid.deactivate_shunt(el_id),
         "branch_ids": lambda grid, el_id: (grid.deactivate_powerline(el_id) if el_id < len(grid.get_lines()) else
                                            grid.deactivate_trafo(el_id - len(grid.get_lines())))}


class _Base(unittest.TestCase):
    """IEEE 14, two busbars per substation, every generator with a reactive set-point of its own
    (what a suspended one injects)"""
    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            net = pn.case14()
            for _ in range(N_SUB):
                pp.create_bus(net, vn_kv=net.bus["vn_kv"].iloc[len(net.bus) - N_SUB], in_service=False)
            # a storage unit on a bus without generator
            pp.create_storage(net, 11, p_mw=3., max_e_mwh=10., q_mvar=-2.)
            net.gen["min_q_mvar"] = -60.
            net.gen["max_q_mvar"] = 60.
            self.grid = init_from_pandapower(net, n_sub=N_SUB, n_busbar_per_sub=2)
        self.V0 = np.ones(self.grid.total_bus(), dtype=complex)
        self.gens = [gen.id for gen in self.grid.get_generators() if not gen.is_slack]
        for k, gen_id in enumerate(self.gens):
            self.grid.change_q_gen(gen_id, 4. + 3. * k)
        gen_buses = {gen.bus_id for gen in self.grid.get_generators()}
        self.remote_loads = [ld.id for ld in self.grid.get_loads() if ld.bus_id not in gen_buses | {11}]

    def bus_of_load(self, load_id):
        return self.grid.get_loads()[load_id].bus_id

    def regulates(self, gen_id, load_id, target=1.01):
        self.grid.set_gen_regulated_element(gen_id, TerminalKind.LOAD, load_id, target)

    def one_off(self, contingency, masked=False):
        """the grid of a row, solved on its own"""
        grid = self.grid.copy()
        for kind, el_ids in contingency.items():
            for el_id in el_ids:
                TRIPS[kind](grid, el_id)
        if masked:
            grid.consider_only_main_component()
        V = grid.ac_pf(1. * self.V0, 30, TOL)
        self.assertGreater(len(V), 0, "the one-off solve diverged")
        return grid, V

    def analysis(self, contingencies, masked=False, algo=None, nb_thread=1):
        ca = ContingencyAnalysisCPP(self.grid, True)
        if algo is not None:
            ca.change_algorithm(algo)
        ca.nb_thread = nb_thread
        ca.handle_disconnected_grid = masked
        ca.compute_gen_results = True
        for contingency in contingencies:
            ca.add_contingency(**contingency)
        ca.compute(1. * self.V0, 30, TOL)
        return ca

    def sweep(self, contingencies, algo=None, nb_thread=1):
        sweep = ScenarioSweepCPP(self.grid)
        sweep.nb_thread = nb_thread
        if algo is not None:
            sweep.change_algorithm(algo)
        sweep.compute_gen_results = True
        setters = {"load_ids": (sweep.set_contingency_loads, len(self.grid.get_loads())),
                   "gen_ids": (sweep.set_contingency_gens, len(self.grid.get_generators())),
                   "storage_ids": (sweep.set_contingency_storages, len(self.grid.get_storages())),
                   "shunt_ids": (sweep.set_contingency_shunts, len(self.grid.get_shunts()))}
        nb_line, nb_trafo = len(self.grid.get_lines()), len(self.grid.get_trafos())
        lines = np.zeros((len(contingencies), nb_line), dtype=bool)
        trafos = np.zeros((len(contingencies), nb_trafo), dtype=bool)
        for row, contingency in enumerate(contingencies):
            for el_id in contingency.get("branch_ids", []):
                if el_id < nb_line:
                    lines[row, el_id] = True
                else:
                    trafos[row, el_id - nb_line] = True
        sweep.set_contingency_lines(lines)
        sweep.set_contingency_trafos(trafos)
        for kind, (setter, nb_el) in setters.items():
            mask = np.zeros((len(contingencies), nb_el), dtype=bool)
            for row, contingency in enumerate(contingencies):
                mask[row, contingency.get(kind, [])] = True
            if mask.any():
                setter(mask)
        sweep.compute(1. * self.V0, 30, TOL)
        return sweep

    def check_row(self, batch, row, contingency, masked=False):
        self.assertEqual(batch.get_batch_unsupported_reasons()[row], "")
        self.assertTrue(batch.converged_mask()[row], f"{contingency} diverged")
        grid, V = self.one_off(contingency, masked)
        V_row = np.asarray(batch.get_voltages())[row]
        # (the angle reference of a batch may be another bus)
        turn = V[0] / V_row[0] / abs(V[0] / V_row[0])
        live = np.asarray(grid.get_bus_status(), dtype=bool)
        np.testing.assert_allclose(V_row[live] * turn, V[live], rtol=0., atol=1e-7, err_msg=str(contingency))
        q = [gen.res_q_mvar for gen in grid.get_generators()]
        np.testing.assert_allclose(np.asarray(batch.get_gen_results())[row, :, 1], q, rtol=0., atol=1e-4,
                                   err_msg=str(contingency))
        return grid

    def check(self, *contingencies, **kwargs):
        """each contingency, in a ContingencyAnalysis of its own and in one ScenarioSweep"""
        for contingency in contingencies:
            ca = self.analysis([contingency], **kwargs)
            self.check_row(ca, 0, contingency, kwargs.get("masked", False))
        if kwargs.get("masked", False):
            return
        # (an empty row first and last: nothing is left of the others)
        rows = [{}, *contingencies, {}]
        sweep = self.sweep(rows, kwargs.get("algo"))
        for row, contingency in enumerate(rows):
            self.check_row(sweep, row, contingency)

    def refused(self, contingency, reason, **kwargs):
        ca = self.analysis([contingency], **kwargs)
        self.assertIn(reason, ca.get_batch_unsupported_reasons()[0])
        self.assertFalse(ca.converged_mask()[0])
        self.assertIn(LimitViolationType.BATCH_UNSUPPORTED, [v.violation_type for v in ca.get_violations()[0]])


class TestTripped(_Base):
    """what a unit regulates is disconnected: PQ at its reactive set-point, as one whose element has no bus"""
    def test_alone(self):
        gen, load = self.gens[0], self.remote_loads[0]
        self.regulates(gen, load)
        other = self.remote_loads[1]
        self.check({"load_ids": [load]}, {"load_ids": [other]}, {"load_ids": [load, other]},
                   {"load_ids": [load], "gen_ids": [gen]}, {"load_ids": [load], "gen_ids": [self.gens[1]]})
        grid, V = self.one_off({"load_ids": [load]})
        self.assertEqual(grid.get_generators()[gen].voltage_regulator_state, SUSPENDED)
        self.assertGreater(abs(abs(V[self.bus_of_load(load)]) - 1.01), 1e-4)

    def test_regulated_through_a_branch(self):
        """either end, or the whole branch"""
        line = next(el for el in self.grid.get_lines() if el.bus1_id not in
                    {gen.bus_id for gen in self.grid.get_generators()} | {11})
        self.grid.set_gen_regulated_element(self.gens[0], TerminalKind.LINE_SIDE_1, line.id, 1.01)
        self.check({"branch_ids": [line.id]}, {"branch_ids": [line.id + 1]})

    def test_on_its_own_bus(self):
        """an element of the unit's own bus: that bus is held the PV way, and is PQ in the row"""
        gen = next(g for g in self.gens if any(ld.bus_id == self.grid.get_generators()[g].bus_id
                                               for ld in self.grid.get_loads()))
        load = next(ld.id for ld in self.grid.get_loads() if ld.bus_id == self.grid.get_generators()[gen].bus_id)
        self.regulates(gen, load)
        self.check({"load_ids": [load]}, {"load_ids": [load], "gen_ids": [gen]}, {"gen_ids": [gen]})

    def test_a_group(self):
        """two units on two buses regulate the same bus, through the same element or not"""
        load = self.remote_loads[0]
        self.regulates(self.gens[0], load)
        self.regulates(self.gens[1], load)
        self.check({"load_ids": [load]}, {"load_ids": [load], "gen_ids": [self.gens[0]]},
                   {"gen_ids": [self.gens[1]]})
        bus = self.bus_of_load(load)
        line = next(el for el in self.grid.get_lines() if bus in (el.bus1_id, el.bus2_id))
        self.grid.set_gen_regulated_element(self.gens[1], TerminalKind.LINE_SIDE_1 if line.bus1_id == bus else
                                            TerminalKind.LINE_SIDE_2, line.id, 1.01)
        self.check({"load_ids": [load]}, {"branch_ids": [line.id]}, {"load_ids": [load], "branch_ids": [line.id]},
                   {"load_ids": [load], "gen_ids": [self.gens[1]]})

    def test_a_local_one_in_the_group(self):
        """the unit of the regulated bus is in the group, and goes on alone"""
        load = next(ld.id for ld in self.grid.get_loads() if ld.bus_id == self.grid.get_generators()[self.gens[1]].bus_id)
        self.grid.change_v_gen(self.gens[1], 1.01)
        self.regulates(self.gens[0], load)
        self.check({"load_ids": [load]}, {"load_ids": [load], "gen_ids": [self.gens[1]]})

    def test_a_storage_unit(self):
        load = self.remote_loads[0]
        self.grid.set_storage_q_limits(0, -50., 50.)
        self.grid.set_storage_voltage_regulator_on(0, True)
        self.grid.set_storage_regulated_element(0, TerminalKind.LOAD, load, 1.0)
        self.check({"load_ids": [load]}, {"load_ids": [load], "storage_ids": [0]}, {"storage_ids": [0]})
        # and through an element of its own bus
        own = next(ld.id for ld in self.grid.get_loads() if ld.bus_id == 11)
        self.grid.set_storage_regulated_element(0, TerminalKind.LOAD, own, 1.0)
        self.check({"load_ids": [own]}, {"load_ids": [own], "storage_ids": [0]})

    def test_a_static_var_compensator(self):
        load = self.remote_loads[0]
        self.grid.init_svcs([1], np.array([1.0]), np.zeros(1), np.zeros(1), np.array([-10.]), np.array([10.]),
                            np.array([9], dtype=np.int32))
        self.grid.set_svc_regulated_element(0, TerminalKind.LOAD, load, 1.01)
        for contingency in ({"load_ids": [load]}, {"load_ids": [load], "svc_ids": [0]}):
            ca = self.analysis([contingency])
            self.check_row(ca, 0, contingency)

    def test_several_units_and_rows(self):
        """many rows on several workers, the regulators of a row not left to the next one"""
        for gen_id, load_id in zip(self.gens, self.remote_loads):
            self.regulates(gen_id, load_id, 1.0)
        rows = [{"load_ids": [ld]} for ld in self.remote_loads] + [{"gen_ids": [g]} for g in self.gens]
        rows += [{"load_ids": self.remote_loads[:2]}, {}] + [{"branch_ids": [br]} for br in (0, 1, 2)]
        for nb_thread in (1, 3):
            sweep = self.sweep(rows, nb_thread=nb_thread)
            for row, contingency in enumerate(rows):
                self.check_row(sweep, row, contingency)

    def test_in_an_island(self):
        """the regulated element goes with an island: the control is suspended as well"""
        load = next(ld.id for ld in self.grid.get_loads() if ld.bus_id == 13)
        ends = [el.id for el in self.grid.get_lines() if 13 in (el.bus1_id, el.bus2_id)]
        self.regulates(self.gens[2], load, 1.0)
        self.check({"branch_ids": ends}, {"branch_ids": ends[:1]}, {"branch_ids": ends[:1], "load_ids": [load]}, masked=True)

    def test_reactive_limits(self):
        """the ReactiveLimits loop: a suspended unit is not one of its buses, the others still are"""
        self.regulates(self.gens[0], self.remote_loads[0], 1.02)
        self.regulates(self.gens[1], self.remote_loads[0], 1.02)
        self.grid.set_gen_regulated_element(self.gens[2], TerminalKind.LOAD, self.remote_loads[1], 1.02)
        for q_max in (60., 12.):
            with self.subTest(q_max=q_max):
                self._limits(q_max)
                self.grid.clear_outer_loops()
                self.grid.add_outer_loop(ReactiveLimits())
                self.grid.change_algorithm(OUTER)
                self.check({"load_ids": [self.remote_loads[0]]}, {"load_ids": [self.remote_loads[1]]},
                           {"load_ids": self.remote_loads[:2]}, {"load_ids": [self.remote_loads[0]], "gen_ids": [self.gens[0]]},
                           algo=OUTER)

    def _limits(self, q_max):
        for gen in self.grid.get_generators():
            self.grid.set_gen_q_limits(gen.id, -q_max, q_max)

    def test_dc(self):
        """no voltage control there"""
        self.regulates(self.gens[0], self.remote_loads[0])
        ca = self.analysis([{"load_ids": [self.remote_loads[0]]}], algo=AlgorithmType.DC_SparseLU)
        self.assertTrue(ca.converged_mask()[0])

    def test_what_stays_out_of_the_batch(self):
        """such a row says why: the shares of a group would change with it"""
        loads = self.remote_loads
        # two generators on one bus, each in a group of its own, one of which spreads on two buses
        self.grid.change_bus_gen(self.gens[1], self.grid.get_generators()[self.gens[0]].bus_id)
        self.regulates(self.gens[0], loads[0])
        self.regulates(self.gens[1], loads[1])
        self.regulates(self.gens[2], loads[1])
        self.refused({"load_ids": [loads[0]]}, "cannot change the shares")
        self.check({"load_ids": [loads[1]]})


class TestTappedAndSections(_Base):
    """the tap changers and the shunt sections an outer loop moves: one whose element is tripped does
    not move, as in a one-off solve"""
    def _grid_of(self, net, loop):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pypowsybl(net, gen_slack_id="B1-G", sort_index=False, buses_for_sub=False)
        self.V0 = np.ones(self.grid.total_bus(), dtype=complex)
        self.grid.change_algorithm(OUTER)
        self.grid.clear_outer_loops()
        self.grid.add_outer_loop(loop)

    def setUp(self):
        if not HAS_PYPOWSYBL:
            self.skipTest("pypowsybl is not installed")

    def _load_on(self, bus_id):
        return next(ld.id for ld in self.grid.get_loads() if ld.bus_id == bus_id)

    def test_a_tap_changer(self):
        from test_transformer_voltage_control import _net
        self._grid_of(_net("T4-9-1", 12.3, 0.1), TransformerVoltageControl())
        trafo = next(tr for tr in self.grid.get_trafos() if tr.name == "T4-9-1")
        load, other = self._load_on(trafo.bus2_id), self._load_on(trafo.bus1_id)
        self.grid.set_trafo_ratio_tap_regulation(trafo.id, True, trafo.ratio_target, 0.01, TerminalKind.LOAD, load)
        for contingency in ({"load_ids": [load]}, {"load_ids": [other]}):
            grid = self.check_row(self.analysis([contingency], algo=OUTER), 0, contingency)
            moved = grid.get_trafos()[trafo.id].res_ratio_tap_position != trafo.ratio_tap_position
            self.assertEqual(moved, contingency["load_ids"] == [other])

    def test_shunt_sections(self):
        from test_shunt_voltage_control import _net
        self._grid_of(_net("B9", 13.2), ShuntVoltageControl())
        shunts = [sh for sh in self.grid.get_shunts() if sh.name in ("SH-A", "SH-B")]
        load = self._load_on(shunts[0].bus_id)
        for sh in shunts:
            self.grid.set_shunt_section_regulation(sh.id, True, sh.target_vm_pu, 0., TerminalKind.LOAD, load)
        other = self._load_on(self.grid.get_generators()[1].bus_id)
        for contingency in ({"load_ids": [load]}, {"load_ids": [other]}):
            grid = self.check_row(self.analysis([contingency], algo=OUTER), 0, contingency)
            moved = [grid.get_shunts()[sh.id].res_section_count != sh.section_count for sh in shunts]
            self.assertEqual(any(moved), contingency["load_ids"] == [other])

    def test_a_control_another_one_hid(self):
        """a tap changer or a shunt does nothing on a bus a generator regulates. A row that trips the
        generator (or what it regulates) would have to start it: left out of the batch. It used to be
        solved without."""
        from test_transformer_voltage_control import _net as with_taps
        from test_shunt_voltage_control import _net as with_shunts
        for net, loop in ((with_taps("T5-6-1", 12.6, 0.1), TransformerVoltageControl()),
                          (with_shunts("B6", 12.6), ShuntVoltageControl())):
            with self.subTest(loop=loop.name()):
                self._grid_of(net, loop)
                gen = next(g for g in self.grid.get_generators() if g.name == "B6-G")
                self.refused({"gen_ids": [gen.id]}, "another control held", algo=OUTER)
                self.check_row(self.analysis([{"load_ids": [0]}], algo=OUTER), 0, {"load_ids": [0]})
                load = self._load_on(gen.bus_id)
                self.grid.set_gen_regulated_element(gen.id, TerminalKind.LOAD, load, gen.target_vm_pu)
                self.refused({"load_ids": [load]}, "another control held", algo=OUTER)


class TestTrippedUnits(_Base):
    """a row that trips a regulating unit, or one on the bus of a regulating unit"""
    def test_group_at_its_limits(self):
        """ReactiveLimits: a unit held at its limit regulates again once its group needs it. The other
        unit of the group, tripped by the row, used to count as holding it."""
        for gen in self.grid.get_generators():
            self.grid.set_gen_q_limits(gen.id, -15., 15.)
        load = self.remote_loads[2]
        self.regulates(self.gens[0], load, 1.02)
        self.regulates(self.gens[1], load, 1.02)
        self.grid.clear_outer_loops()
        self.grid.add_outer_loop(ReactiveLimits())
        self.grid.change_algorithm(OUTER)
        self.check({"gen_ids": [self.gens[0]]}, algo=OUTER)

    def test_set_point_of_a_tripped_generator(self):
        """modify_gen_v: a generator of a group the row trips has no say in what the group holds"""
        load = self.remote_loads[0]
        for off, on in (self.gens[:2], self.gens[1::-1]):
            self.setUp()
            self.regulates(off, load)
            self.regulates(on, load)
            sweep = ScenarioSweepCPP(self.grid)
            gen_v = np.array([[gen.target_vm_pu for gen in self.grid.get_generators()]])
            gen_v[0, off], gen_v[0, on] = 0.98, 1.03
            mask = np.zeros(gen_v.shape, dtype=bool)
            mask[0, off] = True
            sweep.modify_gen_v(gen_v)
            sweep.set_contingency_gens(mask)
            sweep.compute(1. * self.V0, 30, TOL)
            self.assertTrue(sweep.converged_mask()[0])
            self.assertAlmostEqual(abs(np.asarray(sweep.get_voltages())[0, self.bus_of_load(load)]), 1.03, places=8)

    def test_set_point_of_a_suspended_generator(self):
        """... nor one whose control the row suspends"""
        load = self.remote_loads[0]
        line = next(el for el in self.grid.get_lines() if self.bus_of_load(load) == el.bus1_id)
        self.regulates(self.gens[0], load)
        self.regulates(self.gens[1], load)
        self.grid.set_gen_regulated_element(self.gens[1], TerminalKind.LINE_SIDE_1, line.id, 1.01)
        for suspended, contingency in ((0, {"load_ids": [load]}), (1, {"branch_ids": [line.id]})):
            sweep = ScenarioSweepCPP(self.grid)
            gen_v = np.array([[gen.target_vm_pu for gen in self.grid.get_generators()]])
            gen_v[0, self.gens[suspended]], gen_v[0, self.gens[1 - suspended]] = 0.98, 1.03
            sweep.modify_gen_v(gen_v)
            loads = np.zeros((1, len(self.grid.get_loads())), dtype=bool)
            loads[0, contingency.get("load_ids", [])] = True
            lines = np.zeros((1, len(self.grid.get_lines())), dtype=bool)
            lines[0, contingency.get("branch_ids", [])] = True
            sweep.set_contingency_loads(loads)
            sweep.set_contingency_lines(lines)
            sweep.compute(1. * self.V0, 30, TOL)
            self.assertTrue(sweep.converged_mask()[0])
            self.assertAlmostEqual(abs(np.asarray(sweep.get_voltages())[0, self.bus_of_load(load)]), 1.03, places=8)

    def test_set_point_next_to_a_tripped_unit(self):
        """modify_gen_v on a generator that holds a bus with a storage unit, whose set-point no
        row moves: a row that trips that unit has nothing to agree with. It was not solved, as
        if the two set-points contradicted each other."""
        load = self.remote_loads[0]
        for remote in (True, False):
            with self.subTest(remote=remote):
                self.setUp()
                gen = self.gens[0]
                own_bus = self.grid.get_generators()[gen].bus_id
                bus = self.bus_of_load(load) if remote else own_bus
                self.grid.set_storage_q_limits(0, -50., 50.)
                self.grid.set_storage_voltage_regulator_on(0, True)
                if remote:
                    self.regulates(gen, load)
                    self.grid.set_storage_regulated_element(0, TerminalKind.LOAD, load, 1.01)
                else:
                    self.grid.change_bus_storage(0, own_bus)
                    self.grid.set_storage_regulated_element(0, TerminalKind.STORAGE, 0, 1.01)
                self.grid.change_v_gen(gen, 1.01)
                gen_v = np.tile([el.target_vm_pu for el in self.grid.get_generators()], (2, 1))
                gen_v[:, gen] = 1.03
                sweep = ScenarioSweepCPP(self.grid)
                sweep.modify_gen_v(gen_v)
                sweep.set_contingency_storages(np.array([[True], [False]]))
                sweep.compute(1. * self.V0, 30, TOL)
                # the unit still there, the two set-points do contradict each other
                self.assertEqual([bool(ok) for ok in sweep.converged_mask()], [True, False])
                grid = self.grid.copy()
                grid.change_v_gen(gen, 1.03)
                grid.deactivate_storage(0)
                V = grid.ac_pf(1. * self.V0, 30, TOL)
                self.assertAlmostEqual(abs(V[bus]), 1.03, places=8)
                np.testing.assert_allclose(np.asarray(sweep.get_voltages())[0, :N_SUB], V[:N_SUB], rtol=0., atol=1e-8)

    def test_reactive_power_next_to_a_tripped_storage_unit(self):
        """the generator regulating with it takes the whole of their bus' reactive power"""
        gen = self.grid.get_generators()[self.gens[1]]
        self.grid.change_bus_storage(0, gen.bus_id)
        self.grid.set_storage_q_limits(0, -60., 60.)
        self.grid.change_v_storage(0, gen.target_vm_pu)
        self.grid.set_storage_voltage_regulator_on(0, True)
        self.check({"storage_ids": [0]}, {"load_ids": [0]})

    def test_unit_without_control_on_the_bus_of_a_group(self):
        """it counts in the share its bus takes of the group's reactive power, which the batch keeps
        for every row: one that trips it, or that brings one, was solved with the shares of the others"""
        first, second, third = self.gens[:3]
        self.grid.change_bus_gen(third, self.grid.get_generators()[first].bus_id)
        self.grid.set_gen_voltage_regulator_on(third, False)
        load = self.remote_loads[0]
        self.regulates(first, load)
        self.regulates(second, load)
        self.refused({"gen_ids": [third]}, "cannot change the shares")
        # one bus left in the group: nothing is shared any more
        self.check({"gen_ids": [third, second]}, {"load_ids": [load]}, {"gen_ids": [second]})
        # brought there by an action (from the other busbar of its substation)
        self.setUp()
        own = self.grid.get_generators()[third].bus_id
        line = next(el for el in self.grid.get_lines() if own in (el.bus1_id, el.bus2_id))
        (self.grid.change_bus1_powerline if line.bus1_id == own else self.grid.change_bus2_powerline)(line.id, own + N_SUB)
        self.grid.change_bus_gen(third, own + N_SUB)
        self.grid.set_gen_voltage_regulator_on(third, False)
        self.grid.change_bus_gen(first, own)
        self.regulates(first, load)
        self.regulates(second, load)
        action = TopoAction()
        action.add_element(ElementType.gen, third, 1)
        sweep = ScenarioSweepCPP(self.grid)
        sweep.set_topo_actions([action])
        with self.assertRaisesRegex(RuntimeError, "change the shares of their control group"):
            sweep.compute(1. * self.V0, 30, TOL)


if __name__ == "__main__":
    unittest.main()
