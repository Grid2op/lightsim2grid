# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The rows of a ScenarioSweep whose topological action moves, or disconnects, what a unit regulates,
or the unit itself: each is what a one-off solve of the same grid gives."""

import unittest

import numpy as np

from lightsim2grid.algorithm import AlgorithmType
from lightsim2grid.elements import TerminalKind
from lightsim2grid.lightsim2grid_cpp import ElementType, LimitViolationType, TopoAction
from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP
from lightsim2grid.scenarioSweep import ScenarioSweepCPP

from test_batch_regulated_element import N_SUB, OUTER, SUSPENDED, TOL, TRIPS, _Base


def action(**elements):
    """load=[(3, 2)]: load 3 to busbar 2 of its substation (-1: disconnected)"""
    act = TopoAction()
    for kind, moves in elements.items():
        for el_id, busbar in moves:
            act.add_element(getattr(ElementType, kind), el_id, busbar)
    return act


class _MovedBase(_Base):
    def setUp(self):
        super().setUp()
        self.load_of_bus = {ld.bus_id: ld.id for ld in self.grid.get_loads()}
        self.gen_of_bus = {gen.bus_id: gen.id for gen in self.grid.get_generators()}

    def split(self, sub_id, branches, act=None, **others):
        """the ends at substation `sub_id` of the branches (the trafos after the lines), and the
        elements `others` lists, to its busbar 2 -- added to `act` when it is given"""
        act = TopoAction() if act is None else act
        all_branches = [*self.grid.get_lines(), *self.grid.get_trafos()]
        for branch_id in branches:
            side = ElementType.line_or if all_branches[branch_id].sub1_id == sub_id else ElementType.line_ex
            act.add_element(side, branch_id, 2)
        for kind, el_ids in others.items():
            for el_id in el_ids:
                act.add_element(getattr(ElementType, kind), el_id, 2)
        return act

    def sweep_of(self, rows, algo=None, nb_thread=1, gen_v=None, physical=False):
        """rows: (action, contingency) pairs"""
        sweep = ScenarioSweepCPP(self.grid)
        sweep.nb_thread = nb_thread
        if algo is not None:
            sweep.change_algorithm(algo)
        sweep.compute_gen_results = True
        sweep.compute_physical_violations = physical
        setters = {"load_ids": (sweep.set_contingency_loads, len(self.grid.get_loads())),
                   "gen_ids": (sweep.set_contingency_gens, len(self.grid.get_generators())),
                   "storage_ids": (sweep.set_contingency_storages, len(self.grid.get_storages())),
                   "branch_ids": (sweep.set_contingency_lines, len(self.grid.get_lines()))}
        for kind, (setter, nb_el) in setters.items():
            mask = np.zeros((len(rows), nb_el), dtype=bool)
            for row, (_, contingency) in enumerate(rows):
                mask[row, contingency.get(kind, [])] = True
            if mask.any():
                setter(mask)
        sweep.set_topo_actions([act for act, _ in rows])
        if gen_v is not None:
            sweep.modify_gen_v(gen_v)
        sweep.compute(1. * self.V0, 30, TOL)
        return sweep

    @staticmethod
    def play(act, grid):
        act.check_validity(grid)
        act.apply_to_gridmodel(grid)

    def grid_of(self, act, contingency, gen_v=None):
        grid = self.grid.copy()
        for gen_id, v_pu in enumerate(gen_v if gen_v is not None else []):
            grid.change_v_gen(gen_id, v_pu)
        self.play(act, grid)
        for kind, el_ids in contingency.items():
            for el_id in el_ids:
                TRIPS[kind](grid, el_id)
        V = grid.ac_pf(1. * self.V0, 30, TOL)
        return grid, V

    def well_posed(self, rows):
        """those of the rows whose one-off solve has a solution, with voltages near 1 pu"""
        res = []
        for row in rows:
            grid, V = self.grid_of(*(row if isinstance(row, tuple) else (row, {})))
            if len(V) > 0:
                v_pu = np.abs(V[np.asarray(grid.get_bus_status(), dtype=bool)])
                if v_pu.min() > 0.8 and v_pu.max() < 1.2:
                    res.append(row)
        return res

    def same_as_one_off(self, rows, gen_v=None, **kwargs):
        rows = [row if isinstance(row, tuple) else (row, {}) for row in rows]
        # (a row that changes nothing first and last: nothing is left of the others)
        rows = [(TopoAction(), {}), *rows, (TopoAction(), {})]
        if gen_v is not None:
            gen_v = np.vstack([gen_v[:1], gen_v, gen_v[-1:]])
        sweep = self.sweep_of(rows, gen_v=gen_v, **kwargs)
        grids = []
        for row, (act, contingency) in enumerate(rows):
            with self.subTest(row=row - 1):
                grid, V = self.grid_of(act, contingency, None if gen_v is None else gen_v[row])
                self.assertGreater(len(V), 0, "the one-off solve diverged")
                self.assertTrue(sweep.converged_mask()[row], sweep.get_batch_unsupported_reasons()[row])
                live = np.asarray(grid.get_bus_status(), dtype=bool)
                np.testing.assert_allclose(np.asarray(sweep.get_voltages())[row][live], V[live], rtol=0., atol=1e-7)
                res = np.asarray(sweep.get_gen_results())[row]
                gens = grid.get_generators()
                np.testing.assert_allclose(res[:, 0], [gen.res_p_mw for gen in gens], rtol=0., atol=1e-4)
                np.testing.assert_allclose(res[:, 1], [gen.res_q_mvar for gen in gens], rtol=0., atol=1e-4)
                grids.append(grid)
        return sweep, grids[1:-1]

    def refused(self, act, reason, **kwargs):
        with self.assertRaises(RuntimeError) as cm:
            self.sweep_of([(act, {})], **kwargs)
        self.assertIn(reason, str(cm.exception))


class TestRegulatedMoved(_MovedBase):
    """what a unit regulates goes to another busbar: the unit regulates that bus"""
    def setUp(self):
        super().setUp()
        self.sub_id = 3  # no generator
        self.load = self.load_of_bus[self.sub_id]
        self.moved = self.split(self.sub_id, [3, 6], load=[self.load])
        self.lines_only = self.split(self.sub_id, [3, 5])
        self.bus_2 = self.sub_id + N_SUB

    def test_alone(self):
        self.regulates(self.gens[0], self.load)
        _, (grid, _) = self.same_as_one_off([self.moved, self.lines_only])
        gen = grid.get_generators()[self.gens[0]]
        self.assertEqual(gen.regulated_bus_id, self.bus_2)
        self.assertAlmostEqual(abs(grid.get_V()[self.bus_2]), 1.01, places=7)

    def test_disconnected_by_the_action(self):
        """suspended, as when a contingency trips it"""
        self.regulates(self.gens[0], self.load)
        off = action(load=[(self.load, -1)])
        _, grids = self.same_as_one_off([off, (self.moved, {"load_ids": [self.load]}), (self.moved, {"gen_ids": [self.gens[0]]})])
        self.assertEqual(grids[0].get_generators()[self.gens[0]].voltage_regulator_state, SUSPENDED)

    def test_end_of_a_line(self):
        line = self.grid.get_lines()[3]
        self.grid.set_gen_regulated_element(self.gens[0], TerminalKind.LINE_SIDE_2, line.id, 1.01)
        self.same_as_one_off([self.lines_only, action(line_ex=[(line.id, 2)], load=[(self.load, 2)]),
                              action(line_or=[(line.id, -1)], line_ex=[(line.id, -1)])])

    def test_a_group_splits(self):
        """two units regulate one bus through two elements, only one of which moves"""
        line = [el for el in self.grid.get_lines() if el.bus1_id == self.sub_id][-1]
        self.regulates(self.gens[0], self.load)
        self.regulates(self.gens[2], self.load)
        self.grid.set_gen_regulated_element(self.gens[1], TerminalKind.LINE_SIDE_1, line.id, 1.01)
        self.same_as_one_off([self.moved, (self.moved, {"gen_ids": [self.gens[0]]}), (self.moved, {"gen_ids": [self.gens[1]]}),
                              (TopoAction(), {"gen_ids": [self.gens[2]]}), (TopoAction(), {"load_ids": [self.load]})])

    def test_two_groups_merge(self):
        """two busbars, each regulated by a unit, become one"""
        self.play(self.moved, self.grid)
        self.regulates(self.gens[0], self.load)
        self.grid.set_gen_regulated_element(self.gens[1], TerminalKind.LINE_SIDE_2, 5, 1.01)
        back = action(load=[(self.load, 1)], line_ex=[(3, 1)], line_or=[(6, 1)])
        self.same_as_one_off([back, action(load=[(self.load, 1)]), (back, {"gen_ids": [self.gens[0]]})])

    def test_towards_and_from_its_own_bus(self):
        """a unit that regulates its own bus through a load: remote once the load is on the other
        busbar; and one that is remote, brought on the bus it regulates"""
        gen = self.gens[2]
        sub_id = self.grid.get_generators()[gen].bus_id
        load = self.load_of_bus[sub_id]
        self.regulates(gen, load, 1.02)
        away = self.split(sub_id, [7, 8], load=[load])
        self.same_as_one_off([away, self.split(sub_id, [8, 17], gen=[gen]),
                              self.split(sub_id, [7], gen=[gen], load=[load])])
        self.play(away, self.grid)
        self.same_as_one_off([action(load=[(load, 1)]), action(gen=[(gen, 2)])])

    def test_onto_a_bus_a_generator_holds(self):
        """the PV bus of the base grid is in a group for that row, and holds the same set-point"""
        gen = self.gens[1]
        sub_id = self.grid.get_generators()[gen].bus_id
        load = self.load_of_bus[sub_id]
        away = self.split(sub_id, [2], load=[load])
        self.play(away, self.grid)
        self.regulates(self.gens[0], load)
        self.grid.change_v_gen(gen, 1.01)
        back = action(load=[(load, 1)])
        self.same_as_one_off([back, (back, {"gen_ids": [gen]}), (back, {"gen_ids": [self.gens[0]]}), (TopoAction(), {"gen_ids": [gen]})])
        self.grid.change_v_gen(gen, 1.03)
        self.refused(back, "different set-points")

    def test_a_storage_unit_and_a_static_var_compensator(self):
        self.grid.set_storage_q_limits(0, -50., 50.)
        self.grid.set_storage_voltage_regulator_on(0, True)
        self.grid.set_storage_regulated_element(0, TerminalKind.LOAD, self.load_of_bus[12], 1.05)
        moved = self.split(12, [13], load=[self.load_of_bus[12]])
        self.same_as_one_off([moved, (moved, {"storage_ids": [0]}), (moved, {"load_ids": [self.load_of_bus[12]]})])
        for slope in (0., 0.02):
            super().setUp()
            self.grid.init_svcs([1], np.array([1.05]), np.zeros(1), np.full(1, slope), np.array([-10.]), np.array([10.]),
                                np.array([9], dtype=np.int32))
            self.grid.set_svc_regulated_element(0, TerminalKind.LOAD, self.load_of_bus[8], 1.05)
            moved = self.split(8, [10, 11], load=[self.load_of_bus[8]])
            self.same_as_one_off([moved, self.split(8, [16, 19]), (moved, {"load_ids": [self.load_of_bus[8]]})])

    def test_every_unit(self):
        """many rows, on several workers"""
        for gen, bus in zip(self.gens, (8, 12, 4, 3)):
            self.regulates(gen, self.load_of_bus[bus], 1.04)
        splits = {3: [3, 6], 4: [1, 6], 8: [19], 9: [10], 10: [12], 12: [9], 13: [11]}
        rows = [self.split(self.bus_of_load(load), splits[self.bus_of_load(load)], load=[load]) for load in self.remote_loads]
        rows += [action(load=[(load, -1)]) for load in self.remote_loads]
        rows += [(rows[0], {"gen_ids": [gen]}) for gen in self.gens]
        rows += [(rows[1], {"branch_ids": [line_id]}) for line_id in (0, 1, 2)]
        rows = self.well_posed(rows)
        self.assertGreater(len(rows), 10)
        for nb_thread in (1, 3):
            self.same_as_one_off(rows, nb_thread=nb_thread)

    def test_an_island_takes_it(self):
        """what is regulated goes on a busbar the row cuts off: suspended"""
        self.regulates(self.gens[0], self.load)
        sweep = ScenarioSweepCPP(self.grid)
        sweep.handle_disconnected_grid = True
        alone = action(load=[(self.load, 2)])
        sweep.set_topo_actions([alone, self.moved])
        sweep.compute(1. * self.V0, 30, TOL)
        grid = self.grid.copy()
        self.play(alone, grid)
        grid.consider_only_main_component()
        V = grid.ac_pf(1. * self.V0, 30, TOL)
        live = np.asarray(grid.get_bus_status(), dtype=bool)
        np.testing.assert_allclose(np.asarray(sweep.get_voltages())[0][live], V[live], rtol=0., atol=1e-7)


class TestUnitMoved(_MovedBase):
    """the unit itself goes to another busbar"""
    def test_remote(self):
        gen = self.gens[0]
        sub_id = self.grid.get_generators()[gen].bus_id
        self.regulates(gen, self.remote_loads[0])
        self.regulates(self.gens[1], self.remote_loads[0])
        away = self.split(sub_id, [2, 3], gen=[gen])
        self.same_as_one_off([away, (away, {"gen_ids": [self.gens[1]]}), (away, {"load_ids": [self.remote_loads[0]]}),
                              (away, {"gen_ids": [gen]}), action(gen=[(gen, -1)])])

    def test_unit_and_what_it_regulates(self):
        gen, load = self.gens[0], self.load_of_bus[3]
        self.regulates(gen, load)
        both = self.split(3, [3, 6], act=self.split(1, [0, 3], gen=[gen]), load=[load])
        self.same_as_one_off([both, (both, {"load_ids": [load]}), (both, {"gen_ids": [gen]})])

    def test_local_one_joins_or_leaves_a_group(self):
        """a generator that regulates its own bus, onto one a remote unit regulates, and off it"""
        gen, sub_id = self.gens[1], self.grid.get_generators()[self.gens[1]].bus_id
        load = self.load_of_bus[sub_id]
        self.grid.change_v_gen(gen, 1.01)
        self.regulates(self.gens[0], load)
        self.same_as_one_off([self.split(sub_id, [5], gen=[gen]), self.split(sub_id, [2], load=[load])])
        self.play(self.split(sub_id, [5], gen=[gen]), self.grid)
        self.same_as_one_off([action(gen=[(gen, 1)]), action(load=[(load, 2)])])


class TestAround(_MovedBase):
    """with the rest of what a batch does"""
    def setUp(self):
        super().setUp()
        self.load = self.load_of_bus[3]
        self.regulates(self.gens[0], self.load)
        self.regulates(self.gens[1], self.load)
        self.moved = self.split(3, [3, 6], load=[self.load])

    def test_set_points_of_the_rows(self):
        """modify_gen_v, the same batch solved twice with other set-points"""
        gen_v = np.tile([gen.target_vm_pu for gen in self.grid.get_generators()], (2, 1))
        rows = [self.moved, (self.moved, {"gen_ids": [self.gens[1]]})]
        for v_pu in (0.99, 1.02):
            gen_v[:, self.gens[:2]] = v_pu
            self.same_as_one_off(rows, gen_v=gen_v)
        sweep = ScenarioSweepCPP(self.grid)
        sweep.set_topo_actions([self.moved, TopoAction()])
        for v_pu in (0.99, 1.02):
            gen_v[:, self.gens[:2]] = v_pu
            sweep.modify_gen_v(gen_v)
            sweep.compute(1. * self.V0, 30, TOL)
            self.assertAlmostEqual(abs(np.asarray(sweep.get_voltages())[0, 3 + N_SUB]), v_pu, places=7)
            self.assertAlmostEqual(abs(np.asarray(sweep.get_voltages())[1, 3]), v_pu, places=7)
        # two set-points for one bus: not solved, as without an action
        gen_v[:, self.gens[0]] = 1.01
        sweep.modify_gen_v(gen_v)
        sweep.compute(1. * self.V0, 30, TOL)
        self.assertFalse(any(sweep.converged_mask()))

    def test_another_batch_after_it(self):
        """nothing of these rows is left on the batch"""
        sweep = ScenarioSweepCPP(self.grid)
        V = {}
        for name, act in (("moved", self.moved), ("none", TopoAction()), ("moved again", self.moved)):
            sweep.set_topo_actions([act])
            sweep.compute(1. * self.V0, 30, TOL)
            self.assertTrue(sweep.converged_mask()[0])
            V[name] = 1. * np.asarray(sweep.get_voltages())[0]
        np.testing.assert_allclose(V["moved again"], V["moved"], rtol=0., atol=1e-12)
        np.testing.assert_allclose(V["none"][:N_SUB], self.grid_of(TopoAction(), {})[1][:N_SUB], rtol=0., atol=1e-7)

    def test_physical_violations(self):
        """the reactive ranges, read at the buses the row gives"""
        for gen_id in self.gens:
            self.grid.set_gen_q_limits(gen_id, -5., 5.)
        line = next(el for el in self.grid.get_lines() if el.bus2_id == self.grid.get_generators()[self.gens[0]].bus_id)
        rows = [self.moved, action(gen=[(self.gens[0], 2)], line_ex=[(line.id, 2)])]
        sweep, grids = self.same_as_one_off(rows, physical=True)
        some = False
        for row, grid in enumerate(grids):
            def key(viols):
                return sorted((str(v.element_type), v.element_id, str(v.violation_type), round(v.value, 3)) for v in viols)
            some = some or len(grid.get_physical_violations()) > 0
            self.assertEqual(key(sweep.get_physical_violations()[row + 1]), key(grid.get_physical_violations()))
        self.assertTrue(some)

    def test_a_frozen_machine(self):
        """a machine frozen at a reactive limit, whose regulated element the row moves: whether
        it would regulate again is read at the bus the element is on in that row"""
        gen = self.gens[0]
        self.regulates(gen, self.load, 1.09)
        self.grid.set_gen_voltage_regulator_on(gen, False)
        self.grid.set_gen_q_limits(gen, -5., 50.)
        self.grid.change_q_gen(gen, -5.)
        self.grid.set_gen_can_be_pv(np.arange(len(self.grid.get_generators())) == gen)
        off = action(load=[(self.load, -1)])
        sweep, grids = self.same_as_one_off([self.moved, self.split(3, [3, 5]), off], physical=True)
        kinds = (LimitViolationType.LOW_VOLTAGE_AT_MIN_Q, LimitViolationType.HIGH_VOLTAGE_AT_MAX_Q)

        def releases(viols):
            return [(viol.element_id, viol.violation_type, round(viol.value, 3)) for viol in viols if viol.violation_type in kinds]
        for row, grid in enumerate(grids):
            found = releases(sweep.get_physical_violations()[row + 1])
            self.assertEqual(found, releases(grid.get_physical_violations()))
            self.assertEqual(len(found), 0 if row == 2 else 1)

    def test_remedial_actions(self):
        """the strategies of a ContingencyAnalysis: the action played after the contingency moves
        what the units regulate"""
        ca = ContingencyAnalysisCPP(self.grid)
        ca.set_remedial_actions([self.moved, action(load=[(self.load, -1)])])
        strategies = [(0, {"gen_ids": [self.gens[1]]}), (0, {"branch_ids": [0]}), (0, {"load_ids": [self.load]}),
                      (1, {"branch_ids": [0]})]
        for action_id, contingency in strategies:
            ca.add_strategy(action_id, **contingency)
        ca.compute(1. * self.V0, 30, TOL)
        self.assertEqual(list(ca.get_strategy_skip_reasons()), [""] * len(strategies))
        V_row = np.asarray(ca.get_strategy_sweep().get_voltages())
        for row, (action_id, contingency) in zip(ca.get_strategy_rows(), strategies):
            with self.subTest(action_id=action_id, contingency=contingency):
                grid, V = self.grid_of([self.moved, action(load=[(self.load, -1)])][action_id], contingency)
                self.assertGreater(len(V), 0)
                live = np.asarray(grid.get_bus_status(), dtype=bool)
                np.testing.assert_allclose(V_row[row][live], V[live], rtol=0., atol=1e-7)

    def test_what_stays_out_of_the_batch(self):
        self.refused(self.moved, "cannot move a voltage control", algo=OUTER)
        # a unit that is off in the base grid, or whose element is
        self.grid.deactivate_gen(self.gens[1])
        self.refused(action(gen=[(self.gens[1], 1)]), "disconnected in the base grid")
        self.grid.reactivate_gen(self.gens[1])
        self.grid.deactivate_load(self.load)
        self.refused(action(load=[(self.load, 1)]), "regulate again")
        self.grid.reactivate_load(self.load)
        # its Jacobian
        sweep = ScenarioSweepCPP(self.grid)
        sweep.keep_jacobian = True
        sweep.set_topo_actions([self.moved])
        with self.assertRaises(RuntimeError) as cm:
            sweep.compute(1. * self.V0, 30, TOL)
        self.assertIn("keep_jacobian", str(cm.exception))

    def test_jacobian_asked_for_later(self):
        """keep_jacobian turned on between two compute(): the row is refused then too"""
        sweep = ScenarioSweepCPP(self.grid)
        sweep.set_topo_actions([self.moved])
        sweep.compute(1. * self.V0, 30, TOL)
        sweep.keep_jacobian = True
        with self.assertRaises(RuntimeError):
            sweep.compute(1. * self.V0, 30, TOL)

    def test_action_disconnects_with_outer_loops(self):
        """suspending needs nothing of the algorithm that a contingency does not"""
        off = action(load=[(self.load, -1)])
        sweep = self.sweep_of([(off, {}), (TopoAction(), {"load_ids": [self.load]})], algo=OUTER)
        self.assertTrue(all(sweep.converged_mask()))
        V = np.asarray(sweep.get_voltages())
        np.testing.assert_allclose(V[0], V[1], rtol=0., atol=1e-9)


if __name__ == "__main__":
    unittest.main()
