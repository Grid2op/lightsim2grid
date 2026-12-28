# Copyright (c) 2020, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Tests for the `handle_disconnected_grid` mode of the contingency analysis.

When this mode is ON, a contingency that splits the grid into several connected
components is no longer skipped: the largest component is solved while the buses
of the other component(s) are "masked" (their NR equations are forced to identity
and their voltage reported as 0), without any extra symbolic factorization.
"""

import unittest
import warnings
import numpy as np
import pandapower as pp

from lightsim2grid.gridmodel import init_from_pandapower
from lightsim2grid.lightsim2grid_cpp import ContingencyAnalysisCPP, LimitViolationType
from lightsim2grid.algorithm import AlgorithmType, ErrorType
from lightsim2grid.tests._slack_helpers import join_slack_gen, leave_slack_gen, user_angle_ref_bus
from _regulated_element import gen_regulates_bus
from lightsim2grid.elements import VoltageRegulatorState


def _line(net, f, t):
    pp.create_line_from_parameters(net, f, t, length_km=1.,
                                   r_ohm_per_km=0.1, x_ohm_per_km=0.3,
                                   c_nf_per_km=0., max_i_ka=1.)


def _build_radial(n_bus, with_island=True):
    """A simple radial grid 0-1-2(-3). Disconnecting the last line (id 2)
    isolates bus 3. `with_island=False` builds the reference grid (no bus 3)."""
    net = pp.create_empty_network(sn_mva=1.)
    nb = n_bus if with_island else 3
    for _ in range(nb):
        pp.create_bus(net, vn_kv=20.)
    pp.create_ext_grid(net, 0, vm_pu=1.0)
    _line(net, 0, 1)               # line 0
    _line(net, 1, 2)               # line 1
    pp.create_load(net, 1, p_mw=1.0, q_mvar=0.2)
    pp.create_load(net, 2, p_mw=1.0, q_mvar=0.2)
    if with_island:
        _line(net, 2, 3)           # line 2 (splits the grid -> isolates bus 3)
        pp.create_load(net, 3, p_mw=1.0, q_mvar=0.2)
    return net


class TestStrandedRemoteControllerEveryAlgo(unittest.TestCase):
    """case14, generator 3 (on bus 7) regulating bus 9 remotely; tripping trafo 3
    (buses 6-7) strands the controller alone on bus 7. In `handle_disconnected_grid`
    mode the stranded controller's row is repurposed at constant sparsity, which
    moves a pivot: KLU's refactorize halted on it and the row came back diverged under
    NR_KLU / NRSing_KLU while SparseLU (re-pivoting) and NRRefactorRetry_KLU solved it.
    The batch now enables the numeric-factorize fallback on its algorithm."""
    def setUp(self):
        import pandapower.networks as pn
        self.max_it = 30
        self.tol = 1e-8
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pandapower(pn.case14())
            ref = init_from_pandapower(pn.case14())
        self.nb = self.grid.total_bus()
        self.nb_line = len(self.grid.get_lines())
        gen_regulates_bus(self.grid, 3, 9)
        self.V0 = self.grid.ac_pf(np.ones(self.nb, dtype=complex), self.max_it, self.tol)
        assert self.V0.shape[0] == self.nb, "base case did not converge"
        # single-shot reference of the post-contingency grid: trafo out, and the
        # controller it stranded out with it
        gen_regulates_bus(ref, 3, 9)
        ref.deactivate_trafo(3)
        ref.deactivate_gen(3)
        self.Vref = ref.ac_pf(np.ones(self.nb, dtype=complex), self.max_it, self.tol)
        assert self.Vref.shape[0] == self.nb, "reference did not converge"
        self.live = [b for b in range(self.nb) if b != 7]

    def test_every_nr_algorithm(self):
        names = [nm for nm in ContingencyAnalysisCPP(self.grid).available_algorithm_names()
                 if nm.startswith("NR")]
        assert "NR_SparseLU" in names
        for name in names:
            with self.subTest(name):
                SA = ContingencyAnalysisCPP(self.grid, True)
                SA.change_algorithm(name)
                SA.add_n1(self.nb_line + 3)
                SA.handle_disconnected_grid = True
                SA.compute(1.0 * self.V0, self.max_it, self.tol)
                assert list(SA.converged()) == [True], f"{name}: row reported diverged"
                V = SA.get_voltages()[0]
                assert abs(V[7]) == 0., "the stranded bus reports 0"
                np.testing.assert_allclose(V[self.live], self.Vref[self.live], rtol=0., atol=1e-6)


class TestStrandedRemoteGroup(unittest.TestCase):
    """case14 with a second generator on bus 7, both generators of bus 7 regulating bus 9
    remotely: ONE voltage-control group of two controllers. Tripping trafo 3 (buses 6-7)
    strands the whole group on bus 7 while bus 9 stays in the main component: nobody
    holds bus 9 any more, it is a plain PQ bus. Only a group of one controller used to be
    handled; with two, the voltage row still asked Vm(9) = v_set and the controllers'
    reactive unknowns were left without equations (singular Jacobian, DIVERGENCE)."""
    MAX_IT = 30
    TOL = 1e-8
    LEAF_BUS = 7
    REG_BUS = 9
    TRAFO = 3       # 6-7: strands bus 7
    MESH_LINE = 0   # 0-1: the grid stays in one piece

    def _grid(self):
        import pandapower.networks as pn
        net = pn.case14()
        pp.create_gen(net, self.LEAF_BUS, p_mw=0., vm_pu=1.09, min_q_mvar=-10., max_q_mvar=30.)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        gen_ids = [gen.id for gen in grid.get_generators() if gen.bus_id == self.LEAF_BUS]
        assert len(gen_ids) == 2, f"expected 2 generators on bus {self.LEAF_BUS}, got {gen_ids}"
        for gen_id in gen_ids:
            gen_regulates_bus(grid, gen_id, self.REG_BUS)
        return grid, gen_ids

    def setUp(self):
        self.grid, self.gen_ids = self._grid()
        self.nb = self.grid.total_bus()
        self.nb_line = len(self.grid.get_lines())
        self.V0 = self.grid.ac_pf(np.ones(self.nb, dtype=complex), self.MAX_IT, self.TOL)
        assert self.V0.shape[0] == self.nb, "base case did not converge"
        gens = self.grid.get_generators()
        for gen_id in self.gen_ids:
            assert gens[gen_id].voltage_regulator_on, "both controllers must be PV"
        # the group does hold bus 9 in the base case
        assert abs(abs(self.V0[self.REG_BUS]) - 1.09) <= 1e-6
        self.live = [b for b in range(self.nb) if b != self.LEAF_BUS]

    def _reference(self, trafo=None, line=None):
        """one contingency at a time: the branch out, and the controllers it stranded
        out with it"""
        ref, gen_ids = self._grid()
        if trafo is not None:
            ref.deactivate_trafo(trafo)
            for gen_id in gen_ids:
                ref.deactivate_gen(gen_id)
        if line is not None:
            ref.deactivate_powerline(line)
        V = ref.ac_pf(1.0 * self.V0, self.MAX_IT, self.TOL)
        assert V.shape[0] == self.nb, "reference did not converge"
        return V

    def test_every_nr_algorithm(self):
        Vref = self._reference(trafo=self.TRAFO)
        assert abs(abs(Vref[self.REG_BUS]) - 1.09) > 1e-3, "sanity: bus 9 is no longer held at 1.09"
        names = [nm for nm in ContingencyAnalysisCPP(self.grid).available_algorithm_names()
                 if nm.startswith("NR")]
        assert "NR_SparseLU" in names
        for name in names:
            with self.subTest(name):
                SA = ContingencyAnalysisCPP(self.grid, True)
                SA.change_algorithm(name)
                SA.add_n1(self.nb_line + self.TRAFO)
                SA.handle_disconnected_grid = True
                SA.compute(1.0 * self.V0, self.MAX_IT, self.TOL)
                assert list(SA.converged()) == [True], f"{name}: row reported diverged"
                V = SA.get_voltages()[0]
                assert abs(V[self.LEAF_BUS]) == 0., "the stranded bus reports 0"
                np.testing.assert_allclose(V[self.live], Vref[self.live], rtol=0., atol=1e-6)

    def test_stranded_group_reports_no_reactive_violation(self):
        SA = ContingencyAnalysisCPP(self.grid, True)
        SA.compute_physical_violations = True
        SA.add_n1(self.nb_line + self.TRAFO)
        SA.handle_disconnected_grid = True
        SA.compute(1.0 * self.V0, self.MAX_IT, self.TOL)
        assert list(SA.converged()) == [True]
        on_leaf = [v for v in SA.get_physical_violations()[0]
                   if (str(v.element_type).endswith("BUS") and v.element_id == self.LEAF_BUS) or
                      (str(v.element_type).endswith("GENERATOR") and v.element_id in self.gen_ids)]
        assert on_leaf == [], f"the stranded controllers should report nothing, got {on_leaf}"

    def test_other_rows_unchanged(self):
        # the first controller of every group gets an extra Jacobian slot in this mode:
        # a row that strands nothing must still give the one-at-a-time answer, and the
        # group must still hold bus 9 there
        SA = ContingencyAnalysisCPP(self.grid, True)
        SA.add_multiple_n1([self.MESH_LINE, self.nb_line + self.TRAFO])
        SA.handle_disconnected_grid = True
        SA.compute(1.0 * self.V0, self.MAX_IT, self.TOL)
        assert list(SA.converged()) == [True, True]
        row = [i for i, cont in enumerate(SA.my_defaults()) if list(cont) == [self.MESH_LINE]][0]
        V = SA.get_voltages()[row]
        np.testing.assert_allclose(V, self._reference(line=self.MESH_LINE), rtol=0., atol=1e-6)
        assert abs(abs(V[self.REG_BUS]) - 1.09) <= 1e-6


class TestPartlyStrandedGroup(unittest.TestCase):
    """case14, trafo 3 (buses 6-7) strands bus 7, where a generator regulates a bus
    remotely, together with generator 2 (bus 5) which stays in the main component.

    - the group of bus 9 {generator of bus 7, generator 2}: only one of its controllers
      is stranded. It needs nothing: the live one holds bus 9 alone, exactly as when
      the stranded one is disconnected (one contingency at a time).
    - generator 2 regulating bus 7 itself: the regulated bus is stranded and its
      controller is live. That cannot be solved (one at a time refuses it too): the row
      is skipped (NOT_SIMULATED) instead of running every iteration to a DIVERGENCE.
    """
    MAX_IT = 30
    TOL = 1e-8
    LEAF_BUS = 7
    TRAFO = 3
    MESH_LINE = 0
    LIVE_GEN = 2  # bus 5

    def _grid(self, setup):
        import pandapower.networks as pn
        net = pn.case14()
        net.gen.loc[3, "vm_pu"] = 1.07  # same set-point as generator 2
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        leaf_gen = [gen.id for gen in grid.get_generators() if gen.bus_id == self.LEAF_BUS]
        assert len(leaf_gen) == 1
        setup(grid, leaf_gen[0])
        return grid, leaf_gen[0]

    def _batch(self, grid, conts):
        V0 = grid.ac_pf(np.ones(grid.total_bus(), dtype=complex), self.MAX_IT, self.TOL)
        assert V0.shape[0] == grid.total_bus(), "base case did not converge"
        SA = ContingencyAnalysisCPP(grid, True)
        SA.add_multiple_n1(list(conts))
        SA.handle_disconnected_grid = True
        SA.compute(1.0 * V0, self.MAX_IT, self.TOL)
        rows = {int(cont[0]): i for i, cont in enumerate(SA.my_defaults())}
        return SA, V0, rows

    def _check_partial(self, setup):
        grid, leaf_gen = self._grid(setup)
        nb_line = len(grid.get_lines())
        SA, V0, rows = self._batch(grid, [nb_line + self.TRAFO])
        row = rows[nb_line + self.TRAFO]
        assert SA.converged()[row]
        V = SA.get_voltages()[row]
        # one at a time: the trafo out and the stranded controller with it
        one = grid.copy()
        one.deactivate_trafo(self.TRAFO)
        one.consider_only_main_component(True)
        Vref = one.ac_pf(1.0 * V0, self.MAX_IT, self.TOL)
        assert Vref.shape[0] == grid.total_bus()
        live = [b for b in range(grid.total_bus()) if b != self.LEAF_BUS]
        np.testing.assert_allclose(V[live], Vref[live], rtol=0., atol=1e-8)
        assert abs(abs(V[9]) - 1.07) <= 1e-8, "the live controller still holds bus 9"
        assert V[self.LEAF_BUS] == 0.

    def test_partly_stranded_group_is_solved(self):
        def setup(grid, leaf_gen):
            gen_regulates_bus(grid, leaf_gen, 9)
            gen_regulates_bus(grid, self.LIVE_GEN, 9)
        self._check_partial(setup)

    def test_partly_stranded_group_is_solved_other_order(self):
        # the stranded controller is the group's first one or not, depending on the
        # registration order: both must give the same answer
        def setup(grid, leaf_gen):
            gen_regulates_bus(grid, self.LIVE_GEN, 9)
            gen_regulates_bus(grid, leaf_gen, 9)
        self._check_partial(setup)

    def test_stranded_regulated_bus_is_left_out(self):
        def setup(grid, leaf_gen):
            grid.deactivate_gen(leaf_gen)
            gen_regulates_bus(grid, self.LIVE_GEN, self.LEAF_BUS)
        grid, _ = self._grid(setup)
        nb_line = len(grid.get_lines())
        SA, V0, rows = self._batch(grid, [self.MESH_LINE, nb_line + self.TRAFO])
        row = rows[nb_line + self.TRAFO]
        assert not SA.converged()[row]
        types = [v.violation_type for v in SA.get_violations()[row]]
        assert types == [LimitViolationType.BATCH_UNSUPPORTED], f"expected BATCH_UNSUPPORTED, got {types}"
        assert SA.nb_solved() == 1, "the row left out should not reach the solver (only the mesh row)"
        # the other row is solved as usual
        assert SA.converged()[rows[self.MESH_LINE]]
        # one contingency at a time suspends the control, which the batch does not do yet
        one = grid.copy()
        one.deactivate_trafo(self.TRAFO)
        one.consider_only_main_component(True)
        self.assertEqual(one.get_generators()[self.LIVE_GEN].voltage_regulator_state, VoltageRegulatorState.SUSPENDED)
        Vref = one.ac_pf(1.0 * V0, self.MAX_IT, self.TOL)
        self.assertGreater(len(Vref), 0)
        # ... and its fallback does
        SA.batch_unsupported_fallback = True
        SA.compute(1.0 * V0, self.MAX_IT, self.TOL)
        assert SA.converged()[row]
        live = [b for b in range(grid.total_bus()) if b != self.LEAF_BUS]
        np.testing.assert_allclose(SA.get_voltages()[row][live], Vref[live], rtol=0., atol=1e-8)


class TestContingencySplitMode(unittest.TestCase):
    def setUp(self):
        self.max_it = 30
        self.tol = 1e-8
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pandapower(_build_radial(4))
            self.ref = init_from_pandapower(_build_radial(4, with_island=False))
        self.V0 = np.ones(self.grid.get_bus_vn_kv().shape[0], dtype=complex)
        # reference voltages for the surviving component {0, 1, 2}
        self.Vref = self.ref.ac_pf(np.ones(self.ref.get_bus_vn_kv().shape[0], dtype=complex),
                                   self.max_it, self.tol)
        assert self.Vref.size == 3, "reference powerflow did not converge"

    def _run(self, handle_disconnected):
        SA = ContingencyAnalysisCPP(self.grid)
        SA.add_n1(2)  # disconnect line 2 -> isolates bus 3
        SA.handle_disconnected_grid = handle_disconnected
        SA.compute(1. * self.V0, self.max_it, self.tol)
        return SA.get_voltages().copy()

    def test_default_is_off(self):
        SA = ContingencyAnalysisCPP(self.grid)
        assert SA.handle_disconnected_grid is False

    def test_flag_off_skips_split(self):
        # legacy behaviour: a splitting contingency is not simulated -> all 0.
        v = self._run(False)
        assert np.max(np.abs(v[0])) == 0., f"split contingency should be skipped, got {v[0]}"

    def test_flag_on_solves_main_component(self):
        v = self._run(True)
        # the surviving component {0, 1, 2} matches the reference powerflow
        assert np.max(np.abs(v[0, :3] - self.Vref)) <= 1e-6, \
            f"main component mismatch: {np.max(np.abs(v[0, :3] - self.Vref)):.2e}"
        # the isolated bus 3 is masked -> reported as exactly 0
        assert v[0, 3] == 0., f"masked bus should be 0, got {v[0, 3]}"

    def test_masked_setter_validates_bool(self):
        SA = ContingencyAnalysisCPP(self.grid)
        # the C++ property only accepts a bool; a clean round-trip is enough here
        SA.handle_disconnected_grid = True
        assert SA.handle_disconnected_grid is True
        SA.handle_disconnected_grid = False
        assert SA.handle_disconnected_grid is False

    def test_error_on_non_nr_ac_algorithm(self):
        # the mode requires an NR algorithm: an AC non-NR solver must be rejected
        SA = ContingencyAnalysisCPP(self.grid)
        SA.change_algorithm(AlgorithmType.GaussSeidel)
        SA.add_n1(2)
        SA.handle_disconnected_grid = True
        with self.assertRaises(RuntimeError):
            SA.compute(1. * self.V0, self.max_it, self.tol)

    def test_dc_flag_off_skips_split(self):
        # legacy DC behaviour: a split contingency diverges (no slack reference in the
        # stranded island) and is not stored -> all 0.
        SA = ContingencyAnalysisCPP(self.grid)
        SA.change_algorithm(AlgorithmType.DC_SparseLU)
        SA.add_n1(2)
        SA.handle_disconnected_grid = False
        SA.compute(1. * self.V0, self.max_it, self.tol)
        v = SA.get_voltages()
        assert np.max(np.abs(v[0])) == 0., f"DC split contingency should be skipped, got {v[0]}"

    def test_dc_flag_on_solves_main_component(self):
        # with the flag ON, DC solves the largest component (masking the island).
        SA = ContingencyAnalysisCPP(self.grid)
        SA.change_algorithm(AlgorithmType.DC_SparseLU)
        SA.add_n1(2)
        SA.handle_disconnected_grid = True
        SA.compute(1. * self.V0, self.max_it, self.tol)
        v = SA.get_voltages()[0]
        # the surviving component {0,1,2} matches a DC powerflow on the reference grid
        Vref_dc = self.ref.dc_pf(np.ones(self.ref.get_bus_vn_kv().shape[0], dtype=complex),
                                 self.max_it, self.tol)
        assert np.max(np.abs(np.angle(v[:3]) - np.angle(Vref_dc))) <= 1e-6, \
            f"DC main component mismatch: {np.max(np.abs(np.angle(v[:3]) - np.angle(Vref_dc))):.2e}"
        # the isolated bus 3 is masked -> reported as exactly 0
        assert v[3] == 0., f"masked bus should be 0, got {v[3]}"

    def test_is_grid_connected_no_segfault(self):
        # regression: is_grid_connected_after_contingency() used to segfault because
        # it relied on the (empty) grid-model Ybus. It must now work both standalone
        # (before compute) and after compute, and agree.
        SA = ContingencyAnalysisCPP(self.grid)
        SA.add_n1(2)  # splits the grid (isolates bus 3)
        SA.add_n1(0)  # also splits (isolates {1, 2, 3} from the slack)
        standalone = np.asarray(SA.is_grid_connected_after_contingency())
        assert standalone.shape == (2,)
        assert np.all(standalone == 0), f"both radial cuts disconnect the grid, got {standalone}"
        SA.compute(1. * self.V0, self.max_it, self.tol)
        after = np.asarray(SA.is_grid_connected_after_contingency())
        assert np.array_equal(standalone, after)

    def test_is_grid_connected_dc(self):
        # in DC the connectivity is now reported off the real Bbus (it used to always
        # claim "connected"); both radial cuts disconnect the grid.
        SA = ContingencyAnalysisCPP(self.grid)
        SA.change_algorithm(AlgorithmType.DC_SparseLU)
        SA.add_n1(2)
        SA.add_n1(0)
        standalone = np.asarray(SA.is_grid_connected_after_contingency())
        assert np.all(standalone == 0), f"both radial cuts disconnect the grid, got {standalone}"
        SA.compute(1. * self.V0, self.max_it, self.tol)
        after = np.asarray(SA.is_grid_connected_after_contingency())
        assert np.array_equal(standalone, after)


class TestContingencySplitMultiSlack(unittest.TestCase):
    """Two slacks at the two ends of a line; a contingency strands one of them.

    Topology: ext_grid@0 - 1 - 2 - 3 - ext_grid@4. Disconnecting line 2 (2-3)
    splits it into {0,1,2} (with slack 0) and {3,4} (with slack 4). The largest
    component {0,1,2} is solved; the stranded slack 4 has its weight zeroed.
    """
    def setUp(self):
        self.max_it = 30
        self.tol = 1e-8
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pandapower(self._net(with_island=True))
            self.ref = init_from_pandapower(self._net(with_island=False))
        self.V0 = np.ones(self.grid.get_bus_vn_kv().shape[0], dtype=complex)
        self.Vref = self.ref.ac_pf(np.ones(self.ref.get_bus_vn_kv().shape[0], dtype=complex),
                                   self.max_it, self.tol)
        assert self.Vref.size == 3

    @staticmethod
    def _net(with_island):
        net = pp.create_empty_network(sn_mva=1.)
        nb = 5 if with_island else 3
        for _ in range(nb):
            pp.create_bus(net, vn_kv=20.)
        pp.create_ext_grid(net, 0, vm_pu=1.0)
        _line(net, 0, 1)   # line 0
        _line(net, 1, 2)   # line 1
        pp.create_load(net, 1, p_mw=1.0, q_mvar=0.2)
        pp.create_load(net, 2, p_mw=1.0, q_mvar=0.2)
        if with_island:
            _line(net, 2, 3)   # line 2 (splits the grid)
            _line(net, 3, 4)   # line 3
            pp.create_ext_grid(net, 4, vm_pu=1.0)   # second slack, stranded by the split
            pp.create_load(net, 3, p_mw=1.0, q_mvar=0.2)
        return net

    def test_stranded_slack_is_masked(self):
        SA = ContingencyAnalysisCPP(self.grid)
        SA.add_n1(2)  # isolates {3, 4} (which holds the second slack)
        SA.handle_disconnected_grid = True
        SA.compute(1. * self.V0, self.max_it, self.tol)
        v = SA.get_voltages()
        # surviving component {0,1,2} solved with slack 0 absorbing everything;
        # the reference grid keeps only slack 0, so the voltages must match.
        assert np.max(np.abs(v[0, :3] - self.Vref)) <= 1e-6, \
            f"main component mismatch: {np.max(np.abs(v[0, :3] - self.Vref)):.2e}"
        # the stranded island {3, 4} is masked -> reported as 0
        assert np.max(np.abs(v[0, 3:5])) == 0., f"masked island should be 0, got {v[0, 3:5]}"

    def test_stranded_slack_is_masked_dc(self):
        # same in DC: the stranded second slack's weight is zeroed, the live slack 0
        # absorbs the imbalance and the island is reported as 0.
        SA = ContingencyAnalysisCPP(self.grid)
        SA.change_algorithm(AlgorithmType.DC_SparseLU)
        SA.add_n1(2)
        SA.handle_disconnected_grid = True
        SA.compute(1. * self.V0, self.max_it, self.tol)
        v = SA.get_voltages()
        Vref_dc = self.ref.dc_pf(np.ones(self.ref.get_bus_vn_kv().shape[0], dtype=complex),
                                 self.max_it, self.tol)
        assert np.max(np.abs(np.angle(v[0, :3]) - np.angle(Vref_dc))) <= 1e-6, \
            f"DC main component mismatch: {np.max(np.abs(np.angle(v[0, :3]) - np.angle(Vref_dc))):.2e}"
        assert np.max(np.abs(v[0, 3:5])) == 0., f"masked island should be 0, got {v[0, 3:5]}"


class TestContingencySplitCase14(unittest.TestCase):
    """Integration test on l2rpn_case14_sandbox: enabling the mode must leave the
    connected contingencies bit-identical and additionally solve at least one of
    the contingencies that split the grid (skipped when the mode is off)."""
    def setUp(self):
        import grid2op
        from lightsim2grid import LightSimBackend
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.env = grid2op.make("l2rpn_case14_sandbox", test=True, backend=LightSimBackend())
        self.env.reset(seed=0, options={"time serie id": 0})
        self.nb_sub = self.env.n_sub

    def tearDown(self):
        self.env.close()

    def _voltages(self, handle_disconnected, algorithm=None):
        SA = ContingencyAnalysisCPP(self.env.backend._grid)
        if algorithm is not None:
            SA.change_algorithm(algorithm)
        SA.add_all_n1()
        SA.handle_disconnected_grid = handle_disconnected
        SA.compute(self.env.backend.V, self.env.backend.max_it, self.env.backend.tol)
        return SA.get_voltages().copy()

    def test_regression_and_new_contingencies(self):
        voff = self._voltages(False)
        von = self._voltages(True)
        nb_sub = self.nb_sub

        # contingencies solved when the mode is OFF (connected, converged) must be
        # bit-identical when the mode is ON (their masked set is empty)
        off_solved = np.array([np.any(np.abs(voff[i, :nb_sub]) > 1e-9) for i in range(voff.shape[0])])
        assert off_solved.any(), "sanity: some contingencies should be solved with the mode off"
        assert np.max(np.abs(von[off_solved] - voff[off_solved])) == 0., \
            "connected contingencies must be unchanged when the mode is enabled"

        # at least one contingency skipped when OFF is now solved on its largest
        # connected component when ON
        newly_solved = [i for i in range(voff.shape[0])
                        if (not off_solved[i]) and np.any(np.abs(von[i, :nb_sub]) > 1e-9)]
        assert len(newly_solved) >= 1, "the mode should solve at least one split contingency"

        for i in newly_solved:
            vm = np.abs(von[i, :nb_sub])
            live = vm[vm > 1e-9]
            assert np.all(np.isfinite(von[i, :nb_sub])), f"cont {i}: non-finite voltage"
            assert live.min() > 0.5 and live.max() < 1.5, \
                f"cont {i}: unrealistic voltages on the live component [{live.min()}, {live.max()}]"
            assert np.sum(vm <= 1e-9) >= 1, f"cont {i}: expected at least one masked (0) bus"

    def test_regression_and_new_contingencies_dc(self):
        # same as above but with the DC solver
        voff = self._voltages(False, algorithm=AlgorithmType.DC_SparseLU)
        von = self._voltages(True, algorithm=AlgorithmType.DC_SparseLU)
        nb_sub = self.nb_sub

        # contingencies solved when the mode is OFF must be bit-identical when ON
        off_solved = np.array([np.any(np.abs(voff[i, :nb_sub]) > 1e-9) for i in range(voff.shape[0])])
        assert off_solved.any(), "sanity: some DC contingencies should be solved with the mode off"
        assert np.max(np.abs(von[off_solved] - voff[off_solved])) == 0., \
            "connected DC contingencies must be unchanged when the mode is enabled"

        # at least one split contingency (skipped when OFF) is now solved on its
        # largest connected component
        newly_solved = [i for i in range(voff.shape[0])
                        if (not off_solved[i]) and np.any(np.abs(von[i, :nb_sub]) > 1e-9)]
        assert len(newly_solved) >= 1, "the DC mode should solve at least one split contingency"
        for i in newly_solved:
            assert np.all(np.isfinite(von[i, :nb_sub])), f"DC cont {i}: non-finite voltage"
            assert np.sum(np.abs(von[i, :nb_sub]) <= 1e-9) >= 1, \
                f"DC cont {i}: expected at least one masked (0) bus"


class TestContingencySplitReferenceSlack(unittest.TestCase):
    """The reference slack of the "handle disconnected grid" mode, on a grid whose
    gridmodel and solver bus numberings differ.

    Topology: buses 0, 1, 2 out of service (so solver id = gridmodel id - 3), a meshed
    core 3..7 with the ext_grid on bus 5 (solver 2) and a generator on bus 3, and a leaf
    bus 8 (solver 5) with a generator, connected by line 7 only. Every generator takes
    part in the distributed slack.

    The reference used to be chosen mixing both numberings: gridmodel bus 5 (a slack
    bus) was checked against the weight and the strand status of SOLVER bus 5 (the
    leaf), so it was picked, and line 7 (which strands the leaf) was skipped. Its pick
    did not even reach the solver, which kept its own reference.
    """
    MAX_IT = 30
    TOL = 1e-10
    LEAF_BUS = 8
    BIG_SLACK_BUS = 3
    LEAF_LINE = 7
    MESH_LINE = 0  # 3-4: the grid stays in one piece

    @staticmethod
    def _net():
        net = pp.create_empty_network(sn_mva=100.)
        for bus_id in range(9):
            pp.create_bus(net, vn_kv=20., in_service=bus_id >= 3)
        for f, t in [(3, 4), (4, 5), (5, 6), (6, 3), (4, 6), (6, 7), (7, 3), (7, 8)]:
            _line(net, f, t)
        pp.create_ext_grid(net, 5, vm_pu=1.0)
        pp.create_gen(net, 3, p_mw=1.0, vm_pu=1.0)
        pp.create_gen(net, 8, p_mw=2.0, vm_pu=1.0)
        for bus_id in (4, 6, 7):
            pp.create_load(net, bus_id, p_mw=1.5, q_mvar=0.3)
        return net

    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pandapower(self._net())
        # the generator of bus 3 has the largest weight: it is the automatic choice
        # (stranded by no contingency, then the largest weight)
        for gen in self.grid.get_generators():
            join_slack_gen(self.grid, gen.id, 2. if gen.bus_id == self.BIG_SLACK_BUS else 1.)
        self.nb_bus = self.grid.get_bus_vn_kv().shape[0]
        self.V0 = np.ones(self.nb_bus, dtype=complex)
        assert self.grid.ac_pf(1. * self.V0, self.MAX_IT, self.TOL).shape[0] > 0
        # the numbering this test is about: if it changes, the test must be rewritten
        me2s = np.asarray(self.grid.id_me_to_ac_solver())
        s2me = np.asarray(self.grid.id_ac_solver_to_me())
        assert not np.array_equal(s2me, np.arange(s2me.shape[0])), "numberings should differ"
        slack_me = set(np.asarray(self.grid.get_slack_ids()).tolist())
        assert slack_me == {3, 5, self.LEAF_BUS}, f"unexpected slack buses {slack_me}"
        assert me2s[self.LEAF_BUS] == 5, "the gridmodel id of a slack bus (5) should be the solver id of the leaf"
        self.v_angles = np.linspace(0.01, 0.09, self.nb_bus)  # a distinct angle per bus
        self.V_ang = np.exp(1j * self.v_angles)

    def _analysis(self, grid=None, conts=(LEAF_LINE, MESH_LINE), algorithm=None):
        SA = ContingencyAnalysisCPP(self.grid if grid is None else grid, True)
        if algorithm is not None:
            SA.change_algorithm(algorithm)
        SA.handle_disconnected_grid = True
        SA.prebalance_active_power = True
        SA.add_multiple_n1(list(conts))
        return SA

    @staticmethod
    def _not_simulated(SA, row):
        return any(v.violation_type == LimitViolationType.NOT_SIMULATED for v in SA.get_violations()[row])

    def _row_of(self, SA, line_id):
        rows = [i for i, cont in enumerate(SA.my_defaults()) if list(cont) == [line_id]]
        assert len(rows) == 1
        return rows[0]

    def test_island_with_slack_gen_is_solved(self):
        SA = self._analysis()
        SA.compute(1. * self.V0, self.MAX_IT, self.TOL)
        row = self._row_of(SA, self.LEAF_LINE)
        assert SA.converged()[row], "the contingency islanding the leaf slack generator should be solved"
        assert not self._not_simulated(SA, row)
        v_batch = SA.get_voltages()[row]
        assert v_batch[self.LEAF_BUS] == 0., "the islanded leaf should be reported as 0"

        # same as one contingency at a time
        one = self.grid.copy()
        one.deactivate_powerline(self.LEAF_LINE)
        one.consider_only_main_component(True)
        v_one = one.ac_pf(1. * self.V0, self.MAX_IT, self.TOL)
        assert v_one.shape[0] > 0
        live = np.arange(3, self.LEAF_BUS)
        # the two may use another reference bus: compare the angles relative to bus 3
        rel_batch = v_batch[live] * np.conj(v_batch[3]) / np.abs(v_batch[3])
        rel_one = v_one[live] * np.conj(v_one[3]) / np.abs(v_one[3])
        assert np.max(np.abs(rel_batch - rel_one)) <= 1e-6, \
            f"batch / one at a time mismatch: {np.max(np.abs(rel_batch - rel_one)):.2e}"

    def test_island_with_slack_gen_is_solved_dc(self):
        SA = self._analysis(algorithm=AlgorithmType.DC_SparseLU)
        SA.compute(1. * self.V0, self.MAX_IT, self.TOL)
        row = self._row_of(SA, self.LEAF_LINE)
        assert SA.converged()[row], "DC: the contingency islanding the leaf slack generator should be solved"
        assert not self._not_simulated(SA, row)
        assert SA.get_voltages()[row][self.LEAF_BUS] == 0.

    def test_pick_reference_slack_is_not_stranded(self):
        """the automatic choice: a bus the fewest rows strand, the grid's own angle reference
        among them (the ext_grid's bus here, which no row strands)"""
        SA = self._analysis()
        ref = SA.pick_angle_ref_bus()
        assert ref != self.LEAF_BUS, "the leaf is stranded by a contingency, it should not be picked"
        assert self.grid.get_angle_ref_bus() == 5
        assert ref == 5, f"expected the grid's angle reference (5, not stranded), got {ref}"

    def test_pick_reference_slack_any_bus(self):
        """the candidates are every bus, not only the slack buses: with the leaf's generator the
        only one that can join, the choice is the grid's rule among the buses no row strands, which
        picks a bus without any unit (the most meshed). The grid's own reference is on the leaf,
        which a row strands."""
        for gen in self.grid.get_generators():
            if gen.bus_id != self.LEAF_BUS:
                leave_slack_gen(self.grid, gen.id)
        self.grid.adopt_angle_ref_bus(self.LEAF_BUS)
        SA = self._analysis()
        ref = SA.pick_angle_ref_bus()
        assert ref != self.LEAF_BUS
        one = self.grid.copy()
        one.deactivate_powerline(self.LEAF_LINE)
        one.consider_only_main_component(False)
        assert ref == one.get_angle_ref_bus(), f"expected the rule's choice {one.get_angle_ref_bus()}, got {ref}"
        assert all(gen.bus_id != ref for gen in self.grid.get_generators())

    def test_reference_used_by_solver(self):
        # the NR keeps the angle of its reference bus at its starting value
        SA = self._analysis()
        SA.init_from_n_powerflow = False
        ref = SA.pick_angle_ref_bus()
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        for row in range(len(SA.my_defaults())):
            assert SA.converged()[row]
            v = SA.get_voltages()[row]
            assert abs(np.angle(v[ref]) - self.v_angles[ref]) <= 1e-12, \
                f"row {row}: bus {ref} (pick_angle_ref_bus) is not the reference of the solver"

    def test_forced_reference_is_respected(self):
        self.grid.set_angle_ref_bus(self.LEAF_BUS)
        SA = self._analysis()
        SA.init_from_n_powerflow = False
        # pick_angle_ref_bus stays a suggestion: the automatic choice
        assert SA.pick_angle_ref_bus() != self.LEAF_BUS
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        # the forced reference is kept for the whole batch: the contingency stranding it is skipped
        row_leaf = self._row_of(SA, self.LEAF_LINE)
        assert not SA.converged()[row_leaf]
        assert self._not_simulated(SA, row_leaf)
        assert SA.get_batch_unsupported_reasons()[row_leaf] == ""
        # ... and it is the reference of the other ones
        row_mesh = self._row_of(SA, self.MESH_LINE)
        assert SA.converged()[row_mesh]
        v = SA.get_voltages()[row_mesh]
        assert abs(np.angle(v[self.LEAF_BUS]) - self.v_angles[self.LEAF_BUS]) <= 1e-12, \
            "the forced reference should be the reference of the solver"
        assert SA.get_angle_ref_bus() == self.LEAF_BUS
        assert SA.get_row_angle_ref_bus()[row_mesh] == self.LEAF_BUS
        assert SA.get_row_angle_ref_bus()[row_leaf] == -1, "no solution, no reference"

    # ---- the fallback solves the contingencies that strand the reference ------------
    def _one_off(self, grid, line_id, V0):
        """the contingency solved alone, as the fallback does it: (voltages, report)"""
        one = grid.copy()
        one.deactivate_powerline(line_id)
        report = one.consider_only_main_component(False)
        V = one.ac_pf(1. * V0, self.MAX_IT, self.TOL)
        assert V.shape[0] > 0
        return V, report

    def _check_leaf_row_solved(self, SA, grid):
        """the leaf row, which strands the batch's reference (the leaf), is solved by the
        fallback with the reference the one-off solve gives its main component"""
        row_leaf = self._row_of(SA, self.LEAF_LINE)
        row_mesh = self._row_of(SA, self.MESH_LINE)
        assert SA.get_angle_ref_bus() == self.LEAF_BUS
        assert SA.converged()[row_leaf], "the fallback should solve the row stranding the reference"
        assert not self._not_simulated(SA, row_leaf)
        assert "strands the angle reference bus" in SA.get_batch_unsupported_reasons()[row_leaf]
        V_one, report = self._one_off(grid, self.LEAF_LINE, self.V_ang)
        assert report.angle_ref_moved
        row_ref = SA.get_row_angle_ref_bus()[row_leaf]
        assert row_ref == report.angle_ref_bus
        assert row_ref not in (-1, self.LEAF_BUS)
        # its angles are measured from that bus: it keeps its starting angle
        v = SA.get_voltages()[row_leaf]
        assert abs(np.angle(v[row_ref]) - self.v_angles[row_ref]) <= 1e-12
        assert v[self.LEAF_BUS] == 0., "the islanded leaf should be reported as 0"
        live = np.arange(3, self.LEAF_BUS)
        assert np.max(np.abs(v[live] - V_one[live])) <= 1e-8, "fallback row / one-off solve mismatch"
        # the other rows keep the batch's reference, the reason of none of them changes
        assert SA.get_row_angle_ref_bus()[row_mesh] == self.LEAF_BUS
        assert SA.get_batch_unsupported_reasons()[row_mesh] == ""
        return row_leaf

    def _fallback_analysis(self, grid=None):
        SA = self._analysis(grid)
        SA.init_from_n_powerflow = False
        # without outer loops, the fallback does not reproduce prebalance_active_power (see
        # test_fallback_refused_with_redistribute_slack)
        SA.prebalance_active_power = False
        SA.batch_unsupported_fallback = True
        return SA

    def test_fallback_solves_row_stranding_forced_reference(self):
        self.grid.set_angle_ref_bus(self.LEAF_BUS)
        SA = self._fallback_analysis()
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        self._check_leaf_row_solved(SA, self.grid)

    def test_batch_solves_row_stranding_the_only_unit(self):
        # the leaf generator is the only one that can join: the batch takes a reference no row
        # strands, and solves the leaf row itself, where nothing is left to take the balancing
        for gen in self.grid.get_generators():
            if gen.bus_id != self.LEAF_BUS:
                leave_slack_gen(self.grid, gen.id)
        assert user_angle_ref_bus(self.grid) == -1
        SA = self._fallback_analysis()
        ref = SA.pick_angle_ref_bus()
        assert ref != self.LEAF_BUS
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        assert SA.get_angle_ref_bus() == ref
        row_leaf = self._row_of(SA, self.LEAF_LINE)
        assert SA.converged()[row_leaf]
        assert SA.get_batch_unsupported_reasons()[row_leaf] == ""
        assert SA.get_row_angle_ref_bus()[row_leaf] == ref
        assert SA.get_row_errors()[row_leaf] == ErrorType.ActivePowerUnbalanced
        assert SA.get_violations()[row_leaf][0].violation_type == LimitViolationType.ACTIVE_POWER_UNBALANCED
        assert SA.get_voltages()[row_leaf][self.LEAF_BUS] == 0.
        # the same mismatch as a one-off solve of its main component
        one = self.grid.copy()
        one.deactivate_powerline(self.LEAF_LINE)
        one.consider_only_main_component(False)
        assert one.ac_pf(1. * self.V0, self.MAX_IT, self.TOL).shape[0] > 0
        assert abs(SA.get_active_power_mismatch()[row_leaf] - one.get_active_power_mismatch()) <= 1e-6

    def test_fallback_toggled_off_skips_again(self):
        self.grid.set_angle_ref_bus(self.LEAF_BUS)
        SA = self._fallback_analysis()
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        row_leaf = self._row_of(SA, self.LEAF_LINE)
        assert SA.converged()[row_leaf]
        SA.batch_unsupported_fallback = False
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        assert not SA.converged()[row_leaf]
        assert self._not_simulated(SA, row_leaf)
        assert SA.get_batch_unsupported_reasons()[row_leaf] == ""
        assert SA.get_row_angle_ref_bus()[row_leaf] == -1
        SA.batch_unsupported_fallback = True
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        self._check_leaf_row_solved(SA, self.grid)

    def test_fallback_refused_with_redistribute_slack(self):
        # prebalance_active_power without outer loops: the fallback does not run the row, which
        # is then reported as the rows the batch does not support are
        self.grid.set_angle_ref_bus(self.LEAF_BUS)
        SA = self._fallback_analysis()
        SA.prebalance_active_power = True
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        row_leaf = self._row_of(SA, self.LEAF_LINE)
        assert not SA.converged()[row_leaf]
        assert [v.violation_type for v in SA.get_violations()[row_leaf]] == [LimitViolationType.BATCH_UNSUPPORTED]
        reason = SA.get_batch_unsupported_reasons()[row_leaf]
        assert "strands the angle reference bus" in reason and "did not run it" in reason
        assert SA.get_row_angle_ref_bus()[row_leaf] == -1

    def test_fallback_does_not_run_in_dc(self):
        self.grid.set_angle_ref_bus(self.LEAF_BUS)
        SA = self._analysis(algorithm=AlgorithmType.DC_SparseLU)
        SA.batch_unsupported_fallback = True
        SA.compute(1. * self.V_ang, self.MAX_IT, self.TOL)
        row_leaf = self._row_of(SA, self.LEAF_LINE)
        assert not SA.converged()[row_leaf]
        assert self._not_simulated(SA, row_leaf)
        assert SA.get_row_angle_ref_bus()[row_leaf] == -1

    def test_copy_keeps_forced_reference(self):
        self.grid.set_angle_ref_bus(self.LEAF_BUS)
        assert user_angle_ref_bus(self.grid.copy()) == self.LEAF_BUS


if __name__ == "__main__":
    unittest.main()
