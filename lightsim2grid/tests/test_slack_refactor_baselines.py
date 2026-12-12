# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Regression baselines of the slack handling refactor, written before it.

``docs/dev_notes/slack_handling_refactor.md`` ("Regression baselines, written first") lists the
edge cases met while preparing the refactor. Each class below is one of them, numbered as in the
note. A test pins what the code does today:

- where the refactor keeps that behaviour, the test must keep passing as it is;
- where the refactor changes it, the test's docstring carries a ``SLACK REFACTOR:`` line stating
  the expected new behaviour, so that the change is a deliberate edit of the test and not a
  surprise. ``grep "SLACK REFACTOR"`` lists them.

Two cases have no class here: they are pinned elsewhere, by tests that already existed:

- case 9, several pandapower ``ext_grid`` against ``pp.runpp`` with ``NRSing_*``:
  ``test_multi_slack.py`` (``test_ac_solver``);
- case 12, only the slack unit flagged (#269):
  ``test_outer_loops.TestDistributedSlack.test_run_without_participant``.

Case 11, every unit that can join the slack on the reference bus (#336), is pinned in both
places: with OpenLoadFlow by ``test_outer_loops.TestDistributedSlack.test_units_on_the_slack_bus_take_part``
and ``test_outer_loops.TestDistributedSlack.test_issue_336``, and here by
``TestCase11UnitsOnTheReferenceBus``, which adds the batch and a grid without pypowsybl.

Case 1 compares against results stored in ``slack_refactor_baselines.npz``, computed by this
module's ``_plain_results`` on the tree the baselines were written on. They are today's
behaviour, not a ground truth: regenerate them (``python test_slack_refactor_baselines.py
--regenerate``) only for a change that is meant to move the numbers, and say so in its commit.
"""

import copy
import os
import pickle
import sys
import tempfile
import unittest
import warnings

import numpy as np
import pandapower as pp
import pandapower.networks as pn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

with warnings.catch_warnings():
    warnings.filterwarnings("ignore")
    from lightsim2grid.network import init_from_pandapower
    from lightsim2grid.lightsim2grid_cpp import ContingencyAnalysisCPP, LSGrid
    from lightsim2grid.algorithm import AlgorithmType, ErrorType, DistributedSlack, OuterLoopStatus

try:
    from lightsim2grid.algorithm import NROuter_KLU  # noqa: F401
    _LS = "KLU"
except ImportError:
    _LS = "SparseLU"


def _algo(family):
    """the AlgorithmType of `family` ("NR", "NRSing", "FDPF_XB", "FDPF_BX", "DC") on the
    linear solver this build has"""
    return getattr(AlgorithmType, f"{family}_{_LS}")


OUTER = f"NROuter_{_LS}"
DIST = f"NROuterDist_{_LS}"

_MAX_IT = 30
_TOL = 1e-10
_FIXTURE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "slack_refactor_baselines.npz")

# case14 (pandapower): the ext_grid is generator 4, on bus 0, the only slack unit as loaded;
# generator 3 stands on bus 7, a leaf reached through a single transformer
_EXT_GRID_GEN = 4
_EXT_GRID_BUS = 0
_LEAF_GEN = 3
_LEAF_BUS = 7


def _case14(**kwargs):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        return init_from_pandapower(pn.case14(), **kwargs)


def _v0(grid):
    return np.full(grid.total_bus(), grid.get_init_vm_pu() + 0j)


def _ac(grid, max_it=_MAX_IT):
    return grid.ac_pf(_v0(grid), max_it, _TOL)


def _rel_angles(V, bus=0):
    """the angles measured from `bus`: what does not depend on which bus holds the reference"""
    return np.angle(V) - np.angle(V[bus])


def _bus_p_injection_mw(grid, V):
    """the active power injected at every solver bus by the network itself (V . conj(Ybus V))"""
    ybus = grid.get_Ybus_solver()
    return (V * np.conj(ybus @ V)).real * grid.get_sn_mva()


# ---------------------------------------------------------------------------------------------
# case 1: plain grids, results unchanged to floating-point noise
# ---------------------------------------------------------------------------------------------
def _plain_configs():
    """(name, grid factory, algorithm families) of every configuration case 1 pins.

    NRSing_* only where the grid has a single slack unit: with several, it is the fixed-phasor
    model the refactor keeps as an explicit opt-in (case 9), not the slack the others solve."""
    def pandapower_grid(net_fun, distributed):
        def make():
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                grid = init_from_pandapower(net_fun())
            if distributed:
                # every generator, weighted by its maximum output where it has one
                for gen in grid.get_generators():
                    weight = gen.max_p_mw if np.isfinite(gen.max_p_mw) and gen.max_p_mw > 0. else 100.
                    grid.add_gen_slackbus(gen.id, weight)
            return grid
        return make

    single = ("NR", "NRSing", "FDPF_XB", "FDPF_BX", "DC")
    several = ("NR", "FDPF_XB", "FDPF_BX", "DC")
    res = [("case14_single", pandapower_grid(pn.case14, False), single),
           ("case14_distributed", pandapower_grid(pn.case14, True), several),
           ("case118_single", pandapower_grid(pn.case118, False), single),
           ("case118_distributed", pandapower_grid(pn.case118, True), several)]
    try:
        import pypowsybl.network as pypowsybl_network
        from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
    except ImportError:
        return res

    def iidm_grid():
        # OpenLoadFlow's participants as the loader sets them: a distributed slack of its own
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            return init_from_pypowsybl(pypowsybl_network.create_ieee118())
    res.append(("iidm_ieee118", iidm_grid, several))
    return res


def _plain_results():
    """{key: array} of every configuration of `_plain_configs`: the voltages, angles measured
    from bus 0, and the generators' active power"""
    res = {}
    for name, make, families in _plain_configs():
        for family in families:
            grid = make()
            grid.change_algorithm(_algo(family))
            if family == "DC":
                V = grid.dc_pf(_v0(grid), _MAX_IT, _TOL)
            else:
                V = _ac(grid, 100 if family.startswith("FDPF") else _MAX_IT)
            if V.shape[0] == 0:
                raise RuntimeError(f"{name} / {family} did not converge: {grid.get_algo().get_error()}")
            key = f"{name}/{family}"
            res[key + "/vm"] = np.abs(V)
            res[key + "/va"] = _rel_angles(V)
            res[key + "/gen_p"] = np.array(grid.get_gen_res()[0])
    return res


class TestCase01PlainGrids(unittest.TestCase):
    """Case 1: pandapower case14 and case118 (single and distributed slack) and an iidm grid,
    solved by NR_*, NRSing_*, FDPF and DC: the results do not move."""

    @classmethod
    def setUpClass(cls):
        if not os.path.exists(_FIXTURE):
            raise unittest.SkipTest(f"{_FIXTURE} is missing")
        with np.load(_FIXTURE) as data:
            cls.expected = {key: data[key] for key in data.files}

    def test_results_unchanged(self):
        computed = _plain_results()
        for key, value in sorted(computed.items()):
            if key not in self.expected:
                # the iidm grid when pypowsybl is installed here and was not there
                continue
            with self.subTest(key=key):
                expected = self.expected[key]
                self.assertEqual(value.shape, expected.shape)
                # floating-point noise of a solve converged to 1e-10 is far below these
                atol = 1e-5 if key.endswith("/gen_p") else 1e-7
                np.testing.assert_allclose(value, expected, rtol=0., atol=atol)

    def test_every_configuration_is_pinned(self):
        """the fixture covers every configuration this build can solve, the iidm one aside when
        pypowsybl is not installed"""
        computed_keys = {key for name, _, families in _plain_configs() for key in
                         (f"{name}/{family}/vm" for family in families)}
        missing = {key for key in computed_keys if key not in self.expected}
        self.assertEqual(missing, set())


# ---------------------------------------------------------------------------------------------
# case 2: tripping the only unit of the slack
# ---------------------------------------------------------------------------------------------
class TestCase02OnlySlackUnitTripped(unittest.TestCase):
    """Case 2 (cause 7 of the note): case14's ext_grid is the only slack unit, and it is tripped.
    One physical situation, three answers today."""

    def setUp(self):
        self.grid = _case14()
        gens = self.grid.get_generators()
        self.assertEqual([gen.id for gen in gens if gen.is_slack], [_EXT_GRID_GEN])
        self.assertEqual(gens[_EXT_GRID_GEN].bus_id, _EXT_GRID_BUS)
        self.assertEqual([gen.id for gen in gens if gen.bus_id == _EXT_GRID_BUS], [_EXT_GRID_GEN])

    def _phantom_mw(self, grid, V):
        """what the network injects at the reference bus, where nothing is connected any more"""
        return _bus_p_injection_mw(grid, V)[_EXT_GRID_BUS]

    def test_nr_single_solve_fails(self):
        """NR_* fails: the slack weights sum to zero and are divided by it.

        SLACK REFACTOR: converges, and reports ErrorType.ActivePowerUnbalanced with the
        imbalance as active_power_mismatch on angle_ref_bus."""
        grid = self.grid.copy()
        grid.change_algorithm(_algo("NR"))
        grid.deactivate_gen(_EXT_GRID_GEN)
        V = _ac(grid)
        self.assertEqual(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_error(), ErrorType.InifiniteValue)

    def test_nrsing_single_solve_puts_the_imbalance_on_the_empty_bus(self):
        """NRSing_* converges, the whole imbalance injected at the reference bus, which has
        nothing connected any more; the tripped unit reports 0 MW and nothing says it.

        SLACK REFACTOR: ErrorType.ActivePowerUnbalanced, the same injection reported as
        active_power_mismatch."""
        grid = self.grid.copy()
        grid.change_algorithm(_algo("NRSing"))
        grid.deactivate_gen(_EXT_GRID_GEN)
        V = _ac(grid)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(grid.get_algo().get_error(), ErrorType.NoError)
        self.assertEqual(grid.get_gen_res()[0][_EXT_GRID_GEN], 0.)
        loads = float(np.sum(grid.get_loads_res()[0]))
        others = float(np.sum(grid.get_gen_res()[0]))
        # more than the loads minus the other units' production: the losses on top
        self.assertGreater(self._phantom_mw(grid, V), loads - others)

    def _batch(self, family, physical=False):
        ca = ContingencyAnalysisCPP(self.grid)
        ca.change_algorithm(_algo(family))
        if physical:
            ca.compute_physical_violations = True
        ca.add_contingency_gen([_EXT_GRID_GEN])
        ca.compute(_v0(self.grid), _MAX_IT, _TOL)
        return ca

    def test_batch_row_puts_the_imbalance_on_the_empty_bus(self):
        """A batch row tripping the unit converges with NR_* and NRSing_* alike, the imbalance
        on the reference bus, as NRSing_* solved one-off.

        SLACK REFACTOR: the row reports LimitViolationType.ActivePowerUnbalanced."""
        grid = self.grid.copy()
        grid.change_algorithm(_algo("NRSing"))
        grid.deactivate_gen(_EXT_GRID_GEN)
        V_one_off = _ac(grid)
        self.assertGreater(V_one_off.shape[0], 0)
        for family in ("NR", "NRSing"):
            with self.subTest(algo=family):
                ca = self._batch(family)
                self.assertEqual(list(ca.converged_mask()), [True])
                self.assertEqual(list(ca.get_row_errors()), [ErrorType.NoError])
                self.assertEqual(int(ca.get_ref_slack_bus()), _EXT_GRID_BUS)
                V = ca.get_voltages()[0]
                np.testing.assert_allclose(np.abs(V), np.abs(V_one_off), rtol=0., atol=1e-8)
                np.testing.assert_allclose(_rel_angles(V), _rel_angles(V_one_off), rtol=0., atol=1e-8)
                # (read through the one-off grid's Ybus: the same buses, and it has solved)
                self.assertAlmostEqual(self._phantom_mw(grid, V), self._phantom_mw(grid, V_one_off), places=5)

    def test_physical_violations_say_nothing(self):
        """Not even compute_physical_violations flags it.

        SLACK REFACTOR: an ActivePowerUnbalanced entry."""
        for family in ("NR", "NRSing"):
            with self.subTest(algo=family):
                ca = self._batch(family, physical=True)
                self.assertEqual(list(ca.converged_mask()), [True])
                self.assertEqual(list(ca.get_physical_violations()[0]), [])


# ---------------------------------------------------------------------------------------------
# case 3: every generator tripped in turn, batch against single solves
# ---------------------------------------------------------------------------------------------
class TestCase03EveryGeneratorTripped(unittest.TestCase):
    """Case 3: a distributed slack over every generator of case14, each tripped in turn, the
    reference's own unit included: every batch row is the single solve of its own grid."""

    def test_batch_matches_single_solves(self):
        grid = _case14()
        nb_gen = len(grid.get_generators())
        for gen_id in range(nb_gen):
            grid.add_gen_slackbus(gen_id, 1.)
        # the synchronous condenser produces something, so that tripping it loses power
        grid.change_p_gen(_LEAF_GEN, 30.)
        ca = ContingencyAnalysisCPP(grid)
        for gen_id in range(nb_gen):
            ca.add_contingency_gen([gen_id])
        ca.compute(_v0(grid), _MAX_IT, _TOL)
        self.assertEqual(list(ca.converged_mask()), [True] * nb_gen)
        Vs = ca.get_voltages()
        for gen_id in range(nb_gen):
            with self.subTest(tripped=gen_id):
                one_off = grid.copy()
                one_off.deactivate_gen(gen_id)
                V = _ac(one_off)
                self.assertGreater(V.shape[0], 0)
                np.testing.assert_allclose(np.abs(Vs[gen_id]), np.abs(V), rtol=0., atol=1e-9)
                np.testing.assert_allclose(_rel_angles(Vs[gen_id]), _rel_angles(V), rtol=0., atol=1e-9)
                # the tripped unit takes nothing, the others share what it produced
                p = one_off.get_gen_res()[0]
                self.assertEqual(p[gen_id], 0.)
                self.assertGreater(np.sum(p), np.sum(one_off.get_loads_res()[0]))


# ---------------------------------------------------------------------------------------------
# case 4: a batch row stranding the reference
# ---------------------------------------------------------------------------------------------
class TestCase04ReferenceStranded(unittest.TestCase):
    """Case 4: the only slack unit stands on a leaf behind a single transformer; the row opening
    that transformer strands the reference. The batch does not simulate it, today and after the
    refactor; with batch_unsupported_fallback the row is solved one at a time on its main
    component, as today."""

    def setUp(self):
        self.grid = _case14()
        self.grid.remove_gen_slackbus(_EXT_GRID_GEN)
        self.grid.add_gen_slackbus(_LEAF_GEN, 1.)
        self.grid.change_p_gen(_LEAF_GEN, 40.)
        self.assertGreater(_ac(self.grid).shape[0], 0)
        self.assertEqual(list(self.grid.get_slack_ids()), [_LEAF_BUS])
        nb_line = len(self.grid.get_lines())
        leaf = [nb_line + trafo.id for trafo in self.grid.get_trafos() if _LEAF_BUS in (trafo.bus1_id, trafo.bus2_id)]
        self.assertEqual(len(leaf), 1)
        self.leaf_branch = leaf[0]

    def _ca(self, handle, fallback):
        ca = ContingencyAnalysisCPP(self.grid)
        # (before the contingencies: changing this flag clears them)
        ca.compute_limit_violations = True
        ca.handle_disconnected_grid = handle
        ca.batch_unsupported_fallback = fallback
        ca.add_n1(0)  # a line that strands nothing, for comparison
        ca.add_n1(self.leaf_branch)
        ca.compute(_v0(self.grid), _MAX_IT, _TOL)
        rows = {tuple(cont[0]): k for k, cont in enumerate(ca.my_contingencies())}
        self.assertTrue(ca.converged_mask()[rows[(0,)]])
        self.assertEqual(int(ca.get_ref_slack_bus()), _LEAF_BUS)
        return ca, rows[(self.leaf_branch,)]

    def test_row_not_simulated(self):
        for handle in (False, True):
            with self.subTest(handle_disconnected_grid=handle):
                ca, row = self._ca(handle, False)
                self.assertFalse(ca.converged_mask()[row])
                self.assertEqual([str(v.violation_type) for v in ca.get_violations()[row]],
                                 ["LimitViolationType.NOT_SIMULATED"])
                self.assertEqual(ca.get_row_ref_slack_bus()[row], -1)

    def test_fallback_solves_the_main_component(self):
        """The fallback solves the row one at a time, on its main component, where a unit was
        made the slack (the unit on the most connected bus) and holds the reference.

        SLACK REFACTOR: nothing there can join the slack; angle_ref_bus is chosen by the
        selection rule and the row is ActivePowerUnbalanced (the leaf's power is lost)."""
        ca, row = self._ca(True, True)
        self.assertTrue(ca.converged_mask()[row])
        self.assertEqual(list(ca.get_violations()[row]), [])
        ref = ca.get_row_ref_slack_bus()[row]
        self.assertNotIn(ref, (-1, _LEAF_BUS))
        self.assertEqual(np.abs(ca.get_voltages()[row][_LEAF_BUS]), 0.)


# ---------------------------------------------------------------------------------------------
# case 5: a reference with theta and Q fixed
# ---------------------------------------------------------------------------------------------
class TestCase05ReferenceThetaAndQFixed(unittest.TestCase):
    """Case 5: the slack unit does not regulate its bus voltage, nothing else pins it: the
    reference has its angle and its reactive power fixed, its magnitude free, and the reactive
    balance is closed by the PV buses. Unchanged by the refactor."""

    _Q_MVAR = -10.

    def _grid(self):
        grid = _case14()
        grid.set_gen_voltage_regulator_on(_EXT_GRID_GEN, False)
        grid.change_q_gen(_EXT_GRID_GEN, self._Q_MVAR)
        return grid

    def test_q_held_and_magnitude_free(self):
        target_vm = self._grid().get_generators()[_EXT_GRID_GEN].target_vm_pu
        for family in ("NR", "NRSing"):
            with self.subTest(algo=family):
                grid = self._grid()
                grid.change_algorithm(_algo(family))
                V = _ac(grid)
                self.assertGreater(V.shape[0], 0)
                p, q, _ = grid.get_gen_res()[:3]
                self.assertAlmostEqual(q[_EXT_GRID_GEN], self._Q_MVAR, places=6)
                self.assertGreater(abs(abs(V[_EXT_GRID_BUS]) - target_vm), 1e-3)

                # the same state as a regulating reference held at the magnitude found: that
                # one takes the reactive power the first one was given
                pv = self._grid()
                pv.change_algorithm(_algo(family))
                pv.set_gen_voltage_regulator_on(_EXT_GRID_GEN, True)
                pv.change_v_gen(_EXT_GRID_GEN, abs(V[_EXT_GRID_BUS]))  # per unit
                V_pv = _ac(pv)
                self.assertGreater(V_pv.shape[0], 0)
                np.testing.assert_allclose(V_pv, V, rtol=0., atol=1e-8)
                self.assertAlmostEqual(pv.get_gen_res()[1][_EXT_GRID_GEN], self._Q_MVAR, places=4)
                self.assertAlmostEqual(pv.get_gen_res()[0][_EXT_GRID_GEN], p[_EXT_GRID_GEN], places=4)

    def test_nr_and_nrsing_agree(self):
        res = {}
        for family in ("NR", "NRSing"):
            grid = self._grid()
            grid.change_algorithm(_algo(family))
            res[family] = (_ac(grid), grid.get_gen_res()[0])
        np.testing.assert_allclose(res["NR"][0], res["NRSing"][0], rtol=0., atol=1e-9)
        np.testing.assert_allclose(res["NR"][1], res["NRSing"][1], rtol=0., atol=1e-6)


# ---------------------------------------------------------------------------------------------
# case 6: the reference moving when a unit with a lower id joins
# ---------------------------------------------------------------------------------------------
class TestCase06ReferenceMovesWhenALowerIdJoins(unittest.TestCase):
    """Case 6 (cause 3): the slack buses are listed in generator order, the first one holding
    the angle reference, so a unit with a lower id joining the slack takes the reference."""

    def test_reference_moves(self):
        """SLACK REFACTOR: angle_ref_bus stays on bus 0; get_slack_ids()[0] is still 0."""
        grid = _case14()
        self.assertGreater(_ac(grid).shape[0], 0)
        self.assertEqual(list(grid.get_slack_ids()), [_EXT_GRID_BUS])
        joining = 2  # generator 2, on bus 5
        self.assertLess(joining, _EXT_GRID_GEN)
        bus = grid.get_generators()[joining].bus_id
        grid.add_gen_slackbus(joining, 1.)
        V = _ac(grid)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(list(grid.get_slack_ids()), [bus, _EXT_GRID_BUS])
        self.assertEqual(np.angle(V[bus]), 0.)
        self.assertNotEqual(np.angle(V[_EXT_GRID_BUS]), 0.)


# ---------------------------------------------------------------------------------------------
# case 7: the forced reference through get_state and save_binary
# ---------------------------------------------------------------------------------------------
class TestCase07ForcedReferenceSaved(unittest.TestCase):
    """Case 7: a reference forced with set_reference_slack_bus survives a copy, a pickle and the
    binary format.

    The note's cause 6 says it is lost; it no longer is (the grid settings get_state keeps carry
    it), so this pins that it stays saved."""

    def test_kept(self):
        grid = _case14()
        joining = 2
        grid.add_gen_slackbus(joining, 1.)
        natural = [grid.get_generators()[joining].bus_id, _EXT_GRID_BUS]
        self.assertGreater(_ac(grid).shape[0], 0)
        self.assertEqual(list(grid.get_slack_ids()), natural)
        grid.set_reference_slack_bus(_EXT_GRID_BUS)
        self.assertGreater(_ac(grid).shape[0], 0)
        self.assertEqual(list(grid.get_slack_ids()), natural[::-1])

        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "grid.lsb")
            grid.save_binary(path)
            from_binary = LSGrid.load_binary(path)
        for how, other in (("copy", grid.copy()),
                           ("deepcopy", copy.deepcopy(grid)),
                           ("pickle", pickle.loads(pickle.dumps(grid))),
                           ("binary", from_binary)):
            with self.subTest(how=how):
                self.assertEqual(other.get_reference_slack_bus(), _EXT_GRID_BUS)
                self.assertGreater(_ac(other).shape[0], 0)
                self.assertEqual(list(other.get_slack_ids()), natural[::-1])


# ---------------------------------------------------------------------------------------------
# case 8: a topology action moving the slack unit to another busbar
# ---------------------------------------------------------------------------------------------
class TestCase08SlackUnitMovedToAnotherBusbar(unittest.TestCase):
    """Case 8: case14 with two busbars per substation (busbar 2 of substation k is bus k + 14);
    the ext_grid is moved onto busbar 2 of its substation, with one of the two lines of bus 0
    (what a grid2op topology action does). The reference follows the unit."""

    def setUp(self):
        net = pn.case14()
        self.n_sub = net.bus.shape[0]
        for sub_id in range(self.n_sub):
            pp.create_bus(net, vn_kv=net.bus["vn_kv"].iloc[sub_id], index=sub_id + self.n_sub)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pandapower(net, n_sub=self.n_sub, n_busbar_per_sub=2)
        self.assertGreater(_ac(self.grid).shape[0], 0)
        self.assertEqual(list(self.grid.get_slack_ids()), [_EXT_GRID_BUS])
        self.lines = [line.id for line in self.grid.get_lines() if _EXT_GRID_BUS in (line.bus1_id, line.bus2_id)]
        self.assertEqual(len(self.lines), 2)
        for line_id in self.lines:
            self.assertEqual(self.grid.get_lines()[line_id].bus1_id, _EXT_GRID_BUS)
        self.busbar_2 = _EXT_GRID_BUS + self.n_sub

    def test_reference_follows_the_unit(self):
        """Bus 0 keeps a line and stays in the grid; the reference moves to busbar 2 with the unit.

        SLACK REFACTOR: angle_ref_bus stays on bus 0, still connected and in the main component."""
        self.grid.change_bus_gen(_EXT_GRID_GEN, self.busbar_2)
        self.grid.change_bus1_powerline(self.lines[0], self.busbar_2)
        V = _ac(self.grid)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(list(self.grid.get_slack_ids()), [self.busbar_2])
        self.assertEqual(np.angle(V[self.busbar_2]), 0.)
        self.assertNotEqual(np.angle(V[_EXT_GRID_BUS]), 0.)

    def test_reference_on_the_emptied_bus_moves(self):
        """Both lines follow the unit: bus 0 is empty and the reference is on busbar 2.

        SLACK REFACTOR: bus 0 left the grid, so angle_ref_bus is re-chosen by the selection rule
        (the most meshed bus among the highest nominal voltages), not by where the unit went."""
        self.grid.change_bus_gen(_EXT_GRID_GEN, self.busbar_2)
        for line_id in self.lines:
            self.grid.change_bus1_powerline(line_id, self.busbar_2)
        V = _ac(self.grid)
        self.assertGreater(V.shape[0], 0)
        self.assertEqual(list(self.grid.get_slack_ids()), [self.busbar_2])


# ---------------------------------------------------------------------------------------------
# case 10: the rejoin rule
# ---------------------------------------------------------------------------------------------
class TestCase10RejoinRule(unittest.TestCase):
    """Case 10 (cause 2): a unit flagged "can participate in the slack" without being in it joins
    the slack set as soon as its set-point is written through change_p_gen, off its limits. The
    same set-points written through change_p_gen_keep_slack leave it out: the dispatch depends on
    which setter wrote them. (On a grid loaded with olf_rules every participant is in this
    situation, and the grid2op backend writes set-points through change_p_gen.)"""

    _GEN = 1          # generator 1, on bus 2, 0 MW, limits [0, 100]
    _TARGET_MW = 10.

    def _solve(self, setter, family):
        grid = _case14()
        grid.change_algorithm(_algo(family))
        flags = [gen_id == self._GEN for gen_id in range(len(grid.get_generators()))]
        grid.set_gen_can_participate_slack(flags, np.ones(len(flags)))
        getattr(grid, setter)(self._GEN, self._TARGET_MW)
        V = _ac(grid)
        self.assertGreater(V.shape[0], 0)
        gens = grid.get_generators()
        return ([gen.is_slack for gen in gens], np.array(grid.get_gen_res()[0]), list(grid.get_slack_ids()), gens)

    def test_dispatch_depends_on_the_setter(self):
        """SLACK REFACTOR: can_join_slack is the caller's only and no setter changes it; both
        setters give the same dispatch, the reference stays on bus 0."""
        for family in ("NR", "NRSing"):
            with self.subTest(algo=family):
                kept, p_kept, ids_kept, gens = self._solve("change_p_gen_keep_slack", family)
                joined, p_joined, ids_joined, _ = self._solve("change_p_gen", family)
                bus = gens[self._GEN].bus_id
                self.assertFalse(kept[self._GEN])
                self.assertTrue(joined[self._GEN])
                self.assertEqual(ids_kept, [_EXT_GRID_BUS])
                # it joined with a lower id than the ext_grid's: it holds the reference (case 6)
                self.assertEqual(ids_joined, [bus, _EXT_GRID_BUS])
                self.assertAlmostEqual(p_kept[self._GEN], self._TARGET_MW, places=9)
                # NR_* gives it a share; NRSing_* fixes its bus' angle too, and its P is free
                self.assertGreater(abs(p_joined[self._GEN] - self._TARGET_MW), 1e-3)


# ---------------------------------------------------------------------------------------------
# case 11: every unit of the slack on the reference bus, single solve and batch
# ---------------------------------------------------------------------------------------------
class TestCase11UnitsOnTheReferenceBus(unittest.TestCase):
    """Case 11 (#336) without pypowsybl: the two units of the slack both stand on the reference
    bus (case14's generator 0 on bus 1 and a second generator next to it; the ext_grid is left
    out of the slack). They share the mismatch by weight with NR_*, in a single solve and in a
    batch row, and the outer loops share it on them too. Holds since the fix of #336, must keep
    holding."""

    _REF_BUS = 1
    _WEIGHTS = (1., 3.)
    _SECOND_P_MW = 50.

    def _grid(self, algo):
        net = pn.case14()
        pp.create_gen(net, bus=self._REF_BUS, p_mw=self._SECOND_P_MW, vm_pu=net.gen["vm_pu"].iloc[0],
                      min_p_mw=0., max_p_mw=300.)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        gens = grid.get_generators()
        on_ref = [gen.id for gen in gens if gen.bus_id == self._REF_BUS]
        self.assertEqual(len(on_ref), 2)
        for gen in gens:
            if gen.is_slack:
                grid.remove_gen_slackbus(gen.id)
        for gen_id, weight in zip(on_ref, self._WEIGHTS):
            grid.add_gen_slackbus(gen_id, weight)
        grid.change_algorithm(algo)
        return grid, on_ref

    def _shares(self, grid, p, on_ref):
        targets = np.array([grid.get_generators()[gen_id].target_p_mw for gen_id in on_ref])
        return p[on_ref] - targets

    def test_nr_shares_by_weight(self):
        grid, on_ref = self._grid(_algo("NR"))
        self.assertGreater(_ac(grid).shape[0], 0)
        shares = self._shares(grid, np.array(grid.get_gen_res()[0]), on_ref)
        self.assertGreater(abs(shares).min(), 1.)
        self.assertAlmostEqual(shares[1] / shares[0], self._WEIGHTS[1] / self._WEIGHTS[0], places=9)

    def test_batch_row_matches_single_solve(self):
        grid, on_ref = self._grid(_algo("NR"))
        line_id = 5  # any line that strands nothing
        ca = ContingencyAnalysisCPP(grid)
        ca.compute_gen_results = True
        ca.add_n1(line_id)
        ca.compute(_v0(grid), _MAX_IT, _TOL)
        self.assertEqual(list(ca.converged_mask()), [True])
        one_off = grid.copy()
        one_off.deactivate_powerline(line_id)
        V = _ac(one_off)
        self.assertGreater(V.shape[0], 0)
        np.testing.assert_allclose(ca.get_voltages()[0], V, rtol=0., atol=1e-9)
        p_batch = np.asarray(ca.get_gen_results())[0, :, 0]
        np.testing.assert_allclose(p_batch, one_off.get_gen_res()[0], rtol=0., atol=1e-6)
        shares = self._shares(grid, p_batch, on_ref)
        self.assertAlmostEqual(shares[1] / shares[0], self._WEIGHTS[1] / self._WEIGHTS[0], places=6)

    def test_outer_loops_share_on_them(self):
        p_nr = None
        grid, on_ref = self._grid(_algo("NR"))
        self.assertGreater(_ac(grid).shape[0], 0)
        p_nr = np.array(grid.get_gen_res()[0])
        for algo in (OUTER, DIST):
            with self.subTest(algo=algo):
                grid, on_ref = self._grid(algo)
                grid.clear_outer_loops()
                grid.add_outer_loop(DistributedSlack())
                self.assertGreater(_ac(grid).shape[0], 0)
                self.assertEqual(grid.get_algo().get_outer_loop_stats().status, OuterLoopStatus.STABLE)
                p = np.array(grid.get_gen_res()[0])
                shares = self._shares(grid, p, on_ref)
                # both take part, on the same total as the Newton's shared slack
                self.assertTrue(np.all(np.abs(shares) > 1.))
                self.assertLess(abs(p.sum() - p_nr.sum()), 1e-2)


def _regenerate():
    np.savez_compressed(_FIXTURE, **_plain_results())
    print(f"written {_FIXTURE}")


if __name__ == "__main__":
    if "--regenerate" in sys.argv:
        _regenerate()
    else:
        unittest.main()
