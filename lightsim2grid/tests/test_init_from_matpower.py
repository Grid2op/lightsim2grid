# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

import os
import tempfile
import unittest
import warnings

import numpy as np

from lightsim2grid.network import init_from_matpower


def _toy_mpc(gen_status_row3=1, bus4_type=1):
    """
    A small 4-bus toy matpower case, on purpose using non-contiguous / non-0-based
    bus numbers (10, 20, 30, 40) to exercise the bus remap, one transformer (branch
    10-40, TAP=1.05), a shunt at bus 40 (GS=5, BS=3) and, most importantly, TWO
    generators connected to the same (reference) bus 10 plus a 3rd, deactivated, one
    at that same bus -- the multi-generator-per-bus scenario this loader exists for.
    """
    bus = np.array([
        [10, 3, 0,  0,  0, 0, 1, 1.0, 0, 138, 1, 1.1, 0.9],
        [20, 1, 50, 20, 0, 0, 1, 1.0, 0, 138, 1, 1.1, 0.9],
        [30, 2, 30, 10, 0, 0, 1, 1.0, 0, 138, 1, 1.1, 0.9],
        [40, bus4_type, 20, 5, 5, 3, 1, 1.0, 0, 138, 1, 1.1, 0.9],
    ], dtype=float)
    gen = np.array([
        [10, 20, 0, 999, -999, 1.0, 100, 1,               999, -999],
        [10, 20, 0, 999, -999, 1.0, 100, 1,               999, -999],
        [10, 20, 0, 999, -999, 1.0, 100, gen_status_row3,  999, -999],
        [30, 40, 0, 999, -999, 1.0, 100, 1,               999, -999],
    ], dtype=float)
    branch = np.array([
        [10, 20, 0.01, 0.05, 0.02, 250, 250, 250, 0,    0, 1, -360, 360],
        [20, 30, 0.01, 0.05, 0.02, 250, 250, 250, 0,    0, 1, -360, 360],
        [30, 40, 0.01, 0.05, 0.02, 250, 250, 250, 0,    0, 1, -360, 360],
        [40, 10, 0.01, 0.08, 0.0,  250, 250, 250, 1.05, 0, 1, -360, 360],
    ], dtype=float)
    return {"baseMVA": 100.0, "bus": bus, "gen": gen, "branch": branch}


def _run_pf(model, n_bus=4):
    return model.ac_pf(np.full(n_bus, 1.0, dtype=complex), 10, 1e-8)


_TOY_M_FILE = """function mpc = case_test
mpc.version = '2';
mpc.baseMVA = 100;

%% bus data
mpc.bus = [
\t10\t3\t0\t0\t0\t0\t1\t1.0\t0\t138\t1\t1.1\t0.9;
\t20\t1\t50\t20\t0\t0\t1\t1.0\t0\t138\t1\t1.1\t0.9;
\t30\t2\t30\t10\t0\t0\t1\t1.0\t0\t138\t1\t1.1\t0.9;
\t40\t1\t20\t5\t5\t3\t1\t1.0\t0\t138\t1\t1.1\t0.9;
];

%% generator data
mpc.gen = [
\t10\t20\t0\t999\t-999\t1.0\t100\t1\t999\t-999;
\t10\t20\t0\t999\t-999\t1.0\t100\t1\t999\t-999;
\t30\t40\t0\t999\t-999\t1.0\t100\t1\t999\t-999;
];

%% branch data
mpc.branch = [
\t10\t20\t0.01\t0.05\t0.02\t250\t250\t250\t0\t0\t1\t-360\t360;
\t20\t30\t0.01\t0.05\t0.02\t250\t250\t250\t0\t0\t1\t-360\t360;
\t30\t40\t0.01\t0.05\t0.02\t250\t250\t250\t0\t0\t1\t-360\t360;
\t40\t10\t0.01\t0.08\t0.0\t250\t250\t250\t1.05\t0\t1\t-360\t360;
];
"""


class TestInitFromMatpowerDict(unittest.TestCase):
    """Tests using an already parsed matpower case (a plain dict), which needs no
    optional dependency (no matpowercaseframes, no scipy)."""

    def test_basic_conversion_converges(self):
        model = init_from_matpower(_toy_mpc())
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0, "powerflow should have converged")

    def test_load_values_no_conversion_needed(self):
        # matpower's PD/QD (bus columns) should be passed straight through, unchanged
        model = init_from_matpower(_toy_mpc())
        _run_pf(model)
        load_p, load_q, _ = model.get_loads_res()
        np.testing.assert_allclose(sorted(load_p), sorted([50., 30., 20.]))
        np.testing.assert_allclose(sorted(load_q), sorted([20., 10., 5.]))

    def test_shunt_bs_sign_is_flipped(self):
        # matpower's BS is "injected" (generator-like sign), lightsim2grid/pandapower's
        # q_mvar is "demanded" (load-like sign) -> BS must be negated, so a positive
        # BS=3 should be reported back as a (roughly, since V != exactly 1pu) negative q
        model = init_from_matpower(_toy_mpc())
        _run_pf(model)
        shunt_p, shunt_q, _ = model.get_shunts_res()
        self.assertEqual(shunt_p.shape[0], 1)
        self.assertGreater(shunt_p[0], 0.)
        self.assertLess(shunt_q[0], 0., "BS=3 (positive, injected) should map to a negative q_mvar (demanded)")

    def test_multiple_generators_same_bus_are_not_aggregated(self):
        """The whole point of this native loader: several `mpc.gen` rows sharing the
        same `GEN_BUS` (here, the reference bus) must survive as independent
        generators, distributed-slack-style, instead of being silently merged like
        pandapower's matpower converter reportedly does."""
        raw = _toy_mpc()
        model = init_from_matpower(raw)
        gen_p, gen_q, gen_v = model.get_gen_res()
        self.assertEqual(len(gen_p), raw["gen"].shape[0], "no generator should be dropped or merged")

        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)
        gen_p, gen_q, gen_v = model.get_gen_res()
        # the two in-service slack generators (rows 0 and 1) share the slack bus and
        # an equal weight -> they should end up with (almost) identical dispatch
        self.assertAlmostEqual(gen_p[0], gen_p[1], places=6)
        self.assertAlmostEqual(gen_q[0], gen_q[1], places=6)
        # the PV generator (row 3) is not slack: its P should stay at its PG setpoint
        self.assertAlmostEqual(gen_p[3], 40., places=4)

    def test_generator_active_power_limits_are_read(self):
        """matpower's PMIN / PMAX reach `GenInfo.min_p_mw` / `max_p_mw`, which is what
        `compute_physical_violations` compares a distributed-slack dispatch against."""
        model = init_from_matpower(_toy_mpc())
        gens = model.get_generators()
        np.testing.assert_allclose([gen.min_p_mw for gen in gens], -999.)
        np.testing.assert_allclose([gen.max_p_mw for gen in gens], 999.)

    def test_deactivated_generator_status(self):
        raw = _toy_mpc(gen_status_row3=0)  # 3rd row (also at slack bus) is now OFF
        model = init_from_matpower(raw)
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)
        gen_p, gen_q, gen_v = model.get_gen_res()
        self.assertEqual(len(gen_p), raw["gen"].shape[0])
        self.assertEqual(gen_p[2], 0.)
        self.assertEqual(gen_q[2], 0.)

    def test_isolated_bus_is_defensively_deactivated(self):
        """A raw matpower file is not guaranteed (unlike a pandapower net) to keep
        every load/shunt/branch consistent with `BUS_TYPE == 4` (isolated) buses:
        make sure lightsim2grid does not raise and just deactivates what's connected."""
        raw = _toy_mpc(bus4_type=4)  # bus 40 becomes isolated, but still has a load/shunt/branch wired to it
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            model = init_from_matpower(raw)
            self.assertTrue(any("isolated" in str(x.message) for x in w))
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)
        load_p, load_q, _ = model.get_loads_res()
        # the load at the now-isolated bus 40 must have been deactivated (reported as 0)
        self.assertIn(0., load_p)

    def test_no_in_service_generator_at_ref_bus_raises(self):
        raw = _toy_mpc()
        raw["gen"][:3, 7] = 0  # deactivate all 3 generators connected to the ref bus (bus 10)
        with self.assertRaises(RuntimeError):
            init_from_matpower(raw)


class TestInitFromMatpowerNBusbarPerSub(unittest.TestCase):
    """There is always exactly one substation per matpower bus (not configurable), but
    `n_busbar_per_sub` (number of busbar sections lightsim2grid allocates per substation,
    for later grid2op-like topology actions) should accept any value >= 1."""

    def test_default_is_one_busbar_per_sub(self):
        model = init_from_matpower(_toy_mpc())
        np.testing.assert_array_equal(model.get_bus_status(), [True, True, True, True])
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)

    def test_explicit_one_busbar_per_sub_same_as_default(self):
        model = init_from_matpower(_toy_mpc(), n_busbar_per_sub=1)
        np.testing.assert_array_equal(model.get_bus_status(), [True, True, True, True])
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)

    def test_several_busbar_per_sub(self):
        model = init_from_matpower(_toy_mpc(), n_busbar_per_sub=3)
        status = model.get_bus_status()
        self.assertEqual(len(status), 4 * 3)
        # only the first busbar section of each substation (the one matpower actually
        # describes) should be active; the 2 extra ones per substation are empty
        np.testing.assert_array_equal(status[:4], [True, True, True, True])
        np.testing.assert_array_equal(status[4:], [False] * 8)
        Vfinal = _run_pf(model, n_bus=12)
        self.assertGreater(Vfinal.shape[0], 0)

    def test_n_busbar_per_sub_must_be_positive(self):
        with self.assertRaises(RuntimeError):
            init_from_matpower(_toy_mpc(), n_busbar_per_sub=0)


class TestInitFromMatpowerDCLine(unittest.TestCase):
    """`mpc.dcline` is optional (most matpower cases have no HVDC line at all) and,
    when present, should be converted with the same loss / sign conventions as
    lightsim2grid's pandapower loader (`model.init_dclines`)."""

    @staticmethod
    def _dcline_row(status=1):
        # F_BUS, T_BUS, BR_STATUS, PF, PT, QF, QT, VF, VT, PMIN, PMAX,
        # QMINF, QMAXF, QMINT, QMAXT, LOSS0, LOSS1
        return [20, 40, status, 10., 9.5, 0., 0., 1.0, 1.0, -100, 100,
                -10, 10, -10, 10, 0.5, 0.05]

    def test_ragged_table_raises(self):
        # PR #361: rows of different lengths failed deep in numpy with an
        # "inhomogeneous shape" ValueError naming no table; refused with one that does
        raw = _toy_mpc()
        raw["dcline"] = [self._dcline_row(), self._dcline_row()[:-1]]
        with self.assertRaisesRegex(RuntimeError, "mpc.dcline"):
            init_from_matpower(raw)

    def test_no_dcline_key_at_all(self):
        raw = _toy_mpc()
        self.assertNotIn("dcline", raw)
        model = init_from_matpower(raw)
        self.assertEqual(len(model.get_dclines()), 0)

    def test_dcline_target_p1_is_negated_pf(self):
        raw = _toy_mpc()
        raw["dcline"] = np.array([self._dcline_row()])
        model = init_from_matpower(raw)
        dclines = model.get_dclines()
        self.assertEqual(len(dclines), 1)
        # matpower's PF (10 MW, "from" -> "to") maps to lightsim2grid's "power received
        # at side 1" convention, so it must be negated (same as the pandapower loader)
        self.assertAlmostEqual(dclines[0].target_p1_mw, -10.)

    def test_dcline_losses_match_matpower_formula(self):
        raw = _toy_mpc()
        raw["dcline"] = np.array([self._dcline_row()])
        model = init_from_matpower(raw)
        _run_pf(model)
        dclines = model.get_dclines()
        # PT = PF - (LOSS0 + LOSS1 * PF) = 10 - (0.5 + 0.05 * 10) = 9.0
        self.assertAlmostEqual(dclines[0].res_p1_mw, -10., places=4)
        self.assertAlmostEqual(dclines[0].res_p2_mw, 9.0, places=4)

    def test_deactivated_dcline(self):
        raw = _toy_mpc()
        raw["dcline"] = np.array([self._dcline_row(status=0)])
        model = init_from_matpower(raw)
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)


def _storage_row(bus=20, ps=10., qs=2., status=1):
    # PowerModels.jl's `mpc.storage` layout: storage_bus, ps, qs, energy, energy_rating,
    # charge_rating, discharge_rating, charge_efficiency, discharge_efficiency,
    # thermal_rating, qmin, qmax, r, x, p_loss, q_loss, status
    return [bus, ps, qs, 5., 20., 15., 15., 0.95, 0.95, 15., -5., 5., 0., 0., 0., 0., status]


_TOY_M_STORAGE_BLOCK = """
%% storage data
%   storage_bus ps qs energy energy_rating charge_rating discharge_rating charge_efficiency discharge_efficiency thermal_rating qmin qmax r x p_loss q_loss status
mpc.storage = [
\t20\t10.0\t2.0\t5.0\t20.0\t15.0\t15.0\t0.95\t0.95\t15.0\t-5.0\t5.0\t0.0\t0.0\t0.0\t0.0\t1;
\t40\t-3.0\t0.0\t5.0\t20.0\t15.0\t15.0\t0.95\t0.95\t15.0\t-5.0\t5.0\t0.0\t0.0\t0.0\t0.0\t1;
];
"""


class TestInitFromMatpowerStorage(unittest.TestCase):
    """MATPOWER has no storage unit; `mpc.storage` is the table PowerModels.jl adds to
    the format, and is read when present."""

    def test_no_storage_key_at_all(self):
        raw = _toy_mpc()
        self.assertNotIn("storage", raw)
        model = init_from_matpower(raw)
        self.assertEqual(len(model.get_storages()), 0)

    def test_storage_is_on_its_bus(self):
        raw = _toy_mpc()
        raw["storage"] = np.array([_storage_row(bus=20), _storage_row(bus=40, ps=-3.)])
        model = init_from_matpower(raw)
        storages = model.get_storages()
        self.assertEqual(len(storages), 2)
        # matpower buses 20 and 40 are the 2nd and 4th rows of `mpc.bus`
        self.assertEqual([el.bus_id for el in storages], [1, 3])
        self.assertEqual([el.sub_id for el in storages], [1, 3])
        self.assertEqual([el.target_p_mw for el in storages], [10., -3.])
        self.assertEqual(storages[0].target_q_mvar, 2.)

    def test_a_charging_storage_withdraws_like_a_load(self):
        # PowerModels' "ps" / "qs" are withdrawn from the grid: a unit charging 10 MW /
        # 2 MVAr at a bus is, for the powerflow, 10 MW / 2 MVAr more load at that bus
        raw = _toy_mpc()
        raw["storage"] = np.array([_storage_row(bus=20, ps=10., qs=2.)])
        V_storage = _run_pf(init_from_matpower(raw))

        ref = _toy_mpc()
        ref["bus"][1, 2] += 10.  # PD of bus 20
        ref["bus"][1, 3] += 2.   # QD of bus 20
        V_load = _run_pf(init_from_matpower(ref))
        self.assertGreater(V_storage.shape[0], 0)
        np.testing.assert_allclose(V_storage, V_load, rtol=0., atol=1e-10)

    def test_deactivated_storage(self):
        raw = _toy_mpc()
        raw["storage"] = np.array([_storage_row(status=0)])
        model = init_from_matpower(raw)
        self.assertFalse(model.get_storages()[0].connected)
        V_off = _run_pf(model)
        V_none = _run_pf(init_from_matpower(_toy_mpc()))
        np.testing.assert_allclose(V_off, V_none, rtol=0., atol=1e-10)

    def test_too_few_columns_raises(self):
        raw = _toy_mpc()
        raw["storage"] = np.array([_storage_row()[:5]])
        with self.assertRaises(RuntimeError):
            init_from_matpower(raw)

    def test_unknown_bus_raises(self):
        raw = _toy_mpc()
        raw["storage"] = np.array([_storage_row(bus=99)])
        with self.assertRaises(RuntimeError):
            init_from_matpower(raw)

    def test_ragged_table_raises(self):
        # PR #361: a `mpc.storage` whose rows do not all have the same number of
        # columns (one row missing its status, say) failed deep in numpy with an
        # "inhomogeneous shape" ValueError naming no table. It is refused like the
        # other malformed tables, with an error that says which one.
        raw = _toy_mpc()
        raw["storage"] = [_storage_row(bus=20), _storage_row(bus=40)[:-1]]
        with self.assertRaisesRegex(RuntimeError, "mpc.storage"):
            init_from_matpower(raw)


class TestInitFromMatpowerFile(unittest.TestCase):
    """Tests for the file-path dispatch (".m" via matpowercaseframes, ".mat" via scipy)."""

    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_m_file(self):
        try:
            import matpowercaseframes  # noqa
        except ImportError:
            self.skipTest("matpowercaseframes is not installed")
        path = os.path.join(self.tmpdir.name, "case_test.m")
        with open(path, "w") as f:
            f.write(_TOY_M_FILE)
        model = init_from_matpower(path)
        gen_p, _, _ = model.get_gen_res()
        self.assertEqual(len(gen_p), 3)
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)

    def test_mat_file(self):
        try:
            import scipy.io
        except ImportError:
            self.skipTest("scipy is not installed")
        raw = _toy_mpc()
        path = os.path.join(self.tmpdir.name, "case_test.mat")
        scipy.io.savemat(path, {"mpc": raw})
        model = init_from_matpower(path)
        gen_p, _, _ = model.get_gen_res()
        self.assertEqual(len(gen_p), raw["gen"].shape[0])
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)

    def test_mat_file_single_row_tables(self):
        # scipy.io.loadmat's squeeze_me=True collapses a (1, ncols) matrix down to a
        # flat 1d array: make sure a case with a single branch/generator still works
        try:
            import scipy.io
        except ImportError:
            self.skipTest("scipy is not installed")
        raw = _toy_mpc()
        raw["bus"] = raw["bus"][:2]
        raw["gen"] = raw["gen"][:1]
        raw["branch"] = raw["branch"][:1]
        path = os.path.join(self.tmpdir.name, "case_test_1row.mat")
        scipy.io.savemat(path, {"mpc": raw})
        model = init_from_matpower(path)
        gen_p, _, _ = model.get_gen_res()
        self.assertEqual(len(gen_p), 1)

    def test_m_file_with_storage(self):
        try:
            import matpowercaseframes  # noqa
        except ImportError:
            self.skipTest("matpowercaseframes is not installed")
        path = os.path.join(self.tmpdir.name, "case_test_storage.m")
        with open(path, "w") as f:
            f.write(_TOY_M_FILE + _TOY_M_STORAGE_BLOCK)
        storages = init_from_matpower(path).get_storages()
        self.assertEqual([el.bus_id for el in storages], [1, 3])
        self.assertEqual([el.target_p_mw for el in storages], [10., -3.])

    def test_m_file_ragged_storage_raises(self):
        # PR #361: the same ragged table, read from a ".m" file (`parse_file` returns
        # the rows as they are written, unlike `CaseFrames` which pads its own tables)
        try:
            import matpowercaseframes  # noqa
        except ImportError:
            self.skipTest("matpowercaseframes is not installed")
        lines = _TOY_M_STORAGE_BLOCK.splitlines(keepends=True)
        row_idx = next(i for i, l in enumerate(lines) if l.startswith("\t40"))
        lines[row_idx] = lines[row_idx].replace("\t1;", ";")  # drop the status column
        path = os.path.join(self.tmpdir.name, "case_test_ragged_storage.m")
        with open(path, "w") as f:
            f.write(_TOY_M_FILE + "".join(lines))
        with self.assertRaisesRegex(RuntimeError, "mpc.storage"):
            init_from_matpower(path)

    def test_mat_file_with_storage(self):
        try:
            import scipy.io
        except ImportError:
            self.skipTest("scipy is not installed")
        raw = _toy_mpc()
        raw["storage"] = np.array([_storage_row(bus=20), _storage_row(bus=40, ps=-3.)])
        path = os.path.join(self.tmpdir.name, "case_test_storage.mat")
        scipy.io.savemat(path, {"mpc": raw})
        storages = init_from_matpower(path).get_storages()
        self.assertEqual([el.bus_id for el in storages], [1, 3])
        self.assertEqual([el.target_p_mw for el in storages], [10., -3.])

    def test_mat_file_single_storage(self):
        # the same squeeze_me=True collapse as above, for a single storage unit
        try:
            import scipy.io
        except ImportError:
            self.skipTest("scipy is not installed")
        raw = _toy_mpc()
        raw["storage"] = np.array([_storage_row(bus=40)])
        path = os.path.join(self.tmpdir.name, "case_test_1storage.mat")
        scipy.io.savemat(path, {"mpc": raw})
        storages = init_from_matpower(path).get_storages()
        self.assertEqual([el.bus_id for el in storages], [3])

    def test_unsupported_extension_raises(self):
        path = os.path.join(self.tmpdir.name, "case_test.json")
        with open(path, "w") as f:
            f.write("{}")
        with self.assertRaises(RuntimeError):
            init_from_matpower(path)


class TestInitFromMatpowerSubId(unittest.TestCase):
    """
    The loader tells the LSGrid which substation / voltage level each element sits in
    (`set_gen_to_subid` and friends). There is exactly one substation per matpower bus,
    and the base-case lightsim2grid bus ids are the substation ids, so an element's
    substation is the bus it was built on -- including when the case declares it out of
    service, which is exactly the case `el.bus_id` cannot answer.
    """

    def test_subid_is_set_for_every_element(self):
        # `_toy_mpc` numbers its buses 10 / 20 / 30 / 40, so a substation id is NOT the
        # matpower bus number: the remap has to be applied
        model = init_from_matpower(_toy_mpc())
        # 4 generators: 3 on bus 10 (sub 0) and one on bus 30 (sub 2)
        np.testing.assert_array_equal([el.sub_id for el in model.get_generators()], [0, 0, 0, 2])
        # loads on buses 20 / 30 / 40 (buses with a non-zero PD/QD)
        np.testing.assert_array_equal([el.sub_id for el in model.get_loads()], [1, 2, 3])
        # the shunt on bus 40
        np.testing.assert_array_equal([el.sub_id for el in model.get_shunts()], [3])
        # branches 10-20, 20-30, 30-40 are plain lines, 40-10 (TAP=1.05) a transformer
        np.testing.assert_array_equal([el.sub1_id for el in model.get_lines()], [0, 1, 2])
        np.testing.assert_array_equal([el.sub2_id for el in model.get_lines()], [1, 2, 3])
        np.testing.assert_array_equal([el.sub1_id for el in model.get_trafos()], [3])
        np.testing.assert_array_equal([el.sub2_id for el in model.get_trafos()], [0])

    def test_subid_survives_a_deactivated_element(self):
        model = init_from_matpower(_toy_mpc(gen_status_row3=0))
        off_gen = [el for el in model.get_generators()][2]
        self.assertFalse(off_gen.connected)
        self.assertEqual(off_gen.bus_id, -1, "a disconnected element has no bus...")
        self.assertEqual(off_gen.sub_id, 0, "...but it still belongs to a substation")

    def test_subid_is_the_substation_not_the_busbar_section(self):
        # with several busbar sections, global bus ids run up to n_sub * n_busbar_per_sub
        # while a substation id stays in [0, n_sub)
        model = init_from_matpower(_toy_mpc(), n_busbar_per_sub=3)
        np.testing.assert_array_equal([el.sub_id for el in model.get_generators()], [0, 0, 0, 2])
        np.testing.assert_array_equal([el.sub_id for el in model.get_loads()], [1, 2, 3])


class TestInitFromMatpowerBaseKv(unittest.TestCase):
    """A matpower case that never leaves per unit leaves its whole BASE_KV column at 0,
    and several published ones do. lightsim2grid reports voltages in kV and refuses a
    substation whose nominal voltage is 0, so an all-zero column is read at 1 kV --
    which makes every voltage numerically its per-unit value. A PARTLY filled column,
    on the other hand, means nothing and is refused."""

    def test_an_all_zero_column_falls_back_to_one(self):
        raw = _toy_mpc()
        raw["bus"][:, 9] = 0.
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model = init_from_matpower(raw)
        np.testing.assert_allclose(model.get_bus_vn_kv(), [1., 1., 1., 1.])
        self.assertTrue(any("nominal voltage" in str(w.message) for w in caught),
                        "the fallback should be warned about, it is not obvious three layers down")
        Vfinal = _run_pf(model)
        self.assertGreater(Vfinal.shape[0], 0)

    def test_a_specified_base_kv_is_kept(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")  # nothing to warn about here
            model = init_from_matpower(_toy_mpc())
        np.testing.assert_allclose(model.get_bus_vn_kv(), [138., 138., 138., 138.])

    def test_a_partly_filled_column_is_refused(self):
        # guessing 1 kV for bus 1 would put it a hundred times off its neighbours,
        # silently: the powerflow is in per unit and would converge all the same
        raw = _toy_mpc()
        raw["bus"][1, 9] = 0.
        with self.assertRaises(RuntimeError) as ctx:
            init_from_matpower(raw)
        self.assertIn("BASE_KV", str(ctx.exception))

    def test_a_negative_or_nan_base_kv_is_refused_too(self):
        for bad_value in (-138., np.nan):
            with self.subTest(base_kv=bad_value):
                raw = _toy_mpc()
                raw["bus"][2, 9] = bad_value
                with self.assertRaises(RuntimeError):
                    init_from_matpower(raw)


if __name__ == "__main__":
    unittest.main()
