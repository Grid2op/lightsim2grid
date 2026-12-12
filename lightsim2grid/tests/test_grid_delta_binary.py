# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""GridDelta.save_binary / load_binary: the binary format of the grids, its own type."""

import os
import struct
import tempfile
import unittest

from lightsim2grid.network import GridDelta, LSGrid
from lightsim2grid.network.compare_lsgrid import compare_network_input
from _grid_delta_fixture import build_case14_full

# reference file saved with binary format 24 (see BINARY_FORMAT_VERSION in
# src/core/BinaryArchive.hpp) by _regenerate_fixture below: guards the layout of a delta
FIXTURE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "binary_format_fixture", "grid_delta_format24.lsd")


def _reference_grids():
    g1 = build_case14_full()
    g2 = g1.copy()
    g2.change_p_load(0, 11.)
    g2.change_v_gen(1, 1.03)
    g2.deactivate_powerline(2)
    g2.change_ratio_trafo(0, 0.97)
    g2.change_bus_load(3, g2.get_loads()[3].bus_id + g2.get_n_sub())
    return g1, g2


def _regenerate_fixture():
    """Manual helper: regenerate the reference file after a deliberate
    BINARY_FORMAT_VERSION bump (never for any other reason)."""
    g1, g2 = _reference_grids()
    GridDelta.from_grids(g1, g2, store_names=True).save_binary(FIXTURE_PATH)
    print(f"fixture regenerated: {FIXTURE_PATH}")


class TestGridDeltaBinary(unittest.TestCase):
    def setUp(self):
        self.g1, self.g2 = _reference_grids()
        self.delta = GridDelta.from_grids(self.g1, self.g2, store_names=True)
        self.tmpdir = tempfile.TemporaryDirectory()
        self.path = os.path.join(self.tmpdir.name, "delta.lsd")

    def tearDown(self):
        self.tmpdir.cleanup()

    def _doctored(self, fun):
        self.delta.save_binary(self.path)
        with open(self.path, "rb") as f:
            data = bytearray(f.read())
        data = fun(data)
        bad = os.path.join(self.tmpdir.name, "bad.lsd")
        with open(bad, "wb") as f:
            f.write(bytes(data))
        return bad

    def test_round_trip(self):
        for atomic in (True, False):
            with self.subTest(atomic=atomic):
                self.delta.save_binary(self.path, atomic=atomic)
                other = GridDelta.load_binary(self.path)
                self.assertEqual(other, self.delta)
                self.assertTrue(other.has_names)
                self.assertEqual(compare_network_input(other.apply(self.g1, copy=True, names_robust=True),
                                                       self.g2, tol=0.), {})

    def test_empty_delta(self):
        delta = GridDelta.from_grids(self.g1, self.g1.copy())
        delta.save_binary(self.path)
        self.assertEqual(GridDelta.load_binary(self.path), delta)

    def test_truncated(self):
        bad = self._doctored(lambda data: data[: len(data) - 7])
        with self.assertRaises(RuntimeError):
            GridDelta.load_binary(bad)

    def test_trailing_bytes(self):
        bad = self._doctored(lambda data: data + b"\x00\x01")
        with self.assertRaises(RuntimeError):
            GridDelta.load_binary(bad)

    def test_corrupted_count(self):
        def fun(data):
            # the end of the file is the names of the last kind: an absurd string count there
            struct.pack_into("<Q", data, len(data) - 8 * 1, 2 ** 62)
            return data
        with self.assertRaises(RuntimeError):
            GridDelta.load_binary(self._doctored(fun))

    def test_unsupported_format(self):
        def fun(data):
            struct.pack_into("<I", data, 4, 999999)
            return data
        with self.assertRaisesRegex(RuntimeError, "999999"):
            GridDelta.load_binary(self._doctored(fun))

    def test_wrong_type(self):
        grid_path = os.path.join(self.tmpdir.name, "grid.lsb")
        self.g1.save_binary(grid_path)
        with self.assertRaisesRegex(RuntimeError, "wrong object type"):
            GridDelta.load_binary(grid_path)
        self.delta.save_binary(self.path)
        with self.assertRaisesRegex(RuntimeError, "wrong object type"):
            LSGrid.load_binary(self.path)


class TestGridDeltaLayoutUnchanged(unittest.TestCase):
    """Loads a reference file committed to the repository. If this starts failing, the layout
    of a delta (GridDelta::StateRes) changed without bumping BINARY_FORMAT_VERSION: bump it,
    then regenerate the file (python -m test_grid_delta_binary regen, from this directory)."""

    def test_reference_file(self):
        try:
            delta = GridDelta.load_binary(FIXTURE_PATH)
        except RuntimeError as exc:
            self.fail(f"The committed reference delta no longer loads: {exc}")
        self.assertEqual(delta.fields(), ["load_bus", "load_p", "gen_v", "line_status", "line_status1",
                                          "line_status2", "trafo_ratio"])
        self.assertTrue(delta.has_names)
        g1, g2 = _reference_grids()
        grid = delta.apply(g1, copy=True, names_robust=True)
        self.assertEqual(grid.get_loads()[0].target_p_mw, 11.)
        self.assertEqual(grid.get_generators()[1].target_vm_pu, 1.03)
        self.assertFalse(grid.get_lines()[2].connected_global)
        self.assertEqual(grid.get_trafos()[0].ratio, 0.97)
        self.assertEqual(compare_network_input(grid, g2, tol=0.), {})


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "regen":
        _regenerate_fixture()
    else:
        unittest.main()
