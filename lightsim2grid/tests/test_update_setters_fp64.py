# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The masked set-point setters (update_gens_p, update_gens_v, update_sgens_p, update_loads_p,
update_loads_q, update_storages_p): a float64 array is written as given, a float32 one (the
grid2op backend's) as before."""

import unittest
import warnings

import numpy as np
import pandapower as pp
import pandapower.networks as pn

from lightsim2grid.network import init_from_pandapower

# setter -> (the elements it writes, the attribute it writes, the per-element setter)
SETTERS = {
    "update_gens_p": ("get_generators", "target_p_mw", "change_p_gen"),
    "update_gens_v": ("get_generators", "target_vm_pu", "change_v_gen"),
    "update_loads_p": ("get_loads", "target_p_mw", "change_p_load"),
    "update_loads_q": ("get_loads", "target_q_mvar", "change_q_load"),
    "update_sgens_p": ("get_static_generators", "target_p_mw", "change_p_sgen"),
    "update_storages_p": ("get_storages", "target_p_mw", "change_p_storage"),
}


class TestUpdateSettersFp64(unittest.TestCase):
    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            net = pn.case14()
            # case14 has no static generator and no storage unit: a few of each
            for bus, p in ((3, 5.), (8, 3.), (12, 2.)):
                pp.create_sgen(net, bus, p_mw=p)
                pp.create_storage(net, bus, p_mw=-p / 2., max_e_mwh=100.)
            self.grid = init_from_pandapower(net)
        self.assertEqual(len(self.grid.get_static_generators()), 3)
        self.assertEqual(len(self.grid.get_storages()), 3)

    def _read(self, grid, getter, attr):
        return np.array([getattr(el, attr) for el in getattr(grid, getter)()])

    def _values(self, getter, attr):
        # close to the current values, with digits single precision does not hold
        cur = self._read(self.grid, getter, attr)
        return cur * (1. + 1e-3) + 1. / 3.

    def test_float64_written_as_given(self):
        for name, (getter, attr, _) in SETTERS.items():
            with self.subTest(name):
                values = self._values(getter, attr)
                self.assertTrue(np.any(values.astype(np.float32).astype(np.float64) != values))
                getattr(self.grid, name)(np.ones(values.size, dtype=bool), values)
                np.testing.assert_array_equal(self._read(self.grid, getter, attr), values)

    def test_float32_as_before(self):
        for name, (getter, attr, _) in SETTERS.items():
            with self.subTest(name):
                values = self._values(getter, attr).astype(np.float32)
                getattr(self.grid, name)(np.ones(values.size, dtype=bool), values)
                np.testing.assert_array_equal(self._read(self.grid, getter, attr),
                                              values.astype(np.float64))

    def test_converted_inputs_take_the_float64_path(self):
        # a list, and a float64 array that is not contiguous: converted, exactly
        for name, (getter, attr, _) in SETTERS.items():
            with self.subTest(name):
                values = self._values(getter, attr)
                getattr(self.grid, name)([True] * values.size, list(values))
                np.testing.assert_array_equal(self._read(self.grid, getter, attr), values)
                strided = np.repeat(values + 1., 2)[::2]
                self.assertFalse(strided.flags["C_CONTIGUOUS"])
                getattr(self.grid, name)(np.ones(values.size, dtype=bool), strided)
                np.testing.assert_array_equal(self._read(self.grid, getter, attr), values + 1.)

    def test_masked_like_the_per_element_setter(self):
        # only the elements whose has_changed is true move, as with the per-element setter,
        # and the powerflow is the same
        ref = self.grid.copy()
        for name, (getter, attr, one) in SETTERS.items():
            with self.subTest(name):
                values = self._values(getter, attr)
                mask = np.arange(values.size) % 2 == 0
                before = self._read(self.grid, getter, attr)
                getattr(self.grid, name)(mask, values)
                np.testing.assert_array_equal(self._read(self.grid, getter, attr),
                                              np.where(mask, values, before))
                for k in np.flatnonzero(mask):
                    getattr(ref, one)(int(k), float(values[k]))
                np.testing.assert_array_equal(self._read(ref, getter, attr),
                                              self._read(self.grid, getter, attr))
        v0 = np.ones(self.grid.total_bus(), dtype=complex)
        V = self.grid.ac_pf(v0, 10, 1e-8)
        V_ref = ref.ac_pf(v0, 10, 1e-8)
        self.assertGreater(V.size, 0)
        np.testing.assert_array_equal(V, V_ref)


if __name__ == "__main__":
    unittest.main()
