# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""A NaN in the start voltage must not be reported as a converged solve (issue 371)."""

import unittest
import warnings
import numpy as np
import pandapower as pp

from lightsim2grid.network import init_from_pandapower


class TestNonFiniteStart(unittest.TestCase):
    def setUp(self):
        net = pp.create_empty_network()
        buses = [pp.create_bus(net, vn_kv=110.) for _ in range(4)]
        pp.create_ext_grid(net, buses[0], vm_pu=1.02)
        for from_bus, to_bus in ((0, 1), (1, 2), (2, 3), (0, 2)):
            pp.create_line(net, buses[from_bus], buses[to_bus], 10., "149-AL1/24-ST1A 110.0")
        # bus 3 has no injection: the rest of the grid stays balanced whatever its voltage
        pp.create_load(net, buses[2], p_mw=20., q_mvar=5.)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.grid = init_from_pandapower(net)

    def test_nan_in_v_init(self):
        V = self.grid.ac_pf(np.ones(self.grid.total_bus(), dtype=complex), 30, 1e-10)
        self.assertGreater(V.shape[0], 0)
        V_init = V.copy()
        V_init[3] = np.nan
        for name in self.grid.available_algorithm_names():
            if name.startswith("DC"):
                continue
            with self.subTest(algorithm=name):
                self.grid.change_algorithm(name)
                self.grid.tell_solver_need_reset()
                res = self.grid.ac_pf(V_init, 300, 1e-6)
                self.assertEqual(res.shape[0], 0, "a solve started from NaN converged")


if __name__ == "__main__":
    unittest.main()
