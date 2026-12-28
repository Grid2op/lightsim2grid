# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""LSGrid.ac_pf and GridDelta.apply let other Python threads run: grids are solved at the
same time, one per thread, with the results they have one after the other."""

import sys
import threading
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from lightsim2grid.network import GridDelta
from _grid_delta_fixture import build_case14_full


class TestAcPfThreads(unittest.TestCase):
    def setUp(self):
        self.grid = build_case14_full()
        self.v_init = np.full(self.grid.total_bus(), 1.04 + 0j)

    def _others_run_during(self, call):
        """Whether the main thread runs while another one is in `call`: with such a switch
        interval, only if the call lets the GIL go."""
        started, stop, seen = threading.Event(), threading.Event(), []

        def work():
            started.set()
            for i in range(200_000):
                if stop.is_set():
                    seen.append(i)
                    return
                call()

        interval = sys.getswitchinterval()
        thread = threading.Thread(target=work)
        sys.setswitchinterval(1000.)
        try:
            thread.start()
            started.wait()
            stop.set()
            thread.join(timeout=60.)
        finally:
            sys.setswitchinterval(interval)
        self.assertFalse(thread.is_alive())
        return bool(seen)

    def test_ac_pf_releases_the_gil(self):
        self.assertTrue(self._others_run_during(lambda: self.grid.ac_pf(self.v_init, 10, 1e-8)))

    def test_apply_releases_the_gil(self):
        ids = np.arange(len(self.grid.get_loads()))
        delta = GridDelta.from_arrays(self.grid, {"load_p": (ids, np.full(len(ids), 5.))})
        self.assertTrue(self._others_run_during(lambda: delta.apply(self.grid)))

    def test_same_results_as_one_after_the_other(self):
        ids = np.arange(len(self.grid.get_loads()))
        p = np.array([el.target_p_mw for el in self.grid.get_loads()])
        deltas = [GridDelta.from_arrays(self.grid, {"load_p": (ids, p * (1. + 0.002 * k))}) for k in range(64)]

        def solve(delta):
            grid = self.grid.copy()
            delta.apply(grid)
            v = np.array(grid.ac_pf(self.v_init, 10, 1e-8))
            return v, np.array(grid.get_line_res1()[0])

        alone = [solve(delta) for delta in deltas]
        with ThreadPoolExecutor(8) as pool:
            together = list(pool.map(solve, deltas))
        for (v, p1), (v_t, p1_t) in zip(alone, together):
            self.assertGreater(len(v), 0)
            np.testing.assert_array_equal(v, v_t)
            np.testing.assert_array_equal(p1, p1_t)


if __name__ == "__main__":
    unittest.main()
