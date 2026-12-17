# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Every converter gives every element of the grid it builds a substation id, static
generators, SVCs and HVDC lines (hence their converter stations) included."""

import unittest
import warnings

import numpy as np

from lightsim2grid.network import LSGrid


def _missing_subids(grid):
    """(kind, element id) of every element whose substation id is not set"""
    missing = []
    one_side = {"load": grid.get_loads(), "gen": grid.get_generators(),
                "sgen": grid.get_static_generators(), "storage": grid.get_storages(),
                "shunt": grid.get_shunts(), "svc": grid.get_svcs()}
    for kind, container in one_side.items():
        missing += [(kind, el.id) for el in container if el.sub_id < 0]
    two_sides = {"line": grid.get_lines(), "trafo": grid.get_trafos(), "dcline": grid.get_dclines()}
    for kind, container in two_sides.items():
        missing += [(kind, el.id) for el in container if el.sub1_id < 0 or el.sub2_id < 0]
    return missing


class TestSubidSetters(unittest.TestCase):
    def _grid(self):
        grid = LSGrid()
        grid.init_bus(3, 1, np.full(3, 20.), 0, 0)
        grid.init_sgens(np.array([1.]), np.array([0.]), np.array([0.]), np.array([2.]),
                        np.array([-1.]), np.array([1.]), np.array([2]))
        grid.init_dclines(np.array([0]), np.array([1]), np.array([1.]), np.array([0.]),
                          np.array([0.]), np.array([1.]), np.array([1.]),
                          np.array([-1.]), np.array([1.]), np.array([-1.]), np.array([1.]))
        return grid

    def test_sgen(self):
        grid = self._grid()
        self.assertEqual(grid.get_static_generators()[0].sub_id, -1)
        grid.set_sgen_to_subid(np.array([2]))
        self.assertEqual(grid.get_static_generators()[0].sub_id, 2)

    def test_dcline_and_its_stations(self):
        grid = self._grid()
        grid.set_dcline_to_sub1_id(np.array([0]))
        grid.set_dcline_to_sub2_id(np.array([1]))
        dcline = grid.get_dclines()[0]
        self.assertEqual((dcline.sub1_id, dcline.sub2_id), (0, 1))

    def test_wrong_size_or_negative(self):
        grid = self._grid()
        with self.assertRaises(Exception):
            grid.set_sgen_to_subid(np.array([0, 1]))
        with self.assertRaises(Exception):
            grid.set_dcline_to_sub1_id(np.array([-1]))
        with self.assertRaises(Exception):
            grid.set_svc_to_subid(np.array([0]))  # no SVC in this grid

    def test_check_grid_range(self):
        grid = self._grid()
        grid.set_sgen_to_subid(np.array([3]))  # only 3 substations
        with self.assertRaises(Exception):
            grid.check_grid()

    def test_kept_by_copy_and_pickle(self):
        import pickle
        grid = self._grid()
        grid.set_sgen_to_subid(np.array([2]))
        grid.set_dcline_to_sub1_id(np.array([0]))
        grid.set_dcline_to_sub2_id(np.array([1]))
        for other in (grid.copy(), pickle.loads(pickle.dumps(grid))):
            self.assertEqual(other.get_static_generators()[0].sub_id, 2)
            self.assertEqual((other.get_dclines()[0].sub1_id, other.get_dclines()[0].sub2_id), (0, 1))


class TestSubidPandapower(unittest.TestCase):
    def _net(self):
        import pandapower as pp
        import pandapower.networks as pn
        net = pn.case14()
        pp.create_sgen(net, bus=4, p_mw=3., q_mvar=1.)
        pp.create_sgen(net, bus=11, p_mw=2., q_mvar=0., in_service=False)
        pp.create_dcline(net, from_bus=3, to_bus=12, p_mw=5., loss_percent=1., loss_mw=0.5,
                         vm_from_pu=1.01, vm_to_pu=1.01)
        return net

    def test_every_element(self):
        from lightsim2grid.network import init_from_pandapower
        net = self._net()
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        self.assertEqual(_missing_subids(grid), [])
        np.testing.assert_array_equal([el.sub_id for el in grid.get_static_generators()], [4, 11])
        dcline = grid.get_dclines()[0]
        self.assertEqual((dcline.sub1_id, dcline.sub2_id), (3, 12))

    def test_without_init_subid(self):
        # grid2op's pandapower backend sets the substation of the elements it knows; the
        # loader still sets the others
        from lightsim2grid.network import init_from_pandapower
        net = self._net()
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net, init_subid=False)
        np.testing.assert_array_equal([el.sub_id for el in grid.get_static_generators()], [4, 11])
        dcline = grid.get_dclines()[0]
        self.assertEqual((dcline.sub1_id, dcline.sub2_id), (3, 12))
        self.assertEqual(grid.get_loads()[0].sub_id, -1)


class TestSubidPypowsybl(unittest.TestCase):
    def test_every_element(self):
        try:
            import pypowsybl as pypo
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        from lightsim2grid.network import init_from_pypowsybl
        net = pypo.network.create_four_substations_node_breaker_network()
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pypowsybl(net)
        self.assertGreater(len(grid.get_svcs()), 0)
        self.assertGreater(len(grid.get_dclines()), 0)
        self.assertEqual(_missing_subids(grid), [])


class TestSubidPowerModelsMatpower(unittest.TestCase):
    def test_every_element(self):
        from lightsim2grid.network import init_from_matpower
        from test_init_from_matpower import _toy_mpc, TestInitFromMatpowerDCLine
        raw = _toy_mpc()
        raw["dcline"] = np.array([TestInitFromMatpowerDCLine._dcline_row(),
                                  TestInitFromMatpowerDCLine._dcline_row(status=0)])
        grid = init_from_matpower(raw)
        self.assertEqual(len(grid.get_dclines()), 2)
        # the second line is out of service: it keeps its substations all the same
        self.assertEqual(_missing_subids(grid), [])
        # one substation per bus, the toy case's buses 20 and 40 are its second and fourth
        np.testing.assert_array_equal([(el.sub1_id, el.sub2_id) for el in grid.get_dclines()],
                                      [(1, 3), (1, 3)])


if __name__ == "__main__":
    unittest.main()
