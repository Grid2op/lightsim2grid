# Copyright (c) 2023, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid a implements a c++ backend targeting the Grid2Op platform.


import lightsim2grid
from lightsim2grid.gridmodel import init_from_pandapower
import pandapower as pp
import pandapower.networks as pn
import unittest
import numpy as np
import warnings
import pdb
from lightsim2grid.tests._slack_helpers import join_slack_gen
from _regulated_element import gen_regulates_bus


class TestDCLine(unittest.TestCase):
    def setUp(self) -> None:
        self.net = pn.case14()
        pp.create_dcline(self.net, from_bus=12, to_bus=13, p_mw=1e2, loss_percent=1.2, loss_mw=25, vm_from_pu=1.01, vm_to_pu=1.02)
        return super().setUp()
    
    def test_init(self):
        
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            model = init_from_pandapower(self.net)
        # different convention in pandapower and lightsim for now
        assert model.get_dclines()[0].target_p1_mw == -100.

    def _aux_test_dc(self):
        # init ls
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            model = init_from_pandapower(self.net)
        assert model.get_dclines()[0].target_p1_mw == -self.net.dcline["p_mw"].values
        
        # run the dc powerflow for the reference
        pp.rundcpp(self.net, lightsim2grid=False, init="flat")
        theta_ref = 1.0 * self.net.res_bus["va_degree"].values
        p_ref = 1.0 * self.net.res_bus["p_mw"].values
        
        # run the dc powerflow for lightsim2grid
        Vinit = np.ones(self.net.bus.shape[0], dtype=np.complex128) * model.get_init_vm_pu()
        V_ls = model.dc_pf(Vinit, 1, 1.)
        theta_ls = np.rad2deg(np.angle(V_ls))
        p_ls = 1.0 * model.get_Sbus_solver() * model.get_sn_mva()
        
        # different convention in pandapower and lightsim for now
        assert np.allclose(model.get_dclines()[0].res_p1_mw, -self.net.res_dcline["p_from_mw"].values)
        assert np.allclose(model.get_dclines()[0].res_p2_mw, -self.net.res_dcline["p_to_mw"].values)
        # check results are the same
        assert np.allclose(theta_ref, theta_ls)
        # assert np.allclose(p_ref, -1.0 * np.real(p_ls))  # pp does not use that
        
        BDC_ref = self.net._ppc["internal"]["Bbus"].todense()
        BDC_ls = model.get_dcYbus_solver().todense()
        assert np.abs(BDC_ls - BDC_ref).max() <= 1e-6

    def _aux_test_ac(self, max_iteration=10, tolerance_mva=1e-08):
        # init ls
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            model = init_from_pandapower(self.net)
        assert model.get_dclines()[0].target_p1_mw == -self.net.dcline["p_mw"].values
        
        # run the dc powerflow for the reference
        pp.runpp(self.net, lightsim2grid=False, init="flat", v_debug=True,
                 max_iteration=max_iteration, tolerance_mva=tolerance_mva)
        theta_ref = 1.0 * self.net.res_bus["va_degree"].values
        p_ref = 1.0 * self.net.res_bus["p_mw"].values
        
        # run the dc powerflow for lightsim2grid (init from V or pp)
        Vinit_pp = np.ones(self.net.bus.shape[0], dtype=np.complex128)
        Vinit_pp *= self.net._ppc["internal"]["Vm_it"][:,0]
        Vinit_pp *= np.exp(1J * self.net._ppc["internal"]["Va_it"][:,0])
        V_ls = model.ac_pf(Vinit_pp, max_iteration, tolerance_mva)
        theta_ls = np.rad2deg(np.angle(V_ls))
        p_ls = 1.0 * model.get_Sbus_solver() * model.get_sn_mva()
        
        # different convention in pandapower and lightsim for now
        assert np.allclose(model.get_dclines()[0].res_p1_mw, -self.net.res_dcline["p_from_mw"].values)
        assert np.allclose(model.get_dclines()[0].res_p2_mw, -self.net.res_dcline["p_to_mw"].values)
        # check results are the same
        assert np.allclose(theta_ref, theta_ls)
        # assert np.allclose(p_ref, -1.0 * np.real(p_ls))  # pp does not use that
        
        Y_ref = self.net._ppc["internal"]["Ybus"].todense()
        Y_ls = model.get_Ybus_solver().todense()
        assert np.abs(Y_ls - Y_ref).max() <= 1e-6
        
    def test_dc_powerflow_without_loss(self):
        self.net.dcline["loss_mw"] = 0.
        self.net.dcline["loss_percent"] = 0.
        self._aux_test_dc()

    def test_dc_powerflow_without_loss_mw(self):
        self.net.dcline["loss_mw"] = 0.
        self._aux_test_dc()

    def test_dc_powerflow_without_loss_pct(self):
        self.net.dcline["loss_percent"] = 0.
        self._aux_test_dc()

    def test_dc_powerflow(self):
        self._aux_test_dc()

    def test_ac_powerflow(self):
        self._aux_test_ac()
        self.net.dcline["p_mw"] = 10.
        self._aux_test_ac()
        self.net.dcline["p_mw"] = 30.
        self._aux_test_ac()
        self.net.dcline["p_mw"] = 300.
        self._aux_test_ac()
        
        
class TestDCLineChangeBus(unittest.TestCase):
    def test_change_bus_from_python(self):
        """change_bus1_dcline / change_bus2_dcline were bound to their GridModelBusId
        overloads, which no python value converts to: every call raised a TypeError."""
        net = pn.case14()
        pp.create_dcline(net, from_bus=3, to_bus=12, p_mw=5., loss_percent=1., loss_mw=0.5,
                         vm_from_pu=1.01, vm_to_pu=1.01)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        grid.change_bus1_dcline(0, 4)
        grid.change_bus2_dcline(0, 11)
        dcline = grid.get_dclines()[0]
        self.assertEqual((dcline.bus1_id, dcline.bus2_id), (4, 11))


class TestDCLineHoldsASlackBus(unittest.TestCase):
    def test_station_set_point_on_a_slack_bus(self):
        """A slack bus whose magnitude only a voltage-regulating converter station holds (the
        slack generator there does not regulate) had a free magnitude: the rule giving the
        slack buses their voltage role looked at generators and storage units, never at the
        stations, so the station's set-point was ignored. Since step 1 of the slack refactor
        (docs/dev_notes/slack_handling_refactor.md) a slack bus follows the rule of every
        bus: the station holds it, in a distributed-slack Newton and in a single-slack one."""
        from lightsim2grid.algorithm import AlgorithmType
        net = pn.case14()
        target_vm = 1.07  # the set-point of the generator on bus 5, which must agree with it
        pp.create_dcline(net, from_bus=12, to_bus=5, p_mw=10., loss_percent=1.2, loss_mw=0.5,
                         vm_from_pu=1.01, vm_to_pu=target_vm)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        gen_on_5 = [k for k, gen in enumerate(grid.get_generators()) if gen.bus_id == 5]
        self.assertEqual(len(gen_on_5), 1)
        join_slack_gen(grid, gen_on_5[0], 0.5)
        grid.set_gen_voltage_regulator_on(gen_on_5[0], False)

        for algo in (AlgorithmType.NR_SparseLU, AlgorithmType.NRSing_SparseLU):
            with self.subTest(algo=algo):
                grid.change_algorithm(algo)
                V = grid.ac_pf(np.ones(net.bus.shape[0], dtype=complex), 20, 1e-10)
                self.assertEqual(V.shape[0], net.bus.shape[0])
                self.assertAlmostEqual(abs(V[5]), target_vm, places=8)

    def test_remote_regulator_on_a_station_bus_slack_or_not(self):
        """PR #343: a generator on the station's bus regulating ANOTHER bus. The station holds
        its bus, which is therefore PV, so that bus' reactive balance is not an equation and the
        generator's reactive output cannot hold the remote voltage: the grid is refused, with
        the same message whether or not the bus is a slack bus. Before step 1 of the slack
        refactor a slack bus was the exception -- the station was ignored there and the solve
        converged on a voltage it did not hold -- and the slack has no say in voltage any more."""
        from lightsim2grid.algorithm import AlgorithmType
        net = pn.case14()
        pp.create_dcline(net, from_bus=12, to_bus=5, p_mw=10., loss_percent=1.2, loss_mw=0.5,
                         vm_from_pu=1.01, vm_to_pu=1.07)
        regulated_bus = 4  # a PQ bus of case14

        messages = {}
        for is_slack in (True, False):
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                grid = init_from_pandapower(net)
            gen_on_5 = [k for k, gen in enumerate(grid.get_generators()) if gen.bus_id == 5]
            self.assertEqual(len(gen_on_5), 1)
            if is_slack:
                join_slack_gen(grid, gen_on_5[0], 0.5)
            gen_regulates_bus(grid, gen_on_5[0], regulated_bus)
            for algo in (AlgorithmType.NR_SparseLU, AlgorithmType.NRSing_SparseLU):
                with self.subTest(is_slack=is_slack, algo=algo):
                    grid.change_algorithm(algo)
                    with self.assertRaises(RuntimeError) as exc:
                        grid.ac_pf(np.ones(net.bus.shape[0], dtype=complex), 20, 1e-10)
                    self.assertIn("its OWN bus has no reactive (Q) equation", str(exc.exception))
                    messages[(is_slack, algo)] = str(exc.exception)
        # no distinction between a slack bus and any other
        for algo in (AlgorithmType.NR_SparseLU, AlgorithmType.NRSing_SparseLU):
            self.assertEqual(messages[(True, algo)], messages[(False, algo)])


if __name__ == "__main__":
    unittest.main()
