# Copyright (c) 2025, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

import os
import pickle
import tempfile
import unittest
import warnings
import numpy as np

import pypowsybl.network as pp_network
import pypowsybl.loadflow as pp_lf

import grid2op
from grid2op.Chronics import ChangeNothing

from lightsim2grid import LightSimBackend
from lightsim2grid.network import init_from_pypowsybl
from lightsim2grid.lightsim2grid_cpp import (TimeSeriesCPP, AlgorithmType,
                                              ContingencyAnalysisCPP, ViolationElementType)


from test_match_with_pypowsybl.utils_for_slack import (
    get_pypowsybl_parameters,
    get_same_slack
)
from _aux_make_hvdc import make_case14_hvdc

class BaseDiscoOneSide:      
    """Test the information are correctly computed on the gridmodel side in all 4 cases"""  
    def synch_status_both_side(self):
        return True
    def ignore_status_global(self):
        return False
    
    def setUp(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.env = grid2op.make("l2rpn_case14_sandbox", test=True, backend=LightSimBackend())
        self.model = self.env.backend._grid
        self.model.set_ignore_status_global(self.ignore_status_global())
        self.model.set_synch_status_both_side(self.synch_status_both_side())
    
    def test_pickle(self):
        """test pickle does not lose the info"""
        with tempfile.TemporaryDirectory() as tmpdir:
            with open(os.path.join(tmpdir, "test_pickle.pickle"), "wb") as f:
                pickle.dump(self.model, f)
            with open(os.path.join(tmpdir, "test_pickle.pickle"), "rb") as f:
                backend_1 = pickle.load(f)
        assert self.model.get_ignore_status_global() == backend_1.get_ignore_status_global()
        assert self.model.get_synch_status_both_side() == backend_1.get_synch_status_both_side()
    
    def test_copy(self):
        """test copy preserve the flags"""
        backend_1 = self.model.copy()
        assert self.model.get_ignore_status_global() == backend_1.get_ignore_status_global()
        assert self.model.get_synch_status_both_side() == backend_1.get_synch_status_both_side()
        
    def test_gridmodel_line_global(self):
        """test disconnecting globally the line has the correct effect"""
        el_id = 0
        self.model.deactivate_powerline(el_id)
        if self.ignore_status_global():
            assert self.model.get_lines()[el_id].connected_global
        else:
            assert not self.model.get_lines()[el_id].connected_global
        assert not self.model.get_lines()[el_id].connected1
        assert not self.model.get_lines()[el_id].connected2
        
        self.model.reactivate_powerline(el_id)
        assert self.model.get_lines()[el_id].connected_global
        assert self.model.get_lines()[el_id].connected1
        assert self.model.get_lines()[el_id].connected2
        
    @staticmethod
    def _statuses(el):
        return el.connected_global, el.connected1, el.connected2

    def _end_by_topo(self, grid, getter, el_id, side, value):
        el = getattr(grid, getter)()[el_id]
        change = np.zeros(self.env.dim_topo, dtype=bool)
        new_values = np.zeros(self.env.dim_topo, dtype=int)
        pos = el.pos1_topo_vect if side == 1 else el.pos2_topo_vect
        change[pos] = True
        new_values[pos] = value
        grid.update_topo(change, new_values)

    def test_side_setters_as_topo(self):
        """The per-end setters (deactivate_powerline_side1, reactivate_trafo_side2...) give the
        statuses a topology update of that end gives, under each line-status flag combination
        (the other end follows with synch_status_both_side, the global status is on while one
        end is). They used to change the end alone: the other end never followed, and
        opening both ends one after the other left the branch globally connected."""
        for getter, setter in (("get_lines", "powerline"), ("get_trafos", "trafo")):
            for steps in ([(1, -1)], [(2, -1)], [(1, -1), (2, -1)], [(1, -1), (2, -1), (1, 1)],
                          [(1, -1), (1, 1)], [(2, -1), (1, -1), (2, 1), (1, 1)]):
                with self.subTest(element=setter, steps=steps):
                    by_setter, by_topo = self.model.copy(), self.model.copy()
                    for side, value in steps:
                        action = "deactivate" if value < 0 else "reactivate"
                        getattr(by_setter, f"{action}_{setter}_side{side}")(0)
                        self._end_by_topo(by_topo, getter, 0, side, value)
                    self.assertEqual(self._statuses(getattr(by_setter, getter)()[0]),
                                     self._statuses(getattr(by_topo, getter)()[0]))

    def test_gridmodel_line_side1_topo(self):
        """test disconnecting the line side1 when updated from topology"""
        el_id = 0
        change = np.zeros(self.env.dim_topo, dtype=bool)
        new_values = np.zeros(self.env.dim_topo, dtype=int)
        el_tp = self.env.line_or_pos_topo_vect[el_id]
        change[el_tp] = True
        new_values[el_tp] = -1
        
        self.model.update_topo(change, new_values)
        if self.ignore_status_global():
            assert self.model.get_lines()[el_id].connected_global
        assert not self.model.get_lines()[el_id].connected1

        if self.synch_status_both_side():
            if not self.ignore_status_global():
                assert not self.model.get_lines()[el_id].connected_global
            assert not self.model.get_lines()[el_id].connected2
        else:
            assert self.model.get_lines()[el_id].connected2

        line = self.model.get_lines()[el_id]
        if self.synch_status_both_side():
            # both sides disconnected: all effective coeffs must be zero
            assert np.isclose(line.yac_eff_11, 0.)
            assert np.isclose(line.yac_eff_12, 0.)
            assert np.isclose(line.yac_eff_21, 0.)
            assert np.isclose(line.yac_eff_22, 0.)
        else:
            # side 1 open, side 2 connected: Kron-reduce the open end out
            assert np.isclose(line.yac_eff_11, 0.)
            assert np.isclose(line.yac_eff_12, 0.)
            assert np.isclose(line.yac_eff_21, 0.)
            assert np.isclose(line.yac_eff_22,
                              line.yac_22 - line.yac_21 * line.yac_12 / line.yac_11)

        # now reconnects it
        new_values[el_tp] = 1
        self.model.update_topo(change, new_values)
        if self.ignore_status_global():
            assert self.model.get_lines()[el_id].connected_global
        assert self.model.get_lines()[el_id].connected1

        if self.synch_status_both_side():
            assert self.model.get_lines()[el_id].connected_global
            assert self.model.get_lines()[el_id].connected2
        else:
            assert self.model.get_lines()[el_id].connected2

        line = self.model.get_lines()[el_id]
        # both sides connected: effective coeffs must equal raw coeffs
        assert np.isclose(line.yac_eff_11, line.yac_11)
        assert np.isclose(line.yac_eff_12, line.yac_12)
        assert np.isclose(line.yac_eff_21, line.yac_21)
        assert np.isclose(line.yac_eff_22, line.yac_22)

    def test_gridmodel_line_side2_topo(self):
        """test disconnecting the line side2 when updated from topology"""
        el_id = 0
        change = np.zeros(self.env.dim_topo, dtype=bool)
        new_values = np.zeros(self.env.dim_topo, dtype=int)
        el_tp = self.env.line_ex_pos_topo_vect[el_id]
        change[el_tp] = True
        new_values[el_tp] = -1
        
        self.model.update_topo(change, new_values)
        if self.ignore_status_global():
            assert self.model.get_lines()[el_id].connected_global
        assert not self.model.get_lines()[el_id].connected2

        if self.synch_status_both_side():
            if not self.ignore_status_global():
                assert not self.model.get_lines()[el_id].connected_global
            assert not self.model.get_lines()[el_id].connected1
        else:
            assert self.model.get_lines()[el_id].connected1

        line = self.model.get_lines()[el_id]
        if self.synch_status_both_side():
            # both sides disconnected: all effective coeffs must be zero
            assert np.isclose(line.yac_eff_11, 0.)
            assert np.isclose(line.yac_eff_12, 0.)
            assert np.isclose(line.yac_eff_21, 0.)
            assert np.isclose(line.yac_eff_22, 0.)
        else:
            # side 1 connected, side 2 open: Kron-reduce the open end out
            assert np.isclose(line.yac_eff_11,
                              line.yac_11 - line.yac_21 * line.yac_12 / line.yac_22)
            assert np.isclose(line.yac_eff_12, 0.)
            assert np.isclose(line.yac_eff_21, 0.)
            assert np.isclose(line.yac_eff_22, 0.)

        # now reconnects it
        new_values[el_tp] = 1
        self.model.update_topo(change, new_values)
        if self.ignore_status_global():
            assert self.model.get_lines()[el_id].connected_global
        assert self.model.get_lines()[el_id].connected2

        if self.synch_status_both_side():
            assert self.model.get_lines()[el_id].connected_global
            assert self.model.get_lines()[el_id].connected1
        else:
            assert self.model.get_lines()[el_id].connected1

        line = self.model.get_lines()[el_id]
        # both sides connected: effective coeffs must equal raw coeffs
        assert np.isclose(line.yac_eff_11, line.yac_11)
        assert np.isclose(line.yac_eff_12, line.yac_12)
        assert np.isclose(line.yac_eff_21, line.yac_21)
        assert np.isclose(line.yac_eff_22, line.yac_22)
            
    # def test_gridmodel_line_side1_changebus(self):
    #     """test disconnecting the line side1, when updated from change_bus"""
    #     # TODO lightsim2grid forbid this atm
    #     el_id = 0        
    #     self.model.change_bus_powerline_or(el_id, -1)
    #     if self.ignore_status_global():
    #         assert self.model.get_lines()[el_id].connected_global
    #     assert not self.model.get_lines()[el_id].connected1
        
    #     if self.synch_status_both_side():
    #         if not self.ignore_status_global():
    #             assert not self.model.get_lines()[el_id].connected_global
    #         assert not self.model.get_lines()[el_id].connected2
    #     else:
    #         assert self.model.get_lines()[el_id].connected2
        
    #     # now reconnects it
    #     self.model.change_bus_powerline_or(el_id, self.model.get_lines()[el_id].sub1_id)
    #     if self.ignore_status_global():
    #         assert self.model.get_lines()[el_id].connected_global
    #     assert self.model.get_lines()[el_id].connected1
        
    #     if self.synch_status_both_side():
    #         assert self.model.get_lines()[el_id].connected_global
    #         assert self.model.get_lines()[el_id].connected2
    #     else:
    #         assert self.model.get_lines()[el_id].connected2
            
    def test_gridmodel_line_both_sides_topo(self):
        """test disconnecting both sides of the line"""
        el_id = 0
        change = np.zeros(self.env.dim_topo, dtype=bool)
        new_values = np.zeros(self.env.dim_topo, dtype=int)
        el_tp1 = self.env.line_or_pos_topo_vect[el_id]
        el_tp2 = self.env.line_ex_pos_topo_vect[el_id]
        change[el_tp1] = True
        new_values[el_tp1] = -1
        change[el_tp2] = True
        new_values[el_tp2] = -1
        
        self.model.update_topo(change, new_values)
        assert not self.model.get_lines()[el_id].connected1
        assert not self.model.get_lines()[el_id].connected2
        if self.ignore_status_global():
            # flag not modified
            assert self.model.get_lines()[el_id].connected_global
        else:
            # automatic disconnection: both sides are disconnected
            assert not self.model.get_lines()[el_id].connected_global

        line = self.model.get_lines()[el_id]
        # both sides disconnected: all effective coeffs must be zero
        assert np.isclose(line.yac_eff_11, 0.)
        assert np.isclose(line.yac_eff_12, 0.)
        assert np.isclose(line.yac_eff_21, 0.)
        assert np.isclose(line.yac_eff_22, 0.)

        # now reconnects it
        new_values[el_tp1] = 1
        new_values[el_tp2] = 1
        self.model.update_topo(change, new_values)
        assert self.model.get_lines()[el_id].connected1
        assert self.model.get_lines()[el_id].connected2
        # both sides are reconnected, so this should reconnect this automatically
        # if it was disconnected
        assert self.model.get_lines()[el_id].connected_global

        line = self.model.get_lines()[el_id]
        # both sides connected: effective coeffs must equal raw coeffs
        assert np.isclose(line.yac_eff_11, line.yac_11)
        assert np.isclose(line.yac_eff_12, line.yac_12)
        assert np.isclose(line.yac_eff_21, line.yac_21)
        assert np.isclose(line.yac_eff_22, line.yac_22)
        
    
class GridModelDiscoOneSideTF(BaseDiscoOneSide, unittest.TestCase):
    pass


class GridModelDiscoOneSideTT(BaseDiscoOneSide, unittest.TestCase):
    def synch_status_both_side(self):
        return True
    def ignore_status_global(self):
        return True
    
    
class GridModelDiscoOneSideFT(BaseDiscoOneSide, unittest.TestCase):
    def synch_status_both_side(self):
        return False
    def ignore_status_global(self):
        return True
    
    
class GridModelDiscoOneSideFF(BaseDiscoOneSide, unittest.TestCase):
    def synch_status_both_side(self):
        return False
    def ignore_status_global(self):
        return False
    
    
class TestPFOk(unittest.TestCase):    
    """test powerflows are correctly working when powerlines are disconnected"""
    def setUp(self, grid_nm="ieee118"):
        fun_create = getattr(pp_network, f"create_{grid_nm}")
        self.net_ref = fun_create()
        self.net_datamodel = fun_create()

        # initialize constant stuff
        self.max_it = 10
        self.tol = 1e-8  # tolerance for the solver
        self.tol_test = 3e-4  # tolerance for the test (2 matrices are equal if the l_1 of their difference is less than this)
        self.tol_V = 1e-6
        self.slack_vl_id_pypow, self.ls_slack = get_same_slack(grid_nm)
        if grid_nm == "ieee118":
            self.gen_slack_id = 29
        elif grid_nm == "ieee300":
            self.gen_slack_id = "B7049-G"
            self.gen_slack_id = 55
        else:
            self.gen_slack_id = 0
            
        # not really used as the grid is loaded elsewhere
        dir_path = os.path.dirname(os.path.realpath(__file__))
        self.path = os.path.join(dir_path, "case_14_iidm")
        
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            self.env = grid2op.make(
                "blank", 
                test=True,
                grid_path=self.path,
                n_busbar=1,
                _add_to_name=f"{type(self).__name__}_{grid_nm}",
                chronics_class=ChangeNothing,
                backend = LightSimBackend(
                    loader_method="pypowsybl",
                    gen_slack_id=self.gen_slack_id,
                    loader_kwargs={
                        "grid": self.net_datamodel,
                        "use_buses_for_sub": True,
                        "sort_index": False,
                        "use_grid2op_default_names": False,
                    }))
        self.model = self.env.backend._grid
        self.model.set_ignore_status_global(True)
        self.model.set_synch_status_both_side(False)
    
    def assert_equal(self, tmp, ref, error="", tol=None):
        assert np.all(tmp.shape == ref.shape), f"vector does not have the same shape for {error}"
        if tol is None:
            tol = self.tol_test
        assert np.max(np.abs(tmp - ref)) <= tol, f"{error}: {np.max(np.abs(tmp - ref))} > {tol}"
        assert np.mean(np.abs(tmp - ref)) <= tol, f"{error}: {np.mean(np.abs(tmp - ref))} > {tol}"
        
    def check_res(self, Vfinal, net, is_dc):
        assert Vfinal.shape[0] > 0, "powerflow diverged !"

        # final voltage vector
        va_rad_ls = np.angle(Vfinal)
        vm_pu_ls = np.abs(Vfinal)
        va_rad_pypow = np.deg2rad(net.get_buses()["v_angle"].values)
        vm_pu_pypow = (
            net.get_buses()["v_mag"].values / 
            net.get_voltage_levels().loc[net.get_buses()["voltage_level_id"], "nominal_v"].values
            )
        self.assert_equal(va_rad_ls, va_rad_pypow, "error for voltage angle", self.tol_V)
        if not is_dc:
            self.assert_equal(vm_pu_ls, vm_pu_pypow, "error for voltage magnitude", self.tol_V)
    
        # check lines
        l_is = self.net_ref.get_lines()["connected1"]
        por, qor, vor, aor = self.model.get_line_res1()
        self.assert_equal(por[l_is], net.get_lines()["p1"].values[l_is], "error for p_from")
        if not is_dc:
            self.assert_equal(qor[l_is], net.get_lines()["q1"].values[l_is], "error for q_from")
            self.assert_equal(aor[l_is], net.get_lines()["i1"].values[l_is] * 1e-3, "error for i_from_ka")
            vor_pp = net.get_buses().loc[net.get_lines().loc[l_is, "bus1_id"].values]["v_mag"].values
            self.assert_equal(vor[l_is], vor_pp, "error for vor_pp")

        # check trafo
        f_is = self.net_ref.get_2_windings_transformers()["connected2"]
        plv, qlv, vlv, alv = self.model.get_trafo_res2()
        self.assert_equal(plv[f_is], net.get_2_windings_transformers()["p2"].values[f_is], "error for p_lv_mw")
        if not is_dc:
            self.assert_equal(qlv[f_is], net.get_2_windings_transformers()["q2"].values[f_is], "error for q_lv_mvar")
            self.assert_equal(alv[f_is], net.get_2_windings_transformers()["i2"].values[f_is] * 1e-3, "error for i_lv_ka")
            vlv_pp = net.get_buses().loc[net.get_2_windings_transformers().loc[f_is, "bus2_id"].values]["v_mag"].values
            self.assert_equal(vlv[f_is], vlv_pp, "error for vlv_pp")

        # check loads
        l_is = self.net_ref.get_loads()["connected"].values
        load_p, load_q, load_v = self.model.get_loads_res()
        self.assert_equal(load_p[l_is], net.get_loads()["p"].values[l_is], "error for load p_mw")
        if not is_dc:
            self.assert_equal(load_q[l_is], net.get_loads()["q"].values[l_is], "error for load q_mvar")

        # check generators
        g_is = self.net_ref.get_generators()["connected"]
        prod_p, prod_q, prod_v = self.model.get_gen_res()
        
        self.assert_equal(prod_p[g_is], -net.get_generators()["p"].values[g_is], "error for gen p_mw")     
        if not is_dc:
            self.assert_equal(prod_q[g_is], -net.get_generators()["q"].values[g_is], "error for gen q_mvar")
            v_gen_pp = net.get_buses().loc[net.get_generators().loc[g_is, "bus_id"].values]["v_mag"].values
            self.assert_equal(prod_v[g_is], v_gen_pp, "error for prod_v")
        
        # check shunts
        s_is = self.net_ref.get_shunt_compensators()["connected"]
        shunt_p, shunt_q, shunt_v = self.model.get_shunts_res()
        self.assert_equal(shunt_p[s_is], net.get_shunt_compensators()["p"].values[s_is], "error for shunt p_mw")
        if not is_dc:
            self.assert_equal(shunt_q[s_is], net.get_shunt_compensators()["q"].values[s_is], "error for shunt q_mvar")

    def run_ref_pf(self, net, is_dc=False):
        if is_dc:
            params = get_pypowsybl_parameters(self.slack_vl_id_pypow)
            res_pypow = pp_lf.run_dc(net, params)
        else: 
            params = get_pypowsybl_parameters(self.slack_vl_id_pypow)
            res_pypow = pp_lf.run_ac(net, params)
            
        # and update the slack...
        try:
            slack_abs = res_pypow[0].slack_bus_results[0].active_power_mismatch
        except AttributeError:
            # legacy pypowsybl version
            slack_abs = res_pypow[0].slack_bus_active_power_mismatch
            
        net.update_generators(
            id=net.get_generators().index[self.gen_slack_id],
            p=net.get_generators().iloc[self.gen_slack_id]["p"]-slack_abs)
    
    def test_gridmodel_line_side1_ac(self, is_dc=False):
        """test disconnecting the line side1"""
        # update lightsim2grid
        el_id = 0
        change = np.zeros(self.env.dim_topo, dtype=bool)
        new_values = np.zeros(self.env.dim_topo, dtype=int)
        el_tp = self.env.line_or_pos_topo_vect[el_id]
        change[el_tp] = True
        new_values[el_tp] = -1
        self.model.update_topo(change, new_values)
        
        # sanity check
        # by setting the side 1 alone
        # on busbar 2
        model2 = init_from_pypowsybl(
            self.net_datamodel,
            slack_bus_id=self.ls_slack,
            buses_for_sub=True,
            sort_index=False,
            n_busbar_per_sub=2)
        model2.change_bus1_powerline(el_id, model2.get_lines()[el_id].sub1_id + len(model2.get_substations()))
        V0 = np.full(model2.total_bus(),
                     fill_value=1.0,
                     dtype=complex)
        if is_dc:
            Vres = model2.dc_pf(V0, 1, self.tol)
        else:
            Vres = model2.ac_pf(V0, self.max_it, self.tol)
            
        # update pypowsybl
        self.net_ref.update_lines(
            id=self.model.get_lines()[el_id].name,
            connected1=False,
        )
        
        # compute powerflows
        self.run_ref_pf(self.net_ref, is_dc)
        V0 = np.full(self.model.total_bus(),
                     fill_value=1.0,
                     dtype=complex)
        if is_dc:
            Vfinal = self.model.dc_pf(V0, 1, self.tol)
        else:
            Vfinal = self.model.ac_pf(V0, self.max_it, self.tol)
        
        
        # sanity check (for Vres, should match)
        model_init = self.model
        self.model = model2
        self.check_res(Vres[:118], self.net_ref, is_dc)
        
        # compare Vres[:118] and Vfinal
        self.model = model_init
        assert np.abs(Vres[:self.model.total_bus()] - Vfinal).max() <= self.tol, f"{np.abs(Vres[:self.model.total_bus()] - Vfinal).max()}"
        self.check_res(Vfinal, self.net_ref, is_dc)

    def test_gridmodel_line_side1_dc(self):
        self.test_gridmodel_line_side1_ac(is_dc=True)
        
    def test_gridmodel_trafo_side1_ac(self, is_dc=False):
        """test disconnecting the trafo side1, with ratio =/= 1"""
        self.tol_V = 1.8e-5  # TODO a bit large...
        self.tol_test = 9.9e-3  # TODO a bit large...
         
        # update lightsim2grid
        el_id = 0
        assert abs(self.model.get_trafos()[el_id].ratio - 1.) > 0.01
        change = np.zeros(self.env.dim_topo, dtype=bool)
        new_values = np.zeros(self.env.dim_topo, dtype=int)
        el_tp = self.env.line_or_pos_topo_vect[el_id + len(self.model.get_lines())]
        change[el_tp] = True
        new_values[el_tp] = -1
        self.model.update_topo(change, new_values)
        
        # sanity check
        # by setting the side 1 alone
        # on busbar 2
        model2 = init_from_pypowsybl(
            self.net_datamodel,
            slack_bus_id=self.ls_slack,
            buses_for_sub=True,
            sort_index=False,
            n_busbar_per_sub=2)
        model2.change_bus1_trafo(el_id, model2.get_trafos()[el_id].sub1_id + len(model2.get_substations()))
        V0 = np.full(model2.total_bus(),
                     fill_value=1.0,
                     dtype=complex)
        if is_dc:
            Vres = model2.dc_pf(V0, 1, self.tol)
        else:
            Vres = model2.ac_pf(V0, self.max_it, self.tol)
            
        # update pypowsybl
        self.net_ref.update_2_windings_transformers(
            id=self.model.get_trafos()[el_id].name,
            connected1=False,
        )
        
        # compute powerflows
        self.run_ref_pf(self.net_ref, is_dc)
        V0 = np.full(self.model.total_bus(),
                     fill_value=1.0,
                     dtype=complex)
        if is_dc:
            Vfinal = self.model.dc_pf(V0, 1, self.tol)
        else:
            Vfinal = self.model.ac_pf(V0, self.max_it, self.tol)
        
        
        # sanity check (for Vres, should match)
        model_init = self.model
        self.model = model2
        self.check_res(Vres[:118], self.net_ref, is_dc)
        
        # compare Vres[:118] and Vfinal
        self.model = model_init
        assert np.abs(Vres[:self.model.total_bus()] - Vfinal).max() <= self.tol, f"{np.abs(Vres[:self.model.total_bus()] - Vfinal).max()}"
        self.check_res(Vfinal, self.net_ref, is_dc)
    
    def test_gridmodel_trafo_side1_dc(self):
        self.test_gridmodel_trafo_side1_ac(is_dc=True)
        
    def test_gridmodel_trafo_side1_alpha_ac(self, is_dc=False):
        """test disconnecting the trafo side1, with phase shift != 0."""
        self.setUp("ieee300")  # the smaller grid does not have phase shifters
        
        # self.tol_V = 1.8e-5  # TODO a bit large...
        # self.tol_test = 9.9e-3  # TODO a bit large...
         
        # update lightsim2grid
        el_id = 85
        assert abs(self.model.get_trafos()[el_id].shift_rad) > 0.01
        change = np.zeros(self.env.dim_topo, dtype=bool)
        new_values = np.zeros(self.env.dim_topo, dtype=int)
        el_tp = self.env.line_or_pos_topo_vect[el_id + len(self.model.get_lines())]
        change[el_tp] = True
        new_values[el_tp] = -1
        self.model.update_topo(change, new_values)
        
        # sanity check
        # by setting the side 1 alone
        # on busbar 2
        # model2 = init_from_pypowsybl(
        #     self.net_datamodel,
        #     slack_bus_id=self.ls_slack,
        #     buses_for_sub=True,
        #     sort_index=False,
        #     n_busbar_per_sub=2)
        # model2.change_bus1_trafo(
        #     el_id,
        #     model2.get_trafos()[el_id].sub1_id + len(model2.get_substations()))
        # V0 = np.full(model2.total_bus(),
        #              fill_value=1.0,
        #              dtype=complex)
        # if is_dc:
        #     Vres = model2.dc_pf(V0, 1, self.tol)
        # else:
        #     Vres = model2.ac_pf(V0, self.max_it, self.tol)
            
        # update pypowsybl
        self.net_ref.update_2_windings_transformers(
            id=self.model.get_trafos()[el_id].name,
            connected1=False,
        )
        
        # compute powerflows
        self.run_ref_pf(self.net_ref, is_dc)
        V0 = np.full(self.model.total_bus(),
                     fill_value=1.0,
                     dtype=complex)
        if is_dc:
            Vfinal = self.model.dc_pf(V0, 1, self.tol)
        else:
            Vfinal = self.model.ac_pf(V0, self.max_it, self.tol)
        
        # sanity check (for Vres, should match)
        # model_init = self.model
        # self.model = model2
        # self.check_res(Vres[:len(model2.get_substations())], self.net_ref, is_dc)
        
        # compare Vres[:118] and Vfinal
        # self.model = model_init
        # assert np.abs(Vres[:self.model.total_bus()] - Vfinal).max() <= self.tol, f"{np.abs(Vres[:self.model.total_bus()] - Vfinal).max()}"
        self.check_res(Vfinal, self.net_ref, is_dc)
    
    def test_gridmodel_trafo_side1_alpha_dc(self):
        self.test_gridmodel_trafo_side1_alpha_ac(is_dc=True)


class TestImportHalfOpen(unittest.TestCase):
    """`init_from_pypowsybl(keep_half_open_lines=True)` models a branch connected on a
    single terminal as half-open (energized side kept, open end Kron-reduced), instead
    of fully deactivating it. Covers the static import path (the `TestPFOk` class above
    only exercises the grid2op `update_topo` path)."""

    LID = "L6-7-1"   # a line: side 1 opened
    TID = "T8-5-1"   # a transformer: side 2 opened
    GEN_SLACK_ID = 29

    def _open_sides(self, n):
        n.update_lines(id=self.LID, connected1=False)
        n.update_2_windings_transformers(id=self.TID, connected2=False)

    def _line(self, model):
        li = list(pp_network.create_ieee118().get_lines().index).index(self.LID)
        return model.get_lines()[li]

    def _trafo(self, model):
        ti = list(pp_network.create_ieee118().get_2_windings_transformers().index).index(self.TID)
        return model.get_trafos()[ti]

    def test_import_creates_half_open(self):
        n = pp_network.create_ieee118()
        self._open_sides(n)
        model = init_from_pypowsybl(n, gen_slack_id=self.GEN_SLACK_ID,
                                    sort_index=False, keep_half_open_lines=True)
        # line: side 1 open, side 2 energized, branch still globally connected
        line = self._line(model)
        assert not line.connected1
        assert line.connected2
        assert line.connected_global
        # open end Kron-reduced out; only the side-2 self admittance survives
        assert np.isclose(line.yac_eff_11, 0.)
        assert np.isclose(line.yac_eff_12, 0.)
        assert np.isclose(line.yac_eff_21, 0.)
        assert np.isclose(line.yac_eff_22,
                          line.yac_22 - line.yac_21 * line.yac_12 / line.yac_11)
        # transformer: side 2 open, side 1 energized
        tr = self._trafo(model)
        assert tr.connected1
        assert not tr.connected2
        assert tr.connected_global
        assert np.isclose(tr.yac_eff_22, 0.)
        assert np.isclose(tr.yac_eff_11,
                          tr.yac_11 - tr.yac_21 * tr.yac_12 / tr.yac_22)

    def test_import_keep_false_deactivates(self):
        """Default (keep_half_open_lines=False): a one-side-open branch is fully off."""
        n = pp_network.create_ieee118()
        self._open_sides(n)
        model = init_from_pypowsybl(n, gen_slack_id=self.GEN_SLACK_ID, sort_index=False)
        line = self._line(model)
        assert not line.connected1
        assert not line.connected2
        assert not line.connected_global
        tr = self._trafo(model)
        assert not tr.connected_global

    def _check_vs_olf(self, is_dc):
        slack_vl, _ = get_same_slack("ieee118")
        # reference: pypowsybl with the same one-sided outages, slack pinned by name
        nref = pp_network.create_ieee118()
        self._open_sides(nref)
        params = get_pypowsybl_parameters(slack_vl)
        res = pp_lf.run_dc(nref, params) if is_dc else pp_lf.run_ac(nref, params)
        slack_abs = res[0].slack_bus_results[0].active_power_mismatch
        gname = nref.get_generators().index[self.GEN_SLACK_ID]
        nref.update_generators(
            id=gname, p=nref.get_generators().iloc[self.GEN_SLACK_ID]["p"] - slack_abs)

        n = pp_network.create_ieee118()
        self._open_sides(n)
        model = init_from_pypowsybl(n, gen_slack_id=self.GEN_SLACK_ID,
                                    sort_index=False, keep_half_open_lines=True)
        nb = model.total_bus()
        V0 = np.full(nb, 1.0, dtype=complex)
        V = model.dc_pf(V0, 1, 1e-8) if is_dc else model.ac_pf(V0, 10, 1e-8)
        assert V.shape[0] > 0, "powerflow diverged"

        buses = nref.get_buses()
        vls = nref.get_voltage_levels()
        vm_ref = (buses["v_mag"] /
                  vls.loc[buses["voltage_level_id"], "nominal_v"].values).to_numpy()
        va_ref = np.deg2rad(buses["v_angle"].values)
        # tolerances follow TestPFOk (the trafo half-open is the looser one)
        assert np.abs(np.angle(V[:len(va_ref)]) - va_ref).max() <= 3e-5
        if not is_dc:
            assert np.abs(np.abs(V[:len(vm_ref)]) - vm_ref).max() <= 3e-5

    def test_import_half_open_ac_matches_olf(self):
        self._check_vs_olf(is_dc=False)

    def test_import_half_open_dc_matches_olf(self):
        self._check_vs_olf(is_dc=True)

    def _check_batch_algo_matches_direct_pf(self, is_dc):
        """Regression test for a bug in BaseBatchSolverSynch::compute_amps_flows /
        compute_active_power_flows: for a half-open branch (this class's setup), the
        open side's bus id is the `_deactivated_bus_id` (-1) sentinel, and these two
        functions used to index `_voltages` / `bus_vn_kv` with it directly (only the
        branch's *global* status was checked, never each side's own status). This used
        to report `NaN` (AC amps, when the open side was the one being measured) or huge
        bogus flows / `Inf` (DC, which has no Kron-reduced coefficients to cancel the
        garbage read). `TimeSeriesCPP` here stands in for the shared code path also used
        by `ContingencyAnalysisCPP` / `SecurityAnalysis`."""
        n = pp_network.create_ieee118()
        self._open_sides(n)
        model = init_from_pypowsybl(n, gen_slack_id=self.GEN_SLACK_ID,
                                    sort_index=False, keep_half_open_lines=True)
        nb_bus = model.total_bus()
        V0 = np.full(nb_bus, 1.0, dtype=complex)

        # reference: direct powerflow, using the already-correct per-branch
        # compute_results path (BranchContainer::_compute_results)
        V = model.dc_pf(V0, 1, 1e-8) if is_dc else model.ac_pf(V0, 10, 1e-8)
        assert V.shape[0] > 0, "powerflow diverged"
        line_ref = self._line(model)
        trafo_ref = self._trafo(model)

        # same case through the batch path (TimeSeriesCPP), which is what
        # TimeSerie / ContingencyAnalysis / SecurityAnalysis use under the hood
        gens = model.get_generators()
        loads = model.get_loads()
        sgens = model.get_static_generators()
        gen_p = np.array([[g.target_p_mw for g in gens]])
        sgen_p = np.array([[s.target_p_mw for s in sgens]]) if len(sgens) else np.zeros((1, 0))
        load_p = np.array([[ld.target_p_mw for ld in loads]])
        load_q = np.array([[ld.target_q_mvar for ld in loads]])

        ts = TimeSeriesCPP(model)
        if is_dc:
            ts.change_algorithm(AlgorithmType.DC_SparseLU)
        status = ts.compute_Vs(gen_p, sgen_p, load_p, load_q, V0, 10, 1e-8)
        assert status == 1, "TimeSeriesCPP powerflow diverged"
        P = ts.compute_power_flows()
        A = ts.compute_flows()

        # no NaN / Inf anywhere: this is exactly what the bug produced
        assert np.isfinite(P).all(), "non-finite active power flow in the batch result"
        assert np.isfinite(A).all(), "non-finite amps flow in the batch result"

        n_line = len(model.get_lines())
        li = list(pp_network.create_ieee118().get_lines().index).index(self.LID)
        ti = list(pp_network.create_ieee118().get_2_windings_transformers().index).index(self.TID)

        # and the values match the reference (per-branch, already-correct) computation
        assert np.isclose(P[0, li], line_ref.res_p1_mw, atol=1e-6), f"{P[0, li]} vs {line_ref.res_p1_mw}"
        assert np.isclose(A[0, li], line_ref.res_a1_ka, atol=1e-6), f"{A[0, li]} vs {line_ref.res_a1_ka}"
        assert np.isclose(P[0, n_line + ti], trafo_ref.res_p1_mw, atol=1e-6), f"{P[0, n_line + ti]} vs {trafo_ref.res_p1_mw}"
        assert np.isclose(A[0, n_line + ti], trafo_ref.res_a1_ka, atol=1e-6), f"{A[0, n_line + ti]} vs {trafo_ref.res_a1_ka}"

    def test_batch_algo_half_open_ac(self):
        """TimeSeriesCPP (AC) must not return NaN for a half-open line/trafo"""
        self._check_batch_algo_matches_direct_pf(is_dc=False)

    def test_batch_algo_half_open_dc(self):
        """TimeSeriesCPP (DC) must not return huge bogus flows for a half-open line/trafo"""
        self._check_batch_algo_matches_direct_pf(is_dc=True)

    def test_lodf_half_open(self):
        """Regression test for LSGrid::get_lodf()/BaseDCAlgo::get_lodf indexing a bus id
        of -1 (the open side's `_deactivated_bus_id`) without any guard. A half-open
        branch carries no DC flow at all (same convention as `fillBdc`), so "outaging" it
        changes nothing anywhere in the grid: its row and column in the LODF matrix should
        be the identity (0 everywhere except a 1 on the diagonal)."""
        n = pp_network.create_ieee118()
        self._open_sides(n)
        model = init_from_pypowsybl(n, gen_slack_id=self.GEN_SLACK_ID,
                                    sort_index=False, keep_half_open_lines=True)
        nb_bus = model.total_bus()
        V0 = np.full(nb_bus, 1.0, dtype=complex)
        V = model.dc_pf(V0, 10, 1e-8)
        assert V.shape[0] > 0, "powerflow diverged"

        LODF = model.get_lodf()
        n_line = len(model.get_lines())
        li = list(pp_network.create_ieee118().get_lines().index).index(self.LID)
        ti = list(pp_network.create_ieee118().get_2_windings_transformers().index).index(self.TID)

        for idx in (li, n_line + ti):
            col = LODF[:, idx]
            assert col[idx] == 1., f"diagonal (col) at {idx} is {col[idx]}, expected 1."
            off_diag_col = np.delete(col, idx)
            assert np.all(off_diag_col == 0.), f"non-zero off-diagonal in column {idx}"

            row = LODF[idx, :]
            assert row[idx] == 1., f"diagonal (row) at {idx} is {row[idx]}, expected 1."
            off_diag_row = np.delete(row, idx)
            # NaNs on the row are expected: they come from OTHER (unrelated) bridge/radial
            # lines whose own LODF column is undefined, not from our half-open branch --
            # every non-NaN entry must still be exactly 0.
            finite = off_diag_row[~np.isnan(off_diag_row)]
            assert np.all(finite == 0.), f"non-zero finite off-diagonal in row {idx}"

    def _check_current_violations_half_open(self, is_dc):
        """Regression test for ContingencyAnalysis.cpp::check_current_violations indexing
        a bus id of -1 (the open side's `_deactivated_bus_id`) without any per-side guard
        before the `_deactivated_bus_id` check (which ran too late, after the indexing
        already happened). Sets an artificially tiny current limit on the half-open line
        and trafo and checks the reported currents match the trusted per-branch reference
        (`LSGrid.ac_pf`/`dc_pf` + `LineInfo`/`TrafoInfo`) exactly, instead of crashing or
        reporting garbage."""
        n = pp_network.create_ieee118()
        self._open_sides(n)
        model = init_from_pypowsybl(n, gen_slack_id=self.GEN_SLACK_ID,
                                    sort_index=False, keep_half_open_lines=True)
        li = list(pp_network.create_ieee118().get_lines().index).index(self.LID)
        ti = list(pp_network.create_ieee118().get_2_windings_transformers().index).index(self.TID)
        n_line = len(model.get_lines())
        n_trafo = len(model.get_trafos())

        # tiny (but not 0, to avoid the "no limit configured" early-return) limit on the
        # half-open elements, huge limit (no violation) everywhere else
        lim_line = np.full(n_line, 999.)
        lim_line[li] = 1e-6
        lim_trafo = np.full(n_trafo, 999.)
        lim_trafo[ti] = 1e-6
        model.set_line_current_limit_side1(lim_line)
        model.set_line_current_limit_side2(lim_line)
        model.set_trafo_current_limit_side1(lim_trafo)
        model.set_trafo_current_limit_side2(lim_trafo)

        nb_bus = model.total_bus()
        V0 = np.full(nb_bus, 1.0, dtype=complex)

        # reference: direct powerflow, using the already-correct per-branch compute_results
        V = model.dc_pf(V0, 10, 1e-8) if is_dc else model.ac_pf(V0, 10, 1e-8)
        assert V.shape[0] > 0, "powerflow diverged"
        line_ref = self._line(model)
        trafo_ref = self._trafo(model)

        ca = ContingencyAnalysisCPP(model, True)  # compute_limit_violations=True
        if is_dc:
            ca.change_algorithm(AlgorithmType.DC_SparseLU)
        ca.add_all_n1()
        ca.compute(V0, 10, 1e-8)
        violations = ca.get_violations_n()

        by_side = {(v.element_id, v.side): v.value for v in violations
                   if v.element_type == ViolationElementType.LINE and v.element_id == li}
        by_side.update({(v.element_id, v.side): v.value for v in violations
                        if v.element_type == ViolationElementType.TRAFO and v.element_id == ti})

        # side 1 of the line is the open one: 0 current, never violates (not reported)
        assert (li, 1) not in by_side or np.isclose(by_side[(li, 1)], line_ref.res_a1_ka, atol=1e-9)
        # side 2 of the line is energized: matches the reference exactly (this is the one
        # actually expected to violate the tiny limit, for AC -- line charging current)
        if not np.isclose(line_ref.res_a2_ka, 0., atol=1e-9):
            assert (li, 2) in by_side, "expected side 2 of the half-open line to violate"
            assert np.isclose(by_side[(li, 2)], line_ref.res_a2_ka, atol=1e-9)
        # the trafo (pure series, no charging) carries 0 A on both sides: no violation
        assert (ti, 1) not in by_side or np.isclose(by_side[(ti, 1)], trafo_ref.res_a1_ka, atol=1e-9)
        assert (ti, 2) not in by_side or np.isclose(by_side[(ti, 2)], trafo_ref.res_a2_ka, atol=1e-9)

    def test_current_violations_half_open_ac(self):
        self._check_current_violations_half_open(is_dc=False)

    def test_current_violations_half_open_dc(self):
        self._check_current_violations_half_open(is_dc=True)

# TODO trafo with alpha (phase shift)
# TODO FDPF powerflow too


class TestHalfOpenPathIndependence(unittest.TestCase):
    """issue #337: a branch left half-open by the per-end setters had a global status that
    depended on how the ends got there. Opening side 2 of a closed branch kept it globally
    connected, but opening both ends and closing side 1 again left it globally disconnected:
    the global status only followed the ends when they agreed, so it kept whatever value it
    had before. The solver then dropped the branch, and the charging of its energised end.

    Checks, with ``synch_status_both_side`` off, that every path to the same pair of end
    statuses gives the same flags (globally connected, as one end is) and the same load
    flow, for a line and a transformer."""

    # a path is a list of steps: (1 or 2, True / False) closes / opens one end, and
    # ("whole", False) opens the whole branch
    PATHS = {
        (True, False): ([(2, False)],
                        [(2, False), (1, False), (1, True)],
                        [(1, False), (2, False), (1, True)],
                        [("whole", False), (1, True)]),
        (False, True): ([(1, False)],
                        [(1, False), (2, False), (2, True)],
                        [(2, False), (1, False), (2, True)],
                        [("whole", False), (2, True)]),
    }

    @staticmethod
    def _grid():
        grid = init_from_pypowsybl(pp_network.create_ieee14())
        grid.set_synch_status_both_side(False)
        return grid

    @staticmethod
    def _apply(grid, setter, steps):
        for side, on in steps:
            if side == "whole":
                getattr(grid, f"deactivate_{setter}")(0)
                continue
            action = "reactivate" if on else "deactivate"
            getattr(grid, f"{action}_{setter}_side{side}")(0)

    def test_same_ends_same_state(self):
        for getter, setter in (("get_lines", "powerline"), ("get_trafos", "trafo")):
            for ends, paths in self.PATHS.items():
                ref_V, ref_res = None, None
                for steps in paths:
                    with self.subTest(element=setter, ends=ends, steps=steps):
                        grid = self._grid()
                        self._apply(grid, setter, steps)
                        el = getattr(grid, getter)()[0]
                        self.assertEqual((el.connected1, el.connected2), ends)
                        self.assertTrue(el.connected_global)
                        V = grid.ac_pf(np.full(grid.total_bus(), 1.04 + 0j), 20, 1e-8)
                        self.assertGreater(V.shape[0], 0)
                        el = getattr(grid, getter)()[0]
                        res = np.array([el.res_p1_mw, el.res_q1_mvar, el.res_p2_mw, el.res_q2_mvar])
                        if ref_V is None:
                            ref_V, ref_res = V, res
                            continue
                        np.testing.assert_allclose(V, ref_V, rtol=0., atol=1e-8)
                        np.testing.assert_allclose(res, ref_res, rtol=0., atol=1e-6)

    # an HVDC line: its stations are independent by default, no flag to set
    HVDC_PATHS = (["deactivate_dcline_side2"],
                  ["deactivate_dcline_side2", "deactivate_dcline_side1", "reactivate_dcline_side1"],
                  ["deactivate_dcline_side1", "deactivate_dcline_side2", "reactivate_dcline_side1"],
                  ["deactivate_dcline", "reactivate_dcline_side1"])

    def test_hvdc_same_ends_same_state(self):
        """The same for an HVDC line, station 1 closed and station 2 open. With the angle
        droop on, a half-open line falls back to its fixed setpoint (the droop needs both
        remote angles), whatever the path: opening the whole line then closing one station
        used to leave the droop on, and every solve then refused the line. Each path is also
        taken after a first solve, so that the solver has something cached to invalidate."""
        for droop in (False, True):
            ref_V, ref_res = None, None
            for steps in self.HVDC_PATHS:
                for warm in (False, True):
                    with self.subTest(droop=droop, steps=steps, warm=warm):
                        _, grid = make_case14_hvdc(droop_enabled=droop)
                        V0 = np.full(grid.total_bus(), 1.04 + 0j)
                        if warm:
                            self.assertGreater(grid.ac_pf(V0, 20, 1e-8).shape[0], 0)
                            self.assertGreater(grid.dc_pf(V0, 20, 1e-8).shape[0], 0)
                        for step in steps:
                            getattr(grid, step)(0)
                        el = grid.get_dclines()[0]
                        self.assertEqual((el.connected_global, el.connected1, el.connected2), (True, True, False))
                        self.assertFalse(el.droop_enabled)
                        res = []
                        for pf in (grid.dc_pf, grid.ac_pf):
                            V = pf(V0, 20, 1e-8)
                            self.assertGreater(V.shape[0], 0)
                            el = grid.get_dclines()[0]
                            res.append([el.res_p1_mw, el.res_q1_mvar, el.res_p2_mw])
                        res = np.array(res)
                        if ref_V is None:
                            ref_V, ref_res = V, res
                            continue
                        np.testing.assert_allclose(V, ref_V, rtol=0., atol=1e-8)
                        np.testing.assert_allclose(res, ref_res, rtol=0., atol=1e-6)
