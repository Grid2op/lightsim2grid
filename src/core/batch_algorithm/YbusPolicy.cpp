// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "YbusPolicy.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <sstream>
#include <stdexcept>

namespace ls2g {

std::vector<Coeff> YbusPolicy::Contingency::_coeffs_for_branch_ids(
    const std::vector<int> & branch_ids,
    const LSGrid & grid_model,
    bool ac_solver_used,
    const SolverBusIdVect & id_me_to_solver,
    size_t n_line,
    std::vector<std::pair<int, cplx_type> > & dc_shift_dp)
{
    const auto & powerlines = grid_model.get_powerlines_as_data();
    const auto & trafos = grid_model.get_trafos_as_data();
    Eigen::Ref<const RealVect> dc_x_tau_shift = trafos.dc_x_tau_shift();
    dc_shift_dp.clear();
    std::vector<Coeff> res;
    res.reserve(branch_ids.size() * 4);  // usually there are 4 coeffs per powerlines / trafos
    int bus_1_id, bus_2_id;
    cplx_type y_ff, y_ft, y_tf, y_tt;
    bool status;
    for(auto br_id : branch_ids){
        int el_id;
        const BranchContainer *p_branch;
        if(static_cast<size_t>(br_id) < n_line)
        {
            // this is a powerline
            el_id = br_id;
            p_branch = & powerlines;
        }else{
            // this is a trafo
            el_id = br_id - static_cast<int>(n_line);
            p_branch = & trafos;
        }

        GlobalBusId glob_bus_1 = p_branch->get_bus_side_1(el_id);
        GlobalBusId glob_bus_2 = p_branch->get_bus_side_2(el_id);
        bus_1_id = glob_bus_1.cast_int() == GenericContainer::_deactivated_bus_id ?
            GenericContainer::_deactivated_bus_id :
            id_me_to_solver[glob_bus_1.cast_int()].cast_int();
        bus_2_id = glob_bus_2.cast_int() == GenericContainer::_deactivated_bus_id ?
            GenericContainer::_deactivated_bus_id :
            id_me_to_solver[glob_bus_2.cast_int()].cast_int();
        status = p_branch->get_status_global()[el_id];
        if(ac_solver_used){
            y_ff = p_branch->yac_eff_11()[el_id];
            y_ft = p_branch->yac_eff_12()[el_id];
            y_tf = p_branch->yac_eff_21()[el_id];
            y_tt = p_branch->yac_eff_22()[el_id];
        }else{
            y_ff = p_branch->ydc_11()[el_id];
            y_ft = p_branch->ydc_12()[el_id];
            y_tf = p_branch->ydc_21()[el_id];
            y_tt = p_branch->ydc_22()[el_id];
        }

        // DC: a branch open at one end is not in Bbus at all (see fillBdc: "disco on one
        // side == disco on both sides"), so disconnecting it has nothing to remove. AC
        // keeps its Kron-reduced side, which yac_eff_* already describes.
        if(!ac_solver_used &&
           (bus_1_id == GenericContainer::_deactivated_bus_id || bus_2_id == GenericContainer::_deactivated_bus_id)) continue;
        if(status)
        {
            // element is connected, update coeffs based on status of each powerlines
            if((bus_1_id != GenericContainer::_deactivated_bus_id)) res.push_back({bus_1_id, bus_1_id, y_ff});
            if((bus_2_id != GenericContainer::_deactivated_bus_id)) res.push_back({bus_2_id, bus_2_id, y_tt});
            if((bus_1_id != GenericContainer::_deactivated_bus_id) && (bus_2_id != GenericContainer::_deactivated_bus_id)){
                res.push_back({bus_1_id, bus_2_id, y_ft});
                res.push_back({bus_2_id, bus_1_id, y_tf});
                // a DC phase shifter: undo its injection pair, the exact opposite of
                // TrafoContainer::hack_Sbus_for_dc_phase_shifter (same test, same values)
                if(!ac_solver_used && p_branch == &trafos &&
                   std::abs(dc_x_tau_shift(el_id)) >= BaseConstants::_tol_equal_float){
                    dc_shift_dp.push_back({bus_1_id, cplx_type(dc_x_tau_shift(el_id), 0.)});
                    dc_shift_dp.push_back({bus_2_id, cplx_type(-dc_x_tau_shift(el_id), 0.)});
                }
            }
        }
    }
    return res;
}

void YbusPolicy::Contingency::_append_one_side_trips(
    const std::set<int> & branch_ids,
    int open_side,
    const LSGrid & grid_model,
    bool ac_solver_used,
    const SolverBusIdVect & id_me_to_solver,
    size_t n_line,
    std::vector<Coeff> & coeffs,
    std::vector<std::pair<int, cplx_type> > & dc_shift_dp)
{
    const auto & powerlines = grid_model.get_powerlines_as_data();
    const auto & trafos = grid_model.get_trafos_as_data();
    std::vector<std::pair<int, cplx_type> > whole_dp;
    for(int br_id : branch_ids){
        const bool is_line = static_cast<size_t>(br_id) < n_line;
        const int el_id = is_line ? br_id : br_id - static_cast<int>(n_line);
        const BranchContainer & branch = is_line ? static_cast<const BranchContainer &>(powerlines)
                                                 : static_cast<const BranchContainer &>(trafos);
        if(!branch.get_status_global()[el_id]) continue;
        const bool on_open = open_side == 1 ? branch.get_status_side_1()[el_id] : branch.get_status_side_2()[el_id];
        const bool on_kept = open_side == 1 ? branch.get_status_side_2()[el_id] : branch.get_status_side_1()[el_id];
        if(!on_open) continue;  // already open at that end: nothing changes
        if(!on_kept || !ac_solver_used){
            // open at its other end already (it goes entirely), or DC (one open end is
            // the whole branch out)
            const std::vector<Coeff> whole = _coeffs_for_branch_ids(std::vector<int>(1, br_id), grid_model, ac_solver_used,
                                                                   id_me_to_solver, n_line, whole_dp);
            coeffs.insert(coeffs.end(), whole.begin(), whole.end());
            dc_shift_dp.insert(dc_shift_dp.end(), whole_dp.begin(), whole_dp.end());
            continue;
        }
        // both ends closed in the grid: the stamped block is the raw one
        const int glob_open = (open_side == 1 ? branch.get_bus_side_1(el_id) : branch.get_bus_side_2(el_id)).cast_int();
        const int glob_kept = (open_side == 1 ? branch.get_bus_side_2(el_id) : branch.get_bus_side_1(el_id)).cast_int();
        const int bus_open = glob_open == GenericContainer::_deactivated_bus_id ?
            GenericContainer::_deactivated_bus_id : id_me_to_solver[glob_open].cast_int();
        const int bus_kept = glob_kept == GenericContainer::_deactivated_bus_id ?
            GenericContainer::_deactivated_bus_id : id_me_to_solver[glob_kept].cast_int();
        const cplx_type y_oo = open_side == 1 ? branch.yac_11()[el_id] : branch.yac_22()[el_id];
        const cplx_type y_ok = open_side == 1 ? branch.yac_12()[el_id] : branch.yac_21()[el_id];
        const cplx_type y_ko = open_side == 1 ? branch.yac_21()[el_id] : branch.yac_12()[el_id];
        if(bus_open != GenericContainer::_deactivated_bus_id) coeffs.push_back({bus_open, bus_open, y_oo});
        if(bus_kept != GenericContainer::_deactivated_bus_id){
            // y_kk - (y_kk - y_ko * y_ok / y_oo): the kept end keeps its Kron-reduced part
            coeffs.push_back({bus_kept, bus_kept, y_ko * y_ok / y_oo});
        }
        if(bus_open != GenericContainer::_deactivated_bus_id && bus_kept != GenericContainer::_deactivated_bus_id){
            coeffs.push_back({bus_open, bus_kept, y_ok});
            coeffs.push_back({bus_kept, bus_open, y_ko});
        }
    }
}

namespace {
// the solver bus of a one-sided element that is in the base grid's matrix / injection,
// -1 for one off (status off, or on a disconnected bus)
template<class T>
int live_solver_bus(const T & container, int el_id, const SolverBusIdVect & id_me_to_solver)
{
    if(!container.get_status()[static_cast<size_t>(el_id)]) return -1;
    const int bus_me = container.get_bus_id()(el_id).cast_int();
    if(bus_me == BaseConstants::_deactivated_bus_id) return -1;
    const int bus_solver = id_me_to_solver[bus_me].cast_int();
    return bus_solver == BaseConstants::_deactivated_bus_id ? -1 : bus_solver;
}
// x / sn_mva the way the injection builders divide (only when sn_mva is not 1, so the
// values come out bit for bit the ones they stamped)
cplx_type per_unit(cplx_type x, real_type sn_mva)
{
    if(std::abs(sn_mva - 1.) > BaseConstants::_tol_equal_float) x /= sn_mva;
    return x;
}
}  // anonymous namespace

void YbusPolicy::Contingency::_append_shunt_trips(const std::vector<int> & shunt_ids,
                                                  const LSGrid & grid_model,
                                                  bool ac_solver_used,
                                                  const SolverBusIdVect & id_me_to_solver,
                                                  std::vector<Coeff> & coeffs,
                                                  std::vector<std::pair<int, cplx_type> > & sbus_dp)
{
    const ShuntContainer & shunts = grid_model.get_shunts();
    const real_type sn_mva = grid_model.get_sn_mva();
    const Eigen::Ref<const RealVect> target_p = shunts.get_target_p();
    const Eigen::Ref<const RealVect> target_q = shunts.get_target_q();
    for(int shunt_id : shunt_ids){
        const int bus = live_solver_bus(shunts, shunt_id, id_me_to_solver);
        if(bus < 0) continue;
        if(ac_solver_used){
            // the very coefficient ShuntContainer::_fillYbus stamps
            coeffs.push_back({bus, bus, per_unit(cplx_type(target_p(shunt_id), -target_q(shunt_id)), sn_mva)});
        } else {
            // DC: no matrix entry, its active part in Pbus (ShuntContainer::_fillSbus
            // subtracts it), given back
            sbus_dp.push_back({bus, per_unit(cplx_type(target_p(shunt_id), 0.), sn_mva)});
        }
    }
}

void YbusPolicy::Contingency::_append_load_trips(const std::vector<int> & load_ids,
                                                 const LSGrid & grid_model,
                                                 bool ac_solver_used,
                                                 const SolverBusIdVect & id_me_to_solver,
                                                 std::vector<std::pair<int, cplx_type> > & sbus_dp)
{
    const auto & loads = grid_model.get_loads_as_data();
    const real_type sn_mva = grid_model.get_sn_mva();
    const Eigen::Ref<const RealVect> target_p = loads.get_target_p();
    const Eigen::Ref<const RealVect> target_q = loads.get_target_q();
    for(int load_id : load_ids){
        const int bus = live_solver_bus(loads, load_id, id_me_to_solver);
        if(bus < 0) continue;
        // a load draws -(p + jq): given back
        const real_type q = ac_solver_used ? target_q(load_id) : 0.;
        sbus_dp.push_back({bus, per_unit(cplx_type(target_p(load_id), q), sn_mva)});
    }
}

void YbusPolicy::Contingency::_append_gen_trips(const std::vector<int> & gen_ids,
                                                const LSGrid & grid_model,
                                                bool ac_solver_used,
                                                const SolverBusIdVect & id_me_to_solver,
                                                std::vector<std::pair<int, cplx_type> > & sbus_dp)
{
    const auto & generators = grid_model.get_generators_as_data();
    const real_type sn_mva = grid_model.get_sn_mva();
    const Eigen::Ref<const RealVect> target_p = grid_model.get_gen_target_p();
    for(int gen_id : gen_ids){
        const int bus = live_solver_bus(generators, gen_id, id_me_to_solver);
        if(bus < 0) continue;
        // what SbusPolicy::Vary::fill_row takes back for a generator a row disconnects:
        // its active power, and the reactive setpoint of one that does not regulate
        real_type q = 0.;
        if(ac_solver_used && !generators.is_regulator_on(gen_id)) q = generators.get_target_q_mvar(gen_id);
        sbus_dp.push_back({bus, -per_unit(cplx_type(target_p(gen_id), q), sn_mva)});
    }
}

void YbusPolicy::Contingency::_append_sgen_trips(const std::set<int> & sgen_ids,
                                                 const LSGrid & grid_model,
                                                 bool ac_solver_used,
                                                 const SolverBusIdVect & id_me_to_solver,
                                                 std::vector<std::pair<int, cplx_type> > & sbus_dp)
{
    const auto & sgens = grid_model.get_static_generators();
    const real_type sn_mva = grid_model.get_sn_mva();
    const Eigen::Ref<const RealVect> target_p = sgens.get_target_p();
    const Eigen::Ref<const RealVect> target_q = sgens.get_target_q();
    for(int sgen_id : sgen_ids){
        const int bus = live_solver_bus(sgens, sgen_id, id_me_to_solver);
        if(bus < 0) continue;
        // a static generator injects p + jq: taken back
        const real_type q = ac_solver_used ? target_q(sgen_id) : 0.;
        sbus_dp.push_back({bus, -per_unit(cplx_type(target_p(sgen_id), q), sn_mva)});
    }
}

void YbusPolicy::Contingency::_append_storage_trips(const std::set<int> & storage_ids,
                                                    const LSGrid & grid_model,
                                                    bool ac_solver_used,
                                                    const SolverBusIdVect & id_me_to_solver,
                                                    std::vector<std::pair<int, cplx_type> > & sbus_dp)
{
    const auto & storages = grid_model.get_storages();
    const real_type sn_mva = grid_model.get_sn_mva();
    const Eigen::Ref<const RealVect> target_p = storages.get_target_p();
    const Eigen::Ref<const RealVect> target_q = storages.get_target_q();
    for(int storage_id : storage_ids){
        const int bus = live_solver_bus(storages, storage_id, id_me_to_solver);
        if(bus < 0) continue;
        // load convention, what StorageContainer::_fillSbus takes: given back. A unit that
        // regulates its bus stamps no reactive power
        real_type q = 0.;
        if(ac_solver_used && !storages.is_regulator_on(storage_id)) q = target_q(storage_id);
        sbus_dp.push_back({bus, per_unit(cplx_type(target_p(storage_id), q), sn_mva)});
    }
}

void YbusPolicy::Contingency::_append_svc_trips(const std::set<int> & svc_ids,
                                                const LSGrid & grid_model,
                                                bool ac_solver_used,
                                                const SolverBusIdVect & id_me_to_solver,
                                                std::vector<Coeff> & coeffs,
                                                std::vector<std::pair<int, cplx_type> > & sbus_dp)
{
    if(!ac_solver_used) return;  // no active power, and DC has no reactive part nor b0
    const auto & svcs = grid_model.get_svcs();
    const real_type sn_mva = grid_model.get_sn_mva();
    for(int svc_id : svc_ids){
        const int bus = live_solver_bus(svcs, svc_id, id_me_to_solver);
        if(bus < 0) continue;
        // the very coefficient SvcContainer::_fillYbus stamps, whatever the mode
        const real_type b0 = svcs.get_b0_pu(svc_id);
        if(b0 != 0.) coeffs.push_back({bus, bus, cplx_type(0., b0)});
        if(svcs.get_regulation_mode(svc_id) != SvcContainer::RegulationMode::REACTIVE_POWER) continue;
        sbus_dp.push_back({bus, -per_unit(cplx_type(0., svcs.get_target_q()(svc_id)), sn_mva)});
    }
}

void YbusPolicy::Contingency::_append_hvdc_trips(const std::set<int> & hvdc_ids,
                                                 const LSGrid & grid_model,
                                                 bool ac_solver_used,
                                                 const SolverBusIdVect & id_me_to_solver,
                                                 std::vector<std::pair<int, cplx_type> > & sbus_dp)
{
    const auto & hvdc_lines = grid_model.get_dclines();
    const real_type sn_mva = grid_model.get_sn_mva();
    // in AC a line in AC emulation has its active power in the Newton's Hvdc extension, not in Sbus
    const auto take_out = [&](const ConverterStationContainer & stations, int hvdc_id){
        const int bus = live_solver_bus(stations, hvdc_id, id_me_to_solver);
        if(bus < 0) return;
        // what ConverterStationContainer::fillSbus_station stamps, taken back
        real_type q = 0.;
        if(ac_solver_used && !stations.is_regulator_on(hvdc_id)) q = stations.get_target_q()(hvdc_id);
        const real_type p = ac_solver_used && hvdc_lines.is_droop_active(hvdc_id) ? 0. : stations.get_target_p(hvdc_id);
        sbus_dp.push_back({bus, -per_unit(cplx_type(p, q), sn_mva)});
    };
    for(int hvdc_id : hvdc_ids){
        if(!hvdc_lines.get_status_global()[static_cast<size_t>(hvdc_id)]) continue;
        take_out(hvdc_lines.get_stations_side_1(), hvdc_id);
        take_out(hvdc_lines.get_stations_side_2(), hvdc_id);
    }
}

void YbusPolicy::Contingency::init_li_coeffs(
    const LSGrid & grid_model,
    bool ac_solver_used,
    const SolverBusIdVect & id_me_to_solver,
    size_t n_line)
{
    li_coeffs.clear();
    li_coeffs.reserve(li_defaults.size());
    li_sbus_dp.assign(li_defaults.size(), {});
    li_rows.assign(li_defaults.begin(), li_defaults.end());
    if(li_projected.size() == li_rows.size()){
        for(size_t row = 0; row < li_rows.size(); ++row) li_rows[row].merge(li_projected[row]);
    }
    size_t cont_id = 0;
    for(const auto & this_cont: li_rows){
        std::vector<std::pair<int, cplx_type> > & sbus_dp = li_sbus_dp[cont_id];
        const std::vector<int> branch_ids(this_cont.branches.begin(), this_cont.branches.end());
        std::vector<Coeff> coeffs = _coeffs_for_branch_ids(branch_ids, grid_model, ac_solver_used, id_me_to_solver, n_line,
                                                           sbus_dp);
        _append_one_side_trips(this_cont.branches_side1, 1, grid_model, ac_solver_used, id_me_to_solver, n_line,
                               coeffs, sbus_dp);
        _append_one_side_trips(this_cont.branches_side2, 2, grid_model, ac_solver_used, id_me_to_solver, n_line,
                               coeffs, sbus_dp);
        _append_shunt_trips(std::vector<int>(this_cont.shunts.begin(), this_cont.shunts.end()),
                            grid_model, ac_solver_used, id_me_to_solver, coeffs, sbus_dp);
        _append_load_trips(std::vector<int>(this_cont.loads.begin(), this_cont.loads.end()),
                           grid_model, ac_solver_used, id_me_to_solver, sbus_dp);
        _append_gen_trips(std::vector<int>(this_cont.gens.begin(), this_cont.gens.end()),
                          grid_model, ac_solver_used, id_me_to_solver, sbus_dp);
        _append_sgen_trips(this_cont.sgens, grid_model, ac_solver_used, id_me_to_solver, sbus_dp);
        _append_storage_trips(this_cont.storages, grid_model, ac_solver_used, id_me_to_solver, sbus_dp);
        _append_svc_trips(this_cont.svcs, grid_model, ac_solver_used, id_me_to_solver, coeffs, sbus_dp);
        _append_hvdc_trips(this_cont.hvdcs, grid_model, ac_solver_used, id_me_to_solver, sbus_dp);
        li_coeffs.push_back(std::move(coeffs));
        ++cont_id;
    }
}

std::vector<int> YbusPolicy::Contingency::shunt_ids_for_row(Eigen::Index row) const
{
    std::vector<int> shunt_ids;
    if(shunt_mask.rows() == 0 || row >= shunt_mask.rows()) return shunt_ids;
    for(Eigen::Index col = 0; col < shunt_mask.cols(); ++col){
        if(shunt_mask(row, col)) shunt_ids.push_back(static_cast<int>(col));
    }
    return shunt_ids;
}

std::vector<int> YbusPolicy::Contingency::branch_ids_for_row(Eigen::Index row, size_t n_line) const
{
    std::vector<int> branch_ids;
    if(line_mask.rows() > 0){
        for(Eigen::Index col = 0; col < line_mask.cols(); ++col){
            if(line_mask(row, col)) branch_ids.push_back(static_cast<int>(col));
        }
    }
    if(trafo_mask.rows() > 0){
        for(Eigen::Index col = 0; col < trafo_mask.cols(); ++col){
            if(trafo_mask(row, col)) branch_ids.push_back(static_cast<int>(n_line + static_cast<size_t>(col)));
        }
    }
    if(static_cast<size_t>(row) < topo_branches_off.size() && !topo_branches_off[static_cast<size_t>(row)].empty()){
        // both lists are sorted and, by construction, disjoint (see
        // BaseBatchSweep::_maybe_resolve_topology)
        const std::vector<int> & topo = topo_branches_off[static_cast<size_t>(row)];
        std::vector<int> merged;
        merged.reserve(branch_ids.size() + topo.size());
        std::set_union(branch_ids.begin(), branch_ids.end(), topo.begin(), topo.end(), std::back_inserter(merged));
        branch_ids.swap(merged);
    }
    return branch_ids;
}

void YbusPolicy::Contingency::_append_placement_coeffs(const BranchPlacement & placement,
                                                        const LSGrid & grid_model,
                                                        bool ac_solver_used,
                                                        size_t n_line,
                                                        std::vector<Coeff> & out,
                                                        const BranchPiModel * model)
{
    const bool is_trafo = static_cast<size_t>(placement.branch_id) >= n_line;
    const int el_id = is_trafo ? placement.branch_id - static_cast<int>(n_line) : placement.branch_id;
    const BranchContainer & branch = is_trafo ? static_cast<const BranchContainer &>(grid_model.get_trafos_as_data())
                                              : static_cast<const BranchContainer &>(grid_model.get_powerlines_as_data());
    cplx_type y_ff, y_ft, y_tf, y_tt;
    if(model != nullptr){
        // the row's own parameters of it: its raw block (both ends closed)
        y_ff = ac_solver_used ? model->yac[0] : cplx_type(model->ydc[0], 0.);
        y_ft = ac_solver_used ? model->yac[1] : cplx_type(model->ydc[1], 0.);
        y_tf = ac_solver_used ? model->yac[2] : cplx_type(model->ydc[2], 0.);
        y_tt = ac_solver_used ? model->yac[3] : cplx_type(model->ydc[3], 0.);
    }else if(ac_solver_used){
        y_ff = branch.yac_11()[el_id];
        y_ft = branch.yac_12()[el_id];
        y_tf = branch.yac_21()[el_id];
        y_tt = branch.yac_22()[el_id];
    }else{
        y_ff = branch.ydc_11()[el_id];
        y_ft = branch.ydc_12()[el_id];
        y_tf = branch.ydc_21()[el_id];
        y_tt = branch.ydc_22()[el_id];
    }
    const int b1 = placement.bus1_solver;
    const int b2 = placement.bus2_solver;
    out.push_back({b1, b1, -y_ff});
    out.push_back({b2, b2, -y_tt});
    out.push_back({b1, b2, -y_ft});
    out.push_back({b2, b1, -y_tf});
}

void YbusPolicy::Contingency::_append_param_coeffs(int branch_id,
                                                    const BranchPiModel & model,
                                                    const LSGrid & grid_model,
                                                    bool ac_solver_used,
                                                    const SolverBusIdVect & id_me_to_solver,
                                                    size_t n_line,
                                                    std::vector<Coeff> & coeffs,
                                                    std::vector<std::pair<int, cplx_type> > & sbus_dp)
{
    const bool is_trafo = static_cast<size_t>(branch_id) >= n_line;
    const int el_id = is_trafo ? branch_id - static_cast<int>(n_line) : branch_id;
    const BranchContainer & branch = is_trafo ? static_cast<const BranchContainer &>(grid_model.get_trafos_as_data())
                                              : static_cast<const BranchContainer &>(grid_model.get_powerlines_as_data());
    const size_t el = static_cast<size_t>(el_id);
    if(!branch.get_status_global()[el]) return;  // in no matrix, nothing to change
    const bool s1 = branch.get_status_side_1()[el];
    const bool s2 = branch.get_status_side_2()[el];
    const auto solver_bus = [&id_me_to_solver](GlobalBusId bus_me){
        const int b = bus_me.cast_int();
        return b == GenericContainer::_deactivated_bus_id ? GenericContainer::_deactivated_bus_id : id_me_to_solver[b].cast_int();
    };
    const int b1 = s1 ? solver_bus(branch.get_bus_side_1(el_id)) : GenericContainer::_deactivated_bus_id;
    const int b2 = s2 ? solver_bus(branch.get_bus_side_2(el_id)) : GenericContainer::_deactivated_bus_id;
    const bool on1 = b1 != GenericContainer::_deactivated_bus_id;
    const bool on2 = b2 != GenericContainer::_deactivated_bus_id;
    if(ac_solver_used){
        // the stamped blocks, the grid's (yac_eff_*) and the row's, for the same end statuses
        const std::array<cplx_type, 4> row = BranchContainer::kron_block(model.yac, true, s1, s2);
        const cplx_type d11 = branch.yac_eff_11()[el_id] - row[0];
        const cplx_type d12 = branch.yac_eff_12()[el_id] - row[1];
        const cplx_type d21 = branch.yac_eff_21()[el_id] - row[2];
        const cplx_type d22 = branch.yac_eff_22()[el_id] - row[3];
        if(on1) coeffs.push_back({b1, b1, d11});
        if(on2) coeffs.push_back({b2, b2, d22});
        if(on1 && on2){
            coeffs.push_back({b1, b2, d12});
            coeffs.push_back({b2, b1, d21});
        }
        return;
    }
    // DC: a branch open at one end is in no matrix (see fillBdc), whatever its parameters
    if(!on1 || !on2) return;
    coeffs.push_back({b1, b1, cplx_type(branch.ydc_11()[el_id] - model.ydc[0], 0.)});
    coeffs.push_back({b2, b2, cplx_type(branch.ydc_22()[el_id] - model.ydc[3], 0.)});
    coeffs.push_back({b1, b2, cplx_type(branch.ydc_12()[el_id] - model.ydc[1], 0.)});
    coeffs.push_back({b2, b1, cplx_type(branch.ydc_21()[el_id] - model.ydc[2], 0.)});
    if(!is_trafo) return;
    // a phase shifter's injection pair (TrafoContainer::hack_Sbus_for_dc_phase_shifter, which
    // skips a negligible term: the same test here): the grid stamps (-s, +s) at its two
    // buses, the row (-s_row, +s_row), so the row adds (s - s_row, s_row - s)
    const auto stamped = [](real_type shift){ return std::abs(shift) < BaseConstants::_tol_equal_float ? real_type(0.) : shift; };
    const real_type d_shift = stamped(grid_model.get_trafos_as_data().dc_x_tau_shift()(el_id)) - stamped(model.dc_x_tau_shift);
    if(d_shift == 0.) return;
    sbus_dp.push_back({b1, cplx_type(d_shift, 0.)});
    sbus_dp.push_back({b2, cplx_type(-d_shift, 0.)});
}

void YbusPolicy::Contingency::init_li_coeffs_from_masks(
    const LSGrid & grid_model,
    bool ac_solver_used,
    const SolverBusIdVect & id_me_to_solver,
    size_t n_line,
    Eigen::Index nb_steps,
    const std::vector<std::vector<BranchRowModel> > & row_models)
{
    li_coeffs.clear();
    li_coeffs.reserve(static_cast<size_t>(nb_steps));
    li_sbus_dp.assign(static_cast<size_t>(nb_steps), {});
    li_rows.clear();
    for(Eigen::Index row = 0; row < nb_steps; ++row){
        std::vector<std::pair<int, cplx_type> > & row_shift_dp = li_sbus_dp[static_cast<size_t>(row)];
        const std::vector<int> branches_off = branch_ids_for_row(row, n_line);
        std::vector<Coeff> coeffs = _coeffs_for_branch_ids(branches_off, grid_model, ac_solver_used, id_me_to_solver, n_line,
                                                           row_shift_dp);
        // the branches the row gives parameters of its own
        const std::vector<BranchRowModel> * models =
            (static_cast<size_t>(row) < row_models.size() && !row_models[static_cast<size_t>(row)].empty())
            ? &row_models[static_cast<size_t>(row)] : nullptr;
        const auto model_of = [models](int branch_id) -> const BranchPiModel * {
            if(models == nullptr) return nullptr;
            const auto it = std::lower_bound(models->begin(), models->end(), branch_id,
                                             [](const BranchRowModel & m, int id){ return m.branch_id < id; });
            return (it != models->end() && it->branch_id == branch_id) ? &it->model : nullptr;
        };
        if(models != nullptr){
            for(const BranchRowModel & m : *models){
                // disconnected by the row: the grid's block went above, the parameters do not matter
                if(std::binary_search(branches_off.begin(), branches_off.end(), m.branch_id)) continue;
                // placed by the row's action: its raw block goes in below, at the row's buses
                bool placed = false;
                if(static_cast<size_t>(row) < topo_branches_moved.size()){
                    for(const BranchPlacement & placement : topo_branches_moved[static_cast<size_t>(row)]){
                        if(placement.branch_id == m.branch_id) placed = true;
                    }
                }
                if(placed) continue;
                _append_param_coeffs(m.branch_id, m.model, grid_model, ac_solver_used, id_me_to_solver, n_line,
                                     coeffs, row_shift_dp);
            }
        }
        // its shunts (the loads and generators it trips are SbusPolicy::Vary's)
        _append_shunt_trips(shunt_ids_for_row(row), grid_model, ac_solver_used, id_me_to_solver, coeffs, row_shift_dp);
        const auto ids_as_set = [this, row](InjectionTrip kind){
            const std::vector<int> ids = ids_for_row(kind, static_cast<size_t>(row));
            return std::set<int>(ids.begin(), ids.end());
        };
        _append_storage_trips(ids_as_set(InjectionTrip::STORAGE), grid_model, ac_solver_used, id_me_to_solver, row_shift_dp);
        _append_svc_trips(ids_as_set(InjectionTrip::SVC), grid_model, ac_solver_used, id_me_to_solver, coeffs, row_shift_dp);
        _append_hvdc_trips(ids_as_set(InjectionTrip::HVDC), grid_model, ac_solver_used, id_me_to_solver, row_shift_dp);
        if(static_cast<size_t>(row) < topo_branches_moved.size()){
            for(const BranchPlacement & placement : topo_branches_moved[static_cast<size_t>(row)]){
                // the base contribution out (where there is one), the row's own in. A row
                // that moves a branch is AC only (a DC row with an action is refused), so
                // there is no phase-shift injection to carry over.
                if(placement.base_on){
                    std::vector<std::pair<int, cplx_type> > unused_shift_dp;
                    const std::vector<Coeff> base = _coeffs_for_branch_ids(
                        std::vector<int>(1, placement.branch_id), grid_model, ac_solver_used, id_me_to_solver, n_line,
                        unused_shift_dp);
                    coeffs.insert(coeffs.end(), base.begin(), base.end());
                }
                _append_placement_coeffs(placement, grid_model, ac_solver_used, n_line, coeffs,
                                         model_of(placement.branch_id));
            }
        }
        li_coeffs.push_back(coeffs);
    }
}

namespace {
// every cell of that branch NaN in that row: the row keeps the grid's parameters
bool keeps_grid(const YbusPolicy::BranchParams & params, Eigen::Index row, Eigen::Index col)
{
    const auto nan_c = [](cplx_type v){ return std::isnan(std::real(v)) || std::isnan(std::imag(v)); };
    if(!std::isnan(params.r(row, col)) || !std::isnan(params.x(row, col))) return false;
    if(!nan_c(params.h1(row, col)) || !nan_c(params.h2(row, col))) return false;
    if(params.ratio.cols() > 0 && !std::isnan(params.ratio(row, col))) return false;
    if(params.shift.cols() > 0 && !std::isnan(params.shift(row, col))) return false;
    return true;
}

void check_finite_model(const BranchPiModel & model, bool ac_solver_used, const char * kind, int el_id, Eigen::Index row)
{
    bool finite = true;
    if(ac_solver_used){
        for(const cplx_type & y : model.yac) finite = finite && std::isfinite(std::real(y)) && std::isfinite(std::imag(y));
    } else {
        for(const real_type y : model.ydc) finite = finite && std::isfinite(y);
        finite = finite && std::isfinite(model.dc_x_tau_shift);
    }
    if(finite) return;
    std::ostringstream exc_;
    exc_ << "set_" << kind << "_parameters: row " << row << " gives " << kind << " " << el_id
         << " parameters whose admittance is not finite (r and x both 0"
         << (ac_solver_used ? "" : ", or x 0 for a DC powerflow") << ").";
    throw std::invalid_argument(exc_.str());
}
}  // anonymous namespace

void YbusPolicy::Contingency::resolve_branch_models(const LSGrid & grid_model,
                                                    bool ac_solver_used,
                                                    size_t n_line,
                                                    Eigen::Index nb_steps,
                                                    std::vector<std::vector<BranchRowModel> > & out) const
{
    out.clear();
    if(line_params.empty() && trafo_params.empty()) return;
    out.assign(static_cast<size_t>(nb_steps), std::vector<BranchRowModel>());
    const auto & lines = grid_model.get_powerlines_as_data();
    const auto & trafos = grid_model.get_trafos_as_data();
    for(Eigen::Index row = 0; row < nb_steps; ++row){
        std::vector<BranchRowModel> & models = out[static_cast<size_t>(row)];
        for(size_t k = 0; k < line_params.ids.size(); ++k){
            const Eigen::Index col = static_cast<Eigen::Index>(k);
            if(keeps_grid(line_params, row, col)) continue;
            const int el_id = line_params.ids[k];
            const BranchPiModel model = lines.pi_model_with(el_id, line_params.r(row, col), line_params.x(row, col),
                                                            line_params.h1(row, col), line_params.h2(row, col));
            check_finite_model(model, ac_solver_used, "line", el_id, row);
            models.push_back({el_id, model});
        }
        for(size_t k = 0; k < trafo_params.ids.size(); ++k){
            const Eigen::Index col = static_cast<Eigen::Index>(k);
            if(keeps_grid(trafo_params, row, col)) continue;
            const int el_id = trafo_params.ids[k];
            const BranchPiModel model = trafos.pi_model_with(el_id, trafo_params.r(row, col), trafo_params.x(row, col),
                                                             trafo_params.h1(row, col), trafo_params.h2(row, col),
                                                             trafo_params.ratio(row, col), trafo_params.shift(row, col));
            check_finite_model(model, ac_solver_used, "trafo", el_id, row);
            models.push_back({static_cast<int>(n_line) + el_id, model});
        }
        std::sort(models.begin(), models.end(),
                  [](const BranchRowModel & a, const BranchRowModel & b){ return a.branch_id < b.branch_id; });
    }
}

void YbusPolicy::Contingency::remove_from_Ybus(Eigen::SparseMatrix<cplx_type> & Ybus,
                                               const std::vector<Coeff> & coeffs,
                                               bool ac_solver_used,
                                               AlgorithmSelector & algo)
{
    if(ac_solver_used)
    {
        for(const auto & coeff_to_remove: coeffs){
            Ybus.coeffRef(coeff_to_remove.row_id, coeff_to_remove.col_id) -= coeff_to_remove.value;
        }
    } else{
        // DC solver stores the ybus internally, I update it
        // instead of building it over and over
        for(const Coeff& coeff : coeffs){
            algo.update_internal_Ybus(coeff, false);  // false => remove the coeff (using -= )
        }
    }
}

void YbusPolicy::Contingency::readd_to_Ybus(
    Eigen::SparseMatrix<cplx_type> & Ybus,
    const std::vector<Coeff> & coeffs,
    bool ac_solver_used,
    AlgorithmSelector & algo)
{
    if(ac_solver_used){
        for(const Coeff & coeff_to_remove: coeffs){
            Ybus.coeffRef(coeff_to_remove.row_id, coeff_to_remove.col_id) += coeff_to_remove.value;
        }
    } else {
        // DC solver stores the ybus internally, I update it
        // instead of building it over and over
        for(const Coeff& coeff : coeffs){
            algo.update_internal_Ybus(coeff, true);  // true => add back the coeff (using += )
        }
    }
}

} // namespace ls2g
