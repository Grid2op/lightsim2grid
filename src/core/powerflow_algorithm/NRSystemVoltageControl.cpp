// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "NRSystem.hpp"

// out-of-line on purpose: NRSystem.hpp only forward-declares LSGrid (it is
// included BY LSGrid.hpp), the full type is needed to pull the controller data
#include "LSGrid.hpp"

namespace ls2g {

void VoltageControl::update_state(
    const Base                       * /*nr_system_base_ptr*/,
    const LSGrid                     * lsgrid_ptr,
    const EigenRefConstCplxSpMat     & /*Ybus*/,
    const Eigen::Ref<const CplxVect> & /*Sbus*/,
    const Eigen::Ref<const RealVect> & /*slack_weights*/
)
{
    // READ, not re-derived: layer 3 of the plan the grid built into its AC cache
    // during pre_process_solver (see LSGrid::_build_into_cache). Building it here
    // meant walking every generator, SVC and converter station of the grid a second
    // time per solve -- plus the pv / pq split it is keyed on a third -- for an answer that
    // cannot have changed since. It also means the controller list and the pv-pq
    // split it is keyed on are now built from one another rather than from two
    // independent walks of the containers.
    data_.clear();
    if(lsgrid_ptr != nullptr) data_ = lsgrid_ptr->get_ac_voltage_control_plan().controllers();
    my_size_ = data_.n_controllers();
    // a caller-set per-solve set-point (a batch row's generator gen_v) wins over the
    // grid's own, group by group -- see set_v_set_override
    if(v_set_override_.size() == data_.n_groups()){
        for(int g = 0; g < data_.n_groups(); ++g){
            if(std::isfinite(v_set_override_(g))) data_.v_set(g) = v_set_override_(g);
        }
    }
    _apply_row();
    // A held controller (LSGrid::set_hold_frozen_regulators) holds the reactive output
    // its generator was frozen at -- read here, every solve, off the generator itself, so
    // that a new set-point is never stale. A generator disconnected since the plan was
    // built holds nothing (and has nothing in Sbus). A held SVC (an idle standby one, see
    // VoltageControlPlan::build_controllers' `hold_monitors`) holds 0.
    q_held_ = RealVect::Zero(my_size_);
    if(lsgrid_ptr != nullptr && data_.held.size() == my_size_){
        const GeneratorContainer & gens = lsgrid_ptr->get_generators();
        const real_type sn_mva = lsgrid_ptr->get_sn_mva();
        for(int j = 0; j < my_size_; ++j){
            if(!data_.is_held(j)) continue;
            if(data_.kind(j) != VoltageControlSolverData::GEN) continue;
            const int gen_id = data_.elem_id(j);
            if(gens.get_status(gen_id)) q_held_(j) = gens.get_target_q_mvar(gen_id) / sn_mva;
        }
    }
    // per-solve init: the reactive injection state starts at 0 (gen convention), a held
    // controller at the output it holds; nobody held by value yet (set_held_controllers)
    q_ = q_held_;
    hold_q_.clear();
    // data_ is now current for this compute_pf() call -- safe to derive
    // group_stranded_ from it (see set_masked_buses / _recompute_group_stranded).
    _recompute_group_stranded();
}

void VoltageControl::_apply_row()
{
    seat_bus_ = data_.bus;
    reg_of_ = IntVect(my_size_);
    v_set_of_ = RealVect(my_size_);
    for(int j = 0; j < my_size_; ++j){
        reg_of_(j) = data_.reg_bus(data_.group(j));
        v_set_of_(j) = data_.v_set(data_.group(j));
    }
    if(row_.empty() || row_.bus.size() != my_size_) return;
    data_.bus = row_.bus;
    data_.weight = row_.weight;
    reg_of_ = row_.reg_bus;
    v_set_of_ = row_.v_set;
}

void VoltageControl::_register_reach(const NRLedger& ledger)
{
    cluster_.clear();
    if(!_moving_form()) return;
    const std::size_t nc = static_cast<std::size_t>(data_.n_controllers());
    stand_buses_ = reach_.buses;
    stand_q_rows_.assign(nc, std::vector<int>());
    stand_vm_cols_.assign(nc, std::vector<int>());
    aim_buses_ = reach_.reg_buses;
    aim_vm_cols_.assign(nc, std::vector<int>());
    std::map<int, std::vector<int> > who_aims_at;  // bus -> controllers, in order
    for(std::size_t j = 0; j < nc; ++j){
        for(int bus : stand_buses_[j]){
            stand_q_rows_[j].push_back(ledger.q_row(bus));
            stand_vm_cols_[j].push_back(ledger.vm_col(bus));
        }
        aim_buses_[j].insert(aim_buses_[j].begin(), data_.reg_bus(data_.group(static_cast<int>(j))));
        for(int bus : aim_buses_[j]){
            aim_vm_cols_[j].push_back(ledger.vm_col(bus));
            who_aims_at[bus].push_back(static_cast<int>(j));
        }
    }
    cluster_.assign(nc, std::vector<int>());
    for(std::size_t j = 0; j < nc; ++j){
        std::set<int> others;
        for(int bus : aim_buses_[j]) others.insert(who_aims_at[bus].begin(), who_aims_at[bus].end());
        cluster_[j].assign(others.begin(), others.end());
    }
}

void VoltageControl::_declare_ordering_moving(OrderingConstraints& out) const
{
    // as declare_ordering_constraints, for the controllers whose rows have an entry on each
    // other's Q column, directly or not: they go together
    const int nc = data_.n_controllers();
    std::vector<char> seen(static_cast<std::size_t>(nc), 0);
    for(int start = 0; start < nc; ++start){
        if(seen[static_cast<std::size_t>(start)]) continue;
        std::set<int> together;
        std::vector<int> to_visit(1, start);
        seen[static_cast<std::size_t>(start)] = 1;
        while(!to_visit.empty()){
            const int j = to_visit.back();
            to_visit.pop_back();
            together.insert(j);
            for(int m : cluster_[static_cast<std::size_t>(j)]){
                if(seen[static_cast<std::size_t>(m)]) continue;
                seen[static_cast<std::size_t>(m)] = 1;
                to_visit.push_back(m);
            }
        }
        OrderingConstraint c;
        c.in_order = true;
        std::set<int> lead;
        for(int j : together){
            if(q_cols_[j] >= 0) c.follow.push_back(q_cols_[j]);
            if(ctrl_vm_cols_[j] >= 0) lead.insert(ctrl_vm_cols_[j]);
            for(int col : stand_vm_cols_[static_cast<std::size_t>(j)]) if(col >= 0) lead.insert(col);
            for(int col : aim_vm_cols_[static_cast<std::size_t>(j)]) if(col >= 0) lead.insert(col);
        }
        for(int j : together){
            const int row = _seat_row(j);
            if(row >= 0 && std::find(c.follow.begin(), c.follow.end(), row) == c.follow.end()) c.follow.push_back(row);
        }
        c.lead.assign(lead.begin(), lead.end());
        if(!c.follow.empty() && !c.lead.empty()) out.push_back(std::move(c));
    }
}

void VoltageControl::_declare_entries_moving(FeatureSink& sink)
{
    const std::size_t nc = static_cast<std::size_t>(data_.n_controllers());
    h_stand_.assign(nc, std::vector<int>());
    h_aim_.assign(nc, std::vector<int>());
    h_row_q_.assign(nc, std::vector<int>());
    for(std::size_t j = 0; j < nc; ++j){
        const int q_col = q_cols_[j];
        const int row = _seat_row(static_cast<int>(j));
        if(q_rows_[j] >= 0 && q_col >= 0) h_qrow_[j] = sink.add(q_rows_[j], q_col);
        for(int q_row : stand_q_rows_[j]) h_stand_[j].push_back(q_row >= 0 && q_col >= 0 ? sink.add(q_row, q_col) : -1);
        for(int vm_col : aim_vm_cols_[j]) h_aim_[j].push_back(row >= 0 && vm_col >= 0 ? sink.add(row, vm_col) : -1);
        for(int m : cluster_[j]) h_row_q_[j].push_back(row >= 0 && q_cols_[m] >= 0 ? sink.add(row, q_cols_[m]) : -1);
    }
}

void VoltageControl::_fill_feature_values_moving(FeatureWriter& writer) const
{
    const auto write = [&writer](int handle, real_type value){ if(handle >= 0) writer.add(handle, value); };
    const int nc = data_.n_controllers();
    for(int j = 0; j < nc; ++j){
        const std::size_t js = static_cast<std::size_t>(j);
        const real_type minus_one = static_cast<real_type>(-1.);
        const real_type one = static_cast<real_type>(1.);
        if(data_.bus(j) == seat_bus_(j)) write(h_qrow_[js], minus_one);
        else for(std::size_t k = 0; k < stand_buses_[js].size(); ++k) if(stand_buses_[js][k] == data_.bus(j)) write(h_stand_[js][k], minus_one);
        // the entries of the forms the row is not in stay at 0
        const bool active = _regulates(j);
        const int ref = active ? _ref_moving(j) : j;
        for(std::size_t k = 0; k < cluster_[js].size(); ++k){
            const int m = cluster_[js][k];
            if(!active) { if(m == j) write(h_row_q_[js][k], one); }
            else if(ref == j) { if(_regulates(m) && reg_of_(m) == reg_of_(j)) write(h_row_q_[js][k], data_.slope(m)); }
            else if(m == j) write(h_row_q_[js][k], data_.weight(ref));
            else if(m == ref) write(h_row_q_[js][k], -data_.weight(j));
        }
        if(!active || ref != j) continue;
        for(std::size_t k = 0; k < aim_buses_[js].size(); ++k) if(aim_buses_[js][k] == reg_of_(j)) write(h_aim_[js][k], one);
    }
}

void VoltageControl::_fill_custom_rows_moving(Eigen::Ref<RealVect> res,
                                              const Eigen::Ref<const RealVect>& Vm,
                                              const Eigen::Ref<const RealVect>& dx) const
{
    const int nc = data_.n_controllers();
    const auto Qt = [&](int j){ return q_(j) + dx(q_cols_[j]); };
    for(int j = 0; j < nc; ++j){
        const std::size_t js = static_cast<std::size_t>(j);
        const int row = _seat_row(j);
        if(!_regulates(j)){
            res(row) -= Qt(j) - (_masked_ctrl(j) || !_held(j) ? static_cast<real_type>(0.) : _held_q(j));
            continue;
        }
        const int ref = _ref_moving(j);
        if(ref != j){
            res(row) -= data_.weight(ref) * Qt(j) - data_.weight(j) * Qt(ref);
            continue;
        }
        real_type total = Vm(reg_of_(j)) - v_set_of_(j);
        for(std::size_t k = 0; k < aim_buses_[js].size(); ++k){
            if(aim_buses_[js][k] == reg_of_(j) && aim_vm_cols_[js][k] >= 0) total += dx(aim_vm_cols_[js][k]);
        }
        for(int m : cluster_[js]) if(_regulates(m) && reg_of_(m) == reg_of_(j)) total += data_.slope(m) * Qt(m);
        res(row) -= total;
    }
}

} // namespace ls2g
