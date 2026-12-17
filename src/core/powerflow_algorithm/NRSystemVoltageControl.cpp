// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include <cmath>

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

} // namespace ls2g
