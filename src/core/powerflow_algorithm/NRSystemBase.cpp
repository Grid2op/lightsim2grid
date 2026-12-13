// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "NRSystem.hpp"

// out-of-line on purpose: NRSystem.hpp only forward-declares LSGrid, the full
// type is needed to read the slack buses that are PQ. Base is the one component
// present in EVERY NRSystem instantiation (single- or multi-slack), so this must
// live here rather than in MultiSlack: a slack bus whose magnitude nothing pins
// needs the same Vm unknown + Q equation whether solved with NR_KLU (MultiSlack
// present) or NRSing_KLU (no MultiSlack extension).
#include "LSGrid.hpp"

namespace ls2g {

void Base::update_state(
    const LSGrid                     * lsgrid_ptr,
    const EigenRefConstCplxSpMat     & /*Ybus*/,
    const Eigen::Ref<const CplxVect> & /*Sbus*/,
    const Eigen::Ref<const RealVect> & /*slack_weights*/
)
{
    // The slack buses that are PQ (VoltageControlPlan::pq_slack_buses): the pv/pq
    // inputs leave the slack buses out, so their voltage role comes from here. They
    // get a Vm unknown and a Q equation (init_topology / register_in), as any PQ bus.
    //
    // READ, not re-derived: this is part of layer 2 of the plan the grid built into
    // its AC cache during pre_process_solver, in the very labelling this solve runs
    // in. Deriving it here walked every generator of the grid a second time, for an
    // answer that cannot have changed since -- nothing touches the grid between
    // pre_process_solver and compute_pf.
    pq_slack_buses_.clear();
    if (lsgrid_ptr != nullptr)
        pq_slack_buses_ = lsgrid_ptr->get_ac_voltage_control_plan().pq_slack_buses();

    // whether the slack buses other than the reference are fixed phasors (the opt-in of a
    // system without alpha), a pattern: changing it raises tell_slack_participate_changed,
    // so init_topology runs after this
    if (lsgrid_ptr != nullptr) fixed_phasor_slacks_ = lsgrid_ptr->get_fixed_phasor_slack();

    // the uniform start, same window and same reason (see NRSystem::begin_vm_lift)
    if (lsgrid_ptr != nullptr) uniform_start_vm_ = lsgrid_ptr->get_ac_uniform_start_vm();
    else uniform_start_vm_.resize(0);
}

} // namespace ls2g
