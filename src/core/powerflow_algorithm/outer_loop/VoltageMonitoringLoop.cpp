// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "VoltageMonitoringLoop.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "LSGrid.hpp"

namespace ls2g {

namespace {

const SolverBusIdVect & solver_map(const OuterContext & ctx)
{
    return ctx.view().id_me_to_solver();
}

bool is_released(const OuterContext & ctx, int svc_id)
{
    const StandbySvcControl * svc = ctx.controls != nullptr ? ctx.controls->standby_svc(svc_id) : nullptr;
    return svc != nullptr && svc->is_on();
}

}  // namespace

std::vector<int> VoltageMonitoringLoop::_held_svcs(const OuterGridView & view)
{
    std::vector<int> res;
    const VoltageControlSolverData & data = view.layout().voltage_control.controllers();
    for(int j = 0; j < data.n_controllers(); ++j){
        if(data.kind(j) == VoltageControlSolverData::SVC && data.is_held(j)) res.push_back(data.elem_id(j));
    }
    std::sort(res.begin(), res.end());
    return res;
}

void VoltageMonitoringLoop::_declare(const OuterContext & ctx) const
{
    // every idle standby SVC may be switched on
    for(int svc_id : _held_svcs(ctx.view())) ctx.controls->reserve_standby_svc(svc_id);
}

bool VoltageMonitoringLoop::_is_needed(const OuterContext & ctx) const
{
    const SvcContainer & svcs = ctx.grid->get_svcs();
    for(int svc_id : _held_svcs(ctx.view())){
        if(svcs.get_regulated_bus_id(svc_id) == svcs.get_bus_id()(svc_id).cast_int()) return true;
    }
    return false;
}

void VoltageMonitoringLoop::_initialize(OuterContext & ctx)
{
    svc_standby_check::SvcStandbyPlan plan;
    svc_standby_check::build_svc_standby_plan(*ctx.grid, solver_map(ctx), plan);
    const std::vector<int> held = _held_svcs(ctx.view());
    monitors_.clear();
    for(const auto & entry : plan.svcs){
        if(std::binary_search(held.begin(), held.end(), entry.svc_id)) monitors_.svcs.push_back(entry);
    }
    // a switched-on SVC stays on for good: resuming, the ones the solve resumed from left on
    // (their standby status) start on, at the set-point of the threshold they crossed
    switched_on_.clear();
    switched_on_high_.clear();
    if(!ctx.resume || ctx.resumed == nullptr || ctx.controls == nullptr) return;
    const SvcContainer & svcs = ctx.grid->get_svcs();
    const std::vector<int> & standby = ctx.resumed->svc_standby;
    for(std::size_t k = 0; k < standby.size(); ++k){
        const int svc_id = static_cast<int>(k);
        const bool low = standby[k] == static_cast<int>(StandbyStatus::ON_AT_LOW_SETPOINT);
        const bool high = standby[k] == static_cast<int>(StandbyStatus::ON_AT_HIGH_SETPOINT);
        if((!low && !high) || svc_id >= svcs.nb()) continue;
        const real_type target = high ? svcs.get_standby_high_target_vm_pu(svc_id) : svcs.get_standby_low_target_vm_pu(svc_id);
        StandbySvcControl * svc = std::isfinite(target) ? ctx.controls->standby_svc(svc_id) : nullptr;
        if(svc == nullptr) continue;
        svc->switch_on(target);
        switched_on_.emplace_back(svc_id, target);
        switched_on_high_.push_back(high ? 1 : 0);
    }
}

void VoltageMonitoringLoop::_end_state(OuterEndState & out) const
{
    for(std::size_t k = 0; k < switched_on_.size() && k < switched_on_high_.size(); ++k){
        const int svc_id = switched_on_[k].first;
        out.set_svc_standby(svc_id, switched_on_high_[k] ? StandbyStatus::ON_AT_HIGH_SETPOINT : StandbyStatus::ON_AT_LOW_SETPOINT);
        out.set_svc_voltage_control(svc_id, VoltageControlStatus::REGULATING);
    }
}

void VoltageMonitoringLoop::_detect(const OuterContext & ctx, std::vector<LimitViolation> & out) const
{
    if(!ctx.vm_checks || ctx.V == nullptr) return;
    if(ctx.is_detection()){
        // every idle SVC the grid flags standby, in the labelling of the solve that was checked
        svc_standby_check::SvcStandbyPlan plan;
        svc_standby_check::build_svc_standby_plan(*ctx.grid, solver_map(ctx), plan);
        svc_standby_check::check_svc_standby_violations(plan, *ctx.V, ctx.tol_vm_pu, ctx.view().masked(), out);
        return;
    }
    // the monitors still idle, compared strictly
    svc_standby_check::SvcStandbyPlan idle;
    for(const auto & entry : monitors_.svcs){
        if(!is_released(ctx, entry.svc_id)) idle.svcs.push_back(entry);
    }
    svc_standby_check::check_svc_standby_violations(idle, *ctx.V, ctx.tol_vm_pu, ctx.view().masked(), out);
}

OuterLoopStatus VoltageMonitoringLoop::_check(OuterContext & ctx)
{
    std::vector<LimitViolation> trigger;
    _detect(ctx, trigger);
    if(trigger.empty()) return OuterLoopStatus::STABLE;

    const SvcContainer & svcs = ctx.grid->get_svcs();
    bool changed = false;
    for(const LimitViolation & v : trigger){
        if(v.element_type != ViolationElementType::SVC) continue;
        real_type target;
        if(v.violation_type == LimitViolationType::LOW_VOLTAGE_SVC_STANDBY) target = svcs.get_standby_low_target_vm_pu(v.element_id);
        else if(v.violation_type == LimitViolationType::HIGH_VOLTAGE_SVC_STANDBY) target = svcs.get_standby_high_target_vm_pu(v.element_id);
        else continue;
        // without a set-point, or without the control a reservation gives, it stays idle
        StandbySvcControl * svc = std::isfinite(target) ? ctx.controls->standby_svc(v.element_id) : nullptr;
        ctx.record("SWITCH_ON", svc != nullptr, ViolationElementType::SVC, v.element_id,
                   v.violation_type, v.value, v.limit);
        if(svc == nullptr) continue;
        svc->switch_on(target);
        const char high = v.violation_type == LimitViolationType::HIGH_VOLTAGE_SVC_STANDBY ? 1 : 0;
        switched_on_.emplace_back(v.element_id, target);
        switched_on_high_.push_back(high);
        changed = true;
    }
    return changed ? OuterLoopStatus::UNSTABLE : OuterLoopStatus::STABLE;
}

}  // namespace ls2g
