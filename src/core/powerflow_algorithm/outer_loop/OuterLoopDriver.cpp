// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "OuterLoopDriver.hpp"

#include <cmath>
#include <stdexcept>

#include "LSGrid.hpp"

namespace ls2g {

void OuterContext::record_bus(const char * action, bool taken, int solver_bus, LimitViolationType reason,
                              real_type value, real_type limit) const
{
    if (trace == nullptr) return;
    const GlobalBusIdVect & solver_to_me = grid->id_ac_solver_to_me();
    const int me = solver_bus >= 0 && solver_bus < static_cast<int>(solver_to_me.size())
                   ? solver_to_me[solver_bus].cast_int() : -1;
    record(action, taken, ViolationElementType::BUS, me, reason, value, limit);
}

const OuterLoopDriverParams & OuterContext::driver_params() const
{
    return driver != nullptr ? *driver : grid->get_outer_loop_driver_params();
}

constexpr int OuterEndState::KEEP;

void OuterEndState::clear()
{
    gen_target_p.clear();
    storage_target_p.clear();
    load_target_p.clear();
    sgen_target_p.clear();
    hvdc_status.clear();
    phase_tap.clear();
    ratio_tap.clear();
    shunt_sections.clear();
    gen_voltage_control.clear();
    storage_voltage_control.clear();
    svc_voltage_control.clear();
    station_1_voltage_control.clear();
    station_2_voltage_control.clear();
    gen_slack.clear();
    storage_slack.clear();
    load_slack.clear();
    sgen_slack.clear();
    svc_standby.clear();
    slack_bus_p_max_mismatch_mw = std::numeric_limits<real_type>::quiet_NaN();
    robust_holds.clear();
    nb_gen = 0;
    nb_storage = 0;
    nb_load = 0;
    nb_sgen = 0;
    nb_svc = 0;
    nb_hvdc = 0;
}

void OuterEndState::size_for(const LSGrid & grid)
{
    nb_gen = grid.get_generators().nb();
    nb_storage = grid.get_storages().nb();
    nb_load = grid.get_loads().nb();
    nb_sgen = grid.get_static_generators().nb();
    nb_svc = grid.get_svcs().nb();
    nb_hvdc = grid.get_dclines().nb();
}

void check_driver_params(const OuterLoopDriverParams & params)
{
    if(params.max_outer_iterations < 0){
        throw std::runtime_error("OuterLoopDriverParams: max_outer_iterations must be >= 0.");
    }
    if(!(params.min_realistic_voltage < params.max_realistic_voltage)){
        throw std::runtime_error("OuterLoopDriverParams: min_realistic_voltage must be lower than "
                                 "max_realistic_voltage.");
    }
}

bool is_state_unrealistic(const LSGrid & grid,
                          const CplxVect & V,
                          const std::vector<bool> & vm_unknown,
                          const OuterLoopDriverParams & params)
{
    const GlobalBusIdVect & solver_to_me = grid.id_ac_solver_to_me();
    Eigen::Ref<const RealVect> vn_kv = grid.get_bus_vn_kv();
    const Eigen::Index nb_bus = V.size();
    for(Eigen::Index bus = 0; bus < nb_bus; ++bus){
        if(static_cast<std::size_t>(bus) >= vm_unknown.size() || !vm_unknown[bus]) continue;
        const real_type vm = std::abs(V(bus));
        if(vm >= params.min_realistic_voltage && vm <= params.max_realistic_voltage) continue;
        const int me = solver_to_me[static_cast<int>(bus)].cast_int();
        if(vn_kv(me) >= params.min_nominal_voltage_realistic_check) return true;
    }
    return false;
}

void find_unrealistic_voltages(const LSGrid & grid,
                               const CplxVect & V,
                               const std::vector<bool> & vm_unknown,
                               const OuterLoopDriverParams & params,
                               std::vector<UnrealisticVoltage> & out)
{
    // the same predicate as is_state_unrealistic, kept in step with it
    out.clear();
    const GlobalBusIdVect & solver_to_me = grid.id_ac_solver_to_me();
    Eigen::Ref<const RealVect> vn_kv = grid.get_bus_vn_kv();
    const Eigen::Index nb_bus = V.size();
    for(Eigen::Index bus = 0; bus < nb_bus; ++bus){
        if(static_cast<std::size_t>(bus) >= vm_unknown.size() || !vm_unknown[bus]) continue;
        const real_type vm = std::abs(V(bus));
        if(vm >= params.min_realistic_voltage && vm <= params.max_realistic_voltage) continue;
        const int me = solver_to_me[static_cast<int>(bus)].cast_int();
        if(vn_kv(me) < params.min_nominal_voltage_realistic_check) continue;
        UnrealisticVoltage u;
        u.bus_id = me;
        u.vm_pu = vm;
        // a NaN magnitude fails both comparisons above: it is reported against the lower bound
        u.limit_pu = vm > params.max_realistic_voltage ? params.max_realistic_voltage : params.min_realistic_voltage;
        out.push_back(u);
    }
}

}  // namespace ls2g
