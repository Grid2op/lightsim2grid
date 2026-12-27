// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef REGULATED_ELEMENT_HELPERS_H
#define REGULATED_ELEMENT_HELPERS_H

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "LSGrid.hpp"

namespace ls2g_tests {

/**
 * A regulator is pointed at an element, and many tests only care about the bus: this gives an
 * element standing on `bus`, a load first, the branches last (the tests trip and move them).
 */
inline std::pair<ls2g::TerminalKind, int> element_on_bus(const ls2g::LSGrid & grid, int bus)
{
    using ls2g::TerminalKind;
    const auto among = [bus](const auto & elements){
        for(const auto & el : elements) if(el.connected && el.bus_id == bus) return el.id;
        return -1;
    };
    int id = among(grid.get_loads());
    if(id >= 0) return {TerminalKind::LOAD, id};
    id = among(grid.get_shunts());
    if(id >= 0) return {TerminalKind::SHUNT, id};
    id = among(grid.get_static_generators());
    if(id >= 0) return {TerminalKind::SGEN, id};
    id = among(grid.get_generators());
    if(id >= 0) return {TerminalKind::GEN, id};
    id = among(grid.get_storages());
    if(id >= 0) return {TerminalKind::STORAGE, id};
    id = among(grid.get_svcs());
    if(id >= 0) return {TerminalKind::SVC, id};
    for(const auto & el : grid.get_dclines()){
        if(el.connected_1 && el.bus_1_id == bus) return {TerminalKind::HVDC_SIDE_1, el.id};
        if(el.connected_2 && el.bus_2_id == bus) return {TerminalKind::HVDC_SIDE_2, el.id};
    }
    for(const auto & el : grid.get_trafos()){
        if(el.connected_1 && el.bus_1_id == bus) return {TerminalKind::TRAFO_SIDE_1, el.id};
        if(el.connected_2 && el.bus_2_id == bus) return {TerminalKind::TRAFO_SIDE_2, el.id};
    }
    for(const auto & el : grid.get_lines()){
        if(el.connected_1 && el.bus_1_id == bus) return {TerminalKind::LINE_SIDE_1, el.id};
        if(el.connected_2 && el.bus_2_id == bus) return {TerminalKind::LINE_SIDE_2, el.id};
    }
    throw std::runtime_error("element_on_bus: nothing is connected to bus " + std::to_string(bus) + ".");
}

/// generator `gen_id` regulates what stands on `bus` (itself on its own), its set-point in pu unchanged
inline void gen_regulates_bus(ls2g::LSGrid & grid, int gen_id, int bus)
{
    if(grid.get_generators()[gen_id].bus_id == bus){
        grid.set_gen_regulated_element(gen_id, ls2g::TerminalKind::ITSELF, -1, grid.get_generators()[gen_id].target_vm_pu);
        return;
    }
    const auto el = element_on_bus(grid, bus);
    grid.set_gen_regulated_element(gen_id, el.first, el.second, grid.get_generators()[gen_id].target_vm_pu);
}

/// the same for an SVC
inline void svc_regulates_bus(ls2g::LSGrid & grid, int svc_id, int bus)
{
    if(grid.get_svcs()[svc_id].bus_id == bus){
        grid.set_svc_regulated_element(svc_id, ls2g::TerminalKind::ITSELF, -1, grid.get_svcs()[svc_id].target_vm_pu);
        return;
    }
    const auto el = element_on_bus(grid, bus);
    grid.set_svc_regulated_element(svc_id, el.first, el.second, grid.get_svcs()[svc_id].target_vm_pu);
}

/// init_svcs, then what each regulates: the elements on the buses `regulated_bus` have to exist
inline void init_svcs_regulating(ls2g::LSGrid & grid, const std::vector<int> & mode,
                                 const ls2g::RealVect & target_vm_pu, const ls2g::RealVect & q_setpoint_mvar,
                                 const ls2g::RealVect & slope_pu, const ls2g::RealVect & b_min, const ls2g::RealVect & b_max,
                                 const Eigen::VectorXi & regulated_bus, const Eigen::VectorXi & svc_bus)
{
    grid.init_svcs(mode, target_vm_pu, q_setpoint_mvar, slope_pu, b_min, b_max, svc_bus);
    for(int svc_id = 0; svc_id < static_cast<int>(mode.size()); ++svc_id){
        if(regulated_bus(svc_id) != svc_bus(svc_id)) svc_regulates_bus(grid, svc_id, regulated_bus(svc_id));
    }
}

/// a ratio tap changer regulates one of its own sides if `bus` is there, else what stands on it
inline void ratio_tap_regulates_bus(ls2g::LSGrid & grid, int trafo_id, bool regulating, ls2g::real_type target_vm_pu,
                                    ls2g::real_type deadband_pu, int bus)
{
    const auto trafo = grid.get_trafos()[trafo_id];
    std::pair<ls2g::TerminalKind, int> el(ls2g::TerminalKind::TRAFO_SIDE_1, trafo_id);
    if(trafo.bus_1_id != bus){
        if(trafo.bus_2_id == bus) el.first = ls2g::TerminalKind::TRAFO_SIDE_2;
        else el = element_on_bus(grid, bus);
    }
    grid.set_trafo_ratio_tap_regulation(trafo_id, regulating, target_vm_pu, deadband_pu, el.first, el.second);
}

/// a shunt regulates itself on its own bus, else what stands on `bus`
inline void shunt_regulates_bus(ls2g::LSGrid & grid, int shunt_id, bool regulating, ls2g::real_type target_vm_pu,
                                ls2g::real_type deadband_pu, int bus)
{
    std::pair<ls2g::TerminalKind, int> el(ls2g::TerminalKind::ITSELF, -1);
    if(grid.get_shunts()[shunt_id].bus_id != bus) el = element_on_bus(grid, bus);
    grid.set_shunt_section_regulation(shunt_id, regulating, target_vm_pu, deadband_pu, el.first, el.second);
}

}  // namespace ls2g_tests

#endif  // REGULATED_ELEMENT_HELPERS_H
