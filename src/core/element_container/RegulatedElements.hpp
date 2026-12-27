// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef REGULATED_ELEMENTS_H
#define REGULATED_ELEMENTS_H

#include <string>
#include <vector>

#include "BaseConstants.hpp"
#include "Utils.hpp"

namespace ls2g {

/**
 * Whether a unit regulates a voltage. The user asks for "on" or "off"; SUSPENDED is never asked
 * for: it is "on" while what is regulated has no bus (see RegulatedElements).
 *
 * An input state, not the result of a solve (VoltageControlStatus is that one). An `enum class`
 * so that every reader says what it means: "regulates now" (== ON, what decides a solve) or
 * "was asked to" (!= OFF).
 */
enum class VoltageRegulatorState : int {
    OFF = 0,
    ON = 1,
    SUSPENDED = 2
};

/**
 * What each unit of a container regulates, and whether it does: shared by everything that
 * regulates a voltage (generators, SVCs, storage units, converter stations, shunt sections,
 * ratio tap changers).
 *
 * A unit regulates an ELEMENT, never a bus: `(kind, id)`, with ITSELF for its own terminal (the
 * default) and NONE for nothing. The bus follows from where that element is. For ITSELF it is
 * the unit's own bus, which the container has at hand. For the others ("remote" targets) LSGrid
 * resolves it, LSGrid::_refresh_regulated_buses being the only caller of `refresh`, and it is
 * stored here for the solver, the voltage-control plan and the batches to read. -1 while the
 * element has no bus: the regulator is then SUSPENDED, and is ON again once it has one.
 *
 * Only the targets and what was asked are saved (see kinds / ids / asked): the buses, and so
 * SUSPENDED, follow from the elements and are found again on load.
 */
class LS2G_API RegulatedElements final
{
    public:
        /// `asked.size()` units, all with the target `kind` (ITSELF or NONE)
        void init(const std::vector<bool> & asked, TerminalKind kind);
        /// from a saved state: throws, naming `where`, on a wrong size or an unknown kind
        void set(const std::vector<int> & kinds, const std::vector<int> & ids,
                 const std::vector<bool> & asked, int nb, const std::string & where);

        int nb() const { return static_cast<int>(state_.size()); }
        TerminalKind kind(int el) const { return kind_[static_cast<std::size_t>(el)]; }
        /// the position of the regulated element in its container (-1 for ITSELF and NONE)
        int id(int el) const { return id_[static_cast<std::size_t>(el)]; }
        bool is_itself(int el) const { return kind(el) == TerminalKind::ITSELF; }
        bool is_remote(int el) const { return !is_itself(el) && kind(el) != TerminalKind::NONE; }
        VoltageRegulatorState state(int el) const { return state_[static_cast<std::size_t>(el)]; }
        bool is_on(int el) const { return state(el) == VoltageRegulatorState::ON; }
        bool is_asked(int el) const { return state(el) != VoltageRegulatorState::OFF; }
        /// the bus (grid id) of a remote target, -1 if it has none; meaningless for ITSELF
        int remote_bus(int el) const { return bus_[static_cast<std::size_t>(el)]; }
        /// the units with a remote target, in increasing order
        const std::vector<int> & remote_units() const { return remote_units_; }

        /// `kind` and `id` checked by the caller. Its bus is not known until the next `refresh`
        void set_target(int el, TerminalKind kind, int id);
        /// ask unit `el` to regulate, or not to: SUSPENDED if its target has no bus
        void ask(int el, bool on);
        /// the bus of the target of `el` (a remote one) is `bus`, -1 for none
        void refresh(int el, int bus);

        // what is saved
        std::vector<int> kinds() const;
        const std::vector<int> & ids() const { return id_; }
        std::vector<bool> asked() const;

    private:
        // has the target of `el` a bus: ITSELF always does, as far as the regulator is concerned
        // (a unit without a bus is disconnected, which its status says)
        bool _has_bus(int el) const { return is_itself(el) || remote_bus(el) >= 0; }

        std::vector<TerminalKind> kind_;
        std::vector<int> id_;
        std::vector<VoltageRegulatorState> state_;
        // derived, never serialized
        std::vector<int> bus_;
        std::vector<int> remote_units_;
};

/// read again the bus of every remote target, `bus_of(kind, id)` giving it (-1: none). Returns
/// whether a unit that regulates, or did, changed bus or state
template<class BusOf>
bool refresh_regulated_buses_of(RegulatedElements & regulation, const BusOf & bus_of){
    bool changed = false;
    for(const int el : regulation.remote_units()){
        const int bus_before = regulation.remote_bus(el);
        const bool was_on = regulation.is_on(el);
        regulation.refresh(el, bus_of(regulation.kind(el), regulation.id(el)));
        const bool is_on = regulation.is_on(el);
        changed = changed || was_on != is_on || (is_on && regulation.remote_bus(el) != bus_before);
    }
    return changed;
}

}  // namespace ls2g

#endif  // REGULATED_ELEMENTS_H
