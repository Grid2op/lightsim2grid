// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "RegulatedElements.hpp"

#include <algorithm>
#include <sstream>
#include <stdexcept>

namespace ls2g {

void RegulatedElements::init(const std::vector<bool> & asked, TerminalKind kind)
{
    const std::size_t n = asked.size();
    kind_.assign(n, kind);
    id_.assign(n, -1);
    bus_.assign(n, BaseConstants::_deactivated_bus_id);
    remote_units_.clear();
    state_.assign(n, VoltageRegulatorState::OFF);
    for(std::size_t el = 0; el < n; ++el) ask(static_cast<int>(el), asked[el]);
}

void RegulatedElements::set(const std::vector<int> & kinds, const std::vector<int> & ids,
                            const std::vector<bool> & asked, int nb, const std::string & where)
{
    const std::size_t n = static_cast<std::size_t>(nb);
    if(kinds.size() != n || ids.size() != n || asked.size() != n){
        std::ostringstream exc_;
        exc_ << where << ": the regulated elements do not have the proper size (" << kinds.size() << " types, "
             << ids.size() << " ids and " << asked.size() << " regulators for " << nb << " elements).";
        throw std::runtime_error(exc_.str());
    }
    // as integers, before any becomes a TerminalKind
    for(std::size_t el = 0; el < n; ++el){
        if(is_terminal_kind(kinds[el])) continue;
        std::ostringstream exc_;
        exc_ << where << ": element " << el << " regulates an element of unknown type " << kinds[el] << ".";
        throw std::runtime_error(exc_.str());
    }
    kind_.resize(n);
    for(std::size_t el = 0; el < n; ++el) kind_[el] = static_cast<TerminalKind>(kinds[el]);
    id_ = ids;
    bus_.assign(n, BaseConstants::_deactivated_bus_id);
    remote_units_.clear();
    state_.assign(n, VoltageRegulatorState::OFF);
    for(int el = 0; el < nb; ++el){
        if(is_remote(el)) remote_units_.push_back(el);
        ask(el, asked[static_cast<std::size_t>(el)]);
    }
}

void RegulatedElements::set_target(int el, TerminalKind kind, int id)
{
    const std::size_t k = static_cast<std::size_t>(el);
    kind_[k] = kind;
    id_[k] = id;
    bus_[k] = BaseConstants::_deactivated_bus_id;
    const auto it = std::lower_bound(remote_units_.begin(), remote_units_.end(), el);
    const bool listed = it != remote_units_.end() && *it == el;
    if(is_remote(el) && !listed) remote_units_.insert(it, el);
    if(!is_remote(el) && listed) remote_units_.erase(it);
    ask(el, is_asked(el));
}

void RegulatedElements::ask(int el, bool on)
{
    state_[static_cast<std::size_t>(el)] = !on ? VoltageRegulatorState::OFF
                                         : (_has_bus(el) ? VoltageRegulatorState::ON : VoltageRegulatorState::SUSPENDED);
}

void RegulatedElements::refresh(int el, int bus)
{
    bus_[static_cast<std::size_t>(el)] = bus;
    ask(el, is_asked(el));
}

std::vector<int> RegulatedElements::kinds() const
{
    std::vector<int> res;
    res.reserve(kind_.size());
    for(const TerminalKind kind : kind_) res.push_back(static_cast<int>(kind));
    return res;
}

std::vector<bool> RegulatedElements::asked() const
{
    std::vector<bool> res(state_.size());
    for(std::size_t el = 0; el < state_.size(); ++el) res[el] = state_[el] != VoltageRegulatorState::OFF;
    return res;
}

}  // namespace ls2g
