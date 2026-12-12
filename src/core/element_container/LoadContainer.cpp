// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "LoadContainer.hpp"
#include "BinaryArchive.hpp"

#include <sstream>
#include <iostream>

namespace ls2g {

LoadContainer::StateRes LoadContainer::get_state() const
{
    LoadContainer::StateRes res(get_osc_pq_state(),  // osc : one side container
                                slack_.can_join_flags(),
                                slack_.weights(),
                                slack_.statuses());
    return res;
}

void LoadContainer::set_state(LoadContainer::StateRes & my_state)
{
    set_osc_pq_state(std::get<StateResIdx::OSC_PQ_STATE>(my_state));  // osc : one side container
    std::vector<bool> & can_join_slack = std::get<StateResIdx::CAN_JOIN_SLACK>(my_state);
    std::vector<real_type> & slack_weight = std::get<StateResIdx::SLACK_WEIGHT>(my_state);
    std::vector<int> & slack_status = std::get<StateResIdx::SLACK_STATUS>(my_state);
    const auto size = nb();
    check_size(can_join_slack, size, "can_join_slack");
    check_size(slack_weight, size, "slack_weight");
    check_size(slack_status, size, "slack_status");
    slack_.set(std::vector<bool>(static_cast<std::size_t>(size), false), can_join_slack, slack_weight, slack_status,
               "LoadContainer::set_state");
    reset_results();
}

void LoadContainer::save_binary(const std::string & path, bool atomic) const {
    ls2g::save_binary_generic(*this, path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR, atomic);
}

LoadContainer LoadContainer::load_binary(const std::string & path) {
    return ls2g::load_binary_generic<LoadContainer>(path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR);
}

} // namespace ls2g
