// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "SGenContainer.hpp"
#include "BinaryArchive.hpp"

#include <iostream>

namespace ls2g {

void SGenContainer::init(const Eigen::Ref<const RealVect> & sgen_p,
                         const Eigen::Ref<const RealVect> & sgen_q,
                         const Eigen::Ref<const RealVect> & sgen_pmin,
                         const Eigen::Ref<const RealVect> & sgen_pmax,
                         const Eigen::Ref<const RealVect> & sgen_qmin,
                         const Eigen::Ref<const RealVect> & sgen_qmax,
                         const Eigen::Ref<const Eigen::VectorXi> & sgen_bus_id)
{
    init_osc_pq(sgen_p, sgen_q, sgen_bus_id, "static_generators");
    
    int size = nb();
    check_size(sgen_pmin, size, "sgen_pmin");
    check_size(sgen_pmax, size, "sgen_pmax");
    check_size(sgen_qmin, size, "sgen_qmin");
    check_size(sgen_qmax, size, "sgen_qmax");

    p_min_mw_ = sgen_pmin;
    p_max_mw_ = sgen_pmax;
    q_min_mvar_ = sgen_qmin;
    q_max_mvar_ = sgen_qmax;
    slack_.reset(static_cast<std::size_t>(size));
    reset_results();
}

SGenContainer::StateRes SGenContainer::get_state() const
{
     std::vector<real_type> p_min(p_min_mw_.begin(), p_min_mw_.end());
     std::vector<real_type> p_max(p_max_mw_.begin(), p_max_mw_.end());
     std::vector<real_type> q_min(q_min_mvar_.begin(), q_min_mvar_.end());
     std::vector<real_type> q_max(q_max_mvar_.begin(), q_max_mvar_.end());
     SGenContainer::StateRes res(get_osc_pq_state(), p_min, p_max, q_min, q_max,
                                 slack_.can_join_flags(), slack_.weights(), slack_.statuses());
     return res;
}

void SGenContainer::set_state(SGenContainer::StateRes & my_state )
{    
    set_osc_pq_state(std::get<StateResIdx::OSC_PQ_STATE>(my_state));

    std::vector<real_type> & p_min = std::get<StateResIdx::P_MIN>(my_state);
    std::vector<real_type> & p_max = std::get<StateResIdx::P_MAX>(my_state);
    std::vector<real_type> & q_min = std::get<StateResIdx::Q_MIN>(my_state);
    std::vector<real_type> & q_max = std::get<StateResIdx::Q_MAX>(my_state);
    std::vector<bool> & can_join_slack = std::get<StateResIdx::CAN_JOIN_SLACK>(my_state);
    std::vector<real_type> & slack_weight = std::get<StateResIdx::SLACK_WEIGHT>(my_state);
    std::vector<int> & slack_status = std::get<StateResIdx::SLACK_STATUS>(my_state);
    const auto size = nb();

    GenericContainer::check_size(p_min, size, "p_min");
    GenericContainer::check_size(p_max, size, "p_max");
    GenericContainer::check_size(q_min, size, "q_min");
    GenericContainer::check_size(q_max, size, "q_max");
    GenericContainer::check_size(can_join_slack, size, "can_join_slack");
    GenericContainer::check_size(slack_weight, size, "slack_weight");
    GenericContainer::check_size(slack_status, size, "slack_status");

    p_min_mw_ = RealVect::Map(p_min.data(), size);
    p_max_mw_ = RealVect::Map(p_max.data(), size);
    q_min_mvar_ = RealVect::Map(q_min.data(), size);
    q_max_mvar_ = RealVect::Map(q_max.data(), size);
    slack_.set(std::vector<bool>(static_cast<std::size_t>(size), false), can_join_slack, slack_weight, slack_status,
               "SGenContainer::set_state");
    reset_results();
}

void SGenContainer::save_binary(const std::string & path, bool atomic) const {
    ls2g::save_binary_generic(*this, path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR, atomic);
}

SGenContainer SGenContainer::load_binary(const std::string & path) {
    return ls2g::load_binary_generic<SGenContainer>(path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR);
}

} // namespace ls2g
