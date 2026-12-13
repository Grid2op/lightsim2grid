// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LOAD_CONTAINER_H
#define LOAD_CONTAINER_H


#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"
#include "Eigen/SparseLU"

#include "Utils.hpp"
#include "OneSideContainer_PQ.hpp"
#include "SlackParticipation.hpp"

namespace ls2g {


class LoadContainer;
class LS2G_API LoadInfo : public OneSideContainer_PQ::OneSidePQInfo
{
    public:
        // how it takes part in balancing the active power (see SlackParticipation; no solve
        // reads it yet: step 2b of the slack refactor)
        bool can_join_slack;
        real_type slack_weight;
        SlackStatus slack_status;

        inline LoadInfo(const LoadContainer & r_data_load, int my_id) noexcept;
};


/**
This class is a container for all loads on the grid.

The convention used for the generator is the same as in pandapower:
https://pandapower.readthedocs.io/en/latest/elements/load.html

and for modeling of the Ybus matrix:
https://pandapower.readthedocs.io/en/latest/elements/load.html#electric-model

A load carries `can_join_slack`, a `slack_weight` and a `slack_status` (see
SlackParticipation), like the generators and the storage units: the state a load joining the
balance of the active power will be read from. Nothing reads it yet; the Newton gives loads a
share with step 2b of the slack refactor (docs/dev_notes/slack_handling_refactor.md).
**/
class LS2G_API LoadContainer final: public OneSideContainer_PQ, public IteratorAdder<LoadContainer, LoadInfo>
{
    friend class LoadInfo;

    public:
        using DataInfo = LoadInfo;

    // regular implementation
    public:
        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)
        using StateRes = std::tuple<
           OneSideContainer_PQ::StateRes,  // state of the base class
           std::vector<bool>,              // can_join_slack
           std::vector<real_type>,         // slack_weight
           std::vector<int>                // slack_status (a SlackStatus)
           > ;
        enum StateResIdx {
            OSC_PQ_STATE = 0,
            CAN_JOIN_SLACK,
            SLACK_WEIGHT,
            SLACK_STATUS,
            NB_ELEM
        };
        static_assert(std::tuple_size<StateRes>::value == StateResIdx::NB_ELEM,
                      "LoadContainer::StateRes and StateResIdx do not match");
        
        LoadContainer() noexcept = default;
        ~LoadContainer() noexcept override = default;
        
        // pickle (python)
        LoadContainer::StateRes get_state() const;
        void set_state(LoadContainer::StateRes & my_state);

        // fast binary serialization (additive alternative to pickle, see BinaryArchive.hpp)
        void save_binary(const std::string & path, bool atomic = true) const;
        static LoadContainer load_binary(const std::string & path);
        static const char * binary_type_tag() { return "LoadContainer"; }  // written into / checked against the binary file header
        
        void init(const Eigen::Ref<const RealVect> & load_p_mw,
                  const Eigen::Ref<const RealVect> & load_q_mvar,
                  const Eigen::Ref<const Eigen::VectorXi> & load_bus_id
                  )
        {
            init_osc_pq(load_p_mw,
                        load_q_mvar,
                        load_bus_id,
                        "loads");
            slack_.reset(static_cast<std::size_t>(nb()));
            reset_results();
        }

        // ---- can_join_slack / slack_weight / slack_status (see SlackParticipation; LSGrid validates the ids) ----
        void set_can_join_slack(int load_id, bool value, DualAlgoControl & solver_control){
            slack_.set_can_join(load_id, value, solver_control);
        }
        void set_slack_weight(int load_id, real_type weight, DualAlgoControl & solver_control){
            slack_.set_weight(load_id, weight, setpoint_change_tol_, solver_control, "LSGrid::set_load_slack_weight");
        }
        void set_slack_status(int load_id, SlackStatus status, DualAlgoControl & solver_control){
            slack_.set_status(load_id, status, solver_control, "LSGrid::set_load_slack_status");
        }
        bool get_can_join_slack(int load_id) const {return slack_.can_join(load_id);}
        real_type get_slack_weight(int load_id) const {return slack_.weight(load_id);}
        SlackStatus get_slack_status(int load_id) const {return slack_.status(load_id);}
        const SlackParticipation & get_slack_participation() const {return slack_;}

    protected:
        // load convention: the setpoint is drawn from the grid
        void _fillSbus(Eigen::Ref<CplxVect> Sbus, const SolverBusIdVect & id_grid_to_solver, bool /*ac*/) const override
        {
            _stamp_pq(Sbus, id_grid_to_solver, -1., "LoadContainer::fillSbus");
        }

    protected:
        bool _in_topo_vect() const override { return true; }

        // the one-side checks plus the slack weights
        void _check_valid(int nb_bus,
                          int nb_sub,
                          const SubstationContainer & substations,
                          std::vector<int> & all_pos_topo_vect) const override
        {
            OneSideContainer_PQ::_check_valid(nb_bus, nb_sub, substations, all_pos_topo_vect);
            slack_.check_weights("load");
        }

    private:
        // how the loads take part in balancing the active power (never tagged a slack)
        SlackParticipation slack_;
};

inline LoadInfo::LoadInfo(const LoadContainer & r_data_load, int my_id) noexcept:
        OneSidePQInfo(r_data_load, my_id),
        can_join_slack(false),
        slack_weight(0.),
        slack_status(SlackStatus::NO_SHARE)
{
    if((my_id >= 0) && (my_id < r_data_load.nb()))
    {
        can_join_slack = r_data_load.slack_.can_join(my_id);
        slack_weight = r_data_load.slack_.weight(my_id);
        slack_status = r_data_load.slack_.status(my_id);
    }
}


} // namespace ls2g

#endif  //LOAD_CONTAINER_H
