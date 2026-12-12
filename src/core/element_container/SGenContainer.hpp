// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef SGEN_CONTAINER_H
#define SGEN_CONTAINER_H


#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"
#include "Eigen/SparseLU"

#include "Utils.hpp"
#include "OneSideContainer_PQ.hpp"
#include "SlackParticipation.hpp"

namespace ls2g {


class SGenContainer;
class LS2G_API SGenInfo  : public OneSideContainer_PQ::OneSidePQInfo
{
    public:
        // members
        real_type min_q_mvar;
        real_type max_q_mvar;
        real_type min_p_mw;
        real_type max_p_mw;
        // how it takes part in balancing the active power (see SlackParticipation; no solve
        // reads it yet: step 2b of the slack refactor)
        bool can_join_slack;
        real_type slack_weight;
        SlackStatus slack_status;

        inline SGenInfo(const SGenContainer & r_data_sgen, int my_id) noexcept;
};

/**
This class is a container for all static generator (PQ generators) on the grid.
They are given in the generator convention: positive sign for P,Q => the power is produced.

The convention used for the static is the same as in pandapower:
https://pandapower.readthedocs.io/en/latest/elements/sgen.html

and for modeling of the Ybus matrix:
https://pandapower.readthedocs.io/en/latest/elements/sgen.html#electric-model

A static generator carries `can_join_slack`, a `slack_weight` and a `slack_status` (see
SlackParticipation), like the generators: nothing reads it yet, the Newton gives static
generators a share with step 2b of the slack refactor.
**/
class LS2G_API SGenContainer final: public OneSideContainer_PQ, public IteratorAdder<SGenContainer, SGenInfo>
{
    // TODO make a single class for load and shunt and just specialize the part where the
    // TODO powerflow equations are located (when i update the Y matrix)

    friend class SGenInfo;

    public:
        using DataInfo = SGenInfo;

    public:
        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)
        using StateRes = std::tuple<
           OneSideContainer_PQ::StateRes,
           std::vector<real_type>, // p_min
           std::vector<real_type>, //  p_max
           std::vector<real_type>, //  q_min
           std::vector<real_type>, //  q_max
           std::vector<bool>,      // can_join_slack
           std::vector<real_type>, // slack_weight
           std::vector<int>        // slack_status (a SlackStatus)
           >;
        enum StateResIdx {
            OSC_PQ_STATE = 0,
            P_MIN,
            P_MAX,
            Q_MIN,
            Q_MAX,
            CAN_JOIN_SLACK,
            SLACK_WEIGHT,
            SLACK_STATUS,
            NB_ELEM
        };
        static_assert(std::tuple_size<StateRes>::value == StateResIdx::NB_ELEM,
                      "SGenContainer::StateRes and StateResIdx do not match");
        
        SGenContainer() noexcept = default;
        ~SGenContainer() noexcept override = default;
        
        // pickle (python)
        SGenContainer::StateRes get_state() const;
        void set_state(SGenContainer::StateRes & my_state );

        // fast binary serialization (additive alternative to pickle, see BinaryArchive.hpp)
        void save_binary(const std::string & path, bool atomic = true) const;
        static SGenContainer load_binary(const std::string & path);
        static const char * binary_type_tag() { return "SGenContainer"; }  // written into / checked against the binary file header
        
        
        void init(const Eigen::Ref<const RealVect> & sgen_p,
                  const Eigen::Ref<const RealVect> & sgen_q,
                  const Eigen::Ref<const RealVect> & sgen_pmin,
                  const Eigen::Ref<const RealVect> & sgen_pmax,
                  const Eigen::Ref<const RealVect> & sgen_qmin,
                  const Eigen::Ref<const RealVect> & sgen_qmax,
                  const Eigen::Ref<const Eigen::VectorXi> & sgen_bus_id
                  );

        /// the limits init took (MW, MVar); stored, nothing a powerflow reads
        void set_limits(int sgen_id, real_type min_p_mw, real_type max_p_mw, real_type min_q_mvar, real_type max_q_mvar){
            _check_in_range(sgen_id, p_min_mw_, "set_limits");
            p_min_mw_(sgen_id) = min_p_mw;
            p_max_mw_(sgen_id) = max_p_mw;
            q_min_mvar_(sgen_id) = min_q_mvar;
            q_max_mvar_(sgen_id) = max_q_mvar;
        }

        // ---- can_join_slack / slack_weight / slack_status (see SlackParticipation; LSGrid validates the ids) ----
        void set_can_join_slack(int sgen_id, bool value, DualAlgoControl & solver_control){
            slack_.set_can_join(sgen_id, value, solver_control);
        }
        void set_slack_weight(int sgen_id, real_type weight, DualAlgoControl & solver_control){
            slack_.set_weight(sgen_id, weight, setpoint_change_tol_, solver_control, "LSGrid::set_sgen_slack_weight");
        }
        void set_slack_status(int sgen_id, SlackStatus status, DualAlgoControl & solver_control){
            slack_.set_status(sgen_id, status, solver_control, "LSGrid::set_sgen_slack_status");
        }
        bool get_can_join_slack(int sgen_id) const {return slack_.can_join(sgen_id);}
        real_type get_slack_weight(int sgen_id) const {return slack_.weight(sgen_id);}
        SlackStatus get_slack_status(int sgen_id) const {return slack_.status(sgen_id);}
        const SlackParticipation & get_slack_participation() const {return slack_;}

    protected:
        // generator convention: the setpoint is injected into the grid
        void _fillSbus(Eigen::Ref<CplxVect> Sbus, const SolverBusIdVect & id_grid_to_solver, bool /*ac*/) const override
        {
            _stamp_pq(Sbus, id_grid_to_solver, +1., "SGenContainer::fillSbus");
        }

        // the one-side checks plus the slack weights
        void _check_valid(int nb_bus,
                          int nb_sub,
                          const SubstationContainer & substations,
                          std::vector<int> & all_pos_topo_vect) const override
        {
            OneSideContainer_PQ::_check_valid(nb_bus, nb_sub, substations, all_pos_topo_vect);
            slack_.check_weights("static generator");
        }

    private:
        // physical properties
        RealVect p_min_mw_;
        RealVect p_max_mw_;
        RealVect q_min_mvar_;
        RealVect q_max_mvar_;
        // how the static generators take part in balancing the active power (never tagged a slack)
        SlackParticipation slack_;

        // input data

        //output data
};

inline  SGenInfo::SGenInfo(const SGenContainer & r_data_sgen, int my_id) noexcept:
OneSidePQInfo(r_data_sgen, my_id),
min_q_mvar(0.),
max_q_mvar(0.),
min_p_mw(0.),
max_p_mw(0.),
can_join_slack(false),
slack_weight(0.),
slack_status(SlackStatus::NO_SHARE)
{
    if((my_id >= 0) && (my_id < r_data_sgen.nb()))
    {
        min_q_mvar = r_data_sgen.q_min_mvar_(my_id);
        max_q_mvar = r_data_sgen.q_max_mvar_(my_id);
        min_p_mw = r_data_sgen.p_min_mw_(my_id);
        max_p_mw = r_data_sgen.p_max_mw_(my_id);
        can_join_slack = r_data_sgen.slack_.can_join(my_id);
        slack_weight = r_data_sgen.slack_.weight(my_id);
        slack_status = r_data_sgen.slack_.status(my_id);
    }
}


} // namespace ls2g

#endif  //SGEN_CONTAINER_H
