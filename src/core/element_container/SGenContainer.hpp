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
        // how it takes part in balancing the active power (see SlackParticipation)
        bool can_join_slack;
        real_type slack_weight;
        SlackStatus slack_status;
        // it takes a share of the active power balancing when connected (see GenInfo)
        bool is_slack;
        // where the last solve left it: SHARING if it took a share (see ResultStatus.hpp)
        SlackStatus res_slack_status;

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
SlackParticipation), like the generators: a connected one that can join takes its share of
the active power balancing in every algorithm that distributes it.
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
        /// it shares the active power balancing when connected (SlackParticipation::shares)
        bool is_slack(int sgen_id) const {return slack_.shares(sgen_id);}
        bool is_slack_held(int sgen_id) const {return slack_.is_held(sgen_id);}
        /// see GeneratorContainer::get_newton_slack_weight
        real_type get_newton_slack_weight(int sgen_id) const {return slack_.newton_weight(sgen_id);}
        /// the weight the pre-pass and the DistributedSlack loop share by (SlackParticipation::join_weight)
        real_type get_can_participate_slack_weight(int sgen_id) const {return slack_.join_weight(sgen_id);}
        /// its active range (MW), the bounds the pre-pass and the DistributedSlack loop share
        /// within: NaN where it is not finite (no bound on that side)
        real_type get_min_p(int sgen_id) const {
            const real_type res = p_min_mw_.coeff(sgen_id);
            return std::isfinite(res) ? res : std::numeric_limits<real_type>::quiet_NaN();
        }
        real_type get_max_p(int sgen_id) const {
            const real_type res = p_max_mw_.coeff(sgen_id);
            return std::isfinite(res) ? res : std::numeric_limits<real_type>::quiet_NaN();
        }
        /// hold it at the bound the pre-pass saturated it at (see SlackParticipation::hold)
        void hold_slack(int sgen_id, bool high, DualAlgoControl & solver_control){
            slack_.hold(sgen_id, high, solver_control);
        }
        /// release it if it is held and connected strictly inside its active range (see
        /// SlackParticipation::release_if_inside)
        bool release_slack_if_inside(int sgen_id, DualAlgoControl & solver_control){
            const bool connected = status_[sgen_id] && bus_id_(sgen_id).cast_int() != _deactivated_bus_id;
            return slack_.release_if_inside(sgen_id, connected, target_p_mw_(sgen_id),
                                            get_min_p(sgen_id), get_max_p(sgen_id), solver_control);
        }
        /// see GeneratorContainer::accumulate_slack_weights_solver
        void accumulate_slack_weights_solver(Eigen::Ref<RealVect> res, const SolverBusIdVect & id_grid_to_solver,
                                             const std::vector<bool> * sgen_off = nullptr,
                                             const SlackWeightOverride * over = nullptr) const {
            slack_.accumulate_raw(res, status_, bus_id_, id_grid_to_solver, sgen_off, over);
        }
        /// see GeneratorContainer::append_slot_bus_id
        void append_slot_bus_id(std::vector<int> & buses) const {slack_.append_slot_buses(buses, status_, bus_id_);}
        /// write the share of the balancing each participating static generator absorbed
        /// (generator convention)
        void set_p_slack(const Eigen::Ref<const RealVect> & node_mismatch,
                         const SolverBusIdVect & id_grid_to_solver,
                         const Eigen::Ref<const RealVect> & bus_raw_total,
                         const std::vector<bool> & sharing_bus){
            slack_.split(res_p_, +1., node_mismatch, bus_raw_total, status_, bus_id_, id_grid_to_solver,
                         "SGenContainer::set_p_slack", nullptr, &sharing_bus);
        }

        // ---- where the last solve left them, besides p and q (see ResultStatus.hpp) ----
        /// one SlackStatus per static generator
        Eigen::Ref<const IntVect> get_res_slack_status() const {return res_slack_status_;}
        /// fill res_slack_status (see SlackParticipation::fill_status), LSGrid::compute_results
        void compute_res_slack_status(const SolverBusIdVect & id_grid_to_solver,
                                      const std::vector<bool> & sharing_bus){
            slack_.fill_status(res_slack_status_, status_, bus_id_, id_grid_to_solver, sharing_bus);
        }
        /// see GeneratorContainer::override_res_slack_status
        void override_res_slack_status(const std::vector<int> & status){
            _override_int_result(res_slack_status_, status);
        }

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

        // the injection flags, plus the slot of its bus in the balancing when it can join
        void _on_deactivate(int sgen_id, DualAlgoControl & solver_control) override {
            OneSideContainer_PQ::_on_deactivate(sgen_id, solver_control);
            if(slack_.can_join(sgen_id)) solver_control.tell_slack_participate_changed();
        }
        void _on_reactivate(int sgen_id, DualAlgoControl & solver_control) override {
            OneSideContainer_PQ::_on_reactivate(sgen_id, solver_control);
            if(slack_.can_join(sgen_id)) solver_control.tell_slack_participate_changed();
        }
        void _on_change_bus(int sgen_id, GridModelBusId new_bus_id, DualAlgoControl & solver_control) override {
            OneSideContainer_PQ::_on_change_bus(sgen_id, new_bus_id, solver_control);
            if(slack_.can_join(sgen_id)) solver_control.tell_slack_participate_changed();
        }

        void _reset_extra_results() override {
            OneSideContainer_PQ::_reset_extra_results();
            _reset_int_result(res_slack_status_, nb(), static_cast<int>(SlackStatus::NO_SHARE));
        }

    private:
        // physical properties
        RealVect p_min_mw_;
        RealVect p_max_mw_;
        RealVect q_min_mvar_;
        RealVect q_max_mvar_;
        // how the static generators take part in balancing the active power (the old API's mark unused)
        SlackParticipation slack_;
        // results (not serialized, as res_p_ is not), see compute_res_slack_status
        IntVect res_slack_status_;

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
slack_status(SlackStatus::NO_SHARE),
is_slack(false),
res_slack_status(SlackStatus::NO_SHARE)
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
        is_slack = r_data_sgen.slack_.shares(my_id);
        if(my_id < r_data_sgen.res_slack_status_.size()){
            res_slack_status = static_cast<SlackStatus>(r_data_sgen.res_slack_status_(my_id));
        }
    }
}


} // namespace ls2g

#endif  //SGEN_CONTAINER_H
