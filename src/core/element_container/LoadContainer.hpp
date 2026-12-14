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
        // how it takes part in balancing the active power (see SlackParticipation)
        bool can_join_slack;
        real_type slack_weight;
        SlackStatus slack_status;
        // it takes a share of the active power balancing when connected (see GenInfo)
        bool is_slack;
        // where the last solve left it: SHARING if it took a share (see ResultStatus.hpp)
        SlackStatus res_slack_status;

        inline LoadInfo(const LoadContainer & r_data_load, int my_id) noexcept;
};


/**
This class is a container for all loads on the grid.

The convention used for the generator is the same as in pandapower:
https://pandapower.readthedocs.io/en/latest/elements/load.html

and for modeling of the Ybus matrix:
https://pandapower.readthedocs.io/en/latest/elements/load.html#electric-model

A load carries `can_join_slack`, a `slack_weight` and a `slack_status` (see
SlackParticipation), like the generators and the storage units: a connected load that can join
takes its share of the active power balancing in every algorithm that distributes it, in load
convention (its consumption goes down when the grid lacks power).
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
        /// it shares the active power balancing when connected (SlackParticipation::shares)
        bool is_slack(int load_id) const {return slack_.shares(load_id);}
        bool is_slack_held(int load_id) const {return slack_.is_held(load_id);}
        /// see GeneratorContainer::get_newton_slack_weight
        real_type get_newton_slack_weight(int load_id) const {return slack_.newton_weight(load_id);}
        /// the weight the pre-pass and the DistributedSlack loop share by (SlackParticipation::join_weight)
        real_type get_can_participate_slack_weight(int load_id) const {return slack_.join_weight(load_id);}
        /// A load has no active range: NaN, no bound. As an injection (generator convention)
        /// its only bound is 0 MW, the sign rule of the pre-pass and of the DistributedSlack loop
        /// (slack_redistribution::prebalance_active_power): a load sheds down to 0 and no further.
        real_type get_min_p(int /*load_id*/) const {return std::numeric_limits<real_type>::quiet_NaN();}
        real_type get_max_p(int /*load_id*/) const {return std::numeric_limits<real_type>::quiet_NaN();}
        /// hold it at the bound the pre-pass saturated it at (see SlackParticipation::hold), the
        /// bound in generator convention as the pre-pass works in: a load shed to 0 MW is held at
        /// its upper one
        void hold_slack(int load_id, bool high, DualAlgoControl & solver_control){
            slack_.hold(load_id, high, solver_control);
        }
        /// release it if it is held and connected off 0 MW (see SlackParticipation::release_if_inside)
        bool release_slack_if_inside(int load_id, DualAlgoControl & solver_control){
            const bool connected = status_[load_id] && bus_id_(load_id).cast_int() != _deactivated_bus_id;
            return slack_.release_if_inside(load_id, connected, -target_p_mw_(load_id),
                                            get_min_p(load_id), get_max_p(load_id), solver_control);
        }
        /// see GeneratorContainer::accumulate_slack_weights_solver
        void accumulate_slack_weights_solver(Eigen::Ref<RealVect> res, const SolverBusIdVect & id_grid_to_solver,
                                             const std::vector<bool> * load_off = nullptr,
                                             const SlackWeightOverride * over = nullptr) const {
            slack_.accumulate_raw(res, status_, bus_id_, id_grid_to_solver, load_off, over);
        }
        /// see GeneratorContainer::append_slot_bus_id
        void append_slot_bus_id(std::vector<int> & buses) const {slack_.append_slot_buses(buses, status_, bus_id_);}
        /// write the share of the balancing each participating load absorbed (load convention)
        void set_p_slack(const Eigen::Ref<const RealVect> & node_mismatch,
                         const SolverBusIdVect & id_grid_to_solver,
                         const Eigen::Ref<const RealVect> & bus_raw_total,
                         const std::vector<bool> & sharing_bus){
            slack_.split(res_p_, -1., node_mismatch, bus_raw_total, status_, bus_id_, id_grid_to_solver,
                         "LoadContainer::set_p_slack", nullptr, &sharing_bus);
        }

        // ---- where the last solve left them, besides p and q (see ResultStatus.hpp) ----
        /// one SlackStatus per load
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

        // the injection flags, plus the slot of its bus in the balancing when it can join
        void _on_deactivate(int load_id, DualAlgoControl & solver_control) override {
            OneSideContainer_PQ::_on_deactivate(load_id, solver_control);
            if(slack_.can_join(load_id)) solver_control.tell_slack_participate_changed();
        }
        void _on_reactivate(int load_id, DualAlgoControl & solver_control) override {
            OneSideContainer_PQ::_on_reactivate(load_id, solver_control);
            if(slack_.can_join(load_id)) solver_control.tell_slack_participate_changed();
        }
        void _on_change_bus(int load_id, GridModelBusId new_bus_id, DualAlgoControl & solver_control) override {
            OneSideContainer_PQ::_on_change_bus(load_id, new_bus_id, solver_control);
            if(slack_.can_join(load_id)) solver_control.tell_slack_participate_changed();
        }

        void _reset_extra_results() override {
            OneSideContainer_PQ::_reset_extra_results();
            _reset_int_result(res_slack_status_, nb(), static_cast<int>(SlackStatus::NO_SHARE));
        }

    private:
        // how the loads take part in balancing the active power (the old API's mark unused)
        SlackParticipation slack_;
        // results (not serialized, as res_p_ is not), see compute_res_slack_status
        IntVect res_slack_status_;
};

inline LoadInfo::LoadInfo(const LoadContainer & r_data_load, int my_id) noexcept:
        OneSidePQInfo(r_data_load, my_id),
        can_join_slack(false),
        slack_weight(0.),
        slack_status(SlackStatus::NO_SHARE),
        is_slack(false),
        res_slack_status(SlackStatus::NO_SHARE)
{
    if((my_id >= 0) && (my_id < r_data_load.nb()))
    {
        can_join_slack = r_data_load.slack_.can_join(my_id);
        slack_weight = r_data_load.slack_.weight(my_id);
        slack_status = r_data_load.slack_.status(my_id);
        is_slack = r_data_load.slack_.shares(my_id);
        if(my_id < r_data_load.res_slack_status_.size()){
            res_slack_status = static_cast<SlackStatus>(r_data_load.res_slack_status_(my_id));
        }
    }
}


} // namespace ls2g

#endif  //LOAD_CONTAINER_H
