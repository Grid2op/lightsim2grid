// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef STORAGE_CONTAINER_H
#define STORAGE_CONTAINER_H


#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"
#include "Eigen/SparseLU"

#include <limits>

#include "Utils.hpp"
#include "SlackParticipation.hpp"
#include "VoltageSourceContainer.hpp"

namespace ls2g {


class StorageContainer;
class LS2G_API StorageInfo : public OneSideContainer_PQ::OneSidePQInfo
{
    public:
        bool voltage_regulator_on;
        real_type target_vm_pu;
        real_type min_q_mvar;
        real_type max_q_mvar;
        // active power limits (MW, GENERATOR convention, NaN when the grid was never
        // given any) -- see StorageContainer::set_p_limits
        real_type min_p_mw;
        real_type max_p_mw;
        int regulated_bus_id;   // grid bus id whose voltage is regulated (== bus_id: local control, the only kind supported)
        // how it takes part in balancing the active power (see SlackParticipation)
        bool can_join_slack;
        real_type slack_weight;   // its raw weight, kept when can_join_slack is off
        SlackStatus slack_status; // AT_LOWER_BOUND / AT_UPPER_BOUND: held there; NO_SHARE otherwise
        // transitional (removed by step 4 of the slack refactor): see GenInfo
        bool is_slack;
        bool can_participate_slack;
        real_type can_participate_slack_weight;

        // where the last solve left it (results, see ResultStatus.hpp)
        VoltageControlStatus res_voltage_control_status;
        SlackStatus res_slack_status;

        inline StorageInfo(const StorageContainer & r_data_storage, int my_id) noexcept;
};


/**
This class is a container for all storage units (batteries) on the grid.

Storage units are modeled as PQ injections using the **load convention** (same as
in pandapower and grid2op): positive `target_p` means the unit is charging (power is
taken from the grid), negative `target_p` means the unit is discharging (power is
injected in the grid).

A storage unit can also **regulate the voltage of its own bus** (an IIDM battery
carrying a ``voltageRegulation`` extension, which OpenLoadFlow runs exactly like a
PV generator): it then holds `target_vm_pu` there and its reactive output is
solved for -- within `min_q_` / `max_q_` for the reactive-residual split -- instead
of being the `target_q_mvar` setpoint. The voltage side (regulating or not, the
setpoint, `set_vm`, the PV path, `set_q`) is VoltageSourceContainer's, shared with
the generators, converter stations and SVCs; what this leaf adds is the load
convention of its injection and of the reactive output written back to it. Only
LOCAL regulation is supported: a storage unit regulating another bus is refused
by `check_grid` (a remote controller would have to be enrolled in the
VoltageControl plan, which knows generators, SVCs and converter stations).

A storage unit can also **take part in the distributed slack**, like a generator
(OpenLoadFlow distributes the slack on batteries with the same rule): see
SlackParticipation. The share it absorbs is written back to its active result in
the load convention.

NOTE: PowSyBl / IIDM batteries use the opposite (generator) convention for their
`target_p` / `target_q` setpoints; the pypowsybl converter
(`init_from_pypowsybl`) negates them before feeding this container.

This is a dedicated container (rather than reusing :class:`LoadContainer`) so that
storage-specific behaviour can diverge from loads -- as the voltage regulation does.
**/
class LS2G_API StorageContainer final: public VoltageSourceContainer<StorageContainer>, public IteratorAdder<StorageContainer, StorageInfo>
{
    friend class StorageInfo;
    friend class VoltageSourceContainer<StorageContainer>;

    public:
        using DataInfo = StorageInfo;

    // regular implementation
    public:
        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)
        using StateRes = std::tuple<
           OneSideContainer_PQ::StateRes,  // state of the base class
           std::vector<bool>,              // voltage_regulator_on_
           std::vector<real_type>,         // target_vm_pu_
           std::vector<real_type>,         // min_q_
           std::vector<real_type>,         // max_q_
           std::vector<int>,               // regulated_bus_id_ (== own bus)
           std::vector<bool>,              // the slack tag (see SlackParticipation)
           std::vector<real_type>,         // slack_weight
           std::vector<real_type>,         // p_min_mw_ (appended, optional: empty if unset)
           std::vector<real_type>,         // p_max_mw_ (appended, optional: empty if unset)
           std::vector<bool>,              // can_join_slack
           std::vector<int>                // slack_status (a SlackStatus: held at a bound, or not)
           > ;
        enum StateResIdx {
            OSC_PQ_STATE = 0,
            VREG_ON,
            TARGET_VM_PU,
            MIN_Q,
            MAX_Q,
            REGULATED_BUS_ID,
            SLACK_TAG,
            SLACK_WEIGHT,
            P_MIN_MW,
            P_MAX_MW,
            CAN_JOIN_SLACK,
            SLACK_STATUS,
            NB_ELEM
        };
        static_assert(std::tuple_size<StateRes>::value == StateResIdx::NB_ELEM,
                      "StorageContainer::StateRes and StateResIdx do not match");

        StorageContainer() noexcept = default;
        ~StorageContainer() noexcept override = default;

        // pickle (python)
        StorageContainer::StateRes get_state() const;
        void set_state(StorageContainer::StateRes & my_state);

        // fast binary serialization (additive alternative to pickle, see BinaryArchive.hpp)
        void save_binary(const std::string & path, bool atomic = true) const;
        static StorageContainer load_binary(const std::string & path);
        static const char * binary_type_tag() { return "StorageContainer"; }  // written into / checked against the binary file header

        /// plain PQ storage units (no voltage regulation), the historical entry point
        void init(const Eigen::Ref<const RealVect> & storage_p_mw,
                  const Eigen::Ref<const RealVect> & storage_q_mvar,
                  const Eigen::Ref<const Eigen::VectorXi> & storage_bus_id
                  );

        /// same, plus the voltage side: which units regulate their bus, at what
        /// magnitude (pu), and their reactive range (MVAr, generator convention:
        /// `min_q <= max_q`, what the unit can inject) used to split the bus'
        /// reactive residual between the machines holding it
        void init_full(const Eigen::Ref<const RealVect> & storage_p_mw,
                       const Eigen::Ref<const RealVect> & storage_q_mvar,
                       const std::vector<bool> & voltage_regulator_on,
                       const Eigen::Ref<const RealVect> & storage_target_vm_pu,
                       const Eigen::Ref<const RealVect> & storage_min_q,
                       const Eigen::Ref<const RealVect> & storage_max_q,
                       const Eigen::Ref<const Eigen::VectorXi> & storage_bus_id
                       );

        real_type get_min_q(int storage_id) const {return min_q_.coeff(storage_id);}
        real_type get_max_q(int storage_id) const {return max_q_.coeff(storage_id);}

        /// voltage regulation (of its own bus) on / off, see VoltageSourceContainer::_set_voltage_regulator_on.
        /// Switching it on needs a finite reactive range and target: `init` fills them with
        /// "never read" values (an unbounded range), which a bus shared with another
        /// controller would turn into inf / inf in its sharing.
        void set_voltage_regulator_on(int storage_id, bool on, DualAlgoControl & solver_control){
            _check_in_range(storage_id, min_q_, "set_voltage_regulator_on");
            if(on && (!std::isfinite(min_q_(storage_id)) || !std::isfinite(max_q_(storage_id)) ||
                      !std::isfinite(target_vm_pu_(storage_id)))){
                std::ostringstream exc_;
                exc_ << "StorageContainer::set_voltage_regulator_on: storage unit " << storage_id
                     << " has no finite reactive range or voltage target (built with init?). "
                     << "Set them first (set_storage_q_limits, change_v_storage).";
                throw std::runtime_error(exc_.str());
            }
            _set_voltage_regulator_on(storage_id, on, solver_control);
        }
        /// reactive limits (MVAr, generator convention), see VoltageSourceContainer::_set_q_limits_impl
        void set_q_limits(int storage_id, real_type min_q, real_type max_q, DualAlgoControl & solver_control){
            _set_q_limits_impl(min_q_, max_q_, storage_id, min_q, max_q, solver_control, "StorageContainer::set_q_limits");
        }

        /**
         * Active power limits (MW, **generator convention**: `min_p <= max_p`, what the
         * unit can INJECT -- the same convention as `min_q_` / `max_q_` above and as an
         * IIDM battery's own `min_p` / `max_p`, and the opposite of the `target_p_mw`
         * this container stores). OPTIONAL, exactly like a generator's
         * (GeneratorContainer::set_p_limits): nothing in the powerflow reads them, and a
         * grid that was never given any simply has none -- the two vectors stay empty
         * and `get_min_p` / `get_max_p` answer NaN.
         *
         * They matter for the same reason: a storage unit can take part in the
         * distributed slack, which is solved INSIDE the Newton system with fixed
         * participation factors and no notion of a limit, so its converged active power
         * is `target + its share of the imbalance` and can land anywhere. See
         * batch_algorithm/GenPCheck.hpp.
         *
         * Pass two empty vectors to drop them again.
         */
        void set_p_limits(const Eigen::Ref<const RealVect> & p_min_mw,
                          const Eigen::Ref<const RealVect> & p_max_mw){
            if((p_min_mw.size() == 0) && (p_max_mw.size() == 0)){
                p_min_mw_ = RealVect();
                p_max_mw_ = RealVect();
                return;
            }
            check_size(p_min_mw, nb(), "StorageContainer::set_p_limits (p_min_mw)");
            check_size(p_max_mw, nb(), "StorageContainer::set_p_limits (p_max_mw)");
            p_min_mw_ = p_min_mw;
            p_max_mw_ = p_max_mw;
        }
        Eigen::Ref<const RealVect> get_p_min_mw() const {return p_min_mw_;}
        Eigen::Ref<const RealVect> get_p_max_mw() const {return p_max_mw_;}
        /// NaN where no limit was given -- for the whole grid (never set) or for that one
        /// unit (a NaN in the vector handed to set_p_limits)
        real_type get_min_p(int storage_id) const {
            return p_min_mw_.size() > 0 ? p_min_mw_.coeff(storage_id)
                                        : std::numeric_limits<real_type>::quiet_NaN();
        }
        real_type get_max_p(int storage_id) const {
            return p_max_mw_.size() > 0 ? p_max_mw_.coeff(storage_id)
                                        : std::numeric_limits<real_type>::quiet_NaN();
        }

        /// the reactive output (MVAr, GENERATOR convention, what the split hands every
        /// machine) of a regulating unit, stored in this container's load convention.
        /// Hides VoltageSourceContainer's, which LSGrid reaches statically.
        void set_voltage_control_q(int storage_id, real_type q_mvar) {res_q_(storage_id) = -q_mvar;}

        // ---- distributed slack (see SlackParticipation; LSGrid validates the ids) ----
        void add_slackbus(int storage_id, real_type weight, DualAlgoControl & solver_control){
            slack_.add(storage_id, weight, setpoint_change_tol_, solver_control, "StorageContainer::add_slackbus");
        }
        void remove_slackbus(int storage_id, DualAlgoControl & solver_control){
            slack_.remove(storage_id, solver_control);
        }
        /// add, per bus, the active power (MW, generator convention: what they discharge) the
        /// connected storage units produce -- see GeneratorContainer::slack_p_per_bus
        void slack_p_per_bus(std::vector<real_type> & res) const {
            for(int storage_id = 0; storage_id < nb(); ++storage_id){
                if(status_[storage_id]) res[bus_id_(storage_id).cast_int()] -= target_p_mw_(storage_id);
            }
        }
        /// put every connected storage unit of `bus` discharging in the slack, weighted by its
        /// share of `p_per_bus` (see GeneratorContainer::assign_slack_bus); returns the id of the
        /// connected one discharging the most (-1 if none is connected there)
        int assign_slack_bus(int bus, const std::vector<real_type> & p_per_bus, DualAlgoControl & solver_control){
            int res_id = -1;
            real_type max_p = -1.;
            for(int storage_id = 0; storage_id < nb(); ++storage_id){
                if(!status_[storage_id] || bus_id_(storage_id).cast_int() != bus) continue;
                const real_type p_mw = -target_p_mw_(storage_id);
                if(p_mw > 0.) add_slackbus(storage_id, p_mw / p_per_bus[bus], solver_control);
                if(p_mw > max_p || res_id == -1){
                    res_id = storage_id;
                    max_p = p_mw;
                }
            }
            return res_id;
        }
        /// hold it at the bound the redistribution saturated it at (see SlackParticipation::hold)
        void hold_slack(int storage_id, bool high, DualAlgoControl & solver_control){
            slack_.hold(storage_id, high, solver_control);
        }
        /// release it if it is held and connected strictly inside its active range (see
        /// SlackParticipation::release_if_inside); the limits are in generator convention, the target is not
        bool release_slack_if_inside(int storage_id, DualAlgoControl & solver_control){
            const bool connected = status_[storage_id] && bus_id_(storage_id).cast_int() != _deactivated_bus_id;
            return slack_.release_if_inside(storage_id, connected, -target_p_mw_(storage_id),
                                            get_min_p(storage_id), get_max_p(storage_id), solver_control);
        }
        void remove_all_slackbus(){ slack_.remove_all(); }
        /// untag every storage unit, each keeping whether it can join and its weight (see SlackParticipation::untag_all)
        void untag_all_slackbus(){ slack_.untag_all(); }
        bool is_slack(int storage_id) const {return slack_.is_slack(storage_id);}
        /// the unit's raw slack weight (see SlackParticipation), kept when it cannot join
        real_type get_slack_weight(int storage_id) const {return slack_.weight(storage_id);}
        /// see GeneratorContainer::get_newton_slack_weight
        real_type get_newton_slack_weight(int storage_id) const {return slack_.is_slack(storage_id) ? slack_.weight(storage_id) : 0.;}
        /// see SlackParticipation::set_can_participate (LSGrid::set_storage_can_participate_slack)
        void set_can_participate_slack(const std::vector<bool> & flags, const Eigen::Ref<const RealVect> & weights,
                                       DualAlgoControl & solver_control){
            slack_.set_can_participate(flags, weights, solver_control, "StorageContainer::set_can_participate_slack");
        }
        bool get_can_participate_slack(int storage_id) const {return slack_.join_weight(storage_id) > 0.;}
        real_type get_can_participate_slack_weight(int storage_id) const {return slack_.join_weight(storage_id);}
        bool get_can_join_slack(int storage_id) const {return slack_.can_join(storage_id);}
        SlackStatus get_slack_status(int storage_id) const {return slack_.status(storage_id);}
        bool is_slack_held(int storage_id) const {return slack_.is_held(storage_id);}

        // ---- can_join_slack / slack_weight / slack_status (see SlackParticipation; LSGrid validates the ids) ----
        void set_can_join_slack(int storage_id, bool value, DualAlgoControl & solver_control){
            slack_.set_can_join(storage_id, value, solver_control);
        }
        void set_slack_weight(int storage_id, real_type weight, DualAlgoControl & solver_control){
            slack_.set_weight(storage_id, weight, setpoint_change_tol_, solver_control, "LSGrid::set_storage_slack_weight");
        }
        void set_slack_status(int storage_id, SlackStatus status, DualAlgoControl & solver_control){
            slack_.set_status(storage_id, status, solver_control, "LSGrid::set_storage_slack_status");
        }
        const SlackParticipation & get_slack_participation() const {return slack_;}
        /// the slack tag alone (GridDelta::apply; see SlackParticipation::set_tag)
        void set_slack_tag(int storage_id, bool tag, DualAlgoControl & solver_control){
            slack_.set_tag(storage_id, tag, solver_control);
        }
        /// add every participating unit's raw weight to its solver bus (`storage_off`,
        /// when non-null, is a nb()-sized mask of units to leave out on top: a batch row
        /// whose slack pre-pass saturated them, see LSGrid::get_slack_weights_solver_without;
        /// `over`, nullable, the weights a row gives some units instead of theirs)
        void accumulate_slack_weights_solver(Eigen::Ref<RealVect> res, const SolverBusIdVect & id_grid_to_solver,
                                             const std::vector<bool> * storage_off = nullptr,
                                             bool can_participate = false,
                                             const SlackWeightOverride * over = nullptr) const {
            slack_.accumulate_raw(res, status_, bus_id_, id_grid_to_solver, storage_off, _element_name(),
                                  can_participate, over);
        }
        void append_slack_bus_id(std::vector<int> & buses) const {slack_.append_slack_buses(buses, bus_id_);}
        void slack_summary(bool & any_flagged, bool & any_connected) const {slack_.summary(status_, any_flagged, any_connected);}
        /// write the share of the slack each participating unit absorbed (load convention)
        void set_p_slack(const Eigen::Ref<const RealVect> & node_mismatch,
                         const SolverBusIdVect & id_grid_to_solver,
                         const Eigen::Ref<const RealVect> & bus_raw_total,
                         bool can_participate = false){
            slack_.split(res_p_, -1., node_mismatch, bus_raw_total, status_, bus_id_, id_grid_to_solver,
                         "StorageContainer::set_p_slack", can_participate);
        }

        // ---- where the last solve left them, besides p, q and v (see ResultStatus.hpp) ----
        /// one entry per storage unit: a SlackStatus, stored as an int
        Eigen::Ref<const IntVect> get_res_slack_status() const {return res_slack_status_;}
        /// fill res_slack_status (see SlackParticipation::fill_status), LSGrid::compute_results
        void compute_res_slack_status(const SolverBusIdVect & id_grid_to_solver,
                                      const std::vector<bool> & sharing_bus,
                                      bool can_participate){
            slack_.fill_status(res_slack_status_, status_, bus_id_, id_grid_to_solver, sharing_bus, can_participate);
        }
        /// what the outer loops left each storage unit in, over compute_res_slack_status's
        /// reading: one SlackStatus per unit, a negative entry where that reading stays
        void override_res_slack_status(const std::vector<int> & status){
            _override_int_result(res_slack_status_, status);
        }

    protected:
        // ---- what VoltageSourceContainer asks of its leaf -------------------------
        static real_type _vm_scale(real_type target_vm, real_type current_vm) { return (1.0 / current_vm) * target_vm; }
        static const char * _element_name() { return "storage"; }
        bool _treated_as_off(int /*storage_id*/) const { return false; }
        bool _set_vm_skips(int /*storage_id*/) const { return false; }
        static constexpr bool set_vm_throws_on_unresolved = true;

        // load convention: the active setpoint is drawn from the grid; the reactive
        // one too, unless the unit regulates its bus (its Q is then solved for)
        void _fillSbus(Eigen::Ref<CplxVect> Sbus, const SolverBusIdVect & id_grid_to_solver, bool /*ac*/) const override;

        // the voltage-source checks, plus "local regulation only" and the slack weights
        void _check_valid(int nb_bus,
                          int nb_sub,
                          const SubstationContainer & substations,
                          std::vector<int> & all_pos_topo_vect) const override;

        // the voltage-source flags plus the slack role
        void _on_deactivate(int storage_id, DualAlgoControl & solver_control) override final;
        void _on_reactivate(int storage_id, DualAlgoControl & solver_control) override final;
        void _on_change_bus(int storage_id, GridModelBusId new_bus_id, DualAlgoControl & solver_control) override final;

    protected:
        bool _in_topo_vect() const override { return true; }

        void _reset_extra_results() override {
            VoltageSourceContainer<StorageContainer>::_reset_extra_results();
            _reset_int_result(res_slack_status_, nb(), static_cast<int>(SlackStatus::NO_SHARE));
        }

    private:
        // reactive range (MVAr, generator convention), read by the reactive-residual split
        RealVect min_q_;
        RealVect max_q_;

        // active range (MW, generator convention), OPTIONAL: empty when unset, see set_p_limits
        RealVect p_min_mw_;
        RealVect p_max_mw_;

        // distributed slack participation
        SlackParticipation slack_;

        // results (not serialized, as res_p_ is not), see compute_res_slack_status
        IntVect res_slack_status_;
};

inline StorageInfo::StorageInfo(const StorageContainer & r_data_storage, int my_id) noexcept:
        OneSidePQInfo(r_data_storage, my_id),
        voltage_regulator_on(false),
        target_vm_pu(0.),
        min_q_mvar(0.),
        max_q_mvar(0.),
        min_p_mw(std::numeric_limits<real_type>::quiet_NaN()),
        max_p_mw(std::numeric_limits<real_type>::quiet_NaN()),
        regulated_bus_id(-1),
        can_join_slack(false),
        slack_weight(0.),
        slack_status(SlackStatus::NO_SHARE),
        is_slack(false),
        can_participate_slack(false),
        can_participate_slack_weight(0.),
        res_voltage_control_status(VoltageControlStatus::NOT_REGULATING),
        res_slack_status(SlackStatus::NO_SHARE)
{
    if((my_id >= 0) && (my_id < r_data_storage.nb()))
    {
        voltage_regulator_on = r_data_storage.voltage_regulator_on_[my_id];
        target_vm_pu = r_data_storage.target_vm_pu_.coeff(my_id);
        min_q_mvar = r_data_storage.min_q_.coeff(my_id);
        max_q_mvar = r_data_storage.max_q_.coeff(my_id);
        min_p_mw = r_data_storage.get_min_p(my_id);
        max_p_mw = r_data_storage.get_max_p(my_id);
        regulated_bus_id = r_data_storage.regulated_bus_id_(my_id);
        can_join_slack = r_data_storage.slack_.can_join(my_id);
        slack_weight = r_data_storage.slack_.weight(my_id);
        slack_status = r_data_storage.slack_.status(my_id);
        is_slack = r_data_storage.slack_.is_slack(my_id);
        can_participate_slack = r_data_storage.get_can_participate_slack(my_id);
        can_participate_slack_weight = r_data_storage.get_can_participate_slack_weight(my_id);
        res_voltage_control_status = r_data_storage._res_voltage_control_status_of(my_id);
        if(my_id < r_data_storage.res_slack_status_.size())
            res_slack_status = static_cast<SlackStatus>(r_data_storage.res_slack_status_(my_id));
    }
}


} // namespace ls2g

#endif  //STORAGE_CONTAINER_H
