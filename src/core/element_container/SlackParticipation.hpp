// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2op platform.

#ifndef LS2G_SLACK_PARTICIPATION_H
#define LS2G_SLACK_PARTICIPATION_H

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Eigen/Core"

#include "BaseConstants.hpp"
#include "ResultStatus.hpp"
#include "SlackRedistribution.hpp"
#include "TaggedIdVec.hpp"
#include "Utils.hpp"

// feature test for code built against this header (eg gpusim2grid): the per-element
// "can participate in the slack" weight (SlackParticipation::set_can_participate)
#define LS2G_HAS_CAN_PARTICIPATE_SLACK 1
// ... every unit that can take a share of the active imbalance carries `can_join_slack`, a
// `slack_weight` and a `slack_status` (see SlackParticipation); the overshoot
// (LS2G_HAS_CAN_PARTICIPATE_SLACK_OVERSHOOT) is gone
#define LS2G_HAS_CAN_JOIN_SLACK 1

namespace ls2g {

/**
 * Raw slack weights standing for the elements' own, for ONE state the caller solves (a
 * batch row giving units weights of their own, see ScenarioSweep::set_gen_slack_weights):
 * the element `el_id` takes `row[col_of_el[el_id]]` where that column exists and holds a
 * number, its own weight where it does not (no column, or a NaN cell). A positive value
 * makes a connected element a participant, flagged or not; 0 takes it out. Reads only:
 * `col_of_el` (one entry per element, -1 for none) and `row` belong to the caller.
 */
struct SlackWeightOverride
{
    const std::vector<int> * col_of_el = nullptr;
    const real_type * row = nullptr;

    /// whether `el_id` has a weight of its own here
    bool has(int el_id) const {
        if(col_of_el == nullptr || row == nullptr) return false;
        const int col = (*col_of_el)[static_cast<std::size_t>(el_id)];
        return col >= 0 && !std::isnan(row[col]);
    }
    /// that weight (only meaningful where `has`)
    real_type of(int el_id) const { return row[(*col_of_el)[static_cast<std::size_t>(el_id)]]; }
};

/**
 * How the units of ONE container take part in balancing the active power: generators,
 * storage units, loads and static generators each hold one
 * (docs/dev_notes/slack_handling_refactor.md, "The model").
 *
 * What the caller says of each unit, and nothing a solve changes:
 *
 *   - `can_join_slack`: this unit's `slack_weight` may be non-zero. Structural: written by the
 *     caller only (a loader, the user). No solve, outer loop, redistribution or setter of
 *     another quantity changes it.
 *   - `slack_weight`: its raw weight, finite and >= 0, on the same scale for every family
 *     (LSGrid adds them up per bus). Kept when `can_join_slack` is switched off, so that
 *     switching it back loses nothing.
 *   - `slack_status`: AT_LOWER_BOUND / AT_UPPER_BOUND for a unit HELD at that bound of its
 *     active range -- one the bake found OpenLoadFlow capped there, or one the redistribution
 *     pre-pass saturated (LSGrid::redistribute_active_power). A held unit takes no share in
 *     the Newton (its weight counts as 0 there: a value, not a change of who can join); the
 *     pre-pass still counts it, within its limits, so it can move away from that bound and
 *     never across it, nor across 0 MW. It is released when its target is moved strictly inside
 *     its active range and off 0 MW (`release_if_inside`, from LSGrid::change_p_gen and the
 *     reconnections). The other
 *     two values (NO_SHARE, SHARING) both mean "not held", so that a solve's
 *     `res_slack_status` can be fed back as it is.
 *
 * Transitional, until step 2b of the refactor gives the grid an `angle_ref_bus`: the SLACK TAG
 * of a generator or storage unit (`add` / `remove`, LSGrid::add_gen_slackbus). Its bus is a
 * slack bus -- the first one holds the angle reference, and NRSing_* fixes the phasor of every
 * one -- and the Newton shares the imbalance on the tagged units only (`is_slack`). The units
 * that can join without the tag take part in the redistribution pre-pass and in the
 * DistributedSlack outer loop, not in the Newton's own share. Loads and static generators are
 * never tagged: they join the Newton's share with step 2b.
 *
 * It holds data and rules only: the element status, bus and result vectors stay the
 * container's, and are passed in. The rule for who takes part lives here once, so that the
 * weights a solve used and the split of its result can never disagree, and neither can two
 * families.
 */
class SlackParticipation
{
    public:
        void reset(std::size_t nb_el){
            tag_.assign(nb_el, false);
            can_join_.assign(nb_el, false);
            weight_.assign(nb_el, 0.);
            status_.assign(nb_el, static_cast<int>(SlackStatus::NO_SHARE));
        }
        [[nodiscard]] std::size_t nb() const {return can_join_.size();}

        // ------------------------------------------------------------------------------
        // what the caller says of each unit
        // ------------------------------------------------------------------------------
        [[nodiscard]] bool can_join(int el_id) const {return can_join_[el_id];}
        [[nodiscard]] real_type weight(int el_id) const {return weight_[el_id];}
        [[nodiscard]] SlackStatus status(int el_id) const {return static_cast<SlackStatus>(status_[el_id]);}
        [[nodiscard]] bool is_held(int el_id) const {return holds(status(el_id));}
        /// the weight the pre-pass and the DistributedSlack loop share by: its weight if it can
        /// join, 0 otherwise (held or not: they move a held unit within its limits)
        [[nodiscard]] real_type join_weight(int el_id) const {return can_join_[el_id] ? weight_[el_id] : 0.;}
        [[nodiscard]] const std::vector<bool> & can_join_flags() const {return can_join_;}
        [[nodiscard]] const std::vector<real_type> & weights() const {return weight_;}
        [[nodiscard]] const std::vector<int> & statuses() const {return status_;}

        /// does `status` hold a unit at a bound?
        static bool holds(SlackStatus status){
            return status == SlackStatus::AT_LOWER_BOUND || status == SlackStatus::AT_UPPER_BOUND;
        }

        /**
         * Whether `el_id` can join. A change raises `tell_slack_participate_changed`: for a
         * tagged unit it is a change of who shares in the Newton, and the DistributedSlack loop
         * reserves the buses of every unit that can join.
         */
        void set_can_join(int el_id, bool value, DualAlgoControl & solver_control){
            if(can_join_[el_id] == value) return;
            can_join_[el_id] = value;
            solver_control.tell_slack_participate_changed();
            if(has_weight(el_id)) solver_control.tell_slack_weight_changed();
        }
        /// its raw weight, finite and >= 0 (a value: `tell_slack_weight_changed`)
        void set_weight(int el_id, real_type weight, real_type change_tol,
                        DualAlgoControl & solver_control, const char * fun_name){
            check_weight(weight, fun_name);
            if(!BaseConstants::setpoint_differs(weight_[el_id], weight, change_tol)) return;
            weight_[el_id] = weight;
            solver_control.tell_slack_weight_changed();
        }
        /**
         * Hold `el_id` at a bound (AT_LOWER_BOUND / AT_UPPER_BOUND) or release it (NO_SHARE or
         * SHARING). Holding or releasing a tagged unit changes the slack buses (a held one does
         * not make its bus one, see `append_slack_buses`): `tell_slack_participate_changed`;
         * any unit's weight in the Newton goes to 0 or back: `tell_slack_weight_changed`.
         */
        void set_status(int el_id, SlackStatus value, DualAlgoControl & solver_control, const char * fun_name){
            check_status(value, fun_name);
            const SlackStatus stored = holds(value) ? value : SlackStatus::NO_SHARE;
            const bool was_held = is_held(el_id);
            status_[el_id] = static_cast<int>(stored);
            if(was_held == holds(stored)) return;
            if(tag_[el_id] && can_join_[el_id]) solver_control.tell_slack_participate_changed();
            solver_control.tell_slack_weight_changed();
        }
        /// hold a unit the redistribution saturated, at its upper bound (`high`) or its lower one
        void hold(int el_id, bool high, DualAlgoControl & solver_control){
            set_status(el_id, high ? SlackStatus::AT_UPPER_BOUND : SlackStatus::AT_LOWER_BOUND, solver_control,
                       "SlackParticipation::hold");
        }
        /**
         * Release a held unit whose target the caller moved strictly inside its active range:
         * `connected` (the container's status, on a bus) and its injection (MW, generator
         * convention) inside [min_p, max_p] (NaN: no limit on that side) and off 0 MW, by more
         * than the pre-pass tolerance. A unit ON a bound stays held: that is where the pre-pass
         * leaves a saturated one, and 0 MW is one of them, since the pre-pass never lets a unit
         * cross it (the sign rule, see SlackRedistribution.hpp). Returns whether it was released.
         */
        bool release_if_inside(int el_id, bool connected, real_type injection_mw,
                               real_type min_p_mw, real_type max_p_mw,
                               DualAlgoControl & solver_control){
            if(!is_held(el_id) || !connected) return false;
            const real_type eps = slack_redistribution::default_eps_mw;
            if(std::isfinite(max_p_mw) && injection_mw >= max_p_mw - eps) return false;
            if(std::isfinite(min_p_mw) && injection_mw <= min_p_mw + eps) return false;
            if(std::abs(injection_mw) <= eps) return false;
            set_status(el_id, SlackStatus::NO_SHARE, solver_control, "SlackParticipation::release_if_inside");
            return true;
        }

        // ------------------------------------------------------------------------------
        // the slack tag (transitional, see the class comment)
        // ------------------------------------------------------------------------------
        [[nodiscard]] bool has_tag(int el_id) const {return tag_[el_id];}
        [[nodiscard]] const std::vector<bool> & tags() const {return tag_;}
        /// in the Newton's share: tagged, can join, not held (whether its weight is non-zero is
        /// `has_weight`'s)
        [[nodiscard]] bool is_slack(int el_id) const {return tag_[el_id] && can_join_[el_id] && !is_held(el_id);}
        /// the tag alone, as a saved state or a GridDelta has it
        void set_tag(int el_id, bool value, DualAlgoControl & solver_control){
            if(tag_[el_id] == value) return;
            tag_[el_id] = value;
            solver_control.tell_slack_participate_changed();
            if(has_weight(el_id)) solver_control.tell_slack_weight_changed();
        }

        /**
         * LSGrid::add_gen_slackbus: tag `el_id`, let it join with the given (> 0) weight, and
         * release it if it was held.
         *
         * Why `tell_slack_participate_changed()`: the pv/pq split hands the slack buses apart
         * (VoltageControlPlan::build_pv_pq), so a bus becoming one or ceasing to be moves the
         * split. Measured, not assumed: see the `[pv_pq]` cases in test_cache_reuse.cpp.
         */
        void add(int el_id, real_type weight, real_type change_tol, DualAlgoControl & solver_control, const char * fun_name){
            if(!(weight > 0.) || !std::isfinite(weight)){
                std::ostringstream exc_;
                exc_ << fun_name << " Cannot assign a non positive (<=0) or non finite weight to the slack bus.";
                throw std::runtime_error(exc_.str());
            }
            if(!is_slack(el_id)){ solver_control.tell_slack_participate_changed(); }
            tag_[el_id] = true;
            can_join_[el_id] = true;
            status_[el_id] = static_cast<int>(SlackStatus::NO_SHARE);
            if(BaseConstants::setpoint_differs(weight_[el_id], weight, change_tol)){
                solver_control.tell_slack_weight_changed();
                weight_[el_id] = weight;
            }
        }
        /// LSGrid::remove_gen_slackbus: untag `el_id`, it can no longer join, its weight is 0
        void remove(int el_id, DualAlgoControl & solver_control){
            if(tag_[el_id] || can_join_[el_id]){ solver_control.tell_slack_participate_changed(); }
            if(std::abs(weight_[el_id]) > BaseConstants::_tol_equal_float){ solver_control.tell_slack_weight_changed(); }
            tag_[el_id] = false;
            can_join_[el_id] = false;
            weight_[el_id] = 0.;
            status_[el_id] = static_cast<int>(SlackStatus::NO_SHARE);
        }
        void remove_all(){
            DualAlgoControl unused_solver_control;
            for(int el_id = 0; el_id < static_cast<int>(nb()); ++el_id) remove(el_id, unused_solver_control);
        }
        /// untag every unit, each keeping whether it can join and its weight: the slack buses
        /// move elsewhere, the units able to share stay so (LSGrid::consider_only_main_component
        /// when every slack bus is stranded)
        void untag_all(){
            DualAlgoControl unused_solver_control;
            for(int el_id = 0; el_id < static_cast<int>(nb()); ++el_id) set_tag(el_id, false, unused_solver_control);
        }

        /**
         * LSGrid::set_gen_can_participate_slack, the API step 4 of the refactor removes: the
         * flagged units can join with the given (finite, > 0) weights; the tagged units not
         * flagged keep joining with their own weight; the others no longer join (their weight
         * is kept). A tagged unit's weight is the Newton's, so a change of it raises
         * `tell_slack_weight_changed`.
         */
        void set_can_participate(const std::vector<bool> & flags,
                                 const Eigen::Ref<const RealVect> & weights,
                                 DualAlgoControl & solver_control,
                                 const char * fun_name){
            const std::size_t nb_el = nb();
            if(flags.size() != nb_el || static_cast<std::size_t>(weights.size()) != nb_el){
                std::ostringstream exc_;
                exc_ << fun_name << ": expected " << nb_el << " flags and weights, got "
                     << flags.size() << " and " << weights.size() << ".";
                throw std::runtime_error(exc_.str());
            }
            for(std::size_t el_id = 0; el_id < nb_el; ++el_id){
                if(!flags[el_id]) continue;
                const real_type w = weights(static_cast<Eigen::Index>(el_id));
                if(!std::isfinite(w) || w <= 0.){
                    std::ostringstream exc_;
                    exc_ << fun_name << ": the element with id " << el_id
                         << " is flagged but its weight is not a finite, positive number (got " << w << ").";
                    throw std::runtime_error(exc_.str());
                }
            }
            for(std::size_t el_id = 0; el_id < nb_el; ++el_id){
                const int id = static_cast<int>(el_id);
                if(flags[el_id]){
                    const real_type w = weights(static_cast<Eigen::Index>(el_id));
                    if(tag_[el_id] && BaseConstants::setpoint_differs(weight_[el_id], w, BaseConstants::_tol_equal_float)){
                        solver_control.tell_slack_weight_changed();
                    }
                    weight_[el_id] = w;
                    set_can_join(id, true, solver_control);
                }else{
                    set_can_join(id, tag_[el_id], solver_control);
                }
            }
        }

        /// restore a serialized state (sizes are checked by the caller); a status that is not a
        /// SlackStatus is refused, as the setters refuse it, before anything is written
        void set(const std::vector<bool> & tags,
                 const std::vector<bool> & can_join,
                 const std::vector<real_type> & weights,
                 const std::vector<int> & statuses,
                 const char * fun_name){
            for(int status : statuses) check_status(static_cast<SlackStatus>(status), fun_name);
            tag_ = tags;
            can_join_ = can_join;
            weight_ = weights;
            status_ = statuses;
        }

        // ------------------------------------------------------------------------------
        // who takes part, and the sums a solve and its results read
        // ------------------------------------------------------------------------------
        /// a non-zero weight
        [[nodiscard]] bool has_weight(int el_id) const {
            return std::abs(weight_[el_id]) >= BaseConstants::_tol_equal_float;
        }

        /// does `el_id` take a share in the Newton right now (`status` is the container's)?
        [[nodiscard]] bool participates(int el_id, const std::vector<bool> & status) const {
            return status[el_id] && is_slack(el_id) && has_weight(el_id);
        }

        /// with `can_join_path`, every unit that can join, held or not, stands for the Newton's
        /// share (the DC on the units that can join, see LSGrid::set_dc_distribute_slack_on_can_participate):
        /// see accumulate_raw / split. `over` (nullable, ignored with `can_join_path`): the
        /// weights a caller's state gives some elements instead of theirs (see SlackWeightOverride)
        [[nodiscard]] bool participates(int el_id, const std::vector<bool> & status, bool can_join_path,
                                        const SlackWeightOverride * over = nullptr) const {
            if(!can_join_path){
                if(over != nullptr && over->has(el_id)){
                    return status[el_id] && over->of(el_id) >= BaseConstants::_tol_equal_float;
                }
                return participates(el_id, status);
            }
            return status[el_id] && join_weight(el_id) > 0.;
        }
        [[nodiscard]] real_type weight(int el_id, bool can_join_path,
                                       const SlackWeightOverride * over = nullptr) const {
            if(can_join_path) return join_weight(el_id);
            if(over != nullptr && over->has(el_id)) return over->of(el_id);
            return weight_[el_id];
        }

        /**
         * Add every participant's raw weight to its solver bus in `res` (sized by the
         * number of solver buses). `off`, when non-null, is a nb()-sized mask of
         * elements to leave out on top of the participation rule -- what a batch sweep
         * uses for a row whose contingency disconnects a participant. `over` (nullable):
         * the weights that row gives some elements instead of theirs.
         */
        void accumulate_raw(Eigen::Ref<RealVect> res,
                            const std::vector<bool> & status,
                            const GlobalBusIdVect & bus_id,
                            const SolverBusIdVect & id_grid_to_solver,
                            const std::vector<bool> * off,
                            const char * element_name,
                            bool can_join_path = false,
                            const SlackWeightOverride * over = nullptr) const
        {
            const int nb_el = static_cast<int>(nb());
            for(int el_id = 0; el_id < nb_el; ++el_id){
                if(!participates(el_id, status, can_join_path, over)) continue;
                if(off != nullptr && (*off)[el_id]) continue;
                const int bus_me = bus_id(el_id).cast_int();
                const int bus_solver = bus_me == BaseConstants::_deactivated_bus_id ?
                                       BaseConstants::_deactivated_bus_id :
                                       id_grid_to_solver[bus_me].cast_int();
                // a unit that can join without being tagged may sit outside the solved grid:
                // it simply takes no share there
                if(can_join_path && bus_solver == BaseConstants::_deactivated_bus_id) continue;
                if(bus_solver == BaseConstants::_deactivated_bus_id){
                    // TODO DEBUG MODE: only check in debug mode
                    std::ostringstream exc_;
                    exc_ << "LSGrid::get_slack_weights_solver: the " << element_name << " with id " << el_id
                         << " is connected to a disconnected bus while being connected to the grid.";
                    throw std::runtime_error(exc_.str());
                }
                res.coeffRef(bus_solver) += weight(el_id, can_join_path, over);
            }
        }

        /// append the grid buses of the slack units (`is_slack`, connected or not) that are not in
        /// `buses` yet. A disconnected one takes no share until it is reconnected (see
        /// `participates`); its bus stays a slack bus as long as it is in the grid
        /// (LSGrid::_slack_bus_id_me drops the ones that are not). A held unit does not make its
        /// bus a slack bus: it is out of the Newton's share until released.
        void append_slack_buses(std::vector<int> & buses, const GlobalBusIdVect & bus_id) const {
            const int nb_el = static_cast<int>(nb());
            for(int el_id = 0; el_id < nb_el; ++el_id){
                if(!is_slack(el_id)) continue;
                const int bus_me = bus_id(el_id).cast_int();
                if(bus_me == BaseConstants::_deactivated_bus_id) continue;
                bool already_there = false;
                for(int b : buses) if(b == bus_me) { already_there = true; break; }
                if(!already_there) buses.push_back(bus_me);
            }
        }

        /**
         * Split the active power each slack bus absorbed (`node_mismatch`, MW, per solver
         * bus) onto its participants, proportionally to their raw weight over
         * `bus_raw_total` -- the raw weight of EVERY participant of that bus, all
         * families included. `sign` is +1 for a container in generator convention, -1
         * for one in load convention. `over` (nullable): the weights the solved state gave
         * some elements instead of theirs, the ones `bus_raw_total` was summed with.
         */
        void split(Eigen::Ref<RealVect> res_p,
                   real_type sign,
                   const Eigen::Ref<const RealVect> & node_mismatch,
                   const Eigen::Ref<const RealVect> & bus_raw_total,
                   const std::vector<bool> & status,
                   const GlobalBusIdVect & bus_id,
                   const SolverBusIdVect & id_grid_to_solver,
                   const char * fun_name,
                   bool can_join_path = false,
                   const SlackWeightOverride * over = nullptr) const
        {
            if(bus_raw_total.size() != node_mismatch.size()){
                // TODO DEBUG MODE: perform this check only in debug mode
                std::ostringstream exc_;
                exc_ << fun_name << ": Impossible to set the active value of the slack participants: no known slack "
                     << "(the slack weights of this solve were never computed).";
                throw std::runtime_error(exc_.str());
            }
            const int nb_el = static_cast<int>(nb());
            for(int el_id = 0; el_id < nb_el; ++el_id){
                if(!participates(el_id, status, can_join_path, over)) continue;
                const int bus_me = bus_id(el_id).cast_int();
                if(can_join_path && bus_me == BaseConstants::_deactivated_bus_id) continue;
                const int bus_solver = id_grid_to_solver[bus_me].cast_int();
                if(can_join_path && bus_solver == BaseConstants::_deactivated_bus_id) continue;
                // TODO DEBUG MODE: check bus_solver >= 0 and bus_raw_total[bus_solver] > 0
                res_p(el_id) += sign * node_mismatch(bus_solver) * weight(el_id, can_join_path, over) / bus_raw_total(bus_solver);
            }
        }

        /**
         * The SlackStatus of every element after a solve, in `res` (one int per element):
         * SHARING for a participant (the rule `split` reads, `can_join_path` included) whose
         * solver bus took part in the sharing (`sharing_bus`, one entry per solver bus); the
         * bound it is held at for a connected held unit of the solved grid that took no share;
         * NO_SHARE for every other element. The bounds DistributedSlack parks units at are the
         * outer loops' to report, not this rule's.
         */
        void fill_status(IntVect & res,
                         const std::vector<bool> & status,
                         const GlobalBusIdVect & bus_id,
                         const SolverBusIdVect & id_grid_to_solver,
                         const std::vector<bool> & sharing_bus,
                         bool can_join_path) const
        {
            const int nb_el = static_cast<int>(nb());
            if(res.size() != nb_el) res.resize(nb_el);
            res.setConstant(static_cast<int>(SlackStatus::NO_SHARE));
            const int nb_bus_solver = static_cast<int>(sharing_bus.size());
            for(int el_id = 0; el_id < nb_el; ++el_id){
                if(!status[el_id]) continue;
                const int bus_me = bus_id(el_id).cast_int();
                if(bus_me < 0 || bus_me >= static_cast<int>(id_grid_to_solver.size())) continue;
                const int bus_solver = id_grid_to_solver[bus_me].cast_int();
                if(bus_solver < 0 || bus_solver >= nb_bus_solver) continue;  // out of the solved grid
                if(participates(el_id, status, can_join_path) && sharing_bus[static_cast<std::size_t>(bus_solver)]){
                    res(el_id) = static_cast<int>(SlackStatus::SHARING);
                }else if(is_held(el_id)){
                    res(el_id) = status_[el_id];
                }
            }
        }

        /// every weight finite and >= 0, a tagged unit that can join with a positive one
        void check_weights(const char * element_name) const {
            const int nb_el = static_cast<int>(nb());
            for(int el_id = 0; el_id < nb_el; ++el_id){
                const real_type w = weight_[el_id];
                if(!std::isfinite(w) || w < 0.){
                    std::ostringstream exc_;
                    exc_ << "LSGrid::check_grid: " << element_name << " id " << el_id
                         << " has a negative or non-finite slack weight (" << w << ").";
                    throw std::runtime_error(exc_.str());
                }
                if(tag_[el_id] && can_join_[el_id] && w <= BaseConstants::_tol_equal_float){
                    std::ostringstream exc_;
                    exc_ << "LSGrid::check_grid: " << element_name << " id " << el_id
                         << " is flagged as a slack but has a non-positive slack weight (" << w << ").";
                    throw std::runtime_error(exc_.str());
                }
            }
        }

        /// is any element a slack unit (`is_slack`), and is any of those connected?
        void summary(const std::vector<bool> & status, bool & any_flagged, bool & any_connected) const {
            const int nb_el = static_cast<int>(nb());
            for(int el_id = 0; el_id < nb_el; ++el_id){
                if(!is_slack(el_id)) continue;
                any_flagged = true;
                if(status[el_id]) any_connected = true;
            }
        }

        /// a slack weight a setter accepts: finite and >= 0
        static void check_weight(real_type weight, const char * fun_name){
            if(std::isfinite(weight) && weight >= 0.) return;
            std::ostringstream exc_;
            exc_ << fun_name << ": a slack weight must be a finite number >= 0 (got " << weight << ").";
            throw std::runtime_error(exc_.str());
        }
        /// a SlackStatus value
        static void check_status(SlackStatus value, const char * fun_name){
            const int v = static_cast<int>(value);
            if(v >= static_cast<int>(SlackStatus::NO_SHARE) && v <= static_cast<int>(SlackStatus::AT_UPPER_BOUND)) return;
            std::ostringstream exc_;
            exc_ << fun_name << ": " << v << " is not a SlackStatus.";
            throw std::runtime_error(exc_.str());
        }

    private:
        std::vector<bool> tag_;          // the slack tag (transitional, see the class comment)
        std::vector<bool> can_join_;     // can_join_slack: the caller's only
        std::vector<real_type> weight_;  // its raw weight (does not sum to 1), >= 0
        std::vector<int> status_;        // a SlackStatus: AT_LOWER_BOUND / AT_UPPER_BOUND when held
};

} // namespace ls2g

#endif // LS2G_SLACK_PARTICIPATION_H
