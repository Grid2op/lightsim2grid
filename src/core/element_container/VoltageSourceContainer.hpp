// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef VOLTAGE_SOURCE_CONTAINER_H
#define VOLTAGE_SOURCE_CONTAINER_H

#include <cmath>
#include <sstream>
#include <map>
#include <vector>

#include "Utils.hpp"
#include "OneSideContainer_PQ.hpp"
#include "ResultStatus.hpp"

namespace ls2g {



/**
 * A one-sided element that can regulate a voltage: a generator, an HVDC
 * converter station, an SVC -- and, later, a STATCOM.
 *
 * On top of the setpoints of OneSideContainer_PQ it owns the three facts that
 * make an element a voltage source: whether it regulates at all
 * (`voltage_regulator_on_`), what magnitude it holds (`target_vm_pu_`) and at
 * which bus (`regulated_bus_id_`; its own bus for local control, which is what
 * a bus change follows). Everything the solver asks a voltage source is written
 * once here and read by every leaf: the voltage initialisation (`set_vm`), the
 * classical PV path (`_fillpv`), the reactive output that needs no solve
 * (`set_q`, `_compute_res_pq`), the controller predicates the voltage-control
 * plan is built from, and the flags a status, bus or setpoint change raises.
 *
 * It is a CRTP base rather than a virtual one for the reason spelled out on
 * GenericContainer: the loops here run over every element at every solve
 * (`set_vm`) or every rebuild (`_fillpv`, `set_q`), and the one thing a leaf
 * adds to them is a per-element predicate. Reaching it through `Leaf`
 * statically keeps that predicate inlined; a virtual call per element would be
 * the first one on those paths. The leaf provides:
 *
 *   bool _treated_as_off(int el_id) const;
 *       an element that is connected and regulating but must be treated as
 *       switched off anyway -- a generator at 0 MW when `turnedoff_no_pv` is set.
 *       False for a station or an SVC.
 *   bool _set_vm_skips(int el_id) const;
 *       a regulating element `set_vm` must NOT pin at its setpoint -- a sloped
 *       SVC, whose regulated bus does not sit at the setpoint. False otherwise.
 *   static constexpr bool set_vm_throws_on_unresolved;
 *       whether `set_vm` throws when the regulated bus is not in the solved
 *       system (a generator: yes, the grid is inconsistent) or skips it (an SVC
 *       may point at a bus outside the main component, and that is legitimate).
 *   static real_type _vm_scale(real_type target_vm, real_type current_vm);
 *       the factor `set_vm` multiplies V by to bring |V| from `current_vm` to
 *       `target_vm`. Mathematically `target_vm / current_vm` for everyone; the
 *       generators (and stations) have always computed it as
 *       `(1 / current_vm) * target_vm`, the SVCs as `target_vm / current_vm`, and
 *       the two differ in the last bit. Each leaf keeps its own so that every
 *       solve starts from exactly the voltage it started from before -- the
 *       A/B harness of benchmarks/cache_profiling compares answers to the ulp.
 *   static const char * _element_name();
 *       the noun of the error messages ("generator", ...).
 *
 * and, being a leaf, its own `init` / state, `_fillSbus` (the injection differs
 * per element), and whatever it adds to the `_on_xxx` flags (a generator's
 * slack terms, an SVC's `one_el_changed_bus`).
 */
template<class Leaf>
class VoltageSourceContainer : public OneSideContainer_PQ
{
    public:
        VoltageSourceContainer() noexcept = default;
        ~VoltageSourceContainer() noexcept override = default;

        // ---- what regulates what -----------------------------------------------
        bool get_voltage_regulator_on(int el_id) const {return voltage_regulator_on_[el_id];}
        real_type get_target_vm_pu(int el_id) const {return target_vm_pu_(el_id);}
        /// grid bus id whose voltage this element regulates (== its own bus for local control)
        int get_regulated_bus_id(int el_id) const {return regulated_bus_id_(el_id);}
        bool regulates_remote(int el_id) const {
            return regulated_bus_id_(el_id) != bus_id_(el_id).cast_int();
        }
        /// an ACTIVE voltage regulator: connected, regulating, and not treated as off
        bool is_voltage_controller(int el_id) const {
            if(!status_[el_id]) return false;
            if(!voltage_regulator_on_[el_id]) return false;
            if(leaf()._treated_as_off(el_id)) return false;
            return true;
        }
        /// ... pinning the magnitude of its OWN bus (the classical PV path). A bus
        /// with such an element is Vm-fixed; a bus without one is PQ-for-voltage
        /// (free Vm + Q equation), even when it also carries the slack role.
        bool is_local_voltage_controller(int el_id) const {
            return is_voltage_controller(el_id) && !regulates_remote(el_id);
        }
        /// ... regulating ANOTHER bus: a controller of a VoltageControl group
        /// instead of the PV path (its own bus stays PQ)
        bool is_remote_voltage_controller(int el_id) const {
            return is_voltage_controller(el_id) && regulates_remote(el_id);
        }
        // is_local_voltage_controller for an element that a caller is about to
        // reconnect: the same test, status left out (a batch sweep that reactivates a
        // generator for one row asks this of the base grid, where it is off)
        bool would_be_local_voltage_controller(int el_id) const {
            if(!voltage_regulator_on_[el_id]) return false;
            if(leaf()._treated_as_off(el_id)) return false;
            return !regulates_remote(el_id);
        }

        /**
         * Is this element one of those that share the reactive residual of their bus?
         * The complement of what set_q() publishes, minus the ones the algorithm solved
         * for (`solved_by_algo`, built once per solve by LSGrid from the controller
         * list). Asked per element by LSGrid::compute_results, which then groups them
         * by bus.
         */
        bool takes_q_residual_share(int el_id, const std::vector<bool> & solved_by_algo) const
        {
            if(!is_voltage_controller(el_id)) return false;
            // the algorithm solved this one: LSGrid writes it back from the controller list
            if(_is_solved_by_algo(solved_by_algo, el_id)) return false;
            return true;
        }

        /// write the converged reactive output (MVAr) of an element the algorithm
        /// solved for, supplied by the VoltageControl extension (LSGrid::compute_results)
        void set_voltage_control_q(int el_id, real_type q_mvar) {res_q_(el_id) = q_mvar;}

        // ---- where the last solve left its voltage control (a result) ----------------
        /// one entry per element: a VoltageControlStatus, stored as an int
        Eigen::Ref<const IntVect> get_res_voltage_control_status() const {return res_voltage_control_status_;}
        /**
         * Fill res_voltage_control_status from the last solve (LSGrid::compute_results).
         * REGULATING: an active controller (see is_voltage_controller) whose voltage the solve
         * held -- one the algorithm solved for (`solved_by_algo`, read off its controller list;
         * empty: none) or a local one whose bus the solve pinned (`vm_pinned`, one entry per
         * solver bus: a PV bus or a slack bus). NOT_REGULATING otherwise, and for every element
         * after a DC solve (`ac` false), which holds no voltage.
         */
        void compute_res_voltage_control_status(const std::vector<bool> & vm_pinned,
                                                const std::vector<bool> & solved_by_algo,
                                                const SolverBusIdVect & id_grid_to_solver,
                                                bool ac)
        {
            _reset_voltage_control_status();
            if(!ac) return;
            const int nb_el = nb();
            const int nb_bus_solver = static_cast<int>(vm_pinned.size());
            for(int el_id = 0; el_id < nb_el; ++el_id){
                if(!is_voltage_controller(el_id)) continue;
                const int bus_me = bus_id_(el_id).cast_int();
                if(bus_me < 0 || bus_me >= static_cast<int>(id_grid_to_solver.size())) continue;
                const int bus_solver = id_grid_to_solver[bus_me].cast_int();
                if(bus_solver == _deactivated_bus_id) continue;  // out of the solved grid
                bool held = _is_solved_by_algo(solved_by_algo, el_id);
                if(!held && !regulates_remote(el_id)){
                    held = bus_solver >= 0 && bus_solver < nb_bus_solver && vm_pinned[static_cast<std::size_t>(bus_solver)];
                }
                if(held) res_voltage_control_status_(el_id) = static_cast<int>(VoltageControlStatus::REGULATING);
            }
        }
        /// what the outer loops left each element in, over compute_res_voltage_control_status's
        /// reading (LSGrid::compute_results): one VoltageControlStatus per element, a negative
        /// entry where the solve's reading stays (empty: nothing changed)
        void override_res_voltage_control_status(const std::vector<int> & status){
            _override_int_result(res_voltage_control_status_, status);
        }

        // ---- setpoints ------------------------------------------------------------
        void set_regulated_bus(int el_id, int bus_id, DualAlgoControl & solver_control){
            // el_id indexes regulated_bus_id_ with an unchecked Eigen operator() below
            // (OOB write for an out-of-range / negative id). bus_id itself is validated
            // by the caller (LSGrid::set_gen_regulated_bus) against the grid bus count.
            _check_in_range(el_id, regulated_bus_id_, "set_regulated_bus");
            if(regulated_bus_id_(el_id) != bus_id){
                regulated_bus_id_(el_id) = bus_id;
                // Only a connected element that actually regulates reads this field: it
                // decides whether it pins its own bus (PV) or joins a control group at
                // another one, which is the pv/pq split and, through it, the whole
                // voltage-control plan. For any other element the value is stored and
                // nothing else changes: reconnecting it, or making it regulate, raises
                // the flag by itself (_on_reactivate, set_voltage_regulator_on).
                //
                // No tell_recompute_sbus(): fillSbus never reads regulated_bus_id_, and
                // what it does read of a regulating element -- target_p only, the
                // reactive being free -- is the same either way.
                if(voltage_regulator_on_[el_id] && status_[el_id]) solver_control.tell_pv_changed();
            }
        }

        /// the voltage setpoint, in pu; refuses a disconnected element
        void change_v(int el_id, real_type new_v_pu, DualAlgoControl & solver_control)
        {
            _check_in_range(el_id, status_, "change_v");
            if(!status_[el_id])
            {
                std::ostringstream exc_;
                exc_ << "VoltageSourceContainer::change_v: Impossible to change the voltage setpoint of a disconnected "
                     << Leaf::_element_name() << " (check id " << el_id << ")";
                throw std::runtime_error(exc_.str());
            }
            change_v_nothrow(el_id, new_v_pu, solver_control);
        }
        void change_v_nothrow(int el_id, real_type new_v_pu, DualAlgoControl & solver_control)
        {
            _check_in_range(el_id, status_, "change_v");
            if (setpoint_changed(target_vm_pu_(el_id), new_v_pu))
            {
                solver_control.tell_v_changed();
                // A setpoint is the one input of the voltage-control plan the pv/pq split does
                // not read: moving it changes no bus' class at all (the regulated bus of a
                // group stays PQ), so nothing else would notice. Only for an element that
                // regulates -- target_vm_pu_ of one that does not is never read.
                if(voltage_regulator_on_[el_id]) solver_control.ac_algo_controler().tell_voltage_control_changed();
                target_vm_pu_(el_id) = new_v_pu;
            }
        }

        // ---- the solver's questions -----------------------------------------------
        /**
        this functions makes sure that the voltage magnitude of every connected bus is properly used to initialize
        the ac powerflow
        **/
        void set_vm(Eigen::Ref<CplxVect> V, const SolverBusIdVect & id_grid_to_solver) const
        {
            _set_vm_impl(V, id_grid_to_solver, target_vm_pu_);
        }

        /**
        same as set_vm(V, id_grid_to_solver) above, but reads the per-element target
        vm_pu from `target_vm_pu_row` instead of the member `target_vm_pu_` -- used by
        BaseBatchSweep to re-seed |V| with a per-step (per-scenario) generator voltage
        setpoint (see modify_gen_v) rather than the grid's own, fixed, target. Same
        "last writer wins" behaviour as the other overload when several elements
        regulate the same bus (the loop below applies whichever one it visits last).
        **/
        void set_vm(Eigen::Ref<CplxVect> V, const SolverBusIdVect & id_grid_to_solver,
                    const Eigen::Ref<const RealVect> & target_vm_pu_row) const
        {
            if(target_vm_pu_row.size() != static_cast<Eigen::Index>(nb())){
                std::ostringstream exc_;
                exc_ << "VoltageSourceContainer::set_vm: got a target_vm_pu vector of size " << target_vm_pu_row.size()
                     << ", expected " << nb() << " (one entry per " << Leaf::_element_name() << ").";
                throw std::runtime_error(exc_.str());
            }
            _set_vm_impl(V, id_grid_to_solver, target_vm_pu_row);
        }

        /**
        Hand every element set_vm() would write to `on_target(el_id, grid_bus, target_vm)`,
        in the order set_vm writes them. The same walk -- same elements, same skips -- so
        what it reports is exactly what would be written.

        GRID bus numbering, and no solver labelling needed: the question this answers is
        about the grid's own consistency, and two elements asking one bus for two
        magnitudes contradict each other whether or not that bus is in any solve.
        **/
        template<class OnTarget>
        void for_each_vm_target(OnTarget on_target) const
        {
            _for_each_vm_writer(nullptr, [&](int el_id, int bus){
                on_target(el_id, bus, target_vm_pu_(el_id), Leaf::_element_name());
            });
        }

        /**
        Every element set_vm() would write, grouped by the SOLVER bus it writes --
        including the buses with a single writer, unlike vm_target_groups below.
        Appends, so several containers can be asked in turn and answer into one map,
        which is what tells a generator's set-point apart from a co-located SVC's.
        **/
        void vm_writers_by_bus(const SolverBusIdVect & id_grid_to_solver,
                               std::map<int, std::vector<int> > & out) const
        {
            _for_each_vm_writer(&id_grid_to_solver, [&](int el_id, int bus){
                out[bus].push_back(el_id);
            });
        }

        /**
        The set-point each element would write, by SOLVER bus. Same walk, the value
        rather than the writer -- for a caller that has to compare against it.
        **/
        void vm_targets_by_bus(const SolverBusIdVect & id_grid_to_solver,
                               std::map<int, real_type> & out) const
        {
            _for_each_vm_writer(&id_grid_to_solver, [&](int el_id, int bus){
                out[bus] = target_vm_pu_(el_id);
            });
        }

        /**
        The groups of elements that set_vm() would have write the SAME solver bus: one
        entry per regulated bus with more than one writer, holding those writers' ids.
        Empty on the common grid, where each regulated bus has exactly one.

        This is what makes last-writer-wins checkable. A bus has ONE voltage magnitude,
        so two elements regulating it with two different targets state two constraints
        that cannot both hold. A caller with its own per-row set-points to validate (see
        BaseBatchSweep::modify_gen_v) finds the groups once and then only compares
        numbers; for the grid's OWN set-points that job is LSGrid::_check_vm_targets_agree.
        **/
        void vm_target_groups(const SolverBusIdVect & id_grid_to_solver,
                              std::vector<std::vector<int> > & out) const
        {
            out.clear();
            std::map<int, std::vector<int> > writers;   // solver bus -> its writers
            _for_each_vm_writer(&id_grid_to_solver, [&](int el_id, int bus){
                writers[bus].push_back(el_id);
            });
            for(const auto & bus_and_els : writers){
                if(bus_and_els.second.size() > 1) out.push_back(bus_and_els.second);
            }
        }

        /**
         * Publish the reactive output of the elements whose value is known without
         * looking at the powerflow (disconnected, non-regulating, treated as off).
         * A voltage-regulating one is left untouched: its value is either written back
         * by LSGrid from the algorithm's controller list, or it is a share of its bus'
         * reactive residual -- which depends on the other elements of that bus and so
         * is LSGrid's to compute. See takes_q_residual_share.
         */
        void set_q(bool ac)
        {
            const int nb_el = nb();
            if(!ac){
                // do not consider Q values in dc mode
                for(int el_id = 0; el_id < nb_el; ++el_id) res_q_(el_id) = 0.;
                return;
            }
            for(int el_id = 0; el_id < nb_el; ++el_id)
            {
                real_type q_mvar;
                // a voltage-regulating element is left for LSGrid, see the note above
                if(q_without_powerflow(el_id, q_mvar)) res_q_(el_id) = q_mvar;
            }
        }

        /**
         * The AC reactive output (MVAr) of `el_id` when it is known without looking at the
         * powerflow -- the rule set_q publishes by -- into `q_mvar`. False for a
         * voltage-regulating element, whose value LSGrid computes (written back from the
         * algorithm, or a share of its bus' reactive residual).
         */
        bool q_without_powerflow(int el_id, real_type & q_mvar) const
        {
            if(!status_[el_id]){
                q_mvar = 0.;  // disconnected
                return true;
            }
            if(!voltage_regulator_on_[el_id]){
                // purposedly not pv, so output MVAr = input MVAr (just like a load)
                q_mvar = target_q_mvar_(el_id);
                return true;
            }
            if(leaf()._treated_as_off(el_id)){
                // it's as if the element were turned off
                q_mvar = 0.;
                return true;
            }
            return false;
        }

    protected:
        const Leaf & leaf() const { return static_cast<const Leaf &>(*this); }

        // a leaf adding results of its own overrides this and calls it first
        void _reset_extra_results() override { _reset_voltage_control_status(); }
        void _reset_voltage_control_status(){
            _reset_int_result(res_voltage_control_status_, nb(), static_cast<int>(VoltageControlStatus::NOT_REGULATING));
        }
        /// el_id's res_voltage_control_status, NOT_REGULATING before any result (for the Info)
        VoltageControlStatus _res_voltage_control_status_of(int el_id) const {
            if(el_id < 0 || el_id >= res_voltage_control_status_.size()) return VoltageControlStatus::NOT_REGULATING;
            return static_cast<VoltageControlStatus>(res_voltage_control_status_(el_id));
        }

        /**
         * Switch the voltage regulation of `el_id` on or off: what `init_*` sets through
         * `voltage_regulator_on`. Protected: a generator, a storage unit and a converter
         * station expose it (a station refusing it for an LCC); an SVC derives it from its
         * regulation mode instead.
         *
         * A regulating element pins a bus (or joins a control group) and injects no
         * reactive setpoint; a non-regulating one injects `target_q_mvar`. So the switch
         * moves the injections (Sbus), the pv/pq split and the voltage-control plan built
         * on it (pv), and which buses `set_vm` seeds with a setpoint (v). A disconnected
         * element is read by none of them, and its reconnection raises what it needs.
         */
        void _set_voltage_regulator_on(int el_id, bool on, DualAlgoControl & solver_control){
            _check_in_range(el_id, status_, "set_voltage_regulator_on");
            if(voltage_regulator_on_[el_id] == on) return;
            voltage_regulator_on_[el_id] = on;
            if(!status_[el_id]) return;
            solver_control.tell_recompute_sbus();
            solver_control.tell_pv_changed();
            solver_control.tell_v_changed();
        }

        /**
         * The reactive limits (MVAr) of `el_id`, kept by the leaf (`min_q` / `max_q`).
         * Nothing enforces them inside a solve: the voltage-control plan shares reactive
         * power by their range (AC only), the outer loops and the checks read them when
         * they run. Refuses `min_q > max_q`, as `init_*` does.
         */
        static void _set_q_limits_impl(RealVect & min_q, RealVect & max_q, int el_id,
                                       real_type new_min_q, real_type new_max_q,
                                       DualAlgoControl & solver_control, const char * fun_name){
            _check_in_range(el_id, min_q, fun_name);
            if(new_min_q > new_max_q){
                std::ostringstream exc_;
                exc_ << fun_name << ": min_q (" << new_min_q << ") is above max_q (" << new_max_q
                     << ") for " << Leaf::_element_name() << " " << el_id << ".";
                throw std::runtime_error(exc_.str());
            }
            if(_same_value(min_q(el_id), new_min_q) && _same_value(max_q(el_id), new_max_q)) return;
            min_q(el_id) = new_min_q;
            max_q(el_id) = new_max_q;
            // the sharing weights of the voltage-control plan; the pv/pq split does not read them
            solver_control.ac_algo_controler().tell_voltage_control_changed();
        }

        // equal, NaN included (an unset limit written again is not a change)
        static bool _same_value(real_type a, real_type b){
            return (a == b) || (std::isnan(a) && std::isnan(b));
        }

        /**
        THE walk: every element set_vm() would write, in the order it writes them, with
        the bus it would write. `id_grid_to_solver` null answers in GRID numbering and
        keeps every regulated bus; non-null answers in SOLVER numbering and drops the
        buses no solve contains.

        The three public questions above and _set_vm_impl below must agree on which
        elements set_vm touches -- an answer about a set-point that is not applied, or a
        set-point applied with nobody's answer covering it, is a wrong gradient or a
        missed contradiction. So the four skips exist once, here, instead of four times.
        **/
        template<class OnWriter>
        void _for_each_vm_writer(const SolverBusIdVect * id_grid_to_solver, OnWriter on_writer) const
        {
            const int nb_el = nb();
            for(int el_id = 0; el_id < nb_el; ++el_id){
                //  i don't do anything if the element is disconnected
                if(!status_[el_id]) continue;
                if (!voltage_regulator_on_[el_id]) continue;  // purposedly not pv
                if (leaf()._treated_as_off(el_id)) continue;  // in this case turned off elements are not pv
                if (leaf()._set_vm_skips(el_id)) continue;

                // a remote-regulating element sets the magnitude of the REGULATED bus
                const int target_grid_bus = regulated_bus_id_(el_id);
                // where _set_vm_impl would throw, this reports nothing: it is asked what
                // a set-point reaches, not whether the grid is consistent
                if(target_grid_bus == _deactivated_bus_id) continue;
                if(id_grid_to_solver == nullptr){
                    on_writer(el_id, target_grid_bus);
                    continue;
                }
                const int bus_solver = (*id_grid_to_solver)[target_grid_bus].cast_int();
                if(bus_solver == _deactivated_bus_id) continue;
                on_writer(el_id, bus_solver);
            }
        }

        // shared body of both set_vm() overloads -- `target_vm` is either the member
        // target_vm_pu_ or a caller-supplied per-element vector
        void _set_vm_impl(Eigen::Ref<CplxVect> V, const SolverBusIdVect & id_grid_to_solver,
                          const Eigen::Ref<const RealVect> & target_vm) const
        {
            const int nb_el = nb();
            for(int el_id = 0; el_id < nb_el; ++el_id){
                //  i don't do anything if the element is disconnected
                if(!status_[el_id]) continue;
                if (!voltage_regulator_on_[el_id]) continue;  // purposedly not pv
                if (leaf()._treated_as_off(el_id)) continue;  // in this case turned off elements are not pv
                if (leaf()._set_vm_skips(el_id)) continue;

                // a remote-regulating element sets the magnitude of the REGULATED bus (init quality)
                const int target_grid_bus = regulated_bus_id_(el_id);
                if(target_grid_bus == _deactivated_bus_id){
                    if(!Leaf::set_vm_throws_on_unresolved) continue;
                    std::ostringstream exc_;
                    exc_ << "VoltageSourceContainer::set_vm: " << Leaf::_element_name() << " with id " << el_id
                         << " regulates a disconnected bus while being connected to the grid.";
                    throw std::runtime_error(exc_.str());
                }
                const SolverBusId bus_id_solver = id_grid_to_solver[target_grid_bus];
                if(bus_id_solver.cast_int() == _deactivated_bus_id){
                    if(!Leaf::set_vm_throws_on_unresolved) continue;
                    std::ostringstream exc_;
                    exc_ << "VoltageSourceContainer::set_vm: " << Leaf::_element_name() << " with id " << el_id
                         << " is connected to a disconnected bus while being connected to the grid.";
                    throw std::runtime_error(exc_.str());
                }
                _scale_v_to_target(V, bus_id_solver, target_vm(el_id));
            }
        }

        // scale V at `bus` so that its magnitude is `target_vm` (a zero magnitude is
        // first set to 1., otherwise it would stay 0. whatever the scaling)
        static void _scale_v_to_target(Eigen::Ref<CplxVect> V, SolverBusId bus, real_type target_vm)
        {
            real_type tmp = std::abs(V(bus.cast_int()));
            if(std::abs(tmp) < _tol_equal_float)
            {
                V(bus.cast_int()) = 1.0;
                tmp = 1.0;
            }
            V(bus.cast_int()) *= Leaf::_vm_scale(target_vm, tmp);
        }

        // ---- the hooks ------------------------------------------------------------
        // The classical PV path: every element pinning its OWN bus. (An SVC never
        // goes through it -- it is always a group controller -- and overrides this
        // with nothing.)
        void _fillpv(std::vector<int> & bus_pv,
                     std::vector<bool> & has_bus_been_added,
                     const SolverBusIdVect & slack_bus_id_solver,
                     const SolverBusIdVect & id_grid_to_solver) const override
        {
            const int nb_el = nb();
            for(int el_id = 0; el_id < nb_el; ++el_id){
                if(!is_local_voltage_controller(el_id)) continue;
                // Read straight off the labelling rather than through _solver_bus: the
                // split is also built by the on-demand queries (LSGrid::
                // get_pq_slack_solver_buses, fill_voltage_control_solver_data), against
                // the last solve's labelling, which leaves out a bus a unit has moved onto
                // since. Such a unit pins no bus of that labelling. In a solve the
                // labelling is fresh, and fillSbus checks the same units in a debug build.
                const SolverBusId bus_id_solver = id_grid_to_solver[bus_id_(el_id).cast_int()];
                if(bus_id_solver.cast_int() == _deactivated_bus_id) continue;
                if(is_in_vect(bus_id_solver.cast_int(), slack_bus_id_solver.to_int_vector())) continue;  // slack bus is not PV
                if(has_bus_been_added[bus_id_solver.cast_int()]) continue; // i already added this bus
                bus_pv.push_back(bus_id_solver.cast_int());
                has_bus_been_added[bus_id_solver.cast_int()] = true;  // don't add it a second time
            }
        }

        // the reactive output a non-regulating element publishes is its setpoint; a
        // regulating one is filled later (set_q, then LSGrid's write-back or residual share)
        void _compute_res_pq(const Eigen::Ref<const RealVect> & /*Va*/,
                             const Eigen::Ref<const RealVect> & /*Vm*/,
                             const Eigen::Ref<const CplxVect> & /*V*/,
                             const SolverBusIdVect & /*id_grid_to_solver*/,
                             const Eigen::Ref<const RealVect> & /*bus_vn_kv*/,
                             real_type /*sn_mva*/,
                             bool ac) override
        {
            set_osc_pq_res_p();
            if(!ac){
                set_osc_pq_res_q(ac);  // nothing special to do here
                return;
            }
            const int nb_el = nb();
            for(int el_id = 0; el_id < nb_el; ++el_id)
            {
                if(!status_[el_id]){
                    res_q_[el_id] = 0.;  // turned off: no q
                    continue;
                }
                if(voltage_regulator_on_[el_id]) continue;  // filled later by set_q
                res_q_(el_id) = target_q_mvar_(el_id);
            }
        }

        // the one-side index checks, plus the range of `regulated_bus_id_`: a grid bus
        // id the powerflow uses *as an index* without re-checking it
        void _check_valid(int nb_bus,
                          int nb_sub,
                          const SubstationContainer & substations,
                          std::vector<int> & all_pos_topo_vect) const override
        {
            check_valid_osc(nb_bus, nb_sub, substations, all_pos_topo_vect, Leaf::_element_name());
            const int nb_el = nb();
            if(regulated_bus_id_.size() == 0) return;
            for(int el_id = 0; el_id < nb_el; ++el_id)
            {
                // -1 is legal: this element regulates no bus (disconnected / no remote target)
                const int reg = regulated_bus_id_(el_id);
                if(reg == _deactivated_bus_id) continue;
                if((reg < 0) || (reg >= nb_bus))
                {
                    std::ostringstream exc_;
                    exc_ << "LSGrid::check_grid: " << Leaf::_element_name() << " id " << el_id << " regulates bus id "
                         << reg << " which is out of range [0, " << nb_bus << ").";
                    throw std::out_of_range(exc_.str());
                }
            }
        }

        // an element in Sbus whose regulation, when on, pins a bus: its status moves
        // the injections always, and the pv/pq split (and the voltage-control plan
        // built on it) when it regulates
        void _on_deactivate(int el_id, DualAlgoControl & solver_control) override {
            solver_control.tell_recompute_sbus();
            if(voltage_regulator_on_[el_id]) solver_control.tell_pv_changed();
        }
        void _on_reactivate(int el_id, DualAlgoControl & solver_control) override {
            solver_control.tell_recompute_sbus();
            if(voltage_regulator_on_[el_id]) solver_control.tell_pv_changed();
        }
        void _on_change_bus(int el_id, GridModelBusId new_bus_id, DualAlgoControl & solver_control) override {
            // keep a LOCAL regulator local across a bus change: its regulated bus follows
            // its own bus (bus_id_ is still the OLD bus here, reassigned by the caller after).
            // A REMOTE regulator keeps its independent target bus.
            // TODO: a REMOTE regulator's target bus is whatever was resolved at import time
            // (e.g. by `init_from_pypowsybl`). If the *regulated element* itself changes bus
            // here, we have no way to know it (we only store the resolved bus id), so the
            // regulated bus stays frozen and desynchronises from the source grid. Tracking the
            // regulated element id (not just the bus) would let us follow such a move.
            if(regulated_bus_id_(el_id) == bus_id_(el_id).cast_int()){
                regulated_bus_id_(el_id) = new_bus_id.cast_int();
            }
            solver_control.tell_recompute_sbus();
            solver_control.tell_one_el_changed_bus();
            if(voltage_regulator_on_[el_id]) solver_control.tell_pv_changed();
        }

    protected:
        // input data
        std::vector<bool> voltage_regulator_on_;
        RealVect target_vm_pu_;
        // grid bus id whose voltage is regulated (defaults to own bus = local control)
        Eigen::VectorXi regulated_bus_id_;

        // results (not serialized, as res_p_ is not): see compute_res_voltage_control_status
        IntVect res_voltage_control_status_;
};

} // namespace ls2g

#endif  // VOLTAGE_SOURCE_CONTAINER_H
