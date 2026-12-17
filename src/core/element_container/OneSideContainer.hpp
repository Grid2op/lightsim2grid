// Copyright (c) 2024-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef ONE_SIDE_CONTAINER_H
#define ONE_SIDE_CONTAINER_H


#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"
#include "Eigen/SparseLU"

#include "Utils.hpp"
#include <cmath>

#include "GenericContainer.hpp"
#include "SubstationContainer.hpp"

namespace ls2g {

template<class OneSideType>
class TwoSidesContainer;

/**
 * A terminal: one bus, one status, and the (p, q, v, theta) result of whatever
 * stands on that bus.
 *
 * It is both the whole of a one-sided element (a load, a generator, an HVDC
 * converter station: see OneSideContainer_PQ) and one END of a multi-sided one
 * (a line, a transformer: see BranchEndContainer and TwoSidesContainer). The
 * difference between the two uses is who owns the per-bus element counts: a
 * standalone element counts for itself, through `deactivate` / `reactivate` /
 * `change_bus` / `update_topo`; a branch end does NOT, because the branch's
 * global status gates whether its ends hold anything, so the branch counts once
 * around both ends through the `*_no_bus_tracking` variants.
 *
 * What a leaf writes:
 *   - `_on_deactivate` / `_on_reactivate` / `_on_change_bus`: the AlgoControl
 *     flags that change invalidates. Notifications only: the non-virtual
 *     mutator has already checked the id, established that something actually
 *     changes, and writes the new state right after the call;
 *   - `_compute_res_pq`: its p and q results (v and theta are the bus' and are
 *     written here);
 *   - `init` / `get_state` / `set_state`, on top of `init_osc` / `get_osc_state`
 *     / `set_osc_state`.
 *
 * It is not meant to be used directly.
 */
class OneSideContainer : public GenericContainer
{
    // TwoSidesContainer drives its two ends through the protected
    // `*_no_bus_tracking` mutators and the non-const result accessors below
    template<class T>
    friend class TwoSidesContainer;

    // regular implementation
    public:

        class OneSideInfo
        {
            public:
                // members
                // TODO add some const here (value should not be changed !) !!!
                int id;  // id of the generator
                std::string name;
                int sub_id;
                int pos_topo_vect;
                int node_id;  // node of the detailed topology (local to sub_id), -1 when none

                bool connected;
                int bus_id;

                bool has_res;
                real_type res_p_mw;
                real_type res_q_mvar;
                real_type res_v_kv;
                real_type res_theta_deg;

                OneSideInfo(const OneSideContainer & r_data_one_side, int my_id) noexcept:
                id(-1),
                name(""),
                sub_id(-1),
                pos_topo_vect(-1),
                node_id(-1),
                connected(false),
                bus_id(_deactivated_bus_id),
                has_res(false),
                res_p_mw(0.),
                res_q_mvar(0.),
                res_v_kv(0.),
                res_theta_deg(0.)
                {
                    if((my_id >= 0) && (my_id < r_data_one_side.nb()))
                    {
                        id = my_id;
                        if(r_data_one_side.names_.size()){
                            name = r_data_one_side.names_[my_id];
                        }
                        if(r_data_one_side.subid_.size()){
                            sub_id = r_data_one_side.subid_(my_id);
                        }
                        if(r_data_one_side.pos_topo_vect_.size()){
                            pos_topo_vect = r_data_one_side.pos_topo_vect_(my_id);
                        }
                        if(r_data_one_side.node_id_.size()){
                            node_id = r_data_one_side.node_id_(my_id);
                        }
                        connected = r_data_one_side.status_[my_id];
                        if(connected) bus_id = r_data_one_side.bus_id_[my_id].cast_int();

                        has_res = r_data_one_side.res_p_.size() > 0;
                        if(has_res)
                        {
                            res_p_mw = r_data_one_side.res_p_.coeff(my_id);
                            res_q_mvar = r_data_one_side.res_q_.coeff(my_id);
                            res_v_kv = r_data_one_side.res_v_.coeff(my_id);
                            res_theta_deg = r_data_one_side.res_theta_.coeff(my_id);
                        }
                    }
                }
        };
        using DataInfo = OneSideInfo;

    public:
        OneSideContainer() noexcept = default;
        ~OneSideContainer() noexcept override = default;

        // public generic API
        int nb() const { return static_cast<int>(bus_id_.size()); }
        GridModelBusId get_bus(int el_id) const {return _get_bus(el_id, status_, bus_id_);}

        tuple3d get_res() const {return tuple3d(res_p_, res_q_, res_v_);}
        tuple4d get_res_full() const {return tuple4d(res_p_, res_q_, res_v_, res_theta_);}
        
        Eigen::Ref<const RealVect> get_theta() const {return res_theta_;}
        const std::vector<bool>& get_status() const {return status_;}
        // substation of each element, as given by set_subid(); empty if set_subid() was never called
        const IntVect & get_subid() const {return subid_;}
        // position of each element in the grid2op topology vector, as given by
        // set_pos_topo_vect(); empty if set_pos_topo_vect() was never called
        const IntVect & get_pos_topo_vect() const {return pos_topo_vect_;}
        bool get_status(int el_id) const {return status_.at(el_id);}
        const GlobalBusIdVect & get_bus_id() const {return bus_id_;}
        Eigen::Ref<const IntVect> get_bus_id_numpy() const {
            return bus_id_.as_eigen();
        }
        // node of each element in the detailed topology, as given by set_node_id(); empty if
        // set_node_id() was never called
        const IntVect & get_node_id() const {return node_id_;}

    protected:
        /// one-sided: this element holds its own bus, and only while it is active
        void _contribute_to_buses(int el_id, SubstationContainer & substation,
                                  int sign, bool & crossed) const override {
            if(!status_[el_id]) return;                 // inactive: holds nothing
            const GlobalBusId my_bus = bus_id_(el_id);
            if(my_bus.cast_int() == _deactivated_bus_id) return;
            crossed |= (sign > 0) ? substation.bus_gained_element(my_bus)
                                  : substation.bus_lost_element(my_bus);
        }

        void _disconnect_if_not_in_main_component(std::vector<bool> & busbar_in_main_component, SubstationContainer & substation, DualAlgoControl & solver_control) override final {
            const int nb_el = nb();
            for(int el_id = 0; el_id < nb_el; ++el_id)
            {
                if(!status_[el_id]) continue;
                const GlobalBusId my_bus = bus_id_(el_id);
                if(!busbar_in_main_component[my_bus.cast_int()]){
                    deactivate(el_id, solver_control, substation);
                }
            }    
        }

    public:
        bool deactivate(int el_id, DualAlgoControl & solver_control,
                        SubstationContainer & substation) {
            // validate BEFORE _apply_and_track_buses: it asks contribute_to_buses for
            // the element's current contribution first, which indexes status_[el_id]
            // with an unchecked operator[] (a negative id wraps to a huge size_t).
            // The check inside *_no_bus_tracking is too late to stop that.
            _check_in_range(el_id, status_, "deactivate");
            bool res = false;
            _apply_and_track_buses(el_id, substation, solver_control,
                                   [&]{ res = deactivate_no_bus_tracking(el_id, solver_control); });
            return res;
        }
        bool reactivate(int el_id, DualAlgoControl & solver_control,
                        SubstationContainer & substation) {
            // validate BEFORE _apply_and_track_buses: it asks contribute_to_buses for
            // the element's current contribution first, which indexes status_[el_id]
            // with an unchecked operator[] (a negative id wraps to a huge size_t).
            // The check inside *_no_bus_tracking is too late to stop that.
            _check_in_range(el_id, status_, "reactivate");
            bool res = false;
            _apply_and_track_buses(el_id, substation, solver_control,
                                   [&]{ res = reactivate_no_bus_tracking(el_id, solver_control); });
            return res;
        }
        /**
         * The stored bus of a DISCONNECTED element set to -1 (no bus): what a converter
         * gives an element disconnected in its source grid, which `change_bus` cannot
         * write. Throws for a connected element. The counting bracket is kept, as for any
         * bus change, though a disconnected element holds no bus.
         */
        bool forget_bus(int el_id, DualAlgoControl & solver_control, SubstationContainer & substation) {
            _check_in_range(el_id, status_, "forget_bus");
            if(status_[el_id]){
                std::ostringstream exc_;
                exc_ << "forget_bus: element " << el_id << " is connected, it needs a bus.";
                throw std::runtime_error(exc_.str());
            }
            bool res = false;
            _apply_and_track_buses(el_id, substation, solver_control, [&]{
                res = change_bus_no_bus_tracking(el_id, GridModelBusId(_deactivated_bus_id), solver_control);
            });
            return res;
        }

    protected:
        /**
         * The same mutation WITHOUT touching the per-bus element counts.
         *
         * For a container that owns its own contribution (a load, a generator, an
         * HVDC converter station) this is only ever called through `deactivate`
         * above, which brackets it with the counting. TwoSidesContainer (a friend)
         * calls it directly: a line's two ends do NOT own their contribution --
         * `status_global_` gates it, and a side knows nothing about that -- so the
         * branch as a whole does the counting, once, around both sides. Letting
         * each side count here would decrement a bus the gate says the branch
         * never held.
         */
        bool deactivate_no_bus_tracking(int el_id, DualAlgoControl & solver_control) {
            // Debug-only: every caller is inside an _apply_and_track_buses bracket whose
            // public entry point (deactivate, deactivate_side_1, update_topo, ...) has
            // already raised for a bad el_id, and a throw from in here would be a throw
            // from inside the counting bracket -- which is what this whole layer exists
            // to avoid, and what an unwind edge through this header costs fillYbus.
            _check_in_range_internal(el_id, status_, "deactivate");
            if(!status_[el_id]) return false;  // already off: nothing changes, no flag to raise
            _on_deactivate(el_id, solver_control);
            status_[el_id] = false;
            return true;
        }
        /// change_bus WITHOUT touching the per-bus counts; see
        /// deactivate_no_bus_tracking for why TwoSidesContainer needs this.
        bool change_bus_no_bus_tracking(int el_id, GridModelBusId new_gridmodel_bus_id,
                                        DualAlgoControl & solver_control) {
            _check_in_range_internal(el_id, bus_id_, "change_bus");  // see deactivate_no_bus_tracking
            if(bus_id_(el_id) == new_gridmodel_bus_id) return false;  // same bus: nothing changes
            // notified BEFORE the write: a leaf may need the old bus (a generator
            // regulating its own bus moves its regulated bus along with it)
            _on_change_bus(el_id, new_gridmodel_bus_id, solver_control);
            bus_id_(el_id) = new_gridmodel_bus_id;
            return true;
        }
        bool reactivate_no_bus_tracking(int el_id, DualAlgoControl & solver_control) {
            _check_in_range_internal(el_id, status_, "reactivate");  // see deactivate_no_bus_tracking
            if(status_[el_id]) return false;  // already on
            _on_reactivate(el_id, solver_control);
            status_[el_id] = true;
            return true;
        }
        /**
         * Put terminal `el_id` on grid bus `bus`, whatever its state: reactivated if
         * it was off, moved if it was elsewhere. The one operation "connect this
         * terminal to that bus", shared by the topology vector (update_topo) and
         * the switch projection (set_terminal); WITHOUT counting, for the same
         * reason as the other `*_no_bus_tracking` mutators. Returns whether anything
         * changed. `nb_bus` bounds the bus id.
         */
        bool _connect_no_bus_tracking(int el_id, GridModelBusId bus, DualAlgoControl & solver_control, int nb_bus) {
            bool changed = reactivate_no_bus_tracking(el_id, solver_control);
            _check_new_bus_id(bus, nb_bus);
            changed = change_bus_no_bus_tracking(el_id, bus, solver_control) || changed;
            return changed;
        }
        /// is terminal `el_id` already exactly where `bus` says (on it, or off when
        /// `bus` is the disconnected marker)? What set_terminal skips.
        bool _terminal_already_at(int el_id, GridModelBusId bus) const {
            if(bus.cast_int() == _deactivated_bus_id) return !status_[el_id];
            return status_[el_id] && (bus_id_(el_id) == bus);
        }

    public:
        /**
         * Put terminal `el_id` where `bus` says: on that grid bus (reactivated if
         * needed, moved if needed), or off when `bus` is the disconnected marker
         * (deactivated; its last bus id is kept, as deactivate does). What the
         * projection of the switches onto the elements calls, once per terminal.
         *
         * A terminal already there is a no-op, and not even bracketed (a bus held by
         * this element alone would transiently hit 0 and report a crossing that
         * never happened). Otherwise ONE counting bracket around the whole change:
         * reactivating and moving a terminal is a single change of which bus it
         * holds. Returns whether anything changed.
         */
        bool set_terminal(int el_id, GridModelBusId bus, DualAlgoControl & solver_control,
                          SubstationContainer & substation) {
            // both checks BEFORE the bracket: a call the grid refuses must not touch
            // the counts (see deactivate / change_bus)
            _check_in_range(el_id, bus_id_, "set_terminal");
            const bool off = (bus.cast_int() == _deactivated_bus_id);
            if(!off) _check_new_bus_id(bus, substation.nb_bus());
            if(_terminal_already_at(el_id, bus)) return false;
            bool changed = false;
            _apply_and_track_buses(el_id, substation, solver_control, [&]{
                changed = off ? deactivate_no_bus_tracking(el_id, solver_control)
                              : _connect_no_bus_tracking(el_id, bus, solver_control, static_cast<int>(substation.nb_bus()));
            });
            return changed;
        }

    protected:

    public:
        /**
         * This function changes the bus. The bus_id is here given in the
         * "gridmodel" bus.
         *
         * Not the "solver" bus, nor the "substation" / "local" bus.
         */
        bool change_bus(
            int load_id,
            GridModelBusId new_gridmodel_bus_id,
            DualAlgoControl & solver_control,
            SubstationContainer & substation) {
                // validate load_id *before* dispatching: the hooks read bus_id_(load_id)
                // with an unchecked operator().
                _check_in_range(load_id, bus_id_, "change_bus");
                // and the BUS id too, before _apply_and_track_buses takes this
                // element's contribution away -- see _check_new_bus_id.
                _check_new_bus_id(new_gridmodel_bus_id, substation.nb_bus());
                // a move to the bus it is already on holds exactly the same bus
                // afterwards. Tracking it would take the contribution away and put
                // it straight back -- correct counts, but a bus that is alone would
                // transiently hit 0 and report a crossing that never happened,
                // costing a full rebuild. grid2op sends this every step.
                if(bus_id_(load_id) == new_gridmodel_bus_id) return false;
                bool res = false;
                _apply_and_track_buses(load_id, substation, solver_control, [&]{
                    res = change_bus_no_bus_tracking(load_id, new_gridmodel_bus_id, solver_control);
                });
                return res;
        }

    protected:
        // the voltage results are the same for every one-sided element (its bus'
        // voltage); the leaf only publishes p and q, through _compute_res_pq
        void _compute_results(const Eigen::Ref<const RealVect> & Va,
                              const Eigen::Ref<const RealVect> & Vm,
                              const Eigen::Ref<const CplxVect> & V,
                              const SolverBusIdVect & id_grid_to_solver,
                              const Eigen::Ref<const RealVect> & bus_vn_kv,
                              real_type sn_mva,
                              bool ac) override final
        {
            const int nb_els = nb();
            v_kv_theta_from_vpu(Va, Vm, status_, nb_els, bus_id_, id_grid_to_solver, bus_vn_kv,
                                res_v_, res_theta_);
            this->_compute_res_pq(Va, Vm, V, id_grid_to_solver, bus_vn_kv, sn_mva, ac);
        }

        void _reset_results() override final {
            reset_osc_results();
            _reset_extra_results();
        }
        // the results a leaf (or a mixin) adds to p, q, v and theta (a voltage source's status,
        // ...), set back to what they read before any solve; no-op by default
        virtual void _reset_extra_results() {}

    public:

        void set_pos_topo_vect(const Eigen::Ref<const IntVect> & pos_topo_vect)
        {
            check_size(pos_topo_vect, nb(), "pos_topo_vect");
            // The upper bound (dim_topo) is the sum of every topology-participating
            // container's element count, not just this one's -- it is not known here
            // (see update_topo(), which validates the full [0, dim_topo) range with
            // that context). A negative position, though, is never valid regardless of
            // dim_topo, so reject it immediately rather than only at the point of use.
            for(Eigen::Index i = 0; i < pos_topo_vect.size(); ++i){
                if(pos_topo_vect(i) < 0){
                    std::ostringstream exc_;
                    exc_ << "OneSideContainer::set_pos_topo_vect: element " << i
                         << " has a negative position in the topology vector ("
                         << pos_topo_vect(i) << ").";
                    throw std::out_of_range(exc_.str());
                }
            }
            pos_topo_vect_.array() = pos_topo_vect;
        }

        void set_subid(const Eigen::Ref<const IntVect> & subid)
        {
            check_size(subid, nb(), "subid");
            // The upper bound (n_sub) is owned by SubstationContainer, not available
            // here (see update_topo(), which validates the full [0, n_sub) range with
            // that context). A negative substation id, though, is never valid
            // regardless of n_sub, so reject it immediately.
            for(Eigen::Index i = 0; i < subid.size(); ++i){
                if(subid(i) < 0){
                    std::ostringstream exc_;
                    exc_ << "OneSideContainer::set_subid: element " << i
                         << " has a negative substation id (" << subid(i) << ").";
                    throw std::out_of_range(exc_.str());
                }
            }
            subid_.array() = subid;
        }

        /**
         * The connectivity node each terminal stands on in the detailed topology
         * of ITS substation (so a node id only means something together with
         * subid_), or -1 for a terminal the detailed topology does not describe.
         *
         * Like subid_, optional and range-checked later: the upper bound (the
         * substation's node count) lives in SubstationContainer, which check_grid()
         * has and this setter does not. Anything below -1 is never valid.
         */
        void set_node_id(const Eigen::Ref<const IntVect> & node_id)
        {
            check_size(node_id, nb(), "node_id");
            for(Eigen::Index i = 0; i < node_id.size(); ++i){
                if(node_id(i) < _deactivated_bus_id){
                    std::ostringstream exc_;
                    exc_ << "OneSideContainer::set_node_id: element " << i
                         << " has node id " << node_id(i) << "; it must be -1 (no node) or >= 0.";
                    throw std::out_of_range(exc_.str());
                }
            }
            node_id_ = node_id;
        }

    protected:
        /**
         * The position this element occupies in the grid2op topology vector, checked
         * against the length of the arrays that position is about to index.
         *
         * `pos_topo_vect_` indexes has_changed / new_values with an unchecked Eigen
         * operator(). check_grid() proves the stored positions form a permutation of
         * [0, dim_topo), but the set_pos_topo_vect() setters only check the vector's
         * *length*, not its values -- so a position written straight through a setter
         * (bypassing check_grid) would read past the caller arrays. Release wheels are
         * -O3 -DNDEBUG, so neither Eigen nor the STL catches it: validate here, which
         * every update_topo path goes through before indexing.
         */
        int checked_pos_topo_vect(int el_id, int nb_topo) const {
            const int el_pos = pos_topo_vect_(el_id);
            if((el_pos < 0) || (el_pos >= nb_topo)){
                std::ostringstream exc_;
                exc_ << "OneSideContainer::update_topo: element " << el_id << " has position "
                     << el_pos << " in the topology vector, out of range [0, " << nb_topo
                     << "). The stored pos_topo_vect is inconsistent (run check_grid()).";
                throw std::out_of_range(exc_.str());
            }
            return el_pos;
        }

        /**
         * Apply this element's entry of the grid2op topology vector, WITHOUT touching
         * the per-bus element counts. Returns whether anything actually changed.
         *
         * Same contract, and the same reason, as deactivate_no_bus_tracking: a line
         * END does not own its contribution -- `status_global_` gates it -- so when
         * this side belongs to a branch it is the BRANCH that brackets the whole
         * per-element update with the counting, once, around both sides *and*
         * `resolve_status` (which flips that very gate). A standalone container owns
         * its contribution and brackets this itself, in update_topo below.
         */
        bool update_topo_one_el_no_bus_tracking(
            int el_id,
            const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
            const Eigen::Ref<const Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> > & new_values,
            DualAlgoControl & solver_control,
            SubstationContainer & substations
        )
        {
            const int el_pos = checked_pos_topo_vect(el_id, static_cast<int>(has_changed.rows()));
            if(!has_changed(el_pos)) return false;
            LocalBusId new_bus = LocalBusId(new_values(el_pos));  // it is a LocalBusId
            if(new_bus.cast_int() < _deactivated_bus_id){
                // TODO DEBUG MODE: only check in debug mode
                std::ostringstream exc_;
                exc_ << "OneSideContainer::update_topo: bus id should be between -1 and ";
                exc_ << substations.nmax_busbar_per_sub();
                exc_ << " you provided ";
                exc_ << new_bus.cast_int();
                exc_ << ".";
                throw std::out_of_range(exc_.str());
            }
            if(new_bus.cast_int() > substations.nmax_busbar_per_sub()){
                // TODO DEBUG MODE: only check in debug mode
                std::ostringstream exc_;
                exc_ << "OneSideContainer::update_topo: bus id should be between -1 and ";
                exc_ << substations.nmax_busbar_per_sub();
                exc_ << " you provided ";
                exc_ << new_bus.cast_int();
                exc_ << ".";
                throw std::out_of_range(exc_.str());
            }

            if(new_bus.cast_int() > 0){
                // new bus is a real bus, so i need to make sure to have it turned on, and then change the bus
                if(subid_.size() == 0){
                    std::ostringstream exc_;
                    exc_ << "OneSideContainer::update_topo: cannot reconnect element " << el_id
                         << " to a bus: no substation id was ever set for this container "
                         << "(set_subid was never called).";
                    throw std::runtime_error(exc_.str());
                }
                // subid_ is only ever assigned by set_subid() (checked against nb() at the
                // time of the call) or set_osc_state(); neither is re-run when the container
                // is re-initialized with a different element count (init() does not touch
                // subid_), so a container whose element count grew after set_subid() was last
                // called leaves subid_ shorter than the CURRENT nb() -- indexing el_id below
                // would read past its end. Same class of bug _check_pos_topo_vect_filled()
                // already guards against for pos_topo_vect_ (its size() != nb() check); mirror
                // it here.
                if(subid_.size() != nb()){
                    std::ostringstream exc_;
                    exc_ << "OneSideContainer::update_topo: cannot reconnect element " << el_id
                         << " to a bus: subid_ has " << subid_.size() << " entries but this "
                         << "container currently has " << nb() << " elements (set_subid was "
                         << "called for a different element count -- call it again after "
                         << "re-initializing this container).";
                    throw std::runtime_error(exc_.str());
                }
                const int sub_id = subid_(el_id);
                // `sub_id` feeds local_to_gridmodel's arithmetic (sub_id + (busbar-1)*n_sub),
                // whose OUTPUT is bounds-checked before being stored as this element's bus id
                // -- but an out-of-range `sub_id` can still combine with a valid busbar to land
                // BY COINCIDENCE on another substation's legitimate bus id, silently reconnecting
                // this element to the WRONG bus instead of raising. set_subid() only rejects
                // negative ids (it has no access to n_sub); validate the full range here, where
                // `substations` gives us that context.
                if((sub_id < 0) || (sub_id >= substations.nb_sub())){
                    std::ostringstream exc_;
                    exc_ << "OneSideContainer::update_topo: element " << el_id
                         << " has substation id " << sub_id << ", out of range [0, "
                         << substations.nb_sub() << "). The stored subid is inconsistent "
                         << "(run check_grid()).";
                    throw std::out_of_range(exc_.str());
                }
                const GridModelBusId new_bus_backend = substations.local_to_gridmodel(sub_id, new_bus);
                // reactivate then move (eg reactivate_load + change_bus_load), the bus id
                // checked in between: exactly what a switch projection does too
                return _connect_no_bus_tracking(el_id, new_bus_backend, solver_control, static_cast<int>(substations.nb_bus()));
            } else if (new_bus.cast_int() == _deactivated_bus_id){
                // new bus is negative, we deactivate it
                // the bus is taken out of the system in GridModel.update_topo
                // and a bus is activated if (and only if) one element is connected to it.
                // I must not take `new_bus_backend` out of the system in this case !
                return deactivate_no_bus_tracking(el_id, solver_control);// eg deactivate_load(load_id);
            }
            return false;
        }

        /**
         * Only the values of "new_values" corresponding to "has_changed" == true are used.
         *
         * The bus labelling in "new_values" are local bus (between 1 and n_max_busbar_per_sub).
         */
    protected:
        std::vector<bool> _update_topo(
            const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
            const Eigen::Ref<const Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> > & new_values,
            DualAlgoControl & solver_control,
            SubstationContainer & substations
        ) override final
        {
            std::vector<bool> res(nb(), false);
            _check_pos_topo_vect_filled();
            const int nb_topo = static_cast<int>(has_changed.rows());
            for(int el_id = 0; el_id < nb(); ++el_id)
            {
                // an entry the caller did not touch mutates nothing, so it must not be
                // bracketed either: taking a contribution away and putting it straight
                // back leaves the counts right, but a bus held by this element alone
                // would transiently hit 0 and report a crossing that never happened.
                if(!has_changed(checked_pos_topo_vect(el_id, nb_topo))) continue;
                // ONE bracket for the whole entry: reactivating an element and then
                // moving it is a single change of which bus it holds, not two.
                _apply_and_track_buses(el_id, substations, solver_control, [&]{
                    res[el_id] = update_topo_one_el_no_bus_tracking(el_id, has_changed,
                                                                   new_values, solver_control,
                                                                   substations);
                });
            }
            return res;
        }

    public:
        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)

        using StateRes = std::tuple<
            std::vector<std::string>,
            std::vector<int>, // bus_id
            std::vector<bool>, // status
            bool,  // has subid info
            std::vector<int>,  // sub_id
            bool,  // has pos_topo_vect info
            std::vector<int>,  // pos_topo_vect
            bool,  // has node_id info (detailed topology)
            std::vector<int>  // node_id (local to the element's substation, -1 = none)
            >;
        enum StateResIdx {
            NAMES = 0,
            BUS_ID,
            STATUS,
            HAS_SUBID,
            SUBID,
            HAS_POS_TOPO_VECT,
            POS_TOPO_VECT,
            HAS_NODE_ID,
            NODE_ID,
            NB_ELEM
        };
        static_assert(std::tuple_size<StateRes>::value == StateResIdx::NB_ELEM,
                      "OneSideContainer::StateRes and StateResIdx do not match");

    protected:

        OneSideContainer::StateRes get_osc_state() const  // osc: one side element
        {
            std::vector<int> bus_id(bus_id_.to_int_vector());
            std::vector<bool> status = status_;
            bool has_subid_info = subid_.size();
            std::vector<int> subid(subid_.begin(), subid_.end());
            bool has_topo_vect_info = pos_topo_vect_.size() > 0;
            std::vector<int> pos_topo_vect(pos_topo_vect_.begin(), pos_topo_vect_.end());
            bool has_node_id_info = node_id_.size() > 0;
            std::vector<int> node_id(node_id_.begin(), node_id_.end());
            OneSideContainer::StateRes res(
                names_,
                bus_id,
                status,
                has_subid_info,
                subid,
                has_topo_vect_info,
                pos_topo_vect,
                has_node_id_info,
                node_id);
            return res;
        }

        void set_osc_state(OneSideContainer::StateRes & my_state)  // osc: one side element
        {
            // read data
            names_ = std::get<StateResIdx::NAMES>(my_state);
            std::vector<int> & bus_id = std::get<StateResIdx::BUS_ID>(my_state);
            std::vector<bool> & status = std::get<StateResIdx::STATUS>(my_state);
            bool has_subid_info = std::get<StateResIdx::HAS_SUBID>(my_state);
            bool has_topo_vect_info = std::get<StateResIdx::HAS_POS_TOPO_VECT>(my_state);
            bool has_node_id_info = std::get<StateResIdx::HAS_NODE_ID>(my_state);

            // check sizes
            size_t size = bus_id.size();
            if(names_.size() > 0) check_size(names_, size, "names");  // names are optional
            check_size(bus_id, size, "bus_id");
            check_size(status, size, "status");
            if(has_subid_info)
            {
                const std::vector<int> & subid = std::get<StateResIdx::SUBID>(my_state);
                check_size(subid, size, "subid");
                subid_ = IntVect::Map(subid.data(), subid.size());
            }
            if(has_topo_vect_info)
            {
                const std::vector<int> & topo_vect = std::get<StateResIdx::POS_TOPO_VECT>(my_state);
                check_size(topo_vect, size, "topo_vect");
                pos_topo_vect_ = IntVect::Map(topo_vect.data(), topo_vect.size());
            }
            if(has_node_id_info)
            {
                const std::vector<int> & node_id = std::get<StateResIdx::NODE_ID>(my_state);
                check_size(node_id, size, "node_id");
                node_id_ = IntVect::Map(node_id.data(), node_id.size());
            }
            else node_id_ = IntVect();

            // input data
            bus_id_ = GlobalBusIdVect(bus_id);
            status_ = status;
        }
        
        void init_osc(
            const Eigen::Ref<const Eigen::VectorXi> & els_bus_id
        )  // osc: one side container
        {
            bus_id_ = GlobalBusIdVect(els_bus_id);
            status_ = std::vector<bool>(els_bus_id.size(), true);
        }

        void set_osc_res_q(bool ac){
            const int nb_els = nb();
            if(ac){
                for(int el_id = 0; el_id < nb_els; ++el_id){
                    if(!status_[el_id]) res_q_[el_id] = 0.;
                }
            }
            else{
                // no q in DC mode
                for(int el_id = 0; el_id < nb_els; ++el_id) res_q_(el_id) = 0.;
            }
        }

        void reset_osc_results()
        {
            _reset_result(res_p_, nb());  // in MW
            _reset_result(res_q_, nb());  // in MVar
            _reset_result(res_v_, nb());  // in kV
            _reset_result(res_theta_, nb());  // in deg
        }

    protected:
        // ---- the leaf hooks --------------------------------------------------------
        // `_compute_res_pq`: publish res_p_ / res_q_ (res_v_ / res_theta_ are the
        // bus' and already written when this is called).
        virtual void _compute_res_pq(const Eigen::Ref<const RealVect> & /*Va*/,
                                     const Eigen::Ref<const RealVect> & /*Vm*/,
                                     const Eigen::Ref<const CplxVect> & /*V*/,
                                     const SolverBusIdVect & /*id_grid_to_solver*/,
                                     const Eigen::Ref<const RealVect> & /*bus_vn_kv*/,
                                     real_type /*sn_mva*/,
                                     bool /*ac*/) {}
        // Notifications, called by the `*_no_bus_tracking` mutators above once the
        // id is checked and the change is known to be real, and BEFORE the new
        // status / bus is written. Raise the AlgoControl flags the change
        // invalidates (see the note on the invalidation contract in Utils.hpp) --
        // forgetting one means a stale cache and a wrong answer, raising one too
        // many means a needless rebuild. Nothing else belongs here.
        virtual void _on_deactivate(int /*el_id*/, DualAlgoControl & /*solver_control*/) {}
        virtual void _on_reactivate(int /*el_id*/, DualAlgoControl & /*solver_control*/) {}
        virtual void _on_change_bus(int /*el_id*/, GridModelBusId /*new_bus_id*/, DualAlgoControl & /*solver_control*/) {}

    protected:
        // Whole-grid semantic validation (see GenericContainer::check_valid / LSGrid::check_grid).
        void _check_valid(int nb_bus,
                          int nb_sub,
                          const SubstationContainer & substations,
                          std::vector<int> & all_pos_topo_vect) const override
        {
            check_valid_osc(nb_bus, nb_sub, substations, all_pos_topo_vect, "element");
        }

    protected:
        void _check_pos_topo_vect_filled(){
            if((nb() > 0) && (pos_topo_vect_.size() == 0)){
                // TODO DEBUG MODE: only check in debug mode
                std::ostringstream exc_;
                exc_ << "update_topo: can only be used if the pos_topo_vect has been set.";
                throw std::runtime_error(exc_.str());
            }
            if(pos_topo_vect_.size() != nb()){
                // TODO DEBUG MODE: only check in debug mode
                std::ostringstream exc_;
                exc_ << "update_topo: pos_topo_vect_ has not the size of the number of elements: ";
                exc_ << pos_topo_vect_.size() << " vs " << nb() << " elements.";
                throw std::runtime_error(exc_.str());
            }
        }
    public:
        /**
         * Replace the published active power (MW, the container's own sign convention) by
         * `res_p_mw` where it is not NaN: the target an outer loop set for the unit, which the
         * grid's own target does not know about (see LSGrid::compute_results). Called right
         * after compute_results, before the slack's share is added. Ignored if the sizes differ.
         */
        void override_res_p(const std::vector<real_type> & res_p_mw){
            if(static_cast<Eigen::Index>(res_p_mw.size()) != res_p_.size()) return;
            for(std::size_t el_id = 0; el_id < res_p_mw.size(); ++el_id){
                if(!std::isnan(res_p_mw[el_id])) res_p_(static_cast<Eigen::Index>(el_id)) = res_p_mw[el_id];
            }
        }
        /// the same for the reactive power (MVar): the target Q that followed such a target
        void override_res_q(const std::vector<real_type> & res_q_mvar){
            if(static_cast<Eigen::Index>(res_q_mvar.size()) != res_q_.size()) return;
            for(std::size_t el_id = 0; el_id < res_q_mvar.size(); ++el_id){
                if(!std::isnan(res_q_mvar[el_id])) res_q_(static_cast<Eigen::Index>(el_id)) = res_q_mvar[el_id];
            }
        }

    protected:
        // same as get_bus, for an el_id one of our own loops produced (see _get_bus_internal)
        GridModelBusId get_bus_internal(int el_id) const {return _get_bus_internal(el_id, status_, bus_id_);}

        // writable results, for the branch that computes both of its ends' flows
        // itself (BranchContainer) rather than through _compute_res_pq
        Eigen::Ref<RealVect> get_res_theta() {return res_theta_;}
        Eigen::Ref<RealVect> get_res_p() {return res_p_;}
        Eigen::Ref<RealVect> get_res_q() {return res_q_;}
        Eigen::Ref<RealVect> get_res_v() {return res_v_;}

        // Range-checks bus_id_ / subid_ / pos_topo_vect_ for a grid with `nb_bus`
        // buses and `nb_sub` substations, and appends the (optional) pos_topo_vect
        // entries to `all_pos_topo_vect`. `el_name` is used only in error messages.
        // NB subid_ and pos_topo_vect_ are optional (may be empty) -- they are only
        // checked when populated.
        void check_valid_osc(int nb_bus,
                             int nb_sub,
                             const SubstationContainer & substations,
                             std::vector<int> & all_pos_topo_vect,
                             const std::string & el_name) const
        {
            const int nb_el = nb();
            // Both optional, and a container re-initialized with another element count
            // keeps the ones it had (init() does not touch them; update_topo rejects
            // the mismatch): range-check only the entries that exist, never read past
            // their end.
            const int nb_subid = static_cast<int>(subid_.size());
            const int nb_topo = static_cast<int>(pos_topo_vect_.size());
            const bool has_subid = nb_subid > 0;
            const bool has_node  = node_id_.size() > 0;        // optional
            // node_id_ (and subid_, which a node id is read together with) must cover
            // every element: a node id is meaningless without the substation it is
            // local to.
            if(has_node && (node_id_.size() != nb_el)){
                std::ostringstream exc_;
                exc_ << "LSGrid::check_grid: the " << el_name << " container has " << nb_el
                     << " elements but " << node_id_.size() << " node ids (set_node_id was "
                     << "called for a different element count).";
                throw std::runtime_error(exc_.str());
            }
            if(has_node && has_subid && (nb_subid != nb_el)){
                std::ostringstream exc_;
                exc_ << "LSGrid::check_grid: the " << el_name << " container has " << nb_el
                     << " elements but " << nb_subid << " substation ids (set_subid was "
                     << "called for a different element count), and its node ids are read "
                     << "together with them.";
                throw std::runtime_error(exc_.str());
            }
            for(int el_id = 0; el_id < nb_el; ++el_id)
            {
                const int bus = bus_id_(el_id).cast_int();
                const bool connected = status_[el_id];
                if((bus != _deactivated_bus_id) && ((bus < 0) || (bus >= nb_bus)))
                {
                    std::ostringstream exc_;
                    exc_ << "LSGrid::check_grid: " << el_name << " id " << el_id;
                    if(el_id < static_cast<int>(names_.size())) exc_ << " ('" << names_[el_id] << "')";
                    exc_ << " is on bus id " << bus << " which is out of range [0, " << nb_bus
                         << ") (only " << _deactivated_bus_id << " is allowed, meaning disconnected).";
                    throw std::out_of_range(exc_.str());
                }
                if(connected)
                {
                    if(bus == _deactivated_bus_id)
                    {
                        std::ostringstream exc_;
                        exc_ << "LSGrid::check_grid: " << el_name << " id " << el_id
                             << " is marked as connected (its status is true) but its bus id is "
                             << _deactivated_bus_id << " (meaning disconnected).";
                        throw std::runtime_error(exc_.str());
                    }
                    // NB there is no "... and its bus must be active" check here any
                    // more. A bus is active iff an element holds it, and an active
                    // element on bus `bus` IS one such element, so the condition was
                    // a tautology: it could only ever fire when the per-bus counts
                    // had not been established yet, which says nothing about the
                    // grid. What it used to catch -- a saved bus-status vector
                    // contradicting the elements -- cannot be expressed any more.
                }
                if(el_id < nb_subid)
                {
                    const int sub = subid_(el_id);
                    if((sub < 0) || (sub >= nb_sub))
                    {
                        std::ostringstream exc_;
                        exc_ << "LSGrid::check_grid: " << el_name << " id " << el_id
                             << " has substation id " << sub << " out of range [0, " << nb_sub << ").";
                        throw std::out_of_range(exc_.str());
                    }
                }
                if(el_id < nb_topo)
                {
                    const int pos = pos_topo_vect_(el_id);
                    if(pos < 0)
                    {
                        std::ostringstream exc_;
                        exc_ << "LSGrid::check_grid: " << el_name << " id " << el_id
                             << " has a negative position in the topology vector (" << pos << ").";
                        throw std::out_of_range(exc_.str());
                    }
                    all_pos_topo_vect.push_back(pos);
                }
                if(has_node)
                {
                    // a node id is local to the element's substation: it needs one,
                    // and the substation needs a detailed topology holding that node
                    const int node = node_id_(el_id);
                    if(node == _deactivated_bus_id) continue;  // not described: fine
                    if(node < 0)
                    {
                        std::ostringstream exc_;
                        exc_ << "LSGrid::check_grid: " << el_name << " id " << el_id
                             << " has node id " << node << "; it must be -1 (no node) or >= 0.";
                        throw std::out_of_range(exc_.str());
                    }
                    if(!has_subid)
                    {
                        std::ostringstream exc_;
                        exc_ << "LSGrid::check_grid: " << el_name << " id " << el_id
                             << " stands on node " << node << " of the detailed topology but has no "
                             << "substation id (a node id is local to a substation: set_subid first).";
                        throw std::runtime_error(exc_.str());
                    }
                    if(!substations.has_detailed_topology())
                    {
                        std::ostringstream exc_;
                        exc_ << "LSGrid::check_grid: " << el_name << " id " << el_id
                             << " stands on node " << node << " but the grid has no detailed "
                             << "topology (see init_detailed_topology).";
                        throw std::runtime_error(exc_.str());
                    }
                    const int sub = subid_(el_id);  // already range-checked above
                    const int nb_nodes = substations.topology(sub).nb_nodes();
                    if(node >= nb_nodes)
                    {
                        std::ostringstream exc_;
                        exc_ << "LSGrid::check_grid: " << el_name << " id " << el_id
                             << " stands on node " << node << " of substation " << sub
                             << ", which only has " << nb_nodes << " node(s).";
                        throw std::out_of_range(exc_.str());
                    }
                }
            }
        }

    protected:
        // physical properties

        // data for grid2op compat
        IntVect subid_;
        IntVect pos_topo_vect_;
        // detailed topology: the node (local to subid_) each terminal stands on,
        // -1 when not described. Optional, like subid_.
        IntVect node_id_;

        // input data
        GlobalBusIdVect bus_id_;
        std::vector<bool> status_;

        //output data
        RealVect res_p_;  // in MW
        RealVect res_q_;  // in MVar
        RealVect res_v_;  // in kV
        RealVect res_theta_;  // in degree
};


} // namespace ls2g

#endif  //ONE_SIDE_CONTAINER_H
