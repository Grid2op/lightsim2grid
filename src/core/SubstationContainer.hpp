// Copyright (c) 2025-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef SUBSTATIONCONTAINER_H
#define SUBSTATIONCONTAINER_H

#include <iostream>
#include <cassert>
#include <vector>
// #include <set>
#include <stdio.h>
#include <cstdint> // for int32, int64
#include <limits>
#include <chrono>
#include <cmath>  // for PI, std::abs
#include <sstream>
#include <stdexcept>

#include "Utils.hpp"
#include "BaseConstants.hpp"
#include "SubstationTopology.hpp"
#include "element_container/Container_IteratorUtils.hpp"

// eigen is necessary to easily pass data from numpy to c++ without any copy.
// and to optimize the matrix operations
#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"
#include "Eigen/SparseLU"

namespace ls2g {


class SubstationContainer;
class SwitchContainer;
class BusbarSectionContainer;

class SubstationInfo
{
    public:
        int id;
        std::string name;
        int nb_max_busbars;
        real_type vn_kv;

        // detailed topology of this substation (0 / -1 when the grid has none):
        // its node, switch and busbar-section counts, and where its switches and
        // busbar sections start in the grid-wide numbering
        TopologyKind topology_kind;  // BUS_BREAKER when the grid has none
        int nb_nodes;
        int nb_switches;
        int nb_busbar_sections;
        int first_node;
        int first_switch;
        int first_busbar_section;

        inline SubstationInfo(const SubstationContainer & r_data, int my_id);
};

class LS2G_API SubstationContainer final : public IteratorAdder<SubstationContainer, SubstationInfo>
{
    friend class SubstationInfo;

    public:
        using DataInfo = SubstationInfo;
        
    public:

        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)

        using StateRes = std::tuple<
            int,  // n_sub_
            int,  // nmax_busbar_per_sub
            // sub_vn_kv_: OPTIONAL, and empty in practice on every grid produced
            // today. It is only ever filled by init_sub() / the two-argument
            // constructor, neither of which is called anywhere (the live path is
            // the default constructor + init_bus(), which fills bus_vn_kv_ only),
            // and nothing reads it back. It is therefore NOT valid to require it
            // whenever bus_vn_kv_ is set: doing so rejects every grid built by
            // init_from_pandapower / _pypowsybl / _matpower / _powermodels, and
            // every already-saved binary file -- including this repo's own
            // format-4 compatibility fixture (tests/binary_format_fixture).
            std::vector<real_type>, // sub_vn_kv_ (optional, see above)
            // NB there is no bus-status slot here. Whether a bus is in the solved
            // system is not independent state: it is `nb_elements_per_bus_[b] > 0`,
            // and that is recounted from the elements -- whose status IS serialized
            // -- as soon as a restored grid is used. Serializing it would be
            // serializing a cache of something already in the file, with a way for
            // a crafted file to make the two disagree.
            std::vector<real_type>,  // bus_vn_kv_;
            std::vector<std::string>,  // sub_names_
            std::vector<real_type>,  // bus_vmin_kv_ (optional, empty if unset)
            std::vector<real_type>,  // bus_vmax_kv_ (optional, empty if unset)
            // the detailed topology: one entry per substation, or empty when the
            // grid has none (see has_detailed_topology). Local to each substation;
            // the grid-wide offsets are derived from it, not stored.
            std::vector<SubstationTopology::StateRes>,
            // the busbar sections of a grid without detailed topology (see
            // init_busbar_sections): substation, grid bus (-1: none), name (optional)
            std::vector<int>,
            std::vector<int>,
            std::vector<std::string>
            >;

        int nb() const {return n_sub_;}

        SubstationContainer::StateRes get_state() const;
        void set_state(SubstationContainer::StateRes & my_state);

        /**
         * Whole-container consistency validation, the substation half of
         * LSGrid::check_grid() (see there). set_state() already enforces this on
         * anything coming from a pickle / a binary file; this is what covers a
         * container reached the other way -- built element by element through the
         * python API, or mutated afterwards. Throws std::runtime_error, returns
         * normally for a consistent container.
         */
        void check_valid() const;

        // fast binary serialization (additive alternative to pickle, see BinaryArchive.hpp)
        void save_binary(const std::string & path, bool atomic = true) const;
        static SubstationContainer load_binary(const std::string & path);
        static const char * binary_type_tag() { return "SubstationContainer"; }  // written into / checked against the binary file header

        SubstationContainer() noexcept:
            n_sub_(-1), 
            nmax_busbar_per_sub_(-1),
            n_bus_max_(-1){}
            
        SubstationContainer(int n_sub, int nmax_busbar_per_sub) noexcept:
            n_sub_(n_sub),
            nmax_busbar_per_sub_(nmax_busbar_per_sub),
            n_bus_max_(n_sub * nmax_busbar_per_sub),
            sub_vn_kv_(n_sub),
            nb_elements_per_bus_(n_bus_max_, 0),
            bus_vn_kv_(n_bus_max_){}
            
        ~SubstationContainer() noexcept = default;

        /// \deprecated no-op, see the note above disconnect_all_buses()
        void reset_bus_status(){ }

        void init_sub(const Eigen::Ref<const RealVect> & sub_vn_kv){
            if((n_sub_ <= 0) || (nmax_busbar_per_sub_ <= 0)){
                throw std::runtime_error("SubstationContainer::init_sub: the substations must be declared "
                                         "first (see init_bus / the two-argument constructor).");
            }
            if(sub_vn_kv.size() != n_sub_){
                throw std::range_error("SubstationContainer::init_sub: sub_vn_kv should have the size of the number of substations on the grid.");
            }
            // positivity + no int overflow, same guarantee as init_bus: `i + j * n_sub_`
            // below is int arithmetic
            const int nb_bus_checked = checked_nb_bus(n_sub_, nmax_busbar_per_sub_, "SubstationContainer::init_sub");
            // Both destinations are written with an unchecked operator[] below, and
            // neither is guaranteed to be sized yet: only the two-argument
            // constructor sizes sub_vn_kv_, and the live construction path is the
            // default constructor followed by init_bus(), which leaves sub_vn_kv_
            // EMPTY. Writing n_sub_ doubles into it would be an out-of-bounds heap
            // write. Size both here instead of assuming.
            if(sub_vn_kv_.size() != n_sub_) sub_vn_kv_ = RealVect::Zero(n_sub_);
            if(bus_vn_kv_.size() != nb_bus_checked) bus_vn_kv_ = RealVect::Zero(nb_bus_checked);
            for(int i = 0; i < n_sub_; ++i){
                // store substation vn kv
                sub_vn_kv_[i] = sub_vn_kv[i];
                for(int j = 0; j < nmax_busbar_per_sub_; ++j){
                    // store the buses vn kv, for all buses
                    bus_vn_kv_[i + j * n_sub_] = sub_vn_kv[i];
                }
            }

        }

        void init_sub_names(const std::vector<std::string> & sub_names){
            if(sub_names.size() != static_cast<size_t>(n_sub_)){
                throw std::runtime_error("Wrong number of substation when setting their names.");
            }
            sub_names_ = sub_names;
        }
        const std::vector<std::string> & get_sub_names() const {
            return sub_names_;
        }

        // return the number of substations on the grid
        int nb_sub() const {return n_sub_;}

        // return the maximum number of possible buses on the grid
        size_t nb_bus() const {return bus_vn_kv_.size();}
        
        /**
         * How many buses are in the solved system, ie hold at least one element.
         *
         * Maintained, not counted: `bus_gained_element` / `bus_lost_element` move it
         * by one on the crossings they already detect, so this is a read of one
         * integer rather than the walk of a whole vector it used to be.
         */
        size_t nb_connected_bus() const {return nb_connected_bus_;}

        
        int nmax_busbar_per_sub() const {return nmax_busbar_per_sub_;}

        Eigen::Ref<const RealVect> get_bus_vn_kv() const {return bus_vn_kv_;}

        // per-bus min/max operating voltage (kV), optional: empty if never set (e.g. pandapower-origin grids)
        void init_bus_voltage_limits(const Eigen::Ref<const RealVect> & bus_vmin_kv, const Eigen::Ref<const RealVect> & bus_vmax_kv){
            if(static_cast<size_t>(bus_vmin_kv.size()) != nb_bus()){
                throw std::runtime_error("SubstationContainer::init_bus_voltage_limits: bus_vmin_kv does not have the proper size.");
            }
            if(static_cast<size_t>(bus_vmax_kv.size()) != nb_bus()){
                throw std::runtime_error("SubstationContainer::init_bus_voltage_limits: bus_vmax_kv does not have the proper size.");
            }
            // NB: a band is NOT required to bracket the bus nominal voltage. Real IIDM data
            // does violate it (a 380 kV level declared with an operating range of
            // [390, 450] kV is ordinary practice on the European 400 kV network, and shows
            // up on real data), so rejecting it here would refuse to load perfectly usable
            // grids. ContingencyAnalysis's `violation_threshold` copes by clamping its
            // interpolation anchor into [vmin, vmax] instead -- see check_bus_voltage_violations.
            bus_vmin_kv_ = bus_vmin_kv;
            bus_vmax_kv_ = bus_vmax_kv;
        }
        Eigen::Ref<const RealVect> get_bus_vmin_kv() const {return bus_vmin_kv_;}
        Eigen::Ref<const RealVect> get_bus_vmax_kv() const {return bus_vmax_kv_;}

        /**
         * Is this bus in the solved system?
         *
         * There is one answer, and it is the element count: a bus is connected iff
         * at least one element holds it. This used to read a separate
         * `std::vector<bool> bus_status_` that had to be rebuilt from the elements
         * to stay true, and that could be -- and was -- set by hand to something the
         * elements contradicted. Nothing states it twice any more.
         */
        bool is_bus_connected(const GridModelBusId & global_bus_id) const {
            return nb_elements_per_bus_[global_bus_id.cast_int()] > 0;
        }
        bool is_bus_connected(int sub_id, const LocalBusId & local_bus_id) const {
            const GridModelBusId bus = local_to_gridmodel(sub_id, local_bus_id);
            // the "disconnected" sentinel is not a bus and must not index anything
            if(bus.cast_int() == BaseConstants::_deactivated_bus_id) return false;
            return is_bus_connected(bus);
        }

        /**
         * `n_sub * nmax_busbar_per_sub` -- the total bus count -- computed safely.
         *
         * Both factors reach us from outside the C++ core (init_bus / init_sub
         * arguments, or a pickle / binary file via set_state), and the product is
         * stored in an `int` (n_bus_max_) and used in `int` index arithmetic
         * (`i + j * n_sub`). Computing it directly overflows for large inputs, which
         * is UB and yields a negative bus count. Do the multiplication in 64 bits and
         * refuse anything that does not fit, so no caller has to remember to.
         * `caller` only names the function in the error message.
         */
        static int checked_nb_bus(int n_sub, int nmax_busbar_per_sub, const char * caller)
        {
            if(n_sub <= 0){
                std::ostringstream exc_;
                exc_ << caller << ": the number of substations must be strictly positive, got "
                     << n_sub << " (it is also used as a modulo divisor in sub_id_of_bus, so 0 "
                     << "would be a division by zero).";
                throw std::runtime_error(exc_.str());
            }
            if(nmax_busbar_per_sub <= 0){
                std::ostringstream exc_;
                exc_ << caller << ": the maximum number of busbars per substation must be strictly "
                     << "positive, got " << nmax_busbar_per_sub << ".";
                throw std::runtime_error(exc_.str());
            }
            const std::int64_t total = static_cast<std::int64_t>(n_sub) *
                                       static_cast<std::int64_t>(nmax_busbar_per_sub);
            if(total > static_cast<std::int64_t>(std::numeric_limits<int>::max())){
                std::ostringstream exc_;
                exc_ << caller << ": n_sub (" << n_sub << ") * nmax_busbar_per_sub ("
                     << nmax_busbar_per_sub << ") = " << total << " buses, which does not fit in the "
                     << "int used to index them.";
                throw std::runtime_error(exc_.str());
            }
            return static_cast<int>(total);
        }

        /**
         * Every bus nominal voltage must be a finite, strictly positive number.
         *
         * NB this is deliberately only about `bus_vn_kv_` / `sub_vn_kv_`, never about
         * bus_vmin_kv_ / bus_vmax_kv_: those use NaN as the documented "no limit set
         * for this bus" sentinel. Same reason the element-level finiteness checks were
         * dropped earlier (non-finite thermal limits / reactive bounds are legitimate
         * sentinels on real grids) -- a NOMINAL voltage has no such convention, 0 or a
         * negative value is simply meaningless and would silently produce nonsense
         * per-unit conversions (v_kv_theta_from_vpu multiplies by it).
         */
        void check_vn_kv_positive() const
        {
            const auto check_one = [](real_type v, int id, const char * what){
                if(!std::isfinite(v) || (v <= 0.)){
                    std::ostringstream exc_;
                    exc_ << "SubstationContainer: " << what << " " << id << " has a nominal voltage of "
                         << v << " kV; it must be a finite, strictly positive number.";
                    throw std::runtime_error(exc_.str());
                }
            };
            for(Eigen::Index i = 0; i < bus_vn_kv_.size(); ++i) check_one(bus_vn_kv_(i), static_cast<int>(i), "bus");
            for(Eigen::Index i = 0; i < sub_vn_kv_.size(); ++i) check_one(sub_vn_kv_(i), static_cast<int>(i), "substation");
        }

        void init_bus(int n_sub, int nmax_busbar_per_sub, const Eigen::Ref<const RealVect> & bus_vn_kv)
        {
            // positivity + no int overflow on n_sub * nmax_busbar_per_sub
            const int nb_bus_total = checked_nb_bus(n_sub, nmax_busbar_per_sub, "Substation::init_bus");
            if(bus_vn_kv.size() != nb_bus_total){
                std::ostringstream exc_;
                exc_ << "Substation::init_bus: ";
                exc_ << "your model counts ";
                exc_ << n_sub_  << " substations and ";
                exc_ << nmax_busbar_per_sub_  << " maximum busbars per substation. But you provided a bus_vn_kv with ";
                exc_ << bus_vn_kv.size() << " elements.";
                exc_ << "Both should match.";
                throw std::runtime_error(exc_.str());
            }

            n_sub_ = n_sub;
            nmax_busbar_per_sub_ = nmax_busbar_per_sub;
            bus_vn_kv_ = bus_vn_kv;  // base_kv
            fixed_bbs_sub_.clear();  // sections of the previous substations
            fixed_bbs_bus_.clear();
            fixed_bbs_names_.clear();

            // no bus holds anything yet, and nothing has counted: the elements are
            // declared after this, and LSGrid::init_bus_status() counts them
            reset_bus_element_counts();

            // check that a "substation" always has the same vn_kv for all of its buses
            check_bus_vn_kv_uniform_per_sub();
            check_vn_kv_positive();
        }

        /**
         * Every bus of a substation carries that substation's nominal voltage.
         *
         * With `n` = n_sub_ and `k` = nmax_busbar_per_sub_, the buses of substation
         * `I` are the ids `I, I + n, I + 2n, ..., I + (k-1)n` -- so the invariant is
         *
         *     for all 0 <= i < n, for all 0 <= j < k:  bus_vn_kv[i] == bus_vn_kv[i + j*n]
         *
         * and that is exactly the loop below, written as plain index arithmetic on
         * bus_vn_kv_ (the stride is `n`, NOT 1 and not `k`: consecutive entries of
         * bus_vn_kv_ are different SUBSTATIONS, which is why eg the case14 fixture
         * legitimately has bus_vn_kv_[4] == 138 next to bus_vn_kv_[5] == 20).
         *
         * NB this used to be expressed via local_to_gridmodel(sub_id, LocalBusId(..)),
         * which is where it went wrong: LocalBusId is 1-based (bus id ==
         * `sub_id + (local_bus_id - 1) * n`), and the loop ran local ids `[1, k)`, so
         * it opened by comparing bus `i` with itself and stopped one busbar short.
         * At the usual k == 2 that compared bus `i` to bus `i` and checked nothing at
         * all -- the invariant was silently unenforced on every path.
         */
        void check_bus_vn_kv_uniform_per_sub() const
        {
            const int n = n_sub_;
            const int k = nmax_busbar_per_sub_;
            for(int i = 0; i < n; ++i){
                const real_type ref_vn_kv = bus_vn_kv_(i);
                for(int j = 1; j < k; ++j)
                {
                    const int bus_id = i + j * n;
                    const real_type this_bus_vn_kv = bus_vn_kv_(bus_id);
                    if(std::abs(this_bus_vn_kv - ref_vn_kv) > BaseConstants::_tol_equal_float){
                        std::ostringstream exc_;
                        exc_ << "SubstationContainer: each bus of a substation must have the same nominal "
                             << "voltage. Substation " << i << " has " << ref_vn_kv
                             << " kV on bus id " << i << " but " << this_bus_vn_kv
                             << " kV on bus id " << bus_id << " (its busbar " << (j + 1) << ").";
                        throw std::runtime_error(exc_.str());
                    }
                }
            }
        }
        // ---- per-bus element count ---------------------------------------------
        /**
         * How many elements currently hold each bus alive.
         *
         * DERIVED state, deliberately absent from StateRes: it is a function of the
         * elements, so it is recomputed (recompute_bus_element_counts, driven by
         * LSGrid) rather than serialized. That is also the recovery path -- if the
         * incremental bookkeeping ever drifts, any rebuild restores it from the
         * elements themselves.
         *
         * A bus is in the solved system iff its count is non-zero, so the two
         * transitions that matter are 0 -> 1 and 1 -> 0: those, and only those,
         * change the DIMENSION of the system and renumber every bus after them.
         * `bus_gained_element` / `bus_lost_element` report exactly that; what the
         * caller does with it (raising `tell_dimension_changed`) is the caller's
         * business, and nothing else about the change flags is decided here.
         */
        const std::vector<std::size_t> & get_nb_elements_per_bus() const {return nb_elements_per_bus_;}

        /**
         * Have the counts been established from the elements at least once?
         *
         * They start at zero on a grid that has only just been built, which is
         * indistinguishable from "every bus is empty" -- so until something has
         * counted, tracking a decrement would underflow on the first
         * `deactivate_load(...)`. Tracking is therefore inert until then, and
         * `recompute_bus_element_counts()` is what turns it on. That is not a
         * special case bolted on: it is the same "recount whenever there is no
         * cache to protect" rule that makes drift unable to outlive an
         * invalidation, applied to the moment before the first powerflow.
         */
        bool bus_counts_ready() const {return bus_counts_ready_;}
        void mark_bus_counts_ready(){bus_counts_ready_ = true;}

        /**
         * One more element holds `global_bus_id`; true iff it just crossed 0 -> 1.
         *
         * The crossing is also where `nb_connected_bus_` is kept up: a bus is in the
         * solved system iff its count is non-zero, so the size of that system can
         * only change at the two crossings -- which is why nothing has to count
         * buses, ever.
         */
        bool bus_gained_element(const GlobalBusId & global_bus_id){
            if(!bus_counts_ready_) return false;
            const std::size_t idx = static_cast<std::size_t>(global_bus_id.cast_int());
            if(++nb_elements_per_bus_[idx] != 1) return false;
            ++nb_connected_bus_;   // 0 -> 1: the bus enters the solved system
            return true;
        }
        /// one fewer element holds `global_bus_id`; true iff it just crossed 1 -> 0
        bool bus_lost_element(const GlobalBusId & global_bus_id){
            if(!bus_counts_ready_) return false;
            const std::size_t idx = static_cast<std::size_t>(global_bus_id.cast_int());
            // a count that would go negative means an element was removed twice, ie
            // the bookkeeping has drifted. Not something to paper over silently.
            assert(nb_elements_per_bus_[idx] > 0 &&
                   "SubstationContainer::bus_lost_element: count already 0 -- an element "
                   "was removed from this bus twice, the incremental counts have drifted");
            if(--nb_elements_per_bus_[idx] != 0) return false;
            assert(nb_connected_bus_ > 0 && "SubstationContainer::bus_lost_element: "
                   "the connected-bus count has drifted");
            --nb_connected_bus_;   // 1 -> 0: the bus leaves it
            return true;
        }
        /**
         * Re-establish `nb_connected_bus_` from the counts. O(nb_bus), and only ever
         * run right after a from-scratch recount (see
         * LSGrid::recompute_bus_element_counts) -- the crossings keep it exact from
         * then on.
         */
        void recount_connected_buses(){
            nb_connected_bus_ = 0;
            for(const std::size_t nb_el : nb_elements_per_bus_) if(nb_el > 0) ++nb_connected_bus_;
        }

        /**
         * Debug-only invariant: the maintained `nb_connected_bus_` is what a fresh
         * count of the non-empty buses would give. Checked by the C++ suite (which
         * CI runs under ASan / UBSan / valgrind) rather than left as a comment.
         */
        bool connected_bus_count_is_exact() const {
            std::size_t expected = 0;
            for(const std::size_t nb_el : nb_elements_per_bus_) if(nb_el > 0) ++expected;
            return expected == nb_connected_bus_;
        }

        /// back to "nothing holds any bus", ready to be recounted from the elements
        void reset_bus_element_counts(){
            nb_elements_per_bus_.assign(nb_bus(), 0);
            nb_connected_bus_ = 0;
            bus_counts_ready_ = false;   // re-established by recompute_bus_element_counts()
        }

        /**
         * Which buses are in the solved system, as a `std::vector<bool>` indexed by
         * grid bus id.
         *
         * Built on demand from the element counts, not stored: `is_bus_connected` is
         * the O(1) form and is what the C++ core uses. This exists because the
         * pandapower backend wants the whole picture at once, and it returns BY VALUE
         * for that reason -- the old reference into a member is gone along with the
         * member.
         */
        std::vector<bool> get_bus_status() const {
            std::vector<bool> res(nb_elements_per_bus_.size(), false);
            for(std::size_t i = 0; i < nb_elements_per_bus_.size(); ++i) res[i] = (nb_elements_per_bus_[i] > 0);
            return res;
        }

        // ---- deprecated: setting a bus's status by hand ------------------------
        // A bus is in the solved system iff an element holds it. There is no second
        // switch, so these five have nothing left to set and are no-ops kept for
        // source compatibility. They were already very close to inert: whatever they
        // wrote, the next powerflow rebuilt the status from the elements and threw it
        // away, which is why turning them into no-ops changes no answer. Disconnect
        // the ELEMENTS on a bus instead -- that is what "this bus is out of service"
        // has always actually meant here.
        void disconnect_all_buses(){ }
        void reconnect_bus(const GridModelBusId& /*global_bus_id*/){ }
        void reconnect_bus(int /*sub_id*/, const LocalBusId & /*local_bus_id*/){ }
        void disconnect_bus(const GridModelBusId & /*global_bus_id*/){ }
        void disconnect_bus(int /*sub_id*/, const LocalBusId & /*local_bus_id*/){ }
        GridModelBusId local_to_gridmodel(int sub_id, const LocalBusId & local_bus_id) const{
            if(local_bus_id.cast_int() == BaseConstants::_deactivated_bus_id){
                return GlobalBusId(BaseConstants::_deactivated_bus_id);
            }
            if(local_bus_id.cast_int() == 0){
                // TODO DEBUG MODE: only check in debug mode
                std::ostringstream exc_;
                exc_ << "SubstationContainer::local_to_gridmodel at this stage, local_bus_id should not be 0.";
                exc_ << " A local_bus_id should be either -1 (for disconnected) or between 1 and n_bus_max_per_sub";
                throw std::runtime_error(exc_.str());
            }
            if(local_bus_id.cast_int() > nmax_busbar_per_sub_){
                // TODO DEBUG MODE: only check in debug mode
                std::ostringstream exc_;
                exc_ << "SubstationContainer::local_to_gridmodel at this stage, ";
                exc_ << "local_bus_id should be < ";
                exc_ << nmax_busbar_per_sub_ << "(nmax_busbar_per_sub, max number of buses per substations) ";
                exc_ << "But you provided " << local_bus_id.cast_int();
                throw std::runtime_error(exc_.str());
            }

            return GridModelBusId(sub_id + (local_bus_id.cast_int() - 1) * n_sub_);
        }

        // reverse of local_to_gridmodel: a gridmodel bus id `sub_id + (local_bus_id - 1) * n_sub_`
        // is on local busbar `bus / n_sub_ + 1`; a deactivated bus stays deactivated (-1).
        LocalBusId gridmodel_to_local(const GridModelBusId & gridmodel_bus_id) const {
            if(gridmodel_bus_id.cast_int() == BaseConstants::_deactivated_bus_id){
                return LocalBusId(BaseConstants::_deactivated_bus_id);
            }
            return LocalBusId(gridmodel_bus_id.cast_int() / n_sub_ + 1);
        }

        // reverse of local_to_gridmodel's substation part: a gridmodel bus id is laid out as
        // `sub_id + (local_bus_id - 1) * n_sub_`, so `% n_sub_` recovers the substation id
        // regardless of which local busbar the bus is.
        int sub_id_of_bus(int gridmodel_bus_id) const {
            return gridmodel_bus_id % n_sub_;
        }

        // ---- detailed topology (switches inside each substation) --------------
        /**
         * One SubstationTopology per substation, or none at all: a grid either
         * describes its switches for every substation or for no substation (a
         * substation with nothing to describe has a topology with zero nodes).
         *
         * Everything inside a SubstationTopology is local to its substation. The
         * grid-wide ids the python surface uses -- "switch 1234", "node 56" -- are
         * a numbering of those local ids in substation order, held in the
         * `*_offset_` vectors below and derived from the topologies, never stored.
         */
        bool has_detailed_topology() const { return !topologies_.empty(); }
        /**
         * Declare the detailed topology of every substation at once: exactly
         * `nb_sub()` entries, in substation order. Validated first (every entry's
         * own check_valid), so a rejected call leaves the container untouched.
         * An empty vector clears it.
         */
        void init_detailed_topology(std::vector<SubstationTopology> topologies);
        void clear_detailed_topology();
        const SubstationTopology & topology(int sub_id) const;  // range-checked
        SubstationTopology & topology(int sub_id);              // range-checked

        // grid-wide counts (0 without detailed topology)
        int nb_nodes() const { return topologies_.empty() ? 0 : node_offset_.back(); }
        int nb_switches() const { return topologies_.empty() ? 0 : switch_offset_.back(); }
        int nb_busbar_sections() const { return topologies_.empty() ? static_cast<int>(fixed_bbs_sub_.size()) : bbs_offset_.back(); }
        // where a substation's local ids start in the grid-wide numbering
        int first_node(int sub_id) const { return node_offset_[static_cast<std::size_t>(_checked_sub_id(sub_id, "first_node"))]; }
        int first_switch(int sub_id) const { return switch_offset_[static_cast<std::size_t>(_checked_sub_id(sub_id, "first_switch"))]; }
        int first_busbar_section(int sub_id) const { return bbs_offset_[static_cast<std::size_t>(_checked_sub_id(sub_id, "first_busbar_section"))]; }
        // a grid-wide switch / busbar-section id, resolved to (substation, local id)
        int switch_sub(int switch_id) const { return switch_sub_[static_cast<std::size_t>(_checked_switch_id(switch_id, "switch_sub"))]; }
        int switch_local(int switch_id) const { return switch_id - switch_offset_[static_cast<std::size_t>(switch_sub(switch_id))]; }
        int bbs_sub(int bbs_id) const {
            const std::size_t i = static_cast<std::size_t>(_checked_bbs_id(bbs_id, "bbs_sub"));
            return topologies_.empty() ? fixed_bbs_sub_[i] : bbs_sub_[i];
        }
        int bbs_local(int bbs_id) const;
        /// the grid bus of a busbar section, -1 if it is on none: what the switches of its
        /// substation say (or said, see SubstationTopology::bbs_bus), or its fixed bus
        int bbs_bus(int bbs_id) const;
        std::string bbs_name(int bbs_id) const;  // "" when no names were set

        /**
         * Declare the busbar sections of a grid without detailed topology, so that a voltage
         * regulator can name one: `sub_id` its substation (in increasing order, as
         * init_detailed_topology wants them: the position is the grid-wide id) and `bus_id` the
         * grid bus it is on, for good (-1 for none). Refused with a detailed topology, which
         * declares its own, and replaced by it.
         */
        void init_busbar_sections(const std::vector<int> & sub_id, const std::vector<int> & bus_id,
                                  const std::vector<std::string> & names);

        // names, in the grid-wide order (one per switch / per busbar section)
        void set_switch_names(const std::vector<std::string> & names);
        void set_busbar_section_names(const std::vector<std::string> & names);

        /**
         * Label every substation's components as electrical buses (see
         * SubstationTopology::label), against this container's capacity
         * `nmax_busbar_per_sub_`. Run by LSGrid whenever the terminals were
         * re-indexed. A no-op without detailed topology.
         */
        void label_all();
        /// the same for one substation (range-checked)
        void label(int sub_id);
        /**
         * The busbar sections read their bus' voltage: `Vm` / `Va` are the solver's
         * per-bus results, `id_me_to_solver` the grid -> solver bus labelling and
         * `bus_vn_kv` the per-bus nominal voltage. A section in no valid component
         * gets NaN. Called by LSGrid::compute_results; a no-op without detailed
         * topology (the one thing it costs a grid that has none).
         */
        void fill_busbar_section_results(const Eigen::Ref<const RealVect> & Va,
                                         const Eigen::Ref<const RealVect> & Vm,
                                         const SolverBusIdVect & id_me_to_solver,
                                         const Eigen::Ref<const RealVect> & bus_vn_kv);
        void reset_busbar_section_results();
        /**
         * The grid bus of every node, by grid-wide node id (see first_node): the
         * substation's local label turned into a GridModelBusId through the usual
         * bus layout, -1 for a node in no valid component or in a BUS_BREAKER
         * substation. Empty without detailed topology.
         */
        IntVect get_node_bus() const;

        // iterable views of every switch / every busbar section, by grid-wide id
        // (defined after this class; they only hold a pointer to this container)
        inline SwitchContainer get_switches() const;
        inline BusbarSectionContainer get_busbar_sections() const;

    private:
        int _checked_sub_id(int sub_id, const char * fun_name) const;
        int _checked_switch_id(int switch_id, const char * fun_name) const;
        int _checked_bbs_id(int bbs_id, const char * fun_name) const;
        // see init_busbar_sections
        static void _check_fixed_busbar_sections(const std::vector<int> & sub_id, const std::vector<int> & bus_id,
                                                 const std::vector<std::string> & names, int n_sub, int nb_bus,
                                                 const char * where);
        // the grid-wide numbering, from the per-substation counts
        void _rebuild_topology_offsets();

    private:
        int n_sub_;
        int nmax_busbar_per_sub_;
        int n_bus_max_;
        /**
         * TODO sub_vn_kv_ IS DEAD STATE: nothing ever sets it, and nothing reads it.
         *
         * The only two writers are `init_sub()` and the two-argument constructor
         * `SubstationContainer(n_sub, nmax_busbar_per_sub)` -- and NEITHER is called
         * anywhere in the codebase (nor exposed to python). Every grid is built by
         * the default constructor followed by `init_bus()`, which fills bus_vn_kv_
         * only, so this vector is EMPTY on every grid produced by
         * init_from_pandapower / _pypowsybl / _matpower / _powermodels, and empty in
         * every binary file saved so far (including the format-4 fixture in
         * lightsim2grid/tests/binary_format_fixture/). It is nevertheless part of
         * StateRes, so it is serialized -- as an empty vector -- into every pickle
         * and every binary file.
         *
         * It is also fully REDUNDANT: a substation's nominal voltage is by
         * definition the common vn_kv of its buses (see
         * check_bus_vn_kv_uniform_per_sub), i.e. sub_vn_kv_[I] == bus_vn_kv_[I] for
         * 0 <= I < n_sub_. check_valid() enforces exactly that whenever it is
         * non-empty.
         *
         * So it must stay OPTIONAL: requiring it whenever bus_vn_kv_ is set would
         * reject every grid and every saved file that exists today.
         *
         * Decide before a release which way to go, and do not leave it as is:
         *   - either DROP it from StateRes (it is derivable from bus_vn_kv_ and read
         *     by nobody) -- needs a BINARY_FORMAT_VERSION bump; or
         *   - have `init_bus()` populate it (`sub_vn_kv_ = bus_vn_kv.head(n_sub)`)
         *     and make check_valid() require it -- this changes what newly-saved
         *     files contain, and the requirement can only be turned on once no
         *     already-saved file needs to load.
         */
        RealVect sub_vn_kv_;
        // derived from the elements, never serialized: see get_nb_elements_per_bus().
        // THE statement of which buses are in the solved system -- there is no
        // separate status vector any more.
        std::vector<std::size_t> nb_elements_per_bus_;
        std::size_t nb_connected_bus_ = 0;  // see nb_connected_bus()
        bool bus_counts_ready_ = false;  // see bus_counts_ready()
        RealVect bus_vn_kv_;
        std::vector<std::string> sub_names_;
        RealVect bus_vmin_kv_;  // optional, empty if unset
        RealVect bus_vmax_kv_;  // optional, empty if unset

        // detailed topology: empty, or one per substation (see has_detailed_topology)
        std::vector<SubstationTopology> topologies_;
        // derived from topologies_ (never serialized): cumulative counts, size
        // n_sub_ + 1 when there is a detailed topology, empty otherwise, so that
        // substation `s` owns the grid-wide ids [offset[s], offset[s+1])
        std::vector<int> node_offset_;
        std::vector<int> switch_offset_;
        std::vector<int> bbs_offset_;
        // the reverse lookups, one entry per grid-wide switch / busbar section
        std::vector<int> switch_sub_;
        std::vector<int> bbs_sub_;

        // the busbar sections of a grid without detailed topology (see init_busbar_sections)
        std::vector<int> fixed_bbs_sub_;
        std::vector<int> fixed_bbs_bus_;  // grid bus ids
        std::vector<std::string> fixed_bbs_names_;  // optional

};

/**
 * One switch of the detailed topology, seen by its grid-wide id: the substation
 * it belongs to, its id inside that substation, the two (substation-local)
 * nodes it joins, and its state.
 */
class SwitchInfo
{
    public:
        int id;        // grid-wide
        std::string name;
        int sub_id;
        int local_id;  // inside the substation
        int node1;     // substation-local
        int node2;     // substation-local
        SwitchKind kind;
        bool open;
        bool retained;
        bool fictitious;

        inline SwitchInfo(const SwitchContainer & r_data, int my_id);
};

/**
 * Every switch of the grid, iterable by grid-wide id. A view: it holds a pointer
 * to the SubstationContainer the switches live in, and nothing else, so it must
 * not outlive it.
 */
class SwitchContainer final : public IteratorAdder<SwitchContainer, SwitchInfo>
{
    friend class SwitchInfo;

    public:
        using DataInfo = SwitchInfo;

        explicit SwitchContainer(const SubstationContainer & substations) noexcept:
            substations_(&substations) {}

        int nb() const { return substations_->nb_switches(); }

    private:
        const SubstationContainer * substations_;
};

/**
 * One busbar section of the detailed topology, seen by its grid-wide id.
 */
class BusbarSectionInfo
{
    public:
        int id;        // grid-wide
        std::string name;
        int sub_id;
        int local_id;  // inside the substation
        int node;      // substation-local, -1 without detailed topology
        // the electrical bus this section is part of, in the grid numbering (-1 and not
        // `connected` when it is on none): given by the current switch positions
        // (SubstationTopology::label), or the one it keeps without them (see bbs_bus)
        bool connected;
        int bus_id;
        // its bus' voltage after the last powerflow (NaN while disconnected)
        bool has_res;
        real_type res_v_kv;
        real_type res_theta_deg;

        inline BusbarSectionInfo(const BusbarSectionContainer & r_data, int my_id);
};

/**
 * Every busbar section of the grid, iterable by grid-wide id. A view over the
 * SubstationContainer, like SwitchContainer.
 */
class BusbarSectionContainer final : public IteratorAdder<BusbarSectionContainer, BusbarSectionInfo>
{
    friend class BusbarSectionInfo;

    public:
        using DataInfo = BusbarSectionInfo;

        explicit BusbarSectionContainer(const SubstationContainer & substations) noexcept:
            substations_(&substations) {}

        int nb() const { return substations_->nb_busbar_sections(); }

    private:
        const SubstationContainer * substations_;
};

inline SwitchContainer SubstationContainer::get_switches() const { return SwitchContainer(*this); }
inline BusbarSectionContainer SubstationContainer::get_busbar_sections() const { return BusbarSectionContainer(*this); }

inline SwitchInfo::SwitchInfo(const SwitchContainer & r_data, int my_id):
    id(-1),
    name(""),
    sub_id(-1),
    local_id(-1),
    node1(-1),
    node2(-1),
    kind(SwitchKind::BREAKER),
    open(false),
    retained(false),
    fictitious(false)
{
    if(my_id < 0) return;
    if(my_id >= r_data.nb()) return;
    const SubstationContainer & subs = *r_data.substations_;
    id = my_id;
    sub_id = subs.switch_sub(my_id);
    local_id = subs.switch_local(my_id);
    const SubstationTopology & topo = subs.topology(sub_id);
    name = topo.sw_name(local_id);
    node1 = topo.sw_node1(local_id);
    node2 = topo.sw_node2(local_id);
    kind = topo.sw_kind(local_id);
    open = topo.is_open(local_id);
    retained = topo.is_retained(local_id);
    fictitious = topo.is_fictitious(local_id);
}

inline BusbarSectionInfo::BusbarSectionInfo(const BusbarSectionContainer & r_data, int my_id):
    id(-1),
    name(""),
    sub_id(-1),
    local_id(-1),
    node(-1),
    connected(false),
    bus_id(BaseConstants::_deactivated_bus_id),
    has_res(false),
    res_v_kv(0.),
    res_theta_deg(0.)
{
    if(my_id < 0) return;
    if(my_id >= r_data.nb()) return;
    const SubstationContainer & subs = *r_data.substations_;
    id = my_id;
    sub_id = subs.bbs_sub(my_id);
    local_id = subs.bbs_local(my_id);
    name = subs.bbs_name(my_id);
    if(!subs.has_detailed_topology()){
        bus_id = subs.bbs_bus(my_id);
        connected = bus_id != BaseConstants::_deactivated_bus_id;
        return;
    }
    const SubstationTopology & topo = subs.topology(sub_id);
    node = topo.bbs_node(local_id);
    if(topo.bbs_bus_ready()){
        bus_id = subs.bbs_bus(my_id);
        connected = bus_id != BaseConstants::_deactivated_bus_id;
    }
    has_res = topo.has_bbs_results();
    if(has_res){
        res_v_kv = topo.bbs_res_v_kv(local_id);
        res_theta_deg = topo.bbs_res_theta_deg(local_id);
    }
}

inline SubstationInfo::SubstationInfo(const SubstationContainer & r_data, int my_id):
    id(my_id),
    name(""),
    nb_max_busbars(-1),
    vn_kv(-1.),
    topology_kind(TopologyKind::BUS_BREAKER),
    nb_nodes(0),
    nb_switches(0),
    nb_busbar_sections(0),
    first_node(-1),
    first_switch(-1),
    first_busbar_section(-1)
{
    if(my_id < 0) return;
    if(my_id >= r_data.nb()) return;
    if(r_data.has_detailed_topology()){
        const SubstationTopology & topo = r_data.topology(my_id);
        topology_kind = topo.kind();
        nb_nodes = topo.nb_nodes();
        nb_switches = topo.nb_switches();
        nb_busbar_sections = topo.nb_busbar_sections();
        first_node = r_data.first_node(my_id);
        first_switch = r_data.first_switch(my_id);
        first_busbar_section = r_data.first_busbar_section(my_id);
    }
    // sub_names_ is OPTIONAL (empty unless set_substation_names() was called, which
    // eg the pandapower / matpower / powermodels loaders never do) and bus_vn_kv_ is
    // empty on a substation container that was declared but never given its buses:
    // both must be bounds-checked here, `my_id < nb()` only bounds them against
    // n_sub_. Same reason as everywhere else: -O3 -DNDEBUG release wheels have no
    // std::vector / Eigen bounds check to fall back on.
    if(my_id < static_cast<int>(r_data.sub_names_.size())) name = r_data.sub_names_[my_id];
    nb_max_busbars = r_data.nmax_busbar_per_sub_;
    if(my_id < static_cast<int>(r_data.bus_vn_kv_.size())) vn_kv = r_data.bus_vn_kv_[my_id];
}


} // namespace ls2g

#endif // SUBSTATIONCONTAINER_H