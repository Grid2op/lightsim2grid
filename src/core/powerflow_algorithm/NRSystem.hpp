// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef NR_SYSTEM_H
#define NR_SYSTEM_H

#include <stdexcept>
#include <string>

#include "Utils.hpp"
#include "BaseConstants.hpp"
#include "CustTimer.hpp"
#include "NRLedger.hpp"
#include "HvdcDroopData.hpp"
#include "VoltageControlData.hpp"
#include "linear_solvers/OrderingConstraints.hpp"
#include "outer_loop/OuterControlLayout.hpp"
#include "Eigen/Core"
#include "Eigen/SparseCore"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstring>
#include <tuple>
#include <type_traits>
#include <functional>
#include <vector>
#include <set>
#include <stdexcept>

// Public API (used by NRAlgo, in order)
// init_topology : if Ybus changed
// update_state : unconditionnally
// build_J_sparsity : if init_topology was called
// mismatch (before NR loop)
// ---------------- ENTERING NR LOOP
// if need factorize:
//     fill_internal_variables
//     fill_J
// apply_step
// mismatch
// ---------------- END NR LOOP
// V(), Vm(), Va()
// timer_dSbus()
// timer_fillJ()
// J()  (public accessor of NRAlgo)

// Public API (bus id -> Jacobian column converters, built in init_topology)
// theta_to_J_col() : bus id -> column of that bus' theta (ΔVa) unknown, -1 if none
// vm_to_J_col()    : bus id -> column of that bus' vm (ΔVm) unknown, -1 if none
// q_to_J_col()     : bus id -> column of that bus' q unknown, -1 if none

// Public API (used by scaling policy)
// mismatch_sq_norm_at()
// max_abs_dtheta()
// max_abs_dvm()


namespace ls2g {

static const Eigen::SparseMatrix<cplx_type> _EmptySpMat = Eigen::SparseMatrix<cplx_type>();

class LSGrid;  // only a pointer travels through the component protocol

// ---- Primary template declaration (no definition) -----------------------------

template <typename... Extensions>
class NRSystem;

enum LS2G_API dSdX { dSdVa_r, dSdVa_i, dSdVm_r, dSdVm_i };

// One dS-derived Jacobian entry: J(jrow, jcol) takes the real or imaginary
// part (whichmat) of the dS_dVa / dS_dVm value stored at Ybus nnz position
// ybus_k. Produced by the generic dS pass of NRSystem::build_J_sparsity.
class LS2G_API Contrib final
{
    private:
        int jrow_;
        int jcol_;
        int ybus_k_;
        dSdX whichmat_;

    public:
       // constexpr throughout: these are four ints wrapped in accessors, on the hot
       // path of build_J_sparsity, and C++14 is enough for all of it (a constexpr
       // member function is not implicitly const there, hence the explicit `const`).
       constexpr Contrib(int jrow, int jcol, int ybus_k, dSdX whichmat) noexcept:
           jrow_(jrow),
           jcol_(jcol),
           ybus_k_(ybus_k),
           whichmat_(whichmat) {}

       // A structural-only entry: it claims a J coefficient but carries no dS
       // value (used for the feature coefficients, which fill_J writes itself).
       static constexpr Contrib structural(int jrow, int jcol) noexcept {
           return Contrib(jrow, jcol, -1, dSdVa_r);
       }

       constexpr int jrow() const noexcept {return jrow_;}
       constexpr int jcol() const noexcept {return jcol_;}
       constexpr int ybus_k() const noexcept {return ybus_k_;}
       constexpr dSdX whichmat() const noexcept {return whichmat_;}

       // Eigen's "triplet" protocol: build_J_sparsity hands the contributions
       // straight to setFromTriplets instead of copying them into a vector of
       // Eigen::Triplet just to attach the zero. That pass builds the sparsity
       // pattern only, so every value is zero; fill_J writes the numbers.
       constexpr int row() const noexcept {return jrow_;}
       constexpr int col() const noexcept {return jcol_;}
       constexpr real_type value() const noexcept {return static_cast<real_type>(0.);}
};

// ---- Component protocol --------------------------------------------------------
//
// The Base block and every extension implement the same interface; NRSystem
// composes them (Base is the first, special-cased member; extensions live in a
// tuple). A component NEVER manipulates global J offsets: it claims its rows /
// columns in the NRLedger and keeps the returned indices.
//
//  - update_state(...)            : per-solve state refresh (cheap, always).
//  - init_topology(...)           : computes the component's own index sets only.
//  - register_in(NRLedger&)       : claims bus-owned rows/cols and allocates
//                                   custom rows/cols; stores the returned indices.
//  - declare_feature_entries(FeatureSink&) : declares the component's non-dS
//                                   Jacobian entries; stores the handles.
//  - fill_feature_values(FeatureWriter&, Va) : writes the feature values
//                                   (called at every fill_J; J was zeroed first).
//                                   Va is the CURRENT voltage-angle vector (all
//                                   solver buses), for state-dependent slopes.
//  - adjust_mismatch(V_t, dx, mis): adds the component's physical injections to
//                                   the per-bus complex mismatch, evaluated at
//                                   the trial voltages V_t. dx is the FULL
//                                   step vector (zero vector of full size when
//                                   evaluating at the current state); the
//                                   component indexes it with its stored column ids.
//  - fill_custom_rows(res, Va, Vm, dx) : accumulates (+=) residuals ONLY into
//                                   custom rows the component allocated. Bus-owned
//                                   P/Q rows are filled generically by NRSystem.
//  - apply_step(dx)               : updates ONLY the component's own non-voltage
//                                   state. Voltage updates are generic.
//  - declare_ordering_constraints(OrderingConstraints&) const : appends the indices
//                                   to eliminate after others (the component's rows
//                                   that switch form by value after the Vm columns
//                                   that keep their pivot usable), read by a linear
//                                   solver that orders with them; no-op for most.
//                                   Optional: an extension without it declares nothing.
//  - clear()                      : reset.

/**
 * Base Newton-Raphson system block: every bus' own unknowns and equations.
 *
 * Jacobian orientation (applies to the whole augmented J):
 *   - each ROW is an EQUATION   : a power-mismatch residual
 *       (ΔP at a bus, ΔQ at a pq bus)
 *   - each COLUMN is an UNKNOWN  : a state-variable correction
 *       (ΔVa at a bus, ΔVm at a pq bus, ... extensions add more)
 *
 * i.e. J[row, col] = d(equation row) / d(unknown col), used to solve
 *   J . dx = -F(x). So there is one row per equation and one column per
 *   unknown (NOT one row per unknown).
 *
 * Three roles a bus can have, and they are independent
 * (docs/dev_notes/slack_handling_refactor.md, "The model"):
 *   - its VOLTAGE role, PV (|V| fixed, Q free) or PQ: a PQ bus owns a Vm unknown
 *     and a Q equation. The pv / pq inputs say it for the buses they list; a slack
 *     bus, which they leave out, is PQ when the grid's voltage-control plan says so
 *     (VoltageControlPlan::pq_slack_buses), by the same rule as any bus;
 *   - its ANGLE: fixed (no theta unknown) or not;
 *   - its ACTIVE BALANCE: a P equation, unless its P is free.
 * Which slack buses have a fixed angle and a free P depends on how the system
 * closes the active balance (see set_balance_closed_by_alpha, set_fixed_phasor_slacks):
 *   - with the active_power_balancing unknown alpha (the MultiSlack extension), the
 *     reference slack_ids[0] alone has its angle fixed -- a gauge -- and every bus
 *     keeps its P equation, alpha closing the balance. The other slack buses are
 *     ordinary buses, which take their share through alpha's column;
 *   - without it (NRSing_*, the outer loops' inner Newton), the reference alone is a
 *     fixed phasor -- angle fixed, P free: it takes the whole balance, the classical
 *     single slack -- and the other slack buses are ordinary buses, with their P
 *     equation;
 *   - without it and with the fixed-phasor opt-in (LSGrid::set_fixed_phasor_slack),
 *     every slack bus is a fixed phasor: several pandapower ext_grids, or infinite
 *     buses, whose free P close the balance.
 *
 * The base block registers, in INCREASING BUS INDEX order within each family (the
 * pv / pq input arrays are NOT assumed sorted; they are sorted internally):
 *   - theta unknowns for the buses whose angle is free: pv ∪ pq, and the slack
 *     buses other than the reference unless they are fixed phasors,
 *   - vm unknowns for the pq ones among them,
 *   - P equations for the same buses as the theta unknowns,
 *   - Q equations for the same buses as the vm unknowns,
 *   - vm unknowns + Q equations for the other PQ slack buses (those with a fixed
 *     angle) and for the switchable buses (set_switchable_vm_buses), appended,
 *   - the reference's P equation when alpha closes the balance, last.
 * That order keeps the layout of a grid whose slack buses are all PV, single slack
 * or not distributed, what it has always been.
 */
class LS2G_API Base
{
    public:
        Base():
            nb_pv_(0),
            nb_pq_(0),
            nb_pvpq_(0),
            balance_closed_by_alpha_(false),
            fixed_phasor_slacks_(false)
            {}

        // Position of (row, col) in a compressed column-major matrix' value
        // array, -1 if that coefficient is not stored. Nothing in the solve
        // path calls this any more -- build_J_sparsity used to, once per
        // Jacobian coefficient, and now records each position as it writes the
        // pattern instead -- but it stays part of the component protocol for
        // components and external consumers that need to locate a coefficient
        // in an already-built J. The overload taking the index arrays rather
        // than the matrix is the one to use in a loop: the Eigen::Ref the
        // matrix-taking overload binds, free as it is to construct, is still a
        // per-call cost paid to read two pointers that do not change.
        static int find_J_pos(const int* outer_index,
                              const int* inner_index,
                              int row,
                              int col){
            const int start = outer_index[col];
            const int end   = outer_index[col + 1];
            auto it = std::lower_bound(inner_index + start, inner_index + end, row);
            if (it == inner_index + end || *it != row) return -1;
            return static_cast<int>(it - inner_index);
        }

        // same, on a matrix (the convenient entry point for a one-off lookup)
        static int find_J_pos (
            const Eigen::Ref<const Eigen::SparseMatrix<real_type, Eigen::ColMajor> > & J_csc,
            int row,
            int col){
            return find_J_pos(J_csc.outerIndexPtr(), J_csc.innerIndexPtr(), row, col);
        };

        // call at the beginning of each solve. Defined out-of-line
        // (NRSystemBase.cpp) because it needs the full LSGrid type (this
        // header only forward-declares it) to read the slack buses that are PQ
        // -- shared by EVERY NRSystem instantiation, single- or multi-slack.
        // Ybus stays a plain reference (not Eigen::Ref): this update_state
        // caches its address (Ybus_ptr_, see below) across phases (this call
        // -> build_J_sparsity), which needs the caller's actual, long-lived
        // matrix, not a call-site Eigen::Ref temporary.
        void update_state(
            const LSGrid                     * lsgrid_ptr,
            const EigenRefConstCplxSpMat     & Ybus,
            const Eigen::Ref<const CplxVect> & Sbus,
            const Eigen::Ref<const RealVect> & slack_weights
        );

        // call after update_state
        // at the beginning of each solve
        // only if the topology has changed
        void init_topology(
            const Eigen::Ref<const IntVect>  & slack_ids,
            const Eigen::Ref<const RealVect> & /*slack_weights*/,
            const Eigen::Ref<const IntVect>  & pv,
            const Eigen::Ref<const IntVect>  & pq
        ) {
            // The slack buses other than the reference are ordinary buses -- an angle and a
            // P equation, PV or PQ as the plan says (pq_slack_buses_) -- unless they are
            // fixed phasors like the reference (no alpha, and the opt-in), in neither.
            const bool others_ordinary = balance_closed_by_alpha_ || !fixed_phasor_slacks_;
            const Eigen::Index nb_slack = slack_ids.size();
            const Eigen::Index nb_other = others_ordinary && nb_slack > 0 ? nb_slack - 1 : 0;
            Eigen::Index nb_other_pq = 0;
            for (Eigen::Index k = 1; k <= nb_other; ++k) {
                if (pq_slack_buses_.count(slack_ids(k))) ++nb_other_pq;
            }
            // plain assignment, not `pv_ = IntVect(pv)`: the explicit temporary
            // allocated a fresh buffer on every topology change, where a direct
            // assignment reuses pv_'s own storage whenever the size is unchanged.
            if (nb_other == 0) {
                pv_ = pv;
                pq_ = pq;
            } else {
                pv_.resize(pv.size() + nb_other - nb_other_pq);
                pq_.resize(pq.size() + nb_other_pq);
                pv_.head(pv.size()) = pv;
                pq_.head(pq.size()) = pq;
                Eigen::Index next_pv = pv.size(), next_pq = pq.size();
                for (Eigen::Index k = 1; k <= nb_other; ++k) {
                    const int bus = slack_ids(k);
                    if (pq_slack_buses_.count(bus)) pq_(next_pq++) = bus;
                    else pv_(next_pv++) = bus;
                }
            }
            // the buses whose angle is fixed: the reference alone, else (the fixed phasors)
            // every slack bus -- registered with no theta, and no P unless alpha closes the
            // balance
            const Eigen::Index nb_fixed = others_ordinary ? std::min<Eigen::Index>(nb_slack, 1) : nb_slack;
            angle_fixed_.assign(slack_ids.data(), slack_ids.data() + nb_fixed);
            std::sort(angle_fixed_.begin(), angle_fixed_.end());
            angle_fixed_.erase(std::unique(angle_fixed_.begin(), angle_fixed_.end()), angle_fixed_.end());

            nb_pv_ = static_cast<int>(pv_.size());
            nb_pq_ = static_cast<int>(pq_.size());

            pvpq_.resize(nb_pv_ + nb_pq_);
            pvpq_ << pv_, pq_;

            nb_pvpq_ = static_cast<int>(pvpq_.size());
        }

        void register_in(NRLedger& ledger) const
        {
            std::vector<int> pvpq_sorted(pvpq_.data(), pvpq_.data() + nb_pvpq_);
            std::sort(pvpq_sorted.begin(), pvpq_sorted.end());
            std::vector<int> pq_sorted(pq_.data(), pq_.data() + nb_pq_);
            std::sort(pq_sorted.begin(), pq_sorted.end());

            for (int bus : pvpq_sorted) ledger.add_theta_unknown(bus);
            for (int bus : pq_sorted)   ledger.add_vm_unknown(bus);
            for (int bus : pvpq_sorted) ledger.add_p_equation(bus);
            for (int bus : pq_sorted)   ledger.add_q_equation(bus);

            // Two families of bus need a Vm unknown + a Q equation on top of the
            // pv/pq block above -- exactly what an ordinary PQ bus owns:
            //
            //  - pq_slack_buses_: a PQ slack bus not registered above, i.e. one with
            //    a fixed angle (the reference, or any slack bus of a system without
            //    alpha), whose magnitude nothing pins -- a unit that does not
            //    regulate, or a bus regulated only remotely / by an SVC, to which the
            //    VoltageControl extension then attaches via vm_col(reg_bus) /
            //    q_row(bus). A PQ slack bus of the block above is skipped below.
            //    A caller that hands a slack bus in `pv` (a single-slack Newton
            //    keeping the others' P equations, OuterLoopAlgo) gets the pair for
            //    it here too;
            //  - switchable_vm_buses_: a bus that is PV *now* but whose local
            //    voltage-regulating generators a caller may disconnect later,
            //    without rebuilding the sparsity (see set_switchable_vm_buses).
            //    Its Q row is then pinned to the identity for as long as the bus
            //    stays PV -- see NRSystem::set_pv_pinned_buses.
            //
            // Merged into one std::set so a bus in both is registered once, and
            // so the whole block still runs in increasing bus-id order. Both are
            // empty on the common grid (the loop is a no-op), leaving the J
            // layout bit-identical to before either existed.
            std::set<int> extra_vm_buses(pq_slack_buses_);
            extra_vm_buses.insert(switchable_vm_buses_.begin(), switchable_vm_buses_.end());
            for (int bus : extra_vm_buses) {
                // a bus already registered as PQ above owns the pair already;
                // registering it twice would hand it a second Vm column the
                // dS pass never fills (add_vm_unknown is last-registration-wins)
                if (std::binary_search(pq_sorted.begin(), pq_sorted.end(), bus)) continue;
                ledger.add_vm_unknown(bus);
                ledger.add_q_equation(bus);
            }

            // the reference keeps its P equation when alpha closes the balance: its
            // angle is a gauge, its active power is not free
            if (balance_closed_by_alpha_) {
                for (int bus : angle_fixed_) ledger.add_p_equation(bus);
            }
        }

        /**
         * How this system closes the active balance, set by NRSystem from its own
         * composition before every init_topology: true when it has the alpha unknown
         * (the MultiSlack extension), in which case only slack_ids[0] keeps a fixed
         * angle and every bus keeps its P equation; false for a system without it,
         * whose slack buses are all fixed phasors. See the class comment.
         */
        void set_balance_closed_by_alpha(bool val) { balance_closed_by_alpha_ = val; }
        bool balance_closed_by_alpha() const { return balance_closed_by_alpha_; }

        /**
         * Without alpha, whether every slack bus is a fixed phasor (true) or the reference
         * alone (false, the default). Read off the grid by update_state
         * (LSGrid::get_fixed_phasor_slack) when the system is given one; a caller without a
         * grid sets it here. Ignored with alpha. See the class comment.
         */
        void set_fixed_phasor_slacks(bool val) { fixed_phasor_slacks_ = val; }
        bool fixed_phasor_slacks() const { return fixed_phasor_slacks_; }

        /**
         * Solver-bus ids that are PV in the labelling this system is built for,
         * but whose voltage pinning a caller may drop on a per-solve basis
         * (a batch sweep disconnecting their local voltage-regulating
         * generators, row by row).
         *
         * Each of them gets a Vm unknown + a Q equation reserved in the ledger
         * -- so the Jacobian sparsity is the UNION over every scenario -- and
         * NRSystem::set_pv_pinned_buses then masks that Q row to the identity
         * in the scenarios where the bus is still PV. That is what lets a whole
         * sweep run on one symbolic analysis.
         *
         * Caller-set run configuration, exactly like NRSystem's may_mask_: it
         * must be set BEFORE the sparsity build that is to account for it (raise
         * the solver control's pv_changed once to force that build), and it is
         * deliberately NOT cleared by update_state() or clear() -- both run per
         * solve, and losing it there would silently shrink J back.
         */
        void set_switchable_vm_buses(const std::vector<int>& solver_bus_ids) {
            switchable_vm_buses_ = std::set<int>(solver_bus_ids.begin(), solver_bus_ids.end());
        }
        const std::set<int>& switchable_vm_buses() const { return switchable_vm_buses_; }

        void declare_feature_entries(FeatureSink& /*sink*/) {}
        void declare_ordering_constraints(OrderingConstraints& /*out*/) const {}
        void fill_feature_values(FeatureWriter& /*writer*/, const Eigen::Ref<const RealVect>& /*Va*/) const {}
        void adjust_mismatch(const Eigen::Ref<const CplxVect>& /*V_t*/, const Eigen::Ref<const RealVect>& /*dx*/, Eigen::Ref<CplxVect> /*mis*/) const {}
        void fill_custom_rows(Eigen::Ref<RealVect> /*res*/,
                              const Eigen::Ref<const RealVect>& /*Va*/,
                              const Eigen::Ref<const RealVect>& /*Vm*/,
                              const Eigen::Ref<const RealVect>& /*dx*/) const {}
        void apply_step(const Eigen::Ref<const RealVect>& /*dx*/) {}

        void clear() {
            pv_ = IntVect();
            pq_ = IntVect();
            pvpq_ = IntVect();
            nb_pv_ = 0;
            nb_pq_ = 0;
            nb_pvpq_ = 0;
            pq_slack_buses_.clear();
            angle_fixed_.clear();
            // switchable_vm_buses_ is deliberately NOT cleared: it is caller-set
            // run configuration, like NRSystem's may_mask_, and clear() runs
            // between solves. See set_switchable_vm_buses.
        }

    private:
        IntVect pv_, pq_, pvpq_;
        int     nb_pv_, nb_pq_, nb_pvpq_;
        // solver-bus ids of the slack buses that are PQ (VoltageControlPlan::
        // pq_slack_buses); set by update_state (needs LSGrid, hence out-of-line),
        // consumed by init_topology / register_in. Empty in the common case.
        std::set<int> pq_slack_buses_;
        // the buses whose angle is fixed (sorted), see init_topology
        std::vector<int> angle_fixed_;
        // see set_balance_closed_by_alpha
        bool balance_closed_by_alpha_;
        // see set_fixed_phasor_slacks
        bool fixed_phasor_slacks_;
        // solver-bus ids of PV buses that may lose their voltage pinning during
        // this run; caller-set (see set_switchable_vm_buses), consumed by
        // register_in, and NOT reset per solve. Empty unless a caller asked.
        std::set<int> switchable_vm_buses_;
        // the caller's starting magnitudes, before the targets were written in
        // (LSGrid::set_uniform_voltage_start); set by update_state, empty when off
        RealVect uniform_start_vm_;

    public:
        const RealVect & uniform_start_vm() const { return uniform_start_vm_; }
        Eigen::Ref<const IntVect> pv() const { return pv_; }
        Eigen::Ref<const IntVect> pq() const { return pq_; }
        Eigen::Ref<const IntVect> pvpq() const { return pvpq_; }
        int                       nb_pv() const {return nb_pv_;}
        int                       nb_pq() const {return nb_pq_;}
        int                       nb_pvpq() const {return nb_pvpq_;}
};

// ---- Extension tag types ------------------------------------------------------

/**
 * This extension adds the ability to have a distributed slack directly in the jacobian.
 *
 * It adds ONE column: the slack_absorbed unknown, alpha in
 * docs/dev_notes/slack_handling_refactor.md (active_power_balancing). Every bus
 * keeps its P equation, `P_i(V) - P_spec_i - w_i alpha = 0`, and alpha closes the
 * balance. Its presence is what makes Base keep a P equation at the reference
 * slack_ids[0] -- whose angle alone is fixed, a gauge -- and treat the other slack
 * buses as ordinary buses (see Base's doc comment): this extension registers no
 * row and no bus unknown of its own. It therefore relies on Base having been told
 * (Base::set_balance_closed_by_alpha, which NRSystem calls from its own composition),
 * and register_in refuses a slack bus without a P equation rather than leave alpha's
 * column empty.
 *
 * The buses carrying a weight are the slack buses and the participants
 * (set_slack_participant_buses); each gets one entry in alpha's column, at the P
 * row Base gave it: slack_weights(bus), the only feature-specific entries. Every
 * other dS-derived entry comes from the generic dS pass of NRSystem. A weight is a
 * value: it can be changed (set_slack_weights) without touching the sparsity, the
 * reference's included -- a weight of 0 keeps its slot.
 *
 * Participant buses: buses that take a share of the slack without being slack
 * buses, which is how the outer-loop driver shares the slack inside the Newton
 * (NROuterDist_*) while its single reference stays the only slack bus. Since the
 * slack buses other than the reference are ordinary buses too, the two differ only
 * in where their weights come from. None by default.
 */
class LS2G_API MultiSlack   // distributed-slack extension
{
    public:
        MultiSlack():
            my_size_(0),
            ref_slack_id_(0),
            slack_col_(-1),
            slack_absorbed_(static_cast<real_type>(0.)) {}

        // call at the beginning of each NR solve once. It is not called for NR
        // iterations. Caches slack_weights / initial slack_absorbed.
        void update_state(
            const Base                       * nr_system_base_ptr,
            const LSGrid                     * lsgrid_ptr,
            const EigenRefConstCplxSpMat     & Ybus,
            const Eigen::Ref<const CplxVect> & Sbus,
            const Eigen::Ref<const RealVect> & slack_weights
        );

        // call after update_state
        // at the beginning of each solve
        // only if the topology has changed
        void init_topology(
            const Eigen::Ref<const IntVect>  & slack_ids,
            const Eigen::Ref<const RealVect> & /*slack_weights*/,
            const Eigen::Ref<const IntVect>  & /*pv*/,
            const Eigen::Ref<const IntVect>  & /*pq*/
        ) {
            my_size_ = static_cast<int>(slack_ids.size());
            // `slack_ids[0]` is the reference bus by convention, shared with every other
            // algorithm family -- see BaseAlgo::retrieve_pv_with_slack's doc comment for why
            // getting this wrong is silent and hard to debug, not a crash.
            ref_slack_id_ = slack_ids[0];
            // the weighted slack buses, in the order their weights are summed: the
            // others sorted by bus id, then the reference
            slack_buses_.assign(slack_ids.data() + 1, slack_ids.data() + my_size_);
            std::sort(slack_buses_.begin(), slack_buses_.end());
            slack_buses_.push_back(ref_slack_id_);
        }

        void register_in(NRLedger& ledger)
        {
            slack_col_ = ledger.add_custom_col();  // slack_absorbed unknown

            // the buses carrying a weight: the slack buses, then the participants that
            // are not slack buses, each on the P row Base gave it (none: not in the solve)
            weighted_buses_.clear();
            weighted_rows_.clear();
            weighted_buses_.reserve(slack_buses_.size() + participant_buses_.size());
            weighted_rows_.reserve(slack_buses_.size() + participant_buses_.size());
            const auto add_weighted = [&](int bus) {
                const int row = (bus >= 0 && bus < ledger.n_bus()) ? ledger.p_row(bus) : -1;
                if (row < 0) return;
                weighted_buses_.push_back(bus);
                weighted_rows_.push_back(row);
            };
            // A slack bus always has a P row: Base gives every one of them its P equation
            // when told alpha closes the balance (Base::set_balance_closed_by_alpha), which
            // NRSystem does from its own composition. Without that call none has one, and
            // skipping them would leave alpha's column empty and J singular -- a
            // factorization error naming nothing. A participant may be out of the solve.
            for (int bus : slack_buses_) {
                if (bus >= 0 && bus < ledger.n_bus() && ledger.p_row(bus) >= 0) {
                    add_weighted(bus);
                    continue;
                }
                throw std::logic_error(
                    "MultiSlack::register_in: slack bus " + std::to_string(bus) + " has no P "
                    "equation. With the active_power_balancing unknown, Base must give every "
                    "slack bus its P equation: call Base::set_balance_closed_by_alpha(true) "
                    "before Base::init_topology (NRSystem does).");
            }
            for (int bus : participant_buses_) {
                if (std::find(slack_buses_.begin(), slack_buses_.end(), bus) != slack_buses_.end()) continue;
                add_weighted(bus);
            }
        }

        void declare_ordering_constraints(OrderingConstraints& /*out*/) const {}

        // one entry per weighted bus: (that bus' P row, slack_absorbed column)
        void declare_feature_entries(FeatureSink& sink)
        {
            feature_handles_.clear();
            feature_handles_.reserve(weighted_rows_.size());
            for (int row : weighted_rows_)
                feature_handles_.push_back(sink.add(row, slack_col_));
        }

        void fill_feature_values(FeatureWriter& writer, const Eigen::Ref<const RealVect>& /*Va*/) const
        {
            for (size_t k = 0; k < weighted_buses_.size(); ++k)
                writer.add(feature_handles_[k], slack_weights_(weighted_buses_[k]));
        }

        /**
         * The buses that share the slack without being slack buses (solver ids), see
         * the class comment. Caller-set run configuration, like
         * Base::set_switchable_vm_buses: set it before the sparsity build that is to
         * account for it, and neither update_state() nor clear() resets it.
         */
        void set_slack_participant_buses(const std::vector<int>& solver_bus_ids) {
            participant_buses_ = solver_bus_ids;
            std::sort(participant_buses_.begin(), participant_buses_.end());
            participant_buses_.erase(std::unique(participant_buses_.begin(), participant_buses_.end()),
                                     participant_buses_.end());
        }
        const std::vector<int>& slack_participant_buses() const { return participant_buses_; }

        /**
         * Replace the weights of this solve (per solver bus), by value: the next
         * fill_J writes them, and NRAlgo::newton re-derives slack_absorbed from them
         * (calibrate_slack_absorbed). Only the slack and participant buses' weights are
         * read in J; a weight elsewhere would add a share to a mismatch no equation
         * holds, so the caller leaves those at 0. Lasts until the next update_state.
         */
        void set_slack_weights(const Eigen::Ref<const RealVect>& slack_weights) {
            slack_weights_ = slack_weights;
        }

        // adjust the per-bus complex power mismatch by (slack_absorbed + dx step) * slack_weights
        void adjust_mismatch(const Eigen::Ref<const CplxVect>& /*V_t*/, const Eigen::Ref<const RealVect>& dx, Eigen::Ref<CplxVect> mis) const
        {
            const real_type sa = slack_absorbed_ + dx(slack_col_);
            mis.array() += (sa * slack_weights_.array()).cast<cplx_type>();
        }

        // this extension owns no row: the P equations it adds alpha to are Base's,
        // filled generically by NRSystem
        void fill_custom_rows(Eigen::Ref<RealVect> /*res*/,
                              const Eigen::Ref<const RealVect>& /*Va*/,
                              const Eigen::Ref<const RealVect>& /*Vm*/,
                              const Eigen::Ref<const RealVect>& /*dx*/) const {}

        // voltage updates are generic; only the slack_absorbed state is owned by
        // this extension
        void apply_step(const Eigen::Ref<const RealVect>& dx)
        {
            slack_absorbed_ += dx(slack_col_);
        }

        /**
         * Re-derive `slack_absorbed` from the active power balance of a residual
         * that has just been evaluated, and fold the change into that residual.
         *
         * `sum_p` is the sum of EVERY live P mismatch row of `res` (the caller
         * owns the ledger, so it does the sum -- see
         * NRSystem::calibrate_slack_absorbed, the only caller). That sum is the
         * grid's global active power balance:
         *
         *     sum_b Re(mis(b)) = sum_b Re(Scomp(b) - Sbus(b) - ...) + sa . W
         *
         * with W the total participation weight -- an equation that is AFFINE in
         * `sa` and in nothing else, whatever the rest of the right-hand side is
         * made of. Solving it for `sa` therefore gives the one value that closes
         * the balance at the current voltages, exactly, without assuming what the
         * injections are: the shunt / charging losses of the starting point and
         * the contribution of every element that does NOT go through Sbus (the
         * hvdc droop flows, say) are in `sum_p` already.
         *
         * The residual is corrected rather than recomputed: `sa` enters `mis`
         * only through `+ sa . slack_weights` (see adjust_mismatch), so shifting
         * it by `delta` shifts each weighted bus' P row by `-delta . weight` and
         * leaves every other bus alone -- the weights are zero away from the
         * weighted buses, which is why the loop below walks them and not the
         * grid. No Ybus . V product, no fresh residual.
         *
         * `mis` is the per-bus mismatch `res` was assembled from, shifted here
         * with it: LSGrid::compute_results reads it back together with
         * `slack_absorbed` (`mis.real() - slack_absorbed * slack_weights`, see
         * _fill_bus_mismatch_ac) to publish what the generators produced, and a
         * solve that converges on this very residual -- the whole point of the
         * calibration -- never evaluates another one.
         *
         * Returns whether the state was shifted at all.
         */
        bool absorb_balance(real_type sum_p, Eigen::Ref<RealVect> res, Eigen::Ref<CplxVect> mis)
        {
            if (my_size_ == 0 || slack_weights_.size() != mis.size()) return false;
            real_type total_w = static_cast<real_type>(0.);
            for (int bus : weighted_buses_) total_w += slack_weights_(bus);
            // A degenerate participation -- every weight zero, or a sweep row that
            // masked the last participant out -- leaves the guess as it was: there
            // is no bus to distribute to, and dividing by what is left would
            // amplify the imbalance rather than place it.
            if (std::abs(total_w) <= BaseConstants::_tol_equal_float) return false;
            const real_type delta = sum_p / total_w;
            for (size_t k = 0; k < weighted_buses_.size(); ++k) {
                const int bus = weighted_buses_[k];
                const real_type shift = delta * slack_weights_(bus);
                res(weighted_rows_[k]) -= shift;
                mis(bus) += static_cast<cplx_type>(shift);
            }
            slack_absorbed_ += delta;
            return true;
        }

        void clear(){
            my_size_ = 0;
            ref_slack_id_ = 0;
            slack_col_ = -1;
            slack_buses_.clear();
            weighted_buses_.clear();
            weighted_rows_.clear();
            feature_handles_.clear();
            slack_weights_ = RealVect();
            slack_absorbed_ = static_cast<real_type>(0.);
        }

    public:
        // J column of the slack_absorbed unknown (custom column, not recorded in
        // any bus-keyed map). -1 before register_in. Consumed by external batched
        // solvers that re-stamp the slack feature entries on the GPU.
        int slack_col() const { return slack_col_; }
        // Converged value of the slack_absorbed unknown (pu), i.e. the TRUE
        // per-solve state -- NOT 0, which is only the per-solve INITIAL guess
        // (see update_state). External batched solvers that re-derive this
        // state via a linearized correction from 0 can use this ground truth
        // to check their derivation independently.
        real_type slack_absorbed() const { return slack_absorbed_; }

    private:
        int                my_size_;
        int                ref_slack_id_;
        int                slack_col_;        // J column of the slack_absorbed unknown
        std::vector<int>   slack_buses_;      // non-ref slacks sorted, then ref slack
        std::vector<int>   participant_buses_;  // caller-set, sorted (see set_slack_participant_buses)
        std::vector<int>   weighted_buses_;   // the slack buses, then the participants' (register_in)
        std::vector<int>   weighted_rows_;    // P row of each weighted bus (same order)
        std::vector<int>   feature_handles_;  // FeatureSink handles (weighted_buses_ order)
        RealVect           slack_weights_;    // size: nb_bus
        real_type          slack_absorbed_;

};

/**
 * Hvdc angle-droop ("AC emulation") extension.
 *
 * For every CONNECTED droop-enabled hvdc line, the active power follows
 *   raw = p0 + k * (theta1 - theta2)
 * instead of a fixed setpoint (the HvdcLineContainer does NOT stamp those
 * lines in Sbus in AC). The flows / derivatives mirror pyloadflow
 * `equations/ac_emulation.py` (itself a port of open-loadflow's
 * HvdcAcEmulationSide{1,2}ActiveFlowEquationTerm).
 *
 * The extension claims NO row / column: its equations are the existing bus
 * P mismatches and its unknowns the existing bus thetas. It only:
 *   - declares up to 4 dP/dtheta Jacobian entries per line,
 *     (p_row(b1) | p_row(b2)) x (theta_col(b1) | theta_col(b2)), where the
 *     row / column exists. An end on a fixed-angle bus drops its theta column:
 *     the reference with alpha (MultiSlack), whose P equation stays; every
 *     slack bus without it (NRSing_*), whose P balance is not an equation
 *     either, so that end drops its row too.
 *     They are declared whatever the droop regime, so a `status_droop` flip
 *     between two solves does NOT change the J sparsity pattern and the
 *     symbolic factorization of the linear solver is reused;
 *   - adds the theta-dependent flows to the per-bus mismatch;
 *   - writes the droop slopes, the exact derivative of the flows it adds to
 *     the mismatch: on the controller side +/- k, on the non-controller side
 *     +/- k * (1 - lf1) * (1 - lf2) * (1 - 2 * r * line_in) -- the resistive
 *     dc-line loss is quadratic in the line current, so its slope is not a
 *     constant. An earlier version dropped that last factor (OLF's own Jacobian
 *     does); Newton-Raphson converges to the same point either way, but the
 *     adjoint solve (``solve_JT``, the batch classes' gradients) inherits any
 *     Jacobian error -- ~1e-4 relative on the active-power gradients of a real
 *     7k-bus grid, measured against finite differences.
 *     Saturated lines are pure constant injections: zero slopes.
 *
 * When the grid has no droop hvdc line, every loop below is empty: the
 * behaviour (and the J pattern) is strictly identical to a build without
 * this extension.
 */
class LS2G_API Hvdc
{
    public:
        Hvdc(): my_size_(0) {}

        // pulls the droop data (solver bus ids, pu) from the grid;
        // defined in NRSystemHvdc.cpp (needs the full LSGrid type)
        void update_state(
            const Base                       * nr_system_base_ptr,
            const LSGrid                     * lsgrid_ptr,
            const EigenRefConstCplxSpMat     & Ybus,
            const Eigen::Ref<const CplxVect> & Sbus,
            const Eigen::Ref<const RealVect> & slack_weights
        );

        void init_topology(
            const Eigen::Ref<const IntVect> &              /*slack_ids*/,
            const Eigen::Ref<const RealVect> &              /*slack_weights*/,
            const Eigen::Ref<const IntVect> &              /*pv*/,
            const Eigen::Ref<const IntVect> &              /*pq*/
        ) {}

        // claims nothing: only caches the rows / columns of the two end buses
        // (the ledger is fully populated by the previous components: Hvdc must
        // be the LAST extension of the tuple)
        void register_in(NRLedger& ledger)
        {
            p_row_1_.resize(my_size_);
            p_row_2_.resize(my_size_);
            theta_col_1_.resize(my_size_);
            theta_col_2_.resize(my_size_);
            for (int k = 0; k < my_size_; ++k) {
                p_row_1_[k] = ledger.p_row(data_.bus1(k));
                p_row_2_[k] = ledger.p_row(data_.bus2(k));
                theta_col_1_[k] = ledger.theta_col(data_.bus1(k));
                theta_col_2_[k] = ledger.theta_col(data_.bus2(k));
            }
        }

        // up to 4 dP/dtheta entries per line, declared whatever the regime
        void declare_ordering_constraints(OrderingConstraints& /*out*/) const {}

        void declare_feature_entries(FeatureSink& sink)
        {
            h11_.assign(my_size_, -1);
            h12_.assign(my_size_, -1);
            h21_.assign(my_size_, -1);
            h22_.assign(my_size_, -1);
            for (int k = 0; k < my_size_; ++k) {
                if ((p_row_1_[k] >= 0) && (theta_col_1_[k] >= 0)) h11_[k] = sink.add(p_row_1_[k], theta_col_1_[k]);
                if ((p_row_1_[k] >= 0) && (theta_col_2_[k] >= 0)) h12_[k] = sink.add(p_row_1_[k], theta_col_2_[k]);
                if ((p_row_2_[k] >= 0) && (theta_col_1_[k] >= 0)) h21_[k] = sink.add(p_row_2_[k], theta_col_1_[k]);
                if ((p_row_2_[k] >= 0) && (theta_col_2_[k] >= 0)) h22_[k] = sink.add(p_row_2_[k], theta_col_2_[k]);
            }
        }

        void fill_feature_values(FeatureWriter& writer, const Eigen::Ref<const RealVect>& Va) const
        {
            for (int k = 0; k < my_size_; ++k) {
                if (data_.status(k) != 0 || off_[static_cast<std::size_t>(k)]) continue;  // saturated, or gone: zero slopes
                const real_type raw = data_.p0(k) + data_.k(k) * (Va(data_.bus1(k)) - Va(data_.bus2(k)));
                const bool side1_ctrl = raw >= 0.;
                // d recv_pu / d |raw|, with recv = (1-lf_recv)(line_in - r line_in^2)
                // and line_in = (1-lf_ctrl) |raw|  (see HvdcDroopData::recv_pu)
                const real_type lf_ctrl = side1_ctrl ? data_.lf1(k) : data_.lf2(k);
                const real_type line_in = (1. - lf_ctrl) * (side1_ctrl ? raw : -raw);
                const real_type recv_slope = (1. - data_.lf1(k)) * (1. - data_.lf2(k)) * (1. - 2. * data_.r(k) * line_in);
                // dp1 = dp1/dtheta1, dp2 = dp2/dtheta1; d/dtheta2 = -d/dtheta1.
                // Controller side: p = +/-raw, slope +/-k. Receiving side:
                // p = -recv(|raw|) with d|raw|/dtheta1 = +/-k, slope -/+ k recv'.
                const real_type dp1 = side1_ctrl ?  data_.k(k) :  data_.k(k) * recv_slope;
                const real_type dp2 = side1_ctrl ? -data_.k(k) * recv_slope : -data_.k(k);
                if (h11_[k] >= 0) writer.add(h11_[k], dp1);
                if (h12_[k] >= 0) writer.add(h12_[k], -dp1);
                if (h21_[k] >= 0) writer.add(h21_[k], dp2);
                if (h22_[k] >= 0) writer.add(h22_[k], -dp2);
            }
        }

        // the flows LEAVE the buses into the hvdc: they ADD to the computed
        // power, ie to the mismatch (mis = V conj(Ybus V) - Sbus + ...)
        void adjust_mismatch(
            const Eigen::Ref<const CplxVect>& V_t,
            const Eigen::Ref<const RealVect>& /*dx*/,
            Eigen::Ref<CplxVect> mis) const
        {
            real_type p1_flow, p2_flow;
            for (int k = 0; k < my_size_; ++k) {
                if (off_[static_cast<std::size_t>(k)]) continue;  // the row trips it: no flow
                const real_type theta_1 = std::arg(V_t(data_.bus1(k)));
                const real_type theta_2 = std::arg(V_t(data_.bus2(k)));
                const real_type raw = data_.p0(k) + data_.k(k) * (theta_1 - theta_2);
                data_.flows_pu(k, raw, p1_flow, p2_flow);
                mis(data_.bus1(k)) += p1_flow;
                mis(data_.bus2(k)) += p2_flow;
            }
        }

        void fill_custom_rows(Eigen::Ref<RealVect> /*res*/,
                              const Eigen::Ref<const RealVect>& /*Va*/,
                              const Eigen::Ref<const RealVect>& /*Vm*/,
                              const Eigen::Ref<const RealVect>& /*dx*/) const {}

        void apply_step(const Eigen::Ref<const RealVect>& /*dx*/) {}

        /**
         * The regime (0 linear, +1 saturated 1 -> 2, -1 saturated 2 -> 1) of each droop
         * line, indexed by its id in the grid; `keep` leaves a line as update_state read it
         * from the grid. A value edit: every regime's Jacobian entries are declared (an
         * outer loop changes it between two solves, see HvdcAcEmulationLimitsLoop).
         */
        void set_status_override(const std::vector<int>& status_per_line, int keep) {
            for (int k = 0; k < my_size_; ++k) {
                const int hvdc_id = data_.hvdc_id[static_cast<std::size_t>(k)];
                if (hvdc_id < 0 || static_cast<std::size_t>(hvdc_id) >= status_per_line.size()) continue;
                const int status = status_per_line[static_cast<std::size_t>(hvdc_id)];
                if (status != keep) data_.status(k) = status;
            }
        }

        // The droop lines a batch row trips (ids in the grid): no flow and zero slopes, in
        // whatever regime, on the entries declared for every regime. For the next update_state().
        void set_tripped_lines(const std::vector<int>& hvdc_ids) { tripped_lines_ = hvdc_ids; }

        void clear() {
            my_size_ = 0;
            data_.clear();
            off_.clear();
            p_row_1_.clear();
            p_row_2_.clear();
            theta_col_1_.clear();
            theta_col_2_.clear();
            h11_.clear();
            h12_.clear();
            h21_.clear();
            h22_.clear();
        }

    private:
        int                  my_size_;
        HvdcDroopSolverData  data_;
        std::vector<int>     tripped_lines_;              // see set_tripped_lines
        std::vector<char>    off_;                        // per droop line: whether the row trips it
        std::vector<int>     p_row_1_, p_row_2_;          // P row of each end bus (-1 if none)
        std::vector<int>     theta_col_1_, theta_col_2_;  // theta column of each end bus (-1 if none)
        std::vector<int>     h11_, h12_, h21_, h22_;      // FeatureSink handles (-1 if entry dropped)
};

/**
 * Transformers whose phase shift or ratio the Newton solves for, or whose phase or ratio tap
 * an outer loop moves between two solves: OpenLoadFlow's PhaseControl and
 * TransformerVoltageControl (both "continuous, then rounded"). Nothing is declared unless an
 * outer-loop algorithm asks (set_controllers, set_ratio_groups): every loop below is then
 * empty and the system is bit-identical to one without this extension.
 *
 * Per declared transformer t (connected at both ends, on two different solver buses), its pi
 * block lives in Ybus, PATCHED BY VALUE whenever its shift a_t, its ratio rho_t or a tap moves
 * (a mutable Ybus handed in by the algorithm, see set_mutable_ybus): the difference to the
 * block stamped there, so whatever else sits on those coefficients keeps its part. A shift or
 * a ratio moves the block as OpenLoadFlow's PiModelArray does, the tap's r, x, g, b kept:
 * y12, y21 rotated by exp(+/- j s (a - a_tap)), s = TrafoContainer::shift_sign, and y11, y12,
 * y21 scaled by f^(2e), f^e, f^e, f = rho / rho_tap, e = TrafoContainer::ratio_exponent.
 *
 * Phase (set_controllers): a CONTROLLER (an active power one) owns a column, a_t (rad, the
 * transformer's `shift_`), and a row, the union of OpenLoadFlow's two equations, chosen by value:
 *     F = a_t - a_target                (control off: BRANCH_TARGET_ALPHA1)
 *     F = P_side(V, a_t) - p_target     (control on:  BRANCH_TARGET_P)
 * Any other phase transformer (a current limiter) owns nothing: only its tap moves.
 *
 * Ratio (set_ratio_groups): a group is the transformers regulating one bus. A SOLVED group
 * of n transformers owns one column per transformer, rho_t (its `ratio_`), and n rows, slot i
 * holding by value one of OpenLoadFlow's equations for controller i:
 *     F = rho_i - rho_target_i                 (its control off: BRANCH_TARGET_RHO1)
 *     F = Vm(bus) - v_target                   (the first one on: BUS_TARGET_V)
 *     F = sum_j rho_j / n - rho_i              (any other one on: DISTR_RHO)
 * so every slot reserves the n columns and the bus' Vm column. The sum and n run over the
 * transformers in this solve: one the solve opens (a contingency, see set_in_solve) is held
 * like a controller off but left out of the others' mean, as OpenLoadFlow drops a disabled
 * branch's terms; a controller merely off stays in it. The transformers of a group
 * that is not solved (hidden by a generator's voltage control) own nothing: only their tap moves.
 * The P and Q rows of a transformer's two buses get dS/da_t, dS/drho_t for its columns. A
 * transformer may not be both a phase controller and in a solved ratio group (its ratio column
 * is then dropped), as OpenLoadFlow does not support both on one branch.
 *
 * Sign conventions as VoltageControl (mis = V conj(Ybus V) - Sbus, res = -F, J = dF/dx).
 */
class LS2G_API BranchControl
{
    public:
        /// the transformers regulating one bus, see the class comment
        struct RatioGroupDecl {
            int bus_solver = -1;          ///< the regulated bus
            real_type target_vm = 1.;     ///< pu
            std::vector<int> trafos;      ///< grid ids, OpenLoadFlow's order (the first one on holds the voltage)
            bool solved = true;           ///< false: hidden, the taps only move
        };

        BranchControl() = default;

        /// the phase transformers to handle (grid ids) and, for each, whether it is a
        /// controller owning a column; read at the next init_topology
        void set_controllers(const std::vector<int> & trafo_ids, const std::vector<char> & with_column) {
            declared_ = trafo_ids;
            declared_column_ = with_column;
        }
        /// the ratio groups to handle; read at the next init_topology
        void set_ratio_groups(const std::vector<RatioGroupDecl> & groups) { declared_groups_ = groups; }
        /// what set_controllers and set_ratio_groups declared (NRSystem::declarations)
        const std::vector<int> & declared_controllers() const { return declared_; }
        const std::vector<char> & declared_columns() const { return declared_column_; }
        const std::vector<RatioGroupDecl> & declared_ratio_groups() const { return declared_groups_; }
        /// forget what belongs to the solve of another system: a copy's are re-bound at its
        /// own first solve (NRSystem::copy_state_from)
        void detach() {
            ybus_ = nullptr;
            V_ = nullptr;
            lsgrid_ = nullptr;
            in_solve_ = nullptr;
        }
        /// the matrix Ybus refers to, writable (null: nothing is patched and nothing declared
        /// may act)
        void set_mutable_ybus(Eigen::SparseMatrix<cplx_type> * ybus) { ybus_ = ybus; }
        /// the system's voltages, read when J is filled
        void bind_voltages(const CplxVect * V) { V_ = V; }

        void update_state(const Base * nr_system_base_ptr, const LSGrid * lsgrid_ptr,
                          const EigenRefConstCplxSpMat & Ybus, const Eigen::Ref<const CplxVect> & Sbus,
                          const Eigen::Ref<const RealVect> & slack_weights);
        void init_topology(const Eigen::Ref<const IntVect> & slack_ids, const Eigen::Ref<const RealVect> & slack_weights,
                           const Eigen::Ref<const IntVect> & pv, const Eigen::Ref<const IntVect> & pq);
        void register_in(NRLedger & ledger);
        void declare_feature_entries(FeatureSink & sink);
        void declare_ordering_constraints(OrderingConstraints & out) const;
        void fill_feature_values(FeatureWriter & writer, const Eigen::Ref<const RealVect> & Va) const;
        void adjust_mismatch(const Eigen::Ref<const CplxVect> & V_t, const Eigen::Ref<const RealVect> & dx,
                             Eigen::Ref<CplxVect> mis) const;
        void fill_custom_rows(Eigen::Ref<RealVect> res, const Eigen::Ref<const RealVect> & Va,
                              const Eigen::Ref<const RealVect> & Vm, const Eigen::Ref<const RealVect> & dx) const;
        void apply_step(const Eigen::Ref<const RealVect> & dx);
        void clear();

        // ----- what an outer loop acts on (by transformer grid id; a no-op for one not handled)
        bool handles(int trafo_id) const { const int k = _index(trafo_id); return k >= 0 && entries_[static_cast<std::size_t>(k)].phase; }
        bool handles_ratio(int trafo_id) const { const int k = _index(trafo_id); return k >= 0 && entries_[static_cast<std::size_t>(k)].ratio; }
        /// switch the active power control of a phase controller on or off (off: its shift
        /// stays where it is)
        void set_control_on(int trafo_id, bool on);
        /// switch the voltage control of a transformer of a solved ratio group on or off (off:
        /// its ratio stays where it is)
        void set_ratio_control_on(int trafo_id, bool on);
        /// move its phase / ratio tap to `position`: its block follows, its shift and ratio are
        /// that tap's
        void set_tap(int trafo_id, int position);
        void set_ratio_tap(int trafo_id, int position);
        real_type shift(int trafo_id) const;
        real_type ratio(int trafo_id) const;
        /// put back the continuous shift / ratio of a transformer whose column is solved (a
        /// no-op for the others), as a Newton step leaves it: its block follows, its tap and
        /// its row's target do not move. For an algorithm that sets the Newton up again in the
        /// middle of a solve (which starts the shifts and ratios again from their taps) and
        /// must resume from where the last solve left them, as OpenLoadFlow does. Inline, so
        /// a plugin can use it on a core built without it.
        void set_shift(int trafo_id, real_type a) {
            const int k = _index(trafo_id);
            if (k < 0 || !std::isfinite(a)) return;
            Entry & e = entries_[static_cast<std::size_t>(k)];
            if (e.out || !e.column) return;
            e.a = a;
            _patch(e);
        }
        void set_ratio(int trafo_id, real_type rho) {
            const int k = _index(trafo_id);
            if (k < 0 || !std::isfinite(rho)) return;
            Entry & e = entries_[static_cast<std::size_t>(k)];
            if (e.out || !e.r_column) return;
            e.rho = rho;
            _patch(e);
        }
        int position(int trafo_id) const;
        int ratio_position(int trafo_id) const;
        /// the phase / ratio tap position of every transformer handled for it, INT_MIN for the
        /// others (by grid id)
        void positions(std::vector<int> & out) const;
        void ratio_positions(std::vector<int> & out) const;
        /// the current through its `side` (1 or 2), pu of that side's base, and its derivative
        /// with respect to the shift
        void current(int trafo_id, int side, real_type & i_pu, real_type & di_da) const;
        /// The transformers the next solve's Ybus holds, read when the entries are reset
        /// (update_state, init_topology): `in_solve(trafo, b1, b2)` is false for a transformer
        /// the solve's row opens (a batch row's contingency, which took its block out of Ybus),
        /// or connects elsewhere than (b1, b2). Such a transformer has nothing stamped in Ybus,
        /// so it is out of the solve and never patched: its taps do not move (set_tap,
        /// set_ratio_tap are no-ops, and its positions stay the grid's) and its controls stay
        /// off. Empty (the default): the grid's own status alone decides.
        void set_in_solve(std::function<bool(int trafo, int b1, int b2)> in_solve) { in_solve_ = std::move(in_solve); }
        /// where the transformers it handles and its ratio groups sit in J (appended to
        /// `out.branches` / `out.ratio_groups`), see OuterControlLayout
        void describe(OuterControlLayout & out) const;

    private:
        struct Entry {
            int trafo = -1;
            bool phase = false;                // handled for its phase (set_controllers)
            bool column = false;               // ... and owning a shift column
            bool ratio = false;                // handled for its ratio (a ratio group)
            bool r_column = false;             // ... and owning a ratio column (a solved group)
            bool out = false;                  // not in this solve's Ybus (set_in_solve)
            int b1 = -1, b2 = -1;              // solver buses
            int k11 = -1, k12 = -1, k21 = -1, k22 = -1;  // Ybus value positions
            real_type sign = 1.;               // TrafoContainer::shift_sign
            real_type rexp = 1.;               // TrafoContainer::ratio_exponent
            int side = 1;                      // the regulated side (phase)
            real_type p_target = 0.;           // pu
            bool control_on = false;           // phase control
            bool r_control_on = false;         // voltage control
            int pos = 0;                       // phase tap position
            int rpos = 0;                      // ratio tap position
            real_type a_tap = 0.;              // the taps' shift
            real_type a = 0.;                  // the shift now
            real_type a_target = 0.;           // the alpha row's target
            real_type rho_tap = 1.;            // the taps' ratio
            real_type rho = 1.;                // the ratio now
            real_type rho_target = 1.;         // the rho row's target
            std::array<cplx_type, 4> applied;  // the block stamped in Ybus now
            std::array<cplx_type, 4> tap;      // the block at the taps
            // ledger
            int col = -1, row = -1, rcol = -1;
            int p1 = -1, q1 = -1, p2 = -1, q2 = -1;      // rows of the two buses
            int th1 = -1, th2 = -1, vm1 = -1, vm2 = -1;  // columns of the two buses
            // feature handles
            int h_p1 = -1, h_q1 = -1, h_p2 = -1, h_q2 = -1;
            int h_a = -1, h_th1 = -1, h_th2 = -1, h_vm1 = -1, h_vm2 = -1;
            int h_rp1 = -1, h_rq1 = -1, h_rp2 = -1, h_rq2 = -1;
        };
        struct RatioGroup {
            int bus = -1;
            real_type target = 1.;
            std::vector<int> members;               // entries
            int vm_col = -1;
            std::vector<int> rows;                  // slot rows
            std::vector<std::vector<int> > h_cols;  // [slot][member] handles on the members' columns
            std::vector<int> h_vm;                  // [slot] handle on the bus' Vm column
        };
        int _index(int trafo_id) const {
            if (trafo_id < 0 || static_cast<std::size_t>(trafo_id) >= index_of_trafo_.size()) return -1;
            return index_of_trafo_[static_cast<std::size_t>(trafo_id)];
        }
        // the members of a group in this solve, the n of its DISTR_RHO rows (see the class
        // comment); at least 1 whenever such a row exists, as its own member is in
        std::size_t _nb_in(const RatioGroup & g) const {
            std::size_t res = 0;
            for (int i : g.members) {
                if (!entries_[static_cast<std::size_t>(i)].out) ++res;
            }
            return res > 0 ? res : 1;
        }
        // the block at shift a and ratio rho (the taps' r, x, g, b)
        static std::array<cplx_type, 4> _block_at(const Entry & e, real_type a, real_type rho) {
            const real_type d = e.sign * (a - e.a_tap);
            const cplx_type rot(std::cos(d), std::sin(d));
            const real_type f = std::pow(rho / e.rho_tap, e.rexp);
            return {e.tap[0] * f * f, e.tap[1] * f * rot, e.tap[2] * f * std::conj(rot), e.tap[3]};
        }
        void _patch(Entry & e);
        void _reset(Entry & e);
        void _retap(Entry & e, int rpos, int pos);
        int _add_entry(int trafo);

        std::vector<int> declared_;
        std::vector<char> declared_column_;
        std::vector<RatioGroupDecl> declared_groups_;
        Eigen::SparseMatrix<cplx_type> * ybus_ = nullptr;
        const CplxVect * V_ = nullptr;
        const LSGrid * lsgrid_ = nullptr;
        std::function<bool(int, int, int)> in_solve_;  // see set_in_solve
        std::vector<Entry> entries_;
        std::vector<RatioGroup> groups_;
        std::vector<int> index_of_trafo_;
};

/**
 * Shunts whose susceptance the Newton solves for, or whose sections an outer loop switches
 * between two solves: OpenLoadFlow's ShuntVoltageControl ("continuous, then rounded"). Nothing
 * is declared unless an outer-loop algorithm asks (set_groups): every loop below is then empty
 * and the system is bit-identical to one without this extension.
 *
 * As OpenLoadFlow, the regulating shunts of one bus are ONE controller with a susceptance B
 * (pu, sn_mva base, positive producing: the bus' Ybus diagonal holds j B), their conductance
 * kept. B lives in Ybus, PATCHED BY VALUE (a mutable Ybus handed in by the algorithm): the
 * difference to what is stamped there. A group is the controllers regulating one bus; a SOLVED
 * one owns a column per controller and one row per controller, slot i holding by value:
 *     F = B_i - B_target_i                    (its control off: SHUNT_TARGET_B)
 *     F = Vm(bus) - v_target                  (the first one on: BUS_TARGET_V)
 *     F = sum_j B_j / n - B_i                 (any other one on: DISTR_SHUNT_B)
 * The controllers of a group that is not solved (hidden by another control) own nothing: only
 * their sections move. The Q row of a controller bus gets dQ/dB = -|V|^2.
 *
 * Sign conventions as VoltageControl (mis = V conj(Ybus V) - Sbus, res = -F, J = dF/dx).
 */
class LS2G_API ShuntControl
{
    public:
        /// the controllers regulating one bus, see the class comment
        struct GroupDecl {
            int bus_solver = -1;                       ///< the regulated bus
            real_type target_vm = 1.;                  ///< pu
            std::vector<int> controller_buses;         ///< solver ids, OpenLoadFlow's order
            std::vector<std::vector<int> > shunts;     ///< per controller bus, its shunts (grid ids)
            bool solved = true;                        ///< false: hidden, the sections only move
        };

        ShuntControl() = default;

        void set_groups(const std::vector<GroupDecl> & groups) { declared_ = groups; }
        /// what set_groups declared (NRSystem::declarations)
        const std::vector<GroupDecl> & declared_groups() const { return declared_; }
        /// see BranchControl::detach
        void detach() {
            ybus_ = nullptr;
            V_ = nullptr;
            lsgrid_ = nullptr;
        }
        void set_mutable_ybus(Eigen::SparseMatrix<cplx_type> * ybus) { ybus_ = ybus; }

        void update_state(const Base * nr_system_base_ptr, const LSGrid * lsgrid_ptr,
                          const EigenRefConstCplxSpMat & Ybus, const Eigen::Ref<const CplxVect> & Sbus,
                          const Eigen::Ref<const RealVect> & slack_weights);
        void init_topology(const Eigen::Ref<const IntVect> & slack_ids, const Eigen::Ref<const RealVect> & slack_weights,
                           const Eigen::Ref<const IntVect> & pv, const Eigen::Ref<const IntVect> & pq);
        void register_in(NRLedger & ledger);
        void declare_feature_entries(FeatureSink & sink);
        void declare_ordering_constraints(OrderingConstraints & out) const;
        void fill_feature_values(FeatureWriter & writer, const Eigen::Ref<const RealVect> & Va) const;
        void adjust_mismatch(const Eigen::Ref<const CplxVect> & V_t, const Eigen::Ref<const RealVect> & dx,
                             Eigen::Ref<CplxVect> mis) const;
        void fill_custom_rows(Eigen::Ref<RealVect> res, const Eigen::Ref<const RealVect> & Va,
                              const Eigen::Ref<const RealVect> & Vm, const Eigen::Ref<const RealVect> & dx) const;
        void apply_step(const Eigen::Ref<const RealVect> & dx);
        void clear();
        /// the system's voltages, read when J is filled
        void bind_voltages(const CplxVect * V) { V_ = V; }

        // ----- what an outer loop acts on (by controller bus, solver id; a no-op for one not handled)
        bool handles(int bus) const { return _index(bus) >= 0; }
        void set_control_on(int bus, bool on);
        /// switch the sections of its shunts (aligned with the declared list): its B follows
        void set_sections(int bus, const std::vector<int> & counts);
        real_type b(int bus) const;
        /// put back the continuous susceptance of a controller bus whose column is solved (a
        /// no-op for the others), as a Newton step leaves it: Ybus follows, its sections and its
        /// row's target do not move. See BranchControl::set_shift. Inline, so a plugin can use
        /// it on a core built without it.
        void set_b(int bus, real_type b) {
            const int k = _index(bus);
            if (k < 0 || !std::isfinite(b)) return;
            Entry & e = entries_[static_cast<std::size_t>(k)];
            if (!e.column) return;
            e.b = b;
            _patch(e);
        }
        /// the section count of every shunt handled, INT_MIN for the others (by grid id)
        void section_counts(std::vector<int> & out) const;
        /// where its controllers and groups sit in J (appended to `out.shunts` /
        /// `out.shunt_groups`), see OuterControlLayout
        void describe(OuterControlLayout & out) const;

    private:
        struct Entry {
            int bus = -1;
            int k = -1;                    // Ybus position of (bus, bus)
            std::vector<int> shunts;
            std::vector<int> counts;
            bool column = false;
            bool on = false;
            real_type b = 0., b_applied = 0., b_target = 0.;
            int col = -1, q_row = -1;
            int h_q = -1;
        };
        struct Group {
            int bus = -1;
            real_type target = 1.;
            std::vector<int> members;
            int vm_col = -1;
            std::vector<int> rows;
            std::vector<std::vector<int> > h_cols;
            std::vector<int> h_vm;
        };
        int _index(int bus) const {
            if (bus < 0 || static_cast<std::size_t>(bus) >= index_of_bus_.size()) return -1;
            return index_of_bus_[static_cast<std::size_t>(bus)];
        }
        void _patch(Entry & e);
        void _reset(Entry & e);

        std::vector<GroupDecl> declared_;
        Eigen::SparseMatrix<cplx_type> * ybus_ = nullptr;
        const CplxVect * V_ = nullptr;
        const LSGrid * lsgrid_ = nullptr;
        std::vector<Entry> entries_;
        std::vector<Group> groups_;
        std::vector<int> index_of_bus_;
        int nb_shunts_ = 0;
};

/**
 * Remote voltage control (generators) + Static Var Compensators (SVC).
 *
 * BORDERED formulation. Per control group g = { controllers c1..cN (remote
 * regulating generators and/or voltage-mode SVCs) regulating the SAME solver bus
 * reg_bus(g) at setpoint v_set(g) }, the regulated bus and all controller buses
 * REMAIN ordinary PQ buses (Base keeps their theta/vm unknowns and P/Q
 * equations untouched). This extension only borders the system with, per group:
 *   - N custom columns Q_c : the reactive injection (pu, GENERATOR convention)
 *     of each controller, claimed with ledger.add_q_unknown(c.bus);
 *   - 1 custom row (voltage constraint)
 *         F_v = Vm(reg) + sum_c s_c.Q_c - v_set = 0
 *     where s_c = slope(c) is non-zero only for a sloped SVC (0 for gens and
 *     non-sloped SVCs: structurally identical, non-singular);
 *   - N-1 custom rows (reactive sharing), with the FIRST controller as reference
 *         F_k = w_1.Q_{k+1} - w_{k+1}.Q_1 = 0,   k = 1..N-1
 *     w_i the sharing keys (cross-weight form, units cancel).
 * N columns vs 1 + (N-1) rows per group: square. With zero groups every loop
 * below is empty: the ledger / J sparsity / results are bit-identical to a build
 * without this extension.
 *
 * Conventions PINNED empirically against pypowsybl OpenLoadFlow (Phase 0 probes,
 * see lightsim2grid/tests/probe_olf_*.py):
 *   - probe #1: OLF satisfies Vm(reg) = v_set - s_pu.Q_c with Q_c in GENERATOR
 *     convention and s_pu = slope_kV_per_MVar * sn_mva / vn_kv(reg). Hence the
 *     +s.Q sign of F_v above (no flip).
 *   - probe #2: reactive sharing is pure proportional-to-range,
 *     Q_i/(qmax_i-qmin_i) = const, so w_i = qmax_i - qmin_i (set in Python).
 *   - probe #3: OLF converges on the singular-for-us configs (controller at a
 *     PV/slack bus, regulated bus = slack or already-PV-via-local-gen, sloped SVC
 *     sharing a bus) but with fallbacks needing bus reclassification we forbid in
 *     v1; LSGrid::fill_voltage_control_solver_data rejects them with a clear error.
 *
 * Sign conventions matched to NRSystem.tpp (_residual: mis = V conj(YV) - Sbus,
 * res(row) -= mis_part; J = dF/dx, solver solves J dx = res = -F):
 *   - adjust_mismatch : mis(c.bus) -= cplx(0, q_c + dx(q_col_c));   (like Sbus)
 *   - fill_custom_rows: res(v_row)     -= Vm(reg)+dx(vm_col) + sum s_c(q_c+dx) - v_set;
 *                       res(share_k)   -= w_1.Qt_{k+1} - w_{k+1}.Qt_1;
 *   - feature J values : (q_row(c.bus), q_col_c) = -1;
 *                        (v_row, vm_col(reg))    = +1;
 *                        (v_row, q_col_svc)      = s_c  (declared for SVC kind);
 *                        (share_k, q_col_{k+1})  = w_1;
 *                        (share_k, q_col_1)      = -w_{k+1};
 *   - apply_step      : q_c += dx(q_col_c);
 *   - update_state    : re-pull the data and reset every q_c = 0 (per-solve init).
 *
 * Feature entries are declared UNCONDITIONALLY (the slope entry is declared for
 * every SVC controller even when its slope is 0) so a setpoint / slope change
 * never alters the J sparsity pattern (KLU symbolic reuse for TimeSeries /
 * ContingencyAnalysis).
 *
 * Must be registered AFTER Base and MultiSlack (it reads q_row(c.bus) and
 * vm_col(reg) from the ledger) and BEFORE Hvdc (which reads the ledger last).
 */
class LS2G_API VoltageControl
{
    public:
        VoltageControl(): my_size_(0) {}

        // pulls the controller data (solver bus ids, pu) from the grid and resets
        // the per-controller reactive state; defined in NRSystemVoltageControl.cpp
        // (needs the full LSGrid type)
        void update_state(
            const Base                       * nr_system_base_ptr,
            const LSGrid                     * lsgrid_ptr,
            const EigenRefConstCplxSpMat     & Ybus,
            const Eigen::Ref<const CplxVect> & Sbus,
            const Eigen::Ref<const RealVect> & slack_weights
        );

        void init_topology(
            const Eigen::Ref<const IntVect>  & /*slack_ids*/,
            const Eigen::Ref<const RealVect> & /*slack_weights*/,
            const Eigen::Ref<const IntVect>  & /*pv*/,
            const Eigen::Ref<const IntVect>  & /*pq*/
        ) {}

        // ContingencyAnalysis "handle_disconnected_grid" mode (see NRSystem::
        // set_masked_buses, which forwards here): scope is a group whose EVERY
        // controller sits on a bus this contingency masks (a stranded group).
        // Their equipment is isolated from the live component -- there is nobody
        // left to hold the regulated bus at v_set -- so the group's voltage row is
        // repurposed (fill_feature_values / fill_custom_rows) from the voltage
        // constraint into a plain "Q_first = 0" pin, freeing the regulated bus back
        // to its own ordinary PQ equations. Its sharing rows are kept as they are:
        // with Q_first = 0 they give Q_c = 0 for every other controller. That
        // reproduces what a rebuilt (single-shot) topology does once the
        // disconnected controllers drop out of the group. A group with only SOME of
        // its controllers stranded needs nothing: its voltage row is held by the live
        // ones (their bus Q rows), the sharing rows still give every Q_c a value, and
        // the stranded ones' land on masked rows, so the live controllers share among
        // themselves as if the others were gone. With the outer loops (may_hold_), a masked
        // controller is never the group's reference and is pinned at 0: once an outer loop
        // holds every live one at a reactive limit, nobody regulates and the regulated bus is
        // free, as in a single solve of the grid without the island. A regulated bus stranded while some
        // controllers stay live cannot be solved (its masked magnitude cannot reach
        // v_set): the batch skips such a row before the solve (see
        // BaseBatchSweep::_skip_rows_stranding_regulated_bus).
        //
        // Only STORES the list here: `data_` may still hold the previous contingency's
        // (or, on a freshly spawned per-thread algo, no) content at this point -- the
        // multi-threaded path calls this before that thread's first update_state() ever
        // runs. group_stranded_ is (re)computed from data_ + masked_buses_ inside
        // update_state() itself, which always runs right after this, once per
        // compute_pf() call, so it is guaranteed to see data_ freshly rebuilt for the
        // very contingency this masked_buses_ belongs to.
        void set_masked_buses(const std::vector<int>& masked_buses)
        {
            masked_buses_ = masked_buses;
        }

        // Gates the extra (v_row, q_col) slot declare_feature_entries reserves for the
        // first controller of each group (see there): only worth it when THIS run might
        // ever call set_masked_buses with a non-empty list. Caller-set, once, before
        // the first declare_feature_entries() it should affect -- see NRSystem::
        // set_may_mask_voltage_control / BaseAlgo::set_may_mask_voltage_control.
        void set_may_mask_voltage_control(bool val) { may_mask_ = val; }

        // Gates what holding any controller by value needs (set_held_controllers): the
        // (v_row, q_col) slot of every group's first controller, and in each sharing row an
        // entry towards every other controller of the group, so that the reference of the
        // sharing can be any active one. Caller-set, before the sparsity build it should
        // affect (an outer loop's declaration, see OuterLoopAlgo); off, nothing changes.
        void set_may_hold_controllers(bool val) { may_hold_ = val; }
        bool may_hold_controllers() const { return may_hold_; }

        // A batch row that trips some controllers (positions in the plan's controller list,
        // an empty list: none). Such a controller is gone, as one on a masked bus: never the
        // reference of its group's sharing, pinned at 0 -- and when none is left to regulate,
        // the regulated bus is free. Values only, in the pattern of the holding form, which
        // set_may_trip_controllers asks for before the sparsity is built. Stored as
        // set_masked_buses does, for the next update_state().
        void set_tripped_controllers(const std::vector<int>& controllers) { tripped_controllers_ = controllers; }
        void set_may_trip_controllers(bool val) { may_trip_ = val; }

        // Hold some controllers at a reactive output by value, for the next Newton solves:
        // an entry of `q_pu_per_controller` (in the plan's controller order) that is finite
        // holds that controller there (its sharing row, or the group's voltage row when
        // the whole group is held, pins it); NaN (or an empty vector) leaves it as the plan
        // has it. Unlike a held controller of the plan, whose frozen output is already in
        // Sbus (a frozen generator), the value is the controller's whole output, nothing of
        // it in Sbus. Needs set_may_hold_controllers; reset by update_state().
        void set_held_controllers(const std::vector<real_type>& q_pu_per_controller) {
            hold_q_ = q_pu_per_controller;
        }

        // The reactive output of every controller (pu, plan order) the next Newton starts
        // from. update_state() restarts them from the plan, so a driver setting the solve up
        // again in the middle of a solve (a pattern rebuilt by an outer loop) hands back the
        // ones it read before (controller_q). Ignored if the controller list changed size.
        void set_controller_q(const Eigen::Ref<const RealVect> & q) {
            if (q.size() == q_.size()) q_ = q;
        }

        // Per-solve override of the groups' voltage set-points, indexed by group
        // (the grid's own plan order). A finite entry replaces that group's v_set for
        // every following solve; NaN (or an empty vector) keeps the grid's own. A
        // generator regulating a bus a group holds does not fix |V| anywhere: its
        // set-point IS this v_set, so a batch that varies generator set-points per row
        // (BaseBatchSweep::modify_gen_v) has to hand it over here -- re-seeding |V| at
        // the regulated bus only moves the starting point, the voltage row then puts it
        // back at the grid's own target. Caller-set, NOT reset by clear() or
        // update_state(), like the pinning above.
        void set_v_set_override(const Eigen::Ref<const RealVect> & v_set) { v_set_override_ = v_set; }

        // Switch held SVCs on, by value (an outer loop's, see VoltageMonitoringLoop): an
        // entry of `target_vm_per_svc` (indexed by SVC id) that is finite releases the held
        // SVC controller of that id and makes it regulate its group's bus at that
        // set-point; NaN (or an empty vector) leaves it as the plan has it. Every held SVC
        // is alone in its group (VoltageControlPlan::_group_and_emit), so releasing it
        // turns the group's "Q = 0" row back into its voltage row -- entries declared
        // either way. Applied to the state update_state() read, so call it after that,
        // before each Newton; the next update_state() starts from the plan again.
        void release_held_svcs(const std::vector<real_type> & target_vm_per_svc) {
            const int nc = data_.n_controllers();
            if (data_.held.size() != nc) return;
            for (int j = 0; j < nc; ++j) {
                if (!data_.is_held(j) || data_.kind(j) != VoltageControlSolverData::SVC) continue;
                const int svc_id = data_.elem_id(j);
                if (svc_id < 0 || static_cast<std::size_t>(svc_id) >= target_vm_per_svc.size()) continue;
                const real_type target = target_vm_per_svc[static_cast<std::size_t>(svc_id)];
                if (!std::isfinite(target)) continue;
                data_.held(j) = 0;
                data_.v_set(data_.group(j)) = target;
            }
        }

        // J row of each group's voltage constraint (group order), what the gradient of
        // a loss with respect to that group's v_set is read from (dF_v/dv_set = -1).
        IntVect group_v_row() const {
            return Eigen::Map<const IntVect>(v_rows_.data(), static_cast<Eigen::Index>(v_rows_.size()));
        }

        // The groups whose voltage row holds no set-point in the current state, so whose
        // v_set no gradient reaches: stranded, or with every controller held (the row then
        // pins the first one at its output, see fill_custom_rows).
        void groups_without_v_set(std::vector<int>& out) const {
            out.clear();
            const int ng = data_.n_groups();
            const bool have_stranded = !group_stranded_.empty();
            for (int g = 0; g < ng; ++g) {
                const bool stranded = have_stranded && group_stranded_[g];
                const bool lost = _holding_form() ? _ref_active(g) < 0 : (stranded || data_.is_held(data_.grp_start(g)));
                if (lost) out.push_back(g);
            }
        }

        // The J row that pins controller j at its held output (`Q_j - held = 0`), -1 when
        // it is not held, or its group is stranded (the row then pins it at 0).
        int hold_row(int j) const {
            if (j < 0 || j >= data_.n_controllers()) return -1;
            const int g = data_.group(j);
            if (!group_stranded_.empty() && group_stranded_[g]) return -1;
            const int off = j - data_.grp_start(g);
            const auto row_of = [&](int k) { return k == 0 ? v_rows_[g] : share_rows_[g][static_cast<std::size_t>(k - 1)]; };
            if (!_holding_form()) return data_.is_held(j) ? row_of(off) : -1;
            if (!_held(j)) return -1;
            const int ref = _ref_active(g);
            // with someone still regulating, the reference's own sharing row pins the first one
            if (ref >= 0 && off == 0) return row_of(ref);
            return row_of(off);
        }

        // claims, per group: N q-unknown columns, 1 voltage row, N-1 sharing rows;
        // caches the controller q rows and the regulated-bus vm columns (the ledger
        // is fully populated by Base / MultiSlack before this runs)
        void register_in(NRLedger& ledger)
        {
            const int nc = data_.n_controllers();
            const int ng = data_.n_groups();
            q_cols_.assign(nc, -1);
            q_rows_.assign(nc, -1);
            ctrl_vm_cols_.assign(nc, -1);
            v_rows_.assign(ng, -1);
            vm_cols_.assign(ng, -1);
            share_rows_.assign(ng, std::vector<int>());
            for (int g = 0; g < ng; ++g) {
                const int first = data_.grp_start(g);
                const int cnt   = data_.grp_count(g);
                for (int off = 0; off < cnt; ++off) {
                    const int j = first + off;
                    q_cols_[j] = ledger.add_q_unknown(data_.bus(j));
                    q_rows_[j] = ledger.q_row(data_.bus(j));
                    ctrl_vm_cols_[j] = ledger.vm_col(data_.bus(j));
                }
                v_rows_[g]  = ledger.add_custom_row();
                vm_cols_[g] = ledger.vm_col(data_.reg_bus(g));
                share_rows_[g].assign(cnt - 1, -1);
                for (int k = 0; k < cnt - 1; ++k) share_rows_[g][k] = ledger.add_custom_row();
            }
        }

        // A group whose voltage row has an entry on a controller's Q column (an SVC's slope,
        // or the slot reserved when the batch may mask a bus or the loops may hold a
        // controller, see declare_feature_entries) is switched by value between "Vm(reg) =
        // target" and a Q form. Its rows sit on the diagonal of its Q columns (allocated
        // together, see register_in): eliminated after the Vm of the regulated bus and of the
        // controller buses, whose pivots on those buses' Q rows fill the rows' Q entries in,
        // they keep a usable pivot in both forms. With several controllers, their Q columns
        // go in the controllers' order (`in_order`): holding the first one rewrites a
        // sharing row onto the first Q column, which must come before that row's own
        // column for the row to keep its pivot. A group that cannot switch adds nothing, and
        // its ordering is AMD's.
        void declare_ordering_constraints(OrderingConstraints& out) const
        {
            const int ng = data_.n_groups();
            for (int g = 0; g < ng; ++g) {
                const int first = data_.grp_start(g);
                const int cnt   = data_.grp_count(g);
                bool switchable = false;
                for (int off = 0; off < cnt; ++off) {
                    if (static_cast<std::size_t>(first + off) < h_slope_.size() && h_slope_[first + off] >= 0) switchable = true;
                }
                if (!switchable) continue;
                OrderingConstraint c;
                c.in_order = true;
                for (int off = 0; off < cnt; ++off) {
                    const int j = first + off;
                    if (q_cols_[j] >= 0) c.follow.push_back(q_cols_[j]);
                    if (ctrl_vm_cols_[j] >= 0) c.lead.push_back(ctrl_vm_cols_[j]);
                }
                // the rows share their indices with the Q columns: listed once
                auto add_row = [&c](int r) {
                    if (r >= 0 && std::find(c.follow.begin(), c.follow.end(), r) == c.follow.end()) c.follow.push_back(r);
                };
                add_row(v_rows_[g]);
                for (int r : share_rows_[g]) add_row(r);
                if (vm_cols_[g] >= 0) c.lead.push_back(vm_cols_[g]);
                if (!c.follow.empty() && !c.lead.empty()) out.push_back(std::move(c));
            }
        }

        // declares, unconditionally, every feature entry of the bordered block
        void declare_feature_entries(FeatureSink& sink)
        {
            const int nc = data_.n_controllers();
            const int ng = data_.n_groups();
            h_qrow_.assign(nc, -1);
            h_slope_.assign(nc, -1);
            h_vm_.assign(ng, -1);
            h_shareA_.assign(ng, std::vector<int>());
            h_shareB_.assign(ng, std::vector<int>());
            h_shareRef_.assign(ng, std::vector<std::vector<int> >());
            for (int g = 0; g < ng; ++g) {
                const int first = data_.grp_start(g);
                const int cnt   = data_.grp_count(g);
                const int v_row = v_rows_[g];
                for (int off = 0; off < cnt; ++off) {
                    const int j = first + off;
                    if (q_rows_[j] >= 0 && q_cols_[j] >= 0) h_qrow_[j] = sink.add(q_rows_[j], q_cols_[j]);
                    // slope coupling Vm(reg) <- s.Q_c, declared for every SVC (slope-independent
                    // pattern, needed regardless of masking) and, ONLY when this run might ever
                    // mask a bus (may_mask_, see set_may_mask_voltage_control), for the first
                    // controller of each group, of any kind: reserved with value 0 in the normal
                    // case so set_masked_buses can repurpose it into a "pin Q_first to 0"
                    // coefficient (see fill_feature_values) without ever touching J's sparsity
                    // pattern. Gating this on may_mask_ keeps every other caller -- plain ac_pf,
                    // TimeSeries, an un-masked batch -- exactly as cheap as before this feature
                    // existed.
                    // ... and for a group whose first controller is HELD (so all of them are,
                    // see VoltageControlSolverData::held): its voltage row is "Q_first = q"
                    if ((data_.kind(j) == VoltageControlSolverData::SVC ||
                         (off == 0 && (may_mask_ || _holding_form() || data_.is_held(j)))) &&
                        v_row >= 0 && q_cols_[j] >= 0)
                        h_slope_[j] = sink.add(v_row, q_cols_[j]);
                }
                if (v_row >= 0 && vm_cols_[g] >= 0) h_vm_[g] = sink.add(v_row, vm_cols_[g]);
                h_shareA_[g].assign(cnt - 1, -1);
                h_shareB_[g].assign(cnt - 1, -1);
                for (int k = 0; k < cnt - 1; ++k) {
                    const int row = share_rows_[g][k];
                    const int col_first = q_cols_[first];
                    const int col_kp1   = q_cols_[first + (k + 1)];
                    if (row >= 0 && col_kp1   >= 0) h_shareA_[g][k] = sink.add(row, col_kp1);
                    if (row >= 0 && col_first >= 0) h_shareB_[g][k] = sink.add(row, col_first);
                }
                // holding by value: each sharing row towards every other controller but the
                // first (its own and the first one's are the two above)
                if (_holding_form()) {
                    h_shareRef_[g].assign(cnt > 1 ? cnt - 1 : 0, std::vector<int>(cnt, -1));
                    for (int k = 0; k < cnt - 1; ++k) {
                        const int row = share_rows_[g][k];
                        for (int m = 1; m < cnt; ++m) {
                            if (m == k + 1) continue;
                            const int col = q_cols_[first + m];
                            if (row >= 0 && col >= 0) h_shareRef_[g][k][static_cast<std::size_t>(m)] = sink.add(row, col);
                        }
                    }
                }
            }
        }

        // held by value (set_held_controllers)
        bool _held_by_value(int j) const {
            return static_cast<std::size_t>(j) < hold_q_.size() && std::isfinite(hold_q_[static_cast<std::size_t>(j)]);
        }
        bool _held(int j) const { return data_.is_held(j) || _held_by_value(j); }
        // the output a held controller holds, and what of it Sbus already carries
        real_type _held_q(int j) const { return _held_by_value(j) ? hold_q_[static_cast<std::size_t>(j)] : q_held_(j); }
        // (a controller the row trips has taken its frozen output out of Sbus with it)
        real_type _q_in_sbus(int j) const { return data_.is_held(j) && !_masked_ctrl(j) ? q_held_(j) : static_cast<real_type>(0.); }
        // the rows written so that any controller may be held or gone
        bool _holding_form() const { return may_hold_ || may_trip_; }

        // The rows of a group when any controller may be held by value (may_hold_): with
        // nobody active, every controller pinned at its held output (the voltage row pins
        // the first one); otherwise the voltage row, and the sharing taken against the first
        // ACTIVE controller `ref` -- the row of `ref` itself, which it does not need, pins
        // the first controller when that one is held.
        //
        // A controller on a bus the contingency masks is gone (ctrl_masked_): never the
        // reference, pinned at 0. So when every live controller is held (an outer loop froze
        // them at a reactive limit), nobody regulates even though a masked one is not held:
        // the regulated bus is free, as in a powerflow of the grid without the island.
        bool _masked_ctrl(int j) const {
            return static_cast<std::size_t>(j) < ctrl_masked_.size() && ctrl_masked_[static_cast<std::size_t>(j)];
        }
        int _ref_active(int g) const {
            const int first = data_.grp_start(g);
            const int cnt = data_.grp_count(g);
            for (int off = 0; off < cnt; ++off) if (!_held(first + off) && !_masked_ctrl(first + off)) return off;
            return -1;
        }
        void _fill_feature_values_holding(FeatureWriter& writer) const
        {
            const int ng = data_.n_groups();
            for (int g = 0; g < ng; ++g) {
                const int first = data_.grp_start(g);
                const int cnt   = data_.grp_count(g);
                const int ref = _ref_active(g);
                for (int off = 0; off < cnt; ++off) {
                    const int j = first + off;
                    if (h_qrow_[j] >= 0) writer.add(h_qrow_[j], static_cast<real_type>(-1.));
                    if (h_slope_[j] >= 0) {
                        const real_type coeff = ref >= 0 ? data_.slope(j)
                                                         : (off == 0 ? static_cast<real_type>(1.) : static_cast<real_type>(0.));
                        writer.add(h_slope_[j], coeff);
                    }
                }
                if (h_vm_[g] >= 0) writer.add(h_vm_[g], ref >= 0 ? static_cast<real_type>(1.) : static_cast<real_type>(0.));
                for (int k = 0; k < cnt - 1; ++k) {
                    const int m = k + 1;  // the controller this row is the sharing row of
                    if (ref < 0 || _held(first + m) || _masked_ctrl(first + m)) {
                        if (h_shareA_[g][k] >= 0) writer.add(h_shareA_[g][k], static_cast<real_type>(1.));
                    } else if (m == ref) {
                        // the first controller is held: this row pins it
                        if (h_shareB_[g][k] >= 0) writer.add(h_shareB_[g][k], static_cast<real_type>(1.));
                    } else {
                        // w_ref.Q_m - w_m.Q_ref
                        if (h_shareA_[g][k] >= 0) writer.add(h_shareA_[g][k], data_.weight(first + ref));
                        const int h_ref = ref == 0 ? h_shareB_[g][k] : h_shareRef_[g][k][static_cast<std::size_t>(ref)];
                        if (h_ref >= 0) writer.add(h_ref, -data_.weight(first + m));
                    }
                }
            }
        }
        void _fill_custom_rows_holding(Eigen::Ref<RealVect> res,
                                       const Eigen::Ref<const RealVect>& Vm,
                                       const Eigen::Ref<const RealVect>& dx) const
        {
            const int ng = data_.n_groups();
            for (int g = 0; g < ng; ++g) {
                const int first = data_.grp_start(g);
                const int cnt   = data_.grp_count(g);
                const int ref = _ref_active(g);
                auto Qt = [&](int off) { return q_(first + off) + dx(q_cols_[first + off]); };
                // a masked controller is pinned at 0, a live held one at its held output
                auto held_q = [&](int off) { return _masked_ctrl(first + off) ? static_cast<real_type>(0.) : _held_q(first + off); };
                if (ref < 0) {
                    res(v_rows_[g]) -= Qt(0) - held_q(0);
                } else {
                    real_type vm_trial = Vm(data_.reg_bus(g));
                    if (vm_cols_[g] >= 0) vm_trial += dx(vm_cols_[g]);
                    real_type slope_term = static_cast<real_type>(0.);
                    for (int off = 0; off < cnt; ++off) slope_term += data_.slope(first + off) * Qt(off);
                    res(v_rows_[g]) -= vm_trial + slope_term - data_.v_set(g);
                }
                for (int k = 0; k < cnt - 1; ++k) {
                    const int m = k + 1;
                    if (ref < 0 || _held(first + m) || _masked_ctrl(first + m)) {
                        res(share_rows_[g][k]) -= Qt(m) - held_q(m);
                    } else if (m == ref) {
                        res(share_rows_[g][k]) -= Qt(0) - held_q(0);
                    } else {
                        res(share_rows_[g][k]) -= data_.weight(first + ref) * Qt(m) - data_.weight(first + m) * Qt(ref);
                    }
                }
            }
        }

        void fill_feature_values(FeatureWriter& writer, const Eigen::Ref<const RealVect>& /*Va*/) const
        {
            if (_holding_form()) { _fill_feature_values_holding(writer); return; }
            const int ng = data_.n_groups();
            const bool have_stranded = !group_stranded_.empty();
            for (int g = 0; g < ng; ++g) {
                const int first = data_.grp_start(g);
                const int cnt   = data_.grp_count(g);
                const bool stranded = have_stranded && group_stranded_[g];
                // every controller held (the first one is held only then): the voltage row
                // is "Q_first = q_held", the same rewrite as a stranded group's
                const bool pinned_vrow = stranded || data_.is_held(first);
                for (int off = 0; off < cnt; ++off) {
                    const int j = first + off;
                    if (h_qrow_[j]  >= 0) writer.add(h_qrow_[j],  static_cast<real_type>(-1.));
                    if (h_slope_[j] >= 0){
                        // stranded: the voltage row is "Q_first = 0", the other controllers
                        // (an SVC's slope slot) leave it
                        const real_type coeff = !pinned_vrow ? data_.slope(j)
                                                             : (off == 0 ? static_cast<real_type>(1.)
                                                                         : static_cast<real_type>(0.));
                        writer.add(h_slope_[j], coeff);
                    }
                }
                // stranded (every controller masked): drop the Vm(reg) coupling -- the row
                // is now "Q_first = 0" (see fill_custom_rows), not the voltage constraint.
                // The sharing rows below are unchanged: they pin the other Q_c to 0 too.
                if (h_vm_[g] >= 0) writer.add(h_vm_[g], pinned_vrow ? static_cast<real_type>(0.) : static_cast<real_type>(1.));
                const real_type w_first = data_.weight(first);
                for (int k = 0; k < cnt - 1; ++k) {
                    // a held controller's sharing row is "Q_c = q_held" instead
                    const bool held = data_.is_held(first + (k + 1));
                    if (h_shareA_[g][k] >= 0) writer.add(h_shareA_[g][k], held ? static_cast<real_type>(1.) : w_first);
                    if (h_shareB_[g][k] >= 0) writer.add(h_shareB_[g][k], held ? static_cast<real_type>(0.)
                                                                              : -data_.weight(first + (k + 1)));
                }
            }
        }

        // the controller reactive injection subtracts from the mismatch like Sbus
        void adjust_mismatch(const Eigen::Ref<const CplxVect>& /*V_t*/, const Eigen::Ref<const RealVect>& dx, Eigen::Ref<CplxVect> mis) const
        {
            const int nc = data_.n_controllers();
            // a held controller's frozen output is already in Sbus (it is a PQ generator
            // there): only what it moves away from it enters here
            for (int j = 0; j < nc; ++j)
                mis(data_.bus(j)) -= cplx_type(static_cast<real_type>(0.), q_(j) + dx(q_cols_[j]) - _q_in_sbus(j));
        }

        // the bordered voltage and sharing rows
        void fill_custom_rows(Eigen::Ref<RealVect> res,
                              const Eigen::Ref<const RealVect>& /*Va*/,
                              const Eigen::Ref<const RealVect>& Vm,
                              const Eigen::Ref<const RealVect>& dx) const
        {
            if (_holding_form()) { _fill_custom_rows_holding(res, Vm, dx); return; }
            const int ng = data_.n_groups();
            const bool have_stranded = !group_stranded_.empty();
            for (int g = 0; g < ng; ++g) {
                const int first = data_.grp_start(g);
                const int cnt   = data_.grp_count(g);
                const real_type Qt_first = q_(first) + dx(q_cols_[first]);
                if (have_stranded && group_stranded_[g]) {
                    // stranded group (every controller masked): pin Q_first = 0 instead
                    // of the voltage constraint (see set_masked_buses); the sharing rows
                    // below then pin the others to 0
                    res(v_rows_[g]) -= Qt_first;
                } else if (data_.is_held(first)) {
                    // every controller held: nobody regulates, the first one holds its
                    // frozen output (and the sharing rows below the others theirs)
                    res(v_rows_[g]) -= Qt_first - q_held_(first);
                } else {
                    // voltage constraint  Vm(reg) + sum s_c.Q_c - v_set
                    real_type vm_trial = Vm(data_.reg_bus(g));
                    if (vm_cols_[g] >= 0) vm_trial += dx(vm_cols_[g]);
                    real_type slope_term = static_cast<real_type>(0.);
                    for (int off = 0; off < cnt; ++off) {
                        const int j = first + off;
                        slope_term += data_.slope(j) * (q_(j) + dx(q_cols_[j]));
                    }
                    res(v_rows_[g]) -= vm_trial + slope_term - data_.v_set(g);
                }
                // sharing rows w_1.Q_{k+1} - w_{k+1}.Q_1
                const real_type w_first  = data_.weight(first);
                for (int k = 0; k < cnt - 1; ++k) {
                    const int j = first + (k + 1);
                    const real_type Qt_j = q_(j) + dx(q_cols_[j]);
                    if (data_.is_held(j)) res(share_rows_[g][k]) -= Qt_j - q_held_(j);
                    else res(share_rows_[g][k]) -= w_first * Qt_j - data_.weight(j) * Qt_first;
                }
            }
        }

        void apply_step(const Eigen::Ref<const RealVect>& dx)
        {
            const int nc = data_.n_controllers();
            for (int j = 0; j < nc; ++j) q_(j) += dx(q_cols_[j]);
        }

        void clear() {
            my_size_ = 0;
            data_.clear();
            q_ = RealVect();
            q_held_ = RealVect();
            q_cols_.clear();
            q_rows_.clear();
            v_rows_.clear();
            vm_cols_.clear();
            share_rows_.clear();
            h_qrow_.clear();
            h_slope_.clear();
            h_vm_.clear();
            h_shareA_.clear();
            h_shareB_.clear();
            masked_buses_.clear();
            group_stranded_.clear();
            ctrl_masked_.clear();
        }

        // number of controllers of the current solve (valid after update_state)
        int n_controllers() const { return my_size_; }

        // converged reactive injection per controller (pu, registration order)
        Eigen::Ref<const RealVect>  controller_q()       const { return q_; }
        Eigen::Ref<const IntVect>   controller_kind()    const { return data_.kind; }
        Eigen::Ref<const IntVect>   controller_elem_id() const { return data_.elem_id; }
        // J column of each controller's own Q unknown (controller registration
        // order, matching controller_q()/controller_kind()/controller_elem_id()).
        // NOT the same as the ledger's bus-keyed q_to_J_col (NRLedger::
        // add_q_unknown's own doc: that map is "sugar" for introspection and
        // only keeps the LAST controller registered at a given bus) -- callers
        // needing the true per-controller column (e.g. an external solver
        // rebuilding this bordered block, like gpusim2grid) whenever two
        // controllers share a bus MUST use this, not q_to_J_col.
        IntVect controller_q_col() const {
            return Eigen::Map<const IntVect>(q_cols_.data(), static_cast<Eigen::Index>(q_cols_.size()));
        }

    private:
        // (re)derive group_stranded_ from the just-refreshed data_ and the stored
        // masked_buses_ (see set_masked_buses above for why this can't run there
        // directly). Called from update_state(), once per compute_pf() call, right
        // after data_ is rebuilt -- cheap: ng and masked_buses_ are both tiny.
        void _recompute_group_stranded()
        {
            const int ng = data_.n_groups();
            group_stranded_.assign(ng, 0);
            ctrl_masked_.assign(static_cast<std::size_t>(data_.n_controllers()), 0);
            for (int j : tripped_controllers_) {
                if (j < 0 || j >= data_.n_controllers()) continue;
                ctrl_masked_[static_cast<std::size_t>(j)] = 1;
                q_(j) = static_cast<real_type>(0.);
            }
            if (masked_buses_.empty()) return;
            for (int j = 0; j < data_.n_controllers(); ++j) {
                if (std::find(masked_buses_.begin(), masked_buses_.end(), data_.bus(j)) != masked_buses_.end())
                    ctrl_masked_[static_cast<std::size_t>(j)] = 1;
            }
            for (int g = 0; g < ng; ++g) {
                const int first = data_.grp_start(g);
                const int cnt   = data_.grp_count(g);
                if (cnt <= 0) continue;
                // only the ACTIVE controllers hold the bus: a held one is pinned whatever
                // its bus, and a group of held ones only is never stranded
                bool all_masked = true;
                bool any_active = false;
                for (int off = 0; off < cnt && all_masked; ++off) {
                    if (data_.is_held(first + off)) continue;
                    any_active = true;
                    const int ctrl_bus = data_.bus(first + off);
                    all_masked = std::find(masked_buses_.begin(), masked_buses_.end(), ctrl_bus) != masked_buses_.end();
                }
                if (all_masked && any_active) group_stranded_[g] = 1;
            }
        }

        // Caller-set run config, NOT reset by clear() (see set_may_mask_voltage_control):
        // whether the first controller's Jacobian slot is worth reserving in
        // declare_feature_entries. The batch code that owns this decision
        // (BaseBatchSweep::_maybe_prepare_masks) re-asserts it before every
        // compute(), so it never actually goes stale across a clear_jacobian().
        bool                           may_mask_ = false;
        bool                           may_hold_ = false;    // see set_may_hold_controllers
        bool                           may_trip_ = false;    // see set_may_trip_controllers
        std::vector<int>               tripped_controllers_; // see set_tripped_controllers
        std::vector<real_type>         hold_q_;              // see set_held_controllers, pu, NaN: not held
        // handle (share_row k, q_col m) per group, sharing row, controller (-1 where none):
        // the entries towards every other controller of the group (may_hold_)
        std::vector<std::vector<std::vector<int> > > h_shareRef_;
        int                            my_size_;     // number of controllers
        VoltageControlSolverData       data_;        // per-solve controller data (refreshed every update_state)
        RealVect                       v_set_override_;  // per group, NaN = grid's own (see set_v_set_override)
        RealVect                       q_;           // running reactive injection per controller (pu, gen convention)
        RealVect                       q_held_;      // per controller, the frozen output a held one holds (pu), 0 otherwise
        std::vector<int>               q_cols_;      // J column of each controller's Q unknown
        std::vector<int>               q_rows_;      // q_row of each controller bus (-1 if none)
        std::vector<int>               ctrl_vm_cols_; // vm_col of each controller bus (-1 if none)
        std::vector<int>               v_rows_;      // voltage row of each group
        std::vector<int>               vm_cols_;     // vm column of each group's regulated bus (-1 if none)
        std::vector<std::vector<int> > share_rows_;  // sharing rows of each group (size N-1)
        std::vector<int>               h_qrow_;      // handle (q_row, q_col) per controller
        std::vector<int>               h_slope_;     // handle (v_row, q_col) per controller (-1 unless
                                                       // SVC or, when masking, the first controller
                                                       // of its group -- see declare_feature_entries
                                                       // / set_masked_buses)
        std::vector<int>               h_vm_;        // handle (v_row, vm_col) per group
        std::vector<std::vector<int> > h_shareA_;    // handle (share_row, q_col_{k+1}) per group
        std::vector<std::vector<int> > h_shareB_;    // handle (share_row, q_col_1) per group
        std::vector<int>               masked_buses_;    // last set_masked_buses() argument, verbatim
        std::vector<char>              ctrl_masked_;     // per controller: 1 iff gone: its bus is masked, or the row trips it
        std::vector<char>              group_stranded_;  // per group: 1 iff the bus of each of its
                                                           // controllers is masked; derived from
                                                           // masked_buses_ by _recompute_group_stranded(),
                                                           // called from update_state(); empty when unset
};


// ---- NRSystem<Base, Rest...> ----------------------------------------------------

/**
 * Composable Newton-Raphson system: a Base block (single-slack core) plus any
 * number of extensions (e.g. MultiSlack), all registered in a central NRLedger.
 *
 * 3-phase interface:
 *   Phase 1  — init_topology(): components compute their index sets, then claim
 *              their equations (J rows) / unknowns (J columns) in the ledger.
 *              Call when pv/pq/slack topology changes.
 *   Phase 1.5— update_state():  updates V/Sbus pointers. Call every compute_pf.
 *   Phase 2  — build_J_sparsity(): symbolic J build + value maps. Call when
 *              topology changes.
 *   Phase 3  — fill_J(): fast numerical fill via the value maps. Call each
 *              factorisation.
 *
 * All the dS-derived Jacobian entries (∂(P or Q mismatch at bus i)/∂(θ or Vm
 * at bus j), which exist iff Ybus(i, j) != 0) are generated by ONE generic
 * pass over the Ybus nonzeros, for every component at once: the ledger says
 * which buses own a P/Q equation and a θ/Vm unknown. Components only declare
 * their feature-specific (non dS-derived) entries through the FeatureSink.
 *
 * Likewise the residual P/Q rows, the voltage updates (apply_step /
 * _compute_trial_V) and the scaling reductions (max_abs_dtheta / max_abs_dvm)
 * are generic loops over the ledger's (bus, row) / (bus, col) pair lists;
 * components only handle their own custom rows and non-voltage state.
 *
 * Layout: each component registers its bus-owned rows / columns in INCREASING
 * BUS INDEX order, components in declaration order (Base first). Several
 * contributions may resolve to the same J position, so fill_J zeroes J then
 * accumulates (+=).
 */
// whether T is one of Ts (a recursive trait: the core stays C++14)
template <class T, class... Ts>
struct nr_is_one_of : std::false_type {};
template <class T, class U, class... Ts>
struct nr_is_one_of<T, U, Ts...>
    : std::conditional<std::is_same<T, U>::value, std::true_type, nr_is_one_of<T, Ts...> >::type {};

template <typename... Rest>
class NRSystem<Base, Rest...>
{
public:
    // whether the slack is distributed (the MultiSlack extension is in Rest...)
    static constexpr bool HAS_MULTI_SLACK = nr_is_one_of<MultiSlack, Rest...>::value;

    NRSystem() noexcept:
        timer_dSbus_(0.),
        timer_fillJ_(0.),
        masked_dirty_(false),
        lsgrid_ptr_(nullptr),
        Ybus_ref_(_EmptySpMat),
        Sbus_data_ptr_(nullptr),
        Sbus_size_(0) {}

    virtual ~NRSystem() = default;

    // ----- Phase 1: topology init (call when pv/pq/slack topology changes) -------

    void init_topology(
        const Eigen::Ref<const IntVect>  & slack_ids,
        const Eigen::Ref<const RealVect> & slack_weights,
        const Eigen::Ref<const IntVect>  & pv,
        const Eigen::Ref<const IntVect>  & pq);

    // ----- Phase 1.5: per-compute_pf state update (cheap) -----------------------

    void update_state(
        const LSGrid                     * lsgrid_ptr,
        const EigenRefConstCplxSpMat     & Ybus,
        const Eigen::Ref<const CplxVect> & V_init,
        const Eigen::Ref<const CplxVect> & Sbus,
        const Eigen::Ref<const RealVect> & slack_weights);

    // ----- Phase 2: build J sparsity + value maps -------------------------------

    void build_J_sparsity();

    // ----- Phase 3: fill J numerically -------------------------------------------

    void fill_J();
    // reuse_ybus_v: take Ybus . V from the last residual instead of recomputing it, when
    // that residual was evaluated at this V with this Ybus (see ybus_v_at_V_); NRAlgo's
    // loop asks for it, where the residual it just read always precedes the fill
    void fill_internal_variables(bool reuse_ybus_v = false);

    // What the components know of the elimination order the Jacobian wants (see
    // OrderingConstraints), for a linear solver that orders with it. Valid once the
    // sparsity is built; empty on a system without rows switched by value.
    OrderingConstraints ordering_constraints() const {
        OrderingConstraints out;
        base_.declare_ordering_constraints(out);
        _declare_ordering_constraints_extensions(out, std::make_index_sequence<sizeof...(Rest)>{});
        return out;
    }

    // ----- bus masking (ContingencyAnalysis "handle disconnected grid" mode) ------
    // Mark some solver buses as "masked": their P/Q mismatch rows are replaced by
    // trivial identity rows (so dx == 0 on those buses), which keeps the Jacobian
    // non-singular when a contingency isolates them from the live component. This
    // is a pure value-level change: the J sparsity pattern / dimension are NOT
    // touched, so the symbolic factorization is reused (no analyze()). An empty
    // vector (the default) disables masking and reproduces the unmasked behaviour
    // bit-for-bit. solver_bus_ids must never include the reference slack.
    void set_masked_buses(const std::vector<int>& solver_bus_ids) {
        // the same set again (a driver hands it over before every Newton) keeps the
        // positions resolved for it: finding them is a pass over all of J's nonzeros
        if (solver_bus_ids != masked_buses_) {
            masked_buses_ = solver_bus_ids;
            masked_dirty_ = true;
        }
        // forward to the VoltageControl extension when present (both AC
        // instantiations carry it -- see the SingleSlackNRSystem / MultiSlackNRSystem
        // aliases below): lets the voltage row of a group whose controllers are all
        // stranded be
        // repurposed instead of staying structurally singular. A no-op elsewhere
        // (_find_extension returns nullptr when VoltageControl is not in Rest...).
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->set_masked_buses(masked_buses_);
    }

    // Mark some solver buses as "PV pinned": ONLY their Q mismatch row is replaced
    // by a trivial identity row (J[q_row, vm_col] = 1, rest of the row zero, residual
    // zero), so dVm == 0 there and the bus keeps the magnitude it was initialised
    // with -- its generator's setpoint. This is how a bus that Base reserved a Vm
    // unknown + Q equation for (see Base::set_switchable_vm_buses) is made to behave
    // as PV again, WITHOUT touching the J sparsity: the caller flips it per solve and
    // the symbolic factorization is reused.
    //
    // The complement of set_masked_buses above, which identity-pins BOTH the P and
    // the Q row of a bus the grid no longer reaches. A bus in both lists is fine --
    // masking wins, and both its rows go to identity.
    //
    // An empty vector (the default) disables it and reproduces the unpinned
    // behaviour bit-for-bit. A bus with no Q row (an ordinary PV bus Base reserved
    // nothing for) is silently ignored: q_row() answers -1 and there is nothing to
    // pin. Pass the buses that are PV in THIS scenario, not the ones that are PQ.
    void set_pv_pinned_buses(const std::vector<int>& solver_bus_ids) {
        // the same set again keeps the resolved positions, as for set_masked_buses
        if (solver_bus_ids != pv_pinned_buses_) {
            pv_pinned_buses_ = solver_bus_ids;
            masked_dirty_ = true;
        }
    }

    // Whether the stranded-controller Jacobian slot (see VoltageControl::
    // declare_feature_entries) is worth reserving at all: only set_masked_buses()
    // above is ever able to use it, and only ContingencyAnalysis / ScenarioSweep's
    // handle_disconnected_grid mode ever calls that. Must be called before the
    // first build_J_sparsity() this should affect (see BaseAlgo::
    // set_may_mask_voltage_control's doc for the caller-side invalidation this
    // implies if it is ever flipped after sparsity was already built).
    void set_may_mask_voltage_control(bool val) {
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->set_may_mask_voltage_control(val);
    }

    // Per-line droop regime of the Hvdc extension, see Hvdc::set_status_override. No-op
    // without the extension.
    void set_hvdc_status_override(const std::vector<int>& status_per_line, int keep) {
        Hvdc* hvdc = _find_extension<Hvdc>();
        if (hvdc != nullptr) hvdc->set_status_override(status_per_line, keep);
    }

    // Slack participants that stay pv / pq buses, and their weights by value, see
    // MultiSlack::set_slack_participant_buses / set_slack_weights. No-ops without the
    // extension (has_multi_slack).
    bool has_multi_slack() const { return _find_extension<MultiSlack>() != nullptr; }
    void set_slack_participant_buses(const std::vector<int> & solver_bus_ids) {
        MultiSlack* ms = _find_extension<MultiSlack>();
        if (ms != nullptr) ms->set_slack_participant_buses(solver_bus_ids);
    }
    void set_slack_weights(const Eigen::Ref<const RealVect> & slack_weights) {
        MultiSlack* ms = _find_extension<MultiSlack>();
        if (ms != nullptr) ms->set_slack_weights(slack_weights);
    }

    // Holding voltage controllers by value, see VoltageControl::set_may_hold_controllers /
    // set_held_voltage_controllers. No-op without the extension.
    void set_may_hold_voltage_controllers(bool val) {
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->set_may_hold_controllers(val);
    }
    void set_tripped_hvdc_lines(const std::vector<int> & hvdc_ids) {
        Hvdc* hvdc = _find_extension<Hvdc>();
        if (hvdc != nullptr) hvdc->set_tripped_lines(hvdc_ids);
    }
    void set_may_trip_voltage_controllers(bool val) {
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->set_may_trip_controllers(val);
    }
    void set_tripped_voltage_controllers(const std::vector<int> & controllers) {
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->set_tripped_controllers(controllers);
    }
    void set_held_voltage_controllers(const std::vector<real_type> & q_pu_per_controller) {
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->set_held_controllers(q_pu_per_controller);
    }

    // The controllers' reactive outputs the next Newton starts from, see
    // VoltageControl::set_controller_q. No-op without the extension.
    void set_controller_q(const Eigen::Ref<const RealVect> & q) {
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->set_controller_q(q);
    }

    // The BranchControl extension, see BranchControl. No-ops (and null / empty answers) without it.
    void set_phase_controllers(const std::vector<int> & trafo_ids, const std::vector<char> & with_column) {
        BranchControl* ps = _find_extension<BranchControl>();
        if (ps != nullptr) ps->set_controllers(trafo_ids, with_column);
    }
    void set_shunt_groups(const std::vector<ShuntControl::GroupDecl> & groups) {
        ShuntControl* sc = _find_extension<ShuntControl>();
        if (sc != nullptr) sc->set_groups(groups);
    }
    ShuntControl * shunt_control() { return _find_extension<ShuntControl>(); }
    const ShuntControl * shunt_control() const { return _find_extension<ShuntControl>(); }
    void set_ratio_groups(const std::vector<BranchControl::RatioGroupDecl> & groups) {
        BranchControl* bc = _find_extension<BranchControl>();
        if (bc != nullptr) bc->set_ratio_groups(groups);
    }
    void set_branch_mutable_ybus(Eigen::SparseMatrix<cplx_type> * ybus) {
        BranchControl* ps = _find_extension<BranchControl>();
        if (ps != nullptr) ps->set_mutable_ybus(ybus);
        ShuntControl* sc = _find_extension<ShuntControl>();
        if (sc != nullptr) sc->set_mutable_ybus(ybus);
    }
    BranchControl * branch_control() { return _find_extension<BranchControl>(); }
    const BranchControl * branch_control() const { return _find_extension<BranchControl>(); }

    // Held SVCs switched on, see VoltageControl::release_held_svcs. No-op without the
    // extension.
    void release_held_svcs(const std::vector<real_type> & target_vm_per_svc) {
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->release_held_svcs(target_vm_per_svc);
    }

    // Per-solve group set-points of the VoltageControl extension (NaN = the grid's
    // own), see VoltageControl::set_v_set_override. No-op without the extension.
    void set_voltage_control_v_set(const Eigen::Ref<const RealVect> & v_set) {
        VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->set_v_set_override(v_set);
    }

    // ----- copies (BaseAlgo::clone) -------------------------------------------------
    //
    // This system becomes a copy of `other`: its layout (ledger, J and its value maps, each
    // extension's state), its run configuration and the values its last solve left, so that
    // the next solve needs no rebuild. What points outside the system -- the grid, the
    // caller's Ybus and Sbus, the owner's mismatch buffers, the outer loops' mutable Ybus and
    // their per-solve closure -- is dropped: it is all re-bound at the start of every solve
    // (setup, update_state, NROuterInner::setup), so a copy never reaches `other`'s.
    void copy_state_from(const NRSystem & other) {
        if (&other == this) return;
        *this = other;
        lsgrid_ptr_ = nullptr;
        Ybus_ref_ = EigenRefConstCplxSpMat(_EmptySpMat);
        Sbus_data_ptr_ = nullptr;
        Sbus_size_ = 0;
        ybus_v_ptr_ = nullptr;
        mis_ptr_ = nullptr;
        ybus_v_at_V_ = false;
        BranchControl* bc = _find_extension<BranchControl>();
        if (bc != nullptr) bc->detach();
        ShuntControl* sc = _find_extension<ShuntControl>();
        if (sc != nullptr) sc->detach();
    }

    // What a caller or the outer loops' controls declared, to be read at the next sparsity
    // build: switchable buses, slack participants, held voltage controllers, phase
    // transformers, ratio and shunt groups. Two copies of one system whose declarations agree
    // build the same J. Compared by a cloned algorithm, whose new outer-loop controls declare
    // again into the copy (NRAlgo::setup).
    struct Declarations {
        std::set<int> switchable_vm_buses;
        std::vector<int> slack_participant_buses;
        bool may_hold_controllers = false;
        std::vector<int> phase_trafos;
        std::vector<char> phase_columns;
        std::vector<BranchControl::RatioGroupDecl> ratio_groups;
        std::vector<ShuntControl::GroupDecl> shunt_groups;

        bool operator==(const Declarations & o) const {
            if (switchable_vm_buses != o.switchable_vm_buses ||
                slack_participant_buses != o.slack_participant_buses ||
                may_hold_controllers != o.may_hold_controllers ||
                phase_trafos != o.phase_trafos || phase_columns != o.phase_columns ||
                ratio_groups.size() != o.ratio_groups.size() ||
                shunt_groups.size() != o.shunt_groups.size()) return false;
            for (std::size_t k = 0; k < ratio_groups.size(); ++k) {
                const BranchControl::RatioGroupDecl & a = ratio_groups[k];
                const BranchControl::RatioGroupDecl & b = o.ratio_groups[k];
                if (a.bus_solver != b.bus_solver || a.target_vm != b.target_vm ||
                    a.trafos != b.trafos || a.solved != b.solved) return false;
            }
            for (std::size_t k = 0; k < shunt_groups.size(); ++k) {
                const ShuntControl::GroupDecl & a = shunt_groups[k];
                const ShuntControl::GroupDecl & b = o.shunt_groups[k];
                if (a.bus_solver != b.bus_solver || a.target_vm != b.target_vm ||
                    a.controller_buses != b.controller_buses || a.shunts != b.shunts ||
                    a.solved != b.solved) return false;
            }
            return true;
        }
        bool operator!=(const Declarations & o) const { return !(*this == o); }
    };
    Declarations declarations() const {
        Declarations res;
        res.switchable_vm_buses = base_.switchable_vm_buses();
        const MultiSlack* ms = _find_extension<MultiSlack>();
        if (ms != nullptr) res.slack_participant_buses = ms->slack_participant_buses();
        const VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) res.may_hold_controllers = vc->may_hold_controllers();
        const BranchControl* bc = _find_extension<BranchControl>();
        if (bc != nullptr) {
            res.phase_trafos = bc->declared_controllers();
            res.phase_columns = bc->declared_columns();
            res.ratio_groups = bc->declared_ratio_groups();
        }
        const ShuntControl* sc = _find_extension<ShuntControl>();
        if (sc != nullptr) res.shunt_groups = sc->declared_groups();
        return res;
    }

    // Reserve a Vm unknown + a Q equation for each of these PV buses, so their
    // labelling can be flipped later with set_pv_pinned_buses at no sparsity cost.
    // Like set_may_mask_voltage_control, this must be called BEFORE the
    // build_J_sparsity() that is to account for it -- the caller forces that build
    // by raising the solver control's pv_changed once. See Base::
    // set_switchable_vm_buses for the full contract.
    void set_switchable_vm_buses(const std::vector<int>& solver_bus_ids) {
        base_.set_switchable_vm_buses(solver_bus_ids);
    }

    // see BaseAlgo::set_start_polar_cache and update_state. Turning it off drops
    // the cache, so the next solve pays the two passes as it always did.
    void set_start_polar_cache(bool val) {
        start_polar_cache_ = val;
        if(!val){
            init_V_cache_  = CplxVect();
            init_Va_cache_ = RealVect();
            init_Vm_cache_ = RealVect();
        }
    }

    // ----- NR iteration primitives -----------------------------------------------

    RealVect   mismatch()                           const;
    // same value as mismatch(), written into a caller-owned vector (which must
    // already have total_state_variables() coefficients). Lets the NR loop
    // refresh its residual in place instead of allocating -- and then freeing
    // -- a fresh one on every iteration.
    void       mismatch_into(Eigen::Ref<RealVect> res) const;
    void       apply_step(const Eigen::Ref<const RealVect>& dx);
    real_type  mismatch_sq_norm_at(const Eigen::Ref<const RealVect>& dx) const;
    // ||mismatch at the current state||^2, i.e. mismatch_sq_norm_at(0) without
    // materialising the zero step vector the caller would otherwise build on
    // every call (a line search does this once per NR iteration). It really is
    // the zero-step call -- same reconstruct-then-evaluate path, same value to
    // the last bit -- not a shortcut through V_.
    real_type  mismatch_sq_norm_at_current() const;

    /**
     * Distributed slack: re-derive the `slack_absorbed` unknown from the residual
     * `res` that was JUST evaluated (mismatch() / mismatch_into()), and fold the
     * change into `res` and into the per-bus mismatch buffer.
     *
     * Called once per solve, between the first residual evaluation and the first
     * convergence test (see NRAlgo::compute_pf). It replaces the per-solve initial
     * guess `Re(sum(Sbus))` -- which is only the right answer at a flat start of a
     * lossless grid whose whole right-hand side is Sbus -- by the value that closes
     * the grid's active power balance at the starting voltages. Two consequences:
     *
     *   - a voltage that already satisfies the KCL (the output of another
     *     powerflow, the previous row of a time series) now converges in ZERO
     *     iterations instead of at least one, because the slack was the only
     *     thing left wrong about it;
     *   - anything contributing to the right-hand side WITHOUT going through
     *     Sbus (the angle-droop hvdc flows, the shunt / line charging drawn at
     *     the starting voltages) is accounted for, where summing Sbus ignored it.
     *
     * The cost is one pass over the P rows of a residual the caller has already
     * paid for: no Ybus . V product, no second residual (see
     * MultiSlack::absorb_balance for why a correction is exact here).
     *
     * A no-op -- and `false` -- without the MultiSlack extension (single-slack
     * instantiation), or when the participation weights are degenerate.
     */
    bool calibrate_slack_absorbed(Eigen::Ref<RealVect> res);

    // Direct, allocation-light update of the LAST-registered extension's
    // `count` feature entries, identified purely by count and position (the
    // caller -- e.g. an extension whose declare_feature_entries reserved
    // exactly `count` trailing slots -- is responsible for knowing its own
    // count). Adds deltas[i] into the J_.valuePtr() position already
    // resolved (in build_J_sparsity) for feature handle
    // `sink_.size() - count + i`, bypassing fill_internal_variables()/
    // fill_J() entirely. For extensions whose value needs to change faster
    // than the rest of J (e.g. Levenberg-Marquardt diagonal damping; see
    // examples/lm_algorithm/). Not diagonal- or LM-specific: it only knows
    // "update these already-declared feature positions."
    void update_trailing_feature_values(int count, const Eigen::Ref<const RealVect>& deltas);

    // ----- continuation powerflow (CPF) primitives --------------------------------
    //
    // Right-hand side of the tangent system J . z = rhs, for the parametrised
    // problem F(x, lam) = Scomp(x) - Sbus - lam . dir, whose dF/dlam is -dir.
    //
    // The projection is exactly the one _residual_into performs on Sbus, and for the
    // same reason: `res` there is `Sbus - Scomp` (the residual is NEGATED, see
    // NRAlgo::compute_pf, which solves J . dx = res and applies +dx), so the Sbus
    // term enters a P row with a PLUS sign. Hence rhs(p_row(b)) = +Re(dir(b)) and
    // rhs(q_row(b)) = +Im(dir(b)).
    //
    // Custom rows (MultiSlack, Hvdc, VoltageControl) get zero: none of them depends
    // on lam. Masked and PV-pinned rows get zero too, matching the identity rows
    // fill_J writes for them -- so a masked bus contributes no tangent, exactly as it
    // contributes no residual.
    //
    // Accumulates (+=) over the ledger's pair lists, like _residual_into, so a bus
    // registered more than once sums rather than overwrites.
    void cpf_rhs_into(Eigen::Ref<RealVect> rhs, const Eigen::Ref<const CplxVect>& dir) const;

    // V_pred = (Va_ + coeff . z_theta, Vm_ + coeff . z_vm) in polar form, using the
    // same ledger-driven (bus, col) walk as apply_step -- so a component that owns a
    // voltage unknown is predicted exactly where the corrector would step it. The
    // system's own state is NOT modified: this writes a trial voltage for the
    // corrector to start from.
    void cpf_predict_into(CplxVect& V_pred, const Eigen::Ref<const RealVect>& z, real_type coeff) const;

    // ----- uniform start (LSGrid::set_uniform_voltage_start), buses back to PV --------
    //
    // The first iteration of a solve whose grid published the caller's starting
    // magnitudes, taken as OpenLoadFlow takes it from its uniform start. The same for the
    // buses an outer loop put back to PV since the last Newton (set_vm_lift_at): their
    // starting magnitude is the one they had, which overrides the caller's. A bus whose
    // magnitude is an unknown just starts from the caller's magnitude (seeded at a
    // target, it has a voltage row to reach it). A bus with none (PV, slack pinned by
    // a local regulator), or kept still by a masked / PV-pinned identity row, holds the
    // magnitude it was seeded with, its target; this iteration starts it from the
    // caller's magnitude too, and moves it to its target within the step:
    //
    //   begin_vm_lift()      puts the buses at the caller's magnitudes (returns false,
    //                        and changes nothing, when none differs or when this solve
    //                        already did it: once per update_state, and once per
    //                        set_vm_lift_at for the buses back to PV);
    //   add_vm_lift_rhs(res) once J is filled there, moves the jump of the held
    //                        magnitudes to the right-hand side through their dS/dVm
    //                        column -- J . dx = res - dS/dVm . dVm, the step of a system
    //                        where `Vm = target` is one more (linear) equation;
    //   end_vm_lift()        after apply_step, puts them at their targets.
    //
    // Only the dS-derived P / Q rows get the coupling term: the custom rows of the
    // extensions are left as they are, so for them this first step is a quasi-Newton
    // one. Masked and PV-pinned rows are left at zero, like their residual.
    bool begin_vm_lift();
    void add_vm_lift_rhs(Eigen::Ref<RealVect> res) const;
    void end_vm_lift();

    // ----- Housekeeping ----------------------------------------------------------

    void clear_jacobian() {
        J_         = Eigen::SparseMatrix<real_type, Eigen::ColMajor>();
        base_.clear();
        _clear_extensions(std::make_index_sequence<sizeof...(Rest)>{});

        dS_dVm_vals_ = CplxVect();
        dS_dVa_vals_ = CplxVect();
        Ibus_cache_   = CplxVect();
        inv_vm_cache_ = RealVect();

        ybus_v_own_     = CplxVect();
        mis_own_        = CplxVect();
        init_V_cache_   = CplxVect();
        init_Va_cache_  = RealVect();
        init_Vm_cache_  = RealVect();
        if(ybus_v_ptr_ != nullptr) *ybus_v_ptr_ = CplxVect();
        if(mis_ptr_ != nullptr)    *mis_ptr_    = CplxVect();
        ybus_v_at_V_ = false;
        Va_trial_cache_ = RealVect();
        Vm_trial_cache_ = RealVect();
        V_trial_cache_  = CplxVect();
        res_cache_      = RealVect();

        map_dsdva_r_.clear();
        map_dsdva_i_.clear();
        map_dsdvm_r_.clear();
        map_dsdvm_i_.clear();
        sink_.clear();
        feature_pos_.clear();
        masked_buses_.clear();
        pv_pinned_buses_.clear();
        masked_zero_pos_.clear();
        masked_one_pos_.clear();
        masked_dirty_ = false;
        J_row_start_.clear();
        ledger_.reset(0);
    }

    Eigen::Ref<const Eigen::SparseMatrix<real_type> > J()  const { return J_; }
    /**
     * Point this system at the mismatch buffers of the algorithm that owns it.
     * Called once, before the first solve; the buffers must outlive this system,
     * which they do -- they are members of the same object that holds it.
     */
    void set_mismatch_buffers(CplxVect & mis, CplxVect & ybus_v) noexcept {
        mis_ptr_ = &mis;
        ybus_v_ptr_ = &ybus_v;
        ybus_v_at_V_ = false;
    }

    Eigen::Ref<const CplxVect> V()  const { return V_; }
    Eigen::Ref<const RealVect> Va() const { return Va_; }
    Eigen::Ref<const RealVect> Vm() const { return Vm_; }

    // Set the magnitude of some buses (solver ids, pu) between two Newton solves, their
    // angle kept: OpenLoadFlow's robust mode restarting a bus from 1 pu, a bus resuming the
    // magnitude a previous solve left it at. Values only. A later set_vm_at of a bus drops
    // a set_vm_lift_at of it.
    void set_vm_at(const std::vector<int>& buses, const std::vector<real_type>& vm) {
        ybus_v_at_V_ = false;
        for (std::size_t k = 0; k < buses.size() && k < vm.size(); ++k) {
            const int b = buses[k];
            if (b < 0 || b >= Vm_.size()) continue;
            _drop_released_lift(b);
            Vm_(b) = vm[k];
            V_(b) = std::polar(vm[k], Va_(b));
        }
    }

    // An outer loop putting a bus back to PV at its set-point `vm`, between two Newton
    // solves (its pinned Q row keeps the magnitude the bus has, see set_pv_pinned_buses).
    // The bus is seeded at `vm`, like set_vm_at, but the next Newton's first step starts it
    // from the magnitude it had and moves it to `vm` within the step (begin_vm_lift), as
    // OpenLoadFlow's `v = target` equation does. Restarting it there by value instead puts
    // the whole jump on its branches before any step: next to a nearly zero impedance
    // branch, a large enough mismatch to send the Newton to another solution.
    void set_vm_lift_at(const std::vector<int>& buses, const std::vector<real_type>& vm) {
        ybus_v_at_V_ = false;
        for (std::size_t k = 0; k < buses.size() && k < vm.size(); ++k) {
            const int b = buses[k];
            if (b < 0 || b >= Vm_.size()) continue;
            _drop_released_lift(b);
            const real_type from = Vm_(b);
            if (std::isfinite(from) && from > 0. && from != vm[k]) {
                released_lift_buses_.push_back(b);
                released_lift_start_.push_back(from);
            }
            Vm_(b) = vm[k];
            V_(b) = std::polar(vm[k], Va_(b));
        }
    }

    // bus_id -> Jacobian column of that bus' theta / vm / q unknown (-1 if none).
    // Each vector has size n_bus and spans the full augmented J (base + extensions).
    const std::vector<int>& theta_to_J_col() const { return ledger_.theta_col_of_bus(); }
    const std::vector<int>& vm_to_J_col()    const { return ledger_.vm_col_of_bus(); }
    const std::vector<int>& q_to_J_col()     const { return ledger_.q_col_of_bus(); }

    // bus_id -> Jacobian row of that bus' P / Q mismatch equation (-1 if none).
    // The row counterpart of *_to_J_col; size n_bus, spans the augmented J. Used
    // by external batched solvers to rebuild the dS scatter / residual layout.
    const std::vector<int>& p_to_J_row() const { return ledger_.p_row_of_bus(); }
    const std::vector<int>& q_to_J_row() const { return ledger_.q_row_of_bus(); }

    // Compact (bus, row/col) registration pair lists -- the row/col counterpart
    // of the *_to_J_col / *_to_J_row bus-keyed maps above. Unlike those maps
    // (one slot per bus, "last registration wins"), these preserve EVERY
    // registration in order: a bus may appear more than once (or not appear
    // in the bus-keyed map's current value at all, if a later registration
    // shadowed it there -- see NRLedger's "Multiplicity rules"). External
    // batched solvers (e.g. gpusim2grid) that rebuild the dS scatter maps and
    // the per-row residual assembly MUST iterate these, not the bus-keyed
    // maps, to get every contribution NRSystem::_residual() itself sums.
    const std::vector<int>& p_buses()     const { return ledger_.p_buses(); }
    const std::vector<int>& p_rows()      const { return ledger_.p_rows(); }
    const std::vector<int>& q_buses()     const { return ledger_.q_buses(); }
    const std::vector<int>& q_rows()      const { return ledger_.q_rows(); }
    const std::vector<int>& theta_buses() const { return ledger_.theta_buses(); }
    const std::vector<int>& theta_cols()  const { return ledger_.theta_cols(); }
    const std::vector<int>& vm_buses()    const { return ledger_.vm_buses(); }
    const std::vector<int>& vm_cols()     const { return ledger_.vm_cols(); }

    size_t total_state_variables() const { return static_cast<size_t>(ledger_.size()); }

    // whether the current solve has voltage-control groups: their bordered rows are what
    // makes a refactorization's pivots go stale (see KLULinearSolver::set_pivot_growth_guard)
    bool has_voltage_controllers() const {
        const VoltageControl* vc = _find_extension<VoltageControl>();
        return vc != nullptr && vc->n_controllers() > 0;
    }

    // ----- VoltageControl results (empty when the extension is not in the tuple) --
    // converged reactive injection / kind / element id per controller (pu, in the
    // controller registration order of VoltageControlSolverData).
    RealVect controller_q() const {
        const VoltageControl* vc = _find_extension<VoltageControl>();
        return vc ? RealVect(vc->controller_q()) : RealVect();
    }
    IntVect controller_kind() const {
        const VoltageControl* vc = _find_extension<VoltageControl>();
        return vc ? IntVect(vc->controller_kind()) : IntVect();
    }
    IntVect controller_elem_id() const {
        const VoltageControl* vc = _find_extension<VoltageControl>();
        return vc ? IntVect(vc->controller_elem_id()) : IntVect();
    }
    IntVect controller_q_col() const {
        const VoltageControl* vc = _find_extension<VoltageControl>();
        return vc ? IntVect(vc->controller_q_col()) : IntVect();
    }
    IntVect group_v_row() const {
        const VoltageControl* vc = _find_extension<VoltageControl>();
        return vc ? IntVect(vc->group_v_row()) : IntVect();
    }

    // ----- what the adjoint of the last solve needs besides J (see AdjointSolveInfo) --
    // the buses set_pv_pinned_buses pinned for it
    const std::vector<int>& pv_pinned_buses() const { return pv_pinned_buses_; }
    // the buses set_masked_buses masked, as given
    const std::vector<int>& masked_buses() const { return masked_buses_; }
    // see VoltageControl::groups_without_v_set / hold_row (nothing without the extension)
    void groups_without_v_set(std::vector<int>& out) const {
        out.clear();
        const VoltageControl* vc = _find_extension<VoltageControl>();
        if (vc != nullptr) vc->groups_without_v_set(out);
    }
    int controller_hold_row(int j) const {
        const VoltageControl* vc = _find_extension<VoltageControl>();
        return vc != nullptr ? vc->hold_row(j) : -1;
    }
    // dF/d|V_b| by J row, appended to rows / vals: J's own column where |V_b| is an
    // unknown, the dS/d|V| column of Ybus mapped onto the P and Q rows otherwise -- the
    // one J would hold if it were. Reads the dS values of the last
    // fill_internal_variables, so evaluate at the point of interest first
    // (BaseAlgo::refresh_J_at_solution). A row may come more than once: sum them.
    void vm_column(int bus, std::vector<int>& rows, std::vector<real_type>& vals) const {
        if (bus < 0 || bus >= Ybus_ref_.cols()) return;
        const int col = ledger_.vm_col(bus);
        if (col >= 0) {
            const int* outer = J_.outerIndexPtr();
            const int* inner = J_.innerIndexPtr();
            const real_type* val = J_.valuePtr();
            for (int p = outer[col]; p < outer[col + 1]; ++p) {
                rows.push_back(inner[p]);
                vals.push_back(val[p]);
            }
            return;
        }
        if (static_cast<Eigen::Index>(dS_dVm_vals_.size()) != Ybus_ref_.nonZeros()) return;
        const auto* outer = Ybus_ref_.outerIndexPtr();
        const auto* inner = Ybus_ref_.innerIndexPtr();
        for (auto k = outer[bus]; k < outer[bus + 1]; ++k) {
            const int i = static_cast<int>(inner[k]);
            const cplx_type ds = dS_dVm_vals_[static_cast<Eigen::Index>(k)];
            const int pr = ledger_.p_row(i);
            const int qr = ledger_.q_row(i);
            if (pr >= 0) { rows.push_back(pr); vals.push_back(std::real(ds)); }
            if (qr >= 0) { rows.push_back(qr); vals.push_back(std::imag(ds)); }
        }
    }

    // ----- MultiSlack: slack_absorbed J column (-1 when the extension is absent) --
    int slack_col() const {
        const MultiSlack* ms = _find_extension<MultiSlack>();
        return ms ? ms->slack_col() : -1;
    }
    // ----- MultiSlack: converged slack_absorbed VALUE (0 when the extension is absent) --
    real_type slack_absorbed() const {
        const MultiSlack* ms = _find_extension<MultiSlack>();
        return ms ? ms->slack_absorbed() : static_cast<real_type>(0.);
    }

    // ----- Scaling reductions ----------------------------------------------------
    // max |angle step| / max |voltage-magnitude step| across all state variables.
    real_type max_abs_dtheta(const Eigen::Ref<const RealVect>& dx) const {
        real_type m = static_cast<real_type>(0.);
        for (int col : ledger_.theta_cols()) m = std::max(m, std::abs(dx(col)));
        return m;
    }
    real_type max_abs_dvm(const Eigen::Ref<const RealVect>& dx) const {
        real_type m = static_cast<real_type>(0.);
        for (int col : ledger_.vm_cols()) m = std::max(m, std::abs(dx(col)));
        return m;
    }

    // ----- Timers ----------------------------------------------------------------

    double timer_dSbus() const { return timer_dSbus_; }
    double timer_fillJ() const { return timer_fillJ_; }
    void   reset_timers()      { timer_dSbus_ = 0.; timer_fillJ_ = 0.; }

private:
    // ---- Shared data (one copy, shared by all components) -----------------------
    RealVect                               Va_, Vm_;
    CplxVect                               V_;
    // the last starting voltage update_state was handed, with its polar form: a
    // call with the same bits copies the polar form instead of recomputing it.
    // Kept only when a caller asked (set_start_polar_cache): filling it costs three
    // vector copies per solve, which a solve that never hits must not pay.
    bool                                   start_polar_cache_ = false;
    CplxVect                               init_V_cache_;
    RealVect                               init_Va_cache_, init_Vm_cache_;
    // cache for mismatch(): a persistent all-zero dx, resized (and re-zeroed) only
    // when total_state_variables() changes; never written to otherwise, so it is
    // safe to reuse across calls instead of allocating a fresh RealVect::Zero(n)
    // every time (mismatch() runs at least twice per NR iteration).
    mutable RealVect                       dx_zero_cache_;
    // scratch for _residual_into / _compute_trial_V_into / mismatch_sq_norm_at.
    // These run at least twice per NR iteration -- and once per backtracking
    // trial of a line search, i.e. up to ~20 times -- so every one of them used
    // to heap-allocate (and free) a full nb_bus / nb_unknown vector on each
    // call. They are mutable because the calls are const: like dx_zero_cache_
    // above they are pure scratch, never state (an NRSystem is owned by exactly
    // one solver, and a multi-threaded batch gives each thread its own solver).
    // The per-bus complex mismatch and the Ybus * V scratch are NOT ours: they live
    // in the BaseAlgo that owns this system (NRAlgo), which hands us their addresses
    // in set_mismatch_buffers. Same two buffers the FDPF fills, so a caller can read
    // the mismatch off any algorithm without knowing which family produced it.
    //
    // Pointers rather than references so the system stays assignable, and `* const`
    // through a const method, which is what lets _residual_into stay const while
    // writing through them -- exactly what `mutable` bought when they were members.
    //
    // Null until an owner claims them, and then the system falls back to the two
    // below: an NRSystem is usable on its own (the algorithm tests build one and call
    // mismatch() on it with no NRAlgo anywhere), so "nobody told me where to write"
    // has to mean "write to my own buffer", not a null dereference. NRAlgo re-points
    // them at the top of every compute_pf rather than once at construction, so a
    // copied algorithm cannot end up writing into the buffers of the original.
    CplxVect *                             ybus_v_ptr_ = nullptr;   // Ybus * V_t
    CplxVect *                             mis_ptr_ = nullptr;      // per-bus complex mismatch
    mutable CplxVect                       ybus_v_own_;  // used iff ybus_v_ptr_ is null
    // the Ybus . V buffer holds Ybus_ref_ * V_: the last _residual_into was evaluated at
    // V_, and neither V_ nor Ybus has moved since (every writer of either clears it)
    mutable bool                           ybus_v_at_V_ = false;
    mutable CplxVect                       mis_own_;     // used iff mis_ptr_ is null
    mutable RealVect                       Va_trial_cache_, Vm_trial_cache_;
    mutable CplxVect                       V_trial_cache_;
    mutable RealVect                       res_cache_;      // residual at the trial point
    Eigen::SparseMatrix<real_type, Eigen::ColMajor>         J_;
    double                                 timer_dSbus_, timer_fillJ_;
    // dS_dVm / dS_dVa VALUES only, one per Ybus nonzero, in Ybus' own
    // (compressed) storage order. They used to be two full
    // Eigen::SparseMatrix copies of Ybus, but nothing ever indexed them by
    // (row, col): fill_internal_variables writes them and fill_J reads them
    // purely by nnz position, exactly as they are laid out here. Dropping the
    // sparse wrapper removes the two structure copies (outer + inner index
    // arrays) init_topology made of Ybus on every topology change -- the
    // "TODO speed: copy only the sparsity pattern and not the values" that
    // used to sit there.
    CplxVect                               dS_dVm_vals_, dS_dVa_vals_;
    // scratch for fill_internal_variables, kept across calls so the two
    // nb_bus-sized vectors it needs are allocated once per topology instead of
    // once per Jacobian fill
    CplxVect                               Ibus_cache_;    // Ybus * V
    RealVect                               inv_vm_cache_;  // 1 / |V|

    // dS value maps: Ybus nnz position -> position in J_.valuePtr() (-1 if unused)
    std::vector<int>                       map_dsdva_r_;
    std::vector<int>                       map_dsdva_i_;
    std::vector<int>                       map_dsdvm_r_;
    std::vector<int>                       map_dsdvm_i_;

    // central registry of equations / unknowns (defines the J layout)
    NRLedger                               ledger_;
    // feature (non dS-derived) entries: (row, col) list + resolved valuePtr positions
    FeatureSink                            sink_;
    std::vector<int>                       feature_pos_;

    // bus masking (see set_masked_buses): masked_buses_ are solver bus ids whose
    // P/Q rows are forced to identity. masked_zero_pos_ / masked_one_pos_ are the
    // J_.valuePtr() positions to overwrite with 0 / 1 in fill_J; they are derived
    // from masked_buses_ + the (fixed) J sparsity and recomputed lazily.
    // pv_pinned_buses_ (see set_pv_pinned_buses) are solver bus ids whose Q row
    // ALONE is forced to identity; they share masked_zero_pos_ / masked_one_pos_
    // and the same lazy _recompute_mask_positions pass.
    std::vector<int>                       masked_buses_;
    std::vector<int>                       pv_pinned_buses_;
    std::vector<int>                       masked_zero_pos_;
    std::vector<int>                       masked_one_pos_;
    bool                                   masked_dirty_;
    // J_'s pattern by row (see _build_J_row_index), built when a mask first needs it
    // and dropped with the pattern; scratch of _recompute_mask_positions
    std::vector<int>                       J_row_start_;
    std::vector<int>                       J_row_pos_;
    std::vector<int>                       J_row_col_;
    std::vector<int>                       one_col_of_row_;
    std::vector<int>                       masked_rows_;

    // one dS -> J pass over a value map: for every Ybus nonzero that feeds a
    // Jacobian coefficient, J[pos] = real/imag(ds[k]). TakeReal picks the part,
    // so the four passes of fill_J share one loop. The dS values are read
    // straight through (sequentially, one per Ybus nonzero), which is what the
    // -1 holes in the map buy: no index indirection.
    //
    // ASSIGNS, and that is what lets fill_J skip zeroing J. No Jacobian
    // coefficient is ever written by two dS entries: the four families live at
    // (p_row, theta_col), (p_row, vm_col), (q_row, theta_col) and (q_row,
    // vm_col), and a row is a P equation or a Q equation and a column a theta
    // unknown or a vm unknown, never both -- so the families are pairwise
    // disjoint -- while within one family the Ybus coefficient (i, j) maps to
    // (row(i), col(j)) injectively, the ledger handing every bus its own row
    // and column. Asserted below in debug builds, on every topology.
    template <bool TakeReal>
    static void _assign_ds(real_type* J_values,
                           const std::vector<int>& map,
                           const cplx_type* ds)
    {
        const std::size_t n = map.size();
        const int* pos = map.data();
        for (std::size_t k = 0; k < n; ++k) {
            if (pos[k] < 0) continue;
            J_values[pos[k]] = TakeReal ? std::real(ds[k]) : std::imag(ds[k]);
        }
    }

    // resolve masked_zero_pos_ / masked_one_pos_ from masked_buses_ and J_'s
    // sparsity. Call only when J_ is built. Visits the entries of the masked rows
    // only, through a row index of J_'s pattern built once per pattern: the sets
    // change at every row of a batch and at every PV / PQ switch, and a pass over
    // all of J_'s nonzeros each time is a measurable share of a batch. Each
    // position belongs to one row, so the order the positions are listed in does
    // not change J.
    void _recompute_mask_positions() {
        masked_zero_pos_.clear();
        masked_one_pos_.clear();
        masked_dirty_ = false;
        if ((masked_buses_.empty() && pv_pinned_buses_.empty()) || J_.nonZeros() == 0) return;
        const int dim = static_cast<int>(J_.rows());
        if (static_cast<int>(J_row_start_.size()) != dim + 1) _build_J_row_index();
        // for a masked row: the col forced to 1 (-2: not a masked row); rows listed once
        if (static_cast<int>(one_col_of_row_.size()) != dim) one_col_of_row_.assign(dim, -2);
        masked_rows_.clear();
        auto mark = [this](int row, int col) {
            if (row < 0) return;
            if (one_col_of_row_[row] == -2) masked_rows_.push_back(row);
            one_col_of_row_[row] = col;
        };
        for (int b : masked_buses_) {
            mark(ledger_.p_row(b), ledger_.theta_col(b));
            mark(ledger_.q_row(b), ledger_.vm_col(b));
        }
        // a PV-pinned bus keeps its P equation live -- only the Q row goes to
        // identity, which freezes dVm at 0 and leaves dTheta to be solved for.
        // A bus that is ALSO masked above is left as the mask set it (same Q row,
        // same one-column: the two agree, so the order does not matter).
        for (int b : pv_pinned_buses_) mark(ledger_.q_row(b), ledger_.vm_col(b));
        for (int row : masked_rows_) {
            const int one_col = one_col_of_row_[row];
            for (int k = J_row_start_[row]; k < J_row_start_[row + 1]; ++k) {
                if (J_row_col_[k] == one_col) masked_one_pos_.push_back(J_row_pos_[k]);
                else                          masked_zero_pos_.push_back(J_row_pos_[k]);
            }
            one_col_of_row_[row] = -2;
        }
    }

    // J_'s pattern by row: the positions in J_.valuePtr() of row r's entries, and
    // their columns, are J_row_pos_ / J_row_col_ over [J_row_start_[r], J_row_start_[r + 1])
    void _build_J_row_index() {
        const int dim = static_cast<int>(J_.rows());
        const int nnz = static_cast<int>(J_.nonZeros());
        const int* outer = J_.outerIndexPtr();
        const int* inner = J_.innerIndexPtr();
        J_row_start_.assign(dim + 1, 0);
        for (int p = 0; p < nnz; ++p) ++J_row_start_[inner[p] + 1];
        for (int r = 0; r < dim; ++r) J_row_start_[r + 1] += J_row_start_[r];
        J_row_pos_.resize(nnz);
        J_row_col_.resize(nnz);
        std::vector<int> next(J_row_start_.begin(), J_row_start_.end() - 1);
        for (int col = 0; col < dim; ++col) {
            for (int p = outer[col]; p < outer[col + 1]; ++p) {
                const int k = next[inner[p]]++;
                J_row_pos_[k] = p;
                J_row_col_[k] = col;
            }
        }
    }

    // Holds the base things
    Base                                   base_;

    // the uniform start (see begin_vm_lift): whether this solve may still take it,
    // and, while it is being taken, the buses it moved and their targets
    bool                                   vm_lift_pending_ = false;
    std::vector<int>                       vm_lift_buses_;
    std::vector<real_type>                 vm_lift_target_;
    mutable CplxVect                       vm_lift_dS_;
    // the buses back to PV since the last Newton (set_vm_lift_at) and the magnitudes they
    // had, which the next begin_vm_lift starts them from
    std::vector<int>                       released_lift_buses_;
    std::vector<real_type>                 released_lift_start_;
    void _drop_released_lift(int b) {
        for (std::size_t k = 0; k < released_lift_buses_.size(); ++k) {
            if (released_lift_buses_[k] != b) continue;
            released_lift_buses_.erase(released_lift_buses_.begin() + static_cast<std::ptrdiff_t>(k));
            released_lift_start_.erase(released_lift_start_.begin() + static_cast<std::ptrdiff_t>(k));
            return;
        }
    }

    // Holds the state for HVDC, DistSlack, etc.
    std::tuple<Rest...>                    extensions_;

protected:
    // visible attribute for derived class (non owning ptr)
    const LSGrid *                                         lsgrid_ptr_;
    EigenRefConstCplxSpMat Ybus_ref_;
    // Sbus is cached as a raw data pointer + size (reconstructed as an
    // Eigen::Map on demand via _Sbus_view()) rather than a `const CplxVect*`:
    // update_state() now receives Sbus as an Eigen::Ref, which is itself a
    // function-local wrapper object -- taking its address (as was done
    // previously for the concrete-reference version) would dangle the moment
    // update_state() returns. `.data()` instead points at the real,
    // caller-owned buffer the Ref views, which is what must outlive the
    // whole solve (same contract as Ybus_ref_ above).
    const cplx_type*                                       Sbus_data_ptr_;
    Eigen::Index                                            Sbus_size_;
    Eigen::Map<const CplxVect> _Sbus_view() const { return Eigen::Map<const CplxVect>(Sbus_data_ptr_, Sbus_size_); }

    // V = Vm * exp(i.Va), written into V_out (resized only when needed).
    static void _reconstruct_V_into(CplxVect& V_out,
                                    const Eigen::Ref<const RealVect>& Va,
                                    const Eigen::Ref<const RealVect>& Vm);
    void _compute_trial_V_into(CplxVect& V_out, const Eigen::Ref<const RealVect>& dx) const;
    // assemble the (negated) residual at trial voltages V_t into `res` (which
    // must already have total_state_variables() coefficients); dx is the step
    // that produced V_t (used by components that carry extra state, e.g. slack
    // absorbed).
    void _residual_into(Eigen::Ref<RealVect> res,
                        const Eigen::Ref<const CplxVect>& V_t,
                        const Eigen::Ref<const RealVect>& dx) const;
    // out = Ybus_ref_ * V, its products spelled out on real and imaginary parts (see
    // the definition)
    void _ybus_times_into(CplxVect & out, const Eigen::Ref<const CplxVect>& V) const;

    // value-returning wrappers, kept for out-of-tree derived algorithms: the
    // *_into forms above are what the hot path uses.
    static CplxVect _reconstruct_V(const Eigen::Ref<const RealVect>& Va, const Eigen::Ref<const RealVect>& Vm);
    CplxVect _compute_trial_V(const Eigen::Ref<const RealVect>& dx) const;
    RealVect _residual(const Eigen::Ref<const CplxVect>& V_t, const Eigen::Ref<const RealVect>& dx) const;

private:
    // ---- component hook fold helpers (C++14 index_sequence/dummy-array idiom) ---
    template <std::size_t... Is>
    void _init_topology_extensions(
        const Eigen::Ref<const IntVect>  & slack_ids,
        const Eigen::Ref<const RealVect> & slack_weights,
        const Eigen::Ref<const IntVect>  & pv,
        const Eigen::Ref<const IntVect>  & pq,
        std::index_sequence<Is...>) {
        int dummy[] = { 0, (std::get<Is>(extensions_).init_topology(
            slack_ids,
            slack_weights,
            pv,
            pq
            ), 0)... };
        (void)dummy;
    }

    template <std::size_t... Is>
    void _update_state_extensions(
        const LSGrid                     * lsgrid_ptr,
        const EigenRefConstCplxSpMat     & Ybus,
        const Eigen::Ref<const CplxVect> & Sbus,
        const Eigen::Ref<const RealVect> & slack_weights,
        std::index_sequence<Is...>){
        int dummy[] = { 0, (std::get<Is>(extensions_).update_state(
            &base_,
            lsgrid_ptr,
            Ybus,
            Sbus,
            slack_weights
            ), 0)... };
        (void)dummy;
        // silence unused-parameter warnings when the extension pack is empty
        (void)lsgrid_ptr; (void)Ybus; (void)Sbus; (void)slack_weights;
    }

    template <std::size_t... Is>
    void _register_in_extensions(NRLedger& ledger, std::index_sequence<Is...>) {
        int dummy[] = { 0, (std::get<Is>(extensions_).register_in(ledger), 0)... };
        (void)dummy;
    }

    template <std::size_t... Is>
    void _declare_feature_entries_extensions(FeatureSink& sink, std::index_sequence<Is...>) {
        int dummy[] = { 0, (std::get<Is>(extensions_).declare_feature_entries(sink), 0)... };
        (void)dummy;
    }

    template <std::size_t... Is>
    void _declare_ordering_constraints_extensions(OrderingConstraints& out, std::index_sequence<Is...>) const {
        int dummy[] = { 0, (_declare_ordering_constraints_of(std::get<Is>(extensions_), out, 0), 0)... };
        (void)dummy;
        (void)out;
    }
    // optional in the protocol: an extension written before it declares nothing
    template <class Component>
    static auto _declare_ordering_constraints_of(const Component& component, OrderingConstraints& out, int)
        -> decltype(component.declare_ordering_constraints(out), void()) {
        component.declare_ordering_constraints(out);
    }
    template <class Component>
    static void _declare_ordering_constraints_of(const Component&, OrderingConstraints&, long) {}

    template <std::size_t... Is>
    void _fill_feature_values_extensions(FeatureWriter& writer, std::index_sequence<Is...>) const {
        int dummy[] = { 0, (std::get<Is>(extensions_).fill_feature_values(writer, Va_), 0)... };
        (void)dummy;
    }

    template <std::size_t... Is>
    void _adjust_mismatch_extensions(const Eigen::Ref<const CplxVect>& V_t, const Eigen::Ref<const RealVect>& dx, Eigen::Ref<CplxVect> mis,
                                     std::index_sequence<Is...>) const {
        int dummy[] = { 0, (std::get<Is>(extensions_).adjust_mismatch(V_t, dx, mis), 0)... };
        (void)dummy;
        (void)V_t;
    }

    template <std::size_t... Is>
    void _fill_custom_rows_extensions(Eigen::Ref<RealVect> res,
                                      const Eigen::Ref<const RealVect>& Va, 
                                      const Eigen::Ref<const RealVect>& Vm,
                                      const Eigen::Ref<const RealVect>& dx,
                                      std::index_sequence<Is...>) const {
        int dummy[] = { 0, (std::get<Is>(extensions_).fill_custom_rows(res, Va, Vm, dx), 0)... };
        (void)dummy;
    }

    template <std::size_t... Is>
    void _apply_step_extensions(const Eigen::Ref<const RealVect>& dx, std::index_sequence<Is...>) {
        int dummy[] = { 0, (std::get<Is>(extensions_).apply_step(dx), 0)... };
        (void)dummy;
    }

    template <std::size_t... Is>
    void _clear_extensions(std::index_sequence<Is...>) {
        int dummy[] = { 0, (std::get<Is>(extensions_).clear(), 0)... };
        (void)dummy;
    }

    // ---- compile-time search of the extension tuple for a given type ------------
    // (the more specialized single-parameter overload wins when U == T)
    template <class T, class U>
    static void _maybe_set_ext(const T*& /*found*/, const U& /*ext*/) {}
    template <class T>
    static void _maybe_set_ext(const T*& found, const T& ext) { found = &ext; }

    template <class T, std::size_t... Is>
    const T* _find_extension_impl(std::index_sequence<Is...>) const {
        const T* found = nullptr;
        int dummy[] = { 0, (_maybe_set_ext<T>(found, std::get<Is>(extensions_)), 0)... };
        (void)dummy;
        return found;
    }
    template <class T>
    const T* _find_extension() const {
        return _find_extension_impl<T>(std::make_index_sequence<sizeof...(Rest)>{});
    }

    // ---- same search, mutable overload -------------------------------------------
    // Needed by set_masked_buses() (non-const) to forward into VoltageControl; kept
    // separate from the const version above rather than const_cast-ing its result.
    template <class T, class U>
    static void _maybe_set_ext_mut(T*& /*found*/, U& /*ext*/) {}
    template <class T>
    static void _maybe_set_ext_mut(T*& found, T& ext) { found = &ext; }

    template <class T, std::size_t... Is>
    T* _find_extension_impl(std::index_sequence<Is...>) {
        T* found = nullptr;
        int dummy[] = { 0, (_maybe_set_ext_mut<T>(found, std::get<Is>(extensions_)), 0)... };
        (void)dummy;
        return found;
    }
    template <class T>
    T* _find_extension() {
        return _find_extension_impl<T>(std::make_index_sequence<sizeof...(Rest)>{});
    }

private:
    NRSystem(const NRSystem&)            = delete;
    NRSystem(NRSystem&&)                 = delete;
    // member-wise, only through copy_state_from, which drops what points outside
    NRSystem& operator=(const NRSystem&) = default;
    NRSystem& operator=(NRSystem&&)      = delete;
};

// ---- Type aliases (keep existing names working) --------------------------------
// VoltageControl is registered after Base / MultiSlack (it reads q_row / vm_col
// from the ledger) and before Hvdc; Hvdc must stay the LAST extension (it reads
// the ledger populated by all the others).

using SingleSlackNRSystem = NRSystem<Base, VoltageControl, BranchControl, ShuntControl, Hvdc>;
using MultiSlackNRSystem  = NRSystem<Base, MultiSlack, VoltageControl, Hvdc>;
// the Newton the outer loops wrap when it shares the slack itself (NROuterDist_*): the
// single-slack one's extensions, with MultiSlack's slack_absorbed column
using OuterDistNRSystem   = NRSystem<Base, MultiSlack, VoltageControl, BranchControl, ShuntControl, Hvdc>;

} // namespace ls2g

#include "NRSystem.tpp"

#endif // NR_SYSTEM_H
