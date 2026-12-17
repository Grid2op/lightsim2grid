// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LINEAR_SOLVER_POLICY_H
#define LINEAR_SOLVER_POLICY_H

#include <limits>
#include <type_traits>
#include <utility>

#include "Utils.hpp"
#include "CustTimer.hpp"
#include "LinearSolverStats.hpp"
#include "linear_solvers/OrderingConstraints.hpp"
#ifdef NICSLU_SOLVER_AVAILABLE
#include "linear_solvers/NICSLUSolver.hpp"
#endif

namespace ls2g {

/**
Default linear-solver policy: a transparent pass-through wrapper around `LinearSolver`
that counts and times every call (reset/analyze/factorize/refactorize/solve) into a
LinearSolverStats. This is the wrapper every built-in NR/DC/FDPF solver uses by
default (see Solvers.hpp): NRAlgo/BaseDCAlgo/BaseFDPFAlgo no longer keep their own
timer_factor_/timer_refactor_/timer_initialize_ bookkeeping, they read it from here
instead (single source of truth).

Deliberately NOT virtual: `_linear_solver`'s static type is always known at compile time
by the algorithm that holds it (it's a template parameter, never accessed through a base
pointer/reference), so plain method-hiding is correct here and avoids an unnecessary
vtable / indirect-call overhead that a virtual interface would add to every single
solver call for no actual polymorphism ever exercised.
**/
namespace detail {
    // J^T X = B, one right-hand side per column of B, in place: in one call where the solver
    // solves a block (CAN_SOLVE_MAT, so it has solve_transpose_mat), one column after the
    // other through solve_transpose otherwise. Only for a solver with CAN_SOLVE_TRANSPOSE.
    template<class S>
    ErrorType solve_transpose_mat_impl(S & solver, Eigen::Ref<RealMat> B, std::true_type) {
        return solver.solve_transpose_mat(B);
    }
    template<class S>
    ErrorType solve_transpose_mat_impl(S & solver, Eigen::Ref<RealMat> B, std::false_type) {
        for (Eigen::Index j = 0; j < B.cols(); ++j) {
            const ErrorType err = solver.solve_transpose(B.col(j));
            if (err != ErrorType::NoError) return err;
        }
        return ErrorType::NoError;
    }
    template<class S>
    ErrorType solve_transpose_mat(S & solver, Eigen::Ref<RealMat> B) {
        return solve_transpose_mat_impl(solver, B, std::integral_constant<bool, S::CAN_SOLVE_MAT>());
    }

    // a solver that can reject a refactorization on its pivot growth gets the threshold,
    // any other one is left as it is
    template<class T>
    auto set_rgrowth_threshold_impl(T & solver, real_type val, int) -> decltype(solver.set_rgrowth_threshold(val)) {
        return solver.set_rgrowth_threshold(val);
    }
    template<class T>
    void set_rgrowth_threshold_impl(T &, real_type, long) {}

    // the reciprocal pivot growth of the solver's last refactorization, NaN for a solver
    // that does not measure it
    template<class T>
    auto last_rgrowth_impl(const T & solver, int) -> decltype(static_cast<double>(solver.last_rgrowth())) {
        return static_cast<double>(solver.last_rgrowth());
    }
    template<class T>
    double last_rgrowth_impl(const T &, long) { return std::numeric_limits<double>::quiet_NaN(); }

    // overload on the extra int/long argument: the first is chosen (as int is the exact match)
    // when the solver has set_pivot_growth_guard, the second is the no-op for the others
    template<class S>
    auto set_pivot_growth_guard_impl(S & solver, bool val, int) noexcept -> decltype(solver.set_pivot_growth_guard(val), void()) {
        solver.set_pivot_growth_guard(val);
    }
    template<class S>
    void set_pivot_growth_guard_impl(S &, bool, long) noexcept {}
}  // namespace detail

template<class LinearSolver>
class LinearSolverPolicy
{
    public:
        LinearSolverPolicy() noexcept = default;
        ~LinearSolverPolicy() noexcept = default;

        // can this linear solver solve a block of right-hand sides at once (solve_transpose_mat)
        static constexpr bool CAN_SOLVE_MAT = LinearSolver::CAN_SOLVE_MAT;

        // can this linear solver solve J^T x = b using the factorization of J itself,
        // without ever forming J^T (see solve_transpose)
        static constexpr bool CAN_SOLVE_TRANSPOSE = LinearSolver::CAN_SOLVE_TRANSPOSE;

        ErrorType reset() {
            ++stats_.nb_reset;
            return inner_.reset();
        }

        ErrorType analyze(const EigenRefConstRealSpMat & J) {
            ++stats_.nb_analyze;
            auto timer = CustTimer();
            ErrorType res = inner_.analyze(J);
            stats_.timer_initialize_ += timer.duration();
            return res;
        }

        ErrorType factorize(const EigenRefConstRealSpMat & J) {
            ++stats_.nb_factorize;
            auto timer = CustTimer();
            ErrorType res = inner_.factorize(J);
            stats_.timer_factor_ += timer.duration();
            return res;
        }

        ErrorType refactorize(const EigenRefConstRealSpMat & J) {
            ++stats_.nb_refactorize;
            auto timer = CustTimer();
            ErrorType res = inner_.refactorize(J);
            stats_.timer_refactor_ += timer.duration();
            if (res == ErrorType::NoError && refactor_fallback_ && rgrowth_threshold_ > 0.) {
                // the inner solver measured it to decide (see set_refactor_fallback)
                detail::merge_min_rgrowth(stats_.min_rgrowth_, detail::last_rgrowth_impl(inner_, 0));
            }
            if (res != ErrorType::NoError) {
                ++stats_.nb_refactorize_failed;
                if (refactor_fallback_) {
                    // A refactorize reuses the pivot sequence of the last factorize.
                    // KLU halts on a pivot that is now exactly zero -- which is what a
                    // value-level edit that changes a bus's role does (a masked bus,
                    // a PV bus released to PQ, a stranded controller's row repurposed
                    // into "Q_c = 0"): the entry the base matrix pivoted at is a zero
                    // in the edited one. The symbolic analysis (ordering, pattern) is
                    // still right; only the pivots must be chosen again, and that is
                    // exactly a numeric factorize. SparseLU never gets here: its
                    // refactorize IS a factorize.
                    ++stats_.nb_fallback_factorize;
                    auto timer_f = CustTimer();
                    res = inner_.factorize(J);
                    stats_.timer_factor_ += timer_f.duration();
                    ++stats_.nb_factorize;
                    if (res != ErrorType::NoError) ++stats_.nb_fallback_factorize_failed;
                }
            }
            return res;
        }

        // A refactorize() judged by the pivot-growth guard whatever this policy's switches,
        // and a numeric factorize() (new pivots, symbolic analysis kept) when it is rejected:
        // for a solve no Newton iteration will correct, the transposed solve of an adjoint
        // (NRAlgo::refactorize_J_at_solution). A refactorization whose pivots collapsed is
        // otherwise accepted, and the solve out of it is wrong with no error. The guard is
        // back as the switches have it on return. A solver without the guard refactorizes.
        ErrorType refactorize_guarded(const EigenRefConstRealSpMat & J) {
            detail::set_pivot_growth_guard_impl(inner_, true, 0);
            ErrorType res = refactorize(J);
            _apply_pivot_growth_guard();
            if (res != ErrorType::NoError && !refactor_fallback_) {
                // refactorize() counted the failure; this is its fallback, as it would have run it
                ++stats_.nb_fallback_factorize;
                res = factorize(J);
                if (res != ErrorType::NoError) ++stats_.nb_fallback_factorize_failed;
            }
            return res;
        }

        // Whether a failed refactorize() falls back to a numeric factorize() before
        // reporting the failure (see there). Off by default: a plain algorithm
        // reports the failure, so a systematic one stays visible in the stats.
        // RefactorRetryLinearSolver is this policy with the switch on from
        // construction; the batch algorithms turn it on for whatever algorithm they
        // run when they mask buses or switch PV / PQ (BaseAlgo::set_refactor_fallback).
        //
        // With it on, a refactorize that went through but with pivots now too small to
        // trust (a solver that can tell, see KLULinearSolver::set_rgrowth_threshold)
        // takes the same fallback: OpenLoadFlow's threshold (powsybl's
        // DEFAULT_RGROWTH_THRESHOLD) on the reciprocal pivot growth. Off, nothing is
        // checked, so a plain algorithm's results are unchanged.
        void set_refactor_fallback(bool val) noexcept {
            refactor_fallback_ = val;
            detail::set_rgrowth_threshold_impl(inner_, val ? rgrowth_threshold_ : 0., 0);
            _apply_pivot_growth_guard();
        }

        // Asks a solver that can tell a poor refactorization from a failed one (KLU) to do
        // so, for the algorithm that knows its Jacobian needs it (bordered voltage-control
        // rows). Only effective with the fallback on: with nothing to catch the failure, it
        // would turn a poor-but-working solve into an error. A no-op for the other solvers.
        void set_pivot_growth_guard(bool val) noexcept {
            guard_wanted_ = val;
            _apply_pivot_growth_guard();
        }
        bool refactor_fallback() const noexcept { return refactor_fallback_; }

        // The threshold the fallback applies (RGROWTH_THRESHOLD unless told otherwise); 0
        // keeps only the failures the solver reports by itself (a zero pivot). Takes effect
        // at once if the fallback is on, else when it is turned on.
        void set_fallback_rgrowth_threshold(real_type val) noexcept {
            rgrowth_threshold_ = val;
            if (refactor_fallback_) detail::set_rgrowth_threshold_impl(inner_, rgrowth_threshold_, 0);
        }
        real_type fallback_rgrowth_threshold() const noexcept { return rgrowth_threshold_; }

        // the inner solver's (see detail::orders_with_constraints_by_default)
        static constexpr bool ORDERS_WITH_CONSTRAINTS_BY_DEFAULT =
            detail::orders_with_constraints_by_default<LinearSolver>::value;

        // Forwarded to a solver that orders with constraints (see OrderingConstraints), and
        // only declared for one, so that detail::set_ordering_constraints_impl leaves the
        // others alone without building any constraint.
        template<class LS = LinearSolver>
        auto set_ordering_constraints(OrderingConstraints constraints)
            -> decltype(std::declval<LS &>().set_ordering_constraints(std::move(constraints)), void()) {
            inner_.set_ordering_constraints(std::move(constraints));
        }
        // the same, for the fill-reducing ordering the solver starts from
        template<class LS = LinearSolver>
        auto set_fill_reducing_ordering(FillReducingOrdering ordering)
            -> decltype(std::declval<LS &>().set_fill_reducing_ordering(ordering), void()) {
            inner_.set_fill_reducing_ordering(ordering);
        }

        ErrorType solve(Eigen::Ref<RealVect> b) {
            ++stats_.nb_solve;
            auto timer = CustTimer();
            ErrorType res = inner_.solve(b);
            stats_.timer_solve_ += timer.duration();
            return res;
        }

        // Solves J^T x = b reusing the factorization of J that factorize() /
        // refactorize() produced -- no transposed copy of J, no second analyze, no
        // second numeric factorization. Only meaningful where CAN_SOLVE_TRANSPOSE is
        // true; the solvers where it is false return ErrorType::NotImplemented rather
        // than silently solving the wrong system, so a caller that cannot check the
        // flag at compile time can check the return value instead.
        ErrorType solve_transpose(Eigen::Ref<RealVect> b) {
            ++stats_.nb_solve_transpose;
            auto timer = CustTimer();
            ErrorType res = inner_.solve_transpose(b);
            stats_.timer_solve_transpose_ += timer.duration();
            return res;
        }

        // The same, for every column of B (J^T X = B in place), counted as that many
        // transposed solves: in one call where the solver solves a block (CAN_SOLVE_MAT),
        // one column after the other otherwise (detail::solve_transpose_mat).
        ErrorType solve_transpose_mat(Eigen::Ref<RealMat> B) {
            stats_.nb_solve_transpose += static_cast<std::size_t>(B.cols());
            auto timer = CustTimer();
            ErrorType res = detail::solve_transpose_mat(inner_, B);
            stats_.timer_solve_transpose_ += timer.duration();
            return res;
        }

        const LinearSolverStats & get_linear_solver_stats() const noexcept { return stats_; }

        /// the reciprocal pivot growth below which a refactorization is not trusted when
        /// the fallback is on (powsybl-core's SparseLUDecomposition.DEFAULT_RGROWTH_THRESHOLD)
        static constexpr real_type RGROWTH_THRESHOLD = 1e-10;

        // Called from the owning algorithm's reset_timer() (itself invoked at the start
        // of every compute_pf/compute_pf_dc): zeroes only the timer_* fields (and
        // min_rgrowth_, which covers the same span), so
        // get_timers_jacobian() keeps reporting "last call only" like it always has.
        // Counters (nb_*) are untouched -- see detail::reset_stats_timers_impl.
        void reset_stats_timers() noexcept {
            stats_.timer_initialize_ = 0.;
            stats_.timer_factor_     = 0.;
            stats_.timer_refactor_   = 0.;
            stats_.timer_solve_      = 0.;
            stats_.timer_solve_transpose_ = 0.;
            stats_.min_rgrowth_ = std::numeric_limits<double>::quiet_NaN();
        }

    protected:
        LinearSolver inner_;
        LinearSolverStats stats_;
        bool refactor_fallback_ = false;
        real_type rgrowth_threshold_ = RGROWTH_THRESHOLD;
        bool guard_wanted_      = false;
        void _apply_pivot_growth_guard() noexcept {
            detail::set_pivot_growth_guard_impl(inner_, guard_wanted_ && refactor_fallback_, 0);
        }

    private:
        // no copy allowed (matches the concrete solver classes' own convention)
        LinearSolverPolicy(const LinearSolverPolicy&) = delete;
        LinearSolverPolicy(LinearSolverPolicy&&) = delete;
        LinearSolverPolicy & operator=(LinearSolverPolicy&&) = delete;
        LinearSolverPolicy & operator=(const LinearSolverPolicy&) = delete;
};

#ifdef NICSLU_SOLVER_AVAILABLE
/**
NICSLU's factorize() and refactorize() both call its FactorizeMatrix, which chooses on its
own between a factorization with partial pivoting and a refactorization, and factorizes
when a refactorization fails. Counting the calls would show no fallback at all; these count
what NICSLU reports having run instead. A refactorize() that ended in a factorization (one
NICSLU declined, or one that failed) is a failed refactorization and a fallback
factorization, as with the other solvers, whether or not set_refactor_fallback is on: NICSLU
does it regardless. Its time goes to timer_factor_.
**/
namespace detail {
    // what the last call of `solver` ran, into `stats`; returns whether it factorized
    inline bool count_nicslu_call(LinearSolverStats & stats, const NICSLULinearSolver & solver,
                                  double duration, bool asked_refactorize) {
        const std::size_t nb_fact = solver.last_nb_factorize();
        if (asked_refactorize) {
            ++stats.nb_refactorize;
            if (nb_fact > 0) {
                ++stats.nb_refactorize_failed;
                stats.nb_fallback_factorize += nb_fact;
            }
        } else {
            stats.nb_refactorize += solver.last_nb_refactorize();
        }
        stats.nb_factorize += nb_fact;
        if (nb_fact > 0) stats.timer_factor_ += duration;
        else stats.timer_refactor_ += duration;
        return nb_fact > 0;
    }
}  // namespace detail

template<>
inline ErrorType LinearSolverPolicy<NICSLULinearSolver>::factorize(const EigenRefConstRealSpMat & J) {
    auto timer = CustTimer();
    ErrorType res = inner_.factorize(J);
    detail::count_nicslu_call(stats_, inner_, timer.duration(), false);
    return res;
}

template<>
inline ErrorType LinearSolverPolicy<NICSLULinearSolver>::refactorize(const EigenRefConstRealSpMat & J) {
    auto timer = CustTimer();
    ErrorType res = inner_.refactorize(J);
    const bool factorized = detail::count_nicslu_call(stats_, inner_, timer.duration(), true);
    if (res != ErrorType::NoError) {
        // NICSLU's own factorization failed too (or it never got that far)
        if (!factorized) ++stats_.nb_refactorize_failed;
        if (refactor_fallback_) {
            ++stats_.nb_fallback_factorize;
            auto timer_f = CustTimer();
            res = inner_.factorize(J);
            detail::count_nicslu_call(stats_, inner_, timer_f.duration(), false);
            if (res != ErrorType::NoError) ++stats_.nb_fallback_factorize_failed;
        }
    }
    return res;
}
#endif  // NICSLU_SOLVER_AVAILABLE

} // namespace ls2g

#endif // LINEAR_SOLVER_POLICY_H
