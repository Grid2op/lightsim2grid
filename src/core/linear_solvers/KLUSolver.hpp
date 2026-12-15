// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifdef KLU_SOLVER_AVAILABLE
#ifndef KLSOLVER_H
#define KLSOLVER_H
#include <iostream>
#include <limits>
#include <memory>

// eigen is necessary to easily pass data from numpy to c++ without any copy.
// and to optimize the matrix operations
#include "Utils.hpp"
#include "linear_solvers/OrderingConstraints.hpp"
#include "linear_solvers/KLUSharedSymbolic.hpp"

#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"

namespace ls2g {

// import klu package
extern "C" {
    #include "cs.h"
    #include "klu.h"
}

/**
class to handle the solver using newton-raphson method, using KLU algorithm and sparse matrices.

As long as the admittance matrix of the sytem does not change, you can reuse the same solver.
Reusing the same solver is possible, but "reset" method must be called.

Otherwise, unexpected behaviour might follow, including "segfault".

**/
class LS2G_API KLULinearSolver final
{
    public:
        KLULinearSolver() noexcept :
            common_(),
            symbolic_(),
            numeric_(nullptr, NumericDeleter{&common_})
            { klu_defaults(&common_); }

        // symbolic_ / numeric_ free themselves (symbolic_ when its last owner goes, see
        // KluSharedSymbolic)
        ~KLULinearSolver() noexcept = default;

        // public api
        ErrorType reset();
        ErrorType analyze(const EigenRefConstRealSpMat & J);   // reordering + symbolic factorization (structure only)
        ErrorType factorize(const EigenRefConstRealSpMat & J); // numeric factorization (requires values)
        ErrorType refactorize(const EigenRefConstRealSpMat & J);  // re-numeric factorization, reuses symbolic
        ErrorType solve(Eigen::Ref<RealVect> b);
        ErrorType solve_transpose(Eigen::Ref<RealVect> b);  // J^T x = b, out of the factorization of J
        ErrorType solve_transpose_mat(Eigen::Ref<RealMat> B);  // J^T X = B, every column at once (klu_tsolve, nrhs)

        // A refactorization keeps the pivot order chosen at the last factorization, and
        // KLU only reports it failed on an exactly-zero pivot: a Jacobian that has
        // drifted from the one the pivots were chosen for (another row of a batch, a few
        // Newton steps later) is factorized with a growth that can collapse by many
        // orders of magnitude (its diagonal of U, see klu_rcond), and the step it gives is
        // garbage. With this guard on, refactorize() reports such a factorization as failed (SolverReFactor) so that a
        // caller with a fallback (LinearSolverPolicy::set_refactor_fallback) re-pivots with
        // a numeric factorize, symbolic analysis kept. Off by default: it costs one
        // klu_rcond (O(n)) per factorization, and a caller with no fallback would
        // only turn a poor-but-working solve into an error.
        void set_pivot_growth_guard(bool val) noexcept {
            if(val != guard_pivot_growth_) rcond_ref_ = 0.;   // no reference until the next factorize
            guard_pivot_growth_ = val;
        }

        // can this linear solver solve a block of right-hand sides at once (solve_transpose_mat)
        static constexpr bool CAN_SOLVE_MAT = true;

        // can this linear solver solve J^T x = b out of the factorization of J
        static constexpr bool CAN_SOLVE_TRANSPOSE = true;  // klu_tsolve

        // Can this linear solver become a clone of another one, carrying its analysis
        // (clone_from)? A clone shares `other`'s symbolic analysis, read-only (see
        // KluSharedSymbolic), and takes its settings; not its numeric factorization, which
        // KLU offers no way to copy: the clone's next factorization is a factorize, not a
        // refactorize (ready_to_refactorize). False if `other` holds no analysis, or one no
        // factorization has gone through yet (see KluSharedSymbolic): the clone then starts
        // as a new solver does.
        static constexpr bool CAN_SHARE_ANALYSIS = true;
        bool clone_from(const KLULinearSolver & other);
        // whether the next factorization may be a refactorize: a numeric factorization exists
        bool ready_to_refactorize() const noexcept { return numeric_ != nullptr; }

        // klu_refactor keeps the pivot sequence of the last klu_factor and only stops on
        // a pivot that is now exactly zero: a pivot that became merely tiny goes through
        // and the factors it gives can be too inaccurate for a Newton to converge. Above
        // 0, a refactorize whose reciprocal pivot growth (klu_rgrowth) falls below this
        // threshold fails instead, so that the caller factorizes again (choosing new
        // pivots) -- what powsybl-math-native, hence OpenLoadFlow, does after every
        // refactorization. 0 (the default): no check, klu_refactor alone.
        void set_rgrowth_threshold(real_type val) noexcept { rgrowth_threshold_ = val; }
        real_type rgrowth_threshold() const noexcept { return rgrowth_threshold_; }
        // the reciprocal pivot growth (klu_rgrowth) of the last refactorize, NaN when it did not
        // measure it (no threshold, or klu_refactor itself failed)
        real_type last_rgrowth() const noexcept { return last_rgrowth_; }

        // Indices to eliminate after others, for the next analyze() (see OrderingConstraints and
        // KLUStaticPivotLinearSolver, which orders the same way). Given some, analyze orders with
        // constrained_order, without the block-triangular preordering, which would reorder
        // the block. Empty: KLU's own ordering, as always. A Newton hands its system's over only
        // when told to (NRAlgo::set_constrained_ordering): off by default, so that NR_KLU and
        // NROuter_KLU keep their results bit for bit unless asked.
        static constexpr bool ORDERS_WITH_CONSTRAINTS_BY_DEFAULT = false;
        void set_ordering_constraints(OrderingConstraints constraints) { ordering_constraints_ = std::move(constraints); }
        const OrderingConstraints & ordering_constraints() const noexcept { return ordering_constraints_; }

        // The fill-reducing ordering the next analyze() starts from (see FillReducingOrdering).
        // AMD, the default, keeps KLU's own analysis; minimum fill orders with
        // constrained_order, without the block-triangular preordering, constraints or not.
        void set_fill_reducing_ordering(FillReducingOrdering ordering) noexcept { fill_reducing_ordering_ = ordering; }
        FillReducingOrdering fill_reducing_ordering() const noexcept { return fill_reducing_ordering_; }

    private:
        bool   guard_pivot_growth_ = false;
        double rcond_ref_          = 0.;   // klu_rcond of the last full factorization
        // KLU frees its numeric handle through a function that also needs the
        // `klu_common` control struct, so the deleter is stateful and holds a pointer to
        // `common_`. `common_` is therefore declared *before* the handle: members are
        // destroyed in reverse declaration order, so the handle (and its deleter, which
        // dereferences `common_`) is released while `common_` is still alive. The
        // symbolic analysis is shared (KluSharedSymbolic) and frees itself without it.
        struct NumericDeleter {
            klu_common* common_ = nullptr;
            void operator()(klu_numeric* ptr) const noexcept {
                if(ptr != nullptr){
                    klu_numeric* tmp = ptr;  // klu_free_numeric takes a klu_numeric**
                    klu_free_numeric(&tmp, common_);
                }
            }
        };

        // solver initialization (declaration order matters, see note above)
        klu_common common_;
        KluSharedSymbolic symbolic_;
        bool symbolic_settled_ = false;  // a klu_factor on symbolic_ went through (see KluSharedSymbolic)
        std::unique_ptr<klu_numeric, NumericDeleter> numeric_;
        real_type rgrowth_threshold_ = 0.;
        real_type last_rgrowth_ = std::numeric_limits<real_type>::quiet_NaN();
        OrderingConstraints ordering_constraints_;
        FillReducingOrdering fill_reducing_ordering_ = FillReducingOrdering::AMD;

        // no copy allowed
        KLULinearSolver(const KLULinearSolver&) = delete;
        KLULinearSolver(KLULinearSolver&&) = delete;
        KLULinearSolver & operator=(KLULinearSolver&&) = delete;
        KLULinearSolver & operator=(const KLULinearSolver&) = delete;
};

} // namespace ls2g

#endif // KLSOLVER_H

#elif defined(_READ_THE_DOCS)
#ifndef KLSOLVER_H
#define KLSOLVER_H
#include "Utils.hpp"

#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"

namespace ls2g {

/**
Doc-only stand-in for KLULinearSolver, used when the real KLU (SuiteSparse) library is
not available but _READ_THE_DOCS is set: it gives NR_KLU (and its DC_KLU / FDPF_*_KLU /
NRSing_KLU / NRRefactorRetry_KLU siblings, see Solvers.hpp) a genuine, distinct,
fully-functional C++ type -- with the same name and public interface as the real
KLULinearSolver -- so Sphinx can document them as real classes without requiring the
actual library. Every method is a trivial no-op: this is never meant to actually solve
a real system, only to be introspected.
**/
class LS2G_API KLULinearSolver final
{
    public:
        KLULinearSolver() noexcept = default;
        ~KLULinearSolver() noexcept = default;

        ErrorType reset() { return ErrorType::NoError; }
        ErrorType analyze(const EigenRefConstRealSpMat & /*J*/) { return ErrorType::NoError; }
        ErrorType factorize(const EigenRefConstRealSpMat & /*J*/) { return ErrorType::NoError; }
        ErrorType refactorize(const EigenRefConstRealSpMat & /*J*/) { return ErrorType::NoError; }
        ErrorType solve(Eigen::Ref<RealVect> /*b*/) { return ErrorType::NoError; }
        ErrorType solve_transpose(Eigen::Ref<RealVect> /*b*/) { return ErrorType::NoError; }
        ErrorType solve_transpose_mat(Eigen::Ref<RealMat> /*B*/) { return ErrorType::NoError; }

        // can this linear solver solve a block of right-hand sides at once (solve_transpose_mat)
        static constexpr bool CAN_SOLVE_MAT = true;

        // can this linear solver solve J^T x = b out of the factorization of J
        static constexpr bool CAN_SOLVE_TRANSPOSE = true;

        static constexpr bool CAN_SHARE_ANALYSIS = true;
        bool clone_from(const KLULinearSolver & /*other*/) { return false; }
        bool ready_to_refactorize() const noexcept { return false; }

    private:
        // no copy allowed (matches the real KLULinearSolver)
        KLULinearSolver(const KLULinearSolver&) = delete;
        KLULinearSolver(KLULinearSolver&&) = delete;
        KLULinearSolver & operator=(KLULinearSolver&&) = delete;
        KLULinearSolver & operator=(const KLULinearSolver&) = delete;
};

} // namespace ls2g
#endif // KLSOLVER_H
#endif // KLU_SOLVER_AVAILABLE (or _READ_THE_DOCS)