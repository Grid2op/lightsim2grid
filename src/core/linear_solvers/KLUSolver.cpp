// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "KLUSolver.hpp"
#include "KLUStaticPivotSolver.hpp"  // constrained_order

#include <iostream>

namespace ls2g {

ErrorType KLULinearSolver::reset(){
    // release both handles (the numeric one's deleter uses common_) before resetting common_
    numeric_.reset();
    symbolic_.reset();
    symbolic_settled_ = false;
    common_ = klu_common();
    klu_defaults(&common_);
    ordering_constraints_.clear();
    return ErrorType::NoError;
}

ErrorType KLULinearSolver::analyze(const EigenRefConstRealSpMat & J){
    // J is const here, but `klu_analyze` signature expects non-const arrays, so I const_cast
    const auto n = J.cols();
    // free any previous factorization (using the current common_) before resetting it,
    // so re-analyzing without a prior reset() no longer leaks the old handles
    numeric_.reset();
    symbolic_.reset();
    symbolic_settled_ = false;
    common_ = klu_common();
    klu_defaults(&common_);
    auto * Ap = const_cast<Eigen::SparseMatrix<real_type>::StorageIndex *>(J.outerIndexPtr());
    auto * Ai = const_cast<Eigen::SparseMatrix<real_type>::StorageIndex *>(J.innerIndexPtr());
    if(ordering_constraints_.empty() && fill_reducing_ordering_ == FillReducingOrdering::AMD){
        symbolic_ = klu_share_symbolic(klu_analyze(n, Ap, Ai, &common_));
    } else {
        // the order is the one given: BTF's strongly connected components would reorder it
        common_.btf = 0;
        std::vector<int> perm;
        if(!constrained_order(static_cast<int>(n), Ap, Ai, ordering_constraints_, fill_reducing_ordering_, perm)) return ErrorType::SolverAnalyze;
        symbolic_ = klu_share_symbolic(klu_analyze_given(n, Ap, Ai, perm.data(), perm.data(), &common_));
    }
    if(common_.status != KLU_OK) return ErrorType::SolverAnalyze;
    return ErrorType::NoError;
}

bool KLULinearSolver::clone_from(const KLULinearSolver & other){
    if(&other == this) return symbolic_ != nullptr && symbolic_settled_;
    numeric_.reset();  // with the current common_, before it is overwritten
    // the settings, then the analysis: klu_factor reads its options off common_, the
    // ordering off the symbolic object (which records whether BTF was used)
    common_ = other.common_;
    guard_pivot_growth_ = other.guard_pivot_growth_;
    rcond_ref_ = 0.;  // no reference until this solver's first factorize
    rgrowth_threshold_ = other.rgrowth_threshold_;
    last_rgrowth_ = std::numeric_limits<real_type>::quiet_NaN();
    ordering_constraints_ = other.ordering_constraints_;
    fill_reducing_ordering_ = other.fill_reducing_ordering_;
    // an analysis no factorization went through yet is not shared: klu_factor would still
    // write its fill estimates (see KluSharedSymbolic)
    const bool share = other.symbolic_ != nullptr && other.symbolic_settled_;
    symbolic_ = share ? other.symbolic_ : KluSharedSymbolic();
    symbolic_settled_ = share;
    return share;
}

ErrorType KLULinearSolver::factorize(const EigenRefConstRealSpMat & J){
    // J is const here, but `klu_factor` signature expects non-const arrays, so I const_cast
    // reset() frees any previous numeric factorization before storing the new one
    numeric_.reset(klu_factor(const_cast<Eigen::SparseMatrix<real_type>::StorageIndex *>(J.outerIndexPtr()),
                              const_cast<Eigen::SparseMatrix<real_type>::StorageIndex *>(J.innerIndexPtr()),
                              const_cast<real_type*>(J.valuePtr()),
                              symbolic_.get(), &common_));
    if(common_.status != KLU_OK) return ErrorType::SolverFactor;
    symbolic_settled_ = true;
    if(guard_pivot_growth_){
        // the reference a later refactorization is judged against
        rcond_ref_ = 0.;
        if(klu_rcond(symbolic_.get(), numeric_.get(), &common_) == 1) rcond_ref_ = common_.rcond;
    }
    return ErrorType::NoError;
}

ErrorType KLULinearSolver::refactorize(const EigenRefConstRealSpMat & J){
    last_rgrowth_ = std::numeric_limits<real_type>::quiet_NaN();
    // J is const here, but `klu_refactor` signature expects arrays and not const arrays
    // so I const_cast
    int ok = klu_refactor(const_cast<Eigen::SparseMatrix<real_type>::StorageIndex *>(J.outerIndexPtr()),
                          const_cast<Eigen::SparseMatrix<real_type>::StorageIndex *>(J.innerIndexPtr()),
                          const_cast<real_type*>(J.valuePtr()),
                          symbolic_.get(), numeric_.get(), &common_);
    if(ok != 1){
        // std::cout << "\t KLU: refactor error" << std::endl;
        return ErrorType::SolverReFactor;
    }
    if(rgrowth_threshold_ > 0.){
        ok = klu_rgrowth(const_cast<Eigen::SparseMatrix<real_type>::StorageIndex *>(J.outerIndexPtr()),
                         const_cast<Eigen::SparseMatrix<real_type>::StorageIndex *>(J.innerIndexPtr()),
                         const_cast<real_type*>(J.valuePtr()),
                         symbolic_.get(), numeric_.get(), &common_);
        if(ok == 1) last_rgrowth_ = common_.rgrowth;
        if(ok != 1 || !(common_.rgrowth >= rgrowth_threshold_)) return ErrorType::SolverReFactor;
    }
    if(guard_pivot_growth_ && rcond_ref_ > 0.){
        // klu_rcond is min|diag(U)| / max|diag(U)|, O(n). Healthy refactorizations stay
        // within a modest factor of the reference; one that falls by this many orders of
        // magnitude has pivots that no longer suit the matrix
        constexpr double MAX_RCOND_DROP = 1e-8;
        if(klu_rcond(symbolic_.get(), numeric_.get(), &common_) != 1 ||
           !(common_.rcond >= MAX_RCOND_DROP * rcond_ref_)) return ErrorType::SolverReFactor;
    }
    return ErrorType::NoError;
}

ErrorType KLULinearSolver::solve(Eigen::Ref<RealVect> b){
    const int n = static_cast<int>(b.size());
    int ok = klu_solve(symbolic_.get(), numeric_.get(), n, 1, &b(0), &common_);
    if(ok != 1){
        // std::cout << "\t KLU: klu_solve error" << std::endl;
        return ErrorType::SolverSolve;
    }
    return ErrorType::NoError;
}

ErrorType KLULinearSolver::solve_transpose(Eigen::Ref<RealVect> b){
    // klu_tsolve walks the very same L / U factors as klu_solve, backwards: J^T is
    // never formed, and neither the symbolic analysis nor the numeric factorization
    // is repeated. That is what makes an adjoint (a vector-Jacobian product, as
    // reverse-mode differentiation of a powerflow needs) cost one triangular solve.
    const int n = static_cast<int>(b.size());
    int ok = klu_tsolve(symbolic_.get(), numeric_.get(), n, 1, &b(0), &common_);
    if(ok != 1){
        // std::cout << "\t KLU: klu_tsolve error" << std::endl;
        return ErrorType::SolverSolve;
    }
    return ErrorType::NoError;
}

ErrorType KLULinearSolver::solve_transpose_mat(Eigen::Ref<RealMat> B){
    // the same, for every column of B in one call: klu_tsolve walks the factors once per
    // few right-hand sides rather than once per right-hand side
    if(B.cols() == 0) return ErrorType::NoError;
    int ok = klu_tsolve(symbolic_.get(), numeric_.get(), static_cast<int>(B.outerStride()),
                        static_cast<int>(B.cols()), B.data(), &common_);
    if(ok != 1) return ErrorType::SolverSolve;
    return ErrorType::NoError;
}

} // namespace ls2g
