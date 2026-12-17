// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef SPARSELUSOLVER_H
#define SPARSELUSOLVER_H
#include <iostream>

// eigen is necessary to easily pass data from numpy to c++ without any copy.
// and to optimize the matrix operations
#include "Utils.hpp"

#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"
#include "Eigen/SparseLU"

namespace ls2g {

/**
class to handle the solver using newton-raphson method, using a "SparseLU" algorithm from Eigen
and sparse matrices.

As long as the admittance matrix of the sytem does not change, you can reuse the same solver.
Reusing the same solver is possible, but "reset" method must be called.

Otherwise, unexpected behaviour might follow, including "segfault".

**/
class LS2G_API SparseLULinearSolver final
{
    public:
        SparseLULinearSolver() noexcept :solver_(){}
        ~SparseLULinearSolver() noexcept = default;
        
        // public api
        ErrorType analyze(const EigenRefConstRealSpMat & J);   // reordering + symbolic factorization (structure only)
        ErrorType factorize(const EigenRefConstRealSpMat & J); // numeric factorization (requires values)
        ErrorType refactorize(const EigenRefConstRealSpMat & J);  // re-numeric factorization, reuses symbolic
        ErrorType solve(Eigen::Ref<RealVect> b) const;
        // NB not const, unlike solve(): Eigen's SparseLU::transpose() is a non-const
        // member (it hands the view a pointer to the solver it must reuse).
        ErrorType solve_transpose(Eigen::Ref<RealVect> b);
        ErrorType solve_transpose_mat(Eigen::Ref<RealMat> B);  // J^T X = B, every column at once
        ErrorType reset(){
            return ErrorType::NoError;
        }

        // can this linear solver solve a block of right-hand sides at once (solve_transpose_mat)
        static constexpr bool CAN_SOLVE_MAT = true;

        // can this linear solver solve J^T x = b out of the factorization of J
        static constexpr bool CAN_SOLVE_TRANSPOSE = true;
    private:
        // solver initialization
        Eigen::SparseLU<Eigen::SparseMatrix<real_type>, Eigen::COLAMDOrdering<int> >  solver_;

        // no copy allowed
        SparseLULinearSolver(const SparseLULinearSolver&) = delete;
        SparseLULinearSolver(SparseLULinearSolver&&) = delete;
        SparseLULinearSolver & operator=(SparseLULinearSolver&&) = delete;
        SparseLULinearSolver & operator=(const SparseLULinearSolver&) = delete;
};


} // namespace ls2g

#endif // SPARSELUSOLVER_H
