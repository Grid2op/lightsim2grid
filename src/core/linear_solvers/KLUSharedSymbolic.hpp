// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef KLU_SHARED_SYMBOLIC_H
#define KLU_SHARED_SYMBOLIC_H

#ifdef KLU_SOLVER_AVAILABLE

#include <memory>

namespace ls2g {

// as in KLUSolver.hpp and KLUStaticPivotSolver.hpp, so that the KLU types are the same
// whichever of the three is included first
extern "C" {
    #include "cs.h"
    #include "klu.h"
}

/**
 * KLU's symbolic analysis, shared by a solver and the solvers cloned from it (their
 * `clone_from`). `klu_refactor`, `klu_solve`, `klu_tsolve`, `klu_rcond`, `klu_rgrowth` and
 * `klu_extract` only read a `klu_symbolic`. `klu_factor` writes it once: given an ordering
 * (klu_analyze_given), the analysis has no fill estimate per block (`Lnz[block]` EMPTY), and
 * the first factorization records the one it found; later factorizations only read it. So
 * an analysis is shared only once a factorization on it went through (the solvers'
 * `symbolic_settled_`): from then on the owners may use it at the same time, from several
 * threads. A solver that analyzes again gets a new one; the others keep theirs.
 *
 * Freed by its last owner, with a `klu_common` of the deleter's own: the one of the solver
 * that made it may be gone by then (klu_free_symbolic only checks it).
 */
struct KluSymbolicFree {
    void operator()(klu_symbolic * ptr) const noexcept {
        if(ptr == nullptr) return;
        klu_common common;
        klu_defaults(&common);
        klu_free_symbolic(&ptr, &common);
    }
};

using KluSharedSymbolic = std::shared_ptr<klu_symbolic>;

// take ownership of what klu_analyze / klu_analyze_given returned (null when they failed)
inline KluSharedSymbolic klu_share_symbolic(klu_symbolic * ptr) {
    return KluSharedSymbolic(ptr, KluSymbolicFree());
}

} // namespace ls2g

#endif // KLU_SOLVER_AVAILABLE
#endif // KLU_SHARED_SYMBOLIC_H
