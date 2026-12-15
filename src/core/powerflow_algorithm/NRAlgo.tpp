// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

template<class LinearSolver, class NRSystem>
bool NRAlgo<LinearSolver, NRSystem>::compute_pf(
        const EigenRefConstCplxSpMat     & Ybus,
        const Eigen::Ref<const CplxVect> & V,
        const Eigen::Ref<const CplxVect> & Sbus,
        const Eigen::Ref<const IntVect>  & slack_ids,
        const Eigen::Ref<const RealVect> & slack_weights,
        const Eigen::Ref<const IntVect>  & pv,
        const Eigen::Ref<const IntVect>  & pq,
        int                              max_iter,
        real_type                        tol)
{
    if (!begin_solve()) return false;
    auto timer = CustTimer();

    bool need_init = false;
    if (!setup(Ybus, V, Sbus, slack_ids, slack_weights, pv, pq, need_init, [](){})) {
        timer_total_nr_ += timer.duration();
        return false;
    }
    const bool res = newton(max_iter, tol, need_init);
    finalize();
    timer_total_nr_ += timer.duration();
    return res;
}

// Phases 1 and 2 of a solve, see the declaration.
template<class LinearSolver, class NRSystem>
template<class BeforeInitTopology>
bool NRAlgo<LinearSolver, NRSystem>::setup(
        const EigenRefConstCplxSpMat     & Ybus,
        const Eigen::Ref<const CplxVect> & V,
        const Eigen::Ref<const CplxVect> & Sbus,
        const Eigen::Ref<const IntVect>  & slack_ids,
        const Eigen::Ref<const RealVect> & slack_weights,
        const Eigen::Ref<const IntVect>  & pv,
        const Eigen::Ref<const IntVect>  & pq,
        bool                             & need_init,
        BeforeInitTopology               && before_init_topology)
{
    auto timer_pre = CustTimer();

    // Determine whether topology rebuild is required.
    bool need_rebuild = (
        need_factorize_ ||
        _solver_control.need_reset_solver() ||
        _solver_control.has_dimension_changed() ||
        _solver_control.has_slack_participate_changed() ||
        _solver_control.ybus_change_sparsity_pattern() ||
        _solver_control.has_ybus_some_coeffs_zero() ||
        // Ybus was recomputed (need_recompute_ybus) but NOT listed here on purpose: if it kept
        // its sparsity pattern (only the VALUES of its coefficients changed, eg the impedance
        // of a line) the pv/pq maps, the sparsity of J and the symbolic analysis of the linear
        // solver are all still valid, and the first iteration below only refactorizes. A change
        // of the pattern has to be flagged by whoever makes it (ybus_change_sparsity_pattern,
        // has_ybus_some_coeffs_zero, ...), see the debug check right below.
        _solver_control.has_pv_changed() ||
        _solver_control.has_pq_changed()
    );
#ifndef NDEBUG
    // Nothing else tells this solver that Ybus changed its pattern, so check it: a Ybus
    // recomputed with another number of coefficients whose change was not flagged would be
    // read through the value maps of the previous one.
    assert(!(_solver_control.need_recompute_ybus() && !need_rebuild && Ybus.nonZeros() != ybus_nnz_) &&
           "Ybus changed its sparsity pattern without being flagged (tell_ybus_change_sparsity_pattern)");
#endif

    // a copy keeping the system it was copied with lets the driver declare again first (see
    // clone_from); a copy that rebuilds anyway has nothing to compare
    const bool redeclare = redeclare_pending_ && !need_rebuild;
    redeclare_pending_ = false;

    if (need_rebuild) {
        // Reset linear solver state before re-initialization.
        ErrorType rs = _linear_solver.reset();
        if (rs != ErrorType::NoError) err_ = rs;
    }

    // linear solver failed to reset or I had a previous error
    // without a explicit call to "reset"
    if (!((err_ == ErrorType::NotInitError) || (err_ == ErrorType::NoError))) {
        timer_pre_proc_ += timer_pre.duration();
        return false;
    }
    // The system fills OUR mismatch buffers -- it is ours, so it writes into the
    // members a caller reads through BaseAlgo::get_bus_mismatch(), the same two the
    // FDPF fills directly. Two pointer stores; done here rather than at construction
    // because the system is a member and this is the first point both exist.
    _system.set_mismatch_buffers(mis_bus_, ybus_v_);

    // Phase 1.5: update V/Sbus pointers and initial voltage state (cheap, always).
    _system.update_state(BaseAlgo::lsgrid_ptr_, Ybus, V, Sbus, slack_weights);
    // a few comparisons, set before the first (re)factorization of this solve
    detail::set_pivot_growth_guard_impl(_linear_solver, _system.has_voltage_controllers(), 0);

    // A copy's first setup: the driver's controls are new and have reserved nothing. They
    // declare now, at the point a rebuild would have them declare; what they declare in the
    // system is compared with what the copy holds. The same: the copied layout and the
    // analysis stand. Different (they would not build the J the copy holds): rebuild.
    if (redeclare) {
        const typename NRSystem::Declarations copied = _system.declarations();
        before_init_topology();
        if (_system.declarations() != copied) {
            need_rebuild = true;
            ErrorType rs = _linear_solver.reset();
            if (rs != ErrorType::NoError) {
                err_ = rs;
                timer_pre_proc_ += timer_pre.duration();
                return false;
            }
        }
    }

    // Phase 1: rebuild pvpq maps, lag, etc. (skipped when topology is unchanged).
    if (need_rebuild) {
        before_init_topology();
        _system.init_topology(slack_ids, slack_weights, pv, pq);
    }

    // Phase 2: rebuild J sparsity + value_map, then initialize linear solver.
    need_init = need_rebuild;
    if (need_rebuild) {
        _system.build_J_sparsity();
        n_ = static_cast<int>(_system.J().cols());
#ifndef NDEBUG
        ybus_nnz_ = Ybus.nonZeros();  // only used by the debug check above
#endif
    }
    timer_pre_proc_ += timer_pre.duration();
    return true;
}

// The Newton iterations, from whatever state the system holds: the one setup put it in,
// or -- for an outer loop resuming the solve -- the one the previous call left, possibly
// edited by value. Always factorizes on its first iteration: analyze + factorize if
// `need_init`, factorize if asked (request_factorize), refactorize otherwise.
template<class LinearSolver, class NRSystem>
bool NRAlgo<LinearSolver, NRSystem>::newton(int max_iter, real_type tol, bool need_init)
{
    auto timer_pre = CustTimer();

    // Initial mismatch (negated: Sbus - Scomp)
    RealVect F = _system.mismatch();

    // Distributed slack: the per-solve initial guess for `slack_absorbed` is
    // `Re(sum(Sbus))`, which is the right answer only at a flat start of a
    // lossless grid whose entire right-hand side is Sbus. Now that the residual
    // is on the table, the exact value follows from it -- the sum of the P
    // equations is affine in `slack_absorbed` and in nothing else -- and the
    // residual is corrected in place rather than re-evaluated. A seed that
    // already satisfies the KCL (another powerflow's output) then converges in
    // zero iterations instead of one. No-op for the single-slack systems.
    _system.calibrate_slack_absorbed(F);

    timer_pre_proc_ += timer_pre.duration();
    bool converged = _check_for_convergence(F, tol);  // counted in timer_check_
    nr_iter_       = 0;
    bool res       = true;
    bool need_factorize = true;   // factorize on first iteration

    while ((!converged) & (nr_iter_ < max_iter)) {
        nr_iter_++;

        // LSGrid::set_uniform_voltage_start: the first step is taken from the caller's
        // magnitudes at the held buses (see NRSystem::begin_vm_lift). Only once the
        // seeded voltage failed the test above, so a start that already converges is
        // left alone, and the residual is re-evaluated at that point.
        const bool lifting = (nr_iter_ == 1) && _system.begin_vm_lift();
        if (lifting) {
            _system.mismatch_into(F);
            _system.calibrate_slack_absorbed(F);
        }

        need_factorize = (need_factorize || should_refactor_policy(nr_iter_));
        if (need_factorize) {
            // Phase 3: fill J numerically with current V.
            _system.fill_internal_variables(true);  // timer_dSbus_ (Ybus . V: the residual's)
            _system.fill_J();  // timer_fillJ_

            if (need_init) {
                // New sparsity pattern: analyze (structure) then factorize (values). A
                // solver that orders with constraints gets the system's first (or none,
                // see set_constrained_ordering).
                detail::set_ordering_constraints_impl(_linear_solver, _system, constrained_ordering_, 0);
                detail::set_fill_reducing_ordering_impl(_linear_solver, fill_reducing_ordering_, 0);
                err_ = _linear_solver.analyze(_system.J());
                if (err_ == ErrorType::NoError) {
                    err_ = _linear_solver.factorize(_system.J());
                }
                need_init = false;
                need_factorize_ = false;
            } else if (need_numeric_factorize_) {
                err_ = _linear_solver.factorize(_system.J());
            } else {
                err_ = _linear_solver.refactorize(_system.J());
            }
            need_numeric_factorize_ = false;
            if (err_ != ErrorType::NoError) { res = false; break; }
            need_factorize = false;
        }

        if (lifting) _system.add_vm_lift_rhs(F);  // J was filled at the lifted point

        // Solve J * dx = F  (F = mismatch, negated convention; F overwritten with dx)
        err_ = _linear_solver.solve(F);
        if (err_ != ErrorType::NoError) {
            res = false; break;
        }

        // Apply scaling policy (runtime dispatch). Not on the lifted step: the held
        // magnitudes reach their targets in full, so the rest of the step must too --
        // and a line search would measure it at magnitudes the step assumed moved.
        auto timer_sc = CustTimer();
        real_type coeff = lifting ? static_cast<real_type>(1.) : scaling_policy_->scale(_system, F);
        // scale F in place rather than passing the `coeff * F` expression:
        // binding it to apply_step's Eigen::Ref<const RealVect> parameter made
        // Eigen materialise the expression into a heap temporary on every
        // iteration. F is dead here -- it is overwritten by the new mismatch
        // just below -- so scaling it in place is free, and the full-Newton
        // case (coeff == 1, the NoScaling policy) does not even pay the scan.
        if (coeff != static_cast<real_type>(1.)) F *= coeff;
        timer_scale_ += timer_sc.duration();

        // timer_Va_Vm_ is the (Va, Vm) update and the voltage rebuild that follows
        // it -- what apply_step does, and nothing else. It used to start above and
        // so charged the scaling of F to it as well, which is not a voltage
        // computation: applying `coeff` is the second half of the scaling policy and
        // now counts where the policy itself does.
        auto timer_va_vm = CustTimer();
        _system.apply_step(F);
        if (lifting) _system.end_vm_lift();
        timer_Va_Vm_ += timer_va_vm.duration();

        // New mismatch (written into F's existing buffer: its dimension cannot
        // change inside the loop)
        auto timer_mis = CustTimer();
        _system.mismatch_into(F);
        timer_mismatch_ += timer_mis.duration();
        if (!F.allFinite()) { err_ = ErrorType::InifiniteValue; break; }
        converged = _check_for_convergence(F, tol);  // timer_check_
        need_factorize = false;
    }

    // a factorization or a solve that failed on the lifted step: the held buses are
    // put back at their targets, which is where every other path leaves them
    _system.end_vm_lift();

    if (!converged) {
        if (err_ == ErrorType::NoError) err_ = ErrorType::TooManyIterations;
        res = false;
    }
    return res;
}

// After the last Newton iterations of a solve: publish the voltages and fold the timers.
template<class LinearSolver, class NRSystem>
void NRAlgo<LinearSolver, NRSystem>::finalize()
{
    // Synchronise BaseAlgo's voltage state
    V_  = _system.V();
    Vm_ = _system.Vm();
    Va_ = _system.Va();

    // The angle this algorithm REPORTS is canonical, like the FDPF's. Done here,
    // on our own copy and once per solve, rather than inside the iteration:
    // nothing in there cares about a multiple of 2.pi (V is rebuilt through
    // cos / sin, and the step accumulates into Va_ regardless), and the system's
    // own Va_ stays exactly as the iteration left it.
    //
    // Until now the Newton-Raphson did not wrap at all. It got the effect by
    // accident, from the atan2 in a repair that only fires on a trajectory heading
    // for divergence, so a converged solve could report an angle outside
    // [-pi, pi] where the FDPF never did.
    //
    // wrap_va asks before it acts, and on a converged solve the answer is "already
    // in range": measured at +25k instructions per solve on case9241pegase, out of
    // 206M, for an invariant this family did not have.
    wrap_va(Va_);

    // Propagate NRSystem timers to NRAlgo
    timer_dSbus_ += _system.timer_dSbus();
    timer_fillJ_ += _system.timer_fillJ();
    _system.reset_timers();

    #ifdef __COUT_TIMES
        {
            const LinearSolverStats lsstats = detail::get_stats_impl(_linear_solver, 0);
            std::cout << "Computation time: "
                      << "\n\t timer_initialize_: " << lsstats.timer_initialize_
                      << "\n\t timer_dSbus_: " << timer_dSbus_
                      << "\n\t timer_fillJ_: " << timer_fillJ_
                      << "\n\t timer_Fx_: " << timer_Fx_
                      << "\n\t timer_check_: " << timer_check_
                      << "\n\t timer_solve_: " << lsstats.timer_solve_
                      << "\n\t timer_total_nr_: " << timer_total_nr_
                      << "\n\n";
        }
    #endif
}

template<class LinearSolver, class NRSystem>
void NRAlgo<LinearSolver, NRSystem>::clone_from(const NRAlgo & other)
{
    if (&other == this) return;
    // the settings: the Newton's parameters (scaling, refactor policy, orderings, the
    // linear solver's fallback threshold), then the linear solver's own
    set_config(other.get_config());
    constrained_ordering_ = other.constrained_ordering_;
    fill_reducing_ordering_ = other.fill_reducing_ordering_;
    reset_timer();
    // what the last solve published (get_V, ...), and its state: the copy's next solve is
    // the one `other`'s next solve would be
    n_ = other.n_;
    V_ = other.V_;
    Vm_ = other.Vm_;
    Va_ = other.Va_;
    nr_iter_ = other.nr_iter_;
    err_ = other.err_;
    mis_bus_ = other.mis_bus_;
    ybus_v_ = other.ybus_v_;
    _solver_control = other._solver_control;

    // The system carries the run configuration (switchable buses, masks, caches, ...) as
    // well as the layout, so it is copied either way; the layout is kept only with the
    // analysis it goes with.
    _system.copy_state_from(other._system);
    const bool kept = _linear_solver.clone_from(other._linear_solver) && !other.need_factorize_;
    need_factorize_ = !kept;
    redeclare_pending_ = kept;
    // KLU's numeric factorization is not copied: factorize (the analysis kept) rather
    // than refactorize, unless the linear solver holds what a refactorization needs
    need_numeric_factorize_ = kept && (other.need_numeric_factorize_ || !_linear_solver.ready_to_refactorize());
    ybus_nnz_ = kept ? other.ybus_nnz_ : -1;
}

template<class LinearSolver, class NRSystem>
void NRAlgo<LinearSolver, NRSystem>::reset()
{
    BaseAlgo::reset();
    _system.clear_jacobian();
    need_factorize_ = true;
    need_numeric_factorize_ = false;
    n_ = -1;
    ErrorType reset_status = _linear_solver.reset();
    if (reset_status != ErrorType::NoError) err_ = reset_status;
}
