// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "BaseBatchSweep.hpp"

#include <algorithm>
#include <atomic>
#include <memory>
#include <sstream>
#include <thread>
#include <vector>

namespace ls2g {

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
void BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::_run_one_step(
    size_t i, AlgorithmSelector & algo, AlgoControl & control,
    Eigen::SparseMatrix<cplx_type> & Ybus, CplxVect & V,
    CplxVect & sbus_scratch, RealVect & sw_scratch,
    bool ac_solver_used, int max_iter, real_type tol_solver,
    int & nb_solved, int & nb_converged, double & timer_solver, double & timer_modif_ybus,
    bool & conv, bool & invertible, OuterRowView * row_view)
{
    // re-seed |V| at every voltage-regulating generator's regulated bus with this
    // row's own target (modify_gen_v; a no-op if it was never set, or on a
    // SbusPolicy::NOOP instantiation). Applied unconditionally, AC or DC, matching
    // the existing precedent in BaseBatchSolverSynch::_finish_preprocessing (which
    // also seeds vm before branching AC/DC) -- DC's own equations ignore |V|
    // magnitude, so this is harmless there. Covers both BatchInitKind variants: V
    // already holds "this row's starting point" by the time _run_one_step runs
    // (either freshly reset to Vinit_solver for FromSeed, or carried over from the
    // previous row's convergence for FromPreviousStep / TimeSeries), so a single
    // unconditional call here re-applies the *current* row's target every time.
    // A row asking two generators on one bus for two different magnitudes has an input
    // no solution can meet (see _row_gen_v_conflicts). Nothing to solve, so it is
    // reported as a row skipped before the solver: not invertible, not converged.
    if(_row_gen_v_conflicts(i)){
        conv = false;
        invertible = false;
        return;
    }
    // a row the batch does not support (see _mark_row_batch_unsupported): reported BATCH_UNSUPPORTED by
    // _store_row_status, nothing to put back
    if(_row_is_batch_unsupported(i)){
        conv = false;
        invertible = false;
        return;
    }

    // a row whose outer loops restart from the grid's targets starts from its set-points too,
    // as without init_from_n_powerflow; the row's own gen_v and topology seeds come after it
    if(row_view != nullptr && _row_restarts_outer_loops_from_solved_v(i)) _seed_vm_at_set_points(V);
    _apply_step_gen_v(i, V);
    _apply_step_topo_seed(i, V);
    _apply_step_dc_vm_reset(i, V);
    _apply_step_vc_v_set(i, algo);

    // the Ybus edit, and its timer, only where Ybus varies at all: the hooks compile
    // to nothing on a TimeSeries, the clock reads around them did not
    if(YbusPolicy::supports_contingency){
        auto t1 = CustTimer();
        invertible = _remove_step_coeffs(Ybus, i, ac_solver_used, algo);
        timer_modif_ybus += t1.duration();
    } else {
        invertible = true;
    }

    // the row as the outer loops see it (an algorithm that runs them only)
    if(row_view != nullptr){
        _fill_outer_row_view(i, nullptr, *row_view);
        _set_outer_row_resume(i, *row_view);
        algo.set_outer_row_view(row_view);
    }
    _apply_row_tripped_controllers(i, algo);

    if(invertible){
        if(!_has_gen_contingency()){
            // the layout's own weights and injection on the common row; this row's own
            // where the slack pre-pass moved set-points / saturated units
            // (_prepare_slack_redistribution) -- both by reference, no row allocates
            bool no_unit = false;
            const RealVect & sw = _row_slack_weights(i, sw_scratch, no_unit);
            const CplxVect & sb = _step_sbus_row(i, sbus_scratch);
            const LinearSolverStats lin_before = algo.get_linear_solver_stats_before_solve();
            conv = compute_one_powerflow(algo, control, nb_solved, nb_converged, timer_solver,
                                         Ybus, V, sb,
                                         active_layout().slack_bus_id_solver.as_eigen(), sw,
                                         active_layout().bus_pv.as_eigen(), active_layout().bus_pq.as_eigen(),
                                         max_iter, tol_solver);
            _record_row_solve_stats(i, algo, lin_before);
            // while this row's Ybus edits are still in place -- see _maybe_store_jacobian
            // (and _record_row_bus_q, which reads the mismatch of the system this row
            // solved)
            if(conv){
                _record_row_balance(i, algo, Ybus, V, sw, no_unit, sb, nullptr);
                _maybe_store_jacobian(i, algo);
                _record_row_physical(i, algo, V, sw, sb);
                _record_row_gen_results(i, algo, Ybus, V, sw, sb);
                _maybe_keep_row_resume(i, algo);
            }
        } else {
            // generator contingencies: this row's buses that keep a live local voltage
            // controller stay pinned (their Q row is the identity, so |V| holds at the
            // setpoint); the ones that lost their last controller are released and
            // behave as ordinary PQ buses. The pv / pq vectors handed to the solver are
            // the SAME on every row -- that is the whole point, it is what keeps the
            // symbolic factorization alive across the sweep. The slack weights are this
            // row's own, re-derived without the participating machines it took out.
            // The algorithm rests with every switchable bus pinned: only a row that
            // actually flips one touches the pinning (see _row_flips_pv).
            const bool flips = _row_flips_pv(i);
            if(flips) algo.set_pv_pinned_buses(_row_pv_pinned(i));
            bool no_unit = false;
            const RealVect & sw = _row_slack_weights(i, sw_scratch, no_unit);
            const CplxVect & sb = _step_sbus_row(i, sbus_scratch);
            const LinearSolverStats lin_before = algo.get_linear_solver_stats_before_solve();
            conv = compute_one_powerflow(algo, control, nb_solved, nb_converged, timer_solver,
                                         Ybus, V, sb,
                                         active_layout().slack_bus_id_solver.as_eigen(), sw,
                                         active_layout().bus_pv.as_eigen(), active_layout().bus_pq.as_eigen(),
                                         max_iter, tol_solver);
            _record_row_solve_stats(i, algo, lin_before);
            // before the pinning is restored, and before the Ybus is put back: the
            // refreshed Jacobian has to describe the system THIS row solved, and so does
            // the state the physical-limit checks read
            if(conv){
                _record_row_balance(i, algo, Ybus, V, sw, no_unit, sb, nullptr);
                _maybe_store_jacobian(i, algo);
                _record_row_physical(i, algo, V, sw, sb);
                _record_row_gen_results(i, algo, Ybus, V, sw, sb);
                _maybe_keep_row_resume(i, algo);
            }
            if(flips) algo.set_pv_pinned_buses(_switchable_buses_);
        }
    } else {
        conv = false;
    }

    if(YbusPolicy::supports_contingency){
        auto t2 = CustTimer();
        _readd_step_coeffs(Ybus, i, ac_solver_used, algo);
        timer_modif_ybus += t2.duration();
    }
}

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
void BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::_run_range(
    RowSource & rows,
    AlgorithmSelector & algo, AlgoControl & control,
    Eigen::SparseMatrix<cplx_type> & Ybus,
    const Eigen::Ref<const CplxVect> & Vinit_solver,
    bool ac_solver_used, int max_iter, real_type tol_solver,
    int & nb_solved, int & nb_converged, double & timer_solver, double & timer_modif_ybus,
    int & first_diverging_step, std::exception_ptr & err,
    bool needs_solver_init)
{
    // the row as the outer loops see it, for an algorithm that runs them
    OuterRowView row_view;
    OuterRowView * outer_view = algo.supports_outer_loops() ? &row_view : nullptr;
    try {
        CplxVect V = Vinit_solver;
        CplxVect sbus_scratch;   // this row's injection, where it varies
        RealVect sw_scratch;     // the re-derived slack weights of a row that needs its own

        if(needs_solver_init) control.tell_all_changed();
        if(!ac_solver_used) control.tell_recompute_sbus();
        // the loop's resting state, established once: every switchable bus pinned, so
        // that only a row that flips one touches the pinning (see _row_flips_pv)
        if(_has_pv_switching()) algo.set_pv_pinned_buses(_switchable_buses_);

        bool first_row = true;
        size_t i = 0;
        while(rows.next(i)){
            _zero_result_row(i);
            const bool is_first_row = first_row;
            first_row = false;
            // this single line is the whole difference between the FromSeed and
            // FromPreviousStep instantiations (chained vs. independent steps) --
            // INIT is a compile time constant, only one branch is ever taken.
            if(INIT == BatchInitKind::FromSeed){
                // ... or from the row's own seed (ScenarioSweep::set_row_seeds)
                const CplxVect * seed_v = _row_seed_v(i);
                if(seed_v != nullptr) V = *seed_v;
                else V = Vinit_solver;
            }

            bool conv = false;
            bool invertible = true;
            _run_one_step(i, algo, control, Ybus, V, sbus_scratch, sw_scratch, ac_solver_used, max_iter, tol_solver,
                          nb_solved, nb_converged, timer_solver, timer_modif_ybus, conv, invertible, outer_view);
            // a chained row starts from the previous one's solution (TimeSeries, single
            // threaded): only the first takes the uniform start, if it was not withdrawn
            // already (init_from_n_powerflow)
            if(INIT == BatchInitKind::FromPreviousStep && is_first_row){
                _grid_model.set_ac_uniform_start_vm(RealVect());
            }

            control.tell_none_changed();
            if(!ac_solver_used) control.tell_recompute_sbus();

            if(conv && _dc_lazy_storage_used_ && _compute_limit_violations_){
                // V's angle is stale in the DC fast path (never refreshed from the
                // solve -- see compute_one_powerflow / BaseAlgo::set_lazy_v):
                // current-limit checks need the real per-bus angle, so rebuild it
                // here for just this row, from the fresh theta (algo.get_Va()) and
                // V's own magnitude (still correct -- DC never changes |V|, see
                // BaseDCAlgo::compute_pf_dc). Paid only when limit violations are
                // actually requested.
                const RealVect Vm_local = V.array().abs();
                const auto & Va_local = algo.get_Va();
                CplxVect V_violations(V.size());
                for(Eigen::Index k = 0; k < V_violations.size(); ++k){
                    V_violations[k] = std::polar(Vm_local[k], Va_local[k]);
                }
                _store_row_status(i, conv, invertible, V_violations);
            } else {
                _store_row_status(i, conv, invertible, V);
            }

            if(!conv){
                first_diverging_step = static_cast<int>(i);
                // A diverging/non-invertible step stops this whole range only when
                // steps are chained (TimeSeries, INIT == FromPreviousStep): a later
                // row's Vinit depends on this one, so there is nothing meaningful left
                // to compute past the failure. Every other instantiation (InjectionSweep,
                // ContingencyAnalysis, ScenarioSweep) uses BatchInitKind::FromSeed --
                // its rows are independent of one another and of their ordering (see
                // eg InjectionSweep's own docstring), so one failing row must not
                // prevent the rest of the range from being computed. Aborting there
                // would silently leave every later row as an unattempted zero row,
                // indistinguishable from an actual divergence. A skip is just one more
                // zero row / NOT_SIMULATED-or-DIVERGENCE violation, already recorded
                // above by _store_row_status. The rows left in the range read back as
                // not computed.
                if(INIT == BatchInitKind::FromPreviousStep){
                    _zero_result_rows_left(rows);
                    break;
                }
                continue;
            }
            if(_dc_lazy_storage_used_){
                _thetas.row(i)(active_layout().id_solver_to_me.as_eigen()) = algo.get_Va().array();
                // marks this row as actually solved -- see _dc_row_solved_ / _dc_vm_row_grid:
                // a row that never reaches here (eg an islanding DC contingency, which
                // diverges and is skipped above) must reconstruct as exact complex 0, not
                // as its (never written, so 0) theta paired with a nonzero base magnitude.
                if(static_cast<size_t>(i) < _dc_row_solved_.size()) _dc_row_solved_[i] = 1;
            } else {
                _voltages.raw().row(i)(active_layout().id_solver_to_me.as_eigen()) = V.array();
            }
        }
    } catch(...) {
        err = std::current_exception();
    }
    if(err) _zero_result_rows_left(rows);
    // the view dies here: the algorithm must not keep pointing at it
    if(outer_view != nullptr) algo.set_outer_row_view(&_base_row_view_);
}

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
template<class Y, typename std::enable_if<!Y::supports_contingency, int>::type>
void BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::_compute_threaded(
    size_t nb_steps, const CplxVect & Vinit_solver, bool ac_solver_used,
    int max_iter, real_type tol, real_type sn_mva, double & timer_thread_init)
{
    const real_type tol_ = tol / sn_mva;
    const int nb_thread = std::min(static_cast<int>(nb_steps), std::max(1, _nb_thread));
    // DC theta-only fast path (see BaseAlgo::set_lazy_v): _handle_disconnected_grid
    // never applies on this (!Y::supports_contingency) instantiation.
    const bool use_dc_lazy_v = !ac_solver_used;

    if(nb_thread <= 1){
        _thread_algos_were_reused_ = false;   // no workers on this path
        // single-threaded path: reuse the (already warmed up) member solver and
        // the member accumulators -> identical to the legacy code. Every row of a
        // FromSeed sweep starts from the same voltage: the solver may keep its
        // polar form (see BaseAlgo::set_start_polar_cache); a chained sweep never
        // repeats a start and is told so.
        _algo.set_lazy_v(use_dc_lazy_v);
        _algo.set_start_polar_cache(INIT == BatchInitKind::FromSeed);
        int step_diverge = -1;
        std::exception_ptr err;
        RowSource rows(0, nb_steps);
        _run_range(rows, _algo, _algo_controler, ac_cache_.mat, Vinit_solver,
                  ac_solver_used, max_iter, tol_, _nb_solved, _nb_converged, _timer_solver, _timer_modif_Ybus,
                  step_diverge, err, false);
        if(err) std::rethrow_exception(err);
        _status = step_diverge < 0 ? 1 : 0;
        return;
    }

    // multi-threaded path: every thread owns its solver and its solver control.
    // The admittance matrix is NOT copied per thread: the topology is fixed here,
    // so ac_cache_.mat/dc_cache_.mat stay read-only for the whole loop and are simply shared.
    auto timer_thread = CustTimer();
    // The workers are kept between calls, exactly like the member algorithm (both are
    // L2 -- see clear_batch_inputs, and set_reuse_base_case for why they share a switch).
    // A kept worker still holds the ledger, the Jacobian sparsity and the factorization
    // its last call built, so its first row refactorizes instead of paying a fresh
    // analyze -- the saving base-case reuse already bought the single-threaded path.
    const bool reuse_workers = _reuse_base_case_ &&
                               static_cast<int>(_thread_algos_.size()) == nb_thread;
    _thread_algos_were_reused_ = reuse_workers;
    if(!reuse_workers){ _thread_algos_.clear(); _thread_algos_.resize(nb_thread); }
    std::vector<std::unique_ptr<AlgorithmSelector> > & algos = _thread_algos_;
    std::vector<AlgoControl> controls(nb_thread);
    std::vector<int> th_nb_solved(nb_thread, 0);
    std::vector<int> th_nb_converged(nb_thread, 0);
    std::vector<double> th_timer_solver(nb_thread, 0.);
    std::vector<double> th_timer_modif_ybus(nb_thread, 0.);
    std::vector<int> th_diverge(nb_thread, -1);
    std::vector<std::exception_ptr> th_err(nb_thread);

    auto init_thread = [&](int t){
        if(algos[t] == nullptr) algos[t] = make_thread_algo();
        algos[t]->set_lazy_v(use_dc_lazy_v);
        algos[t]->set_start_polar_cache(INIT == BatchInitKind::FromSeed);
        controls[t] = _algo_controler;
    };

    // the rows are handed out one at a time from a queue all the workers share (see
    // RowSource); a chained batch (TimeSeries, which refuses nb_thread > 1 anyway) would
    // keep contiguous ranges, its rows depending on the previous one
    std::atomic<size_t> next_row(static_cast<size_t>(nb_thread));
    auto rows_of = [&](int t){
        if(INIT == BatchInitKind::FromSeed) return RowSource(next_row, static_cast<size_t>(t), nb_steps);
        size_t b, e;
        split_range(nb_steps, nb_thread, t, b, e);
        return RowSource(b, e);
    };
    // one worker, whichever thread ends up running it
    auto body = [&](int t){
        RowSource rows = rows_of(t);
        // building the worker's algorithm: an exception must reach th_err, not a worker's
        // std::thread (which would terminate the process), nor leave the calling thread
        // with the others still joinable (same). The batch throws then; the rows read back
        // as not computed.
        try { init_thread(t); } catch(...) {
            th_err[t] = std::current_exception();
            _zero_result_rows_left(rows);
            return;
        }
        _run_range(rows, *algos[t], controls[t], ac_cache_.mat, Vinit_solver, ac_solver_used, max_iter, tol_,
                  th_nb_solved[t], th_nb_converged[t], th_timer_solver[t], th_timer_modif_ybus[t], th_diverge[t], th_err[t],
                  !reuse_workers);
    };

    std::vector<std::thread> threads;
    threads.reserve(nb_thread - 1);
    for(int t = 1; t < nb_thread; ++t) threads.emplace_back([&body, t](){ body(t); });
    timer_thread_init = timer_thread.duration();
    body(0);
    for(auto & th : threads) th.join();

    // harvest each worker's linear-solver counters before its algorithm goes out of
    // scope: get_linear_solver_stats() reports the whole compute(), not just whichever
    // range the calling thread happened to take (see BaseBatchSolverSynch).
    _thread_solver_stats_.clear();
    _thread_solver_stats_.reserve(nb_thread);
    for(int t = 0; t < nb_thread; ++t){
        if(algos[t] != nullptr) _thread_solver_stats_.push_back(algos[t]->get_linear_solver_stats());
    }

    // A worker that threw is left wherever the exception caught it -- mid-row, with
    // its Ybus edits possibly not put back and its masking / PV pinning not restored.
    // Keeping such a worker would hand that state to the next call, so drop them all;
    // the next compute() builds fresh ones.
    for(int t = 0; t < nb_thread; ++t){
        if(th_err[t]){
            _thread_algos_.clear();
            std::rethrow_exception(th_err[t]);
        }
    }
    bool all_conv = true;
    for(int t = 0; t < nb_thread; ++t){
        _nb_solved += th_nb_solved[t];
        _nb_converged += th_nb_converged[t];
        _timer_solver += th_timer_solver[t];
        _timer_modif_Ybus += th_timer_modif_ybus[t];
        if(th_diverge[t] >= 0) all_conv = false;
    }
    _status = all_conv ? 1 : 0;
}

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
template<class Y, typename std::enable_if<Y::supports_contingency, int>::type>
void BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::_compute_threaded(
    size_t nb_steps, const CplxVect & Vinit_solver, bool ac_solver_used,
    int max_iter, real_type tol, real_type sn_mva, double & timer_thread_init)
{
    const real_type tol_ = tol / sn_mva;
    const bool mask_mode = _mask_mode();
    // DC theta-only fast path (see BaseAlgo::set_lazy_v): never on together with
    // mask_mode -- that path stays on the legacy, always-eager _voltages
    // accumulation (see _run_range_masked).
    const bool use_dc_lazy_v = !ac_solver_used && !mask_mode;

    if(std::min(static_cast<int>(nb_steps), std::max(1, _nb_thread)) <= 1){
        _thread_algos_were_reused_ = false;   // no workers on this path
        // single-threaded path: reuse the (already warmed-up) member solver, member
        // ac_cache_.mat and the member accumulators -> identical to the legacy code.
        _algo.set_lazy_v(use_dc_lazy_v);
        _algo.set_start_polar_cache(INIT == BatchInitKind::FromSeed);
        std::exception_ptr err;
        int step_diverge = -1;
        RowSource rows(0, nb_steps);
        if(mask_mode){
            _maybe_run_range_masked(rows, _algo, _algo_controler, ac_cache_.mat, Vinit_solver,
                                    ac_solver_used, max_iter, tol, sn_mva,
                                    _timer_modif_Ybus, _nb_solved, _nb_converged, _timer_solver, step_diverge, err, false);
        } else {
            _run_range(rows, _algo, _algo_controler, ac_cache_.mat, Vinit_solver, ac_solver_used,
                      max_iter, tol_, _nb_solved, _nb_converged, _timer_solver, _timer_modif_Ybus, step_diverge, err, false);
        }
        if(err) std::rethrow_exception(err);
        // meaningful only where SbusPolicy::supports_vary (ContingencyAnalysis has no
        // aggregate _status / get_status() -- each row is reported independently via
        // converged()/get_violations() instead); harmless write otherwise.
        if(SbusPolicy::supports_vary) _status = step_diverge < 0 ? 1 : 0;
        return;
    }

    // multi-threaded path: every thread owns its solver / control / Ybus copy
    // (unlike the !Y::supports_contingency overload above: emulating a
    // disconnection means editing Ybus, so it cannot be shared read-only).
    const int nb_thread = std::min(static_cast<int>(nb_steps), std::max(1, _nb_thread));
    // see the other overload: the workers are L2, kept between calls
    const bool reuse_workers = _reuse_base_case_ &&
                               static_cast<int>(_thread_algos_.size()) == nb_thread;
    _thread_algos_were_reused_ = reuse_workers;
    if(!reuse_workers){ _thread_algos_.clear(); _thread_algos_.resize(nb_thread); }
    std::vector<std::unique_ptr<AlgorithmSelector> > & algos = _thread_algos_;
    std::vector<AlgoControl> controls(nb_thread);
    // NB the Ybus copies are NOT kept: a row edits its worker's copy and puts it back
    // afterwards, so a kept copy would accumulate the rounding of every add/subtract
    // round-trip of every row of every call, and a row that threw would leave it
    // edited. They are rebuilt from ac_cache_.mat each call, which is a memcpy.
    std::vector<Eigen::SparseMatrix<cplx_type> > ybus_copies(nb_thread);
    std::vector<double> th_timer_modif(nb_thread, 0.);
    std::vector<int> th_nb_solved(nb_thread, 0);
    std::vector<int> th_nb_converged(nb_thread, 0);
    std::vector<double> th_timer_solver(nb_thread, 0.);
    std::vector<int> th_diverge(nb_thread, -1);
    std::vector<std::exception_ptr> th_err(nb_thread);
    // In DC a row's outage is not an edit of the Ybus copy but of the solver's own
    // reduced matrix (YbusPolicy::Contingency::remove_from_Ybus -> update_internal_Ybus),
    // which a freshly built algorithm does not have yet: editing it would read past
    // its empty bus map, and its first solve would rebuild the matrix from the
    // unedited Bbus anyway, dropping that row's outage. So a fresh DC worker solves
    // the base case first, as the member algorithm did, and its range must then not
    // ask for a full rebuild (needs_solver_init) that would undo the row's edit.
    std::vector<char> th_needs_init(nb_thread, !reuse_workers);

    auto init_thread = [&](int t){
        if(algos[t] == nullptr) algos[t] = make_thread_algo();
        controls[t] = _algo_controler;
        // before the settings below: warmup_solver resets the algorithm, which
        // clears its masking
        if(!ac_solver_used && th_needs_init[t]){
            warmup_solver(*algos[t], controls[t], Vinit_solver, max_iter, tol_);
            th_needs_init[t] = 0;
        }
        algos[t]->set_lazy_v(use_dc_lazy_v);
        algos[t]->set_start_polar_cache(INIT == BatchInitKind::FromSeed);
        // freshly spawned -- no rebuild-invalidation needed (its very first
        // build_J_sparsity() already sees this), unlike _algo in
        // _maybe_prepare_masks() which may already have sparsity built.
        if(mask_mode) algos[t]->set_may_mask_voltage_control(true);
        if(!_row_tripped_controllers_.empty()) algos[t]->set_may_trip_voltage_controllers(true);
        if(!_voltage_reach_.empty()) algos[t]->set_voltage_control_reach(_voltage_reach_);
        // the refactorize fallback the member algo got (see _maybe_prepare_masks /
        // _push_switchable_to_algo): a fresh algo starts without it
        if(mask_mode || _has_pv_switching() || _row_slack_weights_vary() || !_row_tripped_droop_lines_.empty() ||
           (ac_solver_used && _has_voltage_control_groups())) algos[t]->set_refactor_fallback(true);
        // same for the PV/PQ relabelling slots: a freshly spawned algo has no sparsity
        // yet, so telling it here is enough -- its first build_J_sparsity() already
        // accounts for them. Starts fully pinned, like _algo; each row releases what
        // it must (see _run_one_step / _run_range_masked).
        if(_has_pv_switching()){
            algos[t]->set_switchable_vm_buses(_switchable_buses_);
            algos[t]->set_pv_pinned_buses(_switchable_buses_);
        }
        ybus_copies[t] = ac_cache_.mat;
        // An algorithm running outer loops reserves its controls (the buses ReactiveLimits
        // may switch, the transformers a loop moves, ...) on its first solve, for the view
        // that solve has. The member algorithm's is the "n" solve; a fresh worker's would
        // be its first row, which leaves out what that row strands or opens -- for every
        // later row of the worker, whose results would then depend on the thread count.
        // So a fresh worker solves the base case first too, configured as the member
        // algorithm was for it (above), and its range does not rebuild after that.
        if(ac_solver_used && th_needs_init[t] && algos[t]->supports_outer_loops()){
            if(mask_mode) algos[t]->set_masked_buses(_base_masked_);
            algos[t]->set_outer_row_view(&_base_row_view_);
            warmup_solver(*algos[t], controls[t], Vinit_solver, max_iter, tol_, false);
            th_needs_init[t] = 0;
        }
    };

    auto timer_thread = CustTimer();
    // the rows are handed out one at a time from a queue all the workers share (see
    // RowSource): which worker solves which row then depends on timing, not on nb_thread
    std::atomic<size_t> next_row(static_cast<size_t>(nb_thread));
    auto rows_of = [&](int t){
        if(INIT == BatchInitKind::FromSeed) return RowSource(next_row, static_cast<size_t>(t), nb_steps);
        size_t b, e;
        split_range(nb_steps, nb_thread, t, b, e);
        return RowSource(b, e);
    };
    // one worker, whichever thread ends up running it
    auto body = [&](int t){
        RowSource rows = rows_of(t);
        // the DC warm-up solves: an exception must reach th_err, not a worker's
        // std::thread (which would terminate the process). The batch throws then; the
        // rows read back as not computed.
        try { init_thread(t); } catch(...) {
            th_err[t] = std::current_exception();
            _zero_result_rows_left(rows);
            return;
        }
        if(mask_mode){
            _maybe_run_range_masked(rows, *algos[t], controls[t], ybus_copies[t], Vinit_solver, ac_solver_used,
                                    max_iter, tol, sn_mva, th_timer_modif[t], th_nb_solved[t], th_nb_converged[t], th_timer_solver[t],
                                    th_diverge[t], th_err[t], th_needs_init[t] != 0);
        } else {
            _run_range(rows, *algos[t], controls[t], ybus_copies[t], Vinit_solver, ac_solver_used, max_iter, tol_,
                      th_nb_solved[t], th_nb_converged[t], th_timer_solver[t], th_timer_modif[t], th_diverge[t], th_err[t],
                      th_needs_init[t] != 0);
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(nb_thread - 1);
    for(int t = 1; t < nb_thread; ++t) threads.emplace_back([&body, t](){ body(t); });
    timer_thread_init = timer_thread.duration();
    body(0);
    for(auto & th : threads) th.join();

    // harvest each worker's linear-solver counters before its algorithm goes out of
    // scope: get_linear_solver_stats() reports the whole compute(), not just whichever
    // range the calling thread happened to take (see BaseBatchSolverSynch).
    _thread_solver_stats_.clear();
    _thread_solver_stats_.reserve(nb_thread);
    for(int t = 0; t < nb_thread; ++t){
        if(algos[t] != nullptr) _thread_solver_stats_.push_back(algos[t]->get_linear_solver_stats());
    }

    // A worker that threw is left wherever the exception caught it -- mid-row, with
    // its Ybus edits possibly not put back and its masking / PV pinning not restored.
    // Keeping such a worker would hand that state to the next call, so drop them all;
    // the next compute() builds fresh ones.
    for(int t = 0; t < nb_thread; ++t){
        if(th_err[t]){
            _thread_algos_.clear();
            std::rethrow_exception(th_err[t]);
        }
    }
    bool all_conv = true;
    for(int t = 0; t < nb_thread; ++t){
        _nb_solved += th_nb_solved[t];
        _nb_converged += th_nb_converged[t];
        _timer_solver += th_timer_solver[t];
        _timer_modif_Ybus += th_timer_modif[t];
        if(th_diverge[t] >= 0) all_conv = false;
    }
    if(SbusPolicy::supports_vary) _status = all_conv ? 1 : 0;
}

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
void BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::compute(
    const Eigen::Ref<const CplxVect> & Vinit, int max_iter, real_type tol)
{
    auto timer = CustTimer();
    auto timer_preproc = CustTimer();

    // perform some initial checks and reset timers
    size_t nb_total_bus = _reset_data_and_check_vinit(Vinit);
    // the rows of a previous compute() may have left a voltage-control set-point
    // override on the member algorithm (_apply_step_vc_v_set): the base-case "n" solve
    // is the grid's own
    _algo.set_voltage_control_v_set(RealVect());

    const auto & sn_mva = _grid_model.get_sn_mva();
    const bool ac_solver_used = _algo.ac_solver_used();

    // the slack pre-pass moves set-points by the slack weights and takes the units it
    // saturates out of them: a single-slack algorithm ignores both, and the physical
    // checks would read targets the solve never used. With outer loops, the
    // DistributedSlack loop shares what a row loses instead (see _prepare_slack_redistribution)
    if(_prebalance_active_power_ && !_algo.distributes_slack() && !_algo.supports_outer_loops()){
        std::ostringstream exc_;
        exc_ << algo_name() << "::compute: `prebalance_active_power` needs an algorithm with a distributed "
                "slack (a Newton-Raphson NR_*, the DC or the fast-decoupled one) or outer loops (NROuter_*): "
                "the active one, "
             << _algo.get_name() << ", puts the whole imbalance on the reference bus. Use "
                "`change_algorithm`, or turn `prebalance_active_power` off.";
        throw std::runtime_error(exc_.str());
    }

    const size_t nb_steps = _nb_steps();

    // ---- what of the three levels this call may keep ------------------------------
    // Reuse turned off: nothing kept may be believed, so start from the top every
    // time (this is what makes the switch a way of telling a suspected caching bug
    // from a real one -- see set_reuse_base_case).
    if(!_reuse_base_case_) clear_grid_results();
    // A batch of a different size has different per-row state to prepare -- the Ybus
    // edit lists, the connectivity verdicts, the per-row PV -> PQ flips are all
    // nb_steps long. L2, not L1: the grid itself did not change.
    if(nb_steps != _prepared_nb_steps_) clear_batch_inputs();
    // The results of the previous run, always: they belong to it, not to this one.
    clear_batch_outputs();
    _base_case_was_reused_ = _batch_inputs_valid_;

    _status = 0;
    _timer_modif_Ybus = 0.;
    _timer_thread_init = 0.;

    // per-row converged mask (converged_mask()): every instantiation, always on,
    // regardless of compute_limit_violations -- see BaseBatchSweep.hpp's comment
    // next to it. Rows never reached this compute() (eg a TimeSeries chain that
    // aborts, or the diverging-"n"-case early return below) stay 0.
    _converged_mask_.assign(nb_steps, 0);
    _angle_ref_bus_ = -1;
    _row_angle_ref_bus_.assign(nb_steps, -1);
    _row_solve_time_.assign(nb_steps, 0.);
    _row_nb_iter_.assign(nb_steps, 0);
    _row_errors_.assign(nb_steps, ErrorType::NoError);
    _row_active_power_balancing_.assign(nb_steps, std::numeric_limits<real_type>::quiet_NaN());
    _row_active_power_mismatch_.assign(nb_steps, std::numeric_limits<real_type>::quiet_NaN());
    _row_lin_stats_.assign(nb_steps, LinearSolverStats());
    _row_J_dim_.assign(nb_steps, 0);
    _row_J_nnz_.assign(nb_steps, 0);
    if(_algo.supports_outer_loops()){
        _outer_results_.assign(nb_steps, OuterRowResult());
        _row_trafo_blocks_.assign(nb_steps, std::vector<std::pair<int, std::array<cplx_type, 4> > >());
    } else {
        _outer_results_.clear();
        _row_trafo_blocks_.clear();
    }
    _gen_results_ = _compute_gen_results_ ?
        RealMat::Zero(static_cast<Eigen::Index>(nb_steps), 2 * static_cast<Eigen::Index>(_grid_model.get_generators().nb())) :
        RealMat();

    // limit-violation bookkeeping (ContingencyAnalysis only; no-op elsewhere)
    _refresh_defaults_vect_cache();
    if(_compute_limit_violations_){
        _converged.assign(nb_steps, 0);
        _violations.assign(nb_steps, std::vector<LimitViolation>());
        _converged_n_ = false;
        _violations_n_.clear();
    }

    // physical-limit checks (every instantiation): the capability check and this call's
    // buffers now, the per-row routing once the labelling is settled (see
    // _build_physical_plans below)
    _prepare_physical_check(nb_steps, ac_solver_used);

    // ---- L1: what is read off the grid (Ybus / Bbus, the injections, the bus
    // labelling, the pv/pq split, the slack) ----------------------------------------
    // Keeping it does not mean keeping the STARTING VOLTAGE: a call is free to start
    // anywhere, so V is mapped onto the kept labelling every time -- microseconds
    // against the tens of milliseconds the cache saves, see _vinit_on_grid_cache.
    CplxVect Vinit_solver;
    if(_grid_cache_valid_){
        Vinit_solver = _vinit_on_grid_cache(Vinit);
    } else {
        // the topological actions' buses join the labelling, their entries the pattern
        // (a no-op without actions -- see _maybe_topo_union)
        _maybe_topo_union();
        Vinit_solver = prepare_solver_input_base(Vinit, ac_solver_used,
                                                 _topo_used_buses_me_.empty() ? nullptr : &_topo_used_buses_me_);
        _maybe_finalize_extra_buses();
        _maybe_reserve_union_pattern(ac_solver_used);
    }
    _maybe_seed_extra_buses(Vinit_solver);
    _refresh_base_no_unit();
    // LSGrid::set_uniform_voltage_start: what the "n" solve and the rows seeded from
    // Vinit start from, withdrawn when this call returns, however it does -- nothing
    // solved on this batch's grid afterwards started from this Vinit
    _publish_uniform_start(Vinit, ac_solver_used);
    struct UniformStartWithdrawal {
        LSGrid & grid;
        ~UniformStartWithdrawal() { grid.set_ac_uniform_start_vm(RealVect()); }
    } uniform_start_withdrawal{_grid_model};

    // ---- L2: what is built for THIS batch from that grid ---------------------------
    if(!_batch_inputs_valid_){
        // A fresh solver for this batch -- reset HERE, before the hooks below configure
        // it, not in _finish_preprocessing after them: a reset clears the PV pinning
        // _maybe_prepare_gen_contingency hands it, and the "n" solve has to run pinned
        // (every switchable bus is PV in the base case). It used to run unpinned, its
        // switchable buses solved as PQ, the per-row pinning hiding it from the rows.
        _algo.reset();

        // the topological actions, resolved into what every hook below reads (a
        // no-op where none is registered -- ScenarioSweep only)
        _undo_projected_trips();
        _maybe_resolve_topology(nb_steps);
        // what the switches disconnect besides what the rows trip, as in a one-off solve
        _prepare_projected_trips(nb_steps);
        // the per-row Ybus edit lists (a no-op where Ybus does not vary)
        _prepare_ybus_varying(ac_solver_used, static_cast<Eigen::Index>(nb_steps));
        _refresh_defaults_vect_cache();
        // the rows the checks below find the batch does not support: none yet
        _reset_batch_unsupported_rows(nb_steps);
        // ... and settle, once, which contingencies split the grid and what they strand
        // (a no-op where Ybus does not vary). Only where someone reads the answer: an AC
        // row skips a contingency that splits the grid, and the masked mode strands the
        // smaller side; a plain DC row leaves the split to the solver and never asks.
        if(ac_solver_used || _mask_mode()) _prepare_connectivity();

        // "handle disconnected grid" mode pre-pass (ContingencyAnalysis AND
        // ScenarioSweep; no-op elsewhere -- and _handle_disconnected_grid can never be
        // true elsewhere, since no setter exists to set it there)
        _maybe_prepare_masks();
        // ... whose reference may be a bus the layout does not hold as a slack bus: the layout
        // is rebuilt around it, nothing of the above depending on the reference
        _maybe_adopt_batch_reference(Vinit, ac_solver_used, Vinit_solver);

        // the rows that leave what a unit regulates without a bus: its control is suspended (one
        // that moves it is refused)
        _prepare_regulated_elements(nb_steps);
        // a regulating shunt a row trips is not supported under the outer loops: that row
        // is left out of the batch (after the two above, which say which rows are skipped anyway)
        _check_shunt_trips(nb_steps);
        // ... nor a transformer a row gives parameters of its own while a loop moves its taps
        _check_trafo_param_rows(nb_steps);
        // the storage units the contingencies trip (ContingencyAnalysis)
        _prepare_storage_trips(nb_steps);
        _check_svc_trips(nb_steps);
        _check_hvdc_trips(nb_steps);
        // a row that changes how a voltage-control group shares its reactive power
        _check_group_shares(nb_steps);

        // generator contingencies (ScenarioSweep and ContingencyAnalysis; no-op
        // elsewhere). Must run after
        // prepare_solver_input_base (it reads the solver labelling) and BEFORE
        // _finish_preprocessing, whose "n" solve builds the Jacobian sparsity this has to
        // enlarge. See _maybe_prepare_gen_contingency.
        _maybe_prepare_gen_contingency(nb_steps);
        // a row that lets a bus go, whose voltage a tap changer or a shunt would then regulate
        _check_hidden_controls(nb_steps);
    }

    // the injections, on the other hand, are exactly what a second compute() came to
    // change: always rebuilt (a no-op where Sbus does not vary)
    _prepare_sbus_varying(ac_solver_used, static_cast<Eigen::Index>(nb_steps));
    // ... and with the load / static generator masks, the units of the slack each row trips
    _prepare_slack_load_sgen_trips(nb_steps);
    // ... and with them the buses several generators regulate at once, which is what a
    // per-row gen_v has to agree on (see _row_gen_v_conflicts)
    _prepare_gen_v_constraints();
    // ... and the voltage-control groups a per-row gen_v sets the v_set of
    _prepare_gen_v_vc();
    _set_moved_v_set();
    // ... and, where asked, the OLF-style redistribution of what each row loses (it
    // reads the per-row injections above, the masks and the generator contingencies:
    // after all of them, before the "n" solve it leaves untouched)
    // the slack weights rows give units of their own: checked against the layout, the
    // rows' actions and contingencies above, and the slack options
    _check_slack_weight_rows(nb_steps);
    _prepare_slack_redistribution(nb_steps);
    // A row whose slack weights differ from the base case's (a participant it disconnects,
    // one its pre-pass saturates) zeroes a value of the Jacobian's slack column that the
    // "n" factorization had non-zero, and KLU's refactorization keeps that pivot order:
    // let it fall back to a numeric factorize there, as for masking / PV pinning. A
    // bool store; the fallback only runs on a failure.
    if(_row_slack_weights_vary()) _algo.set_refactor_fallback(true);
    // ... as does a row taking the slopes of a line in AC emulation out
    if(!_row_tripped_droop_lines_.empty()) _algo.set_refactor_fallback(true);

    // DC theta-only fast path (see BaseAlgo::set_lazy_v): every DC compute() except
    // the "handle disconnected grid" masked one (which stays on the always-eager
    // legacy path -- see _run_range_masked). _sbus_gen_v() is the generic,
    // SbusPolicy-agnostic copy of sbus_policy_.gen_v (BaseBatchSolverSynch's
    // magnitude-reconstruction helpers do not need to know about SbusPolicy at all).
    const bool use_dc_lazy_v = !ac_solver_used && !_mask_mode();
    if(use_dc_lazy_v) _dc_gen_v_ = _sbus_gen_v();
    _prepare_dc_row_vm_reset(Vinit, ac_solver_used, nb_steps);

    // the "n" solve (L2 as well: it is what builds the ledger, the sparsity and the
    // factorization every row refactorizes into), plus this call's result buffers
    _base_row_view_.masked = _base_masked_.empty() ? nullptr : &_base_masked_;
    // (whatever the last row of a previous compute() tripped is not the "n" case's)
    _algo.set_tripped_voltage_controllers(std::vector<int>());
    if(!_voltage_reach_.empty()) _algo.set_row_voltage_control(VoltageControlRow());
    _algo.set_tripped_hvdc_lines(std::vector<int>());
    bool n_powerflow_has_conv = _finish_preprocessing(
        nb_steps, nb_total_bus, Vinit_solver, max_iter, tol, timer_preproc, use_dc_lazy_v
    );
    // the result matrix is sized, not zeroed: its rows zero themselves once handed out
    // (_compute_threaded). Until then, a throw must leave it reading zeros, not the memory
    // it was sized on. A base case that did not converge has zeroed it already.
    ResultMatrixGuard result_guard(*this);
    if(!n_powerflow_has_conv) result_guard.release();
    // the rows' own seeds on this labelling (set_row_seeds; nothing without), filled with the
    // batch's seed where they give no value: after the "n" solve, which init_from_n_powerflow
    // makes that seed
    _prepare_row_seeds(Vinit_solver);
    // a remote regulator / SVC border zeroes diagonal pivots a row's Ybus edit can hit
    // (see _has_voltage_control_groups); the plan exists once the "n" solve has run
    if(ac_solver_used && _has_voltage_control_groups()) _algo.set_refactor_fallback(true);

    if(!n_powerflow_has_conv){
        // a diverging base case: a Vary-carrying instantiation (TimeSeries /
        // InjectionSweep / ScenarioSweep) reports it via the aggregate status --
        // _status is set to 0 and compute() returns normally, so get_status() (and
        // the legacy compute_Vs wrapper, which just forwards it) reads 0, not the
        // pre-refactor BaseInjectionSweep::compute_Vs's historical -1 (every existing
        // caller only ever tests `!= 1`, so this is a difference in the exact value,
        // not in whether the failure is reported). ContingencyAnalysis instead
        // throws: every contingency is solved relative to this base case, so a
        // diverging one makes the whole analysis meaningless. Both branches below are
        // plain, generic code (no Y/S-specific member access), so this runtime `if`
        // on a compile-time constant is safe to compile for every instantiation.
        if(SbusPolicy::supports_vary){
            _status = 0;
            // With compute_limit_violations set, a diverging "n" powerflow must NOT
            // leave get_violations()/get_violations_n() looking like empty lists --
            // that reads as "converged, nothing found" (ScenarioSweep has no
            // converged()/converged_n() escape hatch; a violation list is meant to
            // fully encode row status by itself, see BaseBatchSweep.hpp's note next
            // to get_compute_limit_violations()). Stamp the same GRID sentinel
            // _store_row_status() already uses for a row that did not converge.
            // The sentinel names the cause, as a row's does (see _append_row_failure).
            if(_compute_limit_violations_){
                const OuterLoopStats n_stats = _algo.get_outer_loop_stats();
                batch_sweep_detail::append_solver_failure_violations(
                    _algo.get_error(), &n_stats.unrealistic_voltages, _grid_model.get_bus_vn_kv(),
                    _grid_model.get_substations(), _violations_n_);
                for(auto & row : _violations) row.insert(row.end(), _violations_n_.begin(), _violations_n_.end());
            }
            _results_stale_ = false;
            _timer_total = timer.duration();
            return;
        }
        std::ostringstream exc_;
        exc_ << algo_name() << "::compute: the pre-contingency (\"n\", no disconnection) "
                "powerflow did not converge (error: " << _algo.get_error() << "). No contingency "
                "can be simulated from a non-converged base case; check the input `Vinit` / "
                "`tol` / `max_iter`, or the grid state itself.";
        throw std::runtime_error(exc_.str());
    }

    // pre-contingency ("n") case violations (ContingencyAnalysis only; no-op
    // elsewhere). Read off the kept base case and not off the algorithm: when the base
    // case is reused, the algorithm holds the last row of the previous call.
    _record_n_case_violations(_base_case_v_solver_);

    // the physical-limit routing, and the base case's own report -- read off the "n"
    // solve the member algorithm has just run, before any row touches it
    _build_physical_plans();
    // ... and only where the "n" solve actually ran this call (see _record_n_case_physical)
    if(!_base_case_was_reused_) _record_n_case_physical();

    // Reverse-mode differentiation: size the Jacobian store ONCE, here. Everything it
    // needs is known by now and none of it changes afterwards -- the number of rows is
    // locked, and the "n" solve above has built the ledger, so the Jacobian's dimension
    // and nonzero count are final (every row shares that pattern, which is the premise
    // of the whole batch). The row loop below then only ever memcpy's into rows of a
    // buffer that is never resized, from whichever thread owns them.
    _adjoint_.clear();
    _adjoint_row_ok_.clear();
    _adjoint_info_.clear();
    if(_keep_jacobian_){
        if(!ac_solver_used || !_algo.supports_jacobian()){
            std::ostringstream exc_;
            exc_ << algo_name() << "::compute: `keep_jacobian` needs an AC Newton-Raphson "
                    "algorithm -- it is the Jacobian of the augmented Newton-Raphson system "
                    "that the adjoint solves against, and no other algorithm builds one. "
                    "Pick one of the NR_* algorithms (change_algorithm), or turn "
                    "`keep_jacobian` off.";
            throw std::runtime_error(exc_.str());
        }
        _adjoint_.allocate(static_cast<Eigen::Index>(nb_steps), _algo.get_J());
        // with outer loops, a row's Jacobian is that of its last Newton solve, on the
        // system the loops left (a bus switched PQ, a unit held at a limit, a tap moved):
        // what the algorithm says of that system is kept next to it
        _adjoint_gen_v_ = _gen_v_layout();
        _adjoint_info_.assign(nb_steps, AdjointSolveInfo());
    }

    // L2 is built and this batch converged on it (L1 was raised by
    // prepare_solver_input_base): a later compute() that changes nothing above it may
    // keep both. Raised HERE, past every throw above -- a batch that never got as far
    // as a usable base case must not claim one.
    _batch_inputs_valid_ = true;
    _prepared_nb_steps_ = nb_steps;

    // the reference every row the batch solves measures its angles from; the rows a previous
    // compute() handed to the fallback for stranding it are plain skipped rows again
    _angle_ref_bus_ = _batch_angle_ref_bus();
    _reset_ref_row_reasons();
    // compute the powerflows, possibly split across several threads
    // the contingency rows the strategies resume from keep their loops' state (ContingencyAnalysis)
    _prepare_strategies(nb_steps);
    result_guard.release();
    _compute_threaded(nb_steps, Vinit_solver, ac_solver_used, max_iter, tol, sn_mva, _timer_thread_init);
    _record_rows_angle_ref_bus();
    // ... and, where asked, the rows the batch does not support -- and the ones that strand its
    // reference slack -- one at a time (ContingencyAnalysis)
    _maybe_solve_batch_unsupported_rows(Vinit, Vinit_solver, max_iter, tol);

    // each row's outcome next to what its loops did, once every worker is done
    for(size_t i = 0; i < _outer_results_.size() && i < _converged_mask_.size(); ++i){
        _outer_results_[i].converged = _converged_mask_[i] != 0;
    }
    // ... and the remedial actions after their contingencies (ContingencyAnalysis, add_strategy)
    _maybe_run_strategies(Vinit, max_iter, tol);

    _results_stale_ = false;
    _timer_total = timer.duration();
}

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
BatchAdjoint::RealMatRM BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::gen_v_indirect_grad(
    const Eigen::Ref<const BatchAdjoint::RealMatRM> & lambda) const
{
    const Eigen::Index nb_gen = static_cast<Eigen::Index>(_grid_model.get_generators_as_data().nb());
    const Eigen::Index nb_rows = _nb_result_rows();
    BatchAdjoint::RealMatRM res = BatchAdjoint::RealMatRM::Zero(nb_rows, nb_gen);
    if(nb_rows == 0 || nb_gen == 0) return res;

    if(!_algo.ac_solver_used()){
        std::ostringstream exc_;
        exc_ << algo_name() << "::gen_v_indirect_grad: the gen_v gradient is an AC quantity -- "
                "it is the sensitivity of the reactive balance to a voltage setpoint, and a DC "
                "powerflow has neither. The current algorithm is a DC one.";
        throw std::runtime_error(exc_.str());
    }
    if(lambda.rows() != nb_rows){
        std::ostringstream exc_;
        exc_ << algo_name() << "::gen_v_indirect_grad: got " << lambda.rows() << " rows of lambda "
                "for a batch of " << nb_rows << ". Pass what solve_JT() returned for this batch.";
        throw std::runtime_error(exc_.str());
    }
    if(lambda.cols() < dim_J()){
        std::ostringstream exc_;
        exc_ << algo_name() << "::gen_v_indirect_grad: lambda has " << lambda.cols() << " columns, the "
                "Jacobian " << dim_J() << ". Pass what solve_JT() returned for this batch.";
        throw std::runtime_error(exc_.str());
    }

    const IntVect vm_col = _algo.get_vm_to_J_col_python();
    const IntVect v_row = _algo.get_group_v_row();
    for(Eigen::Index i = 0; i < nb_rows; ++i){
        // a row the forward did not keep (it did not converge) has no gradient
        if(!_adjoint_.has_row(i) || static_cast<size_t>(i) >= _adjoint_info_.size()) continue;
        power_flow_adjoint::gen_v_indirect(_adjoint_gen_v_, _adjoint_info_[static_cast<size_t>(i)], vm_col, v_row,
                                           lambda.row(i).data(), res.row(i).data());
    }
    return res;
}

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
BatchAdjoint::RealMatRM BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::gen_p_indirect_grad(
    const Eigen::Ref<const BatchAdjoint::RealMatRM> & lambda) const
{
    const Eigen::Index nb_gen = static_cast<Eigen::Index>(_grid_model.get_generators_as_data().nb());
    const Eigen::Index nb_rows = _nb_result_rows();
    BatchAdjoint::RealMatRM res = BatchAdjoint::RealMatRM::Zero(nb_rows, nb_gen);
    if(nb_rows == 0 || nb_gen == 0) return res;
    if(lambda.rows() != nb_rows || lambda.cols() < dim_J()){
        std::ostringstream exc_;
        exc_ << algo_name() << "::gen_p_indirect_grad: got lambda of shape (" << lambda.rows() << ", "
             << lambda.cols() << ") for a batch of " << nb_rows << " rows and a Jacobian of dimension "
             << dim_J() << ". Pass what solve_JT() returned for this batch.";
        throw std::runtime_error(exc_.str());
    }
    for(Eigen::Index i = 0; i < nb_rows; ++i){
        if(!_adjoint_.has_row(i) || static_cast<size_t>(i) >= _adjoint_info_.size()) continue;
        power_flow_adjoint::gen_p_indirect(_adjoint_info_[static_cast<size_t>(i)], lambda.row(i).data(),
                                           res.row(i).data(), nb_gen);
    }
    return res;
}

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
BatchAdjoint::RealMatRM BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::_p_terms_indirect_grad(
    const Eigen::Ref<const BatchAdjoint::RealMatRM> & lambda, bool load, const char * fun_name) const
{
    const Eigen::Index nb_el = static_cast<Eigen::Index>(load ? _grid_model.get_loads().nb()
                                                              : _grid_model.get_static_generators().nb());
    const Eigen::Index nb_rows = _nb_result_rows();
    BatchAdjoint::RealMatRM res = BatchAdjoint::RealMatRM::Zero(nb_rows, nb_el);
    if(nb_rows == 0 || nb_el == 0) return res;
    if(lambda.rows() != nb_rows || lambda.cols() < dim_J()){
        std::ostringstream exc_;
        exc_ << algo_name() << "::" << fun_name << ": got lambda of shape (" << lambda.rows() << ", "
             << lambda.cols() << ") for a batch of " << nb_rows << " rows and a Jacobian of dimension "
             << dim_J() << ". Pass what solve_JT() returned for this batch.";
        throw std::runtime_error(exc_.str());
    }
    for(Eigen::Index i = 0; i < nb_rows; ++i){
        if(!_adjoint_.has_row(i) || static_cast<size_t>(i) >= _adjoint_info_.size()) continue;
        const AdjointSolveInfo & info = _adjoint_info_[static_cast<size_t>(i)];
        power_flow_adjoint::p_terms_indirect(load ? info.load_p_terms : info.sgen_p_terms, lambda.row(i).data(),
                                             res.row(i).data(), nb_el);
    }
    return res;
}

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
BatchAdjoint::RealMatRM BaseBatchSweep<YbusPolicy, SbusPolicy, INIT>::get_gen_v_share_rows() const
{
    const Eigen::Index nb_gen = static_cast<Eigen::Index>(_grid_model.get_generators_as_data().nb());
    const Eigen::Index nb_rows = _nb_result_rows();
    BatchAdjoint::RealMatRM res = BatchAdjoint::RealMatRM::Zero(nb_rows, nb_gen);
    if(!_adjoint_.is_allocated()){
        std::ostringstream exc_;
        exc_ << algo_name() << "::get_gen_v_share_rows: no Jacobian was kept for this batch. Set "
                "`keep_jacobian` to True BEFORE calling compute().";
        throw std::runtime_error(exc_.str());
    }
    const IntVect vm_col = _algo.get_vm_to_J_col_python();
    for(Eigen::Index i = 0; i < nb_rows; ++i){
        if(!_adjoint_.has_row(i) || static_cast<size_t>(i) >= _adjoint_info_.size()) continue;
        for(Eigen::Index g = 0; g < nb_gen; ++g){
            res(i, g) = power_flow_adjoint::share_in_solve(_adjoint_gen_v_, _adjoint_info_[static_cast<size_t>(i)], vm_col, g);
        }
    }
    return res;
}

// Compile all 4 instantiations once, here, into the core library: every other
// translation unit picks them up through the `extern template` declarations at the
// bottom of BaseBatchSweep.hpp instead of instantiating the template again. This
// only instantiates the class's NON-template members (compute/_run_range/
// _run_one_step) plus, transitively, whichever member templates those bodies
// themselves call (eg _compute_threaded, _prepare_ybus_varying, ...) -- exactly the
// mechanism that makes SFINAE-gating the *other*, Python-bound member templates
// necessary to define inline in BaseBatchSweep.hpp instead (see the class-level
// comment there).
template class LS2G_API BaseBatchSweep<YbusPolicy::NOOP, SbusPolicy::Vary, BatchInitKind::FromPreviousStep>;  // TimeSeries
template class LS2G_API BaseBatchSweep<YbusPolicy::NOOP, SbusPolicy::Vary, BatchInitKind::FromSeed>;          // InjectionSweep
template class LS2G_API BaseBatchSweep<YbusPolicy::Contingency, SbusPolicy::NOOP, BatchInitKind::FromSeed>;   // ContingencyAnalysis
template class LS2G_API BaseBatchSweep<YbusPolicy::Contingency, SbusPolicy::Vary, BatchInitKind::FromSeed>;   // ScenarioSweep

} // namespace ls2g
