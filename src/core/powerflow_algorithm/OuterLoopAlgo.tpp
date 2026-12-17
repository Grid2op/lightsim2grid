// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

template<class Inner>
bool OuterLoopAlgo<Inner>::compute_pf(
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
    // the solve this one resumes from: a row's (a batch's "n" solve, a point given to
    // LSGrid::set_outer_resume_point), or this algorithm's own last one -- whose end state is
    // read now, before this solve resets the controls and the injections that hold it
    const OuterResumePoint * from = (row_ != nullptr && row_->resume) ? row_->resume_from : nullptr;
    if (from != nullptr) _check_loop_names(*from);
    const bool resume_own = from == nullptr && has_carry_ &&
                            (row_ != nullptr ? row_->resume : params_.resume_outer_state);
    if (resume_own) get_outer_end_state(own_state_);
    const OuterEndState * resumed = from != nullptr ? &from->state : (resume_own ? &own_state_ : nullptr);

    // what changed since the last solve is told to this object (LSGrid, the batches)
    inner_.algo().tell_solver_control(_solver_control);
    if (!inner_.begin()) {
        err_ = inner_.algo().get_error();
        return false;
    }
    // From here on this solve resets what the end state is read off (the loops' statuses, the
    // moved targets, the controls, V): one that does not reach its end -- a setup failure, an
    // exception -- leaves nothing to resume from. A converged one says so again at its end.
    has_carry_ = false;

    reset_timer();
    err_ = ErrorType::NoError;
    auto timer = CustTimer();
    stats_.clear();
    total_nr_iterations_ = 0;
    unrealistic_ = false;
    solve_cache_.reset();  // a new solve: a new view (the row, its grid)
    in_last_solve_.assign(loops_.size(), 0);
    for (auto & ids : newton_unshared_) ids.clear();

    // the loops edit these, never the grid's
    Sbus_init_ = Sbus;
    Sbus_target_ = Sbus;
    Sbus_ = Sbus;

    // ... and Ybus, whose values the phase shifters patch (see BranchControl)
    _copy_ybus(Ybus);

    // a row resuming from another solve (a batch's "n" one) starts from that solve's voltages
    if (from != nullptr) {
        V_ = from->V;
        Va_ = from->Va;
        Vm_ = from->Vm;
    }

    // OpenLoadFlow's Newton has one slack bus, the reference (slack_ids(0)): sharing the
    // imbalance is the DistributedSlack loop's job. Any other slack bus of the grid keeps
    // its P equation, as a PV bus -- Base gives it a Vm unknown and a Q equation as well
    // when the voltage-control plan has it PQ (pq_slack_buses). Left as slack buses, they
    // would take whatever P closes the balance, and a target the loop moves onto one of
    // their units would change nothing. NRSing_*'s default layout does the same (Base, "the
    // reference alone is a fixed phasor"); handing the Newton the reference alone keeps the
    // fixed-phasor opt-in (LSGrid::set_fixed_phasor_slack), NRSing_*'s only, out of the loops.
    slack_ref_ = slack_ids.head(std::min<Eigen::Index>(slack_ids.size(), 1));
    const Eigen::Index nb_other_slack = slack_ids.size() - slack_ref_.size();
    pv_with_slack_.resize(pv.size() + nb_other_slack);
    pv_with_slack_.head(pv.size()) = pv;
    pv_with_slack_.tail(nb_other_slack) = slack_ids.tail(nb_other_slack);

    // a controlled transformer the solve does not have (a batch row's contingency, or one the
    // grid opened since the controls were built) holds nothing in Ybus: it is out of the solve
    // from setup on, so nothing of it is patched, a tap carried from another solve included
    if (lsgrid_ptr_ != nullptr) {
        const LSGrid * grid = lsgrid_ptr_;
        const OuterRowView * row = row_;
        inner_.set_in_solve([grid, row](int trafo, int b1, int b2) {
            const OuterGridView view(*grid, row);
            int bus1 = -1, bus2 = -1;
            return view.trafo_closed(trafo, bus1, bus2) && bus1 == b1 && bus2 == b2;
        });
    }
    bool need_init = false;
    const bool setup_ok = inner_.setup(Ybus_, V, Sbus_, slack_ref_, slack_weights, pv_with_slack_, pq, need_init,
                                       [this](){ _declare(); });
    inner_.set_in_solve(nullptr);  // it reads the row, which is the caller's for this solve only
    if (!setup_ok) {
        err_ = inner_.algo().get_error();
        timer_total_nr_ += timer.duration();
        return false;
    }

    slack_bus_ = slack_ids.size() > 0 ? slack_ids(0) : -1;
    injections_.Sbus = &Sbus_;
    injections_.Sbus_init = &Sbus_init_;
    injections_.Sbus_target = &Sbus_target_;
    injections_.gen_target_p.clear();
    injections_.storage_target_p.clear();
    injections_.load_target_p.clear();
    injections_.sgen_target_p.clear();
    injections_.unsolved_q_mvar = 0.;
    inner_.controls().reset_states();
    // a resumed solve (a time series' next step, a batch row from its "n" solve) starts from
    // where that solve left the elements its loops act on; any other from the grid
    const bool resume = resumed != nullptr;
    // the voltages of the solve resumed from, on this solve's buses: the same labelling for
    // a batch row, not for a whole grid whose topology changed since that solve
    if (resume) _relabel_voltages(from != nullptr ? from->bus_grid : last_bus_grid_, V);
    // the targets its loops moved: a point's only, a solve resuming its own last one shares
    // the slack again from the units' own targets (see LSGrid::set_resume_outer_state)
    if (from != nullptr) _take_targets(*from);
    if (resume) _apply_positions(*resumed);

    // OpenLoadFlow's isNeeded filter, then initialize, both before the first solve
    std::vector<BaseOuterLoop *> active;
    {
        OuterContext ctx = _context();
        ctx.resume = resume;
        ctx.resumed = resumed;
        if (!resume) {
            ctx.V = nullptr;  // nothing solved yet (resuming: the previous solve's)
            ctx.Va = nullptr;
            ctx.Vm = nullptr;
        }
        for (std::size_t k = 0; k < loops_.size(); ++k) {
            if (!loops_[k]->is_needed(ctx)) continue;
            active.push_back(loops_[k].get());
            in_last_solve_[k] = 1;
        }
        for (BaseOuterLoop * loop : active) {
            const std::size_t first_decision = stats_.decisions.size();
            loop->initialize(ctx);
            // what a loop decides before the first solve (DistributedSlack's SHARE_LOST_P)
            for (std::size_t d = first_decision; d < stats_.decisions.size(); ++d) stats_.decisions[d].loop = loop->name();
        }
    }
    for (BaseOuterLoop * loop : active) stats_.loop_iterations.emplace_back(loop->name(), 0);

    // robust mode: the unrealistic-voltage check waits for the last loop able to fix it
    int last_fixing = -1;
    if (params_.voltage_remote_control_robust_mode) {
        for (std::size_t i = 0; i < active.size(); ++i) {
            if (active[i]->can_fix_unrealistic_state()) last_fixing = static_cast<int>(i);
        }
    }
    bool check_unrealistic = last_fixing < 0;

    bool solver_ok = _solve(max_iter, tol, need_init, check_unrealistic);

    // A change that a re-solve meets with no Newton step at all left every bus within
    // tolerance: V did not move, and the change still sits in the residuals of the buses it
    // touched (a move spread so thinly that no bus exceeds the tolerance). Checked again on
    // that state, the loop that made it would read what made it act as if nothing had been
    // done, and act again -- DistributedSlack moving its units a second time for the same
    // mismatch. Its change is done: that loop is not checked again until a solve moves V.
    // A loop working in steps says CHECK_AGAIN instead (PhaseControl's first check, which
    // only asks for its next one): it is checked again after the re-solve, whatever it took.
    // `v_version` counts the solves that moved V, `done_at[i]` is the version on which loop
    // i's change was done (-1: none).
    int v_version = 0;
    std::vector<int> done_at(active.size(), -1);

    OuterLoopStatus last_status = OuterLoopStatus::STABLE;
    std::string last_name;
    const BaseOuterLoop * last_unstable = nullptr;
    if (solver_ok) {
        int old_total;
        do {
            check_unrealistic = last_fixing < 0;
            old_total = total_nr_iterations_;
            ++stats_.nb_passes;
            for (std::size_t i = 0; i < active.size(); ++i) {
                BaseOuterLoop * loop = active[i];
                if (loop == last_unstable || !solver_ok || last_status == OuterLoopStatus::FAILED ||
                    stats_.nb_outer_iterations >= params_.max_outer_iterations) {
                    break;
                }
                // runOuterLoop: re-solve until this loop is stable
                OuterLoopStatus status = OuterLoopStatus::STABLE;
                if (done_at[i] != v_version) do {
                    OuterContext ctx = _context();
                    ctx.iteration = stats_.loop_iterations[i].second;
                    const std::size_t first_decision = stats_.decisions.size();
                    status = loop->check(ctx);
                    const bool changed = status == OuterLoopStatus::UNSTABLE;
                    for (std::size_t d = first_decision; d < stats_.decisions.size(); ++d) {
                        stats_.decisions[d].loop = loop->name();
                        stats_.decisions[d].outer_iteration = stats_.nb_outer_iterations;
                    }
                    last_status = status;
                    last_name = loop->name();
                    if (changed || status == OuterLoopStatus::CHECK_AGAIN) {
                        last_unstable = loop;
                        solver_ok = _solve(max_iter, tol, need_init, check_unrealistic);
                        ++stats_.nb_outer_iterations;
                        ++stats_.loop_iterations[i].second;
                        if (nr_iter_ > 0) {
                            ++v_version;
                        } else if (solver_ok && changed) {
                            done_at[i] = v_version;
                            status = OuterLoopStatus::STABLE;
                            last_status = status;
                            OuterContext done_ctx = _context();
                            done_ctx.record("SETTLED", true, ViolationElementType::GRID, -1,
                                            LimitViolationType::NOT_SIMULATED, 0., 0.);
                            stats_.decisions.back().loop = loop->name();
                            stats_.decisions.back().outer_iteration = stats_.nb_outer_iterations;
                        }
                    }
                } while ((status == OuterLoopStatus::UNSTABLE || status == OuterLoopStatus::CHECK_AGAIN) && solver_ok &&
                         stats_.nb_outer_iterations < params_.max_outer_iterations);

                if (!check_unrealistic && static_cast<int>(i) == last_fixing && solver_ok &&
                    lsgrid_ptr_ != nullptr) {
                    // the deferred check, once the last loop able to fix it is done
                    if (is_state_unrealistic(*lsgrid_ptr_, V_, inner_.vm_unknown(), params_)) {
                        unrealistic_ = true;
                        solver_ok = false;
                        find_unrealistic_voltages(*lsgrid_ptr_, V_, inner_.vm_unknown(), params_,
                                                  stats_.unrealistic_voltages);
                    }
                }
                if (static_cast<int>(i) == last_fixing) check_unrealistic = true;
            }
        } while (total_nr_iterations_ > old_total && solver_ok &&
                 last_status != OuterLoopStatus::FAILED &&
                 stats_.nb_outer_iterations < params_.max_outer_iterations);
    }

    {
        OuterContext ctx = _context();
        for (auto it = active.rbegin(); it != active.rend(); ++it) (*it)->cleanup(ctx);
    }

    if (last_status == OuterLoopStatus::FAILED) {
        stats_.status = OuterLoopStatus::FAILED;
        stats_.failed_loop = last_name;
    } else {
        stats_.status = stats_.nb_outer_iterations < params_.max_outer_iterations
                        ? OuterLoopStatus::STABLE : OuterLoopStatus::UNSTABLE;
    }
    stats_.unrealistic_state = unrealistic_;

    bool res = solver_ok && stats_.status == OuterLoopStatus::STABLE;
    _record_newton_unshared();
    // what the next solve may resume from: the end state is read off the loops and the
    // controls when it is needed, what depends on the row now (it is the caller's for this
    // solve only)
    has_carry_ = res;
    if (res) {
        last_bus_grid_.clear();
        for (auto & inputs : last_input_p_) inputs.clear();
        if (lsgrid_ptr_ != nullptr) {
            const OuterGridView view(*lsgrid_ptr_, row_);
            const GlobalBusIdVect & to_me = view.id_solver_to_me();
            last_bus_grid_.reserve(to_me.size());
            for (std::size_t b = 0; b < to_me.size(); ++b) last_bus_grid_.push_back(to_me[b].cast_int());
            // the input of each unit a loop moved
            const real_type nan = std::numeric_limits<real_type>::quiet_NaN();
            for (const slack_redistribution::UnitKind kind : slack_redistribution::all_unit_kinds) {
                const std::vector<real_type> & moved = injections_.unit_target_p(kind);
                std::vector<real_type> & inputs = last_input_p_[static_cast<int>(kind)];
                inputs.assign(moved.size(), nan);
                for (std::size_t k = 0; k < moved.size(); ++k) {
                    if (!std::isnan(moved[k])) inputs[k] = view.unit_target_p(kind, static_cast<int>(k));
                }
            }
        }
    }
    if (solver_ok) {
        if (stats_.status == OuterLoopStatus::FAILED) err_ = ErrorType::OuterLoopFailed;
        else if (stats_.status == OuterLoopStatus::UNSTABLE) err_ = ErrorType::TooManyIterations;
    } else if (unrealistic_) {
        err_ = ErrorType::UnrealisticState;
    }
    // the inner algorithm's timers, accumulated over every solve
    std::tie(timer_Fx_, timer_solve_, timer_check_, std::ignore) = inner_.algo().get_timers();
    timer_total_nr_ += timer.duration();
    return res;
}

template<class Inner>
bool OuterLoopAlgo<Inner>::_solve(int max_iter, real_type tol, bool & need_init, bool check_unrealistic)
{
    inner_.apply_controls();
    bool converged = inner_.newton(max_iter, tol, need_init);
    // the first iteration analyzed (or tried to): every later solve only refactorizes. A
    // solve that converged in zero iterations factorized nothing, so it does not count.
    nr_iter_ = inner_.algo().get_nb_iter();
    if (nr_iter_ > 0) need_init = false;
    inner_.finalize();
    // the results, here: what LSGrid and the loops read
    V_ = inner_.algo().get_V();
    Va_ = inner_.algo().get_Va();
    Vm_ = inner_.algo().get_Vm();
    mis_bus_ = inner_.algo().get_bus_mismatch();
    err_ = inner_.algo().get_error();
    _fold_slack_share();
    // the residual is published against the units' targets: the reactive power a loop froze
    // into the algorithm's (a bus held at a limit) is its units' output, which the results
    // and the physical checks read off this residual. Overwritten by the next solve's copy.
    // The active part is not touched: the targets a loop moved are published as such
    // (get_outer_end_state).
    if (mis_bus_.size() == Sbus_.size() && Sbus_target_.size() == Sbus_.size()) {
        for (Eigen::Index b = 0; b < Sbus_.size(); ++b) {
            const real_type dq = std::imag(Sbus_(b)) - std::imag(Sbus_target_(b));
            if (dq != 0.) mis_bus_(b) += cplx_type(0., dq);
        }
    }
    stats_.nr_iterations.push_back(nr_iter_);
    // OpenLoadFlow's Newton tests convergence only after a step, so a solve is at least one
    // iteration there, and "a pass added Newton iterations" (whether another pass runs)
    // means "a pass re-solved". Counted the same way here, where a solve already within
    // tolerance takes no step at all.
    total_nr_iterations_ += std::max(nr_iter_, 1);
    if (converged && check_unrealistic && lsgrid_ptr_ != nullptr &&
        is_state_unrealistic(*lsgrid_ptr_, V_, inner_.vm_unknown(), params_)) {
        unrealistic_ = true;
        converged = false;
        // the rejected state's buses, for the report (only on this failure path)
        find_unrealistic_voltages(*lsgrid_ptr_, V_, inner_.vm_unknown(), params_, stats_.unrealistic_voltages);
    }
    return converged;
}

template<class Inner>
void OuterLoopAlgo<Inner>::_fold_slack_share()
{
    // A distributed-slack Newton (NROuterDist_*) shared the slack inside its Jacobian: each unit
    // taking part gets its share added to its target, so that whatever reads the solve -- the
    // loops, the results, a solve resuming from this one -- finds the units' outputs in their
    // targets and the reference bus' leftover in its mismatch, as after a single-slack Newton.
    // The share enters the mismatch only through `+ slack_absorbed * weight`, so moving it into
    // the injection leaves the mismatch where it is.
    const real_type sa = inner_.take_slack_absorbed();
    if (sa == 0.) return;
    const SlackShareControl * share = inner_.controls().slack_share();
    const real_type total = share != nullptr ? share->total_weight() : 0.;
    // the units' targets are the grid's: with no grid (the algorithm used on its own) there is
    // no unit to give a share to, and the reference bus keeps it all, as below
    if (total > 0. && lsgrid_ptr_ != nullptr) {
        const OuterGridView view(*lsgrid_ptr_, row_);
        const real_type sn_mva = view.sn_mva();
        for (const auto & unit : share->units()) {
            // the target Q of a unit that does not regulate follows its P: that, the solve did
            // not see
            const real_type q_before = std::imag(Sbus_(unit.bus_solver));
            // generation convention; slack_absorbed < 0 when the units produce more
            const real_type mw = -sa * sn_mva * unit.weight / total;
            injections_.move_unit_injection(view, unit.kind, unit.el_id, unit.bus_solver,
                                            injections_.unit_injection_in_force(view, unit.kind, unit.el_id) + mw);
            injections_.unsolved_q_mvar += std::abs(std::imag(Sbus_(unit.bus_solver)) - q_before) * sn_mva;
        }
    } else {
        // the reference bus took it all (weight 1): what is left on it, as a single slack leaves it
        const int ref = inner_.reference_bus();
        if (ref >= 0 && ref < mis_bus_.size()) mis_bus_(ref) -= cplx_type(sa, 0.);
    }
}

template<class Inner>
void OuterLoopAlgo<Inner>::_record_newton_unshared()
{
    // A distributed-slack Newton (NROuterDist_*) shares on the units a loop handed it
    // (SlackShareControl), on the reference bus alone when none did (no DistributedSlack loop in
    // the solve, see NROuterInner::_reserve): the units elsewhere took no share, whatever
    // weight they carry. Read here, while the row this solve ran on is the caller's. A unit
    // held at a bound is left out: it takes no share whatever the Newton does, and its
    // status is that bound (SlackParticipation::fill_status), not NO_SHARE.
    for (auto & ids : newton_unshared_) ids.clear();
    if (!DISTRIBUTES_SLACK || lsgrid_ptr_ == nullptr) return;
    const SlackShareControl * share = inner_.controls().slack_share();
    if (share != nullptr && share->total_weight() > 0.) return;
    const OuterGridView view(*lsgrid_ptr_, row_);
    const int ref = inner_.reference_bus();
    for (const slack_redistribution::UnitKind kind : slack_redistribution::all_unit_kinds) {
        const int nb = view.nb_units(kind);
        for (int el_id = 0; el_id < nb; ++el_id) {
            if (view.unit_bus_solver(kind, el_id) == ref || view.unit_held(kind, el_id)) continue;
            newton_unshared_[static_cast<int>(kind)].push_back(el_id);
        }
    }
}

template<class Inner>
void OuterLoopAlgo<Inner>::_copy_ybus(const EigenRefConstCplxSpMat & Ybus)
{
    // the pattern of the previous solve's (every row of a batch, every solve of a grid whose
    // topology did not move): its values only, in place. A sparse assignment rebuilds the
    // whole matrix, coefficient by coefficient.
    const Eigen::Index nnz = Ybus.nonZeros();
    const bool same_pattern =
        Ybus.isCompressed() && Ybus_.isCompressed() &&
        Ybus_.rows() == Ybus.rows() && Ybus_.cols() == Ybus.cols() && Ybus_.nonZeros() == nnz &&
        std::equal(Ybus.outerIndexPtr(), Ybus.outerIndexPtr() + Ybus.outerSize() + 1, Ybus_.outerIndexPtr()) &&
        std::equal(Ybus.innerIndexPtr(), Ybus.innerIndexPtr() + nnz, Ybus_.innerIndexPtr());
    if (same_pattern) std::copy(Ybus.valuePtr(), Ybus.valuePtr() + nnz, Ybus_.valuePtr());
    else Ybus_ = Ybus;
}

template<class Inner>
void OuterLoopAlgo<Inner>::_declare()
{
    injections_.Sbus = &Sbus_;
    injections_.Sbus_init = &Sbus_init_;
    injections_.Sbus_target = &Sbus_target_;
    OuterContext ctx = _context();
    ctx.V = nullptr;
    ctx.Va = nullptr;
    ctx.Vm = nullptr;
    for (const auto & loop : loops_) loop->declare(ctx);
}

template<class Inner>
void OuterLoopAlgo<Inner>::_apply_positions(const OuterEndState & from)
{
    OuterControls & controls = inner_.controls();
    const int none = std::numeric_limits<int>::min();
    auto position = [none](const std::vector<int> & v, int id) {
        return (id >= 0 && static_cast<std::size_t>(id) < v.size()) ? v[static_cast<std::size_t>(id)] : none;
    };
    for (const auto & ts : controls.phase_shifters()) {
        const int pos = position(from.phase_tap, ts.first);
        if (pos != none) ts.second->move_tap(pos);
    }
    for (const auto & tr : controls.ratio_taps()) {
        const int pos = position(from.ratio_tap, tr.first);
        if (pos != none) tr.second->move_tap(pos);
    }
    for (const auto & g : controls.shunt_groups()) {
        for (std::size_t c = 0; c < g.controller_buses.size() && c < g.shunts.size(); ++c) {
            ShuntSectionControl * shunt = controls.shunt_controller(g.controller_buses[c]);
            if (shunt == nullptr) continue;
            std::vector<int> counts;
            for (int s : g.shunts[c]) counts.push_back(position(from.shunt_sections, s));
            if (std::find(counts.begin(), counts.end(), none) == counts.end()) shunt->set_sections(counts);
        }
    }
}

template<class Inner>
void OuterLoopAlgo<Inner>::_relabel_voltages(const std::vector<int> & bus_grid, const Eigen::Ref<const CplxVect> & V)
{
    if (lsgrid_ptr_ == nullptr) return;
    const GlobalBusIdVect & to_me = OuterGridView(*lsgrid_ptr_, row_).id_solver_to_me();
    const std::size_t n = to_me.size();
    bool same = n == bus_grid.size() && static_cast<Eigen::Index>(n) == V_.size();
    for (std::size_t b = 0; same && b < n; ++b) same = to_me[b].cast_int() == bus_grid[b];
    if (same) return;
    // the solver bus each grid bus had there (-1: none)
    int nb_grid_bus = 0;
    for (int g : bus_grid) nb_grid_bus = std::max(nb_grid_bus, g + 1);
    std::vector<Eigen::Index> carried_of(static_cast<std::size_t>(nb_grid_bus), -1);
    for (std::size_t b = 0; b < bus_grid.size() && static_cast<Eigen::Index>(b) < V_.size(); ++b) {
        const int g = bus_grid[b];
        if (g >= 0 && static_cast<std::size_t>(g) < carried_of.size()) carried_of[static_cast<std::size_t>(g)] = static_cast<Eigen::Index>(b);
    }
    CplxVect relabelled = V;
    for (std::size_t b = 0; b < n && static_cast<Eigen::Index>(b) < relabelled.size(); ++b) {
        const int g = to_me[b].cast_int();
        if (g < 0 || static_cast<std::size_t>(g) >= carried_of.size()) continue;
        const Eigen::Index from = carried_of[static_cast<std::size_t>(g)];
        if (from >= 0) relabelled(static_cast<Eigen::Index>(b)) = V_(from);
    }
    V_ = relabelled;
    Va_ = V_.array().arg();
    Vm_ = V_.array().abs();
}

template<class Inner>
void OuterLoopAlgo<Inner>::get_outer_end_state(OuterEndState & out) const
{
    out.clear();
    // what the algorithm holds: the injections the loops edited, the controls they acted through
    out.gen_target_p = injections_.gen_target_p;
    out.storage_target_p = injections_.storage_target_p;
    out.load_target_p = injections_.load_target_p;
    out.sgen_target_p = injections_.sgen_target_p;
    out.hvdc_status = inner_.controls().hvdc_regimes();
    inner_.phase_tap(out.phase_tap);
    inner_.ratio_tap(out.ratio_tap);
    inner_.shunt_sections(out.shunt_sections);
    // ... and what each loop reports, element by element: only the loops that took part in the
    // last solve, a loop left out still holding an earlier solve's state
    if (lsgrid_ptr_ == nullptr) return;
    out.size_for(*lsgrid_ptr_);
    // the Newton's own sharing, where it is not the weights' (see _record_newton_unshared)
    for (const slack_redistribution::UnitKind kind : slack_redistribution::all_unit_kinds) {
        for (int el_id : newton_unshared_[static_cast<int>(kind)]) out.set_unit_slack(kind, el_id, SlackStatus::NO_SHARE);
    }
    for (std::size_t k = 0; k < loops_.size() && k < in_last_solve_.size(); ++k) {
        if (in_last_solve_[k]) loops_[k]->end_state(out);
    }
}

template<class Inner>
std::shared_ptr<const OuterResumePoint> OuterLoopAlgo<Inner>::get_outer_resume_point() const
{
    if (!has_carry_) return nullptr;
    auto point = std::make_shared<OuterResumePoint>();
    point->loop_names.reserve(loops_.size());
    for (const auto & loop : loops_) point->loop_names.push_back(loop->name());
    get_outer_end_state(point->state);
    point->gen_input_p = last_input_p_[static_cast<int>(slack_redistribution::UnitKind::GENERATOR)];
    point->storage_input_p = last_input_p_[static_cast<int>(slack_redistribution::UnitKind::STORAGE)];
    point->load_input_p = last_input_p_[static_cast<int>(slack_redistribution::UnitKind::LOAD)];
    point->sgen_input_p = last_input_p_[static_cast<int>(slack_redistribution::UnitKind::SGEN)];
    point->V = V_;
    point->Va = Va_;
    point->Vm = Vm_;
    point->bus_grid = last_bus_grid_;
    return point;
}

template<class Inner>
void OuterLoopAlgo<Inner>::_check_loop_names(const OuterResumePoint & from) const
{
    // the same loops, in the same order: the point was taken on an algorithm given the same
    // list (the batch's, see set_outer_loops)
    bool same = from.loop_names.size() == loops_.size();
    for (std::size_t k = 0; same && k < loops_.size(); ++k) same = from.loop_names[k] == loops_[k]->name();
    if (!same) {
        throw std::runtime_error("OuterLoopAlgo: the solve to resume from ran other outer loops than this one.");
    }
}

template<class Inner>
void OuterLoopAlgo<Inner>::_take_targets(const OuterResumePoint & from)
{
    if (lsgrid_ptr_ == nullptr) return;
    // the units start at the targets the loops moved them to there -- but where the row sets
    // its own, or where the unit's input is no longer the one that solve had (the caller moved
    // it on the grid since): that is this solve's input
    const OuterGridView view(*lsgrid_ptr_, row_);
    const auto same_input = [](const std::vector<real_type> & inputs, std::size_t id, real_type now) {
        return id < inputs.size() && inputs[id] == now;  // NaN: none recorded, never the same
    };
    for (const slack_redistribution::UnitKind kind : slack_redistribution::all_unit_kinds) {
        const std::vector<real_type> & target_p = from.state.unit_target_p(kind);
        const std::vector<real_type> & inputs = from.unit_input_p(kind);
        const real_type sign = slack_redistribution::injection_sign(kind);
        for (std::size_t k = 0; k < target_p.size(); ++k) {
            const int el_id = static_cast<int>(k);
            if (std::isnan(target_p[k]) || view.row_sets_unit_target_p(kind, el_id)) continue;
            if (!same_input(inputs, k, view.unit_target_p(kind, el_id))) continue;
            const int bus = view.unit_bus_solver(kind, el_id);
            if (bus >= 0) injections_.move_unit_injection(view, kind, el_id, bus, sign * target_p[k]);
        }
    }
}

template<class Inner>
OuterContext OuterLoopAlgo<Inner>::_context()
{
    OuterContext ctx;
    ctx.grid = lsgrid_ptr_;
    ctx.driver = &params_;
    ctx.V = &V_;
    ctx.Va = &Va_;
    ctx.Vm = &Vm_;
    ctx.bus_mismatch = &mis_bus_;
    ctx.slack_bus = slack_bus_;
    ctx.injections = &injections_;
    ctx.controls = &inner_.controls();
    ctx.trace = &stats_.decisions;
    ctx.row = row_;
    ctx.solve_cache = &solve_cache_;
    inner_.fill_context(ctx, controller_q_);
    return ctx;
}

template<class Inner>
void OuterLoopAlgo<Inner>::get_adjoint_solve_info(const std::vector<int> & vm_buses, AdjointSolveInfo & out) const
{
    inner_.algo().get_adjoint_solve_info(vm_buses, out);
    OuterAdjointTerms terms;
    for(std::size_t k = 0; k < loops_.size() && k < in_last_solve_.size(); ++k){
        if(in_last_solve_[k]) loops_[k]->adjoint_terms(terms);
    }
    if(terms.empty()) return;
    const IntVect p_row = inner_.algo().get_p_to_J_row_python();
    const IntVect q_row = inner_.algo().get_q_to_J_row_python();
    const auto row_of = [](const IntVect & map, int bus) { return bus >= 0 && bus < map.size() ? map(bus) : -1; };
    std::vector<int> fixed;
    for(const auto & unit : terms.fixed_p){
        fixed.push_back(unit.first);
        const int row = row_of(p_row, unit.second);
        if(row >= 0) out.gen_p_terms.push_back(AdjointSolveInfo::GenPTerm{unit.first, row, -terms.inv_sn});
    }
    // a parked load or static generator: its P row back off its own gradient, with the sign it
    // enters its bus with (a load draws its P)
    for(const auto & unit : terms.fixed_p_load){
        const int row = row_of(p_row, unit.second);
        if(row >= 0) out.load_p_terms.push_back(AdjointSolveInfo::GenPTerm{unit.first, row, terms.inv_sn});
    }
    for(const auto & unit : terms.fixed_p_sgen){
        const int row = row_of(p_row, unit.second);
        if(row >= 0) out.sgen_p_terms.push_back(AdjointSolveInfo::GenPTerm{unit.first, row, -terms.inv_sn});
    }
    for(const OuterQSlope & slope : terms.q_slopes){
        // a unit whose P is held does not move its limit either
        if(std::find(fixed.begin(), fixed.end(), slope.gen_id) != fixed.end()) continue;
        // a held controller's row pins its output; a frozen bus' Q row carries it in Sbus
        const int row = slope.ctrl_pos >= 0 ? inner_.algo().system().controller_hold_row(slope.ctrl_pos)
                                            : row_of(q_row, slope.bus_solver);
        if(row >= 0) out.gen_p_terms.push_back(AdjointSolveInfo::GenPTerm{slope.gen_id, row, slope.dq_dp});
    }
}
