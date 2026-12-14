// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "DistributedSlackLoop.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "LSGrid.hpp"

namespace ls2g {

namespace {

// the units taking part in the slack, in the row the view shows: connected, in the solved
// grid, with a positive weight (the row's where it gives one, see
// OuterGridView::gen_slack_weight) -- generators, storage units, loads and static generators,
// in that order. A unit on a bus the row strands (masked) is not in the solved grid: what it
// would take never reaches the slack bus. Their injections in the generator convention
// (slack_redistribution::injection_sign), as their P limits.
void collect_units(const OuterGridView & view,
                   std::vector<slack_redistribution::Participant> & units,
                   std::vector<int> & solver_bus)
{
    const GlobalBusIdVect & to_me = view.id_solver_to_me();
    for(const slack_redistribution::UnitKind kind : slack_redistribution::all_unit_kinds){
        const int nb = view.nb_units(kind);
        for(int el_id = 0; el_id < nb; ++el_id){
            const real_type weight = view.unit_slack_weight(kind, el_id);
            if(!(weight > 0.)) continue;
            const int bus_solver = view.unit_bus_solver(kind, el_id);
            if(bus_solver < 0 || view.is_masked(bus_solver)) continue;
            slack_redistribution::Participant unit;
            unit.kind = kind;
            unit.el_id = el_id;
            unit.bus = to_me[bus_solver].cast_int();
            unit.injection_mw = slack_redistribution::injection_sign(kind) * view.unit_target_p(kind, el_id);
            unit.weight = weight;
            unit.min_p_mw = view.unit_min_p(kind, el_id);
            unit.max_p_mw = view.unit_max_p(kind, el_id);
            unit.in_slack = false;
            units.push_back(unit);
            solver_bus.push_back(bus_solver);
        }
    }
}

// how a decision on a unit is traced (OuterDecision::element_type)
ViolationElementType element_type_of(slack_redistribution::UnitKind kind)
{
    using slack_redistribution::UnitKind;
    switch(kind){
        case UnitKind::GENERATOR: return ViolationElementType::GENERATOR;
        case UnitKind::STORAGE: return ViolationElementType::STORAGE;
        case UnitKind::LOAD: return ViolationElementType::LOAD;
        default: return ViolationElementType::SGEN;
    }
}

}  // namespace

DistributedSlackLoop::DistributedSlackLoop() : DistributedSlackLoop(Params()) {}

DistributedSlackLoop::DistributedSlackLoop(const Params & params) : params_(params)
{
    if(!(params.slack_bus_p_max_mismatch_mw >= 0.)){
        throw std::runtime_error("DistributedSlackLoop: slack_bus_p_max_mismatch_mw must be >= 0.");
    }
    if(!(params.p_residue_eps_mw >= 0.)){
        throw std::runtime_error("DistributedSlackLoop: p_residue_eps_mw must be >= 0.");
    }
    if(!(params.moved_fraction > 0.)){
        throw std::runtime_error("DistributedSlackLoop: moved_fraction must be > 0.");
    }
}

bool DistributedSlackLoop::_in_newton(const OuterContext & ctx)
{
    return ctx.controls != nullptr && ctx.controls->slack_share() != nullptr;
}

void DistributedSlackLoop::_declare(const OuterContext & ctx) const
{
    if (ctx.controls == nullptr || !ctx.controls->supports_slack_share()) return;
    // the bus every unit that can join the slack may share it from: its own in the grid,
    // connected or not in the solve that declares, and the one this solve places it on.
    // `can_join_slack` alone, whatever the unit's weight: a weight is a value, whose change
    // rebuilds nothing (tell_slack_weight_changed), so a unit that can join with a weight of 0
    // holds its place for when it gets one. A batch declares once for all its rows: a row's
    // own weights (OuterRowView::Units::slack_weight) may only re-weight these units, or take
    // them out (ScenarioSweep refuses a positive weight to any other).
    const OuterGridView view = ctx.view();
    std::vector<int> buses;
    const auto add = [&buses](int bus){ if (bus >= 0) buses.push_back(bus); };
    for (const slack_redistribution::UnitKind kind : slack_redistribution::all_unit_kinds) {
        const int nb = view.nb_units(kind);
        for (int el_id = 0; el_id < nb; ++el_id) {
            if (!view.unit_can_join(kind, el_id)) continue;
            add(view.bus_solver(view.unit_bus_grid_base(kind, el_id)));
            add(view.unit_bus_solver(kind, el_id));
        }
    }
    // ... and the slots of the solve's own layout: a batch reserves one where a row places a
    // unit that can join, off the bus the "n" solve that declares sees it on
    // (LSGrid::build_solver_input's `slack_slots_me`). Elsewhere a subset of the above.
    const SolverBusLayout & layout = view.grid().get_ac_layout();
    const int nb_bus_solver = static_cast<int>(layout.id_solver_to_me.size());
    for (std::size_t k = 1; k < layout.slack_bus_id_solver.size(); ++k) {
        const int bus = layout.slack_bus_id_solver[k].cast_int();
        if (bus < nb_bus_solver) add(bus);
    }
    ctx.controls->reserve_slack_share(buses);
}

void DistributedSlackLoop::_solve_units(const OuterContext & ctx) const
{
    const OuterSolveCache * cache = ctx.solve_cache;
    const bool same_solve = cache != nullptr && cache->generation != 0 &&
                            cache == solve_units_cache_ && cache->generation == solve_units_generation_;
    if (same_solve) return;
    solve_units_.clear();
    solve_unit_bus_.clear();
    collect_units(ctx.view(), solve_units_, solve_unit_bus_);
    solve_units_cache_ = (cache != nullptr && cache->generation != 0) ? cache : nullptr;
    solve_units_generation_ = solve_units_cache_ != nullptr ? cache->generation : 0;
}

bool DistributedSlackLoop::_is_needed(const OuterContext & ctx) const
{
    // a unit off the slack bus to take the mismatch: the slack bus' own units would only take
    // what it already absorbs (see the class comment). Unless asked to run anyway.
    _solve_units(ctx);
    return params_.run_without_participant || _off_slack_bus(solve_unit_bus_, ctx.slack_bus);
}

void DistributedSlackLoop::_initialize(OuterContext & ctx)
{
    // the units the solve this one resumes from left at a bound (their slack status): they stay
    // out of the Newton's share, rather than being pushed past their bound again by the first
    // solve. Matched by unit: a batch row may solve other units.
    std::vector<ParkedUnit> was_parked;
    if (ctx.resume && ctx.resumed != nullptr) _parked_in(*ctx.resumed, was_parked);
    _solve_units(ctx);
    // every unit flagged "can participate" takes part, the ones on the slack bus included: run
    // without a unit off it (run_without_participant), they are the ones that take the mismatch
    units_ = solve_units_;
    unit_solver_bus_ = solve_unit_bus_;
    sn_mva_ = ctx.grid->get_sn_mva();
    // a unit starts from its target in force: the one a solve resumed from left it at (a batch
    // row from its "n" solve, as OpenLoadFlow's contingencies start from the targetP of the
    // pre-contingency solve), the row's or the grid's otherwise
    if(ctx.injections != nullptr){
        const OuterGridView view = ctx.view();
        for(auto & unit : units_) unit.injection_mw = ctx.injections->unit_injection_in_force(view, unit.kind, unit.el_id);
    }
    current_mw_.resize(units_.size());
    for(std::size_t k = 0; k < units_.size(); ++k) current_mw_[k] = units_[k].injection_mw;
    initial_mw_ = current_mw_;
    lost_p_saturated_.clear();
    lost_p_shared_mw_ = 0.;
    in_newton_ = _in_newton(ctx);
    // the Newton shares on every unit; around a single-slack one, they share once the loop
    // distributed something (the row's lost power, below, or a check) -- or from the start
    // when this solve resumes from targets another one's sharing moved (a batch row from its
    // "n" solve, a point given to set_outer_resume_point): its own mismatch is then below the
    // threshold, but the units carry that share, and the ones it left at a bound are still at it
    start_shared_ = in_newton_;
    start_at_bound_.assign(units_.size(), 0);
    if (!in_newton_ && ctx.injections != nullptr) {
        const OuterGridView view = ctx.view();
        for (std::size_t k = 0; k < units_.size(); ++k) {
            const real_type input = slack_redistribution::injection_sign(units_[k].kind) *
                                    view.unit_target_p(units_[k].kind, units_[k].el_id);
            if (units_[k].injection_mw != input) start_shared_ = true;
            for (const ParkedUnit & parked : was_parked) {
                if (parked.kind != units_[k].kind || parked.el_id != units_[k].el_id) continue;
                const real_type bound = _bound(k, parked.high);
                if (!std::isnan(bound) && units_[k].injection_mw == bound) start_at_bound_[k] = parked.high ? 1 : -1;
                break;
            }
        }
    }
    shared_ = start_shared_;
    at_bound_ = start_at_bound_;
    _share_lost_p(ctx);
    // every unit takes its share in the Newton to start with, but those a resumed solve kept out,
    // and those the row's lost power put at a bound: where the losses grow with the contingency,
    // the first solve would push them past it
    parked_.assign(units_.size(), 0);
    parked_high_.assign(units_.size(), 0);
    if (in_newton_) {
        _keep_parked(ctx, was_parked);
        for (std::size_t k = 0; k < units_.size() && k < lost_p_saturated_.size(); ++k) {
            if (!lost_p_saturated_[k]) continue;
            parked_[k] = 1;
            parked_high_[k] = lost_p_high_ ? 1 : 0;
        }
        _set_newton_weights(ctx);
        _bounds_from_parked();
    }
    _mark_solved();  // the first solve runs with these
}

void DistributedSlackLoop::_bounds_from_parked()
{
    at_bound_.assign(units_.size(), 0);
    for (std::size_t k = 0; k < units_.size() && k < parked_.size() && k < parked_high_.size(); ++k) {
        if (parked_[k]) at_bound_[k] = parked_high_[k] ? 1 : -1;
    }
}

void DistributedSlackLoop::_bounds_from_distribution(const std::vector<char> & saturated, bool all_saturated,
                                                     real_type remaining_mw)
{
    // distribute clamps a unit only on the side the mismatch pushes it to
    const signed char side = remaining_mw > 0. ? 1 : -1;
    at_bound_.assign(units_.size(), 0);
    for (std::size_t k = 0; k < units_.size(); ++k) {
        if (all_saturated || (k < saturated.size() && saturated[k])) at_bound_[k] = side;
    }
}

void DistributedSlackLoop::_end_state(OuterEndState & out) const
{
    out.slack_bus_p_max_mismatch_mw = params_.slack_bus_p_max_mismatch_mw;
    for (std::size_t k = 0; k < units_.size() && k < at_bound_.size(); ++k) {
        SlackStatus status = SlackStatus::SHARING;
        if (at_bound_[k] > 0) status = SlackStatus::AT_UPPER_BOUND;
        else if (at_bound_[k] < 0) status = SlackStatus::AT_LOWER_BOUND;
        else if (!shared_) continue;  // the reference bus took it all: the solve's own reading
        out.set_unit_slack(units_[k].kind, units_[k].el_id, status);
    }
}

real_type DistributedSlackLoop::_bound(std::size_t k, bool high) const
{
    const slack_redistribution::Participant & unit = units_[k];
    if (high) {
        real_type hi = unit.max_p_mw;
        if (unit.injection_mw < 0.) hi = std::isnan(hi) ? 0. : std::min(hi, static_cast<real_type>(0.));
        return hi;
    }
    real_type lo = unit.min_p_mw;
    if (!(unit.injection_mw < 0.)) lo = std::isnan(lo) ? 0. : std::max(lo, static_cast<real_type>(0.));
    return lo;
}

void DistributedSlackLoop::_parked_in(const OuterEndState & from, std::vector<ParkedUnit> & out)
{
    out.clear();
    const auto add = [&out](const std::vector<int> & statuses, slack_redistribution::UnitKind kind) {
        for (std::size_t k = 0; k < statuses.size(); ++k) {
            const int status = statuses[k];
            if (status == static_cast<int>(SlackStatus::AT_UPPER_BOUND)) out.push_back(ParkedUnit{kind, static_cast<int>(k), true});
            else if (status == static_cast<int>(SlackStatus::AT_LOWER_BOUND)) out.push_back(ParkedUnit{kind, static_cast<int>(k), false});
        }
    };
    for (const slack_redistribution::UnitKind kind : slack_redistribution::all_unit_kinds) add(from.unit_slack(kind), kind);
}

void DistributedSlackLoop::_keep_parked(OuterContext & ctx, const std::vector<ParkedUnit> & was_parked)
{
    // At the bound it was parked at: a time series' step restarts its units from its own targets.
    // Safe either way: each check shares from the initial targets, so a unit kept out that should
    // take a share gets its weight back, at the cost of a re-solve.
    if (was_parked.empty() || ctx.injections == nullptr) return;
    OuterInjections & state = *ctx.injections;
    const OuterGridView view = ctx.view();
    for (std::size_t k = 0; k < units_.size(); ++k) {
        for (const ParkedUnit & parked : was_parked) {
            if (parked.kind != units_[k].kind || parked.el_id != units_[k].el_id) continue;
            const real_type bound = _bound(k, parked.high);
            if (std::isnan(bound)) break;
            state.move_unit_injection(view, units_[k].kind, units_[k].el_id, unit_solver_bus_[k], bound);
            current_mw_[k] = bound;
            parked_[k] = 1;
            parked_high_[k] = parked.high ? 1 : 0;
            break;
        }
    }
}

void DistributedSlackLoop::_targets_in_force(const OuterContext & ctx, std::vector<real_type> & out) const
{
    const OuterGridView view = ctx.view();
    out.resize(units_.size());
    for (std::size_t k = 0; k < units_.size(); ++k) {
        out[k] = ctx.injections->unit_injection_in_force(view, units_[k].kind, units_[k].el_id);
    }
}

void DistributedSlackLoop::_set_newton_weights(OuterContext & ctx) const
{
    std::vector<SlackShareControl::Unit> units;
    units.reserve(units_.size());
    for (std::size_t k = 0; k < units_.size(); ++k) {
        SlackShareControl::Unit unit;
        unit.kind = units_[k].kind;
        unit.el_id = units_[k].el_id;
        unit.bus_solver = unit_solver_bus_[k];
        unit.weight = parked_[k] ? 0. : units_[k].weight;
        units.push_back(unit);
    }
    ctx.controls->slack_share()->set_units(units);
}

real_type DistributedSlackLoop::lost_p_to_share_mw(const OuterGridView & view,
                                                   const std::vector<real_type> & resumed_gen_p,
                                                   const std::vector<real_type> & resumed_sto_p)
{
    static const std::vector<real_type> none;
    return lost_p_to_share_mw(view, resumed_gen_p, resumed_sto_p, none, none);
}

real_type DistributedSlackLoop::lost_p_to_share_mw(const OuterGridView & view,
                                                   const std::vector<real_type> & resumed_gen_p,
                                                   const std::vector<real_type> & resumed_sto_p,
                                                   const std::vector<real_type> & resumed_load_p,
                                                   const std::vector<real_type> & resumed_sgen_p)
{
    using slack_redistribution::UnitKind;
    const OuterRowView * row = view.row();
    if(row == nullptr || std::isnan(row->lost_p_mw)) return std::numeric_limits<real_type>::quiet_NaN();
    real_type res = row->lost_p_mw;
    // only a unit a solve moved has a resumed target: one in the solved grid. One the row loses
    // (off in the row, or on a bus it strands) is lost at that target, not at its own
    const auto add = [&view, &res](UnitKind kind, const std::vector<real_type> & resumed){
        for(std::size_t k = 0; k < resumed.size(); ++k){
            const int el_id = static_cast<int>(k);
            if(std::isnan(resumed[k]) || view.row_sets_unit_target_p(kind, el_id)) continue;
            if(view.unit_on(kind, el_id) && !view.is_masked(view.unit_bus_solver(kind, el_id))) continue;
            // generator convention: what it injected more is generation lost more
            res += slack_redistribution::injection_sign(kind) * (resumed[k] - view.unit_target_p(kind, el_id));
        }
    };
    add(UnitKind::GENERATOR, resumed_gen_p);
    add(UnitKind::STORAGE, resumed_sto_p);
    add(UnitKind::LOAD, resumed_load_p);
    add(UnitKind::SGEN, resumed_sgen_p);
    return res;
}

void DistributedSlackLoop::_share_lost_p(OuterContext & ctx)
{
    if(ctx.injections == nullptr || units_.empty()) return;
    const OuterGridView view = ctx.view();
    const OuterResumePoint * from = (ctx.row != nullptr && ctx.row->resume) ? ctx.row->resume_from : nullptr;
    static const std::vector<real_type> none;
    const real_type lost = lost_p_to_share_mw(view, from != nullptr ? from->state.gen_target_p : none,
                                              from != nullptr ? from->state.storage_target_p : none,
                                              from != nullptr ? from->state.load_target_p : none,
                                              from != nullptr ? from->state.sgen_target_p : none);
    if(!(std::abs(lost) > params_.p_residue_eps_mw)) return;

    std::vector<real_type> new_mw;
    std::vector<char> saturated;
    // what cannot be shared (every unit at a bound) stays on the slack bus: the checks then
    // find it in the mismatch, as OpenLoadFlow's DistributedSlack loop does
    const slack_redistribution::Report report =
        slack_redistribution::prebalance_active_power(units_, lost, params_.p_residue_eps_mw, new_mw, saturated);
    // every unit at a bound: distribute clears the flags, all are
    lost_p_saturated_ = report.all_saturated ? std::vector<char>(units_.size(), 1) : saturated;
    lost_p_high_ = lost > 0.;
    shared_ = true;
    _bounds_from_distribution(lost_p_saturated_, false, lost);
    OuterInjections & state = *ctx.injections;
    for(std::size_t k = 0; k < units_.size(); ++k){
        state.move_unit_injection(view, units_[k].kind, units_[k].el_id, unit_solver_bus_[k], new_mw[k]);
        // the base (units_[k].injection_mw) stays the targets the row started from: the checks
        // share the cumulative mismatch from there, as OpenLoadFlow resets to initialTargetP
        lost_p_shared_mw_ += new_mw[k] - units_[k].injection_mw;
        current_mw_[k] = new_mw[k];
    }
    ctx.record("SHARE_LOST_P", true, ViolationElementType::GRID, -1, LimitViolationType::SLACK_MISMATCH,
               lost, params_.p_residue_eps_mw);
}

real_type DistributedSlackLoop::_mismatch_mw(const OuterContext & ctx) const
{
    if(ctx.bus_mismatch == nullptr || ctx.slack_bus < 0 || ctx.slack_bus >= ctx.bus_mismatch->size()){
        return std::numeric_limits<real_type>::quiet_NaN();
    }
    // what the slack bus injects beyond its target: what the units must inject more. The
    // same quantity LSGrid::compute_results books on the slack generator: the bus' residual,
    // less what an in-Newton distributed slack carried in its own unknown (one slack bus,
    // so all of it)
    return (std::real((*ctx.bus_mismatch)(ctx.slack_bus)) - ctx.slack_absorbed) * ctx.grid->get_sn_mva();
}

bool DistributedSlackLoop::_triggered(const OuterContext & ctx, real_type & mismatch_mw) const
{
    mismatch_mw = _mismatch_mw(ctx);
    return std::abs(mismatch_mw) > params_.slack_bus_p_max_mismatch_mw && std::abs(mismatch_mw) > params_.p_residue_eps_mw;
}

void DistributedSlackLoop::_detect(const OuterContext & ctx, std::vector<LimitViolation> & out) const
{
    real_type mismatch = 0.;
    if(!_triggered(ctx, mismatch)) return;
    // the same rule as is_needed; the outer-loop mode never gets here otherwise
    if(ctx.is_detection() && !params_.run_without_participant && !_has_participant(ctx.view(), ctx.slack_bus)) return;
    out.push_back(LimitViolation{ViolationElementType::GRID, -1, 0, LimitViolationType::SLACK_MISMATCH,
                                 mismatch, params_.slack_bus_p_max_mismatch_mw, std::string()});
}

bool DistributedSlackLoop::_off_slack_bus(const std::vector<int> & solver_bus, int slack_solver_bus)
{
    return std::any_of(solver_bus.begin(), solver_bus.end(),
                       [slack_solver_bus](int bus){ return bus != slack_solver_bus; });
}

bool DistributedSlackLoop::_has_participant(const OuterGridView & view, int skip_solver_bus)
{
    std::vector<slack_redistribution::Participant> units;
    std::vector<int> solver_bus;
    collect_units(view, units, solver_bus);
    return _off_slack_bus(solver_bus, skip_solver_bus);
}

OuterLoopStatus DistributedSlackLoop::_check(OuterContext & ctx)
{
    // with no unit at all, the Newton shares nothing: the reference bus' mismatch is checked
    // against the threshold as around a single-slack Newton
    if (_in_newton(ctx) && !units_.empty()) return _check_in_newton(ctx);
    real_type mismatch = 0.;
    const bool triggered = _triggered(ctx, mismatch);
    ctx.record("DISTRIBUTE", triggered, ViolationElementType::GRID, -1, LimitViolationType::SLACK_MISMATCH,
               mismatch, std::max(params_.slack_bus_p_max_mismatch_mw, params_.p_residue_eps_mw));
    if(!triggered) return OuterLoopStatus::STABLE;

    // OpenLoadFlow shares the cumulative mismatch from the initial targets every time: what
    // the units already took is given back first
    real_type remaining = mismatch;
    for(std::size_t k = 0; k < units_.size(); ++k) remaining += current_mw_[k] - units_[k].injection_mw;

    std::vector<real_type> new_mw;
    std::vector<char> saturated;
    const slack_redistribution::Report report = slack_redistribution::prebalance_active_power(
        units_, remaining, params_.p_residue_eps_mw, new_mw, saturated);
    // with no unit at all, nothing was shared and everything is left
    const real_type residue = units_.empty() ? remaining : report.not_distributed_mw;
    if(params_.fail_on_residue && std::abs(residue) > params_.p_residue_eps_mw) {
        ctx.record("FAIL_RESIDUE", true, ViolationElementType::GRID, -1, LimitViolationType::SLACK_MISMATCH,
                   residue, params_.p_residue_eps_mw);
        return OuterLoopStatus::FAILED;
    }

    OuterInjections & state = *ctx.injections;
    const OuterGridView view = ctx.view();
    real_type moved = 0.;
    for(std::size_t k = 0; k < units_.size(); ++k){
        moved += std::abs(state.move_unit_injection(view, units_[k].kind, units_[k].el_id, unit_solver_bus_[k], new_mw[k]));
        current_mw_[k] = new_mw[k];
    }
    // where the units are now: the targets are this distribution's whatever the re-solve; one
    // that shared nothing (the cumulative mismatch is nothing) put them back where they started
    if (report.nb_rounds == 0 && !report.all_saturated) {
        shared_ = start_shared_;
        at_bound_ = start_at_bound_;
    } else {
        shared_ = report.nb_rounds > 0 || start_shared_;
        _bounds_from_distribution(saturated, report.all_saturated, remaining);
    }
    // OpenLoadFlow's PreviousStateInfo.moved, with its margin against rounding
    const bool unstable = moved > params_.moved_fraction * params_.p_residue_eps_mw;
    ctx.record("UNITS_MOVED", unstable, ViolationElementType::GRID, -1, LimitViolationType::SLACK_MISMATCH,
               moved, params_.moved_fraction * params_.p_residue_eps_mw);
    return unstable ? OuterLoopStatus::UNSTABLE : OuterLoopStatus::STABLE;
}

OuterLoopStatus DistributedSlackLoop::_check_in_newton(OuterContext & ctx)
{
    // where the solve left the units: the driver moved their targets by their share
    _targets_in_force(ctx, current_mw_);
    // the solve just checked ran with the units parked as the last check left them: the driver
    // checks this loop again only after a solve
    _mark_solved();
    // the same cumulative sharing from the initial targets as around a single-slack Newton; what
    // the reference bus kept is not nothing only when every unit is parked
    real_type mismatch = _mismatch_mw(ctx);
    if (std::isnan(mismatch)) mismatch = 0.;
    real_type remaining = mismatch;
    for (std::size_t k = 0; k < units_.size(); ++k) remaining += current_mw_[k] - units_[k].injection_mw;

    std::vector<real_type> new_mw;
    std::vector<char> saturated;
    const slack_redistribution::Report report = slack_redistribution::prebalance_active_power(
        units_, remaining, params_.p_residue_eps_mw, new_mw, saturated);
    // every unit at a bound: none of them shares any more, the reference bus takes the rest
    if (report.all_saturated) saturated.assign(units_.size(), 1);
    // the side each unit parked now is at: the one the remainder pushed it to, but for a unit
    // kept where it was parked (below)
    std::vector<char> high(units_.size(), remaining > 0. ? 1 : 0);
    // nothing to share (|remaining| <= p_residue_eps_mw): distribute moved no unit and flagged
    // none, which does not mean a parked unit came back inside its bounds. One still at the
    // bound it was parked at stays out of the Newton's share, as below the threshold nothing
    // changes. Unparked, it would take a share, cross its bound by that share, be parked again
    // by the next check, and so on: a batch row seeded from its "n" solve, whose imbalance
    // against that solve's targets is about the threshold, then never settles.
    if (report.nb_rounds == 0 && !report.all_saturated) {
        for (std::size_t k = 0; k < units_.size() && k < parked_.size(); ++k) {
            if (!parked_[k]) continue;
            const real_type bound = _bound(k, parked_high_[k] != 0);
            if (!std::isnan(bound) && new_mw[k] == bound) {
                saturated[k] = 1;
                // at that same bound, whatever the sign of a remainder too small to share
                high[k] = parked_high_[k];
            }
        }
    }
    const real_type residue = units_.empty() ? remaining : report.not_distributed_mw;
    // a failure only where OpenLoadFlow shares at all: the mismatch its slack bus would hold at
    // its first check above the threshold. That is what is to be shared from the initial targets,
    // less what the share of a batch row's lost power moved before the first solve (OpenLoadFlow's
    // security analysis shares it ahead of its load flow, and _check meets only the rest). Below
    // it, what the units cannot take stays on the reference bus, as around a single-slack Newton
    if (params_.fail_on_residue && std::abs(remaining - lost_p_shared_mw_) > params_.slack_bus_p_max_mismatch_mw &&
        std::abs(residue) > params_.p_residue_eps_mw) {
        ctx.record("FAIL_RESIDUE", true, ViolationElementType::GRID, -1, LimitViolationType::SLACK_MISMATCH,
                   residue, params_.p_residue_eps_mw);
        return OuterLoopStatus::FAILED;
    }

    OuterInjections & state = *ctx.injections;
    const OuterGridView view = ctx.view();
    real_type moved = 0.;
    for (std::size_t k = 0; k < units_.size(); ++k) {
        if (saturated[k] != parked_[k]) {
            // a unit at a bound leaves the Newton's share; one back inside its bounds rejoins it
            const real_type bound = new_mw[k];
            ctx.record(saturated[k] ? "PARK" : "UNPARK", true, element_type_of(units_[k].kind), units_[k].el_id,
                       remaining > 0. ? LimitViolationType::HIGH_P : LimitViolationType::LOW_P, current_mw_[k], bound);
        }
        moved += std::abs(state.move_unit_injection(view, units_[k].kind, units_[k].el_id, unit_solver_bus_[k], new_mw[k]));
        current_mw_[k] = new_mw[k];
    }
    parked_.assign(saturated.begin(), saturated.end());
    parked_high_ = high;
    _bounds_from_parked();
    _set_newton_weights(ctx);
    // OpenLoadFlow's PreviousStateInfo.moved, with its margin against rounding: the units moved
    // only when some unit was pushed past a bound, or came back
    const real_type threshold = params_.moved_fraction * params_.p_residue_eps_mw;
    bool unstable = moved > threshold;
    ctx.record("UNITS_MOVED", unstable, ViolationElementType::GRID, -1, LimitViolationType::SLACK_MISMATCH,
               moved, threshold);
    // ... or when the Newton's share, moved into the targets after the solve, took a unit's
    // target Q with it: OpenLoadFlow re-solves after every move of the targets, and the solve
    // has not seen that one
    const real_type unsolved_q = state.unsolved_q_mvar;
    state.unsolved_q_mvar = 0.;
    if (unsolved_q > threshold) {
        ctx.record("TARGET_Q_FOLLOWED", true, ViolationElementType::GRID, -1, LimitViolationType::SLACK_MISMATCH,
                   unsolved_q, threshold);
        unstable = true;
    }
    // re-solved with the new weights; a STABLE check's change is not (unless another loop's
    // re-solve comes after, and this loop is then checked again)
    if (unstable) _mark_solved();
    return unstable ? OuterLoopStatus::UNSTABLE : OuterLoopStatus::STABLE;
}

AlgoConfig DistributedSlackLoop::_get_params() const
{
    AlgoConfig cfg;
    cfg.int_params = {params_.fail_on_residue ? 1 : 0, params_.run_without_participant ? 1 : 0};
    cfg.real_params = {static_cast<double>(params_.slack_bus_p_max_mismatch_mw),
                       static_cast<double>(params_.p_residue_eps_mw),
                       static_cast<double>(params_.moved_fraction)};
    return cfg;
}

void DistributedSlackLoop::_adjoint_terms(OuterAdjointTerms & out) const
{
    // a unit parked at a bound sits there whatever its set-point (the Newton gives it no
    // share, and the sharing from the initial targets puts it back at the bound) -- unless
    // that "bound" is its own set-point: a unit already beyond a limit is never pulled back
    // to it (slack_redistribution::prebalance_active_power), it stays where its target puts it. Its own:
    // from before the row's lost-power share (initial_mw_, the same as injection_mw, which that
    // share does not move) -- a unit that share put at its bound is held there as well
    if (sn_mva_ > 0.) out.inv_sn = 1. / sn_mva_;
    // As the last Newton solve had them: a unit parked by a check that did not re-solve still
    // shared the slack in that solve.
    // Generators, loads and static generators: the families whose target P is an input of the
    // adjoint (a storage unit's is not).
    using slack_redistribution::UnitKind;
    for (std::size_t k = 0; k < units_.size() && k < solved_parked_.size() && k < unit_solver_bus_.size(); ++k) {
        if (!solved_parked_[k]) continue;
        if (k < solved_mw_.size() && k < initial_mw_.size() && solved_mw_[k] == initial_mw_[k]) continue;
        std::vector<std::pair<int, int> > * fixed = nullptr;
        switch (units_[k].kind) {
            case UnitKind::GENERATOR: fixed = &out.fixed_p; break;
            case UnitKind::LOAD: fixed = &out.fixed_p_load; break;
            case UnitKind::SGEN: fixed = &out.fixed_p_sgen; break;
            default: break;
        }
        if (fixed != nullptr) fixed->emplace_back(units_[k].el_id, unit_solver_bus_[k]);
    }
}

}  // namespace ls2g
