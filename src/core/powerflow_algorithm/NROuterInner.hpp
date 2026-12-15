// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef NR_OUTER_INNER_H
#define NR_OUTER_INNER_H

#include <vector>

#include "NRAlgo.hpp"
#include "outer_loop/BaseOuterLoop.hpp"
#include "outer_loop/OuterControls.hpp"

namespace ls2g {

/**
 * The outer loops' controls on a Newton-Raphson: what they read back comes from its system.
 */
template<class NRSystem>
class NROuterControls final : public OuterControls
{
public:
    explicit NROuterControls(const NRSystem & system) : system_(system) {}

protected:
    bool _supports_phase_shifters() const override { return system_.branch_control() != nullptr; }
    bool _supports_ratio_groups() const override { return system_.branch_control() != nullptr; }
    bool _supports_shunt_groups() const override { return system_.shunt_control() != nullptr; }
    bool _supports_slack_share() const override { return system_.has_multi_slack(); }
    bool _shunt_handled(int bus) const override {
        const ShuntControl * shunt = system_.shunt_control();
        return shunt != nullptr && shunt->handles(bus);
    }
    real_type _shunt_b(int bus) const override {
        const ShuntControl * shunt = system_.shunt_control();
        return shunt != nullptr ? shunt->b(bus) : OuterControls::_shunt_b(bus);
    }
    bool _ratio_handled(int trafo) const override {
        const BranchControl * branch = system_.branch_control();
        return branch != nullptr && branch->handles_ratio(trafo);
    }
    real_type _ratio(int trafo) const override {
        const BranchControl * branch = system_.branch_control();
        return branch != nullptr ? branch->ratio(trafo) : OuterControls::_ratio(trafo);
    }
    int _ratio_position(int trafo) const override {
        const BranchControl * branch = system_.branch_control();
        return branch != nullptr ? branch->ratio_position(trafo) : OuterControls::_ratio_position(trafo);
    }
    bool _phase_handled(int trafo) const override {
        const BranchControl * branch = system_.branch_control();
        return branch != nullptr && branch->handles(trafo);
    }
    real_type _phase_shift(int trafo) const override {
        const BranchControl * branch = system_.branch_control();
        return branch != nullptr ? branch->shift(trafo) : OuterControls::_phase_shift(trafo);
    }
    int _phase_position(int trafo) const override {
        const BranchControl * branch = system_.branch_control();
        return branch != nullptr ? branch->position(trafo) : OuterControls::_phase_position(trafo);
    }
    void _phase_current(int trafo, int side, real_type & i_pu, real_type & di_da) const override {
        const BranchControl * branch = system_.branch_control();
        if(branch != nullptr) branch->current(trafo, side, i_pu, di_da);
        else OuterControls::_phase_current(trafo, side, i_pu, di_da);
    }

private:
    const NRSystem & system_;
};

/**
 * The Newton-Raphson as the outer-loop driver (OuterLoopAlgo) sees it: what the driver
 * needs from the algorithm it wraps beyond BaseAlgo's interface. Everything here goes
 * through the Newton's system -- the controls the loops reserve in it (phase shifters,
 * ratio and shunt groups, held voltage controllers), the values they edit between two
 * solves, and what the loops read back -- so that the driver itself never sees an NRSystem.
 *
 * NRSystem must carry the extensions the loops act through (VoltageControl, BranchControl,
 * ShuntControl, Hvdc); a missing BranchControl or ShuntControl only disables what needs it.
 * With MultiSlack (OuterDistNRSystem), the Newton shares the slack itself, on the units a loop
 * hands it (SlackShareControl), the reference bus alone when there is none.
 */
template<class LinearSolver, class NRSystem = SingleSlackNRSystem>
class NROuterInner
{
public:
    using Algo = NRAlgo<LinearSolver, NRSystem>;

    NROuterInner() : controls_(algo_.system()) {
        // always on: a value edit between two solves may shrink a pivot the fixed pivot
        // sequence then finds at zero
        algo_.set_refactor_fallback(true);
    }

    // the wrapped algorithm, for everything BaseAlgo already says (results, J, timers, the
    // batch setters) and the Newton's own parameters
    Algo & algo() { return algo_; }
    const Algo & algo() const { return algo_; }

    // what the loops reserve and act through
    OuterControls & controls() { return controls_; }
    const OuterControls & controls() const { return controls_; }

    // a new solve: false if the algorithm cannot run
    bool begin() { return algo_.begin_solve(); }

    // This driver becomes a copy of `other` (OuterLoopAlgo::clone): the Newton is copied
    // (NRAlgo::clone_from), and so is what a caller handed the controls. The controls
    // themselves are not: they are a web of pointers into one another and into the loops
    // that reserved them. This driver's stay as they are, empty until the loops declare
    // into them in the next setup, which NRAlgo then checks against the copied system.
    void clone_from(const NROuterInner & other) {
        if (&other == this) return;
        algo_.clone_from(other.algo_);
        controls_.set_caller_switchable(other.controls_.caller_switchable());
        controls_.set_caller_pinned(other.controls_.caller_pinned());
    }

    // The Newton's setup, on the driver's private Ybus (whose values the phase shifters and
    // the shunts patch). On a rebuild of the topology only, the reservations are cleared,
    // `declare()` lets the loops reserve their controls (controls()), and what they reserved
    // is reserved in the system, right before it claims its rows / columns.
    template<class Declare>
    bool setup(Eigen::SparseMatrix<cplx_type>   & Ybus,
               const Eigen::Ref<const CplxVect> & V,
               const Eigen::Ref<const CplxVect> & Sbus,
               const Eigen::Ref<const IntVect>  & slack_ids,
               const Eigen::Ref<const RealVect> & slack_weights,
               const Eigen::Ref<const IntVect>  & pv,
               const Eigen::Ref<const IntVect>  & pq,
               bool                             & need_init,
               Declare                          && declare)
    {
        algo_.system().set_branch_mutable_ybus(&Ybus);
        nb_bus_ = V.size();
        ref_bus_ = slack_ids.size() > 0 ? slack_ids(0) : -1;
        return algo_.setup(Ybus, V, Sbus, slack_ids, slack_weights, pv, pq, need_init,
                           [&](){ controls_.clear_reservations(); declare(); _reserve(); });
    }

    // the transformers the next setup's Ybus holds (see BranchControl::set_in_solve); empty:
    // the grid's status alone
    void set_in_solve(std::function<bool(int, int, int)> in_solve) {
        BranchControl * branch = algo_.system().branch_control();
        if (branch != nullptr) branch->set_in_solve(std::move(in_solve));
    }

    bool newton(int max_iter, real_type tol, bool need_init) {
        slack_taken_ = false;
        return algo_.newton(max_iter, tol, need_init);
    }

    // The slack the last newton shared inside the Jacobian (pu, < 0 when the units must produce
    // more), once: the caller moves it into the units' targets (OuterLoopAlgo::_fold_slack_share),
    // and from then on the Newton holds none of it (0 here, in the loops' context and in
    // published_slack_absorbed) until the next newton, which re-derives it from the balance.
    // 0 without MultiSlack.
    real_type take_slack_absorbed() {
        if (slack_taken_) return 0.;
        slack_taken_ = true;
        return algo_.system().slack_absorbed();
    }
    real_type published_slack_absorbed() const { return slack_taken_ ? 0. : algo_.system().slack_absorbed(); }
    // the reference bus of the last setup (solver id), -1 without one
    int reference_bus() const { return ref_bus_; }
    void finalize() { algo_.finalize(); }
    // what the loops reserve changed: rebuild the sparsity on the next setup
    void request_rebuild() { algo_.request_rebuild(); }

    // Push what the loops asked of their controls to the system, before a solve: the
    // persistent switches every time, in a fixed order, the one-shot moves once.
    void apply_controls();

    // the solver's side of a loop's context; `controller_q` is the driver's buffer the
    // context points to
    void fill_context(OuterContext & ctx, RealVect & controller_q) const {
        controller_q = algo_.system().controller_q();
        ctx.controller_q = &controller_q;
        ctx.slack_absorbed = published_slack_absorbed();
    }

    // per solver bus, whether its magnitude is an unknown of the last solve; a pinned bus
    // (its Q row pinned, so PV) is not
    std::vector<bool> vm_unknown() const {
        const std::vector<int> & vm_col = algo_.system().vm_to_J_col();
        std::vector<bool> res(vm_col.size(), false);
        for(std::size_t bus = 0; bus < vm_col.size(); ++bus) res[bus] = vm_col[bus] >= 0;
        for(int bus : pinned_) {
            if(bus >= 0 && static_cast<std::size_t>(bus) < res.size()) res[static_cast<std::size_t>(bus)] = false;
        }
        return res;
    }

    // where the loops left the phase / ratio taps and the shunt sections, see
    // BaseAlgo::get_outer_control_layout
    void control_layout(OuterControlLayout & out) const {
        out = OuterControlLayout();
        const BranchControl * branch = algo_.system().branch_control();
        if (branch != nullptr) branch->describe(out);
        const ShuntControl * shunt = algo_.system().shunt_control();
        if (shunt != nullptr) shunt->describe(out);
    }

    // the positions of BaseAlgo::get_outer_end_state
    void phase_tap(std::vector<int> & positions) const {
        positions.clear();
        const BranchControl * phase = algo_.system().branch_control();
        if(phase != nullptr) phase->positions(positions);  // INT_MIN for the transformers it does not handle
    }
    void ratio_tap(std::vector<int> & positions) const {
        positions.clear();
        const BranchControl * branch = algo_.system().branch_control();
        if(branch != nullptr) branch->ratio_positions(positions);
    }
    void shunt_sections(std::vector<int> & counts) const {
        counts.clear();
        const ShuntControl * shunt = algo_.system().shunt_control();
        if(shunt != nullptr) shunt->section_counts(counts);
    }

private:
    // what the loops reserved, in the system
    void _reserve();

    Algo algo_;
    NROuterControls<NRSystem> controls_;
    std::vector<int> pinned_;  // the buses pinned PV in the last solve
    Eigen::Index nb_bus_ = 0;  // of the last setup
    int ref_bus_ = -1;         // of the last setup
    bool slack_taken_ = false; // see take_slack_absorbed
};

template<class LinearSolver, class NRSystem>
void NROuterInner<LinearSolver, NRSystem>::_reserve()
{
    NRSystem & system = algo_.system();
    // the switchable buses: a caller's (a batch), then the loops'
    algo_.set_switchable_vm_buses(controls_.switchable_buses());  // a set there: duplicates are fine
    system.set_may_hold_voltage_controllers(controls_.holds_voltage_controllers());
    {
        std::vector<int> trafos;
        std::vector<char> with_column;
        for(const PhaseShifterControl * shifter : controls_.phase_shifters_reserved()) {
            trafos.push_back(shifter->trafo());
            with_column.push_back(shifter->solves_shift() ? 1 : 0);
        }
        system.set_phase_controllers(trafos, with_column);
    }
    std::vector<BranchControl::RatioGroupDecl> groups;
    for(const auto & g : controls_.ratio_groups()) {
        BranchControl::RatioGroupDecl d;
        d.bus_solver = g.bus;
        d.target_vm = g.target_vm;
        d.trafos = g.trafos;
        d.solved = g.solved;
        groups.push_back(d);
    }
    system.set_ratio_groups(groups);
    std::vector<ShuntControl::GroupDecl> shunt_groups;
    for(const auto & g : controls_.shunt_groups()) {
        ShuntControl::GroupDecl d;
        d.bus_solver = g.bus;
        d.target_vm = g.target_vm;
        d.controller_buses = g.controller_buses;
        d.shunts = g.shunts;
        d.solved = g.solved;
        shunt_groups.push_back(d);
    }
    system.set_shunt_groups(shunt_groups);
    // the buses whose units share the slack inside the Newton
    const SlackShareControl * share = controls_.slack_share();
    system.set_slack_participant_buses(share != nullptr ? share->buses() : std::vector<int>());
}

template<class LinearSolver, class NRSystem>
void NROuterInner<LinearSolver, NRSystem>::apply_controls()
{
    NRSystem & system = algo_.system();
    // what the loops changed outside the injection: the hvdc lines' regimes
    const std::vector<int> regimes = controls_.hvdc_regimes();
    if(!regimes.empty()) system.set_hvdc_status_override(regimes, HvdcRegimeControl::KEEP);
    // ... and the idle standby SVCs switched on (a release is never undone in a solve)
    const std::vector<real_type> svc_target_vm = controls_.svc_target_vm();
    if(!svc_target_vm.empty()) system.release_held_svcs(svc_target_vm);
    // the voltage controllers a loop holds (none: the plan's own state)
    system.set_held_voltage_controllers(controls_.held_q());
    // the phase taps a loop moved, then the shifts it lets the Newton solve for
    BranchControl * phase = system.branch_control();
    if(phase != nullptr) {
        for(const auto & ts : controls_.phase_shifters()) {
            if(ts.second->tap_moved()) phase->set_tap(ts.first, ts.second->requested_tap());
        }
        for(const auto & ts : controls_.phase_shifters()) {
            if(ts.second->requested_control() >= 0) phase->set_control_on(ts.first, ts.second->requested_control() == 1);
        }
        // the ratio taps (a move once), then the voltage controls
        for(const auto & tr : controls_.ratio_taps()) {
            int position;
            if(tr.second->take_tap(position)) phase->set_ratio_tap(tr.first, position);
        }
        for(const auto & tr : controls_.ratio_taps()) {
            if(tr.second->requested_control() >= 0) phase->set_ratio_control_on(tr.first, tr.second->requested_control() == 1);
        }
    }
    // the shunt sections (a switch once), then the voltage controls
    ShuntControl * shunt = system.shunt_control();
    if(shunt != nullptr) {
        std::vector<int> counts;
        for(const auto & bc : controls_.shunt_controllers()) {
            if(bc.second->take_sections(counts)) shunt->set_sections(bc.first, counts);
        }
        for(const auto & bc : controls_.shunt_controllers()) {
            if(bc.second->requested_control() >= 0) shunt->set_control_on(bc.first, bc.second->requested_control() == 1);
        }
    }
    // the switchable buses: PV (pinned) unless a loop made them PQ, a caller's on top
    pinned_ = controls_.pinned_buses();
    system.set_pv_pinned_buses(pinned_);
    // the magnitudes a loop reset: set (robust mode), or reached within the first step (a
    // bus back to PV at its set-point), in the order they were asked for
    std::vector<int> buses;
    std::vector<real_type> vm;
    std::vector<char> lift;
    controls_.take_pending_vm(buses, vm, lift);
    for(std::size_t k = 0; k < buses.size(); ++k) {
        const std::vector<int> b(1, buses[k]);
        const std::vector<real_type> v(1, vm[k]);
        if(lift[k]) system.set_vm_lift_at(b, v);
        else system.set_vm_at(b, v);
    }
    // the units' weights in the Newton's share of the slack, normalised; none: the reference
    // bus takes it all
    if(system.has_multi_slack()) {
        RealVect weights = RealVect::Zero(nb_bus_);
        const SlackShareControl * share = controls_.slack_share();
        const real_type total = share != nullptr ? share->total_weight() : 0.;
        if(total > 0.) {
            for(const auto & unit : share->units()) weights(unit.bus_solver) += unit.weight / total;
        } else if(ref_bus_ >= 0 && ref_bus_ < nb_bus_) {
            weights(ref_bus_) = 1.;
        }
        system.set_slack_weights(weights);
    }
}

}  // namespace ls2g

#endif  // NR_OUTER_INNER_H
