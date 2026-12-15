// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef OUTER_LOOP_ALGO_H
#define OUTER_LOOP_ALGO_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "BaseAlgo.hpp"
#include "outer_loop/BaseOuterLoop.hpp"
#include "outer_loop/OuterLoopDriver.hpp"

namespace ls2g {

/**
 * OpenLoadFlow's outer loops around an algorithm it wraps (the NROuter_* family wraps a
 * single-slack Newton-Raphson, see NROuterInner).
 *
 * The driver is OpenLoadFlow's AcloadFlowEngine.run (v2.3.0):
 *   1. keep the loops whose is_needed holds and initialize them, in order;
 *   2. first solve; the loops only run if it converged;
 *   3. passes over the loops: each one repeats check(), re-solving after every UNSTABLE
 *      result, until it is stable, a solve fails or the iteration cap is reached. A pass
 *      stops before the loop that was the last one to be unstable (every other loop has
 *      then been checked since its change); passes repeat while one added Newton
 *      iterations;
 *   4. FAILED stops everything;
 *   5. the unrealistic-voltage check runs on every solve, or -- in robust mode -- only
 *      from the end of the last loop able to fix an unrealistic state;
 *   6. cleanup() in reverse order.
 *
 * Between two solves the inner algorithm keeps its state: voltages, controllers, the
 * sparsity of J and its factorization; a loop edits values only (the private Sbus copy,
 * ...), and the next solve refactorizes on its first iteration. The sparsity holds the
 * union of what every loop declared, so a whole solve is one symbolic analysis.
 *
 * `Inner` is what the driver needs from the algorithm beyond BaseAlgo's interface (see
 * NROuterInner, the one there is): algo() (the wrapped BaseAlgo, of type Inner::Algo),
 * controls() (the OuterControls the loops reserve and act through), begin(), setup(...,
 * declare), newton(), finalize(), request_rebuild(), apply_controls(), fill_context(),
 * vm_unknown(), and the phase_tap / ratio_tap / shunt_sections results. Everything else
 * BaseAlgo declares is forwarded to algo(), and the results of each solve are copied back
 * into this object, which is what LSGrid reads.
 *
 * The loop list is the grid's (LSGrid::add_outer_loop), handed over before each solve
 * through set_outer_loops; the algorithm runs clones of it.
 */
namespace detail {
    // an inner driver that can become a copy of another (NROuterInner::clone_from); one that
    // cannot -- a plugin's own driver -- makes OuterLoopAlgo::clone decline
    template<class I>
    auto outer_inner_clone_from(I & to, const I & from, int) -> decltype(to.clone_from(from), true) {
        to.clone_from(from);
        return true;
    }
    template<class I>
    bool outer_inner_clone_from(I &, const I &, long) { return false; }
}  // namespace detail

template<class Inner>
class OuterLoopAlgo final : public BaseAlgo
{
public:
    OuterLoopAlgo() noexcept : BaseAlgo(true) {}
    ~OuterLoopAlgo() noexcept override = default;

    // the wrapped algorithm (the bindings reach the Newton's own parameters through it)
    Inner & inner() { return inner_; }
    const Inner & inner() const { return inner_; }

    // ----- outer loops -----------------------------------------------------------

    bool supports_outer_loops() const noexcept override { return true; }

    void set_outer_loops(const std::vector<std::shared_ptr<const BaseOuterLoop> > & loops,
                         const OuterLoopDriverParams & driver) override {
        // the grid's driver parameters; whether to resume is this algorithm's own
        check_driver_params(driver);
        const bool resume = params_.resume_outer_state;
        params_ = driver;
        params_.resume_outer_state = resume;
        std::vector<std::string> signature;
        signature.reserve(loops.size());
        for(const auto & loop : loops) signature.push_back(_signature(*loop));
        if(signature == signature_) return;  // same list: keep the loops (and the sparsity)
        loops_.clear();
        in_last_solve_.clear();
        has_carry_ = false;  // new loops: nothing to resume from
        loops_.reserve(loops.size());
        for(const auto & loop : loops) loops_.push_back(loop->clone());
        signature_ = signature;
        // what the loops reserve is part of the sparsity: rebuild it on the next solve
        inner_.request_rebuild();
    }

    void set_outer_row_view(const OuterRowView * row) override { row_ = row; }

    // A copy (see BaseAlgo::clone): the Newton, its system and its analysis (NRAlgo::
    // clone_from), the driver's parameters and clones of the loops. The loops' controls are
    // built anew and declare in the copy's first solve; nothing of this algorithm's last
    // solve is resumed (a new algorithm's state: get_outer_end_state is empty until it
    // solves). Not bound to a grid, nor to a row view. Null with an inner driver that has no
    // clone_from (a plugin's own): the caller then makes a new algorithm, as BaseAlgo says.
    std::unique_ptr<BaseAlgo> clone() const override {
        std::unique_ptr<OuterLoopAlgo> res(new OuterLoopAlgo());
        if(!detail::outer_inner_clone_from(res->inner_, inner_, 0)) return nullptr;
        res->params_ = params_;
        res->signature_ = signature_;
        res->loops_.reserve(loops_.size());
        for(const auto & loop : loops_) res->loops_.push_back(loop->clone());
        // what the last solve published (get_V, ...), as NRAlgo::clone_from does
        res->n_ = n_;
        res->V_ = V_;
        res->Vm_ = Vm_;
        res->Va_ = Va_;
        res->nr_iter_ = nr_iter_;
        res->err_ = err_;
        res->mis_bus_ = mis_bus_;
        res->ybus_v_ = ybus_v_;
        res->_solver_control = _solver_control;
        return std::unique_ptr<BaseAlgo>(std::move(res));
    }
    OuterLoopStats get_outer_loop_stats() const override { return stats_; }

    void get_outer_end_state(OuterEndState & out) const override;
    std::shared_ptr<const OuterResumePoint> get_outer_resume_point() const override;
    OuterControlLayout get_outer_control_layout() const override {
        OuterControlLayout out;
        inner_.control_layout(out);
        return out;
    }

    const OuterLoopDriverParams & get_driver_params() const { return params_; }
    // a grid solving with this algorithm hands its own over before each solve (set_outer_loops)
    void set_driver_params(const OuterLoopDriverParams & params) {
        check_driver_params(params);
        params_ = params;
    }

    // ----- PV / PQ relabelling at constant sparsity --------------------------------
    // A caller (a batch's generator contingencies) and the loops may both reserve
    // switchable buses: the controls hold the caller's next to the loops' own.
    void set_switchable_vm_buses(const std::vector<int> & solver_bus_ids) override {
        // they become bus controls at the next reservation, which a new set requires
        if (inner_.controls().set_caller_switchable(solver_bus_ids)) inner_.request_rebuild();
        inner_.algo().set_switchable_vm_buses(solver_bus_ids);
    }
    void set_pv_pinned_buses(const std::vector<int> & solver_bus_ids) override {
        inner_.controls().set_caller_pinned(solver_bus_ids);
    }
    // the fallback stays on whatever a caller asks: a value edit between two solves may
    // shrink a pivot the fixed pivot sequence then finds at zero (see NROuterInner)
    void set_refactor_fallback(bool /*val*/) override {}

    // ----- AlgoConfig: the inner algorithm's parameters, then whether to resume --------
    // int_params:  [the Newton's 5], resume_outer_state
    // real_params: [the Newton's 7]
    // The driver's OpenLoadFlow parameters are the grid's (LSGrid::set_outer_loop_driver_params),
    // handed over with the loops before each solve: not part of the algorithm's configuration.
    AlgoConfig get_config() const override {
        AlgoConfig cfg = inner_.algo().get_config();
        cfg.int_params.push_back(params_.resume_outer_state ? 1 : 0);
        return cfg;
    }

    void set_config(const AlgoConfig & cfg) override {
        // a config of a plain NR_* (shorter) leaves the flag as it is; the inner algorithm
        // validates its own part before writing anything
        const std::size_t nb_inner = inner_.algo().get_config().int_params.size();
        inner_.algo().set_config(cfg);
        if(cfg.int_params.size() > nb_inner) params_.resume_outer_state = cfg.int_params[nb_inner] != 0;
    }

    // ----- powerflow -------------------------------------------------------------

    bool compute_pf(
        const EigenRefConstCplxSpMat     & Ybus,
        const Eigen::Ref<const CplxVect> & V,
        const Eigen::Ref<const CplxVect> & Sbus,
        const Eigen::Ref<const IntVect>  & slack_ids,
        const Eigen::Ref<const RealVect> & slack_weights,
        const Eigen::Ref<const IntVect>  & pv,
        const Eigen::Ref<const IntVect>  & pq,
        int                              max_iter,
        real_type                        tol
    ) override;

    void reset() override {
        BaseAlgo::reset();
        inner_.algo().reset();
        has_carry_ = false;
        err_ = inner_.algo().get_error();
        stats_.clear();
    }

    void set_lsgrid(const LSGrid * gridmodel) override {
        BaseAlgo::set_lsgrid(gridmodel);
        inner_.algo().set_lsgrid(gridmodel);
    }

    // ----- forwarded to the inner algorithm ------------------------------------------

    // the wrapped algorithm's capabilities, as constants too (see BaseAlgo's capability flags)
    static constexpr bool SUPPORTS_HVDC_DROOP = Inner::Algo::SUPPORTS_HVDC_DROOP;
    static constexpr bool SUPPORTS_REMOTE_VOLTAGE_CONTROL = Inner::Algo::SUPPORTS_REMOTE_VOLTAGE_CONTROL;
    static constexpr bool FILLS_BUS_MISMATCH = Inner::Algo::FILLS_BUS_MISMATCH;
    // the Newton's own sharing (NROuterDist_*: by weight, NROuter_*: the reference bus);
    // what the DistributedSlack loop moves on top is the loop's to report
    static constexpr bool DISTRIBUTES_SLACK = Inner::Algo::DISTRIBUTES_SLACK;
    bool supports_hvdc_droop() const noexcept override { return SUPPORTS_HVDC_DROOP; }
    bool supports_remote_voltage_control() const noexcept override { return SUPPORTS_REMOTE_VOLTAGE_CONTROL; }
    bool fills_bus_mismatch() const noexcept override { return FILLS_BUS_MISMATCH; }
    bool distributes_slack() const noexcept override { return DISTRIBUTES_SLACK; }

    EigenRefConstRealSpMat get_J() const override { return inner_.algo().get_J(); }
    IntVect get_theta_to_J_col_python() const override { return inner_.algo().get_theta_to_J_col_python(); }
    IntVect get_vm_to_J_col_python()    const override { return inner_.algo().get_vm_to_J_col_python(); }
    IntVect get_q_to_J_col_python()     const override { return inner_.algo().get_q_to_J_col_python(); }
    IntVect get_p_to_J_row_python()     const override { return inner_.algo().get_p_to_J_row_python(); }
    IntVect get_q_to_J_row_python()     const override { return inner_.algo().get_q_to_J_row_python(); }
    IntVect get_p_buses_python()        const override { return inner_.algo().get_p_buses_python(); }
    IntVect get_p_rows_python()         const override { return inner_.algo().get_p_rows_python(); }
    IntVect get_q_buses_python()        const override { return inner_.algo().get_q_buses_python(); }
    IntVect get_q_rows_python()         const override { return inner_.algo().get_q_rows_python(); }
    IntVect get_theta_buses_python()    const override { return inner_.algo().get_theta_buses_python(); }
    IntVect get_theta_cols_python()     const override { return inner_.algo().get_theta_cols_python(); }
    IntVect get_vm_buses_python()       const override { return inner_.algo().get_vm_buses_python(); }
    IntVect get_vm_cols_python()        const override { return inner_.algo().get_vm_cols_python(); }

    RealVect  get_controller_q()       const override { return inner_.algo().get_controller_q(); }
    IntVect   get_controller_kind()    const override { return inner_.algo().get_controller_kind(); }
    IntVect   get_controller_elem_id() const override { return inner_.algo().get_controller_elem_id(); }
    IntVect   get_controller_q_col()   const override { return inner_.algo().get_controller_q_col(); }
    IntVect   get_group_v_row()        const override { return inner_.algo().get_group_v_row(); }
    OrderingConstraints get_ordering_constraints() const override { return inner_.algo().get_ordering_constraints(); }
    int       get_slack_col()          const override { return inner_.algo().get_slack_col(); }
    // 0 after a solve: a distributed-slack Newton's share is in the units' targets (see
    // _fold_slack_share), and a single-slack one has none
    real_type get_slack_absorbed()     const override { return inner_.published_slack_absorbed(); }

    // the inner algorithm's timers, over every solve of the last compute_pf, with the
    // driver's total
    TimerJac get_timers_jacobian() const override {
        TimerJac res = inner_.algo().get_timers_jacobian();
        res.timer_total_nr_ = timer_total_nr_;
        return res;
    }
    LinearSolverStats get_linear_solver_stats() const override { return inner_.algo().get_linear_solver_stats(); }

    bool supports_bus_masking() const override { return inner_.algo().supports_bus_masking(); }
    bool supports_jacobian() const override { return inner_.algo().supports_jacobian(); }
    void refresh_J_at_solution() override { inner_.algo().refresh_J_at_solution(); }
    bool refactorize_J_at_solution() override { return inner_.algo().refactorize_J_at_solution(); }
    bool solve_J_transpose(Eigen::Ref<RealMat> B) override { return inner_.algo().solve_J_transpose(B); }
    // the inner Newton's, plus how the loops' last state changes the way gen_p reaches it
    void get_adjoint_solve_info(const std::vector<int> & vm_buses, AdjointSolveInfo & out) const override;
    void set_masked_buses(const std::vector<int> & solver_bus_ids) override { inner_.algo().set_masked_buses(solver_bus_ids); }
    void set_may_mask_voltage_control(bool val) override { inner_.algo().set_may_mask_voltage_control(val); }
    bool supports_tripped_hvdc_lines() const override { return inner_.algo().supports_tripped_hvdc_lines(); }
    void set_tripped_hvdc_lines(const std::vector<int> & hvdc_ids) override { inner_.algo().set_tripped_hvdc_lines(hvdc_ids); }
    bool supports_tripped_voltage_controllers() const override { return inner_.algo().supports_tripped_voltage_controllers(); }
    void set_may_trip_voltage_controllers(bool val) override { inner_.algo().set_may_trip_voltage_controllers(val); }
    void set_tripped_voltage_controllers(const std::vector<int> & controllers) override {
        inner_.algo().set_tripped_voltage_controllers(controllers);
    }
    void set_voltage_control_v_set(const Eigen::Ref<const RealVect> & v_set) override { inner_.algo().set_voltage_control_v_set(v_set); }
    bool supports_pv_pinning() const override { return inner_.algo().supports_pv_pinning(); }
    void set_start_polar_cache(bool val) override { inner_.algo().set_start_polar_cache(val); }

    bool supports_cpf() const noexcept override { return inner_.algo().supports_cpf(); }
    bool cpf_tangent(const Eigen::Ref<const CplxVect> & dir_solver, RealVect & z) override {
        const bool res = inner_.algo().cpf_tangent(dir_solver, z);
        if(!res) err_ = inner_.algo().get_error();
        return res;
    }
    void cpf_predict(const Eigen::Ref<const RealVect> & z, real_type coeff, CplxVect & V_pred) const override {
        inner_.algo().cpf_predict(z, coeff, V_pred);
    }
    bool cpf_refactorize_at_current() override {
        const bool res = inner_.algo().cpf_refactorize_at_current();
        if(!res) err_ = inner_.algo().get_error();
        return res;
    }

private:
    // the inner solve from the current state, then its results copied here and, if asked,
    // the unrealistic-voltage check. Returns whether the solve is usable by the loops.
    bool _solve(int max_iter, real_type tol, bool & need_init, bool check_unrealistic);
    // the loops' reservations, on a rebuild of the topology (see Inner::setup)
    void _declare();
    // the slack a distributed-slack Newton shared, moved into the units' targets (see the .tpp)
    void _fold_slack_share();
    // Ybus_ = Ybus (see compute_pf)
    void _copy_ybus(const EigenRefConstCplxSpMat & Ybus);
    // OuterContext on the algorithm's current state
    OuterContext _context();
    // resuming: the taps and sections the solve resumed from settled on, asked of the controls
    // before the loops initialize (one place for every loop that moves them)
    void _apply_positions(const OuterEndState & from);
    // resuming: the voltages of the solve resumed from (in V_, Va_, Vm_), which the loops read
    // before the first solve of this one, moved to this solve's solver labelling when a topology
    // change since gave the buses other ids. `bus_grid` is the grid bus of each solver bus of
    // that solve, `V` this solve's start, for a bus that one did not have
    void _relabel_voltages(const std::vector<int> & bus_grid, const Eigen::Ref<const CplxVect> & V);

    // the loop's name and its parameters, exactly: the only way to tell a loop from the one
    // already held (parameters are set at construction), so a decimal rendering, which loses
    // anything below its last digit, will not do
    static std::string _signature(const BaseOuterLoop & loop) {
        std::ostringstream res;
        res << loop.name() << std::hexfloat;
        const AlgoConfig params = loop.get_params();
        for(int v : params.int_params) res << '|' << v;
        for(double v : params.real_params) res << '|' << v;
        return res.str();
    }

    Inner inner_;

    std::vector<std::unique_ptr<BaseOuterLoop> > loops_;
    // which of loops_ took part in the last solve (OpenLoadFlow's isNeeded): a loop left out
    // was not initialized and still holds an earlier solve's state, which the adjoint of this
    // one must not read
    std::vector<char> in_last_solve_;
    std::vector<std::string> signature_;
    OuterLoopDriverParams params_;
    OuterLoopStats stats_;
    int total_nr_iterations_ = 0;
    bool unrealistic_ = false;

    // private copies the loops edit; the inner algorithm reads Sbus_ and Ybus_ through a
    // pointer, so they must not move during a solve (they are only reassigned before setup)
    CplxVect Sbus_;
    CplxVect Sbus_init_;
    CplxVect Sbus_target_;  // see OuterInjections::Sbus_target
    Eigen::SparseMatrix<cplx_type> Ybus_;  // the grid's, its values patched by the phase shifters
    // what the Newton is handed: the reference slack bus alone, and the other slack buses
    // with the PV ones (see compute_pf)
    IntVect slack_ref_;
    IntVect pv_with_slack_;
    RealVect controller_q_;  // the context's copy, refreshed with it
    int slack_bus_ = -1;     // solver id of the slack bus of the current solve
    const OuterRowView * row_ = nullptr;  // the caller's, see set_outer_row_view
    // a row resuming from another solve (OuterRowView::resume_from): it ran the same loops
    // (throws otherwise), and its units start from the targets they moved
    void _check_loop_names(const OuterResumePoint & from) const;
    void _take_targets(const OuterResumePoint & from);

    // whether the last solve converged, so that another may resume from it -- from its end
    // state (get_outer_end_state), read off the loops and the controls when needed, and from
    // what of it depends on the row it ran on, read at its end: the grid bus of each of its
    // solver buses, and the input of each unit a loop moved (OuterResumePoint::gen_input_p)
    bool has_carry_ = false;
    std::vector<int> last_bus_grid_;
    // indexed by slack_redistribution::UnitKind
    std::vector<real_type> last_input_p_[4];
    // a solve resuming from the algorithm's own last one: that one's end state, read before
    // this solve resets the controls and the injections that hold it
    OuterEndState own_state_;
    // the units the last solve's distributed-slack Newton gave no share to although they may
    // carry a weight: every one off the reference bus when no loop handed it units
    // (_record_newton_unshared, reported by get_outer_end_state)
    // indexed by slack_redistribution::UnitKind
    std::vector<int> newton_unshared_[4];
    void _record_newton_unshared();
    OuterInjections injections_;  // what the loops inject; kept after the solve for its results
    OuterSolveCache solve_cache_;  // what the loops share, emptied at each solve (see _context)
};

#include "OuterLoopAlgo.tpp"

}  // namespace ls2g

#endif  // OUTER_LOOP_ALGO_H
