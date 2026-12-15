// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef NR_ALGO_H
#define NR_ALGO_H

#include <algorithm>
#include <cassert>
#include <cmath>     // std::isfinite (policy parameter validation)
#include <sstream>
#include <stdexcept>
#include <type_traits>  // std::integral_constant (refactorize_J_at_solution)
#include <typeinfo>     // typeid (clone)

#include "BaseAlgo.hpp"
#include "NRSystem.hpp"
#include "ScalingPolicies.hpp"
#include "RefactorPolicies.hpp"
#include "linear_solvers/LinearSolverStats.hpp"
#include "linear_solvers/LinearSolverPolicy.hpp"

namespace ls2g {
  
/**
 * Unified Newton-Raphson solver parameterised by LinearSolver and NRSystem.
 *
 * NRSystem is either MultiSlackNRSystem (distributed slack, lag=1) or
 * SingleSlackNRSystem (traditional single slack, lag=0).
 *
 * Step-scaling and refactorization strategies are runtime-configurable enums,
 * not template parameters, so the same binary can switch strategy at run time.
 *
 * A solve is four public steps -- begin_solve, setup, newton, finalize -- that compute_pf
 * runs in sequence. A driver around the Newton (the outer loops, see OuterLoopAlgo and
 * NROuterInner) runs them itself: newton again between its loops, from the state the
 * previous call left, the system edited by value in between.
 */
template<class LinearSolver, class NRSystem>
class NRAlgo : public BaseAlgo
{
public:
    NRAlgo() noexcept :
        BaseAlgo(true),
        need_factorize_(true),
        scaling_policy_(create_scaling_policy<NRSystem>(ScalingPolicyType::NoScaling)),
        refactor_policy_(RefactorPolicyType::AlwaysRefactor),
        max_dVa_(static_cast<real_type>(0.5)),
        max_dVm_(static_cast<real_type>(0.1)),
        ls_c_(static_cast<real_type>(1e-4)),
        ls_rho_(static_cast<real_type>(0.5)),
        ls_max_iter_(10),
        iw_mu_min_(static_cast<real_type>(1e-4)),
        iw_mu_max_(static_cast<real_type>(1.0)),
        refactor_every_n_(4),
        timer_dSbus_(0.),
        timer_fillJ_(0.),
        timer_Va_Vm_(0.),
        timer_pre_proc_(0.),
        timer_scale_(0.),
        timer_mismatch_(0.) {}

    ~NRAlgo() noexcept override = default;

    // Both SingleSlackNRSystem and MultiSlackNRSystem include the Hvdc
    // extension (see NRSystem.hpp), so every NRAlgo instantiation supports
    // the angle-droop ("AC emulation") equations regardless of NRSystem.
    static constexpr bool SUPPORTS_HVDC_DROOP = true;
    bool supports_hvdc_droop() const noexcept override { return SUPPORTS_HVDC_DROOP; }

    // Both SingleSlackNRSystem and MultiSlackNRSystem also include the
    // VoltageControl extension (remote gen / SVC regulation), so every
    // NRAlgo instantiation supports it regardless of NRSystem.
    static constexpr bool SUPPORTS_REMOTE_VOLTAGE_CONTROL = true;
    bool supports_remote_voltage_control() const noexcept override { return SUPPORTS_REMOTE_VOLTAGE_CONTROL; }

    // the NRSystem fills BaseAlgo::mis_bus_ directly (set_mismatch_buffers), on
    // every residual evaluation -- the last of which is at the voltage returned
    static constexpr bool FILLS_BUS_MISMATCH = true;
    bool fills_bus_mismatch() const noexcept override { return FILLS_BUS_MISMATCH; }

    // MultiSlackNRSystem distributes the slack, SingleSlackNRSystem (NRSing_*) does not
    static constexpr bool DISTRIBUTES_SLACK = NRSystem::HAS_MULTI_SLACK;
    bool distributes_slack() const noexcept override { return DISTRIBUTES_SLACK; }

    // ----- Jacobian accessor ---------------------------------------------------

    Eigen::Ref<const Eigen::SparseMatrix<real_type>> get_J() const override {
        return _system.J();
    }

    Eigen::SparseMatrix<real_type> get_J_python() const {
        Eigen::SparseMatrix<real_type> res = get_J();
        return res;
    }

    // ----- column (unknown) -> bus-id converters (NR-only) ---------------------
    // bus_id -> Jacobian column of that bus' theta / vm / q unknown (-1 if none).
    // Only meaningful after a topology has been initialised (i.e. after at least
    // one compute_pf), same lifetime as get_J.
    IntVect get_theta_to_J_col_python() const override { return _to_intvect(_system.theta_to_J_col()); }
    IntVect get_vm_to_J_col_python()    const override { return _to_intvect(_system.vm_to_J_col()); }
    IntVect get_q_to_J_col_python()     const override { return _to_intvect(_system.q_to_J_col()); }

    // ----- row (equation) -> bus-id converters (NR-only) -----------------------
    // bus_id -> Jacobian row of that bus' P / Q mismatch equation (-1 if none).
    // Same lifetime / semantics as the *_to_J_col converters above.
    IntVect get_p_to_J_row_python() const override { return _to_intvect(_system.p_to_J_row()); }
    IntVect get_q_to_J_row_python() const override { return _to_intvect(_system.q_to_J_row()); }

    // ----- compact (bus, row/col) registration pair lists (NR-only) ------------
    // Row/col counterpart of the *_to_J_col / *_to_J_row bus-keyed maps above,
    // but preserving every registration (see NRSystem::p_buses() etc.).
    IntVect get_p_buses_python()     const override { return _to_intvect(_system.p_buses()); }
    IntVect get_p_rows_python()      const override { return _to_intvect(_system.p_rows()); }
    IntVect get_q_buses_python()     const override { return _to_intvect(_system.q_buses()); }
    IntVect get_q_rows_python()      const override { return _to_intvect(_system.q_rows()); }
    IntVect get_theta_buses_python() const override { return _to_intvect(_system.theta_buses()); }
    IntVect get_theta_cols_python()  const override { return _to_intvect(_system.theta_cols()); }
    IntVect get_vm_buses_python()    const override { return _to_intvect(_system.vm_buses()); }
    IntVect get_vm_cols_python()     const override { return _to_intvect(_system.vm_cols()); }

    // ----- VoltageControl (remote gen + SVC) converged results -----------------
    RealVect get_controller_q()       const override { return _system.controller_q(); }
    IntVect  get_controller_kind()    const override { return _system.controller_kind(); }
    IntVect  get_controller_elem_id() const override { return _system.controller_elem_id(); }
    IntVect  get_controller_q_col()   const override { return _system.controller_q_col(); }
    IntVect  get_group_v_row()        const override { return _system.group_v_row(); }
    OrderingConstraints get_ordering_constraints() const override { return _system.ordering_constraints(); }
    int      get_slack_col()          const override { return _system.slack_col(); }
    real_type get_slack_absorbed()    const override { return _system.slack_absorbed(); }

    // ----- timers --------------------------------------------------------------

    TimerJac get_timers_jacobian() const override
    {
        const LinearSolverStats lsstats = detail::get_stats_impl(_linear_solver, 0);
        TimerJac res;
        res.timer_Fx_         = timer_Fx_;
        res.timer_solve_      = lsstats.timer_solve_;
        res.timer_factor_     = lsstats.timer_factor_;
        res.timer_refactor_   = lsstats.timer_refactor_;
        res.timer_initialize_ = lsstats.timer_initialize_;
        res.timer_check_      = timer_check_;
        res.timer_dSbus_      = timer_dSbus_;
        res.timer_fillJ_      = timer_fillJ_;
        res.timer_Va_Vm_      = timer_Va_Vm_;
        res.timer_pre_proc_   = timer_pre_proc_;
        res.timer_scale_      = timer_scale_;
        res.timer_mismatch_   = timer_mismatch_;
        res.timer_total_nr_   = timer_total_nr_;
        return res;
    }

    // Per-call counters and timings for the underlying linear solver (factor/refactor/
    // analyze/solve counts, refactor-failure and fallback-factor counts if the wrapped
    // LinearSolver tracks them -- see LinearSolverPolicy/RefactorRetryLinearSolver).
    // Returns an all-zero LinearSolverStats if LinearSolver doesn't track any.
    LinearSolverStats get_linear_solver_stats() const override {
        return detail::get_stats_impl(_linear_solver, 0);
    }

    // ----- powerflow -----------------------------------------------------------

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

    void reset() override;

    // ----- a solve, step by step ------------------------------------------------
    // What compute_pf runs, exposed for a driver that solves several times per solve
    // (the outer loops, see NROuterInner). Between two newton calls the system keeps
    // its state, its sparsity and its factorization; edit it by value only.

    // A new solve: clears the error and the timers. False if the algorithm cannot run.
    bool begin_solve() {
        if (!is_linear_solver_valid()) return false;
        reset_timer();
        err_ = ErrorType::NoError;
        return true;
    }

    // Decide whether the topology changed, point the system at this solve's Ybus / V /
    // Sbus and, only if it changed, rebuild the ledger and the sparsity of J.
    // `before_init_topology()` is called on a rebuild only, right before the system claims
    // its rows / columns in the ledger: the last moment to change what it reserves (eg
    // set_switchable_vm_buses). `need_init` tells newton whether the linear solver must
    // analyze. False if the linear solver could not be reset (err_ says why).
    template<class BeforeInitTopology>
    bool setup(const EigenRefConstCplxSpMat     & Ybus,
               const Eigen::Ref<const CplxVect> & V,
               const Eigen::Ref<const CplxVect> & Sbus,
               const Eigen::Ref<const IntVect>  & slack_ids,
               const Eigen::Ref<const RealVect> & slack_weights,
               const Eigen::Ref<const IntVect>  & pv,
               const Eigen::Ref<const IntVect>  & pq,
               bool                             & need_init,
               BeforeInitTopology               && before_init_topology);

    // The Newton iterations, from whatever state the system holds. Always factorizes on
    // its first iteration: analyze + factorize if `need_init`, factorize if asked
    // (request_factorize), refactorize otherwise.
    bool newton(int max_iter, real_type tol, bool need_init);

    // Publish the voltages (get_V, ...) and fold the system's timers.
    void finalize();

    // Rebuild the topology (ledger, sparsity of J, symbolic analysis) on the next setup,
    // eg because what a driver reserves in it changed.
    void request_rebuild() { need_factorize_ = true; }

    // Factorize (numerically, the symbolic analysis kept) instead of refactorizing on the
    // first iteration of the next newton, eg because the values of J changed in a way the
    // pivot sequence of the last factorization should not be trusted with. A rebuild
    // (request_rebuild) already does more, and clears it.
    void request_factorize() { need_numeric_factorize_ = true; }

    // The system the Newton solves, for a driver editing it between two newton calls.
    NRSystem & system() { return _system; }
    const NRSystem & system() const { return _system; }

    // ----- copies (BaseAlgo::clone) --------------------------------------------
    std::unique_ptr<BaseAlgo> clone() const override {
        // a class deriving from this one would be sliced: it declines, as BaseAlgo does
        if (typeid(*this) != typeid(NRAlgo)) return nullptr;
        std::unique_ptr<NRAlgo> res(new NRAlgo());
        res->clone_from(*this);
        return std::unique_ptr<BaseAlgo>(std::move(res));
    }

    // This algorithm becomes a copy of `other` (see BaseAlgo::clone): its settings, and, if
    // its linear solver can share an analysis (LinearSolverPolicy::clone_from), the system
    // `other` built and the analysis, so that the next solve skips both. Otherwise the next
    // solve rebuilds, as a new algorithm's first does. Not bound to a grid (set_lsgrid).
    //
    // The copied system holds the declarations `other`'s outer-loop controls made. A driver
    // whose controls are new (NROuterInner) declares again in the next setup's callback,
    // which compares them with the copied ones: the same, the copy stands; else it rebuilds.
    void clone_from(const NRAlgo & other);

    // ----- bus masking ---------------------------------------------------------
    bool supports_bus_masking() const override { return true; }
    bool supports_jacobian() const override { return true; }

    // see BaseAlgo::refresh_J_at_solution. _system holds the converged V (apply_step
    // wrote it, and the final mismatch_into read it back), so re-deriving the
    // intermediate quantities and re-filling J evaluates it exactly there. The masked
    // / pinned identity rows are re-applied by fill_J as usual, so the refreshed J
    // still describes the system this row actually solved.
    void refresh_J_at_solution() override {
        _system.fill_internal_variables();
        _system.fill_J();
    }

    void get_adjoint_solve_info(const std::vector<int> & vm_buses, AdjointSolveInfo & out) const override {
        out.clear();
        out.pinned_buses = _system.pv_pinned_buses();
        std::sort(out.pinned_buses.begin(), out.pinned_buses.end());   // looked up by bisection
        _system.groups_without_v_set(out.vset_lost_groups);             // in group order already
        out.vm_col_start.push_back(0);
        for (int bus : vm_buses) {
            out.vm_col_bus.push_back(bus);
            _system.vm_column(bus, out.vm_col_row, out.vm_col_val);
            out.vm_col_start.push_back(static_cast<int>(out.vm_col_row.size()));
        }
    }

    // see BaseAlgo::refactorize_J_at_solution. Numeric only: the pattern is the one the
    // forward analyzed, and the next compute_pf factorizes on its first iteration anyway.
    bool refactorize_J_at_solution() override {
        return _refactorize_J_at_solution(std::integral_constant<bool, LinearSolver::CAN_SOLVE_TRANSPOSE>());
    }
    bool solve_J_transpose(Eigen::Ref<RealMat> B) override {
        return _solve_J_transpose(B, std::integral_constant<bool, LinearSolver::CAN_SOLVE_TRANSPOSE>());
    }

    void set_masked_buses(const std::vector<int> & solver_bus_ids) override {
        _system.set_masked_buses(solver_bus_ids);
    }
    void set_may_mask_voltage_control(bool val) override {
        _system.set_may_mask_voltage_control(val);
    }
    bool supports_tripped_hvdc_lines() const override { return true; }
    void set_tripped_hvdc_lines(const std::vector<int> & hvdc_ids) override { _system.set_tripped_hvdc_lines(hvdc_ids); }
    bool supports_tripped_voltage_controllers() const override { return true; }
    void set_may_trip_voltage_controllers(bool val) override { _system.set_may_trip_voltage_controllers(val); }
    void set_tripped_voltage_controllers(const std::vector<int> & controllers) override {
        _system.set_tripped_voltage_controllers(controllers);
    }
    void set_voltage_control_v_set(const Eigen::Ref<const RealVect> & v_set) override {
        _system.set_voltage_control_v_set(v_set);
    }
    void set_refactor_fallback(bool val) override {
        _linear_solver.set_refactor_fallback(val);
    }

    // ----- PV / PQ relabelling at constant sparsity -----------------------------
    bool supports_pv_pinning() const override { return true; }
    void set_switchable_vm_buses(const std::vector<int> & solver_bus_ids) override {
        _system.set_switchable_vm_buses(solver_bus_ids);
    }
    void set_pv_pinned_buses(const std::vector<int> & solver_bus_ids) override {
        _system.set_pv_pinned_buses(solver_bus_ids);
    }
    void set_start_polar_cache(bool val) override { _system.set_start_polar_cache(val); }
    
    // ----- continuation powerflow (CPF) ----------------------------------------
    // See BaseAlgo for the contract. Both operations are meaningful only right
    // after a converged compute_pf: they read the converged (Va, Vm) and the
    // factorization it left standing.
    bool supports_cpf() const noexcept override { return true; }

    bool cpf_tangent(const Eigen::Ref<const CplxVect> & dir_solver, RealVect & z) override {
        const Eigen::Index n = _system.J().rows();
        if(n <= 0){
            throw std::runtime_error("NRAlgo::cpf_tangent: no Jacobian is available -- a "
                                     "powerflow must have been solved first.");
        }
        if(dir_solver.size() != _system.Va().size()){
            std::ostringstream exc_;
            exc_ << "NRAlgo::cpf_tangent: the direction has " << dir_solver.size()
                 << " entries while the solver has " << _system.Va().size() << " buses.";
            throw std::runtime_error(exc_.str());
        }
        if(z.size() != n) z.resize(n);
        _system.cpf_rhs_into(z, dir_solver);
        // solve() reuses the standing factorization: no analyze, no refactorize.
        const ErrorType err = _linear_solver.solve(z);
        if(err != ErrorType::NoError){
            err_ = err;
            return false;
        }
        return true;
    }

    void cpf_predict(const Eigen::Ref<const RealVect> & z,
                     real_type coeff,
                     CplxVect & V_pred) const override {
        _system.cpf_predict_into(V_pred, z, coeff);
    }

    bool cpf_refactorize_at_current() override {
        if(_system.J().rows() <= 0){
            throw std::runtime_error("NRAlgo::cpf_refactorize_at_current: no Jacobian is "
                                     "available -- a powerflow must have been solved first.");
        }
        _system.fill_internal_variables();
        _system.fill_J();
        const ErrorType err = _linear_solver.refactorize(_system.J());
        if(err != ErrorType::NoError){
            err_ = err;
            return false;
        }
        return true;
    }

    // ----- scaling policy ------------------------------------------------------
    ScalingPolicyType get_scaling_policy_type()  const { return scaling_policy_->type(); }
    void set_scaling_policy(ScalingPolicyType t)  { 
        scaling_policy_ = create_scaling_policy<NRSystem>(t);
        update_scaling_policy_params<NRSystem>(
            scaling_policy_.get(),
            max_dVa_, max_dVm_,
            ls_c_, ls_rho_, ls_max_iter_,
            iw_mu_min_, iw_mu_max_
        );
    }

    // ----- policy parameter validation ----------------------------------------
    // These parameters reach the solver from two untrusted-ish directions: the
    // python setters below (exposed by `lightsim2grid.algorithm`, ie the
    // `newtonpf` entry point) and set_config(), which is fed by an AlgoConfig --
    // part of the serialized grid state, so it also arrives from a pickle or a
    // binary file. They must be validated on the way in: `refactor_every_n_` in
    // particular is used as `iter % refactor_every_n_` (see
    // should_refactor_policy), where 0 is an integer division by zero -- a
    // SIGFPE that kills the process instead of raising a catchable error.
    static int _checked_refactor_every_n(int v) {
        if (v < 1) {
            std::ostringstream exc_;
            exc_ << "NRAlgo: refactor_every_n must be >= 1, got " << v
                 << " (it is used as `iter % refactor_every_n`, so 0 would be a division by zero).";
            throw std::runtime_error(exc_.str());
        }
        return v;
    }
    static real_type _checked_in_0_1(real_type v, const char * name) {
        if (!std::isfinite(v) || (v <= 0.) || (v >= 1.)) {
            std::ostringstream exc_;
            exc_ << "NRAlgo: " << name << " must be a finite number in (0, 1), got " << v << ".";
            throw std::runtime_error(exc_.str());
        }
        return v;
    }
    static real_type _checked_positive(real_type v, const char * name) {
        if (!std::isfinite(v) || (v <= 0.)) {
            std::ostringstream exc_;
            exc_ << "NRAlgo: " << name << " must be a finite, strictly positive number, got " << v << ".";
            throw std::runtime_error(exc_.str());
        }
        return v;
    }
    static real_type _checked_finite(real_type v, const char * name) {
        if (!std::isfinite(v)) {
            std::ostringstream exc_;
            exc_ << "NRAlgo: " << name << " must be a finite number, got " << v << ".";
            throw std::runtime_error(exc_.str());
        }
        return v;
    }
    static real_type _checked_rgrowth_threshold(real_type v) {
        if (!std::isfinite(v) || v < 0.) {
            std::ostringstream exc_;
            exc_ << "NRAlgo: rgrowth_threshold must be a finite number >= 0, got " << v << ".";
            throw std::runtime_error(exc_.str());
        }
        return v;
    }
    static int _checked_non_negative(int v, const char * name) {
        if (v < 0) {
            std::ostringstream exc_;
            exc_ << "NRAlgo: " << name << " must be >= 0, got " << v << ".";
            throw std::runtime_error(exc_.str());
        }
        return v;
    }
    // An AlgoConfig stores the two policy enums as plain ints, and it can come from
    // a pickle or a binary file: an out-of-range value would be cast to the scoped
    // enum and then silently fall into a `default:` branch, quietly changing the
    // algorithm's behaviour AND round-tripping back out through get_config(). Reject
    // it instead. (create_scaling_policy() already throws on an unknown scaling type;
    // this makes the refactor side symmetric and gives a better message for both.)
    static RefactorPolicyType _checked_refactor_policy(int v) {
        if ((v < static_cast<int>(RefactorPolicyType::AlwaysRefactor)) ||
            (v > static_cast<int>(RefactorPolicyType::Chord))) {
            std::ostringstream exc_;
            exc_ << "NRAlgo: unknown refactorization policy " << v << " (expected "
                 << static_cast<int>(RefactorPolicyType::AlwaysRefactor) << " = AlwaysRefactor, "
                 << static_cast<int>(RefactorPolicyType::EveryN) << " = EveryN or "
                 << static_cast<int>(RefactorPolicyType::Chord) << " = Chord).";
            throw std::runtime_error(exc_.str());
        }
        return static_cast<RefactorPolicyType>(v);
    }
    static ScalingPolicyType _checked_scaling_policy(int v) {
        if ((v < static_cast<int>(ScalingPolicyType::NoScaling)) ||
            (v > static_cast<int>(ScalingPolicyType::Iwamoto))) {
            std::ostringstream exc_;
            exc_ << "NRAlgo: unknown step-scaling policy " << v << " (expected "
                 << static_cast<int>(ScalingPolicyType::NoScaling) << " = NoScaling, "
                 << static_cast<int>(ScalingPolicyType::MaxVoltageChange) << " = MaxVoltageChange, "
                 << static_cast<int>(ScalingPolicyType::LineSearch) << " = LineSearch or "
                 << static_cast<int>(ScalingPolicyType::Iwamoto) << " = Iwamoto).";
            throw std::runtime_error(exc_.str());
        }
        return static_cast<ScalingPolicyType>(v);
    }

    // MaxVoltageChange params
    real_type get_max_dVa() const { return max_dVa_; }
    void      set_max_dVa(real_type v) { max_dVa_ = _checked_positive(v, "max_dVa"); }
    real_type get_max_dVm() const { return max_dVm_; }
    void      set_max_dVm(real_type v) { max_dVm_ = _checked_positive(v, "max_dVm"); }

    // LineSearch (Armijo) params
    real_type get_ls_c()       const { return ls_c_; }
    void      set_ls_c(real_type v)  { ls_c_ = _checked_in_0_1(v, "ls_c"); }
    real_type get_ls_rho()     const { return ls_rho_; }
    void      set_ls_rho(real_type v){ ls_rho_ = _checked_in_0_1(v, "ls_rho"); }
    int       get_ls_max_iter()const { return ls_max_iter_; }
    void      set_ls_max_iter(int v) { ls_max_iter_ = _checked_non_negative(v, "ls_max_iter"); }

    // Iwamoto params
    real_type get_iw_mu_min() const { return iw_mu_min_; }
    void      set_iw_mu_min(real_type v) { iw_mu_min_ = _checked_finite(v, "iw_mu_min"); }
    real_type get_iw_mu_max() const { return iw_mu_max_; }
    void      set_iw_mu_max(real_type v) { iw_mu_max_ = _checked_finite(v, "iw_mu_max"); }

    // ----- refactor policy -----------------------------------------------------

    RefactorPolicyType get_refactor_policy()  const { return refactor_policy_; }
    void set_refactor_policy(RefactorPolicyType t)  { refactor_policy_ = t; }

    int  get_refactor_every_n() const { return refactor_every_n_; }
    void set_refactor_every_n(int v)  { refactor_every_n_ = _checked_refactor_every_n(v); }

    // ----- constrained ordering ------------------------------------------------
    // Whether the linear solver orders the rows the outer loops switch by value after the
    // Vm columns that keep their pivot valid (see OrderingConstraints), so that a switch
    // does not cost a fallback factorization. Only for a linear solver that takes ordering
    // constraints (KLU); its own default: on for KLUStaticPivot, off for KLU. A change
    // takes effect on the next solve, which analyzes again.
    static constexpr bool SUPPORTS_CONSTRAINED_ORDERING = detail::takes_ordering_constraints<LinearSolver>::value;
    bool get_constrained_ordering() const noexcept { return constrained_ordering_; }
    void set_constrained_ordering(bool v) {
        if (v && !SUPPORTS_CONSTRAINED_ORDERING) {
            throw std::runtime_error("NRAlgo: this linear solver does not order with constraints "
                                     "(only the KLU-based ones do)");
        }
        if (v != constrained_ordering_) {
            constrained_ordering_ = v;
            need_factorize_ = true;
        }
    }

    // The fill-reducing ordering the linear solver starts from (see FillReducingOrdering):
    // AMD by default, or minimum fill. Independent of the constrained ordering: with both,
    // the constraints move their indices in the minimum-fill order. Only for a linear solver
    // that takes ordering constraints (KLU); takes effect on the next solve, which analyzes
    // again.
    FillReducingOrdering get_fill_reducing_ordering() const noexcept { return fill_reducing_ordering_; }
    void set_fill_reducing_ordering(FillReducingOrdering v) {
        if (v != FillReducingOrdering::AMD && v != FillReducingOrdering::MinFill) {
            throw std::runtime_error("NRAlgo: unknown fill-reducing ordering");
        }
        if (v != FillReducingOrdering::AMD && !SUPPORTS_CONSTRAINED_ORDERING) {
            throw std::runtime_error("NRAlgo: this linear solver has no choice of fill-reducing ordering "
                                     "(only the KLU-based ones do)");
        }
        if (v != fill_reducing_ordering_) {
            fill_reducing_ordering_ = v;
            need_factorize_ = true;
        }
    }

    // The reciprocal pivot growth below which a refactorization is not trusted, once the
    // refactor fallback is on (a batch, the outer loops): see
    // LinearSolverPolicy::set_fallback_rgrowth_threshold. 0 keeps only a zero pivot.
    real_type get_rgrowth_threshold() const noexcept { return _linear_solver.fallback_rgrowth_threshold(); }
    void set_rgrowth_threshold(real_type v) {
        _linear_solver.set_fallback_rgrowth_threshold(_checked_rgrowth_threshold(v));
    }

    // ----- AlgoConfig serialization -------------------------------------------

    AlgoConfig get_config() const override {
        AlgoConfig cfg;
        cfg.int_params  = { static_cast<int>(scaling_policy_->type()),
                            static_cast<int>(refactor_policy_),
                            ls_max_iter_,
                            refactor_every_n_,
                            _ordering_flags() };
        cfg.real_params = { static_cast<double>(max_dVa_),
                            static_cast<double>(max_dVm_),
                            static_cast<double>(ls_c_),
                            static_cast<double>(ls_rho_),
                            static_cast<double>(iw_mu_min_),
                            static_cast<double>(iw_mu_max_),
                            static_cast<double>(get_rgrowth_threshold()) };
        return cfg;
    }

    void set_config(const AlgoConfig& cfg) override {
        if (cfg.int_params.size()  < 4) throw std::runtime_error("NRAlgo::set_config: int_params must have at least 4 elements");
        if (cfg.real_params.size() < 6) throw std::runtime_error("NRAlgo::set_config: real_params must have at least 6 elements");
        // Validate every value BEFORE touching any member: applying a config must
        // be all-or-nothing, otherwise a config rejected halfway through leaves the
        // algorithm with a mix of new and old parameters.
        const RefactorPolicyType new_refactor_policy = _checked_refactor_policy(cfg.int_params[1]);
        const ScalingPolicyType  new_scaling_policy  = _checked_scaling_policy(cfg.int_params[0]);
        // the 5th is optional (a config saved before it existed keeps the current choice);
        // ignored by a linear solver that cannot order with constraints, as a config may
        // come from another algorithm
        // It holds two flags (see _ordering_flags): bit 0 the constrained ordering, bit 1
        // minimum fill. A config saved before bit 1 existed reads as it did.
        const int ordering_flags = cfg.int_params.size() > 4 ? cfg.int_params[4] : _ordering_flags();
        if (ordering_flags < 0 || ordering_flags > 3) {
            throw std::runtime_error("NRAlgo::set_config: int_params[4] (the ordering flags) must be in [0, 3]");
        }
        const bool new_constrained_ordering = (ordering_flags & 1) != 0 && SUPPORTS_CONSTRAINED_ORDERING;
        const FillReducingOrdering new_fill_reducing_ordering =
            ((ordering_flags & 2) != 0 && SUPPORTS_CONSTRAINED_ORDERING) ? FillReducingOrdering::MinFill
                                                                          : FillReducingOrdering::AMD;
        // the 7th real one too
        const real_type new_rgrowth_threshold = cfg.real_params.size() > 6
            ? _checked_rgrowth_threshold(static_cast<real_type>(cfg.real_params[6]))
            : get_rgrowth_threshold();
        // NB an AlgoConfig is part of the serialized grid state, so these values
        // can come straight from a pickle or a binary file: validate them exactly
        // like the setters do (see the note on _checked_refactor_every_n).
        const real_type new_max_dVa   = _checked_positive(static_cast<real_type>(cfg.real_params[0]), "max_dVa");
        const real_type new_max_dVm   = _checked_positive(static_cast<real_type>(cfg.real_params[1]), "max_dVm");
        const real_type new_ls_c      = _checked_in_0_1(static_cast<real_type>(cfg.real_params[2]), "ls_c");
        const real_type new_ls_rho    = _checked_in_0_1(static_cast<real_type>(cfg.real_params[3]), "ls_rho");
        const real_type new_iw_mu_min = _checked_finite(static_cast<real_type>(cfg.real_params[4]), "iw_mu_min");
        const real_type new_iw_mu_max = _checked_finite(static_cast<real_type>(cfg.real_params[5]), "iw_mu_max");
        const int new_ls_max_iter     = _checked_non_negative(cfg.int_params[2], "ls_max_iter");
        const int new_refactor_every_n= _checked_refactor_every_n(cfg.int_params[3]);
        max_dVa_         = new_max_dVa;
        max_dVm_         = new_max_dVm;
        ls_c_            = new_ls_c;
        ls_rho_          = new_ls_rho;
        iw_mu_min_       = new_iw_mu_min;
        iw_mu_max_       = new_iw_mu_max;
        ls_max_iter_     = new_ls_max_iter;
        refactor_every_n_= new_refactor_every_n;
        refactor_policy_ = new_refactor_policy;
        set_scaling_policy(new_scaling_policy);
        set_constrained_ordering(new_constrained_ordering);
        set_fill_reducing_ordering(new_fill_reducing_ordering);
        set_rgrowth_threshold(new_rgrowth_threshold);
    }

    // ----- debug ---------------------------------------------------------------

    // TODO make it work !
    // Eigen::SparseMatrix<real_type>
    // create_jacobian_matrix_test(const Eigen::SparseMatrix<cplx_type>& Ybus,
    //                             const CplxVect& V,
    //                             const RealVect& slack_weights,
    //                             const Eigen::VectorXi& pq,
    //                             const Eigen::VectorXi& pvpq)
    // {
    //     // DO NOT USE, FOR DEBUG ONLY
    //     (void)pvpq; (void)slack_weights;
    //     CplxVect Sbus_dummy(V.size()); Sbus_dummy.setZero();
    //     Eigen::VectorXi pv_dummy(0);
    //     IntVect slack_ids_dummy(1); slack_ids_dummy(0) = 0;
    //     RealVect sw_dummy = RealVect::Ones(V.size());
    //     sw_dummy /= sw_dummy.sum();
    //     _system.update_state(BaseAlgo::lsgrid_ptr_, Ybus, V, Sbus, slack_weights);
    //     _system.init_topology(slack_ids, slack_weights, pv_dummy, pq);
    //     // _system.init_topology(Ybus, Sbus_dummy, slack_ids_dummy, sw_dummy, pv_dummy, pq);
    //     // _system.update_state(Ybus, V, Sbus_dummy);
    //     _system.build_J_sparsity();
    //     _system.fill_J();
    //     return _system.J();
    // }

protected:
    void reset_timer() override {
        BaseAlgo::reset_timer();
        detail::reset_stats_timers_impl(_linear_solver, 0);
        timer_dSbus_      = 0.;
        timer_fillJ_      = 0.;
        timer_Va_Vm_      = 0.;
        timer_pre_proc_   = 0.;
        timer_scale_      = 0.;
        timer_mismatch_      = 0.;
        _system.reset_timers();
    }

    bool should_refactor_policy(int iter) const {
        switch (refactor_policy_) {
            case RefactorPolicyType::AlwaysRefactor: return true;
            case RefactorPolicyType::EveryN:         return (iter % refactor_every_n_) == 1;
            case RefactorPolicyType::Chord:          return iter == 1;
            default:                                 return true;
        }
    }

    static IntVect _to_intvect(const std::vector<int>& v) {
        return Eigen::Map<const IntVect>(v.data(), static_cast<Eigen::Index>(v.size()));
    }

    // refactorize_J_at_solution / solve_J_transpose, for a linear solver that solves the
    // transposed system (std::true_type) or not (std::false_type: they decline, and the
    // linear solver's own solve_transpose, which would answer NotImplemented, is never called)
    bool _refactorize_J_at_solution(std::true_type) {
        if (_system.J().rows() <= 0) return false;
        if (_linear_solver.refactorize(_system.J()) == ErrorType::NoError) return true;
        // a failed refactorization leaves no factorization to start the next solve from:
        // have it factorize afresh, as request_factorize does
        need_numeric_factorize_ = true;
        return false;
    }
    bool _refactorize_J_at_solution(std::false_type) { return false; }
    bool _solve_J_transpose(Eigen::Ref<RealMat> B, std::true_type) {
        return detail::solve_transpose_mat(_linear_solver, B) == ErrorType::NoError;
    }
    bool _solve_J_transpose(Eigen::Ref<RealMat> /*B*/, std::false_type) { return false; }

    LinearSolver _linear_solver;
    NRSystem     _system;

    bool need_factorize_;
    bool need_numeric_factorize_ = false;  // see request_factorize
    // a copy (clone_from) whose next setup re-declares and compares, see clone_from
    bool redeclare_pending_ = false;
    // number of non zero coefficients of the Ybus the sparsity of J was last built for. Only
    // read by a debug (no NDEBUG) check in solve. The member itself is not conditional on NDEBUG,
    // so the layout of the class is the same in every translation unit
    Eigen::Index ybus_nnz_ = -1;

    // Runtime policy enums
    std::unique_ptr<ScalingPolicy<NRSystem> >  scaling_policy_;
    RefactorPolicyType refactor_policy_;

    // MaxVoltageChange params
    real_type max_dVa_;
    real_type max_dVm_;

    // LineSearch (Armijo) params
    real_type ls_c_;
    real_type ls_rho_;
    int       ls_max_iter_;

    // Iwamoto params
    real_type iw_mu_min_;
    real_type iw_mu_max_;

    // EveryN param
    int refactor_every_n_;

    // whether the linear solver orders with the system's constraints (see
    // set_constrained_ordering); its own default
    bool constrained_ordering_ = detail::orders_with_constraints_by_default<LinearSolver>::value;
    FillReducingOrdering fill_reducing_ordering_ = FillReducingOrdering::AMD;

    // int_params[4] of the config: bit 0 the constrained ordering, bit 1 minimum fill
    int _ordering_flags() const noexcept {
        return (constrained_ordering_ ? 1 : 0) | (fill_reducing_ordering_ == FillReducingOrdering::MinFill ? 2 : 0);
    }

    // Timers
    double timer_dSbus_;
    double timer_fillJ_;
    double timer_Va_Vm_;
    double timer_pre_proc_;
    double timer_scale_;
    double timer_mismatch_;

private:
    // No copy
    NRAlgo(const NRAlgo&) = delete;
    NRAlgo(NRAlgo&&) = delete;
    NRAlgo& operator=(NRAlgo&&) = delete;
    NRAlgo& operator=(const NRAlgo&) = delete;
};

#include "NRAlgo.tpp"

} // namespace ls2g

#endif // NR_ALGO_H
