// Copyright (c) 2026
// Experimental plugin, not part of the lightsim2grid core distribution.
//
// NRAlgoDistSlack: distributed slack implemented as an OUTER loop around a
// single-slack `NRAlgo` (SingleSlackNRSystem = NRSystem<Base, VoltageControl,
// Hvdc>), instead of lightsim2grid's usual in-Jacobian MultiSlack extension.
//
// Rationale (see lightsim2grid session notes / memory
// project_orell_multislack_voltagecontrol_nr_divergence): PowSyBl OpenLoadFlow
// implements distributed slack as a classic outer loop
// (DistributedSlackOuterLoop.java) around a clean single-reference-slack inner
// Newton-Raphson solve -- the MAX_VOLTAGE_CHANGE step-damping policy never sees
// a distributed-slack unknown in the same linearization as VoltageControl's
// Q-sharing/voltage-pinning equations. lightsim2grid's MultiSlackNRSystem bakes
// both into the same Jacobian simultaneously, which was found to diverge under
// MaxVoltageChange damping specifically when a >=2-controller VoltageControl
// sharing group is also entirely composed of distributed-slack participants.
// This class tests whether mimicking OLF's architecture avoids the issue.
//
// Only ACTIVE power is redistributed across outer rounds (mirroring OLF's
// DistributedSlackOuterLoop, which only ever touches targetP) -- reactive
// power / voltage control is handled entirely by the (unchanged) VoltageControl
// extension inside each inner solve.

#ifndef NR_ALGO_DIST_SLACK_H
#define NR_ALGO_DIST_SLACK_H

// Include Solvers.hpp (not powerflow_algorithm/NRAlgo.hpp directly): it pulls
// in SparseLULinearSolver/KLULinearSolver plus, when LS2G_BUILDING_CORE is
// NOT defined (true for any out-of-tree plugin build), `extern template`
// declarations for NRAlgo<LinearSolverPolicy<SparseLULinearSolver/KLULinearSolver>,
// SingleSlackNRSystem> -- so `inner_` below links against the symbols
// already compiled into the main lightsim2grid_cpp library instead of being
// re-instantiated (and re-emitted) inside this plugin's .so.
#include <Solvers.hpp>
#include <powerflow_algorithm/BaseAlgo.hpp>
#include <LSGrid.hpp>

namespace ls2g {

template<class LinearSolver>
class NRAlgoDistSlack final : public BaseAlgo {
public:
    NRAlgoDistSlack() noexcept :
        BaseAlgo(/*is_ac=*/true),
        slack_absorbed_accum_(static_cast<real_type>(0.)),
        outer_iter_(0),
        max_outer_iter_(20),
        outer_tol_(static_cast<real_type>(1e-4)) {}

    ~NRAlgoDistSlack() noexcept override = default;

    void set_lsgrid(const LSGrid* gridmodel) override {
        BaseAlgo::set_lsgrid(gridmodel);
        inner_.set_lsgrid(gridmodel);
    }

    // ----- Jacobian / VoltageControl introspection: forward to the last inner round -----
    Eigen::Ref<const Eigen::SparseMatrix<real_type>> get_J() const override { return inner_.get_J(); }
    IntVect get_theta_to_J_col_python() const override { return inner_.get_theta_to_J_col_python(); }
    IntVect get_vm_to_J_col_python()    const override { return inner_.get_vm_to_J_col_python(); }
    IntVect get_q_to_J_col_python()     const override { return inner_.get_q_to_J_col_python(); }
    IntVect get_p_to_J_row_python()     const override { return inner_.get_p_to_J_row_python(); }
    IntVect get_q_to_J_row_python()     const override { return inner_.get_q_to_J_row_python(); }
    IntVect get_p_buses_python()        const override { return inner_.get_p_buses_python(); }
    IntVect get_p_rows_python()         const override { return inner_.get_p_rows_python(); }
    IntVect get_q_buses_python()        const override { return inner_.get_q_buses_python(); }
    IntVect get_q_rows_python()         const override { return inner_.get_q_rows_python(); }
    IntVect get_theta_buses_python()    const override { return inner_.get_theta_buses_python(); }
    IntVect get_theta_cols_python()     const override { return inner_.get_theta_cols_python(); }
    IntVect get_vm_buses_python()       const override { return inner_.get_vm_buses_python(); }
    IntVect get_vm_cols_python()        const override { return inner_.get_vm_cols_python(); }
    RealVect get_controller_q()         const override { return inner_.get_controller_q(); }
    IntVect  get_controller_kind()      const override { return inner_.get_controller_kind(); }
    IntVect  get_controller_elem_id()   const override { return inner_.get_controller_elem_id(); }
    // what an adjoint of the last inner round needs besides its J (see AdjointSolveInfo)
    void get_adjoint_solve_info(const std::vector<int> & vm_buses, AdjointSolveInfo & out) const override {
        inner_.get_adjoint_solve_info(vm_buses, out);
    }
    // the transposed solve of that adjoint, out of the inner Newton's own factorization
    bool refactorize_J_at_solution() override { return inner_.refactorize_J_at_solution(); }
    bool solve_J_transpose(Eigen::Ref<RealMat> B) override { return inner_.solve_J_transpose(B); }
    OrderingConstraints get_ordering_constraints() const override { return inner_.get_ordering_constraints(); }

    // No in-Jacobian slack column (that's the whole point) -- but there IS a
    // meaningful total: the accumulated active power redistributed by the outer
    // loop across all its rounds, for THIS compute_pf call.
    int       get_slack_col()      const override { return -1; }
    real_type get_slack_absorbed() const override { return slack_absorbed_accum_; }

    // The inner NRAlgo<LinearSolverPolicy<LinearSolver>, SingleSlackNRSystem> includes both the
    // Hvdc and VoltageControl extensions (see NRAlgo.hpp), forwarded to
    // unconditionally on every outer round -- so this wrapper genuinely
    // supports both, unlike a generic plugin (BaseAlgo's conservative
    // default of `false` for both).
    static constexpr bool SUPPORTS_HVDC_DROOP = true;
    bool supports_hvdc_droop() const noexcept override { return SUPPORTS_HVDC_DROOP; }
    static constexpr bool SUPPORTS_REMOTE_VOLTAGE_CONTROL = true;
    bool supports_remote_voltage_control() const noexcept override { return SUPPORTS_REMOTE_VOLTAGE_CONTROL; }
    // ... and the outer loop is a distributed slack (by the weights it is handed)
    static constexpr bool DISTRIBUTES_SLACK = true;
    bool distributes_slack() const noexcept override { return DISTRIBUTES_SLACK; }

    // Number of outer redistribution rounds performed by the last compute_pf call.
    int get_outer_iter() const { return outer_iter_; }

    TimerJac get_timers_jacobian() const override { return inner_.get_timers_jacobian(); }

    bool supports_bus_masking() const override { return inner_.supports_bus_masking(); }
    bool supports_tripped_hvdc_lines() const override { return inner_.supports_tripped_hvdc_lines(); }
    void set_tripped_hvdc_lines(const std::vector<int>& hvdc_ids) override { inner_.set_tripped_hvdc_lines(hvdc_ids); }
    bool supports_tripped_voltage_controllers() const override { return inner_.supports_tripped_voltage_controllers(); }
    void set_may_trip_voltage_controllers(bool val) override { inner_.set_may_trip_voltage_controllers(val); }
    void set_tripped_voltage_controllers(const std::vector<int>& controllers) override {
        inner_.set_tripped_voltage_controllers(controllers);
    }
    bool supports_moved_voltage_controllers() const override { return inner_.supports_moved_voltage_controllers(); }
    void set_voltage_control_reach(const VoltageControlReach& reach) override { inner_.set_voltage_control_reach(reach); }
    void set_row_voltage_control(const VoltageControlRow& row) override { inner_.set_row_voltage_control(row); }
    // such a row can put a zero where the base factorization had a pivot: fresh pivots then
    void set_refactor_fallback(bool val) override { inner_.set_refactor_fallback(val); }
    void set_masked_buses(const std::vector<int>& solver_bus_ids) override {
        inner_.set_masked_buses(solver_bus_ids);
    }
    // a batch row's set-points of the voltage-control groups (modify_gen_v on a
    // generator that holds a bus remotely): the inner solve is the one holding them
    void set_voltage_control_v_set(const Eigen::Ref<const RealVect> & v_set) override {
        inner_.set_voltage_control_v_set(v_set);
    }

    // int_params[0] = max outer rounds; real_params[0] = outer active-power
    // mismatch tolerance (same units as Sbus, i.e. per-unit on Sn). Delegates
    // everything else to the inner NRAlgo's own config (scaling/refactor policy).
    AlgoConfig get_config() const override {
        AlgoConfig cfg = inner_.get_config();
        cfg.int_params.insert(cfg.int_params.begin(), max_outer_iter_);
        cfg.real_params.insert(cfg.real_params.begin(), static_cast<double>(outer_tol_));
        return cfg;
    }
    void set_config(const AlgoConfig& cfg) override {
        if (cfg.int_params.empty() || cfg.real_params.empty())
            throw std::runtime_error("NRAlgoDistSlack::set_config: expects int_params[0]=max_outer_iter, "
                                      "real_params[0]=outer_tol, followed by the inner NRAlgo's own config.");
        max_outer_iter_ = cfg.int_params[0];
        outer_tol_ = static_cast<real_type>(cfg.real_params[0]);
        AlgoConfig inner_cfg;
        inner_cfg.int_params.assign(cfg.int_params.begin() + 1, cfg.int_params.end());
        inner_cfg.real_params.assign(cfg.real_params.begin() + 1, cfg.real_params.end());
        if (!inner_cfg.int_params.empty() || !inner_cfg.real_params.empty()) inner_.set_config(inner_cfg);
    }

    void reset() override {
        BaseAlgo::reset();
        inner_.reset();
        slack_absorbed_accum_ = static_cast<real_type>(0.);
        outer_iter_ = 0;
    }

    bool compute_pf(
        const Eigen::Ref<const Eigen::SparseMatrix<cplx_type> > & Ybus,
        const Eigen::Ref<const CplxVect>                        & V,
        const Eigen::Ref<const CplxVect>                        & Sbus,
        const Eigen::Ref<const IntVect>                         & slack_ids,
        const Eigen::Ref<const RealVect>                        & slack_weights,
        const Eigen::Ref<const IntVect>                         & pv,
        const Eigen::Ref<const IntVect>                         & pq,
        int                                                     max_iter,
        real_type                                               tol
    ) override
    {
        err_ = ErrorType::NoError;
        slack_absorbed_accum_ = static_cast<real_type>(0.);
        outer_iter_ = 0;
        nr_iter_ = 0;

        // Every bus of slack_ids but the angle reference (slack_ids(0)) is a slot of
        // the active power balancing: it keeps its P equation in the inner
        // single-slack solve, as a PV or a PQ bus by the grid's voltage-control plan
        // (retrieve_pv_pq_with_slack: a load that can join stays PQ). The reference
        // may carry no unit, with a weight of 0: it then only fixes the angle, and
        // the mismatch it collects is shared on the others below.
        IntVect my_pv, my_pq;
        retrieve_pv_pq_with_slack(slack_ids, pv, pq, my_pv, my_pq);
        IntVect ref_slack_id(1);
        ref_slack_id(0) = slack_ids(0);

        CplxVect Sbus_working = Sbus;
        CplxVect V_round = V;

        AlgoControl round_control = _solver_control;

        const int n_participants = static_cast<int>(slack_ids.size());
        const real_type w_ref = slack_weights(slack_ids(0));
        const real_type one_minus_w_ref = static_cast<real_type>(1.) - w_ref;

        bool conv = false;
        for (outer_iter_ = 0; outer_iter_ < max_outer_iter_; ++outer_iter_) {
            inner_.tell_solver_control(round_control);
            conv = inner_.compute_pf(Ybus, V_round, Sbus_working, ref_slack_id, slack_weights,
                                      my_pv, my_pq, max_iter, tol);
            nr_iter_ += inner_.get_nb_iter();
            if (!conv) { err_ = inner_.get_error(); break; }

            // Subsequent inner rounds only ever change Sbus (redistributed P):
            // reuse the symbolic AND numeric factorization / Jacobian sparsity.
            round_control.tell_none_changed();
            V_round = inner_.get_V();

            // Full-vector mismatch (same formula as LSGrid::compute_results),
            // we only need the reference bus' component.
            const CplxVect mismatch = V_round.array() * (Ybus * V_round).conjugate().array() - Sbus_working.array();
            const real_type mis = std::real(mismatch(slack_ids(0)));

            if (std::abs(mis) < outer_tol_) break;

            if (n_participants > 1 && one_minus_w_ref > BaseConstants::_tol_equal_float) {
                for (int k = 1; k < n_participants; ++k) {
                    const int bus = slack_ids(k);
                    const real_type w = slack_weights(bus);
                    if (w <= BaseConstants::my_zero_) continue;
                    Sbus_working(bus) += cplx_type(w / one_minus_w_ref * mis, static_cast<real_type>(0.));
                }
            }
            slack_absorbed_accum_ += mis;
        }

        V_ = inner_.get_V();
        Va_ = inner_.get_Va();
        Vm_ = inner_.get_Vm();
        n_ = static_cast<int>(V_.size());
        return conv;
    }

private:
    // wrapped in LinearSolverPolicy like every built-in solver (see Solvers.hpp):
    // NRAlgo needs the policy's refactor-fallback switch
    NRAlgo<LinearSolverPolicy<LinearSolver>, SingleSlackNRSystem> inner_;
    real_type slack_absorbed_accum_;
    int outer_iter_;
    int max_outer_iter_;
    real_type outer_tol_;

    NRAlgoDistSlack(const NRAlgoDistSlack&) = delete;
    NRAlgoDistSlack(NRAlgoDistSlack&&) = delete;
    NRAlgoDistSlack& operator=(NRAlgoDistSlack&&) = delete;
    NRAlgoDistSlack& operator=(const NRAlgoDistSlack&) = delete;
};

} // namespace ls2g

#endif // NR_ALGO_DIST_SLACK_H
