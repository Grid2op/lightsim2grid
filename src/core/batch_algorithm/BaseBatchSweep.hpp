// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef BASEBATCHSWEEP_H
#define BASEBATCHSWEEP_H

#include <functional>

#include "BaseBatchSolverSynch.hpp"
#include "YbusPolicy.hpp"
#include "TopoPlan.hpp"
#include "SbusPolicy.hpp"
#include "LimitViolation.hpp"
#include "OperationalCheck.hpp"
#include "GenPCheck.hpp"
#include "GenPvReleaseCheck.hpp"
#include "HvdcPCheck.hpp"
#include "powerflow_algorithm/outer_loop/DefaultOuterLoops.hpp"
#include "BusGraph.hpp"
#include "BatchAdjoint.hpp"
#include "PowerFlowAdjoint.hpp"
#include "element_container/SlackRedistribution.hpp"

#include <set>
#include <map>
#include <vector>
#include <memory>
#include <queue>
#include <algorithm>
#include <iterator>
#include <exception>
#include <sstream>
#include <tuple>
#include <type_traits>
#include <limits>
// isnan / isfinite / sqrt: the C header, not <cmath>. These are used unqualified below
// (isnan(...), not std::isnan(...)), and only math.h guarantees them in the global
// namespace across compilers -- cmath only guarantees std::isnan / std::isfinite;
// whether it ALSO exposes the unqualified global name is implementation-defined, which
// is exactly why this compiled on GCC and recent Clang (both happen to expose it
// transitively) but not on an older Clang/libc++ pairing. Mirrors the pre-refactor
// ContingencyAnalysis.cpp's own include of this same header for the same reason.
#include <math.h>
#include <cmath>

namespace ls2g {

/**
How each element of a batch is initialized, ie which complex voltage the solver starts
from when it solves step `i`. Only meaningful when SbusPolicy::supports_vary (it is what
distinguishes TimeSeries from InjectionSweep; ContingencyAnalysis and ScenarioSweep both
use FromSeed, matching their "every step restarts from the same base case" semantics).
 **/
enum class LS2G_API BatchInitKind
{
    /** warm start: step `i` starts from the solution of step `i-1` (see TimeSeries) **/
    FromPreviousStep,
    /** every step restarts from the same seed, so the steps are independent
        of one another and of their ordering **/
    FromSeed
};

// the operational limit checks live in OperationalCheck.hpp (shared with LSGrid::get_violations)

/**
 * What the outer loops did on one row of a batch whose algorithm runs them (NROuter_*):
 * how the row ended, and what it settled on that the grid does not say -- the active targets
 * DistributedSlack moved, the hvdc regimes, the taps and sections, the units held at a limit
 * or a bound and the SVCs switched on. Only what differs from the grid is listed, by element
 * id, sorted: a row the loops left alone holds nothing but its status.
 *
 * The statuses (see ResultStatus.hpp) are the ones a solve of the row's own grid publishes,
 * listed where they say more than the row's input: never REGULATING / NOT_REGULATING,
 * SHARING / NO_SHARE or IDLE. Not the reactive limits in force: the row's input and its
 * targets give them.
 */
struct LS2G_API OuterRowResult
{
    /// whether the row converged (as converged_mask()): false for a row whose Newton diverged
    /// or that was never solved, which `status` alone does not tell
    bool converged = false;
    /// how the loops ended -- theirs only: STABLE too on a row whose Newton diverged, or that
    /// was never solved (OpenLoadFlow keeps the solver's status apart from the loops' as well)
    OuterLoopStatus status = OuterLoopStatus::STABLE;
    /// the unrealistic-voltage check stopped the row (see OuterLoopStats::unrealistic_state)
    bool unrealistic_state = false;
    /// the buses it rejected, with their voltage and the bound crossed, pu (empty otherwise)
    std::vector<UnrealisticVoltage> unrealistic_voltages;
    /// the loop that failed, empty otherwise
    std::string failed_loop;
    int nb_outer_iterations = 0;
    /// Newton iterations over every inner solve of the row
    int nb_nr_iterations = 0;
    /// (id, MW): generators, storage units and loads (both in the load convention) and static
    /// generators whose target a loop moved
    std::vector<std::pair<int, real_type> > gen_target_p;
    std::vector<std::pair<int, real_type> > storage_target_p;
    std::vector<std::pair<int, real_type> > load_target_p;
    std::vector<std::pair<int, real_type> > sgen_target_p;
    /// (hvdc line id, regime, see HvdcRegimeControl) where it is not the line's status_droop
    std::vector<std::pair<int, int> > hvdc_regime;
    /// (transformer id, position), (shunt id, section count)
    std::vector<std::pair<int, int> > phase_tap;
    std::vector<std::pair<int, int> > ratio_tap;
    std::vector<std::pair<int, int> > shunt_sections;
    /// (id, status): a voltage source ReactiveLimits held -- AT_MIN_Q, AT_MAX_Q, AT_TARGET_Q.
    /// A converter station by its hvdc line's id, one list per side.
    std::vector<std::pair<int, VoltageControlStatus> > gen_voltage_control_status;
    std::vector<std::pair<int, VoltageControlStatus> > storage_voltage_control_status;
    std::vector<std::pair<int, VoltageControlStatus> > svc_voltage_control_status;
    std::vector<std::pair<int, VoltageControlStatus> > station_1_voltage_control_status;
    std::vector<std::pair<int, VoltageControlStatus> > station_2_voltage_control_status;
    /// (id, status): a unit DistributedSlack left at a bound -- AT_LOWER_BOUND, AT_UPPER_BOUND
    std::vector<std::pair<int, SlackStatus> > gen_slack_status;
    std::vector<std::pair<int, SlackStatus> > storage_slack_status;
    std::vector<std::pair<int, SlackStatus> > load_slack_status;
    std::vector<std::pair<int, SlackStatus> > sgen_slack_status;
    /// (svc id, status): an SVC VoltageMonitoring switched on -- ON_AT_LOW_SETPOINT,
    /// ON_AT_HIGH_SETPOINT. Its svc_voltage_control_status says whether it was then held.
    std::vector<std::pair<int, StandbyStatus> > svc_standby_status;
    /// ("loop/ACTION", count) of the row's trace entries marked taken (OuterDecision::taken),
    /// sorted by name. Not only switches ("ReactiveLimits/PV_TO_PQ"): also checks that asked
    /// for a re-solve without switching anything ("DistributedSlack/UNITS_MOVED"), failures
    /// ("FAIL_RESIDUE") and the driver's "SETTLED", filed under the loop it is about (see
    /// OuterDecision::action for each loop's). To count switches, select their actions.
    std::vector<std::pair<std::string, int> > decisions_taken;
};

/**
 * Where one row of a ScenarioSweep starts from instead of the batch's own seed (see
 * BaseBatchSweep::set_row_seeds): the state another solve ended in -- for the remedial
 * actions of a ContingencyAnalysis, the solve of the contingency they follow.
 */
struct LS2G_API BatchRowSeed
{
    /// the starting voltages, one per bus of the grid (gridmodel ids, LSGrid::total_bus()), pu.
    /// A bus without a finite, nonzero value (one that solve left out) starts from the batch's
    /// seed. Empty: the batch's seed everywhere.
    CplxVect V;
    /// where the row's outer loops resume (null: where they would without a seed)
    std::shared_ptr<const OuterResumePoint> outer;
    /// with `outer`: what that solve already shared on the participants of the distributed
    /// slack of what the row loses (MW, generator convention, see OuterRowView::lost_p_mw),
    /// NaN for nothing. The row shares the rest only.
    real_type lost_p_mw_shared = std::numeric_limits<real_type>::quiet_NaN();
};

/**
 * When a ContingencyAnalysis simulates the remedial actions registered for a contingency (its
 * "strategies", see BaseBatchSweep::add_strategy) -- pypowsybl's operator strategy conditions.
 */
enum class LS2G_API StrategyCondition
{
    /** every strategy is simulated (pypowsybl's TrueCondition) **/
    ALWAYS,
    /** only the strategies of a contingency that converged and left at least one limit
        violation (pypowsybl's AnyViolationCondition): needs compute_limit_violations **/
    ANY_VIOLATION
};

/**
Batch powerflow algorithm, policy-parameterized on what varies from step to step:

- `YbusPolicy` (`YbusPolicy::NOOP` / `YbusPolicy::Contingency`): whether the admittance
  matrix varies (a per-step contingency -- line/trafo disconnection).
- `SbusPolicy` (`SbusPolicy::NOOP` / `SbusPolicy::Vary`): whether the injection varies
  (per-step generator / static generator / load values).
- `BatchInitKind`: only relevant when SbusPolicy::supports_vary -- whether each step is
  seeded from the previous step's result (chained, single-threaded) or independently
  from the same seed (parallelizable).

Only 3 of the 4 (YbusPolicy, SbusPolicy) combinations are instantiated -- "nothing
varies" is degenerate and excluded. See the aliases at the bottom of this file:
`TimeSeries`, `InjectionSweep`, `ContingencyAnalysis` and `ScenarioSweep` are all the
same class template, differing only in these compile-time policies.

Methods that only make sense for a subset of instantiations (eg `add_n1` -- a
ContingencyAnalysis-only concept) are member function *templates*, SFINAE-gated via
`std::enable_if` on the relevant policy's `supports_*` flag, so they are simply absent
(a compile error to call, "no matching member function") on instantiations they do not
apply to -- NOT a plain `static_assert` in a non-template method body, which would be
forced to compile by this file's explicit class-template instantiation (see the bottom
of `BaseBatchSweep.cpp`) even for instantiations that never call the method.

A member function TEMPLATE's definition must be visible in every translation unit that
calls it (ordinary template-instantiation rules; `extern template class` at the bottom
of this file only suppresses re-instantiation of the class's *non-template* members).
Since pybind11's bindings (`binding_batch.cpp`) call most of the SFINAE-gated methods
below directly, essentially all of them are defined inline, right here, rather than
split out to `BaseBatchSweep.cpp` -- only `compute()`, `_run_range()` and
`_run_one_step()` are ordinary (non-template) members and live in the .cpp.
 **/
// ScenarioSweep set_gen_slack_weights / set_storage_slack_weights: per row, the raw
// slack weight of some units (NaN: the grid's), a registration (L0, like the
// injections). `col_of_el` is per element its column (-1: none), `row_has` per row
// whether some cell holds a number.
struct SlackWeightTable {
    std::vector<int> ids;
    ::ls2g::YbusPolicy::ParamRealMat w;  // (nb_rows, ids.size()), row-major
    std::vector<int> col_of_el;
    std::vector<char> row_has;
    bool empty() const { return ids.empty(); }
    void clear(){ ids.clear(); w = ::ls2g::YbusPolicy::ParamRealMat(); col_of_el.clear(); row_has.clear(); }
    bool has_row(size_t i) const { return i < row_has.size() && row_has[i]; }
    // row i's weights as SlackParticipation reads them (inactive where the row has none)
    SlackWeightOverride row(size_t i) const {
        SlackWeightOverride res;
        if(!has_row(i)) return res;
        res.col_of_el = &col_of_el;
        res.row = w.data() + static_cast<Eigen::Index>(i) * w.cols();
        return res;
    }
    // row i's weight of element `el_id` as the row's solve takes it: `own` where the row gives
    // none, 0 for one below _tol_equal_float (out of the slack, see SlackParticipation::participates)
    real_type weight(size_t i, int el_id, real_type own) const {
        const SlackWeightOverride over = row(i);
        if(!over.has(el_id)) return own;
        const real_type w = over.of(el_id);
        return w >= BaseConstants::_tol_equal_float ? w : 0.;
    }
};

template<class YbusPolicy, class SbusPolicy, BatchInitKind INIT>
class LS2G_API BaseBatchSweep: public BaseBatchSolverSynch
{
    // a ContingencyAnalysis configures its strategies' sweep, another instantiation
    // (_maybe_run_strategies)
    template<class, class, BatchInitKind> friend class BaseBatchSweep;

    public:
        // per-instance boolean mask matrix type, nested here (not at namespace
        // scope) for the same reason SbusPolicy::Vary::RealMat/CplxMat are nested.
        using BoolMat = Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

        explicit BaseBatchSweep(const LSGrid & init_grid_model):
            BaseBatchSolverSynch(init_grid_model),
            ybus_policy_(),
            sbus_policy_()
            {}

        // ContingencyAnalysis-only: constructing with `compute_limit_violations` set
        // up front (mirrors the pre-refactor ContingencyAnalysis(grid, bool) ctor).
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        explicit BaseBatchSweep(const LSGrid & init_grid_model, bool compute_limit_violations):
            BaseBatchSweep(init_grid_model)
            { _compute_limit_violations_ = compute_limit_violations; }

        ~BaseBatchSweep() noexcept override = default;
        BaseBatchSweep(const BaseBatchSweep&) = delete;
        BaseBatchSweep(BaseBatchSweep&&) = delete;
        BaseBatchSweep & operator=(BaseBatchSweep&&) = delete;
        BaseBatchSweep & operator=(const BaseBatchSweep&) = delete;

        // name of this instantiation, used in error messages. A 3-way dispatch since
        // the 4th (NOOP,NOOP) combination is never instantiated.
        static const char * algo_name() {
            if(YbusPolicy::supports_contingency && SbusPolicy::supports_vary) return "ScenarioSweep";
            if(YbusPolicy::supports_contingency) return "ContingencyAnalysis";
            return INIT == BatchInitKind::FromPreviousStep ? "TimeSeries" : "InjectionSweep";
        }

        // see BaseBatchSolverSynch::supports_multithread. TimeSeries (INIT ==
        // FromPreviousStep) chains its steps and cannot be split; every other
        // instantiation restarts each step from the same seed (or has no notion of
        // "steps" chaining at all, eg ContingencyAnalysis).
        bool supports_multithread() const override {
            return INIT != BatchInitKind::FromPreviousStep;
        }

        // ================= the three cache levels ================================
        // See BaseBatchSolverSynch's block comment for what each level holds and why
        // dropping one drops every level below it. Each override extends its base with
        // the state THIS class adds, and nothing else: no level reaches sideways into
        // another's.

        // L1 -- what was read off the grid. On top of the solver caches the base
        // drops, the per-contingency Ybus coefficients: they are values read off that
        // matrix, so they do not survive it (a change_algorithm() that switches AC <->
        // DC is exactly this case -- same contingencies, coefficients read off a
        // different matrix).
        void clear_grid_results() override {
            if(_grid_cache_valid_){
                _reset_ybus_coeffs();
                // the union layout the topological actions asked for, and each row's
                // action resolved against the grid (see _maybe_topo_union)
                _topo_used_buses_me_.clear();
                _extra_buses_me_.clear();
                _union_edges_me_.clear();
                _row_topo_l1_.clear();
                _row_topo_.clear();
            }
            BaseBatchSolverSynch::clear_grid_results();
        }

        // L2 -- what was built for this batch from that grid: what the graph walk
        // settled about each contingency, the reference-slack choice and the skip
        // mask that came with it, and the PV <-> PQ structure a generator contingency
        // reserved. The base drops the algorithm, whose sparsity that structure is.
        void clear_batch_inputs() override {
            // not under the test below: the actions are resolved before the "n" solve,
            // so a batch whose "n" case diverged (never valid) holds a resolution too --
            // what the actions were resolved into (the actions themselves are a
            // registration and stay)
            _topo_resolved_ = false;
            _topology_active_ = false;
            _base_masked_.clear();
            _row_emptied_buses_.clear();
            _row_placed_buses_.clear();
            _row_topo_refusal_.clear();
            _reset_topo_policy_state();
            _undo_projected_trips();
            if(_batch_inputs_valid_){
                // the workers go with the member algorithm the base drops: each holds a
                // ledger, a Jacobian sparsity and a factorization built from exactly the
                // batch inputs being dropped here (see _compute_threaded)
                _thread_algos_.clear();
                _li_masked.clear();
                _cont_connected_.clear();
                _skip_mask.clear();
                _row_skipped_for_ref_.clear();
                _row_batch_unsupported_reason_.clear();
                _gen_contingency_active_ = false;
                _switchable_buses_.clear();
                _pinnable_pq_buses_.clear();
                _row_pv_to_pq_.clear();
                _row_pv_pinned_.clear();
                _row_vm_seed_.clear();
                _row_suspended_.clear();
                _moved_controls_.clear();
                _pv_pinning_active_ = false;
                _row_slack_gens_off_.clear();
                _row_slack_storages_off_.clear();
                _li_defaults_vect_cache_.clear();
                _physical_violations_n_.clear();
                _clear_slack_redistribution();
            }
            BaseBatchSolverSynch::clear_batch_inputs();
        }

        // L3 -- what the last run produced. On top of the voltages and the flows the
        // base drops: convergence, limit violations, and the Jacobians the adjoint
        // kept.
        void clear_batch_outputs() override {
            _adjoint_.clear();
            _adjoint_row_ok_.clear();
            _adjoint_info_.clear();
            _converged.clear();
            _converged_mask_.clear();
            _angle_ref_bus_ = -1;
            _row_angle_ref_bus_.clear();
            _row_solve_time_.clear();
            _row_nb_iter_.clear();
            _row_errors_.clear();
            _row_active_power_balancing_.clear();
            _row_active_power_mismatch_.clear();
            _row_lin_stats_.clear();
            _row_J_dim_.clear();
            _row_J_nnz_.clear();
            _outer_results_.clear();
            _gen_results_ = RealMat();
            _violations.clear();
            _converged_n_ = false;
            _violations_n_.clear();
            _violations_n_index_.clear();
            _physical_violations_.clear();
            _gen_p_plan_.clear();
            // the strategies are results of the run as well (their registration stays)
            _strategy_rows_.clear();
            _strategy_skip_reasons_.clear();
            _strategy_sweep_.reset();
            // NOT _physical_violations_n_: it describes the BASE CASE, which is L2 (see
            // clear_batch_inputs). A compute() that reuses the base case does not re-solve
            // it -- so the report of the solve that built it is the only correct one
            // there, and re-deriving it from a stale algorithm state is exactly the bug
            // this split avoids.
            _timer_modif_Ybus = 0.;
            BaseBatchSolverSynch::clear_batch_outputs();
        }

        // Everything: the three levels, plus what sits on a different axis from them
        // -- the REGISTRATIONS (which contingencies, which injections) and the
        // settings derived from them. A cache level answers "is what I built still
        // right?"; this answers "start over".
        void clear() override {
            BaseBatchSolverSynch::clear();   // -> L1 -> L2 -> L3
            _reset_ybus_policy();
            _gen_slack_weights_.clear();
            _storage_slack_weights_.clear();
            sbus_policy_.clear();
            topo_actions_.clear();
            _row_seeds_.clear();
            _row_seed_of_.clear();
            _remedial_actions_.clear();
            _strategies_.clear();
            _strategy_actions_.clear();
            _strategy_rows_.clear();
            _strategy_skip_reasons_.clear();
            _strategy_sweep_.reset();
            _status = 1;
            _nb_steps_locked = -1;
            _handle_disconnected_grid = false;
        }

        // Contingency-varying instantiations only (ContingencyAnalysis AND
        // ScenarioSweep): drop the results, and only the results (mirrors the
        // pre-refactor ContingencyAnalysis::clear_results_only). Kept as the name the
        // python binding has always used; clear_batch_outputs() is the same call.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void clear_results_only() { clear_batch_outputs(); }

        // ================= new setter API (SbusPolicy::supports_vary only) =======
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void modify_gen_p(const Eigen::Ref<const typename S::RealMat> & gen_p) {
            _check_cols(gen_p, static_cast<Eigen::Index>(_grid_model.get_generators_as_data().nb()), "modify_gen_p");
            _lock_or_check_nb_steps(gen_p.rows(), "modify_gen_p");
            sbus_policy_.gen_p = gen_p;
        }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void modify_sgen_p(const Eigen::Ref<const typename S::RealMat> & sgen_p) {
            _check_cols(sgen_p, static_cast<Eigen::Index>(_grid_model.get_static_generators_as_data().nb()), "modify_sgen_p");
            _lock_or_check_nb_steps(sgen_p.rows(), "modify_sgen_p");
            sbus_policy_.sgen_p = sgen_p;
        }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void modify_load_p(const Eigen::Ref<const typename S::RealMat> & load_p) {
            _check_cols(load_p, static_cast<Eigen::Index>(_grid_model.get_loads_as_data().nb()), "modify_load_p");
            _lock_or_check_nb_steps(load_p.rows(), "modify_load_p");
            sbus_policy_.load_p = load_p;
        }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void modify_load_q(const Eigen::Ref<const typename S::RealMat> & load_q) {
            _check_cols(load_q, static_cast<Eigen::Index>(_grid_model.get_loads_as_data().nb()), "modify_load_q");
            _lock_or_check_nb_steps(load_q.rows(), "modify_load_q");
            sbus_policy_.load_q = load_q;
        }
        // Per-step generator target voltage magnitude, in pu (vm_pu), NOT kV. Unlike
        // the four setters above, this does NOT feed the injection (Sbus): it only
        // re-seeds |V| at each voltage-regulating generator's regulated bus before
        // that step's solve (see _apply_step_gen_v / GeneratorContainer::set_vm).
        // Left unset (0 rows), every row keeps using the grid's own target_vm_pu,
        // exactly as before this setter existed.
        //
        // A bus has ONE magnitude, so a row cannot ask one bus for two. That constrains
        // this setter in two ways, and a row that breaks either is not solved -- it
        // reports as a row skipped before the solver (see _row_gen_v_conflicts) rather
        // than silently taking whichever element set_vm happens to visit last:
        //
        //  - several generators regulating the same bus must be given the same target;
        //  - a generator sharing its regulated bus with an SVC or an hvdc converter
        //    station must be given THAT element's target, because this setter cannot
        //    move it. ONLY GENERATOR set-points vary per row: the batch has no
        //    modify_svc_v / modify_hvdc_v, so such a generator's set-point is in
        //    practice fixed for the whole sweep. See the TODO at the top of the
        //    changelog.
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void modify_gen_v(const Eigen::Ref<const typename S::RealMat> & gen_v) {
            _check_cols(gen_v, static_cast<Eigen::Index>(_grid_model.get_generators_as_data().nb()), "modify_gen_v");
            _lock_or_check_nb_steps(gen_v.rows(), "modify_gen_v");
            sbus_policy_.gen_v = gen_v;
        }

        // ============ contingency mask setters (Contingency && Vary only) ========
        // ScenarioSweep only: row i, column j True means "deactivate this branch for
        // step i". See YbusPolicy::Contingency::line_mask/trafo_mask.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_lines(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(n_line_), "set_contingency_lines");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_lines");
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();

            ybus_policy_.line_mask = mask;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_trafos(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(n_trafos_), "set_contingency_trafos");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_trafos");
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();

            ybus_policy_.trafo_mask = mask;
        }

        // ============ per-row branch parameters (Contingency && Vary only) =======
        /**
         * ScenarioSweep only: the parameters of the lines `line_ids` in each row, one row
         * per simulation and one column per id (r, x real; h1, h2 the complex shunt
         * admittance at each end, g + j.b), in pu -- what update_powerlines_parameters
         * takes. A NaN cell keeps the grid's value (a complex one when either part is NaN).
         * The row solves, and reports flows and violations, as the grid would with those
         * values: its Ybus entries change value, never pattern, so the batch keeps its one
         * symbolic analysis. A row that also disconnects the line ignores its parameters.
         *
         * Locks / checks the number of simulations. Replaces what an earlier call gave;
         * an empty `line_ids` clears it (the matrices are not read then). Refuses an id out
         * of range or named twice, a matrix of another shape, an infinite value and r and x
         * both 0. compute() refuses a row whose values give a non-finite admittance (x 0 in
         * DC, say).
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_line_parameters(const Eigen::Ref<const IntVect> & line_ids,
                                 const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & r,
                                 const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & x,
                                 const Eigen::Ref<const ::ls2g::YbusPolicy::ParamCplxMat> & h1,
                                 const Eigen::Ref<const ::ls2g::YbusPolicy::ParamCplxMat> & h2) {
            _set_branch_parameters(ybus_policy_.line_params, n_line_, "set_line_parameters",
                                   line_ids, r, x, h1, h2, nullptr, nullptr);
        }
        /**
         * ScenarioSweep only: the same for the transformers `trafo_ids`, with their ratio
         * and their shift (radian) too. r, x, h1, h2 are the NEUTRAL values, those
         * update_trafos_parameters_full takes: a transformer with tap changers (or a
         * shift-dependent impedance) gets their corrections at their current positions
         * applied on top, exactly as the grid applies them. `ratio` and `shift_rad` are the
         * values change_ratio_trafo / change_shift_trafo take (the shift on side 1). Also
         * refuses a ratio that is not positive. compute() leaves out of the batch
         * (BATCH_UNSUPPORTED) a row changing a transformer whose taps an outer loop of the
         * algorithm regulates.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_trafo_parameters(const Eigen::Ref<const IntVect> & trafo_ids,
                                  const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & r,
                                  const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & x,
                                  const Eigen::Ref<const ::ls2g::YbusPolicy::ParamCplxMat> & h1,
                                  const Eigen::Ref<const ::ls2g::YbusPolicy::ParamCplxMat> & h2,
                                  const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & ratio,
                                  const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & shift_rad) {
            _set_branch_parameters(ybus_policy_.trafo_params, n_trafos_, "set_trafo_parameters",
                                   trafo_ids, r, x, h1, h2, &ratio, &shift_rad);
        }

        // ============ per-row slack weights (Contingency && Vary only) ===========
        /**
         * ScenarioSweep only: the distributed-slack weight of the generators `gen_ids` in
         * each row, one row per simulation and one column per id: the raw (un-normalised)
         * weight set_gen_slack_weight takes, 0 taking the generator out of that row's slack. A
         * NaN cell keeps the grid's weight. The row solves, and reports its generators'
         * active power and their limit violations, as the grid would with those weights:
         * they are values of the Jacobian's slack column, never its pattern.
         *
         * Which buses share the slack is the grid's, fixed for the batch: compute() refuses
         * a positive weight to a generator standing on a bus without a slack participant
         * in the grid (let a unit there join with set_gen_can_join_slack, and give it 0 in the rows where
         * it takes no share), and one the row's topological action moves or reactivates. A
         * row leaving no participant puts the whole slack on the reference bus. A row
         * disconnecting a generator ignores its weight.
         *
         * Locks / checks the number of simulations. Replaces what an earlier call gave; an
         * empty `gen_ids` clears it. Refuses an id out of range or named twice, a matrix
         * of another shape and a value that is negative or infinite. With prebalance_active_power
         * the bounded pre-pass shares with the row's weights too. Under outer loops the
         * DistributedSlack loop shares with them; only a unit able to take part in the grid's
         * slack (can_join_slack) may get a positive weight there in a row keeping it
         * connected, and such a row does not resume the "n" solve's loops
         * (init_from_n_powerflow): it starts from the grid's targets.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_gen_slack_weights(const Eigen::Ref<const IntVect> & gen_ids,
                                   const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & weights) {
            _set_slack_weights(_gen_slack_weights_, static_cast<size_t>(_grid_model.get_generators_as_data().nb()),
                               "set_gen_slack_weights", gen_ids, weights);
        }
        /** ScenarioSweep only: the same for the storage units `storage_ids` (set_storage_slack_weight). */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_storage_slack_weights(const Eigen::Ref<const IntVect> & storage_ids,
                                       const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & weights) {
            _set_slack_weights(_storage_slack_weights_, static_cast<size_t>(_grid_model.get_storages().nb()),
                               "set_storage_slack_weights", storage_ids, weights);
        }
        /**
         * ScenarioSweep only: row i, column g True means "disconnect generator g for
         * step i". Unlike the two branch masks above this does NOT touch Ybus -- a
         * generator carries no admittance -- it changes two other things:
         *
         *  - the injection: that step's Sbus loses the generator's active power (and,
         *    if it does not regulate voltage, its reactive setpoint too), and the
         *    distributed slack is re-weighted without it. The lost MW is picked up by
         *    the slack; a caller wanting redispatch says so with modify_gen_p.
         *  - the labelling: when the LAST generator regulating its own bus' voltage is
         *    taken out, that bus stops being PV and becomes PQ for the step. Its
         *    magnitude is then solved for instead of held at the setpoint.
         *
         * The second is what would normally cost a fresh symbolic factorization per
         * row. It does not here: every bus that can flip is given a Vm unknown and a Q
         * equation once, up front, so the Jacobian sparsity is the union over all the
         * steps, and each step merely pins the Q row of the buses that are still PV
         * (see _maybe_prepare_gen_contingency / NRSystem::set_pv_pinned_buses). One
         * analysis, one factorization, refactorizations after that -- as before.
         *
         * A generator that is a controller of a voltage-control group leaves its group for
         * the row (see _maybe_prepare_gen_contingency); a row taking out every controller of
         * a group regulating a slack bus is left out of the batch.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_gens(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(_grid_model.get_generators_as_data().nb()),
                             "set_contingency_gens");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_gens");
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();

            sbus_policy_.gen_off = mask;
        }
        /**
         * ScenarioSweep only: row i, column s True means "disconnect shunt s for step
         * i". A shunt is an admittance: the row loses its diagonal coefficient (AC; in DC
         * its active part leaves Pbus), as a branch mask edits Ybus. Refused by compute()
         * for a shunt that regulates a voltage when the grid's outer loops hold a
         * ShuntVoltageControl one (the shunt's sections are that loop's, which does not
         * know of a row taking it out).
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_shunts(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(_grid_model.get_shunts().nb()), "set_contingency_shunts");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_shunts");
            // a Ybus edit, registered like the branch masks (L2)
            clear_batch_inputs();

            ybus_policy_.shunt_mask = mask;
        }
        /**
         * ScenarioSweep only: row i, column l True means "disconnect load l for step i".
         * An injection only: the row's load power (its own modify_load_p / modify_load_q
         * row, or the grid's) leaves its Sbus; what that changes in the balance is made up
         * by the distributed slack (shared OLF-like before the solve with
         * prebalance_active_power). A row naming a load in both this mask and its topological
         * action keeps it out: the contingency wins (see set_topo_actions).
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_loads(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(_grid_model.get_loads_as_data().nb()), "set_contingency_loads");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_loads");
            // an injection, as modify_load_p: rebuilt at every compute(), nothing settled
            // about the batch depends on it -- except, with topological actions, what each
            // row's action plays (the contingency wins, see _contingency_wins), settled with
            // the batch inputs (L2). So are the rows left out as they trip a regulated load
            // (_undo_projected_trips: before the mask is replaced)
            if(!topo_actions_.empty() || _some_unit_regulates(TerminalKind::LOAD) || _grid_model.has_detailed_topology()) clear_batch_inputs();
            sbus_policy_.load_off = mask;
        }

        /**
         * ScenarioSweep only: row i, column s True means "disconnect static generator s for
         * step i". An injection only, as set_contingency_loads: the row's active power (its
         * own modify_sgen_p row, or the grid's) and the reactive setpoint leave its Sbus.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_sgens(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(_grid_model.get_static_generators().nb()), "set_contingency_sgens");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_sgens");
            if(_some_unit_regulates(TerminalKind::SGEN) || _grid_model.has_detailed_topology()) clear_batch_inputs();  // as for the loads
            sbus_policy_.sgen_off = mask;
        }

        /**
         * ScenarioSweep only: row i, column s True means "disconnect storage unit s for step
         * i". It leaves the row's injection and its share of the distributed slack; the last
         * controller of a bus turns that bus PQ for the row, as set_contingency_gens does it.
         * One standing on a bus a control group holds leaves the row out of the batch
         * (BATCH_UNSUPPORTED). A row naming a unit in both this mask and its topological
         * action keeps it out: the contingency wins (see set_topo_actions).
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_storages(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(_grid_model.get_storages().nb()), "set_contingency_storages");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_storages");
            // settled once per batch, with the rows' Ybus edits (L2)
            clear_batch_inputs();
            ybus_policy_.storage_mask = mask;
        }

        /**
         * ScenarioSweep only: row i, column s True means "disconnect static var compensator
         * s for step i": its fixed reactive injection and its b0 leave the row, and one in
         * voltage mode its control group. One carrying a standby automaton or frozen at a
         * reactive limit leaves the row out of the batch (BATCH_UNSUPPORTED).
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_svcs(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(_grid_model.get_svcs().nb()), "set_contingency_svcs");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_svcs");
            // a Ybus edit (its b0) and what is settled per row (L2)
            clear_batch_inputs();
            ybus_policy_.svc_mask = mask;
        }

        /**
         * ScenarioSweep only: row i, column h True means "disconnect hvdc line h for step i":
         * both its converter stations leave the row, the bus a regulating one was the last to
         * hold turning PQ. In DC, one in AC emulation leaves the row out of the batch
         * (BATCH_UNSUPPORTED).
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_contingency_hvdcs(const Eigen::Ref<const BoolMat> & mask) {
            _check_cols_bool(mask, static_cast<Eigen::Index>(_grid_model.get_dclines().nb()), "set_contingency_hvdcs");
            _lock_or_check_nb_steps(mask.rows(), "set_contingency_hvdcs");
            // settled once per batch, with the rows' Ybus edits (L2)
            clear_batch_inputs();
            ybus_policy_.hvdc_mask = mask;
        }

        /**
         * ScenarioSweep only: one topological action per row (a `TopoAction`, grid2op
         * semantics: set_bus on loads / generators / storage units / line and trafo
         * ends, set_line_status), played by that row on top of its injections and
         * masks. An action that changes nothing is a plain row.
         *
         * Every action is checked against the grid here (the element and the busbar
         * exist, no contradiction -- see TopoAction::check_validity) and a
         * `std::invalid_argument` naming the row is raised, nothing registered, if one
         * is invalid. What a row plays is settled at compute() (see
         * _maybe_resolve_topology): disconnections -- a branch (set_line_status -1, or
         * set_bus -1 on one of its ends), a generator, a load or a storage unit (set_bus
         * -1), a branch or a generator exactly as the set_contingency_* masks do it --
         * and reconnections and moves between busbars, which create a bus or merge two.
         * The whole sweep keeps one symbolic analysis: the solver labelling holds the
         * union of the buses the rows use, the admittance entries a row writes are
         * reserved up front, and a row is value edits only. Refused, for now, are the
         * cases listed at _maybe_resolve_topology (TODO in the changelog).
         *
         * The contingency wins: an element a row's masks (set_contingency_lines / _trafos
         * / _gens / _loads / _storages) take out stays out whatever the row's action says
         * of it -- a reconnection, a move, a disconnection -- and the rest of the action
         * applies (see _contingency_wins). Until 1.4.0 such a row was refused.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_topo_actions(const std::vector<TopoAction> & actions) {
            std::vector<TopoAction> checked;
            checked.reserve(actions.size());
            for(size_t i = 0; i < actions.size(); ++i){
                TopoAction act = actions[i];
                try{
                    act.check_validity(_grid_model);
                }catch(const std::exception & exc_){
                    std::ostringstream msg;
                    msg << algo_name() << "::set_topo_actions: action " << i << " is invalid: " << exc_.what();
                    throw std::invalid_argument(msg.str());
                }
                checked.push_back(act);
            }
            _lock_or_check_nb_steps(static_cast<Eigen::Index>(actions.size()), "set_topo_actions");
            // a registration that reaches L1, unlike the masks: the buses the actions
            // use are part of the solver labelling (see _maybe_topo_union), so what was
            // built for the OLD actions goes, the grid cache included
            clear_grid_results();
            topo_actions_ = checked;
        }
        // the (checked) actions registered with set_topo_actions
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        const std::vector<TopoAction> & get_topo_actions() const { return topo_actions_; }

        /**
         * ScenarioSweep only: where each row starts from, instead of the batch's own seed
         * (the caller's Vinit, or the "n" solve with init_from_n_powerflow). `row_seed[i]` is
         * the index in `seeds` of row i's, -1 for none; several rows may share one.
         *
         * A seed gives the row's starting voltages on the grid's buses (a bus it holds no
         * value for starts from the batch's seed) and, for an algorithm that runs outer loops,
         * where they resume: the state another solve left them in (BatchRowSeed::outer, as
         * LSGrid::set_outer_resume_point does for a one-off solve). The row's equations are its
         * own: a seed changes where the Newton starts and the loops' starting state, not what
         * the row solves. Kept until clear() or the next call; it locks the row count as the
         * other per-row setters do.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void set_row_seeds(const std::vector<BatchRowSeed> & seeds, const std::vector<int> & row_seed) {
            const Eigen::Index nb_bus = static_cast<Eigen::Index>(_grid_model.total_bus());
            for(size_t k = 0; k < seeds.size(); ++k){
                if(seeds[k].V.size() != 0 && seeds[k].V.size() != nb_bus){
                    std::ostringstream exc_;
                    exc_ << algo_name() << "::set_row_seeds: seed " << k << " holds " << seeds[k].V.size()
                         << " voltages, the grid has " << nb_bus << " buses (or give none).";
                    throw std::invalid_argument(exc_.str());
                }
            }
            for(size_t i = 0; i < row_seed.size(); ++i){
                if(row_seed[i] < -1 || row_seed[i] >= static_cast<int>(seeds.size())){
                    std::ostringstream exc_;
                    exc_ << algo_name() << "::set_row_seeds: row " << i << " names seed " << row_seed[i]
                         << ", there are " << seeds.size() << " (-1 for none).";
                    throw std::invalid_argument(exc_.str());
                }
            }
            _lock_or_check_nb_steps(static_cast<Eigen::Index>(row_seed.size()), "set_row_seeds");
            _row_seeds_ = seeds;
            _row_seed_of_ = row_seed;
        }
        // the seed of each row (-1: none), see set_row_seeds
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        const std::vector<int> & get_row_seeds() const { return _row_seed_of_; }

        // the branches (gridmodel numbering, powerlines then transformers, sorted) row
        // `row` disconnects, by its masks and by its topological action together --
        // what the row's flows are zeroed for and its current checks skip. Needs a
        // compute() (the actions are resolved there).
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        std::vector<int> get_row_disconnected_branches(Eigen::Index row) const {
            if(row < 0 || row >= _nb_steps_locked){
                std::ostringstream exc_;
                exc_ << algo_name() << "::get_row_disconnected_branches: row " << row
                     << " does not exist, the batch has " << _nb_steps_locked << " rows.";
                throw std::out_of_range(exc_.str());
            }
            // resolved, not converged: a batch whose "n" case diverged still knows what
            // each row disconnects (ScenarioSweep.run() reports it for that case too)
            if(!topo_actions_.empty() && !_topo_resolved_){
                std::ostringstream exc_;
                exc_ << algo_name() << "::get_row_disconnected_branches: the topological actions "
                        "are resolved by compute(); call it first.";
                throw std::runtime_error(exc_.str());
            }
            return ybus_policy_.branch_ids_for_row(row, n_line_);
        }

        // ========== legacy contingency-list API (Contingency && !Vary only) ======
        // ContingencyAnalysis only -- deliberately NOT unified with
        // set_contingency_lines/trafos above (two genuinely different usages -- a
        // shared base case with an arbitrary set of distinct scenarios here, vs. one
        // contingency per row paired with that row's own injection on ScenarioSweep).
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_all_n1(){
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();
            for(int l_id = 0; l_id < static_cast<int>(n_total_); ++l_id){
                ybus_policy_.li_defaults.insert(_branch_contingency({l_id}));
            }
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_n1(int line_id){
            _check_ok_el(line_id);
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();
            ybus_policy_.li_defaults.insert(_branch_contingency({line_id}));
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_multiple_n1(const std::vector<int> & vect_n1s){
            for(const auto line_id : vect_n1s) _check_ok_el(line_id);
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();
            for(const auto line_id : vect_n1s){
                ybus_policy_.li_defaults.insert(_branch_contingency({line_id}));
            }
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_nk(const std::vector<int> & vect_nk){
            for(const auto line_id : vect_nk) _check_ok_el(line_id);
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();
            ybus_policy_.li_defaults.insert(_branch_contingency(vect_nk));
        }
        /**
         * ContingencyAnalysis only: one contingency tripping, together, the branches
         * (lines then transformers), the shunts, the loads and the generators given (any
         * of the four may be empty, not all). A contingency registers once: adding one
         * already registered changes nothing.
         *
         *  - a branch is taken out of Ybus, as add_nk does;
         *  - a shunt too: it is an admittance, one diagonal coefficient (AC; in DC its
         *    active part leaves Pbus). Refused by compute() when the shunt regulates a
         *    voltage and the grid's outer loops hold a ShuntVoltageControl one (the
         *    shunt's sections are that loop's, which does not know of a row taking it out);
         *  - a load leaves the row's injection, its active and reactive power;
         *  - a generator leaves it too (its active power, and the reactive setpoint of
         *    one that does not regulate voltage), and the distributed slack is
         *    re-weighted without it. When it is the last one regulating its own bus,
         *    that bus turns PQ for the row, as set_contingency_gens does it on a
         *    ScenarioSweep (the same machinery, see _maybe_prepare_gen_contingency). A
         *    controller of a voltage-control group leaves its group for the row.
         *  - a branch of `branch_ids_side1` (`branch_ids_side2`) is opened at side 1 (2)
         *    only: its other end stays connected and keeps the Kron-reduced part of the
         *    branch (its charging), as a branch open at one end in the grid does. That
         *    is OpenLoadFlow's model of a branch whose breaker opens at one end only.
         *    For the flows, the current checks and the outer loops it counts as open.
         *    Named at both ends, or also in `branch_ids`, it is opened at both.
         *  - a static generator leaves the row's injection (its active and reactive power).
         *  - a storage unit too (its reactive setpoint when it does not regulate voltage), and
         *    the distributed slack is re-weighted without it. The last controller of its bus
         *    turns that bus PQ, as a generator; one on a bus a control group holds is
         *    refused by compute().
         *  - a static var compensator leaves the row: its fixed reactive injection and its b0;
         *    in voltage mode, it leaves its control group, the regulated bus going free. One
         *    carrying a standby automaton or frozen at a reactive limit is refused by compute().
         *  - an HVDC line stops transmitting: both converter stations leave the row's
         *    injection. The bus a regulating station was the last to hold turns PQ, or it leaves
         *    its control group. One in AC emulation stops too; compute() refuses that in DC.
         * What it loses is made up by the distributed slack (prebalance_active_power shares
         * it OLF-like before the solve), and a bus it strands is handled as a branch
         * contingency strands one (handle_disconnected_grid).
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_contingency(const std::vector<int> & branch_ids,
                             const std::vector<int> & shunt_ids,
                             const std::vector<int> & load_ids,
                             const std::vector<int> & gen_ids,
                             const std::vector<int> & branch_ids_side1 = std::vector<int>(),
                             const std::vector<int> & branch_ids_side2 = std::vector<int>(),
                             const std::vector<int> & sgen_ids = std::vector<int>(),
                             const std::vector<int> & storage_ids = std::vector<int>(),
                             const std::vector<int> & svc_ids = std::vector<int>(),
                             const std::vector<int> & hvdc_ids = std::vector<int>()){
            const ContingencyElements cont = _checked_contingency(branch_ids, shunt_ids, load_ids, gen_ids, "add_contingency",
                                                                  branch_ids_side1, branch_ids_side2, sgen_ids, storage_ids, svc_ids, hvdc_ids);
            // a contingency registration (L2), as add_nk
            clear_batch_inputs();
            ybus_policy_.li_defaults.insert(cont);
        }
        // shortcuts: one contingency tripping these shunts / loads / generators only
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_contingency_shunt(const std::vector<int> & shunt_ids){
            const ContingencyElements cont = _checked_contingency({}, shunt_ids, {}, {}, "add_contingency_shunt");
            clear_batch_inputs();
            ybus_policy_.li_defaults.insert(cont);
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_contingency_load(const std::vector<int> & load_ids){
            const ContingencyElements cont = _checked_contingency({}, {}, load_ids, {}, "add_contingency_load");
            clear_batch_inputs();
            ybus_policy_.li_defaults.insert(cont);
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_contingency_gen(const std::vector<int> & gen_ids){
            const ContingencyElements cont = _checked_contingency({}, {}, {}, gen_ids, "add_contingency_gen");
            clear_batch_inputs();
            ybus_policy_.li_defaults.insert(cont);
        }
        // removes the contingency tripping exactly these elements; whether there was one
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        bool remove_contingency(const std::vector<int> & branch_ids,
                                const std::vector<int> & shunt_ids,
                                const std::vector<int> & load_ids,
                                const std::vector<int> & gen_ids,
                                const std::vector<int> & branch_ids_side1 = std::vector<int>(),
                                const std::vector<int> & branch_ids_side2 = std::vector<int>(),
                                const std::vector<int> & sgen_ids = std::vector<int>(),
                                const std::vector<int> & storage_ids = std::vector<int>(),
                                const std::vector<int> & svc_ids = std::vector<int>(),
                                const std::vector<int> & hvdc_ids = std::vector<int>()){
            const ContingencyElements cont = _checked_contingency(branch_ids, shunt_ids, load_ids, gen_ids, "remove_contingency",
                                                                  branch_ids_side1, branch_ids_side2, sgen_ids, storage_ids, svc_ids, hvdc_ids);
            clear_batch_inputs();
            return ybus_policy_.li_defaults.erase(cont) >= 1;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        bool remove_n1(int line_id){
            _check_ok_el(line_id);
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();
            auto nb_removed = ybus_policy_.li_defaults.erase(_branch_contingency({line_id}));
            return nb_removed >= 1;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        size_t remove_multiple_n1(const std::vector<int> & vect_n1s){
            for(const auto line_id : vect_n1s) _check_ok_el(line_id);
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();
            size_t nb_removed = 0;
            for(const auto line_id : vect_n1s){
                nb_removed += ybus_policy_.li_defaults.erase(_branch_contingency({line_id}));
            }
            return nb_removed;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        bool remove_nk(const std::vector<int> & vect_nk){
            for(const auto line_id : vect_nk) _check_ok_el(line_id);
            // a contingency registration (L2): what the graph walk settled about the
            // OLD set, the masks and the reserved pv/pq structure all go with it
            clear_batch_inputs();
            auto nb_removed = ybus_policy_.li_defaults.erase(_branch_contingency(vect_nk));
            return nb_removed >= 1;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        const std::set<ContingencyElements> & my_defaults() const {return ybus_policy_.li_defaults;}
        // the branches each contingency trips, at both ends, in row order (a contingency
        // tripping only shunts, loads or generators, or opening branches at one end, lists
        // none of those: see my_contingencies)
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<std::vector<int> > my_defaults_vect() const {
            std::vector<std::vector<int> > res;
            res.reserve(ybus_policy_.li_defaults.size());
            for(const auto & cont: ybus_policy_.li_defaults){
                res.push_back(std::vector<int>(cont.branches.begin(), cont.branches.end()));
            }
            return res;
        }
        // every branch each contingency opens, at both ends or at one, in row order: what
        // the flows, the current checks and the outer loops see as open (see add_contingency)
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<std::vector<int> > _branches_out_vect() const {
            std::vector<std::vector<int> > res;
            res.reserve(ybus_policy_.li_defaults.size());
            // (li_rows: with what the switches disconnect besides)
            if(ybus_policy_.li_rows.size() == ybus_policy_.li_defaults.size()){
                for(const auto & cont: ybus_policy_.li_rows) res.push_back(cont.branches_out());
            } else {
                for(const auto & cont: ybus_policy_.li_defaults) res.push_back(cont.branches_out());
            }
            return res;
        }
        // everything each contingency trips, in row order: (branches, shunts, loads,
        // generators, branches opened at side 1 only, at side 2 only, static generators, storage
        // units, static var compensators, hvdc lines), each sorted
        using ContingencyTuple = std::tuple<std::vector<int>, std::vector<int>, std::vector<int>, std::vector<int>,
                                            std::vector<int>, std::vector<int>, std::vector<int>, std::vector<int>,
                                            std::vector<int>, std::vector<int> >;
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<ContingencyTuple> my_contingencies() const {
            std::vector<ContingencyTuple> res;
            res.reserve(ybus_policy_.li_defaults.size());
            for(const auto & cont: ybus_policy_.li_defaults){
                res.push_back(ContingencyTuple(std::vector<int>(cont.branches.begin(), cont.branches.end()),
                                               std::vector<int>(cont.shunts.begin(), cont.shunts.end()),
                                               std::vector<int>(cont.loads.begin(), cont.loads.end()),
                                               std::vector<int>(cont.gens.begin(), cont.gens.end()),
                                               std::vector<int>(cont.branches_side1.begin(), cont.branches_side1.end()),
                                               std::vector<int>(cont.branches_side2.begin(), cont.branches_side2.end()),
                                               std::vector<int>(cont.sgens.begin(), cont.sgens.end()),
                                               std::vector<int>(cont.storages.begin(), cont.storages.end()),
                                               std::vector<int>(cont.svcs.begin(), cont.svcs.end()),
                                               std::vector<int>(cont.hvdcs.begin(), cont.hvdcs.end())));
            }
            return res;
        }

        // ================= remedial actions (ContingencyAnalysis only) ============
        /**
         * ContingencyAnalysis only: the remedial actions a strategy may apply after its
         * contingency (a `TopoAction`, grid2op semantics: set_bus on loads / generators /
         * storage units / line and transformer ends, set_line_status), each checked against
         * the grid here: a `std::invalid_argument` naming the action is raised, and nothing
         * registered, if one is invalid. A strategy names one by its index in this list (see
         * add_strategy); refused if a registered strategy names an index the new list does
         * not have.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void set_remedial_actions(const std::vector<TopoAction> & actions){
            std::vector<TopoAction> checked;
            checked.reserve(actions.size());
            for(size_t i = 0; i < actions.size(); ++i){
                TopoAction act = actions[i];
                try{
                    act.check_validity(_grid_model);
                }catch(const std::exception & exc_){
                    std::ostringstream msg;
                    msg << algo_name() << "::set_remedial_actions: action " << i << " is invalid: " << exc_.what();
                    throw std::invalid_argument(msg.str());
                }
                checked.push_back(act);
            }
            for(const auto & strategy : _strategies_){
                if(strategy.second >= static_cast<int>(checked.size())){
                    std::ostringstream msg;
                    msg << algo_name() << "::set_remedial_actions: a registered strategy applies action "
                        << strategy.second << ", the new list has " << checked.size() << " actions. Clear the "
                           "strategies first (clear_strategies).";
                    throw std::invalid_argument(msg.str());
                }
            }
            _remedial_actions_ = checked;
            clear_batch_outputs();
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        const std::vector<TopoAction> & get_remedial_actions() const { return _remedial_actions_; }

        /**
         * ContingencyAnalysis only: a strategy -- remedial action `action_id` (see
         * set_remedial_actions) applied after the contingency tripping these elements (as
         * add_contingency takes them; the contingency is registered as well if it is not yet).
         * Registering the same pair twice changes nothing.
         *
         * compute() solves the contingencies, then, in a second batch, the strategies (see
         * get_strategy_sweep): each one is its contingency's row with its action played on
         * top, on one symbolic analysis for them all (a ScenarioSweep with topological
         * actions, see set_topo_actions there).
         *
         *  - **the contingency wins**: an element the contingency trips stays out whatever the
         *    action says of it (a reconnection, a move); the rest of the action applies.
         *  - with strategy_warm_start (the default) a strategy starts from its contingency's
         *    solution, and with outer loops resumes them from where that solve left them, as
         *    OpenLoadFlow's security analysis does: the same solution, reached in fewer
         *    iterations. A contingency that did not converge gives its strategies the batch's
         *    seed.
         *  - with strategy_condition ANY_VIOLATION only the strategies of a contingency that
         *    converged and left a limit violation are simulated.
         *  - not simulated (see get_strategy_skip_reasons): a strategy whose contingency opens a
         *    branch at one end only.
         *  - an action the strategies' batch does not support yet (a generator taking part in the
         *    distributed slack moved, ...) leaves its strategy alone out of it: that row of
         *    get_strategy_sweep() is BATCH_UNSUPPORTED, its reason in get_batch_unsupported_reasons.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void add_strategy(int action_id,
                          const std::vector<int> & branch_ids,
                          const std::vector<int> & shunt_ids,
                          const std::vector<int> & load_ids,
                          const std::vector<int> & gen_ids,
                          const std::vector<int> & branch_ids_side1 = std::vector<int>(),
                          const std::vector<int> & branch_ids_side2 = std::vector<int>(),
                          const std::vector<int> & sgen_ids = std::vector<int>(),
                          const std::vector<int> & storage_ids = std::vector<int>(),
                          const std::vector<int> & svc_ids = std::vector<int>(),
                          const std::vector<int> & hvdc_ids = std::vector<int>()){
            if(action_id < 0 || action_id >= static_cast<int>(_remedial_actions_.size())){
                std::ostringstream msg;
                msg << algo_name() << "::add_strategy: action " << action_id << " does not exist, "
                    << _remedial_actions_.size() << " remedial actions are registered (set_remedial_actions).";
                throw std::out_of_range(msg.str());
            }
            const ContingencyElements cont = _checked_contingency(branch_ids, shunt_ids, load_ids, gen_ids, "add_strategy",
                                                                  branch_ids_side1, branch_ids_side2, sgen_ids, storage_ids, svc_ids, hvdc_ids);
            if(ybus_policy_.li_defaults.count(cont) == 0){
                // a contingency registration (L2), as add_contingency
                clear_batch_inputs();
                ybus_policy_.li_defaults.insert(cont);
            }
            if(!_strategy_actions_[cont].insert(action_id).second) return;  // registered already
            _strategies_.push_back(std::make_pair(cont, action_id));
            clear_batch_outputs();
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void clear_strategies(){
            _strategies_.clear();
            _strategy_actions_.clear();
            clear_batch_outputs();
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        size_t nb_strategies() const { return _strategies_.size(); }
        // every strategy, in the order they were added: its contingency (as my_contingencies
        // gives one) and its action
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<std::pair<ContingencyTuple, int> > get_strategies() const {
            std::vector<std::pair<ContingencyTuple, int> > res;
            res.reserve(_strategies_.size());
            for(const auto & strategy : _strategies_) res.push_back(std::make_pair(_contingency_tuple(strategy.first), strategy.second));
            return res;
        }
        // the row of each strategy's contingency in this batch (as my_contingencies orders
        // them), in the order the strategies were added
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<int> get_strategy_contingency_rows() const {
            return _strategy_contingency_rows();
        }

        // which strategies are simulated (see StrategyCondition)
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        StrategyCondition get_strategy_condition() const noexcept { return _strategy_condition_; }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void set_strategy_condition(StrategyCondition val){
            _strategy_condition_ = val;
            clear_batch_outputs();
        }
        // whether a strategy starts from its contingency's solution (and outer loops), see add_strategy
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        bool get_strategy_warm_start() const noexcept { return _strategy_warm_start_; }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void set_strategy_warm_start(bool val){
            _strategy_warm_start_ = val;
            clear_batch_outputs();
        }

        // after compute(), per strategy (in the order they were added): its row in
        // get_strategy_sweep(), -1 if it was not simulated
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        const std::vector<int> & get_strategy_rows() const {
            _check_strategies_computed("get_strategy_rows");
            return _strategy_rows_;
        }
        // after compute(), per strategy: why it was not simulated, "" if it was
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        const std::vector<std::string> & get_strategy_skip_reasons() const {
            _check_strategies_computed("get_strategy_skip_reasons");
            return _strategy_skip_reasons_;
        }
        // whether the last compute() simulated at least one strategy, ie whether
        // get_strategy_sweep() has something to give
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        bool has_strategy_sweep() const noexcept { return static_cast<bool>(_strategy_sweep_); }
        /**
         * After compute(): the batch that solved the simulated strategies, one row each (see
         * get_strategy_rows) -- its voltages, flows, violations, outer-loop results, ... read as
         * on any ScenarioSweep. Its "n" case is the grid's own, as this batch's. Raises if no
         * strategy was simulated. Shared: it stays valid after the next compute(), which
         * builds another.
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::shared_ptr<BaseBatchSweep<Y, ::ls2g::SbusPolicy::Vary, INIT> > get_strategy_sweep() const {
            _check_strategies_computed("get_strategy_sweep");
            if(!_strategy_sweep_){
                std::ostringstream msg;
                msg << algo_name() << "::get_strategy_sweep: the last compute() simulated no strategy "
                    << "(see get_strategy_skip_reasons).";
                throw std::runtime_error(msg.str());
            }
            return _strategy_sweep_;
        }

        // "handle disconnected grid" mode (ContingencyAnalysis AND ScenarioSweep --
        // both edit Ybus per step, so a contingency can strand a component either
        // way; TimeSeries/InjectionSweep have no notion of a contingency at all)
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool get_handle_disconnected_grid() const {return _handle_disconnected_grid;}
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void set_handle_disconnected_grid(bool val) {
            if(val == _handle_disconnected_grid) return;
            // L2: this decides whether a contingency that strands a component is
            // masked out or skipped outright, and it is _maybe_prepare_masks() that
            // settles the reference slack and the skip mask from it.
            clear_batch_inputs();
            _handle_disconnected_grid = val;
        }

        // The rows the batch cannot solve (ContingencyAnalysis AND ScenarioSweep): per row,
        // why (empty for a row the batch supports). Such a row is reported BATCH_UNSUPPORTED (a GRID
        // LimitViolation, converged_mask() 0) instead of failing the whole compute(). Settled
        // at compute(), with the rest of what is built for the batch (L2): empty before the
        // first one.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        const std::vector<std::string> & get_batch_unsupported_reasons() const { return _row_batch_unsupported_reason_; }

        // ContingencyAnalysis only: solve the rows the batch does not support after it, one at a
        // time, with LSGrid::ac_pf on a private copy of the grid (see
        // _maybe_solve_batch_unsupported_rows). A
        // row solved that way keeps its reason. Off by default. Not L2: it decides what runs
        // after the batch, not what the batch is built from.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        bool get_batch_unsupported_fallback() const noexcept { return _batch_unsupported_fallback_; }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void set_batch_unsupported_fallback(bool val) {
            if(val == _batch_unsupported_fallback_) return;
            clear_batch_outputs();  // the results were computed with the other value
            _batch_unsupported_fallback_ = val;
        }

        // OLF-style bounded redistribution of the active power a row loses (a generator
        // contingency, an island cut off in "handle disconnected grid" mode) BEFORE its
        // solve, the saturated units leaving that row's distributed slack -- see
        // _prepare_slack_redistribution and SlackRedistribution.hpp. Off by default.
        // Not L2: the pre-pass is rebuilt at every compute() (it depends on the
        // per-row injections, which a second compute() comes to change).
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool get_prebalance_active_power() const {return _prebalance_active_power_;}
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void set_prebalance_active_power(bool val) {_prebalance_active_power_ = val;}

        // limit violations (ContingencyAnalysis AND ScenarioSweep -- see
        // get_violations()/get_violations_n() below; deliberately NO
        // converged()/converged_n() equivalent here: a non-converged row's
        // get_violations() entry already carries a GRID/NOT_SIMULATED-or-DIVERGENCE
        // sentinel LimitViolation, so a separate convergence flag would be
        // redundant. converged()/converged_n() stay ContingencyAnalysis-only,
        // unchanged, below.)
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool get_compute_limit_violations() const noexcept {return _compute_limit_violations_;}
        // What this flag invalidates is only the RESULTS (L3): whether violations are
        // recorded changes nothing about the grid, the Jacobian or the "n" solve. It
        // nonetheless clear()s the whole object, registrations included -- a contract
        // that predates the cache levels and is explicitly tested (see
        // test_ContingencyAnalysis_limit_violations.py's
        // test_setter_toggle_clears_and_raises_when_off), so it stays. The established convention is therefore to set
        // this flag FIRST, before handle_disconnected_grid / registering any
        // contingency or injection -- ContingencyAnalysis's 2-arg constructor enforces
        // this implicitly; ScenarioSweep has no such constructor and must follow the
        // same order explicitly (see its own tests / scenarioSweep.py).
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void set_compute_limit_violations(bool val){
            if(val == _compute_limit_violations_) return;
            _compute_limit_violations_ = val;
            clear();
        }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        real_type get_violation_threshold() const noexcept {return _violation_threshold_;}
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void set_violation_threshold(real_type val){
            if(!(val > 0. && val <= 1.)){
                std::ostringstream exc_;
                exc_ << algo_name() << "::set_violation_threshold: the threshold should be "
                        "a real number in the range ]0., 1.] (got " << val << ").";
                throw std::runtime_error(exc_.str());
            }
            // L3: a tighter threshold reports violations the recorded ones do not
            // contain, so those have to be recomputed. Nothing else changes -- the
            // same grid, the same batch, the same solve.
            if(val < _violation_threshold_) clear_batch_outputs();
            _violation_threshold_ = val;
        }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        real_type get_violation_rel_tol() const noexcept {return _violation_rel_tol_;}
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void set_violation_rel_tol(real_type val){
            const std::string fun_name = std::string(algo_name()) + "::set_violation_rel_tol";
            batch_sweep_detail::check_violation_rel_tol(val, fun_name.c_str());
            if(val == _violation_rel_tol_) return;
            // L3, like set_violation_threshold -- but either direction: a larger tolerance
            // drops recorded violations as surely as a smaller one adds some
            clear_batch_outputs();
            _violation_rel_tol_ = val;
        }
        // Leave out of a row's get_violations() the violations the base case ("n") already has
        // and that this row does not make worse by more than these thresholds (see
        // ViolationIncreaseThresholds for the rule). The default reports everything.
        // get_violations_n() and the GRID entries (a row with no solution) are not concerned.
        // L3, like violation_rel_tol: any change modifies what a row records.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        const ViolationIncreaseThresholds & get_violation_increase_thresholds() const noexcept {
            return _violation_increase_thresholds_;
        }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void set_violation_increase_thresholds(const ViolationIncreaseThresholds & val){
            const std::string fun_name = std::string(algo_name()) + "::set_violation_increase_thresholds";
            batch_sweep_detail::check_violation_increase_thresholds(val, fun_name.c_str());
            if(val == _violation_increase_thresholds_) return;
            clear_batch_outputs();
            _violation_increase_thresholds_ = val;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        const std::vector<char> & converged() const {
            _check_limit_violations_enabled("converged");
            return _converged;
        }
        // per-row converged mask, available on EVERY instantiation (TimeSeries /
        // InjectionSweep / ContingencyAnalysis / ScenarioSweep) unconditionally --
        // unlike converged() above (ContingencyAnalysis-only, and gated behind
        // compute_limit_violations=True), this is always sized to nb_steps() and
        // always populated by compute(), no setup required. Row i is 1 iff that row
        // was both invertible and reported convergence by the solver; a row an
        // aborted TimeSeries chain never reaches (see _run_range's
        // BatchInitKind::FromPreviousStep early return) reads as 0, same as an
        // outright divergence -- indistinguishable from the caller's point of view,
        // which matches nb_solved()/nb_converged()'s own "never attempted" == "did
        // not converge" convention.
        const std::vector<char> & converged_mask() const { return _converged_mask_; }
        // The angle reference of the results. get_angle_ref_bus(): the bus (gridmodel id) the
        // last compute() solved its rows with -- the one the user set on the grid
        // (LSGrid::set_angle_ref_bus), or else, in the masked loop (handle_disconnected_grid,
        // or topological actions: _mask_mode), the bus the fewest rows strand, the grid's angle
        // reference among them if it is one, else the grid's selection rule among them
        // (pick_angle_ref_bus), or else the grid's angle reference. A one-off ac_pf takes the
        // grid's angle reference (LSGrid::get_angle_ref_bus): when some row strands it and the
        // user did not set it, the two differ by a rotation of the angles (issue #326);
        // -1 before a compute(). get_row_angle_ref_bus(): per row, the bus that row's angles
        // are measured from, -1 for a row with no converged solution. It is the batch's
        // reference on every row the batch solves; a row the fallback solves
        // (ContingencyAnalysis, set_batch_unsupported_fallback) can read another bus: one that
        // strands the batch's reference is solved on its main component, where
        // LSGrid::consider_only_main_component gives the reference to another bus.
        int get_angle_ref_bus() const { return _angle_ref_bus_; }
        const std::vector<int> & get_row_angle_ref_bus() const { return _row_angle_ref_bus_; }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        const std::vector<std::vector<LimitViolation> > & get_violations() const {
            _check_limit_violations_enabled("get_violations");
            return _violations;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        bool converged_n() const {
            _check_limit_violations_enabled("converged_n");
            return _converged_n_;
        }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        const std::vector<LimitViolation> & get_violations_n() const {
            _check_limit_violations_enabled("get_violations_n");
            return _violations_n_;
        }

        // ---- physical-limit checks (EVERY instantiation) ---------------------------
        // Opt in to the checks whose violation says the converged row is not a state the
        // grid can reach at all -- ViolationCategory::PHYSICAL -- or that it leaves a control
        // an outer loop would apply -- ViolationCategory::CONTROL --, as opposed to the
        // operational limits `compute_limit_violations` reports (a voltage band, a thermal
        // rating: states the grid does reach and should not sit in). Each one a
        // condition an OpenLoadFlow outer loop acts on -- reported, and only enforced when the
        // algorithm runs the loops (NROuter_*, after which they have nothing left to report):
        //
        //   * the REACTIVE CAPABILITY of each bus whose voltage is held by machines
        //     (LOW_Q / HIGH_Q on the BUS): did it need more reactive power than the sum of
        //     what its voltage-regulating generators, hvdc converter stations and
        //     voltage-mode SVCs can produce? `ReactiveLimits`' own trigger;
        //   * the RELEASE of each PQ generator the caller flagged as pinned at a reactive
        //     limit (LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q on the GENERATOR, see
        //     GenPvReleaseCheck.hpp and LSGrid::set_gen_can_be_pv): does the bus it would
        //     regulate sit below its target while the machine absorbs all it can (or above
        //     while it produces all it can)? The other direction of the same
        //     `ReactiveLimits` loop, PQ -> PV;
        //   * the SWITCH ON of each idle SVC the caller flagged as carrying a standby
        //     automaton (LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY on the SVC, see
        //     SvcStandbyCheck.hpp and LSGrid::set_svc_standby): does the bus it regulates
        //     sit outside the automaton's voltage thresholds? OpenLoadFlow's
        //     `MonitoringVoltageOuterLoop`;
        //   * the OWN BUS of each generator regulating a remote bus
        //     (LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL on the GENERATOR):
        //     does holding the remote target take it outside the realistic range?
        //     `ReactiveLimits`' trigger in its robust remote voltage control mode;
        //   * the ACTIVE POWER of each angle-droop ("AC emulation") hvdc line still in the
        //     linear regime (HIGH_P on the HVDC, see HvdcPCheck.hpp): did it transmit more
        //     than `pmax_1to2_mw` / `pmax_2to1_mw` allow in that direction? OpenLoadFlow's
        //     `HvdcAcEmulationLimits`;
        //   * the RELEASE of each angle-droop hvdc line the caller flagged as frozen at its
        //     active power limit (HVDC_AC_EMULATION_RELEASE on the HVDC, see HvdcPCheck.hpp and
        //     LSGrid::set_hvdc_ac_emulation_frozen): would its droop ask for less than that
        //     limit? The other half of the same `HvdcAcEmulationLimits` loop;
        //   * the ACTIVE POWER of each generator and each storage unit carrying the
        //     DISTRIBUTED SLACK (LOW_P / HIGH_P on the GENERATOR / STORAGE, see
        //     GenPCheck.hpp): the slack is solved inside the Jacobian by participation
        //     factors that know nothing about limits, so `target_p + share` can land beyond
        //     `min_p_mw` / `max_p_mw`. OpenLoadFlow's `DistributedSlack`, whose whole job is
        //     to take a saturated machine out of the distribution and re-share what is left.
        //
        // Available on all four instantiations (unlike compute_limit_violations, which is
        // contingency-only): a time series that walks a load curve is exactly as likely to
        // ask a bus for reactive power it does not have, or a machine for active power it
        // cannot deliver, as a contingency is.
        //
        // WHAT EACH CHECK NEEDS. The hvdc ones need only the bus angles and the active-power
        // one only the slack the row distributed -- both of which every algorithm leaves
        // behind, AC and DC alike. The reactive one needs an AC algorithm that publishes
        // its per-bus mismatch (BaseAlgo::fills_bus_mismatch -- every built-in AC family
        // does; a plugin solver has to opt in), and compute() raises for one that does not
        // rather than reporting nothing. In DC it is simply not applicable: a DC powerflow
        // has no reactive power at all, so a DC batch reports the active-power checks
        // and nothing is hidden by it. The release check needs a voltage magnitude, so it
        // is AC only too, and the flags themselves (LSGrid::set_gen_can_be_pv): a grid with
        // none reports nothing there. Same for the standby SVC check (voltage magnitudes,
        // LSGrid::set_svc_standby) and the remote voltage control one (voltage magnitudes).
        // The active-power check also needs the limits
        // themselves, which are optional (LSGrid::set_gen_p_limits /
        // set_storage_p_limits): a grid that has none simply reports nothing there.
        //
        // Setting this drops this batch's base case and results, but NOT its registrations
        // (the contingencies / injections), so unlike compute_limit_violations -- which
        // clear()s the whole object -- it can be set at any point before compute().
        // ---- generator results per row (opt-in) ----------------------------------------
        // Every converged row records the active and reactive output of every generator,
        // by the rules LSGrid::compute_results publishes them with after a single solve
        // (LSGrid::generator_results: the setpoint plus the share of the distributed slack,
        // the reactive output the algorithm solved or the bus' residual split by reactive
        // range). A generator the row disconnects, or strands on a bus it masks, reads 0.
        // Off by default: it reads the row's mismatch and allocates per row. Takes effect
        // at the next compute(); changes nothing a kept base case is made of.
        bool get_compute_gen_results() const noexcept {return _compute_gen_results_;}
        void set_compute_gen_results(bool val){ _compute_gen_results_ = val; }
        // (nb_rows, 2 * nb_gen), row-major: generator g of row i at columns 2g (P, MW) and
        // 2g + 1 (Q, MVAr). Empty if the last compute() did not record them.
        const RealMat & get_gen_results() const { return _gen_results_; }

        bool get_compute_physical_violations() const noexcept {return _compute_physical_violations_;}
        void set_compute_physical_violations(bool val){
            if(val == _compute_physical_violations_) return;
            _compute_physical_violations_ = val;
            // L2, not L3: the base case's own report (get_physical_violations_n) can only be
            // read off the solve that built it, and a kept base case is not re-solved. So
            // a change of what is reported has to drop that base case with the results.
            clear_batch_inputs();
        }
        // Absolute slack on every comparison these checks make, so that an element resting
        // exactly on its limit is not reported over solver noise: a violation needs
        // `value > limit + tol` (or, for LOW_Q, `value < limit - tol`). Defaults to 1e-4,
        // well above what a converged solve leaves behind and well below anything
        // meaningful. In MVA: one noise floor for both halves, since MW and MVAr are the
        // same scale and this is a numerical threshold rather than a physical parameter.
        real_type get_physical_violation_tol_mva() const noexcept {return _physical_tol_mva_;}
        void set_physical_violation_tol_mva(real_type val){
            // isfinite unqualified, like everywhere else in this header (see the note on
            // the <math.h> include at the top)
            if(!(val >= 0.) || !isfinite(val)){
                std::ostringstream exc_;
                exc_ << algo_name() << "::set_physical_violation_tol_mva: the tolerance should "
                        "be a finite, non-negative number of MVA (got " << val << ").";
                throw std::runtime_error(exc_.str());
            }
            // any change, in either direction: a smaller tolerance reports violations the
            // recorded ones do not contain, a larger one leaves recorded ones that should
            // no longer be reported. L2 for the same reason as the flag above.
            if(val != _physical_tol_mva_) clear_batch_inputs();
            _physical_tol_mva_ = val;
        }
        // The same, for the comparisons made on a voltage: the PQ -> PV release check
        // (GenPvReleaseCheck.hpp) reports a flagged machine whose regulated voltage is
        // below (at min_q) or above (at max_q) its target by more than this, in pu, and the
        // standby SVC check (SvcStandbyCheck.hpp) a flagged SVC whose regulated voltage is
        // outside its automaton's thresholds by more than this. A separate knob because a
        // voltage and a power are not the same scale.
        real_type get_physical_violation_tol_vm_pu() const noexcept {return _physical_tol_vm_pu_;}
        void set_physical_violation_tol_vm_pu(real_type val){
            if(!(val >= 0.) || !isfinite(val)){
                std::ostringstream exc_;
                exc_ << algo_name() << "::set_physical_violation_tol_vm_pu: the tolerance should "
                        "be a finite, non-negative number of pu (got " << val << ").";
                throw std::runtime_error(exc_.str());
            }
            if(val != _physical_tol_vm_pu_) clear_batch_inputs();
            _physical_tol_vm_pu_ = val;
        }
        /**
         * Per row: the physical limits this row's solution leaves. A row that did not
         * converge (or that was never simulated) has an EMPTY entry rather than a sentinel
         * -- ask converged_mask() to tell that apart from "converged, no violation". Every
         * entry has category PHYSICAL, and one of these shapes:
         *
         *   - element_type BUS, element_id the grid bus id, violation_type LOW_Q / HIGH_Q,
         *     `value` the reactive power the machines holding that bus had to produce
         *     (MVAr) and `limit` their summed capability;
         *   - element_type GENERATOR, element_id the generator id, violation_type
         *     LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q, `value` the voltage of the bus
         *     that flagged PQ machine would regulate and `limit` its target, both in kV;
         *   - element_type SVC, element_id the svc id, violation_type
         *     LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY, `value` the voltage of the
         *     bus that flagged idle standby SVC regulates and `limit` the automaton's
         *     threshold, both in kV;
         *   - element_type GENERATOR, element_id the generator id, violation_type
         *     LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL, `value` the voltage of
         *     that remote controller's own bus and `limit` the realistic bound, both in kV;
         *   - element_type HVDC, element_id the hvdc line id, violation_type HIGH_P, `side`
         *     the direction (1 for 1 -> 2), `value` the active power leaving that side (MW,
         *     positive) and `limit` that direction's pmax;
         *   - element_type HVDC, element_id the hvdc line id, violation_type
         *     HVDC_AC_EMULATION_RELEASE, `side` the direction it is frozen in, `value` the
         *     flow its droop asks for in that direction and `limit` the limit it is frozen
         *     at, both in MW;
         *   - element_type GENERATOR, element_id the generator id, violation_type LOW_P /
         *     HIGH_P, `value` its converged active power (MW, target plus its share of the
         *     distributed slack) and `limit` its min_p_mw / max_p_mw.
         *
         * Requires compute_physical_violations = true.
         */
        const std::vector<std::vector<LimitViolation> > & get_physical_violations() const {
            _check_physical_violations_enabled("get_physical_violations");
            return _physical_violations_;
        }
        /// The same, for the base ("n") case every row is solved from (no injection
        /// change, no contingency). Empty if that solve did not converge.
        const std::vector<LimitViolation> & get_physical_violations_n() const {
            _check_physical_violations_enabled("get_physical_violations_n");
            return _physical_violations_n_;
        }

        // contingency-list inspection (ContingencyAnalysis only). Public (directly
        // bound to Python) -- see the class-level note on why this needs a fully
        // inline body, including everything it transitively calls.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        IntVect is_grid_connected_after_contingency(){
            const bool ac_solver_used = _algo.ac_solver_used();
            if(!_grid_cache_valid_ || ybus_policy_.li_coeffs.size() != ybus_policy_.li_defaults.size()){
                const size_t nb_total_bus = _grid_model.total_bus();
                CplxVect Vinit = CplxVect::Constant(static_cast<Eigen::Index>(nb_total_bus),
                                                    {_grid_model.get_init_vm_pu(), 0.});
                prepare_solver_input_base(Vinit, ac_solver_used);
                _prepare_projected_trips(ybus_policy_.li_defaults.size());
                ybus_policy_.init_li_coeffs(_grid_model, ac_solver_used, active_layout().id_me_to_solver, n_line_);
            } else {
                _prepare_projected_trips(ybus_policy_.li_defaults.size());
            }
            _prepare_connectivity();
            IntVect res = IntVect::Constant(static_cast<Eigen::Index>(_cont_connected_.size()), 0);
            for(size_t cont_id = 0; cont_id < _cont_connected_.size(); ++cont_id){
                res(static_cast<Eigen::Index>(cont_id)) = _cont_connected_[cont_id] ? 1 : 0;
            }
            return res;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        int pick_angle_ref_bus(){
            // this reorders the slack, which every row of the next batch is solved
            // against: L2 state, changed here outside compute()
            clear_batch_inputs();
            const bool ac_solver_used = _algo.ac_solver_used();
            if(!_grid_cache_valid_ || ybus_policy_.li_coeffs.size() != ybus_policy_.li_defaults.size()){
                const size_t nb_total_bus = _grid_model.total_bus();
                CplxVect Vinit = CplxVect::Constant(static_cast<Eigen::Index>(nb_total_bus),
                                                    {_grid_model.get_init_vm_pu(), 0.});
                prepare_solver_input_base(Vinit, ac_solver_used);
                _prepare_projected_trips(ybus_policy_.li_defaults.size());
                ybus_policy_.init_li_coeffs(_grid_model, ac_solver_used, active_layout().id_me_to_solver, n_line_);
            } else {
                _prepare_projected_trips(ybus_policy_.li_defaults.size());
            }
            _prepare_connectivity();
            // a suggestion only: the automatic choice, whatever reference the grid
            // forces, and the slack order the next compute() starts from is left as
            // it was (compute() makes its own choice, see _maybe_prepare_masks)
            SolverBusLayout & layout = active_layout();
            const GlobalBusIdVect slack_me = layout.slack_bus_id_me;
            const SolverBusIdVect slack_solver = layout.slack_bus_id_solver;
            _select_ref_slack_and_masks(false);
            const int res = _chosen_ref_bus_;
            layout.slack_bus_id_me = slack_me;
            layout.slack_bus_id_solver = slack_solver;
            _pending_ref_bus_ = -1;
            return res;
        }

        // ================= legacy bundled compute_Vs / get_sbuses ================
        // TimeSeries/InjectionSweep only: NOT available on ScenarioSweep (it never
        // had this call), hence the extra `&& !Y::supports_contingency` on top of
        // `S::supports_vary`.
        template<class S = SbusPolicy, class Y = YbusPolicy,
                 typename std::enable_if<S::supports_vary && !Y::supports_contingency, int>::type = 0>
        int compute_Vs(const Eigen::Ref<const typename S::RealMat> & gen_p,
                       const Eigen::Ref<const typename S::RealMat> & sgen_p,
                       const Eigen::Ref<const typename S::RealMat> & load_p,
                       const Eigen::Ref<const typename S::RealMat> & load_q,
                       const Eigen::Ref<const CplxVect> & Vinit,
                       const int max_iter,
                       const real_type tol)
        {
            modify_gen_p(gen_p);
            modify_sgen_p(sgen_p);
            modify_load_p(load_p);
            modify_load_q(load_q);
            try {
                compute(Vinit, max_iter, tol);
            } catch(const std::exception &) {
                // base-case ("n") non-convergence: compute() throws; this legacy
                // wrapper instead preserves its own historical -1 return convention.
                _status = 0;
                return -1;
            }
            return _status;
        }
        // the whole nb_steps x nb_bus injection matrix, built on request: the row
        // loop itself never holds it (see SbusPolicy::Vary::fill_row)
        template<class S = SbusPolicy, class Y = YbusPolicy,
                 typename std::enable_if<S::supports_vary && !Y::supports_contingency, int>::type = 0>
        Eigen::Ref<const typename S::CplxMat> get_sbuses() const {return sbus_policy_.materialize();}
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        std::shared_ptr<const typename S::CplxMat> share_sbuses() const {return sbus_policy_.share_materialized();}

        // aggregate status (TimeSeries/InjectionSweep/ScenarioSweep -- everything
        // with SbusPolicy::supports_vary; ContingencyAnalysis reports per-row via
        // converged() instead, it has no aggregate status).
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        int get_status() const { return _status; }

        // ================= base-case reuse ========================================
        // Every compute() has a BASE CASE to establish before any row is solved: read
        // the grid (admittance matrix, bus labelling, pv/pq split), walk the graph to
        // settle what each contingency strands, solve one "n" powerflow, and analyze
        // and factorize the Jacobian. None of it depends on the injections, so a
        // second compute() on the same object repeats all of it for nothing -- which
        // is exactly what a caller in a loop does, and what training a model on a
        // batch does thousands of times.
        //
        // That base case is levels L1 and L2 (see BaseBatchSolverSynch's block comment
        // on clear_grid_results / clear_batch_inputs / clear_batch_outputs): it is kept
        // between calls, and rebuilt exactly when a modifier drops the level it belongs
        // to. Every modifier of this class names its level, so there is no separate
        // list to keep in sync. The grid cannot change underneath: this class holds its
        // OWN copy of it, taken at construction, and offers no way to modify it.
        //
        // That includes the WORKER algorithms of a multi-threaded batch. The base case
        // lives on the member algorithm, which is what the single-threaded path runs the
        // rows with -- so at nb_thread == 1 keeping the base case already meant keeping
        // the factorization. At nb_thread > 1 the rows are run by one algorithm per
        // thread instead, and those were rebuilt every call: a fresh AlgorithmSelector
        // each, and a first row under tell_all_changed(), so build_J_sparsity + analyze
        // + factorize rather than a refactorize -- the one thing a batch exists to pay
        // once. They are kept on exactly the same terms now.
        //
        // ON by default. Turn it off to have every compute() rebuild everything, as it
        // did before this existed -- worth doing to tell a suspected caching bug from a
        // real one, and the reason this is a public switch rather than an internal
        // detail.
        void set_reuse_base_case(bool val) {
            if(val == _reuse_base_case_) return;
            _reuse_base_case_ = val;
            // L1: with reuse off, nothing kept may be believed -- and compute() starts
            // from a clean slate every time while it stays off.
            if(!val) clear_grid_results();
        }
        bool get_reuse_base_case() const { return _reuse_base_case_; }

        // Throw the kept base case away, so the next compute() builds a fresh one.
        // A synonym for clear_grid_results(), the top of the hierarchy. This class
        // calls the right level itself whenever it changes anything a kept base case
        // is made of, so there is normally nothing to do -- this is public for the one
        // case this class cannot see: a grid handed to it that later grows a way of
        // being modified in place (see the change_gridmodel TODO in
        // BaseBatchSolverSynch).
        void invalidate_base_case() { clear_grid_results(); }

        // Whether the last compute() kept a base case instead of building one. For
        // tests, and for anyone measuring where a batch's time goes.
        bool base_case_was_reused() const { return _base_case_was_reused_; }

        // Whether the last compute() also kept the WORKER algorithms of the
        // multi-threaded path, rather than building and analyzing one per thread. False
        // for a single-threaded batch, which has no workers (the member algorithm does
        // the rows itself, and keeping that is base_case_was_reused above).
        bool thread_algos_were_reused() const { return _thread_algos_were_reused_; }

        // ================= reverse-mode differentiation ============================
        // See BatchAdjoint for the maths and the cost. In short: with this on, every
        // row's converged Jacobian is kept, and solve_JT() then answers
        // `J_i^T lambda_i = xbar_i` for the whole batch at one transposed solve per
        // row -- which is the gradient of a scalar loss with respect to every
        // injection of every row.

        // Keep each row's converged Jacobian during compute(), so solve_JT() can run
        // afterwards. Off by default: it costs nb_rows * nnz_J reals for the Jacobians (see
        // adjoint_memory_bytes(), answerable before compute() through
        // BatchAdjoint::memory_bytes), each row's AdjointSolveInfo on top, and one
        // Jacobian fill per row, and a caller who only wants flows should pay none of it. Only the Newton-Raphson family of
        // AC algorithms has a Jacobian to keep; compute() raises if this is on with
        // any other.
        void set_keep_jacobian(bool val) {
            if(val == _keep_jacobian_) return;
            _keep_jacobian_ = val;
            // L3: the kept Jacobians are an output, and nothing else this flag touches
            // outlives a compute() -- but for the topological actions, some of which it does
            // not support: they are checked, and their buses prepared, with the grid
            if(topo_actions_.empty()) clear_batch_outputs();
            else clear_grid_results();
        }
        bool get_keep_jacobian() const { return _keep_jacobian_; }

        // Bytes the values of the kept Jacobians occupy after a compute() (0 when none were
        // kept). Not counted: each row's AdjointSolveInfo (_adjoint_info_), which grows with
        // the number of voltage-regulated buses and is usually a fraction of a Jacobian.
        std::size_t adjoint_memory_bytes() const { return _adjoint_.memory_bytes(); }

        // Dimension of the augmented Newton-Raphson system: the length of one
        // cotangent, and of one lambda. 0 before a compute() that kept the Jacobians.
        int dim_J() const { return static_cast<int>(_adjoint_.dim_J()); }

        // Where each GRID bus sits in the Jacobian, -1 where it owns no such
        // row / column. Keyed by grid bus id -- the same numbering as the columns of
        // get_voltages() -- rather than by the solver's own, which is an internal
        // labelling a caller has no business reconstructing:
        //   *_col_of_bus: the unknown (a voltage angle / magnitude) -> where a
        //                 cotangent of that bus goes in xbar;
        //   *_row_of_bus: the equation (an active / reactive mismatch) -> where that
        //                 bus's injection gradient is read out of lambda.
        IntVect get_theta_col_of_bus() const { return _bus_map_to_grid(_algo.get_theta_to_J_col_python()); }
        IntVect get_vm_col_of_bus() const { return _bus_map_to_grid(_algo.get_vm_to_J_col_python()); }
        IntVect get_p_row_of_bus() const { return _bus_map_to_grid(_algo.get_p_to_J_row_python()); }
        IntVect get_q_row_of_bus() const { return _bus_map_to_grid(_algo.get_q_to_J_row_python()); }

        // Solve the adjoint system of every row. `xbar` is (nb_rows, k * dim_J): one
        // row per batch row, holding k cotangents of dim_J coefficients laid end to
        // end (k = 1 for the gradient of a scalar loss). Returns lambda, same shape.
        // Rows that did not converge come back zero -- see adjoint_row_ok().
        BatchAdjoint::RealMatRM solve_JT(const Eigen::Ref<const BatchAdjoint::RealMatRM> & xbar) {
            if(!_adjoint_.is_allocated()){
                std::ostringstream exc_;
                exc_ << algo_name() << "::solve_JT: no Jacobian was kept for this batch. Set "
                        "`keep_jacobian` to True BEFORE calling compute().";
                throw std::runtime_error(exc_.str());
            }
            return _adjoint_.solve_JT(xbar, _adjoint_identity_rows(), _nb_thread, _adjoint_row_ok_);
        }

        // ---- the generator voltage setpoint (modify_gen_v) ------------------------
        // A bus whose magnitude the Newton-Raphson does NOT solve for -- a PV bus, the
        // slack -- holds it at whatever the starting voltage had, and modify_gen_v is
        // what puts it there (GeneratorContainer::set_vm). So for those buses gen_v is
        // a PARAMETER of the system, and a loss differentiates through it in two parts:
        //
        //   direct    L depends on V_k = v_k . e^{j.theta_k} explicitly, at fixed
        //             unknowns: Re(conj(V_k/|V_k|) . dL/dV_k). Note this is the very
        //             same quantity a PQ bus contributes to xbar -- a bus whose |V| is
        //             an unknown hands it to the adjoint, a bus whose |V| is a
        //             parameter hands it to that parameter's gradient.
        //   indirect  v_k moves the solution: -lambda^T dF/dv_k, which is
        //             gen_v_indirect_grad() below. dF/dv_k is the dS/d|V| column the
        //             Jacobian does not store for such a bus, precisely because its
        //             magnitude is not an unknown.
        //
        // The caller does the direct half (it is two lines of the same arithmetic that
        // builds xbar) and asks for the indirect one here, where Ybus is.

        // The GRID bus whose magnitude each generator's gen_v set-point helps fix, -1
        // where it fixes none -- which is the case for a generator that is disconnected,
        // not regulating or treated as off; for one regulating a bus a voltage-control
        // group holds (the set-point is then that group's v_set, not a fixed |V| -- see
        // get_gen_v_vc_row); and for one whose bus is pinned by an SVC, an hvdc
        // converter station or a storage unit, whose set-point no batch can move, so the generator's is not
        // free either. A bus the solve gives a magnitude unknown (a switchable bus) is a
        // target too: its set-point reaches a row while the bus is pinned PV there, and
        // nothing while it is PQ -- which get_gen_v_share_rows says, row by row.
        IntVect get_gen_v_target_bus() const {
            return power_flow_adjoint::target_bus_to_grid(active_layout(), _gen_v_layout().target_bus);
        }

        // How much of its bus' derivative each generator carries: 1 where it is the only
        // regulator of that bus, 1/n where n of them share it, 0 where it carries none
        // (the -1 entries of get_gen_v_target_bus).
        //
        // WHY A SHARE, AND NOT A DERIVATIVE EACH. Generators regulating one bus must be
        // given the same set-point -- a bus has one magnitude -- so the loss is a
        // function only ON the diagonal v_1 = ... = v_n. Off it there is no value to
        // compare against: such a row is refused, not solved differently. So the partial
        // derivative of one set-point with the others held fixed does not exist, and
        // what these n numbers are is NOT a gradient in the usual sense. What does exist
        // is the derivative along the tie, and that is what they sum to.
        //
        // Splitting it equally is the choice that behaves, for the two things a caller
        // actually does. Tie them (one parameter driving the group, which is how the
        // degree of freedom really looks) and the chain rule adds the shares back to the
        // true derivative. Treat them as separate parameters and step on all of them,
        // and they move together, so the iterate stays where the function is defined --
        // which giving the whole derivative to one of them does not do: the next row
        // would be refused. And nothing here depends on the order the generators happen
        // to sit in their container, which is what "whichever set_vm writes last" would
        // have made the answer depend on.
        RealVect get_gen_v_share() const { return _gen_v_layout().share; }

        // get_gen_v_share, row by row: 0 on a row where the generator's set-point reaches
        // nothing -- its bus switched PQ there, its group's voltage row lost its set-point
        // (every controller held, or stranded), the row not solved. What the DIRECT half of
        // the gen_v gradient is weighted by; gen_v_indirect_grad already is. Needs the
        // Jacobians kept (keep_jacobian), which is when it is asked for.
        BatchAdjoint::RealMatRM get_gen_v_share_rows() const;

        // The Jacobian row whose adjoint is each generator's gen_v gradient, -1 where
        // it has none there. A generator regulating a bus a voltage-control group holds
        // (a remote regulator, or a local one on a group-controlled bus) fixes no |V|:
        // the group's bordered row  F_v = |V_reg| + sum s.Q_c - v_set  keeps |V_reg| an
        // unknown, and the set-point is v_set. dF_v/dv_set = -1, so its gradient is
        // lambda at that row -- no direct half, and no dS/d|V| column. -1 as well for a
        // group holding another kind of unit: its set-point no batch moves, so a
        // row moving the generator's is refused (_row_gen_v_conflicts) and there is no
        // derivative to give.
        IntVect get_gen_v_vc_row() const {
            const power_flow_adjoint::GenVLayout layout = _gen_v_layout();
            const IntVect v_row = _algo.get_group_v_row();
            IntVect res = IntVect::Constant(layout.vc_group.size(), -1);
            for(Eigen::Index g = 0; g < layout.vc_group.size(); ++g){
                const int grp = layout.vc_group[g];
                if(grp >= 0 && grp < v_row.size()) res[g] = v_row[grp];
            }
            return res;
        }

        // The indirect half of the gen_v gradient: `-lambda^T dF/dv` per row and per
        // generator -- for a generator of a voltage-control group, all of it: lambda at
        // the group's voltage row (get_gen_v_vc_row), zero on a row where that row lost
        // its set-point (stranded by handle_disconnected_grid, every controller held) --
        // otherwise keyed like get_gen_v_target_bus() (zero wherever that says -1, and
        // on a row that did not converge) and already carrying each generator's share of
        // its bus in that row (see get_gen_v_share_rows -- the caller must weight the
        // DIRECT half by the same thing). `lambda` is what solve_JT returned, so the
        // adjoint system is solved once and both halves of the gradient read it.
        //
        // dF/dv_k is the dS/d|V_k| column, taken on THIS row's own system -- its
        // contingency edits, and the taps and sections its outer loops settled on -- as
        // the algorithm handed it over with the row's Jacobian (AdjointSolveInfo).
        BatchAdjoint::RealMatRM gen_v_indirect_grad(const Eigen::Ref<const BatchAdjoint::RealMatRM> & lambda) const;

        // What the gen_p gradient owes beyond lambda at the generator's P row, per row and
        // per generator (AdjointSolveInfo::gen_p_terms): a unit an outer loop froze at a
        // limit of its capability curve injects a reactive power that follows its target
        // P; a unit the distributed slack (NROuterDist_*) holds at a bound is not moved by
        // its target at all, and this takes its P row back off. Zero everywhere without
        // such a unit. `lambda` is solve_JT's.
        BatchAdjoint::RealMatRM gen_p_indirect_grad(const Eigen::Ref<const BatchAdjoint::RealMatRM> & lambda) const;
        // The same for the loads' / static generators' target P (AdjointSolveInfo::load_p_terms /
        // sgen_p_terms): a unit the distributed slack holds at a bound takes its P row back off.
        // (n_rows, n_load) / (n_rows, n_sgen).
        BatchAdjoint::RealMatRM load_p_indirect_grad(const Eigen::Ref<const BatchAdjoint::RealMatRM> & lambda) const {
            return _p_terms_indirect_grad(lambda, true, "load_p_indirect_grad");
        }
        BatchAdjoint::RealMatRM sgen_p_indirect_grad(const Eigen::Ref<const BatchAdjoint::RealMatRM> & lambda) const {
            return _p_terms_indirect_grad(lambda, false, "sgen_p_indirect_grad");
        }

        // The transformers each row's outer loops left at another tap than the grid's, with
        // the pi block (y11, y12, y21, y22, pu) they have there -- what that row's flows are
        // computed with: three aligned columns (row, transformer id, block). Empty without
        // outer loops, or when no loop moved a tap. For a caller recomputing flows from the
        // voltages (a differentiable flow), which would otherwise read the grid's tap.
        std::tuple<IntVect, IntVect, Eigen::Matrix<cplx_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> >
        get_outer_trafo_admittances() const {
            std::size_t n = 0;
            for(const auto & row : _row_trafo_blocks_) n += row.size();
            IntVect rows(static_cast<Eigen::Index>(n)), trafos(static_cast<Eigen::Index>(n));
            Eigen::Matrix<cplx_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> blocks(static_cast<Eigen::Index>(n), 4);
            Eigen::Index k = 0;
            for(std::size_t i = 0; i < _row_trafo_blocks_.size(); ++i){
                for(const auto & tb : _row_trafo_blocks_[i]){
                    rows[k] = static_cast<int>(i);
                    trafos[k] = tb.first;
                    for(int c = 0; c < 4; ++c) blocks(k, c) = tb.second[static_cast<std::size_t>(c)];
                    ++k;
                }
            }
            return std::make_tuple(rows, trafos, blocks);
        }

        // Per row: 1 where solve_JT() actually solved that row's adjoint system.
        const std::vector<char> & adjoint_row_ok() const { return _adjoint_row_ok_; }

        // Linear-solver counters and timings of the last solve_JT: how much of the
        // backward went into refactorizing versus into the transposed solves.
        const LinearSolverStats & adjoint_solver_stats() const { return _adjoint_.get_linear_solver_stats(); }

        // ================= unified compute() ======================================
        void compute(const Eigen::Ref<const CplxVect> & Vinit, int max_iter, real_type tol);

        Eigen::Ref<RealMat > compute_flows() {
            _maybe_check_results_match_defaults("compute_flows");
            compute_flows_from_Vs();
            _maybe_clean_flows(true);
            return _amps_flows.raw();
        }
        Eigen::Ref<RealMat > compute_power_flows() {
            _maybe_check_results_match_defaults("compute_power_flows");
            compute_flows_from_Vs(false);
            _maybe_clean_flows(false);
            return _active_power_flows.raw();
        }

        // P and Q at both ends of every branch, every row: see get_branch_results for the
        // layout. A branch this row disconnects reads 0, like one out of service in the
        // grid, and so does every branch of a row that did not converge.
        const RealMat & compute_branch_results() {
            _maybe_check_results_match_defaults("compute_branch_results");
            compute_branch_results_from_Vs();
            const std::vector<std::vector<int> > tripped = _rows_tripped_branch_ids();
            const Eigen::Index nb_rows = _branch_results.rows();
            for(Eigen::Index i = 0; i < nb_rows; ++i){
                const size_t row = static_cast<size_t>(i);
                if(row >= _converged_mask_.size() || !_converged_mask_[row]){
                    _branch_results.row(i).setZero();
                    continue;
                }
                if(row >= tripped.size()) continue;
                for(int br_id : tripped[row]){
                    _branch_results.row(i).segment(4 * static_cast<Eigen::Index>(br_id), 4).setZero();
                }
            }
            return _branch_results;
        }

        // ---- the admittance matrix of one row -----------------------------------------
        // The matrix row `row` was solved with: the base one, minus the branches that row
        // disconnects. An entry those branches were the only contributors to is removed
        // from the pattern rather than left as an explicit zero, so the result has the
        // pattern a one-at-a-time solve of that topology builds (its values may differ in
        // the last bits: removing a branch is a subtraction, not a rebuild). Grid bus
        // numbering (size total_bus, like LSGrid.get_Ybus) unless `solver_numbering`.
        // AC only for get_Ybus, DC only for get_dcYbus: the batch builds the one matrix
        // its algorithm needs.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        Eigen::SparseMatrix<cplx_type> get_Ybus(Eigen::Index row, bool solver_numbering = false) const {
            _maybe_check_results_match_defaults("get_Ybus");
            _check_row_matrix_available(row, true, "get_Ybus");
            return _row_matrix(ac_cache_.mat, static_cast<size_t>(row), solver_numbering);
        }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        Eigen::SparseMatrix<real_type> get_dcYbus(Eigen::Index row, bool solver_numbering = false) const {
            _maybe_check_results_match_defaults("get_dcYbus");
            _check_row_matrix_available(row, false, "get_dcYbus");
            return _row_matrix(dc_cache_.mat, static_cast<size_t>(row), solver_numbering);
        }

        // ---- per-row solve statistics -------------------------------------------------
        // What the algorithm reported for each row of the last compute(): its time (s, the
        // algorithm's own get_computation_time) and its number of iterations. 0 for a row
        // that was not handed to the solver (skipped before it, or never reached).
        RealVect get_row_solve_times() const {
            return RealVect::Map(_row_solve_time_.data(), static_cast<Eigen::Index>(_row_solve_time_.size()));
        }
        IntVect get_row_nb_iter() const {
            return IntVect::Map(_row_nb_iter_.data(), static_cast<Eigen::Index>(_row_nb_iter_.size()));
        }
        // The error the algorithm reported on each row (ErrorType::NoError for a row that
        // converged, and for a row never handed to the solver -- converged_mask() tells the
        // two apart): the same information as the GRID entry of get_violations(), without
        // compute_limit_violations, and for an algorithm without outer loops too.
        const std::vector<ErrorType> & get_row_errors() const { return _row_errors_; }
        // Per row, the active power balancing (MW, generator convention: what the units that
        // joined absorbed, losses and set-point imbalance alike) and what of it no unit could
        // take, left on the reference (the active power mismatch): LSGrid's
        // get_active_power_balancing / get_active_power_mismatch, for each row. NaN for a row
        // with no converged solution. A row whose mismatch is above
        // max_active_power_mismatch_mw reads ErrorType::ActivePowerUnbalanced in
        // get_row_errors(), and carries an ACTIVE_POWER_UNBALANCED entry in its violations (with
        // compute_limit_violations) and its physical violations (compute_physical_violations).
        RealVect get_active_power_balancing() const {
            return RealVect::Map(_row_active_power_balancing_.data(), static_cast<Eigen::Index>(_row_active_power_balancing_.size()));
        }
        RealVect get_active_power_mismatch() const {
            return RealVect::Map(_row_active_power_mismatch_.data(), static_cast<Eigen::Index>(_row_active_power_mismatch_.size()));
        }
        // the threshold above, the batch's own copy of the grid's (MW, finite and >= 0): read
        // when each row is recorded, so changing it needs a new compute() only
        void set_max_active_power_mismatch_mw(real_type value){ _grid_model.set_max_active_power_mismatch_mw(value); }
        real_type get_max_active_power_mismatch_mw() const { return _grid_model.get_max_active_power_mismatch_mw(); }
        // What the linear solver ran for each row: its counters are the row's own (what they
        // grew by during its solve), its timers and min_rgrowth_ the row's too (they cover
        // one solve). All 0 for a row never handed to the solver.
        const std::vector<LinearSolverStats> & get_row_linear_solver_stats() const { return _row_lin_stats_; }
        // The size of the Jacobian each row's last Newton iteration solved (0 for a row never
        // handed to the solver, or an algorithm without one): the same on every row for a
        // fixed sparsity pattern, the row's own for an algorithm that rebuilds it.
        IntVect get_row_J_dim() const {
            return IntVect::Map(_row_J_dim_.data(), static_cast<Eigen::Index>(_row_J_dim_.size()));
        }
        IntVect get_row_J_nnz() const {
            return IntVect::Map(_row_J_nnz_.data(), static_cast<Eigen::Index>(_row_J_nnz_.size()));
        }
        // What the outer loops did on each row of the last compute() (see OuterRowResult),
        // when the algorithm runs them (NROuter_*); empty otherwise.
        const std::vector<OuterRowResult> & get_outer_results() const { return _outer_results_; }

        // timers
        double total_time() const {return _timer_total;}
        double preprocessing_time() const {return _timer_pre_proc;}
        // both ContingencyAnalysis and ScenarioSweep edit Ybus per step.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        double modif_Ybus_time() const {return _timer_modif_Ybus;}
        // solve_time(): only ever bound for ContingencyAnalysis today (kept as a
        // synonym, same as the pre-refactor code -- see binding_batch.cpp).
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        double solve_time() const {return _timer_solver;}

    protected:
        // ----- base-case reuse ----------------------------------------------------

        // The starting voltage, mapped onto the kept grid cache's bus labelling. This is
        // LSGrid::_pre_process_own_cache's own two steps -- gather the caller's V onto
        // the solver's buses, then snap every regulated bus to its target magnitude --
        // and it is redone on every call rather than cached, because a call is free to
        // start anywhere and doing it costs microseconds (a gather over the buses and
        // three passes over the regulating elements) against the tens of milliseconds
        // that keeping the grid cache saves.
        CplxVect _vinit_on_grid_cache(const Eigen::Ref<const CplxVect> & Vinit) const {
            CplxVect res = Vinit(active_layout().id_solver_to_me.as_eigen());
            const SolverBusIdVect & me_to_solver = active_layout().id_me_to_solver;
            seed_vm_keeping(res, _vm_held_buses(), [this, &me_to_solver](CplxVect & V){
                _grid_model.get_generators().set_vm(V, me_to_solver);
                _grid_model.get_dclines().set_vm(V, me_to_solver);
                _grid_model.get_svcs().set_vm(V, me_to_solver);
            });
            return res;
        }

        // ----- reverse-mode differentiation helpers -------------------------------

        // Re-key a solver-bus-keyed map onto grid bus ids (see get_p_row_of_bus).
        IntVect _bus_map_to_grid(const IntVect & solver_keyed) const {
            return power_flow_adjoint::bus_map_to_grid(active_layout(), solver_keyed);
        }

        // which part of the gen_v gradient each generator has (see PowerFlowAdjoint)
        power_flow_adjoint::GenVLayout _gen_v_layout() const {
            return power_flow_adjoint::gen_v_layout(_grid_model, active_layout(), _grid_model.get_ac_voltage_control_plan());
        }

        // Keep this row's converged Jacobian for the adjoint, and what the algorithm says
        // of the system it ends on (its identity rows, the dF/d|V| columns of the gen_v
        // buses, ...: AdjointSolveInfo). MUST be called while the row's own state is
        // still installed on the algorithm -- its Ybus edits, its masked buses, its PV
        // pinning, its outer loops' last decisions -- because refresh_J_at_solution()
        // re-fills J from exactly that, and a J refreshed after the loop restored its
        // resting state would describe a system this row never solved. Nothing happens
        // without keep_jacobian: the row loop pays one test.
        void _maybe_store_jacobian(size_t i, AlgorithmSelector & algo) {
            if(!_adjoint_.is_allocated()) return;
            algo.refresh_J_at_solution();
            _adjoint_.store_row(static_cast<Eigen::Index>(i), algo.get_J());
            if(i < _adjoint_info_.size()){
                _adjoint_info_[i].clear();  // every list: an algorithm built against an older header clears its own
                algo.get_adjoint_solve_info(_adjoint_gen_v_.vm_buses, _adjoint_info_[i]);
            }
        }

        // Which equations each row froze to the identity, as Jacobian row indices --
        // what solve_JT drops from lambda (see BatchAdjoint::solve_JT). Two sources,
        // and a row can have both:
        //   - a bus a contingency stranded: masked, so BOTH its P and its Q equation;
        //   - a bus still PV in this row (a reserved switchable bus whose generator
        //     is still on, the batch's or an outer loop's): pinned, so its Q equation
        //     only -- as the algorithm reported it with the row's Jacobian.
        // Empty when no row does either, which is the common case.
        std::vector<std::vector<int> > _adjoint_identity_rows() const {
            const Eigen::Index nb_rows = _adjoint_.nb_rows();
            // _li_masked is filled whenever connectivity was analysed, but only the
            // masked mode ever hands it to the algorithm: without it a contingency
            // that strands a bus makes the row skipped entirely, not masked
            const bool has_masking = _mask_mode() && !_li_masked.empty();
            bool has_pinning = false;
            for(const AdjointSolveInfo & info : _adjoint_info_) has_pinning = has_pinning || !info.pinned_buses.empty();
            if(nb_rows <= 0 || (!has_masking && !has_pinning)) return std::vector<std::vector<int> >();

            const IntVect p_row = _algo.get_p_to_J_row_python();
            const IntVect q_row = _algo.get_q_to_J_row_python();
            const AdjointSolveInfo none;
            std::vector<std::vector<int> > res(static_cast<size_t>(nb_rows));
            for(Eigen::Index i = 0; i < nb_rows; ++i){
                const size_t row = static_cast<size_t>(i);
                const std::vector<int> * masked = has_masking && row < _li_masked.size() ? &_li_masked[row] : nullptr;
                power_flow_adjoint::identity_rows(row < _adjoint_info_.size() ? _adjoint_info_[row] : none,
                                                  masked, p_row, q_row, res[row]);
            }
            return res;
        }

        // ----- bookkeeping shared by every instantiation (plain, always compiled) -
        void _check_ok_el(Eigen::Index el){
            if(el < 0 || el >= static_cast<Eigen::Index>(n_total_)){
                std::ostringstream exc_;
                exc_ << algo_name() << ": cannot add the contingency with id " << el
                     << "; the grid counts only " << n_total_ << " powerlines / trafos.";
                throw std::runtime_error(exc_.str());
            }
        }
        void _check_ok_id(int el, int nb, const char * kind, const char * fun_name) const {
            if(el < 0 || el >= nb){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << fun_name << ": no " << kind << " with id " << el
                     << "; the grid counts " << nb << " of them.";
                throw std::runtime_error(exc_.str());
            }
        }
        // a branch-only contingency (add_n1 / add_nk / remove_*), ids already checked
        static ContingencyElements _branch_contingency(const std::vector<int> & branch_ids){
            ContingencyElements res;
            res.branches.insert(branch_ids.begin(), branch_ids.end());
            return res;
        }
        // what add_contingency* / remove_contingency are given, checked: every id exists,
        // and something is tripped at all. A branch opened at both ends one way or another
        // (named at both sides, or also among `branch_ids`) is in `branches` only, as
        // OpenLoadFlow merges the two ends of a branch it opens.
        ContingencyElements _checked_contingency(const std::vector<int> & branch_ids,
                                                 const std::vector<int> & shunt_ids,
                                                 const std::vector<int> & load_ids,
                                                 const std::vector<int> & gen_ids,
                                                 const char * fun_name,
                                                 const std::vector<int> & branch_ids_side1 = std::vector<int>(),
                                                 const std::vector<int> & branch_ids_side2 = std::vector<int>(),
                                                 const std::vector<int> & sgen_ids = std::vector<int>(),
                                                 const std::vector<int> & storage_ids = std::vector<int>(),
                                                 const std::vector<int> & svc_ids = std::vector<int>(),
                                                 const std::vector<int> & hvdc_ids = std::vector<int>()) const {
            ContingencyElements res;
            for(int el : branch_ids){ _check_ok_id(el, static_cast<int>(n_total_), "powerline / trafo", fun_name); res.branches.insert(el); }
            for(int el : branch_ids_side1){ _check_ok_id(el, static_cast<int>(n_total_), "powerline / trafo", fun_name); res.branches_side1.insert(el); }
            for(int el : branch_ids_side2){
                _check_ok_id(el, static_cast<int>(n_total_), "powerline / trafo", fun_name);
                if(res.branches_side1.erase(el) > 0) res.branches.insert(el);
                else res.branches_side2.insert(el);
            }
            for(int el : res.branches){ res.branches_side1.erase(el); res.branches_side2.erase(el); }
            for(int el : shunt_ids){ _check_ok_id(el, _grid_model.get_shunts().nb(), "shunt", fun_name); res.shunts.insert(el); }
            for(int el : load_ids){ _check_ok_id(el, _grid_model.get_loads().nb(), "load", fun_name); res.loads.insert(el); }
            for(int el : gen_ids){ _check_ok_id(el, _grid_model.get_generators().nb(), "generator", fun_name); res.gens.insert(el); }
            for(int el : sgen_ids){ _check_ok_id(el, _grid_model.get_static_generators().nb(), "static generator", fun_name); res.sgens.insert(el); }
            for(int el : storage_ids){ _check_ok_id(el, _grid_model.get_storages().nb(), "storage unit", fun_name); res.storages.insert(el); }
            for(int el : svc_ids){ _check_ok_id(el, _grid_model.get_svcs().nb(), "static var compensator", fun_name); res.svcs.insert(el); }
            for(int el : hvdc_ids){ _check_ok_id(el, _grid_model.get_dclines().nb(), "hvdc line", fun_name); res.hvdcs.insert(el); }
            if(res.empty()){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << fun_name << ": the contingency trips nothing (every list is empty).";
                throw std::runtime_error(exc_.str());
            }
            return res;
        }
        void _check_cols(const Eigen::Ref<const RealMat> & data, Eigen::Index nb_expected_cols, const char * setter_name) const {
            if(data.cols() != nb_expected_cols){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << setter_name << ": got " << data.cols()
                     << " columns, the grid has " << nb_expected_cols << " such elements.";
                throw std::runtime_error(exc_.str());
            }
        }
        void _check_cols_bool(const Eigen::Ref<const BoolMat> & data, Eigen::Index nb_expected_cols, const char * setter_name) const {
            if(data.cols() != nb_expected_cols){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << setter_name << ": got " << data.cols()
                     << " columns, the grid has " << nb_expected_cols << " such elements.";
                throw std::runtime_error(exc_.str());
            }
        }
        // set_line_parameters / set_trafo_parameters: everything checked before anything
        // is locked or registered (`ratio` and `shift` null for lines)
        void _set_branch_parameters(::ls2g::YbusPolicy::BranchParams & table, size_t nb_el, const char * setter_name,
                                    const Eigen::Ref<const IntVect> & ids,
                                    const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & r,
                                    const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & x,
                                    const Eigen::Ref<const ::ls2g::YbusPolicy::ParamCplxMat> & h1,
                                    const Eigen::Ref<const ::ls2g::YbusPolicy::ParamCplxMat> & h2,
                                    const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> * ratio,
                                    const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> * shift){
            const auto fail = [this, setter_name](const std::string & what){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << setter_name << ": " << what;
                throw std::invalid_argument(exc_.str());
            };
            if(ids.size() == 0){
                // cleared: what the rows were given goes, as a registration does
                clear_batch_inputs();
                table.clear();
                return;
            }
            const Eigen::Index nb_ids = ids.size();
            std::vector<int> sorted(ids.data(), ids.data() + nb_ids);
            for(int id : sorted){
                if(id < 0 || static_cast<size_t>(id) >= nb_el){
                    std::ostringstream msg;
                    msg << "id " << id << " is out of range, the grid has " << nb_el << " of them.";
                    fail(msg.str());
                }
            }
            std::sort(sorted.begin(), sorted.end());
            const auto dup = std::adjacent_find(sorted.begin(), sorted.end());
            if(dup != sorted.end()){
                std::ostringstream msg;
                msg << "id " << *dup << " is named twice.";
                fail(msg.str());
            }
            const Eigen::Index nb_rows = r.rows();
            const auto check_shape = [&](Eigen::Index rows, Eigen::Index cols, const char * name){
                if(rows == nb_rows && cols == nb_ids) return;
                std::ostringstream msg;
                msg << "`" << name << "` has shape (" << rows << ", " << cols << "), expected (" << nb_rows
                    << ", " << nb_ids << "): one row per simulation, one column per id (the rows of `r` set the count).";
                fail(msg.str());
            };
            check_shape(r.rows(), r.cols(), "r");
            check_shape(x.rows(), x.cols(), "x");
            check_shape(h1.rows(), h1.cols(), "h1");
            check_shape(h2.rows(), h2.cols(), "h2");
            if(ratio != nullptr) check_shape(ratio->rows(), ratio->cols(), "ratio");
            if(shift != nullptr) check_shape(shift->rows(), shift->cols(), "shift_rad");
            const auto cell = [](Eigen::Index row, Eigen::Index col){
                std::ostringstream msg;
                msg << "(row " << row << ", column " << col << ")";
                return msg.str();
            };
            for(Eigen::Index row = 0; row < nb_rows; ++row){
                for(Eigen::Index col = 0; col < nb_ids; ++col){
                    const cplx_type h1_ = h1(row, col), h2_ = h2(row, col);
                    if(std::isinf(r(row, col)) || std::isinf(x(row, col)) ||
                       std::isinf(std::real(h1_)) || std::isinf(std::imag(h1_)) ||
                       std::isinf(std::real(h2_)) || std::isinf(std::imag(h2_)) ||
                       (shift != nullptr && std::isinf((*shift)(row, col)))){
                        fail("an infinite value at " + cell(row, col) + ". Use NaN to keep the grid's value.");
                    }
                    if(r(row, col) == 0. && x(row, col) == 0.){
                        fail("r and x are both 0 at " + cell(row, col) + ": the series impedance would be 0.");
                    }
                    if(ratio != nullptr){
                        const real_type rho = (*ratio)(row, col);
                        if(!std::isnan(rho) && !(rho > 0. && std::isfinite(rho))){
                            fail("a ratio that is not a positive number at " + cell(row, col) + ".");
                        }
                    }
                }
            }
            _lock_or_check_nb_steps(nb_rows, setter_name);
            // a registration (L2), as the masks: what was built for the batch goes with it
            clear_batch_inputs();
            table.ids.assign(ids.data(), ids.data() + nb_ids);
            table.r = r;
            table.x = x;
            table.h1 = h1;
            table.h2 = h2;
            if(ratio != nullptr){ table.ratio = *ratio; table.shift = *shift; }
            else { table.ratio = ::ls2g::YbusPolicy::ParamRealMat(); table.shift = ::ls2g::YbusPolicy::ParamRealMat(); }
        }

        // set_gen_slack_weights / set_storage_slack_weights: everything checked before
        // anything is locked or registered
        void _set_slack_weights(SlackWeightTable & table, size_t nb_el, const char * setter_name,
                                const Eigen::Ref<const IntVect> & ids,
                                const Eigen::Ref<const ::ls2g::YbusPolicy::ParamRealMat> & weights){
            const auto fail = [this, setter_name](const std::string & what){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << setter_name << ": " << what;
                throw std::invalid_argument(exc_.str());
            };
            if(ids.size() == 0){
                clear_batch_inputs();
                table.clear();
                return;
            }
            const Eigen::Index nb_ids = ids.size();
            std::vector<int> sorted(ids.data(), ids.data() + nb_ids);
            for(int id : sorted){
                if(id < 0 || static_cast<size_t>(id) >= nb_el){
                    std::ostringstream msg;
                    msg << "id " << id << " is out of range, the grid has " << nb_el << " of them.";
                    fail(msg.str());
                }
            }
            std::sort(sorted.begin(), sorted.end());
            const auto dup = std::adjacent_find(sorted.begin(), sorted.end());
            if(dup != sorted.end()){
                std::ostringstream msg;
                msg << "id " << *dup << " is named twice.";
                fail(msg.str());
            }
            if(weights.cols() != nb_ids){
                std::ostringstream msg;
                msg << "`weights` has " << weights.cols() << " columns for " << nb_ids
                    << " ids: one row per simulation, one column per id.";
                fail(msg.str());
            }
            const Eigen::Index nb_rows = weights.rows();
            for(Eigen::Index row = 0; row < nb_rows; ++row){
                for(Eigen::Index col = 0; col < nb_ids; ++col){
                    const real_type w = weights(row, col);
                    if(std::isnan(w)) continue;
                    if(!std::isfinite(w) || w < 0.){
                        std::ostringstream msg;
                        msg << "a weight that is negative or infinite at (row " << row << ", column " << col
                            << "): " << w << ". Use 0 to take the unit out of the slack, NaN to keep the grid's weight.";
                        fail(msg.str());
                    }
                }
            }
            _lock_or_check_nb_steps(nb_rows, setter_name);
            // a registration (L2): what was built for the batch goes with it
            clear_batch_inputs();
            table.ids.assign(ids.data(), ids.data() + nb_ids);
            table.w = weights;
            table.col_of_el.assign(nb_el, -1);
            for(Eigen::Index col = 0; col < nb_ids; ++col) table.col_of_el[static_cast<size_t>(ids(col))] = static_cast<int>(col);
            table.row_has.assign(static_cast<size_t>(nb_rows), 0);
            for(Eigen::Index row = 0; row < nb_rows; ++row){
                for(Eigen::Index col = 0; col < nb_ids; ++col){
                    if(!std::isnan(weights(row, col))){ table.row_has[static_cast<size_t>(row)] = 1; break; }
                }
            }
        }

        void _lock_or_check_nb_steps(Eigen::Index rows, const char * setter_name){
            _results_stale_ = true;
            if(_nb_steps_locked < 0){ _nb_steps_locked = rows; return; }
            if(rows != _nb_steps_locked){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << setter_name << ": got " << rows
                     << " rows, but a previous call already fixed the number of "
                        "simulations to " << _nb_steps_locked << ". Every modify_* / "
                        "set_contingency_* / set_*_parameters call must agree on the number of rows.";
                throw std::runtime_error(exc_.str());
            }
        }
        void _check_limit_violations_enabled(const std::string & fun_name) const {
            if(!_compute_limit_violations_){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << fun_name << ": limit violations were not "
                        "requested. Construct this object with `compute_limit_violations=True` "
                        "to use this feature.";
                throw std::runtime_error(exc_.str());
            }
        }
        void _check_physical_violations_enabled(const std::string & fun_name) const {
            if(!_compute_physical_violations_){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << fun_name << ": the physical-limit checks were not "
                        "requested. Set `compute_physical_violations = True` before compute() "
                        "to use this feature.";
                throw std::runtime_error(exc_.str());
            }
        }
        // `base_w` is the weight vector to mask, so a row that already re-weighted the
        // slack for its own generator contingency (see _row_slack_weights) is masked
        // on top of that rather than back on the layout's untouched weights. Returns
        // `base_w` itself when nothing is masked -- the common row -- and otherwise
        // the masked copy written into `scratch` (which `base_w` may already be).
        // A row that strands every unit able to take a share leaves the whole weight on the
        // reference (which no row the batch solves strands, see _select_ref_slack_and_masks), as
        // _row_slack_weights does, and says so in `no_unit`.
        const RealVect & _masked_slack_weights(const std::vector<int> & masked,
                                               const RealVect & base_w,
                                               RealVect & scratch,
                                               bool & no_unit) const {
            if(masked.empty() || no_unit) return base_w;
            if(&scratch != &base_w) scratch = base_w;
            const real_type orig_sum = scratch.sum();
            for(int b : masked) if(b >= 0 && b < scratch.size()) scratch(b) = 0.;
            const real_type new_sum = scratch.sum();
            if(new_sum > 1e-12 && orig_sum > 1e-12){
                scratch *= (orig_sum / new_sum);
            } else {
                _weights_on_reference(scratch);
                no_unit = true;
            }
            return scratch;
        }
        // whether no unit takes a share of the balancing in the layout (see _base_no_unit_)
        void _refresh_base_no_unit(){
            const RealVect & raw = active_layout().slack_raw_weights;
            _base_no_unit_ = !(raw.size() > 0 && (raw.array() > 0.).any());
        }
        // `w` set to e_ref: the whole active power balancing on the batch's reference, the
        // weights of a row with no unit able to take a share of it
        void _weights_on_reference(RealVect & w) const {
            w.setZero();
            if(active_layout().slack_bus_id_solver.size() > 0){
                const int ref = active_layout().slack_bus_id_solver[static_cast<int>(0)].cast_int();
                if(ref >= 0 && ref < w.size()) w(ref) = 1.;
            }
        }

        // BFS connected-component labelling: returns the solver bus ids NOT part of
        // the largest connected component (empty if the whole matrix is connected).
        // The search _prepare_connectivity falls back to for the contingencies the
        // base graph's DFS tree cannot settle on its own (an N-k that removes several
        // tree edges, a base graph that is not connected to begin with): its answer
        // is the reference the tree's answer must agree with, bus for bus. Reached
        // from pick_angle_ref_bus() (public) hence this plain (non-SFINAE, but
        // member-template-on-T) helper must also be fully inline.
        template<typename T>
        std::vector<int> _disconnected_buses(const Eigen::SparseMatrix<T> & mat) const {
            const int n = static_cast<int>(mat.cols());
            std::vector<int> comp_of_bus(n, -1);
            int nb_comp = 0;
            std::queue<int> neighborhood;
            for(int start = 0; start < n; ++start){
                if(comp_of_bus[start] != -1) continue;
                comp_of_bus[start] = nb_comp;
                neighborhood.push(start);
                while(!neighborhood.empty()){
                    const int col_id = neighborhood.front();
                    neighborhood.pop();
                    for (typename Eigen::SparseMatrix<T>::InnerIterator it(mat, col_id); it; ++it){
                        const int row = static_cast<int>(it.row());
                        if(comp_of_bus[row] == -1 && std::abs(it.value()) > 1e-8){
                            comp_of_bus[row] = nb_comp;
                            neighborhood.push(row);
                        }
                    }
                }
                ++nb_comp;
            }

            if(nb_comp <= 1) return std::vector<int>();

            std::vector<int> nb_bus_per_comp(nb_comp, 0);
            for(int bus_id = 0; bus_id < n; ++bus_id) nb_bus_per_comp[comp_of_bus[bus_id]] += 1;
            const int main_comp = static_cast<int>(std::distance(
                nb_bus_per_comp.begin(),
                std::max_element(nb_bus_per_comp.begin(), nb_bus_per_comp.end())));

            std::vector<int> masked;
            masked.reserve(n - nb_bus_per_comp[main_comp]);
            for(int bus_id = 0; bus_id < n; ++bus_id){
                if(comp_of_bus[bus_id] != main_comp) masked.push_back(bus_id);
            }
            return masked;
        }

        // Connectivity of every contingency, settled once per compute() before the
        // row loop: _li_masked[i] is the (sorted) list of solver buses contingency i
        // strands -- empty when the grid stays in one piece -- and _cont_connected_[i]
        // says just that. One depth-first search of the base graph (BusGraph) answers
        // an N-1 in constant time and lists the stranded side in time proportional to
        // its size; the contingencies it cannot settle (an N-k removing several tree
        // edges, a base graph that is not connected) get the breadth-first labelling
        // this used to run for every one of them, on a patched copy of the matrix
        // made only if such a contingency exists. Keyed off ybus_policy_.li_coeffs,
        // representation-agnostic (li_defaults on ContingencyAnalysis, the masks on
        // ScenarioSweep). Reached from the public is_grid_connected_after_contingency()
        // / pick_angle_ref_bus(), hence fully inline.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _prepare_connectivity(){
            const size_t nb_cont = ybus_policy_.li_coeffs.size();
            _li_masked.assign(nb_cont, std::vector<int>());
            _cont_connected_.assign(nb_cont, 1);
            const bool ac_solver_used = _algo.ac_solver_used();
            const real_type threshold = BusGraph::default_threshold();
            // the union layout's extra buses (_base_masked_) are isolated in the base
            // matrix: left out of the tree, which would otherwise never be connected and
            // send every row to the search below as soon as one action creates a bus
            if(ac_solver_used) bus_graph_.build(ac_cache_.mat, threshold, _base_masked_);
            else bus_graph_.build(dc_cache_.mat, threshold, _base_masked_);

            std::vector<std::pair<int, int> > edges;
            // the patched copy the fallback search walks, made on first need
            Eigen::SparseMatrix<cplx_type> ybus_work;
            Eigen::SparseMatrix<real_type> bbus_work;
            bool work_ready = false;
            for(size_t cont_id = 0; cont_id < nb_cont; ++cont_id){
                const std::vector<Coeff> & coeffs = ybus_policy_.li_coeffs[cont_id];
                BusGraph::Cut cut;
                cut.verdict = BusGraph::Verdict::Unknown;
                cut.child = -1;
                // a row that places a branch itself (set_topo_actions: an end moved, a
                // branch reconnected) ADDS edges the base tree cannot represent: the
                // search settles it
                const bool places = cont_id < ybus_policy_.topo_branches_moved.size() &&
                                    !ybus_policy_.topo_branches_moved[cont_id].empty();
                const bool settled = !places && (ac_solver_used
                    ? BusGraph::removed_edges(ac_cache_.mat, coeffs, threshold, edges)
                    : BusGraph::removed_edges(dc_cache_.mat, coeffs, threshold, edges));
                if(settled) cut = bus_graph_.cut(edges);
                // the tree answers for the buses it holds; the ones it leaves out are cut
                // off in every row it settles (a row that places a branch is searched),
                // stranding whatever the row puts on them
                if(cut.verdict == BusGraph::Verdict::Connected){
                    _li_masked[cont_id] = _base_masked_;
                    _cont_connected_[cont_id] = _only_masked_by_design(cont_id, _li_masked[cont_id]) ? 1 : 0;
                    continue;
                }
                if(cut.verdict == BusGraph::Verdict::Split){
                    bus_graph_.stranded_buses(cut, _li_masked[cont_id]);
                    if(!_base_masked_.empty()){
                        std::vector<int> merged;
                        std::set_union(_li_masked[cont_id].begin(), _li_masked[cont_id].end(),
                                       _base_masked_.begin(), _base_masked_.end(), std::back_inserter(merged));
                        _li_masked[cont_id].swap(merged);
                    }
                } else if(ac_solver_used){
                    if(!work_ready){ ybus_work = ac_cache_.mat; work_ready = true; }
                    for(const auto & c: coeffs) ybus_work.coeffRef(c.row_id, c.col_id) -= c.value;
                    _li_masked[cont_id] = _disconnected_buses(ybus_work);
                    for(const auto & c: coeffs) ybus_work.coeffRef(c.row_id, c.col_id) += c.value;
                } else {
                    if(!work_ready){ bbus_work = dc_cache_.mat; work_ready = true; }
                    for(const auto & c: coeffs) bbus_work.coeffRef(c.row_id, c.col_id) -= std::real(c.value);
                    _li_masked[cont_id] = _disconnected_buses(bbus_work);
                    for(const auto & c: coeffs) bbus_work.coeffRef(c.row_id, c.col_id) += std::real(c.value);
                }
                // connected: nothing stranded beyond the buses masked by design (see
                // _only_masked_by_design)
                _cont_connected_[cont_id] = _only_masked_by_design(cont_id, _li_masked[cont_id]) ? 1 : 0;
            }
        }

        // whether `masked` (sorted), the buses row `row` cuts off, holds nothing but buses
        // masked by design: the extra buses of the union layout (_base_masked_, in every
        // row that does not use them) and the base buses the row's action leaves with no
        // element at all (_row_emptied_buses_: a merge). Nothing stands on either, so
        // nothing is stranded. An extra bus the row puts an element on
        // (_row_placed_buses_) is not one of them: that element is stranded.
        bool _only_masked_by_design(size_t row, const std::vector<int> & masked) const {
            const std::vector<int> * emptied = row < _row_emptied_buses_.size() ? &_row_emptied_buses_[row] : nullptr;
            const std::vector<int> * placed = row < _row_placed_buses_.size() ? &_row_placed_buses_[row] : nullptr;
            for(int b : masked){
                if(std::binary_search(_base_masked_.begin(), _base_masked_.end(), b) &&
                   (placed == nullptr || !std::binary_search(placed->begin(), placed->end(), b))) continue;
                if(emptied != nullptr && std::binary_search(emptied->begin(), emptied->end(), b)) continue;
                return false;
            }
            return true;
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _prepare_connectivity(){}

        // pre-pass run before the (n-)powerflow in "handle disconnected grid" mode:
        // from _li_masked (see _prepare_connectivity, which must have run), chooses the
        // batch's angle reference and fills _skip_mask with the contingencies that strand it
        // (_row_skipped_for_ref_ too: the fallback can solve those one at a time, with another
        // reference). The reference is fixed for the whole batch
        // (docs/dev_notes/slack_handling_refactor.md, "angle_ref_bus"):
        //  - with `respect_forced`, the user's (LSGrid::set_angle_ref_bus), kept even if some
        //    contingencies strand it (those are skipped);
        //  - otherwise any bus of the layout: the one the fewest rows strand, the grid's own
        //    angle reference among them if it is one, else the grid's selection rule among them
        //    (LSGrid::angle_ref_rule_among). It needs no unit: with no unit able to take the
        //    balancing left, a row reports it (ActivePowerUnbalanced, see _record_row_balance).
        //    Except under a single-slack algorithm (NRSing_*), where the reference takes the
        //    whole balancing: there, a bus of the slack list only.
        // A reference in the slack list is moved to index 0 of BOTH slack_bus_id_solver (the
        // one the solver reads) and slack_bus_id_me (kept aligned with it); one that is not is
        // left in _pending_ref_bus_, for compute() to rebuild the layout around it
        // (_maybe_adopt_batch_reference). _chosen_ref_bus_ is the bus chosen, in both cases.
        // Run in the masked loop, hence for topological actions too, not only with
        // handle_disconnected_grid.
        // Everything is compared in SOLVER numbering (_li_masked is solver-indexed).
        // Called from _maybe_prepare_masks() (compute()-only, both instantiations,
        // respect_forced) and pick_angle_ref_bus() (public, ContingencyAnalysis-only,
        // a suggestion: not respect_forced; hence this too must be fully inline).
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _select_ref_slack_and_masks(bool respect_forced){
            const size_t nb_cont = ybus_policy_.li_coeffs.size();
            _skip_mask.assign(nb_cont, 0);
            _row_skipped_for_ref_.assign(nb_cont, 0);
            _pending_ref_bus_ = -1;
            _chosen_ref_bus_ = -1;

            SolverBusLayout & layout = active_layout();
            const int nb_slack = static_cast<int>(layout.slack_bus_id_solver.size());
            if(nb_slack == 0 || static_cast<int>(layout.slack_bus_id_me.size()) != nb_slack) return;
            const int nb_bus_solver = static_cast<int>(layout.id_solver_to_me.size());
            const int nb_bus_me = static_cast<int>(layout.id_me_to_solver.size());

            // every _li_masked entry is sorted (see _prepare_connectivity)
            auto is_masked = [](const std::vector<int> & masked, int bus){
                return std::binary_search(masked.begin(), masked.end(), bus);
            };
            // a single-slack algorithm (NRSing_*) leaves the whole balancing on the reference:
            // there, only a bus of the slack list (the grid's reference, the buses of the units
            // that can join), not a bus with nothing to take it
            const bool ref_balances = !_algo.distributes_slack() && !_algo.supports_outer_loops();
            std::vector<char> in_slack_list;
            if(ref_balances){
                in_slack_list.assign(static_cast<std::size_t>(nb_bus_solver), 0);
                for(int k = 0; k < nb_slack; ++k){
                    const int b = layout.slack_bus_id_solver[k].cast_int();
                    if(b >= 0 && b < nb_bus_solver) in_slack_list[static_cast<std::size_t>(b)] = 1;
                }
            }
            // an extra bus of the union layout is empty in the base case: never the reference
            auto candidate = [&](int bus_solver){
                if(bus_solver < 0 || bus_solver >= nb_bus_solver || is_masked(_base_masked_, bus_solver)) return false;
                return !ref_balances || in_slack_list[static_cast<std::size_t>(bus_solver)] != 0;
            };

            int ref_solver = -1;
            const int forced = respect_forced && _grid_model.get_angle_ref_bus_by_user() ? _grid_model.get_angle_ref_bus() : -1;
            if(forced >= 0 && forced < nb_bus_me){
                const int b = layout.id_me_to_solver[forced].cast_int();
                if(candidate(b)) ref_solver = b;
            }
            if(ref_solver < 0){
                // how many rows strand each bus, among the rows the batch solves: without
                // handle_disconnected_grid a row stranding a bus is NOT_SIMULATED whatever
                // the reference (see below), so it does not count
                std::vector<int> strand(static_cast<std::size_t>(nb_bus_solver), 0);
                for(size_t cont_id = 0; cont_id < _li_masked.size(); ++cont_id){
                    const auto & masked = _li_masked[cont_id];
                    if(!_handle_disconnected_grid && !_only_masked_by_design(cont_id, masked)) continue;
                    for(int b : masked) if(b >= 0 && b < nb_bus_solver) ++strand[static_cast<std::size_t>(b)];
                }
                int fewest = -1;
                for(int b = 0; b < nb_bus_solver; ++b){
                    if(!candidate(b)) continue;
                    if(fewest < 0 || strand[static_cast<std::size_t>(b)] < fewest) fewest = strand[static_cast<std::size_t>(b)];
                }
                const int current = layout.slack_bus_id_solver[0].cast_int();
                if(candidate(current) && strand[static_cast<std::size_t>(current)] == fewest){
                    ref_solver = current;
                } else if(fewest >= 0){
                    std::vector<bool> among(static_cast<std::size_t>(nb_bus_me), false);
                    for(int b = 0; b < nb_bus_solver; ++b){
                        if(candidate(b) && strand[static_cast<std::size_t>(b)] == fewest){
                            among[static_cast<std::size_t>(layout.id_solver_to_me[b].cast_int())] = true;
                        }
                    }
                    const int bus_me = _grid_model.angle_ref_rule_among(among);
                    if(bus_me >= 0) ref_solver = layout.id_me_to_solver[bus_me].cast_int();
                }
                if(ref_solver < 0) ref_solver = current;
            }
            _chosen_ref_bus_ = layout.id_solver_to_me[ref_solver].cast_int();

            int best_k = -1;
            for(int k = 0; k < nb_slack; ++k){
                if(layout.slack_bus_id_solver[k].cast_int() == ref_solver){ best_k = k; break; }
            }
            if(best_k > 0){
                // same permutation on both lists: best_k to the front, the others in order
                std::vector<int> me = layout.slack_bus_id_me.to_int_vector();
                std::vector<int> solver = layout.slack_bus_id_solver.to_int_vector();
                std::rotate(me.begin(), me.begin() + best_k, me.begin() + best_k + 1);
                std::rotate(solver.begin(), solver.begin() + best_k, solver.begin() + best_k + 1);
                layout.slack_bus_id_me = GlobalBusIdVect(me);
                layout.slack_bus_id_solver = SolverBusIdVect(solver);
            } else if(best_k < 0){
                // a bus outside the slack list: its voltage role and the slack list are the
                // layout's, rebuilt with it as the reference
                _pending_ref_bus_ = _chosen_ref_bus_;
            }

            for(size_t cont_id = 0; cont_id < nb_cont; ++cont_id){
                if(is_masked(_li_masked[cont_id], ref_solver)){
                    _skip_mask[cont_id] = 1;
                    _row_skipped_for_ref_[cont_id] = 1;
                }
                // the masked loop runs for the topological actions' sake as well: without
                // handle_disconnected_grid a row that strands a bus keeps its legacy
                // answer, NOT_SIMULATED
                if(!_handle_disconnected_grid && !_only_masked_by_design(cont_id, _li_masked[cont_id])){
                    _skip_mask[cont_id] = 1;
                    _row_skipped_for_ref_[cont_id] = 0;
                }
            }
        }

        // The reference _select_ref_slack_and_masks chose outside the slack list, taken on the
        // batch's grid copy as the rule's choice (LSGrid::adopt_angle_ref_bus), and the layout
        // (L1) rebuilt around it: the same labelling, the same matrix (the union pattern
        // reserved again), the slack list and the pv / pq split the grid gives that reference.
        // What L2 built before from the labelling and the matrix values (the topology, the
        // per-row coefficients, the connectivity, the masks) stays valid. Returns whether it ran.
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        bool _maybe_adopt_batch_reference(const Eigen::Ref<const CplxVect> &, bool, CplxVect &){ return false; }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _maybe_adopt_batch_reference(const Eigen::Ref<const CplxVect> & Vinit, bool ac_solver_used,
                                          CplxVect & Vinit_solver){
            if(_pending_ref_bus_ < 0) return false;
            _grid_model.adopt_angle_ref_bus(_pending_ref_bus_);
            _pending_ref_bus_ = -1;
            Vinit_solver = prepare_solver_input_base(Vinit, ac_solver_used,
                                                     _topo_used_buses_me_.empty() ? nullptr : &_topo_used_buses_me_);
            _maybe_finalize_extra_buses();
            _maybe_reserve_union_pattern(ac_solver_used);
            _maybe_seed_extra_buses(Vinit_solver);
            _refresh_base_no_unit();
            _publish_uniform_start(Vinit, ac_solver_used);
            return true;
        }

        // ----- number of steps: SFINAE-dispatched (ContingencyAnalysis counts its
        // distinct scenarios; every other instantiation reads the setter-locked
        // count) -----
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        size_t _nb_steps() const { return ybus_policy_.li_defaults.size(); }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && !S::supports_vary), int>::type = 0>
        size_t _nb_steps() const {
            if(_nb_steps_locked < 0){
                std::ostringstream exc_;
                exc_ << algo_name() << "::compute: nothing was ever set (no modify_* / "
                        "set_contingency_* call) -- nothing to compute. Call the relevant "
                        "setter(s) first, or use ac_pf()/dc_pf() directly for a single powerflow.";
                throw std::runtime_error(exc_.str());
            }
            return static_cast<size_t>(_nb_steps_locked);
        }

        // ----- Ybus-varying preparation: 3-way (NOOP / Contingency-list / masks) --
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _prepare_ybus_varying(bool, Eigen::Index) {}
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _prepare_ybus_varying(bool ac_solver_used, Eigen::Index) {
            ybus_policy_.init_li_coeffs(_grid_model, ac_solver_used, active_layout().id_me_to_solver, n_line_);
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void _prepare_ybus_varying(bool ac_solver_used, Eigen::Index nb_steps) {
            // each row's own branch parameters, as pi models: the matrix edit below and every
            // result of the row (flows, violations) read them
            ybus_policy_.resolve_branch_models(_grid_model, ac_solver_used, n_line_, nb_steps, _row_branch_models_);
            ybus_policy_.init_li_coeffs_from_masks(_grid_model, ac_solver_used, active_layout().id_me_to_solver, n_line_, nb_steps,
                                                   _row_branch_models_);
        }

        // ----- Sbus-varying preparation: 2-way --------------------------------
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _prepare_sbus_varying(bool, Eigen::Index) {}
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _prepare_sbus_varying(bool ac_solver_used, Eigen::Index nb_steps) {
            const CplxVect complete = ac_solver_used ? CplxVect(ac_cache_.inj) : CplxVect(dc_cache_.inj.template cast<cplx_type>());
            sbus_policy_.prepare(_grid_model, ac_solver_used, nb_buses_solver_, active_layout().id_me_to_solver,
                                 complete, _grid_model.get_sn_mva(), nb_steps, algo_name());
        }

        // ----- reset ybus_policy_'s own state: 2-way --------------------------
        // The COEFFICIENTS only (L1): values read off Ybus / Bbus, so they go with the
        // matrix they were read from. The contingencies themselves are registrations
        // and stay -- _prepare_ybus_varying rebuilds the coefficients for them.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _reset_ybus_coeffs() {
            ybus_policy_.li_coeffs.clear();
            ybus_policy_.li_sbus_dp.clear();
            ybus_policy_.li_rows.clear();
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _reset_ybus_coeffs() {}

        // everything, the registrations included: see clear().
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _reset_ybus_policy() {
            ybus_policy_.li_defaults.clear();
            ybus_policy_.li_coeffs.clear();
            ybus_policy_.li_sbus_dp.clear();
            ybus_policy_.li_rows.clear();
            ybus_policy_.line_mask = BoolMat();
            ybus_policy_.trafo_mask = BoolMat();
            ybus_policy_.shunt_mask = BoolMat();
            ybus_policy_.storage_mask = BoolMat();
            ybus_policy_.svc_mask = BoolMat();
            ybus_policy_.hvdc_mask = BoolMat();
            ybus_policy_.line_params.clear();
            ybus_policy_.trafo_params.clear();
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _reset_ybus_policy() {}

        // ----- per-step Ybus edit (invertibility as the return value): 2-way -----
        // AC: whether the grid stays connected was settled for every contingency
        // before the loop (_prepare_connectivity). DC: the solver takes the
        // responsibility, so the matrix is always reported "connected", as before.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _remove_step_coeffs(Eigen::SparseMatrix<cplx_type> & Ybus, size_t i, bool ac_solver_used, AlgorithmSelector & algo) {
            YbusPolicy::Contingency::remove_from_Ybus(Ybus, ybus_policy_.li_coeffs[i], ac_solver_used, algo);
            return !ac_solver_used || (i < _cont_connected_.size() && _cont_connected_[i] != 0);
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        bool _remove_step_coeffs(Eigen::SparseMatrix<cplx_type> &, size_t, bool, AlgorithmSelector &) { return true; }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _readd_step_coeffs(Eigen::SparseMatrix<cplx_type> & Ybus, size_t i, bool ac_solver_used, AlgorithmSelector & algo) {
            YbusPolicy::Contingency::readd_to_Ybus(Ybus, ybus_policy_.li_coeffs[i], ac_solver_used, algo);
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _readd_step_coeffs(Eigen::SparseMatrix<cplx_type> &, size_t, bool, AlgorithmSelector &) {}

        // ----- per-row Ybus, for get_Ybus / get_dcYbus -------------------------------
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _check_row_matrix_available(Eigen::Index row, bool ac, const char * fun_name) const {
            std::ostringstream exc_;
            if(_algo.ac_solver_used() != ac){
                exc_ << algo_name() << "::" << fun_name << ": the last compute() used a "
                     << (ac ? "DC" : "AC") << " algorithm, which builds no "
                     << (ac ? "AC Ybus: use get_dcYbus." : "DC Bbus: use get_Ybus.");
            } else if(row < 0 || static_cast<size_t>(row) >= ybus_policy_.li_coeffs.size()){
                exc_ << algo_name() << "::" << fun_name << ": no row " << row << " (rows of the last "
                     "compute(): " << ybus_policy_.li_coeffs.size() << "). Call compute() first.";
            } else {
                return;
            }
            throw std::runtime_error(exc_.str());
        }
        static real_type _as_scalar(const cplx_type & val, real_type) { return std::real(val); }
        static cplx_type _as_scalar(const cplx_type & val, cplx_type) { return val; }

        template<typename Scalar, class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        Eigen::SparseMatrix<Scalar> _row_matrix(const Eigen::SparseMatrix<Scalar> & base, size_t row,
                                                bool solver_numbering) const {
            using index_type = typename Eigen::SparseMatrix<Scalar>::StorageIndex;
            // an entry the row's branches were the only contributors to comes out at 0, or
            // within rounding of it: (a + b) - b need not be exactly a. Relative to what the
            // entry held, that residual is at the level of the machine epsilon; a genuine
            // remaining contribution is not.
            const real_type rel_tol = 1e-12;
            Eigen::SparseMatrix<Scalar> mat = base;
            std::vector<std::pair<std::pair<int, int>, real_type> > touched;  // (row, col), |base value|
            for(const Coeff & c : ybus_policy_.li_coeffs[row]){
                const int r = static_cast<int>(c.row_id);
                const int col = static_cast<int>(c.col_id);
                touched.push_back({{r, col}, std::abs(base.coeff(r, col))});
                mat.coeffRef(r, col) -= _as_scalar(c.value, Scalar());
            }
            std::sort(touched.begin(), touched.end());

            const GlobalBusIdVect & id_solver_to_me = active_layout().id_solver_to_me;
            const Eigen::Index size = solver_numbering ? mat.rows() : static_cast<Eigen::Index>(_grid_model.total_bus());
            std::vector<Eigen::Triplet<Scalar> > triplets;
            triplets.reserve(static_cast<size_t>(mat.nonZeros()));
            for(Eigen::Index col_ = 0; col_ < mat.outerSize(); ++col_){
                for(typename Eigen::SparseMatrix<Scalar>::InnerIterator it(mat, col_); it; ++it){
                    const std::pair<int, int> key(static_cast<int>(it.row()), static_cast<int>(it.col()));
                    const auto found = std::lower_bound(touched.begin(), touched.end(),
                                                        std::make_pair(key, real_type(-1.)));
                    if(found != touched.end() && found->first == key &&
                       std::abs(it.value()) <= rel_tol * found->second) continue;
                    const index_type r = solver_numbering ? static_cast<index_type>(it.row())
                                                          : static_cast<index_type>(id_solver_to_me[static_cast<size_t>(it.row())].cast_int());
                    const index_type c = solver_numbering ? static_cast<index_type>(it.col())
                                                          : static_cast<index_type>(id_solver_to_me[static_cast<size_t>(it.col())].cast_int());
                    triplets.push_back({r, c, it.value()});
                }
            }
            Eigen::SparseMatrix<Scalar> res(size, size);
            res.setFromTriplets(triplets.begin(), triplets.end());
            res.makeCompressed();
            return res;
        }

        // ----- per-row branches a row disconnects, all rows at once: 3-way ------------
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        std::vector<std::vector<int> > _rows_tripped_branch_ids() const { return {}; }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<std::vector<int> > _rows_tripped_branch_ids() const { return _branches_out_vect(); }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        std::vector<std::vector<int> > _rows_tripped_branch_ids() const {
            std::vector<std::vector<int> > res(static_cast<size_t>(_nb_result_rows()));
            for(size_t row = 0; row < res.size(); ++row){
                res[row] = ybus_policy_.branch_ids_for_row(static_cast<Eigen::Index>(row), n_line_);
            }
            return res;
        }

        // ----- DC: the buses a row releases get the caller's magnitude back ----------
        // (see _dc_row_vm_reset_). A bus is released by a row that disconnects every
        // generator writing its magnitude when nothing else (SVC, HVDC station, storage
        // unit) writes it too: the same walk set_vm does, so the magnitude is the one a
        // dc_pf of that topology starts from. Rebuilt every compute(): the masks are a
        // batch input, the starting voltage is this call's. A generator contingency
        // (ScenarioSweep's masks, ContingencyAnalysis' contingencies) is what releases one.
        void _prepare_dc_row_vm_reset(const Eigen::Ref<const CplxVect> & Vinit, bool ac_solver_used, size_t nb_steps){
            _dc_row_vm_reset_.clear();
            if(ac_solver_used || !_any_gen_off()) return;

            std::map<int, std::vector<int> > gen_writers;  // grid bus -> generators writing it
            std::set<int> other_writers;                   // grid buses something else writes
            _grid_model.get_generators().for_each_vm_target(
                [&gen_writers](int gen_id, int bus, real_type, const auto &){ gen_writers[bus].push_back(gen_id); });
            const auto mark_other = [&other_writers](int, int bus, real_type, const auto &){ other_writers.insert(bus); };
            _grid_model.get_svcs().for_each_vm_target(mark_other);
            _grid_model.get_dclines().for_each_vm_target(mark_other);
            _grid_model.get_storages().for_each_vm_target(mark_other);

            const SolverBusIdVect & me_to_solver = active_layout().id_me_to_solver;
            _dc_row_vm_reset_.assign(nb_steps, std::vector<std::pair<int, real_type> >());
            for(size_t row = 0; row < nb_steps; ++row){
                for(const auto & bus_gens : gen_writers){
                    if(other_writers.count(bus_gens.first)) continue;
                    bool all_off = true;
                    for(int gen_id : bus_gens.second){
                        if(!_gen_off_in_row(row, gen_id)){ all_off = false; break; }
                    }
                    if(!all_off) continue;
                    const int bus_solver = me_to_solver[static_cast<size_t>(bus_gens.first)].cast_int();
                    if(bus_solver == BaseConstants::_deactivated_bus_id) continue;
                    _dc_row_vm_reset_[row].push_back({bus_solver, std::abs(Vinit(bus_gens.first))});
                }
            }
        }
        void _apply_step_dc_vm_reset(size_t i, CplxVect & V) const {
            if(i >= _dc_row_vm_reset_.size()) return;
            for(const std::pair<int, real_type> & bus_vm : _dc_row_vm_reset_[i]){
                V(bus_vm.first) = std::polar(bus_vm.second, std::arg(V(bus_vm.first)));
            }
        }

        // ----- per-row solve statistics: written by the row loops, see get_row_nb_iter.
        // One slot per row, pre-sized by compute(): each worker thread writes its own
        // rows only, so no two threads touch one element.
        // `lin_before`: the algorithm's linear-solver stats right before the row's solve.
        void _record_row_solve_stats(size_t i, const AlgorithmSelector & algo, const LinearSolverStats & lin_before){
            if(i >= _row_solve_time_.size()) return;
            _row_solve_time_[i] = algo.get_computation_time();
            _row_nb_iter_[i] = algo.get_nb_iter();
            _row_errors_[i] = algo.get_error();
            _record_row_lin_stats(i, algo, lin_before);
            _record_row_outer(i, algo);
        }

        void _record_row_lin_stats(size_t i, const AlgorithmSelector & algo, const LinearSolverStats & lin_before){
            if(i >= _row_lin_stats_.size()) return;
            // the counters cover the algorithm's lifetime: the row's is what they grew by;
            // the timers (and min_rgrowth_) are reset at the start of each solve already
            _row_lin_stats_[i] = detail::counters_since(algo.get_linear_solver_stats(), lin_before);
            if(algo.supports_jacobian()){
                const auto J = algo.get_J();
                _row_J_dim_[i] = static_cast<int>(J.rows());
                _row_J_nnz_[i] = static_cast<int>(J.nonZeros());
            }
        }

        // the pi block of each transformer whose taps row i's loops moved, at the row's
        // positions (the grid's for the changer they left alone): what the row's flows read
        void _record_row_trafo_blocks(size_t i, const OuterRowResult & r){
            if(i >= _row_trafo_blocks_.size()) return;
            auto & out = _row_trafo_blocks_[i];
            out.clear();
            if(r.phase_tap.empty() && r.ratio_tap.empty()) return;
            out = _grid_model.get_trafos().moved_tap_blocks(r.ratio_tap, r.phase_tap);
        }

        // the statuses the loops reported for row i where they say more than its input does:
        // a unit held at a reactive limit or at a slack bound, an SVC switched on (KEEP, and the
        // values the input alone gives, are not listed)
        static void _record_row_statuses(const OuterEndState & end_state, OuterRowResult & r){
            const auto list = [](const std::vector<int> & statuses, const std::vector<int> & kept_values,
                                 auto & out){
                using Status = typename std::decay<decltype(out)>::type::value_type::second_type;
                for(std::size_t k = 0; k < statuses.size(); ++k){
                    const int s = statuses[k];
                    if(s == OuterEndState::KEEP) continue;
                    if(std::find(kept_values.begin(), kept_values.end(), s) != kept_values.end()) continue;
                    out.emplace_back(static_cast<int>(k), static_cast<Status>(s));
                }
            };
            const std::vector<int> regulating{static_cast<int>(VoltageControlStatus::NOT_REGULATING),
                                              static_cast<int>(VoltageControlStatus::REGULATING)};
            list(end_state.gen_voltage_control, regulating, r.gen_voltage_control_status);
            list(end_state.storage_voltage_control, regulating, r.storage_voltage_control_status);
            list(end_state.svc_voltage_control, regulating, r.svc_voltage_control_status);
            list(end_state.station_1_voltage_control, regulating, r.station_1_voltage_control_status);
            list(end_state.station_2_voltage_control, regulating, r.station_2_voltage_control_status);
            const std::vector<int> sharing{static_cast<int>(SlackStatus::NO_SHARE),
                                           static_cast<int>(SlackStatus::SHARING)};
            list(end_state.gen_slack, sharing, r.gen_slack_status);
            list(end_state.storage_slack, sharing, r.storage_slack_status);
            list(end_state.load_slack, sharing, r.load_slack_status);
            list(end_state.sgen_slack, sharing, r.sgen_slack_status);
            const std::vector<int> idle{static_cast<int>(StandbyStatus::NO_STANDBY),
                                        static_cast<int>(StandbyStatus::IDLE)};
            list(end_state.svc_standby, idle, r.svc_standby_status);
        }

        // what the outer loops did on row i (an algorithm that runs them only, see
        // _outer_results_), read while the row's solve is still the algorithm's last
        void _record_row_outer(size_t i, const AlgorithmSelector & algo){
            if(i >= _outer_results_.size()) return;
            OuterRowResult & r = _outer_results_[i];
            r = OuterRowResult();
            const OuterLoopStats stats = algo.get_outer_loop_stats();
            r.status = stats.status;
            r.unrealistic_state = stats.unrealistic_state;
            r.unrealistic_voltages = stats.unrealistic_voltages;
            r.failed_loop = stats.failed_loop;
            r.nb_outer_iterations = stats.nb_outer_iterations;
            for(int n : stats.nr_iterations) r.nb_nr_iterations += n;
            std::map<std::string, int> taken;
            for(const OuterDecision & d : stats.decisions){
                if(d.taken) ++taken[d.loop + "/" + d.action];
            }
            r.decisions_taken.assign(taken.begin(), taken.end());
            OuterEndState end_state;
            algo.get_outer_end_state(end_state);
            auto moved = [](const std::vector<real_type> & v, std::vector<std::pair<int, real_type> > & out){
                for(std::size_t k = 0; k < v.size(); ++k) if(!std::isnan(v[k])) out.emplace_back(static_cast<int>(k), v[k]);
            };
            moved(end_state.gen_target_p, r.gen_target_p);
            moved(end_state.storage_target_p, r.storage_target_p);
            moved(end_state.load_target_p, r.load_target_p);
            moved(end_state.sgen_target_p, r.sgen_target_p);
            // a regime the loops left as the line's input has it (released back to its linear
            // regime) is the grid's
            const std::vector<int> & regimes = end_state.hvdc_status;
            const HvdcLineContainer & hvdcs = _grid_model.get_dclines();
            for(std::size_t k = 0; k < regimes.size(); ++k){
                const int el = static_cast<int>(k);
                if(regimes[k] == HvdcRegimeControl::KEEP) continue;
                if(el < hvdcs.nb() && regimes[k] == hvdcs.get_status_droop(el)) continue;
                r.hvdc_regime.emplace_back(el, regimes[k]);
            }
            _record_row_statuses(end_state, r);
            // a position the loops handled, where it differs from the grid's
            const TrafoContainer & trafos = _grid_model.get_trafos();
            r.phase_tap = trafos.moved_taps(true, end_state.phase_tap);
            r.ratio_tap = trafos.moved_taps(false, end_state.ratio_tap);
            _record_row_trafo_blocks(i, r);
            const std::vector<int> & sections = end_state.shunt_sections;
            const ShuntContainer & shunts = _grid_model.get_shunts();
            for(std::size_t k = 0; k < sections.size(); ++k){
                if(sections[k] == std::numeric_limits<int>::min()) continue;
                const int el = static_cast<int>(k);
                if(el < shunts.nb() && shunts.has_sections(el) && shunts.get_section_count(el) == sections[k]) continue;
                r.shunt_sections.emplace_back(el, sections[k]);
            }
        }

        // ----- per-step Sbus: 2-way (row of sbus_policy_ vs. the fixed member) ---
        // Row i's injection: built into `scratch` (one buffer per range: no row
        // allocates, no two threads share it) where it varies, the fixed vector
        // itself where it does not. Nothing the size of nb_steps x nb_bus exists.
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        const CplxVect & _step_sbus(size_t i, CplxVect & scratch) const {
            sbus_policy_.fill_row(static_cast<Eigen::Index>(i), scratch);
            return scratch;
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        const CplxVect & _step_sbus(size_t, CplxVect &) const { return ac_cache_.inj; }

        // ----- per-step generator vm seeding: 2-way (SbusPolicy::Vary::gen_v row
        // applied via GeneratorContainer::set_vm, vs. a no-op leaving V's magnitude
        // alone). Unlike _step_sbus above this mutates V in place rather than
        // returning a value: set_vm's contract is "rescale |V| at each PV
        // generator's regulated bus", there is nothing to hand back. -----
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _apply_step_gen_v(size_t, CplxVect &) const {}
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _apply_step_gen_v(size_t i, CplxVect & V) const {
            if(sbus_policy_.gen_v.rows() == 0) return;  // never set: the grid's own
                // target_vm_pu_ was already seeded once by _finish_preprocessing,
                // before the very first step -- nothing to redo here, no per-row
                // regression.
            // a row of the row-major gen_v is contiguous: a view binds to set_vm's
            // Eigen::Ref<const RealVect> parameter without a copy (as _step_sbus)
            const Eigen::Map<const RealVect> target_vm_pu_row(sbus_policy_.gen_v.row(static_cast<Eigen::Index>(i)).data(),
                                                              sbus_policy_.gen_v.cols());
            seed_vm_keeping(V, _vm_held_buses(), [this, i, &target_vm_pu_row](CplxVect & V_seed){
                _grid_model.get_generators().set_vm(V_seed, active_layout().id_me_to_solver, target_vm_pu_row);
                _reseat_shared_buses(i, target_vm_pu_row, V_seed);
            });
        }

        // ----- modify_gen_v on a voltage-control group ------------------------------
        // A generator regulating a bus a group holds fixes no |V| there -- the bus keeps
        // its magnitude unknown, pinned by the group's bordered voltage row -- so
        // set_vm's re-seed above only moves the starting point, and the row puts the
        // magnitude back at the grid's own v_set. The set-point that row reads is what a
        // per-row gen_v has to change: handed to the algorithm, group by group, before
        // each row's solve. The (generator, group) pairs depend on the grid only, found
        // once per compute() by _prepare_gen_v_vc.
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _apply_step_vc_v_set(size_t, AlgorithmSelector &) const {}
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _apply_step_vc_v_set(size_t i, AlgorithmSelector & algo) const {
            if(_gen_v_vc_pairs_.empty()){
                // nothing to vary: the grid's own set-points (and a worker a previous
                // compute() left with an override gets it dropped)
                algo.set_voltage_control_v_set(RealVect());
                return;
            }
            RealVect v_set = RealVect::Constant(_gen_v_vc_n_groups_,
                                                std::numeric_limits<real_type>::quiet_NaN());
            const Eigen::Index row = static_cast<Eigen::Index>(i);
            if(row < sbus_policy_.gen_v.rows()){
                for(const auto & gen_and_group : _gen_v_vc_pairs_){
                    // (one the row takes out of its group sets nothing)
                    if(_gen_out_of_group_in_row(i, gen_and_group.first)) continue;
                    const real_type val = sbus_policy_.gen_v(row, gen_and_group.first);
                    // generators of one group agree on a solved row (_row_gen_v_conflicts)
                    if(std::isfinite(val)) v_set(gen_and_group.second) = val;
                }
            }
            algo.set_voltage_control_v_set(v_set);
        }

        // the set-points of a row with a voltage control of its own, in the voltage it starts from
        void _apply_step_moved_seed(size_t i, Eigen::Ref<CplxVect> V) const {
            const MovedControls * moved = _moved_controls(i);
            if(moved == nullptr || this->get_keep_vinit_at_group_controlled_buses()) return;
            for(Eigen::Index c = 0; c < moved->row.bus.size(); ++c){
                const int b = moved->row.reg_bus(c);
                if(b < 0) continue;
                const real_type vm = std::abs(V(b));
                V(b) = vm > 0. ? V(b) * (moved->row.v_set(c) / vm) : cplx_type(moved->row.v_set(c), 0.);
            }
        }

        // whether row i leaves a generator out of the voltage-control group it is in: it takes the
        // unit off, suspends its control, or cuts its bus off from the main component
        bool _gen_out_of_group_in_row(size_t i, int gen_id) const {
            if(_gen_off_in_row(i, gen_id) || _suspended_in_row(i, TerminalKind::GEN, gen_id)) return true;
            const std::vector<int> * masked = _row_masked_ids(i);
            const int bus_me = _grid_model.get_generators().get_bus_id()(gen_id).cast_int();
            return masked != nullptr && bus_me >= 0 &&
                   std::binary_search(masked->begin(), masked->end(), active_layout().id_me_to_solver[bus_me].cast_int());
        }

        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _prepare_gen_v_vc() {
            _gen_v_vc_pairs_.clear();
            _gen_v_vc_n_groups_ = 0;
            if(sbus_policy_.gen_v.rows() == 0) return;   // never set: the grid's own
            const IntVect vc_group = _gen_v_vc_group(/*include_pinned=*/true);
            for(Eigen::Index g = 0; g < vc_group.size(); ++g){
                if(vc_group[g] >= 0) _gen_v_vc_pairs_.push_back(std::make_pair(static_cast<int>(g), vc_group[g]));
            }
            if(!_gen_v_vc_pairs_.empty())
                _gen_v_vc_n_groups_ = static_cast<Eigen::Index>(_grid_model.get_ac_voltage_control_plan().controllers().n_groups());
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _prepare_gen_v_vc() {}

        // Per generator, the voltage-control group whose v_set its gen_v is (the group
        // holding the bus it regulates), -1 for none. `include_pinned` false also
        // answers -1 for a group holding an SVC or an hvdc station (see
        // get_gen_v_vc_row). Same writers as set_vm (vm_writers_by_bus), keyed on the
        // REGULATED bus.
        IntVect _gen_v_vc_group(bool include_pinned = false) const {
            IntVect res = IntVect::Constant(
                static_cast<Eigen::Index>(_grid_model.get_generators_as_data().nb()), -1);
            if(!_algo.ac_solver_used()) return res;
            const VoltageControlSolverData & ctrl = _grid_model.get_ac_voltage_control_plan().controllers();
            if(ctrl.n_groups() == 0) return res;
            std::map<int, int> group_of_bus;                 // regulated solver bus -> group
            for(int grp = 0; grp < ctrl.n_groups(); ++grp){
                bool pinned = false;
                for(int j = ctrl.grp_start(grp); j < ctrl.grp_start(grp) + ctrl.grp_count(grp); ++j){
                    if(ctrl.kind(j) != VoltageControlSolverData::GEN) pinned = true;
                }
                if(pinned && !include_pinned) continue;
                group_of_bus[ctrl.reg_bus(grp)] = grp;
            }
            std::map<int, std::vector<int> > gens_of_bus;
            _grid_model.get_generators().vm_writers_by_bus(active_layout().id_me_to_solver, gens_of_bus);
            for(const auto & bus_and_gens : gens_of_bus){
                const std::map<int, int>::const_iterator it = group_of_bus.find(bus_and_gens.first);
                if(it == group_of_bus.end()) continue;
                for(int gen_id : bus_and_gens.second) res[static_cast<Eigen::Index>(gen_id)] = it->second;
            }
            return res;
        }

        // ----- modify_gen_v: set-points that contradict each other ----------------
        // A bus has ONE voltage magnitude. Two generators regulating it with two
        // different targets state two constraints it cannot both satisfy, and set_vm
        // resolves that by applying whichever generator it visits last -- an answer to
        // a question nobody asked, and silent. A row whose set-points do that has an
        // input that cannot be met, so it is not solved: it is reported exactly like a
        // row skipped before the solver ever ran (converged_mask 0, a GRID /
        // NOT_SIMULATED violation, zero voltages, and so no gradient).
        //
        // Only the groups matter -- the buses with more than one regulating generator,
        // which most grids have few of and many have none -- and which generator writes
        // which bus does not depend on the row. So the groups are found once per
        // compute() and each row then only compares numbers.
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _prepare_gen_v_constraints() {
            _gen_v_constraints_.clear();
            if(sbus_policy_.gen_v.rows() == 0) return;   // never set: the grid's own targets
            const SolverBusIdVect & me_to_solver = active_layout().id_me_to_solver;

            // which generators write which bus ...
            std::map<int, std::vector<int> > gens_of_bus;
            _grid_model.get_generators().vm_writers_by_bus(me_to_solver, gens_of_bus);
            // ... and what the elements whose set-point modify_gen_v CANNOT move ask of
            // those same buses. A converter station, a voltage-mode SVC and a storage unit carry
            // their own target and the batch has no per-row setter for it, so a row that
            // moves a generator sharing their bus contradicts a value it cannot change.
            // (unit by unit: one the row takes out asks for nothing)
            std::map<int, std::vector<FixedVm> > fixed_of_bus;
            const auto add_fixed = [&me_to_solver, &fixed_of_bus](TerminalKind kind, const auto & units){
                std::map<int, std::vector<int> > units_of_bus;
                units.vm_writers_by_bus(me_to_solver, units_of_bus);
                for(const auto & bus_and_units : units_of_bus){
                    for(int el_id : bus_and_units.second){
                        fixed_of_bus[bus_and_units.first].push_back(FixedVm{kind, el_id, units.get_bus_id()(el_id).cast_int(),
                                                                            units.get_target_vm_pu(el_id)});
                    }
                }
            };
            add_fixed(TerminalKind::SVC, _grid_model.get_svcs());
            add_fixed(TerminalKind::HVDC_SIDE_1, _grid_model.get_dclines().get_stations(1));
            add_fixed(TerminalKind::HVDC_SIDE_2, _grid_model.get_dclines().get_stations(2));
            add_fixed(TerminalKind::STORAGE, _grid_model.get_storages());

            for(const auto & bus_and_gens : gens_of_bus){
                const auto fixed = fixed_of_bus.find(bus_and_gens.first);
                const bool has_fixed = (fixed != fixed_of_bus.end());
                // a bus one generator writes, with nothing else on it, can be given
                // whatever this row likes: there is nothing to contradict
                if(bus_and_gens.second.size() < 2 && !has_fixed) continue;
                GenVConstraint c;
                c.bus_solver = bus_and_gens.first;
                c.gens = bus_and_gens.second;
                if(has_fixed) c.fixed = fixed->second;
                c.in_group = active_layout().voltage_control.group_controlled_buses().count(
                    active_layout().id_solver_to_me[static_cast<size_t>(c.bus_solver)].cast_int()) > 0;
                _gen_v_constraints_.push_back(c);
            }
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _prepare_gen_v_constraints() {}

        // a unit whose set-point no row moves, on a bus a generator holds too
        struct FixedVm { TerminalKind kind; int el_id; int bus_me; real_type vm; };
        // the first unit whose set-point no row moves that row i leaves on the bus (null: none)
        const FixedVm * _fixed_vm_in_row(size_t i, const std::vector<FixedVm> & fixed) const {
            const std::vector<int> * masked = _row_masked_ids(i);
            for(const FixedVm & unit : fixed){
                const bool off = unit.kind == TerminalKind::STORAGE ? _storage_leaves_base_bus(i, unit.el_id) :
                                 _is_tripped(unit.kind == TerminalKind::SVC ? InjectionTrip::SVC : InjectionTrip::HVDC, i, unit.el_id);
                if(off || _suspended_in_row(i, unit.kind, unit.el_id)) continue;
                if(masked != nullptr && unit.bus_me >= 0 &&
                   std::binary_search(masked->begin(), masked->end(), active_layout().id_me_to_solver[unit.bus_me].cast_int())) continue;
                return &unit;
            }
            return nullptr;
        }

        // The groups are those of the base placement: a generator the row takes off the
        // bus (disconnected, or moved elsewhere -- see _maybe_resolve_topology) no longer
        // writes it, so it has nothing to agree with there. Where it lands is checked
        // against what stands there once, at compute() (_maybe_prepare_gen_contingency).
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _row_gen_v_conflicts(size_t i) const {
            const MovedControls * moved = _moved_controls(i);
            if(moved != nullptr && moved->conflict) return true;
            if(_gen_v_constraints_.empty()) return false;
            const Eigen::Index row = static_cast<Eigen::Index>(i);
            if(row >= sbus_policy_.gen_v.rows()) return false;
            for(size_t c = 0; c < _gen_v_constraints_.size(); ++c){
                const GenVConstraint & con = _gen_v_constraints_[c];
                if(moved != nullptr && con.in_group) continue;  // (_set_moved_v_set looked at the row's own)
                // whatever else is on the bus pins the value; otherwise the generators
                // left there only have to agree among themselves
                const FixedVm * fixed = _fixed_vm_in_row(i, con.fixed);
                bool has_ref = fixed != nullptr;
                real_type ref = has_ref ? fixed->vm : 0.;
                for(int gen_id : con.gens){
                    if(_gen_out_of_group_in_row(i, gen_id)) continue;
                    const real_type vm = sbus_policy_.gen_v(row, gen_id);
                    if(!has_ref){
                        ref = vm;
                        has_ref = true;
                        continue;
                    }
                    if(std::abs(vm - ref) > BaseConstants::_tol_equal_float) return true;
                }
            }
            return false;
        }

        // set_vm writes every generator at the bus of the base placement, the last one
        // visited winning: on a shared bus row i takes one of them off, that may be the
        // one that left. The bus is put back at what stays there asks for -- the
        // generators left (they agree, _row_gen_v_conflicts), or the element whose
        // set-point no row moves. A bus they all leave is the PV -> PQ path's.
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _reseat_shared_buses(size_t i, const Eigen::Ref<const RealVect> & target_vm_pu_row, CplxVect & V) const {
            for(const GenVConstraint & con : _gen_v_constraints_){
                bool some_off = false;
                int live = -1;
                for(int gen_id : con.gens){
                    if(_gen_off_in_row(i, gen_id) || _suspended_in_row(i, TerminalKind::GEN, gen_id)) some_off = true;
                    else if(live < 0) live = gen_id;
                }
                if(!some_off) continue;
                const FixedVm * fixed = _fixed_vm_in_row(i, con.fixed);
                const real_type target = fixed != nullptr ? fixed->vm
                                                          : (live >= 0 ? target_vm_pu_row(live) : std::numeric_limits<real_type>::quiet_NaN());
                const int b = con.bus_solver;
                if(!std::isfinite(target) || b < 0 || b >= V.size()) continue;
                const real_type vm = std::abs(V(b));
                V(b) = vm > 0. ? V(b) * (target / vm) : cplx_type(target, 0.);
            }
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        bool _row_gen_v_conflicts(size_t) const { return false; }

        // ----- sbus_policy_.gen_v, generically (2-way, same split as above): feeds
        // BaseBatchSolverSynch's generic (SbusPolicy-agnostic) DC fast-path magnitude
        // reconstruction (_dc_gen_v_ / _dc_vm_row_grid) -- empty wherever
        // modify_gen_v does not exist (SbusPolicy::NOOP, ie ContingencyAnalysis) or
        // was never called. -----
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        const RealMat & _sbus_gen_v() const { return sbus_policy_.gen_v; }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        RealMat _sbus_gen_v() const { return RealMat(); }

        // ----- per-row "which branches did THIS row itself disconnect" ------------
        // used by _record_row_violations below to exclude a row's own disconnected
        // branches from that row's current-limit checks (they still look "connected"
        // via get_status_global(), only the Ybus coefficients were edited). Two
        // sources of truth, per instantiation: ContingencyAnalysis has a cache built
        // once per compute() from _branches_out_vect() (the sparse, add_n1-driven
        // representation); ScenarioSweep has no such cache (no li_defaults at all)
        // and instead reads the row directly off line_mask/trafo_mask.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<int> _row_skip_branch_ids(size_t i) const {
            return (i < _li_defaults_vect_cache_.size()) ? _li_defaults_vect_cache_[i] : std::vector<int>();
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        std::vector<int> _row_skip_branch_ids(size_t i) const {
            return ybus_policy_.branch_ids_for_row(static_cast<Eigen::Index>(i), n_line_);
        }

        // ----- the row as the outer loops see it (see OuterRowView) --------------
        // Everything this row changes compared with the grid, read off the same per-row
        // data the row's Sbus / Ybus are built from: its injections and generator outages
        // (SbusPolicy::Vary), its topological action, its contingency's branches. Dense per
        // element kind, and only for the kinds the row changes; `v` is the worker's own,
        // refilled for every row (its vectors keep their capacity).
        void _fill_outer_row_view(size_t i, const std::vector<int> * masked, OuterRowView & v) const {
            v.layout = &active_layout();
            v.masked = (masked != nullptr && !masked->empty()) ? masked : nullptr;
            v.resume = false;
            v.resume_from = nullptr;
            v.moved_trafo_blocks = nullptr;
            v.lost_p_mw = i < _row_lost_p_mw_.size() ? _row_lost_p_mw_[i] : std::numeric_limits<real_type>::quiet_NaN();
            // a row resuming from another solve's loops (set_row_seeds) shares only what that
            // solve did not share already: its DistributedSlack moved the targets the row
            // resumes from (see _set_outer_row_resume)
            const BatchRowSeed * seed = _row_seed(i);
            if(seed != nullptr && seed->outer && !std::isnan(v.lost_p_mw) && !std::isnan(seed->lost_p_mw_shared) &&
               !_row_gives_slack_weights(i)){
                v.lost_p_mw -= seed->lost_p_mw_shared;
            }
            v.clear_overrides();
            _fill_outer_row_injections(i, v);
            _fill_outer_row_trips(i, v);
            _fill_outer_row_topo(i, v);
            _fill_outer_row_branches(i, v);
            _fill_outer_row_slack_weights(i, v);
            v.suspended = _row_suspended(i);
            if(i < _row_tripped_controllers_.size() && !_row_tripped_controllers_[i].empty()){
                v.tripped_controllers = &_row_tripped_controllers_[i];
            }
        }
        // the weights row i gives some units (set_gen_slack_weights): what the DistributedSlack
        // loop shares the slack with (OuterGridView::gen_slack_weight). Nothing allocated on a
        // row giving none.
        void _fill_outer_row_slack_weights(size_t i, OuterRowView & v) const {
            const auto fill = [i](const SlackWeightTable & table, size_t nb_el, std::vector<real_type> & out){
                if(!table.has_row(i)) return;
                out.assign(nb_el, std::numeric_limits<real_type>::quiet_NaN());
                for(size_t col = 0; col < table.ids.size(); ++col){
                    out[static_cast<size_t>(table.ids[col])] = table.w(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(col));
                }
            };
            fill(_gen_slack_weights_, static_cast<size_t>(_grid_model.get_generators().nb()), v.gens.slack_weight);
            fill(_storage_slack_weights_, static_cast<size_t>(_grid_model.get_storages().nb()), v.storages.slack_weight);
        }
        // the generators a ContingencyAnalysis contingency trips (a ScenarioSweep's come
        // with its injections above) and the loads, static generators, hvdc lines and storage
        // units a row's contingency trips, both classes: out of the row, as a topological
        // action takes them out
        void _fill_outer_row_trips(size_t i, OuterRowView & v) const {
            const std::set<int> * gens = _row_tripped_gens_ca(i);
            if(gens != nullptr){
                const int nb_gen = _grid_model.get_generators().nb();
                if(v.gens.off.empty()) v.gens.off.assign(static_cast<std::size_t>(nb_gen), 0);
                for(int g : *gens) if(g >= 0 && g < nb_gen) v.gens.off[static_cast<std::size_t>(g)] = 1;
            }
            const std::vector<int> loads = _row_tripped_loads(i);
            if(!loads.empty()){
                const int nb_load = _grid_model.get_loads().nb();
                if(v.loads.off.empty()) v.loads.off.assign(static_cast<std::size_t>(nb_load), 0);
                for(int l : loads) if(l >= 0 && l < nb_load) v.loads.off[static_cast<std::size_t>(l)] = 1;
            }
            const std::vector<int> sgens = _row_tripped_sgens(i);
            if(!sgens.empty()){
                const int nb_sgen = _grid_model.get_static_generators().nb();
                if(v.sgens.off.empty()) v.sgens.off.assign(static_cast<std::size_t>(nb_sgen), 0);
                for(int s : sgens) if(s >= 0 && s < nb_sgen) v.sgens.off[static_cast<std::size_t>(s)] = 1;
            }
            const std::vector<int> hvdcs = _row_tripped(InjectionTrip::HVDC, i);
            if(!hvdcs.empty()){
                v.hvdc_off.assign(static_cast<std::size_t>(_grid_model.get_dclines().nb()), 0);
                for(int h : hvdcs) v.hvdc_off[static_cast<std::size_t>(h)] = 1;
            }
            const std::vector<int> storages = _row_tripped(InjectionTrip::STORAGE, i);
            if(!storages.empty()){
                const int nb_storage = _grid_model.get_storages().nb();
                if(v.storages.off.empty()) v.storages.off.assign(static_cast<std::size_t>(nb_storage), 0);
                for(int s : storages) if(s >= 0 && s < nb_storage) v.storages.off[static_cast<std::size_t>(s)] = 1;
            }
        }
        // where the row's loops start: a row chained on the previous one (TimeSeries) from its
        // equations -- the buses its loops froze, the taps they moved, ... (the loops undo what
        // this row does not call for); a row seeded from the "n" solve (init_from_n_powerflow,
        // a TimeSeries' first one included) from that solve's; any other from the grid
        void _set_outer_row_resume(size_t i, OuterRowView & v) const {
            // a row giving units slack weights of its own starts from the grid's targets: the
            // "n" solve's loops shared its imbalance with the grid's weights, which the row's
            // would then only complete (see set_gen_slack_weights)
            if(_row_gives_slack_weights(i)){
                v.resume = false;
                v.resume_from = nullptr;
                return;
            }
            // a row seeded from another solve resumes from where that one's loops ended
            // (set_row_seeds)
            const BatchRowSeed * seed = _row_seed(i);
            if(seed != nullptr && seed->outer){
                v.resume_from = seed->outer.get();
                v.resume = true;
                return;
            }
            const bool chained = INIT == BatchInitKind::FromPreviousStep && i > 0;
            v.resume_from = chained ? nullptr : _seeded_row_resume_point();
            v.resume = chained || v.resume_from != nullptr;
        }
        // ----- remedial actions (ContingencyAnalysis) -------------------------------
        static ContingencyTuple _contingency_tuple(const ContingencyElements & cont){
            auto vect = [](const std::set<int> & els){ return std::vector<int>(els.begin(), els.end()); };
            return ContingencyTuple(vect(cont.branches), vect(cont.shunts), vect(cont.loads), vect(cont.gens),
                                    vect(cont.branches_side1), vect(cont.branches_side2), vect(cont.sgens),
                                    vect(cont.storages), vect(cont.svcs), vect(cont.hvdcs));
        }
        void _check_strategies_computed(const char * fun_name) const {
            if(_strategy_rows_.size() != _strategies_.size()){
                std::ostringstream msg;
                msg << algo_name() << "::" << fun_name << ": the strategies are solved by compute(); call it first.";
                throw std::runtime_error(msg.str());
            }
        }
        // row i's outer loops as its solve left them, for the strategies that resume from it
        void _maybe_keep_row_resume(size_t i, const AlgorithmSelector & algo){
            if(i >= _keep_row_resume_.size() || !_keep_row_resume_[i]) return;
            _row_resume_points_[i] = algo.get_outer_resume_point();
        }

        // Before the rows run: what the strategies need of them. The contingency rows a
        // strategy resumes from keep where their outer loops ended (_maybe_keep_row_resume).
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _prepare_strategies(size_t nb_steps){
            _keep_row_resume_.clear();
            _row_resume_points_.clear();
            if(_strategies_.empty()) return;
            if(!_algo.ac_solver_used()){
                std::ostringstream msg;
                msg << algo_name() << "::compute: remedial actions (add_strategy) need an AC algorithm: the "
                    << "topological actions are played by a ScenarioSweep, whose DC path does not support them "
                       "yet. Use change_algorithm, or clear_strategies.";
                throw std::runtime_error(msg.str());
            }
            if(_strategy_condition_ == StrategyCondition::ANY_VIOLATION && !_compute_limit_violations_){
                std::ostringstream msg;
                msg << algo_name() << "::compute: the strategy condition ANY_VIOLATION reads the "
                    << "contingencies' limit violations: set compute_limit_violations.";
                throw std::runtime_error(msg.str());
            }
            if(_keep_jacobian_){
                std::ostringstream msg;
                msg << algo_name() << "::compute: keep_jacobian does not cover the strategies (add_strategy). "
                    << "Turn it off, or clear_strategies.";
                throw std::runtime_error(msg.str());
            }
            if(!_strategy_warm_start_ || !_algo.supports_outer_loops()) return;
            _keep_row_resume_.assign(nb_steps, 0);
            _row_resume_points_.assign(nb_steps, nullptr);
            for(int row : _strategy_contingency_rows()){
                if(row >= 0) _keep_row_resume_[static_cast<size_t>(row)] = 1;
            }
        }

        // per strategy (in the order they were added), the row of its contingency in this
        // batch (as my_contingencies orders them), -1 for one no longer registered: the rows
        // numbered in one walk over the contingencies, not one walk per strategy
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<int> _strategy_contingency_rows() const {
            const auto & conts = ybus_policy_.li_defaults;
            std::map<const ContingencyElements *, int> row_of;  // a set's elements do not move
            int row = 0;
            for(const ContingencyElements & cont : conts) row_of.emplace(&cont, row++);
            std::vector<int> res;
            res.reserve(_strategies_.size());
            for(const auto & strategy : _strategies_){
                const auto it = conts.find(strategy.first);
                res.push_back(it == conts.end() ? -1 : row_of.find(&*it)->second);
            }
            return res;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && !S::supports_vary), int>::type = 0>
        void _prepare_strategies(size_t){}

        // whether contingency row `row` calls for its strategies (see StrategyCondition)
        bool _strategy_condition_met(size_t row) const {
            if(_strategy_condition_ == StrategyCondition::ALWAYS) return true;
            const bool conv = row < _converged_mask_.size() && _converged_mask_[row] != 0;
            return conv && row < _violations.size() && !_violations[row].empty();
        }

        /**
         * After the contingencies: the strategies, in a second batch (a ScenarioSweep on the
         * same grid, configured as this one). One row per simulated strategy: its
         * contingency's elements as that row's masks, its action as the row's topological
         * action -- the sweep lets the contingency win where both name an element -- and,
         * with strategy_warm_start, its contingency's solution (and outer loops) as the row's
         * seed (set_row_seeds).
         */
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _maybe_run_strategies(const Eigen::Ref<const CplxVect> & Vinit, int max_iter, real_type tol){
            using StrategySweep = BaseBatchSweep<Y, ::ls2g::SbusPolicy::Vary, INIT>;
            using SweepBoolMat = typename StrategySweep::BoolMat;
            _strategy_sweep_.reset();
            _strategy_rows_.assign(_strategies_.size(), -1);
            _strategy_skip_reasons_.assign(_strategies_.size(), std::string());
            if(_strategies_.empty()) return;

            // which strategies run, and the contingency row of each
            std::vector<size_t> run;
            std::vector<size_t> cont_row_of_run;
            const std::vector<int> cont_rows = _strategy_contingency_rows();
            for(size_t k = 0; k < _strategies_.size(); ++k){
                const ContingencyElements & cont = _strategies_[k].first;
                if(cont_rows[k] < 0){
                    _strategy_skip_reasons_[k] = "its contingency is no longer registered";
                    continue;
                }
                const size_t row = static_cast<size_t>(cont_rows[k]);
                if(!cont.branches_side1.empty() || !cont.branches_side2.empty()){
                    _strategy_skip_reasons_[k] = "its contingency opens a branch at one end only, which a "
                                                 "strategy does not support yet";
                    continue;
                }
                if(!_strategy_condition_met(row)){
                    const bool conv = row < _converged_mask_.size() && _converged_mask_[row] != 0;
                    _strategy_skip_reasons_[k] = conv ? "its contingency leaves no limit violation (ANY_VIOLATION)"
                                                      : "its contingency did not converge (ANY_VIOLATION)";
                    continue;
                }
                run.push_back(k);
                cont_row_of_run.push_back(row);
            }
            if(run.empty()){
                _keep_row_resume_.clear();
                _row_resume_points_.clear();
                return;
            }

            const size_t nb_rows = run.size();
            const int n_line = static_cast<int>(n_line_);
            std::shared_ptr<StrategySweep> sweep = std::make_shared<StrategySweep>(_grid_model);
            _configure_strategy_sweep(*sweep);
            // an action the sweep does not support yet leaves its own row out, not the batch
            sweep->_topo_refusals_per_row_ = true;

            // the rows: the contingency's elements as masks, the action on top
            std::vector<TopoAction> actions;
            actions.reserve(nb_rows);
            SweepBoolMat line_mask, trafo_mask, gen_mask, load_mask, shunt_mask, sgen_mask, storage_mask, svc_mask, hvdc_mask;
            auto set_cell = [nb_rows](SweepBoolMat & mask, Eigen::Index nb_el, size_t row, int el_id){
                if(mask.rows() == 0) mask = SweepBoolMat::Constant(static_cast<Eigen::Index>(nb_rows), nb_el, false);
                mask(static_cast<Eigen::Index>(row), el_id) = true;
            };
            const Eigen::Index nb_trafo = static_cast<Eigen::Index>(n_trafos_);
            for(size_t r = 0; r < nb_rows; ++r){
                const auto & strategy = _strategies_[run[r]];
                actions.push_back(_remedial_actions_[static_cast<size_t>(strategy.second)]);
                const ContingencyElements & cont = strategy.first;
                for(int br : cont.branches){
                    if(br < n_line) set_cell(line_mask, n_line, r, br);
                    else set_cell(trafo_mask, nb_trafo, r, br - n_line);
                }
                for(int g : cont.gens) set_cell(gen_mask, _grid_model.get_generators().nb(), r, g);
                for(int l : cont.loads) set_cell(load_mask, _grid_model.get_loads().nb(), r, l);
                for(int sh : cont.shunts) set_cell(shunt_mask, _grid_model.get_shunts().nb(), r, sh);
                for(int sg : cont.sgens) set_cell(sgen_mask, _grid_model.get_static_generators().nb(), r, sg);
                for(int st : cont.storages) set_cell(storage_mask, _grid_model.get_storages().nb(), r, st);
                for(int sv : cont.svcs) set_cell(svc_mask, _grid_model.get_svcs().nb(), r, sv);
                for(int h : cont.hvdcs) set_cell(hvdc_mask, _grid_model.get_dclines().nb(), r, h);
            }
            sweep->set_topo_actions(actions);
            if(line_mask.rows() > 0) sweep->set_contingency_lines(line_mask);
            if(trafo_mask.rows() > 0) sweep->set_contingency_trafos(trafo_mask);
            if(gen_mask.rows() > 0) sweep->set_contingency_gens(gen_mask);
            if(load_mask.rows() > 0) sweep->set_contingency_loads(load_mask);
            if(shunt_mask.rows() > 0) sweep->set_contingency_shunts(shunt_mask);
            if(sgen_mask.rows() > 0) sweep->set_contingency_sgens(sgen_mask);
            if(storage_mask.rows() > 0) sweep->set_contingency_storages(storage_mask);
            if(svc_mask.rows() > 0) sweep->set_contingency_svcs(svc_mask);
            if(hvdc_mask.rows() > 0) sweep->set_contingency_hvdcs(hvdc_mask);

            // the seeds: one per contingency, shared by its strategies
            if(_strategy_warm_start_){
                std::vector<BatchRowSeed> seeds;
                std::vector<int> row_seed(nb_rows, -1);
                std::map<size_t, int> seed_of_cont;
                const auto & V_rows = _voltages.raw();
                for(size_t r = 0; r < nb_rows; ++r){
                    const size_t c = cont_row_of_run[r];
                    if(c >= _converged_mask_.size() || _converged_mask_[c] == 0) continue;
                    const auto found = seed_of_cont.find(c);
                    if(found != seed_of_cont.end()){
                        row_seed[r] = found->second;
                        continue;
                    }
                    BatchRowSeed seed;
                    if(static_cast<Eigen::Index>(c) < V_rows.rows()) seed.V = V_rows.row(static_cast<Eigen::Index>(c)).transpose();
                    if(c < _row_resume_points_.size()) seed.outer = _row_resume_points_[c];
                    if(seed.outer && c < _row_lost_p_mw_.size()) seed.lost_p_mw_shared = _row_lost_p_mw_[c];
                    seeds.push_back(seed);
                    seed_of_cont[c] = static_cast<int>(seeds.size()) - 1;
                    row_seed[r] = seed_of_cont[c];
                }
                sweep->set_row_seeds(seeds, row_seed);
            }
            // the contingencies' loop states have done their job
            _keep_row_resume_.clear();
            _row_resume_points_.clear();

            sweep->compute(Vinit, max_iter, tol);
            for(size_t r = 0; r < nb_rows; ++r) _strategy_rows_[run[r]] = static_cast<int>(r);
            _strategy_sweep_ = std::move(sweep);
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && !S::supports_vary), int>::type = 0>
        void _maybe_run_strategies(const Eigen::Ref<const CplxVect> &, int, real_type){}

        // the strategies' sweep solves as this batch does: the same algorithm and settings
        template<class Sweep>
        void _configure_strategy_sweep(Sweep & sweep) const {
            sweep.change_algorithm(get_algo_name());
            sweep.set_algo_config(get_algo_config());
            sweep.set_nb_thread(get_nb_thread());
            sweep.set_init_from_n_powerflow(get_init_from_n_powerflow());
            sweep.set_handle_disconnected_grid(_handle_disconnected_grid);
            sweep.set_prebalance_active_power(_prebalance_active_power_);
            sweep.set_compute_limit_violations(_compute_limit_violations_);
            sweep.set_violation_threshold(_violation_threshold_);
            sweep.set_violation_rel_tol(_violation_rel_tol_);
            sweep.set_violation_increase_thresholds(get_violation_increase_thresholds());
            sweep.set_compute_physical_violations(_compute_physical_violations_);
            sweep.set_physical_violation_tol_mva(_physical_tol_mva_);
            sweep.set_physical_violation_tol_vm_pu(_physical_tol_vm_pu_);
            sweep.set_compute_gen_results(_compute_gen_results_);
        }

        // ----- per-row seeds (set_row_seeds) -----------------------------------------
        // row i's seed, null for none
        const BatchRowSeed * _row_seed(size_t i) const {
            if(i >= _row_seed_of_.size() || _row_seed_of_[i] < 0) return nullptr;
            return &_row_seeds_[static_cast<size_t>(_row_seed_of_[i])];
        }
        // the voltage row i starts from when it has a seed giving one (on the solver labelling,
        // see _prepare_row_seeds), null to start from the batch's seed
        const CplxVect * _row_seed_v(size_t i) const {
            if(i >= _row_seed_of_.size() || _row_seed_of_[i] < 0) return nullptr;
            const size_t k = static_cast<size_t>(_row_seed_of_[i]);
            if(k >= _row_seed_solver_.size() || _row_seeds_[k].V.size() == 0) return nullptr;
            return &_row_seed_solver_[k];
        }
        // every seed on this compute()'s labelling, once, before the rows run: its value where
        // it holds a finite, nonzero one, the batch's seed elsewhere -- an extra bus of the union
        // layout from its substation's first busbar, as _maybe_seed_extra_buses does it.
        // Turned so that the batch's reference bus starts at the angle the batch's seed gives
        // it: the solve holds that angle where the row starts, so a seed measured from another
        // reference (a contingency analysis may pick another angle reference than its
        // strategies' sweep) would come out turned by a constant angle -- the same flows,
        // other voltages.
        void _prepare_row_seeds(const CplxVect & Vinit_solver){
            _row_seed_solver_.clear();
            if(_row_seed_of_.empty()) return;
            const auto & me_to_solver = active_layout().id_me_to_solver;
            const auto & solver_to_me = active_layout().id_solver_to_me;
            const auto & slack_solver = active_layout().slack_bus_id_solver;
            const int ref = slack_solver.size() > 0 ? slack_solver[0].cast_int() : -1;
            auto is_value = [](const cplx_type & v){
                return std::isfinite(v.real()) && std::isfinite(v.imag()) && std::abs(v) > 0.;
            };
            _row_seed_solver_.reserve(_row_seeds_.size());
            for(const BatchRowSeed & seed : _row_seeds_){
                CplxVect V = Vinit_solver;
                if(seed.V.size() > 0){
                    // the turn putting the seed's reference angle on the batch's (none where
                    // either gives the reference bus no value)
                    cplx_type turn(1., 0.);
                    if(ref >= 0 && ref < Vinit_solver.size()){
                        const int ref_me = solver_to_me[ref].cast_int();
                        if(ref_me >= 0 && ref_me < seed.V.size() && is_value(seed.V(ref_me)) &&
                           is_value(Vinit_solver(ref))){
                            const cplx_type to = Vinit_solver(ref) / std::abs(Vinit_solver(ref));
                            const cplx_type from = seed.V(ref_me) / std::abs(seed.V(ref_me));
                            turn = to * std::conj(from);
                        }
                    }
                    for(int bus_me : _extra_buses_me_){
                        const int b = me_to_solver[bus_me].cast_int();
                        if(b >= 0 && b < V.size()) V(b) = cplx_type(0., 0.);
                    }
                    for(Eigen::Index b = 0; b < V.size(); ++b){
                        const int me = solver_to_me[static_cast<int>(b)].cast_int();
                        if(me < 0 || me >= seed.V.size()) continue;
                        const cplx_type v = seed.V(me);
                        if(is_value(v)) V(b) = v * turn;
                    }
                    _maybe_seed_extra_buses(V);
                }
                _row_seed_solver_.push_back(V);
            }
        }

        // whether row i gives a slack weight of its own to a unit it keeps: one it gives a unit it
        // (or the grid) disconnects takes no share, and changes nothing in the row
        bool _row_gives_slack_weights(size_t i) const {
            const auto gives = [i](const SlackWeightTable & table, const std::vector<bool> & status, const auto & off){
                if(!table.has_row(i)) return false;
                for(size_t col = 0; col < table.ids.size(); ++col){
                    const int el_id = table.ids[col];
                    if(std::isnan(table.w(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(col)))) continue;
                    if(status[static_cast<size_t>(el_id)] && !off(el_id)) return true;
                }
                return false;
            };
            return gives(_gen_slack_weights_, _grid_model.get_generators().get_status(),
                         [this, i](int gen_id){ return this->_gen_off_in_row(i, gen_id); }) ||
                   gives(_storage_slack_weights_, _grid_model.get_storages().get_status(),
                         [this, i](int storage_id){ return this->_storage_leaves_base_bus(i, storage_id); });
        }
        // whether row i's outer loops start from the grid's targets (see _set_outer_row_resume)
        // while its voltage is a solved state's -- the "n" solve's (init_from_n_powerflow) or the
        // previous row's -- where a bus those loops froze at a reactive limit sits off its
        // set-point. Restarted PV, such a bus would hold that magnitude: nothing in the row's own
        // loops has to freeze it again.
        bool _row_restarts_outer_loops_from_solved_v(size_t i) const {
            if(!_row_gives_slack_weights(i)) return false;
            const bool chained = INIT == BatchInitKind::FromPreviousStep && i > 0;
            return chained || _init_from_n_powerflow;
        }
        // |V| at every regulated bus back to its set-point, as the batch seeds the caller's
        // starting voltage (LSGrid::build_solver_input), the buses
        // set_keep_vinit_at_group_controlled_buses holds left alone
        void _seed_vm_at_set_points(CplxVect & V) const {
            const SolverBusIdVect & me_to_solver = active_layout().id_me_to_solver;
            seed_vm_keeping(V, _vm_held_buses(), [this, &me_to_solver](CplxVect & V_seed){
                _grid_model.get_generators().set_vm(V_seed, me_to_solver);
                _grid_model.get_dclines().set_vm(V_seed, me_to_solver);
                _grid_model.get_svcs().set_vm(V_seed, me_to_solver);
                _grid_model.get_storages().set_vm(V_seed, me_to_solver);
            });
        }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _fill_outer_row_injections(size_t i, OuterRowView & v) const {
            const Eigen::Index row = static_cast<Eigen::Index>(i);
            auto fill = [row](const RealMat & mat, std::vector<real_type> & out){
                if(mat.rows() == 0 || row >= mat.rows()) return;
                out.resize(static_cast<std::size_t>(mat.cols()));
                for(Eigen::Index c = 0; c < mat.cols(); ++c) out[static_cast<std::size_t>(c)] = mat(row, c);
            };
            fill(sbus_policy_.gen_p, v.gens.target_p);
            fill(sbus_policy_.gen_v, v.gens.target_vm);
            // what a DistributedSlack loop shares on, where loads or static generators join
            fill(sbus_policy_.load_p, v.loads.target_p);
            fill(sbus_policy_.load_q, v.loads.target_q);
            fill(sbus_policy_.sgen_p, v.sgens.target_p);
            const int nb_gen = _grid_model.get_generators().nb();
            if(sbus_policy_.has_gen_off()){
                v.gens.off.assign(static_cast<std::size_t>(nb_gen), 0);
                for(int g = 0; g < nb_gen; ++g) v.gens.off[static_cast<std::size_t>(g)] = _gen_off_in_row(i, g) ? 1 : 0;
            }
            if(i < sbus_policy_.topo_gens_on.size() && !sbus_policy_.topo_gens_on[i].empty()){
                v.gens.bus_solver.assign(static_cast<std::size_t>(nb_gen), OuterRowView::Units::GRID_BUS);
                for(const auto & gen_on : sbus_policy_.topo_gens_on[i]){
                    if(gen_on.gen_id >= 0 && gen_on.gen_id < nb_gen) v.gens.bus_solver[static_cast<std::size_t>(gen_on.gen_id)] = gen_on.bus_solver;
                    // a placed generator is on in its row (topo_gen_off may list its base bus)
                    if(!v.gens.off.empty()) v.gens.off[static_cast<std::size_t>(gen_on.gen_id)] = 0;
                }
            }
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _fill_outer_row_injections(size_t, OuterRowView &) const {}
        // loads and storage units a topological action moves or disconnects (generators come
        // with the injections above)
        void _fill_outer_row_topo(size_t i, OuterRowView & v) const {
            if(i >= _row_topo_.size()) return;
            const RowTopoPlan & plan = _row_topo_[i];
            const SolverBusIdVect & to_solver = active_layout().id_me_to_solver;
            auto place = [&to_solver](const std::vector<TopoElPlacement> & placements, int nb, OuterRowView::Units & u){
                if(placements.empty()) return;
                // the loads the row's contingency trips may have set `off` already
                if(u.off.empty()) u.off.assign(static_cast<std::size_t>(nb), 0);
                if(u.bus_solver.empty()) u.bus_solver.assign(static_cast<std::size_t>(nb), OuterRowView::Units::GRID_BUS);
                for(const TopoElPlacement & p : placements){
                    if(p.el_id < 0 || p.el_id >= nb) continue;
                    if(p.row_bus_me < 0){ u.off[static_cast<std::size_t>(p.el_id)] = 1; continue; }
                    const int b = to_solver[p.row_bus_me].cast_int();
                    u.bus_solver[static_cast<std::size_t>(p.el_id)] = b == BaseConstants::_deactivated_bus_id ? -1 : b;
                }
            };
            place(plan.loads, _grid_model.get_loads().nb(), v.loads);
            place(plan.storages, _grid_model.get_storages().nb(), v.storages);
        }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _fill_outer_row_branches(size_t i, OuterRowView & v) const {
            const int nb_lines = static_cast<int>(n_line_);
            const int nb_trafos = static_cast<int>(n_trafos_);
            for(int br_id : _row_skip_branch_ids(i)){
                std::vector<char> & off = br_id < nb_lines ? v.lines.off : v.trafos.off;
                const int nb = br_id < nb_lines ? nb_lines : nb_trafos;
                const int el = br_id < nb_lines ? br_id : br_id - nb_lines;
                if(el < 0 || el >= nb) continue;
                if(off.empty()) off.assign(static_cast<std::size_t>(nb), 0);
                off[static_cast<std::size_t>(el)] = 1;
            }
            if(i < ybus_policy_.topo_branches_moved.size()){
                for(const auto & placement : ybus_policy_.topo_branches_moved[i]){
                    const bool is_line = placement.branch_id < nb_lines;
                    OuterRowView::Branches & b = is_line ? v.lines : v.trafos;
                    const int nb = is_line ? nb_lines : nb_trafos;
                    const int el = is_line ? placement.branch_id : placement.branch_id - nb_lines;
                    if(el < 0 || el >= nb) continue;
                    if(b.bus1_solver.empty()){
                        b.bus1_solver.assign(static_cast<std::size_t>(nb), OuterRowView::Units::GRID_BUS);
                        b.bus2_solver.assign(static_cast<std::size_t>(nb), OuterRowView::Units::GRID_BUS);
                    }
                    b.bus1_solver[static_cast<std::size_t>(el)] = placement.bus1_solver < 0 ? -1 : placement.bus1_solver;
                    b.bus2_solver[static_cast<std::size_t>(el)] = placement.bus2_solver < 0 ? -1 : placement.bus2_solver;
                }
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _fill_outer_row_branches(size_t, OuterRowView &) const {}

        // ----- per-row violation recording ---------------------------------------
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _record_row_violations(size_t i, const CplxVect & V, const std::vector<int> * masked_ids){
            const bool ac_solver_used = _algo.ac_solver_used();
            const real_type sn_mva = _grid_model.get_sn_mva();

            std::vector<int> skip_lines, skip_trafos;
            for(int br_id : _row_skip_branch_ids(i)){
                if(static_cast<size_t>(br_id) < n_line_) skip_lines.push_back(br_id);
                else skip_trafos.push_back(static_cast<int>(br_id - static_cast<int>(n_line_)));
            }
            const std::vector<int> * masked_ids_use = (masked_ids != nullptr && !masked_ids->empty()) ? masked_ids : nullptr;

            batch_sweep_detail::check_bus_voltage_violations(V, active_layout().id_me_to_solver, _grid_model.get_bus_vmin_kv(), _grid_model.get_bus_vmax_kv(),
                                         _grid_model.get_bus_vn_kv(), _grid_model.get_substations(),
                                         _violation_threshold_, _violation_rel_tol_, masked_ids_use, _violations[i]);
            const std::vector<BranchBusOverride> * overrides =
                (i < _row_branch_overrides_.size() && !_row_branch_overrides_[i].empty()) ? &_row_branch_overrides_[i] : nullptr;
            batch_sweep_detail::check_current_violations(_grid_model.get_powerlines_as_data(), ViolationElementType::LINE,
                                     V, active_layout().id_me_to_solver, _grid_model.get_bus_vn_kv(), ac_solver_used, sn_mva,
                                     _grid_model.get_powerlines_as_data().get_limit_a1_ka(),
                                     _grid_model.get_powerlines_as_data().get_limit_a2_ka(),
                                     _violation_threshold_, _violation_rel_tol_, skip_lines, _violations[i],
                                     overrides, 0, nullptr, _row_models(i));
            // the taps this row's outer loops left its transformers at (_record_row_trafo_blocks)
            const auto * blocks = (i < _row_trafo_blocks_.size() && !_row_trafo_blocks_[i].empty())
                                  ? &_row_trafo_blocks_[i] : nullptr;
            batch_sweep_detail::check_current_violations(_grid_model.get_trafos_as_data(), ViolationElementType::TRAFO,
                                     V, active_layout().id_me_to_solver, _grid_model.get_bus_vn_kv(), ac_solver_used, sn_mva,
                                     _grid_model.get_trafos_as_data().get_limit_a1_ka(),
                                     _grid_model.get_trafos_as_data().get_limit_a2_ka(),
                                     _violation_threshold_, _violation_rel_tol_, skip_trafos, _violations[i],
                                     overrides, n_line_, blocks, _row_models(i));
            if(_violation_increase_thresholds_.can_filter()) _drop_violations_not_increased(_violations[i]);
        }
        static std::tuple<int, int, int, int> _violation_key(const LimitViolation & v){
            return std::make_tuple(static_cast<int>(v.element_type), v.element_id, v.side,
                                   static_cast<int>(v.violation_type));
        }
        // Built once per compute(), from the "n" violations, before any row is recorded.
        void _index_n_case_violations(){
            _violations_n_index_.clear();
            if(!_violation_increase_thresholds_.can_filter()) return;
            for(const LimitViolation & v : _violations_n_) _violations_n_index_[_violation_key(v)] = v.value;
        }
        // Read only (the rows of a threaded batch call it concurrently).
        void _drop_violations_not_increased(std::vector<LimitViolation> & row) const {
            row.erase(std::remove_if(row.begin(), row.end(), [this](const LimitViolation & v){
                const auto it = _violations_n_index_.find(_violation_key(v));
                if(it == _violations_n_index_.end()) return false;  // not in the base case
                return !_violation_increase_thresholds_.to_report(v.violation_type, v.value, it->second);
            }), row.end());
        }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _record_row_violations_dispatch(size_t i, const CplxVect & V, const std::vector<int> * masked_ids) {
            _record_row_violations(i, V, masked_ids);
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _record_row_violations_dispatch(size_t, const CplxVect &, const std::vector<int> *) {}

        // ----- per-row reactive-capability recording ------------------------------
        // Whether THIS row disconnected that generator: a ScenarioSweep generator
        // contingency (its mask or its topological action), a ContingencyAnalysis
        // contingency tripping it; always false where Ybus does not vary.
        template<class Y = YbusPolicy, class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _gen_off_in_row(size_t i, int gen_id) const {
            return sbus_policy_.gen_off_in(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(gen_id));
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!S::supports_vary && Y::supports_contingency, int>::type = 0>
        bool _gen_off_in_row(size_t i, int gen_id) const { return ybus_policy_.gen_off_in_row(i, gen_id); }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!S::supports_vary && !Y::supports_contingency, int>::type = 0>
        bool _gen_off_in_row(size_t, int) const { return false; }
        // ... whether some row disconnects a generator at all
        template<class Y = YbusPolicy, class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _any_gen_off() const { return sbus_policy_.has_gen_off(); }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!S::supports_vary && Y::supports_contingency, int>::type = 0>
        bool _any_gen_off() const { return ybus_policy_.has_gen_off(); }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!S::supports_vary && !Y::supports_contingency, int>::type = 0>
        bool _any_gen_off() const { return false; }
        // ... whether some row's topological action puts a base-off generator back
        // (ScenarioSweep only), and the generators each row puts back
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _has_gens_on() const { return sbus_policy_.has_gens_on(); }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        bool _has_gens_on() const { return false; }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        const std::vector<std::vector<::ls2g::SbusPolicy::Vary::GenOn> > & _topo_gens_on_rows() const { return sbus_policy_.topo_gens_on; }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        const std::vector<std::vector<::ls2g::SbusPolicy::Vary::GenOn> > & _topo_gens_on_rows() const {
            static const std::vector<std::vector<::ls2g::SbusPolicy::Vary::GenOn> > none;
            return none;
        }

        // Whether THIS row disconnected that load / shunt: its contingency
        // (ContingencyAnalysis) or its set_contingency_loads / set_contingency_shunts mask
        // (ScenarioSweep; a load its topological action takes off is _load_leaves_base_bus')
        template<class Y = YbusPolicy, class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _load_off_in_row(size_t i, int load_id) const {
            return sbus_policy_.load_off_in(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(load_id));
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!S::supports_vary && Y::supports_contingency, int>::type = 0>
        bool _load_off_in_row(size_t i, int load_id) const { return ybus_policy_.load_off_in_row(i, load_id); }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!S::supports_vary && !Y::supports_contingency, int>::type = 0>
        bool _load_off_in_row(size_t, int) const { return false; }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _shunt_off_in_row(size_t i, int shunt_id) const { return ybus_policy_.shunt_off_in_row(i, shunt_id); }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        bool _shunt_off_in_row(size_t, int) const { return false; }
        // the loads / shunts row i's contingency trips (sorted ids), for the few places
        // that walk them rather than test them one by one
        template<class Y = YbusPolicy, class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        std::vector<int> _row_tripped_loads(size_t i) const {
            std::vector<int> res;
            const auto & mask = sbus_policy_.load_off;
            const Eigen::Index row = static_cast<Eigen::Index>(i);
            if(mask.rows() == 0 || row >= mask.rows()) return res;
            for(Eigen::Index l = 0; l < mask.cols(); ++l) if(mask(row, l)) res.push_back(static_cast<int>(l));
            return res;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!S::supports_vary && Y::supports_contingency, int>::type = 0>
        std::vector<int> _row_tripped_loads(size_t i) const {
            if(i >= ybus_policy_.li_rows.size()) return std::vector<int>();
            return std::vector<int>(ybus_policy_.li_rows[i].loads.begin(), ybus_policy_.li_rows[i].loads.end());
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!S::supports_vary && !Y::supports_contingency, int>::type = 0>
        std::vector<int> _row_tripped_loads(size_t) const { return std::vector<int>(); }
        template<class Y = YbusPolicy, class S = SbusPolicy, typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        std::vector<int> _row_tripped_shunts(size_t i) const { return ybus_policy_.shunt_ids_for_row(static_cast<Eigen::Index>(i)); }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        std::vector<int> _row_tripped_shunts(size_t i) const {
            if(i >= ybus_policy_.li_rows.size()) return std::vector<int>();
            return std::vector<int>(ybus_policy_.li_rows[i].shunts.begin(), ybus_policy_.li_rows[i].shunts.end());
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        std::vector<int> _row_tripped_shunts(size_t) const { return std::vector<int>(); }
        // what row i's ContingencyAnalysis contingency trips, nullptr anywhere else
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        const ContingencyElements * _row_contingency(size_t i) const {
            return i < ybus_policy_.li_rows.size() ? &ybus_policy_.li_rows[i] : nullptr;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && !S::supports_vary), int>::type = 0>
        const ContingencyElements * _row_contingency(size_t) const { return nullptr; }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _sgen_off_in_row(size_t i, int sgen_id) const {
            return sbus_policy_.sgen_off_in(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(sgen_id));
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        bool _sgen_off_in_row(size_t i, int sgen_id) const {
            const ContingencyElements * cont = _row_contingency(i);
            return cont != nullptr && cont->sgens.count(sgen_id) > 0;
        }
        // what row i trips of that kind (sorted ids), and whether it trips that element: its
        // contingency or its mask, nothing where no row trips anything
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        std::vector<int> _row_tripped(InjectionTrip kind, size_t i) const { return ybus_policy_.ids_for_row(kind, i); }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        std::vector<int> _row_tripped(InjectionTrip, size_t) const { return std::vector<int>(); }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _is_tripped(InjectionTrip kind, size_t i, int el_id) const { return ybus_policy_.tripped_in_row(kind, i, el_id); }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        bool _is_tripped(InjectionTrip, size_t, int) const { return false; }
        // the static generators row i trips (sorted ids): its contingency or its mask
        std::vector<int> _row_tripped_sgens(size_t i) const {
            std::vector<int> res;
            const int nb_sgen = _grid_model.get_static_generators().nb();
            for(int sgen_id = 0; sgen_id < nb_sgen; ++sgen_id) if(_sgen_off_in_row(i, sgen_id)) res.push_back(sgen_id);
            return res;
        }
        bool _hvdc_off_in_row(size_t i, int hvdc_id) const { return _is_tripped(InjectionTrip::HVDC, i, hvdc_id); }

        // the generators row i's ContingencyAnalysis contingency trips (a ScenarioSweep
        // reads its mask through _gen_off_in_row)
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        const std::set<int> * _row_tripped_gens_ca(size_t i) const {
            if(i >= ybus_policy_.li_rows.size() || ybus_policy_.li_rows[i].gens.empty()) return nullptr;
            return &ybus_policy_.li_rows[i].gens;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && !S::supports_vary), int>::type = 0>
        const std::set<int> * _row_tripped_gens_ca(size_t) const { return nullptr; }

        // the generators row i has out, ascending, in `out`: exactly those _gen_off_in_row says
        // so of, listed. A ContingencyAnalysis row's are its contingency's trip list (asking
        // _gen_off_in_row for every generator would be a set lookup each); elsewhere the masks
        // are scanned.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _row_gens_off(size_t i, int nb_gen, std::vector<int> & out) const {
            out.clear();
            const std::set<int> * gens = _row_tripped_gens_ca(i);
            if(gens == nullptr) return;
            for(int gen_id : *gens) if(gen_id >= 0 && gen_id < nb_gen) out.push_back(gen_id);
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && !S::supports_vary), int>::type = 0>
        void _row_gens_off(size_t i, int nb_gen, std::vector<int> & out) const {
            out.clear();
            for(int gen_id = 0; gen_id < nb_gen; ++gen_id) if(_gen_off_in_row(i, gen_id)) out.push_back(gen_id);
        }

        // This row's own active set-point for that generator, in MW -- the number the
        // distributed slack's share is added ON TOP of (see GenPCheck.hpp). Exactly what
        // SbusPolicy::Vary::fill_row stamped into this row's injection: its own gen_p row
        // where modify_gen_p was given one, the grid's target otherwise. Where the
        // injection does not vary at all (ContingencyAnalysis), the grid's target IS the
        // row's.
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        real_type _gen_target_p_in_row(size_t i, int gen_id) const {
            const auto & mat = sbus_policy_.gen_p;
            const Eigen::Index row = static_cast<Eigen::Index>(i);
            if(mat.rows() > 0 && row < mat.rows() && gen_id < mat.cols()) return mat(row, gen_id);
            return _grid_target_p(gen_id);
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        real_type _gen_target_p_in_row(size_t, int gen_id) const { return _grid_target_p(gen_id); }

        // This row's own voltage target for that generator, in pu: its own gen_v row where
        // modify_gen_v was given one, the grid's target_vm_pu otherwise. For a PQ machine
        // the solve never reads it (modify_gen_v re-seeds the PV buses only); the PQ -> PV
        // release check does, as "the target it would hold if released" (see
        // GenPvReleaseCheck.hpp) -- so a sweep that moves a pinned machine's target moves
        // what it is checked against.
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        real_type _gen_target_vm_in_row(size_t i, int gen_id) const {
            const auto & mat = sbus_policy_.gen_v;
            const Eigen::Index row = static_cast<Eigen::Index>(i);
            if(mat.rows() > 0 && row < mat.rows() && gen_id < mat.cols()) return mat(row, gen_id);
            return _grid_model.get_generators().get_target_vm_pu(gen_id);
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        real_type _gen_target_vm_in_row(size_t, int gen_id) const {
            return _grid_model.get_generators().get_target_vm_pu(gen_id);
        }

        real_type _grid_target_p(int gen_id) const {
            const Eigen::Ref<const RealVect> tgt = _grid_model.get_gen_target_p();
            return (gen_id >= 0 && gen_id < tgt.size()) ? tgt(gen_id) : 0.;
        }

        // The active power imbalance a DC row leaves for the slack machines to make up
        // (MW), the same `-sum(Pbus)` LSGrid::_fill_bus_mismatch_dc shares out -- read off
        // the injection the row was actually solved with (empty means the DC entry point
        // fell back to the member dc_cache_.inj, see compute_one_powerflow).
        // Summed over the SOLVED buses only: a bus `masked` (stranded by this row's
        // contingency, sorted solver ids, may be nullptr) is out of the DC balance
        // (BaseDCAlgo builds its right-hand side over the live buses only).
        real_type _dc_imbalance_mw(const Eigen::Ref<const CplxVect> & sbus_solver,
                                   const std::vector<int> * masked) const {
            const real_type sn_mva = _grid_model.get_sn_mva();
            const bool has_masked = (masked != nullptr) && !masked->empty();
            real_type sum = 0.;
            if(sbus_solver.size() > 0){
                for(Eigen::Index b = 0; b < sbus_solver.size(); ++b){
                    if(has_masked && std::binary_search(masked->begin(), masked->end(), static_cast<int>(b))) continue;
                    sum += std::real(sbus_solver(b));
                }
            } else {
                for(Eigen::Index b = 0; b < dc_cache_.inj.size(); ++b){
                    if(has_masked && std::binary_search(masked->begin(), masked->end(), static_cast<int>(b))) continue;
                    sum += dc_cache_.inj(b);
                }
            }
            return -sum * sn_mva;
        }

        // This row's masked (stranded) solver buses, or nullptr when it masks none.
        // Only the "handle disconnected grid" mode ever hands _li_masked to the
        // algorithm; without it a contingency that strands a bus makes the row skipped
        // outright, so nothing is masked (see _adjoint_identity_rows, same reasoning).
        const std::vector<int> * _row_masked_ids(size_t i) const {
            if(!_mask_mode()) return nullptr;
            if(i >= _li_masked.size()) return nullptr;
            return _li_masked[i].empty() ? nullptr : &_li_masked[i];
        }

        // the (generator, solver bus) pairs row i's topological action places, restricted
        // to the generators that pin their bus there (a non-regulating one is an
        // injection, out of the reactive check); empty where the row places none
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        std::vector<std::pair<int, int> > _row_gens_placed(size_t i) const {
            std::vector<std::pair<int, int> > res;
            if(i >= sbus_policy_.topo_gens_on.size()) return res;
            const auto & generators = _grid_model.get_generators();
            for(const auto & gen_on : sbus_policy_.topo_gens_on[i]){
                if(!generators.would_be_local_voltage_controller(gen_on.gen_id)) continue;
                res.push_back(std::make_pair(gen_on.gen_id, gen_on.bus_solver));
            }
            return res;
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        std::vector<std::pair<int, int> > _row_gens_placed(size_t) const { return std::vector<std::pair<int, int> >(); }
        // every (generator, solver bus) pair row i's topological action places, whether or
        // not the generator pins its bus there (see _record_row_gen_results)
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        std::vector<std::pair<int, int> > _row_gens_placed_all(size_t i) const {
            std::vector<std::pair<int, int> > res;
            if(i >= sbus_policy_.topo_gens_on.size()) return res;
            for(const auto & gen_on : sbus_policy_.topo_gens_on[i]) res.push_back(std::make_pair(gen_on.gen_id, gen_on.bus_solver));
            return res;
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        std::vector<std::pair<int, int> > _row_gens_placed_all(size_t) const { return std::vector<std::pair<int, int> >(); }

        // ---- row i's topological action, as the slack pre-pass reads it (see
        // _prepare_slack_redistribution; nothing outside ScenarioSweep) ----------------
        // whether the action places that generator on a bus (moved, or reactivated)
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _gen_placed_in_row(size_t i, int gen_id) const {
            if(i >= sbus_policy_.topo_gens_on.size()) return false;
            for(const auto & gen_on : sbus_policy_.topo_gens_on[i]) if(gen_on.gen_id == gen_id) return true;
            return false;
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        bool _gen_placed_in_row(size_t, int) const { return false; }
        // whether the action takes that load / storage unit off the bus it holds in the
        // base grid (disconnected, or moved)
        // (or its contingency trips it: set_contingency_loads, a ContingencyAnalysis load)
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _load_leaves_base_bus(size_t i, int load_id) const {
            if(_load_off_in_row(i, load_id)) return true;
            if(i >= sbus_policy_.topo_loads_off.size()) return false;
            const std::vector<int> & off = sbus_policy_.topo_loads_off[i];
            return std::find(off.begin(), off.end(), load_id) != off.end();
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        bool _load_leaves_base_bus(size_t i, int load_id) const { return _load_off_in_row(i, load_id); }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _storage_leaves_base_bus(size_t i, int storage_id) const {
            if(_is_tripped(InjectionTrip::STORAGE, i, storage_id)) return true;
            if(i >= sbus_policy_.topo_storages_off.size()) return false;
            const std::vector<int> & off = sbus_policy_.topo_storages_off[i];
            return std::find(off.begin(), off.end(), storage_id) != off.end();
        }
        // (ContingencyAnalysis: its contingency trips it)
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        bool _storage_leaves_base_bus(size_t i, int storage_id) const { return _is_tripped(InjectionTrip::STORAGE, i, storage_id); }

        // What the action changes in the active balance, generator convention, as power
        // LOST (what the remaining units make up): for each generator, load or storage
        // unit it places, disconnects or reactivates, what the base balance counted for
        // it minus what the row's main component gets from it. A unit moved inside the
        // main component nets out; one disconnected, or put on a bus the row masks, is
        // lost; one reactivated is a gain. `in_island(bus_solver)`: the row masks that bus.
        template<class InIsland, class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        real_type _row_topo_lost_mw(size_t i, const InIsland & in_island) const {
            real_type lost = 0.;
            const auto & generators = _grid_model.get_generators();
            const std::vector<bool> & gen_status = generators.get_status();
            const GlobalBusIdVect & gen_bus = generators.get_bus_id();
            if(i < sbus_policy_.topo_gens_on.size()){
                for(const auto & gen_on : sbus_policy_.topo_gens_on[i]){
                    const int gen_id = gen_on.gen_id;
                    const real_type p = _gen_target_p_in_row(i, gen_id);
                    const bool base_on = gen_status[gen_id] &&
                                         gen_bus(gen_id).cast_int() != BaseConstants::_deactivated_bus_id;
                    if(base_on) lost += p;
                    if(!in_island(gen_on.bus_solver)) lost -= p;
                }
            }
            // a load / storage unit leaving its base bus was connected in the base grid
            // (see _maybe_resolve_topology): its consumption leaves the balance, and comes
            // back where the row places it in the main component
            if(i < sbus_policy_.topo_loads_off.size()){
                for(int load_id : sbus_policy_.topo_loads_off[i]) lost -= _load_target_p_in_row(i, load_id);
            }
            if(i < sbus_policy_.topo_loads_on.size()){
                for(const auto & load_bus : sbus_policy_.topo_loads_on[i]){
                    if(!in_island(load_bus.second)) lost += _load_target_p_in_row(i, load_bus.first);
                }
            }
            const Eigen::Ref<const RealVect> storage_p = _grid_model.get_storages().get_target_p();
            if(i < sbus_policy_.topo_storages_off.size()){
                for(int storage_id : sbus_policy_.topo_storages_off[i]) lost -= storage_p(storage_id);
            }
            if(i < sbus_policy_.topo_storages_on.size()){
                for(const auto & storage_bus : sbus_policy_.topo_storages_on[i]){
                    if(!in_island(storage_bus.second)) lost += storage_p(storage_bus.first);
                }
            }
            return lost;
        }
        template<class InIsland, class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        real_type _row_topo_lost_mw(size_t, const InIsland &) const { return 0.; }

        // The participating units the action places in the main component, on the bus it
        // gives them (the ones it moves are left out of their base bus by the caller).
        // The list is re-sorted (family, then id) when one is added: each family's
        // per-row list of moved set-points has to come out sorted, see _row_target_p.
        template<class InIsland, class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _append_topo_gen_participants(size_t i, const InIsland & in_island,
                                           std::vector<slack_redistribution::Participant> & units) const {
            if(i >= sbus_policy_.topo_gens_on.size() || sbus_policy_.topo_gens_on[i].empty()) return;
            const size_t before = units.size();
            for(const auto & gen_on : sbus_policy_.topo_gens_on[i]){
                if(in_island(gen_on.bus_solver)) continue;
                slack_redistribution::append_participant(
                    _grid_model.get_generators(), slack_redistribution::UnitKind::GENERATOR, gen_on.gen_id,
                    gen_on.bus_me, _gen_target_p_in_row(i, gen_on.gen_id), units);
            }
            if(units.size() != before) _sort_participants(units);
        }
        template<class InIsland, class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _append_topo_gen_participants(size_t, const InIsland &, std::vector<slack_redistribution::Participant> &) const {}
        template<class InIsland, class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _append_topo_storage_participants(size_t i, const InIsland & in_island,
                                               std::vector<slack_redistribution::Participant> & units) const {
            if(i >= sbus_policy_.topo_storages_on.size() || sbus_policy_.topo_storages_on[i].empty()) return;
            const auto & storages = _grid_model.get_storages();
            const auto solver_to_me = active_layout().id_solver_to_me.as_eigen();
            const size_t before = units.size();
            for(const auto & storage_bus : sbus_policy_.topo_storages_on[i]){
                if(in_island(storage_bus.second)) continue;
                slack_redistribution::append_participant(
                    storages, slack_redistribution::UnitKind::STORAGE, storage_bus.first,
                    solver_to_me[storage_bus.second], -storages.get_target_p()(storage_bus.first), units);
            }
            if(units.size() != before) _sort_participants(units);
        }
        template<class InIsland, class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _append_topo_storage_participants(size_t, const InIsland &, std::vector<slack_redistribution::Participant> &) const {}
        template<class InIsland, class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _append_topo_load_participants(size_t i, const InIsland & in_island,
                                            std::vector<slack_redistribution::Participant> & units) const {
            if(i >= sbus_policy_.topo_loads_on.size() || sbus_policy_.topo_loads_on[i].empty()) return;
            const auto solver_to_me = active_layout().id_solver_to_me.as_eigen();
            const size_t before = units.size();
            for(const auto & load_bus : sbus_policy_.topo_loads_on[i]){
                if(in_island(load_bus.second)) continue;
                slack_redistribution::append_participant(
                    _grid_model.get_loads(), slack_redistribution::UnitKind::LOAD, load_bus.first,
                    solver_to_me[load_bus.second], -_load_target_p_in_row(i, load_bus.first), units);
            }
            if(units.size() != before) _sort_participants(units);
        }
        template<class InIsland, class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _append_topo_load_participants(size_t, const InIsland &, std::vector<slack_redistribution::Participant> &) const {}
        // The pre-pass's participants of row i with the weights the row gives some units
        // (ScenarioSweep set_gen_slack_weights / set_storage_slack_weights), as the grid
        // would list them holding those weights: a positive weight makes the unit a slack
        // unit with it (it can join, with that weight), 0 takes it out. A unit only the row's
        // weight brings in is added where the grid would list it: connected, on its bus, on
        // a bus `keep_bus` keeps, not disconnected by the row (one the row's action places
        // with a positive weight is refused, see _check_slack_weight_rows).
        template<class KeepBus>
        void _apply_row_slack_weights(size_t i, const KeepBus & keep_bus,
                                      std::vector<slack_redistribution::Participant> & units) const {
            using slack_redistribution::UnitKind;
            const SlackWeightOverride gen_w = _gen_slack_weights_.row(i);
            const SlackWeightOverride storage_w = _storage_slack_weights_.row(i);
            if(gen_w.row == nullptr && storage_w.row == nullptr) return;
            const auto over_of = [&](UnitKind kind) -> const SlackWeightOverride & {
                return kind == UnitKind::GENERATOR ? gen_w : storage_w;
            };
            // the units already listed: re-weighted, or dropped
            std::vector<char> listed_gen(static_cast<size_t>(_grid_model.get_generators().nb()), 0);
            std::vector<char> listed_storage(static_cast<size_t>(_grid_model.get_storages().nb()), 0);
            std::vector<slack_redistribution::Participant> kept;
            kept.reserve(units.size());
            for(slack_redistribution::Participant & unit : units){
                // a row gives weights of its own to generators and storage units only
                if(unit.kind != UnitKind::GENERATOR && unit.kind != UnitKind::STORAGE){
                    kept.push_back(unit);
                    continue;
                }
                (unit.kind == UnitKind::GENERATOR ? listed_gen : listed_storage)[static_cast<size_t>(unit.el_id)] = 1;
                const SlackWeightOverride & over = over_of(unit.kind);
                if(over.has(unit.el_id)){
                    const real_type w = over.of(unit.el_id);
                    if(!(w >= BaseConstants::_tol_equal_float)) continue;
                    unit.weight = w;
                    unit.in_slack = true;
                }
                kept.push_back(unit);
            }
            // the units only the row's weight brings in
            bool added = false;
            const auto add_family = [&](const auto & container, UnitKind kind, const SlackWeightTable & table,
                                        const std::vector<char> & listed, real_type target_sign,
                                        const auto & is_off, const auto & injection_of){
                const SlackWeightOverride & over = over_of(kind);
                if(over.row == nullptr) return;
                const std::vector<bool> & status = container.get_status();
                const GlobalBusIdVect & buses = container.get_bus_id();
                for(int el_id : table.ids){
                    if(listed[static_cast<size_t>(el_id)] || !over.has(el_id)) continue;
                    const real_type w = over.of(el_id);
                    if(!(w >= BaseConstants::_tol_equal_float)) continue;
                    if(!status[static_cast<size_t>(el_id)] || is_off(el_id)) continue;
                    const int bus_me = buses(el_id).cast_int();
                    if(bus_me == BaseConstants::_deactivated_bus_id || !keep_bus(bus_me)) continue;
                    slack_redistribution::Participant unit;
                    unit.kind = kind;
                    unit.el_id = el_id;
                    unit.bus = bus_me;
                    unit.injection_mw = target_sign * injection_of(el_id);
                    unit.weight = w;
                    unit.min_p_mw = container.get_min_p(el_id);
                    unit.max_p_mw = container.get_max_p(el_id);
                    unit.in_slack = true;
                    kept.push_back(unit);
                    added = true;
                }
            };
            const auto & storages = _grid_model.get_storages();
            add_family(_grid_model.get_generators(), UnitKind::GENERATOR, _gen_slack_weights_, listed_gen, 1.,
                       [this, i](int gen_id){ return this->_gen_off_in_row(i, gen_id) || this->_gen_placed_in_row(i, gen_id); },
                       [this, i](int gen_id){ return this->_gen_target_p_in_row(i, gen_id); });
            add_family(storages, UnitKind::STORAGE, _storage_slack_weights_, listed_storage, -1.,
                       [this, i](int storage_id){ return this->_storage_leaves_base_bus(i, storage_id) ||
                                                         this->_storage_placed_in_row(i, storage_id); },
                       [&storages](int storage_id){ return storages.get_target_p()(storage_id); });
            units.swap(kept);
            if(added) _sort_participants(units);
        }

        static void _sort_participants(std::vector<slack_redistribution::Participant> & units){
            std::stable_sort(units.begin(), units.end(),
                             [](const slack_redistribution::Participant & a, const slack_redistribution::Participant & b){
                                 if(a.kind != b.kind) return a.kind < b.kind;
                                 return a.el_id < b.el_id; });
        }


        // MUST be called while the row's own state is still installed on the algorithm
        // -- its Ybus edits, its masked buses, its PV pinning -- for the same reason
        // _maybe_store_jacobian must: what is read here (the per-bus mismatch, the
        // controllers' reactive output, the bus angles) belongs to the system THIS row
        // solved, and the `algo` handed in is the one that solved it (the member one, or
        // this thread's). `V_solver` is this row's converged complex voltage: a
        // voltage-mode SVC's capability is a susceptance range, so what it is worth in MVAr
        // depends on it.
        // MUST be called while the row's own state is still installed on the algorithm,
        // like _record_row_physical: the mismatch, the slack the solve absorbed and the
        // controllers' reactive output are the ones of the system THIS row solved. `Ybus`
        // is the row's matrix (its branch edits in place), read only when the algorithm
        // leaves no mismatch behind.
        void _record_row_gen_results(size_t i, AlgorithmSelector & algo,
                                     const Eigen::SparseMatrix<cplx_type> & Ybus,
                                     const Eigen::Ref<const CplxVect> & V_solver,
                                     const Eigen::Ref<const RealVect> & slack_weights,
                                     const Eigen::Ref<const CplxVect> & sbus_solver){
            if(!_compute_gen_results_) return;
            if(static_cast<Eigen::Index>(i) >= _gen_results_.rows()) return;
            const real_type sn_mva = _grid_model.get_sn_mva();
            const bool ac = algo.ac_solver_used();
            const std::vector<int> * masked = _row_masked_ids(i);
            const auto & generators = _grid_model.get_generators();
            const int nb_gen = static_cast<int>(generators.nb());
            const int nb_storage = static_cast<int>(_grid_model.get_storages().nb());
            const SolverBusIdVect & me_to_solver = active_layout().id_me_to_solver;

            // the generators this row has out -- its contingency, and the ones standing on
            // a bus it strands -- and the units its slack pre-pass took out of the slack
            std::vector<bool> gen_off(static_cast<std::size_t>(nb_gen), false);
            std::vector<bool> no_share(static_cast<std::size_t>(nb_gen), false);
            RealVect target_p(nb_gen);
            const GlobalBusIdVect & gen_buses = generators.get_bus_id();
            for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
                bool off = _gen_off_in_row(i, gen_id);
                if(!off && masked != nullptr){
                    const int bus_me = gen_buses(gen_id).cast_int();
                    const int bus_solver = bus_me == BaseConstants::_deactivated_bus_id ?
                                           BaseConstants::_deactivated_bus_id : me_to_solver[bus_me].cast_int();
                    off = bus_solver != BaseConstants::_deactivated_bus_id &&
                          std::binary_search(masked->begin(), masked->end(), bus_solver);
                }
                gen_off[gen_id] = off;
                no_share[gen_id] = _row_takes_no_share(i, ViolationElementType::GENERATOR, gen_id);
                target_p(gen_id) = _row_target_p(i, ViolationElementType::GENERATOR, gen_id);
            }
            // the generators this row's action places (moved, or reactivated): off their
            // base bus, which is what gen_off said of a moved one, but on the row's --
            // unless that bus is one the row masks
            const std::vector<std::pair<int, int> > gen_placed = _row_gens_placed_all(i);
            const GlobalBusIdVect & solver_to_me = active_layout().id_solver_to_me;
            std::vector<std::pair<int, int> > gen_placed_me;
            gen_placed_me.reserve(gen_placed.size());
            for(const auto & gen_bus : gen_placed){
                const bool in_island = gen_bus.second < 0 ||
                                       (masked != nullptr && std::binary_search(masked->begin(), masked->end(), gen_bus.second));
                gen_off[gen_bus.first] = in_island;
                if(!in_island) gen_placed_me.push_back({gen_bus.first, solver_to_me[static_cast<size_t>(gen_bus.second)].cast_int()});
            }
            std::vector<bool> storage_no_share;
            for(int storage_id = 0; storage_id < nb_storage; ++storage_id){
                if(!_row_takes_no_share(i, ViolationElementType::STORAGE, storage_id) &&
                   !_storage_leaves_base_bus(i, storage_id)) continue;
                if(storage_no_share.empty()) storage_no_share.assign(static_cast<std::size_t>(nb_storage), false);
                storage_no_share[storage_id] = true;
            }

            // what each bus produced beyond its setpoints: the same two sources
            // LSGrid::_fill_bus_mismatch_ac / _dc read, for this row
            RealVect active_mismatch, reactive_mismatch, ctrl_q;
            IntVect ctrl_kind, ctrl_elem;
            if(ac){
                if(algo.fills_bus_mismatch()){
                    const Eigen::Ref<const CplxVect> mis = algo.get_bus_mismatch();
                    const real_type slack_absorbed = algo.get_slack_absorbed();
                    reactive_mismatch = mis.imag() * sn_mva;
                    active_mismatch = (mis.real().array() - slack_absorbed * slack_weights.array()) * sn_mva;
                } else {
                    const CplxVect ybus_v = Ybus * V_solver;
                    const CplxVect & sb = sbus_solver.size() > 0 ? CplxVect(sbus_solver) : CplxVect(ac_cache_.inj);
                    const CplxVect mismatch = V_solver.array() * ybus_v.array().conjugate() - sb.array();
                    active_mismatch = mismatch.real() * sn_mva;
                    reactive_mismatch = mismatch.imag() * sn_mva;
                }
                ctrl_q = algo.get_controller_q();
                ctrl_kind = algo.get_controller_kind();
                ctrl_elem = algo.get_controller_elem_id();
            } else {
                const Eigen::Index nb_bus = slack_weights.size();
                active_mismatch = RealVect::Zero(nb_bus);
                const real_type imbalance = _dc_imbalance_mw(sbus_solver, masked);
                for(Eigen::Index k = 0; k < nb_bus; ++k){
                    if(slack_weights(k) <= BaseConstants::my_zero_) continue;
                    active_mismatch(k) = slack_weights(k) * imbalance;
                }
            }

            // the targets this row's loops moved: a unit's reactive limits and a non-regulating
            // unit's target Q follow them, as LSGrid::compute_results reads them after a solve
            OuterEndState outer_end_state;
            if(ac && algo.supports_outer_loops()) algo.get_outer_end_state(outer_end_state);
            const std::vector<real_type> & outer_gen_target_p = outer_end_state.gen_target_p;

            // the weights the row gives some units (set_gen_slack_weights): a bus' share is
            // split with them
            const SlackWeightOverride gen_w = _gen_slack_weights_.row(i);
            const SlackWeightOverride storage_w = _storage_slack_weights_.row(i);
            // the loads and static generators the row takes out of its slack: not in the per-bus
            // totals a generator's share is split with, as they are not in the row's weights
            std::vector<bool> load_off, sgen_off;
            _row_slack_loads_sgens_off(i, load_off, sgen_off);
            // who takes no part in a bus' reactive power: the units whose control the row suspends, and
            // the storage units and stations it takes out
            std::vector<std::pair<TerminalKind, int> > no_q_share;
            if(_row_suspended(i) != nullptr) no_q_share = *_row_suspended(i);
            for(int storage_id = 0; storage_id < nb_storage; ++storage_id){
                if(_storage_leaves_base_bus(i, storage_id)) no_q_share.push_back(std::make_pair(TerminalKind::STORAGE, storage_id));
            }
            for(int hvdc_id : _row_tripped(InjectionTrip::HVDC, i)){
                no_q_share.push_back(std::make_pair(TerminalKind::HVDC_SIDE_1, hvdc_id));
                no_q_share.push_back(std::make_pair(TerminalKind::HVDC_SIDE_2, hvdc_id));
            }
            std::sort(no_q_share.begin(), no_q_share.end());
            RealVect p_mw, q_mvar;
            _grid_model.generator_results(ac, target_p, gen_off, no_share, storage_no_share, me_to_solver,
                                          active_mismatch, reactive_mismatch, ctrl_q, ctrl_kind, ctrl_elem,
                                          p_mw, q_mvar, gen_placed_me, outer_gen_target_p,
                                          gen_w.row != nullptr ? &gen_w : nullptr,
                                          storage_w.row != nullptr ? &storage_w : nullptr,
                                          load_off.empty() ? nullptr : &load_off,
                                          sgen_off.empty() ? nullptr : &sgen_off,
                                          no_q_share.empty() ? nullptr : &no_q_share);
            // the ones a row with a voltage control of its own moves: an unknown of its solve
            const MovedControls * moved = _moved_controls(i);
            for(int c = 0; moved != nullptr && c < static_cast<int>(ctrl_q.size()); ++c){
                if(ctrl_kind(c) == VoltageControlSolverData::GEN && moved->row.reg_bus(c) >= 0) q_mvar(ctrl_elem(c)) = ctrl_q(c) * sn_mva;
            }
            for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
                _gen_results_(static_cast<Eigen::Index>(i), 2 * gen_id) = p_mw(gen_id);
                _gen_results_(static_cast<Eigen::Index>(i), 2 * gen_id + 1) = q_mvar(gen_id);
            }
        }

        // the transformer blocks an outer loop's detection reads for row i (see
        // OuterRowView::moved_trafo_blocks), null where it reads the container's: the taps
        // the row's loops left elsewhere (_record_row_trafo_blocks), else the stamped block
        // of a transformer the row gives parameters of its own, built into `scratch`
        const std::vector<std::pair<int, std::array<cplx_type, 4> > > * _row_detect_trafo_blocks(
            size_t i, std::vector<std::pair<int, std::array<cplx_type, 4> > > & scratch) const {
            const auto * moved = (i < _row_trafo_blocks_.size() && !_row_trafo_blocks_[i].empty()) ? &_row_trafo_blocks_[i] : nullptr;
            const std::vector<BranchRowModel> * models = _row_models(i);
            if(models == nullptr) return moved;
            const int nb_lines = static_cast<int>(n_line_);
            const TrafoContainer & trafos = _grid_model.get_trafos_as_data();
            scratch.clear();
            if(moved != nullptr) scratch = *moved;
            const auto moved_has = [moved](int t){
                return moved != nullptr && std::binary_search(moved->begin(), moved->end(), std::make_pair(t, std::array<cplx_type, 4>()),
                    [](const std::pair<int, std::array<cplx_type, 4> > & a, const std::pair<int, std::array<cplx_type, 4> > & b){ return a.first < b.first; });
            };
            for(const BranchRowModel & m : *models){
                if(m.branch_id < nb_lines) continue;
                const int t = m.branch_id - nb_lines;
                if(moved_has(t)) continue;
                // the row's placement of it (a topological action) closes both ends
                bool on = trafos.get_status_global()[static_cast<size_t>(t)];
                bool s1 = trafos.get_status_side_1()[static_cast<size_t>(t)];
                bool s2 = trafos.get_status_side_2()[static_cast<size_t>(t)];
                if(i < _row_branch_overrides_.size()){
                    for(const BranchBusOverride & ov : _row_branch_overrides_[i]){
                        if(ov.branch_id == m.branch_id){ on = ov.connected; s1 = s2 = true; }
                    }
                }
                scratch.emplace_back(t, BranchContainer::kron_block(m.model.yac, on, s1, s2));
            }
            std::sort(scratch.begin(), scratch.end(),
                      [](const std::pair<int, std::array<cplx_type, 4> > & a, const std::pair<int, std::array<cplx_type, 4> > & b){ return a.first < b.first; });
            return &scratch;
        }

        // Row i's active power balancing and mismatch, by the rule a single solve is judged by
        // (LSGrid::active_power_balance), read off the system the row has just solved: `sw` its
        // weights, `no_unit` whether they are the fallback on the reference (no unit takes a
        // share: whatever the reference took is the mismatch), `sb` its injection, `masked` the
        // buses it strands. Above the threshold, the row is ActivePowerUnbalanced: its error,
        // and a GRID entry first in each of its violation lists.
        void _record_row_balance(size_t i, const AlgorithmSelector & algo,
                                 const Eigen::SparseMatrix<cplx_type> & Ybus,
                                 const Eigen::Ref<const CplxVect> & V_solver,
                                 const RealVect & sw, bool no_unit,
                                 const Eigen::Ref<const CplxVect> & sbus_solver,
                                 const std::vector<int> * masked){
            if(i >= _row_active_power_mismatch_.size()) return;
            const SolverBusLayout & layout = active_layout();
            const bool ac = algo.ac_solver_used();
            const real_type sn_mva = _grid_model.get_sn_mva();
            const Eigen::Index nb_bus = static_cast<Eigen::Index>(layout.id_solver_to_me.size());
            // what the elements of each bus produced on top of their targets (see
            // LSGrid::_fill_bus_mismatch_ac / _fill_bus_mismatch_dc)
            RealVect active_mismatch;
            if(ac){
                if(algo.fills_bus_mismatch()){
                    active_mismatch = (algo.get_bus_mismatch().real().array() -
                                       algo.get_slack_absorbed() * sw.array()) * sn_mva;
                } else {
                    const CplxVect & sb = sbus_solver.size() > 0 ? CplxVect(sbus_solver) : CplxVect(ac_cache_.inj);
                    const CplxVect ybus_v = Ybus * V_solver;
                    active_mismatch = (V_solver.array() * ybus_v.array().conjugate() - sb.array()).real() * sn_mva;
                }
            } else {
                active_mismatch = sw * _dc_imbalance_mw(sbus_solver, masked);
            }
            std::vector<bool> sharing = LSGrid::slack_sharing_buses(layout, algo, ac, sw);
            if(masked != nullptr){
                for(int b : *masked) if(b >= 0 && b < nb_bus) sharing[static_cast<std::size_t>(b)] = false;
            }
            // the units that take a share in this row: none when its weights are the fallback
            const RealVect unit_weight = no_unit ? RealVect::Zero(nb_bus) : RealVect(sw);
            OuterEndState end_state;
            real_type moved_mw = 0.;
            const bool outer = ac && algo.supports_outer_loops();
            if(outer){
                algo.get_outer_end_state(end_state);
                // what the DistributedSlack loop moved the targets by, from where the row put
                // them (its own, or the pre-pass's)
                for(std::size_t k = 0; k < end_state.gen_target_p.size(); ++k){
                    const real_type t = end_state.gen_target_p[k];
                    if(std::isfinite(t)) moved_mw += t - _row_prepass_target_p(i, ViolationElementType::GENERATOR, static_cast<int>(k));
                }
                for(const slack_redistribution::UnitKind kind : slack_redistribution::all_unit_kinds){
                    if(kind == slack_redistribution::UnitKind::GENERATOR) continue;  // above
                    const std::vector<real_type> & targets = end_state.unit_target_p(kind);
                    const real_type sign = slack_redistribution::injection_sign(kind);
                    for(std::size_t k = 0; k < targets.size(); ++k){
                        const real_type t = targets[k];  // the family's own convention
                        if(std::isfinite(t)) moved_mw += sign * t - _row_prepass_injection_mw(i, kind, static_cast<int>(k));
                    }
                }
            }
            const real_type threshold = _grid_model.get_max_active_power_mismatch_mw();
            const LSGrid::ActivePowerBalance balance = LSGrid::active_power_balance(
                active_mismatch, sharing, unit_weight, outer ? &end_state : nullptr, moved_mw, threshold);
            _row_active_power_balancing_[i] = balance.balancing;
            _row_active_power_mismatch_[i] = balance.mismatch;
            if(!balance.unbalanced) return;
            _row_errors_[i] = ErrorType::ActivePowerUnbalanced;
            const LimitViolation entry = active_power_unbalanced_violation(balance.mismatch, threshold);
            if(_compute_limit_violations_ && i < _violations.size()) _violations[i].push_back(entry);
            if(_compute_physical_violations_ && i < _physical_violations_.size()) _physical_violations_[i].push_back(entry);
        }

        void _record_row_physical(size_t i, AlgorithmSelector & algo,
                                  const Eigen::Ref<const CplxVect> & V_solver,
                                  const Eigen::Ref<const RealVect> & slack_weights,
                                  const Eigen::Ref<const CplxVect> & sbus_solver){
            if(!_compute_physical_violations_) return;
            if(i >= _physical_violations_.size()) return;
            const std::vector<int> * masked = _row_masked_ids(i);
            // the outer loops' own triggers, on the row as it is: its own machines, targets,
            // branches and stranded buses (see OuterRowView)
            OuterRowView row;
            _fill_outer_row_view(i, masked, row);
            _take_moved_targets(algo, row);
            // the taps this row's outer loops left its transformers at (_record_row_trafo_blocks),
            // and the transformers it gives parameters of its own
            std::vector<std::pair<int, std::array<cplx_type, 4> > > row_trafo_blocks;
            row.moved_trafo_blocks = _row_detect_trafo_blocks(i, row_trafo_blocks);
            // a row with a voltage control of its own is checked with it
            const MovedControls * moved = _moved_controls(i);
            SolverBusLayout row_layout;
            if(moved != nullptr){
                row_layout = active_layout();
                row_layout.voltage_control = moved->plan;
                row.layout = &row_layout;
            }
            _record_outer_detect(algo, V_solver, row, _physical_violations_[i]);
            if(_gen_pv_release_check_on_ && !_gen_pv_release_plan_.empty()){
                // the row's converged voltage, against the target this row gives the machine
                gen_pv_release_check::check_gen_pv_release_violations(
                    _gen_pv_release_plan_, V_solver, _physical_tol_vm_pu_, masked,
                    [this, i](int gen_id){ return this->_gen_target_vm_in_row(i, gen_id); },
                    [this, i](int gen_id){ return this->_gen_off_in_row(i, gen_id); },
                    [this, i](const gen_pv_release_check::GenPvReleaseEntry & entry){ return this->_regulated_bus_in_row(i, entry); },
                    _physical_violations_[i]);
            }
            if(!_gen_p_plan_.empty()){
                // the weights are THIS row's (a generator contingency re-derives them),
                // and so is the slack the solve absorbed -- both belong to the system the
                // algorithm handed in has just solved, which is why this runs here and not
                // after the row's state is put back
                gen_p_check::SlackShareInputs slack(algo.get_bus_mismatch(), slack_weights,
                                                    _grid_model.get_sn_mva(),
                                                    algo.ac_solver_used());
                if(slack.ac) slack.slack_absorbed = algo.get_slack_absorbed();
                else slack.dc_imbalance_mw = _dc_imbalance_mw(sbus_solver, masked);
                // the targets are this row's own -- the redistributed ones where the
                // slack pre-pass moved them -- and a unit that pre-pass saturated took
                // no share of what the solve had left to distribute
                gen_p_check::check_gen_p_violations(
                    _gen_p_plan_, slack, _physical_tol_mva_, masked,
                    [this, i](ViolationElementType el_type, int el_id){ return this->_row_target_p(i, el_type, el_id); },
                    [this, i](ViolationElementType el_type, int el_id){
                        return (el_type == ViolationElementType::GENERATOR) ? this->_gen_off_in_row(i, el_id)
                                                                            : this->_storage_leaves_base_bus(i, el_id); },
                    [this, i](ViolationElementType el_type, int el_id){ return this->_row_takes_no_share(i, el_type, el_id); },
                    [this, i](ViolationElementType el_type, int el_id, real_type own){
                        return (el_type == ViolationElementType::GENERATOR) ? this->_gen_slack_weights_.weight(i, el_id, own)
                                                                            : this->_storage_slack_weights_.weight(i, el_id, own); },
                    _physical_violations_[i]);
            }
        }

        // the violations of row i, solved and not converged: why, as the algorithm said
        // (_row_errors_, recorded with the row's solve), and for an unrealistic state the
        // buses the outer loops rejected (see append_solver_failure_violations)
        void _append_row_failure(size_t i, std::vector<LimitViolation> & out) const {
            const ErrorType error = i < _row_errors_.size() ? _row_errors_[i] : ErrorType::NoError;
            const std::vector<UnrealisticVoltage> * unrealistic =
                i < _outer_results_.size() ? &_outer_results_[i].unrealistic_voltages : nullptr;
            batch_sweep_detail::append_solver_failure_violations(
                error, unrealistic, _grid_model.get_bus_vn_kv(), _grid_model.get_substations(), out);
        }

        void _store_row_status(size_t i, bool conv, bool invertible, const CplxVect & V_solver){
            _converged_mask_[i] = conv ? 1 : 0;
            if(!_compute_limit_violations_) return;
            _converged[i] = conv ? 1 : 0;
            if(!conv){
                if(!_row_is_batch_unsupported(i) && invertible){
                    // the solver ran: say why it failed
                    _append_row_failure(i, _violations[i]);
                } else {
                    _violations[i].push_back(LimitViolation{
                        ViolationElementType::GRID, -1, 0,
                        _row_is_batch_unsupported(i) ? LimitViolationType::BATCH_UNSUPPORTED : LimitViolationType::NOT_SIMULATED,
                        std::numeric_limits<real_type>::quiet_NaN(),
                        std::numeric_limits<real_type>::quiet_NaN()});
                }
            } else {
                _record_row_violations_dispatch(i, V_solver, nullptr);
            }
        }

        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _refresh_defaults_vect_cache(){
            // read by the limit checks, and by the outer loops' view of each row
            _li_defaults_vect_cache_ = (_compute_limit_violations_ || _compute_physical_violations_ || _algo.supports_outer_loops())
                                       ? _branches_out_vect() : std::vector<std::vector<int> >();
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && !S::supports_vary), int>::type = 0>
        void _refresh_defaults_vect_cache(){}

        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _record_n_case_violations(const CplxVect & V_n){
            if(!_compute_limit_violations_) return;
            _converged_n_ = true;
            const std::vector<int> no_skip;
            // the buses the "n" solve masks (the union layout's extra busbars, which no
            // element of the base grid stands on) read their seed, not a solved voltage:
            // skipped, as in a row that does not use them
            const std::vector<int> * masked = _base_masked_.empty() ? nullptr : &_base_masked_;
            batch_sweep_detail::check_bus_voltage_violations(V_n, active_layout().id_me_to_solver, _grid_model.get_bus_vmin_kv(), _grid_model.get_bus_vmax_kv(),
                                         _grid_model.get_bus_vn_kv(), _grid_model.get_substations(),
                                         _violation_threshold_, _violation_rel_tol_, masked, _violations_n_);
            batch_sweep_detail::check_current_violations(_grid_model.get_powerlines_as_data(), ViolationElementType::LINE,
                                     V_n, active_layout().id_me_to_solver, _grid_model.get_bus_vn_kv(), _algo.ac_solver_used(), _grid_model.get_sn_mva(),
                                     _grid_model.get_powerlines_as_data().get_limit_a1_ka(),
                                     _grid_model.get_powerlines_as_data().get_limit_a2_ka(),
                                     _violation_threshold_, _violation_rel_tol_, no_skip, _violations_n_);
            batch_sweep_detail::check_current_violations(_grid_model.get_trafos_as_data(), ViolationElementType::TRAFO,
                                     V_n, active_layout().id_me_to_solver, _grid_model.get_bus_vn_kv(), _algo.ac_solver_used(), _grid_model.get_sn_mva(),
                                     _grid_model.get_trafos_as_data().get_limit_a1_ka(),
                                     _grid_model.get_trafos_as_data().get_limit_a2_ka(),
                                     _violation_threshold_, _violation_rel_tol_, no_skip, _violations_n_,
                                     // at the taps the "n" solve's outer loops left its transformers at
                                     nullptr, 0, _base_trafo_blocks_.empty() ? nullptr : &_base_trafo_blocks_);
            _index_n_case_violations();
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _record_n_case_violations(const CplxVect &){}

        // Once per compute(), before anything is solved: the one capability check (made
        // here, once, rather than discovered row by row) and this call's result buffers.
        // Sized even though the plans are not built yet, so that a batch whose base case
        // diverges answers get_physical_violations() with one empty entry per row rather
        // than with an empty list.
        void _prepare_physical_check(size_t nb_steps, bool ac_solver_used){
            _gen_pv_release_plan_.clear();
            _gen_p_plan_.clear();
            _physical_violations_.clear();
            _gen_pv_release_check_on_ = false;
            if(!_compute_physical_violations_) return;
            // the reactive half needs a per-bus mismatch; the hvdc half needs only the bus
            // angles, which every algorithm solves (see the flag's own doc)
            if(ac_solver_used){
                if(!_algo.fills_bus_mismatch()){
                    std::ostringstream exc_;
                    exc_ << algo_name() << "::compute: `compute_physical_violations` needs an "
                            "algorithm that publishes its per-bus mismatch -- that mismatch IS "
                            "the reactive power the machines pinning each bus had to produce. "
                            "Every built-in AC algorithm does; the active one ("
                         << _algo.get_name() << ") does not, so it is a plugin solver that has "
                            "not opted in (see BaseAlgo::fills_bus_mismatch). Pick a built-in AC "
                            "algorithm (change_algorithm), or turn "
                            "`compute_physical_violations` off.";
                    throw std::runtime_error(exc_.str());
                }
                // the reactive and voltage checks (the loops' and the release one) read the
                // mismatch and compare voltage magnitudes: AC only
                _gen_pv_release_check_on_ = true;
            }
            _physical_violations_.assign(nb_steps, std::vector<LimitViolation>());
        }

        // ... and the routing itself, once the labelling and the control plan this batch
        // solves against are settled (`active_layout()`, which the L1 / L2 preparation
        // above has built or kept). A plan means nothing against another labelling, so it
        // is never carried across a compute().
        void _build_physical_plans(){
            if(!_compute_physical_violations_) return;
            if(_gen_pv_release_check_on_){
                // which limit a flagged machine sits at is decided here, once: no batch axis
                // varies a reactive setpoint
                gen_pv_release_check::build_gen_pv_release_plan(
                    _grid_model, active_layout().id_me_to_solver, _gen_pv_release_plan_);
            }
            gen_p_check::build_gen_p_plan(_grid_model, active_layout().id_me_to_solver, _gen_p_plan_,
                                          _gen_slack_weights_.empty() ? nullptr : &_gen_slack_weights_.col_of_el,
                                          _storage_slack_weights_.empty() ? nullptr : &_storage_slack_weights_.col_of_el);
            _outer_detect_loops_ = detection_loops(_grid_model.get_outer_loops());
        }

        // the targets the solve's own loops moved (DistributedSlack), laid over the row's: a
        // unit's reactive limits follow its target P, and the solve held it within the ones
        // at that P (see LSGrid::get_physical_violations)
        static void _take_moved_targets(const AlgorithmSelector & algo, OuterRowView & row){
            if(!algo.supports_outer_loops()) return;
            OuterEndState end_state;
            algo.get_outer_end_state(end_state);
            row.take_moved_targets(end_state.gen_target_p, end_state.storage_target_p,
                                   end_state.load_target_p, end_state.sgen_target_p);
        }

        // the outputs of the algorithm's controllers, in the order of another plan
        static RealVect _in_plan_order(const AlgorithmSelector & algo, const RealVect & ctrl_q, const VoltageControlSolverData & plan){
            const IntVect kind = algo.get_controller_kind(), elem = algo.get_controller_elem_id();
            std::map<std::pair<int, int>, real_type> q_of;
            for(Eigen::Index c = 0; c < ctrl_q.size(); ++c) q_of[std::make_pair(kind(c), elem(c))] = ctrl_q(c);
            RealVect res = RealVect::Zero(plan.n_controllers());
            for(int c = 0; c < plan.n_controllers(); ++c) res(c) = q_of[std::make_pair(plan.kind(c), plan.elem_id(c))];
            return res;
        }

        // The grid's outer loops' own triggers (detection mode, see outer_detect), on the row
        // `row` describes, as LSGrid::get_physical_violations reads them on a grid (a bus out
        // of its reactive range, a remote controller at an unrealistic voltage, the hvdc droop
        // limits, the slack left on a single slack bus, the standby SVCs' thresholds -- the
        // voltage checks only with an algorithm that can feed the reactive ones).
        void _record_outer_detect(const AlgorithmSelector & algo,
                                  const Eigen::Ref<const CplxVect> & V_solver,
                                  const OuterRowView & row,
                                  std::vector<LimitViolation> & out){
            if(_outer_detect_loops_.empty()) return;
            const SolverBusLayout & layout = active_layout();
            const bool ac = algo.ac_solver_used();
            const CplxVect V(V_solver);
            const RealVect Va = algo.get_Va();
            const CplxVect mismatch = ac ? CplxVect(algo.get_bus_mismatch()) : CplxVect();
            RealVect ctrl_q = ac ? algo.get_controller_q() : RealVect();
            if(row.layout != nullptr && row.layout != &layout) ctrl_q = _in_plan_order(algo, ctrl_q, row.layout->voltage_control.controllers());
            OuterContext ctx;
            ctx.grid = &_grid_model;
            ctx.V = &V;
            ctx.Va = &Va;
            ctx.bus_mismatch = ac ? &mismatch : nullptr;
            ctx.controller_q = &ctrl_q;
            // the one bus the row's solve left the balancing on, by the rule a single solve
            // reads it with (LSGrid::get_physical_violations): the slack ids hold the reference
            // and the bus of every unit that can join, so their count says nothing
            ctx.slack_bus = LSGrid::unique_sharing_bus(LSGrid::slack_sharing_buses(layout, algo, ac));
            ctx.slack_absorbed = ac ? algo.get_slack_absorbed() : 0.;
            ctx.tol_mw = _physical_tol_mva_;
            ctx.tol_vm_pu = _physical_tol_vm_pu_;
            ctx.vm_checks = ac && _gen_pv_release_check_on_;
            ctx.ac = ac;
            ctx.row = &row;
            outer_detect(_outer_detect_loops_, ctx, out);
        }

        // The base ("n") case's own report, read off the solve _finish_preprocessing just
        // ran on the member algorithm. Only called when that solve actually ran: a
        // compute() that REUSED the base case leaves the member algorithm holding the state
        // of the last row of the PREVIOUS call, and the report already stored (of the same
        // base case, under the same settings -- both setters drop it) is the right one to
        // keep.
        void _record_n_case_physical(){
            if(!_compute_physical_violations_) return;
            _physical_violations_n_.clear();
            // the base case is the grid's own: its targets, no contingency
            OuterRowView n_view = _base_row_view_;
            _take_moved_targets(_algo, n_view);
            if(!_base_trafo_blocks_.empty()) n_view.moved_trafo_blocks = &_base_trafo_blocks_;
            _record_outer_detect(_algo, _algo.get_V(), n_view, _physical_violations_n_);
            if(_gen_pv_release_check_on_ && !_gen_pv_release_plan_.empty()){
                gen_pv_release_check::check_gen_pv_release_violations(
                    _gen_pv_release_plan_, _algo.get_V(), _physical_tol_vm_pu_, nullptr,
                    [this](int gen_id){ return this->_grid_model.get_generators().get_target_vm_pu(gen_id); },
                    [](int){ return false; },
                    [](const gen_pv_release_check::GenPvReleaseEntry & entry){ return entry.reg_bus_solver; },
                    _physical_violations_n_);
            }
            if(!_gen_p_plan_.empty()){
                // the base case is the grid's own: its targets, its weights, no
                // contingency -- and, in DC, the injection _solve_n_case handed the solver
                const bool ac = _algo.ac_solver_used();
                gen_p_check::SlackShareInputs slack(_algo.get_bus_mismatch(),
                                                    active_layout().slack_weights,
                                                    _grid_model.get_sn_mva(), ac);
                if(ac) slack.slack_absorbed = _algo.get_slack_absorbed();
                else slack.dc_imbalance_mw = -dc_cache_.inj.sum() * _grid_model.get_sn_mva();
                gen_p_check::check_gen_p_violations(
                    _gen_p_plan_, slack, _physical_tol_mva_, nullptr,
                    [this](ViolationElementType el_type, int el_id){ return this->_grid_target_p_of(el_type, el_id); },
                    [](ViolationElementType, int){ return false; },  // the base case disconnects no generator
                    [](ViolationElementType, int){ return false; },  // ... and redistributes nothing
                    _physical_violations_n_);
            }
        }

        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _maybe_prepare_masks(){
            if(!_mask_mode()) return;
            // Masking is a value-level edit at constant sparsity, and one that can
            // move a pivot: the voltage row of a stranded group goes from "Vm(reg)
            // = Vset" to "Q_first = 0", so the entry KLU pivoted at in the base
            // factorization is a zero in that row's matrix, and klu_refactor halts
            // on it (SparseLU re-pivots and never noticed). Let the linear solver
            // fall back to a numeric factorize on such a row -- and on the next
            // ordinary row, whose pivots the stranded matrix moved back. A bool
            // store; the fallback itself only ever runs on a failure.
            _algo.set_refactor_fallback(true);
            if(!_voltage_control_may_mask_wired_){
                // first compute() with masking on for this object (or the first ever):
                // _algo's VoltageControl extension needs its stranded-controller
                // Jacobian slot, which must exist in the sparsity BEFORE the next
                // build_J_sparsity() -- force one. A no-op the next time (this stays
                // true until the object is destroyed; turning handle_disconnected_grid
                // back off does not need a matching rebuild, it just leaves the slot
                // reserved and unused).
                _algo.set_may_mask_voltage_control(true);
                _algo_controler.tell_pv_changed();
                _voltage_control_may_mask_wired_ = true;
            }
            if(!_algo.supports_bus_masking()){
                // name what asked for the masking: topological actions turn it on without
                // handle_disconnected_grid (see _mask_mode)
                std::ostringstream exc_;
                if(_handle_disconnected_grid){
                    exc_ << algo_name() << ": the `handle_disconnected_grid` mode requires a "
                            "Newton-Raphson algorithm (AC) or the DC solver (the active algorithm "
                            "does not support bus masking). Use `change_algorithm` to select an NR "
                            "solver (e.g. NR_KLU / NR_SLU) or the DC solver.";
                } else {
                    exc_ << algo_name() << "::set_topo_actions: topological actions require a "
                            "Newton-Raphson algorithm (the active one, " << _algo.get_name()
                         << ", cannot mask the buses a row leaves unused). Use `change_algorithm` "
                            "to select an NR solver (e.g. NR_KLU / NR_SLU).";
                }
                throw std::runtime_error(exc_.str());
            }
            _select_ref_slack_and_masks(true);
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _maybe_prepare_masks(){}

        // ================= topological actions (ScenarioSweep only) ==============
        // Turns topo_actions_ into what the row loop consumes, once per compute()
        // (L2, before _prepare_ybus_varying): the branches each row disconnects
        // (ybus_policy_.topo_branches_off -- read wherever the masks are, so the Ybus
        // edit, the connectivity, the current checks and the flow cleaning all see
        // them) and the ones it places (topo_branches_moved: an end moved, a branch
        // reconnected), the generators it takes off their bus (sbus_policy_.topo_gen_off
        // -- read wherever gen_off is, so the injection, the slack re-weighting and the
        // PV -> PQ pinning all see them) and the ones it places (topo_gens_on), the loads
        // / storage units it takes off or places (topo_loads_off / _on, topo_storages_off
        // / _on, injections only), and the base buses it leaves empty.
        //
        // What is refused here, and why, is the frontier of this version: a slack participant
        // moved or reactivated would change the slack set with the row, a regulating
        // storage unit placed the PV set, with no slot reserved for either;
        // keep_jacobian's gen_v gradient maps a generator to its base bus; the DC path
        // is not wired; a half-open branch put on (_branch_placement_refusal, on the plan
        // the row plays: its contingency may take the branch out). Refused elsewhere: a
        // generator reactivated on a slack bus or held remotely
        // (_maybe_prepare_gen_contingency). A refusal raises, but on a ContingencyAnalysis'
        // strategies it leaves that row alone out (_refuse_row_topo); the DC path always raises.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void _maybe_resolve_topology(size_t nb_steps){
            _topology_active_ = false;
            _topo_resolved_ = false;
            _base_masked_.clear();
            _row_emptied_buses_.clear();
            _row_placed_buses_.clear();
            _row_slack_storages_off_.clear();
            _row_branch_overrides_.clear();
            _row_topo_refusal_.clear();
            _reset_topo_policy_state();
            if(topo_actions_.empty()){
                _topo_resolved_ = true;
                return;
            }
            if(topo_actions_.size() != nb_steps){
                std::ostringstream exc_;
                exc_ << algo_name() << "::set_topo_actions: " << topo_actions_.size()
                     << " actions were registered for a batch of " << nb_steps << " rows.";
                throw std::runtime_error(exc_.str());
            }
            const auto & generators = _grid_model.get_generators();
            const auto & storages = _grid_model.get_storages();
            const int nb_gen = static_cast<int>(generators.nb());
            const int nb_line = static_cast<int>(n_line_);
            const auto & id_me_to_solver = active_layout().id_me_to_solver;
            // every bus a row uses is in the layout (see _maybe_topo_union): a -1 here
            // is a bug, not an input error
            auto solver_of = [&](int bus_me, size_t row) -> int {
                const int res = bus_me == BaseConstants::_deactivated_bus_id ? BaseConstants::_deactivated_bus_id
                                                                             : id_me_to_solver[bus_me].cast_int();
                if(res == BaseConstants::_deactivated_bus_id){
                    std::ostringstream exc_;
                    exc_ << algo_name() << "::set_topo_actions: internal error, the action of row " << row
                         << " uses bus " << bus_me << ", which the solver labelling does not hold.";
                    throw std::runtime_error(exc_.str());
                }
                return res;
            };
            if(_row_topo_l1_.size() != nb_steps){
                std::ostringstream exc_;
                exc_ << algo_name() << "::set_topo_actions: internal error, " << _row_topo_l1_.size()
                     << " actions were resolved with the grid for a batch of " << nb_steps << " rows.";
                throw std::runtime_error(exc_.str());
            }
            // the contingency wins: what a row's masks take out, its action does not touch
            // (see _contingency_wins). What was dropped still left its base bus: read by
            // _emptied_buses
            _row_topo_.assign(nb_steps, RowTopoPlan());
            _row_topo_refusal_.assign(nb_steps, std::string());
            std::vector<RowTopoPlan> dropped(nb_steps);
            for(size_t row = 0; row < nb_steps; ++row) _row_topo_[row] = _contingency_wins(row, _row_topo_l1_[row], &dropped[row]);
            _row_emptied_buses_.assign(nb_steps, std::vector<int>());
            _row_placed_buses_.assign(nb_steps, std::vector<int>());
            _row_slack_storages_off_.assign(nb_steps, std::vector<int>());
            const std::vector<std::size_t> & base_count = _grid_model.get_substations().get_nb_elements_per_bus();
            ybus_policy_.topo_branches_off.assign(nb_steps, std::vector<int>());
            ybus_policy_.topo_branches_moved.assign(nb_steps, std::vector<typename YbusPolicy::Contingency::BranchPlacement>());
            sbus_policy_.topo_loads_off.assign(nb_steps, std::vector<int>());
            sbus_policy_.topo_loads_on.assign(nb_steps, std::vector<std::pair<int, int> >());
            sbus_policy_.topo_storages_off.assign(nb_steps, std::vector<int>());
            sbus_policy_.topo_storages_on.assign(nb_steps, std::vector<std::pair<int, int> >());
            sbus_policy_.topo_gens_on.assign(nb_steps, std::vector<typename SbusPolicy::Vary::GenOn>());
            _row_branch_overrides_.assign(nb_steps, std::vector<BranchBusOverride>());
            bool any_gen_off = false;
            auto gen_off_in_row = [&](size_t row, int gen_id){
                if(!any_gen_off){
                    sbus_policy_.topo_gen_off = BoolMat::Constant(static_cast<Eigen::Index>(nb_steps), nb_gen, false);
                    any_gen_off = true;
                }
                sbus_policy_.topo_gen_off(static_cast<Eigen::Index>(row), gen_id) = true;
            };
            for(size_t row = 0; row < nb_steps; ++row){
                // resolved by _maybe_topo_union, with the grid
                const RowTopoPlan & plan = _row_topo_[row];
                if(plan.empty() && dropped[row].empty()) continue;
                if(!plan.empty() && !_algo.ac_solver_used()){
                    std::ostringstream exc_;
                    exc_ << algo_name() << "::set_topo_actions: row " << row << " carries a topological "
                            "action, which the DC algorithm does not support yet. Use an AC "
                            "Newton-Raphson algorithm (change_algorithm), or an action that changes nothing.";
                    throw std::runtime_error(exc_.str());
                }
                // what the row cannot play yet, once its contingency took out what it trips:
                // checked before anything is written for it, so a row left out
                // (_refuse_row_topo) plays nothing -- its contingency alone, in what reads it
                {
                    const std::string refusal = _topo_plan_refusal(row, plan);
                    if(!refusal.empty()){
                        _refuse_row_topo(row, refusal);
                        _row_topo_[row] = RowTopoPlan();
                        continue;
                    }
                }
                // the busbars the action leaves with nothing on (what the masks took out of
                // it included: it is on no bus at all). Cut off and masked by design, which
                // the masked loop does: a row emptying one runs there, even if its masks
                // took out all its action had to place
                _row_emptied_buses_[row] = _emptied_buses(plan, dropped[row], base_count, solver_of, row);
                if(!_row_emptied_buses_[row].empty()) _topology_active_ = true;
                // what the masks took out of the action is out of the row, as a disconnection of
                // its own: its end may stand on a bus the row empties, whose voltage reads 0
                for(const TopoBranchPlacement & br : dropped[row].branches){
                    BranchBusOverride ov;
                    ov.branch_id = br.branch_id;
                    ov.from_me = BaseConstants::_deactivated_bus_id;
                    ov.to_me = BaseConstants::_deactivated_bus_id;
                    ov.connected = false;
                    _row_branch_overrides_[row].push_back(ov);
                }
                if(plan.empty()){
                    std::sort(_row_branch_overrides_[row].begin(), _row_branch_overrides_[row].end(),
                              [](const BranchBusOverride & a, const BranchBusOverride & b){ return a.branch_id < b.branch_id; });
                    continue;
                }
                _topology_active_ = true;
                _row_placed_buses_[row] = _placed_buses(plan, solver_of, row);
                // ---- branches: off (as a mask entry), or placed by the row ----------
                for(const TopoBranchPlacement & br : plan.branches){
                    BranchBusOverride ov;
                    ov.branch_id = br.branch_id;
                    ov.from_me = br.row_bus1_me;
                    ov.to_me = br.row_bus2_me;
                    ov.connected = br.row_on;
                    _row_branch_overrides_[row].push_back(ov);
                    if(!br.row_on){
                        ybus_policy_.topo_branches_off[row].push_back(br.branch_id);
                    }else{
                        typename YbusPolicy::Contingency::BranchPlacement placement;
                        placement.branch_id = br.branch_id;
                        placement.bus1_solver = solver_of(br.row_bus1_me, row);
                        placement.bus2_solver = solver_of(br.row_bus2_me, row);
                        placement.base_on = br.base_on;
                        ybus_policy_.topo_branches_moved[row].push_back(placement);
                    }
                }
                std::sort(ybus_policy_.topo_branches_off[row].begin(), ybus_policy_.topo_branches_off[row].end());
                std::sort(_row_branch_overrides_[row].begin(), _row_branch_overrides_[row].end(),
                          [](const BranchBusOverride & a, const BranchBusOverride & b){ return a.branch_id < b.branch_id; });
                // ---- generators: off (the generator-contingency path), or placed ------
                for(const TopoElPlacement & g : plan.gens){
                    const bool was_on = g.base_bus_me != BaseConstants::_deactivated_bus_id;
                    if(g.row_bus_me == BaseConstants::_deactivated_bus_id){
                        gen_off_in_row(row, g.el_id);
                        continue;
                    }
                    // placed on a bus (back on its last one, or moved): what a bus's
                    // label costs per row is handled by _maybe_prepare_gen_contingency;
                    // what cannot move per row was refused above (_topo_plan_refusal)
                    if(was_on) gen_off_in_row(row, g.el_id);   // gone from its base bus
                    typename SbusPolicy::Vary::GenOn gen_on;
                    gen_on.gen_id = g.el_id;
                    gen_on.bus_me = g.row_bus_me;
                    gen_on.bus_solver = solver_of(g.row_bus_me, row);
                    sbus_policy_.topo_gens_on[row].push_back(gen_on);
                }
                // ---- loads and storage units: injections only ------------------------
                for(const TopoElPlacement & l : plan.loads){
                    if(l.base_bus_me != BaseConstants::_deactivated_bus_id) sbus_policy_.topo_loads_off[row].push_back(l.el_id);
                    if(l.row_bus_me != BaseConstants::_deactivated_bus_id){
                        sbus_policy_.topo_loads_on[row].push_back(std::make_pair(l.el_id, solver_of(l.row_bus_me, row)));
                    }
                }
                for(const TopoElPlacement & st : plan.storages){
                    // a share of the distributed slack: taken out, the row's weights are
                    // re-derived without it (_row_slack_weights); placed, it takes its share
                    // on the row's bus (_row_slack_placed)
                    if(abs(storages.get_newton_slack_weight(st.el_id)) > BaseConstants::_tol_equal_float){
                        _row_slack_storages_off_[row].push_back(st.el_id);
                    }
                    if(st.base_bus_me != BaseConstants::_deactivated_bus_id) sbus_policy_.topo_storages_off[row].push_back(st.el_id);
                    if(st.row_bus_me != BaseConstants::_deactivated_bus_id){
                        sbus_policy_.topo_storages_on[row].push_back(std::make_pair(st.el_id, solver_of(st.row_bus_me, row)));
                    }
                }
            }
            if(!_topology_active_){
                // every action is a no-op: nothing for the row loop to read
                _reset_topo_policy_state();
                _row_branch_overrides_.clear();
            }
            // the base mask: the buses of the union layout that are empty in the base
            // grid, masked in the "n" case and in every row that does not use them
            for(int bus_me : _extra_buses_me_){
                const int b = id_me_to_solver[bus_me].cast_int();
                if(b != BaseConstants::_deactivated_bus_id) _base_masked_.push_back(b);
            }
            std::sort(_base_masked_.begin(), _base_masked_.end());
            // on the member algorithm from here on: compute() reset it just before this,
            // and the "n" solve runs with it (the workers set it themselves)
            _algo.set_masked_buses(_base_masked_);
            _topo_resolved_ = true;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && S::supports_vary), int>::type = 0>
        void _maybe_resolve_topology(size_t){}

        // ================= the union layout (L1) ==================================
        // The solver labelling is built once for the batch, so it has to hold every bus
        // any row uses -- a busbar no element stands on in the base grid included --
        // and the Ybus pattern every entry any row writes: a branch end moved to
        // another busbar, a branch reconnected. Both are read off the actions here,
        // before the grid cache is built; the buses go into the labelling
        // (LSGrid::init_converter_bus_id's `keep_also`), the entries are reserved as
        // stored zeros afterwards (_maybe_reserve_union_pattern), before the "n" solve
        // builds the Jacobian's sparsity from that pattern.
        void _maybe_topo_union(){
            _topo_used_buses_me_.clear();
            _union_edges_me_.clear();
            _extra_buses_me_.clear();
            _row_topo_l1_.clear();
            _row_topo_.clear();
            this->_slack_slots_me_.clear();
            _grid_model.set_group_held_buses(std::set<int>());
            if(topo_actions_.empty()) return;
            std::set<int> used;
            std::set<std::pair<int, int> > edges;
            // the buses a row places a unit sharing the slack on: a slot of the active power
            // balancing each, for the row to give the unit its weight there by value
            // (_row_slack_weights)
            std::set<int> slots;
            const auto add_slot = [&slots](const TopoElPlacement & el, const auto & container){
                if(el.row_bus_me < 0 || el.row_bus_me == el.base_bus_me) return;
                if(abs(container.get_newton_slack_weight(el.el_id)) > BaseConstants::_tol_equal_float) slots.insert(el.row_bus_me);
            };
            // kept: _maybe_resolve_topology reads the same plans, each filtered by its row's
            // contingency there (both levels are rebuilt with the grid or the actions, see
            // set_topo_actions). The union is the one of the unfiltered plans: a superset,
            // whose buses and entries a row does not use are masked / left at zero.
            _row_topo_l1_.resize(topo_actions_.size());
            for(size_t row = 0; row < topo_actions_.size(); ++row){
                RowTopoPlan & plan = _row_topo_l1_[row];
                resolve_row_topo(topo_actions_[row], _grid_model, plan);
                for(const TopoElPlacement & el : plan.loads) if(el.row_bus_me >= 0) used.insert(el.row_bus_me);
                for(const TopoElPlacement & el : plan.gens) if(el.row_bus_me >= 0) used.insert(el.row_bus_me);
                for(const TopoElPlacement & el : plan.storages) if(el.row_bus_me >= 0) used.insert(el.row_bus_me);
                for(const TopoElPlacement & el : plan.gens) add_slot(el, _grid_model.get_generators());
                for(const TopoElPlacement & el : plan.loads) add_slot(el, _grid_model.get_loads());
                for(const TopoElPlacement & el : plan.storages) add_slot(el, _grid_model.get_storages());
                for(const TopoBranchPlacement & br : plan.branches){
                    // a placement the row cannot play reserves nothing: refused with the
                    // row's plan (_maybe_resolve_topology), unless its contingency takes the
                    // branch out -- the contingency wins
                    if(!br.row_on || !_branch_placement_refusal(row, br).empty()) continue;
                    used.insert(br.row_bus1_me);
                    used.insert(br.row_bus2_me);
                    edges.insert(std::make_pair(std::min(br.row_bus1_me, br.row_bus2_me),
                                                std::max(br.row_bus1_me, br.row_bus2_me)));
                }
            }
            _topo_used_buses_me_.assign(used.begin(), used.end());
            _union_edges_me_.assign(edges.begin(), edges.end());
            this->_slack_slots_me_.assign(slots.begin(), slots.end());
            _hold_moved_controls_in_groups();
        }

        // ----- the rows whose action moves a unit that regulates, or what it regulates --------
        // A one-off solve of such a row puts the unit in another voltage-control group (see
        // VoltageControlPlan), or turns a unit alone on its bus into a remote one. The batch cannot:
        // who is in a group settles the pv / pq split. So
        //  - the buses where some row brings, or takes away, such a unit are held by a group in every
        //    row, the base case included (_hold_moved_controls_in_groups, with the grid);
        //  - each such row has its own plan, read off a grid that played it, over the controllers of
        //    the base grid (_plan_moved_controls);
        //  - the algorithm is told what the rows may ask (VoltageControlReach), then what each does
        //    (VoltageControlRow): values in a pattern reserved once.
        struct MovedControls {
            VoltageControlRow row;     // over the controllers of the base plan
            VoltageControlPlan plan;   // the row's own, in the batch's labelling (the physical checks)
            bool conflict = false;     // the row's set-points contradict each other (_set_moved_v_set)
        };
        // null for the other rows
        const MovedControls * _moved_controls(size_t i) const {
            const auto it = _moved_controls_.find(i);
            return it == _moved_controls_.end() ? nullptr : &it->second;
        }
        // why the batch cannot play such a row, null when it can
        const char * _moved_controls_refusal() const {
            if(!_algo.supports_moved_voltage_controllers()) return "the active algorithm cannot move a voltage control for a row";
            if(_keep_jacobian_) return "not supported with `keep_jacobian`";
            if(_grid_model.get_hold_frozen_regulators()) return "not supported with `set_hold_frozen_regulators`";
            return nullptr;
        }
        void _hold_moved_controls_in_groups(){
            if(!_algo.ac_solver_used() || _moved_controls_refusal() != nullptr) return;
            // where a unit stands and what it regulates, in the base grid and in a row
            struct Move { int bus, reg_bus, row_bus, row_reg_bus; };
            std::vector<Move> moves;
            const auto & gens = _grid_model.get_generators();
            const std::vector<RemoteRegulation> regulations = _remote_regulations();
            for(const RowTopoPlan & plan : _row_topo_l1_){
                if(plan.empty()) continue;
                for(const RemoteRegulation & reg : regulations){
                    if(!reg.is_on || (reg.unit == TerminalKind::GEN && !gens.get_status(reg.unit_id))) continue;
                    Move move{reg.unit_bus, reg.el_bus, reg.unit_bus, reg.el_bus};
                    const bool unit_moved = _terminal_moved_by_plan(plan, reg.unit, reg.unit_id, move.row_bus);
                    const bool el_moved = _terminal_moved_by_plan(plan, reg.kind, reg.el_id, move.row_reg_bus);
                    if((unit_moved || el_moved) && move.bus >= 0 && move.row_bus >= 0 && move.row_reg_bus >= 0) moves.push_back(move);
                }
                for(const TopoElPlacement & g : plan.gens){
                    if(!gens.get_regulation().is_itself(g.el_id) || !gens.is_regulator_on(g.el_id)) continue;
                    if(g.base_bus_me >= 0 && g.row_bus_me >= 0) moves.push_back(Move{g.base_bus_me, g.base_bus_me, g.row_bus_me, g.row_bus_me});
                }
            }
            if(moves.empty()) return;
            // a unit that regulates its own bus all along needs no group, unless one holds a bus it
            // is on: a bus a group takes may bring another unit in
            std::set<int> held;
            std::set<int> groups = _grid_model.get_group_controlled_buses();
            for(bool again = true; again; ){
                again = false;
                for(const Move & move : moves){
                    if(move.bus == move.reg_bus && move.row_bus == move.row_reg_bus &&
                       groups.count(move.reg_bus) == 0 && groups.count(move.row_reg_bus) == 0) continue;
                    for(int bus : {move.reg_bus, move.row_reg_bus}){
                        if(!groups.insert(bus).second) continue;
                        held.insert(bus);
                        again = true;
                    }
                }
            }
            _grid_model.set_group_held_buses(held);
        }
        real_type _target_vm_of_controller(int kind, int el_id) const {
            switch(kind){
                case VoltageControlSolverData::GEN: return _grid_model.get_generators().get_target_vm_pu(el_id);
                case VoltageControlSolverData::STORAGE: return _grid_model.get_storages().get_target_vm_pu(el_id);
                case VoltageControlSolverData::SVC: return _grid_model.get_svcs().get_target_vm_pu(el_id);
                default: return _grid_model.get_dclines().get_stations(kind == VoltageControlSolverData::HVDC_SIDE_1 ? 1 : 2).get_target_vm_pu(el_id);
            }
        }
        // the plan of row `row`, whose masks and action are settled: into _moved_controls_, or
        // refused as its action is
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _plan_moved_controls(size_t row){
            const SolverBusLayout & layout = active_layout();
            const VoltageControlSolverData & base = layout.voltage_control.controllers();
            const std::vector<int> * masked = _row_masked_ids(row);
            MovedControls moved;
            std::string why_not;
            try{
                LSGrid grid(_grid_model);
                const ContingencyElements cont = _registered_trips(row);
                _trip_on_grid(cont, grid);
                topo_actions_[row].apply_to_gridmodel(grid);
                _trip_on_grid(cont, grid);  // the contingency wins
                std::vector<bool> alive(static_cast<size_t>(_grid_model.total_bus()), true);
                if(masked != nullptr) for(int b : *masked) alive[static_cast<size_t>(layout.id_solver_to_me[static_cast<size_t>(b)].cast_int())] = false;
                // (every bus a group holds in the batch, for the unit left alone there)
                grid.plan_voltage_control(layout, alive, layout.voltage_control.group_controlled_buses(), moved.plan);
            }catch(const std::exception & exc_){
                why_not = std::string("has a voltage control a powerflow refuses: ") + exc_.what();
            }
            const int nc = base.n_controllers();
            std::map<std::pair<int, int>, int> seats;  // (kind, element) -> its position in the base plan
            for(int c = 0; c < nc; ++c) seats[std::make_pair(base.kind(c), base.elem_id(c))] = c;
            moved.row.bus = base.bus;
            moved.row.reg_bus = Eigen::VectorXi::Constant(nc, BaseConstants::_deactivated_bus_id);
            moved.row.v_set = RealVect::Zero(nc);
            moved.row.weight = base.weight;
            const VoltageControlSolverData & own = moved.plan.controllers();
            for(int k = 0; k < own.n_controllers() && why_not.empty(); ++k){
                const auto seat = seats.find(std::make_pair(own.kind(k), own.elem_id(k)));
                if(seat == seats.end()){
                    why_not = std::string("lets ") + _unit_name(_terminal_of_controller(own.kind(k))) + std::to_string(own.elem_id(k)) +
                              " regulate in a control group, which it does not in the base grid: not supported yet";
                    break;
                }
                moved.row.bus(seat->second) = own.bus(k);
                moved.row.reg_bus(seat->second) = own.reg_bus(own.group(k));
                moved.row.weight(seat->second) = own.weight(k);
            }
            const std::set<int> & pq_slack = layout.voltage_control.pq_slack_buses();
            for(int g = 0; g < base.n_groups() && why_not.empty(); ++g){
                const int bus = base.reg_bus(g);
                if(pq_slack.count(bus) == 0 || (moved.row.reg_bus.array() == bus).any()) continue;
                why_not = "leaves no unit to regulate a slack bus (solver bus " + std::to_string(bus) + "), which a control group "
                          "holds: that bus' magnitude cannot be freed by the batch for now";
            }
            if(!why_not.empty()){
                std::ostringstream msg;
                msg << algo_name() << "::set_topo_actions: the action of row " << row << " " << why_not << ".";
                _refuse_row_topo(row, msg.str());
                return;
            }
            _moved_controls_[row] = std::move(moved);
        }
        // what the rows of _moved_controls_ ask of the algorithm, all together
        void _push_voltage_reach(){
            if(_moved_controls_.empty()) return;
            const VoltageControlSolverData & base = active_layout().voltage_control.controllers();
            const int nc = base.n_controllers();
            std::vector<std::set<int> > buses(static_cast<size_t>(nc)), reg_buses(static_cast<size_t>(nc));
            for(const auto & row_and_moved : _moved_controls_){
                const VoltageControlRow & row = row_and_moved.second.row;
                for(int c = 0; c < nc; ++c){
                    if(row.reg_bus(c) < 0) continue;
                    if(row.bus(c) != base.bus(c)) buses[static_cast<size_t>(c)].insert(row.bus(c));
                    if(row.reg_bus(c) != base.reg_bus(base.group(c))) reg_buses[static_cast<size_t>(c)].insert(row.reg_bus(c));
                }
            }
            for(int c = 0; c < nc; ++c){
                _voltage_reach_.buses.emplace_back(buses[static_cast<size_t>(c)].begin(), buses[static_cast<size_t>(c)].end());
                _voltage_reach_.reg_buses.emplace_back(reg_buses[static_cast<size_t>(c)].begin(), reg_buses[static_cast<size_t>(c)].end());
            }
            _algo.set_voltage_control_reach(_voltage_reach_);
            _algo.set_refactor_fallback(true);
        }
        void _clear_moved_controls(){
            _moved_controls_.clear();
            _voltage_reach_ = VoltageControlReach();
            if(!_algo.supports_moved_voltage_controllers()) return;
            _algo.set_voltage_control_reach(_voltage_reach_);
            _algo.set_row_voltage_control(VoltageControlRow());
        }
        // the set-points of these rows (at each compute(): modify_gen_v changes them)
        void _set_moved_v_set(){
            const VoltageControlSolverData & base = active_layout().voltage_control.controllers();
            for(auto & row_and_moved : _moved_controls_){
                const size_t i = row_and_moved.first;
                VoltageControlRow & row = row_and_moved.second.row;
                std::map<int, real_type> v_set_of_bus;
                bool & conflict = row_and_moved.second.conflict;
                conflict = false;
                bool own_v = false;
                for(int c = 0; c < base.n_controllers(); ++c){
                    row.v_set(c) = _target_vm_of_controller(base.kind(c), base.elem_id(c));
                    if(base.kind(c) == VoltageControlSolverData::GEN){
                        const real_type own = _gen_target_vm_in_row(i, base.elem_id(c));
                        if(std::isfinite(own) && own != row.v_set(c)){
                            row.v_set(c) = own;
                            own_v = true;
                        }
                    }
                    if(row.reg_bus(c) < 0) continue;
                    const real_type first = v_set_of_bus.insert(std::make_pair(row.reg_bus(c), row.v_set(c))).first->second;
                    if(std::abs(first - row.v_set(c)) > BaseConstants::_tol_equal_float) conflict = true;
                }
                if(!conflict || own_v) continue;
                std::ostringstream msg;
                msg << algo_name() << "::set_topo_actions: the action of row " << i << " makes several units regulate the same bus "
                       "with different set-points. A bus has one magnitude.";
                _refuse_row_topo(i, msg.str());
            }
        }

        // What a row cannot put a branch on yet. A branch with one end open in the base
        // grid ("half-open"): the placement would stamp the closed-branch block, so the
        // row would close that end, and whether it should is not decided -- the one-off
        // TopoAction::apply_to_gridmodel closes it on the bus it was last on, even for a
        // set_line_status the plan would otherwise read as a no-op. Taking such a branch
        // out is well defined (its effective block goes) and stays allowed. And a branch
        // with no bus recorded on an end it goes back to: there is no bus to stamp. Checked
        // on the plan the row plays (_maybe_resolve_topology): a branch its contingency takes
        // out is not placed, so not refused either. Returns why, empty for a placement the
        // row can play.
        // What row `row`'s plan (the one it plays: its contingency took out what it trips)
        // asks that the batch does not support yet, in the order _maybe_resolve_topology used to
        // refuse it: a branch it cannot place (_branch_placement_refusal); a generator moved or
        // reactivated with keep_jacobian (its gen_v gradient maps it to its base bus); a
        // regulating storage unit placed -- the PV set would change, with no slot reserved. A
        // unit sharing the slack may be placed: it shares on the slot its bus was given
        // (_maybe_topo_union, _row_slack_placed). Returns why, empty for a plan the batch can
        // play.
        std::string _topo_plan_refusal(size_t row, const RowTopoPlan & plan) const {
            for(const TopoBranchPlacement & br : plan.branches){
                std::string refusal = _branch_placement_refusal(row, br);
                if(!refusal.empty()) return refusal;
            }
            for(const TopoElPlacement & g : plan.gens){
                if(g.row_bus_me == BaseConstants::_deactivated_bus_id) continue;
                const bool was_on = g.base_bus_me != BaseConstants::_deactivated_bus_id;
                std::ostringstream exc_;
                if(_keep_jacobian_){
                    exc_ << algo_name() << "::set_topo_actions: the action of row " << row
                         << (was_on ? " moves" : " reactivates") << " generator " << g.el_id
                         << ", which `keep_jacobian` does not support yet (the gen_v gradient maps "
                            "every generator to the bus it holds in the base grid, see "
                            "get_gen_v_target_bus). Turn it off.";
                    return exc_.str();
                }
            }
            const auto & storages = _grid_model.get_storages();
            for(const TopoElPlacement & st : plan.storages){
                if(st.row_bus_me == BaseConstants::_deactivated_bus_id) continue;
                std::ostringstream exc_;
                if(storages.is_regulator_on(st.el_id)){
                    exc_ << algo_name() << "::set_topo_actions: the action of row " << row
                         << " places storage unit " << st.el_id << ", which regulates voltage: not supported yet.";
                    return exc_.str();
                }
            }
            return std::string();
        }

        std::string _branch_placement_refusal(size_t row, const TopoBranchPlacement & br) const {
            if(!br.row_on) return std::string();
            const bool is_trafo = br.branch_id >= static_cast<int>(n_line_);
            const int local_id = is_trafo ? br.branch_id - static_cast<int>(n_line_) : br.branch_id;
            const char * kind = is_trafo ? "transformer" : "powerline";
            std::ostringstream exc_;
            if(br.base_half_open()){
                exc_ << algo_name() << "::set_topo_actions: the action of row " << row << " puts " << kind << " "
                     << local_id << " on, one end of which is open in the base grid: closing that end is not "
                        "supported yet. Disconnecting it is.";
            } else if(br.row_bus1_me < 0 || br.row_bus2_me < 0){
                exc_ << algo_name() << "::set_topo_actions: the action of row " << row << " reconnects " << kind << " "
                     << local_id << ", which has no bus recorded on side " << (br.row_bus1_me < 0 ? 1 : 2)
                     << ": give that end a busbar in the action.";
            }
            return exc_.str();
        }

        // how many elements a plan takes off each bus (gridmodel ids), and, if they are `placed`, puts
        // on it, added to `change`
        static void _count_plan_moves(const RowTopoPlan & plan, bool placed, std::map<int, long> & change) {
            auto move = [&change](int bus_me, long delta){ if(bus_me >= 0) change[bus_me] += delta; };
            for(const TopoBranchPlacement & br : plan.branches){
                if(br.base_on && br.base_on1) move(br.base_bus1_me, -1);
                if(br.base_on && br.base_on2) move(br.base_bus2_me, -1);
                if(placed && br.row_on){
                    move(br.row_bus1_me, 1);
                    move(br.row_bus2_me, 1);
                }
            }
            for(const std::vector<TopoElPlacement> * els : {&plan.loads, &plan.gens, &plan.storages}){
                for(const TopoElPlacement & el : *els){
                    move(el.base_bus_me, -1);
                    if(placed) move(el.row_bus_me, 1);
                }
            }
        }
        // The base buses (solver ids, sorted) a row's action leaves with no element at all:
        // the busbar a merge empties. Counted off the base grid's per-bus element counts,
        // each element the plan takes off a bus and puts on another moved accordingly (a
        // branch end counts where it is closed). Only the action's own moves count, so a
        // row without one keeps the answer the masks always gave. `dropped` is what the
        // action named and the row's masks take out (_contingency_wins): gone from its base
        // bus as the action said, and on no bus at all -- an action moving every element of
        // a busbar, the one the contingency trips included, empties that busbar.
        template<class SolverOf>
        std::vector<int> _emptied_buses(const RowTopoPlan & plan, const RowTopoPlan & dropped,
                                        const std::vector<std::size_t> & base_count,
                                        const SolverOf & solver_of, size_t row) const {
            std::map<int, long> change;
            _count_plan_moves(plan, true, change);
            _count_plan_moves(dropped, false, change);
            std::vector<int> res;
            for(const auto & bus_change : change){
                const std::size_t bus = static_cast<std::size_t>(bus_change.first);
                if(bus >= base_count.size() || base_count[bus] == 0) continue;   // not a bus of the base grid
                if(static_cast<long>(base_count[bus]) + bus_change.second == 0) res.push_back(solver_of(bus_change.first, row));
            }
            std::sort(res.begin(), res.end());
            return res;
        }

        // The buses (solver ids, sorted) a row's action puts an element or a branch end on:
        // an extra bus of the union layout is masked by design only in the rows that do
        // not use it (see _only_masked_by_design).
        template<class SolverOf>
        std::vector<int> _placed_buses(const RowTopoPlan & plan, const SolverOf & solver_of, size_t row) const {
            std::vector<int> res;
            for(const TopoBranchPlacement & br : plan.branches){
                if(!br.row_on) continue;
                res.push_back(solver_of(br.row_bus1_me, row));
                res.push_back(solver_of(br.row_bus2_me, row));
            }
            for(const std::vector<TopoElPlacement> * els : {&plan.loads, &plan.gens, &plan.storages}){
                for(const TopoElPlacement & el : *els){
                    if(el.row_bus_me != BaseConstants::_deactivated_bus_id) res.push_back(solver_of(el.row_bus_me, row));
                }
            }
            std::sort(res.begin(), res.end());
            res.erase(std::unique(res.begin(), res.end()), res.end());
            return res;
        }

        // once the cache is built (the element counts are then settled): which of the
        // buses the rows use are empty in the base grid -- the ones to mask when unused
        void _maybe_finalize_extra_buses(){
            _extra_buses_me_.clear();
            const SubstationContainer & subs = _grid_model.get_substations();
            for(int bus_me : _topo_used_buses_me_){
                if(!subs.is_bus_connected(GlobalBusId(bus_me))) _extra_buses_me_.push_back(bus_me);
            }
        }

        // reserve, as stored zeros, the entries of the admittance matrix a row may
        // write that the base pattern does not hold: the diagonal of every extra bus,
        // and the four entries of every branch placement. Done at L1, right after the
        // cache is built and before anything reads its pattern (the algorithm is reset
        // at L2, the graph and the coefficient lists are built there).
        void _maybe_reserve_union_pattern(bool ac_solver_used){
            if(_extra_buses_me_.empty() && _union_edges_me_.empty()) return;
            if(!ac_solver_used) return;   // a DC row with an action is refused at L2
            const auto & id_me_to_solver = active_layout().id_me_to_solver;
            Eigen::SparseMatrix<cplx_type> & mat = ac_cache_.mat;
            auto stored = [&mat](int r, int c){
                for(Eigen::SparseMatrix<cplx_type>::InnerIterator it(mat, c); it; ++it){
                    if(it.row() == r) return true;
                }
                return false;
            };
            auto reserve = [&](int r, int c){
                if(r < 0 || c < 0) return;
                if(!stored(r, c)) mat.coeffRef(r, c) = cplx_type(0., 0.);
            };
            for(int bus_me : _extra_buses_me_){
                const int b = id_me_to_solver[bus_me].cast_int();
                reserve(b, b);
            }
            for(const auto & edge : _union_edges_me_){
                const int b1 = id_me_to_solver[edge.first].cast_int();
                const int b2 = id_me_to_solver[edge.second].cast_int();
                reserve(b1, b1);
                reserve(b2, b2);
                reserve(b1, b2);
                reserve(b2, b1);
            }
            mat.makeCompressed();
        }

        // an extra bus starts from a finite, nonzero voltage even where it is masked:
        // the Newton-Raphson divides by |V| at every bus, and the caller's starting
        // voltage is often exactly 0 on a busbar the grid does not use
        void _maybe_seed_extra_buses(Eigen::Ref<CplxVect> V) const {
            if(_extra_buses_me_.empty()) return;
            const auto & id_me_to_solver = active_layout().id_me_to_solver;
            const SubstationContainer & subs = _grid_model.get_substations();
            for(int bus_me : _extra_buses_me_){
                const int b = id_me_to_solver[bus_me].cast_int();
                if(b < 0 || b >= V.size()) continue;
                if(std::abs(V(b)) > 0.) continue;
                cplx_type seed(_grid_model.get_init_vm_pu(), 0.);
                const int first_busbar = subs.local_to_gridmodel(subs.sub_id_of_bus(bus_me), LocalBusId(1)).cast_int();
                const int b1 = id_me_to_solver[first_busbar].cast_int();
                if(b1 >= 0 && b1 < V.size() && std::abs(V(b1)) > 0.) seed = V(b1);
                V(b) = seed;
            }
        }

        // the masked row loop runs where handle_disconnected_grid says so, where a row's
        // topological action does something, and where the union layout holds buses to mask
        // (_base_masked_: every action may have been taken out by its row's contingency, the
        // buses they name are in the labelling all the same, and every worker has to mask
        // them -- only the masked loop hands them the mask). Actions that all change nothing
        // leave plain rows, on any algorithm. Read from _maybe_resolve_topology on, which is
        // what settles both (every caller runs after it: the connectivity, the masks, the
        // row loops).
        // A bus the switches leave without any element is masked too (_prepare_projected_trips).
        bool _mask_mode() const {
            return _handle_disconnected_grid || _topology_active_ || _projection_active_ || !_base_masked_.empty();
        }

        // The contingency wins: a row whose masks (set_contingency_lines / _trafos / _gens /
        // _loads / _storages) take an element out does not play what its topological action
        // says of that element -- a branch end moved, a branch or a unit reconnected, a unit
        // moved or taken out (it already is). The element stays out, the rest of the action
        // applies. This is what a contingency followed by a remedial action means (an action
        // does not repair what the contingency tripped), OpenLoadFlow's operator strategies
        // as well. Returns the plan the row plays; `dropped`, if given, receives the rest.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        RowTopoPlan _contingency_wins(size_t row, const RowTopoPlan & plan, RowTopoPlan * dropped = nullptr) const {
            if(dropped != nullptr) *dropped = RowTopoPlan();
            if(plan.empty()) return plan;
            const Eigen::Index r = static_cast<Eigen::Index>(row);
            const int nb_line = static_cast<int>(n_line_);
            auto branch_off = [&](int branch_id){
                if(branch_id >= nb_line){
                    return ybus_policy_.trafo_mask.rows() > r && ybus_policy_.trafo_mask(r, branch_id - nb_line);
                }
                return ybus_policy_.line_mask.rows() > r && ybus_policy_.line_mask(r, branch_id);
            };
            auto gen_off = [&](int gen_id){ return sbus_policy_.gen_off.rows() > r && sbus_policy_.gen_off(r, gen_id); };
            auto load_off = [&](int load_id){ return sbus_policy_.load_off_in(r, load_id); };
            auto storage_off = [&](int st_id){ return ybus_policy_.tripped_in_row(InjectionTrip::STORAGE, row, st_id); };
            RowTopoPlan res;
            RowTopoPlan out;
            for(const TopoBranchPlacement & br : plan.branches) (branch_off(br.branch_id) ? out : res).branches.push_back(br);
            for(const TopoElPlacement & g : plan.gens) (gen_off(g.el_id) ? out : res).gens.push_back(g);
            for(const TopoElPlacement & l : plan.loads) (load_off(l.el_id) ? out : res).loads.push_back(l);
            for(const TopoElPlacement & st : plan.storages) (storage_off(st.el_id) ? out : res).storages.push_back(st);
            if(dropped != nullptr) *dropped = std::move(out);
            return res;
        }

        // what _maybe_resolve_topology wrote into the two policies (2-way: the
        // fields only exist on the (Contingency, Vary) instantiation)
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void _reset_topo_policy_state(){
            ybus_policy_.topo_branches_off.clear();
            // the placements too: init_li_coeffs_from_masks replays whatever is left here,
            // on a batch that registered no action as well
            ybus_policy_.topo_branches_moved.clear();
            sbus_policy_.clear_topo();
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && S::supports_vary), int>::type = 0>
        void _reset_topo_policy_state(){}

        // ================= what the switches add to a row ===========================
        // On a grid with a detailed topology, disconnecting an element opens its breakers and its
        // substation follows its switches (LSGrid::get_substation_topology_kind). What is left of its
        // bus may be no bus any more -- without busbar section, one feeder alone, or no branch --
        // and goes too. The rows keep the buses of the base grid and move no switch, so what they
        // miss is worked out here, once per batch, on a grid that plays the row (its contingency,
        // then its action), and tripped with the rest. A row whose switches split a bus, or
        // connect something, needs buses or elements the batch did not reserve: it is left out of it.
        //
        // Few rows need that grid: an element with one breaker, on a bus that has a busbar
        // section, leaves the others where they are (see _trip_may_change_others).
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _prepare_projected_trips(size_t nb_steps){
            _undo_projected_trips();
            if(!_grid_model.has_detailed_topology()) return;
            _start_projected_trips(nb_steps);
            TripMemo memo;
            for(size_t row = 0; row < nb_steps; ++row){
                if(row < _row_topo_refusal_.size() && !_row_topo_refusal_[row].empty()) continue;
                const ContingencyElements cont = _registered_trips(row);
                const RowTopoPlan * plan = row < _row_topo_.size() && !_row_topo_[row].empty() ? &_row_topo_[row] : nullptr;
                std::set<int> subs;
                if(!_row_may_change_others(cont, plan, memo, subs)) continue;
                ContingencyElements extra;
                std::vector<int> emptied;
                std::string why_not;
                try{
                    LSGrid grid(_grid_model);
                    _trip_on_grid(cont, grid);
                    // (the action may take a substation off its switches, which say no more where its nodes are)
                    std::map<int, SubstationTopology> after_trip;
                    if(plan != nullptr){
                        for(int sub_id : subs) after_trip.emplace(sub_id, grid.get_substations().topology(sub_id));
                        topo_actions_[row].apply_to_gridmodel(grid);
                        _trip_on_grid(cont, grid);  // the contingency wins
                    }
                    why_not = _compare_with_switches(row, grid, cont, subs, after_trip, extra, emptied);
                }catch(const std::exception & exc_){
                    why_not = std::string("moves switches the grid refuses to move: ") + exc_.what();
                }
                if(!why_not.empty()) _rows_on_other_buses_.insert(row);
                else if(!emptied.empty() && !_algo.supports_bus_masking()){
                    why_not = "leaves a bus without any element, once its switches are open, which the active algorithm cannot mask";
                }
                if(!why_not.empty()){
                    if(_row_topo_refusal_.size() != nb_steps) _row_topo_refusal_.assign(nb_steps, std::string());
                    std::ostringstream msg;
                    msg << algo_name() << ": row " << row << " " << why_not << ".";
                    _row_topo_refusal_[row] = msg.str();
                }
                if(!extra.empty()) _add_projected_trips(row, nb_steps, extra);
                if(emptied.empty() || !why_not.empty()) continue;
                _projection_active_ = true;
                if(_row_emptied_buses_.size() != nb_steps) _row_emptied_buses_.assign(nb_steps, std::vector<int>());
                std::vector<int> & row_emptied = _row_emptied_buses_[row];
                row_emptied.insert(row_emptied.end(), emptied.begin(), emptied.end());
                std::sort(row_emptied.begin(), row_emptied.end());
                row_emptied.erase(std::unique(row_emptied.begin(), row_emptied.end()), row_emptied.end());
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _prepare_projected_trips(size_t) {}

        // what the user registered for a row, before anything the switches add
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _start_projected_trips(size_t){ _registered_rows_.assign(ybus_policy_.li_defaults.begin(), ybus_policy_.li_defaults.end()); }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void _start_projected_trips(size_t){}
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        ContingencyElements _registered_trips(size_t row) const { return _registered_rows_[row]; }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        ContingencyElements _registered_trips(size_t row) const {
            const Eigen::Index r = static_cast<Eigen::Index>(row);
            const auto fill = [r](const BoolMat & mask, std::set<int> & out, int first_id){
                if(r >= mask.rows()) return;
                for(Eigen::Index col = 0; col < mask.cols(); ++col){
                    if(mask(r, col)) out.insert(out.end(), first_id + static_cast<int>(col));
                }
            };
            ContingencyElements res;
            fill(ybus_policy_.line_mask, res.branches, 0);
            fill(ybus_policy_.trafo_mask, res.branches, static_cast<int>(n_line_));
            fill(ybus_policy_.shunt_mask, res.shunts, 0);
            fill(ybus_policy_.storage_mask, res.storages, 0);
            fill(ybus_policy_.svc_mask, res.svcs, 0);
            fill(ybus_policy_.hvdc_mask, res.hvdcs, 0);
            fill(sbus_policy_.load_off, res.loads, 0);
            fill(sbus_policy_.gen_off, res.gens, 0);
            fill(sbus_policy_.sgen_off, res.sgens, 0);
            return res;
        }

        // tripped with the rest of the row: beside its contingency, or in its masks, which are
        // then what the row trips (put back by _undo_projected_trips)
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _add_projected_trips(size_t row, size_t nb_steps, const ContingencyElements & extra){
            if(ybus_policy_.li_projected.empty()) ybus_policy_.li_projected.resize(nb_steps);
            ybus_policy_.li_projected[row] = extra;
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        BoolMat & _mask_of_trips(TerminalKind kind){
            switch(kind){
                case TerminalKind::LINE_SIDE_1: return ybus_policy_.line_mask;
                case TerminalKind::TRAFO_SIDE_1: return ybus_policy_.trafo_mask;
                case TerminalKind::SHUNT: return ybus_policy_.shunt_mask;
                case TerminalKind::STORAGE: return ybus_policy_.storage_mask;
                case TerminalKind::SVC: return ybus_policy_.svc_mask;
                case TerminalKind::HVDC_SIDE_1: return ybus_policy_.hvdc_mask;
                case TerminalKind::LOAD: return sbus_policy_.load_off;
                case TerminalKind::GEN: return sbus_policy_.gen_off;
                default: return sbus_policy_.sgen_off;
            }
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void _add_projected_trips(size_t row, size_t nb_steps, const ContingencyElements & extra){
            const int nb_line = static_cast<int>(n_line_);
            const auto set_cell = [&](TerminalKind kind, Eigen::Index nb_el, int el_id){
                BoolMat & mask = _mask_of_trips(kind);
                if(mask.rows() == 0){
                    mask = BoolMat::Constant(static_cast<Eigen::Index>(nb_steps), nb_el, false);
                    _projected_masks_.insert(kind);
                }
                bool & cell = mask(static_cast<Eigen::Index>(row), el_id);
                if(cell) return;
                cell = true;
                _projected_cells_.push_back(ProjectedCell{kind, static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(el_id)});
            };
            for(int br : extra.branches){
                if(br < nb_line) set_cell(TerminalKind::LINE_SIDE_1, nb_line, br);
                else set_cell(TerminalKind::TRAFO_SIDE_1, static_cast<Eigen::Index>(n_trafos_), br - nb_line);
            }
            for(int el : extra.shunts) set_cell(TerminalKind::SHUNT, _grid_model.get_shunts().nb(), el);
            for(int el : extra.storages) set_cell(TerminalKind::STORAGE, _grid_model.get_storages().nb(), el);
            for(int el : extra.svcs) set_cell(TerminalKind::SVC, _grid_model.get_svcs().nb(), el);
            for(int el : extra.hvdcs) set_cell(TerminalKind::HVDC_SIDE_1, _grid_model.get_dclines().nb(), el);
            for(int el : extra.loads) set_cell(TerminalKind::LOAD, _grid_model.get_loads().nb(), el);
            for(int el : extra.gens) set_cell(TerminalKind::GEN, _grid_model.get_generators().nb(), el);
            for(int el : extra.sgens) set_cell(TerminalKind::SGEN, _grid_model.get_static_generators().nb(), el);
        }
        // the registrations of the user again
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void _undo_projected_trips(){
            for(const ProjectedCell & cell : _projected_cells_) _mask_of_trips(cell.kind)(cell.row, cell.col) = false;
            for(TerminalKind kind : _projected_masks_) _mask_of_trips(kind) = BoolMat();
            _projected_cells_.clear();
            _projected_masks_.clear();
            _projection_active_ = false;
            _rows_on_other_buses_.clear();
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _undo_projected_trips(){
            ybus_policy_.li_projected.clear();
            _registered_rows_.clear();
            // (no action here: these two come from the switches only)
            _row_topo_refusal_.clear();
            _row_emptied_buses_.clear();
            _projection_active_ = false;
            _rows_on_other_buses_.clear();
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _undo_projected_trips(){}

        // `fun(kind, element)` for every terminal a contingency opens
        template<class Fun>
        void _for_each_tripped_terminal(const ContingencyElements & cont, const Fun & fun) const {
            const int nb_line = static_cast<int>(n_line_);
            const auto end = [&](int br, bool side_1){
                if(br < nb_line) fun(side_1 ? TerminalKind::LINE_SIDE_1 : TerminalKind::LINE_SIDE_2, br);
                else fun(side_1 ? TerminalKind::TRAFO_SIDE_1 : TerminalKind::TRAFO_SIDE_2, br - nb_line);
            };
            for(int br : cont.branches){ end(br, true); end(br, false); }
            for(int br : cont.branches_side1) end(br, true);
            for(int br : cont.branches_side2) end(br, false);
            for(int el : cont.hvdcs){ fun(TerminalKind::HVDC_SIDE_1, el); fun(TerminalKind::HVDC_SIDE_2, el); }
            for(int el : cont.loads) fun(TerminalKind::LOAD, el);
            for(int el : cont.gens) fun(TerminalKind::GEN, el);
            for(int el : cont.sgens) fun(TerminalKind::SGEN, el);
            for(int el : cont.storages) fun(TerminalKind::STORAGE, el);
            for(int el : cont.shunts) fun(TerminalKind::SHUNT, el);
            for(int el : cont.svcs) fun(TerminalKind::SVC, el);
        }
        bool _trips_terminal(const ContingencyElements & cont, TerminalKind kind, int el_id) const {
            const int branch_id = kind == TerminalKind::TRAFO_SIDE_1 || kind == TerminalKind::TRAFO_SIDE_2 ?
                                  static_cast<int>(n_line_) + el_id : el_id;
            switch(kind){
                case TerminalKind::LINE_SIDE_1:
                case TerminalKind::TRAFO_SIDE_1: return cont.branches.count(branch_id) || cont.branches_side1.count(branch_id);
                case TerminalKind::LINE_SIDE_2:
                case TerminalKind::TRAFO_SIDE_2: return cont.branches.count(branch_id) || cont.branches_side2.count(branch_id);
                case TerminalKind::HVDC_SIDE_1:
                case TerminalKind::HVDC_SIDE_2: return cont.hvdcs.count(el_id) > 0;
                case TerminalKind::LOAD: return cont.loads.count(el_id) > 0;
                case TerminalKind::GEN: return cont.gens.count(el_id) > 0;
                case TerminalKind::SGEN: return cont.sgens.count(el_id) > 0;
                case TerminalKind::STORAGE: return cont.storages.count(el_id) > 0;
                case TerminalKind::SHUNT: return cont.shunts.count(el_id) > 0;
                case TerminalKind::SVC: return cont.svcs.count(el_id) > 0;
                default: return false;
            }
        }

        // may disconnecting that terminal move, or disconnect, another one: it stands on a bus
        // without busbar section, or between several breakers. One without breakers takes its
        // substation off its switches, and changes nothing else.
        using TripMemo = std::map<std::pair<TerminalKind, int>, bool>;
        bool _trip_may_change_others(TerminalKind kind, int el_id, TripMemo & memo){
            const auto known = memo.find(std::make_pair(kind, el_id));
            if(known != memo.end()) return known->second;
            bool res = false;
            const LSGrid::TerminalPlace place = _grid_model.get_terminal_place(kind, el_id);
            if(place.node >= 0){
                const SubstationTopology & topo = _grid_model.get_substations().topology(place.sub_id);
                if(topo.follows_switches()){
                    const size_t nb_breakers = _grid_model.get_own_breakers(kind, el_id).size();
                    const int bus = topo.node_bus(place.node);
                    bool has_section = false;
                    for(int bbs = 0; bbs < topo.nb_busbar_sections(); ++bbs) has_section = has_section || topo.bbs_bus(bbs) == bus;
                    res = nb_breakers > 1 || (nb_breakers == 1 && bus >= 0 && !has_section);
                }
            }
            memo[std::make_pair(kind, el_id)] = res;
            return res;
        }
        // the same for a row. `subs`: the substations whose switches it moves
        bool _row_may_change_others(const ContingencyElements & cont, const RowTopoPlan * plan, TripMemo & memo, std::set<int> & subs){
            bool res = false;
            const auto check = [&](TerminalKind kind, int el_id){
                if(_trip_may_change_others(kind, el_id, memo)) res = true;
                subs.insert(_grid_model.get_terminal_place(kind, el_id).sub_id);
            };
            _for_each_tripped_terminal(cont, check);
            if(plan != nullptr){
                // (an element the action moves takes its substation off its switches; one it
                // connects closes breakers, which may connect more)
                const auto connects = [&](TerminalKind kind, int el_id){
                    subs.insert(_grid_model.get_terminal_place(kind, el_id).sub_id);
                    res = true;
                };
                const int nb_line = static_cast<int>(n_line_);
                for(const TopoBranchPlacement & br : plan->branches){
                    if(br.row_on && br.base_on) continue;
                    const bool is_line = br.branch_id < nb_line;
                    const int el_id = is_line ? br.branch_id : br.branch_id - nb_line;
                    for(TerminalKind kind : {is_line ? TerminalKind::LINE_SIDE_1 : TerminalKind::TRAFO_SIDE_1,
                                             is_line ? TerminalKind::LINE_SIDE_2 : TerminalKind::TRAFO_SIDE_2}){
                        if(br.row_on) connects(kind, el_id);
                        else check(kind, el_id);
                    }
                }
                const auto units = [&](const std::vector<TopoElPlacement> & els, TerminalKind kind){
                    for(const TopoElPlacement & el : els){
                        if(el.row_bus_me < 0) check(kind, el.el_id);
                        else if(el.base_bus_me < 0) connects(kind, el.el_id);
                    }
                };
                units(plan->loads, TerminalKind::LOAD);
                units(plan->gens, TerminalKind::GEN);
                units(plan->storages, TerminalKind::STORAGE);
            }
            subs.erase(-1);
            return res;
        }

        // the contingency on a grid, as one action for its switches
        void _trip_on_grid(const ContingencyElements & cont, LSGrid & grid) const {
            const int nb_line = static_cast<int>(n_line_);
            LSGrid::BusActionScope one_action(grid, true);
            for(int br : cont.branches){
                if(br < nb_line) grid.deactivate_powerline(br);
                else grid.deactivate_trafo(br - nb_line);
            }
            for(int br : cont.branches_side1){
                if(br < nb_line) grid.deactivate_powerline_side1_alone(br);
                else grid.deactivate_trafo_side1_alone(br - nb_line);
            }
            for(int br : cont.branches_side2){
                if(br < nb_line) grid.deactivate_powerline_side2_alone(br);
                else grid.deactivate_trafo_side2_alone(br - nb_line);
            }
            for(int el : cont.hvdcs) grid.deactivate_dcline(el);
            for(int el : cont.loads) grid.deactivate_load(el);
            for(int el : cont.gens) grid.deactivate_gen(el);
            for(int el : cont.sgens) grid.deactivate_sgen(el);
            for(int el : cont.storages) grid.deactivate_storage(el);
            for(int el : cont.shunts) grid.deactivate_shunt(el);
            for(int el : cont.svcs) grid.deactivate_svc(el);
            one_action.commit();
        }

        // `grid` played the row: what is off there and not in the batch's row, because its node is
        // on no bus any more, goes to `extra`, and the buses (solver ids) that leaves without any
        // element to `emptied`. Returns why the row cannot be that, empty when it can.
        // `after_trip`: the substations as the contingency alone left them, if the row has an action.
        std::string _compare_with_switches(size_t row, const LSGrid & grid, const ContingencyElements & cont,
                                           const std::set<int> & subs, const std::map<int, SubstationTopology> & after_trip,
                                           ContingencyElements & extra, std::vector<int> & emptied) const {
            const int off = BaseConstants::_deactivated_bus_id;
            // the bus (gridmodel id) the batch has a terminal on in this row
            const auto bus_in_row = [&](TerminalKind kind, int el_id){
                int row_bus = off;
                if(_terminal_moved_in_row(row, kind, el_id, row_bus)) return row_bus;
                return _trips_terminal(cont, kind, el_id) ? off : _grid_model.get_terminal_place(kind, el_id).bus;
            };
            std::ostringstream why_not;
            std::set<int> candidates;  // the buses that may be left without any element
            std::map<int, int> to_grid, to_row;
            for(int sub_id : subs){
                const SubstationTopology & last_topo = grid.get_substations().topology(sub_id);
                const auto before_action = after_trip.find(sub_id);
                const SubstationTopology & topo = last_topo.follows_switches() || before_action == after_trip.end() ?
                                                  last_topo : before_action->second;
                if(!topo.follows_switches()) continue;
                const SubstationTopology & base_topo = _grid_model.get_substations().topology(sub_id);
                for(const Terminal & term : topo.terminals()){
                    const int row_bus = bus_in_row(term.kind, term.el_id);
                    const int grid_bus = grid.get_terminal_place(term.kind, term.el_id).bus;
                    const int base_bus = _grid_model.get_terminal_place(term.kind, term.el_id).bus;
                    const bool on_no_bus = topo.node_bus(term.node) < 0;
                    if(row_bus == off && grid_bus == off){
                        if(on_no_bus && base_bus != off && !_has_section(base_topo, term.node)) candidates.insert(base_bus);
                        continue;
                    }
                    if(row_bus == off){
                        why_not << "closes breakers that connect " << terminal_kind_name(term.kind) << " " << term.el_id
                                << " too, which the batch does not support yet";
                        return why_not.str();
                    }
                    if(grid_bus == off){
                        // (off for another reason: with its other end, or out of the main component)
                        if(!on_no_bus) continue;
                        int moved_to = off;
                        const bool branch = is_branch_end(term.kind);
                        if(_terminal_moved_in_row(row, term.kind, term.el_id, moved_to) ||
                           (branch && _terminal_moved_in_row(row, other_branch_end(term.kind), term.el_id, moved_to))){
                            why_not << "has an action on " << terminal_kind_name(term.kind) << " " << term.el_id
                                    << ", which its switches leave on no bus";
                            return why_not.str();
                        }
                        candidates.insert(row_bus);
                        bool whole = true;
                        if(branch){
                            const TerminalKind other = other_branch_end(term.kind);
                            whole = grid.get_terminal_place(other, term.el_id).bus == off;
                            if(whole) candidates.insert(bus_in_row(other, term.el_id));
                        }
                        if(!_add_trip(term.kind, term.el_id, whole, extra)){
                            why_not << "leaves " << terminal_kind_name(term.kind) << " " << term.el_id
                                    << " on no bus and not its other end, which the batch does not support yet";
                            return why_not.str();
                        }
                        continue;
                    }
                    const auto seen = to_grid.emplace(row_bus, grid_bus);
                    const auto seen_back = to_row.emplace(grid_bus, row_bus);
                    if(seen.first->second != grid_bus || seen_back.first->second != row_bus){
                        why_not << (seen.first->second != grid_bus ? "splits a bus" : "merges two buses") << " of substation "
                                << sub_id << ": the breakers it moves do more than disconnect what it names, which the batch does not support yet";
                        return why_not.str();
                    }
                }
                // a busbar section parted from the elements of its bus, whose voltage a unit regulates
                const int first_bbs = _grid_model.get_substations().first_busbar_section(sub_id);
                for(int bbs = 0; bbs < topo.nb_busbar_sections(); ++bbs){
                    const int base_bus = base_topo.bbs_bus(bbs) < 0 ? off : _grid_model.get_substations().bbs_bus(first_bbs + bbs);
                    const int grid_bus = topo.bbs_bus(bbs) < 0 ? off : grid.get_substations().bbs_bus(first_bbs + bbs);
                    const auto seen = to_grid.find(base_bus);
                    if(seen == to_grid.end() || seen->second == grid_bus || !_regulates_section(first_bbs + bbs)) continue;
                    why_not << "parts busbar section " << first_bbs + bbs << ", whose voltage a unit regulates, from its bus, "
                               "which the batch does not support yet";
                    return why_not.str();
                }
            }
            candidates.erase(off);
            if(candidates.empty()) return std::string();
            std::map<int, long> change;
            ContingencyElements out = cont;
            out.merge(extra);
            _for_each_tripped_terminal(out, [&](TerminalKind kind, int el_id){
                const int bus = _grid_model.get_terminal_place(kind, el_id).bus;
                if(bus != off) --change[bus];
            });
            if(row < _row_topo_.size()) _count_plan_moves(_row_topo_[row], true, change);
            const std::vector<std::size_t> & base_count = _grid_model.get_substations().get_nb_elements_per_bus();
            for(int bus : candidates){
                const int solver_bus = active_layout().id_me_to_solver[bus].cast_int();
                if(solver_bus < 0) continue;
                if(static_cast<long>(base_count[static_cast<size_t>(bus)]) + change[bus] <= 0) emptied.push_back(solver_bus);
            }
            std::sort(emptied.begin(), emptied.end());
            return std::string();
        }
        bool _regulates_section(int bbs_id) const {
            for(const RemoteRegulation & reg : _remote_regulations()){
                if(reg.kind == TerminalKind::BUSBAR_SECTION && reg.el_id == bbs_id) return true;
            }
            return false;
        }
        // is there a busbar section on the bus of that node
        static bool _has_section(const SubstationTopology & topo, int node) {
            const int bus = topo.node_bus(node);
            for(int bbs = 0; bbs < topo.nb_busbar_sections(); ++bbs) if(bus >= 0 && topo.bbs_bus(bbs) == bus) return true;
            return false;
        }
        // that terminal, or (`whole`) both ends of its branch. False where a row cannot trip it
        bool _add_trip(TerminalKind kind, int el_id, bool whole, ContingencyElements & out) const {
            const int nb_line = static_cast<int>(n_line_);
            switch(kind){
                case TerminalKind::LINE_SIDE_1:
                case TerminalKind::LINE_SIDE_2:
                case TerminalKind::TRAFO_SIDE_1:
                case TerminalKind::TRAFO_SIDE_2: {
                    const bool is_line = kind == TerminalKind::LINE_SIDE_1 || kind == TerminalKind::LINE_SIDE_2;
                    const int branch_id = is_line ? el_id : nb_line + el_id;
                    if(whole) out.branches.insert(branch_id);
                    else if(SbusPolicy::supports_vary) return false;  // its masks open both ends
                    else if(branch_end_1(kind) == kind) out.branches_side1.insert(branch_id);
                    else out.branches_side2.insert(branch_id);
                    return true;
                }
                case TerminalKind::HVDC_SIDE_1:
                case TerminalKind::HVDC_SIDE_2:
                    if(whole) out.hvdcs.insert(el_id);
                    return whole;
                case TerminalKind::LOAD: out.loads.insert(el_id); return true;
                case TerminalKind::GEN: out.gens.insert(el_id); return true;
                case TerminalKind::SGEN: out.sgens.insert(el_id); return true;
                case TerminalKind::STORAGE: out.storages.insert(el_id); return true;
                case TerminalKind::SHUNT: out.shunts.insert(el_id); return true;
                case TerminalKind::SVC: out.svcs.insert(el_id); return true;
                default: return false;
            }
        }

        // ================= rows the batch cannot solve ==============================
        // A row whose contingency trips something the batch does not model yet is left out
        // of it -- reported BATCH_UNSUPPORTED, its voltages at 0 -- rather than failing the whole
        // compute(). The checks run once per batch, before the "n" solve, so such a row
        // reserves nothing in the Jacobian. The reason is the row's (get_batch_unsupported_reasons).
        void _reset_batch_unsupported_rows(size_t nb_steps){
            _row_batch_unsupported_reason_.assign(nb_steps, std::string());
            // the actions _maybe_resolve_topology left out, which runs before (it wins over
            // a connectivity check of the row, which no longer sees its action)
            for(size_t row = 0; row < nb_steps && row < _row_topo_refusal_.size(); ++row){
                _row_batch_unsupported_reason_[row] = _row_topo_refusal_[row];
            }
        }
        // An action the batch does not support yet in row `row`: raises, or, with
        // _topo_refusals_per_row_ (a ContingencyAnalysis' strategies), leaves that row out of
        // the batch -- BATCH_UNSUPPORTED, `why` its reason. The first reason is kept. The caller
        // then stops building the row.
        void _refuse_row_topo(size_t row, const std::string & why){
            if(!_topo_refusals_per_row_) throw std::runtime_error(why);
            if(row < _row_topo_refusal_.size() && _row_topo_refusal_[row].empty()) _row_topo_refusal_[row] = why;
            // once the topology is resolved (_maybe_prepare_gen_contingency), the unsupported rows
            // are settled: at once there too (before, _reset_batch_unsupported_rows folds it in)
            if(_topo_resolved_ && row < _row_batch_unsupported_reason_.size() &&
               _row_batch_unsupported_reason_[row].empty()){
                _row_batch_unsupported_reason_[row] = why;
            }
        }
        bool _row_is_batch_unsupported(size_t row) const {
            return row < _row_batch_unsupported_reason_.size() && !_row_batch_unsupported_reason_[row].empty();
        }
        // whether the connectivity check already skips that row (NOT_SIMULATED): it wins,
        // the row is not marked as well (a row skipped for stranding the reference only goes
        // to the fallback, if on, after the batch: see _maybe_solve_batch_unsupported_rows)
        bool _row_skipped_by_precheck(size_t row) const {
            if(_mask_mode()) return row < _skip_mask.size() && _skip_mask[row] != 0;
            return _algo.ac_solver_used() && row < _cont_connected_.size() && _cont_connected_[row] == 0;
        }
        // whether row `row` is skipped (NOT_SIMULATED) only because it strands the batch's
        // reference slack: handle_disconnected_grid solves every row with one reference,
        // chosen once (see _select_ref_slack_and_masks). A one-off solve of it takes
        // another reference on its main component: the fallback runs it
        bool _row_skipped_for_ref(size_t row) const {
            return row < _row_skipped_for_ref_.size() && _row_skipped_for_ref_[row] != 0;
        }
        // the reference slack bus (gridmodel id) every row the batch solves measures its
        // angles from: slack_ids[0] of the layout the rows are solved on
        int _batch_angle_ref_bus() {
            const SolverBusLayout & layout = active_layout();
            return layout.slack_bus_id_me.size() == 0 ? -1 : layout.slack_bus_id_me[0].cast_int();
        }
        // what get_row_angle_ref_bus() reads once the batch has run: the batch's reference
        // on a converged row, -1 elsewhere (the fallback then fills the rows it solves)
        void _record_rows_angle_ref_bus(){
            _row_angle_ref_bus_.assign(_converged_mask_.size(), -1);
            for(size_t i = 0; i < _converged_mask_.size(); ++i){
                if(_converged_mask_[i]) _row_angle_ref_bus_[i] = _angle_ref_bus_;
            }
        }
        // a row skipped for the reference, handed to the fallback by a previous compute(),
        // carries a reason (see _maybe_solve_batch_unsupported_rows): dropped before this
        // compute()'s rows run, so the row is skipped as such again -- NOT_SIMULATED, which
        // the fallback, if still on, turns into a reason again
        void _reset_ref_row_reasons(){
            const size_t n = std::min(_row_skipped_for_ref_.size(), _row_batch_unsupported_reason_.size());
            for(size_t i = 0; i < n; ++i) if(_row_skipped_for_ref_[i]) _row_batch_unsupported_reason_[i].clear();
        }

        // `what` completes "row <row> ..."; the first reason given to a row is kept
        void _mark_row_batch_unsupported(size_t row, const std::string & what){
            if(row >= _row_batch_unsupported_reason_.size() || _row_is_batch_unsupported(row)) return;
            if(_row_skipped_by_precheck(row)) return;
            std::ostringstream msg;
            msg << algo_name() << ": row " << row << " " << what << ".";
            _row_batch_unsupported_reason_[row] = msg.str();
        }

        // ----- the fallback: the rows the batch does not support, one at a time, with LSGrid::ac_pf
        // ContingencyAnalysis only (set_batch_unsupported_fallback), after the batch. So do the
        // rows skipped only because they strand the batch's reference slack (see
        // _row_skipped_for_ref): they get a reason saying so, and from then on are rows the batch
        // does not support like the others. The grid copy keeps the batch's reference
        // (LSGrid::set_angle_ref_bus), so that a row solved there measures its angles
        // from the same bus as the batch's rows -- unless it strands it: on its main component,
        // consider_only_main_component gives the reference to the bus the grid's selection rule
        // picks there (get_row_angle_ref_bus, and the row's reason, say which). Each row is
        // solved on a private copy of the grid, made once per compute(), as a one-off solve
        // of the contingency would be: its elements deactivated, ac_pf with the batch's own
        // algorithm, configuration, outer loops, max_iter and tol, then its elements put back.
        // Where the batch's rows start, so does the row: from the batch's seed (the "n"
        // solve's voltages with init_from_n_powerflow); with outer loops and
        // init_from_n_powerflow, from the "n" state of its loops too -- the copy solves "n"
        // again before each row (resume off, as the batch's "n" solve) and resumes from it
        // (LSGrid::set_resume_outer_state). A row that splits the grid (handle_disconnected_grid:
        // the batch solves its main component) is solved on a copy of that copy, thrown away
        // after it: LSGrid::consider_only_main_component cuts its islands off there, which
        // deactivates their elements and may move the slack -- nothing the undo could put
        // back. Its results go where the batch's rows put theirs:
        // the voltages, convergence and limit violations, the per-row solve statistics and
        // outer-loop results, the physical violations and generator results where asked.
        // What it does not give: a row's Jacobian (keep_jacobian), so no gradient for it.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _maybe_solve_batch_unsupported_rows(const Eigen::Ref<const CplxVect> & Vinit, const CplxVect & Vinit_solver,
                                        int max_iter, real_type tol){
            if(!_batch_unsupported_fallback_ || !_algo.ac_solver_used()) return;
            // the rows skipped for the reference only, handed over (see above)
            std::vector<char> ref_row(_row_batch_unsupported_reason_.size(), 0);
            for(size_t i = 0; i < _row_batch_unsupported_reason_.size(); ++i){
                if(!_row_skipped_for_ref(i) || _row_is_batch_unsupported(i)) continue;
                std::ostringstream msg;
                msg << algo_name() << ": row " << i << " strands the angle reference bus " << _angle_ref_bus_
                    << ", with which handle_disconnected_grid solves every row of the batch.";
                _row_batch_unsupported_reason_[i] = msg.str();
                ref_row[i] = 1;
            }
            std::vector<size_t> rows;
            for(size_t i = 0; i < _row_batch_unsupported_reason_.size(); ++i) if(_row_is_batch_unsupported(i)) rows.push_back(i);
            if(rows.empty()) return;

            LSGrid grid(_grid_model);
            // the rows act on buses, and undo what they did: the switches stay out of it
            grid.detach_switches();
            grid.change_algorithm(_algo.get_name());
            grid.set_ac_algo_config(_algo.get_config());
            // the batch's reference, also where the batch picked it rather than the grid
            // forcing it: the rows solved here measure their angles from it too
            if(_angle_ref_bus_ >= 0) grid.set_angle_ref_bus(_angle_ref_bus_);
            const bool outer = grid.get_algo().supports_outer_loops();
            const bool resume_from_n = outer && _init_from_n_powerflow;
            if(outer) grid.set_resume_outer_state(false);

            // the batch's seed, on the grid's buses (the caller's Vinit off the batch's layout).
            // With set_uniform_voltage_start, a seed that is not a solved state keeps the
            // caller's magnitudes, which the grid copy's own ac_pf then starts from.
            const GlobalBusIdVect & solver_to_me = active_layout().id_solver_to_me;
            const bool uniform = grid.get_uniform_voltage_start() && !_init_from_n_powerflow;
            CplxVect V_seed = Vinit;
            for(size_t s = 0; s < solver_to_me.size(); ++s){
                const int bus_me = solver_to_me[s].cast_int();
                const cplx_type v = Vinit_solver(static_cast<Eigen::Index>(s));
                const real_type vm0 = std::abs(Vinit(bus_me));
                V_seed(bus_me) = uniform && vm0 > 0. ? std::polar(vm0, std::arg(v)) : v;
            }
            CplxVect V_solver(static_cast<Eigen::Index>(solver_to_me.size()));

            for(size_t i : rows){
                const std::string why_not = _fallback_refuses(i, outer);
                if(!why_not.empty()){
                    _row_batch_unsupported_reason_[i] += " The fallback did not run it: " + why_not + ".";
                    // a row skipped for the reference was reported NOT_SIMULATED by the batch:
                    // it now has a reason, as the rows the batch does not support
                    if(ref_row[i] && _compute_limit_violations_ && i < _violations.size()){
                        for(auto & v : _violations[i]){
                            if(v.element_type == ViolationElementType::GRID &&
                               v.violation_type == LimitViolationType::NOT_SIMULATED) v.violation_type = LimitViolationType::BATCH_UNSUPPORTED;
                        }
                    }
                    continue;
                }
                auto timer = CustTimer();
                CplxVect V_start = V_seed;
                std::string error;
                CplxVect res;
                FallbackUndo undo;
                // the grid this row is solved on: the shared copy, or its own (see above)
                const bool splits = _fallback_row_splits(i);
                // the bus the row's angles are measured from: the batch's, unless its islands take it
                int row_ref = _angle_ref_bus_;
                std::unique_ptr<LSGrid> own_grid;
                try {
                    if(splits) own_grid.reset(new LSGrid(grid));
                    LSGrid & row_grid = splits ? *own_grid : grid;
                    if(resume_from_n){
                        // the "n" state the row resumes from, as the batch's "n" solve reached it
                        row_grid.set_resume_outer_state(false);
                        const CplxVect V_n = row_grid.ac_pf(V_seed, max_iter, tol);
                        if(V_n.size() == 0) error = "the \"n\" solve did not converge on the grid copy";
                        else V_start = V_n;
                        row_grid.set_resume_outer_state(true);
                    }
                    if(error.empty()){
                        _apply_row_on_grid(i, row_grid, undo);
                        // the islands go, as the batch masks them. Their lost power is the
                        // distributed slack's, or the DistributedSlack loop's, as in the batch
                        // (prebalance_active_power without outer loops is refused above)
                        if(splits) row_ref = row_grid.consider_only_main_component(false).angle_ref_bus;
                        const LinearSolverStats lin_before = row_grid.get_algo().get_linear_solver_stats_before_solve();
                        res = row_grid.ac_pf(V_start, max_iter, tol);
                        ++_nb_solved;
                        _record_row_solve_stats(i, row_grid.get_algo(), lin_before);
                    }
                } catch(const std::exception & e){
                    error = e.what();
                }
                const bool conv = error.empty() && res.size() > 0;
                if(conv){
                    ++_nb_converged;
                    for(size_t s = 0; s < solver_to_me.size(); ++s){
                        V_solver(static_cast<Eigen::Index>(s)) = res(solver_to_me[s].cast_int());
                    }
                    // the buses the batch masks read 0, as on its own rows (ac_pf hands back
                    // whatever it was given at a bus it cut off)
                    if(splits){
                        for(int b : _li_masked[i]) if(b >= 0 && b < V_solver.size()) V_solver(b) = cplx_type(0., 0.);
                    }
                    _voltages.raw().row(static_cast<Eigen::Index>(i))(solver_to_me.as_eigen()) = V_solver.array();
                    const LSGrid & solved = splits ? *own_grid : grid;
                    _record_fallback_row_results(i, solved, V_solver);
                    // its balance as the single solve judged it (an ActivePowerUnbalanced row
                    // reads so in _row_errors_ already, see _record_row_solve_stats)
                    if(i < _row_active_power_mismatch_.size()){
                        _row_active_power_balancing_[i] = solved.get_active_power_balancing();
                        _row_active_power_mismatch_[i] = solved.get_active_power_mismatch();
                    }
                    if(i < _row_angle_ref_bus_.size()) _row_angle_ref_bus_[i] = row_ref;
                    if(row_ref != _angle_ref_bus_){
                        std::ostringstream msg;
                        msg << " Solved one at a time with the reference slack on bus " << row_ref
                            << ": its angles are measured from that bus, not from the batch's.";
                        _row_batch_unsupported_reason_[i] += msg.str();
                    }
                }
                _converged_mask_[i] = conv ? 1 : 0;
                if(_compute_limit_violations_){
                    _converged[i] = conv ? 1 : 0;
                    _violations[i].clear();
                    if(conv){
                        if(_row_errors_[i] == ErrorType::ActivePowerUnbalanced){
                            _violations[i].push_back(active_power_unbalanced_violation(
                                _row_active_power_mismatch_[i], _grid_model.get_max_active_power_mismatch_mw()));
                        }
                        _record_row_violations(i, V_solver, _row_masked_ids(i));
                    } else if(error.empty()){
                        // the solver ran and did not converge: why, as it said
                        _append_row_failure(i, _violations[i]);
                    } else {
                        // it could not run: still BATCH_UNSUPPORTED
                        _violations[i].push_back(LimitViolation{
                            ViolationElementType::GRID, -1, 0, LimitViolationType::BATCH_UNSUPPORTED,
                            std::numeric_limits<real_type>::quiet_NaN(),
                            std::numeric_limits<real_type>::quiet_NaN()});
                    }
                }
                if(!error.empty()) _row_batch_unsupported_reason_[i] += " The fallback failed: " + error;
                // whatever happened, the shared copy goes back to the base grid for the next row
                // (a row's own copy just goes)
                if(!splits){
                    undo.apply(grid);
                    if(resume_from_n) grid.set_resume_outer_state(false);
                }
                _timer_solver += timer.duration();
            }
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<!(Y::supports_contingency && !S::supports_vary), int>::type = 0>
        void _maybe_solve_batch_unsupported_rows(const Eigen::Ref<const CplxVect> &, const CplxVect &, int, real_type){}

        // what the fallback cannot reproduce of the batch's row, empty when it can
        std::string _fallback_refuses(size_t i, bool outer) const {
            // the pre-pass moves this row's set-points and takes units out of its slack: a
            // one-off solve knows nothing of it (with outer loops, DistributedSlack shares it)
            if(_prebalance_active_power_ && !outer) return "`prebalance_active_power` without outer loops is not applied by a one-off solve";
            if(_rows_on_other_buses_.count(i)) return "the results of a batch are given on the buses of the base grid";
            return std::string();
        }
        // whether row i strands buses the "n" case does not: the batch solves it on its main
        // component (handle_disconnected_grid), and so does the fallback
        bool _fallback_row_splits(size_t i) const {
            const std::vector<int> * masked = _row_masked_ids(i);
            return masked != nullptr && *masked != _base_masked_;
        }

        // what the fallback changed on its copy of the grid, to put it back
        struct FallbackUndo {
            // branch id (lines then trafos), and its global / side statuses before
            struct Branch { int id; bool global; bool side1; bool side2; };
            std::vector<Branch> branches;
            // HVDC line id and its per-end statuses before: one end can be open in the base case
            struct Hvdc { int id; bool side1; bool side2; };
            std::vector<Hvdc> hvdcs;
            std::vector<int> gens, loads, shunts, sgens, storages, svcs;
            int n_line = 0;
            void apply(LSGrid & grid){
                for(auto it = branches.rbegin(); it != branches.rend(); ++it){
                    const bool is_line = it->id < n_line;
                    const int el = is_line ? it->id : it->id - n_line;
                    if(it->global){
                        if(is_line) grid.reactivate_powerline(el); else grid.reactivate_trafo(el);
                    }
                    // each end ALONE: with synch_status_both_side the plain per-end setters
                    // move the other end too, and a branch that was half-open before the
                    // row would come back whole or fully open
                    if(!it->side1){ if(is_line) grid.deactivate_powerline_side1_alone(el); else grid.deactivate_trafo_side1_alone(el); }
                    else if(is_line) grid.reactivate_powerline_side1_alone(el); else grid.reactivate_trafo_side1_alone(el);
                    if(!it->side2){ if(is_line) grid.deactivate_powerline_side2_alone(el); else grid.deactivate_trafo_side2_alone(el); }
                    else if(is_line) grid.reactivate_powerline_side2_alone(el); else grid.reactivate_trafo_side2_alone(el);
                }
                // (_keep_slack: reactivating a unit would also release one held at a bound of
                // its active range, and the rows after this one would not be solved on the
                // base grid)
                for(int g : gens) grid.reactivate_gen_keep_slack(g);
                for(int l : loads) grid.reactivate_load_keep_slack(l);
                for(int s : shunts) grid.reactivate_shunt(s);
                for(int s : sgens) grid.reactivate_sgen_keep_slack(s);
                for(int s : storages) grid.reactivate_storage_keep_slack(s);
                for(int s : svcs) grid.reactivate_svc(s);
                for(const Hvdc & h : hvdcs){
                    // reconnects both ends: an end open before the row goes back to open, or
                    // its bus would enter the solver with nothing around it (a half-open line
                    // has no droop, so opening the end through LSGrid changes nothing else)
                    grid.reactivate_dcline(h.id);
                    if(!h.side1) grid.deactivate_dcline_side1(h.id);
                    if(!h.side2) grid.deactivate_dcline_side2(h.id);
                }
                branches.clear(); gens.clear(); loads.clear(); shunts.clear(); sgens.clear(); storages.clear(); svcs.clear();
                hvdcs.clear();
            }
        };

        // row i's contingency on `grid`: what it trips that is connected there, recorded in `undo`
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _apply_row_on_grid(size_t i, LSGrid & grid, FallbackUndo & undo) const {
            const ContingencyElements & cont = ybus_policy_.li_rows[i];
            const int n_line = static_cast<int>(n_line_);
            undo.n_line = n_line;
            const auto & lines = grid.get_powerlines_as_data();
            const auto & trafos = grid.get_trafos_as_data();
            using UndoBranch = typename FallbackUndo::Branch;
            auto status = [&](int br, UndoBranch & b){
                const bool is_line = br < n_line;
                const int el = is_line ? br : br - n_line;
                b.id = br;
                b.global = is_line ? lines.get_status_global()[el] : trafos.get_status_global()[el];
                b.side1 = is_line ? lines.get_status_side_1()[el] : trafos.get_status_side_1()[el];
                b.side2 = is_line ? lines.get_status_side_2()[el] : trafos.get_status_side_2()[el];
            };
            auto open = [&](int br, bool side1, bool side2){
                UndoBranch b;
                status(br, b);
                if(!b.global) return;
                undo.branches.push_back(b);
                const bool is_line = br < n_line;
                const int el = is_line ? br : br - n_line;
                if(side1 && side2){ if(is_line) grid.deactivate_powerline(el); else grid.deactivate_trafo(el); }
                // one end ALONE, as the batch row has it: the plain per-end setters follow
                // synch_status_both_side, and would trip the whole branch
                else if(side1){ if(is_line) grid.deactivate_powerline_side1_alone(el); else grid.deactivate_trafo_side1_alone(el); }
                else { if(is_line) grid.deactivate_powerline_side2_alone(el); else grid.deactivate_trafo_side2_alone(el); }
            };
            for(int br : cont.branches) open(br, true, true);
            for(int br : cont.branches_side1) open(br, true, false);
            for(int br : cont.branches_side2) open(br, false, true);
            for(int g : cont.gens){
                if(!grid.get_generators().get_status(g)) continue;
                grid.deactivate_gen(g);
                undo.gens.push_back(g);
            }
            for(int l : cont.loads){
                if(!grid.get_loads().get_status(l)) continue;
                grid.deactivate_load(l);
                undo.loads.push_back(l);
            }
            for(int s : cont.shunts){
                if(!grid.get_shunts().get_status(s)) continue;
                grid.deactivate_shunt(s);
                undo.shunts.push_back(s);
            }
            for(int s : cont.sgens){
                if(!grid.get_static_generators().get_status(s)) continue;
                grid.deactivate_sgen(s);
                undo.sgens.push_back(s);
            }
            for(int s : cont.storages){
                if(!grid.get_storages().get_status(s)) continue;
                grid.deactivate_storage(s);
                undo.storages.push_back(s);
            }
            for(int s : cont.svcs){
                if(!grid.get_svcs().get_status(s)) continue;
                grid.deactivate_svc(s);
                undo.svcs.push_back(s);
            }
            for(int h : cont.hvdcs){
                const size_t el = static_cast<size_t>(h);
                const HvdcLineContainer & dclines = grid.get_dclines();
                if(!dclines.get_status_global()[el]) continue;
                undo.hvdcs.push_back(typename FallbackUndo::Hvdc{h, dclines.get_status_side_1()[el], dclines.get_status_side_2()[el]});
                grid.deactivate_dcline(h);
            }
        }

        // what the batch records of a converged row beyond its voltages and violations, read
        // off the grid copy's own solve
        void _record_fallback_row_results(size_t i, const LSGrid & grid, const CplxVect &){
            if(_compute_physical_violations_ && i < _physical_violations_.size()){
                _physical_violations_[i] = grid.get_physical_violations(true, _physical_tol_mva_, _physical_tol_vm_pu_);
            }
            if(_compute_gen_results_ && static_cast<Eigen::Index>(i) < _gen_results_.rows()){
                const auto res = grid.get_gen_res();
                const auto & p = std::get<0>(res);
                const auto & q = std::get<1>(res);
                for(Eigen::Index g = 0; g < p.size(); ++g){
                    _gen_results_(static_cast<Eigen::Index>(i), 2 * g) = p(g);
                    _gen_results_(static_cast<Eigen::Index>(i), 2 * g + 1) = q(g);
                }
            }
        }

        // ================= generator contingencies ===============================
        // ScenarioSweep (set_contingency_gens, set_topo_actions) and ContingencyAnalysis
        // (a contingency tripping a generator), read alike through _gen_off_in_row.
        // Turns the generators each row takes out into the two things the per-row loop needs, once
        // per compute(): which buses can lose their voltage pinning at all
        // (_switchable_buses_, handed to the algorithm so the Jacobian reserves a Vm
        // unknown + Q equation for each), and which of them actually do, row by row
        // (_row_pv_to_pq_). Also collects the slack-participating generators each row
        // takes out, for _row_slack_weights.
        //
        // Runs BEFORE _finish_preprocessing, so the "n" warm-up solve -- the one that
        // builds the sparsity, under its own tell_all_changed() -- already sees the
        // enlarged layout. That is what makes the whole sweep share ONE symbolic
        // analysis, the base case included.
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _maybe_prepare_gen_contingency(size_t nb_steps){
            _row_tripped_controllers_.clear();
            _switchable_buses_.clear();
            _pinnable_pq_buses_.clear();
            _row_pv_to_pq_.clear();
            _row_pv_pinned_.clear();
            _row_vm_seed_.clear();
            _pv_pinning_active_ = false;
            _row_slack_gens_off_.clear();
            _gen_contingency_active_ = false;
            // a generator is taken out by the set_contingency_gens mask or by the row's
            // topological action (set_bus -1, see _maybe_resolve_topology): the two
            // axes are read together through _gen_off_in_row (on a ContingencyAnalysis, the
            // generators its contingencies trip). The row's action
            // may also put a base-off generator back (topo_gens_on): its bus turns PV.
            // And it may take out a storage unit that regulates its bus: one controller
            // fewer there too.
            const bool has_gens_on = _has_gens_on();
            if(!_any_gen_off() && !has_gens_on && !_has_regulating_storage_off() && !_voltage_svc_tripped() &&
               !_regulating_hvdc_tripped() && _row_suspended_.empty()){
                // No mask this time. _algo is a member and outlives the compute() that
                // reserved slots for it, so it has to be told the set is empty again --
                // otherwise a bus a PREVIOUS compute() made switchable would keep its Vm
                // unknown + Q equation with nothing pinning them, and silently solve as
                // PQ. (_finish_preprocessing's tell_all_changed() rebuilds the sparsity.)
                _push_switchable_to_algo();
                return;
            }
            _gen_contingency_active_ = true;

            const auto & generators = _grid_model.get_generators();
            const int nb_gen = static_cast<int>(generators.nb());
            const auto & id_me_to_solver = active_layout().id_me_to_solver;
            const Eigen::Index nb_rows = static_cast<Eigen::Index>(nb_steps);

            // ---- the distributed slack, AC and DC alike ---------------------------
            // Which participating machines each row takes out. Needed on both families
            // (DC has a distributed slack too), and the only part of this that applies
            // in DC at all -- see the early return below.
            // the generators each row has out, listed once (see _row_gens_off): what the
            // loops below read, rather than asking _gen_off_in_row for every (row, generator)
            std::vector<std::vector<int> > gens_off(nb_steps);
            for(size_t step = 0; step < nb_steps; ++step) _row_gens_off(step, nb_gen, gens_off[step]);
            _row_slack_gens_off_.assign(nb_steps, std::vector<int>());
            for(size_t step = 0; step < nb_steps; ++step){
                for(int gen_id : gens_off[step]){
                    if(abs(generators.get_newton_slack_weight(gen_id)) < BaseConstants::_tol_equal_float) continue;
                    _row_slack_gens_off_[step].push_back(gen_id);
                }
            }

            // DC knows no PV / PQ distinction: |V| is not a variable there, so nothing
            // is relabelled and no Jacobian slot has to be reserved. The injection
            // correction (SbusPolicy::Vary::fill_row) and the slack re-weighting above
            // are the whole of the DC story.
            if(!_algo.ac_solver_used()){
                _push_switchable_to_algo();  // empty here: nothing is switchable in DC
                return;
            }

            if(!_algo.supports_pv_pinning()){
                std::ostringstream exc_;
                exc_ << algo_name() << ": generator contingencies (" << _gen_trip_api() << ") require a "
                        "Newton-Raphson algorithm (the active algorithm cannot relabel a bus PV -> PQ "
                        "without rebuilding the Jacobian). Use `change_algorithm` to select an NR "
                        "solver (e.g. NR_KLU / NR_SLU), or the DC solver.";
                throw std::runtime_error(exc_.str());
            }

            // ---- 1. the units that are controllers of a voltage-control group
            // A remote controller, or a local one on a bus a group holds, lives in the
            // VoltageControl extension: its Q is an unknown of the Jacobian. The row tells the
            // algorithm it is gone, in a pattern reserved up front (_row_tripped_controllers_).
            // What cannot be done that way leaves the row out of the batch; the steps below skip it.
            const VoltageControlPlan & vc_plan = _grid_model.get_ac_voltage_control_plan();
            const VoltageControlSolverData & vc_ctrl = vc_plan.controllers();
            const std::set<int> & group_buses = vc_plan.group_controlled_buses();
            const std::set<int> & pq_slack = vc_plan.pq_slack_buses();
            std::map<int, int> controller_of_gen, controller_of_storage, controller_of_svc;
            std::map<std::pair<int, int>, int> controller_of_station;  // (hvdc line, side)
            for(int c = 0; c < vc_ctrl.n_controllers(); ++c){
                if(vc_ctrl.kind(c) == VoltageControlSolverData::GEN) controller_of_gen[vc_ctrl.elem_id(c)] = c;
                else if(vc_ctrl.kind(c) == VoltageControlSolverData::STORAGE) controller_of_storage[vc_ctrl.elem_id(c)] = c;
                else if(vc_ctrl.kind(c) == VoltageControlSolverData::SVC) controller_of_svc[vc_ctrl.elem_id(c)] = c;
                else if(vc_ctrl.kind(c) == VoltageControlSolverData::HVDC_SIDE_1) controller_of_station[std::make_pair(vc_ctrl.elem_id(c), 1)] = c;
                else if(vc_ctrl.kind(c) == VoltageControlSolverData::HVDC_SIDE_2) controller_of_station[std::make_pair(vc_ctrl.elem_id(c), 2)] = c;
            }
            const bool can_trip = _algo.supports_tripped_voltage_controllers();
            for(size_t step = 0; step < nb_steps; ++step){
                // (its plan says who is gone)
                if(_moved_controls(step) != nullptr && !_row_is_batch_unsupported(step)) continue;
                std::vector<int> tripped;
                for(int gen_id : gens_off[step]){
                    const auto it = controller_of_gen.find(gen_id);
                    if(it != controller_of_gen.end() && can_trip){
                        tripped.push_back(it->second);
                        continue;
                    }
                    if(it == controller_of_gen.end() && !generators.is_remote_voltage_controller(gen_id)) continue;
                    std::ostringstream msg;
                    msg << "disconnects generator " << gen_id << ", which regulates the voltage of a remote bus or "
                           "stands on a bus a control group holds: the algorithm " << _algo.get_name()
                        << " cannot take a controller out of a row";
                    _mark_row_batch_unsupported(step, msg.str());
                    break;
                }
                // (_check_svc_trips has left out the rows an SVC cannot go from)
                if(!_row_is_batch_unsupported(step)){
                    for(const auto & storage_ctrl : controller_of_storage){
                        if(!_storage_leaves_base_bus(step, storage_ctrl.first)) continue;
                        if(can_trip){
                            tripped.push_back(storage_ctrl.second);
                            continue;
                        }
                        std::ostringstream msg;
                        msg << "disconnects storage unit " << storage_ctrl.first << ", which regulates the voltage of a "
                               "remote bus or stands on a bus a control group holds: the algorithm " << _algo.get_name()
                            << " cannot take a controller out of a row";
                        _mark_row_batch_unsupported(step, msg.str());
                        break;
                    }
                }
                if(!_row_is_batch_unsupported(step)){
                    for(int svc_id : _row_tripped(InjectionTrip::SVC, step)){
                        const auto it = controller_of_svc.find(svc_id);
                        if(it != controller_of_svc.end()) tripped.push_back(it->second);
                    }
                    for(int hvdc_id : _row_tripped(InjectionTrip::HVDC, step)){
                        for(int side = 1; side <= 2; ++side){
                            const auto it = controller_of_station.find(std::make_pair(hvdc_id, side));
                            if(it == controller_of_station.end()) continue;
                            if(can_trip) tripped.push_back(it->second);
                            else {
                                std::ostringstream msg;
                                msg << "disconnects hvdc line " << hvdc_id << ", a station of which regulates the voltage "
                                       "of a remote bus or stands on a bus a control group holds: the algorithm " << _algo.get_name()
                                    << " cannot take a controller out of a row";
                                _mark_row_batch_unsupported(step, msg.str());
                            }
                        }
                    }
                }
                // the ones whose control the row suspends: their reactive power is in its injection
                // (_prepare_regulated_elements, which left out the rows the algorithm cannot do)
                if(!_row_is_batch_unsupported(step) && step < _row_suspended_.size()){
                    for(int c = 0; c < vc_ctrl.n_controllers(); ++c){
                        if(!vc_ctrl.is_held(c) && _suspended_in_row(step, _terminal_of_controller(vc_ctrl.kind(c)), vc_ctrl.elem_id(c))) tripped.push_back(c);
                    }
                }
                if(!_row_is_batch_unsupported(step) && !tripped.empty()){
                    std::sort(tripped.begin(), tripped.end());
                    // a group left with nobody regulating frees its regulated bus: not a slack bus,
                    // whose magnitude nothing would hold any more
                    for(int g = 0; g < vc_ctrl.n_groups(); ++g){
                        if(pq_slack.count(vc_ctrl.reg_bus(g)) == 0) continue;
                        bool someone_left = false, one_tripped = false;
                        for(int c = vc_ctrl.grp_start(g); c < vc_ctrl.grp_start(g) + vc_ctrl.grp_count(g); ++c){
                            if(std::binary_search(tripped.begin(), tripped.end(), c)) one_tripped = true;
                            else if(!vc_ctrl.is_held(c)) someone_left = true;
                        }
                        if(!one_tripped || someone_left) continue;
                        std::ostringstream msg;
                        msg << "leaves no unit to regulate a slack bus (solver bus " << vc_ctrl.reg_bus(g)
                            << "), which a control group holds: that bus' magnitude cannot be freed by the batch for now";
                        _mark_row_batch_unsupported(step, msg.str());
                        break;
                    }
                }
                if(_row_is_batch_unsupported(step)) gens_off[step].clear();
                else if(!tripped.empty()){
                    if(_row_tripped_controllers_.empty()) _row_tripped_controllers_.assign(nb_steps, std::vector<int>());
                    _row_tripped_controllers_[step].swap(tripped);
                }
            }

            // ---- 2. which bus does each local voltage controller pin? --------------
            // -1 for a generator that pins nothing (disconnected, not regulating,
            // regulating remotely, or "pseudo off" when that rule is active).
            std::vector<int> pinned_bus_of_gen(nb_gen, -1);
            std::map<int, std::vector<int> > gens_of_bus;  // solver bus -> its local controllers
            for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
                if(!generators.is_local_voltage_controller(gen_id)) continue;
                if(controller_of_gen.count(gen_id) > 0) continue;  // a group holds its bus, not the PV path
                const int bus_id_me = generators.get_bus_id()(gen_id).cast_int();
                if(bus_id_me == BaseConstants::_deactivated_bus_id) continue;
                const int bus_solver = id_me_to_solver[bus_id_me].cast_int();
                if(bus_solver == BaseConstants::_deactivated_bus_id) continue;
                pinned_bus_of_gen[gen_id] = bus_solver;
                gens_of_bus[bus_solver].push_back(gen_id);
            }

            // ... and the storage units regulating their bus, which pin it the same way (one a
            // group holds is a controller, step 1). No row places one (refused by
            // _maybe_resolve_topology): a row only takes one out.
            const auto & storages = _grid_model.get_storages();
            std::map<int, std::vector<int> > storages_of_bus;  // solver bus -> its regulating storage units
            for(int storage_id = 0; storage_id < static_cast<int>(storages.nb()); ++storage_id){
                if(!storages.is_local_voltage_controller(storage_id)) continue;
                if(controller_of_storage.count(storage_id) > 0) continue;
                const int bus_id_me = storages.get_bus_id()(storage_id).cast_int();
                if(bus_id_me == BaseConstants::_deactivated_bus_id) continue;
                const int bus_solver = id_me_to_solver[bus_id_me].cast_int();
                if(bus_solver == BaseConstants::_deactivated_bus_id) continue;
                storages_of_bus[bus_solver].push_back(storage_id);
            }

            // ... and the converter stations holding their own bus through the PV path (one a
            // group holds is a controller, step 1)
            const auto & hvdc_lines = _grid_model.get_dclines();
            std::map<int, std::vector<std::pair<int, int> > > stations_of_bus;  // solver bus -> its regulating stations (line, side)
            std::vector<std::vector<std::pair<int, int> > > pv_stations_of_line(static_cast<size_t>(hvdc_lines.nb()));  // (side, bus)
            for(int hvdc_id = 0; hvdc_id < static_cast<int>(hvdc_lines.nb()); ++hvdc_id){
                if(!hvdc_lines.get_status_global()[static_cast<size_t>(hvdc_id)]) continue;
                for(int side = 1; side <= 2; ++side){
                    if(!hvdc_lines.station_is_local_voltage_controller(hvdc_id, side)) continue;
                    if(controller_of_station.count(std::make_pair(hvdc_id, side)) > 0) continue;
                    const int bus_id_me = hvdc_lines.get_station_bus(hvdc_id, side).cast_int();
                    if(bus_id_me == BaseConstants::_deactivated_bus_id) continue;
                    const int bus_solver = id_me_to_solver[bus_id_me].cast_int();
                    if(bus_solver == BaseConstants::_deactivated_bus_id) continue;
                    stations_of_bus[bus_solver].push_back(std::make_pair(hvdc_id, side));
                    pv_stations_of_line[static_cast<size_t>(hvdc_id)].push_back(std::make_pair(side, bus_solver));
                }
            }

            // ---- 3. per row: the buses that lose EVERY one of their controllers ----
            // Only a bus one of whose controllers the row takes out can: the buses of the
            // generators it has out and of the storage units it takes off, in ascending order
            _row_pv_to_pq_.assign(nb_steps, std::vector<int>());
            std::vector<int> candidate_buses;
            for(Eigen::Index step = 0; step < nb_rows; ++step){
                candidate_buses.clear();
                if(_row_is_batch_unsupported(static_cast<size_t>(step))) continue;
                for(int gen_id : gens_off[static_cast<size_t>(step)]){
                    if(pinned_bus_of_gen[gen_id] >= 0) candidate_buses.push_back(pinned_bus_of_gen[gen_id]);
                }
                // (a unit whose control the row suspends holds its bus no more than one it takes out)
                const auto gen_gone = [this, step](int gen_id){
                    return _gen_off_in_row(static_cast<size_t>(step), gen_id) ||
                           _suspended_in_row(static_cast<size_t>(step), TerminalKind::GEN, gen_id); };
                const auto storage_gone = [this, step](int storage_id){
                    return _storage_leaves_base_bus(static_cast<size_t>(step), storage_id) ||
                           _suspended_in_row(static_cast<size_t>(step), TerminalKind::STORAGE, storage_id); };
                if(static_cast<size_t>(step) < _row_suspended_.size()){
                    for(const auto & unit : _row_suspended_[static_cast<size_t>(step)]){
                        if(unit.first == TerminalKind::GEN && pinned_bus_of_gen[unit.second] >= 0) candidate_buses.push_back(pinned_bus_of_gen[unit.second]);
                        if(unit.first != TerminalKind::HVDC_SIDE_1 && unit.first != TerminalKind::HVDC_SIDE_2) continue;
                        for(const auto & side_and_bus : pv_stations_of_line[static_cast<size_t>(unit.second)]){
                            if((side_and_bus.first == 1) == (unit.first == TerminalKind::HVDC_SIDE_1)) candidate_buses.push_back(side_and_bus.second);
                        }
                    }
                }
                for(const auto & bus_storages : storages_of_bus){
                    for(int storage_id : bus_storages.second){
                        if(storage_gone(storage_id)){
                            candidate_buses.push_back(bus_storages.first);
                            break;
                        }
                    }
                }
                for(int hvdc_id : _row_tripped(InjectionTrip::HVDC, static_cast<size_t>(step))){
                    for(const auto & side_and_bus : pv_stations_of_line[static_cast<size_t>(hvdc_id)]) candidate_buses.push_back(side_and_bus.second);
                }
                std::sort(candidate_buses.begin(), candidate_buses.end());
                candidate_buses.erase(std::unique(candidate_buses.begin(), candidate_buses.end()), candidate_buses.end());
                for(int bus_solver : candidate_buses){
                    bool all_off = true;
                    const auto bus_gens = gens_of_bus.find(bus_solver);
                    if(bus_gens != gens_of_bus.end()){
                        for(int gen_id : bus_gens->second){
                            if(!gen_gone(gen_id)){
                                all_off = false;
                                break;
                            }
                        }
                    }
                    const auto bus_storages = storages_of_bus.find(bus_solver);
                    if(all_off && bus_storages != storages_of_bus.end()){
                        for(int storage_id : bus_storages->second){
                            if(!storage_gone(storage_id)){
                                all_off = false;
                                break;
                            }
                        }
                    }
                    const auto bus_stations = stations_of_bus.find(bus_solver);
                    if(all_off && bus_stations != stations_of_bus.end()){
                        for(const auto & hvdc_and_side : bus_stations->second){
                            if(!_hvdc_off_in_row(static_cast<size_t>(step), hvdc_and_side.first) &&
                               !_suspended_in_row(static_cast<size_t>(step), hvdc_and_side.second == 1 ? TerminalKind::HVDC_SIDE_1 : TerminalKind::HVDC_SIDE_2,
                                                  hvdc_and_side.first)){
                                all_off = false;
                                break;
                            }
                        }
                    }
                    if(all_off) _row_pv_to_pq_[static_cast<size_t>(step)].push_back(bus_solver);
                }
            }

            // ---- 3b. per row: the buses a reactivated generator pins ----------------
            // A base-off generator the row puts back on its bus (a bus of the layout,
            // see _maybe_resolve_topology) regulating that bus locally makes it PV for
            // the row. A base-PQ bus already owns a Vm unknown and a Q equation, so
            // nothing is reserved: the row pins its Q row (set_pv_pinned_buses) and
            // seeds |V| there at the set-point (_row_vm_seed_). A base-PV bus stays PV
            // through it, held by the controllers the row leaves there -- provided they
            // ask the same magnitude -- or, when the row takes them all off, at the
            // incoming set-point.
            std::vector<std::set<int> > extra_pv(nb_steps);
            _row_vm_seed_.assign(nb_steps, std::vector<std::pair<int, real_type> >());
            // the magnitude a generator asks in a row: the row's own (modify_gen_v) or
            // the grid's
            auto gen_vm_in_row = [&](size_t step, int gen_id){
                const real_type own = _gen_target_vm_in_row(step, gen_id);
                return std::isfinite(own) ? own : generators.get_target_vm_pu(gen_id);
            };
            if(has_gens_on){
                // the angle reference: the one bus without its angle unknown. The other slack
                // buses are ordinary pv / pq buses (a slot of the active power balancing,
                // nothing more), which a row may pin PV like any other
                const int ref_solver = active_layout().slack_bus_id_solver.size() > 0 ?
                                       active_layout().slack_bus_id_solver[0].cast_int() : -1;
                const auto & topo_gens_on = _topo_gens_on_rows();
                for(size_t step = 0; step < nb_steps && step < topo_gens_on.size(); ++step){
                    if(_row_is_batch_unsupported(step)) continue;
                    std::vector<int> & to_pq = _row_pv_to_pq_[step];
                    // what the batch cannot do with this row's generators (_refuse_row_topo:
                    // raises, or leaves the row out -- it then pins and seeds nothing)
                    std::string refusal;
                    for(const auto & gen_on : topo_gens_on[step]){
                        const int gen_id = gen_on.gen_id;
                        const int bus_solver = gen_on.bus_solver;
                        if(!generators.would_be_local_voltage_controller(gen_id) || _suspended_in_row(step, TerminalKind::GEN, gen_id)){
                            // does not regulate, an injection: the bus keeps its label
                            continue;
                        }
                        // held by a group in this row, wherever it regulates
                        if(_moved_controls(step) != nullptr && controller_of_gen.count(gen_id) > 0) continue;
                        const int bus_me = gen_on.bus_me;
                        if(group_buses.find(bus_me) != group_buses.end()){
                            std::ostringstream exc_;
                            exc_ << algo_name() << "::set_topo_actions: the action of row " << step
                                 << " reactivates generator " << gen_id << " on a bus whose voltage a control "
                                    "group holds: not supported yet.";
                            refusal = exc_.str();
                            break;
                        }
                        if(bus_solver == ref_solver){
                            std::ostringstream exc_;
                            exc_ << algo_name() << "::set_topo_actions: the action of row " << step
                                 << " reactivates generator " << gen_id << " on the angle reference bus: "
                                    "not supported yet.";
                            refusal = exc_.str();
                            break;
                        }
                        // the magnitude this generator asks of the bus
                        const real_type vm = gen_vm_in_row(step, gen_id);
                        const auto base_gens = gens_of_bus.find(bus_solver);
                        const auto base_storages = storages_of_bus.find(bus_solver);
                        const bool base_pv = base_gens != gens_of_bus.end() || base_storages != storages_of_bus.end();
                        if(base_pv){
                            // a base-PV bus: kept PV whatever the row does to its own
                            // controllers. The first one the row leaves there holds it
                            // (they agree among themselves, _row_gen_v_conflicts), a
                            // generator or else a regulating storage unit; one the row
                            // takes off or moves away holds nothing.
                            std::vector<int>::iterator it = std::find(to_pq.begin(), to_pq.end(), bus_solver);
                            if(it != to_pq.end()) to_pq.erase(it);
                            const char * holder_kind = "generator";
                            int holder = -1;
                            real_type bus_vm = 0.;
                            if(base_gens != gens_of_bus.end()){
                                for(int other : base_gens->second){
                                    if(_gen_off_in_row(step, other) || _suspended_in_row(step, TerminalKind::GEN, other)) continue;
                                    holder = other;
                                    bus_vm = gen_vm_in_row(step, other);
                                    break;
                                }
                            }
                            if(holder < 0 && base_storages != storages_of_bus.end()){
                                for(int storage_id : base_storages->second){
                                    if(_storage_leaves_base_bus(step, storage_id) ||
                                       _suspended_in_row(step, TerminalKind::STORAGE, storage_id)) continue;
                                    holder_kind = "storage unit";
                                    holder = storage_id;
                                    bus_vm = storages.get_target_vm_pu(storage_id);
                                    break;
                                }
                            }
                            if(holder >= 0){
                                if(std::abs(bus_vm - vm) > BaseConstants::_tol_equal_float){
                                    std::ostringstream exc_;
                                    exc_ << algo_name() << "::set_topo_actions: the action of row " << step
                                         << " reactivates generator " << gen_id << " (set-point " << vm
                                         << " pu) on a bus " << holder_kind << " " << holder << " holds at " << bus_vm
                                         << " pu. A bus has one magnitude: give them the same set-point.";
                                    refusal = exc_.str();
                                    break;
                                }
                                continue;
                            }
                        }
                        // a bus nothing else holds in this row: at this magnitude. A
                        // base-PQ bus turns PV for the row; a base-PV bus whose own
                        // controllers the row all takes off is pinned already (kept off
                        // to_pq above), only its |V| is seeded
                        bool seeded = false;
                        for(const auto & seed : _row_vm_seed_[step]){
                            if(seed.first != bus_solver) continue;
                            seeded = true;
                            if(std::abs(seed.second - vm) > BaseConstants::_tol_equal_float){
                                std::ostringstream exc_;
                                exc_ << algo_name() << "::set_topo_actions: the action of row " << step
                                     << " reactivates two generators on one bus with different set-points ("
                                     << seed.second << " and " << vm << " pu). A bus has one magnitude.";
                                refusal = exc_.str();
                                break;
                            }
                        }
                        if(!refusal.empty()) break;
                        if(!seeded) _row_vm_seed_[step].push_back(std::make_pair(bus_solver, vm));
                        if(!base_pv) extra_pv[step].insert(bus_solver);
                    }
                    if(!refusal.empty()){
                        _refuse_row_topo(step, refusal);
                        _row_vm_seed_[step].clear();
                        extra_pv[step].clear();
                    }
                }
            }

            // ---- 3c. the union, and each row's pinned set ---------------------------
            std::set<int> switchable;
            for(size_t step = 0; step < nb_steps; ++step) switchable.insert(_row_pv_to_pq_[step].begin(), _row_pv_to_pq_[step].end());
            _switchable_buses_.assign(switchable.begin(), switchable.end());  // sorted (std::set)
            std::set<int> pinnable_pq;
            for(size_t step = 0; step < nb_steps; ++step) pinnable_pq.insert(extra_pv[step].begin(), extra_pv[step].end());
            _pinnable_pq_buses_.assign(pinnable_pq.begin(), pinnable_pq.end());  // sorted (std::set)
            _row_pv_pinned_.assign(nb_steps, std::vector<int>());
            for(size_t step = 0; step < nb_steps; ++step){
                std::vector<int> & pinned = _row_pv_pinned_[step];
                std::sort(_row_pv_to_pq_[step].begin(), _row_pv_to_pq_[step].end());
                std::set_difference(_switchable_buses_.begin(), _switchable_buses_.end(),
                                    _row_pv_to_pq_[step].begin(), _row_pv_to_pq_[step].end(), std::back_inserter(pinned));
                pinned.insert(pinned.end(), extra_pv[step].begin(), extra_pv[step].end());
                std::sort(pinned.begin(), pinned.end());
                if(pinned != _switchable_buses_) _pv_pinning_active_ = true;
            }
            if(!_switchable_buses_.empty()) _pv_pinning_active_ = true;

            // ---- 4. reserve the Jacobian slots, and start pinned ------------------
            _push_switchable_to_algo();
        }

        // what the loads, shunts, static generators and storage units row i's contingency trips take out
        // of the balance, as power LOST (generator convention): their injection, each counted
        // once, where it stood in the base grid (the slack pre-pass' term (e))
        real_type _row_trip_lost_mw(size_t i) const {
            real_type lost = 0.;
            const auto & loads = _grid_model.get_loads();
            for(int load_id : _row_tripped_loads(i)){
                if(!loads.get_status()[static_cast<size_t>(load_id)]) continue;
                if(loads.get_bus_id()(load_id).cast_int() == BaseConstants::_deactivated_bus_id) continue;
                lost -= _load_target_p_in_row(i, load_id);
            }
            const auto & shunts = _grid_model.get_shunts();
            for(int shunt_id : _row_tripped_shunts(i)){
                if(!shunts.get_status()[static_cast<size_t>(shunt_id)]) continue;
                if(shunts.get_bus_id()(shunt_id).cast_int() == BaseConstants::_deactivated_bus_id) continue;
                lost -= shunts.get_target_p()(shunt_id);
            }
            const auto & sgens = _grid_model.get_static_generators();
            for(int sgen_id : _row_tripped_sgens(i)){
                if(!sgens.get_status()[static_cast<size_t>(sgen_id)]) continue;
                if(sgens.get_bus_id()(sgen_id).cast_int() == BaseConstants::_deactivated_bus_id) continue;
                lost += _sgen_target_p_in_row(i, sgen_id);
            }
            const auto & storages = _grid_model.get_storages();
            for(int storage_id : _row_tripped(InjectionTrip::STORAGE, i)){
                if(!storages.get_status()[static_cast<size_t>(storage_id)]) continue;
                if(storages.get_bus_id()(storage_id).cast_int() == BaseConstants::_deactivated_bus_id) continue;
                lost -= storages.get_target_p()(storage_id);
            }
            // both stations of a tripped line, as they stood in the base grid
            const auto & hvdc_lines = _grid_model.get_dclines();
            for(int hvdc_id : _row_tripped(InjectionTrip::HVDC, i)){
                if(!hvdc_lines.get_status_global()[static_cast<size_t>(hvdc_id)]) continue;
                lost += slack_redistribution::sum_hvdc_station_setpoints_if(
                    hvdc_lines, [](int){ return true; }, [hvdc_id](int line){ return line != hvdc_id; });
            }
            return lost;
        }

        // A transformer a row gives parameters of its own (ScenarioSweep set_trafo_parameters)
        // must not be one whose taps an outer loop of the algorithm moves: the
        // TransformerVoltageControl / PhaseControl loops (and the Newton's BranchControl
        // they act through) stamp its block at a new tap from the GRID's parameters
        // (TrafoContainer::pi_block_at), patching Ybus by the difference with what they
        // believe is stamped there, so they would undo the row's values. Such a row is left
        // out of the batch (_mark_row_batch_unsupported), as a regulating shunt a row trips is.
        void _check_trafo_param_rows(size_t nb_steps){
            if(_row_branch_models_.empty() || !_algo.supports_outer_loops()) return;
            bool ratio_loop = false, phase_loop = false;
            for(const auto & loop : _grid_model.get_outer_loops()){
                if(loop == nullptr) continue;
                if(loop->name() == "TransformerVoltageControl") ratio_loop = true;
                if(loop->name() == "PhaseControl") phase_loop = true;
            }
            if(!ratio_loop && !phase_loop) return;
            const TrafoContainer & trafos = _grid_model.get_trafos();
            const TapChangers & ratio_taps = trafos.get_tap_changers(false);
            const TapChangers & phase_taps = trafos.get_tap_changers(true);
            const int nb_lines = static_cast<int>(n_line_);
            for(size_t row = 0; row < nb_steps && row < _row_branch_models_.size(); ++row){
                for(const BranchRowModel & m : _row_branch_models_[row]){
                    if(m.branch_id < nb_lines) continue;
                    const int t = m.branch_id - nb_lines;
                    const bool by_ratio = ratio_loop && t < ratio_taps.nb() && ratio_taps.has(t) && ratio_taps.regulating(t);
                    const bool by_phase = phase_loop && t < phase_taps.nb() && phase_taps.has(t) && phase_taps.regulating(t);
                    if(!by_ratio && !by_phase) continue;
                    std::ostringstream msg;
                    msg << "gives transformer " << t << " parameters of its own, with an algorithm running outer "
                           "loops (" << _algo.get_name() << "): the " << (by_ratio ? "TransformerVoltageControl" : "PhaseControl")
                        << " loop moves its taps from the grid's parameters and does not support a row changing them yet";
                    _mark_row_batch_unsupported(row, msg.str());
                    break;
                }
            }
        }

        // The weights a row gives units of its own (ScenarioSweep set_gen_slack_weights /
        // set_storage_slack_weights), checked once the layout and the rows' topological
        // actions and generator contingencies are known. Which buses share the slack is
        // the grid's, fixed for the batch -- the AC Newton's slack column has an entry
        // only there (the DC is held to the same contract) -- so a positive weight to a
        // unit on another bus is refused, as is one to a unit the row's action places
        // somewhere (set_topo_actions refuses that of a grid participant). The bounded
        // redistribution pre-pass shares with the row's weights (_apply_row_slack_weights).
        // Under outer loops the DistributedSlack loop shares the slack, with the row's
        // weights (OuterRowView::Units::slack_weight), but the buses its Newton share uses
        // are reserved once for the batch, from the units that can join the grid's slack
        // (DistributedSlackLoop::_declare, on can_join alone: one joining with a weight of 0
        // holds its place): a positive weight is refused to any other.
        void _check_slack_weight_rows(size_t nb_steps){
            if(_gen_slack_weights_.empty() && _storage_slack_weights_.empty()) return;
            if(_algo.supports_outer_loops()){
                const auto check_outer = [&](const SlackWeightTable & table, const char * what, const char * setter,
                                             const std::vector<bool> & status,
                                             const std::function<bool(int)> & can_join,
                                             const std::function<bool(size_t, int)> & placed,
                                             const std::function<bool(size_t, int)> & off){
                    for(size_t row = 0; row < nb_steps; ++row){
                        if(!table.has_row(row)) continue;
                        for(size_t col = 0; col < table.ids.size(); ++col){
                            const int el_id = table.ids[col];
                            const real_type w = table.w(static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(col));
                            if(!(w >= BaseConstants::_tol_equal_float)) continue;  // NaN, or out of the slack
                            std::ostringstream exc_;
                            if(placed(row, el_id)){
                                exc_ << algo_name() << "::" << setter << ": row " << row << " gives " << what << " " << el_id
                                     << " a slack weight, and its topological action places that unit on a bus: the slack set "
                                        "would change with the row, not supported.";
                                throw std::invalid_argument(exc_.str());
                            }
                            // a unit the row disconnects takes no share, under the DistributedSlack loop too
                            if(!status[static_cast<size_t>(el_id)] || off(row, el_id)) continue;
                            if(can_join(el_id)) continue;
                            exc_ << algo_name() << "::" << setter << ": row " << row << " gives " << what << " " << el_id
                                 << " a slack weight, but it takes no part in the grid's distributed slack, with an algorithm "
                                    "running outer loops (" << _algo.get_name() << "): the units sharing the slack are reserved "
                                    "once for the batch. Let that unit join the grid's slack (set_gen_can_join_slack / "
                                    "set_storage_can_join_slack) and give it 0 in the rows where it should take no share.";
                            throw std::invalid_argument(exc_.str());
                        }
                    }
                };
                const auto & gens = _grid_model.get_generators();
                const auto & stos = _grid_model.get_storages();
                check_outer(_gen_slack_weights_, "generator", "set_gen_slack_weights", gens.get_status(),
                            [&gens](int gen_id){ return gens.get_can_join_slack(gen_id); },
                            [this](size_t row, int gen_id){ return this->_gen_placed_in_row(row, gen_id); },
                            [this](size_t row, int gen_id){ return this->_gen_off_in_row(row, gen_id); });
                check_outer(_storage_slack_weights_, "storage unit", "set_storage_slack_weights", stos.get_status(),
                            [&stos](int storage_id){ return stos.get_can_join_slack(storage_id); },
                            [this](size_t row, int storage_id){ return this->_storage_placed_in_row(row, storage_id); },
                            [this](size_t row, int storage_id){ return this->_storage_leaves_base_bus(row, storage_id); });
                return;
            }
            const SolverBusLayout & layout = active_layout();
            const SolverBusIdVect & me_to_solver = layout.id_me_to_solver;
            std::vector<char> slack_bus(static_cast<size_t>(layout.slack_weights.size()), 0);
            for(size_t k = 0; k < layout.slack_bus_id_solver.size(); ++k){
                const int b = layout.slack_bus_id_solver[static_cast<int>(k)].cast_int();
                if(b >= 0 && static_cast<size_t>(b) < slack_bus.size()) slack_bus[static_cast<size_t>(b)] = 1;
            }
            const auto check_family = [&](const SlackWeightTable & table, const char * what, const char * setter,
                                          const std::vector<bool> & status, const GlobalBusIdVect & buses,
                                          const std::function<bool(size_t, int)> & placed,
                                          const std::function<bool(size_t, int)> & off){
                for(size_t row = 0; row < nb_steps; ++row){
                    if(!table.has_row(row)) continue;
                    for(size_t col = 0; col < table.ids.size(); ++col){
                        const int el_id = table.ids[col];
                        const real_type w = table.w(static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(col));
                        if(!(w >= BaseConstants::_tol_equal_float)) continue;  // NaN, or out of the slack
                        if(placed(row, el_id)){
                            std::ostringstream exc_;
                            exc_ << algo_name() << "::" << setter << ": row " << row << " gives " << what << " " << el_id
                                 << " a slack weight, and its topological action places that unit on a bus: the slack set "
                                    "would change with the row, not supported.";
                            throw std::invalid_argument(exc_.str());
                        }
                        if(!status[static_cast<size_t>(el_id)] || off(row, el_id)) continue;  // takes no share
                        const int bus_me = buses(el_id).cast_int();
                        if(bus_me == BaseConstants::_deactivated_bus_id) continue;
                        const int bus_solver = me_to_solver[bus_me].cast_int();
                        if(bus_solver == BaseConstants::_deactivated_bus_id) continue;  // outside the solved grid
                        if(bus_solver >= 0 && static_cast<size_t>(bus_solver) < slack_bus.size() &&
                           slack_bus[static_cast<size_t>(bus_solver)]) continue;
                        std::ostringstream exc_;
                        exc_ << algo_name() << "::" << setter << ": row " << row << " gives " << what << " " << el_id
                             << " a slack weight, but it stands on bus " << bus_me << ", where no unit takes part in "
                                "the grid's distributed slack. The buses sharing the slack are fixed for the batch: make "
                                "that unit join the grid's slack (set_gen_can_join_slack / set_storage_can_join_slack) "
                                "and give it 0 in the rows where it should take no share.";
                        throw std::invalid_argument(exc_.str());
                    }
                }
            };
            const auto & generators = _grid_model.get_generators();
            check_family(_gen_slack_weights_, "generator", "set_gen_slack_weights",
                         generators.get_status(), generators.get_bus_id(),
                         [this](size_t row, int gen_id){ return this->_gen_placed_in_row(row, gen_id); },
                         [this](size_t row, int gen_id){ return this->_gen_off_in_row(row, gen_id); });
            const auto & storages = _grid_model.get_storages();
            check_family(_storage_slack_weights_, "storage unit", "set_storage_slack_weights",
                         storages.get_status(), storages.get_bus_id(),
                         [this](size_t row, int storage_id){ return this->_storage_placed_in_row(row, storage_id); },
                         [this](size_t row, int storage_id){ return this->_storage_leaves_base_bus(row, storage_id); });
        }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _storage_placed_in_row(size_t i, int storage_id) const {
            if(i >= sbus_policy_.topo_storages_on.size()) return false;
            for(const auto & storage_bus : sbus_policy_.topo_storages_on[i]) if(storage_bus.first == storage_id) return true;
            return false;
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        bool _storage_placed_in_row(size_t, int) const { return false; }

        // ----- what the units regulate: an element, which a row may trip or move -------------
        // A one-off solve follows it: the regulated bus is the one the element is on, and the
        // control is suspended while it has none (see RegulatedElements). A row suspends it too
        // (_row_suspended_), and a row whose action moves the element, or the unit, has a voltage
        // control of its own (_moved_controls_).
        struct RemoteRegulation {
            TerminalKind unit;   // GEN, STORAGE, SVC, HVDC_SIDE_1 / _2, SHUNT, or TRAFO_SIDE_1 for a ratio tap changer
            int unit_id;
            int unit_bus;        // grid id, -1 for a tap changer (on two buses)
            bool is_on;          // else suspended: it regulates in the rows that bring its element back
            TerminalKind kind;   // what it regulates
            int el_id;
            int el_bus;          // the bus of it, grid id (-1: none)
            real_type target_vm; // pu
            bool is_monitor;     // an SVC with a standby automaton, which reads that voltage
        };
        // the units that regulate another element, or would: all but the ones off, or whose
        // regulation nobody reads in this batch (the taps and sections without their outer loop)
        std::vector<RemoteRegulation> _remote_regulations() const {
            std::vector<RemoteRegulation> res;
            const auto add = [&res](TerminalKind unit, int unit_id, int unit_bus, const RegulatedElements & regulation,
                                    real_type target_vm, bool is_monitor = false){
                res.push_back(RemoteRegulation{unit, unit_id, unit_bus, regulation.is_on(unit_id),
                                               regulation.kind(unit_id), regulation.id(unit_id), regulation.remote_bus(unit_id),
                                               target_vm, is_monitor});
            };
            const auto & gens = _grid_model.get_generators();
            for(const int gen_id : gens.get_regulation().remote_units()){
                // (one off in the base grid may be put back by an action, with its regulator)
                if(gens.is_regulator_asked(gen_id)) add(TerminalKind::GEN, gen_id, gens.get_bus_id()(gen_id).cast_int(), gens.get_regulation(), gens.get_target_vm_pu(gen_id));
            }
            const auto & storages = _grid_model.get_storages();
            for(const int storage_id : storages.get_regulation().remote_units()){
                // (one off is not put back: a row that places a regulating storage unit is refused)
                if(storages.get_status(storage_id) && storages.is_regulator_asked(storage_id)){
                    add(TerminalKind::STORAGE, storage_id, storages.get_bus_id()(storage_id).cast_int(), storages.get_regulation(), storages.get_target_vm_pu(storage_id));
                }
            }
            for(const int side : {1, 2}){
                const auto & stations = _grid_model.get_dclines().get_stations(side);
                for(const int hvdc_id : stations.get_regulation().remote_units()){
                    if(!stations.get_status(hvdc_id) || !stations.is_regulator_asked(hvdc_id)) continue;
                    add(side == 1 ? TerminalKind::HVDC_SIDE_1 : TerminalKind::HVDC_SIDE_2, hvdc_id,
                        stations.get_bus_id()(hvdc_id).cast_int(), stations.get_regulation(), stations.get_target_vm_pu(hvdc_id));
                }
            }
            const auto & svcs = _grid_model.get_svcs();
            for(const int svc_id : svcs.get_regulation().remote_units()){
                if(svcs.get_status(svc_id) && (svcs.is_regulator_asked(svc_id) || svcs.get_standby(svc_id))){
                    add(TerminalKind::SVC, svc_id, svcs.get_bus_id()(svc_id).cast_int(), svcs.get_regulation(), svcs.get_target_vm_pu(svc_id),
                        svcs.get_standby(svc_id));
                }
            }
            if(!_algo.supports_outer_loops()) return res;
            bool ratio_loop = false, shunt_loop = false;
            _tap_and_shunt_loops(ratio_loop, shunt_loop);
            const auto & shunts = _grid_model.get_shunts();
            const RegulatedElements & sections = shunts.get_section_regulation();
            for(const int shunt_id : sections.remote_units()){
                if(shunt_loop && shunts.get_status(shunt_id) && sections.is_asked(shunt_id)){
                    add(TerminalKind::SHUNT, shunt_id, shunts.get_bus_id()(shunt_id).cast_int(), sections, shunts.get_section_target_vm_pu(shunt_id));
                }
            }
            const TapChangers & tap_changers = _grid_model.get_trafos().get_tap_changers(false);
            const RegulatedElements & taps = tap_changers.voltage_regulation();
            for(const int trafo_id : taps.remote_units()){
                if(ratio_loop && taps.is_asked(trafo_id)) add(TerminalKind::TRAFO_SIDE_1, trafo_id, BaseConstants::_deactivated_bus_id, taps, tap_changers.target(trafo_id));
            }
            return res;
        }
        // the units whose voltage control row i suspends (null: none), and whether that one is
        const std::vector<std::pair<TerminalKind, int> > * _row_suspended(size_t i) const {
            return i < _row_suspended_.size() && !_row_suspended_[i].empty() ? &_row_suspended_[i] : nullptr;
        }
        bool _suspended_in_row(size_t i, TerminalKind unit, int el_id) const {
            const auto * units = _row_suspended(i);
            return units != nullptr && std::binary_search(units->begin(), units->end(), std::make_pair(unit, el_id));
        }
        static TerminalKind _terminal_of_controller(int kind) {
            switch(kind){
                case VoltageControlSolverData::GEN: return TerminalKind::GEN;
                case VoltageControlSolverData::STORAGE: return TerminalKind::STORAGE;
                case VoltageControlSolverData::SVC: return TerminalKind::SVC;
                case VoltageControlSolverData::HVDC_SIDE_1: return TerminalKind::HVDC_SIDE_1;
                default: return TerminalKind::HVDC_SIDE_2;
            }
        }
        // the solver bus a frozen machine would regulate, released, in row i (-1: none)
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        int _regulated_bus_in_row(size_t i, const gen_pv_release_check::GenPvReleaseEntry & entry) const {
            const RegulatedElements & regulation =
                entry.el_type == ViolationElementType::GENERATOR ? _grid_model.get_generators().get_regulation() :
                entry.el_type == ViolationElementType::SVC ? _grid_model.get_svcs().get_regulation() :
                                                             _grid_model.get_dclines().get_stations(entry.side).get_regulation();
            if(!regulation.is_remote(entry.gen_id)) return entry.reg_bus_solver;
            int row_bus = BaseConstants::_deactivated_bus_id;
            if(_terminal_moved_in_row(i, regulation.kind(entry.gen_id), regulation.id(entry.gen_id), row_bus)){
                return row_bus < 0 ? row_bus : active_layout().id_me_to_solver[row_bus].cast_int();
            }
            return _terminal_tripped_in_row(i, regulation.kind(entry.gen_id), regulation.id(entry.gen_id)) ?
                   BaseConstants::_deactivated_bus_id : entry.reg_bus_solver;
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        int _regulated_bus_in_row(size_t, const gen_pv_release_check::GenPvReleaseEntry & entry) const { return entry.reg_bus_solver; }
        // whether that controller of the voltage-control plan holds nothing in row i: tripped, its
        // control suspended, or cut off from the main component
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _controller_out_in_row(size_t i, const VoltageControlSolverData & ctrl, int c) const {
            if(ctrl.is_held(c)) return true;
            const TerminalKind unit = _terminal_of_controller(ctrl.kind(c));
            if(_terminal_tripped_in_row(i, unit, ctrl.elem_id(c)) || _suspended_in_row(i, unit, ctrl.elem_id(c))) return true;
            const std::vector<int> * masked = _row_masked_ids(i);
            return masked != nullptr && std::binary_search(masked->begin(), masked->end(), ctrl.bus(c));
        }
        // The controllers of a group share its reactive power by keys taken once from the base grid, and
        // a unit that does not regulate counts in the key of its bus (see VoltageControlPlan). A row
        // that takes such a unit out, or that makes one by suspending a control, changes the key of a
        // bus against those of the other buses of the group: left out of the batch.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _check_group_shares(size_t nb_steps) {
            if(!_algo.ac_solver_used()) return;
            const VoltageControlSolverData & ctrl = active_layout().voltage_control.controllers();
            // the buses of the groups that stand on several
            std::map<int, std::vector<int> > groups_of_bus;  // solver bus -> such groups
            for(int g = 0; g < ctrl.n_groups(); ++g){
                std::set<int> buses;
                for(int c = ctrl.grp_start(g); c < ctrl.grp_start(g) + ctrl.grp_count(g); ++c) if(!ctrl.is_held(c)) buses.insert(ctrl.bus(c));
                if(buses.size() > 1) for(int b : buses) groups_of_bus[b].push_back(g);
            }
            if(groups_of_bus.empty()) return;
            // the units there, and whether they regulate
            struct Unit { TerminalKind kind; int el_id; int bus; bool is_ctrl; };
            std::vector<Unit> units;
            std::set<std::pair<TerminalKind, int> > controllers;
            for(int c = 0; c < ctrl.n_controllers(); ++c){
                if(!ctrl.is_held(c)) controllers.insert(std::make_pair(_terminal_of_controller(ctrl.kind(c)), ctrl.elem_id(c)));
            }
            const SolverBusIdVect & me_to_solver = active_layout().id_me_to_solver;
            const auto add_all = [&](TerminalKind kind, const auto & container){
                for(int el_id = 0; el_id < static_cast<int>(container.nb()); ++el_id){
                    const int bus_me = container.get_bus_id()(el_id).cast_int();
                    if(!container.get_status(el_id) || bus_me < 0) continue;
                    const int bus = me_to_solver[bus_me].cast_int();
                    if(groups_of_bus.count(bus) == 0) continue;
                    units.push_back(Unit{kind, el_id, bus, controllers.count(std::make_pair(kind, el_id)) > 0});
                }
            };
            add_all(TerminalKind::GEN, _grid_model.get_generators());
            add_all(TerminalKind::STORAGE, _grid_model.get_storages());
            add_all(TerminalKind::SVC, _grid_model.get_svcs());
            add_all(TerminalKind::HVDC_SIDE_1, _grid_model.get_dclines().get_stations_side_1());
            add_all(TerminalKind::HVDC_SIDE_2, _grid_model.get_dclines().get_stations_side_2());
            for(size_t row = 0; row < nb_steps; ++row){
                // (a row with a plan of its own has its own shares)
                if(_row_is_batch_unsupported(row) || _row_skipped_by_precheck(row) || _moved_controls(row) != nullptr) continue;
                for(const Unit & unit : units){
                    const bool suspended = _suspended_in_row(row, unit.kind, unit.el_id);
                    if(unit.is_ctrl ? !suspended : !_terminal_tripped_in_row(row, unit.kind, unit.el_id)) continue;
                    if(!_shares_with_another_bus(row, ctrl, unit.bus, groups_of_bus.at(unit.bus))) continue;
                    std::ostringstream msg;
                    msg << (suspended ? "suspends the voltage control of " : "disconnects ") << _unit_name(unit.kind) << unit.el_id
                        << ", which counts in the share its bus takes of the reactive power of a control group: the batch cannot "
                           "change the shares of a group";
                    _mark_row_batch_unsupported(row, msg.str());
                    break;
                }
                if(_row_is_batch_unsupported(row)) continue;
                // ... and one that an action brings there
                std::vector<std::pair<TerminalKind, std::pair<int, int> > > placed;
                for(const auto & gen_bus : _row_gens_placed_all(row)) placed.push_back(std::make_pair(TerminalKind::GEN, gen_bus));
                for(const auto & storage_bus : _row_storages_placed(row)) placed.push_back(std::make_pair(TerminalKind::STORAGE, storage_bus));
                for(const auto & unit : placed){
                    const auto groups = groups_of_bus.find(unit.second.second);
                    if(groups == groups_of_bus.end() || !_shares_with_another_bus(row, ctrl, groups->first, groups->second)) continue;
                    std::ostringstream msg;
                    msg << algo_name() << "::set_topo_actions: the action of row " << row << " places " << _unit_name(unit.first)
                        << unit.second.first << " on the bus of a unit that shares its reactive power with others: it would change "
                           "the shares of their control group, not supported.";
                    _refuse_row_topo(row, msg.str());
                    break;
                }
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _check_group_shares(size_t) {}
        // the (storage unit, solver bus) pairs row i's topological action places
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        std::vector<std::pair<int, int> > _row_storages_placed(size_t i) const {
            return i < sbus_policy_.topo_storages_on.size() ? sbus_policy_.topo_storages_on[i] : std::vector<std::pair<int, int> >();
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        std::vector<std::pair<int, int> > _row_storages_placed(size_t) const { return std::vector<std::pair<int, int> >(); }
        // whether one of these groups has, in row i, a controller left on that bus and one on another
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _shares_with_another_bus(size_t i, const VoltageControlSolverData & ctrl, int bus, const std::vector<int> & groups) const {
            for(int g : groups){
                bool here = false, elsewhere = false;
                for(int c = ctrl.grp_start(g); c < ctrl.grp_start(g) + ctrl.grp_count(g); ++c){
                    if(!_controller_out_in_row(i, ctrl, c)) (ctrl.bus(c) == bus ? here : elsewhere) = true;
                }
                if(here && elsewhere) return true;
            }
            return false;
        }
        // The tap changers and the shunt sections an outer loop moves do nothing on a bus a generator
        // (an SVC, a storage unit, a station) regulates, and the loops reserve nothing for them: a row
        // that lets such a bus go would have to start them. Left out of the batch. Called last, once
        // it is known which buses each row lets go.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _check_hidden_controls(size_t nb_steps) {
            if(!_algo.ac_solver_used() || !_algo.supports_outer_loops()) return;
            bool ratio_loop = false, shunt_loop = false;
            _tap_and_shunt_loops(ratio_loop, shunt_loop);
            if(!ratio_loop && !shunt_loop) return;
            const SolverBusIdVect & me_to_solver = active_layout().id_me_to_solver;
            struct Regulator { TerminalKind kind; int el_id; int bus; };
            std::vector<Regulator> regulators;
            const auto add = [&](TerminalKind kind, int el_id, int bus_me){
                if(bus_me >= 0 && me_to_solver[bus_me].cast_int() >= 0) regulators.push_back(Regulator{kind, el_id, me_to_solver[bus_me].cast_int()});
            };
            const TrafoContainer & trafos = _grid_model.get_trafos();
            const TapChangers & taps = trafos.get_tap_changers(false);
            for(int t = 0; ratio_loop && t < static_cast<int>(taps.nb()); ++t){
                if(taps.has(t) && taps.is_voltage_regulator_on(t) && trafos.get_status_global()[static_cast<size_t>(t)]) add(TerminalKind::TRAFO_SIDE_1, t, taps.regulated_bus(t));
            }
            const auto & shunts = _grid_model.get_shunts();
            for(int s = 0; shunt_loop && s < static_cast<int>(shunts.nb()); ++s){
                if(shunts.has_sections(s) && shunts.is_section_regulator_on(s) && shunts.get_status(s)) add(TerminalKind::SHUNT, s, shunts.get_section_regulated_bus(s));
            }
            if(regulators.empty()) return;
            const VoltageControlSolverData & ctrl = active_layout().voltage_control.controllers();
            for(size_t row = 0; row < nb_steps; ++row){
                if(_row_is_batch_unsupported(row) || _row_skipped_by_precheck(row)) continue;
                std::set<int> let_go;
                if(row < _row_pv_to_pq_.size()) let_go.insert(_row_pv_to_pq_[row].begin(), _row_pv_to_pq_[row].end());
                for(int g = 0; g < ctrl.n_groups(); ++g){
                    bool held = false, was_held = false;
                    for(int c = ctrl.grp_start(g); c < ctrl.grp_start(g) + ctrl.grp_count(g); ++c){
                        was_held = was_held || !ctrl.is_held(c);
                        held = held || !_controller_out_in_row(row, ctrl, c);
                    }
                    if(was_held && !held) let_go.insert(ctrl.reg_bus(g));
                }
                // (a transformer hides a shunt the same way)
                std::set<int> let_go_by_taps;
                for(const Regulator & reg : regulators){
                    if(reg.kind == TerminalKind::TRAFO_SIDE_1 && _regulator_out_in_row(row, reg.kind, reg.el_id)) let_go_by_taps.insert(reg.bus);
                }
                const std::vector<int> * masked = _row_masked_ids(row);
                for(const Regulator & reg : regulators){
                    if(let_go.count(reg.bus) == 0 && (reg.kind != TerminalKind::SHUNT || let_go_by_taps.count(reg.bus) == 0)) continue;
                    if(_regulator_out_in_row(row, reg.kind, reg.el_id)) continue;
                    if(masked != nullptr && std::binary_search(masked->begin(), masked->end(), reg.bus)) continue;
                    std::ostringstream msg;
                    msg << "leaves the voltage " << _unit_name(reg.kind) << reg.el_id << " regulates to it, which another control held: "
                           "the batch cannot start that control in a row";
                    _mark_row_batch_unsupported(row, msg.str());
                    break;
                }
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _check_hidden_controls(size_t) {}
        // whether a tap changer or a shunt regulates nothing in row i, disconnected or suspended
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _regulator_out_in_row(size_t i, TerminalKind kind, int el_id) const {
            return _suspended_in_row(i, kind, el_id) || _terminal_tripped_in_row(i, kind, el_id) ||
                   (kind == TerminalKind::TRAFO_SIDE_1 && _terminal_tripped_in_row(i, TerminalKind::TRAFO_SIDE_2, el_id));
        }
        // whether the grid's outer loops move the ratio taps, and the shunt sections
        void _tap_and_shunt_loops(bool & ratio_loop, bool & shunt_loop) const {
            for(const auto & loop : _grid_model.get_outer_loops()){
                if(loop == nullptr) continue;
                ratio_loop = ratio_loop || loop->name() == "TransformerVoltageControl";
                shunt_loop = shunt_loop || loop->name() == "ShuntVoltageControl";
            }
        }
        // whether some unit regulates a terminal of that kind
        bool _some_unit_regulates(TerminalKind kind) const {
            for(const RemoteRegulation & reg : _remote_regulations()) if(reg.kind == kind) return true;
            return false;
        }
        // whether the contingency (or the masks) of row `row` disconnects that terminal
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _terminal_tripped_in_row(size_t row, TerminalKind kind, int el_id) const {
            const int nb_line = static_cast<int>(n_line_);
            switch(kind){
                case TerminalKind::LOAD: return _load_off_in_row(row, el_id);
                case TerminalKind::GEN: return _gen_off_in_row(row, el_id);
                case TerminalKind::SGEN: return _sgen_off_in_row(row, el_id);
                case TerminalKind::STORAGE: return _is_tripped(InjectionTrip::STORAGE, row, el_id);
                case TerminalKind::SHUNT: return _shunt_off_in_row(row, el_id);
                case TerminalKind::SVC: return _is_tripped(InjectionTrip::SVC, row, el_id);
                case TerminalKind::HVDC_SIDE_1:
                case TerminalKind::HVDC_SIDE_2: return _is_tripped(InjectionTrip::HVDC, row, el_id);
                case TerminalKind::LINE_SIDE_1: return ybus_policy_.branch_side_off_in_row(row, el_id, 1, nb_line);
                case TerminalKind::LINE_SIDE_2: return ybus_policy_.branch_side_off_in_row(row, el_id, 2, nb_line);
                case TerminalKind::TRAFO_SIDE_1: return ybus_policy_.branch_side_off_in_row(row, nb_line + el_id, 1, nb_line);
                case TerminalKind::TRAFO_SIDE_2: return ybus_policy_.branch_side_off_in_row(row, nb_line + el_id, 2, nb_line);
                case TerminalKind::BUSBAR_SECTION:  // (a bus the row empties is masked)
                case TerminalKind::ITSELF:
                case TerminalKind::NONE: break;
            }
            return false;
        }
        // whether the topological action of row `row` puts that terminal elsewhere: moved,
        // disconnected or put back. `row_bus` is then where (-1: nowhere)
        bool _terminal_moved_in_row(size_t row, TerminalKind kind, int el_id, int & row_bus) const {
            return row < _row_topo_.size() && !_row_topo_[row].empty() && _terminal_moved_by_plan(_row_topo_[row], kind, el_id, row_bus);
        }
        bool _terminal_moved_by_plan(const RowTopoPlan & plan, TerminalKind kind, int el_id, int & row_bus) const {
            const std::vector<TopoElPlacement> * placements = nullptr;
            if(kind == TerminalKind::LOAD) placements = &plan.loads;
            else if(kind == TerminalKind::GEN) placements = &plan.gens;
            else if(kind == TerminalKind::STORAGE) placements = &plan.storages;
            if(placements != nullptr){
                for(const TopoElPlacement & p : *placements){
                    if(p.el_id != el_id) continue;
                    row_bus = p.row_bus_me;
                    return true;
                }
                return false;
            }
            if(kind < TerminalKind::LINE_SIDE_1 || kind > TerminalKind::TRAFO_SIDE_2) return false;  // no action moves it
            const bool is_trafo = kind == TerminalKind::TRAFO_SIDE_1 || kind == TerminalKind::TRAFO_SIDE_2;
            const bool side_1 = kind == TerminalKind::LINE_SIDE_1 || kind == TerminalKind::TRAFO_SIDE_1;
            const int branch_id = is_trafo ? static_cast<int>(n_line_) + el_id : el_id;
            for(const TopoBranchPlacement & p : plan.branches){
                if(p.branch_id != branch_id) continue;
                const bool base_on = p.base_on && (side_1 ? p.base_on1 : p.base_on2);
                const int base_bus = base_on ? (side_1 ? p.base_bus1_me : p.base_bus2_me) : BaseConstants::_deactivated_bus_id;
                row_bus = p.row_on ? (side_1 ? p.row_bus1_me : p.row_bus2_me) : BaseConstants::_deactivated_bus_id;
                return row_bus != base_bus;
            }
            return false;
        }
        static const char * _unit_name(TerminalKind unit) {
            switch(unit){
                case TerminalKind::GEN: return "generator ";
                case TerminalKind::STORAGE: return "storage unit ";
                case TerminalKind::SVC: return "static var compensator ";
                case TerminalKind::HVDC_SIDE_1: return "the side 1 station of hvdc line ";
                case TerminalKind::HVDC_SIDE_2: return "the side 2 station of hvdc line ";
                case TerminalKind::SHUNT: return "shunt ";
                default: return "the tap changer of transformer ";
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _prepare_regulated_elements(size_t nb_steps){
            _row_suspended_.clear();
            _clear_moved_controls();
            if(!_algo.ac_solver_used()) return;  // no voltage control in DC
            const std::vector<RemoteRegulation> regulations = _remote_regulations();
            const char * no_move = _moved_controls_refusal();
            const std::set<int> & groups = active_layout().voltage_control.group_controlled_buses();
            if(regulations.empty() && (groups.empty() || no_move != nullptr || !_topology_active_)) return;
            const auto & gens = _grid_model.get_generators();
            const SolverBusIdVect & id_me_to_solver = active_layout().id_me_to_solver;
            for(size_t row = 0; row < nb_steps; ++row){
                if(_row_is_batch_unsupported(row) || _row_skipped_by_precheck(row)) continue;
                const std::vector<int> * masked = _row_masked_ids(row);
                const auto in_island = [masked, &id_me_to_solver](int bus_me){
                    return masked != nullptr && bus_me >= 0 &&
                           std::binary_search(masked->begin(), masked->end(), id_me_to_solver[bus_me].cast_int());
                };
                std::vector<std::pair<TerminalKind, int> > suspended;
                std::vector<int> suspended_buses;  // where each of them stands
                bool moved = false;
                for(const RemoteRegulation & reg : regulations){
                    int unit_bus = reg.unit_bus;
                    const bool unit_moved = _terminal_moved_in_row(row, reg.unit, reg.unit_id, unit_bus);
                    int row_bus = BaseConstants::_deactivated_bus_id;
                    const bool el_moved = _terminal_moved_in_row(row, reg.kind, reg.el_id, row_bus);
                    // no bus left in this row: tripped, or gone with an island
                    const bool el_gone = !el_moved && (reg.is_on || reg.is_monitor) &&
                                         (_terminal_tripped_in_row(row, reg.kind, reg.el_id) || in_island(reg.el_bus));
                    if(!unit_moved && !el_moved && !el_gone) continue;
                    // a unit the row leaves out regulates nothing there
                    const bool unit_was_off = reg.unit == TerminalKind::GEN && !gens.get_status(reg.unit_id);
                    if(!unit_moved && unit_was_off) continue;
                    if(unit_moved && unit_bus < 0) continue;
                    // (a moved one reads as off too: it left its base bus)
                    if(!unit_moved && _terminal_tripped_in_row(row, reg.unit, reg.unit_id)) continue;
                    if(in_island(unit_bus)) continue;
                    if(!el_moved) row_bus = reg.el_bus;
                    if(el_gone || in_island(row_bus)) row_bus = BaseConstants::_deactivated_bus_id;
                    // suspended, and still so in this row
                    if(!reg.is_on && !reg.is_monitor && row_bus < 0) continue;
                    std::ostringstream msg;
                    if(row_bus >= 0){
                        const char * why = no_move;
                        if(!reg.is_on) why = reg.is_monitor ? "it carries a standby automaton, which the batch cannot start in a row" :
                                                              "it regulates nothing in the base grid, the batch cannot let it regulate again";
                        else if(unit_was_off) why = "it is disconnected in the base grid, the batch cannot make it regulate in a row";
                        if(why == nullptr){
                            moved = true;
                            continue;
                        }
                        msg << algo_name() << "::set_topo_actions: the action of row " << row;
                        if(el_moved) msg << " acts on " << terminal_kind_name(reg.kind) << " " << reg.el_id << ", whose voltage "
                                         << _unit_name(reg.unit) << reg.unit_id << " regulates: " << why << ".";
                        else msg << " places " << _unit_name(reg.unit) << reg.unit_id << ", which regulates the voltage of another element ("
                                 << terminal_kind_name(reg.kind) << " " << reg.el_id << "): " << why << ".";
                        _refuse_row_topo(row, msg.str());
                        break;
                    }
                    const char * why = _suspension_refusal(reg, regulations);
                    if(why != nullptr){
                        msg << "disconnects " << terminal_kind_name(reg.kind) << " " << reg.el_id << ", whose voltage "
                            << _unit_name(reg.unit) << reg.unit_id << " regulates: " << why;
                        _mark_row_batch_unsupported(row, msg.str());
                        break;
                    }
                    suspended.push_back(std::make_pair(reg.unit, reg.unit_id));
                    suspended_buses.push_back(unit_bus);
                }
                if(_row_is_batch_unsupported(row)) continue;
                if(no_move == nullptr && row < _row_topo_.size()){
                    // a generator that regulates its own bus, and leaves or joins a group
                    for(const TopoElPlacement & g : _row_topo_[row].gens){
                        moved = moved || (g.base_bus_me >= 0 && g.row_bus_me >= 0 && gens.is_voltage_controller(g.el_id) &&
                                          gens.get_regulation().is_itself(g.el_id) && (groups.count(g.base_bus_me) || groups.count(g.row_bus_me)));
                    }
                }
                if(!suspended.empty()){
                    for(size_t k = 0; k < suspended.size(); ++k) _add_suspended_q(row, suspended[k].first, suspended[k].second, suspended_buses[k]);
                    std::sort(suspended.begin(), suspended.end());
                    if(_row_suspended_.empty()) _row_suspended_.assign(nb_steps, std::vector<std::pair<TerminalKind, int> >());
                    _row_suspended_[row].swap(suspended);
                }
                if(moved) _plan_moved_controls(row);
            }
            _push_voltage_reach();
        }
        // why the batch cannot suspend that control for a row, null when it can
        const char * _suspension_refusal(const RemoteRegulation & reg, const std::vector<RemoteRegulation> & regulations) const {
            if(reg.is_monitor) return "it carries a standby automaton, which the batch cannot stop for a row";
            const bool sections = reg.unit == TerminalKind::SHUNT, taps = reg.unit == TerminalKind::TRAFO_SIDE_1;
            if(!sections && !taps){
                // the bus it held (its own, or a group's) becomes an ordinary PQ one
                return _algo.supports_pv_pinning() && _algo.supports_tripped_voltage_controllers() ? nullptr :
                       "the active algorithm cannot suspend a voltage control for a row";
            }
            // what an outer loop reserved once for the batch is a bus and the set-point of its first
            // unit: the ones that stay have to want the same
            for(const RemoteRegulation & other : regulations){
                if(other.unit != reg.unit || other.unit_id == reg.unit_id || !other.is_on) continue;
                if(sections && other.unit_bus == reg.unit_bus && other.el_bus != reg.el_bus){
                    return "another shunt of its bus regulates another one";
                }
                if(other.el_bus == reg.el_bus && std::abs(other.target_vm - reg.target_vm) > BaseConstants::_tol_equal_float){
                    return "another one regulates that bus at another set-point";
                }
            }
            return nullptr;
        }
        // a suspended unit is PQ: its reactive set-point, which the base grid's injection leaves out
        // as it regulates there, enters the row's (an SVC has none, its fixed part is in Ybus)
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _add_suspended_q(size_t row, TerminalKind unit, int el_id, int bus_me) {
            real_type q = 0.;  // MVAr, generator convention
            if(unit == TerminalKind::GEN) q = _grid_model.get_generators().get_target_q_mvar(el_id);
            else if(unit == TerminalKind::STORAGE) q = -_grid_model.get_storages().get_target_q()(el_id);
            else if(unit == TerminalKind::HVDC_SIDE_1 || unit == TerminalKind::HVDC_SIDE_2){
                q = _grid_model.get_dclines().get_stations(unit == TerminalKind::HVDC_SIDE_1 ? 1 : 2).get_target_q()(el_id);
            }
            if(q == 0. || bus_me < 0) return;
            ybus_policy_.li_sbus_dp[row].push_back(std::make_pair(
                active_layout().id_me_to_solver[bus_me].cast_int(), cplx_type(0., q / _grid_model.get_sn_mva())));
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _prepare_regulated_elements(size_t) {}

        // A shunt a row trips must not be one the ShuntVoltageControl outer loop moves:
        // its sections are that loop's (NRSystem's ShuntControl patches the diagonal by
        // the difference with what it believes is stamped there), and it does not know
        // of a row taking the shunt out. Such a row is left out of the batch (see
        // _mark_row_batch_unsupported), with an algorithm running outer loops whose list holds that
        // loop (OpenLoadFlow's default list does not: the sections are then nobody's), once
        // per batch (_prepare_ybus_varying has listed the rows' shunts, _maybe_prepare_masks
        // the rows the connectivity check skips).
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _check_shunt_trips(size_t nb_steps){
            if(!_algo.supports_outer_loops()) return;
            bool shunt_loop = false;
            for(const auto & loop : _grid_model.get_outer_loops()){
                if(loop != nullptr && loop->name() == "ShuntVoltageControl") shunt_loop = true;
            }
            if(!shunt_loop) return;
            const ShuntContainer & shunts = _grid_model.get_shunts();
            for(size_t row = 0; row < nb_steps; ++row){
                for(int shunt_id : _row_tripped_shunts(row)){
                    if(!shunts.has_sections(shunt_id) || !shunts.is_section_regulator_on(shunt_id) ||
                       !shunts.get_status(shunt_id)) continue;
                    std::ostringstream msg;
                    msg << "trips shunt " << shunt_id << ", which regulates a voltage, with an algorithm "
                           "running outer loops (" << _algo.get_name() << "): the ShuntVoltageControl loop "
                           "owns its sections and does not support a row taking it out yet";
                    _mark_row_batch_unsupported(row, msg.str());
                    break;
                }
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _check_shunt_trips(size_t) {}

        // whether some row takes out a storage unit that regulates a voltage
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _regulating_storage_tripped() const {
            const auto & storages = _grid_model.get_storages();
            return ybus_policy_.any_tripped(InjectionTrip::STORAGE,
                                            [&storages](int storage_id){ return storages.is_voltage_controller(storage_id); });
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        bool _regulating_storage_tripped() const { return false; }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        bool _has_regulating_storage_off() const {
            if(_regulating_storage_tripped()) return true;
            const auto & storages = _grid_model.get_storages();
            for(const std::vector<int> & off : sbus_policy_.topo_storages_off){
                for(int storage_id : off) if(storages.is_voltage_controller(storage_id)) return true;
            }
            return false;
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        bool _has_regulating_storage_off() const { return _regulating_storage_tripped(); }

        // the loads and static generators sharing the Newton's slack (a non-zero weight) that
        // each row takes off their base bus: its contingency or its mask trips them (both
        // classes), or its topological action disconnects or moves them (ScenarioSweep; a moved
        // one shares on the row's bus, _row_slack_placed). Their share leaves the row with them
        // (_row_slack_weights), as a generator's does. Rebuilt at every compute(): the load and
        // static generator masks are injections, which a compute() may change without the
        // batch inputs.
        void _prepare_slack_load_sgen_trips(size_t nb_steps){
            _row_slack_loads_off_.clear();
            _row_slack_sgens_off_.clear();
            const auto & loads = _grid_model.get_loads();
            const auto & sgens = _grid_model.get_static_generators();
            std::vector<int> slack_loads, slack_sgens;
            for(int load_id = 0; load_id < static_cast<int>(loads.nb()); ++load_id){
                if(abs(loads.get_newton_slack_weight(load_id)) > BaseConstants::_tol_equal_float) slack_loads.push_back(load_id);
            }
            for(int sgen_id = 0; sgen_id < static_cast<int>(sgens.nb()); ++sgen_id){
                if(abs(sgens.get_newton_slack_weight(sgen_id)) > BaseConstants::_tol_equal_float) slack_sgens.push_back(sgen_id);
            }
            if(slack_loads.empty() && slack_sgens.empty()) return;
            _row_slack_loads_off_.assign(nb_steps, std::vector<int>());
            _row_slack_sgens_off_.assign(nb_steps, std::vector<int>());
            for(size_t row = 0; row < nb_steps; ++row){
                for(int load_id : slack_loads) if(_load_leaves_base_bus(row, load_id)) _row_slack_loads_off_[row].push_back(load_id);
                for(int sgen_id : slack_sgens) if(_sgen_off_in_row(row, sgen_id)) _row_slack_sgens_off_[row].push_back(sgen_id);
            }
        }

        // the storage units the contingencies (or the masks) trip: their share of the
        // distributed slack goes (_row_slack_weights). One regulating a voltage: see
        // _maybe_prepare_gen_contingency. Runs after the checks that say which rows are skipped.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _prepare_storage_trips(size_t nb_steps){
            // (a topological action filled it just before, for the units it takes out)
            if(!_topology_active_) _row_slack_storages_off_.assign(nb_steps, std::vector<int>());
            const auto & storages = _grid_model.get_storages();
            if(storages.nb() == 0) return;
            for(size_t row = 0; row < nb_steps; ++row){
                for(int storage_id : _row_tripped(InjectionTrip::STORAGE, row)){
                    if(!storages.get_status()[static_cast<size_t>(storage_id)]) continue;
                    if(abs(storages.get_newton_slack_weight(storage_id)) > BaseConstants::_tol_equal_float){
                        _row_slack_storages_off_[row].push_back(storage_id);
                    }
                }
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _prepare_storage_trips(size_t) {}

        // An SVC in voltage mode leaves its group for the row (_maybe_prepare_gen_contingency),
        // given an algorithm that can do it. The automaton of a standby one and the release
        // check of a frozen one still read it: those rows are left out of the batch.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _check_svc_trips(size_t nb_steps){
            if(!_algo.ac_solver_used()) return;
            const auto & svcs = _grid_model.get_svcs();
            for(size_t row = 0; row < nb_steps; ++row){
                for(int svc_id : _row_tripped(InjectionTrip::SVC, row)){
                    if(!svcs.get_status(svc_id)) continue;
                    const char * why = nullptr;
                    if(svcs.get_standby(svc_id)) why = "which carries a standby automaton";
                    else if(svcs.is_regulator_on(svc_id) &&  // (not a suspended one: it holds no voltage)
                            !_algo.supports_tripped_voltage_controllers()) why = "which regulates a voltage";
                    else if(svcs.get_can_be_pv(svc_id)) why = "which an outer loop froze at a reactive limit";
                    if(why == nullptr) continue;
                    std::ostringstream msg;
                    msg << "disconnects static var compensator " << svc_id << ", " << why
                        << ": it cannot be disconnected by the batch for now";
                    _mark_row_batch_unsupported(row, msg.str());
                    break;
                }
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _check_svc_trips(size_t) {}
        // whether some row trips an SVC that regulates a voltage
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _voltage_svc_tripped() const {
            const auto & svcs = _grid_model.get_svcs();
            return ybus_policy_.any_tripped(InjectionTrip::SVC, [&svcs](int svc_id){
                return svcs.get_status(svc_id) && svcs.is_regulator_on(svc_id); });
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        bool _voltage_svc_tripped() const { return false; }

        // An HVDC line in AC emulation: its active power is the Newton's Hvdc extension's, the
        // row tells the algorithm the line is gone (_row_tripped_droop_lines_). In DC, where it is a
        // term of the matrix, or with an algorithm that cannot do it, the row is left out of
        // the batch. A station regulating a voltage: see _maybe_prepare_gen_contingency.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _check_hvdc_trips(size_t nb_steps){
            _row_tripped_droop_lines_.clear();
            const auto & hvdc_lines = _grid_model.get_dclines();
            const bool can_trip = _algo.ac_solver_used() && _algo.supports_tripped_hvdc_lines();
            for(size_t row = 0; row < nb_steps; ++row){
                for(int hvdc_id : _row_tripped(InjectionTrip::HVDC, row)){
                    if(!hvdc_lines.is_droop_active(hvdc_id)) continue;
                    if(can_trip){
                        if(_row_tripped_droop_lines_.empty()) _row_tripped_droop_lines_.assign(nb_steps, std::vector<int>());
                        _row_tripped_droop_lines_[row].push_back(hvdc_id);
                        continue;
                    }
                    std::ostringstream msg;
                    msg << "disconnects hvdc line " << hvdc_id << ", which runs in AC emulation: the algorithm "
                        << _algo.get_name() << " cannot take it out of a row";
                    _mark_row_batch_unsupported(row, msg.str());
                    break;
                }
            }
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _check_hvdc_trips(size_t) {}
        // whether some row trips an hvdc line one station of which regulates a voltage
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        bool _regulating_hvdc_tripped() const {
            const auto & hvdc_lines = _grid_model.get_dclines();
            return ybus_policy_.any_tripped(InjectionTrip::HVDC, [&hvdc_lines](int hvdc_id){
                return hvdc_lines.get_status_global()[static_cast<size_t>(hvdc_id)] &&
                       (hvdc_lines.station_is_voltage_controller(hvdc_id, 1) || hvdc_lines.station_is_voltage_controller(hvdc_id, 2)); });
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        bool _regulating_hvdc_tripped() const { return false; }

        // Hand _switchable_buses_ to the member algorithm, pinned. Every switchable bus
        // is PV in the "n" case -- that is where its controller still stands -- so the
        // base solve pins all of them and the per-row loop releases the ones that flip.
        // Called on EVERY path out of _maybe_prepare_gen_contingency, the empty ones
        // included: _algo is a member, and what a previous compute() reserved on it has
        // to be taken back or the next one solves a bus as PQ that nothing pins.
        //
        // The base-PQ buses a row pins (_pinnable_pq_buses_) are declared switchable too,
        // but not pinned here: PQ in the "n" case, PV only in the rows that put a
        // generator there. A plain Newton needs no declaration for them (they own a Vm
        // unknown and a Q equation already, NRSystem reserves nothing more), but an
        // outer-loop algorithm does: its controls only honour the pin of a bus declared
        // switchable (OuterControls::reset_states), and that declaration is also what
        // lets ReactiveLimits switch the bus back to PQ at a reactive limit.
        void _push_switchable_to_algo(){
            _algo.set_may_trip_voltage_controllers(!_row_tripped_controllers_.empty());
            _algo.set_tripped_voltage_controllers(std::vector<int>());
            if(_pinnable_pq_buses_.empty()){
                _algo.set_switchable_vm_buses(_switchable_buses_);
            } else {
                std::vector<int> declared;
                std::set_union(_switchable_buses_.begin(), _switchable_buses_.end(),
                               _pinnable_pq_buses_.begin(), _pinnable_pq_buses_.end(), std::back_inserter(declared));
                _algo.set_switchable_vm_buses(declared);
            }
            _algo.set_pv_pinned_buses(_switchable_buses_);
            // same reason as in _maybe_prepare_masks: a Q row pinned to identity in
            // one row and live in the next is a pivot that may move
            if(_pv_pinning_active_) _algo.set_refactor_fallback(true);
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _maybe_prepare_gen_contingency(size_t){}
        // the setter / method a generator contingency comes from, for the messages
        static const char * _gen_trip_api() {
            return SbusPolicy::supports_vary ? "set_contingency_gens / set_topo_actions" : "add_contingency_gen / add_contingency";
        }

        // true when this compute() has generator contingencies to apply at all; every
        // per-row helper below is skipped (and the loop stays bit-identical to before
        // this feature) when it is false.
        bool _has_gen_contingency() const { return _gen_contingency_active_; }
        // ... and true when some bus can actually flip PV -> PQ, so the per-row
        // set_pv_pinned_buses calls are worth making. False in DC, and false when the
        // masked generators happen never to leave a bus without a controller.
        bool _has_pv_switching() const { return _pv_pinning_active_; }

        // whether the grid has voltage-control groups (a remote regulator, an SVC): their
        // bordered rows put zeros on the diagonal, so the pivots KLU fixed at the "n"
        // factorization can be zero in a row's edited Jacobian (a contingency changes
        // Ybus), whatever the batch masks. Only meaningful once the plan is built.
        bool _has_voltage_control_groups() const {
            return _grid_model.get_ac_voltage_control_plan().controllers().n_groups() > 0;
        }

        // whether some row solves with slack weights of its own (_row_slack_weights): a
        // participant it disconnects, or one its slack pre-pass saturates
        bool _row_slack_weights_vary() const {
            const auto any_row = [](const std::vector<std::vector<int> > & rows){
                for(const std::vector<int> & row : rows) if(!row.empty()) return true;
                return false;
            };
            return any_row(_row_slack_gens_off_) || any_row(_row_slack_storages_off_) ||
                   any_row(_row_slack_loads_off_) || any_row(_row_slack_sgens_off_) ||
                   any_row(_row_sat_gens_) || any_row(_row_sat_storages_) ||
                   any_row(_row_sat_loads_) || any_row(_row_sat_sgens_) ||
                   !_gen_slack_weights_.empty() || !_storage_slack_weights_.empty() ||
                   _any_row_slack_placed();
        }

        // the buses to pin PV in row i: the switchable buses that are STILL PV there
        // (the complement, _row_pv_to_pq_[i], is what becomes PQ) plus the base-PQ
        // buses a reactivated generator pins. Sorted, precomputed per row.
        const std::vector<int> & _row_pv_pinned(size_t i) const {
            if(i >= _row_pv_pinned_.size()) return _switchable_buses_;
            return _row_pv_pinned_[i];
        }

        // |V| of the buses row i turns PV with a reactivated generator, seeded at that
        // generator's set-point before the solve (a pinned bus keeps its starting
        // magnitude). A no-op on every other row.
        void _apply_step_topo_seed(size_t i, Eigen::Ref<CplxVect> V) const {
            _apply_step_moved_seed(i, V);
            if(i >= _row_vm_seed_.size()) return;
            for(const auto & seed : _row_vm_seed_[i]){
                const int b = seed.first;
                if(b < 0 || b >= V.size()) continue;
                const real_type vm = std::abs(V(b));
                V(b) = vm > 0. ? V(b) * (seed.second / vm) : cplx_type(seed.second, 0.);
            }
        }

        // The units sharing the slack that row i's action places on a bus (moved, or
        // reactivated), with the raw weight they share by: (solver bus, weight), where the
        // row places them. Their base bus, if any, lost them already (_row_slack_gens_off_ and
        // its siblings). Not the ones the row's slack pre-pass saturated, nor one the row's
        // own weights take out (set_gen_slack_weights: a weight of 0; a positive one is
        // refused for a placed unit, _check_slack_weight_rows). The slot of each bus was
        // reserved with the layout (_maybe_topo_union). Empty for most rows.
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        void _row_slack_placed(size_t i, std::vector<std::pair<int, real_type> > & out) const {
            out.clear();
            const auto sat = [](const std::vector<std::vector<int> > & rows, size_t row, int el_id){
                return row < rows.size() && std::binary_search(rows[row].begin(), rows[row].end(), el_id);
            };
            const auto add = [&out](int bus_solver, real_type w){
                if(bus_solver >= 0 && w > BaseConstants::_tol_equal_float) out.emplace_back(bus_solver, w);
            };
            if(i < sbus_policy_.topo_gens_on.size() && !sbus_policy_.topo_gens_on[i].empty()){
                const auto & generators = _grid_model.get_generators();
                const SlackWeightOverride gen_w = _gen_slack_weights_.row(i);
                for(const auto & gen_on : sbus_policy_.topo_gens_on[i]){
                    if(sat(_row_sat_gens_, i, gen_on.gen_id)) continue;
                    if(gen_w.row != nullptr && gen_w.has(gen_on.gen_id)) continue;
                    add(gen_on.bus_solver, generators.get_newton_slack_weight(gen_on.gen_id));
                }
            }
            if(i < sbus_policy_.topo_storages_on.size() && !sbus_policy_.topo_storages_on[i].empty()){
                const auto & storages = _grid_model.get_storages();
                const SlackWeightOverride storage_w = _storage_slack_weights_.row(i);
                for(const auto & storage_bus : sbus_policy_.topo_storages_on[i]){
                    if(sat(_row_sat_storages_, i, storage_bus.first)) continue;
                    if(storage_w.row != nullptr && storage_w.has(storage_bus.first)) continue;
                    add(storage_bus.second, storages.get_newton_slack_weight(storage_bus.first));
                }
            }
            if(i < sbus_policy_.topo_loads_on.size() && !sbus_policy_.topo_loads_on[i].empty()){
                const auto & loads = _grid_model.get_loads();
                for(const auto & load_bus : sbus_policy_.topo_loads_on[i]){
                    if(sat(_row_sat_loads_, i, load_bus.first)) continue;
                    add(load_bus.second, loads.get_newton_slack_weight(load_bus.first));
                }
            }
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        void _row_slack_placed(size_t, std::vector<std::pair<int, real_type> > & out) const { out.clear(); }

        // whether some row places a unit sharing the slack (see _row_slack_placed)
        bool _any_row_slack_placed() const {
            if(this->_slack_slots_me_.empty()) return false;
            std::vector<std::pair<int, real_type> > placed;
            for(size_t i = 0; i < _row_topo_.size(); ++i){
                _row_slack_placed(i, placed);
                if(!placed.empty()) return true;
            }
            return false;
        }

        // The loads and static generators row i takes out of its distributed slack, one entry
        // per element (left empty when it takes none out): the ones of the slack it
        // disconnects, and the ones its pre-pass saturated (see _prepare_slack_redistribution).
        // What _row_slack_weights leaves out of the weights, and _record_row_gen_results out
        // of the per-bus totals a generator's share is split with.
        // load_p_indirect_grad (load) / sgen_p_indirect_grad
        BatchAdjoint::RealMatRM _p_terms_indirect_grad(const Eigen::Ref<const BatchAdjoint::RealMatRM> & lambda,
                                                       bool load, const char * fun_name) const;

        void _row_slack_loads_sgens_off(size_t i, std::vector<bool> & load_off, std::vector<bool> & sgen_off) const {
            load_off.clear();
            sgen_off.clear();
            const auto mark = [i](const std::vector<std::vector<int> > & rows, std::vector<bool> & off, int nb){
                if(i >= rows.size() || rows[i].empty()) return;
                if(off.empty()) off.assign(static_cast<size_t>(nb), false);
                for(int el_id : rows[i]) off[static_cast<size_t>(el_id)] = true;
            };
            const int nb_load = static_cast<int>(_grid_model.get_loads().nb());
            const int nb_sgen = static_cast<int>(_grid_model.get_static_generators().nb());
            mark(_row_slack_loads_off_, load_off, nb_load);
            mark(_row_sat_loads_, load_off, nb_load);
            mark(_row_slack_sgens_off_, sgen_off, nb_sgen);
            mark(_row_sat_sgens_, sgen_off, nb_sgen);
        }

        // row i's distributed-slack weights: the layout's own unless the row takes a
        // participating generator, storage unit, load or static generator out, in which case they are
        // re-derived without it and renormalised (LSGrid::get_slack_weights_solver_without).
        // Should a row somehow leave no participant at all, the reference slack bus
        // keeps the whole share -- the angle reference is a property of the batch,
        // picked once, and must not move from row to row.
        // Returns the layout's own vector by reference on the common row; the
        // re-derived one is written into the caller's `scratch` (one per range, so
        // no row allocates and no two threads share it). `no_unit` says whether the weights
        // are that fallback: no unit takes a share in the row, the whole balancing is its
        // active power mismatch (see _record_row_balance).
        const RealVect & _row_slack_weights(size_t i, RealVect & scratch, bool & no_unit) const {
            const RealVect & base_w = active_layout().slack_weights;
            no_unit = _base_no_unit_;
            const bool has_gens_off = (i < _row_slack_gens_off_.size()) && !_row_slack_gens_off_[i].empty();
            // ... and the units the slack pre-pass saturated take no share either
            // (see _prepare_slack_redistribution)
            const bool has_sat_gens = (i < _row_sat_gens_.size()) && !_row_sat_gens_[i].empty();
            const bool has_sat_storages = (i < _row_sat_storages_.size()) && !_row_sat_storages_[i].empty();
            const bool has_storages_off = (i < _row_slack_storages_off_.size()) && !_row_slack_storages_off_[i].empty();
            // ... and the weights the row gives some units (set_gen_slack_weights)
            const SlackWeightOverride gen_w = _gen_slack_weights_.row(i);
            const SlackWeightOverride storage_w = _storage_slack_weights_.row(i);
            const bool has_gen_w = gen_w.row != nullptr, has_storage_w = storage_w.row != nullptr;
            // ... and the loads and static generators of the slack it takes out
            std::vector<bool> load_off, sgen_off;
            _row_slack_loads_sgens_off(i, load_off, sgen_off);
            const bool has_loads_off = !load_off.empty();
            const bool has_sgens_off = !sgen_off.empty();
            // ... and the units it places elsewhere, which share there
            std::vector<std::pair<int, real_type> > placed;
            if(!this->_slack_slots_me_.empty()) _row_slack_placed(i, placed);
            if(!has_gens_off && !has_sat_gens && !has_sat_storages && !has_storages_off &&
               !has_gen_w && !has_storage_w && !has_loads_off && !has_sgens_off && placed.empty()) return base_w;
            const auto & generators = _grid_model.get_generators();
            std::vector<bool> gen_off(generators.nb(), false);
            if(has_gens_off) for(int gen_id : _row_slack_gens_off_[i]) gen_off[gen_id] = true;
            if(has_sat_gens) for(int gen_id : _row_sat_gens_[i]) gen_off[gen_id] = true;
            // a unit only the row's weight brings in is not in _row_slack_gens_off_: one
            // the row disconnects takes no share all the same
            if(has_gen_w){
                for(int gen_id : _gen_slack_weights_.ids){
                    if(gen_w.has(gen_id) && _gen_off_in_row(i, gen_id)) gen_off[gen_id] = true;
                }
            }
            std::vector<bool> storage_off;
            if(has_sat_storages || has_storages_off || has_storage_w){
                storage_off.assign(_grid_model.get_storages().nb(), false);
                if(has_sat_storages) for(int storage_id : _row_sat_storages_[i]) storage_off[storage_id] = true;
                if(has_storages_off) for(int storage_id : _row_slack_storages_off_[i]) storage_off[storage_id] = true;
                if(has_storage_w){
                    for(int storage_id : _storage_slack_weights_.ids){
                        if(storage_w.has(storage_id) && _storage_leaves_base_bus(i, storage_id)) storage_off[storage_id] = true;
                    }
                }
            }
            scratch = _grid_model.get_slack_weights_solver_without(
                static_cast<size_t>(base_w.size()), active_layout().id_me_to_solver, gen_off, storage_off,
                has_gen_w ? &gen_w : nullptr, has_storage_w ? &storage_w : nullptr, load_off, sgen_off,
                placed.empty() ? nullptr : &placed);
            no_unit = abs(scratch.sum()) < BaseConstants::_tol_equal_float;
            if(no_unit) _weights_on_reference(scratch);
            return scratch;
        }

        // ---- OLF-style bounded slack redistribution (option `prebalance_active_power`) ----
        //
        // The distributed slack of the solve shares whatever imbalance the row leaves
        // by fixed per-bus weights, with no limit: a row that loses a big generator (a
        // generator contingency, or an island cut off in "handle disconnected grid"
        // mode) pushes the remaining machines past their max_p, where OpenLoadFlow's
        // DistributedSlack outer loop stops each one at its bound and re-shares the
        // excess. The part of that imbalance known BEFORE the solve -- the set-points of
        // what the row takes out -- is shared here the way OLF does it
        // (slack_redistribution::prebalance_active_power), once per compute() for every row:
        //   _row_slack_dp_pu_  : per row, the correction to add to the row's injection
        //                        (solver bus, dP in pu), one entry per participant bus
        //   _row_gen_new_p_ /
        //   _row_sto_new_p_ /
        //   _row_load_new_p_ /
        //   _row_sgen_new_p_   : per row, the units whose set-point moved (id, new
        //                        injection in MW, generator convention), sorted by id --
        //                        what the p-limit check reads as the row's target
        //   _row_sat_gens_ /
        //   _row_sat_storages_ /
        //   _row_sat_loads_ /
        //   _row_sat_sgens_    : per row, the units that reached a bound (sorted): out
        //                        of that row's distributed slack (_row_slack_weights),
        //                        so the solve only shares what is left (the change in
        //                        the losses) on the units that can still move
        // With outer loops (NROuter_*) none of these: the Newton has a single slack, the
        // DistributedSlack loop owns the participants and shares the loss itself, before
        // the row's first solve, from the targets in force (OuterRowView::lost_p_mw):
        //   _row_lost_p_mw_    : per row, what it loses (MW), NaN where nothing is shared
        // Nothing the size of nb_rows x nb_bus exists; a row that loses nothing has
        // every entry empty and solves exactly as before.
        void _clear_slack_redistribution(){
            _row_slack_dp_pu_.clear();
            _row_gen_new_p_.clear();
            _row_sto_new_p_.clear();
            _row_sat_gens_.clear();
            _row_sat_storages_.clear();
            _row_load_new_p_.clear();
            _row_sgen_new_p_.clear();
            _row_sat_loads_.clear();
            _row_sat_sgens_.clear();
            _row_lost_p_mw_.clear();
        }

        // this row's own active set-point of a static generator / a load (MW): its
        // own row where modify_sgen_p / modify_load_p was given one, the grid's target
        // otherwise (see _gen_target_p_in_row)
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        real_type _sgen_target_p_in_row(size_t i, int sgen_id) const {
            const auto & mat = sbus_policy_.sgen_p;
            const Eigen::Index row = static_cast<Eigen::Index>(i);
            if(mat.rows() > 0 && row < mat.rows() && sgen_id < mat.cols()) return mat(row, sgen_id);
            return _grid_model.get_sgen_target_p()(sgen_id);
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        real_type _sgen_target_p_in_row(size_t, int sgen_id) const { return _grid_model.get_sgen_target_p()(sgen_id); }
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        real_type _load_target_p_in_row(size_t i, int load_id) const {
            const auto & mat = sbus_policy_.load_p;
            const Eigen::Index row = static_cast<Eigen::Index>(i);
            if(mat.rows() > 0 && row < mat.rows() && load_id < mat.cols()) return mat(row, load_id);
            return _grid_model.get_load_target_p()(load_id);
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        real_type _load_target_p_in_row(size_t, int load_id) const { return _grid_model.get_load_target_p()(load_id); }

        // what row i's own injections (modify_gen_p / modify_sgen_p / modify_load_p)
        // take out of the active balance of the grid's targets, in MW and generator
        // convention: minus SbusPolicy::Vary::row_p_change_mw. 0 where the injection
        // does not vary (ContingencyAnalysis).
        template<class S = SbusPolicy, typename std::enable_if<S::supports_vary, int>::type = 0>
        real_type _row_injection_change_lost_mw(size_t i) const {
            return -sbus_policy_.row_p_change_mw(static_cast<Eigen::Index>(i));
        }
        template<class S = SbusPolicy, typename std::enable_if<!S::supports_vary, int>::type = 0>
        real_type _row_injection_change_lost_mw(size_t) const { return 0.; }

        // the grid's own target of a slack unit, generator convention (a storage unit's
        // target is in load convention)
        real_type _grid_target_p_of(ViolationElementType el_type, int el_id) const {
            if(el_type == ViolationElementType::GENERATOR) return _grid_target_p(el_id);
            const Eigen::Ref<const RealVect> tgt = _grid_model.get_storage_target_p();
            return (el_id >= 0 && el_id < tgt.size()) ? -tgt(el_id) : 0.;
        }

        static const real_type * _find_row_new_p(const std::vector<std::vector<std::pair<int, real_type> > > & rows,
                                                 size_t i, int el_id){
            if(i >= rows.size()) return nullptr;
            const std::vector<std::pair<int, real_type> > & row = rows[i];
            auto it = std::lower_bound(row.begin(), row.end(), std::make_pair(el_id, real_type(0.)),
                                       [](const std::pair<int, real_type> & a, const std::pair<int, real_type> & b){
                                           return a.first < b.first; });
            if(it == row.end() || it->first != el_id) return nullptr;
            return &it->second;
        }

        // this row's active set-point of a slack unit (MW, generator convention): the
        // one the slack pre-pass wrote where it moved it, the row's own otherwise
        real_type _row_target_p(size_t i, ViolationElementType el_type, int el_id) const {
            // the target this row's outer loops moved it to (DistributedSlack), first
            if(i < _outer_results_.size()){
                const OuterRowResult & r = _outer_results_[i];
                const auto & moved_by_loops = (el_type == ViolationElementType::GENERATOR) ? r.gen_target_p : r.storage_target_p;
                auto it = std::lower_bound(moved_by_loops.begin(), moved_by_loops.end(), std::make_pair(el_id, real_type(0.)),
                                           [](const std::pair<int, real_type> & a, const std::pair<int, real_type> & b){ return a.first < b.first; });
                if(it != moved_by_loops.end() && it->first == el_id){
                    // a storage unit's, in the load convention: its injection is the opposite
                    return (el_type == ViolationElementType::GENERATOR) ? it->second : -it->second;
                }
            }
            return _row_prepass_target_p(i, el_type, el_id);
        }
        // ... before any outer loop moves it: the pre-pass's, or the row's own
        real_type _row_prepass_target_p(size_t i, ViolationElementType el_type, int el_id) const {
            if(el_type == ViolationElementType::GENERATOR){
                const real_type * moved = _find_row_new_p(_row_gen_new_p_, i, el_id);
                return moved != nullptr ? *moved : _gen_target_p_in_row(i, el_id);
            }
            const real_type * moved = _find_row_new_p(_row_sto_new_p_, i, el_id);
            return moved != nullptr ? *moved : _grid_target_p_of(el_type, el_id);
        }

        // whether the slack pre-pass took that unit out of this row's distributed slack
        bool _row_takes_no_share(size_t i, ViolationElementType el_type, int el_id) const {
            const std::vector<std::vector<int> > & rows =
                (el_type == ViolationElementType::GENERATOR) ? _row_sat_gens_ : _row_sat_storages_;
            if(i >= rows.size()) return false;
            return std::binary_search(rows[i].begin(), rows[i].end(), el_id);
        }

        // Row i's injection WITH the slack pre-pass correction: `_step_sbus` (the
        // row's own, or the fixed base vector by reference) plus this row's dP on the
        // participants' buses, written into `scratch`. In DC on a fixed-injection sweep
        // the base vector is the (real) dc_cache_.inj, which compute_one_powerflow
        // would otherwise fall back to on an empty Sbus.
        const CplxVect & _step_sbus_row(size_t i, CplxVect & scratch) const {
            const CplxVect & base = _step_sbus(i, scratch);
            const bool has_slack_dp = i < _row_slack_dp_pu_.size() && !_row_slack_dp_pu_[i].empty();
            const std::vector<std::pair<int, cplx_type> > * trip_dp = _row_sbus_dp(i);
            if(!has_slack_dp && trip_dp == nullptr) return base;
            if(&base != &scratch){
                if(base.size() > 0) scratch = base;
                else scratch = dc_cache_.inj.template cast<cplx_type>();
            }
            if(has_slack_dp){
                for(const std::pair<int, real_type> & bus_dp : _row_slack_dp_pu_[i]){
                    if(bus_dp.first < 0 || bus_dp.first >= scratch.size()) continue;
                    scratch(bus_dp.first) += cplx_type(bus_dp.second, 0.);
                }
            }
            if(trip_dp != nullptr){
                for(const std::pair<int, cplx_type> & bus_dp : *trip_dp){
                    if(bus_dp.first < 0 || bus_dp.first >= scratch.size()) continue;
                    scratch(bus_dp.first) += bus_dp.second;
                }
            }
            return scratch;
        }

        // what row i's contingency adds to its injection (see
        // YbusPolicy::Contingency::li_sbus_dp: the DC phase shifters and shunts it
        // disconnects, the loads and generators a ContingencyAnalysis contingency
        // trips), or nullptr if nothing -- always the case where Ybus does not vary
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        const std::vector<std::pair<int, cplx_type> > * _row_sbus_dp(size_t i) const {
            if(i >= ybus_policy_.li_sbus_dp.size() || ybus_policy_.li_sbus_dp[i].empty()) return nullptr;
            return &ybus_policy_.li_sbus_dp[i];
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        const std::vector<std::pair<int, cplx_type> > * _row_sbus_dp(size_t) const { return nullptr; }

        // the per-row lists of the pre-pass for a family (see _clear_slack_redistribution)
        std::vector<std::vector<std::pair<int, real_type> > > & _row_new_p_of(slack_redistribution::UnitKind kind){
            using slack_redistribution::UnitKind;
            switch(kind){
                case UnitKind::GENERATOR: return _row_gen_new_p_;
                case UnitKind::STORAGE: return _row_sto_new_p_;
                case UnitKind::LOAD: return _row_load_new_p_;
                default: return _row_sgen_new_p_;
            }
        }
        const std::vector<std::vector<std::pair<int, real_type> > > & _row_new_p_of(slack_redistribution::UnitKind kind) const {
            return const_cast<BaseBatchSweep *>(this)->_row_new_p_of(kind);
        }
        std::vector<std::vector<int> > & _row_sat_of(slack_redistribution::UnitKind kind){
            using slack_redistribution::UnitKind;
            switch(kind){
                case UnitKind::GENERATOR: return _row_sat_gens_;
                case UnitKind::STORAGE: return _row_sat_storages_;
                case UnitKind::LOAD: return _row_sat_loads_;
                default: return _row_sat_sgens_;
            }
        }
        // row i's injection of a unit that can join (MW, generator convention) before any
        // outer loop moves it: the pre-pass's, or the row's own target
        real_type _row_prepass_injection_mw(size_t i, slack_redistribution::UnitKind kind, int el_id) const {
            using slack_redistribution::UnitKind;
            const real_type * moved = _find_row_new_p(_row_new_p_of(kind), i, el_id);
            if(moved != nullptr) return *moved;
            switch(kind){
                case UnitKind::GENERATOR: return _gen_target_p_in_row(i, el_id);
                case UnitKind::STORAGE: return _grid_target_p_of(ViolationElementType::STORAGE, el_id);
                case UnitKind::LOAD: return -_load_target_p_in_row(i, el_id);
                default: return _sgen_target_p_in_row(i, el_id);
            }
        }

        // The pre-pass itself, once per compute() and after the per-row injections are
        // known (_prepare_sbus_varying) and the masks / generator contingencies settled.
        // For each row: what it loses, in MW and generator convention, is
        //   (a) the generators it disconnects (a ScenarioSweep generator contingency,
        //       slack or not): their ROW set-point (SbusPolicy::Vary::fill_row already
        //       takes them out of the row's injection, so their power IS what the
        //       remaining machines have to make up), plus
        //   (b) the elements stranded on the buses it masks, element by element
        //       (generators not already counted in (a), static generators, minus loads,
        //       storage units and shunts, plus the HVDC converters stranded there: the
        //       in-main converter of their line keeps injecting, see HvdcLineContainer,
        //       so what the balance loses is the stranded station's own setpoint) --
        //       their rows are masked in the solve, so the balance loses their net
        //       injection. Element-wise rather than the real part of the row's
        //       injection over the masked buses, which in DC would count the
        //       phase-shifter term, plus
        //   (c) what the row's own injections take out of the balance of the grid's
        //       targets (a ScenarioSweep's modify_gen_p / modify_sgen_p /
        //       modify_load_p): sum(target - row) over the generators and static
        //       generators minus the same over the loads, every element of the solved
        //       system counted -- those (a) and (b) then take out included, at their
        //       row value, so nothing is counted twice, plus
        //   (d) what the row's topological action changes (set_topo_actions, see
        //       _row_topo_lost_mw): every unit it touches is counted where the ROW puts
        //       it, so (a) and (b) leave out a generator it moves and a load / storage
        //       unit it takes off its base bus. A unit moved inside the main component
        //       loses nothing, nor does a bus the row leaves empty: what stood there
        //       stands elsewhere.
        // A line or transformer that leaves the grid connected loses no injection:
        // the change in the losses it causes stays with the solve's distributed slack.
        // The participants are the units that can join (generators, storage units, loads and
        // static generators) left in the main component and not disconnected by the row,
        // each on the bus the row gives it; slack_redistribution::prebalance_active_power does
        // the rest.
        void _prepare_slack_redistribution(size_t nb_steps){
            _clear_slack_redistribution();
            if(!_prebalance_active_power_) return;
            using slack_redistribution::Participant;
            using slack_redistribution::UnitKind;

            _row_slack_dp_pu_.assign(nb_steps, std::vector<std::pair<int, real_type> >());
            _row_gen_new_p_.assign(nb_steps, std::vector<std::pair<int, real_type> >());
            _row_sto_new_p_.assign(nb_steps, std::vector<std::pair<int, real_type> >());
            _row_sat_gens_.assign(nb_steps, std::vector<int>());
            _row_sat_storages_.assign(nb_steps, std::vector<int>());
            _row_load_new_p_.assign(nb_steps, std::vector<std::pair<int, real_type> >());
            _row_sgen_new_p_.assign(nb_steps, std::vector<std::pair<int, real_type> >());
            _row_sat_loads_.assign(nb_steps, std::vector<int>());
            _row_sat_sgens_.assign(nb_steps, std::vector<int>());
            const bool outer = _algo.supports_outer_loops();
            if(outer) _row_lost_p_mw_.assign(nb_steps, std::numeric_limits<real_type>::quiet_NaN());

            const auto & generators = _grid_model.get_generators();
            const auto & sgens = _grid_model.get_static_generators();
            const auto & loads = _grid_model.get_loads();
            const auto & storages = _grid_model.get_storages();
            const auto & shunts = _grid_model.get_shunts();
            const SolverBusIdVect & id2s = active_layout().id_me_to_solver;
            const real_type sn_mva = _grid_model.get_sn_mva();
            const real_type eps_mw = slack_redistribution::default_eps_mw;
            const int nb_gen = generators.nb();
            const std::vector<bool> & gen_status = generators.get_status();
            const GlobalBusIdVect & gen_bus = generators.get_bus_id();

            std::vector<Participant> units;
            std::vector<real_type> new_inj;
            std::vector<char> saturated;
            for(size_t i = 0; i < nb_steps; ++i){
                if(i < _skip_mask.size() && _skip_mask[i]) continue;
                if(_row_is_batch_unsupported(i)) continue;
                const std::vector<int> * masked = _row_masked_ids(i);
                const auto in_island_solver = [masked](int bus_solver){
                    if(masked == nullptr || bus_solver < 0) return false;
                    return std::binary_search(masked->begin(), masked->end(), bus_solver);
                };
                const auto in_island = [&](int bus_me){ return in_island_solver(id2s[bus_me].cast_int()); };
                const auto gen_off = [this, i](int gen_id){ return this->_gen_off_in_row(i, gen_id); };
                const auto gen_p_row = [this, i](int gen_id){ return this->_gen_target_p_in_row(i, gen_id); };

                // (a) the generators this row disconnects (one its action moves is off its
                // base bus too, and counted in (d) where it lands)
                real_type lost_mw = 0.;
                for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
                    if(!gen_status[gen_id]) continue;
                    if(gen_bus(gen_id).cast_int() == BaseConstants::_deactivated_bus_id) continue;
                    if(!gen_off(gen_id)) continue;
                    if(_gen_placed_in_row(i, gen_id)) continue;
                    lost_mw += gen_p_row(gen_id);
                }
                // (b) the elements stranded on the masked buses
                if(masked != nullptr){
                    lost_mw += slack_redistribution::sum_setpoints_if(
                        generators, 1., in_island,
                        [&](int gen_id){ return gen_off(gen_id) ? 0. : gen_p_row(gen_id); });
                    lost_mw += slack_redistribution::sum_setpoints_if(
                        sgens, 1., in_island, [this, i](int sgen_id){
                            return this->_sgen_off_in_row(i, sgen_id) ? 0. : this->_sgen_target_p_in_row(i, sgen_id); });
                    lost_mw += slack_redistribution::sum_setpoints_if(
                        loads, -1., in_island, [this, i](int load_id){
                            return this->_load_leaves_base_bus(i, load_id) ? 0. : this->_load_target_p_in_row(i, load_id); });
                    lost_mw += slack_redistribution::sum_setpoints_if(
                        storages, -1., in_island, [this, i, &storages](int storage_id){
                            return this->_storage_leaves_base_bus(i, storage_id) ? 0. : storages.get_target_p()(storage_id); });
                    lost_mw += slack_redistribution::sum_setpoints_if(
                        shunts, -1., in_island, [this, i, &shunts](int shunt_id){
                            return this->_shunt_off_in_row(i, shunt_id) ? 0. : shunts.get_target_p()(shunt_id); });
                    lost_mw += slack_redistribution::sum_hvdc_station_setpoints_if(
                        _grid_model.get_dclines(), in_island, [this, i](int hvdc_id){ return this->_hvdc_off_in_row(i, hvdc_id); });
                }
                // (c) the row's own injection change
                lost_mw += _row_injection_change_lost_mw(i);
                // (d) what the row's topological action moves, disconnects or reactivates
                lost_mw += _row_topo_lost_mw(i, in_island_solver);
                // (e) the loads, shunts, static generators, storage units and hvdc lines the row's contingency trips
                // (its generators are (a)): their injection leaves the balance, stranded or
                // not ((b) leaves them out)
                lost_mw += _row_trip_lost_mw(i);
                if(outer){
                    // the DistributedSlack loop shares it (see OuterRowView::lost_p_mw). Even
                    // when it is nothing at the grid's targets: the loop counts the units the
                    // row loses at the targets in force, which a row resumed from the "n"
                    // solve takes from that solve (a unit at 0 MW in the grid that the "n"
                    // solve's DistributedSlack moved up loses that much); it then decides
                    // itself whether anything is left to share
                    _row_lost_p_mw_[i] = lost_mw;
                    continue;
                }
                if(std::abs(lost_mw) <= eps_mw) continue;

                units.clear();
                const auto keep_bus = [&in_island](int bus_me){ return !in_island(bus_me); };
                slack_redistribution::append_participants(
                    generators, UnitKind::GENERATOR, 1., keep_bus, gen_off, gen_p_row, units);
                _append_topo_gen_participants(i, in_island_solver, units);
                slack_redistribution::append_participants(
                    storages, UnitKind::STORAGE, -1., keep_bus,
                    [this, i](int storage_id){ return this->_storage_leaves_base_bus(i, storage_id); },
                    [&storages](int storage_id){ return storages.get_target_p()(storage_id); }, units);
                _append_topo_storage_participants(i, in_island_solver, units);
                slack_redistribution::append_participants(
                    loads, UnitKind::LOAD, slack_redistribution::injection_sign(UnitKind::LOAD), keep_bus,
                    [this, i](int load_id){ return this->_load_leaves_base_bus(i, load_id); },
                    [this, i](int load_id){ return this->_load_target_p_in_row(i, load_id); }, units);
                _append_topo_load_participants(i, in_island_solver, units);
                slack_redistribution::append_participants(
                    sgens, UnitKind::SGEN, slack_redistribution::injection_sign(UnitKind::SGEN), keep_bus,
                    [this, i](int sgen_id){ return this->_sgen_off_in_row(i, sgen_id); },
                    [this, i](int sgen_id){ return this->_sgen_target_p_in_row(i, sgen_id); }, units);
                // the weights the row gives some units (set_gen_slack_weights) stand for theirs
                _apply_row_slack_weights(i, keep_bus, units);
                if(units.empty()) continue;  // the row's own fallback stays (see _row_slack_weights)

                const slack_redistribution::Report report = slack_redistribution::prebalance_active_power(
                    units, lost_mw, eps_mw, new_inj, saturated);

                std::vector<std::pair<int, real_type> > & dp_row = _row_slack_dp_pu_[i];
                for(size_t k = 0; k < units.size(); ++k){
                    const real_type dp_mw = new_inj[k] - units[k].injection_mw;
                    if(std::abs(dp_mw) > BaseConstants::_tol_equal_float){
                        // the participants are listed by family then by id, so each
                        // per-family list comes out sorted
                        _row_new_p_of(units[k].kind)[i].push_back(std::make_pair(units[k].el_id, new_inj[k]));
                        const int bus_solver = id2s[units[k].bus].cast_int();
                        if(bus_solver >= 0) dp_row.push_back(std::make_pair(bus_solver, dp_mw / sn_mva));
                    }
                    // a unit that only can join (or a held one) was never in the Newton's share
                    if(saturated[k] && units[k].in_slack) _row_sat_of(units[k].kind)[i].push_back(units[k].el_id);
                }
                // every unit of the slack saturated: `saturated` is all zero, they all stay in
                // this row's slack (see slack_redistribution::prebalance_active_power)
                (void) report;
                // one entry per bus: merge the units sharing one
                if(dp_row.size() > 1){
                    std::sort(dp_row.begin(), dp_row.end(),
                              [](const std::pair<int, real_type> & a, const std::pair<int, real_type> & b){
                                  return a.first < b.first; });
                    std::vector<std::pair<int, real_type> > merged;
                    merged.reserve(dp_row.size());
                    for(const std::pair<int, real_type> & bus_dp : dp_row){
                        if(!merged.empty() && merged.back().first == bus_dp.first) merged.back().second += bus_dp.second;
                        else merged.push_back(bus_dp);
                    }
                    dp_row.swap(merged);
                }
            }
        }

        // the controllers of the voltage-control groups row i trips, for its solves
        void _apply_row_tripped_controllers(size_t i, AlgorithmSelector & algo) const {
            if(!_voltage_reach_.empty()){
                const MovedControls * moved = _moved_controls(i);
                algo.set_row_voltage_control(moved != nullptr ? moved->row : VoltageControlRow());
            }
            if(!_row_tripped_droop_lines_.empty()) algo.set_tripped_hvdc_lines(_row_tripped_droop_lines_[i]);
            if(_row_tripped_controllers_.empty()) return;
            algo.set_tripped_voltage_controllers(_row_tripped_controllers_[i]);
        }

        // whether row i turns some switchable bus PQ -- only then is the algorithm's
        // pinning (all switchable buses, its resting state) worth touching: every
        // set_pv_pinned_buses call marks the mask positions dirty, which costs a pass
        // over the Jacobian's nonzeros at the next fill.
        bool _row_flips_pv(size_t i) const {
            return _has_pv_switching() && i < _row_pv_pinned_.size() && _row_pv_pinned_[i] != _switchable_buses_;
        }

        // per-worker row loop: NON mask-mode path, shared by every instantiation. `rows`
        // hands out the rows this worker solves (see RowSource).
        void _run_range(RowSource & rows,
                        AlgorithmSelector & algo, AlgoControl & control,
                        Eigen::SparseMatrix<cplx_type> & Ybus,
                        const Eigen::Ref<const CplxVect> & Vinit_solver,
                        bool ac_solver_used, int max_iter, real_type tol_solver,
                        int & nb_solved, int & nb_converged, double & timer_solver, double & timer_modif_ybus,
                        int & first_diverging_step, std::exception_ptr & err,
                        bool needs_solver_init);
        void _run_one_step(size_t i, AlgorithmSelector & algo, AlgoControl & control,
                           Eigen::SparseMatrix<cplx_type> & Ybus, CplxVect & V,
                           CplxVect & sbus_scratch, RealVect & sw_scratch,
                           bool ac_solver_used, int max_iter, real_type tol_solver,
                           int & nb_solved, int & nb_converged, double & timer_solver, double & timer_modif_ybus,
                           bool & conv, bool & invertible, OuterRowView * row_view);

        // per-worker row loop: mask-mode path (ContingencyAnalysis AND ScenarioSweep --
        // shared, using _step_sbus(cont_id) instead of a hardcoded fixed ac_cache_.inj so it
        // picks up per-row injections on ScenarioSweep; a no-op change for
        // ContingencyAnalysis, whose overload of _step_sbus still returns ac_cache_.inj).
        // Only ever called from _maybe_run_range_masked below, itself only ever
        // called from compute() (non-template, .cpp-confined) -- safe to stay
        // declared here / defined out-of-line in BaseBatchSweep.cpp.
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _run_range_masked(RowSource & rows,
                               AlgorithmSelector & algo, AlgoControl & control,
                               Eigen::SparseMatrix<cplx_type> & Ybus,
                               const Eigen::Ref<const CplxVect> & Vinit_solver,
                               bool ac_solver_used, int max_iter, real_type tol, real_type sn_mva,
                               double & timer_modif_ybus, int & nb_solved, int & nb_converged, double & timer_solver,
                               int & first_diverging_step, std::exception_ptr & err, bool needs_solver_init)
        {
            // the row as the outer loops see it, for an algorithm that runs them
            OuterRowView row_view;
            const bool outer = algo.supports_outer_loops();
            try {
                CplxVect V;
                CplxVect sbus_scratch;   // this row's injection, where it varies
                RealVect sw_scratch;
                if(needs_solver_init) control.tell_all_changed();
                // the loop's invariant: between two rows the algorithm masks nothing
                // and pins every switchable bus, so a row that strands nothing and
                // flips nothing leaves both alone (each call would cost a pass over the
                // Jacobian's nonzeros at the next fill). Established once here rather
                // than assumed of a member algorithm a previous compute() may have left
                // mid-row.
                algo.set_masked_buses(_base_masked_);
                if(_has_pv_switching()) algo.set_pv_pinned_buses(_switchable_buses_);

                size_t cont_id = 0;
                while(rows.next(cont_id)){
                    _zero_result_row(cont_id);
                    const std::vector<Coeff> & coeffs_modif = ybus_policy_.li_coeffs[cont_id];
                    bool conv = false;
                    bool do_store = false;
                    // the row was solved, and failed (its violations then say why)
                    bool solve_failed = false;
                    LimitViolationType div_reason = LimitViolationType::NOT_SIMULATED;

                    // same as _run_one_step: a row whose gen_v set-points contradict
                    // each other asks for a magnitude no solution can hold, so it is
                    // skipped before the solver rather than silently resolved by
                    // whichever generator set_vm visits last (_row_gen_v_conflicts)
                    if(!_skip_mask[cont_id] && !_row_is_batch_unsupported(cont_id) && !_row_gen_v_conflicts(cont_id)){
                        const std::vector<int> & masked = _li_masked[cont_id];
                        auto t1 = CustTimer();
                        YbusPolicy::Contingency::remove_from_Ybus(Ybus, coeffs_modif, ac_solver_used, algo);
                        timer_modif_ybus += t1.duration();

                        _apply_row_tripped_controllers(cont_id, algo);
                        const bool own_mask = masked != _base_masked_;
                        if(own_mask) algo.set_masked_buses(masked);
                        // generator contingencies: release the pinning of the buses
                        // this row turns PQ, keep it on the others
                        const bool flips = _row_flips_pv(cont_id);
                        if(flips) algo.set_pv_pinned_buses(_row_pv_pinned(cont_id));
                        const CplxVect * seed_v = _row_seed_v(cont_id);
                        if(seed_v != nullptr) V = *seed_v;
                        else V = Vinit_solver;
                        if(outer && _row_restarts_outer_loops_from_solved_v(cont_id)) _seed_vm_at_set_points(V);
                        _apply_step_gen_v(cont_id, V);
                        _apply_step_topo_seed(cont_id, V);
                        _apply_step_dc_vm_reset(cont_id, V);
                        _apply_step_vc_v_set(cont_id, algo);
                        bool no_unit = false;
                        const RealVect & sw = _masked_slack_weights(masked, _row_slack_weights(cont_id, sw_scratch, no_unit),
                                                                    sw_scratch, no_unit);
                        const CplxVect & sb = _step_sbus_row(cont_id, sbus_scratch);
                        // a DC row's Pbus is its own (injections, slack pre-pass, phase
                        // shifters it disconnects), and the DC algorithm re-reads it only
                        // when told to: before EVERY row, the first one included -- the
                        // algorithm last saw the base case's
                        if(!ac_solver_used) control.tell_recompute_sbus();
                        if(outer){
                            _fill_outer_row_view(cont_id, &masked, row_view);
                            _set_outer_row_resume(cont_id, row_view);
                            algo.set_outer_row_view(&row_view);
                        }
                        const LinearSolverStats lin_before = algo.get_linear_solver_stats_before_solve();
                        conv = compute_one_powerflow(algo, control, nb_solved, nb_converged, timer_solver, Ybus, V, sb,
                                                     active_layout().slack_bus_id_solver.as_eigen(), sw,
                                                     active_layout().bus_pv.as_eigen(), active_layout().bus_pq.as_eigen(), max_iter, tol / sn_mva);
                        _record_row_solve_stats(cont_id, algo, lin_before);
                        if(needs_solver_init){ control.tell_none_changed(); needs_solver_init = false; }
                        // before the two restores below, and before the Ybus is put
                        // back: see _maybe_store_jacobian (and _record_row_physical, which
                        // reads the mismatch of the system this row solved)
                        if(conv){
                            _record_row_balance(cont_id, algo, Ybus, V, sw, no_unit, sb, &masked);
                            _maybe_store_jacobian(cont_id, algo);
                            _record_row_physical(cont_id, algo, V, sw, sb);
                            _record_row_gen_results(cont_id, algo, Ybus, V, sw, sb);
                            _maybe_keep_row_resume(cont_id, algo);
                        }
                        if(own_mask) algo.set_masked_buses(_base_masked_);
                        if(flips) algo.set_pv_pinned_buses(_switchable_buses_);

                        auto t2 = CustTimer();
                        YbusPolicy::Contingency::readd_to_Ybus(Ybus, coeffs_modif, ac_solver_used, algo);
                        timer_modif_ybus += t2.duration();

                        if(conv){
                            for(int b : masked) if(b >= 0 && b < V.size()) V(b) = cplx_type(0., 0.);
                            do_store = true;
                        } else {
                            solve_failed = true;
                        }
                    } else {
                        // a row the connectivity check skipped is never marked unsupported (see
                        // _mark_row_batch_unsupported): the two do not overlap
                        div_reason = _row_is_batch_unsupported(cont_id) ? LimitViolationType::BATCH_UNSUPPORTED
                                                               : LimitViolationType::NOT_SIMULATED;
                    }

                    if(do_store) _voltages.raw().row(cont_id)(active_layout().id_solver_to_me.as_eigen()) = V.array();
                    else if(first_diverging_step < 0) first_diverging_step = static_cast<int>(cont_id);

                    _converged_mask_[cont_id] = do_store ? 1 : 0;
                    if(_compute_limit_violations_){
                        _converged[cont_id] = do_store ? 1 : 0;
                        if(solve_failed){
                            _append_row_failure(cont_id, _violations[cont_id]);
                        } else if(!do_store){
                            _violations[cont_id].push_back(LimitViolation{
                                ViolationElementType::GRID, -1, 0, div_reason,
                                std::numeric_limits<real_type>::quiet_NaN(),
                                std::numeric_limits<real_type>::quiet_NaN()});
                        } else {
                            _record_row_violations(cont_id, V, &_li_masked[cont_id]);
                        }
                    }
                }
            } catch(...) {
                err = std::current_exception();
            }
            if(err) _zero_result_rows_left(rows);
            // the view dies here: the algorithm must not keep pointing at it
            if(outer) algo.set_outer_row_view(&_base_row_view_);
        }
        // dispatch into _run_range_masked only where it exists (ContingencyAnalysis
        // AND ScenarioSweep); unreachable on TimeSeries/InjectionSweep
        // (_handle_disconnected_grid can never be true there -- no setter reaches it).
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _maybe_run_range_masked(RowSource & rows,
                                     AlgorithmSelector & algo, AlgoControl & control,
                                     Eigen::SparseMatrix<cplx_type> & Ybus,
                                     const Eigen::Ref<const CplxVect> & Vinit_solver,
                                     bool ac_solver_used, int max_iter, real_type tol, real_type sn_mva,
                                     double & timer_modif_ybus, int & nb_solved, int & nb_converged, double & timer_solver,
                                     int & first_diverging_step, std::exception_ptr & err, bool needs_solver_init){
            _run_range_masked(rows, algo, control, Ybus, Vinit_solver, ac_solver_used,
                              max_iter, tol, sn_mva, timer_modif_ybus, nb_solved, nb_converged, timer_solver,
                              first_diverging_step, err, needs_solver_init);
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _maybe_run_range_masked(RowSource &, AlgorithmSelector &, AlgoControl &,
                                     Eigen::SparseMatrix<cplx_type> &, const Eigen::Ref<const CplxVect> &,
                                     bool, int, real_type, real_type, double &, int &, int &, double &,
                                     int &, std::exception_ptr &, bool){
            throw std::logic_error("unreachable: handle_disconnected_grid cannot be set on this instantiation");
        }

        // ----- threading spawn: 2-way (per-thread Ybus copy vs shared ac_cache_.mat) ------
        // Only ever called from compute() (non-template, .cpp-confined): safe to
        // stay declared here / defined out-of-line in BaseBatchSweep.cpp.
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _compute_threaded(size_t nb_steps, const CplxVect & Vinit_solver, bool ac_solver_used,
                               int max_iter, real_type tol, real_type sn_mva, double & timer_thread_init);
        template<class Y = YbusPolicy, typename std::enable_if<Y::supports_contingency, int>::type = 0>
        void _compute_threaded(size_t nb_steps, const CplxVect & Vinit_solver, bool ac_solver_used,
                               int max_iter, real_type tol, real_type sn_mva, double & timer_thread_init);

        // ----- flow-cleanup dispatch (zero the flow through a disconnected branch)-
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _maybe_check_results_match_defaults(const std::string &) {}
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _maybe_check_results_match_defaults(const std::string & fun_name) const {
            const size_t nb_res = static_cast<size_t>(_nb_result_rows());
            if(nb_res != ybus_policy_.li_defaults.size()){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << fun_name << ": the results were computed for "
                     << nb_res << " contingency(ies) but the object now holds " << ybus_policy_.li_defaults.size()
                     << ". The contingency set was modified (add_n1 / remove_n1 / ...) after the "
                        "last compute(); call compute() again before reading the flows.";
                throw std::runtime_error(exc_.str());
            }
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void _maybe_check_results_match_defaults(const std::string & fun_name) const {
            if(_results_stale_){
                std::ostringstream exc_;
                exc_ << algo_name() << "::" << fun_name << ": the injections and/or the contingency "
                        "masks were modified (modify_gen_p / modify_sgen_p / modify_load_p / "
                        "modify_load_q / set_contingency_lines / set_contingency_trafos / "
                        "set_contingency_gens / set_contingency_shunts / set_contingency_loads / set_contingency_sgens / set_contingency_storages / set_contingency_svcs / set_contingency_hvdcs / "
                        "set_topo_actions) after the "
                        "last compute(); call compute() again before reading the flows.";
                throw std::runtime_error(exc_.str());
            }
        }

        // the voltage of a bus the row empties reads 0, and the flows of what it trips there NaN
        bool _solved_with_an_emptied_bus(size_t row) const {
            return row < _row_emptied_buses_.size() && !_row_emptied_buses_[row].empty() &&
                   row < _converged_mask_.size() && _converged_mask_[row] != 0;
        }
        template<class Y = YbusPolicy, typename std::enable_if<!Y::supports_contingency, int>::type = 0>
        void _maybe_clean_flows(bool) {}
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && !S::supports_vary, int>::type = 0>
        void _maybe_clean_flows(bool is_amps){
            auto timer = CustTimer();
            size_t cont_id = 0;
            for(const auto & branches_out: _branches_out_vect()){
                // a branch opened at one end only reads 0 too (see add_contingency)
                for(auto l_id : branches_out){
                    real_type & el = is_amps ? _amps_flows.raw()(cont_id, l_id): _active_power_flows.raw()(cont_id, l_id);
                    if(isfinite(el) || _solved_with_an_emptied_bus(cont_id)) el = 0.;
                }
                ++cont_id;
            }
            if (is_amps) _timer_compute_A += timer.duration();
            else _timer_compute_P += timer.duration();
        }
        template<class Y = YbusPolicy, class S = SbusPolicy,
                 typename std::enable_if<Y::supports_contingency && S::supports_vary, int>::type = 0>
        void _maybe_clean_flows(bool is_amps){
            auto timer = CustTimer();
            const Eigen::Index nb_steps = _nb_result_rows();
            // the masks and the row's topological action alike (branch_ids_for_row
            // merges them): a branch the row disconnected carries no flow
            for(Eigen::Index row = 0; row < nb_steps; ++row){
                for(int br_id : ybus_policy_.branch_ids_for_row(row, n_line_)){
                    real_type & el = is_amps ? _amps_flows.raw()(row, br_id) : _active_power_flows.raw()(row, br_id);
                    if(isfinite(el) || _solved_with_an_emptied_bus(static_cast<size_t>(row))) el = 0.;
                }
            }
            if (is_amps) _timer_compute_A += timer.duration();
            else _timer_compute_P += timer.duration();
        }

    private:
        YbusPolicy ybus_policy_;
        SbusPolicy sbus_policy_;

        // ----- per-row seeds (ScenarioSweep, set_row_seeds) -------------------------
        // a registration, as the actions: kept until clear() or the next call
        std::vector<BatchRowSeed> _row_seeds_;
        std::vector<int> _row_seed_of_;
        // each seed on this compute()'s solver labelling, completed with the batch's seed
        // where it holds nothing (see _prepare_row_seeds): built before the rows run, read
        // by every worker
        std::vector<CplxVect> _row_seed_solver_;

        // ----- remedial actions (ContingencyAnalysis, add_strategy) -----------------
        // registrations: the actions (checked against the grid) and the (contingency,
        // action) pairs, in the order they were added
        std::vector<TopoAction> _remedial_actions_;
        std::vector<std::pair<ContingencyElements, int> > _strategies_;
        // the same pairs, per contingency its actions: what add_strategy checks a new one
        // against, in a lookup rather than a scan of _strategies_ (one contingency copy each)
        std::map<ContingencyElements, std::set<int> > _strategy_actions_;
        StrategyCondition _strategy_condition_ = StrategyCondition::ALWAYS;
        bool _strategy_warm_start_ = true;
        // results of the last compute(): per strategy, its row in _strategy_sweep_ (-1: not
        // simulated) and why it was not ("" when it was); the sweep that solved them
        std::vector<int> _strategy_rows_;
        std::vector<std::string> _strategy_skip_reasons_;
        // (shared: a caller may keep it past the next compute(), which builds a new one)
        std::shared_ptr<BaseBatchSweep<YbusPolicy, ::ls2g::SbusPolicy::Vary, INIT> > _strategy_sweep_;
        // the contingency rows whose state a strategy resumes from: where each one's outer
        // loops ended (null where none ran, or the row did not converge), filled by the
        // workers (each row by the one that solves it)
        std::vector<char> _keep_row_resume_;
        std::vector<std::shared_ptr<const OuterResumePoint> > _row_resume_points_;

        // aggregate status (1: success, 0: failure); meaningful only where
        // SbusPolicy::supports_vary (get_status() is gated accordingly). Plain,
        // always-present -- a single int costs nothing on the other instantiations.
        int _status = 1;

        // row-count lock shared by every setter (modify_* on the Sbus side,
        // set_contingency_lines/trafos on the Ybus side): -1 = not yet established.
        Eigen::Index _nb_steps_locked = -1;

        // set by every row-locked setter (_lock_or_check_nb_steps -- modify_gen_p /
        // modify_sgen_p / modify_load_p / modify_load_q / set_contingency_lines /
        // set_contingency_trafos), cleared on a successful compute(): guards
        // compute_flows()/compute_power_flows() on ScenarioSweep (Contingency && Vary)
        // against reading _voltages left over from a PREVIOUS compute() while
        // _maybe_clean_flows zeroes flows according to a mask/injection that was
        // re-set (same row count, different content) since -- unlike
        // ContingencyAnalysis's own _maybe_check_results_match_defaults, a row-count
        // comparison cannot catch this here: set_contingency_lines/trafos can only
        // ever replace a row's content, the row-count lock already forbids changing
        // the row count itself. Plain, always-present; only read on
        // (Contingency, Vary) (see _maybe_check_results_match_defaults below).
        bool _results_stale_ = false;

        // "handle disconnected grid" mode + limit violations: plain, always-present
        // state (SFINAE-gated methods above restrict who can reach it); empty /
        // false on every instantiation but ContingencyAnalysis.
        bool _handle_disconnected_grid = false;
        // whether _algo (the single-threaded / member algo -- each per-thread one is
        // freshly spawned and told directly, see _compute_threaded) has already been
        // told may_mask_voltage_control(true): sparsity only needs a forced rebuild
        // (tell_pv_changed()) the first time a compute() actually turns masking on,
        // see _maybe_prepare_masks().
        bool _voltage_control_may_mask_wired_ = false;
        // generator contingencies (ScenarioSweep only; plain, always-present state,
        // like everything else here -- the SFINAE-gated methods above restrict who
        // can fill it, and it stays empty on every other instantiation). Rebuilt by
        // _maybe_prepare_gen_contingency at each compute().
        //   _switchable_buses_    : solver bus ids that can flip PV -> PQ in SOME row,
        //                           sorted; each owns a reserved Vm unknown + Q
        //                           equation for the whole sweep.
        //   _row_pv_to_pq_        : per row, the switchable buses that actually flip
        //                           (sorted). Empty vector == that row keeps them all PV.
        //   _row_slack_gens_off_  : per row, the disconnected generators that carried a
        //                           non-zero distributed-slack weight. Usually empty.
        //   _pinnable_pq_buses_   : the base-PQ buses some row pins PV (a reactivated or
        //                           moved generator, set_topo_actions), sorted; declared
        //                           switchable to the algorithm, never pinned at rest
        //                           (see _push_switchable_to_algo).
        //   _row_pv_pinned_       : per row, the buses to pin PV (sorted): the switchable
        //                           ones still PV plus the base-PQ buses a reactivated
        //                           generator pins (set_topo_actions).
        //   _row_vm_seed_         : per row, (solver bus, |V|) of the latter, seeded before
        //                           the solve.
        //   _pv_pinning_active_   : whether any row pins differently from the resting
        //                           state (every switchable bus pinned, nothing else).
        // the grid's outer loops, for their triggers (see _record_outer_detect)
        std::vector<std::shared_ptr<BaseOuterLoop> > _outer_detect_loops_;
        bool _gen_contingency_active_ = false;
        std::vector<int> _switchable_buses_;
        std::vector<int> _pinnable_pq_buses_;
        std::vector<std::vector<int> > _row_pv_to_pq_;
        std::vector<std::vector<int> > _row_pv_pinned_;
        std::vector<std::vector<std::pair<int, real_type> > > _row_vm_seed_;
        bool _pv_pinning_active_ = false;
        std::vector<std::vector<int> > _row_slack_gens_off_;
        // per row, the storage units taking part in the slack its topological action
        // disconnects (_maybe_resolve_topology), for _row_slack_weights as well
        std::vector<std::vector<int> > _row_slack_storages_off_;
        // per row, the loads / static generators of the slack it takes out
        // (_prepare_slack_load_sgen_trips), for _row_slack_weights as well
        std::vector<std::vector<int> > _row_slack_loads_off_;
        std::vector<std::vector<int> > _row_slack_sgens_off_;
        // topological actions (ScenarioSweep only; plain, always-present state like
        // the above). topo_actions_ is a registration (one checked TopoAction per
        // row, see set_topo_actions); _row_topo_ is the plan each row plays: its action
        // resolved against the grid (L1, _maybe_topo_union, kept in _row_topo_l1_) less what
        // its contingency takes out (L2, _contingency_wins), and _topology_active_ what
        // _maybe_resolve_topology made of them for this batch (L2).
        std::vector<TopoAction> topo_actions_;
        std::vector<RowTopoPlan> _row_topo_;
        // each action resolved against the grid, before its row's contingency filters it
        // (_contingency_wins): L1, with the union layout it is read off
        std::vector<RowTopoPlan> _row_topo_l1_;
        bool _topology_active_ = false;
        // a row whose action the batch does not support yet: refused (the whole compute()
        // raises) unless _topo_refusals_per_row_, which a ContingencyAnalysis sets on its
        // strategies' sweep -- that row alone is then left out, BATCH_UNSUPPORTED with the
        // reason (_refuse_row_topo). Per row, the reason (empty: none), sized by
        // _maybe_resolve_topology
        bool _topo_refusals_per_row_ = false;
        std::vector<std::string> _row_topo_refusal_;
        // whether the policies hold the resolution of the registered actions (see
        // get_row_disconnected_branches): set at the end of _maybe_resolve_topology,
        // dropped with the batch inputs
        bool _topo_resolved_ = false;
        // L2, what the switches do to the rows (_prepare_projected_trips): does it empty a bus in
        // any of them, the rows it puts on buses the base grid does not have, and the cells it set
        // in the masks of a ScenarioSweep, with the masks it made for that
        struct ProjectedCell { TerminalKind kind; Eigen::Index row; Eigen::Index col; };
        bool _projection_active_ = false;
        std::set<size_t> _rows_on_other_buses_;
        std::vector<ProjectedCell> _projected_cells_;
        std::set<TerminalKind> _projected_masks_;
        std::vector<ContingencyElements> _registered_rows_;  // what each contingency names, in row order
        // L2, per row: the base buses its action (or its switches) leaves with no element (see
        // _emptied_buses), masked without stranding anything
        std::vector<std::vector<int> > _row_emptied_buses_;
        // L2, per row: the buses its action puts something on (see _placed_buses)
        std::vector<std::vector<int> > _row_placed_buses_;
        // L1: the buses the actions use (gridmodel ids, sorted), those of them empty in
        // the base grid, and the (bus, bus) pairs a row's branch placement writes
        std::vector<int> _topo_used_buses_me_;
        std::vector<int> _extra_buses_me_;
        std::vector<std::pair<int, int> > _union_edges_me_;
        // L2: the extra buses in solver numbering (sorted): masked in the "n" case and in
        // every row that does not use them -- the masked loop's resting state
        std::vector<int> _base_masked_;
        // OLF-style bounded slack redistribution (see _prepare_slack_redistribution):
        // the option, and the per-row data it builds at each compute()
        bool _prebalance_active_power_ = false;
        std::vector<std::vector<std::pair<int, real_type> > > _row_slack_dp_pu_;
        SlackWeightTable _gen_slack_weights_;
        SlackWeightTable _storage_slack_weights_;

        // per-row solve statistics of the last compute(): see get_row_nb_iter
        std::vector<double> _row_solve_time_;
        std::vector<int> _row_nb_iter_;
        std::vector<ErrorType> _row_errors_;   // see get_row_errors
        // see get_active_power_balancing / get_active_power_mismatch (NaN where not converged)
        std::vector<real_type> _row_active_power_balancing_;
        std::vector<real_type> _row_active_power_mismatch_;
        // whether the layout's own weights are the e_ref fallback: no unit takes a share of the
        // balancing in the base case (see _row_slack_weights), set with the layout
        bool _base_no_unit_ = false;
        // see _select_ref_slack_and_masks: the bus (grid id) it chose as the batch's reference,
        // and the same when it is outside the slack list, until compute() adopts it
        int _chosen_ref_bus_ = -1;
        int _pending_ref_bus_ = -1;
        std::vector<LinearSolverStats> _row_lin_stats_;
        std::vector<int> _row_J_dim_;
        std::vector<int> _row_J_nnz_;
        // what the outer loops did on each row, when the algorithm runs them (empty otherwise)
        std::vector<OuterRowResult> _outer_results_;
        std::vector<std::vector<std::pair<int, real_type> > > _row_gen_new_p_;
        std::vector<std::vector<std::pair<int, real_type> > > _row_sto_new_p_;
        std::vector<std::vector<int> > _row_sat_gens_;
        std::vector<std::vector<int> > _row_sat_storages_;
        std::vector<std::vector<std::pair<int, real_type> > > _row_load_new_p_;
        std::vector<std::vector<std::pair<int, real_type> > > _row_sgen_new_p_;
        std::vector<std::vector<int> > _row_sat_loads_;
        std::vector<std::vector<int> > _row_sat_sgens_;
        std::vector<real_type> _row_lost_p_mw_;  // outer loops: see _clear_slack_redistribution
        // per contingency, the solver buses it strands (sorted, empty if none) and
        // whether the grid stays connected -- both settled by _prepare_connectivity
        // from bus_graph_, the DFS tree of the base graph built there.
        std::vector<std::vector<int> > _li_masked;
        std::vector<char> _cont_connected_;
        BusGraph bus_graph_;
        std::vector<char> _skip_mask;
        // the rows _skip_mask skips only because they strand the batch's reference slack
        // (L2, see _row_skipped_for_ref)
        std::vector<char> _row_skipped_for_ref_;
        // per row, the controllers of the voltage-control groups it trips (positions in the plan's
        // controller list, sorted). Empty when no row trips one (_maybe_prepare_gen_contingency).
        std::vector<std::vector<int> > _row_tripped_controllers_;
        // per row, the units whose voltage control it suspends, what they regulate having no bus in
        // it, sorted (TRAFO_SIDE_1 for a ratio tap changer, SHUNT for its sections). Empty when no
        // row suspends one (_prepare_regulated_elements).
        std::vector<std::vector<std::pair<TerminalKind, int> > > _row_suspended_;
        // the rows whose action moves a voltage control, and what they ask of the algorithm all
        // together (empty: none; _prepare_regulated_elements)
        std::map<size_t, MovedControls> _moved_controls_;
        VoltageControlReach _voltage_reach_;
        // per row, the lines in AC emulation it trips (ids). Empty when no row trips one (_check_hvdc_trips).
        std::vector<std::vector<int> > _row_tripped_droop_lines_;
        // per row, why the batch cannot solve it (empty: it can), see get_batch_unsupported_reasons.
        // Sized by _reset_batch_unsupported_rows, filled by the checks that used to refuse the whole
        // batch (_check_shunt_trips, _maybe_prepare_gen_contingency).
        std::vector<std::string> _row_batch_unsupported_reason_;
        // see set_batch_unsupported_fallback
        bool _batch_unsupported_fallback_ = false;
        bool _compute_limit_violations_ = false;
        real_type _violation_threshold_ = 1.0;
        real_type _violation_rel_tol_ = DEFAULT_VIOLATION_REL_TOL;
        std::vector<char> _converged;
        // twin of _converged above, but unconditional (every instantiation, not just
        // ContingencyAnalysis; not gated behind compute_limit_violations) -- see
        // converged_mask().
        std::vector<char> _converged_mask_;
        // L3: the reference slack bus (gridmodel id) the rows were solved with, and per row
        // the bus its angles are measured from, -1 for a row with no converged solution (see
        // get_row_angle_ref_bus)
        int _angle_ref_bus_ = -1;
        std::vector<int> _row_angle_ref_bus_;
        std::vector<std::vector<LimitViolation> > _violations;
        bool _converged_n_ = false;
        std::vector<LimitViolation> _violations_n_;
        ViolationIncreaseThresholds _violation_increase_thresholds_;
        // key (element type, id, side, violation type) -> value of the "n" violation, see
        // set_violation_increase_thresholds
        std::map<std::tuple<int, int, int, int>, real_type> _violations_n_index_;
        // physical-limit checks (every instantiation, see
        // set_compute_physical_violations). The plans are the routing the per-row checks
        // need and are rebuilt once per compute(), from the labelling the batch solves in
        // -- like every other solver-keyed thing here they mean nothing against another
        // labelling, so they are dropped with the results. The outer loops' own triggers need
        // no plan: each row's are read through its OuterRowView (see _record_outer_detect).
        bool _compute_physical_violations_ = false;
        // see set_compute_gen_results
        bool _compute_gen_results_ = false;
        RealMat _gen_results_;
        real_type _physical_tol_mva_ = 1e-4;
        real_type _physical_tol_vm_pu_ = 1e-4;
        // `_gen_pv_release_check_on_`: whether the algorithm of THIS compute() can feed the
        // reactive and voltage checks -- the loops' own and the PQ -> PV release one -- at
        // all (see _prepare_physical_check): false in DC
        bool _gen_pv_release_check_on_ = false;
        gen_pv_release_check::GenPvReleasePlan _gen_pv_release_plan_;
        gen_p_check::GenPPlan _gen_p_plan_;
        std::vector<std::vector<LimitViolation> > _physical_violations_;
        std::vector<LimitViolation> _physical_violations_n_;
        // per-row branch-id cache (ContingencyAnalysis only), refreshed once per
        // compute() call -- avoids rebuilding my_defaults_vect() per row / per thread.
        std::vector<std::vector<int> > _li_defaults_vect_cache_;

        double _timer_modif_Ybus = 0.;

        // base-case reuse (see set_reuse_base_case): whether L1 / L2 may be kept at
        // all, and whether the last compute() actually kept them.
        bool _reuse_base_case_ = true;
        bool _base_case_was_reused_ = false;

        // The worker algorithms of a multi-threaded compute(), kept between calls --
        // part of L2, same as the member _algo (see clear_batch_inputs), and kept on
        // the same terms (set_reuse_base_case governs both: there is no separate switch,
        // because there is no state in which keeping one and rebuilding the other would
        // be the right answer). Empty on the single-threaded path, and whenever the
        // batch inputs were dropped. Indexed by thread, and every call gives thread t
        // the same one back, so nothing is shared between threads.
        std::vector<std::unique_ptr<AlgorithmSelector> > _thread_algos_;
        bool _thread_algos_were_reused_ = false;

        // What a row's gen_v has to agree with, at the buses where it is not free:
        // `gens` are the generators writing one bus, and `fixed` what else does -- an SVC, an
        // hvdc converter station or a storage unit, whose set-point modify_gen_v cannot move. Rebuilt by _prepare_gen_v_constraints at
        // each compute(), and empty unless modify_gen_v was used (the grid's own
        // target_vm_pu_ is LSGrid's to validate, not this class's). One entry only for a
        // bus that can actually be contradicted. See _row_gen_v_conflicts.
        struct GenVConstraint
        {
            int bus_solver;   // the bus they all write
            std::vector<int> gens;
            std::vector<FixedVm> fixed;
            bool in_group;    // a voltage-control group holds it
        };
        std::vector<GenVConstraint> _gen_v_constraints_;
        // (generator, voltage-control group) whose v_set its gen_v is -- see
        // _apply_step_vc_v_set. Rebuilt by _prepare_gen_v_vc at each compute().
        std::vector<std::pair<int, int> > _gen_v_vc_pairs_;
        Eigen::Index _gen_v_vc_n_groups_ = 0;

        // reverse-mode differentiation (see the public block above and BatchAdjoint)
        bool _keep_jacobian_ = false;
        BatchAdjoint _adjoint_;
        std::vector<char> _adjoint_row_ok_;
        // per row, what its algorithm said of the system it ended on (filled with its
        // Jacobian), and the gen_v layout the columns were asked for
        std::vector<AdjointSolveInfo> _adjoint_info_;
        power_flow_adjoint::GenVLayout _adjoint_gen_v_;
};

/**
Time series: the same grid topology is used along with time series of injections
(productions and loads) to compute powerflows. Each step is warm started with the
solution of the previous one, so the steps are solved in order, on a single thread.
 **/
using TimeSeries = BaseBatchSweep<YbusPolicy::NOOP, SbusPolicy::Vary, BatchInitKind::FromPreviousStep>;

/**
Injection sweep: same inputs, same outputs, same interface as TimeSeries, but every step
restarts from the same seed -- independent scenarios rather than consecutive instants,
splittable over several threads.
 **/
using InjectionSweep = BaseBatchSweep<YbusPolicy::NOOP, SbusPolicy::Vary, BatchInitKind::FromSeed>;

/**
Contingency (security) analysis: the same base injection is used along with a set of
distinct topology changes (line/trafo disconnections) to compute powerflows.
 **/
using ContingencyAnalysis = BaseBatchSweep<YbusPolicy::Contingency, SbusPolicy::NOOP, BatchInitKind::FromSeed>;

/**
Scenario sweep: varies both the injection AND a contingency per step, independently,
row-aligned (row i pairs its own injection with its own contingency mask). The 4th
instantiation of this template -- see set_contingency_lines/set_contingency_trafos.
 **/
using ScenarioSweep = BaseBatchSweep<YbusPolicy::Contingency, SbusPolicy::Vary, BatchInitKind::FromSeed>;

#ifndef LS2G_BUILDING_CORE
    // all 4 instantiations are compiled once, into the core library (see the bottom
    // of BaseBatchSweep.cpp); every other translation unit links against them
    // instead of instantiating the template again (this only covers the class's
    // NON-template members -- compute()/_run_range()/_run_one_step() -- everything
    // else here is a member template, instantiated independently wherever it is
    // actually called, per ordinary template rules).
    extern template class LS2G_API BaseBatchSweep<YbusPolicy::NOOP, SbusPolicy::Vary, BatchInitKind::FromPreviousStep>;
    extern template class LS2G_API BaseBatchSweep<YbusPolicy::NOOP, SbusPolicy::Vary, BatchInitKind::FromSeed>;
    extern template class LS2G_API BaseBatchSweep<YbusPolicy::Contingency, SbusPolicy::NOOP, BatchInitKind::FromSeed>;
    extern template class LS2G_API BaseBatchSweep<YbusPolicy::Contingency, SbusPolicy::Vary, BatchInitKind::FromSeed>;
#endif  // LS2G_BUILDING_CORE

} // namespace ls2g

#endif  // BASEBATCHSWEEP_H
