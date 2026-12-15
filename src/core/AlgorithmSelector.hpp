// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef ALGORITHMSELECTOR_H
#define ALGORITHMSELECTOR_H

#include <memory>
#include <sstream>
#include <string>
#include <vector>

// Concrete algorithm typedefs (NR_SparseLU, NR_KLU, …) + Solvers.hpp guards
#include "Solvers.hpp"
// Registry for solver creation by name
#include "AlgorithmRegistry.hpp"
#include "AlgoConfig.hpp"

namespace ls2g {

// /!\ the integer values of this enum are serialized verbatim (binary
// save_binary files and pickles, via LSGrid::StateRes): only APPEND new
// members at the end (before Custom is NOT safe either: Custom's value
// would shift). Renumbering existing members requires bumping
// BINARY_FORMAT_VERSION (BinaryArchive.hpp). Guarded python side by
// TestSerializedEnumValues in test_binary_serialization.py.
enum class LS2G_API AlgorithmType {NR_SparseLU, NR_KLU, GaussSeidel, DC_SparseLU, GaussSeidelSynch, NR_NICSLU,
                       NRSing_SparseLU, NRSing_KLU, NRSing_NICSLU,
                       DC_KLU, DC_NICSLU,
                       NR_CKTSO, NRSing_CKTSO, DC_CKTSO,
                       FDPF_XB_SparseLU, FDPF_BX_SparseLU, // from 0.7.5
                       FDPF_XB_KLU, FDPF_BX_KLU,           // from 0.7.5
                       FDPF_XB_NICSLU, FDPF_BX_NICSLU,     // from 0.7.5
                       FDPF_XB_CKTSO, FDPF_BX_CKTSO,       // from 0.7.5
                       Custom                               // external/plugin solvers
                       };

std::ostream& operator<<(std::ostream& out, const AlgorithmType& algo_type);

class LS2G_API AlgorithmSelector final
{
    public:
        // Default-constructs a SparseLU solver via the registry.
        // The registry must be populated (call register_builtin_solvers) before
        // any AlgorithmSelector instance is created — the PYBIND11_MODULE init does this.
        AlgorithmSelector();

        ~AlgorithmSelector() noexcept = default;

        AlgorithmSelector(const AlgorithmSelector&) = delete;
        AlgorithmSelector(AlgorithmSelector&&) = delete;
        AlgorithmSelector& operator=(AlgorithmSelector&&) = delete;
        AlgorithmSelector& operator=(const AlgorithmSelector&) = delete;

        // Returns the enum-typed solvers available in this build.
        // Does not include plugin (Custom) solvers; use AlgorithmRegistry::available_default_algorithms()
        // for the full list.
        std::vector<AlgorithmType> available_default_algorithms() const
        {
            std::vector<AlgorithmType> res;
            res.reserve(22);
            res.push_back(AlgorithmType::NR_SparseLU);
            res.push_back(AlgorithmType::GaussSeidel);
            res.push_back(AlgorithmType::DC_SparseLU);
            res.push_back(AlgorithmType::GaussSeidelSynch);
            res.push_back(AlgorithmType::NRSing_SparseLU);
            res.push_back(AlgorithmType::FDPF_XB_SparseLU);
            res.push_back(AlgorithmType::FDPF_BX_SparseLU);
            #ifdef KLU_SOLVER_AVAILABLE
                res.push_back(AlgorithmType::NR_KLU);
                res.push_back(AlgorithmType::NRSing_KLU);
                res.push_back(AlgorithmType::DC_KLU);
                res.push_back(AlgorithmType::FDPF_XB_KLU);
                res.push_back(AlgorithmType::FDPF_BX_KLU);
            #endif
            #ifdef NICSLU_SOLVER_AVAILABLE
                res.push_back(AlgorithmType::NR_NICSLU);
                res.push_back(AlgorithmType::NRSing_NICSLU);
                res.push_back(AlgorithmType::DC_NICSLU);
                res.push_back(AlgorithmType::FDPF_XB_NICSLU);
                res.push_back(AlgorithmType::FDPF_BX_NICSLU);
            #endif
            #ifdef CKTSO_SOLVER_AVAILABLE
                res.push_back(AlgorithmType::NR_CKTSO);
                res.push_back(AlgorithmType::NRSing_CKTSO);
                res.push_back(AlgorithmType::DC_CKTSO);
                res.push_back(AlgorithmType::FDPF_XB_CKTSO);
                res.push_back(AlgorithmType::FDPF_BX_CKTSO);
            #endif
            return res;
        }

        bool is_dc(const AlgorithmType& type) const noexcept {
            return (type == AlgorithmType::DC_SparseLU) ||
                   (type == AlgorithmType::DC_KLU) ||
                   (type == AlgorithmType::DC_NICSLU) ||
                   (type == AlgorithmType::DC_CKTSO);
        }
        bool is_fdpf(const AlgorithmType& type) const noexcept {
            return (type == AlgorithmType::FDPF_XB_SparseLU) ||
                   (type == AlgorithmType::FDPF_BX_SparseLU) ||
                   (type == AlgorithmType::FDPF_XB_KLU) ||
                   (type == AlgorithmType::FDPF_BX_KLU) ||
                   (type == AlgorithmType::FDPF_XB_NICSLU) ||
                   (type == AlgorithmType::FDPF_BX_NICSLU) ||
                   (type == AlgorithmType::FDPF_XB_CKTSO) ||
                   (type == AlgorithmType::FDPF_BX_CKTSO);
        }

        AlgorithmType get_type() const { return _algo_type; }

        // Registry name of the currently selected algorithm. Unlike get_type(),
        // this stays meaningful for external (plugin) solvers, whose type is the
        // catch-all AlgorithmType::Custom: it is what gets serialized, so a grid
        // using a plugin can be restored (see LSGrid::get_state/set_state).
        const std::string& get_name() const { return _algo_name; }

        // Is the currently selected algorithm one shipped with lightsim2grid?
        //
        // Use THIS, never `get_type() == AlgorithmType::Custom`, to tell an
        // in-tree solver from a plugin. AlgorithmType is a fixed enum of
        // *serialized* solver identities, and a built-in only appears in it if a
        // member was added for it: the NRRefactorRetry_* family never got one, so
        // name_to_algo_type() reports those built-ins as Custom exactly like a
        // plugin. The registry records the real answer at registration time (see
        // SolverOrigin), and it is cached here at change_algorithm() time so
        // asking costs nothing on the per-solve path.
        bool is_builtin_algo() const { return _algo_is_builtin; }

        // Polymorphic (instance-level) capability queries: unlike the
        // type-keyed overloads above (needed by LSGrid::change_algorithm to
        // route BEFORE a solver is constructed), these ask the CURRENTLY
        // active `_algo` -- so they work for plugin (Custom) solvers too,
        // via BaseAlgo's virtual capability accessors (see BaseAlgo.hpp).
        bool supports_hvdc_droop() const {
            return get_prt_solver("supports_hvdc_droop", false)->supports_hvdc_droop();
        }
        bool supports_remote_voltage_control() const {
            return get_prt_solver("supports_remote_voltage_control", false)->supports_remote_voltage_control();
        }
        bool distributes_slack() const {
            return get_prt_solver("distributes_slack", false)->distributes_slack();
        }
        // The no-argument form of is_fdpf(AlgorithmType) above. The type-keyed one
        // cannot answer for a solver selected BY NAME -- an FDPF built-in reached
        // through the registry, or a plugin implementing the method -- because their
        // type is the catch-all Custom. LSGrid::change_algorithm(const std::string&)
        // needs this one: an FDPF solve reads Bp / Bpp, which only
        // LSGrid::init_fdpf_coeffs() fills, and without it the first solve throws.
        bool is_fdpf() const {
            return get_prt_solver("is_fdpf", false)->is_fdpf();
        }
        // The same for is_dc(AlgorithmType): get_ptdf, get_lodf and update_internal_Ybus
        // (the DC contingency analysis) ask the solver itself, so a DC algorithm selected
        // by name -- a plugin, or a built-in with no AlgorithmType value -- is not refused.
        bool is_dc() const {
            return get_prt_solver("is_dc", false)->is_dc();
        }

        // Convenience accessors for the two FDPF SparseLU variants.
        // These exist mainly for internal diagnostic use (exposed as AlgorithmSelector.get_fdpf_*).
        // Defined in AlgorithmSelector.cpp to avoid implicit instantiation of BaseFDPFAlgo in every TU.
        FDPF_XB_SparseLU& get_fdpf_xb_lu();
        FDPF_BX_SparseLU& get_fdpf_bx_lu();

        void set_lsgrid(const LSGrid* gridmodel) {
            _gridmodel_ptr = gridmodel;
            if (_algo) _algo->set_lsgrid(gridmodel);
        }

        bool ac_solver_used() const {
            return get_prt_solver("ac_solver_used", false)->IS_AC;
        }

        // Change solver by enum value (backward-compatible API).
        // Converts to the registry name via AlgorithmTypeNames and calls the string overload.
        void change_algorithm(const AlgorithmType& type);

        // Change solver by registry name (primary API; supports plugin solvers).
        void change_algorithm(const std::string& name);

        // Whether change_algorithm(name) would keep the algorithm in place: it is that
        // built-in one already (a plugin is made anew each time, to pick up a re-registered
        // factory). Nothing of it is then reset -- its configuration, the state its outer
        // loops carry from one solve to the next.
        bool is_current(const std::string& name) const;
        // the same for change_algorithm(type); false for AlgorithmType::Custom
        bool is_current(const AlgorithmType& type) const;

        // This selector's algorithm becomes a copy of `other`'s (BaseAlgo::clone): the same
        // algorithm, its settings and, where it can copy them, the layout and the analysis
        // of its last solve, so that its first solve here skips the analysis. An algorithm
        // that cannot (BaseAlgo::clone returns null) is made anew by name, with `other`'s
        // configuration, and analyzes on its first solve: false is then returned. Bound to
        // this selector's grid (set_lsgrid), not to `other`'s. `other` is only read: several
        // threads may clone one selector at once, as long as nothing solves with it.
        bool clone_from(const AlgorithmSelector& other);

        void reset() {
            get_prt_solver("reset", false)->reset();
        }

        bool compute_pf(const EigenRefConstCplxSpMat     & Ybus,
                        const Eigen::Ref<const CplxVect> & V,
                        const Eigen::Ref<const CplxVect> & Sbus,
                        const Eigen::Ref<const IntVect>  & slack_ids,
                        const Eigen::Ref<const RealVect> & slack_weights,
                        const Eigen::Ref<const IntVect>  & pv,
                        const Eigen::Ref<const IntVect>  & pq,
                        int max_iter,
                        real_type tol)
        {
            _algo_type_used_for_nr = _algo_type;
            return get_prt_solver("compute_pf", true)->compute_pf(
                Ybus, V, Sbus, slack_ids, slack_weights, pv, pq, max_iter, tol);
        }

        // Native real-valued DC entry point (only valid for DC solvers).
        // V stays plain: forwards into ->compute_pf_dc, which resizes/reassigns it.
        bool compute_pf_dc(const EigenRefConstRealSpMat     & Bbus,
                           const Eigen::Ref<const CplxVect> & V,
                           const Eigen::Ref<const RealVect> & Pbus,
                           const Eigen::Ref<const IntVect>  & slack_ids,
                           const Eigen::Ref<const RealVect> & slack_weights,
                           const Eigen::Ref<const IntVect>  & pv,
                           const Eigen::Ref<const IntVect>  & pq)
        {
            _algo_type_used_for_nr = _algo_type;
            return get_prt_solver("compute_pf_dc", true)->compute_pf_dc(
                Bbus, V, Pbus, slack_ids, slack_weights, pv, pq);
        }

        Eigen::Ref<const CplxVect> get_V() const {
            return get_prt_solver("get_V", true)->get_V();
        }
        Eigen::Ref<const RealVect> get_Va() const {
            return get_prt_solver("get_Va", true)->get_Va();
        }
        Eigen::Ref<const RealVect> get_Vm() const {
            return get_prt_solver("get_Vm", true)->get_Vm();
        }

        Eigen::Ref<const Eigen::SparseMatrix<real_type>> get_J() const {
            check_right_solver("get_J");
            return get_prt_solver("get_J", false)->get_J();
        }

        RealMat get_ptdf() {
            if (!is_dc()) {
                throw std::runtime_error("AlgorithmSelector::get_ptdf: cannot get ptdf for a solver that is not DC.");
            }
            return get_prt_solver("get_ptdf", true)->get_ptdf();
        }

        RealMat get_lodf(const Eigen::Ref<const IntVect>& from_bus, const Eigen::Ref<const IntVect>& to_bus) {
            if (!is_dc()) {
                throw std::runtime_error("AlgorithmSelector::get_lodf: cannot get lodf for a solver that is not DC.");
            }
            return get_prt_solver("get_lodf", true)->get_lodf(from_bus, to_bus);
        }

        void update_internal_Ybus(const Coeff& new_coeffs, bool add) {
            if (!is_dc()) {
                throw std::runtime_error("AlgorithmSelector::update_internal_Ybus: cannot update internal Ybus for a solver that is not DC.");
            }
            get_prt_solver("update_internal_Ybus", true)->update_internal_Ybus(new_coeffs, add);
        }

        void tell_solver_control(const AlgoControl& solver_control) {
            get_prt_solver("tell_solver_control", false)->tell_solver_control(solver_control);
        }

        // see BaseAlgo::set_lazy_v / lazy_v
        void set_lazy_v(bool value) {
            get_prt_solver("set_lazy_v", false)->set_lazy_v(value);
        }
        // see BaseAlgo::set_start_polar_cache
        void set_start_polar_cache(bool value) {
            get_prt_solver("set_start_polar_cache", false)->set_start_polar_cache(value);
        }
        bool lazy_v() const {
            return get_prt_solver("lazy_v", false)->lazy_v();
        }

        // bus masking (ContingencyAnalysis "handle disconnected grid" mode)
        bool supports_bus_masking() const {
            return get_prt_solver("supports_bus_masking", false)->supports_bus_masking();
        }
        bool supports_jacobian() const {
            return get_prt_solver("supports_jacobian", false)->supports_jacobian();
        }
        void refresh_J_at_solution() {
            get_prt_solver("refresh_J_at_solution", false)->refresh_J_at_solution();
        }
        bool refactorize_J_at_solution() {
            return get_prt_solver("refactorize_J_at_solution", false)->refactorize_J_at_solution();
        }
        bool solve_J_transpose(Eigen::Ref<RealMat> B) {
            return get_prt_solver("solve_J_transpose", false)->solve_J_transpose(B);
        }
        void get_adjoint_solve_info(const std::vector<int> & vm_buses, AdjointSolveInfo & out) const {
            get_prt_solver("get_adjoint_solve_info", false)->get_adjoint_solve_info(vm_buses, out);
        }
        void set_masked_buses(const std::vector<int>& solver_bus_ids) {
            get_prt_solver("set_masked_buses", false)->set_masked_buses(solver_bus_ids);
        }
        bool supports_tripped_hvdc_lines() const {
            return get_prt_solver("supports_tripped_hvdc_lines", false)->supports_tripped_hvdc_lines();
        }
        void set_tripped_hvdc_lines(const std::vector<int> & hvdc_ids) {
            get_prt_solver("set_tripped_hvdc_lines", false)->set_tripped_hvdc_lines(hvdc_ids);
        }
        bool supports_tripped_voltage_controllers() const {
            return get_prt_solver("supports_tripped_voltage_controllers", false)->supports_tripped_voltage_controllers();
        }
        void set_may_trip_voltage_controllers(bool val) {
            get_prt_solver("set_may_trip_voltage_controllers", false)->set_may_trip_voltage_controllers(val);
        }
        void set_tripped_voltage_controllers(const std::vector<int> & controllers) {
            get_prt_solver("set_tripped_voltage_controllers", false)->set_tripped_voltage_controllers(controllers);
        }
        void set_may_mask_voltage_control(bool val) {
            get_prt_solver("set_may_mask_voltage_control", false)->set_may_mask_voltage_control(val);
        }
        void set_voltage_control_v_set(const Eigen::Ref<const RealVect> & v_set) {
            get_prt_solver("set_voltage_control_v_set", false)->set_voltage_control_v_set(v_set);
        }
        void set_refactor_fallback(bool val) {
            get_prt_solver("set_refactor_fallback", false)->set_refactor_fallback(val);
        }

        // PV / PQ relabelling at constant sparsity (ScenarioSweep generator
        // contingencies) -- see BaseAlgo for the two-call contract.
        bool supports_pv_pinning() const {
            return get_prt_solver("supports_pv_pinning", false)->supports_pv_pinning();
        }
        void set_switchable_vm_buses(const std::vector<int>& solver_bus_ids) {
            get_prt_solver("set_switchable_vm_buses", false)->set_switchable_vm_buses(solver_bus_ids);
        }
        void set_pv_pinned_buses(const std::vector<int>& solver_bus_ids) {
            get_prt_solver("set_pv_pinned_buses", false)->set_pv_pinned_buses(solver_bus_ids);
        }

        // OpenLoadFlow-style outer loops (NROuter_*), see BaseAlgo::set_outer_loops
        bool supports_outer_loops() const {
            return get_prt_solver("supports_outer_loops", false)->supports_outer_loops();
        }
        void set_outer_loops(const std::vector<std::shared_ptr<const BaseOuterLoop> > & loops,
                             const OuterLoopDriverParams & driver) {
            get_prt_solver("set_outer_loops", false)->set_outer_loops(loops, driver);
        }
        void set_outer_row_view(const OuterRowView * row) {
            get_prt_solver("set_outer_row_view", false)->set_outer_row_view(row);
        }
        OuterLoopStats get_outer_loop_stats() const {
            return get_prt_solver("get_outer_loop_stats", false)->get_outer_loop_stats();
        }
        void get_outer_end_state(OuterEndState & out) const {
            get_prt_solver("get_outer_end_state", false)->get_outer_end_state(out);
        }
        std::shared_ptr<const OuterResumePoint> get_outer_resume_point() const {
            return get_prt_solver("get_outer_resume_point", false)->get_outer_resume_point();
        }
        OuterControlLayout get_outer_control_layout() const {
            return get_prt_solver("get_outer_control_layout", false)->get_outer_control_layout();
        }

        // continuation powerflow primitives (ContinuationSweep) -- NR-based
        // algorithms only, guarded exactly like get_J: both read state the last
        // powerflow left behind, so asking a solver that did not run it is a bug.
        bool supports_cpf() const {
            return get_prt_solver("supports_cpf", false)->supports_cpf();
        }
        bool cpf_tangent(const Eigen::Ref<const CplxVect>& dir_solver, RealVect& z) {
            check_right_solver("cpf_tangent");
            return get_prt_solver("cpf_tangent", false)->cpf_tangent(dir_solver, z);
        }
        void cpf_predict(const Eigen::Ref<const RealVect>& z, real_type coeff, CplxVect& V_pred) const {
            check_right_solver("cpf_predict");
            get_prt_solver("cpf_predict", false)->cpf_predict(z, coeff, V_pred);
        }
        bool cpf_refactorize_at_current() {
            check_right_solver("cpf_refactorize_at_current");
            return get_prt_solver("cpf_refactorize_at_current", false)->cpf_refactorize_at_current();
        }

        Eigen::SparseMatrix<real_type> get_J_python() const {
            Eigen::SparseMatrix<real_type> res = get_J();
            return res;
        }

        IntVect get_theta_to_J_col_python() const {
            check_right_solver("get_theta_to_J_col");
            return get_prt_solver("get_theta_to_J_col", false)->get_theta_to_J_col_python();
        }
        IntVect get_vm_to_J_col_python() const {
            check_right_solver("get_vm_to_J_col");
            return get_prt_solver("get_vm_to_J_col", false)->get_vm_to_J_col_python();
        }
        IntVect get_q_to_J_col_python() const {
            check_right_solver("get_q_to_J_col");
            return get_prt_solver("get_q_to_J_col", false)->get_q_to_J_col_python();
        }
        IntVect get_p_to_J_row_python() const {
            check_right_solver("get_p_to_J_row");
            return get_prt_solver("get_p_to_J_row", false)->get_p_to_J_row_python();
        }
        IntVect get_q_to_J_row_python() const {
            check_right_solver("get_q_to_J_row");
            return get_prt_solver("get_q_to_J_row", false)->get_q_to_J_row_python();
        }

        IntVect get_p_buses_python() const {
            check_right_solver("get_p_buses");
            return get_prt_solver("get_p_buses", false)->get_p_buses_python();
        }
        IntVect get_p_rows_python() const {
            check_right_solver("get_p_rows");
            return get_prt_solver("get_p_rows", false)->get_p_rows_python();
        }
        IntVect get_q_buses_python() const {
            check_right_solver("get_q_buses");
            return get_prt_solver("get_q_buses", false)->get_q_buses_python();
        }
        IntVect get_q_rows_python() const {
            check_right_solver("get_q_rows");
            return get_prt_solver("get_q_rows", false)->get_q_rows_python();
        }
        IntVect get_theta_buses_python() const {
            check_right_solver("get_theta_buses");
            return get_prt_solver("get_theta_buses", false)->get_theta_buses_python();
        }
        IntVect get_theta_cols_python() const {
            check_right_solver("get_theta_cols");
            return get_prt_solver("get_theta_cols", false)->get_theta_cols_python();
        }
        IntVect get_vm_buses_python() const {
            check_right_solver("get_vm_buses");
            return get_prt_solver("get_vm_buses", false)->get_vm_buses_python();
        }
        IntVect get_vm_cols_python() const {
            check_right_solver("get_vm_cols");
            return get_prt_solver("get_vm_cols", false)->get_vm_cols_python();
        }

        // VoltageControl (remote gen + SVC) converged reactive injection per
        // controller (pu) + identity, in controller registration order. Empty
        // for any active solver without the extension (no right-solver check on
        // purpose: a DC / Gauss-Seidel solver simply returns an empty vector).
        RealVect get_controller_q() const {
            return get_prt_solver("get_controller_q", false)->get_controller_q();
        }
        IntVect get_controller_kind() const {
            return get_prt_solver("get_controller_kind", false)->get_controller_kind();
        }
        IntVect get_controller_elem_id() const {
            return get_prt_solver("get_controller_elem_id", false)->get_controller_elem_id();
        }
        IntVect get_controller_q_col() const {
            return get_prt_solver("get_controller_q_col", false)->get_controller_q_col();
        }
        IntVect get_group_v_row() const {
            return get_prt_solver("get_group_v_row", false)->get_group_v_row();
        }
        OrderingConstraints get_ordering_constraints() const {
            return get_prt_solver("get_ordering_constraints", false)->get_ordering_constraints();
        }
        int get_slack_col() const {
            return get_prt_solver("get_slack_col", false)->get_slack_col();
        }
        real_type get_slack_absorbed() const {
            return get_prt_solver("get_slack_absorbed", false)->get_slack_absorbed();
        }

        // see BaseAlgo::fills_bus_mismatch / BaseAlgo::mis_bus_
        bool fills_bus_mismatch() const {
            return get_prt_solver("fills_bus_mismatch", false)->fills_bus_mismatch();
        }
        Eigen::Ref<const CplxVect> get_bus_mismatch() const {
            return get_prt_solver("get_bus_mismatch", false)->get_bus_mismatch();
        }

        double get_computation_time() const {
            return std::get<3>(get_prt_solver("get_computation_time", true)->get_timers());
        }

        std::tuple<double, double, double, double> get_timers() const {
            return get_prt_solver("get_timers", true)->get_timers();
        }

        TimerJac get_timers_jacobian() const {
            return get_prt_solver("get_timers_jacobian", true)->get_timers_jacobian();
        }

        TimerPTDFLODFType get_timers_ptdf_lodf() const {
            return get_prt_solver("get_timers_ptdf_lodf", true)->get_timers_ptdf_lodf();
        }

        LinearSolverStats get_linear_solver_stats() const {
            return get_prt_solver("get_linear_solver_stats", true)->get_linear_solver_stats();
        }
        // the same, whichever algorithm solved last, or none yet (its counters still 0):
        // what to read before a solve, to tell what that solve ran
        LinearSolverStats get_linear_solver_stats_before_solve() const {
            return get_prt_solver("get_linear_solver_stats_before_solve", false)->get_linear_solver_stats();
        }

        ErrorType get_error() const {
            return get_prt_solver("get_error", true)->get_error();
        }

        void set_error(ErrorType error) {
            get_prt_solver("set_error", true)->set_error(error);
        }

        int get_nb_iter() const {
            return get_prt_solver("get_nb_iter", true)->get_nb_iter();
        }

        bool converged() const {
            return get_prt_solver("converged", true)->converged();
        }

        AlgoConfig get_config() const {
            return get_prt_solver("get_config", false)->get_config();
        }
        void set_config(const AlgoConfig& cfg) {
            get_prt_solver("set_config", false)->set_config(cfg);
        }

    protected:
        const BaseAlgo* get_prt_solver(const char * error_msg, bool check_right_solver_ = true) const {
            if (check_right_solver_) check_right_solver(error_msg);
            if (!_algo) throw std::runtime_error("AlgorithmSelector: no solver is active (not initialized?)");
            return _algo.get();
        }
        BaseAlgo* get_prt_solver(const char * error_msg, bool check_right_solver_ = true) {
            if (check_right_solver_) check_right_solver(error_msg);
            if (!_algo) throw std::runtime_error("AlgorithmSelector: no solver is active (not initialized?)");
            return _algo.get();
        }

    private:
        // `error_msg` is a `const char*`, not a `const std::string&`: every one of the
        // fifty-odd call sites passes a string literal, and the names are longer than
        // libstdc++'s small-string buffer ("supports_remote_voltage_control" is 31
        // chars), so a reference parameter meant one malloc + one free per call -- on
        // get_V, get_Va, get_Vm, compute_pf and the capability queries, i.e. several
        // times per powerflow, to build a string only the error path ever reads.
        void check_right_solver(const char * error_msg) const {
            if (_algo_type != _algo_type_used_for_nr) {
                std::ostringstream exc_;
                exc_ << "AlgorithmSelector: Solver mismatch when calling '";
                exc_ << error_msg;
                exc_ << "': current solver (";
                exc_ << _algo_type;
                exc_ << ") is not the one used to perform a powerflow (";
                exc_ << _algo_type_used_for_nr;
                exc_ << ").";
                throw std::runtime_error(exc_.str());
            }
        }

        std::unique_ptr<BaseAlgo> _algo;
        AlgorithmType _algo_type;
        std::string _algo_name;  // registry name; survives for plugin solvers
        // cached SolverOrigin of _algo_name, see is_builtin_algo()
        bool _algo_is_builtin;
        AlgorithmType _algo_type_used_for_nr;
        const LSGrid* _gridmodel_ptr;
};


} // namespace ls2g

#endif  // ALGORITHMSELECTOR_H
