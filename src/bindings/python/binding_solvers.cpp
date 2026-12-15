// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include <sstream>

#include "binding_declarations.hpp"
#include "Solvers.hpp"
#include "powerflow_algorithm/outer_loop/DistributedSlackLoop.hpp"
#include "powerflow_algorithm/outer_loop/HvdcAcEmulationLimitsLoop.hpp"
#include "powerflow_algorithm/outer_loop/VoltageMonitoringLoop.hpp"
#include "powerflow_algorithm/outer_loop/PhaseControlLoop.hpp"
#include "powerflow_algorithm/outer_loop/TransformerVoltageControlLoop.hpp"
#include "powerflow_algorithm/outer_loop/ShuntVoltageControlLoop.hpp"
#include "powerflow_algorithm/outer_loop/ReactiveLimitsLoop.hpp"
#include "powerflow_algorithm/outer_loop/DefaultOuterLoops.hpp"
#include "AlgorithmSelector.hpp"
#include "help_fun_msg.hpp"
#include "sparse_helpers.hpp"
#include "powerflow_algorithm/ScalingPolicies.hpp"
#include "powerflow_algorithm/RefactorPolicies.hpp"

using namespace ls2g;

// Bind the common method set shared by ALL solver types.
// Covers: get_Va/Vm/V, get_error, get_nb_iter, reset, converged, compute_pf, get_timers, solve.
// Does NOT include get_J (NR-only) or debug methods (FDPF-only).
template<typename Solver>
void bind_algo_methods(py::class_<Solver>& cls) {
    cls
        // copies: the algorithm frees its voltages on a reset or another solve's size, and
        // an algorithm is often made for one call (pandapower_compat) -- a view of either dangles
        .def("get_Va",      &Solver::get_Va,      DocSolver::get_Va.c_str(), py::return_value_policy::copy)
        .def("get_Vm",      &Solver::get_Vm,      DocSolver::get_Vm.c_str(), py::return_value_policy::copy)
        .def("get_V",       &Solver::get_V,       DocSolver::get_V.c_str(), py::return_value_policy::copy)
        // the views, for code that cannot afford the copy: at the caller's risk (docs/security.rst)
        .def("get_Va_internal", &Solver::get_Va,  DocSolver::get_Va_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_Vm_internal", &Solver::get_Vm,  DocSolver::get_Vm_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_V_internal",  &Solver::get_V,   DocSolver::get_V_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_error",   &Solver::get_error,   DocSolver::get_error.c_str())
        .def("get_nb_iter", &Solver::get_nb_iter, DocSolver::get_nb_iter.c_str())
        .def("reset",       &Solver::reset,       DocSolver::reset.c_str())
        .def("converged",   &Solver::converged,   DocSolver::converged.c_str())
        // python-facing compute_pf / solve are bound to the *checked* wrapper
        // (BaseAlgo::compute_pf_with_input_validation), not the raw virtual
        // compute_pf: the raw one is the hot, unchecked path used internally
        // by LSGrid / BaseBatchSolverSynch (ContingencyAnalysis, TimeSeries,
        // SecurityAnalysis) in tight loops, which never goes through pybind11
        // and so is unaffected by this binding.
        // The tolerance is named `tol_pu` on purpose: a solver only sees per-unit
        // matrices and has no sn_mva, unlike the `tol` (in MVA) of LSGrid.ac_pf and
        // of the batch algorithms, which divide it by sn_mva before calling a solver.
        .def("compute_pf",  &Solver::compute_pf_with_input_validation,  py::call_guard<py::gil_scoped_release>(), DocSolver::compute_pf.c_str(),
             py::arg("Ybus"), py::arg("V"), py::arg("Sbus"), py::arg("slack_ids"), py::arg("slack_weights"),
             py::arg("pv"), py::arg("pq"), py::arg("max_iter"), py::arg("tol_pu"))
        .def("compute_pf_dc", &Solver::compute_pf_dc_with_input_validation, py::call_guard<py::gil_scoped_release>(), DocSolver::compute_pf_dc.c_str(),
             py::arg("Bbus"), py::arg("V"), py::arg("Pbus"), py::arg("slack_ids"), py::arg("slack_weights"),
             py::arg("pv"), py::arg("pq"))
        .def("get_timers",  &Solver::get_timers,  DocSolver::get_timers.c_str())
        .def("solve",       &Solver::compute_pf_with_input_validation,  py::call_guard<py::gil_scoped_release>(), DocSolver::compute_pf.c_str(),
             py::arg("Ybus"), py::arg("V"), py::arg("Sbus"), py::arg("slack_ids"), py::arg("slack_weights"),
             py::arg("pv"), py::arg("pq"), py::arg("max_iter"), py::arg("tol_pu"))
        ;
}

// The Newton-Raphson an NR_* algorithm is, or the one an NROuter_* wraps.
template<class LinearSolver, class NRSystem>
NRAlgo<LinearSolver, NRSystem> & nr_of(NRAlgo<LinearSolver, NRSystem> & algo) { return algo; }
template<class LinearSolver, class NRSystem>
const NRAlgo<LinearSolver, NRSystem> & nr_of(const NRAlgo<LinearSolver, NRSystem> & algo) { return algo; }
template<class Inner>
auto nr_of(OuterLoopAlgo<Inner> & algo) -> decltype(algo.inner().algo()) { return algo.inner().algo(); }
template<class Inner>
auto nr_of(const OuterLoopAlgo<Inner> & algo) -> decltype(algo.inner().algo()) { return algo.inner().algo(); }

// Bind scaling/refactor policy accessors for NRAlgo<> types, and the algorithms wrapping one.
template<typename Solver>
void bind_nr_algo_policies(py::class_<Solver>& cls) {
    cls
        // scaling policy
        .def("get_scaling_policy_type", [](const Solver & s){ return nr_of(s).get_scaling_policy_type(); }, DocSolver::get_scaling_policy_type.c_str())
        .def("set_scaling_policy", [](Solver & s, ScalingPolicyType v){ nr_of(s).set_scaling_policy(v); }, DocSolver::set_scaling_policy.c_str(), py::arg("policy"))
        // refactor policy
        .def("get_refactor_policy", [](const Solver & s){ return nr_of(s).get_refactor_policy(); }, DocSolver::get_refactor_policy.c_str())
        .def("set_refactor_policy", [](Solver & s, RefactorPolicyType v){ nr_of(s).set_refactor_policy(v); }, DocSolver::set_refactor_policy.c_str(), py::arg("policy"))
        // MaxVoltageChange params
        .def("get_max_dVa", [](const Solver & s){ return nr_of(s).get_max_dVa(); }, DocSolver::get_max_dVa.c_str())
        .def("set_max_dVa", [](Solver & s, real_type v){ nr_of(s).set_max_dVa(v); }, DocSolver::set_max_dVa.c_str(), py::arg("value"))
        .def("get_max_dVm", [](const Solver & s){ return nr_of(s).get_max_dVm(); }, DocSolver::get_max_dVm.c_str())
        .def("set_max_dVm", [](Solver & s, real_type v){ nr_of(s).set_max_dVm(v); }, DocSolver::set_max_dVm.c_str(), py::arg("value"))
        // LineSearch (Armijo) params
        .def("get_ls_c", [](const Solver & s){ return nr_of(s).get_ls_c(); }, DocSolver::get_ls_c.c_str())
        .def("set_ls_c", [](Solver & s, real_type v){ nr_of(s).set_ls_c(v); }, DocSolver::set_ls_c.c_str(), py::arg("value"))
        .def("get_ls_rho", [](const Solver & s){ return nr_of(s).get_ls_rho(); }, DocSolver::get_ls_rho.c_str())
        .def("set_ls_rho", [](Solver & s, real_type v){ nr_of(s).set_ls_rho(v); }, DocSolver::set_ls_rho.c_str(), py::arg("value"))
        .def("get_ls_max_iter", [](const Solver & s){ return nr_of(s).get_ls_max_iter(); }, DocSolver::get_ls_max_iter.c_str())
        .def("set_ls_max_iter", [](Solver & s, int v){ nr_of(s).set_ls_max_iter(v); }, DocSolver::set_ls_max_iter.c_str(), py::arg("value"))
        // Iwamoto params
        .def("get_iw_mu_min", [](const Solver & s){ return nr_of(s).get_iw_mu_min(); }, DocSolver::get_iw_mu_min.c_str())
        .def("set_iw_mu_min", [](Solver & s, real_type v){ nr_of(s).set_iw_mu_min(v); }, DocSolver::set_iw_mu_min.c_str(), py::arg("value"))
        .def("get_iw_mu_max", [](const Solver & s){ return nr_of(s).get_iw_mu_max(); }, DocSolver::get_iw_mu_max.c_str())
        .def("set_iw_mu_max", [](Solver & s, real_type v){ nr_of(s).set_iw_mu_max(v); }, DocSolver::set_iw_mu_max.c_str(), py::arg("value"))
        // EveryN param
        .def("get_refactor_every_n", [](const Solver & s){ return nr_of(s).get_refactor_every_n(); }, DocSolver::get_refactor_every_n.c_str())
        .def("set_refactor_every_n", [](Solver & s, int v){ nr_of(s).set_refactor_every_n(v); }, DocSolver::set_refactor_every_n.c_str(), py::arg("value"))
        // ordering constraints (KLU-based linear solvers)
        .def_property("constrained_ordering",
            [](const Solver & s){ return nr_of(s).get_constrained_ordering(); },
            [](Solver & s, bool v){ nr_of(s).set_constrained_ordering(v); },
            DocSolver::constrained_ordering.c_str())
        .def_property("fill_reducing_ordering",
            [](const Solver & s){ return nr_of(s).get_fill_reducing_ordering(); },
            [](Solver & s, FillReducingOrdering v){ nr_of(s).set_fill_reducing_ordering(v); },
            DocSolver::fill_reducing_ordering.c_str())
        .def_property("rgrowth_threshold",
            [](const Solver & s){ return nr_of(s).get_rgrowth_threshold(); },
            [](Solver & s, real_type v){ nr_of(s).set_rgrowth_threshold(v); },
            DocSolver::rgrowth_threshold.c_str())
        // AlgoConfig serialization (the solver's own: an NROuter_* appends the driver's)
        .def("get_config", &Solver::get_config, DocSolver::get_config.c_str())
        .def("set_config", &Solver::set_config, py::arg("config"), DocSolver::set_config.c_str())
        // column (unknown) -> bus-id converters (only valid after a powerflow)
        .def("get_theta_to_J_col", &Solver::get_theta_to_J_col_python, DocSolver::get_theta_to_J_col.c_str())
        .def("get_vm_to_J_col",    &Solver::get_vm_to_J_col_python, DocSolver::get_vm_to_J_col.c_str())
        .def("get_q_to_J_col",     &Solver::get_q_to_J_col_python, DocSolver::get_q_to_J_col.c_str())
        // the Jacobian, copied
        .def("get_J", [](const Solver & s){ return nr_of(s).get_J_python(); }, DocSolver::get_J_python.c_str())
        .def("get_J_internal", [](const py::object & self){
                return sparse_const_view_to_scipy(nr_of(self.cast<const Solver &>()).get_J(), self);
            }, DocSolver::get_J_internal.c_str())
        ;
}

// Bind get_linear_solver_stats() for solvers holding a single LinearSolver (NR_*/DC_*).
// FDPF_* has two solvers (B'/B'') and is bound separately, see bind_fdpf_linear_solver_stats.
template<typename Solver>
void bind_linear_solver_stats(py::class_<Solver>& cls) {
    cls.def("get_linear_solver_stats", &Solver::get_linear_solver_stats, DocSolver::get_linear_solver_stats.c_str());
}

// Bind the two-solver (B'/B'') equivalent for FDPF_* types.
template<typename Solver>
void bind_fdpf_linear_solver_stats(py::class_<Solver>& cls) {
    cls
        .def("get_linear_solver_stats_bp",  &Solver::get_linear_solver_stats_bp, DocSolver::get_linear_solver_stats_bp.c_str())
        .def("get_linear_solver_stats_bpp", &Solver::get_linear_solver_stats_bpp, DocSolver::get_linear_solver_stats_bpp.c_str())
        ;
}

// Bind what the NROuter_* algorithms add to an NRAlgo: the outer-loop statistics and
// whether to resume. The driver's OpenLoadFlow parameters are the grid's
// (LSGrid.set_outer_loop_driver_params), handed over before each solve.
template<typename Solver>
void bind_outer_algo(py::class_<Solver>& cls) {
    cls
        .def("get_outer_loop_stats", &Solver::get_outer_loop_stats, DocSolver::OuterLoopStats.c_str())
        .def("get_outer_loop_driver_params", [](const Solver & self){ return self.get_driver_params(); },
            "The driver's parameters of the last solve: those the grid handed over "
            "(see LSGrid.set_outer_loop_driver_params)")
        .def_property("resume_outer_state",
            [](const Solver & self){ return self.get_driver_params().resume_outer_state; },
            [](Solver & self, bool v){ auto p = self.get_driver_params(); p.resume_outer_state = v; self.set_driver_params(p); },
            "Whether a solve starts its loops from where the last converged solve left them (buses "
            "frozen PQ, controllers held, standby SVCs switched on, hvdc regimes, taps, sections) "
            "rather than from the grid: a sequence of solves of a time series. Not OpenLoadFlow's. "
            "Off by default. A TimeSeries batch does it on its own rows.")
        ;
}

void bind_solvers(py::module_& m) {
    // ---- outer loops (NROuter_*) ----
    py::class_<OuterLoopDriverParams>(m, "OuterLoopDriverParams", DocSolver::OuterLoopDriverParams.c_str())
        .def(py::init([](int max_outer_iterations, bool voltage_remote_control_robust_mode,
                         real_type min_realistic_voltage, real_type max_realistic_voltage,
                         real_type min_nominal_voltage_realistic_check){
                 OuterLoopDriverParams res;
                 res.max_outer_iterations = max_outer_iterations;
                 res.voltage_remote_control_robust_mode = voltage_remote_control_robust_mode;
                 res.min_realistic_voltage = min_realistic_voltage;
                 res.max_realistic_voltage = max_realistic_voltage;
                 res.min_nominal_voltage_realistic_check = min_nominal_voltage_realistic_check;
                 check_driver_params(res);
                 return res;
             }),
             py::arg("max_outer_iterations") = OuterLoopDriverParams().max_outer_iterations,
             py::arg("voltage_remote_control_robust_mode") = OuterLoopDriverParams().voltage_remote_control_robust_mode,
             py::arg("min_realistic_voltage") = OuterLoopDriverParams().min_realistic_voltage,
             py::arg("max_realistic_voltage") = OuterLoopDriverParams().max_realistic_voltage,
             py::arg("min_nominal_voltage_realistic_check") = OuterLoopDriverParams().min_nominal_voltage_realistic_check)
        .def_readwrite("max_outer_iterations", &OuterLoopDriverParams::max_outer_iterations,
                       "OpenLoadFlow's maxOuterLoopIterations: cap on the outer iterations of one solve, over every loop")
        .def_readwrite("voltage_remote_control_robust_mode", &OuterLoopDriverParams::voltage_remote_control_robust_mode,
                       "OpenLoadFlow's voltageRemoteControlRobustMode: defer the unrealistic-voltage check until "
                       "after the last loop able to fix it")
        .def_readwrite("min_realistic_voltage", &OuterLoopDriverParams::min_realistic_voltage,
                       "OpenLoadFlow's minRealisticVoltage, pu")
        .def_readwrite("max_realistic_voltage", &OuterLoopDriverParams::max_realistic_voltage,
                       "OpenLoadFlow's maxRealisticVoltage, pu")
        .def_readwrite("min_nominal_voltage_realistic_check", &OuterLoopDriverParams::min_nominal_voltage_realistic_check,
                       "OpenLoadFlow's minNominalVoltageRealisticVoltageCheck, kV: buses below it are not checked")
        .def("__eq__", [](const OuterLoopDriverParams & a, const OuterLoopDriverParams & b){
            return a.max_outer_iterations == b.max_outer_iterations &&
                   a.voltage_remote_control_robust_mode == b.voltage_remote_control_robust_mode &&
                   a.min_realistic_voltage == b.min_realistic_voltage &&
                   a.max_realistic_voltage == b.max_realistic_voltage &&
                   a.min_nominal_voltage_realistic_check == b.min_nominal_voltage_realistic_check;
        })
        // picklable (and deepcopy-able) through its constructor; resume_outer_state is the
        // algorithm's, not part of these parameters (see LSGrid.set_outer_loop_driver_params)
        .def("__reduce__", [](const OuterLoopDriverParams & self){
            return py::make_tuple(py::type::of<OuterLoopDriverParams>(),
                                  py::make_tuple(self.max_outer_iterations, self.voltage_remote_control_robust_mode,
                                                 self.min_realistic_voltage, self.max_realistic_voltage,
                                                 self.min_nominal_voltage_realistic_check));
        })
        .def("__repr__", [](const OuterLoopDriverParams & self){
            std::ostringstream out;
            out << "OuterLoopDriverParams(max_outer_iterations=" << self.max_outer_iterations
                << ", voltage_remote_control_robust_mode=" << (self.voltage_remote_control_robust_mode ? "True" : "False")
                << ", min_realistic_voltage=" << self.min_realistic_voltage
                << ", max_realistic_voltage=" << self.max_realistic_voltage
                << ", min_nominal_voltage_realistic_check=" << self.min_nominal_voltage_realistic_check << ")";
            return out.str();
        });

    py::enum_<OuterLoopStatus>(m, "OuterLoopStatus", DocSolver::OuterLoopStatus.c_str())
        .value("STABLE", OuterLoopStatus::STABLE)
        .value("UNSTABLE", OuterLoopStatus::UNSTABLE)
        .value("FAILED", OuterLoopStatus::FAILED)
        .value("CHECK_AGAIN", OuterLoopStatus::CHECK_AGAIN)
        .export_values();

    py::class_<OuterDecision>(m, "OuterDecision", DocSolver::OuterDecision.c_str())
        .def_readonly("loop", &OuterDecision::loop)
        .def_readonly("outer_iteration", &OuterDecision::outer_iteration)
        .def_readonly("action", &OuterDecision::action)
        .def_readonly("taken", &OuterDecision::taken)
        .def_readonly("element_type", &OuterDecision::element_type)
        .def_readonly("element_id", &OuterDecision::element_id)
        .def_readonly("reason", &OuterDecision::reason)
        .def_readonly("value", &OuterDecision::value)
        .def_readonly("limit", &OuterDecision::limit)
        .def("__repr__", [](const OuterDecision & self){
            std::ostringstream out;
            out << "OuterDecision(" << self.loop << " #" << self.outer_iteration << " " << self.action
                << (self.taken ? "" : " (not taken)") << ", element " << self.element_id
                << ", value=" << self.value << ", limit=" << self.limit << ")";
            return out.str();
        });

    // where the outer loops' continuous controls sit in J (OuterControlLayout), read-only
    py::class_<OuterControlLayout::Branch>(m, "OuterControlLayoutBranch",
        "A transformer the outer loops' BranchControl handles: its grid id, solver buses and the J "
        "rows / columns it owns (-1 where none)")
        .def_readonly("trafo", &OuterControlLayout::Branch::trafo)
        .def_readonly("phase", &OuterControlLayout::Branch::phase)
        .def_readonly("shift_column", &OuterControlLayout::Branch::shift_column)
        .def_readonly("ratio", &OuterControlLayout::Branch::ratio)
        .def_readonly("ratio_column", &OuterControlLayout::Branch::ratio_column)
        .def_readonly("bus1_solver", &OuterControlLayout::Branch::bus1_solver)
        .def_readonly("bus2_solver", &OuterControlLayout::Branch::bus2_solver)
        .def_readonly("shift_col", &OuterControlLayout::Branch::shift_col)
        .def_readonly("shift_row", &OuterControlLayout::Branch::shift_row)
        .def_readonly("ratio_col", &OuterControlLayout::Branch::ratio_col);
    py::class_<OuterControlLayout::RatioGroup>(m, "OuterControlLayoutRatioGroup",
        "The transformers of a solved ratio group: indices into `branches`, the regulated bus' Vm "
        "column and one J row per member")
        .def_readonly("bus_solver", &OuterControlLayout::RatioGroup::bus_solver)
        .def_readonly("target_vm", &OuterControlLayout::RatioGroup::target_vm)
        .def_readonly("members", &OuterControlLayout::RatioGroup::members)
        .def_readonly("vm_col", &OuterControlLayout::RatioGroup::vm_col)
        .def_readonly("rows", &OuterControlLayout::RatioGroup::rows);
    py::class_<OuterControlLayout::Shunt>(m, "OuterControlLayoutShunt",
        "A shunt controller of the outer loops' ShuntControl (the regulating shunts of one bus): "
        "its susceptance column and its bus' Q row (-1 where none)")
        .def_readonly("bus_solver", &OuterControlLayout::Shunt::bus_solver)
        .def_readonly("shunts", &OuterControlLayout::Shunt::shunts)
        .def_readonly("column", &OuterControlLayout::Shunt::column)
        .def_readonly("col", &OuterControlLayout::Shunt::col)
        .def_readonly("q_row", &OuterControlLayout::Shunt::q_row);
    py::class_<OuterControlLayout::ShuntGroup>(m, "OuterControlLayoutShuntGroup",
        "The shunt controllers of a solved group: indices into `shunts`, the regulated bus' Vm "
        "column and one J row per member")
        .def_readonly("bus_solver", &OuterControlLayout::ShuntGroup::bus_solver)
        .def_readonly("target_vm", &OuterControlLayout::ShuntGroup::target_vm)
        .def_readonly("members", &OuterControlLayout::ShuntGroup::members)
        .def_readonly("vm_col", &OuterControlLayout::ShuntGroup::vm_col)
        .def_readonly("rows", &OuterControlLayout::ShuntGroup::rows);
    py::class_<OuterControlLayout>(m, "OuterControlLayout",
        "Where the outer loops' continuous controls (phase shifters, ratio groups, shunt "
        "controllers) sit in the Newton's system the last rebuild built: J rows and columns, solver "
        "bus ids. For whoever reproduces that system elsewhere.")
        .def_readonly("branches", &OuterControlLayout::branches)
        .def_readonly("ratio_groups", &OuterControlLayout::ratio_groups)
        .def_readonly("shunts", &OuterControlLayout::shunts)
        .def_readonly("shunt_groups", &OuterControlLayout::shunt_groups);

    py::class_<UnrealisticVoltage>(m, "UnrealisticVoltage",
        "A bus the outer loops' realistic-voltage check rejected (see "
        "OuterLoopStats.unrealistic_voltages, OuterRowResult.unrealistic_voltages).")
        .def_readonly("bus_id", &UnrealisticVoltage::bus_id, "The bus, grid-model id.")
        .def_readonly("vm_pu", &UnrealisticVoltage::vm_pu, "Its voltage magnitude, pu.")
        .def_readonly("limit_pu", &UnrealisticVoltage::limit_pu,
                      "The bound of the realistic band it crossed (min_realistic_voltage or "
                      "max_realistic_voltage), pu.")
        .def("__repr__", [](const UnrealisticVoltage & self){
            std::ostringstream out;
            out << "UnrealisticVoltage(bus_id=" << self.bus_id << ", vm_pu=" << self.vm_pu
                << ", limit_pu=" << self.limit_pu << ")";
            return out.str();
        });

    py::class_<OuterLoopStats>(m, "OuterLoopStats", DocSolver::OuterLoopStats.c_str())
        .def_readonly("status", &OuterLoopStats::status)
        .def_readonly("failed_loop", &OuterLoopStats::failed_loop)
        .def_readonly("unrealistic_state", &OuterLoopStats::unrealistic_state)
        .def_readonly("unrealistic_voltages", &OuterLoopStats::unrealistic_voltages,
                      "The buses the realistic-voltage check rejected (a list of UnrealisticVoltage), "
                      "empty unless unrealistic_state.")
        .def_readonly("nb_outer_iterations", &OuterLoopStats::nb_outer_iterations)
        .def_readonly("nb_passes", &OuterLoopStats::nb_passes)
        .def_readonly("loop_iterations", &OuterLoopStats::loop_iterations)
        .def_readonly("nr_iterations", &OuterLoopStats::nr_iterations)
        .def_readonly("decisions", &OuterLoopStats::decisions)
        .def("__repr__", [](const OuterLoopStats & self){
            std::ostringstream out;
            out << "OuterLoopStats(status=" << static_cast<int>(self.status)
                << ", nb_outer_iterations=" << self.nb_outer_iterations
                << ", nb_passes=" << self.nb_passes << ")";
            return out.str();
        });

    // Read-only: built only by a solve (LSGrid.get_outer_resume_point), and handed back to one
    // (LSGrid.set_outer_resume_point). Immutable, so a copy is the same object. Plain data (the
    // loops' end state by element id), but it has no serialised form: not picklable.
    py::class_<OuterResumePoint, std::shared_ptr<OuterResumePoint> >(m, "OuterResumePoint",
                                                                     DocSolver::OuterResumePoint.c_str())
        .def_readonly("loop_names", &OuterResumePoint::loop_names,
                      "The outer loops the point was taken with, in their order: a solve resuming from it must run the same list.")
        .def_property_readonly("phase_tap", [](const OuterResumePoint & self){ return self.state.phase_tap; },
                      "The tap each phase shifter settled on, by transformer id (INT_MIN where no loop handled it).")
        .def_property_readonly("ratio_tap", [](const OuterResumePoint & self){ return self.state.ratio_tap; },
                      "The tap each ratio-controlled transformer settled on, by transformer id (INT_MIN where none).")
        .def_property_readonly("sections", [](const OuterResumePoint & self){ return self.state.shunt_sections; },
                      "The section count each controlled shunt settled on, by shunt id (INT_MIN where none).")
        .def_property_readonly("gen_target_p", [](const OuterResumePoint & self){ return self.state.gen_target_p; },
                      "The active target (MW) a loop moved each generator to, NaN where none moved it (empty: none at all).")
        .def_property_readonly("storage_target_p", [](const OuterResumePoint & self){ return self.state.storage_target_p; },
                      "The same for the storage units (MW, load convention).")
        .def_property_readonly("load_target_p", [](const OuterResumePoint & self){ return self.state.load_target_p; },
                      "The same for the loads (MW, load convention).")
        .def_property_readonly("sgen_target_p", [](const OuterResumePoint & self){ return self.state.sgen_target_p; },
                      "The same for the static generators (MW).")
        .def_property_readonly("hvdc_status", [](const OuterResumePoint & self){ return self.state.hvdc_status; },
                      "The regime the loops left each hvdc line in, by line id (0 linear, +1 / -1 saturated, 2 where "
                      "none set one; empty: none at all).")
        .def_property_readonly("gen_voltage_control_status", [](const OuterResumePoint & self){ return self.state.gen_voltage_control; },
                      "The VoltageControlStatus (as an int) the loops left each generator in, -1 where none set one "
                      "(empty: none at all). Likewise storage_voltage_control_status, svc_voltage_control_status, "
                      "station_1_voltage_control_status and station_2_voltage_control_status (by hvdc line id).")
        .def_property_readonly("storage_voltage_control_status", [](const OuterResumePoint & self){ return self.state.storage_voltage_control; },
                      "See gen_voltage_control_status.")
        .def_property_readonly("svc_voltage_control_status", [](const OuterResumePoint & self){ return self.state.svc_voltage_control; },
                      "See gen_voltage_control_status.")
        .def_property_readonly("station_1_voltage_control_status", [](const OuterResumePoint & self){ return self.state.station_1_voltage_control; },
                      "See gen_voltage_control_status.")
        .def_property_readonly("station_2_voltage_control_status", [](const OuterResumePoint & self){ return self.state.station_2_voltage_control; },
                      "See gen_voltage_control_status.")
        .def_property_readonly("gen_slack_status", [](const OuterResumePoint & self){ return self.state.gen_slack; },
                      "The SlackStatus (as an int) each generator was left in, -1 where none was set (empty: none at "
                      "all): by the loops, or NO_SHARE by a distributed-slack Newton (NROuterDist_*) for a unit it gave "
                      "no share. Likewise storage_slack_status, load_slack_status and sgen_slack_status.")
        .def_property_readonly("storage_slack_status", [](const OuterResumePoint & self){ return self.state.storage_slack; },
                      "See gen_slack_status.")
        .def_property_readonly("load_slack_status", [](const OuterResumePoint & self){ return self.state.load_slack; },
                      "See gen_slack_status.")
        .def_property_readonly("sgen_slack_status", [](const OuterResumePoint & self){ return self.state.sgen_slack; },
                      "See gen_slack_status.")
        .def_property_readonly("svc_standby_status", [](const OuterResumePoint & self){ return self.state.svc_standby; },
                      "The StandbyStatus (as an int) the loops left each SVC in, -1 where none set one (empty: none at all).")
        .def_readonly("gen_input_p", &OuterResumePoint::gen_input_p,
                      "The input target (MW) each generator of `gen_target_p` had in that solve, NaN elsewhere.")
        .def_readonly("storage_input_p", &OuterResumePoint::storage_input_p,
                      "The same for the storage units.")
        .def_readonly("load_input_p", &OuterResumePoint::load_input_p,
                      "The same for the loads.")
        .def_readonly("sgen_input_p", &OuterResumePoint::sgen_input_p,
                      "The same for the static generators.")
        .def_readonly("V", &OuterResumePoint::V, "The solve's complex voltages (pu), solver bus numbering.")
        .def_readonly("bus_grid", &OuterResumePoint::bus_grid, "The grid bus of each solver bus of that solve.")
        .def("__copy__", [](const std::shared_ptr<OuterResumePoint> & self){ return self; })
        .def("__deepcopy__", [](const std::shared_ptr<OuterResumePoint> & self, py::dict){ return self; }, py::arg("memo"))
        .def("__repr__", [](const OuterResumePoint & self){
            std::ostringstream out;
            out << "OuterResumePoint(nb_loops=" << self.loop_names.size() << ", nb_bus_solver=" << self.V.size() << ")";
            return out.str();
        });

    // abstract: the loops themselves are bound with their parameters next to it
    // A loop is rebuilt from its name and its flattened parameters, as LSGrid::set_state does:
    // that is also what pickles it (and copy.deepcopy), for every loop type at once.
    m.def("make_outer_loop",
          [](const std::string & name, const std::vector<int> & int_params, const std::vector<double> & real_params){
              AlgoConfig cfg;
              cfg.int_params = int_params;
              cfg.real_params = real_params;
              return make_outer_loop(name, cfg);
          },
          py::arg("name"), py::arg("int_params") = std::vector<int>(), py::arg("real_params") = std::vector<double>(),
          "The outer loop called `name` (BaseOuterLoop.name()) with the parameters `get_params()` gives: "
          "what a saved loop list is restored from. Raises on an unknown name or parameters the loop refuses.");

    py::class_<BaseOuterLoop, std::shared_ptr<BaseOuterLoop> >(m, "BaseOuterLoop", DocSolver::BaseOuterLoop.c_str())
        .def("name", &BaseOuterLoop::name)
        .def("get_params", &BaseOuterLoop::get_params,
             "The loop's parameters, flattened as an AlgoConfig (int_params, real_params): with name(), "
             "what make_outer_loop rebuilds the loop from")
        .def("__reduce__", [](const BaseOuterLoop & self){
            const AlgoConfig cfg = self.get_params();
            py::object factory = py::module_::import("lightsim2grid.lightsim2grid_cpp").attr("make_outer_loop");
            return py::make_tuple(factory, py::make_tuple(self.name(), cfg.int_params, cfg.real_params));
        })
        .def("__repr__", [](const BaseOuterLoop & self){ return self.name() + "()"; });

    py::class_<DistributedSlackLoop, BaseOuterLoop, std::shared_ptr<DistributedSlackLoop> >(
            m, "DistributedSlack", DocSolver::DistributedSlackLoop.c_str())
        .def(py::init([](real_type slack_bus_p_max_mismatch_mw, bool fail_on_residue, real_type p_residue_eps_mw,
                         real_type moved_fraction, bool run_without_participant){
                 DistributedSlackLoop::Params params;
                 params.run_without_participant = run_without_participant;
                 params.slack_bus_p_max_mismatch_mw = slack_bus_p_max_mismatch_mw;
                 params.fail_on_residue = fail_on_residue;
                 params.p_residue_eps_mw = p_residue_eps_mw;
                 params.moved_fraction = moved_fraction;
                 return std::make_shared<DistributedSlackLoop>(params);  // checks them
             }),
             py::arg("slack_bus_p_max_mismatch_mw") = DistributedSlackLoop::Params().slack_bus_p_max_mismatch_mw,
             py::arg("fail_on_residue") = DistributedSlackLoop::Params().fail_on_residue,
             py::arg("p_residue_eps_mw") = DistributedSlackLoop::Params().p_residue_eps_mw,
             py::arg("moved_fraction") = DistributedSlackLoop::Params().moved_fraction,
             py::arg("run_without_participant") = DistributedSlackLoop::Params().run_without_participant)
        .def_property_readonly("run_without_participant",
                               [](const DistributedSlackLoop & self){ return self.params().run_without_participant; },
                               "Run even without a unit off the slack bus taking part (OpenLoadFlow with distributedSlack on): "
                               "with fail_on_residue, a mismatch above the threshold then fails the solve")
        .def_property_readonly("slack_bus_p_max_mismatch_mw",
                               [](const DistributedSlackLoop & self){ return self.params().slack_bus_p_max_mismatch_mw; },
                               "OpenLoadFlow's slackBusPMaxMismatch, MW: below it the slack bus keeps what it absorbed")
        .def_property_readonly("fail_on_residue",
                               [](const DistributedSlackLoop & self){ return self.params().fail_on_residue; },
                               "OpenLoadFlow's slackDistributionFailureBehavior: FAIL (True) or LEAVE_ON_SLACK_BUS (False) "
                               "when every unit reached a bound before the mismatch was shared")
        .def_property_readonly("p_residue_eps_mw",
                               [](const DistributedSlackLoop & self){ return self.params().p_residue_eps_mw; },
                               "OpenLoadFlow's P_RESIDUE_EPS, MW: what is left to share below it is nothing")
        .def_property_readonly("moved_fraction",
                               [](const DistributedSlackLoop & self){ return self.params().moved_fraction; },
                               "OpenLoadFlow's PreviousStateInfo.moved: the units moved when they moved by more than "
                               "this fraction of p_residue_eps_mw");

    py::class_<HvdcAcEmulationLimitsLoop, BaseOuterLoop, std::shared_ptr<HvdcAcEmulationLimitsLoop> >(
            m, "HvdcAcEmulationLimits", DocSolver::HvdcAcEmulationLimitsLoop.c_str())
        .def(py::init<>());

    py::class_<VoltageMonitoringLoop, BaseOuterLoop, std::shared_ptr<VoltageMonitoringLoop> >(
            m, "VoltageMonitoring", DocSolver::VoltageMonitoringLoop.c_str())
        .def(py::init<>());

    py::class_<ReactiveLimitsLoop, BaseOuterLoop, std::shared_ptr<ReactiveLimitsLoop> >(
            m, "ReactiveLimits", DocSolver::ReactiveLimitsLoop.c_str())
        .def(py::init([](int max_pq_pv_switch, real_type max_reactive_power_mismatch, py::object robust_mode,
                         real_type min_realistic_voltage, real_type max_realistic_voltage,
                         real_type mismatch_base_mva, real_type realistic_voltage_margin,
                         real_type robust_restart_vm_pu) {
                 ReactiveLimitsLoop::Params params;
                 params.max_pq_pv_switch = max_pq_pv_switch;
                 params.max_reactive_power_mismatch = max_reactive_power_mismatch;
                 // None: the driver's (LSGrid.set_outer_loop_driver_params)
                 params.robust_mode = robust_mode.is_none() ? -1 : (robust_mode.cast<bool>() ? 1 : 0);
                 params.min_realistic_voltage = min_realistic_voltage;
                 params.max_realistic_voltage = max_realistic_voltage;
                 params.mismatch_base_mva = mismatch_base_mva;
                 params.realistic_voltage_margin = realistic_voltage_margin;
                 params.robust_restart_vm_pu = robust_restart_vm_pu;
                 return std::make_shared<ReactiveLimitsLoop>(params);  // checks them
             }),
             py::arg("max_pq_pv_switch") = ReactiveLimitsLoop::Params().max_pq_pv_switch,
             py::arg("max_reactive_power_mismatch") = ReactiveLimitsLoop::Params().max_reactive_power_mismatch,
             py::arg("robust_mode") = py::none(),
             py::arg("min_realistic_voltage") = ReactiveLimitsLoop::Params().min_realistic_voltage,
             py::arg("max_realistic_voltage") = ReactiveLimitsLoop::Params().max_realistic_voltage,
             py::arg("mismatch_base_mva") = ReactiveLimitsLoop::Params().mismatch_base_mva,
             py::arg("realistic_voltage_margin") = ReactiveLimitsLoop::Params().realistic_voltage_margin,
             py::arg("robust_restart_vm_pu") = ReactiveLimitsLoop::Params().robust_restart_vm_pu)
        .def_property_readonly("robust_mode", [](const ReactiveLimitsLoop & self) -> py::object {
                                   const int mode = self.params().robust_mode;
                                   if (mode < 0) return py::none();
                                   return py::bool_(mode != 0);
                               },
                               "OpenLoadFlow's voltageRemoteControlRobustMode; None: the driver's "
                               "(OuterLoopDriverParams.voltage_remote_control_robust_mode)")
        .def_property_readonly("min_realistic_voltage", [](const ReactiveLimitsLoop & self){ return self.params().min_realistic_voltage; },
                               "OpenLoadFlow's minRealisticVoltage, pu; NaN: the driver's "
                               "(OuterLoopDriverParams.min_realistic_voltage)")
        .def_property_readonly("max_realistic_voltage", [](const ReactiveLimitsLoop & self){ return self.params().max_realistic_voltage; },
                               "OpenLoadFlow's maxRealisticVoltage, pu; NaN: the driver's "
                               "(OuterLoopDriverParams.max_realistic_voltage)")
        .def_property_readonly("max_pq_pv_switch", [](const ReactiveLimitsLoop & self){ return self.params().max_pq_pv_switch; },
                               "OpenLoadFlow's reactiveLimitsMaxPqPvSwitch: how many times a bus may go back PV")
        .def_property_readonly("max_reactive_power_mismatch", [](const ReactiveLimitsLoop & self){ return self.params().max_reactive_power_mismatch; },
                               "OpenLoadFlow's maxReactivePowerMismatch (its newtonRaphsonConvEpsPerEq), pu of mismatch_base_mva")
        .def_property_readonly("mismatch_base_mva", [](const ReactiveLimitsLoop & self){ return self.params().mismatch_base_mva; },
                               "the base of max_reactive_power_mismatch, MVA (OpenLoadFlow's own)")
        .def_property_readonly("realistic_voltage_margin", [](const ReactiveLimitsLoop & self){ return self.params().realistic_voltage_margin; },
                               "OpenLoadFlow's REALISTIC_VOLTAGE_MARGIN (the robust mode's)")
        .def_property_readonly("robust_restart_vm_pu", [](const ReactiveLimitsLoop & self){ return self.params().robust_restart_vm_pu; },
                               "the magnitude the robust mode restarts a bus from, pu");

    py::class_<PhaseControlLoop, BaseOuterLoop, std::shared_ptr<PhaseControlLoop> >(
            m, "PhaseControl",
            "OpenLoadFlow's PhaseControl outer loop (CONTINUOUS_WITH_DISCRETISATION, what its "
            "phaseShifterRegulationOn creates; not in the default list). The phase shifters whose "
            "tap changer regulates (LSGrid.set_trafo_phase_tap_regulation): an active power one is "
            "first solved for its shift, which is then rounded to the closest tap; a current limiter "
            "above its limit moves one tap at a time. The positions it leaves are in the results "
            "(TrafoInfo.res_phase_tap_position), the inputs are not modified.")
        .def(py::init([]() { return std::make_shared<PhaseControlLoop>(); }));

    py::class_<TransformerVoltageControlLoop, BaseOuterLoop, std::shared_ptr<TransformerVoltageControlLoop> >(
            m, "TransformerVoltageControl",
            "OpenLoadFlow's TransformerVoltageControl outer loop (AFTER_GENERATOR_VOLTAGE_CONTROL, what its "
            "transformerVoltageControlOn creates with that mode; not in the default list). The transformers "
            "whose ratio tap changer regulates a voltage (LSGrid.set_trafo_ratio_tap_regulation) are solved "
            "for their ratios, the generators of the low voltage buses frozen meanwhile, then rounded to their "
            "closest tap. The positions it leaves are in the results (TrafoInfo.res_ratio_tap_position), the "
            "inputs are not modified. Its parameters are keyword arguments of the constructor, OpenLoadFlow's "
            "values by default, read-only afterwards.")
        .def(py::init([](bool use_initial_tap_position, real_type max_controlled_nominal_voltage,
                         real_type min_target_deadband_kv) {
                 TransformerVoltageControlLoop::Params params;
                 params.use_initial_tap_position = use_initial_tap_position;
                 params.max_controlled_nominal_voltage = max_controlled_nominal_voltage;
                 params.min_target_deadband_kv = min_target_deadband_kv;
                 return std::make_shared<TransformerVoltageControlLoop>(params);  // checks them
             }),
             py::arg("use_initial_tap_position") = TransformerVoltageControlLoop::Params().use_initial_tap_position,
             py::arg("max_controlled_nominal_voltage") = TransformerVoltageControlLoop::Params().max_controlled_nominal_voltage,
             py::arg("min_target_deadband_kv") = TransformerVoltageControlLoop::Params().min_target_deadband_kv)
        .def_property_readonly("use_initial_tap_position",
                               [](const TransformerVoltageControlLoop & self){ return self.params().use_initial_tap_position; },
                               "OpenLoadFlow's transformerVoltageControlUseInitialTapPosition")
        .def_property_readonly("max_controlled_nominal_voltage",
                               [](const TransformerVoltageControlLoop & self){ return self.params().max_controlled_nominal_voltage; },
                               "OpenLoadFlow's generatorVoltageControlMinNominalVoltage, kV (< 0: automatic)")
        .def_property_readonly("min_target_deadband_kv",
                               [](const TransformerVoltageControlLoop & self){ return self.params().min_target_deadband_kv; },
                               "the deadband of a group none of whose transformers has one, kV "
                               "(OpenLoadFlow's MIN_TARGET_DEADBAND_KV)");

    py::class_<ShuntVoltageControlLoop, BaseOuterLoop, std::shared_ptr<ShuntVoltageControlLoop> >(
            m, "ShuntVoltageControl",
            "OpenLoadFlow's ShuntVoltageControl outer loop (WITH_GENERATOR_VOLTAGE_CONTROL, what its "
            "shuntCompensatorVoltageControlOn creates with that mode; not in the default list). The regulating "
            "shunts of a bus (LSGrid.set_shunt_section_regulation) are solved for their susceptance, then "
            "rounded to sections. Put it after TransformerVoltageControl, as OpenLoadFlow does: a transformer "
            "regulating the same bus takes precedence. The counts it leaves are in the results "
            "(ShuntInfo.res_section_count), the inputs are not modified.")
        .def(py::init([]() { return std::make_shared<ShuntVoltageControlLoop>(); }));

    // ---- TimerJac ----
    py::class_<TimerJac>(m, "TimerJac", DocSolver::TimerJac.c_str())
        .def_readonly("timer_Fx",         &TimerJac::timer_Fx_, DocSolver::timer_Fx.c_str())
        .def_readonly("timer_solve",      &TimerJac::timer_solve_, DocSolver::timer_solve.c_str())
        .def_readonly("timer_factor",     &TimerJac::timer_factor_, DocSolver::timer_factor.c_str())
        .def_readonly("timer_refactor",   &TimerJac::timer_refactor_, DocSolver::timer_refactor.c_str())
        .def_readonly("timer_initialize", &TimerJac::timer_initialize_, DocSolver::timer_initialize.c_str())
        .def_readonly("timer_check",      &TimerJac::timer_check_, DocSolver::timer_check.c_str())
        .def_readonly("timer_dSbus",      &TimerJac::timer_dSbus_, DocSolver::timer_dSbus.c_str())
        .def_readonly("timer_fillJ",      &TimerJac::timer_fillJ_, DocSolver::timer_fillJ.c_str())
        .def_readonly("timer_Va_Vm",      &TimerJac::timer_Va_Vm_, DocSolver::timer_Va_Vm.c_str())
        .def_readonly("timer_pre_proc",   &TimerJac::timer_pre_proc_, DocSolver::timer_pre_proc.c_str())
        .def_readonly("timer_scale",      &TimerJac::timer_scale_, DocSolver::timer_scale.c_str())
        .def_readonly("timer_mismatch",   &TimerJac::timer_mismatch_, DocSolver::timer_mismatch.c_str())
        .def_readonly("timer_total_nr",   &TimerJac::timer_total_nr_, DocSolver::timer_total_nr.c_str())
        .def("__len__", [](const TimerJac&) { return 13; })
        .def("__getitem__", [](const TimerJac& t, int i) -> double {
            const double vals[13] = {
                t.timer_Fx_, t.timer_solve_, t.timer_factor_,
                t.timer_refactor_, t.timer_initialize_, t.timer_check_,
                t.timer_dSbus_, t.timer_fillJ_, t.timer_Va_Vm_,
                t.timer_pre_proc_, t.timer_scale_, t.timer_mismatch_,
                t.timer_total_nr_
            };
            if (i < 0) i += 13;
            if (i < 0 || i >= 13) throw py::index_error();
            return vals[i];
        })
        .def("__iter__", [](const TimerJac& t) {
            return py::iter(py::make_tuple(
                t.timer_Fx_, t.timer_solve_, t.timer_factor_,
                t.timer_refactor_, t.timer_initialize_, t.timer_check_,
                t.timer_dSbus_, t.timer_fillJ_, t.timer_Va_Vm_,
                t.timer_pre_proc_, t.timer_scale_, t.timer_mismatch_,
                t.timer_total_nr_
            ));
        })
        .def("__repr__", [](const TimerJac& t) {
            return "TimerJac(timer_Fx=" + std::to_string(t.timer_Fx_) +
                   ", timer_solve=" + std::to_string(t.timer_solve_) +
                   ", timer_factor=" + std::to_string(t.timer_factor_) +
                   ", ...)";
        });

    // ---- LinearSolverStats ----
    py::class_<LinearSolverStats>(m, "LinearSolverStats", DocSolver::LinearSolverStats.c_str())
        .def_readonly("nb_reset",                      &LinearSolverStats::nb_reset, DocSolver::nb_reset.c_str())
        .def_readonly("nb_analyze",                     &LinearSolverStats::nb_analyze, DocSolver::nb_analyze.c_str())
        .def_readonly("nb_analysis_shared",             &LinearSolverStats::nb_analysis_shared, DocSolver::nb_analysis_shared.c_str())
        .def_readonly("nb_factorize",                   &LinearSolverStats::nb_factorize, DocSolver::nb_factorize.c_str())
        .def_readonly("nb_refactorize",                 &LinearSolverStats::nb_refactorize, DocSolver::nb_refactorize.c_str())
        .def_readonly("nb_refactorize_failed",          &LinearSolverStats::nb_refactorize_failed, DocSolver::nb_refactorize_failed.c_str())
        .def_readonly("nb_fallback_factorize",          &LinearSolverStats::nb_fallback_factorize, DocSolver::nb_fallback_factorize.c_str())
        .def_readonly("nb_fallback_factorize_failed",   &LinearSolverStats::nb_fallback_factorize_failed, DocSolver::nb_fallback_factorize_failed.c_str())
        .def_readonly("nb_solve",                       &LinearSolverStats::nb_solve, DocSolver::nb_solve.c_str())
        .def_readonly("nb_solve_transpose",             &LinearSolverStats::nb_solve_transpose,
                      "Number of transposed solves (`J^T x = b`, out of the factorization of J). "
                      "Raised by the adjoint of a differentiable batch, never by an ordinary "
                      "powerflow.")
        .def_readonly("timer_initialize",               &LinearSolverStats::timer_initialize_, DocSolver::timer_initialize.c_str())
        .def_readonly("timer_factor",                   &LinearSolverStats::timer_factor_, DocSolver::timer_factor.c_str())
        .def_readonly("timer_refactor",                 &LinearSolverStats::timer_refactor_, DocSolver::timer_refactor.c_str())
        .def_readonly("timer_solve",                    &LinearSolverStats::timer_solve_, DocSolver::timer_solve.c_str())
        .def_readonly("timer_solve_transpose",          &LinearSolverStats::timer_solve_transpose_,
                      "Time spent in the transposed solves, apart from the plain ones (see "
                      "nb_solve_transpose).")
        .def_readonly("min_rgrowth",                    &LinearSolverStats::min_rgrowth_, DocSolver::min_rgrowth.c_str())
        .def("__repr__", [](const LinearSolverStats& s) {
            return "LinearSolverStats(nb_factorize=" + std::to_string(s.nb_factorize) +
                   ", nb_refactorize=" + std::to_string(s.nb_refactorize) +
                   ", nb_refactorize_failed=" + std::to_string(s.nb_refactorize_failed) +
                   ", nb_fallback_factorize=" + std::to_string(s.nb_fallback_factorize) +
                   ", ...)";
        });

    // ---- SparseLU ----
    {
        auto cls = py::class_<NR_SparseLU>(m, "NR_SparseLU", DocSolver::NR_SparseLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NRSing_SparseLU>(m, "NRSing_SparseLU", DocSolver::NRSing_SparseLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NROuter_SparseLU>(m, "NROuter_SparseLU", DocSolver::NROuter.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
    {
        auto cls = py::class_<NROuterDist_SparseLU>(m, "NROuterDist_SparseLU", DocSolver::NROuterDist.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
    {
        auto cls = py::class_<DC_SparseLU>(m, "DC_SparseLU", DocSolver::DC_SparseLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<FDPF_XB_SparseLU>(m, "FDPF_XB_SparseLU", DocSolver::FDPF_XB_SparseLU.c_str())
            .def(py::init<>())
            .def("debug_get_Bp_python",  &FDPF_XB_SparseLU::debug_get_Bp_python,  DocLSGrid::_internal_do_not_use.c_str())
            .def("debug_get_Bpp_python", &FDPF_XB_SparseLU::debug_get_Bpp_python, DocLSGrid::_internal_do_not_use.c_str());
        bind_algo_methods(cls);
        bind_fdpf_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<FDPF_BX_SparseLU>(m, "FDPF_BX_SparseLU", DocSolver::FDPF_BX_SparseLU.c_str())
            .def(py::init<>())
            .def("debug_get_Bp_python",  &FDPF_BX_SparseLU::debug_get_Bp_python,  DocLSGrid::_internal_do_not_use.c_str())
            .def("debug_get_Bpp_python", &FDPF_BX_SparseLU::debug_get_Bpp_python, DocLSGrid::_internal_do_not_use.c_str());
        bind_algo_methods(cls);
        bind_fdpf_linear_solver_stats(cls);
    }

#if defined(KLU_SOLVER_AVAILABLE) || defined(_READ_THE_DOCS)
    {
        auto cls = py::class_<NR_KLU>(m, "NR_KLU", DocSolver::NR_KLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NRSing_KLU>(m, "NRSing_KLU", DocSolver::NRSing_KLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<DC_KLU>(m, "DC_KLU", DocSolver::DC_KLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<FDPF_XB_KLU>(m, "FDPF_XB_KLU", DocSolver::FDPF_XB_KLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_fdpf_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<FDPF_BX_KLU>(m, "FDPF_BX_KLU", DocSolver::FDPF_BX_KLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_fdpf_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NRRefactorRetry_KLU>(m, "NRRefactorRetry_KLU", DocSolver::NRRefactorRetry_KLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NROuter_KLU>(m, "NROuter_KLU", DocSolver::NROuter.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
    {
        auto cls = py::class_<NROuterDist_KLU>(m, "NROuterDist_KLU", DocSolver::NROuterDist.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
    {
        auto cls = py::class_<NR_KLUStaticPivot>(m, "NR_KLUStaticPivot", DocSolver::NR_KLUStaticPivot.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NRSing_KLUStaticPivot>(m, "NRSing_KLUStaticPivot", DocSolver::NR_KLUStaticPivot.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NROuter_KLUStaticPivot>(m, "NROuter_KLUStaticPivot", DocSolver::NROuter.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
    {
        auto cls = py::class_<NROuterDist_KLUStaticPivot>(m, "NROuterDist_KLUStaticPivot", DocSolver::NROuterDist.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
#endif  // KLU_SOLVER_AVAILABLE (or _READ_THE_DOCS)

#if defined(NICSLU_SOLVER_AVAILABLE) || defined(_READ_THE_DOCS)
    {
        auto cls = py::class_<NR_NICSLU>(m, "NR_NICSLU", DocSolver::NR_NICSLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NRSing_NICSLU>(m, "NRSing_NICSLU", DocSolver::NRSing_NICSLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<DC_NICSLU>(m, "DC_NICSLU", DocSolver::DC_NICSLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<FDPF_XB_NICSLU>(m, "FDPF_XB_NICSLU", DocSolver::FDPF_XB_NICSLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_fdpf_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<FDPF_BX_NICSLU>(m, "FDPF_BX_NICSLU", DocSolver::FDPF_BX_NICSLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_fdpf_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NRRefactorRetry_NICSLU>(m, "NRRefactorRetry_NICSLU", DocSolver::NRRefactorRetry_NICSLU.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NROuter_NICSLU>(m, "NROuter_NICSLU", DocSolver::NROuter.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
    {
        auto cls = py::class_<NROuterDist_NICSLU>(m, "NROuterDist_NICSLU", DocSolver::NROuterDist.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
#endif  // NICSLU_SOLVER_AVAILABLE (or _READ_THE_DOCS)

#if defined(CKTSO_SOLVER_AVAILABLE) || defined(_READ_THE_DOCS)
    {
        auto cls = py::class_<NR_CKTSO>(m, "NR_CKTSO", DocSolver::NR_CKTSO.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NRSing_CKTSO>(m, "NRSing_CKTSO", DocSolver::NRSing_CKTSO.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<DC_CKTSO>(m, "DC_CKTSO", DocSolver::DC_CKTSO.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<FDPF_XB_CKTSO>(m, "FDPF_XB_CKTSO", DocSolver::FDPF_XB_CKTSO.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_fdpf_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<FDPF_BX_CKTSO>(m, "FDPF_BX_CKTSO", DocSolver::FDPF_BX_CKTSO.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_fdpf_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NRRefactorRetry_CKTSO>(m, "NRRefactorRetry_CKTSO", DocSolver::NRRefactorRetry_CKTSO.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
    }
    {
        auto cls = py::class_<NROuter_CKTSO>(m, "NROuter_CKTSO", DocSolver::NROuter.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
    {
        auto cls = py::class_<NROuterDist_CKTSO>(m, "NROuterDist_CKTSO", DocSolver::NROuterDist.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
        bind_nr_algo_policies(cls);
        bind_linear_solver_stats(cls);
        bind_outer_algo(cls);
    }
#endif  // CKTSO_SOLVER_AVAILABLE (or _READ_THE_DOCS)

    {
        auto cls = py::class_<GaussSeidelAlgo>(m, "GaussSeidelAlgo", DocSolver::GaussSeidelAlgo.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
    }
    {
        auto cls = py::class_<GaussSeidelSynchAlgo>(m, "GaussSeidelSynchAlgo", DocSolver::GaussSeidelSynchAlgo.c_str())
            .def(py::init<>());
        bind_algo_methods(cls);
    }

    // Only "const" methods exported so Python cannot modify the internal solver of a gridmodel
    py::class_<AlgorithmSelector>(m, "AlgorithmSelector", DocSolver::AlgorithmSelector.c_str())
        .def(py::init<>())
        .def("get_type",             &AlgorithmSelector::get_type,             DocSolver::get_type.c_str())
        // copies, as for the algorithms themselves (bind_algo_methods)
        .def("get_Va",               &AlgorithmSelector::get_Va,               DocSolver::get_Va.c_str(), py::return_value_policy::copy)
        .def("get_Vm",               &AlgorithmSelector::get_Vm,               DocSolver::get_Vm.c_str(), py::return_value_policy::copy)
        .def("get_V",                &AlgorithmSelector::get_V,                DocSolver::get_V.c_str(), py::return_value_policy::copy)
        .def("get_Va_internal",      &AlgorithmSelector::get_Va,               DocSolver::get_Va_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_Vm_internal",      &AlgorithmSelector::get_Vm,               DocSolver::get_Vm_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_V_internal",       &AlgorithmSelector::get_V,                DocSolver::get_V_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_J",                &AlgorithmSelector::get_J_python,         DocSolver::chooseSolver_get_J_python.c_str())
        .def("get_J_internal", [](const py::object & self){
                const AlgorithmSelector & algo = self.cast<const AlgorithmSelector &>();
                // a plugin's get_J may return a Ref holding a copy of its own, gone with it
                if(!algo.is_builtin_algo()) return sparse_to_scipy(algo.get_J_python());
                return sparse_const_view_to_scipy(algo.get_J(), self);
            }, DocSolver::get_J_internal.c_str())
        .def("get_theta_to_J_col",   &AlgorithmSelector::get_theta_to_J_col_python, "bus_id -> Jacobian column of its voltage-angle (theta) unknown, -1 if none")
        .def("get_vm_to_J_col",      &AlgorithmSelector::get_vm_to_J_col_python,    "bus_id -> Jacobian column of its voltage-magnitude (vm) unknown, -1 if none")
        .def("get_q_to_J_col",       &AlgorithmSelector::get_q_to_J_col_python,     "bus_id -> Jacobian column of its reactive (q) unknown, currently always -1")
        .def("get_error",            &AlgorithmSelector::get_error,            DocSolver::get_error.c_str())
        .def("get_nb_iter",          &AlgorithmSelector::get_nb_iter,          DocSolver::get_nb_iter.c_str())
        .def("converged",            &AlgorithmSelector::converged,            DocSolver::converged.c_str())
        .def("get_computation_time", &AlgorithmSelector::get_computation_time, DocSolver::get_computation_time.c_str())
        .def("get_timers",           &AlgorithmSelector::get_timers,           "TODO")
        .def("get_timers_jacobian",  &AlgorithmSelector::get_timers_jacobian,  "TODO")
        .def("get_timers_ptdf_lodf", &AlgorithmSelector::get_timers_ptdf_lodf, "TODO")
        .def("get_linear_solver_stats", &AlgorithmSelector::get_linear_solver_stats,
            "Per-call counters and timings for the underlying linear solver (LinearSolverStats). "
            "All-zero if the active solver doesn't track them (e.g. GaussSeidel, or the "
            "FDPF family which exposes get_linear_solver_stats_bp/_bpp on its own concrete "
            "Python type instead, since it holds two linear solvers).")
        .def("supports_outer_loops", &AlgorithmSelector::supports_outer_loops,
            "Whether the active algorithm runs outer loops (the NROuter_* family)")
        .def("get_outer_loop_stats", &AlgorithmSelector::get_outer_loop_stats, DocSolver::OuterLoopStats.c_str())
        .def("get_outer_control_layout", &AlgorithmSelector::get_outer_control_layout,
            "Where the outer loops' continuous controls sit in J (OuterControlLayout), as the last "
            "rebuild of the system left them; empty without outer loops or without such controls")
        .def("get_fdpf_xb_lu",       &AlgorithmSelector::get_fdpf_xb_lu,  py::return_value_policy::reference_internal, DocLSGrid::_internal_do_not_use.c_str())
        .def("get_fdpf_bx_lu",       &AlgorithmSelector::get_fdpf_bx_lu,  py::return_value_policy::reference_internal, DocLSGrid::_internal_do_not_use.c_str());
}
