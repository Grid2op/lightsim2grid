// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "binding_declarations.hpp"
#include "pickle_helpers.hpp"
#include "binary_helpers.hpp"
#include "sparse_helpers.hpp"
#include "LSGrid.hpp"
#include "help_fun_msg.hpp"

#include <limits>
#include <sstream>

using namespace ls2g;

namespace {
// the setters that took a regulated bus: kept to name what replaces them
[[noreturn]] void refuse_regulated_bus(const char * old_fun, const char * new_fun){
    std::ostringstream exc_;
    exc_ << "LSGrid." << old_fun << ": a regulator does not regulate a bus any more, but an element (or a "
         << "busbar section), which its bus follows from. Use LSGrid." << new_fun << ", `type` being a "
         << "lightsim2grid.elements.TerminalKind (ITSELF for its own bus).";
    throw std::runtime_error(exc_.str());
}
}  // namespace

void bind_gridmodel(py::module_& m) {
    py::class_<slack_redistribution::Report>(m, "SlackRedistributionReport",
        "What LSGrid.prebalance_active_power / consider_only_main_component(prebalance_active_power=True) did: "
        "the imbalance shared (MW, > 0: the units inject more), how many units took part, how many reached "
        "a bound (and left the distributed slack), how many rounds it took, what could not be placed, and "
        "whether every unit of the distributed slack saturated (in which case none left it). "
        "consider_only_main_component also says which bus (gridmodel id) holds the angle reference "
        "afterwards (angle_ref_bus) and whether that is another bus than before the call "
        "(angle_ref_moved: the island cut the reference off); prebalance_active_power leaves them "
        "at -1 / False.")
        .def_readonly("mismatch_mw", &slack_redistribution::Report::mismatch_mw)
        .def_readonly("nb_participants", &slack_redistribution::Report::nb_participants)
        .def_readonly("nb_saturated", &slack_redistribution::Report::nb_saturated)
        .def_readonly("nb_rounds", &slack_redistribution::Report::nb_rounds)
        .def_readonly("not_distributed_mw", &slack_redistribution::Report::not_distributed_mw)
        .def_readonly("all_saturated", &slack_redistribution::Report::all_saturated)
        .def_readonly("angle_ref_bus", &slack_redistribution::Report::angle_ref_bus)
        .def_readonly("angle_ref_moved", &slack_redistribution::Report::angle_ref_moved)
        .def("__repr__", [](const slack_redistribution::Report & r){
            std::ostringstream ss;
            ss << "SlackRedistributionReport(mismatch_mw=" << r.mismatch_mw
               << ", nb_participants=" << r.nb_participants
               << ", nb_saturated=" << r.nb_saturated
               << ", nb_rounds=" << r.nb_rounds
               << ", not_distributed_mw=" << r.not_distributed_mw
               << ", all_saturated=" << (r.all_saturated ? "True" : "False")
               << ", angle_ref_bus=" << r.angle_ref_bus
               << ", angle_ref_moved=" << (r.angle_ref_moved ? "True" : "False") << ")";
            return ss.str();
        });

    auto lsgrid_cls = py::class_<LSGrid>(m, "LSGrid", DocLSGrid::LSGrid.c_str())
        .def(py::init<>())
        .def("copy", &LSGrid::copy, DocLSGrid::copy.c_str(), py::return_value_policy::take_ownership)
        .def_property("_ls_to_orig",
                      &LSGrid::get_ls_to_orig,
                      &LSGrid::set_ls_to_orig,
                      DocLSGrid::_ls_to_orig.c_str())
        .def_property("_orig_to_ls",
                      &LSGrid::get_orig_to_ls,
                      &LSGrid::set_orig_to_ls,
                      DocLSGrid::_orig_to_ls.c_str())
        .def_property("_max_nb_bus_per_sub",
                      &LSGrid::get_max_nb_bus_per_sub,
                      &LSGrid::set_max_nb_bus_per_sub,
                      DocLSGrid::_max_nb_bus_per_sub.c_str())
        .def_property("_init_kwargs",
                      &LSGrid::get_init_kwargs,
                      &LSGrid::set_init_kwargs,
                      DocLSGrid::_init_kwargs.c_str())
        .def_property("_bus_fusion_rep",
                      &LSGrid::get_bus_fusion_rep,
                      &LSGrid::set_bus_fusion_rep,
                      DocLSGrid::_bus_fusion_rep.c_str())
        .def_property_readonly("timer_last_ac_pf", &LSGrid::timer_last_ac_pf, DocLSGrid::timer_last_ac_pf.c_str())
        .def_property_readonly("timer_last_dc_pf", &LSGrid::timer_last_dc_pf, DocLSGrid::timer_last_dc_pf.c_str());
    add_pickle(lsgrid_cls, "LSGrid");
    add_binary_serialization(lsgrid_cls);
    // Companion to load_binary(): loads the grid *data* without re-selecting the
    // solver it was saved with. Lets a grid saved with a solver that is not
    // available here (a plugin that has not been loaded, or a built-in needing an
    // optional backend this build lacks) still be loaded -- the grid keeps the
    // default solvers, and you pick one yourself with change_algorithm().
    lsgrid_cls.def_static("load_binary_without_algorithm", [](const std::string& path) {
        return ls2g::load_binary_generic_with<LSGrid>(
            path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR, /*restore_algorithm=*/false);
    }, py::arg("path"),
       "Load a grid saved with save_binary(), WITHOUT restoring the AC / DC solver it "
       "was saved with (nor that solver's configuration): the grid keeps the default "
       "solvers and you select one yourself with change_algorithm(). Use this when "
       "load_binary() reports that the saved solver is unavailable here -- typically a "
       "solver plugin that has not been loaded in this process. Every other check "
       "(binary format, corruption, grid consistency) is applied exactly as in "
       "load_binary().");
    lsgrid_cls
        // whole-grid consistency validation
        .def("check_grid", &LSGrid::check_grid, DocLSGrid::check_grid.c_str())

        // algo config (scaling/refactor policy params)
        .def("get_ac_algo_config", &LSGrid::get_ac_algo_config, DocLSGrid::get_ac_algo_config.c_str())
        .def("set_ac_algo_config", &LSGrid::set_ac_algo_config, py::arg("config"), DocLSGrid::set_ac_algo_config.c_str())
        .def("get_dc_algo_config", &LSGrid::get_dc_algo_config, DocLSGrid::get_dc_algo_config.c_str())
        .def("set_dc_algo_config", &LSGrid::set_dc_algo_config, py::arg("config"), DocLSGrid::set_dc_algo_config.c_str())

        // solver control
        .def("change_algorithm", py::overload_cast<const AlgorithmType&>(&LSGrid::change_algorithm), DocLSGrid::change_algorithm.c_str())
        .def("change_algorithm", py::overload_cast<const std::string&>(&LSGrid::change_algorithm), DocLSGrid::change_algorithm_by_name.c_str())
        .def("available_default_algorithms", &LSGrid::available_default_algorithms, DocLSGrid::available_default_algorithms.c_str())
        .def("available_algorithm_names", &LSGrid::available_algorithm_names, DocLSGrid::available_algorithm_names.c_str())
        .def("get_computation_time", &LSGrid::get_computation_time, DocLSGrid::get_computation_time.c_str())
        .def("get_dc_computation_time", &LSGrid::get_dc_computation_time, DocLSGrid::get_dc_computation_time.c_str())
        .def("get_algo_type", &LSGrid::get_algo_type, DocLSGrid::get_algo_type.c_str())
        .def("get_dc_algo_type", &LSGrid::get_dc_algo_type, DocLSGrid::get_dc_algo_type.c_str())
        .def("get_algo_name", &LSGrid::get_algo_name, DocLSGrid::get_algo_name.c_str())
        .def("get_algo", &LSGrid::get_algo, py::return_value_policy::reference_internal, DocLSGrid::get_algo.c_str())
        .def("get_dc_algo", &LSGrid::get_dc_algo, py::return_value_policy::reference_internal, DocLSGrid::get_dc_algo.c_str())
        .def("clear_outer_loops", &LSGrid::clear_outer_loops,
             "Empty the list of outer loops an NROuter_* algorithm runs (then add_outer_loop the ones wanted, in the "
             "order wanted: the loops are checked in the order of the list). With an empty list an NROuter_* "
             "algorithm is the single-slack Newton-Raphson alone.")
        .def("add_outer_loop", &LSGrid::add_outer_loop, py::arg("loop"),
             "Append an outer loop to the list an NROuter_* algorithm runs (starting from OpenLoadFlow's default list if it "
             "was never edited). The order of the list is the order the loops are checked in, and it changes the "
             "result: to reorder, clear_outer_loops() then add the loops in the order wanted (OpenLoadFlow's order is "
             "DistributedSlack, HvdcAcEmulationLimits, VoltageMonitoring, ReactiveLimits, PhaseControl, "
             "TransformerVoltageControl, ShuntVoltageControl). A list cannot hold the same loop twice: raises a "
             "RuntimeError, as it does for None. See the 'OpenLoadFlow's outer loops' page of the documentation.")
        .def("reset_outer_loops", &LSGrid::reset_outer_loops,
             "Back to OpenLoadFlow's default list of outer loops")
        .def("get_outer_loops", &LSGrid::get_outer_loops,
             "The outer loops an NROuter_* algorithm runs, in the order they are checked in")
        .def("set_outer_loop_driver_params", &LSGrid::set_outer_loop_driver_params, py::arg("params"),
             DocLSGrid::set_outer_loop_driver_params.c_str())
        .def("get_outer_loop_driver_params", &LSGrid::get_outer_loop_driver_params,
             "The parameters of the outer-loop driver, see set_outer_loop_driver_params")
        .def("set_resume_outer_state", &LSGrid::set_resume_outer_state, py::arg("resume"),
             DocLSGrid::set_resume_outer_state.c_str())
        .def("get_resume_outer_state", &LSGrid::get_resume_outer_state,
             DocLSGrid::get_resume_outer_state.c_str())
        .def("get_outer_resume_point",
             [](const LSGrid & self){ return std::const_pointer_cast<OuterResumePoint>(self.get_outer_resume_point()); },
             DocLSGrid::get_outer_resume_point.c_str())
        .def("set_outer_resume_point",
             [](LSGrid & self, const std::shared_ptr<OuterResumePoint> & point){ self.set_outer_resume_point(point); },
             py::arg("point").none(true), DocLSGrid::set_outer_resume_point.c_str())
        .def("has_outer_resume_point", &LSGrid::has_outer_resume_point,
             "Whether the next ac_pf starts its outer loops from a point given by set_outer_resume_point.")
        // deprecated method
        .def("change_solver", py::overload_cast<const AlgorithmType&>(&LSGrid::change_algorithm), "DEPRECATED: use 'change_algorithm' instead")
        .def("change_solver", py::overload_cast<const std::string&>(&LSGrid::change_algorithm), "DEPRECATED: use 'change_algorithm' instead")
        .def("available_solvers", &LSGrid::available_default_algorithms, "DEPRECATED: use 'available_default_algorithms' instead")
        .def("available_solver_names", &LSGrid::available_algorithm_names, "DEPRECATED: use 'available_algorithm_names' instead")
        .def("get_solver_type", &LSGrid::get_algo_type, "DEPRECATED: use 'get_algo_type' instead")
        .def("get_dc_solver_type", &LSGrid::get_dc_algo_type, "DEPRECATED: use 'get_dc_algo_type' instead")
        .def("get_solver", &LSGrid::get_algo, py::return_value_policy::reference_internal, "DEPRECATED: use 'get_algo' instead")
        .def("get_dc_solver", &LSGrid::get_dc_algo, py::return_value_policy::reference_internal, "DEPRECATED: use 'get_dc_algo' instead")
        .def("get_physical_violations", &LSGrid::get_physical_violations,
             py::arg("ac") = true, py::arg("tol_mva") = 1e-4, py::arg("tol_vm_pu") = 1e-4,
             DocLSGrid::get_physical_violations.c_str())
        .def("cap_slack_at_active_limits", &LSGrid::cap_slack_at_active_limits,
             py::arg("max_iter") = 10, py::arg("tol") = 1e-8, py::arg("tol_mw") = 1e-6,
             py::arg("max_rounds") = 10, DocLSGrid::cap_slack_at_active_limits.c_str())
        .def("get_violations", &LSGrid::get_violations,
             py::arg("threshold") = 1., py::arg("ac") = true,
             py::arg("rel_tol") = DEFAULT_VIOLATION_REL_TOL, DocLSGrid::get_violations.c_str())

        // init the grid
        .def("init_bus", &LSGrid::init_bus, DocLSGrid::_internal_do_not_use.c_str())
        .def("init_bus_status", &LSGrid::init_bus_status, DocLSGrid::_internal_do_not_use.c_str())
        .def("set_init_vm_pu", &LSGrid::set_init_vm_pu, DocLSGrid::set_init_vm_pu.c_str())
        .def("get_init_vm_pu", &LSGrid::get_init_vm_pu, DocLSGrid::get_init_vm_pu.c_str())
        .def("set_keep_vinit_at_group_controlled_buses", &LSGrid::set_keep_vinit_at_group_controlled_buses,
             py::arg("keep"), DocLSGrid::set_keep_vinit_at_group_controlled_buses.c_str())
        .def("get_keep_vinit_at_group_controlled_buses", &LSGrid::get_keep_vinit_at_group_controlled_buses,
             DocLSGrid::get_keep_vinit_at_group_controlled_buses.c_str())
        .def("set_uniform_voltage_start", &LSGrid::set_uniform_voltage_start,
             py::arg("uniform"), DocLSGrid::set_uniform_voltage_start.c_str())
        .def("get_uniform_voltage_start", &LSGrid::get_uniform_voltage_start,
             DocLSGrid::get_uniform_voltage_start.c_str())
        .def("set_setpoint_change_tol", &LSGrid::set_setpoint_change_tol,
             py::arg("tol"), DocLSGrid::set_setpoint_change_tol.c_str())
        .def("get_setpoint_change_tol", &LSGrid::get_setpoint_change_tol,
             DocLSGrid::get_setpoint_change_tol.c_str())
        .def("get_group_controlled_buses",
             [](const LSGrid & self){
                 const std::set<int> buses = self.get_group_controlled_buses();
                 return std::vector<int>(buses.begin(), buses.end());
             },
             "The buses (gridmodel ids, sorted) whose voltage a control group holds: a generator "
             "regulating a remote bus, a voltage-mode SVC or an HVDC converter station regulates "
             "them. A generator standing on one cannot be tripped by a batch contingency yet "
             "(ContingencyAnalysisCPP.add_contingency_gen, ScenarioSweepCPP.set_contingency_gens).")
        .def("set_hold_frozen_regulators", &LSGrid::set_hold_frozen_regulators,
             py::arg("hold"), DocLSGrid::set_hold_frozen_regulators.c_str())
        .def("get_hold_frozen_regulators", &LSGrid::get_hold_frozen_regulators,
             DocLSGrid::get_hold_frozen_regulators.c_str())
        .def("set_sn_mva", &LSGrid::set_sn_mva, DocLSGrid::set_sn_mva.c_str())
        .def("get_sn_mva", &LSGrid::get_sn_mva, DocLSGrid::get_sn_mva.c_str())

        // init elements
        .def("init_powerlines", &LSGrid::init_powerlines, DocLSGrid::init_powerlines.c_str())
        .def("init_powerlines_full", &LSGrid::init_powerlines_full, DocLSGrid::init_powerlines_full.c_str())
        .def("init_shunt", &LSGrid::init_shunt, DocLSGrid::init_shunt.c_str())
        .def("init_trafo_pandapower", &LSGrid::init_trafo_pandapower, DocLSGrid::init_trafo_pandapower.c_str())
        .def("init_trafo", &LSGrid::init_trafo, DocLSGrid::init_trafo.c_str())
        .def("update_powerlines_parameters", &LSGrid::update_powerlines_parameters, DocLSGrid::update_powerlines_parameters.c_str())
        .def("update_trafos_parameters", &LSGrid::update_trafos_parameters, DocLSGrid::update_trafos_parameters.c_str())
        .def("update_trafos_parameters_full", &LSGrid::update_trafos_parameters_full, DocLSGrid::update_trafos_parameters_full.c_str())
        .def("init_generators", &LSGrid::init_generators, DocLSGrid::init_generators.c_str())
        .def("init_generators_full", &LSGrid::init_generators_full, DocLSGrid::init_generators_full.c_str())
        .def("init_loads", &LSGrid::init_loads, DocLSGrid::init_loads.c_str())
        .def("init_storages", &LSGrid::init_storages, DocLSGrid::init_storages.c_str())
        .def("init_storages_full", &LSGrid::init_storages_full, DocLSGrid::init_storages_full.c_str())
        .def("init_sgens", &LSGrid::init_sgens, DocLSGrid::init_sgens.c_str())
        .def("init_dclines", &LSGrid::init_dclines, DocLSGrid::init_dclines.c_str())
        .def("init_hvdc_lines", &LSGrid::init_hvdc_lines, DocLSGrid::init_hvdc_lines.c_str())
        .def("init_svcs", &LSGrid::init_svcs, DocLSGrid::init_svcs.c_str())
        .def("init_svcs", [](LSGrid &, const std::vector<int> &, const RealVect &, const RealVect &, const RealVect &,
                             const RealVect &, const RealVect &, const Eigen::VectorXi &, const Eigen::VectorXi &){
                refuse_regulated_bus("init_svcs with regulated buses", "init_svcs without them, then set_svc_regulated_element(svc_id, type, el_id)"); },
             "Refused: the regulated buses are not an argument any more.")
        .def("get_bus_vn_kv", &LSGrid::get_bus_vn_kv, DocLSGrid::get_bus_vn_kv.c_str(), py::return_value_policy::reference_internal)
        // NB no return_value_policy::reference: get_bus_status() now BUILDS the vector from the
        // per-bus element counts and returns it by value, so pybind must copy (the default).
        .def("get_bus_status", &LSGrid::get_bus_status, DocLSGrid::get_bus_status.c_str())
        .def("set_bus_voltage_limits", &LSGrid::set_bus_voltage_limits, DocLSGrid::set_bus_voltage_limits.c_str())
        .def("get_bus_vmin_kv", &LSGrid::get_bus_vmin_kv, DocLSGrid::get_bus_vmin_kv.c_str(), py::return_value_policy::reference_internal)
        .def("get_bus_vmax_kv", &LSGrid::get_bus_vmax_kv, DocLSGrid::get_bus_vmax_kv.c_str(), py::return_value_policy::reference_internal)

        // inspect the grid
        .def("get_substations", &LSGrid::get_substations, DocLSGrid::get_substations.c_str(), py::return_value_policy::reference_internal)
        .def("get_lines", &LSGrid::get_lines, DocLSGrid::get_lines.c_str(), py::return_value_policy::reference_internal)
        .def("get_dclines", &LSGrid::get_dclines, DocLSGrid::get_dclines.c_str(), py::return_value_policy::reference_internal)
        .def("get_trafos", &LSGrid::get_trafos, DocLSGrid::get_trafos.c_str(), py::return_value_policy::reference_internal)
        .def("get_generators", &LSGrid::get_generators, DocLSGrid::get_generators.c_str(), py::return_value_policy::reference_internal)
        .def("get_static_generators", &LSGrid::get_static_generators, DocLSGrid::get_static_generators.c_str(), py::return_value_policy::reference_internal)
        .def("get_svcs", &LSGrid::get_svcs, DocLSGrid::get_svcs.c_str(), py::return_value_policy::reference_internal)
        .def("get_shunts", &LSGrid::get_shunts, DocLSGrid::get_shunts.c_str(), py::return_value_policy::reference_internal)
        .def("get_storages", &LSGrid::get_storages, DocLSGrid::get_storages.c_str(), py::return_value_policy::reference_internal)
        .def("get_loads", &LSGrid::get_loads, DocLSGrid::get_loads.c_str(), py::return_value_policy::reference_internal)

        // pypowsybl compat names
        .def("get_voltage_levels", &LSGrid::get_substations, DocLSGrid::get_substations.c_str(), py::return_value_policy::reference_internal)
        .def("get_2_windings_transformers", &LSGrid::get_trafos, DocLSGrid::get_trafos.c_str(), py::return_value_policy::reference_internal)
        .def("get_shunt_compensators", &LSGrid::get_shunts, DocLSGrid::get_shunts.c_str(), py::return_value_policy::reference_internal)

        // modify the grid
        .def("turnedoff_no_pv", &LSGrid::turnedoff_no_pv, DocLSGrid::turnedoff_no_pv.c_str())
        .def("turnedoff_pv", &LSGrid::turnedoff_pv, DocLSGrid::turnedoff_pv.c_str())
        .def("get_turnedoff_gen_pv", &LSGrid::get_turnedoff_gen_pv, DocLSGrid::get_turnedoff_gen_pv.c_str())
        .def("update_slack_weights", &LSGrid::update_slack_weights, DocLSGrid::update_slack_weights.c_str())
        .def("update_slack_weights_by_id", &LSGrid::update_slack_weights_by_id, DocLSGrid::update_slack_weights_by_id.c_str())
        .def("set_angle_ref_bus", &LSGrid::set_angle_ref_bus, py::arg("bus_id"), DocLSGrid::set_angle_ref_bus.c_str())
        .def("set_angle_ref_element", &LSGrid::set_angle_ref_element, py::arg("type"), py::arg("el_id"),
             DocLSGrid::set_angle_ref_element.c_str())
        .def("get_angle_ref_element", &LSGrid::get_angle_ref_element, DocLSGrid::get_angle_ref_element.c_str())
        .def("adopt_angle_ref_bus", &LSGrid::adopt_angle_ref_bus, py::arg("bus_id"), DocLSGrid::adopt_angle_ref_bus.c_str())
        .def("get_angle_ref_bus", &LSGrid::get_angle_ref_bus, DocLSGrid::get_angle_ref_bus.c_str())
        .def("get_angle_ref_bus_by_user", &LSGrid::get_angle_ref_bus_by_user, DocLSGrid::get_angle_ref_bus_by_user.c_str())
        .def("choose_angle_ref_bus", &LSGrid::choose_angle_ref_bus, DocLSGrid::choose_angle_ref_bus.c_str())
        .def("set_fixed_phasor_slack", &LSGrid::set_fixed_phasor_slack, py::arg("value"), DocLSGrid::set_fixed_phasor_slack.c_str())
        .def("get_fixed_phasor_slack", &LSGrid::get_fixed_phasor_slack, "See set_fixed_phasor_slack.")
        .def("get_active_power_balancing", &LSGrid::get_active_power_balancing, DocLSGrid::get_active_power_balancing.c_str())
        .def("get_active_power_mismatch", &LSGrid::get_active_power_mismatch, DocLSGrid::get_active_power_mismatch.c_str())
        .def("set_max_active_power_mismatch_mw", &LSGrid::set_max_active_power_mismatch_mw, py::arg("value"),
             DocLSGrid::set_max_active_power_mismatch_mw.c_str())
        .def("get_max_active_power_mismatch_mw", &LSGrid::get_max_active_power_mismatch_mw,
             "See set_max_active_power_mismatch_mw.")
        .def("consider_only_main_component", &LSGrid::consider_only_main_component,
             py::arg("prebalance_active_power") = true, DocLSGrid::consider_only_main_component.c_str())
        .def("prebalance_active_power", &LSGrid::prebalance_active_power,
             py::arg("mismatch_mw"), DocLSGrid::prebalance_active_power.c_str())
        .def("set_ignore_status_global", &LSGrid::set_ignore_status_global, DocLSGrid::set_ignore_status_global.c_str())
        .def("set_synch_status_both_side", &LSGrid::set_synch_status_both_side, DocLSGrid::set_synch_status_both_side.c_str())
        .def("get_ignore_status_global", &LSGrid::get_ignore_status_global, DocLSGrid::get_ignore_status_global.c_str())
        .def("get_synch_status_both_side", &LSGrid::get_synch_status_both_side, DocLSGrid::get_synch_status_both_side.c_str())

        // names
        .def("set_line_names", &LSGrid::set_line_names, DocLSGrid::set_line_names.c_str())
        .def("get_line_names", &LSGrid::get_line_names, DocLSGrid::get_line_names.c_str())
        .def("set_dcline_names", &LSGrid::set_dcline_names, DocLSGrid::set_dcline_names.c_str())
        .def("set_dcline_station_names", &LSGrid::set_dcline_station_names, py::arg("names1"), py::arg("names2"),
             DocLSGrid::set_dcline_station_names.c_str())
        .def("set_trafo_names", &LSGrid::set_trafo_names, DocLSGrid::set_trafo_names.c_str())
        .def("get_trafo_names", &LSGrid::get_trafo_names, DocLSGrid::get_trafo_names.c_str())
        .def("set_line_current_limit_side1", &LSGrid::set_line_current_limit_side1, DocLSGrid::set_line_current_limit_side1.c_str())
        .def("set_line_current_limit_side2", &LSGrid::set_line_current_limit_side2, DocLSGrid::set_line_current_limit_side2.c_str())
        .def("set_trafo_current_limit_side1", &LSGrid::set_trafo_current_limit_side1, DocLSGrid::set_trafo_current_limit_side1.c_str())
        .def("set_trafo_current_limit_side2", &LSGrid::set_trafo_current_limit_side2, DocLSGrid::set_trafo_current_limit_side2.c_str())
        .def("set_gen_p_limits", &LSGrid::set_gen_p_limits,
             py::arg("p_min_mw"), py::arg("p_max_mw"),
             "Active power limits (MW) of the generators, OPTIONAL and never enforced -- the "
             "same shape as the current limits above: one entry per generator, NaN where a "
             "machine has none, and two empty vectors to drop them again (`GenInfo.min_p_mw` "
             "/ `max_p_mw` then read NaN).\n\n"
             "What they are for: the distributed slack is solved INSIDE the Newton system, by "
             "fixed participation factors that know nothing about limits, so a participating "
             "machine's converged active power -- its target plus its share of the imbalance "
             "-- can land beyond what it can deliver. That is a physical violation, and these "
             "are what the batch algorithms' `compute_physical_violations` compares against "
             "(LOW_P / HIGH_P on the GENERATOR).")
        .def("set_gen_can_be_pv", &LSGrid::set_gen_can_be_pv,
             py::arg("can_be_pv"),
             "Flag the generators an outer loop pinned at a reactive limit as PQ: one bool per "
             "generator (`GenInfo.can_be_pv`, False by default), never enforced and never read "
             "by a powerflow.\n\n"
             "lightsim2grid never pins a machine itself, so it cannot tell such a machine from "
             "one that was PQ to begin with: the caller says so (`init_from_pypowsybl(can_be_pv=...)` "
             "passes the generators `bake_outer_loops` froze at a limit). What it is for: the "
             "physical checks (`get_physical_violations`, the batch algorithms' "
             "`compute_physical_violations`) only consider a flagged PQ machine when looking for "
             "one whose regulated voltage would make an outer loop switch it back to PV.")
        .def("set_gen_can_join_slack", &LSGrid::set_gen_can_join_slack, py::arg("gen_id"), py::arg("value"),
             DocLSGrid::with_id_name(DocLSGrid::set_can_join_slack, "gen_id").c_str())
        .def("set_gen_slack_weight", &LSGrid::set_gen_slack_weight, py::arg("gen_id"), py::arg("weight"),
             DocLSGrid::with_id_name(DocLSGrid::set_slack_weight, "gen_id").c_str())
        .def("set_gen_slack_status", &LSGrid::set_gen_slack_status, py::arg("gen_id"), py::arg("status"),
             DocLSGrid::with_id_name(DocLSGrid::set_slack_status, "gen_id").c_str())
        .def("set_storage_can_join_slack", &LSGrid::set_storage_can_join_slack, py::arg("storage_id"), py::arg("value"),
             DocLSGrid::with_id_name(DocLSGrid::set_can_join_slack, "storage_id").c_str())
        .def("set_storage_slack_weight", &LSGrid::set_storage_slack_weight, py::arg("storage_id"), py::arg("weight"),
             DocLSGrid::with_id_name(DocLSGrid::set_slack_weight, "storage_id").c_str())
        .def("set_storage_slack_status", &LSGrid::set_storage_slack_status, py::arg("storage_id"), py::arg("status"),
             DocLSGrid::with_id_name(DocLSGrid::set_slack_status, "storage_id").c_str())
        .def("set_load_can_join_slack", &LSGrid::set_load_can_join_slack, py::arg("load_id"), py::arg("value"),
             DocLSGrid::with_id_name(DocLSGrid::set_can_join_slack, "load_id").c_str())
        .def("set_load_slack_weight", &LSGrid::set_load_slack_weight, py::arg("load_id"), py::arg("weight"),
             DocLSGrid::with_id_name(DocLSGrid::set_slack_weight, "load_id").c_str())
        .def("set_load_slack_status", &LSGrid::set_load_slack_status, py::arg("load_id"), py::arg("status"),
             DocLSGrid::with_id_name(DocLSGrid::set_slack_status, "load_id").c_str())
        .def("set_sgen_can_join_slack", &LSGrid::set_sgen_can_join_slack, py::arg("sgen_id"), py::arg("value"),
             DocLSGrid::with_id_name(DocLSGrid::set_can_join_slack, "sgen_id").c_str())
        .def("set_sgen_slack_weight", &LSGrid::set_sgen_slack_weight, py::arg("sgen_id"), py::arg("weight"),
             DocLSGrid::with_id_name(DocLSGrid::set_slack_weight, "sgen_id").c_str())
        .def("set_sgen_slack_status", &LSGrid::set_sgen_slack_status, py::arg("sgen_id"), py::arg("status"),
             DocLSGrid::with_id_name(DocLSGrid::set_slack_status, "sgen_id").c_str())
        .def("set_hvdc_ac_emulation_frozen", &LSGrid::set_hvdc_ac_emulation_frozen,
             py::arg("frozen"),
             "Flag the angle-droop (AC emulation) hvdc lines an outer loop froze at their active "
             "power limit (OpenLoadFlow's AcHvdcAcEmulationLimits; `bake_outer_loops` turns them into "
             "a fixed set-point at that limit and keeps their droop parameters; "
             "`HvdcLineInfo.ac_emulation_frozen`). Never read by a powerflow: the physical checks "
             "(`get_physical_violations`, the batch algorithms' `compute_physical_violations`) "
             "report such a line whose droop would ask for less than that limit "
             "(HVDC_AC_EMULATION_RELEASE). `init_from_pypowsybl(hvdc_ac_emulation_frozen=...)` "
             "fills it from what `bake_outer_loops(..., return_details=True)` froze.")
        .def("set_hvdc_can_be_pv", &LSGrid::set_hvdc_can_be_pv,
             py::arg("side_1"), py::arg("side_2"),
             "The generators' set_gen_can_be_pv, for the VSC converter stations of the hvdc lines: one "
             "bool per line for its side 1 station, one for its side 2 (`ConverterStationInfo.can_be_pv`, "
             "False by default), never enforced and never read by a powerflow. The physical checks "
             "report a flagged fixed-Q station whose bus would make an outer loop switch it back to "
             "voltage control (LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q on the HVDC line, `side` the "
             "station's end). `init_from_pypowsybl(can_be_pv=...)` fills it from what `bake_outer_loops` froze.")
        .def("set_svc_can_be_pv", &LSGrid::set_svc_can_be_pv,
             py::arg("can_be_pv"),
             "The generators' set_gen_can_be_pv, for the SVCs: flag the SVCs an outer loop froze "
             "at a reactive limit, one bool per SVC (`SvcInfo.can_be_pv`, False by default), never "
             "enforced and never read by a powerflow.\n\n"
             "lightsim2grid cannot tell such an SVC -- a fixed-Q one after `bake_outer_loops` -- "
             "from one that was fixed-Q to begin with: the caller says so "
             "(`init_from_pypowsybl(can_be_pv=...)` passes the SVCs `bake_outer_loops` froze at "
             "a limit). What it is for: the physical checks report a flagged fixed-Q SVC whose "
             "regulated voltage would make an outer loop switch it back to voltage control "
             "(LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q on the SVC).")
        .def("set_svc_standby",
             [](LSGrid & self, const std::vector<bool> & standby, const RealVect & low_vm_pu,
                const RealVect & high_vm_pu, py::object low_target_vm_pu, py::object high_target_vm_pu){
                 const RealVect none = RealVect::Constant(low_vm_pu.size(), std::numeric_limits<real_type>::quiet_NaN());
                 const RealVect low_t = low_target_vm_pu.is_none() ? none : low_target_vm_pu.cast<RealVect>();
                 const RealVect high_t = high_target_vm_pu.is_none() ? none : high_target_vm_pu.cast<RealVect>();
                 self.set_svc_standby(standby, low_vm_pu, high_vm_pu, low_t, high_t);
             },
             py::arg("standby"), py::arg("low_vm_pu"), py::arg("high_vm_pu"),
             py::arg("low_target_vm_pu") = py::none(), py::arg("high_target_vm_pu") = py::none(),
             "Flag the SVCs that sit idle under their standby automaton: one bool per SVC "
             "(`SvcInfo.standby`, False by default), with that automaton's low / high voltage "
             "thresholds in pu of the nominal voltage of the SVC's own bus (ignored where not "
             "flagged; a flagged SVC needs finite thresholds with low < high), and optionally the "
             "set-points it switches on at below / above them (NaN, or None for all, where unknown).\n\n"
             "lightsim2grid cannot tell such an SVC -- a fixed-Q one after `bake_outer_loops`, or "
             "an idle voltage monitor of `init_from_pypowsybl(olf_rules=...)` -- from one that "
             "never regulates: the caller says so. What it is for: the physical checks "
             "(`get_physical_violations`, the batch algorithms' `compute_physical_violations`) "
             "report a flagged non-regulating SVC whose regulated voltage is outside those "
             "thresholds (LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY), and an idle one "
             "with both set-points is switched on by the `VoltageMonitoring` outer loop of the "
             "NROuter_* algorithms.")
        .def("set_reactive_dispatch_olf", &LSGrid::set_reactive_dispatch_olf, py::arg("val"),
             "Split the reactive power of a bus held by several units as OpenLoadFlow does "
             "(Q_EQUAL_PROPORTION): by their reactive keys when every one has one, else by their "
             "widest reactive range (`set_gen_reactive_range_max`) when every one is plausible, "
             "else equally; a unit pushed past a limit stays there and the excess is shared again, "
             "and nothing is shared below 1e-5 pu. Results only, off by default "
             "(`init_from_pypowsybl(olf_rules=...)` turns it on); copied with the grid and "
             "serialized.")
        .def("get_reactive_dispatch_olf", &LSGrid::get_reactive_dispatch_olf)
        .def("set_gen_reactive_range_max", &LSGrid::set_gen_reactive_range_max, py::arg("range_mvar"),
             "The widest reactive range of each generator, MVar (over its whole capability curve), "
             "what `set_reactive_dispatch_olf` shares by; NaN for its range at its target P. Copied "
             "with the grid and serialized.")
        // a copy, as the two getters below: read rarely, and a view would keep neither the grid
        // nor the buffer a later set_* reallocates alive
        .def("get_gen_reactive_range_max", [](const LSGrid & self) { return RealVect(self.get_gen_reactive_range_max()); })
        .def("set_station_reactive_range_max", &LSGrid::set_station_reactive_range_max,
             py::arg("range1_mvar"), py::arg("range2_mvar"),
             "The same as `set_gen_reactive_range_max` for the converter stations, one value per hvdc "
             "line on each side (NaN for the range at its active power). Copied with the grid and serialized.")
        .def("get_station_reactive_range_max",
             [](const LSGrid & self, int side) { return RealVect(self.get_station_reactive_range_max(side)); },
             py::arg("side"))
        .def("set_gen_raw_target_q", &LSGrid::set_gen_raw_target_q, py::arg("q_mvar"),
             "OpenLoadFlow's forceTargetQInReactiveLimits on a moved target: each generator's target Q "
             "(MVar) before it was clamped into its limits at its target P (NaN: none). A non-regulating "
             "generator whose target P an outer loop moved injects it clamped into its limits at the new "
             "P. Copied with the grid and serialized.")
        .def("get_gen_raw_target_q", [](const LSGrid & self) { return RealVect(self.get_gen_raw_target_q()); })
        .def("set_gen_capability_curves", &LSGrid::set_gen_capability_curves,
             py::arg("gen_id"), py::arg("p_mw"), py::arg("min_q_mvar"), py::arg("max_q_mvar"),
             "The reactive capability curve of some generators, one point per entry (generator id, "
             "P in MW, min and max Q in MVar), read where a generator's limits must follow a target "
             "P an outer loop moved (the ReactiveLimits loop, the results), as OpenLoadFlow reads "
             "them: interpolated, extrapolated past the ends, crossed limits being their mean. "
             "Copied with the grid and serialized.")
        .def("get_gen_capability_curves", [](const LSGrid & self) -> py::tuple {
                 std::vector<int> gen_id;
                 std::vector<real_type> p_mw, min_q, max_q;
                 const auto & curves = self.get_gen_capability_curves();
                 for(std::size_t g = 0; g < curves.size(); ++g){
                     for(const auto & point : curves[g]){
                         gen_id.push_back(static_cast<int>(g));
                         p_mw.push_back(point[0]);
                         min_q.push_back(point[1]);
                         max_q.push_back(point[2]);
                     }
                 }
                 return py::make_tuple(py::array(py::cast(gen_id)), py::array(py::cast(p_mw)),
                                       py::array(py::cast(min_q)), py::array(py::cast(max_q)));
             },
             "The capability curves set by :func:`set_gen_capability_curves`, as four arrays (generator "
             "id, P in MW, min and max Q in MVar), sorted by generator then by P. Empty arrays: none.")
        .def("gen_limits_at", [](const LSGrid & self, int gen_id, real_type p_mw) -> py::tuple {
                 real_type lo, hi;
                 if(!self.gen_limits_at(gen_id, p_mw, lo, hi)) return py::make_tuple(py::none(), py::none());
                 return py::make_tuple(lo, hi);
             }, py::arg("gen_id"), py::arg("p_mw"),
             "A generator's reactive limits (MVar) at `p_mw` from its capability curve, "
             "(None, None) without one.")
        .def("set_svc_b0", &LSGrid::set_svc_b0, py::arg("b0_pu"),
             "The standby automaton's fixed susceptance of each SVC, pu (sn_mva base, at the "
             "nominal voltage of the SVC's own bus; 0 for none): a shunt at the SVC's bus, in "
             "standby or not, whose reactive output is part of the SVC's (as OpenLoadFlow).")
        .def("set_storage_p_limits", &LSGrid::set_storage_p_limits,
             py::arg("p_min_mw"), py::arg("p_max_mw"),
             "Active power limits (MW) of the storage units, OPTIONAL and never enforced -- "
             "same shape and same purpose as `set_gen_p_limits`, because a storage unit takes "
             "a share of the distributed slack under the same rule (`set_storage_can_join_slack`). "
             "One entry per unit, NaN where a unit has none, two empty vectors to drop them "
             "again (`StorageInfo.min_p_mw` / `max_p_mw` then read NaN).\n\n"
             "/!\\ The limits are in the GENERATOR convention (`min_p <= max_p`, what the unit "
             "can INJECT), like `StorageInfo.min_q_mvar` / `max_q_mvar` and like an IIDM "
             "battery's own `min_p` / `max_p` -- and so the opposite of `target_p_mw` / "
             "`res_p_mw`, which are in the load convention. A violation is reported the same "
             "way round (LOW_P / HIGH_P on the STORAGE).")
        .def("set_gen_names", &LSGrid::set_gen_names, DocLSGrid::set_gen_names.c_str())
        .def("set_load_names", &LSGrid::set_load_names, DocLSGrid::set_load_names.c_str())
        .def("set_storage_names", &LSGrid::set_storage_names, DocLSGrid::set_storage_names.c_str())
        .def("set_sgen_names", &LSGrid::set_sgen_names, DocLSGrid::set_sgen_names.c_str())
        .def("set_shunt_names", &LSGrid::set_shunt_names, DocLSGrid::set_shunt_names.c_str())
        .def("set_substation_names", &LSGrid::set_substation_names, DocLSGrid::set_substation_names.c_str())
        .def("get_substation_names", &LSGrid::get_substation_names, DocLSGrid::get_substation_names.c_str())

        // deprecated no-ops since 1.0.0: a bus is in the solved system iff an active element
        // sits on it, so there is no separate switch left for these to flip. Kept so that
        // existing loaders (pandapower / powermodels) and backends keep importing.
        .def("deactivate_bus", &LSGrid::deactivate_bus_python, DocLSGrid::deactivate_bus.c_str())
        .def("reactivate_bus", &LSGrid::reactivate_bus_python, DocLSGrid::reactivate_bus.c_str())

        .def("deactivate_powerline", &LSGrid::deactivate_powerline, DocLSGrid::deactivate_powerline.c_str())
        .def("reactivate_powerline", &LSGrid::reactivate_powerline, DocLSGrid::reactivate_powerline.c_str())
        .def("deactivate_powerline_side1", &LSGrid::deactivate_powerline_side1, DocLSGrid::deactivate_powerline_side1.c_str())
        .def("deactivate_powerline_side2", &LSGrid::deactivate_powerline_side2, DocLSGrid::deactivate_powerline_side2.c_str())
        .def("reactivate_powerline_side1", &LSGrid::reactivate_powerline_side1, DocLSGrid::reactivate_powerline_side1.c_str())
        .def("reactivate_powerline_side2", &LSGrid::reactivate_powerline_side2, DocLSGrid::reactivate_powerline_side2.c_str())
        .def("change_bus1_powerline", &LSGrid::change_bus1_powerline_python, DocLSGrid::change_bus1_powerline.c_str())
        .def("change_bus2_powerline", &LSGrid::change_bus2_powerline_python, DocLSGrid::change_bus2_powerline.c_str())
        .def("get_bus1_powerline", &LSGrid::get_bus1_powerline, DocLSGrid::get_bus1_powerline.c_str())
        .def("get_bus2_powerline", &LSGrid::get_bus2_powerline, DocLSGrid::get_bus2_powerline.c_str())

        .def("deactivate_trafo", &LSGrid::deactivate_trafo, DocLSGrid::deactivate_trafo.c_str())
        .def("reactivate_trafo", &LSGrid::reactivate_trafo, DocLSGrid::reactivate_trafo.c_str())
        .def("deactivate_trafo_side1", &LSGrid::deactivate_trafo_side1, DocLSGrid::deactivate_trafo_side1.c_str())
        .def("deactivate_trafo_side2", &LSGrid::deactivate_trafo_side2, DocLSGrid::deactivate_trafo_side2.c_str())
        .def("reactivate_trafo_side1", &LSGrid::reactivate_trafo_side1, DocLSGrid::reactivate_trafo_side1.c_str())
        .def("reactivate_trafo_side2", &LSGrid::reactivate_trafo_side2, DocLSGrid::reactivate_trafo_side2.c_str())
        .def("change_bus1_trafo", &LSGrid::change_bus1_trafo_python, DocLSGrid::change_bus1_trafo.c_str())
        .def("change_bus2_trafo", &LSGrid::change_bus2_trafo_python, DocLSGrid::change_bus2_trafo.c_str())
        .def("get_bus1_trafo", &LSGrid::get_bus1_trafo, DocLSGrid::get_bus1_trafo.c_str())
        .def("get_bus2_trafo", &LSGrid::get_bus2_trafo, DocLSGrid::get_bus2_trafo.c_str())
        .def("change_ratio_trafo", &LSGrid::change_ratio_trafo, DocLSGrid::change_ratio_trafo.c_str())
        .def("change_shift_trafo", &LSGrid::change_shift_trafo, DocLSGrid::change_shift_trafo.c_str())
        .def("change_shift_trafo_deg", &LSGrid::change_shift_trafo_deg, DocLSGrid::change_shift_trafo_deg.c_str())
        .def("set_trafo_shift_dependent_rx", &LSGrid::set_trafo_shift_dependent_rx,
            py::arg("enable"), py::arg("alpha_rad"), py::arg("rx_corr_pct"),
            DocLSGrid::set_trafo_shift_dependent_rx.c_str())
        .def("set_trafo_ratio_tap_changer", &LSGrid::set_trafo_ratio_tap_changer,
             py::arg("trafo_id"), py::arg("low_tap"), py::arg("position"), py::arg("rho"),
             py::arg("r_pct"), py::arg("x_pct"), py::arg("g_pct"), py::arg("b_pct"),
             "The ratio tap changer of a transformer: one step per position from `low_tap` (its rho and "
             "the corrections, in %, of the transformer's r, x, g, b) and its current position. The pi "
             "model is then taken at the taps, as OpenLoadFlow takes it: the neutral r, x, g, b times "
             "(1 + step % / 100) of each changer, the neutral ratio times their rho, the shift the phase "
             "changer's alpha. The neutral values are the r, x, h given to init_trafo and the ratio the "
             "transformer has when this is called divided by its changers' rho: that ratio is taken to "
             "be at the taps already, this changer's included when it is its first of that kind (as "
             "pypowsybl's rho).")
        .def("set_trafo_phase_tap_changer", &LSGrid::set_trafo_phase_tap_changer,
             py::arg("trafo_id"), py::arg("low_tap"), py::arg("position"), py::arg("rho"), py::arg("alpha_deg"),
             py::arg("r_pct"), py::arg("x_pct"), py::arg("g_pct"), py::arg("b_pct"),
             "The same for its phase tap changer, `alpha_deg` the shift of each step in degree.")
        .def("set_trafo_ratio_tap_regulation", &LSGrid::set_trafo_ratio_tap_regulation,
             py::arg("trafo_id"), py::arg("regulating"), py::arg("target_vm_pu"), py::arg("deadband_pu"),
             py::arg("type"), py::arg("el_id") = -1,
             "What the ratio tap changer regulates: the voltage of the element `(type, el_id)` (TerminalKind, "
             "see set_gen_regulated_element), target and deadband in pu of its nominal voltage. Usually a side "
             "of the transformer itself, (TRAFO_SIDE_1 or TRAFO_SIDE_2, trafo_id): ITSELF, which does not say "
             "which, is refused. NONE for a changer that does not regulate. Read by the "
             "TransformerVoltageControl outer loop.")
        .def("set_trafo_ratio_tap_regulation", [](LSGrid &, int, bool, real_type, real_type, int){
                refuse_regulated_bus("set_trafo_ratio_tap_regulation with a regulated bus",
                                     "set_trafo_ratio_tap_regulation(trafo_id, regulating, target_vm_pu, deadband_pu, type, el_id)"); },
             py::arg("trafo_id"), py::arg("regulating"), py::arg("target_vm_pu"), py::arg("deadband_pu"),
             py::arg("regulated_bus"), "Refused: a bus is not regulated any more.")
        .def("set_trafo_phase_tap_regulation", &LSGrid::set_trafo_phase_tap_regulation,
             py::arg("trafo_id"), py::arg("mode"), py::arg("regulating"), py::arg("target"), py::arg("deadband"),
             py::arg("regulated_side"),
             "What the phase tap changer regulates: RegulationMode FIXED, ACTIVE_POWER (MW) or "
             "CURRENT_LIMITER (A), through `regulated_side` (1 or 2) of the transformer. Read by the "
             "PhaseControl outer loop.")
        .def("change_trafo_ratio_tap", &LSGrid::change_trafo_ratio_tap, py::arg("trafo_id"), py::arg("position"),
             "Move the ratio tap changer of a transformer: its pi model, ratio included, follows.")
        .def("change_trafo_phase_tap", &LSGrid::change_trafo_phase_tap, py::arg("trafo_id"), py::arg("position"),
             "Move its phase tap changer: its pi model, shift included, follows.")
        .def("closest_trafo_ratio_tap", &LSGrid::closest_trafo_ratio_tap, py::arg("trafo_id"), py::arg("ratio"),
             "The position of its ratio tap changer whose ratio is the closest to `ratio` (OpenLoadFlow's "
             "rounding: the current position unless another is strictly closer).")
        .def("closest_trafo_phase_tap", &LSGrid::closest_trafo_phase_tap, py::arg("trafo_id"), py::arg("shift_rad"),
             "The same for its phase tap changer and a shift in rad.")
        .def("deactivate_load", &LSGrid::deactivate_load, DocLSGrid::deactivate_load.c_str())
        .def("reactivate_load", &LSGrid::reactivate_load, DocLSGrid::reactivate_load.c_str())
        .def("change_bus_load", &LSGrid::change_bus_load_python, DocLSGrid::change_bus_load.c_str())
        .def("get_bus_load", &LSGrid::get_bus_load, DocLSGrid::get_bus_load.c_str())
        .def("change_p_load", &LSGrid::change_p_load, DocLSGrid::change_p_load.c_str())
        .def("change_p_load_keep_slack", &LSGrid::change_p_load_keep_slack, DocLSGrid::change_p_load_keep_slack.c_str())
        .def("change_q_load", &LSGrid::change_q_load, DocLSGrid::change_q_load.c_str())

        .def("deactivate_gen", &LSGrid::deactivate_gen, DocLSGrid::deactivate_gen.c_str())
        .def("reactivate_gen", &LSGrid::reactivate_gen, DocLSGrid::reactivate_gen.c_str())
        .def("change_bus_gen", &LSGrid::change_bus_gen_python, DocLSGrid::change_bus_gen.c_str())
        .def("get_bus_gen", &LSGrid::get_bus_gen, DocLSGrid::get_bus_gen.c_str())
        .def("change_p_gen", &LSGrid::change_p_gen, DocLSGrid::change_p_gen.c_str())
        .def("change_p_gen_keep_slack", &LSGrid::change_p_gen_keep_slack, DocLSGrid::change_p_gen_keep_slack.c_str())
        .def("change_q_gen", &LSGrid::change_q_gen, py::arg("gen_id"), py::arg("new_q_mvar"),
             "The reactive set-point (MVar) of a generator, injected when it does not regulate.")
        .def("change_v_gen", &LSGrid::change_v_gen, DocLSGrid::change_v_gen.c_str())
        .def("set_gen_regulated_element", &LSGrid::set_gen_regulated_element,
             py::arg("gen_id"), py::arg("type"), py::arg("el_id") = -1,
             py::arg("target_vm_pu") = std::numeric_limits<real_type>::quiet_NaN(),
             DocLSGrid::set_gen_regulated_element.c_str())
        .def("set_svc_regulated_element", &LSGrid::set_svc_regulated_element,
             py::arg("svc_id"), py::arg("type"), py::arg("el_id") = -1,
             py::arg("target_vm_pu") = std::numeric_limits<real_type>::quiet_NaN(),
             DocLSGrid::set_svc_regulated_element.c_str())
        .def("set_storage_regulated_element", &LSGrid::set_storage_regulated_element,
             py::arg("storage_id"), py::arg("type"), py::arg("el_id") = -1,
             py::arg("target_vm_pu") = std::numeric_limits<real_type>::quiet_NaN(),
             DocLSGrid::set_storage_regulated_element.c_str())
        .def("set_hvdc_station_regulated_element", &LSGrid::set_hvdc_station_regulated_element,
             py::arg("hvdc_id"), py::arg("side"), py::arg("type"), py::arg("el_id") = -1,
             py::arg("target_vm_pu") = std::numeric_limits<real_type>::quiet_NaN(),
             DocLSGrid::set_hvdc_station_regulated_element.c_str())
        .def("init_busbar_sections", &LSGrid::init_busbar_sections,
             py::arg("sub_id"), py::arg("bus_id"), py::arg("names"), DocLSGrid::init_busbar_sections.c_str())
        // a bus is not regulated any more: refused, by name
        .def("set_gen_regulated_bus", [](LSGrid &, int, int){
                refuse_regulated_bus("set_gen_regulated_bus", "set_gen_regulated_element(gen_id, type, el_id)"); },
             py::arg("gen_id"), py::arg("bus_id"), DocLSGrid::set_gen_regulated_bus.c_str())
        .def("set_svc_regulated_bus", [](LSGrid &, int, int){
                refuse_regulated_bus("set_svc_regulated_bus", "set_svc_regulated_element(svc_id, type, el_id)"); },
             py::arg("svc_id"), py::arg("bus_id"), DocLSGrid::set_svc_regulated_bus.c_str())
        .def("set_gen_reactive_key", &LSGrid::set_gen_reactive_key, DocLSGrid::set_gen_reactive_key.c_str())

        // the remaining non-structural setters: values only `init_*` used to take, which a
        // kept grid can now be updated with in place (and warm-started) instead of rebuilt
        .def("set_gen_voltage_regulator_on", &LSGrid::set_gen_voltage_regulator_on,
             py::arg("gen_id"), py::arg("on"),
             "Switch the voltage regulation of a generator on or off (``voltage_regulator_on`` of "
             "``init_generators_full``). Off, it injects its reactive setpoint (``change_q_gen``).")
        .def("set_gen_q_limits", &LSGrid::set_gen_q_limits,
             py::arg("gen_id"), py::arg("min_q_mvar"), py::arg("max_q_mvar"),
             "The reactive limits of a generator, MVAr. Raises if ``min_q_mvar > max_q_mvar``.")
        .def("set_storage_voltage_regulator_on", &LSGrid::set_storage_voltage_regulator_on,
             py::arg("storage_id"), py::arg("on"),
             "Switch the voltage regulation of a storage unit on or off "
             "(``voltage_regulator_on`` of ``init_storages_full``). Switching it on raises if the "
             "unit has no finite reactive range or voltage target (a unit built with "
             "``init_storages``): set them first with ``set_storage_q_limits`` and ``change_v_storage``.")
        .def("set_storage_q_limits", &LSGrid::set_storage_q_limits,
             py::arg("storage_id"), py::arg("min_q_mvar"), py::arg("max_q_mvar"),
             "The reactive limits of a storage unit, MVAr, generator convention. Raises if "
             "``min_q_mvar > max_q_mvar``.")
        .def("change_v_svc", &LSGrid::change_v_svc, py::arg("svc_id"), py::arg("new_v_pu"),
             "The voltage setpoint of an SVC, pu, read in VOLTAGE mode.")
        .def("change_q_svc", &LSGrid::change_q_svc, py::arg("svc_id"), py::arg("new_q_mvar"),
             "The reactive setpoint of an SVC, MVAr, injected in REACTIVE_POWER mode.")
        .def("set_svc_regulation_mode", &LSGrid::set_svc_regulation_mode, py::arg("svc_id"), py::arg("mode"),
             "The regulation mode of an SVC: 0 OFF, 1 VOLTAGE, 2 REACTIVE_POWER (as ``init_svcs``).")
        .def("set_svc_slope", &LSGrid::set_svc_slope, py::arg("svc_id"), py::arg("slope_pu"),
             "The voltage / reactive slope of an SVC (0: none), same unit as ``init_svcs``.")
        .def("set_svc_b_limits", &LSGrid::set_svc_b_limits, py::arg("svc_id"), py::arg("b_min"), py::arg("b_max"),
             "The susceptance range of an SVC, same unit as ``init_svcs``. Raises if ``b_min > b_max``.")
        .def("set_hvdc_station_voltage_regulator_on", &LSGrid::set_hvdc_station_voltage_regulator_on,
             py::arg("hvdc_id"), py::arg("side"), py::arg("on"),
             "Switch the voltage regulation of the converter station of ``side`` (1 or 2) of an hvdc "
             "line on or off. An LCC station cannot regulate.")
        .def("set_hvdc_station_q_limits", &LSGrid::set_hvdc_station_q_limits,
             py::arg("hvdc_id"), py::arg("side"), py::arg("min_q_mvar"), py::arg("max_q_mvar"),
             "The reactive limits, MVAr, of the converter station of ``side`` (1 or 2) of an hvdc line.")
        .def("change_hvdc_station_q", &LSGrid::change_hvdc_station_q,
             py::arg("hvdc_id"), py::arg("side"), py::arg("new_q_mvar"),
             "The reactive setpoint, MVAr (generator convention), of the VSC station of ``side`` "
             "(1 or 2), injected when it does not regulate. Raises for an LCC station.")
        .def("set_hvdc_loss_factors", &LSGrid::set_hvdc_loss_factors,
             py::arg("hvdc_id"), py::arg("loss_factor_1"), py::arg("loss_factor_2"),
             "The loss factors (fractions in [0, 1)) of the two converter stations of an hvdc line. "
             "The station active powers are derived again from the line's setpoint.")
        .def("set_hvdc_power_factors", &LSGrid::set_hvdc_power_factors,
             py::arg("hvdc_id"), py::arg("power_factor_1"), py::arg("power_factor_2"),
             "The power factors (in (0, 1]) of the two converter stations of an hvdc line, read "
             "for an LCC station.")
        .def("set_hvdc_active_power_setpoint", &LSGrid::set_hvdc_active_power_setpoint,
             py::arg("hvdc_id"), py::arg("converters_mode"), py::arg("p_setpoint_mw"),
             "The active power setpoint of an hvdc line as the IIDM model gives it, and as "
             "``init_hvdc_lines`` takes it: ``p_setpoint_mw`` (>= 0) drawn at the rectifier, "
             "``converters_mode`` 0 (side 1 rectifier) or 1 (side 2 rectifier). The setpoint is "
             "kept exactly, 0 included, unlike ``change_p_dcline`` which derives it back from a "
             "side-1 injection.")
        .def("set_hvdc_dc_line_parameters", &LSGrid::set_hvdc_dc_line_parameters,
             py::arg("hvdc_id"), py::arg("r_ohm"), py::arg("nominal_v_kv"),
             "The dc line resistance (ohm) and dc nominal voltage (kV, 0: no resistive loss) of an "
             "hvdc line.")
        .def("set_hvdc_droop_enabled", &LSGrid::set_hvdc_droop_enabled, py::arg("hvdc_id"), py::arg("enabled"),
             "Enable or disable the angle-droop (AC emulation) of an hvdc line. Enabling it needs two "
             "VSC stations, no legacy ``loss_percent`` / ``loss_mw`` and, on a connected line, both "
             "stations connected. The droop regime goes back to linear, and the next Newton solve "
             "rebuilds its Jacobian pattern (the outer loops' resumed state is kept).")
        .def("set_hvdc_droop_parameters", &LSGrid::set_hvdc_droop_parameters,
             py::arg("hvdc_id"), py::arg("p0_mw"), py::arg("k_mw_per_deg"),
             "The droop law ``p = p0 + k * (theta1 - theta2)`` of an hvdc line: ``p0`` in MW, ``k`` "
             "in MW per degree (as ``init_hvdc_lines``).")
        .def("set_hvdc_droop_pmax", &LSGrid::set_hvdc_droop_pmax,
             py::arg("hvdc_id"), py::arg("pmax_1to2_mw"), py::arg("pmax_2to1_mw"),
             "The active power limits, MW, of the angle-droop of an hvdc line, one per direction. "
             "Clears the line's ``ac_emulation_frozen`` flag when the limit of the direction it is "
             "frozen in moves.")
        .def("update_one_powerline_parameters", &LSGrid::update_one_powerline_parameters,
             py::arg("line_id"), py::arg("r"), py::arg("x"), py::arg("h1"), py::arg("h2"),
             "``update_powerlines_parameters`` for one powerline (pu).")
        .def("update_one_trafo_parameters_full", &LSGrid::update_one_trafo_parameters_full,
             py::arg("trafo_id"), py::arg("r"), py::arg("x"), py::arg("h1"), py::arg("h2"),
             "``update_trafos_parameters_full`` for one transformer (pu; side 1: the high voltage one).")
        .def("deactivate_svc", &LSGrid::deactivate_svc, DocLSGrid::deactivate_svc.c_str())
        .def("reactivate_svc", &LSGrid::reactivate_svc, DocLSGrid::reactivate_svc.c_str())
        .def("change_bus_svc", &LSGrid::change_bus_svc_python, DocLSGrid::change_bus_svc.c_str())
        .def("get_bus_svc", &LSGrid::get_bus_svc, DocLSGrid::get_bus_svc.c_str())
        .def("set_svc_names", &LSGrid::set_svc_names, DocLSGrid::set_svc_names.c_str())

        .def("deactivate_shunt", &LSGrid::deactivate_shunt, DocLSGrid::deactivate_shunt.c_str())
        .def("reactivate_shunt", &LSGrid::reactivate_shunt, DocLSGrid::reactivate_shunt.c_str())
        .def("change_bus_shunt", &LSGrid::change_bus_shunt_python, DocLSGrid::change_bus_shunt.c_str())
        .def("get_bus_shunt", &LSGrid::get_bus_shunt, DocLSGrid::get_bus_shunt.c_str())
        .def("change_p_shunt", &LSGrid::change_p_shunt, DocLSGrid::change_p_shunt.c_str())
        .def("change_q_shunt", &LSGrid::change_q_shunt, DocLSGrid::change_q_shunt.c_str())
        .def("set_shunt_sections", &LSGrid::set_shunt_sections,
             py::arg("shunt_id"), py::arg("section_count"), py::arg("p_mw"), py::arg("q_mvar"),
             py::arg("min_section_count") = 0,
             "The sections of a shunt: for k = 1 .. max, the p (MW) and q (MVar) at 1 pu with k sections on "
             "(cumulative, as IIDM's non-linear model; the same convention as init_shunt), and the number on "
             "now. Its p and q become those of that count. `min_section_count` is the fewest sections the "
             "ShuntVoltageControl outer loop may leave on (default 0; 1 mirrors OpenLoadFlow's "
             "allowNonLinearShuntZeroSection=false).")
        .def("set_shunt_section_regulation", &LSGrid::set_shunt_section_regulation,
             py::arg("shunt_id"), py::arg("regulating"), py::arg("target_vm_pu"), py::arg("deadband_pu"),
             py::arg("type"), py::arg("el_id") = -1,
             "The voltage its sections regulate: that of the element `(type, el_id)` (TerminalKind, see "
             "set_gen_regulated_element), target and deadband in pu of its nominal voltage. NONE for a shunt "
             "that does not regulate. Read by the ShuntVoltageControl outer loop.")
        .def("set_shunt_section_regulation", [](LSGrid &, int, bool, real_type, real_type, int){
                refuse_regulated_bus("set_shunt_section_regulation with a regulated bus",
                                     "set_shunt_section_regulation(shunt_id, regulating, target_vm_pu, deadband_pu, type, el_id)"); },
             py::arg("shunt_id"), py::arg("regulating"), py::arg("target_vm_pu"), py::arg("deadband_pu"),
             py::arg("regulated_bus"), "Refused: a bus is not regulated any more.")
        .def("change_shunt_section_count", &LSGrid::change_shunt_section_count,
             py::arg("shunt_id"), py::arg("section_count"),
             "Switch that many sections of a shunt on: its p and q follow. A shunt without sections "
             "(LSGrid.set_shunt_sections) raises.")

        .def("deactivate_sgen", &LSGrid::deactivate_sgen, DocLSGrid::deactivate_sgen.c_str())
        .def("reactivate_sgen", &LSGrid::reactivate_sgen, DocLSGrid::reactivate_sgen.c_str())
        .def("change_bus_sgen", &LSGrid::change_bus_sgen_python, DocLSGrid::change_bus_sgen.c_str())
        .def("get_bus_sgen", &LSGrid::get_bus_sgen, DocLSGrid::get_bus_sgen.c_str())
        .def("set_sgen_limits", &LSGrid::set_sgen_limits,
             py::arg("sgen_id"), py::arg("min_p_mw"), py::arg("max_p_mw"), py::arg("min_q_mvar"), py::arg("max_q_mvar"),
             "The active and reactive limits (MW, MVar) of a static generator, what init_sgens took. "
             "Nothing a powerflow reads.")
        .def("change_p_sgen", &LSGrid::change_p_sgen, DocLSGrid::change_p_sgen.c_str())
        .def("change_p_sgen_keep_slack", &LSGrid::change_p_sgen_keep_slack, DocLSGrid::change_p_sgen_keep_slack.c_str())
        .def("change_q_sgen", &LSGrid::change_q_sgen, DocLSGrid::change_q_sgen.c_str())

        .def("deactivate_storage", &LSGrid::deactivate_storage, DocLSGrid::deactivate_storage.c_str())
        .def("reactivate_storage", &LSGrid::reactivate_storage, DocLSGrid::reactivate_storage.c_str())
        .def("change_bus_storage", &LSGrid::change_bus_storage_python, DocLSGrid::change_bus_storage.c_str())
        .def("get_bus_storage", &LSGrid::get_bus_storage, DocLSGrid::get_bus_storage.c_str())
        .def("change_p_storage", &LSGrid::change_p_storage, DocLSGrid::change_p_storage.c_str())
        .def("change_q_storage", &LSGrid::change_q_storage, DocLSGrid::change_q_storage.c_str())
        .def("change_v_storage", &LSGrid::change_v_storage, DocLSGrid::change_v_storage.c_str())

        .def("deactivate_dcline", &LSGrid::deactivate_dcline, DocLSGrid::deactivate_dcline.c_str())
        .def("deactivate_dcline_side1", &LSGrid::deactivate_dcline_side1, DocLSGrid::deactivate_dcline_side1.c_str())
        .def("deactivate_dcline_side2", &LSGrid::deactivate_dcline_side2, DocLSGrid::deactivate_dcline_side2.c_str())
        .def("reactivate_dcline", &LSGrid::reactivate_dcline, DocLSGrid::reactivate_dcline.c_str())
        .def("reactivate_dcline_side1", &LSGrid::reactivate_dcline_side1, py::arg("dcline_id"),
             "Reconnect the converter station of side 1 of an hvdc line (see deactivate_dcline_side1); "
             "the angle droop its disconnection disabled stays off.")
        .def("reactivate_dcline_side2", &LSGrid::reactivate_dcline_side2, py::arg("dcline_id"),
             "The same for side 2.")
        .def("change_p_dcline", &LSGrid::change_p_dcline, DocLSGrid::change_p_dcline.c_str())
        .def("change_v1_dcline", &LSGrid::change_v1_dcline, DocLSGrid::change_v1_dcline.c_str())
        .def("change_v2_dcline", &LSGrid::change_v2_dcline, DocLSGrid::change_v2_dcline.c_str())
        .def("change_bus1_dcline", &LSGrid::change_bus1_dcline_python, DocLSGrid::change_bus1_dcline.c_str())
        .def("change_bus2_dcline", &LSGrid::change_bus2_dcline_python, DocLSGrid::change_bus2_dcline.c_str())
        .def("get_bus1_dcline", &LSGrid::get_bus1_dcline, DocLSGrid::get_bus1_dcline.c_str())
        .def("get_bus2_dcline", &LSGrid::get_bus2_dcline, DocLSGrid::get_bus2_dcline.c_str())
        .def("set_status_droop_hvdc", &LSGrid::set_status_droop_hvdc, DocLSGrid::set_status_droop_hvdc.c_str())
        .def("get_status_droop_hvdc", &LSGrid::get_status_droop_hvdc, DocLSGrid::get_status_droop_hvdc.c_str())
        .def("get_status_droop_hvdc_vect", &LSGrid::get_status_droop_hvdc_vect, DocLSGrid::get_status_droop_hvdc_vect.c_str(), py::return_value_policy::reference_internal)

        // get back the results
        .def("get_V", &LSGrid::get_V, DocLSGrid::get_V.c_str())
        .def("get_Va", &LSGrid::get_Va, DocLSGrid::get_Va.c_str())
        .def("get_Vm", &LSGrid::get_Vm, DocLSGrid::get_Vm.c_str())
        // What the solver side holds (its voltages, bus labelling, pv / pq split, slack, Sbus,
        // Ybus) is rebuilt by later powerflows -- a change of topology, a reset, another
        // algorithm -- in new buffers: a view of the old ones would read freed memory, whatever
        // kept the grid alive. Hence a copy, for every getter of this family. Each has an
        // `_internal` twin returning the view, for code that cannot afford the copy: valid until
        // the next rebuild, which nothing checks -- at the caller's risk (docs/security.rst).
        .def("get_V_solver", &LSGrid::get_V_solver, DocLSGrid::get_V_solver.c_str(), py::return_value_policy::copy)
        .def("get_V_solver_internal", &LSGrid::get_V_solver, DocLSGrid::get_V_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_Va_solver", &LSGrid::get_Va_solver, DocLSGrid::get_Va_solver.c_str(), py::return_value_policy::copy)
        .def("get_Va_solver_internal", &LSGrid::get_Va_solver, DocLSGrid::get_Va_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_Vm_solver", &LSGrid::get_Vm_solver, DocLSGrid::get_Vm_solver.c_str(), py::return_value_policy::copy)
        .def("get_Vm_solver_internal", &LSGrid::get_Vm_solver, DocLSGrid::get_Vm_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_J_solver", &LSGrid::get_J_python_solver, DocLSGrid::get_J_python_solver.c_str())
        .def("get_J_solver_internal", [](const py::object & self){
                const AlgorithmSelector & algo = self.cast<const LSGrid &>().get_algo();
                // a plugin's get_J may return a Ref holding a copy of its own, gone with it
                if(!algo.is_builtin_algo()) return sparse_to_scipy(algo.get_J_python());
                return sparse_const_view_to_scipy(algo.get_J(), self);
            }, DocLSGrid::get_J_solver_internal.c_str())

        .def("id_me_to_ac_solver", &LSGrid::id_me_to_ac_solver_numpy, DocLSGrid::id_me_to_ac_solver.c_str())
        .def("id_ac_solver_to_me", &LSGrid::id_ac_solver_to_me_numpy, DocLSGrid::id_ac_solver_to_me.c_str())
        .def("id_me_to_dc_solver", &LSGrid::id_me_to_dc_solver_numpy, DocLSGrid::id_me_to_dc_solver.c_str())
        .def("id_dc_solver_to_me", &LSGrid::id_dc_solver_to_me_numpy, DocLSGrid::id_dc_solver_to_me.c_str())
        .def("total_bus", &LSGrid::total_bus, DocLSGrid::total_bus.c_str())
        .def("nb_connected_bus", &LSGrid::nb_connected_bus, DocLSGrid::nb_connected_bus.c_str())

        .def("get_pv", &LSGrid::get_pv_numpy, DocLSGrid::get_pv.c_str())
        .def("get_pq", &LSGrid::get_pq_numpy, DocLSGrid::get_pq.c_str())
        .def("get_slack_ids", &LSGrid::get_slack_ids_numpy, DocLSGrid::get_slack_ids.c_str())
        .def("get_slack_ids_dc", &LSGrid::get_slack_ids_dc_numpy, DocLSGrid::get_slack_ids_dc.c_str())
        .def("get_slack_weights", &LSGrid::get_slack_weights, DocLSGrid::get_slack_weights.c_str())
        .def("get_gen_slack_shares", &LSGrid::get_gen_slack_shares,
             "Each generator's share of the distributed slack: its weight over the total weight "
             "of every connected participant (storage units included), so that "
             "P = target_p + share * get_active_power_balancing(). 0 for a generator that does not take part. "
             "Read off the current weights, which change_p_gen does not update (see "
             "update_slack_weights).")
        .def("get_pv_solver", &LSGrid::get_pv_solver_numpy, DocLSGrid::get_pv_solver.c_str(), py::return_value_policy::copy)
        .def("get_pv_solver_internal", &LSGrid::get_pv_solver_numpy, DocLSGrid::get_pv_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_pq_solver", &LSGrid::get_pq_solver_numpy, DocLSGrid::get_pq_solver.c_str(), py::return_value_policy::copy)
        .def("get_pq_solver_internal", &LSGrid::get_pq_solver_numpy, DocLSGrid::get_pq_solver_internal.c_str(), py::return_value_policy::reference_internal)
        // per-family variants: the AC and the DC solver each keep their own split
        .def("get_ac_pv_solver", &LSGrid::get_ac_pv_solver_numpy, DocLSGrid::get_ac_pv_solver.c_str(), py::return_value_policy::copy)
        .def("get_ac_pv_solver_internal", &LSGrid::get_ac_pv_solver_numpy, DocLSGrid::get_ac_pv_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_dc_pv_solver", &LSGrid::get_dc_pv_solver_numpy, DocLSGrid::get_dc_pv_solver.c_str(), py::return_value_policy::copy)
        .def("get_dc_pv_solver_internal", &LSGrid::get_dc_pv_solver_numpy, DocLSGrid::get_dc_pv_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_ac_pq_solver", &LSGrid::get_ac_pq_solver_numpy, DocLSGrid::get_ac_pq_solver.c_str(), py::return_value_policy::copy)
        .def("get_ac_pq_solver_internal", &LSGrid::get_ac_pq_solver_numpy, DocLSGrid::get_ac_pq_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_dc_pq_solver", &LSGrid::get_dc_pq_solver_numpy, DocLSGrid::get_dc_pq_solver.c_str(), py::return_value_policy::copy)
        .def("get_dc_pq_solver_internal", &LSGrid::get_dc_pq_solver_numpy, DocLSGrid::get_dc_pq_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_slack_ids_solver", &LSGrid::get_slack_ids_solver_numpy, DocLSGrid::get_slack_ids_solver.c_str(), py::return_value_policy::copy)
        .def("get_slack_ids_solver_internal", &LSGrid::get_slack_ids_solver_numpy, DocLSGrid::get_slack_ids_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_slack_ids_dc_solver", &LSGrid::get_slack_ids_dc_solver_numpy, DocLSGrid::get_slack_ids_dc_solver.c_str(), py::return_value_policy::copy)
        .def("get_slack_ids_dc_solver_internal", &LSGrid::get_slack_ids_dc_solver_numpy, DocLSGrid::get_slack_ids_dc_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_slack_weights_solver", &LSGrid::get_slack_weights_solver, DocLSGrid::get_slack_weights_solver.c_str(), py::return_value_policy::copy)
        .def("get_slack_weights_solver_internal", &LSGrid::get_slack_weights_solver, DocLSGrid::get_slack_weights_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_ac_slack_weights_solver", &LSGrid::get_ac_slack_weights_solver, DocLSGrid::get_ac_slack_weights_solver.c_str(), py::return_value_policy::copy)
        .def("get_ac_slack_weights_solver_internal", &LSGrid::get_ac_slack_weights_solver, DocLSGrid::get_ac_slack_weights_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_dc_slack_weights_solver", &LSGrid::get_dc_slack_weights_solver, DocLSGrid::get_dc_slack_weights_solver.c_str(), py::return_value_policy::copy)
        .def("get_dc_slack_weights_solver_internal", &LSGrid::get_dc_slack_weights_solver, DocLSGrid::get_dc_slack_weights_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_slack_col_solver", &LSGrid::get_slack_col_solver, DocLSGrid::get_slack_col_solver.c_str())
        .def("get_slack_absorbed_solver", &LSGrid::get_slack_absorbed_solver, DocLSGrid::get_slack_absorbed_solver.c_str())
        .def("get_controller_q_solver", &LSGrid::get_controller_q_solver, DocLSGrid::get_controller_q_solver.c_str())
        .def("get_controller_kind_solver", &LSGrid::get_controller_kind_solver, DocLSGrid::get_controller_kind_solver.c_str())
        .def("get_controller_elem_id_solver", &LSGrid::get_controller_elem_id_solver, DocLSGrid::get_controller_elem_id_solver.c_str())
        .def("get_controller_held_solver", &LSGrid::get_controller_held_solver, DocLSGrid::get_controller_held_solver.c_str())
        .def("get_controller_q_col_solver", &LSGrid::get_controller_q_col_solver, DocLSGrid::get_controller_q_col_solver.c_str())

        .def("get_p_buses_solver", &LSGrid::get_p_buses_solver, DocLSGrid::get_p_buses_solver.c_str())
        .def("get_p_rows_solver", &LSGrid::get_p_rows_solver, DocLSGrid::get_p_rows_solver.c_str())
        .def("get_q_buses_solver", &LSGrid::get_q_buses_solver, DocLSGrid::get_q_buses_solver.c_str())
        .def("get_q_rows_solver", &LSGrid::get_q_rows_solver, DocLSGrid::get_q_rows_solver.c_str())
        .def("get_theta_buses_solver", &LSGrid::get_theta_buses_solver, DocLSGrid::get_theta_buses_solver.c_str())
        .def("get_theta_cols_solver", &LSGrid::get_theta_cols_solver, DocLSGrid::get_theta_cols_solver.c_str())
        .def("get_vm_buses_solver", &LSGrid::get_vm_buses_solver, DocLSGrid::get_vm_buses_solver.c_str())
        .def("get_vm_cols_solver", &LSGrid::get_vm_cols_solver, DocLSGrid::get_vm_cols_solver.c_str())
        .def("get_hvdc_droop_data_solver", &LSGrid::get_hvdc_droop_data_solver, DocLSGrid::get_hvdc_droop_data_solver.c_str())

        // reverse-mode differentiation of the last AC powerflow
        .def("dim_J", &LSGrid::dim_J, DocLSGrid::dim_J.c_str())
        .def("get_theta_col_of_bus", &LSGrid::get_theta_col_of_bus, DocLSGrid::get_theta_col_of_bus.c_str())
        .def("get_vm_col_of_bus", &LSGrid::get_vm_col_of_bus, DocLSGrid::get_vm_col_of_bus.c_str())
        .def("get_p_row_of_bus", &LSGrid::get_p_row_of_bus, DocLSGrid::get_p_row_of_bus.c_str())
        .def("get_q_row_of_bus", &LSGrid::get_q_row_of_bus, DocLSGrid::get_q_row_of_bus.c_str())
        .def("solve_JT", &LSGrid::solve_JT, py::arg("xbar"), DocLSGrid::solve_JT.c_str())
        .def("sensitivities_JT", &LSGrid::sensitivities_JT, py::arg("grad_V"),
             py::arg("xbar") = LSGrid::AdjointMat(0, 0), DocLSGrid::sensitivities_JT.c_str())
        .def("gen_v_indirect_grad", &LSGrid::gen_v_indirect_grad, py::arg("lambda_"), DocLSGrid::gen_v_indirect_grad.c_str())
        .def("gen_p_indirect_grad", &LSGrid::gen_p_indirect_grad, py::arg("lambda_"), DocLSGrid::gen_p_indirect_grad.c_str())
        .def("load_p_indirect_grad", &LSGrid::load_p_indirect_grad, py::arg("lambda_"), DocLSGrid::load_p_indirect_grad.c_str())
        .def("sgen_p_indirect_grad", &LSGrid::sgen_p_indirect_grad, py::arg("lambda_"), DocLSGrid::sgen_p_indirect_grad.c_str())
        .def("get_gen_v_target_bus", &LSGrid::get_gen_v_target_bus, DocLSGrid::get_gen_v_target_bus.c_str())
        .def("get_gen_v_share", &LSGrid::get_gen_v_share, DocLSGrid::get_gen_v_share.c_str())
        .def("get_outer_trafo_admittances", &LSGrid::get_outer_trafo_admittances, DocLSGrid::get_outer_trafo_admittances.c_str())

        // the grid-numbered matrices are built by the call: handed over, not copied
        .def("get_Ybus", [](const LSGrid & self){ return sparse_to_scipy(self.get_Ybus()); }, DocLSGrid::get_Ybus.c_str())
        .def("get_dcYbus", [](const LSGrid & self){ return sparse_to_scipy(self.get_dcYbus()); }, DocLSGrid::get_dcYbus.c_str())
        .def("get_Sbus", &LSGrid::get_Sbus, DocLSGrid::get_Sbus.c_str())
        .def("get_dcSbus", &LSGrid::get_dcSbus, DocLSGrid::get_dcSbus.c_str())
        // the matrices the grid holds: copied, then handed over (see the solver getters above);
        // the _internal twins, a read only view of the grid's arrays
        .def("get_Ybus_solver", [](const LSGrid & self){ return sparse_to_scipy(self.get_Ybus_solver()); }, DocLSGrid::get_Ybus_solver.c_str())
        .def("get_Ybus_solver_internal", [](const py::object & self){
                return sparse_const_view_to_scipy(self.cast<const LSGrid &>().get_Ybus_solver(), self);
            }, DocLSGrid::get_Ybus_solver_internal.c_str())
        .def("get_dcYbus_solver", [](const LSGrid & self){ return sparse_to_scipy(self.get_dcYbus_solver()); }, DocLSGrid::get_dcYbus_solver.c_str())
        .def("get_dcYbus_solver_internal", [](const py::object & self){
                return sparse_const_view_to_scipy(self.cast<const LSGrid &>().get_dcYbus_solver(), self);
            }, DocLSGrid::get_dcYbus_solver_internal.c_str())
        .def("get_Sbus_solver", &LSGrid::get_Sbus_solver, DocLSGrid::get_Sbus_solver.c_str(), py::return_value_policy::copy)
        .def("get_Sbus_solver_internal", &LSGrid::get_Sbus_solver, DocLSGrid::get_Sbus_solver_internal.c_str(), py::return_value_policy::reference_internal)
        .def("get_dcSbus_solver", &LSGrid::get_dcSbus_solver, DocLSGrid::get_dcSbus_solver.c_str(), py::return_value_policy::copy)
        .def("get_dcSbus_solver_internal", &LSGrid::get_dcSbus_solver, DocLSGrid::get_dcSbus_solver_internal.c_str(), py::return_value_policy::reference_internal)

        .def("check_solution", &LSGrid::check_solution, DocLSGrid::check_solution.c_str())

        // The results and setpoints of the elements are views of the grid's own buffers, which
        // show its next powerflow: reference_internal makes each array keep the grid alive. The
        // grid keeps these buffers for as long as its elements are not re-initialised (init_*,
        // set_state): a diverged powerflow resets them in place.
        .def("get_loads_res", &LSGrid::get_loads_res, DocLSGrid::get_loads_res.c_str(), py::return_value_policy::reference_internal)
        .def("get_loads_status", &LSGrid::get_loads_status, DocLSGrid::get_loads_status.c_str())
        .def("get_shunts_res", &LSGrid::get_shunts_res, DocLSGrid::get_shunts_res.c_str(), py::return_value_policy::reference_internal)
        .def("get_shunts_status", &LSGrid::get_shunts_status, DocLSGrid::get_shunts_status.c_str())
        .def("get_gen_res", &LSGrid::get_gen_res, DocLSGrid::get_gen_res.c_str(), py::return_value_policy::reference_internal)
        .def("get_gen_status", &LSGrid::get_gen_status, DocLSGrid::get_gen_status.c_str())
        .def("get_line_res1", &LSGrid::get_line_res1, DocLSGrid::get_line_res1.c_str(), py::return_value_policy::reference_internal)
        .def("get_line_res2", &LSGrid::get_line_res2, DocLSGrid::get_line_res2.c_str(), py::return_value_policy::reference_internal)
        .def("get_lines_status", &LSGrid::get_lines_status, DocLSGrid::get_lines_status.c_str())
        .def("get_lines_status_side1", &LSGrid::get_lines_status_side1, DocLSGrid::get_lines_status_side1.c_str())
        .def("get_lines_status_side2", &LSGrid::get_lines_status_side2, DocLSGrid::get_lines_status_side2.c_str())
        .def("get_trafo_res1", &LSGrid::get_trafo_res1, DocLSGrid::get_trafo_res1.c_str(), py::return_value_policy::reference_internal)
        .def("get_trafo_res2", &LSGrid::get_trafo_res2, DocLSGrid::get_trafo_res2.c_str(), py::return_value_policy::reference_internal)
        .def("get_trafo_status", &LSGrid::get_trafo_status, DocLSGrid::get_trafo_status.c_str())
        .def("get_trafo_status_side1", &LSGrid::get_trafo_status_side1, DocLSGrid::get_trafo_status_side1.c_str())
        .def("get_trafo_status_side2", &LSGrid::get_trafo_status_side2, DocLSGrid::get_trafo_status_side2.c_str())
        .def("get_storages_res", &LSGrid::get_storages_res, DocLSGrid::get_storages_res.c_str(), py::return_value_policy::reference_internal)
        .def("get_storages_status", &LSGrid::get_storages_status, DocLSGrid::get_storages_status.c_str())
        .def("get_sgens_res", &LSGrid::get_sgens_res, DocLSGrid::get_sgens_res.c_str(), py::return_value_policy::reference_internal)
        .def("get_sgens_status", &LSGrid::get_sgens_status, DocLSGrid::get_sgens_status.c_str())

        .def("get_gen_theta", &LSGrid::get_gen_theta, DocLSGrid::get_gen_theta.c_str(), py::return_value_policy::reference_internal)
        .def("get_load_theta", &LSGrid::get_load_theta, DocLSGrid::get_load_theta.c_str(), py::return_value_policy::reference_internal)
        .def("get_shunt_theta", &LSGrid::get_shunt_theta, DocLSGrid::get_shunt_theta.c_str(), py::return_value_policy::reference_internal)
        .def("get_storage_theta", &LSGrid::get_storage_theta, DocLSGrid::get_storage_theta.c_str(), py::return_value_policy::reference_internal)
        .def("get_line_theta1", &LSGrid::get_line_theta1, DocLSGrid::get_line_theta1.c_str(), py::return_value_policy::reference_internal)
        .def("get_line_theta2", &LSGrid::get_line_theta2, DocLSGrid::get_line_theta2.c_str(), py::return_value_policy::reference_internal)
        .def("get_trafo_theta1", &LSGrid::get_trafo_theta1, DocLSGrid::get_trafo_theta1.c_str(), py::return_value_policy::reference_internal)
        .def("get_trafo_theta2", &LSGrid::get_trafo_theta2, DocLSGrid::get_trafo_theta2.c_str(), py::return_value_policy::reference_internal)

        .def("get_all_shunt_buses", &LSGrid::get_all_shunt_buses_numpy, DocLSGrid::get_all_shunt_buses.c_str(), py::return_value_policy::reference_internal)
        .def("get_loads_res_full", &LSGrid::get_loads_res_full, DocLSGrid::get_loads_res_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_shunts_res_full", &LSGrid::get_shunts_res_full, DocLSGrid::get_shunts_res_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_gen_res_full", &LSGrid::get_gen_res_full, DocLSGrid::get_gen_res_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_line_res1_full", &LSGrid::get_line_res1_full, DocLSGrid::get_line_res1_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_line_res2_full", &LSGrid::get_line_res2_full, DocLSGrid::get_line_res2_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_trafo_res1_full", &LSGrid::get_trafo_res1_full, DocLSGrid::get_trafo_res1_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_trafo_res2_full", &LSGrid::get_trafo_res2_full, DocLSGrid::get_trafo_res2_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_storages_res_full", &LSGrid::get_storages_res_full, DocLSGrid::get_storages_res_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_sgens_res_full", &LSGrid::get_sgens_res_full, DocLSGrid::get_sgens_res_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_dcline_res1_full", &LSGrid::get_dcline_res1_full, DocLSGrid::get_dcline_res1_full.c_str(), py::return_value_policy::reference_internal)
        .def("get_dcline_res2_full", &LSGrid::get_dcline_res2_full, DocLSGrid::get_dcline_res2_full.c_str(), py::return_value_policy::reference_internal)

        .def("get_shunt_target_p", &LSGrid::get_shunt_target_p, DocLSGrid::get_shunt_target_p.c_str(), py::return_value_policy::reference_internal)
        .def("get_load_target_p", &LSGrid::get_load_target_p, DocLSGrid::get_load_target_p.c_str(), py::return_value_policy::reference_internal)
        .def("get_gen_target_p", &LSGrid::get_gen_target_p, DocLSGrid::get_gen_target_p.c_str(), py::return_value_policy::reference_internal)
        .def("get_sgen_target_p", &LSGrid::get_sgen_target_p, DocLSGrid::get_sgen_target_p.c_str(), py::return_value_policy::reference_internal)
        .def("get_storage_target_p", &LSGrid::get_storage_target_p, DocLSGrid::get_storage_target_p.c_str(), py::return_value_policy::reference_internal)

        // do something with the grid
        .def("deactivate_result_computation", &LSGrid::deactivate_result_computation, DocLSGrid::deactivate_result_computation.c_str())
        .def("reactivate_result_computation", &LSGrid::reactivate_result_computation, DocLSGrid::reactivate_result_computation.c_str())
        .def("dc_pf", &LSGrid::dc_pf, DocLSGrid::dc_pf.c_str())
        .def("ac_pf", &LSGrid::ac_pf, DocLSGrid::ac_pf.c_str())
        .def("unset_changes", &LSGrid::unset_changes, DocLSGrid::unset_changes.c_str())
        // cache reuse (on by default, per solver family)
        .def("allow_ac_cache_reuse", &LSGrid::allow_ac_cache_reuse, py::arg("allowed"), DocLSGrid::allow_ac_cache_reuse.c_str())
        .def("allow_dc_cache_reuse", &LSGrid::allow_dc_cache_reuse, py::arg("allowed"), DocLSGrid::allow_dc_cache_reuse.c_str())
        .def("allow_cache_reuse", &LSGrid::allow_cache_reuse, py::arg("allowed"), DocLSGrid::allow_cache_reuse.c_str())
        .def("get_allow_ac_cache_reuse", &LSGrid::get_allow_ac_cache_reuse, DocLSGrid::get_allow_ac_cache_reuse.c_str())
        .def("get_allow_dc_cache_reuse", &LSGrid::get_allow_dc_cache_reuse, DocLSGrid::get_allow_dc_cache_reuse.c_str())
        .def("get_allow_cache_reuse", &LSGrid::get_allow_cache_reuse, DocLSGrid::get_allow_cache_reuse.c_str())
        .def("prevent_ac_cache_reuse", &LSGrid::prevent_ac_cache_reuse, DocLSGrid::prevent_ac_cache_reuse.c_str())
        .def("prevent_dc_cache_reuse", &LSGrid::prevent_dc_cache_reuse, DocLSGrid::prevent_dc_cache_reuse.c_str())
        .def("prevent_cache_reuse", &LSGrid::prevent_cache_reuse, DocLSGrid::prevent_cache_reuse.c_str())
        .def("tell_recompute_ybus", &LSGrid::tell_recompute_ybus, DocLSGrid::_internal_do_not_use.c_str())
        .def("tell_recompute_sbus", &LSGrid::tell_recompute_sbus, DocLSGrid::_internal_do_not_use.c_str())
        .def("tell_solver_need_reset", &LSGrid::tell_solver_need_reset, DocLSGrid::tell_solver_need_reset.c_str())
        .def("tell_ybus_change_sparsity_pattern", &LSGrid::tell_ybus_change_sparsity_pattern, DocLSGrid::_internal_do_not_use.c_str())
        .def("get_ac_algo_controler", &LSGrid::get_ac_algo_controler, DocLSGrid::get_ac_algo_controler.c_str(), py::return_value_policy::reference_internal)
        .def("get_dc_algo_controler", &LSGrid::get_dc_algo_controler, DocLSGrid::get_dc_algo_controler.c_str(), py::return_value_policy::reference_internal)
        // .def("get_solver_control",  &LSGrid::get_algo_controler, "DEPRECATED use 'get_algo_controler'", py::return_value_policy::reference)
        .def("compute_newton", &LSGrid::ac_pf, DocLSGrid::ac_pf.c_str())
        // get_ptdf/get_ptdf_solver/get_lodf/get_Bf/get_Bf_solver all return their
        // matrix BY VALUE (freshly computed, not a reference to persistent state):
        // no return_value_policy::reference here, since that would wrap the numpy
        // array around the returned temporary's memory, which is freed as soon as
        // this call returns (dangling on the Python side). The default policy
        // (copy/move into a Python-owned array) is the only safe choice for a
        // by-value return. The sparse ones (Bf) are handed over to python instead,
        // which is as safe and does not copy.
        .def("get_ptdf", &LSGrid::get_ptdf, DocLSGrid::get_ptdf.c_str())
        .def("get_ptdf_solver", &LSGrid::get_ptdf_solver, DocLSGrid::get_ptdf_solver.c_str())
        .def("get_lodf", &LSGrid::get_lodf, DocLSGrid::get_lodf.c_str())
        .def("get_Bf", [](LSGrid & self){ return sparse_to_scipy(self.get_Bf()); }, DocLSGrid::get_Bf.c_str())
        .def("get_Bf_solver", [](LSGrid & self){ return sparse_to_scipy(self.get_Bf_solver()); }, DocLSGrid::get_Bf_solver.c_str())

        // apply action faster (optimized for grid2op representation)
        .def("update_gens_p", &LSGrid::update_gens_p, DocLSGrid::update_gens_p.c_str())
        .def("update_sgens_p", &LSGrid::update_sgens_p, DocLSGrid::update_sgens_p.c_str())
        .def("update_gens_v", &LSGrid::update_gens_v, DocLSGrid::update_gens_v.c_str())
        .def("update_loads_p", &LSGrid::update_loads_p, DocLSGrid::update_loads_p.c_str())
        .def("update_loads_q", &LSGrid::update_loads_q, DocLSGrid::update_loads_q.c_str())
        .def("update_topo", &LSGrid::update_topo, DocLSGrid::update_topo.c_str())
        .def("update_storages_p", &LSGrid::update_storages_p, DocLSGrid::update_storages_p.c_str())

        // auxiliary functions
        .def("set_n_sub", &LSGrid::set_n_sub, DocLSGrid::set_n_sub.c_str())
        .def("get_n_sub", &LSGrid::get_n_sub, DocLSGrid::get_n_sub.c_str())
        .def("set_max_nb_bus_per_sub", &LSGrid::set_max_nb_bus_per_sub, DocLSGrid::set_max_nb_bus_per_sub.c_str())
        .def("set_load_pos_topo_vect", &LSGrid::set_load_pos_topo_vect, DocLSGrid::set_load_pos_topo_vect.c_str())
        .def("set_gen_pos_topo_vect", &LSGrid::set_gen_pos_topo_vect, DocLSGrid::set_gen_pos_topo_vect.c_str())
        .def("set_line_pos1_topo_vect", &LSGrid::set_line_pos1_topo_vect, DocLSGrid::set_line_pos1_topo_vect.c_str())
        .def("set_line_pos2_topo_vect", &LSGrid::set_line_pos2_topo_vect, DocLSGrid::set_line_pos2_topo_vect.c_str())
        .def("set_trafo_pos1_topo_vect", &LSGrid::set_trafo_pos1_topo_vect, DocLSGrid::set_trafo_pos1_topo_vect.c_str())
        .def("set_trafo_pos2_topo_vect", &LSGrid::set_trafo_pos2_topo_vect, DocLSGrid::set_trafo_pos2_topo_vect.c_str())
        .def("set_storage_pos_topo_vect", &LSGrid::set_storage_pos_topo_vect, DocLSGrid::set_storage_pos_topo_vect.c_str())
        .def("set_load_to_subid", &LSGrid::set_load_to_subid, DocLSGrid::set_load_to_subid.c_str())
        .def("set_gen_to_subid", &LSGrid::set_gen_to_subid, DocLSGrid::set_gen_to_subid.c_str())
        .def("set_shunt_to_subid", &LSGrid::set_shunt_to_subid, DocLSGrid::set_shunt_to_subid.c_str())
        .def("set_line_to_sub1_id", &LSGrid::set_line_to_sub1_id, DocLSGrid::set_line_to_sub1_id.c_str())
        .def("set_line_to_sub2_id", &LSGrid::set_line_to_sub2_id, DocLSGrid::set_line_to_sub2_id.c_str())
        .def("set_trafo_to_sub1_id", &LSGrid::set_trafo_to_sub1_id, DocLSGrid::set_trafo_to_sub1_id.c_str())
        .def("set_trafo_to_sub2_id", &LSGrid::set_trafo_to_sub2_id, DocLSGrid::set_trafo_to_sub2_id.c_str())
        .def("set_storage_to_subid", &LSGrid::set_storage_to_subid, DocLSGrid::set_storage_to_subid.c_str())
        .def("set_sgen_to_subid", &LSGrid::set_sgen_to_subid, DocLSGrid::set_sgen_to_subid.c_str())
        .def("set_svc_to_subid", &LSGrid::set_svc_to_subid, DocLSGrid::set_svc_to_subid.c_str())
        .def("set_dcline_to_sub1_id", &LSGrid::set_dcline_to_sub1_id, DocLSGrid::set_dcline_to_sub1_id.c_str())
        .def("set_dcline_to_sub2_id", &LSGrid::set_dcline_to_sub2_id, DocLSGrid::set_dcline_to_sub2_id.c_str())

        // detailed topology (switches inside each substation)
        .def("init_detailed_topology", &LSGrid::init_detailed_topology, DocLSGrid::init_detailed_topology.c_str(),
             py::arg("nb_nodes_per_sub"), py::arg("bbs_sub"), py::arg("bbs_node"), py::arg("sw_sub"), py::arg("sw_node1"),
             py::arg("sw_node2"), py::arg("sw_kind"), py::arg("sw_open"), py::arg("sw_retained"),
             py::arg("sw_fictitious") = std::vector<bool>())
        .def("has_detailed_topology", &LSGrid::has_detailed_topology, DocLSGrid::has_detailed_topology.c_str())
        .def("set_switch_names", &LSGrid::set_switch_names, DocLSGrid::set_switch_names.c_str())
        .def("set_busbar_section_names", &LSGrid::set_busbar_section_names, DocLSGrid::set_busbar_section_names.c_str())
        .def("set_load_to_node_id", &LSGrid::set_load_to_node_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_gen_to_node_id", &LSGrid::set_gen_to_node_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_sgen_to_node_id", &LSGrid::set_sgen_to_node_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_storage_to_node_id", &LSGrid::set_storage_to_node_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_shunt_to_node_id", &LSGrid::set_shunt_to_node_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_svc_to_node_id", &LSGrid::set_svc_to_node_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_line_to_node1_id", &LSGrid::set_line_to_node1_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_line_to_node2_id", &LSGrid::set_line_to_node2_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_trafo_to_node1_id", &LSGrid::set_trafo_to_node1_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_trafo_to_node2_id", &LSGrid::set_trafo_to_node2_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_dcline_to_node1_id", &LSGrid::set_dcline_to_node1_id, DocLSGrid::set_to_node_id.c_str())
        .def("set_dcline_to_node2_id", &LSGrid::set_dcline_to_node2_id, DocLSGrid::set_to_node_id.c_str())
        .def("project_switches", &LSGrid::project_switches, DocLSGrid::project_switches.c_str())
        .def("get_substation_topology_kind", &LSGrid::get_substation_topology_kind, py::arg("sub_id"),
             DocLSGrid::get_substation_topology_kind.c_str())
        .def("set_substation_topology_kind", &LSGrid::set_substation_topology_kind, py::arg("sub_id"), py::arg("kind"),
             DocLSGrid::set_substation_topology_kind.c_str())
        .def("get_own_breakers", &LSGrid::get_own_breakers, py::arg("kind"), py::arg("el_id"),
             DocLSGrid::get_own_breakers.c_str())
        .def("set_projection_discards_same_bus_branches", &LSGrid::set_projection_discards_same_bus_branches,
             py::arg("value"), DocLSGrid::set_projection_discards_same_bus_branches.c_str())
        .def("get_projection_discards_same_bus_branches", &LSGrid::get_projection_discards_same_bus_branches,
             "See set_projection_discards_same_bus_branches.")
        .def("set_projection_keeps_main_component", &LSGrid::set_projection_keeps_main_component,
             py::arg("value"), DocLSGrid::set_projection_keeps_main_component.c_str())
        .def("get_projection_keeps_main_component", &LSGrid::get_projection_keeps_main_component,
             "See set_projection_keeps_main_component.")
        .def("get_terminals_held_off", &LSGrid::get_terminals_held_off, DocLSGrid::get_terminals_held_off.c_str())
        .def("get_droops_suspended", &LSGrid::get_droops_suspended, DocLSGrid::get_droops_suspended.c_str())
        .def("get_substations_cut_off", &LSGrid::get_substations_cut_off, DocLSGrid::get_substations_cut_off.c_str())
        .def("get_angle_ref_bus_displaced", &LSGrid::get_angle_ref_bus_displaced, DocLSGrid::get_angle_ref_bus_displaced.c_str())
        .def("set_switch_open", &LSGrid::set_switch_open, DocLSGrid::set_switch_open.c_str())
        .def("update_switches", &LSGrid::update_switches, DocLSGrid::update_switches.c_str())
        .def("preview_switches", &LSGrid::preview_switches, py::arg("has_changed"), py::arg("new_open"), DocLSGrid::preview_switches.c_str())
        .def("switches_from_buses", &LSGrid::switches_from_buses, py::arg("targets") = std::vector<TerminalTarget>(),
             py::arg("sub_ids") = std::vector<int>(), py::arg("operable") = std::vector<bool>(), DocLSGrid::switches_from_buses.c_str())
        // returned by value, but they point into the grid's substations: keep the grid alive
        .def("get_switches", &LSGrid::get_switches, DocLSGrid::get_switches.c_str(), py::keep_alive<0, 1>())
        .def("get_busbar_sections", &LSGrid::get_busbar_sections, DocLSGrid::get_busbar_sections.c_str(), py::keep_alive<0, 1>())
        .def("get_node_bus", &LSGrid::get_node_bus, DocLSGrid::get_node_bus.c_str())
        .def("get_substation_topology", &LSGrid::get_substation_topology, DocLSGrid::get_substation_topology.c_str(), py::return_value_policy::reference_internal)

        // debug functions (might disappear without further notice)
        .def("debug_get_Bp_python", &LSGrid::debug_get_Bp_python, DocLSGrid::_internal_do_not_use.c_str())
        .def("debug_get_Bpp_python", &LSGrid::debug_get_Bpp_python, DocLSGrid::_internal_do_not_use.c_str());
}
