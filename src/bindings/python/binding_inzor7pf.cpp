// Copyright (c) 2020-2026, RTE (https://www.rte-france.com) and contributors
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "binding_declarations.hpp"
#include "inZOR7PF.hpp"

using namespace ls2g;

void bind_inzor7pf(py::module_& m)
{
    py::class_<inZOR7PFParams>(m, "inZOR7PFParams")
        .def(py::init<>())
        .def_readwrite("v_clip_lo", &inZOR7PFParams::v_clip_lo)
        .def_readwrite("v_clip_hi", &inZOR7PFParams::v_clip_hi)
        .def_readwrite("v_stress_thr", &inZOR7PFParams::v_stress_thr)
        .def_readwrite("tau_fast_pu", &inZOR7PFParams::tau_fast_pu)
        .def_readwrite("tau_iid_pu", &inZOR7PFParams::tau_iid_pu)
        .def_readwrite("w_prev", &inZOR7PFParams::w_prev)
        .def_readwrite("w_nom", &inZOR7PFParams::w_nom)
        .def_readwrite("w_flat", &inZOR7PFParams::w_flat)
        .def_readwrite("alpha_blend", &inZOR7PFParams::alpha_blend)
        .def_readwrite("beta_ema", &inZOR7PFParams::beta_ema)
        .def_readwrite("k_opt", &inZOR7PFParams::k_opt)
        .def_readwrite("iter_calm", &inZOR7PFParams::iter_calm)
        .def_readwrite("fb_mode", &inZOR7PFParams::fb_mode)
        .def_readwrite("use_static_pivot", &inZOR7PFParams::use_static_pivot)
        .def_readwrite("use_chord", &inZOR7PFParams::use_chord)
        .def_readwrite("chord_min_bus", &inZOR7PFParams::chord_min_bus)
        .def_readwrite("chord_iter_hi", &inZOR7PFParams::chord_iter_hi)
        .def_readwrite("every_n_val", &inZOR7PFParams::every_n_val)
        .def_readwrite("use_outer_dist", &inZOR7PFParams::use_outer_dist)
        .def_readwrite("use_outer_resume", &inZOR7PFParams::use_outer_resume)
        .def_readwrite("outer_use_chord", &inZOR7PFParams::outer_use_chord)
        .def_readwrite("use_damped_rescue", &inZOR7PFParams::use_damped_rescue)
        ;

    py::class_<inZOR7PFRouter>(m, "inZOR7PFRouter")
        .def(
            py::init<
                const CplxVect&,
                const inZOR7PFParams&,
                int,
                real_type,
                real_type,
                bool,
                bool,
                bool>(),
            py::arg("V_nom"),
            py::arg("params") = inZOR7PFParams{},
            py::arg("max_iter") = 15,
            py::arg("tol") = 1e-6,
            py::arg("base_mva") = 100.0,
            py::arg("outer_mode") = false,
            py::arg("has_distributed_slack") = true,
            py::arg("has_discrete_outer") = false
        )
        .def("reset", &inZOR7PFRouter::reset)
        .def("set_v_flat", &inZOR7PFRouter::set_v_flat, py::arg("V_flat"))
        .def("seed_from_grid", &inZOR7PFRouter::seed_from_grid, py::arg("gm"))
        .def("set_outer_resume_point", &inZOR7PFRouter::set_outer_resume_point, py::arg("point"))
        .def("outer_resume_point", &inZOR7PFRouter::outer_resume_point)
        .def("solve_step", &inZOR7PFRouter::solve_step,
             py::arg("gm"), py::call_guard<py::gil_scoped_release>())
        .def("solve_step_mem", &inZOR7PFRouter::solve_step_mem,
             py::arg("gm"), py::arg("V_mem"), py::call_guard<py::gil_scoped_release>())
        .def("solve_step_cold", &inZOR7PFRouter::solve_step_cold,
             py::arg("gm"), py::arg("V_cold"), py::call_guard<py::gil_scoped_release>())
        .def("solve_step_full", &inZOR7PFRouter::solve_step_full,
             py::arg("gm"), py::arg("V_mem"), py::arg("V_cold"), py::call_guard<py::gil_scoped_release>())
        .def_static(
            "solve_nominal_industrial",
            &inZOR7PFRouter::solve_nominal_industrial,
            py::arg("gm"),
            py::arg("V_flat"),
            py::arg("max_iter") = 60,
            py::arg("tol") = 1e-4,
            py::arg("use_dist") = true,
            py::arg("use_static_pivot") = true,
            py::call_guard<py::gil_scoped_release>()
        )
        .def("params", &inZOR7PFRouter::params, py::return_value_policy::reference_internal)
        .def("primary_algo", &inZOR7PFRouter::primary_algo)
        .def("outer_mode", &inZOR7PFRouter::outer_mode)
        .def("chord_allowed", &inZOR7PFRouter::chord_allowed)
        .def("last_iters", &inZOR7PFRouter::last_iters)
        .def("last_used_fb", &inZOR7PFRouter::last_used_fb)
        .def("n_seen", &inZOR7PFRouter::n_seen)
        .def("calm_streak", &inZOR7PFRouter::calm_streak)
        .def("ema_r_pu", &inZOR7PFRouter::ema_r_pu)
        .def("V_prev", &inZOR7PFRouter::V_prev, py::return_value_policy::reference_internal)
        .def("V_ema", &inZOR7PFRouter::V_ema, py::return_value_policy::reference_internal)
        ;

    m.def(
        "rescue_n1_parallel_cpp",
        [](std::vector<LSGrid*> workers,
           const std::vector<int>& positions,
           const std::vector<int>& line_ids,
           const CplxVect& V_nom,
           int max_iter,
           real_type tol) {
            py::gil_scoped_release release;
            return rescue_n1_parallel_cpp(workers, positions, line_ids, V_nom, max_iter, tol);
        },
        py::arg("workers"),
        py::arg("positions"),
        py::arg("line_ids"),
        py::arg("V_nom"),
        py::arg("max_iter") = 15,
        py::arg("tol") = 1e-4
    );

    m.def(
        "solve_batch_scales_parallel_cpp",
        [](std::vector<LSGrid*> workers,
           const std::vector<double>& base_p_loads,
           const std::vector<double>& base_q_loads,
           const std::vector<double>& scales,
           const CplxVect& V_nom,
           int max_iter,
           real_type tol) {
            py::gil_scoped_release release;
            return solve_batch_scales_parallel_cpp(
                workers, base_p_loads, base_q_loads, scales, V_nom, max_iter, tol
            );
        },
        py::arg("workers"),
        py::arg("base_p_loads"),
        py::arg("base_q_loads"),
        py::arg("scales"),
        py::arg("V_nom"),
        py::arg("max_iter") = 15,
        py::arg("tol") = 1e-4
    );
}
