// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "binding_declarations.hpp"
#include "pickle_helpers.hpp"
#include "binary_helpers.hpp"

#include "LSGrid.hpp"
#include "grid_delta/GridDelta.hpp"

#include <stdexcept>
#include <string>

using namespace ls2g;

namespace {
GridDelta::CutBranches cut_branches_from_name(const std::string & name)
{
    if(name == "delta") return GridDelta::CutBranches::DELTA;
    if(name == "grid") return GridDelta::CutBranches::GRID;
    if(name == "split") return GridDelta::CutBranches::SPLIT;
    throw std::invalid_argument("GridDelta: cut_branches is 'delta', 'grid' or 'split', not '" + name + "'.");
}
}  // namespace

// The C++ class. lightsim2grid.network.GridDelta wraps it (the switches as keyword
// arguments, apply on a copy, the topology part as a TopoAction): use that one.
void bind_grid_delta(py::module_& m)
{
    auto cls = py::class_<GridDelta>(m, "GridDeltaCPP",
                                     "The C++ side of :class:`lightsim2grid.network.GridDelta`, which is the one to use.")
        .def(py::init<>())
        .def_static("from_grids", &GridDelta::from_grids,
                    py::arg("g1"), py::arg("g2"), py::arg("tol") = 1e-8, py::arg("store_names") = false,
                    "The delta that turns `g1` into `g2`, see :func:`lightsim2grid.network.GridDelta.from_grids`.")
        .def_static("from_arrays", &GridDelta::from_arrays, py::arg("grid"), py::arg("values"),
                    "The delta giving elements of `grid` the values of `values` ({field: (ids, values)}), see "
                    ":func:`lightsim2grid.network.GridDelta.from_arrays`.")
        .def_static("read_arrays", &GridDelta::read_arrays, py::arg("grid"),
                    "Every field of every element of `grid`, see :func:`lightsim2grid.network.GridDelta.read_arrays`.")
        .def_static("parameters", &GridDelta::parameters, py::arg("grid"),
                    "The parameters of every element of `grid`, see :func:`lightsim2grid.network.GridDelta.parameters`.")
        .def("apply", &GridDelta::apply, py::call_guard<py::gil_scoped_release>(),
             py::arg("grid"), py::arg("names_robust") = false,
             "Write the delta into `grid`, in place, see :func:`lightsim2grid.network.GridDelta.apply`.")
        .def("filtered", &GridDelta::filtered, py::arg("switches"),
             "A copy without the fields switched off, see :func:`lightsim2grid.network.GridDelta.filtered`.")
        .def("select", [](const GridDelta & self, const std::vector<std::string> & fields,
                          const std::map<std::string, std::vector<int> > & elements,
                          const std::vector<int> & substations, py::object grid,
                          const std::string & cut_branches){
                 return self.select(fields, elements, substations, grid.is_none() ? nullptr : &grid.cast<const LSGrid &>(),
                                    cut_branches_from_name(cut_branches));
             }, py::arg("fields"), py::arg("elements"), py::arg("substations"), py::arg("grid") = py::none(),
             py::arg("cut_branches") = "delta",
             "The entries matching the fields and elements, see :func:`lightsim2grid.network.GridDelta.select`.")
        .def("drop", [](const GridDelta & self, const std::vector<std::string> & fields,
                        const std::map<std::string, std::vector<int> > & elements,
                        const std::vector<int> & substations, py::object grid,
                        const std::string & cut_branches){
                 return self.drop(fields, elements, substations, grid.is_none() ? nullptr : &grid.cast<const LSGrid &>(),
                                  cut_branches_from_name(cut_branches));
             }, py::arg("fields"), py::arg("elements"), py::arg("substations"), py::arg("grid") = py::none(),
             py::arg("cut_branches") = "delta",
             "The entries not matching the fields and elements, see :func:`lightsim2grid.network.GridDelta.drop`.")
        .def("without", [](const GridDelta & self, const GridDelta & other, py::object grid,
                           const std::string & cut_branches){
                 return self.without(other, grid.is_none() ? nullptr : &grid.cast<const LSGrid &>(),
                                     cut_branches_from_name(cut_branches));
             }, py::arg("other"), py::arg("grid") = py::none(), py::arg("cut_branches") = "delta",
             "The changes of this delta that `other` does not make as well, see :func:`lightsim2grid.network.GridDelta.without`.")
        .def_static("all_fields", &GridDelta::all_fields, "Every field a delta can hold, as `<kind>_<field>`.")
        .def_static("switch_names", &GridDelta::switch_names, "Every name a switch can take.")
        .def_static("switch_fields", &GridDelta::switch_fields, py::arg("switch_name"), "The fields a switch stands for.")
        .def_static("kind_names", &GridDelta::kind_names, "The element kinds.")
        .def_static("kind_fields", &GridDelta::kind_fields, py::arg("kind_name"),
                    "The fields of a kind, in the order the state numbers them.")
        .def("fields", &GridDelta::fields, "The field of each section it holds.")
        .def("nb_entries", &GridDelta::nb_entries, "The number of values it holds.")
        .def("has_names", &GridDelta::has_names, "Whether it was made with `store_names`.")
        .def("__eq__", [](const GridDelta & self, const GridDelta & other){ return self == other; })
        .def("__ne__", [](const GridDelta & self, const GridDelta & other){ return self != other; })
        .def("_get_state", [](const GridDelta & self){ return pickle_detail::to_py(self.get_state()); },
             "The state, as a tuple (see the C++ GridDelta::StateRes).")
        .def_static("_from_state", [](py::tuple state){
                GridDelta res;
                auto st = pickle_detail::from_py<GridDelta::StateRes>(state);
                res.set_state(st);
                return res;
            }, py::arg("state"), "A delta from a state of `_get_state`, checked.");
    add_pickle(cls, "GridDeltaCPP");
    add_binary_serialization(cls);
}
