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
#include "element_container/GeneratorContainer.hpp"
#include "element_container/SGenContainer.hpp"
#include "element_container/SvcContainer.hpp"
#include "element_container/LoadContainer.hpp"
#include "element_container/StorageContainer.hpp"
#include "element_container/ShuntContainer.hpp"
#include "element_container/TrafoContainer.hpp"
#include "element_container/LineContainer.hpp"
#include "element_container/HvdcLineContainer.hpp"
#include "element_container/ResultStatus.hpp"
#include "SubstationContainer.hpp"
#include "help_fun_msg.hpp"

using namespace ls2g;

void bind_containers(py::module_& m) {
    // where a solve left the elements an outer loop can act on (see ResultStatus.hpp): the
    // values are those the get_res_*_status vectors hold
    py::enum_<VoltageControlStatus>(m, "VoltageControlStatus", DocIterator::VoltageControlStatus.c_str(), py::arithmetic())
        .value("NOT_REGULATING", VoltageControlStatus::NOT_REGULATING, "The solve held no voltage with it")
        .value("REGULATING", VoltageControlStatus::REGULATING, "It held its (local or remote) voltage at the end of the solve")
        .value("AT_MIN_Q", VoltageControlStatus::AT_MIN_Q, "Held at its lower reactive limit instead (ReactiveLimits outer loop)")
        .value("AT_MAX_Q", VoltageControlStatus::AT_MAX_Q, "Held at its upper reactive limit instead (ReactiveLimits outer loop)")
        .value("AT_TARGET_Q", VoltageControlStatus::AT_TARGET_Q, "Held at its target Q by the robust mode, not at a limit");
    py::enum_<SlackStatus>(m, "SlackStatus", DocIterator::SlackStatus.c_str(), py::arithmetic())
        .value("NO_SHARE", SlackStatus::NO_SHARE, "Took no share: cannot join, a weight of 0, disconnected, or left out")
        .value("SHARING", SlackStatus::SHARING, "Took its share of the active imbalance")
        .value("AT_LOWER_BOUND", SlackStatus::AT_LOWER_BOUND, "At its lower bound: parked there by the DistributedSlack outer loop (a result), held there (an input)")
        .value("AT_UPPER_BOUND", SlackStatus::AT_UPPER_BOUND, "At its upper bound: parked there by the DistributedSlack outer loop (a result), held there (an input)");
    py::enum_<StandbyStatus>(m, "StandbyStatus", DocIterator::StandbyStatus.c_str(), py::arithmetic())
        .value("NO_STANDBY", StandbyStatus::NO_STANDBY, "No standby automaton")
        .value("IDLE", StandbyStatus::IDLE, "In standby, not switched on")
        .value("ON_AT_LOW_SETPOINT", StandbyStatus::ON_AT_LOW_SETPOINT, "Switched on below its low threshold, at standby_low_target_vm_pu")
        .value("ON_AT_HIGH_SETPOINT", StandbyStatus::ON_AT_HIGH_SETPOINT, "Switched on above its high threshold, at standby_high_target_vm_pu");
    py::enum_<HvdcDroopStatus>(m, "HvdcDroopStatus", DocIterator::HvdcDroopStatus.c_str(), py::arithmetic())
        .value("SATURATED_2TO1", HvdcDroopStatus::SATURATED_2TO1, "The angle droop, saturated at pmax_2to1_mw (status_droop -1)")
        .value("LINEAR", HvdcDroopStatus::LINEAR, "The angle droop, linear: AC emulation (status_droop 0)")
        .value("SATURATED_1TO2", HvdcDroopStatus::SATURATED_1TO2, "The angle droop, saturated at pmax_1to2_mw (status_droop +1)")
        .value("NO_DROOP", HvdcDroopStatus::NO_DROOP, "No angle droop in force (off, half-open or disconnected): the fixed set-point");

    auto gen_cls = py::class_<GeneratorContainer>(m, "GeneratorContainer", DocIterator::GeneratorContainer.c_str())
        .def("__len__", [](const GeneratorContainer & data) { return data.nb(); })
        .def("__getitem__", [](const GeneratorContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const GeneratorContainer & data)  {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def("get_bus_id", &GeneratorContainer::get_bus_id_numpy, DocIterator::get_bus_id.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_voltage_control_status", &GeneratorContainer::get_res_voltage_control_status, DocIterator::get_res_voltage_control_status.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_slack_status", &GeneratorContainer::get_res_slack_status, DocIterator::get_res_slack_status.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_min_q_mvar", &GeneratorContainer::get_res_min_q_mvar, DocIterator::get_res_min_q_mvar.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_max_q_mvar", &GeneratorContainer::get_res_max_q_mvar, DocIterator::get_res_max_q_mvar.c_str(), py::return_value_policy::reference_internal);
    add_pickle(gen_cls, "GeneratorContainer");
    add_binary_serialization(gen_cls);

    py::class_<GenInfo>(m, "GenInfo", DocIterator::GenInfo.c_str())
        .def_readonly("id", &GenInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &GenInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &GenInfo::sub_id, DocIterator::gen_sub_id.c_str())
        .def_readonly("node_id", &GenInfo::node_id, DocIterator::node_id.c_str())
        .def_readonly("pos_topo_vect", &GenInfo::pos_topo_vect, DocIterator::gen_pos_topo_vect.c_str())
        .def_readonly("connected", &GenInfo::connected, DocIterator::gen_connected.c_str())
        .def_readonly("bus_id", &GenInfo::bus_id, DocIterator::gen_bus_id.c_str())
        .def_readonly("is_slack", &GenInfo::is_slack, DocIterator::is_slack.c_str())
        .def_readonly("can_join_slack", &GenInfo::can_join_slack, DocIterator::can_join_slack.c_str())
        .def_readonly("slack_weight", &GenInfo::slack_weight, DocIterator::slack_weight.c_str())
        .def_readonly("slack_status", &GenInfo::slack_status, DocIterator::slack_status.c_str())
        .def_readonly("voltage_regulator_on", &GenInfo::voltage_regulator_on, DocIterator::voltage_regulator_on.c_str())
        .def_readonly("voltage_regulator_state", &GenInfo::voltage_regulator_state, DocIterator::voltage_regulator_state.c_str())
        .def_readonly("regulated_type", &GenInfo::regulated_type, DocIterator::regulated_type.c_str())
        .def_readonly("regulated_id", &GenInfo::regulated_id, DocIterator::regulated_id.c_str())
        .def_readonly("target_p_mw", &GenInfo::target_p_mw, DocIterator::gen_target_p_mw.c_str())
        .def_readonly("target_vm_pu", &GenInfo::target_vm_pu, DocIterator::gen_target_vm_pu.c_str())
        .def_readonly("target_q_mvar", &GenInfo::target_q_mvar, DocIterator::target_q_mvar.c_str())
        .def_readonly("min_q_mvar", &GenInfo::min_q_mvar, DocIterator::min_q_mvar.c_str())
        .def_readonly("max_q_mvar", &GenInfo::max_q_mvar, DocIterator::max_q_mvar.c_str())
        .def_readonly("min_p_mw", &GenInfo::min_p_mw,
                      "Minimum active power, in MW -- OPTIONAL: NaN if the grid was never "
                      "given any (see `LSGrid.set_gen_p_limits`). Nothing enforces it; it is "
                      "what says whether the active power a distributed slack ended up asking "
                      "of this machine is one it could actually deliver (see the batch "
                      "algorithms' `compute_physical_violations`).")
        .def_readonly("max_p_mw", &GenInfo::max_p_mw,
                      "Maximum active power, in MW -- OPTIONAL, see `min_p_mw`.")
        .def_readonly("can_be_pv", &GenInfo::can_be_pv, DocIterator::can_be_pv.c_str())
        .def_readonly("regulated_bus_id", &GenInfo::regulated_bus_id, DocIterator::regulated_bus_id.c_str())
        .def_readonly("reactive_key", &GenInfo::reactive_key, DocIterator::reactive_key.c_str())
        .def_readonly("has_res", &GenInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p_mw", &GenInfo::res_p_mw, DocIterator::res_p_mw.c_str())
        .def_readonly("res_q_mvar", &GenInfo::res_q_mvar, DocIterator::res_q_mvar.c_str())
        .def_readonly("res_theta_deg", &GenInfo::res_theta_deg, DocIterator::res_theta_deg.c_str())
        .def_readonly("res_v_kv", &GenInfo::res_v_kv, DocIterator::res_v_kv.c_str())
        .def_readonly("res_voltage_control_status", &GenInfo::res_voltage_control_status, DocIterator::res_voltage_control_status.c_str())
        .def_readonly("res_slack_status", &GenInfo::res_slack_status, DocIterator::res_slack_status.c_str())
        .def_readonly("res_min_q_mvar", &GenInfo::res_min_q_mvar, DocIterator::gen_res_min_q_mvar.c_str())
        .def_readonly("res_max_q_mvar", &GenInfo::res_max_q_mvar, DocIterator::gen_res_max_q_mvar.c_str())
        .def_readonly("voltage_level_id", &GenInfo::sub_id, DocIterator::gen_sub_id.c_str());

    auto svc_cls = py::class_<SvcContainer>(m, "SvcContainer", DocIterator::SvcContainer.c_str())
        .def("__len__", [](const SvcContainer & data) { return data.nb(); })
        .def("__getitem__", [](const SvcContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const SvcContainer & data)  {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def("get_bus_id", &SvcContainer::get_bus_id_numpy, DocIterator::get_bus_id.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_voltage_control_status", &SvcContainer::get_res_voltage_control_status, DocIterator::get_res_voltage_control_status.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_standby_status", &SvcContainer::get_res_standby_status, DocIterator::get_res_standby_status.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_min_q_mvar", &SvcContainer::get_res_min_q_mvar, DocIterator::get_res_min_q_mvar.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_max_q_mvar", &SvcContainer::get_res_max_q_mvar, DocIterator::get_res_max_q_mvar.c_str(), py::return_value_policy::reference_internal);
    add_pickle(svc_cls, "SvcContainer");
    add_binary_serialization(svc_cls);
    // exposed (also) so TestSerializedEnumValues can pin the integer values,
    // which are serialized verbatim in binary files and pickles
    py::enum_<SvcContainer::RegulationMode>(svc_cls, "RegulationMode", DocIterator::RegulationMode.c_str())
        .value("OFF", SvcContainer::RegulationMode::OFF)
        .value("VOLTAGE", SvcContainer::RegulationMode::VOLTAGE)
        .value("REACTIVE_POWER", SvcContainer::RegulationMode::REACTIVE_POWER);

    py::class_<SvcInfo>(m, "SvcInfo", DocIterator::SvcInfo.c_str())
        .def_readonly("id", &SvcInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &SvcInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &SvcInfo::sub_id, DocIterator::svc_sub_id.c_str())
        .def_readonly("node_id", &SvcInfo::node_id, DocIterator::node_id.c_str())
        .def_readonly("pos_topo_vect", &SvcInfo::pos_topo_vect, DocIterator::svc_pos_topo_vect.c_str())
        .def_readonly("connected", &SvcInfo::connected, DocIterator::svc_connected.c_str())
        .def_readonly("bus_id", &SvcInfo::bus_id, DocIterator::svc_bus_id.c_str())
        .def_readonly("regulation_mode", &SvcInfo::regulation_mode, DocIterator::regulation_mode.c_str())
        .def_readonly("target_vm_pu", &SvcInfo::target_vm_pu, DocIterator::svc_target_vm_pu.c_str())
        .def_readonly("target_q_mvar", &SvcInfo::target_q_mvar, DocIterator::svc_target_q_mvar.c_str())
        .def_readonly("slope_pu", &SvcInfo::slope_pu, DocIterator::slope_pu.c_str())
        .def_readonly("b_min", &SvcInfo::b_min, DocIterator::b_min.c_str())
        .def_readonly("b_max", &SvcInfo::b_max, DocIterator::b_max.c_str())
        .def_readonly("voltage_regulator_on", &SvcInfo::voltage_regulator_on, "Whether it is asked to regulate a voltage: :attr:`regulation_mode` is ``VOLTAGE``.")
        .def_readonly("voltage_regulator_state", &SvcInfo::voltage_regulator_state, DocIterator::voltage_regulator_state.c_str())
        .def_readonly("regulated_type", &SvcInfo::regulated_type, DocIterator::regulated_type.c_str())
        .def_readonly("regulated_id", &SvcInfo::regulated_id, DocIterator::regulated_id.c_str())
        .def_readonly("regulated_bus_id", &SvcInfo::regulated_bus_id, DocIterator::svc_regulated_bus_id.c_str())
        .def_readonly("standby", &SvcInfo::standby, DocIterator::svc_standby.c_str())
        .def_readonly("can_be_pv", &SvcInfo::can_be_pv, DocIterator::svc_can_be_pv.c_str())
        .def_readonly("standby_low_vm_pu", &SvcInfo::standby_low_vm_pu, DocIterator::svc_standby_low_vm_pu.c_str())
        .def_readonly("standby_high_vm_pu", &SvcInfo::standby_high_vm_pu, DocIterator::svc_standby_high_vm_pu.c_str())
        .def_readonly("standby_low_target_vm_pu", &SvcInfo::standby_low_target_vm_pu, DocIterator::svc_standby_low_target_vm_pu.c_str())
        .def_readonly("standby_high_target_vm_pu", &SvcInfo::standby_high_target_vm_pu, DocIterator::svc_standby_high_target_vm_pu.c_str())
        .def_readonly("b0_pu", &SvcInfo::b0_pu, DocIterator::svc_b0_pu.c_str())
        .def_readonly("has_res", &SvcInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p_mw", &SvcInfo::res_p_mw, DocIterator::res_p_mw.c_str())
        .def_readonly("res_q_mvar", &SvcInfo::res_q_mvar, DocIterator::res_q_mvar.c_str())
        .def_readonly("res_theta_deg", &SvcInfo::res_theta_deg, DocIterator::res_theta_deg.c_str())
        .def_readonly("res_v_kv", &SvcInfo::res_v_kv, DocIterator::res_v_kv.c_str())
        .def_readonly("res_voltage_control_status", &SvcInfo::res_voltage_control_status, DocIterator::res_voltage_control_status.c_str())
        .def_readonly("res_standby_status", &SvcInfo::res_standby_status, DocIterator::res_standby_status.c_str())
        .def_readonly("res_min_q_mvar", &SvcInfo::res_min_q_mvar, DocIterator::svc_res_min_q_mvar.c_str())
        .def_readonly("res_max_q_mvar", &SvcInfo::res_max_q_mvar, DocIterator::svc_res_max_q_mvar.c_str())
        .def_readonly("voltage_level_id", &SvcInfo::sub_id, DocIterator::svc_sub_id.c_str());

    auto sgen_cls = py::class_<SGenContainer>(m, "SGenContainer", DocIterator::SGenContainer.c_str())
        .def("__len__", [](const SGenContainer & data) { return data.nb(); })
        .def("__getitem__", [](const SGenContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const SGenContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def("get_bus_id", &SGenContainer::get_bus_id_numpy, DocIterator::get_bus_id.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_slack_status", &SGenContainer::get_res_slack_status, DocIterator::get_res_slack_status.c_str(), py::return_value_policy::reference_internal);
    add_pickle(sgen_cls, "SGenContainer");
    add_binary_serialization(sgen_cls);

    py::class_<SGenInfo>(m, "SGenInfo", DocIterator::SGenInfo.c_str())
        .def_readonly("id", &SGenInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &SGenInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &SGenInfo::sub_id, DocIterator::sgen_sub_id.c_str())
        .def_readonly("node_id", &SGenInfo::node_id, DocIterator::node_id.c_str())
        .def_readonly("pos_topo_vect", &SGenInfo::pos_topo_vect, DocIterator::sgen_pos_topo_vect.c_str())
        .def_readonly("connected", &SGenInfo::connected, DocIterator::sgen_connected.c_str())
        .def_readonly("bus_id", &SGenInfo::bus_id, DocIterator::sgen_bus_id.c_str())
        .def_readonly("min_q_mvar", &SGenInfo::min_q_mvar, DocIterator::min_q_mvar.c_str())
        .def_readonly("max_q_mvar", &SGenInfo::max_q_mvar, DocIterator::max_q_mvar.c_str())
        .def_readonly("min_p_mw", &SGenInfo::min_p_mw, DocIterator::min_p_mw.c_str())
        .def_readonly("max_p_mw", &SGenInfo::max_p_mw, DocIterator::max_p_mw.c_str())
        .def_readonly("target_p_mw", &SGenInfo::target_p_mw, DocIterator::sgen_target_p_mw.c_str())
        .def_readonly("target_q_mvar", &SGenInfo::target_q_mvar, DocIterator::sgen_target_q_mvar.c_str())
        .def_readonly("can_join_slack", &SGenInfo::can_join_slack, DocIterator::can_join_slack.c_str())
        .def_readonly("slack_weight", &SGenInfo::slack_weight, DocIterator::slack_weight.c_str())
        .def_readonly("slack_status", &SGenInfo::slack_status, DocIterator::slack_status.c_str())
        .def_readonly("is_slack", &SGenInfo::is_slack, DocIterator::is_slack.c_str())
        .def_readonly("has_res", &SGenInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p_mw", &SGenInfo::res_p_mw, DocIterator::res_p_mw.c_str())
        .def_readonly("res_q_mvar", &SGenInfo::res_q_mvar, DocIterator::res_q_mvar.c_str())
        .def_readonly("res_theta_deg", &SGenInfo::res_theta_deg, DocIterator::res_theta_deg.c_str())
        .def_readonly("res_v_kv", &SGenInfo::res_v_kv, DocIterator::res_v_kv.c_str())
        .def_readonly("res_slack_status", &SGenInfo::res_slack_status, DocIterator::res_slack_status.c_str())
        .def_readonly("voltage_level_id", &SGenInfo::sub_id, DocIterator::sgen_sub_id.c_str());

    auto load_cls = py::class_<LoadContainer>(m, "LoadContainer", DocIterator::LoadContainer.c_str())
        .def("__len__", [](const LoadContainer & data) { return data.nb(); })
        .def("__getitem__", [](const LoadContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const LoadContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def("get_bus_id", &LoadContainer::get_bus_id_numpy, DocIterator::get_bus_id.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_slack_status", &LoadContainer::get_res_slack_status, DocIterator::get_res_slack_status.c_str(), py::return_value_policy::reference_internal);
    add_pickle(load_cls, "LoadContainer");
    add_binary_serialization(load_cls);

    py::class_<LoadInfo>(m, "LoadInfo", DocIterator::LoadInfo.c_str())
        .def_readonly("id", &LoadInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &LoadInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &LoadInfo::sub_id, DocIterator::load_sub_id.c_str())
        .def_readonly("node_id", &LoadInfo::node_id, DocIterator::node_id.c_str())
        .def_readonly("pos_topo_vect", &LoadInfo::pos_topo_vect, DocIterator::load_pos_topo_vect.c_str())
        .def_readonly("connected", &LoadInfo::connected, DocIterator::load_connected.c_str())
        .def_readonly("bus_id", &LoadInfo::bus_id, DocIterator::load_bus_id.c_str())
        .def_readonly("target_p_mw", &LoadInfo::target_p_mw, DocIterator::load_target_p_mw.c_str())
        .def_readonly("target_q_mvar", &LoadInfo::target_q_mvar, DocIterator::load_target_q_mvar.c_str())
        .def_readonly("can_join_slack", &LoadInfo::can_join_slack, DocIterator::can_join_slack.c_str())
        .def_readonly("slack_weight", &LoadInfo::slack_weight, DocIterator::slack_weight.c_str())
        .def_readonly("slack_status", &LoadInfo::slack_status, DocIterator::slack_status.c_str())
        .def_readonly("is_slack", &LoadInfo::is_slack, DocIterator::is_slack.c_str())
        .def_readonly("has_res", &LoadInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p_mw", &LoadInfo::res_p_mw, DocIterator::res_p_mw.c_str())
        .def_readonly("res_q_mvar", &LoadInfo::res_q_mvar, DocIterator::res_q_mvar.c_str())
        .def_readonly("res_theta_deg", &LoadInfo::res_theta_deg, DocIterator::res_theta_deg.c_str())
        .def_readonly("res_v_kv", &LoadInfo::res_v_kv, DocIterator::res_v_kv.c_str())
        .def_readonly("res_slack_status", &LoadInfo::res_slack_status, DocIterator::res_slack_status.c_str())
        .def_readonly("voltage_level_id", &LoadInfo::sub_id, DocIterator::load_sub_id.c_str());

    // storage units share the LoadContainer / LoadInfo documentation (they are PQ
    // injections in the load convention) but are exposed as their own type.
    auto storage_cls = py::class_<StorageContainer>(m, "StorageContainer", DocIterator::LoadContainer.c_str())
        .def("__len__", [](const StorageContainer & data) { return data.nb(); })
        .def("__getitem__", [](const StorageContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const StorageContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def("get_bus_id", &StorageContainer::get_bus_id_numpy, DocIterator::get_bus_id.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_voltage_control_status", &StorageContainer::get_res_voltage_control_status, DocIterator::get_res_voltage_control_status.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_slack_status", &StorageContainer::get_res_slack_status, DocIterator::get_res_slack_status.c_str(), py::return_value_policy::reference_internal);
    add_pickle(storage_cls, "StorageContainer");
    add_binary_serialization(storage_cls);

    py::class_<StorageInfo>(m, "StorageInfo", DocIterator::LoadInfo.c_str())
        .def_readonly("id", &StorageInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &StorageInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &StorageInfo::sub_id, DocIterator::storage_sub_id.c_str())
        .def_readonly("node_id", &StorageInfo::node_id, DocIterator::node_id.c_str())
        .def_readonly("pos_topo_vect", &StorageInfo::pos_topo_vect, DocIterator::storage_pos_topo_vect.c_str())
        .def_readonly("connected", &StorageInfo::connected, DocIterator::storage_connected.c_str())
        .def_readonly("bus_id", &StorageInfo::bus_id, DocIterator::storage_bus_id.c_str())
        .def_readonly("target_p_mw", &StorageInfo::target_p_mw, DocIterator::storage_target_p_mw.c_str())
        .def_readonly("target_q_mvar", &StorageInfo::target_q_mvar, DocIterator::storage_target_q_mvar.c_str())
        .def_readonly("voltage_regulator_on", &StorageInfo::voltage_regulator_on, DocIterator::storage_voltage_regulator_on.c_str())
        .def_readonly("voltage_regulator_state", &StorageInfo::voltage_regulator_state, DocIterator::voltage_regulator_state.c_str())
        .def_readonly("regulated_type", &StorageInfo::regulated_type, DocIterator::regulated_type.c_str())
        .def_readonly("regulated_id", &StorageInfo::regulated_id, DocIterator::regulated_id.c_str())
        .def_readonly("target_vm_pu", &StorageInfo::target_vm_pu, DocIterator::storage_target_vm_pu.c_str())
        .def_readonly("min_q_mvar", &StorageInfo::min_q_mvar, DocIterator::storage_min_q_mvar.c_str())
        .def_readonly("max_q_mvar", &StorageInfo::max_q_mvar, DocIterator::storage_max_q_mvar.c_str())
        .def_readonly("min_p_mw", &StorageInfo::min_p_mw, DocIterator::storage_min_p_mw.c_str())
        .def_readonly("max_p_mw", &StorageInfo::max_p_mw, DocIterator::storage_max_p_mw.c_str())
        .def_readonly("regulated_bus_id", &StorageInfo::regulated_bus_id, DocIterator::storage_regulated_bus_id.c_str())
        .def_readonly("is_slack", &StorageInfo::is_slack, DocIterator::storage_is_slack.c_str())
        .def_readonly("can_join_slack", &StorageInfo::can_join_slack, DocIterator::can_join_slack.c_str())
        .def_readonly("slack_weight", &StorageInfo::slack_weight, DocIterator::storage_slack_weight.c_str())
        .def_readonly("slack_status", &StorageInfo::slack_status, DocIterator::slack_status.c_str())
        .def_readonly("has_res", &StorageInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p_mw", &StorageInfo::res_p_mw, DocIterator::res_p_mw.c_str())
        .def_readonly("res_q_mvar", &StorageInfo::res_q_mvar, DocIterator::res_q_mvar.c_str())
        .def_readonly("res_theta_deg", &StorageInfo::res_theta_deg, DocIterator::res_theta_deg.c_str())
        .def_readonly("res_v_kv", &StorageInfo::res_v_kv, DocIterator::res_v_kv.c_str())
        .def_readonly("res_voltage_control_status", &StorageInfo::res_voltage_control_status, DocIterator::res_voltage_control_status.c_str())
        .def_readonly("res_slack_status", &StorageInfo::res_slack_status, DocIterator::res_slack_status.c_str())
        .def_readonly("voltage_level_id", &StorageInfo::sub_id, DocIterator::storage_sub_id.c_str());

    auto shunt_cls = py::class_<ShuntContainer>(m, "ShuntContainer", DocIterator::ShuntContainer.c_str())
        .def("__len__", [](const ShuntContainer & data) { return data.nb(); })
        .def("__getitem__", [](const ShuntContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const ShuntContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def("get_bus_id", &ShuntContainer::get_bus_id_numpy, DocIterator::get_bus_id.c_str(), py::return_value_policy::reference_internal);
    add_pickle(shunt_cls, "ShuntContainer");
    add_binary_serialization(shunt_cls);

    py::enum_<RegulationMode>(m, "RegulationMode",
        "What a discrete control (a transformer's tap changer, a shunt's sections) regulates; the "
        "unit of its target and deadband follows.")
        .value("FIXED", RegulationMode::FIXED, "Nothing: the position only moves when someone moves it.")
        .value("VOLTAGE", RegulationMode::VOLTAGE,
               "The voltage of a bus, target and deadband in pu of its nominal voltage.")
        .value("REACTIVE_POWER", RegulationMode::REACTIVE_POWER,
               "The reactive power through one side of the branch, MVar.")
        .value("CURRENT_LIMITER", RegulationMode::CURRENT_LIMITER,
               "The current through one side of the branch kept below the target, A.")
        .value("ACTIVE_POWER", RegulationMode::ACTIVE_POWER, "The active power through one side of the branch, MW.");

    py::class_<ShuntInfo>(m, "ShuntInfo", DocIterator::ShuntInfo.c_str())
        .def_readonly("id", &ShuntInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &ShuntInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &ShuntInfo::sub_id, DocIterator::shunt_sub_id.c_str())
        .def_readonly("node_id", &ShuntInfo::node_id, DocIterator::node_id.c_str())
        .def_readonly("pos_topo_vect", &ShuntInfo::pos_topo_vect, DocIterator::shunt_pos_topo_vect.c_str())
        .def_readonly("connected", &ShuntInfo::connected, DocIterator::shunt_connected.c_str())
        .def_readonly("bus_id", &ShuntInfo::bus_id, DocIterator::shunt_bus_id.c_str())
        .def_readonly("target_p_mw", &ShuntInfo::target_p_mw, DocIterator::shunt_target_p_mw.c_str())
        .def_readonly("target_q_mvar", &ShuntInfo::target_q_mvar, DocIterator::shunt_target_q_mvar.c_str())
        .def_readonly("has_res", &ShuntInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p_mw", &ShuntInfo::res_p_mw, DocIterator::res_p_mw.c_str())
        .def_readonly("res_q_mvar", &ShuntInfo::res_q_mvar, DocIterator::res_q_mvar.c_str())
        .def_readonly("res_theta_deg", &ShuntInfo::res_theta_deg, DocIterator::res_theta_deg.c_str())
        .def_readonly("res_v_kv", &ShuntInfo::res_v_kv, DocIterator::res_v_kv.c_str())
        .def_readonly("voltage_level_id", &ShuntInfo::sub_id, DocIterator::shunt_sub_id.c_str())
        .def_readonly("has_sections", &ShuntInfo::has_sections,
             "Whether it has sections (LSGrid.set_shunt_sections); the next fields are meaningless otherwise.")
        .def_readonly("section_count", &ShuntInfo::section_count, "The number of sections on.")
        .def_readonly("max_section_count", &ShuntInfo::max_section_count, "Its number of sections.")
        .def_readonly("min_section_count", &ShuntInfo::min_section_count,
             "The fewest sections the ShuntVoltageControl outer loop may leave on.")
        .def_readonly("regulating", &ShuntInfo::regulating,
             "Whether its sections regulate a voltage (LSGrid.set_shunt_section_regulation).")
        .def_readonly("target_vm_pu", &ShuntInfo::target_vm_pu,
             "The voltage they regulate, in pu of the regulated bus' nominal voltage.")
        .def_readonly("target_deadband_pu", &ShuntInfo::target_deadband_pu, "Its deadband, in the same pu.")
        .def_readonly("voltage_regulator_state", &ShuntInfo::voltage_regulator_state, DocIterator::voltage_regulator_state.c_str())
        .def_readonly("regulated_type", &ShuntInfo::regulated_type, DocIterator::regulated_type.c_str())
        .def_readonly("regulated_id", &ShuntInfo::regulated_id, DocIterator::regulated_id.c_str())
        .def_readonly("regulated_bus", &ShuntInfo::regulated_bus,
             "The grid bus of what they regulate, -1 for none. Read only: it follows from regulated_type / regulated_id.")
        .def_readonly("res_section_count", &ShuntInfo::res_section_count,
             "Its section count in the last results: the input one unless an outer loop (ShuntVoltageControl) "
             "switched it, the flows being those at that count.");

    auto trafo_cls = py::class_<TrafoContainer>(m, "TrafoContainer", DocIterator::TrafoContainer.c_str())
        .def("__len__", [](const TrafoContainer & data) { return data.nb(); })
        .def("__getitem__", [](const TrafoContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const TrafoContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def_property_readonly("ignore_tap_side_for_shift", &TrafoContainer::ignore_tap_side_for_shift,
            R"mydelimiter(
            Whether ignore the tap side is ignored when using the
            'shift' attribute (should be True for pandapower,
            where it is ignored and False otherwise).)mydelimiter")
        .def("get_bus_id_side_1", &TrafoContainer::get_bus_id_side_1_numpy, DocIterator::get_bus_id_side_1.c_str(), py::return_value_policy::reference_internal)
        .def("get_bus_id_side_2", &TrafoContainer::get_bus_id_side_2_numpy, DocIterator::get_bus_id_side_2.c_str(), py::return_value_policy::reference_internal)
        .def("get_yac_eff_11", [](const TrafoContainer & t) -> Eigen::Ref<const CplxVect> { return t.yac_eff_11(); }, DocIterator::get_yac_eff_11.c_str(), py::return_value_policy::reference_internal)
        .def("get_yac_eff_12", [](const TrafoContainer & t) -> Eigen::Ref<const CplxVect> { return t.yac_eff_12(); }, DocIterator::get_yac_eff_12.c_str(), py::return_value_policy::reference_internal)
        .def("get_yac_eff_21", [](const TrafoContainer & t) -> Eigen::Ref<const CplxVect> { return t.yac_eff_21(); }, DocIterator::get_yac_eff_21.c_str(), py::return_value_policy::reference_internal)
        .def("get_yac_eff_22", [](const TrafoContainer & t) -> Eigen::Ref<const CplxVect> { return t.yac_eff_22(); }, DocIterator::get_yac_eff_22.c_str(), py::return_value_policy::reference_internal)
        // the neutral values the tap changers and the shift-dependent impedance apply to: what
        // makes two transformers the same, whatever their taps (r_pu, x_pu... are at the taps)
        .def("get_neutral_r_pu", [](const TrafoContainer & t) -> Eigen::Ref<const RealVect> { return t.get_base_r(); },
             "The neutral resistance of each transformer, pu: before its tap changers and its shift-dependent correction (``r_pu`` is at its taps).",
             py::return_value_policy::reference_internal)
        .def("get_neutral_x_pu", [](const TrafoContainer & t) -> Eigen::Ref<const RealVect> { return t.get_base_x(); },
             "The neutral reactance of each transformer, pu (see ``get_neutral_r_pu``).", py::return_value_policy::reference_internal)
        .def("get_neutral_h1_pu", [](const TrafoContainer & t) -> Eigen::Ref<const CplxVect> { return t.get_base_h1(); },
             "The neutral shunt admittance on side 1 of each transformer, pu (see ``get_neutral_r_pu``).", py::return_value_policy::reference_internal)
        .def("get_neutral_h2_pu", [](const TrafoContainer & t) -> Eigen::Ref<const CplxVect> { return t.get_base_h2(); },
             "The neutral shunt admittance on side 2 of each transformer, pu (see ``get_neutral_r_pu``).", py::return_value_policy::reference_internal)
        .def("get_neutral_ratio", [](const TrafoContainer & t) -> Eigen::Ref<const RealVect> { return t.get_base_ratio(); },
             "The ratio of each transformer with no tap changer step (``ratio`` is at its taps).", py::return_value_policy::reference_internal)
        .def_property_readonly("shift_dependent_rx", &TrafoContainer::get_shift_dependent_rx,
             "Whether the impedance of a phase shifter follows its shift (see ``LSGrid.set_shift_dependent_rx``).")
        .def("get_rx_correction", [](const TrafoContainer & t, int trafo_id) {
                if(trafo_id < 0 || trafo_id >= static_cast<int>(t.nb())) throw std::out_of_range("TrafoContainer.get_rx_correction: no such transformer.");
                const auto & a = t.get_rx_corr_alpha(trafo_id);
                const auto & p = t.get_rx_corr_pct(trafo_id);
                return py::make_tuple(RealVect(Eigen::Map<const RealVect>(a.data(), static_cast<Eigen::Index>(a.size()))),
                                      RealVect(Eigen::Map<const RealVect>(p.data(), static_cast<Eigen::Index>(p.size()))));
             }, py::arg("trafo_id"),
             "The shift-dependent correction of a transformer's impedance: (shift points in rad, correction in percent), empty when it has none.")
        .def("get_tap_table", [](const TrafoContainer & t, int trafo_id, bool phase) -> py::object {
                if(trafo_id < 0 || trafo_id >= static_cast<int>(t.nb())) throw std::out_of_range("TrafoContainer.get_tap_table: no such transformer.");
                const TapChangers & taps = t.get_tap_changers(phase);
                if(!taps.has(trafo_id)) return py::none();
                const int low = taps.low_tap(trafo_id), high = taps.high_tap(trafo_id);
                RealMat table(high - low + 1, 6);
                for(int pos = low; pos <= high; ++pos){
                    const int row = pos - low;
                    table(row, 0) = taps.rho_at(trafo_id, pos);
                    table(row, 1) = taps.alpha_at(trafo_id, pos);
                    table(row, 2) = taps.r_factor_at(trafo_id, pos);
                    table(row, 3) = taps.x_factor_at(trafo_id, pos);
                    table(row, 4) = taps.g_factor_at(trafo_id, pos);
                    table(row, 5) = taps.b_factor_at(trafo_id, pos);
                }
                return py::make_tuple(low, table);
             }, py::arg("trafo_id"), py::arg("phase"),
             "The ratio (``phase=False``) or phase (``phase=True``) tap table of a transformer: ``None`` when it has none, "
             "else (its lowest position, one row per position: ratio, shift in rad, then the factors on r, x, g and b).");
    add_pickle(trafo_cls, "TrafoContainer");
    add_binary_serialization(trafo_cls);

    py::class_<TrafoInfo>(m, "TrafoInfo", DocIterator::TrafoInfo.c_str())
        .def_readonly("id", &TrafoInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &TrafoInfo::name, DocIterator::name.c_str())
        .def_readonly("sub1_id", &TrafoInfo::sub_1_id, DocIterator::trafo_sub1_id.c_str())
        .def_readonly("sub2_id", &TrafoInfo::sub_2_id, DocIterator::trafo_sub2_id.c_str())
        .def_readonly("node1_id", &TrafoInfo::node_1_id, DocIterator::node1_id.c_str())
        .def_readonly("node2_id", &TrafoInfo::node_2_id, DocIterator::node2_id.c_str())
        .def_readonly("pos1_topo_vect", &TrafoInfo::pos_1_topo_vect, DocIterator::trafo_pos1_topo_vect.c_str())
        .def_readonly("pos2_topo_vect", &TrafoInfo::pos_2_topo_vect, DocIterator::trafo_pos2_topo_vect.c_str())
        .def_readonly("connected_global", &TrafoInfo::connected_global, DocIterator::trafo_connected_global.c_str())
        .def_readonly("connected1", &TrafoInfo::connected_1, DocIterator::trafo_connected1.c_str())
        .def_readonly("connected2", &TrafoInfo::connected_2, DocIterator::trafo_connected2.c_str())
        .def_readonly("bus1_id", &TrafoInfo::bus_1_id, DocIterator::bus_hv_id.c_str())
        .def_readonly("bus2_id", &TrafoInfo::bus_2_id, DocIterator::bus_lv_id.c_str())
        .def_readonly("r_pu", &TrafoInfo::r_pu, DocIterator::r_pu.c_str())
        .def_readonly("x_pu", &TrafoInfo::x_pu, DocIterator::x_pu.c_str())
        .def_readonly("h1_pu", &TrafoInfo::h1_pu, DocIterator::h_pu.c_str())
        .def_readonly("h2_pu", &TrafoInfo::h2_pu, DocIterator::h_pu.c_str())
        .def_readonly("is_tap_side_1", &TrafoInfo::is_tap_side1, DocIterator::is_tap_hv_side.c_str())
        .def_readonly("ratio", &TrafoInfo::ratio, DocIterator::ratio.c_str())
        .def_readonly("shift_rad", &TrafoInfo::shift_rad, DocIterator::shift_rad.c_str())
        .def_readonly("has_ratio_tap_changer", &TrafoInfo::has_ratio_tap_changer,
             "Whether it has a ratio tap changer (LSGrid.set_trafo_ratio_tap_changer); its tap fields are "
             "meaningless otherwise.")
        .def_readonly("ratio_tap_position", &TrafoInfo::ratio_tap_position, "Its ratio tap changer's position.")
        .def_readonly("ratio_low_tap", &TrafoInfo::ratio_low_tap, "Its lowest position.")
        .def_readonly("ratio_high_tap", &TrafoInfo::ratio_high_tap, "Its highest position.")
        .def_readonly("ratio_regulation_mode", &TrafoInfo::ratio_regulation_mode,
             "What it regulates (RegulationMode.VOLTAGE once LSGrid.set_trafo_ratio_tap_regulation was called).")
        .def_readonly("ratio_regulating", &TrafoInfo::ratio_regulating, "Whether it regulates.")
        .def_readonly("ratio_target", &TrafoInfo::ratio_target,
             "The voltage it regulates, in pu of the regulated bus' nominal voltage.")
        .def_readonly("ratio_deadband", &TrafoInfo::ratio_deadband, "Its deadband, in the same pu.")
        .def_readonly("ratio_voltage_regulator_state", &TrafoInfo::ratio_voltage_regulator_state, DocIterator::voltage_regulator_state.c_str())
        .def_readonly("ratio_regulated_type", &TrafoInfo::ratio_regulated_type, DocIterator::regulated_type.c_str())
        .def_readonly("ratio_regulated_id", &TrafoInfo::ratio_regulated_id, DocIterator::regulated_id.c_str())
        .def_readonly("ratio_regulated", &TrafoInfo::ratio_regulated,
             "The grid bus of what it regulates, -1 for none. Read only: it follows from ratio_regulated_type / ratio_regulated_id.")
        .def_readonly("has_phase_tap_changer", &TrafoInfo::has_phase_tap_changer,
             "Whether it has a phase tap changer (LSGrid.set_trafo_phase_tap_changer); its tap fields are "
             "meaningless otherwise.")
        .def_readonly("phase_tap_position", &TrafoInfo::phase_tap_position, "Its phase tap changer's position.")
        .def_readonly("phase_low_tap", &TrafoInfo::phase_low_tap, "Its lowest position.")
        .def_readonly("phase_high_tap", &TrafoInfo::phase_high_tap, "Its highest position.")
        .def_readonly("phase_regulation_mode", &TrafoInfo::phase_regulation_mode,
             "What it regulates: RegulationMode.FIXED, ACTIVE_POWER or CURRENT_LIMITER.")
        .def_readonly("phase_regulating", &TrafoInfo::phase_regulating, "Whether it regulates.")
        .def_readonly("phase_target", &TrafoInfo::phase_target,
             "Its target: MW for ACTIVE_POWER, A for CURRENT_LIMITER.")
        .def_readonly("phase_deadband", &TrafoInfo::phase_deadband, "Its deadband, in the same unit.")
        .def_readonly("phase_regulated", &TrafoInfo::phase_regulated,
             "The side of the transformer (1 or 2) whose flow it regulates.")
        .def_readonly("res_ratio_tap_position", &TrafoInfo::res_ratio_tap_position,
             "Its ratio tap changer's position in the last results: the input one unless an outer "
             "loop (TransformerVoltageControl) moved it, the flows being those at that position.")
        .def_readonly("res_phase_tap_position", &TrafoInfo::res_phase_tap_position,
             "Its phase tap changer's position in the last results: the input one unless an outer "
             "loop (PhaseControl) moved it, the flows being those at that position.")
        .def_readonly("has_res", &TrafoInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p1_mw", &TrafoInfo::res_p1_mw, DocIterator::res_p_hv_mw.c_str())
        .def_readonly("res_q1_mvar", &TrafoInfo::res_q1_mvar, DocIterator::res_q_hv_mvar.c_str())
        .def_readonly("res_v1_kv", &TrafoInfo::res_v1_kv, DocIterator::res_v_hv_kv.c_str())
        .def_readonly("res_a1_ka", &TrafoInfo::res_a1_ka, DocIterator::res_a_hv_ka.c_str())
        .def_readonly("res_p2_mw", &TrafoInfo::res_p2_mw, DocIterator::res_p_lv_mw.c_str())
        .def_readonly("res_q2_mvar", &TrafoInfo::res_q2_mvar, DocIterator::res_q_lv_mvar.c_str())
        .def_readonly("res_v2_kv", &TrafoInfo::res_v2_kv, DocIterator::res_v_lv_kv.c_str())
        .def_readonly("res_a2_ka", &TrafoInfo::res_a2_ka, DocIterator::res_a_lv_ka.c_str())
        .def_readonly("limit_a1_ka", &TrafoInfo::limit_a1_ka, "Current limit, hv side, in kA (NaN if not set, see `LSGrid.set_trafo_current_limit_side1`).")
        .def_readonly("limit_a2_ka", &TrafoInfo::limit_a2_ka, "Current limit, lv side, in kA (NaN if not set, see `LSGrid.set_trafo_current_limit_side2`).")
        .def_readonly("res_theta1_deg", &TrafoInfo::res_theta1_deg, DocIterator::res_theta_hv_deg.c_str())
        .def_readonly("res_theta2_deg", &TrafoInfo::res_theta2_deg, DocIterator::res_theta_lv_deg.c_str())
        .def_readonly("yac_11", &TrafoInfo::yac_11, DocIterator::yac_11.c_str())
        .def_readonly("yac_12", &TrafoInfo::yac_12, DocIterator::yac_12.c_str())
        .def_readonly("yac_21", &TrafoInfo::yac_21, DocIterator::yac_21.c_str())
        .def_readonly("yac_22", &TrafoInfo::yac_22, DocIterator::yac_22.c_str())
        .def_readonly("yac_eff_11", &TrafoInfo::yac_eff_11, DocIterator::yac_eff_11.c_str())
        .def_readonly("yac_eff_12", &TrafoInfo::yac_eff_12, DocIterator::yac_eff_12.c_str())
        .def_readonly("yac_eff_21", &TrafoInfo::yac_eff_21, DocIterator::yac_eff_21.c_str())
        .def_readonly("yac_eff_22", &TrafoInfo::yac_eff_22, DocIterator::yac_eff_22.c_str())
        .def_readonly("ydc_11", &TrafoInfo::ydc_11, DocIterator::ydc_11.c_str())
        .def_readonly("ydc_12", &TrafoInfo::ydc_12, DocIterator::ydc_12.c_str())
        .def_readonly("ydc_21", &TrafoInfo::ydc_21, DocIterator::ydc_21.c_str())
        .def_readonly("ydc_22", &TrafoInfo::ydc_22, DocIterator::ydc_22.c_str())
        .def_readonly("voltage_level1_id", &TrafoInfo::sub_1_id, DocIterator::trafo_sub1_id.c_str())
        .def_readonly("voltage_level2_id", &TrafoInfo::sub_2_id, DocIterator::trafo_sub2_id.c_str());

    auto line_cls = py::class_<LineContainer>(m, "LineContainer", DocIterator::LineContainer.c_str())
        .def("__len__", [](const LineContainer & data) { return data.nb(); })
        .def("__getitem__", [](const LineContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const LineContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def("get_bus_id_side_1", &LineContainer::get_bus_id_side_1_numpy, DocIterator::get_bus_id_side_1.c_str(), py::return_value_policy::reference_internal)
        .def("get_bus_id_side_2", &LineContainer::get_bus_id_side_2_numpy, DocIterator::get_bus_id_side_2.c_str(), py::return_value_policy::reference_internal)
        .def("get_yac_eff_11", [](const LineContainer & l) -> Eigen::Ref<const CplxVect> { return l.yac_eff_11(); }, DocIterator::get_yac_eff_11.c_str(), py::return_value_policy::reference_internal)
        .def("get_yac_eff_12", [](const LineContainer & l) -> Eigen::Ref<const CplxVect> { return l.yac_eff_12(); }, DocIterator::get_yac_eff_12.c_str(), py::return_value_policy::reference_internal)
        .def("get_yac_eff_21", [](const LineContainer & l) -> Eigen::Ref<const CplxVect> { return l.yac_eff_21(); }, DocIterator::get_yac_eff_21.c_str(), py::return_value_policy::reference_internal)
        .def("get_yac_eff_22", [](const LineContainer & l) -> Eigen::Ref<const CplxVect> { return l.yac_eff_22(); }, DocIterator::get_yac_eff_22.c_str(), py::return_value_policy::reference_internal);
    add_pickle(line_cls, "LineContainer");
    add_binary_serialization(line_cls);

    py::class_<LineInfo>(m, "LineInfo", DocIterator::LineInfo.c_str())
        .def_readonly("id", &LineInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &LineInfo::name, DocIterator::name.c_str())
        .def_readonly("sub1_id", &LineInfo::sub_1_id, DocIterator::line_sub1_id.c_str())
        .def_readonly("sub2_id", &LineInfo::sub_2_id, DocIterator::line_sub2_id.c_str())
        .def_readonly("node1_id", &LineInfo::node_1_id, DocIterator::node1_id.c_str())
        .def_readonly("node2_id", &LineInfo::node_2_id, DocIterator::node2_id.c_str())
        .def_readonly("pos1_topo_vect", &LineInfo::pos_1_topo_vect, DocIterator::line_pos1_topo_vect.c_str())
        .def_readonly("pos2_topo_vect", &LineInfo::pos_2_topo_vect, DocIterator::line_pos2_topo_vect.c_str())
        .def_readonly("connected_global", &LineInfo::connected_global, DocIterator::line_connected_global.c_str())
        .def_readonly("connected1", &LineInfo::connected_1, DocIterator::line_connected1.c_str())
        .def_readonly("connected2", &LineInfo::connected_2, DocIterator::line_connected2.c_str())
        .def_readonly("bus1_id", &LineInfo::bus_1_id, DocIterator::line_bus1_id.c_str())
        .def_readonly("bus2_id", &LineInfo::bus_2_id, DocIterator::line_bus2_id.c_str())
        .def_readonly("r_pu", &LineInfo::r_pu, DocIterator::r_pu.c_str())
        .def_readonly("x_pu", &LineInfo::x_pu, DocIterator::x_pu.c_str())
        .def_readonly("h1_pu", &LineInfo::h1_pu, DocIterator::h_pu.c_str())
        .def_readonly("h2_pu", &LineInfo::h2_pu, DocIterator::h_pu.c_str())
        .def_readonly("has_res", &LineInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p1_mw", &LineInfo::res_p1_mw, DocIterator::res_p_1_mw.c_str())
        .def_readonly("res_q1_mvar", &LineInfo::res_q1_mvar, DocIterator::res_q_1_mvar.c_str())
        .def_readonly("res_v1_kv", &LineInfo::res_v1_kv, DocIterator::res_v_1_kv.c_str())
        .def_readonly("res_a1_ka", &LineInfo::res_a1_ka, DocIterator::res_a_1_ka.c_str())
        .def_readonly("res_p2_mw", &LineInfo::res_p2_mw, DocIterator::res_p_2_mw.c_str())
        .def_readonly("res_q2_mvar", &LineInfo::res_q2_mvar, DocIterator::res_q_2_mvar.c_str())
        .def_readonly("res_v2_kv", &LineInfo::res_v2_kv, DocIterator::res_v_2_kv.c_str())
        .def_readonly("res_a2_ka", &LineInfo::res_a2_ka, DocIterator::res_a_2_ka.c_str())
        .def_readonly("limit_a1_ka", &LineInfo::limit_a1_ka, "Current limit, origin side, in kA (NaN if not set, see `LSGrid.set_line_current_limit_side1`).")
        .def_readonly("limit_a2_ka", &LineInfo::limit_a2_ka, "Current limit, extremity side, in kA (NaN if not set, see `LSGrid.set_line_current_limit_side2`).")
        .def_readonly("res_theta1_deg", &LineInfo::res_theta1_deg, DocIterator::res_theta_1_deg.c_str())
        .def_readonly("res_theta2_deg", &LineInfo::res_theta2_deg, DocIterator::res_theta_2_deg.c_str())
        .def_readonly("yac_11", &LineInfo::yac_11, DocIterator::yac_11.c_str())
        .def_readonly("yac_12", &LineInfo::yac_12, DocIterator::yac_12.c_str())
        .def_readonly("yac_21", &LineInfo::yac_21, DocIterator::yac_21.c_str())
        .def_readonly("yac_22", &LineInfo::yac_22, DocIterator::yac_22.c_str())
        .def_readonly("yac_eff_11", &LineInfo::yac_eff_11, DocIterator::yac_eff_11.c_str())
        .def_readonly("yac_eff_12", &LineInfo::yac_eff_12, DocIterator::yac_eff_12.c_str())
        .def_readonly("yac_eff_21", &LineInfo::yac_eff_21, DocIterator::yac_eff_21.c_str())
        .def_readonly("yac_eff_22", &LineInfo::yac_eff_22, DocIterator::yac_eff_22.c_str())
        .def_readonly("ydc_11", &LineInfo::ydc_11, DocIterator::ydc_11.c_str())
        .def_readonly("ydc_12", &LineInfo::ydc_12, DocIterator::ydc_12.c_str())
        .def_readonly("ydc_21", &LineInfo::ydc_21, DocIterator::ydc_21.c_str())
        .def_readonly("ydc_22", &LineInfo::ydc_22, DocIterator::ydc_22.c_str())
        .def_readonly("voltage_level1_id", &LineInfo::sub_1_id, DocIterator::line_sub1_id.c_str())
        .def_readonly("voltage_level2_id", &LineInfo::sub_2_id, DocIterator::line_sub2_id.c_str());

    auto cs_info_cls = py::class_<ConverterStationInfo>(m, "ConverterStationInfo", DocIterator::ConverterStationInfo.c_str());
    // exposed (also) so TestSerializedEnumValues can pin the integer values,
    // which are serialized verbatim in binary files and pickles
    py::enum_<ConverterStationContainer::ConverterType>(cs_info_cls, "ConverterType", "Type of an hvdc converter station")
        .value("VSC", ConverterStationContainer::ConverterType::VSC)
        .value("LCC", ConverterStationContainer::ConverterType::LCC);
    cs_info_cls
        .def_readonly("id", &ConverterStationInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &ConverterStationInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &ConverterStationInfo::sub_id, DocIterator::sub_id.c_str())
        .def_readonly("node_id", &ConverterStationInfo::node_id, DocIterator::node_id.c_str())
        .def_readonly("pos_topo_vect", &ConverterStationInfo::pos_topo_vect, DocIterator::pos_topo_vect.c_str())
        .def_readonly("connected", &ConverterStationInfo::connected, DocIterator::connected.c_str())
        .def_readonly("bus_id", &ConverterStationInfo::bus_id, DocIterator::bus_id.c_str())
        .def_readonly("converter_type", &ConverterStationInfo::converter_type, DocIterator::converter_type.c_str())
        .def_readonly("loss_factor", &ConverterStationInfo::loss_factor, DocIterator::loss_factor.c_str())
        .def_readonly("voltage_regulator_on", &ConverterStationInfo::voltage_regulator_on, DocIterator::voltage_regulator_on.c_str())
        .def_readonly("voltage_regulator_state", &ConverterStationInfo::voltage_regulator_state, DocIterator::voltage_regulator_state.c_str())
        .def_readonly("regulated_type", &ConverterStationInfo::regulated_type, DocIterator::regulated_type.c_str())
        .def_readonly("regulated_id", &ConverterStationInfo::regulated_id, DocIterator::regulated_id.c_str())
        .def_readonly("regulated_bus_id", &ConverterStationInfo::regulated_bus_id, DocIterator::storage_regulated_bus_id.c_str())
        .def_readonly("target_p_mw", &ConverterStationInfo::target_p_mw, DocIterator::target_p_mw.c_str())
        .def_readonly("target_vm_pu", &ConverterStationInfo::target_vm_pu, DocIterator::target_vm_pu.c_str())
        .def_readonly("target_q_mvar", &ConverterStationInfo::target_q_mvar, DocIterator::target_q_mvar.c_str())
        .def_readonly("min_q_mvar", &ConverterStationInfo::min_q_mvar, DocIterator::min_q_mvar.c_str())
        .def_readonly("max_q_mvar", &ConverterStationInfo::max_q_mvar, DocIterator::max_q_mvar.c_str())
        .def_readonly("power_factor", &ConverterStationInfo::power_factor, DocIterator::power_factor.c_str())
        .def_readonly("can_be_pv", &ConverterStationInfo::can_be_pv,
                      "Whether this VSC station is one an outer loop froze at a reactive limit (see LSGrid.set_hvdc_can_be_pv); False by default, never read by a powerflow.")
        .def_readonly("has_res", &ConverterStationInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p_mw", &ConverterStationInfo::res_p_mw, DocIterator::res_p_mw.c_str())
        .def_readonly("res_q_mvar", &ConverterStationInfo::res_q_mvar, DocIterator::res_q_mvar.c_str())
        .def_readonly("res_theta_deg", &ConverterStationInfo::res_theta_deg, DocIterator::res_theta_deg.c_str())
        .def_readonly("res_v_kv", &ConverterStationInfo::res_v_kv, DocIterator::res_v_kv.c_str())
        .def_readonly("res_voltage_control_status", &ConverterStationInfo::res_voltage_control_status, DocIterator::res_voltage_control_status.c_str())
        .def_readonly("voltage_level_id", &ConverterStationInfo::sub_id, DocIterator::sub_id.c_str());

    auto dcline_cls = py::class_<HvdcLineContainer>(m, "HvdcLineContainer", DocIterator::DCLineContainer.c_str())
        .def("__len__", [](const HvdcLineContainer & data) { return data.nb(); })
        .def("__getitem__", [](const HvdcLineContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const HvdcLineContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>())
        .def("get_bus_id_side_1", &HvdcLineContainer::get_bus_id_side_1_numpy, DocIterator::get_bus_id_side_1.c_str(), py::return_value_policy::reference_internal)
        .def("get_bus_id_side_2", &HvdcLineContainer::get_bus_id_side_2_numpy, DocIterator::get_bus_id_side_2.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_status_droop", &HvdcLineContainer::get_res_status_droop, DocIterator::get_res_status_droop.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_voltage_control_status_side_1", &HvdcLineContainer::get_res_voltage_control_status_side_1,
             DocIterator::get_res_voltage_control_status_side_1.c_str(), py::return_value_policy::reference_internal)
        .def("get_res_voltage_control_status_side_2", &HvdcLineContainer::get_res_voltage_control_status_side_2,
             DocIterator::get_res_voltage_control_status_side_2.c_str(), py::return_value_policy::reference_internal);
    add_pickle(dcline_cls, "HvdcLineContainer");
    add_binary_serialization(dcline_cls);
    // exposed (also) so TestSerializedEnumValues can pin the integer values,
    // which are serialized verbatim in binary files and pickles
    py::enum_<HvdcLineContainer::ConvertersMode>(dcline_cls, "ConvertersMode", "Which side of an hvdc line is the rectifier (the other being the inverter)")
        .value("SIDE_1_RECTIFIER", HvdcLineContainer::ConvertersMode::SIDE_1_RECTIFIER)
        .value("SIDE_2_RECTIFIER", HvdcLineContainer::ConvertersMode::SIDE_2_RECTIFIER);

    py::class_<HvdcLineInfo>(m, "HvdcLineInfo", DocIterator::DCLineInfo.c_str())
        .def_readonly("id", &HvdcLineInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &HvdcLineInfo::name, DocIterator::name.c_str())
        .def_readonly("sub1_id", &HvdcLineInfo::sub_1_id, DocIterator::hvdc_sub1_id.c_str())
        .def_readonly("sub2_id", &HvdcLineInfo::sub_2_id, DocIterator::hvdc_sub2_id.c_str())
        .def_readonly("node1_id", &HvdcLineInfo::node_1_id, DocIterator::node1_id.c_str())
        .def_readonly("node2_id", &HvdcLineInfo::node_2_id, DocIterator::node2_id.c_str())
        .def_readonly("pos1_topo_vect", &HvdcLineInfo::pos_1_topo_vect, DocIterator::hvdc_pos1_topo_vect.c_str())
        .def_readonly("pos2_topo_vect", &HvdcLineInfo::pos_2_topo_vect, DocIterator::hvdc_pos2_topo_vect.c_str())
        .def_readonly("connected_global", &HvdcLineInfo::connected_global, DocIterator::hvdc_connected_global.c_str())
        .def_readonly("connected1", &HvdcLineInfo::connected_1, DocIterator::hvdc_connected1.c_str())
        .def_readonly("connected2", &HvdcLineInfo::connected_2, DocIterator::hvdc_connected2.c_str())
        .def_readonly("bus1_id", &HvdcLineInfo::bus_1_id, DocIterator::hvdc_bus1_id.c_str())
        .def_readonly("bus2_id", &HvdcLineInfo::bus_2_id, DocIterator::hvdc_bus2_id.c_str())
        .def_readonly("target_p1_mw", &HvdcLineInfo::target_p_1_mw, DocIterator::target_p_1_mw_dcline.c_str())
        .def_readonly("p2_mw", &HvdcLineInfo::p_2_mw, DocIterator::target_p_2_mw_dcline.c_str())
        .def_readonly("target_vm1_pu", &HvdcLineInfo::target_vm_1_pu, DocIterator::target_vm_1_pu_dcline.c_str())
        .def_readonly("target_vm2_pu", &HvdcLineInfo::target_vm_2_pu, DocIterator::target_vm_2_pu_dcline.c_str())
        .def_readonly("loss_pct", &HvdcLineInfo::loss_pct, DocIterator::loss_pct.c_str())
        .def_readonly("loss_mw", &HvdcLineInfo::loss_mw, DocIterator::loss_mw.c_str())
        .def_readonly("converters_mode", &HvdcLineInfo::converters_mode, DocIterator::converters_mode.c_str())
        .def_readonly("p_setpoint_mw", &HvdcLineInfo::p_setpoint_mw, DocIterator::p_setpoint_mw.c_str())
        .def_readonly("r_ohm", &HvdcLineInfo::r_ohm, DocIterator::r_ohm.c_str())
        .def_readonly("nominal_v_kv", &HvdcLineInfo::nominal_v_kv, DocIterator::nominal_v_kv.c_str())
        .def_readonly("droop_enabled", &HvdcLineInfo::droop_enabled, DocIterator::droop_enabled.c_str())
        .def_readonly("droop_p0_mw", &HvdcLineInfo::droop_p0_mw, DocIterator::droop_p0_mw.c_str())
        .def_readonly("droop_k_mw_per_rad", &HvdcLineInfo::droop_k_mw_per_rad, DocIterator::droop_k_mw_per_rad.c_str())
        .def_readonly("pmax_1to2_mw", &HvdcLineInfo::pmax_1to2_mw, DocIterator::pmax_1to2_mw.c_str())
        .def_readonly("pmax_2to1_mw", &HvdcLineInfo::pmax_2to1_mw, DocIterator::pmax_2to1_mw.c_str())
        .def_readonly("status_droop", &HvdcLineInfo::status_droop, DocIterator::status_droop.c_str())
        .def_readonly("res_status_droop", &HvdcLineInfo::res_status_droop, DocIterator::res_status_droop.c_str())
        .def_readonly("ac_emulation_frozen", &HvdcLineInfo::ac_emulation_frozen,
                      "Whether an outer loop froze this angle-droop line at its active power limit "
                      "(LSGrid.set_hvdc_ac_emulation_frozen): never read by a powerflow, it opens the "
                      "line to the physical check of its release. False by default.")
        .def_readonly("station1", &HvdcLineInfo::station_side_1, DocIterator::station_side_1.c_str())
        .def_readonly("station2", &HvdcLineInfo::station_side_2, DocIterator::station_side_2.c_str())
        .def_readonly("has_res", &HvdcLineInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_p1_mw", &HvdcLineInfo::res_p1_mw, DocIterator::res_p_1_mw_dcline.c_str())
        .def_readonly("res_p2_mw", &HvdcLineInfo::res_p2_mw, DocIterator::res_p_2_mw_dcline.c_str())
        .def_readonly("res_q1_mvar", &HvdcLineInfo::res_q1_mvar, DocIterator::res_q_1_mvar_dcline.c_str())
        .def_readonly("res_q2_mvar", &HvdcLineInfo::res_q2_mvar, DocIterator::res_q_2_mvar_dcline.c_str())
        .def_readonly("res_v1_kv", &HvdcLineInfo::res_v1_kv, DocIterator::res_v_1_kv_dcline.c_str())
        .def_readonly("res_v2_kv", &HvdcLineInfo::res_v2_kv, DocIterator::res_v_2_kv_dcline.c_str())
        .def_readonly("res_theta1_deg", &HvdcLineInfo::res_theta1_deg, DocIterator::res_theta_1_deg_dcline.c_str())
        .def_readonly("res_theta2_deg", &HvdcLineInfo::res_theta2_deg, DocIterator::res_theta_2_deg_dcline.c_str())
        .def_readonly("voltage_level1_id", &HvdcLineInfo::sub_1_id, DocIterator::hvdc_sub1_id.c_str())
        .def_readonly("voltage_level2_id", &HvdcLineInfo::sub_2_id, DocIterator::hvdc_sub2_id.c_str());

    auto sub_cls = py::class_<SubstationContainer>(m, "SubstationContainer", DocIterator::SubstationContainer.c_str())
        .def("__len__", [](const SubstationContainer & data) { return data.nb(); })
        .def("__getitem__", [](const SubstationContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const SubstationContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>());
    add_pickle(sub_cls, "SubstationContainer");
    add_binary_serialization(sub_cls);

    py::class_<SubstationInfo>(m, "SubstationInfo", DocIterator::SubstationInfo.c_str())
        .def_readonly("id", &SubstationInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &SubstationInfo::name, DocIterator::substation_name.c_str())
        .def_readonly("nb_max_busbars", &SubstationInfo::nb_max_busbars, DocIterator::nb_max_busbars.c_str())
        .def_readonly("vn_kv", &SubstationInfo::vn_kv, DocIterator::vn_kv.c_str())
        // detailed topology (0 / -1 when the grid has none)
        .def_readonly("topology_kind", &SubstationInfo::topology_kind, DocIterator::sub_topology_kind.c_str())
        .def_readonly("nb_nodes", &SubstationInfo::nb_nodes, DocIterator::sub_nb_nodes.c_str())
        .def_readonly("nb_switches", &SubstationInfo::nb_switches, DocIterator::sub_nb_switches.c_str())
        .def_readonly("nb_busbar_sections", &SubstationInfo::nb_busbar_sections, DocIterator::sub_nb_busbar_sections.c_str())
        .def_readonly("first_node", &SubstationInfo::first_node, DocIterator::sub_first_node.c_str())
        .def_readonly("first_switch", &SubstationInfo::first_switch, DocIterator::sub_first_switch.c_str())
        .def_readonly("first_busbar_section", &SubstationInfo::first_busbar_section, DocIterator::sub_first_busbar_section.c_str());

    // ---- detailed topology: the switches and busbar sections, by grid-wide id ----
    // Both containers are views holding a pointer into the grid's substations;
    // LSGrid::get_switches / get_busbar_sections bind them with keep_alive.
    py::class_<SwitchContainer>(m, "SwitchContainer", DocIterator::SwitchContainer.c_str())
        .def("__len__", [](const SwitchContainer & data) { return data.nb(); })
        .def("__getitem__", [](const SwitchContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const SwitchContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>());

    py::class_<SwitchInfo>(m, "SwitchInfo", DocIterator::SwitchInfo.c_str())
        .def_readonly("id", &SwitchInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &SwitchInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &SwitchInfo::sub_id, DocIterator::switch_sub_id.c_str())
        .def_readonly("voltage_level_id", &SwitchInfo::sub_id, DocIterator::switch_sub_id.c_str())
        .def_readonly("local_id", &SwitchInfo::local_id, DocIterator::switch_local_id.c_str())
        .def_readonly("node1", &SwitchInfo::node1, DocIterator::switch_node1.c_str())
        .def_readonly("node2", &SwitchInfo::node2, DocIterator::switch_node2.c_str())
        .def_readonly("kind", &SwitchInfo::kind, DocIterator::switch_kind.c_str())
        .def_readonly("open", &SwitchInfo::open, DocIterator::switch_open.c_str())
        .def_readonly("retained", &SwitchInfo::retained, DocIterator::switch_retained.c_str())
        .def_readonly("fictitious", &SwitchInfo::fictitious, DocIterator::switch_fictitious.c_str());

    py::class_<BusbarSectionContainer>(m, "BusbarSectionContainer", DocIterator::BusbarSectionContainer.c_str())
        .def("__len__", [](const BusbarSectionContainer & data) { return data.nb(); })
        .def("__getitem__", [](const BusbarSectionContainer & data, int k){return data[k]; } )
        .def("__iter__", [](const BusbarSectionContainer & data) {
                return py::make_iterator(data.begin(), data.end());
            }, py::keep_alive<0, 1>());

    py::class_<BusbarSectionInfo>(m, "BusbarSectionInfo", DocIterator::BusbarSectionInfo.c_str())
        .def_readonly("id", &BusbarSectionInfo::id, DocIterator::id.c_str())
        .def_readonly("name", &BusbarSectionInfo::name, DocIterator::name.c_str())
        .def_readonly("sub_id", &BusbarSectionInfo::sub_id, DocIterator::switch_sub_id.c_str())
        .def_readonly("voltage_level_id", &BusbarSectionInfo::sub_id, DocIterator::switch_sub_id.c_str())
        .def_readonly("local_id", &BusbarSectionInfo::local_id, DocIterator::switch_local_id.c_str())
        .def_readonly("node", &BusbarSectionInfo::node, DocIterator::bbs_node.c_str())
        .def_readonly("connected", &BusbarSectionInfo::connected, DocIterator::bbs_connected.c_str())
        .def_readonly("bus_id", &BusbarSectionInfo::bus_id, DocIterator::bbs_bus_id.c_str())
        .def_readonly("has_res", &BusbarSectionInfo::has_res, DocIterator::has_res.c_str())
        .def_readonly("res_v_kv", &BusbarSectionInfo::res_v_kv, DocIterator::res_v_kv.c_str())
        .def_readonly("res_theta_deg", &BusbarSectionInfo::res_theta_deg, DocIterator::res_theta_deg.c_str());

    py::class_<TerminalTarget>(m, "TerminalTarget", DocIterator::TerminalTarget.c_str())
        .def(py::init([](TerminalKind kind, int el_id, int local_bus){ return TerminalTarget{kind, el_id, -1, local_bus}; }),
             py::arg("kind"), py::arg("el_id"), py::arg("local_bus"), "What to ask :func:`lightsim2grid.network.LSGrid.switches_from_buses`.")
        .def_readonly("kind", &TerminalTarget::kind, "Which element, and which end of it: a TerminalKind.")
        .def_readonly("el_id", &TerminalTarget::el_id, "The id of the element.")
        .def_readonly("sub_id", &TerminalTarget::sub_id, "The substation of this terminal.")
        .def_readonly("local_bus", &TerminalTarget::local_bus, "The bus it would be on, 1-based in its substation, or -1 (disconnected).")
        .def("__repr__", [](const TerminalTarget & t){
            return "<TerminalTarget " + std::string(py::str(py::cast(t.kind).attr("name"))) + " " + std::to_string(t.el_id) +
                   ": substation " + std::to_string(t.sub_id) + ", bus " + std::to_string(t.local_bus) + ">";
        });

    // one substation's detailed topology, read-only (LSGrid::get_substation_topology)
    py::class_<SubstationTopology>(m, "SubstationTopology", DocIterator::SubstationTopology.c_str())
        .def("nb_nodes", &SubstationTopology::nb_nodes)
        .def("nb_switches", &SubstationTopology::nb_switches)
        .def("nb_busbar_sections", &SubstationTopology::nb_busbar_sections)
        .def("nb_buses", &SubstationTopology::nb_buses)
        .def("labels_ready", &SubstationTopology::labels_ready)
        .def("node_bus", [](const SubstationTopology & topo){ return IntVect(topo.node_bus()); })
        .def("bbs_node", &SubstationTopology::bbs_node)
        .def("bbs_bus", &SubstationTopology::bbs_bus)
        .def("bbs_name", &SubstationTopology::bbs_name)
        .def("sw_node1", &SubstationTopology::sw_node1)
        .def("sw_node2", &SubstationTopology::sw_node2)
        .def("sw_kind", &SubstationTopology::sw_kind)
        .def("is_open", &SubstationTopology::is_open)
        .def("is_retained", &SubstationTopology::is_retained)
        .def("is_fictitious", &SubstationTopology::is_fictitious)
        .def("sw_name", &SubstationTopology::sw_name);
}
