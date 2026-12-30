# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

from functools import partial
import numpy as np


from ..lightsim2grid_cpp import LSGrid, TopologyKind # type: ignore


# Every list below comes in up to three parts:
#   - STRUCTURE: what makes two grids "the same grid" (ids, names, substations, physical
#     parameters). A GridDelta requires it equal, up to a tolerance;
#   - SETPOINTS: everything else a grid is given (statuses, buses, set-points, limits,
#     control modes). A GridDelta holds the difference of these, field for field;
#   - DERIVED: values computed from the two others (a transformer's admittances follow its
#     ratio and shift), compared under "all" only.
# The `*_INPUT` names are the concatenation of the parts, as before.


# grid-level settings, read with `LSGrid.get_<name>()`
ATTR_GRID_SETTINGS = [
    # how a branch end's status is handled
    "ignore_status_global",
    "synch_status_both_side",
    # the angle reference (-1: none chosen yet, the next solve applies the rule), and whether
    # the user chose it: a bus the rule chose counts as much, every angle is measured from it
    "angle_ref_bus",
    "angle_ref_bus_by_user",
    # the element it follows, if the user chose one
    "angle_ref_element",
]
# how to solve rather than what is solved: compared under "all" only
ATTR_GRID_SOLVER_SETTINGS = [
    "setpoint_change_tol",
]
# read with `LSGrid.get_<name>()`
ATTR_GRID_STRUCTURE = [
    "n_sub",
    "sn_mva",
]


ATTR_SUBSTATIONS_STRUCTURE = [
    "name",
    "id",
    "nb_max_busbars",
    "vn_kv",
    # its detailed topology (0 without any)
    "nb_nodes",
    "nb_switches",
    "nb_busbar_sections",
]
ATTR_SUBSTATIONS_SETPOINTS = [
    # do its switches say on which bus its elements are (see LSGrid.get_substation_topology_kind)
    "topology_kind",
]
ATTR_SUBSTATIONS_INPUT = ATTR_SUBSTATIONS_STRUCTURE + ATTR_SUBSTATIONS_SETPOINTS


# the detailed topology: the switches and the busbar sections of every substation
ATTR_SWITCHES_STRUCTURE = [
    "id",
    "name",
    "sub_id",
    "node1",
    "node2",
    "kind",
    "retained",
    "fictitious",
]
ATTR_SWITCHES_SETPOINTS = [
    "open",
]
ATTR_BUSBAR_SECTIONS_STRUCTURE = [
    "id",
    "name",
    "sub_id",
    "node",
]
# the bus of a section: a set-point in a substation that does not follow its switches (it keeps the one
# it had), derived from the switches in the others. Reported as `kept_bus_id` for the first
ATTR_BUSBAR_SECTIONS_DERIVED = [
    "bus_id",
]
# what a projection of the switches starts from, read with `LSGrid.get_<name>()`. The two flags must be
# the same for a GridDelta, as the line-status flags
ATTR_PROJECTION_SETTINGS = [
    "projection_discards_same_bus_branches",
    "projection_keeps_main_component",
]
# ... and what it left for the next one: (the ends to put back, the droops, the substations to
# look at, the angle reference)
ATTR_PROJECTION_SETPOINTS = [
    "terminals_held_off",
    "droops_suspended",
    "substations_cut_off",
    "angle_ref_bus_displaced",
]


# what every one-sided element (load, generator, static generator, storage unit, shunt,
# SVC) is compared on, on top of its own setpoints below
ATTR_1SIDE_STRUCTURE = [
    "id",
    "name",
    "sub_id",
    # its node in the detailed topology (-1: none)
    "node_id",
    "pos_topo_vect",
]
ATTR_1SIDE_SETPOINTS = [
    "connected",
    "bus_id",
]
ATTR_1SIDE_INPUT = ATTR_1SIDE_STRUCTURE + ATTR_1SIDE_SETPOINTS


# how a unit takes part in balancing the active power (see LSGrid.set_gen_can_join_slack):
# whether it can join, its raw weight, whether it is held at a bound
ATTR_SLACK_SETPOINTS = [
    "can_join_slack",
    "slack_weight",
    "slack_status",
]


ATTR_GENS_SETPOINTS = ATTR_1SIDE_SETPOINTS + ATTR_SLACK_SETPOINTS + [
    "voltage_regulator_on",
    "target_vm_pu",
    "target_p_mw",
    "target_q_mvar",
    "min_q_mvar",
    "max_q_mvar",
    # optional (NaN when the grid was never given any, see LSGrid.set_gen_p_limits): two
    # NaN compare equal here, so a grid without them is not reported as differing
    "min_p_mw",
    "max_p_mw",
    # the PQ machines a caller flagged as pinned at a reactive limit (see
    # LSGrid.set_gen_can_be_pv): False unless set
    "can_be_pv",
    # the element whose voltage it holds (ITSELF unless remote, see LSGrid.set_gen_regulated_element)
    "regulated_type",
    "regulated_id",
    # its reactive sharing key (NaN: none, see LSGrid.set_gen_reactive_key)
    "reactive_key",
]
ATTR_GENS_DERIVED = [
    # the bus of that element
    "regulated_bus_id",
]
ATTR_GENS_INPUT = ATTR_1SIDE_STRUCTURE + ATTR_GENS_SETPOINTS + ATTR_GENS_DERIVED


ATTR_SGENS_SETPOINTS = ATTR_1SIDE_SETPOINTS + ATTR_SLACK_SETPOINTS + [
    "min_p_mw",
    "max_p_mw",
    "target_p_mw",
    "target_q_mvar",
    "min_q_mvar",
    "max_q_mvar"
]
ATTR_SGENS_INPUT = ATTR_1SIDE_STRUCTURE + ATTR_SGENS_SETPOINTS


ATTR_LOADS_SETPOINTS = ATTR_1SIDE_SETPOINTS + ATTR_SLACK_SETPOINTS + [
    "target_p_mw",
    "target_q_mvar",
]
ATTR_LOADS_INPUT = ATTR_1SIDE_STRUCTURE + ATTR_LOADS_SETPOINTS


ATTR_STORAGES_SETPOINTS = ATTR_1SIDE_SETPOINTS + ATTR_SLACK_SETPOINTS + [
    "target_p_mw",
    "target_q_mvar",
    # optional (NaN when the grid was never given any, see LSGrid.set_storage_p_limits),
    # and in the generator convention unlike `target_p_mw`: two NaN compare equal here,
    # so a grid without them is not reported as differing
    "min_p_mw",
    "max_p_mw",
    # its own voltage regulation (see LSGrid.set_storage_voltage_regulator_on)
    "voltage_regulator_on",
    "target_vm_pu",
    "min_q_mvar",
    "max_q_mvar",
    # the element whose voltage it holds (see LSGrid.set_storage_regulated_element)
    "regulated_type",
    "regulated_id",
]
ATTR_STORAGES_DERIVED = [
    # the bus of that element
    "regulated_bus_id",
]
ATTR_STORAGES_INPUT = ATTR_1SIDE_STRUCTURE + ATTR_STORAGES_SETPOINTS + ATTR_STORAGES_DERIVED


ATTR_SHUNTS_STRUCTURE = ATTR_1SIDE_STRUCTURE + [
    # the section table (see LSGrid.set_shunt_sections)
    "has_sections",
    "max_section_count",
]
ATTR_SHUNTS_SETPOINTS = ATTR_1SIDE_SETPOINTS + [
    "target_p_mw",
    "target_q_mvar",
    "section_count",
    # the fewest sections a control may leave on
    "min_section_count",
    # its voltage regulation (see LSGrid.set_shunt_section_regulation)
    "regulating",
    "target_vm_pu",
    "target_deadband_pu",
    "regulated_type",
    "regulated_id",
]
ATTR_SHUNTS_INPUT = ATTR_SHUNTS_STRUCTURE + ATTR_SHUNTS_SETPOINTS


ATTR_2SIDES_STRUCTURE = [
    "name",
    "sub1_id",
    "sub2_id",
    "node1_id",
    "node2_id",
    "pos1_topo_vect",
    "pos2_topo_vect",
]
ATTR_2SIDES_SETPOINTS = [
    "connected_global",
    "connected1",
    "connected2",
    "bus1_id",
    "bus2_id",
]
ATTR_2SIDES_INPUT = ATTR_2SIDES_STRUCTURE + ATTR_2SIDES_SETPOINTS


ATTR_LINES_STRUCTURE = ATTR_2SIDES_STRUCTURE + [
    "r_pu",
    "x_pu",
    "h1_pu",
    "h2_pu",
    "yac_11",
    "yac_12",
    "yac_21",
    "yac_22",
    "ydc_11",
    "ydc_12",
    "ydc_21",
    "ydc_22",
]
ATTR_LINES_SETPOINTS = ATTR_2SIDES_SETPOINTS + [
    # the current limits, read by the violation checks only
    "limit_a1_ka",
    "limit_a2_ka",
]
ATTR_LINES_INPUT = ATTR_LINES_STRUCTURE + ATTR_LINES_SETPOINTS


ATTR_TRAFOS_STRUCTURE = ATTR_2SIDES_STRUCTURE + [
    # the impedance is compared on its neutral values and the tap tables, see
    # _compare_trafo_structure: r_pu, x_pu, h1_pu and h2_pu are at the taps (derived)
    "is_tap_side_1",
    # the tap tables (see LSGrid.set_trafo_ratio_tap_changer)
    "has_ratio_tap_changer",
    "ratio_low_tap",
    "ratio_high_tap",
    "has_phase_tap_changer",
    "phase_low_tap",
    "phase_high_tap",
]
ATTR_TRAFOS_SETPOINTS = ATTR_2SIDES_SETPOINTS + [
    "limit_a1_ka",
    "limit_a2_ka",
    "ratio",
    "shift_rad",
    "ratio_tap_position",
    "phase_tap_position",
    # what the tap changers regulate (see LSGrid.set_trafo_ratio_tap_regulation and
    # LSGrid.set_trafo_phase_tap_regulation)
    "ratio_regulating",
    "ratio_target",
    "ratio_deadband",
    "ratio_regulated_type",
    "ratio_regulated_id",
    "phase_regulation_mode",
    "phase_regulating",
    "phase_target",
    "phase_deadband",
    "phase_regulated",
]
ATTR_TRAFOS_DERIVED = [
    # follow the tap positions (a tap table may scale them) and the shift
    "r_pu",
    "x_pu",
    "h1_pu",
    "h2_pu",
    "yac_11",
    "yac_12",
    "yac_21",
    "yac_22",
    "ydc_11",
    "ydc_12",
    "ydc_21",
    "ydc_22",
    # VOLTAGE whenever there is a ratio tap changer
    "ratio_regulation_mode",
]
ATTR_TAFO_INPUT = ATTR_TRAFOS_STRUCTURE + ATTR_TRAFOS_SETPOINTS + ATTR_TRAFOS_DERIVED


ATTR_DCLINE_STRUCTURE = ATTR_2SIDES_STRUCTURE + [
    "loss_pct",
    "loss_mw",
    "r_ohm",
    "nominal_v_kv",
]
ATTR_DCLINE_SETPOINTS = ATTR_2SIDES_SETPOINTS + [
    "converters_mode",
    "p_setpoint_mw",
    "target_vm1_pu",
    "target_vm2_pu",
    "droop_enabled",
    "droop_p0_mw",
    "droop_k_mw_per_rad",
    "pmax_1to2_mw",
    "pmax_2to1_mw",
    "status_droop",
    # frozen at its AC-emulation limit by a bake (see LSGrid.set_hvdc_ac_emulation_frozen):
    # False unless set
    "ac_emulation_frozen",
]
ATTR_DCLINE_DERIVED = [
    # its stations' target_p_mw
    "target_p1_mw",
    "p2_mw",
]
ATTR_DCLINE_INPUT = ATTR_DCLINE_STRUCTURE + ATTR_DCLINE_SETPOINTS + ATTR_DCLINE_DERIVED


ATTR_SVC_SETPOINTS = ATTR_1SIDE_SETPOINTS + [
    "regulation_mode",
    "target_vm_pu",
    "target_q_mvar",
    "slope_pu",
    "b_min",
    "b_max",
    # the element whose voltage it holds in VOLTAGE mode (see LSGrid.set_svc_regulated_element)
    "regulated_type",
    "regulated_id",
    # the idle standby SVCs a caller flagged (see LSGrid.set_svc_standby): False / NaN
    # unless set, and two NaN compare equal here
    "standby",
    "standby_low_vm_pu",
    "standby_high_vm_pu",
    "standby_low_target_vm_pu",
    "standby_high_target_vm_pu",
    # the automaton's fixed susceptance (see LSGrid.set_svc_b0)
    "b0_pu",
    # the SVCs a caller flagged as frozen at a reactive limit (see LSGrid.set_svc_can_be_pv)
    "can_be_pv",
]
ATTR_SVC_INPUT = ATTR_1SIDE_STRUCTURE + ATTR_SVC_SETPOINTS


ATTR_STATION_STRUCTURE = [
    "converter_type",
    "loss_factor",
]
ATTR_STATION_SETPOINTS = [
    # follows its line's converters mode and set-point, held all the same: it is not
    # re-derived for a change below the grid's set-point tolerance
    "target_p_mw",
    "voltage_regulator_on",
    "target_q_mvar",
    "min_q_mvar",
    "max_q_mvar",
    "power_factor",
    # a VSC station a caller flagged as frozen at a reactive limit (LSGrid.set_hvdc_can_be_pv)
    "can_be_pv",
    # the element whose voltage it holds (see LSGrid.set_hvdc_station_regulated_element)
    "regulated_type",
    "regulated_id",
]
ATTR_STATION_DERIVED = [
    # its line's target_vm1_pu / target_vm2_pu
    "target_vm_pu",
]
ATTR_STATION_INPUT = ATTR_STATION_STRUCTURE + ATTR_STATION_SETPOINTS + ATTR_STATION_DERIVED


# Per-element values the grid holds rather than the element (one entry per element, or an
# empty vector for none, which compares equal to all NaN): (getter of the grid, its
# arguments, the key the difference is reported under).
GRID_VECTORS_GENS = [("get_gen_reactive_range_max", (), "reactive_range_max"),
                     ("get_gen_raw_target_q", (), "raw_target_q")]
GRID_VECTORS_STATIONS = [("get_station_reactive_range_max", (1,), "reactive_range_max", "_station_side_1"),
                         ("get_station_reactive_range_max", (2,), "reactive_range_max", "_station_side_2")]
GRID_VECTORS_BUSES = [("get_bus_vmin_kv", (), "vmin_kv"),
                      ("get_bus_vmax_kv", (), "vmax_kv")]


# A disconnected element keeps the bus it is reconnected on, but its info reports
# `bus_id` only while it is connected. These read that bus off the container instead:
# (container method returning the bus of every element, the info attribute telling
# whether that end is connected, the key the difference is reported under).
STORED_BUS_1SIDE = [("get_bus_id", "connected", "stored_bus_id")]
STORED_BUS_2SIDES = [("get_bus_id_side_1", "connected1", "stored_bus1_id"),
                     ("get_bus_id_side_2", "connected2", "stored_bus2_id")]


# what each kind is compared on, (structure, setpoints, derived), in the order they are reported
_KINDS = {
    "lines": ("get_lines", ATTR_LINES_STRUCTURE, ATTR_LINES_SETPOINTS, [], STORED_BUS_2SIDES),
    "trafos": ("get_trafos", ATTR_TRAFOS_STRUCTURE, ATTR_TRAFOS_SETPOINTS, ATTR_TRAFOS_DERIVED, STORED_BUS_2SIDES),
    "dclines": ("get_dclines", ATTR_DCLINE_STRUCTURE, ATTR_DCLINE_SETPOINTS, ATTR_DCLINE_DERIVED, STORED_BUS_2SIDES),
    "generators": ("get_generators", ATTR_1SIDE_STRUCTURE, ATTR_GENS_SETPOINTS, ATTR_GENS_DERIVED, STORED_BUS_1SIDE),
    "static_generators": ("get_static_generators", ATTR_1SIDE_STRUCTURE, ATTR_SGENS_SETPOINTS, [], STORED_BUS_1SIDE),
    "loads": ("get_loads", ATTR_1SIDE_STRUCTURE, ATTR_LOADS_SETPOINTS, [], STORED_BUS_1SIDE),
    "storages": ("get_storages", ATTR_1SIDE_STRUCTURE, ATTR_STORAGES_SETPOINTS, ATTR_STORAGES_DERIVED, STORED_BUS_1SIDE),
    "shunts": ("get_shunts", ATTR_SHUNTS_STRUCTURE, ATTR_SHUNTS_SETPOINTS, [], STORED_BUS_1SIDE),
    "svcs": ("get_svcs", ATTR_1SIDE_STRUCTURE, ATTR_SVC_SETPOINTS, [], STORED_BUS_1SIDE),
}

_WHAT = ("all", "structure", "setpoints")


def __are_float_different(attr1, attr2, tol) -> bool:
    # NaN marks a value never set: two NaN are equal, a NaN and a number are not
    # (`abs(nan - x) > tol` alone is False, which hid the difference)
    if isinstance(attr1, complex) or isinstance(attr2, complex):
        return (__are_float_different(np.real(attr1), np.real(attr2), tol) or
                __are_float_different(np.imag(attr1), np.imag(attr2), tol))
    nan1, nan2 = np.isnan(attr1), np.isnan(attr2)
    if nan1 or nan2:
        return nan1 != nan2
    return np.abs(attr1 - attr2) > tol


def __are_attr_different(attr1, attr2) -> bool:
    return attr1 != attr2


def _aux_compare_one_el(tmp, li_attrs, el1, el2, tol):
    for attr_nm in li_attrs:
        attr1 = getattr(el1, attr_nm)
        attr2 = getattr(el2, attr_nm)
        if isinstance(attr1, (float, np.float16, np.float32, np.float64, complex, np.complex64, np.complex128)):
            fun = partial(__are_float_different, tol=tol)
        else:
            fun = __are_attr_different
        if fun(attr1, attr2):
            tmp[attr_nm] = attr1, attr2


def _aux_compare_stored_bus(res, container1, container2, stored_bus):
    """The bus an end is reconnected on, for the ends disconnected in both grids (an end
    connected in either one is already compared through its info's bus and status)."""
    for bus_getter, connected_attr, key in stored_bus:
        bus1 = getattr(container1, bus_getter)()
        bus2 = getattr(container2, bus_getter)()
        for num, (el1, el2) in enumerate(zip(container1, container2)):
            if getattr(el1, connected_attr) or getattr(el2, connected_attr):
                continue
            if bus1[num] != bus2[num]:
                res.setdefault(f"{num}", {})[key] = int(bus1[num]), int(bus2[num])


def _aux_grid_vector(network, getter, args, nb_el):
    """a per-element vector held by the grid, an empty one read as all NaN"""
    vect = np.asarray(getattr(network, getter)(*args), dtype=float)
    if vect.shape[0] == 0:
        return np.full(nb_el, np.nan)
    return vect


def _aux_compare_grid_vectors(res, network1, network2, nb_el, grid_vectors, tol):
    for getter, args, key, *suffix in grid_vectors:
        if not (hasattr(network1, getter) and hasattr(network2, getter)):
            # an object standing for a grid with one container only
            continue
        suffix = suffix[0] if suffix else ""
        vect1 = _aux_grid_vector(network1, getter, args, nb_el)
        vect2 = _aux_grid_vector(network2, getter, args, nb_el)
        if vect1.shape != vect2.shape:
            res.setdefault(f"{key}{suffix}", {})["size"] = vect1.shape[0], vect2.shape[0]
            continue
        for num in range(nb_el):
            if __are_float_different(vect1[num], vect2[num], tol):
                res.setdefault(f"{num}{suffix}", {})[key] = float(vect1[num]), float(vect2[num])


def _attrs(what, structure, setpoints, derived):
    if what == "structure":
        return structure
    if what == "setpoints":
        return setpoints
    return structure + setpoints + derived


def _aux_compare(
    network1: LSGrid,
    network2: LSGrid,
    meth_nm,
    li_attrs,
    tol,
    stored_bus=()):
    res = {}
    container1 = getattr(network1, meth_nm)()
    container2 = getattr(network2, meth_nm)()
    if len(container1) != len(container2):
        res["size"] = len(container1), len(container2)
        return res

    for num, (el1, el2) in enumerate(zip(container1, container2)):
        tmp = {}
        _aux_compare_one_el(tmp, li_attrs, el1, el2, tol)
        if len(tmp) > 0:
            res[f"{num}"] = tmp
    _aux_compare_stored_bus(res, container1, container2, stored_bus)
    return res


def _compare_grid_settings(network1: LSGrid, network2: LSGrid, what="all"):
    attrs = []
    if what in ("all", "setpoints"):
        attrs += ATTR_GRID_SETTINGS
    if what == "all":
        attrs += ATTR_GRID_SOLVER_SETTINGS
    res = {}
    for attr_nm in attrs:
        val1 = getattr(network1, f"get_{attr_nm}")()
        val2 = getattr(network2, f"get_{attr_nm}")()
        if val1 != val2:
            res[attr_nm] = val1, val2
    return res


def _compare_grid_structure(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res = {}
    for attr_nm in ATTR_GRID_STRUCTURE:
        val1 = getattr(network1, f"get_{attr_nm}")()
        val2 = getattr(network2, f"get_{attr_nm}")()
        if __are_float_different(float(val1), float(val2), tol):
            res[attr_nm] = val1, val2
    val1, val2 = network1._max_nb_bus_per_sub, network2._max_nb_bus_per_sub
    if val1 != val2:
        res["n_busbar_per_sub"] = val1, val2
    val1, val2 = network1.has_detailed_topology(), network2.has_detailed_topology()
    if val1 != val2:
        res["has_detailed_topology"] = val1, val2
    return res


def _compare_substations(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _aux_compare(
        network1,
        network2,
        "get_substations",
        _attrs(what, ATTR_SUBSTATIONS_STRUCTURE, ATTR_SUBSTATIONS_SETPOINTS, []),
        tol,
    )


def _compare_switches(network1: LSGrid, network2: LSGrid, what="all"):
    if not network1.has_detailed_topology() and not network2.has_detailed_topology():
        return {}
    return _aux_compare(network1, network2, "get_switches",
                        _attrs(what, ATTR_SWITCHES_STRUCTURE, ATTR_SWITCHES_SETPOINTS, []), 0.)


def _compare_busbar_sections(network1: LSGrid, network2: LSGrid, what="all"):
    res = _aux_compare(network1, network2, "get_busbar_sections",
                       _attrs(what, ATTR_BUSBAR_SECTIONS_STRUCTURE, [], ATTR_BUSBAR_SECTIONS_DERIVED), 0.)
    if "size" in res or not network1.has_detailed_topology() or not network2.has_detailed_topology():
        if what == "structure" and not res:
            # without switches, a section is on its bus for good
            res = _aux_compare(network1, network2, "get_busbar_sections", ATTR_BUSBAR_SECTIONS_DERIVED, 0.)
        return res
    if what != "structure":
        kinds = [[sub.topology_kind for sub in network.get_substations()] for network in (network1, network2)]
        for el1, el2 in zip(network1.get_busbar_sections(), network2.get_busbar_sections()):
            follows = [kind[el.sub_id] == TopologyKind.NODE_BREAKER for kind, el in zip(kinds, (el1, el2))]
            if el1.bus_id != el2.bus_id and not all(follows):
                res.setdefault(f"{el1.id}", {})["kept_bus_id"] = el1.bus_id, el2.bus_id
    return res


def _compare_projection(network1: LSGrid, network2: LSGrid):
    """how the switches are projected, and what the last projection left for the next one"""
    if not network1.has_detailed_topology() and not network2.has_detailed_topology():
        return {}
    res = {}
    for attr_nm in ATTR_PROJECTION_SETTINGS + ATTR_PROJECTION_SETPOINTS:
        val1, val2 = getattr(network1, f"get_{attr_nm}")(), getattr(network2, f"get_{attr_nm}")()
        if val1 != val2:
            res[attr_nm] = val1, val2
    return res


def _compare_capability_curves(res, network1: LSGrid, network2: LSGrid, nb_gen, tol):
    """the points of each generator's curve, a structure field"""
    if not (hasattr(network1, "get_gen_capability_curves") and hasattr(network2, "get_gen_capability_curves")):
        return
    curves = []
    for network in (network1, network2):
        gen_id, p_mw, min_q, max_q = network.get_gen_capability_curves()
        curves.append([np.column_stack((p_mw[gen_id == g], min_q[gen_id == g], max_q[gen_id == g]))
                       for g in range(nb_gen)])
    for num in range(nb_gen):
        pts1, pts2 = curves[0][num], curves[1][num]
        if pts1.shape != pts2.shape or np.any([__are_float_different(a, b, tol)
                                               for a, b in zip(pts1.ravel(), pts2.ravel())]):
            res.setdefault(f"{num}", {})["capability_curve"] = pts1.tolist(), pts2.tolist()


def _compare_trafo_structure(res, network1: LSGrid, network2: LSGrid, nb_trafo, tol):
    """the neutral impedance, ratio and admittances of each transformer, its tap tables and its
    shift-dependent correction: the same transformer whatever its taps"""
    trafos1, trafos2 = network1.get_trafos(), network2.get_trafos()
    if not (hasattr(trafos1, "get_neutral_r_pu") and hasattr(trafos2, "get_neutral_r_pu")):
        return
    for key in ("ignore_tap_side_for_shift", "shift_dependent_rx"):
        if getattr(trafos1, key) != getattr(trafos2, key):
            res.setdefault("all", {})[key] = getattr(trafos1, key), getattr(trafos2, key)
    for key in ("neutral_r_pu", "neutral_x_pu", "neutral_h1_pu", "neutral_h2_pu", "neutral_ratio"):
        vect1, vect2 = getattr(trafos1, f"get_{key}")(), getattr(trafos2, f"get_{key}")()
        for num in range(nb_trafo):
            if __are_float_different(vect1[num], vect2[num], tol):
                res.setdefault(f"{num}", {})[key] = vect1[num], vect2[num]

    def differ(arr1, arr2):
        arr1, arr2 = np.asarray(arr1), np.asarray(arr2)
        return arr1.shape != arr2.shape or any(__are_float_different(a, b, tol)
                                               for a, b in zip(arr1.ravel(), arr2.ravel()))

    for num in range(nb_trafo):
        for phase, key in ((False, "ratio_tap_table"), (True, "phase_tap_table")):
            tab1, tab2 = trafos1.get_tap_table(num, phase), trafos2.get_tap_table(num, phase)
            if (tab1 is None) != (tab2 is None) or (tab1 is not None and (tab1[0] != tab2[0] or differ(tab1[1], tab2[1]))):
                res.setdefault(f"{num}", {})[key] = (None if tab1 is None else (tab1[0], np.asarray(tab1[1]).tolist()),
                                                     None if tab2 is None else (tab2[0], np.asarray(tab2[1]).tolist()))
        corr1, corr2 = trafos1.get_rx_correction(num), trafos2.get_rx_correction(num)
        if differ(corr1[0], corr2[0]) or differ(corr1[1], corr2[1]):
            res.setdefault(f"{num}", {})["rx_correction"] = ([c.tolist() for c in corr1], [c.tolist() for c in corr2])


def _compare_kind(network1, network2, key, what, tol):
    meth_nm, structure, setpoints, derived, stored_bus = _KINDS[key]
    res = _aux_compare(network1, network2, meth_nm, _attrs(what, structure, setpoints, derived), tol,
                       stored_bus if what != "structure" else ())
    if "size" in res:
        return res
    nb_el = len(getattr(network1, meth_nm)())
    if key == "generators":
        if what != "structure":
            _aux_compare_grid_vectors(res, network1, network2, nb_el, GRID_VECTORS_GENS, tol)
        if what != "setpoints":
            _compare_capability_curves(res, network1, network2, nb_el, tol)
    elif key == "trafos":
        if what != "setpoints":
            _compare_trafo_structure(res, network1, network2, nb_el, tol)
    elif key == "dclines":
        stations = _attrs(what, ATTR_STATION_STRUCTURE, ATTR_STATION_SETPOINTS, ATTR_STATION_DERIVED)
        for num, (el1, el2) in enumerate(zip(getattr(network1, meth_nm)(), getattr(network2, meth_nm)())):
            for side, station1, station2 in ((1, el1.station1, el2.station1), (2, el1.station2, el2.station2)):
                tmp = {}
                _aux_compare_one_el(tmp, stations, station1, station2, tol)
                if len(tmp) > 0:
                    res[f"{num}_station_side_{side}"] = tmp
        if what != "structure":
            _aux_compare_grid_vectors(res, network1, network2, nb_el, GRID_VECTORS_STATIONS, tol)
    return res


def _compare_lines(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "lines", what, tol)


def _compare_trafos(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "trafos", what, tol)


def _compare_dclines(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "dclines", what, tol)


def _compare_generators(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "generators", what, tol)


def _compare_static_generators(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "static_generators", what, tol)


def _compare_loads(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "loads", what, tol)


def _compare_storages(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "storages", what, tol)


def _compare_shunts(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "shunts", what, tol)


def _compare_svcs(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    return _compare_kind(network1, network2, "svcs", what, tol)


def compare_network_input(network1: LSGrid, network2: LSGrid, tol=1e-8, what="all"):
    """
    This function tests that the two networks as argument have the same underlying grid.

    This means the same structure (same elements, connected to the same substations, with the same
    physical properties) and also the same "setpoints" (*eg* same target active and reactive power
    for every loads, same voltage setpoints for each generators etc.)

    A disconnected element still holds the bus it is reconnected on, which its ``bus_id``
    does not show: when an element (or a branch end) is disconnected in both grids, that bus
    is compared too, reported as ``stored_bus_id`` (``stored_bus1_id`` / ``stored_bus2_id``
    for a branch).

    The grid-level settings (``ignore_status_global``, ``synch_status_both_side``, the angle
    reference and whether the user chose it, and, with ``what="all"``, ``setpoint_change_tol``)
    are reported under
    ``grid_settings``, the number of substations, of busbars per substation and ``sn_mva``
    and whether the grid has a detailed topology under ``grid_structure``, the bus voltage limits under ``buses`` (their two numbers, as
    ``size``, when the grids do not have the same number of buses: the limits are then not
    compared).

    With a detailed topology, the switches and the busbar sections are compared under ``switches``
    and ``busbar_sections``, whether each substation follows its switches under ``substations``, and
    under ``projection`` how the switches are projected and what the last projection left for the
    next one (:func:`LSGrid.get_terminals_held_off` and the like): two grids that differ by nothing
    behave the same at the next switch that moves.

    Parameters
    ----------
    network1, network2: :class:`~lightsim2grid.network.LSGrid`
        The two grids.
    tol: ``float``
        Two real values closer than this are equal. Two NaN are equal, a NaN and a number are not.
    what: ``str``
        ``"all"`` (the default) compares everything; ``"structure"`` only what makes them the same
        grid (ids, names, substations, physical parameters); ``"setpoints"`` only what a
        :class:`~lightsim2grid.network.GridDelta` holds (statuses, buses, set-points, limits, control
        modes). The lists are the ``ATTR_*_STRUCTURE`` / ``ATTR_*_SETPOINTS`` of this module;
        ``"all"`` also compares the values derived from them (``ATTR_*_DERIVED``).

    .. warning::
        It does not compare the output of a powerflows: no check is done for the "results" of powerflow,
        such as "res_p_mw" for generators.

    """
    if what not in _WHAT:
        raise ValueError(f"compare_network_input: `what` is one of {_WHAT}, found {what!r}")
    res = {}
    settings = _compare_grid_settings(network1, network2, what)
    if len(settings) > 0:
        res["grid_settings"] = settings
    if what != "setpoints":
        structure = _compare_grid_structure(network1, network2, tol)
        if len(structure) > 0:
            res["grid_structure"] = structure
    for key, tmp in (("substations", _compare_substations(network1, network2, tol, what)),
                     ("switches", _compare_switches(network1, network2, what)),
                     ("busbar_sections", _compare_busbar_sections(network1, network2, what))):
        if len(tmp) > 0:
            res[key] = tmp
    if what != "structure":
        projection = _compare_projection(network1, network2)
        if len(projection) > 0:
            res["projection"] = projection
        nb_bus, nb_bus2 = network1.total_bus(), network2.total_bus()
        if nb_bus != nb_bus2:
            # their limits cannot be compared bus for bus, and "setpoints" does not look at
            # the structure: said here, as for a kind whose two containers differ in size
            res["buses"] = {"size": (nb_bus, nb_bus2)}
        else:
            buses = {}
            _aux_compare_grid_vectors(buses, network1, network2, nb_bus, GRID_VECTORS_BUSES, tol)
            if len(buses) > 0:
                res["buses"] = buses
    for key in _KINDS:
        tmp = _compare_kind(network1, network2, key, what, tol)
        if len(tmp) > 0:
            res[key] = tmp
    return res
