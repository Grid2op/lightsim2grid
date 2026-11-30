# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

from functools import partial
import numpy as np


from ..lightsim2grid_cpp import LSGrid # type: ignore


# grid-level settings, read with `LSGrid.get_<name>()`: how a branch end's status is handled
ATTR_GRID_SETTINGS = [
    "ignore_status_global",
    "synch_status_both_side",
]


ATTR_SUBSTATIONS_INPUT = [
    "name",
    "id",
    "nb_max_busbars",
    "vn_kv"
]


# what every one-sided element (load, generator, static generator, storage unit, shunt,
# SVC) is compared on, on top of its own setpoints below
ATTR_1SIDE_INPUT = [
    "id",
    "name",
    "sub_id",
    "pos_topo_vect",
    "connected",
    "bus_id",
]


ATTR_GENS_INPUT = ATTR_1SIDE_INPUT + [
    "is_slack",
    'slack_weight',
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
    # left out of the slack only because it sat at an active limit (see
    # LSGrid.set_gen_can_participate_slack): 0 unless set
    "can_participate_slack_weight",
    # ... and how far beyond its limit (LSGrid.set_gen_can_participate_slack_overshoot): 0 unless set
    "can_participate_slack_overshoot_mw",
]


ATTR_SGENS_INPUT = ATTR_1SIDE_INPUT + [
    "min_p_mw",
    "max_p_mw",
    "target_p_mw",
    "target_q_mvar",
    "min_q_mvar",
    "max_q_mvar"
]


ATTR_LOADS_INPUT = ATTR_1SIDE_INPUT + [
    "target_p_mw",
    "target_q_mvar",
]


ATTR_STORAGES_INPUT = ATTR_1SIDE_INPUT + [
    "target_p_mw",
    "target_q_mvar",
    "is_slack",
    "slack_weight",
    # optional (NaN when the grid was never given any, see LSGrid.set_storage_p_limits),
    # and in the generator convention unlike `target_p_mw`: two NaN compare equal here,
    # so a grid without them is not reported as differing
    "min_p_mw",
    "max_p_mw",
    # see LSGrid.set_storage_can_participate_slack: 0 unless set
    "can_participate_slack_weight",
    # see LSGrid.set_storage_can_participate_slack_overshoot: 0 unless set
    "can_participate_slack_overshoot_mw",
]


ATTR_SHUNTS_INPUT = ATTR_1SIDE_INPUT + [
    "target_p_mw",
    "target_q_mvar",
]


ATTR_2SIDES_INPUT = [
    "name",
    "sub1_id",
    "sub2_id",
    "pos1_topo_vect",
    "pos2_topo_vect",
    "connected_global",
    "connected1",
    "connected2",
    "bus1_id",
    "bus2_id",
]


ATTR_LINES_INPUT = (ATTR_2SIDES_INPUT + 
    [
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
)


ATTR_TAFO_INPUT = (ATTR_LINES_INPUT + 
    [
        "is_tap_side_1",
        "ratio",
        "shift_rad",
    ]
)


ATTR_DCLINE_INPUT = (ATTR_2SIDES_INPUT +
    [
        "target_p1_mw",
        "p2_mw",
        "target_vm1_pu",
        "target_vm2_pu",
        "loss_pct",
        "loss_mw",
        "converters_mode",
        "p_setpoint_mw",
        "r_ohm",
        "nominal_v_kv",
        "droop_enabled",
        "droop_p0_mw",
        "droop_k_mw_per_rad",
        "pmax_1to2_mw",
        "pmax_2to1_mw",
        # frozen at its AC-emulation limit by a bake (see LSGrid.set_hvdc_ac_emulation_frozen):
        # False unless set
        "ac_emulation_frozen",
    ]
)


ATTR_SVC_INPUT = ATTR_1SIDE_INPUT + [
    "regulation_mode",
    "target_vm_pu",
    "target_q_mvar",
    "slope_pu",
    "b_min",
    "b_max",
    "regulated_bus_id",
    # the idle standby SVCs a caller flagged (see LSGrid.set_svc_standby): False / NaN
    # unless set, and two NaN compare equal here
    "standby",
    "standby_low_vm_pu",
    "standby_high_vm_pu",
    # the SVCs a caller flagged as frozen at a reactive limit (see LSGrid.set_svc_can_be_pv)
    "can_be_pv",
]


ATTR_STATION_INPUT = [
    "converter_type",
    "loss_factor",
    "voltage_regulator_on",
    "target_vm_pu",
    "target_p_mw",
    "target_q_mvar",
    "min_q_mvar",
    "max_q_mvar",
    "power_factor",
    # a VSC station a caller flagged as frozen at a reactive limit (LSGrid.set_hvdc_can_be_pv)
    "can_be_pv",
]


# A disconnected element keeps the bus it is reconnected on, but its info reports
# `bus_id` only while it is connected. These read that bus off the container instead:
# (container method returning the bus of every element, the info attribute telling
# whether that end is connected, the key the difference is reported under).
STORED_BUS_1SIDE = [("get_bus_id", "connected", "stored_bus_id")]
STORED_BUS_2SIDES = [("get_bus_id_side_1", "connected1", "stored_bus1_id"),
                     ("get_bus_id_side_2", "connected2", "stored_bus2_id")]


def __are_float_different(attr1, attr2, tol) -> bool:
    # NaN marks a value never set: two NaN are equal, a NaN and a number are not
    # (`abs(nan - x) > tol` alone is False, which hid the difference)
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
    
        
def _compare_grid_settings(network1: LSGrid, network2: LSGrid):
    res = {}
    for attr_nm in ATTR_GRID_SETTINGS:
        val1 = getattr(network1, f"get_{attr_nm}")()
        val2 = getattr(network2, f"get_{attr_nm}")()
        if val1 != val2:
            res[attr_nm] = val1, val2
    return res


def _compare_substations(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_sub = _aux_compare(
        network1,
        network2,
        "get_substations",
        ATTR_SUBSTATIONS_INPUT,
        tol,
    )
    return res_sub
    
    
def _compare_lines(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_lines =  _aux_compare(
        network1,
        network2,
        "get_lines",
        ATTR_LINES_INPUT,
        tol,
        STORED_BUS_2SIDES,
    )
    return res_lines
    
    
def _compare_trafos(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_trafos =  _aux_compare(
        network1,
        network2,
        "get_trafos",
        ATTR_TAFO_INPUT,
        tol,
        STORED_BUS_2SIDES,
    )
    return res_trafos


def _compare_dclines(network1: LSGrid, network2: LSGrid, tol=1e-8):
    meth_nm = "get_dclines"
    res_dclines =  _aux_compare(
        network1,
        network2,
        meth_nm,
        ATTR_DCLINE_INPUT,
        tol,
        STORED_BUS_2SIDES,
    )
    if "size" in res_dclines:
        return res_dclines

    for num, (el1, el2) in enumerate(zip(getattr(network1, meth_nm)(), getattr(network2, meth_nm)())):
        station1 = el1.station1
        station2 = el2.station1
        tmp = {}
        _aux_compare_one_el(tmp, ATTR_STATION_INPUT, station1, station2, tol)
        if len(tmp) > 0:
            res_dclines[f"{num}_station_side_1"] = tmp

        station1 = el1.station2
        station2 = el2.station2
        tmp = {}
        _aux_compare_one_el(tmp, ATTR_STATION_INPUT, station1, station2, tol)
        if len(tmp) > 0:
            res_dclines[f"{num}_station_side_2"] = tmp

    return res_dclines


def _compare_generators(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_gens =  _aux_compare(
        network1,
        network2,
        "get_generators",
        ATTR_GENS_INPUT,
        tol,
        STORED_BUS_1SIDE,
    )
    return res_gens


def _compare_static_generators(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_sgens =  _aux_compare(
        network1,
        network2,
        "get_static_generators",
        ATTR_SGENS_INPUT,
        tol,
        STORED_BUS_1SIDE,
    )
    return res_sgens


def _compare_svcs(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_svcs =  _aux_compare(
        network1,
        network2,
        "get_svcs",
        ATTR_SVC_INPUT,
        tol,
    )
    return res_svcs


def _compare_loads(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_loads =  _aux_compare(
        network1,
        network2,
        "get_loads",
        ATTR_LOADS_INPUT,
        tol,
        STORED_BUS_1SIDE,
    )
    return res_loads


def _compare_storages(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_sto =  _aux_compare(
        network1,
        network2,
        "get_storages",
        ATTR_STORAGES_INPUT,
        tol,
        STORED_BUS_1SIDE,
    )
    return res_sto


def _compare_shunts(network1: LSGrid, network2: LSGrid, tol=1e-8):
    res_sto =  _aux_compare(
        network1,
        network2,
        "get_shunts",
        ATTR_SHUNTS_INPUT,
        tol,
        STORED_BUS_1SIDE,
    )
    return res_sto


def compare_network_input(network1: LSGrid, network2: LSGrid, tol=1e-8):
    """
    This function tests that the two networks as argument have the same underlying grid.
    
    This means the same structure (same elements, connected to the same substations, with the same 
    physical properties) and also the same "setpoints" (*eg* same target active and reactive power 
    for every loads, same voltage setpoints for each generators etc.)
    
    A disconnected element still holds the bus it is reconnected on, which its ``bus_id``
    does not show: when an element (or a branch end) is disconnected in both grids, that bus
    is compared too, reported as ``stored_bus_id`` (``stored_bus1_id`` / ``stored_bus2_id``
    for a branch). SVCs are not covered: their container does not expose it.

    The grid-level settings deciding how a branch end's status is handled
    (``ignore_status_global``, ``synch_status_both_side``) are reported under
    ``grid_settings``.

    .. warning::
        It does not compare the output of a powerflows: no check is done for the "results" of powerflow,
        such as "res_p_mw" for generators.
        
    """
    res = {}
    settings = _compare_grid_settings(network1, network2)
    if len(settings) > 0:
        res["grid_settings"] = settings
    subs = _compare_substations(network1, network2, tol)
    if len(subs) > 0:
        res["substations"] = subs
    lines = _compare_lines(network1, network2, tol)
    if len(lines) > 0:
        res["lines"] = lines
    trafos = _compare_trafos(network1, network2, tol)
    if len(trafos) > 0:
        res["trafos"] = trafos
    dclines = _compare_dclines(network1, network2, tol)
    if len(dclines) > 0:
        res["dclines"] = dclines
    gens = _compare_generators(network1, network2, tol)
    if len(gens) > 0:
        res["generators"] = gens
    sgens = _compare_static_generators(network1, network2, tol)
    if len(sgens) > 0:
        res["static_generators"] = sgens
    loads = _compare_loads(network1, network2, tol)
    if len(loads) > 0:
        res["loads"] = loads
    stos = _compare_storages(network1, network2, tol)
    if len(stos) > 0:
        res["storages"] = stos
    shunts = _compare_shunts(network1, network2, tol)
    if len(shunts) > 0:
        res["shunts"] = shunts
    svcs = _compare_svcs(network1, network2, tol)
    if len(svcs) > 0:
        res["svcs"] = svcs
    return res
