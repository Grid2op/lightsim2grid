# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Grids with every element kind and every optional field set, and one mutation per set-point
field of `compare_network_input` (the oracle of GridDelta).

Not a test module: imported by test_compare_lsgrid_fields.py and test_grid_delta.py.
"""

import warnings

import numpy as np

from lightsim2grid.lightsim2grid_cpp import RegulationMode, SlackStatus
from lightsim2grid.tests._slack_helpers import forget_user_angle_ref_bus, join_slack_gen


# the section table the fixture gives shunt 0 (cumulative p and q of 0, 1, 2 sections)
SHUNT_SECTIONS_P = [0., 0., 0.]
SHUNT_SECTIONS_Q = [0., -9.5, -19.]
RATIO_TAP_TRAFO = 0
PHASE_TAP_TRAFO = 1


def _set_names(grid):
    for kind, getter, setter in [("load", "get_loads", "set_load_names"),
                                 ("gen", "get_generators", "set_gen_names"),
                                 ("sgen", "get_static_generators", "set_sgen_names"),
                                 ("storage", "get_storages", "set_storage_names"),
                                 ("shunt", "get_shunts", "set_shunt_names"),
                                 ("svc", "get_svcs", "set_svc_names"),
                                 ("line", "get_lines", "set_line_names"),
                                 ("trafo", "get_trafos", "set_trafo_names"),
                                 ("dcline", "get_dclines", "set_dcline_names")]:
        nb = len(getattr(grid, getter)())
        getattr(grid, setter)([f"{kind}_{i}" for i in range(nb)])


def _set_optional_fields(grid, rng):
    """every optional, grid-held field a converter may leave empty"""
    nb_gen = len(grid.get_generators())
    nb_line, nb_trafo = len(grid.get_lines()), len(grid.get_trafos())
    grid.set_line_current_limit_side1(rng.uniform(0.5, 1., nb_line))
    grid.set_line_current_limit_side2(rng.uniform(0.5, 1., nb_line))
    grid.set_trafo_current_limit_side1(rng.uniform(0.5, 1., nb_trafo))
    grid.set_trafo_current_limit_side2(rng.uniform(0.5, 1., nb_trafo))
    grid.set_gen_p_limits(np.full(nb_gen, -10.), np.full(nb_gen, 500.))
    range_max = rng.uniform(50., 100., nb_gen)
    range_max[0] = np.nan
    grid.set_gen_reactive_range_max(range_max)
    raw_q = np.full(nb_gen, np.nan)
    raw_q[1] = 3.
    grid.set_gen_raw_target_q(raw_q)
    nb_dc = len(grid.get_dclines())
    if nb_dc:
        grid.set_station_reactive_range_max(rng.uniform(10., 20., nb_dc), rng.uniform(10., 20., nb_dc))
    nb_bus = grid.total_bus()
    vn = np.asarray(grid.get_bus_vn_kv())
    grid.set_bus_voltage_limits(0.9 * vn, 1.1 * vn)
    grid.set_gen_capability_curves(np.array([1, 1, 1]), np.array([0., 50., 100.]),
                                   np.array([-40., -30., -20.]), np.array([40., 35., 30.]))
    for sto_id in range(len(grid.get_storages())):
        grid.set_storage_q_limits(sto_id, -5., 5.)
        grid.change_v_storage(sto_id, 1.0)
    nb_svc = len(grid.get_svcs())
    if nb_svc:
        grid.set_svc_standby([True] * nb_svc, np.full(nb_svc, 0.9), np.full(nb_svc, 1.1),
                             np.full(nb_svc, 0.95), np.full(nb_svc, 1.05))


def build_case14_full(seed=0):
    """IEEE 14 (pandapower) on two busbars per substation, with a static generator, a
    storage unit, an HVDC line, an SVC, tap changers on two transformers, shunt sections,
    a second slack participant and every optional field set"""
    import pandapower as pp
    import pandapower.networks as pn
    from lightsim2grid.network import init_from_pandapower
    rng = np.random.default_rng(seed)
    net = pn.case14()
    pp.create_sgen(net, bus=4, p_mw=3., q_mvar=1.)
    pp.create_sgen(net, bus=11, p_mw=2., q_mvar=0.5)
    pp.create_storage(net, bus=13, p_mw=1., max_e_mwh=10.)
    pp.create_dcline(net, from_bus=3, to_bus=12, p_mw=5., loss_percent=1., loss_mw=0.5,
                     vm_from_pu=1.01, vm_to_pu=1.01)
    n_sub = len(net.bus)
    for bus in range(n_sub):
        pp.create_bus(net, vn_kv=net.bus.loc[bus, "vn_kv"])
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        grid = init_from_pandapower(net, n_sub=n_sub, n_busbar_per_sub=2)

    # an SVC in voltage mode at substation 9, regulating its own bus
    svc_bus = np.array([9], dtype=np.int32)
    grid.init_svcs([1], np.array([1.02]), np.array([0.]), np.array([0.]),
                   np.array([-1.]), np.array([1.]), svc_bus, svc_bus)
    grid.set_svc_to_subid(np.array([9]))

    # tap changers
    rho = [0.95, 0.975, 1., 1.025, 1.05]
    zeros = [0.] * 5
    grid.set_trafo_ratio_tap_changer(RATIO_TAP_TRAFO, -2, 0, rho, zeros, zeros, zeros, zeros)
    lv_bus = grid.get_trafos()[RATIO_TAP_TRAFO].bus2_id
    grid.set_trafo_ratio_tap_regulation(RATIO_TAP_TRAFO, False, 1.0, 0.01, lv_bus)
    grid.set_trafo_phase_tap_changer(PHASE_TAP_TRAFO, -1, 0, [1., 1., 1.], [-2., 0., 2.],
                                     [0.] * 3, [0.] * 3, [0.] * 3, [0.] * 3)
    grid.set_trafo_phase_tap_regulation(PHASE_TAP_TRAFO, RegulationMode.FIXED, False, 0., 0., 1)

    # shunt sections, and what they regulate
    shunt = grid.get_shunts()[0]
    grid.set_shunt_sections(0, 1, SHUNT_SECTIONS_P, SHUNT_SECTIONS_Q, 0)
    grid.set_shunt_section_regulation(0, False, 1.0, 0.01, shunt.bus_id)

    # a second slack participant
    join_slack_gen(grid, 1, 0.5)

    _set_names(grid)
    _set_optional_fields(grid, rng)
    grid.check_grid()
    return grid


def build_exotic_full(seed=0):
    """the IEEE 14 grid of `_exotic_elements_case_ls` (an SVC, a storage unit, three HVDC
    lines, a phase shifter), one busbar per substation, with substation ids, names and the
    optional fields"""
    from lightsim2grid.tests._exotic_elements_case_ls import build_exotic_elements_case_grid
    rng = np.random.default_rng(seed)
    grid = build_exotic_elements_case_grid()
    n_sub = grid.get_n_sub()
    # one busbar per substation: a bus is its substation
    for getter, setter in [("get_loads", "set_load_to_subid"), ("get_generators", "set_gen_to_subid"),
                           ("get_static_generators", "set_sgen_to_subid"),
                           ("get_storages", "set_storage_to_subid"), ("get_shunts", "set_shunt_to_subid"),
                           ("get_svcs", "set_svc_to_subid")]:
        container = getattr(grid, getter)()
        getattr(grid, setter)(np.asarray(container.get_bus_id(), dtype=int) % n_sub)
    for getter, setter1, setter2 in [("get_lines", "set_line_to_sub1_id", "set_line_to_sub2_id"),
                                     ("get_trafos", "set_trafo_to_sub1_id", "set_trafo_to_sub2_id"),
                                     ("get_dclines", "set_dcline_to_sub1_id", "set_dcline_to_sub2_id")]:
        container = getattr(grid, getter)()
        getattr(grid, setter1)(np.asarray(container.get_bus_id_side_1(), dtype=int) % n_sub)
        getattr(grid, setter2)(np.asarray(container.get_bus_id_side_2(), dtype=int) % n_sub)
    _set_names(grid)
    _set_optional_fields(grid, rng)
    grid.check_grid()
    return grid


# ---- one mutation per set-point field ---------------------------------------------------
# Each takes (grid, rng), changes that field of one element (or of the grid), and returns
# False when it cannot be applied to this grid (no such element, one busbar per substation).

def _other_busbar(grid, bus):
    n_sub, nb_busbar = grid.get_n_sub(), grid._max_nb_bus_per_sub
    if nb_busbar < 2:
        return None
    sub, busbar = bus % n_sub, bus // n_sub
    return sub + ((busbar + 1) % nb_busbar) * n_sub


def _pick(rng, container, cond=None):
    ids = [el.id for el in container if cond is None or cond(el)]
    if not ids:
        return None
    return int(rng.choice(ids))


def _toggle_one_side(kind, deact, react):
    def fun(grid, rng):
        i = _pick(rng, getattr(grid, kind)())
        if i is None:
            return False
        if getattr(grid, kind)()[i].connected:
            getattr(grid, deact)(i)
        else:
            getattr(grid, react)(i)
        return True
    return fun


def _move_one_side(kind, mover):
    def fun(grid, rng):
        container = getattr(grid, kind)()
        i = _pick(rng, container)
        if i is None:
            return False
        new_bus = _other_busbar(grid, int(container.get_bus_id()[i]))
        if new_bus is None:
            return False
        getattr(grid, mover)(i, new_bus)
        return True
    return fun


def _move_side(kind, side, mover):
    def fun(grid, rng):
        container = getattr(grid, kind)()
        i = _pick(rng, container)
        if i is None:
            return False
        bus = container.get_bus_id_side_1()[i] if side == 1 else container.get_bus_id_side_2()[i]
        new_bus = _other_busbar(grid, int(bus))
        if new_bus is None:
            return False
        getattr(grid, mover)(i, new_bus)
        return True
    return fun


def _toggle_global(kind, deact, react):
    def fun(grid, rng):
        i = _pick(rng, getattr(grid, kind)())
        if i is None:
            return False
        if getattr(grid, kind)()[i].connected_global:
            getattr(grid, deact)(i)
        else:
            getattr(grid, react)(i)
        return True
    return fun


def _toggle_side(kind, side, deact, react):
    def fun(grid, rng):
        i = _pick(rng, getattr(grid, kind)())
        if i is None:
            return False
        el = getattr(grid, kind)()[i]
        if getattr(el, f"connected{side}"):
            getattr(grid, deact)(i)
        else:
            getattr(grid, react)(i)
        return True
    return fun


def _setter(kind, attr, setter, new_value, cond=None):
    """setter(grid, i, new_value(el, rng))"""
    def fun(grid, rng):
        i = _pick(rng, getattr(grid, kind)(), cond)
        if i is None:
            return False
        el = getattr(grid, kind)()[i]
        setter(grid, i, new_value(el, rng))
        return True
    return fun


def _vector(kind, attr, setter, new_value, cond=None):
    """setter(grid, the whole vector of `attr` with one entry changed)"""
    def fun(grid, rng):
        container = getattr(grid, kind)()
        i = _pick(rng, container, cond)
        if i is None:
            return False
        vect = [getattr(el, attr) for el in container]
        vect[i] = new_value(container[i], rng)
        setter(grid, vect)
        return True
    return fun


def _grid_vector(getter, setter, nb):
    """a per-element vector the grid holds (empty: none)"""
    def fun(grid, rng):
        n = nb(grid)
        if n == 0:
            return False
        vect = np.asarray(getter(grid), dtype=float)
        if vect.shape[0] == 0:
            vect = np.full(n, np.nan)
        i = int(rng.integers(n))
        vect = vect.copy()
        vect[i] = (vect[i] if np.isfinite(vect[i]) else 10.) + 1.
        setter(grid, vect)
        return True
    return fun


def _plus(delta):
    return lambda value: (value if np.isfinite(value) else 0.) + delta


def _not_slack(el):
    return not el.is_slack


def _slack_mutations(kind_key, getter, prefix):
    """can_join_slack, slack_weight and slack_status, each through its own setter (LSGrid.set_gen_can_join_slack,
    ...). can_join_slack is toggled on a unit the Newton does not share on, so that a slack unit
    never loses its weight check; slack_weight grows, which a slack unit accepts too"""
    def held(el, rng):
        return SlackStatus.NO_SHARE if int(el.slack_status) in (int(SlackStatus.AT_LOWER_BOUND),
                                                                 int(SlackStatus.AT_UPPER_BOUND)) \
            else SlackStatus.AT_UPPER_BOUND
    return [
        (kind_key, "can_join_slack", _setter(getter, "", lambda g, i, v: getattr(g, f"set_{prefix}_can_join_slack")(i, v),
                                             lambda el, r: not el.can_join_slack, _not_slack)),
        (kind_key, "slack_weight", _setter(getter, "", lambda g, i, v: getattr(g, f"set_{prefix}_slack_weight")(i, v),
                                           lambda el, r: el.slack_weight + 0.5)),
        (kind_key, "slack_status", _setter(getter, "", lambda g, i, v: getattr(g, f"set_{prefix}_slack_status")(i, v), held)),
    ]


def _shunt_min_section(grid, rng):
    shunts = grid.get_shunts()
    if len(shunts) == 0 or not shunts[0].has_sections or shunts[0].max_section_count < 1:
        return False
    el = shunts[0]
    if len(SHUNT_SECTIONS_Q) != el.max_section_count:
        return False
    new_min = 1 if el.min_section_count == 0 else 0
    grid.set_shunt_sections(0, max(el.section_count, new_min), SHUNT_SECTIONS_P, SHUNT_SECTIONS_Q, new_min)
    return True


def _shunt_regulation(field):
    def fun(grid, rng):
        shunts = grid.get_shunts()
        if len(shunts) == 0:
            return False
        el = shunts[0]
        args = {"regulating": el.regulating, "target_vm_pu": el.target_vm_pu,
                "target_deadband_pu": el.target_deadband_pu, "regulated_bus": el.regulated_bus}
        if field == "regulating":
            args[field] = not args[field]
        elif field == "regulated_bus":
            args[field] = (el.regulated_bus + 1) % grid.get_n_sub()
        else:
            args[field] = _plus(0.01)(args[field])
        grid.set_shunt_section_regulation(0, args["regulating"], args["target_vm_pu"],
                                          args["target_deadband_pu"], args["regulated_bus"])
        return True
    return fun


def _svc_standby(field):
    def fun(grid, rng):
        svcs = grid.get_svcs()
        if len(svcs) == 0:
            return False
        names = ["standby", "standby_low_vm_pu", "standby_high_vm_pu",
                 "standby_low_target_vm_pu", "standby_high_target_vm_pu"]
        vects = {nm: [getattr(el, nm) for el in svcs] for nm in names}
        i = int(rng.integers(len(svcs)))
        if field == "standby":
            vects[field][i] = not vects[field][i]
        else:
            vects[field][i] = vects[field][i] + 0.01
        grid.set_svc_standby(vects["standby"], *[np.array(vects[nm], dtype=float) for nm in names[1:]])
        return True
    return fun


def _trafo_ratio_regulation(field):
    def fun(grid, rng):
        el = grid.get_trafos()[RATIO_TAP_TRAFO]
        if not el.has_ratio_tap_changer:
            return False
        args = {"ratio_regulating": el.ratio_regulating, "ratio_target": el.ratio_target,
                "ratio_deadband": el.ratio_deadband, "ratio_regulated": el.ratio_regulated}
        if field == "ratio_regulating":
            args[field] = not args[field]
        elif field == "ratio_regulated":
            args[field] = (el.ratio_regulated + 1) % grid.get_n_sub()
        else:
            args[field] = _plus(0.01)(args[field])
        grid.set_trafo_ratio_tap_regulation(RATIO_TAP_TRAFO, args["ratio_regulating"], args["ratio_target"],
                                            args["ratio_deadband"], args["ratio_regulated"])
        return True
    return fun


def _trafo_phase_regulation(field):
    def fun(grid, rng):
        el = grid.get_trafos()[PHASE_TAP_TRAFO]
        if not el.has_phase_tap_changer:
            return False
        args = {"phase_regulation_mode": el.phase_regulation_mode, "phase_regulating": el.phase_regulating,
                "phase_target": el.phase_target, "phase_deadband": el.phase_deadband,
                "phase_regulated": el.phase_regulated}
        if field == "phase_regulation_mode":
            args[field] = (RegulationMode.ACTIVE_POWER if el.phase_regulation_mode == RegulationMode.FIXED
                           else RegulationMode.FIXED)
        elif field == "phase_regulating":
            args[field] = not args[field]
        elif field == "phase_regulated":
            args[field] = 2 if el.phase_regulated == 1 else 1
        else:
            args[field] = _plus(1.)(args[field])
        grid.set_trafo_phase_tap_regulation(PHASE_TAP_TRAFO, args["phase_regulation_mode"], args["phase_regulating"],
                                            args["phase_target"], args["phase_deadband"], args["phase_regulated"])
        return True
    return fun


def _tap(attr, changer, trafo_id, has):
    def fun(grid, rng):
        el = grid.get_trafos()[trafo_id]
        if not getattr(el, has):
            return False
        low = getattr(el, attr.replace("tap_position", "low_tap"))
        high = getattr(el, attr.replace("tap_position", "high_tap"))
        pos = getattr(el, attr)
        getattr(grid, changer)(trafo_id, pos + 1 if pos < high else low)
        return True
    return fun


def _line_parameter(attr):
    """r_pu, x_pu, h1_pu or h2_pu of a line, through update_one_powerline_parameters"""
    def fun(grid, rng):
        i = int(rng.integers(len(grid.get_lines())))
        el = grid.get_lines()[i]
        values = {"r_pu": el.r_pu, "x_pu": el.x_pu, "h1_pu": el.h1_pu, "h2_pu": el.h2_pu}
        values[attr] = values[attr] * 1.1 + (complex(1e-4, 1e-3) if attr.startswith("h") else 1e-3)
        grid.update_one_powerline_parameters(i, values["r_pu"], values["x_pu"], values["h1_pu"], values["h2_pu"])
        return True
    return fun


def _trafo_neutral(attr, trafo_id=None):
    """a neutral value of a transformer (the one its taps apply to): its impedance through
    update_one_trafo_parameters_full, its ratio through change_trafo_neutral_ratio. On a
    transformer with tap changers when `trafo_id` is given"""
    def fun(grid, rng):
        trafos = grid.get_trafos()
        i = int(rng.integers(len(trafos))) if trafo_id is None else trafo_id
        if trafo_id is not None and not (trafos[i].has_ratio_tap_changer or trafos[i].has_phase_tap_changer):
            return False
        if attr == "neutral_ratio":
            grid.change_trafo_neutral_ratio(i, trafos.get_neutral_ratio()[i] * 1.01)
            return True
        values = {nm: getattr(trafos, f"get_{nm}")()[i] for nm in ("neutral_r_pu", "neutral_x_pu", "neutral_h1_pu", "neutral_h2_pu")}
        values[attr] = values[attr] * 1.1 + (complex(1e-4, 1e-3) if "_h" in attr else 1e-3)
        grid.update_one_trafo_parameters_full(i, values["neutral_r_pu"], values["neutral_x_pu"],
                                              values["neutral_h1_pu"], values["neutral_h2_pu"])
        return True
    return fun


def _hvdc_setpoint(field):
    def fun(grid, rng):
        i = _pick(rng, grid.get_dclines())
        if i is None:
            return False
        el = grid.get_dclines()[i]
        mode, p = el.converters_mode, el.p_setpoint_mw
        if field == "converters_mode":
            mode = 1 - mode
        else:
            p = p + 1.
        grid.set_hvdc_active_power_setpoint(i, int(mode), p)
        return True
    return fun


def _hvdc_droop(field):
    def fun(grid, rng):
        i = _pick(rng, grid.get_dclines())
        if i is None:
            return False
        el = grid.get_dclines()[i]
        p0, k_deg = el.droop_p0_mw, el.droop_k_mw_per_rad * np.pi / 180.
        if field == "droop_p0_mw":
            p0 += 1.
        else:
            k_deg += 1.
        grid.set_hvdc_droop_parameters(i, p0, k_deg)
        return True
    return fun


def _hvdc_pmax(field):
    def fun(grid, rng):
        i = _pick(rng, grid.get_dclines())
        if i is None:
            return False
        el = grid.get_dclines()[i]
        p12, p21 = el.pmax_1to2_mw, el.pmax_2to1_mw
        if field == "pmax_1to2_mw":
            p12 = _plus(1.)(p12)
        else:
            p21 = _plus(1.)(p21)
        grid.set_hvdc_droop_pmax(i, p12, p21)
        return True
    return fun


def _station(field, side):
    def fun(grid, rng):
        dclines = grid.get_dclines()
        vsc = lambda el: getattr(el, f"station{side}").converter_type == 0
        i = _pick(rng, dclines, vsc if field in ("voltage_regulator_on", "target_q_mvar", "can_be_pv") else None)
        if i is None:
            return False
        st = getattr(dclines[i], f"station{side}")
        if field == "voltage_regulator_on":
            grid.set_hvdc_station_voltage_regulator_on(i, side, not st.voltage_regulator_on)
        elif field == "target_q_mvar":
            grid.change_hvdc_station_q(i, side, st.target_q_mvar + 1.)
        elif field in ("min_q_mvar", "max_q_mvar"):
            lo, hi = st.min_q_mvar, st.max_q_mvar
            if field == "min_q_mvar":
                lo = lo - 1. if np.isfinite(lo) and abs(lo) < 1e6 else -100.
            else:
                hi = hi + 1. if np.isfinite(hi) and abs(hi) < 1e6 else 100.
            grid.set_hvdc_station_q_limits(i, side, lo, hi)
        elif field == "power_factor":
            pf = [dclines[i].station1.power_factor, dclines[i].station2.power_factor]
            pf[side - 1] = 0.9 if pf[side - 1] != 0.9 else 0.8
            grid.set_hvdc_power_factors(i, pf[0], pf[1])
        elif field == "can_be_pv":
            flags = [[el.station1.can_be_pv for el in dclines], [el.station2.can_be_pv for el in dclines]]
            flags[side - 1][i] = not flags[side - 1][i]
            grid.set_hvdc_can_be_pv(flags[0], flags[1])
        return True
    return fun


def _station_range(side):
    def fun(grid, rng):
        nb = len(grid.get_dclines())
        if nb == 0:
            return False
        vects = [np.asarray(grid.get_station_reactive_range_max(s), dtype=float) for s in (1, 2)]
        vects = [v.copy() if v.shape[0] else np.full(nb, np.nan) for v in vects]
        i = int(rng.integers(nb))
        vects[side - 1][i] = _plus(1.)(vects[side - 1][i])
        grid.set_station_reactive_range_max(vects[0], vects[1])
        return True
    return fun


def _bus_limit(which):
    def fun(grid, rng):
        vmin = np.asarray(grid.get_bus_vmin_kv(), dtype=float).copy()
        vmax = np.asarray(grid.get_bus_vmax_kv(), dtype=float).copy()
        i = int(rng.integers(grid.total_bus()))
        if which == "vmin_kv":
            vmin[i] -= 1.
        else:
            vmax[i] += 1.
        grid.set_bus_voltage_limits(vmin, vmax)
        return True
    return fun


def _angle_ref_bus(grid, rng):
    """another bus for the angle reference, the user's choice or the rule's as it was"""
    by_user = grid.get_angle_ref_bus_by_user()
    buses = [gen.bus_id for gen in grid.get_generators() if gen.connected]
    bus = next(b for b in buses if b != grid.get_angle_ref_bus())
    grid.set_angle_ref_bus(bus)
    if not by_user:
        forget_user_angle_ref_bus(grid)
    return True


def _angle_ref_bus_by_user(grid, rng):
    """the angle reference on the same bus, the user's choice made the rule's or the reverse
    (none chosen yet: one bus, the user's choice)"""
    bus = grid.get_angle_ref_bus()
    if bus < 0:
        grid.set_angle_ref_bus(grid.get_generators()[0].bus_id)
    elif grid.get_angle_ref_bus_by_user():
        forget_user_angle_ref_bus(grid)
    else:
        grid.set_angle_ref_bus(bus)
    return True


def _toggle_flag(name):
    def fun(grid, rng):
        getattr(grid, f"set_{name}")(not getattr(grid, f"get_{name}")())
        return True
    return fun


def _q_limits(kind, setter, which, cond=None):
    def fun(grid, rng):
        i = _pick(rng, getattr(grid, kind)(), cond)
        if i is None:
            return False
        el = getattr(grid, kind)()[i]
        lo, hi = el.min_q_mvar, el.max_q_mvar
        if which == "min":
            lo = lo - 1. if np.isfinite(lo) else -100.
        else:
            hi = hi + 1. if np.isfinite(hi) else 100.
        getattr(grid, setter)(i, lo, hi)
        return True
    return fun


def _p_limits(kind, setter, which):
    def fun(grid, rng):
        container = getattr(grid, kind)()
        i = _pick(rng, container)
        if i is None:
            return False
        lo = np.array([el.min_p_mw for el in container], dtype=float)
        hi = np.array([el.max_p_mw for el in container], dtype=float)
        if which == "min":
            lo[i] = _plus(-1.)(lo[i])
        else:
            hi[i] = _plus(1.)(hi[i])
        getattr(grid, setter)(lo, hi)
        return True
    return fun


def _sgen_limit(attr):
    def fun(grid, rng):
        i = _pick(rng, grid.get_static_generators())
        if i is None:
            return False
        el = grid.get_static_generators()[i]
        vals = {nm: getattr(el, nm) for nm in ("min_p_mw", "max_p_mw", "min_q_mvar", "max_q_mvar")}
        vals[attr] = _plus(1.)(vals[attr])
        grid.set_sgen_limits(i, vals["min_p_mw"], vals["max_p_mw"], vals["min_q_mvar"], vals["max_q_mvar"])
        return True
    return fun


def _one_side_mutations(kind_key, getter, deact, react, mover):
    return [(kind_key, "connected", _toggle_one_side(getter, deact, react)),
            (kind_key, "bus_id", _move_one_side(getter, mover))]


def _two_sides_mutations(kind_key, getter, prefix, react_side=None):
    react_side = react_side or prefix
    return [(kind_key, "connected_global", _toggle_global(getter, f"deactivate_{prefix}", f"reactivate_{prefix}")),
            (kind_key, "connected1", _toggle_side(getter, 1, f"deactivate_{prefix}_side1", f"reactivate_{react_side}_side1")),
            (kind_key, "connected2", _toggle_side(getter, 2, f"deactivate_{prefix}_side2", f"reactivate_{react_side}_side2")),
            (kind_key, "bus1_id", _move_side(getter, 1, f"change_bus1_{prefix}")),
            (kind_key, "bus2_id", _move_side(getter, 2, f"change_bus2_{prefix}"))]


GEN, SGEN, LOAD, STO, SHUNT, SVC = ("get_generators", "get_static_generators", "get_loads", "get_storages",
                                    "get_shunts", "get_svcs")

# (key in compare_network_input's result, field, mutation); a station field is reported under
# "dclines", the grid-held per-element vectors under their element, the bus limits under "buses"
MUTATIONS = (
    _one_side_mutations("loads", LOAD, "deactivate_load", "reactivate_load", "change_bus_load") + [
        ("loads", "target_p_mw", _setter(LOAD, "target_p_mw", lambda g, i, v: g.change_p_load(i, v), lambda el, r: el.target_p_mw + 1.)),
        ("loads", "target_q_mvar", _setter(LOAD, "target_q_mvar", lambda g, i, v: g.change_q_load(i, v), lambda el, r: el.target_q_mvar + 1.)),
    ] + _slack_mutations("loads", LOAD, "load") +
    _one_side_mutations("static_generators", SGEN, "deactivate_sgen", "reactivate_sgen", "change_bus_sgen") + [
        ("static_generators", "target_p_mw", _setter(SGEN, "", lambda g, i, v: g.change_p_sgen(i, v), lambda el, r: el.target_p_mw + 1.)),
        ("static_generators", "target_q_mvar", _setter(SGEN, "", lambda g, i, v: g.change_q_sgen(i, v), lambda el, r: el.target_q_mvar + 1.)),
    ] + [("static_generators", attr, _sgen_limit(attr)) for attr in ("min_p_mw", "max_p_mw", "min_q_mvar", "max_q_mvar")] +
    _slack_mutations("static_generators", SGEN, "sgen") +
    _one_side_mutations("generators", GEN, "deactivate_gen", "reactivate_gen", "change_bus_gen") + [
        ("generators", "voltage_regulator_on", _setter(GEN, "", lambda g, i, v: g.set_gen_voltage_regulator_on(i, v), lambda el, r: not el.voltage_regulator_on)),
        ("generators", "target_vm_pu", _setter(GEN, "", lambda g, i, v: g.change_v_gen(i, v), lambda el, r: el.target_vm_pu + 0.01)),
        ("generators", "target_p_mw", _setter(GEN, "", lambda g, i, v: g.change_p_gen_keep_slack(i, v), lambda el, r: el.target_p_mw + 1.)),
        ("generators", "target_q_mvar", _setter(GEN, "", lambda g, i, v: g.change_q_gen(i, v), lambda el, r: el.target_q_mvar + 1.)),
        ("generators", "min_q_mvar", _q_limits(GEN, "set_gen_q_limits", "min")),
        ("generators", "max_q_mvar", _q_limits(GEN, "set_gen_q_limits", "max")),
        ("generators", "min_p_mw", _p_limits(GEN, "set_gen_p_limits", "min")),
        ("generators", "max_p_mw", _p_limits(GEN, "set_gen_p_limits", "max")),
        ("generators", "can_be_pv", _vector(GEN, "can_be_pv", lambda g, v: g.set_gen_can_be_pv(v), lambda el, r: not el.can_be_pv)),
        ("generators", "regulated_bus_id", _setter(GEN, "", lambda g, i, v: g.set_gen_regulated_bus(i, v),
                                                   lambda el, r: (el.regulated_bus_id + 1) % 14)),
        ("generators", "reactive_key", _setter(GEN, "", lambda g, i, v: g.set_gen_reactive_key(i, v), lambda el, r: _plus(1.)(el.reactive_key) + 1.)),
        ("generators", "reactive_range_max", _grid_vector(lambda g: g.get_gen_reactive_range_max(),
                                                          lambda g, v: g.set_gen_reactive_range_max(v), lambda g: len(g.get_generators()))),
        ("generators", "raw_target_q", _grid_vector(lambda g: g.get_gen_raw_target_q(),
                                                    lambda g, v: g.set_gen_raw_target_q(v), lambda g: len(g.get_generators()))),
    ] + _slack_mutations("generators", GEN, "gen") +
    _one_side_mutations("storages", STO, "deactivate_storage", "reactivate_storage", "change_bus_storage") + [
        ("storages", "target_p_mw", _setter(STO, "", lambda g, i, v: g.change_p_storage(i, v), lambda el, r: el.target_p_mw + 1.)),
        ("storages", "target_q_mvar", _setter(STO, "", lambda g, i, v: g.change_q_storage(i, v), lambda el, r: el.target_q_mvar + 1.)),
        ("storages", "min_p_mw", _p_limits(STO, "set_storage_p_limits", "min")),
        ("storages", "max_p_mw", _p_limits(STO, "set_storage_p_limits", "max")),
        ("storages", "voltage_regulator_on", _setter(STO, "", lambda g, i, v: g.set_storage_voltage_regulator_on(i, v), lambda el, r: not el.voltage_regulator_on)),
        ("storages", "target_vm_pu", _setter(STO, "", lambda g, i, v: g.change_v_storage(i, v), lambda el, r: _plus(0.01)(el.target_vm_pu))),
        ("storages", "min_q_mvar", _q_limits(STO, "set_storage_q_limits", "min")),
        ("storages", "max_q_mvar", _q_limits(STO, "set_storage_q_limits", "max")),
    ] + _slack_mutations("storages", STO, "storage") +
    _one_side_mutations("shunts", SHUNT, "deactivate_shunt", "reactivate_shunt", "change_bus_shunt") + [
        ("shunts", "target_p_mw", _setter(SHUNT, "", lambda g, i, v: g.change_p_shunt(i, v), lambda el, r: el.target_p_mw + 1.)),
        ("shunts", "target_q_mvar", _setter(SHUNT, "", lambda g, i, v: g.change_q_shunt(i, v), lambda el, r: el.target_q_mvar + 1.)),
        ("shunts", "section_count", _setter(SHUNT, "", lambda g, i, v: g.change_shunt_section_count(i, v),
                                            lambda el, r: el.section_count - 1 if el.section_count > el.min_section_count else el.section_count + 1,
                                            lambda el: el.has_sections and el.max_section_count > 0)),
        ("shunts", "min_section_count", _shunt_min_section),
        ("shunts", "regulating", _shunt_regulation("regulating")),
        ("shunts", "target_vm_pu", _shunt_regulation("target_vm_pu")),
        ("shunts", "target_deadband_pu", _shunt_regulation("target_deadband_pu")),
        ("shunts", "regulated_bus", _shunt_regulation("regulated_bus")),
    ] +
    _one_side_mutations("svcs", SVC, "deactivate_svc", "reactivate_svc", "change_bus_svc") + [
        ("svcs", "regulation_mode", _setter(SVC, "", lambda g, i, v: g.set_svc_regulation_mode(i, v), lambda el, r: 2 if int(el.regulation_mode) == 1 else 1)),
        ("svcs", "target_vm_pu", _setter(SVC, "", lambda g, i, v: g.change_v_svc(i, v), lambda el, r: el.target_vm_pu + 0.01)),
        ("svcs", "target_q_mvar", _setter(SVC, "", lambda g, i, v: g.change_q_svc(i, v), lambda el, r: el.target_q_mvar + 1.)),
        ("svcs", "slope_pu", _setter(SVC, "", lambda g, i, v: g.set_svc_slope(i, v), lambda el, r: el.slope_pu + 0.01)),
        ("svcs", "b_min", _setter(SVC, "", lambda g, i, v: g.set_svc_b_limits(i, v[0], v[1]), lambda el, r: (el.b_min - 0.1, el.b_max))),
        ("svcs", "b_max", _setter(SVC, "", lambda g, i, v: g.set_svc_b_limits(i, v[0], v[1]), lambda el, r: (el.b_min, el.b_max + 0.1))),
        ("svcs", "regulated_bus_id", _setter(SVC, "", lambda g, i, v: g.set_svc_regulated_bus(i, v), lambda el, r: (el.regulated_bus_id + 1) % 14)),
    ] + [("svcs", field, _svc_standby(field)) for field in ("standby", "standby_low_vm_pu", "standby_high_vm_pu",
                                                            "standby_low_target_vm_pu", "standby_high_target_vm_pu")] + [
        ("svcs", "b0_pu", _vector(SVC, "b0_pu", lambda g, v: g.set_svc_b0(np.array(v, dtype=float)), lambda el, r: el.b0_pu + 0.01)),
        ("svcs", "can_be_pv", _vector(SVC, "can_be_pv", lambda g, v: g.set_svc_can_be_pv(v), lambda el, r: not el.can_be_pv)),
    ] +
    _two_sides_mutations("lines", "get_lines", "powerline") + [
        ("lines", "limit_a1_ka", _vector("get_lines", "limit_a1_ka", lambda g, v: g.set_line_current_limit_side1(np.array(v)), lambda el, r: el.limit_a1_ka + 0.1)),
        ("lines", "limit_a2_ka", _vector("get_lines", "limit_a2_ka", lambda g, v: g.set_line_current_limit_side2(np.array(v)), lambda el, r: el.limit_a2_ka + 0.1)),
    ] + [("lines", attr, _line_parameter(attr)) for attr in ("r_pu", "x_pu", "h1_pu", "h2_pu")] +
    _two_sides_mutations("trafos", "get_trafos", "trafo") + [
        ("trafos", "limit_a1_ka", _vector("get_trafos", "limit_a1_ka", lambda g, v: g.set_trafo_current_limit_side1(np.array(v)), lambda el, r: el.limit_a1_ka + 0.1)),
        ("trafos", "limit_a2_ka", _vector("get_trafos", "limit_a2_ka", lambda g, v: g.set_trafo_current_limit_side2(np.array(v)), lambda el, r: el.limit_a2_ka + 0.1)),
        ("trafos", "ratio", _setter("get_trafos", "", lambda g, i, v: g.change_ratio_trafo(i, v), lambda el, r: el.ratio + 0.01)),
        ("trafos", "shift_rad", _setter("get_trafos", "", lambda g, i, v: g.change_shift_trafo(i, v), lambda el, r: el.shift_rad + 0.01)),
        ("trafos", "ratio_tap_position", _tap("ratio_tap_position", "change_trafo_ratio_tap", RATIO_TAP_TRAFO, "has_ratio_tap_changer")),
        ("trafos", "phase_tap_position", _tap("phase_tap_position", "change_trafo_phase_tap", PHASE_TAP_TRAFO, "has_phase_tap_changer")),
    ] + [("trafos", field, _trafo_ratio_regulation(field)) for field in ("ratio_regulating", "ratio_target",
                                                                         "ratio_deadband", "ratio_regulated")] +
    [("trafos", field, _trafo_phase_regulation(field)) for field in ("phase_regulation_mode", "phase_regulating",
                                                                     "phase_target", "phase_deadband", "phase_regulated")] +
    [("trafos", attr, _trafo_neutral(attr)) for attr in ("neutral_r_pu", "neutral_x_pu", "neutral_h1_pu",
                                                         "neutral_h2_pu", "neutral_ratio")] +
    # on the transformers with tap changers (the taps apply to the neutral values)
    [("trafos", attr, _trafo_neutral(attr, trafo_id)) for trafo_id in (RATIO_TAP_TRAFO, PHASE_TAP_TRAFO)
     for attr in ("neutral_x_pu", "neutral_ratio")] +
    _two_sides_mutations("dclines", "get_dclines", "dcline") + [
        ("dclines", "converters_mode", _hvdc_setpoint("converters_mode")),
        ("dclines", "p_setpoint_mw", _hvdc_setpoint("p_setpoint_mw")),
        ("dclines", "target_vm1_pu", _setter("get_dclines", "", lambda g, i, v: g.change_v1_dcline(i, v), lambda el, r: el.target_vm1_pu + 0.01)),
        ("dclines", "target_vm2_pu", _setter("get_dclines", "", lambda g, i, v: g.change_v2_dcline(i, v), lambda el, r: el.target_vm2_pu + 0.01)),
        ("dclines", "droop_enabled", _setter("get_dclines", "", lambda g, i, v: g.set_hvdc_droop_enabled(i, v), lambda el, r: not el.droop_enabled,
                                             lambda el: el.droop_enabled)),
        ("dclines", "droop_p0_mw", _hvdc_droop("droop_p0_mw")),
        ("dclines", "droop_k_mw_per_rad", _hvdc_droop("droop_k_mw_per_rad")),
        ("dclines", "pmax_1to2_mw", _hvdc_pmax("pmax_1to2_mw")),
        ("dclines", "pmax_2to1_mw", _hvdc_pmax("pmax_2to1_mw")),
        ("dclines", "status_droop", _setter("get_dclines", "", lambda g, i, v: g.set_status_droop_hvdc(i, v),
                                            lambda el, r: 0 if el.status_droop != 0 else 1, lambda el: el.droop_enabled)),
        ("dclines", "ac_emulation_frozen", _vector("get_dclines", "ac_emulation_frozen", lambda g, v: g.set_hvdc_ac_emulation_frozen(v),
                                                   lambda el, r: not el.ac_emulation_frozen, lambda el: el.droop_enabled)),
        # a station's active target follows its line's set-point
        ("stations", "target_p_mw", _hvdc_setpoint("p_setpoint_mw")),
    ] + [("stations", f"{field}", _station(field, side)) for side in (1, 2)
         for field in ("voltage_regulator_on", "target_q_mvar", "min_q_mvar", "max_q_mvar", "power_factor", "can_be_pv")] +
    [("stations", "reactive_range_max", _station_range(side)) for side in (1, 2)] + [
        ("buses", "vmin_kv", _bus_limit("vmin_kv")),
        ("buses", "vmax_kv", _bus_limit("vmax_kv")),
        ("grid_settings", "angle_ref_bus", _angle_ref_bus),
        ("grid_settings", "angle_ref_bus_by_user", _angle_ref_bus_by_user),
        ("grid_settings", "ignore_status_global", _toggle_flag("ignore_status_global")),
        ("grid_settings", "synch_status_both_side", _toggle_flag("synch_status_both_side")),
    ]
)


def reported(res, key, field):
    """whether compare_network_input's result `res` reports `field` under `key`"""
    if key == "stations":
        return any(field in val for nm, val in res.get("dclines", {}).items() if "_station_side_" in nm)
    if key == "grid_settings":
        return field in res.get("grid_settings", {})
    if field == "bus_id":
        return any(isinstance(val, dict) and ({"bus_id", "stored_bus_id"} & set(val)) for val in res.get(key, {}).values())
    if field in ("bus1_id", "bus2_id"):
        stored = field.replace("bus", "stored_bus")
        return any(isinstance(val, dict) and ({field, stored} & set(val)) for val in res.get(key, {}).values())
    return any(isinstance(val, dict) and field in val for val in res.get(key, {}).values())
