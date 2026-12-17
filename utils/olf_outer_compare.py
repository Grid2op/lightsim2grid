#!/usr/bin/env python3
# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""
Compare lightsim2grid with OpenLoadFlow on grid snapshots, outer loop by outer loop.

The development tool of ``docs/dev_notes/outer_loops_fixed_sparsity.md``: every outer loop
lightsim2grid implements is checked against OpenLoadFlow running **that loop only**, under
tight solves, before the next one is started. Both engines start from the same, unbaked
network; nothing is frozen by :func:`bake_outer_loops`.

Usage::

    python utils/olf_outer_compare.py SNAPSHOT_OR_DIR [...]                 # no loop at all
    python utils/olf_outer_compare.py DIR --loops DistributedSlack
    python utils/olf_outer_compare.py DIR --loops DistributedSlack --algo NROuter_KLU
    python utils/olf_outer_compare.py DIR --slack-mode most_meshed --csv out.csv

A directory is searched recursively for ``*.arc.xz`` / ``*.xiidm`` / ``*.iidm`` files.
Without a path, ``$LS2G_SNAPSHOTS`` is used. Snapshots are never part of the repository.

Selecting the loops on the OpenLoadFlow side
--------------------------------------------
OpenLoadFlow builds its loop list either from the parameters (each loop has a flag) or from
an explicit ``outerLoopNames`` list, run in the list's order. The explicit list cannot name
``AcHvdcAcEmulationLimits``: that loop only exists in the parameter-driven list, where
``hvdc_ac_emulation`` creates it. So:

* without ``AcHvdcAcEmulationLimits``, the explicit list is used, in OpenLoadFlow's default
  order, and the HVDC lines in AC emulation stay linear (no limit loop);
* with it, the parameter-driven list is used, every other loop being created by its flag.

``use_reactive_limits`` both creates the ``ReactiveLimits`` loop and turns on loading rules
(a unit with a too narrow reactive range does not regulate). It is set iff ``ReactiveLimits``
is requested, so that a run without it compares like with like.

The slack
---------
lightsim2grid's single slack is a generator: the reference unit of OpenLoadFlow's default
distributed slack (``_default_distributed_slack``). With ``--slack-mode name`` (default)
OpenLoadFlow is pinned on that generator's bus; with ``most_meshed`` it picks its own bus,
which only makes sense together with ``DistributedSlack`` (otherwise each engine's slack bus
absorbs the imbalance at a different place). Angles are always compared after rotating both
solutions so that they agree on lightsim2grid's slack bus.
"""

import argparse
import csv
import glob
import os
import re
import sys
import time
import warnings

import numpy as np
import pandas as pd
import pypowsybl as pp
import pypowsybl.loadflow as lf
import pypowsybl.report as rp

from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl
from lightsim2grid.network.from_pypowsybl import LightsimResultNetwork, OlfLoadingParameters
from lightsim2grid.network.from_pypowsybl._olf_compare import iidm_bus_voltages, lightsim_bus_to_iidm
from lightsim2grid.network.from_pypowsybl._aux_add_slack import _default_distributed_slack
from lightsim2grid.lightsim2grid_cpp import ScalingPolicyType
from lightsim2grid import algorithm as _algorithm

LOAD_PARAMETERS = {"iidm.die.with-extensions": "all"}

#: below this, a reactive power difference with OLF means nothing (see ``compare``)
Q_PRECISION_MVAR = 1e-3
SNAPSHOT_PATTERNS = ("*.arc.xz", "*.xiidm", "*.iidm")

#: OpenLoadFlow's default order of the loops in scope (``DefaultAcOuterLoopConfig``, v2.3.0)
OLF_ORDER = (
    "DistributedSlack",
    "AcHvdcAcEmulationLimits",
    "VoltageMonitoring",
    "ReactiveLimits",
    "PhaseControl",
    "TransformerVoltageControl",
    "ShuntVoltageControl",
)


def find_snapshots(paths):
    """Expand files and directories (searched recursively) into a sorted list of snapshots."""
    found = []
    for path in paths:
        if os.path.isdir(path):
            for pattern in SNAPSHOT_PATTERNS:
                found.extend(glob.glob(os.path.join(path, "**", pattern), recursive=True))
        else:
            found.append(path)
    return sorted(set(found))


def _regulating_phase_shifters(path, pst, extra_load_mw, hvdc_limit_factor, svc_thresholds_pu):
    """(ids, mode, targets) making every phase shifter of the snapshot regulate, its target set
    from its flow without regulation (a solve with this pypowsybl's default parameters):
    ``pst`` = ("active_power", delta MW) for an active power ``delta`` above that flow on its
    regulated side, ("current_limiter", factor) for a current limit at ``factor`` times it."""
    net = load(path, extra_load_mw, hvdc_limit_factor, svc_thresholds_pu)
    ptc = net.get_phase_tap_changers(all_attributes=True)
    ptc = ptc[ptc["regulated_side"].isin(["ONE", "TWO"]) &
              ptc.index.isin(net.get_2_windings_transformers().index)]
    if not len(ptc):
        return [], None, []
    lf.run_ac(net, lf.Parameters())
    flows = net.get_2_windings_transformers().loc[ptc.index]
    side = ptc["regulated_side"].map({"ONE": "1", "TWO": "2"})
    kind, value = pst[0], pst[1]
    max_count = pst[2] if len(pst) > 2 else None
    if max_count is not None:
        ptc = ptc.sort_index().iloc[:max_count]
    col = "p" if kind == "active_power" else "i"
    flow = np.array([flows.loc[t, col + side[t]] for t in ptc.index], dtype=float)
    keep = np.isfinite(flow)
    ids = list(ptc.index[keep])
    if kind == "active_power":
        return ids, "ACTIVE_POWER_CONTROL", list(flow[keep] + value)
    return ids, "CURRENT_LIMITER", list(value * flow[keep])


#: the lines the current case disconnects (an N-1 case of --n1, set by main): every load of
#: the snapshot, for either engine, opens them at both ends
_DISCONNECTED_LINES = ()


def pick_lines(path, count, seed):
    """`count` lines of the snapshot, closed at both ends in its main synchronous component,
    drawn at random -- the same ones for the same snapshot name and seed."""
    import zlib
    net = pp.network.load(path, LOAD_PARAMETERS)
    lines = net.get_lines(attributes=["connected1", "connected2", "bus1_id"])
    sync = net.get_buses(attributes=["synchronous_component"])["synchronous_component"]
    main_component = sync.value_counts().idxmax()
    ok = lines["connected1"] & lines["connected2"] & (lines["bus1_id"].map(sync) == main_component)
    ids = sorted(lines.index[ok])
    rng = np.random.default_rng(seed + zlib.crc32(os.path.basename(path).encode()))
    return list(rng.choice(ids, size=min(count, len(ids)), replace=False))


def load(path, extra_load_mw=0., hvdc_limit_factor=None, svc_thresholds_pu=None, pst=None):
    """The snapshot, with ``extra_load_mw`` added to its largest load of the main synchronous
    component (a mismatch for the slack loops to share; the same on both engines), and, with
    ``hvdc_limit_factor``, every line in AC emulation limited in both directions to that
    fraction of its droop set point (at least 1 MW): lines the AcHvdcAcEmulationLimits loop
    has to saturate, where the snapshot's own limits are rarely reached. With
    ``svc_thresholds_pu`` (low, high), every standby SVC's automaton thresholds are set there,
    in pu of the SVC's nominal voltage: monitors the VoltageMonitoring loop has to switch on,
    where the snapshot's own thresholds are rarely crossed. With ``pst``, every phase shifter
    regulating, see _regulating_phase_shifters (its ratio changer then does not: OpenLoadFlow
    refuses both on one transformer)."""
    pst_edit = _regulating_phase_shifters(path, pst, extra_load_mw, hvdc_limit_factor, svc_thresholds_pu) \
        if pst is not None else None
    net = pp.network.load(path, LOAD_PARAMETERS)
    if _DISCONNECTED_LINES:
        net.update_lines(id=list(_DISCONNECTED_LINES), connected1=[False] * len(_DISCONNECTED_LINES),
                         connected2=[False] * len(_DISCONNECTED_LINES))
    if svc_thresholds_pu is not None:
        sa = net.get_extensions("standbyAutomaton")
        if len(sa):
            vn = net.get_static_var_compensators()["voltage_level_id"].map(
                net.get_voltage_levels()["nominal_v"]).reindex(sa.index).astype(float)
            low, high = svc_thresholds_pu
            # pypowsybl checks low <= high after each field, SVC by SVC: lower every low
            # threshold first, then set the high ones, then the low ones
            ids = list(sa.index)
            first_low = np.minimum(low * vn, sa["low_voltage_threshold"].astype(float))
            net.update_extensions("standbyAutomaton", id=ids, low_voltage_threshold=list(first_low))
            net.update_extensions("standbyAutomaton", id=ids, high_voltage_threshold=list(high * vn))
            net.update_extensions("standbyAutomaton", id=ids, low_voltage_threshold=list(low * vn))
    if hvdc_limit_factor is not None:
        droop = net.get_extensions("hvdcAngleDroopActivePowerControl")
        droop = droop[droop["enabled"]] if len(droop) else droop
        if len(droop):
            limit = np.maximum(hvdc_limit_factor * droop["p0"].abs(), 1.).astype(float)
            opr = net.get_extensions("hvdcOperatorActivePowerRange")
            known = droop.index.intersection(opr.index)
            new = droop.index.difference(opr.index)
            if len(known):
                net.update_extensions("hvdcOperatorActivePowerRange", id=list(known),
                                      opr_from_cs1_to_cs2=list(limit[known]),
                                      opr_from_cs2_to_cs1=list(limit[known]))
            if len(new):
                net.create_extensions("hvdcOperatorActivePowerRange", id=list(new),
                                      opr_from_cs1_to_cs2=list(limit[new]),
                                      opr_from_cs2_to_cs1=list(limit[new]))
    if extra_load_mw:
        loads = net.get_loads(attributes=["p0", "bus_id"])
        sync = net.get_buses(attributes=["synchronous_component"])["synchronous_component"]
        main = sync.value_counts().idxmax()
        in_main = loads["bus_id"].map(sync) == main
        big = loads.loc[in_main, "p0"].idxmax()
        net.update_loads(id=big, p0=float(loads.loc[big, "p0"]) + float(extra_load_mw))
    if pst_edit is not None and pst_edit[0]:
        ids, mode, targets = pst_edit
        rtc = net.get_ratio_tap_changers()
        both = [t for t in ids if t in rtc.index and bool(rtc.loc[t, "regulating"])]
        if both:
            net.update_ratio_tap_changers(id=both, regulating=[False] * len(both))
        net.update_phase_tap_changers(id=ids, regulation_mode=[mode] * len(ids), regulation_value=targets,
                                      target_deadband=[0.] * len(ids))
        net.update_phase_tap_changers(id=ids, regulating=[True] * len(ids))
    return net


def pick_slack(net):
    """The generator lightsim2grid uses as its single slack, and its bus id."""
    slack = _default_distributed_slack(net, net.get_generators())
    if not slack:
        raise RuntimeError("no generator takes part in the default distributed slack")
    gen_id = next(iter(slack))
    return gen_id, net.get_generators().loc[gen_id, "bus_id"]


def olf_parameters(loops, slack_bus_id=None, conv_eps=1e-9, max_nr_iter=50):
    """OpenLoadFlow parameters running exactly ``loops``, everything else at the installed
    pypowsybl's defaults (see the module docstring for how the loops are selected)."""
    unknown = set(loops) - set(OLF_ORDER)
    if unknown:
        raise ValueError(f"unknown loop(s) {sorted(unknown)}, use some of {OLF_ORDER}")
    loops = [name for name in OLF_ORDER if name in loops]

    params = lf.Parameters()
    params.distributed_slack = "DistributedSlack" in loops
    params.use_reactive_limits = "ReactiveLimits" in loops
    params.phase_shifter_regulation_on = "PhaseControl" in loops
    params.transformer_voltage_control_on = "TransformerVoltageControl" in loops
    params.shunt_compensator_voltage_control_on = "ShuntVoltageControl" in loops
    provider = dict(params.provider_parameters)
    provider["svcVoltageMonitoring"] = str("VoltageMonitoring" in loops).lower()
    provider["newtonRaphsonConvEpsPerEq"] = repr(conv_eps)
    provider["maxNewtonRaphsonIterations"] = str(max_nr_iter)
    if "AcHvdcAcEmulationLimits" in loops:
        provider.pop("outerLoopNames", None)
    else:
        params.hvdc_ac_emulation = True  # the lines keep their model, only the loop is dropped
        provider["outerLoopNames"] = ",".join(loops)
    if slack_bus_id is not None:
        params.read_slack_bus = False
        provider["slackBusSelectionMode"] = "NAME"
        provider["slackBusesIds"] = slack_bus_id
    params.provider_parameters = provider
    return params


def olf_dc_angles(path, params, extra_load_mw=0., hvdc_limit_factor=None, svc_thresholds_pu=None, pst=None):
    """The angles (deg, per IIDM bus) OpenLoadFlow's DC_VALUES start gives the Newton:
    DcValueVoltageInitializer runs a DC load flow on the AC run's own network, with the
    run's transformer-ratio and DC-approximation settings and its distributed slack (left on
    the slack bus when it cannot be shared), and keeps the angles. OLF does not hand them
    over (it refuses a Newton of 0 iterations); this is the same DC load flow, run alone."""
    dc_params = lf.Parameters.from_json(params.to_json()) if hasattr(lf.Parameters, "from_json") else params
    provider = dict(dc_params.provider_parameters)
    provider.pop("outerLoopNames", None)  # AC loop names, a DC run rejects them
    provider["slackDistributionFailureBehavior"] = "LEAVE_ON_SLACK_BUS"
    dc_params.provider_parameters = provider
    net = load(path, extra_load_mw, hvdc_limit_factor, svc_thresholds_pu, pst)
    res = lf.run_dc(net, dc_params)[0]
    if res.status != lf.ComponentStatus.CONVERGED:
        return None
    return net.get_buses()["v_angle"]


def solve_olf(path, params, extra_load_mw=0., hvdc_limit_factor=None, svc_thresholds_pu=None, pst=None,
              report=None):
    """OpenLoadFlow on the snapshot; ``report`` (a ``pypowsybl.report.ReportNode``) collects its report."""
    net = load(path, extra_load_mw, hvdc_limit_factor, svc_thresholds_pu, pst)
    res = lf.run_ac(net, params, report_node=report) if report is not None else lf.run_ac(net, params)
    return net, res[0]


def olf_loops_acted(report_text):
    """{loop name: iterations} of the outer loops OpenLoadFlow's run acted on, from its report:
    an "Outer loop <name>" node holds an "Outer loop iteration <n>" child per change -- but only
    for a change it logs something about (the transformer, phase and shunt loops act silently:
    see olf_controls_moved)."""
    acted = {}
    current = None
    for line in report_text.splitlines():
        if "Outer loop iteration" in line:
            if current is not None:
                acted[current] = acted.get(current, 0) + 1
            continue
        m = re.search(r"Outer loop (\w+)\s*$", line)
        if m:
            current = m.group(1)
    return acted


def olf_controls_moved(net_olf):
    """The silent loops OpenLoadFlow's solved state shows acted: a regulating tap changer or
    shunt left at another position than its input one."""
    moved = set()
    for loop, frame, col, initial in (
            ("TransformerVoltageControl", net_olf.get_ratio_tap_changers(all_attributes=True), "solved_tap_position", "tap"),
            ("PhaseControl", net_olf.get_phase_tap_changers(all_attributes=True), "solved_tap_position", "tap"),
            ("ShuntVoltageControl", net_olf.get_shunt_compensators(all_attributes=True), "solved_section_count",
             "section_count")):
        if not len(frame):
            continue
        reg = frame["voltage_regulation_on" if loop == "ShuntVoltageControl" else "regulating"].astype(bool)
        solved = frame.loc[reg, col]
        if ((solved != frame.loc[reg, initial]) & solved.notna()).any():
            moved.add(loop)
    return moved


#: the loop a violation of a plain solve says would act (detection mode); None: not a loop's
DETECTED_LOOP = {
    "SLACK_MISMATCH": "DistributedSlack",
    "HVDC_AC_EMULATION_RELEASE": "AcHvdcAcEmulationLimits",
    "LOW_VOLTAGE_SVC_STANDBY": "VoltageMonitoring",
    "HIGH_VOLTAGE_SVC_STANDBY": "VoltageMonitoring",
    "LOW_Q": "ReactiveLimits",
    "HIGH_Q": "ReactiveLimits",
    "LOW_VOLTAGE_AT_MIN_Q": "ReactiveLimits",
    "HIGH_VOLTAGE_AT_MAX_Q": "ReactiveLimits",
    "LOW_VOLTAGE_REMOTE_CONTROL": "ReactiveLimits",
    "HIGH_VOLTAGE_REMOTE_CONTROL": "ReactiveLimits",
    "PHASE_CONTROL_P": "PhaseControl",
    "PHASE_LIMITER_CURRENT": "PhaseControl",
    "TRANSFORMER_VOLTAGE_DEADBAND": "TransformerVoltageControl",
    "SHUNT_VOLTAGE_CONTROL": "ShuntVoltageControl",
}


def detected_loops(path, gen_slack_id, loops, olf_rules, max_iter, tol, olf_eps, extra_load_mw=0.,
                   hvdc_limit_factor=None, svc_thresholds_pu=None, pst=None):
    """{loop name: violations} a plain single-slack solve of the snapshot reports, with the
    grid's loop list set to ``loops`` (their detection rules) and OpenLoadFlow's tolerances: its
    maxReactivePowerMismatch (``olf_eps``, pu of 100 MVA) on the reactive power, strict on the
    voltages."""
    net = load(path, extra_load_mw, hvdc_limit_factor, svc_thresholds_pu, pst)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        model = init_from_pypowsybl(net, gen_slack_id=gen_slack_id, sort_index=False,
                                    buses_for_sub=False, keep_half_open_lines=True,
                                    fuse_zero_impedance_branches=True, init_vm_pu=1.,
                                    olf_rules=olf_rules if olf_rules is not None else False)
    # SparseLU: the plain KLU algorithm has no refactorization fallback and gives up on some
    # snapshots where a refactorization meets a zero pivot (the outer one falls back)
    model.change_algorithm("NRSing_SparseLU")
    model.clear_outer_loops()
    for name in OLF_ORDER:
        if name in loops:
            model.add_outer_loop(LIGHTSIM_LOOPS[name]())
    model.set_keep_vinit_at_group_controlled_buses(True)
    _enable_max_voltage_change(model)
    # the start the outer-loop solve takes (and OpenLoadFlow's DC_VALUES, slack distributed)
    V = model.ac_pf(dc_start(model, distributed="DistributedSlack" in loops, max_iter=max_iter, tol=tol), max_iter, tol)
    if V.shape[0] == 0:
        return None
    found = {}
    for v in model.get_physical_violations(True, olf_eps * 100., 0.):
        loop = DETECTED_LOOP.get(v.violation_type.name)
        if v.violation_type.name == "HIGH_P" and v.element_type.name == "HVDC":
            loop = "AcHvdcAcEmulationLimits"
        if loop is not None:
            found[loop] = found.get(loop, 0) + 1
    return found


def _enable_max_voltage_change(model, max_dva=1.0, max_dvm=0.4):
    """OpenLoadFlow's ``MAX_VOLTAGE_CHANGE`` step scaling, with this pypowsybl's bounds."""
    cfg = model.get_ac_algo_config()
    ip = list(cfg.int_params)
    ip[0] = int(ScalingPolicyType.MaxVoltageChange)
    cfg.int_params = ip
    rp = list(cfg.real_params)
    rp[0] = max_dva
    rp[1] = max_dvm
    cfg.real_params = rp
    model.set_ac_algo_config(cfg)


#: the lightsim2grid class of each OpenLoadFlow loop implemented so far
LIGHTSIM_LOOPS = {
    "DistributedSlack": lambda: _algorithm.DistributedSlack(),
    "AcHvdcAcEmulationLimits": lambda: _algorithm.HvdcAcEmulationLimits(),
    "VoltageMonitoring": lambda: _algorithm.VoltageMonitoring(),
    "ReactiveLimits": lambda: _algorithm.ReactiveLimits(),
    "PhaseControl": lambda: _algorithm.PhaseControl(),
    "TransformerVoltageControl": lambda: _algorithm.TransformerVoltageControl(),
    "ShuntVoltageControl": lambda: _algorithm.ShuntVoltageControl(),
}


def solve_lightsim(path, gen_slack_id, algo=None, max_iter=50, tol=1e-8, olf_rules=None, loops=(),
                   extra_load_mw=0., hvdc_limit_factor=None, start_angles_deg=None, svc_thresholds_pu=None,
                   olf_eps=None, pst=None):
    """Build the grid from the unbaked snapshot and solve it from a DC start: lightsim2grid's
    own (dc_start), or ``start_angles_deg`` (per IIDM bus, see olf_dc_angles) at 1 pu.
    ``olf_rules`` (an ``OlfLoadingParameters``, or None for none) are OpenLoadFlow's loading
    rules: OLF always applies them, so a comparison needs them on this side too."""
    net = load(path, extra_load_mw, hvdc_limit_factor, svc_thresholds_pu, pst)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        model = init_from_pypowsybl(net, gen_slack_id=gen_slack_id, sort_index=False,
                                    buses_for_sub=False, keep_half_open_lines=True,
                                    fuse_zero_impedance_branches=True, init_vm_pu=1.,
                                    olf_rules=olf_rules if olf_rules is not None else False)
    if loops:
        missing = [name for name in loops if name not in LIGHTSIM_LOOPS]
        if missing:
            raise ValueError(f"no lightsim2grid outer loop for {missing} yet")
        model.change_algorithm(algo if algo is not None else "NROuter_KLU")
        model.clear_outer_loops()
        for name in OLF_ORDER:
            if name in loops:
                if name == "ReactiveLimits" and olf_eps is not None:
                    # OpenLoadFlow's maxReactivePowerMismatch is its Newton epsilon
                    loop = _algorithm.ReactiveLimits(max_reactive_power_mismatch=olf_eps)
                else:
                    loop = LIGHTSIM_LOOPS[name]()
                model.add_outer_loop(loop)
    elif algo is not None:
        model.change_algorithm(algo)
    model.set_keep_vinit_at_group_controlled_buses(True)  # before any dc_pf
    _enable_max_voltage_change(model)
    v_start = dc_start(model, distributed="DistributedSlack" in loops, max_iter=max_iter, tol=tol)
    if start_angles_deg is not None:
        v_start = start_from_angles(model, net, gen_slack_id, start_angles_deg, v_start)
    V = model.ac_pf(v_start, max_iter, tol)
    return net, model, V


def dc_start(model, distributed, max_iter=50, tol=1e-8):
    """OpenLoadFlow's DC_VALUES start: the angles of a DC load flow, every magnitude at 1 pu
    (DcValueVoltageInitializer; the Newton sets a PV bus at its target). With
    the distributed slack on, OpenLoadFlow's DC load flow already shares the imbalance on
    the participating units: so does lightsim2grid's DC, on the units that can join the slack,
    where a single-slack DC would leave it all on the slack generator -- a start far enough
    from OpenLoadFlow's to reach another root of a weak area. ``distributed`` is kept for the
    callers: the DC shares on whichever units the grid lets join."""
    flat = np.full(model.get_bus_vn_kv().shape[0], 1.0, dtype=complex)
    v_dc = model.dc_pf(flat, max_iter, tol)
    return np.exp(1j * np.angle(v_dc)) if v_dc.shape[0] > 0 else flat


def start_from_angles(model, net, gen_slack_id, angles_deg, fallback):
    """A start at 1 pu with the given angles (per IIDM bus), ``fallback``'s where a bus has
    none, expressed relative to the slack bus: the Newton keeps the slack bus' own angle,
    so a start rotated away from it would be another start."""
    va = np.angle(fallback)
    for ls_bus, iidm_bus in lightsim_bus_to_iidm(model, net).items():
        angle = angles_deg.get(iidm_bus, np.nan)
        if np.isfinite(angle):
            va[ls_bus] = np.deg2rad(angle)
    gens = list(model.get_generators())
    slack_bus = next(g.bus_id for g in gens if g.name == gen_slack_id)
    return np.exp(1j * (va - va[slack_bus]))


def _rotated(angles_deg, ref):
    return angles_deg - angles_deg.loc[ref] if ref in angles_deg.index else angles_deg


def compare(net_olf, olf_result, net_ls, model, V, ref_bus, slack_gen_id):
    """Worst differences between the two solved states, on what both engines publish.

    The slack: OpenLoadFlow reports what is left on its slack bus in ``slack_bus_results``
    and leaves every generator at its target, lightsim2grid books it on its slack generator;
    both are compared as one number, and that generator is left out of the per-unit P.

    The reactive power is compared per bus (the sum over the bus' generators, which is what
    the solve decides) and per generator (which also depends on how each engine splits a
    bus' Q between its units). Never read a Q difference below ``Q_PRECISION_MVAR``: OLF
    dispatches nothing on a bus whose Q left to share is at most ``Q_DISPATCH_EPSILON``
    (a hard-coded 1e-5 pu, so 1e-3 MVar) and publishes 0 there, however exact the solve."""
    out = {}
    olf_v = iidm_bus_voltages(net_olf)
    # through the result view: it reads a bus merged by fuse_zero_impedance_branches at the
    # bus it was merged into (the merged one is left unsolved, at its starting voltage)
    ls_net = LightsimResultNetwork(model, net_ls)
    ls_bus = ls_net.get_buses()
    nominal = net_ls.get_voltage_levels()["nominal_v"]
    ls_v = pd.DataFrame({"vm_pu": ls_bus["v_mag"] / ls_bus["voltage_level_id"].map(nominal),
                         "va_deg": ls_bus["v_angle"]}).dropna()
    common = olf_v.index.intersection(ls_v.index)
    out["n_bus"] = len(common)
    dvm = (olf_v.loc[common, "vm_pu"] - ls_v.loc[common, "vm_pu"]).abs()
    dva = (_rotated(olf_v.loc[common, "va_deg"], ref_bus) - _rotated(ls_v.loc[common, "va_deg"], ref_bus)).abs()
    out["max_dvm_pu"] = float(dvm.max())
    out["worst_vm_bus"] = dvm.idxmax()
    out["max_dva_deg"] = float(dva.max())
    out["worst_va_bus"] = dva.idxmax()

    ls_gen = ls_net.get_generators()
    olf_slack = sum(r.active_power_mismatch for r in olf_result.slack_bus_results)
    # OLF publishes every unit at its (final) target and reports the leftover apart;
    # lightsim2grid books the leftover on its slack generator: compared on that generator
    ls_slack = -ls_gen.loc[slack_gen_id, "p"] + net_olf.get_generators().loc[slack_gen_id, "p"]
    out["olf_slack_mw"] = float(olf_slack)
    out["d_slack_mw"] = float(abs(olf_slack - ls_slack))

    # the ratio taps the loops left (regulating ones), the same way
    olf_rtc = net_olf.get_ratio_tap_changers(all_attributes=True)
    olf_rtc = olf_rtc[olf_rtc["regulating"].astype(bool)] if len(olf_rtc) else olf_rtc
    if len(olf_rtc):
        ls_rtap = {tr.name: tr.res_ratio_tap_position for tr in model.get_trafos()}
        olf_rtap = olf_rtc["solved_tap_position"].where(olf_rtc["solved_tap_position"].notna(), olf_rtc["tap"])
        rdiff = [t for t in olf_rtc.index if t in ls_rtap and int(olf_rtap[t]) != int(ls_rtap[t])]
        out["n_rtc_regulating"] = len(olf_rtc)
        out["n_rtc_tap_diff"] = len(rdiff)
        out["n_rtc_moved"] = int((olf_rtap != olf_rtc["tap"]).sum())
        out["rtc_tap_diff_ids"] = ";".join(rdiff[:20])
    # the phase taps the loops left: OpenLoadFlow's solved positions against the results'
    olf_ptc = net_olf.get_phase_tap_changers(all_attributes=True)
    olf_ptc = olf_ptc[olf_ptc["regulating"].astype(bool)] if len(olf_ptc) else olf_ptc
    if len(olf_ptc):
        ls_tap = {tr.name: tr.res_phase_tap_position for tr in model.get_trafos()}
        olf_tap = olf_ptc["solved_tap_position"].where(olf_ptc["solved_tap_position"].notna(), olf_ptc["tap"])
        diff = [t for t in olf_ptc.index if t in ls_tap and int(olf_tap[t]) != int(ls_tap[t])]
        out["n_pst_regulating"] = len(olf_ptc)
        out["n_pst_tap_diff"] = len(diff)
        out["n_pst_moved"] = int((olf_tap != olf_ptc["tap"]).sum())
    for what, olf_df, ls_df in (("gen", net_olf.get_generators(), ls_gen),
                                ("vsc", net_olf.get_vsc_converter_stations(), ls_net.get_vsc_converter_stations()),
                                ("svc", net_olf.get_static_var_compensators(), ls_net.get_static_var_compensators())):
        olf_df = olf_df[olf_df["connected"] & olf_df["bus_id"].isin(common)] if len(olf_df) else olf_df
        ids = olf_df.index.intersection(ls_df.index)
        for col in ("p", "q"):
            keep = ids.drop(slack_gen_id, errors="ignore") if col == "p" else ids
            diff = (olf_df.loc[keep, col] - ls_df.loc[keep, col]).abs().dropna()
            out[f"max_d{col}_{what}"] = float(diff.max()) if len(diff) else 0.
            out[f"worst_{col}_{what}"] = diff.idxmax() if len(diff) else ""
        if what == "gen":
            q = pd.DataFrame({"olf": olf_df.loc[ids, "q"], "ls": ls_df.loc[ids, "q"],
                              "bus": olf_df.loc[ids, "bus_id"]}).groupby("bus").sum()
            diff = (q["olf"] - q["ls"]).abs()
            out["max_dq_bus"] = float(diff.max()) if len(diff) else 0.
            out["worst_q_bus"] = diff.idxmax() if len(diff) else ""
    return out


def _q(value):
    """A reactive power difference, as printed: nothing below OLF's dispatch threshold."""
    return f"<{Q_PRECISION_MVAR:g}" if value <= Q_PRECISION_MVAR else f"{value:.1e}"


def run_one(path, args):
    row = {"snapshot": os.path.basename(path)}
    net0 = load(path)
    gen_slack_id, slack_bus_id = pick_slack(net0)
    row["slack_gen"] = gen_slack_id

    t0 = time.perf_counter()
    params = olf_parameters(args.loops, slack_bus_id if args.slack_mode == "name" else None,
                            conv_eps=args.olf_eps, max_nr_iter=args.max_iter)
    report = rp.ReportNode() if args.detection else None
    net_olf, res = solve_olf(path, params, args.extra_load_mw, args.hvdc_limit_factor, args.svc_thresholds_pu,
                             args.pst, report)
    if report is not None:
        acted = olf_loops_acted(str(report))
        acted = set(acted) | olf_controls_moved(net_olf)
        row["olf_loops_acted"] = " ".join(sorted(acted))
    row["olf_status"] = res.status.name
    row["olf_status_text"] = res.status_text
    row["olf_s"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    # the loading rules depend on use_reactive_limits and svcVoltageMonitoring, set as on the OLF side
    rules = OlfLoadingParameters(reactive_limits=params.use_reactive_limits,
                                 svc_voltage_monitoring="VoltageMonitoring" in args.loops) if args.olf_rules else None
    start = None
    if args.start == "olf":
        start = olf_dc_angles(path, params, args.extra_load_mw, args.hvdc_limit_factor, args.svc_thresholds_pu,
                              args.pst)
        row["olf_dc_start"] = start is not None
    net_ls, model, V = solve_lightsim(path, gen_slack_id, args.algo, args.max_iter, args.tol, rules, args.loops,
                                      args.extra_load_mw, args.hvdc_limit_factor, start, args.svc_thresholds_pu,
                                      args.olf_eps, args.pst)
    row["ls_converged"] = V.shape[0] > 0
    row["ls_s"] = time.perf_counter() - t0
    stats = model.get_algo().get_linear_solver_stats() if hasattr(model.get_algo(), "get_linear_solver_stats") else None
    if stats is not None:
        row["ls_nb_analyze"] = stats.nb_analyze
        row["ls_nb_factorize"] = stats.nb_factorize
    if model.get_algo().supports_outer_loops():
        outer = model.get_algo().get_outer_loop_stats()
        row["ls_outer_status"] = outer.status.name
        row["ls_outer_iterations"] = outer.nb_outer_iterations
        row["ls_loop_iterations"] = " ".join(f"{name}={nb}" for name, nb in outer.loop_iterations)
    if row["ls_converged"] and res.status == lf.ComponentStatus.CONVERGED:
        row.update(compare(net_olf, res, net_ls, model, V, slack_bus_id, gen_slack_id))
    if args.detection:
        found = detected_loops(path, gen_slack_id, args.loops, rules, args.max_iter, args.tol, args.olf_eps,
                               args.extra_load_mw, args.hvdc_limit_factor, args.svc_thresholds_pu, args.pst)
        row["detected_loops"] = "" if found is None else " ".join(f"{k}={v}" for k, v in found.items())
        if found is not None:
            # against what OpenLoadFlow shows it did, and against the loops NROuter ran
            row["detection_missed"] = " ".join(sorted(acted - set(found)))
            row["detection_extra"] = " ".join(sorted(set(found) - acted))
            ran = set()
            if model.get_algo().supports_outer_loops():
                ran = {name for name, nb in model.get_algo().get_outer_loop_stats().loop_iterations if nb > 0}
            row["ls_loops_acted"] = " ".join(sorted(ran))
            row["detection_missed_vs_ls"] = " ".join(sorted(ran - set(found)))
            row["detection_extra_vs_ls"] = " ".join(sorted(set(found) - ran))
    return row


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("paths", nargs="*", help="snapshots or directories (default: $LS2G_SNAPSHOTS)")
    parser.add_argument("--loops", default="", type=lambda s: [x for x in s.split(",") if x],
                        help=f"comma-separated OpenLoadFlow loops to run, among {','.join(OLF_ORDER)}")
    parser.add_argument("--algo", default=None, help="lightsim2grid algorithm name (default: the grid's)")
    parser.add_argument("--slack-mode", choices=("name", "most_meshed"), default="name")
    parser.add_argument("--olf-eps", type=float, default=1e-9, help="OpenLoadFlow newtonRaphsonConvEpsPerEq")
    parser.add_argument("--max-iter", type=int, default=50, help="Newton iterations, both engines")
    parser.add_argument("--tol", type=float, default=1e-8, help="lightsim2grid ac_pf tolerance")
    parser.add_argument("--no-olf-rules", dest="olf_rules", action="store_false",
                        help="build the lightsim2grid grid without OpenLoadFlow's loading rules")
    parser.add_argument("--extra-load-mw", type=float, default=0.,
                        help="added to the largest load of the main component, on both engines")
    parser.add_argument("--hvdc-limit-factor", type=float, default=None,
                        help="limit the lines in AC emulation to this fraction of their droop "
                             "set point, both directions (so that some saturate)")
    parser.add_argument("--svc-thresholds-pu", default=None,
                        type=lambda s: tuple(float(x) for x in s.split(",")),
                        help="LOW,HIGH: every standby SVC's automaton thresholds, in pu of its nominal "
                             "voltage (so that some monitors switch on)")
    pst = parser.add_mutually_exclusive_group()
    pst.add_argument("--pst-active-power-mw", type=float, default=None,
                     help="every phase shifter regulates the active power on its regulated side at "
                          "this many MW above its flow without regulation (for PhaseControl)")
    pst.add_argument("--pst-current-factor", type=float, default=None,
                     help="every phase shifter limits the current on its regulated side to this "
                          "fraction of its current without regulation (for PhaseControl)")
    parser.add_argument("--pst-max", type=int, default=None,
                        help="only the first N phase shifters (by id) regulate")
    parser.add_argument("--start", choices=("lightsim", "olf"), default="lightsim",
                        help="the Newton's start: lightsim2grid's own DC (default), or OpenLoadFlow's "
                             "DC_VALUES angles, to tell a difference of start from one of solve")
    parser.add_argument("--detection", action="store_true",
                        help="also compare the loops a plain solve's get_physical_violations says would act "
                             "with the ones OpenLoadFlow's run acted on (its report)")
    parser.add_argument("--n1", type=int, default=0,
                        help="instead of the snapshot as it is, this many N-1 cases of it: each one random "
                             "line of its main component opened (see --seed)")
    parser.add_argument("--seed", type=int, default=0, help="the draw of the --n1 lines")
    parser.add_argument("--csv", default=None, help="write one row per snapshot there")
    parser.add_argument("--limit", type=int, default=None, help="only the first N snapshots")
    args = parser.parse_args(argv)
    args.pst = (("active_power", args.pst_active_power_mw, args.pst_max) if args.pst_active_power_mw is not None else
                ("current_limiter", args.pst_current_factor, args.pst_max) if args.pst_current_factor is not None
                else None)

    paths = args.paths or ([os.environ["LS2G_SNAPSHOTS"]] if "LS2G_SNAPSHOTS" in os.environ else [])
    snapshots = find_snapshots(paths)[:args.limit]
    if not snapshots:
        parser.error("no snapshot found (give a path or set $LS2G_SNAPSHOTS)")

    global _DISCONNECTED_LINES
    cases = []
    for path in snapshots:
        if args.n1 > 0:
            cases.extend((path, (line,)) for line in pick_lines(path, args.n1, args.seed))
        else:
            cases.append((path, ()))
    rows = []
    for path, opened in cases:
        _DISCONNECTED_LINES = opened
        try:
            row = run_one(path, args)
            if opened:
                row["snapshot"] += " -" + "+".join(opened)
        except Exception as exc:  # one broken snapshot must not stop the sweep
            row = {"snapshot": os.path.basename(path) + (" -" + "+".join(opened) if opened else ""),
                   "error": f"{type(exc).__name__}: {exc}"}
        rows.append(row)
        if "error" in row:
            print(f"{row['snapshot']}: ERROR {row['error']}", flush=True)
        elif "max_dvm_pu" not in row:
            print(f"{row['snapshot']}: OLF {row['olf_status']} ({row['olf_status_text']}), "
                  f"lightsim2grid converged={row['ls_converged']}", flush=True)
        else:
            print(f"{row['snapshot']}: dVm={row['max_dvm_pu']:.1e} pu ({row['worst_vm_bus']}), "
                  f"dVa={row['max_dva_deg']:.1e} deg, slack {row['olf_slack_mw']:.2f} MW "
                  f"(d={row['d_slack_mw']:.1e}), dP gen={row['max_dp_gen']:.1e} MW, "
                  f"dQ bus={_q(row['max_dq_bus'])} / gen={_q(row['max_dq_gen'])} MVar, "
                  f"dP vsc={row['max_dp_vsc']:.1e} MW, dQ svc={_q(row.get('max_dq_svc', 0.))} MVar, "
                  f"dQ vsc={_q(row.get('max_dq_vsc', 0.))} MVar, "
                  + (f"rtc taps {row['n_rtc_tap_diff']} off of {row['n_rtc_regulating']} "
                     f"({row['n_rtc_moved']} moved), " if 'n_rtc_regulating' in row else "")
                  + (f"pst taps {row['n_pst_tap_diff']} off of {row['n_pst_regulating']} "
                     f"({row['n_pst_moved']} moved), " if 'n_pst_regulating' in row else "") +
                  f"loops [{row.get('ls_loop_iterations', '')}], "
                  f"OLF {row['olf_s']:.1f}s / ls {row['ls_s']:.1f}s", flush=True)

    if args.csv:
        columns = sorted({k for row in rows for k in row}, key=lambda k: (k != "snapshot", k))
        with open(args.csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
