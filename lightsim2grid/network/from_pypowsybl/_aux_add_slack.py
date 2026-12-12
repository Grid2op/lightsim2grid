# Copyright (c) 2023-2025, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

from collections import deque

import numpy as np
import pandas as pd

from ...lightsim2grid_cpp import SlackStatus  # type: ignore
from ._aux_handle_slack import handle_slack_iterable, handle_slack_one_el
# OpenLoadFlow's hardcoded fallback droop, used for every generator whose
# `activePowerControl` extension does not set its own droop, under the
# ``PROPORTIONAL_TO_GENERATION_P_MAX`` balance type -- see `_default_distributed_slack`.
from ._olf_const import _OLF_DEFAULT_DROOP
from . import _olf_rules
from ._aux_battery_apc import (
    BATTERY_APC_SOURCES,
    battery_active_power_control as _battery_active_power_control,
    olf_participation_weight,
)


def _default_distributed_slack(net, df_gen):
    """Build the default distributed slack matching OpenLoadFlow's behaviour.

    Returns an *ordered* ``{generator_name: weight}`` dict (the reference generator
    first, so it becomes ``slack_ids[0]`` -- the angle datum) suitable for
    ``gen_slack_id``, or ``None`` if no participating generator is found (the caller
    then falls back to :meth:`LSGrid.assign_slack_to_most_connected`).

    The participating set and the sharing key mirror OLF's default distributed
    slack:

    * participants are the connected generators OpenLoadFlow's own rule keeps
      (:func:`._olf_rules.participation_weight`: the ``participate`` flag of the
      ``activePowerControl`` extension, True without it; not a zero target, nor an
      implausible ``max_p``, nor a target outside the unit's active range);
    * participants are restricted to the *main synchronous component* (OLF's
      ``ActivePowerDistribution.run`` only ever considers
      ``LfSynchronousNetwork.getBuses()``) -- **not** to any particular country:
      ``ActivePowerDistribution.filterParticipatingBuses`` has no country logic at
      all, and OLF's own ``slackBusCountryFilter`` is empty by default, so foreign
      border-equivalent generators (*eg* a cross-border interconnection's
      equivalent generator, which can carry a very large ``max_p``/weight) do
      participate. An earlier version of this function restricted participants to
      the country hosting the most buses; that was a guess, not something OLF
      actually does, and it was found to materially skew which generators absorb
      the slack mismatch on real multi-country grids -- removed;
    * the per-generator weight matches OLF's default ``PROPORTIONAL_TO_GENERATION_P_MAX``
      balance type exactly (``GenerationActivePowerDistributionStep.getParticipationFactor``,
      ``MAX`` case): ``max_p / droop``, where ``droop`` is the ``activePowerControl``
      extension's droop; a generator WITHOUT an extension row gets OLF's hardcoded
      ``DEFAULT_DROOP = 4``. A generator whose extension row carries ``droop = 0``
      (which is also what pypowsybl reports for an unset droop) does **not**
      participate: measured on real grid snapshots, OLF's effective distribution
      (the generators whose P moved for a load change) is exactly the
      ``droop > 0`` set, with shares equal to ``max_p / droop`` to solver
      precision, while every ``droop = 0`` participant of an earlier version of
      this rule (which gave them the default droop) got nothing.
      **Not** the extension's ``participation_factor`` -- that key is only used
      under the (different, not reproduced here) ``PROPORTIONAL_TO_GENERATION_PARTICIPATION_FACTOR``
      balance type, even though real grids often set both fields together;
    * a generator dispatched *at* its ``max_p`` stays a participant (OLF's
      ``checkActivePowerControl`` only rejects ``target_p > max_p``): OLF caps it
      when the mismatch is positive and redistributes, so its share is direction
      dependent there -- a dynamic effect no static weight can reproduce.

    The batteries take part too, with the same key (see :func:`_default_battery_slack`);
    they are added by :func:`_aux_add_slack`, not here.

    The reference generator (angle datum, ``slack_ids[0]``) is a separate concern
    from the participant/weight logic above and IS restricted to the main country
    (the country hosting the most buses) when available: follow each candidate's
    step-up transformer to the highest-voltage bus it reaches, pick the bus
    carrying the most generator active power, then the generator injecting the
    most into it -- a lightsim2grid-only proxy for OLF's own
    ``slackBusSelectionMode=MOST_MESHED``. Without the country restriction here, a
    single cross-border aggregate generator (*eg* a "whole neighbouring country"
    equivalent injection, `max_p` in the tens of GW) reaches a high-voltage tie bus
    and dominates this heuristic, becoming the reference -- which behaves nothing
    like a real MOST_MESHED domestic bus and was empirically much worse (see the
    country-filter history above; this restriction previously covered the
    participant set too, until that was found to disagree with OLF and narrowed
    down to just the reference pick).
    """
    names = df_gen.index
    n = len(names)
    if n == 0:
        return None
    connected = df_gen["connected"].to_numpy(bool)
    target_p = df_gen["target_p"].to_numpy(float)
    gen_bus = df_gen["bus_id"].to_numpy()

    # participation set + sharing key: OpenLoadFlow's rule, shared with the batteries and
    # with bake_outer_loops (_olf_rules.participation_weight: the extension's participate
    # flag and droop, a zero or implausible target, the target range). lightsim2grid's
    # in-Newton slack takes positive weights only, which every real unit has (max_p > 0).
    weight = _olf_rules.generator_participation_weight(net, df_gen).to_numpy(float)
    mask = connected & np.isfinite(weight) & (weight > 0.)

    # main-component filter: a slack generator must sit in the main component,
    # otherwise lightsim2grid's `consider_only_main_component` deactivates its
    # (islanded) bus and the solver then trips on a disconnected slack. "Main" is
    # the largest synchronous component, which matches the line + transformer
    # connectivity lightsim2grid keeps (HVDC excluded) and mirrors OLF's own
    # `LfSynchronousNetwork.getBuses()` restriction. Real grids carry many small
    # boundary islands that satisfy the participation tests above.
    df_bus = net.get_buses(attributes=["synchronous_component", "voltage_level_id"])
    main_sync = df_bus["synchronous_component"].value_counts().idxmax()
    gen_sync = df_gen["bus_id"].map(df_bus["synchronous_component"]).to_numpy()
    mask = mask & (gen_sync == main_sync)

    if not mask.any():
        return None

    # reference (angle datum): follow the step-up transformer(s) to the
    # highest-voltage node, take the node with the most generator active power, then
    # the generator injecting the most into it.
    vls = net.get_voltage_levels()
    nomv = net.get_buses()["voltage_level_id"].map(vls["nominal_v"]).to_dict()
    tw = net.get_2_windings_transformers(attributes=["bus1_id", "bus2_id", "connected1", "connected2"])
    tc = tw[tw["connected1"] & tw["connected2"]]
    adj = {}
    for b1, b2 in zip(tc["bus1_id"], tc["bus2_id"]):
        adj.setdefault(b1, []).append(b2)
        adj.setdefault(b2, []).append(b1)

    def follow_gsu(bus, max_hops=4):
        seen = {bus}
        q = deque([(bus, 0)])
        best = bus
        while q:
            b, d = q.popleft()
            if nomv.get(b, 0.) > nomv.get(best, 0.):
                best = b
            if d < max_hops:
                for nb in adj.get(b, []):
                    if nb not in seen:
                        seen.add(nb)
                        q.append((nb, d + 1))
        return best

    # candidate pool for the *reference* (angle datum) only: restricted to the main
    # country when available. This is a lightsim2grid-only heuristic proxy for OLF's
    # own `slackBusSelectionMode=MOST_MESHED` reference pick (unrelated to country),
    # added because a cross-border tie's equivalent generator (*eg* a single "whole
    # neighbouring country" aggregate with a very large `max_p`) otherwise dominates
    # the "most generation at the highest voltage reached" heuristic below and gets
    # picked as reference, which is a poor MOST_MESHED proxy and was empirically much
    # worse than restricting to the domestic candidates. Unlike this reference pick,
    # the *participant* set (`mask` above) is intentionally left unrestricted, since
    # OLF's actual active-power distribution (`ActivePowerDistribution.
    # filterParticipatingBuses`) has no country logic at all.
    ref_mask = mask
    subs = net.get_substations()
    if "country" in subs.columns and subs["country"].notna().any():
        vl2sub = vls["substation_id"]
        bus_country = df_bus["voltage_level_id"].map(vl2sub).map(subs["country"])
        main_country = bus_country.value_counts().idxmax()
        gen_country = df_gen["voltage_level_id"].map(vl2sub).map(subs["country"]).to_numpy()
        if (mask & (gen_country == main_country)).any():
            ref_mask = mask & (gen_country == main_country)

    cand = np.where(mask)[0]
    ref_cand = np.where(ref_mask)[0]
    conn = {i: follow_gsu(gen_bus[i]) for i in ref_cand}
    cvolt = {i: nomv.get(conn[i], 0.) for i in ref_cand}
    vmax = max(cvolt.values())
    node_p = {}
    for i in ref_cand:
        if cvolt[i] == vmax:
            node_p[conn[i]] = node_p.get(conn[i], 0.) + target_p[i]
    ref_node = max(node_p, key=node_p.get)
    ref_i = max((i for i in ref_cand if cvolt[i] == vmax and conn[i] == ref_node),
                key=lambda i: target_p[i])

    order = [int(ref_i)] + [int(i) for i in cand if i != ref_i]
    return {names[i]: float(weight[i]) for i in order}


def _default_battery_slack(net, df_batt, source="auto"):
    """The batteries' part of OpenLoadFlow's default distributed slack.

    Returns ``{position in df_batt: weight}``, the weights in the unit of
    :func:`_default_distributed_slack`'s (``max_p / droop``), so that both are normalised
    together. OpenLoadFlow distributes the slack on a battery with the generators' rule
    (:func:`~._aux_battery_apc.olf_participation_weight`, whose docstring lists it); like a
    generator, a battery must also be connected and in the main synchronous component.
    ``source`` says where the battery's ``activePowerControl`` extension is read from, see
    :func:`~._aux_battery_apc.battery_active_power_control`.
    """
    if df_batt is None or not len(df_batt):
        return {}
    for col in ("connected", "target_p", "min_p", "max_p", "bus_id"):
        if col not in df_batt.columns:
            return {}
    participate, droop, min_target_p, max_target_p = _battery_active_power_control(net, df_batt, source)
    weight = olf_participation_weight(df_batt["target_p"].to_numpy(float),
                                      df_batt["min_p"].to_numpy(float),
                                      df_batt["max_p"].to_numpy(float),
                                      participate, droop, min_target_p, max_target_p)
    df_bus = net.get_buses(attributes=["synchronous_component"])
    main_sync = df_bus["synchronous_component"].value_counts().idxmax()
    batt_sync = df_batt["bus_id"].map(df_bus["synchronous_component"]).to_numpy()
    mask = df_batt["connected"].to_numpy(bool) & (weight > 0.) & (batt_sync == main_sync)
    return {int(i): float(weight[i]) for i in np.flatnonzero(mask)}


def _can_participate_slack_weights(net, df_gen, df_batt, can_participate_slack, source="auto"):
    """The raw weights (``max_p / droop``, the unit of :func:`_default_distributed_slack`)
    of the units ``can_participate_slack`` flags -- what ``bake_outer_loops`` left out of
    the slack only because OLF capped them at an active limit: the weight OLF's rule
    gives them as participants, their ``participate`` flag set aside. As a slack
    participant, a flagged unit must be connected, in the main synchronous component and
    carry a positive weight; the others are dropped (they could not take a share anyway).

    Returns ``(gen_weight, batt_weight)``, arrays aligned on ``df_gen`` / ``df_batt``, 0
    where not flagged. An id that is neither a generator nor a battery raises."""
    ids = pd.Index([str(el) for el in can_participate_slack])
    batt_index = df_batt.index if df_batt is not None else pd.Index([])
    unknown = ids.difference(df_gen.index).difference(batt_index)
    if len(unknown):
        raise ValueError(f"`can_participate_slack`: unknown generator / battery id(s) {list(unknown)[:10]}.")
    df_bus = net.get_buses(attributes=["synchronous_component"])
    main_sync = df_bus["synchronous_component"].value_counts().idxmax()

    gen_weight = np.zeros(len(df_gen))
    flagged = df_gen.index.isin(ids)
    if flagged.any():
        try:
            apc = net.get_extensions("activePowerControl")
        except Exception:  # noqa: BLE001 - extension unsupported
            apc = None
        if apc is not None and len(apc) and "droop" in apc.columns:
            droop = apc["droop"].reindex(df_gen.index).to_numpy(float)
        else:
            droop = np.full(len(df_gen), np.nan)
        # the key of _default_distributed_slack: OLF's default droop without an extension
        # row, no participation with a droop of 0
        droop_used = np.where(np.isfinite(droop), droop, _OLF_DEFAULT_DROOP)
        with np.errstate(divide="ignore", invalid="ignore"):
            weight = np.where(droop_used > 0., df_gen["max_p"].to_numpy(float) / droop_used, 0.)
        gen_sync = df_gen["bus_id"].map(df_bus["synchronous_component"]).to_numpy()
        ok = (flagged & df_gen["connected"].to_numpy(bool) & (gen_sync == main_sync)
              & np.isfinite(weight) & (weight > 0.))
        gen_weight = np.where(ok, weight, 0.)

    batt_weight = np.zeros(len(batt_index))
    b_flagged = batt_index.isin(ids)
    if b_flagged.any():
        _, droop, min_target_p, max_target_p = _battery_active_power_control(net, df_batt, source)
        # OLF's key with the participation the bake removed put back
        weight = olf_participation_weight(df_batt["target_p"].to_numpy(float),
                                          df_batt["min_p"].to_numpy(float),
                                          df_batt["max_p"].to_numpy(float),
                                          np.ones(len(df_batt), dtype=bool), droop,
                                          min_target_p, max_target_p)
        batt_sync = df_batt["bus_id"].map(df_bus["synchronous_component"]).to_numpy()
        ok = b_flagged & df_batt["connected"].to_numpy(bool) & (batt_sync == main_sync) & (weight > 0.)
        batt_weight = np.where(ok, weight, 0.)
    return gen_weight, batt_weight


def _held_bound(target_p, min_p, max_p, overshoot):
    """The bound a unit the bake capped is held at (``True``: its upper one), all in generator
    convention: the side of the overshoot when it is known (positive: OLF's raw share took it
    above its upper limit), else the upper bound for a unit at its ``max_p``, the lower one
    otherwise (a unit at its ``min_p``, or one stopped at 0 MW on its way down)."""
    over = np.nan_to_num(np.asarray(overshoot, dtype=float))
    at_max = np.asarray(target_p, dtype=float) >= np.asarray(max_p, dtype=float) - 1e-6
    return np.where(over != 0., over > 0., at_max)


def _hold_capped(set_status, weight, target_p, min_p, max_p, overshoot):
    """Hold every unit of positive ``weight`` (one family, arrays aligned on it) at the bound
    :func:`_held_bound` says, with ``set_status(el_id, status)``."""
    high = _held_bound(target_p, min_p, max_p, overshoot)
    for el_id in np.flatnonzero(np.asarray(weight) > 0.):
        set_status(int(el_id), SlackStatus.AT_UPPER_BOUND if high[el_id] else SlackStatus.AT_LOWER_BOUND)


def _aux_add_slack(model, net, df_gen, gen_slack_id, slack_bus_id,
                   df_batt=None, battery_active_power_control="auto", can_participate_slack=None,
                   can_participate_slack_overshoot=None):
    """Resolve and assign the slack bus(es) of ``model``: an explicit
    ``gen_slack_id`` / ``slack_bus_id``, else OpenLoadFlow's default distributed
    slack (see :func:`_default_distributed_slack`), else a single slack on the
    most-connected generator bus. Returns ``gen_slack_ids_int``, the (0-based,
    ``df_gen``-indexed) list of slack generator ids -- used by `initLSGrid.py`
    to mark ``gen_sub["desired_slack"]``.

    Only OpenLoadFlow's default distributed slack also distributes on the batteries of
    ``df_batt`` (:func:`_default_battery_slack`, in the order and labelling the storage
    units were added to ``model``): an explicit ``gen_slack_id`` / ``slack_bus_id`` is
    taken as the whole slack. Generator and battery weights are normalised together --
    they are in the same unit, and normalising each family on its own would change
    their ratio.

    ``can_participate_slack`` (ids of generators / batteries, see
    :func:`_can_participate_slack_weights`) flags the units the bake left out of the slack
    only because they sat at an active limit: they can join the slack, with their OLF weight
    normalised with the participants' (``LSGrid.set_gen_can_participate_slack``), and are
    held at the limit they sat at (``LSGrid.set_gen_slack_status``) -- on the side
    ``can_participate_slack_overshoot`` gives (its sign: positive above the upper limit), or
    the one their target sits at when it is not given. Only with OpenLoadFlow's default
    distributed slack: an explicit slack has no such scale to share."""
    if battery_active_power_control not in BATTERY_APC_SOURCES:
        raise RuntimeError(f"Unknown `battery_active_power_control` {battery_active_power_control!r}, "
                           f"use one of {BATTERY_APC_SOURCES}.")
    battery_weights = {}
    default_slack = gen_slack_id is None and slack_bus_id is None
    if can_participate_slack is not None and len(can_participate_slack) and not default_slack:
        raise ValueError("`can_participate_slack` needs OpenLoadFlow's default distributed slack "
                         "(gen_slack_id=None and slack_bus_id=None): its weights are on that scale.")
    if (can_participate_slack_overshoot is not None and len(can_participate_slack_overshoot)
            and (can_participate_slack is None or not len(can_participate_slack))):
        raise ValueError("`can_participate_slack_overshoot` is only read for the units of "
                         "`can_participate_slack`, which is not given.")
    if default_slack:
        # Default: reproduce OpenLoadFlow's distributed slack, sharing the
        # active-power mismatch over the participating generators (see
        # _default_distributed_slack) and batteries. Returns None -- handled by the
        # single most-connected slack fallback below -- when no participating
        # generator is found.
        gen_slack_id = _default_distributed_slack(net, df_gen)
        if gen_slack_id is not None:
            battery_weights = _default_battery_slack(net, df_batt, battery_active_power_control)

    if gen_slack_id is not None:
        if slack_bus_id is not None:
            raise RuntimeError("You provided both gen_slack_id and slack_bus_id "
                               "which is not possible.")
        if isinstance(gen_slack_id, (str, int, np.int32, np.int64, np.str_, tuple)):
            single_slack = True
            fun_slack = handle_slack_one_el
        else:
            single_slack = False
            fun_slack = handle_slack_iterable
        gen_slack_ids_int, gen_slack_weights = fun_slack(df_gen, gen_slack_id)
        total_weight = None
        if single_slack:
            if gen_slack_weights is None:
                raise RuntimeError(f"The slack {gen_slack_id} is disconnected.")
            gen_slack_ids_int = [gen_slack_ids_int]
            gen_slack_weights_fixed = [1.]
        else:
            gen_slack_weights_fixed = np.asarray([el if el is not None else np.nan for el in gen_slack_weights])
            mask_finite = np.isfinite(gen_slack_weights_fixed)
            if not mask_finite.any():
                raise RuntimeError(f"No connected generators match the slack {gen_slack_id}")
            total_weight = gen_slack_weights_fixed[mask_finite].sum() + sum(battery_weights.values())
            gen_slack_weights_fixed[mask_finite] /= total_weight

        for gen_slack_id_int, gen_slack_weight in zip(gen_slack_ids_int, gen_slack_weights_fixed):
            if np.isfinite(gen_slack_weight):
                model.add_gen_slackbus(gen_slack_id_int, gen_slack_weight)
        if total_weight is not None:
            for storage_id, weight in battery_weights.items():
                model.add_storage_slackbus(storage_id, weight / total_weight)
            if default_slack and can_participate_slack is not None and len(can_participate_slack):
                gen_w, batt_w = _can_participate_slack_weights(net, df_gen, df_batt, can_participate_slack,
                                                               battery_active_power_control)
                over = pd.Series(dtype=float)
                if can_participate_slack_overshoot is not None and len(can_participate_slack_overshoot):
                    # how far beyond its limit each flagged unit was (MW, signed): only its sign,
                    # the side it is held at, is read
                    over = pd.Series(can_participate_slack_overshoot, dtype=float)
                    over.index = over.index.astype(str)
                if (gen_w > 0.).any():
                    model.set_gen_can_participate_slack(gen_w > 0., gen_w / total_weight)
                    _hold_capped(model.set_gen_slack_status, gen_w, df_gen["target_p"].to_numpy(float),
                                 df_gen["min_p"].to_numpy(float), df_gen["max_p"].to_numpy(float),
                                 over.reindex(df_gen.index).fillna(0.).to_numpy())
                if (batt_w > 0.).any():
                    model.set_storage_can_participate_slack(batt_w > 0., batt_w / total_weight)
                    # IIDM's own (generator) convention, as the limits are
                    _hold_capped(model.set_storage_slack_status, batt_w, df_batt["target_p"].to_numpy(float),
                                 df_batt["min_p"].to_numpy(float), df_batt["max_p"].to_numpy(float),
                                 over.reindex(df_batt.index).fillna(0.).to_numpy())
    elif slack_bus_id is not None:
        gen_bus = np.array([el.bus_id for el in model.get_generators()])
        gen_is_conn_slack = gen_bus == model._orig_to_ls[slack_bus_id]
        nb_conn = gen_is_conn_slack.sum()
        if nb_conn == 0:
            raise RuntimeError(f"There is no generator connected to bus {slack_bus_id}. It cannot be the slack")
        gen_slack_ids_int = []
        for gen_id, is_slack in enumerate(gen_is_conn_slack):
            if is_slack:
                gen_slack_ids_int.append(gen_id)
                model.add_gen_slackbus(gen_id, 1. / nb_conn)
    else:
        # nothing provided and the default distributed slack found no participating
        # generator: fall back to a single slack on the most-connected generator bus
        bus_id, gen_id = model.assign_slack_to_most_connected()
        # -1: a storage unit holds it, no generator (the -1 would flag the last generator)
        gen_slack_ids_int = [gen_id] if gen_id >= 0 else []

    return gen_slack_ids_int


def _aux_olf_slack_participation(model, net, df_gen, df_batt, params, battery_source="auto"):
    """Let every generator and battery OpenLoadFlow's distributed slack shares on join the
    slack, with its key (:func:`._olf_rules.participation_weight`), and
    give each unit its ``activePowerControl`` target range as active power limits: what the
    ``DistributedSlack`` outer loop reads. Independent of the slack the Newton itself uses
    (a single one, for the ``NROuter_*`` algorithms). ``df_gen`` / ``df_batt`` are in the
    order the units were added to ``model``."""
    if len(df_gen):
        weight = _olf_rules.generator_participation_weight(net, df_gen, params).to_numpy(float)
        flags = df_gen["connected"].to_numpy(bool) & (weight > 0.)
        model.set_gen_can_participate_slack(list(flags), np.where(flags, weight, 0.))
        apc = _olf_rules.generator_active_power_control(net, df_gen.index)
        min_tp, max_tp = _olf_rules.target_p_range(df_gen["min_p"], df_gen["max_p"],
                                                   apc["min_target_p"], apc["max_target_p"])
        model.set_gen_p_limits(min_tp, max_tp)
    if df_batt is not None and len(df_batt):
        participate, droop, min_target_p, max_target_p = _battery_active_power_control(
            net, df_batt, battery_source)
        # IIDM's own (generator) convention, as the participation rule and the limits read it
        weight = _olf_rules.participation_weight(df_batt["target_p"], df_batt["min_p"], df_batt["max_p"],
                                                 participate, droop, min_target_p, max_target_p, params)
        flags = df_batt["connected"].to_numpy(bool) & (weight > 0.)
        model.set_storage_can_participate_slack(list(flags), np.where(flags, weight, 0.))
        min_tp, max_tp = _olf_rules.target_p_range(df_batt["min_p"], df_batt["max_p"], min_target_p, max_target_p)
        model.set_storage_p_limits(min_tp, max_tp)
