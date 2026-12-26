# Copyright (c) 2023-2025, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

import warnings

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


def _default_distributed_slack(net, df_gen, out_of_service=False):
    """The generators of OpenLoadFlow's default distributed slack, and their weights.

    Returns a ``{generator_name: weight}`` dict, in ``df_gen``'s order, or ``None`` if no
    generator can join (the grid then has nothing to take the active power balancing: the
    solves report ``ActivePowerUnbalanced``).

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
      participate;
    * the per-generator weight matches OLF's default ``PROPORTIONAL_TO_GENERATION_P_MAX``
      balance type exactly (``GenerationActivePowerDistributionStep.getParticipationFactor``,
      ``MAX`` case): ``max_p / droop``, where ``droop`` is the ``activePowerControl``
      extension's droop; a generator WITHOUT an extension row gets OLF's hardcoded
      ``DEFAULT_DROOP = 4``. A generator whose extension row carries ``droop = 0``
      (which is also what pypowsybl reports for an unset droop) does **not**
      participate: OLF's effective distribution (the generators whose P moves for a
      load change) is the ``droop > 0`` set, with shares equal to ``max_p / droop``.
      **Not** the extension's ``participation_factor`` -- that key is only used
      under the (different, not reproduced here) ``PROPORTIONAL_TO_GENERATION_PARTICIPATION_FACTOR``
      balance type, even though real grids often set both fields together;
    * a generator dispatched *at* its ``max_p`` stays a participant (OLF's
      ``checkActivePowerControl`` only rejects ``target_p > max_p``): OLF caps it
      when the mismatch is positive and redistributes, so its share is direction
      dependent there -- a dynamic effect no static weight can reproduce.

    The batteries take part too, with the same key (see :func:`_default_battery_slack`);
    they are added by :func:`_aux_add_slack`, not here.

    The angle reference is not chosen here: it is a bus, which needs no unit (see
    :func:`_slack_terminal_bus` and :func:`_aux_add_slack`).

    ``out_of_service``: return the others instead, those the same rule and key would let in were
    they connected in the main synchronous component.
    """
    names = df_gen.index
    if len(names) == 0:
        return None
    connected = df_gen["connected"].to_numpy(bool)

    # participation set + sharing key: OpenLoadFlow's rule, shared with the batteries and
    # with bake_outer_loops (_olf_rules.participation_weight: the extension's participate
    # flag and droop, a zero or implausible target, the target range).
    weight = _olf_rules.generator_participation_weight(net, df_gen).to_numpy(float)
    mask = connected & np.isfinite(weight) & (weight > 0.)

    # main-component filter: mirrors OLF's own `LfSynchronousNetwork.getBuses()`
    # restriction. Real grids carry many small boundary islands that satisfy the
    # participation tests above.
    df_bus = net.get_buses(attributes=["synchronous_component"])
    main_sync = df_bus["synchronous_component"].value_counts().idxmax()
    gen_sync = df_gen["bus_id"].map(df_bus["synchronous_component"]).to_numpy()
    mask = mask & (gen_sync == main_sync)
    if out_of_service:
        mask = np.isfinite(weight) & (weight > 0.) & ~mask

    if not mask.any():
        return None
    return {names[i]: float(weight[i]) for i in np.flatnonzero(mask)}


def _default_battery_slack(net, df_batt, source="auto", out_of_service=False):
    """The batteries' part of OpenLoadFlow's default distributed slack.

    Returns ``{position in df_batt: weight}``, the weights in the unit of
    :func:`_default_distributed_slack`'s (``max_p / droop``), so that both are normalised
    together. OpenLoadFlow distributes the slack on a battery with the generators' rule
    (:func:`~._aux_battery_apc.olf_participation_weight`, whose docstring lists it); like a
    generator, a battery must also be connected and in the main synchronous component.
    ``source`` says where the battery's ``activePowerControl`` extension is read from, see
    :func:`~._aux_battery_apc.battery_active_power_control`. ``out_of_service``: as for
    :func:`_default_distributed_slack`.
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
    mask = df_batt["connected"].to_numpy(bool) & (batt_sync == main_sync)
    mask = (weight > 0.) & (~mask if out_of_service else mask)
    return {int(i): float(weight[i]) for i in np.flatnonzero(mask)}


def _held_at_limit_weights(net, df_gen, df_batt, slack_held_at_limit, source="auto"):
    """The raw weights (``max_p / droop``, the unit of :func:`_default_distributed_slack`)
    of the units ``slack_held_at_limit`` flags -- what ``bake_outer_loops`` left out of
    the slack only because OLF capped them at an active limit: the weight OLF's rule
    gives them as participants, their ``participate`` flag set aside. As a slack
    participant, a flagged unit must be connected, in the main synchronous component and
    carry a positive weight; the others are dropped (they could not take a share anyway).

    Returns ``(gen_weight, batt_weight)``, arrays aligned on ``df_gen`` / ``df_batt``, 0
    where not flagged. An id that is neither a generator nor a battery raises."""
    ids = pd.Index([str(el) for el in slack_held_at_limit])
    batt_index = df_batt.index if df_batt is not None else pd.Index([])
    unknown = ids.difference(df_gen.index).difference(batt_index)
    if len(unknown):
        raise ValueError(f"`slack_held_at_limit`: unknown generator / battery id(s) {list(unknown)[:10]}.")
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


def _join(set_weight, set_can_join, el_id, weight):
    """One unit can join the active power balancing, with its raw ``weight``."""
    set_weight(int(el_id), float(weight))
    set_can_join(int(el_id), True)


def _slack_terminal_bus(model, net, df_gen, bus_df):
    """The lightsim2grid bus of the network's ``slackTerminal`` extension in its main
    synchronous component -- the slack bus OpenLoadFlow reads first (``read_slack_bus``, on by
    default) -- or ``None`` without one there (OpenLoadFlow then selects its slack bus, as the
    grid's own rule does)."""
    try:
        ext = net.get_extensions("slackTerminal")
    except Exception:  # noqa: BLE001 - extension unsupported
        return None
    if ext is None or not len(ext) or "bus_id" not in ext.columns:
        return None
    df_bus = net.get_buses(attributes=["synchronous_component"])
    main_sync = df_bus["synchronous_component"].value_counts().idxmax()
    gens = model.get_generators()
    for _, row in ext.iterrows():
        bus_id = row["bus_id"]
        if not isinstance(bus_id, str) or bus_id not in df_bus.index:
            continue  # its terminal is disconnected
        if df_bus.at[bus_id, "synchronous_component"] != main_sync:
            continue
        element_id = row.get("element_id", None)
        if element_id in df_gen.index:
            ls_bus = int(gens[int(df_gen.index.get_loc(element_id))].bus_id)
        elif bus_df is not None and bus_id in bus_df.index:
            ls_bus = int(bus_df.at[bus_id, "bus_global_id"])
        else:
            continue
        if ls_bus >= 0:
            return ls_bus
    return None


def _aux_add_slack(model, net, df_gen, gen_slack_id, slack_bus_id,
                   df_batt=None, battery_active_power_control="auto", slack_held_at_limit=None,
                   slack_held_at_limit_overshoot=None, bus_df=None, out_of_service=False):
    """Say which units of ``model`` can join the active power balancing, with which raw
    ``slack_weight``, and which bus is the angle reference
    (``docs/dev_notes/slack_handling_refactor.md``, "Loaders"):

    * an explicit ``gen_slack_id``: those generators, with the weights given (1 for a single
      one), and the bus of the first one as the angle reference;
    * an explicit ``slack_bus_id``: the generators on that bus, with equal weights, and that
      bus as the angle reference;
    * else OpenLoadFlow's default distributed slack (:func:`_default_distributed_slack`): its
      participants, generators and batteries of ``df_batt`` (:func:`_default_battery_slack`,
      in the order and labelling the storage units were added to ``model``), with OLF's key
      (``max_p / droop``, one scale for both families). The angle reference is OpenLoadFlow's
      slack bus: the bus of the network's ``slackTerminal`` extension
      (:func:`_slack_terminal_bus`) when it has one in its main synchronous component, else
      the grid's rule (``LSGrid.choose_angle_ref_bus``, OpenLoadFlow's
      ``MostMeshedSlackBusSelector``) at the first solve. When OLF's rule finds no participant,
      nothing can join: the solves report ``ActivePowerUnbalanced``, as OpenLoadFlow fails to
      distribute the slack (no unit of the grid is made the slack in their place).

    An angle reference set here is the rule's choice (``LSGrid.adopt_angle_ref_bus``): it is
    re-chosen when its bus leaves the grid. The weights are raw: the grid normalises them.

    ``out_of_service`` (only with OpenLoadFlow's default distributed slack): the units that are
    disconnected or outside the main synchronous component can join too. It is for a grid that
    keeps them disconnected until a switch connects them: they take no share before that.

    Returns ``gen_slack_ids_int``, the (0-based, ``df_gen``-indexed) list of generators that
    can join and are in service -- used by `initLSGrid.py` to mark ``gen_sub["desired_slack"]``.

    ``slack_held_at_limit`` (ids of generators / batteries, see
    :func:`_held_at_limit_weights`) flags the units the bake left out of the slack
    only because they sat at an active limit: they can join too, with their OLF weight, and
    are held at the limit they sat at (``LSGrid.set_gen_slack_status``) -- on the side
    ``slack_held_at_limit_overshoot`` gives (its sign: positive above the upper limit), or
    the one their target sits at when it is not given. Only with OpenLoadFlow's default
    distributed slack: an explicit slack has no such scale to share."""
    if battery_active_power_control not in BATTERY_APC_SOURCES:
        raise RuntimeError(f"Unknown `battery_active_power_control` {battery_active_power_control!r}, "
                           f"use one of {BATTERY_APC_SOURCES}.")
    default_slack = gen_slack_id is None and slack_bus_id is None
    if slack_held_at_limit is not None and len(slack_held_at_limit) and not default_slack:
        raise ValueError("`slack_held_at_limit` needs OpenLoadFlow's default distributed slack "
                         "(gen_slack_id=None and slack_bus_id=None): its weights are on that scale.")
    if (slack_held_at_limit_overshoot is not None and len(slack_held_at_limit_overshoot)
            and (slack_held_at_limit is None or not len(slack_held_at_limit))):
        raise ValueError("`slack_held_at_limit_overshoot` is only read for the units of "
                         "`slack_held_at_limit`, which is not given.")
    if gen_slack_id is not None and slack_bus_id is not None:
        raise RuntimeError("You provided both gen_slack_id and slack_bus_id "
                           "which is not possible.")

    gen_slack_ids_int = []
    if default_slack:
        # OpenLoadFlow's distributed slack: its participants, with its key
        ref_bus = _slack_terminal_bus(model, net, df_gen, bus_df)
        if ref_bus is not None:
            model.adopt_angle_ref_bus(ref_bus)
        participants = _default_distributed_slack(net, df_gen) or {}
        battery_weights = _default_battery_slack(net, df_batt, battery_active_power_control)
        for name, weight in participants.items():
            gen_id = int(df_gen.index.get_loc(name))
            _join(model.set_gen_slack_weight, model.set_gen_can_join_slack, gen_id, weight)
            gen_slack_ids_int.append(gen_id)
        for storage_id, weight in battery_weights.items():
            _join(model.set_storage_slack_weight, model.set_storage_can_join_slack, storage_id, weight)
        if out_of_service:
            for name, weight in (_default_distributed_slack(net, df_gen, out_of_service=True) or {}).items():
                _join(model.set_gen_slack_weight, model.set_gen_can_join_slack, df_gen.index.get_loc(name), weight)
            for storage_id, weight in _default_battery_slack(net, df_batt, battery_active_power_control,
                                                             out_of_service=True).items():
                _join(model.set_storage_slack_weight, model.set_storage_can_join_slack, storage_id, weight)
        if not participants and not battery_weights and not (slack_held_at_limit is not None
                                                             and len(slack_held_at_limit)):
            warnings.warn("No unit can join OpenLoadFlow's distributed slack (none passes its "
                          "participation rule in the main component): nothing takes the active power "
                          "balancing, and the solves report ActivePowerUnbalanced.")
        if slack_held_at_limit is not None and len(slack_held_at_limit):
            _add_held_at_limit(model, net, df_gen, df_batt, slack_held_at_limit,
                                 slack_held_at_limit_overshoot, battery_active_power_control)
        return gen_slack_ids_int

    if gen_slack_id is not None:
        if isinstance(gen_slack_id, (str, int, np.int32, np.int64, np.str_, tuple)):
            gen_id, weight = handle_slack_one_el(df_gen, gen_slack_id)
            if weight is None:
                raise RuntimeError(f"The slack {gen_slack_id} is disconnected.")
            ids, weights = [gen_id], [1.]
        else:
            ids, weights = handle_slack_iterable(df_gen, gen_slack_id)
            if all(w is None for w in weights):
                raise RuntimeError(f"No connected generators match the slack {gen_slack_id}")
        for gen_id, weight in zip(ids, weights):
            if weight is None or not np.isfinite(weight):
                continue
            _join(model.set_gen_slack_weight, model.set_gen_can_join_slack, gen_id, weight)
            gen_slack_ids_int.append(int(gen_id))
        # the angle reference: the bus of the first one
        model.adopt_angle_ref_bus(int(model.get_generators()[gen_slack_ids_int[0]].bus_id))
    else:
        ref_bus = model._orig_to_ls[slack_bus_id]
        gen_bus = np.array([el.bus_id for el in model.get_generators()])
        gen_is_conn_slack = gen_bus == ref_bus
        if gen_is_conn_slack.sum() == 0:
            raise RuntimeError(f"There is no generator connected to bus {slack_bus_id}. It cannot be the slack")
        for gen_id in np.flatnonzero(gen_is_conn_slack):
            _join(model.set_gen_slack_weight, model.set_gen_can_join_slack, gen_id, 1.)
            gen_slack_ids_int.append(int(gen_id))
        model.adopt_angle_ref_bus(int(ref_bus))
    return gen_slack_ids_int


def _add_held_at_limit(model, net, df_gen, df_batt, slack_held_at_limit, overshoot, battery_source):
    """The units of ``slack_held_at_limit`` join with their OLF weight, held at the limit
    they sat at (see :func:`_aux_add_slack`)."""
    gen_w, batt_w = _held_at_limit_weights(net, df_gen, df_batt, slack_held_at_limit,
                                                   battery_source)
    over = pd.Series(dtype=float)
    if overshoot is not None and len(overshoot):
        # how far beyond its limit each flagged unit was (MW, signed): only its sign,
        # the side it is held at, is read
        over = pd.Series(overshoot, dtype=float)
        over.index = over.index.astype(str)
    for gen_id in np.flatnonzero(gen_w > 0.):
        _join(model.set_gen_slack_weight, model.set_gen_can_join_slack, gen_id, gen_w[gen_id])
    _hold_capped(model.set_gen_slack_status, gen_w, df_gen["target_p"].to_numpy(float),
                 df_gen["min_p"].to_numpy(float), df_gen["max_p"].to_numpy(float),
                 over.reindex(df_gen.index).fillna(0.).to_numpy())
    for storage_id in np.flatnonzero(batt_w > 0.):
        _join(model.set_storage_slack_weight, model.set_storage_can_join_slack, storage_id, batt_w[storage_id])
    if (batt_w > 0.).any():
        # IIDM's own (generator) convention, as the limits are
        _hold_capped(model.set_storage_slack_status, batt_w, df_batt["target_p"].to_numpy(float),
                     df_batt["min_p"].to_numpy(float), df_batt["max_p"].to_numpy(float),
                     over.reindex(df_batt.index).fillna(0.).to_numpy())


def _only_these_join(set_weight, set_can_join, flags, weight):
    """The units ``flags`` says can join, with their ``weight``, and no other unit of that
    family (a unit that can no longer join keeps its weight)."""
    for el_id, flag in enumerate(flags):
        if flag:
            _join(set_weight, set_can_join, el_id, weight[el_id])
        else:
            set_can_join(int(el_id), False)


def _aux_olf_slack_participation(model, net, df_gen, df_batt, params, battery_source="auto", out_of_service=False):
    """The generators and batteries OpenLoadFlow's distributed slack shares on are the units
    that can join the active power balancing, with its key
    (:func:`._olf_rules.participation_weight`), and no other: this replaces whatever
    :func:`_aux_add_slack` made join, so that every unit has one weight, on OLF's scale (an
    explicit ``gen_slack_id`` then only sets the angle reference). Each unit gets its
    ``activePowerControl`` target range as active power limits: what the ``DistributedSlack``
    outer loop and the pre-pass read. ``df_gen`` / ``df_batt`` are in the order the units
    were added to ``model``. ``out_of_service``: the disconnected units too, see
    :func:`_aux_add_slack`."""
    if len(df_gen):
        weight = _olf_rules.generator_participation_weight(net, df_gen, params).to_numpy(float)
        flags = (df_gen["connected"].to_numpy(bool) | out_of_service) & (weight > 0.)
        _only_these_join(model.set_gen_slack_weight, model.set_gen_can_join_slack, flags, weight)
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
        flags = (df_batt["connected"].to_numpy(bool) | out_of_service) & (weight > 0.)
        _only_these_join(model.set_storage_slack_weight, model.set_storage_can_join_slack, flags,
                         np.asarray(weight, dtype=float))
        min_tp, max_tp = _olf_rules.target_p_range(df_batt["min_p"], df_batt["max_p"], min_target_p, max_target_p)
        model.set_storage_p_limits(min_tp, max_tp)
