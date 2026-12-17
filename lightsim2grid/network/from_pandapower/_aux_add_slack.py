# Copyright (c) 2020-2023, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

from typing import Literal
import warnings
import numpy as np

from ._pp_bus_to_ls_bus import pp_bus_to_ls
from ._my_const import ALLOWED_PP_ORIG_FILE
from ._aux_add_gen import _gen_p_mw, _deactivate_offline_gens


def _aux_add_slack(
    model,
    pp_net,
    pp_to_ls,
    pp_orig_file : ALLOWED_PP_ORIG_FILE = "pandapower_v2",
    slack_weight_can_participate: bool = False):
    """
    Say which units of the lightsim2grid "model" can join the active power balancing, with
    which ``slack_weight``, and which bus is the angle reference, from the slack of the
    pandapower network (``docs/dev_notes/slack_handling_refactor.md``, "Loaders").

    The slack units are the generators with ``slack=True`` (and, with ``pandapower_v3``, the
    ones with a non-zero ``slack_weight``). Without any, the ``ext_grid`` in service: the
    generators standing on their buses if every ext_grid bus has one, else one generator
    added per ext_grid.

    Each unit has one weight, its pandapower ``slack_weight`` (a NaN or a negative one is 0,
    with a warning); with ``slack_weight_can_participate``, every other generator with a
    positive ``slack_weight`` can join too. When no unit that can join has a positive weight,
    the slack units share equally (a single one takes it all: the classical slack).

    The angle reference is the bus of the first ext_grid when the ext_grids are the slack, else
    the one of the first slack generator, as the rule's choice
    (``LSGrid.adopt_angle_ref_bus``): it is re-chosen when its bus leaves the grid.

    Parameters
    ----------
    model
    pp_net
    slack_weight_can_participate: bool
        See ``init_from_pandapower``.

    Returns
    -------
    added_gen_bus: numpy array
        The lightsim2grid bus of the generators this function ADDED to the model, if
        any. It adds one per `ext_grid` when no generator stands on the slack bus (see
        below), which makes the generator container longer than `pp_net.gen` -- and
        whoever needs to say something per generator (`init`, setting the substation
        ids) has to know about them. Empty in every other case.

    """
    # as pandapower, an ext_grid out of service is not a slack
    ext_grid = pp_net.ext_grid.loc[pp_net.ext_grid["in_service"].astype(bool)]
    slack_coeff = None
    added_gen_bus = np.array([], dtype=int)  # no generator added, unless said otherwise below
    ext_grid_is_slack = False  # the slack units stand on the ext_grid buses
    if np.any(pp_net.gen["slack"].to_numpy()):
        possible_slack = pp_net.gen["slack"].to_numpy(dtype=bool).copy()
        if pp_orig_file == "pandapower_v3" and "slack_weight" in pp_net.gen:
            # in pandapower 3 even if a generator is not marked as a slack, but has a 
            # slack weight != 0. then it's a slack. It was not the case in pandapower 2...
            possible_slack |= pp_net.gen["slack_weight"].abs().to_numpy() > 1e-6
        slack_gen_ids = possible_slack.nonzero()[0]
        if "slack_weight" in pp_net.gen:
            slack_coeff = pp_net.gen["slack_weight"].to_numpy(dtype=float)[slack_gen_ids]
        for slack_id in slack_gen_ids:
            model.change_v_gen(slack_id, pp_net.gen["vm_pu"].iloc[slack_id])

        # in this case the ext grid is not taken into account, i raise a warning if
        # there is one
        if ext_grid.shape[0] >= 1:
            warnings.warn("LightSim will not consider the pandapower \"ext_grid\" as there "
                          "are already generators tagged as slack bus")
    else:
        # there is no slack bus in the generator of the pp grid
        warnings.warn("LightSim has not found any generators tagged as \"slack bus\" in the pandapower network."
                      "I will attempt to add some from the ext_grid.")
        if ext_grid.shape[0] == 0:
            raise RuntimeError("No slack in the pandapower network: no generator with slack=True and no ext_grid "
                               "in service.")
        slack_bus_ids = pp_bus_to_ls(ext_grid["bus"].to_numpy(), pp_to_ls)
        ext_grid_is_slack = True

        if np.all(np.isin(slack_bus_ids, pp_bus_to_ls(pp_net.gen["bus"].to_numpy(), pp_to_ls))):
            # all slack buses have a generator connected to them
            # so i assume it was just a computation artifact, and assign these generators as slack buses
            slack_gen_ids = np.isin(pp_bus_to_ls(pp_net.gen["bus"].to_numpy(), pp_to_ls), slack_bus_ids)  # id of generators connected to slack bus
            slack_gen_ids = np.where(slack_gen_ids)[0]  # keep only the id of the generators
            if "slack_weight" in pp_net.gen:
                slack_coeff = pp_net.gen["slack_weight"].to_numpy(dtype=float)[slack_gen_ids]
        else:
            # at least one slack bus has no generator connected to it
            # so I assume i need to add as many generators as number of slack bus
            nb_slack = len(slack_bus_ids)
            if "slack_weight" in ext_grid:
                slack_coeff = ext_grid["slack_weight"].to_numpy(dtype=float).copy()
            else:
                slack_coeff = np.ones(nb_slack)
            # the part of the imbalance each added generator starts with: its share by weight,
            # an equal one when the weights are unusable
            coeff_ok = _usable_weights(slack_coeff, "ext_grid slack", warn=False)
            if coeff_ok.sum() > 0.:
                slack_coeff_norm = coeff_ok / coeff_ok.sum()
            else:
                slack_coeff_norm = np.full(nb_slack, 1.0 / nb_slack)

            slack_gen_ids = np.arange(nb_slack) + pp_net.gen.shape[0]
            gen_p_mw = _gen_p_mw(pp_net)
            slack_contrib = -1.0 * (np.sum(gen_p_mw) - np.sum(pp_net.load["p_mw"]) ) * slack_coeff_norm
            vm_pu = 1.0 * ext_grid["vm_pu"].to_numpy()
            gen_p = np.concatenate((gen_p_mw, slack_contrib))
            gen_v = np.concatenate((pp_net.gen["vm_pu"].to_numpy(), vm_pu))
            gen_bus = np.concatenate((pp_bus_to_ls(pp_net.gen["bus"].to_numpy(), pp_to_ls), slack_bus_ids))
            gen_min_q = np.concatenate((pp_net.gen["min_q_mvar"].to_numpy(), [-999999. for _ in range(nb_slack)]))
            gen_max_q = np.concatenate((pp_net.gen["max_q_mvar"].to_numpy(), [+99999. for _ in range(nb_slack)]))
            model.init_generators(gen_p, gen_v, gen_min_q, gen_max_q, gen_bus)
            # init_generators reconnects every generator, the offline ones included
            _deactivate_offline_gens(model, pp_net)
            added_gen_bus = np.array(slack_bus_ids)

    # the units that can join the active power balancing, each with its one slack weight
    nb_gen = len(model.get_generators())
    can_join = np.zeros(nb_gen, dtype=bool)
    weight = np.zeros(nb_gen)
    can_join[slack_gen_ids] = True
    weight[slack_gen_ids] = (_usable_weights(slack_coeff, "slack")
                             if slack_coeff is not None else 0.)
    if slack_weight_can_participate and "slack_weight" in pp_net.gen and pp_net.gen.shape[0]:
        nb_pp_gen = pp_net.gen.shape[0]
        raw = _usable_weights(pp_net.gen["slack_weight"].to_numpy(dtype=float), "generator slack")
        others = np.zeros(nb_gen, dtype=bool)
        others[:nb_pp_gen] = (raw > 0.) & ~can_join[:nb_pp_gen]
        can_join |= others
        weight[:nb_pp_gen][others[:nb_pp_gen]] = raw[others[:nb_pp_gen]]
    if weight[can_join].sum() == 0.:
        # no unit has a weight: the slack units share equally (a single one takes it all, the
        # classical slack)
        weight[slack_gen_ids] = 1.
    for gen_id in np.flatnonzero(can_join):
        model.set_gen_slack_weight(int(gen_id), float(weight[gen_id]))
        model.set_gen_can_join_slack(int(gen_id), True)

    # the angle reference: the bus of the first ext_grid when it is the slack, else the one of
    # the first connected slack generator
    ref_bus = None
    if ext_grid_is_slack:
        ref_bus = int(slack_bus_ids[0])
    else:
        gens = model.get_generators()
        for slack_gen_id in slack_gen_ids:
            if gens[int(slack_gen_id)].connected:
                ref_bus = int(gens[int(slack_gen_id)].bus_id)
                break
    if ref_bus is not None and ref_bus >= 0:
        model.adopt_angle_ref_bus(ref_bus)

    return added_gen_bus


def _usable_weights(raw, what, warn=True):
    """``raw`` slack weights as lightsim2grid takes them: finite and >= 0. A NaN or a negative
    one is no weight (0), with a warning."""
    weights = np.asarray(raw, dtype=float).copy()
    bad = ~np.isfinite(weights) | (weights < 0.)
    if bad.any():
        if warn:
            warnings.warn(f"Some {what} weights were NaN or negative: they are taken as 0.")
        weights[bad] = 0.
    return weights
