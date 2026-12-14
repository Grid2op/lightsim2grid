# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The slack of a test grid, written with the slack model's setters (``docs/slack.rst``).

What most tests mean by "this generator is the slack": the unit joins the active power
balancing with a raw weight (released if it was held at a limit), and a grid with no angle
reference yet takes the unit's bus as one, as the rule's choice
(``LSGrid.adopt_angle_ref_bus``). The C++ tests have the same helpers
(``src/tests/slack_helpers.hpp``), except that theirs do not release a held unit: there a unit
held at a limit stays held when it joins, or leaves."""

import numpy as np

from lightsim2grid.lightsim2grid_cpp import SlackStatus


def _join(grid, el_id, weight, set_can_join, set_weight, set_status, elements):
    el_id = int(el_id)
    set_can_join(el_id, True)
    set_weight(el_id, float(weight))
    set_status(el_id, SlackStatus.NO_SHARE)
    if grid.get_angle_ref_bus() < 0:
        el = elements[el_id]
        if el.connected:
            grid.adopt_angle_ref_bus(int(el.bus_id))


def join_slack_gen(grid, gen_id, weight=1.):
    """The generator ``gen_id`` joins with ``weight``; see the module docstring."""
    _join(grid, gen_id, weight, grid.set_gen_can_join_slack, grid.set_gen_slack_weight,
          grid.set_gen_slack_status, grid.get_generators())


def join_slack_storage(grid, storage_id, weight=1.):
    """The storage unit ``storage_id`` joins with ``weight``; see the module docstring."""
    _join(grid, storage_id, weight, grid.set_storage_can_join_slack, grid.set_storage_slack_weight,
          grid.set_storage_slack_status, grid.get_storages())


def _leave(grid, el_id, set_can_join, set_weight, set_status):
    el_id = int(el_id)
    set_can_join(el_id, False)
    set_weight(el_id, 0.)
    set_status(el_id, SlackStatus.NO_SHARE)


def leave_slack_gen(grid, gen_id):
    """The generator ``gen_id`` no longer joins, with a weight of 0. The angle reference stays
    where it is: nothing but its bus leaving the grid moves it."""
    _leave(grid, gen_id, grid.set_gen_can_join_slack, grid.set_gen_slack_weight,
           grid.set_gen_slack_status)


def leave_slack_storage(grid, storage_id):
    """The same as :func:`leave_slack_gen`, for the storage unit ``storage_id``."""
    _leave(grid, storage_id, grid.set_storage_can_join_slack, grid.set_storage_slack_weight,
           grid.set_storage_slack_status)


def set_gens_can_join(grid, flags, weights, keep=()):
    """The flagged generators can join with their (raw) weight; the others cannot, except the
    ids of ``keep``, which keep joining with their own weight. Nobody is released from a
    hold, and the angle reference is not touched."""
    _set_can_join(flags, weights, keep, grid.set_gen_can_join_slack, grid.set_gen_slack_weight)


def set_storages_can_join(grid, flags, weights, keep=()):
    """The same as :func:`set_gens_can_join`, for the storage units."""
    _set_can_join(flags, weights, keep, grid.set_storage_can_join_slack, grid.set_storage_slack_weight)


def _set_can_join(flags, weights, keep, set_can_join, set_weight):
    flags = np.asarray(flags, dtype=bool)
    weights = np.asarray(weights, dtype=float)
    keep = {int(el) for el in keep}
    for el_id, flag in enumerate(flags):
        if flag:
            set_weight(el_id, float(weights[el_id]))
            set_can_join(el_id, True)
        elif el_id not in keep:
            set_can_join(el_id, False)


def user_angle_ref_bus(grid):
    """The angle reference the user set (``set_angle_ref_bus``), ``-1`` when it is the rule's."""
    return grid.get_angle_ref_bus() if grid.get_angle_ref_bus_by_user() else -1


def forget_user_angle_ref_bus(grid):
    """The user's angle reference becomes the rule's choice: the bus stays, until it leaves
    the grid."""
    bus = grid.get_angle_ref_bus()
    if bus >= 0:
        grid.adopt_angle_ref_bus(bus)


def join_weight(el):
    """The raw weight a unit (a ``GenInfo``, ``StorageInfo``, ...) joins with: its
    ``slack_weight`` when it can join, 0 when it cannot."""
    return el.slack_weight if el.can_join_slack else 0.
