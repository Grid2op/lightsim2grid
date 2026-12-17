# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Checks of the data the outer loops of the ``NROuter_*`` algorithms read on a grid."""

import warnings

__all__ = ["distributed_slack_is_idle", "warn_if_distributed_slack_idle"]


def _units(grid):
    """Every unit of ``grid`` that may join the active power balancing: generators, storage
    units, loads and static generators."""
    return (list(grid.get_generators()) + list(grid.get_storages())
            + list(grid.get_loads()) + list(grid.get_static_generators()))


def _slack_bus(grid):
    """The bus holding the angle reference, the one whose mismatch the loop shares: the grid's,
    or the one its rule would choose at the next solve. ``None`` on a grid without a connected
    bus."""
    bus = grid.get_angle_ref_bus()
    if bus >= 0:
        return bus
    try:
        return grid.copy().choose_angle_ref_bus()
    except RuntimeError:
        return None


def distributed_slack_is_idle(grid) -> bool:
    """
    Whether the ``DistributedSlack`` outer loop is in the outer loops of ``grid`` but has
    nothing to act on: no connected unit that can join the active power balancing (with a
    positive ``slack_weight``) stands off the angle reference bus, so that bus takes all of
    the active power imbalance. The loop is then dropped at run time, which says nothing on
    its own (unless built with ``run_without_participant``: it then runs, and is not idle).

    This is what a single-slack grid looks like (one ``slack=True`` generator or one ext_grid
    of a pandapower grid): see ``init_from_pandapower(slack_weight_can_participate=True)``
    or ``LSGrid.set_gen_can_join_slack`` to give it units to share on.
    """
    from lightsim2grid.algorithm import DistributedSlack
    loops = [loop for loop in grid.get_outer_loops() if isinstance(loop, DistributedSlack)]
    # run_without_participant: the loop runs (and may fail) whatever the units
    if not loops or any(loop.run_without_participant for loop in loops):
        return False
    slack_bus = _slack_bus(grid)
    if slack_bus is None:
        return False
    for el in _units(grid):
        if (el.connected and el.bus_id >= 0 and el.can_join_slack and el.slack_weight > 0.
                and el.bus_id != slack_bus):
            return False
    return True


def warn_if_distributed_slack_idle(grid) -> bool:
    """Warn when ``grid`` runs an ``NROuter_*`` algorithm and :func:`distributed_slack_is_idle`.
    Returns whether it warned."""
    if not str(grid.get_algo_name()).startswith("NROuter"):
        return False
    if not distributed_slack_is_idle(grid):
        return False
    warnings.warn("The DistributedSlack outer loop has no unit to share the active power imbalance on "
                  "(no unit that can join the slack stands off the angle reference bus): it will not run, "
                  "and that bus takes all of the imbalance. With a pandapower grid, see "
                  "`init_from_pandapower(..., slack_weight_can_participate=True)` (or "
                  "`LightSimBackend(loader_kwargs={'slack_weight_can_participate': True})`); otherwise "
                  "`LSGrid.set_gen_can_join_slack`.",
                  UserWarning)
    return True
