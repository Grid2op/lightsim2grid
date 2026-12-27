.. _slack_doc:

The slack: angle reference and active power balancing
=====================================================

A powerflow needs two things a list of set-points does not give: an origin for the voltage
angles, and someone to pay for what the set-points leave unbalanced -- the losses, which are
only known once the powerflow is solved, and any mismatch between production and consumption.
"The slack bus" of the textbooks does both, on one bus, with one generator. lightsim2grid keeps
the two apart, because they are different things and real grids need them apart.

.. contents::
    :local:
    :depth: 2

The three roles
---------------

.. list-table::
    :header-rows: 1
    :widths: 22 22 56

    * - role
      - belongs to
      - what it is
    * - **angle reference**
      - one bus: :func:`~lightsim2grid.network.LSGrid.get_angle_ref_bus`
      - its voltage angle is fixed (``theta = 0``). A pure gauge: flows depend on angle
        differences only, so this is a choice of origin, not a physical constraint. It needs no
        unit on it.
    * - **active power balancing**
      - the units that can join it (``can_join_slack``), each with a ``slack_weight``
      - one unknown, the total ``active_power_balancing``, shared between those units by weight.
        Every bus keeps its active power equation.
    * - **voltage role**
      - a bus
      - PV (voltage magnitude held, reactive power free) or PQ. Decided by the voltage control of
        the grid alone: the slack has no say in it.

The textbook slack bus is the three roles on one bus: the angle reference, a PV bus, and the only
unit of the balancing. lightsim2grid solves that case exactly as before; it simply no longer
requires it:

- the angle reference can be any bus, a load bus or an empty one included: moving it rotates
  every angle by the same amount and changes nothing else;
- the angle reference can be a PQ bus: the reactive balance is closed by the PV buses, whichever
  they are;
- a unit taking a share of the balancing says nothing about voltage: a load that joins it stays
  a PQ load.

Vocabulary
----------

.. list-table::
    :header-rows: 1
    :widths: 32 68

    * - name
      - meaning
    * - ``angle_ref_bus``
      - the bus whose angle is fixed (:func:`~lightsim2grid.network.LSGrid.get_angle_ref_bus`)
    * - ``can_join_slack``
      - whether a unit may take a share of the balancing
        (:attr:`~lightsim2grid.elements.GenInfo.can_join_slack`). A property of the problem:
        only the caller writes it (a loader, or ``set_gen_can_join_slack`` and its siblings).
        Nothing a solve does changes it.
    * - ``slack_weight``
      - the raw weight of that share: finite and ``>= 0``. The grid normalises the weights, so
        only their ratios matter. Kept when ``can_join_slack`` is switched off.
    * - ``slack_status``
      - whether a unit is **held** at a bound of its active range (``AT_LOWER_BOUND`` /
        ``AT_UPPER_BOUND``): a held unit takes no share until it is released.
    * - ``is_slack``
      - read-only: the unit takes a share right now -- it can join, has a positive weight and
        is not held.
    * - ``active_power_balancing``
      - what the units that joined absorbed in total in the last solve (MW, generator
        convention): the losses and the set-point imbalance alike
        (:func:`~lightsim2grid.network.LSGrid.get_active_power_balancing`).
    * - ``active_power_mismatch``
      - the part of it no unit could take, left on the angle reference
        (:func:`~lightsim2grid.network.LSGrid.get_active_power_mismatch`).
    * - ``max_active_power_mismatch_mw``
      - how large that part may be before the solve reports it
        (:func:`~lightsim2grid.network.LSGrid.set_max_active_power_mismatch_mw`).
    * - ``prebalance_active_power``
      - sharing, within the units' active limits, an imbalance known before the solve (the power
        an islanding or a contingency takes out), by moving their set-points
        (:func:`~lightsim2grid.network.LSGrid.prebalance_active_power`).

Generators, storage units, loads and static generators can join the balancing. Each unit's
share shows up in its result: ``res_p_mw`` is ``target_p_mw`` plus its share (minus it for a
load, in the load convention).

Setting it up
-------------

The grid loaders set both roles from the source file (see the table below). To change them:

.. code-block:: python

    from lightsim2grid.network import init_from_pandapower
    import numpy as np
    import pandapower.networks as pn

    grid = init_from_pandapower(pn.case14())
    V0 = np.full(grid.total_bus(), 1.04 + 0j)

    # start from no unit joining: the loader let case14's external grid join, which the
    # pandapower loader turns into its last generator
    for gen_id in range(len(grid.get_generators())):
        grid.set_gen_can_join_slack(gen_id, False)

    # generators 0 and 2 share the balancing, 2 taking twice the share of 0
    grid.set_gen_can_join_slack(0, True)
    grid.set_gen_slack_weight(0, 1.)
    grid.set_gen_can_join_slack(2, True)
    grid.set_gen_slack_weight(2, 2.)

    # a unit leaves the balancing; its weight is kept for when it comes back
    grid.set_gen_can_join_slack(2, False)

    # the angles measured from bus 3 (any bus of the grid)
    grid.set_angle_ref_bus(3)

    V = grid.ac_pf(V0, 10, 1e-8)
    print(grid.get_active_power_balancing(), grid.get_active_power_mismatch())
    print([gen.res_p_mw - gen.target_p_mw for gen in grid.get_generators()])  # the shares

The same three setters exist for each family that can join: ``set_storage_*``, ``set_load_*``
and ``set_sgen_*`` (``..._can_join_slack``, ``..._slack_weight``, ``..._slack_status``).
:func:`~lightsim2grid.network.LSGrid.update_slack_weights` gives the generators of a mask
weights proportional to their set-points in one call.

A unit that can join with a weight of 0 takes no share, but keeps its place: in a batch, a row
may give it a weight of its own without changing the structure of the problem (see
:ref:`sweep_slack_weights`).

What the loaders set
++++++++++++++++++++

.. list-table::
   :header-rows: 1
   :widths: 15 50 35

   * - source
     - units that can join
     - angle reference
   * - pandapower
     - the ``gen`` with ``slack=True``, else the ``ext_grid`` units (every ``gen`` with a
       positive ``slack_weight`` too, with ``slack_weight_can_participate=True``)
     - the bus of the first ``ext_grid``, else the one of the first slack generator
   * - MATPOWER
     - the generators of the reference bus
     - the reference bus
   * - PowerModels
     - the generators of the reference bus
     - the reference bus
   * - pypowsybl / iidm
     - OpenLoadFlow's participants of its distributed slack, with its weights
       (``max_p / droop``), or the units of ``gen_slack_id`` / ``slack_bus_id``
     - OpenLoadFlow's slack bus (the network's ``slackTerminal`` extension, else the rule
       below)

The angle reference
-------------------

- **Kept** while its bus is connected and in the main component. Nothing else moves it: not a
  unit joining or leaving the balancing, not a weight, not a set-point.
- **Re-chosen** when its bus leaves the grid (a topological change empties or disconnects it,
  :func:`~lightsim2grid.network.LSGrid.consider_only_main_component` cuts it off). The rule,
  deterministic (:func:`~lightsim2grid.network.LSGrid.choose_angle_ref_bus`): among the buses of
  the main component, the highest nominal voltage; then the most meshed one (OpenLoadFlow's
  ``MostMeshedSlackBusSelector``); then the largest total ``max_p`` of the generators on it;
  then the lowest bus id.
- **Set by the user** at will with :func:`~lightsim2grid.network.LSGrid.set_angle_ref_bus`, to
  any bus. :func:`~lightsim2grid.network.LSGrid.get_angle_ref_bus_by_user` tells the user's
  choice from the rule's; a loader's choice is the rule's
  (:func:`~lightsim2grid.network.LSGrid.adopt_angle_ref_bus`). A user's choice whose bus leaves
  the grid is replaced by the rule's, and forgotten.
- **Set on an element** or a busbar section with
  :func:`~lightsim2grid.network.LSGrid.set_angle_ref_element`: the reference follows it from bus to
  bus. While it has no bus the rule's choice stands in, and the user's is back with it. It is the only
  way in a substation that follows its switches (see :doc:`detailed_topology`).
- **Saved** with the grid: by ``copy``, a pickle and the binary format, the bus and whose choice
  it is.
- **Fixed for a batch.** A contingency analysis or a scenario sweep picks one angle reference
  for all its rows, the user's if there is one; see :ref:`sa_reference_slack`. Its angles can
  then differ from a one-off ``ac_pf`` by a rotation, which is not an error.

When nothing can take the balancing
-----------------------------------

If no connected unit of the grid can take a share (none can join, they all have a weight of 0,
or they are all held at a bound), the balancing is left on the angle reference, with no unit to
publish it. It is reported as :func:`~lightsim2grid.network.LSGrid.get_active_power_mismatch`:
power the grid model cannot account for.

- If its magnitude is within
  :func:`~lightsim2grid.network.LSGrid.get_max_active_power_mismatch_mw` (``0`` by default), the
  solve is a success.
- Otherwise the solve **converged** -- the voltages are a valid solution of the network
  equations -- but the balance of the grid's elements is not met. The error is
  ``ErrorType.ActivePowerUnbalanced``, not a divergence; a batch row reports a physical
  violation of the same name. Raise the threshold if a mismatch of that size is acceptable to
  you (of the order of the solver's tolerance, say).

What each algorithm does with it
--------------------------------

.. list-table::
    :header-rows: 1
    :widths: 30 70

    * - algorithm
      - the balancing
    * - ``NR_*`` (the default)
      - shared by weight between every unit that takes a share, wherever it is. The angle
        reference needs no unit.
    * - ``NRSing_*``
      - all of it on the angle reference: only the units of that bus share it, by weight;
        with none there, it is the mismatch above. With the opt-in
        :func:`~lightsim2grid.network.LSGrid.set_fixed_phasor_slack`, every bus of a unit that
        can join is a fixed phasor instead (several pandapower ``ext_grid``, infinite buses):
        each closes the balance with its own free active power.
    * - fast-decoupled (``FDPF_XB_*``, ``FDPF_BX_*``), DC
      - shared by weight, as ``NR_*``.
    * - Gauss-Seidel
      - all of it on the angle reference, as ``NRSing_*``.
    * - ``NROuter_*``
      - OpenLoadFlow's way: a ``DistributedSlack`` outer loop moves the set-points of the units
        that take a share, within their active limits, until the angle reference is left with
        less than the loop's tolerance (see :ref:`outer_loops`).
    * - ``NROuterDist_*``
      - shared in the Newton, as ``NR_*``; the outer loop only stops, at their limit, the units
        that sharing pushes past it.

:class:`~lightsim2grid.lightSimBackend.LightSimBackend` uses ``NR_*`` whatever the number of
units in the balancing.

Active limits and held units
----------------------------

The Newton itself does not look at the units' active limits (``min_p_mw`` / ``max_p_mw``): a
unit takes its share whatever its range. Three things do:

- :func:`~lightsim2grid.network.LSGrid.prebalance_active_power`, and the batch option of the
  same name, share a known imbalance by moving set-points, within the limits and never across
  0 MW. A unit it saturates is held at that bound;
- the ``DistributedSlack`` outer loop (``NROuter_*``, ``NROuterDist_*``);
- :func:`~lightsim2grid.network.LSGrid.cap_slack_at_active_limits`, which holds, at its limit, a
  unit the last solve pushed past it, and solves again.

A held unit takes no share in the Newton, but the pre-pass still moves it, away from its bound
only. It is released when its set-point is moved strictly inside its range (``change_p_gen``, a
reconnection), or by ``set_gen_slack_status`` and its siblings. ``init_from_pypowsybl`` holds the
units OpenLoadFlow left at a limit when its ``slack_held_at_limit`` argument lists them (see
:ref:`outer_loops`).

In a batch
----------

The batch algorithms keep the structure of the problem fixed for every row, and the slack
follows that rule:

- the angle reference is chosen once (:ref:`sa_reference_slack`);
- a row disconnecting a unit takes its share away (a weight of 0 in that row); a row may give a
  unit that can join a weight of its own (:ref:`sweep_slack_weights`), and a row moving such a
  unit to another bus is solved with its share where it lands;
- ``prebalance_active_power`` shares the power a row takes out before solving it, as
  :func:`~lightsim2grid.network.LSGrid.consider_only_main_component` does for a single grid
  (:ref:`main_component`).

For a solver plugin
-------------------

An algorithm receives the slack as ``slack_ids`` and ``slack_weights``: ``slack_ids(0)`` is the
angle reference, with a weight that may be 0, and the other entries are the buses of the units
that can join. See :ref:`solver_plugin`.
