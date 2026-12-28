.. currentmodule:: lightsim2grid.network

.. _grid_delta:

GridDelta: the difference between two grids
============================================

Goal
----

Two grids with the same elements and the same physical parameters differ by their set-points,
their topology and a few grid-level settings. A :class:`GridDelta` holds that difference, so that
applying it to the first grid gives the second, field for field:

.. code-block:: python

    from lightsim2grid.network import GridDelta

    delta = GridDelta.from_grids(g1, g2)
    delta.apply(g1)                      # g1 now equals g2

    g = delta.apply(g1, copy=True)       # g1 untouched, g a modified copy
    g = delta.apply(g1, copy=True, load_p=False, topology=False)   # only part of it

It is a way to keep many snapshots of one grid as one grid plus small deltas, or to describe a
remedial action or a scenario as data that can be saved, compared and replayed.

What a delta holds
------------------

A grid is split in two:

- its **structure**: the elements, their ids and names, the substation each end belongs to, its
  position in the grid2op topology vector, with a detailed topology the switches and the nodes of
  each substation (not the positions of the switches), and the physical parameters (impedances, a
  transformer's neutral values and tap tables, a shunt's section table, an HVDC line's losses,
  a converter station's type, a generator's capability curve, the nominal voltages, ``sn_mva``).
  :func:`GridDelta.from_grids` requires it to be the same in both grids, up to its ``tol``
  argument, and names exactly;
- everything else it is given, its **set-points**: the status and the busbar of every element
  (of each end for a branch, including the busbar a disconnected element keeps), the active,
  reactive and voltage set-points, the limits (reactive, active, current, bus voltage), the
  control modes and the regulated elements, the tap positions and what they regulate, the slack
  and its weights, the angle reference and whether the user chose it. A delta holds the ones
  that differ, compared **exactly**: two NaN are equal, a NaN and a number are not.

The two lists are those of :mod:`lightsim2grid.network.compare_lsgrid`, ``ATTR_*_STRUCTURE``
and ``ATTR_*_SETPOINTS``, and ``compare_network_input(g1, g2, what="setpoints")`` reports what a
delta between ``g1`` and ``g2`` holds. A delta never holds a result of a powerflow (``res_p_mw``
and the like), nor the solver settings (the algorithm, the outer loops, the initial voltage,
:func:`LSGrid.set_setpoint_change_tol`...): applying it leaves those of the target grid.

A disconnected element's set-points are part of it: after ``delta.apply(g1)``, reconnecting an
element gives the same grid as reconnecting it in ``g2``.

A grid loaded with its switches (see :doc:`detailed_topology`) has more to hold: see
`Grids with a detailed topology`_.

Every element needs a substation id, the busbar of an element being stored as "busbar ``k`` of
its substation". Every converter sets them; :func:`GridDelta.from_grids` refuses a grid that has
an element without one.

Applying it
-----------

:func:`GridDelta.apply` writes through the grid's own setters, so a solver that was warm before
stays warm where it can, and is told what changed as for any other change. The grid's set-point
tolerance (:func:`LSGrid.set_setpoint_change_tol`) is ``0`` while it applies, so even a change
the setters would otherwise ignore is written.

It checks, before writing anything:

- that the grid has the element counts, substations and busbars per substation of the grids the
  delta was made from, and that every element and bus the delta names exists;
- that the grid's line-status flags (:func:`LSGrid.set_ignore_status_global`,
  :func:`LSGrid.set_synch_status_both_side`) are those of the first grid, the two grids having
  the same. A delta between grids with different flags is refused: what it should do is not
  decided yet;
- that the grid has a detailed topology if, and only if, they had one, its switches being
  projected as theirs;
- with ``names_robust=True``, that every element it writes has the name it had when the delta
  was made (which needs a delta made with ``store_names=True``).

Anything else is trusted: the delta stores no structure, which would cost much of its size and
of its load and apply time. Applied to a grid with another structure than the one it was made
for, it gives a grid that is neither.

The fields the delta holds take its values, the others keep the grid's own: a field one setter
changes as a side effect of another (opening a converter station disables the angle droop of
its line, moving a branch end can change its global status) is written back.

Part of a delta
---------------

:func:`GridDelta.filtered`, and the keyword arguments of :func:`GridDelta.apply`, switch some
fields off:

.. code-block:: python

    delta.apply(g, load_p=False)                 # one field
    delta.apply(g, gen=False)                    # every field of the generators
    delta.apply(g, injections=False)             # a group
    delta.apply(g, load=False, load_q=True)      # the most specific switch wins

A switch is a field (:func:`GridDelta.all_fields`: ``load_p``, ``gen_v``, ``line_status``,
``trafo_ratio``, ...), an element kind (``load``, ``gen``, ``sgen``, ``storage``, ``shunt``,
``svc``, ``line``, ``trafo``, ``dcline``, ``bus``, ``grid``, and ``substation``, ``switch``,
``busbar_section`` for the detailed topology) or a group: ``topology`` (the busbar
of the elements' own ends, and the detailed topology), ``status``, ``injections``, ``slack``, ``limits``
(:func:`GridDelta.switch_fields` lists what each stands for).

The status and the busbar of an element go together. With the status switched on and the busbar
off, an element whose status changes still gets its busbar, a reconnection needing one. With the
status off and the busbar on, an element stays connected or disconnected as it was, and gets the
busbar, except "no bus": what a converter gives an element disconnected in its source grid, which
an element that stays connected cannot take (it keeps its own).

The slack fields of a unit are ``gen_is_slack``, ``gen_can_join_slack``, ``gen_slack_weight`` and
``gen_slack_status``, the same for the storage units, and for the loads and the static generators
without ``is_slack``; the grid's are ``grid_angle_ref_bus`` and ``grid_angle_ref_bus_by_user``,
the bus every angle is measured from and whether the user chose it (:meth:`LSGrid.set_angle_ref_bus`)
or the rule did, and ``grid_angle_ref_element``, the element the user chose instead of a bus
(:meth:`LSGrid.set_angle_ref_element`), written together. A unit's weight follows its membership (``is_slack``, ``can_join_slack``):
where the delta changes whether a unit is a member of the slack, the weight is kept if one of those
two is, dropped if neither is, whatever its own switch says, so that no unit ends a member without
its weight. A weight that changes alone, and ``slack_status``, obey their own switch. An SVC's
standby thresholds and set-points (``svc_standby_low_vm``, ...) follow its ``svc_standby`` flag the
same way: they are stored NaN where it is not standby.

Part of a delta, by element
---------------------------

:func:`GridDelta.select` keeps the entries whose field is one of ``fields`` (switch names, as
above) and whose element is one of ``elements`` or has an end at one of ``substations``;
:func:`GridDelta.drop` keeps the others. This is what a counterfactual study of topological
actions needs: some changes of a grid applied to another, or all of them but some.

.. code-block:: python

    back = GridDelta.from_grids(g_th, g_t)
    # the injections of g_t on the grid of t+h ...
    g = back.select(["load_p", "load_q", "gen_p", "storage_p"]).apply(g_th, copy=True)
    # ... and the topology of g_t at one substation, or for one line
    back.select(["topology", "status"], substations=[sub], grid=g).apply(g)
    back.select(["topology", "status"], elements={"line": [line_id]}).apply(g)

    # every change from g_t to g_th, but those at one substation
    fwd = GridDelta.from_grids(g_t, g_th)
    g = fwd.drop(["topology", "status"], substations=[sub], grid=g_t).apply(g_t, copy=True)

A branch is matched end by end: the fields of its side 1 (``status1``, ``bus1``, ``limit1``,
``v1``, ``station1_*``) at the substation of that side, those of side 2 at side 2, its other
fields (its global status, its taps...) when either end is. ``elements`` takes a branch whole.
The grid-level fields match only when neither ``elements`` nor ``substations`` is given.

``grid`` is the grid the result will be applied to: a delta holds no substation ids.

A line opened or closed as a whole
++++++++++++++++++++++++++++++++++

Take a line between substations ``s1`` and ``s2``, closed in a grid ``grid_a`` and open at both
ends in a grid ``grid_b``. Selecting by substation matches one end of it at ``s1``, and the
other end at ``s2`` does not match. Such a line is not split in two, which would leave it open
at one end and closed at the other, a state found in neither grid. ``cut_branches`` says what
happens to it instead:

- ``"delta"`` (the default): it is switched as in the delta, both ends, on the busbars the delta
  gives them;
- ``"grid"``: it stays as it is in the grid the result is applied to;
- ``"split"``: each end is taken on its own (see below).

.. code-block:: python

    a_to_b = GridDelta.from_grids(grid_a, grid_b)  # opens the line
    b_to_a = GridDelta.from_grids(grid_b, grid_a)  # closes it, on the busbars of grid_a
    topo = ["topology", "status"]

    # every change but those at s1
    a_to_b.drop(topo, substations=[s1], grid=grid_a)                        # the line opened
    a_to_b.drop(topo, substations=[s1], grid=grid_a, cut_branches="grid")   # the line left closed

    # the changes at s1 only
    b_to_a.select(topo, substations=[s1], grid=grid_b)                      # the line closed
    b_to_a.select(topo, substations=[s1], grid=grid_b, cut_branches="grid") # the line left open

The choice is the same for ``select`` and ``drop``, not the complement: with ``"delta"`` both
the part and its complement switch the line, so applying one after the other still gives the
whole delta. With ``"grid"`` in both, neither does, and the line is only switched by selecting
it as an element (``elements={"line": [line_id]}``): the changes at a substation then hold no
line opened or closed as a whole. To count the line with the changes at ``s1``, take ``"grid"``
where ``s1`` is left out and ``"delta"`` where it is kept. "Every change but those at ``s1``" and
"the changes at ``s1``, undone" then give the same grid, the line closed in both:

.. code-block:: python

    g1 = a_to_b.drop(topo, substations=[s1], grid=grid_a, cut_branches="grid").apply(grid_a, copy=True)
    g2 = b_to_a.select(topo, substations=[s1], grid=grid_b, cut_branches="delta").apply(grid_b, copy=True)

This applies to a branch (line, transformer, HVDC line) whose two ends both change status, when
``fields`` cover its three statuses (``"status"``, the kind name, or every field). A branch with
one end changing status is taken end by end, as is everything else: the change sits at one
substation.

With ``cut_branches="split"``, or when a field names one end alone (``"line_status1"``), a branch
that keeps the status of one end and not of the other ends with the statuses the grid's own
setters give under its line-status flags (:func:`LSGrid.set_synch_status_both_side`), worked
out on a copy of ``grid``. With ``synch_status_both_side`` off, the line above is then closed at
``s1``, open at ``s2``, and in the grid (a branch is, while one of its ends is closed): the two
constructions above give the same grid.

The changes of one delta that another does not make
---------------------------------------------------

With several deltas made from the same reference grid, :func:`GridDelta.without` gives the
changes of one that the other does not make as well: ``d_b.without(d_a)`` holds the entries of
``d_b``, but those ``d_a`` holds with the same value. Neither delta is applied first, and neither
has to come before the other in time.

.. code-block:: python

    d_a = GridDelta.from_grids(grid_ref, grid_a)   # changes substation i
    d_b = GridDelta.from_grids(grid_ref, grid_b)   # changes substations i and j, i as d_a does
    r = d_b.without(d_a)                           # substation j only
    g = r.apply(grid_ref, copy=True)               # grid_ref, with substation j as in grid_b
    g = r.select(["topology", "status"]).apply(d_a.apply(grid_ref, copy=True))  # on top of grid_a
    d_a.without(d_b)                               # empty: d_b makes every change d_a makes

What ``d_a`` changes and ``d_b`` does not is not part of the result: applied to ``grid_a``,
``d_b.without(d_a)`` gives ``grid_b`` wherever ``grid_b`` differs from the reference, and leaves the
rest as in ``grid_a``.

What is set together is taken together: when one field differs, the others are kept with it.

- the connection of an element's end, its status and its busbar. A load reconnected on busbar 2
  by ``d_a`` and on busbar 3 by ``d_b`` is reconnected on busbar 3 by ``d_b.without(d_a)``,
  whatever its state in the grid it is applied to;
- the fields one setter writes (a generator's reactive limits, a regulation with its target and
  regulated element...), and a slack participant's weight with the flag that makes it one.

The result is a delta from the same reference grid, as ``d_b`` is, and applies to it. Applied to
another grid, it relies on that grid for what it does not hold: a generator whose slack weight
``d_a`` changes, and that ``d_b`` takes out of the slack, gets that weight from
``d_a.without(d_b)`` without the flag (``d_a`` does not change it), which applies to the reference
grid but not to ``grid_b``, where ``apply`` refuses it. Its statuses and busbars alone
(``select(["topology", "status"])``) do not rely on anything else.

A line opened at both ends by ``d_b`` and at one end only by ``d_a`` differs at its other end
only. It is not split there: ``cut_branches`` says what happens to it, as for ``select`` (see
`A line opened or closed as a whole`_): ``"delta"`` (the default) opens it at both ends, as
``d_b`` does; ``"grid"`` leaves it as it is in the grid the result is applied to; ``"split"``
opens the end that differs only, which needs that grid as ``grid``.

Grids with a detailed topology
------------------------------

In a grid with a :doc:`detailed topology <detailed_topology>`, the switches of a ``NODE_BREAKER``
substation say on which bus each of its elements is. The delta then holds the switches that move
and not what follows from them:

.. code-block:: python

    g2 = g1.copy()
    g2.deactivate_load(0)                     # opens the breaker of the load
    delta = GridDelta.from_grids(g1, g2)
    delta.fields()                            # ['switch_open']
    delta.apply(g1)                           # the breaker opened, the load is disconnected
    g1.set_switch_open(breaker, False)        # and connected again, as in g2

It has three more kinds of fields: ``substation_topology_kind`` (whether each substation follows its
switches), ``switch_open``, and ``busbar_section_kept_bus`` (the bus of the busbar sections of a
``BUS_BREAKER`` substation). In a ``BUS_BREAKER`` substation the statuses and the busbars of the
elements are in the delta, as in a grid without switches.

:func:`GridDelta.apply` gives these substations to the grid and projects them once, all together, then
writes the rest. What the last projection left for the next one is part of the delta too: the ends it
put off and that a later one connects again (the ``status`` of an end is then ``2``, off until a
projection, where ``0`` is off), the droop of an HVDC line that lost a station (``dcline_droop_enabled``
is ``2``), ``substation_cut_off`` and ``grid_angle_ref_bus_displaced``. The grid applied to and ``g2``
then do the same at the next switch that moves.

An element can be elsewhere than where its switches lead without its substation being off them, when
the clean-up of the main component disconnected it for instance. :func:`GridDelta.from_grids` checks
what its delta gives, and adds these elements to it. As in ``g2``, the next projection of their
substation puts them back on their switches.

**The topology of a substation goes whole.** One switch says nothing without the others, so its kind, its
switches and its busbar sections are taken or left together, by substation:

.. code-block:: python

    delta.select(substations=[3], grid=g1)                  # what changes at substation 3
    delta.select(elements={"substation": [3]}, grid=g1)     # its topology only
    delta.select(["load_p"], elements={"load": [0]})        # no topology asked for: as usual
    delta.select(elements={"load": [0]}, grid=g1)           # refused if the switches of its
                                                            # substation move: take the substation

Taking the substation takes what its switches do to all its elements, whatever the ``status`` switch says.
:func:`GridDelta.without` keeps the whole topology of a substation as soon as one of its switches ends
differently. Both need ``grid`` then, which says in which substation a switch is.

:func:`GridDelta.from_grids` and :func:`GridDelta.apply` refuse a grid with a detailed topology and one
without, two grids whose switches differ by more than their positions, and two grids whose switches are
not projected the same way (:func:`LSGrid.set_projection_discards_same_bus_branches`,
:func:`LSGrid.set_projection_keeps_main_component`).

Its topology as a TopoAction
----------------------------

:func:`GridDelta.to_topo_action` gives the topology part of a delta, the statuses and busbars of
the loads, generators, storage units, lines and transformers, as a
:class:`lightsim2grid.lightEnv.TopoAction`: a row of
:func:`lightsim2grid.scenarioSweep.ScenarioSweepCPP.set_topo_actions`, or an action of a
:class:`lightsim2grid.lightEnv.LightEnv`. The set-points are not part of it.

.. code-block:: python

    actions = [GridDelta.from_grids(g_ref, g).to_topo_action(g_ref) for g in snapshots]
    sweep = ScenarioSweepCPP(g_ref)
    sweep.set_topo_actions(actions)

It takes the grid the delta is meant for: a delta holds only what differs, so the grid says
the busbar an element is reconnected on when the delta does not move it, and the status of an
element the delta only moves. A branch is written with both its ends, so that it ends on the
buses of the delta whatever its state before. What a ``TopoAction`` cannot express raises a
``ValueError`` naming the element: a static generator, shunt, SVC or HVDC line moved or switched,
one end of a branch opened alone, a busbar changed on an element that is disconnected in the end.

A ``TopoAction`` knows of buses, not of switches: with a detailed topology, the action puts the elements
where the switches of the delta lead.

Saving it
---------

A delta pickles, and :func:`GridDelta.save_binary` / :func:`GridDelta.load_binary` write and read
it in the binary format of the grids (see :doc:`binary_serialization`): the same header, format
version and checks, under its own type, so that a delta is never read as a grid nor a grid as a
delta. The suggested extension is ``.lsd``.

.. code-block:: python

    delta.save_binary("snapshot_0042.lsd")
    delta = GridDelta.load_binary("snapshot_0042.lsd")

Each section of the file carries the type of its values, and that of the encoding of its real
values (only 64-bit floats for now), so that a lossy encoding can come later without changing
the layout.

Not supported yet
-----------------

- a delta between grids with different line-status flags (``apply`` refuses it);
- generators whose capability curves differ: a curve is structure, ``from_grids`` refuses them;
- addressing the elements by name rather than by id (``names_robust`` only checks them);
- switching off some of a branch's statuses with :func:`GridDelta.filtered` may ask for a state
  its line-status flags forbid (with ``synch_status_both_side``, both ends closed and the
  branch off): ``apply`` then raises. :func:`GridDelta.select` resolves it with the grid.

Detailed usage
--------------

.. autoclass:: lightsim2grid.network.GridDelta
    :members:
    :special-members: __len__
    :no-index:
