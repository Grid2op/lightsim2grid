.. currentmodule:: lightsim2grid.network

.. _grid_delta:

GridDelta: the difference between two grids
============================================

Goal
----

Two grids with the same elements and the same structure differ by their set-points, their
topology, their branches' impedances and a few grid-level settings. A :class:`GridDelta` holds
that difference, so that applying it to the first grid gives the second, field for field:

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
  position in the grid2op topology vector, and the physical parameters a delta cannot change (a
  transformer's tap side, tap tables and shift-dependent impedance, a shunt's section table, an
  HVDC line's losses, a converter station's type, a generator's capability curve, the nominal
  voltages, ``sn_mva``). :func:`GridDelta.from_grids` requires it to be the same in both grids,
  up to its ``tol`` argument, and names exactly;
- everything else it is given, its **set-points**: the status and the busbar of every element
  (of each end for a branch, including the busbar a disconnected element keeps), the active,
  reactive and voltage set-points, the limits (reactive, active, current, bus voltage), the
  control modes and the regulated buses, the tap positions and what they regulate, the slack
  and its weights, the angle reference and whether the user chose it, and a branch's impedance
  and shunt admittances (see below). A delta holds the ones that differ, compared **exactly**:
  two NaN are equal, a NaN and a number are not.

The two lists are those of :mod:`lightsim2grid.network.compare_lsgrid`, ``ATTR_*_STRUCTURE``
and ``ATTR_*_SETPOINTS``, and ``compare_network_input(g1, g2, what="setpoints")`` reports what a
delta between ``g1`` and ``g2`` holds. A delta never holds a result of a powerflow (``res_p_mw``
and the like), nor the solver settings (the algorithm, the outer loops, the initial voltage,
:func:`LSGrid.set_setpoint_change_tol`...): applying it leaves those of the target grid.

A disconnected element's set-points are part of it: after ``delta.apply(g1)``, reconnecting an
element gives the same grid as reconnecting it in ``g2``.

A branch's impedance and shunt admittances
++++++++++++++++++++++++++++++++++++++++++

The series resistance and reactance and the shunt admittance of each end of a line or a
transformer, in pu, are fields: ``line_r``, ``line_x``, ``line_g1``, ``line_b1``, ``line_g2``,
``line_b2``, the same for ``trafo_*``, written together
(:meth:`LSGrid.update_one_powerline_parameters`,
:meth:`LSGrid.update_one_trafo_parameters_full`). So are a transformer's
``trafo_neutral_ratio`` (:meth:`LSGrid.change_trafo_neutral_ratio`). Two snapshots of a grid
whose rows differ in a branch's impedance, a line re-rated or a transformer's tap table moved to
another neutral, are then one grid and a delta.

A transformer's are its **neutral** values, the ones its tap changers (and its shift-dependent
impedance) apply to: a tap step scales them, it does not replace them. The delta holds and
writes those, not the values at the taps (``r_pu``, ``x_pu``, ``ratio`` of its info), so that a
delta moving a tap and changing an impedance gives both, and a transformer without a tap changer
has the same values either way. The ratio and the shift at the taps stay fields of their own
(``trafo_ratio``, ``trafo_shift``), as for a tap move: given alone (:func:`GridDelta.from_arrays`),
a new neutral ratio leaves the transformer the ratio it has, and its taps apply to the new one
from their next move; :func:`GridDelta.from_grids` holds both wherever both differ. A ratio given
apart from the taps (:meth:`LSGrid.change_ratio_trafo`) is kept likewise. The tap tables stay
structure.

They are written before the tap positions and the set-points, exactly, and the grid's setters
tell the solver its admittance matrix changed (its sparsity does not). The ``parameters`` switch
covers them all.

Every element needs a substation id, the busbar of an element being stored as "busbar ``k`` of
its substation". Every converter sets them; :func:`GridDelta.from_grids` refuses a grid that has
an element without one.

Made from arrays
----------------

A caller who holds the next state of a grid as arrays (a time series, a scenario) need not build
that state as a second grid: :func:`GridDelta.from_arrays` makes the delta from the values
themselves, per field, the elements and their values:

.. code-block:: python

    delta = GridDelta.from_arrays(grid, {
        "load_p": (load_ids, p_mw),               # numpy arrays, or anything numpy reads
        "gen_status": (gen_ids, connected),
        "trafo_ratio_tap": (trafo_ids, positions),
    })
    delta.apply(grid)

The fields are those of :func:`GridDelta.all_fields`. Every value is read as a float and must
fit its field exactly: a boolean is 0 or 1, an integer has no fractional part, a busbar field
(``load_bus``, ``line_bus1``, ...) takes the busbar of the element's end in its substation (from
1, -1 for none), a bus field (a regulated bus, ``grid_angle_ref_bus``) a bus id of the grid (-1
for none). The ids come in any order, each once per field. The delta is made for ``grid``: its
header is ``grid``'s, as ``from_grids(grid, grid)`` makes it.

A field a setter writes with others (a branch's ``status``, ``status1`` and ``status2``, a
generator's reactive limits...) given alone keeps the grid's values for the others, which can
make a combination the setters do not reach: :func:`GridDelta.apply` then refuses it, with the
grid as it was (see below). Give such fields together.

:func:`GridDelta.read_arrays` reads every field of every element of a grid in that form, so that
a state built as a grid of its own can be given to another grid with the same structure:
``GridDelta.from_arrays(g1, GridDelta.read_arrays(g2))`` turns ``g1`` into ``g2``. Whether two
grids share their structure is for :func:`GridDelta.parameters` to tell: per kind and element,
the physical parameters a delta cannot change (tap tables, capability curves, shunt sections...,
not a branch's impedance, which is a field), as ``{kind: (offsets, values)}``, those of element
``id`` being ``values[offsets[id]:offsets[id + 1]]``.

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
- with ``names_robust=True``, that every element it writes has the name it had when the delta
  was made (which needs a delta made with ``store_names=True``).
- that every value can be given to its element: a tap position its changer has, a number of
  sections its shunt has, a mode it knows;
- that no end is left connected without a busbar (a reconnection without one, or a busbar of
  ``-1`` on a connected end, which :func:`GridDelta.from_arrays` can be given).

When the setters still cannot give the elements the delta's values (fields that one setter
writes together, given apart), the elements it touched get their own values back and the delta
is refused: the grid holds what it held before.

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
``svc``, ``line``, ``trafo``, ``dcline``, ``bus``, ``grid``) or a group: ``topology`` (the busbar
of the elements' own ends), ``status``, ``injections``, ``slack``, ``limits``, ``parameters`` (a
branch's impedance and shunt admittances, a transformer's neutral ratio;
:func:`GridDelta.switch_fields` lists what each stands for).

The status and the busbar of an element go together. With the status switched on and the busbar
off, an element whose status changes still gets its busbar, a reconnection needing one. With the
status off and the busbar on, an element stays connected or disconnected as it was, and gets the
busbar, except "no bus": what a converter gives an element disconnected in its source grid, which
an element that stays connected cannot take (it keeps its own).

The slack fields of a unit are ``gen_is_slack``, ``gen_can_join_slack``, ``gen_slack_weight`` and
``gen_slack_status``, the same for the storage units, and for the loads and the static generators
without ``is_slack``; the grid's are ``grid_angle_ref_bus`` and ``grid_angle_ref_bus_by_user``,
the bus every angle is measured from and whether the user chose it (:meth:`LSGrid.set_angle_ref_bus`)
or the rule did, written together. A unit's weight follows its membership (``is_slack``, ``can_join_slack``):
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
fields (its global status, its taps, its impedance and shunt admittances, ``g1`` and ``b1``
included...) when either end is. ``elements`` takes a branch whole.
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
  regulated bus...), and a slack participant's weight with the flag that makes it one.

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
