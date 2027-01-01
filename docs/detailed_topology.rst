.. _detailed-topology:

Detailed topology: the switches inside a substation
=====================================================

A lightsim2grid substation is, by itself, a set of ``n_busbar_per_sub`` buses that elements can
be moved between (see :ref:`bus-labelling`): it says nothing about *how* an element gets from one
bus to another. Real substations do that with switches -- breakers, disconnectors, couplers --
and pypowsybl describes them in its **node-breaker view**: a voltage level is a set of
*connectivity nodes*, some carrying a *busbar section*, some the terminal of an element, joined
by *switches* (and by *internal connections*, links that are always closed).

Since version 1.0.1 an ``LSGrid`` can carry that description -- its **detailed topology** --
and, more importantly, act on it: operating a switch moves the elements the way the switches
say, exactly the way pypowsybl would.

.. contents::
    :local:
    :depth: 1

Reading the switches
----------------------

Only the pypowsybl loader can read them (the pandapower, MATPOWER and PowerModels formats have no
switches). It is off by default:

.. code-block:: python

    import pypowsybl.network as pn
    from lightsim2grid.network import init_from_pypowsybl

    net = pn.create_four_substations_node_breaker_network()
    grid = init_from_pypowsybl(net, detailed_topology=True)

    grid.has_detailed_topology()      # True
    len(grid.get_switches())          # 59, one per pypowsybl switch
    len(grid.get_busbar_sections())   # 6

``detailed_topology`` is ``True``, ``False`` (the default) or ``"auto"`` (on iff the grid has a
node-breaker voltage level, where ``True`` raises if it has none). With ``False`` the grid is
exactly what it was before this feature existed, down to the bus numbering.

A **node-breaker** voltage level is read as is: its nodes, busbar sections, switches and
internal connections. A **bus-breaker** voltage level (the IEEE test cases, most files exported
from bus-branch tools) has no such description: it is loaded without nodes nor switches, and the
switches it may have between its buses are ignored. Both can be in the same grid.

The loader also checks itself: once the switches are declared, it projects them onto the
elements (see below) and requires that **nothing moves** -- the model's reading of the switches
must put every element exactly where pypowsybl's bus view had put it. A grid where the two
disagree is refused with the list of elements concerned.

.. note::
    Not compatible (yet) with ``buses_for_sub=True``, ``fuse_zero_impedance_branches`` or
    ``convert_dangling_lines``; see the changelog's ``[TODO]`` list for what else is deferred.

What the switches decide
--------------------------

Given the switch positions, each substation's nodes fall into connected components (joined by
closed switches and internal connections). A component is an **electrical bus** by pypowsybl's
own rule (powsybl-core's ``Networks.isBusValid``, checked row by row against
``Network.get_buses()``):

.. code-block:: text

    bus  <=>  (busbar sections >= 1 and feeders >= 1)  or  (branch ends >= 1 and feeders >= 2)

where every element terminal is a *feeder* and a *branch end* is the end of a line, of a
transformer, or an HVDC converter station. So:

======================================================  =========
component                                               a bus?
======================================================  =========
a busbar section alone                                  no
a busbar section + one load, or + one line end          yes
two line ends (no busbar section)                       yes
a line end + a load; a transformer end + a shunt        yes
a single line end (its breaker open)                    no
a load + a generator; two loads; an SVC + a load        no
an HVDC converter station + a load                      yes
======================================================  =========

Every element on a component that is a bus is connected to it; every element on a component
that is not is **disconnected** (a lone line end behind an open breaker, a load whose
disconnector is open, ...). Buses are numbered within the substation, 1-based like the local
bus id: the components holding a busbar section first, in busbar-section order, then the others
by the lowest node one of their terminals stands on. The numbering is a function of the switch
positions only, so the same positions always give the same buses.

.. note::
    Because of this numbering, the local bus ids of a voltage level loaded with
    ``detailed_topology=True`` follow the busbar sections rather than the sorted bus names,
    and ``n_busbar_per_sub`` is inferred as the **most buses any switch configuration can make**
    in a voltage level (busbar sections plus branch ends, capped by the feeders), so that no
    switch configuration is ever refused. That can be well above the number of buses in
    service today, and ``total_bus()`` (hence ``get_V()``, ``get_bus_status()``, ...) grows
    accordingly. An explicit ``n_busbar_per_sub`` below that is refused.

Operating a switch
--------------------

.. code-block:: python

    coupler = [sw for sw in grid.get_switches() if sw.name == "S1VL2_COUPLER"][0]
    grid.set_switch_open(coupler.id, True)     # the two sections of S1VL2 are now two buses
    V = grid.ac_pf(V0, 10, 1e-8)

    # the bulk form, one entry per switch (grid-wide ids)
    has_changed = np.zeros(len(grid.get_switches()), dtype=bool)
    new_open = np.zeros(len(grid.get_switches()), dtype=bool)
    has_changed[coupler.id] = True
    new_open[coupler.id] = False               # close it again
    grid.update_switches(has_changed, new_open)

:func:`~lightsim2grid.network.LSGrid.set_switch_open` and
:func:`~lightsim2grid.network.LSGrid.update_switches` move the switches, then **project** the
substations whose switches moved: their components are labelled again and every terminal there
goes where its component says -- through the same mutators a topology-vector action uses
(:func:`~lightsim2grid.network.LSGrid.update_topo`), so the change flags the solvers read, the
per-bus element counts and the powerflow are exactly what that action would have produced. A
unit held at a bound of the active power balancing that a switch reconnects is released as that
action releases it (see :doc:`slack`). A terminal already where it should be costs nothing; a substation whose switches did not move is
not touched. An internal connection cannot be operated.

:func:`~lightsim2grid.network.LSGrid.project_switches` projects every substation at once.

:func:`~lightsim2grid.network.LSGrid.preview_switches` takes the same arrays as ``update_switches``
and tells which bus each terminal would get, without changing the grid.

A grid loaded with ``olf_rules`` leaves out a line or transformer with both ends on the same bus,
as OpenLoadFlow does. The projections apply that rule too
(:func:`~lightsim2grid.network.LSGrid.set_projection_discards_same_bus_branches`): opening the
coupler between the two ends of such a line connects it, closing it again disconnects it.

In the same way, a grid loaded with ``only_main_component=True`` (the default) stays reduced to its
main component (:func:`~lightsim2grid.network.LSGrid.set_projection_keeps_main_component`): a part of
the grid that a switch isolates is disconnected, and is back when that switch is closed again. In
both cases the grid is, after any switch change, the one a fresh load of the same switches gives, but
for the angle reference: the grid keeps its own as long as it can, where a fresh load may choose
another bus, and when two components are the largest it keeps the one of that reference.

A voltage regulator follows what it regulates: an element or a busbar section, never a bus (see
:ref:`regulated-element`). When a switch moves that element to another bus, the regulation goes with it;
when a switch cuts it off, the regulation is suspended until it is back.

The rules of ``olf_rules`` that choose *who* regulates are applied at load only, and that is another
difference with a fresh load: a unit they discarded (a target that disagrees with another unit of its
bus) stays so whatever the switches do, until the grid is loaded again.

The generators and storage units that are out of service at load, or outside the main component, take
their share of the active power balancing once a switch connects them (see :doc:`slack`), with the
weight OpenLoadFlow's rule gives them. This is for the default distributed slack: ``gen_slack_id`` and
``slack_bus_id`` name who takes part once and for all.

What a switch displaces is put back with it. The angle droop of an HVDC line (AC emulation) is off while
one of its stations is, and the angle reference moves to another bus while its own is out of the grid:
both are restored when the switch is closed, unless they were set explicitly in the meantime.

A switch may also give the id of a bus to another one. To choose the angle reference in a substation that
follows its switches, name an element or a busbar section
(:func:`~lightsim2grid.network.LSGrid.set_angle_ref_element`), which the reference then follows:
:func:`~lightsim2grid.network.LSGrid.set_angle_ref_bus` is refused there.

.. warning::
    Two-sided elements keep the rule they already have: by default a line or transformer whose
    one end loses its bus goes off on **both** ends, as with a topology-vector action
    (``synch_status_both_side``). pypowsybl keeps the other end connected (a *half-open*
    branch): load the grid with ``keep_half_open_lines=True`` to get that behaviour, in
    which case the open end is Kron-reduced out and the projection follows pypowsybl end
    by end. HVDC lines are never synched.

.. _detailed-topology-bus-actions:

Acting on the buses
---------------------

The direct mutators (``deactivate_load``, ``change_bus_gen``, ``update_topo``, ...) and the topology
actions stay usable on a grid with a detailed topology. Each substation knows which of the two is in
charge (:func:`~lightsim2grid.network.LSGrid.get_substation_topology_kind`):

- ``NODE_BREAKER``: its switches. Every voltage level loaded with its switches starts so.
- ``BUS_BREAKER``: its elements, each on its own bus. A voltage level without switches is always so.

**Disconnecting** an element of a ``NODE_BREAKER`` substation opens its own breakers: the ones that
isolate it and nothing else (:func:`~lightsim2grid.network.LSGrid.get_own_breakers`).
**Reconnecting** it closes them. The substation is then projected like after any switch change, so
the element may come back on another bus, or stay out if a disconnector is open. A line or a
transformer is disconnected by the breakers of its two ends; when only one end is
(``deactivate_powerline_side1``, ...) the breakers of the other are left alone.

.. code-block:: python

    from lightsim2grid.elements import TerminalKind, TopologyKind

    load = grid.get_loads()[0]
    grid.get_own_breakers(TerminalKind.LOAD, load.id)   # the breakers the next line opens
    grid.deactivate_load(load.id)
    grid.get_substation_topology_kind(load.sub_id)      # TopologyKind.NODE_BREAKER
    grid.reactivate_load(load.id)                       # closes them

**Any other bus action** turns the substations it touches ``BUS_BREAKER``: one that names a bus the
switches do not give, and the disconnection of an element without a breaker of its own (for a line or
a transformer: at one of its two ends, and both substations are concerned). The other elements of the
substation keep their bus. Its switches keep their positions but are ignored, and no projection moves
its elements any more. An action that asks for what the switches already give changes nothing, nor
does ``-1`` in ``update_topo`` for an element that is disconnected already, nor a change of an
injection.

A ``BUS_BREAKER`` substation goes back to ``NODE_BREAKER``:

- with a switch action that sets **all** of its switches (the internal connections aside). Any other
  switch action there is refused, as its switches do not say where its elements are;
- or with ``grid.set_substation_topology_kind(sub_id, TopologyKind.NODE_BREAKER)``: its switches as
  they are, the bus actions made there being dropped.

To go back with the buses it has, let :ref:`the grid find the switches <detailed-topology-buses-to-switches>`:
``grid.update_switches(*grid.switches_from_buses(sub_ids=[sub_id]))``.

.. note::
    Disconnecting an element by its breakers can change more than this element: the buses of the
    substation may be numbered again (a busbar section losing its last feeder is not a bus any more),
    and what is left alone with it on a bus without busbar section is disconnected too. Look elements
    up by id rather than remembering their bus. A row of a :ref:`batch <sa_switches>` disconnects the
    same elements, on the bus numbers of the base grid.

.. _detailed-topology-buses-to-switches:

From buses to switches
------------------------

:func:`~lightsim2grid.network.LSGrid.switches_from_buses` answers the opposite question of
:func:`~lightsim2grid.network.LSGrid.preview_switches`: which switches to operate to have some elements on
some buses. The grid is not changed, and the result is what ``update_switches`` takes.

.. code-block:: python

    from lightsim2grid.elements import TerminalKind, TerminalTarget

    # this load on bus 2, this line end off, the other elements staying together as they are
    targets = [TerminalTarget(TerminalKind.LOAD, 3, 2), TerminalTarget(TerminalKind.LINE_SIDE_1, 0, -1)]
    has_changed, new_open = grid.switches_from_buses(targets)
    grid.update_switches(has_changed, new_open)

- **A bus is a group of elements.** The numbers only say which elements go together: once the switches
  have moved, they number the buses by the rule above, so the bus asked as ``2`` may be ``1``.
- Every switch may move, but for the internal connections. Give ``operable`` (one ``bool`` per switch) to
  keep some in place.
- Few switches move, not provably the fewest: this is a hard problem in general, and the search is a
  heuristic. Its answer is always checked before it is returned. When there is none a ``RuntimeError``
  is raised, with the reason if the request is impossible (an element that nothing separates from another,
  that reaches no busbar section, ...).
- Only the final positions are given, not the order in which to operate the switches.

What a contingency takes down
------------------------------

The equipment that stands between the same breakers goes down together.
:class:`~lightsim2grid.network.ContingencyPropagator` reads it off the switches of the grid, in their current
positions: see :ref:`propagating contingencies from an LSGrid <propagate-from-lsgrid>`.

Reading the result
--------------------

Each :class:`~lightsim2grid.elements.SubstationInfo` says whether its switches are in charge
(``topology_kind``). Every ``*Info`` object carries the node its terminal stands on (``node_id``, ``node1_id`` /
``node2_id``; ``-1`` on a grid without detailed topology), and
:func:`~lightsim2grid.network.LSGrid.get_node_bus` gives the bus of every node (global ids, see
:ref:`bus-labelling`; ``-1`` for a node in no bus, or in a ``BUS_BREAKER`` substation). Each
:class:`~lightsim2grid.elements.BusbarSectionInfo` says whether its section is part of a bus
(``connected``, ``bus_id``) and, after a powerflow, that bus' voltage (``res_v_kv``,
``res_theta_deg``). :func:`~lightsim2grid.network.LSGrid.get_substation_topology` exposes one
voltage level's nodes and switches by local id, for debugging.

The detailed topology is part of the grid's state: it survives ``copy()``, pickling and the
:ref:`binary format <binary-serialization>`, and a restored grid operates its
switches exactly like the original. A :class:`~lightsim2grid.network.GridDelta` between two states of the
grid holds the switches that move (see :ref:`grid_delta`), and ``compare_network_input`` compares them.

Building one by hand
----------------------

A grid built from scratch declares its switches with
:func:`~lightsim2grid.network.LSGrid.init_detailed_topology` (flat arrays: nodes per substation,
busbar sections and switches with their substation and local nodes, sorted by substation), then
tells each container which node its elements stand on (``set_load_to_node_id``,
``set_line_to_node1_id``, ... after the ``set_*_to_subid`` setters: a node is local to a
substation), then calls :func:`~lightsim2grid.network.LSGrid.project_switches`. See
``lightsim2grid/tests/test_detailed_topology.py`` for a complete example.

The grid2op side
------------------

:class:`~lightsim2grid.lightSimBackend.LightSimBackend` passes ``detailed_topology`` through its
``loader_kwargs`` (pypowsybl loader only), so the backend's grid carries the switches, and
requires that the buses in service fit grid2op's ``n_busbar``. Nothing in the backend acts on
them yet: switch actions, and grid2op's own ``DetailedTopoDescription``, are a later step (see
the changelog's ``[TODO]`` list).
