LSGrid module
====================================

The main class of the lightsim2grid python package is the `LSGrid` class, that is a python class created
from the c++ `LSGrid` (thanks fo pybind11).

This class basically represents a powergrid (what elements it is made for, their electro technical properties etc.)

.. _network-init-formats:

Supported source formats
--------------------------

An `LSGrid` can be built from several source formats, each with a dedicated ``init_from_*`` function in
``lightsim2grid.network`` (none of them model every element the source format itself supports):

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Function
     - Source format
   * - :func:`~lightsim2grid.network.init_from_pandapower`
     - a `pandapower <http://www.pandapower.org/>`_ network (``pandapowerNet``)
   * - :func:`~lightsim2grid.network.init_from_pypowsybl`
     - a `pypowsybl <https://pypowsybl.readthedocs.io/>`_ network (iidm format)
   * - :func:`~lightsim2grid.network.init_from_matpower`
     - a `MATPOWER <https://matpower.org/>`_ case (``.m`` or ``.mat`` file, or an
       already-parsed dict)
   * - :func:`~lightsim2grid.network.init_from_powermodels`
     - a `PowerModels.jl <https://lanl-ansi.github.io/PowerModels.jl/stable/>`_ network
       data dictionary
   * - :func:`~lightsim2grid.network.init_from_pf_delta`
     - a row of the PFΔ dataset (either already parsed into a dict, or a path to its
       ``.json`` file) -- wraps a PowerModels network dict under a ``"network"`` key
       and delegates to ``init_from_powermodels``

See the "Detailed documentation" section below for the full signature and caveats of each.

Every loader leaves the grid on the fastest algorithms this build has: ``NR_KLU`` and
``DC_KLU`` when KLU was compiled in (it is optional), ``NR_SparseLU`` and ``DC_SparseLU``
otherwise. Both solve the same equations to the same answer, up to rounding.
``change_algorithm`` selects any other one; a batch class built from the grid
(``ScenarioSweepCPP``, ``ContingencyAnalysisCPP``, ...) starts from the grid's AC algorithm.

Whichever loader built it, the resulting ``LSGrid`` also knows **which substation / voltage
level each of its elements belongs to** (``sub_id`` of an ``*Info`` object, set by the loader
through ``set_gen_to_subid`` and friends). That is a property of the source file, so the
loader is where it is worked out -- and, unlike ``bus_id``, it stays available for an element
the source declares out of service. It is what
:func:`lightsim2grid.network.LSGrid.update_topo` needs to turn "busbar 2 of my substation"
into a global bus id, so a loaded grid is ready for grid2op-style topology actions as it
comes.

The pandapower, MATPOWER and PowerModels formats know nothing of what happens inside a
substation, so the rule is the same for all three: **one substation per source bus, everything
on busbar section 1**, and ``n_busbar_per_sub`` sections allocated per substation (the extra
ones start empty and deactivated). ``init_from_pypowsybl`` makes a substation of each
*voltage level* instead, with one busbar section per bus of pypowsybl's bus view -- and, with
``detailed_topology=True``, reads the switches inside each voltage level too, see
:ref:`detailed-topology`.

.. note::
    ``init_from_pandapower`` takes an ``init_subid`` argument for one caller only:
    :class:`lightsim2grid.lightSimBackend.LightSimBackend` passes ``False``, because its
    pandapower path is built on grid2op's own pandapower backend, which has been the one
    deciding what a substation is for as long as it has existed. That is history, not
    design -- nothing else should need the flag.

.. note::
    If you want to use one of these formats as the powergrid of a **grid2op environment**,
    you do not call these functions yourself:
    :class:`lightsim2grid.lightSimBackend.LightSimBackend` does it, through its
    ``loader_method`` argument (``"pandapower"``, ``"pypowsybl"`` or ``"matpower"``). See
    :ref:`lightsimbackend_matpower` for the MATPOWER case.

What the pandapower converter models, what it refuses and where it differs from ``pp.runpp`` is in
:ref:`from_pandapower`.

For example, you can init it from a pandapower grid like (NOT RECOMMENDED, though sometimes needed):

.. code-block:: python

    from lightsim2grid.network import init_from_pandapower
    pp_net = ...  # any pandapower grid eg. pp_net = pn.case118()

    lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

A better initialization is through the :class:`lightsim2grid.lightSimBackend.LightSimBackend` class:

.. code-block:: python

    import grid2op
    from lightsim2grid import LightSimBackend
    # create a lightsim2grid "LSGrid"
    env_name = ... # eg. "l2rpn_case14_sandbox"
    env = grid2op.make(env_name, backend=LightSimBackend())
    grid_model = env.backend._grid

.. warning::
    We do not recommend to manipulate directly the :class:`lightsim2grid.network.LSGrid` directy, but to use
    it via the backend class. This is much more tested this way.

.. _bus-labelling:

Bus labelling conventions
-------------------------

A recurring source of confusion is that lightsim2grid manipulates bus ids in
**three different conventions**. A given integer (say ``2``) does *not* refer to
the same bus in all of them, so it is important to know which convention a given
method expects or returns.

.. note::
    Internally (c++ side) these conventions are even distinct *types*
    (``LocalBusId``, ``GridModelBusId`` / ``GlobalBusId`` and ``SolverBusId``), so
    that an accidental conversion between them is caught at compile time. Python
    only sees plain integers, hence this section.

1. **Local bus id** — the busbar number *inside a substation*. It is ``-1`` for a
   disconnected element, or between ``1`` and ``n_busbar_per_sub``. This is the
   grid2op convention: the value you put in a ``set_bus`` action and what you read
   in grid2op's ``topo_vect``. It is the convention of
   :func:`lightsim2grid.network.LSGrid.update_topo` (the bulk topology update used
   by :class:`lightsim2grid.lightSimBackend.LightSimBackend`), whose ``new_values``
   array is indexed by the position in the topology vector (``pos_topo_vect``) and
   holds *local* busbar ids. An element's substation is given by its ``sub_id`` and
   its slot in ``topo_vect`` by ``pos_topo_vect``.

2. **GridModel bus id** (a.k.a. *global* bus id) — the index of a bus in the whole
   ``LSGrid``, between ``0`` and ``n_sub * n_busbar_per_sub - 1``. **This is the
   convention of essentially every "by id" public ``LSGrid`` method** (``change_bus_*``
   / ``get_bus_*``, ``deactivate_bus`` / ``reactivate_bus``, ``set_angle_ref_bus``,
   the ``bus_id`` / ``bus1_id`` / ``bus2_id`` fields of the ``*Info`` objects, …) and
   of the "user facing" matrices/vectors (``get_Ybus``, ``get_Sbus``, ``get_V``,
   ``get_pv``, …).

3. **Solver bus id** — a *compact* index (``0`` … ``nb_connected_bus() - 1``) that depends
   on the current topology: only the buses actually in service get a solver id.
   It is what is passed to the linear/powerflow solver, so it is the convention of
   everything with a ``_solver`` suffix (``get_Ybus_solver``, ``get_V_solver``,
   ``get_pv_solver``, ``get_J_solver``, …) and of the Jacobian-column mappings
   returned by the solver itself (``get_theta_to_J_col`` / ``get_vm_to_J_col`` /
   ``get_q_to_J_col``, see :ref:`use-solver`).

A grid with a :ref:`detailed topology <detailed-topology>` adds a fourth kind of id, which is
**not** a bus: the **connectivity node**, the point of the substation's switch graph an element's
terminal stands on (``node_id`` / ``node1_id`` / ``node2_id`` of the ``*Info`` objects, local to
the substation like pypowsybl's, ``-1`` when absent). Which bus a node ends up on is what the
switches decide: :func:`lightsim2grid.network.LSGrid.get_node_bus` gives it in the GridModel
convention.

The mapping between conventions 2 and 3 is available (as numpy arrays) through:

================================   ===========================================================
Method                              Meaning
================================   ===========================================================
``lsgrid.id_ac_solver_to_me()``     array indexed by *AC solver* bus id -> *GridModel* bus id
``lsgrid.id_me_to_ac_solver()``     array indexed by *GridModel* bus id -> *AC solver* bus id
``lsgrid.id_dc_solver_to_me()``     array indexed by *DC solver* bus id -> *GridModel* bus id
``lsgrid.id_me_to_dc_solver()``     array indexed by *GridModel* bus id -> *DC solver* bus id
``lsgrid.total_bus()``              total number of buses (``n_sub * n_busbar_per_sub``)
``lsgrid.nb_connected_bus()``       number of buses currently seen by the solver
================================   ===========================================================

Which convention each "by id" method uses:

.. list-table::
   :header-rows: 1
   :widths: 50 18 32

   * - Method(s)
     - get / set
     - Bus id convention
   * - ``update_topo(has_changed, new_values)``
     - set (bulk)
     - Local (per-substation)
   * - ``change_bus_load`` / ``change_bus_gen`` / ``change_bus_sgen`` /
       ``change_bus_shunt`` / ``change_bus_storage`` / ``change_bus_svc``
     - set
     - GridModel (global)
   * - ``change_bus1_powerline`` / ``change_bus2_powerline`` /
       ``change_bus1_trafo`` / ``change_bus2_trafo`` /
       ``change_bus1_dcline`` / ``change_bus2_dcline``
     - set
     - GridModel (global)
   * - ``deactivate_bus`` / ``reactivate_bus``
     - set
     - GridModel (global)
   * - ``set_angle_ref_bus(bus_id)``
     - set
     - GridModel (global)
   * - ``get_bus_load`` / ``get_bus_gen`` / ``get_bus_sgen`` /
       ``get_bus_shunt`` / ``get_bus_storage`` / ``get_bus_svc`` /
       ``get_bus1_powerline`` / ``get_bus2_powerline`` / ...
     - get
     - GridModel (global)
   * - ``LoadInfo.bus_id`` (and ``bus1_id`` / ``bus2_id`` / ...,
       ``regulated_bus_id`` of the ``*Info`` objects)
     - get (read-only)
     - GridModel (global)
   * - ``get_Ybus`` / ``get_Sbus`` / ``get_V`` / ``get_Va`` / ``get_Vm`` /
       ``get_pv`` / ``get_pq`` / ``get_slack_ids``
     - get
     - GridModel (global)
   * - ``get_Ybus_solver`` / ``get_Sbus_solver`` / ``get_V_solver`` /
       ``get_pv_solver`` / ``get_pq_solver`` / ``get_slack_ids_solver`` /
       ``get_J_solver``
     - get
     - Solver
   * - ``solver.get_J`` / ``solver.get_theta_to_J_col`` /
       ``solver.get_vm_to_J_col`` / ``solver.get_q_to_J_col``
     - get
     - Solver

The ``_solver`` getters return copies of what the grid holds, taken when called: later
powerflows rebuild it (after a change of topology, a reset of the solver...), which no view
could survive. ``get_Ybus_solver`` and ``get_dcYbus_solver`` give a scipy matrix of their own,
writeable, that an algorithm's ``compute_pf`` takes as it is. Each of these getters has an
``_internal`` twin (``get_Ybus_solver_internal``, ``get_V_solver_internal``...) returning the
view instead, without the copy, for code that cannot afford it: valid only until the next
rebuild, which nothing checks, so at your own risk (see :ref:`internal_methods`).
``get_Ybus`` and ``get_dcYbus`` build a new matrix at each call, which is the caller's to keep
and modify.

.. _elements-modeled:

Elements modeled
------------------

Where a solve left them
+++++++++++++++++++++++

Besides their ``res_p_mw``, ``res_q_mvar`` and voltage, the elements a control can act on say
where the last powerflow left that control, in their ``*Info`` and through vector getters on their
container (``get_res_voltage_control_status``, ``get_res_slack_status``, ...):

- generators, storage units, hvdc converter stations and SVCs: ``res_voltage_control_status``,
  whether the solve held a voltage with them (and, after an outer loop froze them, at which
  reactive limit);
- generators and storage units: ``res_slack_status``, whether the solve gave them a share of the
  active imbalance;
- SVCs: ``res_standby_status``, for one carrying a standby automaton;
- generators and SVCs: ``res_min_q_mvar`` / ``res_max_q_mvar``, the reactive limits the solve held
  them to;
- hvdc lines: ``res_status_droop``, the regime of the angle droop their flows are published in,
  or ``NO_DROOP`` for a line whose angle droop is not in force (off, half-open, disconnected).

They are results, read off the solve rather than off the input: a generator whose input regulates
reads ``NOT_REGULATING`` when the solve held no voltage with it, as after a DC solve. After an
``NROuter_*`` solve they include what the outer loops did (see :ref:`outer-loops-end-state`). The
vectors hold the integer values of the enums below.

.. autoclass:: lightsim2grid.elements.VoltageControlStatus
    :members:

.. autoclass:: lightsim2grid.elements.SlackStatus
    :members:

.. autoclass:: lightsim2grid.elements.StandbyStatus
    :members:

.. autoclass:: lightsim2grid.elements.HvdcDroopStatus
    :members:

Substations
+++++++++++++++++++++

:func:`~lightsim2grid.network.LSGrid.get_substations` (alias ``get_voltage_levels``) returns a
:class:`lightsim2grid.elements.SubstationContainer`: like every other ``*Container`` on this page it
supports ``len(...)``, indexing and iteration over :class:`lightsim2grid.elements.SubstationInfo`
objects.

.. autoclass:: lightsim2grid.elements.SubstationContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.SubstationInfo
    :members:
    :autosummary:

Switches and busbar sections (detailed topology)
+++++++++++++++++++++++++++++++++++++++++++++++++

Only on a grid whose switches were read (see :ref:`detailed-topology`):
:func:`~lightsim2grid.network.LSGrid.get_switches` and
:func:`~lightsim2grid.network.LSGrid.get_busbar_sections` are iterable like the other
containers, by grid-wide id. Both are read-only views: a switch is operated through
:func:`~lightsim2grid.network.LSGrid.set_switch_open` /
:func:`~lightsim2grid.network.LSGrid.update_switches`.

.. autoclass:: lightsim2grid.elements.TopologyKind
    :members:

.. autoclass:: lightsim2grid.elements.TerminalKind
    :members:

.. autoclass:: lightsim2grid.elements.TerminalTarget
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.SwitchContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.SwitchInfo
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.SwitchKind
    :members:

.. autoclass:: lightsim2grid.elements.BusbarSectionContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.BusbarSectionInfo
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.SubstationTopology
    :members:
    :autosummary:

Generators (standard)
+++++++++++++++++++++

.. autoclass:: lightsim2grid.elements.GeneratorContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.GenInfo
    :members:
    :autosummary:

A generator can also perform **remote voltage control**, *ie* regulate the
voltage elsewhere than at its own terminal: see :ref:`regulated-element`.

.. _regulated-element:

What a voltage regulator regulates
++++++++++++++++++++++++++++++++++

A generator, a storage unit, an SVC, a VSC converter station, a ratio tap changer or the sections of a
shunt regulate the voltage of an **element**, never of a bus: a load, one side of a line, a busbar section,
... or, for all but a tap changer, their own terminal (``ITSELF``, the default of the first four). It is
given by its type (:class:`~lightsim2grid.elements.TerminalKind`) and its id:

.. code-block:: python

    from lightsim2grid.elements import TerminalKind

    grid.set_gen_regulated_element(gen_id, TerminalKind.LOAD, load_id, target_vm_pu=1.02)
    grid.set_gen_regulated_element(gen_id, TerminalKind.ITSELF)
    grid.set_svc_regulated_element(svc_id, TerminalKind.BUSBAR_SECTION, section_id)
    grid.set_storage_regulated_element(storage_id, TerminalKind.LOAD, load_id, target_vm_pu=1.02)
    grid.set_hvdc_station_regulated_element(hvdc_id, 2, TerminalKind.LINE_SIDE_1, line_id)  # its side 2
    grid.set_trafo_ratio_tap_regulation(
        trafo_id, True, target_vm_pu, deadband_pu, TerminalKind.TRAFO_SIDE_2, trafo_id)

    gen = grid.get_generators()[gen_id]
    gen.regulated_type, gen.regulated_id  # what was set
    gen.regulated_bus_id                  # the bus it is on now, read only
    gen.voltage_regulator_state           # OFF, ON or SUSPENDED

The target is in pu of the nominal voltage of what is regulated: it can be left out only when that
nominal voltage does not change.

Generators, storage units and converter stations regulating the same bus share the reactive power it
takes by the same rule, as in OpenLoadFlow: they must ask for the same voltage. An SVC must be the only one
to regulate its bus, and an LCC converter station regulates nothing.

The regulated bus follows from it, after every topology change: a regulator follows the element it
regulates when it moves to another busbar. While that element is disconnected, the regulation is
``SUSPENDED``, as in OpenLoadFlow: a unit is PQ, at its reactive set-point, and an SVC injects nothing
but its fixed susceptance. It resumes by itself when the element is back. ``voltage_regulator_on``
is what was asked: it stays ``True`` meanwhile.

The pypowsybl loader reads what each unit regulates (``regulated_element_id``). The grids without
switches have no busbar section: the loader declares the ones something regulates
(:func:`~lightsim2grid.network.LSGrid.init_busbar_sections`), on a bus that does not change.

.. note::
    ``set_gen_regulated_bus`` and ``set_svc_regulated_bus``, and the regulated bus that
    ``set_trafo_ratio_tap_regulation`` and ``set_shunt_section_regulation`` took, raise an error since version
    1.4.1.

.. autoclass:: lightsim2grid.elements.VoltageRegulatorState
    :members:

Static Generators (more exotic)
++++++++++++++++++++++++++++++++

.. autoclass:: lightsim2grid.elements.SGenContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.SGenInfo
    :members:
    :autosummary:

Loads and Storage Units
++++++++++++++++++++++++

.. autoclass:: lightsim2grid.elements.LoadContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.LoadInfo
    :members:
    :autosummary:

Storage units (batteries) are modeled as PQ injections too, but exposed through a
dedicated container. They use the **load convention**: a positive ``target_p`` means
the unit is charging (power drawn from the grid), a negative ``target_p`` means it is
discharging (power injected in the grid). Note that this is the opposite of the
PowSyBl / IIDM (generator) convention; :func:`lightsim2grid.network.init_from_pypowsybl`
negates the battery setpoints accordingly.

A storage unit can also regulate a voltage, its own or that of another element (see
:ref:`regulated-element`), within its reactive limits (in the generator convention).

.. autoclass:: lightsim2grid.elements.StorageContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.StorageInfo
    :members:
    :autosummary:

.. _svc-section:

Static Var Compensators (SVC)
+++++++++++++++++++++++++++++++

Static Var Compensators (SVC) are shunt-connected devices that can regulate
voltage (or reactive power). Each SVC has a ``regulation_mode``:

- ``0`` (OFF): the device does not regulate anything;
- ``1`` (VOLTAGE): it maintains ``target_vm_pu`` at its regulated bus, possibly
  with a non-zero ``slope_pu`` (droop);
- ``2`` (REACTIVE_POWER): it injects ``target_q_mvar``.

Like a generator, an SVC can regulate the voltage of another element (see :ref:`regulated-element`).
The susceptance limits ``b_min`` / ``b_max`` are stored for information but are
**never enforced** by the powerflow.

.. autoclass:: lightsim2grid.elements.SvcContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.SvcInfo
    :members:
    :autosummary:

Shunts
++++++++++++++++++++++++

.. autoclass:: lightsim2grid.elements.ShuntContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.ShuntInfo
    :members:
    :autosummary:

Lines
++++++

.. autoclass:: lightsim2grid.elements.LineContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.LineInfo
    :members:
    :autosummary:

Transformers
+++++++++++++

.. autoclass:: lightsim2grid.elements.TrafoContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.TrafoInfo
    :members:
    :autosummary:


HVDC Lines (more exotic)
++++++++++++++++++++++++++++

HVDC links are modeled inside the AC (Newton-Raphson) and DC powerflow. Each
link is made of two converter stations (VSC or LCC, see
:class:`lightsim2grid.elements.ConverterStationInfo`) and can operate either at
a fixed active power setpoint or in angle-droop (AC emulation) mode. The droop
regime can be inspected / forced with
:func:`lightsim2grid.network.LSGrid.set_status_droop_hvdc` and
:func:`lightsim2grid.network.LSGrid.get_status_droop_hvdc`. A VSC station can regulate a voltage, its
own or that of another element (see :ref:`regulated-element`).

.. note::
    The container used to be called ``DCLineContainer`` (and the info object
    ``DCLineInfo``). These names are still importable from
    ``lightsim2grid.elements`` as deprecated aliases of ``HvdcLineContainer`` /
    ``HvdcLineInfo``.

.. autoclass:: lightsim2grid.elements.HvdcLineContainer
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.HvdcLineInfo
    :members:
    :autosummary:

.. autoclass:: lightsim2grid.elements.ConverterStationInfo
    :members:
    :autosummary:

.. _ptdf-lodf-section:

PTDF / LODF
------------

As long as the topology of the grid is not modified, a DC powerflow is a *linear* function of the
bus injections, so it can be replaced by a matrix multiplication -- much faster than solving the
linear system again for every new injection or contingency (see :ref:`benchmark-dc-solvers` for
numbers).

- :func:`~lightsim2grid.network.LSGrid.get_ptdf` (or :func:`~lightsim2grid.network.LSGrid.get_ptdf_solver`
  for the *solver* bus labelling) returns the Power Transfer Distribution Factor matrix: how much the
  flow on each powerline / transformer changes for a 1 MW injection change at each bus.
- :func:`~lightsim2grid.network.LSGrid.get_lodf` returns the Line Outage Distribution Factor matrix:
  how much the flow on each powerline / transformer changes when another one is disconnected --
  the tool of choice for an n-1 contingency analysis restricted to DC (see also
  :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis` for the general AC/DC case).
- :func:`~lightsim2grid.network.LSGrid.get_Bf` returns the sparse "bus to branch" susceptance
  matrix these are built from.

Both ``get_ptdf`` and ``get_lodf`` require a DC powerflow (``dc_pf``) to have been run first, and
are only valid for the topology that was in place when that powerflow was solved -- any topology
change invalidates them. See each function's own documentation below for a full worked example.

.. _cache-reuse-section:

Solver cache reuse
-------------------

Solving a powerflow is not only the linear algebra: the grid must first be turned into what the
solver consumes -- a compact bus labelling, the admittance matrix ``Ybus``, the injection vector
``Sbus``, the PV / PQ split, the slack weights. On a small grid that assembly is worth a good
fifth of the total time, and it is almost entirely redundant between two consecutive powerflows:
changing one load's setpoint does not move a single admittance coefficient.

So ``LSGrid`` keeps what it built and re-stamps only the parts that changed. Every method that
modifies the grid (``change_*``, ``deactivate_*``, ``reactivate_*``, …) records what it
invalidated, and each powerflow rebuilds exactly that much.

**This is on by default and needs nothing from you.** Every powerflow marks its own solver
family "in sync" on the way out.

.. versionchanged:: 1.0.0
    Before 1.0.0 you had to call ``lsgrid.unset_changes()`` yourself after each powerflow, or
    silently pay for a full rebuild every time. That call is now unnecessary (it does nothing
    when cache reuse is enabled, which is the default) and it is kept only for backward
    compatibility.

The AC and the DC solver cache **independently**: each has its own bus labelling, its own matrix
(``Ybus`` / ``Bbus``), its own injections, its own PV / PQ split and slack weights. An AC
powerflow never marks, invalidates or overwrites anything belonging to the DC family, and the
reverse. Hence the per-family accessors :func:`~lightsim2grid.network.LSGrid.get_ac_pv_solver`,
:func:`~lightsim2grid.network.LSGrid.get_dc_pv_solver`, and their ``pq`` / ``slack_weights``
counterparts.

Controlling it
+++++++++++++++

======================================================   =============================================================
Method                                                    Meaning
======================================================   =============================================================
``lsgrid.allow_cache_reuse(bool)``                        turn reuse on (default) or off, for both families
``lsgrid.allow_ac_cache_reuse(bool)``                     ... for the AC family only
``lsgrid.allow_dc_cache_reuse(bool)``                     ... for the DC family only
``lsgrid.get_allow_cache_reuse()``                        ``True`` iff **both** families may reuse
``lsgrid.get_allow_ac_cache_reuse()``                     is the AC family allowed to reuse?
``lsgrid.get_allow_dc_cache_reuse()``                     is the DC family allowed to reuse?
``lsgrid.prevent_cache_reuse()``                          drop what both families cached, once
``lsgrid.prevent_ac_cache_reuse()``                       ... for the AC family only
``lsgrid.prevent_dc_cache_reuse()``                       ... for the DC family only
======================================================   =============================================================

Note the difference: ``allow_*`` is a **mode** (it stays until you change it back), while
``prevent_*`` is a **one-shot invalidation** -- the family throws away what it had and caches
again from the next powerflow on. ``prevent_cache_reuse()`` is the function historically called
``tell_solver_need_reset()``, which still works.

You should not normally need either. The two cases that call for them are:

- **You suspect a caching bug.** ``allow_cache_reuse(False)`` makes every powerflow rebuild
  everything from the containers; the two runs must agree to the last bit.

  .. code-block:: python

      v_cached = lsgrid.ac_pf(v_init, 10, 1e-8)
      lsgrid.allow_cache_reuse(False)
      v_rebuilt = lsgrid.ac_pf(v_init, 10, 1e-8)
      assert (abs(v_cached - v_rebuilt) < 1e-12).all()

- **You modified the grid behind ``LSGrid``'s back**, through something other than its own
  ``change_*`` / ``deactivate_*`` / ``reactivate_*`` methods -- then nothing recorded the
  invalidation, and ``prevent_cache_reuse()`` (or the narrower ``tell_recompute_ybus`` /
  ``tell_recompute_sbus``) is how you say so.

.. note::
    A wrong "nothing changed" claim can cost you a rebuild you were trying to avoid; it can never
    make lightsim2grid read memory it does not own. Every powerflow checks that the data the flags
    describe is actually there before reusing it, and rebuilds from scratch otherwise.

What is never cached across
++++++++++++++++++++++++++++

**Serialization.** Nothing the solvers cache is written to a pickle or a binary file, and nothing
is read back: a grid restored through :func:`~lightsim2grid.network.LSGrid.load_binary` or
``pickle.loads`` always starts cold and rebuilds on its first powerflow. This is a security
property rather than a performance one. A cache is a second copy of state the elements already
determine; read back from a file it becomes a copy that cannot be checked against the elements it
claims to describe. ``check_grid()`` can validate that an index is in range -- it cannot validate
that a matrix really is the admittance matrix of the grid stored next to it, and one that merely
looked well-formed would be solved without complaint. Files are not trusted input, so the cache is
rebuilt, once, from data that is.

**Copying.** :func:`~lightsim2grid.network.LSGrid.copy` does not carry the cache either: the copy
starts cold and rebuilds on its first powerflow. Unlike the serialization case this is not a safety
requirement -- a copy is the same grid, in the same process, so its cache would be perfectly valid
-- and it may change in a future version. The ``allow_*_cache_reuse`` settings *are* copied.

.. _network-outer-loop-data:

Data read by the outer loops
------------------------------

The ``NROuter_*`` algorithms (:ref:`outer_loops`) decide on data that the other algorithms ignore. It belongs to the
grid, is copied with it, and is kept by a pickle and by ``save_binary`` (binary format 22):

- **tap changers** of the transformers: the steps (ratio, shift, corrections in % of r, x, g, b) and the current position
  (:func:`~lightsim2grid.network.LSGrid.set_trafo_ratio_tap_changer`,
  :func:`~lightsim2grid.network.LSGrid.set_trafo_phase_tap_changer`), and what they regulate
  (:func:`~lightsim2grid.network.LSGrid.set_trafo_ratio_tap_regulation`,
  :func:`~lightsim2grid.network.LSGrid.set_trafo_phase_tap_regulation`). The pi model is taken at the current tap, as OpenLoadFlow
  takes it. The position a loop settles on is a result (``res_ratio_tap_position`` / ``res_phase_tap_position`` of
  ``TrafoInfo``), never written back in the inputs;
- **shunt sections**: the cumulative p and q at 1 pu for each section count, the current count
  (:func:`~lightsim2grid.network.LSGrid.set_shunt_sections`) and the regulation
  (:func:`~lightsim2grid.network.LSGrid.set_shunt_section_regulation`); the count a loop settles on is
  ``res_section_count`` of ``ShuntInfo``;
- **reactive capability curves** of the generators (:func:`~lightsim2grid.network.LSGrid.set_gen_capability_curves`), read at the
  active power target a loop moved, and the raw target Q of a non-regulating unit;
- **standby automata of the SVCs** (:func:`~lightsim2grid.network.LSGrid.set_svc_standby`, ``set_svc_b0``);
- **the list of outer loops and the driver parameters**.

:func:`~lightsim2grid.network.init_from_pypowsybl` reads all of it from the pypowsybl network, and can take the list of loops
and their parameters from a ``pypowsybl.loadflow.Parameters`` (``olf_parameters``) and apply OpenLoadFlow's network-loading rules
(``olf_rules``): see :ref:`outer-loops-pypowsybl`.

Propagating contingencies (pypowsybl)
--------------------------------------

On a node-breaker substation, tripping an element also takes down the equipment that stands
between the same breakers. :class:`~lightsim2grid.network.ContingencyPropagator` reads that
topology off a pypowsybl network once, then takes contingencies given as lists of element
names and returns the same lists with that equipment added, following powsybl's rule
(OpenLoadFlow's ``contingencyPropagation``): from each tripped terminal, walk the closed
switches; a breaker stops the walk, a disconnector, a load-break switch or a fictitious breaker
does not, a busbar section is walked through, and any other equipment met is tripped, then
walked out of from its other terminals in turn (a line reached at a breakerless tee takes its
far end down too). Behind each breaker the walk opens, what is left with no busbar section is
disconnected too, at that end only, when it is a single piece of equipment (each feeder of a
tripped busbar section, for example) or only injections. A branch alone there but not right
behind the breaker (another closed switch in between) stays in service, energized from its other
end: it is not listed, :func:`~lightsim2grid.network.ContingencyPropagator.dead_ends` gives it.
Breakers right at a terminal whose other switches are all breakers (or open) stay closed: the
terminal alone is disconnected and what is behind them stays joined through its node. A breaker
leading to a node with nothing but breakers is walked through, and those open instead.

It has three steps, each a method:

- :func:`~lightsim2grid.network.ContingencyPropagator.add_contingencies` registers
  contingencies (it can be called several times, and checks every name against the network);
- :func:`~lightsim2grid.network.ContingencyPropagator.propagate_contingencies` returns them
  propagated, one list per contingency, in the order they were added;
- :func:`~lightsim2grid.network.ContingencyPropagator.group_contingencies` finds the ones
  that end in the same set of tripped equipment (the line, or the load on its feeder), so
  each is simulated once: it returns the distinct ones and, for each contingency added, the
  position of its representative.

For example, ``LINE_AB`` and ``LINE_BC`` meet at a junction with no breaker between them, as do
``LINE_DE`` and ``LINE_DF``:

.. code-block:: python

    from lightsim2grid.network import ContingencyPropagator

    propagator = ContingencyPropagator(net)   # net: a pypowsybl network
    propagator.add_contingencies([["LINE_AB"], ["LINE_BC"], ["LINE_DE"], ["LINE_DF"]])

    propagator.propagate_contingencies()
    # [["LINE_AB", "LINE_BC"],   tripping LINE_AB also drops LINE_BC
    #  ["LINE_BC", "LINE_AB"],   and the reverse
    #  ["LINE_DE", "LINE_DF"],
    #  ["LINE_DF", "LINE_DE"]]

    unique, inverse = propagator.group_contingencies()
    # unique  = [["LINE_AB", "LINE_BC"], ["LINE_DE", "LINE_DF"]]
    # inverse = [0, 0, 1, 1]

The contingencies can also be given the way powsybl writes them: a list of
``{"id": ..., "elements": [{"id": ..., "type": ...}, ...]}``, a whole powsybl contingency list, or the
path of a json file holding either (``propagator.contingency_ids`` then gives their ids). A busbar
section is an element like any other for the propagation: its contingency comes back as the n-k
of what goes down with it, and two sections taking down the same equipment are grouped.

Only ``unique`` needs simulating: the result of the ``i``-th contingency is the one of
``unique[inverse[i]]``. The order inside a contingency does not matter, and each group is
represented by its first contingency, in its original order. The topology is read when the
object is built: build a new one after changing the network.

:func:`~lightsim2grid.network.propagate_contingencies` (``net, contingencies``) does the three
first lines in one call, and :func:`~lightsim2grid.network.group_equivalent_contingencies` the
grouping of any list of contingencies.

A bus-breaker voltage level has a breaker per terminal: nothing propagates there. A line tripped
on one side only is listed by name, as a name cannot say which side.

.. _propagate-from-lsgrid:

**From an LSGrid.** A grid loaded with its :doc:`detailed topology <detailed_topology>` holds the same
switches: give it in place of the network, which is then not read again. The contingencies are
propagated with the switches where they are in the grid when the object is built:

.. code-block:: python

    from lightsim2grid.network import init_from_pypowsybl, ContingencyPropagator

    grid = init_from_pypowsybl(net, detailed_topology=True)
    grid.set_switch_open(switch_id, True)
    propagator = ContingencyPropagator(grid)

The answer is the one of the network with the same switch positions, up to the order in which the equipment
that goes down is listed, but for:

- the dangling lines and the three-winding transformers: ``init_from_pypowsybl`` leaves them out, so the grid
  knows neither their names nor that they stand on a node. Give the network when it has some;
- a substation that a bus action took off its switches (see :ref:`detailed-topology-bus-actions`): nothing propagates
  there, and a warning says so.

**With a contingency analysis.** The propagated contingencies name pypowsybl elements;
:class:`~lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP` takes ids: branch ids, the
lines first and then the transformers, and the ids of the shunts, loads and generators, in the
order of the grid ``init_from_pypowsybl`` built.
:func:`~lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_contingency` registers one
contingency tripping all of them together. A full N-1 of the lines and transformers, simulating
each distinct contingency once:

.. code-block:: python

    from lightsim2grid.network import init_from_pypowsybl, ContingencyPropagator
    from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP

    grid = init_from_pypowsybl(net)

    propagator = ContingencyPropagator(net)
    propagator.add_contingencies([[name] for name in net.get_lines().index])
    propagator.add_contingencies([[name] for name in net.get_2_windings_transformers().index])
    unique, inverse = propagator.group_contingencies()
    # the branches each contingency opens at one end only, and which end (those of the
    # first contingency of each group, as `unique` holds)
    sides = [{**opened, **dead} for opened, dead in zip(propagator.opened_sides(), propagator.dead_ends())]
    first = {}
    for i, k in enumerate(inverse):
        first.setdefault(k, i)
    unique_sides = [sides[first[k]] for k in range(len(unique))]

    # pypowsybl names -> ids of the contingency analysis, per kind of element
    def ids(elements):
        return {el.name: i for i, el in enumerate(elements)}
    branch_id = {name: i for i, name in enumerate(list(grid.get_line_names()) + list(grid.get_trafo_names()))}
    kinds = (branch_id, ids(grid.get_shunts()), ids(grid.get_loads()), ids(grid.get_generators()))
    other_kinds = (ids(grid.get_static_generators()), ids(grid.get_storages()), ids(grid.get_svcs()),
                   ids(grid.get_dclines()))

    ca = ContingencyAnalysisCPP(grid)
    ca.handle_disconnected_grid = True
    keys = []
    for cont, opened in zip(unique, unique_sides):
        # what is tripped (all its ends), then the branches opened at side 1, at side 2, then
        # the other kinds: the lists of add_contingency, each sorted, as my_contingencies() gives them
        tripped = [name for name in cont if name not in opened]
        key = tuple(tuple(sorted(kind[name] for name in tripped if name in kind)) for kind in kinds)
        key += tuple(tuple(sorted(branch_id[name] for name, side in opened.items()
                                  if side == end and name in branch_id)) for end in (1, 2))
        key += tuple(tuple(sorted(kind[name] for name in tripped if name in kind)) for kind in other_kinds)
        keys.append(key)
        ca.add_contingency(*key)
    ca.compute(v_init, max_iter, tol)

    # the rows follow ca.my_contingencies(), not the order of add_contingency
    row = {tuple(map(tuple, c)): k for k, c in enumerate(ca.my_contingencies())}
    V_unique = ca.get_voltages()[[row[key] for key in keys]]
    V = V_unique[inverse]   # one row per contingency added

A shunt leaves the admittance matrix, a load, a generator, a static generator and a storage unit the injection (a generator that
was the last one regulating its bus turns that bus PQ), and what the contingency loses is made
up by the distributed slack. An element the grid does not model under that name (a branch fused
away as a zero impedance one, for example) is left connected by the loop above; one the
branches leave stranded is dropped with its island (``handle_disconnected_grid``) whether it is
listed or not. :class:`~lightsim2grid.scenarioSweep.ScenarioSweepCPP` trips them per row with
``set_contingency_lines`` / ``set_contingency_trafos`` / ``set_contingency_shunts`` /
``set_contingency_loads`` / ``set_contingency_gens`` (see :doc:`scenario_sweep`).

.. autoclass:: lightsim2grid.network.ContingencyPropagator
    :members:
    :no-index:

.. autofunction:: lightsim2grid.network.propagate_contingencies
    :no-index:

.. autofunction:: lightsim2grid.network.group_equivalent_contingencies
    :no-index:

Detailed documentation
--------------------------

.. automodule:: lightsim2grid.network
    :members:
    :autosummary:

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
