.. currentmodule:: lightsim2grid.algorithm

.. _outer_loops:

OpenLoadFlow's outer loops: the ``NROuter_*`` algorithms
=========================================================

Goal
----

The default algorithms (``NR_*``, ``NRSing_*``, ``FDPF_*``, ...) solve a *single, fixed* problem: the
topology, the injections, the tap positions and the voltage-control set-points you give are exactly
what is solved, once, and nothing is adjusted in response to the result (see
:ref:`available-powerflow-solvers`).

The ``NROuter_*`` algorithms wrap a single-slack Newton-Raphson in the **outer loops** of
`OpenLoadFlow <https://github.com/powsybl/powsybl-open-loadflow>`__ (the default load flow of
pypowsybl): solve, look at the result, change an input if a criterion is not met (a generator is
past its reactive limit, a tap changer is not where its regulation wants it, the slack bus
absorbed too much active power, ...), then solve again, until every loop is satisfied or a
round limit is reached.

They are what you use to

- enforce the reactive limits of the generators (including their capability curves),
- let transformers and phase shifters move their taps, and shunts switch their sections,
- share the active power imbalance on the units that can take it, within their limits,
- reproduce what pypowsybl computes (see :ref:`outer-loops-pypowsybl`).

.. note::

    The default algorithms are untouched and give the same results as before. The ``NROuter_*``
    algorithms are **opt-in**: nothing changes until you call ``change_algorithm`` with one of them.
    The limitations listed in the :doc:`disclaimer <disclaimer>` still apply to every other algorithm.

The loops work **on a fixed Jacobian pattern**: whatever they switch (a bus from PV to PQ, a
transformer tap, a shunt section) is done by rewriting *values* in a sparsity pattern
reserved before the first solve. That pattern is computed **by the loops themselves, from the data of the
grid**: each loop of the list declares the rows, columns and switchable buses it may need in any state it can
reach, from the units that can switch, participate in the slack or regulate. A solve therefore keeps a single
symbolic analysis of the Jacobian, and so does every row of the batch classes (see :ref:`batch_outer_loops`).
The same text, in the list of algorithms, is in :ref:`available-powerflow-solvers`.

Quick start
-----------

.. code-block:: python

    import numpy as np
    from lightsim2grid.network import init_from_pypowsybl

    grid = init_from_pypowsybl(net, olf_rules=True)   # see "From pypowsybl" below
    grid.change_algorithm("NROuter_KLU")               # or "NROuter_SparseLU", ...

    V0 = np.full(grid.total_bus(), 1.0 + 0j)
    V = grid.ac_pf(V0, 30, 1e-8)                        # the grid's outer loops are run

    print(grid.get_outer_loops())                       # the loops that run, in order
    stats = grid.get_algo().get_outer_loop_stats()
    print(stats.status, stats.nb_outer_iterations, stats.nr_iterations)

The algorithms available are ``NROuter_SparseLU`` (always), ``NROuter_KLU`` and
``NROuter_KLUStaticPivot`` (KLU), and ``NROuter_NICSLU`` / ``NROuter_CKTSO`` when compiled in. They
are registered **by name only**: they are not members of
:class:`lightsim2grid.algorithm.AlgorithmType` (see :ref:`algorithm_names`).
``NROuter_KLUStaticPivot`` and :ref:`constrained-ordering` keep KLU's pivots valid when the loops
switch rows.

What a plain grid does: without any call to the functions below, the loops are
OpenLoadFlow's **default list** (see below). A grid read by ``init_from_pypowsybl`` runs
what the installed OpenLoadFlow would run (see :ref:`outer-loops-pypowsybl`).

The loops
---------

Seven loops are available, all of them in :mod:`lightsim2grid.algorithm`. The names are
OpenLoadFlow's.

.. list-table::
   :header-rows: 1
   :widths: 22 12 36 30

   * - Loop
     - In the default list
     - What it does
     - What it reads on the grid
   * - :class:`DistributedSlack`
     - yes (1st)
     - Shares the active power the slack bus absorbed on the units that take part in the slack,
       proportionally to their weight, each one kept within its ``[min_p, max_p]``.
     - ``set_gen_can_participate_slack``, ``set_storage_can_participate_slack``,
       ``set_gen_p_limits``, ``set_storage_p_limits``
   * - :class:`HvdcAcEmulationLimits`
     - yes (2nd)
     - Saturates an angle-droop ("AC emulation") hvdc line at its maximum power in each direction,
       and releases it when its droop asks for less.
     - the droop parameters and the power limits of the hvdc lines
   * - :class:`VoltageMonitoring`
     - yes (3rd)
     - Switches on a standby SVC when the voltage it monitors leaves its thresholds.
     - ``set_svc_standby``, ``set_svc_b0``
   * - :class:`ReactiveLimits`
     - yes (4th)
     - Switches a bus from PV to PQ when its generators are past their reactive limits, and back
       when the voltage allows it; in *robust mode*, stops a remote controller whose own bus has an
       unrealistic voltage.
     - reactive limits, ``set_gen_capability_curves``, ``set_gen_raw_target_q``, ...
   * - :class:`PhaseControl`
     - no
     - Regulates the active power (or limits the current) through a phase shifter, then rounds to
       the closest tap.
     - ``set_trafo_phase_tap_changer``, ``set_trafo_phase_tap_regulation``
   * - :class:`TransformerVoltageControl`
     - no
     - Moves the taps of transformers regulating a voltage, then rounds to the closest tap.
     - ``set_trafo_ratio_tap_changer``, ``set_trafo_ratio_tap_regulation``
   * - :class:`ShuntVoltageControl`
     - no
     - Switches the sections of shunts regulating a voltage.
     - ``set_shunt_sections``, ``set_shunt_section_regulation``

The default list is ``DistributedSlack``, ``HvdcAcEmulationLimits``, ``VoltageMonitoring``,
``ReactiveLimits``, in that order. A loop that has nothing to do on the grid (no hvdc line in AC
emulation, no standby SVC, no regulating transformer, ...) is dropped at run time, as OpenLoadFlow's
``isNeeded`` does, so listing it is harmless.

Not implemented: OpenLoadFlow's area interchange control, secondary voltage control,
transformer reactive power control, the automation systems and the three-winding transformers,
and loops written in Python.

``DistributedSlack``
~~~~~~~~~~~~~~~~~~~~

After a solve, the active power mismatch absorbed by the (single) slack bus is compared to
``slack_bus_p_max_mismatch_mw``. Above it, the *cumulative* mismatch is shared again on the units
flagged "can participate in the slack", from their initial targets, proportionally to their
participation weight, each unit clamped to its active limits and never across 0 MW. A unit that
reaches a bound leaves the sharing for this solve. The loop reports ``FAILED`` when a residual remains and
``fail_on_residue`` is ``True``.

.. code-block:: python

    DistributedSlack(slack_bus_p_max_mismatch_mw=1., fail_on_residue=True,
                     p_residue_eps_mw=1e-3, moved_fraction=0.9, run_without_participant=False)

- ``slack_bus_p_max_mismatch_mw``: OpenLoadFlow's ``slackBusPMaxMismatch``. Below it the slack bus
  keeps what it absorbed.
- ``fail_on_residue``: OpenLoadFlow's ``slackDistributionFailureBehavior``: ``True`` is ``FAIL``,
  ``False`` is ``LEAVE_ON_SLACK_BUS``, used when every unit reached a bound before the mismatch was shared.
- ``p_residue_eps_mw``: what is left to share below it counts as nothing.
- ``moved_fraction``: a unit counts as moved when it moved by more than this fraction of
  ``p_residue_eps_mw``.
- ``run_without_participant``: run the loop even when no unit off the slack bus takes part, as
  OpenLoadFlow does with ``distributedSlack`` on. The flagged units of the slack bus then take the
  mismatch, within their limits; when they cannot, ``fail_on_residue`` fails the solve at the
  first check. A unit of the slack (``is_slack``) always carries the flag, whatever
  ``set_gen_can_participate_slack`` says, so on a grid where the caller flagged no unit it still
  takes the mismatch, where OpenLoadFlow finds no participant and fails.

Unless ``run_without_participant`` is set, the loop only exists on a grid where at least one unit
off the slack bus is flagged "can participate in the slack".
On a grid with none, the single slack generator absorbs everything, as OpenLoadFlow does with its
``distributedSlack`` parameter off. The moved targets are published in the results (generator and
storage ``P``), and in the batch results (``OuterRowResult.gen_target_p``).

.. note::

    OpenLoadFlow's default ``DC_VALUES`` starting point already shares the imbalance on the
    participating units. To start from the same angles, use
    ``grid.set_dc_distribute_slack_on_can_participate(True)`` before ``dc_pf``, and give the
    ``ac_pf`` the angles of that ``dc_pf``.

``HvdcAcEmulationLimits``
~~~~~~~~~~~~~~~~~~~~~~~~~

For every hvdc line in angle-droop mode, the flow ``p0 + k.(theta1 - theta2)`` is compared with the
maximum power of each direction. Beyond it the line is saturated (its regime becomes "saturated
in this direction"); a saturated line whose droop asks for less than its limit, or for the other
direction, is released. No parameters. The regimes are in ``OuterRowResult.hvdc_regime``.

``VoltageMonitoring``
~~~~~~~~~~~~~~~~~~~~~

An SVC whose standby automaton is in standby is a *voltage monitor*: loaded idle (off, ``Q = 0``),
flagged with ``LSGrid.set_svc_standby`` with the low and high thresholds of the automaton (in pu of the
nominal voltage of its own bus) and, optionally, the set-points it switches on at below and above them.
When the voltage of the monitored bus leaves the thresholds, the SVC regulates at the matching
set-point, for good. Every other algorithm sees such an SVC as off. ``set_svc_b0`` gives the fixed
susceptance of the automaton, stamped in the admittance matrix whether in standby or not.
No parameters.

``ReactiveLimits``
~~~~~~~~~~~~~~~~~~

The loop that enforces the reactive limits.

- **PV to PQ**: the reactive power a bus needed to hold its voltage is beyond what its units can
  produce (their summed limits, plus a tolerance). The bus is switched to PQ and its units are frozen at the limit.
- **PQ to PV**: the voltage of a frozen bus is back across its target on the right side: the units
  regulate again. The bus is **not** reset to its target before the next solve: that solve's first
  Newton step starts it from the magnitude it had and brings it to its target, as OpenLoadFlow's
  voltage equation does (see :ref:`outer-loops-back-to-pv`).
- A bus may go back to PV at most ``max_pq_pv_switch`` times, which stops a bus from switching back and forth.
- **Robust mode**: a *remote* controller whose own bus voltage is outside the realistic band stops
  regulating (it is switched to PQ at its target reactive power) and its bus restarts at ``robust_restart_vm_pu``.
  That restart is a reset by value, as OpenLoadFlow's.

The limits are taken at the **current** active power target of each unit: when ``DistributedSlack``
moved it, a capability curve is read at the new value (``set_gen_capability_curves``; interpolated,
extrapolated past the ends).

.. code-block:: python

    ReactiveLimits(max_pq_pv_switch=3, max_reactive_power_mismatch=1e-4, robust_mode=None,
                   min_realistic_voltage=nan, max_realistic_voltage=nan,
                   mismatch_base_mva=100., realistic_voltage_margin=1.02, robust_restart_vm_pu=1.)

``robust_mode``, ``min_realistic_voltage`` and ``max_realistic_voltage`` left to ``None`` / NaN are
the driver's (see :ref:`outer-loops-driver`), as one parameter does both in OpenLoadFlow. The
other parameters are OpenLoadFlow's ``reactiveLimitsMaxPqPvSwitch``, ``maxReactivePowerMismatch``
(in pu of ``mismatch_base_mva``) and its own constants for the robust mode. Each is readable as an
attribute of the loop; the loops are immutable once built.

``PhaseControl``
~~~~~~~~~~~~~~~~

Phase shifters whose tap changer regulates (``set_trafo_phase_tap_regulation``, mode
``ACTIVE_POWER`` in MW, ``CURRENT_LIMITER`` in A, or ``FIXED``) are handled as
OpenLoadFlow's ``CONTINUOUS_WITH_DISCRETISATION``:

- an *active power* controller has its shift solved continuously inside the first solve, then rounded to the closest tap;
- a *current limiter* above its limit moves one tap at a time.

The positions it settles on are results (``TrafoInfo.res_phase_tap_position``); the inputs are not modified.

``TransformerVoltageControl``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Transformers whose ratio tap changer regulates a voltage (``set_trafo_ratio_tap_regulation``: the
regulated bus, a target and a deadband), as OpenLoadFlow's ``AFTER_GENERATOR_VOLTAGE_CONTROL``: a group whose bus is
already regulated by a generator's voltage control is hidden by it, and only has its taps rounded. The ratios are solved
continuously, the generators of the low-voltage buses being frozen as PQ meanwhile, then rounded to the closest tap.

The loop works in three steps, as OpenLoadFlow's:

1. **Switching on**: every group off its target by more than half its deadband switches its transformers on. The
   generators regulating a bus of at most ``max_controlled_nominal_voltage`` kV (step-up units aside) are frozen as
   PQ at the reactive power their bus injects, so that they do not fight the transformers. A transformer with no PV
   bus left on its other side is switched off. The Newton-Raphson then solves for the ratios.
2. **Control**: a transformer whose ratio left its range is rounded to its extreme tap and switched off, and the
   Newton-Raphson runs again. Once none does, every transformer is rounded to its closest tap and switched off, and
   the frozen generators are released: they regulate their bus again. As for ``ReactiveLimits``, a released bus is
   not reset to its target: the next solve's first step brings it there (see :ref:`outer-loops-back-to-pv`).
3. **Complete**: stable.

.. code-block:: python

    TransformerVoltageControl(use_initial_tap_position=False,
                              max_controlled_nominal_voltage=-1.,
                              min_target_deadband_kv=0.1)

- ``use_initial_tap_position``: OpenLoadFlow's ``transformerVoltageControlUseInitialTapPosition``.
- ``max_controlled_nominal_voltage``: OpenLoadFlow's ``generatorVoltageControlMinNominalVoltage`` (kV); a
  negative value is the automatic one.
- ``min_target_deadband_kv``: the deadband used for a group none of whose transformers has one.

The positions are results (``TrafoInfo.res_ratio_tap_position``).

``ShuntVoltageControl``
~~~~~~~~~~~~~~~~~~~~~~~

The regulating shunts of a bus (``set_shunt_section_regulation``) are one controller: the
susceptance is solved continuously in the first solve, then shared on the shunts (largest first) and
rounded to their closest section, followed by one more solve. A bus already regulated by a generator, an
SVC, a hvdc station or (when it is earlier in the list) a transformer is left alone. No parameters.
The counts are results (``ShuntInfo.res_section_count``).

Choosing the loops, and their order
-----------------------------------

The loops of a grid are a list, kept in order, and **the order matters**: in a pass, the driver
checks each loop in the order of the list, re-solving after every loop that changed something,
and repeats the passes until a full pass changed nothing (see below). Different orders can therefore
settle on different states, and OpenLoadFlow's order is the reference to reproduce.

.. code-block:: python

    from lightsim2grid.algorithm import (DistributedSlack, ReactiveLimits,
                                         TransformerVoltageControl, ShuntVoltageControl)

    grid.change_algorithm("NROuter_KLU")

    grid.get_outer_loops()        # the loops that will run, in order (OpenLoadFlow's default list)

    grid.clear_outer_loops()      # start a list of your own...
    grid.add_outer_loop(DistributedSlack(slack_bus_p_max_mismatch_mw=2.))
    grid.add_outer_loop(ReactiveLimits(max_pq_pv_switch=5))
    grid.add_outer_loop(TransformerVoltageControl())
    grid.add_outer_loop(ShuntVoltageControl())   # ... after the transformers, as OpenLoadFlow does

    grid.reset_outer_loops()      # back to OpenLoadFlow's default list

- ``add_outer_loop`` **appends**; there is no insertion. To change the order, ``clear_outer_loops()``
  then add the loops in the order wanted. Calling ``add_outer_loop`` on a grid whose list was never
  edited first loads the default list, then appends to it.
- A list cannot hold the same loop twice (OpenLoadFlow refuses it as well): adding it raises a ``RuntimeError``.
  ``None`` is refused as well.
- ``clear_outer_loops()`` leaves a list with no loop: an ``NROuter_*`` algorithm then is the single-slack
  Newton-Raphson alone.
- The list is copied with the grid, kept by a pickle and by ``save_binary`` (binary format 22), and it is the one
  the batch classes run.

Rules of thumb, all from OpenLoadFlow:

- ``DistributedSlack`` first: it shares the imbalance the others will see.
- ``ReactiveLimits`` before the transformer, phase and shunt loops: a generator holding a bus decides who regulates it.
- ``ShuntVoltageControl`` after ``TransformerVoltageControl``: a transformer regulating the same bus takes precedence.
- ``PhaseControl``, ``TransformerVoltageControl`` and ``ShuntVoltageControl`` are *off* in OpenLoadFlow by default,
  like here: add them to run them.

How the loops are run
~~~~~~~~~~~~~~~~~~~~~

The driver follows OpenLoadFlow's engine:

1. keep the loops that apply to the grid, and initialize them in order;
2. first solve of the Newton-Raphson; the loops only run if it converged;
3. *passes*: each loop, in order, repeats its check, re-solving after each ``UNSTABLE`` result, until it is
   stable, a solve diverges, or the global cap on outer iterations is reached. Passes are repeated while
   a pass re-solved. A re-solve that takes no Newton step leaves V where it was: the loop's change is
   then done (``SETTLED``), unless the loop said ``CHECK_AGAIN`` (a loop working in steps, as
   ``PhaseControl`` and ``TransformerVoltageControl``), which is checked again;
4. a loop that returns ``FAILED`` stops everything;
5. the unrealistic-voltage check runs after the last loop able to fix it;
6. the loops are cleaned up in reverse order.

.. _outer-loops-back-to-pv:

A bus back to PV
~~~~~~~~~~~~~~~~

When a loop gives a bus its voltage control back between two solves (``ReactiveLimits`` releasing a bus frozen at a
reactive limit, ``TransformerVoltageControl`` releasing the generators it froze), its magnitude is not set to its
target before the next solve. The next Newton-Raphson evaluates its first mismatch and Jacobian with the bus at the
magnitude it had, and moves it to its target within that first step, the rest of the grid following through the
Jacobian. This is the step OpenLoadFlow takes: it only switches the voltage control back on, and its equation
``V = target`` is linear, so it is met after one iteration. Later iterations are unchanged.

Setting the bus to its target up front (what lightsim2grid did before version 1.3.2) puts the whole move on the bus'
branches before any step is taken. Next to a very low impedance branch, the first mismatch is then large enough to
send the Newton-Raphson to another, low-voltage solution, or to make it diverge, where OpenLoadFlow converges.
Elsewhere both give the same solution, and the new start can take one Newton iteration fewer.

This is the step :func:`lightsim2grid.network.LSGrid.set_uniform_voltage_start` takes for the first solve. It is
always on for a bus back to PV, whatever that option: the option is about where the first solve starts, and is not
needed here. That first step is never damped. The rows of the distributed slack, of the voltage-control groups and of the HVDC do not see the
target move in it, as with the uniform start. A remote controller released by ``ReactiveLimits`` needs none of this:
the bus it regulates already has a voltage equation, which brings it to its target.

.. _outer-loops-driver:

Driver parameters
-----------------

The parameters of this driver are the grid's, a single object for the whole list:

.. code-block:: python

    from lightsim2grid.algorithm import OuterLoopDriverParams

    grid.set_outer_loop_driver_params(OuterLoopDriverParams(
        max_outer_iterations=20,
        voltage_remote_control_robust_mode=True,
        min_realistic_voltage=0.5, max_realistic_voltage=2.,
        min_nominal_voltage_realistic_check=0.))
    grid.get_outer_loop_driver_params()

- ``max_outer_iterations``: OpenLoadFlow's ``maxOuterLoopIterations``; the cap on the outer iterations of one solve, over every loop.
- ``voltage_remote_control_robust_mode``: OpenLoadFlow's ``voltageRemoteControlRobustMode``.
- ``min_realistic_voltage`` / ``max_realistic_voltage`` (pu), ``min_nominal_voltage_realistic_check`` (kV):
  the realistic voltage band, checked on the buses of at least that nominal voltage. A solve ending outside is reported as
  ``unrealistic_state``.

The defaults are OpenLoadFlow's own source defaults. ``init_from_pypowsybl`` sets those of the
installed OpenLoadFlow. They are kept by a copy, a pickle and ``save_binary``.

``resume_outer_state`` (property of an ``NROuter_*`` algorithm, off by default) is **not** one of
them: with it, a solve starts its loops from where the last converged solve left the elements they
act on, instead of from the grid: the units held at a reactive limit or parked at a slack bound,
the standby SVCs switched on, the hvdc regimes, the taps and sections -- the statuses that solve
published (see :ref:`outer-loops-end-state`), read unit by unit, so a unit moved to another bus in
between is held again there. A loop that did not take part in that solve left nothing to resume.
Use it for a sequence of ``ac_pf`` calls following each other (a time series). It is not
OpenLoadFlow's. The batch classes do the same on their own for a ``TimeSeries``.

.. code-block:: python

    grid.change_algorithm("NROuter_KLU")
    grid.set_resume_outer_state(True)
    V = grid.ac_pf(V0, 30, 1e-8)
    for step in steps:
        ...                             # change the injections
        V = grid.ac_pf(V, 30, 1e-8)     # its loops start from the previous solve's

It is the algorithm's setting: ``copy()`` and a pickle keep it, ``change_algorithm`` starts the new
algorithm from its own (off), and keeps it when it selects the algorithm already in place.

``resume_outer_state`` does not carry the active targets a ``DistributedSlack`` loop moved: each
step shares the whole imbalance again, from the units' own targets. To continue from those
targets as well, resume from a point.

Resuming from a point
~~~~~~~~~~~~~~~~~~~~~

``get_outer_resume_point()`` returns where the outer loops of the last converged ``ac_pf`` ended:
the statuses they left the elements in (``gen_voltage_control_status``, ``gen_slack_status``,
``svc_standby_status``, ``hvdc_status``, ...; the published ones, by element id), the taps and
sections they settled on, the active targets they moved and the voltages. ``set_outer_resume_point(point)`` starts the **next** ``ac_pf`` from it, as a batch row
seeded from its "n" solve (``init_from_n_powerflow``) starts from that solve. The point is used by
that one solve and then cleared, even if it raises; an AC algorithm without outer loops selected in
between drops it, and ``dc_pf`` leaves it for the next ``ac_pf``. It is immutable, so it can be kept
and reused, and it can be taken on one grid and given to a copy of it. This is what a network
cache does between two load flows on the same network, as OpenLoadFlow's does:

.. code-block:: python

    # in place: the grid itself, solved again after a change (its factorization is kept)
    V = grid.ac_pf(V0, 30, 1e-8)
    point = grid.get_outer_resume_point()
    grid.change_p_load(load_id, new_p_mw)
    grid.set_outer_resume_point(point)
    V = grid.ac_pf(V, 30, 1e-8)

    # on a copy: a grid kept unsolved, each run solving a copy of it from the previous run's point
    run = kept.copy()
    run.set_outer_resume_point(point)
    V = run.ac_pf(V, 30, 1e-8)
    point = run.get_outer_resume_point()

With a ``DistributedSlack`` loop the units start from the targets the point moved them to, so only
the imbalance added since is shared. A unit whose target was changed on the grid since starts from
its new target: that change is the caller's. The result therefore depends on the solves before it,
as with OpenLoadFlow's cache. The voltages are read on the solve's own buses, so the topology may
change in between. The grid must run the same list of loops as the solve the point was taken on
(``ac_pf`` raises otherwise).

.. _outer-loops-backend:

With grid2op: ``LightSimBackend``
---------------------------------

``LightSimBackend.reset()`` rebuilds its grid from the one it loaded, and grid2op copies the
backend (for ``obs.simulate``, the runner, the mixes of a ``MultiMixEnv``...). Changes made on
``env.backend._grid`` directly are therefore lost at the next ``env.reset()``. The backend's own
setters are kept: they are applied again after ``load_grid``, every ``reset()`` and every
``copy()``, and survive pickling.

.. code-block:: python

    import grid2op
    from lightsim2grid import LightSimBackend
    from lightsim2grid.algorithm import ReactiveLimits, DistributedSlack, OuterLoopDriverParams

    # in the constructor: in place before the first powerflow, and on every copy grid2op makes
    backend = LightSimBackend(algo_type="NROuter_KLU",
                              outer_loops=[DistributedSlack(), ReactiveLimits(max_pq_pv_switch=5)],
                              outer_loop_driver_params=OuterLoopDriverParams(max_outer_iterations=30),
                              resume_outer_state=True)
    env = grid2op.make("l2rpn_case14_sandbox", backend=backend)

    # or later, on the backend
    env.backend.set_outer_loops([ReactiveLimits()])
    env.backend.set_outer_loop_driver_params(OuterLoopDriverParams(max_outer_iterations=20))
    env.backend.set_resume_outer_state(False)
    env.backend.set_olf_outer_loops(lf_parameters)   # what OpenLoadFlow would run (needs pypowsybl)
    env.backend.reset_outer_loops()                  # back to OpenLoadFlow's default list

Nothing set: the grid keeps what its loader put. A setter called after ``env`` was made
changes ``env.backend`` (and what grid2op rebuilds a backend from), not the copies made before
it, such as the backend of ``obs.simulate``: give the configuration to the constructor for
those. ``resume_outer_state`` resumes from the previous ``env.step``; the first solve after a
``reset()`` or a ``copy()`` starts from the grid.

A loop is rebuilt from its name and its parameters (``loop.name()``, ``loop.get_params()``,
``make_outer_loop``), which is also how loops pickle and deep-copy.

What the loops read on the grid
-------------------------------

Everything a loop decides on is data of the :class:`~lightsim2grid.network.LSGrid`. A grid loaded with
``init_from_pypowsybl`` has it all; for a grid built another way, these are the setters (see their
docstrings for the exact conventions):

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Setter
     - What it provides
   * - ``set_gen_can_participate_slack``, ``set_storage_can_participate_slack``, ``set_gen_slack_status``, ``set_storage_slack_status``
     - the units that share the slack, with their weight, and those held at an active limit
       they sat at in a reference solve
   * - ``set_gen_p_limits``, ``set_storage_p_limits``
     - active power limits (optional, never enforced by an algorithm that runs no loop)
   * - ``set_gen_capability_curves``, ``gen_limits_at``
     - the reactive capability curve of a generator, read at the current active power target
   * - ``set_gen_raw_target_q``
     - the target Q before it was clamped into the limits, for a non-regulating unit whose target P was moved
   * - ``set_reactive_dispatch_olf``, ``set_gen_reactive_range_max``, ``set_station_reactive_range_max``
     - OpenLoadFlow's split of a bus' reactive power between its units (results only)
   * - ``set_gen_can_be_pv``, ``set_svc_can_be_pv``, ``set_hvdc_can_be_pv``, ``set_hvdc_ac_emulation_frozen``
     - elements a previous loop froze at a limit, which could regulate again (read by the physical checks, see :doc:`physical_violations`)
   * - ``set_svc_standby``, ``set_svc_b0``
     - standby automata of SVCs and their fixed susceptance
   * - ``set_trafo_ratio_tap_changer``, ``set_trafo_phase_tap_changer``
     - the steps of the tap changers (ratio, shift, corrections of r, x, g, b in %) and the current position
   * - ``set_trafo_ratio_tap_regulation``, ``set_trafo_phase_tap_regulation``
     - what a tap changer regulates (bus, target, deadband / mode, side)
   * - ``set_shunt_sections``, ``set_shunt_section_regulation``, ``change_shunt_section_count``
     - the sections of a shunt (cumulative p and q at 1 pu) and what they regulate
   * - ``set_hold_frozen_regulators``, ``set_keep_vinit_at_group_controlled_buses``
     - options on the voltage-control groups: hold a regulator frozen at a limit in its group (it can then be released by
       rewriting values), and keep the starting magnitude at the buses a group regulates instead of setting it to the set-point
   * - ``set_dc_distribute_slack_on_can_participate``
     - makes ``dc_pf`` share the imbalance like the ``DistributedSlack`` loop (for the starting angles)

The converters of :mod:`lightsim2grid.network` fill what their source provides (for pandapower, see
:ref:`outer-loops-pandapower`).

Reading what the loops did
--------------------------

After a solve, ``grid.get_algo().get_outer_loop_stats()`` returns an :class:`OuterLoopStats`:

- ``status`` (:class:`OuterLoopStatus`: ``STABLE``, ``UNSTABLE`` or ``FAILED``) and ``failed_loop``;
- ``unrealistic_state``: whether the realistic-voltage check failed, and ``unrealistic_voltages`` the buses it
  rejected (bus id, voltage and the bound crossed, in pu);
- ``nb_outer_iterations``, ``nb_passes``, ``loop_iterations`` (how many times each loop changed something, in list order) and
  ``nr_iterations`` (the Newton iterations of every inner solve, the first one included);
- ``decisions``: a list of :class:`OuterDecision`, **every** decision the loops took *or declined*, with the
  loop (``loop``), the outer iteration, the ``action``, whether it was ``taken``, the element, the ``reason`` and
  the ``value`` and ``limit`` that were compared. It is how to find out why a bus was (not) switched, and how
  close a decision was to its threshold.

The results of the grid are those of the state the loops settled on: generator output at the targets that
``DistributedSlack`` moved them to, reactive power frozen at the limits, flows at the taps and sections
the loops chose. The tap positions and the section counts are *results*
(``TrafoInfo.res_ratio_tap_position`` / ``res_phase_tap_position``, ``ShuntInfo.res_section_count``): the
inputs of the grid are never rewritten, as pypowsybl's ``solved_tap_position`` / ``solved_section_count``.

.. _outer-loops-end-state:

What the loops leave behind
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The status fields of the elements (see "Where a solve left them" in :doc:`network`) say where the loops left each
unit, on top of what the inner Newton-Raphson did:

- ``ReactiveLimits``: every unit of a bus it switched to PQ, and each controller of a voltage-control group it
  held, reads ``AT_MIN_Q`` or ``AT_MAX_Q`` (``res_voltage_control_status``). In the robust mode, a remote
  generator it switched to its target reactive power reads ``AT_TARGET_Q``.
- ``DistributedSlack``: the units it shared the mismatch on read ``SHARING`` and those it left at a bound
  ``AT_LOWER_BOUND`` or ``AT_UPPER_BOUND`` (``res_slack_status``). A bound keeps the sign a unit starts with:
  a producing unit stopped at 0 MW reads ``AT_LOWER_BOUND``. ``NROuter_*`` and ``NROuterDist_*`` end with the same
  statuses. Around ``NROuter_*``, a solve whose mismatch stayed below ``slack_bus_p_max_mismatch_mw`` shared
  nothing: the units of the reference bus took it, and they alone read ``SHARING`` -- unless it resumed from
  targets a sharing moved (``set_outer_resume_point``, a batch row), which its units still carry. So it is without that loop,
  ``NROuterDist_*`` included: its Newton shares on the units the loop hands it, and on the reference bus otherwise.
- ``VoltageMonitoring``: an SVC it switched on reads ``ON_AT_LOW_SETPOINT`` or ``ON_AT_HIGH_SETPOINT``
  (``res_standby_status``) and ``REGULATING``, or ``AT_MIN_Q`` / ``AT_MAX_Q`` if ``ReactiveLimits`` then held it.

A loop dropped from the solve, having nothing to do on the grid, reports nothing: the statuses are then those
of the Newton-Raphson. A solve that fails resets them, with every other result. A batch row lists the same
statuses in its ``OuterRowResult``, where they say more than the row's input (see :ref:`batch_outer_loops`).

``get_physical_violations`` reports what the grid's loops *would* do after a solve by an algorithm that did
not run them: see :doc:`physical_violations`.

In the batch classes
--------------------

``TimeSeries``, ``InjectionSweep``, ``ContingencyAnalysis`` and ``ScenarioSweep`` run the grid's loops on
each row when their algorithm is an ``NROuter_*`` one, with one symbolic analysis per thread, and
``get_outer_results()`` returns an ``OuterRowResult`` per row. See :ref:`batch_outer_loops` for the details
(a ``TimeSeries`` row resumes from the previous one, a row seeded with ``init_from_n_powerflow`` from the
"n" solve's loops, ``redistribute_slack`` with the loops, contingencies on shunts, loads and generators).

.. _outer-loops-pypowsybl:

From pypowsybl
--------------

``init_from_pypowsybl`` is the way to get everything the loops read:

.. code-block:: python

    import pypowsybl as pp
    import pypowsybl.loadflow as lf
    from lightsim2grid.network import init_from_pypowsybl

    net = pp.network.load("grid.xiidm", {"iidm.die.with-extensions": "all"})
    params = lf.Parameters(distributed_slack=True, use_reactive_limits=True,
                           transformer_voltage_control_on=True)
    grid = init_from_pypowsybl(net, olf_rules=True, olf_parameters=params)
    grid.change_algorithm("NROuter_KLU")

- **The tap changers, the shunt sections with their regulation, the capability curves, the raw target Q, the
  standby SVC set-points, ``b0`` and OpenLoadFlow's reactive dispatch** are read from the network.
- ``olf_parameters`` (a ``pypowsybl.loadflow.Parameters``, ``None``: the installed defaults, which differ between builds of
  pypowsybl) gives the grid's **list of loops, their order and their parameters, and the driver's**: which loops exist
  follows OpenLoadFlow's switches (``distributed_slack``, ``hvdc_ac_emulation``, ``use_reactive_limits``,
  ``phase_shifter_regulation_on``, ``transformer_voltage_control_on``, ``shunt_compensator_voltage_control_on``,
  the ``svcVoltageMonitoring`` provider parameter), and ``outerLoopNames`` gives the list and its order when set. A loop
  OpenLoadFlow would run that lightsim2grid does not have is left out **with a warning**.
- ``olf_rules`` (``True``, or an ``OlfLoadingParameters``) applies **OpenLoadFlow's network-loading rules**: a generator
  OpenLoadFlow would not let regulate a voltage is added without voltage control, a non-regulating generator injects its target Q
  clamped into its limits, the units OpenLoadFlow's distributed slack shares on get its participation key and active power
  range, a line with both ends on the same bus is disconnected, etc. ``False`` (default) reads the network as written.

The loops and the driver parameters can also be taken from a ``Parameters`` object for a grid not read from
pypowsybl:

.. code-block:: python

    from lightsim2grid.network import olf_outer_loops, set_olf_outer_loops

    loops, driver = olf_outer_loops(params)    # (list of loops in OpenLoadFlow's order, OuterLoopDriverParams)
    set_olf_outer_loops(grid, params)           # clear_outer_loops + add_outer_loop for each + set_outer_loop_driver_params

``olf_parameters`` also sets the **Newton step scaling** of the AC algorithm, from OpenLoadFlow's
``stateVectorScalingMode`` and its parameters (a key left unset takes the installed OpenLoadFlow's default, not
lightsim2grid's ``NoScaling``):

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - OpenLoadFlow provider parameter
     - lightsim2grid
   * - ``stateVectorScalingMode = NONE``
     - ``ScalingPolicyType.NoScaling``
   * - ``stateVectorScalingMode = MAX_VOLTAGE_CHANGE``
     - ``ScalingPolicyType.MaxVoltageChange``
   * - ``maxVoltageChangeStateVectorScalingMaxDphi`` (rad)
     - ``max_dVa``
   * - ``maxVoltageChangeStateVectorScalingMaxDv`` (pu)
     - ``max_dVm``
   * - ``stateVectorScalingMode = LINE_SEARCH``
     - ``ScalingPolicyType.LineSearch`` (close, not identical: see below)
   * - ``lineSearchStateVectorScalingMaxIteration``
     - ``ls_max_iter``
   * - ``lineSearchStateVectorScalingStepFold``
     - ``ls_rho = 1 / stepFold``

Both line searches shorten the step the same way and keep the last step tried, but lightsim2grid accepts a step on
Armijo's sufficient decrease (``ls_c``) where OpenLoadFlow accepts any decrease, of a mismatch vector that is not exactly
OpenLoadFlow's. With ``set_uniform_voltage_start`` on, lightsim2grid's first step is always a full one.

The step scaling belongs to the **algorithm**, not to the grid: ``change_algorithm`` starts from the new algorithm's
own configuration (``NoScaling``). Apply it again after changing the AC algorithm:

.. code-block:: python

    from lightsim2grid.network import olf_step_scaling, set_olf_algo_config

    grid = init_from_pypowsybl(net, olf_parameters=params)   # outer loops and step scaling: OpenLoadFlow's
    grid.change_algorithm("NROuter_KLU")                     # the step scaling is reset here...
    set_olf_algo_config(grid, params)                        # ... and OpenLoadFlow's again

    olf_step_scaling(params)                                 # OlfStepScaling(policy, max_dVa, max_dVm, ls_max_iter, ls_rho)
    env.backend.set_olf_algo_config(params)                  # the same on a LightSimBackend, remembered across reset()

See :doc:`comparison_with_pypowsybl` for how the results compare with pypowsybl's.

.. _outer-loops-pandapower:

From pandapower
---------------

``init_from_pandapower`` (what :class:`~lightsim2grid.lightSimBackend.LightSimBackend` uses by default) fills
part of the data, from the element tables and from the controllers of ``net.controller``:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Loop
     - What the converter gives it
   * - ``TransformerVoltageControl``
     - a ratio tap changer per transformer with integer ``tap_min`` .. ``tap_max`` whose tap moves only the ratio (a
       ``"Ratio"`` or ``"Symmetrical"`` one with a non-zero ``tap_step_percent`` and no ``tap_step_degree``, or a tabular
       one whose table has no angle): each step is the transformer the converter builds with ``tap_pos`` at that position
       (ratio, r, x and magnetising admittance). The regulation comes from an in-service ``DiscreteTapControl`` (target: the middle of
       ``[vm_lower_pu, vm_upper_pu]``, deadband: that band) or ``ContinuousTapControl`` (``vm_set_pu``, a deadband of
       twice ``tol``), on the transformer's own ``side`` bus. As in pandapower, a transformer whose regulated bus has an
       ext_grid does not regulate.
   * - ``PhaseControl``
     - a phase tap changer, built the same way (ratio and shift per step), for the taps that move the phase: an
       asymmetrical or symmetrical one with a ``tap_step_degree``, an ideal phase shifter, a tabular one whose table has an
       angle. pandapower has no controller for them: they do not regulate, but can be moved with
       ``change_trafo_phase_tap``.
   * - ``ShuntVoltageControl``
     - one section per step, ``1`` .. ``max_step``, and the regulation of a ``DiscreteShuntController`` (``vm_set_pu``, a
       deadband of twice ``tol``, its ``controlled_bus``). A tabular shunt (``step_dependency_table``) gets the rows of its
       ``shunt_characteristic_table`` as sections, up to ``max_step`` or the last row. A table with power at step 0 or a
       missing step cannot be sections: the shunt is converted at its current step and cannot move (with a warning).
   * - ``DistributedSlack``
     - the slack participants only, by default. With ``slack_weight_can_participate=True`` (also a ``loader_kwargs`` key of
       the backend), every generator with a positive ``slack_weight`` can participate, with that weight, ``slack=True`` or
       not and for both ``pp_orig_file``. Storage units and static generators never do (pandapower has no weight for them).
   * - ``ReactiveLimits``
     - ``min_q_mvar`` / ``max_q_mvar`` of the generators (no capability curve), and ``min_p_mw`` / ``max_p_mw`` as active limits.

Not converted: the second tap changer (``tap2_*``, applied at its position but not moved), the controllers of
three-winding transformers and of the transformers with a phase tap changer, and every other controller.

pandapower's discrete tap controller stops at the first tap that brings the voltage within its band, while the loop
solves the ratio continuously and rounds it to the closest tap: both end within the band, not always on the same tap.

A tabular shunt (``step_dependency_table``) gives the voltages of ``pp.runpp`` at its current step, and at every step it
is moved to. It differs from pandapower in the following:

- **Some tables cannot be moved.** Sections draw no power when none is on and have no gap, so a shunt with power at
  step 0, a step missing from its table below the last section, or a current step above ``max_step`` is converted at its
  current step, with a warning, and has no sections. ``change_shunt_section_count`` raises for it, and a
  ``DiscreteShuntController`` on it is ignored. pandapower can move it to any step of its table.
- **max_step is a limit.** ``pp.runpp`` only reads the table, so a step set by hand can go past ``max_step``. Here,
  ``change_shunt_section_count`` raises past ``max_step`` or past the last row.
- **Step 0 without a row.** A table starting at step 1 still allows 0 sections, which draw no power; in pandapower
  step 0 has no row and cannot be solved.
- **Tables pandapower cannot read are refused.** No ``shunt_characteristic_table``, no ``id_characteristic_table``, no
  row for the current step, or several rows for one step raise a ``RuntimeError``. ``pp.runpp`` fails on them too, except
  on a grid with a single shunt whose step has no row: it then solves the grid without that shunt.
- **The direction of the controller.** ``DiscreteShuntController`` moves in the direction given by the sign of the
  ``q_mvar`` column of the shunt, even for a tabular one. If that sign disagrees with the table, it moves away from its
  target. ``ShuntVoltageControl`` only reads the table.
- **The step the controller ends on.** As for the taps, ``ShuntVoltageControl`` picks the closest section while the
  controller stops at the first step within its band: both end within the band, not always on the same step.

On a single-slack pandapower grid (one ``slack=True`` generator or one ext_grid) no unit off the slack bus can
participate, so ``DistributedSlack`` has nothing to do and the slack bus takes all of the imbalance. The backend
warns about it when it runs an ``NROuter_*`` algorithm.

.. warning::

    A generator flagged "can participate in the slack" without being a slack participant joins the (Newton) slack
    as soon as its set-point is changed within its active limits (``change_p_gen``, which grid2op calls at each
    step). With ``slack_weight_can_participate=True``, the other algorithms therefore end up distributing the slack
    on these generators as well. This is why the option is off by default.

Performance and the linear solver
---------------------------------

- One symbolic analysis (``analyze``) and one numeric factorization per solve, whatever the loops do; the loops
  only trigger ``refactorize`` calls. A pivot order frozen by KLU can turn bad when a loop switches a row: the
  refactorization fallback is therefore **always on** for the ``NROuter_*`` algorithms, and counted in
  :class:`LinearSolverStats` (``nb_refactorize_failed``, ``nb_fallback_factorize``, ...), never hidden.
- Use ``NROuter_KLUStaticPivot`` and/or ``constrained_ordering`` to make that fallback rare: see
  :ref:`static-pivot-refactorization` and :ref:`constrained-ordering`.
- ``NROuter_*`` is a single-slack Newton-Raphson: the distributed slack is the ``DistributedSlack`` loop around it,
  unlike ``NR_*`` whose distributed slack is part of the Jacobian.

Known differences with OpenLoadFlow
-----------------------------------

- The slack of lightsim2grid is a generator; OpenLoadFlow's is a bus. Compare with the same slack (see
  :doc:`comparison_with_pypowsybl`).
- OpenLoadFlow stops its Newton-Raphson on the RMS of the mismatch, lightsim2grid on its infinity norm. Use tight
  tolerances on both.
- A loop acts as soon as a value crosses a threshold, like OpenLoadFlow's. A decision taken at a margin smaller than the
  noise on the value (the Q tests of ``ReactiveLimits`` and the deadband test of ``TransformerVoltageControl``
  are the ones that come close) can differ from one machine or build to another, as on the OpenLoadFlow side.
  ``OuterLoopStats.decisions`` shows the margin.
- Not implemented: see the list under "The loops".

Detailed API
------------

The classes are in :mod:`lightsim2grid.algorithm`: :class:`BaseOuterLoop`, :class:`DistributedSlack`,
:class:`HvdcAcEmulationLimits`, :class:`VoltageMonitoring`, :class:`ReactiveLimits`,
:class:`PhaseControl`, :class:`TransformerVoltageControl`, :class:`ShuntVoltageControl`,
:class:`OuterLoopDriverParams`, :class:`OuterLoopStatus`, :class:`OuterLoopStats`,
:class:`OuterResumePoint` (the full API is in :doc:`solvers`).
