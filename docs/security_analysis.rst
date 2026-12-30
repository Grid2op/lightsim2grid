Contingency Analysis
=======================================

Goal
-----------------

This class aims to make faster (and easier) the computations of a security analysis (which is the results of some 
powerflow after the disconnection of one or more powerlines)

This function is much (much) faster than its pure grid2op counterpart. For example,
on the case 118, to simulate all n-1 contingencies you can expect a **~20x** speed ups 
compared to using the grid2op `obs.simulate(..., time_step=0)` while obtaining the
exact same results (see section `Benchmarks`)

It can be used as:

.. code-block:: python

    import grid2op
    from lightsim2grid import ContingencyAnalysis
    from lightsim2grid import LightSimBackend
    env_name = ...
    env = grid2op.make(env_name, backend=LightSimBackend())

    security_analysis = ContingencyAnalysis(env)
    security_analysis.add_multiple_contingencies(...) # or security_analysis.add_single_contingency(...)
    res_p, res_a, res_v = security_analysis.get_flows()

    # in this results, then
    # res_p[row_id] will be the active power flows (origin side), on all powerlines corresponding to the `row_id` contingency.
    # res_a[row_id] will be the current flows, on all powerlines corresponding to step "row_id"
    # res_v[row_id] will be the complex voltage, on all bus of the grid corresponding to the `row_id` contingency.
    # you can retrieve which contingency is id'ed `row_id` with `security_analysis.contingency_order[row_id]`

For now this relies on grid2op, but we could imagine a version of this class that can read
to / from other data sources.

.. note::

    A more advanced usage is given in the `examples\\contingency_analysis.py`
    file from the lightsim2grid package.

.. note::

    If you need to vary the injection *and* a contingency per simulation (instead of one
    shared base case with `add_single_contingency` / `add_multiple_contingencies`), see
    :doc:`scenario_sweep` -- a related but deliberately different API, row-aligned rather
    than a set of distinct scenarios.

.. note::

    Set `security_analysis.init_from_n_powerflow = True` **before** the computation actually runs
    (eg before `get_flows` / `compute_V` / `run` are called -- setting it afterwards has no
    effect) to initialize each contingency with the voltage solution of the pre-contingency
    ("n") case instead of a flat start -- this is usually faster. See
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.init_from_n_powerflow`.

Contingencies that change branch parameters
-------------------------------------------

A contingency here disconnects elements. To simulate one that changes the parameters of a
branch instead -- losing one circuit of a double line modelled as a single branch, whose
impedance doubles and whose shunt admittance halves, say -- use
:class:`lightsim2grid.scenarioSweep.ScenarioSweep` with contingency masks and branch
parameters, and no injection change: every row keeps the grid's injection, as the base case
here (see :ref:`sweep_branch_parameters_contingencies`):

.. code-block:: python

    import numpy as np
    from lightsim2grid import ScenarioSweep

    grid = env.backend._grid
    n_line = len(grid.get_lines())
    line7 = grid.get_lines()[7]
    # rows 0 .. n_line - 1: one line out each; last row: line 7 loses one of its two circuits
    line_mask = np.zeros((n_line + 1, n_line), dtype=bool)
    line_mask[np.arange(n_line), np.arange(n_line)] = True
    x = np.full((n_line + 1, 1), np.nan)  # NaN: the grid's value
    x[-1] = 2. * line7.x_pu

    sweep = ScenarioSweep(env)
    sweep.compute_limit_violations = True
    sweep.set_contingency_lines(line_mask)
    sweep.set_line_parameters([7], x=x)
    res = sweep.run()  # a SecurityAnalysisResult, as ContingencyAnalysis.run returns

The rows are then yours, in your order and not deduplicated, and a row the batch does not
support is not solved one at a time (there is no `batch_unsupported_fallback`).

Tripping shunts, loads and generators
-------------------------------------------

A contingency is not limited to branches. `add_contingency` registers one contingency
tripping, together, powerlines / transformers, shunts, loads and generators (by name or id),
and `add_contingency_shunt` / `add_contingency_load` / `add_contingency_gen` one tripping
elements of a single kind:

.. code-block:: python

    security_analysis.add_contingency(lines=[env.name_line[2]], loads=[env.name_load[1]])
    security_analysis.add_contingency_shunt(0)
    security_analysis.add_contingency_gen(env.name_gen[3])

A shunt leaves the admittance matrix (it is an admittance), a load and a generator the
injection; a generator that was the last one regulating its bus turns that bus PQ for the
contingency, and the distributed slack makes up what is lost (`prebalance_active_power` shares it
OpenLoadFlow-style before the solve). `run()` reports, for each contingency, the branches in
`element_ids` and the rest in `shunt_ids` / `load_ids` / `gen_ids`. The C++ class
:class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP` takes ids
(`add_contingency(branch_ids, shunt_ids, load_ids, gen_ids, sgen_ids=..., storage_ids=..., svc_ids=..., hvdc_ids=...)`), and `my_contingencies()` lists
what each row trips.

A static generator, a storage unit, a static var compensator or an HVDC line can be tripped
too (`sgens`, `storages`, `svcs`, `hvdcs` of `add_contingency`, each listed in the results). What the batch cannot do with a single analysis is reported ``BATCH_UNSUPPORTED`` for now: a
row leaving no controller to the group regulating a slack bus, a
shunt that regulates a voltage when the algorithm runs a ShuntVoltageControl outer loop (its
sections belong to that loop), a static var compensator with a standby automaton or frozen at
a reactive limit, an HVDC line in AC emulation in DC, a unit that counts in how a voltage-control group
standing on several buses shares its reactive power, and a unit whose bus a tap changer or a shunt would
regulate next (an outer loop of the algorithm moves it, and it was idle).

A contingency that trips an element another unit regulates (:ref:`regulated-element`), or cuts its bus
off, suspends that voltage control, as in a one-off solve: the unit is PQ at its reactive set-point. An
OpenLoadFlow security analysis keeps regulating the bus where the element was when an injection (a
load...) is tripped: its powerflow and lightsim2grid do not.

.. _sa_switches:

On a grid loaded with its switches (:ref:`detailed-topology`), a contingency opens the breakers of what it
trips, as ``deactivate_*`` does. What this leaves on no bus is disconnected in that row too: a feeder left alone
on a bus without busbar section, the loads of such a bus once its last line is gone. The branches among them carry no flow,
as the ones the contingency names; ``my_contingencies()`` lists what was registered only. A row is reported ``BATCH_UNSUPPORTED`` when these breakers
split a bus in two (an element between two breakers, on a ring or a bay and a half), and when they leave one
station of an HVDC line on no bus.

Handling contingencies that split the grid
-------------------------------------------

By default, a contingency that splits the grid into several connected components (an "islanding")
is **not simulated**: the corresponding row of the results is left at 0. (for the voltages) and
``NaN`` (for the flows). You can list which contingencies split the grid with
:func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.is_grid_connected_after_contingency`.

Starting from lightsim2grid 1.0.0, you can opt in to a mode that *does* simulate these
contingencies, on the largest connected component, by setting the ``handle_disconnected_grid``
attribute to ``True``:

.. code-block:: python

    import grid2op
    from lightsim2grid import ContingencyAnalysis
    from lightsim2grid import LightSimBackend
    env = grid2op.make(..., backend=LightSimBackend())

    security_analysis = ContingencyAnalysis(env)
    security_analysis.add_all_n1_contingencies()

    # opt in: simulate the largest island instead of skipping split contingencies
    security_analysis.handle_disconnected_grid = True

    res_p, res_a, res_v = security_analysis.get_flows()

When this mode is enabled and a contingency splits the grid:

- the **largest** connected component is solved as a regular powerflow;
- the buses of the other component(s) are *masked*: their voltage is reported as ``0.`` (same
  convention as a skipped contingency) and they do not influence the solved component;
- a unit of the slack that ends up in a masked component takes no share in that contingency
  (its weight is 0 there), and the active power balancing is shared only among the units left
  in the solved component.

This is implemented **without re-triggering the symbolic factorization** of the linear solver
(the Jacobian, resp. the DC matrix, sparsity pattern is left unchanged), so it stays compatible
with the speed of the contingency analysis. To make it possible, the angle reference is chosen
once, before the computation, so as to minimise the number of contingencies that still have to be
skipped (those that would disconnect the chosen reference itself). See
:ref:`sa_reference_slack` for that choice, and for how the contingencies that strand it can still
be solved.

The mode works both in **AC** (with a Newton-Raphson algorithm) and in **DC**: in DC the masked
buses' rows of the reduced system are forced to the identity (so their angle is 0), the masked
injections are dropped and the slack imbalance is computed on the live component only. In both
cases the masked buses are reported as ``0.``.

.. note::

    This mode **requires a Newton-Raphson algorithm** (AC, the default) or the **DC** solver.
    Selecting an AC *non* Newton-Raphson algorithm (*eg* Gauss-Seidel or Fast-Decoupled) and
    enabling the mode raises an error.

.. _sa_reference_slack:

The angle reference
+++++++++++++++++++

With ``handle_disconnected_grid``, every contingency is solved with **one** angle reference
(the bus with ``theta = 0``, see :ref:`slack_doc`), chosen once for the whole batch:

- the one forced on the grid with ``LSGrid.set_angle_ref_bus``, if any (set it on the grid
  *before* building the contingency analysis, which works on a copy). It is always kept, even if
  some contingencies strand it;
- otherwise, among **every bus** of the grid, one the fewest contingencies strand: the grid's
  own angle reference (``LSGrid.get_angle_ref_bus``) if it is one of them, else the one the
  grid's rule picks among them (``LSGrid.choose_angle_ref_bus``). The bus need not hold a unit
  that shares the slack, except with a single-slack algorithm (``NRSing_*``), where the
  reference takes the whole balancing: there, the candidates are the grid's reference and the
  buses of the units that can join. ``ContingencyAnalysisCPP.pick_angle_ref_bus()`` returns
  that choice before a computation.

A one-off ``ac_pf`` takes the grid's angle reference. The two differ only when nothing is forced
and a contingency strands the grid's reference: the batch's voltages then agree with ``ac_pf``
**up to a rotation** (every angle shifted by the same amount; moduli, angle differences and flows
are the same). That is a valid solution, not an error; force the reference with
``LSGrid.set_angle_ref_bus`` to compare the angles directly. A ``ScenarioSweep`` follows the
same rule, with ``handle_disconnected_grid`` and with topological actions as well.

Until version 1.4.0 the batch chose among the slack buses only, the largest slack weight first,
and could therefore measure its angles from another bus than ``ac_pf`` with no contingency
stranding anything.

``get_angle_ref_bus()`` gives the reference the last computation used (``run()`` puts it in
``pre_contingency_result.angle_ref_bus``).

A contingency that strands this reference -- typically the line or the step-up transformer of
the unit holding it -- is **not simulated** (``NOT_SIMULATED``). With
``batch_unsupported_fallback = True`` (AC, ``ContingencyAnalysis`` only) it is solved instead,
after the batch, one at a time, like the contingencies the batch does not support (see below):

- its ``batch_unsupported_reason`` says that it strands the reference;
- it is solved on its main component (``LSGrid.consider_only_main_component`` on a copy of the
  grid), which gives the reference to the bus the grid's rule chooses in that component
  (``LSGrid.choose_angle_ref_bus``, see :ref:`main_component`);
- its angles are measured from that bus. ``get_row_angle_ref_bus()`` gives, per contingency, the
  bus its angles are measured from (``-1`` when it has no converged solution), and ``run()``
  puts it in each result's ``angle_ref_bus``.

This holds whether the reference was forced on the grid or picked by the batch. The other
contingencies the fallback solves keep the batch's reference.

**Finding these contingencies.** They are the converged ones whose reference is not the
batch's:

.. code-block:: python

    security_analysis.handle_disconnected_grid = True
    security_analysis.batch_unsupported_fallback = True
    res = security_analysis.run()

    ref = res.pre_contingency_result.angle_ref_bus
    moved = [cont for cont in res.post_contingency_results
             if cont.converged and cont.angle_ref_bus != ref]

**When the choice of the reference matters.** Moving the reference does two things:

- it shifts every angle of the contingency by a constant. To compare its angles with the other
  contingencies', subtract on both sides the angle of a bus that stays in the main component of
  both;
- with a single-slack algorithm (``NRSing_*``), it moves where the active power imbalance goes:
  the new reference absorbs all of it, losses included, so the flows around it depend on that
  choice. With a distributed slack (``NR_*``, an ``NROuterDist_*`` algorithm or the
  ``DistributedSlack`` outer loop), the units that can join share it whatever the reference, and
  the voltage magnitudes, flows and limit violations do not depend on it.

To impose your own reference on these contingencies, solve them again: on a copy of the grid,
set it with ``LSGrid.set_angle_ref_bus`` (and, with ``NRSing_*``, let a unit on that bus join
the slack with a positive weight: ``LSGrid.set_gen_can_join_slack`` and
``LSGrid.set_gen_slack_weight``, a unit joining with a weight of 0 taking no share); then run a
new contingency analysis on these contingencies only. A reference none of them strands keeps every one of them in the
batch.

In DC, and on a ``ScenarioSweep`` (which has no fallback), a row that strands the reference is
always ``NOT_SIMULATED``.

Running the contingencies on multiple threads
---------------------------------------------

Starting from lightsim2grid 1.0.0, the contingencies can be solved on several CPU threads
at once. By default everything runs on a single thread (``nb_thread = 1``), reproducing the
exact same behaviour (and results) as before. Set the ``nb_thread`` attribute to a value
greater than ``1`` to split the work:

.. code-block:: python

    import grid2op
    from lightsim2grid import ContingencyAnalysis
    from lightsim2grid import LightSimBackend
    env = grid2op.make(..., backend=LightSimBackend())

    security_analysis = ContingencyAnalysis(env)
    security_analysis.add_all_n1_contingencies()

    # solve the contingencies on 4 threads
    security_analysis.nb_thread = 4

    res_p, res_a, res_v = security_analysis.get_flows()

Internally each thread solves one contingency, then takes the next one no other thread has
taken yet (a shared counter), so a thread that draws expensive contingencies does not hold the
others back. To stay correct, every thread works on **its own** solver instance and **its own**
copy of the admittance matrix, and writes to its own rows of the (shared) result matrix. As a
consequence:

- the results are **equivalent, not bit-identical**, whatever the number of threads: they
  agree with the sequential results within the solver's tolerance, but not to the last digit.
  A thread's solver refactorizes with the pivot order of its last full factorization, which
  depends on the contingencies that thread solved before -- and so on ``nb_thread`` and on the
  timing of each call. Two calls, even with the same ``nb_thread``, can then differ in the last
  digits, and a contingency at a near-tie can end one Newton iteration apart;
- an exception raised while solving a contingency (or while setting up a thread's solver) fails
  the whole batch: the other threads finish the contingency they are on and take no other, the
  contingencies left unsolved read back as zeros, and ``compute`` raises that exception. A
  contingency that merely does not converge is not an exception: it reads zeros and the batch
  carries on;
- it works for the AC (Newton-Raphson), DC and ``handle_disconnected_grid`` modes alike;
- there is a small per-thread set-up cost (one extra solver "warm-up" and one admittance-matrix
  copy per additional thread), so the speed-up is sub-linear and most useful when there are many
  contingencies to simulate.

This feature only relies on the C++ standard library (``std::thread``): no additional dependency
(MPI, OpenMP, ...) is required.

.. note::

    ``nb_thread`` is also available on the lower-level ``ContingencyAnalysisCPP`` class (same
    semantics).

Benchmarks (``nb_thread`` scaling)
+++++++++++++++++++++++++++++++++++

The script below scans ``nb_thread`` from 1 to 8 on a single, reasonably large "real"-topology
grid (``case6515rte``, up to 1001 n-1 contingencies), and is available by running, from the
root of the lightsim2grid repository:

.. code-block:: bash

    cd benchmarks
    python3 benchmark_ca_nb_threads.py

Results, made with:

- date: 2026-12-17 10:55  CET
- system: Linux 6.8.0-138-generic
- OS: ubuntu 22.04
- processor: 13th Gen Intel(R) Core(TM) i7-13700H
- python version: 3.12.8.final.0 (64 bit)
- numpy version: 2.4.6
- pandas version: 2.3.3
- pandapower version: 3.5.4
- grid2op version: 1.12.5.dev0
- lightsim2grid version: 1.4.0
- lightsim2grid extra information: 

	- klu_solver_available: True 
	- nicslu_solver_available: True 
	- cktso_solver_available: True 
	- compiled_march_native: True 
	- compiled_o3_optim: True 

===========  ===========  ===========  ========  ======================
  nb_thread    nb solved    time (ms)    pf / s  speed-up vs 1 thread
===========  ===========  ===========  ========  ======================
          1          703      3396.99       207  1.00x
          2          703      1966.03       358  1.73x
          3          703      1418.56       496  2.39x
          4          703      1162.61       605  2.92x
          5          703      1010.34       696  3.36x
          6          703       925.72       759  3.67x
          7          703       886.05       793  3.83x
          8          703       852.52       825  3.98x
===========  ===========  ===========  ========  ======================

As documented above, speed-up is sub-linear (the per-thread set-up cost, plus the
already-fast single-thread baseline, both eat into the theoretical ``nb_thread``-x
speed-up): most of the gain is captured by 4-5 threads, with diminishing returns beyond
that on this grid / contingency count on the tested hardware.

Reporting limit violations
---------------------------

Starting from lightsim2grid 1.0.0, if you have set some operating limits on the grid model
(per-bus voltage bounds with :func:`lightsim2grid.network.LSGrid.set_bus_voltage_limits`,
per-side current limits on lines / trafos with
:func:`lightsim2grid.network.LSGrid.set_line_current_limit_side1` /
:func:`lightsim2grid.network.LSGrid.set_line_current_limit_side2` /
:func:`lightsim2grid.network.LSGrid.set_trafo_current_limit_side1` /
:func:`lightsim2grid.network.LSGrid.set_trafo_current_limit_side2`), ``ContingencyAnalysis`` can
report, for the pre-contingency ("n") case and for each simulated contingency, which of these
limits are violated. The API is modeled after pypowsybl's security analysis
(``res.pre_contingency_result.limit_violations`` / ``res.post_contingency_results``), with the
notable difference that ``post_contingency_results`` is a **list** (ordered like the
contingencies were added), not a dictionary:

.. code-block:: python

    import numpy as np
    import grid2op
    from lightsim2grid import ContingencyAnalysis
    from lightsim2grid import LightSimBackend
    env = grid2op.make(..., backend=LightSimBackend())

    # set some limits on the grid model (kV for buses, kA for lines / trafos)
    grid = env.backend._grid
    nb_bus = grid.get_bus_vn_kv().shape[0]
    grid.set_bus_voltage_limits(0.95 * grid.get_bus_vn_kv(), 1.05 * grid.get_bus_vn_kv())
    grid.set_line_current_limit_side1(line_limit_a1_ka)
    grid.set_line_current_limit_side2(line_limit_a2_ka)
    grid.set_trafo_current_limit_side1(trafo_limit_a1_ka)
    grid.set_trafo_current_limit_side2(trafo_limit_a2_ka)

    # the feature must be explicitly requested at construction time
    security_analysis = ContingencyAnalysis(env, compute_limit_violations=True)
    security_analysis.add_single_contingency(0, name="line_0")  # `name` is optional
    security_analysis.add_all_n1_contingencies()

    res = security_analysis.run()  # or run_ac() / run_dc() to also pick the algorithm family

    for violation in res.pre_contingency_result.limit_violations:
        print(violation.element_type, violation.element_id, violation.side,
              violation.violation_type, violation.value, violation.limit)

    for cont in res.post_contingency_results:  # a list, in the order contingencies were added
        print(cont.element_ids, cont.contingency_name, cont.converged, cont.limit_violations)

Each ``LimitViolation`` reports:

- ``element_type``: :class:`lightsim2grid.contingencyAnalysis.ViolationElementType`
  (``BUS``, ``LINE``, ``TRAFO``, or ``GRID`` for a non-converged contingency, see below);
- ``element_id``: the grid-model bus id (for ``BUS``) or the local line / trafo id (for
  ``LINE`` / ``TRAFO``); unused (``-1``) for ``GRID``;
- ``side``: ``1`` or ``2`` for ``LINE`` / ``TRAFO`` (unused, ``0``, for ``BUS`` / ``GRID``);
- ``violation_type``: :class:`lightsim2grid.contingencyAnalysis.LimitViolationType`
  (``LOW_VOLTAGE``, ``HIGH_VOLTAGE``, ``CURRENT``, or for a contingency that did not converge
  ``NOT_SIMULATED``, ``BATCH_UNSUPPORTED``, ``DIVERGENCE``, ``UNREALISTIC_STATE``,
  ``OUTER_LOOP_FAILED`` or ``SOLVER_FAILED``, see below);
- ``value`` / ``limit``: the value reached and the limit that was violated; unused (``NaN``) for
  the ``GRID`` entries;
- ``name``: for ``LINE`` / ``TRAFO``, the element's own name (see ``LSGrid.set_line_names`` /
  ``set_trafo_names``); for ``BUS``, the name of the *substation* the violating bus belongs to
  (see ``LSGrid.set_substation_names`` -- there is no per-bus name, only per-substation ones);
  empty string if names were never set on the grid for the relevant kind, or for ``GRID``.

Each ``ContingencyResult`` reports ``element_ids`` (the branch ids disconnected by this
contingency -- always present, even without a ``name``) and the corresponding ``element_names``,
the optional user-supplied ``contingency_name`` (set via ``add_single_contingency(..., name=...)``),
whether the contingency ``converged``, its ``limit_violations`` and, for a contingency the batch
could not solve, the ``batch_unsupported_reason`` (see below).

.. warning::

    This feature is **opt-in** and must be requested at construction time
    (``ContingencyAnalysis(env, compute_limit_violations=True)``, or by setting
    ``security_analysis.compute_limit_violations = True`` before running). Leaving it to its
    default (``False``) means ``run`` / ``run_ac`` / ``run_dc`` raise a ``RuntimeError``, and
    the usual ``get_flows()`` is completely unaffected -- there is no need to pay for the extra
    per-element voltage / current checks if you only want the flows.

    Setting ``compute_limit_violations`` through the property (rather than at construction time)
    **clears any contingency already registered** (``add_single_contingency`` /
    ``add_all_n1_contingencies`` / ``add_multiple_contingencies``) -- it is the exact same
    reset performed by ``clear()`` / ``change_algorithm``. If you follow this page's own example
    order (add contingencies, *then* flip the flag), you will silently end up running ``run()``
    on zero contingencies. Either set ``compute_limit_violations=True`` at construction time (as
    in the example above), or re-add the contingencies after setting it:

    .. code-block:: python

        security_analysis = ContingencyAnalysis(env)
        security_analysis.add_all_n1_contingencies()
        security_analysis.compute_limit_violations = True  # clears the contingencies above!
        security_analysis.add_all_n1_contingencies()  # so they must be re-added

        res = security_analysis.run()

    Also, if a contingency does not converge, its ``limit_violations`` starts with exactly one
    ``LimitViolation`` with ``element_type == ViolationElementType.GRID``, whose ``violation_type``
    says why:

    - ``LimitViolationType.NOT_SIMULATED``: a pre-check -- eg it splits the grid in multiple
      connected components -- skipped this contingency without ever invoking the solver;
    - ``LimitViolationType.BATCH_UNSUPPORTED``: the batch does not support what it trips, eg a
      static var compensator with a standby automaton (``batch_unsupported_reason`` /
      ``get_batch_unsupported_reasons()`` say why);
    - ``LimitViolationType.DIVERGENCE``: the solver ran but did not converge (it reached
      ``max_iter``, or the outer loops their iteration cap);
    - ``LimitViolationType.UNREALISTIC_STATE``: the Newton converged, but the outer loops'
      realistic-voltage check rejected the state (``min_realistic_voltage`` /
      ``max_realistic_voltage`` of the outer-loop driver parameters), as OpenLoadFlow's
      ``UNREALISTIC_STATE``. It is followed by one ``BUS`` entry of the same type per bus outside
      the band, ``value`` its voltage and ``limit`` the bound it crossed, in kV;
    - ``LimitViolationType.OUTER_LOOP_FAILED``: an outer loop declared the solve failed (eg a
      slack ``DistributedSlack`` could not share with ``fail_on_residue``);
    - ``LimitViolationType.SOLVER_FAILED``: the linear solver failed (eg a singular Jacobian).

    ``get_row_errors()`` gives the algorithm's own :class:`lightsim2grid.algorithm.ErrorType` per
    contingency, even without ``compute_limit_violations``. A converged case with an empty
    ``limit_violations`` list genuinely means no violation was found.

    The pre-contingency ("n") case is different: if it does not converge, `compute` (and thus
    `run` / `run_ac` / `run_dc`) raises a ``RuntimeError`` instead, since every contingency is
    solved relative to that base case -- a diverging base case makes the whole analysis
    meaningless.

A contingency the batch does not support yet (see the elements listed above) is reported
``BATCH_UNSUPPORTED`` rather than making the whole analysis fail.
``get_batch_unsupported_reasons()`` (and each result's ``batch_unsupported_reason``) says why. With
``batch_unsupported_fallback = True``, these contingencies are then solved after the batch, one at a time,
by ``ac_pf`` on a private copy of the grid: the contingency's elements deactivated, the batch's own
algorithm, outer loops, ``max_iter`` and ``tol``, starting where the batch's contingencies start
(with ``init_from_n_powerflow``, from the "n" solve, its outer loops' state included). They get
the same results as the others -- voltages, flows, limit and physical violations -- except a
Jacobian for the gradients, and keep their ``batch_unsupported_reason``, so the slower path stays visible.
A contingency that splits the grid under ``handle_disconnected_grid`` is solved on its main
component, as the batch does it (``LSGrid.consider_only_main_component`` on a copy of its own).
The fallback also solves the contingencies that strand the batch's angle reference, with another
reference: see :ref:`sa_reference_slack`. The other contingencies it solves keep the batch's
reference. Without outer loops, ``prebalance_active_power`` is not reproduced by a one-off solve: those
contingencies stay ``BATCH_UNSUPPORTED``.

Violation checking is fully compatible with the ``handle_disconnected_grid`` and ``nb_thread``
options described above: it is performed **inline, per contingency, inside the thread that
solves it** (not as a separate post-processing pass), so it does not affect the multi-threading
performance characteristics; and masked (disconnected-island) buses are correctly excluded from
the voltage checks.

Adjusting the violation threshold
++++++++++++++++++++++++++++++++++

By default a violation is reported beyond the configured limit, by more than a relative
tolerance ``violation_rel_tol`` (see :ref:`sa_violation_rel_tol`): a value on its limit up to
rounding, e.g. a bus a regulator holds at its ``vmax``, is not a violation. The
``violation_threshold`` attribute (available both on ``ContingencyAnalysis`` and on the
lower-level ``ContingencyAnalysisCPP``) lets you tighten that margin, so that situations
approaching a limit are reported before they actually breach it. It is a ``float`` in
``]0., 1.]`` and defaults to ``1.0``, which reproduces the behaviour described above:

.. code-block:: python

    security_analysis = ContingencyAnalysis(env, compute_limit_violations=True)
    security_analysis.add_all_n1_contingencies()

    # report anything that reaches 95% of its limit, instead of only actual breaches
    security_analysis.violation_threshold = 0.95

    res = security_analysis.run()

Setting it below ``1.0`` makes **every** check stricter -- more violations are reported,
never fewer. Each of the three checks owns one interval, running from a "healthy" anchor to
the limit that can be violated, and the threshold moves that limit towards its anchor -- a
linear interpolation, identical for all three:

.. code-block:: text

    effective_limit = threshold * limit + (1 - threshold) * anchor

=================  =========  ===========  ================================================
check              anchor     limit        violates when
=================  =========  ===========  ================================================
``CURRENT``        ``0``      ``limit_a``  ``value > threshold * limit_a``
``LOW_VOLTAGE``    ``vn_kv``  ``vmin_kv``  ``v < threshold * vmin + (1 - threshold) * vn``
``HIGH_VOLTAGE``   ``vn_kv``  ``vmax_kv``  ``v > threshold * vmax + (1 - threshold) * vn``
=================  =========  ===========  ================================================

A line's usable range really *is* ``[0, limit_a]``, so its anchor is ``0`` and the rule
reduces to plainly scaling the limit. A voltage bound has no such natural "zero" end -- so
the bus **nominal** voltage is used instead, since that is what operating limits are
conventionally expressed around (:math:`\pm x\%` of ``vn``). Either way, each acceptable
interval keeps a width of exactly ``threshold`` times its original one. For a
:math:`\pm 5\%` band around nominal:

===============  ==========================  ==============
``threshold``    effective band (pu)         band width
===============  ==========================  ==============
1.0              ``[0.9500, 1.0500]``        ``0.100``
0.95             ``[0.9525, 1.0475]``        ``0.095``
0.9              ``[0.9550, 1.0450]``        ``0.090``
0.5              ``[0.9750, 1.0250]``        ``0.050``
===============  ==========================  ==============

.. note::

    The voltage anchor is really ``vn_kv`` *clamped into* ``[vmin_kv, vmax_kv]``. An operating
    band is **not** required to bracket the nominal voltage, and real data does violate it: a
    380 kV level declared with an operating range of ``[390, 450]`` kV is ordinary practice on
    the European 400 kV network. Such a grid loads and analyses normally; the clamp simply pins
    the anchor to the nearer bound, so that bound has no margin left to give while the opposite
    one still tightens as usual.
    Where the band *does* bracket the nominal voltage -- the overwhelmingly common case -- the
    clamp does nothing at all.

.. note::

    Anchoring both voltage checks on the nominal voltage -- rather than on each other -- is
    what keeps them **independent**. The ``LOW_VOLTAGE`` verdict is a function of ``vmin_kv``,
    the anchor and the threshold alone, so setting ``vmax_kv``, changing it, or leaving it at
    ``NaN`` can never alter it; and symmetrically for ``HIGH_VOLTAGE``. It also means the two
    effective bounds each converge towards the anchor from their own side and can therefore
    never cross: no bus is ever reported as both too low and too high, whatever the
    threshold. A useful corollary is that a bus sitting *above* its nominal voltage can never
    be reported as ``LOW_VOLTAGE``, however small the threshold gets.

The reported ``value`` and ``limit`` of each ``LimitViolation`` are unaffected by all this:
they remain the value actually reached and the limit exactly as you configured it. Only the
test deciding whether a violation is reported at all is shifted.

.. note::

    A bus whose limits are inconsistent -- ``vmin_kv > vmax_kv``, the only way the two
    effective bounds can still end up crossed -- raises a ``RuntimeError`` rather than being
    reported as an arbitrary one of the two violation types, which would hide a genuine
    misconfiguration.

.. note::

    Like ``handle_disconnected_grid`` / ``nb_thread``, ``violation_threshold`` is a plain
    runtime knob and only affects the *next* run. There is one asymmetry worth knowing:
    **lowering** it discards any already-computed results (they were computed with a looser
    threshold and would under-report), while **raising** it keeps them (a stricter result
    still contains everything a looser one would find). Unlike ``compute_limit_violations``,
    neither case clears the registered contingencies, so it is enough to run again:

    .. code-block:: python

        res = security_analysis.run()
        security_analysis.violation_threshold = 0.9  # drops the results above ...
        res = security_analysis.run()                # ... no need to re-add anything

.. _sa_violation_rel_tol:

Values sitting on their limit: ``violation_rel_tol``
+++++++++++++++++++++++++++++++++++++++++++++++++++++

Some values sit *on* their limit by construction -- typically a bus a generator regulates
exactly at its ``vmax``. A solve leaves such a value a few ulps on either side of the limit,
so with a bare ``>`` the last bit of rounding would decide whether it is reported, and two
solvers (the one-contingency-at-a-time solve, the batch, gpusim2grid) would disagree. Every
check therefore asks the value to clear its effective limit by a relative margin,
``violation_rel_tol`` (a ``float`` in ``[0., 1.[``, default ``1e-9`` -- about 0.4 mV on a
400 kV bus), on both ``ContingencyAnalysis`` / ``ScenarioSweep`` and their ``*CPP`` classes:

.. code-block:: text

    CURRENT        value > threshold * limit_a * (1 + violation_rel_tol)
    LOW_VOLTAGE    v     < low_eff  * (1 - violation_rel_tol)
    HIGH_VOLTAGE   v     > high_eff * (1 + violation_rel_tol)

``0.`` gives the bare strict comparisons. The reported ``value`` / ``limit`` are unaffected.
Changing it, in either direction, discards the already-computed results (the registered
contingencies are kept). ``LSGrid.get_violations(threshold, ac, rel_tol)`` takes the same
tolerance.

.. _sa_violation_increase:

Reporting only what a contingency makes worse: ``set_violation_increase_thresholds``
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

By default ``get_violations`` lists every violation after the contingency, including the ones the
base case ("n", see ``get_violations_n``) already has. Other security analysis tools, OpenLoadFlow
for example, leave out the violations of the base case that the contingency does not make worse.
``set_violation_increase_thresholds`` does the same. It is available on ``ContingencyAnalysis``,
``ScenarioSweep`` and their ``*CPP`` classes (the batch classes that check these limits):

.. code-block:: python

    import numpy as np

    ca = ContingencyAnalysisCPP(grid, True)
    ca.set_violation_increase_thresholds(flow_prop=0.1, flow_abs=np.inf,
                                         high_voltage_prop=0.01, high_voltage_abs=0.5,
                                         low_voltage_prop=0.01, low_voltage_abs=0.5)
    ca.add_all_n1()
    ca.compute(v0, max_iter, tol)
    worse = ca.get_violations()   # get_violations_n() still lists the whole base case

There are two thresholds per kind of violation: a relative one (``_prop``, a fraction of the value in
n) and an absolute one (``_abs``, in kA for ``flow_abs`` and in kV for the voltages). The smaller of
the two margins is used. A violation that the base case also has (the same kind, on the same element
and the same side) is reported only when:

.. code-block:: text

    CURRENT        value > value_n + min(flow_abs, flow_prop * value_n)
    HIGH_VOLTAGE   value > value_n + min(high_voltage_abs, high_voltage_prop * value_n)
    LOW_VOLTAGE    value < value_n - min(low_voltage_abs, low_voltage_prop * value_n)

A violation that the base case does not have is always reported. So are the entries of a contingency
(or of a row) that has no solution.

The values a threshold can take:

- ``-inf``, the default: every violation is reported, whatever its value in n.
- ``inf``: this threshold is ignored, only the other one of the pair counts. With both at ``inf``, a
  violation of the base case is never reported.
- ``0.``: a violation of the base case is reported as soon as it is worse. Two solves of the same grid
  differ by a rounding error, which is enough to be "worse": prefer a small value such as ``1e-6``.
- any other number ``> 0``.

The two thresholds of a kind go together: giving only one raises an error, because the other one
would stay at ``-inf`` and nothing would be left out. Each call sets the six thresholds, so calling
the method without argument removes the filter. Changing a threshold discards the already-computed
results (the registered contingencies are kept).

On a ``ScenarioSweep``, the base case is the grid the sweep was built from: the rows are compared with
it even when they change the injections.

.. note::

    The five thresholds of pypowsybl's ``IncreasedViolationsParameters`` have their equivalent here,
    for example ``flow_prop`` for ``flow_proportional_threshold``. It has no absolute threshold for the
    currents: use ``flow_abs=np.inf``.

    When comparing the results with pypowsybl, currents are in kA here and in A there, and sides are
    ``1`` / ``2`` here and ``ONE`` / ``TWO`` there.

.. _ca_remedial_actions:

Remedial actions (operator strategies)
---------------------------------------

A contingency can be followed by a **remedial action**, a topological action played after it:
a line opened, elements moved between busbars, an element disconnected. One contingency with
one remedial action is a **strategy**, pypowsybl's operator strategy:

.. code-block:: python

    import numpy as np
    import grid2op
    from lightsim2grid import LightSimBackend
    from lightsim2grid.contingencyAnalysis import ContingencyAnalysis, StrategyCondition

    env = grid2op.make("l2rpn_case14_sandbox", backend=LightSimBackend())
    ca = ContingencyAnalysis(env, compute_limit_violations=True)
    ca.add_single_contingency(3, name="line 3")
    ca.add_single_contingency(5, name="line 5")

    ca.set_remedial_actions([
        env.action_space({"set_line_status": [(7, -1)]}),
        env.action_space({"set_bus": {"lines_or_id": [(6, 2)], "lines_ex_id": [(1, 2)]}}),
    ])
    ca.add_strategy("line 3", 1)            # after the contingency named "line 3", action 1
    ca.add_strategies([0, 1], [0, 0])       # contingency 0 and 1 (order added), action 0
    ca.strategy_condition = StrategyCondition.ANY_VIOLATION   # optional, see below

    res = ca.run()
    for strat in res.operator_strategy_results:
        print(strat.contingency_name, strat.action_id, strat.simulated, strat.converged,
              strat.limit_violations)
    mws, amps, vs = ca.get_strategy_flows()   # one row per strategy, NaN if not simulated

A remedial action is a grid2op action (``set_bus`` and ``set_line_status``) or a
:class:`lightsim2grid.lightEnv.TopoAction`; it plays what a
:ref:`ScenarioSweep topological action <ss_contingency_wins>` plays. A contingency is named by
its index in the order it was added, or by its name.

``run`` (or ``compute_V``) solves the contingencies first, then every strategy in a **second
batch**, a :class:`lightsim2grid.scenarioSweep.ScenarioSweep` built from the contingency
analysis' settings (algorithm, threads, limits, ``handle_disconnected_grid``, ...) on one
symbolic analysis: each of its rows is the strategy's contingency, as a mask, with the action
on top. ``ca.get_strategy_sweep()`` gives it, for any result the strategy results do not
carry.

.. warning::

    **The contingency wins.** An element the contingency trips stays out, whatever the action
    says of it: an action reconnecting a line the contingency opens, moving a load it trips to
    another busbar or disconnecting a generator it already took out leaves that element out,
    and the rest of the action applies. A remedial action does not repair what the contingency
    tripped. This is what OpenLoadFlow does too. See :ref:`the same rule in ScenarioSweep <ss_contingency_wins>`.

**Warm start.** With ``strategy_warm_start`` (the default) a strategy starts from the solution
of its contingency rather than from the batch's seed and, with an algorithm running
:doc:`outer loops <outer_loops>`, resumes them from where its contingency's solve left them
(the reactive limits switches, the slack shared, ...), as OpenLoadFlow's security analysis does.
The solution is the one a cold start finds, reached in fewer iterations. A strategy whose
contingency did not converge starts cold.

**Condition.** ``strategy_condition`` decides which strategies are simulated:
``StrategyCondition.ALWAYS`` (the default, pypowsybl's ``TrueCondition``) or
``StrategyCondition.ANY_VIOLATION``, only those of a contingency that converged and left at
least one limit violation (pypowsybl's ``AnyViolationCondition``), which needs
``compute_limit_violations``. A strategy left out is reported with ``simulated`` False and a
``skip_reason``.

.. note::

    Not supported: the DC algorithm, ``keep_jacobian``, and a contingency opening a branch at
    one end only (its strategies are skipped, with a reason). A strategy's action is subject to
    what ``ScenarioSweep.set_topo_actions`` refuses (see the warning in
    :doc:`scenario_sweep`): such an action leaves its own strategy out, ``converged`` False with
    a ``batch_unsupported_reason``, and the rest of the analysis runs.

.. _sa_benchmarks:

Benchmarks (Contingency Analysis)
----------------------------------

Here are some benchmarks made with:

- date: 2026-12-17 10:55  CET
- system: Linux 6.8.0-138-generic
- OS: ubuntu 22.04
- processor: 13th Gen Intel(R) Core(TM) i7-13700H
- python version: 3.12.8.final.0 (64 bit)
- numpy version: 2.4.6
- pandas version: 2.3.3
- pandapower version: 3.5.4
- pypowsybl version: 1.16.1
- grid2op version: 1.12.5.dev0
- lightsim2grid version: 1.4.0
- lightsim2grid extra information: 

	- klu_solver_available: True 
	- nicslu_solver_available: True 
	- cktso_solver_available: True 
	- compiled_march_native: True 
	- compiled_o3_optim: True 

This benchmark is available by running, from the root of the lightsim2grid repository:

.. code-block:: bash

    cd benchmarks
    python3 contingency_analysis.py


For this setting the outputs are:

.. code-block:: bash

  For environment: l2rpn_neurips_2020_track2_small (177 n-1 simulated)
  Total time spent in "computer" to solve everything: 7.1ms (24790 pf / s), 0.04 ms / pf)
    - time to compute the coefficients to simulate line disconnection: 0.44ms
    - time to pre process Ybus: 0.03ms
    - time to perform powerflows: 6.53ms (27108 pf / s, 0.04 ms / pf)
  In addition, it took 0.46 ms to retrieve the current from the complex voltages (in total 23300.6 pf /s, 0.04 ms / pf)

  Comparison with raw grid2op timings
  It took grid2op (with lightsim2grid, using obs.simulate): 0.26s to perform the same computation
    This is a 34.4 speed up from ContingencyAnalysis over raw grid2op (using obs.simulate and lightsim2grid)
  It took grid2op (with pandapower, using obs.simulate): 11.43s to perform the same computation
    This is a 1505.0 speed up from ContingencyAnalysis over raw grid2op (using obs.simulate and pandapower)

  In this case then, the `ContingencyAnalysis` module is 34 times faster than raw grid2op (with obs.simulate and lightsim2grid) and 1505 times faster than raw grid2op (with obs.simulate and pandapower)
  All results match !


Detailed usage
--------------------------

.. automodule:: lightsim2grid.contingencyAnalysis
    :members:
    :autosummary:

OpenLoadFlow's outer loops
--------------------------

With an ``NROuter_*`` algorithm, each row is solved with the grid's outer loops, still with one
symbolic analysis for the whole batch: see :ref:`batch_outer_loops`.


* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
