Scenario Sweep
=======================================

Goal
--------------------------

This class varies **both** the injection (generators / static generators / loads) and a
contingency (a line / transformer disconnection) per simulation, independently,
row-aligned: row `i` of every injection input is solved together with row `i` of the
contingency mask.

It is the 4th instantiation of the same underlying C++ template as
:class:`lightsim2grid.timeSerie.TimeSerie` / :class:`lightsim2grid.injectionSweep.InjectionSweep`
(which vary only the injection) and :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis`
(which varies only the topology, over one shared base injection) -- see :doc:`time_series`
and :doc:`security_analysis`.

It can be used as:

.. code-block:: python

    import numpy as np
    import grid2op
    from lightsim2grid import ScenarioSweep
    from lightsim2grid import LightSimBackend

    env_name = ...
    env = grid2op.make(env_name, backend=LightSimBackend())
    obs = env.reset()

    n_simul = 10
    load_p = np.tile(obs.load_p, (n_simul, 1))
    load_p *= 1 + 0.01 * np.arange(n_simul).reshape(-1, 1)  # vary the load a bit per row

    # lightsim2grid's own line / trafo counts -- NOT grid2op's flat `env.n_line`
    # (grid2op merges lines and trafos into one "powerline" list; lightsim2grid keeps
    # them as two separate containers, and the contingency masks below follow that split)
    n_line = len(env.backend._grid.get_lines())
    n_trafo = len(env.backend._grid.get_trafos())
    line_mask = np.zeros((n_simul, n_line), dtype=bool)
    line_mask[5:, 3] = True  # disconnect line 3 for the last 5 simulations

    sweep = ScenarioSweep(env)
    sweep.modify_load_p(load_p)
    sweep.set_contingency_lines(line_mask)
    # modify_gen_p / modify_sgen_p / modify_load_q / set_contingency_trafos were never
    # called: those axes default to the grid's own current state, broadcast across
    # every row (see "Unset axes" below).
    sweep.compute()

    res_v = sweep.get_voltages()
    res_a = sweep.compute_A()
    res_p = sweep.compute_P()

    # res_p[row_id] / res_a[row_id] / res_v[row_id] are the flows / voltages for
    # simulation `row_id`, combining that row's injections and that row's contingency.

The setter-based API
----------------------------

Unlike `TimeSerie` / `InjectionSweep`'s single bundled `compute_V_from_inj` call,
`ScenarioSweep` is built up incrementally: call as many of `modify_gen_p` /
`modify_sgen_p` / `modify_load_p` / `modify_load_q` / `modify_gen_v` /
`set_contingency_lines` / `set_contingency_trafos` / `set_contingency_gens` /
`set_contingency_shunts` / `set_contingency_loads` / `set_line_parameters` /
`set_trafo_parameters` (see :ref:`sweep_branch_parameters`) as are relevant, then
`compute()`.

- **Row-count locking.** The first setter you call fixes the number of simulations for
  the whole object; every later setter is checked against it immediately -- a shape
  mistake raises right at the call that made it, not later inside `compute()`.
- **Unset axes.** Any injection axis you never call (eg `modify_gen_p`) defaults to the
  grid's own current target value, broadcast across every row -- not zero. Any
  contingency mask you never call (`set_contingency_lines` / `set_contingency_trafos` /
  `set_contingency_gens` / `set_contingency_shunts` / `set_contingency_loads`) defaults to
  all-`False` -- nothing disconnected. `compute()` raises if you never call
  *any* setter (a degenerate call -- use `ac_pf()` / `dc_pf()` directly for a single
  powerflow).
- **`modify_gen_v` is different from the other four `modify_*` setters.** It does not
  feed the injection (`Sbus`) at all -- a PV bus's voltage magnitude is never part of
  what Newton-Raphson solves for, only of what it starts from. `modify_gen_v` instead
  re-seeds `|V|` at each voltage-regulating generator's regulated bus immediately before
  that row's solve, shape `(n_simul, n_gen)`, in pu (`vm_pu`), NOT kV. Left unset, every
  row keeps using the grid's own `target_vm_pu`, exactly as if it had never been called.
- `TimeSerie` / `InjectionSweep` also gained this same setter API (`modify_*` +
  `compute()`) alongside their legacy `compute_V_from_inj` call, which remains
  available (deprecated, not removed).

Two contingency APIs, on purpose
------------------------------------

`ScenarioSweep.set_contingency_lines` / `set_contingency_trafos` and
`ContingencyAnalysis.add_n1` / `add_nk` are **deliberately two different APIs**, not a
naming inconsistency:

- `ContingencyAnalysis` applies an arbitrary *set* of distinct contingencies to one
  shared base injection -- `add_n1(3)` registers "disconnect line 3", independent of
  any row ordering or count.
- `ScenarioSweep` pairs each contingency with that same row's own injection, so a
  dense, row-aligned boolean mask (shape `(n_simul, n_line)` / `(n_simul, n_trafo)`,
  `True` = "deactivate this branch for this simulation") is the natural fit instead.

`ScenarioSweep` does not have `add_n1` / `add_nk`; `ContingencyAnalysis` does not have
`set_contingency_lines` / `set_contingency_trafos`. The same split holds for the other
elements: `ContingencyAnalysis.add_contingency` registers one contingency tripping branches,
shunts, loads and generators together, `ScenarioSweep` takes one mask per kind of element.

.. note::

    Dense contingency masks cost real memory at scale (eg 10k simulations x 3k branches
    ~= 30 MB) -- fine for typical use, a lighter-weight representation may be added in a
    future release if that becomes a bottleneck.

.. _sweep_branch_parameters:

Changing branch parameters
------------------------------------

`set_line_parameters` and `set_trafo_parameters` give some branches values of their own in
each simulation:

.. code-block:: python

    sweep.set_line_parameters(line_ids, r=..., x=..., h1=..., h2=...)
    sweep.set_trafo_parameters(trafo_ids, r=..., x=..., h1=..., h2=..., ratio=..., shift_rad=...)

- `line_ids` / `trafo_ids` name the branches that vary (ids or names, lightsim2grid's
  numbering, as the contingency masks), one column each. Every matrix has shape
  `(n_simul, len(ids))`.
- `r`, `x` are the series resistance and reactance, `h1`, `h2` the shunt admittance
  `g + j.b` at side 1 and side 2, all in pu. `ratio` is what `LSGrid.change_ratio_trafo`
  takes, `shift_rad` what `LSGrid.change_shift_trafo` takes (radian, side 1).
- A matrix left out, or a `NaN` cell (a complex one when either part is `NaN`), keeps the
  grid's value: `set_line_parameters([7], x=...)` varies the reactance of line 7 only.

A row solves as the grid would once it holds the row's values (as
`LSGrid.update_powerlines_parameters` / `update_trafos_parameters_full`,
`change_ratio_trafo` and `change_shift_trafo` set them), and its flows, branch results,
current violations and `get_Ybus(row)` use those values too. In DC only `x`, `ratio` and
`shift_rad` matter.

This keeps the batch on a single symbolic factorization. A branch whose parameters change
keeps every entry it has in the admittance matrix: only their values change, so the row
refactorizes, exactly as a row with a contingency does. A row that disconnects a branch (its
mask or its topological action) ignores the parameters it gives that branch.

.. warning::

    For a transformer, `r`, `x`, `h1` and `h2` are the values at the **neutral tap**:
    the values `LSGrid.update_trafos_parameters_full` takes. A transformer with tap
    changers (or an impedance that depends on its phase shift) gets their corrections at
    their current positions applied on top, exactly as the grid applies them. Giving the
    impedance read on the transformer at its current tap (`grid.get_trafos()[i].x_pu`)
    applies that correction twice. Without a tap changer the two values are the same.

A row changing a transformer whose taps an outer loop of the algorithm regulates
(`TransformerVoltageControl`, `PhaseControl`) is left out of the batch: such a loop moves the
tap from the grid's parameters and would undo the row's. The row is reported
`LimitViolationType.BATCH_UNSUPPORTED`, with the reason in `get_batch_unsupported_reasons()`.
It is not solved: `ScenarioSweep` has no one-at-a-time fallback.

Neither :class:`lightsim2grid.injectionSweep.InjectionSweep` nor
:class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis` takes branch parameters.
The two sections below show how to get each of them with `ScenarioSweep`.

.. _sweep_branch_parameters_injections:

Branch parameters together with the injections
++++++++++++++++++++++++++++++++++++++++++++++

An :class:`lightsim2grid.injectionSweep.InjectionSweep` (see :doc:`time_series`) whose
branches change from one scenario to the next is a `ScenarioSweep` that sets the injections
(`modify_*`), the branch parameters and no contingency. Every row starts from the same
voltage, the results do not depend on the order of the rows, and `nb_thread` spreads them over
several threads, as with `InjectionSweep`:

.. code-block:: python

    import numpy as np
    from lightsim2grid import ScenarioSweep

    # gen_p, load_p, load_q: (n_simul, n_gen) / (n_simul, n_load) arrays, one scenario per row
    n_simul = load_p.shape[0]
    x7 = env.backend._grid.get_lines()[7].x_pu

    sweep = ScenarioSweep(env)
    sweep.modify_gen_p(gen_p)
    sweep.modify_load_p(load_p)
    sweep.modify_load_q(load_q)
    # the reactance of line 7, its own value in each scenario
    sweep.set_line_parameters([7], x=x7 * np.linspace(0.9, 1.1, n_simul).reshape(-1, 1))
    sweep.nb_thread = 4
    sweep.compute()
    res_v, res_a, res_p = sweep.get_voltages(), sweep.compute_A(), sweep.compute_P()

.. _sweep_branch_parameters_contingencies:

Branch parameters together with line / trafo contingencies
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

A :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis` (see
:doc:`security_analysis`) whose contingencies change branch parameters is a `ScenarioSweep`
that sets contingency masks and branch parameters, and no `modify_*`: every row then keeps the
grid's own injection, as the base case of a `ContingencyAnalysis` does. One example is
losing one circuit of a double line modelled as a single branch: its series impedance doubles
and its shunt admittance halves. The rows below play an N-1 on every line, plus one row where
line 7 loses one of its two circuits:

.. code-block:: python

    import numpy as np
    from lightsim2grid import ScenarioSweep

    grid = env.backend._grid
    n_line = len(grid.get_lines())
    line7 = grid.get_lines()[7]

    n_simul = n_line + 1  # one row per line out, then the half-lost line 7
    line_mask = np.zeros((n_simul, n_line), dtype=bool)
    line_mask[np.arange(n_line), np.arange(n_line)] = True

    r = np.full((n_simul, 1), np.nan)
    x = np.full((n_simul, 1), np.nan)
    h = np.full((n_simul, 2), np.nan, dtype=complex)
    r[-1], x[-1] = 2. * line7.r_pu, 2. * line7.x_pu
    h[-1] = line7.h1_pu / 2., line7.h2_pu / 2.

    sweep = ScenarioSweep(env)
    sweep.compute_limit_violations = True
    sweep.set_contingency_lines(line_mask)
    sweep.set_line_parameters([7], r=r, x=x, h1=h[:, :1], h2=h[:, 1:])
    res = sweep.run()  # a SecurityAnalysisResult, the type ContingencyAnalysis.run returns

What differs from a `ContingencyAnalysis`: the rows are yours, in your order, and are not
deduplicated; the masks are dense (see the note above); and a row left out of the batch is
not solved one at a time (`ContingencyAnalysis.batch_unsupported_fallback` has no
`ScenarioSweep` counterpart).

.. _sweep_slack_weights:

Changing the slack weights
------------------------------------

`set_gen_slack_weights` and `set_storage_slack_weights` give some units a distributed-slack
weight of their own in each simulation, with the same layout as the branch parameters:

.. code-block:: python

    sweep.set_gen_slack_weights(gen_ids, weights)
    sweep.set_storage_slack_weights(storage_ids, weights)

- `gen_ids` / `storage_ids` name the units whose weight varies (ids or names), one column
  each. `weights` has shape `(n_simul, len(ids))`.
- A weight is the raw (un-normalised) value `LSGrid.set_gen_slack_weight` /
  `set_storage_slack_weight` takes. `0` takes the unit out of that row's slack, and a `NaN` cell
  keeps the grid's weight (see :ref:`slack_doc`).

A row solves as the grid would once it holds the row's weights, and the generators' active
power (`compute_gen_results`) and their active-power limit violations
(`compute_physical_violations`) are split with them too. The weights are values in the slack
column of the Jacobian, so the batch keeps its single symbolic factorization. A row that
disconnects a unit ignores the weight it gives that unit.

.. warning::

    The buses that share the slack are the grid's, fixed for the whole batch: the Jacobian
    has a slack entry only on the angle reference bus and on the buses of the units that can
    join the grid's slack. `compute()` raises for a positive weight to a unit on any other
    bus (a unit that cannot join, but stands on one of those buses, is accepted; under outer
    loops the rule is per unit, see below). To vary the share of such a unit, let it join
    first (`LSGrid.set_gen_can_join_slack`; a weight of `0` on the grid is enough to reserve
    its place) and give it `0` in the rows where it should take no share.

    The grid's algorithm must distribute the slack (`NR_KLU`, `NR_SparseLU`, ..., or a DC
    one): a single-slack algorithm (`NRSing_*`) puts the whole imbalance on one bus, and the
    weights then only split that bus' share between the units standing on it.

Other points:

- The angle reference is the batch's, chosen once, and needs no unit: a row taking the
  reference bus's units out of the slack leaves it the angle reference, as the grid would.
- A row leaving no unit to share the slack puts it all on the reference bus, reported as
  `ACTIVE_POWER_UNBALANCED` beyond `LSGrid.get_max_active_power_mismatch_mw`.
- `compute()` raises for a positive weight to a unit that the row's topological action moves
  or reactivates.
- With `prebalance_active_power = True` the bounded pre-pass (see below) shares with the row's
  weights too: a positive weight makes the unit one of its participants, `0` leaves it out.
- Under outer loops (`NROuter_*`, `NROuterDist_*`) the `DistributedSlack` loop shares the
  slack with the row's weights. The units it may share with are reserved once for the batch:
  only a unit that can join the grid's slack (`can_join_slack`) may get a positive weight;
  `compute()` raises for any other the row keeps connected.

.. warning::

    With outer loops and `init_from_n_powerflow = True`, a row normally resumes the outer
    loops where the "n" solve left them: the units' targets the `DistributedSlack` loop moved
    there, sharing the base case's imbalance with the **grid's** weights. A row giving weights
    of its own does **not** resume: its loops start from the grid's targets, and its voltages
    from the "n" solve's with the regulated buses back at their set-points, so that it solves as
    the grid holding its weights would. Such
    a row can therefore end slightly apart from a row of the same weights that resumed, within
    the loops' own tolerances, and takes a few more iterations.

- The gradients (`keep_jacobian`, `solve_JT`) hold for these rows: each row keeps the
  Jacobian it solved with, its weights included. No gradient with respect to the weights
  themselves is provided.

For example, comparing participation factors in proportion to the generators' set-points with
ones in proportion to their maximum output, on the same injections:

.. code-block:: python

    import numpy as np
    from lightsim2grid import ScenarioSweep

    grid = env.backend._grid
    gens = grid.get_generators()
    # (the grid's distributed slack must already cover these generators' buses)
    gen_ids = [g.id for g in gens if g.is_slack]
    by_target = np.array([max(gens[i].target_p_mw, 0.) for i in gen_ids])
    by_max_p = np.array([env.gen_pmax[i] for i in gen_ids])

    sweep = ScenarioSweep(env)
    sweep.computer.compute_gen_results = True
    sweep.set_gen_slack_weights(gen_ids, np.vstack([by_target, by_max_p]))
    sweep.compute()
    gen_p = sweep.computer.get_gen_results()[:, :, 0]  # (2, n_gen), MW

Generator contingencies
------------------------------------

`set_contingency_gens(mask)` takes a `(n_simul, n_gen)` boolean mask, `True` meaning
"disconnect this generator for this simulation". Unlike the two branch masks it does
not edit the admittance matrix -- a generator carries no admittance. It does three
things instead:

- takes the generator's active power out of that row's injection (and its reactive
  setpoint too, if it is not a voltage-regulating machine);
- re-weights the distributed slack without it, renormalised, so a row that drops a
  participating machine redistributes its share over the others. The units that can join
  are not touched, and the angle reference is a property of the batch, chosen once;
- and, when the **last** generator regulating its own bus is taken out, turns that bus
  from PV to PQ for that row. Its voltage magnitude is then solved for rather than held
  at the setpoint, and the reactive power that machine was supplying is no longer
  available there.

The lost MW is picked up by the slack. If you want a redispatch instead, express it
with `modify_gen_p` -- that is what it is for.

With `prebalance_active_power = True`, the active power a row takes out of the balance of the
grid's own targets is first shared on the units of the distributed slack, OpenLoadFlow
style (proportionally to their weight, each one clamped to its `[min_p, max_p]`, a
clamped unit leaving that row's distributed slack), before the powerflow. It counts:

- the set-points of the generators the row disconnects;
- the net injection of the islands cut off with `handle_disconnected_grid`;
- the imbalance of the row's own injections: `sum(gen_p - target)` over the generators
  and static generators minus `sum(load_p - target)` over the loads.

A line or transformer contingency that leaves the grid connected loses no injection:
the change in the losses it causes is left to the powerflow's distributed slack.

.. code-block:: python

    import numpy as np
    from lightsim2grid import ScenarioSweep

    sweep = ScenarioSweep(env)
    gen_mask = np.zeros((env.n_gen, env.n_gen), dtype=bool)
    np.fill_diagonal(gen_mask, True)   # one row per generator: the "generator N-1" sweep
    sweep.set_contingency_gens(gen_mask)
    sweep.compute()
    v = sweep.get_voltages()

.. note::

    The PV -> PQ relabelling would normally force a fresh symbolic factorization on
    every row, which is exactly what makes `ScenarioSweep` fast (one analysis, one
    factorization, refactorizations after that). It does not here: every bus that *can*
    flip is given a voltage-magnitude unknown and a reactive equation once, up front, so
    the Jacobian's sparsity is the union over all the rows; a row where the bus is still
    PV simply masks that reactive equation to an identity row, freezing `|V|` at the
    setpoint. That is a value-level edit, and the factorization survives it.

    The cost is one extra row and column per *switchable* bus, on every row of the
    sweep. A handful of candidate generators is negligible; masking every generator on
    the grid grows the Jacobian's dimension by roughly the number of PV buses.

.. warning::

    A generator, a storage unit or a converter station that is a controller of a voltage-control group
    (it regulates a remote bus, or a bus such a group holds) is taken out of its group for the row: the others keep regulating,
    and the regulated bus is free when none is left. A row leaving no controller to a group
    that regulates a slack bus is reported `BATCH_UNSUPPORTED`, and so is one with an algorithm
    that cannot take a controller out of a row (a plugin without the capability).

Shunt and load contingencies
------------------------------------

`set_contingency_shunts(mask)` (shape `(n_simul, n_shunt)`) and `set_contingency_loads(mask)`
(shape `(n_simul, n_load)`) take the elements out of the rows where the mask is `True`:

- a shunt is an admittance: the row loses its diagonal coefficient of the admittance matrix
  (in DC, its active part leaves the injection), as a branch mask edits it;
- a load leaves the row's injection, with the row's own value (`modify_load_p` /
  `modify_load_q`, or the grid's).

What that changes in the balance is made up by the distributed slack, and with
`prebalance_active_power = True` it is shared OpenLoadFlow-style before the solve, as for a
generator. A row naming a load in both the mask and its topological action keeps it out:
:ref:`the contingency wins <ss_contingency_wins>`.

`set_contingency_sgens(mask)` (shape `(n_simul, n_sgen)`) does the same for the static generators:
the row's active power (`modify_sgen_p`, or the grid's) and the reactive setpoint leave its injection.
`set_contingency_storages(mask)` does it for the storage units, which also leave the distributed slack
and turn PQ the bus they were the last to regulate. `set_contingency_svcs(mask)` takes out a static var
compensator's fixed reactive injection and its b0, one in voltage mode leaving its control group; a row tripping
one with a standby automaton or frozen at a reactive limit is reported `BATCH_UNSUPPORTED`. `set_contingency_hvdcs(mask)` takes both converter stations of an HVDC line out, the bus a
regulating one was the last to hold turning PQ; in DC, a line in AC emulation is reported `BATCH_UNSUPPORTED`.

.. warning::

    With an algorithm running outer loops among which a ShuntVoltageControl one, `compute()`
    raises if the mask names a shunt that regulates a voltage: its sections belong to that
    loop, which does not know of a row taking it out yet.

Topological actions
---------------------

A row can also carry a **topological action**, the same object the light environment plays
(:class:`lightsim2grid.lightEnv.TopoAction`, grid2op semantics), given as a grid2op action or
as a ``TopoAction``, one per row:

.. code-block:: python

    import grid2op
    from lightsim2grid import LightSimBackend
    from lightsim2grid.scenarioSweep import ScenarioSweep

    env = grid2op.make("l2rpn_case14_sandbox", backend=LightSimBackend())
    obs = env.reset()

    actions = [
        env.action_space({}),                                   # a plain row
        env.action_space({"set_line_status": [(3, -1)]}),       # line 3 off
        env.action_space({"set_bus": {"loads_id": [(0, -1)]}}), # load 0 off
        env.action_space({"set_bus": {"generators_id": [(1, -1)]}}),  # gen 1 off: its bus turns PQ
    ]
    sweep = ScenarioSweep(env)
    sweep.set_topo_actions(actions)
    sweep.compute()
    Vs = sweep.get_voltages()

Every action is checked against the grid when it is registered (the element exists, the
busbar exists, no contradiction) and an invalid one raises a ``ValueError`` naming the row.

A row plays:

- **disconnections**: a line or a trafo (``set_line_status -1``, or ``set_bus -1`` on one of
  its ends), a generator, a load or a storage unit (``set_bus -1``). A branch or a generator is
  disconnected exactly as the ``set_contingency_*`` masks do it -- the same admittance edit,
  the same PV -> PQ handling -- so a row is free to combine an action with injections and
  masks, including on the same element (see the warning below);
- **reconnections and moves**: an element put on a busbar (``set_bus`` to it), a branch
  reconnected (``set_line_status 1``, or ``set_bus`` on its ends). This is what creates a bus
  (a busbar nothing stood on, now used) or merges two (a busbar left empty).

The whole sweep still runs on **one symbolic analysis**. The solver labelling is built once
for the union of the buses any row uses, the admittance entries a row writes are reserved as
stored zeros before the base case is solved, and each row is then a set of value edits: the
coefficients of the branches it moves, the injections of the elements it moves, the PV pinning
of the buses whose generators it moves (a bus a generator lands on is held at the set-point,
a bus its last generator leaves is solved for), the share of the active power balancing a
unit that can join takes on the bus it lands on (a slot reserved there), and the masking of
the buses of the union
it does not use, exactly as ``handle_disconnected_grid`` masks a stranded bus. A row that
leaves an element alone on a busbar (an island of one bus) strands it, wherever that busbar
is: without ``handle_disconnected_grid`` the row is ``NOT_SIMULATED``, as for a contingency
that strands a bus; with it, the bus is masked and the element's injection left out. A busbar
the row leaves with no element at all (a merge), or does not use, strands nothing: it is
masked, and the row solved, in either mode.

A row can move an element whose voltage a generator, a storage unit, a converter station or an SVC regulates
(:ref:`regulated-element`), or move a generator that regulates another element: in that row, the unit regulates the
bus its element is on, alone or with the units that regulate the same bus, as in a one-off solve. An element the row
disconnects, by its action or by a ``set_contingency_*`` mask, suspends the voltage control for the row.
``compute`` raises an error naming the row when it cannot do it: the row moves a voltage control with an algorithm
that runs outer loops, with ``keep_jacobian`` or on a grid with ``set_hold_frozen_regulators``; it gives one bus two
set-points; or it lets a control that the base grid suspends regulate again. The DC algorithm regulates no voltage,
and refuses none of this.

On a grid loaded with its switches (:ref:`detailed-topology`), a row opens the breakers of what it disconnects,
those of its masks then those of its action, and what this leaves on no bus is disconnected too (see
:ref:`Security analysis <sa_switches>`, with what is not supported; so is an action whose breakers, once closed,
connect more than it says). ``get_row_disconnected_branches`` lists these branches with the others.

.. _ss_contingency_wins:

.. warning::

    **The contingency wins.** Where a row's ``set_contingency_*`` mask and its action name the
    same element, the element stays **out**, whatever the action says of it, and the rest of the
    action applies:

    - an action reconnecting a line the row's mask opens leaves it open;
    - an action moving to another busbar a load, a generator, a storage unit or a branch end the
      mask trips leaves it disconnected (the other elements it moves do move);
    - an action disconnecting an element the mask already trips changes nothing more.

    The mask is the contingency, the action what is played after it: a remedial action does not
    repair what the contingency tripped. This is what OpenLoadFlow's security analysis does with
    its operator strategies, and what
    :ref:`the remedial actions of a ContingencyAnalysis <ca_remedial_actions>` rely on.

    Until version 1.4.0 ``compute`` refused such a row. A code that registered both on purpose
    to have the action win must now apply the action to the grid before building the sweep.

.. _ss_angle_reference:

.. note::

    **The angle reference.** With actions, the sweep picks the bus its angles are measured
    from the way ``handle_disconnected_grid`` does (see :ref:`sa_reference_slack`): the one
    forced on the grid, or else, among every bus, one the fewest rows strand, the grid's own
    angle reference first. A one-off ``ac_pf`` takes the grid's angle reference
    (``LSGrid.get_angle_ref_bus``). The two differ only when nothing is forced and a row strands
    the grid's reference (with ``handle_disconnected_grid``; without it, such a row is
    ``NOT_SIMULATED`` and moves nothing): a row then agrees with ``ac_pf`` **up to a rotation**
    -- every angle shifted by the same amount, the moduli, the angle differences and the flows
    unchanged. That is a valid solution, not an error. To compare the angles directly, force the
    reference on the grid before building the sweep (it works on a copy of the grid); a row
    stranding it is then ``NOT_SIMULATED``:

    .. code-block:: python

        grid.set_angle_ref_bus(bus_id)
        sweep = ScenarioSweepCPP(grid)
        ...
        sweep.get_angle_ref_bus()              # the bus every row's angles are measured from

.. warning::

    Refused by ``compute`` for now: reactivating a generator on the angle reference bus, a
    generator that regulates a remote bus or whose bus a control group holds, a storage unit
    that regulates voltage; a branch with one end open in the base grid
    put back on (taking it out works); ``keep_jacobian`` on a batch that moves or reactivates a
    generator; and the DC algorithm. See the TODO section of the changelog.
    ``compute_physical_violations`` follows the row: a generator the row moves or reactivates
    is checked on the bus the row gives it.

Per-row results
--------------------------

Besides the voltages, the C++ object (`ScenarioSweepCPP`, or `sweep.computer` from the
Python wrapper) reports, for every row of the last `compute()`:

- `compute_branch_results()`: active and reactive power at both ends of every branch, as
  an array of shape `(n_simul, n_branch, 4)` -- `P` and `Q` at side 1, then at side 2, in
  MW and MVAr, branches numbered lines then transformers like `get_flows`. They are what
  `get_line_res1/2` and `get_trafo_res1/2` would read after solving that row's topology
  on its own. A branch the row disconnects reads 0, and so does a row that did not
  converge. In DC, `Q` is 0 and side 2 carries the opposite of side 1.
- `get_Ybus(row)` (AC) / `get_dcYbus(row)` (DC): the admittance matrix that row was
  solved with, in grid bus numbering like `LSGrid.get_Ybus` (`solver_numbering=True` for
  the solver one). An entry only the disconnected branches contributed to is removed from
  the pattern rather than stored as an explicit zero.
- `get_row_solve_times()` / `get_row_nb_iter()`: what the algorithm reported for each
  row's solve, 0 for a row that never reached it.
- `get_gen_results()`, once `compute_gen_results = True` was set before `compute()`: the
  active and reactive output of every generator, shape `(n_simul, n_gen, 2)`, MW and
  MVAr. The rules are the ones `get_gen_res` follows after a single powerflow: the
  setpoint plus the generator's share of the distributed slack (re-weighted without the
  participants the row disconnects); for Q, the setpoint of a machine that does not
  regulate, the solver's own value for a controller it solved (a remote voltage control
  group), or a share of its bus' reactive residual proportional to each machine's reactive
  range. A generator the row disconnects reads 0. In DC, Q is 0.

With `set_topo_actions`, the branch and generator results follow the row's action: an
element it moves, reconnects or reactivates is reported on the buses the row gives it.

`compute_branch_results`, `get_gen_results`, `get_row_solve_times` and `get_row_nb_iter`
exist on every batch class (`TimeSeriesCPP`, `InjectionSweepCPP`, `ContingencyAnalysisCPP` too); `get_Ybus` /
`get_dcYbus` only where the topology varies per row (`ScenarioSweepCPP`,
`ContingencyAnalysisCPP`).

.. code-block:: python

    computer = sweep.computer
    res = computer.compute_branch_results()   # (n_simul, n_branch, 4)
    p_or, q_or, p_ex, q_ex = res[..., 0], res[..., 1], res[..., 2], res[..., 3]
    ybus_row_3 = computer.get_Ybus(3)          # scipy.sparse, (total_bus, total_bus)

    computer.compute_gen_results = True        # before compute()
    computer.compute(v_init, max_iter, tol)
    gen = computer.get_gen_results()           # (n_simul, n_gen, 2): P, Q

Outside a batch, `LSGrid.get_gen_slack_shares()` gives each generator's share of the
distributed slack (`P = target_p + share * active_power_balancing`). The weights it reads are
the units' `slack_weight` (set by the loaders, `set_gen_slack_weight` or
`update_slack_weights`); `change_p_gen` does not update them.

.. _batch_outer_loops:

OpenLoadFlow's outer loops in a batch
---------------------------------------

With an algorithm that runs OpenLoadFlow's outer loops (``NROuter_KLU``, ``NROuter_SparseLU``,
..., described in :ref:`outer_loops`: the loops, their order, the data they read), every batch class (`TimeSeriesCPP`, `InjectionSweepCPP`, `ContingencyAnalysisCPP`,
`ScenarioSweepCPP`) solves each row with the grid's loops (`LSGrid.get_outer_loops`): a row
gets what `ac_pf` gets on the row's own grid -- the same voltages, flows (at the taps the
loops settled on) and generator output (at the targets `DistributedSlack` moved them to).
The loops restart from the grid's own state on every row, as OpenLoadFlow's security
analysis restarts each contingency -- but in a `TimeSeriesCPP`, whose rows are chained: there a
row starts from the previous row's voltages and equations (the buses its loops froze PQ, the
controllers they held, the SVCs they switched on, the hvdc regimes, the taps and sections),
and the loops undo what the new row does not call for; `DistributedSlack` restarts from the
row's own targets. (`resume_outer_state` on an ``NROuter_*`` algorithm does the same for a
sequence of `ac_pf`.) The whole batch still runs one symbolic analysis (one per thread). A batch built from a grid inherits its algorithm, and the Python
wrappers keep an ``NROuter_*`` one.

.. code-block:: python

    grid.change_algorithm("NROuter_KLU")      # the grid's loops: OpenLoadFlow's default list
    ca = ContingencyAnalysisCPP(grid)
    ca.add_all_n1()
    ca.compute(v_init, max_iter, tol)
    res = ca.get_outer_results()               # one OuterRowResult per row
    res[3].status, res[3].nb_outer_iterations, res[3].ratio_tap

`get_outer_results()` gives, per row, whether it converged (``converged``), how the loops
ended (``status``: a row they leave ``UNSTABLE`` or ``FAILED`` does not converge, but a row
whose Newton diverged reads ``STABLE`` too) and what they settled on where it differs from
the grid: the moved targets, the hvdc regimes, the tap positions and the shunt sections. The
units the loops held and the SVCs they switched on are listed with the status a solve of the
row's own grid publishes (see "What the loops leave behind" in :ref:`outer_loops`), by element
id: ``gen_voltage_control_status`` (and the same for the storage units, the SVCs and each side's
converter stations) holds ``AT_MIN_Q``, ``AT_MAX_Q`` or ``AT_TARGET_Q``, ``gen_slack_status`` (and
``storage_slack_status``) ``AT_LOWER_BOUND`` or ``AT_UPPER_BOUND``, ``svc_standby_status``
``ON_AT_LOW_SETPOINT`` or ``ON_AT_HIGH_SETPOINT``. What the row's input alone says
(``REGULATING``, ``SHARING``, ``IDLE``, ...) is not listed, nor the reactive limits in force.

.. code-block:: python

    held = {gen_id for gen_id, _ in res[3].gen_voltage_control_status}   # held at a limit
    parked = dict(res[3].gen_slack_status)                               # at a slack bound

With `keep_jacobian`, each row keeps the Jacobian of its last Newton solve, every decision
of the loops held: see :ref:`differentiable`.

`compute_physical_violations` reports, with any algorithm, what each loop would still do on
the row -- the loop's own trigger, checked on the row as it is (its machines, targets,
branches). After an outer-loop solve that converged, the loops have nothing left to report.

Many sweeps in a row
--------------------------

A sweep holds its own copy of the grid, taken at construction: changing the grid
afterwards (`change_p_gen`, `change_p_load`, ...) does not reach it. A scenario that
differs from the grid by its injections is therefore expressed through the sweep, not by
editing the grid and building a new sweep:

.. code-block:: python

    computer = ScenarioSweepCPP(grid)
    computer.set_contingency_lines(line_mask)       # the outages, once
    for scenario in scenarios:
        computer.modify_gen_p(scenario.gen_p)        # one row per simulation
        computer.modify_load_p(scenario.load_p)
        computer.modify_load_q(scenario.load_q)
        computer.compute(v_init, max_iter, tol)
        assert computer.base_case_was_reused()       # nothing rebuilt but the injections

What one `compute()` builds is kept for the next, and only what an input changed is
rebuilt:

- new injections (`modify_*`) keep everything: the admittance matrix, the base-case
  powerflow, the symbolic analysis of the Jacobian;
- new contingency masks (`set_contingency_*`) rebuild the base case (which branches each
  row disconnects is part of it) but keep what was read off the grid. A fixed outage
  list across scenarios is the fastest way to use one sweep.

Building a new sweep per scenario stays correct, only slower; it is what to do when the
grid itself changes (its parameters, its topology).

Threads and processes
--------------------------

`compute()` releases Python's GIL. Two ways to use several cores follow from that:

- a pool of Python threads, each running its own sweep (one object per thread: a sweep
  is not meant to be used by two threads at once). This works because the GIL is
  released for the whole solve;
- `nb_thread` on one sweep, which splits its rows over C++ threads. It defaults to 1.

In a caller that already runs one process per core, keep `nb_thread = 1`: more threads
than cores only adds contention. `nb_thread > 1` pays one symbolic analysis per thread,
so it is worth it for many rows rather than for a few.

Handling disconnected grids and limit violations
------------------------------------------------------

`ScenarioSweep` has the same `handle_disconnected_grid` mode and inline limit-violation
checking (`compute_limit_violations` / `violation_threshold` / `violation_rel_tol` /
`set_violation_increase_thresholds` / `get_violations` / `get_violations_n`) as `ContingencyAnalysis` -- see :doc:`security_analysis` for the full
description of what each does. Same names, same semantics, and both classes'
`get_violations` / `get_violations_n` return the same `LimitViolation` objects. That includes
the choice of the angle reference (:ref:`sa_reference_slack`), which can make the angles of a
row differ from a one-off ``ac_pf`` by a rotation (see :ref:`the angle reference <ss_angle_reference>`).

.. code-block:: python

    sweep = ScenarioSweep(env)
    sweep.compute_limit_violations = True  # see warning below: set this FIRST
    sweep.handle_disconnected_grid = True
    sweep.modify_load_p(load_p)
    sweep.set_contingency_lines(line_mask)
    sweep.compute()

    row_violations = sweep.get_violations()  # one list of LimitViolation per row
    n_violations = sweep.get_violations_n()  # violations of the shared pre-batch base case

    sa_res = sweep.run()  # PreContingencyResult / ContingencyResult / SecurityAnalysisResult,
                           # reusing lightsim2grid.contingencyAnalysis's dataclasses --
                           # contingency_name is always None here (no such concept on ScenarioSweep)

.. warning::

    Just like on `ContingencyAnalysis`, setting `compute_limit_violations` through the
    property **clears the whole object** -- registered injections, contingency masks,
    `handle_disconnected_grid`, everything, the same reset `clear()` performs. Set it
    *first*, before calling any `modify_*` / `set_contingency_*` setter or
    `handle_disconnected_grid`, or those calls will be silently wiped.

    Unlike `ContingencyAnalysis`, `ScenarioSweep` has no `(grid, compute_limit_violations)`
    constructor shortcut to dodge this ordering -- the property is the only way to set it.

.. note::

    There is deliberately **no** `converged` / `converged_n` on `ScenarioSweep` (unlike
    `ContingencyAnalysis`). A non-converged row's `get_violations()` entry already carries
    a single `LimitViolation` with `element_type == ViolationElementType.GRID` and
    `violation_type` `NOT_SIMULATED` (skipped before the solver ran, eg it splits the
    grid and `handle_disconnected_grid` is off), `BATCH_UNSUPPORTED` (the batch does not support what
    the row trips, see `get_batch_unsupported_reasons()`), `DIVERGENCE` (the solver ran but did not
    converge), or `UNREALISTIC_STATE` / `OUTER_LOOP_FAILED` / `SOLVER_FAILED` (it ran and failed
    for that reason, see :doc:`security_analysis`; an `UNREALISTIC_STATE` entry is followed by
    one `BUS` entry per bus outside the realistic band) -- a separate convergence flag would be
    redundant. If the shared pre-batch "n"
    powerflow itself diverges, that same sentinel is stamped into `get_violations_n()` and
    into every row of `get_violations()`, rather than leaving them as empty lists
    indistinguishable from "converged, nothing found".

A future release may add a "combine mode" axis (this row-aligned / zipped behavior vs. a
cartesian "every contingency x every injection profile") -- not yet available.

Detailed usage
--------------------------

.. automodule:: lightsim2grid.scenarioSweep
    :members:
    :autosummary:
    :exclude-members: LimitViolation, LimitViolationType, ViolationElementType

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
