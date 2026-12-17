# What the outer loops did, published per element

**Design note, not documentation. The list below is decided and comes in four parts (see
"Order of work"), all four implemented: part A, the fields filled from the solve alone (#338),
part B, the loops' end state on top of them (#341), part C, the batches, and part D, resuming
from the end state.** It is not part
of the built documentation (`docs/*.rst`): the user-facing description is in
`docs/network.rst` ("Where a solve left them") and `docs/outer_loops.rst` ("What the loops
leave behind").

Companion notes: `outer_loops_fixed_sparsity.md` (how the outer loops run, "Publishing the
results" and "Resuming the Newton" in particular) and `slack_handling_refactor.md`, whose
vocabulary the slack status below follows and whose out-of-scope list this note partly
answers ("at_min / at_max: the units parked at a limit").

## Why

After an `NROuter_*` solve, part of what the loops decided reaches the results and part does
not:

- published: the moved active targets (in `res_p_mw`), the reactive output of a unit held at
  a limit (in `res_q_mvar`), the tap positions and section counts (`res_ratio_tap_position`,
  `res_phase_tap_position`, `res_section_count`);
- not published: that a unit stopped regulating and at which limit, that a standby SVC was
  switched on and at which set-point, that a unit sharing the slack was parked at a bound, the
  regime of an hvdc line in AC emulation (applied to the flows inside `compute_results`, then
  dropped), the reactive limits a generator with a capability curve was held to.

What is not published can only be read off `OuterLoopStats::decisions` (a trace, meant for
diagnostics) or guessed by comparing results with limits. A third party that wants everything
a powerflow produced has no field to read. The same state is held in four other places, each
in its own form: the loops' own members, `OuterResumePoint` (clones of the loops), the
`get_outer_*` hooks of `BaseAlgo`, and `OuterRowResult` for the batches -- which has no
voltage-control state at all.

The goal: every element a loop can act on carries, next to its input, a result field saying
where the solve left it. Status fields, not booleans: a boolean "regulates" loses the limit a
unit is held at, which is what a reader -- and a resumed solve -- needs.

## What each loop leaves behind

At the end of a converged solve, read in the loops' code:

| loop | writes during the solve | still in place at the end | published today |
|---|---|---|---|
| DistributedSlack | the target P of generators and storage units (`move_*_target_p`), and with it the target Q of a non-regulating generator (its limits at the new P); the Newton's sharing weights (a unit parked at a bound gets 0) | the targets; which units sit at a bound | the targets, in `res_p_mw` / `res_q_mvar`; the bounds: no |
| ReactiveLimits | a bus switched PQ with its units' Q at a limit (`set_pq`, `Sbus`), or a group controller held at its limit (`VoltageControllerHold`); in robust mode, held at its target Q instead. Generators, storage units, VSC stations, SVCs | yes | the Q only |
| VoltageMonitoring | a standby SVC switched on (`StandbySvcControl::switch_on`) at its low or high standby set-point | yes | no |
| HvdcAcEmulationLimits | the regime of a line in AC emulation (`HvdcRegimeControl`) | yes | no |
| PhaseControl | the shift's control on, then off; the phase tap moved | the tap | yes |
| TransformerVoltageControl | the ratio control on, then off; the ratio tap moved; the generators of the regulated buses frozen while it controls | the tap -- the generators are released when it completes (`_release_generators`) | yes |
| ShuntVoltageControl | the control on, then off; sections switched | the sections | yes |

`reset_vm` / `lift_vm` only choose where the next solve starts its voltages: no state.

## The new result fields

| element | input (exists) | new result field |
|---|---|---|
| generator | `voltage_regulator_on` | `res_voltage_control_status` |
| | `can_participate_slack`, `slack_weight` | `res_slack_status` |
| | `min_q_mvar`, `max_q_mvar`, capability curve | `res_min_q_mvar`, `res_max_q_mvar` |
| storage unit | `voltage_regulator_on` | `res_voltage_control_status` |
| | `can_participate_slack`, `slack_weight` | `res_slack_status` |
| VSC converter station (each side of a line, on `ConverterStationInfo`) | `voltage_regulator_on` | `res_voltage_control_status` |
| SVC | `regulation_mode` | `res_voltage_control_status` |
| | `standby`, its thresholds and set-points | `res_standby_status` |
| | `b_min`, `b_max` | `res_min_q_mvar`, `res_max_q_mvar` |
| hvdc line | `status_droop` | `res_status_droop` |
| transformer | `ratio_tap_position`, `phase_tap_position` | none: `res_ratio_tap_position`, `res_phase_tap_position` exist |
| shunt | `section_count` | none: `res_section_count` exists |
| load, static generator, line | -- | none: no loop acts on them |

Thirteen stored vectors (a station counts once per side) and four enum types, each shared by
the elements that carry it (`HvdcDroopStatus` names the values of `res_status_droop`, an
integer as its input twin `status_droop` is). Results are not serialized (as `res_p_mw` is not): no binary
format change, no `GridDelta` change. Each field gets a vector getter next to the `Info`
field, as `res_p_mw` has: reading every element's `Info` from Python is too slow for a whole
grid.

### `VoltageControlStatus`

| value | meaning |
|---|---|
| `NOT_REGULATING` | the solve held no voltage with it: its input does not regulate, the voltage-control plan left it out, or it is disconnected |
| `REGULATING` | it held its (local or remote) voltage at the end of the solve |
| `AT_MIN_Q` | held at its lower reactive limit instead (ReactiveLimits) |
| `AT_MAX_Q` | held at its upper reactive limit |
| `AT_TARGET_Q` | held at its target Q by the robust mode, not at a limit |

Read off the solve, not off the input: `REGULATING` means the solve did hold a voltage with
it. ReactiveLimits decides per bus: every unit of a bus frozen through the PV path reads the
same status; the controllers of a remote group are held one by one, and each reads its own.
An SVC idle in standby is `NOT_REGULATING`; switched on, it is `REGULATING` or held at a limit
like any other unit. Without outer loops, `REGULATING` / `NOT_REGULATING` as the solve's
labelling has it.

### `SlackStatus`

| value | meaning |
|---|---|
| `NO_SHARE` | took no share of the imbalance: not able to join, a weight of 0, disconnected, or left out by the loop |
| `SHARING` | took its share |
| `AT_LOWER_BOUND` | parked at its lower bound by DistributedSlack |
| `AT_UPPER_BOUND` | parked at its upper bound |

The bound is the one the loop computes (`DistributedSlackLoop::_bound`): for a unit producing
at the start, `max(min_p, 0)`, for one consuming, `min(max_p, 0)`. A bound at 0 is not a
status of its own: which bound it was is read by comparing the unit's P with 0, and a separate
value would put "at min or at 0" tests everywhere the status is read.

Filled after every solve, whatever the algorithm, so that a third party reads one field.
Two layers:

- **The Newton's (or the algorithm's) own sharing**, read in `compute_results`: by weight for
  an algorithm that distributes the slack (`distributes_slack()`: `NR_*`, the fast-decoupled
  ones, the DC, and `NROuterDist_*`, whose `OuterLoopAlgo` forwards it to its Newton), every
  weighted unit `SHARING`; otherwise the units of the slack buses left without an active power
  equation (every slack bus for `NRSing_*`, the reference bus for `NROuter_*`'s Newton and
  Gauss-Seidel).
- **What DistributedSlack changes on top**, reported with its end state (part B). It removes
  and adds: around a distributed-slack Newton (`NROuterDist_*`) the units it parks go from
  `SHARING` to `AT_LOWER_BOUND` / `AT_UPPER_BOUND`; around a single-slack Newton (`NROuter_*`),
  which shares on the reference bus alone, the units whose target it moved become `SHARING` and
  the ones it clamped `AT_*_BOUND`. The loop reports the set itself rather than `LSGrid`
  re-deriving it from the weights: with `run_without_participant` it distributes on the "can
  participate" units (#336), not the weighted ones. Both modes then end with the same statuses,
  as they end with the same P (`test_same_as_the_newton_distributed_slack`).

  One difference is kept: around `NROuter_*`, a solve whose mismatch stayed below
  `slack_bus_p_max_mismatch_mw` shared nothing, and the loop reports no `SHARING` -- the
  reference bus' units took the mismatch and read so. Around `NROuterDist_*` the Newton shared
  it on the loop's units whatever its size, and they read `SHARING`. A solve resumed from targets
  a sharing moved (a batch row from its "n" solve, `set_outer_resume_point`) is not that case:
  its units carry that share, and read `SHARING` (or the bound they were left at) in both modes.

  Without a DistributedSlack loop in the solve, the Newton of `NROuterDist_*` shares on the
  reference bus alone (no unit was handed to it): part A's reading by weight said `SHARING` for
  units that took nothing. `OuterLoopAlgo` reports them `NO_SHARE` (every unit off the
  reference bus), so both families read as `NROuter_*` there.

The names follow `slack_handling_refactor.md` (no "participant"): once loads and static
generators can join the slack, they get the field too.

### `StandbyStatus` (SVC)

| value | meaning |
|---|---|
| `NO_STANDBY` | no standby automaton (`standby` off) |
| `IDLE` | in standby, not switched on (always, without the VoltageMonitoring loop) |
| `ON_AT_LOW_SETPOINT` | switched on below its low threshold, regulating at `standby_low_target_vm_pu` |
| `ON_AT_HIGH_SETPOINT` | switched on above its high threshold, at `standby_high_target_vm_pu` |

Independent of `res_voltage_control_status`: a monitor switched on can then be frozen at a
limit by ReactiveLimits, which the two fields together say.

### Reactive limits in force

`res_min_q_mvar` / `res_max_q_mvar`, MVar, the limits the solve held the unit to, filled
after every AC solve (the outer loops' own reading and the physical checks' then agree):

- a generator: its capability curve at the target P DistributedSlack moved it to
  (`gen_limits_at_outer_target`), its `min_q_mvar` / `max_q_mvar` otherwise (the limits at its
  input target, as ReactiveLimits reads them). Stored rather than derived: the moved
  target is not a published field (`res_p_mw` adds the reference bus' residual to it for the
  units there);
- an SVC: `b_min + b0` / `b_max + b0` times the square of its own bus' solved voltage: the
  range of the `res_q_mvar` it publishes, which includes the output of its `b0` shunt. The
  ReactiveLimits loop and the physical check (`BusQCheck`) work on the regulating part alone,
  `b0` (a shunt in `Ybus`) out of both the reactive power and the range: the same verdicts,
  both sides shifted by the same amount.

Storage units and converter stations have fixed limits: nothing to add. A converter station
with a capability curve would need them (its P in AC emulation comes out of the solve), if
such curves are ever modelled.

### `res_status_droop`

The regime the solve published the line's flows in. For a line whose angle droop is in force,
the input's encoding: 0 linear (AC emulation), +1 saturated at `pmax_1to2_mw`, -1 saturated at
`pmax_2to1_mw`; without the loop, the input's. `NO_DROOP` (2) for a line whose droop set no
flow -- off in the input, baked by an outer loop (`ac_emulation_frozen`), half-open (which
drops the droop, #337) or disconnected: its flows are its fixed set-point, whatever its
`status_droop` says.

## Derived, not stored

| quantity | from |
|---|---|
| a boolean "regulates" | `res_voltage_control_status == REGULATING` |
| an SVC's regulation mode after the solve | `res_standby_status` and `res_voltage_control_status` |
| the set-point a switched-on SVC regulates at | `res_standby_status` and `standby_low/high_target_vm_pu` |
| the P bound a parked unit sits at | `res_slack_status` and the rule above |
| which limit a unit is held at | `res_voltage_control_status` |

Python properties where the `Info` holds every input, grid getters computing the vector on
demand otherwise. Nothing of it is stored.

## Considered and left out

- **The target P after DistributedSlack as a field.** Not a quantity of its own: `res_p_mw`
  is that target plus the unit's share of its bus' residual, non-zero only at the reference
  bus after an `NROuter_*` solve. The algorithm keeps the moved targets (`OuterEndState`'s
  `gen_target_p`) for a resumed solve; publishing them is a getter, not a field.
- **A per-unit "slack part" of `res_p_mw`.** The residual is a bus quantity; split over units
  it is only one term of `res_p_mw`. A per-bus residual vector is a separate, optional output.
- **"Parked at 0" values in `SlackStatus`.** See above.
- **Status fields for taps and shunts** (at the lowest / highest tap, within the deadband).
  Derivable from the result positions, the ranges and the solved voltages: getters if wanted.
- **`res_ratio` / `res_shift_rad`.** The result taps and the tap tables give them: getters.

## Rules

- **When filled.** By `compute_results`, for every solve that publishes results; cleared with
  the other results (`has_res`). Disconnected elements read `NOT_REGULATING`, `NO_SHARE`,
  their standby status as `IDLE` or `NO_STANDBY`, NaN limits. `NO_STANDBY` always means "no
  automaton": `set_svc_standby` keeps it so between two solves.
- **DC.** `res_slack_status` from the DC's own sharing; the limits NaN; every unit
  `NOT_REGULATING`: a DC solve holds no voltage, and `REGULATING` means the solve did.
- **Where the state comes from.** One `BaseAlgo` hook, `get_outer_end_state(OuterEndState &)`,
  which replaces `get_outer_hvdc_status`, `get_outer_phase_tap`, `get_outer_ratio_tap`,
  `get_outer_shunt_sections` and `get_outer_target_p`. `OuterLoopAlgo` fills the positions and
  targets it holds, then asks each loop that took part in the last solve
  (`BaseOuterLoop::end_state`, a protected `_end_state` hook) for its statuses. A status vector
  is empty when no loop wrote it, and holds `OuterEndState::KEEP` for an element no loop
  touched; `LSGrid::_compute_result_status` overlays what is set on part A's reading.
- **Two loops on one unit.** A hold wins: `REGULATING` (VoltageMonitoring switching an SVC on)
  never replaces an `AT_*_Q` (ReactiveLimits holding it), whichever of the two reports first.
- **Batches.** `OuterRowResult` carries the three statuses and the regime, listed -- as its
  other fields -- only where they differ from what the row's input alone gives
  (`REGULATING` / `NOT_REGULATING`, `SHARING` / `NO_SHARE`, `IDLE`, the input's regime).
  Not the reactive limits: dense in the generators, and a row's curve at its P is what the
  row already gives.
- **Cache flags.** None: these are results, no setter is added.
- **The units at a bound, in both of DistributedSlack's modes.** Around a distributed-slack
  Newton (`NROuterDist_*`) the loop records the units it parks (`parked_`, weight 0 in the
  Newton). Around a single-slack Newton (`NROuter_*`) it does not: `distribute` clamps them,
  the moved targets are published, and which units sat at a bound (its local `saturated`) is
  dropped. The loop keeps one per-unit "at a bound, which side" vector, filled in both modes,
  and `res_slack_status` is read off it.
- **`DistributedSlackLoop::parked_units()`** stays, deprecated in its doc comment (C++ only:
  it has no binding and no page) with a `[DEPRECATED]` changelog entry: an external batch
  solver reads it (gpusim2grid's outer loops). It is re-implemented on the vector above, so it
  lists the units at a bound in both modes, the single-slack one included, where it listed none.
  Its replacement is `res_slack_status` (`AT_LOWER_BOUND` / `AT_UPPER_BOUND`), or a batch row's
  `OuterRowResult` list.

## Resuming from them

A loop's resumed state is exactly this list, plus the tap positions and section counts
already published and the moved targets the algorithm keeps: ReactiveLimits re-freezes its
units at the limit the status names (at the limit for the new P), VoltageMonitoring switches
its SVCs back on, HvdcAcEmulationLimits restores its regimes, DistributedSlack parks the same
units. `OuterResumePoint` becomes plain element-keyed data instead of clones of the loops, so
it no longer depends on the solver bus labelling, and can be copied and saved.

The pair "input regulates, status `AT_*_Q`" tells a unit a loop froze -- which may be released
-- from one the user set to not regulate, which is never released: no separate initial-state
input is needed.

A unit's `res_*` read back as the start of a solve is part D of this design, not part of
parts A to C (see "Order of work").

## Order of work

Four parts, each its own pull request with its changelog entry. Parts A to C publish the
state, part D resumes from it.

- **Part A -- the fields** (#338, implemented), filled from the solve alone: the four enums
  and their bindings; the vectors, their `Info` fields and getters; `compute_results` filling
  them for every algorithm, without outer loops (no `BaseAlgo` change). Around an outer loop
  the fields read the inner Newton.
- **Part B -- the loops' end state** (implemented). The `BaseAlgo` hook (with its plugin obligations), each
  loop reporting its end state, `compute_results` reading it, `parked_units()` deprecated and
  re-implemented on it; the user page (`docs/outer_loops.rst`: "what the loops leave
  behind"). For the slack status in particular:
  - the hook carries the DistributedSlack loop's per-unit result -- `SHARING`,
    `AT_LOWER_BOUND` or `AT_UPPER_BOUND` -- on top of the Newton's own sharing (see
    `SlackStatus`), so that `NROuter_*` with DistributedSlack and `NROuterDist_*` end with the
    same statuses, as they end with the same P;
  - ReactiveLimits' frozen units read `AT_MIN_Q` / `AT_MAX_Q` (`AT_TARGET_Q` in the robust
    mode), VoltageMonitoring's switched-on SVCs `REGULATING` and `ON_AT_*_SETPOINT`;
  - three tests in `test_result_status.py` pin part A's reading and change with part B, then
    get renamed: `test_single_slack_outer_loops_read_the_newton_until_part_b` (the units the
    loop moved `SHARING`, as around `NROuterDist_*`, not the reference bus' unit alone),
    `test_frozen_unit_reads_the_newton_until_part_b` (`AT_MAX_Q`, not `REGULATING`) and
    `test_switched_on_svc_reads_the_newton_until_part_b` (`REGULATING` and
    `ON_AT_HIGH_SETPOINT`, not `NOT_REGULATING` and `IDLE`) -- now
    `test_single_slack_outer_loops_read_the_loop`, `test_frozen_unit_reads_its_limit` and
    `test_switched_on_svc_reads_the_loop`;
  - the "until part B" notes go: the six `DocIterator` entries of `help_fun_msg.cpp` and the
    comments of the three enums in `ResultStatus.hpp`.
- **Part C -- the batches** (implemented): `OuterRowResult`, its binding and the batch wrappers.
- **Part D -- resume from the state** (implemented). Each loop's resume reads the element-keyed state
  instead of its own clone; `OuterResumePoint` becomes plain data; the clones, `_take_loops`
  and the per-loop re-keying by grid bus go. `OuterResumePoint` keeps its name (no `[BREAKING]`
  entry); its `loop_names` property, read off the clones today, is read off the loop list
  instead. Checked against the resume tests already there
  (`test_outer_resume_point`, `test_backend_outer_loops_persistence`, `test_outer_batch`),
  which must pass unchanged.

  As done: the loops read the state through `OuterContext::resumed`, the algorithm's own last
  solve's read at the start of the next one (before its controls are reset), a point's from the
  point. One thing the published statuses do not say had to be added, unpublished:
  `OuterEndState::robust_holds`, the controllers the robust mode stopped and the side of the
  realistic band their bus was on (`AT_TARGET_Q` loses the side, an SVC's or a station's
  `AT_*_Q` that the robust mode did it). The C++ `OuterResumePoint::loops` is gone, a
  `[BREAKING] (C++)` entry for an external batch solver that read the loops off it
  (`LS2G_HAS_OUTER_RESUME_POINT_STATE` tells the new layout); the Python API is unchanged.

## Cost estimate

Diff lines (added + removed), estimated by reading the code, not by writing it: plus or minus
half.

| | C++ (core, bindings) | Python (package) | Tests | Docs + changelog | total |
|---|---|---|---|---|---|
| parts A to C | 950-1650 | 50-150 | 600-1000 | 150-250 | 1750-3050 |
| part D | 500-800 | -- | 200-400 | ~50 | 750-1250 |
| **total** | **1450-2450** | **50-150** | **800-1400** | **200-300** | **2500-4300** |

What the numbers rest on:

- **A result field** costs storage, an `Info` field, a binding, a docstring and the getter:
  about 20 to 30 lines, for thirteen vectors (~260-390). The three enums and their bindings:
  ~60-120.
- **The hook** replaces five forwarding methods through `BaseAlgo`, `AlgorithmSelector`,
  `OuterLoopAlgo`, `NROuterInner`, `LSGrid` and the two batch bases: ~150-250.
- **The loops reporting their end state**: ReactiveLimits per bus projected onto its units,
  DistributedSlack's bounds, VoltageMonitoring's set-points; the hvdc regimes are there
  already: ~150-250.
- **Filling for every algorithm**: the voltage status from the solve's labelling and
  controller list, the slack status per algorithm family, the limits read at the target P:
  the part of `compute_results` that is new, ~230-430.
- **Batches**: `OuterRowResult`, its binding and the batch wrappers: ~100-200 C++, the Python
  side in the Python column.
- **Part D** removes about as much as it adds: the clones, `_take_loops`,
  `_apply_carried_positions` and the `carried_*` members of `OuterLoopAlgo`, ReactiveLimits'
  carried state by grid bus, DistributedSlack's resume reading its own clone (`_keep_parked`
  reads `res_slack_status`; `parked_units()` stays, deprecated); the loops then keep
  less state of their own where the controls already hold it (VoltageMonitoring's switched-on
  SVCs, HvdcAcEmulationLimits' regimes).
- **Tests**: per loop, the status it leaves on a case that triggers it; the statuses after
  each algorithm family without loops; the limits read on a curve; the batches' sparse lists.

## Decided points

The points left open when the list was decided, and their answers.

1. **Batches and the limits.** Not published per row: `OuterRowResult` carries the statuses
   and the regime only.
2. **`DistributedSlackLoop::parked_units`.** Kept, deprecated, re-implemented on the new
   per-unit state (see "Rules"). Not removed with part D.
3. **`OuterResumePoint` in the Python API.** Kept under its name, as plain data with part D:
   no `[BREAKING]` entry.
4. **The voltage-control status after a DC solve.** Every unit `NOT_REGULATING`.
