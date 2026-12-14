# Refactoring the slack handling

**Design note, not documentation. The model below is decided; none of it is implemented
yet**, except what "Pieces already in place" says. It is not part of the built
documentation (`docs/*.rst`): the user-facing page describing the model is one of the
deliverables (see "Documentation"). The matching entry is in `CHANGELOG.rst`'s `[TODO]`
("The Newton-Raphson conflates two different things under one flag").

`slack_model_prototype.py`, next to this note, is a standalone NumPy Newton (pandapower's
case14 for `Ybus` / `Sbus`, nothing from lightsim2grid) written on the model below. It
checks the claims of "The model" numerically: the textbook slack as a special case, the
angle reference on a bus with nothing on it, the reference with θ and Q fixed, a load
taking a share, and every generator tripped in turn inside one reserved sparsity pattern.

## Why

### One set, too many roles

The grid holds one set of "slack" units (`SlackParticipation::slackbus_`, with `weight_`),
and being in it means several things at once:

1. **the angle reference**, a property of a *bus*: its angle is the datum. One per island;
2. **closing the active balance**: a share of the imbalance (losses included), by weight;
3. **voltage**, indirectly: a slack bus is left out of the pv / pq split (`fillpv` skips
   it), and a slack generator is never "pseudo off".

Each algorithm reads the set its own way:

| algorithm | `slack_ids(0)` | the other slack buses | weights |
|---|---|---|---|
| `NR_*` (`MultiSlack`) | P equation + `slack_absorbed` share | theta + P equation + share | shared by `slack_absorbed` |
| `NRSing_*` | P-free, angle fixed | **P-free, angle fixed** too | ignored |
| `NROuter_*` | P-free (single-slack Newton) | PV, with their P equation | the loop shares on the "can participate" units |
| FDPF | P-free | PV (`retrieve_pv_with_slack`) | shared when there is more than one slack |
| Gauss-Seidel | P-free | PV | ignored |
| DC | removed (reference) | PV | the imbalance is spread by weight |

The units the set could not hold got a second flag, "can participate in the slack"
(`can_participate_weight_`), which itself has two meanings: for the bake, a unit left out
of the slack only because it sat at an active limit; for `olf_rules` and the outer loop,
every real participant, kept out of the set *by construction* because the set had to hold
a single generator standing for OpenLoadFlow's slack bus. That second meaning exists only
because the angle reference has to be a unit's bus.

### What it causes

1. **`NROuter_*` lost P equations** (fixed, see "Pieces already in place").
2. **The rejoin rule fires too widely.** `change_p_*`, a reconnection and `update_topo`
   call `rejoin_slackbus_if_able`, right for the bake's meaning, wrong for the outer
   loop's: on an `olf_rules` grid, every unit whose set-point is touched joins the slack
   set, and with `NR_*` the dispatch then depends on which set-points were changed before.
3. **The reference moves.** `_slack_bus_id_me` lists the slack buses in generator order,
   then storage: a unit with a lower id joining the set becomes `slack_ids(0)`.
4. **No reference without a unit.** OpenLoadFlow's slack bus is a bus, which may carry no
   generator; `olf_rules` picks a generator as a proxy.
5. **Only voltage sources can take a share**: a load cannot.
6. ~~**The reference is not saved**~~: no longer true. `_forced_ref_slack_bus_id` and
   `dc_slack_on_can_participate_` are among the grid settings `get_state` keeps, so a copy, a
   pickle and the binary format carry them (regression baseline 7 pins it). `angle_ref_bus`
   must stay saved the same way.
7. **One physical situation, three answers.** With a single slack unit, tripping it:
   `NR_*` solved one-off fails (`InfiniteValue`: the weights sum to zero and are divided
   by it); `NRSing_*` solved one-off, and any batch row doing the same, converge with the
   whole imbalance injected at the reference bus, where nothing is connected any more
   (`_slack_bus_id_me` keeps a slack bus whose units are off; `_row_slack_weights` puts
   the share back on the reference when no participant is left). Nothing flags it, not
   even with `compute_physical_violations`.
8. ~~**A batch row that strands the reference is not simulated**, and the candidates for the
   reference are only the slack buses~~ (fixed by step 3a: every bus is a candidate, see
   "Pieces already in place"; a row stranding the reference the batch keeps still is).
9. **"Can participate" is not what the caller said.** It should be a property of the problem,
   "this unit may have a non-zero slack weight", set by the loader or the user and never
   changed by a solve. It is forced on every slack unit instead (`SlackParticipation::add`,
   and `set_can_participate` whatever `flags` says of them), and rewritten by `leave` /
   `rejoin_if_able`: the bake keeps in it which units were in the slack set. A reader can
   therefore not tell a unit the caller flagged from one flagged only because it is the
   slack. The `DistributedSlack` loop worked around it by leaving out every unit on the slack
   bus when none stood elsewhere, and failed on a mismatch those units could take (#336,
   fixed, see "Pieces already in place"). The fix counts the flag as given, so a unit
   flagged only because it is the slack now takes part too: with `run_without_participant`,
   a grid OpenLoadFlow has no participant on (#269, or `olf_rules`' fallback slack) converges
   where OpenLoadFlow fails, unless that unit is at a limit. `can_join_slack` fixes both.

## The model

Three roles, independent of each other:

| role | belongs to | what it is |
|---|---|---|
| **angle reference** | one bus per island: `angle_ref_bus` | its angle is fixed: it removes one theta unknown. Pure gauge: flows depend on angle differences only, so this is a choice of origin, not a physical constraint |
| **active power balancing** | units that `can_join_slack`, with a `slack_weight` | one scalar unknown α per island, `active_power_balancing`, shared by weight: every bus keeps its P equation, `P_i(V) - P_spec_i - w_i α = 0`, `w_i` the normalised sum of the weights of the units on bus `i` |
| **voltage role** | a bus | PV (\|V\| fixed, Q free) or PQ. Decided by the voltage-control plan alone; the slack has no say in it |

Unknowns: theta at every bus but `angle_ref_bus`, \|V\| at the PQ buses, α. Equations: P at
every bus (`angle_ref_bus` included), Q at the PQ buses. The count matches.

- **The textbook slack bus** (theta and \|V\| fixed, P and Q free) is the three roles on
  one bus: angle reference, PV, and `w = e_ref`. α then appears in that bus's P equation
  only, a trivial 1x1 pivot; eliminating the pair gives the classic "no P equation at the
  slack". That elimination is all a single-slack Newton is.
- **The reference needs no unit.** With α it is a gauge on any bus, a load bus or an empty
  one included; moving it rotates the solution and changes nothing else.
- **The reference may be PQ** (theta and Q fixed, \|V\| free): the reactive balance is
  closed by any PV bus of the island, not specifically by the reference.
- **A unit that can join says nothing about voltage**: a load taking a share stays PQ.

### When nothing can take α

If no connected unit of the main component can join the slack with a positive weight, α
goes to `angle_ref_bus`, where it is reported as **`active_power_mismatch`** (OpenLoadFlow's
`slackBusActivePowerMismatch`): power the grid model cannot account for. In the Newton it is
the weights set to `e_ref`: values only, no change of pattern.

- If `|active_power_mismatch| <= max_active_power_mismatch_mw` (default 0), the solve is a
  success.
- Otherwise it is a **new outcome, not a divergence**: the Newton converged, the voltages
  are a valid solution, the balance is not met. `ErrorType.ActivePowerUnbalanced` for a
  single solve, a `LimitViolationType` of the same name for a batch row. A user who
  knows the mismatch is of the order of the solver tolerance raises the threshold.

This replaces cause 7 above: the three answers become one, and explicit.

### Several fixed-phasor buses: explicit opt-in

Several buses with theta and \|V\| fixed, P and Q free (several pandapower `ext_grid`s,
infinite buses) is a different model, not a variant of the slack: each extra fixed angle
removes a P equation, and the balance is closed by those buses' free P, with no α. It stays
available, as an explicit opt-in (what `NRSing_*` with several slack units does today,
checked against `pp.runpp` by `test_multi_slack.py`). It is the same mechanism several
islands will need (each island its own fixed bus), so the two are to be designed together;
see "Out of scope".

## Vocabulary

| new | meaning | replaces |
|---|---|---|
| `angle_ref_bus` | the bus whose angle is fixed | "reference slack", "ref slack bus", `slack_ids(0)` in user-facing text, `set_reference_slack_bus` |
| `can_join_slack` | structural: this unit's `slack_weight` may be non-zero. `True` with a weight of 0 reserves its place (in a batch, the sparsity slot of α's column) and takes no share | "slack bus" as a tag on a unit, `slackbus_`, "can participate" (`can_participate_weight_`), `add_gen_slackbus` |
| `slack_weight` | the unit's raw weight, finite and `>= 0`; kept when `can_join_slack` is switched off, so switching it back loses nothing | `weight_`, `can_participate_weight_` |
| `active_power_balancing` | α: the total the units that joined absorbed (losses plus set-point imbalance), MW, generator convention | `slack_absorbed` in user-facing text (the C++ member may keep its name) |
| `active_power_mismatch` | the part of α left on `angle_ref_bus` because no unit could take it | the leftover of a reference without a unit, the phantom injection |
| `max_active_power_mismatch_mw` | what `active_power_mismatch` may reach before the solve is `ActivePowerUnbalanced` | -- |
| `prebalance_active_power` | sharing, within the units' bounds, the part of the imbalance known before a solve (what a row takes out) | `redistribute_slack` (batch option), `redistribute_active_power` |
| `target_p_mw` / `res_p_mw` | input / output of every element that can join: `res_p_mw` includes its share of α | -- (loads and sgens already have both) |

"Slack" stays only where it names the role itself (`can_join_slack`, `slack_weight`). No
"reference slack", no "slack participant", no "slack bus" for a unit.

## Rules

### Who can join, and within which bounds

- Generators, loads, storage units and static generators. Nothing else for now. All four
  derive from `OneSideContainer_PQ`, but so do shunts, SVCs and converter stations: the
  participation is a `SlackParticipation` member the four leaves opt into (as generators
  and storage units do today), not a property of the base class.
- A load joining follows the generators' rules: within `[min_p, max_p]`, and a share
  never makes it cross 0 MW. In load convention, `res_p_mw = target_p_mw - share`.
- `check_grid` refuses a negative or non-finite `slack_weight` on a unit that can join.
- `can_join_slack` is a property of the problem: written by the caller (a loader, the user)
  only. Nothing a solve, an outer loop, the bake or the unit's other roles does changes it: no
  unit carries it because it is on `angle_ref_bus`, none loses it at a limit. A unit at a
  bound is *held* there instead (`slack_status`, `AT_LOWER_BOUND` / `AT_UPPER_BOUND`: the
  existing `SlackStatus` enum, as an input): what the bake and the redistribution pre-pass
  leave on the grid, released when the caller moves its set-point strictly inside its range
  or reconnects it there. A unit the `DistributedSlack` loop parks stays the loop's state
  (`DistributedSlackLoop::parked_`).
- A unit that can join takes part wherever it sits, on `angle_ref_bus` included.

### `angle_ref_bus`

- **Kept** while the bus is connected and in the main component. Nothing else moves it: a
  unit joining or leaving, a weight changing, a set-point changing.
- **Re-chosen** only when that bus leaves (a topological change empties or disconnects it,
  `consider_only_main_component` cuts it off). The rule, deterministic: the most meshed bus
  among the highest nominal voltages (OpenLoadFlow's `MostMeshedSlackBusSelector`); on a tie,
  the largest total `max_p` of the connected generators on it; then the lowest bus id.
- **Set by the user** at will, to any bus of the grid.
- **Saved** in `get_state` / `set_state` and the binary format, and **published** with the
  results: the bus, and whether it is the user's choice or the rule's.
- **Fixed for a batch.** A row that strands it stays `NOT_SIMULATED`, with the
  one-at-a-time fallback as today.
- In a batch, the candidates are every bus, not only the buses of units that can join.

### Voltage

- `can_join_slack` and `slack_weight` say nothing about voltage. The pv / pq split no
  longer reads anything about the slack (`fillpv` stops skipping slack buses); the
  reference is a plain PV or PQ bus without its theta unknown, and the special case
  `free_vm_slack_buses` disappears.
- `is_pseudo_off` no longer reads the slack: with `turnedoff_no_pv`, a unit that can join
  at 0 MW is pseudo off like any other. **Breaking** behaviour change. Removing pseudo-off
  altogether is a follow-up (see "Out of scope").

### Cache invalidation (`AlgoControl`)

| change | effect on the solve | flag |
|---|---|---|
| `can_join_slack` | pattern: a slot in α's column | `tell_slack_participate_changed` |
| `slack_weight` | values only | `tell_slack_weight_changed` |
| `angle_ref_bus` | pattern: which theta column goes | a slack-pattern flag (today the same as the first row) |

None of them touches the pv / pq split any more. Today `tell_slack_participate_changed`
also rebuilds the split because `fillpv` reads the slack set; that coupling goes, and so
does the cost it carries.

### Algorithms

- **`NR_*`**: every unit that can join enters through the participant path that
  `NROuterDist_*` already uses (`MultiSlack::set_slack_participant_buses`): its bus stays an
  ordinary pv / pq bus, its weight a value in α's column. `MultiSlack`'s own slack list
  shrinks to `angle_ref_bus`.
- **`NRSing_*`**: α on `angle_ref_bus` only (`w = e_ref`), eliminated. No unit that can
  join on that bus: `active_power_mismatch` as above. With the fixed-phasor opt-in, today's
  behaviour with several slack units.
- **FDPF, Gauss-Seidel, DC** keep their capabilities (FDPF and DC distribute by weight
  today, Gauss-Seidel does not), on the same inputs; DC's α is `-sum(P_spec)` directly.
- **Batch**: always the α form, since a row may take the weight off `angle_ref_bus`; one
  more row and column. A unit a row trips gets weight 0 in that row (values only); the
  bus it pinned goes PQ through the switchable-Vm slots, as today.
- **Plugins**: `BaseAlgo::compute_pf` keeps its signature. Its meaning changes:
  `slack_ids(0)` is `angle_ref_bus` and may carry weight 0; the other entries are the buses
  with a positive weight. `docs/solver_plugin.rst`, the three example plugins and a
  `[BREAKING] (C++ / plugins)` entry, per CLAUDE.md.

### `prebalance_active_power`

The batch's `redistribute_slack` pre-pass, renamed, and made one generic function that the
`DistributedSlack` outer loop calls too (`slack_redistribution::distribute` is already
shared by both; the function becomes that, under its new name, with the bake-only inputs
removed). What it reads changes with the model (`can_join_slack`, `slack_weight`, the
bounds). Its handling of units at a limit is the at_min / at_max question, out of scope.

### Loaders

| source | units that can join | `angle_ref_bus` |
|---|---|---|
| pandapower | the `ext_grid` units (and the `gen`s with `slack=True`) | the `ext_grid` bus |
| MATPOWER | the generators of the REF bus | the REF bus |
| pypowsybl / iidm | OpenLoadFlow's participants (`olf_rules`) | OpenLoadFlow's slack bus (the network's `slackTerminal` extension, which OpenLoadFlow reads first, or the selection rule above) |
| PowerModels | the generators of the reference bus | the reference bus |

The `olf_rules` proxy generator disappears.

## In scope

1. The three roles and the vocabulary above, in the C++ core, the bindings and Python.
2. `can_join_slack` / `slack_weight` on generators, loads, storage units and sgens.
3. `angle_ref_bus`: its rules, its saving and its publication.
4. `active_power_balancing`, `active_power_mismatch`, `max_active_power_mismatch_mw`,
   `ActivePowerUnbalanced`.
5. The Newton on the participant path; `free_vm_slack_buses` removed.
6. `is_pseudo_off` decoupled from the slack.
7. The cache flags as above.
8. The bake-only state removed: `can_participate_overshoot_mw_`, `leave` /
   `rejoin_if_able`, `dc_slack_on_can_participate_`, the second meaning of "can
   participate", and the flag forced on slack units (cause 9). The bake itself keeps working
   on the new model until its deprecation.
9. `prebalance_active_power` as one function, used by the batch and the loop.
10. The loaders' defaults; `LightSimBackend`.
11. The user-facing page and the docs below.
12. A breaking change of the binary format and of the pickled state (both are versioned;
    no compatibility with earlier versions).

## Out of scope

Each of these needs, **before the implementation starts**, a feature request: a GitHub
issue when a user can meet it, a dev note when it is internal.

| item | where |
|---|---|
| Several islands solved at once (one `angle_ref_bus`, α and mismatch per island), designed with the fixed-phasor opt-in | issue #344 |
| Moving `angle_ref_bus` per row in a batch (the reference as a row, `sum(c_k theta_k) = 0`, with slots at a few candidates, chosen by value) | issue #345 |
| The angle held at `angle_ref_bus` (pandapower's `va_degree`) | issue #346 |
| Deprecating static generators (a view on non-regulating generators) | issue #347 |
| Deprecating the bake, once every bake rule has an outer-loop equivalent, batches included, and the cost of the outer loops is measured | issue #348 |
| Removing pseudo-off altogether (and `LightSimBackend`'s `turned_off_pv`) | issue #349 |
| at_min / at_max: the units parked at a limit, in the `DistributedSlack` loop and in `prebalance_active_power` | dev note: `slack_units_at_a_limit.md` |
| α and `active_power_mismatch` in the outer loops' resume state (with the targets of every unit that can join, loads and sgens included), so that a resumed solve prebalances with them and can skip most of the loop's first pass; a speed claim to measure | dev note: `slack_resume_state.md` |

Compatibility with the earlier binary format and pickles is not a follow-up: it is
dropped on purpose.

## Regression baselines, written first

Before any change, a test for each edge case met while preparing this note, pinning
today's behaviour where the refactor keeps it, and marked with the expected new behaviour
where it changes it (so that the change is a deliberate edit of the test):

1. Plain grids (pandapower case14 / case118, an iidm grid): results of `NR_*`, `NRSing_*`,
   FDPF and DC unchanged, to floating-point noise.
2. Tripping the only unit that can join, single solve and batch, for `NR_*` and `NRSing_*`
   (cause 7): today a failure in one case and an unreported phantom injection in the
   others; `ActivePowerUnbalanced` everywhere after.
3. Every generator tripped in turn with a distributed slack, batch against single solves
   (holds today, must keep holding).
4. A batch row stranding the reference (the only unit that can join behind a single
   transformer): `NOT_SIMULATED` today and after. With `batch_unsupported_fallback`, solved one
   at a time on its main component, where a unit is made the slack today; after, nothing there
   can join, so `ActivePowerUnbalanced`.
5. A reference with theta and Q fixed (a slack bus no local regulator pins): unchanged.
6. The reference moving when a unit with a lower id joins (cause 3): fixed after.
7. The forced reference through `get_state` / `save_binary` (cause 6): saved today, and after.
8. A grid2op topology action moving the slack generator to another busbar: today the
   reference follows the unit; after, it stays on its bus while that bus stays in the main
   component, and is re-chosen by the rule when it empties.
9. Several pandapower `ext_grid`s against `pp.runpp`: unchanged with the opt-in.
10. The rejoin rule on an `olf_rules` grid (cause 2): the dispatch no longer depends on
    which set-points were changed before.
11. Every unit that can join on `angle_ref_bus` (#336): they share the mismatch, single solve
    and batch, `NR_*` and the outer loops alike (holds since the fix, must keep holding).
12. No unit the caller flagged, only the slack unit (#269, cause 9): today it takes the
    mismatch; after, nothing can join, `active_power_mismatch` and `ActivePowerUnbalanced`
    as with OpenLoadFlow.

## Documentation

- **A full user page on the model** (the three roles, the vocabulary, what each algorithm
  does with it, the mismatch and its threshold, the reference's rules), linked from
  `use_solver.rst` and `lightsimbackend.rst`.
- Brought in line with it: `use_solver.rst`, `solvers.rst` (they disagree today on what
  `NRSing_*` and FDPF do with several slack units), `algorithm_names.rst`,
  `solver_plugin.rst`, `security_analysis.rst`, `scenario_sweep.rst`,
  `comparison_with_pypowsybl.rst`, `network.rst`.
- `[BREAKING]` changelog entries: the API renames, `NRSing_*` and the mismatch outcome,
  pseudo-off, the plugin meaning of `slack_ids(0)`, the binary format.

## Order of work

Each step test first. Sizes are diff lines (added + removed), see "Cost estimate".

| step | content | size |
|---|---|---|
| 0 | the out-of-scope issues and dev notes (no code); the regression baselines -- **done** (#343) | ~500-900 |
| 1 | the Newton on the participant path, `free_vm_slack_buses` gone (internal, no API change) -- **done** (#343) | ~450-800 |
| 2a | containers: `can_join_slack` / `slack_weight` / `slack_status` on the four containers, pseudo-off decoupling, bake-only state removed -- **done** | ~3450-5050 |
| 2b | `LSGrid`: `angle_ref_bus` and its rules, the Newton sharing on `can_join_slack`, the mismatch outcome, cache flags -- **done** | (with 2a) |
| 3a | batch: reference among all buses, row outcomes, a row moving a unit that can join -- **done** | ~1100-1750 |
| 3b | `prebalance_active_power`, the `DistributedSlack` loop sharing on loads and sgens -- **done** | (with 3a) |
| 4a | loaders, `LightSimBackend` -- **done** | ~2000-3450 |
| 4b | the old API removed (bindings, Python, tests), plugin examples, the user page, docs, changelog | (with 4a) |

Step 2 is too large for one pull request: the containers (`SlackParticipation`, loads and
sgens joining, the bake-only state removed) first, then `LSGrid` (`angle_ref_bus`, the
mismatch outcome, the cache flags). Step 3 is split the same way: the batch first, then the
loop and the pre-pass, which bring two more unit kinds through every piece of the outer-loop
machinery (`OuterEndState`, `OuterInjections`, `OuterGridView` / `OuterRowView`, the fold of
the shares, the results). Step 4 likewise: the loaders and the backend first, written on the
new setters while the old API still exists, then the old API's removal, which renames most of
the tests, with the documentation that names the final API.

## Cost estimate

Diff lines (added + removed) in this repository's style (a quarter to two fifths of the
C++ lines are comments). Estimated by reading the code, not by writing it: take them as
plus or minus half.

| | C++ (core, bindings) | Python (package) | Tests | Docs + changelog | total |
|---|---|---|---|---|---|
| step 0 | -- | -- | 500-900 | -- | 500-900 |
| step 1 | 250-400 | -- | 150-300 | 50-100 | 450-800 |
| step 2 | 2000-2800 | -- | 1400-2200 | ~50 | 3450-5050 |
| step 3 | 500-800 | 50-100 | 500-800 | ~50 | 1100-1750 |
| step 4 | 300-500 | 650-1200 | 400-700 | 650-1050 | 2000-3450 |
| **total** | **3050-4500** | **700-1300** | **2950-4900** | **800-1250** | **7500-11950** |

Removing the old API instead of keeping deprecated wrappers (open point 4) adds up to
~1600 to the tests.

What the numbers rest on, measured on the tree this note was written against:

- **Renames.** The names this refactor replaces, outside the tests: "can participate"
  on ~340 lines, the slack-bus API (`add_gen_slackbus` and friends, `is_slack`,
  `slackbus_`) on ~200, "reference slack" on ~200, `redistribute_slack` /
  `redistribute_active_power` on ~90. About ~1200-1600 diff lines of the total are
  mechanical renames, cheap to review; part of the "can participate" lines are deleted
  rather than renamed (next item).
- **Deletions.** The bake-only state (overshoot, rejoin, `leave_all`,
  `cap_slack_at_active_limits`, DC on can-participate) is read on ~230 lines outside the
  tests; `SlackParticipation.hpp` (~460 lines) is rewritten at about half its size;
  `free_vm_slack_buses` (~50 lines) and `OuterLoopAlgo`'s local fix go. Roughly
  ~1000-1500 diff lines are removals.
- **Step 2, new logic.** Loads and sgens joining: a generator's slack-specific code
  (API, `Info`, state, binary, hooks) is ~170 lines, so ~200-300 for the two new
  containers. `angle_ref_bus` (field, user flag, state, binary, the selection rule,
  invalidation on topology changes, publication): ~300-450. The mismatch outcome
  (`ErrorType`, threshold, getters, the phantom injection removed): ~200-300. Cache
  flags and the two decouplings (`fillpv`, `is_pseudo_off`): ~100-150. The slack-bus
  list and the weights in `LSGrid`: ~150-250.
- **Step 2, tests.** New ones (loads and sgens joining, the reference's rules, the
  mismatch outcome and its threshold, saving, cache flags): ~800-1200. Rewritten:
  `test_can_participate_slack`, `test_cap_slack_at_active_limits`,
  `test_dc_slack_on_can_participate`, the reference part of `test_main_component_slack`:
  ~600-1000.
- **Step 3.** The reference among all buses, a row left with nothing to take α reported
  as `ActivePowerUnbalanced` instead of put on the reference, the rename of the
  prebalancing in the batch and its wrappers; the batch slack tests
  (`test_batch_redistribute_slack`, `test_ScenarioSweep_slack_weights`) mostly renamed.
- **Step 4.** The pypowsybl slack code (`_aux_add_slack.py` and `_aux_handle_slack.py`,
  ~470 lines) rewritten around participants and `angle_ref_bus`, the proxy generator gone:
  ~300-500. The bake's slack part kept working on the new model: ~100-200. pandapower
  (`_aux_add_slack.py`, ~175 lines), MATPOWER, PowerModels: ~150-300. `LightSimBackend`:
  ~100-200. Bindings (new `Info` fields, the `LSGrid` API, the `help_fun_msg.cpp`
  docstrings): ~300-500. The user page: ~300-500; aligning the other pages and
  `solver_plugin.rst`: ~300-500.

Not counted: the out-of-scope items, and the plugin examples' rebuild in CI (a change to
their code, if any, is small).

## Open points to settle before step 2

1. ~~Once the rule has replaced a user's `angle_ref_bus` (it left the grid), is the user's
   choice forgotten, or restored when that bus comes back?~~ Settled by 2b: forgotten.
2. ~~`LightSimBackend`: does grid2op's `load_p` report `target_p_mw` or `res_p_mw` for a load
   that took a share?~~ Settled by 4a: `res_p_mw`, as it already did and as `gen_p` reports a
   generator's share. It is what the grid consumes, the one value Kirchhoff's laws and the flows
   agree with; no loader makes a load join, so only a caller who opted in sees it.
3. ~~`NRSing_*` failing where the reference bus has no unit that can join~~: settled by 2b,
   intended; it converges and reports `ActivePowerUnbalanced`, said in its `[BREAKING]`
   entry.
4. ~~The old API~~ (`add_gen_slackbus`, `remove_gen_slackbus`, `set_gen_can_participate_slack`,
   `set_reference_slack_bus`, the `redistribute_slack` option, ...): settled, removed in the
   `[BREAKING]` release. Between step 2 and step 4 they are wrappers mapping onto the new
   model, so that the tests using those names are renamed once, with the removal.

## Pieces already in place

- **The regression baselines** (step 0's tests): `lightsim2grid/tests/test_slack_refactor_baselines.py`,
  one class per case above but 9 and 12, which point at the tests that already pinned them
  (case 11 has both: a class here, and the OpenLoadFlow tests of #336).
  A test pinning behaviour the refactor changes says so on a `SLACK REFACTOR:` line of its
  docstring, with the expected new behaviour. Case 1 compares against
  `slack_refactor_baselines.npz`, today's results, regenerated only on purpose.
- **Step 1, the Newton** (`NRSystem.hpp`): `Base` registers each bus by its three roles.
  With α (`MultiSlack` in the system), only `slack_ids(0)` has its angle fixed, every bus
  keeps its P equation, and the other slack buses are ordinary pv / pq buses; `MultiSlack`
  owns α's column alone, one entry per weighted bus, slack and participant alike, and
  registers no row. `NRSystem` tells `Base` which of the two layouts to build
  (`Base::set_balance_closed_by_alpha`, from its own composition), and
  `MultiSlack::register_in` refuses a slack bus left without a P equation. Without α
  (`NRSing_*`, the outer loops' inner Newton) every slack bus stays a fixed phasor. A
  slack bus's voltage role is the classical rule (`VoltageControlPlan::build_pv_pq`,
  `pq_slack_buses`); `free_vm_slack_buses` and its rule of its own are gone. `fillpv` is
  handed no slack list, so no container skips a slack bus: a voltage-regulating converter
  station holds the slack bus it sits on, and a generator there regulating another bus is
  refused, as on any bus. `build_pv_pq` still reads the slack set, to hand the slack buses
  apart (the algorithms receive them as `slack_ids`), so a change of it still rebuilds the
  split (see "Cache invalidation"). A single-slack layout is unchanged bit for bit; a
  distributed one is a permutation of the old one, the other slack buses moved among the
  pv / pq buses (`test_jacobian.py` checks it against its stored Jacobians).
  `OuterLoopAlgo`'s local fix below stays until `NRSing_*` has the "reference only" mode
  of step 2.
- **`OuterLoopAlgo::compute_pf`** hands its Newton `slack_ids(0)` alone and appends the
  other slack buses to `pv`, so they keep their P equation. Test:
  `test_outer_loops.TestDistributedSlack.test_changed_target_shared_as_a_loaded_one`. It is
  the model above applied locally, and becomes redundant once `NRSing_*` has the
  "reference only" mode of step 2 (see step 1 above).
- **`NROuterDist_*`** (`OuterLoopAlgo<NROuterInner<LS, OuterDistNRSystem>>`): the reference
  is the only slack bus, the participants stay pv / pq buses with an entry in the
  `slack_absorbed` column (`MultiSlack::set_slack_participant_buses`), their weights are
  values, so parking a unit costs no `analyze`. With no participant listed, the layout is
  `NR_*`'s, bit for bit. After each solve the driver folds each unit's share into its
  target (`OuterLoopAlgo::_fold_slack_share`). This is step 1's mechanism, already tested
  in batches (`test_outer_dist_batch.py`). Its dispatch differs from OpenLoadFlow's by at
  most `slackBusPMaxMismatch`, which OpenLoadFlow leaves on the reference and this variant
  shares out.
- **`DistributedSlackLoop`** counts every flagged unit, those on the reference bus included
  (#336): run without a unit off that bus (`run_without_participant`), they take the mismatch
  within their limits instead of the loop failing at once. Tests:
  `test_outer_loops.TestDistributedSlack.test_units_on_the_slack_bus_take_part`,
  `test_issue_336`, and the C++ case "run without a participant off the slack bus". Until
  step 2 it reads the forced flag (cause 9).
- **Step 2a, the containers** (`SlackParticipation`): every generator, storage unit, load
  and static generator carries `can_join_slack` (the caller's only), one raw `slack_weight`
  (kept when it cannot join) and `slack_status` (held at a bound, or not), each with its
  `LSGrid` setter, its `GridDelta` field, its place in the state and the binary format (24;
  older formats are refused). The overshoot is gone (the bake holds a capped unit on the side
  OpenLoadFlow capped it), and so are `leave` / `rejoin_if_able`: the pre-pass holds the units
  it saturates, the setters release them, and no setter tags a unit (cause 2 fixed, baseline
  10). `is_pseudo_off` reads `target_p` alone.

- **Step 2b, `LSGrid`**: `angle_ref_bus` (`set_angle_ref_bus`, `get_angle_ref_bus`,
  `get_angle_ref_bus_by_user`, `choose_angle_ref_bus`), kept while its bus is connected and
  re-chosen by the rule otherwise (`_resolve_angle_ref_bus`, at the next solve, and
  `consider_only_main_component`), saved in the state and the binary format (25) with whether it
  is the user's choice. `slack_ids` is `[angle_ref_bus]` then the buses of the connected units
  that can join (any weight, held or not: their slots), gens, storage units, loads then sgens;
  the weights are the raw `newton_weight`s of the four families per bus, normalised, `e_ref`
  when they sum to 0. Every algorithm shares on them (`NR_*` by α, FDPF and DC by weight); the
  buses taking a share are published (`res_slack_status`, `set_p_slack` on the four families).
  `NRSing_*` fixes the reference's angle alone, the other slack buses ordinary PV / PQ buses
  (`Base::init_topology`), unless `LSGrid::set_fixed_phasor_slack` (the opt-in, read by
  `NRSing_*` only: the outer loops hand their Newton the reference alone). FDPF and
  Gauss-Seidel keep a PQ slot bus PQ (`BaseAlgo::retrieve_pv_pq_with_slack`), and solve the
  magnitude of a reference nothing regulates, its angle kept (`BaseAlgo::slack_ref_vm_is_free`),
  as the Newton's `Base` does. After a converged
  solve, `active_power_balancing` (what the sharing buses absorbed, the targets the outer loops
  moved included) and `active_power_mismatch` (the part on sharing buses with no unit to take
  it) are published; above `max_active_power_mismatch_mw`, `ErrorType::ActivePowerUnbalanced`,
  unless a `DistributedSlack` loop shared some of it (what it leaves on the reference is within
  its own tolerance, as OpenLoadFlow's). The physical checks and the adjoint accept such a solve.
  `consider_only_main_component` and `check_grid` no longer require a unit that can join: the
  island fallback is gone, the reference moves by the rule. The slack tag (`add_gen_slackbus`)
  is the old API's mark only (`SlackParticipation::has_tag`): no solve reads it; `add` still
  sets `can_join_slack` (cause 9 stays until step 4 removes that API).
  `set_dc_distribute_slack_on_can_participate` is a no-op.
- **`Base::register_in`** gives a slack bus nothing pins (PQ by the rule of every bus) a Vm
  unknown and a Q equation: the reference with theta and Q fixed works (baseline 5).
- **The batch's switchable-Vm slots** (`set_switchable_vm_buses`, `set_pv_pinned_buses`)
  already turn a bus PQ by value when a row trips its regulator.
- **Step 3a, the batch.** A converged row reads its `active_power_balancing` and
  `active_power_mismatch` by the rule of a single solve (`LSGrid::active_power_balance`,
  shared by both), and is `ActivePowerUnbalanced` above `max_active_power_mismatch_mw`, with an
  `ACTIVE_POWER_UNBALANCED` entry (PHYSICAL) in its violations; the fallback rows report the
  same off their one-off solve. The batch's reference is any bus outside the base mask, the one
  the fewest solved rows strand, the grid's own first, else `LSGrid::angle_ref_rule_among`; one
  outside the slack list is adopted on the batch's grid copy (`adopt_angle_ref_bus`) and the
  layout rebuilt around it (`_maybe_adopt_batch_reference`). A row of a `ScenarioSweep` may
  move or reactivate a unit that can join: the bus it lands on gets a slot of the balancing
  once for the batch (`build_solver_input`'s `slack_slots_me`, weight 0 in the base case,
  reserved by the `DistributedSlack` loop too), and the row writes the unit's weight there by
  value (`_row_slack_placed`). Only a generator reactivated on the reference bus is still
  refused.

- **Step 4a, the loaders and the backend.** Every loader writes `can_join_slack` and one raw
  `slack_weight` per unit (`set_*_can_join_slack`, `set_*_slack_weight`), and the angle
  reference as the rule's choice (`LSGrid.adopt_angle_ref_bus`: re-chosen when its bus leaves
  the grid, as the old API's reference was): no unit carries the old API's mark, so cause 9 is
  gone on a loaded grid (baseline 12, `test_outer_loops.TestDistributedSlack.test_run_without_participant`).
  pandapower: the slack units' own `slack_weight`s, a NaN or negative one 0, equal weights only
  when no unit that can join has one; the reference on the first ext_grid's bus, or the first
  slack generator's. MATPOWER / PowerModels: the reference bus. pypowsybl: OpenLoadFlow's
  participants with its raw key, the reference on the `slackTerminal` extension's bus or by the
  rule (the loader's own reference heuristic is gone), no fallback unit when nothing passes
  OpenLoadFlow's rule; with `olf_rules`, OpenLoadFlow's participants alone (an explicit
  `gen_slack_id` then only sets the reference). `update_slack_weights` (the backend's
  `dist_slack_non_renew` / `gen_slack_id`) writes the same setters, a unit it leaves out keeping
  its weight. Tests: `test_slack_loaders.py`.

## Known transient bugs

Bugs an intermediate step leaves on the development branch, which must be gone before the
release. Each is pinned by a test that checks today's behaviour and says, on a
`SLACK REFACTOR:` line, what it becomes, so that the step fixing the bug edits the test on
purpose.

1. ~~**A stranded slack unit never takes a share again**~~ (2a only), fixed by 2b: nothing
   untags it, and the Newton shares on every unit that can join. Test:
   `src/tests/test_slack_redistribution.cpp`, section "the stranded slack unit, reconnected,
   takes its share again".
2. **The old `set_gen_can_participate_slack` / `set_storage_can_participate_slack` overwrite
   a slack unit's Newton weight** (since 2a). They write the unit's one `slack_weight`, which
   for a tagged unit is also the weight the Newton shares by; before 2a the can-participate
   weight was a field of its own, which the Newton never read. The loaders call them after
   tagging the slack: pandapower's `_aux_add_can_participate_slack`
   (`slack_weight_can_participate=True`) writes the raw `slack_weight` of each `gen` over the
   weight `_aux_add_slack` gave it, which differ when `_aux_add_slack` reset them all to 1 (a
   NaN or a negative weight among them); pypowsybl's `_aux_olf_slack_participation` (`olf_rules`) writes OpenLoadFlow's raw
   keys over the normalised weights of the slack units it flags and leaves the others
   normalised, so a Newton that distributes on them (`NR_*` with a multi-generator
   `gen_slack_id`) mixes the two scales.
   Test: `src/tests/test_slack_participation.cpp`, case "set_can_participate overwrites a
   slack unit's Newton weight (transient until step 4)".
   The loaders write one weight per unit since step 4a (`test_slack_loaders.TestPandapowerLoader.test_one_weight_per_unit`,
   `TestPypowsyblLoader.test_olf_rules_one_scale`); the old setters still overwrite a weight
   until step 4b removes them, and the case goes with them.
3. ~~**`LightSimBackend` and a slack unit moved off the reference's busbar**~~ (2b only), fixed
   in 2b: the backend picked `NRSing_*` for a single slack unit, and a grid2op action moving
   that unit to another busbar of its substation (or emptying the reference's bus, the
   reference staying where the rule put it once the action is undone) left the balancing on
   a bus without a unit, published nowhere: the grid2op backend tests found it (Kirchhoff's
   laws not met, flows away from pandapower's). `LightSimBackend` now picks `NR_*` whatever
   the number of slack units, which gives the balancing to the units that share it, wherever
   they are. `NRSing_*` and Gauss-Seidel keep putting it all on the reference, by design
   (open point 3): `test_slack_refactor_baselines.TestCase08SlackUnitMovedToAnotherBusbar.test_nrsing_reference_without_a_unit`,
   `test_solver_control.TestSolverControlNRSing.test_change_bus2_slack` (and the two
   Gauss-Seidel classes) pin that.
4. ~~**A batch row with nothing to take α is not reported**~~ (since 2b, and before it), fixed by 3a. A single
   solve reports `ActivePowerUnbalanced`; a batch row tripping the only unit that can join
   converges with the balancing on the reference and no row outcome, and so does the
   one-at-a-time fallback of a row that strands the reference.
   Tests: `test_slack_refactor_baselines.TestCase02OnlySlackUnitTripped` (the batch tests) and
   `TestCase04ReferenceStranded.test_fallback_solves_the_main_component`, on their
   `SLACK REFACTOR (step 3)` lines.
   Fixed by step 3a (the row outcomes): the tests now pin the report.
5. ~~**A `ScenarioSweep` row may not move a unit flagged "can participate"**~~ (since 2b), fixed by 3a. The
   sweep refuses a topological action that moves a unit of the slack (the slack set would
   change with the row); since 2b a unit that can join shares in the Newton, so a unit only
   flagged by `set_gen_can_participate_slack` / `set_storage_can_participate_slack`, which a
   row could move before, is refused too. So is a load that can join, which a row could move
   before 2b (a load had no share then); one a row disconnects leaves that row's weights, as
   a generator does.
   Tests: `test_ScenarioSweep_topology.TestScenarioSweepTopologyRedistributeSlack.test_moved_participant_takes_its_share_where_it_lands`
   (and its storage twin), on their `SLACK REFACTOR (step 3)` lines;
   `test_ScenarioSweep_topology.TestScenarioSweepTopologyLoadInSlack.test_moved_load_is_refused`
   (now `test_moved_load_shares_where_it_lands`).
   Fixed by step 3a (a row moving a unit within the reserved slots).
6. ~~**The outer loops share on generators and storage units only**~~ (since 2b), fixed by 3b. The
   `DistributedSlack` loop of `NROuter_*` and `NROuterDist_*` (and the redistribution before a
   solve: `redistribute_active_power`, a batch's `redistribute_slack`) moves the targets of
   generators and storage units; a load or a static generator that can join keeps its target
   there, where `NR_*` shares on it. With no other unit able to join, both outer variants
   leave the balancing on the reference and report it (`ActivePowerUnbalanced`).
   Tests: `test_slack_participation.TestOuterLoopsAndLoadsThatJoin` (both outer variants, loads
   and sgens, a batch row) and `test_batch_redistribute_slack.TestPrebalanceOnLoadsAndStaticGenerators`.
   Fixed by step 3b: one `prebalance_active_power` over the four families, read by the loop and
   by the batch pre-pass. A load is bounded by 0 MW only; an sgen by its own limits. The
   loop's adjoint (`fixed_p`) still lists the parked generators only, as before for storage.

## Blast radius

Where the slack set is read or written today, by area (entry points; follow them from
there):

- **`LSGrid`**: `_slack_bus_id_me`, `_build_into_cache` (slack ids, forced reference, raw
  weights, DC on can-participate), `init_slack_bus`, `compute_results` /
  `generator_results` / `_fill_bus_mismatch_*`, `get_gen_slack_shares`,
  `assign_slack_to_most_connected`, `redistribute_active_power`,
  `cap_slack_at_active_limits`, `consider_only_main_component`, `get_physical_violations`,
  `check_grid`, `check_solution_q_values`, `change_p_*` / `reactivate_*` / `update_topo`
  (rejoin), the slack getters.
- **Containers**: `SlackParticipation` (all of it), `GeneratorContainer` /
  `StorageContainer` (slack API, `StateRes` slots, `Info`, `is_pseudo_off`, `_on_*` hooks),
  `LoadContainer` / `SGenContainer` (new), `OneSideContainer_PQ`,
  `VoltageSourceContainer::_fillpv` (its slack skip unused since step 1),
  `SlackRedistribution` (`Participant.in_slack`),
  `GenPCheck`.
- **`VoltageControlPlan`**: `build_pv_pq` and `pq_slack_buses` (`build_free_vm_slack` went
  with step 1), the controller checks on slack buses.
- **Algorithms**: `NRSystem` `Base` / `MultiSlack`, `NRAlgo`, `BaseAlgo` (input checks,
  `retrieve_pv_with_slack`, `distributes_slack`), FDPF, Gauss-Seidel, DC (and the
  single-slack PTDF), `OuterLoopAlgo`, `DistributedSlackLoop`, the TVC and shunt loops
  (they count every slack bus as generator-controlled). `SlackPolicies.hpp/.tpp` is dead
  code (included nowhere).
- **Batch**: `BaseBatchSweep` (`_select_ref_slack_and_masks`, `_row_slack_weights`,
  `_masked_slack_weights`, the per-row redistribution, `_record_row_*`, the topology-action
  refusals), `BaseBatchSolverSynch`, `ContinuationSweep`.
- **Binary format**: the generator / storage slack slots (`BinaryArchive.hpp`).
- **Bindings**: `binding_lsgrid.cpp` (slack API), `binding_containers.cpp` (`Info` fields),
  `binding_batch.cpp` (`redistribute_slack`, `pick_reference_slack`), `help_fun_msg.cpp`.
- **Python**: `from_pypowsybl/_aux_add_slack.py`, `_aux_handle_slack.py`, `initLSGrid.py`,
  `_olf_bake.py`, `_olf_params.py`, `_olf_compare.py`, `_result_network.py`; the pandapower
  and PowerModels slack converters; `lightSimBackend.py` (`_assign_right_solver`,
  `_handle_dist_slack`, `turned_off_pv`); `compare_lsgrid.py`; `pandapower_compat`.
- **Plugins**: the three examples in `examples/` and their `test_plugin.py`.
- **Tests**: C++ -- `test_powerflow_algorithm`, `test_slack_redistribution`,
  `test_batch_physical_violations`, `test_lsgrid`, `test_distributed_slack_loop`,
  `test_cache_reuse`, `test_dc_slack_on_can_participate`, `test_scenario_sweep_slack_weights`,
  the voltage-control and FDPF ones. Python -- `test_main_component_slack`,
  `test_can_participate_slack`, `test_batch_redistribute_slack`, `test_multiple_slack`,
  `test_multi_slack`, `test_storage_distributed_slack`, `test_cap_slack_at_active_limits`,
  `test_dc_dist_slack`, `test_dist_slack_jacobian`, `test_dist_slack_backend`,
  `test_ScenarioSweep_slack_weights`, `test_outer_redistribute_slack`,
  `test_ScenarioSweep_topology`, `test_ContingencyAnalysis_split`, `test_outer_loops`,
  `test_solver_control`, `test_physical_violations`, `test_voltage_control_pypowsybl`,
  `test_continuation_powerflow`.
- **Docs**: see "Documentation".
