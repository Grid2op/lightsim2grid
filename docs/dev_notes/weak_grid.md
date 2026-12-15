# Weak grids: many `LSGrid`s solving on one frozen structure

**Design note, not documentation. Nothing below is merged.** The design is **open again**
(see "Finding: the structure cannot be shared in step 1"), and part of step 1 was started
then set aside, on the branch `weak_grid_wip` (see "Status of the implementation" at the
end for exactly what is there and what is missing). It is not part of the built
documentation (`docs/*.rst`); the user-facing page is one of the deliverables (see
"Documentation"). The feature request is #356; the two changes it builds on (re-adding the
same outer loops costs no analysis, float64 masked set-point setters) are #358.

## What is wanted

A caller solves many variants of one grid **one after the other**, with its own logic in
between (a correction loop that moves set-points, opens a branch, solves again, reads
sensitivities, ...). The variants cannot be a `ScenarioSweep`: each depends on the
previous result. Between two variants the values change (set-points, loads, branch
parameters, slack weights) and so do statuses (a few branches, some generators).

Today every such variant pays for its structure again:

- **a copy starts cold.** `LSGrid`'s copy constructor resets the solver-side caches on
  purpose, and the algorithms cannot be copied (`NRAlgo`'s copy constructor is deleted).
  The first solve of a copy builds the solver input, the Jacobian pattern, analyzes and
  factorizes: a sizeable share of a solve on grids of a few thousand buses;
- **a status change re-analyzes.** A branch or a generator going off or on raises
  `tell_ybus_change_sparsity_pattern` / `tell_pv_changed`, and the next solve analyzes;
- **the threaded batches** build one algorithm per worker (`make_thread_algo`), and each
  analyzes the same matrix on its first row.

The batch algorithms already avoid the second cost, by reserving a fixed structure and
turning each row's statuses into values (`BaseBatchSweep`: the fixed Ybus layout, masked
buses, PV pinning). That cost model is not available one solve at a time.

A Python prototype outside this repository wraps an `LSGrid` this way (a branch off at a
zero admittance, a generator off at zero injection and a zero slack weight, both kept in
the structure). It falls back to a real status change, hence an analysis, where values
cannot do it: a generator alone on its bus, and openings that island part of the grid.
The batch machinery covers both, which is one reason to share it rather than port the
prototype.

## The model

### A reference and its weak grids

The **reference** is a normal `LSGrid`. Once it has solved, it owns a structure: the
solver bus labelling, the pv / pq split, the slack set, the Ybus and Jacobian patterns, the
Newton system's layout, and the linear solver's analysis.

A **weak grid** is made from the reference (`ref.weak_copy()`, name to settle). It shares
that structure read-only and never changes it: "read-only for the solver". Everything it
writes is a value.

### The reference is read-only while weak grids exist

As a batch's grid is during `compute()`: while at least one weak grid made from it exists,
the reference **refuses every change, values included, and does not solve**. It becomes a
normal grid again when its last weak grid is gone. Reading it (getters, results, `copy()`)
stays allowed.

This is the strict form, chosen first because it is the simplest to guarantee and enough for
the use that motivates it (a template, then variants of it). It can be loosened later to
"refuses structural changes only" without breaking a caller.

What it buys: the structure exists once, is never copied, and cannot drift between the
reference and its weak grids, because nothing writes it while it is shared.

| | lives where | a weak grid |
|---|---|---|
| elements' structure: buses, topology, substations | the frozen structure | reads it |
| solver bus labelling, pv / pq split, slack set, Ybus pattern | the frozen structure | reads it |
| the Newton system's layout (ledger, Jacobian pattern, value positions) | the frozen structure | starts from a copy (see piece 2) |
| the linear solver's symbolic analysis (KLU), the static-pivot plan | the frozen structure | shares it read-only |
| set-points, slack weights, branch r / x / h / ratio / shift, statuses as values | each weak grid | its own |
| Jacobian values, numeric factors, V, results, adjoint preparation | each weak grid | its own, copied once at creation |
| outer-loop loops and controls | each weak grid | its own, built from scratch at creation |

**Ownership.** At the first `weak_copy()`, the reference's structure moves into an
immutable object behind a `std::shared_ptr<const ...>`, which the reference and every weak
grid hold. The reference is read-only while that object has another owner than itself; the
last owner frees it. So a weak grid stays valid even if the reference is destroyed first (a
C++ caller can do that; Python keeps the reference alive anyway as long as a weak grid
refers to it, through pybind11's `keep_alive`, which also keeps the reference read-only
until the weak grids are collected).

### What a weak grid can change

Values, as any grid. Statuses, as values, element by element:

| change | as a value |
|---|---|
| a branch off | its Ybus entries stay in the pattern, at zero |
| a branch back on | its entries back at its admittance |
| a generator off, another unit holding the bus | P = 0, a [0, 0] reactive range, slack weight 0 |
| a generator off, alone on its bus | the bus pinned PQ in a Q row reserved at the freeze |
| a load, static generator or storage unit off | its injection at zero |
| a shunt off | its Ybus diagonal entry at zero |
| an opening that islands buses | the stranded buses masked (identity rows) |

A slack participant going off keeps its slot with a zero weight: the slack *set* is part
of the structure, its weights are values.

What a weak grid **cannot** do, because it would need a slot that was not reserved:

- move an element to another bus (`change_bus_*`, `update_topo`), (de)activate a bus;
- reactivate an element that is off in the reference: only elements in service in the
  reference have slots. A reference with everything in service reaches everything;
- add a unit to the slack set (`set_*_can_join_slack` on a unit outside it);
- strand the angle reference (#345 is the general problem);
- anything that rebuilds the grid (`init_*`, `load_binary`, `set_state`).

SVCs, HVDC lines and their converter stations are left out of the first steps: their
status changes raise until a step covers them.

### Solving, results and the adjoint

A weak grid solves with its own algorithm, cloned from the reference's (see piece 2), so
its first solve refactorizes instead of analyzing. Its outer loops start fresh, as the
reference's next solve would without resuming: they do not inherit the units the
reference's last solve parked or the buses it switched. It publishes its own
results; `solve_JT` and `sensitivities_JT` work on it as on any grid, on its own
factorization.

## Architecture

### Piece 1: the shared structure and the weak mode (`LSGrid`)

- The frozen structure: the structural part of the reference's AC solver-side cache and of
  the element layout, moved at the first `weak_copy()` into an immutable object held by
  `std::shared_ptr<const ...>` (see "Ownership").
- **The reference's lock.** Every mutator of `LSGrid` and every solve entry point checks
  "shared with a weak grid" first and refuses with a message naming the weak grids. One
  check at the entry of each mutator, not at the flag level: a value change must be
  refused too, and before anything is written. Reads are untouched.
- `LSGrid` gains a weak mode: `weak_copy()` copies the elements' values, points at the
  frozen structure, clones the algorithm (piece 2), and copies the change flags. What a
  reference that has not solved since its last change does on `weak_copy()` is open
  decision 4.
- **The guard sits at the flag level, not setter by setter.** About a hundred call sites
  raise one of the seven structural flags of `AlgoControl` (`tell_ybus_change_sparsity_pattern`,
  `tell_pv_changed`, `tell_dimension_changed`, `tell_one_el_changed_bus`,
  `tell_slack_participate_changed`, `tell_voltage_control_changed`, `tell_solver_need_reset`).
  In weak mode each must either have become a value edit (the status setters, rerouted
  before they reach the containers) or refuse. A missed site would solve on a stale
  structure and give a wrong answer silently, which is what the flag-level guard is for:
  any structural flag raised on a weak grid is an error.
- The status setters (`deactivate_*` / `reactivate_*`) take a weak-mode branch that writes
  the value form of the table above, and record the element's status as a value, so that
  `get_*` reads, results and `GridDelta` see the element as off.

### Piece 2: cloning an algorithm with its analysis

- **Linear solvers**, an optional capability, declined by default (the solver then starts
  cold, as today):
  - KLU: the `klu_symbolic` is shared (`std::shared_ptr<const ...>`, freed by the last
    owner). KLU's factor, refactor and solve functions only read it, so threads may share it;
  - KLU with static pivots: the same, and its pivot plan (permutations, L / U pattern)
    moves into a struct of its own, shared or copied; the factor values stay per clone. Its
    `refactorize` guard checks the plan rather than KLU's numeric object;
  - SparseLU (Eigen's sparse solvers are non-copyable), NICSLU and CKTSO (opaque handles):
    decline.
- **`NRAlgo` / `NRSystem`**: copied member by member: the ledger, the Jacobian and its
  value-position maps, each extension's state (`MultiSlack`, `Hvdc`, `VoltageControl`,
  `BranchControl`, `ShuntControl`), with hand-written copies only for what sits behind a
  `unique_ptr` (the scaling policy) and for the linear solver (above). The system's
  pointers are safe to copy: the grid, the Ybus the controls edit and the mismatch buffers
  are all re-pointed at every solve, on purpose (see the comment on `ybus_v_ptr_`), and the
  outer loops' closure (`set_in_solve`) is installed per solve and cleared after.
- **`OuterLoopAlgo`: the loops and their controls are built from scratch, not copied.**
  The controls are a web of pointers (`OuterControls`: controls stored at stable
  addresses, maps of pointers to them, each control's pointer to its owner, the loops'
  pointers to the controls they reserved, the controls' reference to their Newton
  system). Copying it would mean remapping every one of those pointers; a missed one
  leaves the clone acting on the reference's controls. It does not need copying: the
  link to the Newton system goes one way. The controls push their declarations into the
  system as plain ids (`NROuterInner::_reserve`: switchable buses, phase shifters, ratio
  and shunt groups, held voltage controllers), and the system keeps no pointer back.
  So the clone:
  1. copies the Newton system and the linear solver (above);
  2. builds fresh loops (clones of the reference's, as `set_outer_loops` does) and fresh
     controls bound to its own system;
  3. lets the loops declare again into them, and compares the declarations with the
     ones the copied system holds. Equal (the normal case: same grid, same loops): no
     rebuild, the analysis is kept. Different: the clone rebuilds and analyzes as today,
     slower but never wrong.

  The copied system also holds the values the reference's last solve left in it: taps a
  loop moved, buses pinned PQ, SVCs switched on, the slack share. The clone's first
  solve resets them exactly as the reference's own next solve would (it starts again
  from the grid's state unless told to resume). The test for it: a clone's first solve
  gives, bit for bit, what the reference's next solve gives, with loops that move taps
  and switch buses.
- **`BaseAlgo::clone()`**, a new virtual returning null by default ("cannot: start cold"),
  forwarded by `OuterLoopAlgo`, `AlgorithmSelector` and the `dist_slack_algorithm`
  example. A plugin-interface change: the three example plugins, `docs/solver_plugin.rst`,
  a `[BREAKING] (C++ / plugins)` entry. 1.3.3 already requires rebuilding plugins.
- **In the batches**: `make_thread_algo` clones the member algorithm, which has just solved
  the base case, instead of building one by name. Each worker then starts with the pattern,
  the shared analysis and (static pivots) the pivot plan. The batch's grid is already
  read-only during `compute()`: the same rule as a frozen reference, and the reason the
  clone can share the analysis there too.

### Piece 3: Ybus in a fixed pattern

A weak grid refills the Ybus values in place, at zero for an open branch, rather than
rebuilding the matrix from triplets. `YbusPolicy::Contingency` already does this for the
batch rows (its union layout and `BranchPlacement` scatter). It moves into a component both
use. **The batch's results must stay bitwise identical** across the extraction: the batch
test files are the check.

### Piece 4: generator statuses

At the freeze, every bus where a unit may go off with no other unit holding it gets its Q
row reserved (`set_switchable_vm_buses`); a weak grid pins it PQ by value when its last
unit is off (`set_pv_pinned_buses`). This is what the batch's generator contingencies
already do, and what the prototype could not. The slack keeps its slots, with zero weights.

### Piece 5: islanding

Before a solve, a weak grid whose open branches changed looks for the buses they strand
(the batch's `_disconnected_buses` / `_select_ref_slack_and_masks`, or the main-component
search `LSGrid` already has) and masks them (`set_masked_buses`). The detection is cached
per set of open branches. Stranding the angle reference refuses (#345).

### Threads

The `LSGrid` bindings do not release the GIL, so weak grids solved from several Python
threads run one after the other. Releasing it in `ac_pf`, `solve_JT`, `sensitivities_JT`
and the bulk setters makes them parallel; what weak grids share is read-only by design,
which is the condition for it.

## Steps

One PR each, each usable on its own:

1. **Weak grids changing values only, and the batch workers cloned.** Pieces 1 and 2, the
   status setters refusing for now, the GIL released. Delivers the copy with kept solver
   state; speeds up the threaded batches' first row.
2. **Branch statuses as values.** Piece 3.
3. **Generator statuses as values**, including a unit alone on its bus. Piece 4, plus
   loads, sgens, storage units and shunts (injections and diagonal values).
4. **Islanding.** Piece 5.

## Tests

- **The oracle.** A weak grid with statuses as values against a normal `LSGrid` with real
  deactivations: the same V, flows, injections and `sensitivities_JT`, to the solver's
  tolerance; and `nb_analyze == 0` on the weak grid. Over every kind of status the step
  covers, with and without outer loops (DistributedSlack, ReactiveLimits), on a few grids.
- **Refusals.** Each change outside the structure raises, and leaves the weak grid usable.
- **The reference's lock.** While a weak grid exists, every mutator of the reference and
  every solve refuses, and leaves it unchanged; reads work. Once the last weak grid is
  gone (Python: collected), the reference is a normal grid again: it changes and solves as
  before, and its next solve gives what it would have given without the weak grids.
- **Independence.** Two weak grids changed differently: neither sees the other, nor does
  the reference. The reference destroyed first (C++): the weak grids still solve.
- **The clone's first solve.** Bit for bit what the reference's next solve gives (same
  values), with loops that move taps and switch buses; and with a loop list whose
  declarations differ, a rebuild with the right answer.
- **The batches.** Every batch test file unchanged after the extractions of steps 2 to 4;
  after step 1, the threaded batches' results bitwise identical with cloned workers, and
  their analysis counters showing one analysis in all.
- **Threads.** Weak grids of one reference solved from several threads at once give the
  results they give one after the other.
- **Linear solvers.** The clone of each solver that accepts, and the cold start of each
  that declines.

## Documentation

- a section of the user documentation (where `copy()` is described): what a weak grid
  shares, what it can change, what raises;
- `docs/solver_plugin.rst`: the `clone` hook;
- `docs/add_linear_solver.rst`: the optional capability to share an analysis;
- `CHANGELOG.rst`: one short entry per step.

## Finding: the structure cannot be shared in step 1

Found while starting step 1, and the reason the design is open again. The strictly
read-only reference (below, "Taken") was chosen because it lets the structure live once,
shared by the reference and its weak grids. Looking at the code, that sharing is not
available in step 1:

- **The elements cannot be split.** Each element container holds structure and values
  together (a generator's bus and its set-point, a line's ends and its r / x). A weak grid
  needs values of its own, so it copies the containers anyway; sharing their structural
  half means splitting every container into two, a refactor of its own.
- **The solver-side cache is mostly per weak grid.** `AcSolverCache` (`SolverSideCache.hpp`)
  is the bus labelling, the pv / pq split, the slack set and the voltage-control plan (all
  O(n) vectors), plus Ybus and Sbus, whose values each weak grid changes. Only the
  labelling and the plan could be shared, and `LSGrid` reads `ac_cache_` directly in a very
  large number of places.
- **What is worth sharing is shared without a lock.** The linear solver's analysis (KLU's
  symbolic object) and the static-pivot plan are immutable once made: a solver that
  analyzes again makes new ones, and the weak grids keep theirs (shared_ptr). The
  reference changing or solving again cannot reach them.

So with the structure copied, the lock on the reference protects nothing, and costs much:
every mutator of `LSGrid` would need a check before it writes, because the `AlgoControl`
flags are raised after the write (a container mutator checks the id, tests for a no-op,
writes, then notifies). The same holds for the guard that makes a weak grid refuse
structural changes: without it, a weak grid that changes its topology raises the flags,
rebuilds and analyzes on its own, and gets the right answer (open decision 2's second
option).

**The question this leaves open** (decision 0 below): keep the strict design as written
(locked reference, weak grids refusing structural changes), or the lighter one (a free
reference; a weak grid is "a copy that keeps the solver state", and a structural change on
it costs one new analysis). Not decided.

## Decisions

### Taken (decision 0 below may undo the second one)

- The reference stays a normal `LSGrid`; weak grids are made from it and are read-only for
  the solver.
- **The reference is strictly read-only while weak grids exist**: every change refused,
  values included, and no solve; a normal grid again when the last weak grid is gone. The
  structure lives once, in an object the reference and its weak grids share. (Loosening it
  to "structural changes only" is left for later.)
- A weak grid starts from a **clone** of the reference's algorithm carrying the analysis:
  the Newton system and the linear solver copied, the outer loops and their controls built
  from scratch and checked against the copied system. (Rejected: a fresh algorithm seeded
  with the analysis and adopting it after comparing patterns, which rebuilds the Newton
  system at every first solve; and copying the controls, a web of pointers.)
- A weak grid's outer loops start fresh, as the reference's next solve would without
  resuming.
- A written plan before any code, then one PR per step.

### Open (recommendation first)

0. **Strict or light** (see "Finding: the structure cannot be shared in step 1"): the
   strictly read-only reference and the refusing weak grids as written above; or a free
   reference and weak grids that rebuild on a structural change. Not decided; the light
   one was proposed after the finding.

1. **One class or two.** The same `LSGrid` type in a weak mode, so every getter,
   `solve_JT` and `sensitivities_JT` work unchanged; or a `WeakLSGrid` class, clearer to
   read but forwarding hundreds of methods.
2. **A change outside the structure.** Raise; or turn that weak grid into a normal grid
   (one analysis, counted in the stats).
3. **A weak grid of a weak grid.** Refuse at first; or allow it, sharing the same frozen
   structure (no new freeze needed).
4. **`weak_copy()` on a reference not solved since its last change.** Refuse, so that the
   structure the weak grids share is the one the reference last solved; or solve it first.
5. **The angle reference's unit going off** (its bus still in the grid). Keep the bus as
   the reference with the unit at zero; or refuse.
6. **Stats.** Count clones that kept an analysis (`nb_analysis_shared`?), declaration
   mismatches that forced a rebuild, and refused changes, in `get_linear_solver_stats()` or
   on the grid.
7. **Names.** `weak_copy()`, "weak grid", "frozen structure".

## Size

An estimate, from the files involved and the batch code the steps reuse, comments
included. Tests are about a third of the total.

| step | core C++ | tests | difficulty |
|---|---|---|---|
| 1. weak mode, values only, clone, batch workers, GIL | 900–1600 | 700–1100 | moderate–hard |
| 2. branch statuses | 500–1000 | 300–500 | hard (batch extraction) |
| 3. generator and injection statuses | 300–600 | 300–500 | moderate |
| 4. islanding | 300–600 | 300–400 | moderate–hard |
| docs, all steps | | 400–700 | easy |

What could make it larger: an extension of `NRSystem` that cannot be copied member-wise;
a loop whose declarations depend on more than the grid and the loop list (then the
comparison fails and the clone rebuilds: slower, still right);
allowing reactivation of elements off in the reference (slots reserved up front);
covering SVCs and HVDC lines.

## Status of the implementation

Part of step 1 was started, then set aside while decision 0 is open. **The code is on the
branch `weak_grid_wip`** (one commit on top of this note's first two versions), not on
`kept_grid_reuse`. It has **not been built nor run**: only syntax-checked at C++14 (the
core's explicit algorithm instantiations, with KLU and with the doc stubs, and the
`rebuild_outer_algorithm` example plugin). No test, no changelog entry, no user
documentation.

### Started, in `weak_grid_wip`

Piece 2, "cloning an algorithm with its analysis", is written up to the algorithm wrapper
the grid holds:

- **KLU's shared analysis**: `src/core/linear_solvers/KLUSharedSymbolic.hpp` (new): the
  symbolic object behind a `shared_ptr`, freed by its last owner with a `klu_common` of its
  own. `klu_factor` writes the analysis once (its fill estimate per block, after
  `klu_analyze_given`), so an analysis is shared only once a factorization went through it
  (`symbolic_settled_`).
- **KLU**: `src/core/linear_solvers/KLUSolver.{hpp,cpp}`: `CAN_SHARE_ANALYSIS`,
  `clone_from` (settings + shared analysis; the numeric factorization is not copied, so the
  clone's first factorization is a factorize), `ready_to_refactorize`; the doc-only stub
  kept in step.
- **KLU static pivot**: `src/core/linear_solvers/KLUStaticPivotSolver.{hpp,cpp}`: the same,
  plus the frozen plan and its own factors copied, so a clone can refactorize at once;
  `refactorize` no longer needs KLU's numeric object once a plan exists.
- **The policy**: `src/core/linear_solvers/LinearSolverPolicy.hpp`: `clone_from` and
  `ready_to_refactorize`, detected by trait (`detail::can_share_analysis`), so SparseLU,
  NICSLU, CKTSO and a plugin's linear solver decline without any change.
  `src/core/linear_solvers/LinearSolverStats.hpp`: a new counter `nb_analysis_shared`
  (also in `add_factorization_stats` and `counters_since`), bound in
  `src/bindings/python/binding_solvers.cpp`, documented in `src/core/help_fun_msg.{hpp,cpp}`.
- **The Newton system**: `src/core/powerflow_algorithm/NRSystem.hpp`: `copy_state_from`
  (member-wise copy through a private defaulted assignment, then every pointer outside the
  system dropped: grid, Ybus / Sbus views, mismatch buffers, the controls' mutable Ybus,
  voltages and `in_solve` closure, through `BranchControl::detach` / `ShuntControl::detach`);
  `Declarations` and `declarations()`, what the outer controls declare, comparable.
- **NRAlgo**: `src/core/powerflow_algorithm/NRAlgo.{hpp,tpp}`: `clone()` (declines for a
  derived class, by `typeid`), `clone_from` (settings through `get_config` / `set_config`,
  last results, system and linear solver copied; the layout kept only with the analysis),
  and in `setup` a re-declare check for a copy (`redeclare_pending_`): its new controls
  declare, and different declarations force a rebuild.
- **The outer-loop driver**: `src/core/powerflow_algorithm/OuterLoopAlgo.hpp`: `clone()`
  (loops cloned, controls built anew, nothing resumed; declines when the inner driver has
  no `clone_from`, as a plugin's own driver does); `NROuterInner.hpp`: `clone_from` (the
  Newton, and the caller's switchable / pinned buses); `outer_loop/OuterControls.hpp`:
  getters for those two.
- **BaseAlgo**: `src/core/powerflow_algorithm/BaseAlgo.hpp`: `virtual clone()`, null by
  default.
- **AlgorithmSelector**: `src/core/AlgorithmSelector.{hpp,cpp}`: `clone_from`, falling back
  to a new algorithm by name with the source's configuration.

### Not started

- **The grid side (piece 1)**: no `weak_copy()`. What it needs whatever decision 0 says: the
  copy constructor's work, plus `ac_cache_`, the AC `AlgoControl` flags and
  `_algo.clone_from(other._algo)` instead of the cold reset. Strict only: the lock and the
  refusals.
- **The batches**: `make_thread_algo` (`src/core/batch_algorithm/BaseBatchSolverSynch.cpp`)
  still builds each worker by name. Switching it to `clone_from` is not enough: a new
  worker's first row raises `tell_all_changed` (`_run_range`'s `needs_solver_init`, in
  `BaseBatchSweep.cpp`, and the masked path), which would rebuild anyway; that flag has to
  depend on whether the clone kept the analysis.
- **Plugins**: the `dist_slack_algorithm` example does not forward `clone()`; the three
  example plugins not rebuilt against it; `docs/solver_plugin.rst` and the `[BREAKING]
  (C++ / plugins)` changelog entry for the new virtual not written.
- Threads and the GIL, every test of "Tests", the documentation, the changelog.

### To check before going on

- Nothing has run. The first tests to write: a clone's first solve bit for bit the
  reference's next solve (NR, static pivot, with and without outer loops that move taps and
  switch buses); `nb_analyze == 0` and `nb_analysis_shared == 1` on the clone; a linear
  solver that declines gives a cold but correct clone.
- `NRSystem`'s member-wise copy: re-read every extension for state that points outside it
  (only `BranchControl` and `ShuntControl` were found to).
- The `linear_solver_plugin` example was not compiled (its header needs its build tree).

