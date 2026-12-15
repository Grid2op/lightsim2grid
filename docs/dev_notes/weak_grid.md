# Weak grids: many `LSGrid`s solving on one frozen structure

**Design note, not documentation. Nothing below is implemented.** It is not part of the
built documentation (`docs/*.rst`); the user-facing page is one of the deliverables (see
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

| shared with the reference, read-only | owned by each weak grid |
|---|---|
| elements, buses, topology, substations | set-points (gen P / V, loads, sgens, storage), slack weights |
| solver bus labelling, pv / pq split, slack set | branch r / x / h, ratio / shift, hence its Ybus values |
| Ybus pattern, Jacobian pattern, the Newton system's layout | statuses, as values |
| the linear solver's symbolic analysis (and the static-pivot plan) | Jacobian values, numeric factors, V, results |
| | outer-loop state, adjoint preparation |

The shared part lives behind a `std::shared_ptr<const ...>`: a weak grid keeps it alive,
so the reference stays a normal grid, free to change or be destroyed afterwards (see
"Decisions").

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

A weak grid solves with its own algorithm, cloned from the reference's (see "Cloning an
algorithm"), so its first solve refactorizes instead of analyzing. It publishes its own
results; `solve_JT` and `sensitivities_JT` work on it as on any grid, on its own
factorization.

## Architecture

### Piece 1: the shared structure and the weak mode (`LSGrid`)

- A frozen-structure object, built from the reference's AC solver-side cache and the
  element layout, held by `std::shared_ptr<const ...>`.
- `LSGrid` gains a weak mode: `weak_copy()` copies the elements' values, points at the
  shared structure, clones the algorithm, and copies the change flags so that a change
  pending on the reference is pending on the copy too.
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
- **`NRAlgo` / `NRSystem`**: a clone copies the ledger, the Jacobian and its value-position
  maps, each extension's state (`MultiSlack`, `Hvdc`, `VoltageControl`), and clones what
  sits behind a `unique_ptr` (the scaling policy). To check, extension by extension:
  whether a member-wise copy is right, or a hand-written clone is needed.
- **`OuterLoopAlgo`**: the loops (cloned, as `set_outer_loops` already does), their
  signature, the reserved controls; the outer state per the decision below.
- **`BaseAlgo::clone()`**, a new virtual returning null by default ("cannot: start cold"),
  forwarded by `OuterLoopAlgo`, `AlgorithmSelector` and the `dist_slack_algorithm`
  example. A plugin-interface change: the three example plugins, `docs/solver_plugin.rst`,
  a `[BREAKING] (C++ / plugins)` entry. 1.3.3 already requires rebuilding plugins.
- **In the batches**: `make_thread_algo` clones the member algorithm, which has just solved
  the base case, instead of building one by name. Each worker then starts with the pattern,
  the shared analysis and (static pivots) the pivot plan.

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
- **Independence.** The reference changed, solved or destroyed after its weak grids were
  made: the weak grids unchanged. Two weak grids changed differently: neither sees the
  other.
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

## Decisions

### Taken

- The reference stays a normal `LSGrid`; weak grids are made from it and are read-only for
  the solver.
- A weak grid starts from a **clone** of the reference's algorithm carrying the analysis.
  (Rejected: a fresh algorithm seeded with the analysis and adopting it after comparing
  patterns. Smaller, but it rebuilds the Newton system at every first solve.)
- A written plan before any code, then one PR per step.

### Open (recommendation first)

1. **One class or two.** The same `LSGrid` type in a weak mode, so every getter,
   `solve_JT` and `sensitivities_JT` work unchanged; or a `WeakLSGrid` class, clearer to
   read but forwarding hundreds of methods.
2. **The reference changing afterwards.** The weak grids keep the structure they were made
   from (shared pointer), the reference is free; or the reference refuses structural
   changes while weak grids exist.
3. **A change outside the structure.** Raise; or turn that weak grid into a normal grid
   (one analysis, counted in the stats).
4. **Outer-loop state of a new weak grid.** Start fresh, as a cold grid does; or resume
   from the reference's end state.
5. **The angle reference's unit going off** (its bus still in the grid). Keep the bus as
   the reference with the unit at zero; or refuse.
6. **Stats.** Count clones that kept an analysis (`nb_analysis_shared`?) and refused
   changes, in `get_linear_solver_stats()` or on the grid.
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
allowing reactivation of elements off in the reference (slots reserved up front);
covering SVCs and HVDC lines.
