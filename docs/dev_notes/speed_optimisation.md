# Speed optimisation of the Newton-Raphson with outer loops: what is left

**Design note, not documentation.** It lists the performance work still open on a batch run
with OpenLoadFlow's outer loops (`NROuter_*`). It is not part of the built documentation
(`docs/*.rst`).

What is done is documented with the code, not here:

- the static-pivot refactorization (`KLUStaticPivotLinearSolver`, the `*_KLUStaticPivot`
  algorithms): `docs/solvers.rst`, section "static-pivot-refactorization", and the header
  of `KLUStaticPivotSolver.hpp`, with its references;
- the constrained ordering (`constrained_ordering`), which removed the fallback
  factorizations the outer loops caused when they switch a row by value: `docs/solvers.rst`,
  section "constrained-ordering", `OrderingConstraints.hpp`, and the
  `declare_ordering_constraints` step of the component protocol in `NRSystem.hpp`;
- the grid settings `save_binary` used to drop (binary format 22): the `[1.3.0]` changelog.

Companion note: `outer_loops_fixed_sparsity.md` -- why the outer loops keep one Jacobian
pattern per solve and change values only.

## The bench

So that measurements compare from one change to the next:

- one large real grid snapshot, `NROuter_*` with all seven OpenLoadFlow outer loops,
  `tol = 1e-8`, `max_iter = 50`, a DC start, the process pinned to one core (`taskset -c 0`);
- **ContingencyAnalysis**: 100 line N-1 drawn with a fixed seed among the lines closed at both
  ends, `init_from_n_powerflow = True`, `handle_disconnected_grid = True`; and the full N-1
  (`add_all_n1`) with the same settings;
- **InjectionSweep**: 100 rows, every generator's target P scaled by `1 + 0.001 * (k - 50)` and
  every load's by slightly more (a small imbalance for DistributedSlack),
  `init_from_n_powerflow = True`;
- compared: the wall time of `compute()`, the converged rows, the outer and Newton iteration
  counts, the linear-solver counters (`LinearSolverStats`), and the per-row maximum of
  dVm / dVa against the reference algorithm.

The bench scripts read the snapshot and so live outside the repository, and so do the
timings they record: run them before and after a change rather than compare with a number
written here.

Where things stand on it: `NROuter_KLUStaticPivot` with the constrained order runs each of the
three markedly faster than `NROuter_KLU`, close to twice as fast.

## Open items

1. **Profile again.** The last profile (callgrind, `compute()` only) predates the constrained
   ordering. The fallback factorizations it showed are gone, so the refactorization kernel
   and the Newton system (filling J, the residual, `Ybus . V`, `sincos`, the mask positions)
   now carry most of the time. The items below are ranked on the old profile and should be
   re-ranked first.
2. **The fallbacks left on the full N-1.** A handful of rows still go through a fresh
   factorization with the constrained order. Not classified yet: a contingency stranding a
   bus (`handle_disconnected_grid` masking), or a switched row the constraints do not cover
   (a voltage-control group whose path from the regulated bus to the controller crosses more
   than one transformer, the share rows of multi-controller groups, an SVC slope).
3. **A faster refactorization kernel.**
   - The "map" variant of Chen et al. (DATE 2016, reference in `KLUStaticPivotSolver.hpp`):
     precompute the address of every update, no dense work vector, no scatter / gather /
     clearing.
   - Fewer operations: compare the flops of other fill-reducing orderings (COLAMD; AMD with
     BTF on, which the frozen plan would then have to follow) under the same constraints.
4. **Small items.**
   - `_recompute_mask_positions` (`NRSystem.hpp`) rebuilds its tables, with allocations, for
     every batch row whose mask changed; the positions per bus could be computed once per
     batch.
   - `memset` / `malloc` on the hot path, callers not yet identified (hidden behind PLT
     stubs in a release build).
   - `sincos` to rebuild V from (Va, Vm) at every iteration.
5. **The constrained order for KLU.** On `NROuter_KLU` it removes the same fallbacks but
   gains little, because the fill it adds costs a `klu_refactor` nearly what the fallbacks
   did; hence opt-in. Not profiled further: whether a lighter set of constraints keeps most
   of the benefit at less fill.

## Multi-threaded batches (`nb_thread`)

The items above are about one thread. This section is about how a batch scales with
`nb_thread`, measured on a full N-1 (`ContingencyAnalysis`, `NROuterDist_KLUStaticPivot`
and `NROuter_KLUStaticPivot`, `handle_disconnected_grid`, `init_from_n_powerflow`,
`compute_limit_violations`) of large grids on a two-socket machine, `nb_thread` from 1 to
twice the number of logical CPUs. As for the bench above, the scripts and their timings live
outside the repository.

### How a multi-threaded `compute()` runs

`BaseBatchSweep::compute()`, then `_compute_threaded`:

1. on the calling thread, the preprocessing (`preprocessing_time()`): the per-row
   preparation (Ybus edit lists, the connectivity verdict of every contingency, the island
   masks, the slack redistribution of every row, ...), the batch's own "n" solve (ledger,
   Jacobian pattern, analysis and factorization), and `_size_result_buffers`, which sizes
   the result voltage matrix (one row per batch row, one column per bus of the grid, the
   busbars no element uses included, complex) **without zeroing it**;
2. `nb_thread - 1` `std::thread` are spawned (`thread_init_time()` stops here), the
   calling thread taking worker 0;
3. each worker builds its algorithm (`make_thread_algo`), copies Ybus and, with outer
   loops, solves the base case (`warmup_solver`); the workers are kept between two
   `compute()` calls when the base case is reused;
4. the rows come from a `RowSource`: worker `t` solves row `t` first, then takes the next
   row of a counter shared by all the workers (every worker solves at least one row, so each
   builds its solver once, as with the contiguous ranges before). Each worker zeroes a row
   when it takes it (`_zero_result_row`), and the rows it leaves (a worker that threw) when it
   stops; a `compute()` that stops before handing the rows out (a base case that does not
   converge, a throw) zeroes the whole matrix (`ResultMatrixGuard`; `ContinuationSweep`,
   which writes its points itself, zeroes each point's row before writing its solver buses).
   A chained batch
   (`TimeSeries`, which refuses `nb_thread > 1`) would keep contiguous ranges.

### What the sweep showed (before the queue)

- Up to a few dozen threads, the per-row work did not slow down, and the time of the
  parallel part was what the imbalance of the contiguous ranges predicted from the
  single-thread per-row costs: rows next to each other in the contingency list cost alike,
  so some ranges were markedly more expensive than others, and the imbalance grew with
  `nb_thread`.
- The preprocessing did not shrink with `nb_thread` and grew linearly with the number of
  rows (it is small for a one-row batch: the "n" solve, the Jacobian and the grid input are
  not what it cost). Stack samples taken during it all fell in the `memset` that zeroed the
  result matrix. At a few dozen threads and above it was a large share of the wall time.
- Above that, each row's CPU time grows with `nb_thread` (the threads compute more slowly,
  they do not wait), and the wall time stops improving well before the number of physical
  cores. Above the number of logical CPUs, oversubscription makes everything worse,
  thread spawning included.
- The results are not exactly independent of `nb_thread`: a few rows end one Newton or
  outer iteration apart (and a violation value rounds differently). A worker refactorizes
  with the pivot sequence of its last full factorization, which depends on the rows it
  solved before; near-ties then tip either way. With the queue, which worker solves which
  row depends on timing, so this now also varies from one run to the next.

### Done

- **The rows are balanced between the workers** by the shared queue (one row at a time:
  the counter costs nothing next to a row's solve). Simulated on the measured per-row costs,
  the queue removes nearly all of the imbalance; a round-robin assignment would have
  removed most of it, deterministically.
- **The result matrix is no longer zeroed on the calling thread**: the zeroing is done by
  the workers, row by row, in parallel, and a row's pages are first touched by the thread
  that writes it (so they sit on its NUMA node). On a laptop, four threads, a full N-1 of a
  large grid: the preprocessing becomes negligible and the imbalance disappears.

### Open items

1. **Results independent of the schedule.** Starting every row from the base case's pivot
   sequence would make the results independent of which worker solves which row, of
   `nb_thread` and of the run. It needs a save / restore of the numeric factorization in
   every `LinearSolverPolicy` (KLU has no copy of a `klu_numeric`): an interface change of the
   linear solvers, and a cost to measure.
2. **The result matrix, further.** It is still sized for every bus of the grid, and the
   zeroing, now parallel, still writes all of it. Keeping only the solver buses (the
   connected ones) and expanding to every grid bus in `get_voltages()` would divide the
   memory and that traffic, but changes what `get_voltages()`, `share_voltages()` (zero-copy to
   Python, which it would lose), the flow computations and the violation checks read: a few
   hundred lines. Cheaper: a switch not to keep the voltages at all when only the violations or
   the flows are read. The rest of the per-row preparation (connectivity, masks, slack
   redistribution) also grows with the number of rows and runs on one thread; it did not show
   in the samples, but look at it again on the bench now that the zeroing is gone.
3. **The per-worker set-up.** Building the algorithm, copying Ybus and the base-case solve
   (analysis and factorization) are paid once per worker, inside the parallel part, so
   they matter when each worker has few rows. `thread_init_time()` does not count them: it
   times the thread spawning only, while its docstring says it covers building the per-thread
   solvers. Either move the timer or fix the docstring (a few lines), and report the
   per-worker set-up time separately.
4. **The per-row slowdown at high thread counts.** Not explained yet. Candidates: the clock
   frequency falling as more cores are busy, two threads sharing a physical core,
   cache and memory bandwidth (every worker has its own Jacobian, factors and Ybus),
   remote NUMA accesses, allocator contention (per-row vectors, violation lists).
   Needs its own bench: threads pinned to physical cores on one socket, on both sockets,
   then packed on hyperthread pairs; hardware counters (cycles, instructions, last-level
   cache misses) per row; violations off; another allocator (jemalloc / tcmalloc); and
   several processes with fewer threads each against one process with all of them.
5. **Thread spawning.** Every multi-threaded `compute()` spawns and joins its threads; a
   persistent pool would remove that cost, which only shows when the threads outnumber the
   logical CPUs.
6. **Measure the queue on the two-socket bench.** The laptop has few cores; the gain is
   expected to grow with `nb_thread` (the imbalance of the contiguous ranges did), up to where
   item 4 takes over.
