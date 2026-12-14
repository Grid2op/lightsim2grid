.. currentmodule:: lightsim2grid.algorithm

.. _solvers_doc:

.. _available-powerflow-solvers:

Available powerflow algorithms
===============================

.. seealso::

   :ref:`algorithm_names` — explains the three distinct meanings of "solver" in lightsim2grid,
   how the :class:`~lightsim2grid.algorithm.AlgorithmType` enum values are named, and the migration
   table from old names (``KLU``, ``SparseLU``, ``DC``, …) to the new canonical names.

Types of powerflow algorithms
------------------------------

LightSim2Grid supports six families of powerflow algorithms:

- **Gauss-Seidel**: :class:`lightsim2grid.algorithm.GaussSeidelAlgo` and
  :class:`lightsim2grid.algorithm.GaussSeidelSynchAlgo`.
  Solve the AC powerflow using the iterative Gauss-Seidel method (see
  `gausspf <https://matpower.org/docs/ref/matpower5.0/gausspf.html>`_ in MATPOWER).

- **DC approximation**: solve the linearised (DC) power-flow equations using a direct sparse
  factorisation.  Up to four linear-solver backends are available:

  - :class:`lightsim2grid.algorithm.DC_SparseLU` — Eigen SparseLU (always available)
  - :class:`lightsim2grid.algorithm.DC_KLU` — SuiteSparse KLU (when compiled with KLU)
  - :class:`lightsim2grid.algorithm.DC_NICSLU` — NICSLU (requires license + source build)
  - :class:`lightsim2grid.algorithm.DC_CKTSO` — CKTSO (requires license + source build)

- **Newton-Raphson (single slack)**: solves the full AC equations with the whole active power
  balancing on the angle reference bus: only the units on that bus share it, and the other units
  that can join the slack are ordinary PV / PQ injections (see :ref:`slack_doc`).
  Available with four linear-solver backends:

  - :class:`lightsim2grid.algorithm.NRSing_SparseLU`
  - :class:`lightsim2grid.algorithm.NRSing_KLU`
  - :class:`lightsim2grid.algorithm.NRSing_NICSLU`
  - :class:`lightsim2grid.algorithm.NRSing_CKTSO`

- **Newton-Raphson (distributed slack)**: solves the full AC equations with the active power
  balancing shared by weight between every unit that can join it, wherever it is (see
  :ref:`slack_doc`). The default. Available with four linear-solver backends:

  - :class:`lightsim2grid.algorithm.NR_SparseLU`
  - :class:`lightsim2grid.algorithm.NR_KLU`
  - :class:`lightsim2grid.algorithm.NR_NICSLU`
  - :class:`lightsim2grid.algorithm.NR_CKTSO`

- **Newton-Raphson with OpenLoadFlow's outer loops** (``NROuter_*``): a single-slack Newton-Raphson wrapped in
  the outer loops of OpenLoadFlow (reactive limits, distributed slack within the units' limits, tap and shunt
  control, ...), see :ref:`outer_loops`. Opt-in, and registered by name only: they are not members of
  :class:`lightsim2grid.algorithm.AlgorithmType` (see :ref:`algorithm_names`).

  - ``NROuter_SparseLU``, ``NROuter_KLU``, ``NROuter_KLUStaticPivot``, ``NROuter_NICSLU``, ``NROuter_CKTSO``
    (the last four when compiled in; ``NROuter_KLUStaticPivot`` is described in :ref:`static-pivot-refactorization`).

  **The logic behind this family: one sparsity pattern for every outer iteration.** The outer loops change the
  problem between two solves (a bus goes from PV to PQ, a tap moves, a shunt section is switched, the active power
  targets are shared again), but they do it **by rewriting values** in a Jacobian whose sparsity pattern never changes.
  The pattern is built once, before the first solve, **by the outer loops themselves, from the data of the grid**: each
  loop of the grid's list *declares* the rows, columns and switchable buses it may need in any of the states it can reach
  (a generator that may switch between PV and PQ gets both forms reserved, a regulating transformer gets its ratio
  column and every row its control may use, a regulating shunt its susceptance column, ...), reading the units that
  can switch, join the slack or regulate from the grid. The pattern is the union of what the loops declared,
  on top of the plain single-slack Newton-Raphson's; what no loop of the list reserved is not in the solve at all.
  As a consequence a solve, however many outer iterations it takes, needs a **single symbolic analysis** (``analyze``)
  and a single numeric factorization, then only ``refactorize`` calls (the refactorization fallback is always on,
  see :ref:`static-pivot-refactorization`); and so does each row of the batch classes (:ref:`batch_outer_loops`).
  Editing the list of loops makes the next solve declare the pattern again, and so analyze again.

- **Fast-Decoupled Powerflow (FDPF)**: the XB and BX variants of the fast-decoupled
  Newton-Raphson method.  Available with four linear-solver backends each:

  - :class:`lightsim2grid.algorithm.FDPF_XB_SparseLU`, :class:`lightsim2grid.algorithm.FDPF_BX_SparseLU`
  - :class:`lightsim2grid.algorithm.FDPF_XB_KLU`, :class:`lightsim2grid.algorithm.FDPF_BX_KLU`
  - :class:`lightsim2grid.algorithm.FDPF_XB_NICSLU`, :class:`lightsim2grid.algorithm.FDPF_BX_NICSLU`
  - :class:`lightsim2grid.algorithm.FDPF_XB_CKTSO`, :class:`lightsim2grid.algorithm.FDPF_BX_CKTSO`

.. warning::
   Algorithms based on ``NICSLU`` and ``CKTSO`` require a compilation from source.
   CKTSO algorithms are (for now) only tested on Linux.

Linear-solver diagnostics: ``LinearSolverStats``
--------------------------------------------------

Every algorithm above is backed by a linear solver (``SparseLU``, ``KLU``, ``NICSLU`` or
``CKTSO``) whose ``analyze``/``factorize``/``refactorize``/``solve`` calls are counted and
timed. Call ``get_linear_solver_stats()`` on a solver (e.g. ``env.backend._grid.get_solver().get_linear_solver_stats()``)
to get a :class:`lightsim2grid.algorithm.LinearSolverStats` with:

- ``nb_analyze`` / ``nb_factorize`` / ``nb_refactorize`` / ``nb_solve`` / ``nb_reset``: how
  many times each was called. These accumulate over the whole lifetime of the solver
  object (not reset every powerflow), so a fallback or failure that fires occasionally is
  distinguishable from one that fires systematically.
- ``nb_refactorize_failed`` / ``nb_fallback_factorize`` / ``nb_fallback_factorize_failed``:
  see :class:`~lightsim2grid.algorithm.NRRefactorRetry_KLU` below. The fallback those two
  last counters describe is also enabled, on whatever algorithm they run, by
  ``ContingencyAnalysis`` / ``ScenarioSweep`` when they mask buses (``handle_disconnected_grid``)
  or switch a bus PV / PQ (generator contingencies): such value-level edits can move a pivot
  that a fixed-pivot refactorize (KLU) then finds at zero.
- ``timer_initialize`` / ``timer_factor`` / ``timer_refactor`` / ``timer_solve``: matching
  durations, reset every ``compute_pf``/``compute_pf_dc`` call like
  :class:`~lightsim2grid.algorithm.TimerJac` (returned by ``get_timers_jacobian()``), which
  these numbers also feed into.

The two-linear-solver Fast-Decoupled family (``FDPF_XB_*``/``FDPF_BX_*``) exposes this per
solver instead, as ``get_linear_solver_stats_bp()`` / ``get_linear_solver_stats_bpp()``
(for B' and B'' respectively) on the concrete solver object.

Retrying a failed refactor: ``NRRefactorRetry_*``
----------------------------------------------------

:class:`lightsim2grid.algorithm.NRRefactorRetry_KLU`,
:class:`~lightsim2grid.algorithm.NRRefactorRetry_CKTSO` and
:class:`~lightsim2grid.algorithm.NRRefactorRetry_NICSLU` are Newton-Raphson (distributed slack)
variants of :class:`~lightsim2grid.algorithm.NR_KLU` / ``NR_CKTSO`` / ``NR_NICSLU``: if a
Jacobian ``refactorize()`` call fails, they fall back to a full ``factorize()`` (reusing the
existing symbolic factorization) before reporting an error, instead of failing immediately.
This is a defensive measure recommended by SuiteSparse's own documentation for KLU,
generalized here to any linear solver with a real factorize/refactorize distinction.

.. note::
   There is no ``NRRefactorRetry_SparseLU``: Eigen's ``SparseLU`` has no cheaper
   "reuse pivot order" refactor -- its ``factorize()`` and ``refactorize()`` are already
   the same call, so the fallback would be a no-op.

.. note::
   These are registered by name only (not part of the :class:`~lightsim2grid.algorithm.AlgorithmType`
   enum), the same way externally-loaded algorithm plugins are -- select them with
   ``grid.change_algorithm("NRRefactorRetry_KLU")`` rather than via ``AlgorithmType``.

Use :class:`~lightsim2grid.algorithm.LinearSolverStats` (``get_linear_solver_stats()``, see
above) to inspect how often the fallback actually fires: ``nb_refactorize_failed`` and
``nb_fallback_factorize`` stay at ``0`` on a grid where refactor never fails.

.. _static-pivot-refactorization:

KLU with a static-pivot refactorization: ``*_KLUStaticPivot``
---------------------------------------------------------------

:class:`lightsim2grid.algorithm.NR_KLUStaticPivot` (distributed slack),
:class:`~lightsim2grid.algorithm.NRSing_KLUStaticPivot` (single-slack) and
:class:`~lightsim2grid.algorithm.NROuter_KLUStaticPivot` (with OpenLoadFlow's outer loops) are
the ``*_KLU`` algorithms with a different refactorization. A Newton solve factorizes its
Jacobian once and then refactorizes it at every iteration, on the same sparsity pattern; a
batch (:class:`~lightsim2grid.contingencyAnalysis.ContingencyAnalysis`,
``InjectionSweep``, ...) does so thousands of times on one symbolic analysis, so
refactorization is where the time goes.

- The **factorization** is KLU's (``klu_factor``), which chooses the pivots. KLU's
  block-triangular preordering is turned off, so that the factorization is one block.
- Every **refactorization** keeps the row and column permutations and the nonzero pattern
  of L and U of that factorization, and recomputes their values with the left-looking
  column algorithm of Gilbert and Peierls: no pivot search, no symbolic step, no row
  scaling. It is the numerical work of KLU's ``klu_refactor``, without the scaling and the
  storage that function goes through on every call.
- A frozen pivot order can turn bad when the values change. A zero or non-finite pivot
  rejects the refactorization; when the refactorization fallback is on (``NROuter_*`` and
  the batch algorithms switch it on), so does a reciprocal pivot growth below the threshold
  OpenLoadFlow uses, as with KLU. A rejected refactorization is redone as a factorization,
  which chooses new pivots.
- The **ordering** is AMD's, with constraints that keep those rejections away from the rows
  the outer loops switch by value: see :ref:`constrained-ordering`. It is on by default for
  the ``*_KLUStaticPivot`` algorithms.

The results agree with the ``*_KLU`` algorithms to round-off, not bit for bit (the
ordering differs, without the block-triangular step and with the constraints, and so
does the rounding, without the row scaling). The algorithms are opt-in, and registered by name only: select them with
``grid.change_algorithm("NROuter_KLUStaticPivot")``. DC and fast-decoupled algorithms
factorize their matrices once per solve and have no ``*_KLUStaticPivot`` variant.

The algorithm is published; this implementation follows:

- J. R. Gilbert, T. Peierls, "Sparse Partial Pivoting in Time Proportional to Arithmetic
  Operations", *SIAM Journal on Scientific and Statistical Computing* 9(5):862-874, 1988.
  https://doi.org/10.1137/0909058 -- the left-looking column algorithm.
- T. A. Davis, E. Palamadai Natarajan, "Algorithm 907: KLU, A Direct Sparse Solver for
  Circuit Simulation Problems", *ACM Transactions on Mathematical Software* 37(3), article
  36, 2010. https://doi.org/10.1145/1824801.1824814 -- the ordering and the first
  factorization.
- E. Palamadai Natarajan, "KLU -- A High Performance Sparse Linear Solver for Circuit
  Simulation Problems", MS thesis, University of Florida, 2005.
  https://ufdcimages.uflib.ufl.edu/UF/E0/01/17/21/00001/palamadai_e.pdf -- refactorization
  on the same permutations and nonzero pattern of L and U, and the reciprocal pivot growth.
- X. Chen, L. Xia, Y. Wang, H. Yang, "Sparsity-Oriented Sparse Solver Design for Circuit
  Simulation", DATE 2016, pp. 1580-1585. https://doi.org/10.3850/9783981537079_0839 --
  refactorization without pivoting on a fixed pattern.
- X. Chen, Y. Wang, H. Yang, "NICSLU: An Adaptive Sparse Matrix Solver for Parallel Circuit
  Simulation", *IEEE Transactions on Computer-Aided Design of Integrated Circuits and
  Systems* 32(2):261-274, 2013. https://doi.org/10.1109/TCAD.2012.2217964.
- B. Bruned, J. Mahseredjian et al., "Sparse solver application for parallel real-time
  electromagnetic transient simulations", *Electric Power Systems Research* 223:109585,
  2023. https://doi.org/10.1016/j.epsr.2023.109585 -- a refactorization stopped on an
  invalid pivot, followed by a full factorization.

.. _constrained-ordering:

Ordering for the rows the outer loops switch: ``constrained_ordering``
------------------------------------------------------------------------

A Newton-Raphson that runs outer loops (``NROuter_*``, and the batch classes built on them)
keeps one Jacobian sparsity pattern for the whole solve: when a loop changes the role of a
bus or a controller, it rewrites the values of some rows and leaves the pattern alone (see
:ref:`static-pivot-refactorization` for why the pattern matters). Some of these rows switch
between two forms, each with its single entry on a different column:

- the voltage row of a remote voltage control: "Vm(regulated bus) = target" while the
  controllers regulate, "Q of the controller = held value" once they are frozen at a
  reactive limit;
- the voltage row of a transformer (or shunt) voltage control: "Vm(bus) = target" while the
  ratio (or section) moves, "ratio = held value" once it is held.

A refactorization reuses the pivot order the last factorization chose. Chosen with the row
in one form, the pivot sits on the entry the other form sets to zero, and every switch
then turns into a zero pivot, a rejected refactorization and a full factorization (the
fallback of ``set_refactor_fallback``). On a batch where each row switches a few controls,
these fallbacks can cost as much as the rest of the solve.

**What the ordering does.** The rows above can keep one valid pivot in both forms, provided
the Vm columns of the buses involved are eliminated before them. Eliminating those columns
(their pivot is on the bus' Q row, which never switches) fills in the switched row's other
entry: in the "Vm = target" form the row then has a nonzero entry on the controller's
column as well, and the pivot chosen there stays valid when the row switches. Each Newton
component that owns such a row declares it, with the Vm columns it must follow:

- ``VoltageControl``: a group whose voltage row may be held, after the Vm columns of the
  regulated bus and of the controllers' buses. A group of several controllers also keeps its
  Q columns in the controllers' order: holding the first controller rewrites a sharing row
  into "Q of the first controller = held value", whose pivot is filled in only if that
  controller's column is eliminated before the others;
- ``BranchControl`` (transformer voltage control) and ``ShuntControl``: each group's rows,
  after the Vm column of the bus it regulates.

**How it is computed.** The solver runs AMD on the pattern of the Jacobian, as usual, then
moves each constrained index down to just after the last Vm column it must follow (the Q
columns of a multi-controller group together, in order, after the last of the group's
columns), and hands that order to KLU (``klu_analyze_given``). Only the constrained indices move, and
only downwards, so the fill this adds stays local. Moving the Vm columns up instead would
pull large parts of the grid forward with them and cost far more fill. The order is
symmetric (rows and columns permuted alike), and KLU's block-triangular preordering is
turned off, since it would reorder the blocks behind the constraints.

**When it applies.** A system with no such row (no outer loop that can switch one, or no
outer loop at all) declares no constraint, and the ordering is AMD's as before, at no cost.
With constraints, each refactorization has a little more fill, which the factorizations it
saves usually outweigh by far for a static-pivot solver, and only roughly compensate for
KLU, whose refactorization costs more per entry.

**Defaults.** It is **on** for ``NR_KLUStaticPivot``, ``NRSing_KLUStaticPivot`` and
``NROuter_KLUStaticPivot``, and **off** for the ``*_KLU`` algorithms, so that their results
stay what they were, bit for bit. Either can be switched with ``constrained_ordering``, on a
solver object or as the fifth entry of the Newton's ``int_params`` in an
:class:`~lightsim2grid.algorithm.AlgoConfig`, which a grid copy and the batch classes keep.
Only the KLU-based algorithms take it: setting it on another one raises. It takes effect on
the next solve, which analyzes the Jacobian again. The results agree with the order off to round-off, not bit for bit. Whether it helps shows in
:class:`~lightsim2grid.algorithm.LinearSolverStats`: ``nb_fallback_factorize`` drops.

.. code-block:: python

    from lightsim2grid.algorithm import NROuter_KLU
    solver = NROuter_KLU()
    solver.constrained_ordering = True

    # on a grid, hence on the batch classes built from it
    grid.change_algorithm("NROuter_KLU")
    config = grid.get_ac_algo_config()
    int_params = list(config.int_params)
    int_params[4] = 1  # constrained_ordering
    config.int_params = int_params
    grid.set_ac_algo_config(config)

**The ordering it starts from: ``fill_reducing_ordering``.** The constrained indices move in a
fill-reducing order of the Jacobian, AMD's by default. ``fill_reducing_ordering =
FillReducingOrdering.MinFill`` starts instead from a minimum-fill ordering: each step eliminates
the index whose elimination creates the fewest new nonzeros (the third scheme of Tinney and
Walker, [TW1967]_, on the elimination graph of [Rose1972]_). On power-flow Jacobians it usually
gives somewhat fewer operations per refactorization than AMD, for an analysis that costs more:
it pays when one analysis serves many refactorizations, as in the batch classes. The results
agree with AMD's order to round-off, not bit for bit, and the pivots the refactorizations meet
are not the same, so on a given grid the number of fallbacks can change.
It is independent of ``constrained_ordering`` (with the latter off, the solver orders with
minimum fill and no constraint, without KLU's block-triangular preordering), off by default, and
only the KLU-based algorithms take it. In an :class:`~lightsim2grid.algorithm.AlgoConfig` it is
bit 1 of the Newton's fifth ``int_params`` entry, ``constrained_ordering`` being bit 0:

.. code-block:: python

    from lightsim2grid.algorithm import NROuter_KLUStaticPivot, FillReducingOrdering
    solver = NROuter_KLUStaticPivot()
    solver.fill_reducing_ordering = FillReducingOrdering.MinFill

    # on a grid: constrained ordering (bit 0) and minimum fill (bit 1)
    int_params[4] = 1 | 2
    config.int_params = int_params
    grid.set_ac_algo_config(config)

Building the precedences into the ordering itself, so that an index becomes a candidate only once
the Vm columns it follows are eliminated, was tried with both minimum degree and minimum fill:
it did not give less fill than moving the indices afterwards.

.. [TW1967] W. F. Tinney, J. W. Walker, "Direct solutions of sparse network equations by
   optimally ordered triangular factorization", *Proceedings of the IEEE* 55(11):1801-1809, 1967.
.. [Rose1972] D. J. Rose, "A graph-theoretic study of the numerical solution of sparse positive
   definite systems of linear equations", in R. C. Read (ed.), *Graph Theory and Computing*,
   Academic Press, 1972, pp. 183-217.

Default algorithm selection
------------------------------

By default, when KLU is available, lightsim2grid uses:

- :class:`~lightsim2grid.algorithm.NR_KLU` (AC, the slack distributed), whatever the number of
  units that can join the slack
- :class:`~lightsim2grid.algorithm.DC_KLU` (DC approximation)

When KLU is not available (e.g. installed from PyPI without a source build), it falls back to:

- :class:`~lightsim2grid.algorithm.NR_SparseLU`
- :class:`~lightsim2grid.algorithm.DC_SparseLU`

Correspondence between class and ``AlgorithmType`` enum
---------------------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Python class
     - ``AlgorithmType`` enum value
   * - :class:`~lightsim2grid.algorithm.GaussSeidelAlgo`
     - ``AlgorithmType.GaussSeidel``
   * - :class:`~lightsim2grid.algorithm.GaussSeidelSynchAlgo`
     - ``AlgorithmType.GaussSeidelSynch``
   * - :class:`~lightsim2grid.algorithm.DC_SparseLU`
     - ``AlgorithmType.DC_SparseLU``
   * - :class:`~lightsim2grid.algorithm.DC_KLU`
     - ``AlgorithmType.DC_KLU``
   * - :class:`~lightsim2grid.algorithm.DC_NICSLU`
     - ``AlgorithmType.DC_NICSLU``
   * - :class:`~lightsim2grid.algorithm.DC_CKTSO`
     - ``AlgorithmType.DC_CKTSO``
   * - :class:`~lightsim2grid.algorithm.NRSing_SparseLU`
     - ``AlgorithmType.NRSing_SparseLU``
   * - :class:`~lightsim2grid.algorithm.NRSing_KLU`
     - ``AlgorithmType.NRSing_KLU``
   * - :class:`~lightsim2grid.algorithm.NRSing_NICSLU`
     - ``AlgorithmType.NRSing_NICSLU``
   * - :class:`~lightsim2grid.algorithm.NRSing_CKTSO`
     - ``AlgorithmType.NRSing_CKTSO``
   * - :class:`~lightsim2grid.algorithm.NR_SparseLU`
     - ``AlgorithmType.NR_SparseLU``
   * - :class:`~lightsim2grid.algorithm.NR_KLU`
     - ``AlgorithmType.NR_KLU``
   * - :class:`~lightsim2grid.algorithm.NR_NICSLU`
     - ``AlgorithmType.NR_NICSLU``
   * - :class:`~lightsim2grid.algorithm.NR_CKTSO`
     - ``AlgorithmType.NR_CKTSO``
   * - :class:`~lightsim2grid.algorithm.FDPF_XB_SparseLU`
     - ``AlgorithmType.FDPF_XB_SparseLU``
   * - :class:`~lightsim2grid.algorithm.FDPF_BX_SparseLU`
     - ``AlgorithmType.FDPF_BX_SparseLU``
   * - :class:`~lightsim2grid.algorithm.FDPF_XB_KLU`
     - ``AlgorithmType.FDPF_XB_KLU``
   * - :class:`~lightsim2grid.algorithm.FDPF_BX_KLU`
     - ``AlgorithmType.FDPF_BX_KLU``
   * - :class:`~lightsim2grid.algorithm.FDPF_XB_NICSLU`
     - ``AlgorithmType.FDPF_XB_NICSLU``
   * - :class:`~lightsim2grid.algorithm.FDPF_BX_NICSLU`
     - ``AlgorithmType.FDPF_BX_NICSLU``
   * - :class:`~lightsim2grid.algorithm.FDPF_XB_CKTSO`
     - ``AlgorithmType.FDPF_XB_CKTSO``
   * - :class:`~lightsim2grid.algorithm.FDPF_BX_CKTSO`
     - ``AlgorithmType.FDPF_BX_CKTSO``

Usage
------

The preferred way to select an algorithm is to pass ``algo_type`` when creating the backend:

.. code-block:: python

    import grid2op
    import lightsim2grid
    from lightsim2grid import LightSimBackend
    from lightsim2grid.algorithm import AlgorithmType

    env_name = "l2rpn_case14_sandbox"
    env = grid2op.make(env_name,
                       backend=LightSimBackend(algo_type=AlgorithmType.NR_KLU))

You can also change the algorithm after creation, using :func:`lightsim2grid.lightSimBackend.LightSimBackend.set_algo_type`:

.. code-block:: python

    import grid2op
    import lightsim2grid
    from lightsim2grid import LightSimBackend
    from lightsim2grid.algorithm import AlgorithmType

    env_name = "l2rpn_case14_sandbox"
    env = grid2op.make(env_name, backend=LightSimBackend())

    # switch to Gauss-Seidel
    env.backend.set_algo_type(AlgorithmType.GaussSeidel)

    # inspect which algorithms are available in this build
    print(env.backend._grid.available_algorithm_names())

    # tune solver parameters
    env.backend.set_solver_max_iter(10000)
    env.backend.set_tol(1e-7)

.. warning::

   Do not call ``env.backend._grid.change_algorithm(...)`` directly: ``env.reset()``
   rebuilds ``env.backend._grid`` from scratch and re-applies whatever algorithm was
   last set through :func:`~lightsim2grid.lightSimBackend.LightSimBackend.set_algo_type`
   (or the ``algo_type`` kwarg at creation), so a change made directly on ``_grid`` is
   silently reverted on the next reset. Always go through ``set_algo_type`` (or the
   ``algo_type`` kwarg) so the change survives resets.

.. note::

   For the complete list of available algorithm types, see :class:`lightsim2grid.algorithm.AlgorithmType`.
   For an explanation of the naming convention and the three distinct meanings of "solver", see
   :ref:`algorithm_names`.


Fine-tuning the Newton-Raphson iteration
------------------------------------------

Every Newton-Raphson-based algorithm above (all the ``NR_*`` / ``NRSing_*`` classes) supports two
independent, orthogonal knobs controlling *how* each iteration is taken:

- :class:`~lightsim2grid.algorithm.ScalingPolicyType` -- whether/how the raw Newton step
  ``(dVa, dVm)`` is scaled down before being applied:

  - ``NoScaling`` (default): the full step is applied (fastest per iteration, but can
    overshoot on a badly-conditioned grid).
  - ``MaxVoltageChange``: clamps the step so it never exceeds ``max_dVa`` (rad) /
    ``max_dVm`` (pu).
  - ``LineSearch``: an Armijo backtracking line search (constants ``ls_c`` / ``ls_rho``).
  - ``Iwamoto``: the Iwamoto optimal multiplier (bounded by ``iw_mu_min`` / ``iw_mu_max``).

- :class:`~lightsim2grid.algorithm.RefactorPolicyType` -- whether the Jacobian is fully
  rebuilt and refactorized every iteration:

  - ``AlwaysRefactor`` (default): rebuild and refactorize ``J`` every iteration.
  - ``EveryN``: refactorize only every ``refactor_every_n`` iterations, updating values
    only (cheaper, at the cost of a slightly stale factorization) in between.
  - ``Chord``: build and factorize ``J`` once, on the first iteration, then reuse that
    factorization for every subsequent one (the "chord method").

The per-policy parameters (``max_dVa``, ``max_dVm``, ``ls_c``, ``ls_rho``, ``ls_max_iter``,
``iw_mu_min``, ``iw_mu_max``, ``refactor_every_n``) are only read by their corresponding
policy; changing them has no effect while a different policy is active.

Before the first iteration, every regulated bus has its voltage magnitude set to its set-point.
Step damping cannot soften that move. For the buses a voltage-control group regulates (a bus
regulated from elsewhere, by an SVC, or by several controllers at least one of which is remote)
the magnitude is itself an unknown of the Newton-Raphson, so the move is optional: with
``LSGrid.set_keep_vinit_at_group_controlled_buses(True)`` they keep their starting magnitude and
the voltage-control equations bring them to the set-point, damped along with the rest of the step
under ``MaxVoltageChange``. The solution is the same. It helps when a small controller regulates a
stiff bus: setting that bus to its target up front can make every damped step tiny. ``dc_pf``
honours the option as well, so a DC seed computed with it on can be handed to ``ac_pf`` as is; set
it before calling ``dc_pf``, not only before ``ac_pf``. The batch
algorithms inherit the option from the grid they are built from, and have a
``keep_vinit_at_group_controlled_buses`` property of their own.

``LSGrid.set_uniform_voltage_start(True)`` goes further, the way OpenLoadFlow's uniform start does:
the Newton-Raphson starts every bus from the magnitude passed to ``ac_pf``, the held ones included
(PV buses, the slack). Their targets are still what the solve reaches. The first mismatch and Jacobian
are evaluated at the magnitudes passed, and the held magnitudes move to their targets within that
first step, the rest of the grid following through the Jacobian. Later iterations are unchanged. It
helps when a held bus is tied to another bus by a very low impedance branch: starting only the held
end at its target puts a large flow on that branch, and the first step can throw the rest of the grid
out of reach. A warm start, or a start that already converges, is not affected. That first step is
never damped, and the distributed-slack, voltage-control and HVDC rows do not see the targets move in
it. Only the Newton-Raphson algorithms (outer loops included) read the option; the FDPF,
Gauss-Seidel and DC solve as before. The batch algorithms inherit it and have a
``uniform_voltage_start`` property of their own: their "n" solve and every row starting from the
voltage passed take the uniform start, a row starting from a solved state (the "n" solve's with
``init_from_n_powerflow``, the previous row's in a time series) does not.
With grid2op, set it on the backend rather than on its grid, so that ``env.reset()`` keeps it:
``LightSimBackend(uniform_voltage_start=True)`` or ``env.backend.set_uniform_voltage_start(True)``.
The option is about the first solve only. The ``NROuter_*`` algorithms always take the same lifted first step, with
or without the option, for a bus an outer loop gave its voltage control back between two solves: it starts from the
magnitude it had and reaches its target within that step (see :ref:`outer-loops-back-to-pv` in :doc:`outer_loops`).

A generator an outer loop froze at a reactive limit (``LSGrid.set_gen_can_be_pv``, its voltage
regulation off) is an ordinary PQ machine for the Newton-Raphson. When it would regulate a REMOTE
bus if released, ``LSGrid.set_hold_frozen_regulators(True)`` keeps it in the voltage-control group
of that bus instead, held at the reactive output it was frozen at: it has a reactive unknown of its
own, and the row that would share the group's reactive power with it (or the group's voltage row,
when every controller of the group is held) reads "Q = frozen output". The solution is the same as
without the option. The point is the Jacobian: a tool reusing it -- a batch that releases the
machine on some rows only, as an outer loop would -- can do so by rewriting values, without
touching its sparsity pattern. ``LSGrid.get_controller_held_solver`` says which controllers are
held. A held machine the formulation cannot express (its own bus with no reactive equation, a
set-point other than its group's, a group holding an SVC) is left out, never an error. The option
is AC only, inherited by the batch algorithms like the one above, and off by default.

Setting the policy on a raw solver object (see :ref:`use-solver`) is direct:

.. code-block:: python

    from lightsim2grid.algorithm import NR_KLU, ScalingPolicyType, RefactorPolicyType

    solver = NR_KLU()
    solver.set_scaling_policy(ScalingPolicyType.LineSearch)
    solver.set_refactor_policy(RefactorPolicyType.EveryN)
    solver.set_refactor_every_n(5)

When going through a grid2op / :class:`~lightsim2grid.lightSimBackend.LightSimBackend` powerflow,
use :func:`~lightsim2grid.lightSimBackend.LightSimBackend.get_ac_algo_config` /
:func:`~lightsim2grid.lightSimBackend.LightSimBackend.set_ac_algo_config` (and their ``_dc_``
counterparts for the DC solver) instead, which read/write a serialisable
:class:`~lightsim2grid.algorithm.AlgoConfig`:

.. code-block:: python

    import grid2op
    from lightsim2grid import LightSimBackend
    from lightsim2grid.algorithm import ScalingPolicyType

    env = grid2op.make("l2rpn_case14_sandbox", backend=LightSimBackend())

    config = env.backend.get_ac_algo_config()
    # config.int_params  == [ScalingPolicyType, RefactorPolicyType, ls_max_iter, refactor_every_n,
    #                        ordering flags: constrained_ordering | 2 * (fill_reducing_ordering == MinFill)]
    #                       (an NROuter_* appends resume_outer_state)
    # config.real_params == [max_dVa, max_dVm, ls_c, ls_rho, iw_mu_min, iw_mu_max,
    #                        rgrowth_threshold]

    int_params = list(config.int_params)
    int_params[0] = int(ScalingPolicyType.LineSearch)
    config.int_params = int_params  # reassign the whole list, see warning below
    env.backend.set_ac_algo_config(config)

To scale the steps as OpenLoadFlow does for some pypowsybl load flow parameters, without
editing the lists by hand, use ``set_olf_algo_config`` (see :ref:`the outer loops page
<outer-loops-pypowsybl>`).

Unlike calling ``env.backend._grid.set_ac_algo_config(...)`` directly, which is silently
reverted on the next ``env.reset()``, going through the
:class:`~lightsim2grid.lightSimBackend.LightSimBackend` methods above remembers the
customization so it is re-applied after every ``env.reset()`` and preserved by
``backend.copy()``.

.. warning::

   ``AlgoConfig.int_params`` / ``real_params`` are plain lists returned **by value**:
   ``config.int_params[0] = ...`` silently does nothing, because it mutates a temporary
   copy, not the object's actual state. You must build the new list and reassign the
   whole attribute (``config.int_params = int_params``, as above) for the change to take
   effect.

Detailed API
-------------

.. automodule:: lightsim2grid.algorithm
    :members:
    :autosummary:

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
