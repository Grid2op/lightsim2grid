// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// containst he help message of some common functions (not to write them dozens of time)

#include "help_fun_msg.hpp"

namespace ls2g {

namespace {

// The docstring of an `_internal` twin: what it is a view of, then what that entails, the same
// for all of them. `twin`: how to name the method that copies; `rebuilt_by`: what can rebuild
// what the view shows.
std::string internal_twin_doc(const std::string & twin, const std::string & what, const std::string & rebuilt_by,
                              const std::string & note = std::string())
{
    return R"mydelimiter(
    The same as )mydelimiter" + twin + R"mydelimiter(, without the copy:
    a read only view of )mydelimiter" + what + R"mydelimiter(.

    .. warning::
        **Using it correctly is your own responsibility, and misused it can corrupt memory**
        (see :ref:`internal_methods`). The view is valid only until a later call rebuilds what
        it shows, and nothing checks it: read afterwards, it reads freed memory. That is
        undefined behaviour: stale values, garbage, a crash, or corrupted memory. The view keeps
        its owner alive, which prevents none of it. Among the calls that rebuild it:
        )mydelimiter" + rebuilt_by + R"mydelimiter(.

        Read it right after the call that produced it, before any other call on its owner, copy
        (``.copy()``) whatever you keep, and never make it writeable. When in doubt, use
        )mydelimiter" + twin + R"mydelimiter(, which copies.
)mydelimiter" + note + R"mydelimiter(
    .. versionadded:: 1.3.0

)mydelimiter";
}

// what can rebuild the buffer an `_internal` view shows
const char * const grid_rebuilt_by = "a powerflow after a change of topology, a reset of the solver, a change of algorithm";
const char * const algo_rebuilt_by = "its next ``compute_pf`` or ``solve``, a ``reset``";

// what is particular to the Jacobian's twins
const char * const jacobian_note = R"mydelimiter(
    .. note::
        For a Newton-Raphson only, as the Jacobian it views. An algorithm loaded from a plugin
        gives a copy instead: lightsim2grid cannot know where such an algorithm keeps its
        Jacobian, which may not outlive the call.
)mydelimiter";

}  // namespace

const std::string DocSolver::get_J_python = R"mydelimiter(
    Returns the Jacobian matrix used for solving the powerflow as a scipy sparse CSC matrix matrix of real number.

    The "jacobian" matrix is only available for some powerflow (the one based on the Newton Raphson algorithm)
    and we provide it only for the last computed iteration.

    .. note::
        It is using the "solver" labelling, as this is accessed from the solvers. Unlike
        :func:`get_Va`/:func:`get_Vm`, the Jacobian has no "gridmodel" labelled equivalent on
        :class:`lightsim2grid.network.LSGrid` -- only :func:`lightsim2grid.network.LSGrid.get_J_solver`,
        which keeps the solver labelling.

    .. seealso::
        This function should be equal to :func:`lightsim2grid.network.LSGrid.get_J_solver`

)mydelimiter";

const std::string DocSolver::get_Va = R"mydelimiter(
    Returns the voltage angles for each buses as a numpy vector of real number.

    .. note::
        It is using the "solver" labelling, as this is accessed from the solvers.

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.get_Va` for the same things, but rather using 
        the "gridmodel" labelling.

    .. seealso::
        This function should be equal to :func:`lightsim2grid.network.LSGrid.get_Va_solver`

)mydelimiter";

const std::string DocSolver::get_Vm = R"mydelimiter(
    Returns the voltage magnitude for each buses as a numpy vector of real number.

    .. note::
        It is using the "solver" labelling, as this is accessed from the solvers.

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.get_Vm` for the same things, but rather using 
        the "gridmodel" labelling.

    .. seealso::
        This function should be equal to :func:`lightsim2grid.network.LSGrid.get_Vm_solver`
)mydelimiter";

const std::string DocSolver::get_V = R"mydelimiter(
    Returns the complex voltage for each buses as a numpy vector of complex number.    
    
    .. note::
        It is using the "solver" labelling, as this is accessed from the solvers.

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.get_V` for the same things, but rather using 
        the "gridmodel" labelling.

    .. seealso::
        This function should be equal to :func:`lightsim2grid.network.LSGrid.get_V_solver`
)mydelimiter";

const std::string DocSolver::get_Va_internal = internal_twin_doc(
    "``get_Va``", "the voltage angles the algorithm holds", algo_rebuilt_by);
const std::string DocSolver::get_Vm_internal = internal_twin_doc(
    "``get_Vm``", "the voltage magnitudes the algorithm holds", algo_rebuilt_by);
const std::string DocSolver::get_V_internal = internal_twin_doc(
    "``get_V``", "the complex voltages the algorithm holds", algo_rebuilt_by);
const std::string DocSolver::get_J_internal = internal_twin_doc(
    "``get_J``", "the Jacobian the algorithm holds", algo_rebuilt_by, jacobian_note);

const std::string DocSolver::get_error = R"mydelimiter(
    Returns the error encountered by the solver during the last ``compute_pf`` / ``solve`` call,
    as a :class:`lightsim2grid.algorithm.ErrorType` value (``ErrorType.NoError``, ie 0, when nothing
    went wrong).

    .. note::
        Reaching ``max_iter`` without meeting the requested tolerance is itself reported as an
        error here (``ErrorType.TooManyIterations``), so :func:`converged` (which is exactly
        ``get_error() == ErrorType.NoError``) is ``False`` in that case too.

    See :class:`lightsim2grid.algorithm.ErrorType` for the full list of possible values and what each
    one means.
)mydelimiter";

const std::string DocSolver::get_nb_iter = R"mydelimiter(
    Returns the number of iterations effectively performed by the solver (> 0 integer).
)mydelimiter";
const std::string DocSolver::reset = R"mydelimiter(
    Reset the solver. In this context this will clear all data used by the solver. It is mandatory to do it each time the `Ybus` matrix 
    (or any of the `pv`, or `pq` or `ref` indices vector are changed).
)mydelimiter";
const std::string DocSolver::converged = R"mydelimiter(
    Whether the last solve ended without any error (:func:`get_error` is ``ErrorType.NoError``).

    A solve flagged ``ErrorType.ActivePowerUnbalanced`` converged -- its voltages are a solution,
    only the balance of the grid's elements is not met -- but reads ``False`` here: check
    :func:`get_error` to tell it from a solve that failed.
)mydelimiter";

const std::string DocSolver::compute_pf = R"mydelimiter(
    Function used to perform a powerflow.

    see section :ref:`available-powerflow-solvers` for more information about these. 

    .. note::
        This python-facing method (also available as ``solve``) validates its inputs before doing
        anything else: a non-square ``Ybus``, a size mismatch between ``Ybus`` / ``V`` / ``Sbus`` /
        ``slack_weights``, an out-of-range id in ``slack_ids`` / ``pv`` / ``pq``, a bus listed in more
        than one of them, an empty ``slack_ids``, a negative ``max_iter`` (0 is accepted: it returns
        the pre-iteration state, before any Newton-Raphson / Gauss-Seidel step), or a non-finite or
        non-positive ``tol_pu`` all raise a clean ``RuntimeError`` (or ``IndexError`` for out-of-range
        ids) instead of touching the underlying solver. This validation is skipped on the internal
        C++ code path used by :class:`lightsim2grid.network.LSGrid` and the batch solvers
        (:class:`~lightsim2grid.contingencyAnalysis.ContingencyAnalysis`,
        :class:`~lightsim2grid.timeSerie.TimeSerie`, security analysis), which build these arrays
        themselves and call the solver many times in a loop: paying this check on every call there
        would be pure overhead, so it is only performed at this python entry point.

    Parameters
    ------------
    Ybus: ``scipy.sparse`` matrix, CSC format
        The admittance matrix of the system
    V: ``numpy.ndarray``, vector of complex numbers
        The initial guess (and final result) for the complex angle at each bus (it is modified during the computation :)
    Sbus: ``numpy.ndarray``, vector of complex numbers
        Complex power injected at each bus
    slack_ids: ``numpy.ndarray``, vector of integers
        Gives all the ids of the buses participating to the distributed slack bus. [might be ignore by some solvers]
    slack_weights: ``numpy.ndarray``, vector of real numbers
        For each bus taking part in the distributed slack, it gives its coefficient
    pv: ``numpy.ndarray``, vector of integers
        Index of the pv buses
    pq: ``numpy.ndarray``, vector of integers
        Index of the pq buses
    max_iter: ``int``
        Maximum number of iterations performed by the solver. [might be ignore by some solvers]
    tol_pu: ``float``
        Solver tolerance (*eg* 1e-8) [might be ignore by some solvers], **in per unit** (not in MVA):
        the solver has converged when the infinity norm of the mismatch vector (the largest active
        or reactive mismatch of any bus) is below ``tol_pu``. It only sees per-unit inputs and has
        no notion of ``sn_mva``, so it compares the per-unit mismatch with ``tol_pu`` as is. This differs from the ``tol`` of
        :func:`lightsim2grid.network.LSGrid.ac_pf`, of the batch algorithms and of
        :class:`lightsim2grid.lightSimBackend.LightSimBackend`, which is in MVA: to reproduce
        their criterion here, pass ``tol / sn_mva``.

    Examples
    ---------
    Some detailed examples are provided in section :ref:`available-powerflow-solvers` of the documentation.

)mydelimiter";

const std::string DocSolver::compute_pf_dc = R"mydelimiter(
    Function used to perform a DC powerflow, with a DC solver (``DC_KLU``, ``DC_SparseLU``, ...).
    The AC entry point :func:`compute_pf` (or ``solve``) refuses a DC solver.

    Its inputs are validated as those of :func:`compute_pf` are.

    Parameters
    ------------
    Bbus: ``scipy.sparse`` matrix of real numbers, CSC format
        The DC susceptance matrix of the system
    V: ``numpy.ndarray``, vector of complex numbers
        The initial guess: the magnitudes are kept, the angles are computed
    Pbus: ``numpy.ndarray``, vector of real numbers
        Active power injected at each bus (per unit)
    slack_ids: ``numpy.ndarray``, vector of integers
        The ids of the slack buses
    slack_weights: ``numpy.ndarray``, vector of real numbers
        One weight per bus (indexed by bus id), 0 for a bus not in the slack
    pv: ``numpy.ndarray``, vector of integers
        Index of the pv buses
    pq: ``numpy.ndarray``, vector of integers
        Index of the pq buses

)mydelimiter";

const std::string DocSolver::get_timers = R"mydelimiter(
    Returns information about the time taken by some part of the solvers (in seconds)

    Times are measured in seconds using the c++ `steady_clock <https://www.cplusplus.com/reference/chrono/steady_clock/>`_ clock.

    .. note::
        This is returned as a plain ``(float, float, float, float)`` tuple, in the order below
        (there are no named attributes on it) -- for named access to a wider set of timers, see
        :func:`lightsim2grid.algorithm.AlgorithmSelector.get_timers_jacobian` instead, which returns
        a :class:`lightsim2grid.algorithm.TimerJac`.

    Returns
    ---------
    timer_Fx_: ``float``
        Time spent to compute the mismatch at the KCL for each bus (both for active and reactive power)

    timer_solve_: ``float``
        Total time spent in the underlying linear solver

    timer_check_: ``float``
        Time spent in checking whether or not the mismatch of the KCL met the specified tolerance

    timer_total_nr_: ``float``
        Total time spent in the solver

)mydelimiter";

const std::string DocSolver::TimerJac = R"mydelimiter(
    Named timer record returned by
    :func:`~lightsim2grid.algorithm.AlgorithmSelector.get_timers_jacobian`, breaking down the plain
    ``(timer_Fx, timer_solve, timer_check, timer_total_nr)`` tuple of
    :func:`~lightsim2grid.algorithm.NR_SparseLU.get_timers` into a finer-grained, named set of
    phases.

    All fields default to ``-1.`` when not measured by the active solver: only the
    Newton-Raphson family (``NR_*``/``NRSing_*``/``NRRefactorRetry_*``) fills in every field;
    Gauss-Seidel and DC solvers only ever set the handful of phases they actually go through
    (see each field's own doc for which).

    Supports tuple-style iteration, indexing and unpacking, in the field declaration order above.

)mydelimiter";

const std::string DocSolver::timer_Fx = R"mydelimiter(
    Time spent computing the KCL mismatch (both active and reactive power) for each bus.

)mydelimiter";

const std::string DocSolver::timer_solve = R"mydelimiter(
    Total time spent in the underlying linear solver's ``solve()`` step (same value as
    :attr:`lightsim2grid.algorithm.LinearSolverStats.timer_solve` for NR-based solvers).

)mydelimiter";

const std::string DocSolver::timer_factor = R"mydelimiter(
    Total time spent in the underlying linear solver's ``factorize()`` step (same value as
    :attr:`lightsim2grid.algorithm.LinearSolverStats.timer_factor`). NR-only: ``-1.`` for
    Gauss-Seidel and DC solvers.

)mydelimiter";

const std::string DocSolver::timer_refactor = R"mydelimiter(
    Total time spent in the underlying linear solver's ``refactorize()`` step (same value as
    :attr:`lightsim2grid.algorithm.LinearSolverStats.timer_refactor`). NR-only: ``-1.`` for
    Gauss-Seidel and DC solvers.

)mydelimiter";

const std::string DocSolver::timer_initialize = R"mydelimiter(
    Total time spent in the underlying linear solver's ``analyze()`` (symbolic factorization)
    step (same value as :attr:`lightsim2grid.algorithm.LinearSolverStats.timer_initialize`).
    NR-only: ``-1.`` for Gauss-Seidel and DC solvers.

)mydelimiter";

const std::string DocSolver::timer_check = R"mydelimiter(
    Time spent checking whether the KCL mismatch met the convergence tolerance.

)mydelimiter";

const std::string DocSolver::timer_dSbus = R"mydelimiter(
    NR-only -- time spent computing the bus-injection sensitivities the Jacobian is built from
    (``-1.`` for Gauss-Seidel and DC solvers).

)mydelimiter";

const std::string DocSolver::timer_fillJ = R"mydelimiter(
    NR-only -- time spent assembling the Jacobian matrix itself, from the sensitivities measured
    by :attr:`timer_dSbus` (``-1.`` for Gauss-Seidel and DC solvers).

)mydelimiter";

const std::string DocSolver::timer_Va_Vm = R"mydelimiter(
    NR-only -- time spent updating the voltage angles / magnitudes from the linear solver's solved
    increments (``-1.`` for Gauss-Seidel and DC solvers).

)mydelimiter";

const std::string DocSolver::timer_pre_proc = R"mydelimiter(
    Time spent in pre-processing (setup before the main iteration loop starts).

)mydelimiter";

const std::string DocSolver::timer_scale = R"mydelimiter(
    NR-only -- time spent applying the active step-scaling policy (see
    :func:`~lightsim2grid.algorithm.NR_SparseLU.get_scaling_policy_type`), eg the line-search
    backtracking of the ``LineSearch`` policy (``-1.`` for Gauss-Seidel and DC solvers).

)mydelimiter";

const std::string DocSolver::timer_mismatch = R"mydelimiter(
    Time spent (re)computing the mismatch, including any post-processing done once the main loop
    has finished.

)mydelimiter";

const std::string DocSolver::timer_total_nr = R"mydelimiter(
    Total time spent in the solver (the same value as
    :func:`~lightsim2grid.algorithm.NR_SparseLU.get_timers`'s ``timer_total_nr``).

)mydelimiter";

const std::string DocSolver::LinearSolverStats = R"mydelimiter(
    Per-call counters and timings for a linear solver, as tracked by every built-in solver
    (``LinearSolverPolicy``) and by the ``NRRefactorRetry_*`` solvers' extra fallback bookkeeping
    (``RefactorRetryLinearSolver``).

    Returned by :func:`~lightsim2grid.algorithm.NR_SparseLU.get_linear_solver_stats` (or, for the
    fast-decoupled ``FDPF_*`` family, which holds two independent linear solvers, by
    :func:`~lightsim2grid.algorithm.FDPF_XB_SparseLU.get_linear_solver_stats_bp` /
    :func:`~lightsim2grid.algorithm.FDPF_XB_SparseLU.get_linear_solver_stats_bpp`).

    The ``nb_*`` counters accumulate over the solver's whole lifetime (across every
    :func:`~lightsim2grid.algorithm.NR_SparseLU.compute_pf` call, not reset in between); the
    ``timer_*`` fields reset every ``compute_pf`` call, like
    :func:`~lightsim2grid.algorithm.AlgorithmSelector.get_timers_jacobian`'s
    :class:`~lightsim2grid.algorithm.TimerJac`.

)mydelimiter";

const std::string DocSolver::nb_reset = R"mydelimiter(
    Number of times ``reset()`` was called on the underlying linear solver (discarding any cached
    factorization).

)mydelimiter";

const std::string DocSolver::nb_analyze = R"mydelimiter(
    Number of times the underlying linear solver's ``analyze()`` (symbolic factorization) was
    called.

)mydelimiter";

const std::string DocSolver::nb_factorize = R"mydelimiter(
    Number of times the underlying linear solver's ``factorize()`` (full numeric factorization)
    was called.

)mydelimiter";

const std::string DocSolver::nb_refactorize = R"mydelimiter(
    Number of times the underlying linear solver's ``refactorize()`` (cheaper, reusing the
    existing symbolic factorization / pivot order) was called.

)mydelimiter";

const std::string DocSolver::nb_refactorize_failed = R"mydelimiter(
    Number of times a ``refactorize()`` call failed (eg the matrix became too ill-conditioned for
    the reused pivot order).

    .. seealso::
        :attr:`nb_fallback_factorize`, on the ``NRRefactorRetry_*`` solvers: a failed refactorize
        there is retried with a full ``factorize()`` before giving up.

)mydelimiter";

const std::string DocSolver::nb_fallback_factorize = R"mydelimiter(
    ``NRRefactorRetry_*`` solvers only: number of times a failed ``refactorize()`` was retried
    with a full ``factorize()`` (``0`` for every other solver, which does not retry).

)mydelimiter";

const std::string DocSolver::nb_fallback_factorize_failed = R"mydelimiter(
    ``NRRefactorRetry_*`` solvers only: number of times that fallback ``factorize()`` retry (see
    :attr:`nb_fallback_factorize`) itself failed (``0`` for every other solver).

)mydelimiter";

const std::string DocSolver::nb_solve = R"mydelimiter(
    Number of times the underlying linear solver's ``solve()`` was called.

)mydelimiter";

const std::string DocSolver::get_linear_solver_stats = R"mydelimiter(
    Per-call counters and timings for the underlying linear solver, as a
    :class:`lightsim2grid.algorithm.LinearSolverStats`.

    .. seealso::
        :func:`~lightsim2grid.algorithm.FDPF_XB_SparseLU.get_linear_solver_stats_bp` /
        :func:`~lightsim2grid.algorithm.FDPF_XB_SparseLU.get_linear_solver_stats_bpp`, the
        equivalent for the fast-decoupled ``FDPF_*`` family, which holds two independent linear
        solvers (this method does not exist there).

)mydelimiter";

const std::string DocSolver::get_linear_solver_stats_bp = R"mydelimiter(
    ``FDPF_*`` solvers only: per-call counters and timings for the B' linear solver, as a
    :class:`lightsim2grid.algorithm.LinearSolverStats`.

    .. seealso::
        :func:`get_linear_solver_stats_bpp` for the B'' linear solver;
        :func:`~lightsim2grid.algorithm.NR_SparseLU.get_linear_solver_stats` for the
        single-linear-solver equivalent used by every other solver family.

)mydelimiter";

const std::string DocSolver::get_linear_solver_stats_bpp = R"mydelimiter(
    ``FDPF_*`` solvers only: per-call counters and timings for the B'' linear solver, as a
    :class:`lightsim2grid.algorithm.LinearSolverStats`.

    .. seealso::
        :func:`get_linear_solver_stats_bp` for the B' linear solver;
        :func:`~lightsim2grid.algorithm.NR_SparseLU.get_linear_solver_stats` for the
        single-linear-solver equivalent used by every other solver family.

)mydelimiter";

const std::string DocSolver::get_scaling_policy_type = R"mydelimiter(
    Return the current step-scaling policy (:class:`lightsim2grid.algorithm.ScalingPolicyType`):
    how the Newton-Raphson step is scaled down before being applied, if at all.

)mydelimiter";

const std::string DocSolver::set_scaling_policy = R"mydelimiter(
    Set the step-scaling policy (:class:`lightsim2grid.algorithm.ScalingPolicyType`). The
    per-policy parameters below (:func:`set_max_dVa`/:func:`set_max_dVm`, :func:`set_ls_c`/
    :func:`set_ls_rho`/:func:`set_ls_max_iter`, :func:`set_iw_mu_min`/:func:`set_iw_mu_max`) are
    only read by their corresponding policy; changing them has no effect while a different
    policy is active.

)mydelimiter";

const std::string DocSolver::get_refactor_policy = R"mydelimiter(
    Return the current Jacobian refactorization policy
    (:class:`lightsim2grid.algorithm.RefactorPolicyType`): when the linear solver does a cheaper
    ``refactorize()`` instead of a full ``factorize()``.

)mydelimiter";

const std::string DocSolver::set_refactor_policy = R"mydelimiter(
    Set the Jacobian refactorization policy (:class:`lightsim2grid.algorithm.RefactorPolicyType`).
    :func:`set_refactor_every_n` is only read by the ``EveryN`` policy.

)mydelimiter";

const std::string DocSolver::get_max_dVa = R"mydelimiter(
    Maximum voltage angle step (radian) allowed per iteration, for the ``MaxVoltageChange``
    scaling policy. Only read while that policy is active (see :func:`set_scaling_policy`).

)mydelimiter";

const std::string DocSolver::set_max_dVa = R"mydelimiter(
    Set :func:`get_max_dVa`.

)mydelimiter";

const std::string DocSolver::get_max_dVm = R"mydelimiter(
    Maximum voltage magnitude step (pu) allowed per iteration, for the ``MaxVoltageChange``
    scaling policy. Only read while that policy is active (see :func:`set_scaling_policy`).

)mydelimiter";

const std::string DocSolver::set_max_dVm = R"mydelimiter(
    Set :func:`get_max_dVm`.

)mydelimiter";

const std::string DocSolver::get_ls_c = R"mydelimiter(
    Armijo sufficient-decrease constant ``c`` for the ``LineSearch`` scaling policy. Only read
    while that policy is active (see :func:`set_scaling_policy`).

)mydelimiter";

const std::string DocSolver::set_ls_c = R"mydelimiter(
    Set :func:`get_ls_c`.

)mydelimiter";

const std::string DocSolver::get_ls_rho = R"mydelimiter(
    Backtracking factor ``rho`` (in ``(0, 1)``) for the ``LineSearch`` scaling policy. Only read
    while that policy is active (see :func:`set_scaling_policy`).

)mydelimiter";

const std::string DocSolver::set_ls_rho = R"mydelimiter(
    Set :func:`get_ls_rho`.

)mydelimiter";

const std::string DocSolver::get_ls_max_iter = R"mydelimiter(
    Maximum number of backtracking iterations for the ``LineSearch`` scaling policy. Only read
    while that policy is active (see :func:`set_scaling_policy`).

)mydelimiter";

const std::string DocSolver::set_ls_max_iter = R"mydelimiter(
    Set :func:`get_ls_max_iter`.

)mydelimiter";

const std::string DocSolver::get_iw_mu_min = R"mydelimiter(
    Minimum optimal multiplier for the ``Iwamoto`` scaling policy. Only read while that policy is
    active (see :func:`set_scaling_policy`).

)mydelimiter";

const std::string DocSolver::set_iw_mu_min = R"mydelimiter(
    Set :func:`get_iw_mu_min`.

)mydelimiter";

const std::string DocSolver::get_iw_mu_max = R"mydelimiter(
    Maximum optimal multiplier for the ``Iwamoto`` scaling policy. Only read while that policy is
    active (see :func:`set_scaling_policy`).

)mydelimiter";

const std::string DocSolver::set_iw_mu_max = R"mydelimiter(
    Set :func:`get_iw_mu_max`.

)mydelimiter";

const std::string DocSolver::get_refactor_every_n = R"mydelimiter(
    Refactorize (full ``factorize()``, not the cheaper ``refactorize()``) every N-th iteration,
    for the ``EveryN`` refactor policy. Only read while that policy is active (see
    :func:`set_refactor_policy`).

)mydelimiter";

const std::string DocSolver::set_refactor_every_n = R"mydelimiter(
    Set :func:`get_refactor_every_n`.

)mydelimiter";

const std::string DocSolver::constrained_ordering = R"mydelimiter(
    Whether the linear solver orders the rows the outer loops switch by value (remote voltage
    control, transformer and shunt voltage control) after the voltage-magnitude columns that keep
    their pivot valid in both forms, so that a switch does not cost a new factorization. Only the
    KLU-based algorithms can: on by default for ``*_KLUStaticPivot``, off for ``*_KLU``, and
    setting it on another algorithm raises. Part of :func:`get_config` (bit 0 of the fifth entry
    of ``int_params``), so a grid copy and the batch classes keep it. Takes effect on the next solve, which analyzes the Jacobian again.

    .. seealso:: :ref:`constrained-ordering`

)mydelimiter";

const std::string DocSolver::fill_reducing_ordering = R"mydelimiter(
    The fill-reducing ordering the linear solver starts from, a
    :class:`~lightsim2grid.algorithm.FillReducingOrdering`: ``AMD`` (the default, KLU's own) or
    ``MinFill``, a minimum-fill ordering that usually makes each refactorization somewhat cheaper
    for an analysis that costs more, worth it when one analysis serves many refactorizations
    (the batch classes). Independent of :attr:`constrained_ordering`, which moves its indices in
    whichever order this gives. Only the KLU-based algorithms take it: setting ``MinFill`` on
    another algorithm raises. Part of :func:`get_config` (bit 1 of the fifth entry of
    ``int_params``), so a grid copy and the batch classes keep it. Takes effect on the next solve,
    which analyzes the Jacobian again.

    .. seealso:: :ref:`constrained-ordering`

)mydelimiter";

const std::string DocSolver::rgrowth_threshold = R"mydelimiter(
    The reciprocal pivot growth below which a refactorization is not trusted, and a factorization
    is done instead, wherever a failed refactorization falls back to one (the batch classes, the
    outer loops of ``NROuter_*``). ``1e-10`` by default, OpenLoadFlow's. ``0`` keeps only the
    failures the linear solver reports by itself (a zero pivot). Only the KLU-based algorithms
    measure the growth; the others ignore it. Part of :func:`get_config`, so a grid copy and the
    batch classes keep it.

)mydelimiter";

const std::string DocSolver::min_rgrowth = R"mydelimiter(
    The smallest reciprocal pivot growth of the refactorizations accepted during the last solve
    (``nan`` when none was measured: only the KLU-based algorithms measure it, and only where a
    failed refactorization falls back to a factorization, see ``rgrowth_threshold``). KLU computes
    it on the scaled matrix, ``KLUStaticPivot`` on the matrix itself. Per row of a batch with
    ``get_row_linear_solver_stats``.

)mydelimiter";

const std::string DocSolver::get_config = R"mydelimiter(
    Return a :class:`lightsim2grid.algorithm.AlgoConfig` capturing every scaling/refactor policy
    type and parameter above, as a single serializable object.

    .. seealso::
        :func:`set_config` to restore it; going through a
        :class:`~lightsim2grid.lightSimBackend.LightSimBackend` instead of a raw solver object,
        see :func:`lightsim2grid.lightSimBackend.LightSimBackend.get_ac_algo_config`.

)mydelimiter";

const std::string DocSolver::set_config = R"mydelimiter(
    Restore every scaling/refactor policy type and parameter from a
    :class:`lightsim2grid.algorithm.AlgoConfig` previously obtained from :func:`get_config`.

)mydelimiter";

const std::string DocSolver::get_theta_to_J_col = R"mydelimiter(
    ``bus_id -> Jacobian column`` for that bus's voltage-angle (theta) unknown, or ``-1`` if that
    bus has none (eg the slack bus, or a PQ-only DC solve). Only valid after a powerflow has been
    run.

)mydelimiter";

const std::string DocSolver::get_vm_to_J_col = R"mydelimiter(
    ``bus_id -> Jacobian column`` for that bus's voltage-magnitude (Vm) unknown, or ``-1`` if that
    bus has none (eg a PV bus). Only valid after a powerflow has been run.

)mydelimiter";

const std::string DocSolver::get_q_to_J_col = R"mydelimiter(
    ``bus_id -> Jacobian column`` for that bus's reactive-power (Q) unknown -- currently always
    ``-1``: no solver in this version stamps a reactive-power unknown as its own Jacobian column.

)mydelimiter";

const std::string DocSolver::NR_SparseLU = R"mydelimiter(
    This classes implements the Newton Raphson algorithm, allowing for distributed slack and using the default Eigen sparse solver available in Eigen
    for the linear algebra. 

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `NR_SparseLU`.
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.NR_SparseLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.NR_SparseLU)` at creation time    
    
    .. note::
        Available on all plateform, this is the default solver used when :class:`lightsim2grid.algorithm.NRSing_KLU`
        is not found (when a "single slack" is detected).

)mydelimiter";

const std::string DocSolver::NRSing_SparseLU = R"mydelimiter(
    This classes implements the Newton Raphson algorithm, using the default Eigen sparse solver available in Eigen
    for the linear algebra. It does not support the distributed slack, but can be slightly faster than the :class:`lightsim2grid.algorithm.NR_SparseLU` .

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `NRSing_SparseLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.NRSing_SparseLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.NRSing_SparseLU)` at creation time

    .. note::
        Available on all plateform, this is the default solver used when a distributed slack bus is detected and :class:`lightsim2grid.algorithm.NR_KLU`
        is not found.

)mydelimiter";

const std::string DocSolver::DC_SparseLU =  R"mydelimiter(
    Default implementation of the DC solver, it uses the default Eigen sparse lu decomposition to solve for the DC voltage given the DC admitance matrix and
    the power injected at each nodes.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `DC_SparseLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.DC_SparseLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.DC_SparseLU)` at creation time

    .. warning::
        This is a DC solver that uses the DC approximation. If you want to use this approximation, you need to specified
        it when you create the grid2op environment, for example with "param.ENV_DC=True".

        Otherwise, it is used internally to find good starting point to intialize the real AC solver.

)mydelimiter";

const std::string DocSolver::FDPF_XB_SparseLU =  R"mydelimiter(
    Default implementation of the Fast Decoupled Powerflow solver (XB version: "alg 2" / "fdxb"  in pypower / pandapower), it uses the default Eigen sparse lu decomposition for 
    its underlying sparse matrix manipulation.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `FDPF_XB_SparseLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.FDPF_XB_SparseLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.FDPF_XB_SparseLU)` at creation time

)mydelimiter";

const std::string DocSolver::FDPF_BX_SparseLU =  R"mydelimiter(
    Default implementation of the Fast Decoupled Powerflow solver (BX version: "alg 3" / "fdbx"  in pypower / pandapower), it uses the default Eigen sparse lu decomposition for 
    its underlying sparse matrix manipulation.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `FDPF_BX_SparseLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.FDPF_BX_SparseLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.FDPF_BX_SparseLU)` at creation time

)mydelimiter";

const std::string DocSolver::NR_KLU = R"mydelimiter(
    This classes implements the Newton Raphson algorithm, allowing for distributed slack and using the faster KLU solver available in the SuiteSparse library
    for the linear algebra (can be unavailable if you build lightsim2grid from source). It is usually faster than the :class:`lightsim2grid.algorithm.NR_SparseLU`.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `NR_KLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.NR_KLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.NR_KLU)` at creation time

    .. note::
        This is the default solver used when a distributed slack bus is detected (when it's available, otherwise see :class:`lightsim2grid.algorithm.NR_SparseLU`).

)mydelimiter";

const std::string DocSolver::NRSing_KLU = R"mydelimiter(
    This classes implements the Newton Raphson algorithm,the faster KLU solver available in the SuiteSparse library
    for the linear algebra. It does not support the distributed slack, but can be slightly faster than the :class:`lightsim2grid.algorithm.NR_KLU`.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `NRSing_KLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.NRSing_KLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.NRSing_KLU)` at creation time

    .. note::
        This is the default solver used when available.

)mydelimiter";

const std::string DocSolver::NRRefactorRetry_KLU = R"mydelimiter(
    Same as :class:`lightsim2grid.algorithm.NR_KLU` (Newton Raphson, distributed slack, KLU
    linear solver), except that if a Jacobian refactorize() fails it falls back to a full
    factorize() (reusing the existing symbolic factorization) before giving up, rather
    than reporting an error immediately.

    Use `get_linear_solver_stats()` on the solver to inspect how often factor/refactor
    calls happen and how often the fallback fires (see :class:`lightsim2grid.algorithm.LinearSolverStats`).

)mydelimiter";

const std::string DocSolver::NR_KLUStaticPivot = R"mydelimiter(
    Newton-Raphson with KLU, refactorizing the Jacobian on a static pivot order: the
    ``*_KLUStaticPivot`` family (``NR_KLUStaticPivot``, multi-slack; ``NRSing_KLUStaticPivot``,
    single-slack; ``NROuter_KLUStaticPivot``, with OpenLoadFlow's outer loops).

    The first factorization is KLU's own, which chooses the pivots. Every refactorization
    after it keeps those pivots and the nonzero pattern of the factors, and recomputes the
    values with the left-looking column algorithm of Gilbert and Peierls: the same numerical
    work as KLU's refactorization, without the row scaling and the storage it goes through
    each time. The results agree with the ``*_KLU`` algorithms up to round-off, not bit for
    bit.

    A refactorization whose pivot is zero (or, with the refactorization fallback on, whose
    reciprocal pivot growth is too small) is rejected, and the fallback factorizes again
    with new pivots, as with KLU.

    The pivot order comes from AMD with ordering constraints (``constrained_ordering``, on by
    default here): the rows the outer loops switch by value are eliminated after the voltage
    magnitude columns of their buses, so that a switch does not land a zero pivot.

    See :ref:`static-pivot-refactorization` for the method and its references, and
    :ref:`constrained-ordering` for the ordering.

)mydelimiter";

const std::string DocSolver::NROuter = R"mydelimiter(
    Single-slack Newton-Raphson with OpenLoadFlow's outer loops run around it (the
    ``NROuter_*`` family: ``NROuter_SparseLU``, ``NROuter_KLU``, ...).

    The loops are the grid's (:func:`lightsim2grid.network.LSGrid.add_outer_loop`); without
    any edit it is OpenLoadFlow's default list, in its order. So are the driver's parameters
    (:func:`lightsim2grid.network.LSGrid.set_outer_loop_driver_params`): the grid hands both
    over before each solve. A grid loaded from pypowsybl runs the loops, and the driver
    parameters, of the OpenLoadFlow it ships (see
    :func:`lightsim2grid.network.olf_outer_loops`). The driver follows
    OpenLoadFlow's: passes over the loops, a re-solve after every loop that changed
    something, a cap on the total number of outer iterations, and the check that no
    voltage ended up outside the realistic band.

    Every solve is one symbolic analysis: what any loop may need is reserved in the
    Jacobian up front, and a loop only rewrites values between two Newton solves. A
    refactorization that fails falls back to a fresh numeric factorization (counted in
    `get_linear_solver_stats()`).

    `get_outer_loop_stats()` tells what the last solve's loops did.

)mydelimiter";

const std::string DocSolver::NROuterDist = R"mydelimiter(
    The ``NROuter_*`` algorithms around a distributed-slack Newton (the ``NROuterDist_*``
    family: ``NROuterDist_SparseLU``, ``NROuterDist_KLU``, ...): the same outer loops and the
    same driver, but the Newton shares the active power imbalance itself, inside its Jacobian,
    on the units able to join the slack (by weight, without bounds).

    The ``DistributedSlack`` loop then only steps in for the units this sharing pushes past a
    limit -- above ``max_p``, below ``min_p`` or across 0 MW --: it sets them at that limit and
    takes them out of the sharing, in the Newton as in its own redistribution, until the
    sharing would bring them back inside. When no unit hits a limit, the first solve is the
    answer and the loop costs no re-solve.

    The dispatch differs from OpenLoadFlow's by at most the loop's
    ``slack_bus_p_max_mismatch_mw``: OpenLoadFlow stops once the reference bus' mismatch is
    below it and leaves that on the reference, where the Newton shares it out.
    ``NROuter_*`` stays OpenLoadFlow's exact reproduction.

)mydelimiter";

const std::string DocSolver::OuterLoopDriverParams = R"mydelimiter(
    The parameters of the outer-loop driver of the ``NROuter_*`` algorithms, with OpenLoadFlow's
    names: ``maxOuterLoopIterations``, ``voltageRemoteControlRobustMode``,
    ``minRealisticVoltage`` / ``maxRealisticVoltage`` and
    ``minNominalVoltageRealisticVoltageCheck``. They belong to the grid
    (:func:`LSGrid.set_outer_loop_driver_params`), which hands them to its algorithm with its
    outer loops before each solve.

    The defaults are OpenLoadFlow's own. A grid loaded with
    :func:`lightsim2grid.network.init_from_pypowsybl` takes those of the OpenLoadFlow pypowsybl
    ships instead (see :func:`lightsim2grid.network.olf_outer_loops`).

)mydelimiter";

const std::string DocSolver::OuterResumePoint = R"mydelimiter(
    Where the outer loops of a converged solve ended -- the statuses they left the elements in,
    the taps and sections they settled on, the active targets they moved, the voltages -- for
    another solve to start from. Built by :func:`LSGrid.get_outer_resume_point` and handed back to
    :func:`LSGrid.set_outer_resume_point`.

    Plain data, by element id but for the voltages: the statuses are the ones the solve published
    (``gen_voltage_control_status`` holds what ``res_voltage_control_status`` reads, as an int,
    -1 where no loop set one). A loop resuming from it re-applies them to its units: ReactiveLimits
    holds again a unit held at a limit, DistributedSlack parks again a unit at a bound,
    VoltageMonitoring switches its SVCs back on, AcHvdcAcEmulationLimits restores the regimes.

    Read-only and immutable: a copy is the same object. It cannot be pickled.

)mydelimiter";

const std::string DocSolver::OuterLoopStats = R"mydelimiter(
    What the outer loops of the last NROuter_* solve did: the final `status`
    (:class:`OuterLoopStatus`), the loop that failed if any (`failed_loop`), whether the
    unrealistic-voltage check failed (`unrealistic_state`) and on which buses
    (`unrealistic_voltages`, a list of :class:`UnrealisticVoltage`), the number of outer iterations
    and of passes, the number of times each loop changed something (`loop_iterations`, in
    the order of the list), the Newton iterations of every inner solve
    (`nr_iterations`, the first solve included) and every decision the loops took
    (`decisions`, a list of :class:`OuterDecision`).

)mydelimiter";

const std::string DocSolver::OuterDecision = R"mydelimiter(
    One decision of an outer loop: what it acted on, or a test it ran without acting, with
    the two numbers it compared -- comparing two runs decision by decision shows where they
    part, and by what margin. `loop` and `outer_iteration` say when, `action` what the test
    decides (eg "PV_TO_PQ", "KEPT_PQ"), `taken` whether the loop acted on it, `element_type` /
    `element_id` on what (a grid bus id for BUS, the element's own id otherwise), `reason`
    (:class:`LimitViolationType`) what was compared, `value` against `limit`. The actions
    and their units are listed with `OuterDecision` in BaseOuterLoop.hpp.

)mydelimiter";

const std::string DocSolver::BaseOuterLoop = R"mydelimiter(
    One of OpenLoadFlow's outer loops, run by the NROuter_* algorithms around their
    Newton-Raphson (see :func:`lightsim2grid.network.LSGrid.add_outer_loop`). `name()` is
    the OpenLoadFlow name of the loop.

)mydelimiter";

const std::string DocSolver::OuterLoopStatus = R"mydelimiter(
    What an outer loop concluded after a Newton solve, or the final status of a solve's
    outer loops: STABLE (nothing left to change), UNSTABLE (the cap on outer iterations
    was reached while a loop still had something to change) or FAILED (a loop could not
    go on). CHECK_AGAIN is only a loop's answer, never a final status: re-solve and check
    the loop again whatever that solve does (a loop working in steps).

)mydelimiter";

const std::string DocSolver::DistributedSlackLoop = R"mydelimiter(
    OpenLoadFlow's DistributedSlack outer loop (balance type PROPORTIONAL_TO_GENERATION_P_MAX),
    around the single-slack Newton of the NROuter_* algorithms.

    After a solve, the active power the slack bus absorbed beyond its target is shared on the
    units taking part in the slack: every generator and storage unit that can join it, with its
    slack weight (``LSGrid.set_gen_can_join_slack`` / ``LSGrid.set_gen_slack_weight``, which
    ``init_from_pypowsybl(olf_rules=True)`` fills with OpenLoadFlow's key), each bounded by
    its active power limits and never pushed across 0 MW. As OpenLoadFlow, every pass shares
    the cumulative mismatch again from the units' initial targets. The units' new targets are
    published as their active power.

    Nothing happens while the mismatch stays below ``slack_bus_p_max_mismatch_mw``. When the
    units cannot take all of it, the solve fails (``fail_on_residue``) or the slack bus keeps
    the rest.

    Every parameter is a keyword argument of the constructor, OpenLoadFlow's value by default,
    and read-only afterwards: ``slack_bus_p_max_mismatch_mw``, ``fail_on_residue``,
    ``p_residue_eps_mw`` (what is left to share below it is nothing), ``moved_fraction``
    (the units moved when they moved by more than this fraction of ``p_residue_eps_mw``) and
    ``run_without_participant`` (run even when no unit off the slack bus takes part, as
    OpenLoadFlow does with ``distributedSlack`` on: the flagged units of the slack bus then take
    the mismatch, within their limits, and with ``fail_on_residue`` the solve fails when they
    cannot. A unit of the slack always carries the flag, so it takes the mismatch even where the
    caller flagged no unit, where OpenLoadFlow fails. Off by default: such a grid keeps its single
    slack).

)mydelimiter";

const std::string DocSolver::HvdcAcEmulationLimitsLoop = R"mydelimiter(
    OpenLoadFlow's AcHvdcAcEmulationLimits outer loop, around the Newton of the NROuter_*
    algorithms (``name()`` is ``"AcHvdcAcEmulationLimits"``).

    An angle-droop ("AC emulation") hvdc line whose droop flow leaves what its converters can
    transmit in that direction is saturated there: the sending side injects its maximum, the
    receiving side that minus the losses. A saturated line whose droop flow comes back inside
    the limit of the direction it now flows in goes back to its droop; one whose flow reversed
    beyond the other direction's limit is saturated on that side. The flows are published in
    the regime the loop ended with; the line's own ``status_droop`` is not modified.

)mydelimiter";

const std::string DocSolver::VoltageMonitoringLoop = R"mydelimiter(
    OpenLoadFlow's VoltageMonitoring outer loop, around the Newton of the NROuter_* algorithms
    (``name()`` is ``"VoltageMonitoring"``).

    An SVC whose standby automaton is in standby is a voltage monitor (``init_from_pypowsybl``
    with ``olf_rules``): idle at Q = 0 while the voltage of the bus it regulates stays inside
    its thresholds. When it leaves them, the SVC is switched on for the rest of the solve,
    regulating that bus at the automaton's low set-point (below the low threshold) or its
    high one (above the high threshold). Only runs when a monitor regulates its own bus, as in
    OpenLoadFlow.

)mydelimiter";

const std::string DocSolver::ReactiveLimitsLoop = R"mydelimiter(
    OpenLoadFlow's ReactiveLimits outer loop, around the Newton of the NROuter_* algorithms
    (``name()`` is ``"ReactiveLimits"``).

    A bus whose units hold its voltage needs some reactive power from them. When that leaves
    the sum of their reactive limits by more than ``max_reactive_power_mismatch`` (pu of
    ``mismatch_base_mva``, OpenLoadFlow's ``newtonRaphsonConvEpsPerEq`` on its 100 MVA base),
    the bus is switched PQ with its units at that limit; a frozen bus whose voltage came back
    on the side of its set-point the limit was stopping it from reaching is switched PV again,
    at most ``max_pq_pv_switch`` times. If every PV bus would switch, the strongest one stays
    PV. With ``robust_mode``, a remote controller whose own bus' voltage leaves the realistic
    band (``min_realistic_voltage`` / ``max_realistic_voltage``, narrowed by
    ``realistic_voltage_margin``) is frozen and restarted from ``robust_restart_vm_pu``.

    Every parameter is a keyword argument of the constructor, OpenLoadFlow's value by default,
    and read-only afterwards. ``robust_mode`` (``None``) and the realistic band (``NaN``) are
    by default the outer-loop driver's (``LSGrid.set_outer_loop_driver_params``): OpenLoadFlow
    has one parameter for each, read by this loop and by the unrealistic-voltage check alike.
    A value given here holds for this loop only.

)mydelimiter";

const std::string DocSolver::DC_KLU = R"mydelimiter(
    Alternative implementation of the DC solver, it uses the faster KLU solver available in the SuiteSparse library to solve for the DC voltage given the DC admitance matrix and
    the power injected at each nodes (can be unavailable if you build lightsim2grid from source).

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `DC_KLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.DC_KLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.DC_KLU)` at creation time

    .. warning::
        This is a DC solver that uses the DC approximation. If you want to use this approximation, you need to specified
        it when you create the grid2op environment, for example with "param.ENV_DC=True".

        Otherwise, it is used internally to find good starting point to intialize the real AC solver.

)mydelimiter";

const std::string DocSolver::FDPF_XB_KLU =  R"mydelimiter(
    Default implementation of the Fast Decoupled Powerflow solver (XB version: "alg 2" / "fdxb"  in pypower / pandapower), it uses the fast KLU library for 
    its underlying sparse matrix manipulation.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `FDPF_XB_KLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.FDPF_XB_KLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.FDPF_XB_KLU)` at creation time

)mydelimiter";

const std::string DocSolver::FDPF_BX_KLU =  R"mydelimiter(
    Default implementation of the Fast Decoupled Powerflow solver (BX version: "alg 3" / "fdbx"  in pypower / pandapower), it uses the fast KLU library for 
    its underlying sparse matrix manipulation.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `FDPF_BX_KLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.FDPF_BX_KLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.FDPF_BX_KLU)` at creation time

)mydelimiter";

const std::string DocSolver::NR_NICSLU = R"mydelimiter(
    This classes implements the Newton Raphson algorithm, allowing for distributed slack and using the faster NICSLU solver available in the NICSLU library
    for the linear algebra. It is usually faster than the :class:`lightsim2grid.algorithm.NR_SparseLU`. (requires a build from source)
    
    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `NR_NICSLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.NR_NICSLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.NR_NICSLU)` at creation time

    .. warning::
        
        Use this solver requires a compilation of lightsim2grid from source (see readme) AND an appropriate license for nicslu.

    .. note::

        NICSLU is available at https://github.com/chenxm1986/nicslu

)mydelimiter";

const std::string DocSolver::NRRefactorRetry_NICSLU = R"mydelimiter(
    Same as :class:`lightsim2grid.algorithm.NR_NICSLU` (Newton Raphson, distributed slack,
    NICSLU linear solver), except that if a Jacobian refactorize() fails it falls back to
    a full factorize() before giving up, rather than reporting an error immediately. For
    NICSLU, factorize() and refactorize() call the same underlying routine, so this
    fallback is effectively a no-op retry -- included mainly for API symmetry with
    :class:`lightsim2grid.algorithm.NRRefactorRetry_KLU` and
    :class:`lightsim2grid.algorithm.NRRefactorRetry_CKTSO`.

    Use `get_linear_solver_stats()` on the solver to inspect how often factor/refactor
    calls happen and how often the fallback fires (see :class:`lightsim2grid.algorithm.LinearSolverStats`).

)mydelimiter";

const std::string DocSolver::NRSing_NICSLU = R"mydelimiter(
    This classes implements the Newton Raphson algorithm, the faster NICSLU solver available in the NICSLU library
    for the linear algebra. It does not support the distributed slack, but can be slightly faster than the :class:`lightsim2grid.algorithm.NR_NICSLU` .

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `NRSing_NICSLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.NRSing_NICSLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.NRSing_NICSLU)` at creation time    

    .. warning::
        
        Use this solver requires a compilation of lightsim2grid from source (see readme) AND an appropriate license for nicslu.

    .. note::

        NICSLU is available at https://github.com/chenxm1986/nicslu

)mydelimiter";

const std::string DocSolver::DC_NICSLU = R"mydelimiter(
    Alternative implementation of the DC solver, it uses the faster NICSLU solver available in the NICSLU library to solve for the DC voltage given the DC admitance matrix and
    the power injected at each nodes (requires a build from source).

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `DC_NICSLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.DC_NICSLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.DC_NICSLU)` at creation time

    .. warning::
        This is a DC solver that uses the DC approximation. If you want to use this approximation, you need to specified
        it when you create the grid2op environment, for example with "param.ENV_DC=True".

        Otherwise, it is used internally to find good starting point to intialize the real AC solver.

    .. warning::
        
        Use this solver requires a compilation of lightsim2grid from source (see readme) AND an appropriate license for nicslu.

    .. note::

        NICSLU is available at https://github.com/chenxm1986/nicslu
 
)mydelimiter";

const std::string DocSolver::FDPF_XB_NICSLU =  R"mydelimiter(
    Default implementation of the Fast Decoupled Powerflow solver (XB version: "alg 2" / "fdxb"  in pypower / pandapower), it uses the fast NICSLU library for 
    its underlying sparse matrix manipulation.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `FDPF_XB_NICSLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.FDPF_XB_NICSLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.FDPF_XB_NICSLU)` at creation time    

    .. warning::
        
        Use this solver requires a compilation of lightsim2grid from source (see readme) AND an appropriate license for nicslu.

    .. note::

        NICSLU is available at https://github.com/chenxm1986/nicslu

)mydelimiter";

const std::string DocSolver::FDPF_BX_NICSLU =  R"mydelimiter(
    Default implementation of the Fast Decoupled Powerflow solver (BX version: "alg 3" / "fdbx"  in pypower / pandapower), it uses the fast NICSLU library for 
    its underlying sparse matrix manipulation.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `FDPF_BX_NICSLU` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.FDPF_BX_NICSLU)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.FDPF_BX_NICSLU)` at creation time    

    .. warning::
        
        Use this solver requires a compilation of lightsim2grid from source (see readme) AND an appropriate license for nicslu.

    .. note::

        NICSLU is available at https://github.com/chenxm1986/nicslu

)mydelimiter";

const std::string DocSolver::NR_CKTSO = R"mydelimiter(
    This classes implements the Newton Raphson algorithm, allowing for distributed slack and using the faster CKTSO solver available in the CKTSO library
    for the linear algebra (requires a build from source)
    
    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `NR_CKTSO` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.NR_CKTSO)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.NR_CKTSO)` at creation time

    .. note::

        CKTSO is available at https://github.com/chenxm1986/cktso

)mydelimiter";

const std::string DocSolver::NRRefactorRetry_CKTSO = R"mydelimiter(
    Same as :class:`lightsim2grid.algorithm.NR_CKTSO` (Newton Raphson, distributed slack,
    CKTSO linear solver), except that if a Jacobian refactorize() fails it falls back to
    a full factorize() (reusing the existing symbolic factorization) before giving up,
    rather than reporting an error immediately.

    Use `get_linear_solver_stats()` on the solver to inspect how often factor/refactor
    calls happen and how often the fallback fires (see :class:`lightsim2grid.algorithm.LinearSolverStats`).

)mydelimiter";

const std::string DocSolver::NRSing_CKTSO = R"mydelimiter(
    This classes implements the Newton Raphson algorithm, the faster CKTSO solver available in the CKTSO library
    for the linear algebra. It does not support the distributed slack, but can be slightly faster than the :class:`lightsim2grid.algorithm.NR_CKTSO` .

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `NRSing_CKTSO` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.NRSing_CKTSO)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.NRSing_CKTSO)` at creation time

    .. note::

        CKTSO is available at https://github.com/chenxm1986/cktso
 
)mydelimiter";

const std::string DocSolver::DC_CKTSO = R"mydelimiter(
    Alternative implementation of the DC solver, it uses the faster CKTSO solver available in the CKTSO library to solve for the DC voltage given the DC admitance matrix and
    the power injected at each nodes (requires a build from source).

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `DC_CKTSO` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.DC_CKTSO)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.DC_CKTSO)` at creation time

    .. warning::
        This is a DC solver that uses the DC approximation. If you want to use this approximation, you need to specified
        it when you create the grid2op environment, for example with "param.ENV_DC=True".

        Otherwise, it is used internally to find good starting point to intialize the real AC solver.

    .. note::

        CKTSO is available at https://github.com/chenxm1986/cktso

)mydelimiter";

const std::string DocSolver::FDPF_XB_CKTSO =  R"mydelimiter(
    Default implementation of the Fast Decoupled Powerflow solver (XB version: "alg 2" / "fdxb"  in pypower / pandapower), it uses the fast CKTSO library for 
    its underlying sparse matrix manipulation.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `FDPF_XB_CKTSO` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.FDPF_XB_CKTSO)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.FDPF_XB_CKTSO)` at creation time    

    .. warning::
        
        Use this solver requires a compilation of lightsim2grid from source (see readme) AND an appropriate license for cktso.

    .. note::

        CKTSO is available at https://github.com/chenxm1986/cktso

)mydelimiter";

const std::string DocSolver::FDPF_BX_CKTSO =  R"mydelimiter(
    Default implementation of the Fast Decoupled Powerflow solver (BX version: "alg 3" / "fdbx"  in pypower / pandapower), it uses the fast CKTSO library for 
    its underlying sparse matrix manipulation.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `FDPF_BX_CKTSO` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.FDPF_BX_CKTSO)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.FDPF_BX_CKTSO)` at creation time    

    .. warning::
        
        Use this solver requires a compilation of lightsim2grid from source (see readme) AND an appropriate license for cktso.

    .. note::

        CKTSO is available at https://github.com/chenxm1986/cktso

)mydelimiter";

const std::string DocSolver::GaussSeidelAlgo = R"mydelimiter(
    Default implementation of the "Gauss Seidel" powerflow solver. We do not recommend to use it as the Newton Raphson based solvers
    are usually much (much) faster.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it is called `GaussSeidel` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.GaussSeidel)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.GaussSeidel)` at creation time

    .. warning::
        It currently does not support distributed slack.

)mydelimiter";

const std::string DocSolver::GaussSeidelSynchAlgo = R"mydelimiter(
    Variant implementation of the "Gauss Seidel" powerflow solver, where every buses are updated at once (can be significantly faster than the 
    :class:`lightsim2grid.algorithm.GaussSeidelAlgo` for larger grid). We still do not recommend to use it as the Newton Raphson based solvers
    are usually much (much) faster.

    See :ref:`available-powerflow-solvers` for more information on how to use it.

    .. note::

        In the enum :attr:`lightsim2grid.algorithm.AlgorithmType`, it called `GaussSeidelSynch` 
        
        You can use it with:
        
        - `env_lightsim.backend.set_algo_type(lightsim2grid.algorithm.GaussSeidelSynch)` after creation
        - `LightSimBackend(solver_type=lightsim2grid.algorithm.GaussSeidelSynch)` at creation time

    .. warning::
        It currently does not support distributed slack.
        
)mydelimiter";

const std::string DocSolver::AlgorithmSelector = R"mydelimiter(
    This is a "wrapper" class that allows the user to perform some powerflow using the same API using different solvers. It is not recommended
    to use this wrapper directly. It is rather a class exported to be compatible with the `env_lightsim2grid.backend._grid.get_solver()` method.

    Examples
    ---------
    This class is built to be used like this:

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())

        anysolver = env.backend._grid.get_solver()

        anysolver.get_type()  # type of solver currently used
        anysolver.get_J()  # current Jacobian matrix, if available by the method

)mydelimiter";

const std::string DocSolver::get_type = R"mydelimiter(
    Retrieve the current solver used. This will return an instance of :class:`lightsim2grid.algorithm.AlgorithmType` indicating which
    is the underlying solver in use.

    This should be equivalent to :func:`lightsim2grid.network.LSGrid.get_algo_type()`

)mydelimiter";
const std::string DocSolver::chooseSolver_get_J_python = R"mydelimiter(
    Returns the Jacobian matrix used for solving the powerflow as a scipy sparse CSC matrix matrix of real number.

    .. note::
        Depending on the underlying solver used (*eg* :class:`lightsim2grid.algorithm.DC_SparseLU` or :class:`lightsim2grid.algorithm.GaussSeidelAlgo`)
        the jacobian matrix might be irrelevant and an attempt to use this function will throw a RuntimeError. 

)mydelimiter";
const std::string DocSolver::get_computation_time = R"mydelimiter(
    Return the total computation time (in second) spend in the solver when performing a powerflow.

    This is equivalent to the last (4th) element, ``timer_total_nr_``, of the tuple returned by
    ``***.get_timers()``.
)mydelimiter";

const std::string DocIterator::id = R"mydelimiter(
    Get the id of the element. Ids are integer from 0 to n-1 (if `n` denotes the number of such elements on the grid.)

    Examples
    --------
    We give the example only for generators, but it works similarly for every other types of objects
    in a :class:`lightsim2grid.network.LSGrid`.
    
    This gives something like:

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())

        grid_model = env.backend._grid

        first_gen = grid_model.get_generators()[0]  # or get_loads for loads, etc.
        first_gen.id  # should be 0

)mydelimiter";

const std::string DocIterator::name = R"mydelimiter(
    Get the name of the element. Names are string that should be unique. But if you really want things unique, use the `id`

    .. warning::
        Names are optional and might not be set when reading the grid. 

    Examples
    --------
    We give the example only for generators, but it works similarly for every other types of objects
    in a :class:`lightsim2grid.network.LSGrid`.
    
    This gives something like:

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())

        grid_model = env.backend._grid

        first_gen = grid_model.get_generators()[0]  # or get_loads for loads, etc.
        first_gen.name 

)mydelimiter";

const std::string DocIterator::sub_id = R"mydelimiter(
    Get the substation id of the element.

    .. note::
        In pypowsybl, this is called "voltage levels".

    .. warning::
        Substation ids are optional and might not be set when reading the grid. In that case -1 is set for this attribute.

    On :class:`~lightsim2grid.elements.ConverterStationInfo` (the only remaining user of this
    generic docstring): read-only, no dedicated ``LSGrid`` substation-id setter -- a converter
    station's substation follows its parent :class:`~lightsim2grid.elements.HvdcLineInfo`.

)mydelimiter";

const std::string DocIterator::pos_topo_vect = R"mydelimiter(
    Get the position of the element in the grid2op "topo_vect" vector.

    .. warning::
        Position in the "topo vector" are optional and might not be set when reading the grid. In that case -1 is set for this attribute.

    On :class:`~lightsim2grid.elements.ConverterStationInfo` (the only remaining user of this
    generic docstring): read-only, no dedicated ``LSGrid`` position setter -- HVDC lines are not
    part of grid2op's topology vector.

)mydelimiter";

const std::string DocIterator::connected = R"mydelimiter(
    Get the status (True = connected, False = disconnected) of each element of a :class:`lightsim2grid.network.LSGrid`

    On :class:`~lightsim2grid.elements.ConverterStationInfo` (the only remaining user of this
    generic docstring): read-only, there is no ``LSGrid`` method to (de)activate a converter
    station independently of its parent :class:`~lightsim2grid.elements.HvdcLineInfo` -- see
    :func:`lightsim2grid.network.LSGrid.deactivate_dcline_side1` /
    :func:`lightsim2grid.network.LSGrid.deactivate_dcline_side2`.

)mydelimiter";

const std::string DocIterator::bus_id = R"mydelimiter(
    Get the bus id (as an integer) at which each element of a :class:`lightsim2grid.network.LSGrid` is connected. If `-1` is returned it means
    that the object is disconnected.

    .. note::
        This is the "gridmodel" (aka "global") bus id, not the "solver" bus id used internally by
        the powerflow (which only numbers *connected* buses, and renumbers them whenever the
        topology changes) -- see
        :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` /
        :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` to convert between the two.

    On :class:`~lightsim2grid.elements.ConverterStationInfo` (the only remaining user of this
    generic docstring): read-only, no dedicated ``LSGrid`` setter -- a converter station's bus
    follows its parent :class:`~lightsim2grid.elements.HvdcLineInfo`.

)mydelimiter";

const std::string DocIterator::get_bus_id = R"mydelimiter(
    ``bus_id`` (see the field of the same name on this container's element type, eg
    :class:`lightsim2grid.elements.GenInfo`) for every element of this container, as a single
    array: element ``i`` of the result is that element's bus id, ``-1`` if disconnected.

)mydelimiter";

const std::string DocIterator::target_p_mw = R"mydelimiter(
    Get the active production (or consumption) setpoint in MW for element of the grid supporting this feature.

    For generators (and static generators) it is given following the "generator convention" (positive = power is injected to the grid)

    For loads (and storage units) it is given following the "load convention" (positive = power is absorbed from the grid)

    On :class:`~lightsim2grid.elements.ConverterStationInfo` (the only remaining user of this
    generic docstring): read-only, no dedicated ``LSGrid`` setter -- it follows its parent
    :class:`~lightsim2grid.elements.HvdcLineInfo`'s
    :func:`lightsim2grid.network.LSGrid.change_p_dcline`.

)mydelimiter";

const std::string DocIterator::target_q_mvar = R"mydelimiter(
    Get the reactive production (or consumption) setpoint in MVAr for element of the grid supporting this feature.

    For generators (and static generators) it is given following the "generator convention" (positive = power is injected to the grid)

    For loads (and storage units) it is given following the "load convention" (positive = power is absorbed from the grid)

    .. note::
        For elements that can regulate a voltage instead of applying a fixed reactive setpoint
        (see :attr:`lightsim2grid.elements.GenInfo.voltage_regulator_on` /
        :attr:`lightsim2grid.elements.ConverterStationInfo.voltage_regulator_on`), this value is
        only actually used when voltage regulation is OFF. When it is ON, the reactive power is
        computed by the powerflow instead and this setpoint is ignored.

    On :class:`~lightsim2grid.elements.GenInfo` and
    :class:`~lightsim2grid.elements.ConverterStationInfo` (the remaining users of this generic
    docstring): read-only, there is no ``LSGrid`` method exposed to change this value directly.

)mydelimiter";

const std::string DocIterator::voltage_regulator_on = R"mydelimiter(
    Whether this element tries to regulate a bus voltage (PV-like behaviour, following
    :attr:`target_vm_pu`) or applies a fixed reactive setpoint instead (PQ-like behaviour,
    following :attr:`target_q_mvar`).

    When ``True``, the reactive power is not an independent input: it is computed by the
    powerflow so that the regulated bus's voltage magnitude matches ``target_vm_pu`` (within
    ``min_q_mvar`` / ``max_q_mvar``). When ``False``, ``target_q_mvar`` is used directly and
    ``target_vm_pu`` / ``min_q_mvar`` / ``max_q_mvar`` are ignored.

    .. note::
        It is what the grid was asked: a regulator whose regulated element is disconnected does
        not regulate, see :attr:`voltage_regulator_state`.

        On a :class:`lightsim2grid.elements.GenInfo`, the regulated bus is not necessarily this
        generator's own bus -- see :attr:`lightsim2grid.elements.GenInfo.regulated_bus_id`
        ("remote voltage control").

        On a :class:`lightsim2grid.elements.ConverterStationInfo`, this is only meaningful for
        VSC stations (:attr:`lightsim2grid.elements.ConverterStationInfo.converter_type` ``== 0``):
        LCC stations (``converter_type == 1``) always have it ``False`` and instead consume
        reactive power following
        :attr:`lightsim2grid.elements.ConverterStationInfo.power_factor`.

)mydelimiter";

const std::string DocIterator::regulated_bus_id = R"mydelimiter(
    The grid bus of what this element regulates the voltage of (:attr:`regulated_type` and
    :attr:`regulated_id`), when :attr:`voltage_regulator_on` is ``True``. Read only: it follows that
    element, wherever a change of topology puts it. ``-1`` when that element is disconnected
    (:attr:`voltage_regulator_state` is then ``SUSPENDED``).

    It is this element's own :attr:`bus_id` for "local" voltage control. When it differs
    from ``bus_id``, the element performs "remote voltage control": instead of behaving as an
    ordinary PV bus itself, it acts as a controller contributing (jointly with any other element
    regulating the same bus) to holding that bus's voltage magnitude at ``target_vm_pu``.

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.set_gen_regulated_element` to change what a generator
        regulates.

)mydelimiter";

const std::string DocIterator::regulated_type = R"mydelimiter(
    The type of what this element regulates the voltage of, a
    :class:`~lightsim2grid.elements.TerminalKind`: ``ITSELF`` for its own terminal ("local"
    regulation), the type of another element, or ``BUSBAR_SECTION``. ``NONE`` for a shunt or a tap
    changer that regulates nothing.

)mydelimiter";

const std::string DocIterator::regulated_id = R"mydelimiter(
    Which element of type :attr:`regulated_type` this one regulates: its position in the grid (the
    grid-wide id of a busbar section), ``-1`` for ``ITSELF`` and ``NONE``.

)mydelimiter";

const std::string DocIterator::voltage_regulator_state = R"mydelimiter(
    A :class:`~lightsim2grid.elements.VoltageRegulatorState`: ``OFF``, ``ON``, or ``SUSPENDED`` when
    this element is asked to regulate a voltage but what it regulates has no bus. A suspended
    regulator does not regulate, and starts again by itself once what it regulates is back. Local
    regulation is never suspended.

    An input of the powerflow, not one of its results (see ``res_voltage_control_status``).

)mydelimiter";

const std::string DocIterator::can_be_pv = R"mydelimiter(
    Whether this generator, when it does not regulate a voltage (``voltage_regulator_on`` is
    ``False``), is one an outer loop pinned at a reactive limit -- so that it would regulate
    again if the grid let it. ``False`` by default; set for the whole grid with
    :func:`lightsim2grid.network.LSGrid.set_gen_can_be_pv`, and by
    ``init_from_pypowsybl(can_be_pv=...)`` from what ``bake_outer_loops`` froze.

    Nothing enforces or reads it in a powerflow. It only opens the machine to the physical
    check of its PQ -> PV release (``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q``, see
    :func:`lightsim2grid.network.LSGrid.get_physical_violations`).

)mydelimiter";

const std::string DocIterator::reactive_key = R"mydelimiter(
    The reactive sharing key of this generator, ``NaN`` when it has none. Read from the
    ``coordinatedReactiveControl`` extension (``q_percent``) when the grid comes from pypowsybl.

    It only matters for generators holding the voltage of the same bus together. They share
    their reactive power proportionally to their keys (the keys of the generators of one bus add
    up) when every one of them has a strictly positive key, and proportionally to their reactive
    range ``max_q - min_q`` otherwise -- OpenLoadFlow's rule.

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.set_gen_reactive_key` to change it.

)mydelimiter";

const std::string DocIterator::line_model = R"mydelimiter(
    The "line model" (also valid for transformers) is:

    .. code-block :: none

                     i1                       ________             i2
         `bus 1` o------>   -----------------|r + j.x|---------<-------o `bus 2`
                 |       ) (            |                  |           |
                 |       ) (         |     |            |     |        |
                 | v1    ) ( n:1      | h1  |            | h2  |        | v2
                 |       ) (         |     |            |     |        |
                 \/      ) (            |                  |           \/
        ground---o-------   -------------------------------------------o---- ground

    (fyi: `i1`, `i2`, `n`, `h1` and `h2` are all complex numbers. `r` and `x` are real numbers. `j` is a complex number such that `j^2 = -1`)

    .. note::
        `h1` and `h2` are independent per-side shunt admittances, NOT necessarily one half of a single
        total value each (they can differ, eg for an asymmetric line/transformer coming from pypowsybl):
        the admittance matrix contribution of one branch is ``[[ys + h1, -ys], [-ys, ys + h2]]`` with
        ``ys = 1 / (r + j.x)`` (see :func:`lightsim2grid.elements.LineContainer.get_yac_eff_11` and
        friends for the coefficients actually used, including any tap-side / phase-shift correction for
        transformers).

    .. note::
        For a powerline, side 1 / side 2 used to be called `or` (origin) / `ex` (extremity) in older
        lightsim2grid versions; for a transformer they are `hv` (high voltage) / `lv` (low voltage)
        instead, since which physical side is tap-side matters there (see `is_tap_side_1`).

)mydelimiter";

const std::string DocIterator::r_pu = R"mydelimiter(
    Retrieve the resistance (given in pair unit system, and not in Ohm) of the powerlines or the transformers. This is a real number
    and is represented by the number `r` in the line model.

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::x_pu = R"mydelimiter(
    Retrieve the reactance (given in pair unit system, and not in Ohm) of the powerlines or the transformers. This is a real number
    and is represented by the number `x` in the line model.

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::h_pu = R"mydelimiter(
    Retrieve the shunt admittance (in pair unit system) of one side of the powerline / transformer:
    conductance `g` as the real part, susceptance `b` (related to the line charging capacitance) as the
    imaginary part, ie ``h = g + 1j * b``.

    This is a complex number, represented by `h1` (side 1) or `h2` (side 2) in the line model -- they are
    independent values, not half of a single shared `h` each (see the note in the line model below).

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::yac_11 = R"mydelimiter(
    One entry of this branch's raw two-port AC admittance matrix, computed as if both sides were
    connected (see :attr:`yac_eff_11` for the version that accounts for the actual connection
    status).

    With ``ys = 1 / (r_pu + 1j * x_pu)``, for a plain powerline (``ratio == 1``,
    ``shift_rad == 0``): ``yac_11 = ys + h1``, ``yac_22 = ys + h2``, ``yac_12 = yac_21 = -ys`` --
    see the note in :attr:`r_pu`'s line model. For a transformer, the tap
    :attr:`~lightsim2grid.elements.TrafoInfo.ratio` and
    :attr:`~lightsim2grid.elements.TrafoInfo.shift_rad` additionally fold into all four entries.

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::yac_12 = DocIterator::yac_11;
const std::string DocIterator::yac_21 = DocIterator::yac_11;
const std::string DocIterator::yac_22 = DocIterator::yac_11;

const std::string DocIterator::yac_eff_11 = R"mydelimiter(
    One entry of this branch's *effective* two-port AC admittance matrix -- :attr:`yac_11` and
    friends, corrected for the actual connection status. This is exactly what is stamped into the
    grid's Ybus.

    - Both sides connected: equal to :attr:`yac_11` (etc) unchanged.
    - Exactly one side connected (a "half-open" branch): Kron-reduced to a single self-admittance
      at the connected end (the open end is eliminated); the three other entries are ``0``.
    - Neither side connected (or the branch itself disconnected): all four entries are ``0``.

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::yac_eff_12 = DocIterator::yac_eff_11;
const std::string DocIterator::yac_eff_21 = DocIterator::yac_eff_11;
const std::string DocIterator::yac_eff_22 = DocIterator::yac_eff_11;

const std::string DocIterator::get_yac_eff_11 = R"mydelimiter(
    ``yac_eff_11`` (etc, see :class:`lightsim2grid.elements.LineInfo` /
    :class:`lightsim2grid.elements.TrafoInfo`) for every element of this container, as a single
    array.

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::get_yac_eff_12 = DocIterator::get_yac_eff_11;
const std::string DocIterator::get_yac_eff_21 = DocIterator::get_yac_eff_11;
const std::string DocIterator::get_yac_eff_22 = DocIterator::get_yac_eff_11;

const std::string DocIterator::ydc_11 = R"mydelimiter(
    One entry of this branch's two-port DC admittance matrix -- the DC powerflow linearization
    only keeps the series susceptance (``1 / x_pu``), so ``ydc_11 = ydc_22 = 1 / x_pu`` and
    ``ydc_12 = ydc_21 = -1 / x_pu`` for a plain powerline (a transformer's tap
    :attr:`~lightsim2grid.elements.TrafoInfo.ratio` additionally divides it in). Real numbers,
    unlike the AC :attr:`yac_11` family.

    .. note::
        Unlike :attr:`yac_eff_11`, there is no status-aware "effective" counterpart exposed for
        the DC admittance: a disconnected side is instead handled directly by the DC solver /
        Ybus construction.

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::ydc_12 = DocIterator::ydc_11;
const std::string DocIterator::ydc_21 = DocIterator::ydc_11;
const std::string DocIterator::ydc_22 = DocIterator::ydc_11;

const std::string DocIterator::SubstationContainer = R"mydelimiter(
    This class allows to iterate through the substations of the :class:`lightsim2grid.network.LSGrid`
    easily, as if they were in a python list.

    A substation is not itself an electrical element: it is the group of candidate buses
    (busbars) that the elements connected "at" a given site can be assigned to (see
    :ref:`bus-labelling` and :attr:`lightsim2grid.elements.SubstationInfo.nb_max_busbars`).

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())

        grid_model = env.backend._grid

        for sub in grid_model.get_substations():
            # sub is a `SubstationInfo`
            sub.vn_kv

)mydelimiter";

const std::string DocIterator::SubstationInfo = R"mydelimiter(
    This class represents what you get from retrieving some elements from
    :class:`lightsim2grid.elements.SubstationContainer`.

    It allows to read information from each substation of the powergrid.

    .. warning::
        Data can only be accessed from this element. You cannot modify (yet) the grid using this class.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())

        grid_model = env.backend._grid

        first_substation = grid_model.get_substations()[0]  # first substation is a `SubstationInfo`

)mydelimiter";

const std::string DocIterator::nb_max_busbars = R"mydelimiter(
    Maximum number of busbars (independent buses) allowed at this substation (``int``, > 0).

    This is the per-substation value of what :func:`lightsim2grid.network.LSGrid.set_max_nb_bus_per_sub`
    sets grid-wide: the substation has exactly this many candidate buses, some of which may be
    unused (disconnected) at any given time.

)mydelimiter";

const std::string DocIterator::vn_kv = R"mydelimiter(
    Nominal voltage of this substation, in kV (``float``).

)mydelimiter";


const std::string DocIterator::only_avail_res = R"mydelimiter(
    
    .. warning::
        This feature is only relevant if the results have been computed (for example if a powerflow has successfully run)

)mydelimiter";

const std::string DocIterator::res_p_mw = R"mydelimiter(
    Get the active production (or consumption) in MW for element of the grid supporting this feature.

    For generators (and static generators) it is given following the "generator convention" (positive = power is injected to the grid)

    For loads (and storage units) it is given following the "load convention" (positive = power is absorbed from the grid)

    Read-only powerflow result, no ``LSGrid`` setter -- also available in bulk, for every element
    of this container at once, via the corresponding ``LSGrid.get_*_res()`` method.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_q_mvar = R"mydelimiter(
    Get the reactive production (or consumption) in MVAr for element of the grid supporting this feature.

    For generators (and static generators) it is given following the "generator convention" (positive = power is injected to the grid)

    For loads (and storage units) it is given following the "load convention" (positive = power is absorbed from the grid)

    Read-only powerflow result, no ``LSGrid`` setter -- also available in bulk, for every element
    of this container at once, via the corresponding ``LSGrid.get_*_res()`` method.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_theta_deg = R"mydelimiter(
    Get the angle of the complex voltage (in degree, not in radian) of the bus at which this object is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_theta_deg"

    Read-only powerflow result, no ``LSGrid`` setter -- also available in bulk, for every element
    of this container at once, via the corresponding ``LSGrid.get_*_theta()`` method.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_v_kv = R"mydelimiter(
    Get the magnitude of the complex voltage (in kV) of the bus at which this object is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_v_kv"

    Read-only powerflow result, no ``LSGrid`` setter -- also available in bulk, for every element
    of this container at once, via the corresponding ``LSGrid.get_*_res()`` method.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::target_vm_pu = R"mydelimiter(
    Get the voltage magnitude setpoint (in pair unit and NOT in kV) for each element of the grid supporting this feature.

    .. warning::
        This is given in "pair unit" (pu) system and not in kilo Volt (kV) !

    On :class:`~lightsim2grid.elements.ConverterStationInfo` (the only remaining user of this
    generic docstring): read-only, no dedicated ``LSGrid`` setter -- it follows its parent
    :class:`~lightsim2grid.elements.HvdcLineInfo`'s
    :func:`lightsim2grid.network.LSGrid.change_v1_dcline` /
    :func:`lightsim2grid.network.LSGrid.change_v2_dcline`.

)mydelimiter";

const std::string DocIterator::has_res = R"mydelimiter(
    This property specify whether or not a given element contains some "result" information. If set to ``True`` then the fields
    starting with `res_` (*eg* `res_p_mw`) are filled otherwise they are initialized with an arbitrary (and meaningless) value.

)mydelimiter";

const std::string DocIterator::res_voltage_control_status = R"mydelimiter(
    Where the last solve left the voltage control of this element, a
    :class:`lightsim2grid.elements.VoltageControlStatus`. Read off the solve, not off the input:
    ``REGULATING`` means the solve did hold a voltage with it, so an element whose input regulates
    reads ``NOT_REGULATING`` when it is disconnected, outside the solved grid or left out of the
    voltage-control plan. A DC solve holds no voltage: ``NOT_REGULATING`` for every element.

    ``AT_MIN_Q``, ``AT_MAX_Q`` and ``AT_TARGET_Q`` are for a unit the ``ReactiveLimits`` outer loop
    froze at a reactive limit (or, in the robust mode, at its target Q): every unit of a bus it
    switched to PQ, each controller of a voltage-control group it held. An SVC the
    ``VoltageMonitoring`` outer loop switched on reads ``REGULATING``, unless held at a limit too.
    ``NOT_REGULATING`` before any solve.

)mydelimiter";

const std::string DocIterator::res_slack_status = R"mydelimiter(
    Whether the last solve gave this unit a share of the active power balancing, a
    :class:`lightsim2grid.elements.SlackStatus`. ``SHARING`` for the units the solve shared it on:
    the units of :attr:`is_slack` by their weights for an algorithm that distributes the slack
    (``NR_*``, the fast-decoupled ones, the DC), the ones of the buses left without an active
    power equation otherwise (the angle reference for ``NRSing_*``, every bus of the units that
    can join with :func:`lightsim2grid.network.LSGrid.set_fixed_phasor_slack`). ``NO_SHARE`` for
    every other unit, and before any solve.

    With the ``DistributedSlack`` outer loop (``NROuter_*``, ``NROuterDist_*``), its units read
    ``SHARING``, or ``AT_LOWER_BOUND`` / ``AT_UPPER_BOUND`` for the ones it left at a bound.
    Around ``NROuter_*`` only once it shared some mismatch, or resumed from targets a sharing moved
    (``set_outer_resume_point``, a batch row): below its threshold, the reference bus took it all.
    Without that loop, both share on the reference bus alone.

    A connected unit of the solved grid held at a bound (its input :attr:`slack_status`) that
    took no share reads that bound.

)mydelimiter";

const std::string DocIterator::res_standby_status = R"mydelimiter(
    Where the last solve left the standby automaton of this SVC, a
    :class:`lightsim2grid.elements.StandbyStatus`: ``NO_STANDBY`` without one, ``IDLE`` for an SVC
    in standby that was not switched on (always, without the ``VoltageMonitoring`` outer loop),
    ``ON_AT_LOW_SETPOINT`` / ``ON_AT_HIGH_SETPOINT`` for one that loop switched on.

    Independent of ``res_voltage_control_status``: an SVC switched on can then be held at a
    reactive limit, which the two fields say together.

)mydelimiter";

const std::string DocIterator::gen_res_min_q_mvar = R"mydelimiter(
    The lower reactive limit (MVAr) the last AC solve held this generator to: its capability curve
    (``LSGrid.set_gen_capability_curves``) at the target active power an outer loop moved it to,
    its ``min_q_mvar`` otherwise -- the limits the ``ReactiveLimits`` outer loop reads. NaN when it
    is disconnected or outside the solved grid, after a DC solve, and before any solve.

)mydelimiter";

const std::string DocIterator::gen_res_max_q_mvar = R"mydelimiter(
    The upper reactive limit (MVAr) the last AC solve held this generator to, see
    ``res_min_q_mvar``.

)mydelimiter";

const std::string DocIterator::svc_res_min_q_mvar = R"mydelimiter(
    The lower end of this SVC's reactive range at the last AC solve (MVAr, generator convention):
    ``b_min + b0`` times the square of its own bus' solved voltage. It holds the output of the
    fixed susceptance ``b0`` (``LSGrid.set_svc_b0``), as ``res_q_mvar`` does, so that
    ``res_min_q_mvar <= res_q_mvar <= res_max_q_mvar`` for an SVC within its range. The
    ``ReactiveLimits`` outer loop and the physical check (``LSGrid.get_physical_violations``)
    read the regulating part alone, ``b0`` left out of the reactive power and of the range: the
    same verdicts. NaN when it is disconnected or outside the solved grid, after a DC solve, and
    before any solve.

)mydelimiter";

const std::string DocIterator::svc_res_max_q_mvar = R"mydelimiter(
    The upper end of this SVC's reactive range at the last AC solve (MVAr), ``b_max + b0`` times
    the square of its own bus' solved voltage, see ``res_min_q_mvar``.

)mydelimiter";

const std::string DocIterator::res_status_droop = R"mydelimiter(
    The regime the last solve published this hvdc line's flows in, the value of a
    :class:`lightsim2grid.elements.HvdcDroopStatus`. For a line whose angle droop is in force,
    the encoding of ``status_droop`` (0 linear, +1 saturated at ``pmax_1to2_mw``, -1 saturated at
    ``pmax_2to1_mw``): the one an outer loop (``HvdcAcEmulationLimits``) chose where it chose
    one, ``status_droop`` otherwise. ``NO_DROOP`` (2) for a line whose angle droop set no flow --
    droop off (``ac_emulation_frozen`` says when an outer loop baked it), half-open, or
    disconnected --, whose flows are its fixed set-point, whatever its ``status_droop`` says.
    Kept an integer, as ``status_droop`` is, so that the two compare as they are.

)mydelimiter";

const std::string DocIterator::get_res_voltage_control_status = R"mydelimiter(
    The ``res_voltage_control_status`` of every element, as a numpy integer vector (the values of
    :class:`lightsim2grid.elements.VoltageControlStatus`): compare with
    ``int(VoltageControlStatus.REGULATING)``, for example. A view, refreshed by each solve.

)mydelimiter";

const std::string DocIterator::get_res_voltage_control_status_side_1 = R"mydelimiter(
    The ``res_voltage_control_status`` of each line's side 1 converter station, as a numpy integer
    vector (the values of :class:`lightsim2grid.elements.VoltageControlStatus`). A view, refreshed
    by each solve.

)mydelimiter";

const std::string DocIterator::get_res_voltage_control_status_side_2 = R"mydelimiter(
    The ``res_voltage_control_status`` of each line's side 2 converter station, see
    ``get_res_voltage_control_status_side_1``.

)mydelimiter";

const std::string DocIterator::get_res_slack_status = R"mydelimiter(
    The ``res_slack_status`` of every element, as a numpy integer vector (the values of
    :class:`lightsim2grid.elements.SlackStatus`). A view, refreshed by each solve.

)mydelimiter";

const std::string DocIterator::get_res_standby_status = R"mydelimiter(
    The ``res_standby_status`` of every SVC, as a numpy integer vector (the values of
    :class:`lightsim2grid.elements.StandbyStatus`). A view, refreshed by each solve.

)mydelimiter";

const std::string DocIterator::get_res_min_q_mvar = R"mydelimiter(
    The ``res_min_q_mvar`` of every element (MVAr, NaN where there is none). A view, refreshed by
    each solve.

)mydelimiter";

const std::string DocIterator::get_res_max_q_mvar = R"mydelimiter(
    The ``res_max_q_mvar`` of every element (MVAr, NaN where there is none). A view, refreshed by
    each solve.

)mydelimiter";

const std::string DocIterator::get_res_status_droop = R"mydelimiter(
    The ``res_status_droop`` of every hvdc line, as a numpy integer vector (the values of
    :class:`lightsim2grid.elements.HvdcDroopStatus`). A view, refreshed by each solve.

)mydelimiter";

const std::string DocIterator::VoltageControlStatus = R"mydelimiter(
    Where a solve left the voltage control of one voltage source (a generator, a storage unit, a
    converter station, an SVC): the ``res_voltage_control_status`` of its ``Info``.
    ``AT_MIN_Q``, ``AT_MAX_Q`` and ``AT_TARGET_Q`` come from the ``ReactiveLimits`` outer loop.

)mydelimiter";

const std::string DocIterator::SlackStatus = R"mydelimiter(
    Whether a solve gave one generator or storage unit a share of the active imbalance: the
    ``res_slack_status`` of its ``Info``. The ``DistributedSlack`` outer loop keeps the sign a unit
    starts with, so 0 MW is a bound too: a producing unit stopped at 0 MW reads
    ``AT_LOWER_BOUND``, a consuming one ``AT_UPPER_BOUND``. Whether the bound a unit sits at is its
    own limit or 0 is read off its active power.

    It is also an input, the ``slack_status`` of a generator, storage unit, load or static
    generator: ``AT_LOWER_BOUND`` / ``AT_UPPER_BOUND`` hold the unit at that bound of its active
    range (see :attr:`lightsim2grid.elements.GenInfo.slack_status`), ``NO_SHARE`` and ``SHARING``
    both mean "not held".

)mydelimiter";

const std::string DocIterator::HvdcDroopStatus = R"mydelimiter(
    The regime a solve published one hvdc line's flows in: the ``res_status_droop`` of its
    ``HvdcLineInfo``. ``LINEAR``, ``SATURATED_1TO2`` and ``SATURATED_2TO1`` keep the integers of the
    input ``status_droop`` (0, +1, -1); ``NO_DROOP`` is for a line whose angle droop is not in
    force, which publishes its fixed set-point.

)mydelimiter";

const std::string DocIterator::StandbyStatus = R"mydelimiter(
    Where a solve left the standby automaton of one SVC: the ``res_standby_status`` of its
    ``SvcInfo``. ``ON_AT_LOW_SETPOINT`` and ``ON_AT_HIGH_SETPOINT`` come from the
    ``VoltageMonitoring`` outer loop.

)mydelimiter";

const std::string DocIterator::GeneratorContainer = R"mydelimiter(
    This class allows to iterate through the generators of the :class:`lightsim2grid.network.LSGrid` easily, as if they were
    in a python list.

    In lightsim2grid they are modeled as "pv" meanings you give the active production setpoint and voltage magnitude setpoint
    (see :attr:`lightsim2grid.elements.SGenContainer` for more exotic PQ generators).

    The active production value setpoint are modified only for the generators participating to the slack buses
    (see :attr:`lightsim2grid.elements.GenInfo.is_slack` and :attr:`lightsim2grid.elements.GenInfo.slack_weight`).

    Generators are modeled as in pandapower and can be represented a the 
    `pandapower generators <https://pandapower.readthedocs.io/en/latest/elements/gen.html#electric-model>`_ .

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())

        grid_model = env.backend._grid

        for gen in grid_model.get_generators():
            # do something with gen !
            gen.bus_id

        print(f"There are {len(grid_model.get_generators())} generators on the grid.")

        first_generator = grid_model.get_generators()[0]

    You can have a look at :class:`lightsim2grid.elements.GenInfo` for properties of these elements.

)mydelimiter";

const std::string DocIterator::GenInfo = R"mydelimiter(
    This class represents what you get from retrieving some elements from 
    :class:`lightsim2grid.elements.GeneratorContainer`

    It allows to read information from each generator of the powergrid.

    .. warning::
        Data ca only be accessed from this element. You cannot modify (yet) the grid using this class.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())

        grid_model = env.backend._grid

        first_generator = grid_model.get_generators()[0]  # first generator is a `GenInfo`

        for gen in grid_model.get_generators():
            # gen is a `GenInfo`
            gen.bus_id

)mydelimiter";

const std::string DocIterator::is_slack = R"mydelimiter(
    Whether this unit takes a share of the active power balancing: it :attr:`can_join_slack`,
    with a positive :attr:`slack_weight`, and it is not held at a bound (:attr:`slack_status`).
    Wherever it sits: its bus stays an ordinary PV / PQ bus, and the angle reference
    (:func:`lightsim2grid.network.LSGrid.get_angle_ref_bus`) needs no such unit on it.

    .. note::
        An algorithm that distributes the slack (``NR_*``, the fast-decoupled ones, the DC)
        shares the balancing on every such unit, by weight. ``NRSing_*`` puts it all on the
        angle reference: only the units of that bus share it (see :attr:`res_slack_status`),
        and with none there it is left as
        :func:`lightsim2grid.network.LSGrid.get_active_power_mismatch`.

    Read-only.

)mydelimiter";

const std::string DocIterator::slack_weight = R"mydelimiter(
    The raw weight with which this unit takes a share of the active imbalance when it
    :attr:`can_join_slack`: finite and ``>= 0``, kept when it cannot join (so switching that back
    loses nothing).

    .. note::
        Weights do not scale to one for this variable thus this number has no meaning by itself and should be compared with the others.

    Read-only here: see :func:`lightsim2grid.network.LSGrid.set_gen_slack_weight` (and the
    equivalent setter of each family).

)mydelimiter";

const std::string DocIterator::min_q_mvar = R"mydelimiter(
    Minimum reactive value that can be produced / absorbed by this generator, in MVAr.

    .. note::
        On a :class:`lightsim2grid.elements.GenInfo` or :class:`lightsim2grid.elements.ConverterStationInfo`
        that is locally voltage-regulating (``voltage_regulator_on`` is ``True`` and it does not regulate a
        remote bus), this is genuinely used at every solve: when several such units share the same bus, their
        reactive-power mismatch is split between them proportionally to ``max_q_mvar - min_q_mvar``. It is
        also used, in the same case, by :func:`lightsim2grid.network.LSGrid.check_solution` when
        ``check_q_limits`` is ``True``, to report any part of the mismatch that falls outside
        ``[min_q_mvar, max_q_mvar]`` instead of masking it.

        On a "PQ" generator (``voltage_regulator_on`` is ``False``), a remotely-regulating one, or a
        :class:`lightsim2grid.elements.SGenInfo` (static generators never regulate voltage), this value is
        NOT used anywhere by lightsim2grid: it is pure metadata carried over from the source model.

)mydelimiter";

const std::string DocIterator::max_q_mvar = R"mydelimiter(
    Maximum reactive value that can be produced / absorbed by this generator, in MVAr. See `min_q_mvar` for
    when (and how) this is actually used.

)mydelimiter";

const std::string DocIterator::min_p_mw = R"mydelimiter(
    Minimum active value that can be produced / absorbed by this static generator, in MW.

    .. note::
        This is NOT used anywhere by lightsim2grid today: it is not enforced by the solver, and
        :func:`lightsim2grid.network.LSGrid.check_solution` does not examine static generators at all
        (only :class:`lightsim2grid.elements.GenInfo` / :class:`lightsim2grid.elements.ConverterStationInfo`,
        see `min_q_mvar`). It is pure metadata carried over from the source model.

)mydelimiter";

const std::string DocIterator::max_p_mw = R"mydelimiter(
    Maximum active value that can be produced / absorbed by this static generator, in MW. See `min_p_mw`.

)mydelimiter";

const std::string DocIterator::SGenContainer = R"mydelimiter(
    This class allows to iterate through the static generators of the :class:`lightsim2grid.network.LSGrid` easily, as if they were
    in a python list.

    In lightsim2grid they are two types of generators the more standard PV generators (see 
    :attr:`lightsim2grid.elements.GeneratorContainer`). These
    are more exotic generators known as PQ, where you give the active production value and reactive production value. It's basically like loads,
    but using the generator convention (if the value is positive, it means power is taken from the grid to the element)

    They cannot participate to the distributed slack bus.

    Static generators are modeled as in pandapower and can be represented a the 
    `pandapower static generators <https://pandapower.readthedocs.io/en/latest/elements/sgen.html#electric-model>`_ .

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # manipulate the static generators
        for sgen in grid_model.get_static_generators():
            # do something with sgen !
            sgen.bus_id

        print(f"There are {len(grid_model.get_static_generators())} static generators on the grid.")

        first_static_generator = grid_model.get_static_generators()[0]

    You can have a look at :class:`lightsim2grid.elements.SGenInfo` for properties of these elements.

)mydelimiter";

const std::string DocIterator::SGenInfo = R"mydelimiter(
    This class represents what you get from retrieving some elements from 
    :class:`lightsim2grid.elements.SGenContainer`

    It allows to read information from each static generator of the powergrid.

    .. warning::
        Data ca only be accessed from this element. You cannot modify (yet) the grid using this class.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # do something with the static generators
        first_static_generator = grid_model.get_static_generators()[0]  # first static generator is a `SGenInfo`

        for sgen in grid_model.get_static_generators():
            # sgen is a `SGenInfo`
            sgen.bus_id

)mydelimiter";

const std::string DocIterator::SvcContainer = R"mydelimiter(
    This class allows to iterate through the Static Var Compensators (SVC) of the
    :class:`lightsim2grid.network.LSGrid` easily, as if they were in a python list.

    An SVC injects reactive power only (its active power is always ``0``). It follows the IIDM
    model of powsybl, with three regulation modes (see :attr:`~lightsim2grid.elements.SvcInfo.regulation_mode`):

    - ``VOLTAGE``: regulates the voltage of a bus (local or remote), optionally with a
      voltage/reactive slope ("droop"). Stamps nothing directly in Sbus: it is never a PV bus,
      and is always a controller of a ``VoltageControl`` group (the bordered formulation), even
      for the local, non-sloped case.
    - ``REACTIVE_POWER``: a fixed reactive injection (behaves like a non-regulating generator, or
      a load): stamps Q (and P = 0) into Sbus directly.
    - ``OFF``: behaves as if disconnected.

    :attr:`~lightsim2grid.elements.SvcInfo.b_min` / :attr:`~lightsim2grid.elements.SvcInfo.b_max`
    are stored for introspection only: they are never enforced by the powerflow (no outer loop,
    no limit check), mirroring how a generator's ``min_q_mvar`` / ``max_q_mvar`` is handled.

    Voltage regulation equations (``VOLTAGE`` mode)
    ------------------------------------------------

    A ``VOLTAGE``-mode SVC never becomes a PV bus. Instead it is solved as a "controller" of a
    bordered Newton-Raphson block, exactly like a remote-regulating generator (see
    :attr:`~lightsim2grid.elements.GenInfo.regulated_bus_id`): its reactive injection
    :math:`Q_c` (generator sign convention, per unit) becomes an extra unknown of the powerflow,
    solved for jointly with the bus voltages and angles.

    All controllers (generators and/or SVCs) that regulate the same bus form one "group". For a
    group regulating bus ``reg`` at setpoint :math:`v_{set}`, with controllers :math:`c = 1..N`:

    - voltage constraint (one equation for the whole group):

      .. math::

          V_m(reg) + \sum_{c=1}^{N} s_c \, Q_c = v_{set}

      where :math:`s_c` is the slope (:attr:`~lightsim2grid.elements.SvcInfo.slope_pu`) of
      controller :math:`c`, ``0`` for a generator or a non-sloped (``slope_pu = 0``) SVC. With a
      single non-sloped controller in the group this reduces to the usual PV-like
      :math:`V_m(reg) = v_{set}`, only enforced through this bordered :math:`Q_c` unknown rather
      than by reclassifying the bus.
    - reactive sharing (:math:`N-1` equations, only when the group has more than one controller):

      .. math::

          \frac{Q_1}{w_1} = \frac{Q_2}{w_2} = \dots = \frac{Q_N}{w_N}

      i.e. controllers share the group's total reactive effort in proportion to their weight
      :math:`w_c`, with :math:`w_c` = :attr:`~lightsim2grid.elements.SvcInfo.b_max` :math:`-`
      :attr:`~lightsim2grid.elements.SvcInfo.b_min` for an SVC (``qmax - qmin`` for a generator).

    :attr:`~lightsim2grid.elements.SvcInfo.slope_pu` is expressed directly in per-unit (a pu
    voltage deviation per pu of :math:`Q_c`). When importing from a pypowsybl grid, the slope is
    read from the ``voltagePerReactivePowerControl`` extension in kV/MVar and converted as

    .. math::

          s_{pu} = slope_{kV/MVar} \cdot \frac{s_{n,mva}}{v_{n,kv}(reg)}

    with :math:`v_{n,kv}(reg)` the nominal voltage of the regulated bus.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        for svc in grid_model.get_svcs():
            # svc is a `SvcInfo`
            svc.bus_id

)mydelimiter";

const std::string DocIterator::SvcInfo = R"mydelimiter(
    This class represents what you get from retrieving some elements from
    :class:`lightsim2grid.elements.SvcContainer`.

    It allows to read information from each Static Var Compensator (SVC) of the powergrid.

    .. warning::
        Data can only be accessed from this element. You cannot modify (yet) the grid using this class.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        first_svc = grid_model.get_svcs()[0]  # first SVC is a `SvcInfo`

        for svc in grid_model.get_svcs():
            # svc is a `SvcInfo`
            svc.bus_id

)mydelimiter";

const std::string DocIterator::RegulationMode = R"mydelimiter(
    The regulation mode of a Static Var Compensator (values follow the IIDM model of powsybl):
    ``OFF`` (``0``), ``VOLTAGE`` (``1``), or ``REACTIVE_POWER`` (``2``) -- see
    :class:`lightsim2grid.elements.SvcContainer` for what each means.

)mydelimiter";

const std::string DocIterator::regulation_mode = R"mydelimiter(
    This SVC's regulation mode, as a :class:`~lightsim2grid.elements.SvcContainer.RegulationMode`
    (``0`` = ``OFF``, ``1`` = ``VOLTAGE``, ``2`` = ``REACTIVE_POWER``) -- see
    :class:`lightsim2grid.elements.SvcContainer` for what each means.

)mydelimiter";

const std::string DocIterator::svc_target_vm_pu = R"mydelimiter(
    Voltage setpoint (pu of the regulated bus). Only meaningful in ``VOLTAGE`` mode (see
    :attr:`regulation_mode`).

)mydelimiter";

const std::string DocIterator::svc_target_q_mvar = R"mydelimiter(
    Reactive power setpoint (MVAr, generator sign convention -- positive injects into the grid).
    Only meaningful in ``REACTIVE_POWER`` mode (see :attr:`regulation_mode`).

)mydelimiter";

const std::string DocIterator::slope_pu = R"mydelimiter(
    Voltage/reactive slope ("droop", pu) -- in ``VOLTAGE`` mode, ``0.`` means the SVC holds
    :attr:`target_vm_pu` exactly; a non-zero slope lets the regulated voltage deviate from
    the setpoint in proportion to the reactive power delivered. Unused (but still stored) outside
    ``VOLTAGE`` mode. See :class:`~lightsim2grid.elements.SvcContainer` for the exact voltage
    regulation equations.

)mydelimiter";

const std::string DocIterator::b_min = R"mydelimiter(
    Minimum susceptance (pu) -- stored for introspection only, it is never enforced by the
    powerflow (no outer loop, no limit check).

)mydelimiter";

const std::string DocIterator::b_max = R"mydelimiter(
    Maximum susceptance (pu) -- stored for introspection only, it is never enforced by the
    powerflow (no outer loop, no limit check).

)mydelimiter";

const std::string DocIterator::svc_standby = R"mydelimiter(
    Whether this SVC, when it does not regulate a voltage (:attr:`regulation_mode` is not
    ``VOLTAGE``), is one an outer loop left idle under its standby automaton -- so that the
    automaton would switch it to voltage control should the voltage of the bus it regulates leave
    :attr:`standby_low_vm_pu` / :attr:`standby_high_vm_pu`. ``False`` by default; set for the
    whole grid with :func:`lightsim2grid.network.LSGrid.set_svc_standby`, and by
    ``init_from_pypowsybl(can_be_pv=...)`` from what ``bake_outer_loops`` left idle.

    Nothing enforces or reads it in a powerflow. It only opens the SVC to the physical check of
    that switch (``LOW_VOLTAGE_SVC_STANDBY`` / ``HIGH_VOLTAGE_SVC_STANDBY``, see
    :func:`lightsim2grid.network.LSGrid.get_physical_violations`).

)mydelimiter";

const std::string DocIterator::can_join_slack = R"mydelimiter(
    Whether this unit's :attr:`slack_weight` may be non-zero: whether it can take a share of the
    active power balancing. A property of the problem: written by the caller only (a loader, or
    :func:`lightsim2grid.network.LSGrid.set_gen_can_join_slack` and the equivalent setter of each
    family). Nothing a solve, an outer loop or another setter does changes it.

    Generators, storage units, loads and static generators carry it. A connected unit that can
    join, with a positive weight and not held at a bound (:attr:`is_slack`), takes its share in
    the Newton-Raphson solve, the redistribution pre-pass and the ``DistributedSlack`` outer
    loop alike. One with a weight of ``0`` takes none.

)mydelimiter";

const std::string DocIterator::slack_status = R"mydelimiter(
    Whether this unit is held at a bound of its active range, a
    :class:`lightsim2grid.elements.SlackStatus`: ``AT_LOWER_BOUND`` / ``AT_UPPER_BOUND`` for a unit
    the redistribution pre-pass saturated there
    (:func:`lightsim2grid.network.LSGrid.prebalance_active_power`), one
    :func:`lightsim2grid.network.LSGrid.cap_slack_at_active_limits` capped, or one OpenLoadFlow
    capped (``init_from_pypowsybl(slack_held_at_limit=...)``); ``NO_SHARE`` otherwise.

    A held unit takes no share in the Newton-Raphson solve; the redistribution pre-pass still
    counts it, within its limits, so it only moves away from that bound. It is released when its
    set-point is moved strictly inside its active range and off 0 MW, a bound the pre-pass never
    makes a unit cross (``change_p_gen``, a reconnection), or by
    :func:`lightsim2grid.network.LSGrid.set_gen_slack_status` (and the equivalent setter of each
    family).

)mydelimiter";

const std::string DocLSGrid::set_can_join_slack = R"mydelimiter(
    Set whether one unit can take a share of the active imbalance (see
    :attr:`lightsim2grid.elements.GenInfo.can_join_slack`). Its weight is kept either way.

    Parameters
    ----------
    {id}: ``int``
        The id of the unit in its family.
    value: ``bool``
        Whether it can join.

)mydelimiter";

const std::string DocLSGrid::set_slack_weight = R"mydelimiter(
    Set the raw slack weight of one unit (see :attr:`lightsim2grid.elements.GenInfo.slack_weight`),
    whether it can join or not.

    Parameters
    ----------
    {id}: ``int``
        The id of the unit in its family.
    weight: ``float``
        A finite number ``>= 0`` (anything else raises).

)mydelimiter";

const std::string DocLSGrid::set_slack_status = R"mydelimiter(
    Hold one unit at a bound of its active range, or release it (see
    :attr:`lightsim2grid.elements.GenInfo.slack_status`).

    Parameters
    ----------
    {id}: ``int``
        The id of the unit in its family.
    status: :class:`lightsim2grid.elements.SlackStatus`
        ``AT_LOWER_BOUND`` / ``AT_UPPER_BOUND`` hold it there, ``NO_SHARE`` or ``SHARING`` release
        it.

)mydelimiter";

std::string DocLSGrid::with_id_name(const std::string & doc, const std::string & id_name){
    const std::string placeholder = "{id}";
    std::string res = doc;
    for(std::size_t pos = res.find(placeholder); pos != std::string::npos;
        pos = res.find(placeholder, pos + id_name.size())){
        res.replace(pos, placeholder.size(), id_name);
    }
    return res;
}

const std::string DocIterator::svc_can_be_pv = R"mydelimiter(
    Whether this SVC, when it does not regulate a voltage (:attr:`regulation_mode` is
    ``REACTIVE_POWER``), is one an outer loop froze at the edge of its susceptance range -- so
    that it would regulate again if the grid let it (the generators' ``can_be_pv``). ``False``
    by default; set for the whole grid with
    :func:`lightsim2grid.network.LSGrid.set_svc_can_be_pv`, and by
    ``init_from_pypowsybl(can_be_pv=...)`` from what ``bake_outer_loops`` froze.

    Nothing enforces or reads it in a powerflow. It only opens the SVC to the physical check
    of its PQ -> PV release (``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q`` on the SVC,
    see :func:`lightsim2grid.network.LSGrid.get_physical_violations`).

)mydelimiter";

const std::string DocIterator::svc_standby_low_vm_pu = R"mydelimiter(
    The low voltage threshold of this SVC's standby automaton, in pu of the nominal voltage of
    the bus it regulates (see :attr:`standby`); ``NaN`` when it has none.

)mydelimiter";

const std::string DocIterator::svc_standby_low_target_vm_pu = R"mydelimiter(
    The set-point (pu) the standby automaton switches the SVC on at when the voltage it
    monitors falls below :attr:`standby_low_vm_pu` (OpenLoadFlow's VoltageMonitoring loop).
    ``NaN`` when unknown: the SVC is then never switched on.
)mydelimiter";

const std::string DocIterator::svc_standby_high_target_vm_pu = R"mydelimiter(
    The set-point (pu) the standby automaton switches the SVC on at when the voltage it
    monitors rises above :attr:`standby_high_vm_pu`. ``NaN`` when unknown.
)mydelimiter";

const std::string DocIterator::svc_b0_pu = R"mydelimiter(
    The standby automaton's fixed susceptance (pu, at the nominal voltage of the SVC's bus): a
    shunt OpenLoadFlow holds apart from the SVC's own range, in standby or not, whose
    reactive output is part of the SVC's. ``0`` when there is none.
)mydelimiter";

const std::string DocIterator::svc_standby_high_vm_pu = R"mydelimiter(
    The high voltage threshold of this SVC's standby automaton, in pu of the nominal voltage of
    the bus it regulates (see :attr:`standby`); ``NaN`` when it has none.

)mydelimiter";

const std::string DocIterator::svc_regulated_bus_id = R"mydelimiter(
    The grid bus id whose voltage this SVC regulates, when :attr:`regulation_mode` is
    ``VOLTAGE``.

    Defaults to this element's own :attr:`bus_id` ("local" voltage control). When it differs
    from ``bus_id``, the SVC performs "remote voltage control": instead of behaving as an
    ordinary PV bus itself, it acts as a controller contributing (jointly with any other element
    regulating the same bus, eg a remote-regulating generator) to holding that bus's voltage
    magnitude at :attr:`target_vm_pu`. Same mechanism as
    :attr:`lightsim2grid.elements.GenInfo.regulated_bus_id`.

    Read only: it follows what the SVC regulates, see
    :func:`lightsim2grid.network.LSGrid.set_svc_regulated_element`.

)mydelimiter";

const std::string DocIterator::LoadContainer = R"mydelimiter(
    This class allows to iterate through the loads **and storage units** of the :class:`lightsim2grid.network.LSGrid` easily, as if they were
    in a python list.

    They cannot participate to the distributed slack bus yet. If you want this feature, fill free to send us a github issue.

    Loads are modeled as in pandapower and can be represented a the 
    `pandapower loads <https://pandapower.readthedocs.io/en/latest/elements/load.html#electric-model>`_ .

    .. note::
        lightsim2grid Storages are modeled as load.
    
    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # manipulate the load
        for load in grid_model.get_loads():
            # do something with load !
            load.bus_id

        print(f"There are {len(grid_model.get_loads())} loads on the grid.")

        first_load = grid_model.get_loads()[0]

        # or the storage units
        for storage in grid_model.get_storages():
            # do something with storage !
            storage.bus_id

        print(f"There are {len(grid_model.get_storages())} storage units on the grid.")

        first_storage_unit = grid_model.get_storages()[0]

    You can have a look at :class:`lightsim2grid.elements.LoadInfo` for properties of these elements.

)mydelimiter";

const std::string DocIterator::LoadInfo = R"mydelimiter(
    This class represents what you get from retrieving some elements from 
    :class:`lightsim2grid.elements.LoadContainer`.
    We remind the reader that storage units are also modeled as load in lightsim2grid.

    It allows to read information from each load / storage unit of the powergrid.

    .. warning::
        Data ca only be accessed from this element. You cannot modify (yet) the grid using this class.

    .. note::
        lightsim2grid Storages are modeled as load.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # for loads
        first_load = grid_model.get_loads()[0]  # first static generator is a `LoadInfo`
        for load in grid_model.get_loads():
            # load is a `LoadInfo`
            load.bus_id


        # for loads
        first_storage_unit = grid_model.get_storages()[0]  # first static generator is a `LoadInfo`
        for storage in grid_model.get_storages():
            # storage is a `LoadInfo`
            storage.bus_id

)mydelimiter";

const std::string DocIterator::ShuntContainer = R"mydelimiter(
    This class allows to iterate through the load of the :class:`lightsim2grid.network.LSGrid` easily, as if they were
    in a python list.

    Shunts are modeled as in pandapower and can be represented a the 
    `pandapower shunts <https://pandapower.readthedocs.io/en/latest/elements/shunt.html#electric-model>`_ .
    
    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # manipulate the load
        for shunt in grid_model.get_shunts():
            # do something with shunt !
            shunt.bus_id

        print(f"There are {len(grid_model.get_shunts())} shunts on the grid.")

        first_shunt = grid_model.get_shunts()[0]

    You can have a look at :class:`lightsim2grid.elements.ShuntInfo` for properties of these elements.

)mydelimiter";

const std::string DocIterator::ShuntInfo = R"mydelimiter(
    This class represents what you get from retrieving the shunts from 
    :class:`lightsim2grid.elements.ShuntContainer`.

    It allows to read information from each shunt of the powergrid.

    .. warning::
        Data ca only be accessed from this element. You cannot modify (yet) the grid using this class.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # for shunts
        first_shunt = grid_model.get_shunts()[0]  # first shunt, this is a `ShuntInfo`
        for shunt in grid_model.get_shunts():
            # shunt is a `ShuntInfo`
            shunt.bus_id

)mydelimiter";

const std::string DocIterator::TrafoContainer = R"mydelimiter(
    This class allows to iterate through the transformers of the :class:`lightsim2grid.network.LSGrid` easily, as if they were
    in a python list.

    Transformers are modeled as in pandapower and can be represented a the 
    `pandapower transformers <https://pandapower.readthedocs.io/en/latest/elements/trafo.html#electric-model>`_ .
    
    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # manipulate the tranformers
        for trafo in grid_model.get_trafos():
            # do something with trafo !
            trafo.bus_hv_id

        print(f"There are {len(grid_model.get_trafos())} transformers on the grid.")

        first_transformer = grid_model.get_trafos()[0]

    You can have a look at :class:`lightsim2grid.elements.TrafoInfo` for properties of these elements.

)mydelimiter";

const std::string DocIterator::TrafoInfo = R"mydelimiter(
    This class represents what you get from retrieving the transformers from 
    :class:`lightsim2grid.elements.TrafoContainer`.

    It allows to read information from each transformer of the powergrid.

    Transformers have two sides, one is "hv" for "high voltage" and one is "lv" for "low voltage" that are connected and linked to each other
    by some equations.

    For accessing the results, it's basically the same as having two "elements" (so you get two "voltage_magnitude" `res_v_kv`,
    two "injected power" `res_p_mw` etc.)

    .. warning::
        Data ca only be accessed from this element. You cannot modify (yet) the grid using this class.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # for transformers
        first_transformer = grid_model.get_trafos()[0]  # first transformer, this is a `TrafoInfo`
        for trafo in grid_model.get_trafos():
            # trafo is a `TrafoInfo`
            trafo.bus_hv_id

    Notes
    -----
    Transformer are modeled using the "line model".

    Usually, the "or" side is the "hv" side and the "ex" side is the "lv" side.

    The tap ratio `n` bellow is a complex number with its magnitude corresponding to the tap ratio and its
    angle to the phase shifter.

    For more information about the model and the equations linking all the quantities, please visit 
    `matpower manual <https://matpower.org/docs/MATPOWER-manual.pdf>`_ , especially the "3. Modeling" and the
    "3.2 Branches" subsection, as well as the equation 3.1, 3.2 and 3.3 therein.
    
)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::ratio = R"mydelimiter(
    Retrieve the ratio (absolute value of the complex coefficient `n` in the powerline model). It has no units

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::shift_rad = R"mydelimiter(
    Retrieve the shift angle (angle of the complex coefficient `n` in the powerline model). It is given in radian (and not in degree)

)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::is_tap_hv_side = R"mydelimiter(
    Gives whether the tap (both for the ratio and the phase shifter) is located "hv" side (default, when ``True``) or 
    "lv" side (when ``False``).

)mydelimiter";

const std::string DocIterator::bus_hv_id = R"mydelimiter(
    Get the bus id (as an integer) at which the "hv" side of the transformer is connected. If `-1` is returned it means
    that the transformer is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus1_trafo`. To move
    this side to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus1_trafo`.

)mydelimiter";

const std::string DocIterator::bus_lv_id = R"mydelimiter(
    Get the bus id (as an integer) at which the "lv" side of the transformer is connected. If `-1` is returned it means
    that the transformer is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus2_trafo`. To move
    this side to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus2_trafo`.

)mydelimiter";

const std::string DocIterator::res_p_hv_mw = R"mydelimiter(
    Get the active power in MW for at the "hv" side of the transformer. If it is positive it means power is absorbed by the transformer.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_p_lv_mw = R"mydelimiter(
    Get the active power in MW for at the "lv" side of the transformer. If it is positive it means power is absorbed by the transformer.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_q_hv_mvar = R"mydelimiter(
    Get the reactive power in MVAr for at the "hv" side of the transformer. If it is positive it means power is absorbed by the transformer.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_q_lv_mvar = R"mydelimiter(
    Get the reactive power in MVAr for at the "lv" side of the transformer. If it is positive it means power is absorbed by the transformer.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_theta_hv_deg = R"mydelimiter(
    Get the angle of the complex voltage (in degree, not in radian) of the bus at which this "hv" side of the transformer is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_theta_deg"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_theta_lv_deg = R"mydelimiter(
    Get the angle of the complex voltage (in degree, not in radian) of the bus at which this "lv" side of the transformer is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_theta_deg"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_v_hv_kv = R"mydelimiter(
    Get the magnitude of the complex voltage (in kV) of the bus at which this "hv" side of the transformer is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_v_kv"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_v_lv_kv = R"mydelimiter(
    Get the magnitude of the complex voltage (in kV) of the bus at which this "lv" side of the transformer is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_v_kv"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_a_lv_ka = R"mydelimiter(
    Get the current flows (in kA) at the "lv" side of the transformer.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_a_hv_ka = R"mydelimiter(
    Get the current flows (in kA) at the "hv" side of the transformer.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::LineContainer = R"mydelimiter(
    This class allows to iterate through the powerlines of the :class:`lightsim2grid.network.LSGrid` easily, as if they were
    in a python list.

    Powerlines are modeled as in pandapower and can be represented a the 
    `pandapower lines <https://pandapower.readthedocs.io/en/latest/elements/line.html#electric-model>`_ .
    
    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # manipulate the powerlines
        for line in grid_model.get_lines():
            # do something with line !
            line.bus1_id

        print(f"There are {len(grid_model.get_lines())} lines on the grid.")

        first_line = grid_model.get_lines()[0]

    You can have a look at :class:`lightsim2grid.elements.LineInfo` for properties of these elements.

)mydelimiter";

const std::string DocIterator::LineInfo = R"mydelimiter(
    This class represents what you get from retrieving the powerlines from 
    :class:`lightsim2grid.elements.LineContainer`.

    It allows to read information from each powerline of the powergrid.

    Powerlines have two sides, "1" and "2" (called "or" for "origin" and "ex" for "extremity" in older
    lightsim2grid versions), that are connected and linked to each other by some equations.

    For accessing the results, it's basically the same as having two "elements" (so you get two "voltage_magnitude" `res_v_kv`,
    two "injected power" `res_p_mw` etc.)

    .. warning::
        Data ca only be accessed from this element. You cannot modify (yet) the grid using this class.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # for powerlines
        first_line = grid_model.get_lines()[0]  # first line, this is a `LineInfo`
        for line in grid_model.get_lines():
            # line is a `LineInfo`
            line.bus1_id

    Notes
    -----
    Line are modeled using the "line model" as shown in the schema at the end of the paragraph.

    The tap ratio `n` on this schema will be 1.0 for all powerline. If you want to model phase shifters, please
    model them as Trafo (see :class:`lightsim2grid.elements.TrafoInfo`)

    For more information about the model and the equations linking all the quantities, please visit 
    `matpower manual <https://matpower.org/docs/MATPOWER-manual.pdf>`_ , especially the "3. Modeling" and the
    "3.2 Branches" subsection, as well as the equation 3.1, 3.2 and 3.3 therein.
    
)mydelimiter" + DocIterator::line_model;

const std::string DocIterator::get_bus_id_side_1 = R"mydelimiter(
    ``bus_1_id`` for every element of this container, as a single array: element ``i`` of the
    result is that element's side-1 bus id, ``-1`` if disconnected on that side.

)mydelimiter";

const std::string DocIterator::get_bus_id_side_2 = R"mydelimiter(
    ``bus_2_id`` for every element of this container, as a single array: element ``i`` of the
    result is that element's side-2 bus id, ``-1`` if disconnected on that side.

)mydelimiter";

const std::string DocIterator::res_p_1_mw = R"mydelimiter(
    Get the active power in MW at side 1 of the line. If it is positive it means power is absorbed by the line.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_p_2_mw = R"mydelimiter(
    Get the active power in MW at side 2 of the line. If it is positive it means power is absorbed by the line.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_q_1_mvar = R"mydelimiter(
    Get the reactive power in MVAr at side 1 of the line. If it is positive it means power is absorbed by the line.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_q_2_mvar = R"mydelimiter(
    Get the reactive power in MVAr at side 2 of the line. If it is positive it means power is absorbed by the line.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_theta_1_deg = R"mydelimiter(
    Get the angle of the complex voltage (in degree, not in radian) of the bus at which side 1 of the line is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_theta_deg"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_theta_2_deg = R"mydelimiter(
    Get the angle of the complex voltage (in degree, not in radian) of the bus at which side 2 of the line is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_theta_deg"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_v_1_kv = R"mydelimiter(
    Get the magnitude of the complex voltage (in kV) of the bus at which side 1 of the line is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_v_kv"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_v_2_kv = R"mydelimiter(
    Get the magnitude of the complex voltage (in kV) of the bus at which side 2 of the line is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_v_kv"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_a_1_ka = R"mydelimiter(
    Get the current flows (in kA) at side 1 of the line.

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_a_2_ka = R"mydelimiter(
    Get the current flows (in kA) at side 2 of the line.

)mydelimiter" + DocIterator::only_avail_res;


const std::string DocIterator::DCLineContainer = R"mydelimiter(
    This class allows to iterate through the hvdc lines of the :class:`lightsim2grid.network.LSGrid` easily,
    as if they were in a python list. (Kept under the historical name `DCLineContainer` / `get_dclines()` for
    backward compatibility; the legacy pandapower dc line is now just a special case of the model below.)

    The model follows powsybl IIDM / open-loadflow: the hvdc line itself owns the active power
    (`p_setpoint_mw`, drawn at the rectifier, and `converters_mode`, saying which side rectifies), while its
    two embedded converter stations (`station1` / `station2`, one on each side of the line, see
    :class:`lightsim2grid.elements.ConverterStationInfo`) own the reactive power / voltage behaviour and can
    be controlled independently for their voltage setpoint. See :class:`lightsim2grid.elements.HvdcLineInfo`
    for the loss model turning the setpoint at the rectifier side into the active power actually injected at
    the other side, and for the angle-droop ("AC emulation") alternative to a fixed setpoint.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # manipulate the hvdc lines (usually there are none...)
        for hvdc_line in grid_model.get_dclines():
            # do something with the line !
            hvdc_line.bus1_id

        print(f"There are {len(grid_model.get_dclines())} hvdc lines on the grid.")

    You can have a look at :class:`lightsim2grid.elements.HvdcLineInfo` for properties of these elements.

)mydelimiter";


const std::string DocIterator::DCLineInfo = R"mydelimiter(
    This class represents what you get from retrieving the hvdc lines from
    :class:`lightsim2grid.elements.HvdcLineContainer`.

    It allows to read information from each hvdc line of the powergrid.

    Hvdc lines have two sides, "1" and "2", each with its own converter station (`station1` / `station2`,
    see :class:`lightsim2grid.elements.ConverterStationInfo`) -- the equivalent of the "origin" / "extremity"
    naming used in older lightsim2grid versions for AC powerlines and transformers.

    For accessing the results, it's basically the same as having two "elements" (so you get two "voltage
    magnitude" `res_v1_kv` / `res_v2_kv`, two "injected power" `res_p1_mw` / `res_p2_mw`, etc.)

    .. warning::
        Data can only be read from this element. You cannot modify (yet) the grid using this class.

    Examples
    --------

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend

        # create a lightsim2grid "gridmodel"
        env_name = ... # eg. "l2rpn_case14_test"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # for hvdc lines
        first_hvdc_line = grid_model.get_dclines()[0]  # first hvdc line, this is an `HvdcLineInfo`
        for hvdc_line in grid_model.get_dclines():
            # hvdc_line is an `HvdcLineInfo`
            hvdc_line.bus1_id

    Notes
    -----
    See :func:`lightsim2grid.elements.HvdcLineInfo.target_p1_mw` for the active-power loss model turning the
    setpoint given at the rectifier side into the active power actually injected at the other side, and
    `droop_enabled` / `droop_p0_mw` / `droop_k_mw_per_rad` for the angle-droop ("AC emulation") alternative,
    where the active power follows the angle difference between the two sides instead of a fixed setpoint.

)mydelimiter";

const std::string DocIterator::target_p_1_mw_dcline = R"mydelimiter(
    The active power target (in MW) of the converter station on side 1 of the hvdc line, generator sign
    convention (positive = power injected into the AC grid at side 1).

    For a line NOT in angle-droop mode, this is derived from `p_setpoint_mw` / `converters_mode` through the
    loss model described in :class:`lightsim2grid.elements.HvdcLineInfo` -- it is the target for the AC
    powerflow, not necessarily equal to `p_setpoint_mw` itself (which is always >= 0 and lives at the
    rectifier side, whichever side that is). See `target_p2_mw` for the side-2 counterpart.

    .. note::
        In angle-droop mode (`droop_enabled` is True), the active power actually used by the solver instead
        follows `p0 + k * (theta1 - theta2)` and is NOT read from this field; see `droop_p0_mw` /
        `droop_k_mw_per_rad`.

)mydelimiter";

const std::string DocIterator::target_p_2_mw_dcline = R"mydelimiter(
    The active power target (in MW) of the converter station on side 2 of the hvdc line, generator sign
    convention (positive = power injected into the AC grid at side 2). See `target_p1_mw` for the side-1
    counterpart and the loss model turning one into the other.

)mydelimiter";

const std::string DocIterator::target_vm_1_pu_dcline = R"mydelimiter(
    The target voltage setpoint (in pu, NOT in kV) of the converter station on side 1 of the hvdc line.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_v1_dcline`.

)mydelimiter";

const std::string DocIterator::target_vm_2_pu_dcline = R"mydelimiter(
    The target voltage setpoint (in pu, NOT in kV) of the converter station on side 2 of the hvdc line.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_v2_dcline`.

)mydelimiter";

const std::string DocIterator::dc_line_formula = R"mydelimiter(

    .. note::
        The active power actually injected at one side of an hvdc line is derived from the active power
        setpoint at the rectifier side through a loss model (mirrors open-loadflow's
        `HvdcUtils.getConverterStationTargetP`, extended with the legacy pandapower fixed-loss term)::

            line_in   = (1 - lf_rect) * (1 - loss_pct / 100) * p_setpoint_mw
            line_loss = r_ohm * line_in^2 / nominal_v_kv^2        (0 when nominal_v_kv == 0)
            received  = (1 - lf_inv) * (line_in - line_loss) - loss_mw

        where `p_setpoint_mw` (>= 0) is drawn at the rectifier side (`converters_mode` says which side that
        is), `lf_rect` / `lf_inv` are the rectifier / inverter converter stations' own loss factors, and
        `received` is the target active power (generator convention) at the non-rectifier side. The legacy
        pandapower dc line maps onto this exactly with station loss factors = 0 and `r_ohm` = 0.

    .. note::
        Both `target_p1_mw` and `target_p2_mw` use the **generator** sign convention: a positive value means
        power is injected into the AC grid at that side (so a positive `target_p1_mw` means power flows from
        side 2 to side 1 through the line).

    .. note::
        In angle-droop mode (`droop_enabled` is True), none of the above applies: the active power instead
        follows `p0 + k * (theta1 - theta2)`; see `droop_p0_mw` / `droop_k_mw_per_rad` / `status_droop`.

)mydelimiter";

const std::string DocIterator::loss_pct = R"mydelimiter(
    The `loss_pct` (relative loss, in percent) parameter of the hvdc line, used in the active-power loss
    model below.

)mydelimiter" + DocIterator::dc_line_formula;

const std::string DocIterator::loss_mw = R"mydelimiter(
    The `loss_mw` (flat loss, in MW) parameter of the hvdc line, used in the active-power loss model below.

)mydelimiter" + DocIterator::dc_line_formula;

const std::string DocIterator::res_p_1_mw_dcline = R"mydelimiter(
    The active power actually injected at side 1 of the hvdc line (in MW, generator convention).

)mydelimiter" + DocIterator::only_avail_res + DocIterator::dc_line_formula;

const std::string DocIterator::res_p_2_mw_dcline = R"mydelimiter(
    The active power actually injected at side 2 of the hvdc line (in MW, generator convention).

)mydelimiter" + DocIterator::only_avail_res + DocIterator::dc_line_formula;

const std::string DocIterator::res_q_1_mvar_dcline = R"mydelimiter(
    The reactive power actually injected at side 1 of the hvdc line (in MVAr, generator convention).

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_q_2_mvar_dcline = R"mydelimiter(
    The reactive power actually injected at side 2 of the hvdc line (in MVAr, generator convention).

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_v_1_kv_dcline = R"mydelimiter(
    Get the magnitude of the complex voltage (in kV) of the bus at which side 1 of the hvdc line is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_v_kv"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_v_2_kv_dcline = R"mydelimiter(
    Get the magnitude of the complex voltage (in kV) of the bus at which side 2 of the hvdc line is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_v_kv"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_theta_1_deg_dcline = R"mydelimiter(
    Get the angle of the complex voltage (in degree, not in radian) of the bus at which side 1 of the hvdc
    line is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_theta_deg"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::res_theta_2_deg_dcline = R"mydelimiter(
    Get the angle of the complex voltage (in degree, not in radian) of the bus at which side 2 of the hvdc
    line is connected.

    .. note::
        All elements (load, generators, side of powerline etc.) connected at the same bus have the same "res_theta_deg"

)mydelimiter" + DocIterator::only_avail_res;

const std::string DocIterator::converters_mode = R"mydelimiter(
    Which side of the HVDC line rectifies -- ``0`` means side 1 is the rectifier (side 2 the
    inverter), ``1`` means side 2 is the rectifier (side 1 the inverter).

    Active power flows from the rectifier side to the inverter side, minus losses -- see
    :attr:`p_setpoint_mw` and the loss model described in
    :class:`lightsim2grid.elements.HvdcLineInfo`.

)mydelimiter";

const std::string DocIterator::p_setpoint_mw = R"mydelimiter(
    Active power drawn at the rectifier side of the HVDC line (MW, always ``>= 0``): which
    physical side that is depends on :attr:`converters_mode`.

    The power actually delivered at the other (inverter) side is this value minus the resistive
    (:attr:`r_ohm`) and converter
    (:attr:`~lightsim2grid.elements.ConverterStationInfo.loss_factor`) losses -- see the loss
    model described in :class:`lightsim2grid.elements.HvdcLineInfo`.

    .. note::
        When :attr:`droop_enabled` is ``True``, this setpoint is not used: the active power
        instead follows the angle-droop equation, see :attr:`droop_enabled`.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_p_dcline`
    (:attr:`target_p1_mw` / :attr:`p2_mw` are then derived from it, not settable directly).

)mydelimiter";

const std::string DocIterator::r_ohm = R"mydelimiter(
    DC line resistance (Ohm), used in the resistive loss term of the loss model described in
    :class:`lightsim2grid.elements.HvdcLineInfo`.

    ``0.`` for lines that do not model a resistive loss (e.g. the legacy pandapower-shaped hvdc
    lines).

)mydelimiter";

const std::string DocIterator::nominal_v_kv = R"mydelimiter(
    DC nominal voltage (kV) of the line, used together with :attr:`r_ohm` in the resistive loss
    term described in :class:`lightsim2grid.elements.HvdcLineInfo`.

    The resistive loss term is ``0.`` when this is ``0.`` (e.g. the legacy pandapower-shaped
    hvdc lines, which do not model DC resistive losses).

)mydelimiter";

const std::string DocIterator::droop_enabled = R"mydelimiter(
    Whether angle-droop control ("AC emulation", IIDM ``HvdcAngleDroopActivePowerControl``) is
    enabled for this HVDC line.

    When ``True``, the active power is not fixed at :attr:`p_setpoint_mw` but instead follows
    the angle difference between the two sides::

        raw_mw = droop_p0_mw + droop_k_mw_per_rad * (theta_1 - theta_2)

    saturated at :attr:`pmax_1to2_mw` / :attr:`pmax_2to1_mw` -- see :attr:`status_droop` for the
    regime currently in effect.

    .. note::
        Angle-droop cannot run once either converter station is individually disconnected while
        the line stays otherwise connected (the remote angle is no longer available): it then
        falls back to the fixed :attr:`p_setpoint_mw` for that line, regardless of this flag.

)mydelimiter";

const std::string DocIterator::droop_p0_mw = R"mydelimiter(
    Angle-droop set point ``p0`` (MW): the active power flow (side 1 to side 2) when the two
    sides' voltage angles are equal.

    Only meaningful when :attr:`droop_enabled` is ``True`` -- see :attr:`droop_enabled` for the
    full equation.

)mydelimiter";

const std::string DocIterator::droop_k_mw_per_rad = R"mydelimiter(
    Angle-droop slope ``k`` (MW per radian of angle difference between the two sides).

    Only meaningful when :attr:`droop_enabled` is ``True`` -- see :attr:`droop_enabled` for the
    full equation.

)mydelimiter";

const std::string DocIterator::pmax_1to2_mw = R"mydelimiter(
    Maximum active power (MW) the angle-droop equation is allowed to deliver from side 1 to
    side 2 before saturating -- see :attr:`droop_enabled` and :attr:`status_droop`.

    Only meaningful when :attr:`droop_enabled` is ``True``.

)mydelimiter";

const std::string DocIterator::pmax_2to1_mw = R"mydelimiter(
    Maximum active power (MW) the angle-droop equation is allowed to deliver from side 2 to
    side 1 before saturating -- see :attr:`droop_enabled` and :attr:`status_droop`.

    Only meaningful when :attr:`droop_enabled` is ``True``.

)mydelimiter";

const std::string DocIterator::status_droop = R"mydelimiter(
    The angle-droop regime currently in effect -- ``0`` means the raw droop equation applies
    unsaturated (linear), ``+1`` means it is saturated at :attr:`pmax_1to2_mw` (flow forced from
    side 1 to side 2), ``-1`` means it is saturated at :attr:`pmax_2to1_mw` (flow forced from
    side 2 to side 1).

    .. note::
        This is an INPUT to the powerflow, not something it decides on its own: switching regime
        changes which equation is stamped in the jacobian, so which regime applies is decided by
        an outer loop (typically in Python, between two solves), not by this solve itself. Use
        :func:`lightsim2grid.network.LSGrid.set_status_droop_hvdc` /
        :func:`lightsim2grid.network.LSGrid.get_status_droop_hvdc` to set / read it at the grid
        level.

    Only meaningful when :attr:`droop_enabled` is ``True``.

)mydelimiter";

const std::string DocIterator::station_side_1 = R"mydelimiter(
    The converter station on side 1 of this HVDC line, as a
    :class:`lightsim2grid.elements.ConverterStationInfo`.

)mydelimiter";

const std::string DocIterator::station_side_2 = R"mydelimiter(
    The converter station on side 2 of this HVDC line, as a
    :class:`lightsim2grid.elements.ConverterStationInfo`.

)mydelimiter";

const std::string DocIterator::ConverterStationInfo = R"mydelimiter(
    This class represents what you get from retrieving one side's converter station of an
    :class:`lightsim2grid.elements.HvdcLineInfo` (:attr:`~lightsim2grid.elements.HvdcLineInfo.station1`
    / :attr:`~lightsim2grid.elements.HvdcLineInfo.station2`).

    It follows the IIDM model of powsybl: a station is either a VSC (voltage source converter --
    behaves like a generator, either regulating voltage or with a fixed reactive setpoint, see
    :attr:`voltage_regulator_on`) or a LCC (line commutated converter -- behaves like a load,
    always consuming ``Q = abs(P) * tan(acos(power_factor))``), see :attr:`converter_type`.

    The active power of a station (:attr:`target_p_mw`, generator sign convention) is not an
    independent input: it is derived from the owning HVDC line's active power setpoint (or its
    angle-droop behaviour) and the loss model -- see :class:`lightsim2grid.elements.HvdcLineInfo`.

    .. warning::
        Data can only be read from this element. You cannot modify (yet) the grid using this
        class directly (see :class:`lightsim2grid.elements.HvdcLineInfo` for how to act on the
        owning HVDC line).

)mydelimiter";

const std::string DocIterator::converter_type = R"mydelimiter(
    Whether this converter station is a VSC (``0``, voltage source converter) or a LCC (``1``,
    line commutated converter).

    See :class:`lightsim2grid.elements.ConverterStationInfo` for the behaviour of each.

)mydelimiter";

const std::string DocIterator::loss_factor = R"mydelimiter(
    Converter loss factor (fraction, between ``0.`` and ``1.``) applied when deriving this
    station's active power from the owning HVDC line's power flow -- see the loss model
    described in :class:`lightsim2grid.elements.HvdcLineInfo`.

)mydelimiter";

const std::string DocIterator::power_factor = R"mydelimiter(
    LCC power factor -- the reactive power consumed by the station is
    ``Q = abs(P) * tan(acos(power_factor))``.

    Only meaningful when :attr:`converter_type` is ``1`` (LCC); always ``1.`` (unused) for VSC
    stations.

)mydelimiter";


// ---------------------------------------------------------------------------
// per-container specific variants of bus_id / connected / target_p_mw / target_q_mvar /
// target_vm_pu / pos_topo_vect / sub_id, cross-referencing the LSGrid getter/setter -- see
// the (shared, generic) definitions above for the base wording each of these starts from.
// ---------------------------------------------------------------------------

const std::string DocIterator::load_bus_id = R"mydelimiter(
    Get the bus id (as an integer) at which this load is connected. If ``-1`` is returned it
    means the load is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus_load`. To move
    this load to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus_load`.

)mydelimiter";

const std::string DocIterator::gen_bus_id = R"mydelimiter(
    Get the bus id (as an integer) at which this generator is connected. If ``-1`` is returned it
    means the generator is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus_gen`. To move
    this generator to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus_gen`.

)mydelimiter";

const std::string DocIterator::shunt_bus_id = R"mydelimiter(
    Get the bus id (as an integer) at which this shunt is connected. If ``-1`` is returned it
    means the shunt is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus_shunt`. To move
    this shunt to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus_shunt`.

)mydelimiter";

const std::string DocIterator::sgen_bus_id = R"mydelimiter(
    Get the bus id (as an integer) at which this static generator is connected. If ``-1`` is
    returned it means the static generator is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus_sgen`. To move
    this static generator to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus_sgen`.

)mydelimiter";

const std::string DocIterator::storage_bus_id = R"mydelimiter(
    Get the bus id (as an integer) at which this storage unit is connected. If ``-1`` is returned
    it means the storage unit is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus_storage`. To move
    this storage unit to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus_storage`.

)mydelimiter";

const std::string DocIterator::svc_bus_id = R"mydelimiter(
    Get the bus id (as an integer) at which this SVC is connected. If ``-1`` is returned it means
    the SVC is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus_svc`. To move
    this SVC to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus_svc`.

)mydelimiter";

const std::string DocIterator::line_bus1_id = R"mydelimiter(
    Get the bus id (as an integer) at which side 1 of the line is connected. If ``-1`` is
    returned it means that the line is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus1_powerline`. To
    move this side to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus1_powerline`.

)mydelimiter";

const std::string DocIterator::line_bus2_id = R"mydelimiter(
    Get the bus id (as an integer) at which side 2 of the line is connected. If ``-1`` is
    returned it means that the line is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus2_powerline`. To
    move this side to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus2_powerline`.

)mydelimiter";

const std::string DocIterator::hvdc_bus1_id = R"mydelimiter(
    Get the bus id (as an integer) at which converter station 1 of the HVDC line is connected. If
    ``-1`` is returned it means that side is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus1_dcline`. To move
    this converter station to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus1_dcline`.

)mydelimiter";

const std::string DocIterator::hvdc_bus2_id = R"mydelimiter(
    Get the bus id (as an integer) at which converter station 2 of the HVDC line is connected. If
    ``-1`` is returned it means that side is disconnected.

    (This is the gridmodel / global bus id, not the solver bus id -- see
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` to convert.)

    Read-only here; equivalent to :func:`lightsim2grid.network.LSGrid.get_bus2_dcline`. To move
    this converter station to another bus, call :func:`lightsim2grid.network.LSGrid.change_bus2_dcline`.

)mydelimiter";

const std::string DocIterator::load_connected = R"mydelimiter(
    Get the status (``True`` = connected, ``False`` = disconnected) of this load.

    Read-only here. To disconnect / reconnect it, call
    :func:`lightsim2grid.network.LSGrid.deactivate_load` /
    :func:`lightsim2grid.network.LSGrid.reactivate_load`.

)mydelimiter";

const std::string DocIterator::gen_connected = R"mydelimiter(
    Get the status (``True`` = connected, ``False`` = disconnected) of this generator.

    Read-only here. To disconnect / reconnect it, call
    :func:`lightsim2grid.network.LSGrid.deactivate_gen` /
    :func:`lightsim2grid.network.LSGrid.reactivate_gen`.

)mydelimiter";

const std::string DocIterator::shunt_connected = R"mydelimiter(
    Get the status (``True`` = connected, ``False`` = disconnected) of this shunt.

    Read-only here. To disconnect / reconnect it, call
    :func:`lightsim2grid.network.LSGrid.deactivate_shunt` /
    :func:`lightsim2grid.network.LSGrid.reactivate_shunt`.

)mydelimiter";

const std::string DocIterator::sgen_connected = R"mydelimiter(
    Get the status (``True`` = connected, ``False`` = disconnected) of this static generator.

    Read-only here. To disconnect / reconnect it, call
    :func:`lightsim2grid.network.LSGrid.deactivate_sgen` /
    :func:`lightsim2grid.network.LSGrid.reactivate_sgen`.

)mydelimiter";

const std::string DocIterator::storage_connected = R"mydelimiter(
    Get the status (``True`` = connected, ``False`` = disconnected) of this storage unit.

    Read-only here. To disconnect / reconnect it, call
    :func:`lightsim2grid.network.LSGrid.deactivate_storage` /
    :func:`lightsim2grid.network.LSGrid.reactivate_storage`.

)mydelimiter";

const std::string DocIterator::svc_connected = R"mydelimiter(
    Get the status (``True`` = connected, ``False`` = disconnected) of this SVC.

    Read-only here. To disconnect / reconnect it, call
    :func:`lightsim2grid.network.LSGrid.deactivate_svc` /
    :func:`lightsim2grid.network.LSGrid.reactivate_svc`.

)mydelimiter";

const std::string DocIterator::line_connected_global = R"mydelimiter(
    Get the *global* status (``True`` as soon as either side is connected) of this powerline.

    Read-only here. To disconnect / reconnect both sides at once, call
    :func:`lightsim2grid.network.LSGrid.deactivate_powerline` /
    :func:`lightsim2grid.network.LSGrid.reactivate_powerline`; see :attr:`connected1` /
    :attr:`connected2` and their own setters to act on a single side ("half-open").

)mydelimiter";

const std::string DocIterator::trafo_connected_global = R"mydelimiter(
    Get the *global* status (``True`` as soon as either side is connected) of this transformer.

    Read-only here. To disconnect / reconnect both sides at once, call
    :func:`lightsim2grid.network.LSGrid.deactivate_trafo` /
    :func:`lightsim2grid.network.LSGrid.reactivate_trafo`; see :attr:`connected1` /
    :attr:`connected2` and their own setters to act on a single side ("half-open").

)mydelimiter";

const std::string DocIterator::hvdc_connected_global = R"mydelimiter(
    Get the *global* status (``True`` as soon as either converter station is connected) of this
    HVDC line.

    Read-only here. To disconnect / reconnect both stations at once, call
    :func:`lightsim2grid.network.LSGrid.deactivate_dcline` /
    :func:`lightsim2grid.network.LSGrid.reactivate_dcline`; see :attr:`connected1` /
    :attr:`connected2` and their own setters to act on a single station ("half-open").

)mydelimiter";

const std::string DocIterator::line_connected1 = R"mydelimiter(
    Get the status of side 1 of this powerline alone (relevant for a "half-open" line, see
    :attr:`connected_global` for the combined status).

    Read-only here. To disconnect / reconnect only this side, call
    :func:`lightsim2grid.network.LSGrid.deactivate_powerline_side1` /
    :func:`lightsim2grid.network.LSGrid.reactivate_powerline_side1`.

)mydelimiter";

const std::string DocIterator::line_connected2 = R"mydelimiter(
    Get the status of side 2 of this powerline alone, see :attr:`connected1`.

    Read-only here. To disconnect / reconnect only this side, call
    :func:`lightsim2grid.network.LSGrid.deactivate_powerline_side2` /
    :func:`lightsim2grid.network.LSGrid.reactivate_powerline_side2`.

)mydelimiter";

const std::string DocIterator::trafo_connected1 = R"mydelimiter(
    Get the status of side 1 (hv) of this transformer alone, see :attr:`connected_global`.

    Read-only here. To disconnect / reconnect only this side, call
    :func:`lightsim2grid.network.LSGrid.deactivate_trafo_side1` /
    :func:`lightsim2grid.network.LSGrid.reactivate_trafo_side1`.

)mydelimiter";

const std::string DocIterator::trafo_connected2 = R"mydelimiter(
    Get the status of side 2 (lv) of this transformer alone, see :attr:`connected_global`.

    Read-only here. To disconnect / reconnect only this side, call
    :func:`lightsim2grid.network.LSGrid.deactivate_trafo_side2` /
    :func:`lightsim2grid.network.LSGrid.reactivate_trafo_side2`.

)mydelimiter";

const std::string DocIterator::hvdc_connected1 = R"mydelimiter(
    Get the status of converter station 1 of this HVDC line alone, see :attr:`connected_global`.

    Read-only here. To disconnect only this station, call
    :func:`lightsim2grid.network.LSGrid.deactivate_dcline_side1` (there is no per-station
    reconnect: :func:`lightsim2grid.network.LSGrid.reactivate_dcline` reconnects both stations
    at once).

)mydelimiter";

const std::string DocIterator::hvdc_connected2 = R"mydelimiter(
    Get the status of converter station 2 of this HVDC line alone, see :attr:`connected_global`.

    Read-only here. To disconnect only this station, call
    :func:`lightsim2grid.network.LSGrid.deactivate_dcline_side2` (there is no per-station
    reconnect: :func:`lightsim2grid.network.LSGrid.reactivate_dcline` reconnects both stations
    at once).

)mydelimiter";

const std::string DocIterator::load_target_p_mw = R"mydelimiter(
    Get the active power setpoint (MW, load convention -- positive = power is absorbed from the
    grid) of this load.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_p_load`.

)mydelimiter";

const std::string DocIterator::gen_target_p_mw = R"mydelimiter(
    Get the active power setpoint (MW, generator convention -- positive = power is injected to
    the grid) of this generator.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_p_gen`.

)mydelimiter";

const std::string DocIterator::shunt_target_p_mw = R"mydelimiter(
    Get the active power (MW, load convention) of this shunt.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_p_shunt`.

)mydelimiter";

const std::string DocIterator::sgen_target_p_mw = R"mydelimiter(
    Get the active power setpoint (MW, generator convention) of this static generator.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_p_sgen`.

)mydelimiter";

const std::string DocIterator::storage_target_p_mw = R"mydelimiter(
    Get the active power setpoint (MW, load convention) of this storage unit.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_p_storage`.

)mydelimiter";

const std::string DocIterator::load_target_q_mvar = R"mydelimiter(
    Get the reactive power setpoint (MVAr, load convention) of this load.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_q_load`.

)mydelimiter";

const std::string DocIterator::shunt_target_q_mvar = R"mydelimiter(
    Get the reactive power (MVAr, load convention) of this shunt.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_q_shunt`.

)mydelimiter";

const std::string DocIterator::sgen_target_q_mvar = R"mydelimiter(
    Get the reactive power setpoint (MVAr, generator convention) of this static generator.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_q_sgen`.

)mydelimiter";

const std::string DocIterator::storage_target_q_mvar = R"mydelimiter(
    Get the reactive power setpoint (MVAr, load convention) of this storage unit. Ignored when
    the unit regulates its bus' voltage (:attr:`voltage_regulator_on`).

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_q_storage`.

)mydelimiter";

const std::string DocIterator::storage_voltage_regulator_on = R"mydelimiter(
    Whether this storage unit regulates the voltage magnitude of its bus (a PV bus, like a local
    voltage-regulating generator; ``False``: a plain PQ injection). Set by the grid loaders
    (:func:`lightsim2grid.network.LSGrid.init_storages_full`).

)mydelimiter";

const std::string DocIterator::storage_target_vm_pu = R"mydelimiter(
    Get the voltage magnitude setpoint (pu, NOT kV) of this storage unit, read only when
    :attr:`voltage_regulator_on` is ``True``.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_v_storage`.

)mydelimiter";

const std::string DocIterator::storage_min_q_mvar = R"mydelimiter(
    Minimum reactive power (MVAr, generator convention) of this storage unit, the lower end of
    the range used to split its bus' reactive residual when it regulates the voltage.

)mydelimiter";

const std::string DocIterator::storage_max_q_mvar = R"mydelimiter(
    Maximum reactive power (MVAr, generator convention) of this storage unit, see
    :attr:`min_q_mvar`.

)mydelimiter";

const std::string DocIterator::storage_min_p_mw = R"mydelimiter(
    Minimum active power (MW, generator convention) of this storage unit -- OPTIONAL: NaN if
    the grid was never given any (see :func:`lightsim2grid.network.LSGrid.set_storage_p_limits`).

    .. warning::
        Generator convention, like :attr:`min_q_mvar`: this is what the unit can INJECT, so it
        is the opposite way round from :attr:`target_p_mw` and :attr:`res_p_mw`, which are in
        the load convention.

    Nothing enforces it; it is what says whether the active power a distributed slack ended up
    asking of this unit is one it could actually deliver (see the batch algorithms'
    ``compute_physical_violations``).

)mydelimiter";

const std::string DocIterator::storage_max_p_mw = R"mydelimiter(
    Maximum active power (MW, generator convention) of this storage unit -- OPTIONAL, see
    :attr:`min_p_mw`.

)mydelimiter";

const std::string DocIterator::storage_regulated_bus_id = R"mydelimiter(
    Grid bus id whose voltage this element regulates: the bus of the element ``regulated_type`` /
    ``regulated_id`` give, its own bus unless told otherwise. -1 if that element is out of service.

)mydelimiter";

const std::string DocIterator::gen_target_vm_pu = R"mydelimiter(
    Get the voltage magnitude setpoint (pu, NOT kV) of this generator.

    Read-only here. To change it, call :func:`lightsim2grid.network.LSGrid.change_v_gen`.

)mydelimiter";

const std::string DocIterator::load_pos_topo_vect = R"mydelimiter(
    Get the position of this load in the grid2op "topo_vect" vector (``-1`` if never set).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_load_pos_topo_vect`.

)mydelimiter";

const std::string DocIterator::gen_pos_topo_vect = R"mydelimiter(
    Get the position of this generator in the grid2op "topo_vect" vector (``-1`` if never set).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_gen_pos_topo_vect`.

)mydelimiter";

const std::string DocIterator::shunt_pos_topo_vect = R"mydelimiter(
    Get the position of this shunt in the grid2op "topo_vect" vector (``-1`` if never set).

    Shunts have no dedicated ``LSGrid`` position setter -- unlike other elements, shunts are not
    part of grid2op's topology vector.

)mydelimiter";

const std::string DocIterator::sgen_pos_topo_vect = R"mydelimiter(
    Get the position of this static generator in the grid2op "topo_vect" vector (``-1`` if never
    set).

    Static generators have no dedicated ``LSGrid`` position setter -- unlike other elements, they
    are not part of grid2op's topology vector.

)mydelimiter";

const std::string DocIterator::storage_pos_topo_vect = R"mydelimiter(
    Get the position of this storage unit in the grid2op "topo_vect" vector (``-1`` if never
    set).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_storage_pos_topo_vect`.

)mydelimiter";

const std::string DocIterator::svc_pos_topo_vect = R"mydelimiter(
    Get the position of this SVC in the grid2op "topo_vect" vector (``-1`` if never set).

    SVCs have no dedicated ``LSGrid`` position setter -- unlike other elements, they are not part
    of grid2op's topology vector.

)mydelimiter";

const std::string DocIterator::line_pos1_topo_vect = R"mydelimiter(
    Get the position of side 1 of this powerline in the grid2op "topo_vect" vector (``-1`` if
    never set).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_line_pos1_topo_vect`.

)mydelimiter";

const std::string DocIterator::line_pos2_topo_vect = R"mydelimiter(
    Get the position of side 2 of this powerline in the grid2op "topo_vect" vector (``-1`` if
    never set).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_line_pos2_topo_vect`.

)mydelimiter";

const std::string DocIterator::trafo_pos1_topo_vect = R"mydelimiter(
    Get the position of side 1 (hv) of this transformer in the grid2op "topo_vect" vector (``-1``
    if never set).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_trafo_pos1_topo_vect`.

)mydelimiter";

const std::string DocIterator::trafo_pos2_topo_vect = R"mydelimiter(
    Get the position of side 2 (lv) of this transformer in the grid2op "topo_vect" vector (``-1``
    if never set).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_trafo_pos2_topo_vect`.

)mydelimiter";

const std::string DocIterator::hvdc_pos1_topo_vect = R"mydelimiter(
    Get the position of converter station 1 of this HVDC line in the grid2op "topo_vect" vector
    (``-1`` if never set).

    HVDC lines have no dedicated ``LSGrid`` position setter -- unlike AC lines and transformers,
    they are not part of grid2op's topology vector.

)mydelimiter";

const std::string DocIterator::hvdc_pos2_topo_vect = R"mydelimiter(
    Get the position of converter station 2 of this HVDC line in the grid2op "topo_vect" vector
    (``-1`` if never set), see :attr:`pos1_topo_vect`.

)mydelimiter";

const std::string DocIterator::load_sub_id = R"mydelimiter(
    Get the substation id of this load (``-1`` if never set; called "voltage level" in
    pypowsybl).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_load_to_subid`.

)mydelimiter";

const std::string DocIterator::gen_sub_id = R"mydelimiter(
    Get the substation id of this generator (``-1`` if never set; called "voltage level" in
    pypowsybl).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_gen_to_subid`.

)mydelimiter";

const std::string DocIterator::shunt_sub_id = R"mydelimiter(
    Get the substation id of this shunt (``-1`` if never set; called "voltage level" in
    pypowsybl).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_shunt_to_subid`.

)mydelimiter";

const std::string DocIterator::sgen_sub_id = R"mydelimiter(
    Get the substation id of this static generator (``-1`` if never set; called "voltage level"
    in pypowsybl).

    Static generators have no dedicated ``LSGrid`` substation-id setter.

)mydelimiter";

const std::string DocIterator::storage_sub_id = R"mydelimiter(
    Get the substation id of this storage unit (``-1`` if never set; called "voltage level" in
    pypowsybl).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_storage_to_subid`.

)mydelimiter";

const std::string DocIterator::svc_sub_id = R"mydelimiter(
    Get the substation id of this SVC (``-1`` if never set; called "voltage level" in pypowsybl).

    SVCs have no dedicated ``LSGrid`` substation-id setter.

)mydelimiter";

const std::string DocIterator::line_sub1_id = R"mydelimiter(
    Get the substation id of side 1 of this powerline (``-1`` if never set; called "voltage
    level" in pypowsybl).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_line_to_sub1_id`.

)mydelimiter";

const std::string DocIterator::line_sub2_id = R"mydelimiter(
    Get the substation id of side 2 of this powerline (``-1`` if never set; called "voltage
    level" in pypowsybl).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_line_to_sub2_id`.

)mydelimiter";

const std::string DocIterator::trafo_sub1_id = R"mydelimiter(
    Get the substation id of side 1 (hv) of this transformer (``-1`` if never set; called
    "voltage level" in pypowsybl).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_trafo_to_sub1_id`.

)mydelimiter";

const std::string DocIterator::trafo_sub2_id = R"mydelimiter(
    Get the substation id of side 2 (lv) of this transformer (``-1`` if never set; called
    "voltage level" in pypowsybl).

    Read-only here; this is set once, by the grid loaders, via
    :func:`lightsim2grid.network.LSGrid.set_trafo_to_sub2_id`.

)mydelimiter";

const std::string DocIterator::hvdc_sub1_id = R"mydelimiter(
    Get the substation id of converter station 1 of this HVDC line (``-1`` if never set; called
    "voltage level" in pypowsybl).

    HVDC lines have no dedicated ``LSGrid`` substation-id setter.

)mydelimiter";

const std::string DocIterator::hvdc_sub2_id = R"mydelimiter(
    Get the substation id of converter station 2 of this HVDC line (``-1`` if never set; called
    "voltage level" in pypowsybl), see :attr:`sub1_id`.

)mydelimiter";

const std::string DocIterator::substation_name = R"mydelimiter(
    Get the name of this substation. Names are optional and might not be set when reading the
    grid.

    Read-only here; set in bulk (every substation at once), via
    :func:`lightsim2grid.network.LSGrid.set_substation_names`.

)mydelimiter";

const std::string DocLSGrid::LSGrid = R"mydelimiter(
    This class represent a lightsim2grid power network. All the elements that can be manipulated by
    lightsim2grid are represented here.

    We do not recommend to use this class directly, but rather to use a :class:`lightsim2grid.lightSimBackend.LightSimBackend`.

    Examples
    ---------

    We **DO NOT** recommend to do:

    .. code-block:: python

        import lightsim2grid
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower network for example pp_net = pn.case118() 

        grid_model = init_from_pandapower(pp_net)

    It's better to do:

    .. code-block:: python

        import grid2op
        from lightsim2grid import LightSimBackend
        env_name = ...  # any grid2op environment
        grid2op_env = grid2op.make(env_name, backend=LightSimBackend())

        grid_model = grid2op_env.backend._grid

    The best way to use this class is through the `LightSimBackend` and not to use it directly !

)mydelimiter";

const std::string DocLSGrid::check_grid = R"mydelimiter(
    Check that the grid is internally consistent and safe to run a powerflow on.

    It verifies that every index the grid carries is in range: the bus id of each
    element (load, generator, static generator, storage, shunt, line, transformer,
    hvdc line, static var compensator), the substation id and the position in the
    topology vector (both optional), and the generator slack / remote-regulated bus
    references.

    This is called automatically when a grid is loaded (from a pickle or from the
    fast binary format), and by the grid loaders (from pandapower, pypowsybl,
    matpower or powermodels). After an ``init_*`` (a grid built by hand), it is also
    run once by the next :func:`LSGrid.ac_pf`, :func:`LSGrid.dc_pf`,
    :func:`LSGrid.check_solution` or batch algorithm built on the grid. You normally do
    not need to call it yourself; it is exposed so you can validate a grid you built
    or modified by hand as soon as it is complete.

    Raises
    ------
    IndexError
        (C++ ``std::out_of_range``) if an index is out of range.
    RuntimeError
        (C++ ``std::runtime_error``) on a structural inconsistency.

    Returns
    -------
    None
        If the grid is consistent.

    Notes
    -----
    Runs in time proportional to the number of elements in the grid, so it is cheap
    compared to a powerflow.

)mydelimiter";

const std::string DocLSGrid::change_algorithm =  R"mydelimiter(
    This function allows to control which solver is used during the powerflow. See the section :ref:`available-powerflow-solvers` for
    more information about them.

    .. seealso:: :attr:`lightsim2grid.algorithm.AlgorithmType` for a list of the available algorithms (NB: some algorithms might not be available on all platform)

    .. note::
        If the algorithm type entered is a `DC` algorithm (**eg** from :attr:`lightsim2grid.algorithm.AlgorithmType`,
        `DC_SparseLU`, `DC_KLU` or `DC_NICSLU`), it will change the `_dc_solver` otherwise the regular `_solver`
        is modified.

    .. rubric:: Examples

    .. code-block:: python

        from lightsim2grid.algorithm import AlgorithmType
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # change the algorithm used for the powerflow
        # to use internally a Newton Raphson algorithm with the Eigen sparse LU linear solver
        lightsim_grid_model.change_algorithm(AlgorithmType.NR_SparseLU)

)mydelimiter";

const std::string DocLSGrid::available_default_algorithms =  R"mydelimiter(
    Return the list of the names of the algorithm available on the current lightsim2grid installation.

    This is a list of :attr:`lightsim2grid.algorithm.AlgorithmType`.

)mydelimiter";


const std::string DocLSGrid::available_algorithm_names =  R"mydelimiter(
    Returns the names of all registered algorithms, including any loaded plugins, as a list of
    string.

)mydelimiter";

const std::string DocLSGrid::get_computation_time = R"mydelimiter(
    Return the total computation time (in second) spend in the solver when performing a powerflow.

    This is equivalent to the `get_computation_time` of the :func:`lightsim2grid.algorithm.AlgorithmSelector.get_computation_time` of
    the solver used (:func:`lightsim2grid.network.LSGrid.get_solver`)
    
)mydelimiter";
const std::string DocLSGrid::get_dc_computation_time = R"mydelimiter(
    Return the total computation time (in second) spend in the solver (used to perform DC approximation) when performing a DC powerflow.

    This is equivalent to the `get_computation_time` of the :func:`lightsim2grid.algorithm.AlgorithmSelector.get_computation_time` of
    the DC solver used (:func:`lightsim2grid.network.LSGrid.get_dc_solver`)
    
)mydelimiter";
const std::string DocLSGrid::get_algo_type = R"mydelimiter(
    Return the type of the solver currently used.

    This is equivalent to the `get_type` of the :func:`lightsim2grid.algorithm.AlgorithmSelector.get_type` of
    the solver used.

)mydelimiter";
const std::string DocLSGrid::get_dc_algo_type = R"mydelimiter(
    Return the type of the solver currently used to compute DC powerflow.

)mydelimiter";
const std::string DocLSGrid::get_algo_name = R"mydelimiter(
    Return the registry name of the solver currently used (for example ``"NR_KLU"``), the name
    :func:`lightsim2grid.network.LSGrid.change_algorithm` accepts.

    Unlike :func:`lightsim2grid.network.LSGrid.get_algo_type`, it also names the algorithms that have
    no :class:`lightsim2grid.algorithm.AlgorithmType` value (plugins, and built-ins registered by
    name only, such as ``NRSing_KLUStaticPivot``), which all read ``AlgorithmType.Custom`` there.

)mydelimiter";
const std::string DocLSGrid::get_algo = R"mydelimiter(
    Return the solver currently in use as a :func:`lightsim2grid.algorithm.AlgorithmSelector` instance.

)mydelimiter";
const std::string DocLSGrid::get_dc_algo = R"mydelimiter(
    Return the solver currently in use as a :func:`lightsim2grid.algorithm.AlgorithmSelector` instance for the dc powerflow.

)mydelimiter";

const std::string DocLSGrid::get_ac_algo_controler = R"mydelimiter(
    Return the AC solver family's change-tracking flags, as a
    :class:`lightsim2grid.algorithm.AlgoControl` instance.

    A grid modification (eg. disconnecting a line, changing a setpoint) sets one or more of these
    flags; the AC solver reads and resets them the next time it runs an AC powerflow, so it only
    recomputes what actually changed since the last one. Mostly useful for debugging /
    introspecting exactly what a given modification invalidated.

    .. seealso::
        :func:`get_dc_algo_controler` for the independent set of flags tracked for the DC solver
        family.

)mydelimiter";

const std::string DocLSGrid::get_dc_algo_controler = R"mydelimiter(
    Return the DC solver family's change-tracking flags, as a
    :class:`lightsim2grid.algorithm.AlgoControl` instance.

    Same as :func:`get_ac_algo_controler`, but for the DC solver family: the two are tracked
    independently since a DC powerflow does not consume (and reset) the AC flags, and vice versa.

)mydelimiter";

const std::string DocLSGrid::_ls_to_orig = R"mydelimiter(
    Has the size of the number of possible buses in lightsim2grid (*ie*
    ``n_sub_ * max_nb_bus_per_sub_``) and gives the id of the corresponding bus in the original
    grid (pandapower or pypowsybl).

    If ``-1`` is present, then this bus does not exist in the original grid, it is only present
    in the lightsim2grid gridmodel.

)mydelimiter";

const std::string DocLSGrid::_orig_to_ls = R"mydelimiter(
    Opposite to :attr:`_ls_to_orig`. Has the size of the number of buses in the original grid
    (pandapower or pypowsybl) and tells to which bus of lightsim2grid it corresponds. It should
    be an integer ``>= 0`` and ``< n_sub_ * max_nb_bus_per_sub_``.

)mydelimiter";

const std::string DocLSGrid::_max_nb_bus_per_sub = R"mydelimiter(
    Do not modify it after loading!

)mydelimiter";

const std::string DocLSGrid::_init_kwargs = R"mydelimiter(
    ``dict`` (``str`` -> ``str``) of the relevant kwargs this grid was built with (eg by
    :func:`lightsim2grid.network.init_from_pypowsybl`), for example
    ``{"sort_index": "True", "buses_for_sub": "False"}``. Empty for a grid not built that way, or
    a default-constructed one.

)mydelimiter";

const std::string DocLSGrid::_bus_fusion_rep = R"mydelimiter(
    Fused-bus lookup, size :func:`total_bus` (empty if unset / not built with bus fusion). For
    each ls bus id, gives the ls bus id of the "representative" bus it was merged into by
    ``fuse_zero_impedance_branches`` (identity for a bus not involved in any fusion). Set by
    :func:`lightsim2grid.network.init_from_pypowsybl`; only ever read by downstream Python result
    views (eg ``LightsimResultNetwork``), never by any C++ powerflow logic.

)mydelimiter";

const std::string DocLSGrid::get_ac_algo_config = R"mydelimiter(
    Return the AC solver's :class:`lightsim2grid.algorithm.AlgoConfig` (scaling/refactor policy
    type and parameters).

)mydelimiter";

const std::string DocLSGrid::set_ac_algo_config = R"mydelimiter(
    Apply a :class:`lightsim2grid.algorithm.AlgoConfig` to the AC solver (restores scaling/refactor
    policy and parameters).

)mydelimiter";

const std::string DocLSGrid::get_dc_algo_config = R"mydelimiter(
    Return the DC solver's :class:`lightsim2grid.algorithm.AlgoConfig` (no-op for non-NR solvers,
    returns an empty config).

)mydelimiter";

const std::string DocLSGrid::set_dc_algo_config = R"mydelimiter(
    Apply a :class:`lightsim2grid.algorithm.AlgoConfig` to the DC solver.

)mydelimiter";

const std::string DocLSGrid::change_algorithm_by_name = R"mydelimiter(
    Change the AC (or DC) algorithm by registry name. Accepts built-in names and plugin names
    registered via ``load_solver_plugin()``.

    .. seealso::
        :func:`change_algorithm` to change it by :class:`lightsim2grid.algorithm.AlgorithmType`
        instead.

)mydelimiter";

const std::string DocLSGrid::set_bus_voltage_limits = R"mydelimiter(
    Set the per-bus min/max operating voltage (in kV), one value per bus (see :func:`get_bus_vn_kv`).

)mydelimiter";

const std::string DocLSGrid::get_bus_vmin_kv = R"mydelimiter(
    Per-bus min operating voltage, in kV (``NaN`` if not provided for a given bus, empty array if
    never set).

)mydelimiter";

const std::string DocLSGrid::get_bus_vmax_kv = R"mydelimiter(
    Per-bus max operating voltage, in kV (``NaN`` if not provided for a given bus, empty array if
    never set).

)mydelimiter";

const std::string DocLSGrid::get_svcs = R"mydelimiter(
    Get the container of all the Static Var Compensators (SVC), as a
    :class:`lightsim2grid.elements.SvcContainer`.

)mydelimiter";

const std::string DocLSGrid::turnedoff_no_pv = R"mydelimiter(
    Turned-off generators (or generators with ``target_p_mw == 0``) will not be PV buses: they
    will not maintain voltage.

)mydelimiter";

const std::string DocLSGrid::turnedoff_pv = R"mydelimiter(
    Turned-off generators (or generators with ``target_p_mw == 0``) will be PV buses: they will
    maintain voltage. This is the default.

)mydelimiter";

const std::string DocLSGrid::set_angle_ref_bus = R"mydelimiter(
    Make a bus (gridmodel id) the angle reference: the one bus whose voltage angle is fixed
    (``slack_ids[0]`` for the algorithms). It is a pure gauge -- flows depend on angle
    differences only -- and needs no unit on it: the active power balancing is shared by the
    units that can join it (:attr:`~lightsim2grid.elements.GenInfo.can_join_slack`), wherever
    they are.

    Any bus of the grid is accepted (another id raises); a bus that is disconnected at the next
    solve is replaced by the rule (:func:`choose_angle_ref_bus`), which forgets the user's
    choice. Kept otherwise: nothing else moves it, neither a unit joining or leaving the
    balancing, a weight nor a set-point.

    Kept by :func:`copy`, a pickle and :func:`save_binary`, hence by the batch algorithms built
    from this grid, which use it as the reference of the whole batch. Without a user's choice, a
    batch with ``handle_disconnected_grid`` or topological actions picks its own reference (see
    their ``get_angle_ref_bus``), so its angles can differ from those of an ``ac_pf`` by a
    rotation: setting it aligns the two. Set it before building the batch object (it works on a
    copy of the grid); ``ContingencyAnalysis.pick_angle_ref_bus`` suggests one.

    With a detailed topology, a bus of a substation that follows its switches is refused: they may
    give its id to another bus. Use :func:`set_angle_ref_element` there.

)mydelimiter";

const std::string DocLSGrid::set_angle_ref_element = R"mydelimiter(
    Put the angle reference (see :func:`set_angle_ref_bus`) on the bus of an element or of a busbar
    section, given by its type (:class:`~lightsim2grid.elements.TerminalKind`) and its id. The
    reference follows it when it moves.

    While it has no bus (disconnected, or a section left alone), the grid's own choice stands in
    (:func:`choose_angle_ref_bus`) and :func:`get_angle_ref_bus_by_user` is ``False``. It is the
    reference again once it has one.

)mydelimiter";

const std::string DocLSGrid::get_angle_ref_element = R"mydelimiter(
    What :func:`set_angle_ref_element` was given, as ``(type, id)``: ``(TerminalKind.NONE, -1)`` if
    the angle reference was chosen as a bus, or by the grid.

)mydelimiter";

const std::string DocLSGrid::adopt_angle_ref_bus = R"mydelimiter(
    Make a bus (gridmodel id) the angle reference as the rule's choice, not the user's
    (:func:`get_angle_ref_bus_by_user` is then ``False``): it is kept while its bus is
    connected, and when it leaves the grid it is re-chosen by the rule
    (:func:`choose_angle_ref_bus`), exactly as with :func:`set_angle_ref_bus`. What differs is
    what reads the user's choice: a batch built from the grid picks its own reference when the
    grid has none of the user's.

    This is what the grid loaders use: the reference bus of the source file (pandapower's
    ``ext_grid``, the MATPOWER / PowerModels reference bus) is where the angle is measured
    from, not a choice the user made.

)mydelimiter";

const std::string DocLSGrid::get_angle_ref_bus = R"mydelimiter(
    The bus (gridmodel id) holding the angle reference (see :func:`set_angle_ref_bus`), the
    user's choice or the rule's (:func:`get_angle_ref_bus_by_user`). ``-1`` while none was
    chosen yet: the next solve applies the rule.

)mydelimiter";

const std::string DocLSGrid::get_angle_ref_bus_by_user = R"mydelimiter(
    Whether :func:`get_angle_ref_bus` is the user's choice (:func:`set_angle_ref_bus`) or the
    rule's (:func:`choose_angle_ref_bus`).

)mydelimiter";

const std::string DocLSGrid::choose_angle_ref_bus = R"mydelimiter(
    Apply the selection rule of the angle reference now and keep its choice, as the rule's (the
    user's choice, if any, is forgotten). Returns the bus (gridmodel id).

    Among the connected buses of the main component (the largest), deterministically: the
    highest nominal voltage; then the most meshed one (the most powerline / transformer ends
    connected to it, as OpenLoadFlow's ``MostMeshedSlackBusSelector``); then the largest total
    ``max_p`` of the connected generators on it; then the lowest bus id.

    The next solve applies the same rule by itself when no reference was chosen yet, or when the
    bus holding it left the grid.

)mydelimiter";

const std::string DocLSGrid::set_fixed_phasor_slack = R"mydelimiter(
    Opt-in (``False`` by default), read by ``NRSing_*`` only: every bus of the units that can
    join the active power balancing is a fixed phasor (fixed magnitude and angle), as several
    pandapower ``ext_grid`` or infinite buses are. Each extra fixed angle removes an active power
    equation, and the free active power of those buses closes the balance between them.

    Without it, ``NRSing_*`` fixes the angle of :func:`get_angle_ref_bus` alone, that bus takes
    the whole balancing, and the other buses of units that can join are ordinary PV / PQ buses.

)mydelimiter";

const std::string DocLSGrid::get_active_power_balancing = R"mydelimiter(
    The active power balancing of the last converged solve (MW, generator convention): what the
    units that joined it absorbed in total, the losses and the set-point imbalance alike, the
    part no unit could take (:func:`get_active_power_mismatch`) included. ``NaN`` before any
    solve, and after a solve that did not converge.

)mydelimiter";

const std::string DocLSGrid::get_active_power_mismatch = R"mydelimiter(
    The part of the active power balancing of the last converged solve that no unit could take
    (MW, generator convention): power the grid model cannot account for, left on the angle
    reference with no unit to publish it. It is not ``0`` when no unit that can join the
    balancing (:attr:`~lightsim2grid.elements.GenInfo.can_join_slack`, with a positive weight
    and not held at a bound) sits on a bus that had to take a share of it: with ``NRSing_*``,
    the angle reference without such a unit; with an algorithm that distributes the slack, the
    angle reference when no unit could take any share at all.

    Above :func:`get_max_active_power_mismatch_mw` in magnitude, the solve converged but reports
    ``ErrorType.ActivePowerUnbalanced``: its voltages are a valid solution, the balance of the
    grid's elements is not. With a ``DistributedSlack`` outer loop (``NROuter_*``), what is left
    on the reference within the loop's own tolerance (its ``slack_bus_p_max_mismatch_mw``) is
    accepted, as OpenLoadFlow does: what it left there after sharing, or a mismatch it found within
    that tolerance and did not share. ``NaN`` before any solve, and after a solve that did not
    converge.

)mydelimiter";

const std::string DocLSGrid::set_max_active_power_mismatch_mw = R"mydelimiter(
    What the magnitude of :func:`get_active_power_mismatch` may reach (MW, finite and ``>= 0``,
    ``0`` by default) before a converged solve reports ``ErrorType.ActivePowerUnbalanced``.

)mydelimiter";

const std::string DocLSGrid::set_ignore_status_global = R"mydelimiter(
    Ignore the ``global_status`` flags for powerlines and transformers (set to ``True`` if you
    want to control each side of a powerline / transformer independently). Default: ``False``.

)mydelimiter";

const std::string DocLSGrid::set_synch_status_both_side = R"mydelimiter(
    Synchronize the status of each side of a powerline / transformer: if you disconnect one side,
    the other side is also disconnected. Default: ``True``.

    With ``False``, a branch can be connected at one side only ("half-open"): it stays globally
    connected as long as one of its sides is, whatever order the sides were switched in.

)mydelimiter";

const std::string DocLSGrid::get_line_names = R"mydelimiter(
    Names of the powerlines, as set by ``set_line_names``; empty if never set.

)mydelimiter";

const std::string DocLSGrid::get_trafo_names = R"mydelimiter(
    Names of the transformers, as set by ``set_trafo_names``; empty if never set.

)mydelimiter";

const std::string DocLSGrid::set_line_current_limit_side1 = R"mydelimiter(
    Set the side-1 current limit of each powerline, in kA (see
    :attr:`lightsim2grid.elements.LineInfo.limit_a1_ka`).

)mydelimiter";

const std::string DocLSGrid::set_line_current_limit_side2 = R"mydelimiter(
    Set the side-2 current limit of each powerline, in kA (see
    :attr:`lightsim2grid.elements.LineInfo.limit_a2_ka`).

)mydelimiter";

const std::string DocLSGrid::set_trafo_current_limit_side1 = R"mydelimiter(
    Set the side-1 current limit of each transformer, in kA (see
    :attr:`lightsim2grid.elements.TrafoInfo.limit_a1_ka`).

)mydelimiter";

const std::string DocLSGrid::set_trafo_current_limit_side2 = R"mydelimiter(
    Set the side-2 current limit of each transformer, in kA (see
    :attr:`lightsim2grid.elements.TrafoInfo.limit_a2_ka`).

)mydelimiter";

const std::string DocLSGrid::deactivate_powerline_side1 = R"mydelimiter(
    Disconnect only side 1 of a powerline (half-open). Needs
    ``set_synch_status_both_side(False)`` to keep side 2 connected.

)mydelimiter";

const std::string DocLSGrid::deactivate_powerline_side2 = R"mydelimiter(
    Disconnect only side 2 of a powerline (half-open). Needs
    ``set_synch_status_both_side(False)`` to keep side 1 connected.

)mydelimiter";

const std::string DocLSGrid::reactivate_powerline_side1 = R"mydelimiter(
    Reconnect only side 1 of a powerline. With ``set_synch_status_both_side(True)`` side 2
    follows; otherwise a powerline disconnected as a whole is connected again once both its ends are.

)mydelimiter";

const std::string DocLSGrid::reactivate_powerline_side2 = R"mydelimiter(
    Reconnect only side 2 of a powerline. With ``set_synch_status_both_side(True)`` side 1
    follows; otherwise a powerline disconnected as a whole is connected again once both its ends are.

)mydelimiter";

const std::string DocLSGrid::deactivate_trafo_side1 = R"mydelimiter(
    Disconnect only side 1 of a transformer (half-open). Needs
    ``set_synch_status_both_side(False)`` to keep side 2 connected.

)mydelimiter";

const std::string DocLSGrid::deactivate_trafo_side2 = R"mydelimiter(
    Disconnect only side 2 of a transformer (half-open). Needs
    ``set_synch_status_both_side(False)`` to keep side 1 connected.

)mydelimiter";

const std::string DocLSGrid::reactivate_trafo_side1 = R"mydelimiter(
    Reconnect only side 1 of a transformer. With ``set_synch_status_both_side(True)`` side 2
    follows; otherwise a transformer disconnected as a whole is connected again once both its ends are.

)mydelimiter";

const std::string DocLSGrid::reactivate_trafo_side2 = R"mydelimiter(
    Reconnect only side 2 of a transformer. With ``set_synch_status_both_side(True)`` side 1
    follows; otherwise a transformer disconnected as a whole is connected again once both its ends are.

)mydelimiter";

const std::string DocLSGrid::get_lines_status_side1 = R"mydelimiter(
    Per-side status of each powerline's side 1 (relevant for half-open lines: ``get_lines_status()``
    is ``True`` as soon as either side is connected).

)mydelimiter";

const std::string DocLSGrid::get_lines_status_side2 = R"mydelimiter(
    Per-side status of each powerline's side 2, see :func:`get_lines_status_side1`.

)mydelimiter";

const std::string DocLSGrid::get_trafo_status_side1 = R"mydelimiter(
    Per-side status of each transformer's side 1, see :func:`get_lines_status_side1`.

)mydelimiter";

const std::string DocLSGrid::get_trafo_status_side2 = R"mydelimiter(
    Per-side status of each transformer's side 2, see :func:`get_lines_status_side1`.

)mydelimiter";

const std::string DocLSGrid::deactivate_dcline_side1 = R"mydelimiter(
    Disconnect only converter station 1 of an HVDC line; station 2 stays active (injecting /
    regulating).

)mydelimiter";

const std::string DocLSGrid::deactivate_dcline_side2 = R"mydelimiter(
    Disconnect only converter station 2 of an HVDC line; station 1 stays active (injecting /
    regulating).

)mydelimiter";

const std::string DocLSGrid::change_shift_trafo = R"mydelimiter(
    Change the phase-shift angle for a given transformer.

    .. warning::
        It should be expressed in radian (not in degree) -- see :func:`change_shift_trafo_deg`
        for the degree variant.

    If the flag ``ignore_tap_side_for_shift`` (*eg*
    ``lightsim_grid_model.get_trafos().ignore_tap_side_for_shift``) is ``False`` (the default),
    the angle is given at the tap side (side 1 or side 2). If this flag is ``True`` (*eg* the
    grid comes from pandapower) the phase-shift angle should instead be given at side 1 (the hv
    side in pandapower).

)mydelimiter";

const std::string DocLSGrid::change_shift_trafo_deg = R"mydelimiter(
    Same as :func:`change_shift_trafo` but the phase-shift angle is expressed in degree, not in
    radian.

)mydelimiter";

const std::string DocLSGrid::set_trafo_shift_dependent_rx = R"mydelimiter(
    Declare that (some) transformers have a series impedance (``r``, ``x``) that depends on their
    phase-shift angle ``alpha``, supplied as a per-transformer table of sample points
    ``alpha (rad) -> r/x correction (%)`` (the per-step r/x deltas of a pypowsybl phase-tap-changer;
    ``r%`` == ``x%``).

    The effective ``r`` / ``x`` is then ``base * (1 + corr(shift) / 100)``, interpolated on the
    current shift and refreshed whenever :func:`change_shift_trafo` / ``change_ratio_trafo`` is
    called. There is NO "tap" concept here: the dependency is purely on the (continuous) shift.

    Pass an empty list for a transformer without such a dependency; ``enable`` should be kept
    ``False`` for pandapower grids, which have no such data.

)mydelimiter";

const std::string DocLSGrid::set_gen_regulated_element = R"mydelimiter(
    What generator ``gen_id`` regulates the voltage of: the element ``(type, el_id)``, never a bus.
    The bus follows from it (:attr:`~lightsim2grid.elements.GenInfo.regulated_bus_id`), here and
    after every change of topology.

    ``type`` is a :class:`~lightsim2grid.elements.TerminalKind`:

    - ``ITSELF``: its own terminal ("local" regulation, the default of a grid). ``el_id`` is left out;
    - a load, a generator, a storage unit, one side of a line, of a transformer or of an HVDC line, ...:
      ``el_id`` is its position in the grid;
    - ``BUSBAR_SECTION``: ``el_id`` is its grid-wide id (:func:`get_busbar_sections`).

    While that element is disconnected (or its section on no bus), the regulation is suspended
    (:attr:`~lightsim2grid.elements.GenInfo.voltage_regulator_state`): the generator is PQ, at its
    reactive set-point. It regulates again, by itself, once the element is back.

    ``target_vm_pu`` is the new set-point, in pu of the nominal voltage of what is regulated. Left
    out, the current one is kept: a ``RuntimeError`` is raised if that nominal voltage changes.

    .. code-block:: python

        from lightsim2grid.elements import TerminalKind
        grid.set_gen_regulated_element(gen_id, TerminalKind.LOAD, load_id, target_vm_pu=1.02)
        grid.set_gen_regulated_element(gen_id, TerminalKind.ITSELF)

)mydelimiter";

const std::string DocLSGrid::set_svc_regulated_element = R"mydelimiter(
    What SVC ``svc_id`` regulates the voltage of in ``VOLTAGE`` mode, as
    :func:`set_gen_regulated_element` for a generator. Suspended, an SVC injects nothing (but its
    :attr:`~lightsim2grid.elements.SvcInfo.b0_pu`), as in ``OFF`` mode.

)mydelimiter";

const std::string DocLSGrid::set_storage_regulated_element = R"mydelimiter(
    What storage unit ``storage_id`` regulates the voltage of, as :func:`set_gen_regulated_element`
    for a generator. It shares the reactive power with the other units regulating the same bus, by
    their reactive ranges. Suspended, it injects its reactive set-point.

)mydelimiter";

const std::string DocLSGrid::set_hvdc_station_regulated_element = R"mydelimiter(
    What the VSC converter station of ``side`` (1 or 2) of HVDC line ``hvdc_id`` regulates the voltage
    of, as :func:`set_gen_regulated_element` for a generator, ``ITSELF`` being that end of the line.
    It shares the reactive power with the other units regulating the same bus, by their reactive
    ranges. Suspended, it injects its reactive set-point. Refused (``RuntimeError``) for an LCC
    station, which regulates nothing.

)mydelimiter";

const std::string DocLSGrid::init_busbar_sections = R"mydelimiter(
    Declare the busbar sections of a grid without detailed topology, so that a voltage regulator can
    name one (:func:`set_gen_regulated_element`): for each, its substation (in increasing order), the
    grid bus it is on (``-1``: none), which never changes, and its name (an empty list: no names).
    Called once by the grid loaders. A detailed topology (:func:`init_detailed_topology`) declares its
    own, which move with the switches.

)mydelimiter";

const std::string DocLSGrid::set_gen_regulated_bus = R"mydelimiter(
    Refused (``RuntimeError``): a generator regulates an element, not a bus. Use
    :func:`set_gen_regulated_element`.

)mydelimiter";

const std::string DocLSGrid::set_svc_regulated_bus = R"mydelimiter(
    Refused (``RuntimeError``): an SVC regulates an element, not a bus. Use
    :func:`set_svc_regulated_element`.

)mydelimiter";

const std::string DocLSGrid::set_gen_reactive_key = R"mydelimiter(
    Set the reactive sharing key of a generator (see
    :attr:`lightsim2grid.elements.GenInfo.reactive_key`; ``NaN``, 0 or a negative value remove it).

)mydelimiter";

const std::string DocLSGrid::set_status_droop_hvdc = R"mydelimiter(
    Set the angle-droop regime of an HVDC line (see
    :attr:`lightsim2grid.elements.HvdcLineInfo.status_droop`): ``0`` = linear, ``+1`` = saturated
    side 1 to side 2, ``-1`` = saturated side 2 to side 1.

    This is an INPUT of the solver, constant across one solve: the saturation logic is meant to be
    run between two solves (a Python outer loop).

)mydelimiter";

const std::string DocLSGrid::get_status_droop_hvdc = R"mydelimiter(
    Angle-droop regime of one HVDC line, see :func:`set_status_droop_hvdc`.

)mydelimiter";

const std::string DocLSGrid::get_status_droop_hvdc_vect = R"mydelimiter(
    Angle-droop regimes of every HVDC line, see :func:`set_status_droop_hvdc`.

)mydelimiter";

const std::string DocLSGrid::get_slack_col_solver = R"mydelimiter(
    Jacobian column of the ``MultiSlack`` ``slack_absorbed`` unknown (``-1`` when distributed
    slack is inactive).

)mydelimiter";

const std::string DocLSGrid::dim_J = R"mydelimiter(
    Dimension of the Newton-Raphson system of the last AC powerflow: the length of one cotangent
    handed to :func:`LSGrid.solve_JT`, and of one row of its result.

    The reverse-mode functions of a grid (``dim_J``, ``get_*_of_bus``, ``solve_JT``,
    ``gen_v_indirect_grad``, ``gen_p_indirect_grad``, ``get_gen_v_target_bus``,
    ``get_gen_v_share``) read the system the last :func:`LSGrid.ac_pf` left in its algorithm.
    They raise unless that was an AC Newton-Raphson (``NR_*``, ``NROuter_*``,
    ``NROuterDist_*``) that converged, with nothing changed on the grid since. Nothing is kept
    by the forward: a powerflow that is never differentiated pays nothing for it.

)mydelimiter";

const std::string DocLSGrid::get_theta_col_of_bus = R"mydelimiter(
    For each grid bus (the numbering of the voltages :func:`LSGrid.ac_pf` returns), the column
    of the Jacobian holding its voltage-ANGLE unknown, -1 where it has none (the reference
    slack, a bus outside the solve): where the angle part of that bus's cotangent goes in
    :func:`LSGrid.solve_JT`'s input.

)mydelimiter";

const std::string DocLSGrid::get_vm_col_of_bus = R"mydelimiter(
    Same as :func:`LSGrid.get_theta_col_of_bus` for the voltage-MAGNITUDE unknown: -1 at a bus
    whose magnitude is held fixed (a PV bus the solve did not reserve an unknown for, the slack).

)mydelimiter";

const std::string DocLSGrid::get_p_row_of_bus = R"mydelimiter(
    For each grid bus, the row of the Jacobian holding its ACTIVE power balance, -1 where it has
    none: where that bus's active injection gradient is read out of :func:`LSGrid.solve_JT`'s
    result (divided by ``sn_mva`` for a gradient per MW).

)mydelimiter";

const std::string DocLSGrid::get_q_row_of_bus = R"mydelimiter(
    Same as :func:`LSGrid.get_p_row_of_bus` for the REACTIVE power balance.

)mydelimiter";

const std::string DocLSGrid::solve_JT = R"mydelimiter(
    Solve the adjoint system ``J^T lambda = xbar`` of the last AC powerflow and return
    lambda, ``(k, dim_J)`` like ``xbar`` (k = 1 for the gradient of a scalar loss).

    ``J`` is the Jacobian of the last Newton solve, evaluated at the converged voltages. With
    outer loops, it is that of the system their last decisions left (a bus switched PQ, a unit
    held at a limit, a tap moved), each decision held: see :ref:`differentiable`. The
    multipliers of its identity rows (a bus pinned PV) are 0.

    The algorithm's own linear solver serves it: the symbolic analysis of the forward solve,
    one numeric refactorization at the converged voltages, made by the first call and kept
    until the next powerflow (or change of algorithm, of its configuration), and one
    transposed solve per row of ``xbar``. A linear solver without a transposed solve (NICSLU,
    CKTSO) has a KLU (or SparseLU) solver analyzed and factorized at every call instead.

    lambda is the gradient with respect to the per-unit bus injections: a load's active power
    gradient is ``-lambda[get_p_row_of_bus()[bus]] / sn_mva``, a generator's
    ``+lambda[...] / sn_mva`` plus :func:`LSGrid.gen_p_indirect_grad`.

)mydelimiter";

const std::string DocLSGrid::sensitivities_JT = R"mydelimiter(
    The derivatives of ``k`` outputs of the last AC powerflow with respect to every
    generator's target active power and voltage set-point, all at once.

    Parameters
    ----------
    grad_V: ``numpy.ndarray``, complex, ``(k_v, nb_bus)``
        One output per row: its derivative with respect to the voltage of each grid bus,
        ``dL/dRe(V) + 1j * dL/dIm(V)``. May have no row.
    xbar: ``numpy.ndarray``, ``(k_x, dim_J)``, optional
        More outputs, each given directly as a cotangent in the Jacobian's columns, as
        :func:`LSGrid.solve_JT` takes it (the unit vector at
        :func:`LSGrid.get_slack_col_solver` gives the response of the distributed slack).

    Returns
    -------
    d_gen_p: ``numpy.ndarray``, ``(k_v + k_x, nb_gen)``
        Derivative of each output with respect to each generator's target active power,
        per MW.
    d_gen_v: ``numpy.ndarray``, ``(k_v + k_x, nb_gen)``
        Derivative with respect to each generator's voltage set-point, per pu. Generators
        sharing a set-point each carry their :func:`LSGrid.get_gen_v_share` of it: the
        derivative with respect to that set-point is their sum. The rows of ``xbar`` have no
        direct term (the set-point's own effect on the magnitude it fixes).

    The rows of ``grad_V`` come first, then those of ``xbar``. Every right-hand side is
    solved in one block, out of the same factorization as :func:`LSGrid.solve_JT`. This is
    what :func:`LSGrid.solve_JT`, :func:`LSGrid.gen_p_indirect_grad`,
    :func:`LSGrid.gen_v_indirect_grad` and the direct half of the ``gen_v`` gradient give,
    row by row.

)mydelimiter";

const std::string DocLSGrid::gen_v_indirect_grad = R"mydelimiter(
    The indirect half of the ``gen_v`` gradient of the last AC powerflow, one entry per
    generator, already weighted by :func:`LSGrid.get_gen_v_share`: ``-lambda^T dF/dv``, the
    dS/d|V| column of the bus its set-point fixes (on the solve's own admittance matrix, the
    taps the outer loops settled on included), or lambda at its voltage-control group's
    voltage row. The direct half, ``Re(conj(V_b/|V_b|) . dL/dV_b) * share`` at the bus
    :func:`LSGrid.get_gen_v_target_bus` gives, is the caller's. ``lambda_`` is what
    :func:`LSGrid.solve_JT` returned.

)mydelimiter";

const std::string DocLSGrid::gen_p_indirect_grad = R"mydelimiter(
    What the ``gen_p`` gradient of the last AC powerflow owes beyond
    ``lambda[get_p_row_of_bus()[bus]] / sn_mva``, one entry per generator: zero but where an
    outer loop makes a unit's target P reach the solve otherwise -- a unit frozen at a limit of
    its capability curve (the slope of that limit), a unit the distributed slack of
    ``NROuterDist_*`` holds at a bound (its set-point moves nothing). ``lambda_`` is what
    :func:`LSGrid.solve_JT` returned.

)mydelimiter";

const std::string DocLSGrid::load_p_indirect_grad = R"mydelimiter(
    What the ``load_p`` gradient of the last AC powerflow owes beyond
    ``-lambda[get_p_row_of_bus()[bus]] / sn_mva``, one entry per load: zero but for a load the
    distributed slack of ``NROuterDist_*`` holds at a bound (its set-point moves nothing).
    ``lambda_`` is what :func:`LSGrid.solve_JT` returned.

    .. versionadded:: 1.4.0

)mydelimiter";

const std::string DocLSGrid::sgen_p_indirect_grad = R"mydelimiter(
    What the ``sgen_p`` gradient of the last AC powerflow owes beyond
    ``lambda[get_p_row_of_bus()[bus]] / sn_mva``, one entry per static generator: zero but for
    one the distributed slack of ``NROuterDist_*`` holds at a bound (its set-point moves
    nothing). ``lambda_`` is what :func:`LSGrid.solve_JT` returned.

    .. versionadded:: 1.4.0

)mydelimiter";

const std::string DocLSGrid::get_gen_v_target_bus = R"mydelimiter(
    Per generator, the grid bus whose voltage magnitude its set-point fixes in the last AC
    powerflow, -1 where it fixes none (disconnected, not regulating, regulating a bus a
    voltage-control group or an SVC / hvdc station holds). See
    ``get_gen_v_target_bus`` of the batch classes.

)mydelimiter";

const std::string DocLSGrid::get_gen_v_share = R"mydelimiter(
    Per generator, the share of its bus' (or group's) derivative its set-point carries in the
    last AC powerflow: 1/n where n generators tie, 0 where it reaches nothing (its bus switched
    PQ by the outer loops, its group held at a limit). What the direct half of the ``gen_v``
    gradient is weighted by.

)mydelimiter";

const std::string DocLSGrid::get_outer_trafo_admittances = R"mydelimiter(
    The transformers the last AC powerflow's outer loops left at another tap than the grid's,
    and the pi block they have there: ``(trafo_ids, blocks)``, ``blocks`` complex
    ``(n, 4)`` holding ``(y11, y12, y21, y22)`` in pu. What that powerflow's flows are computed
    with; empty without outer loops, or when no loop moved a tap.

)mydelimiter";

const std::string DocLSGrid::get_slack_absorbed_solver = R"mydelimiter(
    Converged value (pu) of the ``MultiSlack`` ``slack_absorbed`` unknown (``0`` when distributed
    slack is inactive). This is the ground truth after convergence -- not the ``0`` initial guess
    an external solver's own linearized derivation starts from.

)mydelimiter";

const std::string DocLSGrid::get_controller_q_solver = R"mydelimiter(
    Converged reactive injection (pu) per ``VoltageControl`` controller (a remote-regulating
    generator or a voltage-mode SVC), in controller registration order. Empty when the extension
    is inactive.

)mydelimiter";

const std::string DocLSGrid::get_controller_kind_solver = R"mydelimiter(
    Kind of each ``VoltageControl`` controller (``0`` = generator, ``1`` = SVC), same order as
    :func:`get_controller_q_solver`.

)mydelimiter";

const std::string DocLSGrid::get_controller_elem_id_solver = R"mydelimiter(
    Element id of each ``VoltageControl`` controller (generator id if a generator, SVC id if an
    SVC), same order as :func:`get_controller_q_solver`.

)mydelimiter";

const std::string DocLSGrid::get_controller_held_solver = R"mydelimiter(
    1 for each ``VoltageControl`` controller held at its frozen reactive output (see
    :func:`set_hold_frozen_regulators`), 0 for the others, same order as
    :func:`get_controller_q_solver`.

)mydelimiter";

const std::string DocLSGrid::get_controller_q_col_solver = R"mydelimiter(
    Jacobian column of each ``VoltageControl`` controller's own Q unknown, same order as
    :func:`get_controller_q_solver`.

    NOT the same as the bus-keyed ``get_q_to_J_col_solver``: that map only keeps the LAST
    controller registered at a given bus, so it silently collides whenever two controllers
    regulate reactive power from the same bus. External solvers rebuilding this bordered block
    must use this instead.

)mydelimiter";

const std::string DocLSGrid::get_p_buses_solver = R"mydelimiter(
    Compact ``(bus, row)`` pair list for the P equations -- the row/col counterpart of
    ``get_p_to_J_row_solver()``, preserving EVERY registration (a bus may appear more than once;
    see ``NRLedger``'s "Multiplicity rules"). Same length as :func:`get_p_rows_solver`.

)mydelimiter";

const std::string DocLSGrid::get_p_rows_solver = R"mydelimiter(
    Jacobian row of each entry in :func:`get_p_buses_solver`, same order.

)mydelimiter";

const std::string DocLSGrid::get_q_buses_solver = R"mydelimiter(
    Compact ``(bus, row)`` pair list for the Q equations, see :func:`get_p_buses_solver`.

)mydelimiter";

const std::string DocLSGrid::get_q_rows_solver = R"mydelimiter(
    Jacobian row of each entry in :func:`get_q_buses_solver`, same order.

)mydelimiter";

const std::string DocLSGrid::get_theta_buses_solver = R"mydelimiter(
    Compact ``(bus, col)`` pair list for the theta unknowns, see :func:`get_p_buses_solver`.

)mydelimiter";

const std::string DocLSGrid::get_theta_cols_solver = R"mydelimiter(
    Jacobian column of each entry in :func:`get_theta_buses_solver`, same order.

)mydelimiter";

const std::string DocLSGrid::get_vm_buses_solver = R"mydelimiter(
    Compact ``(bus, col)`` pair list for the Vm unknowns, see :func:`get_p_buses_solver`.

)mydelimiter";

const std::string DocLSGrid::get_vm_cols_solver = R"mydelimiter(
    Jacobian column of each entry in :func:`get_vm_buses_solver`, same order.

)mydelimiter";

const std::string DocLSGrid::get_hvdc_droop_data_solver = R"mydelimiter(
    ``(bus1, bus2, status, p0, k, lf1, lf2, r, pmax12, pmax21)``, one entry per CONNECTED
    droop-enabled HVDC line (solver bus numbering, pu). Ground truth for external solvers
    re-deriving the theta-dependent droop-flow contribution to F independently -- see
    ``HvdcDroopSolverData`` for the flow formula.

)mydelimiter";

const std::string DocLSGrid::copy = R"mydelimiter(
    Return a full, independent deep copy of this grid.

)mydelimiter";

const std::string DocLSGrid::timer_last_ac_pf = R"mydelimiter(
    Wall-clock time (seconds) of the last :func:`ac_pf` call, from pre-processing through
    result storage -- the whole call, not just the solver's own internal timers (see
    :func:`lightsim2grid.algorithm.NR_SparseLU.get_timers` /
    :func:`~lightsim2grid.algorithm.AlgorithmSelector.get_timers_jacobian` for those). ``0.`` if
    :func:`ac_pf` was never called.

)mydelimiter";

const std::string DocLSGrid::timer_last_dc_pf = R"mydelimiter(
    Same as :attr:`timer_last_ac_pf`, but for the last :func:`dc_pf` call.

)mydelimiter";

const std::string DocLSGrid::get_turnedoff_gen_pv = R"mydelimiter(
    Whether a turned-off generator (or one with ``target_p_mw == 0``) counts as a PV bus, as set
    by :func:`turnedoff_pv` / :func:`turnedoff_no_pv` (default: ``True``, ie :func:`turnedoff_pv`).

)mydelimiter";

const std::string DocLSGrid::update_slack_weights = R"mydelimiter(
    Recompute the distributed-slack weight of every generator, restricted to the ones for which
    ``could_be_slack`` is ``True`` (a boolean array, one entry per generator): each such
    generator's weight becomes proportional to its ``abs(target_p_mw)`` (or, if every candidate's
    ``target_p_mw`` is ``0.``, an equal split among them), and it can join the slack
    (:func:`set_gen_can_join_slack`), released if it was held at a bound. Every other generator
    can no longer join, its ``slack_weight`` kept. Only what changes raises a flag: called again
    with the same generators and set-points, it rebuilds nothing.

    .. seealso::
        :func:`update_slack_weights_by_id`, the same but taking a list of generator ids instead
        of a boolean mask.

)mydelimiter";

const std::string DocLSGrid::update_slack_weights_by_id = R"mydelimiter(
    Same as :func:`update_slack_weights`, but ``slack_ids`` is a list of candidate generator ids
    instead of a per-generator boolean mask.

)mydelimiter";

const std::string DocLSGrid::consider_only_main_component = R"mydelimiter(
    Restrict the grid to its main synchronous component: the connected component of the branch
    graph (powerlines, transformers, and any other connecting element) with the most buses, as
    OpenLoadFlow's, whether a slack bus is in it or not. Every element with no bus in that
    component is disconnected.

    An HVDC line with only one converter station in the main component is not fully disconnected:
    the in-main-component converter stays active (still injecting / regulating its scheduled
    power), and only the out-of-component one is opened -- see
    :class:`lightsim2grid.elements.HvdcLineContainer`.

    The units that can join the slack whose bus is outside the main component are disconnected
    with the rest of their island: they keep
    :attr:`~lightsim2grid.elements.GenInfo.can_join_slack` and their weight but take no share
    while disconnected, so that the slack is only distributed on the main component, and take
    their share again once reconnected (:func:`reactivate_gen`, :func:`update_topo`, ...). No unit
    is made to join: when none is left in the main component, the next solve reports what nothing
    took (:func:`get_active_power_mismatch`). An angle reference (:func:`get_angle_ref_bus`) outside
    the main component is replaced by the rule's choice in it (:func:`choose_angle_ref_bus`), the
    user's choice forgotten.

    With ``prebalance_active_power`` (default ``True``), the active power the islanding takes out --
    the set-points of the stranded generators and static generators, minus the stranded loads,
    storage units and shunts, plus the stranded HVDC converter stations (a rectifier leaving with
    its island takes its consumption out of the balance; the line keeps its in-main-component
    converter injecting) -- is then shared on the remaining units of the distributed slack as
    OpenLoadFlow's ``DistributedSlack`` outer loop would, with their ``[min_p, max_p]`` bounds
    and without crossing 0 MW: see :func:`prebalance_active_power`. Without limits (:func:`set_gen_p_limits` /
    :func:`set_storage_p_limits` never called) nothing saturates and the converged state is the
    same as without the redistribution, only the set-points move. Pass ``False`` to keep the
    set-points untouched (the grid2op backend and ``init_from_pypowsybl`` do).

    Returns a :class:`SlackRedistributionReport`: ``mismatch_mw`` is the power lost (even when
    ``prebalance_active_power`` is ``False``), the other fields say what was done with it.
    ``angle_ref_bus`` is the bus (gridmodel id) the next AC solve takes as the angle reference,
    and ``angle_ref_moved`` is ``True`` when that is no longer the bus it took before the call:
    the island cut the reference off, and the rule chose another bus of the main component. The
    angles of the next solve are then measured from that bus.

)mydelimiter";

const std::string DocLSGrid::cap_slack_at_active_limits = R"mydelimiter(
    OpenLoadFlow's distributed-slack rule applied to the solved state of this grid: a unit of the
    distributed slack (generator or storage unit) that the last :func:`ac_pf` pushed past its
    ``[min_p, max_p]`` by more than ``tol_mw`` -- a ``LOW_P`` / ``HIGH_P`` record of
    :func:`get_physical_violations` -- is held at that limit, and the grid is solved again
    (``max_iter``, ``tol`` -- in MVA, as for :func:`ac_pf` -- starting from its current voltages),
    until no unit is pushed out
    (``max_rounds``).

    The Newton solve's distributed slack has no bounds: it shares its whole mismatch between the
    participants by their weights, so a unit sitting at its ``max_p`` gets a share of a positive
    mismatch, which OpenLoadFlow never gives it. A grid whose set-points come from an OpenLoadFlow
    solve (see ``bake_outer_loops``) typically has such units, and a small mismatch of its own
    (its losses are not exactly OpenLoadFlow's): its base case then reports them, and so does
    nearly every contingency of a batch run on it.

    A capped unit gets its set-point at the limit (generator convention) and is held there (its
    ``slack_status`` reads ``AT_LOWER_BOUND`` / ``AT_UPPER_BOUND``, see :func:`set_gen_slack_status`):
    out of the Newton solve's slack, still counted by the bounded redistribution pre-pass (the
    batch algorithms' ``prebalance_active_power``) within its range, so a contingency that needs less
    generation moves it away from its limit, as OpenLoadFlow would.
    When no unit would be left in the slack, nothing is capped (OpenLoadFlow then keeps them all).
    A capped unit may hold the angle reference: the reference then moves to another participant,
    whose angle stays where the current voltages put it.

    Modifies the grid (work on a :func:`copy` to keep the original). Returns the records acted on
    (``value`` the active power the solve gave, ``limit`` where the unit now sits), empty when
    nothing had to be capped. Raises if no AC powerflow converged on this grid before, or if it no
    longer converges once capped.

)mydelimiter";

const std::string DocLSGrid::get_physical_violations = R"mydelimiter(
    The limits the last converged powerflow of this grid cannot physically meet: the same checks the
    batch algorithms run with ``compute_physical_violations`` (see
    :attr:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.compute_physical_violations`), on a
    single :func:`ac_pf` (``ac=True``, the default) or :func:`dc_pf` (``ac=False``):

    - a voltage controller (generator, static var compensator, hvdc converter...) whose reactive
      output, what it took to hold its bus at its set-point, is beyond its capability
      (``LOW_Q`` / ``HIGH_Q``; AC only, a DC powerflow has no reactive power);
    - a PQ generator flagged with :func:`set_gen_can_be_pv` (one an outer loop pinned at a
      reactive limit), pinned at its ``min_q`` (resp. ``max_q``) -- the nearer of the two: a
      bake may freeze it a hair inside the limit --, whose
      regulated bus is below (resp. above) its target voltage by more than ``tol_vm_pu``: it
      absorbs (resp. produces) too much for that target and OpenLoadFlow's ``ReactiveLimits``
      loop would switch it back to PV (``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q`` on
      the ``GENERATOR``, ``value`` the regulated voltage and ``limit`` the target, in kV; AC
      only). Only a generator with a reactive range of at least 1 MVAr is a candidate. The same
      for a fixed-Q SVC flagged with :func:`set_svc_can_be_pv` (one an outer loop froze at the
      edge of its susceptance range, the side being the nearer end of that range at its target
      voltage), reported on the ``SVC``;
    - a non-regulating SVC flagged with :func:`set_svc_standby` (one an outer loop left idle
      under its standby automaton) whose regulated bus is below its automaton's low threshold
      (resp. above its high one) by more than ``tol_vm_pu``: OpenLoadFlow's
      ``MonitoringVoltageOuterLoop`` would switch it to voltage control
      (``LOW_VOLTAGE_SVC_STANDBY`` / ``HIGH_VOLTAGE_SVC_STANDBY`` on the ``SVC``, ``value`` the
      regulated voltage and ``limit`` the threshold, in kV; AC only);
    - a generator regulating a remote bus whose own bus leaves the realistic range of the
      ``ReactiveLimits`` loop (``min_realistic_voltage`` / ``max_realistic_voltage``, the
      driver's unless the loop sets its own, with its margin) by more than ``tol_vm_pu``
      (this check and the reactive capability above are that loop's test: the grid's, or one
      with its default parameters when the grid runs none):
      OpenLoadFlow's robust remote voltage control would switch it to PQ
      (``LOW_VOLTAGE_REMOTE_CONTROL`` /
      ``HIGH_VOLTAGE_REMOTE_CONTROL`` on the ``GENERATOR``, ``value`` its own bus voltage and
      ``limit`` the bound, in kV; AC only);
    - an hvdc line in angle-droop mode pushed past its maximum power (``HIGH_P``);
    - an angle-droop hvdc line flagged with :func:`set_hvdc_ac_emulation_frozen` (one an outer
      loop froze at its active power limit) whose droop would now ask for less than that limit
      by more than ``tol_mva``: OpenLoadFlow's ``AcHvdcAcEmulationLimits`` loop would leave it in
      AC emulation (``HVDC_AC_EMULATION_RELEASE`` on the ``HVDC``, ``side`` the direction it is
      frozen in, ``value`` the flow its droop asks for in that direction and ``limit`` the
      limit, in MW; AC and DC);
    - a generator or storage unit of the distributed slack whose share of the imbalance lands it
      past its ``[min_p, max_p]`` (:func:`set_gen_p_limits` / :func:`set_storage_p_limits`;
      ``LOW_P`` / ``HIGH_P``);
    - a powerflow flagged ``ErrorType.ActivePowerUnbalanced``: one ``ACTIVE_POWER_UNBALANCED``
      entry on the ``GRID``, first, ``value`` :func:`get_active_power_mismatch` and ``limit``
      :func:`get_max_active_power_mismatch_mw` (AC and DC).

    Nothing is enforced: the solution is what it is, this only reports it. ``tol_mva`` is the
    absolute slack (MW / MVAr) on every power comparison, ``tol_vm_pu`` the one (pu) on the
    voltage comparisons of the PQ -> PV, the standby SVC and the remote voltage control checks. Returns a list of ``LimitViolation``
    (``element_type``, ``element_id``, ``violation_type``, ``value``, ``limit``, ``name``), empty
    when every limit holds.

    Raises if no powerflow of that kind has run, if the last one did not converge, or (AC) if the
    active algorithm does not publish its per-bus mismatch (a plugin solver that has not opted in:
    every built-in AC algorithm does).

)mydelimiter";

const std::string DocLSGrid::get_violations = R"mydelimiter(
    The OPERATIONAL limits the last powerflow of this grid violates: the same checks the batch
    algorithms run with ``compute_limit_violations`` (see
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.get_violations`), on a single
    :func:`ac_pf` (``ac=True``, the default) or :func:`dc_pf` (``ac=False``):

    - every bus whose voltage magnitude is outside its ``[vmin, vmax]``
      (:func:`set_bus_voltage_limits`; ``LOW_VOLTAGE`` / ``HIGH_VOLTAGE``, value and limit in kV);
    - every line / transformer side whose current is above its thermal limit
      (:func:`set_line_current_limit_side1` and the like; ``CURRENT``, ``side`` 1 or 2, value and
      limit in kA, as the limits).

    ``threshold``, in ``]0, 1]``, tightens both checks (``1.``: report beyond the configured
    limit), like the batch algorithms' ``violation_threshold``. ``rel_tol`` (default ``1e-9``),
    like their ``violation_rel_tol``, is the relative margin a value must clear on top of it
    (``v > vmax * (1 + rel_tol)``, ``v < vmin * (1 - rel_tol)``, ``amps > limit * (1 +
    rel_tol)``), so a value on its limit up to rounding -- a bus held at its ``vmax`` -- is not
    a violation (``0.``: strictly beyond). A bus or a branch side without a
    limit is never reported. Returns a list of ``LimitViolation``; if the last powerflow did not
    converge, the list holds the batch algorithms' own sentinel: one ``GRID`` entry saying why
    (``DIVERGENCE``, ``UNREALISTIC_STATE``, ``OUTER_LOOP_FAILED`` or ``SOLVER_FAILED``), followed
    for ``UNREALISTIC_STATE`` by one ``BUS`` entry per bus outside the realistic band. A
    powerflow flagged ``ErrorType.ActivePowerUnbalanced`` converged: its solution is checked as
    any other, after one ``ACTIVE_POWER_UNBALANCED`` entry on the ``GRID`` (``value`` its
    :func:`get_active_power_mismatch`, ``limit`` the threshold). Raises if no powerflow of
    that kind has run. See :func:`get_physical_violations` for the limits the solution cannot
    physically meet.

)mydelimiter";

const std::string DocLSGrid::prebalance_active_power = R"mydelimiter(
    Share ``mismatch_mw`` (positive: the units must inject more) on every unit that can join the
    slack (:attr:`~lightsim2grid.elements.GenInfo.can_join_slack`) with a positive weight --
    generators, storage units, loads and static generators -- as OpenLoadFlow's
    ``DistributedSlack`` outer loop does (``GenerationActivePowerDistributionStep``):
    proportionally to their slack weight, each unit's injection clamped to its ``[min_p, max_p]``
    (:func:`set_gen_p_limits` / :func:`set_storage_p_limits` / :func:`set_sgen_limits`, unbounded
    when unset; a load has none), a clamped unit leaving the pool and what it could not take being
    shared again on the others, until everything is placed. The batch algorithms' option
    ``prebalance_active_power`` and the ``DistributedSlack`` outer loop share the same way.

    As OpenLoadFlow, a unit never changes the sign of its injection: whatever its limits, a unit
    injecting (``target_p > 0`` in generator convention, a discharging storage unit included)
    stops at 0 MW when the mismatch is negative, a unit drawing (a charging storage unit, a
    pumping machine, a load) stops at 0 MW when it is positive. A unit exactly at 0 MW takes no
    share of a negative mismatch. A load thus sheds its consumption down to 0 MW and no further.

    The units held at a bound take part too, within their limits: a held unit only moves away
    from the bound it is held at.

    The new set-points are written in the grid, and the units that reached a bound are held there
    (their ``slack_status`` reads ``AT_UPPER_BOUND`` for a positive mismatch, ``AT_LOWER_BOUND``
    for a negative one, in generator convention whatever the unit: a load shed to 0 MW is held at
    its upper bound; see :func:`set_gen_slack_status`), so that the next powerflow only shares
    what is left (the change in the losses) on the units that can still move. If every unit
    sharing in the powerflow reaches a bound, none is held, and the report says how much could
    not be placed.

    A held unit is released when its set-point is moved strictly inside its active range and off
    0 MW, a bound this redistribution never makes a unit cross (:func:`change_p_gen`,
    :func:`change_p_storage`, :func:`change_p_load`, :func:`change_p_sgen`), or when it is
    reconnected there. A held unit does not move the angle reference (:func:`get_angle_ref_bus`),
    which needs no unit on its bus.

    Returns a :class:`SlackRedistributionReport` (``mismatch_mw``, ``nb_participants``,
    ``nb_saturated``, ``nb_rounds``, ``not_distributed_mw``, ``all_saturated``).

)mydelimiter";

const std::string DocLSGrid::get_ignore_status_global = R"mydelimiter(
    Current value of the ``ignore_status_global`` flag, see :func:`set_ignore_status_global`.

)mydelimiter";

const std::string DocLSGrid::get_synch_status_both_side = R"mydelimiter(
    Current value of the ``synch_status_both_side`` flag, see :func:`set_synch_status_both_side`.

)mydelimiter";

const std::string DocLSGrid::set_line_names = R"mydelimiter(
    Set the powerlines' names, one per powerline (raises if the length does not match the number
    of powerlines).

    .. seealso::
        :func:`get_line_names` to read them back.

)mydelimiter";

const std::string DocLSGrid::set_dcline_names = R"mydelimiter(
    Set the HVDC lines' names, one per HVDC line (raises if the length does not match the number
    of HVDC lines).

)mydelimiter";

const std::string DocLSGrid::set_dcline_station_names = R"mydelimiter(
    Set the names of the converter stations of the HVDC lines: those of side 1 then those of side 2,
    one per HVDC line each (raises if a length does not match the number of HVDC lines). They are
    read back with ``station1.name`` and ``station2.name`` of each element of :func:`get_dclines`.

)mydelimiter";

const std::string DocLSGrid::set_trafo_names = R"mydelimiter(
    Set the transformers' names, one per transformer (raises if the length does not match the
    number of transformers).

    .. seealso::
        :func:`get_trafo_names` to read them back.

)mydelimiter";

const std::string DocLSGrid::set_gen_names = R"mydelimiter(
    Set the generators' names, one per generator (raises if the length does not match the number
    of generators).

)mydelimiter";

const std::string DocLSGrid::set_load_names = R"mydelimiter(
    Set the loads' names, one per load (raises if the length does not match the number of loads).

)mydelimiter";

const std::string DocLSGrid::set_storage_names = R"mydelimiter(
    Set the storage units' names, one per storage unit (raises if the length does not match the
    number of storage units).

)mydelimiter";

const std::string DocLSGrid::set_sgen_names = R"mydelimiter(
    Set the static generators' names, one per static generator (raises if the length does not
    match the number of static generators).

)mydelimiter";

const std::string DocLSGrid::set_shunt_names = R"mydelimiter(
    Set the shunts' names, one per shunt (raises if the length does not match the number of
    shunts).

)mydelimiter";

const std::string DocLSGrid::set_svc_names = R"mydelimiter(
    Set the Static Var Compensators' names, one per SVC (raises if the length does not match the
    number of SVCs).

)mydelimiter";

const std::string DocLSGrid::change_ratio_trafo = R"mydelimiter(
    Change the tap ratio of a given transformer (see
    :attr:`lightsim2grid.elements.TrafoInfo.ratio`).

    .. seealso::
        :func:`change_shift_trafo` / :func:`change_shift_trafo_deg` to change its phase-shift
        angle instead.

)mydelimiter";

const std::string DocLSGrid::update_powerlines_parameters = R"mydelimiter(
    Replace the physical parameters of ALL the powerlines (in pu), without touching the topology
    (buses, connection status, ordering).

    The arguments have the same meaning as in :func:`init_powerlines_full`. The model coefficients are recomputed
    and the next powerflow rebuilds Ybus (the cached solver state is kept, the sparsity pattern is unchanged).

    Parameters
    ----------
    r: ``np.ndarray``, float
        Series resistance (pu), one per powerline
    x: ``np.ndarray``, float
        Series reactance (pu), one per powerline
    h_or: ``np.ndarray``, complex
        Shunt admittance on the origin side (pu)
    h_ex: ``np.ndarray``, complex
        Shunt admittance on the extremity side (pu)

)mydelimiter";

const std::string DocLSGrid::update_trafos_parameters = R"mydelimiter(
    Replace the physical parameters of ALL the transformers (in pu), without touching the topology
    (buses, connection status, ordering), the tap ratio nor the phase shift.

    The arguments have the same meaning as in :func:`init_trafo` (``b`` is split in two halves,
    one per side).

    Parameters
    ----------
    r: ``np.ndarray``, float
        Series resistance (pu), one per transformer
    x: ``np.ndarray``, float
        Series reactance (pu), one per transformer
    b: ``np.ndarray``, complex
        Total charging admittance (pu)

)mydelimiter";

const std::string DocLSGrid::update_trafos_parameters_full = R"mydelimiter(
    Same as :func:`update_trafos_parameters`, with the shunt admittance of each side given on its
    own instead of a total split in two halves (a T model whose leakage impedance is not shared
    equally between the windings gives a different one on each side).

    Parameters
    ----------
    r: ``np.ndarray``, float
        Series resistance (pu), one per transformer
    x: ``np.ndarray``, float
        Series reactance (pu), one per transformer
    h_1: ``np.ndarray``, complex
        Shunt admittance on side 1, the high voltage side (pu)
    h_2: ``np.ndarray``, complex
        Shunt admittance on side 2, the low voltage side (pu)

)mydelimiter";

const std::string DocLSGrid::get_lines = R"mydelimiter(
    This function allows to retrieve the powerlines (as a 
    :class:`lightsim2grid.elements.LineContainer` object,
    see :ref:`elements-modeled` for more information)

    Examples
    ---------

    .. code-block:: python
        
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # usage example: print some information about the powerlines
        print([el.x_pu for el in lightsim_grid_model.get_lines()]) # to print the "x" for each powerlines

)mydelimiter";
const std::string DocLSGrid::get_trafos = R"mydelimiter(
    This function allows to retrieve the transformers (as a 
    :class:`lightsim2grid.elements.LineContainer` object,
    see :ref:`elements-modeled` for more information)

    Examples
    ---------

    .. code-block:: python
        
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # usage example: print some information about the trafos
        print([el.x_pu for el in lightsim_grid_model.get_trafos()]) # to print the "x" for each transformer

)mydelimiter";
const std::string DocLSGrid::get_generators = R"mydelimiter(
    This function allows to retrieve the (standard) generators (as a 
    :class:`lightsim2grid.elements.GeneratorContainer` object,
    see :ref:`elements-modeled` for more information)

    Examples
    ---------

    .. code-block:: python
        
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # usage example: print some information about the generators
        print([el.target_p_mw for el in lightsim_grid_model.get_generators()]) # to print the active production setpoint for each generators

)mydelimiter";
const std::string DocLSGrid::get_static_generators = R"mydelimiter(
    This function allows to retrieve the (more exotic) static generators (as a 
    :class:`lightsim2grid.elements.SGenContainer` object,
    see :ref:`elements-modeled` for more information)

    Examples
    ---------

    .. code-block:: python
        
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # usage example: print some information about the static generators
        print([el.target_p_mw for el in lightsim_grid_model.get_static_generators()]) # to print the active production setpoint for each static generator

)mydelimiter";
const std::string DocLSGrid::get_shunts = R"mydelimiter(
    This function allows to retrieve the shunts (as a 
    :class:`lightsim2grid.elements.ShuntContainer` object,
    see :ref:`elements-modeled` for more information)

    Examples
    ---------

    .. code-block:: python
        
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # usage example: print some information about the shunts
        print([el.target_q_mvar for el in lightsim_grid_model.get_shunts()]) # to print the reactive consumption for each shunts

)mydelimiter";
const std::string DocLSGrid::get_storages = R"mydelimiter(
    This function allows to retrieve the storage units (as a 
    :class:`lightsim2grid.elements.LoadContainer` object,
    see :ref:`elements-modeled` for more information)

    .. note::
        We want to emphize that, as far as lightsim2grid is concerned, the storage units are modeled as loads. This is why
        this function will return a :class:`lightsim2grid.elements.LoadContainer`.

    Examples
    ---------

    .. code-block:: python
        
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # print the target consumption of each storage units
        print([el.target_p_mw for el in lightsim_grid_model.get_storages()]) # to print the active consumption for each storage unit

)mydelimiter";
const std::string DocLSGrid::get_loads = R"mydelimiter(
    This function allows to retrieve the loads (as a :class:`lightsim2grid.elements.LoadContainer` object,
    see :ref:`elements-modeled` for more information)

    Examples
    ---------

    .. code-block:: python
        
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # print the target consumption of each loads
        print([el.target_p_mw for el in lightsim_grid_model.get_loads()]) # to print the active consumption for each load

)mydelimiter";

const std::string DocLSGrid::get_dclines = R"mydelimiter(
    This function allows to retrieve the dc powerlines (as a 
    :class:`lightsim2grid.elements.DCLineContainer` object,
    see :ref:`elements-modeled` for more information)

    Examples
    ---------

    .. code-block:: python
        
        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # usage example: print some information about the powerlines
        print([el.x_pu for el in lightsim_grid_model.get_dclines()]) # to print the "x" for each powerlines

)mydelimiter";

const std::string DocLSGrid::get_substations = R"mydelimiter(
    This function allows to retrieve the substations (as a
    :class:`lightsim2grid.elements.SubstationContainer` object, see :ref:`elements-modeled` for
    more information). Also available as ``get_voltage_levels`` (its powsybl / IIDM name).

    Examples
    ---------

    .. code-block:: python

        # init the grid model
        from lightsim2grid.network import init_from_pandapower
        pp_net = ...  # any pandapower grid
        lightsim_grid_model = init_from_pandapower(pp_net)  # some warnings might be issued as well as some warnings

        # usage example: print some information about the substations
        print([el.vn_kv for el in lightsim_grid_model.get_substations()]) # to print the nominal voltage of each substation

)mydelimiter";

const std::string DocLSGrid::_internal_do_not_use = R"mydelimiter(
    Low-level / internal primitive, not part of the stable public API: called directly by
    lightsim2grid's own machinery (eg :class:`~lightsim2grid.lightSimBackend.LightSimBackend`, the
    grid loaders, or another part of the C++ core) rather than meant for everyday use.

    .. warning::
        Argument validation here is deliberately minimal or absent, and its exact behavior /
        signature may change between releases without notice. Prefer the higher-level methods
        documented elsewhere on this class (or grid2op's own API) unless you specifically need
        this one and understand what it does internally.

)mydelimiter";

const std::string DocLSGrid::J_description = R"mydelimiter(
    J is NOT a fixed-shape 2x2 block anymore: it is assembled by composing a common "Base" block
    with independent extensions, and which extensions are active depends on the solver
    (:class:`lightsim2grid.algorithm.NRSing_SparseLU` and friends use only ``Base`` + ``VoltageControl``
    + ``Hvdc``; :class:`lightsim2grid.algorithm.NR_SparseLU` and friends additionally use
    ``MultiSlack``). Each part below claims its own rows (equations) / columns (unknowns); nothing
    below is claimed twice.

    **Base** (always present) is the usual decoupled-looking core::

        | J11 | J12 | = dimensions: | (pvpq, pvpq) | (pvpq, pq) |
        | --------- |               | ------------------------ |
        | J21 | J22 |               |  (pq, pvpq)  |  (pq, pq)  |

    with:

    - `J11` = dS_dVa[array([pvpq]).T, pvpq].real (= real part of dS / dVa for all pv and pq buses)
    - `J12` = dS_dVm[array([pvpq]).T, pq].real
    - `J21` = dS_dVa[array([pq]).T, pvpq].imag
    - `J22` = dS_dVm[array([pq]).T, pq].imag (= imaginary part of dS / dVm for all pq buses)

    .. note::
        A slack bus is PV or PQ by the same rule as any other bus: PV when a unit on it pins its
        magnitude (a voltage-regulating generator, storage unit or hvdc converter station), PQ
        otherwise (a non-regulating distributed-slack participant, or a slack bus regulated only
        remotely / by an SVC -- see the ``VoltageControl`` extension below). A PQ slack bus gets a
        vm unknown and a Q equation from ``Base``, exactly like an ordinary pq bus.

    With ``MultiSlack``, ``Base`` also gives every slack bus other than the reference a theta
    unknown and a P equation, as to any pv / pq bus, and keeps the reference's P equation: only the
    reference's angle is fixed. Without it (``NRSing_*``), every slack bus has a fixed angle and no
    P equation.

    **MultiSlack** (distributed-slack solvers only, ie ``NR_*``, not ``NRSing_*``): it adds exactly
    ONE column, shared by the whole system, for the "slack_absorbed" unknown (the distributed
    slack's total absorbed mismatch), with one entry in the P row of each bus taking a share. It
    adds no row and no bus unknown of its own.

    **VoltageControl** (always present; covers both a generator remotely regulating another bus'
    voltage and an SVC in voltage-control mode): controllers sharing the same regulated bus are
    grouped; each group of N controllers adds N reactive-power (Q) unknown columns (one per
    controller -- a plain, non-regulating "PQ" generator gets none), 1 voltage-setpoint row, and
    N-1 reactive-power-sharing rows.

    **Hvdc** (always present, angle-droop / "AC emulation" hvdc lines only): claims no row or column
    of its own; it only adds extra dP/dtheta terms into the P-mismatch rows / theta columns that
    ``Base`` already registered for the two buses of each droop-controlled hvdc line.

    .. note::
        the notation `pvpq` above means "the concatenation of the pv vector and the pq vector".
        Slack buses are NOT part of those vectors: ``Base`` registers them as described above,
        independently of them.

    .. note::
        All notation here are notation for the solver. You should use `gridmodel.get_pq_solver()` and
        `gridmodel.get_pv_solver()` to retrieve their  value.

)mydelimiter";

const std::string DocLSGrid::get_J_python = R"mydelimiter(
    The jacobian matrix is an internal object to the solver and should only be used
    when on knows how exactly it is filled.
)mydelimiter";

const std::string DocLSGrid::get_Va = R"mydelimiter(
    Returns the voltage angles for each buses as a numpy vector of real number.
    This vector have the size of the total number buses on the system, including the 
    disconnected bus. It adopts the "gridmodel" labelling.

    .. versionchanged:: 0.9.0
        They are labelled with the `grimodel` labelling. To retrieve the
        previous behaviour (solver labelling) you can use the current
        :func:`lightsim2grid.network.LSGrid.get_Va_solver` (before version 0.9.0)

    .. danger:: 
        Some breaking change have been introduced in lighsim2grid 0.9.0.
        You can :func:`lightsim2grid.network.LSGrid.get_Va_solver` to get the
        previous (before 0.9.0) behaviour.

    .. note::
        You can use the :attr:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` 
        (or :attr:`lightsim2grid.network.LSGrid.id_dc_solver_to_me`) to know at which bus
        (on the grid) they corresponds.

)mydelimiter";

const std::string DocLSGrid::get_Vm = R"mydelimiter(
    Returns the voltage magnitude for each buses as a numpy vector of real number. 
    This vector have the size of the total number buses on the system, including the 
    disconnected bus. It adopts the "gridmodel" labelling.

    .. versionchanged:: 0.9.0
        They are labelled with the `grimodel` labelling. To retrieve the
        previous behaviour (solver labelling) you can use the current
        :func:`lightsim2grid.network.LSGrid.get_Vm_solver` (before version 0.9.0)

    .. danger:: 
        Some breaking change have been introduced in lighsim2grid 0.9.0.
        You can :func:`lightsim2grid.network.LSGrid.get_Vm_solver` to get the previous 
        (before 0.9.0) behaviour.

    .. note::
        You can use the :attr:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` 
        (or :attr:`lightsim2grid.network.LSGrid.id_dc_solver_to_me`) to know at which bus
        (on the grid) they corresponds.
)mydelimiter";

const std::string DocLSGrid::get_V = R"mydelimiter(
    Returns the complex voltage for each buses as a numpy vector of complex number. 
    This vector have the size of the total number buses on the system, including the 
    disconnected bus. It adopts the "gridmodel" labelling.

    .. versionchanged:: 0.9.0
        They are labelled with the `grimodel` labelling. To retrieve the
        previous behaviour (solver labelling) you can use the current
        :func:`lightsim2grid.network.LSGrid.get_V_solver` (before version 0.9.0)

    .. danger:: 
        Some breaking change have been introduced in lighsim2grid 0.9.0.
        You can :func:`lightsim2grid.network.LSGrid.get_V_solver` to get the previous 
        (before 0.9.0) behaviour.

    .. note::
        You can use the :attr:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` (or :attr:`lightsim2grid.network.LSGrid.id_dc_solver_to_me`) to know at which bus
        (on the grid) they corresponds.
)mydelimiter";

const std::string DocLSGrid::get_J_python_solver = R"mydelimiter(
    Returns the Jacobian matrix used for solving the powerflow as a scipy sparse CSC matrix matrix of real number.

    The "jacobian" matrix is only available for some powerflow algorithms
    (the one based on the Newton Raphson algorithm) and we provide it only for the last computed iteration.

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous (before
        version 0.9.0) behaviour of this function, which used to be called ``get_J``.

    .. versionadded:: 0.9.0
        This function is the renamed ``get_J`` of earlier lightsim2grid versions. Unlike
        :func:`lightsim2grid.network.LSGrid.get_Va`/:func:`lightsim2grid.network.LSGrid.get_Vm`,
        no gridmodel-labelled ``get_J`` was added: the Jacobian is only ever exposed with the
        solver labelling, through this function.

    .. note::
        Some powerflows (*eg* DC or Gauss Seidel) do not rely on jacobian matrix, in this case, 
        calling this function will return an exception. 

)mydelimiter" + DocLSGrid::J_description;

const std::string DocLSGrid::get_Va_solver = R"mydelimiter(
    Returns the voltage angles for each buses as a numpy vector of real number. 
    This vector have the size of the number of active buses on the system and
    adopts the "solver" labelling.

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous behaviour in 
        :func:`lightsim2grid.network.LSGrid.get_Va` (before version 0.9.0)

    .. versionadded:: 0.9.0
        This function replace the :func:`lightsim2grid.network.LSGrid.get_Va` of earlier
        lightsim2grid version. The new version of :func:`lightsim2grid.network.LSGrid.get_Va`
        now returns the id labelled with the gridmodel convention (for consistency).

    .. note::
        You can use the :attr:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` 
        (or :attr:`lightsim2grid.network.LSGrid.id_dc_solver_to_me`) to know at which bus
        (on the grid) they corresponds.

)mydelimiter";

const std::string DocLSGrid::get_Vm_solver = R"mydelimiter(
    Returns the voltage magnitude for each buses as a numpy vector of real number. 
    This vector have the size of the number of active buses on the system and
    adopts the "solver" labelling.

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous behaviour in 
        :func:`lightsim2grid.network.LSGrid.get_Vm` (before version 0.9.0)

    .. versionadded:: 0.9.0
        This function replace the :func:`lightsim2grid.network.LSGrid.get_Vm` of earlier
        lightsim2grid version. The new version of :func:`lightsim2grid.network.LSGrid.get_Vm`
        now returns the id labelled with the gridmodel convention (for consistency).

    .. note::
        You can use the :attr:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` (or :attr:`lightsim2grid.network.LSGrid.id_dc_solver_to_me`) to know at which bus
        (on the grid) they corresponds.

)mydelimiter";

const std::string DocLSGrid::get_V_solver = R"mydelimiter(
    Returns the complex voltage for each buses as a numpy vector of complex number. 
    This vector have the size of the number of active buses on the system and
    adopts the "solver" labelling.

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous behaviour in 
        :func:`lightsim2grid.network.LSGrid.get_V` (before version 0.9.0)

    .. versionadded:: 0.9.0
        This function replace the :func:`lightsim2grid.network.LSGrid.get_V` of earlier
        lightsim2grid version. The new version of :func:`lightsim2grid.network.LSGrid.get_V`
        now returns the id labelled with the gridmodel convention (for consistency).

    .. note::
        You can use the :attr:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` (or :attr:`lightsim2grid.network.LSGrid.id_dc_solver_to_me`) to know at which bus
        (on the grid) they corresponds.

)mydelimiter";


const std::string DocLSGrid::id_me_to_ac_solver = R"mydelimiter(
    In lightsim2grid, buses are labelled from `0` to `n-1` (if `n` denotes the total number of buses on the grid) [this is called "**grid model bus id**"]

    At any given point in time, some buses might be deactivated (for example because nothing is connected to them).

    On the other end, the solvers need a contiguous list of only active buses (otherwise they might run into divergence issue) [this will be called 
    "**solver bus id**" later on]

    This function allows, for all buses of the :class:`lightsim2grid.network.LSGrid` to know on which "solver bus" they are affected. It
    has the same size as the total number of buses on the grid. And for each of them it tells to which "solver bus" it is connected (unless there is a `-1`,
    meaning the associated bus is deactivated).

    Examples
    ---------

    .. code-block:: python

        # create a grid model
        import grid2op
        from lightsim2grid import LightSimBackend
        env_name = ...  # eg "l2rpn_case14_sandbox"
        env = grid2op.make(env_name, backend=LightSimbackend())
        grid_model = env.backend._grid

        id_me_to_ac_solver = grid.id_me_to_ac_solver()
        # is [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1]

        # put everything to bus 2 on substation O
        _ = env.step(env.action_space({"set_bus": {"substations_id": [(0, (2, 2, 2))]}}))

        id_me_to_ac_solver2 = grid.id_me_to_ac_solver()
        # is [-1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1]
    
    .. seealso:: :class:`lightsim2grid.network.LSGrid.id_me_to_dc_solver` for its counterpart when a dc powerflow is used
    
    .. seealso:: :class:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for the "reverse" operation (given a "solver bus" id, returns 
        the "gridmodel bus id")

    Notes
    -----

    For all steps, you have the propertie that, if `id_ac_solver_to_me = gridmodel.id_ac_solver_to_me()` and `id_me_to_ac_solver = gridmodel.id_me_to_ac_solver()`
    and by denoting `gridmodel_bus_id = np.arange(gridmodel.total_bus())` and `solver_bus_id = np.arange(gridmodel.nb_connected_bus())`:

    - `solver_bus_id` and `id_ac_solver_to_me` have the same shape
    - `gridmodel_bus_id` and `id_me_to_ac_solver` have the same shape
    - `solver_bus_id` is shorter (or of the same length) than `gridmodel_bus_id`
    - the connected bus (in the grid model) are given by `gridmodel_bus_id[id_ac_solver_to_me]`, and it gives their order

)mydelimiter";

const std::string DocLSGrid::id_ac_solver_to_me = R"mydelimiter(
    In lightsim2grid, buses are labelled from `0` to `n-1` (if `n` denotes the total number of buses on the grid) [this is called "**grid model bus id**"]

    At any given point in time, some buses might be deactivated (for example because nothing is connected to them).

    On the other end, the solvers need a contiguous list of only active buses (otherwise they might run into divergence issue) [this will be called 
    "**solver bus id**" later on]

    This function allows, for all buses exported in the solver, to retrieve which was the initial bus in the :class:`lightsim2grid.network.LSGrid`. It
    has the same size as the number of active buses on the grid.

    Examples
    ---------

    .. code-block:: python

        # create a grid model
        import grid2op
        from lightsim2grid import LightSimBackend
        env_name = ...  # eg "l2rpn_case14_sandbox"
        env = grid2op.make(env_name, backend=LightSimbackend())
        grid_model = env.backend._grid

        id_ac_solver_to_me = grid.id_ac_solver_to_me()
        # is [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]

        # put everything to bus 2 on substation O
        _ = env.step(env.action_space({"set_bus": {"substations_id": [(0, (2, 2, 2))]}}))

        id_ac_solver_to_me2 = grid.id_ac_solver_to_me()
        # is [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]
    
    .. seealso:: :class:`lightsim2grid.network.LSGrid.id_dc_solver_to_me` for its counterpart when a dc powerflow is used
    
    .. seealso:: :class:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` for the "reverse" operation (given a "solver bus" id, returns 
        the "gridmodel bus id")

    Notes
    -----

    For all steps, you have the propertie that, if `id_ac_solver_to_me = gridmodel.id_ac_solver_to_me()` and `id_me_to_ac_solver = gridmodel.id_me_to_ac_solver()`
    and by denoting `gridmodel_bus_id = np.arange(gridmodel.total_bus())` and `solver_bus_id = np.arange(gridmodel.nb_connected_bus())`:

    - `solver_bus_id` and `id_ac_solver_to_me` have the same shape
    - `gridmodel_bus_id` and `id_me_to_ac_solver` have the same shape
    - `solver_bus_id` is shorter (or of the same length) than `gridmodel_bus_id`
    - the connected bus (in the grid model) are given by `gridmodel_bus_id[id_ac_solver_to_me]`, and it gives their order

)mydelimiter";

const std::string DocLSGrid::id_me_to_dc_solver = R"mydelimiter(
    Same as :class:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` but only used for the DC approximation.
)mydelimiter";

const std::string DocLSGrid::id_dc_solver_to_me = R"mydelimiter(
    Same as :class:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` but only used for the DC approximation.
)mydelimiter";

const std::string DocLSGrid::total_bus = R"mydelimiter(
    Returns (>0 integer) the total number of buses in the powergrid (both connected and disconnected)
)mydelimiter";

const std::string DocLSGrid::nb_connected_bus = R"mydelimiter(
    Returns (>0 integer) the number of connected buses on the powergrid (ignores the disconnected bus).

    .. versionchanged:: 1.0.1
        A bus is connected if and only if at least one active element sits on it. The count is
        maintained as elements are connected, disconnected or moved, so this is a constant-time
        read rather than a walk over every bus.
)mydelimiter";

const std::string DocLSGrid::get_pv = R"mydelimiter(
    Returns the ids of the buses that are labelled as "PV" (ie the buses on which at least a generator is connected.).

    It returns a vector of integer. 

    .. danger::
        From lightsim2grid 0.9.0 they are labelled with the `gridmodel` labelling.

        This behaviour is now accessible with the
        :func:`lightsim2grid.network.LSGrid.get_pv` before version 0.9.0

    .. versionchanged:: 0.9.0
        The new version of this function returns the id labelled with the gridmodel convention (for consistency).

        Earlier version returned the labelling in the "solver" convention. To access the earlier function, please 
        use the :func:`lightsim2grid.network.LSGrid.get_pv` function.

    .. warning:: 
        The index are given in the "solver bus" convention. This means that it might not be the bus of the original grid model.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.
        
)mydelimiter";

const std::string DocLSGrid::get_pq = R"mydelimiter(
    Returns the ids of the buses that are labelled as "PQ".

    It returns a vector of integer.

    .. danger::
        From lightsim2grid 0.9.0 they are labelled with the `gridmodel` labelling.

        This behaviour is now accessible with the
        :func:`lightsim2grid.network.LSGrid.get_pq` before version 0.9.0

    .. versionchanged:: 0.9.0
        The new version of this function returns the id labelled with the gridmodel convention (for consistency).

        Earlier version returned the labelling in the "solver" convention. To access the earlier function, please 
        use the :func:`lightsim2grid.network.LSGrid.get_pq` function.

    .. warning:: 
        The index are given in the "solver bus" convention. This means that it will might be the bus of the original grid model.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

)mydelimiter";

const std::string DocLSGrid::get_slack_ids = R"mydelimiter(
    Returns the ids of the buses that are part of the distributed slack.

    It returns a vector of integer.

    .. danger::
        From lightsim2grid 0.9.0 they are labelled with the `gridmodel` labelling.

        This behaviour is now accessible with the
        :func:`lightsim2grid.network.LSGrid.get_slack_ids_solver` before version 0.9.0

    .. versionchanged:: 0.9.0
        The new version of this function returns the id labelled with the gridmodel convention (for consistency).

        Earlier version returned the labelling in the "solver" convention. To access the earlier function, please 
        use the :func:`lightsim2grid.network.LSGrid.get_slack_ids_solver` function.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

)mydelimiter";

const std::string DocLSGrid::get_slack_ids_dc = R"mydelimiter(
    Returns the ids of the buses that are part of the distributed slack. For DC, the active-power mismatch is spread across these buses proportionally to their `slack_weights` (see :func:`lightsim2grid.network.LSGrid.dc_pf`) -- distributed slack IS taken into account for the DC powerflow itself; it is only `get_ptdf` / `get_lodf` that still assume a single slack bus.

    It returns a vector of integer.

    .. danger::
        From lightsim2grid 0.9.0 they are labelled with the `gridmodel` labelling.

        This behaviour is now accessible with the
        :func:`lightsim2grid.network.LSGrid.get_slack_ids_dc_solver` before version 0.9.0

    .. versionchanged:: 0.9.0
        The new version of this function returns the id labelled with the gridmodel convention (for consistency).

        Earlier version returned the labelling in the "solver" convention. To access the earlier function, please 
        use the :func:`lightsim2grid.network.LSGrid.get_slack_ids_dc_solver` function.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

)mydelimiter";

const std::string DocLSGrid::get_slack_weights = R"mydelimiter(
    For each bus in the gridmodel solver, it outputs its participation to the distributed slack.

    It's 0 if the current bus does not participate to it, otherwise it is made of > 0. real numbers.

    This vector sums to 1 and has the same size as the number of active buses on the grid.

    .. danger::
        From lightsim2grid 0.9.0 they are labelled with the `gridmodel` labelling.

        This behaviour is now accessible with the
        :func:`lightsim2grid.network.LSGrid.get_slack_weights_solver` before version 0.9.0

    .. versionchanged:: 0.9.0
        The new version of this function returns the id labelled with the gridmodel convention (for consistency).

        Earlier version returned the labelling in the "solver" convention. To access the earlier function, please 
        use the :func:`lightsim2grid.network.LSGrid.get_slack_weights_solver` function.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

)mydelimiter";

const std::string DocLSGrid::get_pv_solver = R"mydelimiter(
    Returns the ids of the buses that are labelled as "PV" (ie the buses on which at least a generator is connected.).

    It returns a vector of integer. 

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous behaviour in 
        :func:`lightsim2grid.network.LSGrid.get_pv` before version 0.9.0

    .. versionadded:: 0.9.0
        This function replace the :func:`lightsim2grid.network.LSGrid.get_pv` of earlier
        lightsim2grid version. The new version of :func:`lightsim2grid.network.LSGrid.get_pv`
        now returns the id labelled with the gridmodel convention (for consistency).

    .. warning:: 
        The index are given in the "solver bus" convention. This means that it might not be the bus of the original grid model.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.
        

    .. versionadded:: 1.0.0
        The AC and the DC solver each keep their own copy of this. This accessor answers
        for the AC family as soon as an AC powerflow has run on this grid, and falls back
        to the DC one otherwise; the ``get_ac_*`` / ``get_dc_*`` variants name the family
        explicitly and never guess.
)mydelimiter";

const std::string DocLSGrid::get_pq_solver = R"mydelimiter(
    Returns the ids of the buses that are labelled as "PQ".

    It returns a vector of integer.

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous behaviour in 
        :func:`lightsim2grid.network.LSGrid.get_pq` before version 0.9.0

    .. versionadded:: 0.9.0
        This function replace the :func:`lightsim2grid.network.LSGrid.get_pq` of earlier
        lightsim2grid version. The new version of :func:`lightsim2grid.network.LSGrid.get_pq`
        now returns the id labelled with the gridmodel convention (for consistency).

    .. warning:: 
        The index are given in the "solver bus" convention. This means that it will might be the bus of the original grid model.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.


    .. versionadded:: 1.0.0
        The AC and the DC solver each keep their own copy of this. This accessor answers
        for the AC family as soon as an AC powerflow has run on this grid, and falls back
        to the DC one otherwise; the ``get_ac_*`` / ``get_dc_*`` variants name the family
        explicitly and never guess.
)mydelimiter";

const std::string DocLSGrid::get_slack_ids_solver = R"mydelimiter(
    Returns the ids of the buses that are part of the distributed slack.

    It returns a vector of integer.

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous behaviour in 
        :func:`lightsim2grid.network.LSGrid.get_slack_ids` before version 0.9.0

    .. versionadded:: 0.9.0
        This function replace the :func:`lightsim2grid.network.LSGrid.get_slack_ids` of earlier
        lightsim2grid version. The new version of :func:`lightsim2grid.network.LSGrid.get_slack_ids`
        now returns the id labelled with the gridmodel convention (for consistency).

    .. warning:: 
        The index are given in the "solver bus" convention. This means that it might not be the bus of the original grid model.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

)mydelimiter";

const std::string DocLSGrid::get_slack_ids_dc_solver = R"mydelimiter(
    Returns the ids of the buses that are part of the distributed slack. For DC, the active-power mismatch is spread across these buses proportionally to their `slack_weights` (see :func:`lightsim2grid.network.LSGrid.dc_pf`) -- distributed slack IS taken into account for the DC powerflow itself; it is only `get_ptdf` / `get_lodf` that still assume a single slack bus.

    It returns a vector of integer.

    .. versionadded:: 0.9.0
        Only what is now :func:`lightsim2grid.network.LSGrid.get_slack_ids_solver` (that used 
        to be called :func:`lightsim2grid.network.LSGrid.get_slack_ids`) was available. 

        There were no possibility to retrieve that for DC powerflow.

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous behaviour in 
        :func:`lightsim2grid.network.LSGrid.get_slack_ids` before version 0.9.0

    .. warning:: 
        The index are given in the "solver bus" convention. This means that it might not be the bus of the original grid model.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

)mydelimiter";

const std::string DocLSGrid::get_slack_weights_solver = R"mydelimiter(
    For each bus used by the solver, it outputs its participation to the distributed slack.

    It's 0 if the current bus does not participate to it, otherwise it is made of > 0. real numbers.

    This vector sums to 1 and has the same size as the number of active buses on the grid.

    .. danger::
        They are labelled with the `solver` labelling, which corresponds to the previous behaviour in 
        :func:`lightsim2grid.network.LSGrid.get_slack_weights` before version 0.9.0

    .. versionadded:: 0.9.0
        This function replace the :func:`lightsim2grid.network.LSGrid.get_slack_weights_solver` of earlier
        lightsim2grid version. The new version of :func:`lightsim2grid.network.LSGrid.get_slack_weights_solver`
        now returns the id labelled with the gridmodel convention (for consistency).

    .. warning:: 
        This vector represents "solver buses" and not "original grid model buses".

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.


    .. versionadded:: 1.0.0
        The AC and the DC solver each keep their own copy of this. This accessor answers
        for the AC family as soon as an AC powerflow has run on this grid, and falls back
        to the DC one otherwise; the ``get_ac_*`` / ``get_dc_*`` variants name the family
        explicitly and never guess.
)mydelimiter";

// ---------------------------------------------------------------------------
// per-family (AC / DC) variants of the solver-labelled accessors
// ---------------------------------------------------------------------------

const std::string DocLSGrid::get_ac_pv_solver = R"mydelimiter(
    Same as :func:`lightsim2grid.network.LSGrid.get_pv_solver`, but always for the **AC**
    solver family, whatever powerflow ran last. Empty until an AC powerflow (or
    :func:`lightsim2grid.network.LSGrid.check_solution`) has built the AC data.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::get_dc_pv_solver = R"mydelimiter(
    Same as :func:`lightsim2grid.network.LSGrid.get_pv_solver`, but always for the **DC**
    solver family. Empty until a DC powerflow has built the DC data. Note that the DC
    solver labels its buses independently of the AC one: these ids are only meaningful
    together with :func:`lightsim2grid.network.LSGrid.id_dc_solver_to_me`.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::get_ac_pq_solver = R"mydelimiter(
    Same as :func:`lightsim2grid.network.LSGrid.get_pq_solver`, but always for the **AC**
    solver family. See :func:`lightsim2grid.network.LSGrid.get_ac_pv_solver`.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::get_dc_pq_solver = R"mydelimiter(
    Same as :func:`lightsim2grid.network.LSGrid.get_pq_solver`, but always for the **DC**
    solver family. See :func:`lightsim2grid.network.LSGrid.get_dc_pv_solver`.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::get_ac_slack_weights_solver = R"mydelimiter(
    Same as :func:`lightsim2grid.network.LSGrid.get_slack_weights_solver`, but always for
    the **AC** solver family. See :func:`lightsim2grid.network.LSGrid.get_ac_pv_solver`.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::get_dc_slack_weights_solver = R"mydelimiter(
    Same as :func:`lightsim2grid.network.LSGrid.get_slack_weights_solver`, but always for
    the **DC** solver family. See :func:`lightsim2grid.network.LSGrid.get_dc_pv_solver`.

    .. versionadded:: 1.0.0

)mydelimiter";


const std::string DocLSGrid::get_Ybus_solver = R"mydelimiter(
    This function returns the (complex) `Ybus` matrix used to compute the AC powerflow.

    The resulting matrix is a CSC scipy sparse matrix of complex number, in per unit.

    It is a square matrix in the solver bus labelling: one row (and one column) per **connected**
    bus of the grid, the row of the grid bus ``k`` being ``id_me_to_ac_solver()[k]``.

    .. versionchanged:: 1.2.0
        A read only view of the matrix the grid holds, valid until a powerflow rebuilt it.

    .. versionchanged:: 1.3.0
        A copy of that matrix again, as before 1.2.0: a powerflow rebuilds it after a change of
        topology or of an admittance, or a reset of the solver, which no view of it survives.

    .. seealso::
        If you want to retrieve the Ybus adopting the "gridmodel" bus labelling, you can use 
        :func:`lightsim2grid.network.LSGrid.get_Ybus`

    .. versionadded:: 0.9.0
        It was named `get_Ybus` before this version, but the name has been changed to avoid confusing AND a new
        function (this one) has been made with the proper `gridmodel` labelling.

    .. warning:: 
        Each row / columns of this matrix represents a "solver bus" (and not a "grid model bus"). In other word, the first row / column of this
        matrix is not necessarily the first bus of the grid model.

    .. warning::
        This is given in the pair unit system !

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

    Notes
    -----

    Suppose that the grid model bus of id k is connected. Then the row / column `id_me_to_ac_solver[k]` (will be >= 0) and will represent this bus:
    `Ybus[id_me_to_ac_solver[k],:]` (rows of this bus), `Ybus[:, id_me_to_ac_solver[k]]` (column for this bus) 

    .. warning:: 
        The above only holds when the bus of id `k` is connected which is when `id_me_to_ac_solver[k] >= 0` !

)mydelimiter";

const std::string DocLSGrid::get_dcYbus_solver = R"mydelimiter(
    This function returns the (real) `Ybus` matrix used to compute the DC powerflow.

    The resulting matrix is a CSC scipy sparse matrix of real number, in per unit.

    It is a square matrix in the solver bus labelling: one row (and one column) per **connected**
    bus of the grid, the row of the grid bus ``k`` being ``id_me_to_dc_solver()[k]``.

    .. versionchanged:: 1.2.0
        A read only view of the matrix the grid holds, valid until a powerflow rebuilt it.

    .. versionchanged:: 1.3.0
        A copy of that matrix again, as before 1.2.0: a powerflow rebuilds it after a change of
        topology or of an admittance, or a reset of the solver, which no view of it survives.

    .. seealso::
        If you want to retrieve the Ybus adopting the "gridmodel" bus labelling, you can use 
        :func:`lightsim2grid.network.LSGrid.get_dcYbus`

    .. versionadded:: 0.9.0
        It was named `get_dcYbus` before this version, but the name has been changed to avoid confusing AND a new
        function (this one) has been made with the proper `gridmodel` labelling.

    .. warning:: 
        Each row / columns of this matrix represents a "solver bus" (and not a "grid model bus"). In other word, the first row / column of this
        matrix is not necessarily the first bus of the grid model.

    .. warning::
        This is given in the pair unit system !

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

    Notes
    -----

    Suppose that the grid model bus of id k is connected. Then the row / column `id_me_to_ac_solver[k]` (will be >= 0) and will represent this bus:
    `Ybus[id_me_to_ac_solver[k],:]` (rows of this bus), `Ybus[:, id_me_to_ac_solver[k]]` (column for this bus) 

    .. warning:: 
        The above only holds when the bus of id `k` is connected which is when `id_me_to_ac_solver[k] >= 0` !

)mydelimiter";


const std::string DocLSGrid::get_Sbus_solver = R"mydelimiter(
    This function returns the (complex) `Sbus` vector used by the AC solver. 
    It is the vector of active / reactive power injected at each active bus

    The resulting vector is a vector of complex number having the size of the number of connected buses on the grid.

    .. seealso::
        If you want to retrieve the Sbus with the "gridmodel" convention, you can use :func:`lightsim2grid.network.LSGrid.get_Sbus`

    .. versionadded:: 0.9.0
        It was named `get_Sbus` before this version, but the name has been changed to avoid confusing AND a new
        function (this one) has been made with the proper `gridmodel` labelling.

    .. warning:: 
        Each row / columns of this matrix represents a "solver bus" (and not a "grid model bus"). In other word, the first row / column of this
        matrix is not necessarily the first bus of the grid model.

    .. warning::
        This is given in the pair unit system and in load convention (so generation will be negative)

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.
    
    Notes
    -----

    Suppose that the grid model bus of id k is connected. Then the row / column `id_me_to_ac_solver[k]` (will be >= 0) and will represent this bus:
    `Sbus[id_me_to_ac_solver[k]]` is the total power injected at the grid model bus solver `k`.

    .. warning:: 
        The above only holds when the bus of id `k` is connected which is when `id_me_to_ac_solver[k] >= 0` !

)mydelimiter"; 


const std::string DocLSGrid::get_dcSbus_solver = R"mydelimiter(
    This function returns the (complex) `Sbus` vector used by the DC sovler. 
    It is the vector of active / reactive power injected at each active bus

    The resulting vector is a vector of complex number having the size of the number of **connected** buses on the grid.

    .. seealso::
        If you want to retrieve the Sbus with the "gridmodel" convention, you can use :func:`lightsim2grid.network.LSGrid.get_dcSbus`

    .. versionadded:: 0.9.0
        
    .. warning:: 
        Each row / columns of this matrix represents a "solver bus" (and not a "grid model bus"). In other word, the first row / column of this
        matrix is not necessarily the first bus of the grid model.

    .. warning::
        This is given in the pair unit system and in load convention (so generation will be negative)

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.
    
    Notes
    -----

    Suppose that the grid model bus of id k is connected. Then the row / column `id_me_to_ac_solver[k]` (will be >= 0) and will represent this bus:
    `Sbus[id_me_to_ac_solver[k]]` is the total power injected at the grid model bus solver `k`.

    .. warning:: 
        The above only holds when the bus of id `k` is connected which is when `id_me_to_ac_solver[k] >= 0` !

)mydelimiter"; 


const std::string DocLSGrid::get_Ybus = R"mydelimiter(
    This function returns the (complex) `Ybus` matrix (for the AC powerflow)
    with the gridmodel convention.

    The resulting matrix is a CSC scipy sparse matrix of complex number.

    It is a square matrix, as many rows (columns) as there are **total** buses on the grid.

    .. seealso::
        If you want to retrieve the Ybus adopting the "solver" bus labelling (old behaviour), you can use 
        :func:`lightsim2grid.network.LSGrid.get_Ybus_solver`

    .. danger:: 
        Major change in version 0.9.0 of lightsim2grid (see versionchanged below)

    .. versionchanged:: 0.9.0
        It has not the same definition as the "old" behaviour. In the old behaviour, the `get_Ybus` used the
        solver convention. To get the "old" behaviour, you need to use :func:`lightsim2grid.network.LSGrid.get_Ybus_solver`

    .. warning:: 
        Each row / columns of this matrix represents a "solver bus" (and not a "grid model bus"). In other word, the first row / column of this
        matrix is not necessarily the first bus of the grid model.

    .. warning::
        This is given in the pair unit system !

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

    Notes
    -----

    Suppose that the grid model bus of id k is connected. Then the row / column `id_me_to_ac_solver[k]` (will be >= 0) and will represent this bus:
    `Ybus[id_me_to_ac_solver[k],:]` (rows of this bus), `Ybus[:, id_me_to_ac_solver[k]]` (column for this bus) 

    .. warning:: 
        The above only holds when the bus of id `k` is connected which is when `id_me_to_ac_solver[k] >= 0` !

)mydelimiter";


const std::string DocLSGrid::get_dcYbus = R"mydelimiter(
    This function returns the (real) `Ybus` matrix (for the DC powerflow) with the gridmodel
    convention.

    The resulting matrix is a CSC scipy sparse matrix of real number, in per unit.

    It is a square matrix, as many rows (columns) as there are **total** buses on the grid.

    .. seealso::
        If you want to retrieve the Ybus adopting the "solver" bus labelling (old behaviour), you can use 
        :func:`lightsim2grid.network.LSGrid.get_dcYbus_solver`

    .. danger:: 
        Major change in version 0.9.0 of lightsim2grid (see versionchanged below)

    .. versionchanged:: 0.9.0
        It has not the same definition as the "old" behaviour. In the old behaviour, the `get_dcYbus` used the
        solver convention. To get the "old" behaviour, you need to use :func:`lightsim2grid.network.LSGrid.get_dcYbus_solver`

    .. warning::
        This is given in the pair unit system !

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.

    Notes
    -----

    Suppose that the grid model bus of id k is connected. Then the row / column `id_me_to_ac_solver[k]` (will be >= 0) and will represent this bus:
    `Ybus[id_me_to_ac_solver[k],:]` (rows of this bus), `Ybus[:, id_me_to_ac_solver[k]]` (column for this bus) 

    .. warning:: 
        The above only holds when the bus of id `k` is connected which is when `id_me_to_ac_solver[k] >= 0` !

)mydelimiter";


const std::string DocLSGrid::get_Sbus = R"mydelimiter(
    This function returns the (complex) `Sbus` vector of the gridmodel. It is build
    using the "Sbus" passed to the AC solver for which the buses have been properly relabelled
    in the gridmodel convention.

    The resulting vector is a vector of complex number having the size of the number of **total** buses on the grid.

    .. seealso::
        If you want to retrieve the Sbus with the "solver" convention, you can use 
        :func:`lightsim2grid.network.LSGrid.get_Sbus_solver`

    .. danger:: 
        Major change in version 0.9.0 of lightsim2grid (see versionchanged below)

    .. versionchanged:: 0.9.0
        It has not the same definition as the "old" behaviour. In the old behaviour, the `get_Sbus` used the
        solver convention. To get the "old" behaviour, you need to use :func:`lightsim2grid.network.LSGrid.get_Sbus_solver`

    .. warning::
        This is given in the pair unit system and in load convention (so generation will be negative)

    .. seealso:: :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.
    
    Notes
    -----

    Suppose that the grid model bus of id k is connected. Then the row / column `id_me_to_ac_solver[k]` (will be >= 0) and will represent this bus:
    `Sbus[id_me_to_ac_solver[k]]` is the total power injected at the grid model bus solver `k`.

    .. warning:: 
        The above only holds when the bus of id `k` is connected which is when `id_me_to_ac_solver[k] >= 0` !

)mydelimiter"; 


const std::string DocLSGrid::get_dcSbus = R"mydelimiter(
    This function returns the (complex) `Sbus` vector of the gridmodel for the DC solver (imaginary part should be 0.). 
    It is build using the "dcSbus" passed to the DC solver for which the buses have been properly relabelled
    in the gridmodel convention.

    The resulting vector is a vector of complex number having the size of the number of **total** buses on the grid.

    .. seealso::
        If you want to retrieve the Sbus with the "sovler" convention, you can use 
        :func:`lightsim2grid.network.LSGrid.get_dcSbus_solver`

    .. versionadded:: 0.9.0

    .. warning::
        This is given in the pair unit system and in load convention (so generation will be negative)

    .. seealso:: 
        :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for
        ways to link the "grid model" bus id to the "solver" bus id.
    
    Notes
    -----

    Suppose that the grid model bus of id k is connected. Then the row / column `id_me_to_ac_solver[k]` (will be >= 0) and will represent this bus:
    `Sbus[id_me_to_ac_solver[k]]` is the total power injected at the grid model bus solver `k`.

    .. warning:: 
        The above only holds when the bus of id `k` is connected which is when `id_me_to_ac_solver[k] >= 0` !

)mydelimiter"; 


const std::string DocLSGrid::check_solution = R"mydelimiter(
    This function allows to check that a given complex voltage vector satisfies the KCL or not, given the state of the sytem.

    .. note::
        It is expected that you provide a complex number even for the buses that are disconnected in the grid model. They will not be ignored
        so you can put anything you want. We keep the public interface this way to avoid headaches with the bus order between
        the grid model and the solver (you can refer to :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and 
        :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` if you still want to have a look)

    .. seealso:: :class:`lightsim2grid.physical_law_checker.PhysicalLawChecker` for an easier to use, more pythonic function !

    Parameters
    ------------
    V:
      It expects a complex voltage vector (having as many components as the total number of buses in the grid.) representing the
      vector you want to test.

    check_q_limits: ``bool``
      whether you want to take into account the reactive limit of generators when performing the check 

    Returns
    -------
    mismatch: 
        A complex vector having the size of the number of total buses on the grid, given, for each of them, the active / reactive power mismatch
        at each bus (ie the power you would need to take from the grid and have the input vector `V` checking the KCL given the current state of
        the grid)

)mydelimiter"; 

const std::string DocLSGrid::deactivate_result_computation = R"mydelimiter(
    Allows to deactivate the computation of the flows, reactive power absorbed by generators etc. to gain a bit of time when it is not needed.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.reactivate_result_computation`
)mydelimiter";     

const std::string DocLSGrid::reactivate_result_computation = R"mydelimiter(
    Allows to reactivate the computation of the flows, reactive power absorbed by generators etc. when they are needed again after having been
    deactivated.

    .. seealso:: :func:`lightsim2grid.network.LSGrid.deactivate_result_computation`
)mydelimiter";     


const std::string DocLSGrid::ac_pf = R"mydelimiter(
    Allows to perform an AC (alternating current) powerflow.

    .. note::
        It is expected that you provide a complex number even for the buses that are disconnected in the grid model. They will not be affected (if the powerflow converges)
        and you can put anything you want there. We keep the public interface this way to avoid headaches with the bus order between
        the grid model and the solver (you can refer to :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and 
        :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` if you still want to have a look)

    .. seealso:: :func:`lightsim2grid.network.LSGrid.dc_pf` if you want to perform DC powerflow (same interface, same results, same behaviour)

    .. warning::
        The input vector `V` is modified (and is equal to the resulting vector `V`)

    Parameters
    ------------
    V:
      It expects a complex voltage vector (having as many components as the total number of buses in the grid.) representing the
      initial guess of the resulting flows. This vector will be modified !

    max_iter: ``int``
        Maximum number of iterations allowed (this might be ignored) and should be a >= 0 integer.
        With ``0`` the algorithm builds its initial state and takes no step: the returned vector
        is empty (nothing converged), but the pre-iteration state -- the seeded voltages, the
        Jacobian's sparsity -- stays readable through :func:`lightsim2grid.network.LSGrid.get_V_solver`,
        :func:`lightsim2grid.network.LSGrid.get_J_solver` and the related getters, exactly as the
        last iterate of a diverged powerflow does.
    
    tol: ``float``
        Tolerance criteria to stop the computation, **in MVA** (not in per unit): the powerflow
        has converged when the infinity norm of the mismatch vector is below ``tol``, that is
        when no bus has an active or reactive mismatch larger than ``tol`` MW / MVAr.
        It is divided by :func:`get_sn_mva` before reaching the solver, which works in per unit.
        This should be a > 0 real number.

    Returns
    -------
    V:
        A complex vector given the complex voltage at each buses of the grid model. Will be empty when the powerflow diverged.

    Examples
    --------

    .. code-block:: python

        # create a grid model
        import grid2op
        from lightsim2grid import LightSimBackend
        env_name = ...  # eg "l2rpn_case14_sandbox"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # have an initial guess for the complex voltage at each bus
        Vinit = np.ones(grid_model.total_bus(), dtype=complex)
        
        # maximum number of iteration
        nb_iter = 10  # a good default

        # tolerance, in MVA
        tol = 1e-8

        V = grid_model.ac_pf(Vinit, nb_iter, tol)
        # if the powerflow has converged, V.shape > 0 otherwise V is empty (size 0)
        # the original V is modified in the process !

)mydelimiter";     

const std::string DocLSGrid::dc_pf = R"mydelimiter(
    This function has the same interface, inputs, outputs, behaviour, etc.
    as the :func:`lightsim2grid.network.LSGrid.ac_pf`.
)mydelimiter";       


const std::string DocLSGrid::get_V_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_V_solver`", "the voltages the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_Va_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_Va_solver`", "the voltages the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_Vm_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_Vm_solver`", "the voltages the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_Sbus_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_Sbus_solver`", "the injections the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_dcSbus_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_dcSbus_solver`", "the injections the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_Ybus_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_Ybus_solver`", "the AC admittance matrix the grid holds", grid_rebuilt_by);
const std::string DocLSGrid::get_dcYbus_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_dcYbus_solver`", "the DC admittance matrix the grid holds", grid_rebuilt_by);
const std::string DocLSGrid::get_pv_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_pv_solver`", "the pv buses the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_pq_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_pq_solver`", "the pq buses the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_ac_pv_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_ac_pv_solver`", "the pv buses the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_dc_pv_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_dc_pv_solver`", "the pv buses the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_ac_pq_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_ac_pq_solver`", "the pq buses the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_dc_pq_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_dc_pq_solver`", "the pq buses the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_slack_ids_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_slack_ids_solver`", "the slack buses the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_slack_ids_dc_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_slack_ids_dc_solver`", "the slack buses the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_slack_weights_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_slack_weights_solver`", "the slack weights the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_ac_slack_weights_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_ac_slack_weights_solver`", "the slack weights the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_dc_slack_weights_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_dc_slack_weights_solver`", "the slack weights the solver holds", grid_rebuilt_by);
const std::string DocLSGrid::get_J_solver_internal = internal_twin_doc(
    ":func:`lightsim2grid.network.LSGrid.get_J_solver`", "the Jacobian the AC algorithm holds", grid_rebuilt_by,
    jacobian_note);

const std::string DocLSGrid::get_ptdf = R"mydelimiter(
    This function returns the PTDF (Power Transfer Distribution Factor) which tells you
    how much the flows on each powerline / tranformer will vary if some given power
    is injected on each bus of the grid.

    It adopts the `gridmodel` bus labelling.

    It is a dense matrix, with (nb lines + nb tranformers) rows and (nb **total** bus) columns.

    .. note::
        You need to run a DC powerflow before calling this method (otherwise 
        an exception is raised.)

    It is an alternative to compute DC powerflows (provided that the topology of the 
    grid is not modified). You can do it with:

    .. code-block:: python

        import numpy as np
        # create a grid model
        import grid2op
        from lightsim2grid import LightSimBackend
        env_name = ...  # eg "l2rpn_case14_sandbox"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # have an initial guess for the complex voltage at each bus
        Vinit = np.ones(grid_model.total_bus(), dtype=complex)

        Vdc = grid_model.dc_pf(Vinit, 1, 1e-8)

        PTDF = grid_model.get_ptdf()

        new_Sbus = 1.7 * grid_model.get_dcSbus()

        new_flows = np.dot(PTDF, new_Sbus * grid_model.get_sn_mva())
        # the flows on the grid if every injection is multiplied by 1.7

    .. note::
        If a bus is disconnected, then the associated columns is full of 0.

    .. note::
        If the vector Sbus does not sum to 0. the "slack" used is the first slack of
        the slack vector. No distributed slack is used for DC at the moment.

        If you want distributed slack in this case, please open a feature request on 
        github.

    .. note::
        The 'power' "injected" at disconnected buses (buses with colums of PTDF full of 0.)
        is completely discarded (multiplied by 0.)

)mydelimiter";       

const std::string DocLSGrid::get_ptdf_solver = R"mydelimiter(
    This function returns the PTDF (Power Transfer Distribution Factor) which tells you
    how much the flows on each powerline / tranformer will vary if some given power
    is injected on each bus of the grid.

    It adopts the `solver` bus labelling.

    It is a dense matrix, with (nb lines + nb tranformers) rows and (nb **activated** bus) columns.

    Each rows represents a powerline (or a transformer) and each columns represent a bus.

    So the coefficient at row `i` and column `j` of this matrix represents the increase of
    flow (in MW) of powerline `i` if the power on bus `j` is increased of 1MW.

    .. note::
        First `len(gridmodel.get_lines())` rows represent the powerlines, the remaining
        `len(gridmodel.get_trafos())` represent transformers.

    .. note::
        You need to run a DC powerflow before calling this method (otherwise 
        an exception is raised.)

    It is an alternative to compute DC powerflows (provided that the topology of the 
    grid is not modified). You can do it with:

    .. code-block:: python

        import numpy as np
        # create a grid model
        import grid2op
        from lightsim2grid import LightSimBackend
        env_name = ...  # eg "l2rpn_case14_sandbox"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # have an initial guess for the complex voltage at each bus
        Vinit = np.ones(grid_model.total_bus(), dtype=complex)

        Vdc = grid_model.dc_pf(Vinit, 1, 1e-8)

        PTDF = grid_model.get_ptdf_solver()

        new_Sbus = 1.7 * grid_model.get_dcSbus_solver()

        new_flows = np.dot(PTDF, new_Sbus * grid_model.get_sn_mva())
        # the flows on the grid if every injection is multiplied by 1.7
        # spoiler: it will be multiplied by 1.7, but you get the idea, 
        # you can change Sbus in a different ways...

    .. note::
        If a bus is disconnected, then the associated columns is full of 0.

    .. note::
        If the vector Sbus does not sum to 0. the "slack" used is the first slack of
        the slack vector. No distributed slack is used for DC at the moment.

        If you want distributed slack in this case, please open a feature request on 
        github.

    .. note::
        With this convention, the disconnected bus are not modeled.

)mydelimiter";     

const std::string DocLSGrid::get_lodf = R"mydelimiter(
    This function returns the LODF (Line Outage Distribution Factor) which tells you
    how much the flows on each powerline / tranformer will vary if some given 
    powerline / transformer is disconnected.

    It is a dense matrix, with (nb lines + nb tranformers) rows and (nb lines + nb tranformers)
    columns.

    Each rows / columns represent a powerline / transformers. More concretely, the coefficient
    at row `i` and column `j` represents how much the flows on line / transformer `i` will vary
    if line / transformer `j` is disconnected. 

    .. note::
        First `len(gridmodel.get_lines())` rows / columns represent the powerlines, the remaining
        `len(gridmodel.get_trafos())` represent transformers.

    .. note::
        You need to run a DC powerflow before calling this method (otherwise 
        an exception is raised.)

        Internally, this method will compute the PTDF

    It is an alternative to compute DC powerflows when powerlines are disconnected.

    .. code-block:: python

        import numpy as np
        # create a grid model
        import grid2op
        from lightsim2grid import LightSimBackend
        env_name = ...  # eg "l2rpn_case14_sandbox"
        env = grid2op.make(env_name, backend=LightSimBackend())
        grid_model = env.backend._grid

        # have an initial guess for the complex voltage at each bus
        Vinit = np.ones(grid_model.total_bus(), dtype=complex)

        Vdc = grid_model.dc_pf(Vinit, 1, 1e-8)

        LODF_mat = 1. * grid_model.get_lodf()

        lor_p, *_ = grid_model.get_lineor_res()
        tor_p, *_ = grid_model.get_trafohv_res()
        init_powerflow = np.concatenate((lor_p, tor_p))

        # if you want to see the impact of a single line disconnected
        l_id = 0 # (or anything between 0 and n_line + n_trafo)
        por_lodf = init_powerflow + LODF_mat[:, l_id] * init_powerflow[l_id]

        # the effect when disconnecting all powerlines (one powerline disconnected each steps)
        mat_flow = np.tile(init_powerflow, LODF_mat.shape[0]).reshape(LODF_mat.shape)
        por_lodf = mat_flow + LODF_mat.T * mat_flow.T

)mydelimiter";     

const std::string DocLSGrid::get_Bf = R"mydelimiter(
    Returns the "Bus from" matrix, with the bus having the 
    `gridmodel` id (sparse matrix).

    More specifically, it is a matrix with `(nb line + nb trafo)` rows and
    (nb **total** bus) columns.

    For each powerline / transformer (row `i`), there is a `+1` for the 
    "origin side" bus and a `-1` for the "extremity side" bus if the 
    line / trafo is connected. If it is disconnected then the associated 
    row will be full of 0.

    .. note::
        First `len(gridmodel.get_lines())` rows represent the powerlines, the remaining
        `len(gridmodel.get_trafos())` represent transformers.

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.get_Bf_solver` which will give
        the same matrix but with buses with the "solver" labelling (thus having
        no columns of 0)

)mydelimiter";

const std::string DocLSGrid::get_Bf_solver = R"mydelimiter(
    Returns the "Bus from" matrix, with the bus having the 
    `solver` id (sparse matrix).

    More specifically, it is a matrix with `(nb line + nb trafo)` rows and
    (nb **connected** bus) columns.

    For each powerline / transformer (row `i`), there is a `+1` for the 
    "origin side" bus and a `-1` for the "extremity side" bus if the 
    line / trafo is connected. If it is disconnected then the associated 
    row will be full of 0.

    .. note::
        First `len(gridmodel.get_lines())` rows represent the powerlines, the remaining
        `len(gridmodel.get_trafos())` represent transformers.

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.get_Bf` which will give
        the same matrix but with the buses having the "gridmodel" labelling

)mydelimiter";

// ---------------------------------------------------------------------------
// grid-level scalars / bus infrastructure (no per-element python class to reference)
// ---------------------------------------------------------------------------

const std::string DocLSGrid::get_bus_vn_kv = R"mydelimiter(
    Nominal voltage (kV) of every bus, in "gridmodel" bus numbering -- one entry per bus (not per
    substation): every busbar of a given substation shares the same value, the one given to
    :func:`init_bus` for that substation.

    .. seealso::
        :attr:`~lightsim2grid.elements.SubstationInfo.vn_kv`, the same information read per
        substation through :func:`get_substations`.

)mydelimiter";

const std::string DocLSGrid::deactivate_bus = R"mydelimiter(
    .. deprecated:: 1.0.1
        Does nothing. Kept so existing code keeps importing; it will be removed in a later
        version.

    A bus is part of the powerflow if and only if at least one active element sits on it --
    that is the only statement of bus connectivity there is (see :func:`get_bus_status`), so
    there is no separate switch left for this to turn off.

    It was already all but inert before: whatever it set, the next powerflow rebuilt the bus
    status from the elements and threw it away, so a bus with elements on it came straight
    back and a bus without them was already out. Removing the effect therefore changes no
    powerflow result.

    To take a bus out of the powerflow, disconnect the **elements** on it
    (``deactivate_load``, ``deactivate_gen``, ``deactivate_powerline``, ...).

)mydelimiter";

const std::string DocLSGrid::reactivate_bus = R"mydelimiter(
    .. deprecated:: 1.0.1
        Does nothing, see :func:`deactivate_bus`. A bus comes back into the powerflow by
        having an active element on it.

)mydelimiter";

const std::string DocLSGrid::get_bus_status = R"mydelimiter(
    Whether each bus ("gridmodel" numbering) is currently connected -- part of at least one
    active element, so contributing an unknown to the powerflow.

    There is no dedicated python class for a single bus (unlike loads, generators, etc.): this
    raw per-bus vector, together with :func:`get_bus_vn_kv`, is the only way to inspect bus-level
    state directly.

    .. versionchanged:: 1.0.1
        This is derived, not stored: a bus is connected if and only if at least one active
        element sits on it, and the vector is built from the per-bus element counts each time
        you ask. It is therefore always in step with the elements, it is returned **by value**
        (it used to be a reference into an internal vector), and it can no longer be set: see
        :func:`deactivate_bus`.

)mydelimiter";

const std::string DocLSGrid::set_init_vm_pu = R"mydelimiter(
    Set the flat-start voltage magnitude (pu), used to initialize every bus's ``Vm`` before an AC
    powerflow when no better guess is available (see :func:`ac_pf`'s ``Vinit``), and directly as
    every bus's ``Vm`` for a DC powerflow (see :func:`dc_pf`). Must be finite and strictly
    positive: a degenerate value does not fail loudly, it silently produces a confidently wrong
    powerflow.

)mydelimiter";

const std::string DocLSGrid::get_init_vm_pu = R"mydelimiter(
    Get the value set by :func:`set_init_vm_pu`.

)mydelimiter";

const std::string DocLSGrid::set_keep_vinit_at_group_controlled_buses = R"mydelimiter(
    Choose how the starting voltage of a powerflow is seeded at the buses a voltage-control
    group regulates: a bus whose voltage is regulated from elsewhere (a generator behind a
    transformer, for example), by a static var compensator, or by several controllers at
    least one of which is remote.

    With ``False`` (the default), their magnitude is set to the set-point before the solve,
    like any regulated bus.

    With ``True``, they keep the magnitude of the voltage passed to :func:`ac_pf` (or of the
    flat start). Their magnitude is an unknown of the Newton-Raphson, brought to the set-point
    by the voltage-control equations, so the solution does not change -- only the path to it.
    Combined with the ``MaxVoltageChange`` step damping, this lets the move towards the
    set-point be damped with the rest of the step. When a small controller regulates a stiff
    bus whose neighbours start far from the set-point, setting that bus to its target up front
    can ask for a huge first step and slow the solve down considerably.

    :func:`dc_pf` honours the option too: with ``True`` the voltage it returns keeps the
    starting magnitude at those buses, so it can seed :func:`ac_pf` as is. The option must be
    set before :func:`dc_pf` is called, not only before :func:`ac_pf`.

    Buses whose magnitude is fixed (ordinary PV buses) are always set to their set-point.
    The option is copied with the grid, so the batch algorithms built from it inherit it, and
    kept by a pickle and by :func:`save_binary`.

    Parameters
    ----------
    keep: ``bool``
        ``True`` to keep the starting magnitude at those buses.

)mydelimiter";

const std::string DocLSGrid::set_outer_loop_driver_params = R"mydelimiter(
    Set the parameters of the outer-loop driver an ``NROuter_*`` algorithm runs this grid's
    outer loops with (see :class:`lightsim2grid.algorithm.OuterLoopDriverParams`). They are
    handed to the algorithm with the loops before each solve, by a single solve and by the
    batch algorithms alike. The ``ReactiveLimits`` loop's robust mode and realistic band are
    these too, unless the loop was given its own (one parameter each in OpenLoadFlow), and so
    is what :func:`get_physical_violations` reports against them.

    OpenLoadFlow's own defaults until set. :func:`lightsim2grid.network.init_from_pypowsybl`
    sets those of the OpenLoadFlow pypowsybl ships. Copied with the grid, and kept by a pickle
    and by :func:`save_binary`, as the list of outer loops is.

    Parameters
    ----------
    params: :class:`lightsim2grid.algorithm.OuterLoopDriverParams`
        The driver's parameters

)mydelimiter";

const std::string DocLSGrid::set_resume_outer_state = R"mydelimiter(
    Whether a solve of the AC algorithm, an ``NROuter_*`` one, starts its outer loops from
    where the last converged solve left them (buses frozen PQ, controllers held, standby SVCs
    switched on, hvdc regimes, taps, sections) rather than from the grid. Use it for a sequence
    of :func:`ac_pf` calls following each other, each from the previous solution (a time
    series). Off by default, as in OpenLoadFlow, where each run starts its loops from the
    network.

    It is a setting of the algorithm, not of the grid: the ``resume_outer_state`` property of a
    standalone ``NROuter_*`` algorithm, which the grid keeps as the last integer of
    :func:`get_ac_algo_config`. It is copied and pickled with the grid's algorithm
    configuration; :func:`change_algorithm` starts from the new algorithm's own (off), and
    keeps it when it selects the algorithm already in place.

    It does not carry the active targets a ``DistributedSlack`` loop moved: each solve shares
    the whole imbalance again. To continue from them, resume from the grid's own last solve
    (:func:`get_outer_resume_point` and :func:`set_outer_resume_point`).

    Parameters
    ----------
    resume: ``bool``
        Whether to resume

    Raises
    ------
    RuntimeError
        If the AC algorithm runs no outer loop (it is not an ``NROuter_*`` one).

)mydelimiter";

const std::string DocLSGrid::get_resume_outer_state = R"mydelimiter(
    Get the value set by :func:`set_resume_outer_state`: ``False`` when the AC algorithm runs
    no outer loop.

)mydelimiter";

const std::string DocLSGrid::get_outer_resume_point = R"mydelimiter(
    Where the outer loops of the last converged :func:`ac_pf` ended: the statuses they left the
    elements in (units held at a reactive limit or parked at a slack bound, standby SVCs switched
    on, hvdc regimes), the taps and sections they settled on, the active targets they moved (a
    distributed slack) and the voltages. Hand it to
    :func:`set_outer_resume_point`, on this grid or on a copy of it, to start a later solve
    from there.

    It is immutable: keep it, share it, use it as many times as needed. It cannot be pickled.

    Returns
    -------
    point: :class:`OuterResumePoint` or ``None``
        ``None`` when the last :func:`ac_pf` did not converge, when there was none, or when the
        AC algorithm runs no outer loop.

)mydelimiter";

const std::string DocLSGrid::set_outer_resume_point = R"mydelimiter(
    Start the outer loops of the **next** :func:`ac_pf` from ``point`` rather than from the
    grid, as a batch row seeded from its "n" solve does (``init_from_n_powerflow``).

    The point applies to that one :func:`ac_pf`, whether it converges or raises (on its input
    checks too), and is cleared afterwards. ``None`` clears it. It is not copied with the grid.
    If an AC algorithm without outer loops is selected in between, that :func:`ac_pf` drops the
    point; :func:`dc_pf` neither uses nor clears it.

    Two ways to warm-start a whole-grid solve with it:

    - **in place**: change the grid, then resume from its own last solve, which also keeps the
      factorization::

          point = grid.get_outer_resume_point()
          grid.change_p_load(load_id, new_p_mw)  # or any other change
          grid.set_outer_resume_point(point)
          V = grid.ac_pf(V, max_iter, tol)

    - **on a copy**: keep a grid that is never solved, and solve a copy of it each time,
      resuming from the previous run's point. What a run changes on its copy never reaches the
      next run.

    With a ``DistributedSlack`` loop, this is what continues the slack sharing: the units start
    from the targets the point's loops moved them to, and only the new imbalance is shared.
    :func:`set_resume_outer_state` does not carry those targets, so each solve shares the whole
    imbalance again from the units' own targets.

    A unit whose input target changed on the grid since the point was taken starts from its new
    target: that change is the caller's. The voltages are read on this solve's buses, so a
    topology change in between is fine.

    Parameters
    ----------
    point: :class:`OuterResumePoint` or ``None``
        Taken with :func:`get_outer_resume_point`, on this grid or on a copy of it. The grid
        must run the same list of outer loops (the next :func:`ac_pf` raises otherwise).

    Raises
    ------
    RuntimeError
        If the AC algorithm runs no outer loop (it is not an ``NROuter_*`` one).
    ValueError
        If the point was taken on a grid with another number of generators or storage units.

)mydelimiter";

const std::string DocLSGrid::get_keep_vinit_at_group_controlled_buses = R"mydelimiter(
    Get the value set by :func:`set_keep_vinit_at_group_controlled_buses` (``False`` by default).

)mydelimiter";

const std::string DocLSGrid::set_uniform_voltage_start = R"mydelimiter(
    Start the Newton-Raphson from the magnitudes passed to :func:`ac_pf` at the buses whose
    magnitude is held (PV buses, the slack), as OpenLoadFlow's uniform start does, instead of
    from their voltage targets.

    With ``False`` (the default), the targets are written into the starting voltage and the
    first Newton step is taken from there.

    With ``True``, the first mismatch and Jacobian are evaluated at the magnitudes passed, and
    the held magnitudes move to their targets within that first step, the rest of the grid
    following them through the Jacobian. This is the step OpenLoadFlow takes from its
    ``UNIFORM_VALUES`` voltage initialisation. A bus whose magnitude is itself an unknown of
    the Newton-Raphson (regulated by a voltage-control group, or any regulated bus of an
    ``NROuter_*`` algorithm) also starts from the magnitude passed, and its voltage equation
    brings it to the target. Later iterations are unchanged, and so are the targets and the
    solution: only the path to it differs.

    Use it when a held bus is tied to another bus by a very low impedance branch: starting
    only the held end at its target puts a large flow on that branch, and the first step can
    throw the rest of the grid too far for the Newton to come back. Or use it to follow
    OpenLoadFlow's iterations from a uniform start.

    It makes no difference to a warm start (a converged voltage already holds the targets),
    nor when the voltage passed already converges. The buses
    :func:`set_keep_vinit_at_group_controlled_buses` holds keep the magnitude passed either
    way. The first step is a full one (no step scaling), and the extra rows of the Newton
    (distributed slack, voltage-control groups, HVDC) do not see the targets move in it.

    Only the Newton-Raphson algorithms (``NR*``, outer loops included) take this step; the
    others solve exactly as before. The option is copied with the grid, so the batch
    algorithms built from it inherit it (their "n" solve and the rows starting from the
    voltage passed take the uniform start, not a row starting from a solved state), and kept
    by a pickle and by :func:`save_binary`.

    The option is about the first solve only. Between two solves of an ``NROuter_*``
    algorithm, a bus an outer loop gives its voltage control back (``ReactiveLimits``,
    ``TransformerVoltageControl``) always takes this same lifted step, whatever the option:
    it starts from the magnitude it had and reaches its target within the next solve's first
    step, as in OpenLoadFlow (see "A bus back to PV" in the outer loops documentation).

    Parameters
    ----------
    uniform: ``bool``
        ``True`` to start the held buses from the magnitudes passed.

)mydelimiter";

const std::string DocLSGrid::get_uniform_voltage_start = R"mydelimiter(
    Get the value set by :func:`set_uniform_voltage_start` (``False`` by default).

)mydelimiter";

const std::string DocLSGrid::set_setpoint_change_tol = R"mydelimiter(
    The smallest change the set-point setters act on (``change_p_load``, ``change_v_gen``,
    ``change_ratio_trafo``, ``set_gen_slack_weight``, ...). A new value closer than
    this to the stored one is ignored: it is not written, and nothing is recomputed for it.

    The default (``1e-7``) keeps a caller that sends every set-point at every step, as grid2op
    does, from rebuilding the solver input on float noise. ``0.`` makes every change count,
    which is what copying another grid's set-points exactly needs (see
    :class:`~lightsim2grid.network.GridDelta`). A change from or to ``NaN`` always counts.

    It does not change the thresholds that decide the model (a generator whose active power
    is below ``1e-7`` is treated as off, for example). Copied with the grid and saved with it.

    Parameters
    ----------
    tol: ``float``
        A finite value, ``>= 0``.

)mydelimiter";

const std::string DocLSGrid::get_setpoint_change_tol = R"mydelimiter(
    Get the value set by :func:`set_setpoint_change_tol` (``1e-7`` by default).

)mydelimiter";

const std::string DocLSGrid::set_hold_frozen_regulators = R"mydelimiter(
    Keep, in the voltage-control group it would join, every generator an outer loop froze at a
    reactive limit and that would regulate a REMOTE bus if released -- flagged with
    :func:`set_gen_can_be_pv`, its voltage regulation off, its regulated bus not its own --
    HELD at the reactive output it was frozen at (its ``target_q_mvar``). AC Newton-Raphson
    only.

    The system solved is the one without the option: same voltages, same reactive outputs.
    What changes is the Jacobian: the held machine has a reactive unknown and a row of its own
    in the group's bordered block, which reads "Q = frozen output" instead of the reactive
    sharing (or voltage) equation. A tool reusing that Jacobian can then release the machine on
    some solves only by rewriting values, without touching the sparsity pattern -- the
    reactive-limit outer loop of a batch, for instance.

    A held machine the formulation cannot express (its own bus with no reactive equation, its
    regulated bus with no voltage unknown, a set-point other than its group's, a group holding
    a static var compensator) is left out, PQ as before: the option never makes a grid fail to
    solve. The bus it would regulate does become a group-controlled bus, as the target of an
    active remote regulator would. The held machines do not take part in the reactive-capability
    check of :func:`get_physical_violations` (they hold no bus); their release is still reported.

    Off by default. The option is copied with the grid, so the batch algorithms built from it
    inherit it, and kept by a pickle and by :func:`save_binary`.

    Parameters
    ----------
    hold: ``bool``
        ``True`` to keep the frozen remote regulators held in their group.

)mydelimiter";

const std::string DocLSGrid::get_hold_frozen_regulators = R"mydelimiter(
    Get the value set by :func:`set_hold_frozen_regulators` (``False`` by default).

)mydelimiter";

const std::string DocLSGrid::set_sn_mva = R"mydelimiter(
    Set the base power (MVA) of the grid's per-unit system: ``Sbus`` is expressed in this unit
    internally, every ``MW`` / ``MVAr`` result is the per-unit value multiplied back by it, and
    the solver's convergence tolerance is scaled by it (see :func:`ac_pf`). Must be finite and
    strictly positive: a degenerate value does not fail loudly, it silently produces a confidently
    wrong powerflow.

)mydelimiter";

const std::string DocLSGrid::get_sn_mva = R"mydelimiter(
    Get the value set by :func:`set_sn_mva`.

)mydelimiter";

const std::string DocLSGrid::set_n_sub = R"mydelimiter(
    Set the number of substations of the grid (unchecked against anything else -- see
    :func:`set_max_nb_bus_per_sub`, which does cross-check it against the bus count from
    :func:`init_bus`).

)mydelimiter";

const std::string DocLSGrid::get_n_sub = R"mydelimiter(
    Get the value set by :func:`set_n_sub`.

)mydelimiter";

const std::string DocLSGrid::set_max_nb_bus_per_sub = R"mydelimiter(
    Set the (constant, grid-wide) maximum number of busbars per substation. Raises if
    ``n_sub * max_nb_bus_per_sub`` does not match the number of buses the grid was built with
    (see :func:`init_bus`): reinitialize the grid with :func:`init_bus`, or fix :func:`set_n_sub`
    first, instead of forcing a mismatched value here.

)mydelimiter";

// ---------------------------------------------------------------------------
// solver-state bookkeeping
// ---------------------------------------------------------------------------

const std::string DocLSGrid::unset_changes = R"mydelimiter(
    Historical, manual way of telling the grid "the data cached for the solvers matches me,
    reuse it". Since version 1.0.0 every powerflow does this for its own family on the way
    out, so **there is nothing left for this function to do and it returns immediately**
    whenever cache reuse is enabled for both families (the default).

    It still has an effect on a grid where :func:`lightsim2grid.network.LSGrid.allow_cache_reuse`
    (or one of its per-family variants) turned the automatic marking off -- and even there the
    family's own setting wins: a family told not to reuse its cache rebuilds on its next
    powerflow regardless.

    Calling it is never unsafe, and never necessary. New code should simply not call it.

    .. versionchanged:: 1.0.0
        No longer needed: cache reuse is automatic and on by default. Before 1.0.0, forgetting
        this call silently cost performance -- and making it at the wrong moment (on a grid that
        never solved, or before a powerflow of the *other* family) could segfault.

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.allow_cache_reuse` and
        :func:`lightsim2grid.network.LSGrid.prevent_cache_reuse`.

)mydelimiter";

const std::string DocLSGrid::allow_ac_cache_reuse = R"mydelimiter(
    Enable (default) or disable cache reuse for the **AC** solver family.

    When enabled, an AC powerflow reuses what the previous AC powerflow built -- the solver bus
    labelling, the admittance matrix ``Ybus``, the injection vector ``Sbus``, the PV / PQ split,
    the slack weights -- and only re-stamps the parts the grid reports as modified since. Every
    AC powerflow marks the AC family "in sync" on its way out, so this needs nothing from you.

    When disabled, every AC powerflow rebuilds all of it from the grid, every time.

    **The result is identical either way.** This switch exists to answer "is this wrong number a
    caching bug?" in one line, and as a safety net for code that mutates the C++ containers
    behind :class:`lightsim2grid.network.LSGrid`'s back instead of going through its
    ``change_*`` / ``deactivate_*`` / ``reactivate_*`` methods (which set the invalidation flags
    themselves). Expect the rebuild to cost roughly 20-25% of the time of a small powerflow.

    Parameters
    ----------
    allowed: ``bool``
        Whether the AC family may reuse its cache.

    .. versionadded:: 1.0.0

    .. seealso::
        :func:`lightsim2grid.network.LSGrid.allow_dc_cache_reuse`,
        :func:`lightsim2grid.network.LSGrid.allow_cache_reuse`,
        :func:`lightsim2grid.network.LSGrid.get_allow_ac_cache_reuse` and
        :func:`lightsim2grid.network.LSGrid.prevent_ac_cache_reuse`.

)mydelimiter";

const std::string DocLSGrid::allow_dc_cache_reuse = R"mydelimiter(
    Enable (default) or disable cache reuse for the **DC** solver family.

    Exactly :func:`lightsim2grid.network.LSGrid.allow_ac_cache_reuse`, for the DC solver: its own
    bus labelling, its own ``Bbus`` / ``Pbus``, its own PV / PQ split and slack weights. The two
    families are fully independent -- switching one off says nothing about the other, and neither
    can invalidate or overwrite the other's data.

    Parameters
    ----------
    allowed: ``bool``
        Whether the DC family may reuse its cache.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::allow_cache_reuse = R"mydelimiter(
    Convenience: set :func:`lightsim2grid.network.LSGrid.allow_ac_cache_reuse` and
    :func:`lightsim2grid.network.LSGrid.allow_dc_cache_reuse` at once.

    Parameters
    ----------
    allowed: ``bool``
        Whether both families may reuse their cache.

    Examples
    --------

    .. code-block:: python

        # is this result a caching artefact?
        grid.allow_cache_reuse(False)
        v_no_cache = grid.ac_pf(v_init, 10, 1e-8)
        grid.allow_cache_reuse(True)
        # v_no_cache and the cached result must agree bit for bit

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::get_allow_ac_cache_reuse = R"mydelimiter(
    Whether the AC solver family may reuse its cache (``True`` by default).

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::get_allow_dc_cache_reuse = R"mydelimiter(
    Whether the DC solver family may reuse its cache (``True`` by default).

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::get_allow_cache_reuse = R"mydelimiter(
    ``True`` only when **both** families may reuse their cache (the default). Use
    :func:`lightsim2grid.network.LSGrid.get_allow_ac_cache_reuse` /
    :func:`lightsim2grid.network.LSGrid.get_allow_dc_cache_reuse` to tell them apart.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::prevent_ac_cache_reuse = R"mydelimiter(
    Throw away what the **AC** family cached: its next powerflow starts from scratch
    (bus labelling, ``Ybus``, ``Sbus``, PV / PQ split, slack weights, the algorithm's own
    factorization, and the bus-connectivity snapshot used to detect topology changes).

    This is a one-shot invalidation, not a mode: the AC family goes on caching normally
    afterwards. To turn caching off durably, use
    :func:`lightsim2grid.network.LSGrid.allow_ac_cache_reuse` instead.

    You need it only after modifying the grid through a path that bypasses
    :class:`lightsim2grid.network.LSGrid`'s own ``change_*`` / ``deactivate_*`` /
    ``reactivate_*`` methods -- those already invalidate exactly what they touch -- or when in
    doubt after a change of unclear scope. It is always correct, just more expensive than
    letting the narrower flags do their job.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::prevent_dc_cache_reuse = R"mydelimiter(
    Same as :func:`lightsim2grid.network.LSGrid.prevent_ac_cache_reuse`, for the **DC** family.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::prevent_cache_reuse = R"mydelimiter(
    Throw away what **both** families cached -- see
    :func:`lightsim2grid.network.LSGrid.prevent_ac_cache_reuse`.

    This is the function previously named ``tell_solver_need_reset``, which still works and does
    exactly the same thing.

    .. versionadded:: 1.0.0

)mydelimiter";

const std::string DocLSGrid::tell_solver_need_reset = R"mydelimiter(
    Backward-compatible name of :func:`lightsim2grid.network.LSGrid.prevent_cache_reuse`: throw
    away what both solver families cached, so their next powerflow starts from scratch.

    .. versionchanged:: 1.0.0
        Renamed to :func:`lightsim2grid.network.LSGrid.prevent_cache_reuse`. This name is kept and
        behaves identically; there is no plan to remove it.

)mydelimiter";

// ---------------------------------------------------------------------------
// slack designation
// ---------------------------------------------------------------------------

const std::string DocIterator::storage_is_slack = R"mydelimiter(
    Whether this storage unit takes a share of the active power balancing, as for a generator
    (see :attr:`~lightsim2grid.elements.GenInfo.is_slack`). The share it absorbs is part of its
    active power result, in the load convention.

)mydelimiter";

const std::string DocIterator::storage_slack_weight = R"mydelimiter(
    The raw slack weight of this storage unit (see
    :attr:`~lightsim2grid.elements.GenInfo.slack_weight`).

    .. note::
        Weights do not sum to one: this number has no meaning by itself and should be compared
        with the weights of the other participants, generators included.

    Read-only here, see :func:`lightsim2grid.network.LSGrid.set_storage_slack_weight`.

)mydelimiter";

// ---------------------------------------------------------------------------
// substation names (bulk)
// ---------------------------------------------------------------------------

const std::string DocLSGrid::set_substation_names = R"mydelimiter(
    Set the name of every substation at once -- see
    :attr:`~lightsim2grid.elements.SubstationInfo.name`. Raises if the list's length does not
    match the number of substations.

)mydelimiter";

const std::string DocLSGrid::get_substation_names = R"mydelimiter(
    Get the name of every substation at once, see :func:`set_substation_names` /
    :attr:`~lightsim2grid.elements.SubstationInfo.name`.

)mydelimiter";

// ---------------------------------------------------------------------------
// per-element bus getters
// ---------------------------------------------------------------------------

const std::string DocLSGrid::get_bus_load = R"mydelimiter(
    Get the grid bus id load ``load_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.LoadInfo.bus_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus_gen = R"mydelimiter(
    Get the grid bus id generator ``gen_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.GenInfo.bus_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus_shunt = R"mydelimiter(
    Get the grid bus id shunt ``shunt_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.ShuntInfo.bus_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus_sgen = R"mydelimiter(
    Get the grid bus id static generator ``sgen_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.SGenInfo.bus_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus_storage = R"mydelimiter(
    Get the grid bus id storage unit ``storage_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.StorageInfo.bus_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus_svc = R"mydelimiter(
    Get the grid bus id SVC ``svc_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.SvcInfo.bus_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus1_powerline = R"mydelimiter(
    Get the grid bus id side 1 of powerline ``powerline_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.LineInfo.bus1_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus2_powerline = R"mydelimiter(
    Get the grid bus id side 2 of powerline ``powerline_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.LineInfo.bus2_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus1_trafo = R"mydelimiter(
    Get the grid bus id side 1 (hv) of transformer ``trafo_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.TrafoInfo.bus1_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus2_trafo = R"mydelimiter(
    Get the grid bus id side 2 (lv) of transformer ``trafo_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.TrafoInfo.bus2_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus1_dcline = R"mydelimiter(
    Get the grid bus id converter station 1 of HVDC line ``dcline_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.HvdcLineInfo.bus1_id`.

)mydelimiter";

const std::string DocLSGrid::get_bus2_dcline = R"mydelimiter(
    Get the grid bus id converter station 2 of HVDC line ``dcline_id`` is connected to -- see
    :attr:`~lightsim2grid.elements.HvdcLineInfo.bus2_id`.

)mydelimiter";

// ---------------------------------------------------------------------------
// per-element bus setters (topology change)
// ---------------------------------------------------------------------------

const std::string DocLSGrid::change_bus_load = R"mydelimiter(
    Move load ``load_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.LoadInfo.bus_id`). The bus id is in "gridmodel" convention,
    between ``0`` and ``n_busbar_per_sub * n_sub``.

)mydelimiter";

const std::string DocLSGrid::change_bus_gen = R"mydelimiter(
    Move generator ``gen_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.GenInfo.bus_id`), see :func:`change_bus_load` for the bus id
    convention.

)mydelimiter";

const std::string DocLSGrid::change_bus_svc = R"mydelimiter(
    Move SVC ``svc_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.SvcInfo.bus_id`), see :func:`change_bus_load` for the bus id
    convention.

)mydelimiter";

const std::string DocLSGrid::change_bus_shunt = R"mydelimiter(
    Move shunt ``shunt_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.ShuntInfo.bus_id`), see :func:`change_bus_load` for the bus id
    convention.

)mydelimiter";

const std::string DocLSGrid::change_bus_sgen = R"mydelimiter(
    Move static generator ``sgen_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.SGenInfo.bus_id`), see :func:`change_bus_load` for the bus id
    convention.

)mydelimiter";

const std::string DocLSGrid::change_bus_storage = R"mydelimiter(
    Move storage unit ``storage_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.StorageInfo.bus_id`), see :func:`change_bus_load` for the bus
    id convention.

)mydelimiter";

const std::string DocLSGrid::change_bus1_powerline = R"mydelimiter(
    Move side 1 of powerline ``powerline_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.LineInfo.bus1_id`), see :func:`change_bus_load` for the bus id
    convention.

)mydelimiter";

const std::string DocLSGrid::change_bus2_powerline = R"mydelimiter(
    Move side 2 of powerline ``powerline_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.LineInfo.bus2_id`), see :func:`change_bus_load` for the bus id
    convention.

)mydelimiter";

const std::string DocLSGrid::change_bus1_trafo = R"mydelimiter(
    Move side 1 (hv) of transformer ``trafo_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.TrafoInfo.bus1_id`), see :func:`change_bus_load` for the bus id
    convention.

)mydelimiter";

const std::string DocLSGrid::change_bus2_trafo = R"mydelimiter(
    Move side 2 (lv) of transformer ``trafo_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.TrafoInfo.bus2_id`), see :func:`change_bus_load` for the bus id
    convention.

)mydelimiter";

const std::string DocLSGrid::change_bus1_dcline = R"mydelimiter(
    Move converter station 1 of HVDC line ``dcline_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.HvdcLineInfo.bus1_id`), see :func:`change_bus_load` for the
    bus id convention.

)mydelimiter";

const std::string DocLSGrid::change_bus2_dcline = R"mydelimiter(
    Move converter station 2 of HVDC line ``dcline_id`` to bus ``new_gridmodel_bus_id`` (sets
    :attr:`~lightsim2grid.elements.HvdcLineInfo.bus2_id`), see :func:`change_bus_load` for the
    bus id convention.

)mydelimiter";

// ---------------------------------------------------------------------------
// activation status
// ---------------------------------------------------------------------------

const std::string DocLSGrid::deactivate_powerline = R"mydelimiter(
    Disconnect powerline ``powerline_id`` entirely (both sides) -- sets
    :attr:`~lightsim2grid.elements.LineInfo.connected_global` (and both
    :attr:`~lightsim2grid.elements.LineInfo.connected1` /
    :attr:`~lightsim2grid.elements.LineInfo.connected2`) to ``False``. See
    :func:`deactivate_powerline_side1` / :func:`deactivate_powerline_side2` to disconnect only
    one side ("half-open").

)mydelimiter";

const std::string DocLSGrid::reactivate_powerline = R"mydelimiter(
    Reconnect powerline ``powerline_id`` (both sides), the opposite of :func:`deactivate_powerline`.

)mydelimiter";

const std::string DocLSGrid::deactivate_trafo = R"mydelimiter(
    Disconnect transformer ``trafo_id`` entirely (both sides) -- sets
    :attr:`~lightsim2grid.elements.TrafoInfo.connected_global` (and both
    :attr:`~lightsim2grid.elements.TrafoInfo.connected1` /
    :attr:`~lightsim2grid.elements.TrafoInfo.connected2`) to ``False``. See
    :func:`deactivate_trafo_side1` / :func:`deactivate_trafo_side2` to disconnect only one side
    ("half-open").

)mydelimiter";

const std::string DocLSGrid::reactivate_trafo = R"mydelimiter(
    Reconnect transformer ``trafo_id`` (both sides), the opposite of :func:`deactivate_trafo`.

)mydelimiter";

const std::string DocLSGrid::deactivate_load = R"mydelimiter(
    Disconnect load ``load_id`` -- sets :attr:`~lightsim2grid.elements.LoadInfo.connected` to
    ``False``.

)mydelimiter";

const std::string DocLSGrid::reactivate_load = R"mydelimiter(
    Reconnect load ``load_id``, the opposite of :func:`deactivate_load`.

)mydelimiter";

const std::string DocLSGrid::deactivate_gen = R"mydelimiter(
    Disconnect generator ``gen_id`` -- sets :attr:`~lightsim2grid.elements.GenInfo.connected` to
    ``False``.

)mydelimiter";

const std::string DocLSGrid::reactivate_gen = R"mydelimiter(
    Reconnect generator ``gen_id``, the opposite of :func:`deactivate_gen`. A generator held at a
    bound of its active range is released when its setpoint stands strictly within it (see
    :func:`change_p_gen`).

)mydelimiter";

const std::string DocLSGrid::deactivate_svc = R"mydelimiter(
    Disconnect SVC ``svc_id`` -- sets :attr:`~lightsim2grid.elements.SvcInfo.connected` to
    ``False`` (equivalent to setting its :attr:`~lightsim2grid.elements.SvcInfo.regulation_mode`
    to ``OFF`` for powerflow purposes, but does not change the stored ``regulation_mode`` value).

)mydelimiter";

const std::string DocLSGrid::reactivate_svc = R"mydelimiter(
    Reconnect SVC ``svc_id``, the opposite of :func:`deactivate_svc`.

)mydelimiter";

const std::string DocLSGrid::deactivate_shunt = R"mydelimiter(
    Disconnect shunt ``shunt_id`` -- sets :attr:`~lightsim2grid.elements.ShuntInfo.connected` to
    ``False``.

)mydelimiter";

const std::string DocLSGrid::reactivate_shunt = R"mydelimiter(
    Reconnect shunt ``shunt_id``, the opposite of :func:`deactivate_shunt`.

)mydelimiter";

const std::string DocLSGrid::deactivate_sgen = R"mydelimiter(
    Disconnect static generator ``sgen_id`` -- sets
    :attr:`~lightsim2grid.elements.SGenInfo.connected` to ``False``.

)mydelimiter";

const std::string DocLSGrid::reactivate_sgen = R"mydelimiter(
    Reconnect static generator ``sgen_id``, the opposite of :func:`deactivate_sgen`.

)mydelimiter";

const std::string DocLSGrid::deactivate_storage = R"mydelimiter(
    Disconnect storage unit ``storage_id`` -- sets
    :attr:`~lightsim2grid.elements.StorageInfo.connected` to ``False``.

)mydelimiter";

const std::string DocLSGrid::reactivate_storage = R"mydelimiter(
    Reconnect storage unit ``storage_id``, the opposite of :func:`deactivate_storage`. One held
    at a bound of its active range is released when its setpoint stands strictly within it.

)mydelimiter";

const std::string DocLSGrid::deactivate_dcline = R"mydelimiter(
    Disconnect HVDC line ``dcline_id`` entirely (both converter stations) -- sets
    :attr:`~lightsim2grid.elements.HvdcLineInfo.connected_global` (and both
    :attr:`~lightsim2grid.elements.HvdcLineInfo.connected1` /
    :attr:`~lightsim2grid.elements.HvdcLineInfo.connected2`) to ``False``. See
    :func:`deactivate_dcline_side1` / :func:`deactivate_dcline_side2` to disconnect only one
    converter station ("half-open").

)mydelimiter";

const std::string DocLSGrid::reactivate_dcline = R"mydelimiter(
    Reconnect HVDC line ``dcline_id`` (both converter stations), the opposite of
    :func:`deactivate_dcline`.

)mydelimiter";

// ---------------------------------------------------------------------------
// setpoint setters
// ---------------------------------------------------------------------------

const std::string DocLSGrid::change_p_load = R"mydelimiter(
    Change load ``load_id``'s active power setpoint (sets
    :attr:`~lightsim2grid.elements.LoadInfo.target_p_mw`). Never throws, even on a disconnected
    load (the grid2op action pipeline may apply changes to disconnected elements).

    A load held at a bound (0 MW, where :func:`prebalance_active_power` sheds it, see
    :func:`set_load_slack_status`) is released when its setpoint is no longer 0 MW.
    :func:`change_p_load_keep_slack` changes the setpoint alone.

)mydelimiter";

const std::string DocLSGrid::change_p_load_keep_slack = R"mydelimiter(
    Change load ``load_id``'s active power setpoint as :func:`change_p_load` does, and leave it
    held if it is: see :func:`change_p_gen_keep_slack`.

    .. versionadded:: 1.4.0

)mydelimiter";

const std::string DocLSGrid::change_q_load = R"mydelimiter(
    Change load ``load_id``'s reactive power setpoint (sets
    :attr:`~lightsim2grid.elements.LoadInfo.target_q_mvar`), see :func:`change_p_load` for the
    "never throws" note.

)mydelimiter";

const std::string DocLSGrid::change_p_gen = R"mydelimiter(
    Change generator ``gen_id``'s active power setpoint (sets
    :attr:`~lightsim2grid.elements.GenInfo.target_p_mw`), see :func:`change_p_load` for the
    "never throws" note.

    A generator held at a bound of its active range (its ``slack_status``, see
    :func:`set_gen_slack_status`) is released when its setpoint stands strictly within its active
    limits. :func:`change_p_gen_keep_slack` changes the setpoint alone.

)mydelimiter";

const std::string DocLSGrid::change_p_gen_keep_slack = R"mydelimiter(
    Change generator ``gen_id``'s active power setpoint as :func:`change_p_gen` does, and
    leave the units held at a bound as they are: a held generator stays held. For a caller that changes an injection and must keep solving the
    same system, as :class:`lightsim2grid.differentiable.GridPowerFlow` does.

    .. versionadded:: 1.3.1

)mydelimiter";

// (change_v_storage is defined next to init_storages_full)

const std::string DocLSGrid::change_v_gen = R"mydelimiter(
    Change generator ``gen_id``'s voltage setpoint (sets
    :attr:`~lightsim2grid.elements.GenInfo.target_vm_pu`), see :func:`change_p_load` for the
    "never throws" note.

    The voltage setpoint is expressed in pu, NOT kV.

)mydelimiter";

const std::string DocLSGrid::change_p_shunt = R"mydelimiter(
    Change shunt ``shunt_id``'s active power (sets
    :attr:`~lightsim2grid.elements.ShuntInfo.target_p_mw`), see :func:`change_p_load` for the
    "never throws" note.

)mydelimiter";

const std::string DocLSGrid::change_q_shunt = R"mydelimiter(
    Change shunt ``shunt_id``'s reactive power (sets
    :attr:`~lightsim2grid.elements.ShuntInfo.target_q_mvar`), see :func:`change_p_load` for the
    "never throws" note.

)mydelimiter";

const std::string DocLSGrid::change_p_sgen = R"mydelimiter(
    Change static generator ``sgen_id``'s active power setpoint (sets
    :attr:`~lightsim2grid.elements.SGenInfo.target_p_mw`), see :func:`change_p_load` for the
    "never throws" note.

    A static generator held at a bound of its active range (see :func:`set_sgen_slack_status`)
    is released when its setpoint stands strictly within its active limits, off 0 MW.
    :func:`change_p_sgen_keep_slack` changes the setpoint alone.

)mydelimiter";

const std::string DocLSGrid::change_p_sgen_keep_slack = R"mydelimiter(
    Change static generator ``sgen_id``'s active power setpoint as :func:`change_p_sgen` does,
    and leave it held if it is: see :func:`change_p_gen_keep_slack`.

    .. versionadded:: 1.4.0

)mydelimiter";

const std::string DocLSGrid::change_q_sgen = R"mydelimiter(
    Change static generator ``sgen_id``'s reactive power setpoint (sets
    :attr:`~lightsim2grid.elements.SGenInfo.target_q_mvar`), see :func:`change_p_load` for the
    "never throws" note.

)mydelimiter";

const std::string DocLSGrid::change_p_storage = R"mydelimiter(
    Change storage unit ``storage_id``'s active power setpoint (sets
    :attr:`~lightsim2grid.elements.StorageInfo.target_p_mw`), see :func:`change_p_load` for the
    "never throws" note. One held at a bound of its active range is released when its setpoint
    stands strictly within it (see :func:`change_p_gen`).

)mydelimiter";

const std::string DocLSGrid::change_q_storage = R"mydelimiter(
    Change storage unit ``storage_id``'s reactive power setpoint (sets
    :attr:`~lightsim2grid.elements.StorageInfo.target_q_mvar`), see :func:`change_p_load` for the
    "never throws" note.

)mydelimiter";

const std::string DocLSGrid::change_p_dcline = R"mydelimiter(
    Change HVDC line ``dcline_id``'s active power setpoint (sets
    :attr:`~lightsim2grid.elements.HvdcLineInfo.p_setpoint_mw`, the power drawn at the rectifier;
    :attr:`~lightsim2grid.elements.HvdcLineInfo.target_p1_mw` /
    :attr:`~lightsim2grid.elements.HvdcLineInfo.p2_mw` are then derived from it and
    :attr:`~lightsim2grid.elements.HvdcLineInfo.converters_mode`). Raises if the line is
    disconnected (unlike the AC setpoint setters above, which never throw).

)mydelimiter";

const std::string DocLSGrid::change_v1_dcline = R"mydelimiter(
    Change the voltage setpoint of converter station 1 of HVDC line ``dcline_id`` (sets
    :attr:`~lightsim2grid.elements.HvdcLineInfo.target_vm1_pu`).

)mydelimiter";

const std::string DocLSGrid::change_v2_dcline = R"mydelimiter(
    Change the voltage setpoint of converter station 2 of HVDC line ``dcline_id`` (sets
    :attr:`~lightsim2grid.elements.HvdcLineInfo.target_vm2_pu`).

)mydelimiter";

// ---------------------------------------------------------------------------
// bulk vector getters (whole-container equivalents of the per-element attributes above)
// ---------------------------------------------------------------------------

const std::string DocLSGrid::get_loads_res = R"mydelimiter(
    Get, for every load at once, the ``(p_mw, q_mvar, v_kv)`` result triplet -- see
    :attr:`~lightsim2grid.elements.LoadInfo.res_p_mw` /
    :attr:`~lightsim2grid.elements.LoadInfo.res_q_mvar` /
    :attr:`~lightsim2grid.elements.LoadInfo.res_v_kv`.

)mydelimiter";

const std::string DocLSGrid::get_shunts_res = R"mydelimiter(
    Get, for every shunt at once, the ``(p_mw, q_mvar, v_kv)`` result triplet, see
    :func:`get_loads_res` and :class:`~lightsim2grid.elements.ShuntInfo`.

)mydelimiter";

const std::string DocLSGrid::get_gen_res = R"mydelimiter(
    Get, for every generator at once, the ``(p_mw, q_mvar, v_kv)`` result triplet, see
    :func:`get_loads_res` and :class:`~lightsim2grid.elements.GenInfo`.

)mydelimiter";

const std::string DocLSGrid::get_storages_res = R"mydelimiter(
    Get, for every storage unit at once, the ``(p_mw, q_mvar, v_kv)`` result triplet, see
    :func:`get_loads_res` and :class:`~lightsim2grid.elements.StorageInfo`.

)mydelimiter";

const std::string DocLSGrid::get_sgens_res = R"mydelimiter(
    Get, for every static generator at once, the ``(p_mw, q_mvar, v_kv)`` result triplet, see
    :func:`get_loads_res` and :class:`~lightsim2grid.elements.SGenInfo`.

)mydelimiter";

const std::string DocLSGrid::get_loads_status = R"mydelimiter(
    Get the connection status of every load at once -- see
    :attr:`~lightsim2grid.elements.LoadInfo.connected`.

)mydelimiter";

const std::string DocLSGrid::get_shunts_status = R"mydelimiter(
    Get the connection status of every shunt at once, see :func:`get_loads_status` and
    :class:`~lightsim2grid.elements.ShuntInfo`.

)mydelimiter";

const std::string DocLSGrid::get_gen_status = R"mydelimiter(
    Get the connection status of every generator at once, see :func:`get_loads_status` and
    :class:`~lightsim2grid.elements.GenInfo`.

)mydelimiter";

const std::string DocLSGrid::get_storages_status = R"mydelimiter(
    Get the connection status of every storage unit at once, see :func:`get_loads_status` and
    :class:`~lightsim2grid.elements.StorageInfo`.

)mydelimiter";

const std::string DocLSGrid::get_sgens_status = R"mydelimiter(
    Get the connection status of every static generator at once, see :func:`get_loads_status` and
    :class:`~lightsim2grid.elements.SGenInfo`.

)mydelimiter";

const std::string DocLSGrid::get_lines_status = R"mydelimiter(
    Get the *global* connection status of every powerline at once -- see
    :attr:`~lightsim2grid.elements.LineInfo.connected_global` (``True`` as soon as either side is
    connected; see :func:`get_lines_status_side1` / :func:`get_lines_status_side2` for the
    per-side status).

)mydelimiter";

const std::string DocLSGrid::get_trafo_status = R"mydelimiter(
    Get the *global* connection status of every transformer at once, see :func:`get_lines_status`
    and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::get_line_res1 = R"mydelimiter(
    Get, for every powerline at once, the side-1 ``(p1_mw, q1_mvar, v1_kv, a1_ka)`` result
    quadruplet -- see :attr:`~lightsim2grid.elements.LineInfo.res_p1_mw` /
    :attr:`~lightsim2grid.elements.LineInfo.res_q1_mvar` /
    :attr:`~lightsim2grid.elements.LineInfo.res_v1_kv` /
    :attr:`~lightsim2grid.elements.LineInfo.res_a1_ka`.

)mydelimiter";

const std::string DocLSGrid::get_line_res2 = R"mydelimiter(
    Get, for every powerline at once, the side-2 result quadruplet, see :func:`get_line_res1`.

)mydelimiter";

const std::string DocLSGrid::get_trafo_res1 = R"mydelimiter(
    Get, for every transformer at once, the side-1 (hv) result quadruplet, see
    :func:`get_line_res1` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::get_trafo_res2 = R"mydelimiter(
    Get, for every transformer at once, the side-2 (lv) result quadruplet, see
    :func:`get_line_res1` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::get_gen_theta = R"mydelimiter(
    Get the voltage angle (degree) of every generator's bus at once -- see
    :attr:`~lightsim2grid.elements.GenInfo.res_theta_deg`.

)mydelimiter";

const std::string DocLSGrid::get_load_theta = R"mydelimiter(
    Get the voltage angle (degree) of every load's bus at once, see :func:`get_gen_theta` and
    :class:`~lightsim2grid.elements.LoadInfo`.

)mydelimiter";

const std::string DocLSGrid::get_shunt_theta = R"mydelimiter(
    Get the voltage angle (degree) of every shunt's bus at once, see :func:`get_gen_theta` and
    :class:`~lightsim2grid.elements.ShuntInfo`.

)mydelimiter";

const std::string DocLSGrid::get_storage_theta = R"mydelimiter(
    Get the voltage angle (degree) of every storage unit's bus at once, see :func:`get_gen_theta`
    and :class:`~lightsim2grid.elements.StorageInfo`.

)mydelimiter";

const std::string DocLSGrid::get_line_theta1 = R"mydelimiter(
    Get the voltage angle (degree) of every powerline's side-1 bus at once -- see
    :attr:`~lightsim2grid.elements.LineInfo.res_theta1_deg`.

)mydelimiter";

const std::string DocLSGrid::get_line_theta2 = R"mydelimiter(
    Get the voltage angle (degree) of every powerline's side-2 bus at once, see
    :func:`get_line_theta1`.

)mydelimiter";

const std::string DocLSGrid::get_trafo_theta1 = R"mydelimiter(
    Get the voltage angle (degree) of every transformer's side-1 (hv) bus at once, see
    :func:`get_line_theta1` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::get_trafo_theta2 = R"mydelimiter(
    Get the voltage angle (degree) of every transformer's side-2 (lv) bus at once, see
    :func:`get_line_theta1` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::get_all_shunt_buses = R"mydelimiter(
    Get the grid bus id of every shunt at once -- the bulk equivalent of
    :attr:`~lightsim2grid.elements.ShuntInfo.bus_id`.

)mydelimiter";

const std::string DocLSGrid::get_loads_res_full = R"mydelimiter(
    Get, for every load at once, the ``(p_mw, q_mvar, v_kv, theta_deg)`` result quadruplet -- same
    as :func:`get_loads_res` with :attr:`~lightsim2grid.elements.LoadInfo.res_theta_deg` appended.

)mydelimiter";

const std::string DocLSGrid::get_shunts_res_full = R"mydelimiter(
    Get, for every shunt at once, the ``(p_mw, q_mvar, v_kv, theta_deg)`` result quadruplet, see
    :func:`get_loads_res_full` and :class:`~lightsim2grid.elements.ShuntInfo`.

)mydelimiter";

const std::string DocLSGrid::get_gen_res_full = R"mydelimiter(
    Get, for every generator at once, the ``(p_mw, q_mvar, v_kv, theta_deg)`` result quadruplet,
    see :func:`get_loads_res_full` and :class:`~lightsim2grid.elements.GenInfo`.

)mydelimiter";

const std::string DocLSGrid::get_storages_res_full = R"mydelimiter(
    Get, for every storage unit at once, the ``(p_mw, q_mvar, v_kv, theta_deg)`` result
    quadruplet, see :func:`get_loads_res_full` and :class:`~lightsim2grid.elements.StorageInfo`.

)mydelimiter";

const std::string DocLSGrid::get_sgens_res_full = R"mydelimiter(
    Get, for every static generator at once, the ``(p_mw, q_mvar, v_kv, theta_deg)`` result
    quadruplet, see :func:`get_loads_res_full` and :class:`~lightsim2grid.elements.SGenInfo`.

)mydelimiter";

const std::string DocLSGrid::get_line_res1_full = R"mydelimiter(
    Get, for every powerline at once, the side-1 ``(p1_mw, q1_mvar, v1_kv, a1_ka, theta1_deg)``
    result quintuplet -- same as :func:`get_line_res1` with
    :attr:`~lightsim2grid.elements.LineInfo.res_theta1_deg` appended.

)mydelimiter";

const std::string DocLSGrid::get_line_res2_full = R"mydelimiter(
    Get, for every powerline at once, the side-2 result quintuplet, see :func:`get_line_res1_full`.

)mydelimiter";

const std::string DocLSGrid::get_trafo_res1_full = R"mydelimiter(
    Get, for every transformer at once, the side-1 (hv) result quintuplet, see
    :func:`get_line_res1_full` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::get_trafo_res2_full = R"mydelimiter(
    Get, for every transformer at once, the side-2 (lv) result quintuplet, see
    :func:`get_line_res1_full` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::get_dcline_res1_full = R"mydelimiter(
    Get, for every HVDC line at once, the converter-station-1
    ``(p1_mw, q1_mvar, v1_kv, theta1_deg)`` result quadruplet -- see
    :attr:`~lightsim2grid.elements.HvdcLineInfo.res_p1_mw` /
    :attr:`~lightsim2grid.elements.HvdcLineInfo.res_q1_mvar` /
    :attr:`~lightsim2grid.elements.HvdcLineInfo.res_v1_kv` /
    :attr:`~lightsim2grid.elements.HvdcLineInfo.res_theta1_deg`.

)mydelimiter";

const std::string DocLSGrid::get_dcline_res2_full = R"mydelimiter(
    Get, for every HVDC line at once, the converter-station-2 result quadruplet, see
    :func:`get_dcline_res1_full`.

)mydelimiter";

const std::string DocLSGrid::get_shunt_target_p = R"mydelimiter(
    Get the active power setpoint of every shunt at once -- see
    :attr:`~lightsim2grid.elements.ShuntInfo.target_p_mw`.

)mydelimiter";

const std::string DocLSGrid::get_load_target_p = R"mydelimiter(
    Get the active power setpoint of every load at once, see :func:`get_shunt_target_p` and
    :class:`~lightsim2grid.elements.LoadInfo`.

)mydelimiter";

const std::string DocLSGrid::get_gen_target_p = R"mydelimiter(
    Get the active power setpoint of every generator at once, see :func:`get_shunt_target_p` and
    :class:`~lightsim2grid.elements.GenInfo`.

)mydelimiter";

const std::string DocLSGrid::get_sgen_target_p = R"mydelimiter(
    Get the active power setpoint of every static generator at once, see
    :func:`get_shunt_target_p` and :class:`~lightsim2grid.elements.SGenInfo`.

)mydelimiter";

const std::string DocLSGrid::get_storage_target_p = R"mydelimiter(
    Get the active power setpoint of every storage unit at once, see :func:`get_shunt_target_p`
    and :class:`~lightsim2grid.elements.StorageInfo`.

)mydelimiter";

// ---------------------------------------------------------------------------
// bulk vectorized setters (grid2op-backend fast path)
// ---------------------------------------------------------------------------

const std::string DocLSGrid::update_gens_p = R"mydelimiter(
    Masked, vectorized equivalent of :func:`change_p_gen`: for every generator ``i`` with
    ``has_changed[i]``, set its active power setpoint to ``new_values[i]``. Used by
    :class:`~lightsim2grid.lightSimBackend.LightSimBackend` to apply a whole timestep's
    injections in one call instead of looping over :func:`change_p_gen`.

)mydelimiter";

const std::string DocLSGrid::update_sgens_p = R"mydelimiter(
    Masked, vectorized equivalent of :func:`change_p_sgen`, see :func:`update_gens_p`.

)mydelimiter";

const std::string DocLSGrid::update_gens_v = R"mydelimiter(
    Masked, vectorized equivalent of :func:`change_v_gen`, see :func:`update_gens_p`.

    Voltage setpoints are expressed in pu, NOT kV.

)mydelimiter";

const std::string DocLSGrid::update_loads_p = R"mydelimiter(
    Masked, vectorized equivalent of :func:`change_p_load`, see :func:`update_gens_p`.

)mydelimiter";

const std::string DocLSGrid::update_loads_q = R"mydelimiter(
    Masked, vectorized equivalent of :func:`change_q_load`, see :func:`update_gens_p`.

)mydelimiter";

const std::string DocLSGrid::update_storages_p = R"mydelimiter(
    Masked, vectorized equivalent of :func:`change_p_storage`, see :func:`update_gens_p`.

)mydelimiter";

const std::string DocLSGrid::update_topo = R"mydelimiter(
    Masked, vectorized bus-change equivalent of :func:`change_bus_load` / :func:`change_bus_gen` /
    :func:`change_bus_storage` / :func:`change_bus1_powerline` / :func:`change_bus2_powerline` /
    :func:`change_bus1_trafo` / :func:`change_bus2_trafo`, all at once.

    Both arrays are indexed *by position in the topology vector* (loads, then generators, then
    storage units, then each powerline's two sides, then each transformer's two sides -- exactly
    :attr:`~lightsim2grid.elements.LoadInfo.pos_topo_vect` /
    :attr:`~lightsim2grid.elements.GenInfo.pos_topo_vect` / etc. for that element), not by
    element id: for every position ``k`` with ``has_changed[k]``, the corresponding side is moved
    to bus ``new_values[k]`` (in "local" -- 1-based busbar-within-substation -- convention; ``-1``
    disconnects that side). Both arrays must have exactly the size of the topology vector, or
    this raises.

)mydelimiter";

// ---------------------------------------------------------------------------
// structural position / substation-id setters (one-time loader setup)
// ---------------------------------------------------------------------------

const std::string DocLSGrid::set_load_pos_topo_vect = R"mydelimiter(
    Set, for every load at once, its position in the topology vector -- see
    :attr:`~lightsim2grid.elements.LoadInfo.pos_topo_vect`. Called once by the grid loaders; not
    meant to be called again afterwards.

)mydelimiter";

const std::string DocLSGrid::set_gen_pos_topo_vect = R"mydelimiter(
    Set, for every generator at once, its position in the topology vector, see
    :func:`set_load_pos_topo_vect` and :class:`~lightsim2grid.elements.GenInfo`.

)mydelimiter";

const std::string DocLSGrid::set_line_pos1_topo_vect = R"mydelimiter(
    Set, for every powerline at once, its side-1 position in the topology vector -- see
    :attr:`~lightsim2grid.elements.LineInfo.pos1_topo_vect`, see also
    :func:`set_load_pos_topo_vect`.

)mydelimiter";

const std::string DocLSGrid::set_line_pos2_topo_vect = R"mydelimiter(
    Set, for every powerline at once, its side-2 position in the topology vector, see
    :func:`set_line_pos1_topo_vect`.

)mydelimiter";

const std::string DocLSGrid::set_trafo_pos1_topo_vect = R"mydelimiter(
    Set, for every transformer at once, its side-1 (hv) position in the topology vector, see
    :func:`set_line_pos1_topo_vect` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::set_trafo_pos2_topo_vect = R"mydelimiter(
    Set, for every transformer at once, its side-2 (lv) position in the topology vector, see
    :func:`set_line_pos1_topo_vect` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::set_storage_pos_topo_vect = R"mydelimiter(
    Set, for every storage unit at once, its position in the topology vector, see
    :func:`set_load_pos_topo_vect` and :class:`~lightsim2grid.elements.StorageInfo`.

)mydelimiter";

const std::string DocLSGrid::set_load_to_subid = R"mydelimiter(
    Set, for every load at once, the substation it belongs to -- see
    :attr:`~lightsim2grid.elements.LoadInfo.sub_id`. Called once by the grid loaders; not meant
    to be called again afterwards.

)mydelimiter";

const std::string DocLSGrid::set_gen_to_subid = R"mydelimiter(
    Set, for every generator at once, the substation it belongs to, see :func:`set_load_to_subid`
    and :class:`~lightsim2grid.elements.GenInfo`.

)mydelimiter";

const std::string DocLSGrid::set_shunt_to_subid = R"mydelimiter(
    Set, for every shunt at once, the substation it belongs to, see :func:`set_load_to_subid` and
    :class:`~lightsim2grid.elements.ShuntInfo`.

)mydelimiter";

const std::string DocLSGrid::set_line_to_sub1_id = R"mydelimiter(
    Set, for every powerline at once, the substation its side 1 belongs to -- see
    :attr:`~lightsim2grid.elements.LineInfo.sub1_id`, see also :func:`set_load_to_subid`.

)mydelimiter";

const std::string DocLSGrid::set_line_to_sub2_id = R"mydelimiter(
    Set, for every powerline at once, the substation its side 2 belongs to, see
    :func:`set_line_to_sub1_id`.

)mydelimiter";

const std::string DocLSGrid::set_trafo_to_sub1_id = R"mydelimiter(
    Set, for every transformer at once, the substation its side 1 (hv) belongs to, see
    :func:`set_line_to_sub1_id` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::set_trafo_to_sub2_id = R"mydelimiter(
    Set, for every transformer at once, the substation its side 2 (lv) belongs to, see
    :func:`set_line_to_sub1_id` and :class:`~lightsim2grid.elements.TrafoInfo`.

)mydelimiter";

const std::string DocLSGrid::set_storage_to_subid = R"mydelimiter(
    Set, for every storage unit at once, the substation it belongs to, see
    :func:`set_load_to_subid` and :class:`~lightsim2grid.elements.StorageInfo`.

)mydelimiter";

const std::string DocLSGrid::set_sgen_to_subid = R"mydelimiter(
    Set, for every static generator at once, the substation it belongs to, see
    :func:`set_load_to_subid` and :class:`~lightsim2grid.elements.SGenInfo`.

)mydelimiter";

const std::string DocLSGrid::set_svc_to_subid = R"mydelimiter(
    Set, for every static var compensator at once, the substation it belongs to, see
    :func:`set_load_to_subid` and :class:`~lightsim2grid.elements.SvcInfo`.

)mydelimiter";

const std::string DocLSGrid::set_dcline_to_sub1_id = R"mydelimiter(
    Set, for every HVDC line at once, the substation its side 1 belongs to, see
    :func:`set_line_to_sub1_id`. The sides of an HVDC line are its converter stations, so this
    is also the substation of each side 1 :class:`~lightsim2grid.elements.ConverterStationInfo`.

)mydelimiter";

const std::string DocLSGrid::set_dcline_to_sub2_id = R"mydelimiter(
    Set, for every HVDC line at once, the substation its side 2 belongs to, see
    :func:`set_dcline_to_sub1_id`.

)mydelimiter";

// ---------------------------------------------------------------------------
// bulk container constructors
// ---------------------------------------------------------------------------

const std::string DocLSGrid::init_powerlines = R"mydelimiter(
    Construct every powerline of the grid at once from these per-line arrays (``r``/``x``/``h``
    in per-unit, plus each end's bus) -- see :class:`~lightsim2grid.elements.LineContainer` /
    :class:`~lightsim2grid.elements.LineInfo` for what each resulting attribute means. Called
    once by the grid loaders.

)mydelimiter";

const std::string DocLSGrid::init_powerlines_full = R"mydelimiter(
    Same as :func:`init_powerlines`, but with independent shunt admittances ``h1`` / ``h2`` on
    each side instead of a single shared ``h`` -- see
    :attr:`~lightsim2grid.elements.LineInfo.h1_pu` / :attr:`~lightsim2grid.elements.LineInfo.h2_pu`.

)mydelimiter";

const std::string DocLSGrid::init_shunt = R"mydelimiter(
    Construct every shunt of the grid at once from these per-shunt arrays (active / reactive
    power and bus) -- see :class:`~lightsim2grid.elements.ShuntContainer` /
    :class:`~lightsim2grid.elements.ShuntInfo`. Called once by the grid loaders.

)mydelimiter";

const std::string DocLSGrid::init_trafo_pandapower = R"mydelimiter(
    Construct every transformer of the grid at once from pandapower-style parameters (tap step in
    percent rather than a ready-made ratio) -- see
    :class:`~lightsim2grid.elements.TrafoContainer` / :class:`~lightsim2grid.elements.TrafoInfo`,
    and :func:`lightsim2grid.network.init_from_pandapower` which uses this. Called once by the
    grid loaders.

)mydelimiter";

const std::string DocLSGrid::init_trafo = R"mydelimiter(
    Construct every transformer of the grid at once, like :func:`init_trafo_pandapower` but taking
    an already-computed complex ratio directly instead of a pandapower tap step.

)mydelimiter";

const std::string DocLSGrid::init_generators = R"mydelimiter(
    Construct every generator of the grid at once from these per-generator arrays (active power,
    voltage setpoint, reactive limits and bus) -- see
    :class:`~lightsim2grid.elements.GeneratorContainer` /
    :class:`~lightsim2grid.elements.GenInfo`. Called once by the grid loaders.

)mydelimiter";

const std::string DocLSGrid::init_generators_full = R"mydelimiter(
    Same as :func:`init_generators`, but also taking a reactive power value and an explicit
    :attr:`~lightsim2grid.elements.GenInfo.voltage_regulator_on` flag per generator (used when
    the source format, eg pypowsybl, distinguishes a PV generator from a fixed-Q one explicitly).

)mydelimiter";

const std::string DocLSGrid::init_loads = R"mydelimiter(
    Construct every load of the grid at once from these per-load arrays (active / reactive power
    and bus) -- see :class:`~lightsim2grid.elements.LoadContainer` /
    :class:`~lightsim2grid.elements.LoadInfo`. Called once by the grid loaders.

)mydelimiter";

const std::string DocLSGrid::init_storages = R"mydelimiter(
    Construct every storage unit of the grid at once from these per-storage arrays (active /
    reactive power and bus) -- see :class:`~lightsim2grid.elements.StorageContainer` /
    :class:`~lightsim2grid.elements.StorageInfo`. Called once by the grid loaders. Every unit is a
    plain PQ injection; see :func:`init_storages_full` for units regulating a voltage.

)mydelimiter";

const std::string DocLSGrid::init_storages_full = R"mydelimiter(
    Same as :func:`init_storages`, but also taking, per storage unit, whether it regulates the
    voltage of its own bus (``voltage_regulator_on``), the magnitude it holds there
    (``target_vm_pu``, in pu) and its reactive range (``min_q`` / ``max_q``, MVAr, generator
    convention: what the unit can inject), used to split the bus' reactive residual among the
    machines holding it. A regulating unit is a PV bus exactly like a local voltage-regulating
    generator (an IIDM battery with a ``voltageRegulation`` extension, which OpenLoadFlow runs
    that way); its ``target_q`` is then ignored and its reactive output solved for. See
    :func:`set_storage_regulated_element` for a unit regulating another element. Active / reactive
    setpoints stay in the load convention.

)mydelimiter";

const std::string DocLSGrid::change_v_storage = R"mydelimiter(
    Change the voltage magnitude setpoint (pu, NOT kV) of a storage unit regulating a voltage
    (see :func:`init_storages_full`). Has no effect on a unit that does not regulate.

)mydelimiter";

const std::string DocLSGrid::init_sgens = R"mydelimiter(
    Construct every static generator of the grid at once from these per-element arrays (active /
    reactive power, active power range and bus) -- see
    :class:`~lightsim2grid.elements.SGenContainer` / :class:`~lightsim2grid.elements.SGenInfo`.
    Called once by the grid loaders.

)mydelimiter";

const std::string DocLSGrid::init_dclines = R"mydelimiter(
    Construct every HVDC line of the grid at once from these per-line arrays (both ends' buses,
    active power setpoint, loss percentage and voltage setpoints) -- see
    :class:`~lightsim2grid.elements.HvdcLineContainer` /
    :class:`~lightsim2grid.elements.HvdcLineInfo`. Called once by the grid loaders.

)mydelimiter";

const std::string DocLSGrid::init_hvdc_lines = R"mydelimiter(
    Construct every HVDC line of the grid at once, like :func:`init_dclines` but also taking each
    converter station's type (VSC / LCC) -- see
    :attr:`~lightsim2grid.elements.ConverterStationInfo`.

)mydelimiter";

const std::string DocLSGrid::init_svcs = R"mydelimiter(
    Construct every SVC of the grid at once from these per-element arrays (regulation mode,
    voltage / reactive setpoints, slope and susceptance limits, bus) -- see
    :class:`~lightsim2grid.elements.SvcContainer` / :class:`~lightsim2grid.elements.SvcInfo`.
    Called once by the grid loaders. Each regulates its own bus in ``VOLTAGE`` mode, until
    :func:`set_svc_regulated_element` says otherwise.

)mydelimiter";

const std::string DocTimeSeries::TimeSeries = R"mydelimiter(
    Allows the computation of time series, that is, the same grid topology is used while the active / reactive power injected
    at each buse vary. The grid topology is fixed, the injections vary.

    This is a "raw" c++ class, for an easier to use interface, please refer to the python documentation of the 
    :class:`lightsim2grid.timeSerie.TimeSerie` class.

)mydelimiter";

const std::string DocTimeSeries::total_time = R"mydelimiter(
    Total time spent in solving the powerflows, pre processing the data, post processing them, initializing everything etc.
    
    It is given in seconds (``float``).

)mydelimiter";

const std::string DocTimeSeries::solver_time = R"mydelimiter(
    Total time spent only in solving the powerflows 
    (excluding pre processing the data, post processing them, initializing everything etc.)
    
    It is given in seconds (``float``).

)mydelimiter";

const std::string DocTimeSeries::amps_computation_time = R"mydelimiter(
    Time spent in computing the flows (in amps) after the voltages have been computed at each nodes
    
    It is given in seconds (``float``).

)mydelimiter";

const std::string DocTimeSeries::preprocessing_time = R"mydelimiter(
    Time spent in pre processing the data (this involves, but is not limited to the computation of the Sbus)
    
    It is given in seconds (``float``).

)mydelimiter";

const std::string DocTimeSeries::nb_solved = R"mydelimiter(
    Total number of powerflows solved.

)mydelimiter";

const std::string DocTimeSeries::nb_converged = R"mydelimiter(
    Number of powerflows, among those `nb_solved()` attempted, that actually
    converged. Always <= `nb_solved()`: a row skipped outright (eg a non-invertible /
    islanding admittance matrix, on ContingencyAnalysis / ScenarioSweep) never reaches
    the solver at all, so it counts towards neither.

)mydelimiter";

const std::string DocTimeSeries::converged_mask = R"mydelimiter(
    Per-row convergence, as a list[bool] of length `nb_steps()` (row order matches
    the row order of whatever was solved: `my_defaults()` for ContingencyAnalysis,
    the injection / contingency matrices otherwise). Unlike `converged()`
    (ContingencyAnalysis-only, and only usable if `compute_limit_violations=True`
    was set), this is available on every batch class -- TimeSeries, InjectionSweep,
    ContingencyAnalysis and ScenarioSweep alike -- unconditionally, no setup
    required.

    Row `i` is True iff that row was both invertible and reported convergence by
    the solver. A row that was never attempted at all (eg every row after the
    first failure in a TimeSeries, whose steps are chained and so stop there) is
    False too -- indistinguishable from an outright divergence, the same
    "never attempted" == "did not converge" convention `nb_solved()` /
    `nb_converged()` already use.

)mydelimiter";

const std::string DocTimeSeries::get_angle_ref_bus = R"mydelimiter(
    The angle reference (gridmodel bus id) the last `compute()` solved its rows with: the one
    the user set on the grid (``LSGrid.set_angle_ref_bus``), or else, with
    ``handle_disconnected_grid`` or (on a ``ScenarioSweep``) topological actions, the bus the
    fewest rows strand, the grid's own angle reference among them if it is one, else the grid's
    selection rule among them (``pick_angle_ref_bus``), or else the grid's angle reference.
    ``-1`` before a `compute()`. See `get_row_angle_ref_bus()` for the rows solved with another
    one.

    A one-off ``ac_pf`` takes the grid's angle reference (``LSGrid.get_angle_ref_bus``). When
    some row strands it and the user did not set it, the batch measures its angles from another
    bus: its voltages then agree with ``ac_pf`` up to a rotation (every angle shifted by the
    same amount); moduli, angle differences and flows are the same. To compare the angles
    directly, set the reference with ``LSGrid.set_angle_ref_bus`` before building the batch
    object (it works on a copy of the grid).

)mydelimiter";

const std::string DocTimeSeries::get_row_angle_ref_bus = R"mydelimiter(
    Per row of the last `compute()`, as a list[int] in the row order of `converged_mask()`:
    the bus (gridmodel id) that row's angles are measured from, ``-1`` for a row with no
    converged solution.

    Every row the batch solves reads `get_angle_ref_bus()`. Only a contingency the
    ``ContingencyAnalysis`` fallback solves (``batch_unsupported_fallback``) can read
    another bus: one that strands the batch's angle reference is solved on its main
    component, where ``LSGrid.consider_only_main_component`` moves the angle reference by the
    grid's selection rule (``LSGrid.choose_angle_ref_bus``). So the rows
    where ``get_row_angle_ref_bus()[i] not in (-1, get_angle_ref_bus())`` are the ones solved
    with another reference.

    On such a row the angles are measured from another bus: shift them by the angle of a bus
    live in both rows to compare them with the other rows. Under ``NRSing_*`` the angle
    reference also takes the whole active power balancing, the losses included, so the flows
    near it depend on that choice. When that matters, solve those contingencies again with a
    reference of your choice: on a copy of the grid, set it with ``LSGrid.set_angle_ref_bus``,
    then run a new contingency analysis on these contingencies only, or ``ac_pf`` with the
    contingency applied and ``consider_only_main_component``.

)mydelimiter";

const std::string DocTimeSeries::get_status = R"mydelimiter(
    Status of the solvers (1: success, 0: failure).

    .. note::
        Even if the solver failed at some point, some results might still be available (but not totally).

)mydelimiter";

const std::string DocTimeSeries::compute_Vs = R"mydelimiter(
    Compute the voltages (at each bus of the grid model) for some time series of injections (productions, loads, storage units, etc.)

    .. note::
        This function must be called before :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_flows` and 
        :func:`lightsim2grid.timeSerie.TimeSeriesCPP.get_flows`, :func:`lightsim2grid.timeSerie.TimeSeriesCPP.get_voltages` or
        :func:`lightsim2grid.timeSerie.TimeSeriesCPP.get_sbuses`.

    .. note::
        During this computation, the GIL is released, allowing easier parrallel computation

    Parameters
    -----------
    gen_p:  ``numy.ndarray``, float
        Active generation for each generators. Its counts as many column as the number of generators on the grid and as many rows as
        the number of steps to compute.

    sgen_p:  ``numy.ndarray``, float
        Active generation for each static generator. Its counts as many column as the number of static generators on the grid and as many rows as
        the number of steps to compute.

    load_p:``numy.ndarray``, float
        Active consumption for each loads. Its counts as many column as the number of loads on the grid and as many rows as
        the number of steps to compute.

    load_q: ``numy.ndarray``, float
        Reactive consumption for each loads. Its counts as many column as the number of loads on the grid and as many rows as
        the number of steps to compute.

    Vinit:  ``numy.ndarray``, complex
        First voltage at each bus of the grid model (including the disconnected buses)

    max_iter:  ``int``
        Total number of iteration (>0 integer)

    tol: ``float``
        Solver tolerance, **in MVA** (not in per unit), on the infinity norm of the mismatch
        vector, as for :func:`lightsim2grid.network.LSGrid.ac_pf` (> 0. float)

    Returns
    ----------
    status: ``int``
        The status of the computation. 1 means "success": all powerflows were computed sucessfully, 0 means there were some errors and that 
        the computation stopped after a certain number of steps.

)mydelimiter";

const std::string DocTimeSeries::compute_flows = R"mydelimiter(
    Retrieve the flows (in amps, at the origin of each powerlines / high voltage size of each transformers.

    .. warning::
        This function must be called after :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_Vs` has been called.

    .. note::
        This function must be called before :func:`lightsim2grid.timeSerie.TimeSeriesCPP.get_flows`

    .. note::
        During this computation, the GIL is released, allowing easier parrallel computation

)mydelimiter";

const std::string DocTimeSeries::compute_power_flows = R"mydelimiter(
    Retrieve the active flows (in MW, at the origin of each powerlines / high voltage size of each transformers.

    .. warning::
        This function must be called after :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_Vs` has been called.

    .. note::
        This function must be called before :func:`lightsim2grid.timeSerie.TimeSeriesCPP.get_flows`

    .. note::
        During this computation, the GIL is released, allowing easier parrallel computation

)mydelimiter";

const std::string DocTimeSeries::get_flows = R"mydelimiter(
    Get the current flows (in kA) at the origin side / high voltage side of each transformers / powerlines.

    Each rows correspond to a time step, each column to a powerline / transformer

    .. warning::
        This function must be called after :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_flows` has been called.
        (`compute_flows` also requires that :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_Vs` has been caleed)

    Returns
    -------
    As: ``numpy.ndarry`` (matrix)
        The flows (in kA) at the origin side / high voltage side of each transformers / powerlines.

)mydelimiter";

const std::string DocTimeSeries::get_power_flows = R"mydelimiter(
    Get the active flows (in MW) at the origin side / high voltage side of each transformers / powerlines.

    Each rows correspond to a time step, each column to a powerline / transformer

    .. warning::
        This function must be called after :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_power_flows` has been called.
        (`compute_power_flows` also requires that :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_Vs` has been caleed)

    Returns
    -------
    Ps: ``numpy.ndarry`` (matrix)
        The active flows (in MW) at the origin side / high voltage side of each transformers / powerlines.

)mydelimiter";

const std::string DocTimeSeries::get_voltages = R"mydelimiter(
    Get the complex voltage angles at each bus of the powergrid.

    Each rows correspond to a time step, each column to a bus.

    .. warning::
        This function must be called after :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_Vs`.

    Returns
    -------
    Vs: ``numpy.ndarry`` (matrix)
        The complex voltage angles at each bus of the powergrid.

)mydelimiter";

const std::string DocTimeSeries::get_sbuses = R"mydelimiter(
    Get the complex power injected at each (solver id) bus of the powergrid. Results are given in pair unit.
    We do not recommend to use it as it uses the solver id and NOT the powergrid bus id (you can refer to 
    :func:`lightsim2grid.network.LSGrid.id_me_to_ac_solver` and 
    :func:`lightsim2grid.network.LSGrid.id_ac_solver_to_me` for more information)

    Each rows correspond to a time step, each column to a bus (bus are identified by their solver id !)

    .. warning::
        This function must be called after :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_Vs`.

    Returns
    -------
    Sbuses: ``numpy.ndarry`` (matrix)
        The complex power injected at each bus (pair unit, load sign convention)

)mydelimiter";

const std::string DocTimeSeries::clear = R"mydelimiter(
    Clear the solver and to as if the class never performed any powerflow.

)mydelimiter";

const std::string DocTimeSeries::nb_thread = R"mydelimiter(
    Number of OS threads used to compute the steps (default ``1``).

    With ``nb_thread == 1`` the behaviour is the legacy sequential one. With
    ``nb_thread > 1`` each thread (each with its own solver) solves one step, then takes the
    next one nobody has taken yet, writing to disjoint rows of the result matrix: a thread
    drawing expensive steps does not hold the others back. Each step starts from the same
    state, so the results are equivalent (within the solver's tolerance) whatever the
    number of threads, but not bit-identical: a thread's solver keeps the pivot order of its
    last full factorization, which depends on the steps that thread solved before, and so on
    the number of threads and on the timing of each call. Two calls can differ in the last
    digits, and a step at a near-tie may end one iteration apart. An exception in one step
    (or in setting up a thread's solver) fails the whole batch: the other threads take no new
    step, the steps left unsolved read zeros, and ``compute`` raises it (a step that does not
    converge is not an exception). Values ``< 1`` are clamped to ``1``.

    .. warning::
        This is only available on :class:`lightsim2grid.injectionSweep.InjectionSweepCPP`
        (and on :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP`), whose
        computations are independent of one another.

        On :class:`lightsim2grid.timeSerie.TimeSeriesCPP` each step is initialized with
        the result of the previous one, so the steps cannot be split over threads without
        making the results depend on how they were split: setting it to anything but 1
        raises a ``RuntimeError``. Use ``InjectionSweepCPP`` if you want the very same
        injections computed in parallel.

)mydelimiter";

const std::string DocTimeSeries::thread_init_time = R"mydelimiter(
    Time (in seconds, ``float``) spent building the per thread solvers. It is 0. when
    ``nb_thread`` is 1, in which case the (already initialized) internal solver is reused.

)mydelimiter";

const std::string DocTimeSeries::init_from_n_powerflow = R"mydelimiter(
    Whether to initialize the complex voltages of the first step with the results of a
    "n" powerflow (*ie* a powerflow run at the start of the computation, on the injections
    of the grid model) or not.

    Default: ``False``, meaning the first step is initialized with the input vector given
    to :func:`lightsim2grid.timeSerie.TimeSeriesCPP.compute_Vs`. Every other step is
    initialized with the result of the step before it either way.

    With an ``NROuter_*`` algorithm, the first step's outer loops also start from where the
    "n" powerflow's ended, as every other step's start from the step before it.

)mydelimiter";

const std::string DocInjectionSweep::InjectionSweep = R"mydelimiter(
    Allows the computation of many powerflows on the same grid topology while the active /
    reactive power injected at each bus vary: exactly the same inputs, the same results and
    the same interface as :class:`lightsim2grid.timeSerie.TimeSeriesCPP`.

    The difference is how each computation is initialized. ``TimeSeriesCPP`` initializes a
    step with the solution of the step before it (they are consecutive instants of a *time*
    series, so they are expected to be close to one another). ``InjectionSweepCPP``
    initializes every step with the very same voltage - the one you provide, or the result
    of the "n" powerflow if ``init_from_n_powerflow`` is set - exactly like
    :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP` does for each of its
    contingencies.

    Use it when the "steps" are independent scenarios rather than consecutive instants. The
    result of a step then does not depend on the steps computed before it, nor on the order
    in which they are given, and the computation can be spread over several threads (see
    ``nb_thread``, which ``TimeSeriesCPP`` cannot support).

    This is a "raw" c++ class, for an easier to use interface, please refer to the python
    documentation of the :class:`lightsim2grid.injectionSweep.InjectionSweep` class.

)mydelimiter";

const std::string DocInjectionSweep::init_from_n_powerflow = R"mydelimiter(
    Whether to initialize the complex voltages of **each** step with the results of a "n"
    powerflow (*ie* a powerflow run at the start of the computation, on the injections of
    the grid model) or not.

    Default: ``False``, meaning every step is initialized with the input vector given to
    :func:`lightsim2grid.injectionSweep.InjectionSweepCPP.compute_Vs`.

    With an ``NROuter_*`` algorithm, each step's outer loops also start from where the "n"
    powerflow's ended (frozen buses, taps, sections, and the targets ``DistributedSlack``
    moved where the step does not set its own), not from the grid.

)mydelimiter";

const std::string DocContingencyAnalysis::ContingencyAnalysis = R"mydelimiter(
    Allows the computation of "security analysis", that consists in computing the flows that would result from the disconnection of one or multiple
    disconnections of some powerlines.

    This is a "raw" c++ class, for an easier to use interface, please refer to the python documentation of the 
    :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis` class.

    .. warning::
        This function might give wrong result for lightsim2grid version 0.5.5 were they were a bug : when some contingencies made the grid
        non connex, it made all the other contingencies diverge. This bug has been fixed in version 0.6.0 and this is why we do not recommend
        to use this feature with lightsim2grid version < 0.6.0 !

    .. note::
        Even if you instruct it to simulate the same contingency multiple times, it will only do it once.

    .. note::
        You can only simulate disconnection of powerlines / transformers

    At a glance, this class should be used in three steps:

    1) Modify the list of contingencies to simulate, with the functions:

    - :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_n1`
    - :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_all_n1`
    - :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_nk`
    - :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_multiple_n1`
    - :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.clear`
    - :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.remove_n1`
    - :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.remove_nk`
    - :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.remove_multiple_n1`

    2) Then you can start the computation of the security analysis with 
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute` then optionally
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute_flows` .

    3) And finally inspect the results with :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_flows` and 
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_voltages` .

)mydelimiter";

const std::string DocContingencyAnalysis::violation_rel_tol = R"mydelimiter(
    Relative tolerance (a ``float`` in ``[0., 1.[``, default ``1e-9``) of every limit check
    performed when `compute_limit_violations` is ``True``: a value is reported only when it
    is beyond its effective limit (see `violation_threshold`) by more than this fraction of
    that limit::

        CURRENT        value > threshold * limit_a * (1 + violation_rel_tol)
        LOW_VOLTAGE    v     < low_eff  * (1 - violation_rel_tol)
        HIGH_VOLTAGE   v     > high_eff * (1 + violation_rel_tol)

    It exists for the values that sit ON their limit by construction -- typically a bus a
    generator regulates exactly at its ``vmax``. A solve leaves such a value a few ulps on
    either side of the limit, and with a bare ``>`` the last bit of rounding decided whether it
    was reported: the one-contingency-at-a-time solve, the batch and gpusim2grid did not agree.
    ``1e-9`` is about 0.4 mV on a 400 kV bus, far below anything physically meaningful and far
    above rounding. ``0.`` gives the bare strict comparisons.

    The reported `value` and `limit` are unaffected. Like `violation_threshold` it only affects
    the next :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute`; changing
    it (in either direction) invalidates any already-computed results, the registered
    contingencies being kept.

)mydelimiter";

const std::string DocContingencyAnalysis::set_violation_increase_thresholds = R"mydelimiter(
    Leave out of the violations of a row the ones the base case ("n") already has, unless
    the row makes them worse by more than a margin. It takes six thresholds, two per kind of
    violation: a relative one (``_prop``, a fraction of the value in n) and an absolute one
    (``_abs``, kA for ``flow_abs``, kV for the voltages). The smaller of the two margins is used.
    A violation the base case also has is reported only when::

        CURRENT        value > value_n + min(flow_abs, flow_prop * value_n)
        HIGH_VOLTAGE   value > value_n + min(high_voltage_abs, high_voltage_prop * value_n)
        LOW_VOLTAGE    value < value_n - min(low_voltage_abs, low_voltage_prop * value_n)

    "Also has" means the same kind of violation, on the same element and the same side. A
    violation the base case does not have is always reported, and so are the entries of a row
    that has no solution.

    Each threshold defaults to ``-inf``: every violation is reported, whatever its value in n. A
    call sets the six of them, so an argument left out goes back to that default (and a call
    without argument removes the filter). The two thresholds of a kind go together, giving only
    one raises an error: pass ``inf`` for the other to ignore it. With both at ``inf``, a
    violation the base case has is never reported. With both at ``0.``, it is reported as soon as
    it is worse, which solver rounding is enough to cause: prefer a small value such as ``1e-6``.

    Only used when `compute_limit_violations` is ``True``. `get_violations_n` always lists the whole
    base case. Like `violation_rel_tol` it only affects the next computation, and changing a
    threshold drops the results already computed (what was registered is kept).

)mydelimiter";

const std::string DocContingencyAnalysis::violation_threshold = R"mydelimiter(
    Threshold (a ``float`` in ``]0., 1.]``, default ``1.0``) applied to every limit check
    performed when `compute_limit_violations` is ``True``. It is the fraction of the usable
    range that is still considered acceptable, so lowering it makes every check stricter
    (more violations are reported, never fewer).

    Each of the three checks owns one interval, running from a "healthy" anchor to the limit
    that can be violated, and the threshold simply moves that limit towards its anchor -- a
    linear interpolation, identical for all three::

        effective_limit = threshold * limit + (1 - threshold) * anchor

    ==============  ========  =========  ===============================================
    check           anchor    limit      violates when
    ==============  ========  =========  ===============================================
    CURRENT         0         limit_a    ``value > threshold * limit_a``
    LOW_VOLTAGE     vn_kv     vmin_kv    ``v < threshold * vmin + (1 - threshold) * vn``
    HIGH_VOLTAGE    vn_kv     vmax_kv    ``v > threshold * vmax + (1 - threshold) * vn``
    ==============  ========  =========  ===============================================

    A line's usable range really is ``[0, limit_a]``, so its anchor is ``0`` and the rule
    reduces to scaling the limit. A voltage bound has no such natural "zero" end, so the bus
    NOMINAL voltage is used instead -- it is what operating limits are conventionally
    expressed around (+/- x% of vn). Either way each acceptable interval keeps a width of
    exactly ``threshold`` times its original one.

    The voltage anchor is the nominal voltage **clamped into** ``[vmin_kv, vmax_kv]``. A band
    is not guaranteed to bracket it: real data does violate this (a 380 kV level declared with
    an operating range of ``[390, 450]`` kV is ordinary on the European 400 kV network), and an
    anchor outside the band would push a bound the wrong way. Clamping keeps each bound moving
    inwards only. Where the band does bracket the nominal voltage -- the overwhelmingly common
    case -- the clamp does nothing and the anchor is exactly ``vn_kv``.

    Anchoring both voltage checks on ``vn_kv`` -- rather than on each other -- is what keeps
    them **independent**: the ``LOW_VOLTAGE`` verdict is a function of ``vmin_kv``, ``vn_kv``
    and the threshold alone, so configuring ``vmax_kv`` (or leaving it at ``NaN``) can never
    change it, and vice versa. It also means the two effective bounds each converge towards
    ``vn_kv`` from their own side and can never cross, so no bus is ever reported as both too
    low and too high, whatever the threshold.

    A bus whose limits are inconsistent (``vmin_kv > vmax_kv`` -- the only way the two
    effective bounds can still end up crossed) raises a ``RuntimeError`` rather than being
    reported as an arbitrary one of the two violation types.

    The reported `value` and `limit` of each violation are unaffected by the threshold: they
    remain the value actually reached and the limit exactly as configured. Only the test
    deciding whether to report at all is shifted.

    The default ``1.0`` reproduces the previous, threshold-less behaviour. On top of the
    effective limit, a value must clear the relative margin `violation_rel_tol` (default
    ``1e-9``) to be reported, so a value on its limit up to rounding is not a violation.

    Like `nb_thread` / `handle_disconnected_grid`, this is a plain runtime knob: it only
    affects the next
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute` .
    *Lowering* it invalidates any already-computed results (`get_violations`,
    `get_violations_n`, `converged`, `converged_n`), exactly as
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.clear_results_only`
    would -- the registered contingencies are kept, so it is enough to call `compute` again.
    *Raising* it back up does not clear anything.

)mydelimiter";

const std::string DocContingencyAnalysis::preprocessing_time = R"mydelimiter(
    Time spent in pre processing the data (this involves, the checking whether the grid would be still connex after the contingency for example)
    
    It is given in seconds (``float``).

)mydelimiter";

const std::string DocContingencyAnalysis::modif_Ybus_time = R"mydelimiter(
    Time spent to modify the Ybus matrix before simulating each contingency.
    
    It is given in seconds (``float``).

)mydelimiter";

const std::string DocContingencyAnalysis::add_all_n1 = R"mydelimiter(
    This allows to add all the "n-1" in the contingency list to simulate.

    .. seealso:: :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_n1` to add only a single line

    .. seealso::
        :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_multiple_n1` to add multiple single contingencies in the same call 
        (but not necessarily all)

)mydelimiter";

const std::string DocContingencyAnalysis::add_n1 = R"mydelimiter(
    This allows to add a single  "n-1" in the contingency list to simulate.

    .. seealso:: :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_all_n1` to add all contingencies at the same time

    .. seealso::
        :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_multiple_n1` to add multiple single contingencies in the same call.

    Parameters
    ----------
    line_id: ``int``
        The line id you would like to see disconnected
        
)mydelimiter";

const std::string DocContingencyAnalysis::add_nk = R"mydelimiter(
    This allows to add a single  "n-k" in the contingency list to simulate (it will only add at most one contingency)

    .. warning::
        A "n-k" will disconnect multiple powerlines at the same time. It's not the same as adding muliple "n-1" contingencies, where
        powerlines will be disconnected one after the other.

    Parameters
    ----------
    vect_nk: ``list`` (of ``int``)
        The lines id you want to add in the single contingency added.

)mydelimiter";

const std::string DocContingencyAnalysis::add_multiple_n1 = R"mydelimiter(
    This allows to add a multiple "n-1" in the contingency list to simulate (it will add as many contingency as the size of the list)
    and is equivalent to call multiple times :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_n1`

    .. seealso::
        :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_all_n1` to add all the "n-1" contingencies.
    
    .. warning::
        A "n-k" will disconnect multiple powerlines at the same time. It's not the same as adding muliple "n-1" contingencies, where
        powerlines will be disconnected one after the other.

    Parameters
    ----------
    vect_n1: ``list`` (of ``int``)
        The lines id you want to add to the contingency list

)mydelimiter";

const std::string DocContingencyAnalysis::add_contingency = R"mydelimiter(
    Adds one contingency tripping, together, branches, shunts, loads and generators (any of the four lists may be
    empty, not all of them). A contingency registers once: adding one already registered changes nothing.

    - a branch (powerline or transformer, numbered lines then transformers) is taken out of Ybus, as with
      :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_nk`;
    - a shunt too: it is an admittance, one diagonal coefficient (in DC its active part leaves the injection).
      The contingency is left out of the batch (``LimitViolationType.BATCH_UNSUPPORTED``, see
      :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_batch_unsupported_reasons`) if the shunt
      regulates a voltage and the outer loops run hold a ShuntVoltageControl one (that loop owns its sections);
    - a load leaves the injection, its active and reactive power;
    - a generator leaves it too (its active power, and the reactive setpoint of one that does not regulate voltage)
      and the distributed slack is re-weighted without it. When it is the last one regulating its own bus, that bus
      turns PQ for the contingency, as :func:`lightsim2grid.scenarioSweep.ScenarioSweepCPP.set_contingency_gens`
      does it. A generator that is a controller of a voltage-control group leaves its group for the contingency, the
      others keep regulating and the regulated bus is free when none is left. A contingency taking out every controller
      of a group regulating a slack bus is left out of the batch (``LimitViolationType.BATCH_UNSUPPORTED``);
    - a branch of ``branch_ids_side1`` (``branch_ids_side2``) is opened at side 1 (side 2) only: its other end stays
      connected and still carries the branch's charging, as a branch open at one end in the grid does. This is how
      OpenLoadFlow models a branch whose breaker opens at one end only (see
      :func:`lightsim2grid.network.ContingencyPropagator.opened_sides`). Its flows read 0, it is not checked against
      its current limits and the outer loops see it as open, as for a branch opened at both ends. A branch named at
      both sides, or also in ``branch_ids``, is opened at both;
    - a static generator of ``sgen_ids`` leaves the injection, its active and reactive power;
    - a storage unit of ``storage_ids`` too (its reactive setpoint when it does not regulate voltage), and the
      distributed slack is re-weighted without it. When it is the last one regulating its bus, that bus turns PQ for
      the contingency; a contingency tripping one that stands on a bus a control group holds is left out of the
      batch (``LimitViolationType.BATCH_UNSUPPORTED``);
    - a static var compensator of ``svc_ids`` leaves the grid with its fixed reactive injection and its ``b0``; one
      regulating a voltage leaves its control group, the regulated bus going free. A contingency tripping one that
      carries a standby automaton or was frozen at a reactive limit is left out of the batch
      (``LimitViolationType.BATCH_UNSUPPORTED``);
    - an HVDC line of ``hvdc_ids`` stops transmitting: both its converter stations leave the injection. A contingency
      tripping a line in AC emulation with a DC algorithm is left out of the batch
      (``LimitViolationType.BATCH_UNSUPPORTED``). The bus a regulating station was the last to hold turns PQ for the
      contingency, as for a generator.

    What the contingency loses is made up by the distributed slack (``prebalance_active_power`` shares it OLF-like before
    the solve), and a bus it strands is handled as a branch contingency strands one (``handle_disconnected_grid``).

    Parameters
    ----------
    branch_ids: ``list`` (of ``int``)
        The powerlines / transformers to disconnect (lines first, then transformers).
    shunt_ids: ``list`` (of ``int``)
        The shunts to disconnect.
    load_ids: ``list`` (of ``int``)
        The loads to disconnect.
    gen_ids: ``list`` (of ``int``)
        The generators to disconnect.
    branch_ids_side1: ``list`` (of ``int``)
        The powerlines / transformers to open at side 1 only (same numbering as ``branch_ids``).
    branch_ids_side2: ``list`` (of ``int``)
        The powerlines / transformers to open at side 2 only.

)mydelimiter";

const std::string DocContingencyAnalysis::add_contingency_shunt = R"mydelimiter(
    Adds one contingency tripping shunts only: a single shunt id, or a list of them all tripped together. See
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_contingency`.

)mydelimiter";

const std::string DocContingencyAnalysis::add_contingency_load = R"mydelimiter(
    Adds one contingency tripping loads only: a single load id, or a list of them all tripped together. See
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_contingency`.

)mydelimiter";

const std::string DocContingencyAnalysis::add_contingency_gen = R"mydelimiter(
    Adds one contingency tripping generators only: a single generator id, or a list of them all tripped together.
    See :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_contingency`.

)mydelimiter";

const std::string DocContingencyAnalysis::remove_contingency = R"mydelimiter(
    Removes the contingency tripping exactly these branches, shunts, loads and generators, and opening these branches
    at one end (see
    :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_contingency`).

    Returns
    -------
    success: ``bool``
        Whether such a contingency was registered.

)mydelimiter";

const std::string DocContingencyAnalysis::my_contingencies = R"mydelimiter(
    Everything each contingency trips, in the row order of the results.

    Returns
    -------
    my_contingencies: ``list``
        One tuple ``(branch_ids, shunt_ids, load_ids, gen_ids, branch_ids_side1, branch_ids_side2, sgen_ids, storage_ids, svc_ids, hvdc_ids)`` per contingency,
        each a sorted list (the last two: the branches opened at that side only).
        :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.my_defaults` lists the branches opened at both
        ends only.

)mydelimiter";

const std::string DocContingencyAnalysis::clear = R"mydelimiter(
    Clear the list of all contingencies. After a call to this method, you will need to re add some contingencies with

)mydelimiter";

const std::string DocContingencyAnalysis::remove_n1 = R"mydelimiter(
    Remove a single "n-1" contingency from the contingency list to simulate.

    Parameters
    ----------
    line_id: ``int``
        The line id you would like to remove from contingency list (will remove a single "n-k" contingencies)
    
    Returns
    -------
    success: ``bool``
        Whether or not the contingency has been properly removed

)mydelimiter";

const std::string DocContingencyAnalysis::remove_nk = R"mydelimiter(
    Remove a single "n-k" contingency from the contingency list to simulate. This removes at much one single contingency

    Parameters
    ----------
    vect_nk: ``list`` (of ``int``)
        The lines id you want to remove from contingency list.

    Returns
    -------
    nb_removed: ``int``
        The total number of contingencies removed from the contingency list

)mydelimiter";

const std::string DocContingencyAnalysis::remove_multiple_n1 = R"mydelimiter(
    Remove multiple "n-1" contingency from the contingency list to simulate. This can remove up to `len(vect_n1)` single contingencies
    from the contingency list.

    Parameters
    ----------
    vect_n1: ``list`` (of ``int``)
        The lines id you want to remove from contingency list (will remove multiple "n-1" single contingency)

    Returns
    -------
    success: ``bool``
        Whether or not the contingency has been properly removed

)mydelimiter";

const std::string DocContingencyAnalysis::my_defaults_vect = R"mydelimiter(
    Allows to inspect the contingency list that will be simulated.

    Returns
    -------
    my_defaults_vect: ``list``
        The list (of list) of all the current contingencies. Its length corresponds to the number of contingencies simulated.
        For each contingency, it gives which powerline will be disconnected.

)mydelimiter";

const std::string DocContingencyAnalysis::compute = R"mydelimiter(
    Compute the voltages (at each bus of the grid model) for some time series of injections (productions, loads, storage units, etc.)

    .. note::
        This function must be called before :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute_flows` and 
        :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_flows` or
        :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_voltages` .

    .. note::
        During this computation, the GIL is released, allowing easier parrallel computation

    Parameters
    -----------
    Vinit:  ``numy.ndarray``, complex
        First voltage at each bus of the grid model (including the disconnected buses)

    max_iter:  ``int``
        Total number of iteration (>0 integer)

    tol: ``float``
        Solver tolerance, **in MVA** (not in per unit), on the infinity norm of the mismatch
        vector, as for :func:`lightsim2grid.network.LSGrid.ac_pf` (> 0. float)

)mydelimiter";

const std::string DocContingencyAnalysis::compute_flows = R"mydelimiter(
    Compute the current flows (in amps, at the origin of each powerlines / high voltage size of each transformers.

    .. warning::
        This function must be called after :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute` has been called.

    .. note::
        This function must be called before :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_flows`

    .. note::
        During this computation, the GIL is released, allowing easier parrallel computation

)mydelimiter";

const std::string DocContingencyAnalysis::compute_power_flows = R"mydelimiter(
    Compute the current flows (in MW, at the origin of each powerlines / high voltage size of each transformers.

    .. warning::
        This function must be called after :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute` has been called.

    .. note::
        This function must be called before :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_flows`

    .. note::
        During this computation, the GIL is released, allowing easier parrallel computation

)mydelimiter";

const std::string DocContingencyAnalysis::get_flows = R"mydelimiter(
    Get the flows (in kA) at the origin side / high voltage side of each transformers / powerlines.

    Each rows correspond to a contingency, each column to a powerline / transformer

    .. warning::
        This function must be called after :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute_flows` has been called.
        (`compute_flows` also requires that :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute` has been caleed)

    .. warning::
        The order in which the contingencies are computed is **NOT** (in this c++ class) the order in which you enter them. They are computed
        in the order given by :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.my_defaults`. For an easier, more "human readable" please
        use the :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.get_flows` method.

    Returns
    -------
    As: ``numpy.ndarray`` (matrix)
        The flows (in kA) at the origin side / high voltage side of each transformers / powerlines.

)mydelimiter";

const std::string DocContingencyAnalysis::get_voltages = R"mydelimiter(
    Get the complex voltage angles at each bus of the powergrid.

    Each rows correspond to a contingency, each column to a bus.

    .. warning::
        This function must be called after :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute`.

    .. warning::
        The order in which the contingencies are computed is **NOT** (in this c++ class) the order in which you enter them. They are computed
        in the order given by :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.my_defaults`. For an easier, more "human readable" please
        use the :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.get_flows` method.

    Returns
    -------
    Vs: ``numpy.ndarray`` (matrix)
        The complex voltage angles at each bus of the powergrid.

)mydelimiter";

const std::string DocContingencyAnalysis::get_power_flows = R"mydelimiter(
    Get the active flows (in MW) at the origin side / high voltage side of each transformers / powerlines.

    Each rows correspond to a contingency, each column to a powerline / transformer

    .. warning::
        This function must be called after :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute_power_flows` has been called.
        (`compute_flows` also requires that :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.compute` has been caleed)

    .. warning::
        The order in which the contingencies are computed is **NOT** (in this c++ class) the order in which you enter them. They are computed
        in the order given by :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.my_defaults`. For an easier, more "human readable" please
        use the :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.get_flows` method.

    Returns
    -------
    As: ``numpy.ndarray`` (matrix)
        The flows (in kA) at the origin side / high voltage side of each transformers / powerlines.

)mydelimiter";

const std::string DocContingencyAnalysis::ViolationElementType = R"mydelimiter(
    The kind of element on which a limit was violated: ``BUS`` (a voltage limit), ``LINE`` /
    ``TRAFO`` (a current limit), or ``GRID`` -- the whole grid / contingency rather than a
    specific element, used when the contingency itself could not be simulated at all (see
    :class:`LimitViolationType`'s ``NOT_SIMULATED`` / ``BATCH_UNSUPPORTED`` / ``DIVERGENCE`` /
    ``UNREALISTIC_STATE`` / ``OUTER_LOOP_FAILED`` / ``SOLVER_FAILED``).

)mydelimiter";

const std::string DocContingencyAnalysis::LimitViolationType = R"mydelimiter(
    The kind of limit that was violated: ``LOW_VOLTAGE`` / ``HIGH_VOLTAGE`` (a bus voltage
    magnitude limit) or ``CURRENT`` (a line / transformer thermal limit) for an ordinary,
    element-level violation; ``NOT_SIMULATED``, ``BATCH_UNSUPPORTED``, ``DIVERGENCE``,
    ``UNREALISTIC_STATE``, ``OUTER_LOOP_FAILED`` or ``SOLVER_FAILED`` for a contingency-level one (see
    :class:`ViolationElementType`'s ``GRID``); ``LOW_Q`` / ``HIGH_Q``, ``LOW_P`` / ``HIGH_P`` and
    ``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q``, ``LOW_VOLTAGE_SVC_STANDBY`` /
    ``HIGH_VOLTAGE_SVC_STANDBY``, ``LOW_VOLTAGE_REMOTE_CONTROL`` /
    ``HIGH_VOLTAGE_REMOTE_CONTROL`` and ``HVDC_AC_EMULATION_RELEASE`` for the physical checks of
    ``compute_physical_violations`` (see
    each value's own documentation):

    - ``NOT_SIMULATED``: a pre-check (eg graph connectivity) skipped this contingency -- the
      solver was never invoked for it.
    - ``BATCH_UNSUPPORTED``: the batch does not support what this contingency trips (eg a static var
      compensator with a standby automaton), so it was left out of the batch rather than failing all of it.
      ``get_batch_unsupported_reasons()`` says why.
    - ``DIVERGENCE``: the solver was invoked for this contingency but did not converge (it
      reached its iteration limit).
    - ``UNREALISTIC_STATE``: the Newton converged, but the outer loops' realistic-voltage check
      rejected the state. Followed by one ``BUS`` entry per bus outside the band (``value`` its
      voltage, ``limit`` the bound crossed, in kV).
    - ``OUTER_LOOP_FAILED``: an outer loop declared the solve failed.
    - ``SOLVER_FAILED``: the linear solver failed (eg a singular Jacobian).
    - ``ACTIVE_POWER_UNBALANCED``: the row converged, but part of its active power balancing
      went to buses where no unit could take it (the angle reference when no unit able to join
      the slack is left), above ``max_active_power_mismatch_mw``. ``value`` the mismatch (MW),
      ``limit`` the threshold. Its voltages are kept: they are a solution.

)mydelimiter";

const std::string DocContingencyAnalysis::LimitViolation = R"mydelimiter(
    A single limit violation, as detected by
    :class:`~lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP`.

    .. seealso::
        :func:`~lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_violations` /
        :func:`~lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.get_violations_n`, which
        return a list of these per contingency.

)mydelimiter";

const std::string DocContingencyAnalysis::element_type = R"mydelimiter(
    The kind of element this violation is about, as a :class:`ViolationElementType`.

)mydelimiter";

const std::string DocContingencyAnalysis::element_id = R"mydelimiter(
    Which element this violation is about -- the grid-model bus id for ``BUS``; the local (0-based,
    own-type) line / transformer id for ``LINE`` / ``TRAFO``; unused (``-1``) for ``GRID``.

)mydelimiter";

const std::string DocContingencyAnalysis::side = R"mydelimiter(
    ``1`` or ``2`` for a ``LINE`` / ``TRAFO`` violation (which side's current limit was
    violated) and for an ``HVDC`` one (the direction: ``1`` for a flow from side 1 to side 2);
    unused (``0``) for ``BUS`` / ``GRID``.

)mydelimiter";

const std::string DocContingencyAnalysis::violation_type = R"mydelimiter(
    The kind of limit that was violated, as a :class:`LimitViolationType`.

)mydelimiter";

const std::string DocContingencyAnalysis::value = R"mydelimiter(
    The value actually reached (the voltage magnitude or the current, matching
    :attr:`violation_type`; for ``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q`` the voltage,
    in kV, of the bus the pinned generator would regulate; for ``LOW_VOLTAGE_SVC_STANDBY`` /
    ``HIGH_VOLTAGE_SVC_STANDBY`` the voltage, in kV, of the bus the standby SVC regulates; for
    ``LOW_VOLTAGE_REMOTE_CONTROL`` / ``HIGH_VOLTAGE_REMOTE_CONTROL`` the voltage, in kV, of the
    remote controller's own bus; for ``HVDC_AC_EMULATION_RELEASE`` the flow, in MW, the frozen
    line's droop asks for in the direction ``side`` names; for a ``BUS`` ``UNREALISTIC_STATE`` the
    bus' voltage, in kV); unused (``NaN``) for a ``GRID`` entry.

)mydelimiter";

const std::string DocContingencyAnalysis::limit = R"mydelimiter(
    The limit that was violated (for ``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q`` the
    generator's target voltage, for ``LOW_VOLTAGE_SVC_STANDBY`` / ``HIGH_VOLTAGE_SVC_STANDBY``
    the standby automaton's threshold, both in kV of the regulated bus; for
    ``LOW_VOLTAGE_REMOTE_CONTROL`` / ``HIGH_VOLTAGE_REMOTE_CONTROL`` the realistic bound, in kV
    of the controller's own bus; for ``HVDC_AC_EMULATION_RELEASE`` the limit the line is frozen
    at, in MW; for a ``BUS`` ``UNREALISTIC_STATE`` the realistic bound it crossed, in kV); unused
    (``NaN``) for a ``GRID`` entry.

)mydelimiter";

const std::string DocContingencyAnalysis::violation_name = R"mydelimiter(
    The violating element's name -- for ``LINE`` / ``TRAFO``, as set by
    :func:`lightsim2grid.network.LSGrid.set_line_names` /
    :func:`lightsim2grid.network.LSGrid.set_trafo_names`; for ``BUS``, the name of the substation
    the violating bus belongs to (see
    :func:`lightsim2grid.network.LSGrid.set_substation_names` -- there is no per-bus name in
    ``LSGrid``, only per-substation ones). Empty string if names were never set on the grid for
    the relevant kind, or for ``GRID``.

)mydelimiter";

const std::string DocMisc::PandaPowerConverter = R"mydelimiter(
    Converts electrical parameters given in the "pandapower" format (percentages, kA, kW, ...)
    into the per-unit ``r`` / ``x`` / ``h`` (and ``r`` / ``x`` / ``h1`` / ``h2``) representation
    lightsim2grid uses internally -- see :attr:`lightsim2grid.elements.LineInfo.r_pu` and friends
    for that representation.

    This is what :func:`lightsim2grid.network.init_from_pandapower` uses under the hood to build
    the powerlines and transformers of the grid it returns; it is not just illustrative, and is
    not needed if you build (or read) a grid any other way.

    Before calling any of the conversion methods below, :func:`set_sn_mva` and :func:`set_f_hz`
    must both have been called with the grid's base power (MVA) and frequency (Hz): every
    conversion method raises if either is unset, non-finite or not strictly positive.

    .. note::
        Every conversion method reads all of its array arguments together, element by element:
        they must all have the same length (one entry per line / transformer), or the call
        raises.

)mydelimiter";

const std::string DocMisc::set_f_hz = R"mydelimiter(
    Set the grid's frequency (Hz, eg ``50.`` or ``60.``), used by the shunt-admittance (``h``)
    computation of :func:`get_line_param` / :func:`get_line_param_legacy`.

    Must be called (with a finite, strictly positive value) before any conversion method.

)mydelimiter";

const std::string DocMisc::set_sn_mva = R"mydelimiter(
    Set the grid's base power (MVA), used to convert every electrical parameter to the per-unit
    system.

    Must be called (with a finite, strictly positive value) before any conversion method.

)mydelimiter";

const std::string DocMisc::get_line_param_legacy = R"mydelimiter(
    Convert a powerline's electrical parameters from the pandapower format to lightsim2grid's
    per-unit ``r`` / ``x`` / ``h`` -- the legacy variant, for pandapower versions where a line's
    shunt admittance is not split between its two sides (see
    :attr:`lightsim2grid.elements.LineInfo.h_pu` for the split ``h1`` / ``h2`` representation
    used internally): the single ``h`` returned here is used, unsplit, for both sides.

    Every argument is a per-line array (one entry per powerline), read together element by
    element: ``branch_r`` / ``branch_x`` (resistance / reactance, Ohm), ``branch_g`` / ``branch_c``
    (shunt conductance in micro-Siemens per km-equivalent / capacitance in nF-equivalent, already
    aggregated over the line's length), ``branch_from_kv`` / ``branch_to_kv`` (nominal voltage of
    the two end buses, kV).

    Returns a ``(r_pu, x_pu, h_pu)`` tuple of per-line arrays.

    .. seealso::
        :func:`get_line_param` for the non-legacy variant, which returns the shunt admittance
        already split per side.

)mydelimiter";

const std::string DocMisc::get_line_param = R"mydelimiter(
    Convert a powerline's electrical parameters from the pandapower format to lightsim2grid's
    per-unit ``r`` / ``x`` / ``h1`` / ``h2`` (see
    :attr:`lightsim2grid.elements.LineInfo.h_pu`): the non-legacy variant, splitting the shunt
    admittance between the two sides.

    Takes the same arguments as :func:`get_line_param_legacy`. Returns a
    ``(r_pu, x_pu, h1_pu, h2_pu)`` tuple of per-line arrays.

    .. warning::
        As of this version, the split is always a plain 50 / 50 share of the total shunt
        admittance (``h1_pu == h2_pu``, each half the legacy, unsplit ``h``): this converter does
        not yet read an asymmetric per-side split from pandapower. Grids with a genuinely
        asymmetric line (eg imported from pypowsybl / IIDM instead) are not affected, since they
        do not go through this converter.

)mydelimiter";

const std::string DocMisc::get_trafo_param_pp3 = R"mydelimiter(
    Convert a transformer's electrical parameters from the pandapower format to lightsim2grid's
    per-unit ``r`` / ``x`` / ``h``, for the "advanced grid model" transformer parametrization
    introduced in pandapower 3 (``pp_net.trafo`` when the grid was built with pandapower >= 3 and
    originates from a pandapower-3-native file).

    ``tap_step_pct`` / ``tap_pos`` / ``tap_angles`` (tap angle in **radian**) / ``is_tap_hv_side``
    describe the tap changer; ``vn_hv`` / ``vn_lv`` are the nominal voltages of the hv / lv buses
    (kV); ``trafo_vk_percent`` / ``trafo_vkr_percent`` / ``trafo_sn_trafo_mva`` /
    ``trafo_pfe_kw`` / ``trafo_i0_pct`` are the transformer's short-circuit / no-load test values,
    as in pandapower. ``trafo_model_is_t`` selects the equivalent-circuit model (``True`` for the
    "T" model, ``False`` for "pi"). Every argument other than ``trafo_model_is_t`` is a
    per-transformer array, read together element by element.

    Returns a ``(r_pu, x_pu, h_pu)`` tuple of per-transformer arrays (a single, unsplit ``h`` --
    see :func:`get_line_param_legacy` for the equivalent caveat on powerlines).

    .. seealso::
        :func:`get_trafo_param_pp2` for the pre-pandapower-3 transformer parametrization.

)mydelimiter";

const std::string DocMisc::get_trafo_param_pp2 = R"mydelimiter(
    Convert a transformer's electrical parameters from the pandapower format to lightsim2grid's
    per-unit ``r`` / ``x`` / ``h``, for the transformer parametrization used before pandapower 3
    (always the "T" equivalent-circuit model; there is no ``trafo_model_is_t`` argument).

    Takes the same arguments as :func:`get_trafo_param_pp3`, minus ``trafo_model_is_t``. Returns
    the same ``(r_pu, x_pu, h_pu)`` tuple of per-transformer arrays.

)mydelimiter";

const std::string DocMisc::AlgoControl = R"mydelimiter(
    Change-tracking flags for one solver family (AC or DC), read via
    :func:`lightsim2grid.network.LSGrid.get_ac_algo_controler` /
    :func:`lightsim2grid.network.LSGrid.get_dc_algo_controler`.

    A grid modification (eg. disconnecting a line, changing a setpoint) sets one or more of these
    flags; the corresponding solver family reads and resets them the next time it runs a
    powerflow, so it only recomputes / re-stamps what actually changed since its last run (a
    plain change in dimension does not, by itself, imply the sparsity pattern changed, for
    instance). Each flag answers one narrow question about what kind of change happened -- none
    of them say *what* changed, only that *something in that category* did.

    .. warning::
        This is read-only introspection: there is no way to set these flags from Python, and
        nothing in lightsim2grid resets them for you except the solver itself, on its next run of
        the family this instance tracks.

)mydelimiter";

const std::string DocMisc::has_dimension_changed = R"mydelimiter(
    Whether the number of buses (so the size of Ybus / Sbus) changed since the last powerflow of
    this solver family -- eg after a topology change that changes how many buses are in use.

)mydelimiter";

const std::string DocMisc::has_pv_changed = R"mydelimiter(
    Whether the set of PV buses (voltage-regulated, see
    :attr:`lightsim2grid.elements.GenInfo.voltage_regulator_on`) changed since the last powerflow
    of this solver family.

)mydelimiter";

const std::string DocMisc::has_pq_changed = R"mydelimiter(
    Whether the set of PQ buses (fixed reactive setpoint) changed since the last powerflow of
    this solver family -- the complement of :func:`has_pv_changed`.

)mydelimiter";

const std::string DocMisc::has_slack_participate_changed = R"mydelimiter(
    Whether the set of generators participating in the distributed slack (see
    :attr:`lightsim2grid.elements.GenInfo.is_slack`) changed since the last powerflow of this
    solver family.

)mydelimiter";

const std::string DocMisc::need_reset_solver = R"mydelimiter(
    Whether the solver needs a full reset (discarding any cached factorization / matrix) before
    its next powerflow -- set for changes too disruptive to recompute incrementally.

)mydelimiter";

const std::string DocMisc::need_recompute_sbus = R"mydelimiter(
    Whether the bus injection vector (Sbus) needs recomputing before the next powerflow of this
    solver family -- eg a setpoint changed, but not necessarily the grid's topology.

)mydelimiter";

const std::string DocMisc::need_recompute_ybus = R"mydelimiter(
    Whether the admittance matrix (Ybus) needs recomputing before the next powerflow of this
    solver family -- some of its coefficients changed, though not necessarily its sparsity
    pattern (see :func:`ybus_change_sparsity_pattern`).

)mydelimiter";

const std::string DocMisc::ybus_change_sparsity_pattern = R"mydelimiter(
    Whether Ybus's sparsity pattern changed (which non-zero entries it has, not just their
    values) since the last powerflow of this solver family -- eg after a topology change. This is
    a stronger condition than :func:`need_recompute_ybus`: a changed sparsity pattern requires the
    linear solver to redo its symbolic factorization, not just its numeric one.

)mydelimiter";

const std::string DocMisc::has_slack_weight_changed = R"mydelimiter(
    Whether the distributed-slack weight (see
    :attr:`lightsim2grid.elements.GenInfo.slack_weight`) of at least one participating generator
    changed since the last powerflow of this solver family.

)mydelimiter";

const std::string DocMisc::has_v_changed = R"mydelimiter(
    Whether at least one generator's voltage setpoint (see
    :attr:`lightsim2grid.elements.GenInfo.target_vm_pu`) changed since the last powerflow of this
    solver family.

)mydelimiter";

const std::string DocMisc::has_ybus_some_coeffs_zero = R"mydelimiter(
    Whether at least one coefficient of Ybus may have been set to exactly ``0.`` (and Ybus
    re-compressed to drop it) since the last powerflow of this solver family. Some solvers
    (notably the Newton-Raphson family) may need to recompute some cached state when this
    happens, even though it does not by itself change Ybus's sparsity pattern.

)mydelimiter";

const std::string DocMisc::has_one_el_changed_bus = R"mydelimiter(
    Whether at least one element (a generator, a load, one side of a line, ...) changed which bus
    it is connected to -- including being reconnected or disconnected -- since the last powerflow
    of this solver family.

)mydelimiter";

const std::string DocMisc::AlgoConfig = R"mydelimiter(
    Serializable configuration blob for Newton-Raphson algorithm parameters: stores the
    scaling / refactor policy type and every associated parameter (see
    :func:`lightsim2grid.algorithm.NR_SparseLU.get_scaling_policy_type` and friends) as a single
    object.

    Obtain via ``solver.get_config()`` or, going through a
    :class:`~lightsim2grid.lightSimBackend.LightSimBackend`,
    :func:`lightsim2grid.lightSimBackend.LightSimBackend.get_ac_algo_config`.

    .. warning::
        :attr:`int_params` / :attr:`real_params` are plain lists returned **by value**:
        ``config.int_params[0] = ...`` silently does nothing, because it mutates a temporary
        copy, not the object's actual state. You must build the new list and reassign the whole
        attribute (``int_params = new_list; config.int_params = int_params``) for the change to
        take effect.

)mydelimiter";

const std::string DocMisc::int_params = R"mydelimiter(
    Integer parameters, as a plain list -- ``[ScalingPolicyType, RefactorPolicyType, ls_max_iter,
    refactor_every_n]`` -- see :class:`~lightsim2grid.algorithm.AlgoConfig`'s warning about
    reassigning the whole list to mutate it.

)mydelimiter";

const std::string DocMisc::real_params = R"mydelimiter(
    Real-valued parameters, as a plain list -- ``[max_dVa, max_dVm, ls_c, ls_rho, iw_mu_min,
    iw_mu_max]`` -- see :class:`~lightsim2grid.algorithm.AlgoConfig`'s warning about reassigning
    the whole list to mutate it.

)mydelimiter";

// ---------------------------------------------------------------------------
// detailed topology (switches inside each substation)
// ---------------------------------------------------------------------------

const std::string DocIterator::node_id = R"mydelimiter(
    The connectivity node this element stands on in the detailed topology of its substation
    (``int``), or ``-1`` when the grid has no detailed topology or this element is not described
    by it.

    Node ids are LOCAL to the substation (:attr:`sub_id`), 0-based like pypowsybl's, so a node id
    only means something together with the substation id.

)mydelimiter";

const std::string DocIterator::node1_id = R"mydelimiter(
    The connectivity node the side 1 of this element stands on in the detailed topology of its
    substation (``sub1_id``), or ``-1``. See :attr:`~lightsim2grid.elements.LoadInfo.node_id`.

)mydelimiter";

const std::string DocIterator::node2_id = R"mydelimiter(
    The connectivity node the side 2 of this element stands on in the detailed topology of its
    substation (``sub2_id``), or ``-1``. See :attr:`~lightsim2grid.elements.LoadInfo.node_id`.

)mydelimiter";

const std::string DocIterator::sub_nb_nodes = R"mydelimiter(
    Number of connectivity nodes of this substation's detailed topology (``int``, 0 without one).

)mydelimiter";

const std::string DocIterator::sub_nb_switches = R"mydelimiter(
    Number of switches of this substation's detailed topology (``int``, 0 without one).

)mydelimiter";

const std::string DocIterator::sub_nb_busbar_sections = R"mydelimiter(
    Number of busbar sections of this substation's detailed topology (``int``, 0 without one).

)mydelimiter";

const std::string DocIterator::sub_first_node = R"mydelimiter(
    Grid-wide id of this substation's first connectivity node (``int``, -1 without detailed
    topology): node ``k`` of this substation is node ``first_node + k`` in
    :func:`lightsim2grid.network.LSGrid.get_node_bus`.

)mydelimiter";

const std::string DocIterator::sub_first_switch = R"mydelimiter(
    Grid-wide id of this substation's first switch (``int``, -1 without detailed topology): its
    switches are ``first_switch, ..., first_switch + nb_switches - 1`` in
    :func:`lightsim2grid.network.LSGrid.get_switches`.

)mydelimiter";

const std::string DocIterator::sub_first_busbar_section = R"mydelimiter(
    Grid-wide id of this substation's first busbar section (``int``, -1 without detailed
    topology), see :func:`lightsim2grid.network.LSGrid.get_busbar_sections`.

)mydelimiter";

const std::string DocIterator::SwitchContainer = R"mydelimiter(
    Every switch of the grid's detailed topology, iterable by grid-wide id (see
    :func:`lightsim2grid.network.LSGrid.get_switches`). Each element is a
    :class:`lightsim2grid.elements.SwitchInfo`.

    A view over the grid: it holds no data of its own, and cannot be pickled or saved on its
    own -- the switches are part of the grid's substations.

    .. warning::
        Read-only. Operate a switch with :func:`lightsim2grid.network.LSGrid.set_switch_open` or
        :func:`lightsim2grid.network.LSGrid.update_switches`.

)mydelimiter";

const std::string DocIterator::SwitchInfo = R"mydelimiter(
    One switch of the detailed topology, as read from
    :func:`lightsim2grid.network.LSGrid.get_switches`: the substation it belongs to, the two
    connectivity nodes (local to that substation) it joins, its kind and its position.

    Examples
    --------

    .. code-block:: python

        from lightsim2grid.network import init_from_pypowsybl
        grid = init_from_pypowsybl(net, detailed_topology=True)

        for sw in grid.get_switches():
            print(sw.id, sw.name, sw.sub_id, sw.node1, sw.node2, sw.kind, sw.open)

)mydelimiter";

const std::string DocIterator::switch_sub_id = R"mydelimiter(
    The substation (pypowsybl voltage level) this belongs to (``int``).

)mydelimiter";

const std::string DocIterator::switch_local_id = R"mydelimiter(
    Its id inside its substation (``int``): the grid-wide id is
    ``SubstationInfo.first_switch + local_id`` (resp. ``first_busbar_section``).

)mydelimiter";

const std::string DocIterator::switch_node1 = R"mydelimiter(
    The first connectivity node this switch joins (``int``, local to its substation).

)mydelimiter";

const std::string DocIterator::switch_node2 = R"mydelimiter(
    The second connectivity node this switch joins (``int``, local to its substation).

)mydelimiter";

const std::string DocIterator::switch_kind = R"mydelimiter(
    What this switch is, a :class:`lightsim2grid.elements.SwitchKind` (breaker, disconnector,
    load-break switch, or an internal connection -- always closed, cannot be operated).

)mydelimiter";

const std::string DocIterator::switch_open = R"mydelimiter(
    ``True`` if the switch is open (no current flows through it), ``False`` if it is closed.

)mydelimiter";

const std::string DocIterator::switch_retained = R"mydelimiter(
    pypowsybl's ``retained`` flag: whether the switch is kept in the bus-breaker view. Read
    from the source grid and carried along; nothing in lightsim2grid depends on it.

)mydelimiter";

const std::string DocIterator::switch_fictitious = R"mydelimiter(
    pypowsybl's ``fictitious`` flag: a switch of the model only, that stands for no device in
    the substation. Read from the source grid; its position counts like any other's.

)mydelimiter";

const std::string DocIterator::BusbarSectionContainer = R"mydelimiter(
    Every busbar section of the grid's detailed topology, iterable by grid-wide id (see
    :func:`lightsim2grid.network.LSGrid.get_busbar_sections`). Each element is a
    :class:`lightsim2grid.elements.BusbarSectionInfo`. A read-only view over the grid, like
    :class:`lightsim2grid.elements.SwitchContainer`.

)mydelimiter";

const std::string DocIterator::BusbarSectionInfo = R"mydelimiter(
    One busbar section of the detailed topology: the substation it belongs to, the node it
    stands on, and -- given the current switch positions -- the electrical bus it is part of
    (:attr:`bus_id`, ``-1`` when its component is not a bus) and that bus' voltage after a
    powerflow (:attr:`res_v_kv` / :attr:`res_theta_deg`, NaN while disconnected).

)mydelimiter";

const std::string DocIterator::bbs_node = R"mydelimiter(
    The connectivity node this busbar section stands on (``int``, local to its substation).

)mydelimiter";

const std::string DocIterator::bbs_connected = R"mydelimiter(
    ``True`` if the component of the closed-switch graph this section is in is an electrical bus
    (see :func:`lightsim2grid.network.LSGrid.project_switches` for the rule), ``False`` otherwise
    (an isolated section, or one no feeder reaches).

)mydelimiter";

const std::string DocIterator::bbs_bus_id = R"mydelimiter(
    The grid bus (``GridModelBusId``, see :class:`lightsim2grid.network.LSGrid`) this section is
    part of given the current switch positions, or ``-1`` when :attr:`connected` is ``False``.

)mydelimiter";

const std::string DocIterator::SubstationTopology = R"mydelimiter(
    The detailed topology of ONE substation (a pypowsybl voltage level), read-only, from
    :func:`lightsim2grid.network.LSGrid.get_substation_topology`: its connectivity nodes
    (``nb_nodes()``, numbered ``0 .. nb_nodes() - 1`` like pypowsybl's), its busbar sections and
    switches (by LOCAL id; ``bbs_node``, ``sw_node1``, ``sw_node2``, ``sw_kind``, ``is_open``, ...)
    and, given the current switch positions, the electrical bus each node belongs to
    (``node_bus()``: one entry per node, the 1-based local bus or ``-1``, and ``nb_buses()``).

    Meant for debugging one voltage level; the grid-wide views are
    :func:`lightsim2grid.network.LSGrid.get_switches`,
    :func:`lightsim2grid.network.LSGrid.get_busbar_sections` and
    :func:`lightsim2grid.network.LSGrid.get_node_bus`.

)mydelimiter";

const std::string DocIterator::TerminalTarget = R"mydelimiter(
    Where one terminal (an element, or one end of a line, a transformer or an HVDC line) would go for
    some switch positions, from :func:`lightsim2grid.network.LSGrid.preview_switches`, or is asked to go, in
    :func:`lightsim2grid.network.LSGrid.switches_from_buses` (which does not read ``sub_id``): its ``kind``
    (a :class:`lightsim2grid.elements.TerminalKind`), the ``el_id`` of the element, its ``sub_id`` and
    its ``local_bus`` there (1-based, ``-1``: disconnected).

)mydelimiter";

const std::string DocLSGrid::init_detailed_topology = R"mydelimiter(
    Declare the detailed topology (pypowsybl's node-breaker view) of every substation at once,
    from flat arrays. Called by the grid loaders (``init_from_pypowsybl(detailed_topology=True)``);
    only needed by hand for a grid built from scratch.

    The arguments:

    - ``nb_nodes_per_sub`` (``numpy.ndarray`` of int): one entry per substation, how many
      connectivity nodes it has (0 for a substation with nothing to describe). A node is
      numbered ``0 .. nb_nodes - 1`` LOCALLY to its substation.
    - ``bbs_sub``, ``bbs_node`` (``numpy.ndarray`` of int): one entry per busbar section, the
      substation it belongs to and the (local) node it stands on. ``bbs_sub`` must be sorted
      (non-decreasing): the position in these arrays is the busbar section's grid-wide id.
    - ``sw_sub``, ``sw_node1``, ``sw_node2`` (``numpy.ndarray`` of int): one entry per switch, its
      substation and the two (local) nodes it joins. ``sw_sub`` must be sorted too: the position
      is the switch's grid-wide id, what :func:`set_switch_open` / :func:`update_switches` /
      :func:`get_switches` speak.
    - ``sw_kind`` (list of int): one :class:`lightsim2grid.elements.SwitchKind` value per switch.
    - ``sw_open``, ``sw_retained`` (list of bool): the position of each switch (``True`` = open)
      and pypowsybl's ``retained`` flag.
    - ``sw_fictitious`` (list of bool, optional): pypowsybl's ``fictitious`` flag. None is, by default.

    This declares only. Which node each element stands on is given by :func:`set_load_to_node_id`
    and friends, and which bus each element ends up on is the projection
    (:func:`project_switches`), a separate step.

    Raises a ``RuntimeError`` on an inconsistent declaration (a node out of range, a switch joining
    a node to itself, two busbar sections on one node, an open internal connection, unsorted
    substations, ...), leaving the grid untouched.

)mydelimiter";

const std::string DocLSGrid::has_detailed_topology = R"mydelimiter(
    ``True`` if a detailed topology (switches inside each substation) was declared for this grid,
    see :func:`init_detailed_topology`. A grid without one behaves exactly as before.

)mydelimiter";

const std::string DocLSGrid::set_switch_names = R"mydelimiter(
    Set the name of every switch at once, in grid-wide switch order (one string per switch, see
    :func:`get_switches`).

)mydelimiter";

const std::string DocLSGrid::set_busbar_section_names = R"mydelimiter(
    Set the name of every busbar section at once, in grid-wide order (one string per section, see
    :func:`get_busbar_sections`).

)mydelimiter";

const std::string DocLSGrid::set_to_node_id = R"mydelimiter(
    Set, for every element of this kind at once, the connectivity node it stands on in the detailed
    topology of its substation (``-1`` for an element the detailed topology does not describe).
    Node ids are LOCAL to the element's substation, which must have been set first
    (:func:`set_load_to_subid` and friends). For a two-sided element (``set_line_to_node1_id`` /
    ``set_line_to_node2_id``, ...) each side has its own node in its own substation.

    Called by the grid loaders; refuses a node the substation does not have.

)mydelimiter";

const std::string DocLSGrid::project_switches = R"mydelimiter(
    Put every element where the switches say, in the substations that follow them (``NODE_BREAKER``,
    see :func:`get_substation_topology_kind`; the others are left alone).

    For each of these substations, the connected components of the graph made of its nodes and its CLOSED
    switches (internal connections always) are labelled as electrical buses -- pypowsybl's rule
    (powsybl-core ``Networks.isBusValid``): a component is a bus iff it holds at least one busbar
    section and one feeder, or at least one branch end (line, transformer, hvdc converter station)
    and two feeders. Every element on a component that is a bus is (re)connected to that bus;
    every element on a component that is not (an isolated busbar section, a lone line end behind
    an open breaker, a load and a generator with nothing else...) is disconnected. Buses are
    numbered 1-based within the substation, the components holding a busbar section first (in
    busbar-section order), then the rest by lowest node.

    This goes through the same mutators as the topology-vector actions, so the change flags read
    by the solvers and the per-bus element counts follow, and an element already where it should be
    costs nothing.

    The direct mutators (:func:`deactivate_load`, :func:`change_bus_gen`, :func:`update_topo`,
    ...) stay usable on a grid with a detailed topology: they are the escape hatch, and the next
    projection of a substation overwrites them there. :func:`set_switch_open` and
    :func:`update_switches` project only the substations whose switches moved; this projects
    every substation.

    Raises a ``RuntimeError`` on a grid without detailed topology, and when a substation's
    switch positions make more buses than its capacity (``nb_max_busbars``) can hold -- the
    grid loaders size every substation for its true maximum, so this only concerns a grid built
    by hand.

)mydelimiter";

const std::string DocLSGrid::set_projection_discards_same_bus_branches = R"mydelimiter(
    Whether a projection of the switches (:func:`set_switch_open`, :func:`update_switches`,
    :func:`project_switches`) leaves a line or a transformer disconnected when its two ends come out
    on the same bus, as OpenLoadFlow discards such a branch. ``False`` by default.

    Its switches are not touched, so the branch is connected again by the projection that puts its
    ends on two buses. A bus action (:func:`change_bus1_powerline`, :func:`update_topo`, ...) does
    not apply the rule.

    :func:`lightsim2grid.network.init_from_pypowsybl` sets it with ``olf_rules``. It is part of the
    state of the grid (copy, pickle, binary format), and takes effect at the next projection.

)mydelimiter";

const std::string DocLSGrid::set_projection_keeps_main_component = R"mydelimiter(
    Whether a projection of the switches (:func:`set_switch_open`, :func:`update_switches`,
    :func:`project_switches`) that changes something ends with
    ``consider_only_main_component(False)``. ``False`` by default.

    The switches know nothing of the main component. Without this, a projection connects again what
    :func:`consider_only_main_component` disconnected in the substations it visits. With it, the
    grid also remembers the substations where that clean-up disconnected something and projects them
    again, so that a part of the grid comes back when the switch that isolated it is closed. When
    two components are the largest, the one of the angle reference is kept.

    Set it before the first call to :func:`consider_only_main_component`, as
    :func:`lightsim2grid.network.init_from_pypowsybl` does with ``only_main_component``. It is part
    of the state of the grid (copy, pickle, binary format). Each call that moves a switch then
    visits the whole grid: prefer one :func:`update_switches` to many :func:`set_switch_open`.

)mydelimiter";

const std::string DocLSGrid::get_terminals_held_off = R"mydelimiter(
    The ends of elements that follow no switch and that a projection of the switches put off, with
    the other end of their branch or outside the main component: a list of
    (:class:`lightsim2grid.elements.TerminalKind`, id of the element). A later projection puts them
    back when nothing keeps them off any more. An action on such an end takes it out of the list.

    It is part of the state of the grid (copy, pickle, binary format,
    :class:`lightsim2grid.network.GridDelta`), as are :func:`get_droops_suspended`,
    :func:`get_substations_cut_off` and :func:`get_angle_ref_bus_displaced`. All are empty without
    detailed topology.

)mydelimiter";

const std::string DocLSGrid::get_droops_suspended = R"mydelimiter(
    The ids of the HVDC lines whose angle droop a projection of the switches turned off with one of
    their stations. A later projection turns it on again once both stations are connected (see
    :func:`get_terminals_held_off`).

)mydelimiter";

const std::string DocLSGrid::get_substations_cut_off = R"mydelimiter(
    The ids of the substations where the clean-up of the main component disconnected something (see
    :func:`set_projection_keeps_main_component`): the next projection that changes something looks at
    them again (see :func:`get_terminals_held_off`).

)mydelimiter";

const std::string DocLSGrid::get_angle_ref_bus_displaced = R"mydelimiter(
    The angle reference the grid had before its bus was disconnected, ``-1`` for none, and whether
    the user had chosen it (:func:`set_angle_ref_bus`). A later projection of the switches goes back
    to it when that bus is connected again (see :func:`get_terminals_held_off`).

)mydelimiter";

const std::string DocLSGrid::set_switch_open = R"mydelimiter(
    Open (``open=True``) or close (``open=False``) one switch, by grid-wide id (see
    :func:`get_switches`), and project the switches of its substation onto the elements (see
    :func:`project_switches`). Returns ``True`` if the switch actually moved, ``False`` if it
    already was in that position (nothing is done then).

    Raises a ``RuntimeError`` on an internal connection (always closed, cannot be operated) or in a
    ``BUS_BREAKER`` substation (unless it has no other switch, see
    :func:`get_substation_topology_kind`), and an
    ``IndexError`` on a bad id, leaving the grid (switch positions included) untouched.

    Examples
    --------

    .. code-block:: python

        from lightsim2grid.network import init_from_pypowsybl
        grid = init_from_pypowsybl(net, detailed_topology=True)

        coupler_id = [sw.id for sw in grid.get_switches() if sw.name == "S1VL2_COUPLER"][0]
        grid.set_switch_open(coupler_id, True)   # the two sections are now two buses
        V = grid.ac_pf(V0, 10, 1e-8)

)mydelimiter";

const std::string DocLSGrid::update_switches = R"mydelimiter(
    The bulk form of :func:`set_switch_open`, in the style of :func:`update_topo`: both arrays have
    one entry per switch, indexed by grid-wide switch id. Where ``has_changed[k]`` is ``True``,
    switch ``k`` takes the position ``new_open[k]`` (``True`` = open). The substations with a
    switch that actually moved are then projected onto the elements, once each (see
    :func:`project_switches`). Both arrays must have exactly one entry per switch, or this raises.

    A ``BUS_BREAKER`` substation takes the positions of all of its switches, which brings it back to
    ``NODE_BREAKER``, or none (see :func:`get_substation_topology_kind`). When anything is refused, no
    switch moves.

)mydelimiter";

const std::string DocIterator::sub_topology_kind = R"mydelimiter(
    What says on which bus the elements of this substation are: a
    :class:`lightsim2grid.elements.TopologyKind`, see
    :func:`lightsim2grid.network.LSGrid.get_substation_topology_kind`. ``BUS_BREAKER`` on a grid
    without detailed topology.

)mydelimiter";

const std::string DocLSGrid::get_substation_topology_kind = R"mydelimiter(
    What says on which bus the elements of a substation are: a
    :class:`lightsim2grid.elements.TopologyKind`.

    - ``NODE_BREAKER``: its switches. A substation declared with nodes starts so. Disconnecting an
      element there opens its own breakers (see :func:`get_own_breakers`) and reconnecting it closes
      them. A line or a transformer taken as a whole is disconnected by the breakers of its two ends,
      when both have some.
    - ``BUS_BREAKER``: the elements themselves. The only kind of a substation without nodes, and what
      any other action on the buses makes of the substations it touches: an action that names a bus the
      switches do not give (``change_bus_xxx``, :func:`update_topo`), or the disconnection of an element
      with no breaker of its own. No element moves then. The switches are kept, but ignored, and the
      projections skip that substation.

    A switch action is refused on a ``BUS_BREAKER`` substation, unless it sets all of its switches (all
    but the internal connections): the substation is then ``NODE_BREAKER`` again. See
    :func:`set_substation_topology_kind` to go back to the switches as they are.

    Raises a ``RuntimeError`` on a grid without detailed topology.

)mydelimiter";

const std::string DocLSGrid::set_substation_topology_kind = R"mydelimiter(
    Change what says on which bus the elements of a substation are, see
    :func:`get_substation_topology_kind`.

    ``NODE_BREAKER`` brings the substation back to its switches, as they are: the actions made on its
    buses in between are dropped, disconnections included. It is refused for a substation without nodes.
    ``BUS_BREAKER`` takes it off its switches, no element moving.

)mydelimiter";

const std::string DocLSGrid::get_own_breakers = R"mydelimiter(
    The switches (grid-wide ids) that disconnecting this element, or this end of a line, a transformer
    or an HVDC line, opens: the breakers that isolate it and nothing else, whatever the positions of the
    other switches. ``kind`` is a :class:`lightsim2grid.elements.TerminalKind`.

    Empty when it has none, that is when it cannot be isolated by breakers without a busbar section or
    another element: its disconnection is then an action on the buses. A disconnector is never opened.

)mydelimiter";

const std::string DocLSGrid::preview_switches = R"mydelimiter(
    The bus each terminal would get with these switch positions, without changing the grid. Takes
    the arrays of :func:`update_switches` and returns a list of
    :class:`lightsim2grid.elements.TerminalTarget`: every terminal of the substations with a ``True``
    in ``has_changed`` (whether it moves or not), and the far end of their lines, transformers and
    HVDC lines.

    The rules between the two ends of a branch are applied, as a projection applies them. The
    clean-up of :func:`set_projection_keeps_main_component` is not: what is outside the main component
    is listed on the bus its switches give it.

)mydelimiter";

const std::string DocLSGrid::switches_from_buses = R"mydelimiter(
    The way back from :func:`preview_switches`: switch positions that put some elements on the buses
    asked for, without changing the grid. Returns the two arrays :func:`update_switches` takes, so
    that ``grid.update_switches(*grid.switches_from_buses(targets))`` does it.

    - ``targets``: a list of :class:`lightsim2grid.elements.TerminalTarget`, one per terminal to move:
      ``TerminalTarget(kind, el_id, local_bus)``. The bus is local to its substation, from 1, or
      ``-1`` to disconnect it. The other elements of these substations stay with the ones they are
      with now.
    - ``sub_ids``: other substations to find the switches of. One that does not follow them any more
      (``TopologyKind.BUS_BREAKER``) gets the positions of all of its switches, for the buses its
      elements are on: it follows them again once they are given to :func:`update_switches`.
    - ``operable``: one ``bool`` per switch, ``False`` for one that must keep its position. By default
      they can all move, but the internal connections.

    **Buses are groups of elements here.** A bus number only says which elements go together: the
    switches number the buses (busbar sections first), so the one asked as ``2`` may come out as ``1``.
    An element on a bus number no other one has goes alone.

    The switches only decide for their own substation: an element they put on a bus may still be off
    because of the other end of its branch, or outside the main component.

    Few switches move, though not provably the fewest possible. The positions are checked before they are
    returned. Raises a ``RuntimeError`` when there are none, saying why if the request is impossible.

)mydelimiter";

const std::string DocLSGrid::get_switches = R"mydelimiter(
    Every switch of the detailed topology, by grid-wide id: a
    :class:`lightsim2grid.elements.SwitchContainer`, iterable, whose elements are
    :class:`lightsim2grid.elements.SwitchInfo`. Empty on a grid without detailed topology.

)mydelimiter";

const std::string DocLSGrid::get_busbar_sections = R"mydelimiter(
    Every busbar section of the detailed topology, by grid-wide id: a
    :class:`lightsim2grid.elements.BusbarSectionContainer`, iterable, whose elements are
    :class:`lightsim2grid.elements.BusbarSectionInfo` (with the bus each section is part of, and
    its voltage after a powerflow). Empty on a grid without detailed topology.

)mydelimiter";

const std::string DocLSGrid::get_node_bus = R"mydelimiter(
    The grid bus (``GridModelBusId``) of every connectivity node of the detailed topology, by
    grid-wide node id (node ``k`` of substation ``s`` is entry
    ``get_substations()[s].first_node + k``), or ``-1`` for a node in a component that is not a bus
    (see :func:`project_switches`) or in a ``BUS_BREAKER`` substation. Empty on a grid without detailed topology.

)mydelimiter";

const std::string DocLSGrid::get_substation_topology = R"mydelimiter(
    The detailed topology of one substation (a pypowsybl voltage level), read-only: a
    :class:`lightsim2grid.elements.SubstationTopology`. Handy to look at one voltage level
    (its nodes, its switches by local id, which bus each node is on). Raises on a grid without
    detailed topology.

)mydelimiter";


} // namespace ls2g
