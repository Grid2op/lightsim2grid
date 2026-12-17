# Copyright (c) 2020, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

__all__ = ["ContingencyAnalysisCPP", "LimitViolation", "ViolationElementType",
           "LimitViolationType", "ViolationCategory", "PreContingencyResult",
           "ContingencyResult", "OperatorStrategyResult", "SecurityAnalysisResult",
           "StrategyCondition"]

import copy
from dataclasses import dataclass, field
from typing import List, Optional, Tuple
import numpy as np
from collections.abc import Iterable

from lightsim2grid.algorithm import AlgorithmType
from lightsim2grid._batch_defaults import use_default_batch_algorithm
from .lightsim2grid_cpp import (ContingencyAnalysisCPP, LimitViolation,
                                 ViolationElementType, LimitViolationType,
                                 ViolationCategory, StrategyCondition)

try:
    from lightsim2grid.lightSimBackend import LightSimBackend
    __all__.append("ContingencyAnalysis")
    GRID2OP_INSTALLED = True
except ImportError as exc_:  # noqa: F841
    # grid2op is not installed
    GRID2OP_INSTALLED = False


@dataclass
class PreContingencyResult:
    """Limit violations for the pre-contingency ("n", no disconnection) case.

    .. note::
        ``converged`` is always True here: `ContingencyAnalysisCPP.compute` raises a
        ``RuntimeError`` if the pre-contingency powerflow itself does not converge (every
        contingency is solved relative to this base case, so a diverging base case makes the
        whole analysis meaningless).
    """
    converged: bool
    limit_violations: List[LimitViolation]
    #: the PHYSICAL limits this case's solution leaves, when
    #: `ContingencyAnalysis.compute_physical_violations` is on (an empty list otherwise): a
    #: bus needing reactive power its machines do not have (LOW_Q / HIGH_Q), a PQ generator
    #: flagged as pinned at a reactive limit that would regulate again (LOW_VOLTAGE_AT_MIN_Q /
    #: HIGH_VOLTAGE_AT_MAX_Q), an idle SVC flagged as carrying a standby automaton that would
    #: switch it on (LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY), a generator holding a
    #: remote bus from an unrealistic voltage on its own bus (LOW_VOLTAGE_REMOTE_CONTROL /
    #: HIGH_VOLTAGE_REMOTE_CONTROL), an angle-droop hvdc line beyond what its converters can
    #: transmit (HIGH_P), one flagged as frozen at its limit whose droop would ask for less
    #: (HVDC_AC_EMULATION_RELEASE), or a generator the
    #: distributed slack pushed outside its active power limits (LOW_P / HIGH_P). Kept apart from
    #: `limit_violations` because it is a different KIND of statement: every entry here has
    #: `category == ViolationCategory.PHYSICAL` -- a state the grid cannot reach -- or
    #: `ViolationCategory.CONTROL` -- a control the solution does not apply (the release of a
    #: pinned unit, a standby automaton, a saturated droop) -- where `limit_violations`
    #: carries OPERATIONAL limits it can leave (and the SOLVER sentinel of a non-converged
    #: case).
    physical_violations: List[LimitViolation] = field(default_factory=list)
    #: the slack bus (gridmodel id) the contingencies were solved with, the angle reference of
    #: their voltages (see `ContingencyAnalysis.get_angle_ref_bus`)
    angle_ref_bus: int = -1


@dataclass
class ContingencyResult:
    """Limit violations for a single simulated contingency.

    .. note::
        If ``converged`` is False, ``limit_violations`` contains exactly one ``LimitViolation``
        with ``element_type == ViolationElementType.GRID`` and ``violation_type``
        ``LimitViolationType.NOT_SIMULATED`` (a pre-check skipped this contingency, eg it splits
        the grid, without ever invoking the solver), ``LimitViolationType.BATCH_UNSUPPORTED`` (the batch
        does not support what it trips, see ``batch_unsupported_reason``) or
        ``LimitViolationType.DIVERGENCE`` (the solver ran but did not converge),
        ``LimitViolationType.UNREALISTIC_STATE`` (the outer loops' realistic-voltage check rejected
        the state, followed by one ``BUS`` entry per bus outside the band),
        ``LimitViolationType.OUTER_LOOP_FAILED`` or ``LimitViolationType.SOLVER_FAILED``.
    """
    element_ids: List[int]  #: branch ids (lines then trafos) disconnected by this contingency
    element_names: List[str]  #: names (`env.name_line`) of the elements disconnected by this contingency
    contingency_name: Optional[str]  #: user-supplied name, see `add_single_contingency`
    converged: bool
    limit_violations: List[LimitViolation]
    #: see `PreContingencyResult.physical_violations`
    physical_violations: List[LimitViolation] = field(default_factory=list)
    #: the shunts, loads and generators this contingency trips (see `add_contingency`)
    shunt_ids: List[int] = field(default_factory=list)
    load_ids: List[int] = field(default_factory=list)
    gen_ids: List[int] = field(default_factory=list)
    #: the static generators it trips
    sgen_ids: List[int] = field(default_factory=list)
    #: the storage units it trips
    storage_ids: List[int] = field(default_factory=list)
    #: the static var compensators it trips
    svc_ids: List[int] = field(default_factory=list)
    #: the hvdc lines it trips
    hvdc_ids: List[int] = field(default_factory=list)
    #: why the batch could not solve this contingency (empty if it could), see
    #: `ContingencyAnalysis.get_batch_unsupported_reasons`
    batch_unsupported_reason: str = ""
    #: the bus (gridmodel id) the angles of this contingency are measured from, -1 if it has no
    #: converged solution. Another bus than `PreContingencyResult.angle_ref_bus` for a
    #: contingency that strands that reference and that `batch_unsupported_fallback` solved on
    #: its main component (see `ContingencyAnalysis.get_row_angle_ref_bus`)
    angle_ref_bus: int = -1


@dataclass
class OperatorStrategyResult:
    """Limit violations after a remedial action applied to a contingency (a "strategy", see
    `ContingencyAnalysis.add_strategy`), modeled after pypowsybl's operator strategy result.

    .. note::
        ``simulated`` is False for a strategy compute() left out (``skip_reason`` says why: the
        `strategy_condition` did not call for it, or what it trips is not supported yet); its
        ``limit_violations`` are then empty and ``converged`` is False. A simulated strategy that
        did not converge has one ``GRID`` entry in ``limit_violations``, as a
        `ContingencyResult`: so does one whose action the batch does not support yet, with a
        ``batch_unsupported_reason``.
    """
    #: the strategy's index, in the order `add_strategy` registered them
    strategy_index: int
    #: user-supplied name, see `add_strategy`
    strategy_name: Optional[str]
    #: the index of its contingency in `SecurityAnalysisResult.post_contingency_results`
    contingency_index: int
    #: the user-supplied name of its contingency, see `add_single_contingency`
    contingency_name: Optional[str]
    #: the index of its action in `set_remedial_actions`
    action_id: int
    simulated: bool
    converged: bool
    limit_violations: List[LimitViolation]
    #: see `PreContingencyResult.physical_violations`
    physical_violations: List[LimitViolation] = field(default_factory=list)
    #: why it was not simulated, empty if it was
    skip_reason: str = ""
    #: why the batch could not solve it (empty if it could)
    batch_unsupported_reason: str = ""


@dataclass
class SecurityAnalysisResult:
    """Result of `ContingencyAnalysis.run` / `run_ac` / `run_dc`, modeled after pypowsybl's
    security analysis result."""
    pre_contingency_result: PreContingencyResult
    post_contingency_results: List[ContingencyResult]
    #: one per strategy, in the order `add_strategy` registered them (empty without any)
    operator_strategy_results: List[OperatorStrategyResult] = field(default_factory=list)


class ContingencyAnalysis(object):
    """
    This class allows to perform a "security analysis" from a given grid state.

    For now, you cannot change the grid state, and it only computes the security analysis with 
    current flows at origin of powerlines.
    
    Feel free to post a feature request if you want to extend it.

    This class is used in 4 phases:
    
    0) you create it from a grid2op environment (the grid topology will not be modified from this environment)
    1) you add some contingencies to simulate
    2) you start the simulation
    3) you read back the results
    
    
    Examples
    --------
    An example is given here
    
    .. code-block:: python

        import grid2op
        from lightsim2grid import ContingencyAnalysis
        from lightsim2grid import LightSimBackend
        env_name = ...
        env = grid2op.make(env_name, backend=LightSimBackend())

        0) you create
        contingency_analysis = ContingencyAnalysis(env)
        
        1) you add some contingencies to simulate
        contingency_analysis.add_multiple_contingencies(...) # or contingency_analysis.add_single_contingency(...)
        
        2) you start the simulation (done automatically)
        3) you read back the results
        res_p, res_a, res_v = contingency_analysis.get_flows()

        # in this results, then
        # res_a[row_id] will be the flows, on all powerline corresponding to the `row_id` contingency.
        # you can retrieve it with `contingency_analysis.contingency_order[row_id]`

    Notes
    ------

    Sometimes, the behaviour might differ from grid2op. For example, if simulating a contingency
    leads to a non connected grid, then this function will return "Nan" for the flows and 0. for
    the voltages.

    In grid2op, it would be, in this case, 0. for the flows and 0. for the voltages.

    A contingency here disconnects elements; to change the parameters of some branches
    instead (``set_line_parameters`` / ``set_trafo_parameters``), together with line or
    trafo contingencies, see :class:`lightsim2grid.scenarioSweep.ScenarioSweep` and
    :ref:`sweep_branch_parameters_contingencies`.

    By default, a contingency that splits the grid in multiple connected components is not
    simulated (its voltages are left at 0.). If you set the `handle_disconnected_grid` attribute
    to ``True``, such contingencies are instead simulated on their largest connected component:
    the buses of the other component(s) are "masked" and their voltage is reported as 0. This is
    done without triggering any extra matrix re-factorization (the symbolic factorization of the
    solver is reused). It is supported by the Newton-Raphson family (AC) and by the DC solver; a
    non Newton-Raphson AC algorithm (*eg* Gauss-Seidel or Fast-Decoupled) is rejected.

    """
    STR_TYPES = (str, np.str_)  # np.str deprecated in numpy 1.20 and earlier versions not supported anyway
        
    def __init__(self, grid2op_env, compute_limit_violations: bool = False):
        if not GRID2OP_INSTALLED:
            raise RuntimeError("Impossible to use the python wrapper `ContingencyAnalysis` "
                               "when grid2op is not installed. Please fall back to the "
                               "c++ version (available in python) with:\n"
                               "\tfrom lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP\n"
                               "and refer to the appropriate documentation.")
        from grid2op.Environment import Environment # type: ignore
        self.__is_closed = False
        if isinstance(grid2op_env, Environment):    
            if not isinstance(grid2op_env.backend, LightSimBackend):
                raise RuntimeError("This class only works with LightSimBackend")
            self._ls_backend = grid2op_env.backend.copy()
        elif isinstance(grid2op_env, LightSimBackend):
            if hasattr(grid2op_env, "_is_loaded") and not grid2op_env._is_loaded:
                raise RuntimeError("Impossible to init a `ContingencyAnalysis` "
                                   "with a backend that has not been initialized.")
            self._ls_backend = grid2op_env.copy()
        else:
            raise RuntimeError("`ContingencyAnalysis` can only be created "
                               "with a grid2op `Environment` or a `LightSimBackend`")
        self.computer = ContingencyAnalysisCPP(self._ls_backend._grid, bool(compute_limit_violations))
        self._contingency_order = {}  # key: contingency (as tuple), value: order in which it is entered
        self.__name_line_to_id = None  # powerline name -> id, see _name_line_to_id
        self._all_contingencies = []
        self._contingency_names = {}  # key: contingency (as tuple), value: user-supplied name (or None)
        self._remedial_actions = []  # what set_remedial_actions was given, see there
        self._strategies = []  # (contingency key, action id, name), in the order add_strategy registered them
        self._strategy_keys = set()  # the (contingency key, action id) of each: add_strategy's duplicate check
        self.__computed = False
        self._vs = None
        self._ampss = None
        self._mws = None

        self.available_default_algorithms = self.computer.available_default_algorithms()
        # the faster KLU if available, the grid's own algorithm if it runs outer loops
        use_default_batch_algorithm(self.computer, self._ls_backend._grid)

    @property
    def all_contingencies(self):
        return copy.deepcopy(self._all_contingencies)

    @all_contingencies.setter
    def all_contingencies(self, val):
        raise RuntimeError("Impossible to add new topologies like this. Please use `add_single_contingency` "
                           "or `add_multiple_contingencies`.")

    @property
    def init_from_n_powerflow(self):
        """Whether to initialize the complex voltages of each contingency with the results
        of a "n" powerflow (a powerflow without any line disconnection) instead of a flat
        start. Default: ``False``. With an ``NROuter_*`` algorithm, each contingency's outer
        loops also start from where the "n" ones ended (frozen buses, taps, sections, the
        targets ``DistributedSlack`` moved), not from the grid. Must be set before the computation actually runs (eg
        before ``get_flows`` / ``compute_V`` / ``run`` are called); it has no effect on a
        contingency that has already been solved.
        """
        return self.computer.init_from_n_powerflow

    @init_from_n_powerflow.setter
    def init_from_n_powerflow(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `init_from_n_powerflow` attribute must be a boolean.")
        self.computer.init_from_n_powerflow = bool(val)

    @property
    def keep_vinit_at_group_controlled_buses(self):
        """Whether the buses a voltage-control group regulates (regulated from elsewhere, by
        an SVC, or by several controllers at least one of which is remote) keep the magnitude
        of the starting voltage instead of being set to their set-point before each solve.
        The solution is the same; with ``MaxVoltageChange`` damping it can be reached in far
        fewer iterations. Defaults to the grid's own setting (see
        :func:`lightsim2grid.lightsim2grid_cpp.LSGrid.set_keep_vinit_at_group_controlled_buses`),
        ``False`` unless set there.
        """
        return self.computer.keep_vinit_at_group_controlled_buses

    @keep_vinit_at_group_controlled_buses.setter
    def keep_vinit_at_group_controlled_buses(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `keep_vinit_at_group_controlled_buses` attribute must be a boolean.")
        self.computer.keep_vinit_at_group_controlled_buses = bool(val)

    @property
    def uniform_voltage_start(self):
        """Whether the Newton-Raphson starts the buses whose magnitude is held (PV buses, the
        slack) from the voltage passed to compute() rather than from their targets, as
        OpenLoadFlow's uniform start does, in the "n" solve and in every row starting from that
        voltage (not in a row starting from a solved state). The solution is the same. Defaults
        to the grid's own setting (see
        :func:`lightsim2grid.lightsim2grid_cpp.LSGrid.set_uniform_voltage_start`), ``False``
        unless set there.
        """
        return self.computer.uniform_voltage_start

    @uniform_voltage_start.setter
    def uniform_voltage_start(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `uniform_voltage_start` attribute must be a boolean.")
        self.computer.uniform_voltage_start = bool(val)

    @property
    def handle_disconnected_grid(self):
        """Whether a contingency that splits the grid into several connected components is
        simulated on its largest component instead of being skipped. Default: ``False``,
        meaning such a contingency is not simulated at all (its voltages are left at 0., see
        the class-level note above). When ``True``, the buses of the other component(s) are
        "masked" (their voltage reported as 0.) and the largest component is solved normally,
        without triggering any extra matrix re-factorization. Supported by the Newton-Raphson
        family (AC) and by the DC solver; a non Newton-Raphson AC algorithm (*eg* Gauss-Seidel
        or Fast-Decoupled) is rejected.

        Every contingency is then solved with one angle reference, chosen once (see
        :func:`get_angle_ref_bus`): the one the user set on the grid (``LSGrid.set_angle_ref_bus``),
        or else the bus the fewest contingencies strand, the grid's own angle reference first. A
        contingency that strands it is not simulated (``NOT_SIMULATED``), unless
        :attr:`batch_unsupported_fallback` solves it one at a time, with another reference (see
        :func:`get_row_angle_ref_bus`). This need not be the bus a one-off ``ac_pf`` takes: the
        angles then agree with it up to a rotation (see :func:`get_angle_ref_bus`).
        """
        return self.computer.handle_disconnected_grid

    @handle_disconnected_grid.setter
    def handle_disconnected_grid(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `handle_disconnected_grid` attribute must be a boolean.")
        val = bool(val)
        if val != self.computer.handle_disconnected_grid:
            # the results kept by get_flows / run were computed with the other value
            self.clear(with_contlist=False)
        self.computer.handle_disconnected_grid = val

    @property
    def batch_unsupported_fallback(self):
        """Whether the contingencies the batch does not support (see :func:`get_batch_unsupported_reasons`)
        are solved after it, one at a time, with ``ac_pf`` on a private copy of the grid (the
        contingency's elements deactivated, the same algorithm, outer loops and parameters). They
        then get results as the other contingencies do, and keep their ``batch_unsupported_reason``.
        With :attr:`handle_disconnected_grid` (AC), so are the contingencies that strand the
        batch's reference slack, the reference forced on the grid or not: each is solved on its
        main component, which ``LSGrid.consider_only_main_component`` gives another reference
        (the bus the grid's selection rule picks there). Its angles are measured from that
        bus, which :func:`get_row_angle_ref_bus` (and each result's ``angle_ref_bus``) gives.
        Sequential and as slow as one powerflow per such contingency. Default: ``False``. See
        ``ContingencyAnalysisCPP.batch_unsupported_fallback``.
        """
        return self.computer.batch_unsupported_fallback

    @batch_unsupported_fallback.setter
    def batch_unsupported_fallback(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `batch_unsupported_fallback` attribute must be a boolean.")
        val = bool(val)
        if val != self.computer.batch_unsupported_fallback:
            # the results kept by get_flows / run were computed with the other value
            self.clear(with_contlist=False)
        self.computer.batch_unsupported_fallback = val

    @property
    def prebalance_active_power(self):
        """Whether the active power a contingency loses (the elements of the island it cuts
        off, simulated with :attr:`handle_disconnected_grid`) is first shared on the remaining
        units of the distributed slack as OpenLoadFlow's ``DistributedSlack`` outer loop does:
        proportionally to their weight, each one clamped to its ``[min_p, max_p]`` and never
        crossing 0 MW, a clamped unit leaving the pool (and that contingency's distributed
        slack), the powerflow then
        only sharing what is left (the change in the losses) on the units that can still move.
        Default: ``False``. Needs ``LSGrid.set_gen_p_limits`` / ``set_storage_p_limits`` to
        clamp anything. Same as ``LSGrid.consider_only_main_component(prebalance_active_power=True)``,
        contingency by contingency. Needs an algorithm with a distributed slack: ``compute``
        refuses it with a single-slack one (``NRSing_*``, Gauss-Seidel). With outer loops
        (``NROuter_*``), the ``DistributedSlack`` loop shares the loss itself before the
        contingency's first solve, from the targets in force (those of the "n" solve with
        :attr:`init_from_n_powerflow`), and what is left afterwards from those same targets (the
        result is the whole imbalance shared at once), as OpenLoadFlow's security analysis does.
        """
        return self.computer.prebalance_active_power

    @prebalance_active_power.setter
    def prebalance_active_power(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `prebalance_active_power` attribute must be a boolean.")
        val = bool(val)
        if val != self.computer.prebalance_active_power:
            # the results kept by get_flows / run were computed with the other value
            self.clear(with_contlist=False)
        self.computer.prebalance_active_power = val

    @property
    def compute_limit_violations(self):
        """Whether limit violations are computed inline, per contingency, during `run` /
        `run_ac` / `run_dc` (see also `get_violations` on the underlying `computer`). Default:
        false. Computing violations means an extra per-element current / voltage check in
        every contingency's solve, so leave this off if you only need `get_flows`. Can only be
        set at construction time (`ContingencyAnalysis(env, compute_limit_violations=True)`) or
        via this setter; changing it clears any previously-computed results.
        """
        return self.computer.compute_limit_violations

    @compute_limit_violations.setter
    def compute_limit_violations(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `compute_limit_violations` attribute must be a boolean.")
        val = bool(val)
        if val == self.computer.compute_limit_violations:
            return  # no-op, matches the C++ side (which also no-ops and does not clear)
        self.computer.compute_limit_violations = val  # this clears the C++-side results / contingencies
        self.clear()  # keep the python-side bookkeeping (contingency order / names) in sync

    @property
    def violation_threshold(self):
        """Threshold (a ``float`` in ``]0., 1.]``, default ``1.0``) applied to every
        limit-violation check performed when `compute_limit_violations` is `True`. It is the
        fraction of the usable range that is still considered acceptable, so lowering it
        makes every check stricter (more violations reported, never fewer).

        Each of the three checks owns one interval, running from a "healthy" anchor to the
        limit that can be violated, and the threshold moves that limit towards its anchor --
        a linear interpolation, identical for all three::

            effective_limit = threshold * limit + (1 - threshold) * anchor

        ==============  ========  =========  ===============================================
        check           anchor    limit      violates when
        ==============  ========  =========  ===============================================
        CURRENT         0         limit_a    ``value > threshold * limit_a``
        LOW_VOLTAGE     vn_kv     vmin_kv    ``v < threshold * vmin + (1 - threshold) * vn``
        HIGH_VOLTAGE    vn_kv     vmax_kv    ``v > threshold * vmax + (1 - threshold) * vn``
        ==============  ========  =========  ===============================================

        A line's usable range really is ``[0, limit_a]``, so its anchor is ``0`` and the rule
        reduces to scaling the limit. A voltage bound has no such natural "zero" end, so the
        bus nominal voltage is used instead (operating limits are conventionally expressed as
        +/- x% of it), **clamped into** ``[vmin_kv, vmax_kv]`` for the rare real-world band
        that does not bracket it. Either way each acceptable interval keeps a width of exactly
        ``threshold`` times its original one.

        Anchoring both voltage checks on ``vn_kv`` -- rather than on each other -- keeps them
        **independent**: the ``LOW_VOLTAGE`` verdict depends on ``vmin_kv``, ``vn_kv`` and the
        threshold alone, so setting ``vmax_kv`` (or leaving it at ``NaN``) can never change
        it, and vice versa. The two effective bounds also converge towards ``vn_kv`` from
        their own side and can never cross, so no bus is ever both too low and too high.

        A bus with inconsistent limits (``vmin_kv > vmax_kv``) raises a ``RuntimeError``
        rather than being reported as an arbitrary one of the two types. The
        reported ``value`` / ``limit`` are never rescaled by the threshold; only the test
        deciding whether to report is shifted.

        On top of the effective limit, a value must clear the relative margin
        `violation_rel_tol` (default ``1e-9``) to be reported, so a value on its limit up to
        rounding is not a violation.

        The default ``1.0`` reproduces the previous, threshold-less behaviour. Like
        `nb_thread` / `handle_disconnected_grid`, this is a plain runtime knob: it only
        affects the next `run` / `run_ac` / `run_dc`. *Lowering* it invalidates any
        already-computed results (the registered contingencies are kept, so it is enough to
        run again); *raising* it back up does not.
        """
        return self.computer.violation_threshold

    @violation_threshold.setter
    def violation_threshold(self, val):
        try:
            val = float(val)
        except (TypeError, ValueError):
            raise ValueError("The `violation_threshold` attribute must be a real number.")
        if not (0. < val <= 1.):
            raise ValueError("The `violation_threshold` attribute must be in the range "
                             f"]0., 1.] (got {val}).")
        if val < self.computer.violation_threshold:
            # mirrors the c++-side `set_violation_threshold`, which calls
            # `clear_results_only()` when the threshold is tightened (results computed under
            # the previous, looser threshold would silently under-report). Without resetting
            # the python-side cache too, `self.__computed` would stay True while the c++-side
            # results are gone, and the next `run()` would skip recomputing and then index
            # empty result arrays. Keep the registered contingencies (with_contlist=False).
            self.clear(with_contlist=False)
        self.computer.violation_threshold = val

    @property
    def violation_rel_tol(self):
        """Relative tolerance (a ``float`` in ``[0., 1.[``, default ``1e-9``) of every
        limit-violation check performed when `compute_limit_violations` is `True`: a value
        is reported only when it is beyond its effective limit (see `violation_threshold`)
        by more than this fraction of that limit::

            CURRENT        value > threshold * limit_a * (1 + violation_rel_tol)
            LOW_VOLTAGE    v     < low_eff  * (1 - violation_rel_tol)
            HIGH_VOLTAGE   v     > high_eff * (1 + violation_rel_tol)

        It is there for the values that sit ON their limit by construction, typically a bus
        a generator regulates exactly at its ``vmax``: a solve leaves such a value a few ulps
        on either side of the limit, and with a bare ``>`` the last bit of rounding decided
        whether it was reported (the one-contingency-at-a-time solve, the batch and
        gpusim2grid disagreed). ``1e-9`` is about 0.4 mV on a 400 kV bus. ``0.`` gives the
        bare strict comparisons. The reported ``value`` / ``limit`` are unaffected.

        Like `violation_threshold`, it only affects the next `run` / `run_ac` / `run_dc`;
        changing it (either way) invalidates any already-computed results, the registered
        contingencies being kept.
        """
        return self.computer.violation_rel_tol

    @violation_rel_tol.setter
    def violation_rel_tol(self, val):
        try:
            val = float(val)
        except (TypeError, ValueError):
            raise ValueError("The `violation_rel_tol` attribute must be a real number.")
        if not (0. <= val < 1.):
            raise ValueError("The `violation_rel_tol` attribute must be in the range "
                             f"[0., 1.[ (got {val}).")
        if val != self.computer.violation_rel_tol:
            # the c++ side clears its results on any change (a larger tolerance drops
            # recorded violations as surely as a smaller one adds some)
            self.clear(with_contlist=False)
        self.computer.violation_rel_tol = val

    def set_violation_increase_thresholds(self,
                                          flow_prop=-np.inf,
                                          flow_abs=-np.inf,
                                          high_voltage_prop=-np.inf,
                                          high_voltage_abs=-np.inf,
                                          low_voltage_prop=-np.inf,
                                          low_voltage_abs=-np.inf):
        """Leave out of the violations of a contingency the ones the base case ("n") already has, unless
        the contingency makes them worse by more than a margin. It takes six thresholds, two per kind of
        violation: a relative one (``_prop``, a fraction of the value in n) and an absolute one
        (``_abs``, kA for ``flow_abs``, kV for the voltages). The smaller of the two margins is used.
        A violation the base case also has is reported only when::

            CURRENT        value > value_n + min(flow_abs, flow_prop * value_n)
            HIGH_VOLTAGE   value > value_n + min(high_voltage_abs, high_voltage_prop * value_n)
            LOW_VOLTAGE    value < value_n - min(low_voltage_abs, low_voltage_prop * value_n)

        "Also has" means the same kind of violation, on the same element and the same side. A
        violation the base case does not have is always reported, and so are the entries of a contingency
        that has no solution.

        Each threshold defaults to ``-inf``: every violation is reported, whatever its value in n. A
        call sets the six of them, so an argument left out goes back to that default (and a call
        without argument removes the filter). The two thresholds of a kind go together, giving only
        one raises an error: pass ``inf`` for the other to ignore it. With both at ``inf``, a
        violation the base case has is never reported. With both at ``0.``, it is reported as soon as
        it is worse, which solver rounding is enough to cause: prefer a small value such as ``1e-6``.

        Only used when `compute_limit_violations` is ``True``. `get_violations_n` always lists the
        whole base case. Changing a threshold drops the results already computed, what was
        registered is kept.

        .. versionadded:: 1.3.2

        Examples
        --------

        Report the currents at least 10% above their value in n, and the voltages at least
        0.5 kV or 1% further from their limit than in n:

        .. code-block:: python

            obj.set_violation_increase_thresholds(flow_prop=0.1, flow_abs=np.inf,
                                                  high_voltage_prop=0.01, high_voltage_abs=0.5,
                                                  low_voltage_prop=0.01, low_voltage_abs=0.5)
        """
        before = self.computer.get_violation_increase_thresholds()
        self.computer.set_violation_increase_thresholds(flow_prop=flow_prop,
                                                        flow_abs=flow_abs,
                                                        high_voltage_prop=high_voltage_prop,
                                                        high_voltage_abs=high_voltage_abs,
                                                        low_voltage_prop=low_voltage_prop,
                                                        low_voltage_abs=low_voltage_abs)
        if self.computer.get_violation_increase_thresholds() != before:
            # the C++ side dropped its results
            self.clear(with_contlist=False)

    def get_violation_increase_thresholds(self):
        """The thresholds set by :func:`set_violation_increase_thresholds`, as a dictionary with
        the names of its arguments."""
        return self.computer.get_violation_increase_thresholds()

    @property
    def compute_physical_violations(self):
        """Whether every converged contingency reports the PHYSICAL limits its solution
        leaves -- a state the grid cannot reach at all, as opposed to the operational limits
        `compute_limit_violations` reports (a voltage band, a thermal rating: states the grid
        does reach and should not sit in). Default: ``False``. See
        :func:`get_physical_violations` and `ContingencyResult.physical_violations`.

        Each check is a condition a PowSyBl OpenLoadFlow outer loop acts on, and none
        enforced here (nothing is switched PV -> PQ or back, no droop is clamped, no machine
        leaves the slack distribution, no contingency is re-solved):

        * the **reactive capability** of every bus whose voltage is held by machines
          (``LOW_Q`` / ``HIGH_Q`` on the ``BUS``): did it need more reactive power than the
          **sum** of what its voltage-regulating generators, storage units, hvdc converter
          stations and voltage-mode SVCs can produce? Per bus, not per machine -- the split between the
          machines of one bus is a sharing convention rather than something the solver
          decides. OpenLoadFlow's ``ReactiveLimits``.
        * the **release** of every PQ generator flagged as pinned at a reactive limit
          (``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q`` on the ``GENERATOR``, see
          :func:`lightsim2grid.network.LSGrid.set_gen_can_be_pv`): does the bus it would
          regulate sit below its target while the machine absorbs all it can (or above it
          while it produces all it can)? The other direction, PQ -> PV, of the same
          ``ReactiveLimits`` loop. ``value`` and ``limit`` in kV, compared with
          :attr:`physical_violation_tol_vm_pu`. A grid with no flagged generator reports
          nothing here.
        * the **switch on** of every idle SVC flagged as carrying a standby automaton
          (``LOW_VOLTAGE_SVC_STANDBY`` / ``HIGH_VOLTAGE_SVC_STANDBY`` on the ``SVC``, see
          :func:`lightsim2grid.network.LSGrid.set_svc_standby`): does the bus it regulates
          sit outside the automaton's voltage thresholds? OpenLoadFlow's
          ``MonitoringVoltageOuterLoop``. ``value`` and ``limit`` in kV, compared with
          :attr:`physical_violation_tol_vm_pu`. A grid with no flagged SVC reports nothing
          here.
        * the **own bus** of every generator regulating a remote bus
          (``LOW_VOLTAGE_REMOTE_CONTROL`` / ``HIGH_VOLTAGE_REMOTE_CONTROL`` on the
          ``GENERATOR``): does holding the remote target take it outside the realistic range
          of the ``ReactiveLimits`` loop (the grid's, or one with its default parameters when
          the grid runs none, as for the reactive capability above)? OpenLoadFlow's
          ``ReactiveLimits``, in its robust remote voltage control mode. ``value`` and
          ``limit`` in kV, compared with :attr:`physical_violation_tol_vm_pu`.
        * the **active power** of every angle-droop ("AC emulation") hvdc line still in the
          linear regime (``HIGH_P`` on the ``HVDC``): did ``p0 + k.(theta1 - theta2)`` leave
          ``pmax_1to2_mw`` / ``pmax_2to1_mw``? OpenLoadFlow's ``HvdcAcEmulationLimits``.
        * the **release** of every angle-droop hvdc line flagged as frozen at its active
          power limit (``HVDC_AC_EMULATION_RELEASE`` on the ``HVDC``, see
          :func:`lightsim2grid.network.LSGrid.set_hvdc_ac_emulation_frozen`): would its droop
          ask for less than that limit? The other half of the same ``HvdcAcEmulationLimits``
          loop. ``side`` the direction it is frozen in, ``value`` and ``limit`` in MW.
        * the **active power** of every generator and every storage unit carrying the
          **distributed slack** (``LOW_P`` / ``HIGH_P`` on the ``GENERATOR`` /
          ``STORAGE``): the slack is solved inside the
          Jacobian by fixed participation factors that know nothing about limits, so
          ``target_p + its share of the imbalance`` can land beyond ``min_p_mw`` /
          ``max_p_mw``. Per machine, unlike the reactive check: the active split is not a
          convention, it is the participation factors the caller chose. Needs those limits,
          which are optional (:func:`lightsim2grid.network.LSGrid.set_gen_p_limits` /
          :func:`lightsim2grid.network.LSGrid.set_storage_p_limits`); a grid without them
          reports nothing here. A storage unit's are read -- and its violation reported --
          in the *generator* convention, unlike its ``target_p_mw``. OpenLoadFlow's
          ``DistributedSlack``.

        Independent of `compute_limit_violations`: either can be on without the other (though
        `run` still requires `compute_limit_violations`, and fills `physical_violations` only
        when this one is on too). The active-power checks (the hvdc ones and the slack one) work
        in DC; the reactive one and the voltage ones need an AC algorithm that publishes its per-bus mismatch (every
        built-in AC algorithm does) and `run` / `compute_V` raise for one that does not.
        Changing this flag invalidates any computed result but keeps the registered
        contingencies.
        """
        return self.computer.compute_physical_violations

    @compute_physical_violations.setter
    def compute_physical_violations(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `compute_physical_violations` attribute must be a boolean.")
        val = bool(val)
        if val == self.computer.compute_physical_violations:
            return  # no-op, matches the C++ side (which also no-ops and does not clear)
        # unlike `compute_limit_violations`, the C++ setter keeps the registered
        # contingencies: it drops this batch's base case and results only. So the python-side
        # contingency bookkeeping is kept too (with_contlist=False).
        self.computer.compute_physical_violations = val
        self.clear(with_contlist=False)

    @property
    def physical_violation_tol_mva(self):
        """Absolute slack on every comparison :attr:`compute_physical_violations` makes, so
        that an element resting exactly on its limit is not reported over solver noise: a
        violation needs ``value > limit + tol`` (or ``value < limit - tol`` for ``LOW_Q`` and
        ``HVDC_AC_EMULATION_RELEASE``).
        Default: ``1e-4``. In MVA -- one noise floor for both halves, MW and MVAr being the
        same scale.

        Unlike :attr:`violation_threshold` -- a fraction, and one that only invalidates
        results when it is *lowered* -- this is an absolute tolerance, and any change to it
        invalidates the computed results (in either direction: a smaller one reports
        violations the recorded results do not contain, a larger one leaves recorded ones
        that should no longer be reported). The registered contingencies are kept.
        """
        return self.computer.physical_violation_tol_mva

    @physical_violation_tol_mva.setter
    def physical_violation_tol_mva(self, val):
        try:
            val = float(val)
        except (TypeError, ValueError):
            raise ValueError("The `physical_violation_tol_mva` attribute must be a real number.")
        if val == self.computer.physical_violation_tol_mva:
            return
        self.computer.physical_violation_tol_mva = val  # validates, and drops base case + results
        self.clear(with_contlist=False)

    @property
    def physical_violation_tol_vm_pu(self):
        """The same as :attr:`physical_violation_tol_mva`, in pu, for the comparisons
        :attr:`compute_physical_violations` makes on a voltage: the PQ -> PV release check
        reports a flagged PQ generator (``LSGrid.set_gen_can_be_pv``) whose regulated bus
        is below (at ``min_q``) or above (at ``max_q``) its target by more than this
        (``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q``), and the standby SVC check a
        flagged idle SVC (``LSGrid.set_svc_standby``) whose regulated bus is outside its
        automaton's thresholds by more than this (``LOW_VOLTAGE_SVC_STANDBY`` /
        ``HIGH_VOLTAGE_SVC_STANDBY``), and the remote voltage control check a remote
        controller whose own bus is outside the realistic range by more than this
        (``LOW_VOLTAGE_REMOTE_CONTROL`` / ``HIGH_VOLTAGE_REMOTE_CONTROL``). Default: ``1e-4``. Changing it invalidates any
        previously-computed results.
        """
        return self.computer.physical_violation_tol_vm_pu

    @physical_violation_tol_vm_pu.setter
    def physical_violation_tol_vm_pu(self, val):
        try:
            val = float(val)
        except (TypeError, ValueError):
            raise ValueError("The `physical_violation_tol_vm_pu` attribute must be a real number.")
        if val == self.computer.physical_violation_tol_vm_pu:
            return
        self.computer.physical_violation_tol_vm_pu = val  # validates, and drops base case + results
        self.clear(with_contlist=False)

    def get_batch_unsupported_reasons(self):
        """Per contingency, in the C++-side order (`my_defaults()`): why the batch could not
        solve it, or an empty string for one it supports. Such a contingency is reported with a
        ``LimitViolationType.BATCH_UNSUPPORTED`` violation instead of making the whole computation fail.
        Prefer :func:`run`, whose results carry it as ``batch_unsupported_reason``."""
        return self.computer.get_batch_unsupported_reasons()

    def get_angle_ref_bus(self):
        """The angle reference (gridmodel bus id) the last computation solved its contingencies
        with: the one the user set on the grid (``LSGrid.set_angle_ref_bus``), or else, with
        :attr:`handle_disconnected_grid`, the bus the fewest contingencies strand, the grid's own
        angle reference among them if it is one, else the grid's selection rule among them, or
        else the grid's angle reference. ``-1`` before a computation. :func:`run` gives it as
        ``pre_contingency_result.angle_ref_bus``.

        A one-off ``ac_pf`` takes the grid's angle reference (``LSGrid.get_angle_ref_bus``). With
        :attr:`handle_disconnected_grid`, when some contingency strands it and the user did not
        set it, the two differ: the voltages then agree with ``ac_pf`` up to a rotation (every
        angle shifted by the same amount), with the same moduli, angle differences and flows. Set
        the reference on the grid with ``LSGrid.set_angle_ref_bus``, before building this
        object, to compare the angles directly."""
        return self.computer.get_angle_ref_bus()

    def get_row_angle_ref_bus(self):
        """Per contingency, in the C++-side order (`my_defaults()`): the bus (gridmodel id) its
        angles are measured from, ``-1`` for one with no converged solution. It is
        :func:`get_angle_ref_bus` for every contingency the batch solves. A contingency that
        strands that reference and that :attr:`batch_unsupported_fallback` solved on its main
        component reads the bus ``LSGrid.consider_only_main_component`` gave the reference to
        there. :func:`run` gives it as each result's ``angle_ref_bus``.

        To find them, and redo them if the choice of the reference matters (see the "reference
        slack" section of the security analysis documentation):

        .. code-block:: python

            res = contingency_analysis.run()
            ref = res.pre_contingency_result.angle_ref_bus
            moved = [cont for cont in res.post_contingency_results
                     if cont.converged and cont.angle_ref_bus != ref]
        """
        return self.computer.get_row_angle_ref_bus()

    def get_physical_violations(self):
        """Per contingency, in the C++-side order (`my_defaults()`): the list of
        :class:`LimitViolation` of the physical limits that contingency's solution leaves.
        Prefer :func:`run`, which returns them per contingency in the caller's own order and
        alongside the operational ones. Requires :attr:`compute_physical_violations` to be
        ``True`` (raises otherwise)."""
        return self.computer.get_physical_violations()

    def get_physical_violations_n(self):
        """Same as :func:`get_physical_violations`, for the pre-contingency ("n") case.
        Requires :attr:`compute_physical_violations` to be ``True`` (raises otherwise)."""
        return self.computer.get_physical_violations_n()

    def get_outer_results(self):
        """Per row of the last computation, what the outer loops did (a list of
        ``OuterRowResult``: status, iteration counts, and the targets, hvdc regimes, taps and
        sections the loops settled on where they differ from the grid, with the units they held
        at a reactive limit or a slack bound and the SVCs they switched on, as the statuses a
        solve of the row's own grid publishes). Only when the batch
        runs outer loops -- the grid's algorithm is an ``NROuter_*`` one, kept by the batch --
        empty otherwise. A row its loops leave ``UNSTABLE`` or ``FAILED`` did not converge; its
        ``converged`` is the row's outcome, ``status`` being the loops' own (``STABLE`` too on a
        row whose Newton diverged, or that was never solved)."""
        return self.computer.get_outer_results()

    def get_row_errors(self):
        """Per row of the last computation, the :class:`lightsim2grid.algorithm.ErrorType` the
        algorithm reported: why a row it solved did not converge (``UnrealisticState``,
        ``OuterLoopFailed``, ``TooManyIterations``, ``SingularMatrix``, ...). ``NoError`` for a
        row that converged, and for a row never handed to the solver. Filled for every
        algorithm, whether or not the limit violations are computed."""
        return self.computer.get_row_errors()

    def get_active_power_balancing(self):
        """Per row of the last computation, the active power balancing (MW, generator convention):
        what the units that can join the slack absorbed, losses and set-point imbalance alike --
        :func:`lightsim2grid.network.LSGrid.get_active_power_balancing` for each row. NaN for a
        row with no converged solution."""
        return self.computer.get_active_power_balancing()

    def get_active_power_mismatch(self):
        """Per row of the last computation, the part of the active power balancing no unit could
        take, left on the angle reference (MW, generator convention) --
        :func:`lightsim2grid.network.LSGrid.get_active_power_mismatch` for each row. Above
        :attr:`max_active_power_mismatch_mw` the row converged but is
        ``ErrorType.ActivePowerUnbalanced`` (see :func:`get_row_errors`). NaN for a row with no
        converged solution."""
        return self.computer.get_active_power_mismatch()

    @property
    def max_active_power_mismatch_mw(self):
        """What the active power mismatch of a row may reach before the row is
        ``ErrorType.ActivePowerUnbalanced`` (MW, finite and >= 0): the grid's own
        (``LSGrid.set_max_active_power_mismatch_mw``) when this object was built."""
        return self.computer.max_active_power_mismatch_mw

    @max_active_power_mismatch_mw.setter
    def max_active_power_mismatch_mw(self, value):
        self.computer.max_active_power_mismatch_mw = float(value)

    @property
    def nb_thread(self):
        """Number of OS threads used to solve the contingencies (default: 1).

        With ``nb_thread == 1`` the behaviour is identical to the legacy
        sequential computation. With ``nb_thread > 1`` each thread (with its own
        solver and admittance matrix copy) solves one contingency, then takes the
        next one nobody has taken yet. The results are equivalent (within the
        solver's tolerance) whatever the number of threads, but not bit-identical:
        a thread's solver keeps the pivot order of its last full factorization,
        which depends on the contingencies that thread solved before, so two calls
        can differ in the last digits.
        """
        return self.computer.nb_thread

    @nb_thread.setter
    def nb_thread(self, val: int):
        if int(val) != val:
            raise ValueError("The `nb_thread` attribute must be an integer.")
        self.computer.nb_thread = int(val)

    def clear(self, with_contlist=True):
        """
        Clear the list of contingencies to simulate
        """
        
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")

        self.__computed = False
        self._vs = None
        self._ampss = None
        self._mws = None
        if with_contlist:
            self.computer.clear()
            self._contingency_order = {}
            self._all_contingencies = []
            self._contingency_names = {}
            self._remedial_actions = []
            self._strategies = []
            self._strategy_keys = set()
        else:
            self.computer.clear_results_only()

    def _single_cont_to_li_int(self, single_cont):
        li_disc = []
        if isinstance(single_cont, int):
            single_cont = [single_cont]

        for stuff in single_cont:
            if isinstance(stuff, type(self).STR_TYPES):
                # a dict lookup, not a comparison against every name of the grid
                # per element named
                line_id = self._name_line_to_id().get(stuff)
                if line_id is None:
                    # name is not found
                    raise RuntimeError(f"Impossible to find a powerline named \"{stuff}\" in the environment")
                stuff = int(line_id)
            else:
                stuff = int(stuff)
            li_disc.append(stuff)
        return li_disc

    def _name_line_to_id(self):
        """powerline name -> id, built on first use (the names never change)"""
        if self.__name_line_to_id is None:
            self.__name_line_to_id = {str(name): i
                                      for i, name in enumerate(type(self._ls_backend).name_line)}
        return self.__name_line_to_id

    def add_single_contingency(self, *args, name=None):
        """
        This function allows to add a single contingency specified by either the powerlines names
        (which should match env.name_line) or by their ID.

        The contingency added can be a "n-1" which will simulate a single powerline disconnection
        or a "n-k" which will simulate the disconnection of multiple powerlines.

        It does not accept any positional keyword arguments, but accepts the keyword-only
        `name` argument: an optional, user-supplied string used to identify this contingency
        in the result of `run` / `run_ac` / `run_dc` (`ContingencyResult.contingency_name`). If
        not given, `contingency_name` is `None` for this contingency. If this exact contingency
        was already registered (same set of disconnected elements), `name` is ignored (the
        first registration wins).

        Examples
        --------

        .. code-block:: python

            import grid2op
            from lightsim2grid import ContingencyAnalysis
            from lightsim2grid import LightSimBackend
            env_name = ...
            env = grid2op.make(env_name, backend=LightSimBackend())

            contingency_analysis = ContingencyAnalysis(env)
            # the single (n-1) contingency "disconnect powerline 0" is added
            contingency_analysis.add_single_contingency(0)

            # add the single (n-1) contingency "disconnect line 1
            contingency_analysis.add_single_contingency(env.name_line[1])

            # add a single contingency that disconnect powerline 2 and 3 at the same time
            contingency_analysis.add_single_contingency(env.name_line[2], 3)

        Notes
        -----
        If it raises an error for a given contingency, the object might be not properly initialized.
        In this case, we recommend you to clear it (using the `clear()` method and to attempt to 
        add contingencies again.)

        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        
        li_disc = self._single_cont_to_li_int(args)
        li_disc_tup = self._cont_key(li_disc)
        if li_disc_tup not in self._contingency_order:
            # this is really the first time this contingency is seen
            try:
                self.computer.add_nk(li_disc)
                my_id = len(self._contingency_order)
                self._contingency_order[li_disc_tup] = my_id
                self._all_contingencies.append(li_disc_tup)
                self._contingency_names[li_disc_tup] = name
                # the c++ side dropped its results: so must this side's cache, or the
                # next get_flows() would index the previous results with the new order
                self.__computed = False
            except Exception as exc_:
                raise RuntimeError(f"Impossible to add the contingency {args}. The most likely cause "
                                   f"is that you try to disconnect a powerline that is not present "
                                   f"on the grid") from exc_

    def add_multiple_contingencies(self, *args):
        """
        This function will add multiple contingencies at the same time.

        This code is equivalent to:

        .. code-block:: python

            for single_cont in args:
                self.add_single_contingency(single_cont)

        It does not accept any keword arguments.

        Examples
        --------

        .. code-block:: python

            import grid2op
            from lightsim2grid import ContingencyAnalysis
            from lightsim2grid import LightSimBackend
            env_name = ...
            env = grid2op.make(env_name, backend=LightSimBackend())

            contingency_analysis = ContingencyAnalysis(env)

            # add a single contingency that disconnect powerline 2 and 3 at the same time
            contingency_analysis.add_single_contingency(env.name_line[2], 3)

            # add a multiple contingencies the first one disconnect powerline 2 and 
            # and the second one disconnect powerline 3
            contingency_analysis.add_multiple_contingencies(env.name_line[2], 3)
        """     
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
           
        for single_cont in args:
            if isinstance(single_cont, Iterable) and not isinstance(single_cont, type(self).STR_TYPES):
                # this is a contingency consisting in cutting multiple powerlines
                self.add_single_contingency(*single_cont)
            else:
                # this is likely an int or a string representing a contingency
                self.add_single_contingency(single_cont)

    def add_all_n1_contingencies(self):
        """
        This method registers as the contingencies that will be computed all the contingencies that disconnects 1 powerline

        This is equivalent to:

        .. code-block:: python

            for single_cont_id in range(env.n_line):
                self.add_single_contingency(single_cont_id)
        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")

        # one call into the c++ side for all of them (one results reset, one
        # crossing), rather than one add per powerline; the bookkeeping is the one
        # add_single_contingency does, per contingency
        new_ids = [line_id for line_id in range(type(self._ls_backend).n_line)
                   if (line_id,) not in self._contingency_order]
        if not new_ids:
            return
        try:
            self.computer.add_multiple_n1(new_ids)
        except Exception as exc_:
            raise RuntimeError("Impossible to add every N-1 contingency of the grid.") from exc_
        for line_id in new_ids:
            li_disc_tup = (line_id,)
            self._contingency_order[li_disc_tup] = len(self._contingency_order)
            self._all_contingencies.append(li_disc_tup)
            self._contingency_names[li_disc_tup] = None
        self.__computed = False   # see add_single_contingency

    @staticmethod
    def _cont_key(branches, shunts=(), loads=(), gens=(), branches_side1=(), branches_side2=(), sgens=(), storages=(), svcs=(), hvdcs=()):
        """internal: the key a contingency is known by on this side. A branch-only one is
        the flat tuple of its branch ids; one tripping shunts, loads or generators is the
        nested tuple of its four lists, followed by the other kinds when it trips any. Each list sorted, every id once: the c++ side keeps
        sets, and `my_contingencies` must give back the key that was registered. (This class
        never opens a branch at one end only: those two lists `my_contingencies` gives are
        empty.)"""
        def _ids(stuff):
            return tuple(sorted({int(el) for el in stuff}))
        others = (sgens, storages, svcs, hvdcs)
        if any(len(el) for el in others):
            return (_ids(branches), _ids(shunts), _ids(loads), _ids(gens)) + tuple(_ids(el) for el in others)
        if not shunts and not loads and not gens:
            return _ids(branches)
        return (_ids(branches), _ids(shunts), _ids(loads), _ids(gens))

    def _cpp_keys(self):
        """internal: the key of every contingency of the c++ side, in its row order"""
        return [self._cont_key(*cont) for cont in self.computer.my_contingencies()]

    def _ids_of(self, stuff, names, kind):
        """internal: ids of the elements of one kind, given by id or by name"""
        if isinstance(stuff, (int, np.integer)) or isinstance(stuff, type(self).STR_TYPES):
            stuff = [stuff]
        res = []
        for el in stuff:
            if isinstance(el, type(self).STR_TYPES):
                matches = np.where(np.asarray(names) == el)[0]
                if matches.shape[0] == 0:
                    raise RuntimeError(f"Impossible to find a {kind} named \"{el}\" in the environment")
                el = int(matches[0])
            res.append(int(el))
        return res

    def _other_ids(self, stuff, getter, kind, names=None):
        """internal: `_ids_of` for a kind grid2op does not name, by id or by the grid's name"""
        if isinstance(stuff, (list, tuple)) and len(stuff) == 0:
            return []  # the common case: nothing of that kind, no list of names to build
        if names is None:
            names = [el.name for el in getattr(self._ls_backend._grid, getter)()]
        return self._ids_of(stuff, names, kind)

    def add_contingency(self, lines=(), shunts=(), loads=(), gens=(), name=None, sgens=(), storages=(), svcs=(), hvdcs=()):
        """
        Adds a single contingency tripping, together, powerlines (and transformers, both by
        `env.name_line` or id), shunts (`env.name_shunt` or id), loads (`env.name_load` or id)
        and generators (`env.name_gen` or id), and, by name in the grid or by id, static
        generators (`sgens`) and storage units (`storages`, `env.name_storage` or id), static var compensators (`svcs`) and hvdc lines (`hvdcs`). Any of them may be empty, not all of them.

        A shunt leaves the admittance matrix, a load and a generator the injection (a
        generator that is the last one regulating its bus turns that bus PQ); the
        distributed slack makes up what the contingency loses. See
        :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysisCPP.add_contingency`.

        `name`: see `add_single_contingency`.

        Examples
        --------

        .. code-block:: python

            # a line and the load hanging on its feeder, together
            contingency_analysis.add_contingency(lines=[env.name_line[2]], loads=[env.name_load[1]])
        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        if isinstance(lines, (int, np.integer) + type(self).STR_TYPES):
            lines = [lines]  # one line, by id or by name
        branch_ids = self._single_cont_to_li_int(list(lines))
        shunt_ids = self._ids_of(shunts, getattr(type(self._ls_backend), "name_shunt", []), "shunt")
        load_ids = self._ids_of(loads, type(self._ls_backend).name_load, "load")
        gen_ids = self._ids_of(gens, type(self._ls_backend).name_gen, "generator")
        other_ids = {"sgen_ids": self._other_ids(sgens, "get_static_generators", "static generator"),
                     "storage_ids": self._other_ids(storages, "get_storages", "storage unit",
                                                    getattr(type(self._ls_backend), "name_storage", [])),
                     "svc_ids": self._other_ids(svcs, "get_svcs", "static var compensator"),
                     "hvdc_ids": self._other_ids(hvdcs, "get_dclines", "hvdc line")}
        has_others = any(len(el) for el in other_ids.values())
        if not branch_ids and not shunt_ids and not load_ids and not gen_ids and not has_others:
            # add_single_contingency() would register it (add_nk([])), the c++
            # add_contingency refuses it
            raise RuntimeError("Impossible to add the contingency: it trips nothing "
                               "(every list of elements is empty).")
        if not shunt_ids and not load_ids and not gen_ids and not has_others:
            # a branch-only contingency: the same one as add_single_contingency's
            self.add_single_contingency(*branch_ids, name=name)
            return
        key = self._cont_key(branch_ids, shunt_ids, load_ids, gen_ids, (), (), *other_ids.values())
        if key in self._contingency_order:
            return
        try:
            self.computer.add_contingency(branch_ids, shunt_ids, load_ids, gen_ids, **other_ids)
        except Exception as exc_:
            raise RuntimeError(f"Impossible to add the contingency (lines={lines}, shunts={shunts}, "
                               f"loads={loads}, gens={gens}, {other_ids}): {exc_}") from exc_
        self._contingency_order[key] = len(self._contingency_order)
        self._all_contingencies.append(key)
        self._contingency_names[key] = name
        self.__computed = False   # see add_single_contingency

    def add_contingency_shunt(self, shunts, name=None):
        """A single contingency tripping these shunts only (one id / name, or several). See
        `add_contingency`."""
        self.add_contingency(shunts=shunts, name=name)

    def add_contingency_load(self, loads, name=None):
        """A single contingency tripping these loads only (one id / name, or several). See
        `add_contingency`."""
        self.add_contingency(loads=loads, name=name)

    def add_contingency_sgen(self, sgens, name=None):
        """Adds a single contingency tripping static generators, see `add_contingency`."""
        self.add_contingency(sgens=sgens, name=name)

    def add_contingency_storage(self, storages, name=None):
        """Adds a single contingency tripping storage units, see `add_contingency`."""
        self.add_contingency(storages=storages, name=name)

    def add_contingency_svc(self, svcs, name=None):
        """Adds a single contingency tripping static var compensators, see `add_contingency`."""
        self.add_contingency(svcs=svcs, name=name)

    def add_contingency_hvdc(self, hvdcs, name=None):
        """Adds a single contingency tripping hvdc lines, see `add_contingency`."""
        self.add_contingency(hvdcs=hvdcs, name=name)

    def add_contingency_gen(self, gens, name=None):
        """A single contingency tripping these generators only (one id / name, or several). See
        `add_contingency`."""
        self.add_contingency(gens=gens, name=name)

    # ------------------------------------------------------------------ remedial actions
    def set_remedial_actions(self, actions):
        """
        The remedial actions a strategy may apply after its contingency (see `add_strategy`),
        which names one by its index in `actions`.

        ``actions`` is a list of grid2op actions -- ``set_bus`` and ``set_line_status`` only,
        see :func:`lightsim2grid.lightEnv.topo_action_from_grid2op` -- or of
        :class:`lightsim2grid.lightEnv.TopoAction`; mixing both is fine. Every action is
        checked against the grid: an element that does not exist, a busbar that does not exist,
        an unsupported modification or a contradiction raises a ``ValueError`` naming the
        action, and nothing is registered.

        What an action can do is what a :class:`lightsim2grid.scenarioSweep.ScenarioSweep` row
        plays (see :func:`lightsim2grid.scenarioSweep.ScenarioSweep.set_topo_actions`):
        disconnections, reconnections, elements moved between busbars.
        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        from lightsim2grid.lightEnv import TopoAction, topo_action_from_grid2op
        from grid2op.Action import BaseAction  # type: ignore
        # read twice below (converted, then kept): a one-shot iterable would be empty the second time
        actions = list(actions)
        converted = []
        for i, act in enumerate(actions):
            if isinstance(act, TopoAction):
                converted.append(act)
            elif isinstance(act, BaseAction):
                try:
                    converted.append(topo_action_from_grid2op(act))
                except (ValueError, TypeError) as exc_:
                    raise ValueError(f"ContingencyAnalysis.set_remedial_actions: action {i} is invalid: {exc_}") from exc_
            else:
                raise ValueError(f"ContingencyAnalysis.set_remedial_actions: action {i} is invalid: expected a "
                                 f"grid2op action or a TopoAction, got a {type(act)}")
        self.computer.set_remedial_actions(converted)
        self._remedial_actions = list(actions)
        self.__computed = False

    @property
    def remedial_actions(self):
        """The remedial actions, as given to `set_remedial_actions`."""
        return list(self._remedial_actions)

    def _contingency_key_of(self, contingency):
        """internal: the key of a registered contingency, given by its index (in the order the
        contingencies were added, as `run` reports them) or by its name"""
        if isinstance(contingency, type(self).STR_TYPES):
            keys = [key for key in self._all_contingencies if self._contingency_names.get(key) == contingency]
            if not keys:
                raise RuntimeError(f"No contingency is named \"{contingency}\" (see the `name` argument "
                                   f"of `add_single_contingency` / `add_contingency`).")
            return keys[0]
        idx = int(contingency)
        if idx < 0 or idx >= len(self._all_contingencies):
            raise RuntimeError(f"Contingency {idx} does not exist: {len(self._all_contingencies)} are registered "
                               f"(an index in the order they were added).")
        return self._all_contingencies[idx]

    @staticmethod
    def _cpp_args_of_key(key):
        """internal: the keyword arguments the c++ side takes for the contingency of `key` (see
        `_cont_key`)"""
        if len(key) == 0 or not isinstance(key[0], tuple):
            return {"branch_ids": list(key)}
        res = {"branch_ids": list(key[0]), "shunt_ids": list(key[1]), "load_ids": list(key[2]),
               "gen_ids": list(key[3])}
        if len(key) > 4:
            res.update(sgen_ids=list(key[4]), storage_ids=list(key[5]), svc_ids=list(key[6]), hvdc_ids=list(key[7]))
        return res

    def add_strategy(self, contingency, action, name=None):
        """
        Simulate remedial action `action` (its index in `set_remedial_actions`) after the
        contingency `contingency` (its index in the order the contingencies were added, the
        order `run` reports them in, or the name it was given): a "strategy", pypowsybl's
        operator strategy.

        `run` (or `compute_V`) solves the contingencies, then the strategies, in a second batch
        on one symbolic analysis: a strategy is its contingency with its action played on top.

        .. warning:: The contingency wins

            An element the contingency trips stays out, whatever the action says of it: an
            action reconnecting a line the contingency opens, moving a load it trips to another
            busbar or disconnecting a generator it already took out leaves that element out, and
            the rest of the action applies. A remedial action does not repair what the
            contingency tripped. This is also what OpenLoadFlow does.

        With `strategy_warm_start` (the default) a strategy starts from its contingency's
        solution and, with an algorithm running outer loops, resumes them from where that
        solve left them, as OpenLoadFlow's security analysis does. With `strategy_condition`
        ``StrategyCondition.ANY_VIOLATION`` only the strategies of a contingency that converged
        and left a limit violation are simulated.

        Registering the same (contingency, action) twice changes nothing. `name` is an
        optional string reported in `OperatorStrategyResult.strategy_name`.

        Examples
        --------

        .. code-block:: python

            ca = ContingencyAnalysis(env, compute_limit_violations=True)
            ca.add_multiple_contingencies(3, 5)
            ca.set_remedial_actions([env.action_space({"set_line_status": [(7, -1)]}),
                                     env.action_space({"set_bus": {"loads_id": [(2, 2)],
                                                                   "lines_or_id": [(6, 2)]}})])
            ca.add_strategy(0, 1)   # after contingency 0 (line 3), action 1
            ca.add_strategies([0, 1, 1], [0, 0, 1])
            res = ca.run()
            for strat in res.operator_strategy_results:
                strat.contingency_index, strat.action_id, strat.converged, strat.limit_violations
        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        key = self._contingency_key_of(contingency)
        action_id = int(action)
        if action_id < 0 or action_id >= len(self._remedial_actions):
            raise RuntimeError(f"Remedial action {action_id} does not exist: {len(self._remedial_actions)} are "
                               f"registered (see `set_remedial_actions`).")
        if (key, action_id) in self._strategy_keys:
            return
        self.computer.add_strategy(action_id, **self._cpp_args_of_key(key))
        self._strategies.append((key, action_id, name))
        self._strategy_keys.add((key, action_id))
        self.__computed = False

    def add_strategies(self, contingencies, actions):
        """
        Several strategies at once: `add_strategy(contingencies[i], actions[i])` for each `i`.
        Every (contingency, action) pair of a list of contingencies and of actions, for instance:

        .. code-block:: python

            c_idx, a_idx = np.meshgrid(np.arange(n_contingencies), np.arange(n_actions), indexing="ij")
            ca.add_strategies(c_idx.ravel(), a_idx.ravel())
        """
        contingencies = list(contingencies)
        actions = list(actions)
        if len(contingencies) != len(actions):
            raise RuntimeError(f"add_strategies: {len(contingencies)} contingencies for {len(actions)} actions, "
                               f"give one of each per strategy.")
        for cont, act in zip(contingencies, actions):
            self.add_strategy(cont, act)

    def clear_strategies(self):
        """Forget every strategy (the remedial actions and the contingencies stay)."""
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        self.computer.clear_strategies()
        self._strategies = []
        self._strategy_keys = set()
        self.__computed = False

    @property
    def nb_strategies(self):
        """How many strategies are registered (see `add_strategy`)."""
        return len(self._strategies)

    @property
    def strategy_condition(self):
        """Which strategies are simulated: ``StrategyCondition.ALWAYS`` (the default) or
        ``StrategyCondition.ANY_VIOLATION`` (those of a contingency that converged and left a
        limit violation, which needs `compute_limit_violations`), pypowsybl's operator strategy
        conditions. A string ("always", "any_violation") is accepted as well."""
        return self.computer.strategy_condition

    @strategy_condition.setter
    def strategy_condition(self, val):
        if isinstance(val, type(self).STR_TYPES):
            names = {"always": StrategyCondition.ALWAYS, "any_violation": StrategyCondition.ANY_VIOLATION}
            if str(val).lower() not in names:
                raise ValueError(f"strategy_condition: \"{val}\" is not one of {list(names)}.")
            val = names[str(val).lower()]
        if not isinstance(val, StrategyCondition):
            raise ValueError(f"strategy_condition: expected a StrategyCondition, got a {type(val)}.")
        self.computer.strategy_condition = val
        self.__computed = False

    @property
    def strategy_warm_start(self):
        """Whether a strategy starts from its contingency's solution and resumes its outer
        loops from where that solve left them (True, the default), or starts as its
        contingency did. The same solution either way, reached in fewer iterations warm."""
        return self.computer.strategy_warm_start

    @strategy_warm_start.setter
    def strategy_warm_start(self, val):
        if not isinstance(val, (bool, np.bool_)):
            raise ValueError("The `strategy_warm_start` attribute must be a boolean.")
        self.computer.strategy_warm_start = bool(val)
        self.__computed = False

    def _strategy_rows(self):
        """internal: per strategy (registration order), its row in the strategies' sweep, -1
        if it was not simulated"""
        if not self.__computed:
            self.compute_V()
        return np.asarray(self.computer.get_strategy_rows(), dtype=int)

    def get_strategy_flows(self):
        """
        The flows after each strategy, one row per strategy in the order `add_strategy`
        registered them, as `get_flows` gives them for the contingencies: active power flows
        (MW) and currents (A) at the origin / high voltage side of every powerline then
        transformer, and the complex voltages. The row of a strategy that was not simulated is
        NaN.
        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        rows = self._strategy_rows()
        n_branch = type(self._ls_backend).n_line
        n_bus = self.computer.get_voltages().shape[1]
        mws = np.full((rows.shape[0], n_branch), np.nan)
        amps = np.full((rows.shape[0], n_branch), np.nan)
        vs = np.full((rows.shape[0], n_bus), np.nan, dtype=complex)
        if self.computer.has_strategy_sweep():
            sweep = self.computer.get_strategy_sweep()
            ok = rows >= 0
            vs[ok] = np.asarray(sweep.get_voltages())[rows[ok]]
            amps[ok] = 1e3 * np.asarray(sweep.compute_flows())[rows[ok]]
            mws[ok] = np.asarray(sweep.compute_power_flows())[rows[ok]]
        return mws, amps, vs

    def get_strategy_sweep(self):
        """The :class:`lightsim2grid.scenarioSweep.ScenarioSweepCPP` that solved the simulated
        strategies (one row each, see `get_strategy_rows`), for whatever the results of `run`
        and `get_strategy_flows` do not give. Raises if no strategy was simulated."""
        self._strategy_rows()
        return self.computer.get_strategy_sweep()

    def get_strategy_rows(self):
        """Per strategy (in the order `add_strategy` registered them), its row in
        `get_strategy_sweep`, -1 if it was not simulated."""
        return self._strategy_rows()

    def get_flows(self, *args):
        """
        Retrieve the flows after each contingencies has been simulated.

        Each row of the resulting flow matrix will correspond to a contingency simulated in the arguments.

        You can require only the result on some contingencies with the `args` argument, but in each case, all the results will
        be computed. If you don't specify anything, the results will be returned for all contingencies (which we recommend to do)
        
        Examples
        --------

        .. code-block:: python

            import grid2op
            from lightsim2grid import ContingencyAnalysis
            from lightsim2grid import LightSimBackend
            env_name = ...
            env = grid2op.make(env_name, backend=LightSimBackend())

            contingency_analysis = ContingencyAnalysis(env)
            contingency_analysis.add_multiple_contingencies(...) # or contingency_analysis.add_single_contingency(...)
            res_p, res_a, res_v = contingency_analysis.get_flows()

            # in this results, then
            # res_a[row_id] will be the flows, on all powerline corresponding to the `row_id` contingency.
            # you can retrieve it with `contingency_analysis.contingency_order[row_id]`
        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        
        all_defaults = self._cpp_keys()
        if len(args) == 0:
            # default: i consider all contingencies
            orders_ = np.zeros(len(all_defaults), dtype=int)
            for id_cpp, tup_ in enumerate(all_defaults):
                orders_[self._contingency_order[tup_]] = id_cpp
        else:
            # a list of interesting contingencies has been provided (branch-only ones)
            orders_ = np.zeros(len(args), dtype=int)
            for id_me, cont_ in enumerate(args):
                cont_li = self._single_cont_to_li_int(cont_)
                tup_ = self._cont_key(cont_li)
                if tup_ not in self._contingency_order:
                    raise RuntimeError(f"Contingency {cont_} is not simulated by this class. Have you called "
                                       f"`add_single_contingency` or `add_multiple_contingencies` ?")
                id_cpp = all_defaults.index(tup_)
                orders_[id_me] = id_cpp

        if not self.__computed:
            self.compute_V()
        # run() computes the voltages only
        if self._ampss is None:
            self.compute_A()
        if self._mws is None:
            self.compute_P()

        return self._mws[orders_], self._ampss[orders_], self._vs[orders_]

    def run(self) -> SecurityAnalysisResult:
        """
        Run this contingency analysis and report, for the pre-contingency ("n") case and for
        each registered contingency, the list of limit violations (bus voltage out of
        [vmin_kv, vmax_kv], line/trafo current above limit_a1_ka / limit_a2_ka -- see
        `LSGrid.set_bus_voltage_limits` / `set_line_current_limit_side1` / `set_line_current_limit_side2`
        / `set_trafo_current_limit_side1` / `set_trafo_current_limit_side2`).

        This requires `compute_limit_violations=True` (either passed at construction time or
        set via ``this_instance.compute_limit_violations = True``), else a `RuntimeError` is
        raised. Prefer `run_ac` / `run_dc` if you want to also select the algorithm family.

        A `RuntimeError` is also raised if the pre-contingency ("n") powerflow itself does not
        converge -- every contingency is solved relative to this base case, so a diverging base
        case makes the whole analysis meaningless.

        The returned object mimics pypowsybl's security analysis result:

        .. code-block:: python

            res = contingency_analysis.run()
            for v in res.pre_contingency_result.limit_violations:
                ...
            for cont in res.post_contingency_results:  # a list, ordered like `add_single_contingency` calls
                cont.element_ids       # branch ids disconnected by this contingency (always present)
                cont.element_names     # names (env.name_line) of these same elements (always present)
                cont.contingency_name  # optional, user-supplied via add_single_contingency(..., name=...)
                cont.converged
                cont.limit_violations
                cont.physical_violations  # only if compute_physical_violations is on too
                cont.angle_ref_bus     # the bus its angles are measured from (see get_row_angle_ref_bus)

        .. note::
            `limit_violations` and `physical_violations` are kept apart because they are
            different KINDS of statement, not two flavours of the same one (see
            `LimitViolation.category`): an OPERATIONAL limit the grid can leave (a bus outside
            its voltage band, a branch above its rating) versus a PHYSICAL one it cannot (a bus
            needing reactive power its machines do not have, an hvdc converter transmitting more
            than it can -- either makes the converged solution unreachable rather than merely
            undesirable) or a CONTROL the solution does not apply (an automaton or a regulator
            an outer loop would act on). `physical_violations` is an empty list unless
            `compute_physical_violations` is also `True`.

        .. note::
            A `converged == False` post-contingency entry has exactly one `LimitViolation` in
            `limit_violations`, with `element_type == ViolationElementType.GRID` and
            `violation_type` `LimitViolationType.NOT_SIMULATED` (a pre-check skipped it, eg it
            splits the grid), `LimitViolationType.BATCH_UNSUPPORTED` (the batch does not support what it
            trips, `batch_unsupported_reason` says why) or `LimitViolationType.DIVERGENCE` (the solver ran
            but did not converge) -- unlike a `converged == True` entry with an empty list, which genuinely
            means no violation was found.
        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        if not self.computer.compute_limit_violations:
            raise RuntimeError("`run` (and `run_ac` / `run_dc`) require `compute_limit_violations=True`, "
                               "set either at construction time (`ContingencyAnalysis(env, "
                               "compute_limit_violations=True)`) or via "
                               "`this_instance.compute_limit_violations = True`.")
        if not self.__computed:
            self.compute_V()

        all_conts = self.computer.my_contingencies()
        all_defaults = [list(cont[0]) for cont in all_conts]
        orders_ = np.zeros(len(all_defaults), dtype=int)
        for id_cpp, cont_ in enumerate(all_conts):
            orders_[self._contingency_order[self._cont_key(*cont_)]] = id_cpp

        converged = self.computer.converged()
        violations = self.computer.get_violations()
        # the physical-limit checks are a separate opt-in: an empty list where they are off
        # (see PreContingencyResult.physical_violations)
        with_phys = self.computer.compute_physical_violations
        phys = self.computer.get_physical_violations() if with_phys else None
        unsupported = self.computer.get_batch_unsupported_reasons()
        row_ref = self.computer.get_row_angle_ref_bus()

        pre_contingency_result = PreContingencyResult(
            converged=self.computer.converged_n(),
            limit_violations=list(self.computer.get_violations_n()),
            physical_violations=list(self.computer.get_physical_violations_n()) if with_phys else [],
            angle_ref_bus=int(self.computer.get_angle_ref_bus()),
        )
        post_contingency_results = [
            ContingencyResult(
                element_ids=list(all_defaults[id_cpp]),
                element_names=[str(self._ls_backend.name_line[el_id]) for el_id in all_defaults[id_cpp]],
                contingency_name=self._contingency_names.get(self._all_contingencies[id_me]),
                converged=bool(converged[id_cpp]),
                limit_violations=list(violations[id_cpp]),
                physical_violations=list(phys[id_cpp]) if phys is not None else [],
                shunt_ids=list(all_conts[id_cpp][1]),
                load_ids=list(all_conts[id_cpp][2]),
                gen_ids=list(all_conts[id_cpp][3]),
                sgen_ids=list(all_conts[id_cpp][6]),
                storage_ids=list(all_conts[id_cpp][7]),
                svc_ids=list(all_conts[id_cpp][8]),
                hvdc_ids=list(all_conts[id_cpp][9]),
                batch_unsupported_reason=str(unsupported[id_cpp]) if id_cpp < len(unsupported) else "",
                angle_ref_bus=int(row_ref[id_cpp]) if id_cpp < len(row_ref) else -1,
            )
            for id_me, id_cpp in enumerate(orders_)
        ]
        return SecurityAnalysisResult(pre_contingency_result, post_contingency_results,
                                      self._operator_strategy_results(with_phys))

    def _operator_strategy_results(self, with_phys):
        """internal: the strategies' part of `run`"""
        if not self._strategies:
            return []
        rows = np.asarray(self.computer.get_strategy_rows(), dtype=int)
        reasons = self.computer.get_strategy_skip_reasons()
        sweep = self.computer.get_strategy_sweep() if self.computer.has_strategy_sweep() else None
        if sweep is not None:
            converged = sweep.converged_mask()
            violations = sweep.get_violations()
            phys = sweep.get_physical_violations() if with_phys else None
            unsupported = sweep.get_batch_unsupported_reasons()
        res = []
        for k, (key, action_id, name) in enumerate(self._strategies):
            row = int(rows[k])
            simulated = row >= 0
            res.append(OperatorStrategyResult(
                strategy_index=k,
                strategy_name=name,
                contingency_index=self._contingency_order[key],
                contingency_name=self._contingency_names.get(key),
                action_id=action_id,
                simulated=simulated,
                converged=bool(converged[row]) if simulated else False,
                limit_violations=list(violations[row]) if simulated else [],
                physical_violations=list(phys[row]) if (simulated and phys is not None) else [],
                skip_reason=str(reasons[k]),
                batch_unsupported_reason=(str(unsupported[row]) if simulated and row < len(unsupported) else ""),
            ))
        return res

    def _change_algorithm_family(self, want_dc: bool):
        """internal: switch to a default AC / DC algorithm, but only if the current one is not
        already of the requested family, so this does not needlessly `clear()` (and thus lose
        the registered contingencies) when it is already the case."""
        current_is_dc = "DC_" in self.computer.get_algo_type().name
        if current_is_dc == want_dc:
            return
        preferred = (["DC_KLU", "DC_SparseLU"] if want_dc else ["NR_KLU", "NR_SparseLU"])
        available = {a.name: a for a in self.computer.available_default_algorithms()}
        for name in preferred:
            if name in available:
                self.change_algorithm(available[name])
                return
        raise RuntimeError(f"Impossible to find a default {'DC' if want_dc else 'AC'} algorithm "
                           f"among {list(available.keys())}.")

    def run_ac(self) -> SecurityAnalysisResult:
        """Like `run`, but first makes sure an AC algorithm is selected (switches to NR_KLU /
        NR_SparseLU if the current algorithm is a DC one -- which clears any previously
        registered contingency, exactly like `change_algorithm`; does nothing if already AC)."""
        self._change_algorithm_family(want_dc=False)
        return self.run()

    def run_dc(self) -> SecurityAnalysisResult:
        """Like `run`, but first makes sure the DC algorithm is selected (switches to DC_KLU /
        DC_SparseLU if the current algorithm is an AC one -- which clears any previously
        registered contingency, exactly like `change_algorithm`; does nothing if already DC)."""
        self._change_algorithm_family(want_dc=True)
        return self.run()

    def compute_V(self):
        """
        This function allows to retrieve the complex voltage at each bus of the grid for each contingency.

        .. warning:: Order of the results

            The order in which the results are returned is NOT necessarily the order in which the contingencies have
            been entered. Please use `get_flows()` method for easier reading back of the results

        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        if self._ls_backend._debug_Vdc is not None:
            v_init = self._ls_backend._debug_Vdc.copy()
        else:
            v_init = self._ls_backend.V.copy()
        self.computer.compute(v_init,
                              self._ls_backend.max_it,
                              self._ls_backend.tol)
        self._vs = self.computer.get_voltages()
        # the flows of the previous voltages, if any, are not these ones'
        self._ampss = None
        self._mws = None
        self.__computed = True
        return self._vs

    def compute_A(self):
        """
        This function returns the current flows (in Amps, A) at the origin / high voltage side

        .. warning:: Order of the results

            The order in which the results are returned is NOT necessarily the order in which the contingencies have
            been entered. Please use `get_flows()` method for easier reading back of the results !

        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        
        if not self.__computed:
            raise RuntimeError("This function can only be used if compute_V has been sucessfully called")
        self.computer.compute_flows()
        self._ampss = 1e3 * self.computer.get_flows()
        return self._ampss

    def compute_P(self):
        """
        This function returns the active power flows (in MW) at the origin / high voltage side

        .. warning:: Order of the results

            The order in which the results are returned is NOT necessarily the order in which the contingencies have
            been entered. Please use `get_flows()` method for easier reading back of the results !

        """
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        
        if not self.__computed:
            raise RuntimeError("This function can only be used if compute_V has been sucessfully called")
        self.computer.compute_power_flows()
        self._mws = self.computer.get_power_flows()
        return self._mws

    def close(self):
        """permanently close the object"""
        if self.__is_closed:
            return
        self.clear()
        self.computer.close()
        self._ls_backend.close()
        self.__is_closed = True
        
    def change_algorithm(self, solver_type):
        if self.__is_closed:
            raise RuntimeError("This is closed, you cannot use it.")
        self.computer.change_algorithm(solver_type)
        self.clear()

    def change_solver(self, solver_type):
        # kept as a backward-compatible alias of `change_algorithm`
        self.change_algorithm(solver_type)
        
        
