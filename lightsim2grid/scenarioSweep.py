# Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

__all__ = ["ScenarioSweepCPP", "LimitViolation", "ViolationElementType",
           "LimitViolationType", "PreContingencyResult",
           "ContingencyResult", "SecurityAnalysisResult"]

import numpy as np
import warnings


try:
    from lightsim2grid.lightSimBackend import LightSimBackend
    __all__.append("ScenarioSweep")
    GRID2OP_INSTALLED = True
except ImportError as exc_:  # noqa: F841
    # grid2Op is not installed
    GRID2OP_INSTALLED = False

from lightsim2grid.algorithm import AlgorithmType
from lightsim2grid._batch_defaults import use_default_batch_algorithm
from .lightsim2grid_cpp import ScenarioSweepCPP
# reused as-is, not duplicated: both ContingencyAnalysis.run() and ScenarioSweep.run()
# (below) return these same dataclasses / the same pybind11-bound LimitViolation type,
# so a caller handling one can handle the other identically. Defined unconditionally
# (not gated on grid2op being installed) in contingencyAnalysis.py, imported before
# this module in lightsim2grid/__init__.py -- no circular-import risk.
from .contingencyAnalysis import (PreContingencyResult, ContingencyResult, SecurityAnalysisResult,
                                   LimitViolation, ViolationElementType, LimitViolationType)


class ScenarioSweep:
    """
    Batch powerflow that varies **both** the injection and a contingency (line, trafo
    or generator disconnection) per simulation, independently, row-aligned: row `i` of
    every ``modify_*`` input is solved together with row `i` of
    ``set_contingency_lines`` / ``set_contingency_trafos`` / ``set_contingency_gens``.

    Unlike :class:`lightsim2grid.timeSerie.TimeSerie` /
    :class:`lightsim2grid.injectionSweep.InjectionSweep` (a single bundled
    ``compute_V_from_inj`` call), this class uses a setter-based API: call as many of
    ``modify_gen_p`` / ``modify_sgen_p`` / ``modify_load_p`` / ``modify_load_q`` /
    ``modify_gen_v`` / ``set_contingency_lines`` / ``set_contingency_trafos`` /
    ``set_contingency_gens`` as are relevant, then ``compute()``. Any axis you never set defaults to the grid's own
    state for every row (its own target injection / voltage setpoint, or "nothing
    disconnected"). The first setter you call fixes the number of simulations; every
    later setter is checked against it immediately. Note ``modify_gen_v`` is different
    from the other ``modify_*`` setters: it does not feed the injection (Sbus), it only
    re-seeds the voltage magnitude (in pu, NOT kV) at each voltage-regulating generator's
    regulated bus before that row's solve.

    This is deliberately a *different* API from
    :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis`'s ``add_n1`` /
    ``add_nk`` (a set of distinct scenarios applied to one shared base case): here
    each row pairs its own injection with its own contingency, so a dense,
    row-aligned mask is the natural shape -- the two APIs are not interchangeable.

    Examples
    ---------

    .. code-block:: python

        import numpy as np
        import grid2op
        from lightsim2grid import ScenarioSweep
        from lightsim2grid import LightSimBackend

        env_name = ...
        env = grid2op.make(env_name, backend=LightSimBackend())

        sweep = ScenarioSweep(env)
        sweep.modify_load_p(load_p)  # shape (n_simul, n_load)
        line_mask = np.zeros((load_p.shape[0], env.n_line), dtype=bool)
        line_mask[:, 3] = True  # disconnect line 3 for every simulation
        sweep.set_contingency_lines(line_mask)
        sweep.compute()
        Vs = sweep.get_voltages()
        Ps, amps = sweep.compute_P(), sweep.compute_A()
    """

    #: the c++ class this wrapper drives.
    _CPP_CLASS = ScenarioSweepCPP

    def __init__(self, grid2op_env):
        if not GRID2OP_INSTALLED:
            raise RuntimeError(f"Impossible to use the python wrapper `{type(self).__name__}` "
                               "when grid2op is not installed. Please fall back to the "
                               "c++ version (available in python) with:\n"
                               f"\tfrom lightsim2grid.scenarioSweep import {type(self)._CPP_CLASS.__name__}\n"
                               "and refer to the appropriate documentation.")

        from grid2op.Environment import Environment  # type: ignore # otherwise i got issues...
        if not isinstance(grid2op_env.backend, LightSimBackend):
            raise RuntimeError("This class only works with LightSimBackend")
        if not isinstance(grid2op_env, Environment):
            raise RuntimeError("Please an environment of class \"Environment\", "
                               "and not \"MultimixEnv\" or \"BaseMultiProcessEnv\"")
        self.grid2op_env = grid2op_env.copy()
        self.computer = type(self)._CPP_CLASS(self.grid2op_env.backend._grid)
        self.__computed = False

        self.available_default_algorithms = self.computer.available_default_algorithms()
        # the faster KLU if available, the grid's own algorithm if it runs outer loops
        use_default_batch_algorithm(self.computer, self.grid2op_env.backend._grid)

    @property
    def nb_thread(self):
        """Number of OS threads used to compute the steps (default: ``1``).

        Each thread, with its own solver (and its own admittance-matrix copy, since a
        contingency edits it), solves one step then takes the next one nobody has taken yet,
        writing to disjoint rows of the result matrix. The results are equivalent (within the
        solver's tolerance) whatever the number of threads, but not bit-identical: a thread's
        solver keeps the pivot order of its last full factorization, which depends on the rows
        that thread solved before, so two calls can differ in the last digits. Values ``< 1``
        are clamped to ``1``.

        Must be set before ``compute()`` actually runs; it has no effect on a batch that has
        already been computed.
        """
        return self.computer.nb_thread

    @nb_thread.setter
    def nb_thread(self, val: int):
        if int(val) != val:
            raise ValueError("The `nb_thread` attribute must be an integer.")
        self.computer.nb_thread = int(val)

    @property
    def init_from_n_powerflow(self):
        """Whether to initialize the complex voltages of **each** simulation with the results
        of a "n" powerflow (a powerflow with no injection change and no contingency) instead of
        the vector given to ``compute``. Default: ``False``. With an ``NROuter_*`` algorithm,
        each simulation's outer loops also start from where the "n" ones ended (frozen buses,
        taps, sections, and the targets ``DistributedSlack`` moved where the simulation does
        not set its own), not from the grid. Must be set before ``compute()``
        actually runs.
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
        """Whether a row whose contingency splits the grid into several connected
        components is simulated on its largest component instead of being skipped.
        Default: ``False``, meaning such a row is not simulated at all (its voltages
        are left at 0.). When ``True``, the buses of the other component(s) are
        "masked" (their voltage reported as 0.) and the largest component is solved
        normally, without triggering any extra matrix re-factorization. Supported by
        the Newton-Raphson family (AC) and by the DC solver; a non Newton-Raphson AC
        algorithm (*eg* Gauss-Seidel or Fast-Decoupled) is rejected. Same
        name/semantics as :attr:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.handle_disconnected_grid`,
        the choice of the angle reference included (see :func:`get_voltages`).
        """
        return self.computer.handle_disconnected_grid

    @handle_disconnected_grid.setter
    def handle_disconnected_grid(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `handle_disconnected_grid` attribute must be a boolean.")
        self.computer.handle_disconnected_grid = bool(val)

    @property
    def prebalance_active_power(self):
        """Whether the active power a row loses (the generators its generator contingency
        disconnects, the elements of an island cut off with
        :attr:`handle_disconnected_grid`, and the imbalance its own :func:`modify_gen_p` /
        :func:`modify_sgen_p` / :func:`modify_load_p` create against the grid's targets) is
        first shared on the remaining units of the
        distributed slack as OpenLoadFlow's ``DistributedSlack`` outer loop does:
        proportionally to their weight, each one clamped to its ``[min_p, max_p]`` and never
        crossing 0 MW, a clamped unit leaving the pool (and that row's distributed slack), the
        powerflow then only sharing what is left (the change in the losses) on the units that
        can still move. A line / trafo contingency that leaves the grid connected loses no
        injection: the change in the losses it causes is left to the powerflow.
        Default: ``False``. Needs ``LSGrid.set_gen_p_limits`` / ``set_storage_p_limits`` to
        clamp anything. Needs an algorithm with a distributed slack: ``compute`` refuses it
        with a single-slack one (``NRSing_*``, Gauss-Seidel). With outer loops (``NROuter_*``),
        the ``DistributedSlack`` loop shares the loss itself before the row's first solve, from
        the targets in force, and what is left afterwards from those same targets (the result is
        the whole imbalance shared at once), as OpenLoadFlow's security analysis does. Same name/semantics as
        :attr:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.prebalance_active_power`.
        """
        return self.computer.prebalance_active_power

    @prebalance_active_power.setter
    def prebalance_active_power(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `prebalance_active_power` attribute must be a boolean.")
        self.computer.prebalance_active_power = bool(val)

    @property
    def compute_limit_violations(self):
        """Whether limit violations are computed inline, per row, during ``compute()``
        / ``run()`` (see :func:`get_violations` / :func:`get_violations_n` /
        :func:`run` -- there is no ``converged`` / ``converged_n`` here, unlike
        :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis`: a
        non-converged row's violations already carry a
        ``ViolationElementType.GRID``-typed sentinel that fully encodes that row's
        status by itself). Default: ``False``. Computing violations means an extra
        per-element current / voltage check in every row's solve, so leave this off
        if you only need :func:`compute_flows` / :func:`get_flows`. Changing this
        flag clears any previously-computed results.
        """
        return self.computer.compute_limit_violations

    @compute_limit_violations.setter
    def compute_limit_violations(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `compute_limit_violations` attribute must be a boolean.")
        val = bool(val)
        if val == self.computer.compute_limit_violations:
            return  # no-op, matches the C++ side (which also no-ops and does not clear)
        self.computer.compute_limit_violations = val  # this clear()s the whole C++ object:
        # registered injections, contingency masks, handle_disconnected_grid, the
        # row-count lock, everything -- not just computed results
        self.__computed = False

    @property
    def violation_threshold(self):
        """Threshold (a ``float`` in ``]0., 1.]``, default ``1.0``) applied to every
        limit-violation check performed when :attr:`compute_limit_violations` is
        ``True``. Same meaning as
        :attr:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.violation_threshold`
        -- see that docstring for the full formulas. Lowering it makes every check
        stricter (more violations reported, never fewer) and invalidates any
        already-computed results; raising it back up does not.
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
            # mirrors the C++ side, which calls clear_results_only() when the
            # threshold is tightened (results computed under the previous, looser
            # threshold would silently under-report)
            self.__computed = False
        self.computer.violation_threshold = val

    @property
    def violation_rel_tol(self):
        """Relative tolerance (a ``float`` in ``[0., 1.[``, default ``1e-9``) of every
        limit-violation check performed when :attr:`compute_limit_violations` is ``True``:
        a value is reported only when it is beyond its effective limit by more than this
        fraction of it, so a value on its limit up to rounding (a bus a generator holds at
        its ``vmax``) is not a violation. Same meaning as
        :attr:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.violation_rel_tol`
        -- see that docstring for the formulas. ``0.`` gives the bare strict comparisons.
        Changing it invalidates any already-computed results.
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
            # mirrors the C++ side, which clears its results on any change
            self.__computed = False
        self.computer.violation_rel_tol = val

    def set_violation_increase_thresholds(self,
                                          flow_prop=-np.inf,
                                          flow_abs=-np.inf,
                                          high_voltage_prop=-np.inf,
                                          high_voltage_abs=-np.inf,
                                          low_voltage_prop=-np.inf,
                                          low_voltage_abs=-np.inf):
        """Leave out of the violations of a row the ones the base case ("n") already has, unless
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
            self.__computed = False

    def get_violation_increase_thresholds(self):
        """The thresholds set by :func:`set_violation_increase_thresholds`, as a dictionary with
        the names of its arguments."""
        return self.computer.get_violation_increase_thresholds()

    @property
    def compute_physical_violations(self):
        """Whether every converged row reports the PHYSICAL limits its solution leaves -- a
        state the grid cannot reach at all (``ViolationCategory.PHYSICAL``), as opposed to
        the operational limits :attr:`compute_limit_violations` reports (a voltage band, a
        thermal rating: states the grid does reach and should not sit in). Default:
        ``False``. Same meaning as
        :attr:`lightsim2grid.timeSerie.TimeSerie.compute_physical_violations`, which
        documents the checks (the reactive capability of a bus, the release of a PQ
        generator flagged as pinned at a reactive limit, the switch on of an idle SVC flagged
        as carrying a standby automaton, the own bus of a remote voltage controller, the
        active power of an angle-droop hvdc line, the release of one flagged as frozen at its
        limit, and the active power of a machine carrying the distributed slack) in full.

        Detection only: nothing is switched PV -> PQ or back, no droop is clamped, no row is
        re-solved. Unlike :attr:`compute_limit_violations`, changing this flag keeps the
        registered injections and contingency masks -- only the results go.
        """
        return self.computer.compute_physical_violations

    @compute_physical_violations.setter
    def compute_physical_violations(self, val: bool):
        if bool(val) != val:
            raise ValueError("The `compute_physical_violations` attribute must be a boolean.")
        val = bool(val)
        if val == self.computer.compute_physical_violations:
            return  # no-op, matches the C++ side (which also no-ops and does not clear)
        # the C++ setter drops this batch's base case and results only -- the registered
        # injections and masks survive, so the python-side mask cache must NOT be dropped
        # here (unlike in the compute_limit_violations setter above, whose C++ side clear()s
        # the whole object)
        self.computer.compute_physical_violations = val
        self.__computed = False

    @property
    def physical_violation_tol_mva(self):
        """Absolute slack (MVA) on every comparison :attr:`compute_physical_violations`
        makes: a violation needs ``value > limit + tol`` (or ``value < limit - tol`` for
        ``LOW_Q`` and ``HVDC_AC_EMULATION_RELEASE``). Default: ``1e-4``. Changing it invalidates any previously-computed
        results."""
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
        self.__computed = False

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
        self.__computed = False

    def _check_2d(self, arr, name):
        arr = np.asarray(arr)
        if arr.ndim != 2:
            raise RuntimeError(f"{name} should be a matrix with rows representing simulations "
                               f"and columns representing individual elements.")
        return arr

    def modify_gen_p(self, gen_p):
        """Per-step active generator setpoints, shape ``(n_simul, n_gen)``."""
        gen_p = self._check_2d(gen_p, "gen_p")
        if gen_p.shape[1] != self.grid2op_env.n_gen:
            raise RuntimeError(f"The number of generators on the grid ({self.grid2op_env.n_gen}) "
                               f"differs from the number of columns of gen_p ({gen_p.shape[1]}).")
        self.computer.modify_gen_p(gen_p)
        self.__computed = False

    def modify_sgen_p(self, sgen_p):
        """Per-step active static generator setpoints, shape ``(n_simul, n_sgen)``."""
        sgen_p = self._check_2d(sgen_p, "sgen_p")
        n_sgen = len(self.grid2op_env.backend._grid.get_static_generators())
        if sgen_p.shape[1] != n_sgen:
            raise RuntimeError(f"The number of static generators on the grid ({n_sgen}) "
                               f"differs from the number of columns of sgen_p ({sgen_p.shape[1]}).")
        self.computer.modify_sgen_p(sgen_p)
        self.__computed = False

    def modify_load_p(self, load_p):
        """Per-step active load setpoints, shape ``(n_simul, n_load)``."""
        load_p = self._check_2d(load_p, "load_p")
        if load_p.shape[1] != self.grid2op_env.n_load:
            raise RuntimeError(f"The number of loads on the grid ({self.grid2op_env.n_load}) "
                               f"differs from the number of columns of load_p ({load_p.shape[1]}).")
        self.computer.modify_load_p(load_p)
        self.__computed = False

    def modify_load_q(self, load_q):
        """Per-step reactive load setpoints, shape ``(n_simul, n_load)``."""
        load_q = self._check_2d(load_q, "load_q")
        if load_q.shape[1] != self.grid2op_env.n_load:
            raise RuntimeError(f"The number of loads on the grid ({self.grid2op_env.n_load}) "
                               f"differs from the number of columns of load_q ({load_q.shape[1]}).")
        self.computer.modify_load_q(load_q)
        self.__computed = False

    def modify_gen_v(self, gen_v):
        """Per-step generator target voltage magnitude, shape ``(n_simul, n_gen)``, in pu
        (``vm_pu``), NOT kV. Unlike ``modify_gen_p``/``modify_load_p``/``modify_load_q``,
        this does NOT feed the injection (Sbus) -- it only re-seeds ``|V|`` at each
        voltage-regulating generator's regulated bus before that step's solve."""
        gen_v = self._check_2d(gen_v, "gen_v")
        if gen_v.shape[1] != self.grid2op_env.n_gen:
            raise RuntimeError(f"The number of generators on the grid ({self.grid2op_env.n_gen}) "
                               f"differs from the number of columns of gen_v ({gen_v.shape[1]}).")
        self.computer.modify_gen_v(gen_v)
        self.__computed = False

    def set_contingency_lines(self, mask):
        """Per-step powerline contingency mask, shape ``(n_simul, n_line)``, dtype bool.
        ``True`` means "deactivate this powerline for this simulation"."""
        mask = self._check_2d(mask, "mask").astype(dtype=bool, copy=False)
        n_line = len(self.grid2op_env.backend._grid.get_lines())
        if mask.shape[1] != n_line:
            raise RuntimeError(f"The number of powerlines on the grid ({n_line}) "
                               f"differs from the number of columns of the mask ({mask.shape[1]}).")
        self.computer.set_contingency_lines(mask)
        self.__computed = False

    def set_contingency_trafos(self, mask):
        """Per-step trafo contingency mask, shape ``(n_simul, n_trafo)``, dtype bool.
        See :func:`set_contingency_lines`."""
        mask = self._check_2d(mask, "mask").astype(dtype=bool, copy=False)
        n_trafo = len(self.grid2op_env.backend._grid.get_trafos())
        if mask.shape[1] != n_trafo:
            raise RuntimeError(f"The number of trafos on the grid ({n_trafo}) "
                               f"differs from the number of columns of the mask ({mask.shape[1]}).")
        self.computer.set_contingency_trafos(mask)
        self.__computed = False

    def set_contingency_gens(self, mask):
        """Per-step generator contingency mask, shape ``(n_simul, n_gen)``, dtype bool.
        ``True`` means "disconnect this generator for this simulation".

        Unlike :func:`set_contingency_lines` this does not edit the admittance matrix --
        a generator carries no admittance. It removes the generator's active power
        (and, if it does not regulate voltage, its reactive setpoint) from that step's
        injection, re-weights the distributed slack without it, and -- when the **last**
        generator regulating its own bus is taken out -- turns that bus from PV to PQ
        for the step, so its voltage magnitude is solved for instead of held at the
        setpoint. The lost MW is picked up by the slack; use :func:`modify_gen_p` to
        express a redispatch instead.

        The PV/PQ relabelling costs no extra symbolic factorization: every bus that can
        flip is given a voltage-magnitude unknown and a reactive equation once, up
        front, so the Jacobian's sparsity is the union over all the steps, and each step
        merely masks the equation of the buses that are still PV. The whole sweep keeps
        running on a single analysis, as it did before this axis existed.

        A generator that is a controller of a voltage-control group (it regulates a remote
        bus, or a bus such a group holds) leaves its group for the step, the others keep
        regulating. A step taking out every controller of a group regulating a slack bus is
        left out of the batch: ``LimitViolationType.BATCH_UNSUPPORTED``, with the reason in
        ``get_batch_unsupported_reasons()``.
        """
        mask = self._check_2d(mask, "mask").astype(dtype=bool, copy=False)
        if mask.shape[1] != self.grid2op_env.n_gen:
            raise RuntimeError(f"The number of generators on the grid ({self.grid2op_env.n_gen}) "
                               f"differs from the number of columns of the mask ({mask.shape[1]}).")
        self.computer.set_contingency_gens(mask)
        self.__computed = False

    def set_contingency_shunts(self, mask):
        """Per-step shunt contingency mask, shape ``(n_simul, n_shunt)``, dtype bool.
        ``True`` means "disconnect this shunt for this simulation".

        A shunt is an admittance: the step loses its diagonal coefficient of the
        admittance matrix (in DC its active part leaves the injection), as
        :func:`set_contingency_lines` edits it for a powerline. :func:`compute` raises
        with an algorithm running outer loops if the mask names a shunt that regulates a
        voltage (the ShuntVoltageControl loop owns its sections).
        """
        mask = self._check_2d(mask, "mask").astype(dtype=bool, copy=False)
        n_shunt = len(self.grid2op_env.backend._grid.get_shunts())
        if mask.shape[1] != n_shunt:
            raise RuntimeError(f"The number of shunts on the grid ({n_shunt}) "
                               f"differs from the number of columns of the mask ({mask.shape[1]}).")
        self.computer.set_contingency_shunts(mask)
        self.__computed = False

    def set_contingency_loads(self, mask):
        """Per-step load contingency mask, shape ``(n_simul, n_load)``, dtype bool.
        ``True`` means "disconnect this load for this simulation".

        An injection only: the step's own load (:func:`modify_load_p` /
        :func:`modify_load_q`, or the grid's) leaves its injection, and the distributed
        slack makes up the balance (``prebalance_active_power`` shares it OLF-like before the
        solve). A step naming a load in both this mask and its topological action
        (:func:`set_topo_actions`) keeps it out: the contingency wins (see there).
        """
        mask = self._check_2d(mask, "mask").astype(dtype=bool, copy=False)
        if mask.shape[1] != self.grid2op_env.n_load:
            raise RuntimeError(f"The number of loads on the grid ({self.grid2op_env.n_load}) "
                               f"differs from the number of columns of the mask ({mask.shape[1]}).")
        self.computer.set_contingency_loads(mask)
        self.__computed = False

    def _branch_ids(self, ids, container, kind):
        """internal: element ids (ints, or names) of one kind of branch, as an int array"""
        ids = list(ids)
        names = None
        res = []
        for el in ids:
            if isinstance(el, str):
                if names is None:
                    names = {e.name: e.id for e in container}
                if el not in names:
                    raise RuntimeError(f"No {kind} named \"{el}\" on the grid.")
                res.append(names[el])
            else:
                res.append(int(el))
        return np.asarray(res, dtype=np.int32)

    def _branch_param_matrices(self, nb_ids, setter, **matrices):
        """internal: the given matrices checked to shape (n_simul, nb_ids), the missing ones
        all NaN (the grid's value) of that shape"""
        given = {k: v for k, v in matrices.items() if v is not None}
        if nb_ids and not given:
            raise RuntimeError(f"{setter}: give at least one of {', '.join(matrices)}.")
        nb_rows = None
        res = {}
        for name, val in given.items():
            dtype = complex if name in ("h1", "h2") else float
            arr = np.asarray(val, dtype=dtype)
            if arr.ndim != 2 or arr.shape[1] != nb_ids:
                raise RuntimeError(f"{setter}: `{name}` should be a matrix of shape (n_simul, {nb_ids}): "
                                   f"one row per simulation, one column per element named, got shape {arr.shape}.")
            if nb_rows is None:
                nb_rows = arr.shape[0]
            elif arr.shape[0] != nb_rows:
                raise RuntimeError(f"{setter}: `{name}` has {arr.shape[0]} rows, the other matrices {nb_rows}.")
            res[name] = np.ascontiguousarray(arr)
        if nb_rows is None:
            nb_rows = 0
        for name in matrices:
            if name not in res:
                fill = complex(np.nan, np.nan) if name in ("h1", "h2") else np.nan
                res[name] = np.full((nb_rows, nb_ids), fill, dtype=complex if name in ("h1", "h2") else float)
        return res

    def set_line_parameters(self, line_ids, r=None, x=None, h1=None, h2=None):
        """Per-step parameters of some powerlines: the values each simulation gives them.

        Parameters
        ----------
        line_ids:
            The powerlines whose parameters vary (ids, or names), one column each in the
            matrices below. Lightsim2grid's powerline numbering, as
            :func:`set_contingency_lines` (transformers have :func:`set_trafo_parameters`).
        r, x: ``np.ndarray`` of float, shape ``(n_simul, len(line_ids))``
            Series resistance and reactance, in pu.
        h1, h2: ``np.ndarray`` of complex, shape ``(n_simul, len(line_ids))``
            Shunt admittance ``g + j.b`` at side 1 and side 2, in pu.

        Notes
        -----
        Any of the four may be omitted, and a ``NaN`` cell (a complex one when either part is
        ``NaN``) keeps the grid's value: give only ``x`` to vary the reactances. The values mean
        what ``LSGrid.update_powerlines_parameters`` takes: a step
        solves, and reports flows and violations, as the grid would with them. Only the values
        of existing admittance-matrix entries change, so the whole sweep keeps a single symbolic
        factorization. A step that also disconnects the line ignores its parameters.

        Locks / checks the number of simulations, as the other setters. A new call replaces the
        previous one; an empty ``line_ids`` clears it. Raises for an id out of range or named
        twice, a matrix of another shape, an infinite value or ``r`` and ``x`` both 0.
        """
        grid = self.grid2op_env.backend._grid
        ids = self._branch_ids(line_ids, grid.get_lines(), "powerline")
        mats = self._branch_param_matrices(ids.size, "set_line_parameters", r=r, x=x, h1=h1, h2=h2)
        self.computer.set_line_parameters(ids, mats["r"], mats["x"], mats["h1"], mats["h2"])
        self.__computed = False

    def set_trafo_parameters(self, trafo_ids, r=None, x=None, h1=None, h2=None, ratio=None, shift_rad=None):
        """Per-step parameters of some transformers: :func:`set_line_parameters` for the
        transformers, with their ratio and phase shift as well.

        .. warning::
            ``r``, ``x``, ``h1`` and ``h2`` are the values at the **neutral tap**, those
            ``LSGrid.update_trafos_parameters_full`` takes. A
            transformer with tap changers (or an impedance that depends on its shift) gets
            their corrections at their current positions applied on top, exactly as the grid
            does: giving the impedance you read on the transformer at its current tap applies
            that correction twice. Without a tap changer the two are the same.

        Parameters
        ----------
        trafo_ids:
            The transformers whose parameters vary (ids, or names).
        r, x, h1, h2: ``np.ndarray``, shape ``(n_simul, len(trafo_ids))``
            As in :func:`set_line_parameters`, in pu: the **neutral** values, see the warning.
        ratio: ``np.ndarray`` of float, shape ``(n_simul, len(trafo_ids))``
            The ratio, what ``LSGrid.change_ratio_trafo`` takes.
        shift_rad: ``np.ndarray`` of float, shape ``(n_simul, len(trafo_ids))``
            The phase shift, in radian (on side 1), what
            ``LSGrid.change_shift_trafo`` takes.

        Notes
        -----
        A step changing a transformer whose taps an outer loop of the algorithm regulates
        (TransformerVoltageControl, PhaseControl) is left out of the batch
        (``LimitViolationType.BATCH_UNSUPPORTED``, the reason in
        :func:`get_batch_unsupported_reasons`): the loop would move the tap from the grid's
        parameters. Also raises for a ratio that is not positive.
        """
        grid = self.grid2op_env.backend._grid
        ids = self._branch_ids(trafo_ids, grid.get_trafos(), "transformer")
        mats = self._branch_param_matrices(ids.size, "set_trafo_parameters", r=r, x=x, h1=h1, h2=h2,
                                           ratio=ratio, shift_rad=shift_rad)
        self.computer.set_trafo_parameters(ids, mats["r"], mats["x"], mats["h1"], mats["h2"],
                                           mats["ratio"], mats["shift_rad"])
        self.__computed = False

    def _slack_weight_matrix(self, weights, nb_ids, setter):
        """internal: `weights` checked to shape (n_simul, nb_ids), as a float matrix"""
        arr = np.asarray(weights, dtype=float)
        if nb_ids == 0 and arr.size == 0:
            return np.zeros((0, 0), dtype=float)
        if arr.ndim != 2 or arr.shape[1] != nb_ids:
            raise RuntimeError(f"{setter}: `weights` should be a matrix of shape (n_simul, {nb_ids}): "
                               f"one row per simulation, one column per element named, got shape {arr.shape}.")
        return np.ascontiguousarray(arr)

    def set_gen_slack_weights(self, gen_ids, weights):
        """Per-step distributed-slack weights of some generators: the share of the slack each
        simulation gives them.

        Parameters
        ----------
        gen_ids:
            The generators whose weight varies (ids, or names), one column each in ``weights``.
        weights: ``np.ndarray`` of float, shape ``(n_simul, len(gen_ids))``
            Raw (un-normalised) weights, what ``LSGrid.set_gen_slack_weight`` takes. ``0`` takes
            the generator out of that step's slack, ``NaN`` keeps the grid's weight.

        Notes
        -----
        A step solves, and reports its generators' active power and their limit violations, as
        the grid would with those weights: they are values of the Jacobian's slack column, so
        the whole sweep keeps a single symbolic factorization. A step that disconnects a
        generator ignores its weight; a step leaving no participant reports
        ``ActivePowerUnbalanced``, as a one-off solve does.

        The buses that share the slack are the grid's, fixed for the batch. ``compute`` raises
        for a positive weight to a generator on a bus where no unit takes part in the grid's
        slack: let a unit there join the grid's slack (``LSGrid.set_gen_can_join_slack``) and give it
        ``0`` in the steps where it should take no share. It also raises for a positive weight
        to a generator the step's topological action moves or reactivates. With
        ``prebalance_active_power`` the bounded pre-pass shares with the step's weights too. Under
        outer loops (``NROuter_*``) the DistributedSlack loop shares with them: only a generator
        that can take part in the grid's slack may get a positive weight in a step keeping it
        connected, and with
        ``init_from_n_powerflow`` such a step starts from the grid's targets, not from where the
        "n" solve's loops left them (see the warning in :ref:`sweep_slack_weights`).

        Locks / checks the number of simulations, as the other setters. A new call replaces the
        previous one; an empty ``gen_ids`` clears it. Raises for an id out of range or named
        twice, a matrix of another shape, or a weight that is negative or infinite.

        See :ref:`sweep_slack_weights` for an example.
        """
        grid = self.grid2op_env.backend._grid
        ids = self._branch_ids(gen_ids, grid.get_generators(), "generator")
        self.computer.set_gen_slack_weights(ids, self._slack_weight_matrix(weights, ids.size, "set_gen_slack_weights"))
        self.__computed = False

    def set_storage_slack_weights(self, storage_ids, weights):
        """Per-step distributed-slack weights of some storage units: :func:`set_gen_slack_weights`
        for the storage units (``LSGrid.set_storage_slack_weight``).

        Parameters
        ----------
        storage_ids:
            The storage units whose weight varies (ids, or names).
        weights: ``np.ndarray`` of float, shape ``(n_simul, len(storage_ids))``
            As in :func:`set_gen_slack_weights`.
        """
        grid = self.grid2op_env.backend._grid
        ids = self._branch_ids(storage_ids, grid.get_storages(), "storage unit")
        self.computer.set_storage_slack_weights(ids, self._slack_weight_matrix(weights, ids.size,
                                                                               "set_storage_slack_weights"))
        self.__computed = False

    def _set_element_mask(self, setter, mask, container, kind):
        """internal: a per-step mask of the elements of one kind of the grid"""
        mask = self._check_2d(mask, "mask").astype(dtype=bool, copy=False)
        if mask.shape[1] != len(container):
            raise RuntimeError(f"The number of {kind} on the grid ({len(container)}) "
                               f"differs from the number of columns of the mask ({mask.shape[1]}).")
        getattr(self.computer, setter)(mask)
        self.__computed = False

    def set_contingency_sgens(self, mask):
        """Per-step static generator contingency mask, shape ``(n_simul, n_sgen)``, dtype bool.
        ``True`` means "disconnect this static generator for this simulation".

        An injection only: the step's active power (:func:`modify_sgen_p`, or the grid's) and
        the reactive setpoint leave the injection, and the distributed slack makes up the balance.
        """
        self._set_element_mask("set_contingency_sgens", mask, self.grid2op_env.backend._grid.get_static_generators(),
                               "static generators")

    def set_contingency_storages(self, mask):
        """Per-step storage unit contingency mask, shape ``(n_simul, n_storage)``, dtype bool.
        ``True`` means "disconnect this storage unit for this simulation".

        It leaves the step's injection and its share of the distributed slack; the last
        controller of a bus turns that bus PQ for the step. A step tripping one on a bus a
        control group holds is left out of the batch (``LimitViolationType.BATCH_UNSUPPORTED``),
        and a step naming a unit in both this mask and its topological action keeps it out: the
        contingency wins (see :func:`set_topo_actions`).
        """
        self._set_element_mask("set_contingency_storages", mask, self.grid2op_env.backend._grid.get_storages(),
                               "storage units")

    def set_contingency_svcs(self, mask):
        """Per-step static var compensator contingency mask, shape ``(n_simul, n_svc)``, dtype bool.
        ``True`` means "disconnect this SVC for this simulation": its fixed reactive injection
        and its b0 leave the step, and one regulating a voltage its control group.

        A step tripping one that carries a standby automaton or was frozen at a reactive limit is
        left out of the batch (``LimitViolationType.BATCH_UNSUPPORTED``).
        """
        self._set_element_mask("set_contingency_svcs", mask, self.grid2op_env.backend._grid.get_svcs(),
                               "static var compensators")

    def set_contingency_hvdcs(self, mask):
        """Per-step hvdc line contingency mask, shape ``(n_simul, n_hvdc)``, dtype bool.
        ``True`` means "disconnect this line for this simulation": both its converter stations
        leave the step's injection, the bus a regulating one was the last to hold turning PQ.

        With a DC algorithm, a step tripping one in AC emulation is left out of the batch
        (``LimitViolationType.BATCH_UNSUPPORTED``).
        """
        self._set_element_mask("set_contingency_hvdcs", mask, self.grid2op_env.backend._grid.get_dclines(),
                               "hvdc lines")

    def set_topo_actions(self, actions):
        """One topological action per row, played by that row on top of its injections
        and contingency masks.

        ``actions`` is a list (one entry per simulation) of grid2op actions -- ``set_bus``
        and ``set_line_status`` only, see
        :func:`lightsim2grid.lightEnv.topo_action_from_grid2op` -- or of
        :class:`lightsim2grid.lightEnv.TopoAction`; mixing both is fine, and an action
        that changes nothing is a plain row. Every action is checked against the grid:
        an element that does not exist, a busbar that does not exist (eg ``-2``), an
        unsupported modification (``change_bus``, ``redispatch``, ...) or a contradiction
        raises a ``ValueError`` naming the action, and nothing is registered.

        A row plays disconnections (a line or trafo by ``set_line_status`` ``-1`` or
        ``set_bus`` ``-1`` on one of its ends, a generator, a load or a storage unit by
        ``set_bus`` ``-1``), reconnections and moves between busbars (``set_bus`` to a
        busbar, ``set_line_status`` ``1``): a bus created or merged. A disconnection is
        played exactly as :func:`set_contingency_lines` / :func:`set_contingency_trafos`
        / :func:`set_contingency_gens` do it. An element a row names in both a mask and
        its action stays out, whatever the action says of it, and the rest of the action
        applies: the contingency wins (a remedial action does not repair what the
        contingency tripped).

        The whole sweep keeps running on one symbolic analysis: the solver labelling is
        built for the union of the buses the rows use, the admittance entries a row
        writes are reserved up front, and a row is value edits only -- its coefficients,
        its injections, the PV pinning of the buses whose generators it moves, and the
        masking of the union buses it leaves empty (an element alone on a busbar is an
        island of one: that bus is masked and its injection left out). Refused by
        :func:`compute` for now: moving or reactivating a slack participant, a generator
        on a slack bus or one that regulates a remote bus, a storage unit that regulates
        voltage, a branch with one end open in the base grid put back on, ``keep_jacobian``
        with a generator move or reactivation, and the DC algorithm. :attr:`compute_physical_violations` follows the row: a generator the
        row moves or reactivates is checked on the bus the row gives it.

        With actions, the angle reference is chosen as with :attr:`handle_disconnected_grid`:
        with a distributed slack, the voltages may agree with a one-off ``ac_pf`` only up to a
        rotation (see :func:`get_voltages`).
        """
        from lightsim2grid.lightEnv import TopoAction, topo_action_from_grid2op
        from grid2op.Action import BaseAction
        converted = []
        for i, act in enumerate(actions):
            if isinstance(act, TopoAction):
                converted.append(act)
            elif isinstance(act, BaseAction):
                try:
                    converted.append(topo_action_from_grid2op(act))
                except (ValueError, TypeError) as exc_:
                    raise ValueError(f"ScenarioSweep.set_topo_actions: action {i} is invalid: {exc_}") from exc_
            else:
                raise ValueError(f"ScenarioSweep.set_topo_actions: action {i} is invalid: expected a grid2op "
                                 f"action or a TopoAction, got a {type(act)}")
        self.computer.set_topo_actions(converted)
        self.__computed = False

    def compute(self, v_init=None, max_iter=None, tol=None, ignore_errors=False):
        """
        Run the batch: one powerflow per simulation, using whatever was set by the
        ``modify_*`` / ``set_contingency_*`` setters. Raises if nothing was ever set.

        ``max_iter`` / ``tol`` default to the backend's own values
        (``self.grid2op_env.backend.max_it`` / ``.tol``) when not given. ``tol`` is in MVA
        (not in per unit), as for :attr:`lightsim2grid.lightSimBackend.LightSimBackend.tol`.
        """
        if v_init is None:
            v_init_comp = self.grid2op_env.backend.V
        else:
            v_init_comp = 1.0 * v_init  # make a copy !
        if max_iter is None:
            max_iter = self.grid2op_env.backend.max_it
        if tol is None:
            tol = self.grid2op_env.backend.tol
        self.computer.compute(v_init_comp, max_iter, tol)
        status = self.computer.get_status()
        if status != 1 and not ignore_errors:
            raise RuntimeError(f"Some error occurred, the powerflow has diverged after {self.computer.nb_solved()} step(s)")
        elif status != 1:
            warnings.warn(f"Some error occurred, the powerflow has diverged after {self.computer.nb_solved()} step(s)")
        self.__computed = True

    def get_voltages(self):
        """Complex voltage, at each bus, for each simulation. Must be called after ``compute()``.

        The angles are measured from one bus for the whole batch, :func:`get_angle_ref_bus`,
        which need not be the one a one-off ``ac_pf`` takes: when some row strands the grid's
        angle reference and the user did not set one (``LSGrid.set_angle_ref_bus``), a row may
        agree with ``ac_pf`` only up to a rotation (see :func:`get_angle_ref_bus`).
        """
        if not self.__computed:
            raise RuntimeError("This function can only be used if compute() has been successfully called")
        return self.computer.get_voltages()

    def compute_A(self):
        """
        Current flows (in Amps, A) at the origin (for powerline) / high voltage (for
        transformer) side, per simulation. Does not recompute the voltages; you must
        call ``compute()`` first.
        """
        if not self.__computed:
            raise RuntimeError("This function can only be used if compute() has been successfully called")
        ampss = self.computer.compute_flows()
        return 1000. * ampss

    def compute_P(self):
        """
        Active power flows (in MW) at the origin (for powerline) / high voltage (for
        transformer) side, per simulation. Does not recompute the voltages; you must
        call ``compute()`` first.
        """
        if not self.__computed:
            raise RuntimeError("This function can only be used if compute() has been successfully called")
        mws = self.computer.compute_power_flows()
        return mws

    def get_flows(self, v_init=None, max_iter=None, tol=None, ignore_errors=False):
        """
        Run ``compute()`` (using whatever was set by the setters) then retrieve the
        active power / current / voltage results for every simulation, in one call.

        Each row of the resulting flow matrix corresponds to a simulation.
        """
        self.compute(v_init, max_iter, tol, ignore_errors)
        amps = self.compute_A()
        Ps = self.compute_P()
        Vs = self.get_voltages()
        return Ps, amps, Vs

    def get_violations(self):
        """Per row (same order as every ``modify_*`` / ``set_contingency_*`` input):
        list of :class:`LimitViolation`. Requires :attr:`compute_limit_violations` to
        be ``True`` (raises otherwise). Prefer :func:`run` for a structured result --
        this is the raw passthrough. See
        :attr:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.compute_limit_violations`'s
        note on the sentinel entry a non-converged row carries (there is no separate
        ``converged`` here, by design -- see :attr:`compute_limit_violations`).
        """
        return self.computer.get_violations()

    def get_batch_unsupported_reasons(self):
        """Per row: why the batch could not solve it, or an empty string for a row it
        supports. Such a row is reported with a ``LimitViolationType.BATCH_UNSUPPORTED`` violation
        (with :attr:`compute_limit_violations`) and a zero row of voltages, instead of making
        :func:`compute` raise."""
        return self.computer.get_batch_unsupported_reasons()

    def get_violations_n(self):
        """List of :class:`LimitViolation` for the pre-batch ("n") case (no injection
        change, no contingency) shared by every row. Requires
        :attr:`compute_limit_violations` to be ``True`` (raises otherwise)."""
        return self.computer.get_violations_n()

    def get_physical_violations(self):
        """Per row: the list of :class:`LimitViolation` of the physical limits that row's
        solution leaves -- ``element_type`` ``BUS`` with ``violation_type`` ``LOW_Q`` /
        ``HIGH_Q`` (the reactive capability of the machines holding that bus),
        ``element_type`` ``GENERATOR`` with ``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q``
        (a flagged PQ generator that would regulate again, ``value`` / ``limit`` in kV),
        ``element_type`` ``SVC`` with ``LOW_VOLTAGE_SVC_STANDBY`` / ``HIGH_VOLTAGE_SVC_STANDBY``
        (a flagged idle standby SVC its automaton would switch on, ``value`` / ``limit`` in
        kV), ``element_type`` ``GENERATOR`` with ``LOW_VOLTAGE_REMOTE_CONTROL`` /
        ``HIGH_VOLTAGE_REMOTE_CONTROL`` (a remote voltage controller whose own bus leaves the
        realistic range, ``value`` / ``limit`` in kV), ``element_type`` ``HVDC`` with
        ``HIGH_P`` and ``side`` naming the direction (the active power of an angle-droop hvdc
        line), ``element_type`` ``HVDC`` with ``HVDC_AC_EMULATION_RELEASE`` and ``side`` the
        direction it is frozen in (a flagged frozen line whose droop would ask for less than
        its limit, ``value`` / ``limit`` in MW), or ``element_type`` ``GENERATOR`` /
        ``STORAGE`` with ``LOW_P`` / ``HIGH_P`` (the distributed slack). Every entry has
        ``category == ViolationCategory.PHYSICAL``, or ``ViolationCategory.CONTROL`` for a
        control the solution does not apply (the flagged unit and the standby SVC).

        A row that did not converge has an **empty** entry, not a sentinel (unlike
        :func:`get_violations`) -- use ``self.computer.converged_mask()`` to tell that from
        "converged, no violation". Requires :attr:`compute_physical_violations` to be
        ``True`` (raises otherwise); :func:`run` returns the same lists in a structured
        result.
        """
        return self.computer.get_physical_violations()

    def get_physical_violations_n(self):
        """Same as :func:`get_physical_violations`, for the pre-batch ("n") case. Empty if
        that solve did not converge. Requires :attr:`compute_physical_violations` to be
        ``True``."""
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

    def get_angle_ref_bus(self):
        """The angle reference (gridmodel bus id) the last computation solved its rows with: the
        one the user set on the grid (``LSGrid.set_angle_ref_bus``), or else, with
        :attr:`handle_disconnected_grid` or topological actions (:func:`set_topo_actions`), the
        bus the fewest rows strand, the grid's own angle reference among them if it is one, else
        the grid's selection rule among them, or else the grid's angle reference. ``-1`` before a
        computation.

        A one-off ``ac_pf`` takes the grid's angle reference (``LSGrid.get_angle_ref_bus``). When
        some row strands it and the user did not set it, the two differ: a row then agrees with
        ``ac_pf`` up to a rotation (every angle shifted by the same amount; moduli, angle
        differences and flows are the same). Set the reference on the grid
        (``LSGrid.set_angle_ref_bus``) before building the sweep to compare the angles directly."""
        return self.computer.get_angle_ref_bus()

    def get_row_angle_ref_bus(self):
        """Per row of the last computation, the bus (gridmodel id) its angles are measured
        from: :func:`get_angle_ref_bus` for a row with a converged solution, ``-1`` for the
        others."""
        return self.computer.get_row_angle_ref_bus()

    @staticmethod
    def _row_converged(limit_violations) -> bool:
        """No ``converged()`` / ``converged_n()`` on ScenarioSweep by design (see
        :attr:`compute_limit_violations`) -- recovers the same boolean from
        :func:`get_violations` / :func:`get_violations_n` alone: a non-converged row
        always carries exactly one ``ViolationElementType.GRID``-typed entry."""
        return not any(v.element_type == ViolationElementType.GRID for v in limit_violations)

    def run(self) -> SecurityAnalysisResult:
        """
        Run this batch (calling :func:`compute` if not already done) and report, for
        the pre-batch ("n") case and for each row, the list of limit violations --
        same return type as
        :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.run`, reusing
        the very same :class:`PreContingencyResult` / :class:`ContingencyResult` /
        :class:`SecurityAnalysisResult` dataclasses so callers can handle either
        result the same way.

        Requires :attr:`compute_limit_violations` to be ``True`` (set via
        ``this_instance.compute_limit_violations = True`` -- there is no constructor
        argument for it, unlike :class:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis`),
        else a ``RuntimeError`` is raised. ``physical_violations`` is filled as well when
        :attr:`compute_physical_violations` is on, and is an empty list otherwise -- it is
        kept apart from ``limit_violations`` because those are PHYSICAL statements (the
        solution is unreachable) or CONTROL ones (a control it does not apply) rather than
        operational ones.

        Unlike :func:`lightsim2grid.contingencyAnalysis.ContingencyAnalysis.run`,
        rows are already in caller-set order here (no dedup / reordering concept,
        since ``ScenarioSweep`` rows are independent scenarios, not a *set* of
        contingencies) -- and every ``ContingencyResult.contingency_name`` is
        ``None`` (no such concept on ``ScenarioSweep``); ``element_ids`` /
        ``element_names`` are instead the branches that row disconnects, through its
        ``set_contingency_lines`` / ``set_contingency_trafos`` masks and its topological
        action together.
        """
        if not self.computer.compute_limit_violations:
            raise RuntimeError("`run` requires `compute_limit_violations=True`, set via "
                               "`this_instance.compute_limit_violations = True` before `compute()`.")
        if not self.__computed:
            # a per-row failure (a contingency that islands the grid, a diverging row,
            # ...) is exactly what this method's own sentinel-violation reporting (see
            # get_violations()/_row_converged above) exists to surface -- do not let
            # compute()'s default RuntimeError pre-empt that. Unlike
            # ContingencyAnalysis (whose C++ side throws unconditionally on a
            # diverging pre-batch "n" case, since every contingency is meaningless
            # relative to it), a diverging "n" case here only sets status=0 like any
            # other row failure -- ignore_errors=True lets it through too, and it is
            # still faithfully reported: the n-divergence fix stamps a GRID/DIVERGENCE
            # sentinel into get_violations_n() rather than leaving it an empty list.
            self.compute(ignore_errors=True)

        violations_n = list(self.computer.get_violations_n())
        # the physical-limit checks are a separate opt-in: an empty list where they are off
        # (see PreContingencyResult.physical_violations)
        with_phys = self.computer.compute_physical_violations
        phys_n = list(self.computer.get_physical_violations_n()) if with_phys else []
        phys = self.computer.get_physical_violations() if with_phys else None
        pre_contingency_result = PreContingencyResult(
            converged=self._row_converged(violations_n),
            limit_violations=violations_n,
            physical_violations=phys_n,
        )

        violations = self.computer.get_violations()
        nb_steps = len(violations)

        post_contingency_results = []
        for row_id in range(nb_steps):
            row_violations = list(violations[row_id])
            # the masks and the row's topological action together (the C++ side merges
            # them; it needs the compute() that just ran)
            element_ids = [int(el_id) for el_id in self.computer.get_row_disconnected_branches(row_id)]
            post_contingency_results.append(ContingencyResult(
                element_ids=element_ids,
                element_names=[str(self.grid2op_env.name_line[el_id]) for el_id in element_ids],
                contingency_name=None,
                converged=self._row_converged(row_violations),
                limit_violations=row_violations,
                physical_violations=list(phys[row_id]) if phys is not None else [],
            ))
        return SecurityAnalysisResult(pre_contingency_result, post_contingency_results)

    def clear(self):
        """Clear everything, as if nothing had ever been set / computed."""
        self.computer.clear()
        self.__computed = False

    def close(self):
        """permanently close the object"""
        self.grid2op_env.close()
        self.clear()
        self.computer.close()
