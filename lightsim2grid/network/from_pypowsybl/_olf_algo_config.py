# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The Newton step scaling OpenLoadFlow would use with some pypowsybl loadflow parameters, as
the step-scaling policy of a lightsim2grid Newton-Raphson (its AC :class:`AlgoConfig`).

OpenLoadFlow picks it with ``stateVectorScalingMode`` (``StateVectorScaling.fromMode``):

- ``NONE``: the full Newton step, lightsim2grid's ``NoScaling``;
- ``MAX_VOLTAGE_CHANGE``: the whole step is scaled down so that no voltage magnitude moves by
  more than ``maxVoltageChangeStateVectorScalingMaxDv`` (pu) and no angle by more than
  ``maxVoltageChangeStateVectorScalingMaxDphi`` (rad) -- what lightsim2grid's
  ``MaxVoltageChange`` does with ``max_dVm`` and ``max_dVa``;
- ``LINE_SEARCH``: the step is divided by ``lineSearchStateVectorScalingStepFold`` until the
  mismatch norm decreases, at most ``lineSearchStateVectorScalingMaxIteration`` times, the
  last step tried being kept. lightsim2grid's ``LineSearch`` backtracks the same way
  (``ls_rho = 1 / stepFold``, ``ls_max_iter = maxIteration``, the last step kept too), but
  accepts a step on Armijo's sufficient decrease (``ls_c``, left as it is) rather than on any
  decrease, and its mismatch vector is its own system's, not OpenLoadFlow's equation vector
  (which also holds the voltage target and phase reference equations). The two take the same
  steps on most iterations, not always.

As for the outer loops, a provider parameter left unset takes the installed OpenLoadFlow's
default, not lightsim2grid's (``NoScaling``): the builds of pypowsybl do not all ship the same
one, and where it is ``MAX_VOLTAGE_CHANGE`` a bare ``lf.Parameters()`` damps the step.
"""

from typing import NamedTuple, Optional

import pypowsybl.loadflow as _lf

from lightsim2grid.lightsim2grid_cpp import AlgoConfig, ScalingPolicyType

from ._olf_outer_loops import _Reader

# positions in the AlgoConfig of the Newton-Raphson algorithms (NRAlgo::get_config), the
# NROuter_* ones appending theirs after these
_INT_SCALING_POLICY = 0
_INT_LS_MAX_ITER = 2
_REAL_MAX_DVA = 0
_REAL_MAX_DVM = 1
_REAL_LS_RHO = 3
_NR_MIN_INT_PARAMS = 5
_NR_MIN_REAL_PARAMS = 7

_OLF_MODES = {
    "NONE": ScalingPolicyType.NoScaling,
    "MAX_VOLTAGE_CHANGE": ScalingPolicyType.MaxVoltageChange,
    "LINE_SEARCH": ScalingPolicyType.LineSearch,
}


class OlfStepScaling(NamedTuple):
    """The Newton step scaling OpenLoadFlow would use (see :func:`olf_step_scaling`). A
    parameter is ``None`` when the installed pypowsybl does not know it: the algorithm keeps
    its own value then."""

    #: :class:`lightsim2grid.algorithm.ScalingPolicyType`, from ``stateVectorScalingMode``
    policy: ScalingPolicyType
    #: the largest angle change of a step (rad), ``maxVoltageChangeStateVectorScalingMaxDphi``
    max_dVa: Optional[float]
    #: the largest voltage magnitude change of a step (pu), ``maxVoltageChangeStateVectorScalingMaxDv``
    max_dVm: Optional[float]
    #: the most times a step is shortened, ``lineSearchStateVectorScalingMaxIteration``
    ls_max_iter: Optional[int]
    #: what a step is multiplied by each time, ``1 / lineSearchStateVectorScalingStepFold``
    ls_rho: Optional[float]

    def apply_to(self, config: AlgoConfig) -> AlgoConfig:
        """``config`` (the AC :class:`AlgoConfig` of a Newton-Raphson algorithm) with this
        step scaling, everything else as it is. ``config`` itself is not modified."""
        int_params, real_params = list(config.int_params), list(config.real_params)
        if len(int_params) < _NR_MIN_INT_PARAMS or len(real_params) < _NR_MIN_REAL_PARAMS:
            raise ValueError("OlfStepScaling.apply_to: not the configuration of a Newton-Raphson algorithm "
                             f"({len(int_params)} integer and {len(real_params)} real parameters, expected "
                             f"at least {_NR_MIN_INT_PARAMS} and {_NR_MIN_REAL_PARAMS})")
        int_params[_INT_SCALING_POLICY] = int(self.policy)
        # every parameter, whatever the policy: a later switch of policy keeps OpenLoadFlow's
        if self.max_dVa is not None:
            real_params[_REAL_MAX_DVA] = float(self.max_dVa)
        if self.max_dVm is not None:
            real_params[_REAL_MAX_DVM] = float(self.max_dVm)
        if self.ls_max_iter is not None:
            int_params[_INT_LS_MAX_ITER] = int(self.ls_max_iter)
        if self.ls_rho is not None:
            real_params[_REAL_LS_RHO] = float(self.ls_rho)
        res = AlgoConfig()
        res.int_params = int_params
        res.real_params = real_params
        return res


def olf_step_scaling(parameters: Optional[_lf.Parameters] = None) -> OlfStepScaling:
    """The Newton step scaling OpenLoadFlow would use with ``parameters``: its
    ``stateVectorScalingMode`` as a lightsim2grid
    :class:`~lightsim2grid.algorithm.ScalingPolicyType`, with the parameters of the
    ``MAX_VOLTAGE_CHANGE`` and ``LINE_SEARCH`` modes.

    =============================================== ==========================================
    OpenLoadFlow provider parameter                 lightsim2grid
    =============================================== ==========================================
    ``stateVectorScalingMode = NONE``               ``ScalingPolicyType.NoScaling``
    ``stateVectorScalingMode = MAX_VOLTAGE_CHANGE`` ``ScalingPolicyType.MaxVoltageChange``
    ``stateVectorScalingMode = LINE_SEARCH``        ``ScalingPolicyType.LineSearch``
    ``maxVoltageChangeStateVectorScalingMaxDphi``   ``max_dVa`` (rad)
    ``maxVoltageChangeStateVectorScalingMaxDv``     ``max_dVm`` (pu)
    ``lineSearchStateVectorScalingMaxIteration``    ``ls_max_iter``
    ``lineSearchStateVectorScalingStepFold``        ``ls_rho = 1 / stepFold``
    =============================================== ==========================================

    ``MAX_VOLTAGE_CHANGE`` and ``NONE`` are the same as OpenLoadFlow's. ``LINE_SEARCH`` is
    close but not identical: lightsim2grid's line search accepts a step on Armijo's sufficient
    decrease, OpenLoadFlow's on any decrease, of a mismatch vector that is not quite the same.

    Parameters
    ----------
    parameters: ``pypowsybl.loadflow.Parameters``, optional
        The OpenLoadFlow parameters. ``None`` (default): the defaults of the installed
        pypowsybl. A provider parameter left unset takes the installed OpenLoadFlow's default,
        not lightsim2grid's: where that default is ``MAX_VOLTAGE_CHANGE``, a bare
        ``lf.Parameters()`` damps the step.

    Returns
    -------
    :class:`OlfStepScaling`
    """
    if parameters is None:
        parameters = _lf.Parameters()
    read = _Reader(parameters)
    # no such parameter: a pypowsybl from before OpenLoadFlow scaled its steps
    mode = read.str("stateVectorScalingMode", "NONE").upper()
    if mode not in _OLF_MODES:
        raise ValueError(f"olf_step_scaling: unknown OpenLoadFlow stateVectorScalingMode {mode!r} "
                         f"(expected one of {sorted(_OLF_MODES)})")
    step_fold = read.float("lineSearchStateVectorScalingStepFold", None)
    if step_fold is not None and not step_fold > 1.:
        raise ValueError("olf_step_scaling: lineSearchStateVectorScalingStepFold must be > 1 "
                         f"(the step is divided by it), got {step_fold}")
    return OlfStepScaling(
        policy=_OLF_MODES[mode],
        max_dVa=read.float("maxVoltageChangeStateVectorScalingMaxDphi", None),
        max_dVm=read.float("maxVoltageChangeStateVectorScalingMaxDv", None),
        ls_max_iter=read.int("lineSearchStateVectorScalingMaxIteration", None),
        ls_rho=None if step_fold is None else 1. / step_fold)


def _is_newton(grid) -> bool:
    name = grid.get_algo_name()
    cfg = grid.get_ac_algo_config()
    return (name.startswith("NR") and len(cfg.int_params) >= _NR_MIN_INT_PARAMS
            and len(cfg.real_params) >= _NR_MIN_REAL_PARAMS)


def set_olf_algo_config(grid, parameters: Optional[_lf.Parameters] = None) -> None:
    """Make the AC algorithm of ``grid`` scale its Newton steps as OpenLoadFlow would with
    ``parameters`` (see :func:`olf_step_scaling`); the rest of its configuration is kept.
    ``None`` (default): the defaults of the installed pypowsybl.

    The AC algorithm must be a Newton-Raphson one (``NR_*``, ``NRSing_*``, ``NROuter_*``...).

    With :func:`lightsim2grid.network.LSGrid.set_uniform_voltage_start` on, the first step
    of each solve stays a full one, whatever the policy, where OpenLoadFlow scales it too.

    .. warning::
        The step scaling is the algorithm's configuration, and
        :func:`lightsim2grid.network.LSGrid.change_algorithm` starts from the new algorithm's
        own (``NoScaling``): call this again after changing the AC algorithm.

        .. code-block:: python

            grid = init_from_pypowsybl(net, olf_parameters=params)   # already applied
            grid.change_algorithm("NROuter_KLU")                     # reset to NoScaling
            set_olf_algo_config(grid, params)                        # OpenLoadFlow's again
    """
    if not _is_newton(grid):
        raise ValueError(f"set_olf_algo_config: the AC algorithm {grid.get_algo_name()!r} is not a "
                         "Newton-Raphson, it has no step scaling")
    grid.set_ac_algo_config(olf_step_scaling(parameters).apply_to(grid.get_ac_algo_config()))
