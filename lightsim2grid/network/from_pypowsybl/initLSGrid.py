# Copyright (c) 2023-2025, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""Use the pypowsybl converter to properly initialize a LSGrid c++ object.

``init`` orchestrates one phase per element type, each factored into its own
``_aux_add_*.py`` module (mirroring the ``from_pandapower`` / ``from_powermodels``
converters' layout): buses/substations first (every other phase depends on its
``voltage_levels``/``bus_df``/``first_bus_per_vl`` output to resolve its own
elements' buses), then generators, loads, lines, transformers, shunts, SVCs,
HVDC lines, storage units, and finally slack assignment.
"""

import warnings
from typing import Dict, Iterable, Optional, Union

import numpy as np
import pandas as pd
import pypowsybl as pypo

from ...lightsim2grid_cpp import LSGrid, TerminalKind  # type: ignore

from ._aux_common import _aux_ensure_net_pu, _aux_get_operational_limits_current
from ._aux_add_buses import _aux_add_buses
from ._aux_regulated_element import RegulatedElements, _aux_busbar_sections
from ._aux_add_generators import _aux_add_generators
from . import _olf_rules
from ._olf_rules import OlfLoadingParameters
from ._olf_outer_loops import set_olf_outer_loops
from ._olf_algo_config import set_olf_algo_config
from ._aux_add_slack import _aux_olf_slack_participation
from ._aux_add_loads import _aux_add_loads
from ._aux_add_lines import _aux_add_lines
from ._aux_add_trafos import _aux_add_trafos
from ._aux_add_shunts import _aux_add_shunts
from ._aux_add_svc import _aux_add_svc
from ._aux_add_hvdc import _aux_add_hvdc
from ._aux_add_storage import _aux_add_storage
from ._aux_add_slack import _aux_add_slack
from ._aux_add_detailed_topology import (_aux_detailed_topology_wanted,
                                         _aux_scan_detailed_topology,
                                         _aux_add_detailed_topology)
from lightsim2grid.network._default_algorithms import use_fastest_default_algorithms

# tells "not given" apart from an explicit None (which 1.2.0 read as "check nothing")
_NOT_GIVEN = object()


def init(net : pypo.network.Network,
         gen_slack_id: Union[int, str, Iterable[str], Dict[str, float]] = None,
         slack_bus_id: int = None,
         sn_mva : float = 100.,  # only used if not present in the grid
         sort_index : bool =True,
         f_hz : float = 50.,  # unused
         net_pu : Optional[pypo.network.Network] = None,
         only_main_component : bool =True,
         return_sub_id: bool=False,
         n_busbar_per_sub: Optional[int]=None,  # new in 0.9.1
         buses_for_sub:Optional[bool]=None,  # new in 0.9.1
         init_vm_pu:float=1.06,
         keep_half_open_lines: bool=False,
         convert_dangling_lines: bool=False,
         fuse_zero_impedance_branches: bool=False,
         zero_impedance_threshold_pu: float=1e-8,
         battery_active_power_control: str="auto",
         can_be_pv=None,
         slack_held_at_limit=None,
         slack_held_at_limit_overshoot=None,
         hvdc_ac_emulation_frozen=None,
         olf_rules=False,
         olf_parameters=None,
         remote_voltage_control_vm_range=_NOT_GIVEN,  # deprecated in 1.3.0, ignored
         detailed_topology: Union[bool, str]=False,
         ) -> LSGrid:
    """
    This function is available under the `init_from_pypowsybl` in lightsim2grid


    .. code-block:: python

        from lightsim2grid.network import init_from_pypowsybl

    .. warning::
        It is not available if the `pypowsybl` python package is not installed.

    :param net: The pypowsybl network
    :type net: pypo.network.Network

    :param gen_slack_id: The generator(s) that can join the active power balancing (by id
        (int) or by name (str)), a list of them, or a ``{name: weight}`` dict, a
        ``(name, weight)`` tuple. The bus of the first one is the angle reference. ``None``
        (default, with ``slack_bus_id`` ``None`` too): OpenLoadFlow's distributed slack, its
        participants (generators and batteries) with its key, the angle reference on its slack
        bus (the network's ``slackTerminal`` extension, else the grid's rule,
        ``LSGrid.choose_angle_ref_bus``).
    :type gen_slack_id: Union[int, str]

    :param slack_bus_id: If you don't provide a generator ID as a slack bus, you can
            provide a bus id (int): the generators on it join with equal weights, and it is
            the angle reference. We do not recommend setting the slack this way.
    :type slack_bus_id: int

    :param sn_mva: The nominal apparent power used when converting the grid to
                   per unit. It is only used if the pypowsybl grid
                   has no `_nominal_apparent_power` attribute.
                   **Advanced usage**.
    :type sn_mva: float

    :param sort_index: Whether you want to sort the indexes of all the
                       pypowsybl tables (*eg* get_loads() or *get_buses()*) or not.
                       Sorting the grid tables is preferable if you want to be
                       "future proof" and don't want to depend on pandas version
                       (same order is guaranteed). Not sorting the grid will give
                       easier comparison of results with pypowsybl.
    :type sn_mva: bool

    :param f_hz: Not used currently (frequency of the grid)
    :type net_pu: float

    :param net_pu: If you have already converted the grid in "per unit" then
                   you can pass it as the `net_pu` argument. Otherwise this
                   function will do it.
                   **Advanced usage**.
    :type net_pu: Optional[pypo.network.Network]

    :param only_main_component: If this is True, then only the main component (*ie*
                                the one containing the slack bus) will be used. All
                                equipments not part of this component will be
                                deactivated (switched-off). **NB** currently
                                lightsim2grid will diverge if the grid is not connected,
                                this option might then "hide" some equipements from
                                the grid (silently) but you have higher chances of
                                convergence.
    :type only_main_component: bool

    :param return_sub_id: **Advanced usage**. If you want to retrieve the id of the
                          equipments as "tables". Used only for `LightSimBackend`
    :type return_sub_id: bool

    :param n_busbar_per_sub: Currently, lightsim2grid works well with a constant
                             number of independant buses that can be made at each
                             substations. It can be infered from the grid or
                             set with this attribute. We recommend to leave it
                             to `None` (which corresponds to the "infer it from
                             the grid" behaviour) in most cases.
    :type n_busbar_per_sub: Optional[int]

    :param buses_for_sub: Whether the lightsim2grid substation will correspond to buses
                          of the pypowsybl grid (if buses_for_sub is `True`).
                          Alternatively, if buses_for_sub is `False`, the
                          lightsim2grid susbtation will correspond to
                          pypowsybl voltage level (read from net.get_voltage_levels()).
                          buses_for_sub==`True` is a "legacy" behaviour.
    :type buses_for_sub: bool

    :param init_vm_pu: The voltage magnitude with which the init vector of AC powerflow
                       will be set.
    :type init_vm_pu: float

    :param keep_half_open_lines: If True, a powerline or transformer connected on only
                       one terminal (``connected1 != connected2``, *eg* a dangling
                       boundary stub in a real grid) is modeled as "half-open": the
                       energized side is kept in the admittance matrix and the open end
                       is Kron-reduced out, instead of deactivating the whole branch.
                       This sets ``synch_status_both_side=False`` on the returned model,
                       so a later one-sided topology change is no longer mirrored to the
                       other side. Branches disconnected on *both* sides are still fully
                       deactivated. Default False (whole-branch deactivation, as before).
    :type keep_half_open_lines: bool

    :param convert_dangling_lines: If True, every IIDM ``DanglingLine`` (*eg*
                       produced by ``network.reduce_by_ids_and_depths(...,
                       with_boundary_lines=True)`` when zooming into a
                       sub-area) is converted to its equivalent branch +
                       constant-power load: a fictitious 1-bus "substation" at
                       the boundary end, a line carrying the dangling line's own
                       r/x/g/b (shunt entirely on the local side, matching
                       transformers' single ``h``), and a load consuming its
                       p0/q0. Without this (the default), dangling lines are
                       silently ignored -- fine for real full grids, which
                       never have any, but it drops a real boundary injection
                       (can be hundreds of MW) whenever they do appear. Off by
                       default to keep existing behaviour unchanged; the
                       reduce/validate debug scripts turn it on.
    :type convert_dangling_lines: bool

    :param fuse_zero_impedance_branches: If True, a line or 2-winding transformer
                       whose per-unit impedance is (near-)zero -- ``|r_pu| <
                       zero_impedance_threshold_pu`` and ``|x_pu| <
                       zero_impedance_threshold_pu`` -- has its two terminal buses
                       fused into a single electrical node instead of contributing
                       a ``1/Z`` admittance (which is ``Inf`` for an exact zero, and
                       breaks the sparse LU factorization outright). This mirrors
                       OpenLoadFlow's ``lowImpedanceBranchMode`` /
                       ``lowImpedanceThreshold``. A zero-impedance transformer is
                       only fused if it is also at (near-)neutral tap (``rho`` close
                       to 1 and ``alpha`` close to 0) *and* its two sides are at the
                       same nominal voltage: pypowsybl's per-unit ``rho`` is the
                       deviation from the transformer's *own* rated ratio (the
                       tap-changer effect), not its absolute turns ratio, so
                       ``rho~=1`` alone does not mean "no transformation" for a
                       genuine step-down/up transformer -- otherwise it is a real
                       ideal ratio/phase-shifting element, not a same-node short, and
                       is left untouched. A zero-impedance *line* spanning two
                       *different* nominal voltages raises a ``RuntimeError``
                       (inconsistent grid data) -- unlike for transformers, this is
                       never legitimate for a line. The fusing branch itself is kept in
                       the model (for topology-vector bookkeeping) but deactivated,
                       same as any other disconnected branch; substation/topology
                       identity (``glop_sub_id``) of elements on the two original
                       buses is *not* changed, only the internal solver bus id --
                       grid2op topology actions still see the original, distinct
                       substations. Off by default to keep existing behaviour
                       unchanged.

                       .. warning::
                            This is a static, import-time decision. If a fused
                            transformer's tap is later moved away from neutral
                            during a simulation, the two buses stay fused in
                            lightsim2grid even though the transformer is no longer
                            electrically a plain wire. Best suited for static /
                            diagnostic use, or grid2op environments known not to
                            actuate the affected transformer's tap.
    :type fuse_zero_impedance_branches: bool

    :param zero_impedance_threshold_pu: Per-unit impedance magnitude threshold used
                       by ``fuse_zero_impedance_branches`` (ignored otherwise).
                       Matches OpenLoadFlow's ``lowImpedanceThreshold`` default.
    :type zero_impedance_threshold_pu: float

    :param battery_active_power_control: Where the batteries' ``activePowerControl``
        extension is read from, when the default distributed slack (no ``gen_slack_id``
        nor ``slack_bus_id``) also distributes on the batteries, as OpenLoadFlow does.
        ``"auto"`` (default) reads it off pypowsybl when it lists batteries there, else
        off a JIIDM export of ``net`` (pypowsybl <= 1.16.1 does not list them; the
        export serializes the whole network); ``"extension"`` never exports
        the network; ``"default"`` gives every battery OpenLoadFlow's defaults
        (participating, droop 4).
    :type battery_active_power_control: str

    :param can_be_pv: The elements an outer loop froze out of voltage control and would
        switch (back) to it: the ids ``bake_outer_loops`` returns, or any iterable of
        generator / static var compensator ids, or a boolean ``pandas.Series`` indexed by
        id, or a boolean array in the order of ``net.get_generators()`` (sorted when
        ``sort_index``; it flags generators only). ``None`` (default) flags nothing. A
        generator is flagged as "pinned at a reactive limit" (``LSGrid.set_gen_can_be_pv``
        / ``GenInfo.can_be_pv``); a static var compensator whose ``standbyAutomaton`` says
        ``standby`` as a standby SVC left idle, its thresholds handed to
        ``LSGrid.set_svc_standby``; any other static var compensator as frozen at a reactive
        limit (``LSGrid.set_svc_can_be_pv`` / ``SvcInfo.can_be_pv``); a VSC converter station as
        frozen at a reactive limit (``LSGrid.set_hvdc_can_be_pv`` / ``ConverterStationInfo.can_be_pv``,
        per hvdc line and side). Nothing in a powerflow reads it: it only opens those elements to
        the physical check of that switch (``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q`` on
        a generator, a frozen SVC or the hvdc line of a frozen station,
        ``LOW_VOLTAGE_SVC_STANDBY`` / ``HIGH_VOLTAGE_SVC_STANDBY`` on an idle standby SVC, see
        ``LSGrid.get_physical_violations``). An unknown id raises.
    :type can_be_pv: None, Iterable[str], pandas.Series or numpy.ndarray

    :param slack_held_at_limit: The generators and batteries an outer loop left out of the
        distributed slack ONLY because they sat at an active limit in the reference solve --
        the ids ``bake_outer_loops(..., return_details=True).slack_held_at_limit`` returns.
        They can join the slack, with the weight OpenLoadFlow's rule gives a participant
        (``LSGrid.set_gen_can_join_slack``, ``LSGrid.set_gen_slack_weight``), and are
        held at the limit they sit at (``slack_status`` ``AT_LOWER_BOUND`` /
        ``AT_UPPER_BOUND``, see ``LSGrid.set_gen_slack_status``): the bounded redistribution
        pre-pass (``consider_only_main_component(True)``, the batch algorithms'
        ``prebalance_active_power``) counts them within their ``[min_p, max_p]``, so they only move
        away from that limit, as OpenLoadFlow lets them. Held, they take no share in the
        Newton solve until released. Needs OpenLoadFlow's default distributed slack
        (``gen_slack_id`` and ``slack_bus_id`` left to ``None``). ``None`` (default) flags
        nothing. An unknown id raises.
    :type slack_held_at_limit: None or Iterable[str]

    :param slack_held_at_limit_overshoot: For the units of ``slack_held_at_limit``: how
        far beyond the limit it sits at each one was in the reference distribution, in MW (> 0
        above its upper limit, < 0 below its lower one) --
        what ``bake_outer_loops(..., return_details=True).slack_held_at_limit_overshoot``
        returns. Only its sign is read: the bound each unit is held at. ``None`` (default):
        the bound its target sits at (the upper one at its ``max_p``, the lower one
        otherwise). A held unit leaves its limit at once on a mismatch of the other sign.
    :type slack_held_at_limit_overshoot: None or pandas.Series

    :param hvdc_ac_emulation_frozen: The angle-droop ("AC emulation") hvdc lines an outer loop
        froze at their active power limit -- the ids
        ``bake_outer_loops(..., return_details=True).hvdc_ac_emulation_frozen`` returns. Flagged
        with ``LSGrid.set_hvdc_ac_emulation_frozen`` (their droop parameters kept although it is
        disabled), so that the physical checks report one whose droop would ask for less than
        that limit (``HVDC_AC_EMULATION_RELEASE``). Never read by a powerflow. ``None``
        (default) flags nothing. An unknown id raises.
    :type hvdc_ac_emulation_frozen: None or Iterable[str]

    :param olf_rules: Apply OpenLoadFlow's network-loading rules (``_olf_rules``): a
        generator OpenLoadFlow would not let regulate a voltage (not started, too small a
        reactive range, an unreachable regulated bus, an implausible target, inconsistent
        controls on its bus) is added without voltage control, and a non-regulating
        generator injects its target Q clamped into its reactive limits at its target P. Every
        generator and battery OpenLoadFlow's distributed slack would share on can join the
        active power balancing with OpenLoadFlow's key, and no other unit (an explicit
        ``gen_slack_id`` then only sets the angle reference), and its active power limits are
        its ``activePowerControl`` target range: what the ``DistributedSlack`` outer loop of
        the ``NROuter_*`` algorithms reads. A line or transformer with both ends on the same bus
        is disconnected, as OpenLoadFlow discards it. ``True`` uses the default parameters (``OlfLoadingParameters()``), an
        ``OlfLoadingParameters`` is used as is. ``False`` (default) reads the network as it
        is written.
    :type olf_rules: bool or OlfLoadingParameters

    :param olf_parameters: The OpenLoadFlow parameters whose outer loops the ``NROuter_*``
        algorithms run on this grid: the grid's list of outer loops, their order and their
        parameters, and the driver's, are OpenLoadFlow's for them (see
        :func:`lightsim2grid.network.olf_outer_loops`). The AC algorithm also scales its
        Newton steps as OpenLoadFlow would (``stateVectorScalingMode`` and its parameters, see
        :func:`lightsim2grid.network.olf_step_scaling`); that setting belongs to the
        algorithm, so after a ``change_algorithm`` call
        :func:`lightsim2grid.network.set_olf_algo_config` again. ``None`` (default) uses the
        defaults of the installed pypowsybl, which differ between its builds.
    :type olf_parameters: None or pypowsybl.loadflow.Parameters

    :param remote_voltage_control_vm_range: **Deprecated, ignored** (it emits a
        ``DeprecationWarning``). A generator regulating a remote bus is now checked against the
        realistic voltage range of the ``ReactiveLimits`` outer loop, which ``olf_parameters``
        sets (``OuterLoopDriverParams.min_realistic_voltage`` / ``max_realistic_voltage``).

    :param detailed_topology: Whether to read the switches of the grid (pypowsybl's
        node-breaker view: connectivity nodes, busbar sections, breakers, disconnectors,
        internal connections) into the model, see :func:`lightsim2grid.network.LSGrid.get_switches`
        and :func:`lightsim2grid.network.LSGrid.set_switch_open`. ``True`` reads them, and
        raises if no voltage level is node-breaker; ``"auto"`` reads them iff one is;
        ``False`` (the default) ignores them and the grid is exactly what it was before.
        A bus-breaker voltage level is loaded without nodes nor switches (its own, if any, are
        ignored): its elements say on which bus they are, see
        :func:`lightsim2grid.network.LSGrid.get_substation_topology_kind`.
        With the switches, the local bus ids of a voltage level follow the order in which
        the projection of the switches numbers its buses (busbar sections first) rather than
        the bus names, and every substation is sized for the most buses its switches can
        make (``n_busbar_per_sub`` must be at least that, and is inferred as that by default).
        Not compatible (yet) with ``buses_for_sub=True``, ``fuse_zero_impedance_branches``
        or ``convert_dangling_lines``.
    :type detailed_topology: Union[bool, str]

    :return: The properly initialized network.
    :rtype: :class:`LSGrid`
    """
    if remote_voltage_control_vm_range is not _NOT_GIVEN:
        warnings.warn("init_from_pypowsybl: `remote_voltage_control_vm_range` is deprecated and ignored. "
                      "A generator regulating a remote bus is checked against the realistic voltage range "
                      "of the ReactiveLimits outer loop, which `olf_parameters` sets "
                      "(OuterLoopDriverParams.min_realistic_voltage / max_realistic_voltage).",
                      DeprecationWarning,
                      stacklevel=2)
    if olf_rules is True:
        olf_rules = OlfLoadingParameters()
    elif olf_rules is False:
        olf_rules = None
    elif not isinstance(olf_rules, OlfLoadingParameters):
        raise TypeError(f"olf_rules: expected a bool or an OlfLoadingParameters, got {type(olf_rules).__name__}")

    model = LSGrid()
    if hasattr(net, "_nominal_apparent_power"):
        sn_mva_used = getattr(net, "_nominal_apparent_power")
    else:
        sn_mva_used = float(sn_mva)
    model.set_sn_mva(sn_mva_used)
    model.set_init_vm_pu(float(init_vm_pu))
    if keep_half_open_lines:
        # allow branches connected on a single terminal (the open end is Kron-reduced
        # in the C++ model); a one-sided disconnection is no longer mirrored to the
        # other side.
        model.set_synch_status_both_side(False)

    if gen_slack_id is not None and slack_bus_id is not None:
        raise RuntimeError("Impossible to intialize a grid with both gen_slack_id and slack_bus_id")

    # the switches inside each substation (pypowsybl's node-breaker view), read
    # before the buses are numbered: the bus numbering follows them
    use_detailed_topology = _aux_detailed_topology_wanted(net, detailed_topology, buses_for_sub,
                                                          fuse_zero_impedance_branches, convert_dangling_lines)
    topo_scan = _aux_scan_detailed_topology(net, sort_index) if use_detailed_topology else None

    # buses / substations: every other phase below depends on this phase's
    # voltage_levels / bus_df / first_bus_per_vl to resolve its own elements' buses.
    voltage_levels, bus_df, first_bus_per_vl, df_dl, net_pu, fused_line_ids, fused_trafo_ids = _aux_add_buses(
        model, net, net_pu, sort_index, buses_for_sub, n_busbar_per_sub,
        convert_dangling_lines, fuse_zero_impedance_branches, zero_impedance_threshold_pu,
        topo_scan=topo_scan,
    )

    # generators (`can_be_pv` may also hold static var compensator ids, see _aux_add_svc)
    # (and VSC converter station ids, see _aux_add_hvdc)
    # what the voltage regulators regulate is collected on the way, and set at the end
    regulated = RegulatedElements(net)
    svc_ids = None
    if can_be_pv is not None:
        svc_ids = net.get_static_var_compensators(attributes=["connected"]).index.append(
            net.get_vsc_converter_stations(attributes=["connected"]).index)
    df_gen, gen_sub = _aux_add_generators(model, net, sort_index, voltage_levels, bus_df, first_bus_per_vl, regulated,
                                          can_be_pv=can_be_pv, can_be_pv_other_ids=svc_ids,
                                          olf_rules=olf_rules)

    # loads
    df_load, load_sub = _aux_add_loads(model, net, sort_index, voltage_levels, bus_df, first_bus_per_vl, df_dl)

    # thermal (current) limits for lines / trafos, shared by both phases below
    ol_current = _aux_get_operational_limits_current(net)

    # per unit view, shared by both phases below (built once: the bus-fusion phase
    # above may already have built it if fuse_zero_impedance_branches=True)
    net_pu = _aux_ensure_net_pu(net, net_pu)

    # lines
    df_line, lor_sub, lex_sub = _aux_add_lines(
        model, net, net_pu, sort_index, voltage_levels, bus_df, first_bus_per_vl,
        df_dl, ol_current, keep_half_open_lines, fuse_zero_impedance_branches, fused_line_ids,
        olf_rules=olf_rules,
    )

    # trafos
    df_trafo, tor_sub, tex_sub = _aux_add_trafos(
        model, net, net_pu, sort_index, voltage_levels, bus_df, first_bus_per_vl,
        ol_current, keep_half_open_lines, fuse_zero_impedance_branches, fused_trafo_ids, regulated,
        olf_rules=olf_rules,
    )

    # OpenLoadFlow's voltage-control loading rules, over every kind of unit at once
    olf_vc = _olf_rules.voltage_controllers(net, olf_rules) if olf_rules is not None else None

    # shunts
    df_shunt, sh_sub = _aux_add_shunts(model, net, sort_index, voltage_levels, bus_df, first_bus_per_vl, regulated)

    # SVCs
    df_svc, svc_sub = _aux_add_svc(model, net, sort_index, voltage_levels, bus_df, first_bus_per_vl, sn_mva_used,
                          regulated, can_be_pv=can_be_pv, olf_rules=olf_rules, olf_vc=olf_vc)

    # HVDC lines
    df_dc, hvdc_sub_from_id, hvdc_sub_to_id = _aux_add_hvdc(
        model, net, sort_index, voltage_levels, bus_df, first_bus_per_vl, regulated,
        can_be_pv=can_be_pv,
        ac_emulation_frozen=hvdc_ac_emulation_frozen,
        olf_vc=olf_vc,
        olf_rules=olf_rules,
    )

    # storage units
    df_batt, batt_sub = _aux_add_storage(model, net, sort_index, voltage_levels, bus_df, first_bus_per_vl, regulated,
                                         olf_vc=olf_vc, olf_rules=olf_rules)

    # slack bus(es). With switches, a unit out of service (or outside the main component, which is
    # then disconnected below) can be connected later: it has to take its share then
    switchable = topo_scan is not None and only_main_component
    gen_slack_ids_int = _aux_add_slack(model, net, df_gen, gen_slack_id, slack_bus_id,
                                       df_batt=df_batt,
                                       battery_active_power_control=battery_active_power_control,
                                       slack_held_at_limit=slack_held_at_limit,
                                       slack_held_at_limit_overshoot=slack_held_at_limit_overshoot,
                                       bus_df=bus_df,
                                       out_of_service=switchable)
    if olf_rules is not None:
        # who OpenLoadFlow's DistributedSlack outer loop shares the slack on, and within what
        _aux_olf_slack_participation(model, net, df_gen, df_batt, olf_rules, battery_active_power_control,
                                     out_of_service=switchable)

    # TODO checks
    # no 3windings trafo and other exotic stuff

    # the substation of every element, before the switches (a node of the
    # detailed topology is local to its substation) and before the main-component
    # clean-up
    model.set_gen_to_subid(np.asarray(gen_sub, dtype=np.int32))
    model.set_load_to_subid(np.asarray(load_sub, dtype=np.int32))
    model.set_storage_to_subid(np.asarray(batt_sub, dtype=np.int32))
    model.set_shunt_to_subid(np.asarray(sh_sub, dtype=np.int32))
    model.set_svc_to_subid(np.asarray(svc_sub, dtype=np.int32))
    model.set_line_to_sub1_id(np.asarray(lor_sub, dtype=np.int32))
    model.set_line_to_sub2_id(np.asarray(lex_sub, dtype=np.int32))
    model.set_trafo_to_sub1_id(np.asarray(tor_sub, dtype=np.int32))
    model.set_trafo_to_sub2_id(np.asarray(tex_sub, dtype=np.int32))
    model.set_dcline_to_sub1_id(np.asarray(hvdc_sub_from_id, dtype=np.int32))
    model.set_dcline_to_sub2_id(np.asarray(hvdc_sub_to_id, dtype=np.int32))

    # the switches: declared, then projected onto the elements, which must move
    # nothing (the bus view already put every element where the switches say)
    if topo_scan is not None:
        _aux_add_detailed_topology(model, topo_scan, df_gen, df_load, df_line, df_trafo, df_shunt,
                                   df_svc, df_dc, df_batt, hvdc_sub_from_id, hvdc_sub_to_id,
                                   olf_rules=olf_rules is not None)

    # what the voltage regulators regulate: every element that can be is in the grid now

    def busbar_sections():
        # called if something regulates neither an element nor itself
        if topo_scan is not None:
            return topo_scan.bbs["name"].values  # the detailed topology declared them
        ids, sub, bus = _aux_busbar_sections(net, sort_index, voltage_levels, bus_df, first_bus_per_vl)
        model.init_busbar_sections(sub.astype(np.int32), bus.astype(np.int32), [str(name) for name in ids])
        return ids

    has_dc = df_dc.shape[0] > 0
    regulated.set_on(
        model,
        [(TerminalKind.LOAD, df_load.index), (TerminalKind.GEN, df_gen.index), (TerminalKind.SHUNT, df_shunt.index),
         (TerminalKind.SVC, df_svc.index), (TerminalKind.STORAGE, df_batt.index),
         (TerminalKind.LINE_SIDE_1, df_line.index), (TerminalKind.LINE_SIDE_2, df_line.index),
         (TerminalKind.TRAFO_SIDE_1, df_trafo.index), (TerminalKind.TRAFO_SIDE_2, df_trafo.index),
         (TerminalKind.HVDC_SIDE_1, df_dc["converter_station1_id"].values if has_dc else []),
         (TerminalKind.HVDC_SIDE_2, df_dc["converter_station2_id"].values if has_dc else [])],
        busbar_sections, voltage_levels["nominal_v"], olf_rules=olf_rules)

    # and now deactivate all elements and nodes not in the main component
    if only_main_component:
        # the set-points stay the file's: no redistribution of what is outside the main
        # component (it was never solved by the file's own powerflow either)
        if topo_scan is not None:
            # or the next switch change would connect again what is cut off here
            model.set_projection_keeps_main_component(True)
        model.consider_only_main_component(False)
    else:
        # automatically disconnect non connected buses
        # (this is automatically done by consider_only_main_component)
        model.init_bus_status()

    gen_sub = pd.DataFrame(index=df_gen.index, data={"sub_id": gen_sub})
    gen_sub["desired_slack"] = False
    gen_sub.loc[gen_sub.index[gen_slack_ids_int], "desired_slack"] = True
    load_sub = pd.DataFrame(index=df_load.index, data={"sub_id": load_sub})
    lor_sub = pd.DataFrame(index=df_line.index, data={"sub_id": lor_sub})
    lex_sub = pd.DataFrame(index=df_line.index, data={"sub_id": lex_sub})
    tor_sub = pd.DataFrame(index=df_trafo.index, data={"sub_id": tor_sub})
    tex_sub = pd.DataFrame(index=df_trafo.index, data={"sub_id": tex_sub})
    batt_sub = pd.DataFrame(index=df_batt.index, data={"sub_id": batt_sub})
    sh_sub = pd.DataFrame(index=df_shunt.index, data={"sub_id": sh_sub})
    hvdc_sub_from_id = pd.DataFrame(index=df_dc.index, data={"sub_id": hvdc_sub_from_id})
    hvdc_sub_to_id = pd.DataFrame(index=df_dc.index, data={"sub_id": hvdc_sub_to_id})

    # make sure the grid we just built is internally consistent (bus / substation
    # / topology-vector indices in range, no NaN/Inf in the physical inputs)
    model.check_grid()
    # KLU where this build has it (see use_fastest_default_algorithms)
    use_fastest_default_algorithms(model)
    set_olf_outer_loops(model, olf_parameters)
    set_olf_algo_config(model, olf_parameters)

    if not return_sub_id:
        return model
    else:
        return model, (gen_sub, load_sub, (lor_sub, tor_sub), (lex_sub, tex_sub), batt_sub, sh_sub, hvdc_sub_from_id, hvdc_sub_to_id)
