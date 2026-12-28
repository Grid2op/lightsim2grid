# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""What the voltage regulators of a pypowsybl network regulate: an element or a busbar section,
never a bus (see ``LSGrid.set_gen_regulated_element``).

The loaders of the regulating elements only collect it (:class:`RegulatedElements`): it is set at
the end, once every element that can be regulated is in the grid. Nothing is inferred: an element
named by the network and that the grid does not have is an error, a disconnected one suspends the
control."""

import io
import warnings
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

from ...lightsim2grid_cpp import TerminalKind  # type: ignore
from ._aux_common import _aux_get_bus

# the elements with one terminal, which a `regulated_element_id` can name on its own
_INJECTION_GETTERS = ("get_busbar_sections", "get_loads", "get_generators", "get_static_var_compensators",
                      "get_shunt_compensators", "get_batteries", "get_vsc_converter_stations",
                      "get_lcc_converter_stations")
_BRANCH_GETTERS = ("get_lines", "get_2_windings_transformers")
_SIDES = {"ONE": 1, "TWO": 2}


def _aux_regulating_terminals(net):
    """``{("trafo" or "shunt", id): (element id, side or 0)}``: the regulating terminal of the ratio tap
    changers and of the shunts, read from the XIIDM export of the network. pypowsybl only names the
    *bus* these regulate, the export names the element."""
    res = {}
    parents = []
    for event, el in ET.iterparse(io.BytesIO(net.save_to_string("XIIDM").encode("utf-8")), events=("start", "end")):
        tag = el.tag.rsplit("}", 1)[-1]
        if event == "start":
            parents.append((tag, el.get("id")))
            continue
        parents.pop()
        if tag in ("terminalRef", "regulatingTerminal"):
            tags = [p[0] for p in parents]
            owner = None
            if "twoWindingsTransformer" in tags and "ratioTapChanger" in tags:
                owner = ("trafo", parents[tags.index("twoWindingsTransformer")][1])
            elif "shunt" in tags:
                owner = ("shunt", parents[tags.index("shunt")][1])
            if owner is not None:
                res[owner] = (el.get("id"), _SIDES.get(el.get("side"), 0))
        el.clear()
    return res


class RegulatedElements:
    """Collects what each unit of ``net`` regulates, then sets it on the grid (:meth:`set_on`)."""

    def __init__(self, net):
        self._net = net
        self._units = []     # (setter name, unit position, unit id, element id, target_vm_pu)
        self._changers = []  # (position, id, regulating, target kV, deadband kV, side)
        self._shunts = []    # (position, id, regulating, target kV, deadband kV, regulates itself)
        self._levels = None  # element id -> voltage level id (side 1, side 2)
        self._terminals = None

    def _voltage_levels(self):
        if self._levels is None:
            self._levels = {}
            for getter in _INJECTION_GETTERS:
                try:
                    df = getattr(self._net, getter)(attributes=["voltage_level_id"])
                except Exception:  # noqa: BLE001 - not in this pypowsybl
                    continue
                for el_id, vl in zip(df.index, df["voltage_level_id"].values):
                    self._levels.setdefault(el_id, (vl, vl))
            for getter in _BRANCH_GETTERS:
                df = getattr(self._net, getter)(attributes=["voltage_level1_id", "voltage_level2_id"])
                for el_id, vl1, vl2 in zip(df.index, df["voltage_level1_id"].values, df["voltage_level2_id"].values):
                    self._levels.setdefault(el_id, (vl1, vl2))
        return self._levels

    def of_units(self, setter, what, df, own_levels, regulating):
        """The units of ``df`` (generators or SVCs), from its ``regulated_element_id``.

        Returns the voltage level each regulates (``own_levels`` for local regulation): its set-point
        is relative to it, whether or not the element is connected. ``regulating`` is modified in
        place: a unit that does not regulate for now (it is off, or disconnected) and whose element
        is not one the grid can have is turned off, with a warning. If it does regulate, that raises.
        """
        levels = np.array(own_levels, dtype=object)
        if "regulated_element_id" not in df.columns:
            return levels
        el_ids = df["regulated_element_id"].fillna("").to_numpy(object)
        remote = np.flatnonzero((el_ids != "") & (el_ids != df.index.to_numpy(object)))
        if not len(remote):
            return levels
        known = self._voltage_levels()
        connected = df["connected"].to_numpy(bool)
        unknown = [k for k in remote if el_ids[k] not in known or known[el_ids[k]][0] != known[el_ids[k]][1]]
        blocking = [k for k in unknown if regulating[k] and connected[k]]
        if blocking:
            raise RuntimeError(f"init_from_pypowsybl: the {what}(s) {[str(df.index[k]) for k in blocking]} regulate "
                               f"the voltage of {[str(el_ids[k]) for k in blocking]}, which lightsim2grid cannot "
                               "find (not an element it converts, or a branch, whose side is not known).")
        if unknown:
            warnings.warn(f"The {what}(s) {[str(df.index[k]) for k in unknown]}, disconnected or not regulating, name "
                          f"a regulated element lightsim2grid cannot find ({[str(el_ids[k]) for k in unknown]}): "
                          "their voltage regulation is off.")
            regulating[unknown] = False
        skip = set(unknown)
        for k in remote:
            if k in skip:
                continue
            levels[k] = known[el_ids[k]][0]
            self._units.append((setter, what, int(k), df.index[k], el_ids[k]))
        return levels

    def of_ratio_tap_changer(self, trafo_pos, trafo_id, regulating, target_v, deadband, side):
        """``side``: 1 or 2 if it regulates its own transformer, 0 if not."""
        self._changers.append((trafo_pos, trafo_id, regulating, target_v, deadband, side))

    def of_shunt(self, shunt_pos, shunt_id, regulating, target_v, deadband, itself):
        self._shunts.append((shunt_pos, shunt_id, regulating, target_v, deadband, itself))

    def _terminal_of(self, kind, el_id):
        if self._terminals is None:
            self._terminals = _aux_regulating_terminals(self._net)
        res = self._terminals.get((kind, el_id))
        if res is None:
            raise RuntimeError(f"init_from_pypowsybl: the {kind} {el_id!r} regulates the voltage of another element, "
                               "which neither pypowsybl nor its XIIDM export names.")
        return res

    def set_on(self, model, index_of, busbar_sections, nominal_v, olf_rules=None):
        """Set on ``model`` what was collected.

        ``index_of`` gives, per :class:`TerminalKind`, the ids of the elements in the order
        of the grid. ``busbar_sections()`` gives those of the busbar sections, and declares them on a
        grid without detailed topology, which has none: it is only called if one can be regulated."""
        if not (self._units or self._changers or self._shunts):
            return
        positions = {}
        for kind, ids in index_of:
            side = 2 if kind in (TerminalKind.LINE_SIDE_2, TerminalKind.TRAFO_SIDE_2) else 1
            positions.update({(el_id, side): (kind, pos) for pos, el_id in enumerate(ids)})
        sections = None

        def locate(who, el_id, side):
            nonlocal sections
            res = positions.get((el_id, side or 1))
            if res is None:
                if sections is None:
                    sections = {name: pos for pos, name in enumerate(busbar_sections())}
                if el_id in sections:
                    return TerminalKind.BUSBAR_SECTION, sections[el_id]
            branch = res is not None and res[0] in (TerminalKind.LINE_SIDE_1, TerminalKind.LINE_SIDE_2,
                                                   TerminalKind.TRAFO_SIDE_1, TerminalKind.TRAFO_SIDE_2)
            if res is None or (branch and not side):
                raise RuntimeError(f"init_from_pypowsybl: {who} regulates the voltage of {el_id!r}, which is not an "
                                   "element of the grid lightsim2grid builds.")
            return res

        for setter, what, pos, unit_id, el_id in self._units:
            kind, el_pos = locate(f"the {what} {unit_id!r}", el_id, 0)
            units = model.get_generators() if what == "generator" else model.get_svcs()
            # the set-point given with the unit is relative to that element already
            getattr(model, setter)(pos, kind, el_pos, units[pos].target_vm_pu)

        for changer in self._changers:
            self._set_ratio_tap_changer(model, *changer, locate, nominal_v, olf_rules)
        for shunt in self._shunts:
            self._set_shunt(model, *shunt, locate, nominal_v, olf_rules)

    def _in_pu(self, el_id, side, regulating, target_v, deadband, nominal_v, olf_rules):
        """(regulating, target, deadband), in pu of the nominal voltage of what is regulated."""
        vn = float(nominal_v[self._voltage_levels()[el_id][side - 1 if side else 0]])
        target, deadband = target_v / vn, deadband / vn
        if olf_rules is not None and vn > olf_rules.min_nominal_voltage_target_voltage_check:
            regulating = regulating and not (target < olf_rules.min_plausible_target_v or
                                             target > olf_rules.max_plausible_target_v)
        return (bool(regulating), float(target) if np.isfinite(target) else 0.,
                float(deadband) if np.isfinite(deadband) else 0.)

    def _set_ratio_tap_changer(self, model, pos, trafo_id, regulating, target_v, deadband, side, locate, nominal_v, olf_rules):
        if side:
            el_id, kind, el_pos = trafo_id, TerminalKind.TRAFO_SIDE_1 if side == 1 else TerminalKind.TRAFO_SIDE_2, pos
        elif not regulating:
            # which element is not worth an export of the network: it regulates nothing
            model.set_trafo_ratio_tap_regulation(pos, False, 0., 0., TerminalKind.NONE)
            return
        else:
            el_id, side = self._terminal_of("trafo", trafo_id)
            kind, el_pos = locate(f"the ratio tap changer of {trafo_id!r}", el_id, side)
        args = self._in_pu(el_id, side, regulating, target_v, deadband, nominal_v, olf_rules)
        model.set_trafo_ratio_tap_regulation(pos, *args, kind, el_pos)

    def _set_shunt(self, model, pos, shunt_id, regulating, target_v, deadband, itself, locate, nominal_v, olf_rules):
        if itself:
            el_id, side, kind, el_pos = shunt_id, 0, TerminalKind.ITSELF, -1
        elif not regulating:
            model.set_shunt_section_regulation(pos, False, 0., 0., TerminalKind.NONE)
            return
        else:
            el_id, side = self._terminal_of("shunt", shunt_id)
            kind, el_pos = locate(f"the shunt {shunt_id!r}", el_id, side)
        args = self._in_pu(el_id, side, regulating, target_v, deadband, nominal_v, olf_rules)
        model.set_shunt_section_regulation(pos, *args, kind, el_pos)


def _aux_busbar_sections(net, sort_index, voltage_levels, bus_df, first_bus_per_vl):
    """The busbar sections of ``net`` in the order of a detailed topology (by substation), as
    ``(ids, substation, bus)``, the bus being -1 for a section on none."""
    df = net.get_busbar_sections(attributes=["voltage_level_id", "bus_id"])
    if sort_index:
        df = df.sort_index()
    df = df.assign(connected=df["bus_id"].fillna("").astype(str) != "")
    if first_bus_per_vl is None:
        # buses as substations: one that is on no bus is in no substation either
        df = df[df["connected"]]
    bus, _, sub = _aux_get_bus(voltage_levels, bus_df, first_bus_per_vl, "busbar section", df)
    order = np.argsort(sub, kind="stable")
    return df.index[order], sub[order], bus[order]
