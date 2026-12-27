# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""A regulator is pointed at an element, and many tests only care about the bus: these give it an
element that stands there, a load first and the branches last (what the tests trip and move)."""

from lightsim2grid.elements import TerminalKind


def element_on_bus(grid, bus):
    """``(TerminalKind, id)`` of an element connected to ``bus``."""
    for kind, elements in ((TerminalKind.LOAD, grid.get_loads()), (TerminalKind.SHUNT, grid.get_shunts()),
                           (TerminalKind.SGEN, grid.get_static_generators()), (TerminalKind.GEN, grid.get_generators()),
                           (TerminalKind.STORAGE, grid.get_storages()), (TerminalKind.SVC, grid.get_svcs())):
        for el in elements:
            if el.connected and el.bus_id == bus:
                return kind, el.id
    for kind1, kind2, elements in ((TerminalKind.HVDC_SIDE_1, TerminalKind.HVDC_SIDE_2, grid.get_dclines()),
                                   (TerminalKind.TRAFO_SIDE_1, TerminalKind.TRAFO_SIDE_2, grid.get_trafos()),
                                   (TerminalKind.LINE_SIDE_1, TerminalKind.LINE_SIDE_2, grid.get_lines())):
        for el in elements:
            if el.connected1 and el.bus1_id == bus:
                return kind1, el.id
            if el.connected2 and el.bus2_id == bus:
                return kind2, el.id
    raise RuntimeError(f"nothing is connected to bus {bus}")


def _of_unit(grid, unit, bus):
    return (TerminalKind.ITSELF, -1) if unit.bus_id == bus else element_on_bus(grid, bus)


def gen_regulates_bus(grid, gen_id, bus):
    """The generator regulates what stands on ``bus``, its set-point in pu unchanged."""
    gen = grid.get_generators()[gen_id]
    grid.set_gen_regulated_element(gen_id, *_of_unit(grid, gen, bus), gen.target_vm_pu)


def svc_regulates_bus(grid, svc_id, bus):
    svc = grid.get_svcs()[svc_id]
    grid.set_svc_regulated_element(svc_id, *_of_unit(grid, svc, bus), svc.target_vm_pu)


def init_svcs_regulating(grid, mode, target_vm_pu, target_q_mvar, slope_pu, b_min, b_max, regulated_bus, svc_bus):
    """``init_svcs``, then what each regulates: the elements on ``regulated_bus`` have to exist."""
    grid.init_svcs(mode, target_vm_pu, target_q_mvar, slope_pu, b_min, b_max, svc_bus)
    for svc_id, (reg, own) in enumerate(zip(regulated_bus, svc_bus)):
        if reg != own:
            svc_regulates_bus(grid, svc_id, int(reg))


def ratio_tap_regulates_bus(grid, trafo_id, regulating, target_vm_pu, deadband_pu, bus):
    """One of the transformer's own sides if ``bus`` is there, else what stands on it."""
    trafo = grid.get_trafos()[trafo_id]
    if trafo.bus1_id == bus:
        el = (TerminalKind.TRAFO_SIDE_1, trafo_id)
    elif trafo.bus2_id == bus:
        el = (TerminalKind.TRAFO_SIDE_2, trafo_id)
    else:
        el = element_on_bus(grid, bus)
    grid.set_trafo_ratio_tap_regulation(trafo_id, regulating, target_vm_pu, deadband_pu, *el)


def shunt_regulates_bus(grid, shunt_id, regulating, target_vm_pu, deadband_pu, bus):
    el = _of_unit(grid, grid.get_shunts()[shunt_id], bus)
    grid.set_shunt_section_regulation(shunt_id, regulating, target_vm_pu, deadband_pu, *el)
