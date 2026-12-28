# Copyright (c) 2020, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

__all__ = ["GeneratorContainer",
           "GenInfo",
           "SGenContainer",
           "SGenInfo",
           "LoadContainer",
           "LoadInfo",
           "StorageContainer",
           "StorageInfo",
           "SvcContainer",
           "SvcInfo",
           "ShuntContainer",
           "ShuntInfo",
           "TrafoContainer",
           "TrafoInfo",
           "LineContainer",
           "LineInfo",
           "HvdcLineContainer",
           "HvdcLineInfo",
           "ConverterStationInfo",
           "SubstationContainer",
           "SubstationInfo",
           "SubstationTopology",
           "SwitchContainer",
           "SwitchInfo",
           "SwitchKind",
           "TerminalKind",
           "VoltageRegulatorState",
           "TerminalTarget",
           "TopologyKind",
           "BusbarSectionContainer",
           "BusbarSectionInfo",
           "DCLineContainer",  # deprecated alias of HvdcLineContainer
           "DCLineInfo",  # deprecated alias of HvdcLineInfo
           "VoltageControlStatus",
           "SlackStatus",
           "StandbyStatus",
           "HvdcDroopStatus",
           ]

from ..lightsim2grid_cpp import GeneratorContainer # type: ignore
from ..lightsim2grid_cpp import GenInfo # type: ignore
from ..lightsim2grid_cpp import SGenContainer # type: ignore
from ..lightsim2grid_cpp import SGenInfo # type: ignore
from ..lightsim2grid_cpp import LoadContainer # type: ignore
from ..lightsim2grid_cpp import LoadInfo # type: ignore
from ..lightsim2grid_cpp import StorageContainer # type: ignore
from ..lightsim2grid_cpp import StorageInfo # type: ignore
from ..lightsim2grid_cpp import SvcContainer # type: ignore
from ..lightsim2grid_cpp import SvcInfo # type: ignore
from ..lightsim2grid_cpp import ShuntContainer # type: ignore
from ..lightsim2grid_cpp import ShuntInfo # type: ignore
from ..lightsim2grid_cpp import TrafoContainer # type: ignore
from ..lightsim2grid_cpp import TrafoInfo # type: ignore
from ..lightsim2grid_cpp import LineContainer # type: ignore
from ..lightsim2grid_cpp import LineInfo # type: ignore
from ..lightsim2grid_cpp import HvdcLineContainer # type: ignore
from ..lightsim2grid_cpp import HvdcLineInfo # type: ignore
from ..lightsim2grid_cpp import ConverterStationInfo # type: ignore
from ..lightsim2grid_cpp import SubstationContainer # type: ignore
from ..lightsim2grid_cpp import SubstationInfo # type: ignore
# detailed topology (switches inside each substation)
from ..lightsim2grid_cpp import SubstationTopology # type: ignore
from ..lightsim2grid_cpp import SwitchContainer # type: ignore
from ..lightsim2grid_cpp import SwitchInfo # type: ignore
from ..lightsim2grid_cpp import SwitchKind # type: ignore
from ..lightsim2grid_cpp import TerminalKind # type: ignore
from ..lightsim2grid_cpp import VoltageRegulatorState # type: ignore
from ..lightsim2grid_cpp import TerminalTarget # type: ignore
from ..lightsim2grid_cpp import TopologyKind # type: ignore
from ..lightsim2grid_cpp import BusbarSectionContainer # type: ignore
from ..lightsim2grid_cpp import BusbarSectionInfo # type: ignore
# where a solve left the elements an outer loop can act on (their res_*_status fields)
from ..lightsim2grid_cpp import VoltageControlStatus # type: ignore
from ..lightsim2grid_cpp import SlackStatus # type: ignore
from ..lightsim2grid_cpp import StandbyStatus # type: ignore
from ..lightsim2grid_cpp import HvdcDroopStatus # type: ignore

# deprecated aliases (the "dc lines" are modelled as hvdc lines since lightsim2grid 0.12)
DCLineContainer = HvdcLineContainer
DCLineInfo = HvdcLineInfo
