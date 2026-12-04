# Copyright (c) 2020, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

__all__ = ["LSGrid"]

from .. import lightsim2grid_cpp as lightsim2grid_cpp
from ..lightsim2grid_cpp import LSGrid # type: ignore

try:
    from lightsim2grid.network.from_pandapower import init as init_from_pandapower  # noqa
    __all__.append("init_from_pandapower")
except ImportError:
    # pandapower is not installed
    pass

try:
    from lightsim2grid.network.from_pypowsybl import init as init_from_pypowsybl  # noqa
    from lightsim2grid.network.from_pypowsybl import bake_outer_loops  # noqa
    from lightsim2grid.network.from_pypowsybl import remove_outer_loops  # noqa
    from lightsim2grid.network.from_pypowsybl import get_pypowsybl_loopfree_parameters  # noqa
    from lightsim2grid.network.from_pypowsybl import get_pypowsybl_loopfree_distributed_slack_parameters  # noqa
    from lightsim2grid.network.from_pypowsybl import compare_baked, ComparisonResult  # noqa
    from lightsim2grid.network.from_pypowsybl import LightsimResultNetwork  # noqa
    from lightsim2grid.network.from_pypowsybl import olf_outer_loops, set_olf_outer_loops  # noqa
    from lightsim2grid.network.from_pypowsybl import (olf_step_scaling, OlfStepScaling,  # noqa
                                                      set_olf_algo_config)
    from lightsim2grid.network.from_pypowsybl import (ContingencyPropagator,  # noqa
                                                      propagate_contingencies,
                                                      group_equivalent_contingencies)
    __all__.append("init_from_pypowsybl")
    __all__.append("bake_outer_loops")
    __all__.append("remove_outer_loops")
    __all__.append("get_pypowsybl_loopfree_parameters")
    __all__.append("get_pypowsybl_loopfree_distributed_slack_parameters")
    __all__.append("compare_baked")
    __all__.append("ComparisonResult")
    __all__.append("LightsimResultNetwork")
    __all__.append("olf_outer_loops")
    __all__.append("set_olf_outer_loops")
    __all__.append("olf_step_scaling")
    __all__.append("OlfStepScaling")
    __all__.append("set_olf_algo_config")
    __all__.append("ContingencyPropagator")
    __all__.append("propagate_contingencies")
    __all__.append("group_equivalent_contingencies")
except ImportError:
    # pypowsybl is not installed
    pass

try:
    from lightsim2grid.network.from_matpower import init as init_from_matpower  # noqa
    __all__.append("init_from_matpower")
except ImportError:
    # should not happen: from_matpower has no hard dependency beyond numpy,
    # matpowercaseframes/scipy are only imported lazily when actually reading
    # a ".m"/".mat" file
    pass

from lightsim2grid.network.from_powermodels import init as init_from_powermodels  # noqa
from lightsim2grid.network.from_powermodels import init_from_pfdelta as init_from_pf_delta  # noqa
__all__.append("init_from_powermodels")
__all__.append("init_from_pf_delta")

from lightsim2grid.network.grid_delta import GridDelta  # noqa
__all__.append("GridDelta")

try:
    from lightsim2grid.network.compare_lsgrid import compare_lsgrid  # noqa
    __all__.append("compare_lsgrid")
except ImportError:
    pass

