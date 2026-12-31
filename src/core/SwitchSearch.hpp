// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef SWITCH_SEARCH_H
#define SWITCH_SEARCH_H

#include <vector>

#include "SubstationTopology.hpp"
#include "ls2g_api.hpp"

namespace ls2g {

/**
 * Positions of the switches of one substation (true: open) that put its terminals on the buses
 * asked for: the inverse of SubstationTopology::label.
 *
 * `wanted` has one entry per terminal of `topo` (in the order of SubstationTopology::terminals):
 * a number >= 1, the same one for the terminals that go on the same bus, or -1 for a terminal to
 * disconnect. Only the GROUPS count, not these numbers: which bus gets which local id follows
 * from the positions (see SubstationTopology::label).
 *
 * `operable`: one entry per switch, false for one that keeps its position. Empty: they can all
 * move, the internal connections aside.
 *
 * Few switches move, from the positions `topo` has now, but the count is not proven minimal:
 * joining several groups of nodes with the fewest switches is a hard problem on any graph, and
 * this is a heuristic (see the .cpp). What it returns has been checked with the rules of
 * SubstationTopology::label, so it is never a wrong answer. It throws a std::runtime_error when
 * it has none, which says why when the request is impossible whatever the other groups do.
 *
 * `sub_id` only names the substation in the messages.
 */
LS2G_API std::vector<bool> find_switch_positions(const SubstationTopology & topo,
                                                 const std::vector<int> & wanted,
                                                 const std::vector<bool> & operable = std::vector<bool>(),
                                                 int sub_id = -1);

}  // namespace ls2g

#endif  // SWITCH_SEARCH_H
