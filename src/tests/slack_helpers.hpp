// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LS2G_TEST_SLACK_HELPERS_H
#define LS2G_TEST_SLACK_HELPERS_H

// The slack of a test grid, written with the slack model's setters
// (docs/dev_notes/slack_handling_refactor.md): a unit joins the active power balancing with a
// raw weight, and a grid with no angle reference yet takes that unit's bus as one, as the
// rule's choice (LSGrid::adopt_angle_ref_bus). What most tests mean by "this generator is the
// slack". C++14 only (project policy).

#include "LSGrid.hpp"

namespace ls2g_test {

// the generator `gen_id` joins with `weight` (> 0 for a share); a connected one gives a grid
// with no angle reference yet its bus as one
inline void join_slack_gen(ls2g::LSGrid & grid, int gen_id, ls2g::real_type weight = 1.)
{
    grid.set_gen_can_join_slack(gen_id, true);
    grid.set_gen_slack_weight(gen_id, weight);
    const auto & gens = grid.get_generators_as_data();
    if(grid.get_angle_ref_bus() < 0 && gens.get_status(gen_id)){
        grid.adopt_angle_ref_bus(gens.get_bus(gen_id).cast_int());
    }
}

// the same for the storage unit `storage_id`
inline void join_slack_storage(ls2g::LSGrid & grid, int storage_id, ls2g::real_type weight = 1.)
{
    grid.set_storage_can_join_slack(storage_id, true);
    grid.set_storage_slack_weight(storage_id, weight);
    const auto & stos = grid.get_storages();
    if(grid.get_angle_ref_bus() < 0 && stos.get_status(storage_id)){
        grid.adopt_angle_ref_bus(stos.get_bus(storage_id).cast_int());
    }
}

// the generator `gen_id` no longer joins, its weight 0 (the angle reference stays where it is)
inline void leave_slack_gen(ls2g::LSGrid & grid, int gen_id)
{
    grid.set_gen_can_join_slack(gen_id, false);
    grid.set_gen_slack_weight(gen_id, 0.);
}

// the same for the storage unit `storage_id`
inline void leave_slack_storage(ls2g::LSGrid & grid, int storage_id)
{
    grid.set_storage_can_join_slack(storage_id, false);
    grid.set_storage_slack_weight(storage_id, 0.);
}

}  // namespace ls2g_test

#endif  // LS2G_TEST_SLACK_HELPERS_H
