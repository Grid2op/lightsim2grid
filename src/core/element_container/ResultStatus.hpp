// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LS2G_RESULT_STATUS_H
#define LS2G_RESULT_STATUS_H

// feature test for code built against these headers (eg gpusim2grid): the per-element result
// statuses below (res_voltage_control_status, res_slack_status, res_standby_status) and the
// reactive limits in force (res_min_q_mvar / res_max_q_mvar)
#define LS2G_HAS_RESULT_STATUS 1

namespace ls2g {

/**
 * Where a solve left the voltage control of one voltage source (a generator, a storage unit,
 * a converter station, an SVC): its `res_voltage_control_status`.
 *
 * Read off the solve, not off the input: REGULATING means the solve did hold a voltage with
 * this element. An element whose input regulates can read NOT_REGULATING (disconnected, out of
 * the solved grid, or left out of the voltage-control plan), and a unit an outer loop froze at a
 * reactive limit reads AT_MIN_Q / AT_MAX_Q (AT_TARGET_Q in the robust mode). A DC solve holds no
 * voltage: every element reads NOT_REGULATING there.
 *
 * Part B of docs/dev_notes/outer_loop_result_status.md, not there yet: until the outer loops
 * report their end state, a solve with outer loops reads its inner Newton's labelling (a unit
 * ReactiveLimits froze reads REGULATING, an SVC VoltageMonitoring switched on NOT_REGULATING),
 * and nothing produces AT_MIN_Q / AT_MAX_Q / AT_TARGET_Q.
 *
 * Stored as an int in the vectors (see the containers' get_res_voltage_control_status).
 */
enum class VoltageControlStatus : int {
    NOT_REGULATING = 0,  ///< the solve held no voltage with it
    REGULATING = 1,      ///< it held its (local or remote) voltage at the end of the solve
    AT_MIN_Q = 2,        ///< held at its lower reactive limit instead (ReactiveLimits)
    AT_MAX_Q = 3,        ///< held at its upper reactive limit
    AT_TARGET_Q = 4      ///< held at its target Q by the robust mode, not at a limit
};

/**
 * Whether a solve gave one generator or storage unit a share of the active imbalance: its
 * `res_slack_status`.
 *
 * SHARING for the units the solve shared the imbalance on: by their weights for an algorithm
 * that distributes the slack (NR_*, NROuterDist_*, the fast-decoupled ones, the DC), the units
 * the DistributedSlack loop distributed it on around a single-slack Newton (NROuter_*), the
 * units of the buses left without an active power equation otherwise (every slack bus for
 * NRSing_*, the reference bus for the others).
 *
 * A bound is the DistributedSlack loop's, which keeps the sign a unit starts with: a unit
 * producing at the start never goes below max(min_p, 0), one consuming never above
 * min(max_p, 0). A producing unit stopped at 0 MW therefore reads AT_LOWER_BOUND, a consuming
 * one AT_UPPER_BOUND; whether the bound a unit sits at is its own limit or 0 is read off its
 * P, there is no status of its own for 0.
 *
 * Part B of docs/dev_notes/outer_loop_result_status.md, not there yet: until the outer loops
 * report their end state, a solve with outer loops reads its inner Newton's sharing (the
 * reference bus' units alone around NROuter_*, by weight around NROuterDist_*), and nothing
 * produces AT_LOWER_BOUND / AT_UPPER_BOUND.
 *
 * Stored as an int in the vectors (see the containers' get_res_slack_status).
 */
enum class SlackStatus : int {
    NO_SHARE = 0,        ///< took no share: cannot join, a weight of 0, disconnected, or left out
    SHARING = 1,         ///< took its share
    AT_LOWER_BOUND = 2,  ///< parked at its lower bound by DistributedSlack
    AT_UPPER_BOUND = 3   ///< parked at its upper bound
};

/**
 * Where a solve left the standby automaton of one SVC: its `res_standby_status`. Independent of
 * its VoltageControlStatus: an SVC switched on can then be held at a limit, which the two say
 * together.
 *
 * Part B of docs/dev_notes/outer_loop_result_status.md, not there yet: until the outer loops
 * report their end state, an SVC VoltageMonitoring switched on reads IDLE, and nothing produces
 * ON_AT_LOW_SETPOINT / ON_AT_HIGH_SETPOINT.
 *
 * Stored as an int in the vectors (see SvcContainer::get_res_standby_status).
 */
enum class StandbyStatus : int {
    NO_STANDBY = 0,           ///< no standby automaton (`standby` off)
    IDLE = 1,                 ///< in standby, not switched on (always, without VoltageMonitoring)
    ON_AT_LOW_SETPOINT = 2,   ///< switched on below its low threshold, at standby_low_target_vm_pu
    ON_AT_HIGH_SETPOINT = 3   ///< switched on above its high threshold, at standby_high_target_vm_pu
};

/**
 * The regime a solve published one hvdc line's flows in: its `res_status_droop`. The three
 * regimes of the angle droop keep the integers of the input `status_droop`, so that the two
 * compare as they are; NO_DROOP is for a line whose angle droop set no flow -- droop off
 * (in the input, or baked by an outer loop, see `ac_emulation_frozen`), the line half-open
 * or disconnected -- whose flows are its fixed set-point (none when disconnected).
 *
 * Stored as an int (see HvdcLineContainer::get_res_status_droop), as `status_droop` is.
 */
enum class HvdcDroopStatus : int {
    SATURATED_2TO1 = -1,  ///< the droop, saturated at pmax_2to1_mw
    LINEAR = 0,           ///< the droop, linear (AC emulation)
    SATURATED_1TO2 = 1,   ///< the droop, saturated at pmax_1to2_mw
    NO_DROOP = 2          ///< no angle droop in force: the fixed set-point
};

}  // namespace ls2g

#endif  // LS2G_RESULT_STATUS_H
