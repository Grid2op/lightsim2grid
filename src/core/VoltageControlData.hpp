// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef VOLTAGE_CONTROL_DATA_H
#define VOLTAGE_CONTROL_DATA_H

#include <vector>

#include "Utils.hpp"
#include "ls2g_api.hpp"

namespace ls2g {

/**
 * Per-solve data of the ACTIVE voltage-mode controllers (remote-regulating
 * units of any type, voltage-mode SVCs, and the units regulating locally a bus that a
 * group claims), in SOLVER bus labelling and per-unit, as
 * consumed by the `VoltageControl` extension of the Newton-Raphson system.
 * Built by LSGrid::fill_voltage_control_solver_data; AC only (DC ignores it).
 *
 * A "control group" g = { controllers c1..cN regulating the same solver bus
 * reg_bus(g) at setpoint v_set(g) }. The bordered formulation (see the comment
 * block of class VoltageControl in NRSystem.hpp) adds, per group: N reactive
 * injection columns Q_c (one per controller), 1 voltage-constraint row and N-1
 * reactive-sharing rows. Every regulated bus and every controller bus REMAINS an
 * ordinary PQ bus (it keeps its theta/vm unknowns and P/Q equations in Base).
 *
 * Controllers are laid out grouped contiguously: group g owns the controllers
 * [grp_start(g), grp_start(g) + grp_count(g)). The FIRST controller of each
 * group (index grp_start(g)) is the reference of the N-1 sharing rows.
 *
 * Conventions (pinned against pypowsybl OpenLoadFlow, Phase 0 probes):
 *   - q (filled by the extension, not here) is the reactive injection in
 *     GENERATOR convention (= -q_pypowsybl_terminal);
 *   - the voltage constraint is  Vm(reg) + s.Q_c - v_set = 0  with s = slope(c)
 *     (0 for generators and non-sloped SVCs);
 *   - the sharing keys w_i give pure proportional sharing Q_i / w_i = const, with
 *     w_i = qmax_i - qmin_i (OLF Q_EQUAL_PROPORTION).
 */
struct LS2G_API VoltageControlSolverData
{
    // Controller kind tag (stored per controller, used for result write-back).
    // HVDC_SIDE_1 / HVDC_SIDE_2 are the two converter stations of an hvdc line;
    // `elem_id` carries the hvdc LINE id for both, the kind saying which end.
    // The reactive power of a controller is in generator convention whatever its kind,
    // a storage unit's included (StorageContainer::set_voltage_control_q turns it).
    // LSGrid's reactive-residual bookkeeping (QShare) uses the same tags.
    enum Kind { GEN = 0, SVC = 1, HVDC_SIDE_1 = 2, HVDC_SIDE_2 = 3, STORAGE = 4 };

    // ---- per controller (flat, grouped contiguously) ------------------------
    Eigen::VectorXi bus;       // controller solver bus (must own a Q equation)
    Eigen::VectorXi kind;      // VoltageControlSolverData::Kind
    Eigen::VectorXi elem_id;   // id of the controller in its own container
    RealVect        slope;     // pu (0 except for a sloped SVC)
    RealVect        weight;    // sharing key w_i (= qmax_i - qmin_i, pu cancels)
    Eigen::VectorXi group;     // group index this controller belongs to
    // 1 for a HELD controller (LSGrid::set_hold_frozen_regulators): a generator an
    // outer loop froze at a reactive limit (can_be_pv, not regulating) that would
    // regulate this group's bus if released. It keeps its seat in the group, its
    // reactive injection pinned at the frozen value -- which its own Sbus entry
    // already carries, so the bordered block offsets it out of the mismatch -- and
    // the system it poses is the one without it. Held controllers come last in their
    // group, so a group's first controller is held only when all of them are. Empty
    // when there is none.
    Eigen::VectorXi held;

    // ---- per group ----------------------------------------------------------
    Eigen::VectorXi reg_bus;   // regulated solver bus (must own a Vm unknown)
    RealVect        v_set;     // voltage setpoint, pu
    Eigen::VectorXi grp_start; // index of the first controller of the group
    Eigen::VectorXi grp_count; // number of controllers of the group

    int n_controllers() const { return static_cast<int>(bus.size()); }
    bool is_held(int c) const { return held.size() != 0 && held(c) != 0; }
    int n_groups()      const { return static_cast<int>(reg_bus.size()); }

    void clear() {
        bus = Eigen::VectorXi();
        kind = Eigen::VectorXi();
        elem_id = Eigen::VectorXi();
        slope = RealVect();
        weight = RealVect();
        group = Eigen::VectorXi();
        held = Eigen::VectorXi();
        reg_bus = Eigen::VectorXi();
        v_set = RealVect();
        grp_start = Eigen::VectorXi();
        grp_count = Eigen::VectorXi();
    }
};

/**
 * What one row of a batch changes of the controllers, in the order of the plan's list: the bus each
 * stands on, the one it regulates (-1: it holds nothing in this row), its set-point (pu) and its
 * sharing key. Empty: the row changes nothing.
 */
struct LS2G_API VoltageControlRow
{
    Eigen::VectorXi bus;
    Eigen::VectorXi reg_bus;
    RealVect        v_set;
    RealVect        weight;

    bool empty() const { return bus.size() == 0; }
};

/**
 * What the rows of a batch may ask of the controllers, in the order of the plan's list: the buses
 * (solver ids) each may stand on, and regulate, besides its own. The Jacobian reserves the entries
 * once. Empty: no row changes anything of them.
 */
struct LS2G_API VoltageControlReach
{
    std::vector<std::vector<int> > buses;
    std::vector<std::vector<int> > reg_buses;

    bool empty() const { return buses.empty(); }
};

} // namespace ls2g

#endif // VOLTAGE_CONTROL_DATA_H
