// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef OUTER_END_STATE_H
#define OUTER_END_STATE_H

#include <cstddef>
#include <limits>
#include <vector>

#include "Utils.hpp"
#include "element_container/ResultStatus.hpp"
#include "element_container/SlackRedistribution.hpp"

namespace ls2g {

class LSGrid;

/**
 * Where the last solve's outer loops left the elements they act on, by element id (the grid's):
 * what LSGrid::compute_results publishes on top of what the solve alone says (see
 * BaseAlgo::get_outer_end_state and ResultStatus.hpp), and what a solve resuming from that one
 * starts from (OuterResumePoint::state, OuterContext::resumed).
 *
 * Every vector is empty when nothing of its kind was changed, one entry per element otherwise,
 * with a "kept" value where the element is as the solve alone reads it: NaN for a target,
 * INT_MIN for a position, HvdcRegimeControl::KEEP for a regime, KEEP for a status.
 *
 * The algorithm fills the first block (the state its controls and injections hold); each loop
 * that took part in the solve adds its own statuses (BaseOuterLoop::end_state) through the
 * setters, which create a vector on its first entry at the size set by size_for.
 */
struct LS2G_API OuterEndState
{
    /// a status no loop set: the element reads what the solve alone says
    static constexpr int KEEP = -1;

    // ---- held by the algorithm ----------------------------------------------------
    /// the active power target (MW) a loop set for each generator / storage unit (load
    /// convention) / load (load convention) / static generator, NaN where the grid's is kept
    std::vector<real_type> gen_target_p;
    std::vector<real_type> storage_target_p;
    std::vector<real_type> load_target_p;
    std::vector<real_type> sgen_target_p;
    /// the droop regime of each hvdc line (HvdcRegimeControl::KEEP: the grid's)
    std::vector<int> hvdc_status;
    /// the phase / ratio tap position of each transformer and the section count of each shunt
    /// (INT_MIN: the grid's)
    std::vector<int> phase_tap;
    std::vector<int> ratio_tap;
    std::vector<int> shunt_sections;

    // ---- reported by the loops ----------------------------------------------------
    /// a VoltageControlStatus per generator, storage unit, SVC and converter station (by hvdc
    /// line id, one vector per side)
    std::vector<int> gen_voltage_control;
    std::vector<int> storage_voltage_control;
    std::vector<int> svc_voltage_control;
    std::vector<int> station_1_voltage_control;
    std::vector<int> station_2_voltage_control;
    /// a SlackStatus per generator, storage unit, load and static generator
    std::vector<int> gen_slack;
    std::vector<int> storage_slack;
    std::vector<int> load_slack;
    std::vector<int> sgen_slack;
    /// a StandbyStatus per SVC
    std::vector<int> svc_standby;
    /// what the DistributedSlack loop that took part accepts on the slack bus (MW, its
    /// slack_bus_p_max_mismatch_mw), whether it shared or found the mismatch within it; NaN
    /// when none took part
    real_type slack_bus_p_max_mismatch_mw = std::numeric_limits<real_type>::quiet_NaN();

    /// One controller of a voltage-control group the robust mode stopped (ReactiveLimits): a
    /// generator held at its target Q (AT_TARGET_Q), an SVC or a station at a limit. What the
    /// statuses do not say: that the robust mode did it, and on which side of its realistic
    /// band its own bus was (which side its release is tested on). Not published.
    struct RobustHold {
        int kind;    ///< VoltageControlSolverData::Kind
        int el_id;   ///< its id in its own container (the hvdc line's for a station)
        int side;    ///< -1 below the band, +1 above it
    };
    /// every controller of a bus the robust mode stopped, in no particular order
    std::vector<RobustHold> robust_holds;

    /// the element counts the setters size the vectors with (0: a setter writes nothing)
    int nb_gen = 0;
    int nb_storage = 0;
    int nb_load = 0;
    int nb_sgen = 0;
    int nb_svc = 0;
    int nb_hvdc = 0;

    /// everything back to "nothing changed", the counts included
    void clear();
    /// the element counts of `grid`, which the setters size the vectors with
    void size_for(const LSGrid & grid);

    /// A unit's voltage control: a hold (AT_MIN_Q, AT_MAX_Q, AT_TARGET_Q) is never replaced by
    /// REGULATING, so that two loops report in any order (VoltageMonitoring switches an SVC on,
    /// ReactiveLimits holds it at a limit afterwards).
    void set_gen_voltage_control(int gen_id, VoltageControlStatus status) {
        _set_voltage_control(gen_voltage_control, nb_gen, gen_id, status);
    }
    void set_storage_voltage_control(int storage_id, VoltageControlStatus status) {
        _set_voltage_control(storage_voltage_control, nb_storage, storage_id, status);
    }
    void set_svc_voltage_control(int svc_id, VoltageControlStatus status) {
        _set_voltage_control(svc_voltage_control, nb_svc, svc_id, status);
    }
    /// `side` 1 or 2
    void set_station_voltage_control(int hvdc_id, int side, VoltageControlStatus status) {
        _set_voltage_control(side == 1 ? station_1_voltage_control : station_2_voltage_control, nb_hvdc, hvdc_id, status);
    }
    void set_gen_slack(int gen_id, SlackStatus status) {
        _set(gen_slack, nb_gen, gen_id, static_cast<int>(status));
    }
    void set_storage_slack(int storage_id, SlackStatus status) {
        _set(storage_slack, nb_storage, storage_id, static_cast<int>(status));
    }
    void set_load_slack(int load_id, SlackStatus status) {
        _set(load_slack, nb_load, load_id, static_cast<int>(status));
    }
    void set_sgen_slack(int sgen_id, SlackStatus status) {
        _set(sgen_slack, nb_sgen, sgen_id, static_cast<int>(status));
    }
    /// the slack status of a unit of any family that can join
    void set_unit_slack(slack_redistribution::UnitKind kind, int el_id, SlackStatus status) {
        _set(unit_slack(kind), nb_of(kind), el_id, static_cast<int>(status));
    }
    std::vector<int> & unit_slack(slack_redistribution::UnitKind kind) {
        using slack_redistribution::UnitKind;
        switch (kind) {
            case UnitKind::GENERATOR: return gen_slack;
            case UnitKind::STORAGE: return storage_slack;
            case UnitKind::LOAD: return load_slack;
            default: return sgen_slack;
        }
    }
    const std::vector<int> & unit_slack(slack_redistribution::UnitKind kind) const {
        return const_cast<OuterEndState *>(this)->unit_slack(kind);
    }
    /// the targets a loop set for a family (its own convention, see above)
    const std::vector<real_type> & unit_target_p(slack_redistribution::UnitKind kind) const {
        using slack_redistribution::UnitKind;
        switch (kind) {
            case UnitKind::GENERATOR: return gen_target_p;
            case UnitKind::STORAGE: return storage_target_p;
            case UnitKind::LOAD: return load_target_p;
            default: return sgen_target_p;
        }
    }
    int nb_of(slack_redistribution::UnitKind kind) const {
        using slack_redistribution::UnitKind;
        switch (kind) {
            case UnitKind::GENERATOR: return nb_gen;
            case UnitKind::STORAGE: return nb_storage;
            case UnitKind::LOAD: return nb_load;
            default: return nb_sgen;
        }
    }
    void set_svc_standby(int svc_id, StandbyStatus status) {
        _set(svc_standby, nb_svc, svc_id, static_cast<int>(status));
    }

    /// what a status vector holds for element `el_id`: KEEP where it holds nothing (an empty
    /// vector, an id past its end -- a state taken on a grid with fewer elements)
    static int status_of(const std::vector<int> & vect, int el_id) {
        if (el_id < 0 || static_cast<std::size_t>(el_id) >= vect.size()) return KEEP;
        return vect[static_cast<std::size_t>(el_id)];
    }

    private:
        static void _set(std::vector<int> & vect, int nb, int el_id, int value) {
            if (el_id < 0 || el_id >= nb) return;
            if (vect.empty()) vect.assign(static_cast<std::size_t>(nb), KEEP);
            vect[static_cast<std::size_t>(el_id)] = value;
        }
        static void _set_voltage_control(std::vector<int> & vect, int nb, int el_id, VoltageControlStatus status) {
            if (status == VoltageControlStatus::REGULATING && el_id >= 0 &&
                static_cast<std::size_t>(el_id) < vect.size() && vect[static_cast<std::size_t>(el_id)] != KEEP) return;
            _set(vect, nb, el_id, static_cast<int>(status));
        }
};

}  // namespace ls2g

#endif  // OUTER_END_STATE_H
