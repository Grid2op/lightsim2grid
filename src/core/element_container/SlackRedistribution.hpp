// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LS2G_SLACK_REDISTRIBUTION_H
#define LS2G_SLACK_REDISTRIBUTION_H

#include <cmath>
#include <limits>
#include <vector>

#include "BaseConstants.hpp"
#include "TaggedIdVec.hpp"
#include "Utils.hpp"

namespace ls2g {

/**
 * `prebalance_active_power`: OpenLoadFlow-style bounded redistribution of a KNOWN
 * active-power imbalance (OLF's `DistributedSlack` outer loop,
 * `GenerationActivePowerDistributionStep`).
 *
 * The distributed slack of the Newton solve shares whatever imbalance is left by the
 * solution proportionally to fixed per-bus weights, with no limit. When a contingency
 * strands a big generator, that pushes the remaining machines past their `max_p`
 * (OLF stops each one at its bound and re-shares the excess). The pre-pass here does
 * what OLF's loop does, BEFORE the solve, on the part of the imbalance that is known
 * upfront (the setpoints of what the contingency took out): every participating unit
 * gets its share, clamped to `[min_p, max_p]`; a clamped unit leaves the pool and what
 * it could not take is shared again among the others. The caller then writes the new
 * setpoints and holds the saturated units at their bound (out of the Newton's share,
 * see SlackParticipation), so the Newton
 * solve only shares what is left (the change in the losses) on the units that can
 * still move.
 *
 * As OLF ("we don't want to change the generation sign"), a unit never crosses 0 MW: one
 * that injects stops at 0 when the mismatch pushes it down, one that draws (a charging
 * storage unit, a pumping machine, any unit with `min_p < 0` running below 0, a load) stops
 * at 0 when pushed up, whatever its `[min_p, max_p]` says. A storage unit whose whole range
 * straddles 0 is the common case: it is only ever moved on the side of 0 it started on. A
 * load has no active range: 0 MW is its only bound, it sheds down to it and no further.
 *
 * The units are every one that can join the slack with a positive weight: generators,
 * storage units, loads and static generators (docs/dev_notes/slack_handling_refactor.md).
 * One function for every caller: `LSGrid::consider_only_main_component` /
 * `LSGrid::prebalance_active_power`, the batch sweeps (`BaseBatchSweep`, option
 * `prebalance_active_power`) and the `DistributedSlack` outer loop, which calls it after
 * each solve on the mismatch the reference bus took.
 *
 * Everything is in MW and in GENERATOR convention (a storage unit's and a load's target
 * are in load convention: the caller negates them on the way in and on the way out, see
 * injection_sign).
 */
namespace slack_redistribution {

enum class UnitKind : char { GENERATOR = 0, STORAGE = 1, LOAD = 2, SGEN = 3 };

/// every family of unit that can join, in the order the callers list them
constexpr UnitKind all_unit_kinds[] = {UnitKind::GENERATOR, UnitKind::STORAGE, UnitKind::LOAD, UnitKind::SGEN};

/// +1 for a family whose target is in the generator convention (generators, static
/// generators), -1 for one in the load convention (storage units, loads): its injection is
/// `injection_sign(kind) * target`
inline real_type injection_sign(UnitKind kind)
{
    return (kind == UnitKind::STORAGE || kind == UnitKind::LOAD) ? -1. : 1.;
}

struct Participant {
    UnitKind kind;
    int el_id;               // id in its own container
    int bus;                 // the caller's own bus numbering (informational)
    real_type injection_mw;  // current setpoint, generator convention
    real_type weight;        // raw (un-normalised) slack weight, > 0
    real_type min_p_mw;      // NaN: unbounded below
    real_type max_p_mw;      // NaN: unbounded above
    /// a participant of the Newton solve's distributed slack (the caller holds it at its
    /// bound when it saturates), or only of this pre-pass (a unit that can join without being
    /// a slack unit, or one held at a bound, see SlackParticipation)
    bool in_slack = true;
};

/// What the redistribution did (exposed to python as `SlackRedistributionReport`).
struct Report {
    real_type mismatch_mw = 0.;        // what had to be shared (> 0: units inject more)
    int nb_participants = 0;
    int nb_saturated = 0;              // units that reached a bound (and are held there)
    int nb_rounds = 0;                 // 0: nothing was shared
    real_type not_distributed_mw = 0.; // what no unit could take (all saturated)
    bool all_saturated = false;        // every unit of the slack hit its bound: none left it
    // LSGrid::consider_only_main_component only (left at their defaults otherwise): the bus
    // (gridmodel id) the next AC solve takes as the angle reference, and whether it is no
    // longer the one it took before the call -- the island cut the reference off, and
    // another slack bus, or the bus _assign_slack_most_connected picked, holds it now
    int ref_slack_bus = -1;
    bool ref_slack_moved = false;
};

constexpr real_type default_eps_mw = 1e-6;

/**
 * Share `mismatch_mw` (> 0: the units must inject more) on `units`, in their order
 * (the callers list the generators by id, then the storage units, the loads and the static
 * generators, so the result is deterministic). Writes each unit's new injection in `new_injection_mw` and whether
 * it reached a bound in `saturated` (both resized to `units.size()`).
 *
 * When every unit of the Newton solve's distributed slack (`in_slack`) hits its bound,
 * `saturated` is cleared (all zero) and `all_saturated` is set: the caller keeps them
 * all in the slack (a solve with no slack is impossible, so a bound will have to give)
 * and `not_distributed_mw` says how much no unit could take. That holds even when a
 * unit that can join without being a slack unit still has room: it takes the rest of the
 * mismatch here, but the solve cannot distribute on it.
 *
 * A unit sitting at a bound leaves it at once when the mismatch pushes it away from it, as a
 * unit OpenLoadFlow's distribution step capped does.
 */
inline Report prebalance_active_power(const std::vector<Participant> & units,
                                      real_type mismatch_mw,
                                      real_type eps_mw,
                                      std::vector<real_type> & new_injection_mw,
                                      std::vector<char> & saturated)
{
    const std::size_t nb = units.size();
    Report report;
    report.mismatch_mw = mismatch_mw;
    report.nb_participants = static_cast<int>(nb);
    new_injection_mw.resize(nb);
    saturated.assign(nb, 0);
    for(std::size_t k = 0; k < nb; ++k) new_injection_mw[k] = units[k].injection_mw;
    if(nb == 0 || std::abs(mismatch_mw) <= eps_mw) return report;

    const real_type inf = std::numeric_limits<real_type>::infinity();
    std::vector<real_type> lo(nb), hi(nb);
    std::vector<char> active(nb, 1);
    for(std::size_t k = 0; k < nb; ++k){
        lo[k] = std::isfinite(units[k].min_p_mw) ? units[k].min_p_mw : -inf;
        hi[k] = std::isfinite(units[k].max_p_mw) ? units[k].max_p_mw : inf;
        // the sign of the injection is kept (OLF's GenerationActivePowerDistributionStep):
        // 0 MW is a bound on the side the unit is not on
        if(units[k].injection_mw < 0.) hi[k] = std::min(hi[k], 0.);
        else lo[k] = std::max(lo[k], 0.);
    }

    real_type remaining = mismatch_mw;
    std::size_t nb_active = nb;
    // each round either ends the loop or removes at least one unit: nb + 1 rounds is
    // a hard cap, never reached in practice
    while(nb_active > 0 && std::abs(remaining) > eps_mw && report.nb_rounds <= static_cast<int>(nb) + 1){
        ++report.nb_rounds;
        real_type factor_sum = 0.;
        for(std::size_t k = 0; k < nb; ++k) if(active[k]) factor_sum += units[k].weight;
        if(factor_sum <= 0.) break;
        real_type done = 0.;
        for(std::size_t k = 0; k < nb; ++k){
            if(!active[k]) continue;
            const real_type old = new_injection_mw[k];
            real_type cand = old + remaining * units[k].weight / factor_sum;
            if(remaining > 0. && cand >= hi[k]){
                // never DEcrease a unit already above its max (same rule for the min)
                cand = old > hi[k] ? old : hi[k];
                active[k] = 0;
                saturated[k] = 1;
                --nb_active;
            } else if(remaining < 0. && cand <= lo[k]){
                cand = old < lo[k] ? old : lo[k];
                active[k] = 0;
                saturated[k] = 1;
                --nb_active;
            }
            done += cand - old;
            new_injection_mw[k] = cand;
        }
        remaining -= done;
    }
    report.not_distributed_mw = remaining;
    for(std::size_t k = 0; k < nb; ++k) if(saturated[k]) ++report.nb_saturated;
    // what is left of the solve's slack: the units still active that are in it (a unit that
    // only can join is not, so it cannot keep the slack from being emptied)
    bool any_in_slack = false;
    bool slack_left = false;
    for(std::size_t k = 0; k < nb; ++k){
        if(!units[k].in_slack) continue;
        any_in_slack = true;
        if(active[k]){
            slack_left = true;
            break;
        }
    }
    if(nb_active == 0 || (any_in_slack && !slack_left)){
        report.all_saturated = true;
        saturated.assign(nb, 0);
    }
    return report;
}

/// The name prebalance_active_power had before step 3b of the slack refactor. Deprecated.
inline Report distribute(const std::vector<Participant> & units,
                         real_type mismatch_mw,
                         real_type eps_mw,
                         std::vector<real_type> & new_injection_mw,
                         std::vector<char> & saturated)
{
    return prebalance_active_power(units, mismatch_mw, eps_mw, new_injection_mw, saturated);
}

/**
 * Append unit `el_id` of `container` to `out` as standing on bus `bus_me` with
 * `injection_mw` (generator convention), if it takes part in the redistribution: it can
 * join with a positive weight, held or not (see append_participants). Whether it is connected, and where, is the caller's business:
 * this is what lets a batch row place a unit somewhere else than the grid does.
 */
template<class Container>
inline void append_participant(const Container & container,
                               UnitKind kind,
                               int el_id,
                               int bus_me,
                               real_type injection_mw,
                               std::vector<Participant> & out)
{
    // it takes a share in the Newton (SlackParticipation::shares: it can join, is not held and
    // has a weight); a held unit still moves here, within its limits
    const bool in_slack = container.is_slack(el_id);
    const real_type weight = container.get_can_participate_slack_weight(el_id);
    if(weight <= BaseConstants::_tol_equal_float) return;
    Participant part;
    part.kind = kind;
    part.el_id = el_id;
    part.bus = bus_me;
    part.injection_mw = injection_mw;
    part.weight = weight;
    part.min_p_mw = container.get_min_p(el_id);
    part.max_p_mw = container.get_max_p(el_id);
    part.in_slack = in_slack;
    out.push_back(part);
}

/**
 * Append the participating units of one family (a GeneratorContainer, a StorageContainer,
 * a LoadContainer or an SGenContainer) to `out`: connected, able to join with a positive weight (`in_slack`
 * false for a held one, which the Newton gives no share, see SlackParticipation) -- whose bus
 * `keep_bus(bus_me)` accepts and that `is_off(el_id)`
 * does not exclude. Their injection is `target_sign * injection_of(el_id)`
 * (`target_sign` is injection_sign(kind): -1 for the load-convention storage units and loads), their limits the
 * container's (NaN when unset): a unit sitting at a limit only ever moves away from it.
 */
template<class Container, class KeepBus, class IsOff, class InjectionOf>
inline void append_participants(const Container & container,
                                UnitKind kind,
                                real_type target_sign,
                                KeepBus keep_bus,
                                IsOff is_off,
                                InjectionOf injection_of,
                                std::vector<Participant> & out)
{
    const int nb_el = container.nb();
    const std::vector<bool> & status = container.get_status();
    const GlobalBusIdVect & buses = container.get_bus_id();
    for(int el_id = 0; el_id < nb_el; ++el_id){
        if(!status[el_id]) continue;
        const int bus_me = buses(el_id).cast_int();
        if(bus_me == BaseConstants::_deactivated_bus_id) continue;
        if(!keep_bus(bus_me)) continue;
        if(is_off(el_id)) continue;
        append_participant(container, kind, el_id, bus_me, target_sign * injection_of(el_id), out);
    }
}

/**
 * `sign * Σ value_of(el_id)` over the connected elements of `container` whose bus
 * `bus_lost(bus_me)` flags: what a family loses (in generator convention when `sign`
 * is the family's own: +1 generators / static generators, -1 loads / storage units /
 * shunts) when those buses leave the solved grid.
 */
template<class Container, class BusLost, class ValueOf>
inline real_type sum_setpoints_if(const Container & container,
                                  real_type sign,
                                  BusLost bus_lost,
                                  ValueOf value_of)
{
    const int nb_el = container.nb();
    const std::vector<bool> & status = container.get_status();
    const GlobalBusIdVect & buses = container.get_bus_id();
    real_type res = 0.;
    for(int el_id = 0; el_id < nb_el; ++el_id){
        if(!status[el_id]) continue;
        const int bus_me = buses(el_id).cast_int();
        if(bus_me == BaseConstants::_deactivated_bus_id) continue;
        if(!bus_lost(bus_me)) continue;
        res += value_of(el_id);
    }
    return sign * res;
}

/**
 * Σ of the active setpoints (generator convention) of the converter stations of the
 * active HVDC lines of `hvdc_lines` whose bus `bus_lost(bus_me)` flags: what the solved
 * grid loses when those converters leave it. A line keeps the converter that stays in
 * the main component injecting its scheduled power (see
 * `HvdcLineContainer::_disconnect_if_not_in_main_component`), so only the stranded
 * station(s) count -- a rectifier draws from the grid it leaves (a negative setpoint,
 * the balance loses a consumption), an inverter feeds it (a positive one). A station
 * already open (the far end of a cross-border link, outside the solved grid since the
 * start: its side keeps its bus id) was never in the balance and does not count.
 */
template<class HvdcContainer, class BusLost, class LineSkipped>
inline real_type sum_hvdc_station_setpoints_if(const HvdcContainer & hvdc_lines,
                                               BusLost bus_lost,
                                               LineSkipped line_skipped)
{
    const int nb_el = hvdc_lines.nb();
    const std::vector<bool> & status = hvdc_lines.get_status_global();
    const GlobalBusIdVect & bus_1 = hvdc_lines.get_bus_id_side_1();
    const GlobalBusIdVect & bus_2 = hvdc_lines.get_bus_id_side_2();
    const auto & side_1 = hvdc_lines.get_stations_side_1();
    const auto & side_2 = hvdc_lines.get_stations_side_2();
    const std::vector<bool> & status_1 = side_1.get_status();
    const std::vector<bool> & status_2 = side_2.get_status();
    real_type res = 0.;
    for(int el_id = 0; el_id < nb_el; ++el_id){
        if(!status[el_id] || line_skipped(el_id)) continue;
        const int b1 = bus_1(el_id).cast_int();
        const int b2 = bus_2(el_id).cast_int();
        if(status_1[el_id] && b1 != BaseConstants::_deactivated_bus_id && bus_lost(b1)) res += side_1.get_target_p(el_id);
        if(status_2[el_id] && b2 != BaseConstants::_deactivated_bus_id && bus_lost(b2)) res += side_2.get_target_p(el_id);
    }
    return res;
}
// every line counted
template<class HvdcContainer, class BusLost>
inline real_type sum_hvdc_station_setpoints_if(const HvdcContainer & hvdc_lines, BusLost bus_lost)
{
    return sum_hvdc_station_setpoints_if(hvdc_lines, bus_lost, [](int){ return false; });
}

}  // namespace slack_redistribution
}  // namespace ls2g

#endif  // LS2G_SLACK_REDISTRIBUTION_H
