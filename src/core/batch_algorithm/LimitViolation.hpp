// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LIMITVIOLATION_H
#define LIMITVIOLATION_H

#include "Utils.hpp"
#include <algorithm>
#include <limits>
#include <string>

namespace ls2g {

// the kind of element on which a limit was violated
enum class LS2G_API ViolationElementType : int {
    BUS = 0,
    LINE = 1,
    TRAFO = 2,
    GRID = 3,  // the whole grid / contingency, not a specific element (see LimitViolationType::DIVERGENCE)
    // an hvdc line, by its own id (see LimitViolationType::HIGH_P); also the release of one of
    // its VSC stations frozen at a reactive limit (LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q,
    // `side` the station's end, see LSGrid::set_hvdc_can_be_pv)
    HVDC = 4,
    // a generator, by its own id. Its ACTIVE power (LOW_P / HIGH_P) and, for a PQ machine
    // pinned at a reactive limit, the voltage of the bus it would regulate
    // (LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q), and, for a machine regulating a REMOTE
    // bus, the voltage of its own bus (LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL,
    // ReactiveLimits' robust mode). A REGULATING machine's reactive
    // violation is reported on the BUS instead, because how a bus' reactive power is
    // divided between its machines is a convention, while the active one is divided by the
    // participation factors the caller chose. See BusQCheck.hpp / GenPCheck.hpp /
    // GenPvReleaseCheck.hpp.
    GENERATOR = 5,
    // a storage unit, by its own id -- same statement as GENERATOR, since a storage unit
    // takes a share of the distributed slack under the same rule (SlackParticipation).
    // /!\ `value` and `limit` are in the GENERATOR convention (positive = injected into
    // the grid), like the unit's min_q_mvar / max_q_mvar and unlike its target_p_mw /
    // res_p_mw, which this library stores in the load convention.
    STORAGE = 6,
    // a static var compensator, by its own id: an idle SVC carrying a standby automaton
    // that the voltage of the bus it regulates would switch on
    // (LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY, see SvcStandbyCheck.hpp), or a
    // fixed-Q SVC an outer loop froze at a reactive limit that would regulate again
    // (LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q, see GenPvReleaseCheck.hpp)
    SVC = 7,
    // a load / a static generator, by its own id: one that can join the slack, which the
    // DistributedSlack outer loop parks at a bound of its active range or releases
    // (OuterDecision PARK / UNPARK, LOW_P / HIGH_P, in the generator convention)
    LOAD = 8,
    SGEN = 9
};

// the kind of limit that was violated
enum class LS2G_API LimitViolationType : int {
    LOW_VOLTAGE = 0,
    HIGH_VOLTAGE = 1,
    CURRENT = 2,
    NOT_SIMULATED = 3,  // a pre-check (graph connectivity) skipped the contingency: the solver was never invoked
    DIVERGENCE = 4,  // the solver was invoked (for the contingency, or the pre-contingency "n" case) but did not converge
    // The reactive power the machines holding ONE BUS' voltage had to produce left what
    // they are capable of -- the summed capability of its voltage-regulating generators,
    // hvdc converter stations and voltage-mode SVCs. Unlike the three above this is not a
    // limit one may choose to exceed: a machine simply cannot produce reactive power it
    // does not have, so the converged solution the solver returned is not a state the grid
    // can reach -- its voltage set-point could not actually be held. See
    // ViolationCategory::PHYSICAL and compute_physical_violations. Checked per bus, not per
    // machine, because which machine of a bus "produces" which share of its reactive power
    // is a modelling convention (see LSGrid::_split_q_residual_per_bus), while what the
    // bus as a whole can produce is not.
    LOW_Q = 5,
    HIGH_Q = 6,
    // An active power above what the element can deliver. On an HVDC: the active power of
    // an angle-droop ("AC emulation") line left what its converters can transmit, with
    // `side` saying which direction and therefore which limit (1 for 1 -> 2, against
    // pmax_1to2_mw; 2 for the other way, against pmax_2to1_mw). On a GENERATOR: the
    // distributed slack -- solved inside the Jacobian, by participation factors that know
    // nothing about limits -- asked a machine for more than its max_p_mw.
    // Physical for the same reason as LOW_Q / HIGH_Q and unlike CURRENT: a branch above
    // its thermal rating is a state the grid reaches and should not sit in, while a
    // converter beyond its maximum power is a state it does not reach -- its own control
    // saturates first, which is what `status_droop = +/-1` models. Reported (see
    // compute_physical_violations), never enforced: nothing clamps the droop.
    // On a STORAGE: the same as on a generator, in the generator convention (see above).
    HIGH_P = 7,
    // ... and the other way: below what it can deliver. Only a generator or a storage unit
    // carrying the distributed slack can be reported here (an hvdc line's two directions
    // are two HIGH_P with a different `side`, see above).
    LOW_P = 8,
    // A PQ GENERATOR an outer loop pinned at its MINIMUM reactive power (flagged as such by
    // the caller, see LSGrid::set_gen_can_be_pv) whose regulated bus sits BELOW the target
    // it would hold: it absorbs too much for that target, and OpenLoadFlow's ReactiveLimits
    // loop would switch it back to PV (its PQ -> PV direction, the mirror of LOW_Q /
    // HIGH_Q): the converged solution assumes a control the loop would not leave in place.
    // `value` the regulated bus' voltage and `limit` the target, both in kV; the "LOW" in
    // the name says which side the excess is on (value below limit), and downstream code
    // relies on it. See GenPvReleaseCheck.hpp. Also on an
    // SVC flagged as frozen at a reactive limit (LSGrid::set_svc_can_be_pv).
    // ViolationCategory::CONTROL: the unit could hold its set-point again, nothing physical
    // stops it.
    LOW_VOLTAGE_AT_MIN_Q = 9,
    // ... and the mirror: pinned at its MAXIMUM, regulated bus ABOVE the target (value
    // above limit).
    HIGH_VOLTAGE_AT_MAX_Q = 10,
    // A non-regulating SVC carrying a standby automaton (flagged by the caller, see
    // LSGrid::set_svc_standby) whose regulated bus sits BELOW the automaton's low voltage
    // threshold: OpenLoadFlow's MonitoringVoltageOuterLoop would switch it to voltage
    // control. ViolationCategory::CONTROL, like LOW_VOLTAGE_AT_MIN_Q: the converged
    // solution assumes a control the loop would not leave in place. `value` the regulated
    // bus' voltage and `limit` the threshold, both in kV (value below limit). See
    // SvcStandbyCheck.hpp.
    LOW_VOLTAGE_SVC_STANDBY = 11,
    // ... and the mirror: regulated bus ABOVE the high voltage threshold (value above limit).
    HIGH_VOLTAGE_SVC_STANDBY = 12,
    // A GENERATOR regulating a REMOTE bus whose OWN bus sits BELOW the lowest voltage the
    // ReactiveLimits loop deems realistic for a controller (its min_realistic_voltage):
    // OpenLoadFlow's ReactiveLimits loop, in its "robust" remote voltage control mode,
    // switches such a controller to PQ at its target reactive power rather than let it hold
    // the remote target at that price. ViolationCategory::PHYSICAL: a controller's own bus
    // at that voltage is a state the equipment is not meant to reach. `value`
    // the generator's own bus voltage and `limit` the threshold, both in kV of that bus
    // (value below limit). The trigger of ReactiveLimitsLoop's robust mode.
    LOW_VOLTAGE_REMOTE_CONTROL = 13,
    // ... and the mirror: own bus ABOVE the highest realistic voltage (value above limit).
    HIGH_VOLTAGE_REMOTE_CONTROL = 14,
    // An angle-droop ("AC emulation") HVDC line an outer loop froze at its active power
    // limit (flagged by the caller, see LSGrid::set_hvdc_ac_emulation_frozen) whose droop
    // would now ask for LESS than that limit: OpenLoadFlow's AcHvdcAcEmulationLimits loop
    // would not saturate it, the line would follow its droop. ViolationCategory::CONTROL,
    // like LOW_VOLTAGE_AT_MIN_Q: the converged solution assumes a control the loop would not
    // leave in place. `side` the direction it is frozen in (1: 1 -> 2), `value` the flow its
    // droop asks for in that direction and `limit` the limit, both in MW (value below limit).
    // See HvdcPCheck.hpp.
    HVDC_AC_EMULATION_RELEASE = 15,
    // The active power the single slack bus absorbed is above OpenLoadFlow's
    // slackBusPMaxMismatch: its DistributedSlack loop would share it on the units that take
    // part in the slack (see outer_loop/DistributedSlackLoop.hpp). element_type GRID,
    // `value` the mismatch (MW, > 0: the units must inject more) and `limit` the threshold.
    // ViolationCategory::CONTROL: the units can take it, the solve just did not share it.
    SLACK_MISMATCH = 16,
    // A TRANSFORMER whose phase tap changer regulates the active power through one of its
    // sides (`side`) off its target by more than its deadband: OpenLoadFlow's PhaseControl
    // loop would move the shift (see outer_loop/PhaseControlLoop.hpp). `value` that active
    // power and `limit` the target, MW. ViolationCategory::CONTROL.
    PHASE_CONTROL_P = 17,
    // A TRANSFORMER whose phase tap changer limits the current through one of its sides
    // (`side`) above that limit: the loop would move the tap. `value` the current and `limit`
    // the limit, A. ViolationCategory::CONTROL.
    PHASE_LIMITER_CURRENT = 18,
    // A BUS whose voltage transformers regulate (their ratio tap changers, LSGrid::
    // set_trafo_ratio_tap_regulation) and no generator does, off their target by more than
    // half their deadband: OpenLoadFlow's TransformerVoltageControl loop would move the taps
    // (see outer_loop/TransformerVoltageControlLoop.hpp). `value` the voltage and `limit` the
    // target, kV. ViolationCategory::CONTROL.
    TRANSFORMER_VOLTAGE_DEADBAND = 19,
    // A BUS whose voltage shunts regulate (their sections, LSGrid::set_shunt_section_regulation)
    // and no generator nor transformer does, off its target by more than half the deadband (by
    // more than the detection tolerance without one): OpenLoadFlow's ShuntVoltageControl loop
    // would switch sections (see outer_loop/ShuntVoltageControlLoop.hpp). `value` the voltage
    // and `limit` the target, kV. ViolationCategory::CONTROL.
    SHUNT_VOLTAGE_CONTROL = 20,
    // The batch does not support what this contingency trips (a generator regulating a remote
    // bus, a shunt the ShuntVoltageControl loop owns, ...), and nothing solved the row in its
    // place (ContingencyAnalysis' batch_unsupported_fallback, off or unable to). Unlike
    // NOT_SIMULATED, the contingency itself is fine: a one-off solve of it (LSGrid::ac_pf on
    // the grid with the elements out) can be run. The reason is per row (see
    // BaseBatchSweep::get_batch_unsupported_reasons). element_type GRID, ViolationCategory::SOLVER.
    BATCH_UNSUPPORTED = 21,
    // The solve ran and its Newton converged, but the state was rejected by the outer loops'
    // realistic-voltage check (OuterLoopDriverParams::min_realistic_voltage /
    // max_realistic_voltage, ErrorType::UnrealisticState): OpenLoadFlow's UNREALISTIC_STATE.
    // Not a divergence, the solver found a state. Reported as one GRID entry (value / limit
    // NaN), followed by one BUS entry per bus outside the band: `element_id` the grid bus,
    // `value` its voltage and `limit` the bound it crossed, both in kV of that bus.
    // ViolationCategory::SOLVER.
    UNREALISTIC_STATE = 22,
    // An outer loop declared the solve failed (ErrorType::OuterLoopFailed, eg a slack the
    // DistributedSlack loop could not share with fail_on_residue; OuterRowResult::failed_loop
    // names it). element_type GRID, ViolationCategory::SOLVER.
    OUTER_LOOP_FAILED = 23,
    // The linear solver failed (ErrorType::SingularMatrix, SolverAnalyze, SolverFactor, ...),
    // or the algorithm could not run at all: OpenLoadFlow's SOLVER_FAILED. DIVERGENCE is left
    // for a genuine non-convergence (TooManyIterations, InifiniteValue). element_type GRID,
    // ViolationCategory::SOLVER.
    SOLVER_FAILED = 24,
    // The solve converged, but part of the active power balancing went to buses where no unit
    // could take it -- the angle reference when no unit able to join the slack is left: power
    // the grid model cannot account for (ErrorType::ActivePowerUnbalanced). Reported when its
    // magnitude is above the threshold (LSGrid::set_max_active_power_mismatch_mw, the batch's
    // `max_active_power_mismatch_mw`). element_type GRID, `value` the mismatch (MW, generator
    // convention: > 0 when the grid lacks production) and `limit` the threshold.
    // ViolationCategory::PHYSICAL: the voltages are a solution, but of a grid with an injection
    // no element makes.
    ACTIVE_POWER_UNBALANCED = 25
};

/**
 * What KIND of statement a violation is -- a property of its `LimitViolationType`, and the
 * first thing to read: the three kinds do not mean the same thing and must not be acted on
 * the same way.
 *
 * A pure function of the type (`violation_category`), not a field, so the two can never
 * disagree.
 */
enum class LS2G_API ViolationCategory : int {
    /// A limit chosen by an operator, which the grid CAN leave: a bus outside its voltage
    /// range, a branch above its current rating. The solution is a state the grid can
    /// reach -- it is just a state nobody wants to sit in, and things eventually break.
    /// LOW_VOLTAGE, HIGH_VOLTAGE, CURRENT.
    OPERATIONAL = 0,
    /// A limit of the equipment itself, which nothing can leave. A violation here says the
    /// converged solution is NOT physically realizable, whatever anyone decides: the
    /// control it assumes (a voltage set-point held by machines that would have to produce
    /// reactive power they do not have, an hvdc converter transmitting more than it can, a
    /// distributed slack asking a machine for power it does not have) cannot happen. It is a
    /// statement about the model's assumptions, not about how the grid is being operated.
    /// LOW_Q, HIGH_Q, LOW_P, HIGH_P, LOW_VOLTAGE_REMOTE_CONTROL, HIGH_VOLTAGE_REMOTE_CONTROL,
    /// ACTIVE_POWER_UNBALANCED (an injection no element makes).
    PHYSICAL = 1,
    /// Not a limit at all: what the solver did. A divergence in particular says nothing
    /// about the grid -- the state may be perfectly feasible and the algorithm simply
    /// failed to find it, or there may be no solution; this does not distinguish the two.
    /// NOT_SIMULATED, DIVERGENCE, BATCH_UNSUPPORTED, UNREALISTIC_STATE, OUTER_LOOP_FAILED,
    /// SOLVER_FAILED.
    SOLVER = 2,
    /// Not a limit either: a control or an automaton whose action the solution did not apply,
    /// so a set-point is not followed. The equipment could do it -- an idle standby SVC its
    /// automaton would switch on, a unit frozen at a reactive limit that could hold its
    /// set-point again, a saturated hvdc droop that would release, a slack mismatch the units
    /// could take -- and an outer loop would. The state is reachable; it is not the one the
    /// controls would settle in.
    /// LOW_VOLTAGE_AT_MIN_Q, HIGH_VOLTAGE_AT_MAX_Q, LOW_VOLTAGE_SVC_STANDBY,
    /// HIGH_VOLTAGE_SVC_STANDBY, HVDC_AC_EMULATION_RELEASE, SLACK_MISMATCH, PHASE_CONTROL_P,
    /// PHASE_LIMITER_CURRENT, TRANSFORMER_VOLTAGE_DEADBAND, SHUNT_VOLTAGE_CONTROL.
    CONTROL = 3
};

/// The category of a violation type. Every type has exactly one; see ViolationCategory.
inline ViolationCategory violation_category(LimitViolationType violation_type) noexcept
{
    switch(violation_type){
        case LimitViolationType::LOW_VOLTAGE:
        case LimitViolationType::HIGH_VOLTAGE:
        case LimitViolationType::CURRENT:
            return ViolationCategory::OPERATIONAL;
        case LimitViolationType::LOW_Q:
        case LimitViolationType::HIGH_Q:
        case LimitViolationType::HIGH_P:
        case LimitViolationType::LOW_P:
        case LimitViolationType::LOW_VOLTAGE_REMOTE_CONTROL:
        case LimitViolationType::HIGH_VOLTAGE_REMOTE_CONTROL:
        case LimitViolationType::ACTIVE_POWER_UNBALANCED:
            return ViolationCategory::PHYSICAL;
        case LimitViolationType::LOW_VOLTAGE_AT_MIN_Q:
        case LimitViolationType::HIGH_VOLTAGE_AT_MAX_Q:
        case LimitViolationType::LOW_VOLTAGE_SVC_STANDBY:
        case LimitViolationType::HIGH_VOLTAGE_SVC_STANDBY:
        case LimitViolationType::HVDC_AC_EMULATION_RELEASE:
        case LimitViolationType::SLACK_MISMATCH:
        case LimitViolationType::PHASE_CONTROL_P:
        case LimitViolationType::PHASE_LIMITER_CURRENT:
        case LimitViolationType::TRANSFORMER_VOLTAGE_DEADBAND:
        case LimitViolationType::SHUNT_VOLTAGE_CONTROL:
            return ViolationCategory::CONTROL;
        default:  // NOT_SIMULATED, DIVERGENCE, BATCH_UNSUPPORTED, UNREALISTIC_STATE, OUTER_LOOP_FAILED, SOLVER_FAILED
            return ViolationCategory::SOLVER;
    }
}

/// Why a solve that ran did not converge, as a violation type: what the GRID entry of a row
/// (or of LSGrid::get_violations) that failed says. DIVERGENCE for a genuine non-convergence,
/// and as the fallback of an error that names no other cause.
inline LimitViolationType violation_type_of_error(ErrorType error) noexcept
{
    switch(error){
        case ErrorType::UnrealisticState:
            return LimitViolationType::UNREALISTIC_STATE;
        case ErrorType::OuterLoopFailed:
            return LimitViolationType::OUTER_LOOP_FAILED;
        case ErrorType::SingularMatrix:
        case ErrorType::SolverAnalyze:
        case ErrorType::SolverFactor:
        case ErrorType::SolverReFactor:
        case ErrorType::SolverSolve:
        case ErrorType::NotInitError:
        case ErrorType::LicenseError:
        case ErrorType::NotImplemented:
            return LimitViolationType::SOLVER_FAILED;
        default:  // TooManyIterations, InifiniteValue, NoError
            return LimitViolationType::DIVERGENCE;
    }
}

// Default relative tolerance of the OPERATIONAL checks (`violation_rel_tol`): a value
// is reported only when it is beyond its (threshold-tightened) limit by more than this
// fraction of that limit -- v < low_eff * (1 - rel_tol), v > high_eff * (1 + rel_tol),
// amps > threshold * limit * (1 + rel_tol). A bus a regulator holds exactly at its vmax
// comes out of a solve at vmax +/- a few ulps, and the last bit then decided whether it
// was reported (it differed between the one-off solve, the batch and gpusim2grid).
// 1e-9 is ~0.4 mV on a 400 kV bus: far below anything physical, far above rounding.
constexpr real_type DEFAULT_VIOLATION_REL_TOL = 1e-9;

// a single limit violation, as detected by ContingencyAnalysis (see compute_limit_violations)
// and by the physical-limit checks (see compute_physical_violations)
struct LS2G_API LimitViolation {
    ViolationElementType element_type;
    // grid-model bus id for BUS ; local (0-based, own type) line / trafo / hvdc line /
    // generator / storage / svc id otherwise ; unused (-1) for GRID
    int element_id;
    // 1 or 2 for LINE / TRAFO (the terminal) and for HVDC (the direction: 1 means the flow
    // leaves side 1, ie 1 -> 2; for HVDC_AC_EMULATION_RELEASE the direction the line is
    // frozen in) ; unused (0) for BUS / GENERATOR / STORAGE / SVC / GRID
    int side;
    LimitViolationType violation_type;
    // value reached: MVAr for LOW_Q / HIGH_Q (what the machines holding that bus had to
    // produce), MW for LOW_P / HIGH_P (an hvdc line's flow leaving `side`, always positive;
    // a generator's or a storage unit's own converged active power, signed and in the
    // generator convention), kV for LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q (the voltage
    // of the bus the pinned generator would regulate) and for LOW_VOLTAGE_SVC_STANDBY /
    // HIGH_VOLTAGE_SVC_STANDBY (the voltage of the bus the standby SVC regulates) and for
    // LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL (the voltage of the remote
    // controller's own bus), MW for HVDC_AC_EMULATION_RELEASE (the flow the frozen line's
    // droop asks for in the direction `side` names), kV for a BUS UNREALISTIC_STATE (the
    // bus' voltage), MW for ACTIVE_POWER_UNBALANCED (the active power mismatch, generator
    // convention) ; unused (NaN) for the other GRID entries (NOT_SIMULATED / DIVERGENCE /
    // BATCH_UNSUPPORTED / UNREALISTIC_STATE / OUTER_LOOP_FAILED / SOLVER_FAILED)
    real_type value;
    // limit that was violated. For LOW_Q / HIGH_Q the SUMMED capability of the machines
    // holding that bus, not one machine's: min_q_mvar / max_q_mvar for a generator or an
    // hvdc converter station, b_min / b_max at the solved voltage for a voltage-mode SVC.
    // For HIGH_P the pmax of the direction `side` names (HVDC) or the generator's / storage
    // unit's max_p_mw; for LOW_P its min_p_mw. For LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q
    // the generator's target voltage, in kV of the regulated bus; for LOW_VOLTAGE_SVC_STANDBY
    // / HIGH_VOLTAGE_SVC_STANDBY the automaton's low / high threshold, in kV of the
    // regulated bus; for LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL the realistic
    // voltage bound, in kV of the controller's own bus; for HVDC_AC_EMULATION_RELEASE the pmax
    // of the direction the line is frozen in; for a BUS UNREALISTIC_STATE the realistic bound
    // it crossed, in kV of that bus; for ACTIVE_POWER_UNBALANCED the threshold the mismatch is
    // above (MW). Unused (NaN) for the other GRID entries
    real_type limit;
    // element name: LINE / TRAFO / HVDC / GENERATOR / STORAGE / SVC (from
    // LSGrid::set_line_names / set_trafo_names / set_dcline_names / set_gen_names /
    // set_storage_names / set_svc_names) or, for BUS,
    // the name of the *substation* the violating bus belongs
    // to (from LSGrid::set_substation_names) -- there is no per-bus name in LSGrid, only
    // per-substation ones. Empty string if the grid never had names set for the relevant
    // kind, or for GRID.
    std::string name{};

    /// see ViolationCategory: what kind of statement this violation is
    ViolationCategory category() const noexcept { return violation_category(violation_type); }
};

/// the GRID entry of a converged solve whose active power mismatch (MW) is above `limit_mw`
inline LimitViolation active_power_unbalanced_violation(real_type mismatch_mw, real_type limit_mw)
{
    return LimitViolation{ViolationElementType::GRID, -1, 0, LimitViolationType::ACTIVE_POWER_UNBALANCED,
                          mismatch_mw, limit_mw};
}

/**
 * How much worse than in the base case ("n") a violation already there must be for a row to
 * report it again. For each kind of violation, a threshold relative to the "n" value and an
 * absolute one; a row's violation is reported when, with
 * margin = min(absolute, relative * value in n):
 *
 *   CURRENT, HIGH_VOLTAGE   value > value in n + margin
 *   LOW_VOLTAGE             value < value in n - margin
 *
 * A violation the base case does not have is always reported. `report_all()` (the default) is a
 * margin of -infinity: every violation is reported, whatever its value in "n". +infinity
 * removes a threshold from the min. Both or none of the two thresholds of a kind are
 * report_all() (see batch_sweep_detail::check_violation_increase_thresholds): one alone would
 * make the other useless.
 */
struct LS2G_API ViolationIncreaseThresholds {
    static real_type report_all() noexcept {return -std::numeric_limits<real_type>::infinity();}

    real_type flow_prop = report_all();
    real_type flow_abs = report_all();  // kA
    real_type high_voltage_prop = report_all();
    real_type high_voltage_abs = report_all();  // kV
    real_type low_voltage_prop = report_all();
    real_type low_voltage_abs = report_all();  // kV

    bool operator==(const ViolationIncreaseThresholds & o) const noexcept {
        return flow_prop == o.flow_prop && flow_abs == o.flow_abs &&
               high_voltage_prop == o.high_voltage_prop && high_voltage_abs == o.high_voltage_abs &&
               low_voltage_prop == o.low_voltage_prop && low_voltage_abs == o.low_voltage_abs;
    }
    /// false when nothing can be left out: the "n" values are then not even looked up
    bool can_filter() const noexcept {
        return !(*this == ViolationIncreaseThresholds());
    }
    /// is a violation of value `value` to be reported, its value in "n" being `value_n`?
    bool to_report(LimitViolationType type, real_type value, real_type value_n) const noexcept {
        switch(type){
            case LimitViolationType::CURRENT:
                return value > value_n + margin(flow_prop, flow_abs, value_n);
            case LimitViolationType::HIGH_VOLTAGE:
                return value > value_n + margin(high_voltage_prop, high_voltage_abs, value_n);
            case LimitViolationType::LOW_VOLTAGE:
                return value < value_n - margin(low_voltage_prop, low_voltage_abs, value_n);
            default:
                return true;
        }
    }

    private:
        static real_type margin(real_type prop, real_type abs, real_type value_n) noexcept {
            if(prop == report_all()) return report_all();
            // an infinite `prop` is out of the min, even for a "n" value of 0 (0 * inf: NaN)
            if(prop == std::numeric_limits<real_type>::infinity()) return abs;
            return std::min(abs, prop * value_n);
        }
};

} // namespace ls2g

#endif  // LIMITVIOLATION_H
