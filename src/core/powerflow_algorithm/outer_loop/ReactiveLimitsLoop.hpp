// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef REACTIVE_LIMITS_LOOP_H
#define REACTIVE_LIMITS_LOOP_H

#include <limits>
#include <vector>

#include "BaseOuterLoop.hpp"
#include "batch_algorithm/BusQCheck.hpp"

// ReactiveLimitsLoop::frozen_buses, VoltageMonitoringLoop::switched_on and
// HvdcAcEmulationLimitsLoop::regimes: the state the last solve left a loop in
#define LS2G_HAS_OUTER_LOOP_STATE_ACCESSORS 1

namespace ls2g {

class LSGrid;

/**
 * OpenLoadFlow's ReactiveLimits outer loop (ReactiveLimitsOuterLoop, 2.3.0), bus by bus.
 *
 * A controller bus -- a bus whose voltage its units hold -- needs some reactive power from
 * them: the bus' generation. When that leaves the sum of their limits by more than
 * `max_reactive_power_mismatch`, the bus is switched PQ, its generation frozen at the limit
 * (PV -> PQ); a frozen bus whose voltage came back on the side of its set-point the limit
 * was stopping it from reaching is switched PV again (PQ -> PV), at most
 * `max_pq_pv_switch` times; and one whose limit moved since is frozen at the new one. If
 * every PV bus would switch, the strongest one stays PV (highest nominal voltage, then
 * highest target P).
 *
 * Fixed pattern. A controller bus holding its own voltage (the ordinary PV path) reserves a
 * BusVoltageControl (its Vm unknown and Q row, pinned while it is PV); making it PQ is a
 * value edit of the algorithm's injection (OuterInjections::Sbus) and of that control; making it
 * PV again brings its magnitude back to its set-point within the next solve's first step (OuterControls::lift_vm). The bus' units share what is frozen as the results split any bus'
 * reactive power. A bus whose units are controllers of a voltage-control group (remote
 * regulation, an SVC) is frozen by holding each of them at its own limit
 * (VoltageControllerHold, VoltageControl::set_held_controllers), the group's other
 * controllers regulating on; released, they regulate again.
 *
 * Trigger (detect): bus_q_check (BusQCheck.hpp) on the PV buses, compared with the
 * loop's tolerance, HIGH_Q / LOW_Q; LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q on the
 * frozen ones it would release.
 *
 * An SVC's limits are its susceptance range at the bus' voltage, so they move with the
 * solve. In robust mode (`robust_mode` and the realistic band: the driver's unless the loop
 * sets its own), a remote controller bus whose own voltage is unrealistic is
 * frozen at its units' target Q (MIN_REALISTIC_V / MAX_REALISTIC_V in OpenLoadFlow) and
 * restarted from `robust_restart_vm_pu`, as is one frozen at a limit with such a voltage. A
 * generator's limits follow the target P an outer loop gave it (LSGrid::gen_limits_at_outer_target, its
 * capability curve), so a frozen bus whose units moved is frozen again at the new limit.
 */
class LS2G_API ReactiveLimitsLoop final : public BaseOuterLoop
{
    public:
        /// The loop's parameters, OpenLoadFlow's values by default; fixed at construction.
        struct Params {
            /// OpenLoadFlow's reactiveLimitsMaxPqPvSwitch
            int max_pq_pv_switch = 3;
            /// OpenLoadFlow's maxReactivePowerMismatch (its newtonRaphsonConvEpsPerEq with the
            /// default stopping criterion), pu of `mismatch_base_mva`
            real_type max_reactive_power_mismatch = 1e-4;
            /// the base of max_reactive_power_mismatch, MVA (OpenLoadFlow's own)
            real_type mismatch_base_mva = 100.;
            /// OpenLoadFlow's voltageRemoteControlRobustMode: a remote controller whose own bus'
            /// voltage is unrealistic stops regulating, at its units' target Q, its bus restarted
            /// at `robust_restart_vm_pu`. 1 on, 0 off, -1 (default): the driver's
            /// (OuterLoopDriverParams::voltage_remote_control_robust_mode) -- one parameter in
            /// OpenLoadFlow, for the loop and the unrealistic-voltage check alike
            int robust_mode = -1;
            /// OpenLoadFlow's minRealisticVoltage / maxRealisticVoltage, pu (the robust mode
            /// compares with them, with a margin). NaN (default): the driver's, as robust_mode
            real_type min_realistic_voltage = std::numeric_limits<real_type>::quiet_NaN();
            real_type max_realistic_voltage = std::numeric_limits<real_type>::quiet_NaN();
            /// OpenLoadFlow's REALISTIC_VOLTAGE_MARGIN
            real_type realistic_voltage_margin = 1.02;
            /// the magnitude the robust mode restarts a bus from, pu
            real_type robust_restart_vm_pu = 1.;
        };

        ReactiveLimitsLoop();
        explicit ReactiveLimitsLoop(const Params & params);
        const Params & params() const { return params_; }

        /// One controller bus the last solve left frozen.
        struct FrozenBus {
            int bus_solver;
            int state;          ///< -1 at its min, +1 at its max
            bool realistic;     ///< frozen by the robust mode, at its target Q
        };
        /// the buses the last solve left frozen: read by an external batch solver (gpusim2grid's
        /// outer loops). A solve resuming from that one reads its units' voltage-control
        /// statuses instead (OuterContext::resumed), so a unit is held again wherever it now is
        std::vector<FrozenBus> frozen_buses() const {
            std::vector<FrozenBus> res;
            for (const ControllerBus & bus : buses_)
                if (bus.state != 0) res.push_back(FrozenBus{bus.bus_solver, bus.state, bus.realistic});
            return res;
        }

    protected:
        std::string _name() const override { return "ReactiveLimits"; }
        void _declare(const OuterContext & ctx) const override;
        bool _is_needed(const OuterContext & ctx) const override;
        void _initialize(OuterContext & ctx) override;
        void _detect(const OuterContext & ctx, std::vector<LimitViolation> & out) const override;
        OuterLoopStatus _check(OuterContext & ctx) override;
        bool _can_fix_unrealistic_state() const override { return true; }
        std::unique_ptr<BaseOuterLoop> _clone() const override {
            return std::unique_ptr<BaseOuterLoop>(new ReactiveLimitsLoop(*this));
        }
        AlgoConfig _get_params() const override;
        void _adjoint_terms(OuterAdjointTerms & out) const override;
        /// every unit holding a frozen bus: AT_MIN_Q / AT_MAX_Q, AT_TARGET_Q for the robust mode's
        void _end_state(OuterEndState & out) const override;

    private:
        /// A controller bus, and where the loop left it.
        struct ControllerBus {
            int entry = -1;          ///< its entry in plan_
            int bus_solver = -1;
            bool local = true;       ///< held through the PV path (else: by a group)
            real_type min_q = 0.;    ///< the sum of its storage units' and stations' limits, MVar
            real_type max_q = 0.;
            int reg_bus_solver = -1; ///< the bus it regulates
            int group = -1;          ///< its voltage-control group (-1: a local bus)
            real_type target_vm = 1.;    ///< its set-point, pu
            real_type nominal_v = 0.;    ///< kV, for the strongest PV bus
            real_type target_p = 0.;     ///< MW, its units' target P, for the same
            int state = 0;           ///< 0 PV, -1 frozen at its min, +1 at its max
            bool realistic = false;  ///< frozen by the robust mode (at its target Q), not a limit
            real_type target_q = 0.; ///< MVar, its units' target Q (the robust mode's)
            real_type frozen_q = 0.;     ///< MVar, while frozen
            /// while frozen at a limit: how that limit moves with each unit's target P
            std::vector<OuterQSlope> slopes;
            int nb_pv_pq = 0;        ///< how many times it was switched PV -> PQ
            /// an idle standby SVC's bus (a voltage monitor, held by the plan): checked only
            /// once the VoltageMonitoring loop switched it on (StandbySvcControl)
            int monitor_svc = -1;
            /// a local bus' PV / PQ switch (null for the others)
            BusVoltageControl * voltage = nullptr;
            /// a group's bus: the kind (VoltageControlSolverData) and element id of each of its
            /// controllers, the plan's order -- the units it holds when frozen
            std::vector<int> ctrl_kind;
            std::vector<int> ctrl_elem;
        };

        /// the plan of every controller bus of `ctx` (bus_q_check)
        /// whether `ctx` has a voltage monitor (a held SVC controller of the plan)
        static bool _has_monitor(const OuterContext & ctx);
        /// the generation of a PV controller bus in this solve, MVar
        real_type _bus_q(const OuterContext & ctx, const ControllerBus & bus) const;
        /// its limits in this solve (an SVC's at the bus' voltage), MVar
        void _limits(const OuterContext & ctx, const ControllerBus & bus, real_type & q_min, real_type & q_max) const;
        /// one controller's limit in this solve, MVar
        real_type _controller_limit(const OuterContext & ctx, int ctrl_pos, bool max) const;
        /// the target P a generator's limits are read at in this solve (MW, NaN: its fixed ones)
        static real_type _gen_target_p(const OuterContext & ctx, int gen_id);
        /// how a generator's limit moves with that target P, MVar per MW
        static real_type _gen_limit_slope(const OuterContext & ctx, int gen_id, bool max);
        /// one switch the current solve calls for: bus `k` of buses_, and why
        struct Switch {
            int k;
            LimitViolationType type;
            real_type value;     ///< its generation (MVar) / the voltage it regulates (kV)
            real_type limit;     ///< the limit it left (MVar) / its set-point (kV)
            bool realistic = false;  ///< the robust mode's (frozen at its target Q)
            bool group_holds = false;  ///< a release test its group's regulation settled
        };
        /// for each voltage-control group, whether a controller of it still regulates without
        /// a slope: its regulated bus is then at the set-point by construction
        std::vector<char> _groups_holding(const OuterContext & ctx) const;
        /// the switches the current solve calls for, as OpenLoadFlow's check computes them;
        /// `kept` (when given) receives the frozen buses' release tests that did not trigger
        void _evaluate(const OuterContext & ctx, std::vector<Switch> & to_pq,
                       std::vector<Switch> & to_pv, std::vector<int> & moved,
                       int & remaining_pv, std::vector<Switch> * kept = nullptr) const;
        /// freeze / release a local bus in the algorithm's state
        void _freeze(OuterContext & ctx, ControllerBus & bus, real_type q_mvar, int state) const;
        void _release(OuterContext & ctx, ControllerBus & bus) const;
        /// a resumed solve: where the solve it resumes from left `bus`, read off its units'
        /// statuses (0 regulating, -1 at its min, +1 at its max), and whether by the robust mode
        int _resumed_state(const OuterEndState & from, const ControllerBus & bus, bool & realistic) const;
        // a resumed solve: the buses frozen again start from the previous solve's magnitude
        void _restart_frozen_vm(OuterContext & ctx) const;
        /// the robust mode of this solve, and the band out of which a remote controller's own
        /// voltage is unrealistic (the margin applied): the loop's own where set, the driver's
        /// otherwise (OuterContext::driver_params)
        bool _robust(const OuterContext & ctx) const;
        void _realistic_band(const OuterContext & ctx, real_type & v_low, real_type & v_high) const;

        // per solve (see _initialize)
        bus_q_check::BusQPlan plan_;
        std::vector<ControllerBus> buses_;

        const Params params_;
};

}  // namespace ls2g

#endif  // REACTIVE_LIMITS_LOOP_H
