// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef SVCCONTAINER_H
#define SVCCONTAINER_H

#include <limits>
#include <vector>

#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"

#include "Utils.hpp"
#include "VoltageSourceContainer.hpp"

namespace ls2g {

class SvcContainer;

class LS2G_API SvcInfo : public OneSideContainer_PQ::OneSidePQInfo
{
    public:
        int regulation_mode;       // SvcContainer::RegulationMode
        real_type target_vm_pu;    // VOLTAGE mode
        real_type slope_pu;        // VOLTAGE mode (0 = no slope / droop)
        real_type b_min;           // stored, NEVER enforced
        real_type b_max;           // stored, NEVER enforced
        bool voltage_regulator_on;  // is it in VOLTAGE mode
        VoltageRegulatorState voltage_regulator_state;  // SUSPENDED: in VOLTAGE mode, its target without a bus
        TerminalKind regulated_type;  // what it regulates in VOLTAGE mode (ITSELF: local control)
        int regulated_id;          // ... and which one (-1 for ITSELF)
        int regulated_bus_id;      // the bus of what it regulates, -1: none (suspended)
        bool standby;              // carries a standby automaton (SvcContainer::set_standby)
        real_type standby_low_vm_pu;   // its low voltage threshold, pu of the regulated bus (NaN if none)
        real_type standby_high_vm_pu;  // its high voltage threshold, pu of the regulated bus (NaN if none)
        real_type standby_low_target_vm_pu;   // the set-point it switches on at below the low threshold (NaN if none)
        real_type standby_high_target_vm_pu;  // ... above the high one (NaN if none)
        real_type b0_pu;           // the automaton's fixed susceptance, pu (0 if none)
        bool can_be_pv;            // frozen at a reactive limit by an outer loop (SvcContainer::set_can_be_pv)

        // where the last solve left it (results, see ResultStatus.hpp)
        VoltageControlStatus res_voltage_control_status;
        StandbyStatus res_standby_status;
        // its reactive range at the last AC solve, MVar: b_min + b0 / b_max + b0 times the square
        // of its own bus' voltage, the range of res_q_mvar (NaN: disconnected, or a DC solve)
        real_type res_min_q_mvar;
        real_type res_max_q_mvar;

        inline SvcInfo(const SvcContainer & r_data_svc, int my_id) noexcept;
};

/**
This class represents the list of Static Var Compensators (SVC).

An SVC injects reactive power only (its active power is ALWAYS 0). It follows the
IIDM model of powsybl: three regulation modes
  - VOLTAGE        : regulates the voltage of a bus (local or remote), optionally
                     with a voltage/reactive slope ("droop"). It stamps NOTHING in
                     Sbus, is NEVER PV, and is ALWAYS a controller of a
                     VoltageControl group (the bordered formulation), even for the
                     local non-sloped case;
  - REACTIVE_POWER : a fixed reactive injection (behaves like a non-regulating
                     generator / a load): stamps Q (and P = 0) into Sbus;
  - OFF            : behaves as if disconnected (nothing anywhere).

In VOLTAGE mode with what it regulates out of service, its control is suspended
(see RegulatedElements): it then injects nothing, as when OFF. Its reactive
set-point is the REACTIVE_POWER mode's alone, for OpenLoadFlow too.

The voltage side is VoltageSourceContainer's, "asked to regulate" being derived
from the mode (VOLTAGE), and the one thing an SVC does differently: it never
takes the PV path.

`b_min_` / `b_max_` are stored for introspection but NEVER enforced (no outer
loop, no limit check), mirroring the generator Qmin/Qmax handling.

An SVC may also carry a "standby automaton" (`set_standby`, powsybl's
`standbyAutomaton` extension): an SVC that idles while the voltage of the bus it
regulates stays inside [low, high] thresholds, and that OpenLoadFlow's
MonitoringVoltageOuterLoop switches to voltage control as soon as it leaves them.
Like the generators' `can_be_pv`, it is NEVER enforced nor read by a powerflow:
it only opens a non-regulating SVC to the physical check of that switch (see
SvcStandbyCheck.hpp) -- or, with its set-points, to OpenLoadFlow's VoltageMonitoring outer
loop (VoltageMonitoringLoop), which holds such an idle SVC in its voltage-control group and
switches it on by value.

`b0` (`set_b0`) is the automaton's fixed susceptance, which OpenLoadFlow holds apart from
the SVC's own range, in standby or not: a shunt at the SVC's bus, its reactive output part
of the SVC's.

`can_be_pv` (`set_can_be_pv`) is the generators' flag, for an SVC an outer loop
froze at a reactive limit (a voltage-mode SVC `bake_outer_loops` turned into a
fixed-Q one): it opens it to the PQ -> PV release check (GenPvReleaseCheck.hpp),
never read by a powerflow either.
**/
class LS2G_API SvcContainer final : public VoltageSourceContainer<SvcContainer>, public IteratorAdder<SvcContainer, SvcInfo>
{
    friend class SvcInfo;
    friend class VoltageSourceContainer<SvcContainer>;

    public:
        using DataInfo = SvcInfo;

        // /!\ these integer values are serialized verbatim (binary files and
        // pickles, as regulation_mode_): renumbering requires bumping
        // BINARY_FORMAT_VERSION (BinaryArchive.hpp). Guarded python side by
        // TestSerializedEnumValues in test_binary_serialization.py.
        enum RegulationMode {
            OFF = 0,
            VOLTAGE = 1,
            REACTIVE_POWER = 2
        };

        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)

        using StateRes = std::tuple<
           OneSideContainer_PQ::StateRes,
           std::vector<int>,        // regulation_mode_
           std::vector<real_type>,  // target_vm_pu_
           std::vector<real_type>,  // slope_pu_
           std::vector<real_type>,  // b_min_
           std::vector<real_type>,  // b_max_
           std::vector<int>,        // what is regulated: its type (a TerminalKind)
           std::vector<int>,        // ... and its id, see RegulatedElements
           std::vector<bool>,       // standby_ (appended; all false by default)
           std::vector<real_type>,  // standby_low_vm_pu_ (appended; NaN by default)
           std::vector<real_type>,  // standby_high_vm_pu_ (appended; NaN by default)
           std::vector<bool>,       // can_be_pv_ (appended; all false by default)
           std::vector<real_type>,  // standby_low_target_vm_pu_ (NaN by default)
           std::vector<real_type>,  // standby_high_target_vm_pu_ (NaN by default)
           std::vector<real_type>   // b0_pu_ (0 by default)
        >;
        enum StateResIdx {
            OSC_PQ_STATE = 0,
            REGULATION_MODE,
            TARGET_VM_PU,
            SLOPE_PU,
            B_MIN,
            B_MAX,
            REGULATED_TYPE,
            REGULATED_ID,
            STANDBY,
            STANDBY_LOW_VM_PU,
            STANDBY_HIGH_VM_PU,
            CAN_BE_PV,
            STANDBY_LOW_TARGET_VM_PU,
            STANDBY_HIGH_TARGET_VM_PU,
            B0_PU,
            NB_ELEM
        };
        static_assert(std::tuple_size<StateRes>::value == StateResIdx::NB_ELEM,
                      "SvcContainer::StateRes and StateResIdx do not match");

        SvcContainer() noexcept = default;
        ~SvcContainer() noexcept override = default;

        /// every SVC regulates its own bus (VOLTAGE mode), see LSGrid::set_svc_regulated_element
        void init(const std::vector<int> & regulation_mode,
                  const Eigen::Ref<const RealVect> & target_vm_pu,
                  const Eigen::Ref<const RealVect> & q_setpoint_mvar,
                  const Eigen::Ref<const RealVect> & slope_pu,
                  const Eigen::Ref<const RealVect> & b_min,
                  const Eigen::Ref<const RealVect> & b_max,
                  const Eigen::Ref<const Eigen::VectorXi> & bus_id);

        // pickle
        SvcContainer::StateRes get_state() const;
        void set_state(SvcContainer::StateRes & my_state);

        // fast binary serialization (additive alternative to pickle, see BinaryArchive.hpp)
        void save_binary(const std::string & path, bool atomic = true) const;
        static SvcContainer load_binary(const std::string & path);
        static const char * binary_type_tag() { return "SvcContainer"; }  // written into / checked against the binary file header

        // accessors
        // what the voltage-control plan reads, see VoltageSourceContainer
        static constexpr bool always_in_a_group = true;
        real_type get_slope_pu(int svc_id) const {return slope_pu_.coeff(svc_id);}
        /// a susceptance range (pu), not MVAr: an SVC is alone in its group
        real_type get_reactive_range(int svc_id) const {return get_b_max(svc_id) - get_b_min(svc_id);}
        real_type get_b_min(int svc_id) const {return b_min_.coeff(svc_id);}
        real_type get_b_max(int svc_id) const {return b_max_.coeff(svc_id);}
        bool has_slope(int svc_id) const {
            return std::abs(slope_pu_.coeff(svc_id)) > _tol_equal_float;
        }

        /**
         * The regulation mode of an SVC (RegulationMode: OFF, VOLTAGE, REACTIVE_POWER),
         * what `init` takes. A VOLTAGE-mode SVC is a
         * controller of a voltage-control group, a REACTIVE_POWER one injects its Q
         * setpoint and an OFF one nothing: the switch moves Sbus, the pv/pq split and the
         * plan.
         */
        void set_regulation_mode(int svc_id, int mode, DualAlgoControl & solver_control);
        /// the voltage / reactive slope (pu, 0: none) of a VOLTAGE-mode SVC
        void set_slope(int svc_id, real_type slope_pu, DualAlgoControl & solver_control);
        /// the susceptance range (pu, same base as `init`), refuses `b_min > b_max`
        void set_b_limits(int svc_id, real_type b_min, real_type b_max, DualAlgoControl & solver_control);

        /**
         * The "standby automaton" of each SVC (one entry per SVC): whether it carries
         * one, and its low / high voltage thresholds, in pu of the nominal voltage of the
         * bus it regulates (ignored, and stored as NaN, where `standby` is false). A
         * flagged SVC needs finite thresholds with low < high. It opens a non-regulating
         * SVC to the physical check of its switch to voltage control
         * (SvcStandbyCheck.hpp) and, with the set-points it switches on at (NaN where
         * unknown: it is then never switched on), to the VoltageMonitoring outer loop,
         * which reads it through the voltage-control plan (VoltageControlPlan).
         */
        void set_standby(const std::vector<bool> & standby,
                         const Eigen::Ref<const RealVect> & low_vm_pu,
                         const Eigen::Ref<const RealVect> & high_vm_pu,
                         const Eigen::Ref<const RealVect> & low_target_vm_pu,
                         const Eigen::Ref<const RealVect> & high_target_vm_pu);
        bool get_standby(int svc_id) const {return standby_[svc_id];}
        const std::vector<bool> & get_standby() const {return standby_;}
        real_type get_standby_low_vm_pu(int svc_id) const {return standby_low_vm_pu_.coeff(svc_id);}
        real_type get_standby_high_vm_pu(int svc_id) const {return standby_high_vm_pu_.coeff(svc_id);}
        real_type get_standby_low_target_vm_pu(int svc_id) const {return standby_low_target_vm_pu_.coeff(svc_id);}
        real_type get_standby_high_target_vm_pu(int svc_id) const {return standby_high_target_vm_pu_.coeff(svc_id);}
        /**
         * An idle standby SVC OpenLoadFlow's VoltageMonitoring loop may switch on: connected,
         * off (not regulating yet), flagged standby with both its set-points.
         */
        bool is_voltage_monitor(int svc_id) const {
            return status_[svc_id] && standby_[svc_id] &&
                   regulation_mode_(svc_id) == RegulationMode::OFF &&
                   std::isfinite(standby_low_target_vm_pu_.coeff(svc_id)) &&
                   std::isfinite(standby_high_target_vm_pu_.coeff(svc_id));
        }

        /**
         * The standby automaton's fixed susceptance of each SVC, pu (sn_mva base, at the
         * nominal voltage of the SVC's own bus; 0 for none): stamped into Ybus at the SVC's
         * bus whatever its mode, its reactive output added to the SVC's. Raises nothing
         * by itself: LSGrid::set_svc_b0 does.
         */
        void set_b0(const Eigen::Ref<const RealVect> & b0_pu);
        real_type get_b0_pu(int svc_id) const {return b0_pu_.coeff(svc_id);}

        // the voltage-control write-back (LSGrid::compute_results): the reactive output the
        // Newton solved for, plus the b0 part this container computed itself
        void set_voltage_control_q(int svc_id, real_type q_mvar) {res_q_(svc_id) = q_mvar + res_q_b0_.coeff(svc_id);}
        int get_regulation_mode(int svc_id) const {return regulation_mode_.coeff(svc_id);}

        /**
         * Flag the SVCs a caller knows an outer loop froze at a reactive limit (one bool
         * per SVC, false by default) -- the generators' `can_be_pv`. Never enforced nor
         * read by a powerflow: it only opens a non-regulating SVC to the PQ -> PV release
         * check (GenPvReleaseCheck.hpp).
         */
        void set_can_be_pv(const std::vector<bool> & can_be_pv){
            check_size(can_be_pv, nb(), "SvcContainer::set_can_be_pv");
            can_be_pv_ = can_be_pv;
        }
        bool get_can_be_pv(int svc_id) const {return can_be_pv_[svc_id];}
        const std::vector<bool> & get_can_be_pv() const {return can_be_pv_;}

        // ---- where the last solve left them, besides p, q and v (see ResultStatus.hpp) ----
        /// one entry per SVC: a StandbyStatus, stored as an int
        Eigen::Ref<const IntVect> get_res_standby_status() const {return res_standby_status_;}
        /// the SVCs the outer loops switched on (LSGrid::compute_results): one StandbyStatus per
        /// SVC, a negative entry where the solve's reading stays (empty: none)
        void override_res_standby_status(const std::vector<int> & status){
            _override_int_result(res_standby_status_, status);
        }
        /// the reactive range of each SVC at the last AC solve, MVar (NaN: none)
        Eigen::Ref<const RealVect> get_res_min_q_mvar() const {return res_min_q_mvar_;}
        Eigen::Ref<const RealVect> get_res_max_q_mvar() const {return res_max_q_mvar_;}

    protected:
        // ---- what VoltageSourceContainer asks of its leaf -------------------------
        static real_type _vm_scale(real_type target_vm, real_type current_vm) { return target_vm / current_vm; }
        static const char * _element_name() { return "svc"; }
        bool _treated_as_off(int /*svc_id*/) const { return false; }
        // a sloped SVC does NOT hold its regulated bus exactly at the setpoint
        // (Vm = v_set - s.Q): forcing it there would corrupt an already-solved V
        // (e.g. in check_solution). The flat init is good enough for the NR.
        bool _set_vm_skips(int svc_id) const { return has_slope(svc_id); }
        // an SVC may point at a bus outside the solved system: skipped, not an error
        static constexpr bool set_vm_throws_on_unresolved = false;

        // an SVC is NEVER PV: in VOLTAGE mode it is always a group controller,
        // local and non-sloped included (the bordered formulation)
        void _fillpv(std::vector<int> & /*bus_pv*/,
                     std::vector<bool> & /*has_bus_been_added*/,
                     const SolverBusIdVect & /*slack_bus_id_solver*/,
                     const SolverBusIdVect & /*id_grid_to_solver*/) const override final {}

        void _fillSbus(Eigen::Ref<CplxVect> Sbus, const SolverBusIdVect & id_grid_to_solver, bool ac) const override;
        // b0, a shunt at the SVC's bus (AC only)
        void _fillYbus(std::vector<Eigen::Triplet<cplx_type> > & res,
                       bool ac,
                       const SolverBusIdVect & id_grid_to_solver,
                       real_type sn_mva) const override;
        // P is always 0; Q is the setpoint in REACTIVE_POWER mode, the write-back
        // in VOLTAGE mode, nothing when OFF
        void _compute_res_pq(
            const Eigen::Ref<const RealVect> & Va,
            const Eigen::Ref<const RealVect> & Vm,
            const Eigen::Ref<const CplxVect> & V,
            const SolverBusIdVect & id_grid_to_solver,
            const Eigen::Ref<const RealVect> & bus_vn_kv,
            real_type sn_mva,
            bool ac) override;
        // the voltage-source flags, plus `one_el_changed_bus` (kept from before the
        // shared base: an SVC's status change raised it, a generator's did not), plus
        // Ybus for an SVC whose b0 it holds
        void _on_deactivate(int svc_id, DualAlgoControl & solver_control) override final;
        void _on_reactivate(int svc_id, DualAlgoControl & solver_control) override final;
        void _on_change_bus(int svc_id, GridModelBusId new_bus_id, DualAlgoControl & solver_control) override final;

        void _reset_extra_results() override;

    private:
        // which SVCs are asked to regulate a voltage: the ones in VOLTAGE mode
        std::vector<bool> _in_voltage_mode() const;
        // the standby status and the reactive range, before a solve fills them
        void _reset_svc_results();
        // the standby status after set_standby changed the flags, until the next solve
        void _keep_standby_status_in_step();

        IntVect regulation_mode_;             // RegulationMode, per SVC
        RealVect slope_pu_;                   // VOLTAGE mode (0 = no slope)
        RealVect b_min_;                      // stored, NEVER enforced
        RealVect b_max_;                      // stored, NEVER enforced
        // the standby automaton (see set_standby): never read by a powerflow
        std::vector<bool> standby_;           // all false unless set
        RealVect standby_low_vm_pu_;          // pu of the regulated bus, NaN where not standby
        RealVect standby_high_vm_pu_;         // pu of the regulated bus, NaN where not standby
        RealVect standby_low_target_vm_pu_;   // the set-points it switches on at, NaN where unknown
        RealVect standby_high_target_vm_pu_;
        RealVect b0_pu_;                      // the automaton's fixed susceptance, 0 where none
        RealVect res_q_b0_;                   // its reactive output at the last solve, MVar
        // results (not serialized, as res_p_ is not), see _compute_res_pq
        IntVect res_standby_status_;          // StandbyStatus, per SVC
        RealVect res_min_q_mvar_;
        RealVect res_max_q_mvar_;
        // frozen at a reactive limit by an outer loop (see set_can_be_pv): never read by a powerflow
        std::vector<bool> can_be_pv_;         // all false unless set
};

inline SvcInfo::SvcInfo(const SvcContainer & r_data_svc, int my_id) noexcept:
OneSidePQInfo(r_data_svc, my_id),
regulation_mode(SvcContainer::RegulationMode::OFF),
target_vm_pu(0.),
slope_pu(0.),
b_min(0.),
b_max(0.),
voltage_regulator_on(false),
voltage_regulator_state(VoltageRegulatorState::OFF),
regulated_type(TerminalKind::ITSELF),
regulated_id(-1),
regulated_bus_id(-1),
standby(false),
standby_low_vm_pu(std::numeric_limits<real_type>::quiet_NaN()),
standby_high_vm_pu(std::numeric_limits<real_type>::quiet_NaN()),
standby_low_target_vm_pu(std::numeric_limits<real_type>::quiet_NaN()),
standby_high_target_vm_pu(std::numeric_limits<real_type>::quiet_NaN()),
b0_pu(0.),
can_be_pv(false),
res_voltage_control_status(VoltageControlStatus::NOT_REGULATING),
res_standby_status(StandbyStatus::NO_STANDBY),
res_min_q_mvar(std::numeric_limits<real_type>::quiet_NaN()),
res_max_q_mvar(std::numeric_limits<real_type>::quiet_NaN())
{
    if((my_id >= 0) && (my_id < r_data_svc.nb()))
    {
        regulation_mode = r_data_svc.regulation_mode_(my_id);
        target_vm_pu = r_data_svc.target_vm_pu_.coeff(my_id);
        slope_pu = r_data_svc.slope_pu_.coeff(my_id);
        b_min = r_data_svc.b_min_.coeff(my_id);
        b_max = r_data_svc.b_max_.coeff(my_id);
        voltage_regulator_on = r_data_svc.is_regulator_asked(my_id);
        voltage_regulator_state = r_data_svc.get_voltage_regulator_state(my_id);
        regulated_type = r_data_svc.get_regulated_type(my_id);
        regulated_id = r_data_svc.get_regulated_id(my_id);
        regulated_bus_id = r_data_svc.get_regulated_bus_id(my_id);
        standby = r_data_svc.standby_[my_id];
        standby_low_vm_pu = r_data_svc.standby_low_vm_pu_.coeff(my_id);
        standby_high_vm_pu = r_data_svc.standby_high_vm_pu_.coeff(my_id);
        can_be_pv = r_data_svc.can_be_pv_[my_id];
        standby_low_target_vm_pu = r_data_svc.standby_low_target_vm_pu_.coeff(my_id);
        standby_high_target_vm_pu = r_data_svc.standby_high_target_vm_pu_.coeff(my_id);
        b0_pu = r_data_svc.b0_pu_.coeff(my_id);
        res_voltage_control_status = r_data_svc._res_voltage_control_status_of(my_id);
        if(my_id < r_data_svc.res_standby_status_.size())
            res_standby_status = static_cast<StandbyStatus>(r_data_svc.res_standby_status_(my_id));
        else
            res_standby_status = standby ? StandbyStatus::IDLE : StandbyStatus::NO_STANDBY;
        if(my_id < r_data_svc.res_min_q_mvar_.size()) res_min_q_mvar = r_data_svc.res_min_q_mvar_(my_id);
        if(my_id < r_data_svc.res_max_q_mvar_.size()) res_max_q_mvar = r_data_svc.res_max_q_mvar_(my_id);
    }
}

} // namespace ls2g

#endif  //SVCCONTAINER_H
