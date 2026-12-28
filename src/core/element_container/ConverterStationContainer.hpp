// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef CONVERTERSTATIONCONTAINER_H
#define CONVERTERSTATIONCONTAINER_H

#include <vector>

#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"

#include "Utils.hpp"
#include "VoltageSourceContainer.hpp"

namespace ls2g {

class ConverterStationContainer;

class LS2G_API ConverterStationInfo final : public OneSideContainer_PQ::OneSidePQInfo
{
    public:
        int converter_type;  // 0 = VSC, 1 = LCC (ConverterStationContainer::ConverterType)
        real_type loss_factor;  // fraction (0 - 1)

        bool voltage_regulator_on;  // was it asked to regulate
        VoltageRegulatorState voltage_regulator_state;
        TerminalKind regulated_type;  // what it regulates: an element (ITSELF: local control)
        int regulated_id;             // -1 for ITSELF
        int regulated_bus_id;         // the bus of what it regulates (-1: it has none)
        real_type target_vm_pu;
        real_type min_q_mvar;
        real_type max_q_mvar;
        real_type power_factor;  // LCC only
        // a VSC station an outer loop froze at a reactive limit (see
        // ConverterStationContainer::set_can_be_pv); false by default, never read by a powerflow
        bool can_be_pv;
        // where the last solve left its voltage control (a result, see ResultStatus.hpp)
        VoltageControlStatus res_voltage_control_status;

        inline ConverterStationInfo(const ConverterStationContainer & r_data_station, int my_id) noexcept;
};

/**
This class represents the list of HVDC converter stations (one container per HVDC line side).

It follows the IIDM model of powsybl: a station is either a VSC (voltage source
converter: behaves like a generator, either regulating voltage - PV - or with a
fixed reactive setpoint - PQ) or a LCC (line commutated converter: behaves like
a load, always consuming Q = |P| * tan(acos(power_factor))).

The active power of a station (`target_p_mw_` of the PQ base, generator sign
convention) is NOT an input: it is derived and written by the owning
`HvdcLineContainer` (from the line active power setpoint and the loss model).
Same for the LCC reactive consumption (stored in `target_q_mvar_`).

Reactive "personality" (input data): `regulation_` + `target_vm_pu_`
+ [`min_q_`, `max_q_`] when regulating (VSC only), `target_q_mvar_` otherwise.
The voltage side is VoltageSourceContainer's: a VSC station regulates its own bus
(ITSELF, its end of the line) or any other element, as a generator does
(LSGrid::set_hvdc_station_regulated_element). An LCC one regulates nothing
(LSGrid::check_grid refuses it).

A station with a (derived) active power of exactly 0 MW is considered
"pseudo off": it is not PV and does not contribute to Sbus when regulating
(this mirrors the behaviour of the legacy DC lines, whose embedded generators
were configured with `turnedoff_no_pv`).
**/
class LS2G_API ConverterStationContainer final : public VoltageSourceContainer<ConverterStationContainer>, public IteratorAdder<ConverterStationContainer, ConverterStationInfo>
{
    friend class ConverterStationInfo;
    friend class VoltageSourceContainer<ConverterStationContainer>;

    public:
        using DataInfo = ConverterStationInfo;

        // /!\ these integer values are serialized verbatim (binary files and
        // pickles, as type_): renumbering requires bumping
        // BINARY_FORMAT_VERSION (BinaryArchive.hpp). Guarded python side by
        // TestSerializedEnumValues in test_binary_serialization.py.
        enum ConverterType {
            VSC = 0,
            LCC = 1
        };

        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)

        using StateRes = std::tuple<
           OneSideContainer_PQ::StateRes,
           std::vector<int>,        // type_
           std::vector<real_type>,  // loss_factor_
           std::vector<bool>,       // asked to regulate the voltage
           std::vector<real_type>,  // target_vm_pu_
           std::vector<real_type>,  // min_q_
           std::vector<real_type>,  // max_q_
           std::vector<real_type>,  // power_factor_
           std::vector<bool>,       // can_be_pv_ (all false by default)
           std::vector<int>,        // what is regulated: its type (a TerminalKind)
           std::vector<int>         // ... and its id, see RegulatedElements
        >;
        enum StateResIdx {
            OSC_PQ_STATE = 0,
            TYPE,
            LOSS_FACTOR,
            VREG_ON,
            TARGET_VM_PU,
            MIN_Q,
            MAX_Q,
            POWER_FACTOR,
            CAN_BE_PV,
            REGULATED_TYPE,
            REGULATED_ID,
            NB_ELEM
        };
        static_assert(std::tuple_size<StateRes>::value == StateResIdx::NB_ELEM,
                      "ConverterStationContainer::StateRes and StateResIdx do not match");

        ConverterStationContainer() noexcept = default;
        ~ConverterStationContainer() noexcept override = default;

        void init(const std::vector<int> & type,
                  const Eigen::Ref<const RealVect> & loss_factor,
                  const std::vector<bool> & voltage_regulator_on,
                  const Eigen::Ref<const RealVect> & target_vm_pu,
                  const Eigen::Ref<const RealVect> & q_setpoint_mvar,
                  const Eigen::Ref<const RealVect> & min_q,
                  const Eigen::Ref<const RealVect> & max_q,
                  const Eigen::Ref<const RealVect> & power_factor,
                  const Eigen::Ref<const Eigen::VectorXi> & bus_id);

        // pickle
        ConverterStationContainer::StateRes get_state() const;
        void set_state(ConverterStationContainer::StateRes & my_state);

        // accessors (used by HvdcLineContainer, which owns the active power)
        bool is_lcc(int station_id) const {return type_(station_id) == ConverterType::LCC;}
        real_type get_loss_factor(int station_id) const {return loss_factor_(station_id);}
        real_type get_min_q(int station_id) const {return min_q_.coeff(station_id);}
        real_type get_max_q(int station_id) const {return max_q_.coeff(station_id);}
        real_type get_reactive_range(int station_id) const {return get_max_q(station_id) - get_min_q(station_id);}
        real_type get_target_p(int station_id) const {return target_p_mw_(station_id);}
        real_type get_power_factor(int station_id) const {return power_factor_(station_id);}

        /// voltage regulation on / off (a VSC only: an LCC is refused), see
        /// VoltageSourceContainer::_set_voltage_regulator_on
        void set_voltage_regulator_on(int station_id, bool on, DualAlgoControl & solver_control);
        /// reactive limits (MVAr), see VoltageSourceContainer::_set_q_limits_impl
        void set_q_limits(int station_id, real_type min_q, real_type max_q, DualAlgoControl & solver_control){
            _set_q_limits_impl(min_q_, max_q_, station_id, min_q, max_q, solver_control,
                               "ConverterStationContainer::set_q_limits");
        }
        /// reactive setpoint (MVAr, generator convention) of a VSC, injected when it does not
        /// regulate. Refused for an LCC, whose reactive power follows its active power.
        void change_q_setpoint(int station_id, real_type new_q, DualAlgoControl & solver_control);
        /**
         * The loss factor (fraction, in [0, 1)) and the power factor (LCC, in (0, 1]) of a
         * station. Only written here: the active power they act on is the owning
         * HvdcLineContainer's, which re-derives the station targets right after (see
         * HvdcLineContainer::set_loss_factors / set_power_factors).
         */
        void set_loss_factor(int station_id, real_type loss_factor);
        void set_power_factor(int station_id, real_type power_factor);
        /// the checks of the two setters above, alone: throw if the value is out of its range
        static void check_loss_factor(int station_id, real_type loss_factor);
        static void check_power_factor(int station_id, real_type power_factor);

        /**
         * The generators' `can_be_pv`, for the VSC stations: the ones a caller knows an
         * outer loop froze at a reactive limit (one bool per station, false by default).
         * Never enforced nor read by a powerflow: it only opens that station to the
         * PQ -> PV release check (GenPvReleaseCheck.hpp).
         */
        void set_can_be_pv(const std::vector<bool> & can_be_pv){
            check_size(can_be_pv, nb(), "ConverterStationContainer::set_can_be_pv");
            can_be_pv_ = can_be_pv;
        }
        bool get_can_be_pv(int station_id) const {return can_be_pv_[station_id];}
        const std::vector<bool> & get_can_be_pv() const {return can_be_pv_;}

        /**
         * Set the (derived) station active power, generator convention.
         * For LCC stations the reactive consumption is updated accordingly.
         * Only called by the owning HvdcLineContainer.
         */
        void set_station_p(int station_id, real_type p_mw, DualAlgoControl & solver_control);

        /**
         * Add the station injection to Sbus.
         * `skip_p` says, per station, that the active power is NOT handled here
         * (it is handled by the HVDC droop extension of the NR system, or by
         * the DC algorithm): only the reactive personality is stamped then.
         * This is why the station's own `_fillSbus` hook stays empty: the owning
         * HvdcLineContainer, which knows the droop regime, stamps its stations.
         */
        void fillSbus_station(Eigen::Ref<CplxVect> Sbus,
                              const SolverBusIdVect & id_grid_to_solver,
                              bool ac,
                              const std::vector<bool> & skip_p) const;

    protected:
        // ---- what VoltageSourceContainer asks of its leaf -------------------------
        static real_type _vm_scale(real_type target_vm, real_type current_vm) { return (1.0 / current_vm) * target_vm; }
        static const char * _element_name() { return "converter station"; }
        bool _treated_as_off(int /*station_id*/) const { return false; }
        bool _set_vm_skips(int /*station_id*/) const { return false; }
        static constexpr bool set_vm_throws_on_unresolved = true;

        void _on_change_p(int station_id, real_type new_p, DualAlgoControl & solver_control) override final;

    private:
        // input data
        IntVect type_;                           // ConverterType, per station
        RealVect loss_factor_;                   // fraction (0 - 1)
        RealVect min_q_;                         // when regulating
        RealVect max_q_;                         // when regulating
        RealVect power_factor_;                  // LCC only
        // frozen at a reactive limit by an outer loop (see set_can_be_pv): never read by a powerflow
        std::vector<bool> can_be_pv_;
};

inline ConverterStationInfo::ConverterStationInfo(const ConverterStationContainer & r_data_station, int my_id) noexcept:
OneSidePQInfo(r_data_station, my_id),
converter_type(ConverterStationContainer::ConverterType::VSC),
loss_factor(0.),
voltage_regulator_on(false),
voltage_regulator_state(VoltageRegulatorState::OFF),
regulated_type(TerminalKind::ITSELF),
regulated_id(-1),
regulated_bus_id(-1),
target_vm_pu(0.),
min_q_mvar(0.),
max_q_mvar(0.),
power_factor(1.),
can_be_pv(false),
res_voltage_control_status(VoltageControlStatus::NOT_REGULATING)
{
    if((my_id >= 0) && (my_id < r_data_station.nb()))
    {
        converter_type = r_data_station.type_(my_id);
        loss_factor = r_data_station.loss_factor_(my_id);
        voltage_regulator_on = r_data_station.is_regulator_asked(my_id);
        voltage_regulator_state = r_data_station.get_voltage_regulator_state(my_id);
        regulated_type = r_data_station.get_regulated_type(my_id);
        regulated_id = r_data_station.get_regulated_id(my_id);
        regulated_bus_id = r_data_station.get_regulated_bus_id(my_id);
        target_vm_pu = r_data_station.target_vm_pu_.coeff(my_id);
        min_q_mvar = r_data_station.min_q_.coeff(my_id);
        max_q_mvar = r_data_station.max_q_.coeff(my_id);
        power_factor = r_data_station.power_factor_.coeff(my_id);
        can_be_pv = r_data_station.can_be_pv_[my_id];
        res_voltage_control_status = r_data_station._res_voltage_control_status_of(my_id);
    }
}

} // namespace ls2g

#endif  //CONVERTERSTATIONCONTAINER_H
