// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef HVDCLINECONTAINER_H
#define HVDCLINECONTAINER_H

#include <map>
#include <vector>

#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"

#include "Utils.hpp"
#include "SubstationContainer.hpp"
#include "TwoSidesContainer.hpp"
#include "ConverterStationContainer.hpp"

namespace ls2g {

class HvdcLineContainer;
class LS2G_API HvdcLineInfo final : public TwoSidesContainer<ConverterStationContainer>::TwoSidesInfo
{
    public:
        // members (the legacy DCLine names are kept: target_p_1_mw is the
        // side-1 station active power, generator sign convention)
        real_type target_p_1_mw;
        real_type p_2_mw;
        real_type target_vm_1_pu;
        real_type target_vm_2_pu;
        real_type loss_pct;
        real_type loss_mw;

        // IIDM model
        int converters_mode;       // 0 = side 1 rectifier, 1 = side 2 rectifier
        real_type p_setpoint_mw;   // active power drawn at the rectifier (>= 0)
        real_type r_ohm;
        real_type nominal_v_kv;

        // angle-droop (AC emulation)
        bool droop_enabled;
        real_type droop_p0_mw;
        real_type droop_k_mw_per_rad;
        real_type pmax_1to2_mw;
        real_type pmax_2to1_mw;
        int status_droop;          // 0 linear, +1 saturated 1->2, -1 saturated 2->1
        // an outer loop froze this angle-droop line at its active power limit (droop off,
        // set-point at the limit): see LSGrid::set_hvdc_ac_emulation_frozen
        bool ac_emulation_frozen;
        // the regime the last solve published the line's flows in (a result, an
        // HvdcDroopStatus): status_droop's encoding for a line whose droop is in force (an
        // outer loop's where one set it), NO_DROOP for the others
        int res_status_droop;

        ConverterStationInfo station_side_1;
        ConverterStationInfo station_side_2;

        inline HvdcLineInfo(const HvdcLineContainer & r_data_hvdc, int my_id) noexcept;
};


/**
This class represents the list of HVDC lines (it replaces the legacy
pandapower-shaped "DC lines", which are now a special case of it).

The model follows powsybl IIDM / open-loadflow: the line owns the active power
(`p_setpoint_mw_` drawn at the rectifier, `converters_mode_` saying which side
rectifies), the two embedded converter stations (side_1_ / side_2_, see
`ConverterStationContainer`) own the reactive / voltage behaviour.

Loss model (mirrors open-loadflow `HvdcUtils.getConverterStationTargetP`,
extended with the pandapower fixed loss for the exact `loss_mw` round trip):

    line_in  = (1 - lf_rect) * (1 - loss_percent/100) * p_setpoint
    line_loss = r_ohm * line_in^2 / nominal_v^2        (0 when nominal_v == 0)
    received = (1 - lf_inv) * (line_in - line_loss) - loss_mw

where lf_rect / lf_inv are the rectifier / inverter station loss factors
(fractions). The legacy pandapower dcline maps onto this exactly with
station loss factors = 0, r_ohm = 0 (see `init_legacy`).

Angle-droop (IIDM `HvdcAngleDroopActivePowerControl`, OLF "AC emulation"):
when `droop_enabled_`, the AC active power follows
`raw = p0 + k * (theta1 - theta2)` instead of the fixed setpoint. The flows /
derivatives mirror pyloadflow `equations/ac_emulation.py`. `status_droop_` is
an INPUT (0 linear, +1 saturated 1->2, -1 saturated 2->1), constant across one
solve: saturation is decided by an outer loop (in Python) between solves.
For droop lines, this container does NOT stamp the AC active power in Sbus:
the NR system Hvdc extension owns it (all regimes). In DC, linear-mode lines
are handled by the DC algorithm (theta-dependent term) and saturated lines are
stamped here as fixed injections.
**/
class LS2G_API HvdcLineContainer final : public TwoSidesContainer<ConverterStationContainer>, public IteratorAdder<HvdcLineContainer, HvdcLineInfo>
{
    friend class HvdcLineInfo;

    public:
        using DataInfo = HvdcLineInfo;

        // /!\ these integer values are serialized verbatim (binary files and
        // pickles, as converters_mode_): renumbering requires bumping
        // BINARY_FORMAT_VERSION (BinaryArchive.hpp). Guarded python side by
        // TestSerializedEnumValues in test_binary_serialization.py.
        enum ConvertersMode {
            SIDE_1_RECTIFIER = 0,
            SIDE_2_RECTIFIER = 1
        };

        // Unlike a normal branch, the two converter stations of an HVDC line are NOT
        // synchronous partners: disconnecting one (its DC partner switched off) does
        // not electrically justify tripping the other, which OpenLoadFlow keeps
        // active as a local reactive/voltage-support device. So, unlike
        // TwoSidesContainer's generic default (mirror both sides), HVDC lines default
        // to independent sides.
        HvdcLineContainer() noexcept { synch_status_both_side_ = false; }
        ~HvdcLineContainer() noexcept override = default;

        // pickle
        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)
        using StateRes = std::tuple<
                TwoSidesContainer<ConverterStationContainer>::StateRes,
                std::vector<real_type>, // loss_percent_
                std::vector<real_type>, // loss_mw_
                std::vector<int>,       // converters_mode_
                std::vector<real_type>, // p_setpoint_mw_
                std::vector<real_type>, // r_ohm_
                std::vector<real_type>, // nominal_v_kv_
                std::vector<bool>,      // droop_enabled_
                std::vector<real_type>, // p0_mw_
                std::vector<real_type>, // k_mw_per_rad_
                std::vector<real_type>, // pmax_1to2_mw_
                std::vector<real_type>, // pmax_2to1_mw_
                std::vector<int>,       // status_droop_
                std::vector<bool>       // ac_emulation_frozen_ (appended; all false by default)
                >;
        enum StateResIdx {
            TSC_STATE = 0,
            LOSS_PERCENT,
            LOSS_MW,
            CONVERTERS_MODE,
            P_SETPOINT_MW,
            R_OHM,
            NOMINAL_V_KV,
            DROOP_ENABLED,
            P0_MW,
            K_MW_PER_RAD,
            PMAX_1TO2_MW,
            PMAX_2TO1_MW,
            STATUS_DROOP,
            AC_EMULATION_FROZEN,
            NB_ELEM
        };
        static_assert(std::tuple_size<StateRes>::value == StateResIdx::NB_ELEM,
                      "HvdcLineContainer::StateRes and StateResIdx do not match");
        HvdcLineContainer::StateRes get_state() const;
        void set_state(HvdcLineContainer::StateRes & my_state);

        // fast binary serialization (additive alternative to pickle, see BinaryArchive.hpp)
        void save_binary(const std::string & path, bool atomic = true) const;
        static HvdcLineContainer load_binary(const std::string & path);
        static const char * binary_type_tag() { return "HvdcLineContainer"; }  // written into / checked against the binary file header

        /**
         * Full IIDM-style initialization (used by the pypowsybl converter and
         * the direct API). Loss factors are fractions (0 - 1), the droop is
         * given in MW per degree (converted to MW per radian internally).
         */
        void init(const Eigen::Ref<const Eigen::VectorXi> & bus1_id,
                  const Eigen::Ref<const Eigen::VectorXi> & bus2_id,
                  const std::vector<int> & type1,
                  const std::vector<int> & type2,
                  const Eigen::Ref<const RealVect> & loss_factor1,
                  const Eigen::Ref<const RealVect> & loss_factor2,
                  const std::vector<bool> & vreg1_on,
                  const std::vector<bool> & vreg2_on,
                  const Eigen::Ref<const RealVect> & vm1_pu,
                  const Eigen::Ref<const RealVect> & vm2_pu,
                  const Eigen::Ref<const RealVect> & q1_setpoint_mvar,
                  const Eigen::Ref<const RealVect> & q2_setpoint_mvar,
                  const Eigen::Ref<const RealVect> & min_q1,
                  const Eigen::Ref<const RealVect> & max_q1,
                  const Eigen::Ref<const RealVect> & min_q2,
                  const Eigen::Ref<const RealVect> & max_q2,
                  const Eigen::Ref<const RealVect> & power_factor1,
                  const Eigen::Ref<const RealVect> & power_factor2,
                  const std::vector<int> & converters_mode,
                  const Eigen::Ref<const RealVect> & p_setpoint_mw,
                  const Eigen::Ref<const RealVect> & r_ohm,
                  const Eigen::Ref<const RealVect> & nominal_v_kv,
                  const Eigen::Ref<const RealVect> & loss_percent,
                  const Eigen::Ref<const RealVect> & loss_mw,
                  const std::vector<bool> & droop_enabled,
                  const Eigen::Ref<const RealVect> & droop_p0_mw,
                  const Eigen::Ref<const RealVect> & droop_mw_per_deg,
                  const Eigen::Ref<const RealVect> & pmax_1to2_mw,
                  const Eigen::Ref<const RealVect> & pmax_2to1_mw
                  );

        /**
         * Legacy pandapower-shaped initialization (signature of the old
         * DCLineContainer::init): two regulating VSC stations, `p_mw` is the
         * side-1 station active power in generator convention (the python
         * layer negates pandapower's `p_mw` before calling this).
         */
        void init_legacy(const Eigen::Ref<const Eigen::VectorXi> & branch_from_id,
                         const Eigen::Ref<const Eigen::VectorXi> & branch_to_id,
                         const Eigen::Ref<const RealVect> & p_mw,
                         const Eigen::Ref<const RealVect> & loss_percent,
                         const Eigen::Ref<const RealVect> & loss_mw,
                         const Eigen::Ref<const RealVect> & vm_or_pu,
                         const Eigen::Ref<const RealVect> & vm_ex_pu,
                         const Eigen::Ref<const RealVect> & min_q_or,
                         const Eigen::Ref<const RealVect> & max_q_or,
                         const Eigen::Ref<const RealVect> & min_q_ex,
                         const Eigen::Ref<const RealVect> & max_q_ex
                         );

    protected:
        // A half-open line has no angle droop (it needs both remote angles, see
        // disable_droop): it falls back to its fixed setpoint however it got there. One
        // station opened goes through LSGrid::deactivate_dcline_side1/2, but the whole line
        // opened and one station closed again reaches the same state (the global status is
        // on while one station is, see TwoSidesContainer::resolve_status), so the rule is
        // kept here, after every change of either end. The flags are those of
        // set_droop_enabled: Sbus takes the setpoint back, the Jacobian loses the droop.
        void _on_connectivity_changed(int el_id, DualAlgoControl & solver_control) override {
            if(!droop_enabled_[el_id] || !status_global_[el_id]) return;
            if(get_connected_side_1(el_id) && get_connected_side_2(el_id)) return;
            disable_droop(el_id);
            solver_control.tell_recompute_sbus();
            solver_control.tell_pv_changed();
        }

        // (an HVDC line adds no edge to the AC graph -- `_get_graph` keeps the base
        // no-op -- buses only connected through it are not in the same synchronous
        // component)

        // An HVDC line bridges two AC grids that are NOT synchronous (no edge is
        // added in `get_graph`), so the connectivity BFS of
        // `LSGrid::consider_only_main_component` is really splitting the grid into
        // *synchronous* components. When the two converters land in different
        // components, only one of them can be in the main (solved) synchronous
        // component. OpenLoadFlow keeps that in-main converter as a fixed boundary
        // injection (it still imports / exports its scheduled HVDC power); dropping
        // it would silently lose hundreds of MW. So, unlike a normal branch, we do
        // NOT deactivate the whole line when a single side is outside the main
        // component: we keep the in-main converter injecting and open only the
        // out-of-main one. A line with BOTH sides outside is still fully dropped.
        void _disconnect_if_not_in_main_component(std::vector<bool> & busbar_in_main_component, SubstationContainer & substation, DualAlgoControl & solver_control) override {
            const int nb_el = nb();
            for(int i = 0; i < nb_el; ++i){
                if(!status_global_[i]){
                    // see TwoSidesContainer::_disconnect_if_not_in_main_component: the
                    // line does the counting, once, through its own rule.
                    _open_sides(i, true, true, false, solver_control, substation);
                    continue;
                }
                // (-1 for a station that is open, whatever the bus it last had)
                const int b1 = get_bus_side_1_internal(i).cast_int();
                const int b2 = get_bus_side_2_internal(i).cast_int();
                const bool s1_outside = (b1 != _deactivated_bus_id) && !busbar_in_main_component[b1];
                const bool s2_outside = (b2 != _deactivated_bus_id) && !busbar_in_main_component[b2];
                const bool one_in_main = (b1 != _deactivated_bus_id && !s1_outside) || (b2 != _deactivated_bus_id && !s2_outside);
                if((s1_outside || s2_outside) && !one_in_main){
                    // no converter left in the main synchronous component: drop it all
                    _open_sides(i, true, true, true, solver_control, substation);
                } else if(s1_outside || s2_outside){
                    // exactly one converter in the main synchronous component: keep
                    // the HVDC line active and that converter injecting its scheduled
                    // power, open only the converter that is out of the main component.
                    // Angle-droop ("AC emulation") cannot run across the cut (the
                    // remote angle is gone) -> fall back to the fixed power setpoint.
                    droop_enabled_[i] = false;
                    _open_sides(i, s1_outside, s2_outside, false, solver_control, substation);
                    // status_global_[i] stays true: the line still injects in-main
                }
            }
        }

    public:
        /**
         * Change the active power of the line, legacy convention: `new_p` is
         * the side-1 station active power, generator convention (it is the
         * negated pandapower `p_mw`).
         */
        void change_p(int hvdc_id, real_type new_p, DualAlgoControl & solver_control);
        void change_v_side_1(int hvdc_id, real_type new_v_pu, DualAlgoControl & solver_control){
            side_1_.change_v(hvdc_id, new_v_pu, solver_control);
        }
        void change_v_side_2(int hvdc_id, real_type new_v_pu, DualAlgoControl & solver_control){
            side_2_.change_v(hvdc_id, new_v_pu, solver_control);
        }
        /// the reactive set-point the station of `side` holds, whatever its type: an LCC's
        /// follows its active power and power factor, and this writes what that gave (for a
        /// copy of another grid's state, see GridDelta::apply)
        void set_station_q_as_stored(int hvdc_id, int side, real_type new_q, DualAlgoControl & solver_control){
            station_of(side, "set_station_q_as_stored").change_q_nothrow(hvdc_id, new_q, solver_control);
        }
        /// the same for its active target, derived from the line's set-point
        void set_station_p_as_stored(int hvdc_id, int side, real_type new_p, DualAlgoControl & solver_control){
            station_of(side, "set_station_p_as_stored").change_p_nothrow(hvdc_id, new_p, solver_control);
        }
        /// the same, for a station that may be disconnected (it keeps its set-point)
        void change_v_side_nothrow(int hvdc_id, int side, real_type new_v_pu, DualAlgoControl & solver_control){
            station_of(side, "change_v_side_nothrow").change_v_nothrow(hvdc_id, new_v_pu, solver_control);
        }

        // ---- the IIDM parameters, as `init` takes them ------------------------------
        // Each one re-derives the station targets the way `init` does
        // (update_station_targets), which raises Sbus (and pv for a station going to or
        // from 0 MW) through the stations. The ones the angle-droop reads raise Sbus
        // on top: the droop data is pulled from the line at every solve.

        /**
         * The active power setpoint as IIDM gives it: `p_setpoint_mw` (>= 0) drawn at the
         * rectifier, `converters_mode` saying which side rectifies (ConvertersMode). Unlike
         * `change_p`, nothing is derived back through the losses, so the setpoint is kept
         * bit for bit, 0 MW included. Allowed on a disconnected line (it applies once the
         * line is reconnected). Clears the line's `ac_emulation_frozen` flag when it moves.
         */
        void set_active_power_setpoint(int hvdc_id, int converters_mode, real_type p_setpoint_mw,
                                       DualAlgoControl & solver_control);
        /// the dc line resistance (ohm, >= 0) and its nominal voltage (kV, >= 0; 0: no resistive loss)
        void set_dc_line_parameters(int hvdc_id, real_type r_ohm, real_type nominal_v_kv,
                                    DualAlgoControl & solver_control);
        /// the loss factors of the two stations (fractions in [0, 1))
        void set_loss_factors(int hvdc_id, real_type loss_factor_1, real_type loss_factor_2,
                              DualAlgoControl & solver_control);
        /// the power factors of the two stations (in (0, 1]), read for an LCC only
        void set_power_factors(int hvdc_id, real_type power_factor_1, real_type power_factor_2,
                               DualAlgoControl & solver_control);
        /**
         * Enable or disable the angle-droop (AC emulation) of a line. Enabling it asks what
         * `init` asks (two VSC stations, no legacy loss_percent / loss_mw) and, on a
         * connected line, both stations connected. The droop adds Jacobian entries, so the
         * Newton solvers rebuild their pattern (pv_changed; not a solver reset, so the
         * outer loops' resumed state is kept). The regime goes back to linear
         * (status_droop 0), and an `ac_emulation_frozen` flag is cleared on enabling.
         */
        void set_droop_enabled(int hvdc_id, bool enabled, DualAlgoControl & solver_control);
        /// the droop law `p = p0 + k * (theta1 - theta2)`: p0 in MW, k in MW per DEGREE (as `init`)
        void set_droop_parameters(int hvdc_id, real_type p0_mw, real_type k_mw_per_deg,
                                  DualAlgoControl & solver_control);
        /// the same with k in MW per radian, as it is stored (no conversion: the value is kept exactly)
        void set_droop_parameters_rad(int hvdc_id, real_type p0_mw, real_type k_mw_per_rad,
                                      DualAlgoControl & solver_control);
        /// the active power limits of the droop (MW, >= 0), one per direction. A line's
        /// `ac_emulation_frozen` flag is cleared when the limit of its direction moves.
        void set_droop_pmax(int hvdc_id, real_type pmax_1to2_mw, real_type pmax_2to1_mw,
                            DualAlgoControl & solver_control);

        /// voltage regulation on / off of the station of `side` (1 or 2)
        void set_station_voltage_regulator_on(int hvdc_id, int side, bool on, DualAlgoControl & solver_control){
            station_of(side, "set_station_voltage_regulator_on").set_voltage_regulator_on(hvdc_id, on, solver_control);
        }
        /// reactive limits (MVAr) of the station of `side`
        void set_station_q_limits(int hvdc_id, int side, real_type min_q, real_type max_q, DualAlgoControl & solver_control){
            station_of(side, "set_station_q_limits").set_q_limits(hvdc_id, min_q, max_q, solver_control);
        }
        /// reactive setpoint (MVAr, generator convention) of the VSC station of `side`
        void change_station_q(int hvdc_id, int side, real_type new_q, DualAlgoControl & solver_control){
            station_of(side, "change_station_q").change_q_setpoint(hvdc_id, new_q, solver_control);
        }

        // droop API
        /**
         * The droop regime the next compute_results publishes each line's flows in, by line
         * id: what an outer loop decided (HvdcRegimeControl) rather than the line's own
         * status_droop, which is not modified. A value other than -1, 0 or +1 keeps the
         * line's own; an empty vector (the default) keeps every line's.
         */
        void set_results_status_override(const std::vector<int> & status){
            results_status_override_ = status;
        }
        /// the regime each line's flows were published in by the last compute_results, an
        /// HvdcDroopStatus: an outer loop's (set_results_status_override) or status_droop for a
        /// line whose droop is in force, NO_DROOP for the others; the same before any solve
        Eigen::Ref<const IntVect> get_res_status_droop() const {return res_status_droop_;}

        // ---- the converter stations' voltage control, where the last solve left it ----
        /// a VoltageControlStatus per line, stored as an int (see VoltageSourceContainer)
        Eigen::Ref<const IntVect> get_res_voltage_control_status_side_1() const {return side_1_.get_res_voltage_control_status();}
        Eigen::Ref<const IntVect> get_res_voltage_control_status_side_2() const {return side_2_.get_res_voltage_control_status();}
        /// fill both sides' (see VoltageSourceContainer::compute_res_voltage_control_status);
        /// `solved_side_1` / `solved_side_2` are indexed by line id, as the stations are
        void compute_res_voltage_control_status(const std::vector<bool> & vm_pinned,
                                                const std::vector<bool> & solved_side_1,
                                                const std::vector<bool> & solved_side_2,
                                                const SolverBusIdVect & id_grid_to_solver,
                                                bool ac){
            side_1_.compute_res_voltage_control_status(vm_pinned, solved_side_1, id_grid_to_solver, ac);
            side_2_.compute_res_voltage_control_status(vm_pinned, solved_side_2, id_grid_to_solver, ac);
        }
        /// what the outer loops left each station in, over that reading: per side, one
        /// VoltageControlStatus per line, a negative entry where the reading stays (empty: none)
        void override_res_voltage_control_status(const std::vector<int> & status_side_1,
                                                 const std::vector<int> & status_side_2){
            side_1_.override_res_voltage_control_status(status_side_1);
            side_2_.override_res_voltage_control_status(status_side_2);
        }

        bool is_droop_active(int hvdc_id) const {
            return droop_enabled_[hvdc_id] && status_global_[hvdc_id];
        }
        // Angle-droop ("AC emulation") needs both remote angles: cannot run once either
        // converter is individually opened while the line stays connected_global (a
        // "half-open" HVDC, see deactivate_side_1/2 and
        // disconnect_if_not_in_main_component, which does the same for the
        // main-component case) -- fall back to the fixed power setpoint. Called by
        // _on_connectivity_changed whenever a line is left half-open (and by
        // LSGrid::deactivate_dcline_side1/2); without it, fill_hvdc_droop_solver_data
        // would try to resolve the now-disconnected (-1) side's bus and read out of
        // bounds.
        void disable_droop(int hvdc_id) { droop_enabled_[hvdc_id] = false; }
        bool has_droop_active() const {
            const int nb_hvdc = nb();
            for(int i = 0; i < nb_hvdc; ++i) if(is_droop_active(i)) return true;
            return false;
        }
        int get_status_droop(int hvdc_id) const {
            // hvdc_id indexes status_droop_ with an unchecked Eigen operator() (OOB read);
            // the matching setter set_status_droop already guards the same way.
            _check_in_range(hvdc_id, status_droop_, "get_status_droop");
            return status_droop_(hvdc_id);
        }
        Eigen::Ref<const IntVect> get_status_droop_vect() const {
            return status_droop_;
        }
        const std::vector<bool> & get_droop_enabled() const {return droop_enabled_;}
        real_type get_droop_p0_mw(int hvdc_id) const {return p0_mw_(hvdc_id);}
        real_type get_droop_k_mw_per_rad(int hvdc_id) const {return k_mw_per_rad_(hvdc_id);}
        real_type get_pmax_1to2_mw(int hvdc_id) const {return pmax_1to2_mw_(hvdc_id);}
        real_type get_pmax_2to1_mw(int hvdc_id) const {return pmax_2to1_mw_(hvdc_id);}
        real_type get_loss_factor_side_1(int hvdc_id) const {return side_1_.get_loss_factor(hvdc_id);}
        real_type get_loss_factor_side_2(int hvdc_id) const {return side_2_.get_loss_factor(hvdc_id);}
        real_type get_r_ohm(int hvdc_id) const {return r_ohm_(hvdc_id);}
        real_type get_nominal_v_kv(int hvdc_id) const {return nominal_v_kv_(hvdc_id);}
        /**
         * Set the droop regime (INPUT of the solver): 0 = linear,
         * +1 = saturated 1 -> 2, -1 = saturated 2 -> 1.
         * Only `tell_recompute_sbus` is signalled: the Jacobian sparsity
         * pattern is unchanged (the droop entries are declared whatever the
         * regime), so the symbolic factorization of the linear solver is reused.
         */
        void set_status_droop(int hvdc_id, int status, DualAlgoControl & solver_control);

        /**
         * Active power received by the non-controller side (MW), for
         * `p_ctrl_abs_mw` (>= 0) entering the controller side.
         * Mirror of pyloadflow `_ac_emul_abs_p_with_losses` (in SI units),
         * minus the pandapower fixed loss.
         */
        real_type recv_mw(int hvdc_id, real_type p_ctrl_abs_mw, bool side_1_is_controller) const;

        /**
         * The two active flows LEAVING the AC buses into the HVDC (MW), per
         * the droop equations (`raw_mw = p0 + k * (theta1 - theta2)`), regime
         * given by `status_droop_`. Mirror of pyloadflow `ac_emulation_flows`.
         */
        void droop_flows_mw(int hvdc_id, real_type raw_mw, real_type & p1_flow_mw, real_type & p2_flow_mw) const;
        /// the same, in the regime `status` (0 linear, +1 / -1 saturated) rather than the line's own
        void droop_flows_mw(int hvdc_id, real_type raw_mw, int status, real_type & p1_flow_mw, real_type & p2_flow_mw) const;

    protected:
        // solver stuff
        void _fillSbus(Eigen::Ref<CplxVect> Sbus, const SolverBusIdVect & id_grid_to_solver, bool ac) const override;

        void _fillpv(std::vector<int>& bus_pv,
                     std::vector<bool> & has_bus_been_added,
                     const SolverBusIdVect & slack_bus_id_solver,
                     const SolverBusIdVect & id_grid_to_solver) const override {
            side_1_.fillpv(bus_pv, has_bus_been_added, slack_bus_id_solver, id_grid_to_solver);
            side_2_.fillpv(bus_pv, has_bus_been_added, slack_bus_id_solver, id_grid_to_solver);
        }

        // the sides publish their own results (TwoSidesContainer); a droop line
        // then recomputes its theta-dependent active power from the solved angles
        void _compute_results(const Eigen::Ref<const RealVect> & Va,
                              const Eigen::Ref<const RealVect> & Vm,
                              const Eigen::Ref<const CplxVect> & V,
                              const SolverBusIdVect & id_grid_to_solver,
                              const Eigen::Ref<const RealVect> & bus_vn_kv,
                              real_type sn_mva,
                              bool ac) override;
        // the stations' results, then the regime: each line's own until a solve publishes one
        void _reset_results() override;

    public:

        // ---- voltage-regulating converter stations as VoltageControl controllers ----
        // A VSC station regulating its own bus pins it through the PV path, exactly like
        // a local generator, or joins the control group that regulates that bus instead;
        // one regulating another bus is always a controller of a group. Its sharing key is
        // a reactive range in MVAr, the same currency as a generator's, so a mixed
        // generator/station group shares reactive power correctly.
        // `side` is 1 or 2 (see VoltageControlSolverData::HVDC_SIDE_1 / _SIDE_2).
        bool station_is_voltage_controller(int hvdc_id, int side) const {
            return side == 1 ? side_1_.is_voltage_controller(hvdc_id)
                             : side_2_.is_voltage_controller(hvdc_id);
        }
        /// ... of its own bus (see VoltageSourceContainer::is_local_voltage_controller)
        bool station_is_local_voltage_controller(int hvdc_id, int side) const {
            return get_stations(side).is_local_voltage_controller(hvdc_id);
        }
        GlobalBusId get_station_bus(int hvdc_id, int side) const {
            return side == 1 ? get_bus_side_1(hvdc_id) : get_bus_side_2(hvdc_id);
        }
        real_type get_station_target_vm_pu(int hvdc_id, int side) const {
            return side == 1 ? side_1_.get_target_vm_pu(hvdc_id)
                             : side_2_.get_target_vm_pu(hvdc_id);
        }
        real_type get_station_q_range_mvar(int hvdc_id, int side) const {
            return side == 1 ? side_1_.get_max_q(hvdc_id) - side_1_.get_min_q(hvdc_id)
                             : side_2_.get_max_q(hvdc_id) - side_2_.get_min_q(hvdc_id);
        }
        /// the two ends of that range on their own: a station's reactive capability, in the
        /// same currency (MVAr) as a generator's (see BusQCheck.hpp, which sums the two)
        real_type get_station_min_q_mvar(int hvdc_id, int side) const {
            return side == 1 ? side_1_.get_min_q(hvdc_id) : side_2_.get_min_q(hvdc_id);
        }
        real_type get_station_max_q_mvar(int hvdc_id, int side) const {
            return side == 1 ? side_1_.get_max_q(hvdc_id) : side_2_.get_max_q(hvdc_id);
        }
        void set_station_voltage_control_q(int hvdc_id, int side, real_type q_mvar) {
            if(side == 1) side_1_.set_voltage_control_q(hvdc_id, q_mvar);
            else          side_2_.set_voltage_control_q(hvdc_id, q_mvar);
        }

        /// see GeneratorContainer::set_q
        void set_q(bool ac){
            side_1_.set_q(ac);
            side_2_.set_q(ac);
        }
        /// see GeneratorContainer::takes_q_residual_share
        bool station_takes_q_residual_share(int hvdc_id, int side,
                                            const std::vector<bool> & solved_by_algo) const {
            return (side == 1) ? side_1_.takes_q_residual_share(hvdc_id, solved_by_algo)
                               : side_2_.takes_q_residual_share(hvdc_id, solved_by_algo);
        }
        /**
        this functions makes sure that the voltage magnitude of every connected bus is properly used to initialize
        the ac powerflow
        **/
        // the stations pin magnitudes, so they answer for what they would pin -- same
        // forwarding as set_vm just below (see VoltageSourceContainer::for_each_vm_target)
        template<class OnTarget>
        void for_each_vm_target(OnTarget on_target) const{
            side_1_.for_each_vm_target(on_target);
            side_2_.for_each_vm_target(on_target);
        }

        void vm_targets_by_bus(const SolverBusIdVect & id_grid_to_solver,
                               std::map<int, real_type> & out) const{
            side_1_.vm_targets_by_bus(id_grid_to_solver, out);
            side_2_.vm_targets_by_bus(id_grid_to_solver, out);
        }

        void set_vm(Eigen::Ref<CplxVect> V, const SolverBusIdVect & id_grid_to_solver) const{
            side_1_.set_vm(V, id_grid_to_solver);
            side_2_.set_vm(V, id_grid_to_solver);
        }

        const ConverterStationContainer & get_stations_side_1() const {return side_1_;}
        /// see LSGrid::set_dcline_station_names, which checks the sizes
        void set_station_names(const std::vector<std::string> & names1, const std::vector<std::string> & names2){
            side_1_.set_names(names1);
            side_2_.set_names(names2);
        }
        const ConverterStationContainer & get_stations_side_2() const {return side_2_;}
        /// `side` is 1 or 2
        const ConverterStationContainer & get_stations(int side) const {return side == 1 ? side_1_ : side_2_;}
        /// the stations of `side`, for LSGrid to change what one regulates (throws on another side)
        ConverterStationContainer & stations_to_regulate(int side, const char * fun_name){return station_of(side, fun_name);}
        /// see VoltageSourceContainer::refresh_regulated_buses
        template<class BusOf>
        void refresh_regulated_buses(const BusOf & bus_of, DualAlgoControl & solver_control){
            side_1_.refresh_regulated_buses(bus_of, solver_control);
            side_2_.refresh_regulated_buses(bus_of, solver_control);
        }
        /**
         * The angle-droop ("AC emulation") lines a caller knows an outer loop froze at their
         * active power limit -- `bake_outer_loops` turns them into a fixed set-point at that
         * limit, droop off, as OpenLoadFlow's AcHvdcAcEmulationLimits loop saturated them.
         * Their droop parameters (p0, slope) are kept. Never read by a powerflow: it only opens
         * them to the physical check of their release (HvdcPCheck.hpp), the flow their droop
         * would ask for falling back below that limit. `change_p` moving a flagged line's
         * set-point clears its flag: it no longer sits at the limit it was frozen at.
         */
        void set_ac_emulation_frozen(const std::vector<bool> & frozen){
            check_size(frozen, nb(), "HvdcLineContainer::set_ac_emulation_frozen");
            ac_emulation_frozen_ = frozen;
        }
        bool get_ac_emulation_frozen(int hvdc_id) const {return ac_emulation_frozen_[hvdc_id];}
        const std::vector<bool> & get_ac_emulation_frozen() const {return ac_emulation_frozen_;}
        int get_converters_mode(int hvdc_id) const {return converters_mode_(hvdc_id);}

        /// see ConverterStationContainer::set_can_be_pv (LSGrid::set_hvdc_can_be_pv)
        void set_stations_can_be_pv(const std::vector<bool> & side_1, const std::vector<bool> & side_2){
            // both sizes first: a wrong side 2 must not leave side 1 already written
            check_size(side_1, nb(), "HvdcLineContainer::set_stations_can_be_pv (side 1)");
            check_size(side_2, nb(), "HvdcLineContainer::set_stations_can_be_pv (side 2)");
            side_1_.set_can_be_pv(side_1);
            side_2_.set_can_be_pv(side_2);
        }

    private:
        ConverterStationContainer & station_of(int side, const char * fun_name){
            if(side == 1) return side_1_;
            if(side == 2) return side_2_;
            std::ostringstream exc_;
            exc_ << "HvdcLineContainer::" << fun_name << ": side should be 1 or 2, found " << side << ".";
            throw std::runtime_error(exc_.str());
        }
        /**
         * Recompute the two station active powers (and the LCC reactive
         * consumptions) from `converters_mode_` / `p_setpoint_mw_`.
         */
        void update_station_targets(int hvdc_id, DualAlgoControl & solver_control);
        /**
         * Legacy parametrization: given the side-1 station active power `p1`
         * (generator convention), derive `converters_mode_` / `p_setpoint_mw_`
         * (matches the legacy DCLineContainer::get_to_mw in both branches)
         * then update the station targets.
         */
        void update_targets_from_p1(int hvdc_id, real_type p1_mw, DualAlgoControl & solver_control);

    private:
        // line data (legacy pandapower loss model: multiplicative + fixed)
        RealVect loss_percent_;
        RealVect loss_mw_;

        // IIDM model
        IntVect converters_mode_;   // ConvertersMode
        RealVect p_setpoint_mw_;    // active power drawn at the rectifier (>= 0)
        RealVect r_ohm_;            // DC line resistance
        RealVect nominal_v_kv_;     // DC nominal voltage (for the r loss term)

        // angle-droop (AC emulation)
        std::vector<bool> droop_enabled_;
        // frozen at its active power limit by an outer loop (see set_ac_emulation_frozen):
        // never read by a powerflow
        std::vector<bool> ac_emulation_frozen_;
        RealVect p0_mw_;
        RealVect k_mw_per_rad_;
        RealVect pmax_1to2_mw_;
        RealVect pmax_2to1_mw_;
        // see set_results_status_override (not part of the state: set before each compute_results)
        std::vector<int> results_status_override_;
        // result (not serialized, as res_p_ is not): see get_res_status_droop
        IntVect res_status_droop_;
        void _reset_status_droop_result();
        // what res_status_droop reads without an outer loop: status_droop, NO_DROOP for a line
        // whose droop is not in force
        int _input_status_droop_result(int hvdc_id) const;
        IntVect status_droop_;      // INPUT: 0 linear, +1 sat 1->2, -1 sat 2->1
};

inline HvdcLineInfo::HvdcLineInfo(const HvdcLineContainer & r_data_hvdc, int my_id) noexcept:
    TwoSidesContainer<ConverterStationContainer>::TwoSidesInfo(r_data_hvdc, my_id),
    target_p_1_mw(0.),
    p_2_mw(0.),
    target_vm_1_pu(0.),
    target_vm_2_pu(0.),
    loss_pct(0.),
    loss_mw(0.),
    converters_mode(HvdcLineContainer::ConvertersMode::SIDE_1_RECTIFIER),
    p_setpoint_mw(0.),
    r_ohm(0.),
    nominal_v_kv(0.),
    droop_enabled(false),
    droop_p0_mw(0.),
    droop_k_mw_per_rad(0.),
    pmax_1to2_mw(0.),
    pmax_2to1_mw(0.),
    status_droop(0),
    ac_emulation_frozen(false),
    res_status_droop(0),
    station_side_1(r_data_hvdc.side_1_, my_id),
    station_side_2(r_data_hvdc.side_2_, my_id)
{
    if (my_id < 0) return;
    if (my_id >= r_data_hvdc.nb()) return;
    loss_pct = r_data_hvdc.loss_percent_(my_id);
    loss_mw = r_data_hvdc.loss_mw_(my_id);

    target_p_1_mw = station_side_1.target_p_mw;
    p_2_mw = station_side_2.target_p_mw;

    target_vm_1_pu = station_side_1.target_vm_pu;
    target_vm_2_pu = station_side_2.target_vm_pu;

    converters_mode = r_data_hvdc.converters_mode_(my_id);
    p_setpoint_mw = r_data_hvdc.p_setpoint_mw_(my_id);
    r_ohm = r_data_hvdc.r_ohm_(my_id);
    nominal_v_kv = r_data_hvdc.nominal_v_kv_(my_id);

    droop_enabled = r_data_hvdc.droop_enabled_[my_id];
    droop_p0_mw = r_data_hvdc.p0_mw_(my_id);
    droop_k_mw_per_rad = r_data_hvdc.k_mw_per_rad_(my_id);
    pmax_1to2_mw = r_data_hvdc.pmax_1to2_mw_(my_id);
    pmax_2to1_mw = r_data_hvdc.pmax_2to1_mw_(my_id);
    status_droop = r_data_hvdc.status_droop_(my_id);
    ac_emulation_frozen = r_data_hvdc.ac_emulation_frozen_[my_id];
    res_status_droop = my_id < r_data_hvdc.res_status_droop_.size() ? r_data_hvdc.res_status_droop_(my_id)
                                                                     : r_data_hvdc._input_status_droop_result(my_id);
}

} // namespace ls2g

#endif  //HVDCLINECONTAINER_H
