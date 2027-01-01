// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LSGRID_H
#define LSGRID_H

#include <iostream>
#include <vector>
#include <array>
#include <set>
#include <map>
#include <string>
#include <tuple>
#include <stdio.h>
#include <cstdint> // for int32
#include <chrono>
#include <cmath>  // for PI
#include <limits>  // std::numeric_limits (NaN defaults)

#include "Utils.hpp"
#include "SolverSideCache.hpp"

// eigen is necessary to easily pass data from numpy to c++ without any copy.
// and to optimize the matrix operations
#include "Eigen/Core"
#include "Eigen/Dense"
#include "Eigen/SparseCore"
#include "Eigen/SparseLU"

// import data classes
#include "SubstationContainer.hpp"
#include "element_container/GenericContainer.hpp"
#include "element_container/LineContainer.hpp"
#include "element_container/ShuntContainer.hpp"
#include "element_container/TrafoContainer.hpp"
#include "element_container/LoadContainer.hpp"
#include "element_container/StorageContainer.hpp"
#include "element_container/GeneratorContainer.hpp"
#include "element_container/SlackRedistribution.hpp"
#include "element_container/SGenContainer.hpp"
#include "batch_algorithm/LimitViolation.hpp"
#include "element_container/SvcContainer.hpp"
#include "element_container/HvdcLineContainer.hpp"
#include "HvdcDroopData.hpp"
#include "VoltageControlData.hpp"

// import newton raphson solvers using different linear algebra solvers
#include "AlgorithmSelector.hpp"
#include "batch_algorithm/PowerFlowAdjoint.hpp"

namespace ls2g {

class BinaryArchive;  // see LSGrid::read_binary_state
struct GridDeltaAccess;  // see grid_delta/GridDelta.cpp

//TODO implement a BFS check to make sure the Ymatrix is "connected" [one single component]
class LS2G_API LSGrid final
{
    // GridDelta::apply writes a few fields LSGrid has no public setter for in the form it
    // needs (a shunt's fewest sections, a disconnected station's voltage set-point, the angle
    // droop in MW per radian, kept exactly)
    friend struct GridDeltaAccess;

    public:
        using IntVectRowMaj = Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor>;

        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)

        using StateRes = std::tuple<
                std::string, // version major
                std::string, // version medium
                std::string, // version minor
                std::vector<int>, // ls_to_orig
                real_type,  // init_vm_pu
                real_type, //sn_mva
                // NB the AC family's bus-connectivity photograph used to sit here.
                // Change detection no longer compares against one -- a bus entering
                // or leaving the solved system is reported by SubstationContainer's
                // element counts as it happens -- so the field is gone and
                // BINARY_FORMAT_VERSION is bumped accordingly.
                SubstationContainer::StateRes,
                // powerlines
                LineContainer::StateRes ,
                // shunts
                ShuntContainer::StateRes,
                // trafos
                TrafoContainer::StateRes,
                // gens
                GeneratorContainer::StateRes,
                // loads
                LoadContainer::StateRes,
                // static generators
                SGenContainer::StateRes,
                // storage units
                StorageContainer::StateRes,
                //hvdc lines (was the "dc lines" before lightsim2grid 0.12)
                HvdcLineContainer::StateRes,
                // static var compensators (appended; old pickles are version-gated)
                SvcContainer::StateRes,
                // algo *registry names* (not AlgorithmType): the enum collapses
                // every external/plugin solver onto AlgorithmType::Custom, which
                // loses the information needed to restore it (and made loading
                // such a grid fail unconditionally). The name round-trips, and is
                // also immune to a renumbering of the enum.
                std::string, // ac_algo name
                std::string, // dc_algo name
                // algo config (scaling/refactor/line-search params, appended;
                // old pickles are version-gated): int_params, real_params
                std::tuple<std::vector<int>, std::vector<double> >,  // ac_algo_config
                std::tuple<std::vector<int>, std::vector<double> >,  // dc_algo_config
                // relevant kwargs the grid was built with (eg by init_from_pypowsybl), as
                // a string->string map flattened into parallel key/value vectors (appended;
                // old pickles are version-gated). See get_init_kwargs()/set_init_kwargs().
                std::vector<std::string>,  // init_kwargs keys
                std::vector<std::string>,  // init_kwargs values
                // fused-bus representative lookup (appended; old pickles/binary
                // formats are version-gated). See get_bus_fusion_rep().
                std::vector<int>,  // bus_fusion_rep
                // the outer loops (appended): whether the list is OpenLoadFlow's default one,
                // else each loop's name and its parameters (BaseOuterLoop::get_params); then
                // the driver's parameters. See get_outer_loops(), set_outer_loop_driver_params().
                bool,  // outer_loops_default
                std::vector<std::string>,  // outer loop names
                std::vector<std::vector<int> >,  // outer loop int params
                std::vector<std::vector<double> >,  // outer loop real params
                std::vector<int>,  // driver: max_outer_iterations, robust mode
                std::vector<double>,  // driver: min / max realistic voltage, min nominal voltage checked
                // the grid-level settings copy() keeps (appended), without which a grid read
                // back solves differently: keep_vinit_at_group_controlled_buses,
                // hold_frozen_regulators, reactive_dispatch_olf (0 / 1), the angle reference
                // bus (-1: none), uniform_voltage_start, whether the angle reference is the
                // user's choice, fixed_phasor_slack, projection_discards_same_bus_branches,
                // projection_keeps_main_component (0 / 1), the displaced angle reference bus (-1:
                // none) and whether it was the user's choice
                std::vector<int>,
                // OpenLoadFlow's reactive data (empty: none): set_gen_reactive_range_max,
                // set_station_reactive_range_max (side 1, side 2), set_gen_raw_target_q
                std::vector<double>,
                std::vector<double>,
                std::vector<double>,
                std::vector<double>,
                // the capability curves, one entry per point (set_gen_capability_curves):
                // generator id, p (MW), min q, max q (MVar)
                std::vector<int>,
                std::vector<double>,
                std::vector<double>,
                std::vector<double>,
                // the grid-level real settings (appended in binary format 23, empty in a file of
                // format 22 and read as the defaults): setpoint_change_tol
                std::vector<double>,
                // the substations the main-component clean-up cut something off in (appended), see
                // set_projection_keeps_main_component
                std::vector<int>,
                // the terminals held off (appended), flattened: kind (TerminalKind), element id
                std::vector<int>,
                // the controls a projection suspended (appended), flattened the same way
                std::vector<int>
                >;

        // named indices into the StateRes tuple above (get_state()/set_state()
        // use these instead of raw std::get<N> literals so the two stay in
        // sync when fields are reordered or appended)
        static const std::size_t VERSION_MAJOR_ID = 0;
        static const std::size_t VERSION_MEDIUM_ID = 1;
        static const std::size_t VERSION_MINOR_ID = 2;
        static const std::size_t LS_TO_ORIG_ID = 3;
        static const std::size_t INIT_VM_PU_ID = 4;
        static const std::size_t SN_MVA_ID = 5;
        static const std::size_t SUBSTATION_ID = 6;
        static const std::size_t LINE_ID = 7;
        static const std::size_t SHUNT_ID = 8;
        static const std::size_t TRAFO_ID = 9;
        static const std::size_t GEN_ID = 10;
        static const std::size_t LOAD_ID = 11;
        static const std::size_t SGEN_ID = 12;
        static const std::size_t STORAGE_ID = 13;
        static const std::size_t HVDC_ID = 14;
        static const std::size_t SVC_ID = 15;
        static const std::size_t AC_ALGO_NAME_ID = 16;
        static const std::size_t DC_ALGO_NAME_ID = 17;
        static const std::size_t AC_ALGO_CONFIG_ID = 18;
        static const std::size_t DC_ALGO_CONFIG_ID = 19;
        static const std::size_t INIT_KWARGS_KEYS_ID = 20;
        static const std::size_t INIT_KWARGS_VALUES_ID = 21;
        static const std::size_t BUS_FUSION_REP_ID = 22;
        static const std::size_t OUTER_LOOPS_DEFAULT_ID = 23;
        static const std::size_t OUTER_LOOP_NAMES_ID = 24;
        static const std::size_t OUTER_LOOP_INT_PARAMS_ID = 25;
        static const std::size_t OUTER_LOOP_REAL_PARAMS_ID = 26;
        static const std::size_t OUTER_DRIVER_INT_PARAMS_ID = 27;
        static const std::size_t OUTER_DRIVER_REAL_PARAMS_ID = 28;
        static const std::size_t GRID_SETTINGS_ID = 29;
        static const std::size_t GEN_REACTIVE_RANGE_MAX_ID = 30;
        static const std::size_t STATION_REACTIVE_RANGE_MAX1_ID = 31;
        static const std::size_t STATION_REACTIVE_RANGE_MAX2_ID = 32;
        static const std::size_t GEN_RAW_TARGET_Q_ID = 33;
        static const std::size_t GEN_CURVE_GEN_ID_ID = 34;
        static const std::size_t GEN_CURVE_P_ID = 35;
        static const std::size_t GEN_CURVE_MIN_Q_ID = 36;
        static const std::size_t GEN_CURVE_MAX_Q_ID = 37;
        static const std::size_t GRID_REAL_SETTINGS_ID = 38;
        static const std::size_t CUT_OFF_SUBS_ID = 39;
        static const std::size_t HELD_OFF_ID = 40;
        static const std::size_t SUSPENDED_ID = 41;

        LSGrid():
          timer_last_ac_pf_(0.),
          timer_last_dc_pf_(0.),
          algo_controler_(),
          compute_results_(true),
          init_vm_pu_(1.04),
          keep_vinit_group_controlled_(false),
          uniform_voltage_start_(false),
          hold_frozen_regulators_(false),
          setpoint_change_tol_(BaseConstants::_tol_equal_float),
          sn_mva_(1.0),
          max_nb_bus_per_sub_(2){
            _algo.change_algorithm(AlgorithmType::NR_SparseLU);
            _dc_algo.change_algorithm(AlgorithmType::DC_SparseLU);
            _algo.set_lsgrid(this);
            _dc_algo.set_lsgrid(this);
            algo_controler_.ac_algo_controler().tell_all_changed();
            algo_controler_.dc_algo_controler().tell_all_changed();
        }
        LSGrid(const LSGrid & other);
        // LSGrid(LSGrid && other) noexcept = default;  // TODO
        LSGrid copy() const {
            LSGrid res(*this);
            return res;
        }
        ~LSGrid() noexcept = default;

        void set_ls_to_orig(const Eigen::Ref<const IntVect> & ls_to_orig);  // set both _ls_to_orig and _orig_to_ls
        void set_orig_to_ls(const Eigen::Ref<const IntVect> & orig_to_ls);  // set both _orig_to_ls and _ls_to_orig
        [[nodiscard]] const IntVect & get_ls_to_orig(void) const {return _ls_to_orig;}
        [[nodiscard]] const IntVect & get_orig_to_ls(void) const {return _orig_to_ls;}
        double timer_last_ac_pf() const {return timer_last_ac_pf_;}
        double timer_last_dc_pf() const {return timer_last_dc_pf_;}

        /**
         * @brief Return the total number of buses (both connected and disconnected)
         * 
         * For the number of connected buses see `nb_bus()`
         * 
         * @return Eigen::Index 
         */
        size_t total_bus() const {return substations_.nb_bus();}

        const SolverBusIdVect & id_me_to_ac_solver() const {return ac_cache_.id_me_to_solver;}
        const GlobalBusIdVect & id_ac_solver_to_me() const {return ac_cache_.id_solver_to_me;}
        /// the labelling, slack, pv / pq split and voltage-control plan of the last AC solve
        const SolverBusLayout & get_ac_layout() const {return ac_cache_;}
        const SolverBusIdVect & id_me_to_dc_solver() const {return dc_cache_.id_me_to_solver;}
        const GlobalBusIdVect & id_dc_solver_to_me() const {return dc_cache_.id_solver_to_me;}

        std::vector<int> id_me_to_ac_solver_numpy() const {
            return ac_cache_.id_me_to_solver.to_int_vector();
        }
        std::vector<int> id_ac_solver_to_me_numpy() const {
            return ac_cache_.id_solver_to_me.to_int_vector();
        }
        std::vector<int> id_me_to_dc_solver_numpy() const {
            return dc_cache_.id_me_to_solver.to_int_vector();
        }
        std::vector<int> id_dc_solver_to_me_numpy() const {
            return dc_cache_.id_solver_to_me.to_int_vector();
        }

        // retrieve the underlying data (raw class)
        [[nodiscard]] const GeneratorContainer & get_generators_as_data() const {return generators_;}
        // turned off generators are not pv
        void turnedoff_no_pv(){
            algo_controler_.ac_algo_controler().has_pv_changed(); 
            algo_controler_.dc_algo_controler().has_pv_changed();
            generators_.turnedoff_no_pv(algo_controler_);
        }
        // turned off generators are pv
        void turnedoff_pv(){
            algo_controler_.ac_algo_controler().has_pv_changed();
            algo_controler_.dc_algo_controler().has_pv_changed();
            generators_.turnedoff_pv(algo_controler_);
        }
        [[nodiscard]] bool get_turnedoff_gen_pv() const {return generators_.get_turnedoff_gen_pv();}
        void update_slack_weights(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & could_be_slack){
            generators_.update_slack_weights(could_be_slack, algo_controler_);
        }
        void update_slack_weights_by_id(const Eigen::Ref<const IntVect> & slack_ids){
            generators_.update_slack_weights_by_id(slack_ids, algo_controler_);
        }

        /**
         * The angle reference: the one bus whose voltage angle is fixed (slack_ids(0) for the
         * algorithms), a pure gauge -- flows depend on angle differences only -- that needs no
         * unit on it (docs/dev_notes/slack_handling_refactor.md, "angle_ref_bus").
         *
         * Kept while its bus is connected: nothing else moves it (a unit joining or leaving the
         * active power balancing, a weight, a set-point). When its bus leaves the grid (emptied
         * by a topological change, cut off by consider_only_main_component), or when none was
         * chosen yet, the next solve chooses it by the rule (choose_angle_ref_bus) and the
         * user's choice is forgotten.
         *
         * `set_angle_ref_bus` sets it to any bus of the grid, as the user's choice. Refused for a
         * bus of a substation that follows its switches, which may give its id to another bus:
         * `set_angle_ref_element` is for these.
         */
        void set_angle_ref_bus(int bus_id);
        /**
         * The angle reference on the bus of an element or a busbar section, as the user's choice:
         * it follows it, as a regulated bus does (see set_gen_regulated_element). While it has no
         * bus the rule's choice stands in (get_angle_ref_bus_by_user is then false), and the user's
         * is back with it.
         */
        void set_angle_ref_element(TerminalKind type, int el_id);
        /// what set_angle_ref_element was given, (NONE, -1) if the reference is a bus or the rule's
        [[nodiscard]] std::pair<TerminalKind, int> get_angle_ref_element() const {
            return std::make_pair(angle_ref_kind_, angle_ref_el_id_);
        }
        /// the bus holding the angle reference (grid id), -1 when none was chosen yet (the
        /// next solve applies the rule)
        [[nodiscard]] int get_angle_ref_bus() const {return angle_ref_bus_;}
        /// whether get_angle_ref_bus() is the user's choice (set_angle_ref_bus) or the rule's
        [[nodiscard]] bool get_angle_ref_bus_by_user() const {return angle_ref_by_user_;}
        /**
         * Apply the selection rule now, on the main component (the largest), and keep its
         * choice as the rule's: the most meshed bus (the most branch ends) among the connected
         * buses of the highest nominal voltage; on a tie, the largest total max_p of the
         * connected generators on it; then the lowest bus id. Returns the bus.
         */
        int choose_angle_ref_bus();
        /// the selection rule (choose_angle_ref_bus) among `candidates` (one entry per grid bus,
        /// the connected ones only count), -1 when none is: what a batch that picks its own
        /// reference applies to the buses its rows strand the least
        [[nodiscard]] int angle_ref_rule_among(const std::vector<bool> & candidates) const;
        /**
         * Take `bus_id` as the angle reference, as the rule's choice (not the user's: it is
         * re-chosen when its bus leaves the grid, and get_angle_ref_bus_by_user() is false). What a
         * batch does on its own copy of the grid when it picks a reference no row strands, and
         * what the loaders do with the reference bus of their source file.
         */
        void adopt_angle_ref_bus(int bus_id);

        /**
         * Every bus of the slack units a fixed phasor in NRSing_* (opt-in, off by default): the
         * model of several pandapower ext_grids, or infinite buses, where each extra fixed angle
         * removes a P equation and those buses' free P close the balance, with no
         * active_power_balancing. Off, NRSing_* fixes the angle of angle_ref_bus alone and the
         * reference takes the whole balance (the classical single slack); the other buses of
         * slack_ids are ordinary PV / PQ buses. Only NRSing_* reads it.
         */
        void set_fixed_phasor_slack(bool value){
            if(value == fixed_phasor_slack_) return;
            fixed_phasor_slack_ = value;
            algo_controler_.ac_algo_controler().tell_slack_participate_changed();
        }
        [[nodiscard]] bool get_fixed_phasor_slack() const {return fixed_phasor_slack_;}

        /**
         * The active power balancing of the last converged solve (MW, generator convention):
         * the total the units that joined it absorbed, losses and set-point imbalance alike
         * (alpha in docs/dev_notes/slack_handling_refactor.md). NaN before any solve.
         */
        [[nodiscard]] real_type get_active_power_balancing() const {return active_power_balancing_mw_;}
        /**
         * The part of the active power balancing no unit could take (MW, generator convention),
         * left on angle_ref_bus: power the grid model cannot account for. NaN before any solve.
         * Above max_active_power_mismatch_mw in magnitude (or the tolerance of the
         * DistributedSlack loop that took part in the solve, if larger), the solve reports
         * ErrorType::ActivePowerUnbalanced (it converged: its voltages are a valid solution).
         */
        [[nodiscard]] real_type get_active_power_mismatch() const {return active_power_mismatch_mw_;}
        /// what |active_power_mismatch| may reach before a solve is ActivePowerUnbalanced (MW,
        /// finite and >= 0, 0 by default)
        void set_max_active_power_mismatch_mw(real_type value){
            if(!std::isfinite(value) || value < 0.){
                std::ostringstream exc_;
                exc_ << "LSGrid::set_max_active_power_mismatch_mw: expected a finite number >= 0, got " << value << ".";
                throw std::runtime_error(exc_.str());
            }
            max_active_power_mismatch_mw_ = value;
        }
        [[nodiscard]] real_type get_max_active_power_mismatch_mw() const {return max_active_power_mismatch_mw_;}

        [[nodiscard]] const SGenContainer & get_static_generators_as_data() const {return sgens_;}
        [[nodiscard]] const LoadContainer & get_loads_as_data() const {return loads_;}
        [[nodiscard]] const LineContainer & get_powerlines_as_data() const {return powerlines_;}
        [[nodiscard]] const TrafoContainer & get_trafos_as_data() const {return trafos_;}
        [[nodiscard]] const HvdcLineContainer & get_dclines_as_data() const {return hvdc_lines_;}
        [[nodiscard]] Eigen::Ref<const RealVect> get_bus_vn_kv() const {return substations_.get_bus_vn_kv();}

        // per-bus min/max operating voltage (kV), optional: empty if never set
        void set_bus_voltage_limits(const Eigen::Ref<const RealVect> & bus_vmin_kv, const Eigen::Ref<const RealVect> & bus_vmax_kv){
            substations_.init_bus_voltage_limits(bus_vmin_kv, bus_vmax_kv);
        }
        [[nodiscard]] Eigen::Ref<const RealVect> get_bus_vmin_kv() const {return substations_.get_bus_vmin_kv();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_bus_vmax_kv() const {return substations_.get_bus_vmax_kv();}

        /**
         * Keep only the main synchronous component (see the python doc). With `prebalance`
         * (the Python keyword `prebalance_active_power`), the active power the islanding takes out (setpoints of
         * the stranded generators / static generators, minus the stranded loads /
         * storage units / shunts) is shared on the remaining units that can join OLF-style,
         * with their [min_p, max_p] bounds: see prebalance_active_power. The report
         * says what was lost and what was done with it, and which bus holds the angle
         * reference afterwards (angle_ref_bus, angle_ref_moved).
         */
        slack_redistribution::Report consider_only_main_component(bool prebalance = true);
        /**
         * Share `mismatch_mw` (> 0: the units must inject more) on every unit that can join
         * the slack with a positive weight -- generators, storage units, loads and static
         * generators, held or not -- as OpenLoadFlow's DistributedSlack outer loop does:
         * proportionally to their slack weight, each one clamped to its [min_p, max_p]
         * (set_gen_p_limits / set_storage_p_limits / set_sgen_limits, unbounded when unset; a
         * load has none) and never across 0 MW, a clamped unit leaving the pool and what it
         * could not take being shared again on the others
         * (slack_redistribution::prebalance_active_power). Writes the new setpoints and holds
         * the saturated units at their bound (slack_status AT_LOWER_BOUND / AT_UPPER_BOUND,
         * in generator convention), so the next solve only shares what is left (the change
         * in the losses) on the units that can still move. If EVERY unit sharing in the
         * Newton saturates, none is held (see the report).
         */
        slack_redistribution::Report prebalance_active_power(real_type mismatch_mw);
        /**
         * Not relevant for dc lines, which always have the default to 
         * synch both sides !
         */
        void set_ignore_status_global(bool ignore_status_global){
            powerlines_.set_ignore_status_global(ignore_status_global);
            trafos_.set_ignore_status_global(ignore_status_global);
        }
        [[nodiscard]] bool get_ignore_status_global() const{
            return powerlines_.get_ignore_status_global();
        }
        /**
         * Not relevant for dc lines, which always have the default to 
         * synch both sides !
         */
        void set_synch_status_both_side(bool synch_status_both_side){
            powerlines_.set_synch_status_both_side(synch_status_both_side);
            trafos_.set_synch_status_both_side(synch_status_both_side);
        }
        [[nodiscard]] bool get_synch_status_both_side() const{
            return powerlines_.get_synch_status_both_side();
        }

        // solver "control"
        void change_algorithm(const AlgorithmType & type){

            if(_algo.is_fdpf(type)) init_fdpf_coeffs();

            // the algorithm in place already: nothing is reset (its configuration, the outer
            // loops' carried state), as AlgorithmSelector::change_algorithm keeps it too
            if((_algo.is_dc(type) ? _dc_algo : _algo).is_current(type)) return;

            if(_algo.is_dc(type)){
                _dc_algo.change_algorithm(type);
                algo_controler_.dc_algo_controler().tell_all_changed();
            } else {
                _invalidate_adjoint();
                _algo.change_algorithm(type);
                algo_controler_.ac_algo_controler().tell_all_changed();
            }
        }
        // String-based overload: looks up the solver by registry name.
        // For known built-in names the enum-based routing applies;
        // for plugin names the solver always goes to the AC solver slot.
        void change_algorithm(const std::string& name) {
            // Peek at IS_AC to decide which slot to update.
            std::unique_ptr<BaseAlgo> tmp = AlgorithmRegistry::instance().make(name);
            // the algorithm in place already: nothing is reset (see the enum overload)
            if ((tmp->IS_AC ? _algo : _dc_algo).is_current(name)) {
                if (tmp->IS_AC && _algo.is_fdpf()) init_fdpf_coeffs();
                return;
            }
            if (tmp->IS_AC) {
                _invalidate_adjoint();
                _algo.change_algorithm(name);
                // Same courtesy as the enum overload above, and it used to be missing
                // here: a fast-decoupled solve reads Bp / Bpp, which only
                // init_fdpf_coeffs() fills, so selecting an FDPF solver BY NAME threw
                // "the FDPF coefficients are not cached" on the first powerflow while
                // selecting the very same solver by enum worked. Asked of the solver
                // itself (BaseAlgo::is_fdpf), so a plugin implementing the method is
                // served too -- the type-keyed test cannot see either case, both being
                // AlgorithmType::Custom.
                if (_algo.is_fdpf()) init_fdpf_coeffs();
                algo_controler_.ac_algo_controler().tell_all_changed();
            }
            else {
                _dc_algo.change_algorithm(name);
                algo_controler_.dc_algo_controler().tell_all_changed();
            }
        }
        std::vector<AlgorithmType> available_default_algorithms() {return _algo.available_default_algorithms(); }
        // Returns all solver names currently registered (built-in + plugins).
        std::vector<std::string> available_algorithm_names() const {
            return AlgorithmRegistry::instance().available_algorithm_names();
        }
        [[nodiscard]] AlgorithmType get_algo_type() const {return _algo.get_type(); }
        [[nodiscard]] AlgorithmType get_dc_algo_type() const {return _dc_algo.get_type(); }
        // the registry name: unlike get_algo_type, it also names the algorithms that have no
        // AlgorithmType value (they all read AlgorithmType::Custom there)
        [[nodiscard]] const std::string & get_algo_name() const {return _algo.get_name(); }
        [[nodiscard]] const AlgorithmSelector & get_algo() const {return _algo;}
        [[nodiscard]] const AlgorithmSelector & get_dc_algo() const {return _dc_algo;}

        /**
         * The OpenLoadFlow-style outer loops an NROuter_* algorithm runs around its
         * Newton-Raphson, in the order they are run (see
         * docs/dev_notes/outer_loops_fixed_sparsity.md). Until the list is edited it is
         * OpenLoadFlow's default list (make_default_outer_loops); the first edit starts
         * from it. Other algorithms ignore the list.
         *
         * The grid keeps the loops it is given (a later change of their parameters is
         * seen by the next solve); the algorithm runs clones of them. Copied with the grid,
         * and part of `get_state` / the binary format.
         */
        void clear_outer_loops() {
            outer_loops_.clear();
            outer_loops_default_ = false;
            _tell_outer_loops_changed();
        }
        void add_outer_loop(const std::shared_ptr<BaseOuterLoop> & loop);
        /// back to OpenLoadFlow's default list
        void reset_outer_loops() {
            outer_loops_.clear();
            outer_loops_default_ = true;
            _tell_outer_loops_changed();
        }
        [[nodiscard]] std::vector<std::shared_ptr<BaseOuterLoop> > get_outer_loops() const;

        /**
         * The parameters of the outer-loop driver an NROuter_* algorithm runs this grid's
         * loops with (OpenLoadFlow's maxOuterLoopIterations, voltageRemoteControlRobustMode,
         * minRealisticVoltage / maxRealisticVoltage, minNominalVoltageRealisticVoltageCheck),
         * handed over with the loops before each solve. OpenLoadFlow's own defaults until
         * set. Their `resume_outer_state` is the algorithm's, not the grid's: ignored here.
         * Copied with the grid, and part of `get_state` / the binary format.
         */
        void set_outer_loop_driver_params(const OuterLoopDriverParams & params) {
            check_driver_params(params);
            outer_driver_params_ = params;
            outer_driver_params_.resume_outer_state = false;
        }
        [[nodiscard]] const OuterLoopDriverParams & get_outer_loop_driver_params() const noexcept {
            return outer_driver_params_;
        }

        /**
         * Whether a solve of the AC algorithm, an NROuter_* one, starts its outer loops from
         * where the last converged solve left them rather than from the grid (see
         * OuterLoopDriverParams::resume_outer_state). A shortcut for the last integer of its
         * AC AlgoConfig: the setting is the algorithm's, so it is copied and pickled with the
         * grid's algorithm configuration, and a change of AC algorithm starts from that
         * algorithm's own (off). Throws if the AC algorithm runs no outer loop; the getter
         * then returns false.
         *
         * It does not carry the active targets a DistributedSlack loop moved: every solve shares
         * the whole imbalance again from the units' own targets, which a time series' next step
         * changes anyway. Resuming from the grid's own last solve
         * (set_outer_resume_point(get_outer_resume_point())) carries them.
         */
        void set_resume_outer_state(bool resume);
        [[nodiscard]] bool get_resume_outer_state() const;

        /**
         * Where the outer loops of the last converged ac_pf ended -- their states, the positions
         * they settled on, the targets they moved, the voltages -- for a later solve to start
         * from (set_outer_resume_point). Immutable: it can be kept, shared and handed to another
         * grid. Null when the last ac_pf did not converge, or when the AC algorithm runs no
         * outer loop.
         */
        [[nodiscard]] std::shared_ptr<const OuterResumePoint> get_outer_resume_point() const;

        /**
         * Start the outer loops of the NEXT ac_pf from `point` (taken with get_outer_resume_point,
         * on this grid or on a copy of it) rather than from the grid, as a batch row seeded from
         * its "n" solve does. Used by that one ac_pf, whether it converges or throws (its input
         * checks included), then cleared; null clears it. Not copied with the grid. An AC
         * algorithm without outer loops selected in between drops it at that ac_pf; dc_pf
         * neither uses nor clears it.
         *
         * The loops must be the same list as the ones the point was taken with (the next ac_pf
         * throws otherwise). A unit starts from the target the point's loops moved it to unless
         * its input target is no longer the one it had there: a target changed on the grid
         * since is the caller's and wins. The voltages are read on this solve's buses, so a
         * topology change in between is fine.
         *
         * Throws if the AC algorithm runs no outer loop, or if the point was taken on a grid
         * with another number of generators or storage units.
         */
        void set_outer_resume_point(const std::shared_ptr<const OuterResumePoint> & point);
        [[nodiscard]] bool has_outer_resume_point() const noexcept { return outer_resume_point_ != nullptr; }

        /**
         * The solver buses that took the active imbalance in a solve of `algo` on `layout` (one
         * entry per solver bus, see SlackStatus): for an algorithm that distributes it, every
         * bus with a positive weight; for a single-slack Newton-Raphson, the slack buses it
         * left without an active power equation; else the reference alone. What the physical
         * checks read, of a grid's own solve and of a batch row alike.
         */
        [[nodiscard]] static std::vector<bool> slack_sharing_buses(const SolverBusLayout & layout,
                                                                   const AlgorithmSelector & algo,
                                                                   bool ac);
        /// the same, with `weights` (per solver bus, normalised) in place of the layout's: a
        /// batch row that solved with weights of its own
        [[nodiscard]] static std::vector<bool> slack_sharing_buses(const SolverBusLayout & layout,
                                                                   const AlgorithmSelector & algo,
                                                                   bool ac,
                                                                   const RealVect & weights);

        /// The active power balancing of one converged solve, and what of it no unit took (MW,
        /// generator convention): see get_active_power_balancing / get_active_power_mismatch.
        struct ActivePowerBalance {
            real_type balancing = 0.;
            real_type mismatch = 0.;
            /// |mismatch| above what is accepted: ErrorType::ActivePowerUnbalanced
            bool unbalanced = false;
        };
        /**
         * The rule every solve is judged by, a grid's own and a batch row's alike.
         * `active_mismatch` is what the elements of each solver bus produced on top of their
         * targets (MW), `sharing` the buses that took the balancing (slack_sharing_buses),
         * `unit_weight` the weight of the units that take a share on each bus (> 0 where one
         * does: the rest of a sharing bus' power is the mismatch). `end_state` is where the outer
         * loops left the solve (nullptr without them), `moved_by_loops_mw` what their
         * DistributedSlack loop moved the units' targets by: that part is the balancing's too,
         * and what the loop leaves on the reference is accepted up to its own tolerance when it
         * shared some of it. `max_mismatch_mw` is the threshold.
         */
        [[nodiscard]] static ActivePowerBalance active_power_balance(const RealVect & active_mismatch,
                                                                     const std::vector<bool> & sharing,
                                                                     const RealVect & unit_weight,
                                                                     const OuterEndState * end_state,
                                                                     real_type moved_by_loops_mw,
                                                                     real_type max_mismatch_mw);
        /// the one bus `sharing` flags (slack_sharing_buses), -1 when none or several do
        [[nodiscard]] static int unique_sharing_bus(const std::vector<bool> & sharing);

        /**
         * The limits the LAST converged powerflow (ac_pf when `ac`, dc_pf otherwise)
         * cannot physically meet -- the same checks the batch algorithms run with
         * `compute_physical_violations`, on this grid's own solve: a voltage
         * controller's reactive capability (AC only), a flagged PQ generator pinned at a
         * reactive limit whose regulated voltage would make an outer loop switch it back
         * to PV (AC only, see `set_gen_can_be_pv`), a flagged idle standby SVC whose
         * regulated voltage would make its automaton switch it on (AC only, see
         * `set_svc_standby`), an hvdc line's max power, and a
         * generator or storage unit pushed past its [min_p, max_p] by the distributed
         * slack. `tol_mva` is the absolute slack on every power comparison, `tol_vm_pu`
         * the one (pu) on the voltage comparisons of the PQ -> PV and the standby SVC
         * checks. Throws if no such
         * powerflow ran, if it did not converge, or (AC) if the algorithm does not
         * publish its per-bus mismatch.
         */
        [[nodiscard]] std::vector<LimitViolation> get_physical_violations(bool ac = true,
                                                                             real_type tol_mva = 1e-4,
                                                                             real_type tol_vm_pu = 1e-4) const;
        /**
         * OpenLoadFlow's distributed-slack rule on the solved state of this grid: a unit of
         * the distributed slack the last ac_pf pushed past an active limit (the LOW_P /
         * HIGH_P records of get_physical_violations, past `tol_mw`) is held at that limit --
         * its set-point moved there, its slack_status AT_LOWER_BOUND / AT_UPPER_BOUND (see
         * set_gen_slack_status), so that the bounded redistribution pre-pass still moves it
         * away from the limit -- and the grid is solved again (`max_iter`, `tol`,
         * from its current voltages), until no unit is pushed out (`max_rounds`).
         * OpenLoadFlow never gives a unit at its max_p a share of a positive mismatch; the
         * Newton solve's distributed slack has no bounds and shares its whole mismatch by
         * the weights. Nothing is capped when no unit would be left in the slack (OpenLoadFlow
         * then keeps them all). Modifies the grid; returns the records acted on (the value
         * the solve gave, the limit the unit now sits at). Throws if no AC powerflow
         * converged before, or if the grid does not converge once capped.
         */
        std::vector<LimitViolation> cap_slack_at_active_limits(int max_iter = 10,
                                                               real_type tol = 1e-8,
                                                               real_type tol_mw = 1e-6,
                                                               int max_rounds = 10);
        /**
         * The OPERATIONAL limits the last powerflow (ac_pf when `ac`, dc_pf otherwise)
         * violates -- the same checks the batch algorithms run with
         * `compute_limit_violations`, on this grid's own solve: every bus outside its
         * [vmin, vmax] (set_bus_voltage_limits; LOW_VOLTAGE / HIGH_VOLTAGE) and every
         * branch side above its thermal limit (set_line_current_limit_side1 /
         * ..., CURRENT). `threshold` in ]0, 1] tightens both (1: report beyond the
         * limit, as the batch's `violation_threshold`); `rel_tol` (>= 0) is the relative
         * margin a value must clear on top of it, as the batch's `violation_rel_tol` (0:
         * strictly beyond; the default ignores a value on its limit up to rounding). A powerflow that did not
         * converge yields the batch's own sentinel: one GRID entry saying why
         * (DIVERGENCE, UNREALISTIC_STATE, OUTER_LOOP_FAILED or SOLVER_FAILED, see
         * violation_type_of_error), followed for UNREALISTIC_STATE by one BUS entry per
         * bus outside the realistic band. An ActivePowerUnbalanced solve converged: its
         * solution is checked as any other.
         * Throws if no such powerflow ran.
         */
        [[nodiscard]] std::vector<LimitViolation> get_violations(real_type threshold = 1.,
                                                                 bool ac = true,
                                                                 real_type rel_tol = DEFAULT_VIOLATION_REL_TOL) const;

        // do i compute the results (in terms of P,Q,V or loads, generators and flows on lines
        void deactivate_result_computation(){compute_results_=false;}
        void reactivate_result_computation(){compute_results_=true;}

        // All methods to init this data model, all need to be pair unit when applicable
        void init_bus(unsigned int n_sub, unsigned int n_busbar_per_sub, const Eigen::Ref<const RealVect> & bus_vn_kv, int nb_line, int nb_trafo);
        // Both scalars below must be finite and strictly positive: they are physical
        // per-unit quantities, and a degenerate value does not fail loudly, it produces
        // a *confidently wrong* answer. `sn_mva_` is the base power of the entire
        // per-unit system (Sbus is divided by it, every MW/MVar result multiplied back
        // by it, and even the solver tolerance is scaled by it in ac_pf), and
        // `init_vm_pu_` is the flat-start voltage magnitude. See check_positive_finite.
        void set_init_vm_pu(real_type init_vm_pu) {
            check_positive_finite(init_vm_pu, "init_vm_pu");
            init_vm_pu_ = init_vm_pu;
        }
        [[nodiscard]] real_type get_init_vm_pu() const {return init_vm_pu_;}

        /**
         * How the starting voltage of an AC or DC powerflow is seeded at the buses a
         * voltage-control GROUP regulates (`VoltageControlPlan::group_controlled_buses`:
         * a bus regulated from elsewhere, by an SVC, or by several controllers at least
         * one of which is remote).
         *
         * false (the default): their magnitude is set to the group's set-point before
         * the solve, like any regulated bus.
         *
         * true: they keep the magnitude of the voltage the caller passed. Their |V| is
         * an unknown of the Newton-Raphson, brought to the set-point by the group's own
         * voltage row, so this only moves the starting point -- but it lets the step
         * damping (`ScalingPolicyType::MaxVoltageChange`) scale the move towards the
         * set-point together with the rest of the step. Setting a stiff bus to a target
         * its neighbours are far from can otherwise ask for a huge first step at the
         * controllers and slow the solve down considerably. Buses whose magnitude is
         * FIXED (the ordinary PV buses) are always set to their target: nothing else
         * would ever move them.
         *
         * Copied with the grid, so a batch algorithm built from this grid inherits it;
         * part of `get_state` / the binary format.
         */
        void set_keep_vinit_at_group_controlled_buses(bool keep) noexcept {keep_vinit_group_controlled_ = keep;}
        [[nodiscard]] bool get_keep_vinit_at_group_controlled_buses() const noexcept {return keep_vinit_group_controlled_;}

        /**
         * Start the Newton-Raphson from the caller's voltage at the buses whose
         * magnitude is held (the PV buses and the slack), as OpenLoadFlow's uniform
         * start does, instead of from their voltage targets.
         *
         * false (the default): the targets are written into the starting voltage,
         * and the first Newton step is taken from there.
         *
         * true: the targets are still written into the voltage handed to the
         * algorithm -- so an algorithm that does not know this option (the FDPF,
         * Gauss-Seidel, DC, an external plugin) solves exactly as before -- but the
         * magnitudes the caller passed are kept alongside
         * (`get_ac_uniform_start_vm`). A Newton-Raphson (any `NR*` algorithm, outer
         * loops included) then evaluates its first mismatch and Jacobian at the
         * caller's magnitudes and moves the held magnitudes to their targets within
         * that first step, through their column of the Jacobian: the step
         * OpenLoadFlow takes, whose equation `V = target` is linear and so met
         * exactly after one iteration. Later iterations are unchanged.
         *
         * Why: a held bus tied to another bus by a very low impedance branch starts
         * with a large flow on that branch when only the held end is moved to its
         * target, and the first step can throw the rest of the grid far enough that
         * the Newton never comes back. Started from the caller's magnitudes, the
         * first step moves both ends together.
         *
         * A bus whose magnitude is itself a Newton unknown (one a voltage-control
         * group regulates, or every regulated bus of an outer-loop algorithm, which
         * gives each a voltage row) simply starts from the caller's magnitude too,
         * and its voltage row brings it to the target.
         *
         * It changes the starting point only: targets and results are the same.
         * It makes no difference to a warm start (a converged voltage already holds
         * the targets), nor where the seeded voltage already converges. The buses
         * `set_keep_vinit_at_group_controlled_buses` holds keep the caller's
         * magnitude either way. That first step is a full one (no step scaling),
         * and the custom rows of the Newton (distributed slack, voltage-control
         * groups, HVDC) do not get the coupling term in it.
         *
         * Copied with the grid, so a batch algorithm built from it inherits it (its
         * "n" solve and the rows seeded from the caller's voltage, see
         * BaseBatchSolverSynch::_publish_uniform_start); part of `get_state` / the
         * binary format.
         *
         * The option is about the first solve only. A bus an outer loop gives its
         * voltage control back between two solves takes the same lifted step whatever
         * the option (OuterControls::lift_vm, NRSystem::set_vm_lift_at): the jump of a
         * released bus is the same problem, and OpenLoadFlow never resets it either.
         */
        void set_uniform_voltage_start(bool uniform) noexcept {uniform_voltage_start_ = uniform;}
        [[nodiscard]] bool get_uniform_voltage_start() const noexcept {return uniform_voltage_start_;}

        /**
         * The smallest change a set-point setter acts on (`change_p_load`, `change_v_gen`,
         * `change_ratio_trafo`, `set_gen_slack_weight`, ...): a new value closer than
         * this to the stored one is not written, and raises no AlgoControl flag. The default,
         * BaseConstants::_tol_equal_float, keeps a caller that sends every set-point at every
         * step (grid2op) from rebuilding the solver input on float noise; 0 makes every
         * change count, which an exact copy of another grid's set-points needs (GridDelta).
         * A change from or to NaN always counts.
         *
         * Only "has this value changed" reads it: the thresholds that decide the model ("is
         * this p zero", "is this weight zero") and the consistency checks keep
         * _tol_equal_float. Copied with the grid, part of `get_state` / the binary format.
         * Throws on a negative or non-finite value.
         */
        void set_setpoint_change_tol(real_type tol);
        [[nodiscard]] real_type get_setpoint_change_tol() const noexcept {return setpoint_change_tol_;}


        /**
         * Keep, in the voltage-control group it would join, every generator an outer
         * loop froze at a reactive limit and that would regulate a REMOTE bus if
         * released (`set_gen_can_be_pv`, voltage regulation off, regulated bus not its
         * own -- GeneratorContainer::is_frozen_remote_regulator), HELD at the reactive
         * output it was frozen at (its target_q). AC Newton-Raphson only.
         *
         * The system it poses is the one without it -- same voltages, same reactive
         * outputs -- but the machine has a reactive unknown and a row of its own in the
         * group's bordered block (VoltageControlSolverData::held): its sharing row, or
         * the group's voltage row when every controller of the group is held, reads
         * "Q = frozen output" instead of the sharing / voltage equation, so a caller that
         * reuses this Jacobian (a batch releasing that machine on some rows only) can
         * release it by value, without touching the sparsity pattern. Its frozen output
         * stays in Sbus, the bordered block only accounts for what moves away from it.
         *
         * A held machine the bordered formulation cannot express -- its own bus with no
         * Q equation, its regulated bus with no Vm unknown, a set-point other than the
         * group's, a group holding an SVC -- is left out (PQ as before), never an error.
         * Its regulated bus, though, becomes a group-controlled bus like the target of an
         * active remote regulator would. Off by default; copied with the grid, so a
         * batch algorithm built from this grid inherits it; part of `get_state` / the
         * binary format.
         */
        /**
         * Split the reactive power of a bus held by several units as OpenLoadFlow does
         * (AbstractLfBus.updateGeneratorsState, Q_EQUAL_PROPORTION), rather than in
         * proportion to their reactive ranges: by their reactive keys when every one has
         * one, else by their widest reactive range (`set_gen_reactive_range_max`) when every
         * one is plausible, else equally; a unit pushed past a limit stays there and the
         * excess is shared again among the others, and nothing is shared below
         * OpenLoadFlow's Q_DISPATCH_EPSILON. Results only (nothing a powerflow solves
         * changes), off by default; copied with the grid, part of `get_state` / the
         * binary format.
         */
        void set_reactive_dispatch_olf(bool val) { reactive_dispatch_olf_ = val; }
        [[nodiscard]] bool get_reactive_dispatch_olf() const noexcept { return reactive_dispatch_olf_; }
        /**
         * The widest reactive range of each generator (MVar, over its whole capability
         * curve, OpenLoadFlow's reactiveRangeCheckMode MAX), what set_reactive_dispatch_olf
         * shares by; NaN (or an empty vector) for its range at its target P. Copied with the
         * grid, part of `get_state` / the binary format.
         */
        void set_gen_reactive_range_max(const Eigen::Ref<const RealVect> & range_mvar) {
            if(range_mvar.size() != 0 && range_mvar.size() != static_cast<Eigen::Index>(generators_.nb())){
                throw std::runtime_error("LSGrid::set_gen_reactive_range_max: one value per generator, or none.");
            }
            gen_reactive_range_max_ = range_mvar;
        }
        [[nodiscard]] Eigen::Ref<const RealVect> get_gen_reactive_range_max() const {return gen_reactive_range_max_;}
        /**
         * The same for the converter stations of the hvdc lines, one value per line and side
         * (a VSC station shares its bus' reactive power as a generator does).
         */
        void set_station_reactive_range_max(const Eigen::Ref<const RealVect> & range1_mvar,
                                            const Eigen::Ref<const RealVect> & range2_mvar) {
            const Eigen::Index nb = static_cast<Eigen::Index>(hvdc_lines_.nb());
            if(range1_mvar.size() != range2_mvar.size() || (range1_mvar.size() != 0 && range1_mvar.size() != nb)){
                throw std::runtime_error("LSGrid::set_station_reactive_range_max: one value per hvdc line and side, or none.");
            }
            station_reactive_range_max1_ = range1_mvar;
            station_reactive_range_max2_ = range2_mvar;
        }
        [[nodiscard]] Eigen::Ref<const RealVect> get_station_reactive_range_max(int side) const {
            return side == 1 ? station_reactive_range_max1_ : station_reactive_range_max2_;
        }
        /**
         * The reactive capability curve of some generators: its points, one per entry of
         * the four vectors (the generator id, its active power in MW, its min and max
         * reactive power in MVar), any order. Read where a generator's limits must follow a
         * target P an outer loop moved (the ReactiveLimits loop, the results), as
         * OpenLoadFlow reads them: interpolated inside the curve, extrapolated past its
         * ends, crossed extrapolated limits being their mean. A generator without one keeps
         * its fixed limits. Empty vectors: none. Copied with the grid, part of
         * `get_state` / the binary format.
         */
        void set_gen_capability_curves(const Eigen::Ref<const Eigen::VectorXi> & gen_id,
                                       const Eigen::Ref<const RealVect> & p_mw,
                                       const Eigen::Ref<const RealVect> & min_q_mvar,
                                       const Eigen::Ref<const RealVect> & max_q_mvar);
        /// per generator, the points of its curve sorted by p (p, min q, max q), empty without one
        [[nodiscard]] const std::vector<std::vector<std::array<real_type, 3> > > & get_gen_capability_curves() const {
            return gen_curves_;
        }
        /// a generator's reactive limits at `p_mw` (MVar) from its curve; false without one
        bool gen_limits_at(int gen_id, real_type p_mw, real_type & min_q, real_type & max_q) const;
        /// their derivatives with respect to `p_mw` there (MVar per MW), on the same segment;
        /// false without a curve
        bool gen_limit_slopes_at(int gen_id, real_type p_mw, real_type & dmin_q, real_type & dmax_q) const;
        /**
         * OpenLoadFlow's forceTargetQInReactiveLimits on a moved target: each generator's target
         * Q (MVar) before it was clamped into its limits at its target P, NaN where none was
         * (an empty vector: none). A generator that does not regulate and whose target P an
         * outer loop moved (DistributedSlack) injects it clamped into its limits at the new P,
         * as LfGeneratorImpl.getTargetQ does. Copied with the grid, serialized.
         */
        void set_gen_raw_target_q(const Eigen::Ref<const RealVect> & q_mvar) {
            if(q_mvar.size() != 0 && q_mvar.size() != static_cast<Eigen::Index>(generators_.nb())){
                throw std::runtime_error("LSGrid::set_gen_raw_target_q: one value per generator, or none.");
            }
            gen_raw_target_q_ = q_mvar;
        }
        [[nodiscard]] Eigen::Ref<const RealVect> get_gen_raw_target_q() const {return gen_raw_target_q_;}
        /// a non-regulating generator's target Q (MVar) at the target P the outer loops gave it
        /// (set_gen_raw_target_q), its own target Q otherwise
        [[nodiscard]] real_type gen_target_q_at_outer_target(int gen_id, const std::vector<real_type> & outer_target_p) const;
        /// the same, for that one generator's target P (MW, NaN: none moved it)
        [[nodiscard]] real_type gen_target_q_at_outer_target(int gen_id, real_type outer_target_p) const;
        /// a generator's reactive limits at the target P the last solve's outer loops gave it
        /// (its curve), its fixed ones otherwise
        void gen_limits_at_outer_target(int gen_id, const std::vector<real_type> & outer_target_p,
                                        real_type & min_q, real_type & max_q) const;
        /// the same, for that one generator's target P (MW, NaN: none moved it)
        void gen_limits_at_outer_target(int gen_id, real_type outer_target_p,
                                        real_type & min_q, real_type & max_q) const;
        /// how those limits move with that target P (MVar per MW): 0 where they are the fixed
        /// ones (no curve, or no target P an outer loop or a batch row gave it)
        void gen_limit_slopes_at_outer_target(int gen_id, real_type outer_target_p,
                                              real_type & dmin_q, real_type & dmax_q) const;

        void set_hold_frozen_regulators(bool hold) {
            if(hold == hold_frozen_regulators_) return;
            hold_frozen_regulators_ = hold;
            // who is in a group is the pv/pq split (layer 1 -> 2) and the controller list
            algo_controler_.tell_pv_changed();
            algo_controler_.ac_algo_controler().tell_voltage_control_changed();
        }
        [[nodiscard]] bool get_hold_frozen_regulators() const noexcept {return hold_frozen_regulators_;}
        /**
         * Buses (grid ids) whose voltage is held by a control group whoever regulates them, a unit
         * of the bus alone included (VoltageControlPlan::build_groups). The solution is the same;
         * a batch asks it of its own grid, for the buses where a unit joins or leaves in some row.
         * Not copied with the grid, nor saved.
         */
        void set_group_held_buses(const std::set<int> & buses) {
            if(buses == group_held_buses_) return;
            group_held_buses_ = buses;
            algo_controler_.tell_pv_changed();
            algo_controler_.ac_algo_controler().tell_voltage_control_changed();
        }
        [[nodiscard]] const std::set<int> & get_group_held_buses() const noexcept {return group_held_buses_;}
        /**
         * The voltage control of this grid in the labelling of `layout`, the one of another grid
         * whose buses hold this one's: what a batch reads of a grid that played one of its rows.
         * The elements outside `alive` (one per bus, grid ids) are disconnected first.
         * `group_held`: see set_group_held_buses. Throws what a powerflow of this grid would refuse,
         * but for controllers with different set-points (the caller has its own).
         */
        void plan_voltage_control(const SolverBusLayout & layout, std::vector<bool> alive,
                                  const std::set<int> & group_held, VoltageControlPlan & plan);
        void set_sn_mva(real_type sn_mva) {
            check_positive_finite(sn_mva, "sn_mva");
            if(sn_mva == sn_mva_) return;
            sn_mva_ = sn_mva;
            // `sn_mva_` is the base power of the whole per-unit system: it is passed
            // to fillYbus / fillBdc AND divides fillSbus_me, so changing it
            // invalidates every cached matrix and injection vector of both families.
            // Grids are normally built with their final sn_mva and never touch it
            // again, so the blunt (and obviously correct) invalidation is free in
            // practice.
            prevent_cache_reuse();
        }
        [[nodiscard]] real_type get_sn_mva() const {return sn_mva_;}

        // Throws std::runtime_error unless `value` is finite and > 0. Written as
        // `!(value > 0.)` on purpose: `value <= 0.` is FALSE for NaN, so the naive
        // form lets a NaN straight through.
        static void check_positive_finite(real_type value, const char * name);

        /**
         * A whole element container has just been replaced (the init_* below).
         *
         * Nothing tracked that -- the +1 / -1 bookkeeping only sees the mutators --
         * so the per-bus element counts no longer describe the elements. Disarm
         * them: init_bus_status() rebuilds them from the elements before anything
         * reads them again. Same "recount whenever there is nothing to protect" rule
         * set_state / load_binary use.
         */
        void _elements_replaced_wholesale(){
            substations_.reset_bus_element_counts();
            regulated_index_ready_ = false;  // ... nor do its regulated elements, or their marks
            _has_just_been_init = true;
        }

        /**
         * Run check_grid() if an init_* (or init_bus) has been called since the last
         * successful one, so a grid built by hand is validated before anything is
         * computed on it: an out-of-range bus id, for one, is otherwise only
         * dereferenced by the powerflow (crash, empty result, or the element silently
         * ignored). Called by ac_pf, dc_pf, check_solution and the batch algorithms
         * (once, on their copy). Not at the end of each init_*: the grid is incomplete
         * between two of them, and check_grid() needs all of it. A grid that went
         * through a loader or set_state is already checked, so this costs nothing
         * there.
         */
        void check_grid_if_just_init(){
            if(_has_just_been_init) check_grid();
        }

        void init_powerlines(const Eigen::Ref<const RealVect> & branch_r,
                             const Eigen::Ref<const RealVect> & branch_x,
                             const Eigen::Ref<const CplxVect> & branch_h,
                             const Eigen::Ref<const Eigen::VectorXi> & branch_from_id,
                             const Eigen::Ref<const Eigen::VectorXi> & branch_to_id
                             ){
            powerlines_.init(branch_r, branch_x, branch_h, branch_from_id, branch_to_id);
            _elements_replaced_wholesale();
        }
        void init_powerlines_full(const Eigen::Ref<const RealVect> & branch_r,
                                  const Eigen::Ref<const RealVect> & branch_x,
                                  const Eigen::Ref<const CplxVect> & branch_h1,
                                  const Eigen::Ref<const CplxVect> & branch_h2,
                                  const Eigen::Ref<const Eigen::VectorXi> & branch_from_id,
                                  const Eigen::Ref<const Eigen::VectorXi> & branch_to_id
                             ){
            powerlines_.init(branch_r, branch_x, branch_h1,
                             branch_h2, branch_from_id, 
                             branch_to_id);
            _elements_replaced_wholesale();
        }

        void init_shunt(const Eigen::Ref<const RealVect> & shunt_p_mw,
                        const Eigen::Ref<const RealVect> & shunt_q_mvar,
                        const Eigen::Ref<const Eigen::VectorXi> & shunt_bus_id){
            shunts_.init(shunt_p_mw, shunt_q_mvar, shunt_bus_id);
            _elements_replaced_wholesale();
        }
        void init_trafo_pandapower(const Eigen::Ref<const RealVect> & trafo_r,
                                   const Eigen::Ref<const RealVect> & trafo_x,
                                   const Eigen::Ref<const CplxVect> & trafo_b,
                                   const Eigen::Ref<const RealVect> & trafo_tap_step_pct,
                                   const Eigen::Ref<const RealVect> & trafo_tap_pos,
                                   const Eigen::Ref<const RealVect> & trafo_shift_degree,
                                   const std::vector<bool> & trafo_tap_hv,  // is tap on high voltage (true) or low voltate
                                   const Eigen::Ref<const Eigen::VectorXi> & bus1_id,
                                   const Eigen::Ref<const Eigen::VectorXi> & bus2_id,
                                   bool ignore_tap_side_for_shift
                                   ){
            trafos_.init(trafo_r, trafo_x, trafo_b, trafo_tap_step_pct, trafo_tap_pos, trafo_shift_degree,
                         trafo_tap_hv, bus1_id, bus2_id, ignore_tap_side_for_shift);
            _elements_replaced_wholesale();
        }
        void init_trafo(const Eigen::Ref<const RealVect> & trafo_r,
                        const Eigen::Ref<const RealVect> & trafo_x,
                        const Eigen::Ref<const CplxVect> & trafo_b,
                        const Eigen::Ref<const RealVect> & trafo_ratio,
                        const Eigen::Ref<const RealVect> & trafo_shift_degree,
                        const std::vector<bool> & trafo_tap_hv,  // is tap on high voltage (true) or low voltate
                        const Eigen::Ref<const Eigen::VectorXi> & bus1_id,
                        const Eigen::Ref<const Eigen::VectorXi> & bus2_id,
                        bool ignore_tap_side_for_shift
                           ){
            trafos_.init(trafo_r, trafo_x, trafo_b, trafo_ratio, trafo_shift_degree,
                         trafo_tap_hv, bus1_id, bus2_id, ignore_tap_side_for_shift);
            _elements_replaced_wholesale();
        }

        /**
         * Update the physical parameters (pu) of all the powerlines, keeping the topology.
         * Same meaning as the arguments of init_powerlines_full.
         */
        void update_powerlines_parameters(const Eigen::Ref<const RealVect> & branch_r,
                                          const Eigen::Ref<const RealVect> & branch_x,
                                          const Eigen::Ref<const CplxVect> & branch_h1,
                                          const Eigen::Ref<const CplxVect> & branch_h2){
            powerlines_.update_physical_parameters(branch_r, branch_x, branch_h1, branch_h2, algo_controler_);
        }
        /**
         * Update the physical parameters (pu) of all the transformers, keeping the topology,
         * the ratio and the shift. Same meaning as the arguments of init_trafo
         * (the charging admittance trafo_b is split in two halves).
         */
        void update_trafos_parameters(const Eigen::Ref<const RealVect> & trafo_r,
                                      const Eigen::Ref<const RealVect> & trafo_x,
                                      const Eigen::Ref<const CplxVect> & trafo_b){
            const CplxVect half_b = 0.5 * trafo_b;
            trafos_.update_physical_parameters(trafo_r, trafo_x, half_b, half_b, algo_controler_);
        }
        /// the same, with a shunt admittance per side (side 1: the high voltage one)
        void update_trafos_parameters_full(const Eigen::Ref<const RealVect> & trafo_r,
                                           const Eigen::Ref<const RealVect> & trafo_x,
                                           const Eigen::Ref<const CplxVect> & trafo_h_1,
                                           const Eigen::Ref<const CplxVect> & trafo_h_2){
            trafos_.update_physical_parameters(trafo_r, trafo_x, trafo_h_1, trafo_h_2, algo_controler_);
        }

        void init_generators(const Eigen::Ref<const RealVect> & generators_p,
                             const Eigen::Ref<const RealVect> & generators_v,
                             const Eigen::Ref<const RealVect> & generators_min_q,
                             const Eigen::Ref<const RealVect> & generators_max_q,
                             const Eigen::Ref<const Eigen::VectorXi> & generators_bus_id){
            generators_.init(generators_p, generators_v, generators_min_q, generators_max_q, generators_bus_id);
            _elements_replaced_wholesale();
        }
        void init_generators_full(const Eigen::Ref<const RealVect> & generators_p,
                                  const Eigen::Ref<const RealVect> & generators_v,
                                  const Eigen::Ref<const RealVect> & generators_q,
                                  const std::vector<bool> & voltage_regulator_on,
                                  const Eigen::Ref<const RealVect> & generators_min_q,
                                  const Eigen::Ref<const RealVect> & generators_max_q,
                                  const Eigen::Ref<const Eigen::VectorXi> & generators_bus_id){
            generators_.init_full(generators_p, generators_v, generators_q, voltage_regulator_on,
                                  generators_min_q, generators_max_q, generators_bus_id);
            _elements_replaced_wholesale();
        }
        void init_loads(const Eigen::Ref<const RealVect> & loads_p,
                        const Eigen::Ref<const RealVect> & loads_q,
                        const Eigen::Ref<const Eigen::VectorXi> & loads_bus_id){
            loads_.init(loads_p, loads_q, loads_bus_id);
            _elements_replaced_wholesale();
        }
        void init_sgens(const Eigen::Ref<const RealVect> & sgen_p,
                        const Eigen::Ref<const RealVect> & sgen_q,
                        const Eigen::Ref<const RealVect> & sgen_pmin,
                        const Eigen::Ref<const RealVect> & sgen_pmax,
                        const Eigen::Ref<const RealVect> & sgen_qmin,
                        const Eigen::Ref<const RealVect> & sgen_qmax,
                        const Eigen::Ref<const Eigen::VectorXi> & sgen_bus_id){
            sgens_.init(sgen_p, sgen_q, sgen_pmin, sgen_pmax, sgen_qmin, sgen_qmax, sgen_bus_id);
            _elements_replaced_wholesale();
        }
        void init_svcs(const std::vector<int> & regulation_mode,
                       const Eigen::Ref<const RealVect> & target_vm_pu,
                       const Eigen::Ref<const RealVect> & q_setpoint_mvar,
                       const Eigen::Ref<const RealVect> & slope_pu,
                       const Eigen::Ref<const RealVect> & b_min,
                       const Eigen::Ref<const RealVect> & b_max,
                       const Eigen::Ref<const Eigen::VectorXi> & svc_bus_id){
            svcs_.init(regulation_mode, target_vm_pu, q_setpoint_mvar, slope_pu,
                       b_min, b_max, svc_bus_id);
            _elements_replaced_wholesale();
        }
        void init_storages(const Eigen::Ref<const RealVect> & storages_p,
                           const Eigen::Ref<const RealVect> & storages_q,
                           const Eigen::Ref<const Eigen::VectorXi> & storages_bus_id){
            storages_.init(storages_p, storages_q, storages_bus_id);
            _elements_replaced_wholesale();
        }
        void init_storages_full(const Eigen::Ref<const RealVect> & storages_p,
                                const Eigen::Ref<const RealVect> & storages_q,
                                const std::vector<bool> & voltage_regulator_on,
                                const Eigen::Ref<const RealVect> & storages_target_vm_pu,
                                const Eigen::Ref<const RealVect> & storages_min_q,
                                const Eigen::Ref<const RealVect> & storages_max_q,
                                const Eigen::Ref<const Eigen::VectorXi> & storages_bus_id){
            storages_.init_full(storages_p, storages_q, voltage_regulator_on, storages_target_vm_pu,
                                storages_min_q, storages_max_q, storages_bus_id);
            _elements_replaced_wholesale();
        }
        void init_dclines(const Eigen::Ref<const Eigen::VectorXi> & branch_from_id,
                          const Eigen::Ref<const Eigen::VectorXi> & branch_to_id,
                          const Eigen::Ref<const RealVect> & p_mw,
                          const Eigen::Ref<const RealVect> & loss_percent,
                          const Eigen::Ref<const RealVect> & loss_mw,
                          const Eigen::Ref<const RealVect> & vm1_pu,
                          const Eigen::Ref<const RealVect> & vm2_pu,
                          const Eigen::Ref<const RealVect> & min_q1,
                          const Eigen::Ref<const RealVect> & max_q1,
                          const Eigen::Ref<const RealVect> & min_q2,
                          const Eigen::Ref<const RealVect> & max_q2){
            hvdc_lines_.init_legacy(branch_from_id, branch_to_id, p_mw,
                                    loss_percent, loss_mw, vm1_pu, vm2_pu,
                                    min_q1, max_q1, min_q2, max_q2);
            _elements_replaced_wholesale();
        }
        /**
         * Full IIDM-style hvdc initialization (two converter stations - VSC or
         * LCC - per line, optional angle-droop). See HvdcLineContainer::init.
         */
        void init_hvdc_lines(const Eigen::Ref<const Eigen::VectorXi> & bus1_id,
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
                             const std::vector<bool> & droop_enabled,
                             const Eigen::Ref<const RealVect> & droop_p0_mw,
                             const Eigen::Ref<const RealVect> & droop_mw_per_deg,
                             const Eigen::Ref<const RealVect> & pmax_1to2_mw,
                             const Eigen::Ref<const RealVect> & pmax_2to1_mw){
            const RealVect no_legacy_loss = RealVect::Zero(bus1_id.size());
            hvdc_lines_.init(bus1_id, bus2_id, type1, type2,
                             loss_factor1, loss_factor2, vreg1_on, vreg2_on,
                             vm1_pu, vm2_pu, q1_setpoint_mvar, q2_setpoint_mvar,
                             min_q1, max_q1, min_q2, max_q2,
                             power_factor1, power_factor2,
                             converters_mode, p_setpoint_mw, r_ohm, nominal_v_kv,
                             no_legacy_loss, no_legacy_loss,
                             droop_enabled, droop_p0_mw, droop_mw_per_deg,
                             pmax_1to2_mw, pmax_2to1_mw);
            _elements_replaced_wholesale();
        }

        /**
         * Recount, from the elements themselves, how many of them hold each bus.
         *
         * The recovery path for the incremental counts: they are maintained +1 / -1
         * by every mutator (see GenericContainer::_apply_and_track_buses), and this
         * is what restores them if that ever drifts. Run wherever a cache is not
         * reused and after any wholesale change of element status -- set_state, a
         * binary load, consider_only_main_component -- so drift can never outlive an
         * invalidation. Same predicate the mutators use, so the two cannot disagree
         * about what "holds a bus" means.
         */
        /**
         * Establish the per-bus element counts if they have never been counted.
         *
         * The counts are what the elements say, cached; they are disarmed by anything
         * the incremental +1 / -1 cannot see -- a freshly built grid, `set_state` /
         * `load_binary`, an `init_*` that replaces a whole element container. An
         * all-zero count is indistinguishable from "never counted", so every path that
         * READS connectivity has to establish them first, not just the powerflow: a
         * grid that has been loaded but not yet solved must still answer from its
         * elements, or `get_bus_status()` reports every bus disconnected.
         *
         * Logically const: it computes what the elements already state. It changes what
         * the grid has counted, never what the grid is.
         */
        void _ensure_bus_counts() const {
            if(substations_.bus_counts_ready()) return;
            const_cast<LSGrid *>(this)->recompute_bus_element_counts();
        }

        void recompute_bus_element_counts(){
            substations_.reset_bus_element_counts();
            // arm the counting BEFORE adding: reset_bus_element_counts() disarms it
            // (all-zero is indistinguishable from "never counted"), and the adds
            // below go through the very same bus_gained_element that the gate makes
            // inert. Marking ready at the end instead would leave every count at 0.
            substations_.mark_bus_counts_ready();
            bool unused = false;
            const auto add_all = [&](const auto & c){
                const int nb_el = static_cast<int>(c.nb());
                for(int el = 0; el < nb_el; ++el) c.contribute_to_buses(el, substations_, +1, unused);
            };
            add_all(powerlines_); add_all(shunts_); add_all(trafos_); add_all(generators_);
            add_all(loads_); add_all(sgens_); add_all(storages_); add_all(hvdc_lines_);
            // `svcs_` is here, and was NOT in the reconnect list init_bus_status()
            // used to walk. That omission looks like an oversight: SvcContainer is a
            // OneSideContainer_PQ and inherited a perfectly good
            // reconnect_connected_buses, it was simply never called -- so a bus whose
            // ONLY element is an SVC did not count as connected, and was dropped from
            // the solved system. Excluding it here instead would mean making
            // SvcContainer the one container that does not track its own
            // contribution, which is exactly the kind of special case this design
            // exists to avoid. So the counts cover it, and connectivity IS the counts,
            // which closes the gap (see "an SVC holds its bus in the solved system"
            // in test_bus_element_count.cpp).
            add_all(svcs_);
            // the size of the solved system follows from the counts; from here on
            // every 0-crossing moves it by one, see bus_gained_element
            substations_.recount_connected_buses();
        }

        /**
         * Bring `substations_`' bus status up to date: a bus is connected iff at
         * least one element holds it.
         *
         * This used to disconnect every bus and then walk every element of eight
         * containers to put them back -- O(all elements), on every powerflow that
         * rebuilds or that saw an element change bus. Then it became one O(nb_bus)
         * read of the counts into a separate `bus_status_` vector. Now there is no
         * separate vector: a bus is connected iff its element count is non-zero, and
         * `nb_connected_bus_` is moved by one at the crossings, so in the steady
         * state this does nothing at all.
         *
         * What is left is the one case where there is nothing to be up to date with:
         * the counts have never been established (a freshly built grid, or one
         * restored by set_state / load_binary, which disarm them). Recount from the
         * elements, O(all elements) -- the same "recount whenever there is no cache
         * to protect" rule that keeps drift from outliving an invalidation.
         *
         * What the O(nb_bus) rewrite was worth is `nb_bus` times a constant,
         * independent of how many elements the grid has: callgrind measured ~13
         * instructions per bus per topology-changing powerflow, the same figure at
         * 1000, 5000, 12 000 and 60 000 buses. So it is the sparsely-filled grids
         * that gain -- 5000 substations at 12 busbars each is a 60 000-entry vector
         * rebuilt to solve a 5 000-bus system.
         *
         * It decides nothing about change flags. It used to compare the fresh status
         * against each family's photograph and raise `tell_dimension_changed` on a
         * difference; now the crossing that would have caused that difference raises
         * it as it happens, in GenericContainer::_apply_and_track_buses, which is
         * both earlier and exact.
         */
        void init_bus_status(){
            _ensure_bus_counts();
            assert(substations_.connected_bus_count_is_exact() &&
                   "LSGrid::init_bus_status: the connected-bus count has drifted from the "
                   "per-bus element counts");
        }
        void set_substation_names(const std::vector<std::string> & sub_names){
            substations_.init_sub_names(sub_names);
        }
        [[nodiscard]] const std::vector<std::string> & get_substation_names()const {
            return substations_.get_sub_names();
        }

        /**
         * The normalised per-solver-bus distributed-slack weights, in the labelling of
         * `id_me_to_solver`, evaluated as if the generators flagged in `gen_off` (sized by
         * the number of generators) and the storage units flagged in `storage_off` (empty:
         * none) were disconnected -- what a batch sweep needs for a row whose contingency
         * or topological action takes a participant out.
         *
         * Same participation rule as the grid's own weights (see SlackParticipation), so
         * the two can never drift apart. Returns an ALL-ZERO vector when no participant
         * is left -- there is no meaningful normalisation then, and it is the caller's
         * business to decide what to do about it.
         *
         * `gen_weights` / `storage_weights` (nullable): the raw weights that state gives
         * some units instead of their own (a ScenarioSweep row, see SlackWeightOverride).
         * `load_off` / `sgen_off` (empty: none): the loads and static generators taken out
         * as if disconnected, as `storage_off`. `placed` (nullable): raw weights added on
         * solver buses, for the units the caller places elsewhere (a batch row's topological
         * action; taken out of their own bus by the masks above).
         */
        [[nodiscard]] RealVect get_slack_weights_solver_without(size_t nb_bus_solver,
                                                                const SolverBusIdVect & id_me_to_solver,
                                                                const std::vector<bool> & gen_off,
                                                                const std::vector<bool> & storage_off = std::vector<bool>(),
                                                                const SlackWeightOverride * gen_weights = nullptr,
                                                                const SlackWeightOverride * storage_weights = nullptr,
                                                                const std::vector<bool> & load_off = std::vector<bool>(),
                                                                const std::vector<bool> & sgen_off = std::vector<bool>(),
                                                                const std::vector<std::pair<int, real_type> > * placed = nullptr) const;

        /**
         * The active and reactive output of every generator (MW, MVAr) at a state the
         * CALLER solved -- a batch row -- by the rules compute_results publishes them
         * with, and without writing anything into this grid (several rows, several
         * threads, one grid):
         *
         *   - P: the setpoint `target_p_mw` (one per generator) plus, for a participant of
         *     the distributed slack, its share of its bus' active mismatch, split by raw
         *     weight over every participant of that bus (storage units included);
         *   - Q (AC only, 0 in DC): the setpoint for a machine that does not regulate, the
         *     algorithm's own value for a controller it solved (`ctrl_q` / `ctrl_kind` /
         *     `ctrl_elem`, as get_controller_q / _kind / _elem return them), and otherwise
         *     a share of its bus' reactive residual, proportional to the reactive range of
         *     every machine sharing it.
         *
         * `gen_off` (empty, or one entry per generator): generators out in that state, as
         * if disconnected -- P = Q = 0, no share of anything. `no_slack_share` /
         * `storage_no_slack_share` (empty, or one entry per element): units left out of
         * the distributed slack only (the batch's slack pre-pass does that to one it
         * saturated). The mismatches are per solver bus, in MW / MVAr, the active one with
         * the slack the solve absorbed already taken out (see _fill_bus_mismatch_ac).
         *
         * `gen_placed` (generator, grid bus): generators that state puts on a bus of its
         * own -- moved, or reactivated -- as a batch row's topological action does. One
         * produces its setpoint, out of the distributed slack, and shares the reactive
         * residual of THAT bus; `gen_off` must not flag it.
         *
         * `outer_gen_target_p` (empty, or one entry per generator, NaN: not moved): the
         * targets the state's outer loops moved (an NROuter_* algorithm's end state,
         * get_outer_end_state), which a unit's reactive limits and a non-regulating unit's
         * target Q follow, as compute_results reads them.
         *
         * `gen_weights` / `storage_weights` (nullable): the raw slack weights that state
         * gives some units instead of their own (see get_slack_weights_solver_without):
         * a bus' share is split with them.
         *
         * `load_off` / `sgen_off` (nullable, one entry per element): the loads and static
         * generators that state takes out of the distributed slack (disconnected, or
         * saturated by the batch's pre-pass). Their weights are not in a bus' total: the
         * generators there take the whole of that bus' share.
         *
         * `no_q_share` (nullable, sorted): the units (GEN, STORAGE, HVDC_SIDE_1 / _2) that take no
         * share of a bus' reactive residual there: their voltage control is suspended, what they
         * regulate having no bus (such a generator produces its reactive setpoint), or they are
         * out (a storage unit, a station; `gen_off` says it of a generator).
         */
        /**
         * Each generator's share of the distributed slack (one per generator, summing to 1
         * over the participants together with the storage units', loads' and static
         * generators' shares): its weight over the total weight of every connected
         * participant. That is the fraction of the slack a solve absorbs that it carries --
         * P = target_p + share * absorbed. 0 for a generator that does not take part
         * (disconnected, unable to join, held, or no weight).
         * Read off the CURRENT weights: they follow the setpoints only through
         * update_slack_weights, not through change_p_gen.
         */
        [[nodiscard]] RealVect get_gen_slack_shares() const;

        void generator_results(bool ac,
                               const Eigen::Ref<const RealVect> & target_p_mw,
                               const std::vector<bool> & gen_off,
                               const std::vector<bool> & no_slack_share,
                               const std::vector<bool> & storage_no_slack_share,
                               const SolverBusIdVect & id_me_to_solver,
                               const Eigen::Ref<const RealVect> & active_mismatch_mw,
                               const Eigen::Ref<const RealVect> & reactive_mismatch_mvar,
                               const RealVect & ctrl_q,
                               const IntVect & ctrl_kind,
                               const IntVect & ctrl_elem,
                               RealVect & p_mw,
                               RealVect & q_mvar,
                               const std::vector<std::pair<int, int> > & gen_placed = std::vector<std::pair<int, int> >(),
                               const std::vector<real_type> & outer_gen_target_p = std::vector<real_type>(),
                               const SlackWeightOverride * gen_weights = nullptr,
                               const SlackWeightOverride * storage_weights = nullptr,
                               const std::vector<bool> * load_off = nullptr,
                               const std::vector<bool> * sgen_off = nullptr,
                               const std::vector<std::pair<TerminalKind, int> > * no_q_share = nullptr) const;

        //pickle
        LSGrid::StateRes get_state() const ;
        // `restore_algorithm == true` (the default) also re-selects the AC / DC
        // solver the grid was saved with, and re-applies its configuration. It
        // throws if that solver is not registered here (a plugin that has not
        // been loaded, or a built-in needing an optional backend this build
        // lacks). Pass false to load the grid *data* only and keep this object's
        // current (default) solvers -- see load_binary_without_algorithm().
        void set_state(LSGrid::StateRes & my_state, bool restore_algorithm = true) ;

        // Whole-grid consistency check. Verifies that every index the grid carries
        // (element bus ids, substation ids, position in the topology vector,
        // generator slack and remote-regulated bus references) is in range for this
        // grid. Throws std::out_of_range on an out-of-range index and
        // std::runtime_error on a structural error.
        //
        // Called automatically at the end of set_state() (so loading a pickle or a
        // binary file cannot leave an out-of-range index that would later cause an
        // out-of-bounds read/write during a powerflow), and exposed to Python so the
        // grid loaders (pandapower / pypowsybl / matpower / powermodels) can call it
        // right after building a grid. Runs in O(number of elements), off the solver
        // hot path. Also run, once, at the first powerflow after an init_* (see
        // check_grid_if_just_init).
        void check_grid() const;

    private:
        // Re-select, by registry name, the algorithm a grid was saved with.
        // Throws a message naming the missing solver (and how to get it) when it
        // is not registered here -- typically a plugin that has not been loaded,
        // or a built-in needing an optional backend this build lacks.
        static void _restore_algorithm(AlgorithmSelector & algo_selector,
                                       const std::string & name,
                                       const char * ac_or_dc);
    public:

        // fast binary serialization (additive alternative to pickle, see
        // BinaryArchive.hpp -- readable by any lightsim2grid version sharing
        // the same BINARY_FORMAT_VERSION)
        void save_binary(const std::string & path, bool atomic = true) const;
        static LSGrid load_binary(const std::string & path);
        static const char * binary_type_tag() { return "LSGrid"; }  // written into / checked against the binary file header
        // binary-load hook (detected by load_binary_generic): rewrites the
        // version strings embedded in a StateRes read from a binary file to
        // this build's values, so the pickle-shared exact-version check in
        // set_state() does not reject a cross-version load that the binary
        // format number allows
        static void fixup_binary_state(LSGrid::StateRes & state);
        // reads a file of binary format 22 too: its state lacks the last field (the grid real
        // settings), which stays empty and set_state reads as the defaults
        static void read_binary_state(BinaryArchive & ar, LSGrid::StateRes & state);

        // algo config (scaling/refactor policy params) — also part of StateRes,
        // see LSGrid::get_state()/set_state()
        [[nodiscard]] AlgoConfig get_ac_algo_config() const { return _algo.get_config(); }
        void set_ac_algo_config(const AlgoConfig& cfg) { _invalidate_adjoint(); _algo.set_config(cfg); }
        [[nodiscard]] AlgoConfig get_dc_algo_config() const { return _dc_algo.get_config(); }
        void set_dc_algo_config(const AlgoConfig& cfg) { _dc_algo.set_config(cfg); }
        template<class T>
        void check_size(const T& my_state)
        {
            // currently un used
            unsigned int size_th = 6;
            if (my_state.size() != size_th)
            {
                // TODO more explicit error message
                throw std::runtime_error("Invalid state when loading LightSim::LSGrid");
            }
        }

        //powerflows
        // control the need to refactorize the topology
        // ---- cache reuse -------------------------------------------------------
        // A powerflow reuses what the previous one of the SAME family built --
        // the bus labelling, Ybus / Sbus, the pv-pq split, the slack weights --
        // and only re-stamps what the grid reports as modified since. This is on
        // by default and needs nothing from the caller: every powerflow that
        // converges marks its own family "in sync" on the way out (see
        // process_results / _mark_cache_valid). Every grid modification made
        // through LSGrid's own API sets the flags that undo that, per family.
        //
        // Turning a family off makes it rebuild everything, every solve. The
        // answer is identical either way, so this is a debugging switch (is a
        // wrong result a caching bug?) or a safety net for code that mutates the
        // containers behind LSGrid's back -- not something a normal user needs.
        void allow_ac_cache_reuse(bool allowed){ac_cache_.allow_reuse = allowed;}
        void allow_dc_cache_reuse(bool allowed){dc_cache_.allow_reuse = allowed;}
        void allow_cache_reuse(bool allowed){ac_cache_.allow_reuse = allowed; dc_cache_.allow_reuse = allowed;}
        [[nodiscard]] bool get_allow_ac_cache_reuse() const {return ac_cache_.allow_reuse;}
        [[nodiscard]] bool get_allow_dc_cache_reuse() const {return dc_cache_.allow_reuse;}
        // true only when BOTH families are allowed to reuse their cache
        [[nodiscard]] bool get_allow_cache_reuse() const {return ac_cache_.allow_reuse && dc_cache_.allow_reuse;}

        /**
         * Throw away everything a family cached and start its next powerflow from
         * scratch (matrices, bus labelling, factorization, and the connectivity
         * snapshot used to detect topology changes).
         *
         * Needed only when the grid was modified through a path that bypasses
         * LSGrid's own `change_*` / `deactivate_*` / `reactivate_*` methods --
         * those already set the narrower, per-family flags themselves -- or when
         * in doubt after a change of unclear scope. Always correct, just more
         * expensive than letting the narrower flags do their job.
         *
         * Formerly `tell_solver_need_reset()`, still available under that name.
         */
        void prevent_ac_cache_reuse(){_retire_cache(ac_cache_, algo_controler_.ac_algo_controler());}
        void prevent_dc_cache_reuse(){_retire_cache(dc_cache_, algo_controler_.dc_algo_controler());}
        void prevent_cache_reuse(){prevent_ac_cache_reuse(); prevent_dc_cache_reuse();}
        // backward-compatible name of `prevent_cache_reuse()`
        void tell_solver_need_reset(){prevent_cache_reuse();}

        /**
         * Tell the grid that everything it built for its solvers still describes the
         * grid, so the next powerflow of either family can re-stamp only what changed
         * from now on.
         *
         * THE USER-FACING, CHECKED ENTRY POINT. Same relationship to
         * `_mark_cache_valid` as `compute_pf_with_input_validation` has to
         * `compute_pf`: identical intent, but this one does not take the caller's
         * word for it. It applies to BOTH families, as it always has -- that is the
         * historical contract and code written before 1.0.0 relies on it.
         *
         * Marking both families is also exactly what used to make it dangerous: a
         * family that had never solved got marked "in sync" alongside one that had,
         * and its next powerflow took the "nothing to rebuild" path with an empty bus
         * labelling. So each family is now verified separately before the claim is
         * recorded -- structurally (is the data there, and the right shape?) and
         * against the grid's connectivity right now (does that labelling still
         * describe it?). A family that cannot back the claim is not marked: it is
         * retired, and rebuilds on its next powerflow. A wrong claim therefore costs
         * time, never memory safety, and it costs it only to the family that was
         * wrong.
         *
         * Since automatic reuse landed in 1.0.0 there is normally nothing for this to
         * do -- every powerflow marks its own family on the way out. Kept for
         * backward compatibility; new code should simply not call it.
         */
        void unset_changes(){
            const std::size_t nb_bus = substations_.nb_bus();
            _declare_up_to_date(ac_cache_, algo_controler_.ac_algo_controler(), nb_bus);
            _declare_up_to_date(dc_cache_, algo_controler_.dc_algo_controler(), nb_bus);
        }

        /**
         * Tell the grid that the per-bus element counts may no longer be what the
         * elements say, so the next powerflow rebuilds them from the elements.
         *
         * The counts are the one piece of grid state a powerflow does NOT re-derive:
         * they are carried forward +1 / -1 from every mutation, and since connectivity
         * IS the counts, a lost increment is a phantom (or missing) bus -- it enlarges
         * or shrinks the solved system and shifts every bus id after it, and nothing
         * downstream can tell, because an off-by-one count reads exactly like a real
         * one. Rebuilding them is O(all elements).
         *
         * Needed only by a caller who changed which buses an element holds WITHOUT
         * going through LSGrid's own `change_*` / `deactivate_*` / `reactivate_*`
         * methods -- those count for themselves -- or who caught an exception out of
         * one of them and cannot know how far it got. `prevent_cache_reuse()` is NOT
         * this: it says the solver-side data is stale, which it re-derives from the
         * elements anyway, and says nothing about the counts.
         *
         * Raised on BOTH families deliberately: the counts are one grid-wide object,
         * not per-family state, so whichever family solves next must be the one that
         * repairs them.
         */
        void tell_bus_counts_maybe_poisoned(){
            algo_controler_.ac_algo_controler().tell_cache_maybe_poisoned();
            algo_controler_.dc_algo_controler().tell_cache_maybe_poisoned();
        }

        void tell_recompute_ybus(){algo_controler_.ac_algo_controler().tell_recompute_ybus(); algo_controler_.dc_algo_controler().tell_recompute_ybus();}
        void tell_recompute_sbus(){algo_controler_.ac_algo_controler().tell_recompute_sbus(); algo_controler_.dc_algo_controler().tell_recompute_sbus();}
        void tell_ybus_change_sparsity_pattern(){algo_controler_.ac_algo_controler().tell_ybus_change_sparsity_pattern(); algo_controler_.dc_algo_controler().tell_ybus_change_sparsity_pattern();}
        [[nodiscard]] const AlgoControl & get_ac_algo_controler() const {return algo_controler_.ac_algo_controler();}
        /**
         * The AC family's voltage-control plan: the group layout, the slack buses that
         * are PQ and the controller list, all in the AC cache's own bus labelling.
         *
         * This is what the NR extensions read (Base for the PQ slack buses' unknowns,
         * VoltageControl for the bordered block), through the `lsgrid_ptr` they hold.
         * It is built by `_build_into_cache`, so it describes the grid only from the
         * end of `pre_process_solver` to the next grid modification -- exactly the
         * window a solve runs in. Outside that window, ask
         * `get_group_controlled_buses()` / `get_pq_slack_solver_buses()` /
         * `fill_voltage_control_solver_data()`, which build a fresh plan and are
         * correct at any time.
         */
        [[nodiscard]] const VoltageControlPlan & get_ac_voltage_control_plan() const {
            return ac_cache_.voltage_control;
        }
        /**
         * The starting magnitudes of the AC family's last build, in its own bus
         * labelling, as the caller passed them -- before the voltage targets were
         * written in. Empty unless `set_uniform_voltage_start` is on (and for
         * `check_solution`, which seeds nothing). Read by the Newton-Raphson through
         * its `lsgrid_ptr`, in the same window as `get_ac_voltage_control_plan`.
         */
        [[nodiscard]] const RealVect & get_ac_uniform_start_vm() const {
            return ac_cache_.uniform_start_vm;
        }
        /**
         * Publish the starting magnitudes the Newton-Raphson reads (see
         * `get_ac_uniform_start_vm`) for a caller solving a system of its own in the
         * labelling `build_solver_input` published -- the batches, which seed each row
         * themselves. Empty: nothing to start from (a row starting from a solved state).
         */
        void set_ac_uniform_start_vm(const RealVect & vm) {
            ac_cache_.uniform_start_vm = vm;
        }
        [[nodiscard]] const AlgoControl & get_dc_algo_controler() const {return algo_controler_.dc_algo_controler();}

        // dc powerflow
        CplxVect dc_pf(const Eigen::Ref<const CplxVect> & Vinit,
                       int max_iter,  // not used for DC
                       real_type tol  // not used for DC
                       );

        /**
         * @brief Retrieve the PTDF matrice, with bus labeled in the "gridmodel" format.
         * Deactivated buses are represented by a column of 0.
         * 
         * It has the size (nb_line + nb_trafo, total_bus)
         * 
         * @return RealMat 
        */
        RealMat get_ptdf();

        /**
         * @brief Retrieve the LODF matrice.
         * 
         * 
         * It has the size (nb_line + nb_trafo, nb_line + nb_trafo)
         * 
         * @return RealMat 
        */
        RealMat get_lodf();

        /**
         * @brief Retrieve the PTDF matrice, with bus labeled in the "solver" format.
         * 
         * Deactivated buses are represented by a column of 0.
         * 
         * It has the size (nb_line + nb_trafo, nb_bus)
         * NB nb_bus is the number of activated buses !
         * 
         * @return RealMat 
        */
        RealMat get_ptdf_solver();
        
        Eigen::SparseMatrix<real_type> get_Bf_solver();
        Eigen::SparseMatrix<real_type> get_Bf();

        // ac powerflow
        CplxVect ac_pf(const Eigen::Ref<const CplxVect> & Vinit,
                       int max_iter,
                       real_type tol);

        // check the kirchoff law
        CplxVect check_solution(const Eigen::Ref<const CplxVect> & V, bool check_q_limits);

        /**
         * @brief \deprecated no-op, kept for source compatibility.
         *
         * A bus is in the solved system iff at least one element holds it -- that is
         * now the only statement of bus connectivity there is (see
         * SubstationContainer::is_bus_connected), so there is no second switch left
         * for this to flip.
         *
         * It was already all but inert: whatever it set, the next powerflow rebuilt
         * the bus status from the elements and threw it away, so a bus with elements
         * on it came straight back and a bus without them was already out. That is
         * why removing the effect changes no answer -- the pandapower and powermodels
         * loaders call it for out-of-service buses whose elements they also
         * disconnect, which is what actually did the work.
         *
         * To take a bus out of the system, disconnect the ELEMENTS on it.
         */
        void deactivate_bus(GlobalBusId /*global_bus_id*/) { }
        void deactivate_bus_python(int global_bus_id) {
            deactivate_bus(GlobalBusId(global_bus_id));
        }

        /// \deprecated no-op, see deactivate_bus()
        void reactivate_bus(GlobalBusId /*global_bus_id*/) { }
        void reactivate_bus_python(int global_bus_id) {
            reactivate_bus(GlobalBusId(global_bus_id));
        }

        /**
         * @brief Return the total number of connected buses !
         * 
         * For the total number of buses, see `total_bus()`
         * 
         * @return int 
         */
        int nb_connected_bus() const {_ensure_bus_counts(); return substations_.nb_connected_bus();}
        size_t nb_powerline() const {return powerlines_.nb();}
        size_t nb_trafo() const {return trafos_.nb();}

        // read only data accessor
        [[nodiscard]] const SubstationContainer & get_substations() const {return substations_;}
        [[nodiscard]] const LineContainer & get_lines() const {return powerlines_;}
        [[nodiscard]] const HvdcLineContainer & get_dclines() const {return hvdc_lines_;}
        [[nodiscard]] const TrafoContainer & get_trafos() const {return trafos_;}
        [[nodiscard]] const GeneratorContainer & get_generators() const {return generators_;}
        [[nodiscard]] const LoadContainer & get_loads() const {return loads_;}
        [[nodiscard]] const StorageContainer & get_storages() const {return storages_;}
        [[nodiscard]] const SGenContainer & get_static_generators() const {return sgens_;}
        [[nodiscard]] const SvcContainer & get_svcs() const {return svcs_;}
        [[nodiscard]] const ShuntContainer & get_shunts() const {return shunts_;}
        /// which buses are in the solved system; built from the element counts, see
        /// SubstationContainer::get_bus_status (returns BY VALUE, no longer a reference)
        [[nodiscard]] std::vector<bool> get_bus_status() const {_ensure_bus_counts(); return substations_.get_bus_status();}
        
        void set_line_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, powerlines_.nb(), "set_line_names");
            powerlines_.set_names(names);
        }
        [[nodiscard]] const std::vector<std::string> & get_line_names() const {return powerlines_.get_names();}
        void set_dcline_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, hvdc_lines_.nb(), "set_dcline_names");
            hvdc_lines_.set_names(names);
        }
        /// the names of the converter stations, one per hvdc line and per side
        void set_dcline_station_names(const std::vector<std::string> & names1, const std::vector<std::string> & names2){
            GenericContainer::check_size(names1, hvdc_lines_.nb(), "set_dcline_station_names (side 1)");
            GenericContainer::check_size(names2, hvdc_lines_.nb(), "set_dcline_station_names (side 2)");
            hvdc_lines_.set_station_names(names1, names2);
        }
        void set_trafo_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, trafos_.nb(), "set_trafo_names");
            trafos_.set_names(names);
        }
        [[nodiscard]] const std::vector<std::string> & get_trafo_names() const {return trafos_.get_names();}
        // per-side current limit, in kA, optional: empty if never set
        /**
         * Active power limits (MW) of the generators, OPTIONAL and never enforced -- the
         * same shape as the thermal ratings below: a grid that was never given any simply
         * has none (`GenInfo::min_p_mw` / `max_p_mw` read NaN), and a NaN entry means "no
         * limit for that machine".
         *
         * What they are for: the distributed slack is solved INSIDE the Newton system
         * (`MultiSlack`), by fixed participation factors that know nothing about limits, so
         * a participating machine's converged active power -- its target plus its share of
         * the imbalance -- can land beyond what it can deliver. That is a physical
         * violation, and these are what a check compares against (see
         * `compute_physical_violations` on the batch algorithms).
         *
         * Pass two empty vectors to drop them.
         */
        void set_gen_p_limits(const Eigen::Ref<const RealVect> & p_min_mw,
                              const Eigen::Ref<const RealVect> & p_max_mw){
            generators_.set_p_limits(p_min_mw, p_max_mw);
        }
        /**
         * Flag the generators a caller knows an outer loop pinned at a reactive limit as
         * PQ (one bool per generator, false by default). lightsim2grid never pins a machine
         * itself, so it cannot tell such a machine from one that was PQ to begin with: the
         * caller says so (init_from_pypowsybl passes what bake_outer_loops froze). Nothing
         * enforces it in a powerflow; it opens that machine to the physical check of its
         * PQ -> PV release (see `get_physical_violations` and the batch algorithms'
         * `compute_physical_violations`) and, with `set_hold_frozen_regulators`, keeps a
         * remote regulator held in its voltage-control group.
         */
        void set_gen_can_be_pv(const std::vector<bool> & can_be_pv){
            generators_.set_can_be_pv(can_be_pv);
            // read by a powerflow only to decide who is held (set_hold_frozen_regulators)
            if(hold_frozen_regulators_){
                algo_controler_.tell_pv_changed();
                algo_controler_.ac_algo_controler().tell_voltage_control_changed();
            }
        }
        /**
         * Flag the SVCs a caller knows sit idle under their standby automaton (one bool per
         * SVC, false by default) -- left idle by an outer loop (`bake_outer_loops`) or loaded
         * as OpenLoadFlow's voltage monitors (`init_from_pypowsybl(olf_rules=...)`) -- with
         * that automaton's low / high voltage thresholds in pu of the nominal voltage of the
         * SVC's own bus (ignored where not flagged), and the set-points it switches on at
         * below / above them (NaN where unknown). It opens that SVC to the physical check
         * of its switch to voltage control (see `get_physical_violations` and
         * SvcStandbyCheck.hpp) and, an idle (off) one with both set-points, to OpenLoadFlow's
         * VoltageMonitoring outer loop (VoltageMonitoringLoop), which holds it in its
         * voltage-control group until it switches it on.
         */
        void set_svc_standby(const std::vector<bool> & standby,
                             const Eigen::Ref<const RealVect> & low_vm_pu,
                             const Eigen::Ref<const RealVect> & high_vm_pu,
                             const Eigen::Ref<const RealVect> & low_target_vm_pu,
                             const Eigen::Ref<const RealVect> & high_target_vm_pu){
            svcs_.set_standby(standby, low_vm_pu, high_vm_pu, low_target_vm_pu, high_target_vm_pu);
            // who the voltage-control plan holds for the VoltageMonitoring loop
            algo_controler_.tell_pv_changed();
            algo_controler_.ac_algo_controler().tell_voltage_control_changed();
        }
        void set_svc_standby(const std::vector<bool> & standby,
                             const Eigen::Ref<const RealVect> & low_vm_pu,
                             const Eigen::Ref<const RealVect> & high_vm_pu){
            const RealVect none = RealVect::Constant(low_vm_pu.size(), std::numeric_limits<real_type>::quiet_NaN());
            set_svc_standby(standby, low_vm_pu, high_vm_pu, none, none);
        }
        /**
         * The standby automaton's fixed susceptance `b0` of each SVC, pu (sn_mva base, at the
         * nominal voltage of the SVC's own bus; 0 for none). OpenLoadFlow holds it apart from
         * the SVC's own range, in standby or not: a shunt at the SVC's bus, whose reactive
         * output is part of the SVC's.
         */
        void set_svc_b0(const Eigen::Ref<const RealVect> & b0_pu){
            svcs_.set_b0(b0_pu);
            tell_recompute_ybus();
            tell_ybus_change_sparsity_pattern();
        }
        /**
         * The generators' `set_gen_can_be_pv`, for the SVCs: flag the SVCs a caller knows
         * an outer loop froze at a reactive limit (one bool per SVC, false by default) --
         * a voltage-mode SVC turned fixed-Q at the edge of its susceptance range, which
         * the loop would switch back to voltage control. Never enforced nor read by a
         * powerflow: it only opens that SVC to the PQ -> PV release check (see
         * `get_physical_violations` and GenPvReleaseCheck.hpp).
         */
        void set_svc_can_be_pv(const std::vector<bool> & can_be_pv){
            svcs_.set_can_be_pv(can_be_pv);
        }
        /**
         * The same, for the VSC converter stations of the hvdc lines (one bool per line and
         * side): the stations an outer loop froze at a reactive limit, opened to the
         * PQ -> PV release check, reported on the HVDC line with `side` the station's.
         */
        void set_hvdc_can_be_pv(const std::vector<bool> & side_1, const std::vector<bool> & side_2){
            hvdc_lines_.set_stations_can_be_pv(side_1, side_2);
        }
        /**
         * Flag the angle-droop ("AC emulation") hvdc lines a caller knows an outer loop froze at
         * their active power limit (OpenLoadFlow's AcHvdcAcEmulationLimits; `bake_outer_loops`
         * turns them into a fixed set-point at that limit and keeps their droop parameters).
         * Never read by a powerflow: the physical checks report such a line whose droop would
         * ask for less than that limit (the loop would leave it in AC emulation). See
         * HvdcLineContainer::set_ac_emulation_frozen and HvdcPCheck.hpp.
         */
        void set_hvdc_ac_emulation_frozen(const std::vector<bool> & frozen){
            hvdc_lines_.set_ac_emulation_frozen(frozen);
        }
        /**
         * How a unit takes part in balancing the active power (see SlackParticipation and
         * docs/dev_notes/slack_handling_refactor.md), one unit at a time:
         *
         *   - `can_join_slack`: its slack weight may be non-zero. The caller's only: nothing a
         *     solve, an outer loop or another setter does changes it.
         *   - `slack_weight`: its raw weight, finite and >= 0, on one scale for every family.
         *     Kept when it cannot join.
         *   - `slack_status`: AT_LOWER_BOUND / AT_UPPER_BOUND hold it at that bound of its
         *     active range (a unit the redistribution saturated, or one OpenLoadFlow capped
         *     there); NO_SHARE or SHARING release it. A held unit takes no share in the Newton;
         *     the redistribution pre-pass moves it away from that bound only.
         *
         * A connected unit that can join, is not held and has a positive weight takes its share
         * of the active power balancing, in every algorithm that distributes it and wherever it
         * sits (on angle_ref_bus included). Its bus keeps a slot in slack_ids whatever its weight
         * (can_join_slack is a pattern, the weight and the hold are values).
         */
        void set_gen_can_join_slack(int gen_id, bool value);
        void set_gen_slack_weight(int gen_id, real_type weight);
        void set_gen_slack_status(int gen_id, SlackStatus status);
        /// the same, for the storage units
        void set_storage_can_join_slack(int storage_id, bool value);
        void set_storage_slack_weight(int storage_id, real_type weight);
        void set_storage_slack_status(int storage_id, SlackStatus status);
        /// the same, for the loads (in load convention: a share lowers their consumption)
        void set_load_can_join_slack(int load_id, bool value);
        void set_load_slack_weight(int load_id, real_type weight);
        void set_load_slack_status(int load_id, SlackStatus status);
        /// the same, for the static generators
        void set_sgen_can_join_slack(int sgen_id, bool value);
        void set_sgen_slack_weight(int sgen_id, real_type weight);
        void set_sgen_slack_status(int sgen_id, SlackStatus status);

        /**
         * Same, for the storage units -- which take part in the distributed slack under
         * the same rule as the generators (`set_storage_can_join_slack`), so their converged
         * active power can leave what they can deliver in exactly the same way.
         *
         * /!\ The limits are in the **generator convention** (`min_p <= max_p`, what the
         * unit can INJECT), like `min_q_mvar` / `max_q_mvar` and like an IIDM battery's
         * own `min_p` / `max_p` -- and so the opposite of the `target_p_mw` / `res_p_mw`
         * this grid stores for a storage unit, which are in the load convention. A
         * violation is reported the same way round (see `compute_physical_violations`).
         *
         * Pass two empty vectors to drop them.
         */
        void set_storage_p_limits(const Eigen::Ref<const RealVect> & p_min_mw,
                                  const Eigen::Ref<const RealVect> & p_max_mw){
            storages_.set_p_limits(p_min_mw, p_max_mw);
        }
        void set_line_current_limit_side1(const Eigen::Ref<const RealVect> & limit_a1_ka){
            GenericContainer::check_size(limit_a1_ka, powerlines_.nb(), "set_line_current_limit_side1");
            powerlines_.set_limit_a1_ka(limit_a1_ka);
        }
        void set_line_current_limit_side2(const Eigen::Ref<const RealVect> & limit_a2_ka){
            GenericContainer::check_size(limit_a2_ka, powerlines_.nb(), "set_line_current_limit_side2");
            powerlines_.set_limit_a2_ka(limit_a2_ka);
        }
        void set_trafo_current_limit_side1(const Eigen::Ref<const RealVect> & limit_a1_ka){
            GenericContainer::check_size(limit_a1_ka, trafos_.nb(), "set_trafo_current_limit_side1");
            trafos_.set_limit_a1_ka(limit_a1_ka);
        }
        void set_trafo_current_limit_side2(const Eigen::Ref<const RealVect> & limit_a2_ka){
            GenericContainer::check_size(limit_a2_ka, trafos_.nb(), "set_trafo_current_limit_side2");
            trafos_.set_limit_a2_ka(limit_a2_ka);
        }
        void set_gen_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, generators_.nb(), "set_gen_names");
            generators_.set_names(names);
        }
        void set_load_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, loads_.nb(), "set_load_names");
            loads_.set_names(names);
        }
        void set_storage_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, storages_.nb(), "set_storage_names");
            storages_.set_names(names);
        }
        void set_sgen_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, sgens_.nb(), "set_sgen_names");
            sgens_.set_names(names);
        }
        void set_shunt_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, shunts_.nb(), "set_shunt_names");
            shunts_.set_names(names);
        }

        //deactivate a powerline (disconnect it)
        void deactivate_powerline(int powerline_id) {
            powerlines_.deactivate(powerline_id, algo_controler_, substations_);
            _acted_both_ends(BusAsk::OFF, TerminalKind::LINE_SIDE_1, TerminalKind::LINE_SIDE_2, powerline_id);
        }
        void reactivate_powerline(int powerline_id) {
            powerlines_.reactivate(powerline_id, algo_controler_, substations_);
            _acted_both_ends(BusAsk::ON, TerminalKind::LINE_SIDE_1, TerminalKind::LINE_SIDE_2, powerline_id);
        }
        // per-side (de)activation: model a powerline connected on one terminal only
        // ("half-open"). With set_synch_status_both_side(false), the other side stays
        // as is; with the default (true) the other side follows (whole-line behaviour).
        void deactivate_powerline_side1(int powerline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_2, powerline_id);
            powerlines_.deactivate_side_1(powerline_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::OFF, TerminalKind::LINE_SIDE_1, TerminalKind::LINE_SIDE_2, powerline_id, other_was_on);
        }
        void deactivate_powerline_side2(int powerline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_1, powerline_id);
            powerlines_.deactivate_side_2(powerline_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::OFF, TerminalKind::LINE_SIDE_2, TerminalKind::LINE_SIDE_1, powerline_id, other_was_on);
        }
        void reactivate_powerline_side1(int powerline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_2, powerline_id);
            powerlines_.reactivate_side_1(powerline_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::ON, TerminalKind::LINE_SIDE_1, TerminalKind::LINE_SIDE_2, powerline_id, other_was_on);
        }
        void reactivate_powerline_side2(int powerline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_1, powerline_id);
            powerlines_.reactivate_side_2(powerline_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::ON, TerminalKind::LINE_SIDE_2, TerminalKind::LINE_SIDE_1, powerline_id, other_was_on);
        }
        // the same, the end ALONE: the other side stays as it is whatever
        // synch_status_both_side says (see TwoSidesContainer::deactivate_side_1_alone)
        void deactivate_powerline_side1_alone(int powerline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_2, powerline_id);
            powerlines_.deactivate_side_1_alone(powerline_id, algo_controler_, substations_);
            _acted_one_end_alone(BusAsk::OFF, TerminalKind::LINE_SIDE_1, TerminalKind::LINE_SIDE_2, powerline_id, other_was_on);
        }
        void deactivate_powerline_side2_alone(int powerline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_1, powerline_id);
            powerlines_.deactivate_side_2_alone(powerline_id, algo_controler_, substations_);
            _acted_one_end_alone(BusAsk::OFF, TerminalKind::LINE_SIDE_2, TerminalKind::LINE_SIDE_1, powerline_id, other_was_on);
        }
        void reactivate_powerline_side1_alone(int powerline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_2, powerline_id);
            powerlines_.reactivate_side_1_alone(powerline_id, algo_controler_, substations_);
            _acted_one_end_alone(BusAsk::ON, TerminalKind::LINE_SIDE_1, TerminalKind::LINE_SIDE_2, powerline_id, other_was_on);
        }
        void reactivate_powerline_side2_alone(int powerline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_1, powerline_id);
            powerlines_.reactivate_side_2_alone(powerline_id, algo_controler_, substations_);
            _acted_one_end_alone(BusAsk::ON, TerminalKind::LINE_SIDE_2, TerminalKind::LINE_SIDE_1, powerline_id, other_was_on);
        }

        /**
         * Change the bus on the "side 1" of the powerline powerline_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id". **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus1_powerline(int powerline_id, GridModelBusId new_gridmodel_bus_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_2, powerline_id);
            powerlines_.change_bus_side_1(
                powerline_id,
                new_gridmodel_bus_id,
                algo_controler_,    
                substations_);
            _acted_one_end(BusAsk::BUS, TerminalKind::LINE_SIDE_1, TerminalKind::LINE_SIDE_2, powerline_id, other_was_on);
        }
        void change_bus1_powerline_python(int powerline_id, int new_gridmodel_bus_id) {
            change_bus1_powerline(powerline_id, GridModelBusId(new_gridmodel_bus_id));
        }

        /**
         * Change the bus on the "side 2" of the powerline powerline_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus2_powerline(int powerline_id, GridModelBusId new_gridmodel_bus_id) {
            const bool other_was_on = _end_was_on(TerminalKind::LINE_SIDE_1, powerline_id);
            powerlines_.change_bus_side_2(
                powerline_id,
                new_gridmodel_bus_id,
                algo_controler_,
                substations_);
            _acted_one_end(BusAsk::BUS, TerminalKind::LINE_SIDE_2, TerminalKind::LINE_SIDE_1, powerline_id, other_was_on);
        }
        void change_bus2_powerline_python(int powerline_id, int new_gridmodel_bus_id) {
            change_bus2_powerline(powerline_id, GridModelBusId(new_gridmodel_bus_id));
        }
        int get_bus1_powerline(int powerline_id) const {return powerlines_.get_bus_side_1(powerline_id).cast_int();}
        int get_bus2_powerline(int powerline_id) const {return powerlines_.get_bus_side_2(powerline_id).cast_int();}

        //deactivate trafo
        void deactivate_trafo(int trafo_id) {
            trafos_.deactivate(trafo_id, algo_controler_, substations_);
            _acted_both_ends(BusAsk::OFF, TerminalKind::TRAFO_SIDE_1, TerminalKind::TRAFO_SIDE_2, trafo_id);
        }
        void reactivate_trafo(int trafo_id) {
            trafos_.reactivate(trafo_id, algo_controler_, substations_);
            _acted_both_ends(BusAsk::ON, TerminalKind::TRAFO_SIDE_1, TerminalKind::TRAFO_SIDE_2, trafo_id);
        }
        // per-side (de)activation of a transformer terminal ("half-open"), see the
        // powerline equivalents above.
        void deactivate_trafo_side1(int trafo_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_2, trafo_id);
            trafos_.deactivate_side_1(trafo_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::OFF, TerminalKind::TRAFO_SIDE_1, TerminalKind::TRAFO_SIDE_2, trafo_id, other_was_on);
        }
        void deactivate_trafo_side2(int trafo_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_1, trafo_id);
            trafos_.deactivate_side_2(trafo_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::OFF, TerminalKind::TRAFO_SIDE_2, TerminalKind::TRAFO_SIDE_1, trafo_id, other_was_on);
        }
        void reactivate_trafo_side1(int trafo_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_2, trafo_id);
            trafos_.reactivate_side_1(trafo_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::ON, TerminalKind::TRAFO_SIDE_1, TerminalKind::TRAFO_SIDE_2, trafo_id, other_was_on);
        }
        void reactivate_trafo_side2(int trafo_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_1, trafo_id);
            trafos_.reactivate_side_2(trafo_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::ON, TerminalKind::TRAFO_SIDE_2, TerminalKind::TRAFO_SIDE_1, trafo_id, other_was_on);
        }
        // the same, the end ALONE (see deactivate_powerline_side1_alone)
        void deactivate_trafo_side1_alone(int trafo_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_2, trafo_id);
            trafos_.deactivate_side_1_alone(trafo_id, algo_controler_, substations_);
            _acted_one_end_alone(BusAsk::OFF, TerminalKind::TRAFO_SIDE_1, TerminalKind::TRAFO_SIDE_2, trafo_id, other_was_on);
        }
        void deactivate_trafo_side2_alone(int trafo_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_1, trafo_id);
            trafos_.deactivate_side_2_alone(trafo_id, algo_controler_, substations_);
            _acted_one_end_alone(BusAsk::OFF, TerminalKind::TRAFO_SIDE_2, TerminalKind::TRAFO_SIDE_1, trafo_id, other_was_on);
        }
        void reactivate_trafo_side1_alone(int trafo_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_2, trafo_id);
            trafos_.reactivate_side_1_alone(trafo_id, algo_controler_, substations_);
            _acted_one_end_alone(BusAsk::ON, TerminalKind::TRAFO_SIDE_1, TerminalKind::TRAFO_SIDE_2, trafo_id, other_was_on);
        }
        void reactivate_trafo_side2_alone(int trafo_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_1, trafo_id);
            trafos_.reactivate_side_2_alone(trafo_id, algo_controler_, substations_);
            _acted_one_end_alone(BusAsk::ON, TerminalKind::TRAFO_SIDE_2, TerminalKind::TRAFO_SIDE_1, trafo_id, other_was_on);
        }

        /**
         * Change the bus on the "side 1" of the trafo trafo_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus1_trafo(int trafo_id, GridModelBusId new_gridmodel_bus_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_2, trafo_id);
            trafos_.change_bus_side_1(
                trafo_id,
                new_gridmodel_bus_id,
                algo_controler_,
                substations_);
            _acted_one_end(BusAsk::BUS, TerminalKind::TRAFO_SIDE_1, TerminalKind::TRAFO_SIDE_2, trafo_id, other_was_on);
        }
        void change_bus1_trafo_python(int trafo_id, int new_gridmodel_bus_id) {
            change_bus1_trafo(trafo_id, GridModelBusId(new_gridmodel_bus_id));
        }

        /**
         * Change the bus on the "side 2" of the trafo trafo_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus2_trafo(int trafo_id, GridModelBusId new_gridmodel_bus_id) {
            const bool other_was_on = _end_was_on(TerminalKind::TRAFO_SIDE_1, trafo_id);
            trafos_.change_bus_side_2(trafo_id, new_gridmodel_bus_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::BUS, TerminalKind::TRAFO_SIDE_2, TerminalKind::TRAFO_SIDE_1, trafo_id, other_was_on);
        }
        void change_bus2_trafo_python(int trafo_id, int new_gridmodel_bus_id) {
            change_bus2_trafo(trafo_id, GridModelBusId(new_gridmodel_bus_id));
        }
        int get_bus1_trafo(int trafo_id) const {
            return trafos_.get_bus_side_1(trafo_id).cast_int();
        }
        int get_bus2_trafo(int trafo_id) const {
            return trafos_.get_bus_side_2(trafo_id).cast_int();
        }
        void change_ratio_trafo(int trafo_id, real_type new_ratio){
            trafos_.change_ratio(trafo_id, new_ratio, algo_controler_);
        }

        /**
         * The shift is in radian (not degree !)
         */
        void change_shift_trafo(int trafo_id, real_type new_shift_rad){
            trafos_.change_shift(trafo_id, new_shift_rad, algo_controler_);
        }
        void change_shift_trafo_deg(int trafo_id, real_type new_shift_deg){
            real_type new_shift_rad = new_shift_deg / BaseConstants::my_180_pi_;
            change_shift_trafo(trafo_id, new_shift_rad);
        }
        /**
         * Declare the alpha (phase-shift) dependence of the transformers' series
         * impedance: per transformer, sample points `alpha (rad) -> r/x correction (%)`.
         * The effective r / x is then refreshed from these samples (interpolated on the
         * current shift) whenever the coefficients are rebuilt, so changing the shift /
         * ratio of a phase-shifting transformer keeps its impedance correct -- without
         * any "tap" concept. `enable` is kept false for pandapower (no such data).
         */
        void set_trafo_shift_dependent_rx(bool enable,
                                          const std::vector<std::vector<real_type> > & alpha_rad,
                                          const std::vector<std::vector<real_type> > & rx_corr_pct){
            trafos_.set_shift_dependent_rx(enable, alpha_rad, rx_corr_pct, algo_controler_);
        }
        /**
         * The ratio tap changer of transformer `trafo_id`: one step per position from
         * `low_tap` (its `rho` and the corrections, in %, of the transformer's r, x, g, b), and
         * its current position. The transformer's pi model is then taken at its taps, as
         * OpenLoadFlow takes it -- see TrafoContainer::set_tap_changer, in particular for the
         * neutral values the steps apply to.
         */
        void set_trafo_ratio_tap_changer(int trafo_id, int low_tap, int position,
                                         const std::vector<real_type> & rho,
                                         const std::vector<real_type> & r_pct,
                                         const std::vector<real_type> & x_pct,
                                         const std::vector<real_type> & g_pct,
                                         const std::vector<real_type> & b_pct){
            trafos_.set_tap_changer(false, trafo_id, low_tap, position, rho, std::vector<real_type>(),
                                    r_pct, x_pct, g_pct, b_pct, algo_controler_);
        }
        /// the same for its phase tap changer, `alpha_deg` the shift of each step (degree)
        void set_trafo_phase_tap_changer(int trafo_id, int low_tap, int position,
                                         const std::vector<real_type> & rho,
                                         const std::vector<real_type> & alpha_deg,
                                         const std::vector<real_type> & r_pct,
                                         const std::vector<real_type> & x_pct,
                                         const std::vector<real_type> & g_pct,
                                         const std::vector<real_type> & b_pct){
            trafos_.set_tap_changer(true, trafo_id, low_tap, position, rho, alpha_deg,
                                    r_pct, x_pct, g_pct, b_pct, algo_controler_);
        }
        /**
         * What the ratio tap changer of transformer `trafo_id` regulates: the voltage of the
         * element `(type, el_id)` (see set_gen_regulated_element) at `target_vm_pu` within
         * `deadband_pu`, both in pu of its nominal voltage. Usually one side of the transformer
         * itself, `(TRAFO_SIDE_1 or TRAFO_SIDE_2, trafo_id)`: ITSELF does not say which, and is
         * refused. NONE: nothing, for a changer that does not regulate. Read by the
         * TransformerVoltageControl outer loop.
         */
        void set_trafo_ratio_tap_regulation(int trafo_id, bool regulating, real_type target_vm_pu,
                                            real_type deadband_pu, TerminalKind type, int el_id = -1);
        /**
         * What the phase tap changer of transformer `trafo_id` regulates: `mode` FIXED,
         * ACTIVE_POWER (`target` and `deadband` in MW) or CURRENT_LIMITER (in A), through
         * `regulated_side` (1 or 2) of the transformer. Read by the PhaseControl outer loop.
         */
        void set_trafo_phase_tap_regulation(int trafo_id, RegulationMode mode, bool regulating,
                                            real_type target, real_type deadband, int regulated_side){
            if(mode != RegulationMode::FIXED && mode != RegulationMode::ACTIVE_POWER &&
               mode != RegulationMode::CURRENT_LIMITER){
                throw std::runtime_error("LSGrid::set_trafo_phase_tap_regulation: a phase tap changer is FIXED, "
                                         "ACTIVE_POWER or CURRENT_LIMITER.");
            }
            if(regulated_side != 1 && regulated_side != 2){
                throw std::runtime_error("LSGrid::set_trafo_phase_tap_regulation: the regulated side is 1 or 2.");
            }
            trafos_.set_tap_regulation(true, trafo_id, mode, regulating, target, deadband, regulated_side);
            _tell_outer_regulation_changed();
        }
        /// move the ratio tap changer of transformer `trafo_id` to `position`
        void change_trafo_ratio_tap(int trafo_id, int position){
            trafos_.change_tap_position(false, trafo_id, position, algo_controler_);
        }
        /// move its phase tap changer
        void change_trafo_phase_tap(int trafo_id, int position){
            trafos_.change_tap_position(true, trafo_id, position, algo_controler_);
        }
        /// the position of its ratio tap changer whose ratio is the closest to `ratio`, see
        /// TrafoContainer::closest_tap_position
        int closest_trafo_ratio_tap(int trafo_id, real_type ratio) const {
            return trafos_.closest_tap_position(false, trafo_id, ratio);
        }
        /// the same for its phase tap changer and a shift in rad
        int closest_trafo_phase_tap(int trafo_id, real_type shift_rad) const {
            return trafos_.closest_tap_position(true, trafo_id, shift_rad);
        }

        //load
        void deactivate_load(int load_id) {
            loads_.deactivate(load_id, algo_controler_, substations_);
            _acted(BusAsk::OFF, TerminalKind::LOAD, load_id);
        }
        // a load held at a bound (0 MW, where the pre-pass sheds it) is released as a generator
        // is (see reactivate_gen / change_p_gen)
        void reactivate_load(int load_id) {
            loads_.reactivate(load_id, algo_controler_, substations_);
            loads_.release_slack_if_inside(load_id, algo_controler_);
            _acted(BusAsk::ON, TerminalKind::LOAD, load_id);
        }
        // reactivate_load without its second half (see reactivate_gen_keep_slack)
        void reactivate_load_keep_slack(int load_id) {
            loads_.reactivate(load_id, algo_controler_, substations_);
            _acted(BusAsk::ON, TerminalKind::LOAD, load_id);
        }

        /**
         * Change the bus on the load load_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus_load(int load_id, GridModelBusId new_gridmodel_bus_id) {
            loads_.change_bus(load_id, new_gridmodel_bus_id, algo_controler_, substations_);
            _acted(BusAsk::BUS, TerminalKind::LOAD, load_id);
        }
        void change_bus_load_python(int load_id, int new_gridmodel_bus_id) {
            change_bus_load(load_id, GridModelBusId(new_gridmodel_bus_id));
        }
        void change_p_load(int load_id, real_type new_p) {
            loads_.change_p_nothrow(load_id, new_p, algo_controler_);
            loads_.release_slack_if_inside(load_id, algo_controler_);
        }
        // change_p_load without its second half (see change_p_gen_keep_slack)
        void change_p_load_keep_slack(int load_id, real_type new_p) {
            loads_.change_p_nothrow(load_id, new_p, algo_controler_);
        }
        void change_q_load(int load_id, real_type new_q) {loads_.change_q_nothrow(load_id, new_q, algo_controler_); }
        [[nodiscard]] int get_bus_load(int load_id) const {return loads_.get_bus(load_id).cast_int();}

        //generator
        void deactivate_gen(int gen_id) {
            generators_.deactivate(gen_id, algo_controler_, substations_);
            _acted(BusAsk::OFF, TerminalKind::GEN, gen_id);
        }
        // a unit held at a bound of its active range (slack_status AT_LOWER_BOUND /
        // AT_UPPER_BOUND) is released when its set-point lies strictly inside that range, off 0 MW,
        // reconnected or not (SlackParticipation::release_if_inside; update_topo does the same).
        // A disconnected slack unit never left the slack: it takes its share again on its own.
        void reactivate_gen(int gen_id) {
            generators_.reactivate(gen_id, algo_controler_, substations_);
            generators_.release_slack_if_inside(gen_id, algo_controler_);
            _acted(BusAsk::ON, TerminalKind::GEN, gen_id);
        }
        // reactivate_gen without its second half: the generator is back as deactivate_gen
        // found it, held or not. For a caller undoing a deactivation of its own.
        void reactivate_gen_keep_slack(int gen_id) {
            generators_.reactivate(gen_id, algo_controler_, substations_);
            _acted(BusAsk::ON, TerminalKind::GEN, gen_id);
        }

        /**
         * Change the bus on the generator generator_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus_gen(int gen_id, GridModelBusId new_gridmodel_bus_id) {
            generators_.change_bus(gen_id, new_gridmodel_bus_id, algo_controler_, substations_);
            _acted(BusAsk::BUS, TerminalKind::GEN, gen_id);
        }
        void change_bus_gen_python(int gen_id, int new_gridmodel_bus_id) {
            change_bus_gen(gen_id, GridModelBusId(new_gridmodel_bus_id));
        }
        void change_p_gen(int gen_id, real_type new_p) {
            generators_.change_p_nothrow(gen_id, new_p, algo_controler_);
            generators_.release_slack_if_inside(gen_id, algo_controler_);
        }
        // change_p_gen without its second half: the set-point alone, the units held at a bound
        // left as they are. For a caller writing an injection that must not change which
        // system is solved (GridPowerFlow, whose forward is a function of its inputs only).
        void change_p_gen_keep_slack(int gen_id, real_type new_p) {
            generators_.change_p_nothrow(gen_id, new_p, algo_controler_);
        }
        void change_q_gen(int gen_id, real_type new_q) {generators_.change_q_nothrow(gen_id, new_q, algo_controler_); }
        void change_v_gen(int gen_id, real_type new_v_pu) {generators_.change_v_nothrow(gen_id, new_v_pu, algo_controler_); }
        [[nodiscard]] int get_bus_gen(int gen_id) const {return generators_.get_bus(gen_id).cast_int();}

        //static var compensator (SVC)
        void deactivate_svc(int svc_id) {
            svcs_.deactivate(svc_id, algo_controler_, substations_);
            _acted(BusAsk::OFF, TerminalKind::SVC, svc_id);
        }
        void reactivate_svc(int svc_id) {
            svcs_.reactivate(svc_id, algo_controler_, substations_);
            _acted(BusAsk::ON, TerminalKind::SVC, svc_id);
        }
        void change_bus_svc(int svc_id, GridModelBusId new_gridmodel_bus_id) {
            svcs_.change_bus(svc_id, new_gridmodel_bus_id, algo_controler_, substations_);
            _acted(BusAsk::BUS, TerminalKind::SVC, svc_id);
        }
        void change_bus_svc_python(int svc_id, int new_gridmodel_bus_id) {
            change_bus_svc(svc_id, GridModelBusId(new_gridmodel_bus_id));
        }
        [[nodiscard]] int get_bus_svc(int svc_id) const {return svcs_.get_bus(svc_id).cast_int();}
        void set_svc_names(const std::vector<std::string> & names){
            GenericContainer::check_size(names, svcs_.nb(), "set_svc_names");
            svcs_.set_names(names);
        }

        //shunt
        void deactivate_shunt(int shunt_id) {
            shunts_.deactivate(shunt_id, algo_controler_, substations_);
            _acted(BusAsk::OFF, TerminalKind::SHUNT, shunt_id);
        }
        void reactivate_shunt(int shunt_id) {
            shunts_.reactivate(shunt_id, algo_controler_, substations_);
            _acted(BusAsk::ON, TerminalKind::SHUNT, shunt_id);
        }
        /**
         * Change the bus on the shunt shunt_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus_shunt(int shunt_id, GridModelBusId new_gridmodel_bus_id) {
            shunts_.change_bus(shunt_id, new_gridmodel_bus_id, algo_controler_, substations_);  
            _acted(BusAsk::BUS, TerminalKind::SHUNT, shunt_id);
        }
        void change_bus_shunt_python(int shunt_id, int new_gridmodel_bus_id) {
            change_bus_shunt(shunt_id, GridModelBusId(new_gridmodel_bus_id));  
        }
        void change_p_shunt(int shunt_id, real_type new_p) {shunts_.change_p_nothrow(shunt_id, new_p, algo_controler_); }
        void change_q_shunt(int shunt_id, real_type new_q) {shunts_.change_q_nothrow(shunt_id, new_q, algo_controler_); }
        /// the sections of shunt `shunt_id`, see ShuntContainer::set_sections
        void set_shunt_sections(int shunt_id, int section_count,
                                const std::vector<real_type> & p_mw,
                                const std::vector<real_type> & q_mvar,
                                int min_section_count = 0){
            shunts_.set_sections(shunt_id, section_count, p_mw, q_mvar, algo_controler_, min_section_count);
        }
        /// the voltage they regulate, that of the element `(type, el_id)`: see
        /// ShuntContainer::set_section_regulation and set_gen_regulated_element. NONE: nothing, for
        /// a shunt that does not regulate. Read by the ShuntVoltageControl outer loop.
        void set_shunt_section_regulation(int shunt_id, bool regulating, real_type target_vm_pu,
                                          real_type deadband_pu, TerminalKind type, int el_id = -1);
        /// switch `section_count` sections of shunt `shunt_id` on
        void change_shunt_section_count(int shunt_id, int section_count){
            shunts_.change_section_count(shunt_id, section_count, algo_controler_);
        }
        [[nodiscard]] int get_bus_shunt(int shunt_id) const {return shunts_.get_bus(shunt_id).cast_int();}

        //static gen
        void deactivate_sgen(int sgen_id) {
            sgens_.deactivate(sgen_id, algo_controler_, substations_);
            _acted(BusAsk::OFF, TerminalKind::SGEN, sgen_id);
        }
        // a static generator held at a bound of its active range is released as a generator is
        // (see reactivate_gen / change_p_gen)
        void reactivate_sgen(int sgen_id) {
            sgens_.reactivate(sgen_id, algo_controler_, substations_);
            sgens_.release_slack_if_inside(sgen_id, algo_controler_);
            _acted(BusAsk::ON, TerminalKind::SGEN, sgen_id);
        }
        // reactivate_sgen without its second half (see reactivate_gen_keep_slack)
        void reactivate_sgen_keep_slack(int sgen_id) {
            sgens_.reactivate(sgen_id, algo_controler_, substations_);
            _acted(BusAsk::ON, TerminalKind::SGEN, sgen_id);
        }
        /**
         * Change the bus on the static generator sgen_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus_sgen(int sgen_id, GridModelBusId new_gridmodel_bus_id) {
            sgens_.change_bus(sgen_id, new_gridmodel_bus_id, algo_controler_, substations_);
            _acted(BusAsk::BUS, TerminalKind::SGEN, sgen_id);
        }
        void change_bus_sgen_python(int sgen_id, int new_gridmodel_bus_id) {
            change_bus_sgen(sgen_id, GridModelBusId(new_gridmodel_bus_id));
        }
        /// its active and reactive limits (MW, MVar), what init_sgens took. A powerflow reads none
        /// of them; the active range bounds what the pre-pass (prebalance_active_power) and the
        /// DistributedSlack loop move it by when it can join the slack
        void set_sgen_limits(int sgen_id, real_type min_p_mw, real_type max_p_mw, real_type min_q_mvar, real_type max_q_mvar) {
            sgens_.set_limits(sgen_id, min_p_mw, max_p_mw, min_q_mvar, max_q_mvar);
        }
        void change_p_sgen(int sgen_id, real_type new_p) {
            sgens_.change_p_nothrow(sgen_id, new_p, algo_controler_);
            sgens_.release_slack_if_inside(sgen_id, algo_controler_);
        }
        // change_p_sgen without its second half (see change_p_gen_keep_slack)
        void change_p_sgen_keep_slack(int sgen_id, real_type new_p) {
            sgens_.change_p_nothrow(sgen_id, new_p, algo_controler_);
        }
        void change_q_sgen(int sgen_id, real_type new_q) {sgens_.change_q_nothrow(sgen_id, new_q, algo_controler_); }
        [[nodiscard]] int get_bus_sgen(int sgen_id) const {return sgens_.get_bus(sgen_id).cast_int();}

        //storage units
        void deactivate_storage(int storage_id) {
            storages_.deactivate(storage_id, algo_controler_, substations_);
            _acted(BusAsk::OFF, TerminalKind::STORAGE, storage_id);
        }
        void reactivate_storage(int storage_id) {
            storages_.reactivate(storage_id, algo_controler_, substations_);
            storages_.release_slack_if_inside(storage_id, algo_controler_);
            _acted(BusAsk::ON, TerminalKind::STORAGE, storage_id);
        }
        // see reactivate_gen_keep_slack
        void reactivate_storage_keep_slack(int storage_id) {
            storages_.reactivate(storage_id, algo_controler_, substations_);
            _acted(BusAsk::ON, TerminalKind::STORAGE, storage_id);
        }
        /**
         * Change the bus on the storage storage_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus_storage(int storage_id, GridModelBusId new_gridmodel_bus_id) {
            storages_.change_bus(storage_id, new_gridmodel_bus_id, algo_controler_, substations_);
            _acted(BusAsk::BUS, TerminalKind::STORAGE, storage_id);
        }
        void change_bus_storage_python(int sgen_id, int new_gridmodel_bus_id) {
            change_bus_storage(sgen_id, GridModelBusId(new_gridmodel_bus_id));
        }
        void change_p_storage(int storage_id, real_type new_p) {
            storages_.change_p_nothrow(storage_id, new_p, algo_controler_);
            storages_.release_slack_if_inside(storage_id, algo_controler_);
        }
        void change_q_storage(int storage_id, real_type new_q) {storages_.change_q_nothrow(storage_id, new_q, algo_controler_); }
        /// the voltage setpoint (pu) of a storage unit that regulates (see init_storages_full)
        void change_v_storage(int storage_id, real_type new_v_pu) {storages_.change_v_nothrow(storage_id, new_v_pu, algo_controler_); }
        [[nodiscard]] int get_bus_storage(int storage_id) const {return storages_.get_bus(storage_id).cast_int();}

        //deactivate a powerline (disconnect it)
        void deactivate_dcline(int dcline_id) {
            hvdc_lines_.deactivate(dcline_id, algo_controler_, substations_);
            _acted_both_ends(BusAsk::OFF, TerminalKind::HVDC_SIDE_1, TerminalKind::HVDC_SIDE_2, dcline_id);
        }
        void reactivate_dcline(int dcline_id) {
            hvdc_lines_.reactivate(dcline_id, algo_controler_, substations_);
            _acted_both_ends(BusAsk::ON, TerminalKind::HVDC_SIDE_1, TerminalKind::HVDC_SIDE_2, dcline_id);
        }
        // Disconnect only one converter station of an HVDC line ("half-open"): the
        // other station keeps injecting its scheduled P / regulating Q-V, matching
        // OpenLoadFlow which treats a VSC station with its DC partner switched off as
        // a still-active local reactive/voltage-support device (not a dead branch).
        // Unlike powerlines/trafos this is unconditional (HvdcLineContainer's
        // synch_status_both_side_ defaults to false), no `keep_half_open_lines` needed.
        void deactivate_dcline_side1(int dcline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::HVDC_SIDE_2, dcline_id);
            hvdc_lines_.deactivate_side_1(dcline_id, algo_controler_, substations_);
            hvdc_lines_.disable_droop(dcline_id);  // remote angle is gone, see disable_droop's doc
            _acted_one_end(BusAsk::OFF, TerminalKind::HVDC_SIDE_1, TerminalKind::HVDC_SIDE_2, dcline_id, other_was_on);
        }
        void deactivate_dcline_side2(int dcline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::HVDC_SIDE_1, dcline_id);
            hvdc_lines_.deactivate_side_2(dcline_id, algo_controler_, substations_);
            hvdc_lines_.disable_droop(dcline_id);
            _acted_one_end(BusAsk::OFF, TerminalKind::HVDC_SIDE_2, TerminalKind::HVDC_SIDE_1, dcline_id, other_was_on);
        }
        // reconnect one converter station; the angle droop a disconnection disabled stays off.
        // A station closed on a line open at both ends leaves it half-open, so without
        // droop either (HvdcLineContainer::_on_connectivity_changed)
        void reactivate_dcline_side1(int dcline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::HVDC_SIDE_2, dcline_id);
            hvdc_lines_.reactivate_side_1(dcline_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::ON, TerminalKind::HVDC_SIDE_1, TerminalKind::HVDC_SIDE_2, dcline_id, other_was_on);
        }
        void reactivate_dcline_side2(int dcline_id) {
            const bool other_was_on = _end_was_on(TerminalKind::HVDC_SIDE_1, dcline_id);
            hvdc_lines_.reactivate_side_2(dcline_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::ON, TerminalKind::HVDC_SIDE_2, TerminalKind::HVDC_SIDE_1, dcline_id, other_was_on);
        }
        void change_p_dcline(int dcline_id, real_type new_p) {hvdc_lines_.change_p(dcline_id, new_p, algo_controler_); }
        void change_v1_dcline(int dcline_id, real_type new_v_pu) {hvdc_lines_.change_v_side_1(dcline_id, new_v_pu, algo_controler_); }
        void change_v2_dcline(int dcline_id, real_type new_v_pu) {hvdc_lines_.change_v_side_2(dcline_id, new_v_pu, algo_controler_); }
        /**
         * Set the droop regime of an angle-droop (AC emulation) hvdc line.
         * This is an INPUT of the solver: 0 = linear, +1 = saturated 1->2,
         * -1 = saturated 2->1. The saturation logic (against pmax_1to2 /
         * pmax_2to1) is meant to be run between two solves, in Python.
         */
        void set_status_droop_hvdc(int dcline_id, int status) {hvdc_lines_.set_status_droop(dcline_id, status, algo_controler_); }
        [[nodiscard]] int get_status_droop_hvdc(int dcline_id) const {return hvdc_lines_.get_status_droop(dcline_id);}
        [[nodiscard]] Eigen::Ref<const IntVect> get_status_droop_hvdc_vect() const {return hvdc_lines_.get_status_droop_vect();}
        /**
         * Per-solve data of the connected angle-droop (AC emulation) hvdc
         * lines, in solver bus labelling and per-unit. Consumed by the Hvdc
         * extension of the Newton-Raphson system (ac = true) and by the DC
         * algorithm (ac = false). Only valid once `pre_process_solver` ran
         * (ie from within a solver's compute_pf).
         */
        void fill_hvdc_droop_solver_data(HvdcDroopSolverData & data, bool ac) const;

        // Python-facing wrapper around fill_hvdc_droop_solver_data(ac=true):
        // (bus1, bus2, status, p0, k, lf1, lf2, r, pmax12, pmax21), one entry
        // per CONNECTED droop-enabled hvdc line, solver bus numbering, pu.
        // Ground truth for external solvers re-deriving the theta-dependent
        // droop flow contribution to F independently.
        std::tuple<Eigen::VectorXi, Eigen::VectorXi, Eigen::VectorXi,
                   RealVect, RealVect, RealVect, RealVect, RealVect, RealVect, RealVect>
        get_hvdc_droop_data_solver() const {
            HvdcDroopSolverData d;
            fill_hvdc_droop_solver_data(d, true);
            return {d.bus1, d.bus2, d.status, d.p0, d.k, d.lf1, d.lf2, d.r, d.pmax12, d.pmax21};
        }
        /**
         * Per-solve data of the ACTIVE voltage-mode controllers (remote-regulating
         * generators, voltage-mode SVCs, and enrolled hvdc converter stations),
         * grouped by regulated solver bus, in solver bus labelling and per-unit
         * (ac = true only; empty in DC). Throws a clear error on the
         * singular-for-us configurations (see Phase 0 probe #3). Only valid once
         * `pre_process_solver` ran.
         *
         * This is the ON-DEMAND form: it builds a whole VoltageControlPlan and
         * throws it away, walking every generator, SVC and converter station of the
         * grid to do so. It is here for callers outside a solve -- the python-facing
         * ground truth and the tests. A powerflow does not use it: the VoltageControl
         * NR extension reads the plan the cache already holds, see
         * `get_ac_voltage_control_plan()`.
         */
        void fill_voltage_control_solver_data(VoltageControlSolverData & data, bool ac) const;
        /**
         * Solver-bus ids of the slack buses that are PQ (VoltageControlPlan::
         * pq_slack_buses): the pv/pq rule finds nothing pinning their magnitude -- the
         * unit there does not regulate, regulates another bus, or a control group
         * regulates the bus -- so the NR system gives them a Vm unknown and a Q
         * equation, as to any PQ bus. AC labelling. Only valid once
         * `pre_process_solver` ran (it needs `ac_cache_.id_me_to_solver` /
         * `ac_cache_.slack_bus_id_solver`).
         *
         * On-demand, like `fill_voltage_control_solver_data` above and priced the
         * same way; the Base block of the NR system reads the cached plan instead.
         */
        std::set<int> get_pq_slack_solver_buses() const;
        /**
         * GRID-bus ids whose voltage magnitude is set by a VoltageControl group
         * rather than by the classical PV treatment. A bus lands here as soon as
         * an ACTIVE remote-regulating generator or an active voltage-mode SVC aims
         * at it, because the group's bordered voltage row needs that bus to keep a
         * Vm unknown (and hence a Q equation).
         *
         * Buses regulated ONLY by things standing on them -- local generators, or
         * voltage-regulating hvdc converter stations -- are deliberately NOT
         * included: several machines sharing a bus and all regulating it locally is
         * the ordinary PV case, handled exactly as before by the per-bus reactive
         * redistribution (`GeneratorContainer::set_q`). It is the arrival of a
         * remote controller (or an SVC, which is always a group controller) that
         * switches the bus over to the bordered formulation -- and then every local
         * regulator on that bus, generator or converter station, joins the group as
         * a co-controller instead of pinning it.
         *
         * Works in grid ids and reads only input data, so unlike the solver-side
         * accessors it is valid before / independently of `pre_process_solver`
         * (layer 2 of the plan needs it while building the very split it feeds).
         *
         * On-demand, like the two above: it rebuilds layer 1 of a VoltageControlPlan
         * from scratch. Inside a powerflow, `_build_into_cache` builds that layer
         * once, and the layers after it read that one.
         */
        std::set<int> get_group_controlled_buses() const;
        /**
         * What generator `gen_id` regulates the voltage of: the element `(type, el_id)`, never a
         * bus. The bus follows from it, here and after every change of topology.
         *
         * `type` ITSELF: its own terminal (local regulation, the default), `el_id` left out. A
         * load, a generator, one side of a line, ...: `el_id` its position in the grid. A
         * BUSBAR_SECTION: its grid-wide id (see get_busbar_sections). While that element is
         * disconnected, the regulation is suspended (VoltageRegulatorState): the generator is PQ
         * at its reactive set-point, and regulates again once the element is back.
         *
         * `target_vm_pu` is the new set-point, in pu of the nominal voltage of what is regulated;
         * left out (NaN), the current one is kept, which is refused when that nominal voltage
         * changes.
         */
        void set_gen_regulated_element(int gen_id, TerminalKind type, int el_id = -1,
                                       real_type target_vm_pu = std::numeric_limits<real_type>::quiet_NaN());
        /// the same for an SVC, read in VOLTAGE mode (suspended, it injects nothing)
        void set_svc_regulated_element(int svc_id, TerminalKind type, int el_id = -1,
                                       real_type target_vm_pu = std::numeric_limits<real_type>::quiet_NaN());
        /// the same for a storage unit (suspended, it injects its reactive set-point)
        void set_storage_regulated_element(int storage_id, TerminalKind type, int el_id = -1,
                                           real_type target_vm_pu = std::numeric_limits<real_type>::quiet_NaN());
        /// the same for the VSC converter station of `side` (1 or 2) of a hvdc line, ITSELF being
        /// that end of the line. Refused for an LCC one, which regulates nothing
        void set_hvdc_station_regulated_element(int hvdc_id, int side, TerminalKind type, int el_id = -1,
                                                real_type target_vm_pu = std::numeric_limits<real_type>::quiet_NaN());
        /// the busbar sections of a grid without detailed topology, for a regulator to name one:
        /// see SubstationContainer::init_busbar_sections
        void init_busbar_sections(const std::vector<int> & sub_id, const std::vector<int> & bus_id,
                                  const std::vector<std::string> & names){
            substations_.init_busbar_sections(sub_id, bus_id, names);
            regulated_index_ready_ = false;
            _has_just_been_init = true;  // something may regulate a section that is gone
        }
        /**
         * Set the reactive sharing key of generator `gen_id` (NaN, 0 or a negative
         * value: no key). See GeneratorContainer::set_reactive_key.
         */
        void set_gen_reactive_key(int gen_id, real_type key) {
            generators_.set_reactive_key(gen_id, key, algo_controler_);
        }

        // ---- the remaining non-structural setters --------------------------------------
        // Values that only `init_*` used to take. None changes the set of elements, so a
        // kept grid can be updated in place (and warm-started) instead of being rebuilt.
        // Each raises the flags its change needs, see the container setters.

        /// voltage regulation on / off (`voltage_regulator_on` of init_generators_full)
        void set_gen_voltage_regulator_on(int gen_id, bool on) {
            generators_.set_voltage_regulator_on(gen_id, on, algo_controler_);
        }
        /// reactive limits, MVAr (refuses min_q > max_q)
        void set_gen_q_limits(int gen_id, real_type min_q_mvar, real_type max_q_mvar) {
            generators_.set_q_limits(gen_id, min_q_mvar, max_q_mvar, algo_controler_);
        }
        /// voltage regulation on / off (`voltage_regulator_on` of init_storages_full)
        void set_storage_voltage_regulator_on(int storage_id, bool on) {
            storages_.set_voltage_regulator_on(storage_id, on, algo_controler_);
        }
        /// reactive limits, MVAr, generator convention (refuses min_q > max_q)
        void set_storage_q_limits(int storage_id, real_type min_q_mvar, real_type max_q_mvar) {
            storages_.set_q_limits(storage_id, min_q_mvar, max_q_mvar, algo_controler_);
        }

        /// voltage setpoint (pu) of an SVC, read in VOLTAGE mode
        void change_v_svc(int svc_id, real_type new_v_pu) {svcs_.change_v_nothrow(svc_id, new_v_pu, algo_controler_); }
        /// reactive setpoint (MVAr) of an SVC, injected in REACTIVE_POWER mode
        void change_q_svc(int svc_id, real_type new_q_mvar) {svcs_.change_q_nothrow(svc_id, new_q_mvar, algo_controler_); }
        /// regulation mode of an SVC: 0 OFF, 1 VOLTAGE, 2 REACTIVE_POWER (see SvcContainer::set_regulation_mode)
        void set_svc_regulation_mode(int svc_id, int mode) {
            svcs_.set_regulation_mode(svc_id, mode, algo_controler_);
        }
        /// voltage / reactive slope (pu, 0: none) of an SVC, same unit as init_svcs
        void set_svc_slope(int svc_id, real_type slope_pu) {svcs_.set_slope(svc_id, slope_pu, algo_controler_); }
        /// susceptance range of an SVC, same unit as init_svcs (refuses b_min > b_max)
        void set_svc_b_limits(int svc_id, real_type b_min, real_type b_max) {
            svcs_.set_b_limits(svc_id, b_min, b_max, algo_controler_);
        }

        /// voltage regulation on / off of the converter station of `side` (1 or 2); an LCC cannot regulate
        void set_hvdc_station_voltage_regulator_on(int hvdc_id, int side, bool on) {
            hvdc_lines_.set_station_voltage_regulator_on(hvdc_id, side, on, algo_controler_);
        }
        /// reactive limits (MVAr) of the converter station of `side` (1 or 2)
        void set_hvdc_station_q_limits(int hvdc_id, int side, real_type min_q_mvar, real_type max_q_mvar) {
            hvdc_lines_.set_station_q_limits(hvdc_id, side, min_q_mvar, max_q_mvar, algo_controler_);
        }
        /// reactive setpoint (MVAr, generator convention) of the VSC station of `side`, injected when it does not regulate
        void change_hvdc_station_q(int hvdc_id, int side, real_type new_q_mvar) {
            hvdc_lines_.change_station_q(hvdc_id, side, new_q_mvar, algo_controler_);
        }
        /// loss factors (fractions in [0, 1)) of the two stations; the station targets are re-derived
        void set_hvdc_loss_factors(int hvdc_id, real_type loss_factor_1, real_type loss_factor_2) {
            hvdc_lines_.set_loss_factors(hvdc_id, loss_factor_1, loss_factor_2, algo_controler_);
        }
        /// power factors (in (0, 1]) of the two stations, read for an LCC
        void set_hvdc_power_factors(int hvdc_id, real_type power_factor_1, real_type power_factor_2) {
            hvdc_lines_.set_power_factors(hvdc_id, power_factor_1, power_factor_2, algo_controler_);
        }
        /**
         * The active power setpoint as the IIDM model gives it, and as init_hvdc_lines takes
         * it: `p_setpoint_mw` (>= 0) drawn at the rectifier, `converters_mode` 0 (side 1
         * rectifier) or 1 (side 2 rectifier). Kept exactly, unlike `change_p_dcline` which
         * derives it back from a side-1 injection. See HvdcLineContainer::set_active_power_setpoint.
         */
        void set_hvdc_active_power_setpoint(int hvdc_id, int converters_mode, real_type p_setpoint_mw) {
            hvdc_lines_.set_active_power_setpoint(hvdc_id, converters_mode, p_setpoint_mw, algo_controler_);
        }
        /// dc line resistance (ohm) and dc nominal voltage (kV, 0: no resistive loss)
        void set_hvdc_dc_line_parameters(int hvdc_id, real_type r_ohm, real_type nominal_v_kv) {
            hvdc_lines_.set_dc_line_parameters(hvdc_id, r_ohm, nominal_v_kv, algo_controler_);
        }
        /// angle-droop (AC emulation) on / off, see HvdcLineContainer::set_droop_enabled
        void set_hvdc_droop_enabled(int hvdc_id, bool enabled) {
            hvdc_lines_.set_droop_enabled(hvdc_id, enabled, algo_controler_);
            suspended_.erase(_terminal_key(TerminalKind::HVDC_SIDE_1, hvdc_id));
        }
        /// the droop law p = p0 + k * (theta1 - theta2): p0 in MW, k in MW per degree (as init_hvdc_lines)
        void set_hvdc_droop_parameters(int hvdc_id, real_type p0_mw, real_type k_mw_per_deg) {
            hvdc_lines_.set_droop_parameters(hvdc_id, p0_mw, k_mw_per_deg, algo_controler_);
        }
        /// the droop's active power limits, MW, one per direction
        void set_hvdc_droop_pmax(int hvdc_id, real_type pmax_1to2_mw, real_type pmax_2to1_mw) {
            hvdc_lines_.set_droop_pmax(hvdc_id, pmax_1to2_mw, pmax_2to1_mw, algo_controler_);
        }

        /// update_powerlines_parameters for one powerline (pu)
        void update_one_powerline_parameters(int line_id, real_type r, real_type x, cplx_type h1, cplx_type h2) {
            powerlines_.update_physical_parameters_of(line_id, r, x, h1, h2, algo_controler_);
        }
        /// update_trafos_parameters_full for one transformer (pu; side 1: the high voltage one)
        void update_one_trafo_parameters_full(int trafo_id, real_type r, real_type x, cplx_type h1, cplx_type h2) {
            trafos_.update_physical_parameters_of(trafo_id, r, x, h1, h2, algo_controler_);
        }
        /**
         * Change the bus on the dc line "side 1" dcline_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus1_dcline(int dcline_id, GridModelBusId new_gridmodel_bus_id) {
            const bool other_was_on = _end_was_on(TerminalKind::HVDC_SIDE_2, dcline_id);
            hvdc_lines_.change_bus_side_1(dcline_id, new_gridmodel_bus_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::BUS, TerminalKind::HVDC_SIDE_1, TerminalKind::HVDC_SIDE_2, dcline_id, other_was_on);
        }
        void change_bus1_dcline_python(int dcline_id, int new_gridmodel_bus_id) {
            change_bus1_dcline(dcline_id, GridModelBusId(new_gridmodel_bus_id)); 
        }
        /**
         * Change the bus on the dc line "side 2" dcline_id.
         * 
         * The bus id is given in the "gridmodel" id, not the "solver id" nor the "local id" **ie** between 0 and `n_busbar_per_sub * n_sub`.
         */
        void change_bus2_dcline(int dcline_id, GridModelBusId new_gridmodel_bus_id) {
            const bool other_was_on = _end_was_on(TerminalKind::HVDC_SIDE_1, dcline_id);
            hvdc_lines_.change_bus_side_2(dcline_id, new_gridmodel_bus_id, algo_controler_, substations_);
            _acted_one_end(BusAsk::BUS, TerminalKind::HVDC_SIDE_2, TerminalKind::HVDC_SIDE_1, dcline_id, other_was_on);
        }
        void change_bus2_dcline_python(int dcline_id, int new_gridmodel_bus_id) {
            change_bus2_dcline(dcline_id, GridModelBusId(new_gridmodel_bus_id)); 
        }
        [[nodiscard]] int get_bus1_dcline(int dcline_id) const {return hvdc_lines_.get_bus_side_1(dcline_id).cast_int();}
        [[nodiscard]] int get_bus2_dcline(int dcline_id) const {return hvdc_lines_.get_bus_side_2(dcline_id).cast_int();}

        // All results access
        [[nodiscard]] tuple3d get_loads_res() const {return loads_.get_res();}
        [[nodiscard]] const std::vector<bool>& get_loads_status() const { return loads_.get_status();}
        [[nodiscard]] tuple3d get_shunts_res() const {return shunts_.get_res();}
        [[nodiscard]] const std::vector<bool>& get_shunts_status() const { return shunts_.get_status();}
        [[nodiscard]] tuple3d get_gen_res() const {return generators_.get_res();}
        [[nodiscard]] const std::vector<bool>& get_gen_status() const { return generators_.get_status();}
        [[nodiscard]] tuple4d get_line_res1() const {return powerlines_.get_res_side_1();}
        [[nodiscard]] tuple4d get_line_res2() const {return powerlines_.get_res_side_2();}
        [[nodiscard]] const std::vector<bool>& get_lines_status() const { return powerlines_.get_status_global();}
        // per-side status (relevant for half-open lines, see `set_synch_status_both_side` /
        // `keep_half_open_lines`): `get_lines_status()` is the *global* status (both sides
        // disconnected), these report each side independently.
        [[nodiscard]] const std::vector<bool>& get_lines_status_side1() const { return powerlines_.get_status_side_1();}
        [[nodiscard]] const std::vector<bool>& get_lines_status_side2() const { return powerlines_.get_status_side_2();}
        [[nodiscard]] tuple4d get_trafo_res1() const {return trafos_.get_res_side_1();}
        [[nodiscard]] tuple4d get_trafo_res2() const {return trafos_.get_res_side_2();}
        [[nodiscard]] const std::vector<bool>& get_trafo_status() const { return trafos_.get_status_global();}
        [[nodiscard]] const std::vector<bool>& get_trafo_status_side1() const { return trafos_.get_status_side_1();}
        [[nodiscard]] const std::vector<bool>& get_trafo_status_side2() const { return trafos_.get_status_side_2();}
        [[nodiscard]] tuple3d get_storages_res() const {return storages_.get_res();}
        [[nodiscard]] const std::vector<bool>& get_storages_status() const { return storages_.get_status();}
        [[nodiscard]] tuple3d get_sgens_res() const {return sgens_.get_res();}
        [[nodiscard]] const std::vector<bool>& get_sgens_status() const { return sgens_.get_status();}
        [[nodiscard]] tuple3d get_dcline_res1() const {return hvdc_lines_.get_res_side_1();}
        [[nodiscard]] tuple3d get_dcline_res2() const {return hvdc_lines_.get_res_side_2();}
        [[nodiscard]] const std::vector<bool>& get_dclines_status() const { return hvdc_lines_.get_status_global();}

        [[nodiscard]] Eigen::Ref<const RealVect> get_gen_theta() const  {return generators_.get_theta();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_load_theta() const  {return loads_.get_theta();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_shunt_theta() const  {return shunts_.get_theta();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_storage_theta() const  {return storages_.get_theta();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_line_theta1() const {return powerlines_.get_theta_side_1();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_line_theta2() const {return powerlines_.get_theta_side_2();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_trafo_theta1() const {return trafos_.get_theta_side_1();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_trafo_theta2() const {return trafos_.get_theta_side_2();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_dcline_theta1() const {return hvdc_lines_.get_theta_side_1();}
        [[nodiscard]] Eigen::Ref<const RealVect> get_dcline_theta2() const {return hvdc_lines_.get_theta_side_2();}

        [[nodiscard]] const GlobalBusIdVect & get_all_shunt_buses() const {return shunts_.get_bus_id();}
        [[nodiscard]] Eigen::Ref<const IntVect> get_all_shunt_buses_numpy() const {return shunts_.get_bus_id_numpy();}

        [[nodiscard]] Eigen::Ref<const RealVect>  get_shunt_target_p() const {return shunts_.get_target_p();}
        [[nodiscard]] Eigen::Ref<const RealVect>  get_load_target_p() const {return loads_.get_target_p();}
        [[nodiscard]] Eigen::Ref<const RealVect>  get_gen_target_p() const {return generators_.get_target_p();}
        [[nodiscard]] Eigen::Ref<const RealVect>  get_sgen_target_p() const {return sgens_.get_target_p();}
        [[nodiscard]] Eigen::Ref<const RealVect>  get_storage_target_p() const {return storages_.get_target_p();}

        // complete results (with theta)
        [[nodiscard]] tuple4d get_loads_res_full() const {return loads_.get_res_full();}
        [[nodiscard]] tuple4d get_shunts_res_full() const {return shunts_.get_res_full();}
        [[nodiscard]] tuple4d get_gen_res_full() const {return generators_.get_res_full();}
        [[nodiscard]] tuple5d get_line_res1_full() const {return powerlines_.get_res_full_side_1();}
        [[nodiscard]] tuple5d get_line_res2_full() const {return powerlines_.get_res_full_side_2();}
        [[nodiscard]] tuple5d get_trafo_res1_full() const {return trafos_.get_res_full_side_1();}
        [[nodiscard]] tuple5d get_trafo_res2_full() const {return trafos_.get_res_full_side_2();}
        [[nodiscard]] tuple4d get_storages_res_full() const {return storages_.get_res_full();}
        [[nodiscard]] tuple4d get_sgens_res_full() const {return sgens_.get_res_full();}
        [[nodiscard]] tuple4d get_dcline_res1_full() const {return hvdc_lines_.get_res_full_side_1();}
        [[nodiscard]] tuple4d get_dcline_res2_full() const {return hvdc_lines_.get_res_full_side_2();}

        /**
         * @brief Get the Ybus solver object (AC)
         * 
         * This function allows to retrieve the Ybus passed to the AC solver.
         * 
         * It has the "solver bus id" labelling, which is different from the 
         * "gridmodel" bus labelling.
         * 
         * It has the size (nb_bus, nb_bus) (number of active buses)
         * 
         * (new in lightsim2grid 0.9.0, used to be called `get_Ybus` before that)
         * 
         * It is the matrix the grid holds, not a copy: the reference stays valid until a
         * powerflow rebuilds it (after a change of topology or of an admittance, or a reset).
         * 
         * @return const Eigen::SparseMatrix<cplx_type> &
         */
        [[nodiscard]] const Eigen::SparseMatrix<cplx_type> & get_Ybus_solver() const {
            return ac_cache_.mat;
        }

        /**
         * @brief Get the Ybus solver object (DC)
         * 
         * This function allows to retrieve the Ybus passed to the DC solver.
         * 
         * It has the "solver bus id" labelling, which is different from the 
         * "gridmodel" bus labelling.
         * 
         * It has the size (nb_bus, nb_bus) (number of active buses)
         * 
         * (new in lightsim2grid 0.9.0, used to be called `get_dcYbus` before that)
         * 
         * It is the matrix the grid holds, not a copy: the reference stays valid until a
         * powerflow rebuilds it (after a change of topology or of an admittance, or a reset).
         * 
         * @return const Eigen::SparseMatrix<real_type> & (the DC admittance matrix is real)
         */
        [[nodiscard]] const Eigen::SparseMatrix<real_type> & get_dcYbus_solver() const {
            return dc_cache_.mat;
        }

        /**
         * @brief Get the Sbus solver object (AC)
         * 
         * This function allows to retrieve the Sbus passed to the AC solver.
         * 
         * It has the "solver bus id" labelling, which is different from the 
         * "gridmodel" bus labelling.
         * 
         * It has the size (nb_bus, nb_bus) (number of active buses)
         * 
         * (new in lightsim2grid 0.9.0, used to be called `get_Sbus` before that)
         * 
         * @return Eigen::Ref<const CplxVect>
         */
        [[nodiscard]] Eigen::Ref<const CplxVect> get_Sbus_solver() const{
            return ac_cache_.inj;
        }

        /**
         * @brief Get the Sbus solver object (DC)
         * 
         * This function allows to retrieve the Sbus passed to the DC solver.
         * 
         * It has the "solver bus id" labelling, which is different from the 
         * "gridmodel" bus labelling.
         * 
         * It has the size (nb_bus, nb_bus) (number of active buses)
         * 
         * (new in lightsim2grid 0.9.0, used to be called `get_dcSbus` before that)
         * 
         * @return Eigen::Ref<const CplxVect>
         */
        [[nodiscard]] Eigen::Ref<const RealVect> get_dcSbus_solver() const{
            return dc_cache_.inj;  // DC power injection is real (active power P)
        }

        /**
         * @brief Get the Ybus gridmodel object (AC powerflow)
         * 
         * This function allows to retrieve the Ybus as seen by the gridmodel.
         * 
         * It may contain empty rows / columns for disconnected buses.
         * 
         * It has the "gridmodel bus id" labelling, which is different from the 
         * "gridmodel" bus labelling.
         * 
         * It has the size (total_bus, total_bus) (number of active buses)
         * 
         * (change in lightsim2grid 0.9.0, same as old function is now `get_Ybus_solver` before that)
         * 
         * @return Eigen::Ref<const CplxVect>
         */
        [[nodiscard]] Eigen::SparseMatrix<cplx_type> get_Ybus() const {
            return _relabel_matrix(ac_cache_.mat, ac_cache_.id_solver_to_me);
        }

        /**
         * @brief Get the Ybus gridmodel object (DC powerflow)
         * 
         * This function allows to retrieve the Ybus (DC) as seen by the gridmodel.
         * 
         * It may contain empty rows / columns for disconnected buses.
         * 
         * It has the "grimodel bus id" labelling, which is different from the 
         * "gridmodel" bus labelling.
         * 
         * It has the size (total_bus, total_bus) (number of active buses)
         * 
         * (change in lightsim2grid 0.9.0, same as old function is now `get_dcYbus_solver` before that)
         * 
         * @return Eigen::Ref<const CplxVect>
         */
        [[nodiscard]] Eigen::SparseMatrix<real_type> get_dcYbus() const {
            return _relabel_matrix(dc_cache_.mat, dc_cache_.id_solver_to_me);
        }

        /**
         * @brief Get the Sbus solver object (AC)
         * 
         * This function allows to retrieve the Sbus as represented by the "gridmodel"
         * 
         * It has the "gridmodel bus id" labelling, which is different from the 
         * "solver" bus labelling.
         * 
         * It has the size (total_bus, total_bus) (number of total buses)
         * 
         * (change in lightsim2grid 0.9.0, same as old function is now `get_Sbus_solver` before that)
         * 
         * @return Eigen::Ref<const CplxVect>
         */
        [[nodiscard]] CplxVect get_Sbus() const {
            return _relabel_vector(ac_cache_.inj, ac_cache_.id_solver_to_me);
        }

        /**
         * @brief Get the Sbus solver object (DC)
         * 
         * This function allows to retrieve the Sbus as represented by the "gridmodel"
         * 
         * It has the "gridmodel bus id" labelling, which is different from the 
         * "solver" bus labelling.
         * 
         * It has the size (total_bus, total_bus) (number of total buses)
         * 
         * (change in lightsim2grid 0.9.0, same as old function is now `get_Sbus_solver` before that)
         * 
         * @return Eigen::Ref<const CplxVect>
         */
        [[nodiscard]] RealVect get_dcSbus() const {
            return _relabel_vector(dc_cache_.inj, dc_cache_.id_solver_to_me);
        }

        /**
         * @brief Get the vector (list) of pv buses, solver labelling
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return Eigen::Ref<const Eigen::VectorXi> 
         */
        [[nodiscard]] const SolverBusIdVect & get_pv_solver() const{
            return _has_ac_cache() ? ac_cache_.bus_pv : dc_cache_.bus_pv;
        }
        /**
         * @brief Get the vector (list) of pv buses, solver labelling
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return Eigen::Ref<const Eigen::VectorXi> 
         */
        [[nodiscard]] Eigen::Ref<const IntVect> get_pv_solver_numpy() const{
            return get_pv_solver().as_eigen();  // was _to_intvect()
        }
        // Same, but for one explicitly-named solver family. The AC and the DC
        // solver each build their own pv / pq split and their own slack weights
        // (they do not share a bus labelling, and either may be one powerflow
        // behind the other), so ask for the one you mean: the family-less
        // accessors above answer for AC when an AC powerflow has run, and only
        // fall back to DC otherwise.
        [[nodiscard]] const SolverBusIdVect & get_ac_pv_solver() const {return ac_cache_.bus_pv;}
        [[nodiscard]] const SolverBusIdVect & get_dc_pv_solver() const {return dc_cache_.bus_pv;}
        [[nodiscard]] Eigen::Ref<const IntVect> get_ac_pv_solver_numpy() const {return ac_cache_.bus_pv.as_eigen();}
        [[nodiscard]] Eigen::Ref<const IntVect> get_dc_pv_solver_numpy() const {return dc_cache_.bus_pv.as_eigen();}

        /**
         * @brief Get the vector (list) of pv buses, gridmodel labelling
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return const Eigen::VectorXi
         */
        [[nodiscard]] GlobalBusIdVect get_pv() const{
            if(_has_ac_cache()) return _relabel_vector2<SolverBusIdVect, GlobalBusIdVect>(ac_cache_.bus_pv, ac_cache_.id_solver_to_me);
            if(dc_cache_.id_solver_to_me.size() > 0) return _relabel_vector2<SolverBusIdVect, GlobalBusIdVect>(dc_cache_.bus_pv, dc_cache_.id_solver_to_me);
            throw std::runtime_error("LSGrid::get_pv: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
        }
        [[nodiscard]] IntVect get_pv_numpy() const{
            return get_pv().as_eigen();  // was _to_intvect()
        }

        /**
         * @brief Get the vector (list) of pq buses, solver labelling
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return Eigen::Ref<const Eigen::VectorXi> 
         */
        [[nodiscard]] const SolverBusIdVect & get_pq_solver() const{
            return _has_ac_cache() ? ac_cache_.bus_pq : dc_cache_.bus_pq;
        }
        /**
         * @brief Get the vector (list) of pq buses, solver labelling
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return Eigen::Ref<const Eigen::VectorXi> 
         */
        [[nodiscard]] const Eigen::Ref<const IntVect> get_pq_solver_numpy() const{
            return get_pq_solver().as_eigen();  // was _to_intvect()
        }
        // per-family variants, see get_ac_pv_solver / get_dc_pv_solver above
        [[nodiscard]] const SolverBusIdVect & get_ac_pq_solver() const {return ac_cache_.bus_pq;}
        [[nodiscard]] const SolverBusIdVect & get_dc_pq_solver() const {return dc_cache_.bus_pq;}
        [[nodiscard]] Eigen::Ref<const IntVect> get_ac_pq_solver_numpy() const {return ac_cache_.bus_pq.as_eigen();}
        [[nodiscard]] Eigen::Ref<const IntVect> get_dc_pq_solver_numpy() const {return dc_cache_.bus_pq.as_eigen();}

        /**
         * @brief Get the vector (list) of pq buses, grimodel labelling
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return const Eigen::VectorXi
         */
        [[nodiscard]] GlobalBusIdVect get_pq() const{
            if(_has_ac_cache()) return _relabel_vector2<SolverBusIdVect, GlobalBusIdVect>(ac_cache_.bus_pq, ac_cache_.id_solver_to_me);
            if(dc_cache_.id_solver_to_me.size() > 0) return _relabel_vector2<SolverBusIdVect, GlobalBusIdVect>(dc_cache_.bus_pq, dc_cache_.id_solver_to_me);
            throw std::runtime_error("LSGrid::get_pq: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
        }
        [[nodiscard]] IntVect get_pq_numpy() const{
            return get_pq().as_eigen();  // was _to_intvect()
        }

        /**
         * @brief Get the ids of the buses that participate to the slack (AC), solver labelling
         * 
         * @return Eigen::Ref<const Eigen::VectorXi> 
         */
        [[nodiscard]] const SolverBusIdVect & get_slack_ids_solver() const{
            return ac_cache_.slack_bus_id_solver;
        }
        /**
         * @brief Get the vector (list) of pq buses, grimodel labelling
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return const Eigen::VectorXi
         */
        [[nodiscard]] Eigen::Ref<const IntVect> get_slack_ids_solver_numpy() const{
            return ac_cache_.slack_bus_id_solver.as_eigen();  // was _to_intvect()
        }

        /**
         * @brief Get the ids of the buses that participate to the slack (AC), gridmodel labelling
         * 
         * @return const Eigen::VectorXi 
         */
        [[nodiscard]] GlobalBusIdVect get_slack_ids() const {
            return _relabel_vector2<SolverBusIdVect, GlobalBusIdVect>(ac_cache_.slack_bus_id_solver, ac_cache_.id_solver_to_me);
        }
        [[nodiscard]] IntVect get_slack_ids_numpy() const {
            return get_slack_ids().as_eigen();  // was _to_intvect()
        }

        /**
         * @brief Get the ids of the buses that participate to the slack (DC), solver labelling
         * 
         * @return const SolverBusIdVect &
         */
        [[nodiscard]] const SolverBusIdVect & get_slack_ids_dc_solver() const{
            return dc_cache_.slack_bus_id_solver;
        }
        /**
         * @brief Get the ids of the buses that participate to the slack (DC), solver labelling
         * 
         * @return Eigen::Ref<const IntVect> 
         */
        [[nodiscard]] Eigen::Ref<const IntVect> get_slack_ids_dc_solver_numpy() const{
            return dc_cache_.slack_bus_id_solver.as_eigen();  // was _to_intvect()
        }

        [[nodiscard]] GlobalBusIdVect get_slack_ids_dc() const{
            return _relabel_vector2<SolverBusIdVect, GlobalBusIdVect>(
                dc_cache_.slack_bus_id_solver,
                dc_cache_.id_solver_to_me);
        }
        /**
         * @brief Get the ids of the buses that participate to the slack (DC), gridmodel labelling
         * 
         * @return const Eigen::VectorXi 
         */
        [[nodiscard]] IntVect get_slack_ids_dc_numpy() const{
            return get_slack_ids_dc().as_eigen();  // was _to_intvect()
        }

        /**
         * @brief Get the slack weights for each buses (solver labelling)
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return Eigen::Ref<const RealVect> 
         */
        [[nodiscard]] Eigen::Ref<const RealVect> get_slack_weights_solver() const{
            return _has_ac_cache() ? ac_cache_.slack_weights : dc_cache_.slack_weights;
        }
        // per-family variants, see get_ac_pv_solver / get_dc_pv_solver above
        [[nodiscard]] Eigen::Ref<const RealVect> get_ac_slack_weights_solver() const {return ac_cache_.slack_weights;}
        [[nodiscard]] Eigen::Ref<const RealVect> get_dc_slack_weights_solver() const {return dc_cache_.slack_weights;}

        /**
         * @brief Get the slack weights for each buses (gridmodel labelling)
         * 
         * valid for AC modeling only, TODO in DC
         * 
         * @return Eigen::Ref<const RealVect> 
         */
        [[nodiscard]] RealVect get_slack_weights() const{
            if(_has_ac_cache()) return _relabel_vector(ac_cache_.slack_weights, ac_cache_.id_solver_to_me);
            if(dc_cache_.id_solver_to_me.size() > 0) return _relabel_vector(dc_cache_.slack_weights, dc_cache_.id_solver_to_me);
            throw std::runtime_error("LSGrid::get_slack_weights: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
        }

        /**
         * @brief Get the (complex) voltage angles for each buses (solver labelling)
         * 
         * @return Eigen::Ref<const CplxVect> 
         */
        [[nodiscard]] Eigen::Ref<const CplxVect> get_V_solver() const{
            return _algo.get_V();
        }

        /**
         * @brief Get the (complex) voltage angles for each buses (grimodel labelling)
         * 
         * @return CplxVect
         */
        [[nodiscard]] CplxVect get_V() const{
            if(ac_cache_.id_solver_to_me.size() > 0) return _relabel_vector(get_V_solver(), ac_cache_.id_solver_to_me);
            if(dc_cache_.id_solver_to_me.size() > 0) return _relabel_vector(get_V_solver(), dc_cache_.id_solver_to_me);
            throw std::runtime_error("LSGrid::get_V: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
        }

        /**
         * @brief Get the (real) voltage angle for each buses of the grid (solver labelling)
         * 
         * @return Eigen::Ref<const RealVect> 
         */
        [[nodiscard]] Eigen::Ref<const RealVect> get_Va_solver() const{
            return _algo.get_Va();
        }

        /**
         * @brief Get the (real) voltage angle for each buses of the grid (grimodel labelling)
         * 
         * @return const RealVect
         */
        [[nodiscard]] RealVect get_Va() const{
            if(ac_cache_.id_solver_to_me.size() > 0) return _relabel_vector(get_Va_solver(), ac_cache_.id_solver_to_me);
            if(dc_cache_.id_solver_to_me.size() > 0) return _relabel_vector(get_Va_solver(), dc_cache_.id_solver_to_me);
            throw std::runtime_error("LSGrid::get_Va: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
        }

        /**
         * @brief Get the (real) voltage magnitude for each buses of the grid (solver labelling)
         * 
         * @return Eigen::Ref<const RealVect> 
         */
        [[nodiscard]] Eigen::Ref<const RealVect> get_Vm_solver() const{
            return _algo.get_Vm();
        }

        /**
         * @brief Get the (real) voltage magnitude for each buses of the grid (grimodel labelling)
         * 
         * @return const RealVect
         */
        [[nodiscard]] RealVect get_Vm() const{
            if(ac_cache_.id_solver_to_me.size() > 0) return _relabel_vector(get_Vm_solver(), ac_cache_.id_solver_to_me);
            if(dc_cache_.id_solver_to_me.size() > 0) return _relabel_vector(get_Vm_solver(), dc_cache_.id_solver_to_me);
            throw std::runtime_error("LSGrid::get_Vm: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
        }

        [[nodiscard]] Eigen::Ref<const Eigen::SparseMatrix<real_type> > get_J_solver() const{
            return _algo.get_J();
        }

        /**
         * @brief Returns the last computed jacobian matrix (solver labelling)
         * 
         * @return Eigen::SparseMatrix<real_type> 
         */
        [[nodiscard]] Eigen::SparseMatrix<real_type> get_J_python_solver() const{
            return _algo.get_J_python();  // This is copied to python
        }

        // Ledger maps of the augmented NR Jacobian, in solver bus numbering
        // (size n_bus, -1 when the bus owns no such row/column). They describe
        // the layout of get_J_solver() and let external batched solvers (e.g.
        // gpusim2grid) rebuild the dS scatter / residual layout without
        // re-deriving it from Ybus. Only valid for Newton-Raphson algorithms
        // after a solve; throw otherwise (via the active algo).
        [[nodiscard]] IntVect get_theta_to_J_col_solver() const { return _algo.get_theta_to_J_col_python(); }
        [[nodiscard]] IntVect get_vm_to_J_col_solver()    const { return _algo.get_vm_to_J_col_python(); }
        [[nodiscard]] IntVect get_q_to_J_col_solver()     const { return _algo.get_q_to_J_col_python(); }
        [[nodiscard]] IntVect get_p_to_J_row_solver()     const { return _algo.get_p_to_J_row_python(); }
        [[nodiscard]] IntVect get_q_to_J_row_solver()     const { return _algo.get_q_to_J_row_python(); }

        // Compact (bus, row/col) registration pair lists -- the row/col
        // counterpart of the *_to_J_col / *_to_J_row maps above, but preserving
        // EVERY registration in order (a bus may appear more than once, or be
        // absent from the bus-keyed map's current value if a later
        // registration shadowed it there -- see NRLedger's "Multiplicity
        // rules"). NRSystem::_residual() itself iterates these, not the
        // bus-keyed maps; external batched solvers must do the same to
        // reproduce every contribution.
        [[nodiscard]] IntVect get_p_buses_solver()     const { return _algo.get_p_buses_python(); }
        [[nodiscard]] IntVect get_p_rows_solver()      const { return _algo.get_p_rows_python(); }
        [[nodiscard]] IntVect get_q_buses_solver()     const { return _algo.get_q_buses_python(); }
        [[nodiscard]] IntVect get_q_rows_solver()      const { return _algo.get_q_rows_python(); }
        [[nodiscard]] IntVect get_theta_buses_solver() const { return _algo.get_theta_buses_python(); }
        [[nodiscard]] IntVect get_theta_cols_solver()  const { return _algo.get_theta_cols_python(); }
        [[nodiscard]] IntVect get_vm_buses_solver()    const { return _algo.get_vm_buses_python(); }
        [[nodiscard]] IntVect get_vm_cols_solver()     const { return _algo.get_vm_cols_python(); }
        // MultiSlack slack_absorbed J column (-1 when distributed slack inactive).
        [[nodiscard]] int     get_slack_col_solver()      const { return _algo.get_slack_col(); }
        // MultiSlack converged slack_absorbed VALUE (pu; 0 when inactive). This
        // is the ground-truth state after convergence -- NOT the 0 initial
        // guess an external solver's own linearized derivation starts from.
        [[nodiscard]] real_type get_slack_absorbed_solver() const { return _algo.get_slack_absorbed(); }
        // VoltageControl (gen / SVC / hvdc station) converged reactive injection per
        // controller (pu), + its (kind: 0=GEN,1=SVC; element id) identity, in
        // controller registration order (empty when the extension is inactive).
        // Ground truth for external solvers deriving their own controller_q.
        [[nodiscard]] RealVect get_controller_q_solver()       const { return _algo.get_controller_q(); }
        [[nodiscard]] IntVect  get_controller_kind_solver()    const { return _algo.get_controller_kind(); }
        [[nodiscard]] IntVect  get_controller_elem_id_solver() const { return _algo.get_controller_elem_id(); }
        // J column of each controller's own Q unknown, controller registration
        // order -- NOT the bus-keyed get_q_to_J_col_solver() (that map only keeps
        // the LAST controller registered at a given bus, see NRLedger::
        // add_q_unknown's own doc). External solvers rebuilding this bordered
        // block (e.g. gpusim2grid) MUST use this whenever two controllers can
        // share a bus, exactly like p_buses()/p_rows() etc. must be used instead
        // of the bus-keyed maps for the base P/Q block.
        [[nodiscard]] IntVect  get_controller_q_col_solver()   const { return _algo.get_controller_q_col(); }
        // 1 for a held controller (set_hold_frozen_regulators), 0 otherwise, in the order
        // of the AC voltage-control plan (that of the get_controller_*_solver above)
        [[nodiscard]] IntVect  get_controller_held_solver() const {
            const VoltageControlSolverData & ctrl = ac_cache_.voltage_control.controllers();
            if(ctrl.held.size() == ctrl.n_controllers()) return ctrl.held;
            return IntVect::Zero(ctrl.n_controllers());
        }

        // ---- reverse-mode differentiation of the last AC powerflow -------------------
        // The gradient of a loss L(V) with respect to this grid's injections and voltage
        // set-points, through the solve ac_pf just made: one transposed solve of its last
        // Jacobian (J^T lambda = xbar, refreshed at the converged V), then lambda read
        // at each input's row -- what BaseBatchSweep does per row, for one solve. With
        // outer loops, the Jacobian is that of their last Newton solve, every decision
        // they took held fixed (see AdjointSolveInfo and docs/differentiable.rst).
        //
        // Nothing is kept by the forward: the algorithm still holds its last system, and
        // these read it. So they need the grid exactly as that solve left it -- an AC
        // Newton-Raphson that converged, and no change since (they throw otherwise).
        using AdjointMat = Eigen::Matrix<real_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

        /// the dimension of the system: the length of one cotangent, and of one lambda
        [[nodiscard]] int dim_J();
        /// where each GRID bus sits in the Jacobian, -1 where it owns no such unknown /
        /// equation: the columns are where a cotangent of that bus goes in xbar, the rows
        /// where its injection gradient is read out of lambda
        [[nodiscard]] IntVect get_theta_col_of_bus();
        [[nodiscard]] IntVect get_vm_col_of_bus();
        [[nodiscard]] IntVect get_p_row_of_bus();
        [[nodiscard]] IntVect get_q_row_of_bus();
        /// solve J^T lambda = xbar; `xbar` is (k, dim_J), k cotangents (1 for the gradient
        /// of a scalar loss). The multipliers of the identity rows (a bus pinned PV) are 0.
        AdjointMat solve_JT(const Eigen::Ref<const AdjointMat> & xbar);
        /// the indirect half of the gen_v gradient, one entry per generator, already
        /// weighted by get_gen_v_share (see BaseBatchSweep::gen_v_indirect_grad)
        RealVect gen_v_indirect_grad(const Eigen::Ref<const RealVect> & lambda);
        /// what the gen_p gradient owes beyond lambda at the P row (a unit an outer loop
        /// froze at a limit of its capability curve, one the distributed slack holds at a
        /// bound), one entry per generator (see BaseBatchSweep::gen_p_indirect_grad)
        RealVect gen_p_indirect_grad(const Eigen::Ref<const RealVect> & lambda);
        /// the same for the loads' / static generators' target P: a unit the distributed slack
        /// holds at a bound, whose target reaches nothing, takes its P row back off; one entry
        /// per load / static generator (see BaseBatchSweep::load_p_indirect_grad)
        RealVect load_p_indirect_grad(const Eigen::Ref<const RealVect> & lambda) {
            return _p_terms_indirect_grad(lambda, true, "load_p_indirect_grad");
        }
        RealVect sgen_p_indirect_grad(const Eigen::Ref<const RealVect> & lambda) {
            return _p_terms_indirect_grad(lambda, false, "sgen_p_indirect_grad");
        }
        /// the GRID bus whose magnitude each generator's set-point fixes, -1 where it fixes
        /// none (see BaseBatchSweep::get_gen_v_target_bus)
        [[nodiscard]] IntVect get_gen_v_target_bus();
        /// the share of that derivative each generator carries in this solve, 0 where its
        /// set-point reaches nothing (see BaseBatchSweep::get_gen_v_share_rows): what the
        /// DIRECT half of its gradient is weighted by
        [[nodiscard]] RealVect get_gen_v_share();

        /// The derivatives of k outputs with respect to every generator's target P (per MW) and
        /// voltage set-point (per pu), (k, nb_gen) each: what solve_JT, the *_indirect_grad and
        /// the direct half of gen_v assemble, for all k at once, in one block of transposed
        /// solves. Row r of `grad_V` (k_v, nb_bus), GRID buses, is d(output r)/dV in the
        /// dL/dRe V + i dL/dIm V convention; row r of `xbar` (k_x, dim_J, may be empty) is a
        /// cotangent already in the Jacobian's columns (one with no direct gen_v term, e.g. the
        /// slack column's unit vector). The k_v rows come first, then the k_x ones.
        using AdjointCplxMat = Eigen::Matrix<cplx_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
        std::tuple<AdjointMat, AdjointMat> sensitivities_JT(const Eigen::Ref<const AdjointCplxMat> & grad_V,
                                                            const Eigen::Ref<const AdjointMat> & xbar);
        /// the transformers the last AC powerflow's outer loops left at another tap than the
        /// grid's, and the pi block (y11, y12, y21, y22, pu) they have there: what its flows are
        /// computed with (empty without outer loops, or when no loop moved a tap)
        [[nodiscard]] std::tuple<IntVect, Eigen::Matrix<cplx_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> >
        get_outer_trafo_admittances() const;

        [[nodiscard]] real_type get_computation_time() const{ return _algo.get_computation_time();}
        [[nodiscard]] real_type get_dc_computation_time() const{ return _dc_algo.get_computation_time();}

        // part dedicated to grid2op backend, optimized for grid2op data representation (for speed)
        // this is not recommended to use it outside of its intended usage within grid2op !
        void update_gens_p(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                           const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values);
        void update_sgens_p(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                           const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values);
        void update_gens_v(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                           const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values);
        void update_loads_p(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                            const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values);
        void update_loads_q(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                            const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values);
        /**
         * Update the topology based on the topology vector id.
         *
         * The new_values are given in LocalBusId (-1, 1, 2 etc.) and not in
         * SolverBusId nor GridModelBusId
         */
        void update_topo(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                         const Eigen::Ref<const Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> > & new_values);

        // ---- detailed topology: the switches, projected onto the elements --------
        /**
         * Put every element where the switches say: for each substation, label the
         * components of its closed-switch graph (SubstationTopology::label) and move
         * each terminal onto its component's bus -- or off, when that component is
         * not a bus. Goes through the same mutators as everything else
         * (set_terminal / set_terminals), so the per-bus counts and the change flags
         * follow, and a terminal already where it should be costs nothing.
         *
         * The direct mutators (deactivate_*, change_bus_*, update_topo, ...) stay
         * usable on a grid with a detailed topology, see get_substation_topology_kind
         * for what they do to the switches. This projects all the NODE_BREAKER
         * substations; set_switch_open / update_switches only the ones whose switches
         * moved.
         */
        void project_switches();
        /**
         * Whether a projection leaves a line or a transformer whose two ends come out on the same
         * bus disconnected (at both ends, its switches untouched), as OpenLoadFlow discards such a
         * branch. It is a property of the buses, which only a projection knows: applied there, the
         * branch is back as soon as its ends are separated. Set by init_from_pypowsybl with its
         * `olf_rules`; read by the projections only, the next one applies a change.
         */
        void set_projection_discards_same_bus_branches(bool value) noexcept {projection_discards_same_bus_branches_ = value;}
        [[nodiscard]] bool get_projection_discards_same_bus_branches() const noexcept {return projection_discards_same_bus_branches_;}
        /**
         * Whether a projection ends with `consider_only_main_component(false)`. A grid whose loader
         * did that clean-up needs it: the switches know nothing of it, and would connect again what
         * it cut off. Set by init_from_pypowsybl with its `only_main_component`, BEFORE the first
         * clean-up: from then on the substations where a clean-up cuts something off are
         * remembered, and projected with the ones whose switches moved. That is what brings an
         * element back when the switch that isolated it, in another substation, is closed again.
         */
        void set_projection_keeps_main_component(bool value) {
            projection_keeps_main_component_ = value;
            if(!value) cut_off_subs_.clear();
        }
        [[nodiscard]] bool get_projection_keeps_main_component() const noexcept {return projection_keeps_main_component_;}
        /**
         * What the next projection starts from besides the switches and the elements: part of the
         * state of the grid, what tells apart two grids whose elements and switches are the same.
         *
         * The terminals that do not follow switches and that a projection put off, with the other
         * end of their branch or outside the main component: a projection puts them back.
         */
        [[nodiscard]] std::vector<std::pair<TerminalKind, int> > get_terminals_held_off() const {
            std::vector<std::pair<TerminalKind, int> > res;
            for(const TerminalKey & key : held_off_) res.emplace_back(static_cast<TerminalKind>(key.first), key.second);
            return res;
        }
        /// the HVDC lines whose angle droop a projection switched off with one of their stations, and
        /// switches on again with it
        [[nodiscard]] std::vector<int> get_droops_suspended() const {
            std::vector<int> res;
            for(const TerminalKey & key : suspended_) res.push_back(key.second);
            return res;
        }
        /// the substations where the main-component clean-up cut something off (see
        /// set_projection_keeps_main_component), projected again with any other
        [[nodiscard]] const std::vector<int> & get_substations_cut_off() const noexcept {return cut_off_subs_;}
        /// the angle reference before its bus left the grid (-1: none) and whether the user had
        /// chosen it: a projection goes back to it with that bus
        [[nodiscard]] std::pair<int, bool> get_angle_ref_bus_displaced() const noexcept {
            return std::make_pair(displaced_angle_ref_bus_, displaced_angle_ref_by_user_);
        }
        /**
         * What says on which bus the elements of a substation are, see TopologyKind.
         *
         * NODE_BREAKER: its switches. Every substation declared with nodes starts so. Disconnecting
         * an element opens its own breakers (SubstationTopology::own_breakers; those of both ends for
         * a line or a transformer taken as a whole) and reconnecting it closes them, the substation
         * being projected as for any switch change.
         *
         * BUS_BREAKER: the elements. Any other bus action takes the substation there, its elements
         * staying where they are: an action that names a bus the switches do not give, and the
         * disconnection or reconnection of an element without a breaker of its own. Its switches are
         * then ignored, and a switch action is refused there unless it sets them all, which makes it
         * NODE_BREAKER again.
         */
        [[nodiscard]] TopologyKind get_substation_topology_kind(int sub_id) const;
        /// NODE_BREAKER: back to the switches as they are, the bus actions made on that substation
        /// dropped. BUS_BREAKER: off them, no element moving.
        void set_substation_topology_kind(int sub_id, TopologyKind kind);
        /// take every substation off its switches, for a caller that works on buses only on a copy of its own
        void detach_switches();
        /// where a terminal is: its substation and its node there (-1: not told), its bus (-1: it
        /// is disconnected)
        struct TerminalPlace {
            int sub_id;
            int node;
            int bus;
        };
        [[nodiscard]] TerminalPlace get_terminal_place(TerminalKind kind, int el_id) const {
            const TerminalState term = _terminal_state(kind, el_id);
            return TerminalPlace{term.sub_id, term.node, term.on ? term.bus.cast_int() : GenericContainer::_deactivated_bus_id};
        }
        /// the breakers (grid-wide ids) disconnecting this terminal opens, see SubstationTopology::own_breakers
        [[nodiscard]] std::vector<int> get_own_breakers(TerminalKind kind, int el_id);
        /**
         * Several bus actions as ONE action on the switches: what they mean for the substations is
         * worked out at commit(), from what was asked of every terminal. A substation where one of
         * them names a bus is then taken off its switches once, with the disconnections made there.
         *
         * `use_breakers` false: nothing is translated into switches, the elements must end exactly
         * where they were put. Not committed (an exception), it ends that way too. An inner scope
         * joins the outer one.
         */
        class LS2G_API BusActionScope
        {
            public:
                BusActionScope(LSGrid & grid, bool use_breakers);
                ~BusActionScope() noexcept;
                BusActionScope(const BusActionScope &) = delete;
                BusActionScope & operator=(const BusActionScope &) = delete;
                void commit();
            private:
                LSGrid & grid_;
                const bool use_breakers_;
                bool done_ = false;
        };
        /**
         * Open (`open == true`) or close one switch, by grid-wide id, and project
         * its substation. Returns whether the switch actually moved. Throws on an
         * internal connection (always closed), a bad id, a substation that is
         * BUS_BREAKER (unless this is its only switch), or a position that makes
         * more buses than the substation's capacity holds (a hand-built grid: the
         * loader sizes for the maximum), leaving the grid as it was.
         */
        bool set_switch_open(int switch_id, bool open);
        /**
         * The bulk form, in the style of update_topo: both arrays have one entry
         * per switch (grid-wide ids); where `has_changed` is true, the switch takes
         * the position in `new_open` (true = open). Substations with a switch that
         * actually moved are projected, once each, afterwards. All or nothing. A
         * BUS_BREAKER substation takes all of its switches or none.
         */
        void update_switches(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                             const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & new_open);
        /**
         * The bus each terminal would get with these switch positions (same arrays as
         * update_switches), the grid being left as it is: every terminal of the
         * substations with an entry in `has_changed`, moved or not, and the far end of
         * their branches. The rules between the two ends of a branch are applied (synched
         * ends, set_projection_discards_same_bus_branches). The main-component clean-up of
         * set_projection_keeps_main_component is not: it depends on the whole grid.
         */
        [[nodiscard]] std::vector<TerminalTarget> preview_switches(
            const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
            const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & new_open) const;
        /// what update_switches takes: which switches are given, and their position (true: open)
        using SwitchArray = Eigen::Array<bool, Eigen::Dynamic, 1>;
        /**
         * The way back from preview_switches: positions of the switches that put these terminals on
         * these buses (TerminalTarget::local_bus, or -1: disconnected; its `sub_id` is not read), the
         * grid being left as it is. The arrays are the ones update_switches takes.
         *
         * Concerned: the substations of these terminals, and `sub_ids`. Their other terminals stay
         * where they are: on the bus their switches give them (whatever the other end of their branch
         * or the main component does), or on their own in a BUS_BREAKER substation, all the switches of
         * which are then given: it goes back to NODE_BREAKER with the buses it has.
         *
         * A bus is a group of terminals here: the switches number it, not the caller (see
         * SubstationTopology::label). `operable` is false for the switches that must not move (one
         * entry per switch, empty: they all can). See find_switch_positions for what is minimal, and
         * when it throws.
         */
        [[nodiscard]] std::pair<SwitchArray, SwitchArray> switches_from_buses(
            const std::vector<TerminalTarget> & targets,
            const std::vector<int> & sub_ids = std::vector<int>(),
            const std::vector<bool> & operable = std::vector<bool>()) const;
        void update_storages_p(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                               const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values);

        void set_load_pos_topo_vect(const Eigen::Ref<const IntVect> & load_pos_topo_vect)
        {
            loads_.set_pos_topo_vect(load_pos_topo_vect);
        }
        void set_gen_pos_topo_vect(const Eigen::Ref<const IntVect> & gen_pos_topo_vect)
        {
            generators_.set_pos_topo_vect(gen_pos_topo_vect);
        }
        void set_storage_pos_topo_vect(const Eigen::Ref<const IntVect> & sto_pos_topo_vect)
        {
            storages_.set_pos_topo_vect(sto_pos_topo_vect);
        }
        void set_line_pos1_topo_vect(const Eigen::Ref<const IntVect> & line_or_pos_topo_vect)
        {
            powerlines_.set_pos_topo_vect_side_1(line_or_pos_topo_vect);
        }
        void set_line_pos2_topo_vect(const Eigen::Ref<const IntVect> & line_ex_pos_topo_vect)
        {
            powerlines_.set_pos_topo_vect_side_2(line_ex_pos_topo_vect);
        }
        void set_trafo_pos1_topo_vect(const Eigen::Ref<const IntVect> & trafo_hv_pos_topo_vect)
        {
            trafos_.set_pos_topo_vect_side_1(trafo_hv_pos_topo_vect);
        }
        void set_trafo_pos2_topo_vect(const Eigen::Ref<const IntVect> & trafo_lv_pos_topo_vect)
        {
            trafos_.set_pos_topo_vect_side_2(trafo_lv_pos_topo_vect);
        }

        // (a node id of the detailed topology is local to a substation, so the
        // terminal lists follow the substation ids too: see _on_terminal_layout_changed)
        void set_load_to_subid(const Eigen::Ref<const IntVect> & load_to_subid)
        {
            loads_.set_subid(load_to_subid);
            _on_terminal_layout_changed();
        }
        void set_gen_to_subid(const Eigen::Ref<const IntVect> & gen_to_subid)
        {
            generators_.set_subid(gen_to_subid);
            _on_terminal_layout_changed();
        }
        void set_storage_to_subid(const Eigen::Ref<const IntVect> & storage_to_subid)
        {
            storages_.set_subid(storage_to_subid);
            _on_terminal_layout_changed();
        }
        void set_shunt_to_subid(const Eigen::Ref<const IntVect> & shunt_to_subid)
        {
            shunts_.set_subid(shunt_to_subid);
            _on_terminal_layout_changed();
        }
        void set_sgen_to_subid(const Eigen::Ref<const IntVect> & sgen_to_subid)
        {
            sgens_.set_subid(sgen_to_subid);
            _on_terminal_layout_changed();
        }
        void set_svc_to_subid(const Eigen::Ref<const IntVect> & svc_to_subid)
        {
            svcs_.set_subid(svc_to_subid);
            _on_terminal_layout_changed();
        }
        void set_line_to_sub1_id(const Eigen::Ref<const IntVect> & line_or_to_subid)
        {
            powerlines_.set_subid_side_1(line_or_to_subid);
            _on_terminal_layout_changed();
        }
        void set_line_to_sub2_id(const Eigen::Ref<const IntVect> & line_ex_to_subid)
        {
            powerlines_.set_subid_side_2(line_ex_to_subid);
            _on_terminal_layout_changed();
        }
        void set_trafo_to_sub1_id(const Eigen::Ref<const IntVect> & trafo_hv_to_subid)
        {
            trafos_.set_subid_side_1(trafo_hv_to_subid);
            _on_terminal_layout_changed();
        }
        void set_trafo_to_sub2_id(const Eigen::Ref<const IntVect> & trafo_lv_to_subid)
        {
            trafos_.set_subid_side_2(trafo_lv_to_subid);
            _on_terminal_layout_changed();
        }
        // An HVDC line's sides are its converter stations: these set the stations' substations.
        void set_dcline_to_sub1_id(const Eigen::Ref<const IntVect> & station1_to_subid)
        {
            hvdc_lines_.set_subid_side_1(station1_to_subid);
            _on_terminal_layout_changed();
        }
        void set_dcline_to_sub2_id(const Eigen::Ref<const IntVect> & station2_to_subid)
        {
            hvdc_lines_.set_subid_side_2(station2_to_subid);
            _on_terminal_layout_changed();
        }

        // ---- detailed topology: which node each terminal stands on ------------
        // Node ids are LOCAL to the terminal's substation (set_*_to_subid above),
        // -1 for a terminal the detailed topology does not describe. See
        // OneSideContainer::set_node_id. Each setter refreshes the per-substation
        // terminal lists when the grid has a detailed topology (cheap, and the
        // loader calls these a dozen times at most).
        void set_load_to_node_id(const Eigen::Ref<const IntVect> & node_id)
        {
            loads_.set_node_id(node_id);
            _on_terminal_layout_changed();
        }
        void set_gen_to_node_id(const Eigen::Ref<const IntVect> & node_id)
        {
            generators_.set_node_id(node_id);
            _on_terminal_layout_changed();
        }
        void set_sgen_to_node_id(const Eigen::Ref<const IntVect> & node_id)
        {
            sgens_.set_node_id(node_id);
            _on_terminal_layout_changed();
        }
        void set_storage_to_node_id(const Eigen::Ref<const IntVect> & node_id)
        {
            storages_.set_node_id(node_id);
            _on_terminal_layout_changed();
        }
        void set_shunt_to_node_id(const Eigen::Ref<const IntVect> & node_id)
        {
            shunts_.set_node_id(node_id);
            _on_terminal_layout_changed();
        }
        void set_svc_to_node_id(const Eigen::Ref<const IntVect> & node_id)
        {
            svcs_.set_node_id(node_id);
            _on_terminal_layout_changed();
        }
        void set_line_to_node1_id(const Eigen::Ref<const IntVect> & node_id)
        {
            powerlines_.set_node_id_side_1(node_id);
            _on_terminal_layout_changed();
        }
        void set_line_to_node2_id(const Eigen::Ref<const IntVect> & node_id)
        {
            powerlines_.set_node_id_side_2(node_id);
            _on_terminal_layout_changed();
        }
        void set_trafo_to_node1_id(const Eigen::Ref<const IntVect> & node_id)
        {
            trafos_.set_node_id_side_1(node_id);
            _on_terminal_layout_changed();
        }
        void set_trafo_to_node2_id(const Eigen::Ref<const IntVect> & node_id)
        {
            trafos_.set_node_id_side_2(node_id);
            _on_terminal_layout_changed();
        }
        void set_dcline_to_node1_id(const Eigen::Ref<const IntVect> & node_id)
        {
            hvdc_lines_.set_node_id_side_1(node_id);
            _on_terminal_layout_changed();
        }
        void set_dcline_to_node2_id(const Eigen::Ref<const IntVect> & node_id)
        {
            hvdc_lines_.set_node_id_side_2(node_id);
            _on_terminal_layout_changed();
        }

        /**
         * Declare the detailed topology (the node-breaker view) of every substation
         * at once, from flat arrays: `nb_nodes_per_sub` has one entry per substation;
         * each busbar section is (`bbs_sub`, `bbs_node`) and each switch is (`sw_sub`,
         * `sw_node1`, `sw_node2`, `sw_kind`, `sw_open`, `sw_retained`, and `sw_fictitious`,
         * empty when none is), node ids LOCAL to their substation. Both `bbs_sub` and `sw_sub` must be sorted (non-
         * decreasing): the position of a switch / busbar section in these arrays is
         * then its grid-wide id, which is what `get_switches()`, `set_switch_names`,
         * ... speak.
         *
         * Declares only. Which bus each element ends up on is a separate step (the
         * projection of the switch positions onto the elements). The terminal lists
         * are rebuilt from the node ids already set on the elements, if any.
         */
        void init_detailed_topology(const Eigen::Ref<const IntVect> & nb_nodes_per_sub,
                                    const Eigen::Ref<const IntVect> & bbs_sub,
                                    const Eigen::Ref<const IntVect> & bbs_node,
                                    const Eigen::Ref<const IntVect> & sw_sub,
                                    const Eigen::Ref<const IntVect> & sw_node1,
                                    const Eigen::Ref<const IntVect> & sw_node2,
                                    const std::vector<int> & sw_kind,
                                    const std::vector<bool> & sw_open,
                                    const std::vector<bool> & sw_retained,
                                    const std::vector<bool> & sw_fictitious = std::vector<bool>());
        [[nodiscard]] bool has_detailed_topology() const { return substations_.has_detailed_topology(); }
        void set_switch_names(const std::vector<std::string> & names) { substations_.set_switch_names(names); }
        void set_busbar_section_names(const std::vector<std::string> & names) { substations_.set_busbar_section_names(names); }
        [[nodiscard]] SwitchContainer get_switches() const { return substations_.get_switches(); }
        [[nodiscard]] BusbarSectionContainer get_busbar_sections() const { return substations_.get_busbar_sections(); }
        [[nodiscard]] const SubstationTopology & get_substation_topology(int sub_id) const { return substations_.topology(sub_id); }
        /// the grid bus of every node of the detailed topology, by grid-wide node
        /// id (-1: in no valid component); see SubstationContainer::get_node_bus
        [[nodiscard]] IntVect get_node_bus() const { return substations_.get_node_bus(); }

        void set_n_sub(int n_sub)
        {
            n_sub_ = n_sub;
        }
        int get_n_sub() const
        {
            return n_sub_;
        }
        void set_max_nb_bus_per_sub(int max_nb_bus_per_sub)
        {
            if(substations_.nb_bus() !=  static_cast<unsigned int>(n_sub_ * max_nb_bus_per_sub)){
                std::ostringstream exc_;
                exc_ << "LSGrid::set_max_nb_bus_per_sub: ";
                exc_ << "your model counts ";
                exc_ << substations_.nb_bus()  << " buses according to `substations_.nb_bus()` but ";
                exc_ << n_sub_ * max_nb_bus_per_sub << " according to n_sub_ * max_nb_bus_per_sub (the value given).";
                exc_ << "Both should match: either reinit it with another call to `init_bus` or set properly the number of ";
                exc_ << "substations / buses per substations with `set_n_sub` / `set_max_nb_bus_per_sub`";
                throw std::runtime_error(exc_.str());
            }
            max_nb_bus_per_sub_ = max_nb_bus_per_sub;
        }
        [[nodiscard]] int get_max_nb_bus_per_sub() const { return max_nb_bus_per_sub_;}

        /**
         * Relevant kwargs the grid was built with (eg by `init_from_pypowsybl`), as a
         * string->string map (eg {"sort_index": "True", "buses_for_sub": "False"}).
         * Empty for a grid not built that way (eg pandapower/powermodels), or a
         * default-constructed one. Set by the Python-side converter, never read by any
         * C++ logic itself -- purely a way for downstream Python consumers (eg a
         * pypowsybl-shaped result view) to recover conversion-time settings that are
         * otherwise plain Python arguments lost after `init()` returns.
         */
        [[nodiscard]] const std::map<std::string, std::string> & get_init_kwargs() const { return init_kwargs_;}
        void set_init_kwargs(const std::map<std::string, std::string> & init_kwargs) { init_kwargs_ = init_kwargs;}

        /**
         * Fused-bus lookup, size `total_bus()` (empty if unset / not built with bus
         * fusion). For each ls bus id, gives the ls bus id of the "representative" bus
         * it was merged into by `fuse_zero_impedance_branches` (identity for a bus not
         * involved in any fusion). Set by the Python-side converter (`init_from_pypowsybl`,
         * see `_from_pypowsybl.py`); never read by any C++ powerflow logic -- purely so a
         * downstream Python consumer (eg `LightsimResultNetwork`) can recover the voltage
         * of a bus whose own lightsim bus ended up with no elements (and so disconnected)
         * after fusion, by redirecting to its representative, which carries the real
         * solved voltage.
         */
        [[nodiscard]] const IntVect & get_bus_fusion_rep() const { return _bus_fusion_rep;}
        void set_bus_fusion_rep(const Eigen::Ref<const IntVect> & bus_fusion_rep){
            if(bus_fusion_rep.size() != 0 && static_cast<size_t>(bus_fusion_rep.size()) != total_bus()){
                std::ostringstream exc_;
                exc_ << "LSGrid::set_bus_fusion_rep: the provided vector has size ";
                exc_ << bus_fusion_rep.size() << " but this grid counts " << total_bus() << " buses.";
                throw std::runtime_error(exc_.str());
            }
            _bus_fusion_rep = bus_fusion_rep;
        }

        void fillSbus_other(Eigen::Ref<CplxVect> res, bool ac, const SolverBusIdVect& id_me_to_solver){
            fillSbus_me(res, ac, id_me_to_solver);
        }

        /**
        computes Ybus_ and Sbus_. It has different flags to have more control on the purpose for this "computation"
        is_ac indicates if you want to perform and AC powerflow or a DC powerflow and reset_solver indicates
        if you will perform a powerflow after it or not. (usually put ``true`` here).

        /**
         * Build (or re-stamp) this grid's OWN solver-side cache for the AC family,
         * and hand the result to this grid's own algorithm.
         *
         * The cache is not a parameter: there is exactly one AC cache this can mean
         * (`ac_cache_`), and this entry point is defined by the fact that `_algo` is
         * about to solve what it produces. It therefore does the two things that only
         * make sense for our own solve, around the shared build:
         *   - it decides whether the previous build may be re-stamped rather than
         *     rebuilt (the reuse policy: `allow_ac_cache_reuse`, the change flags);
         *   - it resets / re-configures `_algo` to match what was rebuilt.
         *
         * To build a system out of this grid into a cache YOU own -- which is what the
         * batch algorithms do -- call `build_solver_input` instead. That is a
         * genuinely different operation, not this one with a flag: see there.
         *
         * `init_pv_vm_targets`: when true (every real powerflow), voltage-controlled
         * elements with no droop/slope (generators, HVDC converters, zero-slope SVCs
         * -- see SvcContainer::set_vm) have the proposed voltage MAGNITUDE at their
         * regulated bus snapped to their own target, a reasonable NR-initialization
         * heuristic. `check_solution` passes false: it is testing a caller-supplied
         * (eg OLF's) voltage as-is, and silently overwriting it there defeats the
         * whole point of the check -- even a tiny, physically-correct gap between
         * that voltage and the local target (the regulator doing its job) can look
         * like a large spurious power mismatch at a strongly-meshed bus.
         */
        CplxVect pre_process_solver(const Eigen::Ref<const CplxVect> & Vinit,
                                    const AlgoControl & solver_control,
                                    bool init_pv_vm_targets = true);

        /// DC counterpart: builds `dc_cache_` (real Bbus / Pbus) for `_dc_algo`, no
        /// `init_pv_vm_targets` (always on).
        CplxVect pre_process_dc_solver(const Eigen::Ref<const CplxVect> & Vinit,
                                       const AlgoControl & solver_control);

        /**
         * Build a complete AC solver input out of this grid, into a cache the CALLER
         * owns, to be solved by the CALLER's own algorithm. This is what the batch
         * algorithms (BaseBatchSolverSynch, working on a private copy of the grid) use.
         *
         * Not `pre_process_solver` with a different cache -- a different operation:
         *
         *  - It never re-stamps. `solver_control` and this grid's change flags all
         *    describe THIS grid; none of them says anything
         *    about what is in `out`. So `out` is always rebuilt from scratch. (Free in
         *    practice: a caller handing over its own cache asks for a full rebuild
         *    anyway -- but that is now a property of this function, not a courtesy of
         *    the caller.)
         *  - It leaves `_algo` / `_dc_algo` alone. They are this grid's, they hold a
         *    factorization of this grid's own cache, and they will not run on `out`.
         *  - It PUBLISHES the bus labelling and the pv-pq split into this grid's own
         *    cache, then retires it. The NR extensions (MultiSlack, VoltageControl,
         *    Hvdc) do not read the cache they were handed: they call back into the
         *    grid through `lsgrid_ptr` (get_ac_voltage_control_plan,
         *    fill_hvdc_droop_solver_data, fill_voltage_control_solver_data -- that
         *    last one needs `bus_pq`). During the caller's solve those must answer in
         *    the caller's labelling, or remote voltage control is silently dropped.
         *    See the publication step at the end of `_build_foreign_cache`.
         *
         * `runs_outer_loops`: whether the CALLER's algorithm runs outer loops
         * (BaseAlgo::supports_outer_loops), for who the plan holds for them (see
         * _holds_svc_monitors): this grid's own algorithm says nothing about it.
         *
         * `slack_slots_me`: gridmodel buses appended to the slack list (after the units'),
         * each holding a slot in the active power balancing's column with a weight of 0:
         * where the caller moves a unit that can join (a batch's topological action), so
         * that it can give the unit its weight there by value. Each must be in the
         * labelling (a bus of the grid, or of `extra_buses_me`).
         *
         * Throws if handed this grid's own cache -- that is `pre_process_solver`.
         */
        CplxVect build_solver_input(const Eigen::Ref<const CplxVect> & Vinit,
                                    AcSolverCache & out,
                                    const AlgoControl & solver_control,
                                    const std::vector<int> * extra_buses_me = nullptr,
                                    bool runs_outer_loops = false,
                                    const std::vector<int> * slack_slots_me = nullptr);

        /// DC counterpart of `build_solver_input`: real Bbus / Pbus into `out`.
        CplxVect build_dc_solver_input(const Eigen::Ref<const CplxVect> & Vinit,
                                       DcSolverCache & out,
                                       const AlgoControl & solver_control,
                                       const std::vector<int> * extra_buses_me = nullptr);

        //for FDPF
        void fillBp_Bpp(Eigen::SparseMatrix<real_type> & Bp, 
                        Eigen::SparseMatrix<real_type> & Bpp, 
                        FDPFMethod xb_or_bx) const;
        void init_fdpf_coeffs(){
            powerlines_.init_fdpf_coeffs();
            trafos_.init_fdpf_coeffs();
        }
        void fillBf_for_PTDF(Eigen::SparseMatrix<real_type> & Bf, bool transpose=false) const;

        Eigen::SparseMatrix<real_type> debug_get_Bp_python(FDPFMethod xb_or_bx){
            Eigen::SparseMatrix<real_type> Bp;
            Eigen::SparseMatrix<real_type> Bpp;
            init_fdpf_coeffs();
            fillBp_Bpp(Bp, Bpp, xb_or_bx);
            return Bp;
        }
        Eigen::SparseMatrix<real_type> debug_get_Bpp_python(FDPFMethod xb_or_bx){
            Eigen::SparseMatrix<real_type> Bp;
            Eigen::SparseMatrix<real_type> Bpp;
            init_fdpf_coeffs();
            fillBp_Bpp(Bp, Bpp, xb_or_bx);
            return Bpp;
        }

    protected:
        // Set both _ls_to_orig and _orig_to_ls.
        //
        // NOT noexcept (it used to be declared so, wrongly): it assigns one Eigen
        // vector and allocates another, either of which throws std::bad_alloc on
        // failure -- and a throw out of a noexcept function is not an error the
        // caller can handle, it is an immediate std::terminate(). Nothing needs the
        // guarantee (the only callers are the copy constructor and set_ls_to_orig,
        // neither of them noexcept), so the honest declaration is the plain one.
        //
        // It indexes _orig_to_ls with the *values* of `ls_to_orig`: only ever call
        // it on a vector check_ls_to_orig_values() has already accepted, as
        // set_ls_to_orig does.
        void set_ls_to_orig_internal(const Eigen::Ref<const IntVect> & ls_to_orig);
        // throws std::out_of_range unless every entry is -1 or a sane, non-negative
        // original-grid bus id -- see the definition in LSGrid.cpp for why.
        static void check_ls_to_orig_values(const Eigen::Ref<const IntVect> & ls_to_orig);

        // init the Ybus matrix (its size, it is filled up elsewhere) and also the 
        // converter from "my bus id" to the "solver bus id" (id_me_to_solver and id_solver_to_me)
        void init_Ybus(Eigen::SparseMatrix<cplx_type> & Ybus,
                       int nb_bus_solver);
        void init_Bbus(Eigen::SparseMatrix<real_type> & Bbus,
                       int nb_bus_solver);  // DC: real admittance matrix
        // `keep_also`: gridmodel buses to keep in the solved system although no element
        // stands on them (a batch sweep whose rows move elements onto them, see
        // ScenarioSweep::set_topo_actions). Nullptr, the default, keeps the non-empty
        // buses only. Such a bus has an all-zero row and column in the matrix: the
        // caller masks it wherever it is unused.
        void init_converter_bus_id(SolverBusIdVect& id_me_to_solver,
                                   GlobalBusIdVect& id_solver_to_me,
                                   const std::vector<int> * keep_also = nullptr);

        // the slack bus list (slack_ids), grid labelling: angle_ref_bus first, then the buses of
        // the connected units that can join (generators, storage units, loads, static
        // generators, in that order), each once: their slots in the active power balancing.
        // angle_ref_bus must be valid (_resolve_angle_ref_bus).
        [[nodiscard]] GlobalBusIdVect _slack_bus_id_me() const;
        // keep angle_ref_bus if its bus is connected, else choose it by the rule (the user's
        // choice is then forgotten)
        void _resolve_angle_ref_bus();
        // the selection rule (see choose_angle_ref_bus) among the connected buses of
        // `bus_in_main` (one entry per grid bus; null: the largest component); -1 when no bus is
        // connected there
        [[nodiscard]] int _angle_ref_rule(const std::vector<bool> * bus_in_main) const;
        // the connected components of the grid's buses: `comp`, one id per grid bus (a bus
        // nothing is connected to is a component of its own), numbered in the order they are
        // reached from `first` (when >= 0) then from the buses in id order. Returns the main
        // one: the largest by its connected buses (an empty bus counts for none), as
        // OpenLoadFlow's (on a tie, the one numbered first). Needs the bus counts
        // (_ensure_bus_counts).
        int _bus_components(std::vector<int> & comp, int first) const;
        // the same for any graph: its edges (both ways) and which buses are connected
        static int _components(const std::vector<Eigen::Triplet<real_type> > & tripletList, const std::vector<bool> & connected,
                               std::vector<int> & comp, int first);
        // the reference moves to `bus` because its own left the grid. With a detailed topology the
        // previous choice is remembered, for _restore_angle_ref to put it back with its bus
        void _displace_angle_ref(int bus);
        void _check_angle_ref_bus(const char * where, int bus_id) const;
        // that bus from now on, whatever was chosen before
        void _choose_angle_ref_bus(int bus_id, bool by_user);
        void _move_angle_ref(int bus_id, bool by_user);
        // the reference to the bus its element is on now (see set_angle_ref_element)
        void _refresh_angle_ref_element();
        // the busbar sections (grid-wide ids) on that bus
        [[nodiscard]] std::vector<int> _sections_on(int bus) const;
        void _restore_angle_ref();
        void _forget_displaced_angle_ref() noexcept {
            displaced_angle_ref_bus_ = -1;
            displaced_angle_ref_by_user_ = false;
        }
        // the raw (un-normalised) slack weight per solver bus, every participant of the four
        // families summed; `gen_off` / `storage_off` / `load_off` / `sgen_off` (nullable) take
        // units out as if disconnected, `gen_weights` / `storage_weights` (nullable) give some
        // theirs
        [[nodiscard]] RealVect _raw_slack_weights_solver(size_t nb_bus_solver,
                                                         const SolverBusIdVect & id_me_to_solver,
                                                         const std::vector<bool> * gen_off,
                                                         const std::vector<bool> * storage_off = nullptr,
                                                         const SlackWeightOverride * gen_weights = nullptr,
                                                         const SlackWeightOverride * storage_weights = nullptr,
                                                         const std::vector<bool> * load_off = nullptr,
                                                         const std::vector<bool> * sgen_off = nullptr) const;
        // the normalised slack weights of `raw` (per solver bus): `raw` over its sum, or all on
        // the reference `ref_solver` (e_ref) when no unit shares -- what is then left there is
        // the active_power_mismatch
        [[nodiscard]] static RealVect _normalised_slack_weights(const RealVect & raw, int ref_solver);
        // the active power (MW, generator convention) the elements on the buses NOT in
        // `bus_in_main_cc` inject, from their setpoints (see consider_only_main_component)
        [[nodiscard]] real_type _lost_setpoints_mw(const std::vector<bool> & bus_in_main_cc) const;
        // load_p_indirect_grad (load) / sgen_p_indirect_grad
        RealVect _p_terms_indirect_grad(const Eigen::Ref<const RealVect> & lambda, bool load, const char * fun_name);
        // the held generators / storage units / loads whose status went from off (in the
        // `*_before` snapshots) to on are released if inside their range
        // (SlackParticipation::release_if_inside)
        void _release_slack_if_reconnected(const std::vector<bool> & gen_status_before,
                                          const std::vector<bool> & storage_status_before,
                                          const std::vector<bool> & load_status_before);
        void init_slack_bus(const SolverBusIdVect & id_me_to_solver,
                            const GlobalBusIdVect& id_solver_to_me,
                            const GlobalBusIdVect & slack_bus_id_me,
                            SolverBusIdVect & slack_bus_id_solver
                        );

        /**
         * @brief Build the result matrix (eg Ybus) (labelled using the gridmodel) 
         * from the input same matrix (eg Ybus) but labelled with the solver convention
         * 
         * @param Ybus : solver labelling
         * @param id_solver_to_me : mapping to convert from the solver id to the gridmodel id
         * @param relabel_row : whether to relabel also the row id
         * @return Eigen::SparseMatrix<cplx_type> 
         */
        // Ybus stays a plain reference: T is deduced from the caller's argument, and
        // Eigen::Ref<const Eigen::SparseMatrix<T>> is a non-deduced context (callers
        // pass a concrete Eigen::SparseMatrix<T>, so deduction would fail).
        template<typename T>
        Eigen::SparseMatrix<T> _relabel_matrix(const Eigen::SparseMatrix<T> & Ybus,
                                               const GlobalBusIdVect & id_solver_to_me,
                                               bool relabel_row=true) const {
            using index_type = typename Eigen::SparseMatrix<T>::StorageIndex ;
            const int nb_conn_bus = nb_connected_bus();
            if(id_solver_to_me.size() == 0) throw std::runtime_error("LSGrid::_relabel_matrix: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
            if(Ybus.cols() != nb_conn_bus) throw std::runtime_error("LSGrid::_relabel_matrix: impossible to retrieve the `gridmodel`: the input matrix has not the right number of columns, (.., nb connected bus) expected");
            if(relabel_row & (Ybus.rows() != nb_conn_bus)) throw std::runtime_error("LSGrid::_relabel_matrix: impossible to retrieve the `gridmodel`: the input matrix has not the right number of columnd (nb connected bus, ...) expected");
            // id_solver_to_me is strictly increasing (init_converter_bus_id numbers the
            // connected buses in grid order). So relabelling keeps the entries of a column
            // in order, and a solver column lands whole in its grid column: the compressed
            // storage is written directly, in one pass and without sorting, with an empty
            // column for each bus the solver does not see.
            const Eigen::Index n_total = static_cast<Eigen::Index>(total_bus());
            Eigen::SparseMatrix<T> res(relabel_row ? n_total : Ybus.rows(), n_total);
            res.resizeNonZeros(Ybus.nonZeros());
            index_type * outer = res.outerIndexPtr();
            index_type * inner = res.innerIndexPtr();
            T * values = res.valuePtr();
            index_type nnz = 0;
            Eigen::Index next_col = 0;  // first grid column whose start is not written yet
            for (Eigen::Index col_solver = 0; col_solver < Ybus.outerSize(); ++col_solver){
                const Eigen::Index col_me = id_solver_to_me[static_cast<size_t>(col_solver)].cast_int();
                if(col_me < next_col) throw std::runtime_error("LSGrid::_relabel_matrix: the solver to gridmodel bus mapping is not increasing.");
                for(; next_col <= col_me; ++next_col) outer[next_col] = nnz;
                for (typename Eigen::SparseMatrix<T>::InnerIterator it(Ybus, col_solver); it; ++it){
                    inner[nnz] = relabel_row ? static_cast<index_type>(id_solver_to_me[static_cast<size_t>(it.row())].cast_int())
                                             : static_cast<index_type>(it.row());
                    values[nnz] = it.value();
                    ++nnz;
                }
            }
            for(; next_col <= n_total; ++next_col) outer[next_col] = nnz;
            return res;
        }

        /**
         * @brief Build the Sbus (or any other vector labelled using the gridmodel convention)
         * from the same vector (input) that uses the solver convention.
         *
         * Overloaded on purpose (not "copy paste, find a better way"): callers pass either
         * a genuine Eigen::Matrix<T,...> lvalue (eg `ac_cache_.inj`) or an Eigen::Ref<const
         * Matrix<T,...>> prvalue returned by a `get_..._solver()` accessor (eg
         * `get_V_solver()`). Both need their own overload because T only appears deduced
         * from the argument's own type: a Ref argument cannot deduce T through this
         * plain-Matrix parameter (Ref isn't-a Matrix), and conversely a genuine Matrix
         * argument cannot deduce T through the other overload's Eigen::Ref<const
         * Matrix<T,...>> parameter (a non-deduced context) -- confirmed by deleting this
         * overload and observing every `get_..._solver()`-fed call site fail to compile.
         *
         * @param Sbus : Sbus with the solver convention, the one used by the solver
         * @param id_solver_to_me : mapping to convert from the solver id to the gridmodel id
         * @return CplxVect
         */
        template<class T>
        Eigen::Matrix<T, Eigen::Dynamic, 1> _relabel_vector(const Eigen::Ref<const Eigen::Matrix<T, Eigen::Dynamic, 1> > & Sbus,
                                                            const GlobalBusIdVect & id_solver_to_me) const
        {
            if(id_solver_to_me.size() == 0) throw std::runtime_error("LSGrid::_relabel_vector: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
            if(Sbus.size() != nb_connected_bus()) throw std::runtime_error("LSGrid::_relabel_vector: impossible to retrieve the `gridmodel` input solver has not the right size, expected (nb connected bus, ).");
            Eigen::Matrix<T, Eigen::Dynamic, 1> res = Eigen::Matrix<T, Eigen::Dynamic, 1>::Zero(total_bus());
            for(auto solver_id = 0; solver_id < Sbus.size(); ++solver_id){
                res[id_solver_to_me[solver_id].cast_int()] = Sbus[solver_id];
            }
            return res;
        }

        /**
         * @brief Build the Sbus (or any other vector labelled using the gridmodel convention)
         * from the same vector (input) that uses the solver convention.
         *
         * Sibling overload of the one above, for callers passing a genuine Eigen::Matrix<T,...>
         * lvalue instead of an Eigen::Ref -- see the comment above for why both are needed.
         * Kept as a plain reference (not Eigen::Ref): T is deduced from this argument, and
         * Eigen::Ref<const Eigen::Matrix<T,...>> is a non-deduced context here.
         *
         * @param Sbus : Sbus with the solver convention, the one used by the solver
         * @param id_solver_to_me : mapping to convert from the solver id to the gridmodel id
         * @return CplxVect
         */
        template<class T>
        Eigen::Matrix<T, Eigen::Dynamic, 1> _relabel_vector(const Eigen::Matrix<T, Eigen::Dynamic, 1> & Sbus,
                                                            const GlobalBusIdVect & id_solver_to_me) const
        {
            if(id_solver_to_me.size() == 0) throw std::runtime_error("LSGrid::_relabel_vector: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
            if(Sbus.size() != nb_connected_bus()) throw std::runtime_error("LSGrid::_relabel_vector: impossible to retrieve the `gridmodel` input solver has not the right size, expected (nb connected bus, ).");
            Eigen::Matrix<T, Eigen::Dynamic, 1> res = Eigen::Matrix<T, Eigen::Dynamic, 1>::Zero(total_bus());
            for(int solver_id = 0; solver_id < Sbus.size(); ++solver_id){
                
                res[id_solver_to_me[solver_id].cast_int()] = Sbus[solver_id];
            }
            return res;
        }

        /**
         * @brief Build the pv; pq or slack ids 
         * (or any other vector labelled using the gridmodel convention) 
         * from the same vector (input) that uses the solver convention.
         */
        template<class InputBusIdVect, class OutputBusIdVect>
        OutputBusIdVect _relabel_vector2(
            const InputBusIdVect & solver_indexed_bus,
            const GlobalBusIdVect & id_solver_to_me) const
        {
            if(id_solver_to_me.size() == 0) throw std::runtime_error("LSGrid::_relabel_vector: impossible to retrieve the `gridmodel` bus label as it appears no powerflow has run.");
            OutputBusIdVect res = OutputBusIdVect(solver_indexed_bus.size(), static_cast<typename OutputBusIdVect::value_type>(-1));  // TODO or 0...
            size_t pos_id = 0;
            for(const auto & el_id : solver_indexed_bus){
                res[pos_id] = id_solver_to_me[el_id.cast_int()];
                ++ pos_id;
            }
            return res;
        }
    
    protected:
        // What the reverse-mode entry points work from, out of the last AC solve: the
        // Jacobian refreshed at the solution, the gen_v layout and the solve's own
        // description. Worked out once per solve (a backward reads it several times).
        struct AdjointPrep {
            bool valid = false;
            power_flow_adjoint::GenVLayout layout;
            AdjointSolveInfo info;
            // what every read of the solve needs and no lambda changes, worked out once per
            // solve: the bus -> magnitude column map, where each generator's gen_v gradient is
            // read, and the J rows that are identities (solve_JT drops their multipliers)
            IntVect theta_col;
            IntVect vm_col;
            power_flow_adjoint::GenVSolveMap gen_v_map;
            std::vector<int> identity_rows;
            IntVect gen_p_row;   // the J row of each generator's bus active power, -1 if none
            // How solve_JT solves J^T: not decided yet, out of the algorithm's own linear
            // solver refactorized at the solution (that factorization then serves every
            // following call, until the prep goes with it), or with a separate solver
            enum class TransposedSolve { Undecided, AlgoFactorization, Separate };
            TransposedSolve transposed_solve = TransposedSolve::Undecided;
        };
        // The checks every reverse-mode entry point makes (an AC Newton-Raphson, converged,
        // the grid unchanged since), then the AdjointPrep of the last solve.
        const AdjointPrep & _prepare_adjoint(const char * fun_name);
        // J^T X = B in place, B (dim_J, k) one cotangent per column, for the solve
        // _prepare_adjoint just checked: out of the algorithm's own factorization where it
        // can (kept between calls, see AdjointPrep), a separate solver otherwise. The
        // multipliers of the identity rows are 0. Throws if the system cannot be solved.
        void _solve_JT_block(RealMat & B, const char * fun_name);
        // the AC algorithm may hold another solve, or another state of it: work the
        // AdjointPrep out again on the next read (every ac_pf, change of algorithm, of its
        // config, reset). These are also the only writers of the algorithm's J and of its
        // linear solver, so the factorization solve_JT keeps goes with the prep.
        void _invalidate_adjoint() {
            adjoint_prep_.valid = false;
            adjoint_prep_.transposed_solve = AdjointPrep::TransposedSolve::Undecided;
        }

        /**
         * THE BUILD. Everything a solver family needs, assembled out of this grid
         * into `cache`: bus labelling, matrix, injections, slack, pv-pq split.
         *
         * Deliberately knows nothing about whose cache this is. No reuse policy, no
         * algorithm, no publication -- those are the two entry points' business, and
         * they are the ONLY thing that differs between them (`_pre_process_own_cache`
         * and `_build_foreign_cache` below). The cache's scalar type selects the
         * family; the type-specific steps (matrix init / fill, injection assembly)
         * are tag-dispatched to the overloads further down.
         *
         * `force_full_rebuild` is the caller's half of the "may I re-stamp?" answer:
         * the own-cache path passes its reuse policy, the foreign path passes true.
         * It is a parameter and not a member read because it is exactly what the two
         * entry points disagree about.
         *
         * `solver_control` is READ-ONLY here and nothing this function calls writes to
         * it, which is what lets the powerflow hand over a working copy of the grid's
         * change tracking rather than the member itself (see LSGrid::ac_pf).
         */
        /// `supports_voltage_control`: may the voltage-control layers be built at all
        /// (BaseAlgo::supports_remote_voltage_control of the algorithm that will solve
        /// this cache)? False leaves the plan empty and gives the classical pv/pq split.
        /// `holds_svc_monitors`: does that plan hold the idle standby SVCs (see
        /// _holds_svc_monitors)?
        template<class MatScalar>
        CplxVect _build_into_cache(const Eigen::Ref<const CplxVect> & Vinit,
                                   SolverSideCache<MatScalar> & cache,
                                   const AlgoControl & solver_control,
                                   bool force_full_rebuild,
                                   bool init_pv_vm_targets,
                                   bool supports_voltage_control,
                                   bool holds_svc_monitors,
                                   const std::vector<int> * extra_buses_me = nullptr,
                                   const std::vector<int> * slack_slots_me = nullptr);

        /**
         * `pre_process_solver` / `pre_process_dc_solver` for either family: the reuse
         * policy and this grid's algorithm, wrapped around `_build_into_cache`.
         * `cache` is always ac_cache_ or dc_cache_ -- the public entry points are the
         * only callers and they pass the member that matches MatScalar.
         *
         * (the declaration it documents is below _check_vm_targets_agree)
         */

        /**
         * Refuse a grid whose voltage set-points contradict each other: several
         * elements regulating ONE bus, asking it for DIFFERENT magnitudes.
         *
         * A bus has one voltage magnitude. Two such set-points state two constraints it
         * cannot both satisfy, and what the code did with them was an accident of
         * iteration order -- `VoltageSourceContainer::set_vm` writes each in turn, so
         * the last one visited wins and the others are silently discarded. That is not a
         * resolution: nothing makes the last generator of a busbar more authoritative
         * than the first, and the answer would change if the elements were reordered.
         *
         * `VoltageControlPlan` already refuses exactly this for a group it manages (see
         * `_group_and_emit`), but a group only forms around a REMOTE regulator or an
         * SVC. The ordinary case -- several machines on one busbar, each regulating the
         * bus it stands on -- never reaches it, which is how it stayed silent.
         *
         * Called from `_build_into_cache`, where the three `set_vm` calls it is about
         * actually happen -- so it holds for this grid's own powerflows and for every
         * batch algorithm alike, both of which build through there, and it is skipped
         * by `check_solution`, which must take the caller's voltage as given. Not gated
         * on the family: DC seeds |V| from the generators through that same block and
         * echoes it back as the result's magnitude, so a contradiction is just as
         * silent there. `check_grid()` runs it too, for a caller validating explicitly.
         */
        void _check_vm_targets_agree() const;

        template<class MatScalar>
        CplxVect _pre_process_own_cache(const Eigen::Ref<const CplxVect> & Vinit,
                                        SolverSideCache<MatScalar> & cache,
                                        const AlgoControl & solver_control,
                                        bool init_pv_vm_targets);

        /**
         * `build_solver_input` / `build_dc_solver_input` for either family: a full
         * rebuild into `out`, then publish the layout into our own cache for the NR
         * extensions and retire it. Never touches `_algo` / `_dc_algo`.
         */
        template<class MatScalar>
        CplxVect _build_foreign_cache(const Eigen::Ref<const CplxVect> & Vinit,
                                      SolverSideCache<MatScalar> & out,
                                      const AlgoControl & solver_control,
                                      const std::vector<int> * extra_buses_me,
                                      bool runs_outer_loops,
                                      const std::vector<int> * slack_slots_me = nullptr);

        // Is `cache` this grid's own cache for its family, or someone else's?
        // No longer a dispatch -- which entry point you called is what decides that
        // -- but the precondition check `build_solver_input` rejects a caller with:
        // handing it our own cache means it wanted `pre_process_solver`.
        // Overloaded rather than branched on a runtime flag: the family is already
        // in the type, so this is one address comparison and no way to get it wrong.
        [[nodiscard]] bool _is_own_cache(const AcSolverCache & c) const noexcept {return &c == &ac_cache_;}
        [[nodiscard]] bool _is_own_cache(const DcSolverCache & c) const noexcept {return &c == &dc_cache_;}
        /// this grid's own cache for the family `c` belongs to (`c` itself when owned)
        [[nodiscard]] AcSolverCache & _own_cache_for(const AcSolverCache &) noexcept {return ac_cache_;}
        [[nodiscard]] DcSolverCache & _own_cache_for(const DcSolverCache &) noexcept {return dc_cache_;}
        // matrix (re)initialization, overloaded per family (no `if constexpr`, C++14)
        void init_solver_matrix(Eigen::SparseMatrix<cplx_type> & mat, int nb_bus_solver){ init_Ybus(mat, nb_bus_solver); }
        void init_solver_matrix(Eigen::SparseMatrix<real_type> & mat, int nb_bus_solver){ init_Bbus(mat, nb_bus_solver); }
        void fill_solver_matrix(Eigen::SparseMatrix<cplx_type> & mat, const SolverBusIdVect & id_me_to_solver){ fillYbus(mat, true, id_me_to_solver); }
        void fill_solver_matrix(Eigen::SparseMatrix<real_type> & mat, const SolverBusIdVect & id_me_to_solver){ fillBdc(mat, id_me_to_solver); }
        // injection assembly, overloaded per family (AC fills complex Sbus + reactive vectors; DC fills real Pbus)
        void prepare_injection(CplxVect & Sbus, bool redo_all, bool converter_changed,
                               const SolverBusIdVect & id_me_to_solver,
                               const GlobalBusIdVect & id_solver_to_me,
                               const AlgoControl & solver_control);
        void prepare_injection(RealVect & Pbus, bool redo_all, bool converter_changed,
                               const SolverBusIdVect & id_me_to_solver,
                               const GlobalBusIdVect & id_solver_to_me,
                               const AlgoControl & solver_control);

        void fillYbus(Eigen::SparseMatrix<cplx_type> & res, bool ac, const SolverBusIdVect& id_me_to_solver);
        void fillBdc(Eigen::SparseMatrix<real_type> & res, const SolverBusIdVect& id_me_to_solver);  // DC: real admittance matrix
        void fillSbus_me(Eigen::Ref<CplxVect> res, bool ac, const SolverBusIdVect& id_me_to_solver);
        // The pv/pq split itself lives in VoltageControlPlan::build_pv_pq: its one
        // subtlety is keyed on the control groups, and the controller list is then keyed
        // on it, so the three are one object with one build order rather than a call
        // sequence that has to be got right. What is left on this side is naming the
        // containers to ask, which is what owning them means.
        /// every container that can pin a bus' magnitude through the classical PV path
        [[nodiscard]] std::vector<const GenericContainer *> _pv_capable_containers() const;
        /// what VoltageControlPlan reads
        [[nodiscard]] VoltageRegulators _voltage_regulators() const {
            return VoltageRegulators{generators_, storages_, svcs_, hvdc_lines_};
        }

        /**
         * Every element container, behind the one interface LSGrid drives them
         * through (GenericContainer). This is THE list: every bulk operation --
         * fillYbus, fillSbus_me, compute_results, reset_results, fillBp_Bpp,
         * fillBf_for_PTDF, gen_p_per_bus, nb_line_end, get_graph,
         * disconnect_if_not_in_main_component, check_grid -- loops over it, so a
         * new element type is registered here once and takes part in all of them.
         *
         * The ORDER is not free. Ybus is assembled from triplets and Sbus is
         * accumulated bus by bus, so the order in which the containers stamp their
         * contributions is the order of the floating-point additions, and two
         * orders can differ in the last bit. This one is the order the hand-written
         * dispatch used before the list existed: lines, shunts, trafos for the
         * matrices; shunts, loads, static gens, storages, generators, hvdc, svcs for
         * the injections (lines and trafos stamp nothing there). Append new
         * containers at the END unless you mean to change results.
         *
         * `update_topo` is the one bulk operation NOT driven from here: see it for
         * why its order matters even more.
         */
        static constexpr std::size_t NB_CONTAINERS = 9;
        [[nodiscard]] std::array<GenericContainer *, NB_CONTAINERS> _all_containers();
        [[nodiscard]] std::array<const GenericContainer *, NB_CONTAINERS> _all_containers() const;

        /**
         * Re-index the terminals of the detailed topology: for every substation,
         * which element ends stand on which of its nodes. Read off the node ids the
         * containers carry (see set_*_to_node_id), so it is derived state and this
         * is the only writer. A no-op without detailed topology.
         *
         * Not a loop over _all_containers(): the terminal kind is the concrete
         * container, and a branch contributes one terminal per END.
         */
        void _rebuild_terminal_lists();
        /// the substation or node id of some terminals changed: re-index them
        void _on_terminal_layout_changed(){ if(substations_.has_detailed_topology()) _rebuild_terminal_lists(); }
        /// throw unless the grid has a detailed topology (`fun_name` names the caller)
        void _require_detailed_topology(const char * fun_name) const;
        /// what a bus action asked of one terminal. SYNCHED_OFF: nothing, it went off with the other
        /// end of its branch. KEEP: nothing (see BusAction::bus_only)
        enum class BusAsk {OFF, ON, BUS, SYNCHED_OFF, KEEP};
        struct BusAction {
            BusAsk ask;
            TerminalKind kind;
            int el_id;
            bool whole;  // the same was asked of both ends of the branch, in one go
            bool bus_only;  // the switches cannot say it, whatever the breakers
        };
        /// the state of a terminal: `node` is -1 if the detailed topology does not describe it
        struct TerminalState {
            int sub_id;
            int node;
            bool on;
            GridModelBusId bus;  // the stored one, connected or not
        };
        using TerminalKey = std::pair<int, int>;  // (TerminalKind, element)
        static TerminalKey _terminal_key(TerminalKind kind, int el_id) { return TerminalKey(static_cast<int>(kind), el_id); }
        [[nodiscard]] int _nb_of(TerminalKind kind) const;
        [[nodiscard]] TerminalState _terminal_state(TerminalKind kind, int el_id) const;
        /// is this terminal where the switches of its substation say
        [[nodiscard]] bool _follows_switches(const TerminalState & term) const {
            return term.node >= 0 && substations_.topology(term.sub_id).follows_switches();
        }
        // the hooks of the public mutators, run once the containers are modified: a grid without a
        // detailed topology, nor any remote voltage regulation, leaves after a few tests
        void _acted(BusAsk ask, TerminalKind kind, int el_id){
            if(substations_.has_detailed_topology()) _record_bus_actions({BusAction{ask, kind, el_id, false, false}});
            _elements_moved();
        }
        void _acted_both_ends(BusAsk ask, TerminalKind kind_1, TerminalKind kind_2, int el_id){
            if(substations_.has_detailed_topology()){
                _record_bus_actions({BusAction{ask, kind_1, el_id, true, false}, BusAction{ask, kind_2, el_id, true, false}});
            }
            _elements_moved();
        }
        /// an action on one end; the other may have followed it (synch_status_both_side)
        void _acted_one_end(BusAsk ask, TerminalKind kind, TerminalKind other_kind, int el_id, bool other_was_on){
            if(substations_.has_detailed_topology()){
                _record_bus_actions({BusAction{ask, kind, el_id, false, false},
                                     BusAction{_followed(other_kind, el_id, other_was_on), other_kind, el_id, false, false}});
            }
            _elements_moved();
        }
        /// an action on one end ALONE, which a projection cannot reproduce when it synchs the ends
        void _acted_one_end_alone(BusAsk ask, TerminalKind kind, TerminalKind other_kind, int el_id, bool other_was_on);
        /// the state of an end before an action on the other one (false without detailed topology,
        /// or for a bad id, which the container refuses)
        [[nodiscard]] bool _end_was_on(TerminalKind kind, int el_id) const {
            return substations_.has_detailed_topology() && _end_is_on(kind, el_id);
        }
        [[nodiscard]] bool _end_is_on(TerminalKind kind, int el_id) const;
        [[nodiscard]] BusAsk _followed(TerminalKind kind, int el_id, bool was_on) const {
            const bool on = _end_is_on(kind, el_id);
            return on == was_on ? BusAsk::KEEP : (on ? BusAsk::ON : BusAsk::SYNCHED_OFF);
        }
        /// what these arrays of update_topo asked, once applied. `on_before`: the statuses before that,
        /// of the loads, generators, storage units, then the ends 1 and 2 of the lines, of the transformers
        [[nodiscard]] std::vector<BusAction> _topo_vect_actions(
            const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
            const Eigen::Ref<const Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> > & new_values,
            const std::array<std::vector<bool>, 7> & on_before) const;
        /// keep them for the open BusActionScope, or reconcile them now
        void _record_bus_actions(const std::vector<BusAction> & actions);
        /**
         * The elements were just modified on their buses: make the switches and the tags agree,
         * as get_substation_topology_kind says. The substations where an action contradicts the
         * switches and has no translation are taken off them; elsewhere the breakers move, and
         * these substations are projected.
         */
        void _reconcile_bus_actions(const std::vector<BusAction> & actions, bool use_breakers);
        /// BUS_BREAKER from now on, no element moving. A terminal its switches connect but that
        /// is off for another reason is held off (held_off_), its stored bus being the one it goes
        /// back to: `keep_stored_buses` to write none, it is then held only if it already is.
        /// `asked`: what was just asked explicitly
        void _leave_switches(int sub_id, const std::map<TerminalKey, BusAction> & asked, bool keep_stored_buses);
        /// write the stored bus of a disconnected terminal
        void _store_bus(TerminalKind kind, int el_id, GridModelBusId bus);
        /// do both ends have breakers of their own: a branch is taken off by those, or by its buses
        [[nodiscard]] bool _branch_has_breakers(TerminalKind kind, int el_id);
        /// after a projection moved a branch: is this end held off
        void _update_held(TerminalKind kind, int el_id, GridModelBusId wanted);
        /// hold what the main-component clean-up is about to cut off in the BUS_BREAKER substations
        void _hold_outside_main_component(const std::vector<bool> & bus_in_main_cc);
        /// substations with other switch positions than the grid's, labelled: what a switch change
        /// or a preview works on before (or without) touching the grid
        using MovedTopologies = std::map<int, SubstationTopology>;
        /// the bus wanted for some terminals that do not follow switches, -1 to have them off: the
        /// rules between the ends of a branch and the main component may still put them off
        using WishedBuses = std::map<TerminalKey, GridModelBusId>;
        /// where the switches put one element, both ends for a branch (`kind` is then its end 1's);
        /// before the rules between the ends (same bus, synched ends)
        struct ElementTarget {
            TerminalKind kind;
            int el_id;
            GridModelBusId bus1;
            GridModelBusId bus2;
        };
        /// the substations of some switches with these switches moved; the grid is untouched, and
        /// is when this throws (bad id, internal connection, more buses than the capacity).
        /// `only_moved`: leave out the substations where no switch changes position
        [[nodiscard]] MovedTopologies _move_switches(const std::vector<std::pair<int, bool> > & positions, bool only_moved) const;
        /// give these substations to the grid, whatever their tag, and project the ones that follow
        /// their switches (`changed`: see _project_substations). `wished`: put these terminals, none
        /// of which follows switches once the substations are in, on these buses in the same projection
        void _commit_switches(MovedTopologies & moved, bool changed = false, const WishedBuses * wished = nullptr);
        /// put the elements of these terminals there, their other end where it should be
        void _apply_wished(const WishedBuses & wished);
        /// the (switch, open) pairs of the arrays update_switches takes, sizes checked
        [[nodiscard]] std::vector<std::pair<int, bool> > _switch_positions(
            const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
            const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & new_open,
            const char * fun_name) const;
        /// a substation as `moved` has it (null: none), else the grid's
        [[nodiscard]] const SubstationTopology & _topology_in(int sub_id, const MovedTopologies * moved) const;
        /// the bus one terminal should be on: what its switches say when it follows them, else its
        /// current bus, or the one it is held off (held_off_)
        /// (`wished`: see _commit_switches)
        [[nodiscard]] GridModelBusId _end_target(TerminalKind kind, int el_id, const MovedTopologies * moved,
                                                 const WishedBuses * wished = nullptr) const;
        /// the same for the element of that terminal, both ends for a branch
        [[nodiscard]] ElementTarget _element_target(TerminalKind kind, int el_id, const MovedTopologies * moved,
                                                    const WishedBuses * wished = nullptr) const;
        [[nodiscard]] bool _ends_are_synched(TerminalKind kind) const;
        /// the rules between the two ends of a branch: one end off takes the other when they are
        /// synched, both ends on one bus (set_projection_discards_same_bus_branches)
        void _apply_branch_rules(ElementTarget & target) const;
        /// put one element there (the rules between its ends applied), returns whether anything changed
        bool _apply_target(const ElementTarget & wanted);
        /// put one element on these buses, as they are
        bool _put_element(const ElementTarget & target);
        /// _project_substations with projection_keeps_main_component_: the switches, then what is
        /// outside the main component, applied in one go. Projects the substations of
        /// cut_off_subs_ and the terminals of held_off_ too
        void _project_onto_main_component(const std::vector<char> & dirty, bool changed, const WishedBuses * wished);
        /// remember the droops switched off since `droop_before`, to put them back
        /// (_restore_droops) once both stations are connected
        void _suspend_droops(const std::vector<bool> & droop_before);
        void _restore_droops();
        // ---- what is regulated: an element, whose bus is resolved here -----------------
        /**
         * The bus of a regulated element (not ITSELF, nor NONE), -1 when it is on none: it is
         * disconnected, or its busbar section is isolated or on a bus without any element. So
         * does an id that does not exist, which check_grid is there to refuse.
         */
        [[nodiscard]] int _regulated_bus_of(TerminalKind kind, int el_id) const;
        /// its nominal voltage, kV (NaN when neither its bus nor its substation is known)
        [[nodiscard]] real_type _regulated_vn_kv(TerminalKind kind, int el_id) const;
        /// can that be regulated: throws, naming `where`, if it does not exist, or for ITSELF and
        /// NONE where they are not `allowed`
        void _check_regulated_element(const std::string & where, TerminalKind kind, int el_id,
                                      bool itself_allowed, bool none_allowed) const;
        /// the same for everything the grid holds (check_grid)
        void _check_regulated_elements() const;
        /// mark that element (see GenericContainer::mark_regulated)
        void _mark_regulated(TerminalKind kind, int el_id);
        /// the marks, all over again
        void _index_regulated_elements();
        /**
         * Resolve again the bus of every regulated element, the only place that does (with the
         * setters, for the one unit they change), once all the elements have moved. Raises the
         * change flags of the units whose bus, or state (ON, SUSPENDED), really changed.
         */
        void _refresh_regulated_buses();
        void _refresh_regulated_buses_if_stale(){
            if(!regulated_index_ready_ || algo_controler_.regulated_element_moved() ||
               (regulates_a_section_ && algo_controler_.bus_set_changed())) _refresh_regulated_buses();
        }
        /// at the end of everything that moves elements. Not within a BusActionScope, whose end
        /// does it: the elements may still move
        void _elements_moved(){ if(bus_action_depth_ == 0) _refresh_regulated_buses_if_stale(); }
        /// set_gen_regulated_element and its siblings
        template<class Container>
        void _set_regulated_element(Container & units, const char * fun_name, TerminalKind own_kind, int unit_id,
                                    TerminalKind kind, int el_id, real_type target_vm_pu);
        /// project the switch positions of ONE substation onto its terminals, returns whether any
        /// of them changed
        bool _project_substation(int sub_id);
        /// project the substations flagged in `dirty` (one entry per substation), clean up what is
        /// outside the main component if asked to (set_projection_keeps_main_component), then
        /// release the held units the projection reconnected, as update_topo does (and as
        /// reactivate_sgen does for the static generators, which only a projection moves).
        /// `changed`: the grid already changed, clean up even if the projection moves nothing
        void _project_substations(const std::vector<char> & dirty, bool changed = false, const WishedBuses * wished = nullptr);
        /// the grid bus a node of `sub_id` maps to under its labels, or the disconnected marker
        [[nodiscard]] GridModelBusId _node_target(int sub_id, int node, const MovedTopologies * moved) const;
        /**
         * Refuse, by name, a grid whose voltage control the selected algorithm cannot
         * honour. Called by `ac_pf` when `_algo.supports_remote_voltage_control()` is
         * false -- the same shape as the angle-droop guard right above it, and for the
         * same reason: the alternative is a converged, plausible, wrong answer.
         */
        void _throw_if_voltage_control_needed() const;

        // results
        /**process the results from the solver to this instance
        **/
        // res stays a plain reference (not Eigen::Ref): it is reassigned below
        // (res = _get_results_back_to_orig_nodes(...)) to total_bus() size, which can
        // differ from the caller's initial (often empty) res.
        // `solve_control` is the working copy of this family's change tracking that
        // `ac_pf` / `dc_pf` run the whole solve against (see the "exception safety"
        // note on ac_pf). It is what gets marked "in sync" here -- never the member,
        // which stays "everything changed" until the caller publishes this copy back
        // on the success path.
        // On divergence the algorithm is NOT reset -- its last iterate, error and
        // iteration count stay readable -- and `algo_needs_rebuild` makes the next
        // solve rebuild its internals instead. See the divergence branch.
        void process_results(bool conv, CplxVect & res, const Eigen::Ref<const CplxVect> & Vinit, bool ac,
                             SolverBusIdVect & id_me_to_solver, AlgoControl & solve_control);

        // Sanity-check the voltages a solver returned before they are consumed.
        // A wrong-sized V/Va/Vm is a contract violation -> throws
        // std::runtime_error. Non-finite values -> the solve is marked as
        // non-converged (ErrorType::InifiniteValue) and this returns false, so no
        // NaN/Inf propagates and no out-of-bounds access happens downstream.
        // Returns true when the outputs are usable.
        // NB only called for external (plugin) solvers, ie those whose type is
        // AlgorithmType::Custom -- built-in solvers pay nothing for this.
        bool _check_solver_output(bool ac);

        /**
        Compute the results vector from the Va, Vm post powerflow
        **/
        void compute_results(bool ac);

        /// What a converged solve leaves for its balance and its results to read, derived once
        /// per solve (process_results) rather than by each reader: the per-bus mismatch, the
        /// buses that took the balancing, where the outer loops left what they act on.
        struct SolveReadout {
            RealVect active_mismatch;    ///< MW, per solver bus
            RealVect reactive_mismatch;  ///< MVAr, per solver bus: AC, and only when asked
            std::vector<bool> sharing;   ///< see _slack_sharing_buses
            OuterEndState end_state;     ///< see BaseAlgo::get_outer_end_state (AC only)
        };
        void _read_solve(bool ac, bool with_reactive, SolveReadout & out);
        void _compute_results(bool ac, const SolveReadout & readout);

        /// one machine's participation in the reactive residual of its bus, see compute_results
        struct QShare {
            int bus_id;      ///< GRID bus id
            real_type span;  ///< reactive range max_q - min_q, possibly +inf
            int kind;        ///< VoltageControlSolverData::GEN / HVDC_SIDE_1 / HVDC_SIDE_2 / STORAGE
            int elem_id;
            // what OpenLoadFlow's dispatch reads (set_reactive_dispatch_olf)
            real_type min_q = 0.;  ///< MVar
            real_type max_q = 0.;
            real_type key = std::numeric_limits<real_type>::quiet_NaN();        ///< its reactive key, NaN if none
            real_type range_max = std::numeric_limits<real_type>::quiet_NaN();  ///< its widest range, MVar
        };
        /// generator `gen_id`'s share, on grid bus `bus_id` (its own, or the one a batch row
        /// places it on): every field filled, what either dispatch reads. Its limits at the
        /// target the outer loops moved it to (`outer_target_p`, see gen_limits_at_outer_target)
        QShare _gen_q_share(int gen_id, int bus_id, const std::vector<real_type> & outer_target_p) const;
        /// the same for a storage unit, and for the converter station of `side` of a hvdc line
        QShare _storage_q_share(int storage_id) const;
        QShare _station_q_share(int hvdc_id, int side) const;
        /// OpenLoadFlow's split of one bus' reactive power between its units (see
        /// set_reactive_dispatch_olf): `q_mvar` shared out, written into `q_out` (aligned
        /// with `units`)
        /// a station's widest reactive range (set_station_reactive_range_max), `span` without one
        real_type _station_range_max(int hvdc_id, int side, real_type span) const;
        static void _dispatch_q_olf(const std::vector<const QShare *> & units, real_type q_mvar,
                                    real_type sn_mva, std::vector<real_type> & q_out);

        /// what the elements at each bus produced, from the algorithm's own mismatch
        /// when it leaves one behind and re-derived here when it does not (AC)
        /// (`reactive_mismatch` null: the active part alone)
        void _fill_bus_mismatch_ac(const Eigen::Ref<const CplxVect> & V,
                                   RealVect & active_mismatch,
                                   RealVect * reactive_mismatch);

        /// the active imbalance shared among the participating slack buses (DC)
        void _fill_bus_mismatch_dc(Eigen::Index nb_bus_solver, RealVect & active_mismatch) const;

        /// per element, whether the ALGORITHM solved for its reactive output (all empty in DC)
        struct SolvedByAlgo {
            std::vector<bool> gens, storages, svcs, stations_1, stations_2;
        };
        /// ... straight from the controller list it hands back
        SolvedByAlgo _q_solved_by_algo(const IntVect & ctrl_kind, const IntVect & ctrl_elem) const;

        /// the machines that take a share of their bus' reactive residual, as a flat list.
        /// `gen_off` (null, or one entry per generator): generators to leave out as if
        /// disconnected -- what a batch row that disconnected them needs. `no_q_share`: see
        /// generator_results. `outer_target_p`: see _gen_q_share
        std::vector<QShare> _collect_q_residual_shares(const SolvedByAlgo & solved,
                                                       const std::vector<real_type> & outer_target_p,
                                                       const std::vector<bool> * gen_off = nullptr,
                                                       const std::vector<std::pair<TerminalKind, int> > * no_q_share = nullptr) const;

        /// each one's share of its bus' reactive residual (MVAr), in the order of `shares`
        /// (OpenLoadFlow's split under set_reactive_dispatch_olf)
        std::vector<real_type> _q_residual_values(const std::vector<QShare> & shares,
                                                  const Eigen::Ref<const RealVect> & reactive_mismatch,
                                                  const SolverBusIdVect & id_me_to_solver) const;

        /// give each of them its share, one bus at a time
        void _split_q_residual_per_bus(const std::vector<QShare> & shares,
                                       const Eigen::Ref<const RealVect> & reactive_mismatch);

        /// publish the reactive output the algorithm solved for (pu -> MVAr)
        void _write_back_controller_q(const RealVect & ctrl_q,
                                      const IntVect & ctrl_kind,
                                      const IntVect & ctrl_elem);

        /// write one unit's solved reactive output (MVAr, generator convention), `kind` a
        /// VoltageControlSolverData::Kind
        void _set_unit_q(int kind, int elem_id, real_type q_mvar);

        static void _throw_unknown_controller_kind(const std::string & fun_name, int kind);

        /**
         * Where the solve left each element an outer loop can act on, besides its p, q and v:
         * the voltage-control, slack and standby statuses, the generators' reactive limits in
         * force (see ResultStatus.hpp). Read off the solve's labelling, the elements its
         * controller list names (`solved`, see _q_solved_by_algo; empty in DC) and the
         * targets the outer loops moved, then what the loops report over it (`end_state`, see
         * BaseAlgo::get_outer_end_state); called by compute_results once the containers
         * published theirs.
         */
        void _compute_result_status(bool ac,
                                    const SolverBusIdVect & id_me_to_solver,
                                    const SolvedByAlgo & solved,
                                    const OuterEndState & end_state,
                                    const std::vector<bool> & sharing);
        /// the solver buses whose units took a share of the active imbalance in that solve
        /// (one entry per solver bus), see SlackStatus: slack_sharing_buses on the grid's own
        /// layout and algorithm
        std::vector<bool> _slack_sharing_buses(bool ac) const;
        /**
        reset the results in case of divergence of the powerflow.
        **/
        void reset_results();

        /**
        reset the solver, and all its results
        **/
        void reset(bool reset_solver, bool reset_ac, bool reset_dc);

        /**
        optimization for grid2op
        **/
        template<class T>
        void update_continuous_values(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                                      const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values,
                                      T fun)
        {
            // new_values is indexed by has_changed's length below; a shorter new_values
            // would over-read the buffer (Eigen operator[] is unchecked in release).
            if(new_values.rows() != has_changed.rows()){
                std::ostringstream exc_;
                exc_ << "LSGrid::update_continuous_values: 'has_changed' (size " << has_changed.rows();
                exc_ << ") and 'new_values' (size " << new_values.rows() << ") must have the same size.";
                throw std::runtime_error(exc_.str());
            }
            for(int el_id = 0; el_id < has_changed.rows(); ++el_id)
            {
                if(has_changed(el_id))
                {
                    (this->*fun)(el_id, static_cast<real_type>(new_values[el_id]));
                }
            }
        }

        CplxVect _get_results_back_to_orig_nodes(const Eigen::Ref<const CplxVect> & res_tmp,
                                                 SolverBusIdVect & id_me_to_solver,
                                                 int size);

        void check_solution_q_values( Eigen::Ref<CplxVect> res, bool check_q_limits) const;
        void check_solution_q_values_onegen(Eigen::Ref<CplxVect> res,
                                            int bus_id,
                                            real_type min_q_mvar,
                                            real_type max_q_mvar,
                                            bool check_q_limits) const;

    private:
        // ---- cache-reuse bookkeeping (see the public API above) ---------------
        // Has an AC powerflow ever built the AC solver-side data on this grid?
        // Used by the family-less get_pv_solver() / get_pq_solver() /
        // get_slack_weights_solver() to pick which family to answer for.
        [[nodiscard]] bool _has_ac_cache() const noexcept {return ac_cache_.id_solver_to_me.size() > 0;}

        // Record that `family_control`'s cached data now matches the grid: its
        // flags go back to "nothing changed" and it is stamped with the grid size
        // it was built for. Called after every powerflow of that family (converged
        // or not: pre_process built the data against the current grid either way),
        // unless that family's reuse was turned off.
        void _mark_cache_valid(SolverBusLayout & cache, AlgoControl & control){
            control.tell_none_changed();
            cache.built_for_nb_bus = substations_.nb_bus();
        }
        // (there is deliberately no `_mark_cache_valid(bool ac)` shorthand any more:
        // it marked the MEMBER control, and the only caller -- process_results -- must
        // now mark the powerflow's working copy instead. Bringing it back would be the
        // easy way to reintroduce the bug the working-copy protocol removes.)

        // A tap changer's or a shunt's regulation changed: the outer loops reserve their
        // controls in the Newton (BaseOuterLoop::declare) only when it rebuilds, so the
        // next AC solve must rebuild, as for a set_svc_standby. Nothing in DC reads it.
        void _tell_outer_regulation_changed() noexcept {
            algo_controler_.ac_algo_controler().tell_pv_changed();
        }

        /**
         * One family's half of `unset_changes()`: record the claim if the cache can
         * back it, retire the cache if it cannot. Templated on the cache so it can
         * ask `is_consistent`, which the family-agnostic SolverBusLayout cannot
         * answer on its own (it does not know about the matrix).
         *
         * `allow_reuse` is deliberately NOT consulted. It says whether the next
         * powerflow MAY reuse the cache; it says nothing about whether the cache
         * currently describes the grid, which is the only question being asked here.
         * A family with reuse turned off still gets an honest answer recorded, and
         * the powerflow path still refuses to reuse it.
         */
        template<class Cache>
        void _declare_up_to_date(Cache & cache, AlgoControl & control, std::size_t nb_bus_grid){
            // `control.nothing_changed()` is the load-bearing test, and this function
            // only READS it. The element containers are what declare a change, in
            // their own modifiers; that is the authority on whether this family's
            // cache still describes the grid, and nothing here second-guesses it or
            // adds to it.
            //
            // A cache cannot answer the question by looking at itself: change a
            // line's impedance, a transformer tap or a load's target and every size
            // in the cache -- and every bus's connected/disconnected status -- is
            // exactly what it was. Clearing the flags on a false claim is not a
            // segfault, it is a converged, plausible, wrong answer, because the next
            // powerflow re-solves the OLD system.
            //
            // `is_consistent` is the separate, structural question -- is the data
            // there at all, and the right shape -- which is what stands between a
            // claim about a family that never solved and an out-of-bounds read. It
            // reads only sizes; it says nothing about what changed.
            if(control.nothing_changed() && cache.is_consistent(nb_bus_grid)) _mark_cache_valid(cache, control);
            else _retire_cache(cache, control);
        }

        /**
         * The opposite of _mark_cache_valid: this family must rebuild from scratch.
         *
         * The DATA is deliberately left in place -- `prevent_*_cache_reuse()` is
         * also how a foreign build's published labelling is retired, and the NR
         * extensions still have to be able to read it during that build. What goes
         * is the claim that it is up to date: an empty snapshot fails
         * `layout_is_usable`, so the next powerflow of this family rebuilds even if
         * its control were somehow told "nothing changed".
         */
        void _retire_cache(SolverBusLayout & cache, AlgoControl & control){
            cache.built_for_nb_bus = 0;
            control.tell_solver_need_reset();
        }


        // memory for the import
        // TODO switches: move to BaseSubstation
        /**
         * _ls_to_orig: has the size of the number of possible buses in lightsim2grid 
         * (*ie* `n_sub_ * max_nb_bus_per_sub_` ) and gives the id of the corresponding
         * bus in the original grid (pandapower or pypowsybl).
         * 
         * If a "-1" is present, then this bus does not exist in the original grid, 
         * it is only present in the lightsim2grid gridmodel.
         */
        IntVect _ls_to_orig; 
        /**
         * Opposite to _ls_to_orig. The vector _orig_to_ls has the size of the number
         * of buses in the original grid (pandapower or pypowsybl) and tells 
         * to which bus of lightsim2grid it corresponds. It should be a >= integer
         * between 0 and `n_sub_ * max_nb_bus_per_sub_`
         */
        IntVect _orig_to_ls;
        IntVect _bus_fusion_rep;  // see get_bus_fusion_rep()

        // member of the grid
        double timer_last_ac_pf_;
        double timer_last_dc_pf_;

        DualAlgoControl algo_controler_;  // independent change tracking for the AC and DC solver families
        bool compute_results_;
        real_type init_vm_pu_;  // default vm initialization, mainly for dc powerflow
        bool keep_vinit_group_controlled_;  // see set_keep_vinit_at_group_controlled_buses
        bool uniform_voltage_start_;  // see set_uniform_voltage_start
        bool hold_frozen_regulators_;  // see set_hold_frozen_regulators
        std::set<int> group_held_buses_;  // see set_group_held_buses
        real_type setpoint_change_tol_;  // see set_setpoint_change_tol (also held by every container)
        real_type sn_mva_;
        // An init_* / init_bus was called since the last successful check_grid() (see
        // check_grid_if_just_init). Mutable: check_grid() is const and clears it.
        mutable bool _has_just_been_init = false;

        // powersystem representation
        // 1. bus
        int n_sub_;
        int max_nb_bus_per_sub_;
        SubstationContainer substations_;
        std::map<std::string, std::string> init_kwargs_;  // see get_init_kwargs()

        // The bus labelling, the matrices, the injections, the slack and the pv-pq
        // split all live in ac_cache_ / dc_cache_, declared further down.

        // 2. powerline
        LineContainer powerlines_;

        // 3. shunt
        ShuntContainer shunts_;

        // 4. transformers
        // have the r, x, h and ratio
        // ratio is computed from the tap, so maybe store tap num and tap_step_pct
        TrafoContainer trafos_;

        /**
         * Ybus . V, scratch for the per-bus mismatch compute_results() derives itself
         * when the algorithm leaves none behind (BaseAlgo::fills_bus_mismatch false --
         * a plugin that did not opt in). A member rather than a local so the
         * allocation happens once per topology instead of once per solve: Eigen
         * evaluates a sparse-times-dense product into a heap temporary whenever it
         * appears inside a larger expression.
         *
         * AC only, and meaningless outside the compute_results() call that fills it.
         */
        CplxVect ybus_v_res_;

        // 5. generators
        GeneratorContainer generators_;

        // 6. loads
        LoadContainer loads_;

        // 7. static generators (P,Q generators)
        SGenContainer sgens_;

        // 8. storage units
        StorageContainer storages_;

        // 9. hvdc (converter stations + lines, exposed through the "dcline" API)
        HvdcLineContainer hvdc_lines_;

        // 9b. static var compensators (SVC)
        SvcContainer svcs_;

        // ---- what each solver family cached -----------------------------------
        // One object per family, not eighteen loose members. Everything a family
        // solves with -- the compact bus labelling, its matrix, its injections,
        // its slack, its pv-pq split -- plus the bookkeeping that says whether any
        // of it may still be reused. They are one picture of the grid taken at one
        // instant and expressed in ONE bus labelling, so they are built together,
        // handed over together and thrown away together; see SolverSideCache.hpp
        // for why that has to be structural rather than a convention.
        // This is also where anything else a family needs to cache goes (remote /
        // shared voltage-control layouts, HVDC droop data, ...): add a field there
        // and it inherits the lifetime and the invalidation rules of everything
        // already in it, instead of adding one more `_ac_` / `_dc_` pair here.
        AcSolverCache ac_cache_;
        DcSolverCache dc_cache_;

        // TODO have version of the stuff above for the public api, indexed with "me" and not "solver"

        // to solve the newton raphson
        AlgorithmSelector _algo;
        AdjointPrep adjoint_prep_;  // see _prepare_adjoint; a copy starts without one
        AlgorithmSelector _dc_algo;
        // whether the voltage-control plan holds the idle standby SVCs: the AC algorithm
        // that solves it runs outer loops (`runs_outer_loops`: ours, or a batch's own) and
        // one of them asks for it (BaseOuterLoop::holds_svc_monitors)
        bool _holds_svc_monitors(bool runs_outer_loops) const;
        // a loop list may change who that plan holds
        void _tell_outer_loops_changed() {
            algo_controler_.tell_pv_changed();
            algo_controler_.ac_algo_controler().tell_voltage_control_changed();
        }
        bool reactive_dispatch_olf_ = false;  // see set_reactive_dispatch_olf
        RealVect gen_reactive_range_max_;     // see set_gen_reactive_range_max
        RealVect station_reactive_range_max1_;  // see set_station_reactive_range_max
        RealVect gen_raw_target_q_;  // see set_gen_raw_target_q
        RealVect station_reactive_range_max2_;
        // the generators' target P the last solve's outer loops set (NaN: unchanged), while
        // compute_results publishes it: their limits follow it (gen_limits_at_outer_target)
        std::vector<real_type> results_gen_target_p_;
        // see set_gen_capability_curves: per generator, its points sorted by p (empty: none)
        std::vector<std::vector<std::array<real_type, 3> > > gen_curves_;
        // see clear_outer_loops / add_outer_loop; empty and `default` until edited
        std::vector<std::shared_ptr<BaseOuterLoop> > outer_loops_;
        bool outer_loops_default_ = true;
        OuterLoopDriverParams outer_driver_params_;  // see set_outer_loop_driver_params
        // the point the next ac_pf starts its outer loops from (set_outer_resume_point): not
        // copied, nor saved, it is for that one solve
        std::shared_ptr<const OuterResumePoint> outer_resume_point_;

        // the angle reference (grid bus id, -1: none chosen yet) and whether it is the user's
        // choice (see set_angle_ref_bus)
        int angle_ref_bus_ = -1;
        bool angle_ref_by_user_ = false;
        // the element it follows, NONE for a bus (see set_angle_ref_element)
        TerminalKind angle_ref_kind_ = TerminalKind::NONE;
        int angle_ref_el_id_ = -1;
        bool fixed_phasor_slack_ = false;  // see set_fixed_phasor_slack
        bool projection_discards_same_bus_branches_ = false;  // see the setter of that name
        bool projection_keeps_main_component_ = false;  // see the setter of that name
        // the substations holding something consider_only_main_component cut off, sorted (only
        // filled with projection_keeps_main_component_)
        std::vector<int> cut_off_subs_;
        // the terminals that do not follow switches, connected as far as their substation goes, but
        // that a projection put off: with the other end of their branch (synched ends) or outside
        // the main component. Their stored bus is the one they go back to. An explicit bus action
        // on a terminal takes it out
        std::set<TerminalKey> held_off_;
        // what a projection switched off and will switch on again: the angle droop of an HVDC line
        // (HVDC_SIDE_1, line id) without one of its stations. Setting the droop explicitly takes it
        // out. (a voltage regulation is suspended by its container, see RegulatedElements)
        std::set<TerminalKey> suspended_;
        // derived from what is regulated, see _index_regulated_elements: are the marks of the
        // containers up to date, is a busbar section regulated
        bool regulated_index_ready_ = false;
        bool regulates_a_section_ = false;
        // the angle reference before its bus left the grid (-1: none), see _displace_angle_ref
        int displaced_angle_ref_bus_ = -1;
        bool displaced_angle_ref_by_user_ = false;
        // see BusActionScope: never copied nor saved
        int bus_action_depth_ = 0;
        std::vector<BusAction> bus_actions_;
        real_type max_active_power_mismatch_mw_ = 0.;  // see set_max_active_power_mismatch_mw
        // what the last converged solve left (see get_active_power_balancing): results, copied
        // with the containers' but not saved
        real_type active_power_balancing_mw_ = std::numeric_limits<real_type>::quiet_NaN();
        real_type active_power_mismatch_mw_ = std::numeric_limits<real_type>::quiet_NaN();
        // see process_results: the balancing and its mismatch of the solve just converged, and
        // whether the mismatch is above the threshold (ErrorType::ActivePowerUnbalanced)
        bool _publish_active_power_balance(bool ac, const SolveReadout & readout);
        // the GRID entry of get_violations / get_physical_violations for a solve that is
        // ActivePowerUnbalanced (nothing otherwise)
        void _append_active_power_unbalanced(const AlgorithmSelector & algo, std::vector<LimitViolation> & out) const;
};


} // namespace ls2g

#endif  //LSGRID_H