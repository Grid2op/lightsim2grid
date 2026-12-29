// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include <cassert>
#include <algorithm>  // for std::sort
#include <map>
#include <cstdint>    // for std::uint64_t

#include "LSGrid.hpp"
#include "SwitchSearch.hpp"
#include "batch_algorithm/BatchAdjoint.hpp"
#include "batch_algorithm/PowerFlowAdjoint.hpp"

#include "AlgorithmSelector.hpp"  // to avoid circular references
#include "BinaryArchive.hpp"
// the physical-limit checks of the batch algorithms, run here on a single solve
#include "batch_algorithm/BusQCheck.hpp"
#include "batch_algorithm/GenPCheck.hpp"
#include "batch_algorithm/GenPvReleaseCheck.hpp"
#include "batch_algorithm/SvcStandbyCheck.hpp"
#include "batch_algorithm/HvdcPCheck.hpp"
// ... and the operational ones (LSGrid::get_violations)
#include "batch_algorithm/OperationalCheck.hpp"
#include "powerflow_algorithm/outer_loop/DefaultOuterLoops.hpp"

#include <cmath>      // std::isfinite (check_positive_finite)
#include <queue>
#include <sstream>
#include <stdexcept>

namespace ls2g {


LSGrid::LSGrid(const LSGrid & other)
{
    init_vm_pu_ = other.init_vm_pu_;
    keep_vinit_group_controlled_ = other.keep_vinit_group_controlled_;
    uniform_voltage_start_ = other.uniform_voltage_start_;
    setpoint_change_tol_ = other.setpoint_change_tol_;  // the containers copied below hold it too
    hold_frozen_regulators_ = other.hold_frozen_regulators_;
    sn_mva_ = other.sn_mva_;
    _has_just_been_init = other._has_just_been_init;
    compute_results_ = other.compute_results_;
    ac_cache_.allow_reuse = other.ac_cache_.allow_reuse;
    dc_cache_.allow_reuse = other.dc_cache_.allow_reuse;
    init_kwargs_ = other.init_kwargs_;
    _bus_fusion_rep = other._bus_fusion_rep;
    // a batch (ContingencyAnalysis...) works on its own copy of the grid and has to
    // see the reference chosen for it, see set_angle_ref_bus
    angle_ref_bus_ = other.angle_ref_bus_;
    angle_ref_by_user_ = other.angle_ref_by_user_;
    fixed_phasor_slack_ = other.fixed_phasor_slack_;
    projection_discards_same_bus_branches_ = other.projection_discards_same_bus_branches_;
    projection_keeps_main_component_ = other.projection_keeps_main_component_;
    cut_off_subs_ = other.cut_off_subs_;
    held_off_ = other.held_off_;
    suspended_ = other.suspended_;
    displaced_angle_ref_bus_ = other.displaced_angle_ref_bus_;
    displaced_angle_ref_by_user_ = other.displaced_angle_ref_by_user_;
    angle_ref_kind_ = other.angle_ref_kind_;
    angle_ref_el_id_ = other.angle_ref_el_id_;
    max_active_power_mismatch_mw_ = other.max_active_power_mismatch_mw_;
    active_power_balancing_mw_ = other.active_power_balancing_mw_;
    active_power_mismatch_mw_ = other.active_power_mismatch_mw_;

    // copy the powersystem representation
    // 1. bus
    // the solver-side caches (including built_for_nb_bus) are reset below, not
    // copied: a copy starts cold. See reset().
    substations_ = other.substations_;
    max_nb_bus_per_sub_ = substations_.nmax_busbar_per_sub();
    n_sub_ = substations_.nb_sub();

    set_ls_to_orig_internal(other._ls_to_orig);  // sets also orig_to_ls

    // 2. powerline
    powerlines_ = other.powerlines_;

    // 3. shunt
    shunts_ = other.shunts_;

    // 4. transformers
    // have the r, x, h and ratio
    // ratio is computed from the tap, so maybe store tap num and tap_step_pct
    trafos_ = other.trafos_;

    // 5. generators
    generators_ = other.generators_;

    // 6. loads
    loads_ = other.loads_;

    // 7. static generators
    sgens_ = other.sgens_;

    // 8. storage units
    storages_ = other.storages_;

    // hvdc lines
    hvdc_lines_ = other.hvdc_lines_;

    // static var compensators
    svcs_ = other.svcs_;

    // the regulated buses and the marks came with the containers: up to date if they were
    regulates_a_section_ = other.regulates_a_section_;
    regulated_index_ready_ = other.regulated_index_ready_ && !other.algo_controler_.regulated_element_moved() &&
                             !other.algo_controler_.bus_set_changed();
    _refresh_regulated_buses_if_stale();

    // assign the right solver. By *name*, not by AlgorithmType: an external
    // (plugin) solver has type AlgorithmType::Custom, which the type-based
    // overload rejects -- copying a grid using a plugin used to throw.
    reset(true, true, true);
    _algo.change_algorithm(other._algo.get_name());
    _algo.set_config(other.get_algo().get_config());
    _dc_algo.change_algorithm(other._dc_algo.get_name());
    _dc_algo.set_config(other.get_dc_algo().get_config());

    reactive_dispatch_olf_ = other.reactive_dispatch_olf_;
    gen_reactive_range_max_ = other.gen_reactive_range_max_;
    station_reactive_range_max1_ = other.station_reactive_range_max1_;
    gen_raw_target_q_ = other.gen_raw_target_q_;
    station_reactive_range_max2_ = other.station_reactive_range_max2_;
    gen_curves_ = other.gen_curves_;

    // the copy gets its own loops: a parameter changed on one grid's must not reach the other
    outer_loops_default_ = other.outer_loops_default_;
    outer_loops_.clear();
    for (const auto & loop : other.outer_loops_) outer_loops_.push_back(loop->clone());
    outer_driver_params_ = other.outer_driver_params_;
}

void LSGrid::add_outer_loop(const std::shared_ptr<BaseOuterLoop> & loop)
{
    if (loop == nullptr) throw std::runtime_error("LSGrid::add_outer_loop: the loop is None.");
    if (outer_loops_default_) {
        outer_loops_ = make_default_outer_loops(*this);
        outer_loops_default_ = false;
    }
    const std::string name = loop->name();
    for (const auto & other : outer_loops_) {
        if (other->name() == name) {
            // OpenLoadFlow refuses a list holding the same loop twice as well
            std::ostringstream exc_;
            exc_ << "LSGrid::add_outer_loop: the list already holds a '" << name << "' loop "
                 << "(call clear_outer_loops() first to build a list of your own).";
            throw std::runtime_error(exc_.str());
        }
    }
    outer_loops_.push_back(loop);
    _tell_outer_loops_changed();
}

bool LSGrid::_holds_svc_monitors(bool runs_outer_loops) const
{
    if (!runs_outer_loops) return false;
    for (const auto & loop : get_outer_loops()) {
        if (loop->holds_svc_monitors()) return true;
    }
    return false;
}

void LSGrid::set_resume_outer_state(bool resume)
{
    // OuterLoopAlgo's AlgoConfig: the inner algorithm's integers, then this flag
    AlgoConfig cfg = _algo.supports_outer_loops() ? get_ac_algo_config() : AlgoConfig();
    if (cfg.int_params.empty()) {
        std::ostringstream exc_;
        exc_ << "LSGrid::set_resume_outer_state: the AC algorithm ('" << _algo.get_name()
             << "') runs no outer loop. Select an NROuter_* algorithm first (change_algorithm).";
        throw std::runtime_error(exc_.str());
    }
    cfg.int_params.back() = resume ? 1 : 0;
    set_ac_algo_config(cfg);
}

bool LSGrid::get_resume_outer_state() const
{
    if (!_algo.supports_outer_loops()) return false;
    const AlgoConfig cfg = get_ac_algo_config();
    return !cfg.int_params.empty() && cfg.int_params.back() != 0;
}

std::shared_ptr<const OuterResumePoint> LSGrid::get_outer_resume_point() const
{
    return _algo.supports_outer_loops() ? _algo.get_outer_resume_point() : nullptr;
}

void LSGrid::set_outer_resume_point(const std::shared_ptr<const OuterResumePoint> & point)
{
    if (point == nullptr) {
        outer_resume_point_.reset();
        return;
    }
    if (!_algo.supports_outer_loops()) {
        std::ostringstream exc_;
        exc_ << "LSGrid::set_outer_resume_point: the AC algorithm ('" << _algo.get_name()
             << "') runs no outer loop. Select an NROuter_* algorithm first (change_algorithm).";
        throw std::runtime_error(exc_.str());
    }
    // what the solve indexes by element id without a bound (the targets it carries): a point
    // taken on another grid would read past this one's units
    const auto check = [](const std::vector<real_type> & v, int nb, const char * what) {
        if (v.empty() || static_cast<int>(v.size()) == nb) return;
        std::ostringstream exc_;
        exc_ << "LSGrid::set_outer_resume_point: the point was taken on a grid with " << v.size() << " "
             << what << ", this one has " << nb << ". Take it on this grid, or on a copy of it.";
        throw std::invalid_argument(exc_.str());
    };
    check(point->state.gen_target_p, generators_.nb(), "generators");
    check(point->gen_input_p, generators_.nb(), "generators");
    check(point->state.storage_target_p, storages_.nb(), "storage units");
    check(point->storage_input_p, storages_.nb(), "storage units");
    check(point->state.load_target_p, loads_.nb(), "loads");
    check(point->load_input_p, loads_.nb(), "loads");
    check(point->state.sgen_target_p, sgens_.nb(), "static generators");
    check(point->sgen_input_p, sgens_.nb(), "static generators");
    outer_resume_point_ = point;
}

std::vector<std::shared_ptr<BaseOuterLoop> > LSGrid::get_outer_loops() const
{
    if (outer_loops_default_) return make_default_outer_loops(*this);
    return outer_loops_;
}

//pickle
LSGrid::StateRes LSGrid::get_state() const 
{
    std::vector<int> ls_to_orig(_ls_to_orig.begin(), _ls_to_orig.end());
    std::string version_major = VERSION_MAJOR;
    std::string version_medium = VERSION_MEDIUM;
    std::string version_minor = VERSION_MINOR;
    auto res_substation = substations_.get_state();
    auto res_line = powerlines_.get_state();
    auto res_shunt = shunts_.get_state();
    auto res_trafo = trafos_.get_state();
    auto res_gen = generators_.get_state();
    auto res_load = loads_.get_state();
    auto res_sgen = sgens_.get_state();
    auto res_storage = storages_.get_state();
    auto res_hvdc_line = hvdc_lines_.get_state();
    auto res_svc = svcs_.get_state();

    AlgoConfig ac_algo_cfg = get_ac_algo_config();
    AlgoConfig dc_algo_cfg = get_dc_algo_config();
    auto res_ac_algo_cfg = std::make_tuple(ac_algo_cfg.int_params, ac_algo_cfg.real_params);
    auto res_dc_algo_cfg = std::make_tuple(dc_algo_cfg.int_params, dc_algo_cfg.real_params);

    std::vector<std::string> init_kwargs_keys;
    std::vector<std::string> init_kwargs_values;
    init_kwargs_keys.reserve(init_kwargs_.size());
    init_kwargs_values.reserve(init_kwargs_.size());
    for (const auto & kv : init_kwargs_) {
        init_kwargs_keys.push_back(kv.first);
        init_kwargs_values.push_back(kv.second);
    }
    std::vector<int> bus_fusion_rep(_bus_fusion_rep.begin(), _bus_fusion_rep.end());

    // the outer loops: a list of its own is saved loop by loop, the default one as a flag
    std::vector<std::string> outer_loop_names;
    std::vector<std::vector<int> > outer_loop_int_params;
    std::vector<std::vector<double> > outer_loop_real_params;
    if (!outer_loops_default_) {
        for (const auto & loop : outer_loops_) {
            const AlgoConfig cfg = loop->get_params();
            outer_loop_names.push_back(loop->name());
            outer_loop_int_params.push_back(cfg.int_params);
            outer_loop_real_params.push_back(cfg.real_params);
        }
    }
    const OuterLoopDriverParams & driver = outer_driver_params_;
    std::vector<int> outer_driver_int_params = {driver.max_outer_iterations,
                                                driver.voltage_remote_control_robust_mode ? 1 : 0};
    std::vector<double> outer_driver_real_params = {static_cast<double>(driver.min_realistic_voltage),
                                                    static_cast<double>(driver.max_realistic_voltage),
                                                    static_cast<double>(driver.min_nominal_voltage_realistic_check)};

    // the grid-level settings copy() keeps: a grid read back must solve as this one does
    std::vector<int> grid_settings = {keep_vinit_group_controlled_ ? 1 : 0,
                                      hold_frozen_regulators_ ? 1 : 0,
                                      reactive_dispatch_olf_ ? 1 : 0,
                                      angle_ref_bus_,
                                      uniform_voltage_start_ ? 1 : 0,
                                      angle_ref_by_user_ ? 1 : 0,
                                      fixed_phasor_slack_ ? 1 : 0,
                                      projection_discards_same_bus_branches_ ? 1 : 0,
                                      projection_keeps_main_component_ ? 1 : 0,
                                      displaced_angle_ref_bus_,
                                      displaced_angle_ref_by_user_ ? 1 : 0,
                                      static_cast<int>(angle_ref_kind_),
                                      angle_ref_el_id_};
    const auto to_std = [](const RealVect & vect) {
        std::vector<double> res_(static_cast<std::size_t>(vect.size()));
        for (Eigen::Index i = 0; i < vect.size(); ++i) res_[static_cast<std::size_t>(i)] = static_cast<double>(vect(i));
        return res_;
    };
    std::vector<int> curve_gen_id;
    std::vector<double> curve_p, curve_min_q, curve_max_q;
    for (std::size_t gen_id = 0; gen_id < gen_curves_.size(); ++gen_id) {
        for (const auto & point : gen_curves_[gen_id]) {
            curve_gen_id.push_back(static_cast<int>(gen_id));
            curve_p.push_back(static_cast<double>(point[0]));
            curve_min_q.push_back(static_cast<double>(point[1]));
            curve_max_q.push_back(static_cast<double>(point[2]));
        }
    }

    const auto flatten = [](const std::set<TerminalKey> & keys){
        std::vector<int> res_;
        for(const TerminalKey & key : keys){
            res_.push_back(key.first);
            res_.push_back(key.second);
        }
        return res_;
    };
    LSGrid::StateRes res(version_major,
                            version_medium,
                            version_minor,
                            ls_to_orig,
                            init_vm_pu_,
                            sn_mva_,
                            res_substation,
                            res_line,
                            res_shunt,
                            res_trafo,
                            res_gen,
                            res_load,
                            res_sgen,
                            res_storage,
                            res_hvdc_line,
                            res_svc,
                            _algo.get_name(),
                            _dc_algo.get_name(),
                            res_ac_algo_cfg,
                            res_dc_algo_cfg,
                            init_kwargs_keys,
                            init_kwargs_values,
                            bus_fusion_rep,
                            outer_loops_default_,
                            outer_loop_names,
                            outer_loop_int_params,
                            outer_loop_real_params,
                            outer_driver_int_params,
                            outer_driver_real_params,
                            grid_settings,
                            to_std(gen_reactive_range_max_),
                            to_std(station_reactive_range_max1_),
                            to_std(station_reactive_range_max2_),
                            to_std(gen_raw_target_q_),
                            curve_gen_id,
                            curve_p,
                            curve_min_q,
                            curve_max_q,
                            std::vector<double>{static_cast<double>(setpoint_change_tol_),
                                                static_cast<double>(max_active_power_mismatch_mw_)},
                            cut_off_subs_,
                            flatten(held_off_),
                            flatten(suspended_)
                            );
    return res;
};

void LSGrid::set_state(LSGrid::StateRes & my_state, bool restore_algorithm)
{
    // after loading back, the instance need to be reset anyway
    // TODO see if it's worth the trouble NOT to do it
    algo_controler_.ac_algo_controler().tell_all_changed();
    algo_controler_.dc_algo_controler().tell_all_changed();
    compute_results_ = true;

    // extract data from the state
    std::string version_major = std::get<VERSION_MAJOR_ID>(my_state);
    std::string version_medium = std::get<VERSION_MEDIUM_ID>(my_state);
    std::string version_minor = std::get<VERSION_MINOR_ID>(my_state);
    if((version_major != VERSION_MAJOR )| (version_medium != VERSION_MEDIUM) | (version_minor != VERSION_MINOR))
    {
        std::ostringstream exc_;
        exc_ << "LSGrid::set_state: Wrong version. You tried to load a lightsim2grid model saved with version ";
        exc_ << version_major << "." << version_medium << "." << version_minor;
        exc_ << " while currently using the package on version ";
        exc_ << VERSION_MAJOR << "." << VERSION_MEDIUM << "." << VERSION_MINOR;
        exc_ << "It is not possible. Please reinstall it.";
        throw std::runtime_error(exc_.str());
    }
    const std::vector<int> & ls_to_pp = std::get<LS_TO_ORIG_ID>(my_state);
    init_vm_pu_ = std::get<INIT_VM_PU_ID>(my_state);
    sn_mva_ = std::get<SN_MVA_ID>(my_state);
    // NB slot 6 used to hold the AC family's bus-connectivity photograph: cache
    // metadata, not grid data, and a file is not a trusted source for it. It was
    // written but deliberately never read back. It is gone from the layout
    // entirely now -- a bus entering or leaving the solved system is reported by
    // SubstationContainer's per-bus element counts as it happens. See the note at
    // the end of this function.
    SubstationContainer::StateRes & state_substations = std::get<SUBSTATION_ID>(my_state);
    // powerlines
    LineContainer::StateRes & state_lines = std::get<LINE_ID>(my_state);
    // shunts
    ShuntContainer::StateRes & state_shunts = std::get<SHUNT_ID>(my_state);
    // trafos
    TrafoContainer::StateRes & state_trafos = std::get<TRAFO_ID>(my_state);
    // generators
    GeneratorContainer::StateRes & state_gens = std::get<GEN_ID>(my_state);
    // loads
    LoadContainer::StateRes & state_loads = std::get<LOAD_ID>(my_state);
    // static gen
    SGenContainer::StateRes & state_sgens= std::get<SGEN_ID>(my_state);
    // storage units
    StorageContainer::StateRes & state_storages = std::get<STORAGE_ID>(my_state);
    // hvdc lines
    HvdcLineContainer::StateRes & state_hvdc_lines = std::get<HVDC_ID>(my_state);
    // static var compensators
    SvcContainer::StateRes & state_svcs = std::get<SVC_ID>(my_state);
    // algo configs (scaling/refactor/line-search params)
    auto & state_ac_algo_cfg = std::get<AC_ALGO_CONFIG_ID>(my_state);
    auto & state_dc_algo_cfg = std::get<DC_ALGO_CONFIG_ID>(my_state);
    // relevant kwargs the grid was built with (eg by init_from_pypowsybl)
    const std::vector<std::string> & init_kwargs_keys = std::get<INIT_KWARGS_KEYS_ID>(my_state);
    const std::vector<std::string> & init_kwargs_values = std::get<INIT_KWARGS_VALUES_ID>(my_state);
    // fused-bus representative lookup (see get_bus_fusion_rep())
    const std::vector<int> & bus_fusion_rep = std::get<BUS_FUSION_REP_ID>(my_state);

    // substations
    substations_.set_state(state_substations);
    max_nb_bus_per_sub_ = substations_.nmax_busbar_per_sub();
    n_sub_ = substations_.nb_sub();

    // assign it to this instance -- must run *after* substations_ is restored above,
    // since set_ls_to_orig() validates the vector size against substations_.nb_bus()
    // (on a freshly default-constructed LSGrid, as pickle/binary restore does, that
    // would otherwise still be 0 and any non-empty ls_to_orig would wrongly be
    // rejected as a size mismatch).
    set_ls_to_orig(IntVect::Map(ls_to_pp.data(), ls_to_pp.size()));  // set also _orig_to_ls

    // elements
    // 1. powerlines
    powerlines_.set_state(state_lines);
    // 2. shunts
    shunts_.set_state(state_shunts);
    // 3. trafos
    trafos_.set_state(state_trafos);
    // 4. gen
    generators_.set_state(state_gens);
    // 5. loads
    loads_.set_state(state_loads);
    // 6. static generators
    sgens_.set_state(state_sgens);
    // 7. storage units
    storages_.set_state(state_storages);
    // hvdc lines
    hvdc_lines_.set_state(state_hvdc_lines);
    svcs_.set_state(state_svcs);
    // the detailed topology's terminal lists are derived from the node ids the
    // containers just restored (and not serialized): rebuild them. check_grid()
    // below is what validates those node ids; this only indexes them, and refuses
    // an out-of-range one itself on the way.
    _on_terminal_layout_changed();

    // handle the solver
    reset(true, true, true);
    if (restore_algorithm) {
        _restore_algorithm(_algo, std::get<AC_ALGO_NAME_ID>(my_state), "AC");
        _restore_algorithm(_dc_algo, std::get<DC_ALGO_NAME_ID>(my_state), "DC");

        // algo configs -- must be restored *after* change_algorithm() above,
        // since set_config() operates on the currently-selected concrete solver
        // (same order as the copy constructor). They describe the tuning of the
        // solver we just re-selected, so they are skipped together with it.
        AlgoConfig ac_algo_cfg;
        ac_algo_cfg.int_params = std::get<0>(state_ac_algo_cfg);
        ac_algo_cfg.real_params = std::get<1>(state_ac_algo_cfg);
        set_ac_algo_config(ac_algo_cfg);

        AlgoConfig dc_algo_cfg;
        dc_algo_cfg.int_params = std::get<0>(state_dc_algo_cfg);
        dc_algo_cfg.real_params = std::get<1>(state_dc_algo_cfg);
        set_dc_algo_config(dc_algo_cfg);
    }

    // relevant kwargs the grid was built with (eg by init_from_pypowsybl).
    // The map is serialized as two parallel vectors, whose lengths are stored
    // independently (both in a pickle and in the binary format): a file declaring
    // more keys than values makes the loop below read past the end of
    // init_kwargs_values -- an out-of-bounds read over std::string objects, ie
    // constructing a std::string from whatever the heap holds there. Check first.
    if (init_kwargs_keys.size() != init_kwargs_values.size()) {
        std::ostringstream exc_;
        exc_ << "LSGrid::set_state: the serialized `_init_kwargs` is inconsistent: "
             << init_kwargs_keys.size() << " keys but " << init_kwargs_values.size()
             << " values. They are two parallel vectors and must have the same length.";
        throw std::runtime_error(exc_.str());
    }
    init_kwargs_.clear();
    for (std::size_t i = 0; i < init_kwargs_keys.size(); ++i) {
        init_kwargs_[init_kwargs_keys[i]] = init_kwargs_values[i];
    }

    // fused-bus representative lookup -- must run after substations_ is restored
    // above, same reasoning as set_ls_to_orig() (validates against total_bus()).
    set_bus_fusion_rep(IntVect::Map(bus_fusion_rep.data(), bus_fusion_rep.size()));

    // the outer loops and the driver's parameters, through the same checks as the setters
    // (a crafted file may hold anything): the vectors are parallel, every name known
    {
        const std::vector<std::string> & names = std::get<OUTER_LOOP_NAMES_ID>(my_state);
        const std::vector<std::vector<int> > & int_params = std::get<OUTER_LOOP_INT_PARAMS_ID>(my_state);
        const std::vector<std::vector<double> > & real_params = std::get<OUTER_LOOP_REAL_PARAMS_ID>(my_state);
        const std::vector<int> & driver_int = std::get<OUTER_DRIVER_INT_PARAMS_ID>(my_state);
        const std::vector<double> & driver_real = std::get<OUTER_DRIVER_REAL_PARAMS_ID>(my_state);
        if (names.size() != int_params.size() || names.size() != real_params.size() ||
            driver_int.size() != 2 || driver_real.size() != 3) {
            throw std::runtime_error("LSGrid::set_state: the serialized outer loops are inconsistent "
                                     "(the loop names and their parameters must be parallel, the "
                                     "driver's parameters 2 integers and 3 reals).");
        }
        std::vector<std::shared_ptr<BaseOuterLoop> > loops;
        for (std::size_t i = 0; i < names.size(); ++i) {
            AlgoConfig cfg;
            cfg.int_params = int_params[i];
            cfg.real_params = real_params[i];
            loops.push_back(make_outer_loop(names[i], cfg));
        }
        OuterLoopDriverParams driver;
        driver.max_outer_iterations = driver_int[0];
        driver.voltage_remote_control_robust_mode = driver_int[1] != 0;
        driver.min_realistic_voltage = static_cast<real_type>(driver_real[0]);
        driver.max_realistic_voltage = static_cast<real_type>(driver_real[1]);
        driver.min_nominal_voltage_realistic_check = static_cast<real_type>(driver_real[2]);
        set_outer_loop_driver_params(driver);
        if (std::get<OUTER_LOOPS_DEFAULT_ID>(my_state)) {
            if (!loops.empty()) {
                throw std::runtime_error("LSGrid::set_state: the serialized outer loops are inconsistent "
                                         "(the default list holds no loop of its own).");
            }
            reset_outer_loops();
        } else {
            clear_outer_loops();
            for (const auto & loop : loops) add_outer_loop(loop);
        }
    }

    // the grid-level settings copy() keeps, through their setters (which check the sizes and
    // the reference bus against the grid restored above)
    {
        const std::vector<int> & settings = std::get<GRID_SETTINGS_ID>(my_state);
        if (settings.size() != 13) {
            throw std::runtime_error("LSGrid::set_state: the serialized grid settings are inconsistent "
                                     "(expected 3 flags, the angle reference bus, 5 flags, the displaced angle "
                                     "reference bus, a flag, and the element the angle reference is on).");
        }
        set_keep_vinit_at_group_controlled_buses(settings[0] != 0);
        set_hold_frozen_regulators(settings[1] != 0);
        set_reactive_dispatch_olf(settings[2] != 0);
        // the angle reference and whose choice it is: -1 (none chosen yet), or a bus of the grid
        // restored above (set_angle_ref_bus checks it)
        if (settings[3] == -1) {
            angle_ref_bus_ = -1;
            angle_ref_by_user_ = false;
        } else {
            _check_angle_ref_bus("LSGrid::set_state", settings[3]);
            _choose_angle_ref_bus(settings[3], settings[5] != 0);
        }
        if (!is_terminal_kind(settings[11])) {
            throw std::runtime_error("LSGrid::set_state: unknown type of element for the angle reference.");
        }
        angle_ref_kind_ = static_cast<TerminalKind>(settings[11]);  // (checked with what is regulated)
        angle_ref_el_id_ = settings[12];
        if (settings[9] < -1 || settings[9] >= static_cast<int>(substations_.nb_bus())) {
            throw std::runtime_error("LSGrid::set_state: the serialized displaced angle reference is not a bus "
                                     "of the grid.");
        }
        displaced_angle_ref_bus_ = settings[9];
        displaced_angle_ref_by_user_ = settings[10] != 0;
        set_uniform_voltage_start(settings[4] != 0);
        set_fixed_phasor_slack(settings[6] != 0);
        set_projection_discards_same_bus_branches(settings[7] != 0);
        set_projection_keeps_main_component(settings[8] != 0);
        // substation ids, read by the next projection without another check
        const std::vector<int> & cut_off_subs = std::get<CUT_OFF_SUBS_ID>(my_state);
        for (const int sub_id : cut_off_subs) {
            if (sub_id < 0 || sub_id >= static_cast<int>(substations_.nb_sub())) {
                throw std::runtime_error("LSGrid::set_state: the serialized substations cut off from the main "
                                         "component are inconsistent (no such substation).");
            }
        }
        if (!cut_off_subs.empty() && !projection_keeps_main_component_) {
            throw std::runtime_error("LSGrid::set_state: the serialized substations cut off from the main "
                                     "component are inconsistent (the grid does not keep track of them).");
        }
        cut_off_subs_ = cut_off_subs;
        // read by the next projection without another check too
        const std::vector<int> & held_off = std::get<HELD_OFF_ID>(my_state);
        held_off_.clear();
        if (held_off.size() % 2 != 0 || (!held_off.empty() && !substations_.has_detailed_topology())) {
            throw std::runtime_error("LSGrid::set_state: the serialized terminals held off are inconsistent.");
        }
        for (std::size_t i = 0; i < held_off.size(); i += 2) {
            if (held_off[i] < static_cast<int>(TerminalKind::LOAD) || held_off[i] > static_cast<int>(TerminalKind::HVDC_SIDE_2)) {
                throw std::runtime_error("LSGrid::set_state: the serialized terminals held off are inconsistent "
                                         "(unknown terminal kind).");
            }
            const TerminalKind kind = static_cast<TerminalKind>(held_off[i]);
            const int el_id = held_off[i + 1];
            if (el_id < 0 || el_id >= _nb_of(kind)) {
                throw std::runtime_error("LSGrid::set_state: the serialized terminals held off are inconsistent "
                                         "(no such element).");
            }
            const TerminalState term = _terminal_state(kind, el_id);
            if (term.on || _follows_switches(term)) {
                throw std::runtime_error("LSGrid::set_state: the serialized terminals held off are inconsistent "
                                         "(one of them is connected, or follows its switches).");
            }
            held_off_.insert(_terminal_key(kind, el_id));
        }
        const std::vector<int> & suspended = std::get<SUSPENDED_ID>(my_state);
        suspended_.clear();
        if (suspended.size() % 2 != 0) {
            throw std::runtime_error("LSGrid::set_state: the serialized suspended controls are inconsistent.");
        }
        for (std::size_t i = 0; i < suspended.size(); i += 2) {
            const int el_id = suspended[i + 1];
            if (suspended[i] != static_cast<int>(TerminalKind::HVDC_SIDE_1) || el_id < 0 || el_id >= hvdc_lines_.nb() ||
                hvdc_lines_.get_droop_enabled()[static_cast<std::size_t>(el_id)]) {
                throw std::runtime_error("LSGrid::set_state: the serialized suspended controls are inconsistent "
                                         "(no such control, or it is on).");
            }
            suspended_.insert(TerminalKey(suspended[i], el_id));
        }

        const auto to_eigen = [](const std::vector<double> & vect) {
            RealVect res_(static_cast<Eigen::Index>(vect.size()));
            for (std::size_t i = 0; i < vect.size(); ++i) res_(static_cast<Eigen::Index>(i)) = static_cast<real_type>(vect[i]);
            return res_;
        };
        set_gen_reactive_range_max(to_eigen(std::get<GEN_REACTIVE_RANGE_MAX_ID>(my_state)));
        set_station_reactive_range_max(to_eigen(std::get<STATION_REACTIVE_RANGE_MAX1_ID>(my_state)),
                                       to_eigen(std::get<STATION_REACTIVE_RANGE_MAX2_ID>(my_state)));
        set_gen_raw_target_q(to_eigen(std::get<GEN_RAW_TARGET_Q_ID>(my_state)));

        const std::vector<int> & curve_gen_id = std::get<GEN_CURVE_GEN_ID_ID>(my_state);
        gen_curves_.clear();
        if (!curve_gen_id.empty() || !std::get<GEN_CURVE_P_ID>(my_state).empty() ||
            !std::get<GEN_CURVE_MIN_Q_ID>(my_state).empty() || !std::get<GEN_CURVE_MAX_Q_ID>(my_state).empty()) {
            // saved sorted by generator then by p: the setter's stable sort keeps that order
            set_gen_capability_curves(Eigen::Map<const Eigen::VectorXi>(curve_gen_id.data(), static_cast<Eigen::Index>(curve_gen_id.size())),
                                      to_eigen(std::get<GEN_CURVE_P_ID>(my_state)),
                                      to_eigen(std::get<GEN_CURVE_MIN_Q_ID>(my_state)),
                                      to_eigen(std::get<GEN_CURVE_MAX_Q_ID>(my_state)));
        }
    }

    regulated_index_ready_ = false;  // the containers are new, their regulated buses are not known

    // the grid-level real settings, once the containers they are pushed to are restored
    {
        const std::vector<double> & settings = std::get<GRID_REAL_SETTINGS_ID>(my_state);
        if (settings.size() != 2) {
            throw std::runtime_error("LSGrid::set_state: the serialized grid real settings are inconsistent "
                                     "(expected the set-point change tolerance and the maximum active "
                                     "power mismatch).");
        }
        set_setpoint_change_tol(static_cast<real_type>(settings[0]));
        set_max_active_power_mismatch_mw(static_cast<real_type>(settings[1]));
    }

    // Now that every container has been restored, validate the whole grid: a
    // pickle or binary file is only length-checked while being read, so an
    // out-of-range bus / substation / topo-vector index (or a NaN electrical
    // value) would otherwise slip through and cause an out-of-bounds access on
    // the next powerflow. check_grid() turns that into a clean exception here.
    check_grid();

    // ---- a restored grid always starts cold -------------------------------
    // Enforced at the top of this function, not here: set_state() opens with
    // tell_all_changed() on both families and calls reset(true, true, true) once
    // the containers are in, which clears both families' caches and retires them.
    // This note is here because that is a CONTRACT, not an
    // incidental consequence -- see the "TODO see if it's worth the trouble NOT to
    // do it" sitting on that very reset.
    //
    // Nothing the solvers cache is serialized. Not the bus labelling, not Ybus /
    // Sbus, not the pv-pq split, not the slack weights, not the change-tracking
    // flags. StateRes carries the ELEMENTS; everything else is derived from them,
    // and is rebuilt from them. That should stay true. A cache is a second copy of
    // state that also exists elsewhere, and the moment it is read from a file it
    // becomes a copy nobody can check against the elements it claims to describe:
    // check_grid() above can validate an index against the containers, but it
    // cannot validate "this really is the admittance matrix of this grid", and a
    // matrix that merely LOOKS well-formed would be solved without complaint. A
    // file is not trusted input. Rebuilding costs one assembly, once.
    //
    // There is no longer any cache metadata in the layout at all: BUS_STATUS_ID,
    // the bus-connectivity snapshot, was the last piece and is gone -- so a
    // crafted file has nothing left to poison. Which buses are in the solved
    // system is counted from the restored elements, whose own status IS in the
    // file.
    //
    // Pinned by "a deserialized grid always starts with a cold cache" in
    // src/tests/test_cache_reuse.cpp (tag [serialization]), so that a later attempt
    // to skip the reset above cannot quietly take this guarantee with it.
};

void LSGrid::_restore_algorithm(AlgorithmSelector & algo_selector,
                                const std::string & name,
                                const char * ac_or_dc)
{
    // A name that cannot even be a solver name never was one: the state is
    // corrupted (or was not produced by lightsim2grid). Say so, rather than
    // sending the reader looking for a plugin that never existed.
    if (!is_valid_solver_name(name)) {
        std::ostringstream exc_;
        exc_ << "LSGrid::set_state: the " << ac_or_dc << " solver name read from this state, '"
             << printable(name) << "', is not a valid solver name (" << solver_name_rule()
             << "). This state is corrupted.";
        throw std::runtime_error(exc_.str());
    }
    if (AlgorithmRegistry::instance().is_registered(name)) {
        algo_selector.change_algorithm(name);
        return;
    }
    // The name was resolvable when the grid was saved but is not now. Either the
    // solver comes from a plugin that has not been loaded in this process, or it
    // needs an optional linear-algebra backend (KLU / NICSLU / CKTSO) this build
    // was not compiled with. Say so, and say what to do about it -- the grid data
    // itself is perfectly fine, only the solver choice cannot be honoured.
    // `name` comes straight from the file: escape it (a corrupted one can hold
    // arbitrary bytes, which would make pybind11 raise UnicodeDecodeError while
    // converting what() instead of the RuntimeError we mean to report).
    std::ostringstream exc_;
    exc_ << "LSGrid::set_state: this grid was saved using the " << ac_or_dc
         << " solver '" << printable(name) << "', which is not available here. ";
    if (name.rfind("NR_", 0) == 0 || name.rfind("NRSing_", 0) == 0 ||
        name.rfind("DC_", 0) == 0 || name.rfind("FDPF_", 0) == 0) {
        exc_ << "It looks like a built-in solver relying on an optional linear-algebra "
             << "backend (KLU / NICSLU / CKTSO) that this build of lightsim2grid does not "
             << "include: reinstall lightsim2grid with that support, or re-save the grid "
             << "after selecting a solver available everywhere (eg 'NR_SparseLU'). ";
    } else {
        exc_ << "It is most likely provided by a solver plugin: load it first with "
             << "lightsim2grid.load_algorithm_plugin(<path to the plugin>), then load this "
             << "grid again. ";
    }
    exc_ << "Solvers currently available: ";
    const std::vector<std::string> available = AlgorithmRegistry::instance().available_algorithm_names();
    for (std::size_t i = 0; i < available.size(); ++i) {
        if (i) exc_ << ", ";
        exc_ << "'" << available[i] << "'";
    }
    exc_ << ".";
    throw std::runtime_error(exc_.str());
}

void LSGrid::check_grid() const
{
    // The two grid-wide scalars, before anything else. `set_state` assigns them
    // straight from the serialized state (bypassing the setters), and the loaders take
    // them verbatim from their source file -- `init_from_powermodels` /
    // `init_from_matpower` do `set_sn_mva(float(network["baseMVA"]))`, and
    // `init_from_pandapower` `set_sn_mva(pp_net.sn_mva)`.
    //
    // sn_mva_ is the base power of the whole per-unit system: Sbus is divided by it,
    // every MW / MVar result multiplied back by it, and ac_pf even scales the solver
    // tolerance with it. A degenerate value does not make the powerflow fail, it makes
    // it *quietly wrong*: with sn_mva_ = NaN the DC powerflow reports CONVERGENCE and
    // hands back NaN flows (the built-in solvers' own finiteness guards see a perfectly
    // finite Va -- Bbus does not involve sn_mva -- and the size/finiteness check on the
    // solver output is deliberately reserved for external solvers), and with a negative
    // one it reports a plausible-looking but sign-inverted per-unit system.
    check_positive_finite(sn_mva_, "sn_mva");
    check_positive_finite(init_vm_pu_, "init_vm_pu");

    // The substation container FIRST: it defines nb_bus / nb_sub, the bounds every
    // per-element check below is expressed against, and it carries the per-bus
    // element counts those very ids are used to index. Validating elements against a
    // self-inconsistent substation container would prove nothing.
    substations_.check_valid();

    const int nb_bus = static_cast<int>(substations_.nb_bus());
    const int nb_sub = substations_.nb_sub();

    // Per-container range + finiteness checks. Each container appends the
    // pos_topo_vect entries it carries (an optional field) to the accumulator it is
    // given, for the global permutation check below.
    //
    // Only the containers update_topo() actually walks may contribute to
    // `all_pos_topo_vect`: that vector's own length is the `dim_topo` the permutation
    // is proved against, and update_topo() sizes its caller arrays as
    // `nb loads + nb gens + nb storages + 2 * nb lines + 2 * nb trafos`. Letting a
    // shunt / sgen / svc / hvdc position into the same pot inflates that bound, so a
    // *validated* load position could still be >= the length of the arrays
    // update_topo() indexes with it. Those containers have no position in the grid2op
    // topology vector to begin with (there is no setter for one), so a state carrying
    // one is inconsistent: collect them apart and reject.
    std::vector<int> all_pos_topo_vect;   // elements update_topo() drives
    std::vector<int> pos_topo_vect_not_in_topo;  // must stay empty
    for(const GenericContainer * container : _all_containers()){
        container->check_valid(nb_bus, nb_sub, substations_,
                               container->in_topo_vect() ? all_pos_topo_vect : pos_topo_vect_not_in_topo);
    }
    // No unit able to join the slack has to be connected, nor to exist: the angle reference
    // needs none (angle_ref_bus), and a solve with nothing to share the balancing on reports it
    // as active_power_mismatch (see LSGrid::get_active_power_mismatch).
    if(!pos_topo_vect_not_in_topo.empty())
    {
        throw std::runtime_error(
            "LSGrid::check_grid: a shunt, static generator, svc or hvdc line declares a position "
            "in the grid2op topology vector. Only loads, generators, storage units, powerlines and "
            "transformers are part of that vector (it is what sizes the arrays passed to "
            "update_topo), so this state is inconsistent.");
    }

    // pos_topo_vect is grid2op-specific and optional: it is either set on every
    // topology-participating element or on none. When set, the collected values
    // must be a permutation of [0, dim_topo) -- that is exactly what makes it
    // safe to index the (dim_topo-sized) arrays passed to update_topo(). K here
    // is dim_topo; K distinct values all in [0, K) is precisely a permutation.
    if(!all_pos_topo_vect.empty())
    {
        const int dim_topo = static_cast<int>(all_pos_topo_vect.size());
        std::vector<char> seen(dim_topo, 0);
        for(int pos : all_pos_topo_vect)
        {
            if((pos < 0) || (pos >= dim_topo))
            {
                std::ostringstream exc_;
                exc_ << "LSGrid::check_grid: a position in the topology vector (" << pos
                     << ") is out of range [0, " << dim_topo << "). The pos_topo_vect of all "
                     << "elements must form a permutation of [0, dim_topo).";
                throw std::out_of_range(exc_.str());
            }
            if(seen[pos])
            {
                std::ostringstream exc_;
                exc_ << "LSGrid::check_grid: the position " << pos << " in the topology vector is "
                     << "assigned to more than one element (pos_topo_vect values must be unique).";
                throw std::runtime_error(exc_.str());
            }
            seen[pos] = 1;
        }
    }

    // Bus-id mapping vectors carried alongside the grid. They are never read by the
    // C++ powerflow itself (only by downstream python result views), but they are
    // part of the serialized state, they are sized against the grid, and
    // set_ls_to_orig_internal() indexes _orig_to_ls with the *values* of
    // _ls_to_orig -- so an inconsistent pair is exactly the kind of thing this
    // function exists to reject rather than discover later.
    if(_ls_to_orig.size() != 0)
    {
        if(static_cast<size_t>(_ls_to_orig.size()) != substations_.nb_bus())
        {
            std::ostringstream exc_;
            exc_ << "LSGrid::check_grid: _ls_to_orig has " << _ls_to_orig.size()
                 << " entries while the grid has " << substations_.nb_bus()
                 << " buses (it is indexed by lightsim bus id).";
            throw std::runtime_error(exc_.str());
        }
        check_ls_to_orig_values(_ls_to_orig);
    }
    if(_orig_to_ls.size() != 0)
    {
        const int nb_bus_ls = static_cast<int>(substations_.nb_bus());
        for(Eigen::Index i = 0; i < _orig_to_ls.size(); ++i)
        {
            const int ls_id = _orig_to_ls(i);
            if(ls_id == GenericContainer::_deactivated_bus_id) continue;
            if((ls_id < 0) || (ls_id >= nb_bus_ls))
            {
                std::ostringstream exc_;
                exc_ << "LSGrid::check_grid: _orig_to_ls[" << i << "] = " << ls_id
                     << " is out of range: it must be -1 or a lightsim bus id in [0, "
                     << nb_bus_ls << ").";
                throw std::out_of_range(exc_.str());
            }
        }
    }
    if(_bus_fusion_rep.size() != 0)
    {
        const int nb_bus_ls = static_cast<int>(substations_.nb_bus());
        if(static_cast<size_t>(_bus_fusion_rep.size()) != substations_.nb_bus())
        {
            std::ostringstream exc_;
            exc_ << "LSGrid::check_grid: _bus_fusion_rep has " << _bus_fusion_rep.size()
                 << " entries while the grid has " << substations_.nb_bus() << " buses.";
            throw std::runtime_error(exc_.str());
        }
        for(Eigen::Index i = 0; i < _bus_fusion_rep.size(); ++i)
        {
            const int rep = _bus_fusion_rep(i);
            if((rep < 0) || (rep >= nb_bus_ls))
            {
                std::ostringstream exc_;
                exc_ << "LSGrid::check_grid: _bus_fusion_rep[" << i << "] = " << rep
                     << " is out of range [0, " << nb_bus_ls << "): every bus must be merged into "
                     << "an existing bus (identity for a bus involved in no fusion).";
                throw std::out_of_range(exc_.str());
            }
        }
    }

    // What is regulated exists, and its bus is known: the check below, and the solve, read it.
    // (const, as _ensure_bus_counts is: it computes what the elements already state)
    _check_regulated_elements();
    const_cast<LSGrid *>(this)->_refresh_regulated_buses_if_stale();

    // ... and that no two elements ask one bus for two voltage magnitudes. The solve
    // refuses this too (see _check_vm_targets_agree, called from both entry points into
    // the pre-processing), but a caller validating a grid explicitly -- or loading one
    // from a file, which is set_state's reason for calling this -- should hear it here
    // rather than at the next powerflow.
    _check_vm_targets_agree();

    _has_just_been_init = false;  // reached only when every check passed
}

void LSGrid::save_binary(const std::string & path, bool atomic) const {
    ls2g::save_binary_generic(*this, path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR, atomic);
}

LSGrid LSGrid::load_binary(const std::string & path) {
    return ls2g::load_binary_generic<LSGrid>(path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR);
}

void LSGrid::set_setpoint_change_tol(real_type tol)
{
    if(!std::isfinite(tol) || tol < 0.){
        std::ostringstream exc_;
        exc_ << "LSGrid::set_setpoint_change_tol: the tolerance must be finite and >= 0, found " << tol << ".";
        throw std::runtime_error(exc_.str());
    }
    setpoint_change_tol_ = tol;
    for(GenericContainer * container : _all_containers()) container->set_setpoint_change_tol(tol);
}

void LSGrid::read_binary_state(BinaryArchive & ar, LSGrid::StateRes & state) {
    // the hook an older format would be read in (format 22 was, until format 24 changed the
    // containers' layout): the current one only
    archive_read_value(ar, state);
}

void LSGrid::fixup_binary_state(LSGrid::StateRes & state) {
    // must be defined in this translation unit: the VERSION_* macros here are
    // exactly the ones get_state()/set_state() above are compiled with, so
    // the rewritten fields always pass set_state()'s equality check
    std::get<VERSION_MAJOR_ID>(state) = VERSION_MAJOR;
    std::get<VERSION_MEDIUM_ID>(state) = VERSION_MEDIUM;
    std::get<VERSION_MINOR_ID>(state) = VERSION_MINOR;
}

void LSGrid::set_ls_to_orig(const Eigen::Ref<const IntVect> & ls_to_orig){
    if(ls_to_orig.size() == 0){
        _ls_to_orig = IntVect();
        _orig_to_ls = IntVect();
        return;
    }

    if(static_cast<size_t>(ls_to_orig.size()) != substations_.nb_bus())
        throw std::runtime_error("Impossible to set the converter ls_to_orig: the provided vector has not the same size as the number of bus on the grid.");
    check_ls_to_orig_values(ls_to_orig);
    set_ls_to_orig_internal(ls_to_orig);
}

// Every entry of _ls_to_orig is either -1 ("this lightsim bus has no counterpart in
// the original grid") or an original-grid bus id, which set_ls_to_orig_internal uses
// *as an index* into the _orig_to_ls it allocates. That allocation is sized from
// `lpNorm<Infinity>()`, ie the max ABSOLUTE value, so a negative entry other than -1
// (say -5) sizes the vector from |−5| and then writes at index −5: an out-of-bounds
// heap write. A huge positive entry is the other end of the same problem (`size + 1`
// overflows int for INT_MAX, and even short of that it asks for a multi-gigabyte
// allocation for a handful of buses). Both are rejected here, before any allocation.
// This runs on the python property setter AND on set_state(), ie on every pickle and
// every binary file.
void LSGrid::check_positive_finite(real_type value, const char * name)
{
    // NB `!(value > 0.)`, not `value <= 0.`: every comparison with NaN is false, so the
    // naive form silently accepts a NaN -- which is exactly the value that does the most
    // damage here (see check_grid()).
    if(std::isfinite(value) && (value > 0.)) return;
    std::ostringstream exc_;
    exc_ << "LSGrid: '" << name << "' is " << value
         << "; it must be a finite, strictly positive number.";
    throw std::runtime_error(exc_.str());
}

void LSGrid::check_ls_to_orig_values(const Eigen::Ref<const IntVect> & ls_to_orig)
{
    // an original grid can never have more buses than the biggest vector we could
    // possibly want to allocate for it; keep the bound generous but finite.
    constexpr int max_orig_bus_id = 100000000;  // 100M buses, ~400 MB for _orig_to_ls
    for(Eigen::Index i = 0; i < ls_to_orig.size(); ++i){
        const int el = ls_to_orig(i);
        if(el == GenericContainer::_deactivated_bus_id) continue;  // -1: no counterpart, legal
        if(el < 0){
            std::ostringstream exc_;
            exc_ << "LSGrid::set_ls_to_orig: ls_to_orig[" << i << "] = " << el
                 << " is negative. Entries must be either -1 (this bus has no counterpart in the "
                 << "original grid) or a valid original-grid bus id >= 0 (it is used as an index "
                 << "into the reverse mapping).";
            throw std::out_of_range(exc_.str());
        }
        if(el > max_orig_bus_id){
            std::ostringstream exc_;
            exc_ << "LSGrid::set_ls_to_orig: ls_to_orig[" << i << "] = " << el
                 << " exceeds the maximum supported original-grid bus id (" << max_orig_bus_id
                 << "). The reverse mapping is sized from the largest id, so this would ask for "
                 << "an unreasonable allocation.";
            throw std::out_of_range(exc_.str());
        }
    }
}

void LSGrid::set_orig_to_ls(const Eigen::Ref<const IntVect> & orig_to_ls){
    if(orig_to_ls.size() == 0){
        _ls_to_orig = IntVect();
        _orig_to_ls = IntVect();
        return;
    }
    size_t nb_bus_ls = 0;
    for(const auto el : orig_to_ls){
        if (el != -1) nb_bus_ls += 1;
    }
    if(nb_bus_ls != substations_.nb_bus())
        throw std::runtime_error("Impossible to set the converter orig_to_ls: the number of 'non -1' component in the provided vector does not match the number of buses on the grid.");
    // orig_to_ls[orig_bus_id] is a LIGHTSIM bus id, used below as an index into
    // _ls_to_orig (which has one slot per lightsim bus): validate the range before
    // writing anything, an unchecked entry here is an out-of-bounds heap write.
    for(Eigen::Index i = 0; i < orig_to_ls.size(); ++i){
        const int ls_id = orig_to_ls(i);
        if(ls_id == GenericContainer::_deactivated_bus_id) continue;  // -1: this original bus has no lightsim bus
        if((ls_id < 0) || (static_cast<size_t>(ls_id) >= nb_bus_ls)){
            std::ostringstream exc_;
            exc_ << "LSGrid::set_orig_to_ls: orig_to_ls[" << i << "] = " << ls_id
                 << " is out of range: entries must be either -1 (this original bus has no "
                 << "counterpart in lightsim2grid) or a lightsim bus id in [0, " << nb_bus_ls << ").";
            throw std::out_of_range(exc_.str());
        }
    }
    // _ls_to_orig is the INVERSE of _orig_to_ls: _ls_to_orig[ls_id] == orig_id iff
    // _orig_to_ls[orig_id] == ls_id. Walk the whole input (not just its first
    // nb_bus_ls entries -- the non -1 ones are not necessarily at the front) and
    // index the result by the lightsim id, so the two arrays really are inverses.
    _orig_to_ls = orig_to_ls;
    _ls_to_orig = IntVect::Constant(nb_bus_ls, -1);
    for(Eigen::Index orig_id = 0; orig_id < _orig_to_ls.size(); ++orig_id){
        const int ls_id = _orig_to_ls(orig_id);
        if(ls_id >= 0) _ls_to_orig[ls_id] = static_cast<int>(orig_id);
    }
}

// NB deliberately NOT noexcept -- it allocates, see the declaration in LSGrid.hpp.
void LSGrid::set_ls_to_orig_internal(const Eigen::Ref<const IntVect> & ls_to_orig){
    if(ls_to_orig.size() == 0){
        _ls_to_orig = IntVect();
        _orig_to_ls = IntVect();
        return;
    }
    
    _ls_to_orig = ls_to_orig;
    const auto size = ls_to_orig.lpNorm<Eigen::Infinity>();
    _orig_to_ls = IntVect::Constant(size + 1, -1);
    int i = 0;
    for(auto el : _ls_to_orig){
        if(el != -1) _orig_to_ls[el] = i;
        ++i;
    }
}

//init
void LSGrid::init_bus(unsigned int n_sub,
                         unsigned int n_busbar_per_sub,
                         const Eigen::Ref<const RealVect> & bus_vn_kv,
                         int /*nb_line*/,
                         int /*nb_trafo*/){
    cut_off_subs_.clear();  // ids of the previous substations
    held_off_.clear();
    suspended_.clear();
    _forget_displaced_angle_ref();
    /**
    initialize the bus_vn_kv_ member
    and
    initialize the Ybus_ matrix at the proper shape
    **/
    n_sub_ = n_sub;
    max_nb_bus_per_sub_ = n_busbar_per_sub;
    substations_.init_bus(n_sub_, max_nb_bus_per_sub_,  bus_vn_kv);
    regulated_index_ready_ = false;
    _orig_to_ls = IntVect();
    _ls_to_orig = IntVect();
    _has_just_been_init = true;
}

void LSGrid::reset(bool reset_solver, bool reset_ac, bool reset_dc)
{
    _invalidate_adjoint();
    // A family's solver-side data is ONE object, so "reset the AC side" is one
    // call. What clear() deliberately leaves alone is the two policy flags:
    // `allow_reuse` is the caller's standing choice and a reset is not a request
    // to change it, and `algo_needs_rebuild` belongs to the algorithm, handled
    // below with the algorithms themselves.
    if(reset_ac) ac_cache_.clear();
    if(reset_dc) dc_cache_.clear();

    timer_last_ac_pf_= 0.;
    timer_last_dc_pf_ = 0.;

    algo_controler_.ac_algo_controler().tell_all_changed();
    algo_controler_.dc_algo_controler().tell_all_changed();
    // Retires BOTH caches -- it zeroes `built_for_nb_bus`, which is what
    // `is_consistent` / `unset_changes()` read as "nothing built". Needed even
    // for a family whose data was left in place just above: the controls say
    // everything changed, and the retirement marker must not contradict them.
    prevent_cache_reuse();

    // reset the solvers
    if (reset_solver){
        // The algorithms rebuild from scratch just below, so whatever a previous
        // divergence asked them to redo is moot. Cleared HERE and not
        // unconditionally: with `reset_solver` false they keep their internals,
        // and this flag is then the only thing that will still tell them to
        // rebuild from the cache.
        ac_cache_.algo_needs_rebuild = false;
        dc_cache_.algo_needs_rebuild = false;

        _algo.reset();
        _algo.set_lsgrid(this);
        _algo.tell_solver_control(algo_controler_.ac_algo_controler());

        _dc_algo.reset();
        _dc_algo.set_lsgrid(this);
        _dc_algo.tell_solver_control(algo_controler_.dc_algo_controler());
    }
}

CplxVect LSGrid::ac_pf(const Eigen::Ref<const CplxVect> & Vinit,
                          int max_iter,
                          real_type tol)
{
    auto timer = CustTimer();
    _invalidate_adjoint();  // whatever happens below, the algorithm's last solve is not the one it was
    // a resume point (set_outer_resume_point) is for this solve only, whatever happens to it:
    // taken off the grid before anything below can throw, the checks of the input included.
    // An algorithm without outer loops has nothing to resume, and drops it.
    const std::shared_ptr<const OuterResumePoint> resume_point = std::move(outer_resume_point_);
    outer_resume_point_.reset();
    check_grid_if_just_init();
    _refresh_regulated_buses_if_stale();
    const int nb_bus = static_cast<int>(substations_.nb_bus());
    if(Vinit.size() != nb_bus){
        std::ostringstream exc_;
        exc_ << "LSGrid::ac_pf: Size of the Vinit should be the same as the total number of buses. Currently:  ";
        exc_ << "Vinit: " << Vinit.size() << " and there are " << nb_bus << " buses.";
        exc_ << "(fyi: Components of Vinit corresponding to deactivated bus will be ignored anyway, so you can put whatever you want there).";
        throw std::runtime_error(exc_.str());
    }
    BaseAlgo::check_iter_tol("LSGrid::ac_pf", max_iter, tol);
    if(hvdc_lines_.has_droop_active() && !_algo.supports_hvdc_droop()){
        std::ostringstream exc_;
        exc_ << "LSGrid::ac_pf: the grid counts hvdc lines with the angle-droop (AC emulation) enabled, ";
        exc_ << "which is only supported by the Newton-Raphson algorithms (not by the Gauss-Seidel / ";
        exc_ << "fast-decoupled ones). Please `change_algorithm` or disable the droop.";
        throw std::runtime_error(exc_.str());
    }
    if(!_algo.supports_remote_voltage_control()) _throw_if_voltage_control_needed();
    bool conv = false;
    CplxVect res = CplxVect();

    // reset_results();  // clear the results  No need to do it, results are neceassirly set or reset in post process

    // ---- exception safety, by construction -------------------------------------
    // Everything below -- pre_process_solver, the algorithm, compute_results -- can
    // throw, and half of it writes into `ac_cache_` and into the algorithm as it
    // goes. There is no cheap way to undo that, and nothing that reads the flags
    // could tell a half-built cache from a whole one.
    //
    // So do not try to undo it: make the grid's change tracking say "everything
    // changed" for the duration of the solve, and run the solve off a COPY (a
    // couple of dozen bools -- a handful of register-sized stores; nothing
    // measurable next to the millions of instructions that follow). The copy is what pre_process reads, what the
    // algorithm is told, and what process_results marks as in sync. It becomes the
    // grid's change tracking again only at the publication statement below, which
    // is reachable only if nothing threw.
    //
    // A throw therefore leaves this grid asking for a full rebuild of BOTH families
    // -- `need_reset_solver()` answers true on each -- which is exactly the state a
    // caller must be in after a powerflow died half way through it, and it costs no
    // unwind path, no catch block and no restore code. (An unwind edge in this hot
    // code is not free: the try/catch that used to guard the bus-counting bracket
    // cost 4.9M instructions per solve in code it never ran through.)
    //
    // The flags alone are enough to make the half-built cache unreachable, and they
    // are the only thing touched here for a reason: `built_for_nb_bus` must NOT be
    // zeroed up front, or the next solve's "nothing changed" claim would be checked
    // against a cache it has just been told is inconsistent, and the debug assertion
    // in _pre_process_own_cache would fire on the ordinary success path. Left as it
    // is, it is simply never consulted: `need_reset_solver()` makes _build_into_cache
    // redo every step and _pre_process_own_cache reset the algorithm, and it
    // short-circuits both that assertion and `unset_changes()`, which retires the
    // cache outright.
    DualAlgoControl solve_control = algo_controler_;
    algo_controler_.ac_algo_controler().tell_all_changed();
    algo_controler_.dc_algo_controler().tell_all_changed();

    // pre process the data to define a proper jacobian matrix, the proper voltage vector etc.
    bool is_ac = true;
    CplxVect V = pre_process_solver(Vinit,
                                    solve_control.ac_algo_controler());

    if (_algo.supports_outer_loops()) {
        const std::vector<std::shared_ptr<BaseOuterLoop> > loops = get_outer_loops();
        _algo.set_outer_loops(std::vector<std::shared_ptr<const BaseOuterLoop> >(loops.begin(), loops.end()),
                              outer_driver_params_);
    }

    // the resume point taken above is handed over as a batch row seeded from its "n" solve is:
    // a row that overrides nothing of the grid, resuming from the point. The algorithm keeps a
    // pointer to the row, so it is detached on the way out, a throw included.
    OuterRowView resume_row;
    struct DetachRow {
        AlgorithmSelector * algo = nullptr;
        ~DetachRow() {
            if (algo == nullptr) return;
            try { algo->set_outer_row_view(nullptr); } catch (...) {}  // the algorithm is there: it does not throw
        }
    } detach_row;
    if (resume_point != nullptr && _algo.supports_outer_loops()) {
        resume_row.resume = true;
        resume_row.resume_from = resume_point.get();
        _algo.set_outer_row_view(&resume_row);
        detach_row.algo = &_algo;
    }

    // start the solver
    conv = _algo.compute_pf(
        ac_cache_.mat,
        V,
        ac_cache_.inj,
        ac_cache_.slack_bus_id_solver.as_eigen(),  // was _to_intvect()
        ac_cache_.slack_weights,
        ac_cache_.bus_pv.as_eigen(),  // was _to_intvect()
        ac_cache_.bus_pq.as_eigen(),  // was _to_intvect()
        max_iter,
        tol / sn_mva_);

    // store results (in ac mode) 
    process_results(conv, res, Vinit, true, ac_cache_.id_me_to_solver,
                    solve_control.ac_algo_controler());

    // Nothing threw: publish the working copy. Only now does the grid stop saying
    // "everything changed" -- and it says exactly what the solve consumed, DC
    // included (untouched by an AC solve, so restored as it was).
    algo_controler_ = solve_control;

    timer_last_ac_pf_ = timer.duration();
    // return the vector of complex voltage at each bus
    return res;
};

// ---- reverse-mode differentiation of the last AC powerflow ----------------------------

const LSGrid::AdjointPrep & LSGrid::_prepare_adjoint(const char * fun_name)
{
    if(!_algo.supports_jacobian()){
        std::ostringstream exc_;
        exc_ << "LSGrid::" << fun_name << ": the gradient is read off the Jacobian of an AC "
                "Newton-Raphson, and the AC algorithm of this grid (" << _algo.get_name() << ") builds "
                "none. Use `change_algorithm` (NR_*, NROuter_*, NROuterDist_*).";
        throw std::runtime_error(exc_.str());
    }
    // (an ActivePowerUnbalanced solve converged: its voltages are a solution)
    const bool solved = _has_ac_cache() &&
                        (_algo.get_error() == ErrorType::NoError || _algo.get_error() == ErrorType::ActivePowerUnbalanced) &&
                        _algo.get_V().size() == static_cast<Eigen::Index>(ac_cache_.id_solver_to_me.size());
    if(!solved){
        std::ostringstream exc_;
        exc_ << "LSGrid::" << fun_name << ": there is no converged AC powerflow to differentiate. "
                "Run `ac_pf` first (and check that it converged).";
        throw std::runtime_error(exc_.str());
    }
    // the algorithm holds the system of the last solve, and the grid's AC change tracking
    // is clear exactly while nothing moved since: a stale Jacobian is a wrong gradient
    if(!ac_cache_.allow_reuse || !algo_controler_.ac_algo_controler().nothing_changed()){
        std::ostringstream exc_;
        exc_ << "LSGrid::" << fun_name << ": the grid "
             << (ac_cache_.allow_reuse ? "changed since the last AC powerflow" : "does not track its changes (AC cache reuse is off)")
             << ", so the Jacobian the algorithm holds may not be the one of this grid. Run `ac_pf` "
                "again right before asking for the gradient.";
        throw std::runtime_error(exc_.str());
    }
    // the checks above are made at every call; what follows depends on the solve alone (the
    // grid unchanged, the algorithm untouched since: see _invalidate_adjoint)
    if(!adjoint_prep_.valid){
        _algo.refresh_J_at_solution();
        adjoint_prep_.layout = power_flow_adjoint::gen_v_layout(*this, ac_cache_, ac_cache_.voltage_control);
        adjoint_prep_.info.clear();  // every list: an algorithm built against an older header clears its own
        _algo.get_adjoint_solve_info(adjoint_prep_.layout.vm_buses, adjoint_prep_.info);
        adjoint_prep_.theta_col = _algo.get_theta_to_J_col_python();
        adjoint_prep_.vm_col = _algo.get_vm_to_J_col_python();
        {
            const IntVect p_row = _algo.get_p_to_J_row_python();
            const Eigen::Index nb_gen = static_cast<Eigen::Index>(generators_.nb());
            adjoint_prep_.gen_p_row = IntVect::Constant(nb_gen, -1);
            for(Eigen::Index g = 0; g < nb_gen; ++g){
                const int bus_me = generators_.get_bus(static_cast<int>(g)).cast_int();
                if(bus_me < 0) continue;   // disconnected
                const int bus_solver = ac_cache_.id_me_to_solver[bus_me].cast_int();
                if(bus_solver < 0 || bus_solver >= p_row.size()) continue;
                adjoint_prep_.gen_p_row[g] = p_row[bus_solver];
            }
        }
        adjoint_prep_.gen_v_map = power_flow_adjoint::gen_v_solve_map(adjoint_prep_.layout, adjoint_prep_.info,
                                                                      adjoint_prep_.vm_col, _algo.get_group_v_row());
        adjoint_prep_.identity_rows.clear();
        power_flow_adjoint::identity_rows(adjoint_prep_.info, nullptr, _algo.get_p_to_J_row_python(),
                                          _algo.get_q_to_J_row_python(), adjoint_prep_.identity_rows);
        adjoint_prep_.transposed_solve = AdjointPrep::TransposedSolve::Undecided;  // J was just refilled
        adjoint_prep_.valid = true;
    }
    return adjoint_prep_;
}

int LSGrid::dim_J()
{
    _prepare_adjoint("dim_J");
    return static_cast<int>(_algo.get_J().rows());
}

IntVect LSGrid::get_theta_col_of_bus()
{
    _prepare_adjoint("get_theta_col_of_bus");
    return power_flow_adjoint::bus_map_to_grid(ac_cache_, _algo.get_theta_to_J_col_python());
}

IntVect LSGrid::get_vm_col_of_bus()
{
    const AdjointPrep & prep = _prepare_adjoint("get_vm_col_of_bus");
    return power_flow_adjoint::bus_map_to_grid(ac_cache_, prep.vm_col);
}

IntVect LSGrid::get_p_row_of_bus()
{
    _prepare_adjoint("get_p_row_of_bus");
    return power_flow_adjoint::bus_map_to_grid(ac_cache_, _algo.get_p_to_J_row_python());
}

IntVect LSGrid::get_q_row_of_bus()
{
    _prepare_adjoint("get_q_row_of_bus");
    return power_flow_adjoint::bus_map_to_grid(ac_cache_, _algo.get_q_to_J_row_python());
}

void LSGrid::_solve_JT_block(RealMat & B, const char * fun_name)
{
    const AdjointPrep & prep = adjoint_prep_;
    const Eigen::Ref<const Eigen::SparseMatrix<real_type> > J = _algo.get_J();
    const Eigen::Index dim = J.rows();
    const Eigen::Index k = B.cols();

    // The algorithm's own linear solver analyzed this pattern in the forward solve, and
    // _prepare_adjoint only changed J's values: one refactorization, made by the first call
    // and kept for the next ones (see AdjointPrep), serves every right-hand side, all of
    // them in one block where the linear solver can (CAN_SOLVE_MAT).
    using TransposedSolve = AdjointPrep::TransposedSolve;
    if(adjoint_prep_.transposed_solve == TransposedSolve::Undecided){
        adjoint_prep_.transposed_solve = _algo.refactorize_J_at_solution() ? TransposedSolve::AlgoFactorization
                                                                           : TransposedSolve::Separate;
    }
    if(adjoint_prep_.transposed_solve == TransposedSolve::AlgoFactorization){
        RealMat X = B;   // left as it was if the solve fails half way
        if(_algo.solve_J_transpose(X)){
            // the multipliers of the equations frozen to the identity, dropped as
            // BatchAdjoint does (see there)
            for(int eq : prep.identity_rows){
                if(eq >= 0 && eq < dim) X.row(eq).setZero();
            }
            B = std::move(X);
            return;
        }
        adjoint_prep_.transposed_solve = TransposedSolve::Separate;
    }

    // An algorithm that cannot (or a refactorization that failed): a linear solver of its
    // own, analyzed and factorized here. One system, k right-hand sides: BatchAdjoint's
    // single row with k directions laid end to end, which is exactly B's columns read flat
    BatchAdjoint adjoint;
    adjoint.allocate(1, J);
    adjoint.store_row(0, J);
    const AdjointMat flat = Eigen::Map<const AdjointMat>(B.data(), 1, k * dim);
    const std::vector<std::vector<int> > identity(1, prep.identity_rows);
    std::vector<char> ok;
    const AdjointMat lambda = adjoint.solve_JT(flat, identity, 1, ok);
    if(ok.empty() || !ok[0]){
        throw std::runtime_error(std::string("LSGrid::") + fun_name + ": the transposed system could not be "
                                 "solved (the Jacobian of the last solve is singular).");
    }
    B = Eigen::Map<const RealMat>(lambda.data(), dim, k);
}

LSGrid::AdjointMat LSGrid::solve_JT(const Eigen::Ref<const AdjointMat> & xbar)
{
    _prepare_adjoint("solve_JT");
    const Eigen::Index dim = _algo.get_J().rows();
    if(xbar.cols() != dim || xbar.rows() == 0){
        std::ostringstream exc_;
        exc_ << "LSGrid::solve_JT: xbar must be (k, dim_J) = (k, " << dim << "), k >= 1, got ("
             << xbar.rows() << ", " << xbar.cols() << ").";
        throw std::runtime_error(exc_.str());
    }
    RealMat B = xbar.transpose();   // one cotangent per column
    _solve_JT_block(B, "solve_JT");
    return B.transpose();
}

std::tuple<LSGrid::AdjointMat, LSGrid::AdjointMat> LSGrid::sensitivities_JT(
    const Eigen::Ref<const AdjointCplxMat> & grad_V,
    const Eigen::Ref<const AdjointMat> & xbar)
{
    const AdjointPrep & prep = _prepare_adjoint("sensitivities_JT");
    const Eigen::Index dim = _algo.get_J().rows();
    const auto me_to_solver = ac_cache_.id_me_to_solver.as_eigen();
    const Eigen::Index nb_bus = me_to_solver.size();
    const Eigen::Index k_v = grad_V.rows();
    const Eigen::Index k_x = xbar.rows();
    if((k_v > 0 && grad_V.cols() != nb_bus) || (k_x > 0 && xbar.cols() != dim) || k_v + k_x == 0){
        std::ostringstream exc_;
        exc_ << "LSGrid::sensitivities_JT: grad_V must be (k_v, nb_bus) = (k_v, " << nb_bus << ") and xbar "
                "(k_x, dim_J) = (k_x, " << dim << "), k_v + k_x >= 1, got (" << grad_V.rows() << ", "
             << grad_V.cols() << ") and (" << xbar.rows() << ", " << xbar.cols() << ").";
        throw std::runtime_error(exc_.str());
    }
    const Eigen::Ref<const CplxVect> V = _algo.get_V();   // solver buses

    // the cotangents in the Jacobian's columns, one per column of B: grad_V's rows projected
    // on the angle and magnitude unknowns, then xbar's rows as they are
    // (row by row: a row of grad_V and a column of B are each contiguous)
    struct BusCols { Eigen::Index bus_me; int th, vm; cplx_type conj_v, conj_u; };
    std::vector<BusCols> bus_cols;
    bus_cols.reserve(static_cast<std::size_t>(nb_bus));
    for(Eigen::Index bus_me = 0; bus_me < nb_bus; ++bus_me){
        const int bus = me_to_solver[bus_me];
        if(bus < 0) continue;
        const int th = bus < prep.theta_col.size() ? prep.theta_col[bus] : -1;
        const int vm = bus < prep.vm_col.size() ? prep.vm_col[bus] : -1;
        if(th < 0 && vm < 0) continue;
        const cplx_type v = V(bus);
        bus_cols.push_back(BusCols{bus_me, th, vm, std::conj(v), std::conj(v / std::abs(v))});
    }
    RealMat B = RealMat::Zero(dim, k_v + k_x);
    for(Eigen::Index r = 0; r < k_v; ++r){
        real_type * col = B.col(r).data();
        for(const BusCols & bc : bus_cols){
            const cplx_type gv = grad_V(r, bc.bus_me);
            if(bc.th >= 0) col[bc.th] = (bc.conj_v * gv).imag();
            if(bc.vm >= 0) col[bc.vm] = (bc.conj_u * gv).real();
        }
    }
    if(k_x > 0) B.rightCols(k_x) = xbar.transpose();

    _solve_JT_block(B, "sensitivities_JT");

    const Eigen::Index nb_gen = prep.gen_p_row.size();
    AdjointMat d_gen_p = AdjointMat::Zero(k_v + k_x, nb_gen);
    AdjointMat d_gen_v = AdjointMat::Zero(k_v + k_x, nb_gen);
    const auto solver_to_me = ac_cache_.id_solver_to_me.as_eigen();
    for(Eigen::Index r = 0; r < k_v + k_x; ++r){
        const real_type * lambda = B.col(r).data();
        // gen_p: lambda at the P row of its bus, per MW, plus what that row does not carry
        for(Eigen::Index g = 0; g < nb_gen; ++g){
            const int row = prep.gen_p_row[g];
            if(row >= 0) d_gen_p(r, g) = lambda[row] / sn_mva_;
        }
        power_flow_adjoint::gen_p_indirect(prep.info, lambda, d_gen_p.row(r).data(), nb_gen);
        // gen_v: the indirect half, then (for an output given on the voltages) the direct
        // one, the set-point's own effect on the magnitude of the bus it fixes
        power_flow_adjoint::gen_v_indirect(prep.gen_v_map, prep.info, lambda, d_gen_v.row(r).data());
        if(r >= k_v) continue;
        for(Eigen::Index g = 0; g < nb_gen; ++g){
            const real_type share = prep.gen_v_map.share[g];
            const int bus = prep.layout.target_bus[g];
            if(share == 0. || bus < 0) continue;
            const cplx_type v = V(bus);
            d_gen_v(r, g) += (std::conj(v / std::abs(v)) * grad_V(r, solver_to_me[bus])).real() * share;
        }
    }
    return std::make_tuple(std::move(d_gen_p), std::move(d_gen_v));
}

RealVect LSGrid::gen_v_indirect_grad(const Eigen::Ref<const RealVect> & lambda)
{
    const AdjointPrep & prep = _prepare_adjoint("gen_v_indirect_grad");
    if(lambda.size() != _algo.get_J().rows()){
        throw std::runtime_error("LSGrid::gen_v_indirect_grad: lambda must have dim_J entries: pass what solve_JT returned.");
    }
    // lambda is read where it lies: a Ref to a vector is contiguous
    RealVect res = RealVect::Zero(prep.gen_v_map.share.size());
    power_flow_adjoint::gen_v_indirect(prep.gen_v_map, prep.info, lambda.data(), res.data());
    return res;
}

RealVect LSGrid::gen_p_indirect_grad(const Eigen::Ref<const RealVect> & lambda)
{
    const AdjointPrep & prep = _prepare_adjoint("gen_p_indirect_grad");
    if(lambda.size() != _algo.get_J().rows()){
        throw std::runtime_error("LSGrid::gen_p_indirect_grad: lambda must have dim_J entries: pass what solve_JT returned.");
    }
    const Eigen::Index nb_gen = static_cast<Eigen::Index>(generators_.nb());
    RealVect res = RealVect::Zero(nb_gen);
    power_flow_adjoint::gen_p_indirect(prep.info, lambda.data(), res.data(), nb_gen);
    return res;
}

RealVect LSGrid::_p_terms_indirect_grad(const Eigen::Ref<const RealVect> & lambda, bool load, const char * fun_name)
{
    const AdjointPrep & prep = _prepare_adjoint(fun_name);
    if(lambda.size() != _algo.get_J().rows()){
        throw std::runtime_error(std::string("LSGrid::") + fun_name + ": lambda must have dim_J entries: pass what solve_JT returned.");
    }
    const Eigen::Index nb_el = static_cast<Eigen::Index>(load ? loads_.nb() : sgens_.nb());
    RealVect res = RealVect::Zero(nb_el);
    power_flow_adjoint::p_terms_indirect(load ? prep.info.load_p_terms : prep.info.sgen_p_terms,
                                         lambda.data(), res.data(), nb_el);
    return res;
}

IntVect LSGrid::get_gen_v_target_bus()
{
    const AdjointPrep & prep = _prepare_adjoint("get_gen_v_target_bus");
    return power_flow_adjoint::target_bus_to_grid(ac_cache_, prep.layout.target_bus);
}

RealVect LSGrid::get_gen_v_share()
{
    return _prepare_adjoint("get_gen_v_share").gen_v_map.share;
}

std::tuple<IntVect, Eigen::Matrix<cplx_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> >
LSGrid::get_outer_trafo_admittances() const
{
    OuterEndState end_state;
    _algo.get_outer_end_state(end_state);
    const std::vector<std::pair<int, std::array<cplx_type, 4> > > blocks =
        trafos_.moved_tap_blocks(trafos_.moved_taps(false, end_state.ratio_tap), trafos_.moved_taps(true, end_state.phase_tap));
    IntVect ids(static_cast<Eigen::Index>(blocks.size()));
    Eigen::Matrix<cplx_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> res(static_cast<Eigen::Index>(blocks.size()), 4);
    for(std::size_t k = 0; k < blocks.size(); ++k){
        ids[static_cast<Eigen::Index>(k)] = blocks[k].first;
        for(int c = 0; c < 4; ++c) res(static_cast<Eigen::Index>(k), c) = blocks[k].second[static_cast<std::size_t>(c)];
    }
    return std::make_tuple(ids, res);
}

void LSGrid::fill_hvdc_droop_solver_data(HvdcDroopSolverData & data, bool ac) const
{
    data.clear();
    const int nb_hvdc = static_cast<int>(hvdc_lines_.nb());
    if(nb_hvdc == 0) return;
    const SolverBusIdVect & id_me_to_solver = ac ? ac_cache_.id_me_to_solver : dc_cache_.id_me_to_solver;
    const std::vector<bool> & droop_enabled = hvdc_lines_.get_droop_enabled();
    const std::vector<bool> & status_global = hvdc_lines_.get_status_global();
    std::vector<int> indices;
    indices.reserve(nb_hvdc);
    for(int hvdc_id = 0; hvdc_id < nb_hvdc; ++hvdc_id){
        if(!droop_enabled[hvdc_id] || !status_global[hvdc_id]) continue;
        indices.push_back(hvdc_id);
    }
    const int nb_droop = static_cast<int>(indices.size());
    if(nb_droop == 0) return;
    data.bus1 = Eigen::VectorXi(nb_droop);
    data.bus2 = Eigen::VectorXi(nb_droop);
    data.status = Eigen::VectorXi(nb_droop);
    data.p0 = RealVect(nb_droop);
    data.k = RealVect(nb_droop);
    data.lf1 = RealVect(nb_droop);
    data.lf2 = RealVect(nb_droop);
    data.r = RealVect(nb_droop);
    data.pmax12 = RealVect(nb_droop);
    data.pmax21 = RealVect(nb_droop);
    data.connected1.assign(nb_droop, true);
    data.connected2.assign(nb_droop, true);
    data.hvdc_id = indices;
    for(int pos = 0; pos < nb_droop; ++pos){
        const int hvdc_id = indices[pos];
        // angle-droop ("AC emulation") needs both remote angles: this must never
        // happen (HvdcLineContainer::_on_connectivity_changed drops the droop of
        // a line left half-open, whatever the path, and
        // disconnect_if_not_in_main_component does the same), but enforce it explicitly rather than
        // silently indexing id_me_to_solver with the open side's bus id (-1) below.
        if(!hvdc_lines_.get_connected_side_1(hvdc_id) || !hvdc_lines_.get_connected_side_2(hvdc_id)){
            std::ostringstream exc_;
            exc_ << "LSGrid::fill_hvdc_droop_solver_data: hvdc line with id ";
            exc_ << hvdc_id;
            exc_ << " has angle-droop enabled while half-open (one side "
                    "disconnected) -- this should never happen, disable_droop "
                    "must be called whenever a side is opened.";
            throw std::runtime_error(exc_.str());
        }
        const GlobalBusId bus_1 = hvdc_lines_.get_bus_side_1(hvdc_id);
        const GlobalBusId bus_2 = hvdc_lines_.get_bus_side_2(hvdc_id);
        const SolverBusId bus_1_solver = id_me_to_solver[bus_1.cast_int()];
        const SolverBusId bus_2_solver = id_me_to_solver[bus_2.cast_int()];
        if((bus_1_solver.cast_int() == GenericContainer::_deactivated_bus_id) ||
           (bus_2_solver.cast_int() == GenericContainer::_deactivated_bus_id)){
            std::ostringstream exc_;
            exc_ << "LSGrid::fill_hvdc_droop_solver_data: hvdc line with id ";
            exc_ << hvdc_id;
            exc_ << " is connected to a disconnected bus while being connected to the grid.";
            throw std::runtime_error(exc_.str());
        }
        data.bus1(pos) = bus_1_solver.cast_int();
        data.bus2(pos) = bus_2_solver.cast_int();
        data.status(pos) = hvdc_lines_.get_status_droop(hvdc_id);
        data.p0(pos) = hvdc_lines_.get_droop_p0_mw(hvdc_id) / sn_mva_;
        data.k(pos) = hvdc_lines_.get_droop_k_mw_per_rad(hvdc_id) / sn_mva_;
        data.lf1(pos) = hvdc_lines_.get_loss_factor_side_1(hvdc_id);
        data.lf2(pos) = hvdc_lines_.get_loss_factor_side_2(hvdc_id);
        const real_type v_nom = hvdc_lines_.get_nominal_v_kv(hvdc_id);
        data.r(pos) = (v_nom > 0.) ? hvdc_lines_.get_r_ohm(hvdc_id) * sn_mva_ / (v_nom * v_nom) : 0.;
        data.pmax12(pos) = hvdc_lines_.get_pmax_1to2_mw(hvdc_id) / sn_mva_;
        data.pmax21(pos) = hvdc_lines_.get_pmax_2to1_mw(hvdc_id) / sn_mva_;
        // status_global[hvdc_id] being true only guarantees at least ONE side
        // is in the main synchronous component (see
        // disconnect_if_not_in_main_component) -- the OTHER side may be
        // individually open. bus1/bus2 solver ids stay valid either way (the
        // AC bus itself, not the converter, is what id_me_to_solver maps),
        // but the theta-dependent flow into an open side is meaningless.
        data.connected1[pos] = hvdc_lines_.get_connected_side_1(hvdc_id);
        data.connected2[pos] = hvdc_lines_.get_connected_side_2(hvdc_id);
    }
}

void fill_hvdc_droop_data_from_grid(const LSGrid * lsgrid_ptr, HvdcDroopSolverData & data, bool ac)
{
    data.clear();
    if(lsgrid_ptr != nullptr) lsgrid_ptr->fill_hvdc_droop_solver_data(data, ac);
}

// ---------------------------------------------------------------------------
// The three voltage-control queries below are the SAME object seen from three
// altitudes (VoltageControlPlan: the group layout, the split built on it with the
// slack buses that are PQ, and the controller list built on both). A powerflow does not come
// through here at all: _build_into_cache builds ONE plan into the cache, and the
// NR extensions read that one (see get_ac_voltage_control_plan).
//
// What is left here is the on-demand form: a fresh plan, built and thrown away,
// for callers outside a solve -- the python-facing ground truth, and the tests
// that ask the question of a grid that has not solved yet. Correct at any time,
// and priced accordingly: it walks every generator and every SVC of the grid.
// ---------------------------------------------------------------------------

void LSGrid::fill_voltage_control_solver_data(VoltageControlSolverData & data, bool ac) const
{
    data.clear();
    if(!ac) return;  // DC: no voltage control (no-op, SVC contributes nothing)
    VoltageControlPlan plan;
    plan.build_groups(_voltage_regulators(), true, hold_frozen_regulators_, &group_held_buses_);
    // layer 2 for the slack buses' voltage role; the split itself is the cache's
    SolverBusIdVect bus_pv, bus_pq;
    plan.build_pv_pq(_pv_capable_containers(), ac_cache_.id_me_to_solver, ac_cache_.id_solver_to_me,
                     ac_cache_.slack_bus_id_solver, bus_pv, bus_pq);
    plan.build_controllers(_voltage_regulators(),
                           ac_cache_.id_me_to_solver, ac_cache_.id_solver_to_me,
                           ac_cache_.bus_pq,
                           sn_mva_, hold_frozen_regulators_, _holds_svc_monitors(_algo.supports_outer_loops()));
    data = plan.controllers();
}

void LSGrid::_throw_if_voltage_control_needed() const
{
    // The selected algorithm has no bordered block (fast-decoupled, Gauss-Seidel, a
    // plugin that does not claim the capability). Silently dropping the controllers
    // would not be a slower answer, it would be a WRONG one and a plausible-looking
    // one: taking the regulated bus out of PV leaves nothing pinning its magnitude,
    // and the solve converges somewhere else entirely (measured at 0.36 pu away on a
    // case118 with eight control groups). Leaving the bus PV instead is no better --
    // the setpoint would be applied to the wrong bus.
    //
    // Nor is there an honest way to rewrite the grid on the caller's behalf: turning
    // the regulator off changes the reactive dispatch, and pointing it at its own bus
    // needs a setpoint nobody has (the one it carries is the target for a DIFFERENT
    // bus). So: refuse, and name everything affected so the caller can decide.
    VoltageControlPlan plan;
    plan.build_groups(_voltage_regulators());
    const VoltageControlPlan::Unsupported bad = plan.list_unsupported(_voltage_regulators());
    if(bad.empty()) return;

    std::ostringstream exc_;
    exc_ << "LSGrid::ac_pf: this grid uses voltage control that only the Newton-Raphson "
            "algorithms implement (a generator, a storage unit or an hvdc converter station "
            "regulating a bus other than its own, several machines regulating the same bus, or a "
            "voltage-mode SVC), and the selected algorithm '" << _algo.get_name()
         << "' does not. Concerned elements:";
    if(!bad.gen_ids.empty()){
        exc_ << " generator(s)";
        for(int gen_id : bad.gen_ids) exc_ << " " << gen_id;
        exc_ << " (regulating a remote bus);";
    }
    if(!bad.svc_ids.empty()){
        exc_ << " SVC(s)";
        for(int svc_id : bad.svc_ids) exc_ << " " << svc_id;
        exc_ << " (voltage mode);";
    }
    if(!bad.storage_ids.empty()){
        exc_ << " storage unit(s)";
        for(int storage_id : bad.storage_ids) exc_ << " " << storage_id;
        exc_ << " (enrolled in a control group);";
    }
    if(!bad.station_ids.empty()){
        exc_ << " hvdc converter station(s)";
        for(const auto & station : bad.station_ids) exc_ << " " << station.first << "/side" << station.second;
        exc_ << " (enrolled in a control group);";
    }
    exc_ << " Please `change_algorithm` to a Newton-Raphson one, or take those elements "
            "out of voltage control (`set_gen_regulated_element` and its siblings back to ITSELF, or "
            "turn the regulator / the SVC off) -- lightsim2grid will not do it for you, "
            "because either choice changes the answer.";
    throw std::runtime_error(exc_.str());
}

std::set<int> LSGrid::get_group_controlled_buses() const
{
    VoltageControlPlan plan;
    plan.build_groups(_voltage_regulators(), true, hold_frozen_regulators_, &group_held_buses_);
    return plan.group_controlled_buses();
}

void LSGrid::plan_voltage_control(const SolverBusLayout & layout, std::vector<bool> alive,
                                  const std::set<int> & group_held, VoltageControlPlan & plan)
{
    GenericContainer::check_size(alive, static_cast<int>(total_bus()), "alive");
    if(std::find(alive.begin(), alive.end(), false) != alive.end()){
        for(GenericContainer * container : _all_containers()) container->disconnect_if_not_in_main_component(alive, substations_, algo_controler_);
    }
    _refresh_regulated_buses();
    // the grid's own groups first: what they refuse, a powerflow refuses
    const std::set<int> none;
    for(const std::set<int> * also : {&none, &group_held}){
        SolverBusIdVect bus_pv, bus_pq;
        plan.build_groups(_voltage_regulators(), true, hold_frozen_regulators_, also);
        plan.build_pv_pq(_pv_capable_containers(), layout.id_me_to_solver, layout.id_solver_to_me,
                         layout.slack_bus_id_solver, bus_pv, bus_pq);
        plan.build_controllers(_voltage_regulators(), layout.id_me_to_solver, layout.id_solver_to_me, bus_pq,
                               sn_mva_, hold_frozen_regulators_, false, false);
    }
}

std::set<int> LSGrid::get_pq_slack_solver_buses() const
{
    // layers 1 and 2 only: this answer does not need the controller list, and building
    // it here would make a query that cannot fail start throwing on a configuration the
    // bordered formulation cannot express.
    VoltageControlPlan plan;
    plan.build_groups(_voltage_regulators(), true, hold_frozen_regulators_, &group_held_buses_);
    SolverBusIdVect bus_pv, bus_pq;
    plan.build_pv_pq(_pv_capable_containers(), ac_cache_.id_me_to_solver, ac_cache_.id_solver_to_me,
                     ac_cache_.slack_bus_id_solver, bus_pv, bus_pq);
    return plan.pq_slack_buses();
}

void LSGrid::check_solution_q_values_onegen(Eigen::Ref<CplxVect> res,
                                               int bus_id,
                                               real_type min_q_mvar,
                                               real_type max_q_mvar,
                                               bool check_q_limits) const{
    if(check_q_limits)
    {
        // i need to check the reactive can be absorbed / produced by the generator
        real_type new_q = BaseConstants::my_zero_;
        real_type react_this_bus = std::imag(res.coeff(bus_id));
        if((react_this_bus >= min_q_mvar) && (react_this_bus <= max_q_mvar))
        {
            // this generator is able to handle all reactive
            new_q = BaseConstants::my_zero_;
        }else if(react_this_bus < min_q_mvar){
            // generator cannot absorb enough reactive power
            new_q = react_this_bus - min_q_mvar; //ex. need -50, qmin is -30, remains: (-50) - (-30) = -20 MVAr
        }else{
            // generator cannot produce enough reactive power
            new_q = react_this_bus - max_q_mvar;  // ex. need 50, qmax is 30, remains: 50 - 30 = 20 MVAr
        }
        res.coeffRef(bus_id) = {std::real(res.coeff(bus_id)), new_q};
    }else{
        // the q value for the bus at which the generator is connected will be 0
        res.coeffRef(bus_id) = {std::real(res.coeff(bus_id)), BaseConstants::my_zero_};
    }
}

void LSGrid::check_solution_q_values(Eigen::Ref<CplxVect> res, bool check_q_limits) const{
    // test for iterator though generators
    for(const auto & gen: generators_)
    {
        if(!gen.connected)
        {
            // the generator is disconnected, I do nothing
            continue;
        }
        // Only a voltage-regulating generator has a genuinely FREE Q at its own bus in
        // the real NR system (GeneratorContainer::fillSbus never stamps Q there, local
        // or remote control alike -- see fillpv / the VoltageControl extension). A
        // non-regulating (fixed PQ) generator's Q is deterministic and already part of
        // Sbus, so masking it here would hide a real mismatch instead of correctly
        // reporting "this bus's Q is free, don't judge it".
        if(gen.voltage_regulator_state == VoltageRegulatorState::ON){
            check_solution_q_values_onegen(res, gen.bus_id, gen.min_q_mvar, gen.max_q_mvar, check_q_limits);
        }

        // if(gen.id == gen_slackbus_)
        if(gen.is_slack)
        {
            // slack bus, by definition, can handle all active value
            // This is probably not the case with distributed slack !
            res.coeffRef(gen.bus_id) = {BaseConstants::my_zero_, std::imag(res.coeff(gen.bus_id))};
        }
    }

    // ... and the voltage-regulating storage units, a PV bus exactly like a local
    // generator's: their reactive output is free (StorageContainer::_fillSbus does
    // not stamp it), a non-regulating unit's is real Sbus data
    for(const auto & sto: storages_)
    {
        if(!sto.connected) continue;
        if(sto.voltage_regulator_state == VoltageRegulatorState::ON){
            check_solution_q_values_onegen(res, sto.bus_id, sto.min_q_mvar, sto.max_q_mvar, check_q_limits);
        }
        // a storage unit taking part in the distributed slack absorbs active power at
        // its bus, exactly like a slack generator
        if(sto.is_slack){
            res.coeffRef(sto.bus_id) = {BaseConstants::my_zero_, std::imag(res.coeff(sto.bus_id))};
        }
    }

    // then do the same for the hvdc converter stations
    for(const auto & hvdc: hvdc_lines_)
    {
        if(!hvdc.connected_global)
        {
            // the hvdc line is disconnected, I do nothing
            continue;
        }
        const auto & station_1 = hvdc.station_side_1;
        const auto & station_2 = hvdc.station_side_2;
        // a side may be open while the line is still connected_global (a line whose
        // remote converter is in another synchronous component, see
        // HvdcLineContainer::disconnect_if_not_in_main_component): skip the open side.
        // Same "only mask a genuinely free Q" reasoning as for generators above: a
        // fixed-Q / power-factor (LCC) station's Q is real Sbus data, not a free
        // variable -- see ConverterStationContainer::fillSbus_station.
        if(station_1.connected && station_1.voltage_regulator_state == VoltageRegulatorState::ON)
            check_solution_q_values_onegen(res, station_1.bus_id, station_1.min_q_mvar, station_1.max_q_mvar, check_q_limits);
        if(station_2.connected && station_2.voltage_regulator_state == VoltageRegulatorState::ON)
            check_solution_q_values_onegen(res, station_2.bus_id, station_2.min_q_mvar, station_2.max_q_mvar, check_q_limits);
    }

    // ... and the VOLTAGE-mode static var compensators: their reactive injection is
    // solved by the VoltageControl extension (not stamped in Sbus), so the reactive
    // mismatch at their bus must be absorbed. SVC reactive limits are NEVER enforced.
    for(const auto & svc: svcs_)
    {
        if(!svc.connected) continue;
        if(svc.voltage_regulator_state != VoltageRegulatorState::ON) continue;  // REACTIVE_POWER is in Sbus
        check_solution_q_values_onegen(res, svc.bus_id, 0., 0., false);  // never enforce SVC limits
    }
}

CplxVect LSGrid::check_solution(const Eigen::Ref<const CplxVect> & V_proposed, bool check_q_limits)
{
    check_grid_if_just_init();
    _refresh_regulated_buses_if_stale();
    // pre process the data to define a proper jacobian matrix, the proper voltage vector etc.
    const int nb_bus = static_cast<int>(V_proposed.size());
    bool is_ac = true;
    AlgoControl reset_solver;
    // `AlgoControl`'s own default constructor already asks for a full rebuild
    // (`need_reset_solver_=true`) -- only downgrade that to "nothing changed" once the
    // AC solver bus mapping has actually been built at least once (by a prior
    // `ac_pf`/`dc_pf`/`check_solution` call). Calling `check_solution` as the very
    // first operation on a freshly-built model with `tell_none_changed()`
    // unconditionally used to leave `ac_cache_.id_me_to_solver`/`ac_cache_.mat` at their
    // default-constructed (empty) size, and `fill_hvdc_droop_solver_data`'s
    // `id_me_to_solver[bus_id]` lookup (bus ids in the hundreds/thousands) then read
    // out of bounds -- a silent, hard-to-reproduce segfault instead of a clean rebuild.
    // (the cache-consistency guard in _pre_process_own_cache now catches this case too,
    // and the two families' variants of it; this stays as the local, cheaper statement of
    // what check_solution itself may assume)
    if(ac_cache_.may_be_reused() && ac_cache_.is_consistent(substations_.nb_bus())){
        reset_solver.tell_none_changed();
    }
    CplxVect V = pre_process_solver(V_proposed,
                                    reset_solver,
                                    false);  // do NOT snap regulated buses to their target: we are testing V_proposed as-is

    // compute the mismatch
    CplxVect tmp = ac_cache_.mat * V;  // this is a vector
    tmp = tmp.array().conjugate();  // i take the conjugate
    CplxVect mis = V.array() * tmp.array() - ac_cache_.inj.array();  // TODO ac or dc here

    // the angle-droop (AC emulation) hvdc flows are not part of Sbus: they
    // leave the buses, so they add to the computed power, ie to the mismatch
    HvdcDroopSolverData droop_data;
    fill_hvdc_droop_solver_data(droop_data, true);
    for(int k = 0; k < droop_data.size(); ++k){
        const real_type theta_1 = std::arg(V(droop_data.bus1(k)));
        const real_type theta_2 = std::arg(V(droop_data.bus2(k)));
        const real_type raw = droop_data.p0(k) + droop_data.k(k) * (theta_1 - theta_2);
        real_type p1_flow, p2_flow;
        droop_data.flows_pu(k, raw, p1_flow, p2_flow);
        mis(droop_data.bus1(k)) += p1_flow;
        mis(droop_data.bus2(k)) += p2_flow;
    }

    // store results
    CplxVect res = _get_results_back_to_orig_nodes(mis,
                                                   ac_cache_.id_me_to_solver,
                                                   static_cast<int>(V_proposed.size())
                                                   );
    if(abs(sn_mva_- 1.) > BaseConstants::_tol_equal_float) res *= sn_mva_;

    // now check reactive values for buses where there are generators and active values of slack bus
    check_solution_q_values(res, check_q_limits);

    // set to 0 the error on the disconnected bus (it is not initialized at 0.0 in _get_results_back_to_orig_nodes)
    for(int bus_id = 0; bus_id < nb_bus; ++bus_id)
    {
        if(substations_.is_bus_connected(GlobalBusId(bus_id))) continue;
        res.coeffRef(bus_id) = BaseConstants::my_zero_;
    }
    return res;
};

// AC injection: complex Sbus + the reactive-power vectors (Q limits / gen count per bus)
// Sbus stays a plain reference (not Eigen::Ref): it is reassigned below
// (Sbus = CplxVect::Constant(...)) to a size that can change with topology.
void LSGrid::prepare_injection(CplxVect & Sbus, bool redo_all, bool converter_changed,
                               const SolverBusIdVect & id_me_to_solver,
                               const GlobalBusIdVect & id_solver_to_me,
                               const AlgoControl & solver_control)
{
    if (redo_all || converter_changed || solver_control.need_recompute_sbus()) {
        // init Sbus
        Sbus = CplxVect::Constant(id_solver_to_me.size(), 0.);
    }
    // The per-bus reactive totals used to be built here, as if they were an input to
    // the solve. They are not: nothing between this point and the end of the powerflow
    // reads them. They exist only to split a bus' reactive residual among the elements
    // sitting on it, which is a POST-processing question -- and one that cannot even be
    // answered here, because who takes part depends on which elements the algorithm
    // ends up solving for itself. Built in compute_results now, against that answer.
    // (Three nb_bus allocations and a walk of every generator and station, gone from
    // every solve where an injection moved.)
    if (redo_all || converter_changed ||
        solver_control.has_slack_participate_changed() ||
        solver_control.has_pv_changed() ||
        solver_control.has_pq_changed() ||
        solver_control.need_recompute_sbus()) {
            fillSbus_me(Sbus, true, id_me_to_solver);
        }
}

// DC injection: real Pbus, assembled by reusing the (complex) Sbus fills and keeping the real part
// Pbus stays a plain reference (not Eigen::Ref): it is reassigned below
// (Pbus = Sbus_tmp.real()) to a size that can change with topology.
void LSGrid::prepare_injection(RealVect & Pbus, bool redo_all, bool converter_changed,
                               const SolverBusIdVect & id_me_to_solver,
                               const GlobalBusIdVect & id_solver_to_me,
                               const AlgoControl & solver_control)
{
    if (redo_all || converter_changed ||
        solver_control.has_slack_participate_changed() ||
        solver_control.has_pv_changed() ||
        solver_control.has_pq_changed() ||
        solver_control.need_recompute_sbus()) {
            CplxVect Sbus_tmp = CplxVect::Constant(id_solver_to_me.size(), 0.);
            fillSbus_me(Sbus_tmp, false, id_me_to_solver);
            Pbus = Sbus_tmp.real();
        }
}

// ---------------------------------------------------------------------------
// THE BUILD, and the two things a caller can want done around it.
//
// `_build_into_cache` assembles a solver family's whole input out of this grid.
// It is the same work whoever asked, and it is the bulk of what used to be one
// function serving two callers through an `own_cache` flag. What the two callers
// actually disagree about is everything AROUND it -- the reuse policy and the
// algorithm on one side, publication and retirement on the other -- so that is
// what the two entry points below are, and the flag is gone.
// ---------------------------------------------------------------------------
template<class MatScalar>
CplxVect LSGrid::_build_into_cache(
    const Eigen::Ref<const CplxVect> & Vinit,
    SolverSideCache<MatScalar> & cache,
    const AlgoControl & solver_control,
    bool force_full_rebuild,
    bool init_pv_vm_targets,
    bool supports_voltage_control,
    bool holds_svc_monitors,
    const std::vector<int> * extra_buses_me,
    const std::vector<int> * slack_slots_me)
{
    bool redo_all =
            force_full_rebuild ||
            solver_control.need_reset_solver() ||
            solver_control.has_dimension_changed();

    // ---- the per-bus element counts ---------------------------------------------
    // Everything else this function builds is derived, here and now, from the
    // elements; the counts are the exception. They are maintained INCREMENTALLY --
    // +1 / -1 in GenericContainer::_apply_and_track_buses as elements are connected,
    // disconnected and moved -- and since the bus connectivity became those counts
    // (they decide which buses exist, hence the size of the solved system and every
    // bus id in it), an increment that was lost is not a slow path, it is a wrong
    // grid. Nothing downstream can notice: an off-by-one count reads exactly like a
    // real one.
    //
    // Rebuilt from the elements when, and only when, the control says they may have
    // drifted. That question is `cache_maybe_poisoned()` and NOT `need_reset_solver()`
    // / `force_full_rebuild`: those two say the solver-side data must be rebuilt,
    // which is a statement about data that is *always* re-derived from the elements
    // anyway, and says nothing about the counts. Asking them cost an O(all elements)
    // recount to every caller who merely wanted a fresh solve -- `allow_cache_reuse(false)`
    // on every single solve, a `tell_solver_need_reset()` after an ordinary change --
    // while the counts were perfectly good. See AlgoControl::tell_cache_maybe_poisoned
    // for what does raise it.
    //
    // The two branches are the same operation at two strengths, not two operations:
    // `init_bus_status()` is `_ensure_bus_counts()` -- recount only if the counts were
    // never armed -- plus a debug assertion. Calling the recount directly does strictly
    // more, and the assertion is the one thing it skips, which right afterwards cannot
    // fail: recompute_bus_element_counts() ends with recount_connected_buses(), and
    // `connected_bus_count_is_exact()` is that same "count the non-empty buses" loop
    // compared against what it just wrote. The `else if` still covers the grid whose
    // counts were never established at all (freshly built, set_state / load_binary, an
    // init_* that replaced a container), which is what `_ensure_bus_counts()` is for.
    if (solver_control.cache_maybe_poisoned()){
        recompute_bus_element_counts();
    } else if (redo_all || solver_control.has_one_el_changed_bus()){
        init_bus_status();
    }
    // (before the slack bus list below: whether angle_ref_bus is still in the grid reads
    // these counts -- see _resolve_angle_ref_bus)

    // The slack bus list: angle_ref_bus, then the slots of the active power balancing. The
    // reference only moves when its bus leaves the grid, which empties it (a count crossing
    // 0 raises tell_dimension_changed, hence `redo_all`); the slots move with who can join
    // (tell_slack_participate_changed).
    if (redo_all || solver_control.has_slack_participate_changed()){
        _resolve_angle_ref_bus();
        cache.slack_bus_id_me = _slack_bus_id_me();
        // this is the slack bus ids with the gridmodel ordering, not the solver ordering.
        // conversion to solver ordering is done in init_slack_bus
        if(slack_slots_me != nullptr && !slack_slots_me->empty()){
            // the slots a caller reserves for the units it moves (a batch's topological
            // actions): no unit there in this grid, so a weight of 0 until the caller writes one
            std::vector<int> ids = cache.slack_bus_id_me.to_int_vector();
            for(int bus : *slack_slots_me){
                if(std::find(ids.begin(), ids.end(), bus) == ids.end()) ids.push_back(bus);
            }
            cache.slack_bus_id_me = GlobalBusIdVect(ids);
        }
    }

    bool converter_changed = false;
    if (redo_all || solver_control.ybus_change_sparsity_pattern()){
        init_converter_bus_id(cache.id_me_to_solver, cache.id_solver_to_me, extra_buses_me);
        const int nb_bus_solver = static_cast<int>(cache.id_solver_to_me.size());
        init_solver_matrix(cache.mat, nb_bus_solver);
        converter_changed = true;
    }
    if (redo_all || converter_changed || solver_control.need_recompute_ybus()){
        fill_solver_matrix(cache.mat, cache.id_me_to_solver);
    }
    // ---- the voltage-control plan, built at most once per powerflow -------------
    // How every bus' magnitude is pinned, and by what, is ONE derived object in three
    // layers (see VoltageControlPlan): which buses a control GROUP regulates, the
    // pv/pq split that layout perturbs (with the slack buses that are PQ), and the
    // controller list the bordered block is built from. Each layer is built out of the one
    // before it, so they are built here, together, and the NR extensions read the
    // result instead of asking the grid to re-derive it. They used to be derived in
    // four different places, three of them walking every generator of the grid.
    //
    // All the layers stand or fall together, and the question that decides is asked
    // ONCE: rebuilding layer 1 without the rest would leave the controller list keyed
    // on a group layout it was not built from. It is also barely a second question --
    // `need_recompute_voltage_control()` is `need_recompute_pv_pq()` plus one term,
    // because the split IS layer 2 and whoever is in a group is exactly what the split
    // reads. The one thing the split does not read is a setpoint, and that is the term.
    //
    // `supports_voltage_control` is the algorithm's own answer (BaseAlgo::
    // supports_remote_voltage_control): false for fast-decoupled and Gauss-Seidel,
    // which hold no NRSystem and so read neither the PQ slack buses nor layer 3. For them the
    // plan stays empty and layer 2 produces the classical split -- and ac_pf has
    // already refused the grid if it really has controllers.
    // One predicate per layer, both of them AlgoControl's, so that what the powerflow
    // asks and what a test asks cannot drift apart -- and so that the second is
    // visibly the first plus one term, which is the whole shape of the thing.
    const bool rebuild_split = force_full_rebuild || solver_control.need_recompute_pv_pq();
    const bool rebuild_voltage_control =
            force_full_rebuild || solver_control.need_recompute_voltage_control();
    // The DC family keeps the group step of layer 2 unconditionally, which is what it
    // has always done. It is not obviously RIGHT -- a DC solve has no voltage at all,
    // so a bus a group regulates arguably has no business being reclassified there --
    // but `pv` is read by BaseDCAlgo (retrieve_pv_with_slack / extract_slack_bus_id),
    // so changing it changes DC answers, and that is a question of its own and not
    // this one's. Gating it on the AC algorithm's capability, which is what
    // `supports_voltage_control` carries, would have done exactly that by accident.
    const bool is_ac_family = SolverSideCache<MatScalar>::is_ac;
    // Holding the frozen remote regulators (set_hold_frozen_regulators) is a matter of
    // the AC bordered block only: the DC family never sees it.
    const bool hold_frozen = is_ac_family && supports_voltage_control && hold_frozen_regulators_;
    if (rebuild_voltage_control){
        cache.voltage_control.build_groups(_voltage_regulators(),
                                           !is_ac_family || supports_voltage_control,
                                           hold_frozen,
                                           is_ac_family ? &group_held_buses_ : nullptr);
    }
    if (rebuild_split) {
        init_slack_bus(cache.id_me_to_solver, cache.id_solver_to_me, cache.slack_bus_id_me, cache.slack_bus_id_solver);
        cache.voltage_control.build_pv_pq(_pv_capable_containers(),
                                          cache.id_me_to_solver, cache.id_solver_to_me,
                                          cache.slack_bus_id_solver, cache.bus_pv, cache.bus_pq);
    }
    // Layer 3 is AC only, and only for an algorithm that reads it: `is_ac` is a
    // compile-time constant, so the DC instantiation of this template does not even
    // contain the call.
    if (rebuild_voltage_control && supports_voltage_control && is_ac_family){
        cache.voltage_control.build_controllers(_voltage_regulators(),
                                                cache.id_me_to_solver, cache.id_solver_to_me,
                                                cache.bus_pq,
                                                sn_mva_, hold_frozen, holds_svc_monitors);
    }

    // type-specific injection assembly (complex Sbus for AC, real Pbus for DC)
    prepare_injection(cache.inj, redo_all, converter_changed, cache.id_me_to_solver, cache.id_solver_to_me, solver_control);

    const int nb_bus_solver = static_cast<int>(cache.id_solver_to_me.size());
    CplxVect V = CplxVect::Constant(nb_bus_solver, init_vm_pu_);
    for(int bus_solver_id = 0; bus_solver_id < nb_bus_solver; ++bus_solver_id){
        GlobalBusId bus_me_id = cache.id_solver_to_me[bus_solver_id];
        if(bus_me_id.cast_int() == BaseConstants::_deactivated_bus_id){
            //TODO DEBUG MODE : only in debug mode
            std::ostringstream exc_;
            exc_ << "LSGrid::pre_process_solver: the bus with solver id ";
            exc_ << bus_solver_id;
            exc_ << " is connected, but mapped (in cache.id_solver_to_me) to a disconnected bus (global / gridmodel id)";
            throw std::runtime_error(exc_.str());
        }
        V(bus_solver_id) = Vinit(bus_me_id.cast_int());
    }
    // the caller's magnitudes, kept before the targets are written over them below:
    // what a Newton-Raphson starts from with set_uniform_voltage_start (AC only -- a
    // DC solve echoes the seeded magnitudes back as its result)
    if(init_pv_vm_targets && uniform_voltage_start_ && is_ac_family){
        cache.uniform_start_vm = V.array().abs();
    } else {
        cache.uniform_start_vm.resize(0);
    }
    if(init_pv_vm_targets){
        // The three set_vm calls below are last-writer-wins, so this is where two
        // elements asking one bus for two magnitudes would be silently resolved -- and
        // so this is where that is refused. Not once per solve: only when the cache is
        // being rebuilt anyway, or when something actually moved a set-point
        // (change_v_gen -> tell_v_changed) or changed who regulates what
        // (tell_pv_changed). An injection-only step, which is what a batch and a
        // grid2op episode are made of, pays nothing.
        //
        // NOT gated on the family: DC seeds |V| from the generators through this very
        // block too, and echoes it back as the result's magnitude, so a contradiction
        // is just as silent there.
        if(force_full_rebuild || solver_control.has_v_changed() || solver_control.has_pv_changed()){
            _check_vm_targets_agree();
        }

        // NR-initialization heuristic only: snaps regulated buses with no droop/slope
        // to their own target voltage magnitude. Skipped by check_solution, which must
        // evaluate the caller-supplied voltage as given (see the `init_pv_vm_targets`
        // doc on `pre_process_solver`). Opt-in: the buses a control group regulates
        // keep the caller's magnitude (see set_keep_vinit_at_group_controlled_buses).
        const std::vector<int> held = keep_vinit_group_controlled_
                ? cache.voltage_control.group_controlled_solver_buses(cache.id_me_to_solver)
                : std::vector<int>();
        seed_vm_keeping(V, held, [this, &cache](CplxVect & V_seed){
            generators_.set_vm(V_seed, cache.id_me_to_solver);
            hvdc_lines_.set_vm(V_seed, cache.id_me_to_solver);
            svcs_.set_vm(V_seed, cache.id_me_to_solver);  // VOLTAGE-mode SVCs (init quality at the regulated bus)
            storages_.set_vm(V_seed, cache.id_me_to_solver);  // voltage-regulating storage units (local PV)
        });
    }

    if(redo_all ||
       solver_control.has_slack_participate_changed() ||
       solver_control.has_pv_changed() ||
       solver_control.has_slack_weight_changed()){
        // the units of the four families that share the balancing: the raw weights are kept,
        // per bus, to split each bus' share back onto its participants (compute_results); the
        // normalised ones fall back on the reference alone when no unit shares (e_ref)
        const size_t nb_bus_solver = static_cast<size_t>(cache.mat.rows());
        cache.slack_raw_weights = _raw_slack_weights_solver(nb_bus_solver, cache.id_me_to_solver, nullptr);
        cache.slack_weights = _normalised_slack_weights(cache.slack_raw_weights,
                                                        cache.slack_bus_id_solver(0).cast_int());
    }

    return V;
}

CplxVect LSGrid::pre_process_solver(
    const Eigen::Ref<const CplxVect> & Vinit,
    const AlgoControl & solver_control,
    bool init_pv_vm_targets)
{
    return _pre_process_own_cache<cplx_type>(Vinit, ac_cache_, solver_control, init_pv_vm_targets);
}

CplxVect LSGrid::pre_process_dc_solver(
    const Eigen::Ref<const CplxVect> & Vinit,
    const AlgoControl & solver_control)
{
    return _pre_process_own_cache<real_type>(Vinit, dc_cache_, solver_control, true);
}

template<class MatScalar>
CplxVect LSGrid::_pre_process_own_cache(
    const Eigen::Ref<const CplxVect> & Vinit,
    SolverSideCache<MatScalar> & cache,
    const AlgoControl & solver_control,
    bool init_pv_vm_targets)
{
    // cplx_type matrix => AC solver family, real_type matrix => DC solver family
    const bool is_ac = SolverSideCache<MatScalar>::is_ac;

    // ---- may the previous build be re-stamped rather than rebuilt? --------------
    // `solver_control` only records what changed SINCE the last solve of this
    // family. It cannot say whether that family was ever solved at all, so nothing
    // stops a caller from asserting "nothing changed" -- which is what
    // `unset_changes()` used to do for BOTH families at once -- while the
    // solver-side data of the family about to run is still default-constructed.
    // The "nothing to rebuild" path was then taken with an empty
    // `cache.id_me_to_solver` / `cache.mat` / `cache.inj`, and everything downstream
    // indexes those with bus ids in the hundreds: an out-of-bounds read (a
    // segfault), not a clean rebuild. Three sequences reached it, all of them
    // documented usage:
    //     unset_changes(); ac_pf();           // never solved at all
    //     dc_pf(); unset_changes(); ac_pf();  // built for the other family
    //     ac_pf(); unset_changes(); dc_pf();  // idem
    // (the second one is why `LightSimBackend.runpf` carried a `self._last_dc`
    // `tell_solver_need_reset()` with an "otherwise might segfault" comment, and
    // the same failure mode `check_solution` guards against locally.)
    //
    // This path asks only the switch -- it is also where `allow_*_cache_reuse(false)`
    // takes effect. It does NOT re-verify that the data behind a "nothing changed"
    // claim exists, because by the time we are here that claim has already been
    // vouched for:
    //   - the grid raises the flags itself as it is modified (change_*, deactivate_*,
    //     init_bus_status, set_state, the copy ctor, a divergence): all of those can
    //     only make the cache MORE stale, never falsely fresh;
    //   - `AlgoControl`'s constructor asks for a full rebuild, so a grid that never
    //     solved rebuilds;
    //   - python cannot clear the flags: `get_*_algo_controler()` is bound read-only
    //     (binding_misc.cpp exposes the has_* / need_* getters, no tell_*);
    //   - the two places that CAN claim "nothing changed" without having built
    //     anything -- `unset_changes()` and `check_solution()` -- verify it
    //     themselves, at their own altitude, where an O(nb_bus) check is free.
    // The assertion below is what keeps that reasoning honest: no cost in release
    // (-DNDEBUG, what the wheels ship), and it fires in the C++ suite -- which CI
    // runs under ASan, UBSan and valgrind -- the day a fourth claimant appears.
    const bool cache_unusable = !cache.may_be_reused();
    assert((cache_unusable || solver_control.need_reset_solver() ||
            solver_control.has_dimension_changed() ||
            cache.is_consistent(substations_.nb_bus())) &&
           "a 'nothing changed' control was handed to a cache that cannot back it: "
           "some caller marked this family valid without building it");

    // Our own algorithm is about to run on what we are about to build, so a full
    // rebuild means its internals (a factorization of the previous system) are
    // stale too.
    if(solver_control.need_reset_solver() || cache_unusable){
        if(is_ac) _algo.reset();
        else _dc_algo.reset();
    }
    // and whatever runs next, the AC algorithm's last solve (its J, its factorization) is
    // not the one an adjoint was prepared from (ac_pf says so already; a C++ caller of
    // pre_process_solver may not)
    if(is_ac) _invalidate_adjoint();

    // The algorithm that is about to run on this cache is OURS, so it is ours to ask
    // whether the voltage-control layers are worth building at all. `_algo` -- the AC
    // one -- is what is asked in both families: the layers themselves are AC-only, and
    // the DC family's use of layer 1 is deliberately left alone (see _build_into_cache).
    const bool supports_voltage_control = _algo.supports_remote_voltage_control();
    CplxVect V = _build_into_cache(Vinit, cache, solver_control, cache_unusable,
                                   init_pv_vm_targets, supports_voltage_control,
                                   _holds_svc_monitors(_algo.supports_outer_loops()));

    // `cache.algo_needs_rebuild` is set when this family's previous powerflow
    // diverged (see process_results): the algorithm is NOT reset there, its last
    // iterate stays readable, and this flag is what keeps it from reusing the
    // internals of a system it gave up on. A built-in algorithm would rebuild on
    // its own (a diverged Newton-Raphson never cleared `need_factorize_`), but an
    // external (plugin) solver is under no such obligation: all it is promised is
    // the AlgoControl it is handed. Only READ
    // here, and cleared by process_results once the algorithm has actually run --
    // check_solution() comes through this function too, without ever calling
    // compute_pf, and clearing the flag there would drop a rebuild the next real
    // powerflow still needs.
    if(cache_unusable || cache.algo_needs_rebuild){
        // Either the flags we were handed described a cache that did not exist
        // (so we rebuilt everything just now), or the previous solve of this
        // family diverged. Both mean the algorithm
        // must rebuild its own internals rather than skip on a "nothing
        // changed" it cannot honour.
        const AlgoControl all_changed;  // default ctor: everything changed
        if(is_ac) _algo.tell_solver_control(all_changed);
        else _dc_algo.tell_solver_control(all_changed);
    } else {
        if(is_ac) _algo.tell_solver_control(solver_control);
        else _dc_algo.tell_solver_control(solver_control);
    }
    return V;
}


void LSGrid::_check_vm_targets_agree() const
{
    const int nb_bus_ls = static_cast<int>(substations_.nb_bus());
    if(nb_bus_ls <= 0) return;

    // One pass over the regulating elements, against one array indexed by bus. A
    // voltage magnitude target is never negative, so -1 marks a bus nothing has claimed
    // yet and needs no second array to say so: the first element to reach a bus writes
    // its target there, every later one only has to agree with what it finds.
    std::vector<real_type> target_of_bus(static_cast<size_t>(nb_bus_ls), -1.);
    int bad_bus = -1;
    real_type bad_first = 0., bad_second = 0.;

    const auto visit = [&](int /*el_id*/, int bus, real_type vm, const char * /*kind*/){
        if(bad_bus != -1) return;                   // already found one, report that
        if(bus < 0 || bus >= nb_bus_ls) return;     // check_grid's business, not this one
        real_type & claimed = target_of_bus[static_cast<size_t>(bus)];
        if(claimed < 0.){ claimed = vm; return; }   // nobody there yet
        if(std::abs(claimed - vm) <= BaseConstants::_tol_equal_float) return;   // agrees
        bad_bus = bus;
        bad_first = claimed;
        bad_second = vm;
    };
    generators_.for_each_vm_target(visit);
    svcs_.for_each_vm_target(visit);
    hvdc_lines_.for_each_vm_target(visit);
    storages_.for_each_vm_target(visit);
    if(bad_bus == -1) return;

    // Only from here on does anything cost: naming both elements needs a second walk,
    // and this one ends in a throw.
    std::ostringstream first_name, second_name;
    const auto name = [&](int el_id, int bus, real_type vm, const char * kind){
        if(bus != bad_bus) return;
        std::ostringstream & into = (std::abs(vm - bad_first) <= BaseConstants::_tol_equal_float)
                                    ? first_name : second_name;
        if(into.tellp() == std::streampos(0)) into << kind << " " << el_id;
    };
    generators_.for_each_vm_target(name);
    svcs_.for_each_vm_target(name);
    hvdc_lines_.for_each_vm_target(name);
    storages_.for_each_vm_target(name);

    std::ostringstream exc_;
    exc_ << "LSGrid: " << first_name.str() << " and " << second_name.str()
         << " regulate the same bus (" << bad_bus << ") with conflicting voltage setpoints ("
         << bad_first << " vs " << bad_second << " pu). A bus has one magnitude, so "
            "these two set-points cannot both hold; the powerflow would silently apply "
            "whichever element it happened to write last. Give them the same target, or "
            "turn one of the regulators off.";
    throw std::runtime_error(exc_.str());
}

CplxVect LSGrid::build_solver_input(
    const Eigen::Ref<const CplxVect> & Vinit,
    AcSolverCache & out,
    const AlgoControl & solver_control,
    const std::vector<int> * extra_buses_me,
    bool runs_outer_loops,
    const std::vector<int> * slack_slots_me)
{
    return _build_foreign_cache<cplx_type>(Vinit, out, solver_control, extra_buses_me, runs_outer_loops,
                                           slack_slots_me);
}

CplxVect LSGrid::build_dc_solver_input(
    const Eigen::Ref<const CplxVect> & Vinit,
    DcSolverCache & out,
    const AlgoControl & solver_control,
    const std::vector<int> * extra_buses_me)
{
    // the plan's controllers are AC only
    return _build_foreign_cache<real_type>(Vinit, out, solver_control, extra_buses_me, false);
}

template<class MatScalar>
CplxVect LSGrid::_build_foreign_cache(
    const Eigen::Ref<const CplxVect> & Vinit,
    SolverSideCache<MatScalar> & out,
    const AlgoControl & solver_control,
    const std::vector<int> * extra_buses_me,
    bool runs_outer_loops,
    const std::vector<int> * slack_slots_me)
{
    // Our own cache is not a foreign one: taking this path with it would rebuild
    // it while telling our algorithm nothing, then retire what was just built.
    // The caller wanted pre_process_solver. One address comparison, once per
    // build, and it cannot be got wrong: the family is already in the type.
    if(_is_own_cache(out)){
        throw std::runtime_error(
            "LSGrid::build_solver_input: handed this grid's own solver cache. That "
            "entry point builds into a cache the CALLER owns and solves with the "
            "caller's own algorithm; to build this grid's own cache for its own "
            "powerflow, call pre_process_solver / pre_process_dc_solver instead.");
    }

    // A foreign build never re-stamps: `solver_control` and the flags it carries
    // all describe THIS grid, and say nothing about what is in `out`.
    // `supports_voltage_control` is true unconditionally here, and deliberately not
    // read off `_algo`: the caller solves `out` with an algorithm of its OWN, which
    // this grid knows nothing about. Building the plan is what preserves the batch
    // path exactly as it was; a caller whose algorithm cannot consume it simply does
    // not read it. Whether it holds the idle standby SVCs is the caller's algorithm's
    // call too (`runs_outer_loops`), not `_algo`'s.
    CplxVect V = _build_into_cache(Vinit, out, solver_control,
                                   /*force_full_rebuild=*/true,
                                   /*init_pv_vm_targets=*/true,
                                   /*supports_voltage_control=*/true,
                                   _holds_svc_monitors(runs_outer_loops),
                                   extra_buses_me, slack_slots_me);

    // `_algo` / `_dc_algo` are deliberately untouched: they are THIS grid's, they
    // hold a factorization of THIS grid's cache, and the caller solves `out` with
    // an algorithm of its own (BaseBatchSolverSynch holds one). Resetting or
    // re-configuring ours for a solve we will never perform would only throw that
    // factorization away and desynchronize the algorithm from the cache it holds.

    // ---- publish the layout, then retire it -------------------------------------
    // The NR extensions do not read the cache the solver was handed. They call back
    // into the grid through `lsgrid_ptr`:
    //   Base           -> get_ac_voltage_control_plan().pq_slack_buses()
    //   Hvdc           -> fill_hvdc_droop_solver_data()   (id_me_to_solver)
    //   VoltageControl -> get_ac_voltage_control_plan().controllers()
    // Left stale, that does not read as an error, it reads as "nothing to do": the
    // controller list comes back empty and the solve SILENTLY drops remote voltage
    // control / the Vm unknown of a slack bus nothing pins. The plan is
    // therefore published alongside the labelling below -- and note that publishing
    // it is now a copy of what the build already produced, not a re-derivation from
    // the published labelling: the two can no longer disagree.
    //
    // Copying the whole cache would also copy the matrix -- the expensive half, and
    // the one thing the caller keeps for itself -- so publish the rest and then say
    // out loud what that leaves behind: a cache whose labelling and split are the
    // caller's while its matrix and injections are still ours. Right size, passes
    // every structural check, and wrong. It is only ever read by the extensions,
    // during the caller's own solve; this grid must never SOLVE from it -- which is
    // what the retirement below says: clear the snapshot so the next own powerflow
    // of this family rebuilds instead of solving the mixture (is_consistent()
    // rejects a snapshot that does not cover the grid), and raise the flags that say
    // so.
    //
    // Retired FIRST, published second. The end state is the same either way -- the
    // retirement writes `built_for_nb_bus` and the change flags, the publication
    // writes the seven containers, and neither reads the other -- but in this order
    // the "this is not a cache any more" mark is already down before the first
    // container is overwritten, so a throw part way through the copy (these are
    // allocating vector assignments) cannot leave a half-published mixture behind a
    // control that still says it is up to date. Same reasoning as the working-copy
    // protocol in ac_pf, reached from the other side: there, invalidate before the
    // writes and publish the claim at the end; here there is no claim to publish.
    SolverSideCache<MatScalar> & mine = _own_cache_for(out);
    _retire_cache(mine, SolverSideCache<MatScalar>::is_ac
                            ? algo_controler_.ac_algo_controler()
                            : algo_controler_.dc_algo_controler());
    mine.id_me_to_solver = out.id_me_to_solver;
    mine.id_solver_to_me = out.id_solver_to_me;
    mine.slack_bus_id_me = out.slack_bus_id_me;
    mine.slack_bus_id_solver = out.slack_bus_id_solver;
    mine.slack_weights = out.slack_weights;
    mine.bus_pv = out.bus_pv;
    mine.bus_pq = out.bus_pq;
    mine.voltage_control = out.voltage_control;
    // the batches seed every row themselves: a start left over from an own solve of
    // this grid must not be read during theirs
    mine.uniform_start_vm.resize(0);
    return V;
}

CplxVect LSGrid::_get_results_back_to_orig_nodes(const Eigen::Ref<const CplxVect> & res_tmp,
                                                    SolverBusIdVect & id_me_to_solver,
                                                    int size)
{
    CplxVect res = CplxVect::Constant(size, {init_vm_pu_, BaseConstants::my_zero_});
    const int nb_bus = static_cast<int>(substations_.nb_bus());
    for (int bus_id_me=0; bus_id_me < nb_bus; ++bus_id_me){
        if(!substations_.is_bus_connected(GlobalBusId(bus_id_me))) continue;  // nothing is done if the bus is connected
        SolverBusId bus_id_solver = id_me_to_solver[bus_id_me];
#ifndef NDEBUG
        if(bus_id_solver.cast_int() == BaseConstants::_deactivated_bus_id){
            std::ostringstream exc_;
            exc_ << "LSGrid::_get_results_back_to_orig_nodes: the bus with id ";
            exc_ << bus_id_me;
            exc_ << " is connected to a disconnected bus (solver side)";
            throw std::runtime_error(exc_.str());
        }
#endif
        res(bus_id_me) = res_tmp(static_cast<int>(bus_id_solver));
    }
    return res;
}

void LSGrid::process_results(bool conv,
                                CplxVect & res,
                                const Eigen::Ref<const CplxVect> & Vinit,
                                bool ac,
                                SolverBusIdVect & id_me_to_solver,
                                AlgoControl & solve_control)
{
    if (conv){
        // An external (plugin) solver can claim convergence but return malformed
        // voltages. Validate their size/finiteness before we index them below
        // (compute_results / _get_results_back_to_orig_nodes both index the solver
        // vectors with an unchecked operator()).
        // Only external solvers are checked: the built-in ones are covered by the
        // test suite, so they pay nothing here.
        //
        // "Is it built-in?" is asked of the REGISTRY, which records it at
        // registration time (SolverOrigin), not of AlgorithmType. Gating on
        // `get_type() == AlgorithmType::Custom` was wrong: AlgorithmType is a fixed
        // enum of serialized solver identities, and a built-in only has a member
        // there if one was added for it -- the NRRefactorRetry_* family never got
        // one, so name_to_algo_type() reports those three built-ins as Custom
        // exactly like a plugin, and they were paying for this check on every
        // single solve. The flag is cached by AlgorithmSelector::change_algorithm,
        // so this stays a bool read on the hot path.
        const bool is_external_algo =
            !(ac ? _algo.is_builtin_algo() : _dc_algo.is_builtin_algo());
        if (is_external_algo) conv = _check_solver_output(ac);
    }
    bool & algo_needs_rebuild = ac ? ac_cache_.algo_needs_rebuild : dc_cache_.algo_needs_rebuild;
    if (conv){
        algo_needs_rebuild = false;  // the algorithm just ran and rebuilt what it needed
        // the active power balancing and what of it no unit could take, whatever the results
        // are published or not: a converged solve whose mismatch is above the threshold is
        // ActivePowerUnbalanced, its voltages returned all the same
        SolveReadout readout;
        _read_solve(ac, compute_results_, readout);
        if(_publish_active_power_balance(ac, readout)){
            (ac ? _algo : _dc_algo).set_error(ErrorType::ActivePowerUnbalanced);
        }
        if(compute_results_){
            // compute the results of the flows, P,Q,V of loads etc.
            _compute_results(ac, readout);
        }
        // was `const CplxVect & res_tmp = ...`: get_V() already returns Eigen::Ref<const
        // CplxVect>, so binding that to a concrete CplxVect& forced a full-vector copy
        // here on every single solve.
        const Eigen::Ref<const CplxVect> res_tmp = ac ? _algo.get_V(): _dc_algo.get_V() ;

        // convert back the results to "big" vector
        res = _get_results_back_to_orig_nodes(res_tmp,
                                              id_me_to_solver,
                                              static_cast<int>(Vinit.size()));
    } else {
        //powerflow diverge
        reset_results();
        active_power_balancing_mw_ = std::numeric_limits<real_type>::quiet_NaN();
        active_power_mismatch_mw_ = std::numeric_limits<real_type>::quiet_NaN();
        // The data this solve built (Ybus / Sbus, the bus labelling, the pv-pq
        // split, the slack weights) is a correct picture of the grid: divergence
        // is a numerical failure, not a data one. Keep it -- the next attempt,
        // typically on a slightly different grid, should not have to re-stamp all
        // of it. The ALGORITHM's internals (its iterate, a factorization of a
        // system it gave up on) must not be reused either, and `algo_needs_rebuild`
        // is what guarantees that: the next solve of this family hands the
        // algorithm an "everything changed" control (see _pre_process_own_cache)
        // and it rebuilds from the cached matrices.
        //
        // That flag is the whole invalidation. The algorithm is deliberately NOT
        // reset here: reset() would buy no correctness the flag does not already
        // give, and it destroys the only things worth reading after a failed
        // solve -- the last iterate through get_V_solver() and friends, the error
        // type, the iteration count. It also broke the one legitimate
        // "not converged" that is not a divergence at all: `max_iter == 0` (see
        // BaseAlgo::check_iter_tol) builds the pre-iteration state -- the seeded
        // V, the Jacobian's sparsity, the ledger -- and stops before its first
        // step, precisely so a caller (an external batched solver seeding itself)
        // can read that state back. Resetting turned it into empty vectors, and
        // a segfault in the consumer that indexed them.
        algo_needs_rebuild = true;
    }
    // Automatic cache reuse: this family's solver-side data was just built against
    // the current grid, so record that it is in sync and let the next powerflow of
    // the same family re-stamp only what changes from now on. This is what makes
    // `unset_changes()` unnecessary. Converged or not is irrelevant here -- the
    // data was built by pre_process either way -- but a family whose reuse was
    // turned off must not be marked: `allow_*_cache_reuse(false)` means "always
    // rebuild", and a stale mark would be the one thing able to defeat it.
    //
    // Marked on `solve_control` -- the working copy `ac_pf` / `dc_pf` handed us --
    // and not on the member: the member is deliberately held at "everything
    // changed" for the whole solve, and this copy only becomes the grid's change
    // tracking once the caller publishes it, one statement after this function
    // returns normally.
    if(ac ? ac_cache_.allow_reuse : dc_cache_.allow_reuse){
        if(ac) _mark_cache_valid(ac_cache_, solve_control);
        else _mark_cache_valid(dc_cache_, solve_control);
    }
}

bool LSGrid::_check_solver_output(bool ac)
{
    const Eigen::Ref<const CplxVect> V  = ac ? _algo.get_V()  : _dc_algo.get_V();
    const Eigen::Ref<const RealVect> Va = ac ? _algo.get_Va() : _dc_algo.get_Va();
    const Eigen::Ref<const RealVect> Vm = ac ? _algo.get_Vm() : _dc_algo.get_Vm();
    const int nb_bus_solver = ac ? static_cast<int>(ac_cache_.id_solver_to_me.size())
                                 : static_cast<int>(dc_cache_.id_solver_to_me.size());
    const char * algo_name = ac ? "AC" : "DC";

    if((V.size() != nb_bus_solver) || (Va.size() != nb_bus_solver) || (Vm.size() != nb_bus_solver))
    {
        // wrong size = the solver broke its contract. This would cause an
        // out-of-bounds read in compute_results / _get_results_back_to_orig_nodes.
        std::ostringstream exc_;
        exc_ << "LSGrid::process_results: the " << algo_name << " algorithm reported convergence but "
             << "returned voltage vectors of an unexpected size (V: " << V.size() << ", Va: " << Va.size()
             << ", Vm: " << Vm.size() << ", while the solver problem has " << nb_bus_solver
             << " buses). This is a bug in the (possibly plugin) solver.";
        throw std::runtime_error(exc_.str());
    }
    // A plugin that CLAIMS to leave a usable per-bus mismatch must actually have
    // left one: compute_results indexes it with solver bus ids, so a short or
    // empty buffer behind a `true` capability is an out-of-bounds read in a
    // release build. Built-in algorithms are covered by the C++ suite and never
    // reach this function (see the `is_external_algo` gate in process_results).
    const bool fills_mismatch = ac ? _algo.fills_bus_mismatch() : _dc_algo.fills_bus_mismatch();
    if(fills_mismatch){
        const Eigen::Ref<const CplxVect> mis = ac ? _algo.get_bus_mismatch()
                                                  : _dc_algo.get_bus_mismatch();
        if(mis.size() != nb_bus_solver){
            std::ostringstream exc_;
            exc_ << "LSGrid::process_results: the " << algo_name << " algorithm reports "
                 << "fills_bus_mismatch() == true but left a per-bus mismatch of size "
                 << mis.size() << ", while the solver problem has " << nb_bus_solver
                 << " buses. This is a bug in the (possibly plugin) solver: either fill "
                 << "get_bus_mismatch() with one entry per solver bus, or report the "
                 << "capability as false and let lightsim2grid derive it.";
            throw std::runtime_error(exc_.str());
        }
        if(!mis.allFinite()){
            (ac ? _algo : _dc_algo).set_error(ErrorType::InifiniteValue);
            return false;
        }
    }

    if((!V.allFinite()) || (!Va.allFinite()) || (!Vm.allFinite()))
    {
        // Non-finite voltage: a well-behaved solver reports this itself
        // (ErrorType::InifiniteValue, non-convergence); a misbehaving one may not.
        // Treat it as a non-converged solve so no NaN/Inf propagates to the results.
        (ac ? _algo : _dc_algo).set_error(ErrorType::InifiniteValue);
        return false;
    }
    return true;
}

void LSGrid::init_converter_bus_id(SolverBusIdVect& id_me_to_solver,
                                      GlobalBusIdVect& id_solver_to_me,
                                      const std::vector<int> * keep_also){

    //TODO get disconnected bus !!! (and have some conversion for it)
    //1. init the conversion bus
    const int nb_bus_init = static_cast<int>(substations_.nb_bus());
    std::vector<char> kept_empty;
    if(keep_also != nullptr && !keep_also->empty()){
        kept_empty.assign(static_cast<size_t>(nb_bus_init), 0);
        for(int b : *keep_also){
            if(b < 0 || b >= nb_bus_init){
                std::ostringstream exc_;
                exc_ << "LSGrid::init_converter_bus_id: asked to keep bus " << b
                     << " in the solved system, but the grid has " << nb_bus_init << " buses.";
                throw std::out_of_range(exc_.str());
            }
            kept_empty[static_cast<size_t>(b)] = 1;
        }
    }
    id_me_to_solver = SolverBusIdVect(nb_bus_init, SolverBusId(BaseConstants::_deactivated_bus_id));  // by default, if a bus is disconnected, then it has a -1 there
    id_solver_to_me = GlobalBusIdVect();
    id_solver_to_me.reserve(nb_bus_init);
    // the connected buses are numbered in grid order, so id_solver_to_me is strictly
    // increasing: _relabel_matrix relies on it to relabel a matrix without sorting
    int bus_id_solver = 0;
    for(int bus_id_me=0; bus_id_me < nb_bus_init; ++bus_id_me){
        if(substations_.is_bus_connected(GlobalBusId(bus_id_me)) ||
           (!kept_empty.empty() && kept_empty[static_cast<size_t>(bus_id_me)])){
            // bus is connected
            id_solver_to_me.push_back(GlobalBusId(bus_id_me));
            id_me_to_solver[bus_id_me] = SolverBusId(bus_id_solver);
            ++bus_id_solver;
        }
    }
}

void LSGrid::init_Ybus(Eigen::SparseMatrix<cplx_type> & Ybus,
                          int nb_bus_solver){
    Ybus = Eigen::SparseMatrix<cplx_type>(nb_bus_solver, nb_bus_solver);
    Ybus.reserve(nb_bus_solver + 4*powerlines_.nb() + 4*trafos_.nb() + 2 * shunts_.nb());
}

void LSGrid::init_Bbus(Eigen::SparseMatrix<real_type> & Bbus,
                          int nb_bus_solver){
    // DC: real admittance matrix, only lines and trafos contribute (no shunt)
    Bbus = Eigen::SparseMatrix<real_type>(nb_bus_solver, nb_bus_solver);
    Bbus.reserve(nb_bus_solver + 4*powerlines_.nb() + 4*trafos_.nb());
}

void LSGrid::init_slack_bus(const SolverBusIdVect& id_me_to_solver,
                               const GlobalBusIdVect& /*id_solver_to_me*/,
                               const GlobalBusIdVect & slack_bus_id_me,
                               SolverBusIdVect & slack_bus_id_solver)
{
    slack_bus_id_solver = SolverBusIdVect(slack_bus_id_me.size(), SolverBusId(BaseConstants::_deactivated_bus_id));

    size_t i = 0;
    for(const GlobalBusId & el: slack_bus_id_me) {
        SolverBusId tmp = id_me_to_solver[el.cast_int()];
        if(tmp.cast_int() == BaseConstants::_deactivated_bus_id){
            std::ostringstream exc_;
            exc_ << "LSGrid::init_slack_bus: One of the slack bus is disconnected.";
            exc_ << " You can check bus with global id GlobalBusId : ";
            exc_ << el.cast_int();
            exc_ << ": [";
            for(const auto & el2 : slack_bus_id_me) exc_ << el2.cast_int() << ", ";
            exc_ << "].";
            throw std::out_of_range(exc_.str());
        }
        slack_bus_id_solver(i) = tmp;
        ++i;
    }
    
    if(GenericContainer::is_in_vect(BaseConstants::_deactivated_bus_id, slack_bus_id_solver.to_int_vector())){
        // TODO improve error message with the gen_id
        // TODO DEBUG MODE: only check that in debug mode
        throw std::runtime_error("LSGrid::init_Sbus: One of the slack bus is disconnected !");
    }
}
void LSGrid::fillYbus(
    Eigen::SparseMatrix<cplx_type> & res,
    bool ac,
    const SolverBusIdVect& id_me_to_solver){
    /**
    Supposes that the powerlines, shunt and transformers are initialized.
    And it fills the Ybus matrix.
    **/

    // init the Ybus matrix
    res.setZero();  // it should not be needed but might not hurt too much either.
    std::vector<Eigen::Triplet<cplx_type> > tripletList;
    tripletList.reserve(substations_.nb_bus() + 4*powerlines_.nb() + 4*trafos_.nb() + shunts_.nb());
    for(const GenericContainer * container : _all_containers()){
        container->fillYbus(tripletList, ac, id_me_to_solver, sn_mva_);
    }
    res.setFromTriplets(tripletList.begin(), tripletList.end());  // works because  "The initial contents of *this is destroyed"
    res.makeCompressed();
}

void LSGrid::fillBdc(
    Eigen::SparseMatrix<real_type> & res,
    const SolverBusIdVect& id_me_to_solver){
    /**
    Real DC admittance (Bbus) matrix. Only lines and transformers contribute to the DC
    admittance matrix (shunts contribute to Pbus, not Bbus). Builds real triplets directly.
    **/
    res.setZero();
    std::vector<Eigen::Triplet<real_type> > tripletList;
    tripletList.reserve(4*powerlines_.nb() + 4*trafos_.nb());
    for(const GenericContainer * container : _all_containers()){
        container->fillBdc(tripletList, id_me_to_solver, sn_mva_);
    }
    res.setFromTriplets(tripletList.begin(), tripletList.end());
    res.makeCompressed();
}

void LSGrid::fillSbus_me(Eigen::Ref<CplxVect> Sbus, bool ac, const SolverBusIdVect& id_me_to_solver)
{
    // init the Sbus 
    Sbus.array() = 0.;  // reset to 0.
    for(const GenericContainer * container : _all_containers()){
        container->fillSbus(Sbus, id_me_to_solver, ac);
    }
    if (abs(sn_mva_ - 1.0) > BaseConstants::_tol_equal_float) Sbus /= sn_mva_;
    // in dc mode, this is used for the phase shifter, this should not be divided by sn_mva_ !
    trafos_.hack_Sbus_for_dc_phase_shifter(Sbus, ac, id_me_to_solver);
}

// LSGrid::fillpv_pq is gone: the pv/pq split is layer 2 of the voltage-control plan
// (VoltageControlPlan::build_pv_pq), because its one subtlety -- a bus a control
// GROUP regulates must stay out of PV -- is keyed on layer 1 and is what layer 3 is
// then built against. What is left on this side is naming the containers to ask,
// which is what owning them means: see _pv_capable_containers().

std::vector<const GenericContainer *> LSGrid::_pv_capable_containers() const
{
    // Every container is asked; the ones that cannot pin a bus' magnitude keep the
    // no-op `_fillpv` (the order is immaterial -- `fillpv` only ever sets flags).
    const auto all = _all_containers();
    return std::vector<const GenericContainer *>(all.begin(), all.end());
}

std::array<GenericContainer *, LSGrid::NB_CONTAINERS> LSGrid::_all_containers()
{
    // see the declaration for why the order is what it is
    return {{&powerlines_, &shunts_, &trafos_, &loads_, &sgens_, &storages_,
             &generators_, &hvdc_lines_, &svcs_}};
}

std::array<const GenericContainer *, LSGrid::NB_CONTAINERS> LSGrid::_all_containers() const
{
    return {{&powerlines_, &shunts_, &trafos_, &loads_, &sgens_, &storages_,
             &generators_, &hvdc_lines_, &svcs_}};
}

void LSGrid::_read_solve(bool ac, bool with_reactive, SolveReadout & out){
    if(ac){
        _fill_bus_mismatch_ac(_algo.get_V(), out.active_mismatch, with_reactive ? &out.reactive_mismatch : nullptr);
        _algo.get_outer_end_state(out.end_state);
    } else {
        _fill_bus_mismatch_dc(_dc_algo.get_V().size(), out.active_mismatch);
    }
    out.sharing = _slack_sharing_buses(ac);
}

void LSGrid::compute_results(bool ac){
    SolveReadout readout;
    _read_solve(ac, true, readout);
    _compute_results(ac, readout);
}

void LSGrid::_compute_results(bool ac, const SolveReadout & readout){
    // retrieve results from powerflow
    const auto & Va = ac ? _algo.get_Va() : _dc_algo.get_Va();
    const auto & Vm = ac ? _algo.get_Vm() : _dc_algo.get_Vm();
    const auto & V = ac ? _algo.get_V() : _dc_algo.get_V();

    const SolverBusIdVect & id_me_to_solver = ac ? ac_cache_.id_me_to_solver : dc_cache_.id_me_to_solver;
    // where the outer loops (NROuter_*) left what they act on: the flows are published in the
    // hvdc regimes they chose, at the taps and sections they settled on
    const OuterEndState & end_state = readout.end_state;
    hvdc_lines_.set_results_status_override(end_state.hvdc_status);
    trafos_.set_results_phase_tap_override(end_state.phase_tap);
    trafos_.set_results_ratio_tap_override(end_state.ratio_tap);
    shunts_.set_results_section_override(end_state.shunt_sections);
    for(GenericContainer * container : _all_containers()){
        container->compute_results(Va, Vm, V, id_me_to_solver, substations_.get_bus_vn_kv(), sn_mva_, ac);
    }
    // the busbar sections of the detailed topology read their bus' voltage (a
    // no-op, one bool read, for a grid that has none)
    substations_.fill_busbar_section_results(Va, Vm, id_me_to_solver, substations_.get_bus_vn_kv());
    hvdc_lines_.set_results_status_override(std::vector<int>());
    trafos_.set_results_phase_tap_override(std::vector<int>());
    trafos_.set_results_ratio_tap_override(std::vector<int>());
    shunts_.set_results_section_override(std::vector<int>());

    // the targets the outer loops moved (NROuter_*): what each unit injects before its share
    // of the slack, in place of the grid's own target
    if(ac){
        if(!end_state.gen_target_p.empty()) generators_.override_res_p(end_state.gen_target_p);
        results_gen_target_p_ = end_state.gen_target_p;
        if(!end_state.storage_target_p.empty()) storages_.override_res_p(end_state.storage_target_p);
        if(!end_state.load_target_p.empty()) loads_.override_res_p(end_state.load_target_p);
        if(!end_state.sgen_target_p.empty()) sgens_.override_res_p(end_state.sgen_target_p);
    }

    // ---- active power of the units that took a share of the balancing ---------
    // (generators, storage units, loads, static generators)
    const RealVect & reactive_mismatch = readout.reactive_mismatch;  // empty in dc mode
    const RealVect & active_mismatch = readout.active_mismatch;
    // each sharing bus' share is split by raw weight over EVERY participant of that bus, so
    // all families read the same per-bus total; a sharing bus without one keeps its share,
    // the active_power_mismatch (see _publish_active_power_balance)
    const RealVect & slack_raw_weights = ac ? ac_cache_.slack_raw_weights : dc_cache_.slack_raw_weights;
    const std::vector<bool> & sharing = readout.sharing;
    generators_.set_p_slack(active_mismatch, id_me_to_solver, slack_raw_weights, sharing);
    storages_.set_p_slack(active_mismatch, id_me_to_solver, slack_raw_weights, sharing);
    loads_.set_p_slack(active_mismatch, id_me_to_solver, slack_raw_weights, sharing);
    sgens_.set_p_slack(active_mismatch, id_me_to_solver, slack_raw_weights, sharing);

    // ---- reactive output of every element ------------------------------------
    // Two mechanisms publish one, and every element is served by exactly one: either
    // the algorithm solved for it (the write-back), or it did not and the element
    // takes a share of its bus' reactive residual. The controller list the algorithm
    // hands back is the ONLY thing that knows which, so it is read here, once, and
    // drives both. It used to be a rule re-derived inside each container, and the two
    // containers derived it differently.
    const RealVect ctrl_q    = ac ? _algo.get_controller_q()        : RealVect();
    const IntVect  ctrl_kind = ac ? _algo.get_controller_kind()     : IntVect();
    const IntVect  ctrl_elem = ac ? _algo.get_controller_elem_id()  : IntVect();

    // first the elements whose reactive output needs no powerflow to be known
    generators_.set_q(ac);
    if(ac && !results_gen_target_p_.empty() && gen_raw_target_q_.size() > 0){
        // a non-regulating unit whose target P the outer loops moved: its target Q followed
        std::vector<real_type> res_q(generators_.nb(), std::numeric_limits<real_type>::quiet_NaN());
        for(int gen_id = 0; gen_id < static_cast<int>(generators_.nb()); ++gen_id){
            if(generators_.get_status(gen_id) && !generators_.is_regulator_on(gen_id)){
                res_q[static_cast<std::size_t>(gen_id)] = gen_target_q_at_outer_target(gen_id, results_gen_target_p_);
            }
        }
        generators_.override_res_q(res_q);
    }
    hvdc_lines_.set_q(ac);
    storages_.set_q(ac);

    // the elements the algorithm solved the voltage control of, off its controller list
    // (none in DC): read by the reactive split below and by the voltage-control status
    SolvedByAlgo solved;
    if(ac){
        solved = _q_solved_by_algo(ctrl_kind, ctrl_elem);
        if(reactive_mismatch.size() > 0){
            _split_q_residual_per_bus(_collect_q_residual_shares(solved, results_gen_target_p_), reactive_mismatch);
        }
        _write_back_controller_q(ctrl_q, ctrl_kind, ctrl_elem);
    }
    _compute_result_status(ac, id_me_to_solver, solved, end_state, sharing);
    results_gen_target_p_.clear();
}

void LSGrid::_compute_result_status(bool ac,
                                    const SolverBusIdVect & id_me_to_solver,
                                    const SolvedByAlgo & solved,
                                    const OuterEndState & end_state,
                                    const std::vector<bool> & sharing)
{
    const SolverBusLayout & layout = ac ? static_cast<const SolverBusLayout &>(ac_cache_)
                                        : static_cast<const SolverBusLayout &>(dc_cache_);
    const int nb_bus_solver = static_cast<int>(layout.id_solver_to_me.size());

    // ---- voltage control: the elements the solve held a voltage with ----------------
    // a local regulator holds its own bus when the solve pinned its magnitude (a PV bus, or a
    // slack bus); the others the algorithm solved for itself, which its controller list says.
    // A DC solve holds no voltage: every status stays NOT_REGULATING.
    std::vector<bool> vm_pinned;
    if(ac){
        vm_pinned.assign(static_cast<std::size_t>(nb_bus_solver), false);
        auto pin = [&](int bus_solver){
            if(bus_solver >= 0 && bus_solver < nb_bus_solver) vm_pinned[static_cast<std::size_t>(bus_solver)] = true;
        };
        for(std::size_t k = 0; k < layout.bus_pv.size(); ++k) pin(layout.bus_pv[k].cast_int());
        for(std::size_t k = 0; k < layout.slack_bus_id_solver.size(); ++k) pin(layout.slack_bus_id_solver[k].cast_int());
    }
    generators_.compute_res_voltage_control_status(vm_pinned, solved.gens, id_me_to_solver, ac);
    storages_.compute_res_voltage_control_status(vm_pinned, solved.storages, id_me_to_solver, ac);
    svcs_.compute_res_voltage_control_status(vm_pinned, solved.svcs, id_me_to_solver, ac);
    hvdc_lines_.compute_res_voltage_control_status(vm_pinned, solved.stations_1, solved.stations_2, id_me_to_solver, ac);

    // ---- the slack: the units that took a share of the imbalance --------------------
    generators_.compute_res_slack_status(id_me_to_solver, sharing);
    storages_.compute_res_slack_status(id_me_to_solver, sharing);
    loads_.compute_res_slack_status(id_me_to_solver, sharing);
    sgens_.compute_res_slack_status(id_me_to_solver, sharing);

    // ---- what the outer loops changed on top of the solve's reading ------------------
    // (empty without them): the units ReactiveLimits held at a reactive limit, the SVCs
    // VoltageMonitoring switched on, the units DistributedSlack shared the mismatch on or
    // parked at a bound -- which the solve's labelling, pv list, controller list and own
    // sharing do not show
    generators_.override_res_voltage_control_status(end_state.gen_voltage_control);
    storages_.override_res_voltage_control_status(end_state.storage_voltage_control);
    svcs_.override_res_voltage_control_status(end_state.svc_voltage_control);
    hvdc_lines_.override_res_voltage_control_status(end_state.station_1_voltage_control,
                                                    end_state.station_2_voltage_control);
    svcs_.override_res_standby_status(end_state.svc_standby);
    generators_.override_res_slack_status(end_state.gen_slack);
    storages_.override_res_slack_status(end_state.storage_slack);
    loads_.override_res_slack_status(end_state.load_slack);
    sgens_.override_res_slack_status(end_state.sgen_slack);

    // ---- the reactive limits in force: at the target P the outer loops left -----------
    const real_type nan = std::numeric_limits<real_type>::quiet_NaN();
    const GlobalBusIdVect & gen_bus = generators_.get_bus_id();
    for(int gen_id = 0; gen_id < generators_.nb(); ++gen_id){
        real_type lo = nan, hi = nan;
        if(ac && generators_.get_status(gen_id)){
            const int bus_me = gen_bus(gen_id).cast_int();
            if(bus_me >= 0 && id_me_to_solver[bus_me].cast_int() != BaseConstants::_deactivated_bus_id){
                gen_limits_at_outer_target(gen_id, results_gen_target_p_, lo, hi);
            }
        }
        generators_.set_res_q_limits(gen_id, lo, hi);
    }
}

std::vector<bool> LSGrid::_slack_sharing_buses(bool ac) const
{
    const SolverBusLayout & layout = ac ? static_cast<const SolverBusLayout &>(ac_cache_)
                                        : static_cast<const SolverBusLayout &>(dc_cache_);
    return slack_sharing_buses(layout, ac ? _algo : _dc_algo, ac);
}

int LSGrid::unique_sharing_bus(const std::vector<bool> & sharing)
{
    int res = -1;
    for(std::size_t b = 0; b < sharing.size(); ++b){
        if(!sharing[b]) continue;
        if(res >= 0) return -1;
        res = static_cast<int>(b);
    }
    return res;
}

std::vector<bool> LSGrid::slack_sharing_buses(const SolverBusLayout & layout, const AlgorithmSelector & algo, bool ac)
{
    return slack_sharing_buses(layout, algo, ac, layout.slack_weights);
}

std::vector<bool> LSGrid::slack_sharing_buses(const SolverBusLayout & layout, const AlgorithmSelector & algo, bool ac,
                                              const RealVect & weights)
{
    const int nb_bus_solver = static_cast<int>(layout.id_solver_to_me.size());
    std::vector<bool> sharing(static_cast<std::size_t>(nb_bus_solver), false);
    const SolverBusIdVect & slack = layout.slack_bus_id_solver;
    auto share = [&](int bus_solver){
        if(bus_solver >= 0 && bus_solver < nb_bus_solver) sharing[static_cast<std::size_t>(bus_solver)] = true;
    };
    if(algo.distributes_slack()){
        if(ac && algo.supports_outer_loops()){
            // NROuterDist_*: its Newton shares on the DistributedSlack loop's units, or on the
            // reference alone without one (NROuterInner::apply_controls), never by the layout's
            // weights, and what the units took is folded into their targets, published as such
            // (OuterLoopAlgo::_fold_slack_share): what is left sits on the reference, as after
            // NROuter_*
            if(slack.size() > 0) share(slack[0].cast_int());
            return sharing;
        }
        // by weight, on every bus carrying one: the weights compute_results split the
        // imbalance with -- the reference alone when no unit shares (e_ref, see
        // _normalised_slack_weights)
        for(int b = 0; b < nb_bus_solver && b < weights.size(); ++b){
            if(weights(b) > 0.) sharing[static_cast<std::size_t>(b)] = true;
        }
        return sharing;
    }
    // a single-slack algorithm: the buses it left without an active power equation absorb the
    // imbalance (the reference for NRSing_* and NROuter_*, every slack bus for NRSing_* with
    // the fixed-phasor opt-in), which a Newton-Raphson says through its equations ...
    if(ac && algo.supports_jacobian()){
        try{
            const IntVect p_buses = algo.get_p_buses_python();
            std::vector<bool> has_p(static_cast<std::size_t>(nb_bus_solver), false);
            for(Eigen::Index k = 0; k < p_buses.size(); ++k){
                const int b = p_buses(k);
                if(b >= 0 && b < nb_bus_solver) has_p[static_cast<std::size_t>(b)] = true;
            }
            for(std::size_t k = 0; k < slack.size(); ++k){
                const int b = slack[k].cast_int();
                if(b >= 0 && b < nb_bus_solver && !has_p[static_cast<std::size_t>(b)]) share(b);
            }
            return sharing;
        } catch(const std::exception &){
            // a plugin that does not list its equations: the convention below
        }
    }
    // ... and the others by convention: the reference bus alone, the other slack buses PV
    // (BaseAlgo::retrieve_pv_with_slack)
    if(slack.size() > 0) share(slack[0].cast_int());
    return sharing;
}

bool LSGrid::_publish_active_power_balance(bool ac, const SolveReadout & readout)
{
    const SolverBusLayout & layout = ac ? static_cast<const SolverBusLayout &>(ac_cache_)
                                        : static_cast<const SolverBusLayout &>(dc_cache_);
    // the outer loops (NROuter_*) move the targets of the units they share the balancing on
    // (DistributedSlack): that part is theirs too
    real_type moved_mw = 0.;
    if(ac){
        const OuterEndState & end_state = readout.end_state;
        const auto moved = [](const std::vector<real_type> & target, const RealVect & own, real_type sign){
            real_type res = 0.;
            for(std::size_t k = 0; k < target.size() && static_cast<Eigen::Index>(k) < own.size(); ++k){
                if(std::isfinite(target[k])) res += sign * (target[k] - own(static_cast<Eigen::Index>(k)));
            }
            return res;
        };
        moved_mw += moved(end_state.gen_target_p, generators_.get_target_p(), 1.);
        moved_mw += moved(end_state.storage_target_p, storages_.get_target_p(), -1.);
        moved_mw += moved(end_state.load_target_p, loads_.get_target_p(), -1.);
        moved_mw += moved(end_state.sgen_target_p, sgens_.get_target_p(), 1.);
    }
    // what the sharing buses absorbed: split onto the units that share there (compute_results),
    // kept by a sharing bus none shares on -- the reference of a single slack without a unit,
    // the e_ref fallback of an algorithm that distributes
    const ActivePowerBalance balance = active_power_balance(readout.active_mismatch, readout.sharing,
                                                            layout.slack_raw_weights,
                                                            ac ? &readout.end_state : nullptr,
                                                            moved_mw, max_active_power_mismatch_mw_);
    active_power_balancing_mw_ = balance.balancing;
    active_power_mismatch_mw_ = balance.mismatch;
    return balance.unbalanced;
}

LSGrid::ActivePowerBalance LSGrid::active_power_balance(const RealVect & active_mismatch,
                                                        const std::vector<bool> & sharing,
                                                        const RealVect & unit_weight,
                                                        const OuterEndState * end_state,
                                                        real_type moved_by_loops_mw,
                                                        real_type max_mismatch_mw)
{
    ActivePowerBalance res;
    const Eigen::Index nb_bus = std::min<Eigen::Index>(active_mismatch.size(), static_cast<Eigen::Index>(sharing.size()));
    for(Eigen::Index b = 0; b < nb_bus; ++b){
        if(!sharing[static_cast<std::size_t>(b)]) continue;
        res.balancing += active_mismatch(b);
        if(!(b < unit_weight.size() && unit_weight(b) > 0.)) res.mismatch += active_mismatch(b);
    }
    res.balancing += moved_by_loops_mw;
    // What a DistributedSlack loop leaves on the reference is within its own tolerance,
    // OpenLoadFlow's slackBusPMaxMismatch, whether it shared down to it or found the mismatch
    // within it from the start -- reported, and accepted by the loop's criterion as
    // OpenLoadFlow does. Without such a loop, the threshold.
    bool loops_shared = false;
    real_type accepted = max_mismatch_mw;
    if(end_state != nullptr){
        const auto any_shared = [](const std::vector<int> & statuses){
            for(int status : statuses){
                if(status == static_cast<int>(SlackStatus::SHARING)) return true;
            }
            return false;
        };
        loops_shared = any_shared(end_state->gen_slack) || any_shared(end_state->storage_slack) ||
                       any_shared(end_state->load_slack) || any_shared(end_state->sgen_slack);
        // NaN without a DistributedSlack loop in the solve: the comparison is false
        if(end_state->slack_bus_p_max_mismatch_mw > accepted) accepted = end_state->slack_bus_p_max_mismatch_mw;
    }
    res.unbalanced = !loops_shared && std::abs(res.mismatch) > accepted;
    return res;
}

RealVect LSGrid::get_gen_slack_shares() const
{
    const int nb_gen = static_cast<int>(generators_.nb());
    const int nb_storage = static_cast<int>(storages_.nb());
    const std::vector<bool> & gen_status = generators_.get_status();
    const std::vector<bool> & storage_status = storages_.get_status();
    RealVect res = RealVect::Zero(nb_gen);
    real_type total = 0.;
    for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
        if(!gen_status[gen_id]) continue;
        const real_type w = generators_.get_newton_slack_weight(gen_id);
        if(w <= BaseConstants::_tol_equal_float) continue;
        res(gen_id) = w;
        total += w;
    }
    for(int storage_id = 0; storage_id < nb_storage; ++storage_id){
        if(!storage_status[storage_id]) continue;
        const real_type w = storages_.get_newton_slack_weight(storage_id);
        if(w > BaseConstants::_tol_equal_float) total += w;
    }
    // the loads and static generators that share take their part of the total too
    for(int load_id = 0; load_id < loads_.nb(); ++load_id){
        if(!loads_.get_status(load_id)) continue;
        const real_type w = loads_.get_newton_slack_weight(load_id);
        if(w > BaseConstants::_tol_equal_float) total += w;
    }
    for(int sgen_id = 0; sgen_id < sgens_.nb(); ++sgen_id){
        if(!sgens_.get_status(sgen_id)) continue;
        const real_type w = sgens_.get_newton_slack_weight(sgen_id);
        if(w > BaseConstants::_tol_equal_float) total += w;
    }
    if(total > BaseConstants::_tol_equal_float) res /= total;
    return res;
}

namespace {

// whether a sorted list of units (null: none) has that one
bool in_terminals(const std::vector<std::pair<TerminalKind, int> > * units, TerminalKind kind, int el_id)
{
    return units != nullptr && std::binary_search(units->begin(), units->end(), std::make_pair(kind, el_id));
}

}  // namespace

void LSGrid::generator_results(bool ac,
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
                               const std::vector<std::pair<int, int> > & gen_placed,
                               const std::vector<real_type> & outer_gen_target_p,
                               const SlackWeightOverride * gen_weights,
                               const SlackWeightOverride * storage_weights,
                               const std::vector<bool> * load_off,
                               const std::vector<bool> * sgen_off,
                               const std::vector<std::pair<TerminalKind, int> > * no_q_share) const
{
    const int nb_gen = static_cast<int>(generators_.nb());
    const auto check_size = [nb_gen](std::size_t size, const char * what){
        if(size != 0 && size != static_cast<std::size_t>(nb_gen)){
            std::ostringstream exc_;
            exc_ << "LSGrid::generator_results: '" << what << "' has " << size << " elements, expected "
                 << nb_gen << " (one per generator) or none.";
            throw std::runtime_error(exc_.str());
        }
    };
    check_size(gen_off.size(), "gen_off");
    check_size(no_slack_share.size(), "no_slack_share");
    if(target_p_mw.size() != nb_gen){
        std::ostringstream exc_;
        exc_ << "LSGrid::generator_results: 'target_p_mw' has " << target_p_mw.size()
             << " elements, expected " << nb_gen << " (one per generator).";
        throw std::runtime_error(exc_.str());
    }
    const auto is_off = [&gen_off](int gen_id){ return !gen_off.empty() && gen_off[gen_id]; };
    const auto is_suspended = [no_q_share](int gen_id){ return in_terminals(no_q_share, TerminalKind::GEN, gen_id); };
    const std::vector<bool> & status = generators_.get_status();
    // the generators placed on a bus of their own: on whatever their base status, and
    // left out of everything below that reads their base bus
    std::vector<bool> placed(static_cast<std::size_t>(nb_gen), false);
    for(const auto & gen_bus : gen_placed){
        if(gen_bus.first < 0 || gen_bus.first >= nb_gen){
            std::ostringstream exc_;
            exc_ << "LSGrid::generator_results: 'gen_placed' names generator " << gen_bus.first
                 << ", there are " << nb_gen << ".";
            throw std::runtime_error(exc_.str());
        }
        placed[gen_bus.first] = true;
    }

    // ---- P: the setpoint, then the distributed slack (see compute_results) ----------
    p_mw = RealVect::Zero(nb_gen);
    for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
        if((status[gen_id] || placed[gen_id]) && !is_off(gen_id)) p_mw(gen_id) = target_p_mw(gen_id);
    }
    std::vector<bool> slack_off(static_cast<std::size_t>(nb_gen), false);
    for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
        slack_off[gen_id] = is_off(gen_id) || placed[gen_id] || (!no_slack_share.empty() && no_slack_share[gen_id]);
    }
    const RealVect raw_weights = _raw_slack_weights_solver(static_cast<size_t>(active_mismatch_mw.size()),
                                                           id_me_to_solver, &slack_off,
                                                           storage_no_slack_share.empty() ? nullptr : &storage_no_slack_share,
                                                           gen_weights, storage_weights, load_off, sgen_off);
    generators_.add_p_slack(p_mw, active_mismatch_mw, id_me_to_solver, raw_weights, slack_off, gen_weights);

    // ---- Q: what needs no powerflow, the residual shares, the write-back -------------
    q_mvar = RealVect::Zero(nb_gen);
    if(!ac) return;
    // a non-regulating unit whose target P the outer loops moved: its target Q followed (as
    // compute_results publishes it)
    const auto target_q = [this, &outer_gen_target_p](int gen_id){
        return gen_target_q_at_outer_target(gen_id, outer_gen_target_p);
    };
    for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
        real_type q;
        if(is_off(gen_id) || placed[gen_id]) continue;  // 0, or below
        if(status[gen_id] && (!generators_.is_regulator_on(gen_id) || is_suspended(gen_id))) q_mvar(gen_id) = target_q(gen_id);
        else if(generators_.q_without_powerflow(gen_id, q)) q_mvar(gen_id) = q;
    }
    const SolvedByAlgo solved = _q_solved_by_algo(ctrl_kind, ctrl_elem);
    if(reactive_mismatch_mvar.size() > 0){
        // a placed generator is left out of its base bus' shares ...
        std::vector<bool> share_off;
        if(!gen_placed.empty()){
            share_off = placed;
            for(int gen_id = 0; gen_id < nb_gen; ++gen_id) if(is_off(gen_id)) share_off[gen_id] = true;
        }
        const std::vector<bool> * share_off_ptr = !share_off.empty() ? &share_off :
                                                  (gen_off.empty() ? nullptr : &gen_off);
        std::vector<QShare> shares = _collect_q_residual_shares(solved, outer_gen_target_p, share_off_ptr, no_q_share);
        // ... and, when it pins the bus it is placed on, takes a share of that one. The
        // others publish what needs no powerflow: their setpoint, or 0 for one treated
        // as off (q_without_powerflow, without its base-status test).
        for(const auto & gen_bus : gen_placed){
            const int gen_id = gen_bus.first;
            if(is_off(gen_id)) continue;
            if(is_suspended(gen_id)){
                q_mvar(gen_id) = target_q(gen_id);
            } else if(generators_.would_be_local_voltage_controller(gen_id)){
                shares.push_back(_gen_q_share(gen_id, gen_bus.second, outer_gen_target_p));
            } else if(!generators_.is_regulator_on(gen_id)){
                q_mvar(gen_id) = target_q(gen_id);
            }
        }
        const std::vector<real_type> q_values = _q_residual_values(shares, reactive_mismatch_mvar, id_me_to_solver);
        for(std::size_t k = 0; k < shares.size(); ++k){
            if(shares[k].kind == VoltageControlSolverData::GEN) q_mvar(shares[k].elem_id) = q_values[k];
        }
    }
    for(int i = 0; i < static_cast<int>(ctrl_q.size()); ++i){
        if(ctrl_kind(i) != VoltageControlSolverData::GEN) continue;
        const int gen_id = ctrl_elem(i);
        if(gen_id < 0 || gen_id >= nb_gen || is_off(gen_id) || placed[gen_id] || is_suspended(gen_id)) continue;
        q_mvar(gen_id) = ctrl_q(i) * sn_mva_;
    }
}

void LSGrid::_throw_unknown_controller_kind(const std::string & fun_name, int kind)
{
    std::ostringstream exc_;
    exc_ << fun_name << ": unknown voltage controller kind " << kind << ".";
    throw std::runtime_error(exc_.str());
}

void LSGrid::_fill_bus_mismatch_ac(const Eigen::Ref<const CplxVect> & V,
                                   RealVect & active_mismatch,
                                   RealVect * reactive_mismatch)
{
    // What the elements at each bus actually produced.
    //
    // Taken from the ALGORITHM's own per-bus mismatch when it leaves one behind,
    // rather than re-derived here. That is not only cheaper (it saves a sparse
    // Ybus . V product, its heap temporary and a full complex pass per solve) --
    // it is the only version that is right, because an algorithm's mismatch
    // already accounts for the state IT solved for and this function cannot:
    //
    //   mis_bus_ = V .* conj(Ybus . V) - Sbus              (the raw residual)
    //            + slack_absorbed * slack_weights          (MultiSlack)
    //            + the angle-droop hvdc flows              (Hvdc)
    //            - i * the voltage controllers' reactive output   (VoltageControl)
    //
    // Every one of those adjustments is exactly the correction this function needs,
    // because every one of them is an injection that HAS its own published model and
    // must therefore not be charged to the generators a second time:
    //
    //   * REACTIVE. Only VoltageControl touches the imaginary part, and it touches it
    //     only at a controller's bus -- whose elements are served by the write-back,
    //     never by the redistribution. So at every bus the redistribution does serve,
    //     `mis_bus_.imag()` IS the raw reactive residual, which is what a
    //     locally-regulating generator produced.
    //
    //   * ACTIVE. The droop flows are already subtracted (Hvdc adds +p_flow, and a
    //     station's published injection is -p_flow), so a slack generator sharing a
    //     bus with a droop station is no longer charged with the station's power.
    //     What remains to undo is the distributed-slack term, which is the slack's own
    //     output and the very thing being computed: subtracting it back out leaves the
    //     raw active residual for a family that has no such unknown (the reference bus
    //     of a single-slack solve, Gauss-Seidel), and leaves `-slack_absorbed * weight`
    //     for one that does -- its P equation having driven `mis_bus_.real()` to zero
    //     there. One expression covers both.
    //
    // An algorithm that leaves no usable mismatch (a plugin that did not opt in --
    // see BaseAlgo::fills_bus_mismatch) falls back to deriving it here, which is what
    // every family did before.
    if(_algo.fills_bus_mismatch()){
        const Eigen::Ref<const CplxVect> mis = _algo.get_bus_mismatch();
        const real_type slack_absorbed = _algo.get_slack_absorbed();
        if(reactive_mismatch != nullptr) *reactive_mismatch = mis.imag() * sn_mva_;
        active_mismatch = (mis.real().array() -
                           slack_absorbed * ac_cache_.slack_weights.array()) * sn_mva_;
    } else {
        // Ybus . V into a member buffer: inside a coefficient-wise expression it is
        // a sparse-times-dense product Eigen can only evaluate into a heap temporary
        ybus_v_res_.noalias() = ac_cache_.mat * V;
        const CplxVect mismatch = V.array() * ybus_v_res_.array().conjugate()
                                  - ac_cache_.inj.array();
        active_mismatch = mismatch.real() * sn_mva_;
        if(reactive_mismatch != nullptr) *reactive_mismatch = mismatch.imag() * sn_mva_;
    }
}

void LSGrid::_fill_bus_mismatch_dc(Eigen::Index nb_bus_solver, RealVect & active_mismatch) const
{
    // distributed slack (DC): the global active power imbalance -sum(Pbus) is shared among the
    // participating slack buses proportionally to their (normalized) slack weights. With a single
    // slack this assigns the whole imbalance to the reference bus (historical behaviour).
    active_mismatch = RealVect::Zero(nb_bus_solver);
    const real_type imbalance = -dc_cache_.inj.sum() * sn_mva_;
    if(dc_cache_.slack_weights.size() == active_mismatch.size()){
        for(int k=0; k < dc_cache_.slack_weights.size(); ++k){
            if(dc_cache_.slack_weights(k) <= BaseConstants::my_zero_) continue;
            active_mismatch(k) = dc_cache_.slack_weights(k) * imbalance;
        }
    } else {
        // fallback (should not happen): assign the whole imbalance to the reference slack bus
        const SolverBusId id_slack = dc_cache_.slack_bus_id_solver(0);
        active_mismatch(id_slack.cast_int()) = imbalance;
    }
}

LSGrid::SolvedByAlgo LSGrid::_q_solved_by_algo(const IntVect & ctrl_kind, const IntVect & ctrl_elem) const
{
    SolvedByAlgo res;
    res.gens.assign(static_cast<std::size_t>(generators_.nb()), false);
    res.storages.assign(static_cast<std::size_t>(storages_.nb()), false);
    res.svcs.assign(static_cast<std::size_t>(svcs_.nb()), false);
    res.stations_1.assign(static_cast<std::size_t>(hvdc_lines_.nb()), false);
    res.stations_2.assign(static_cast<std::size_t>(hvdc_lines_.nb()), false);
    const auto mark = [](std::vector<bool> & of_kind, int elem_id){
        if(elem_id >= 0 && elem_id < static_cast<int>(of_kind.size())) of_kind[static_cast<std::size_t>(elem_id)] = true;
    };
    for(int i = 0; i < static_cast<int>(ctrl_kind.size()); ++i){
        const int elem_id = ctrl_elem(i);
        switch(ctrl_kind(i)){
            case VoltageControlSolverData::GEN: mark(res.gens, elem_id); break;
            case VoltageControlSolverData::STORAGE: mark(res.storages, elem_id); break;
            case VoltageControlSolverData::SVC: mark(res.svcs, elem_id); break;
            // elem_id is the hvdc LINE id for both station kinds
            case VoltageControlSolverData::HVDC_SIDE_1: mark(res.stations_1, elem_id); break;
            case VoltageControlSolverData::HVDC_SIDE_2: mark(res.stations_2, elem_id); break;
            default:
                _throw_unknown_controller_kind("LSGrid::_q_solved_by_algo", ctrl_kind(i));
        }
    }
    return res;
}

LSGrid::QShare LSGrid::_gen_q_share(int gen_id, int bus_id, const std::vector<real_type> & outer_target_p) const
{
    QShare sh{bus_id, generators_.get_max_q(gen_id) - generators_.get_min_q(gen_id),
              VoltageControlSolverData::GEN, gen_id};
    gen_limits_at_outer_target(gen_id, outer_target_p, sh.min_q, sh.max_q);
    const real_type key = generators_.get_reactive_key(gen_id);
    if(std::isfinite(key) && key > 0.) sh.key = key;
    sh.range_max = (gen_reactive_range_max_.size() > gen_id && std::isfinite(gen_reactive_range_max_(gen_id)))
                   ? gen_reactive_range_max_(gen_id) : sh.span;
    return sh;
}

LSGrid::QShare LSGrid::_station_q_share(int hvdc_id, int side) const
{
    QShare sh{hvdc_lines_.get_station_bus(hvdc_id, side).cast_int(),
              hvdc_lines_.get_station_q_range_mvar(hvdc_id, side),
              side == 1 ? VoltageControlSolverData::HVDC_SIDE_1 : VoltageControlSolverData::HVDC_SIDE_2,
              hvdc_id};
    sh.min_q = hvdc_lines_.get_station_min_q_mvar(hvdc_id, side);
    sh.max_q = hvdc_lines_.get_station_max_q_mvar(hvdc_id, side);
    sh.range_max = _station_range_max(hvdc_id, side, sh.span);
    return sh;
}

LSGrid::QShare LSGrid::_storage_q_share(int storage_id) const
{
    QShare sh{storages_.get_bus_id()(storage_id).cast_int(), storages_.get_reactive_range(storage_id),
              VoltageControlSolverData::STORAGE, storage_id};
    sh.min_q = storages_.get_min_q(storage_id);
    sh.max_q = storages_.get_max_q(storage_id);
    sh.range_max = sh.span;
    return sh;
}

std::vector<LSGrid::QShare> LSGrid::_collect_q_residual_shares(const SolvedByAlgo & solved,
                                                               const std::vector<real_type> & outer_target_p,
                                                               const std::vector<bool> * gen_off,
                                                               const std::vector<std::pair<TerminalKind, int> > * no_q_share) const
{
    // Everything else has already been published: set_q wrote the ones whose value
    // needs no powerflow, and the write-back writes the ones the algorithm solved for.
    // What is left is the units (an SVC never) that pin their own bus' voltage
    // without any "fancy" control on it -- a plain PV bus.
    //
    // They are collected as a flat list rather than through three nb_bus vectors
    // accumulated over every generator and station on the grid (which is what this
    // used to be, and which ran on every solve whether or not a single bus needed it).
    std::vector<QShare> shares;
    const int nb_gen = static_cast<int>(generators_.nb());
    shares.reserve(static_cast<std::size_t>(nb_gen));
    const GlobalBusIdVect & gen_buses = generators_.get_bus_id();
    for(int gen_id = 0; gen_id < nb_gen; ++gen_id){
        if(gen_off != nullptr && static_cast<std::size_t>(gen_id) < gen_off->size() && (*gen_off)[gen_id]) continue;
        if(!generators_.takes_q_residual_share(gen_id, solved.gens)) continue;
        if(in_terminals(no_q_share, TerminalKind::GEN, gen_id)) continue;
        shares.push_back(_gen_q_share(gen_id, gen_buses(gen_id).cast_int(), outer_target_p));
    }
    const int nb_hvdc = static_cast<int>(hvdc_lines_.nb());
    for(int hvdc_id = 0; hvdc_id < nb_hvdc; ++hvdc_id){
        for(int side = 1; side <= 2; ++side){
            const std::vector<bool> & mask = (side == 1) ? solved.stations_1 : solved.stations_2;
            if(!hvdc_lines_.station_takes_q_residual_share(hvdc_id, side, mask)) continue;
            if(in_terminals(no_q_share, side == 1 ? TerminalKind::HVDC_SIDE_1 : TerminalKind::HVDC_SIDE_2, hvdc_id)) continue;
            shares.push_back(_station_q_share(hvdc_id, side));
        }
    }
    const int nb_storage = static_cast<int>(storages_.nb());
    for(int storage_id = 0; storage_id < nb_storage; ++storage_id){
        if(!storages_.takes_q_residual_share(storage_id, solved.storages)) continue;
        if(in_terminals(no_q_share, TerminalKind::STORAGE, storage_id)) continue;
        shares.push_back(_storage_q_share(storage_id));
    }
    return shares;
}

void LSGrid::set_gen_capability_curves(const Eigen::Ref<const Eigen::VectorXi> & gen_id,
                                       const Eigen::Ref<const RealVect> & p_mw,
                                       const Eigen::Ref<const RealVect> & min_q_mvar,
                                       const Eigen::Ref<const RealVect> & max_q_mvar)
{
    const Eigen::Index n = gen_id.size();
    if(p_mw.size() != n || min_q_mvar.size() != n || max_q_mvar.size() != n){
        throw std::runtime_error("LSGrid::set_gen_capability_curves: the four vectors must have the same size.");
    }
    std::vector<std::vector<std::array<real_type, 3> > > curves(static_cast<std::size_t>(generators_.nb()));
    for(Eigen::Index k = 0; k < n; ++k){
        const int g = gen_id(k);
        if(g < 0 || g >= generators_.nb()){
            throw std::runtime_error("LSGrid::set_gen_capability_curves: unknown generator id.");
        }
        if(!std::isfinite(p_mw(k)) || !std::isfinite(min_q_mvar(k)) || !std::isfinite(max_q_mvar(k))){
            throw std::runtime_error("LSGrid::set_gen_capability_curves: every point must be finite.");
        }
        curves[static_cast<std::size_t>(g)].push_back({p_mw(k), min_q_mvar(k), max_q_mvar(k)});
    }
    for(auto & curve : curves){
        std::stable_sort(curve.begin(), curve.end(),
                         [](const std::array<real_type, 3> & a, const std::array<real_type, 3> & b){ return a[0] < b[0]; });
    }
    gen_curves_ = std::move(curves);
}

namespace {

// A generator's curve at `p_mw`: its limits (MVar) and their slopes (MVar per MW), from the
// segment p lies on or the end one it extrapolates. False without a curve.
bool curve_at(const std::vector<std::array<real_type, 3> > & curve, real_type p_mw,
              real_type & min_q, real_type & max_q, real_type & dmin_q, real_type & dmax_q)
{
    // ReactiveCapabilityCurveUtil (powsybl-core), with extrapolation as OpenLoadFlow asks
    if(curve.size() < 2 || !std::isfinite(p_mw)) return false;
    std::size_t i = 0;
    while(i + 2 < curve.size() && p_mw > curve[i + 1][0]) ++i;
    const auto & a = curve[i];
    const auto & b = curve[i + 1];
    if(b[0] == a[0]) return false;
    const real_type t = (p_mw - a[0]) / (b[0] - a[0]);
    min_q = a[1] + (b[1] - a[1]) * t;
    max_q = a[2] + (b[2] - a[2]) * t;
    dmin_q = (b[1] - a[1]) / (b[0] - a[0]);
    dmax_q = (b[2] - a[2]) / (b[0] - a[0]);
    if(min_q > max_q){
        min_q = max_q = (min_q + max_q) / 2.;
        dmin_q = dmax_q = (dmin_q + dmax_q) / 2.;
    }
    return true;
}

}  // namespace

bool LSGrid::gen_limits_at(int gen_id, real_type p_mw, real_type & min_q, real_type & max_q) const
{
    if(gen_id < 0 || static_cast<std::size_t>(gen_id) >= gen_curves_.size()) return false;
    real_type dmin_q, dmax_q;
    return curve_at(gen_curves_[static_cast<std::size_t>(gen_id)], p_mw, min_q, max_q, dmin_q, dmax_q);
}

bool LSGrid::gen_limit_slopes_at(int gen_id, real_type p_mw, real_type & dmin_q, real_type & dmax_q) const
{
    if(gen_id < 0 || static_cast<std::size_t>(gen_id) >= gen_curves_.size()) return false;
    real_type min_q, max_q;
    return curve_at(gen_curves_[static_cast<std::size_t>(gen_id)], p_mw, min_q, max_q, dmin_q, dmax_q);
}

namespace {

// generator `gen_id`'s entry of a per-generator vector, NaN past its end
real_type outer_target_of(int gen_id, const std::vector<real_type> & outer_target_p)
{
    return static_cast<std::size_t>(gen_id) < outer_target_p.size() ? outer_target_p[static_cast<std::size_t>(gen_id)]
                                                                    : std::numeric_limits<real_type>::quiet_NaN();
}

}  // namespace

void LSGrid::gen_limits_at_outer_target(int gen_id, const std::vector<real_type> & outer_target_p,
                                        real_type & min_q, real_type & max_q) const
{
    gen_limits_at_outer_target(gen_id, outer_target_of(gen_id, outer_target_p), min_q, max_q);
}

void LSGrid::gen_limits_at_outer_target(int gen_id, real_type outer_target_p,
                                        real_type & min_q, real_type & max_q) const
{
    min_q = generators_.get_min_q(gen_id);
    max_q = generators_.get_max_q(gen_id);
    if(!std::isfinite(outer_target_p)) return;
    real_type lo, hi;
    if(gen_limits_at(gen_id, outer_target_p, lo, hi)){ min_q = lo; max_q = hi; }
}

void LSGrid::gen_limit_slopes_at_outer_target(int gen_id, real_type outer_target_p,
                                              real_type & dmin_q, real_type & dmax_q) const
{
    // the limits gen_limits_at_outer_target reads: the fixed ones do not move
    dmin_q = 0.;
    dmax_q = 0.;
    if(!std::isfinite(outer_target_p)) return;
    real_type lo, hi;
    if(gen_limit_slopes_at(gen_id, outer_target_p, lo, hi)){ dmin_q = lo; dmax_q = hi; }
}

real_type LSGrid::gen_target_q_at_outer_target(int gen_id, const std::vector<real_type> & outer_target_p) const
{
    return gen_target_q_at_outer_target(gen_id, outer_target_of(gen_id, outer_target_p));
}

real_type LSGrid::gen_target_q_at_outer_target(int gen_id, real_type outer_target_p) const
{
    const real_type target_q = generators_.get_target_q()(gen_id);
    if(gen_raw_target_q_.size() <= gen_id || !std::isfinite(gen_raw_target_q_(gen_id)) ||
       !std::isfinite(outer_target_p)) return target_q;
    real_type lo, hi;
    gen_limits_at_outer_target(gen_id, outer_target_p, lo, hi);
    real_type q = gen_raw_target_q_(gen_id);
    if(q < lo) q = lo;  // a NaN limit clamps nothing
    else if(q > hi) q = hi;
    return q;
}

real_type LSGrid::_station_range_max(int hvdc_id, int side, real_type span) const
{
    const RealVect & range = side == 1 ? station_reactive_range_max1_ : station_reactive_range_max2_;
    return (range.size() > hvdc_id && std::isfinite(range(hvdc_id))) ? range(hvdc_id) : span;
}

void LSGrid::_dispatch_q_olf(const std::vector<const QShare *> & units, real_type q_mvar,
                             real_type sn_mva, std::vector<real_type> & q_out)
{
    // AbstractLfBus.updateGeneratorsState / dispatchQ (OpenLoadFlow 2.3.0), in MVar
    const real_type eps = 1e-5 * sn_mva;               // Q_DISPATCH_EPSILON, pu of its base
    const real_type plausible = 1000.;                 // PLAUSIBLE_REACTIVE_LIMITS, MVar
    const real_type min_range = 1., max_range = 1e4;   // PlausibleValues, MVar
    const std::size_t n = units.size();
    q_out.assign(n, 0.);
    // the shares of `q` among the units `idx`: their keys, else their widest ranges, else equal
    auto split = [&](const std::vector<std::size_t> & idx, real_type q, std::vector<real_type> & share) {
        share.assign(idx.size(), 0.);
        real_type sum_keys = 0.;
        bool keyed = true;
        for (std::size_t i : idx) { if (!std::isfinite(units[i]->key)) { keyed = false; break; } sum_keys += units[i]->key; }
        if (keyed && sum_keys != 0.) {
            for (std::size_t a = 0; a < idx.size(); ++a) share[a] = units[idx[a]]->key / sum_keys * q;
            return;
        }
        real_type sum_ranges = 0.;
        bool all_plausible = true;
        for (std::size_t i : idx) {
            const QShare & u = *units[i];
            const real_type range = u.max_q - u.min_q;
            if (!(std::abs(u.min_q) < plausible && std::abs(u.max_q) < plausible && range > min_range && range < max_range)) {
                all_plausible = false;
                break;
            }
            sum_ranges += u.range_max;
        }
        if (all_plausible && sum_ranges != 0.) {
            for (std::size_t a = 0; a < idx.size(); ++a) share[a] = units[idx[a]]->range_max / sum_ranges * q;
            return;
        }
        for (std::size_t a = 0; a < idx.size(); ++a) share[a] = q / static_cast<real_type>(idx.size());
    };
    std::vector<std::size_t> active(n);
    for (std::size_t i = 0; i < n; ++i) active[i] = i;
    real_type to_dispatch = q_mvar;
    std::vector<real_type> share;
    while (!active.empty() && std::abs(to_dispatch) > eps) {
        split(active, to_dispatch, share);
        real_type residue = 0.;
        std::vector<std::size_t> still;
        for (std::size_t a = 0; a < active.size(); ++a) {
            const std::size_t i = active[a];
            const real_type q = q_out[i] + share[a];
            if (q < units[i]->min_q) { residue += q - units[i]->min_q; q_out[i] = units[i]->min_q; }
            else if (q > units[i]->max_q) { residue += q - units[i]->max_q; q_out[i] = units[i]->max_q; }
            else { q_out[i] = q; still.push_back(i); }
        }
        active.swap(still);
        to_dispatch = residue;
    }
    // more than every unit can take (a bus kept PV to help the convergence): past the limits
    if (n > 0 && std::abs(to_dispatch) > eps) {
        std::vector<std::size_t> all(n);
        for (std::size_t i = 0; i < n; ++i) all[i] = i;
        split(all, to_dispatch, share);
        for (std::size_t i = 0; i < n; ++i) q_out[i] += share[i];
    }
}

std::vector<real_type> LSGrid::_q_residual_values(const std::vector<QShare> & shares,
                                                 const Eigen::Ref<const RealVect> & reactive_mismatch,
                                                 const SolverBusIdVect & id_me_to_solver) const
{
    std::vector<real_type> res(shares.size(), 0.);
    // The only thing that cannot be decided one element at a time is how the machines
    // of one bus share its reactive residual when there is more than one of them.
    //
    // Group by bus with one sort over the participants -- no per-bus storage, so
    // nothing here is proportional to the size of the GRID, only to the number of
    // machines that actually take a share. What is sorted is a packed
    // (bus id, position) key rather than the records themselves: eight bytes and an
    // integral comparison instead of twenty-four bytes and a predicate call.
    const std::size_t nb_shares = shares.size();
    std::vector<std::uint64_t> by_bus;
    by_bus.reserve(nb_shares);
    for(std::size_t k = 0; k < nb_shares; ++k){
        by_bus.push_back((static_cast<std::uint64_t>(shares[k].bus_id) << 32) |
                         static_cast<std::uint64_t>(k));
    }
    std::sort(by_bus.begin(), by_bus.end());

    for(std::size_t first = 0; first < nb_shares; ){
        const std::uint64_t bus_key = by_bus[first] >> 32;
        std::size_t last = first + 1;
        while((last < nb_shares) && ((by_bus[last] >> 32) == bus_key)) ++last;
        const int bus_id = static_cast<int>(bus_key);
        const SolverBusId bus_solver = id_me_to_solver[bus_id];
        const real_type q_to_absorb = reactive_mismatch[bus_solver.cast_int()];
        const std::size_t nb_here = last - first;

        // The share is proportional to an element's reactive RANGE, so a machine that
        // can move more reactive power takes more of the residual. Two degenerate
        // cases collapse to an equal split, and they are the same case really -- no
        // information to weigh the participants against each other: every range zero
        // (every machine at a fixed output), and any range not finite (+/- DBL_MAX
        // limits, which is what a converter writes for "unbounded"; their difference
        // overflows, and inf / inf used to publish NaN here). A bus with ONE machine
        // -- the overwhelmingly common case -- computes no total at all: it takes the
        // whole residual, which is what the ratio degenerated to anyway.
        real_type total_span = 0.;
        bool all_finite = true;
        if(nb_here > 1){
            for(std::size_t k = first; k < last; ++k){
                const real_type span = shares[by_bus[k] & 0xffffffffu].span;
                if(!std::isfinite(span)){ all_finite = false; break; }
                total_span += span;
            }
        }
        const real_type eps_q = 1e-8;
        const real_type nb_here_r = static_cast<real_type>(nb_here);
        std::vector<real_type> q_olf;
        if(reactive_dispatch_olf_){
            std::vector<const QShare *> units;
            for(std::size_t k = first; k < last; ++k) units.push_back(&shares[by_bus[k] & 0xffffffffu]);
            _dispatch_q_olf(units, q_to_absorb, sn_mva_, q_olf);
        }
        for(std::size_t k = first; k < last; ++k){
            const QShare & sh = shares[by_bus[k] & 0xffffffffu];
            real_type q;
            if(reactive_dispatch_olf_) q = q_olf[k - first];
            else if(nb_here == 1) q = q_to_absorb;
            else if(!all_finite) q = q_to_absorb / nb_here_r;
            else q = q_to_absorb * (sh.span + eps_q) / (total_span + nb_here_r * eps_q);
            res[by_bus[k] & 0xffffffffu] = q;
        }
        first = last;
    }
    return res;
}


void LSGrid::_split_q_residual_per_bus(const std::vector<QShare> & shares,
                                       const Eigen::Ref<const RealVect> & reactive_mismatch)
{
    const std::vector<real_type> q_values = _q_residual_values(shares, reactive_mismatch, ac_cache_.id_me_to_solver);
    for(std::size_t k = 0; k < shares.size(); ++k) _set_unit_q(shares[k].kind, shares[k].elem_id, q_values[k]);
}

void LSGrid::_set_unit_q(int kind, int elem_id, real_type q_mvar)
{
    switch(kind){
        case VoltageControlSolverData::GEN: generators_.set_voltage_control_q(elem_id, q_mvar); break;
        // (stored in the load convention there)
        case VoltageControlSolverData::STORAGE: storages_.set_voltage_control_q(elem_id, q_mvar); break;
        case VoltageControlSolverData::SVC: svcs_.set_voltage_control_q(elem_id, q_mvar); break;
        // elem_id is the hvdc LINE id for both station kinds
        case VoltageControlSolverData::HVDC_SIDE_1: hvdc_lines_.set_station_voltage_control_q(elem_id, 1, q_mvar); break;
        case VoltageControlSolverData::HVDC_SIDE_2: hvdc_lines_.set_station_voltage_control_q(elem_id, 2, q_mvar); break;
        default: _throw_unknown_controller_kind("LSGrid::_set_unit_q", kind);
    }
}

void LSGrid::_write_back_controller_q(const RealVect & ctrl_q,
                                      const IntVect & ctrl_kind,
                                      const IntVect & ctrl_elem)
{
    // VoltageControl (gen / storage unit / SVC / hvdc converter station) write-back: the reactive
    // output of the voltage-mode controllers is solved inside the NR system (not by
    // the per-bus redistribution, which skips them -- see the masks). Pull it from the
    // AC algorithm and store it (pu -> MVAr). Empty for DC / non-NR algorithms.
    //
    // With set_reactive_dispatch_olf, what the controllers of one bus produce together is
    // split between them as OpenLoadFlow splits a bus' (a controller bus is one controller
    // there): their total is the solve's, its split OpenLoadFlow's.
    RealVect q_mvar_out = ctrl_q * sn_mva_;
    if(reactive_dispatch_olf_ && ctrl_q.size() > 1){
        const GlobalBusIdVect & gen_buses = generators_.get_bus_id();
        std::map<int, std::vector<int> > by_bus;  // grid bus -> controllers (but the SVCs)
        std::vector<QShare> units(static_cast<std::size_t>(ctrl_q.size()));
        for(int i = 0; i < static_cast<int>(ctrl_q.size()); ++i){
            const int el = ctrl_elem(i);
            QShare & u = units[static_cast<std::size_t>(i)];
            u.elem_id = el;
            u.kind = ctrl_kind(i);
            if(ctrl_kind(i) == VoltageControlSolverData::GEN){
                u.bus_id = gen_buses(el).cast_int();
                gen_limits_at_outer_target(el, results_gen_target_p_, u.min_q, u.max_q);
                const real_type key = generators_.get_reactive_key(el);
                if(std::isfinite(key) && key > 0.) u.key = key;
                u.span = u.max_q - u.min_q;
                u.range_max = (gen_reactive_range_max_.size() > el && std::isfinite(gen_reactive_range_max_(el)))
                              ? gen_reactive_range_max_(el) : u.span;
            } else if(ctrl_kind(i) == VoltageControlSolverData::HVDC_SIDE_1 ||
                      ctrl_kind(i) == VoltageControlSolverData::HVDC_SIDE_2){
                u = _station_q_share(el, ctrl_kind(i) == VoltageControlSolverData::HVDC_SIDE_1 ? 1 : 2);
            } else if(ctrl_kind(i) == VoltageControlSolverData::STORAGE){
                u = _storage_q_share(el);
            } else {
                continue;  // an SVC is alone in its group
            }
            by_bus[u.bus_id].push_back(i);
        }
        std::vector<real_type> q_split;
        for(const auto & bus_ctrl : by_bus){
            if(bus_ctrl.second.size() < 2) continue;
            real_type total = 0.;
            std::vector<const QShare *> here;
            for(int i : bus_ctrl.second){ total += q_mvar_out(i); here.push_back(&units[static_cast<std::size_t>(i)]); }
            _dispatch_q_olf(here, total, sn_mva_, q_split);
            for(std::size_t a = 0; a < bus_ctrl.second.size(); ++a) q_mvar_out(bus_ctrl.second[a]) = q_split[a];
        }
    }
    for(int i = 0; i < static_cast<int>(ctrl_q.size()); ++i) _set_unit_q(ctrl_kind(i), ctrl_elem(i), q_mvar_out(i));
}

void LSGrid::reset_results(){
    for(GenericContainer * container : _all_containers()) container->reset_results();
    substations_.reset_busbar_section_results();
}

CplxVect LSGrid::dc_pf(const Eigen::Ref<const CplxVect> & Vinit,
                          int max_iter,  // only validated: not used for DC (single linear solve)
                          real_type tol  // only validated: not used for DC (single linear solve)
                          )
{
    //TODO SLACK: improve distributed slack for DC mode !
    // the idea is to "mess" with the Sbus beforehand to split the "losses"
    // ie fake the action of generators to adjust Sbus such that sum(Sbus) = 0
    // and the slack contribution factors are met.
    auto timer = CustTimer();
    check_grid_if_just_init();
    _refresh_regulated_buses_if_stale();

    const int nb_bus = static_cast<int>(substations_.nb_bus());
    if(Vinit.size() != nb_bus){
        //TODO DEBUG MODE: 
        std::ostringstream exc_;
        exc_ << "LSGrid::dc_pf: Size of the Vinit should be the same as the total number of buses. Currently:  ";
        exc_ << "Vinit: " << Vinit.size() << " and there are " << nb_bus << " buses.";
        exc_ << "(fyi: Components of Vinit corresponding to deactivated bus will be ignored anyway, so you can put whatever you want there).";
        throw std::runtime_error(exc_.str());
    }
    // DC ignores max_iter / tol, but nonsensical values still indicate a bug
    // at the call site: reject them the same way ac_pf does
    BaseAlgo::check_iter_tol("LSGrid::dc_pf", max_iter, tol);
    bool conv = false;
    CplxVect res = CplxVect();

    // reset_results();  // clear the results  No need to do it, results are neceassirly set or reset in post process

    // Same working-copy protocol as ac_pf: see the "exception safety, by
    // construction" note there.
    DualAlgoControl solve_control = algo_controler_;
    algo_controler_.ac_algo_controler().tell_all_changed();
    algo_controler_.dc_algo_controler().tell_all_changed();

    // pre process the data: builds the real DC admittance matrix dc_cache_.mat and real power vector dc_cache_.inj
    bool is_ac = false;
    CplxVect V = pre_process_dc_solver(Vinit,
                                       solve_control.dc_algo_controler());
    // start the solver (native real DC entry point)
    conv = _dc_algo.compute_pf_dc(
        dc_cache_.mat,
        V,
        dc_cache_.inj,
        dc_cache_.slack_bus_id_solver.as_eigen(),  // was _to_intvect()
        dc_cache_.slack_weights,
        dc_cache_.bus_pv.as_eigen(),  // was _to_intvect()
        dc_cache_.bus_pq.as_eigen());  // was _to_intvect()
    // store results (fase -> because I am in dc mode)
    process_results(conv, res, Vinit, is_ac, dc_cache_.id_me_to_solver,
                    solve_control.dc_algo_controler());
    // nothing threw: publish (see ac_pf)
    algo_controler_ = solve_control;
    timer_last_dc_pf_ = timer.duration();
    return res;
}

RealMat LSGrid::get_ptdf_solver(){
    if(dc_cache_.mat.size() == 0){
        throw std::runtime_error("LSGrid::get_ptdf: Cannot get the ptdf without having first computed a DC powerflow.");
    }
    // return the freshly-computed matrix directly (RVO/move) instead of binding it
    // to a local const-ref first: `const RealMat& x = ...; return x;` defeats RVO
    // and forces an extra full-matrix copy, since a reference can't be moved from.
    return _dc_algo.get_ptdf();
}


RealMat LSGrid::get_ptdf(){
    if(dc_cache_.mat.size() == 0){
        throw std::runtime_error("LSGrid::get_ptdf: Cannot get the ptdf without having first computed a DC powerflow.");
    }
    const RealMat & PTDF_solver = get_ptdf_solver();
    RealMat PTDF_grid =  RealMat::Zero(powerlines_.nb() + trafos_.nb(), total_bus());  // , std::numeric_limits<real_type>::quiet_NaN()
    int solver_col = 0;
    for(const GlobalBusId & my_col: id_dc_solver_to_me()){
        PTDF_grid.col(my_col.cast_int()) = PTDF_solver.col(solver_col);
        ++solver_col;
    }
    return PTDF_grid;
}

RealMat LSGrid::get_lodf(){
    if(dc_cache_.mat.size() == 0){
        throw std::runtime_error("LSGrid::get_lodf: Cannot get the ptdf without having first computed a DC powerflow.");
    }
    const size_t n_line = powerlines_.nb();
    const size_t nb_el = n_line + trafos_.nb();
    // retrieve the from_bus / to_bus from the grid
    GlobalBusIdVect from_bus = GlobalBusIdVect::concat(powerlines_.get_bus_id_side_1(), trafos_.get_bus_id_side_1());
    GlobalBusIdVect to_bus   = GlobalBusIdVect::concat(powerlines_.get_bus_id_side_2(), trafos_.get_bus_id_side_2());
    const auto & status1_line = powerlines_.get_status_side_1();
    const auto & status2_line = powerlines_.get_status_side_2();
    const auto & status1_trafo = trafos_.get_status_side_1();
    const auto & status2_trafo = trafos_.get_status_side_2();

    // convert it to solver bus id
    IntVect from_bus_solver(nb_el);  // TODO : SolverBusIdVect here
    IntVect to_bus_solver(nb_el);
    for(size_t el_id = 0; el_id < nb_el; ++el_id){
        const bool is_dc_connected = el_id < n_line
            ? (status1_line[el_id] && status2_line[el_id])
            : (status1_trafo[el_id - n_line] && status2_trafo[el_id - n_line]);
        if(!is_dc_connected){
            // half-open (see keep_half_open_lines) or fully disconnected: this
            // branch carries no DC flow at all (BranchContainer::fillBdc
            // drops it from Bbus entirely -- "disco on one side == disco on both
            // sides"), and its open/stale bus id must not index
            // dc_cache_.id_me_to_solver -- propagate the deactivated sentinel instead,
            // so BaseDCAlgo::get_lodf gives it the identity treatment (its
            // "outage" changes nothing, anywhere).
            from_bus_solver[el_id] = BaseConstants::_deactivated_bus_id;
            to_bus_solver[el_id] = BaseConstants::_deactivated_bus_id;
            continue;
        }
        // from side
        GlobalBusId f_grid_bus = from_bus[el_id];
        SolverBusId f_solver_bus = dc_cache_.id_me_to_solver[f_grid_bus.cast_int()];
        from_bus_solver[el_id] = f_solver_bus.cast_int();
        // to side
        GlobalBusId t_grid_bus = to_bus[el_id];
        SolverBusId t_solver_bus = dc_cache_.id_me_to_solver[t_grid_bus.cast_int()];
        to_bus_solver[el_id] = t_solver_bus.cast_int();
    }
    return _dc_algo.get_lodf(from_bus_solver, to_bus_solver);
}

Eigen::SparseMatrix<real_type> LSGrid::get_Bf_solver(){
    if(dc_cache_.mat.size() == 0){
        throw std::runtime_error("LSGrid::get_Bf_solver: Cannot get the Bf matrix without having first computed a DC powerflow.");
    }
    Eigen::SparseMatrix<real_type> Bf;
    fillBf_for_PTDF(Bf);
    return Bf;
}

Eigen::SparseMatrix<real_type> LSGrid::get_Bf(){
    if(dc_cache_.mat.size() == 0){
        throw std::runtime_error("LSGrid::get_Bf: Cannot get the Bf matrix without having first computed a DC powerflow.");
    }
    Eigen::SparseMatrix<real_type> Bf_solver = get_Bf_solver();
    return _relabel_matrix(Bf_solver, dc_cache_.id_solver_to_me, false);
}

namespace {
// the id of a unit a slack setter is given: a valid one, or a clear error
void check_slack_unit_id(int el_id, int nb_el, const char * fun_name, const char * family){
    if(el_id >= 0 && el_id < nb_el) return;
    std::ostringstream exc_;
    exc_ << "LSGrid::" << fun_name << ": there are " << nb_el << " " << family << " on the grid, "
         << el_id << " is not the id of one of them.";
    throw std::out_of_range(exc_.str());
}
}  // namespace

void LSGrid::set_gen_can_join_slack(int gen_id, bool value){
    check_slack_unit_id(gen_id, generators_.nb(), "set_gen_can_join_slack", "generators");
    generators_.set_can_join_slack(gen_id, value, algo_controler_);
}
void LSGrid::set_gen_slack_weight(int gen_id, real_type weight){
    check_slack_unit_id(gen_id, generators_.nb(), "set_gen_slack_weight", "generators");
    generators_.set_slack_weight(gen_id, weight, algo_controler_);
}
void LSGrid::set_gen_slack_status(int gen_id, SlackStatus status){
    check_slack_unit_id(gen_id, generators_.nb(), "set_gen_slack_status", "generators");
    generators_.set_slack_status(gen_id, status, algo_controler_);
}
void LSGrid::set_storage_can_join_slack(int storage_id, bool value){
    check_slack_unit_id(storage_id, storages_.nb(), "set_storage_can_join_slack", "storage units");
    storages_.set_can_join_slack(storage_id, value, algo_controler_);
}
void LSGrid::set_storage_slack_weight(int storage_id, real_type weight){
    check_slack_unit_id(storage_id, storages_.nb(), "set_storage_slack_weight", "storage units");
    storages_.set_slack_weight(storage_id, weight, algo_controler_);
}
void LSGrid::set_storage_slack_status(int storage_id, SlackStatus status){
    check_slack_unit_id(storage_id, storages_.nb(), "set_storage_slack_status", "storage units");
    storages_.set_slack_status(storage_id, status, algo_controler_);
}
void LSGrid::set_load_can_join_slack(int load_id, bool value){
    check_slack_unit_id(load_id, loads_.nb(), "set_load_can_join_slack", "loads");
    loads_.set_can_join_slack(load_id, value, algo_controler_);
}
void LSGrid::set_load_slack_weight(int load_id, real_type weight){
    check_slack_unit_id(load_id, loads_.nb(), "set_load_slack_weight", "loads");
    loads_.set_slack_weight(load_id, weight, algo_controler_);
}
void LSGrid::set_load_slack_status(int load_id, SlackStatus status){
    check_slack_unit_id(load_id, loads_.nb(), "set_load_slack_status", "loads");
    loads_.set_slack_status(load_id, status, algo_controler_);
}
void LSGrid::set_sgen_can_join_slack(int sgen_id, bool value){
    check_slack_unit_id(sgen_id, sgens_.nb(), "set_sgen_can_join_slack", "static generators");
    sgens_.set_can_join_slack(sgen_id, value, algo_controler_);
}
void LSGrid::set_sgen_slack_weight(int sgen_id, real_type weight){
    check_slack_unit_id(sgen_id, sgens_.nb(), "set_sgen_slack_weight", "static generators");
    sgens_.set_slack_weight(sgen_id, weight, algo_controler_);
}
void LSGrid::set_sgen_slack_status(int sgen_id, SlackStatus status){
    check_slack_unit_id(sgen_id, sgens_.nb(), "set_sgen_slack_status", "static generators");
    sgens_.set_slack_status(sgen_id, status, algo_controler_);
}

GlobalBusIdVect LSGrid::_slack_bus_id_me() const{
    // the angle reference first (slack_ids(0) for every algorithm), then the slots of the
    // active power balancing: the buses of the connected units that can join, each once, the
    // generators' first in their order, then the storage units', the loads', the static
    // generators' (a grid where only generators can join keeps its order)
    if(angle_ref_bus_ < 0){
        throw std::runtime_error("LSGrid: no angle reference (angle_ref_bus) was chosen for this grid.");
    }
    std::vector<int> buses;
    buses.push_back(angle_ref_bus_);
    generators_.append_slot_bus_id(buses);
    storages_.append_slot_bus_id(buses);
    loads_.append_slot_bus_id(buses);
    sgens_.append_slot_bus_id(buses);
    return GlobalBusIdVect(buses);
}

void LSGrid::_resolve_angle_ref_bus(){
    _ensure_bus_counts();
    const int nb_bus = static_cast<int>(substations_.nb_bus());
    if(angle_ref_bus_ >= 0 && angle_ref_bus_ < nb_bus &&
       substations_.is_bus_connected(GridModelBusId(angle_ref_bus_))) return;
    // none chosen yet, or its bus left the grid: the rule's choice, the user's forgotten
    const int bus = _angle_ref_rule(nullptr);
    if(bus < 0){
        throw std::runtime_error("LSGrid: no bus is connected, there is no angle reference to choose.");
    }
    _displace_angle_ref(bus);
}

void LSGrid::_displace_angle_ref(int bus)
{
    // only the switches bring a bus back: without them the previous choice is forgotten. An
    // element comes back by itself (_refresh_angle_ref_element)
    if(angle_ref_kind_ == TerminalKind::NONE && substations_.has_detailed_topology() && displaced_angle_ref_bus_ < 0 && angle_ref_bus_ >= 0){
        displaced_angle_ref_bus_ = angle_ref_bus_;
        displaced_angle_ref_by_user_ = angle_ref_by_user_;
    }
    angle_ref_bus_ = bus;
    angle_ref_by_user_ = false;
}

void LSGrid::_restore_angle_ref()
{
    if(displaced_angle_ref_bus_ < 0 || !substations_.is_bus_connected(GridModelBusId(displaced_angle_ref_bus_))) return;
    if(angle_ref_bus_ != displaced_angle_ref_bus_) algo_controler_.tell_slack_participate_changed();
    angle_ref_bus_ = displaced_angle_ref_bus_;
    angle_ref_by_user_ = displaced_angle_ref_by_user_;
    _forget_displaced_angle_ref();
}

int LSGrid::_bus_components(std::vector<int> & comp, int first) const{
    const int nb_busbars = static_cast<int>(substations_.nb_bus());
    std::vector<Eigen::Triplet<real_type> > tripletList;
    tripletList.reserve(2 * powerlines_.nb() + 2 * trafos_.nb());
    for(const GenericContainer * container : _all_containers()) container->get_graph(tripletList);
    std::vector<bool> connected(static_cast<std::size_t>(nb_busbars));
    for(int bus = 0; bus < nb_busbars; ++bus){
        connected[static_cast<std::size_t>(bus)] = substations_.is_bus_connected(GridModelBusId(bus));
    }
    return _components(tripletList, connected, comp, first);
}

int LSGrid::_components(const std::vector<Eigen::Triplet<real_type> > & tripletList, const std::vector<bool> & connected,
                        std::vector<int> & comp, int first){
    const int nb_busbars = static_cast<int>(connected.size());
    Eigen::SparseMatrix<real_type> graph = Eigen::SparseMatrix<real_type>(nb_busbars, nb_busbars);
    graph.setFromTriplets(tripletList.begin(), tripletList.end());
    graph.makeCompressed();

    comp.assign(nb_busbars, -1);
    int nb_comp = 0;
    std::vector<int> nb_bus_per_comp;
    std::queue<int> neighborhood;
    const auto visit_from = [&](int start){
        if(comp[static_cast<std::size_t>(start)] != -1) return;
        int size = 0;
        comp[static_cast<std::size_t>(start)] = nb_comp;
        neighborhood.push(start);
        while(!neighborhood.empty()){
            const int bus = neighborhood.front();
            neighborhood.pop();
            // as large as its connected buses: an empty bus counts for none (OpenLoadFlow's
            // network has no such bus), so that it never wins a tie on a grid without a branch
            if(connected[static_cast<std::size_t>(bus)]) ++size;
            for(Eigen::SparseMatrix<real_type>::InnerIterator it(graph, bus); it; ++it){
                const int other = static_cast<int>(it.row());
                if(comp[static_cast<std::size_t>(other)] != -1) continue;
                comp[static_cast<std::size_t>(other)] = nb_comp;
                neighborhood.push(other);
            }
        }
        nb_bus_per_comp.push_back(size);
        ++nb_comp;
    };
    if(first >= 0 && first < nb_busbars) visit_from(first);
    for(int bus = 0; bus < nb_busbars; ++bus) visit_from(bus);
    if(nb_bus_per_comp.empty()) return -1;
    return static_cast<int>(std::distance(nb_bus_per_comp.begin(),
                                          std::max_element(nb_bus_per_comp.begin(), nb_bus_per_comp.end())));
}

int LSGrid::_angle_ref_rule(const std::vector<bool> * bus_in_main) const{
    _ensure_bus_counts();
    const int nb_busbars = static_cast<int>(substations_.nb_bus());
    std::vector<bool> in_main_own;
    if(bus_in_main == nullptr){
        // the largest component of the connected buses (a bus nothing holds is a component of
        // its own, which counts for none)
        std::vector<int> comp;
        const int main_comp = _bus_components(comp, -1);
        in_main_own.assign(static_cast<std::size_t>(nb_busbars), false);
        for(int bus = 0; bus < nb_busbars; ++bus){
            in_main_own[static_cast<std::size_t>(bus)] = comp[static_cast<std::size_t>(bus)] == main_comp;
        }
        bus_in_main = &in_main_own;
    }
    // OpenLoadFlow's MostMeshedSlackBusSelector among the highest nominal voltages: the most
    // branch ends; then the generators' total max_p (a NaN limit counts for 0); then the id
    std::vector<int> nb_line_end_per_bus(static_cast<std::size_t>(nb_busbars), 0);
    for(const GenericContainer * container : _all_containers()) container->nb_line_end(nb_line_end_per_bus);
    std::vector<real_type> max_p_per_bus(static_cast<std::size_t>(nb_busbars), 0.);
    for(int gen_id = 0; gen_id < generators_.nb(); ++gen_id){
        if(!generators_.get_status(gen_id)) continue;
        const int bus = generators_.get_bus(gen_id).cast_int();
        if(bus < 0 || bus >= nb_busbars) continue;
        const real_type max_p = generators_.get_max_p(gen_id);
        if(std::isfinite(max_p)) max_p_per_bus[static_cast<std::size_t>(bus)] += max_p;
    }
    const Eigen::Ref<const RealVect> vn_kv = get_bus_vn_kv();
    int res = -1;
    for(int bus = 0; bus < nb_busbars; ++bus){
        const std::size_t b = static_cast<std::size_t>(bus);
        if(!(*bus_in_main)[b] || !substations_.is_bus_connected(GridModelBusId(bus))) continue;
        if(res < 0){
            res = bus;
            continue;
        }
        const std::size_t r = static_cast<std::size_t>(res);
        if(vn_kv(bus) != vn_kv(res)){
            if(vn_kv(bus) > vn_kv(res)) res = bus;
            continue;
        }
        if(nb_line_end_per_bus[b] != nb_line_end_per_bus[r]){
            if(nb_line_end_per_bus[b] > nb_line_end_per_bus[r]) res = bus;
            continue;
        }
        if(max_p_per_bus[b] > max_p_per_bus[r]) res = bus;  // a tie keeps the lower id
    }
    return res;
}

void LSGrid::_check_angle_ref_bus(const char * where, int bus_id) const{
    if(bus_id >= 0 && bus_id < static_cast<int>(substations_.nb_bus())) return;
    std::ostringstream exc_;
    exc_ << where << ": " << bus_id << " is not a bus of this grid "
         << "(expected an id in [0, " << substations_.nb_bus() << ")).";
    throw std::runtime_error(exc_.str());
}

void LSGrid::_choose_angle_ref_bus(int bus_id, bool by_user){
    _forget_displaced_angle_ref();
    angle_ref_kind_ = TerminalKind::NONE;
    angle_ref_el_id_ = -1;
    _move_angle_ref(bus_id, by_user);
}

void LSGrid::_move_angle_ref(int bus_id, bool by_user){
    angle_ref_by_user_ = by_user;
    if(bus_id == angle_ref_bus_) return;
    angle_ref_bus_ = bus_id;
    // which theta column goes: a pattern of both families
    algo_controler_.tell_slack_participate_changed();
}

void LSGrid::set_angle_ref_bus(int bus_id){
    _check_angle_ref_bus("LSGrid::set_angle_ref_bus", bus_id);
    const int sub_id = substations_.sub_id_of_bus(bus_id);
    if(substations_.has_detailed_topology() && substations_.topology(sub_id).follows_switches()){
        std::ostringstream exc_;
        exc_ << "LSGrid::set_angle_ref_bus: bus " << bus_id << " is in substation " << sub_id << ", which follows its "
             << "switches: they may give this id to another bus. Choose what the reference is on instead, an "
             << "element or a busbar section: set_angle_ref_element(type, el_id).";
        throw std::runtime_error(exc_.str());
    }
    _choose_angle_ref_bus(bus_id, true);
}

void LSGrid::set_angle_ref_element(TerminalKind type, int el_id){
    const std::string where = "LSGrid::set_angle_ref_element";
    if(type == TerminalKind::ITSELF || type == TerminalKind::NONE){
        throw std::runtime_error(where + ": give an element or a busbar section, not " + terminal_kind_name(type) +
                                 ". choose_angle_ref_bus goes back to the grid's own choice.");
    }
    _check_regulated_element(where, type, el_id, false, false);
    _forget_displaced_angle_ref();
    angle_ref_kind_ = type;
    angle_ref_el_id_ = el_id;
    _mark_regulated(type, el_id);
    _refresh_angle_ref_element();
}

void LSGrid::_refresh_angle_ref_element(){
    if(angle_ref_kind_ == TerminalKind::NONE) return;
    int bus = _regulated_bus_of(angle_ref_kind_, angle_ref_el_id_);
    const bool by_user = bus >= 0;
    if(!by_user){
        _ensure_bus_counts();
        // the rule's choice stands in, kept while its bus is connected
        if(!angle_ref_by_user_ && angle_ref_bus_ >= 0 && substations_.is_bus_connected(GridModelBusId(angle_ref_bus_))) return;
        bus = _angle_ref_rule(nullptr);  // (-1 on an empty grid: the next solve says so)
    }
    _move_angle_ref(bus, by_user);
}

int LSGrid::choose_angle_ref_bus(){
    const int bus = _angle_ref_rule(nullptr);
    if(bus < 0){
        throw std::runtime_error("LSGrid::choose_angle_ref_bus: no bus is connected, there is no angle reference to choose.");
    }
    _choose_angle_ref_bus(bus, false);
    return bus;
}

int LSGrid::angle_ref_rule_among(const std::vector<bool> & candidates) const{
    if(candidates.size() != static_cast<std::size_t>(substations_.nb_bus())){
        std::ostringstream exc_;
        exc_ << "LSGrid::angle_ref_rule_among: expected one entry per bus (" << substations_.nb_bus()
             << "), got " << candidates.size() << ".";
        throw std::runtime_error(exc_.str());
    }
    return _angle_ref_rule(&candidates);
}

void LSGrid::adopt_angle_ref_bus(int bus_id){
    _check_angle_ref_bus("LSGrid::adopt_angle_ref_bus", bus_id);
    _choose_angle_ref_bus(bus_id, false);
}

RealVect LSGrid::_raw_slack_weights_solver(size_t nb_bus_solver,
                                           const SolverBusIdVect & id_me_to_solver,
                                           const std::vector<bool> * gen_off,
                                           const std::vector<bool> * storage_off,
                                           const SlackWeightOverride * gen_weights,
                                           const SlackWeightOverride * storage_weights,
                                           const std::vector<bool> * load_off,
                                           const std::vector<bool> * sgen_off) const{
    RealVect res = RealVect::Zero(static_cast<Eigen::Index>(nb_bus_solver));
    generators_.accumulate_slack_weights_solver(res, id_me_to_solver, gen_off, gen_weights);
    storages_.accumulate_slack_weights_solver(res, id_me_to_solver, storage_off, storage_weights);
    loads_.accumulate_slack_weights_solver(res, id_me_to_solver, load_off);
    sgens_.accumulate_slack_weights_solver(res, id_me_to_solver, sgen_off);
    return res;
}

RealVect LSGrid::_normalised_slack_weights(const RealVect & raw, int ref_solver){
    const real_type total = raw.sum();
    if(total > BaseConstants::_tol_equal_float) return raw / total;
    // no unit shares: the reference absorbs it all, reported as the active_power_mismatch
    RealVect res = RealVect::Zero(raw.size());
    if(ref_solver >= 0 && ref_solver < res.size()) res(ref_solver) = 1.;
    return res;
}

RealVect LSGrid::get_slack_weights_solver_without(size_t nb_bus_solver,
                                                  const SolverBusIdVect & id_me_to_solver,
                                                  const std::vector<bool> & gen_off,
                                                  const std::vector<bool> & storage_off,
                                                  const SlackWeightOverride * gen_weights,
                                                  const SlackWeightOverride * storage_weights,
                                                  const std::vector<bool> & load_off,
                                                  const std::vector<bool> & sgen_off,
                                                  const std::vector<std::pair<int, real_type> > * placed) const{
    if(gen_off.size() != static_cast<std::size_t>(generators_.nb())){
        std::ostringstream exc_;
        exc_ << "LSGrid::get_slack_weights_solver_without: 'gen_off' has " << gen_off.size()
             << " elements but this grid has " << generators_.nb() << " generators.";
        throw std::runtime_error(exc_.str());
    }
    if(!storage_off.empty() && storage_off.size() != static_cast<std::size_t>(storages_.nb())){
        std::ostringstream exc_;
        exc_ << "LSGrid::get_slack_weights_solver_without: 'storage_off' has " << storage_off.size()
             << " elements but this grid has " << storages_.nb() << " storage units.";
        throw std::runtime_error(exc_.str());
    }
    if(!load_off.empty() && load_off.size() != static_cast<std::size_t>(loads_.nb())){
        std::ostringstream exc_;
        exc_ << "LSGrid::get_slack_weights_solver_without: 'load_off' has " << load_off.size()
             << " elements but this grid has " << loads_.nb() << " loads.";
        throw std::runtime_error(exc_.str());
    }
    if(!sgen_off.empty() && sgen_off.size() != static_cast<std::size_t>(sgens_.nb())){
        std::ostringstream exc_;
        exc_ << "LSGrid::get_slack_weights_solver_without: 'sgen_off' has " << sgen_off.size()
             << " elements but this grid has " << sgens_.nb() << " static generators.";
        throw std::runtime_error(exc_.str());
    }
    RealVect res = _raw_slack_weights_solver(nb_bus_solver, id_me_to_solver, &gen_off,
                                             storage_off.empty() ? nullptr : &storage_off,
                                             gen_weights, storage_weights,
                                             load_off.empty() ? nullptr : &load_off,
                                             sgen_off.empty() ? nullptr : &sgen_off);
    if(placed != nullptr){
        for(const auto & bus_w : *placed){
            if(bus_w.first < 0 || bus_w.first >= res.size()){
                std::ostringstream exc_;
                exc_ << "LSGrid::get_slack_weights_solver_without: a unit placed on solver bus " << bus_w.first
                     << ", out of the " << res.size() << " buses of the layout.";
                throw std::runtime_error(exc_.str());
            }
            res(bus_w.first) += bus_w.second;
        }
    }
    const real_type sum_res = res.sum();
    // no participant left: leave the vector at zero rather than dividing by it, and let
    // the caller decide (see BaseBatchSweep::_row_slack_weights)
    if(std::abs(sum_res) > BaseConstants::_tol_equal_float) res /= sum_res;
    return res;
}

/** GRID2OP SPECIFIC REPRESENTATION **/
void LSGrid::update_gens_p(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                              const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values)
{
    update_continuous_values(has_changed, new_values, &LSGrid::change_p_gen);
}

void LSGrid::update_sgens_p(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                              const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values)
{
    update_continuous_values(has_changed, new_values, &LSGrid::change_p_sgen);
}

void LSGrid::update_gens_v(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                              const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values)
{
    update_continuous_values(has_changed, new_values, &LSGrid::change_v_gen);
}

void LSGrid::update_loads_p(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                              const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values)
{
    update_continuous_values(has_changed, new_values, &LSGrid::change_p_load);
}

void LSGrid::update_loads_q(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                              const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values)
{
    update_continuous_values(has_changed, new_values, &LSGrid::change_q_load);
}

void LSGrid::update_storages_p(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                              const Eigen::Ref<const Eigen::Array<float, Eigen::Dynamic, Eigen::RowMajor> > & new_values)
{
    update_continuous_values(has_changed, new_values, &LSGrid::change_p_storage);
}

void LSGrid::update_topo(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                            const Eigen::Ref<const Eigen::Array<int,  Eigen::Dynamic, Eigen::RowMajor> > & new_values)
{
    // Both arrays come straight from python and are indexed BY POSITION IN THE
    // TOPOLOGY VECTOR: each container does `has_changed(pos_topo_vect_(el_id))` /
    // `new_values(pos_topo_vect_(el_id))` with an unchecked Eigen operator(). The
    // positions themselves are validated (check_grid() proves they form a
    // permutation of [0, dim_topo)), but nothing checked that the caller's arrays
    // are dim_topo long -- a shorter one reads past its end. dim_topo is exactly
    // the number of topology-participating element sides, so compute it and demand
    // both arrays match it.
    const Eigen::Index dim_topo =
        static_cast<Eigen::Index>(loads_.nb()) +
        static_cast<Eigen::Index>(generators_.nb()) +
        static_cast<Eigen::Index>(storages_.nb()) +
        2 * static_cast<Eigen::Index>(powerlines_.nb()) +
        2 * static_cast<Eigen::Index>(trafos_.nb());
    if((has_changed.rows() != dim_topo) || (new_values.rows() != dim_topo)){
        std::ostringstream exc_;
        exc_ << "LSGrid::update_topo: 'has_changed' (size " << has_changed.rows()
             << ") and 'new_values' (size " << new_values.rows() << ") must both have the size of "
             << "the topology vector (" << dim_topo << " = nb loads + nb gens + nb storages + "
             << "2 * nb lines + 2 * nb trafos). They are indexed by position in the topology "
             << "vector, so a shorter array would be read out of bounds.";
        throw std::runtime_error(exc_.str());
    }
    // Deliberately NOT a loop over _all_containers(): only the containers with a
    // position in the grid2op topology vector take part (in_topo_vect(); shunts,
    // static gens, svcs and hvdc lines are not in "topo" in grid2op), and the ORDER
    // is observable. Each container brackets its own mutations with the per-bus
    // element counts, and a bus crossing 0 is what raises tell_dimension_changed:
    // an action that moves element A off a bus and element B onto it raises it if
    // A is walked first (1 -> 0 -> 1) and not if B is (1 -> 2 -> 1). Both are
    // correct; keep the order stable so the flags a given action raises are too.
    // A new topology-participating container goes at the end of this list.
    // the held units this action reconnects may be released (see _release_slack_if_reconnected)
    const std::vector<bool> gen_status_before = generators_.get_status();
    const std::vector<bool> storage_status_before = storages_.get_status();
    const std::vector<bool> load_status_before = loads_.get_status();
    const bool has_switches = substations_.has_detailed_topology();
    std::array<std::vector<bool>, 7> on_before;  // see _topo_vect_actions
    if(has_switches){
        on_before = {load_status_before, gen_status_before, storage_status_before,
                     powerlines_.get_status_side_1(), powerlines_.get_status_side_2(),
                     trafos_.get_status_side_1(), trafos_.get_status_side_2()};
    }
    try{
        loads_.update_topo(has_changed, new_values, algo_controler_, substations_);
        generators_.update_topo(has_changed, new_values, algo_controler_, substations_);
        storages_.update_topo(has_changed, new_values, algo_controler_, substations_);
        // NB we suppose that if a powerline (or a trafo) is disconnected, then both its ends are
        // and same for trafo, obviously
        powerlines_.update_topo(has_changed, new_values, algo_controler_, substations_);
        trafos_.update_topo(has_changed, new_values, algo_controler_, substations_);
    }catch(...){
        // some of the elements are modified, their substations have to say so
        if(has_switches) _reconcile_bus_actions(_topo_vect_actions(has_changed, new_values, on_before), false);
        throw;
    }
    _release_slack_if_reconnected(gen_status_before, storage_status_before, load_status_before);
    if(has_switches) _record_bus_actions(_topo_vect_actions(has_changed, new_values, on_before));
    _elements_moved();
}

void LSGrid::_release_slack_if_reconnected(const std::vector<bool> & gen_status_before,
                                           const std::vector<bool> & storage_status_before,
                                           const std::vector<bool> & load_status_before){
    const std::vector<bool> & gen_status = generators_.get_status();
    for(int gen_id = 0; gen_id < generators_.nb(); ++gen_id){
        if(gen_status[gen_id] && !gen_status_before[gen_id]) generators_.release_slack_if_inside(gen_id, algo_controler_);
    }
    const std::vector<bool> & storage_status = storages_.get_status();
    for(int storage_id = 0; storage_id < storages_.nb(); ++storage_id){
        if(storage_status[storage_id] && !storage_status_before[storage_id]) storages_.release_slack_if_inside(storage_id, algo_controler_);
    }
    const std::vector<bool> & load_status = loads_.get_status();
    for(int load_id = 0; load_id < loads_.nb(); ++load_id){
        if(load_status[load_id] && !load_status_before[load_id]) loads_.release_slack_if_inside(load_id, algo_controler_);
    }
}

// ---- detailed topology ------------------------------------------------------

void LSGrid::init_detailed_topology(const Eigen::Ref<const IntVect> & nb_nodes_per_sub,
                                    const Eigen::Ref<const IntVect> & bbs_sub,
                                    const Eigen::Ref<const IntVect> & bbs_node,
                                    const Eigen::Ref<const IntVect> & sw_sub,
                                    const Eigen::Ref<const IntVect> & sw_node1,
                                    const Eigen::Ref<const IntVect> & sw_node2,
                                    const std::vector<int> & sw_kind,
                                    const std::vector<bool> & sw_open,
                                    const std::vector<bool> & sw_retained,
                                    const std::vector<bool> & sw_fictitious)
{
    const int n_sub = substations_.nb_sub();
    if(n_sub <= 0){
        throw std::runtime_error("LSGrid::init_detailed_topology: the substations must be declared "
                                 "first (see init_bus).");
    }
    if(nb_nodes_per_sub.size() != n_sub){
        std::ostringstream exc_;
        exc_ << "LSGrid::init_detailed_topology: 'nb_nodes_per_sub' has " << nb_nodes_per_sub.size()
             << " entries for " << n_sub << " substations.";
        throw std::runtime_error(exc_.str());
    }
    const Eigen::Index nb_bbs = bbs_sub.size();
    if(bbs_node.size() != nb_bbs){
        std::ostringstream exc_;
        exc_ << "LSGrid::init_detailed_topology: 'bbs_sub' has " << nb_bbs << " entries but "
             << "'bbs_node' has " << bbs_node.size() << " (one per busbar section each).";
        throw std::runtime_error(exc_.str());
    }
    const Eigen::Index nb_sw = sw_sub.size();
    const auto check_sw_len = [&](Eigen::Index actual, const char * name){
        if(actual != nb_sw){
            std::ostringstream exc_;
            exc_ << "LSGrid::init_detailed_topology: 'sw_sub' has " << nb_sw << " entries but '"
                 << name << "' has " << actual << " (one per switch each).";
            throw std::runtime_error(exc_.str());
        }
    };
    check_sw_len(sw_node1.size(), "sw_node1");
    check_sw_len(sw_node2.size(), "sw_node2");
    check_sw_len(static_cast<Eigen::Index>(sw_kind.size()), "sw_kind");
    check_sw_len(static_cast<Eigen::Index>(sw_open.size()), "sw_open");
    check_sw_len(static_cast<Eigen::Index>(sw_retained.size()), "sw_retained");
    if(!sw_fictitious.empty()) check_sw_len(static_cast<Eigen::Index>(sw_fictitious.size()), "sw_fictitious");

    // the substation of every busbar section / switch must exist, and the arrays
    // must be sorted by substation: the position in the array IS the grid-wide id
    // (see SubstationContainer::_rebuild_topology_offsets), so an unsorted input
    // would silently renumber everything
    const auto check_sorted_subs = [&](const Eigen::Ref<const IntVect> & subs, const char * what){
        for(Eigen::Index i = 0; i < subs.size(); ++i){
            if((subs(i) < 0) || (subs(i) >= n_sub)){
                std::ostringstream exc_;
                exc_ << "LSGrid::init_detailed_topology: " << what << " " << i << " belongs to substation "
                     << subs(i) << ", out of range [0, " << n_sub << ").";
                throw std::out_of_range(exc_.str());
            }
            if((i > 0) && (subs(i) < subs(i - 1))){
                std::ostringstream exc_;
                exc_ << "LSGrid::init_detailed_topology: the " << what << "s must be given sorted by "
                     << "substation (their position is their grid-wide id), but " << what << " " << i
                     << " belongs to substation " << subs(i) << " after substation " << subs(i - 1) << ".";
                throw std::runtime_error(exc_.str());
            }
        }
    };
    check_sorted_subs(bbs_sub, "busbar section");
    check_sorted_subs(sw_sub, "switch");

    // slice per substation (each slice is contiguous, the arrays being sorted)
    std::vector<SubstationTopology> topologies(static_cast<std::size_t>(n_sub));
    Eigen::Index bbs_begin = 0;
    Eigen::Index sw_begin = 0;
    for(int sub_id = 0; sub_id < n_sub; ++sub_id){
        Eigen::Index bbs_end = bbs_begin;
        while((bbs_end < nb_bbs) && (bbs_sub(bbs_end) == sub_id)) ++bbs_end;
        Eigen::Index sw_end = sw_begin;
        while((sw_end < nb_sw) && (sw_sub(sw_end) == sub_id)) ++sw_end;

        const IntVect my_bbs_node = bbs_node.segment(bbs_begin, bbs_end - bbs_begin);
        const IntVect my_sw_node1 = sw_node1.segment(sw_begin, sw_end - sw_begin);
        const IntVect my_sw_node2 = sw_node2.segment(sw_begin, sw_end - sw_begin);
        std::vector<SwitchKind> my_sw_kind;
        my_sw_kind.reserve(static_cast<std::size_t>(sw_end - sw_begin));
        // an unknown integer becomes an unknown kind, which SubstationTopology::init refuses
        for(Eigen::Index i = sw_begin; i < sw_end; ++i) my_sw_kind.push_back(static_cast<SwitchKind>(sw_kind[static_cast<std::size_t>(i)]));
        const std::vector<bool> my_sw_open(sw_open.begin() + sw_begin, sw_open.begin() + sw_end);
        const std::vector<bool> my_sw_retained(sw_retained.begin() + sw_begin, sw_retained.begin() + sw_end);
        std::vector<bool> my_sw_fictitious;  // empty: none
        if(!sw_fictitious.empty()) my_sw_fictitious.assign(sw_fictitious.begin() + sw_begin, sw_fictitious.begin() + sw_end);
        try{
            topologies[static_cast<std::size_t>(sub_id)].init(nb_nodes_per_sub(sub_id), my_bbs_node,
                                                              my_sw_node1, my_sw_node2, my_sw_kind,
                                                              my_sw_open, my_sw_retained, my_sw_fictitious);
        } catch(const std::exception & exc) {
            std::ostringstream exc_;
            exc_ << "LSGrid::init_detailed_topology: substation " << sub_id << ": " << exc.what();
            throw std::runtime_error(exc_.str());
        }
        bbs_begin = bbs_end;
        sw_begin = sw_end;
    }
    substations_.init_detailed_topology(std::move(topologies));
    held_off_.clear();  // every described substation follows its switches again
    _rebuild_terminal_lists();
}

void LSGrid::_rebuild_terminal_lists()
{
    if(!substations_.has_detailed_topology()) return;
    const int n_sub = substations_.nb_sub();
    for(int sub_id = 0; sub_id < n_sub; ++sub_id) substations_.topology(sub_id).clear_terminals();

    // one terminal per element end that carries a node id. A container with no
    // node ids at all is simply not described (fine: the loader may not have
    // reached it yet); a node id without a substation id is an error, the node
    // being local to the substation.
    const auto add_all = [&](const IntVect & subid, const IntVect & node_id, TerminalKind kind, int nb_el, const char * what){
        if(node_id.size() == 0) return;
        if(node_id.size() != nb_el){
            std::ostringstream exc_;
            exc_ << "LSGrid::_rebuild_terminal_lists: the " << what << " container has " << nb_el
                 << " elements but " << node_id.size() << " node ids.";
            throw std::runtime_error(exc_.str());
        }
        if(subid.size() != nb_el){
            std::ostringstream exc_;
            exc_ << "LSGrid::_rebuild_terminal_lists: the " << what << " container has node ids but "
                 << subid.size() << " substation ids for " << nb_el << " elements (a node id is local "
                 << "to a substation: set the substation ids first).";
            throw std::runtime_error(exc_.str());
        }
        for(int el_id = 0; el_id < nb_el; ++el_id){
            const int node = node_id(el_id);
            if(node == GenericContainer::_deactivated_bus_id) continue;
            const int sub = subid(el_id);
            if((sub < 0) || (sub >= n_sub)){
                std::ostringstream exc_;
                exc_ << "LSGrid::_rebuild_terminal_lists: " << what << " " << el_id << " has substation id "
                     << sub << ", out of range [0, " << n_sub << ").";
                throw std::out_of_range(exc_.str());
            }
            substations_.topology(sub).add_terminal(kind, el_id, node);
        }
    };
    add_all(loads_.get_subid(), loads_.get_node_id(), TerminalKind::LOAD, loads_.nb(), "load");
    add_all(generators_.get_subid(), generators_.get_node_id(), TerminalKind::GEN, generators_.nb(), "generator");
    add_all(sgens_.get_subid(), sgens_.get_node_id(), TerminalKind::SGEN, sgens_.nb(), "static generator");
    add_all(storages_.get_subid(), storages_.get_node_id(), TerminalKind::STORAGE, storages_.nb(), "storage unit");
    add_all(shunts_.get_subid(), shunts_.get_node_id(), TerminalKind::SHUNT, shunts_.nb(), "shunt");
    add_all(svcs_.get_subid(), svcs_.get_node_id(), TerminalKind::SVC, svcs_.nb(), "svc");
    add_all(powerlines_.get_subid_side_1(), powerlines_.get_node_id_side_1(), TerminalKind::LINE_SIDE_1, powerlines_.nb(), "line (side 1)");
    add_all(powerlines_.get_subid_side_2(), powerlines_.get_node_id_side_2(), TerminalKind::LINE_SIDE_2, powerlines_.nb(), "line (side 2)");
    add_all(trafos_.get_subid_side_1(), trafos_.get_node_id_side_1(), TerminalKind::TRAFO_SIDE_1, trafos_.nb(), "trafo (side 1)");
    add_all(trafos_.get_subid_side_2(), trafos_.get_node_id_side_2(), TerminalKind::TRAFO_SIDE_2, trafos_.nb(), "trafo (side 2)");
    add_all(hvdc_lines_.get_subid_side_1(), hvdc_lines_.get_node_id_side_1(), TerminalKind::HVDC_SIDE_1, hvdc_lines_.nb(), "hvdc line (station 1)");
    add_all(hvdc_lines_.get_subid_side_2(), hvdc_lines_.get_node_id_side_2(), TerminalKind::HVDC_SIDE_2, hvdc_lines_.nb(), "hvdc line (station 2)");

    // the terminals are what the validity rule counts: fresh terminals, fresh labels
    substations_.label_all();
}

void LSGrid::_require_detailed_topology(const char * fun_name) const
{
    if(substations_.has_detailed_topology()) return;
    std::ostringstream exc_;
    exc_ << "LSGrid::" << fun_name << ": this grid has no detailed topology (no switches were "
         << "declared, see init_detailed_topology / init_from_pypowsybl(detailed_topology=True)).";
    throw std::runtime_error(exc_.str());
}

const SubstationTopology & LSGrid::_topology_in(int sub_id, const MovedTopologies * moved) const
{
    if(moved != nullptr){
        const auto it = moved->find(sub_id);
        if(it != moved->end()) return it->second;
    }
    return substations_.topology(sub_id);
}

GridModelBusId LSGrid::_node_target(int sub_id, int node, const MovedTopologies * moved) const
{
    const int local_bus = _topology_in(sub_id, moved).node_bus(node);
    if(local_bus == GenericContainer::_deactivated_bus_id) return GridModelBusId(GenericContainer::_deactivated_bus_id);
    return substations_.local_to_gridmodel(sub_id, LocalBusId(local_bus));
}

LSGrid::TerminalState LSGrid::_terminal_state(TerminalKind kind, int el_id) const
{
    const auto state = [&](const IntVect & subid, const IntVect & node_id, bool on, GridModelBusId bus){
        return TerminalState{subid.size() ? subid(el_id) : -1,
                             node_id.size() ? node_id(el_id) : GenericContainer::_deactivated_bus_id,
                             on, bus};
    };
    const auto one = [&](const auto & container){
        const bool on = container.get_status(el_id);  // range-checked
        return state(container.get_subid(), container.get_node_id(), on, container.get_bus_id()(el_id));
    };
    const auto side_1 = [&](const auto & container){
        const bool on = container.get_connected_side_1(el_id);
        return state(container.get_subid_side_1(), container.get_node_id_side_1(), on, container.get_bus_id_side_1()(el_id));
    };
    const auto side_2 = [&](const auto & container){
        const bool on = container.get_connected_side_2(el_id);
        return state(container.get_subid_side_2(), container.get_node_id_side_2(), on, container.get_bus_id_side_2()(el_id));
    };
    switch(kind){
        case TerminalKind::LOAD: return one(loads_);
        case TerminalKind::GEN: return one(generators_);
        case TerminalKind::SGEN: return one(sgens_);
        case TerminalKind::STORAGE: return one(storages_);
        case TerminalKind::SHUNT: return one(shunts_);
        case TerminalKind::SVC: return one(svcs_);
        case TerminalKind::LINE_SIDE_1: return side_1(powerlines_);
        case TerminalKind::LINE_SIDE_2: return side_2(powerlines_);
        case TerminalKind::TRAFO_SIDE_1: return side_1(trafos_);
        case TerminalKind::TRAFO_SIDE_2: return side_2(trafos_);
        case TerminalKind::HVDC_SIDE_1: return side_1(hvdc_lines_);
        case TerminalKind::HVDC_SIDE_2: return side_2(hvdc_lines_);
        case TerminalKind::BUSBAR_SECTION:
        case TerminalKind::ITSELF:
        case TerminalKind::NONE:
            break;  // not the terminal of an element
    }
    throw std::runtime_error("LSGrid::_terminal_state: unknown terminal kind.");
}

int LSGrid::_nb_of(TerminalKind kind) const
{
    switch(kind){
        case TerminalKind::LOAD: return loads_.nb();
        case TerminalKind::GEN: return generators_.nb();
        case TerminalKind::SGEN: return sgens_.nb();
        case TerminalKind::STORAGE: return storages_.nb();
        case TerminalKind::SHUNT: return shunts_.nb();
        case TerminalKind::SVC: return svcs_.nb();
        case TerminalKind::LINE_SIDE_1:
        case TerminalKind::LINE_SIDE_2: return powerlines_.nb();
        case TerminalKind::TRAFO_SIDE_1:
        case TerminalKind::TRAFO_SIDE_2: return trafos_.nb();
        case TerminalKind::HVDC_SIDE_1:
        case TerminalKind::HVDC_SIDE_2: return hvdc_lines_.nb();
        case TerminalKind::BUSBAR_SECTION:
        case TerminalKind::ITSELF:
        case TerminalKind::NONE:
            break;  // not the terminal of an element
    }
    return 0;
}

GridModelBusId LSGrid::_end_target(TerminalKind kind, int el_id, const MovedTopologies * moved, const WishedBuses * wished) const
{
    const TerminalState term = _terminal_state(kind, el_id);
    if(term.node >= 0 && _topology_in(term.sub_id, moved).follows_switches()) return _node_target(term.sub_id, term.node, moved);
    if(wished != nullptr){
        const auto it = wished->find(_terminal_key(kind, el_id));
        if(it != wished->end()) return it->second;
    }
    if(term.on || held_off_.count(_terminal_key(kind, el_id))) return term.bus;
    return GridModelBusId(GenericContainer::_deactivated_bus_id);
}

LSGrid::ElementTarget LSGrid::_element_target(TerminalKind kind, int el_id, const MovedTopologies * moved, const WishedBuses * wished) const
{
    if(!is_branch_end(kind)) return ElementTarget{kind, el_id, _end_target(kind, el_id, moved, wished), GridModelBusId(GenericContainer::_deactivated_bus_id)};
    const TerminalKind kind_1 = branch_end_1(kind);
    return ElementTarget{kind_1, el_id, _end_target(kind_1, el_id, moved, wished), _end_target(other_branch_end(kind_1), el_id, moved, wished)};
}

bool LSGrid::_ends_are_synched(TerminalKind kind) const
{
    switch(branch_end_1(kind)){
        case TerminalKind::LINE_SIDE_1: return powerlines_.get_synch_status_both_side();
        case TerminalKind::TRAFO_SIDE_1: return trafos_.get_synch_status_both_side();
        case TerminalKind::HVDC_SIDE_1: return hvdc_lines_.get_synch_status_both_side();
        default: return false;  // one terminal only
    }
}

void LSGrid::_apply_branch_rules(ElementTarget & target) const
{
    if(!is_branch_end(target.kind)) return;
    const GridModelBusId none(GenericContainer::_deactivated_bus_id);
    const bool same_bus = projection_discards_same_bus_branches_ && target.kind != TerminalKind::HVDC_SIDE_1 && target.bus1 == target.bus2;
    const bool one_off = target.bus1 == none || target.bus2 == none;
    if(same_bus || (one_off && _ends_are_synched(target.kind))){
        target.bus1 = none;
        target.bus2 = none;
    }
}

bool LSGrid::_apply_target(const ElementTarget & wanted)
{
    ElementTarget target = wanted;
    _apply_branch_rules(target);
    const bool changed = _put_element(target);
    // an end that does not follow switches and that the rules between the ends put off
    if(changed && is_branch_end(target.kind)){
        _update_held(target.kind, target.el_id, wanted.bus1);
        _update_held(other_branch_end(target.kind), target.el_id, wanted.bus2);
    }
    return changed;
}

bool LSGrid::_put_element(const ElementTarget & target)
{
    switch(target.kind){
        case TerminalKind::LOAD: return loads_.set_terminal(target.el_id, target.bus1, algo_controler_, substations_);
        case TerminalKind::GEN: return generators_.set_terminal(target.el_id, target.bus1, algo_controler_, substations_);
        case TerminalKind::SGEN: return sgens_.set_terminal(target.el_id, target.bus1, algo_controler_, substations_);
        case TerminalKind::STORAGE: return storages_.set_terminal(target.el_id, target.bus1, algo_controler_, substations_);
        case TerminalKind::SHUNT: return shunts_.set_terminal(target.el_id, target.bus1, algo_controler_, substations_);
        case TerminalKind::SVC: return svcs_.set_terminal(target.el_id, target.bus1, algo_controler_, substations_);
        case TerminalKind::LINE_SIDE_1:
        case TerminalKind::LINE_SIDE_2:
            return powerlines_.set_terminals(target.el_id, target.bus1, target.bus2, algo_controler_, substations_);
        case TerminalKind::TRAFO_SIDE_1:
        case TerminalKind::TRAFO_SIDE_2:
            return trafos_.set_terminals(target.el_id, target.bus1, target.bus2, algo_controler_, substations_);
        case TerminalKind::HVDC_SIDE_1:
        case TerminalKind::HVDC_SIDE_2:
            return hvdc_lines_.set_terminals(target.el_id, target.bus1, target.bus2, algo_controler_, substations_);
        case TerminalKind::BUSBAR_SECTION:
        case TerminalKind::ITSELF:
        case TerminalKind::NONE:
            break;  // not the terminal of an element
    }
    return false;
}

void LSGrid::_update_held(TerminalKind kind, int el_id, GridModelBusId wanted)
{
    const TerminalState term = _terminal_state(kind, el_id);
    if(_follows_switches(term)) return;
    if(term.on || wanted.cast_int() == GenericContainer::_deactivated_bus_id) held_off_.erase(_terminal_key(kind, el_id));
    else held_off_.insert(_terminal_key(kind, el_id));
}

void LSGrid::_hold_outside_main_component(const std::vector<bool> & bus_in_main_cc)
{
    if(!substations_.has_detailed_topology()) return;
    for(int k = static_cast<int>(TerminalKind::LOAD); k <= static_cast<int>(TerminalKind::HVDC_SIDE_2); ++k){
        const TerminalKind kind = static_cast<TerminalKind>(k);
        const int nb_el = _nb_of(kind);
        for(int el_id = 0; el_id < nb_el; ++el_id){
            const TerminalState term = _terminal_state(kind, el_id);
            if(!term.on || term.bus.cast_int() == GenericContainer::_deactivated_bus_id) continue;
            if(bus_in_main_cc[static_cast<std::size_t>(term.bus.cast_int())] || _follows_switches(term)) continue;
            held_off_.insert(_terminal_key(kind, el_id));
        }
    }
}

bool LSGrid::_project_substation(int sub_id)
{
    bool changed = false;
    // a branch is visited from both of its ends' substations; the second visit
    // finds it already there and does nothing
    for(const Terminal & term : substations_.topology(sub_id).terminals()){
        changed = _apply_target(_element_target(term.kind, term.el_id, nullptr)) || changed;
    }
    return changed;
}

void LSGrid::_apply_wished(const WishedBuses & wished)
{
    for(const auto & el : wished){
        const ElementTarget target = _element_target(static_cast<TerminalKind>(el.first.first), el.first.second, nullptr, &wished);
        _apply_target(target);
        _update_held(target.kind, target.el_id, target.bus1);
        if(is_branch_end(target.kind)) _update_held(other_branch_end(target.kind), target.el_id, target.bus2);
    }
}

void LSGrid::_project_substations(const std::vector<char> & dirty, bool changed, const WishedBuses * wished)
{
    // the held units a projection reconnects are released, as a topology-vector action
    // releases them (see _release_slack_if_reconnected)
    const std::vector<bool> gen_status_before = generators_.get_status();
    const std::vector<bool> storage_status_before = storages_.get_status();
    const std::vector<bool> load_status_before = loads_.get_status();
    const std::vector<bool> sgen_status_before = sgens_.get_status();
    const std::vector<bool> droop_before = hvdc_lines_.get_droop_enabled();
    if(projection_keeps_main_component_){
        _project_onto_main_component(dirty, changed, wished);
    }else{
        for(std::size_t i = 0; i < dirty.size(); ++i){
            const int sub_id = static_cast<int>(i);
            if(dirty[i] && substations_.topology(sub_id).follows_switches()) _project_substation(sub_id);
        }
        if(wished != nullptr) _apply_wished(*wished);
        _ensure_bus_counts();
        _restore_angle_ref();
    }
    _suspend_droops(droop_before);
    _restore_droops();
    // (a busbar section moves with its switches, which no container can tell)
    if(regulates_a_section_) algo_controler_.tell_regulated_element_moved();
    _elements_moved();
    _release_slack_if_reconnected(gen_status_before, storage_status_before, load_status_before);
    const std::vector<bool> & sgen_status = sgens_.get_status();
    for(int sgen_id = 0; sgen_id < sgens_.nb(); ++sgen_id){
        if(sgen_status[sgen_id] && !sgen_status_before[sgen_id]) sgens_.release_slack_if_inside(sgen_id, algo_controler_);
    }
}

void LSGrid::_project_onto_main_component(const std::vector<char> & dirty, bool changed, const WishedBuses * wished)
{
    // The state the grid ends in is worked out first and only the difference is applied: connecting
    // what the main component leaves out, to cut it off again, would flag a change of the matrix
    // pattern when there is none.
    const int off = GenericContainer::_deactivated_bus_id;
    const std::array<TerminalKind, 9> kinds = {{  // one per element: its only terminal, or its end 1
        TerminalKind::LOAD, TerminalKind::GEN, TerminalKind::SGEN, TerminalKind::STORAGE, TerminalKind::SHUNT,
        TerminalKind::SVC, TerminalKind::LINE_SIDE_1, TerminalKind::TRAFO_SIDE_1, TerminalKind::HVDC_SIDE_1}};
    const auto idx = [](TerminalKind kind){ return static_cast<std::size_t>(kind); };
    const auto at = [](int el_id){ return static_cast<std::size_t>(el_id); };

    // where the switches (or their own bus) put the elements of the substations to project
    std::vector<ElementTarget> wanted;
    std::array<std::vector<bool>, 12> met;
    for(const TerminalKind kind : kinds) met[idx(kind)].assign(at(_nb_of(kind)), false);
    const auto want = [&](TerminalKind kind, int el_id){
        const TerminalKind first = is_branch_end(kind) ? branch_end_1(kind) : kind;
        if(met[idx(first)][at(el_id)]) return;
        met[idx(first)][at(el_id)] = true;
        wanted.push_back(_element_target(first, el_id, nullptr, wished));
    };
    const auto want_substation = [&](int sub_id){
        const SubstationTopology & topo = substations_.topology(sub_id);
        if(!topo.follows_switches()) return;
        for(const Terminal & term : topo.terminals()) want(term.kind, term.el_id);
    };
    for(std::size_t i = 0; i < dirty.size(); ++i){
        if(dirty[i]) want_substation(static_cast<int>(i));
    }
    if(wished != nullptr){
        for(const auto & el : *wished) want(static_cast<TerminalKind>(el.first.first), el.first.second);
    }
    const auto bus_now = [&](TerminalKind kind, int el_id){
        const TerminalState term = _terminal_state(kind, el_id);
        return term.on ? term.bus.cast_int() : off;
    };
    if(!changed){
        changed = std::any_of(wanted.begin(), wanted.end(), [&](ElementTarget target){
            _apply_branch_rules(target);
            return target.bus1.cast_int() != bus_now(target.kind, target.el_id) ||
                   (is_branch_end(target.kind) && target.bus2.cast_int() != bus_now(other_branch_end(target.kind), target.el_id));
        });
        if(!changed) return;
    }
    // what the previous clean-ups cut off elsewhere too: the switch that isolated it may just have
    // been closed
    for(const int sub_id : cut_off_subs_) want_substation(sub_id);
    for(const TerminalKey & key : held_off_) want(static_cast<TerminalKind>(key.first), key.second);

    // the bus of every terminal: now, then once projected
    std::array<std::vector<int>, 12> before;
    for(const TerminalKind first : kinds){
        const int nb_el = _nb_of(first);
        for(int end = 0; end < (is_branch_end(first) ? 2 : 1); ++end){
            const TerminalKind kind = end == 0 ? first : other_branch_end(first);
            before[idx(kind)].resize(at(nb_el));
            for(int el_id = 0; el_id < nb_el; ++el_id) before[idx(kind)][at(el_id)] = bus_now(kind, el_id);
        }
    }
    std::array<std::vector<int>, 12> after = before;
    for(ElementTarget target : wanted){
        _apply_branch_rules(target);
        after[idx(target.kind)][at(target.el_id)] = target.bus1.cast_int();
        if(is_branch_end(target.kind)) after[idx(other_branch_end(target.kind))][at(target.el_id)] = target.bus2.cast_int();
    }

    // the main component of that state (with everything disconnected there is none to look for)
    std::vector<bool> connected(static_cast<std::size_t>(substations_.nb_bus()), false);
    for(const std::vector<int> & buses : after){
        for(const int bus : buses) if(bus != off) connected[at(bus)] = true;
    }
    cut_off_subs_.clear();
    if(std::find(connected.begin(), connected.end(), true) != connected.end()){
        std::vector<Eigen::Triplet<real_type> > edges;
        edges.reserve(at(2 * powerlines_.nb() + 2 * trafos_.nb()));
        for(const TerminalKind kind : {TerminalKind::LINE_SIDE_1, TerminalKind::TRAFO_SIDE_1}){
            const std::vector<int> & bus_1 = after[idx(kind)];
            const std::vector<int> & bus_2 = after[idx(other_branch_end(kind))];
            for(std::size_t el_id = 0; el_id < bus_1.size(); ++el_id){
                if(bus_1[el_id] == off || bus_2[el_id] == off) continue;
                edges.push_back(Eigen::Triplet<real_type>(bus_1[el_id], bus_2[el_id], 1.));
                edges.push_back(Eigen::Triplet<real_type>(bus_2[el_id], bus_1[el_id], 1.));
            }
        }
        // on a tie, the component of the angle reference: the one that was displaced if it is back
        const auto is_back = [&](int bus){ return bus >= 0 && bus < static_cast<int>(connected.size()) && connected[at(bus)]; };
        int ref = is_back(displaced_angle_ref_bus_) ? displaced_angle_ref_bus_ : angle_ref_bus_;
        if(angle_ref_kind_ != TerminalKind::NONE){
            const int el_bus = angle_ref_kind_ == TerminalKind::BUSBAR_SECTION ? substations_.bbs_bus(angle_ref_el_id_)
                                                                              : after[idx(angle_ref_kind_)][at(angle_ref_el_id_)];
            if(is_back(el_bus)) ref = el_bus;
        }
        const int first = is_back(ref) ? ref : -1;
        std::vector<int> comp;
        const int main_comp = _components(edges, connected, comp, first);
        const auto outside = [&](int bus){ return bus != off && comp[at(bus)] != main_comp; };

        for(int bus = 0; bus < static_cast<int>(connected.size()); ++bus){
            if(connected[at(bus)] && outside(bus)) cut_off_subs_.push_back(substations_.sub_id_of_bus(bus));
        }
        std::sort(cut_off_subs_.begin(), cut_off_subs_.end());
        cut_off_subs_.erase(std::unique(cut_off_subs_.begin(), cut_off_subs_.end()), cut_off_subs_.end());

        // cut off what is outside, by the rules of disconnect_if_not_in_main_component: a line or a
        // transformer goes as a whole, an HVDC line keeps its station of the main component
        for(const TerminalKind kind : kinds){
            std::vector<int> & bus_1 = after[idx(kind)];
            for(std::size_t el_id = 0; el_id < bus_1.size(); ++el_id){
                const bool out_1 = outside(bus_1[el_id]);
                const bool out_2 = is_branch_end(kind) && outside(after[idx(other_branch_end(kind))][el_id]);
                if(!out_1 && !out_2) continue;
                want(kind, static_cast<int>(el_id));  // for held_off_, see below
                const bool whole = kind != TerminalKind::HVDC_SIDE_1;
                if(out_1 || whole) bus_1[el_id] = off;
                if(is_branch_end(kind) && (out_2 || whole)) after[idx(other_branch_end(kind))][el_id] = off;
            }
        }
    }

    _ensure_bus_counts();
    for(const TerminalKind kind : kinds){
        const std::size_t end_1 = idx(kind);
        const std::size_t end_2 = is_branch_end(kind) ? idx(other_branch_end(kind)) : end_1;
        for(std::size_t el_id = 0; el_id < after[end_1].size(); ++el_id){
            if(before[end_1][el_id] == after[end_1][el_id] && before[end_2][el_id] == after[end_2][el_id]) continue;
            _put_element(ElementTarget{kind, static_cast<int>(el_id), GridModelBusId(after[end_1][el_id]), GridModelBusId(after[end_2][el_id])});
        }
    }
    // the terminals that do not follow switches: held off, or back
    for(const ElementTarget & target : wanted){
        _update_held(target.kind, target.el_id, target.bus1);
        if(is_branch_end(target.kind)) _update_held(other_branch_end(target.kind), target.el_id, target.bus2);
    }

    if(substations_.nb_connected_bus() == 0) return;
    _restore_angle_ref();
    if(angle_ref_bus_ < 0 || !substations_.is_bus_connected(GridModelBusId(angle_ref_bus_))){
        // (only the main component is left)
        _displace_angle_ref(_angle_ref_rule(nullptr));
        algo_controler_.tell_slack_participate_changed();
    }
}

void LSGrid::_suspend_droops(const std::vector<bool> & droop_before)
{
    const std::vector<bool> & droop = hvdc_lines_.get_droop_enabled();
    for(int hvdc_id = 0; hvdc_id < hvdc_lines_.nb(); ++hvdc_id){
        const std::size_t i = static_cast<std::size_t>(hvdc_id);
        if(droop_before[i] && !droop[i]) suspended_.insert(_terminal_key(TerminalKind::HVDC_SIDE_1, hvdc_id));
    }
}

void LSGrid::_restore_droops()
{
    for(auto it = suspended_.begin(); it != suspended_.end();){
        const int hvdc_id = it->second;
        if(!hvdc_lines_.get_connected_side_1(hvdc_id) || !hvdc_lines_.get_connected_side_2(hvdc_id)){
            ++it;
            continue;
        }
        const int status = hvdc_lines_.get_status_droop(hvdc_id);
        hvdc_lines_.set_droop_enabled(hvdc_id, true, algo_controler_);
        hvdc_lines_.set_status_droop(hvdc_id, status, algo_controler_);
        it = suspended_.erase(it);
    }
}

// ---- what is regulated (see RegulatedElements) ------------------------------

int LSGrid::_regulated_bus_of(TerminalKind kind, int el_id) const
{
    const int off = GenericContainer::_deactivated_bus_id;
    if(kind == TerminalKind::BUSBAR_SECTION){
        if(el_id < 0 || el_id >= substations_.nb_busbar_sections()) return off;
        const int bus = substations_.bbs_bus(el_id);
        if(bus < 0) return off;
        // its switches may put it on a bus whose elements are all off for another reason
        _ensure_bus_counts();
        return substations_.is_bus_connected(GridModelBusId(bus)) ? bus : off;
    }
    if(el_id < 0 || el_id >= _nb_of(kind)) return off;
    const TerminalState term = _terminal_state(kind, el_id);
    return term.on ? term.bus.cast_int() : off;
}

real_type LSGrid::_regulated_vn_kv(TerminalKind kind, int el_id) const
{
    int sub_id = -1;
    if(kind == TerminalKind::BUSBAR_SECTION){
        sub_id = substations_.bbs_sub(el_id);
    }else{
        const TerminalState term = _terminal_state(kind, el_id);
        // (the nominal voltage is the substation's: any of its buses gives it)
        if(term.bus.cast_int() >= 0) return get_bus_vn_kv()(term.bus.cast_int());
        sub_id = term.sub_id;
    }
    return sub_id < 0 ? std::numeric_limits<real_type>::quiet_NaN() : get_bus_vn_kv()(sub_id);
}

void LSGrid::_check_regulated_element(const std::string & where, TerminalKind kind, int el_id,
                                      bool itself_allowed, bool none_allowed) const
{
    std::ostringstream exc_;
    exc_ << where << ": ";
    if(kind == TerminalKind::ITSELF || kind == TerminalKind::NONE){
        if(el_id != -1){
            exc_ << "ITSELF and NONE go without an element id, " << el_id << " was given.";
            throw std::runtime_error(exc_.str());
        }
        if(kind == TerminalKind::ITSELF && !itself_allowed){
            exc_ << "a tap changer cannot regulate ITSELF, which does not say on which side: use "
                 << "TRAFO_SIDE_1 or TRAFO_SIDE_2 with the id of its transformer.";
            throw std::runtime_error(exc_.str());
        }
        if(kind == TerminalKind::NONE && !none_allowed){
            exc_ << "it has to regulate something (NONE is for a tap changer or a shunt that does not regulate).";
            throw std::runtime_error(exc_.str());
        }
        return;
    }
    if(!is_terminal_kind(static_cast<int>(kind))){
        exc_ << "unknown type of regulated element (" << static_cast<int>(kind) << ").";
        throw std::runtime_error(exc_.str());
    }
    const bool is_section = kind == TerminalKind::BUSBAR_SECTION;
    const int nb_el = is_section ? substations_.nb_busbar_sections() : _nb_of(kind);
    if(el_id >= 0 && el_id < nb_el) return;
    if(is_section && nb_el == 0){
        exc_ << "this grid has no busbar section to regulate (they come with a detailed topology, or with "
             << "init_busbar_sections).";
    }else{
        exc_ << "there is no regulated element " << el_id << " of type " << terminal_kind_name(kind)
             << ", this grid has " << nb_el << ".";
    }
    throw std::out_of_range(exc_.str());
}

void LSGrid::_check_regulated_elements() const
{
    const auto check = [&](const RegulatedElements & regulation, const char * what, bool itself_allowed, bool none_allowed){
        for(int el = 0; el < regulation.nb(); ++el){
            if(regulation.is_itself(el) && itself_allowed && regulation.id(el) == -1) continue;
            const std::string where = std::string("LSGrid::check_grid: ") + what + " " + std::to_string(el);
            _check_regulated_element(where, regulation.kind(el), regulation.id(el), itself_allowed,
                                     none_allowed && !regulation.is_asked(el));
        }
    };
    check(generators_.get_regulation(), "generator", true, false);
    check(storages_.get_regulation(), "storage", true, false);
    check(svcs_.get_regulation(), "svc", true, false);
    check(shunts_.get_section_regulation(), "shunt", true, true);
    check(trafos_.get_tap_changers(false).voltage_regulation(), "ratio tap changer", false, true);
    if(angle_ref_kind_ != TerminalKind::NONE){
        _check_regulated_element("LSGrid::check_grid: the angle reference", angle_ref_kind_, angle_ref_el_id_, false, false);
    }
    for(const int side : {1, 2}){
        const ConverterStationContainer & stations = hvdc_lines_.get_stations(side);
        const RegulatedElements & regulation = stations.get_regulation();
        const std::string what = "the converter station of side " + std::to_string(side) + " of hvdc line";
        check(regulation, what.c_str(), true, false);
        for(int hvdc_id = 0; hvdc_id < stations.nb(); ++hvdc_id){
            if(!stations.is_lcc(hvdc_id) || !(regulation.is_asked(hvdc_id) || regulation.is_remote(hvdc_id))) continue;
            throw std::runtime_error("LSGrid::check_grid: " + what + " " + std::to_string(hvdc_id) +
                                     " is an LCC one and cannot regulate a voltage.");
        }
    }
}

void LSGrid::_mark_regulated(TerminalKind kind, int el_id)
{
    if(kind == TerminalKind::BUSBAR_SECTION){
        regulates_a_section_ = true;
        return;
    }
    const int nb_el = _nb_of(kind);
    if(el_id < 0 || el_id >= nb_el) return;  // (see _regulated_bus_of)
    switch(kind){
        case TerminalKind::LOAD: loads_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::GEN: generators_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::SGEN: sgens_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::STORAGE: storages_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::SHUNT: shunts_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::SVC: svcs_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::LINE_SIDE_1:
        case TerminalKind::LINE_SIDE_2: powerlines_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::TRAFO_SIDE_1:
        case TerminalKind::TRAFO_SIDE_2: trafos_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::HVDC_SIDE_1:
        case TerminalKind::HVDC_SIDE_2: hvdc_lines_.mark_regulated(el_id, nb_el); break;
        case TerminalKind::BUSBAR_SECTION:
        case TerminalKind::ITSELF:
        case TerminalKind::NONE:
            break;  // not an element
    }
}

void LSGrid::_index_regulated_elements()
{
    for(GenericContainer * container : _all_containers()) container->clear_regulated();
    regulates_a_section_ = false;
    if(angle_ref_kind_ != TerminalKind::NONE) _mark_regulated(angle_ref_kind_, angle_ref_el_id_);
    for(const RegulatedElements * regulation : {&generators_.get_regulation(), &storages_.get_regulation(), &svcs_.get_regulation(),
                                                &hvdc_lines_.get_stations(1).get_regulation(),
                                                &hvdc_lines_.get_stations(2).get_regulation(),
                                                &shunts_.get_section_regulation(),
                                                &trafos_.get_tap_changers(false).voltage_regulation()}){
        for(const int el : regulation->remote_units()) _mark_regulated(regulation->kind(el), regulation->id(el));
    }
    regulated_index_ready_ = true;
}

void LSGrid::_refresh_regulated_buses()
{
    if(!regulated_index_ready_) _index_regulated_elements();
    const auto bus_of = [this](TerminalKind kind, int el_id){ return _regulated_bus_of(kind, el_id); };
    generators_.refresh_regulated_buses(bus_of, algo_controler_);
    storages_.refresh_regulated_buses(bus_of, algo_controler_);
    hvdc_lines_.refresh_regulated_buses(bus_of, algo_controler_);
    svcs_.refresh_regulated_buses(bus_of, algo_controler_);
    const bool shunts_changed = shunts_.refresh_regulated_buses(bus_of);
    const bool trafos_changed = trafos_.refresh_regulated_buses(bus_of);
    if(shunts_changed || trafos_changed) _tell_outer_regulation_changed();
    _refresh_angle_ref_element();
    algo_controler_.tell_regulated_buses_refreshed();
}

template<class Container>
void LSGrid::_set_regulated_element(Container & units, const char * fun_name, TerminalKind own_kind, int unit_id,
                                    TerminalKind kind, int el_id, real_type target_vm_pu)
{
    const std::string where = std::string("LSGrid::") + fun_name;
    if(unit_id < 0 || unit_id >= units.nb()){
        std::ostringstream exc_;
        exc_ << where << ": no element with id " << unit_id << " (this grid has " << units.nb() << ").";
        throw std::out_of_range(exc_.str());
    }
    if(kind == own_kind && el_id == unit_id){  // one way to say it
        kind = TerminalKind::ITSELF;
        el_id = -1;
    }
    _check_regulated_element(where, kind, el_id, true, false);
    const RegulatedElements & regulation = units.get_regulation();
    if(!std::isfinite(target_vm_pu) && std::isfinite(units.get_target_vm_pu(unit_id))){
        const auto vn_kv = [&](TerminalKind k, int id){
            return k == TerminalKind::ITSELF ? _regulated_vn_kv(own_kind, unit_id) : _regulated_vn_kv(k, id);
        };
        const TerminalKind old_kind = regulation.kind(unit_id);
        const int old_id = regulation.id(unit_id);
        const real_type vn_old = vn_kv(old_kind, old_id);
        const real_type vn_new = vn_kv(kind, el_id);
        if((kind != old_kind || el_id != old_id) && !(vn_old == vn_new)){  // (an unknown one, NaN, differs)
            std::ostringstream exc_;
            exc_ << where << ": the voltage set-point is in pu of the nominal voltage of what is regulated, which "
                 << "changes (from " << vn_old << " kV to " << vn_new << " kV): give the new one, target_vm_pu.";
            throw std::runtime_error(exc_.str());
        }
    }
    const int bus = kind == TerminalKind::ITSELF ? GenericContainer::_deactivated_bus_id : _regulated_bus_of(kind, el_id);
    units.set_regulated_element(unit_id, kind, el_id, bus, algo_controler_);
    if(std::isfinite(target_vm_pu)) units.change_v_nothrow(unit_id, target_vm_pu, algo_controler_);
    if(kind != TerminalKind::ITSELF) _mark_regulated(kind, el_id);
}

void LSGrid::set_gen_regulated_element(int gen_id, TerminalKind type, int el_id, real_type target_vm_pu)
{
    _set_regulated_element(generators_, "set_gen_regulated_element", TerminalKind::GEN, gen_id, type, el_id, target_vm_pu);
}

void LSGrid::set_svc_regulated_element(int svc_id, TerminalKind type, int el_id, real_type target_vm_pu)
{
    _set_regulated_element(svcs_, "set_svc_regulated_element", TerminalKind::SVC, svc_id, type, el_id, target_vm_pu);
}

void LSGrid::set_storage_regulated_element(int storage_id, TerminalKind type, int el_id, real_type target_vm_pu)
{
    _set_regulated_element(storages_, "set_storage_regulated_element", TerminalKind::STORAGE, storage_id, type, el_id, target_vm_pu);
}

void LSGrid::set_hvdc_station_regulated_element(int hvdc_id, int side, TerminalKind type, int el_id, real_type target_vm_pu)
{
    ConverterStationContainer & stations = hvdc_lines_.stations_to_regulate(side, "set_hvdc_station_regulated_element");
    if(hvdc_id >= 0 && hvdc_id < stations.nb() && stations.is_lcc(hvdc_id)){
        throw std::runtime_error("LSGrid::set_hvdc_station_regulated_element: the converter station of side " +
                                 std::to_string(side) + " of hvdc line " + std::to_string(hvdc_id) +
                                 " is an LCC one and cannot regulate a voltage.");
    }
    _set_regulated_element(stations, "set_hvdc_station_regulated_element",
                           side == 1 ? TerminalKind::HVDC_SIDE_1 : TerminalKind::HVDC_SIDE_2,
                           hvdc_id, type, el_id, target_vm_pu);
}

void LSGrid::set_trafo_ratio_tap_regulation(int trafo_id, bool regulating, real_type target_vm_pu, real_type deadband_pu,
                                            TerminalKind type, int el_id)
{
    _check_regulated_element("LSGrid::set_trafo_ratio_tap_regulation", type, el_id, false, !regulating);
    const int bus = type == TerminalKind::NONE ? GenericContainer::_deactivated_bus_id : _regulated_bus_of(type, el_id);
    trafos_.set_ratio_tap_voltage_regulation(trafo_id, regulating, target_vm_pu, deadband_pu, type, el_id, bus);
    if(type != TerminalKind::NONE) _mark_regulated(type, el_id);
    _tell_outer_regulation_changed();
}

void LSGrid::set_shunt_section_regulation(int shunt_id, bool regulating, real_type target_vm_pu, real_type deadband_pu,
                                          TerminalKind type, int el_id)
{
    if(type == TerminalKind::SHUNT && el_id == shunt_id){
        type = TerminalKind::ITSELF;
        el_id = -1;
    }
    _check_regulated_element("LSGrid::set_shunt_section_regulation", type, el_id, true, !regulating);
    const bool remote = type != TerminalKind::ITSELF && type != TerminalKind::NONE;
    shunts_.set_section_regulation(shunt_id, regulating, target_vm_pu, deadband_pu, type, el_id,
                                   remote ? _regulated_bus_of(type, el_id) : GenericContainer::_deactivated_bus_id);
    if(remote) _mark_regulated(type, el_id);
    _tell_outer_regulation_changed();
}

void LSGrid::project_switches()
{
    _require_detailed_topology("project_switches");
    _project_substations(std::vector<char>(static_cast<std::size_t>(substations_.nb_sub()), 1));
}

LSGrid::MovedTopologies LSGrid::_move_switches(const std::vector<std::pair<int, bool> > & positions, bool only_moved) const
{
    MovedTopologies res;
    std::map<int, int> nb_given;  // in the BUS_BREAKER substations: how many positions are given
    for(const auto & el : positions){
        const int sub_id = substations_.switch_sub(el.first);  // range-checked
        const int local_id = substations_.switch_local(el.first);
        auto it = res.find(sub_id);
        if(it == res.end()){
            const SubstationTopology & topo = substations_.topology(sub_id);
            if(!topo.follows_switches()) nb_given[sub_id] = 0;
            // (an internal connection goes through set_open, which refuses it)
            else if(only_moved && topo.is_open(local_id) == el.second &&
               topo.sw_kind(local_id) != SwitchKind::INTERNAL_CONNECTION) continue;
            it = res.emplace(sub_id, topo).first;
        }
        it->second.set_open(local_id, el.second);
        const auto given = nb_given.find(sub_id);
        if(given != nb_given.end()) ++given->second;
    }
    // what the switches of a BUS_BREAKER substation say is out of date: all of them, or none
    for(const auto & el : nb_given){
        SubstationTopology & topo = res.at(el.first);
        if(el.second != topo.nb_operable_switches()){
            std::ostringstream exc_;
            exc_ << "LSGrid: a switch action on substation " << el.first << ", which is BUS_BREAKER: a bus "
                 << "action was made there (or it was loaded so), its switches do not say on which bus its "
                 << "elements are. Set all of its switches (" << topo.nb_operable_switches() << ", "
                 << el.second << " given), or bring it back to its switches first with "
                 << "set_substation_topology_kind(" << el.first << ", NODE_BREAKER).";
            throw std::runtime_error(exc_.str());
        }
        topo.set_kind(TopologyKind::NODE_BREAKER);
    }
    for(auto & el : res){
        if(!el.second.labels_ready()) el.second.label(substations_.nmax_busbar_per_sub(), el.first);
    }
    return res;
}

void LSGrid::_commit_switches(MovedTopologies & moved, bool changed, const WishedBuses * wished)
{
    if(moved.empty()) return;
    // the busbar sections on the bus of the angle reference
    const int ref_sub = angle_ref_bus_ < 0 ? -1 : substations_.sub_id_of_bus(angle_ref_bus_);
    const std::vector<int> ref_sections = moved.count(ref_sub) == 0 ? std::vector<int>() : _sections_on(angle_ref_bus_);
    std::vector<char> dirty(static_cast<std::size_t>(substations_.nb_sub()), 0);
    for(auto & el : moved){
        // a substation back on its switches: nothing is held there any more
        if(!held_off_.empty() && el.second.follows_switches()){
            for(const Terminal & term : el.second.terminals()) held_off_.erase(_terminal_key(term.kind, term.el_id));
        }
        substations_.topology(el.first) = std::move(el.second);
        dirty[static_cast<std::size_t>(el.first)] = 1;
    }
    _project_substations(dirty, changed, wished);
    // a bus id the switches gave to another bus (none of its sections is the same): nobody chose
    // that one. The rule chooses again (an element moves with its reference)
    if(ref_sections.empty() || angle_ref_kind_ != TerminalKind::NONE || substations_.nb_connected_bus() == 0) return;
    if(angle_ref_bus_ < 0 || substations_.sub_id_of_bus(angle_ref_bus_) != ref_sub ||
       !substations_.is_bus_connected(GridModelBusId(angle_ref_bus_))) return;  // (it left the grid: _displace_angle_ref)
    const std::vector<int> sections = _sections_on(angle_ref_bus_);
    const bool same = std::any_of(sections.begin(), sections.end(), [&](int bbs){
        return std::find(ref_sections.begin(), ref_sections.end(), bbs) != ref_sections.end(); });
    if(!same) choose_angle_ref_bus();
}

std::vector<int> LSGrid::_sections_on(int bus) const
{
    std::vector<int> res;
    for(int bbs = 0; bbs < substations_.nb_busbar_sections(); ++bbs) if(substations_.bbs_bus(bbs) == bus) res.push_back(bbs);
    return res;
}

TopologyKind LSGrid::get_substation_topology_kind(int sub_id) const
{
    _require_detailed_topology("get_substation_topology_kind");
    return substations_.topology(sub_id).kind();
}

void LSGrid::set_substation_topology_kind(int sub_id, TopologyKind kind)
{
    _require_detailed_topology("set_substation_topology_kind");
    if(kind == TopologyKind::BUS_BREAKER){
        _leave_switches(sub_id, std::map<TerminalKey, BusAction>(), false);
        return;
    }
    MovedTopologies moved;
    SubstationTopology & topo = moved.emplace(sub_id, substations_.topology(sub_id)).first->second;
    topo.set_kind(kind);  // refused without nodes
    if(!topo.labels_ready()) topo.label(substations_.nmax_busbar_per_sub(), sub_id);
    _commit_switches(moved);
}

void LSGrid::detach_switches()
{
    if(!substations_.has_detailed_topology()) return;
    for(int sub_id = 0; sub_id < substations_.nb_sub(); ++sub_id) substations_.topology(sub_id).set_kind(TopologyKind::BUS_BREAKER);
    held_off_.clear();
    suspended_.clear();
    _forget_displaced_angle_ref();
}

std::vector<int> LSGrid::get_own_breakers(TerminalKind kind, int el_id)
{
    _require_detailed_topology("get_own_breakers");
    const TerminalState term = _terminal_state(kind, el_id);
    if(term.node < 0) return std::vector<int>();
    std::vector<int> res = substations_.topology(term.sub_id).own_breakers(kind, el_id);
    for(int & sw : res) sw += substations_.first_switch(term.sub_id);
    return res;
}

// ---- bus actions on a grid with switches (see get_substation_topology_kind) ----

LSGrid::BusActionScope::BusActionScope(LSGrid & grid, bool use_breakers): grid_(grid), use_breakers_(use_breakers)
{
    ++grid_.bus_action_depth_;
}

void LSGrid::BusActionScope::commit()
{
    if(done_) return;
    done_ = true;
    if(--grid_.bus_action_depth_ > 0) return;  // the outer scope does it
    std::vector<BusAction> actions;
    actions.swap(grid_.bus_actions_);
    if(!actions.empty()) grid_._reconcile_bus_actions(actions, use_breakers_);
    grid_._elements_moved();
}

LSGrid::BusActionScope::~BusActionScope() noexcept
{
    if(done_) return;
    // left by an exception: some of the actions are made, the substations they contradict say so
    if(--grid_.bus_action_depth_ > 0) return;
    std::vector<BusAction> actions;
    actions.swap(grid_.bus_actions_);
    try{
        if(!actions.empty()) grid_._reconcile_bus_actions(actions, false);
        grid_._elements_moved();
    }catch(...){
        // the exception on its way out is the one to report
    }
}

bool LSGrid::_end_is_on(TerminalKind kind, int el_id) const
{
    return el_id >= 0 && el_id < _nb_of(kind) && _terminal_state(kind, el_id).on;
}

void LSGrid::_acted_one_end_alone(BusAsk ask, TerminalKind kind, TerminalKind other_kind, int el_id, bool other_was_on)
{
    if(!substations_.has_detailed_topology()){
        _elements_moved();
        return;
    }
    if(!_ends_are_synched(kind)){
        _acted_one_end(ask, kind, other_kind, el_id, other_was_on);
        return;
    }
    // (the regulated buses: at the end)
    _record_bus_actions({BusAction{ask, kind, el_id, false, true}, BusAction{BusAsk::KEEP, other_kind, el_id, false, true}});
    _elements_moved();
}

std::vector<LSGrid::BusAction> LSGrid::_topo_vect_actions(
    const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
    const Eigen::Ref<const Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> > & new_values,
    const std::array<std::vector<bool>, 7> & on_before) const
{
    std::vector<BusAction> res;
    // -1 for a terminal that was off already asks for nothing: a vector often says again what the
    // state is, and that one may be off for a reason of its own (the other end of its branch, the
    // main component), its switches connecting it
    const auto asked_of = [&](int pos, bool was_on){
        if(!has_changed(pos) || new_values(pos) == 0) return BusAsk::KEEP;
        if(new_values(pos) > 0) return BusAsk::BUS;
        return was_on ? BusAsk::OFF : BusAsk::KEEP;
    };
    // a vector often says again where everything is: nothing to reconcile for a terminal that is
    // where it was asked to be, and where its switches (if it follows them) put it
    const auto add = [&](BusAsk ask, TerminalKind kind, int el_id, bool whole){
        if(ask == BusAsk::KEEP) return;
        if(ask == BusAsk::BUS || ask == BusAsk::OFF){
            const TerminalState term = _terminal_state(kind, el_id);
            const GridModelBusId bus = term.on ? term.bus : GridModelBusId(GenericContainer::_deactivated_bus_id);
            if(term.on == (ask == BusAsk::BUS) &&
               (_follows_switches(term) ? _node_target(term.sub_id, term.node, nullptr) == bus
                                        : held_off_.count(_terminal_key(kind, el_id)) == 0)) return;
        }
        res.push_back(BusAction{ask, kind, el_id, whole, false});
    };
    const auto one = [&](TerminalKind kind, const IntVect & pos, const std::vector<bool> & on){
        for(int el_id = 0; el_id < pos.size(); ++el_id){
            add(asked_of(pos(el_id), on[static_cast<std::size_t>(el_id)]), kind, el_id, false);
        }
    };
    const auto both = [&](TerminalKind kind_1, const IntVect & pos_1, const IntVect & pos_2,
                          const std::vector<bool> & on_1, const std::vector<bool> & on_2){
        const TerminalKind kind_2 = other_branch_end(kind_1);
        for(int el_id = 0; el_id < pos_1.size(); ++el_id){
            const bool was_on_1 = on_1[static_cast<std::size_t>(el_id)];
            const bool was_on_2 = on_2[static_cast<std::size_t>(el_id)];
            BusAsk ask_1 = asked_of(pos_1(el_id), was_on_1);
            BusAsk ask_2 = asked_of(pos_2(el_id), was_on_2);
            if(ask_1 == BusAsk::KEEP && ask_2 == BusAsk::KEEP) continue;
            const bool whole = ask_1 == BusAsk::OFF && ask_2 == BusAsk::OFF;
            if(ask_1 == BusAsk::KEEP) ask_1 = _followed(kind_1, el_id, was_on_1);
            if(ask_2 == BusAsk::KEEP) ask_2 = _followed(kind_2, el_id, was_on_2);
            add(ask_1, kind_1, el_id, whole);
            add(ask_2, kind_2, el_id, whole);
        }
    };
    one(TerminalKind::LOAD, loads_.get_pos_topo_vect(), on_before[0]);
    one(TerminalKind::GEN, generators_.get_pos_topo_vect(), on_before[1]);
    one(TerminalKind::STORAGE, storages_.get_pos_topo_vect(), on_before[2]);
    both(TerminalKind::LINE_SIDE_1, powerlines_.get_pos_topo_vect_side_1(), powerlines_.get_pos_topo_vect_side_2(), on_before[3], on_before[4]);
    both(TerminalKind::TRAFO_SIDE_1, trafos_.get_pos_topo_vect_side_1(), trafos_.get_pos_topo_vect_side_2(), on_before[5], on_before[6]);
    return res;
}

void LSGrid::_record_bus_actions(const std::vector<BusAction> & actions)
{
    if(actions.empty()) return;
    if(bus_action_depth_ > 0) bus_actions_.insert(bus_actions_.end(), actions.begin(), actions.end());
    else _reconcile_bus_actions(actions, true);
}

void LSGrid::_leave_switches(int sub_id, const std::map<TerminalKey, BusAction> & asked, bool keep_stored_buses)
{
    SubstationTopology & topo = substations_.topology(sub_id);
    if(!topo.follows_switches()) return;
    for(const Terminal & term : topo.terminals()){
        const TerminalKey key = _terminal_key(term.kind, term.el_id);
        const GridModelBusId bus = _node_target(sub_id, term.node, nullptr);
        const TerminalState state = _terminal_state(term.kind, term.el_id);
        if(state.on || bus.cast_int() == GenericContainer::_deactivated_bus_id) continue;
        // connected by its switches, off for another reason: it stays so without them
        const auto it = asked.find(key);
        const BusAsk ask = it == asked.end() ? BusAsk::KEEP : it->second.ask;
        if(ask == BusAsk::OFF) continue;  // ... unless that is what was asked
        if(ask != BusAsk::BUS && state.bus != bus){
            if(keep_stored_buses) continue;  // no bus it could go back to
            _store_bus(term.kind, term.el_id, bus);
        }
        held_off_.insert(key);
    }
    topo.set_kind(TopologyKind::BUS_BREAKER);
}

void LSGrid::_store_bus(TerminalKind kind, int el_id, GridModelBusId bus)
{
    switch(kind){
        case TerminalKind::LOAD: loads_.change_bus(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::GEN: generators_.change_bus(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::SGEN: sgens_.change_bus(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::STORAGE: storages_.change_bus(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::SHUNT: shunts_.change_bus(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::SVC: svcs_.change_bus(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::LINE_SIDE_1: powerlines_.change_bus_side_1(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::LINE_SIDE_2: powerlines_.change_bus_side_2(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::TRAFO_SIDE_1: trafos_.change_bus_side_1(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::TRAFO_SIDE_2: trafos_.change_bus_side_2(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::HVDC_SIDE_1: hvdc_lines_.change_bus_side_1(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::HVDC_SIDE_2: hvdc_lines_.change_bus_side_2(el_id, bus, algo_controler_, substations_); break;
        case TerminalKind::BUSBAR_SECTION:
        case TerminalKind::ITSELF:
        case TerminalKind::NONE:
            break;  // not the terminal of an element
    }
}

bool LSGrid::_branch_has_breakers(TerminalKind kind, int el_id)
{
    return !get_own_breakers(branch_end_1(kind), el_id).empty() &&
           !get_own_breakers(other_branch_end(branch_end_1(kind)), el_id).empty();
}

void LSGrid::_reconcile_bus_actions(const std::vector<BusAction> & actions, bool use_breakers)
{
    // what was asked of each terminal in the end
    std::map<TerminalKey, BusAction> asked;
    for(const BusAction & act : actions){
        if(act.ask == BusAsk::KEEP && !act.bus_only) continue;
        const auto inserted = asked.emplace(_terminal_key(act.kind, act.el_id), act);
        if(inserted.second) continue;
        BusAction & last = inserted.first->second;
        const bool bus_only = last.bus_only || act.bus_only;
        // reconnecting an element does not undo the bus it was given, nor going off with the other
        // end the disconnection asked before
        const bool kept = act.ask == BusAsk::KEEP || (act.ask == BusAsk::ON && last.ask == BusAsk::BUS) ||
                          (act.ask == BusAsk::SYNCHED_OFF && last.ask == BusAsk::OFF);
        if(!kept) last = act;
        last.bus_only = bus_only;
    }

    std::set<int> leaving;  // the substations taken off their switches
    std::vector<std::pair<int, bool> > positions;  // the breakers to move
    std::set<int> to_project;
    bool changed = false;  // more than what the bus actions did by themselves
    const auto is_off = [](GridModelBusId bus){ return bus.cast_int() == GenericContainer::_deactivated_bus_id; };
    // does the end of a branch agree with `on` as far as its switches go
    const auto switches_say = [&](TerminalKind kind, int el_id, bool on){
        const TerminalState term = _terminal_state(kind, el_id);
        return !_follows_switches(term) || is_off(_node_target(term.sub_id, term.node, nullptr)) != on;
    };
    for(auto & el : asked){
        BusAction & act = el.second;
        const TerminalState term = _terminal_state(act.kind, act.el_id);
        // (the two ends of a branch asked for opposite things: the last one had its way)
        if(act.ask == BusAsk::OFF && term.on) act.ask = BusAsk::ON;
        if(!_follows_switches(term)){
            if(act.ask == BusAsk::SYNCHED_OFF && !term.on && !is_off(term.bus)) held_off_.insert(el.first);
            else if(act.ask != BusAsk::KEEP) held_off_.erase(el.first);
            continue;
        }
        if(!use_breakers) continue;  // see below
        if(act.bus_only){
            leaving.insert(term.sub_id);
            continue;
        }
        const GridModelBusId bus = _node_target(term.sub_id, term.node, nullptr);
        if(act.ask == BusAsk::BUS){
            if(bus != term.bus) leaving.insert(term.sub_id);
            continue;
        }
        if(act.ask != BusAsk::OFF && act.ask != BusAsk::ON) continue;
        const bool on = act.ask == BusAsk::ON;
        const std::vector<int> breakers = get_own_breakers(act.kind, act.el_id);
        bool can_say = !breakers.empty();
        bool said = !is_off(bus) == on;
        if(act.whole){
            can_say = _branch_has_breakers(act.kind, act.el_id);
            if(!can_say){
                const bool other_said = _follows_switches(_terminal_state(other_branch_end(act.kind), act.el_id)) &&
                                        switches_say(other_branch_end(act.kind), act.el_id, on);
                // with synched ends, one end off is enough
                if(!on && _ends_are_synched(act.kind)) said = said || other_said;
                else said = said && switches_say(other_branch_end(act.kind), act.el_id, on);
            }
        }
        if(!said && !can_say){
            leaving.insert(term.sub_id);
            continue;
        }
        if(!said) for(const int sw : breakers) positions.emplace_back(sw, !on);
        // it may be on another bus than the one it had, or cut off from the main component
        if(on && std::binary_search(cut_off_subs_.begin(), cut_off_subs_.end(), term.sub_id)) changed = true;
        to_project.insert(term.sub_id);
    }

    if(!use_breakers){
        // the elements stay exactly where they are: a substation whose switches do not lead there
        // is taken off them, which may change what the other end of its branches is led to
        bool again = true;
        while(again){
            again = false;
            for(const auto & el : asked){
                ElementTarget target = _element_target(el.second.kind, el.second.el_id, nullptr);
                _apply_branch_rules(target);
                const auto check = [&](TerminalKind kind, GridModelBusId bus){
                    const TerminalState term = _terminal_state(kind, target.el_id);
                    if(!_follows_switches(term) || (term.on ? term.bus == bus : is_off(bus))) return;
                    _leave_switches(term.sub_id, asked, true);
                    again = true;
                };
                check(target.kind, target.bus1);
                if(is_branch_end(target.kind)) check(other_branch_end(target.kind), target.bus2);
            }
        }
        return;
    }

    for(const int sub_id : leaving) _leave_switches(sub_id, asked, false);
    positions.erase(std::remove_if(positions.begin(), positions.end(), [&](const std::pair<int, bool> & pos){
        return leaving.count(substations_.switch_sub(pos.first)) > 0;
    }), positions.end());
    if(!positions.empty()) changed = true;
    MovedTopologies moved;
    try{
        moved = _move_switches(positions, false);
    }catch(...){
        // more buses than the capacity: the elements are where they were asked to be, without the switches
        for(const auto & pos : positions) _leave_switches(substations_.switch_sub(pos.first), asked, false);
        throw;
    }
    for(const int sub_id : to_project){
        if(!leaving.count(sub_id)) moved.emplace(sub_id, substations_.topology(sub_id));
    }
    _commit_switches(moved, changed);
}

bool LSGrid::set_switch_open(int switch_id, bool open)
{
    _require_detailed_topology("set_switch_open");
    const bool was_open = substations_.topology(substations_.switch_sub(switch_id)).is_open(substations_.switch_local(switch_id));
    MovedTopologies moved = _move_switches({std::make_pair(switch_id, open)}, true);
    _commit_switches(moved);
    return was_open != open;
}

std::vector<std::pair<int, bool> > LSGrid::_switch_positions(
    const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
    const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & new_open,
    const char * fun_name) const
{
    _require_detailed_topology(fun_name);
    const Eigen::Index nb_sw = substations_.nb_switches();
    if((has_changed.rows() != nb_sw) || (new_open.rows() != nb_sw)){
        std::ostringstream exc_;
        exc_ << "LSGrid::" << fun_name << ": 'has_changed' (size " << has_changed.rows()
             << ") and 'new_open' (size " << new_open.rows() << ") must both have one entry per "
             << "switch (" << nb_sw << "). They are indexed by grid-wide switch id, so a shorter "
             << "array would be read out of bounds.";
        throw std::runtime_error(exc_.str());
    }
    std::vector<std::pair<int, bool> > res;
    for(Eigen::Index switch_id = 0; switch_id < nb_sw; ++switch_id){
        if(has_changed(switch_id)) res.emplace_back(static_cast<int>(switch_id), new_open(switch_id));
    }
    return res;
}

void LSGrid::update_switches(const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
                             const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & new_open)
{
    MovedTopologies moved = _move_switches(_switch_positions(has_changed, new_open, "update_switches"), true);
    _commit_switches(moved);
}

std::vector<TerminalTarget> LSGrid::preview_switches(
    const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & has_changed,
    const Eigen::Ref<const Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> > & new_open) const
{
    const MovedTopologies moved = _move_switches(_switch_positions(has_changed, new_open, "preview_switches"), false);
    // by element: a branch between two of these substations is met twice
    std::map<TerminalKey, ElementTarget> targets;
    for(const auto & el : moved){
        for(const Terminal & term : el.second.terminals()){
            const ElementTarget target = _element_target(term.kind, term.el_id, &moved);
            targets.emplace(_terminal_key(target.kind, target.el_id), target);
        }
    }
    std::vector<TerminalTarget> res;
    for(auto & el : targets){
        ElementTarget & target = el.second;
        _apply_branch_rules(target);
        const auto add = [&](TerminalKind kind, GridModelBusId bus){
            const bool off = bus.cast_int() == GenericContainer::_deactivated_bus_id;
            int sub_id = _terminal_state(kind, target.el_id).sub_id;
            if(sub_id < 0 && !off) sub_id = substations_.sub_id_of_bus(bus.cast_int());
            res.push_back(TerminalTarget{kind, target.el_id, sub_id, substations_.gridmodel_to_local(bus).cast_int()});
        };
        add(target.kind, target.bus1);
        if(is_branch_end(target.kind)) add(other_branch_end(target.kind), target.bus2);
    }
    return res;
}

std::pair<LSGrid::SwitchArray, LSGrid::SwitchArray> LSGrid::switches_from_buses(
    const std::vector<TerminalTarget> & targets, const std::vector<int> & sub_ids, const std::vector<bool> & operable) const
{
    _require_detailed_topology("switches_from_buses");
    const int nb_sw = substations_.nb_switches();
    if(!operable.empty() && operable.size() != static_cast<std::size_t>(nb_sw)){
        std::ostringstream exc_;
        exc_ << "LSGrid::switches_from_buses: 'operable' has " << operable.size() << " entries, it needs one per switch ("
             << nb_sw << "), or none.";
        throw std::runtime_error(exc_.str());
    }
    std::set<int> subs;
    for(const int sub_id : sub_ids){
        if(sub_id < 0 || sub_id >= substations_.nb_sub()){
            std::ostringstream exc_;
            exc_ << "LSGrid::switches_from_buses: substation " << sub_id << " does not exist.";
            throw std::out_of_range(exc_.str());
        }
        subs.insert(sub_id);
    }
    std::map<TerminalKey, int> asked;
    for(const TerminalTarget & target : targets){
        std::ostringstream exc_;
        exc_ << "LSGrid::switches_from_buses: " << terminal_kind_name(target.kind) << " " << target.el_id;
        if(!is_element_terminal(target.kind)){
            exc_ << ": only the elements are put on a bus.";
            throw std::runtime_error(exc_.str());
        }
        if(target.el_id < 0 || target.el_id >= _nb_of(target.kind)){
            exc_ << " does not exist.";
            throw std::out_of_range(exc_.str());
        }
        const TerminalState term = _terminal_state(target.kind, target.el_id);
        if(term.node < 0){
            exc_ << " stands on no node: no switch can move it.";
            throw std::runtime_error(exc_.str());
        }
        if(target.local_bus != -1 && (target.local_bus < 1 || target.local_bus > substations_.nmax_busbar_per_sub())){
            exc_ << " cannot be on bus " << target.local_bus << ": it is -1 (disconnected), or from 1 to "
                 << substations_.nmax_busbar_per_sub() << ".";
            throw std::runtime_error(exc_.str());
        }
        if(asked.emplace(_terminal_key(target.kind, target.el_id), target.local_bus).first->second != target.local_bus){
            exc_ << " is asked on two buses.";
            throw std::runtime_error(exc_.str());
        }
        subs.insert(term.sub_id);
    }

    std::pair<SwitchArray, SwitchArray> res(SwitchArray::Constant(nb_sw, false), SwitchArray::Constant(nb_sw, false));
    for(int sub_id = 0; sub_id < substations_.nb_sub(); ++sub_id){
        const std::vector<bool> & now = substations_.topology(sub_id).sw_open();
        std::copy(now.begin(), now.end(), res.second.data() + substations_.first_switch(sub_id));
    }
    for(const int sub_id : subs){
        const SubstationTopology & topo = substations_.topology(sub_id);
        if(topo.nb_nodes() == 0){
            std::ostringstream exc_;
            exc_ << "LSGrid::switches_from_buses: substation " << sub_id << " has no switches.";
            throw std::runtime_error(exc_.str());
        }
        std::vector<int> wanted;
        wanted.reserve(topo.terminals().size());
        for(const Terminal & term : topo.terminals()){
            const auto it = asked.find(_terminal_key(term.kind, term.el_id));
            wanted.push_back(it != asked.end() ? it->second :
                             substations_.gridmodel_to_local(_end_target(term.kind, term.el_id, nullptr)).cast_int());
        }
        // the switches of a substation are numbered one after the other
        const int first = substations_.first_switch(sub_id);
        std::vector<bool> can_move;
        if(!operable.empty()) can_move.assign(operable.begin() + first, operable.begin() + first + topo.nb_switches());
        const std::vector<bool> open = find_switch_positions(topo, wanted, can_move, sub_id);
        for(int local_id = 0; local_id < topo.nb_switches(); ++local_id){
            if(topo.sw_kind(local_id) == SwitchKind::INTERNAL_CONNECTION) continue;
            const bool to_open = open[static_cast<std::size_t>(local_id)];
            res.first(first + local_id) = !topo.follows_switches() || to_open != topo.is_open(local_id);
            res.second(first + local_id) = to_open;
        }
    }
    return res;
}

// for FDPF (implementation of the alg 2 method FDBX (FDXB will follow)  // TODO FDPF
void LSGrid::fillBp_Bpp(Eigen::SparseMatrix<real_type> & Bp, 
                           Eigen::SparseMatrix<real_type> & Bpp, 
                           FDPFMethod xb_or_bx) const
{
    // clear the matrices
    const int nb_bus_solver = static_cast<int>(ac_cache_.id_solver_to_me.size());
    Bp = Eigen::SparseMatrix<real_type>(nb_bus_solver, nb_bus_solver);
    Bpp = Eigen::SparseMatrix<real_type>(nb_bus_solver, nb_bus_solver);

    // init the Bp and Bpp matrices for Fast Decoupled Powerflow  (TODO FDPF: optim when it's NOT needed just like for Ybus)
    std::vector<Eigen::Triplet<real_type> > tripletList_Bp;
    std::vector<Eigen::Triplet<real_type> > tripletList_Bpp;
    tripletList_Bp.reserve(substations_.nb_bus() + 4 * powerlines_.nb() + 4 * trafos_.nb() + shunts_.nb());
    tripletList_Bpp.reserve(substations_.nb_bus() + 4 * powerlines_.nb() + 4 * trafos_.nb() + shunts_.nb());
    // run through the grid and get the parameters to fill them
    for(const GenericContainer * container : _all_containers()){
        container->fillBp_Bpp(tripletList_Bp, tripletList_Bpp, ac_cache_.id_me_to_solver, sn_mva_, xb_or_bx);
    }
    // now make the matrices effectively
    Bp.setFromTriplets(tripletList_Bp.begin(), tripletList_Bp.end());
    Bp.makeCompressed();
    Bpp.setFromTriplets(tripletList_Bpp.begin(), tripletList_Bpp.end());
    Bpp.makeCompressed();
}


void LSGrid::fillBf_for_PTDF(Eigen::SparseMatrix<real_type> & Bf, bool transpose) const
{
    const int nb_bus_solver = static_cast<int>(dc_cache_.id_solver_to_me.size());
    // TODO DEBUG MODE
    if(nb_bus_solver == 0) throw std::runtime_error("LSGrid::fillBf_for_PTDF: it appears no DC powerflow has run on your grid.");
    
    if(transpose){
        Bf = Eigen::SparseMatrix<real_type>(nb_bus_solver, powerlines_.nb() + trafos_.nb());
    }else{
        Bf = Eigen::SparseMatrix<real_type>(powerlines_.nb() + trafos_.nb(), nb_bus_solver);
    }
    std::vector<Eigen::Triplet<real_type> > tripletList;
    tripletList.reserve(substations_.nb_bus() + 2 * powerlines_.nb() + 2 * trafos_.nb());
    
    for(const GenericContainer * container : _all_containers()){
        container->fillBf_for_PTDF(tripletList, dc_cache_.id_me_to_solver, sn_mva_, powerlines_.nb(), transpose);
    }

    Bf.setFromTriplets(tripletList.begin(), tripletList.end());
    Bf.makeCompressed();
}

real_type LSGrid::_lost_setpoints_mw(const std::vector<bool> & bus_in_main_cc) const{
    // what leaves the solved grid with the islanded buses, in generator convention and
    // from the SETPOINTS (the last results may be stale, or never computed): what a
    // one-sided element injects is exactly what `disconnect_if_not_in_main_component`
    // takes out below. An HVDC line keeps its in-main converter injecting, so only its
    // stranded converter(s) count (a rectifier stranded with its island takes a
    // consumption out of the balance, like a load); an SVC has no active power.
    const auto bus_lost = [&bus_in_main_cc](int bus_me){ return !bus_in_main_cc[bus_me]; };
    real_type lost = 0.;
    lost += slack_redistribution::sum_hvdc_station_setpoints_if(hvdc_lines_, bus_lost);
    lost += slack_redistribution::sum_setpoints_if(
        generators_, 1., bus_lost, [this](int el_id){ return generators_.get_target_p()(el_id); });
    lost += slack_redistribution::sum_setpoints_if(
        sgens_, 1., bus_lost, [this](int el_id){ return sgens_.get_target_p()(el_id); });
    lost += slack_redistribution::sum_setpoints_if(
        loads_, -1., bus_lost, [this](int el_id){ return loads_.get_target_p()(el_id); });
    lost += slack_redistribution::sum_setpoints_if(
        storages_, -1., bus_lost, [this](int el_id){ return storages_.get_target_p()(el_id); });
    lost += slack_redistribution::sum_setpoints_if(
        shunts_, -1., bus_lost, [this](int el_id){ return shunts_.get_target_p()(el_id); });
    return lost;
}

slack_redistribution::Report LSGrid::prebalance_active_power(real_type mismatch_mw){
    using slack_redistribution::Participant;
    using slack_redistribution::UnitKind;
    using slack_redistribution::injection_sign;
    const auto keep_all = [](int){ return true; };
    const auto none_off = [](int){ return false; };
    // every unit that can join, family by family in a fixed order (the result is deterministic)
    std::vector<Participant> units;
    slack_redistribution::append_participants(
        generators_, UnitKind::GENERATOR, injection_sign(UnitKind::GENERATOR), keep_all, none_off,
        [this](int el_id){ return generators_.get_target_p()(el_id); }, units);
    slack_redistribution::append_participants(
        storages_, UnitKind::STORAGE, injection_sign(UnitKind::STORAGE), keep_all, none_off,
        [this](int el_id){ return storages_.get_target_p()(el_id); }, units);
    slack_redistribution::append_participants(
        loads_, UnitKind::LOAD, injection_sign(UnitKind::LOAD), keep_all, none_off,
        [this](int el_id){ return loads_.get_target_p()(el_id); }, units);
    slack_redistribution::append_participants(
        sgens_, UnitKind::SGEN, injection_sign(UnitKind::SGEN), keep_all, none_off,
        [this](int el_id){ return sgens_.get_target_p()(el_id); }, units);

    std::vector<real_type> new_inj;
    std::vector<char> saturated;
    const slack_redistribution::Report report = slack_redistribution::prebalance_active_power(
        units, mismatch_mw, slack_redistribution::default_eps_mw, new_inj, saturated);

    for(std::size_t k = 0; k < units.size(); ++k){
        if(std::abs(new_inj[k] - units[k].injection_mw) <= BaseConstants::_tol_equal_float) continue;
        const int el_id = units[k].el_id;
        const real_type target = injection_sign(units[k].kind) * new_inj[k];
        switch(units[k].kind){
            case UnitKind::GENERATOR: generators_.change_p_nothrow(el_id, target, algo_controler_); break;
            case UnitKind::STORAGE: storages_.change_p_nothrow(el_id, target, algo_controler_); break;
            case UnitKind::LOAD: loads_.change_p_nothrow(el_id, target, algo_controler_); break;
            case UnitKind::SGEN: sgens_.change_p_nothrow(el_id, target, algo_controler_); break;
        }
    }
    // a saturated unit is held at the bound it reached -- the upper one when the units had to
    // inject more -- until it is moved off it (SlackParticipation::hold / release_if_inside):
    // the set-points written above go straight to the containers, so they do not count as that
    // move. A held unit takes no share in the next Newton; the batch algorithms, which cannot
    // change a row's slack set, land on the same slack as this. The bounds are in generator
    // convention whatever the family, as `high` is.
    const bool high = mismatch_mw > 0.;
    for(std::size_t k = 0; k < units.size(); ++k){
        if(!saturated[k]) continue;
        const int el_id = units[k].el_id;
        switch(units[k].kind){
            case UnitKind::GENERATOR: generators_.hold_slack(el_id, high, algo_controler_); break;
            case UnitKind::STORAGE: storages_.hold_slack(el_id, high, algo_controler_); break;
            case UnitKind::LOAD: loads_.hold_slack(el_id, high, algo_controler_); break;
            case UnitKind::SGEN: sgens_.hold_slack(el_id, high, algo_controler_); break;
        }
    }
    return report;
}

void LSGrid::_append_active_power_unbalanced(const AlgorithmSelector & algo, std::vector<LimitViolation> & out) const{
    // the balance a batch row reports the same way (BaseBatchSweep::_record_row_balance)
    if(algo.get_error() != ErrorType::ActivePowerUnbalanced) return;
    out.push_back(active_power_unbalanced_violation(active_power_mismatch_mw_, max_active_power_mismatch_mw_));
}

std::vector<LimitViolation> LSGrid::get_physical_violations(bool ac, real_type tol_mva, real_type tol_vm_pu) const{
    const char * fun_name = "LSGrid::get_physical_violations";
    const SolverBusLayout & layout = ac ? static_cast<const SolverBusLayout &>(ac_cache_)
                                        : static_cast<const SolverBusLayout &>(dc_cache_);
    const AlgorithmSelector & algo = ac ? _algo : _dc_algo;
    if(layout.id_solver_to_me.size() == 0){
        std::ostringstream exc_;
        exc_ << fun_name << ": no " << (ac ? "AC" : "DC") << " powerflow has run on this grid yet.";
        throw std::runtime_error(exc_.str());
    }
    // (an ActivePowerUnbalanced solve converged: its voltages are a solution to check)
    if(algo.get_error() != ErrorType::NoError && algo.get_error() != ErrorType::ActivePowerUnbalanced){
        std::ostringstream exc_;
        exc_ << fun_name << ": the last " << (ac ? "AC" : "DC")
             << " powerflow did not converge, there is no solution to check.";
        throw std::runtime_error(exc_.str());
    }
    if(ac && !algo.fills_bus_mismatch()){
        std::ostringstream exc_;
        exc_ << fun_name << ": needs an algorithm that publishes its per-bus mismatch (that "
                "mismatch IS the reactive power the machines pinning each bus had to produce). "
                "Every built-in AC algorithm does; the active one (" << algo.get_name()
             << ") does not, so it is a plugin solver that has not opted in (see "
                "BaseAlgo::fills_bus_mismatch). Pick a built-in AC algorithm (change_algorithm).";
        throw std::runtime_error(exc_.str());
    }
    std::vector<LimitViolation> out;
    _append_active_power_unbalanced(algo, out);
    // nothing is masked and nothing is disconnected "for this row": the grid IS the row
    const std::vector<int> * no_mask = nullptr;
    // the outer loops' own triggers (detection mode, see outer_detect): what the grid's loops
    // would do after this solve -- a bus whose machines left their reactive range, a remote
    // controller at an unrealistic voltage (ReactiveLimits), the hvdc droop limits, the slack
    // left on a single slack bus, the idle standby SVCs whose automaton would switch them on
    {
        const CplxVect V = algo.get_V();
        const RealVect Va = algo.get_Va();
        const CplxVect mismatch = ac ? CplxVect(algo.get_bus_mismatch()) : CplxVect();
        const RealVect ctrl_q = ac ? algo.get_controller_q() : RealVect();
        OuterContext ctx;
        ctx.grid = this;
        ctx.V = &V;
        ctx.Va = &Va;
        ctx.bus_mismatch = ac ? &mismatch : nullptr;
        ctx.controller_q = &ctrl_q;
        // the one bus the solve left the balancing on, if there is one (-1 when several share it)
        ctx.slack_bus = unique_sharing_bus(_slack_sharing_buses(ac));
        ctx.slack_absorbed = ac ? algo.get_slack_absorbed() : 0.;
        ctx.tol_mw = tol_mva;
        ctx.tol_vm_pu = tol_vm_pu;
        ctx.vm_checks = ac;
        ctx.ac = ac;
        OuterRowView as_solved;
        as_solved.layout = &layout;
        as_solved.masked = no_mask;
        // at the targets the solve's own loops moved (DistributedSlack): a unit's reactive
        // limits follow its target P, and the solve held it within the ones at that P; and
        // the transformers at the taps they left them at
        std::vector<std::pair<int, std::array<cplx_type, 4> > > trafo_blocks;
        if(ac){
            OuterEndState end_state;
            algo.get_outer_end_state(end_state);
            as_solved.take_moved_targets(end_state.gen_target_p, end_state.storage_target_p,
                                         end_state.load_target_p, end_state.sgen_target_p);
            trafo_blocks = trafos_.moved_tap_blocks(trafos_.moved_taps(false, end_state.ratio_tap),
                                                    trafos_.moved_taps(true, end_state.phase_tap));
            if(!trafo_blocks.empty()) as_solved.moved_trafo_blocks = &trafo_blocks;
        }
        ctx.row = &as_solved;
        outer_detect(detection_loops(get_outer_loops()), ctx, out);
    }
    // the PQ -> PV release of the machines the caller froze at a reactive limit
    // (set_gen_can_be_pv): no OpenLoadFlow loop releases a unit loaded without voltage
    // control, so this one is a check of its own
    if(ac){
        gen_pv_release_check::GenPvReleasePlan release_plan;
        gen_pv_release_check::build_gen_pv_release_plan(*this, layout.id_me_to_solver, release_plan);
        if(!release_plan.empty()){
            gen_pv_release_check::check_gen_pv_release_violations(
                release_plan, algo.get_V(), tol_vm_pu, no_mask,
                [this](int gen_id){ return generators_.get_target_vm_pu(gen_id); },
                [](int){ return false; },
                [](const gen_pv_release_check::GenPvReleaseEntry & entry){ return entry.reg_bus_solver; }, out);
        }
    }
    gen_p_check::GenPPlan gen_plan;
    gen_p_check::build_gen_p_plan(*this, layout.id_me_to_solver, gen_plan);
    if(!gen_plan.empty()){
        gen_p_check::SlackShareInputs slack(algo.get_bus_mismatch(), layout.slack_weights, sn_mva_, ac);
        if(ac) slack.slack_absorbed = algo.get_slack_absorbed();
        else slack.dc_imbalance_mw = -dc_cache_.inj.sum() * sn_mva_;
        // the grid's own targets, generator convention (a storage unit's is in load convention)
        gen_p_check::check_gen_p_violations(
            gen_plan, slack, tol_mva, no_mask,
            [this](ViolationElementType el_type, int el_id){
                return (el_type == ViolationElementType::GENERATOR)
                       ? generators_.get_target_p()(el_id) : -storages_.get_target_p()(el_id); },
            [](ViolationElementType, int){ return false; },
            [](ViolationElementType, int){ return false; },
            out);
    }
    return out;
}

std::vector<LimitViolation> LSGrid::cap_slack_at_active_limits(int max_iter, real_type tol,
                                                               real_type tol_mw, int max_rounds){
    const char * fun_name = "LSGrid::cap_slack_at_active_limits";
    std::vector<LimitViolation> capped;
    for(int round = 0; round < max_rounds; ++round){
        // the slack units the last solve pushed past a limit
        std::vector<LimitViolation> over;
        for(const LimitViolation & v : get_physical_violations(true, tol_mw, 0.)){
            const bool unit = v.element_type == ViolationElementType::GENERATOR
                              || v.element_type == ViolationElementType::STORAGE;
            const bool active = v.violation_type == LimitViolationType::HIGH_P
                                || v.violation_type == LimitViolationType::LOW_P;
            if(unit && active) over.push_back(v);
        }
        if(over.empty()) break;

        const int nb_gen = generators_.nb();
        const int nb_sto = storages_.nb();
        std::vector<bool> gen_out(nb_gen, false), sto_out(nb_sto, false);
        for(const LimitViolation & v : over){
            if(v.element_type == ViolationElementType::GENERATOR) gen_out[v.element_id] = true;
            else sto_out[v.element_id] = true;
        }
        // OpenLoadFlow keeps every unit in the slack when all of them saturate
        int nb_left = 0;
        const std::vector<bool> & gen_status = generators_.get_status();
        for(int gen_id = 0; gen_id < nb_gen; ++gen_id)
            if(!gen_out[gen_id] && gen_status[gen_id] && generators_.is_slack(gen_id)
               && std::abs(generators_.get_slack_weight(gen_id)) >= BaseConstants::_tol_equal_float) ++nb_left;
        const std::vector<bool> & sto_status = storages_.get_status();
        for(int sto_id = 0; sto_id < nb_sto; ++sto_id)
            if(!sto_out[sto_id] && sto_status[sto_id] && storages_.is_slack(sto_id)
               && std::abs(storages_.get_slack_weight(sto_id)) >= BaseConstants::_tol_equal_float) ++nb_left;
        if(nb_left == 0) break;

        const CplxVect Vinit = get_V();
        // each one at the limit it crossed, held there (out of the Newton's share, still able to
        // join: the pre-pass moves it away from that limit, a set-point inside its range
        // releases it, see SlackParticipation::hold)
        for(const LimitViolation & v : over){
            const int el_id = v.element_id;
            const bool high = v.violation_type == LimitViolationType::HIGH_P;
            if(v.element_type == ViolationElementType::GENERATOR){
                change_p_gen(el_id, v.limit);
                generators_.hold_slack(el_id, high, algo_controler_);
            }else{
                // the record is in the generator convention, the container in the load one
                change_p_storage(el_id, -v.limit);
                storages_.hold_slack(el_id, high, algo_controler_);
            }
            capped.push_back(v);
        }
    
        const CplxVect V = ac_pf(Vinit, max_iter, tol);
        if(V.size() == 0){
            std::ostringstream exc_;
            exc_ << fun_name << ": the grid does not converge once " << capped.size()
                 << " unit(s) of the distributed slack are capped at their active limit.";
            throw std::runtime_error(exc_.str());
        }
    }
    return capped;
}

std::vector<LimitViolation> LSGrid::get_violations(real_type threshold, bool ac, real_type rel_tol) const{
    const char * fun_name = "LSGrid::get_violations";
    if(!(threshold > 0. && threshold <= 1.)){
        std::ostringstream exc_;
        exc_ << fun_name << ": the threshold should be a real number in the range ]0., 1.] (got "
             << threshold << ").";
        throw std::runtime_error(exc_.str());
    }
    batch_sweep_detail::check_violation_rel_tol(rel_tol, fun_name);
    const SolverBusLayout & layout = ac ? static_cast<const SolverBusLayout &>(ac_cache_)
                                        : static_cast<const SolverBusLayout &>(dc_cache_);
    const AlgorithmSelector & algo = ac ? _algo : _dc_algo;
    if(layout.id_solver_to_me.size() == 0){
        std::ostringstream exc_;
        exc_ << fun_name << ": no " << (ac ? "AC" : "DC") << " powerflow has run on this grid yet.";
        throw std::runtime_error(exc_.str());
    }
    std::vector<LimitViolation> out;
    // (an ActivePowerUnbalanced solve converged: its voltages are a solution to check, as
    // get_physical_violations does)
    if(algo.get_error() != ErrorType::NoError && algo.get_error() != ErrorType::ActivePowerUnbalanced){
        // the batch's own convention for a row that did not converge: one GRID entry naming
        // the cause, and for an unrealistic state the buses it rejected
        const OuterLoopStats stats = algo.get_outer_loop_stats();
        batch_sweep_detail::append_solver_failure_violations(
            algo.get_error(), &stats.unrealistic_voltages, substations_.get_bus_vn_kv(), substations_, out);
        return out;
    }
    _append_active_power_unbalanced(algo, out);
    // the grid IS the row: nothing masked, nothing disconnected "by the contingency"
    const std::vector<int> no_skip;
    const Eigen::Ref<const CplxVect> V = algo.get_V();
    batch_sweep_detail::check_bus_voltage_violations(
        V, layout.id_me_to_solver, substations_.get_bus_vmin_kv(), substations_.get_bus_vmax_kv(),
        substations_.get_bus_vn_kv(), substations_, threshold, rel_tol, nullptr, out);
    batch_sweep_detail::check_current_violations(
        powerlines_, ViolationElementType::LINE, V, layout.id_me_to_solver, substations_.get_bus_vn_kv(),
        ac, sn_mva_, powerlines_.get_limit_a1_ka(), powerlines_.get_limit_a2_ka(), threshold, rel_tol, no_skip, out);
    // the transformers at the taps the solve's outer loops left them at, where they moved
    std::vector<std::pair<int, std::array<cplx_type, 4> > > blocks;
    if(ac){
        OuterEndState end_state;
        algo.get_outer_end_state(end_state);
        blocks = trafos_.moved_tap_blocks(trafos_.moved_taps(false, end_state.ratio_tap),
                                          trafos_.moved_taps(true, end_state.phase_tap));
    }
    batch_sweep_detail::check_current_violations(
        trafos_, ViolationElementType::TRAFO, V, layout.id_me_to_solver, substations_.get_bus_vn_kv(),
        ac, sn_mva_, trafos_.get_limit_a1_ka(), trafos_.get_limit_a2_ka(), threshold, rel_tol, no_skip, out,
        nullptr, 0, blocks.empty() ? nullptr : &blocks);
    return out;
}

// TODO DC LINE: one side might be in the connected comp and not the other !
slack_redistribution::Report LSGrid::consider_only_main_component(bool prebalance){
    // the angle reference before anything is cut off, to tell the caller whether it moved (-1:
    // none chosen yet, or a bus that already left the grid: the rule's choice below)
    _ensure_bus_counts();
    const int nb_busbars = static_cast<int>(substations_.nb_bus());
    const bool ref_valid = angle_ref_bus_ >= 0 && angle_ref_bus_ < nb_busbars &&
                           substations_.is_bus_connected(GridModelBusId(angle_ref_bus_));
    const int ref_before = ref_valid ? angle_ref_bus_ : -1;

    // the components, the reference's numbered first: the main one is the largest, as
    // OpenLoadFlow's, whether the reference is in it or not (on a tie, the reference's)
    std::vector<int> conn_comp;
    const int main_cc_id = _bus_components(conn_comp, ref_before);
    std::vector<bool> bus_in_main_cc(static_cast<std::size_t>(nb_busbars), false);
    for(int bus_id = 0; bus_id < nb_busbars; ++bus_id){
        if(conn_comp[static_cast<std::size_t>(bus_id)] == main_cc_id) bus_in_main_cc[static_cast<std::size_t>(bus_id)] = true;
    }
    // what the islanding takes out, measured BEFORE anything is disconnected (see
    // _lost_setpoints_mw): shared on the units of the main component that can join at the
    // end, OLF-style, and reported either way (a few passes over the elements: nothing next to
    // the BFS)
    const real_type lost_mw = _lost_setpoints_mw(bus_in_main_cc);

    // the units that can join stranded outside the main component are deactivated below with
    // the rest of their island, and a disconnected unit takes no share (as OLF, which only
    // distributes on the main component). They keep whether they can join and their weight, so
    // that reconnecting one puts it back where it was. A main component where no unit can join
    // gets none: its solve leaves the balancing on the reference, as its active_power_mismatch.

    if(projection_keeps_main_component_){
        // where the next projection has to put things back, on top of what a previous clean-up
        // cut off and nobody put back since
        for(int bus_id = 0; bus_id < nb_busbars; ++bus_id){
            if(bus_in_main_cc[static_cast<std::size_t>(bus_id)] || !substations_.is_bus_connected(GridModelBusId(bus_id))) continue;
            cut_off_subs_.push_back(substations_.sub_id_of_bus(bus_id));
        }
        _hold_outside_main_component(bus_in_main_cc);
        std::sort(cut_off_subs_.begin(), cut_off_subs_.end());
        cut_off_subs_.erase(std::unique(cut_off_subs_.begin(), cut_off_subs_.end()), cut_off_subs_.end());
    }

    // disconnected elements not in main component
    // (svcs_ is in the list now; it used to be left out, which kept a bus whose only
    // element is an SVC in the solved system after its island was cut off)
    const std::vector<bool> droop_before = hvdc_lines_.get_droop_enabled();
    for(GenericContainer * container : _all_containers()){
        container->disconnect_if_not_in_main_component(bus_in_main_cc, substations_, algo_controler_);
    }
    if(projection_keeps_main_component_) _suspend_droops(droop_before);
    // and finally deal with the buses
    init_bus_status();
    _elements_moved();
    // a reference outside the main component (or none) is chosen there by the rule, the user's
    // choice forgotten (OpenLoadFlow falls back to its most meshed bus, among the highest
    // nominal voltage ones, when the slack bus it was named is not in the main component)
    if(ref_before < 0 || !bus_in_main_cc[static_cast<std::size_t>(ref_before)]){
        const int bus = _angle_ref_rule(&bus_in_main_cc);
        if(bus < 0){
            throw std::runtime_error("LSGrid::consider_only_main_component: no bus of the main component "
                                     "is connected, there is no angle reference to choose.");
        }
        _displace_angle_ref(bus);
        algo_controler_.tell_slack_participate_changed();
    }

    // the lost power is shared on the units of the main component that can join (the
    // stranded ones are off by now), with their bounds
    slack_redistribution::Report report;
    if(prebalance && std::abs(lost_mw) > slack_redistribution::default_eps_mw){
        report = prebalance_active_power(lost_mw);
    }
    report.mismatch_mw = lost_mw;
    report.angle_ref_bus = angle_ref_bus_;
    report.angle_ref_moved = angle_ref_bus_ != ref_before;
    return report;
}

} // namespace ls2g
