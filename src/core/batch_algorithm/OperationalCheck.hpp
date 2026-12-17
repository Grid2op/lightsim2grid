// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LS2G_OPERATIONAL_CHECK_H
#define LS2G_OPERATIONAL_CHECK_H

// The OPERATIONAL limit checks of a solved voltage vector: bus voltages against their
// [vmin, vmax], branch currents (both sides) against their thermal limits. Shared by
// the batch algorithms (`compute_limit_violations`, one call per row and one for the
// base case) and by LSGrid::get_violations (the grid's own last solve). Moved here
// verbatim from BaseBatchSweep.hpp so that LSGrid.cpp can use them without the batch
// template; the namespace is kept for the existing callers.

// isnan / isfinite / sqrt: the C header, not <cmath>. These are used unqualified below
// (isnan(...), not std::isnan(...)), and only math.h guarantees them in the global
// namespace across compilers -- cmath only guarantees std::isnan / std::isfinite.
#include <array>
#include <limits>
#include <utility>
#include <math.h>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "BaseConstants.hpp"
#include "SubstationContainer.hpp"
#include "TaggedIdVec.hpp"
#include "Utils.hpp"
#include "LimitViolation.hpp"
#include "powerflow_algorithm/outer_loop/OuterLoopDriver.hpp"
#include "element_container/BranchContainer.hpp"

namespace ls2g {

// a row's own placement of one branch (see BaseBatchSolverSynch::_row_branch_overrides_),
// read by check_current_violations
struct BranchBusOverride {
    int branch_id;   // gridmodel numbering, lines then trafos
    int from_me;     // the row's bus of side 1 (gridmodel id), when connected
    int to_me;       // ... of side 2
    bool connected;
};

// a row's own parameters of one branch (ScenarioSweep set_line_parameters /
// set_trafo_parameters, see BaseBatchSolverSynch::_row_branch_models_): the pi model it
// has in that row, read in place of the container's coefficients
struct BranchRowModel {
    int branch_id;   // gridmodel numbering, lines then trafos
    BranchPiModel model;
};

/**
 * Walks one row's branch models (sorted by branch id, or null) alongside a loop over the
 * elements of one container, by increasing element id: `at(el_id)` is that element's model
 * in the row, or null where it keeps the container's coefficients. `lag_id` is the offset of
 * the container's ids in the branch numbering (0 for lines, n_line for trafos).
 */
class BranchRowModelCursor {
    public:
        BranchRowModelCursor(const std::vector<BranchRowModel> * models, size_t lag_id):
            models_(models != nullptr && !models->empty() ? models : nullptr),
            lag_id_(lag_id) {}

        const BranchPiModel * at(size_t el_id) {
            if(models_ == nullptr) return nullptr;
            const int id = static_cast<int>(el_id + lag_id_);
            while(next_ < models_->size() && (*models_)[next_].branch_id < id) ++next_;
            if(next_ < models_->size() && (*models_)[next_].branch_id == id) return &(*models_)[next_].model;
            return nullptr;
        }

    private:
        const std::vector<BranchRowModel> * models_;
        size_t lag_id_;
        size_t next_ = 0;
};

namespace batch_sweep_detail {

// `violation_rel_tol` must be a finite number in [0, 1[ (1 would make low_eff * (1 -
// rel_tol) zero: no LOW_VOLTAGE could ever be reported)
inline void check_violation_rel_tol(real_type rel_tol, const char * fun_name){
    if(!(rel_tol >= 0. && rel_tol < 1.)){
        std::ostringstream exc_;
        exc_ << fun_name << ": the relative tolerance should be a real number in the range "
                "[0., 1.[ (got " << rel_tol << ").";
        throw std::runtime_error(exc_.str());
    }
}

// Each threshold is ViolationIncreaseThresholds::report_all() or a non negative number
// (+infinity allowed), and the two of a kind are report_all() together: the margin is the
// smaller of the two, so one left at report_all() would silently disable the other.
inline void check_violation_increase_thresholds(const ViolationIncreaseThresholds & t, const char * fun_name){
    const real_type report_all = ViolationIncreaseThresholds::report_all();
    auto check_pair = [fun_name, report_all](const char * name, real_type prop, real_type abs){
        auto check_one = [fun_name, report_all, name](const char * kind, real_type val){
            if(val >= 0. || val == report_all) return;
            std::ostringstream exc_;
            exc_ << fun_name << ": `" << name << kind << "` should be a number >= 0. (infinity "
                    "allowed), or -infinity to report every violation (got " << val << ").";
            throw std::runtime_error(exc_.str());
        };
        check_one("_prop", prop);
        check_one("_abs", abs);
        if((prop == report_all) != (abs == report_all)){
            std::ostringstream exc_;
            exc_ << fun_name << ": `" << name << "_prop` and `" << name << "_abs` go together, and "
                    "only one of them was given. The smaller of the two margins is used, and the "
                    "default (-infinity) reports every violation: pass +infinity for the one "
                    "you do not want to use.";
            throw std::runtime_error(exc_.str());
        }
    };
    check_pair("flow", t.flow_prop, t.flow_abs);
    check_pair("high_voltage", t.high_voltage_prop, t.high_voltage_abs);
    check_pair("low_voltage", t.low_voltage_prop, t.low_voltage_abs);
}

// appends BUS limit violations for a single, already-solved voltage vector `V` (solver
// numbering). `masked_solver_ids` is nullptr for the base ("n") case; in "handle
// disconnected grid" mode it is this contingency's masked solver-bus-id list -- those
// buses are forced to V=0 post-solve and must never be checked. `subs` resolves the
// violating bus's substation name. `threshold` (in ]0., 1.]) tightens both checks; 1.
// is the "report beyond the configured limit" default. `rel_tol` (>= 0, see
// DEFAULT_VIOLATION_REL_TOL) is the margin a value must clear on top of that, relative to
// the effective limit: LOW when v < low_eff * (1 - rel_tol), HIGH when v > high_eff *
// (1 + rel_tol), so a bus held exactly on its limit is never reported whatever the last
// bit of the solve (0: strictly beyond). Moved verbatim (as a free
// function, `inline` so it can live in this header without an ODR violation) from the
// pre-refactor ContingencyAnalysis.cpp's anonymous namespace.
inline void check_bus_voltage_violations(
    const Eigen::Ref<const CplxVect> & V,
    const SolverBusIdVect & id_me_to_solver,
    const Eigen::Ref<const RealVect> & bus_vmin_kv,
    const Eigen::Ref<const RealVect> & bus_vmax_kv,
    const Eigen::Ref<const RealVect> & bus_vn_kv,
    const SubstationContainer & subs,
    real_type threshold,
    real_type rel_tol,
    const std::vector<int> * masked_solver_ids,
    std::vector<LimitViolation> & out)
{
    const Eigen::Index nb_bus = bus_vmin_kv.size();
    if(nb_bus == 0) return;  // voltage limits never configured on this grid

    const std::vector<std::string> & sub_names = subs.get_sub_names();  // empty if never set

    std::vector<bool> is_masked;
    if(masked_solver_ids != nullptr && !masked_solver_ids->empty()){
        is_masked.assign(static_cast<size_t>(V.size()), false);
        for(int b : *masked_solver_ids){
            if(b >= 0 && static_cast<size_t>(b) < is_masked.size()) is_masked[static_cast<size_t>(b)] = true;
        }
    }

    for(Eigen::Index grid_id = 0; grid_id < nb_bus; ++grid_id){
        const real_type vmin = bus_vmin_kv(grid_id);
        const real_type vmax = bus_vmax_kv(grid_id);
        if(isnan(vmin) && isnan(vmax)) continue;  // no limit configured for this specific bus

        const int solver_id = id_me_to_solver(static_cast<int>(grid_id)).cast_int();
        if(solver_id == BaseConstants::_deactivated_bus_id) continue;
        if(!is_masked.empty() && is_masked[static_cast<size_t>(solver_id)]) continue;

        const real_type vm_kv = std::abs(V(solver_id)) * bus_vn_kv(grid_id);
        const bool has_min = !isnan(vmin);
        const bool has_max = !isnan(vmax);

        const real_type vnom = bus_vn_kv(grid_id);
        real_type anchor = vnom;
        if(has_min && (anchor < vmin)) anchor = vmin;
        if(has_max && (anchor > vmax)) anchor = vmax;
        const real_type shrink = 1. - threshold;
        const real_type low_eff = vmin + shrink * (anchor - vmin);
        const real_type high_eff = vmax - shrink * (vmax - anchor);

        if(has_min && has_max && low_eff > high_eff){
            std::ostringstream exc_;
            exc_ << "ContingencyAnalysis: bus " << grid_id << " has inconsistent voltage "
                    "limits: its effective minimum (" << low_eff << " kV, from vmin = "
                 << vmin << " kV) is above its effective maximum (" << high_eff
                 << " kV, from vmax = " << vmax << " kV) at violation_threshold = "
                 << threshold << ". Check the vmin_kv / vmax_kv passed to "
                    "LSGrid::set_bus_voltage_limits (they must satisfy vmin <= vmax, and "
                    "should bracket the bus nominal voltage of " << vnom << " kV).";
            throw std::runtime_error(exc_.str());
        }

        if(has_min && vm_kv < low_eff * (1. - rel_tol)){
            const int sub_id = subs.sub_id_of_bus(static_cast<int>(grid_id));
            const std::string sub_name = static_cast<size_t>(sub_id) < sub_names.size() ? sub_names[sub_id] : std::string();
            out.push_back(LimitViolation{ViolationElementType::BUS, static_cast<int>(grid_id), 0,
                                          LimitViolationType::LOW_VOLTAGE, vm_kv, vmin, sub_name});
        } else if(has_max && vm_kv > high_eff * (1. + rel_tol)){
            const int sub_id = subs.sub_id_of_bus(static_cast<int>(grid_id));
            const std::string sub_name = static_cast<size_t>(sub_id) < sub_names.size() ? sub_names[sub_id] : std::string();
            out.push_back(LimitViolation{ViolationElementType::BUS, static_cast<int>(grid_id), 0,
                                          LimitViolationType::HIGH_VOLTAGE, vm_kv, vmax, sub_name});
        }
    }
}

// appends CURRENT limit violations (both sides) for a single, already-solved voltage
// vector `V` (solver numbering), for every element of `structure_data` (LineContainer
// or TrafoContainer). `skip_ids` are the LOCAL (own-type) element ids disconnected BY
// THIS CONTINGENCY. A side is reported when amps > threshold * limit * (1 + rel_tol), see
// check_bus_voltage_violations. Moved verbatim from the pre-refactor
// ContingencyAnalysis.cpp's anonymous namespace.
template<class T>
inline void check_current_violations(
    const T & structure_data,
    ViolationElementType el_type,
    const Eigen::Ref<const CplxVect> & V,
    const SolverBusIdVect & id_me_to_solver,
    const Eigen::Ref<const RealVect> & bus_vn_kv,
    bool ac_solver_used,
    real_type sn_mva,
    const Eigen::Ref<const RealVect> & limit1,
    const Eigen::Ref<const RealVect> & limit2,
    real_type threshold,
    real_type rel_tol,
    const std::vector<int> & skip_ids,
    std::vector<LimitViolation> & out,
    // the row's own placement of some branches (see BaseBatchSolverSynch::
    // _row_branch_overrides_), sorted by branch id, and the offset of this container's
    // ids in that numbering (0 for lines, n_line for trafos); nullptr for none
    const std::vector<BranchBusOverride> * overrides = nullptr,
    size_t lag_id = 0,
    // the pi block of the elements whose taps an outer loop moved (a transformer's, in this
    // container's ids, sorted): its current is the one at those taps; nullptr for none
    const std::vector<std::pair<int, std::array<cplx_type, 4> > > * blocks = nullptr,
    // the row's own parameters of some branches (see BranchRowModel), sorted by branch
    // id, in the same numbering as `overrides`; nullptr for none
    const std::vector<BranchRowModel> * models = nullptr)
{
    if(limit1.size() == 0 && limit2.size() == 0) return;  // thermal limits never configured
    BranchRowModelCursor row_models(models, lag_id);

    const auto & el_status = structure_data.get_status_global();
    const auto & status1 = structure_data.get_status_side_1();
    const auto & status2 = structure_data.get_status_side_2();
    const GlobalBusIdVect & bus_from = structure_data.get_bus_id_side_1();
    const GlobalBusIdVect & bus_to = structure_data.get_bus_id_side_2();
    const std::vector<std::string> & el_names = structure_data.get_names();  // empty if never set

    Eigen::Ref<const CplxVect> yac_eff_11 = structure_data.yac_eff_11();
    Eigen::Ref<const CplxVect> yac_eff_12 = structure_data.yac_eff_12();
    Eigen::Ref<const CplxVect> yac_eff_21 = structure_data.yac_eff_21();
    Eigen::Ref<const CplxVect> yac_eff_22 = structure_data.yac_eff_22();
    Eigen::Ref<const CplxVect> yac_raw_11 = structure_data.yac_11();
    Eigen::Ref<const CplxVect> yac_raw_12 = structure_data.yac_12();
    Eigen::Ref<const CplxVect> yac_raw_21 = structure_data.yac_21();
    Eigen::Ref<const CplxVect> yac_raw_22 = structure_data.yac_22();
    Eigen::Ref<const RealVect> ydc_11 = structure_data.ydc_11();
    Eigen::Ref<const RealVect> ydc_12 = structure_data.ydc_12();
    Eigen::Ref<const RealVect> ydc_21 = structure_data.ydc_21();
    Eigen::Ref<const RealVect> ydc_22 = structure_data.ydc_22();
    Eigen::Ref<const RealVect> dc_x_tau_shift = structure_data.dc_x_tau_shift();
    const bool has_tau_shift = dc_x_tau_shift.size() > 0;  // trafo only, empty for lines

    const size_t nb_el = structure_data.nb();
    const real_type sqrt_3 = sqrt(3.);

    std::vector<bool> skip;
    if(!skip_ids.empty()){
        skip.assign(nb_el, false);
        for(int id : skip_ids){
            if(id >= 0 && static_cast<size_t>(id) < nb_el) skip[static_cast<size_t>(id)] = true;
        }
    }

    size_t next_block = 0;
    size_t next_override = 0;
    if(overrides != nullptr){
        while(next_override < overrides->size() && (*overrides)[next_override].branch_id < static_cast<int>(lag_id)) ++next_override;
    }
    for(size_t el_id = 0; el_id < nb_el; ++el_id){
        bool on = el_status[el_id];
        bool s1 = status1[el_id];
        bool s2 = status2[el_id];
        int bus_from_me = BaseConstants::_deactivated_bus_id;
        int bus_to_me = BaseConstants::_deactivated_bus_id;
        bool own_placement = false;
        if(overrides != nullptr && next_override < overrides->size() &&
           (*overrides)[next_override].branch_id == static_cast<int>(el_id + lag_id)){
            const BranchBusOverride & ov = (*overrides)[next_override];
            ++next_override;
            on = ov.connected;
            if(on){ s1 = true; s2 = true; bus_from_me = ov.from_me; bus_to_me = ov.to_me; own_placement = true; }
        }
        if(!on) continue;
        if(!skip.empty() && skip[el_id]) continue;

        const Eigen::Index el_idx = static_cast<Eigen::Index>(el_id);
        const bool has_lim1 = limit1.size() > 0 && !isnan(limit1(el_idx));
        const bool has_lim2 = limit2.size() > 0 && !isnan(limit2(el_idx));
        if(!has_lim1 && !has_lim2) continue;

        int solver_from = BaseConstants::_deactivated_bus_id;
        int solver_to = BaseConstants::_deactivated_bus_id;
        if(s1){
            if(!own_placement) bus_from_me = bus_from(static_cast<int>(el_id)).cast_int();
            solver_from = id_me_to_solver(bus_from_me).cast_int();
            if(solver_from == BaseConstants::_deactivated_bus_id) continue;
        }
        if(s2){
            if(!own_placement) bus_to_me = bus_to(static_cast<int>(el_id)).cast_int();
            solver_to = id_me_to_solver(bus_to_me).cast_int();
            if(solver_to == BaseConstants::_deactivated_bus_id) continue;
        }

        const cplx_type Efrom = s1 ? V(solver_from) : cplx_type(0., 0.);
        const cplx_type Eto = s2 ? V(solver_to) : cplx_type(0., 0.);
        const real_type v_from_kv = s1 ? std::abs(Efrom) * bus_vn_kv(bus_from_me) : real_type(1.);
        const real_type v_to_kv = s2 ? std::abs(Eto) * bus_vn_kv(bus_to_me) : real_type(1.);

        // the row's own parameters of that branch, if it gives it some
        const BranchPiModel * model = row_models.at(el_id);
        real_type amps1 = 0.;
        real_type amps2 = 0.;
        if(ac_solver_used){
            // a branch the row placed itself has both ends closed: its raw block
            cplx_type y11 = own_placement ? yac_raw_11(el_idx) : yac_eff_11(el_idx);
            cplx_type y12 = own_placement ? yac_raw_12(el_idx) : yac_eff_12(el_idx);
            cplx_type y21 = own_placement ? yac_raw_21(el_idx) : yac_eff_21(el_idx);
            cplx_type y22 = own_placement ? yac_raw_22(el_idx) : yac_eff_22(el_idx);
            if(model != nullptr){
                // stamped as the container would with these parameters (both ends closed
                // for a branch the row placed)
                const std::array<cplx_type, 4> y = BranchContainer::kron_block(model->yac, true, s1, s2);
                y11 = y[0]; y12 = y[1]; y21 = y[2]; y22 = y[3];
            }
            // ... and a transformer at the taps the outer loops left it at
            if(blocks != nullptr && !own_placement){
                while(next_block < blocks->size() && (*blocks)[next_block].first < static_cast<int>(el_id)) ++next_block;
                if(next_block < blocks->size() && (*blocks)[next_block].first == static_cast<int>(el_id)){
                    const std::array<cplx_type, 4> & b = (*blocks)[next_block].second;
                    y11 = b[0]; y12 = b[1]; y21 = b[2]; y22 = b[3];
                }
            }
            const cplx_type I_from = std::conj(y11 * Efrom + y12 * Eto);
            const cplx_type S_from = Efrom * I_from;
            amps1 = std::abs(S_from) * sn_mva / (sqrt_3 * v_from_kv);

            const cplx_type I_to = std::conj(y22 * Eto + y21 * Efrom);
            const cplx_type S_to = Eto * I_to;
            amps2 = std::abs(S_to) * sn_mva / (sqrt_3 * v_to_kv);
        } else if(s1 && s2){
            const real_type theta_from = std::arg(Efrom);
            const real_type theta_to = std::arg(Eto);
            // the phase shift included: the model dc_pf publishes (see dc_branch_p_pu)
            real_type p_from, p_to;
            if(model != nullptr){
                dc_branch_p_pu(model->ydc[0], model->ydc[1], model->ydc[2], model->ydc[3],
                               model->dc_x_tau_shift, theta_from, theta_to, p_from, p_to);
            } else {
                dc_branch_p_pu(ydc_11(el_idx), ydc_12(el_idx), ydc_21(el_idx), ydc_22(el_idx),
                               has_tau_shift ? dc_x_tau_shift(el_idx) : real_type(0.),
                               theta_from, theta_to, p_from, p_to);
            }
            amps1 = std::abs(p_from) * sn_mva / (sqrt_3 * v_from_kv);
            amps2 = std::abs(p_to) * sn_mva / (sqrt_3 * v_to_kv);
        }

        // the name is copied only into a violation: one std::string per element
        // examined was a malloc per branch per row on a grid with long names
        if(has_lim1 && amps1 > threshold * limit1(el_idx) * (1. + rel_tol)){
            out.push_back(LimitViolation{el_type, static_cast<int>(el_id), 1,
                                          LimitViolationType::CURRENT, amps1, limit1(el_idx),
                                          el_id < el_names.size() ? el_names[el_id] : std::string()});
        }
        if(has_lim2 && amps2 > threshold * limit2(el_idx) * (1. + rel_tol)){
            out.push_back(LimitViolation{el_type, static_cast<int>(el_id), 2,
                                          LimitViolationType::CURRENT, amps2, limit2(el_idx),
                                          el_id < el_names.size() ? el_names[el_id] : std::string()});
        }
    }
}

// appends what a solve that ran and did not converge reports: one GRID entry naming the
// cause (violation_type_of_error of the algorithm's `error`), then, for an unrealistic state,
// one BUS UNREALISTIC_STATE entry per bus the realistic-voltage check rejected
// (`unrealistic`, null or empty when there is none to name), its voltage and the bound it
// crossed converted to kV of that bus. The GRID entry always comes first, and is the row's
// only GRID entry: a consumer that reads a row's status off it keeps working.
inline void append_solver_failure_violations(
    ErrorType error,
    const std::vector<UnrealisticVoltage> * unrealistic,
    const Eigen::Ref<const RealVect> & bus_vn_kv,
    const SubstationContainer & subs,
    std::vector<LimitViolation> & out)
{
    const LimitViolationType type = violation_type_of_error(error);
    const real_type nan = std::numeric_limits<real_type>::quiet_NaN();
    out.push_back(LimitViolation{ViolationElementType::GRID, -1, 0, type, nan, nan});
    if(type != LimitViolationType::UNREALISTIC_STATE || unrealistic == nullptr) return;
    const std::vector<std::string> & sub_names = subs.get_sub_names();  // empty if never set
    for(const UnrealisticVoltage & u : *unrealistic){
        if(u.bus_id < 0 || u.bus_id >= bus_vn_kv.size()) continue;
        const real_type vn = bus_vn_kv(u.bus_id);
        const int sub_id = subs.sub_id_of_bus(u.bus_id);
        const std::string sub_name = sub_id >= 0 && static_cast<size_t>(sub_id) < sub_names.size() ? sub_names[sub_id] : std::string();
        out.push_back(LimitViolation{ViolationElementType::BUS, u.bus_id, 0, LimitViolationType::UNREALISTIC_STATE,
                                     u.vm_pu * vn, u.limit_pu * vn, sub_name});
    }
}

}  // namespace batch_sweep_detail

}  // namespace ls2g

#endif  // LS2G_OPERATIONAL_CHECK_H
