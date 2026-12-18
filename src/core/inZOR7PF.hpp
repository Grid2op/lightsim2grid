// Copyright (c) 2020-2026, RTE (https://www.rte-france.com) and contributors
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.
//
// inZOR7PF: Adaptive AC power flow router and parallel N-1 numerical rescue.
// Reference: D. Novic, Technical Preprint, DOI: 10.5281/zenodo.25305139

#ifndef INZOR7PF_HPP
#define INZOR7PF_HPP

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "LSGrid.hpp"
#include "powerflow_algorithm/RefactorPolicies.hpp"
#include "powerflow_algorithm/ScalingPolicies.hpp"
#include "powerflow_algorithm/outer_loop/OuterRowView.hpp"

namespace ls2g {

struct inZOR7PFParams {
    // Warm-start & trajectory regime parameters
    double v_clip_lo = 0.757530;
    double v_clip_hi = 1.155736;
    double v_stress_thr = 0.886794;
    double tau_fast_pu = 1.575895;
    double tau_iid_pu = 0.369224;
    double w_prev = 1.241272;
    double w_nom = 0.631300;
    double w_flat = 1.135264;
    double alpha_blend = 0.285547;
    double beta_ema = 0.366164;
    int k_opt = 2;
    int iter_calm = 8;
    int fb_mode = 2;

    // Native lightsim2grid v1.3.2 solver & refactorization levers
    bool use_static_pivot = true;
    bool use_chord = true;
    int chord_min_bus = 30;
    int chord_iter_hi = 6;
    int every_n_val = 2;
    bool use_outer_dist = true;
    bool use_outer_resume = true;
    bool outer_use_chord = true;
    bool use_damped_rescue = true;
};

class inZOR7PFRouter {
public:
    inZOR7PFRouter(
        const CplxVect& V_nom,
        const inZOR7PFParams& params = inZOR7PFParams{},
        int max_iter = 15,
        real_type tol = 1e-6,
        real_type base_mva = 100.0,
        bool outer_mode = false,
        bool has_distributed_slack = true,
        bool has_discrete_outer = false
    )
        : p_(params),
          max_iter_(max_iter),
          tol_(tol),
          base_mva_(base_mva),
          inv_base_mva_(1.0 / (std::max)(static_cast<double>(base_mva), 1e-9)),
          outer_mode_(outer_mode),
          has_dist_slack_(has_distributed_slack),
          has_discrete_outer_(has_discrete_outer),
          n_bus_(static_cast<int>(V_nom.size())),
          V_flat_(CplxVect::Constant(V_nom.size(), cplx_type(1.0, 0.0))),
          V_nom_(V_nom),
          V_prev_(V_nom),
          V_ema_(V_nom),
          V_blend_buf_(V_nom.size()),
          V_hyb_buf_(V_nom.size())
    {
        compute_v_bounds(V_nom_, last_vmin2_, last_vmax2_);
        const double nom_lo = std::isfinite(last_vmin2_) ? std::sqrt(last_vmin2_) : 1.0;
        const double nom_hi = (last_vmax2_ > 0.0) ? std::sqrt(last_vmax2_) : 1.0;
        const double eff_lo = (std::min)(p_.v_clip_lo, 0.90 * nom_lo);
        const double eff_hi = (std::max)(p_.v_clip_hi, 1.06 * nom_hi);
        const double eff_stress = (std::min)(p_.v_stress_thr, 0.95 * nom_lo);
        v_clip_lo2_ = eff_lo * eff_lo;
        v_clip_hi2_ = eff_hi * eff_hi;
        v_stress_thr2_ = eff_stress * eff_stress;

        if (outer_mode_) {
#ifdef KLU_SOLVER_AVAILABLE
            if (p_.use_static_pivot) {
                primary_algo_ = (p_.use_outer_dist && has_dist_slack_)
                    ? "NROuterDist_KLUStaticPivot"
                    : "NROuter_KLUStaticPivot";
            } else {
                primary_algo_ = (p_.use_outer_dist && has_dist_slack_)
                    ? "NROuterDist_KLU"
                    : "NROuter_KLU";
            }
#else
            primary_algo_ = (p_.use_outer_dist && has_dist_slack_)
                ? "NROuterDist_SparseLU"
                : "NROuter_SparseLU";
#endif
            if (has_discrete_outer_) {
                // Discrete outer loops (OLTC / Shunt / PhaseControl):
                // tap jumps invalidate frozen Chord & OuterResumePoint; use damped AlwaysRefactor directly.
                chord_allowed_init_ = false;
                outer_resume_allowed_init_ = false;
                default_scaling_ = ScalingPolicyType::MaxVoltageChange;
            } else {
                chord_allowed_init_ = p_.use_chord && p_.outer_use_chord && (n_bus_ >= p_.chord_min_bus);
                outer_resume_allowed_init_ = p_.use_outer_resume;
                default_scaling_ = ScalingPolicyType::NoScaling;
            }
        } else {
#ifdef KLU_SOLVER_AVAILABLE
            primary_algo_ = p_.use_static_pivot ? "NR_KLUStaticPivot" : "NR_KLU";
#else
            primary_algo_ = "NR_SparseLU";
#endif
            chord_allowed_init_ = p_.use_chord && (n_bus_ >= p_.chord_min_bus);
            outer_resume_allowed_init_ = false;
            default_scaling_ = ScalingPolicyType::NoScaling;
        }
        chord_allowed_ = chord_allowed_init_;
        outer_resume_allowed_ = outer_resume_allowed_init_;
    }

    void reset() noexcept {
        V_prev_ = V_nom_;
        V_ema_ = V_nom_;
        outer_pt_.reset();
        chord_allowed_ = chord_allowed_init_;
        outer_resume_allowed_ = outer_resume_allowed_init_;
        chord_slow_streak_ = 0;
        chord_fail_streak_ = 0;
        outer_resume_fail_streak_ = 0;
        config_synced_ = false;
        calm_streak_ = 0;
        ema_r_pu_ = 0.0;
        n_seen_ = 0;
        last_iters_ = 0;
        last_used_fb_ = false;
        batch_total_iters_ = 0;
        batch_total_fb_ = 0;
        compute_v_bounds(V_nom_, last_vmin2_, last_vmax2_);
    }

    void set_v_flat(const CplxVect& V_flat) {
        if (static_cast<int>(V_flat.size()) == n_bus_) {
            V_flat_ = V_flat;
        }
    }

    void set_outer_resume_point(const std::shared_ptr<const OuterResumePoint>& pt) {
        outer_pt_ = pt;
    }

    std::shared_ptr<const OuterResumePoint> outer_resume_point() const {
        return outer_pt_;
    }

    void seed_from_grid(const LSGrid& gm) {
        if (outer_mode_ && p_.use_outer_resume) {
            outer_pt_ = gm.get_outer_resume_point();
        }
    }

    CplxVect solve_step(LSGrid& gm) {
        return solve_impl(gm, nullptr, nullptr);
    }

    CplxVect solve_step_mem(LSGrid& gm, const CplxVect& V_mem) {
        return solve_impl(gm, &V_mem, nullptr);
    }

    CplxVect solve_step_cold(LSGrid& gm, const CplxVect& V_cold) {
        return solve_impl(gm, nullptr, &V_cold);
    }

    CplxVect solve_step_full(LSGrid& gm, const CplxVect& V_mem, const CplxVect& V_cold) {
        const CplxVect* mem_ptr = (static_cast<int>(V_mem.size()) == n_bus_) ? &V_mem : nullptr;
        const CplxVect* cold_ptr = (static_cast<int>(V_cold.size()) == n_bus_) ? &V_cold : nullptr;
        return solve_impl(gm, mem_ptr, cold_ptr);
    }

    // Two-stage cold nominal initializer (ideal for large industrial outer-loop grids)
    static CplxVect solve_nominal_industrial(
        LSGrid& gm,
        const CplxVect& V_flat,
        int max_iter = 60,
        real_type tol = 1e-4,
        bool use_dist = true,
        bool use_static_pivot = true
    ) {
        const int nb = static_cast<int>(V_flat.size());
        CplxVect V_seed = V_flat;
        if (nb >= 500) {
            LSGrid gm_lf(gm);
            #ifdef KLU_SOLVER_AVAILABLE
            gm_lf.change_algorithm(use_static_pivot ? std::string("NR_KLUStaticPivot") : std::string("NR_KLU"));
#else
            (void)use_static_pivot;
            gm_lf.change_algorithm(std::string("NR_SparseLU"));
#endif
            CplxVect V_lf = gm_lf.ac_pf(V_flat, 25, tol);
            if (is_valid_V(V_lf, nb)) {
                V_seed = std::move(V_lf);
            }
        }
#ifdef KLU_SOLVER_AVAILABLE
        std::string algo = use_static_pivot
            ? (use_dist ? "NROuterDist_KLUStaticPivot" : "NROuter_KLUStaticPivot")
            : (use_dist ? "NROuterDist_KLU" : "NROuter_KLU");
#else
        std::string algo = use_dist ? "NROuterDist_SparseLU" : "NROuter_SparseLU";
#endif
        if (gm.get_algo_name() != algo) {
            gm.change_algorithm(algo);
        }
        auto dp = gm.get_outer_loop_driver_params();
        if (dp.max_outer_iterations < 60) {
            dp.max_outer_iterations = 60;
            gm.set_outer_loop_driver_params(dp);
        }
        AlgoConfig cfg = gm.get_ac_algo_config();
        if (cfg.int_params.size() >= 4) {
            cfg.int_params[0] = static_cast<int>(ScalingPolicyType::NoScaling);
            cfg.int_params[1] = static_cast<int>(RefactorPolicyType::AlwaysRefactor);
            gm.set_ac_algo_config(cfg);
        }
        CplxVect V_sol = gm.ac_pf(V_seed, max_iter, tol);
        if (!is_valid_V(V_sol, nb) && cfg.int_params.size() >= 4) {
            cfg.int_params[0] = static_cast<int>(ScalingPolicyType::MaxVoltageChange);
            gm.set_ac_algo_config(cfg);
            V_sol = gm.ac_pf(V_seed, max_iter, tol);
            cfg.int_params[0] = static_cast<int>(ScalingPolicyType::NoScaling);
            gm.set_ac_algo_config(cfg);
        }
        return V_sol;
    }

    const inZOR7PFParams& params() const noexcept { return p_; }
    const std::string& primary_algo() const noexcept { return primary_algo_; }
    bool outer_mode() const noexcept { return outer_mode_; }
    bool chord_allowed() const noexcept { return chord_allowed_; }
    int last_iters() const noexcept { return last_iters_; }
    bool last_used_fb() const noexcept { return last_used_fb_; }
    int n_seen() const noexcept { return n_seen_; }
    int calm_streak() const noexcept { return calm_streak_; }
    double ema_r_pu() const noexcept { return ema_r_pu_; }
    const CplxVect& V_prev() const noexcept { return V_prev_; }
    const CplxVect& V_ema() const noexcept { return V_ema_; }

private:
    static inline bool is_valid_V(const CplxVect& V, int n_bus) noexcept {
        if (static_cast<int>(V.size()) != n_bus) return false;
        const cplx_type* ptr = V.data();
        for (int i = 0; i < n_bus; ++i) {
            if (!std::isfinite(ptr[i].real()) || !std::isfinite(ptr[i].imag())) return false;
        }
        return true;
    }

    static inline void compute_v_bounds(const CplxVect& V, double& vmin2, double& vmax2) noexcept {
        const int n = static_cast<int>(V.size());
        const cplx_type* ptr = V.data();
        double lo = std::numeric_limits<double>::infinity();
        double hi = 0.0;
        for (int i = 0; i < n; ++i) {
            const double r = ptr[i].real();
            const double im = ptr[i].imag();
            const double m2 = r * r + im * im;
            if (m2 < lo) lo = m2;
            if (m2 > hi) hi = m2;
        }
        vmin2 = lo;
        vmax2 = hi;
    }

    inline std::pair<double, double> check_res_pu(LSGrid& gm, const CplxVect& V) const {
        const double inf = std::numeric_limits<double>::infinity();
        try {
            const CplxVect err = gm.check_solution(V, false);
            const int n = static_cast<int>(err.size());
            if (n == 0) return std::make_pair(inf, inf);
            const cplx_type* ptr = err.data();
            double max_mag2 = 0.0;
            double sum_dp = 0.0;
            for (int i = 0; i < n; ++i) {
                const double r = ptr[i].real();
                const double im = ptr[i].imag();
                if (!std::isfinite(r) || !std::isfinite(im)) return std::make_pair(inf, inf);
                const double m2 = r * r + im * im;
                if (m2 > max_mag2) max_mag2 = m2;
                sum_dp += std::abs(r);
            }
            return std::make_pair(
                std::sqrt(max_mag2) * inv_base_mva_,
                (sum_dp / static_cast<double>(n)) * inv_base_mva_
            );
        } catch (...) {
            return std::make_pair(inf, inf);
        }
    }

    inline void ensure_solver_and_policy(
        LSGrid& gm,
        RefactorPolicyType rpol,
        ScalingPolicyType scaling
    ) {
        if (gm.get_algo_name() != primary_algo_) {
            gm.change_algorithm(primary_algo_);
            config_synced_ = false;
        }
        if (!config_synced_ || active_rpol_ != rpol || active_scaling_ != scaling) {
            AlgoConfig cfg = gm.get_ac_algo_config();
            if (cfg.int_params.size() >= 4) {
                cfg.int_params[0] = static_cast<int>(scaling);
                cfg.int_params[1] = static_cast<int>(rpol);
                cfg.int_params[3] = p_.every_n_val;
                gm.set_ac_algo_config(cfg);
            }
            active_rpol_ = rpol;
            active_scaling_ = scaling;
            config_synced_ = true;
        }
    }

    inline RefactorPolicyType pick_fast_rpol() const noexcept {
        if (!chord_allowed_) {
            return RefactorPolicyType::AlwaysRefactor;
        }
        if (chord_slow_streak_ >= 2) {
            return RefactorPolicyType::EveryN;
        }
        return RefactorPolicyType::Chord;
    }

    inline void note_rpol_outcome(RefactorPolicyType used, int iters, bool ok) noexcept {
        if (used == RefactorPolicyType::Chord) {
            if (!ok) {
                chord_fail_streak_ += 1;
                chord_slow_streak_ += 1;
                if (chord_fail_streak_ >= 3) {
                    chord_allowed_ = false;
                }
            } else {
                chord_fail_streak_ = 0;
                if (iters > p_.chord_iter_hi) {
                    chord_slow_streak_ += 1;
                } else {
                    chord_slow_streak_ = 0;
                }
            }
        } else if (used == RefactorPolicyType::EveryN && ok && iters <= 3) {
            // Re-promote to Chord when trajectory returns to smooth regime
            chord_slow_streak_ = 0;
        }
    }

    static inline bool is_structural_error(ErrorType err) noexcept {
        return err == ErrorType::SingularMatrix
            || err == ErrorType::SolverAnalyze
            || err == ErrorType::SolverFactor
            || err == ErrorType::SolverReFactor;
    }

    CplxVect run_fallback(LSGrid& gm, const CplxVect* V_cold, const CplxVect& V_cand, int& fb_iters) {
        // Fast abort if initial AlwaysRefactor already hit structural singularity (islanded bus)
        const ErrorType init_err = gm.get_algo().get_error();
        if (!outer_mode_ && active_rpol_ == RefactorPolicyType::AlwaysRefactor && is_structural_error(init_err)) {
            fb_iters = 0;
            return CplxVect();
        }
        ensure_solver_and_policy(gm, RefactorPolicyType::AlwaysRefactor, ScalingPolicyType::NoScaling);
        fb_iters = 0;
        CplxVect V_sol;
        const CplxVect& V_f = (V_cold != nullptr) ? *V_cold : V_flat_;

        if (outer_mode_) {
            if (has_discrete_outer_) {
                // Already attempted AlwaysRefactor + MaxVoltageChange from V_cand; try V_nom then V_f directly
                ensure_solver_and_policy(gm, RefactorPolicyType::AlwaysRefactor, ScalingPolicyType::MaxVoltageChange);
                V_sol = gm.ac_pf(V_nom_, max_iter_, tol_);
                fb_iters += gm.get_algo().get_nb_iter();
                if (!is_valid_V(V_sol, n_bus_)) {
                    V_sol = gm.ac_pf(V_f, max_iter_, tol_);
                    fb_iters += gm.get_algo().get_nb_iter();
                }
                return V_sol;
            }
            // Tier 1 (outer): clean outer-loop start WITHOUT stale OuterResumePoint from V_cand
            V_sol = gm.ac_pf(V_cand, max_iter_, tol_);
            fb_iters += gm.get_algo().get_nb_iter();
            if (!is_valid_V(V_sol, n_bus_)) {
                V_sol = gm.ac_pf(V_nom_, max_iter_, tol_);
                fb_iters += gm.get_algo().get_nb_iter();
            }
            if (!is_valid_V(V_sol, n_bus_) && p_.use_damped_rescue) {
                ensure_solver_and_policy(gm, RefactorPolicyType::AlwaysRefactor, ScalingPolicyType::MaxVoltageChange);
                V_sol = gm.ac_pf(V_cand, max_iter_, tol_);
                fb_iters += gm.get_algo().get_nb_iter();
                if (!is_valid_V(V_sol, n_bus_)) {
                    V_sol = gm.ac_pf(V_f, max_iter_, tol_);
                    fb_iters += gm.get_algo().get_nb_iter();
                }
                // Tier 3 (industrial hard stress rescue): 2-stage loop-free seed -> damped outer solve
                if (!is_valid_V(V_sol, n_bus_) && n_bus_ >= 300) {
                    LSGrid gm_lf(gm);
                    #ifdef KLU_SOLVER_AVAILABLE
                    gm_lf.change_algorithm(p_.use_static_pivot ? std::string("NR_KLUStaticPivot") : std::string("NR_KLU"));
#else
                    gm_lf.change_algorithm(std::string("NR_SparseLU"));
#endif
                    CplxVect V_lf = gm_lf.ac_pf(V_cand, 25, tol_);
                    if (!is_valid_V(V_lf, n_bus_)) {
                        V_lf = gm_lf.ac_pf(V_f, 25, tol_);
                    }
                    if (is_valid_V(V_lf, n_bus_)) {
                        V_sol = gm.ac_pf(V_lf, max_iter_, tol_);
                        fb_iters += gm.get_algo().get_nb_iter();
                    }
                }
                // Tier 4 (coupled-slack fallback): if coupled NROuterDist failed completely,
                // try decoupled NROuter_KLUStaticPivot (and demote primary_algo_ after repeated failure)
                if (!is_valid_V(V_sol, n_bus_) && primary_algo_.find("NROuterDist") != std::string::npos) {
                    #ifdef KLU_SOLVER_AVAILABLE
                    const std::string dec_algo = p_.use_static_pivot ? "NROuter_KLUStaticPivot" : "NROuter_KLU";
#else
                    const std::string dec_algo = "NROuter_SparseLU";
#endif
                    gm.change_algorithm(dec_algo);
                    config_synced_ = false;
                    AlgoConfig cfg_d = gm.get_ac_algo_config();
                    if (cfg_d.int_params.size() >= 4) {
                        cfg_d.int_params[0] = static_cast<int>(ScalingPolicyType::NoScaling);
                        cfg_d.int_params[1] = static_cast<int>(RefactorPolicyType::AlwaysRefactor);
                        gm.set_ac_algo_config(cfg_d);
                    }
                    V_sol = gm.ac_pf(V_cand, max_iter_, tol_);
                    fb_iters += gm.get_algo().get_nb_iter();
                    if (is_valid_V(V_sol, n_bus_)) {
                        // Coupled formulation stalled on this grid; promote decoupled StaticPivot permanently
                        primary_algo_ = dec_algo;
                        config_synced_ = false;
                    } else {
                        // Restore primary_algo_ if decoupled also failed
                        gm.change_algorithm(primary_algo_);
                        config_synced_ = false;
                    }
                }
                ensure_solver_and_policy(gm, RefactorPolicyType::AlwaysRefactor, default_scaling_);
            }
            return V_sol;
        }

        // Loop-free fallback tiers: first verify with AlwaysRefactor on V_f (detects islanding immediately)
        if (p_.fb_mode == 2) {
            gm.prevent_cache_reuse();
            gm.deactivate_result_computation();
            const CplxVect V_dc = gm.dc_pf(V_flat_, max_iter_, tol_);
            gm.reactivate_result_computation();
            gm.prevent_cache_reuse();
            if (is_valid_V(V_dc, n_bus_)) {
                for (int i = 0; i < n_bus_; ++i) {
                    const double mag = std::abs(V_nom_[i]);
                    const double ang = std::arg(V_dc[i]);
                    V_hyb_buf_[i] = std::polar(mag, ang);
                }
                V_sol = gm.ac_pf(V_hyb_buf_, max_iter_, tol_);
                fb_iters += 1 + gm.get_algo().get_nb_iter();
            }
            if (!is_valid_V(V_sol, n_bus_) && !is_structural_error(gm.get_algo().get_error())) {
                V_sol = gm.ac_pf(V_f, max_iter_, tol_);
                fb_iters += gm.get_algo().get_nb_iter();
            }
            if (!is_valid_V(V_sol, n_bus_) && !is_structural_error(gm.get_algo().get_error())) {
                V_sol = gm.ac_pf(V_nom_, max_iter_, tol_);
                fb_iters += gm.get_algo().get_nb_iter();
            }
        } else if (p_.fb_mode == 0) {
            V_sol = gm.ac_pf(V_nom_, max_iter_, tol_);
            fb_iters += gm.get_algo().get_nb_iter();
            if (!is_valid_V(V_sol, n_bus_) && !is_structural_error(gm.get_algo().get_error())) {
                V_sol = gm.ac_pf(V_f, max_iter_, tol_);
                fb_iters += gm.get_algo().get_nb_iter();
            }
        } else {
            V_sol = gm.ac_pf(V_f, max_iter_, tol_);
            fb_iters += gm.get_algo().get_nb_iter();
        }

        // Tier-2 damped Newton rescue ONLY for genuine numerical non-convergence (never for islanded/singular grids!)
        const ErrorType fb_err = gm.get_algo().get_error();
        if (
            !is_valid_V(V_sol, n_bus_)
            && p_.use_damped_rescue
            && (fb_err == ErrorType::TooManyIterations || fb_err == ErrorType::InifiniteValue)
        ) {
            ensure_solver_and_policy(gm, RefactorPolicyType::AlwaysRefactor, ScalingPolicyType::MaxVoltageChange);
            V_sol = gm.ac_pf(V_f, (std::max)(max_iter_, 25), tol_);
            fb_iters += gm.get_algo().get_nb_iter();
            ensure_solver_and_policy(gm, RefactorPolicyType::AlwaysRefactor, ScalingPolicyType::NoScaling);
        }
        return V_sol;
    }

    void update_state(
        const LSGrid& gm,
        const CplxVect& V_sol,
        int iters,
        bool used_fb,
        bool has_r_obs,
        double r_obs_pu
    ) {
        n_seen_ += 1;
        if (has_r_obs) {
            const double r_c = (std::min)(r_obs_pu, 20.0);
            if (n_seen_ == 1) {
                ema_r_pu_ = r_c;
            } else {
                ema_r_pu_ = (1.0 - p_.beta_ema) * ema_r_pu_ + p_.beta_ema * r_c;
            }
        }
        if (!used_fb && iters <= p_.iter_calm) {
            calm_streak_ += 1;
        } else {
            calm_streak_ = 0;
        }
        compute_v_bounds(V_sol, last_vmin2_, last_vmax2_);
        const double omb = 1.0 - p_.beta_ema;
        const double b = p_.beta_ema;
        for (int i = 0; i < n_bus_; ++i) {
            V_ema_[i] = omb * V_ema_[i] + b * V_sol[i];
        }
        V_prev_ = V_sol;
        if (outer_mode_ && outer_resume_allowed_) {
            outer_pt_ = gm.get_outer_resume_point();
        }
    }

    CplxVect solve_impl(LSGrid& gm, const CplxVect* V_mem, const CplxVect* V_cold) {
        const CplxVect& V_cand = (V_mem != nullptr) ? *V_mem : V_prev_;

        // Mode 0: Explicit warm-seed fast path (N-1 contingency screening via solve_step_mem)
        if (V_mem != nullptr && !outer_mode_) {
            const RefactorPolicyType rpol = pick_fast_rpol();
            ensure_solver_and_policy(gm, rpol, ScalingPolicyType::NoScaling);
            CplxVect V_sol = gm.ac_pf(V_cand, max_iter_, tol_);
            int iters = gm.get_algo().get_nb_iter();
            bool ok = is_valid_V(V_sol, n_bus_);
            const ErrorType err0 = gm.get_algo().get_error();
            // Do not penalize Chord for structurally singular (islanded) N-1 topologies
            if (ok || !is_structural_error(err0)) {
                note_rpol_outcome(rpol, iters, ok);
            }

            bool used_fb = false;
            if (!ok && !is_structural_error(err0)) {
                used_fb = true;
                int fb_it = 0;
                V_sol = run_fallback(gm, V_cold, V_cand, fb_it);
                iters += fb_it;
                ok = is_valid_V(V_sol, n_bus_);
            }
            last_iters_ = iters;
            last_used_fb_ = used_fb;
            return V_sol;
        }

        // Mode 0b: Discrete outer-loop direct path (OLTC / Shunt / PhaseControl)
        // Skip optimistic Chord/OuterResumePoint completely and solve directly with damped AlwaysRefactor!
        if (outer_mode_ && has_discrete_outer_) {
            ensure_solver_and_policy(gm, RefactorPolicyType::AlwaysRefactor, default_scaling_);
            CplxVect V_sol = gm.ac_pf(V_cand, max_iter_, tol_);
            int iters = gm.get_algo().get_nb_iter();
            bool ok = is_valid_V(V_sol, n_bus_);
            bool used_fb = false;
            if (!ok) {
                used_fb = true;
                int fb_it = 0;
                V_sol = run_fallback(gm, V_cold, V_cand, fb_it);
                iters += fb_it;
                ok = is_valid_V(V_sol, n_bus_);
            }
            if (ok) update_state(gm, V_sol, iters, used_fb, false, 0.0);
            last_iters_ = iters;
            last_used_fb_ = used_fb;
            return V_sol;
        }

        // Mode 1: Zero-overhead optimistic fast path for calm sequential trajectories
        if (
            V_mem == nullptr
            && calm_streak_ >= p_.k_opt
            && ema_r_pu_ <= p_.tau_iid_pu
            && last_vmin2_ >= v_stress_thr2_
            && last_vmin2_ >= v_clip_lo2_
            && last_vmax2_ <= v_clip_hi2_
        ) {
            const RefactorPolicyType rpol = pick_fast_rpol();
            ensure_solver_and_policy(gm, rpol, default_scaling_);
            bool used_resume = false;
            if (outer_mode_ && outer_resume_allowed_ && outer_pt_ != nullptr) {
                gm.set_outer_resume_point(outer_pt_);
                used_resume = true;
            }
            CplxVect V_sol = gm.ac_pf(V_cand, max_iter_, tol_);
            int iters = gm.get_algo().get_nb_iter();
            bool ok = is_valid_V(V_sol, n_bus_);
            note_rpol_outcome(rpol, iters, ok);
            if (used_resume) {
                if (ok) {
                    outer_resume_fail_streak_ = 0;
                } else if (++outer_resume_fail_streak_ >= 3) {
                    outer_resume_allowed_ = false;
                    outer_pt_.reset();
                }
            }

            bool used_fb = false;
            if (!ok) {
                calm_streak_ = 0;
                used_fb = true;
                int fb_it = 0;
                V_sol = run_fallback(gm, V_cold, V_cand, fb_it);
                iters += fb_it;
                ok = is_valid_V(V_sol, n_bus_);
            }
            if (ok) update_state(gm, V_sol, iters, used_fb, false, 0.0);
            last_iters_ = iters;
            last_used_fb_ = used_fb;
            return V_sol;
        }

        // Mode 2: Non-sequential / IID / N-1 contingency fast router
        if (!outer_mode_ && n_seen_ >= 2 && ema_r_pu_ > p_.tau_iid_pu) {
            const CplxVect& V_init = (V_cold != nullptr) ? *V_cold : V_nom_;
            // Cold flat-start IID (different topology/load every step):
            // Jacobian at V_flat is far from solution, so Chord wastes iterations!
            // Use AlwaysRefactor on small/medium grids (<300b) and EveryN(2) on large grids (>=300b).
            const RefactorPolicyType rpol = (V_cold != nullptr)
                ? ((n_bus_ >= 300) ? RefactorPolicyType::EveryN : RefactorPolicyType::AlwaysRefactor)
                : pick_fast_rpol();
            ensure_solver_and_policy(gm, rpol, ScalingPolicyType::NoScaling);

            CplxVect V_sol = gm.ac_pf(V_init, max_iter_, tol_);
            int iters = gm.get_algo().get_nb_iter();
            bool ok = is_valid_V(V_sol, n_bus_);
            if (V_cold == nullptr) {
                note_rpol_outcome(rpol, iters, ok);
            }

            bool used_fb = false;
            if (!ok) {
                calm_streak_ = 0;
                used_fb = true;
                int fb_it = 0;
                V_sol = run_fallback(gm, V_cold, V_init, fb_it);
                iters += fb_it;
                ok = is_valid_V(V_sol, n_bus_);
            }
            if (ok) {
                n_seen_ += 1;
                V_prev_ = V_sol;
            }
            last_iters_ = iters;
            last_used_fb_ = used_fb;
            return V_sol;
        }

        // Mode 3: Warm-up / transition / stressed residual-gated router
        double vmin2 = 0.0, vmax2 = 0.0;
        compute_v_bounds(V_cand, vmin2, vmax2);
        const bool mem_sane = (vmin2 >= v_clip_lo2_) && (vmax2 <= v_clip_hi2_);

        const CplxVect* V_init_ptr = &V_cand;
        bool has_r_obs = false;
        double r_obs_ratio = 0.0;

        if (!outer_mode_) {
            const double inf = std::numeric_limits<double>::infinity();
            double r_prev = inf;
            if (mem_sane) {
                const auto pr = check_res_pu(gm, V_cand);
                r_prev = pr.first;
            }
            if (n_seen_ < 3 && std::isfinite(r_prev)) {
                const CplxVect& V_f0 = (V_cold != nullptr) ? *V_cold : V_flat_;
                const auto pf0 = check_res_pu(gm, V_f0);
                if (std::isfinite(pf0.first) && pf0.first > 1e-6) {
                    has_r_obs = true;
                    r_obs_ratio = (std::min)(r_prev / pf0.first, 5.0);
                }
            }
            if (!(mem_sane && r_prev <= p_.tau_fast_pu)) {
                double best_sc = p_.w_prev * r_prev;
                const auto pn = check_res_pu(gm, V_nom_);
                if (p_.w_nom * pn.first < best_sc) {
                    best_sc = p_.w_nom * pn.first;
                    V_init_ptr = &V_nom_;
                }
                const CplxVect& V_f = (V_cold != nullptr) ? *V_cold : V_flat_;
                const auto pf = check_res_pu(gm, V_f);
                if (p_.w_flat * pf.first < best_sc) {
                    best_sc = p_.w_flat * pf.first;
                    V_init_ptr = &V_f;
                }
                if (!mem_sane) {
                    const auto pe = check_res_pu(gm, V_ema_);
                    if (p_.w_nom * pe.first < best_sc) {
                        best_sc = p_.w_nom * pe.first;
                        V_init_ptr = &V_ema_;
                    }
                } else {
                    const double a = p_.alpha_blend;
                    const double oma = 1.0 - a;
                    for (int i = 0; i < n_bus_; ++i) {
                        V_blend_buf_[i] = a * V_cand[i] + oma * V_ema_[i];
                    }
                    const auto pb = check_res_pu(gm, V_blend_buf_);
                    if (pb.first < best_sc) {
                        V_init_ptr = &V_blend_buf_;
                    }
                }
            }
        } else if (!mem_sane) {
            V_init_ptr = &V_nom_;
        }

        // During warm-up / transition, use Chord if healthy & close, else AlwaysRefactor
        const bool is_warm_healthy = mem_sane && (vmin2 >= v_stress_thr2_) && (V_init_ptr == &V_cand);
        const RefactorPolicyType rpol = (is_warm_healthy && (!outer_mode_ || outer_pt_ != nullptr))
            ? pick_fast_rpol()
            : RefactorPolicyType::AlwaysRefactor;

        ensure_solver_and_policy(gm, rpol, default_scaling_);
        if (outer_mode_ && outer_resume_allowed_ && outer_pt_ != nullptr && V_init_ptr == &V_cand) {
            gm.set_outer_resume_point(outer_pt_);
        }

        CplxVect V_sol = gm.ac_pf(*V_init_ptr, max_iter_, tol_);
        int iters = gm.get_algo().get_nb_iter();
        bool ok = is_valid_V(V_sol, n_bus_);
        note_rpol_outcome(rpol, iters, ok);

        bool used_fb = false;
        if (!ok) {
            calm_streak_ = 0;
            used_fb = true;
            int fb_it = 0;
            V_sol = run_fallback(gm, V_cold, *V_init_ptr, fb_it);
            iters += fb_it;
            ok = is_valid_V(V_sol, n_bus_);
        }

        if (ok) update_state(gm, V_sol, iters, used_fb, has_r_obs, r_obs_ratio);
        last_iters_ = iters;
        last_used_fb_ = used_fb;
        return V_sol;
    }

    inZOR7PFParams p_;
    int max_iter_;
    real_type tol_;
    real_type base_mva_;
    double inv_base_mva_;
    bool outer_mode_;
    bool has_dist_slack_;
    bool has_discrete_outer_ = false;
    std::string primary_algo_;
    int n_bus_;

    double v_clip_lo2_;
    double v_clip_hi2_;
    double v_stress_thr2_;
    bool chord_allowed_init_ = false;
    bool chord_allowed_ = false;
    bool outer_resume_allowed_init_ = false;
    bool outer_resume_allowed_ = false;
    ScalingPolicyType default_scaling_ = ScalingPolicyType::NoScaling;
    int chord_slow_streak_ = 0;
    int chord_fail_streak_ = 0;
    int outer_resume_fail_streak_ = 0;

    bool config_synced_ = false;
    RefactorPolicyType active_rpol_ = RefactorPolicyType::AlwaysRefactor;
    ScalingPolicyType active_scaling_ = ScalingPolicyType::NoScaling;

    CplxVect V_flat_;
    CplxVect V_nom_;
    CplxVect V_prev_;
    CplxVect V_ema_;
    CplxVect V_blend_buf_;
    CplxVect V_hyb_buf_;
    std::shared_ptr<const OuterResumePoint> outer_pt_;

    int calm_streak_ = 0;
    double ema_r_pu_ = 0.0;
    int n_seen_ = 0;
    double last_vmin2_ = 1.0;
    double last_vmax2_ = 1.0;

    int last_iters_ = 0;
    bool last_used_fb_ = false;
    int batch_total_iters_ = 0;
    int batch_total_fb_ = 0;
};

// Native GIL-free C++ parallel surgical rescue for non-converged N-1 contingencies.
// Takes a vector of pre-configured worker LSGrid copies (one per thread, NR_KLUStaticPivot + AlwaysRefactor)
// and solves all requested line_ids in true native C++ std::thread parallelism.
inline std::vector<std::pair<int, CplxVect>> rescue_n1_parallel_cpp(
    std::vector<LSGrid*>& workers,
    const std::vector<int>& positions,
    const std::vector<int>& line_ids,
    const CplxVect& V_nom,
    int max_iter,
    real_type tol
) {
    const int n_tasks = static_cast<int>(positions.size());
    if (n_tasks == 0 || workers.empty()) return {};
    const int n_w = (std::min)(static_cast<int>(workers.size()), n_tasks);
    const int n_bus = static_cast<int>(V_nom.size());

    std::vector<std::vector<std::pair<int, CplxVect>>> per_worker(n_w);
    auto run_worker = [&](int w_idx) {
        LSGrid& g = *workers[w_idx];
        auto& out = per_worker[w_idx];
        for (int k = w_idx; k < n_tasks; k += n_w) {
            const int pos = positions[k];
            const int lid = line_ids[k];
            g.deactivate_powerline(lid);
            CplxVect V_try = g.ac_pf(V_nom, max_iter, tol);
            g.reactivate_powerline(lid);
            if (static_cast<int>(V_try.size()) == n_bus) {
                bool ok = true;
                const cplx_type* ptr = V_try.data();
                for (int i = 0; i < n_bus; ++i) {
                    if (!std::isfinite(ptr[i].real()) || !std::isfinite(ptr[i].imag())) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    out.emplace_back(pos, std::move(V_try));
                }
            }
        }
    };

    if (n_w == 1) {
        run_worker(0);
    } else {
        std::vector<std::thread> threads;
        threads.reserve(n_w - 1);
        for (int w = 1; w < n_w; ++w) {
            threads.emplace_back(run_worker, w);
        }
        run_worker(0);
        for (auto& th : threads) th.join();
    }

    std::vector<std::pair<int, CplxVect>> merged;
    for (auto& v : per_worker) {
        for (auto& item : v) merged.push_back(std::move(item));
    }
    return merged;
}

// Native GIL-free C++ multi-core batch solver for identical-topology load scenarios (Monte Carlo / RL / SA).
// Each worker thread owns an independent LSGrid copy + inZOR7PFRouter (NR_KLUStaticPivot + Chord)
// and solves its slice of B scenarios with zero Python GIL overhead.
inline std::pair<int, double> solve_batch_scales_parallel_cpp(
    std::vector<LSGrid*>& workers,
    const std::vector<double>& base_p_loads,
    const std::vector<double>& base_q_loads,
    const std::vector<double>& scales,
    const CplxVect& V_nom,
    int max_iter,
    real_type tol
) {
    const int B = static_cast<int>(scales.size());
    const int n_w = (std::min)(static_cast<int>(workers.size()), B);
    if (B == 0 || n_w == 0) return {0, 0.0};
    const int n_loads = static_cast<int>(base_p_loads.size());
    const int n_bus = static_cast<int>(V_nom.size());

    std::vector<int> conv_counts(n_w, 0);
    auto run_worker = [&](int w_idx) {
        LSGrid& g = *workers[w_idx];
        int local_conv = 0;
        for (int b = w_idx; b < B; b += n_w) {
            const double sc = scales[b];
            for (int i = 0; i < n_loads; ++i) {
                g.change_p_load(i, base_p_loads[i] * sc);
                g.change_q_load(i, base_q_loads[i] * sc);
            }
            CplxVect V = g.ac_pf(V_nom, max_iter, tol);
            if (static_cast<int>(V.size()) == n_bus) {
                local_conv += 1;
            }
        }
        conv_counts[w_idx] = local_conv;
    };

    const auto t0 = std::chrono::steady_clock::now();
    if (n_w == 1) {
        run_worker(0);
    } else {
        std::vector<std::thread> threads;
        threads.reserve(n_w - 1);
        for (int w = 1; w < n_w; ++w) {
            threads.emplace_back(run_worker, w);
        }
        run_worker(0);
        for (auto& th : threads) th.join();
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double dt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    int total_conv = 0;
    for (int c : conv_counts) total_conv += c;
    return {total_conv, dt_ms};
}

} // namespace ls2g

#endif // INZOR7PF_HPP
