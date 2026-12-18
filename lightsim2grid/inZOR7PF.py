# Copyright (c) 2020-2026, RTE (https://www.rte-france.com) and contributors
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""inZOR7PF adaptive C++ AC power flow router, zero-loss N-1 screening, and Grid2Op backend.

Reference
---------
D. Novic, "inZOR7PF: An Adaptive C++ AC Power Flow Solver Router for lightsim2grid v1.3.2 —
Empirical Evaluation from 14 to 70,000 Buses Across CPU and GPU Architectures,"
Technical Preprint, Zenodo (2026). DOI: https://doi.org/10.5281/zenodo.25305139
Benchmark archive: https://github.com/dumitrunovic-svg/inZOR7PF
"""

from __future__ import annotations

import time
from typing import Optional, Tuple, Union

import numpy as np

from lightsim2grid.lightsim2grid_cpp import (
    ContingencyAnalysisCPP,
    ErrorType,
    RefactorPolicyType,
    ScalingPolicyType,
    inZOR7PFParams,
    inZOR7PFRouter,
    rescue_n1_parallel_cpp,
)

__all__ = [
    "inZOR7PFParams",
    "inZOR7PFRouter",
    "make_inzor7pf_router",
    "inZOR7PFContingencyAnalysis",
    "run_contingency_analysis_inzor7pf",
]


def _pick_nr_algo(gm) -> str:
    avail = set(gm.available_algorithm_names())
    if "NR_KLUStaticPivot" in avail:
        return "NR_KLUStaticPivot"
    if "NR_KLU" in avail:
        return "NR_KLU"
    return "NR_SparseLU"


def make_inzor7pf_router(
    gm,
    V_nom: np.ndarray,
    params: Optional[inZOR7PFParams] = None,
    max_iter: int = 15,
    tol: float = 1e-6,
    outer_mode: Optional[bool] = None,
) -> inZOR7PFRouter:
    """Create an ``inZOR7PFRouter`` auto-detecting loop-free, industrial, or discrete outer-loop mode."""
    if params is None:
        params = inZOR7PFParams()
    sn_mva = float(gm.get_sn_mva())
    if (not np.isfinite(sn_mva)) or sn_mva <= 0.0:
        sn_mva = 100.0
    if outer_mode is None:
        outer_mode = "Outer" in str(gm.get_algo_name())
    has_dist_slack = True
    has_discrete_outer = False
    if outer_mode:
        loops = gm.get_outer_loops()
        loop_names = [str(lp) for lp in loops]
        has_dist_slack = any("DistributedSlack" in s for s in loop_names)
        has_discrete_outer = any(
            k in s
            for s in loop_names
            for k in ("TransformerVoltageControl", "ShuntVoltageControl", "PhaseControl")
        )
    router = inZOR7PFRouter(
        V_nom,
        params,
        int(max_iter),
        float(tol),
        sn_mva,
        bool(outer_mode),
        bool(has_dist_slack),
        bool(has_discrete_outer),
    )
    if outer_mode and not has_discrete_outer:
        router.seed_from_grid(gm)
    return router


class inZOR7PFContingencyAnalysis:
    """Two-pass multi-core C++ N-1 contingency screening with selective numerical rescue.

    Pass 1 executes ``ContingencyAnalysisCPP`` with Chord refactorization across ``n_threads``.
    Pass 2 rescues only numerical non-convergences (``TooManyIterations`` / ``InifiniteValue``),
    skipping structurally singular/islanded outages, via GIL-free C++ worker threads with
    ``AlwaysRefactor``.
    """

    def __init__(self, gm, contingencies_n1, n_threads: int = 1):
        self._line_ids = [int(i) for i in contingencies_n1]
        self._n_threads = max(1, int(n_threads))
        self._n_bus = int(gm.total_bus())
        nr_algo = _pick_nr_algo(gm)

        self._gm_workers = []
        for _ in range(min(self._n_threads, 16)):
            g = gm.copy()
            g.change_algorithm(nr_algo)
            cfg_r = g.get_ac_algo_config()
            ip_r = list(cfg_r.int_params)
            if len(ip_r) >= 2:
                ip_r[0] = int(ScalingPolicyType.NoScaling)
                ip_r[1] = int(RefactorPolicyType.AlwaysRefactor)
                cfg_r.int_params = ip_r
                g.set_ac_algo_config(cfg_r)
            self._gm_workers.append(g)

        self._ca = ContingencyAnalysisCPP(gm)
        self._ca.nb_thread = self._n_threads
        self._ca.change_algorithm(nr_algo)
        cfg = self._ca.get_algo_config()
        ip = list(cfg.int_params)
        if len(ip) >= 2:
            ip[0] = int(ScalingPolicyType.NoScaling)
            ip[1] = int(RefactorPolicyType.Chord)
            cfg.int_params = ip
            self._ca.set_algo_config(cfg)
        self._ca.add_multiple_n1(self._line_ids)

    def compute(self, V_nom: np.ndarray, max_iter: int = 15, tol: float = 1e-4):
        self._ca.compute(V_nom, int(max_iter), float(tol))
        V_res = np.array(self._ca.get_voltages(), copy=True)
        mask = np.array(self._ca.converged_mask(), dtype=bool, copy=True)
        errs = self._ca.get_row_errors()

        rescue_pos = [
            idx
            for idx, ok in enumerate(mask)
            if (not ok) and (errs[idx] in (ErrorType.TooManyIterations, ErrorType.InifiniteValue))
        ]
        n_rescued = 0
        if rescue_pos:
            rescue_lids = [self._line_ids[pos] for pos in rescue_pos]
            rescued = rescue_n1_parallel_cpp(
                self._gm_workers,
                rescue_pos,
                rescue_lids,
                V_nom,
                int(max_iter),
                float(tol),
            )
            for pos, V_try in rescued:
                V_res[pos] = V_try
                mask[pos] = True
                n_rescued += 1

        return V_res, mask, n_rescued


def run_contingency_analysis_inzor7pf(
    gm,
    V_nom: np.ndarray,
    contingencies_n1,
    n_threads: int = 1,
    max_iter: int = 15,
    tol: float = 1e-4,
):
    """One-shot wrapper around ``inZOR7PFContingencyAnalysis``."""
    ca = inZOR7PFContingencyAnalysis(gm, contingencies_n1, n_threads=n_threads)
    t0 = time.perf_counter()
    V_res, mask, n_rescued = ca.compute(V_nom, max_iter=max_iter, tol=tol)
    return V_res, mask, time.perf_counter() - t0, n_rescued


try:
    from grid2op.Exceptions import BackendError
    from lightsim2grid.lightSimBackend import LightSimBackend

    class inZOR7PFBackend(LightSimBackend):
        """Drop-in Grid2Op ``LightSimBackend`` using the native C++ ``inZOR7PFRouter``.

        Reference: D. Novic, DOI: https://doi.org/10.5281/zenodo.25305139
        """

        def __init__(
            self,
            detailed_infos_for_cascading_failures: bool = False,
            can_be_copied: bool = True,
            max_iter: int = 10,
            tol: float = 1e-8,
            params: Optional[inZOR7PFParams] = None,
            **kwargs,
        ):
            kwargs.pop("initdc", None)
            super().__init__(
                detailed_infos_for_cascading_failures=detailed_infos_for_cascading_failures,
                can_be_copied=can_be_copied,
                max_iter=max_iter,
                tol=tol,
                **kwargs,
            )
            self.initdc = False
            if params is None:
                params = inZOR7PFParams()
                params.fb_mode = 2
            self._inzor7_params = params
            self._inzor7_router: Optional[inZOR7PFRouter] = None
            self._inzor7_V_flat: Optional[np.ndarray] = None
            self.inzor7_n_fb: int = 0

        def reset(self, path, grid_filename=None) -> None:
            super().reset(path, grid_filename=grid_filename)
            self._inzor7_router = None
            self._inzor7_V_flat = None

        def copy(self, orig_grid=None):
            res = super().copy(orig_grid=orig_grid)
            res._inzor7_params = self._inzor7_params
            res._inzor7_router = None
            res._inzor7_V_flat = None
            res.inzor7_n_fb = 0
            return res

        def runpf(self, is_dc: bool = False) -> Tuple[bool, Union[Exception, None]]:
            if is_dc:
                return super().runpf(is_dc=True)

            my_exc_ = None
            res = False
            try:
                if self._next_pf_fails is not None:
                    raise self._next_pf_fails

                beg_preproc = time.perf_counter()
                if self._need_islanding_detection:
                    self._grid.consider_only_main_component(False)

                gm = self._grid
                if self._inzor7_V_flat is None:
                    v0_pu = float(gm.get_init_vm_pu())
                    if (not np.isfinite(v0_pu)) or (v0_pu <= 0.0):
                        v0_pu = 1.0
                    self._inzor7_V_flat = np.ones(self.nb_bus_total, dtype=complex) * v0_pu
                V_flat = self._inzor7_V_flat

                if (self.V is None) or (self.V.shape[0] != self.nb_bus_total):
                    self.V = V_flat.copy()

                tick = time.perf_counter()
                self._timer_preproc += tick - beg_preproc

                if self._inzor7_router is None:
                    if self._inzor7_params.use_static_pivot:
                        try:
                            gm.change_algorithm(_pick_nr_algo(gm))
                        except Exception:
                            pass
                    V = gm.ac_pf(V_flat.copy(), self.max_it, self.tol)
                    if V.shape[0] == 0 or not np.all(np.isfinite(V)):
                        gm.prevent_cache_reuse()
                        gm.deactivate_result_computation()
                        V_dc = gm.dc_pf(
                            np.ones(self.nb_bus_total, dtype=complex),
                            self.max_it,
                            self.tol,
                        )
                        gm.reactivate_result_computation()
                        gm.prevent_cache_reuse()
                        if V_dc.shape[0] == self.nb_bus_total and np.all(np.isfinite(V_dc)):
                            V = gm.ac_pf(V_dc.copy(), self.max_it, self.tol)
                    if V.shape[0] == self.nb_bus_total and np.all(np.isfinite(V)):
                        sn_mva = float(gm.get_sn_mva())
                        if (not np.isfinite(sn_mva)) or (sn_mva <= 0.0):
                            sn_mva = 100.0
                        self._inzor7_router = inZOR7PFRouter(
                            V,
                            self._inzor7_params,
                            int(self.max_it),
                            float(self.tol),
                            sn_mva,
                            False,
                            True,
                            False,
                        )
                        self._inzor7_router.set_v_flat(V_flat)
                else:
                    V = self._inzor7_router.solve_step_cold(gm, V_flat)
                    if self._inzor7_router.last_used_fb():
                        self.inzor7_n_fb += 1
                        self._reset_res_pointers()

                self._timer_solver += time.perf_counter() - tick
                if V.shape[0] == 0 or not np.all(np.isfinite(V)):
                    raise BackendError(
                        f"Divergence of AC powerflow. Detailed error: {gm.get_algo().get_error()}"
                    )

                beg_postroc = time.perf_counter()
                self.comp_time += gm.get_computation_time()
                self.timer_gridmodel_xx_pf += gm.timer_last_ac_pf

                beg_readback = time.perf_counter()
                self.V[:] = V
                self._fetch_grid_data()
                self._allow_modif()

                nb_pl = self._LightSimBackend__nb_powerline
                (
                    self.p_or[:nb_pl],
                    self.q_or[:nb_pl],
                    self.v_or[:nb_pl],
                    self.a_or[:nb_pl],
                    self.line_or_theta[:nb_pl],
                ) = self._lineor_res
                (
                    self.p_or[nb_pl:],
                    self.q_or[nb_pl:],
                    self.v_or[nb_pl:],
                    self.a_or[nb_pl:],
                    self.line_or_theta[nb_pl:],
                ) = self._trafo_hv_res
                (
                    self.p_ex[:nb_pl],
                    self.q_ex[:nb_pl],
                    self.v_ex[:nb_pl],
                    self.a_ex[:nb_pl],
                    self.line_ex_theta[:nb_pl],
                ) = self._lineex_res
                (
                    self.p_ex[nb_pl:],
                    self.q_ex[nb_pl:],
                    self.v_ex[nb_pl:],
                    self.a_ex[nb_pl:],
                    self.line_ex_theta[nb_pl:],
                ) = self._trafo_lv_res

                self.a_or *= 1000.0
                self.a_ex *= 1000.0
                self.a_or[~np.isfinite(self.a_or)] = 0.0
                self.v_or[~np.isfinite(self.v_or)] = 0.0
                self.a_ex[~np.isfinite(self.a_ex)] = 0.0
                self.v_ex[~np.isfinite(self.v_ex)] = 0.0

                self.load_p[:], self.load_q[:], self.load_v[:], self.load_theta[:] = self._load_res
                self.prod_p[:], self.prod_q[:], self.prod_v[:], self.gen_theta[:] = self._gen_res

                has_sto = self._LightSimBackend__has_storage
                if has_sto:
                    (
                        self.storage_p[:],
                        self.storage_q[:],
                        self.storage_v[:],
                        self.storage_theta[:],
                    ) = self._storage_res
                    self.storage_v[self.storage_v == -1.0] = 0.0
                self._timer_read_data_back += time.perf_counter() - beg_readback

                self.next_prod_p[:] = self.prod_p
                if self._stop_if_load_disco and (
                    (~np.isfinite(self.load_v)).any() or (self.load_v <= 0.0).any()
                ):
                    disco = (~np.isfinite(self.load_v)) | (self.load_v <= 0.0)
                    load_disco = disco.nonzero()[0]
                    self._timer_postproc += time.perf_counter() - beg_postroc
                    raise BackendError(
                        f"At least one load is disconnected (check loads {load_disco})"
                    )
                if self._stop_if_gen_disco and (
                    (~np.isfinite(self.prod_v)).any() or (self.prod_v <= 0.0).any()
                ):
                    disco = (~np.isfinite(self.prod_v)) | (self.prod_v <= 0.0)
                    gen_disco = disco.nonzero()[0]
                    self._timer_postproc += time.perf_counter() - beg_postroc
                    raise BackendError(
                        f"At least one generator is disconnected (check gen {gen_disco})"
                    )
                if has_sto:
                    sto_active = np.abs(self._grid.get_storage_target_p()) > 0.0
                    sto_act_disco = (
                        ((~np.isfinite(self.storage_v)) & sto_active).any()
                        or ((self.storage_v <= 0.0) & sto_active).any()
                    )
                    if self._stop_if_storage_disco and sto_act_disco:
                        disco = (
                            (~np.isfinite(self.storage_v)) | (self.storage_v <= 0.0)
                        ) & sto_active
                        sto_disco = disco.nonzero()[0]
                        self._timer_postproc += time.perf_counter() - beg_postroc
                        raise BackendError(
                            f"At least one storage unit is disconnected (check storage {sto_disco})"
                        )
                if type(self).shunts_data_available:
                    self._set_shunt_info()
                if (np.abs(self.line_or_theta) >= 1e6).any() or (
                    np.abs(self.line_ex_theta) >= 1e6
                ).any():
                    raise BackendError("Some theta are above 1e6")

                res = True
                self._grid.unset_changes()
                self._disallow_modif()
                if self._need_islanding_detection:
                    self.topo_vect.flags.writeable = True
                    self._read_topo_vect(self.topo_vect)
                    self.topo_vect.flags.writeable = False
                    self._need_islanding_detection = False
                self._timer_postproc += time.perf_counter() - beg_postroc
            except Exception as exc_:
                self._fill_nans()
                self._reset_res_pointers()
                res = False
                my_exc_ = exc_
                if not isinstance(my_exc_, BackendError):
                    my_exc_ = BackendError(
                        f"Converted the error of type {type(my_exc_)}, message was: {my_exc_}"
                    )
                self._grid.prevent_cache_reuse()
                self._grid.reactivate_result_computation()
                if self._automatically_disconnect:
                    self._need_islanding_detection = True

            if self._LightSimBackend__has_storage:
                res = res, my_exc_
            return res

    __all__.append("inZOR7PFBackend")
except ImportError:
    pass
