// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include <sstream>

#include "binding_declarations.hpp"
#include "batch_algorithm/BaseBatchSweep.hpp"
#include "batch_algorithm/ContinuationSweep.hpp"
#include "batch_algorithm/LimitViolation.hpp"
#include "light_env/topo_action.hpp"
#include "help_fun_msg.hpp"
#include "sparse_helpers.hpp"
#include "shared_array.hpp"

using namespace ls2g;
using ls2g_bindings::shared_mat_to_array;

namespace {

/**
 * The interface EVERY instantiation of BaseBatchSweep has, whatever its policies:
 * what the linear solver did, what of the batch was kept between calls, and the
 * reverse-mode differentiation block. None of it is SFINAE-gated on the C++ side.
 *
 * Separate from bind_batch_sweep_common below, which is the SbusPolicy::Vary half
 * (modify_*, get_status) and so cannot be given to ContingencyAnalysisCPP. That class
 * spells its own interface out by hand -- and every feature added to the common binder
 * silently skipped it, which is how it came to be missing base-case reuse and the whole
 * adjoint API while the C++ had supported both all along. Anything shared belongs here,
 * where both call sites pick it up.
 */
template<class T, class... Opts>
void bind_batch_shared(py::class_<T, Opts...> & cls)
{
    cls
        .def("get_linear_solver_stats", &T::get_linear_solver_stats,
             "Linear-solver counters of the whole compute() (nb_analyze, nb_factorize, "
             "nb_refactorize, ...), summed over the member algorithm and every worker "
             "thread's own.\n\n"
             "A batch keeps the Jacobian's sparsity pattern fixed for the whole run, so "
             "each algorithm analyzes ONCE and every row after its first only "
             "refactorizes. That is 1 analyze per algorithm used: 1 single-threaded, and "
             "with nb_thread > 1 one per worker plus the member one that solved the 'n' "
             "warm-up case. More than that means a row changed the sparsity pattern.\n\n"
             "Use get_linear_solver_stats_per_algo() to tell 'every algorithm analyzed "
             "once' from 'one algorithm analyzed several times' -- the sum alone cannot.")
        .def("get_linear_solver_stats_per_algo", &T::get_linear_solver_stats_per_algo,
             "The same counters kept apart, one entry per algorithm: index 0 is the "
             "member one (which solves the 'n' warm-up case, and the whole batch when "
             "single-threaded), then one per worker thread of the last multi-threaded "
             "compute().")

        // physical-limit checks (see BaseBatchSweep::set_compute_physical_violations)
        .def_property("compute_physical_violations",
                      [](const T & self){ return self.get_compute_physical_violations(); },
                      [](T & self, bool val){ self.set_compute_physical_violations(val); },
                      "Whether every converged row reports the PHYSICAL limits its solution "
                      "leaves -- the ones whose violation means the row is not a state the grid "
                      "can reach at all (ViolationCategory.PHYSICAL) -- and the controls it does "
                      "not apply (ViolationCategory.CONTROL: an automaton or a regulator an outer "
                      "loop would act on), as opposed to the "
                      "operational limits compute_limit_violations reports (a voltage band, a "
                      "thermal rating: states the grid does reach and should not sit in). "
                      "Defaults to ``False``. See get_physical_violations().\n\n"
                      "Each check is a condition a PowSyBl OpenLoadFlow outer loop acts "
                      "on, and none enforced here (no bus is switched PV -> PQ or back, no droop "
                      "is clamped, no machine leaves the slack distribution, no row is "
                      "re-solved):\n\n"
                      "* the REACTIVE CAPABILITY of every bus whose voltage is held by machines "
                      "(LOW_Q / HIGH_Q on the BUS): did it need more reactive power than the SUM "
                      "of what its voltage-regulating generators, storage units, hvdc converter "
                      "stations and voltage-mode SVCs can produce? A machine has no reactive setpoint -- its "
                      "output is solved for and never clamped -- so a row can converge asking "
                      "for reactive power that does not exist. Per bus, not per machine: the "
                      "split between the machines of one bus is a sharing convention rather "
                      "than something the solver decides. OpenLoadFlow's ``ReactiveLimits``.\n"
                      "* the RELEASE of every PQ generator flagged as pinned at a reactive limit "
                      "(LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q on the GENERATOR, see "
                      "LSGrid.set_gen_can_be_pv): is the bus it would regulate below its target "
                      "while the machine absorbs all it can (or above it while it produces all "
                      "it can)? The other direction, PQ -> PV, of the same ``ReactiveLimits`` "
                      "loop. `value` and `limit` in kV, compared with "
                      "physical_violation_tol_vm_pu.\n"
                      "* the SWITCH ON of every idle SVC flagged as carrying a standby "
                      "automaton (LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY on the SVC, "
                      "see LSGrid.set_svc_standby): is the bus it regulates outside the "
                      "automaton's voltage thresholds? OpenLoadFlow's "
                      "``MonitoringVoltageOuterLoop``. `value` and `limit` in kV, compared "
                      "with physical_violation_tol_vm_pu.\n"
                      "* the OWN BUS of every generator regulating a remote bus "
                      "(LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL on the "
                      "GENERATOR): does holding the remote target take it outside the realistic "
                      "range of the ReactiveLimits loop? OpenLoadFlow's "
                      "``ReactiveLimits``, in its robust remote voltage control mode. `value` and "
                      "`limit` in kV, compared with physical_violation_tol_vm_pu.\n"
                      "* the ACTIVE POWER of every angle-droop (\"AC emulation\") hvdc line "
                      "still in the linear regime (HIGH_P on the HVDC): did ``p0 + k.(theta1 - "
                      "theta2)`` leave ``pmax_1to2_mw`` / ``pmax_2to1_mw``? ``status_droop`` is "
                      "an INPUT of the solve, so nothing saturates the droop on its own. "
                      "OpenLoadFlow's ``HvdcAcEmulationLimits``.\n"
                      "* the RELEASE of every angle-droop hvdc line flagged as frozen at its "
                      "active power limit (HVDC_AC_EMULATION_RELEASE on the HVDC, see "
                      "LSGrid.set_hvdc_ac_emulation_frozen): would its droop ask for less than "
                      "that limit? The other half of the same ``HvdcAcEmulationLimits`` loop. "
                      "`side` the direction it is frozen in, `value` and `limit` in MW.\n"
                      "* the ACTIVE POWER of every generator and every storage unit carrying "
                      "the DISTRIBUTED SLACK (LOW_P / HIGH_P on the GENERATOR / STORAGE): the "
                      "slack is solved inside the "
                      "Jacobian by fixed participation factors that know nothing about limits, "
                      "so ``target_p + its share of the imbalance`` can land beyond "
                      "``min_p_mw`` / ``max_p_mw``. Per machine, unlike the reactive check: "
                      "the active split is not a convention, it is the participation factors "
                      "the caller chose. Needs those limits, which are optional "
                      "(LSGrid.set_gen_p_limits / LSGrid.set_storage_p_limits): a grid without "
                      "them reports nothing here. OpenLoadFlow's ``DistributedSlack``.\n\n"
                      "The hvdc and active-power checks need only the bus angles and the slack "
                      "the row distributed, so they work in DC too; the reactive one needs an "
                      "AC algorithm that publishes its per-bus mismatch (every built-in AC "
                      "algorithm does, a plugin solver has to opt in) and compute() raises for "
                      "one that does not. A DC batch reports the active-power checks alone (the "
                      "hvdc ones and the slack one) -- a DC powerflow has no reactive power at "
                      "all, and no voltage magnitude for the release, standby SVC and remote "
                      "voltage control checks, so nothing is hidden by that.\n\n"
                      "Setting this drops this batch's base case and results, but not the "
                      "registered contingencies / injections (unlike compute_limit_violations, "
                      "which clears everything), so it can be set at any point before "
                      "compute().")
        .def_property("physical_violation_tol_mva",
                      [](const T & self){ return self.get_physical_violation_tol_mva(); },
                      [](T & self, real_type val){ self.set_physical_violation_tol_mva(val); },
                      "Absolute slack on every comparison compute_physical_violations makes, so "
                      "that an element resting exactly on its limit is not reported over solver "
                      "noise: a violation needs ``value > limit + tol`` (or ``value < limit - "
                      "tol`` for LOW_Q and HVDC_AC_EMULATION_RELEASE). Defaults to 1e-4. In MVA: one noise floor for both "
                      "halves, MW and MVAr being the same scale.")
        .def_property("physical_violation_tol_vm_pu",
                      [](const T & self){ return self.get_physical_violation_tol_vm_pu(); },
                      [](T & self, real_type val){ self.set_physical_violation_tol_vm_pu(val); },
                      "The same, for the comparisons compute_physical_violations makes on a "
                      "voltage: the PQ -> PV release check reports a flagged machine whose "
                      "regulated voltage is below (at min_q) or above (at max_q) its target by "
                      "more than this, in pu, and the standby SVC check a flagged SVC whose "
                      "regulated voltage is outside its automaton's thresholds by more than "
                      "this, and the remote voltage control check a remote controller whose own "
                      "voltage is outside the realistic range by more than this. Defaults to 1e-4.")
        .def("get_physical_violations", &T::get_physical_violations,
             "Per row: the list of LimitViolation of the physical limits that row's solution "
             "leaves. Every entry has category ViolationCategory.PHYSICAL or, for a control "
             "the solution does not apply, ViolationCategory.CONTROL, and one of these "
             "shapes: element_type BUS with violation_type LOW_Q / HIGH_Q (element_id the grid "
             "bus id, `value` the reactive power the machines holding it had to produce in "
             "MVAr, `limit` their summed capability), element_type GENERATOR with "
             "violation_type LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q (element_id the "
             "generator id, `value` the voltage of the bus that flagged PQ machine would "
             "regulate and `limit` its target, in kV), element_type SVC with violation_type "
             "LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY (element_id the svc id, "
             "`value` the voltage of the bus that flagged idle standby SVC regulates and "
             "`limit` the automaton's threshold, in kV), element_type GENERATOR with "
             "violation_type LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL "
             "(element_id the generator id, `value` the voltage of that remote controller's own "
             "bus and `limit` the realistic bound, in kV), element_type HVDC with violation_type "
             "HIGH_P (element_id the hvdc line id, `side` the direction -- 1 for 1 -> 2 -- "
             "`value` the active power leaving that side in MW, `limit` that direction's "
             "pmax), element_type HVDC with violation_type HVDC_AC_EMULATION_RELEASE "
             "(element_id the hvdc line id, `side` the direction it is frozen in, `value` the "
             "flow its droop asks for in that direction and `limit` the limit it is frozen at, "
             "in MW), or element_type GENERATOR with violation_type LOW_P / HIGH_P (element_id "
             "the generator id, `value` its converged active power in MW -- its target plus "
             "its share of the distributed slack -- `limit` its min_p_mw / max_p_mw). "
             "A row that did not converge has an EMPTY entry, not a sentinel -- use "
             "converged_mask() to tell that from 'converged, no violation'. Requires "
             "compute_physical_violations=True.",
             py::return_value_policy::reference_internal)
        .def("get_physical_violations_n", &T::get_physical_violations_n,
             "The same, for the base (\"n\") case every row is solved from (no injection "
             "change, no contingency). Empty if that solve did not converge. Requires "
             "compute_physical_violations=True.",
             py::return_value_policy::reference_internal)

        // base-case reuse (see BaseBatchSweep::set_reuse_base_case)
        .def_property("reuse_base_case",
                      [](const T & self){ return self.get_reuse_base_case(); },
                      [](T & self, bool val){ self.set_reuse_base_case(val); },
                      "Whether the base case is kept between two compute() calls on this object "
                      "(default: ``True``).\n\n"
                      "Before any row is solved, a batch has a base case to establish: read the "
                      "grid (admittance matrix, bus labelling, pv/pq split), walk the graph to "
                      "settle what each contingency strands, solve one 'n' powerflow, and analyze "
                      "and factorize the Jacobian. None of that depends on the injections, so "
                      "calling compute() again -- with new injections, which is what a loop over "
                      "scenarios does -- repeats all of it for nothing. With this ``True`` it is "
                      "done once and kept.\n\n"
                      "That covers the worker algorithms of a multi-threaded batch too: with "
                      "``nb_thread > 1`` the rows are run by one algorithm per thread, and those "
                      "are kept -- and re-analyzed -- on exactly the same terms as the member "
                      "one.\n\n"
                      "It is dropped, and rebuilt on the next compute(), whenever something it is "
                      "made of changes: clear(), change_algorithm(), algo_config, any contingency "
                      "registration, handle_disconnected_grid, nb_thread, init_from_n_powerflow, "
                      "keep_vinit_at_group_controlled_buses, uniform_voltage_start, "
                      "or a different number of simulations. Every such modifier says so itself -- "
                      "internally each names one of three nested cache levels (the grid, this "
                      "batch's inputs, the results) and dropping one drops the levels below it. "
                      "The grid cannot change underneath -- this object holds its own copy of it, "
                      "taken when it was built, and offers no way to modify it.\n\n"
                      "Set it to ``False`` to make every compute() rebuild everything, as it did "
                      "before this existed: useful to tell a suspected caching problem from a real "
                      "one.")
        .def("invalidate_base_case", &T::invalidate_base_case,
             "Drop the kept base case, so the next compute() builds a fresh one (see "
             "``reuse_base_case``). This object already does this itself whenever it changes "
             "anything the base case is made of, so there is normally no reason to call it.")
        .def("base_case_was_reused", &T::base_case_was_reused,
             "Whether the last compute() kept a base case instead of building one. Mostly "
             "of interest when measuring where a batch's time goes.")
        .def("thread_algos_were_reused", &T::thread_algos_were_reused,
             "Whether the last compute() also kept the WORKER algorithms of the "
             "multi-threaded path, instead of building and analyzing one per thread. "
             "Always False for a single-threaded batch: it has no workers (the member "
             "algorithm runs the rows itself, and keeping that is base_case_was_reused).")

        // starting point at the buses a voltage-control group regulates
        .def_property("keep_vinit_at_group_controlled_buses",
                      [](const T & self){ return self.get_keep_vinit_at_group_controlled_buses(); },
                      [](T & self, bool val){ self.set_keep_vinit_at_group_controlled_buses(val); },
                      "Whether the buses a voltage-control group regulates (a bus regulated from "
                      "elsewhere, by an SVC, or by several controllers at least one of which is "
                      "remote) keep the magnitude of the starting voltage, in the 'n' solve and in "
                      "every row, instead of being set to their set-point first.\n\n"
                      "Defaults to the value of the grid this object was built from (see "
                      ":func:`LSGrid.set_keep_vinit_at_group_controlled_buses`, ``False`` unless "
                      "set there). Changing it drops the kept base case.")
        .def_property("uniform_voltage_start",
                      [](const T & self){ return self.get_uniform_voltage_start(); },
                      [](T & self, bool val){ self.set_uniform_voltage_start(val); },
                      "Whether the Newton-Raphson of the 'n' solve, and of every row starting from "
                      "the voltage passed to compute(), starts the buses whose magnitude is held (PV "
                      "buses, the slack) from that voltage instead of from their targets, as "
                      "OpenLoadFlow's uniform start does (see :func:`LSGrid.set_uniform_voltage_start`). "
                      "A row starting from a solved state -- the 'n' solve's with "
                      "``init_from_n_powerflow``, the previous row's in a time series -- is not "
                      "affected.\n\n"
                      "Defaults to the value of the grid this object was built from (``False`` unless "
                      "set there). Changing it drops the kept base case.")

        // reverse-mode differentiation (see BatchAdjoint.hpp)
        .def_property("keep_jacobian",
                      [](const T & self){ return self.get_keep_jacobian(); },
                      [](T & self, bool val){ self.set_keep_jacobian(val); },
                      "Whether each row's converged Jacobian is kept during compute(), so that "
                      "solve_JT() can run afterwards. Defaults to ``False``; must be set BEFORE "
                      "compute().\n\n"
                      "This is what makes a batch differentiable: with the Jacobians kept, one "
                      "transposed solve per row turns a loss's sensitivity to the voltages into "
                      "its gradient with respect to every injection of every row (the adjoint "
                      "method / the implicit function theorem).\n\n"
                      "It costs `nb_rows * nnz(J)` floats for the Jacobians -- adjoint_memory_bytes() "
                      "reports them, and on a large grid with many rows this is gigabytes -- plus, "
                      "per row, what the gradient reads besides J (see adjoint_memory_bytes()), and "
                      "one extra Jacobian evaluation per row (the Newton-Raphson loop stops on the "
                      "Jacobian of its previous iterate, which is not quite the one at the solution). Only "
                      "the AC Newton-Raphson algorithms build a Jacobian at all (NR_*, and "
                      "NROuter_* / NROuterDist_* with outer loops: the Jacobian of their last "
                      "Newton solve, every decision of the loops held); compute() raises with "
                      "any other.")
        .def("adjoint_memory_bytes", &T::adjoint_memory_bytes,
             "Bytes the values of the kept Jacobians occupy after a compute() (0 when none "
             "were kept): nb_rows * nnz(J) floats, worth reading before scaling a batch up.\n\n"
             "Not counted: what each row keeps besides its Jacobian for the gradient -- the "
             "dF/d|V| column of every generator's target bus, the rows pinned, the gen_p "
             "corrections. It grows with the number of voltage-regulated buses and is "
             "usually a fraction of the Jacobians.")
        .def("dim_J", &T::dim_J,
             "Dimension of the augmented Newton-Raphson system -- the length of one "
             "cotangent handed to solve_JT, and of one row of its result. 0 until a "
             "compute() that kept the Jacobians.")
        .def("get_theta_col_of_bus", &T::get_theta_col_of_bus,
             "For each grid bus (same numbering as the columns of get_voltages()), the column "
             "of the Jacobian holding its voltage-ANGLE unknown, or -1 where it has none (a "
             "the angle reference bus, a bus outside the solver). Where the angle part of that bus's "
             "cotangent goes in solve_JT's input.")
        .def("get_vm_col_of_bus", &T::get_vm_col_of_bus,
             "Same as get_theta_col_of_bus for the voltage-MAGNITUDE unknown: -1 at a bus whose "
             "magnitude is held fixed (a PV bus, unless a generator contingency or an outer loop "
             "may release it).")
        .def("get_p_row_of_bus", &T::get_p_row_of_bus,
             "For each grid bus, the row of the Jacobian holding its ACTIVE power mismatch "
             "equation, or -1 where it has none. Where that bus's active injection gradient is "
             "read out of solve_JT's result.")
        .def("get_q_row_of_bus", &T::get_q_row_of_bus,
             "Same as get_p_row_of_bus for the REACTIVE power mismatch equation.")
        .def("get_gen_v_target_bus", &T::get_gen_v_target_bus,
             "Per generator, the GRID bus whose voltage magnitude its ``gen_v`` set-point "
             "actually fixes -- or -1 where it fixes none, which is where its gradient is "
             "zero.\n\n"
             "A generator fixes nothing when it is disconnected, not regulating, or "
             "treated as off; when the bus it regulates is pinned by an SVC, an hvdc "
             "converter station or a storage unit (whose set-point no batch moves); or when that bus keeps "
             "a magnitude unknown because a voltage-control group holds it (a remote "
             "regulator): its ``gen_v`` is then the group's set-point, and its gradient "
             "is read at the group's voltage row instead -- see get_gen_v_vc_row.\n\n"
             "A bus the batch gives a magnitude unknown it may release (a generator "
             "contingency, the reactive limits outer loop) is a target too: its set-point "
             "reaches a row while it is pinned PV there, and nothing where it is PQ -- see "
             "get_gen_v_share_rows.")
        .def("get_gen_v_vc_row", &T::get_gen_v_vc_row,
             "Per generator, the Jacobian row of the voltage constraint "
             "``|V_reg| + sum s.Q_c - v_set = 0`` of the voltage-control group whose "
             "set-point its ``gen_v`` is (a generator regulating a bus a group holds: a "
             "remote regulator, or a local one on a group-controlled bus), -1 otherwise "
             "-- and -1 for a group holding another kind of unit, whose set-point no "
             "batch moves. ``dF_v/dv_set = -1``, so that generator's gradient is lambda at "
             "that row (times its get_gen_v_share), which gen_v_indirect_grad already "
             "returns; it has no direct half.")
        .def("get_gen_v_share", &T::get_gen_v_share,
             "How much of its bus' derivative each generator's ``gen_v`` carries: 1 where "
             "it is the only regulator of that bus (or of that voltage-control group), 1/n "
             "where n of them share it, 0 where it carries none (-1 in both "
             "get_gen_v_target_bus and get_gen_v_vc_row).\n\n"
             "Generators regulating one bus must be given the SAME set-point, so the loss "
             "is a function only on the diagonal ``v_1 = ... = v_n``; off it there is no "
             "value to compare against, because such a row is refused rather than solved "
             "differently. The partial derivative of one set-point with the others held "
             "fixed therefore does not exist, and these n numbers are not a gradient in "
             "the usual sense -- what exists is the derivative along the tie, and it is "
             "what they SUM to.\n\n"
             "Split equally because that is what behaves: tie them (one parameter driving "
             "the group, which is what the degree of freedom really is) and the chain rule "
             "adds the shares back to the true derivative; treat them as separate "
             "parameters and step on all of them, and they move together, so the iterate "
             "stays where the function is defined. And no generator is privileged by the "
             "order it happens to sit in.")
        .def("get_gen_v_share_rows", &T::get_gen_v_share_rows,
             "get_gen_v_share row by row, ``(n_scenarios, n_gen)``: 0 on a row where the "
             "generator's set-point reaches nothing -- its bus is PQ there, its "
             "voltage-control group lost its set-point (every controller held at a limit, or "
             "stranded), the row did not converge. What the DIRECT half of the ``gen_v`` "
             "gradient is weighted by (gen_v_indirect_grad already is). Requires "
             "`keep_jacobian`.")
        .def("gen_v_indirect_grad", &T::gen_v_indirect_grad, py::arg("lambda_"),
             "The indirect half of the ``gen_v`` gradient, ``(n_scenarios, n_gen)``: "
             "``-lambda^T dF/dv``, zero on a row that did not converge. For a generator "
             "fixing a bus magnitude (get_gen_v_target_bus) it is the dS/d|V| contraction; "
             "for one setting a voltage-control group's set-point (get_gen_v_vc_row) it "
             "is lambda at the group's voltage row, and the WHOLE gradient (zero on a row "
             "where that row lost its set-point); zero elsewhere. Each already carries its "
             "get_gen_v_share_rows. The dS/d|V| column is the row's own: its contingency, "
             "and the taps and sections its outer loops settled on.\n\n"
             "``lambda_`` is what solve_JT() returned for this batch, so the adjoint "
             "system is solved once and both halves of the gradient read it. The other "
             "half is direct -- the loss depends on `V_k = v_k . exp(j.theta_k)` "
             "explicitly -- and is `Re(conj(V_k/|V_k|) . dL/dV_k)`, the very quantity a PQ "
             "bus instead contributes to ``xbar``: a bus whose magnitude is an unknown "
             "hands it to the adjoint, a bus whose magnitude is a set-point hands it to "
             "that set-point's gradient.\n\n"
             "AC Newton-Raphson only; raises on a DC algorithm.")
        .def("gen_p_indirect_grad", &T::gen_p_indirect_grad, py::arg("lambda_"),
             "What the ``gen_p`` gradient owes beyond ``lambda[get_p_row_of_bus()[bus]] / "
             "sn_mva``, ``(n_scenarios, n_gen)``, zero but where an outer loop makes a unit's "
             "target P reach the solve otherwise: a unit frozen at a limit of its capability "
             "curve injects a reactive power that follows its P (the slope of that limit); a "
             "unit the distributed slack of NROuterDist_* holds at a bound is not moved by "
             "its set-point at all (this takes its P row back off). ``lambda_`` is what "
             "solve_JT() returned.")
        .def("load_p_indirect_grad", &T::load_p_indirect_grad, py::arg("lambda_"),
             "What the ``load_p`` gradient owes beyond ``-lambda[get_p_row_of_bus()[bus]] / "
             "sn_mva``, ``(n_scenarios, n_load)``: zero but for a load the distributed slack of "
             "NROuterDist_* holds at a bound, whose set-point moves nothing (this takes its P "
             "row back off). ``lambda_`` is what solve_JT() returned.")
        .def("sgen_p_indirect_grad", &T::sgen_p_indirect_grad, py::arg("lambda_"),
             "What the ``sgen_p`` gradient owes beyond ``lambda[get_p_row_of_bus()[bus]] / "
             "sn_mva``, ``(n_scenarios, n_sgen)``: zero but for a static generator the "
             "distributed slack of NROuterDist_* holds at a bound, whose set-point moves "
             "nothing (this takes its P row back off). ``lambda_`` is what solve_JT() returned.")
        .def("solve_JT", &T::solve_JT, py::arg("xbar"),
             "Solve the adjoint system ``J_i^T lambda_i = xbar_i`` of every row, and return "
             "lambda. Requires `keep_jacobian` to have been True during compute().\n\n"
             "`xbar` has shape (nb_rows, k * dim_J): one row per simulation, holding k "
             "cotangents of dim_J coefficients laid end to end. Differentiating a scalar loss "
             "uses k = 1; several directions are only needed for a full Jacobian, and cost one "
             "triangular solve each rather than one factorization each.\n\n"
             "lambda is the gradient with respect to the per-unit bus injection: its real part "
             "sits at get_p_row_of_bus()[bus], its imaginary part at get_q_row_of_bus()[bus]. "
             "Rows that did not converge come back as zeros -- see adjoint_row_ok().")
        .def("get_outer_trafo_admittances", &T::get_outer_trafo_admittances,
             "The transformers each row's outer loops left at another tap than the grid's, "
             "with the pi block they have there: ``(rows, trafo_ids, blocks)``, three aligned "
             "columns, ``blocks`` complex ``(n, 4)`` holding ``(y11, y12, y21, y22)`` in pu. "
             "What that row's flows are computed with; empty without outer loops, or when no "
             "loop moved a tap.")
        .def("adjoint_row_ok", [](const T & self){
                 const std::vector<char> & c = self.adjoint_row_ok();
                 return std::vector<bool>(c.begin(), c.end());
             },
             "Per row: True where the last solve_JT() actually solved that row's adjoint "
             "system. False for a row the batch never solved (it diverged, or a contingency "
             "islanded it), whose lambda is zero.")
        .def("adjoint_solver_stats", &T::adjoint_solver_stats,
             "Linear-solver counters and timings of the last solve_JT(), summed over its "
             "worker threads: how much of the backward pass went into refactorizing each "
             "row's Jacobian versus into the transposed solves themselves.");

    // ---- per-row results beyond the voltages ------------------------------------------
    // (nb_rows, nb_branch, 4), a copy: the C++ matrix is (nb_rows, 4 * nb_branch), row-major
    const auto branch_results_as_3d = [](const typename T::RealMat & mat){
        const py::ssize_t nb_rows = static_cast<py::ssize_t>(mat.rows());
        const py::ssize_t nb_branch = static_cast<py::ssize_t>(mat.cols() / 4);
        py::array_t<real_type> res({nb_rows, nb_branch, static_cast<py::ssize_t>(4)});
        if(mat.size() > 0) std::copy(mat.data(), mat.data() + mat.size(), res.mutable_data());
        return res;
    };
    cls
        .def("compute_branch_results",
             [branch_results_as_3d](T & self){ return branch_results_as_3d(self.compute_branch_results()); },
             "Active and reactive power at both ends of every branch, for every row of the last "
             "compute(), as an array of shape (nb_rows, nb_branch, 4): ``[..., 0]`` and "
             "``[..., 1]`` are P (MW) and Q (MVAr) entering the branch at side 1, ``[..., 2]`` "
             "and ``[..., 3]`` the same at side 2. Branches are numbered like get_flows: the "
             "lines, then the trafos.\n\n"
             "Computed with the formulas the grid uses after a single powerflow, so a row reads "
             "what get_line_res1/2 and get_trafo_res1/2 would after a one-at-a-time solve of "
             "it. A branch out of service -- in the grid, or disconnected by the row's own "
             "contingency -- reads 0, and so does every branch of a row that did not converge. "
             "In DC, Q is 0 and side 2 carries the opposite of side 1.")
        .def("get_branch_results",
             [branch_results_as_3d](const T & self){ return branch_results_as_3d(self.get_branch_results()); },
             "The array of the last compute_branch_results(), without computing it again.")
        .def("get_row_solve_times", &T::get_row_solve_times,
             "Per row of the last compute(): the time the algorithm reported for its solve, in "
             "seconds. 0 for a row never handed to the solver (skipped before it, as an "
             "islanding contingency is, or never reached).")
        .def_property("compute_gen_results",
                      [](const T & self){ return self.get_compute_gen_results(); },
                      [](T & self, bool val){ self.set_compute_gen_results(val); },
                      "Whether every converged row records the active and reactive output of every "
                      "generator (read with get_gen_results). Off by default. They follow the rules the "
                      "grid uses after a single powerflow: the setpoint plus the share of the "
                      "distributed slack for P; for Q the setpoint of a non-regulating machine, the "
                      "algorithm's own value for a controller it solved, or a share of the bus' "
                      "reactive residual proportional to each machine's reactive range. A generator "
                      "the row disconnects, or strands on a bus it masks, reads 0, and so does every "
                      "generator of a row that did not converge. Takes effect at the next compute().")
        .def("get_gen_results",
             [](const T & self){
                 const auto & mat = self.get_gen_results();
                 const py::ssize_t nb_rows = static_cast<py::ssize_t>(mat.rows());
                 const py::ssize_t nb_gen = static_cast<py::ssize_t>(mat.cols() / 2);
                 py::array_t<real_type> res({nb_rows, nb_gen, static_cast<py::ssize_t>(2)});
                 if(mat.size() > 0) std::copy(mat.data(), mat.data() + mat.size(), res.mutable_data());
                 return res;
             },
             "Generator results of the last compute(), shape (nb_rows, nb_gen, 2): ``[..., 0]`` is "
             "P (MW), ``[..., 1]`` is Q (MVAr, 0 in DC). Empty unless compute_gen_results was set "
             "before that compute().")
        .def("get_row_nb_iter", &T::get_row_nb_iter,
             "Per row of the last compute(): the number of iterations the algorithm reported "
             "(0 for a row never handed to the solver).")
        .def("get_row_errors", &T::get_row_errors,
             "Per row of the last compute(), the ErrorType the algorithm reported: why a row it "
             "solved did not converge (ErrorType.UnrealisticState, OuterLoopFailed, "
             "TooManyIterations, SingularMatrix, ...). ErrorType.NoError for a row that converged, "
             "and for a row never handed to the solver (see converged_mask()). Filled whatever "
             "compute_limit_violations says, and for every algorithm. "
             "ErrorType.ActivePowerUnbalanced for a row that converged with an active power "
             "mismatch above max_active_power_mismatch_mw (see get_active_power_mismatch): its "
             "voltages are kept, converged_mask() reads 1.")
        .def("get_active_power_balancing", &T::get_active_power_balancing,
             "Per row of the last compute(), the active power balancing (MW, generator "
             "convention): what the units that can join the slack absorbed, losses and set-point "
             "imbalance alike, as LSGrid.get_active_power_balancing for a single solve. NaN for a "
             "row with no converged solution.")
        .def("get_active_power_mismatch", &T::get_active_power_mismatch,
             "Per row of the last compute(), the part of the active power balancing no unit "
             "could take, left on the angle reference (MW, generator convention), as "
             "LSGrid.get_active_power_mismatch for a single solve. Above "
             "max_active_power_mismatch_mw, the row is ErrorType.ActivePowerUnbalanced (and "
             "carries an ACTIVE_POWER_UNBALANCED violation where violations are computed). NaN "
             "for a row with no converged solution.")
        .def_property("max_active_power_mismatch_mw", &T::get_max_active_power_mismatch_mw,
                      &T::set_max_active_power_mismatch_mw,
                      "What the active power mismatch of a row may reach before it is "
                      "ActivePowerUnbalanced (MW, finite and >= 0). The grid's own "
                      "(LSGrid.set_max_active_power_mismatch_mw) when the batch was built.")
        .def("get_row_linear_solver_stats", &T::get_row_linear_solver_stats,
             "Per row of the last compute(), what the linear solver ran for it (a "
             "LinearSolverStats): the counters are the row's own (what they grew by during "
             "its solve, while get_linear_solver_stats() sums the whole compute()), and so are "
             "the timers and min_rgrowth. All 0 for a row never handed to the solver. The "
             "timers of get_linear_solver_stats() cover the last solve only: sum these instead.")
        .def("get_row_J_dim", &T::get_row_J_dim,
             "Per row of the last compute(): the dimension of the Jacobian of its last Newton "
             "iteration (0 for a row never handed to the solver, or an algorithm without a "
             "Jacobian). The same on every row while the sparsity pattern is fixed.")
        .def("get_row_J_nnz", &T::get_row_J_nnz,
             "Per row of the last compute(): the number of nonzeros of that Jacobian.")
        .def("get_outer_results", &T::get_outer_results,
             "Per row of the last compute(), what the outer loops did (an OuterRowResult): "
             "only with an algorithm that runs them (NROuter_*), empty otherwise. Such an "
             "algorithm solves each row with the grid's outer loops (LSGrid.get_outer_loops), "
             "restarting them from the grid's own state; a row they leave UNSTABLE or FAILED "
             "does not converge. Its `converged` is the row's outcome: `status` is the loops' "
             "own, STABLE too on a row whose Newton diverged.");
}

/**
 * get_Ybus / get_dcYbus of one row: only where the admittance matrix varies per row
 * (ScenarioSweepCPP, ContingencyAnalysisCPP).
 */
template<class T, class... Opts>
void bind_row_ybus(py::class_<T, Opts...> & cls)
{
    cls
        // built by the call, so handed over to python rather than copied
        .def("get_Ybus", [](const T & self, Eigen::Index row, bool solver_numbering){
                 return sparse_to_scipy(self.template get_Ybus<>(row, solver_numbering));
             },
             py::arg("row"), py::arg("solver_numbering") = false,
             "The admittance matrix row `row` of the last compute() was solved with (AC "
             "algorithm only): the base one without the branches that row disconnects, and with "
             "the parameters it gives its branches (ScenarioSweep set_line_parameters / "
             "set_trafo_parameters). An entry "
             "only those branches contributed to is removed, not kept as an explicit zero, so "
             "the pattern is the one a one-at-a-time solve of that topology builds. Grid bus "
             "numbering, shape (total_bus, total_bus) like LSGrid.get_Ybus, or the solver one "
             "with `solver_numbering=True`.")
        .def("get_dcYbus", [](const T & self, Eigen::Index row, bool solver_numbering){
                 return sparse_to_scipy(self.template get_dcYbus<>(row, solver_numbering));
             },
             py::arg("row"), py::arg("solver_numbering") = false,
             "The DC counterpart of get_Ybus (DC algorithm only): the real Bbus of row `row`.");
}

/**
 * The interface shared by TimeSeriesCPP, InjectionSweepCPP and ScenarioSweepCPP: every
 * instantiation of BaseBatchSweep whose SbusPolicy varies (see
 * batch_algorithm/BaseBatchSweep.hpp). Templated on the instantiation rather than
 * copy-pasted so the three Python classes cannot drift apart.
 *
 * Deliberately does NOT bind compute_Vs()/get_sbuses(): those only exist on
 * TimeSeries/InjectionSweep (see bind_legacy_compute_vs below) -- ScenarioSweep never
 * had the old bundled-call API, so binding them unconditionally here would fail to
 * compile for it (the C++ side gates them out via SFINAE).
 */
template<class T, class... Opts>
void bind_batch_sweep_common(py::class_<T, Opts...> & cls)
{
    bind_batch_shared(cls);
    cls
        .def(py::init<const LSGrid &>())

        // solver control
        .def("change_algorithm", py::overload_cast<const AlgorithmType&>(&T::change_algorithm), DocLSGrid::change_algorithm.c_str())
        .def("change_algorithm", py::overload_cast<const std::string&>(&T::change_algorithm), DocLSGrid::change_algorithm_by_name.c_str())
        .def("change_solver", py::overload_cast<const AlgorithmType&>(&T::change_algorithm), "DEPRECATED: use 'change_algorithm' instead")
        .def("change_solver", py::overload_cast<const std::string&>(&T::change_algorithm), "DEPRECATED: use 'change_algorithm' instead")
        .def("available_default_algorithms", &T::available_default_algorithms, DocLSGrid::available_default_algorithms.c_str())
        .def("available_algorithm_names", &T::available_algorithm_names, DocLSGrid::available_algorithm_names.c_str())
        .def("get_algo_type", &T::get_algo_type, DocLSGrid::get_algo_type.c_str())
        .def("get_algo_name", &T::get_algo_name,
             "Registry name of the currently selected algorithm. Unlike get_algo_type(), stays "
             "meaningful for plugin solvers (and built-ins with no dedicated AlgorithmType member).")
        .def("get_algo_config", &T::get_algo_config,
             "Config (eg ScalingPolicyType / damping parameters) of the internal solver used for "
             "every step. Copied once from the grid model's own get_ac_algo_config() at "
             "construction time, then independent of it; re-apply with set_algo_config() if you "
             "change the grid model's config afterwards, or after change_algorithm().")
        .def("set_algo_config", &T::set_algo_config, py::arg("config"),
             "See get_algo_config().")

        // timers
        .def("total_time", &T::total_time, DocTimeSeries::total_time.c_str())
        .def("solver_time", &T::solver_time, DocTimeSeries::solver_time.c_str())
        .def("preprocessing_time", &T::preprocessing_time, DocTimeSeries::preprocessing_time.c_str())
        .def("amps_computation_time", &T::amps_computation_time, DocTimeSeries::amps_computation_time.c_str())
        .def("thread_init_time", &T::thread_init_time, DocTimeSeries::thread_init_time.c_str())
        .def("nb_solved", &T::nb_solved, DocTimeSeries::nb_solved.c_str())
        .def("nb_converged", &T::nb_converged, DocTimeSeries::nb_converged.c_str())
        .def("converged_mask", [](const T & self){
                 const std::vector<char> & c = self.converged_mask();  // char, not bool: see
                 // ContingencyAnalysis's own converged() binding below for why (disjoint
                 // multi-threaded writes into std::vector<bool> are not safe, it is bit-packed).
                 return std::vector<bool>(c.begin(), c.end());
             },
             DocTimeSeries::converged_mask.c_str())
        .def("get_angle_ref_bus", &T::get_angle_ref_bus, DocTimeSeries::get_angle_ref_bus.c_str())
        .def("get_row_angle_ref_bus", &T::get_row_angle_ref_bus, DocTimeSeries::get_row_angle_ref_bus.c_str())

        // status
        // `<>`: see the comment above modify_gen_p -- Clang (used for the macOS/arm64
        // wheels) rejects `&T::get_status` outright for a member function template
        // with no target type to deduce against, where GCC happens to accept it via
        // the default template argument. Always spell it out explicitly.
        .def("get_status", &T::template get_status<>, DocTimeSeries::get_status.c_str())
        .def("clear", &T::clear, DocTimeSeries::clear.c_str())
        .def("close", &T::clear, DocTimeSeries::clear.c_str())

        // new setter-based API (replaces the bundled compute_Vs call): build up the
        // per-step injection with as many of these as are relevant, then call
        // compute(). Any axis never set defaults to the grid's own target value,
        // broadcast across every row. All setters share one row-count lock: the
        // first one called fixes the number of simulations, every later one
        // (including set_contingency_lines/trafos on ScenarioSweep) is checked
        // against it immediately.
        // `&T::template modify_gen_p<>` (explicit empty template-argument list, with
        // the `template` disambiguator since T is itself a dependent name here): a
        // member function TEMPLATE's address cannot be taken via plain `&T::method`
        // in a context with no target type to deduce against (which is exactly what
        // pybind11's `.def(name, F&&, ...)` is -- it deduces `F` FROM this
        // expression, so there is nothing to deduce the SFINAE template parameter
        // against). `<>` forces the compiler to use the default template arguments
        // instead.
        .def("modify_gen_p", &T::template modify_gen_p<>, py::arg("gen_p"),
             "Per-step active generator setpoints, shape (n_simul, n_gen). See the class "
             "docstring: locks / checks the number of simulations against any other "
             "modify_* / set_contingency_* call already made on this object.")
        .def("modify_sgen_p", &T::template modify_sgen_p<>, py::arg("sgen_p"),
             "Per-step active static generator setpoints, shape (n_simul, n_sgen). "
             "See modify_gen_p().")
        .def("modify_load_p", &T::template modify_load_p<>, py::arg("load_p"),
             "Per-step active load setpoints, shape (n_simul, n_load). See modify_gen_p().")
        .def("modify_load_q", &T::template modify_load_q<>, py::arg("load_q"),
             "Per-step reactive load setpoints, shape (n_simul, n_load). See modify_gen_p().")
        .def("modify_gen_v", &T::template modify_gen_v<>, py::arg("gen_v"),
             "Per-step generator target voltage magnitude, shape (n_simul, n_gen), in pu "
             "(vm_pu), NOT kV. "
             "Unlike modify_gen_p/modify_sgen_p/modify_load_p/modify_load_q, this does NOT "
             "feed the injection (Sbus) -- it only re-seeds ``|V|`` at each voltage-regulating "
             "generator's regulated bus before that step's solve. See modify_gen_p() for "
             "the shared row-count-lock behavior.\n\n"
             "A bus has ONE voltage magnitude, so a row cannot ask one bus for two. Two "
             "cases are therefore refused -- such a row is not solved, and reports like "
             "any row skipped before the solver (``converged_mask`` False, zero voltages, "
             "no gradient) rather than silently taking whichever set-point was written "
             "last:\n\n"
             " - several generators regulating the same bus given different targets: give "
             "them the same one;\n"
             " - a generator whose regulated bus is also regulated by a voltage-mode SVC "
             "or an hvdc converter station, given anything other than THAT element's "
             "target.\n\n"
             "The second is a limitation, not just a rule: **only generator set-points "
             "vary per row**. There is no modify_svc_v and no modify_hvdc_v, so a "
             "generator sharing its regulated bus with either is effectively fixed for "
             "the whole sweep and its gen_v gradient is zero. See the TODO at the top of "
             "the changelog.")
        .def("compute", &T::compute, py::call_guard<py::gil_scoped_release>(),
             py::arg("Vinit"), py::arg("max_iter"), py::arg("tol"),
             "Run the batch: one powerflow per simulation, using whatever was set by "
             "modify_* (and, on ScenarioSweep, set_contingency_lines / "
             "set_contingency_trafos). Raises if nothing was ever set. ``tol`` is in MVA "
             "(not in per unit), as for LSGrid.ac_pf: it is divided by the grid's sn_mva "
             "before reaching the solver.")

        // results
        .def("compute_flows", [](T & self){ self.compute_flows(); return shared_mat_to_array(self.share_flows()); }, DocTimeSeries::compute_flows.c_str())
        .def("compute_power_flows", [](T & self){ self.compute_power_flows(); return shared_mat_to_array(self.share_power_flows()); }, DocTimeSeries::compute_power_flows.c_str())
        .def("get_flows", [](const T & self){ return shared_mat_to_array(self.share_flows()); }, DocTimeSeries::get_flows.c_str())
        .def("get_power_flows", [](const T & self){ return shared_mat_to_array(self.share_power_flows()); }, DocTimeSeries::get_power_flows.c_str())
        .def("get_voltages", [](const T & self){ return shared_mat_to_array(self.share_voltages()); }, DocTimeSeries::get_voltages.c_str())

        // nb_thread is bound for every one of these classes on purpose, even though
        // TimeSeriesCPP rejects any value but 1 (see the warning in its docstring): a
        // user who discovers the attribute gets an error message pointing at
        // InjectionSweepCPP/ScenarioSweepCPP, instead of an AttributeError that
        // explains nothing.
        .def_property("nb_thread",
                      [](const T & self){ return self.get_nb_thread(); },
                      [](T & self, int val){ self.set_nb_thread(val); },
                      DocTimeSeries::nb_thread.c_str());
}

/**
 * compute_Vs()/get_sbuses(): the legacy bundled-call API, kept (deprecated via
 * docstring only, not removed) on TimeSeriesCPP/InjectionSweepCPP for backwards
 * compatibility. Internally a thin wrapper around the 4 modify_* setters + compute().
 * NOT available on ScenarioSweepCPP -- it never had this call, see
 * bind_batch_sweep_common's own docstring above.
 */
template<class T, class... Opts>
void bind_legacy_compute_vs(py::class_<T, Opts...> & cls)
{
    cls
        .def("compute_Vs", &T::template compute_Vs<>, py::call_guard<py::gil_scoped_release>(),
             // Indented as the rest of the docstring: a line indented differently changes how
             // it is dedented, and the numpydoc sections are then no longer recognised.
             (DocTimeSeries::compute_Vs + "    .. warning::\n"
              "        Deprecated: prefer modify_gen_p / modify_sgen_p / modify_load_p / modify_load_q "
              "+ compute() instead.\n").c_str())
        .def("get_sbuses", [](const T & self){ return shared_mat_to_array(self.template share_sbuses<>()); }, DocTimeSeries::get_sbuses.c_str());
}

}  // namespace

namespace {

ViolationIncreaseThresholds violation_increase_thresholds(
    real_type flow_prop, real_type flow_abs, real_type high_voltage_prop, real_type high_voltage_abs,
    real_type low_voltage_prop, real_type low_voltage_abs)
{
    ViolationIncreaseThresholds res;
    res.flow_prop = flow_prop;
    res.flow_abs = flow_abs;
    res.high_voltage_prop = high_voltage_prop;
    res.high_voltage_abs = high_voltage_abs;
    res.low_voltage_prop = low_voltage_prop;
    res.low_voltage_abs = low_voltage_abs;
    return res;
}

py::dict violation_increase_thresholds_dict(const ViolationIncreaseThresholds & t)
{
    py::dict res;
    res["flow_prop"] = t.flow_prop;
    res["flow_abs"] = t.flow_abs;
    res["high_voltage_prop"] = t.high_voltage_prop;
    res["high_voltage_abs"] = t.high_voltage_abs;
    res["low_voltage_prop"] = t.low_voltage_prop;
    res["low_voltage_abs"] = t.low_voltage_abs;
    return res;
}

}  // namespace

void bind_batch(py::module_& m) {
    py::class_<OuterRowResult>(m, "OuterRowResult",
        "What the outer loops did on one row of a batch (see get_outer_results): how it ended, "
        "and, by element id, what it settled on that the grid does not say -- only what differs "
        "from the grid is listed. The statuses are the ones a solve of the row's own grid "
        "publishes (res_voltage_control_status, res_slack_status, res_standby_status), listed where "
        "they say more than the row's input: never REGULATING / NOT_REGULATING, SHARING / "
        "NO_SHARE, NO_STANDBY or IDLE.")
        .def_readonly("converged", &OuterRowResult::converged,
                      "Whether the row converged (as converged_mask()): False for a row whose Newton "
                      "diverged or that was never solved.")
        .def_readonly("status", &OuterRowResult::status,
                      "How the loops ended. Theirs only: STABLE too on a row whose Newton diverged, "
                      "or that was never solved (see `converged`).")
        .def_readonly("unrealistic_state", &OuterRowResult::unrealistic_state,
                      "Whether the realistic-voltage check rejected the row's state (the row is then "
                      "reported as LimitViolationType.UNREALISTIC_STATE, not DIVERGENCE).")
        .def_readonly("unrealistic_voltages", &OuterRowResult::unrealistic_voltages,
                      "The buses that check rejected (a list of UnrealisticVoltage), empty otherwise.")
        .def_readonly("failed_loop", &OuterRowResult::failed_loop)
        .def_readonly("nb_outer_iterations", &OuterRowResult::nb_outer_iterations)
        .def_readonly("nb_nr_iterations", &OuterRowResult::nb_nr_iterations,
                      "Newton iterations over every inner solve of the row.")
        .def_readonly("gen_target_p", &OuterRowResult::gen_target_p,
                      "(generator id, MW): the target a loop (DistributedSlack) moved it to.")
        .def_readonly("storage_target_p", &OuterRowResult::storage_target_p,
                      "(storage id, MW, load convention): the same for the storage units.")
        .def_readonly("load_target_p", &OuterRowResult::load_target_p,
                      "(load id, MW, load convention): the same for the loads.")
        .def_readonly("sgen_target_p", &OuterRowResult::sgen_target_p,
                      "(static generator id, MW): the same for the static generators.")
        .def_readonly("hvdc_regime", &OuterRowResult::hvdc_regime,
                      "(hvdc line id, regime) where AcHvdcAcEmulationLimits left it in another regime than "
                      "the line's status_droop.")
        .def_readonly("phase_tap", &OuterRowResult::phase_tap,
                      "(transformer id, position) of the phase taps PhaseControl moved.")
        .def_readonly("ratio_tap", &OuterRowResult::ratio_tap,
                      "(transformer id, position) of the ratio taps TransformerVoltageControl moved.")
        .def_readonly("shunt_sections", &OuterRowResult::shunt_sections,
                      "(shunt id, section count) ShuntVoltageControl settled on.")
        .def_readonly("gen_voltage_control_status", &OuterRowResult::gen_voltage_control_status,
                      "(generator id, VoltageControlStatus) of the generators ReactiveLimits held: AT_MIN_Q, "
                      "AT_MAX_Q, or AT_TARGET_Q (its robust mode).")
        .def_readonly("storage_voltage_control_status", &OuterRowResult::storage_voltage_control_status,
                      "The same for the storage units.")
        .def_readonly("svc_voltage_control_status", &OuterRowResult::svc_voltage_control_status,
                      "The same for the SVCs.")
        .def_readonly("station_1_voltage_control_status", &OuterRowResult::station_1_voltage_control_status,
                      "(hvdc line id, VoltageControlStatus): the same for the converter station at side 1.")
        .def_readonly("station_2_voltage_control_status", &OuterRowResult::station_2_voltage_control_status,
                      "The same for the converter station at side 2.")
        .def_readonly("gen_slack_status", &OuterRowResult::gen_slack_status,
                      "(generator id, SlackStatus) of the generators DistributedSlack left at a bound: "
                      "AT_LOWER_BOUND or AT_UPPER_BOUND.")
        .def_readonly("storage_slack_status", &OuterRowResult::storage_slack_status,
                      "The same for the storage units.")
        .def_readonly("load_slack_status", &OuterRowResult::load_slack_status,
                      "The same for the loads.")
        .def_readonly("sgen_slack_status", &OuterRowResult::sgen_slack_status,
                      "The same for the static generators.")
        .def_readonly("svc_standby_status", &OuterRowResult::svc_standby_status,
                      "(svc id, StandbyStatus) of the SVCs VoltageMonitoring switched on: ON_AT_LOW_SETPOINT or "
                      "ON_AT_HIGH_SETPOINT (svc_voltage_control_status says whether ReactiveLimits then held it).")
        .def_readonly("decisions_taken", &OuterRowResult::decisions_taken,
                      "(\"loop/ACTION\", count) of the row's trace entries marked taken, sorted by "
                      "name. Not only switches (eg \"ReactiveLimits/PV_TO_PQ\"): also checks that asked "
                      "for a re-solve without switching anything (\"DistributedSlack/UNITS_MOVED\"), "
                      "failures (\"FAIL_RESIDUE\") and the driver's \"SETTLED\", filed under the loop "
                      "it is about. To count switches, select their actions.")
        .def("__repr__", [](const OuterRowResult & self){
            std::ostringstream out;
            out << "OuterRowResult(converged=" << (self.converged ? "True" : "False")
                << ", status=" << static_cast<int>(self.status)
                << ", nb_outer_iterations=" << self.nb_outer_iterations
                << ", nb_nr_iterations=" << self.nb_nr_iterations << ")";
            return out.str();
        });
    py::enum_<ViolationElementType>(m, "ViolationElementType", DocContingencyAnalysis::ViolationElementType.c_str())
        .value("BUS", ViolationElementType::BUS)
        .value("LINE", ViolationElementType::LINE)
        .value("TRAFO", ViolationElementType::TRAFO)
        .value("GRID", ViolationElementType::GRID,
               "The whole grid / contingency, not a specific element (see LimitViolationType.NOT_SIMULATED "
               "/ LimitViolationType.DIVERGENCE).")
        .value("HVDC", ViolationElementType::HVDC,
               "An hvdc line, by its own id (see LimitViolationType.HIGH_P) -- also the release of "
               "one of its VSC stations frozen at a reactive limit (LimitViolationType."
               "LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q, `side` the station's end, see "
               "LSGrid.set_hvdc_can_be_pv), and the release of a line frozen at its active power "
               "limit (LimitViolationType.HVDC_AC_EMULATION_RELEASE, see "
               "LSGrid.set_hvdc_ac_emulation_frozen).")
        .value("GENERATOR", ViolationElementType::GENERATOR,
               "A generator, by its own id -- its ACTIVE power (LimitViolationType.LOW_P / "
               "HIGH_P) and, for a PQ machine flagged as pinned at a reactive limit, the "
               "voltage of the bus it would regulate (LimitViolationType.LOW_VOLTAGE_AT_MIN_Q "
               "/ HIGH_VOLTAGE_AT_MAX_Q) and, for a machine regulating a remote bus, the "
               "voltage of its own bus (LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL). "
               "A REGULATING machine's reactive violation is reported "
               "on the BUS instead, because how a bus' reactive power is divided between its "
               "machines is a modelling convention, while the active one is divided by the "
               "participation factors the caller chose.")
        .value("STORAGE", ViolationElementType::STORAGE,
               "A storage unit, by its own id -- the same statement as GENERATOR, since a "
               "storage unit takes a share of the distributed slack under the same rule.\n\n"
               "/!\\ `value` and `limit` are in the GENERATOR convention (positive = injected "
               "into the grid), like the unit's `min_q_mvar` / `max_q_mvar` and unlike its "
               "`target_p_mw` / `res_p_mw`, which lightsim2grid stores in the load "
               "convention.")
        .value("SVC", ViolationElementType::SVC,
               "A static var compensator, by its own id: an idle SVC flagged as carrying a "
               "standby automaton, which the voltage of the bus it regulates would switch on "
               "(LimitViolationType.LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY), or a "
               "fixed-Q SVC flagged as frozen at a reactive limit (LSGrid.set_svc_can_be_pv) "
               "that would regulate again (LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q).")
        .value("LOAD", ViolationElementType::LOAD,
               "A load, by its own id: one that can join the slack, which the DistributedSlack "
               "outer loop parked at a bound of its active range or released (an OuterDecision "
               "PARK / UNPARK; `value` and `limit` in the GENERATOR convention).")
        .value("SGEN", ViolationElementType::SGEN,
               "A static generator, by its own id: see LOAD.");

    py::enum_<LimitViolationType>(m, "LimitViolationType", DocContingencyAnalysis::LimitViolationType.c_str())
        .value("LOW_VOLTAGE", LimitViolationType::LOW_VOLTAGE)
        .value("HIGH_VOLTAGE", LimitViolationType::HIGH_VOLTAGE)
        .value("CURRENT", LimitViolationType::CURRENT)
        .value("NOT_SIMULATED", LimitViolationType::NOT_SIMULATED,
               "A pre-check (graph connectivity) skipped this contingency: the solver was never "
               "invoked (element_type is ViolationElementType.GRID).")
        .value("LOW_Q", LimitViolationType::LOW_Q,
               "The reactive power the machines holding a BUS' voltage had to produce went "
               "BELOW the sum of what they can absorb (element_type is "
               "ViolationElementType.BUS). "
               "Category PHYSICAL: a machine cannot absorb reactive power it does not have, so "
               "the converged solution is not a state the grid can reach. Reported by "
               "compute_physical_violations, never enforced.")
        .value("HIGH_Q", LimitViolationType::HIGH_Q,
               "The reactive power the machines holding a BUS' voltage had to produce went "
               "ABOVE the sum of what they can produce (element_type is "
               "ViolationElementType.BUS). "
               "Category PHYSICAL, see LOW_Q. Reported by compute_physical_violations, never "
               "enforced.")
        .value("HIGH_P", LimitViolationType::HIGH_P,
               "The active power of an angle-droop (\"AC emulation\") hvdc line left what its "
               "converters can transmit (element_type is ViolationElementType.HVDC). `side` "
               "says which direction and therefore which limit: 1 for 1 -> 2 against "
               "pmax_1to2_mw, 2 for the other way against pmax_2to1_mw. Category PHYSICAL: an "
               "hvdc converter does not transmit more than it can, its own control saturates "
               "first (which is what status_droop models). Reported by "
               "compute_physical_violations, never enforced.\n\n"
               "Also reported on a GENERATOR or a STORAGE unit (element_type "
               "ViolationElementType.GENERATOR / STORAGE, `side` unused): the distributed "
               "slack -- solved inside the Jacobian, by participation factors that know "
               "nothing about limits -- asked a machine for more than its max_p_mw.")
        .value("LOW_P", LimitViolationType::LOW_P,
               "The distributed slack pushed a generator's or a storage unit's active power "
               "BELOW its min_p_mw (element_type is ViolationElementType.GENERATOR / "
               "STORAGE). Category PHYSICAL, see "
               "HIGH_P: a machine does not deliver power it does not have, so the converged "
               "solution assumes a distribution that cannot happen -- which is exactly what "
               "OpenLoadFlow's DistributedSlack outer loop re-shares. Reported by "
               "compute_physical_violations, never enforced.")
        .value("DIVERGENCE", LimitViolationType::DIVERGENCE,
               "The solver was invoked for this contingency but did not converge: it reached its "
               "iteration limit (ErrorType.TooManyIterations, also for outer loops left UNSTABLE) or "
               "met an infinite value (element_type is ViolationElementType.GRID). The other ways a "
               "solve can fail have their own type: UNREALISTIC_STATE, OUTER_LOOP_FAILED, "
               "SOLVER_FAILED.")
        .value("UNREALISTIC_STATE", LimitViolationType::UNREALISTIC_STATE,
               "The Newton converged, but the outer loops' realistic-voltage check rejected the "
               "state (ErrorType.UnrealisticState, see OuterLoopDriverParams.min_realistic_voltage / "
               "max_realistic_voltage), as OpenLoadFlow's UNREALISTIC_STATE. One entry with "
               "element_type ViolationElementType.GRID, followed by one ViolationElementType.BUS "
               "entry per bus outside the band: `value` its voltage and `limit` the bound it "
               "crossed, both in kV. Category SOLVER.")
        .value("OUTER_LOOP_FAILED", LimitViolationType::OUTER_LOOP_FAILED,
               "An outer loop declared the solve failed (ErrorType.OuterLoopFailed, eg a slack that "
               "could not be distributed with fail_on_residue; OuterRowResult.failed_loop names it). "
               "element_type is ViolationElementType.GRID. Category SOLVER.")
        .value("SOLVER_FAILED", LimitViolationType::SOLVER_FAILED,
               "The linear solver failed (ErrorType.SingularMatrix, SolverAnalyze, SolverFactor, "
               "SolverReFactor, SolverSolve) or the algorithm could not run, as OpenLoadFlow's "
               "SOLVER_FAILED. element_type is ViolationElementType.GRID. Category SOLVER.")
        .value("ACTIVE_POWER_UNBALANCED", LimitViolationType::ACTIVE_POWER_UNBALANCED,
               "The row converged, but part of its active power balancing went to buses where no "
               "unit could take it -- the angle reference when no unit able to join the slack is "
               "left (ErrorType.ActivePowerUnbalanced): power the grid model cannot account for. "
               "Reported when its magnitude is above max_active_power_mismatch_mw. element_type is "
               "ViolationElementType.GRID, `value` the mismatch (MW, > 0 when the grid lacks "
               "production) and `limit` the threshold. Category PHYSICAL: the voltages are a "
               "solution, of a grid with an injection no element makes. Reported by "
               "compute_limit_violations and compute_physical_violations alike.")
        .value("BATCH_UNSUPPORTED", LimitViolationType::BATCH_UNSUPPORTED,
               "The batch does not support what this contingency trips (eg a static var "
               "compensator with a standby automaton): it was left out of the batch instead of failing the whole "
               "compute(). Unlike NOT_SIMULATED, a one-off solve of it is possible. "
               "get_batch_unsupported_reasons() says why, per row (element_type is "
               "ViolationElementType.GRID).")
        .value("LOW_VOLTAGE_AT_MIN_Q", LimitViolationType::LOW_VOLTAGE_AT_MIN_Q,
               "A PQ generator flagged as pinned at its MINIMUM reactive power (see "
               "LSGrid.set_gen_can_be_pv) whose regulated bus sits BELOW the target it would "
               "hold (element_type is ViolationElementType.GENERATOR): it absorbs too much for "
               "that target, and OpenLoadFlow's ReactiveLimits loop would switch it back to PV "
               "-- the PQ -> PV direction, the mirror of LOW_Q / HIGH_Q. Category CONTROL: "
               "the converged solution assumes a control the loop would not leave in place. "
               "`value` the regulated voltage and `limit` the target, both in kV; the 'LOW' in "
               "the name says the value is below the limit. Reported by "
               "compute_physical_violations, never enforced. Also reported on an SVC "
               "(element_type ViolationElementType.SVC) flagged with LSGrid.set_svc_can_be_pv, "
               "frozen at the absorbing end of its susceptance range.")
        .value("HIGH_VOLTAGE_AT_MAX_Q", LimitViolationType::HIGH_VOLTAGE_AT_MAX_Q,
               "The mirror of LOW_VOLTAGE_AT_MIN_Q: a PQ generator flagged as pinned at its "
               "MAXIMUM reactive power whose regulated bus sits ABOVE the target it would hold "
               "(element_type is ViolationElementType.GENERATOR, `value` above `limit`, both "
               "in kV). Category CONTROL. Reported by compute_physical_violations, never "
               "enforced.")
        .value("LOW_VOLTAGE_SVC_STANDBY", LimitViolationType::LOW_VOLTAGE_SVC_STANDBY,
               "A non-regulating SVC flagged as left idle under its standby automaton (see "
               "LSGrid.set_svc_standby) whose regulated bus sits BELOW the automaton's low "
               "voltage threshold (element_type is ViolationElementType.SVC): OpenLoadFlow's "
               "MonitoringVoltageOuterLoop would switch it to voltage control. Category "
               "CONTROL, like LOW_VOLTAGE_AT_MIN_Q: the converged solution assumes a control the "
               "loop would not leave in place. `value` the regulated voltage and `limit` the "
               "threshold, both in kV (value below limit). Reported by "
               "compute_physical_violations, never enforced.")
        .value("HIGH_VOLTAGE_SVC_STANDBY", LimitViolationType::HIGH_VOLTAGE_SVC_STANDBY,
               "The mirror of LOW_VOLTAGE_SVC_STANDBY: the regulated bus sits ABOVE the "
               "automaton's high voltage threshold (element_type is ViolationElementType.SVC, "
               "`value` above `limit`, both in kV). Category CONTROL. Reported by "
               "compute_physical_violations, never enforced.")
        .value("LOW_VOLTAGE_REMOTE_CONTROL", LimitViolationType::LOW_VOLTAGE_REMOTE_CONTROL,
               "A generator regulating a REMOTE bus whose own bus sits BELOW the realistic range "
               "of the ReactiveLimits loop (element_type is "
               "ViolationElementType.GENERATOR): OpenLoadFlow's ReactiveLimits loop, in its "
               "robust remote voltage control mode, would switch it to PQ at its target "
               "reactive power. Category PHYSICAL: a controller's own bus at that voltage is a "
               "state the equipment is not meant to reach. `value` the "
               "generator's own bus voltage and `limit` the bound, both in kV (value below "
               "limit). Reported by compute_physical_violations, never enforced.")
        .value("HIGH_VOLTAGE_REMOTE_CONTROL", LimitViolationType::HIGH_VOLTAGE_REMOTE_CONTROL,
               "The mirror of LOW_VOLTAGE_REMOTE_CONTROL: the generator's own bus sits ABOVE the "
               "realistic range (element_type is ViolationElementType.GENERATOR, `value` above "
               "`limit`, both in kV). Category PHYSICAL. Reported by "
               "compute_physical_violations, never enforced.")
        .value("HVDC_AC_EMULATION_RELEASE", LimitViolationType::HVDC_AC_EMULATION_RELEASE,
               "An angle-droop (AC emulation) hvdc line an outer loop froze at its active power "
               "limit (LSGrid.set_hvdc_ac_emulation_frozen) whose droop would now ask for LESS "
               "than that limit (element_type is ViolationElementType.HVDC, `side` the direction "
               "it is frozen in): OpenLoadFlow's AcHvdcAcEmulationLimits loop would leave it in "
               "AC emulation. Category CONTROL. `value` the flow its droop asks for in that "
               "direction and `limit` the limit, both in MW (value below limit). Reported by "
               "compute_physical_violations, never enforced.")
        .value("SLACK_MISMATCH", LimitViolationType::SLACK_MISMATCH,
               "The active power the angle reference bus absorbed is above OpenLoadFlow's "
               "slackBusPMaxMismatch (element_type is ViolationElementType.GRID): its "
               "DistributedSlack loop would share it on the units taking part in the slack. "
               "Category CONTROL. `value` the mismatch (MW, positive when the units must "
               "inject more) and `limit` the threshold.")
        .value("PHASE_CONTROL_P", LimitViolationType::PHASE_CONTROL_P,
               "A transformer whose phase tap changer regulates the active power through its side "
               "`side` off its target by more than its deadband (element_type TRAFO): OpenLoadFlow's "
               "PhaseControl loop would move the shift. Category CONTROL. `value` that active power "
               "and `limit` the target, MW.")
        .value("PHASE_LIMITER_CURRENT", LimitViolationType::PHASE_LIMITER_CURRENT,
               "A transformer whose phase tap changer limits the current through its side `side` "
               "above that limit (element_type TRAFO): the PhaseControl loop would move the tap. "
               "Category CONTROL. `value` the current and `limit` the limit, A.")
        .value("TRANSFORMER_VOLTAGE_DEADBAND", LimitViolationType::TRANSFORMER_VOLTAGE_DEADBAND,
               "A bus whose voltage transformers regulate (and no generator does) off their target by "
               "more than half their deadband (element_type BUS): OpenLoadFlow's TransformerVoltageControl "
               "loop would move the taps. Category CONTROL. `value` the voltage and `limit` the target, kV.")
        .value("SHUNT_VOLTAGE_CONTROL", LimitViolationType::SHUNT_VOLTAGE_CONTROL,
               "A bus whose voltage shunts regulate (and no generator nor transformer does) off its target "
               "by more than half the deadband (element_type BUS): OpenLoadFlow's ShuntVoltageControl loop "
               "would switch sections. Category CONTROL. `value` the voltage and `limit` the target, kV.");

    py::enum_<ViolationCategory>(m, "ViolationCategory",
        "What KIND of statement a LimitViolation is -- a property of its violation_type, and "
        "the first thing to read: the four kinds do not mean the same thing and must not be "
        "acted on the same way.")
        .value("OPERATIONAL", ViolationCategory::OPERATIONAL,
               "A limit chosen by an operator, which the grid CAN leave: a bus outside its "
               "voltage range, a branch above its current rating. The solution is a state the "
               "grid can reach -- it is just a state nobody wants to sit in, and things "
               "eventually break. LOW_VOLTAGE, HIGH_VOLTAGE, CURRENT.")
        .value("PHYSICAL", ViolationCategory::PHYSICAL,
               "A limit of the equipment itself, which nothing can leave. A violation here says "
               "the converged solution is NOT physically realizable, whatever anyone decides: "
               "the control it assumes (a voltage set-point held by machines that would have to "
               "produce reactive power they do not have, an hvdc converter transmitting more "
               "than it can, a distributed slack asking a machine for power it does not have) "
               "cannot happen. A statement about the model's assumptions, not about how the "
               "grid is operated. LOW_Q, HIGH_Q, LOW_P, HIGH_P, LOW_VOLTAGE_REMOTE_CONTROL, "
               "HIGH_VOLTAGE_REMOTE_CONTROL.")
        .value("SOLVER", ViolationCategory::SOLVER,
               "Not a limit at all: what the solver did. A divergence in particular says "
               "nothing about the grid -- the state may be perfectly feasible and the algorithm "
               "simply failed to find it, or there may be no solution; this does not "
               "distinguish the two. NOT_SIMULATED, DIVERGENCE.")
        .value("CONTROL", ViolationCategory::CONTROL,
               "Not a limit either: a control or an automaton whose action the solution did not "
               "apply, so a set-point is not followed. The equipment could do it -- an idle "
               "standby SVC its automaton would switch on, a unit frozen at a reactive limit "
               "that could hold its set-point again, a saturated hvdc droop that would release, "
               "a slack mismatch the units could take -- and an outer loop would. The state is "
               "reachable; it is not the one the controls would settle in. "
               "LOW_VOLTAGE_AT_MIN_Q, HIGH_VOLTAGE_AT_MAX_Q, LOW_VOLTAGE_SVC_STANDBY, "
               "HIGH_VOLTAGE_SVC_STANDBY, HVDC_AC_EMULATION_RELEASE, SLACK_MISMATCH, PHASE_CONTROL_P, "
               "PHASE_LIMITER_CURRENT, TRANSFORMER_VOLTAGE_DEADBAND, SHUNT_VOLTAGE_CONTROL.");

    m.def("violation_category", &violation_category, py::arg("violation_type"),
          "The ViolationCategory of a LimitViolationType. Every type has exactly one.");

    py::class_<LimitViolation>(m, "LimitViolation", DocContingencyAnalysis::LimitViolation.c_str())
        .def_readonly("element_type", &LimitViolation::element_type, DocContingencyAnalysis::element_type.c_str())
        .def_readonly("element_id", &LimitViolation::element_id, DocContingencyAnalysis::element_id.c_str())
        .def_readonly("side", &LimitViolation::side, DocContingencyAnalysis::side.c_str())
        .def_readonly("violation_type", &LimitViolation::violation_type, DocContingencyAnalysis::violation_type.c_str())
        .def_readonly("value", &LimitViolation::value, DocContingencyAnalysis::value.c_str())
        .def_readonly("limit", &LimitViolation::limit, DocContingencyAnalysis::limit.c_str())
        .def_readonly("name", &LimitViolation::name, DocContingencyAnalysis::violation_name.c_str())
        .def_property_readonly("category", &LimitViolation::category,
             "The ViolationCategory of this violation, ie what kind of statement it is: a "
             "limit the grid may leave (OPERATIONAL), one it cannot (PHYSICAL), a control the "
             "solution does not apply (CONTROL), or the solver's own verdict (SOLVER). Derived "
             "from violation_type.");

    // TimeSeriesCPP, InjectionSweepCPP and ScenarioSweepCPP are three instantiations
    // of the same C++ template (see batch_algorithm/BaseBatchSweep.hpp): same
    // per-step injection inputs, same results -- they differ in how each step is
    // initialized (TimeSeries/InjectionSweep) and in whether a contingency also
    // varies per step (ScenarioSweep). Everything but the class docstring and
    // `init_from_n_powerflow` is bound by the shared helpers above.
    py::class_<TimeSeries> time_series(m, "TimeSeriesCPP", DocTimeSeries::TimeSeries.c_str());
    bind_batch_sweep_common(time_series);
    bind_legacy_compute_vs(time_series);
    time_series
        .def_property("init_from_n_powerflow",
                      [](const TimeSeries & self){ return self.get_init_from_n_powerflow(); },
                      [](TimeSeries & self, bool val){ self.set_init_from_n_powerflow(val); },
                      DocTimeSeries::init_from_n_powerflow.c_str());

    // ContinuationSweepCPP: a SIBLING of the four BaseBatchSweep instantiations, not
    // a fifth one -- see batch_algorithm/ContinuationSweep.hpp for why. It shares the
    // base class (and therefore the one-analyze-per-run guarantee, the timers and the
    // result accessors) but decides its own rows, so it has its own binding block
    // rather than going through bind_batch_sweep_common.
    py::class_<ContinuationSweep>(m, "ContinuationSweepCPP",
        "Continuation powerflow: traces the solution curve from the grid's own "
        "injection state (lambda = 0) to a target one (lambda = 1), and stops at the "
        "voltage-collapse 'nose' or at a requested lambda.\n\n"
        "Set the target with set_target_load_p / set_target_load_q / set_target_gen_p "
        "/ set_target_sgen_p (any axis left unset stays at the grid's own values), "
        "then call compute(). The option names follow MATPOWER's cpf.* so a runcpf "
        "user is on familiar ground. Newton-Raphson algorithms only.\n\n"
        "Prefer the `lightsim2grid.continuationPowerflow.ContinuationPowerFlow` "
        "wrapper, which builds the target from a loading factor and per-load / "
        "per-generator steering vectors.")
        .def(py::init<const LSGrid &>())

        // solver control
        .def("change_algorithm", py::overload_cast<const AlgorithmType&>(&ContinuationSweep::change_algorithm), DocLSGrid::change_algorithm.c_str())
        .def("change_algorithm", py::overload_cast<const std::string&>(&ContinuationSweep::change_algorithm), DocLSGrid::change_algorithm_by_name.c_str())
        .def("available_default_algorithms", &ContinuationSweep::available_default_algorithms, DocLSGrid::available_default_algorithms.c_str())
        .def("get_algo_type", &ContinuationSweep::get_algo_type, DocLSGrid::get_algo_type.c_str())
        .def("get_algo_name", &ContinuationSweep::get_algo_name, "Registry name of the selected algorithm.")
        .def("get_algo_config", &ContinuationSweep::get_algo_config, "Config of the internal solver.")
        .def("set_algo_config", &ContinuationSweep::set_algo_config, py::arg("config"), "See get_algo_config().")

        // the target state
        .def("set_target_gen_p", &ContinuationSweep::set_target_gen_p, py::arg("gen_p"),
             "Target active generator setpoints (n_gen,), in MW. Unset means 'unchanged'.")
        .def("set_target_sgen_p", &ContinuationSweep::set_target_sgen_p, py::arg("sgen_p"),
             "Target active static-generator setpoints (n_sgen,), in MW. Unset means 'unchanged'.")
        .def("set_target_load_p", &ContinuationSweep::set_target_load_p, py::arg("load_p"),
             "Target active load setpoints (n_load,), in MW. Unset means 'unchanged'.")
        .def("set_target_load_q", &ContinuationSweep::set_target_load_q, py::arg("load_q"),
             "Target reactive load setpoints (n_load,), in MVAr. Unset means 'unchanged'.")
        .def("clear_target", &ContinuationSweep::clear_target, "Forget every target axis set so far.")

        // options (MATPOWER cpf.* names and defaults)
        .def_property("step", &ContinuationSweep::get_step, &ContinuationSweep::set_step,
                      "Nominal continuation step, as an arc length along the unit tangent "
                      "(MATPOWER cpf.step, default 0.05).")
        .def_property("step_min", &ContinuationSweep::get_step_min, &ContinuationSweep::set_step_min,
                      "Smallest step the corrector-failure retry may shrink to; failing at this "
                      "step ends the curve (MATPOWER cpf.step_min, default 1e-4).")
        .def_property("step_max", &ContinuationSweep::get_step_max, &ContinuationSweep::set_step_max,
                      "Largest step the adaptation may grow to (MATPOWER cpf.step_max, default 0.2).")
        .def_property("adapt_step", &ContinuationSweep::get_adapt_step, &ContinuationSweep::set_adapt_step,
                      "Adapt the step to the predictor's error (MATPOWER cpf.adapt_step, default False).")
        .def_property("adapt_step_damping", &ContinuationSweep::get_adapt_step_damping, &ContinuationSweep::set_adapt_step_damping,
                      "Damping of the step adaptation (MATPOWER cpf.adapt_step_damping, default 0.7).")
        .def_property("adapt_step_tol", &ContinuationSweep::get_adapt_step_tol, &ContinuationSweep::set_adapt_step_tol,
                      "Target predictor error the adaptation aims at (MATPOWER cpf.adapt_step_tol, default 1e-3).")
        .def_property("nose_tol", &ContinuationSweep::get_nose_tol, &ContinuationSweep::set_nose_tol,
                      "The curve is declared at the nose when the tangent's lambda component falls "
                      "below this (MATPOWER cpf.nose_tol, default 1e-5). Note that this "
                      "parameterisation makes that component strictly positive, tending to zero at "
                      "the nose -- it is a threshold, never a sign change.")
        .def_property("stop_at_lam", &ContinuationSweep::get_stop_at_lam, &ContinuationSweep::set_stop_at_lam,
                      "Stop once lambda reaches this value (MATPOWER's numeric cpf.stop_at). "
                      "Non-positive (the default) means 'trace until the nose'.")
        .def_property("max_steps", &ContinuationSweep::get_max_steps, &ContinuationSweep::set_max_steps,
                      "Hard cap on the number of traced points (default 1000).")
        .def_property("exact_tangent", &ContinuationSweep::get_exact_tangent, &ContinuationSweep::set_exact_tangent,
                      "Rebuild and refactorize the Jacobian at each converged point before taking "
                      "its tangent (default False). Off, the tangent uses the factorization the "
                      "corrector left standing, which is one NR iterate behind the converged point.")

        .def("compute", &ContinuationSweep::compute, py::call_guard<py::gil_scoped_release>(),
             py::arg("Vinit"), py::arg("max_iter"), py::arg("tol"),
             "Trace the curve. Raises if the target is identical to the base state, or if "
             "the selected algorithm is not Newton-Raphson based. ``tol`` is in MVA (not in "
             "per unit), as for LSGrid.ac_pf, for the base case and every corrector alike.")

        // results
        .def("get_status", &ContinuationSweep::get_status,
             "1 if the curve reached its requested end (the nose, or stop_at_lam), 0 otherwise.")
        .def("get_msg", &ContinuationSweep::get_msg, "Why the run stopped, in words.")
        .def("get_angle_ref_bus", &ContinuationSweep::get_angle_ref_bus,
             "The angle reference bus (gridmodel id) every traced point's angles are measured "
             "from: the one the user set on the grid (LSGrid.set_angle_ref_bus), or else the one "
             "the rule chooses, as for a one-off ac_pf. -1 when no point was traced (before a "
             "compute(), or a diverged base case).")
        .def("nb_points", &ContinuationSweep::nb_points,
             "Number of traced points, the base case included.")
        .def("get_lam", &ContinuationSweep::get_lam, py::return_value_policy::reference_internal,
             "Lambda at each traced point; lam[0] == 0 is the base case, lam == 1 the target.")
        .def("get_tangent_lam", &ContinuationSweep::get_tangent_lam, py::return_value_policy::reference_internal,
             "The tangent's lambda component at each point, in (0, 1]; it tends to 0 at the "
             "nose. The last point has none and reads 0.")
        .def("get_lam_max", &ContinuationSweep::get_lam_max, "Largest lambda reached.")
        .def("nb_retries", &ContinuationSweep::nb_retries,
             "How many times a corrector failed and the step had to be halved.")
        .def("get_direction_solver", &ContinuationSweep::get_direction_solver, py::return_value_policy::reference_internal,
             "The direction actually used (Sbus_target - Sbus_base), in solver bus ordering "
             "and per unit.")
        .def("get_voltages", [](const ContinuationSweep & self){ return shared_mat_to_array(self.share_voltages()); }, DocTimeSeries::get_voltages.c_str())
        .def("compute_flows", [](ContinuationSweep & self){ self.compute_flows(); return shared_mat_to_array(self.share_flows()); }, DocTimeSeries::compute_flows.c_str())
        .def("compute_power_flows", [](ContinuationSweep & self){ self.compute_power_flows(); return shared_mat_to_array(self.share_power_flows()); }, DocTimeSeries::compute_power_flows.c_str())
        .def("get_flows", [](const ContinuationSweep & self){ return shared_mat_to_array(self.share_flows()); }, DocTimeSeries::get_flows.c_str())
        .def("get_power_flows", [](const ContinuationSweep & self){ return shared_mat_to_array(self.share_power_flows()); }, DocTimeSeries::get_power_flows.c_str())

        // timers / counters
        .def("total_time", &ContinuationSweep::total_time, DocTimeSeries::total_time.c_str())
        .def("solver_time", &ContinuationSweep::solver_time, DocTimeSeries::solver_time.c_str())
        .def("preprocessing_time", &ContinuationSweep::preprocessing_time, DocTimeSeries::preprocessing_time.c_str())
        .def("nb_solved", &ContinuationSweep::nb_solved, DocTimeSeries::nb_solved.c_str())
        .def("nb_converged", &ContinuationSweep::nb_converged, DocTimeSeries::nb_converged.c_str())
        .def("get_linear_solver_stats", &ContinuationSweep::get_linear_solver_stats,
             "Linear-solver counters for the whole curve. nb_analyze must be 1 however many "
             "points were traced -- that is the entire reason a continuation belongs in the "
             "batch layer. More than 1 means something changed the Jacobian's sparsity.")
        .def("clear", &ContinuationSweep::clear, DocTimeSeries::clear.c_str())
        .def("close", &ContinuationSweep::clear, DocTimeSeries::clear.c_str())

        // bound although any value but 1 is rejected, for the same reason TimeSeriesCPP
        // binds it: a user who finds the attribute gets an explanation instead of an
        // AttributeError. The points of a curve are chained, so there is nothing to split.
        .def("set_nb_thread", &ContinuationSweep::set_nb_thread, py::arg("nb_thread"),
             "Always 1: the points of a continuation are chained (each is predicted from "
             "the previous one's tangent), so the curve cannot be split over threads.")
        .def_property("nb_thread",
                      [](const ContinuationSweep & self){ return self.get_nb_thread(); },
                      [](ContinuationSweep & self, int val){ self.set_nb_thread(val); },
                      DocTimeSeries::nb_thread.c_str());

    py::class_<InjectionSweep> injection_sweep(m, "InjectionSweepCPP", DocInjectionSweep::InjectionSweep.c_str());
    bind_batch_sweep_common(injection_sweep);
    bind_legacy_compute_vs(injection_sweep);
    injection_sweep
        .def_property("init_from_n_powerflow",
                      [](const InjectionSweep & self){ return self.get_init_from_n_powerflow(); },
                      [](InjectionSweep & self, bool val){ self.set_init_from_n_powerflow(val); },
                      DocInjectionSweep::init_from_n_powerflow.c_str());

    // ScenarioSweepCPP: the 4th instantiation -- varies both the injection AND a
    // contingency (line/trafo disconnection) per row, independently, row-aligned.
    py::class_<ScenarioSweep, std::shared_ptr<ScenarioSweep> > scenario_sweep(m, "ScenarioSweepCPP",
        "Batch powerflow varying both the injection AND a contingency per simulation, "
        "row-aligned: row i of every modify_* input is solved together with row i of "
        "set_contingency_lines / set_contingency_trafos. Build up the batch with "
        "modify_gen_p / modify_sgen_p / modify_load_p / modify_load_q and "
        "set_contingency_lines / set_contingency_trafos (any axis never set defaults "
        "to the grid's own state for every row), then call compute(). Unlike "
        "ContingencyAnalysisCPP's add_n1/add_nk (a set of distinct scenarios applied "
        "to one shared base case), set_contingency_lines/trafos are dense boolean "
        "masks of shape (n_simul, n_lines) / (n_simul, n_trafos) -- True means "
        "'deactivate this branch for this simulation'; the two APIs are deliberately "
        "not unified, they serve different usages.");
    bind_batch_sweep_common(scenario_sweep);
    bind_row_ybus(scenario_sweep);
    scenario_sweep
        .def("set_contingency_lines", &ScenarioSweep::set_contingency_lines<>, py::arg("mask"),
             "Per-step powerline contingency mask, shape (n_simul, n_line), dtype bool. "
             "True means 'deactivate this powerline for this simulation'. See the class "
             "docstring: locks / checks the number of simulations, and is a different "
             "API from ContingencyAnalysisCPP's add_n1/add_nk on purpose.")
        .def("set_contingency_trafos", &ScenarioSweep::set_contingency_trafos<>, py::arg("mask"),
             "Per-step trafo contingency mask, shape (n_simul, n_trafo), dtype bool. "
             "See set_contingency_lines().")
        .def("set_line_parameters", &ScenarioSweep::set_line_parameters<>,
             py::arg("line_ids"), py::arg("r"), py::arg("x"), py::arg("h1"), py::arg("h2"),
             "The parameters of the powerlines `line_ids` in each simulation: r, x (float) and "
             "h1, h2 (complex, g + j.b at side 1 / side 2), pu, each of shape "
             "(n_simul, len(line_ids)). A NaN keeps the grid's value (a complex one when either "
             "part is NaN). Same meaning as LSGrid.update_powerlines_parameters. Locks / checks "
             "the number of simulations; replaces an earlier call; an empty `line_ids` clears it. "
             "The rows keep one symbolic analysis: only values of existing Ybus entries change.")
        .def("set_trafo_parameters", &ScenarioSweep::set_trafo_parameters<>,
             py::arg("trafo_ids"), py::arg("r"), py::arg("x"), py::arg("h1"), py::arg("h2"),
             py::arg("ratio"), py::arg("shift_rad"),
             "The parameters of the transformers `trafo_ids` in each simulation, as "
             "set_line_parameters, plus their ratio and shift (radian, side 1), each of shape "
             "(n_simul, len(trafo_ids)). r, x, h1, h2 are the NEUTRAL values (those "
             "LSGrid.update_trafos_parameters_full takes): the tap changers' corrections at "
             "their current positions are applied on top. ratio and shift_rad are what "
             "change_ratio_trafo / change_shift_trafo take. A row changing a transformer whose "
             "taps an outer loop of the algorithm regulates is left out of the batch "
             "(BATCH_UNSUPPORTED).")
        .def("set_gen_slack_weights", &ScenarioSweep::set_gen_slack_weights<>,
             py::arg("gen_ids"), py::arg("weights"),
             "The distributed-slack weight of the generators `gen_ids` in each simulation: "
             "`weights` has shape (n_simul, len(gen_ids)), raw weights as "
             "LSGrid.set_gen_slack_weight takes them, 0 taking the generator out of that row's "
             "balancing, NaN keeping the grid's weight. The row solves, and reports its "
             "generators' active power and limit violations, as the grid would with those "
             "weights; the Jacobian keeps its pattern (the weights are values of its slack "
             "column).\n\n"
             "The buses sharing the slack are the grid's: compute() raises ValueError for a "
             "positive weight to a unit on a bus where no unit can join the grid's slack (let it "
             "join on the grid, set_gen_can_join_slack, and give it 0 in the rows where it takes "
             "no share), "
             "or to one the row's topological action places. prebalance_active_power shares with the "
             "row's weights too. A "
             "row leaving no participant puts the whole balancing on the reference bus, reported as "
             "ACTIVE_POWER_UNBALANCED beyond LSGrid.get_max_active_power_mismatch_mw. Under outer "
             "loops the DistributedSlack loop shares with the row's weights: only a unit that can "
             "join the grid's slack (can_join_slack) may get a positive weight, and with "
             "init_from_n_powerflow such a row starts from the grid's targets, not from where the "
             "\"n\" solve's loops left them. "
             "Locks / checks the number of simulations; replaces an earlier call; an empty "
             "`gen_ids` clears it.")
        .def("set_storage_slack_weights", &ScenarioSweep::set_storage_slack_weights<>,
             py::arg("storage_ids"), py::arg("weights"),
             "The same as set_gen_slack_weights for the storage units `storage_ids` "
             "(LSGrid.set_storage_slack_weight).")
        .def("set_row_seeds", &ScenarioSweep::set_row_seeds<>, py::arg("seeds"), py::arg("row_seed"),
             "Where each row starts from instead of the batch's own seed: `row_seed[i]` is the "
             "index in `seeds` (BatchRowSeed) of row i's, -1 for none; several rows may share "
             "one. A seed gives starting voltages on the grid's buses and, for an algorithm "
             "running outer loops, the state they resume from (as LSGrid.set_outer_resume_point "
             "does for a single solve). It changes where a row starts, not what it solves: the "
             "voltages are turned so that the batch's reference bus starts at the angle the "
             "batch's own seed gives it, the angles of every row measured alike. "
             "Locks / checks the number of simulations; replaces an earlier call.")
        .def("get_row_seeds", &ScenarioSweep::get_row_seeds<>,
             "The seed of each row, as set_row_seeds took it (-1: none).")
        .def("set_topo_actions", &ScenarioSweep::set_topo_actions<>, py::arg("actions"),
             "One topological action (TopoAction, grid2op semantics: set_bus on loads / "
             "generators / storage units / line and trafo ends, set_line_status) per row, "
             "played by that row on top of its injections and masks; an action changing "
             "nothing is a plain row. Locks / checks the number of simulations. Every action "
             "is checked against the grid here (element and busbar exist, no contradiction) "
             "and a ValueError naming the row is raised, nothing registered, if one is "
             "invalid.\n\n"
             "A row plays disconnections (as set_contingency_lines / trafos / gens do it), "
             "reconnections and moves between busbars: a bus created or merged. One symbolic "
             "analysis for the whole sweep: the labelling is built for the union of the buses "
             "the rows use, the Ybus entries a row writes are reserved as stored zeros, and a "
             "row is value edits (coefficients, injections, PV pinning, masking of the union "
             "buses it leaves empty). Where a row's masks and its action name the same element, "
             "the contingency wins: the element stays out, the rest of the action applies. "
             "compute() refuses a slack participant or a remote / group-held controller "
             "moved or reactivated, a regulating storage unit moved, a branch with one end "
             "open in the base grid put on, keep_jacobian with a generator move or "
             "reactivation, and the DC algorithm. compute_physical_violations "
             "follows the row (a generator the row places is checked on that bus).\n\n"
             "With actions, the batch picks its angle reference as handle_disconnected_grid "
             "does (get_angle_ref_bus): with a distributed slack and no reference set on the "
             "grid (LSGrid.set_angle_ref_bus), the voltages may agree with a one-off ac_pf "
             "only up to a rotation of the angles. Force the reference to align them.")
        .def("get_topo_actions", &ScenarioSweep::get_topo_actions<>,
             "The (checked) actions registered with set_topo_actions.")
        .def("get_row_disconnected_branches", &ScenarioSweep::get_row_disconnected_branches<>, py::arg("row"),
             "The branches (gridmodel numbering, powerlines then transformers, sorted) row "
             "`row` disconnects, by its masks and by its topological action together, with what its "
             "switches then leave on no bus on a grid with a detailed topology. Needs a compute() for "
             "the last two.")
        .def("set_contingency_gens", &ScenarioSweep::set_contingency_gens<>, py::arg("mask"),
             "Per-step generator contingency mask, shape (n_simul, n_gen), dtype bool. "
             "True means 'disconnect this generator for this simulation'.\n\n"
             "Unlike the two branch masks this does not edit Ybus -- a generator has no "
             "admittance. It removes the generator's active power (and, if it does not "
             "regulate voltage, its reactive setpoint) from that step's injection, "
             "re-weights the distributed slack without it, and -- when the LAST "
             "generator regulating its own bus is taken out -- turns that bus from PV "
             "to PQ for the step, so its voltage magnitude is solved for instead of "
             "held at the setpoint. The lost MW is picked up by the slack; use "
             "modify_gen_p to express a redispatch instead.\n\n"
             "The PV/PQ relabelling costs no extra symbolic factorization: every bus "
             "that can flip is given a voltage-magnitude unknown and a reactive "
             "equation once, up front, and each step merely masks the equation of the "
             "buses that are still PV. The whole sweep keeps running on one analysis.\n\n"
             "It is NOT free, though: those reserved unknowns and equations make the "
             "Jacobian bigger for EVERY step, whether or not that step disconnects "
             "anything -- one extra row and column per bus that can flip. A handful of "
             "candidate generators is negligible; masking every generator on the grid "
             "grows the Jacobian's dimension by roughly the number of PV buses, and "
             "every factorization and solve pays for it.\n\n"
             "A generator that is a controller of a voltage-control group leaves its group for "
             "the step, the others keep regulating. A step leaving no controller to a group "
             "regulating a slack bus is left out of the batch (LimitViolationType.BATCH_UNSUPPORTED, see "
             "get_batch_unsupported_reasons): the batch cannot free that bus' magnitude.")
        .def("set_contingency_shunts", &ScenarioSweep::set_contingency_shunts<>, py::arg("mask"),
             "Per-step shunt contingency mask, shape (n_simul, n_shunt), dtype bool. "
             "True means 'disconnect this shunt for this simulation'. A shunt is an "
             "admittance: the step loses its diagonal Ybus coefficient (in DC, its active "
             "part leaves the injection), as the branch masks edit Ybus. With an algorithm "
             "running the ShuntVoltageControl outer loop, a step naming a shunt that "
             "regulates a voltage is left out of the batch (LimitViolationType.BATCH_UNSUPPORTED, see "
             "get_batch_unsupported_reasons): that loop owns its sections.")
        .def("set_contingency_sgens", &ScenarioSweep::set_contingency_sgens<>, py::arg("mask"),
             "Per-step static generator contingency mask, shape (n_simul, n_sgen), dtype bool. "
             "True means 'disconnect this static generator for this simulation': the step's "
             "active power (modify_sgen_p, or the grid's) and the reactive setpoint leave its "
             "injection, and the distributed slack makes up the balance.")
        .def("set_contingency_storages", &ScenarioSweep::set_contingency_storages<>, py::arg("mask"),
             "Per-step storage unit contingency mask, shape (n_simul, n_storage), dtype bool. "
             "True means 'disconnect this storage unit for this simulation': it leaves the step's "
             "injection and its share of the distributed slack; the last controller of a bus turns "
             "that bus PQ, and one in a voltage-control group leaves it, as a generator does. "
             "A step naming a unit in both this mask "
             "and its topological action keeps it out: the contingency wins (see set_topo_actions).")
        .def("set_contingency_svcs", &ScenarioSweep::set_contingency_svcs<>, py::arg("mask"),
             "Per-step static var compensator contingency mask, shape (n_simul, n_svc), dtype bool. "
             "True means 'disconnect this SVC for this simulation': its fixed reactive injection "
             "and its b0 leave the step, and one regulating a voltage its control group. A step "
             "tripping one that carries a standby automaton or was frozen at a reactive limit is left out of the batch "
             "(LimitViolationType.BATCH_UNSUPPORTED).")
        .def("set_contingency_hvdcs", &ScenarioSweep::set_contingency_hvdcs<>, py::arg("mask"),
             "Per-step hvdc line contingency mask, shape (n_simul, n_hvdc), dtype bool. True means "
             "'disconnect this line for this simulation': both its converter stations leave the "
             "step's injection, the bus a regulating one was the last to hold turning PQ. A step "
             "tripping one in AC emulation in DC is left out of the batch "
             "(LimitViolationType.BATCH_UNSUPPORTED).")
        .def("set_contingency_loads", &ScenarioSweep::set_contingency_loads<>, py::arg("mask"),
             "Per-step load contingency mask, shape (n_simul, n_load), dtype bool. "
             "True means 'disconnect this load for this simulation': the step's own load "
             "(modify_load_p / modify_load_q, or the grid's) leaves its injection, and "
             "the distributed slack makes up the balance (prebalance_active_power shares it "
             "OLF-like before the solve). A step naming a load in both this mask and its "
             "topological action keeps it out: the contingency wins (see set_topo_actions).")

        // limit violations + "handle disconnected grid": same names/semantics as
        // ContingencyAnalysisCPP (see below), now also available here. Deliberately
        // NO converged()/converged_n() -- a non-converged row's get_violations()
        // entry already carries a GRID-type NOT_SIMULATED/DIVERGENCE sentinel
        // LimitViolation, so a separate convergence flag would be redundant; a
        // diverging pre-batch "n" powerflow is likewise stamped with that same
        // sentinel rather than left looking like "converged, no violations".
        .def_property("compute_limit_violations",
                      [](const ScenarioSweep & self){ return self.get_compute_limit_violations(); },
                      [](ScenarioSweep & self, bool val){ self.set_compute_limit_violations(val); },
                      "Whether limit violations are computed inline, per row, during compute() "
                      "(see get_violations() / get_violations_n()). Defaults to ``False``. "
                      "Computing violations means an extra per-element current / voltage check "
                      "in every row's solve, so users who only need compute_flows() / get_flows() "
                      "should leave this off. Changing this flag clears any previously-computed "
                      "results. Unlike ContingencyAnalysisCPP, there is no converged() / "
                      "converged_n() here: a non-converged row's get_violations() entry already "
                      "carries a GRID-type NOT_SIMULATED / DIVERGENCE LimitViolation, which fully "
                      "encodes that row's status by itself.")
        .def_property("violation_threshold",
                      [](const ScenarioSweep & self){ return self.get_violation_threshold(); },
                      [](ScenarioSweep & self, real_type val){ self.set_violation_threshold(val); },
                      DocContingencyAnalysis::violation_threshold.c_str())
        .def_property("violation_rel_tol",
                      [](const ScenarioSweep & self){ return self.get_violation_rel_tol(); },
                      [](ScenarioSweep & self, real_type val){ self.set_violation_rel_tol(val); },
                      DocContingencyAnalysis::violation_rel_tol.c_str())
        .def("set_violation_increase_thresholds",
             [](ScenarioSweep & self, real_type flow_prop, real_type flow_abs,
                real_type high_voltage_prop, real_type high_voltage_abs,
                real_type low_voltage_prop, real_type low_voltage_abs){
                 self.set_violation_increase_thresholds(violation_increase_thresholds(
                     flow_prop, flow_abs, high_voltage_prop, high_voltage_abs, low_voltage_prop, low_voltage_abs));
             },
             py::arg("flow_prop") = ViolationIncreaseThresholds::report_all(),
             py::arg("flow_abs") = ViolationIncreaseThresholds::report_all(),
             py::arg("high_voltage_prop") = ViolationIncreaseThresholds::report_all(),
             py::arg("high_voltage_abs") = ViolationIncreaseThresholds::report_all(),
             py::arg("low_voltage_prop") = ViolationIncreaseThresholds::report_all(),
             py::arg("low_voltage_abs") = ViolationIncreaseThresholds::report_all(),
             DocContingencyAnalysis::set_violation_increase_thresholds.c_str())
        .def("get_violation_increase_thresholds",
             [](const ScenarioSweep & self){ return violation_increase_thresholds_dict(self.get_violation_increase_thresholds()); },
             "The thresholds set by set_violation_increase_thresholds, as a dict with the names of "
             "its arguments.")
        .def_property("prebalance_active_power",
                      [](const ScenarioSweep & self){ return self.get_prebalance_active_power(); },
                      [](ScenarioSweep & self, bool val){ self.set_prebalance_active_power(val); },
                      "Whether the active power a row loses -- the generators its generator "
                      "contingency disconnects, the elements of an island cut off with "
                      "handle_disconnected_grid, and the imbalance its own modify_gen_p / "
                      "modify_sgen_p / modify_load_p create against the grid's targets -- is "
                      "first shared on the remaining units of the "
                      "distributed slack as OpenLoadFlow's DistributedSlack outer loop does "
                      "(proportionally to their weight, each one clamped to its [min_p, max_p], a "
                      "clamped unit leaving the pool and the slack), the solve then only sharing "
                      "what is left (the change in the losses) on the units that can still move. "
                      "Off by default; compute() refuses it with a single-slack algorithm "
                      "(NRSing_*, Gauss-Seidel). With outer loops (NROuter_*), the DistributedSlack "
                      "loop shares the loss itself before the row's first solve, from the targets in "
                      "force, and what is left afterwards from those same targets: the result is the "
                      "whole imbalance shared at once. Needs LSGrid.set_gen_p_limits / set_storage_p_limits to "
                      "clamp anything: without limits the converged state is unchanged. Same as "
                      "LSGrid.prebalance_active_power, row by row.")
        .def_property("handle_disconnected_grid",
                      [](const ScenarioSweep & self){ return self.get_handle_disconnected_grid(); },
                      [](ScenarioSweep & self, bool val){ self.set_handle_disconnected_grid(val); },
                      "Whether to simulate a row whose contingency splits the grid into multiple "
                      "connected components. When False (default) such a row is skipped (its "
                      "voltages are left at 0), reproducing the legacy behaviour. When True, the "
                      "largest connected component is solved while the buses of the other "
                      "component(s) are masked (their voltage is reported as 0). Every row is "
                      "then solved with one reference slack, chosen once (get_angle_ref_bus): the "
                      "one forced on the grid (LSGrid.set_angle_ref_bus), or else, among every "
                      "bus, one the fewest rows strand, the grid's angle reference first -- not "
                      "the one a one-off ac_pf takes only when a row strands that one, and the "
                      "angles then agree with it up to a rotation. Supported by the "
                      "Newton-Raphson family (AC) and the DC solver; a non Newton-Raphson AC "
                      "algorithm is rejected.")
        .def("get_batch_unsupported_reasons", &ScenarioSweep::get_batch_unsupported_reasons<>,
             "Per row: why the batch could not solve it, or an empty string for a row it supports. "
             "Such a row is reported with a LimitViolationType.BATCH_UNSUPPORTED violation (with "
             "compute_limit_violations) and converged_mask() 0, instead of making compute() "
             "raise. Settled by compute().")
        .def("get_violations", &ScenarioSweep::get_violations<>,
             "Per row (same order as every modify_* / set_contingency_* input): list of "
             "LimitViolation. A row that did not converge has exactly one LimitViolation here, "
             "with element_type ViolationElementType.GRID and violation_type either "
             "LimitViolationType.NOT_SIMULATED (a pre-check skipped it, eg it splits the grid "
             "with handle_disconnected_grid off), LimitViolationType.BATCH_UNSUPPORTED (the batch does not "
             "support what it trips, see get_batch_unsupported_reasons) or LimitViolationType.DIVERGENCE "
             "(the solver ran but did not converge, including a diverging pre-batch \"n\" powerflow, which "
             "stamps every row this way). Requires compute_limit_violations=True.",
             py::return_value_policy::reference_internal)
        .def("get_violations_n", &ScenarioSweep::get_violations_n<>,
             "List of LimitViolation for the pre-batch (\"n\") case (no injection change, no "
             "contingency) shared by every row. Requires compute_limit_violations=True.",
             py::return_value_policy::reference_internal)
        .def_property("init_from_n_powerflow",
                      [](const ScenarioSweep & self){ return self.get_init_from_n_powerflow(); },
                      [](ScenarioSweep & self, bool val){ self.set_init_from_n_powerflow(val); },
                      "Whether to initialize the complex voltages of each simulation with the "
                      "results of a n-powerflow (ie a powerflow with no injection change and no "
                      "contingency) or not. Default: false, meaning each simulation is "
                      "initialized with the given input vector. With an NROuter_* algorithm, "
                      "each simulation's outer loops also start from where the n-powerflow's "
                      "ended (frozen buses, taps, sections, and the targets DistributedSlack "
                      "moved where the simulation does not set its own), not from the grid.");

    py::class_<ContingencyAnalysis> contingency_analysis(m, "ContingencyAnalysisCPP", DocContingencyAnalysis::ContingencyAnalysis.c_str());
    bind_batch_shared(contingency_analysis);
    bind_row_ybus(contingency_analysis);
    // remedial actions: a strategy is a contingency followed by a topological action, solved in a
    // second batch (a ScenarioSweep) once the contingencies are
    py::class_<BatchRowSeed>(m, "BatchRowSeed",
        "Where one row of a ScenarioSweep starts from instead of the batch's own seed (see "
        "ScenarioSweepCPP.set_row_seeds): the state another solve ended in.")
        .def(py::init<>())
        .def_readwrite("V", &BatchRowSeed::V,
                       "The starting voltages, one per bus of the grid (LSGrid.total_bus()), pu. "
                       "A bus without a finite, nonzero value starts from the batch's seed; empty: "
                       "the batch's seed everywhere.")
        .def_property("outer",
                      [](const BatchRowSeed & self){ return std::const_pointer_cast<OuterResumePoint>(self.outer); },
                      [](BatchRowSeed & self, std::shared_ptr<OuterResumePoint> point){ self.outer = point; },
                      "Where the row's outer loops resume (an OuterResumePoint, e.g. "
                      "LSGrid.get_outer_resume_point()), None for where they would without a seed.")
        .def_readwrite("lost_p_mw_shared", &BatchRowSeed::lost_p_mw_shared,
                       "With `outer`: what the solve it comes from already shared of the active power "
                       "the row loses (MW, generator convention), NaN for nothing. The row shares "
                       "the rest only.");

    py::enum_<StrategyCondition>(m, "StrategyCondition",
        "When a ContingencyAnalysisCPP simulates the strategies (add_strategy) of a contingency: "
        "pypowsybl's operator strategy conditions.")
        .value("ALWAYS", StrategyCondition::ALWAYS, "every strategy is simulated (pypowsybl's TrueCondition)")
        .value("ANY_VIOLATION", StrategyCondition::ANY_VIOLATION,
               "only the strategies of a contingency that converged and left at least one limit "
               "violation (pypowsybl's AnyViolationCondition); needs compute_limit_violations");
    contingency_analysis
        .def("set_remedial_actions", &ContingencyAnalysis::set_remedial_actions<>, py::arg("actions"),
             "The remedial actions a strategy may apply after its contingency (TopoAction, grid2op "
             "semantics: set_bus on loads / generators / storage units / line and trafo ends, "
             "set_line_status), each checked against the grid: a ValueError naming the action is "
             "raised, nothing registered, if one is invalid. A strategy names one by its index here.")
        .def("get_remedial_actions", &ContingencyAnalysis::get_remedial_actions<>,
             "The (checked) remedial actions, see set_remedial_actions.")
        .def("add_strategy", &ContingencyAnalysis::add_strategy<>, py::arg("action_id"),
             py::arg("branch_ids") = std::vector<int>(), py::arg("shunt_ids") = std::vector<int>(),
             py::arg("load_ids") = std::vector<int>(), py::arg("gen_ids") = std::vector<int>(),
             py::arg("branch_ids_side1") = std::vector<int>(), py::arg("branch_ids_side2") = std::vector<int>(),
             py::arg("sgen_ids") = std::vector<int>(), py::arg("storage_ids") = std::vector<int>(),
             py::arg("svc_ids") = std::vector<int>(), py::arg("hvdc_ids") = std::vector<int>(),
             "A strategy: remedial action `action_id` (set_remedial_actions) applied after the "
             "contingency tripping these elements (as add_contingency takes them, which registers "
             "it as well if needed). The same pair twice changes nothing.\n\n"
             "compute() solves the contingencies, then the strategies in a second batch "
             "(get_strategy_sweep), on one symbolic analysis. The contingency wins: an element it "
             "trips stays out whatever the action says of it, the rest of the action applies. With "
             "strategy_warm_start (default) a strategy starts from its contingency's solution and, "
             "with outer loops, resumes them from where that solve left them. With "
             "strategy_condition ANY_VIOLATION only the strategies of a contingency that converged "
             "with a limit violation are simulated. A strategy whose contingency opens a branch at "
             "one end only is not simulated (get_strategy_skip_reasons).")
        .def("clear_strategies", &ContingencyAnalysis::clear_strategies<>, "Forget every strategy (the actions stay).")
        .def("nb_strategies", &ContingencyAnalysis::nb_strategies<>, "How many strategies are registered.")
        .def("get_strategies", &ContingencyAnalysis::get_strategies<>,
             "Every strategy, in the order they were added: (its contingency as my_contingencies "
             "gives one, its action id).")
        .def("get_strategy_contingency_rows", &ContingencyAnalysis::get_strategy_contingency_rows<>,
             "Per strategy, the row of its contingency in this batch (my_contingencies' order), -1 "
             "if it was removed since.")
        .def_property("strategy_condition",
                      [](const ContingencyAnalysis & self){ return self.get_strategy_condition(); },
                      [](ContingencyAnalysis & self, StrategyCondition val){ self.set_strategy_condition(val); },
                      "Which strategies compute() simulates (StrategyCondition), ALWAYS by default.")
        .def_property("strategy_warm_start",
                      [](const ContingencyAnalysis & self){ return self.get_strategy_warm_start(); },
                      [](ContingencyAnalysis & self, bool val){ self.set_strategy_warm_start(val); },
                      "Whether a strategy starts from its contingency's solution, and resumes its outer "
                      "loops from where that solve left them (True by default). The same solution, in "
                      "fewer iterations; off, a strategy starts as its contingency did.")
        .def("get_strategy_rows", [](const ContingencyAnalysis & self){ return self.get_strategy_rows(); },
             "After compute(), per strategy (in the order they were added): its row in "
             "get_strategy_sweep(), -1 if it was not simulated.")
        .def("get_strategy_skip_reasons", [](const ContingencyAnalysis & self){ return self.get_strategy_skip_reasons(); },
             "After compute(), per strategy: why it was not simulated, an empty string if it was.")
        .def("has_strategy_sweep", &ContingencyAnalysis::has_strategy_sweep<>,
             "Whether the last compute() simulated at least one strategy.")
        .def("get_strategy_sweep", &ContingencyAnalysis::get_strategy_sweep<>,
             "After compute(): the ScenarioSweepCPP that solved the simulated strategies, one row each "
             "(get_strategy_rows): read its voltages, flows, violations, ... as on any ScenarioSweepCPP. "
             "Raises if no strategy was simulated. It stays valid after the next compute().");
    contingency_analysis
        .def(py::init<const LSGrid &, bool>(), py::arg("grid_model"), py::arg("compute_limit_violations") = false)
        .def_property("compute_limit_violations",
                      [](const ContingencyAnalysis & self){ return self.get_compute_limit_violations(); },
                      [](ContingencyAnalysis & self, bool val){ self.set_compute_limit_violations(val); },
                      "Whether limit violations are computed inline, per contingency, "
                      "during compute() (see converged / get_violations / converged_n / "
                      "get_violations_n). Defaults to ``False``. Computing violations means an extra "
                      "per-element current / voltage check in every contingency's solve, so "
                      "users who only need compute_flows() / get_flows() should leave this off. "
                      "Changing this flag clears any previously-computed results.")
        .def_property("violation_threshold",
                      [](const ContingencyAnalysis & self){ return self.get_violation_threshold(); },
                      [](ContingencyAnalysis & self, real_type val){ self.set_violation_threshold(val); },
                      DocContingencyAnalysis::violation_threshold.c_str())
        .def_property("violation_rel_tol",
                      [](const ContingencyAnalysis & self){ return self.get_violation_rel_tol(); },
                      [](ContingencyAnalysis & self, real_type val){ self.set_violation_rel_tol(val); },
                      DocContingencyAnalysis::violation_rel_tol.c_str())
        .def("set_violation_increase_thresholds",
             [](ContingencyAnalysis & self, real_type flow_prop, real_type flow_abs,
                real_type high_voltage_prop, real_type high_voltage_abs,
                real_type low_voltage_prop, real_type low_voltage_abs){
                 self.set_violation_increase_thresholds(violation_increase_thresholds(
                     flow_prop, flow_abs, high_voltage_prop, high_voltage_abs, low_voltage_prop, low_voltage_abs));
             },
             py::arg("flow_prop") = ViolationIncreaseThresholds::report_all(),
             py::arg("flow_abs") = ViolationIncreaseThresholds::report_all(),
             py::arg("high_voltage_prop") = ViolationIncreaseThresholds::report_all(),
             py::arg("high_voltage_abs") = ViolationIncreaseThresholds::report_all(),
             py::arg("low_voltage_prop") = ViolationIncreaseThresholds::report_all(),
             py::arg("low_voltage_abs") = ViolationIncreaseThresholds::report_all(),
             DocContingencyAnalysis::set_violation_increase_thresholds.c_str())
        .def("get_violation_increase_thresholds",
             [](const ContingencyAnalysis & self){ return violation_increase_thresholds_dict(self.get_violation_increase_thresholds()); },
             "The thresholds set by set_violation_increase_thresholds, as a dict with the names of "
             "its arguments.")
        // physical-limit checks: same names and semantics as on the three
        // batch_sweep_common classes (this class is bound by hand, see the note above)
        .def_property("compute_physical_violations",
                      [](const ContingencyAnalysis & self){ return self.get_compute_physical_violations(); },
                      [](ContingencyAnalysis & self, bool val){ self.set_compute_physical_violations(val); },
                      "Whether every converged contingency reports the PHYSICAL limits its "
                      "solution leaves -- a state the grid cannot reach, as opposed to the "
                      "operational limits compute_limit_violations reports. Defaults to "
                      "``False``. The checks: the reactive capability of every bus whose "
                      "voltage is held by machines (LOW_Q / HIGH_Q on the BUS, summed over its "
                      "generators, storage units, hvdc converter stations and voltage-mode "
                      "SVCs), the release of every PQ generator flagged as pinned at a reactive "
                      "limit whose regulated bus sits on the wrong side of its target "
                      "(LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q on the GENERATOR, see "
                      "LSGrid.set_gen_can_be_pv), the switch on of every idle SVC flagged as "
                      "carrying a standby automaton whose regulated bus sits outside its "
                      "thresholds (LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY on the "
                      "SVC, see LSGrid.set_svc_standby), the own bus of every generator "
                      "regulating a remote bus, against the realistic range of the ReactiveLimits "
                      "loop (LOW_VOLTAGE_REMOTE_CONTROL / HIGH_VOLTAGE_REMOTE_CONTROL on the "
                      "GENERATOR), the "
                      "active power of every angle-droop hvdc line in the linear regime "
                      "(HIGH_P on the HVDC, against pmax_1to2_mw / pmax_2to1_mw), the release "
                      "of every angle-droop hvdc line flagged as frozen at its active power "
                      "limit whose droop would ask for less (HVDC_AC_EMULATION_RELEASE on the "
                      "HVDC, see LSGrid.set_hvdc_ac_emulation_frozen), and the "
                      "active power of every generator carrying the distributed slack (LOW_P / "
                      "HIGH_P on the GENERATOR, against the optional min_p_mw / max_p_mw) -- "
                      "OpenLoadFlow's ``ReactiveLimits`` (both directions), "
                      "``MonitoringVoltageOuterLoop``, ``HvdcAcEmulationLimits`` and "
                      "``DistributedSlack``. "
                      "Detection only: no bus is switched PV -> PQ or back, no droop is clamped, "
                      "no machine leaves the slack distribution, no contingency is re-solved. "
                      "The active-power checks (the hvdc ones and the slack one) work in DC too; "
                      "the reactive one, the release one, the standby SVC one and the remote "
                      "voltage control one need an AC algorithm that publishes its per-bus mismatch and "
                      "compute() raises for one that does not.")
        .def_property("physical_violation_tol_mva",
                      [](const ContingencyAnalysis & self){ return self.get_physical_violation_tol_mva(); },
                      [](ContingencyAnalysis & self, real_type val){ self.set_physical_violation_tol_mva(val); },
                      "Absolute slack (MVA) on every comparison compute_physical_violations "
                      "makes: a violation needs ``value > limit + tol`` (or ``value < limit - "
                      "tol`` for LOW_Q and HVDC_AC_EMULATION_RELEASE). Defaults to 1e-4.")
        .def_property("physical_violation_tol_vm_pu",
                      [](const ContingencyAnalysis & self){ return self.get_physical_violation_tol_vm_pu(); },
                      [](ContingencyAnalysis & self, real_type val){ self.set_physical_violation_tol_vm_pu(val); },
                      "The same, in pu, for the voltage comparisons of the PQ -> PV release check "
                      "(LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q), of the standby SVC check "
                      "(LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY) and of the remote "
                      "voltage control check (LOW_VOLTAGE_REMOTE_CONTROL / "
                      "HIGH_VOLTAGE_REMOTE_CONTROL). Defaults to 1e-4.")
        .def("get_physical_violations", &ContingencyAnalysis::get_physical_violations,
             "Per contingency: the list of LimitViolation of the physical limits that "
             "contingency's solution leaves (category ViolationCategory.PHYSICAL, or CONTROL for "
             "a control it does not apply) -- "
             "element_type BUS with LOW_Q / HIGH_Q, element_type GENERATOR with "
             "LOW_VOLTAGE_AT_MIN_Q / HIGH_VOLTAGE_AT_MAX_Q (value and limit in kV), "
             "element_type SVC with LOW_VOLTAGE_SVC_STANDBY / HIGH_VOLTAGE_SVC_STANDBY (value "
             "and limit in kV), element_type GENERATOR with LOW_VOLTAGE_REMOTE_CONTROL / "
             "HIGH_VOLTAGE_REMOTE_CONTROL (value and limit in kV), element_type HVDC with "
             "HIGH_P and `side` naming the direction, element_type HVDC with "
             "HVDC_AC_EMULATION_RELEASE and `side` the direction it is frozen in (value and "
             "limit in MW), or element_type GENERATOR with LOW_P / HIGH_P. "
             "A contingency that did not converge, or that was "
             "never simulated, has an EMPTY entry -- use converged() to tell that from "
             "'converged, no violation'. Requires compute_physical_violations=True.",
             py::return_value_policy::reference_internal)
        .def("get_physical_violations_n", &ContingencyAnalysis::get_physical_violations_n,
             "The same, for the pre-contingency (\"n\") case. Requires "
             "compute_physical_violations=True.",
             py::return_value_policy::reference_internal)
        .def_property("init_from_n_powerflow",
                      [](const ContingencyAnalysis & self){ return self.get_init_from_n_powerflow(); },
                      [](ContingencyAnalysis & self, bool val){ self.set_init_from_n_powerflow(val); },
                      "Whether to initialize the complex voltages of "
                      "each contingencies with the results of a n-powerflow "
                      "(*ie* a powerflow without any line disconnection) or not. "
                      "Default: false, meaning each simulation is initialized "
                      "with the given input vector. With an NROuter_* algorithm, each "
                      "contingency's outer loops also start from where the n-powerflow's "
                      "ended (frozen buses, taps, sections, the targets DistributedSlack "
                      "moved), not from the grid.")
        .def_property("prebalance_active_power",
                      [](const ContingencyAnalysis & self){ return self.get_prebalance_active_power(); },
                      [](ContingencyAnalysis & self, bool val){ self.set_prebalance_active_power(val); },
                      "Whether the active power a contingency loses -- the elements of the island "
                      "it cuts off, simulated with handle_disconnected_grid -- is first shared on "
                      "the remaining units of the distributed slack as OpenLoadFlow's "
                      "DistributedSlack outer loop does (proportionally to their weight, each one "
                      "clamped to its [min_p, max_p], a clamped unit leaving the pool and the "
                      "slack), the solve then only sharing what is left (the change in the losses) "
                      "on the units that can still move. Off by default; compute() refuses it with "
                      "a single-slack algorithm (NRSing_*, Gauss-Seidel). With outer loops "
                      "(NROuter_*), the DistributedSlack loop shares the loss itself before the "
                      "contingency's first solve, from the targets in force (the \"n\" solve's with "
                      "init_from_n_powerflow), and what is left afterwards from those same targets "
                      "(the result is the whole imbalance shared at once), as OpenLoadFlow's security "
                      "analysis does. Needs "
                      "LSGrid.set_gen_p_limits / set_storage_p_limits to clamp anything: without "
                      "limits the converged state is unchanged. Same as "
                      "LSGrid.consider_only_main_component(prebalance_active_power=True), contingency "
                      "by contingency.")
        .def_property("batch_unsupported_fallback",
                      [](const ContingencyAnalysis & self){ return self.get_batch_unsupported_fallback(); },
                      [](ContingencyAnalysis & self, bool val){ self.set_batch_unsupported_fallback(val); },
                      "Whether the contingencies the batch does not support (see get_batch_unsupported_reasons) "
                      "are solved after it, one at a time, with LSGrid.ac_pf: on a private copy of the "
                      "grid, the contingency's elements deactivated, with the batch's algorithm, its "
                      "configuration and outer loops, max_iter and tol, starting where the batch's "
                      "rows start (with init_from_n_powerflow, from the \"n\" solve -- its outer "
                      "loops' state included, the copy solving \"n\" again before each one). Their "
                      "voltages, convergence, limit and physical violations and generator results go "
                      "where the batch's rows put theirs, their reason is kept; their Jacobian is not "
                      "(keep_jacobian). One splitting the grid with handle_disconnected_grid is solved "
                      "on its main component, as the batch does it (LSGrid.consider_only_main_component "
                      "on a copy of its own). So is a contingency that strands the batch's reference "
                      "slack, which handle_disconnected_grid would otherwise skip (NOT_SIMULATED), the "
                      "reference forced on the grid or not: its reason says so, and its main component "
                      "gets another reference -- the bus the grid's selection rule picks there "
                      "(LSGrid.consider_only_main_component). get_row_angle_ref_bus() says which; its "
                      "angles are measured from that bus. With prebalance_active_power and no outer loops the fallback "
                      "does not run: those contingencies stay BATCH_UNSUPPORTED and their reason says why. "
                      "Sequential, and as slow as one ac_pf per contingency (two with outer loops and "
                      "init_from_n_powerflow). Off by default.")
        .def_property("handle_disconnected_grid",
                      [](const ContingencyAnalysis & self){ return self.get_handle_disconnected_grid(); },
                      [](ContingencyAnalysis & self, bool val){ self.set_handle_disconnected_grid(val); },
                      "Whether to simulate the contingencies that split the grid in "
                      "multiple connected components. When False (default) such contingencies "
                      "are skipped (their voltages are left at 0), reproducing the legacy "
                      "behaviour. When True, the largest connected component is solved while "
                      "the buses of the other component(s) are masked (their voltage is "
                      "reported as 0). Every contingency is solved with one reference slack, "
                      "chosen once (get_angle_ref_bus): the one forced on the grid "
                      "(LSGrid.set_angle_ref_bus), or else, among every bus, one the fewest "
                      "contingencies strand, the grid's angle reference first -- not the one a "
                      "one-off ac_pf takes only when a contingency strands that one, and the "
                      "angles then agree with it up to a rotation. A contingency that strands it is skipped "
                      "(NOT_SIMULATED), unless batch_unsupported_fallback (AC) solves it one at "
                      "a time with another reference (see get_row_angle_ref_bus). Supported by "
                      "the Newton-Raphson family (AC) and the DC solver; a non Newton-Raphson AC "
                      "algorithm is rejected.")
        .def_property("nb_thread",
                      [](const ContingencyAnalysis & self){ return self.get_nb_thread(); },
                      [](ContingencyAnalysis & self, int val){ self.set_nb_thread(val); },
                      "Number of OS threads used to solve the contingencies (default ``1``). "
                      "With nb_thread == 1 the behaviour is identical to the legacy sequential "
                      "computation. With nb_thread > 1 each thread (each with its own solver "
                      "and admittance matrix copy) solves one contingency, then takes the next "
                      "one nobody has taken yet, writing to disjoint rows of the result matrix. "
                      "Each row starts from the same state, so the results are equivalent "
                      "(within the solver's tolerance) whatever the number of threads, but not "
                      "bit-identical: a thread's solver keeps the pivot order of its last full "
                      "factorization, which depends on the rows that thread solved before, and "
                      "so on the number of threads and on the timing of each call. Two calls "
                      "can differ in the last digits, and a row at a near-tie may end one "
                      "iteration apart. An exception in one row (or in setting up a thread's "
                      "solver) fails the whole batch: the other threads take no new row, the "
                      "rows left unsolved read zeros, and compute raises it (a row that does "
                      "not converge is not an exception). Values < 1 are clamped to 1.")

        // solver control
        .def("change_algorithm", py::overload_cast<const AlgorithmType&>(&ContingencyAnalysis::change_algorithm), DocLSGrid::change_algorithm.c_str())
        .def("change_algorithm", py::overload_cast<const std::string&>(&ContingencyAnalysis::change_algorithm), DocLSGrid::change_algorithm_by_name.c_str())
        .def("change_solver", py::overload_cast<const AlgorithmType&>(&ContingencyAnalysis::change_algorithm), "DEPRECATED: use 'change_algorithm' instead")
        .def("change_solver", py::overload_cast<const std::string&>(&ContingencyAnalysis::change_algorithm), "DEPRECATED: use 'change_algorithm' instead")
        .def("available_default_algorithms", &ContingencyAnalysis::available_default_algorithms, DocLSGrid::available_default_algorithms.c_str())
        .def("available_algorithm_names", &ContingencyAnalysis::available_algorithm_names, DocLSGrid::available_algorithm_names.c_str())
        .def("get_algo_type", &ContingencyAnalysis::get_algo_type, DocLSGrid::get_algo_type.c_str())
        .def("get_algo_name", &ContingencyAnalysis::get_algo_name,
             "Registry name of the currently selected algorithm. Unlike get_algo_type(), stays "
             "meaningful for plugin solvers (and built-ins with no dedicated AlgorithmType member).")
        .def("get_algo_config", &ContingencyAnalysis::get_algo_config,
             "Config (eg ScalingPolicyType / damping parameters) of the internal solver used for "
             "the pre-contingency ('n') and every per-contingency powerflow. Copied once from the "
             "grid model's own get_ac_algo_config() at construction time, then independent of it; "
             "re-apply with set_algo_config() if you change the grid model's config afterwards, or "
             "after change_algorithm().")
        .def("set_algo_config", &ContingencyAnalysis::set_algo_config, py::arg("config"),
             "See get_algo_config().")

        // add contingencies
        // `<>` on every one of these below: they are member function TEMPLATES
        // (SFINAE-gated on YbusPolicy::supports_contingency && !SbusPolicy::supports_vary,
        // see BaseBatchSweep.hpp), and `&ContingencyAnalysis::method` (no explicit
        // template-argument list) is only accepted by GCC, which happens to fall back to
        // the default template argument -- Clang and MSVC both reject it outright ("no
        // matching member function for call to 'def'" / "no matching overloaded function
        // found"), since there is no target type here to deduce the SFINAE parameter
        // against. `<>` forces the default template arguments explicitly, which every
        // compiler accepts.
        .def("add_all_n1", &ContingencyAnalysis::add_all_n1<>, DocContingencyAnalysis::add_all_n1.c_str())
        .def("add_n1", &ContingencyAnalysis::add_n1<>, DocContingencyAnalysis::add_n1.c_str())
        .def("add_nk", &ContingencyAnalysis::add_nk<>, DocContingencyAnalysis::add_nk.c_str())
        .def("add_multiple_n1", &ContingencyAnalysis::add_multiple_n1<>, DocContingencyAnalysis::add_multiple_n1.c_str())
        .def("add_contingency", &ContingencyAnalysis::add_contingency<>,
             py::arg("branch_ids") = std::vector<int>(), py::arg("shunt_ids") = std::vector<int>(),
             py::arg("load_ids") = std::vector<int>(), py::arg("gen_ids") = std::vector<int>(),
             py::arg("branch_ids_side1") = std::vector<int>(), py::arg("branch_ids_side2") = std::vector<int>(),
             py::arg("sgen_ids") = std::vector<int>(), py::arg("storage_ids") = std::vector<int>(),
             py::arg("svc_ids") = std::vector<int>(), py::arg("hvdc_ids") = std::vector<int>(),
             DocContingencyAnalysis::add_contingency.c_str())
        // the shortcuts take one id (an n-1 of that element) or a list (one contingency
        // tripping them all)
        .def("add_contingency_shunt", &ContingencyAnalysis::add_contingency_shunt<>, py::arg("shunt_ids"),
             DocContingencyAnalysis::add_contingency_shunt.c_str())
        .def("add_contingency_shunt", [](ContingencyAnalysis & self, int shunt_id){ self.add_contingency_shunt(std::vector<int>(1, shunt_id)); },
             py::arg("shunt_id"), DocContingencyAnalysis::add_contingency_shunt.c_str())
        .def("add_contingency_load", &ContingencyAnalysis::add_contingency_load<>, py::arg("load_ids"),
             DocContingencyAnalysis::add_contingency_load.c_str())
        .def("add_contingency_load", [](ContingencyAnalysis & self, int load_id){ self.add_contingency_load(std::vector<int>(1, load_id)); },
             py::arg("load_id"), DocContingencyAnalysis::add_contingency_load.c_str())
        .def("add_contingency_gen", &ContingencyAnalysis::add_contingency_gen<>, py::arg("gen_ids"),
             DocContingencyAnalysis::add_contingency_gen.c_str())
        .def("add_contingency_gen", [](ContingencyAnalysis & self, int gen_id){ self.add_contingency_gen(std::vector<int>(1, gen_id)); },
             py::arg("gen_id"), DocContingencyAnalysis::add_contingency_gen.c_str())

        // remove contingencies
        .def("reset", &ContingencyAnalysis::clear, DocContingencyAnalysis::clear.c_str())
        .def("clear", &ContingencyAnalysis::clear, DocContingencyAnalysis::clear.c_str())
        .def("clear_results_only", &ContingencyAnalysis::clear_results_only<>, DocContingencyAnalysis::clear.c_str())
        .def("close", &ContingencyAnalysis::clear, DocTimeSeries::clear.c_str())
        .def("remove_n1", &ContingencyAnalysis::remove_n1<>, DocContingencyAnalysis::remove_n1.c_str())
        .def("remove_nk", &ContingencyAnalysis::remove_nk<>, DocContingencyAnalysis::remove_nk.c_str())
        .def("remove_multiple_n1", &ContingencyAnalysis::remove_multiple_n1<>, DocContingencyAnalysis::remove_multiple_n1.c_str())
        .def("remove_contingency", &ContingencyAnalysis::remove_contingency<>,
             py::arg("branch_ids") = std::vector<int>(), py::arg("shunt_ids") = std::vector<int>(),
             py::arg("load_ids") = std::vector<int>(), py::arg("gen_ids") = std::vector<int>(),
             py::arg("branch_ids_side1") = std::vector<int>(), py::arg("branch_ids_side2") = std::vector<int>(),
             py::arg("sgen_ids") = std::vector<int>(), py::arg("storage_ids") = std::vector<int>(),
             py::arg("svc_ids") = std::vector<int>(), py::arg("hvdc_ids") = std::vector<int>(),
             DocContingencyAnalysis::remove_contingency.c_str())

        // inspect
        .def("my_defaults", &ContingencyAnalysis::my_defaults_vect<>, DocContingencyAnalysis::my_defaults_vect.c_str())
        .def("my_contingencies", &ContingencyAnalysis::my_contingencies<>, DocContingencyAnalysis::my_contingencies.c_str())
        .def("is_grid_connected_after_contingency", &ContingencyAnalysis::is_grid_connected_after_contingency<>, DocLSGrid::_internal_do_not_use.c_str())
        .def("pick_angle_ref_bus", &ContingencyAnalysis::pick_angle_ref_bus<>,
             "Over the registered contingencies, return a bus (gridmodel id) stranded by "
             "the fewest of them, the grid's angle reference first — feed it to LSGrid.set_angle_ref_bus "
             "(before building this object: it works on a copy of the grid) so "
             "handle_disconnected_grid skips as few contingencies as possible. A suggestion "
             "only: it ignores a reference already forced on the grid, and does not change "
             "the reference the next compute() uses (a forced one, always kept, or else "
             "this same automatic choice; get_angle_ref_bus() reads it after the compute). "
             "With batch_unsupported_fallback, the contingencies that strand it are solved "
             "one at a time with another reference instead of being skipped.")

        // perform computation
        .def("compute", &ContingencyAnalysis::compute, py::call_guard<py::gil_scoped_release>(), DocContingencyAnalysis::compute.c_str())
        .def("compute_flows", [](ContingencyAnalysis & self){ self.compute_flows(); return shared_mat_to_array(self.share_flows()); }, DocContingencyAnalysis::compute_flows.c_str())
        .def("compute_power_flows", [](ContingencyAnalysis & self){ self.compute_power_flows(); return shared_mat_to_array(self.share_power_flows()); }, DocContingencyAnalysis::compute_power_flows.c_str())

        // results
        .def("get_flows", [](const ContingencyAnalysis & self){ return shared_mat_to_array(self.share_flows()); }, DocContingencyAnalysis::get_flows.c_str())
        .def("get_voltages", [](const ContingencyAnalysis & self){ return shared_mat_to_array(self.share_voltages()); }, DocContingencyAnalysis::get_voltages.c_str())
        .def("get_power_flows", [](const ContingencyAnalysis & self){ return shared_mat_to_array(self.share_power_flows()); }, DocContingencyAnalysis::get_power_flows.c_str())

        // limit violations (only usable if `compute_limit_violations=True`, see above ;
        // raises otherwise). Row order matches `my_defaults()`.
        .def("converged", [](const ContingencyAnalysis & self){
                 const std::vector<char> & c = self.converged();  // internal storage: char, not
                 // bool, so multi-threaded writes to disjoint indices during compute() can never
                 // race (std::vector<bool> is bit-packed and NOT safe for that). Convert to a
                 // fresh std::vector<bool> here (a copy, so no thread-safety concern) purely so
                 // Python gets a clean list[bool] instead of pybind11's char -> 1-char-str cast.
                 return std::vector<bool>(c.begin(), c.end());
             },
             "Per contingency (row order matches my_defaults()): whether it converged / was "
             "actually simulated (False for skipped or diverged contingencies).")
        .def("get_batch_unsupported_reasons", &ContingencyAnalysis::get_batch_unsupported_reasons<>,
             "Per row: why the batch could not solve it, or an empty string for a row it supports. "
             "Such a row is reported with a LimitViolationType.BATCH_UNSUPPORTED violation (with "
             "compute_limit_violations) and converged_mask() 0, instead of making compute() "
             "raise. Settled by compute().")
        .def("get_violations", &ContingencyAnalysis::get_violations<>,
             "Per contingency (row order matches my_defaults()): list of LimitViolation. A "
             "non-converged contingency (converged() is False) has exactly one LimitViolation "
             "here, with element_type ViolationElementType.GRID and violation_type "
             "LimitViolationType.NOT_SIMULATED (a pre-check skipped it, eg it splits the grid), "
             "LimitViolationType.BATCH_UNSUPPORTED (the batch does not support what it trips, see "
             "get_batch_unsupported_reasons) or LimitViolationType.DIVERGENCE (the solver ran but did not "
             "converge).",
             py::return_value_policy::reference_internal)
        .def("get_angle_ref_bus", &ContingencyAnalysis::get_angle_ref_bus, DocTimeSeries::get_angle_ref_bus.c_str())
        .def("get_row_angle_ref_bus", &ContingencyAnalysis::get_row_angle_ref_bus, DocTimeSeries::get_row_angle_ref_bus.c_str())
        .def("converged_n", &ContingencyAnalysis::converged_n<>,
             "Whether the pre-contingency ('n') powerflow converged.")
        .def("get_violations_n", &ContingencyAnalysis::get_violations_n<>,
             "List of LimitViolation for the pre-contingency ('n') case.",
             py::return_value_policy::reference_internal)

        // timers
        .def("total_time", &ContingencyAnalysis::total_time, DocTimeSeries::total_time.c_str())
        .def("solver_time", &ContingencyAnalysis::solver_time, DocTimeSeries::solver_time.c_str())
        .def("preprocessing_time", &ContingencyAnalysis::preprocessing_time, DocContingencyAnalysis::preprocessing_time.c_str())
        .def("amps_computation_time", &ContingencyAnalysis::amps_computation_time, DocTimeSeries::amps_computation_time.c_str())
        .def("modif_Ybus_time", &ContingencyAnalysis::modif_Ybus_time<>, DocContingencyAnalysis::modif_Ybus_time.c_str())
        .def("thread_init_time", &ContingencyAnalysis::thread_init_time, DocTimeSeries::thread_init_time.c_str())
        .def("solve_time", &ContingencyAnalysis::solve_time<>, "TODO")
        .def("nb_solved", &ContingencyAnalysis::nb_solved, DocTimeSeries::nb_solved.c_str())
        .def("nb_converged", &ContingencyAnalysis::nb_converged, DocTimeSeries::nb_converged.c_str())
        .def("converged_mask", [](const ContingencyAnalysis & self){
                 const std::vector<char> & c = self.converged_mask();
                 return std::vector<bool>(c.begin(), c.end());
             },
             DocTimeSeries::converged_mask.c_str());
}
