// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// Cache reuse: a powerflow reuses what the previous one of the SAME family built
// (bus labelling, Ybus / Sbus, the pv-pq split, the slack weights) and only
// re-stamps what the grid reports as modified since. On by default since 1.0.0,
// per family, and no longer requiring anything from the caller.
//
// Three things must hold, and this file tests each of them:
//
//  1. IT IS INVISIBLE. Reusing must never change an answer. The bulk of this file
//     is a completeness sweep: every mutating method of LSGrid is applied to a
//     grid that has already solved (and therefore has a live cache), and the
//     result compared to the same mutation on a grid that rebuilds everything. A
//     setter that forgets to invalidate what it touched shows up here as a
//     numerical difference -- which is the failure mode automatic caching makes
//     dangerous, and the reason this sweep exists.
//
//  2. IT IS SAFE. A "nothing changed" claim may cost time, never memory safety.
//     `unset_changes()` used to be an unchecked assertion, and three sequences of
//     documented API calls turned it into an out-of-bounds read. Release wheels
//     are -O3 -DNDEBUG, so those were segfaults, not errors. The sections below
//     reproduce them; they also run under the valgrind / ASan+UBSan passes of the
//     cpp_unit_tests workflow, which is what proves the reuse decision is made
//     before anything is indexed.
//
//  3. IT IS CONTROLLABLE. allow_*_cache_reuse / prevent_*_cache_reuse do what
//     they say, per family, and the two families never write over each other.

#include <complex>
#include <cstdio>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "LSGrid.hpp"
#include "AlgorithmRegistry.hpp"
#include "powerflow_algorithm/BaseAlgo.hpp"
#include "case_exotic_elements.hpp"
#include "slack_helpers.hpp"

using Catch::Approx;
using ls2g::AlgorithmType;
using ls2g::CplxVect;
using ls2g::GridModelBusId;
using ls2g::LSGrid;
using ls2g::RealVect;
using ls2g::cplx_type;
using ls2g::real_type;

namespace {

// IEEE14 + SVC + storage + 3 HVDC lines + a phase-shifting transformer: every
// container the injection / admittance assembly can touch is non-empty.
LSGrid make_grid(){ return ls2g_test::make_exotic_elements_grid(); }

CplxVect flat_start(const LSGrid & grid)
{
    return CplxVect::Constant(static_cast<Eigen::Index>(grid.total_bus()),
                              cplx_type(grid.get_init_vm_pu(), 0.));
}

CplxVect solve_ac(LSGrid & grid){ return grid.ac_pf(flat_start(grid), 30, 1e-10); }
CplxVect solve_dc(LSGrid & grid){ return grid.dc_pf(flat_start(grid), 1, 1e-10); }

// new physical parameters (pu) for every powerline / transformer of the grid, topology unchanged
void update_all_powerlines(LSGrid & g)
{
    const int n = static_cast<int>(g.nb_powerline());
    RealVect r(n), x(n);
    CplxVect h1(n), h2(n);
    for(int i = 0; i < n; ++i){
        r(i) = 0.01 + 0.001 * i;
        x(i) = 0.05 + 0.01 * i;
        h1(i) = cplx_type(0.0005 * i, 0.002 * i);
        h2(i) = cplx_type(0.0003 * i, 0.003 * i);  // asymmetric on purpose
    }
    g.update_powerlines_parameters(r, x, h1, h2);
}

void update_all_trafos(LSGrid & g)
{
    const int n = static_cast<int>(g.nb_trafo());
    RealVect r(n), x(n);
    CplxVect b(n);
    for(int i = 0; i < n; ++i){
        r(i) = 0.005 + 0.001 * i;
        x(i) = 0.1 + 0.02 * i;
        b(i) = cplx_type(0.0002 * i, 0.004 * i);
    }
    g.update_trafos_parameters(r, x, b);
}

// every mutating entry point of LSGrid that can move a number in the powerflow.
// `apply` is run once, on a grid built by make_grid().
struct NamedMutation {
    const char * name;
    std::function<void(LSGrid &)> apply;
};

std::vector<NamedMutation> all_mutations()
{
    return {
        // --- injections -----------------------------------------------------
        {"change_p_load",      [](LSGrid & g){ g.change_p_load(3, 42.); }},
        {"change_q_load",      [](LSGrid & g){ g.change_q_load(3, 17.); }},
        {"change_p_gen",       [](LSGrid & g){ g.change_p_gen(1, 33.); }},
        {"change_q_gen",       [](LSGrid & g){ g.change_q_gen(1, 5.); }},
        {"change_v_gen",       [](LSGrid & g){ g.change_v_gen(1, 1.03); }},
        {"change_p_storage",   [](LSGrid & g){ g.change_p_storage(0, 7.); }},
        {"change_q_storage",   [](LSGrid & g){ g.change_q_storage(0, 3.); }},
        {"change_p_shunt",     [](LSGrid & g){ g.change_p_shunt(0, 2.); }},
        {"change_q_shunt",     [](LSGrid & g){ g.change_q_shunt(0, -12.); }},
        {"change_p_dcline",    [](LSGrid & g){ g.change_p_dcline(0, 11.); }},
        {"change_v1_dcline",   [](LSGrid & g){ g.change_v1_dcline(0, 1.04); }},
        {"change_v2_dcline",   [](LSGrid & g){ g.change_v2_dcline(0, 1.01); }},
        // --- connectivity ---------------------------------------------------
        {"deactivate_load",    [](LSGrid & g){ g.deactivate_load(2); }},
        {"deactivate_gen",     [](LSGrid & g){ g.deactivate_gen(3); }},
        {"deactivate_shunt",   [](LSGrid & g){ g.deactivate_shunt(0); }},
        {"deactivate_storage", [](LSGrid & g){ g.deactivate_storage(0); }},
        {"deactivate_svc",     [](LSGrid & g){ g.deactivate_svc(0); }},
        {"deactivate_powerline",       [](LSGrid & g){ g.deactivate_powerline(4); }},
        {"deactivate_powerline_side1", [](LSGrid & g){ g.deactivate_powerline_side1(5); }},
        {"deactivate_powerline_side2", [](LSGrid & g){ g.deactivate_powerline_side2(6); }},
        {"deactivate_trafo",           [](LSGrid & g){ g.deactivate_trafo(1); }},
        {"deactivate_trafo_side1",     [](LSGrid & g){ g.deactivate_trafo_side1(0); }},
        {"deactivate_dcline",          [](LSGrid & g){ g.deactivate_dcline(1); }},
        {"deactivate_dcline_side1",    [](LSGrid & g){ g.deactivate_dcline_side1(2); }},
        {"deactivate then reactivate a line",
            [](LSGrid & g){ g.deactivate_powerline(4); g.reactivate_powerline(4); }},
        // --- topology (element moved to another bus) ------------------------
        {"change_bus_load",        [](LSGrid & g){ g.change_bus_load_python(0, 4); }},
        {"change_bus_gen",         [](LSGrid & g){ g.change_bus_gen_python(2, 9); }},
        {"change_bus_shunt",       [](LSGrid & g){ g.change_bus_shunt_python(0, 3); }},
        {"change_bus_storage",     [](LSGrid & g){ g.change_bus_storage_python(0, 6); }},
        {"change_bus1_powerline",  [](LSGrid & g){ g.change_bus1_powerline_python(7, 2); }},
        {"change_bus2_powerline",  [](LSGrid & g){ g.change_bus2_powerline_python(8, 9); }},
        {"change_bus1_trafo",      [](LSGrid & g){ g.change_bus1_trafo_python(0, 3); }},
        // --- branch characteristics -----------------------------------------
        {"change_ratio_trafo",     [](LSGrid & g){ g.change_ratio_trafo(0, 1.05); }},
        {"change_trafo_neutral_ratio", [](LSGrid & g){ g.change_trafo_neutral_ratio(0, 1.05); }},
        {"change_shift_trafo_deg", [](LSGrid & g){ g.change_shift_trafo_deg(2, 4.); }},
        {"update_powerlines_parameters", [](LSGrid & g){ update_all_powerlines(g); }},
        {"update_trafos_parameters",     [](LSGrid & g){ update_all_trafos(g); }},
        {"update_one_powerline_parameters", [](LSGrid & g){
            g.update_one_powerline_parameters(3, 0.02, 0.08, cplx_type(1e-4, 2e-3), cplx_type(0., 1e-3)); }},
        {"update_one_trafo_parameters_full", [](LSGrid & g){
            g.update_one_trafo_parameters_full(1, 0.004, 0.3, cplx_type(1e-4, 2e-3), cplx_type(0., 0.)); }},
        {"update_one_trafo_parameters_full, with tap changers", [](LSGrid & g){
            const std::vector<real_type> pct = {-5., 0., 5.};
            g.set_trafo_ratio_tap_changer(0, -1, 1, {0.98, 1., 1.02}, pct, pct, pct, pct);
            g.update_one_trafo_parameters_full(0, 0.004, 0.3, cplx_type(1e-4, 2e-3), cplx_type(0., 1e-3)); }},
        {"change_trafo_neutral_ratio, with tap changers", [](LSGrid & g){
            const std::vector<real_type> pct = {-5., 0., 5.};
            g.set_trafo_ratio_tap_changer(0, -1, 1, {0.98, 1., 1.02}, pct, pct, pct, pct);
            g.change_trafo_neutral_ratio(0, 1.03); }},
        // --- slack ----------------------------------------------------------
        {"set_gen_can_join_slack",     [](LSGrid & g){ g.set_gen_can_join_slack(1, true); g.set_gen_slack_weight(1, 1.); }},
        {"a gen joining then leaving the slack",
            [](LSGrid & g){ ls2g_test::join_slack_gen(g, 1, 1.); ls2g_test::leave_slack_gen(g, 1); }},
        {"set_gen_slack_weight",       [](LSGrid & g){ g.set_gen_slack_weight(0, 2.); }},
        {"update_slack_weights_by_id", [](LSGrid & g){
            ls2g::IntVect ids(2); ids << 0, 1; g.update_slack_weights_by_id(ids); }},
        // --- global settings -------------------------------------------------
        {"turnedoff_no_pv",        [](LSGrid & g){ g.turnedoff_no_pv(); }},
        {"set_angle_ref_bus",          [](LSGrid & g){ ls2g_test::join_slack_gen(g, 1, 1.); g.set_angle_ref_bus(6); }},
        {"consider_only_main_component",   [](LSGrid & g){ g.deactivate_powerline(4); g.consider_only_main_component(); }},
        {"set_gen_regulated_bus",      [](LSGrid & g){ g.set_gen_regulated_bus(3, 9); }},
        // deactivate_bus is a deprecated no-op since the per-bus element counts became the
        // only statement of bus connectivity; it stays in the sweep to check it stays inert
        {"deactivate_bus (no-op)",     [](LSGrid & g){ g.deactivate_load(8); g.deactivate_bus_python(8); }},
        {"change_algorithm (ac)",  [](LSGrid & g){ g.change_algorithm(AlgorithmType::NRSing_SparseLU); }},
        {"set_sn_mva",             [](LSGrid & g){ g.set_sn_mva(50.); }},
        {"set_init_vm_pu",         [](LSGrid & g){ g.set_init_vm_pu(1.01); }},
    };
}

// mutations that only make sense (or only move a number) in AC
bool is_ac_only(const std::string & name)
{
    return name == "change_q_load" || name == "change_q_gen" || name == "change_v_gen" ||
           name == "change_q_storage" || name == "change_p_shunt" || name == "change_q_shunt" ||
           name == "change_bus_shunt" || name == "deactivate_shunt" || name == "deactivate_svc" ||
           name == "change_v1_dcline" || name == "change_v2_dcline" ||
           name == "turnedoff_no_pv" || name == "change_algorithm (ac)";
}

}  // anonymous namespace

// ---------------------------------------------------------------------------
// 1. reuse is invisible: every setter invalidates what it touched
// ---------------------------------------------------------------------------

TEST_CASE("every grid modification survives cache reuse", "[LSGrid][cache_reuse]")
{
    // Reference for each mutation: the same mutation applied to a grid that has
    // never solved and is not allowed to reuse anything, so it assembles the
    // whole problem from the containers. If a setter forgets to invalidate the
    // part of the cache it just invalidated in fact, the "cached" grid solves a
    // slightly different problem and the two voltages differ.
    for(const auto & mutation : all_mutations()){
        SECTION(std::string("ac: ") + mutation.name){
            LSGrid cached = make_grid();
            REQUIRE(solve_ac(cached).size() == 14);  // builds and marks the AC cache
            mutation.apply(cached);
            const CplxVect v_cached = solve_ac(cached);

            LSGrid rebuilt = make_grid();
            rebuilt.allow_cache_reuse(false);
            mutation.apply(rebuilt);
            const CplxVect v_rebuilt = solve_ac(rebuilt);

            REQUIRE(v_cached.size() == v_rebuilt.size());
            CHECK((v_cached - v_rebuilt).norm() < 1e-9);
        }
        if(is_ac_only(mutation.name)) continue;
        SECTION(std::string("dc: ") + mutation.name){
            LSGrid cached = make_grid();
            REQUIRE(solve_dc(cached).size() == 14);
            mutation.apply(cached);
            const CplxVect v_cached = solve_dc(cached);

            LSGrid rebuilt = make_grid();
            rebuilt.allow_cache_reuse(false);
            mutation.apply(rebuilt);
            const CplxVect v_rebuilt = solve_dc(rebuilt);

            REQUIRE(v_cached.size() == v_rebuilt.size());
            CHECK((v_cached - v_rebuilt).norm() < 1e-9);
        }
    }
}

TEST_CASE("an SVC's b0 leaves and follows Ybus with the SVC itself", "[LSGrid][cache_reuse]")
{
    // b0 is stamped into Ybus, so disconnecting, reconnecting or moving an SVC that has
    // one changes Ybus: the sweep above cannot see it, its SVC has none
    const auto with_b0 = [](){
        LSGrid g = make_grid();
        RealVect b0(1);
        b0 << 0.05;
        g.set_svc_b0(b0);
        return g;
    };
    const std::vector<NamedMutation> mutations = {
        {"deactivate_svc", [](LSGrid & g){ g.deactivate_svc(0); }},
        {"change_bus_svc", [](LSGrid & g){ g.change_bus_svc_python(0, 4); }},
    };
    for(const auto & mutation : mutations){
        SECTION(mutation.name){
            LSGrid cached = with_b0();
            REQUIRE(solve_ac(cached).size() == 14);
            mutation.apply(cached);
            const CplxVect v_cached = solve_ac(cached);

            LSGrid rebuilt = with_b0();
            rebuilt.allow_cache_reuse(false);
            mutation.apply(rebuilt);
            const CplxVect v_rebuilt = solve_ac(rebuilt);

            REQUIRE(v_cached.size() == v_rebuilt.size());
            CHECK((v_cached - v_rebuilt).norm() < 1e-9);
        }
    }
    SECTION("reactivate_svc"){
        LSGrid cached = with_b0();
        cached.deactivate_svc(0);
        REQUIRE(solve_ac(cached).size() == 14);
        cached.reactivate_svc(0);
        const CplxVect v_cached = solve_ac(cached);

        LSGrid rebuilt = with_b0();
        rebuilt.allow_cache_reuse(false);
        const CplxVect v_rebuilt = solve_ac(rebuilt);

        REQUIRE(v_cached.size() == v_rebuilt.size());
        CHECK((v_cached - v_rebuilt).norm() < 1e-9);
    }
}

TEST_CASE("a phase shifter's ratio moves its DC injections too", "[LSGrid][cache_reuse]")
{
    // shift / (x * ratio) is stamped into the DC Sbus: the sweep above cannot see it, its
    // transformers have no shift
    const auto with_shift = [](){
        LSGrid g = make_grid();
        g.change_shift_trafo_deg(2, 10.);
        return g;
    };
    const std::vector<NamedMutation> mutations = {
        {"change_ratio_trafo", [](LSGrid & g){ g.change_ratio_trafo(2, 1.2); }},
        {"change_trafo_neutral_ratio", [](LSGrid & g){ g.change_trafo_neutral_ratio(2, 1.2); }},
    };
    for(const auto & mutation : mutations){
        SECTION(mutation.name){
            LSGrid cached = with_shift();
            REQUIRE(solve_dc(cached).size() == 14);
            mutation.apply(cached);
            const CplxVect v_cached = solve_dc(cached);

            LSGrid rebuilt = with_shift();
            rebuilt.allow_cache_reuse(false);
            mutation.apply(rebuilt);
            const CplxVect v_rebuilt = solve_dc(rebuilt);

            REQUIRE(v_cached.size() == v_rebuilt.size());
            CHECK((v_cached - v_rebuilt).norm() < 1e-9);
        }
    }
}

// ---------------------------------------------------------------------------
// physical parameters: the values of Ybus are refreshed, the analysis is not redone
// ---------------------------------------------------------------------------

TEST_CASE("updating the physical parameters does not trigger a new symbolic analysis",
          "[LSGrid][cache_reuse][update_parameters]")
{
    // Only the numbers of Ybus change (same buses, same statuses, same sparsity
    // pattern): the linear solver must reuse its symbolic analysis and only
    // refactorize. Counted with the linear solver statistics.
    //
    // This is decided by the solvers, not by the setters: NRAlgo::solve and
    // BaseDCAlgo::solve take the numeric-refactorize path when Ybus was recomputed with
    // the same sparsity pattern (a pattern change is flagged separately, see the control
    // test below). Before that, any change flagged with tell_recompute_ybus() -- these
    // setters, change_ratio_trafo, change_shift_trafo -- rebuilt everything, analysis
    // included.
    struct Family {
        const char * name;
        AlgorithmType algo;
        bool ac;
    };
    for(const Family & fam : {Family{"ac", AlgorithmType::NR_SparseLU, true},
                              Family{"dc", AlgorithmType::DC_SparseLU, false}}){
        SECTION(std::string(fam.name) + ": lines and trafos"){
            LSGrid grid = make_grid();
            grid.change_algorithm(fam.algo);
            const auto solve = [&](LSGrid & g){ return fam.ac ? solve_ac(g) : solve_dc(g); };
            const auto stats = [&](const LSGrid & g){
                return fam.ac ? g.get_algo().get_linear_solver_stats()
                              : g.get_dc_algo().get_linear_solver_stats(); };

            REQUIRE(solve(grid).size() == 14);
            const auto before = stats(grid);
            REQUIRE(before.nb_analyze >= 1);

            update_all_powerlines(grid);
            update_all_trafos(grid);
            const CplxVect v = solve(grid);
            REQUIRE(v.size() == 14);
            const auto after = stats(grid);

            // the analysis is NOT performed again ...
            CHECK(after.nb_analyze == before.nb_analyze);
            // ... but the new values were factorized
            CHECK(after.nb_factorize + after.nb_refactorize > before.nb_factorize + before.nb_refactorize);

            // and the answer is the one of a grid that never reused anything
            LSGrid ref = make_grid();
            ref.change_algorithm(fam.algo);
            ref.allow_cache_reuse(false);
            update_all_powerlines(ref);
            update_all_trafos(ref);
            CHECK((v - solve(ref)).norm() < 1e-9);
        }
    }
}

TEST_CASE("the linear solver statistics do count a new analysis",
          "[LSGrid][cache_reuse][update_parameters]")
{
    // re-activating a line can add a coefficient to Ybus, so the solver is told the
    // pattern changed. If this stopped counting, the test above would prove nothing.
    LSGrid grid = make_grid();
    grid.change_algorithm(AlgorithmType::NR_SparseLU);
    grid.deactivate_powerline(4);
    REQUIRE(solve_ac(grid).size() == 14);
    const auto before = grid.get_algo().get_linear_solver_stats();
    grid.reactivate_powerline(4);
    REQUIRE(solve_ac(grid).size() == 14);
    CHECK(grid.get_algo().get_linear_solver_stats().nb_analyze > before.nb_analyze);
}

TEST_CASE("a long run of modifications stays identical with and without reuse", "[LSGrid][cache_reuse]")
{
    // the sweep above applies one mutation to a freshly-solved grid; here the
    // cache is carried across many solves, so an invalidation that is merely
    // *late* (rather than missing) also shows up.
    LSGrid cached = make_grid();
    LSGrid rebuilt = make_grid();
    rebuilt.allow_cache_reuse(false);

    for(int step = 0; step < 12; ++step){
        const auto mutate = [step](LSGrid & g){
            g.change_p_load(step % 11, 10. + step);
            g.change_q_load((step + 3) % 11, 2. + 0.5 * step);
            if(step == 3) g.deactivate_powerline(4);
            if(step == 5) g.change_bus_gen_python(2, 9);
            if(step == 7) g.reactivate_powerline(4);
            if(step == 9) g.change_v_gen(1, 1.035);
        };
        mutate(cached);
        mutate(rebuilt);

        // alternate the two families: each must stay on its own cache
        const CplxVect v_cached = (step % 2 == 0) ? solve_ac(cached) : solve_dc(cached);
        const CplxVect v_rebuilt = (step % 2 == 0) ? solve_ac(rebuilt) : solve_dc(rebuilt);
        REQUIRE(v_cached.size() == v_rebuilt.size());
        CHECK((v_cached - v_rebuilt).norm() < 1e-9);
    }
}

// ---------------------------------------------------------------------------
// 2. reuse is safe: a wrong "nothing changed" costs time, never memory safety
// ---------------------------------------------------------------------------

TEST_CASE("a 'nothing changed' claim never makes a powerflow read data that was never built",
          "[LSGrid][cache_reuse][unset_changes]")
{
    // `unset_changes()` asserted "the cached solver-side data matches the grid",
    // for BOTH families at once, and nothing checked it. Every sequence here
    // segfaulted before the cache-consistency guard in _pre_process_solver_impl.
    // It is still reachable today: `unset_changes()` is kept for backward
    // compatibility, and does still mark when automatic reuse is off.
    SECTION("on a grid that was never solved at all"){
        LSGrid grid = make_grid();
        grid.allow_cache_reuse(false);  // so unset_changes() is not a no-op
        grid.unset_changes();           // nothing has been built yet: the claim is false
        REQUIRE(solve_ac(grid).size() == 14);
    }
    SECTION("AC after a DC solve: the AC family has nothing cached"){
        LSGrid grid = make_grid();
        grid.allow_cache_reuse(false);
        REQUIRE(solve_dc(grid).size() == 14);
        grid.unset_changes();
        const CplxVect v = solve_ac(grid);
        REQUIRE(v.size() == 14);

        LSGrid ref = make_grid();
        CHECK((v - solve_ac(ref)).norm() < 1e-9);
    }
    SECTION("DC after an AC solve: the DC family has nothing cached"){
        LSGrid grid = make_grid();
        grid.allow_cache_reuse(false);
        REQUIRE(solve_ac(grid).size() == 14);
        grid.unset_changes();
        const CplxVect v = solve_dc(grid);
        REQUIRE(v.size() == 14);

        LSGrid ref = make_grid();
        CHECK((v - solve_dc(ref)).norm() < 1e-9);
    }
    SECTION("alternating families, marking both after each solve"){
        LSGrid grid = make_grid();
        grid.allow_cache_reuse(false);
        LSGrid ref_ac = make_grid();
        LSGrid ref_dc = make_grid();
        const CplxVect v_ac_ref = solve_ac(ref_ac);
        const CplxVect v_dc_ref = solve_dc(ref_dc);
        for(int round = 0; round < 3; ++round){
            CHECK((solve_ac(grid) - v_ac_ref).norm() < 1e-9);
            grid.unset_changes();
            CHECK((solve_dc(grid) - v_dc_ref).norm() < 1e-9);
            grid.unset_changes();
        }
    }
    SECTION("set_state cannot leave a stale cache behind"){
        // a same-sized grid restored into an LSGrid that already solved: the
        // structural checks alone would not notice, so set_state invalidates.
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);  // grid now carries a live AC cache
        REQUIRE_FALSE(grid.get_ac_algo_controler().need_reset_solver());

        LSGrid other = make_grid();
        other.deactivate_powerline(4);
        other.change_p_load(3, 77.);
        LSGrid::StateRes state = other.get_state();
        grid.set_state(state);

        // cold, whatever this instance had cached before
        CHECK(grid.get_ac_algo_controler().need_reset_solver());
        CHECK(grid.get_dc_algo_controler().need_reset_solver());

        const CplxVect v = solve_ac(grid);
        REQUIRE(v.size() == 14);
        LSGrid ref = make_grid();
        ref.allow_cache_reuse(false);
        ref.deactivate_powerline(4);
        ref.change_p_load(3, 77.);
        CHECK((v - solve_ac(ref)).norm() < 1e-9);
    }
}

TEST_CASE("unset_changes never records a claim the cache cannot back",
          "[LSGrid][cache_reuse][unset_changes]")
{
    // `unset_changes()` marks BOTH families -- that is its historical contract and
    // code written before 1.0.0 relies on it. It is also what used to make it
    // dangerous: a family that had never solved got marked "in sync" next to one
    // that had, and its next powerflow took the "nothing to rebuild" path with an
    // empty bus labelling, indexing it with bus ids in the hundreds. Under
    // -O3 -DNDEBUG (what the wheels ship) that is a segfault, not an error.
    //
    // It still marks both families. What changed is that each one is verified first,
    // so the claim is only ever RECORDED where it is true; a family that cannot back
    // it is retired instead and rebuilds on its next powerflow. The powerflow path
    // no longer re-checks, which is the whole point -- so these sections are what
    // stands between `unset_changes()` and an out-of-bounds read.
    LSGrid ref_ac = make_grid();
    LSGrid ref_dc = make_grid();
    const CplxVect v_ac_ref = solve_ac(ref_ac);
    const CplxVect v_dc_ref = solve_dc(ref_dc);

    SECTION("a family that never solved is retired, not marked"){
        LSGrid grid = make_grid();
        grid.unset_changes();   // neither family has built anything

        CHECK(grid.get_ac_algo_controler().need_reset_solver());
        CHECK(grid.get_dc_algo_controler().need_reset_solver());
        CHECK((solve_ac(grid) - v_ac_ref).norm() < 1e-9);
        CHECK((solve_dc(grid) - v_dc_ref).norm() < 1e-9);
    }
    SECTION("the family that did solve is marked, the other is retired"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);   // AC has a live cache, DC has nothing
        grid.unset_changes();

        CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());  // true claim, recorded
        CHECK(grid.get_dc_algo_controler().need_reset_solver());        // false claim, refused
        CHECK((solve_dc(grid) - v_dc_ref).norm() < 1e-9);
        CHECK((solve_ac(grid) - v_ac_ref).norm() < 1e-9);
    }
    SECTION("and the other way round"){
        LSGrid grid = make_grid();
        REQUIRE(solve_dc(grid).size() == 14);
        grid.unset_changes();

        CHECK_FALSE(grid.get_dc_algo_controler().need_reset_solver());
        CHECK(grid.get_ac_algo_controler().need_reset_solver());
        CHECK((solve_ac(grid) - v_ac_ref).norm() < 1e-9);
    }
    SECTION("a pending topology change is not papered over"){
        // The dangerous direction, and the reason unset_changes() refreshes the bus
        // status before comparing: called with a real change outstanding, "forget
        // past changes" would drop it and solve the OLD system with the new grid.
        // The connectivity comparison is what refuses.
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        grid.deactivate_powerline(4);
        grid.unset_changes();
        CHECK(grid.get_ac_algo_controler().need_reset_solver());

        LSGrid ref = make_grid();
        ref.deactivate_powerline(4);
        CHECK((solve_ac(grid) - solve_ac(ref)).norm() < 1e-9);
    }
    SECTION("a genuinely up-to-date cache is left alone, however often it is claimed"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        for(int i = 0; i < 3; ++i){
            grid.unset_changes();
            CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());
            CHECK((solve_ac(grid) - v_ac_ref).norm() < 1e-9);
        }
    }
    SECTION("turning one family's reuse off does not make the other unsafe"){
        // the sequence that used to segfault: both families marked, only one built
        LSGrid grid = make_grid();
        grid.allow_ac_cache_reuse(false);
        grid.unset_changes();
        CHECK((solve_dc(grid) - v_dc_ref).norm() < 1e-9);

        LSGrid grid2 = make_grid();
        grid2.allow_dc_cache_reuse(false);
        grid2.unset_changes();
        CHECK((solve_ac(grid2) - v_ac_ref).norm() < 1e-9);

        LSGrid grid3 = make_grid();
        REQUIRE(solve_ac(grid3).size() == 14);
        grid3.allow_ac_cache_reuse(false);
        grid3.unset_changes();
        CHECK((solve_dc(grid3) - v_dc_ref).norm() < 1e-9);
    }
}

// ---------------------------------------------------------------------------
// 3b. a cache is one object, and it belongs to one owner
// ---------------------------------------------------------------------------

TEST_CASE("a build into someone else's cache never leaves this grid solving a mixture",
          "[LSGrid][cache_reuse][batch]")
{
    // `pre_process_solver` serves two kinds of caller: this grid (ac_pf / dc_pf /
    // check_solution pass ac_cache_ / dc_cache_) and a foreign builder -- the batch
    // algorithms, which pass a cache they own.
    //
    // For the foreign one, the grid's own cache is still an output: the NR
    // extensions are not built from what the solver was handed, they are pulled out
    // of the LSGrid through `lsgrid_ptr`, and they read the labelling AND the pv-pq
    // split (see fill_voltage_control_solver_data's use of bus_pq). So the build has
    // to publish there. What it must never do is leave that publication looking like
    // a cache: the labelling and the split would be the caller's while the matrix
    // and the injections are still this grid's, which is the right size, passes
    // every structural check, converges, and is wrong.
    //
    // Retiring the snapshot is what prevents it, and that is what these sections
    // pin. Note what is NOT tested here: that the nine parts cannot be handed over
    // separately in the first place. That is not a runtime property any more, it is
    // the type -- SolverSideCache is one object, so there is nothing to mismatch.
    SECTION("AC"){
        LSGrid grid = make_grid();
        const CplxVect v_before = solve_ac(grid);
        REQUIRE(v_before.size() == 14);
        REQUIRE_FALSE(grid.get_ac_algo_controler().need_reset_solver());  // cache is live

        // exactly what a batch does: its own cache, its own control
        ls2g::AcSolverCache foreign;
        const ls2g::AlgoControl foreign_control;  // default ctor: everything changed
        grid.build_solver_input(flat_start(grid), foreign, foreign_control);

        // it built the WHOLE cache into the caller's object ...
        CHECK(foreign.mat.rows() == 14);
        CHECK(foreign.mat.cols() == 14);
        CHECK(foreign.inj.size() == 14);
        CHECK(foreign.slack_weights.size() == 14);
        CHECK(foreign.bus_pq.size() > 0);
        CHECK(foreign.id_solver_to_me.size() == 14);
        // ... published the labelling and the split the NR extensions read back ...
        CHECK(grid.get_ac_pq_solver().size() == foreign.bus_pq.size());
        CHECK(grid.get_ac_pv_solver().size() == foreign.bus_pv.size());
        // ... and retired this grid's own cache rather than leaving it a mixture
        CHECK(grid.get_ac_algo_controler().need_reset_solver());

        // so the grid's own next powerflow is unaffected by the detour
        CHECK((solve_ac(grid) - v_before).norm() < 1e-9);
    }
    SECTION("DC"){
        LSGrid grid = make_grid();
        const CplxVect v_before = solve_dc(grid);
        REQUIRE(v_before.size() == 14);
        REQUIRE_FALSE(grid.get_dc_algo_controler().need_reset_solver());

        ls2g::DcSolverCache foreign;
        const ls2g::AlgoControl foreign_control;
        grid.build_dc_solver_input(flat_start(grid), foreign, foreign_control);

        CHECK(foreign.mat.rows() == 14);
        CHECK(foreign.inj.size() == 14);
        CHECK(grid.get_dc_pq_solver().size() == foreign.bus_pq.size());
        CHECK(grid.get_dc_algo_controler().need_reset_solver());

        CHECK((solve_dc(grid) - v_before).norm() < 1e-9);
    }
    SECTION("a foreign build ignores a 'nothing changed' control"){
        // The own / foreign distinction used to be a runtime flag inside ONE
        // function (`own_cache = _is_own_cache(cache)`); it is now which of two
        // functions you call, and `build_solver_input` hardcodes a full rebuild
        // instead of consulting the reuse policy.
        //
        // This is the section that would catch that being undone. `solver_control`,
        // the connectivity snapshot and the change flags all describe THIS grid and
        // say nothing about the caller's cache -- so honouring a "nothing changed"
        // claim about a foreign cache means re-stamping only part of it and leaving
        // the rest from whatever was there before. Here "before" is nothing at all,
        // so a foreign build that believed the claim would hand back an empty
        // labelling and an empty matrix; with a non-empty one it would be worse than
        // empty, because every size would still look right.
        LSGrid grid = make_grid();
        const CplxVect v_before = solve_ac(grid);
        REQUIRE(v_before.size() == 14);

        ls2g::AcSolverCache foreign;   // nothing has ever been built into it
        ls2g::AlgoControl lying_control;
        lying_control.tell_none_changed();   // ... and a control that says so is fine
        grid.build_solver_input(flat_start(grid), foreign, lying_control);

        // built in full regardless of what the control claimed
        CHECK(foreign.mat.rows() == 14);
        CHECK(foreign.mat.cols() == 14);
        CHECK(foreign.inj.size() == 14);
        CHECK(foreign.slack_weights.size() == 14);
        CHECK(foreign.bus_pq.size() > 0);
        CHECK(foreign.id_solver_to_me.size() == 14);
        CHECK(foreign.id_me_to_solver.size() == grid.total_bus());

        // and the grid's own next powerflow is still unaffected by the detour
        CHECK((solve_ac(grid) - v_before).norm() < 1e-9);
    }
    SECTION("one family's foreign build leaves the other family's cache alone"){
        LSGrid grid = make_grid();
        const CplxVect v_ac_before = solve_ac(grid);
        const CplxVect v_dc_before = solve_dc(grid);

        ls2g::DcSolverCache foreign;
        const ls2g::AlgoControl foreign_control;
        grid.build_dc_solver_input(flat_start(grid), foreign, foreign_control);

        CHECK(grid.get_dc_algo_controler().need_reset_solver());
        CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());  // AC untouched
        CHECK((solve_ac(grid) - v_ac_before).norm() < 1e-9);
        CHECK((solve_dc(grid) - v_dc_before).norm() < 1e-9);
    }
}

// ---------------------------------------------------------------------------
// 4. nothing cached ever crosses a serialization boundary
// ---------------------------------------------------------------------------

TEST_CASE("a deserialized grid always starts with a cold cache", "[LSGrid][cache_reuse][serialization]")
{
    // The solver caches are derived state: a second copy of something the elements
    // already determine. Restoring one from a file would mean trusting a copy that
    // cannot be checked against the elements it claims to describe -- check_grid()
    // can validate an index, it cannot validate "this really is the admittance
    // matrix of this grid" -- so none of it is serialized, and the bus-connectivity
    // snapshot that IS in the layout is not believed on the way back in either.
    const auto check_cold = [](const LSGrid & g){
        // both families ask for a full rebuild ...
        CHECK(g.get_ac_algo_controler().need_reset_solver());
        CHECK(g.get_dc_algo_controler().need_reset_solver());
        // ... and nothing solver-side came back from the file
        CHECK(g.get_ac_pv_solver().size() == 0);
        CHECK(g.get_dc_pv_solver().size() == 0);
        CHECK(g.get_ac_pq_solver().size() == 0);
        CHECK(g.get_dc_pq_solver().size() == 0);
        CHECK(g.get_ac_slack_weights_solver().size() == 0);
        CHECK(g.get_dc_slack_weights_solver().size() == 0);
        CHECK(g.id_me_to_ac_solver().size() == 0);
        CHECK(g.id_me_to_dc_solver().size() == 0);
    };

    SECTION("through get_state / set_state (the pickle path)"){
        LSGrid source = make_grid();
        REQUIRE(solve_ac(source).size() == 14);   // source carries a live AC cache
        REQUIRE(solve_dc(source).size() == 14);   // ... and a live DC one
        LSGrid::StateRes state = source.get_state();

        // restored INTO a grid that has already solved: a fresh LSGrid is cold to
        // begin with, so it would not tell us whether set_state invalidates
        LSGrid restored = make_grid();
        REQUIRE(solve_ac(restored).size() == 14);
        REQUIRE(solve_dc(restored).size() == 14);
        REQUIRE_FALSE(restored.get_ac_algo_controler().need_reset_solver());
        restored.set_state(state);
        check_cold(restored);

        // and it still solves to the same answer as a grid that never serialized
        LSGrid ref = make_grid();
        ref.allow_cache_reuse(false);
        CHECK((solve_ac(restored) - solve_ac(ref)).norm() < 1e-9);
        CHECK((solve_dc(restored) - solve_dc(ref)).norm() < 1e-9);
    }

    SECTION("through save_binary / load_binary"){
        LSGrid source = make_grid();
        REQUIRE(solve_ac(source).size() == 14);
        REQUIRE(solve_dc(source).size() == 14);

        const std::string path = "test_cache_reuse_cold_load.lsb";
        source.save_binary(path);
        LSGrid restored = LSGrid::load_binary(path);
        std::remove(path.c_str());
        check_cold(restored);

        LSGrid ref = make_grid();
        ref.allow_cache_reuse(false);
        CHECK((solve_ac(restored) - solve_ac(ref)).norm() < 1e-9);
        CHECK((solve_dc(restored) - solve_dc(ref)).norm() < 1e-9);
    }

    SECTION("there is no cache metadata left in StateRes to hand-edit"){
        // This section used to poison StateRes' bus-connectivity photograph -- the
        // one piece of cache metadata a serialized grid carried -- and check that a
        // crafted file still could not authorize any reuse. That field is gone: a
        // bus entering or leaving the solved system is reported by
        // SubstationContainer's element counts as it happens, so nothing about the
        // cache needs to survive a save any more. The attack surface was removed
        // rather than defended, which is why there is nothing to poison here.
        //
        // What remains testable is the property it was protecting: a restored grid
        // is cold and answers exactly like one that never cached. Element status
        // (which the counts are derived from) IS still serialized, so a faithful
        // round trip must not smuggle warmth in with it.
        LSGrid source = make_grid();
        REQUIRE(solve_ac(source).size() == 14);
        source.deactivate_powerline(4);          // a real connectivity change
        REQUIRE(solve_ac(source).size() == 14);
        LSGrid::StateRes state = source.get_state();

        LSGrid restored = make_grid();
        REQUIRE(solve_ac(restored).size() == 14);   // warm, and for a DIFFERENT topology
        restored.set_state(state);
        check_cold(restored);

        LSGrid ref = make_grid();
        ref.allow_cache_reuse(false);
        ref.deactivate_powerline(4);
        CHECK((solve_ac(restored) - solve_ac(ref)).norm() < 1e-9);
    }
}

// ---------------------------------------------------------------------------
// 3. reuse is controllable
// ---------------------------------------------------------------------------

TEST_CASE("cache reuse is on by default and marks only the family that ran", "[LSGrid][cache_reuse]")
{
    LSGrid grid = make_grid();
    CHECK(grid.get_allow_cache_reuse());
    CHECK(grid.get_allow_ac_cache_reuse());
    CHECK(grid.get_allow_dc_cache_reuse());

    // before any powerflow both families ask for a full rebuild
    CHECK(grid.get_ac_algo_controler().need_reset_solver());
    CHECK(grid.get_dc_algo_controler().need_reset_solver());

    REQUIRE(solve_ac(grid).size() == 14);
    // ... and after an AC solve, ONLY the AC family is marked in sync
    CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());
    CHECK_FALSE(grid.get_ac_algo_controler().has_dimension_changed());
    CHECK(grid.get_dc_algo_controler().need_reset_solver());

    REQUIRE(solve_dc(grid).size() == 14);
    CHECK_FALSE(grid.get_dc_algo_controler().need_reset_solver());
    CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());

    // a modification invalidates both (it is a modification of the grid, which
    // both families model)
    grid.change_p_load(0, 25.);
    CHECK(grid.get_ac_algo_controler().need_recompute_sbus());
    CHECK(grid.get_dc_algo_controler().need_recompute_sbus());
}

TEST_CASE("the two families keep separate solver-side data", "[LSGrid][cache_reuse]")
{
    LSGrid grid = make_grid();
    // nothing built yet
    CHECK(grid.get_ac_pv_solver().size() == 0);
    CHECK(grid.get_dc_pv_solver().size() == 0);

    REQUIRE(solve_ac(grid).size() == 14);
    CHECK(grid.get_ac_pv_solver().size() > 0);
    CHECK(grid.get_ac_slack_weights_solver().size() > 0);
    CHECK(grid.get_dc_pv_solver().size() == 0);          // untouched by the AC solve
    CHECK(grid.get_dc_slack_weights_solver().size() == 0);

    const auto ac_pv = grid.get_ac_pv_solver();
    const auto ac_pq = grid.get_ac_pq_solver();
    const RealVect ac_sw = grid.get_ac_slack_weights_solver();

    REQUIRE(solve_dc(grid).size() == 14);
    CHECK(grid.get_dc_pv_solver().size() > 0);
    CHECK(grid.get_dc_slack_weights_solver().size() > 0);

    // the DC solve must not have written over the AC family's copies
    REQUIRE(grid.get_ac_pv_solver().size() == ac_pv.size());
    REQUIRE(grid.get_ac_pq_solver().size() == ac_pq.size());
    REQUIRE(grid.get_ac_slack_weights_solver().size() == ac_sw.size());
    for(std::size_t k = 0; k < ac_pv.size(); ++k) CHECK(grid.get_ac_pv_solver()(k) == ac_pv(k));
    for(std::size_t k = 0; k < ac_pq.size(); ++k) CHECK(grid.get_ac_pq_solver()(k) == ac_pq(k));
    CHECK((RealVect(grid.get_ac_slack_weights_solver()) - ac_sw).norm() == Approx(0.).margin(1e-14));
}

TEST_CASE("prevent_*_cache_reuse forces the next powerflow to rebuild", "[LSGrid][cache_reuse]")
{
    SECTION("per family"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        REQUIRE(solve_dc(grid).size() == 14);
        CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());
        CHECK_FALSE(grid.get_dc_algo_controler().need_reset_solver());

        grid.prevent_ac_cache_reuse();
        CHECK(grid.get_ac_algo_controler().need_reset_solver());
        CHECK_FALSE(grid.get_dc_algo_controler().need_reset_solver());  // DC untouched

        grid.prevent_dc_cache_reuse();
        CHECK(grid.get_dc_algo_controler().need_reset_solver());

        // and the rebuilt answers are the same ones
        LSGrid ref = make_grid();
        ref.allow_cache_reuse(false);
        CHECK((solve_ac(grid) - solve_ac(ref)).norm() < 1e-9);
        CHECK((solve_dc(grid) - solve_dc(ref)).norm() < 1e-9);
    }
    SECTION("both, and under its historical name"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        REQUIRE(solve_dc(grid).size() == 14);
        grid.tell_solver_need_reset();  // == prevent_cache_reuse()
        CHECK(grid.get_ac_algo_controler().need_reset_solver());
        CHECK(grid.get_dc_algo_controler().need_reset_solver());
        CHECK(solve_ac(grid).size() == 14);
    }
    SECTION("it is a one-shot invalidation, not a mode"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        grid.prevent_cache_reuse();
        REQUIRE(solve_ac(grid).size() == 14);
        CHECK(grid.get_allow_cache_reuse());                             // still enabled
        CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());   // and marked again
    }
}

TEST_CASE("allow_cache_reuse(false) keeps a family rebuilding for good", "[LSGrid][cache_reuse]")
{
    LSGrid grid = make_grid();
    grid.allow_ac_cache_reuse(false);
    CHECK_FALSE(grid.get_allow_ac_cache_reuse());
    CHECK(grid.get_allow_dc_cache_reuse());
    CHECK_FALSE(grid.get_allow_cache_reuse());  // "both" is false as soon as one is

    for(int i = 0; i < 3; ++i){
        REQUIRE(solve_ac(grid).size() == 14);
        // never marked in sync, however many times it solves
        CHECK(grid.get_ac_algo_controler().need_reset_solver());
    }
    // the DC family is unaffected by the AC switch
    REQUIRE(solve_dc(grid).size() == 14);
    CHECK_FALSE(grid.get_dc_algo_controler().need_reset_solver());

    // ... and unset_changes() cannot re-enable what the flag forbids
    grid.unset_changes();
    LSGrid ref = make_grid();
    ref.allow_cache_reuse(false);
    CHECK((solve_ac(grid) - solve_ac(ref)).norm() < 1e-9);
}

TEST_CASE("unset_changes is a no-op when both families cache automatically", "[LSGrid][cache_reuse]")
{
    LSGrid grid = make_grid();
    REQUIRE(solve_ac(grid).size() == 14);
    grid.prevent_cache_reuse();
    REQUIRE(grid.get_ac_algo_controler().need_reset_solver());
    grid.unset_changes();  // both families are automatic: nothing must happen
    CHECK(grid.get_ac_algo_controler().need_reset_solver());
    CHECK(grid.get_dc_algo_controler().need_reset_solver());
}

TEST_CASE("changing the algorithm invalidates that family's cache", "[LSGrid][cache_reuse]")
{
    LSGrid grid = make_grid();
    REQUIRE(solve_ac(grid).size() == 14);
    REQUIRE(solve_dc(grid).size() == 14);
    CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());
    CHECK_FALSE(grid.get_dc_algo_controler().need_reset_solver());

    grid.change_algorithm(AlgorithmType::NRSing_SparseLU);  // an AC solver
    CHECK(grid.get_ac_algo_controler().need_reset_solver());
    CHECK_FALSE(grid.get_dc_algo_controler().need_reset_solver());  // DC keeps its cache

    const CplxVect v = solve_ac(grid);
    REQUIRE(v.size() == 14);
    LSGrid ref = make_grid();
    ref.allow_cache_reuse(false);
    ref.change_algorithm(AlgorithmType::NRSing_SparseLU);
    CHECK((v - solve_ac(ref)).norm() < 1e-9);
}

TEST_CASE("a divergence keeps the cached data and the last iterate, and rebuilds next", "[LSGrid][cache_reuse]")
{
    // Divergence is a numerical failure, not a data one: Ybus / Sbus and the
    // labelling still describe the grid, and are kept. The algorithm is not
    // reset either -- its last iterate, error and iteration count are what a
    // caller wants to read after a failed solve -- and the next solve rebuilds
    // the algorithm's internals from the cached matrices (algo_needs_rebuild)
    // instead of reusing a factorization of a system it gave up on.
    LSGrid grid = make_grid();
    REQUIRE(solve_ac(grid).size() == 14);
    const Eigen::Index nb_solver = grid.get_V_solver().size();

    // make it diverge: one iteration is not enough from a flat start
    const CplxVect diverged = grid.ac_pf(flat_start(grid), 1, 1e-12);
    CHECK(diverged.size() == 0);
    CHECK_FALSE(grid.get_algo().converged());
    CHECK(grid.get_algo().get_error() == ls2g::ErrorType::TooManyIterations);
    CHECK(grid.get_algo().get_nb_iter() == 1);
    CHECK(grid.get_V_solver().size() == nb_solver);  // the iterate it stopped at
    CHECK(grid.get_V_solver().allFinite());

    // the same grid, solved properly again, must reach the reference solution
    const CplxVect v = solve_ac(grid);
    REQUIRE(v.size() == 14);
    LSGrid ref = make_grid();
    ref.allow_cache_reuse(false);
    CHECK((v - solve_ac(ref)).norm() < 1e-9);

    // and so must a grid modified while it was in the diverged state
    grid.change_p_load(2, 55.);
    const CplxVect v2 = solve_ac(grid);
    REQUIRE(v2.size() == 14);
    LSGrid ref2 = make_grid();
    ref2.allow_cache_reuse(false);
    ref2.change_p_load(2, 55.);
    CHECK((v2 - solve_ac(ref2)).norm() < 1e-9);
}

TEST_CASE("max_iter = 0 leaves the pre-iteration state readable", "[LSGrid][cache_reuse]")
{
    // BaseAlgo::check_iter_tol documents max_iter = 0 as a legitimate call that
    // returns the pre-iteration state: the algorithm seeds V, builds the
    // Jacobian's sparsity and stops before its first step. It reports "not
    // converged" -- it never had the chance to be -- and process_results used to
    // reset the algorithm on any "not converged", destroying the very state the
    // call exists to expose (an external batched solver seeds itself from
    // get_V_solver / get_J_solver this way, and segfaulted on the empty vectors
    // it found instead).
    LSGrid grid = make_grid();
    grid.change_algorithm(AlgorithmType::NR_SparseLU);
    REQUIRE(solve_ac(grid).size() == 14);
    const Eigen::Index nb_solver = grid.get_V_solver().size();
    REQUIRE(nb_solver > 0);

    const CplxVect res = grid.ac_pf(flat_start(grid), 0, 1e-10);
    CHECK(res.size() == 0);  // not a converged solution, and not reported as one
    CHECK_FALSE(grid.get_algo().converged());
    CHECK(grid.get_algo().get_nb_iter() == 0);
    CHECK(grid.get_algo().get_error() == ls2g::ErrorType::TooManyIterations);

    // the pre-iteration state is there: the seeded voltages (flat angles, since
    // the seed is a flat start) and a Jacobian with its sparsity built
    REQUIRE(grid.get_V_solver().size() == nb_solver);
    CHECK(grid.get_V_solver().allFinite());
    CHECK(grid.get_Va_solver().size() == nb_solver);
    CHECK(grid.get_Va_solver().cwiseAbs().maxCoeff() < 1e-12);
    CHECK(grid.get_Vm_solver().size() == nb_solver);
    CHECK(grid.get_J_solver().rows() > 0);
    CHECK(grid.get_J_solver().rows() == grid.get_J_solver().cols());

    // and the next real solve is unaffected
    const CplxVect v = solve_ac(grid);
    REQUIRE(v.size() == 14);
    LSGrid ref = make_grid();
    ref.allow_cache_reuse(false);
    ref.change_algorithm(AlgorithmType::NR_SparseLU);
    CHECK((v - solve_ac(ref)).norm() < 1e-9);

}

TEST_CASE("a divergence recovers under every built-in AC algorithm", "[LSGrid][cache_reuse]")
{
    // Each algorithm keeps derived state of its own -- the Jacobian sparsity for
    // Newton-Raphson, Bp / Bpp for the fast-decoupled ones -- which reset()
    // discards. After a divergence the next powerflow must therefore rebuild those
    // from the (kept) cached matrices rather than reuse them.
    // check_solution() is thrown into the sequence on purpose: it runs the same
    // pre-processing without ever calling the algorithm, so it must not consume
    // the "rebuild your internals" the diverged solve asked for.
    // The fast-decoupled solvers support neither the hvdc angle droop that line 1
    // of this grid has enabled nor the voltage-mode SVC it carries (they hold no
    // NRSystem, so no Hvdc and no VoltageControl extension); ac_pf refuses both by
    // name. Disconnect them, on the test grid and on its reference alike.
    const auto disable_droop = [](LSGrid & g){ g.deactivate_dcline(1); g.deactivate_svc(0); };
    for(const auto algo : {AlgorithmType::NR_SparseLU,
                           AlgorithmType::NRSing_SparseLU,
                           AlgorithmType::FDPF_XB_SparseLU,
                           AlgorithmType::FDPF_BX_SparseLU}){
        LSGrid grid = make_grid();
        disable_droop(grid);
        grid.change_algorithm(algo);
        REQUIRE(grid.ac_pf(flat_start(grid), 100, 1e-8).size() == 14);

        CHECK(grid.ac_pf(flat_start(grid), 1, 1e-12).size() == 0);  // diverges

        const CplxVect probe = grid.check_solution(flat_start(grid), false);
        CHECK(probe.size() == 14);

        const CplxVect v = grid.ac_pf(flat_start(grid), 100, 1e-8);
        REQUIRE(v.size() == 14);
        LSGrid ref = make_grid();
        disable_droop(ref);
        ref.allow_cache_reuse(false);
        ref.change_algorithm(algo);
        CHECK((v - ref.ac_pf(flat_start(ref), 100, 1e-8)).norm() < 1e-7);
    }
}

TEST_CASE("a copy of a grid does not inherit its cache", "[LSGrid][cache_reuse]")
{
    LSGrid grid = make_grid();
    REQUIRE(solve_ac(grid).size() == 14);
    grid.change_p_load(1, 61.);

    LSGrid copy(grid);   // the copy constructor reset()s the solver state
    CHECK(copy.get_ac_algo_controler().need_reset_solver());
    CHECK(copy.get_allow_cache_reuse());  // ... but the settings travel with it

    const CplxVect v = solve_ac(copy);
    REQUIRE(v.size() == 14);
    LSGrid ref = make_grid();
    ref.allow_cache_reuse(false);
    ref.change_p_load(1, 61.);
    CHECK((v - solve_ac(ref)).norm() < 1e-9);
}

// ---------------------------------------------------------------------------
// 6. a powerflow that throws leaves the grid needing a full rebuild
// ---------------------------------------------------------------------------
//
// A solve writes into its family's cache and into the algorithm as it goes:
// the bus labelling, Ybus / Sbus, the pv-pq split, the slack weights, a
// factorization. If it throws half way through, all of that is a mixture of the
// old grid and the new one -- and no flag written before the throw could tell a
// caller which half is which.
//
// So `ac_pf` / `dc_pf` do not try to unwind it. They run the whole solve against
// a COPY of the change tracking and leave the grid itself saying "everything
// changed, both families" for the duration; the copy becomes the grid's change
// tracking only at the publication statement, after process_results, which a
// throw never reaches. The guarantee is therefore structural rather than
// maintained by hand: whatever a future step throws, and wherever, the grid it
// leaves behind rebuilds from scratch.
//
// (It is also why there is no try/catch here. An unwind edge through this code
// is not free: the one that used to guard the bus-counting bracket cost 4.9M
// instructions per solve without ever running.)

namespace {

// An AC solver that throws from compute_pf: the powerflow dies after
// pre_process_solver has rebuilt the cache, before any result exists.
class ThrowingAcAlgo : public ls2g::BaseAlgo {
public:
    ThrowingAcAlgo() : ls2g::BaseAlgo(/*is_ac=*/true) {}
    // ac_pf has two pre-flight guards: it rejects an angle-droop grid handed to a
    // solver that cannot do droop, and a voltage-control one handed to a solver with
    // no bordered block. The exotic test grid has three hvdc lines AND a voltage-mode
    // SVC, so both would fire. They fire BEFORE the solve begins -- nothing has been
    // touched yet, so nothing needs invalidating -- which is exactly the throw this
    // test must NOT be measuring. These doubles stand in for a full-featured solver.
    bool supports_hvdc_droop() const noexcept override { return true; }
    bool supports_remote_voltage_control() const noexcept override { return true; }
    bool compute_pf(const ls2g::EigenRefConstCplxSpMat & /*Ybus*/,
                    const Eigen::Ref<const CplxVect> & /*V*/,
                    const Eigen::Ref<const CplxVect> & /*Sbus*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*slack_ids*/,
                    const Eigen::Ref<const RealVect> & /*slack_weights*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pv*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pq*/,
                    int /*max_iter*/, real_type /*tol*/) override
    {
        throw std::runtime_error("__cache_reuse_throwing_ac__: deliberate failure");
    }
};

// An AC solver that claims convergence but returns V/Va/Vm one entry too long:
// the throw then comes from process_results, after the algorithm has run.
class WrongSizeAcAlgo : public ls2g::BaseAlgo {
public:
    WrongSizeAcAlgo() : ls2g::BaseAlgo(/*is_ac=*/true) {}
    bool supports_hvdc_droop() const noexcept override { return true; }  // see ThrowingAcAlgo
    bool supports_remote_voltage_control() const noexcept override { return true; }  // idem
    bool compute_pf(const ls2g::EigenRefConstCplxSpMat & /*Ybus*/,
                    const Eigen::Ref<const CplxVect> & V,
                    const Eigen::Ref<const CplxVect> & /*Sbus*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*slack_ids*/,
                    const Eigen::Ref<const RealVect> & /*slack_weights*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pv*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pq*/,
                    int /*max_iter*/, real_type /*tol*/) override
    {
        const int bad = static_cast<int>(V.size()) + 1;
        V_ = CplxVect::Constant(bad, cplx_type(1., 0.));
        Va_ = RealVect::Zero(bad);
        Vm_ = RealVect::Constant(bad, 1.);
        n_ = bad;
        nr_iter_ = 1;
        err_ = ls2g::ErrorType::NoError;  // wrongly claims success
        return true;
    }
};

// the same for the DC family (a different virtual entry point, a different slot)
class ThrowingDcAlgo : public ls2g::BaseAlgo {
public:
    ThrowingDcAlgo() : ls2g::BaseAlgo(/*is_ac=*/false) {}
    bool compute_pf_dc(const ls2g::EigenRefConstRealSpMat & /*Bbus*/,
                       const Eigen::Ref<const CplxVect> & /*V*/,
                       const Eigen::Ref<const RealVect> & /*Pbus*/,
                       const Eigen::Ref<const ls2g::IntVect> & /*slack_ids*/,
                       const Eigen::Ref<const RealVect> & /*slack_weights*/,
                       const Eigen::Ref<const ls2g::IntVect> & /*pv*/,
                       const Eigen::Ref<const ls2g::IntVect> & /*pq*/) override
    {
        throw std::runtime_error("__cache_reuse_throwing_dc__: deliberate failure");
    }
};

// A solver that works exactly once and then fails on every later call.
//
// This is the sharpest form of the guarantee, because the same solver object runs
// both powerflows: the first one CONVERGES -- so the grid ends it with a live cache
// and "nothing changed" on both families -- and only the second one throws. Nothing
// about the state afterwards can then be blamed on setup: whatever the grid says, the
// throw said it.
class FailsOnSecondCallAlgo : public ls2g::BaseAlgo {
public:
    FailsOnSecondCallAlgo() : ls2g::BaseAlgo(/*is_ac=*/true) {}
    bool supports_hvdc_droop() const noexcept override { return true; }  // see ThrowingAcAlgo
    bool supports_remote_voltage_control() const noexcept override { return true; }  // idem
    bool compute_pf(const ls2g::EigenRefConstCplxSpMat & /*Ybus*/,
                    const Eigen::Ref<const CplxVect> & V,
                    const Eigen::Ref<const CplxVect> & /*Sbus*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*slack_ids*/,
                    const Eigen::Ref<const RealVect> & /*slack_weights*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pv*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pq*/,
                    int /*max_iter*/, real_type /*tol*/) override
    {
        ++nb_calls_;
        if(nb_calls_ > 1){
            throw std::runtime_error("__cache_reuse_fails_second__: deliberate failure on call "
                                     + std::to_string(nb_calls_));
        }
        // A well-formed "solution": the voltages it was handed, right size and finite,
        // so the external-solver output check accepts them and the powerflow completes
        // normally. They are not a powerflow solution and nothing here reads them as
        // one -- what this call has to produce is a SUCCESS, so that the cache is live
        // and marked in sync when the next call throws.
        V_ = V;
        n_ = static_cast<int>(V.size());
        Vm_ = V_.array().abs();
        Va_ = V_.array().arg();
        nr_iter_ = 1;
        err_ = ls2g::ErrorType::NoError;
        return true;
    }
private:
    int nb_calls_ = 0;
};

}  // namespace

TEST_CASE("a powerflow that throws leaves both families needing a full rebuild",
          "[LSGrid][cache_reuse][exception_safety]")
{
    // Catch2 re-enters the test case once per SECTION, and the registry refuses a
    // duplicate name: register on the first entry only.
    static const bool registered = []{
        ls2g::AlgorithmRegistry::instance().register_solver(
            "__cache_reuse_throwing_ac__",
            [] { return std::unique_ptr<ls2g::BaseAlgo>(new ThrowingAcAlgo()); });
        ls2g::AlgorithmRegistry::instance().register_solver(
            "__cache_reuse_throwing_dc__",
            [] { return std::unique_ptr<ls2g::BaseAlgo>(new ThrowingDcAlgo()); });
        ls2g::AlgorithmRegistry::instance().register_solver(
            "__cache_reuse_wrong_size__",
            [] { return std::unique_ptr<ls2g::BaseAlgo>(new WrongSizeAcAlgo()); });
        ls2g::AlgorithmRegistry::instance().register_solver(
            "__cache_reuse_fails_second__",
            [] { return std::unique_ptr<ls2g::BaseAlgo>(new FailsOnSecondCallAlgo()); });
        return true;
    }();
    (void) registered;

    SECTION("an AC solve that throws"){
        LSGrid grid = make_grid();
        // solve both families first, so both caches are live and both controls
        // say "nothing changed": without the working-copy protocol, a throw would
        // leave exactly that claim standing over a half-rebuilt AC cache.
        REQUIRE(solve_ac(grid).size() == 14);
        REQUIRE(solve_dc(grid).size() == 14);
        REQUIRE_FALSE(grid.get_ac_algo_controler().need_reset_solver());
        REQUIRE_FALSE(grid.get_dc_algo_controler().need_reset_solver());

        grid.change_algorithm("__cache_reuse_throwing_ac__");
        CHECK_THROWS_AS(grid.ac_pf(flat_start(grid), 20, 1e-8), std::runtime_error);

        // nothing was published: the grid asks for everything again, both families
        CHECK(grid.get_ac_algo_controler().need_reset_solver());
        CHECK(grid.get_dc_algo_controler().need_reset_solver());

        // and it really does rebuild: a working solver on that grid answers what a
        // grid that never cached anything answers.
        grid.change_algorithm("NR_SparseLU");
        const CplxVect v = solve_ac(grid);
        REQUIRE(v.size() == 14);
        LSGrid ref = make_grid();
        ref.allow_cache_reuse(false);
        CHECK((v - solve_ac(ref)).norm() < 1e-9);
    }

    SECTION("a DC solve that throws"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        REQUIRE(solve_dc(grid).size() == 14);

        grid.change_algorithm("__cache_reuse_throwing_dc__");
        CHECK_THROWS_AS(grid.dc_pf(flat_start(grid), 1, 1e-8), std::runtime_error);

        CHECK(grid.get_ac_algo_controler().need_reset_solver());
        CHECK(grid.get_dc_algo_controler().need_reset_solver());

        grid.change_algorithm("DC_SparseLU");
        const CplxVect v = solve_dc(grid);
        REQUIRE(v.size() == 14);
        LSGrid ref = make_grid();
        ref.allow_cache_reuse(false);
        CHECK((v - solve_dc(ref)).norm() < 1e-9);
    }

    SECTION("a throw raised after the algorithm ran -- process_results"){
        // The wrong-sized-V rejection lives in process_results, i.e. AFTER the
        // solver claimed success and after `algo_needs_rebuild` was cleared. The
        // publication statement is still below it, so this throw invalidates just
        // as thoroughly as one from the solver itself.
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        REQUIRE_FALSE(grid.get_ac_algo_controler().need_reset_solver());

        grid.change_algorithm("__cache_reuse_wrong_size__");
        CHECK_THROWS_AS(grid.ac_pf(flat_start(grid), 20, 1e-8), std::runtime_error);
        CHECK(grid.get_ac_algo_controler().need_reset_solver());
        CHECK(grid.get_dc_algo_controler().need_reset_solver());
    }

    SECTION("the same solver, twice: the second call is the only difference"){
        // Nothing is swapped between the two powerflows -- same grid, same solver
        // object, same call. The first one leaves the grid in "I can reuse my cache",
        // the second one throws, and the grid is left in "I cannot reuse my cache".
        // That is the same behaviour a throw out of a mutator has to have, arrived at
        // without a try/catch anywhere.
        LSGrid grid = make_grid();
        REQUIRE(solve_dc(grid).size() == 14);   // give the DC family a live cache as well
        grid.change_algorithm("__cache_reuse_fails_second__");

        // call 1 -- succeeds
        REQUIRE(grid.ac_pf(flat_start(grid), 20, 1e-8).size() == 14);
        REQUIRE_FALSE(grid.get_ac_algo_controler().need_reset_solver());
        REQUIRE_FALSE(grid.get_dc_algo_controler().need_reset_solver());
        REQUIRE(grid.get_ac_algo_controler().nothing_changed());   // "I can reuse my cache"
        REQUIRE(grid.get_dc_algo_controler().nothing_changed());

        // call 2 -- throws
        CHECK_THROWS_AS(grid.ac_pf(flat_start(grid), 20, 1e-8), std::runtime_error);
        CHECK(grid.get_ac_algo_controler().need_reset_solver());   // "I cannot reuse my cache"
        CHECK(grid.get_dc_algo_controler().need_reset_solver());
        CHECK_FALSE(grid.get_ac_algo_controler().nothing_changed());
        CHECK_FALSE(grid.get_dc_algo_controler().nothing_changed());

        // and the rebuild it asks for really is a rebuild, for either family
        grid.change_algorithm("NR_SparseLU");
        LSGrid ref = make_grid();
        ref.allow_cache_reuse(false);
        CHECK((solve_ac(grid) - solve_ac(ref)).norm() < 1e-9);
        CHECK((solve_dc(grid) - solve_dc(ref)).norm() < 1e-9);
    }

    SECTION("a solve that does NOT throw publishes what it consumed"){
        // the other half of the protocol: on the success path the copy is put back,
        // so an AC solve still marks the AC family in sync and still leaves the DC
        // family exactly as it found it.
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());
        CHECK(grid.get_dc_algo_controler().need_reset_solver());   // never solved

        REQUIRE(solve_dc(grid).size() == 14);
        CHECK_FALSE(grid.get_ac_algo_controler().need_reset_solver());  // untouched
        CHECK_FALSE(grid.get_dc_algo_controler().need_reset_solver());
    }
}

// ---------------------------------------------------------------------------
// 8. which terms does need_recompute_pv_pq() actually need?
// ---------------------------------------------------------------------------
//
// `AlgoControl::need_recompute_pv_pq()` names the reasons the pv/pq split -- and so
// the voltage-control plan built around it -- is rebuilt. Two terms were disputed in
// review: `ybus_change_sparsity_pattern_` (raised when a branch is reconnected or one
// of its ends is moved) and `slack_participate_changed_` (a slack that is not the
// reference bus: what has it to do with the split?).
//
// An argument is not evidence, so: evidence. The only way to attribute a rebuild to
// ONE term is to reach a state where that term is raised and the other five are not
// -- otherwise the neighbour does the work and the term under test is redundant
// whatever the physics says. So each case below asserts the whole vector of six
// first, then does the comparison:
//
//   * solve, so the cache describes the grid;
//   * apply the action, and check exactly which terms it raised;
//   * solve WARM (on the cache the action left behind);
//   * throw the cache away and solve COLD;
//   * require the two answers to agree.
//
// A term still IN the predicate makes both paths rebuild, so the comparison is
// trivially true and the case is a guard: it fails the day the term is dropped by
// someone who did not check. A term that has been dropped makes the warm path really
// reuse the split, and the case is a live regression test. The verdict was reached by
// building the predicate both ways and running exactly these cases against each:
//
//   dropping `ybus_change_sparsity_pattern_`  -> both cases still pass  -> dropped
//   dropping `slack_participate_changed_`     -> both cases fail        -> kept
//
// so the first TEST_CASE below is now live and the second is a guard.
//
// (`pq_changed_` is a seventh question that answers itself: nothing in the library
// ever raises it except `tell_all_changed()`, which raises `need_reset_solver_` too.
// It is kept because it is the honest name for "a bus changed class", and a caller
// or a future container may raise it; it is simply never on its own today.)

namespace {

/// the six terms of AlgoControl::need_recompute_pv_pq(), read off one grid
struct PvPqTerms {
    bool reset = false;
    bool dimension = false;
    bool sparsity = false;
    bool slack_participate = false;
    bool pv = false;
    bool pq = false;
};

PvPqTerms ac_pv_pq_terms(const LSGrid & grid)
{
    const ls2g::AlgoControl & control = grid.get_ac_algo_controler();
    PvPqTerms terms;
    terms.reset = control.need_reset_solver();
    terms.dimension = control.has_dimension_changed();
    terms.sparsity = control.ybus_change_sparsity_pattern();
    terms.slack_participate = control.has_slack_participate_changed();
    terms.pv = control.has_pv_changed();
    terms.pq = control.has_pq_changed();
    return terms;
}

/// solve on the cache as it stands, then throw the cache away and solve again
CplxVect warm_then_cold(LSGrid & grid, CplxVect & cold_out)
{
    const CplxVect warm = solve_ac(grid);
    grid.tell_solver_need_reset();
    cold_out = solve_ac(grid);
    return warm;
}

void check_warm_equals_cold(LSGrid & grid)
{
    CplxVect cold;
    const CplxVect warm = warm_then_cold(grid, cold);
    REQUIRE(warm.size() == 14);
    REQUIRE(cold.size() == 14);
    CHECK((warm - cold).norm() < 1e-9);
}

}  // namespace

TEST_CASE("ybus_change_sparsity_pattern, on its own, does not move the split",
          "[LSGrid][cache_reuse][pv_pq]")
{
    // Raised by BranchContainer::_on_reactivate and
    // BranchEndContainer::_on_reactivate / _on_change_bus -- reconnecting a branch,
    // or moving one of its ends. Line 3 of the exotic grid joins two buses that both
    // carry other elements, so opening and closing it leaves the bus SET alone and
    // `change_dimension_` stays down: that is what makes the term isolable at all.
    //
    // VERDICT: both cases pass with the term dropped, so it IS dropped -- and these
    // two cases are what now holds the reuse honest. It was redundant because every
    // raiser goes through GenericContainer::_apply_and_track_buses, which raises
    // change_dimension_ exactly when the mutation empties or fills a bus, which is
    // exactly when the labelling moves. When no bus crossed, id_me_to_solver is
    // unchanged and a branch is neither a voltage controller nor a slack, so the old
    // split still describes the grid -- which is what these two cases check for real.
    SECTION("a line is reconnected"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);
        grid.deactivate_powerline(3);
        REQUIRE(solve_ac(grid).size() == 14);   // the cache now describes the open grid

        grid.reactivate_powerline(3);
        const PvPqTerms terms = ac_pv_pq_terms(grid);
        CHECK(terms.sparsity);                  // the term under test ...
        CHECK_FALSE(terms.reset);               // ... and only it
        CHECK_FALSE(terms.dimension);
        CHECK_FALSE(terms.slack_participate);
        CHECK_FALSE(terms.pv);
        CHECK_FALSE(terms.pq);

        check_warm_equals_cold(grid);
    }
    SECTION("one end of a trafo is moved to another bus"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);

        grid.change_bus1_trafo(0, GridModelBusId(3));
        const PvPqTerms terms = ac_pv_pq_terms(grid);
        CHECK(terms.sparsity);
        CHECK_FALSE(terms.reset);
        CHECK_FALSE(terms.dimension);
        CHECK_FALSE(terms.slack_participate);
        CHECK_FALSE(terms.pv);
        CHECK_FALSE(terms.pq);

        check_warm_equals_cold(grid);
    }
}

TEST_CASE("slack_participate_changed, on its own, DOES move the split",
          "[LSGrid][cache_reuse][pv_pq]")
{
    // The other disputed term, and this one earns its place. It is not about the
    // reference bus: `GeneratorContainer::fillpv` skips a bus that is in
    // `slack_bus_id_solver`, and the PQ loop right after it does too, so a bus that
    // has just become slack must leave both lists and one that has just stopped being
    // slack must join one of them. Move the slack set and the split moves with it.
    //
    // VERDICT: dropping this term makes both cases fail -- the warm solve keeps a
    // split in which the old slack bus is still absent and the new one still PV -- so
    // the term stays, and these two cases are the guard that says why.
    SECTION("the slack moves to another generator"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);

        ls2g::IntVect other_slack(1);
        other_slack << 1;
        grid.update_slack_weights_by_id(other_slack);
        const PvPqTerms terms = ac_pv_pq_terms(grid);
        CHECK(terms.slack_participate);         // the term under test ...
        CHECK_FALSE(terms.reset);               // ... and only it
        CHECK_FALSE(terms.dimension);
        CHECK_FALSE(terms.sparsity);
        CHECK_FALSE(terms.pv);
        CHECK_FALSE(terms.pq);

        check_warm_equals_cold(grid);
    }
    SECTION("a second generator joins the slack"){
        LSGrid grid = make_grid();
        REQUIRE(solve_ac(grid).size() == 14);

        ls2g_test::join_slack_gen(grid, 1, 1.0);
        const PvPqTerms terms = ac_pv_pq_terms(grid);
        CHECK(terms.slack_participate);
        CHECK_FALSE(terms.reset);
        CHECK_FALSE(terms.dimension);
        CHECK_FALSE(terms.sparsity);
        CHECK_FALSE(terms.pv);
        CHECK_FALSE(terms.pq);

        check_warm_equals_cold(grid);
    }
}
