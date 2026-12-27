// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// The voltage-control plan (VoltageControlPlan: which buses a control GROUP
// regulates, which slack buses keep a free Vm unknown, and the controller list the
// bordered block is built from) is derived ONCE per powerflow, into the AC cache,
// and read from there by the NR extensions. It used to be re-derived four times per
// solve -- by the pv/pq split, by Base::update_state, and twice by
// VoltageControl::update_state -- each walking every generator of the grid.
//
// Deriving it once is only correct if a plan is dropped whenever anything it is made
// of moves. That is what these tests pin, and they pin it the only way that cannot
// be fooled by the cache itself: every mutation is applied to a grid that has
// already solved (so a stale plan is available to be wrongly reused) AND to a fresh
// grid built in the final state (which has no plan to reuse), and the two solves
// must agree bit for bit. A reused stale plan does not throw and does not look
// wrong: it converges, on the previous scenario's controllers.
//
// The companion question -- WHICH mechanism sets a bus' magnitude -- is
// test_voltage_control_reclassify.cpp; this file assumes that rule and tests only
// the caching of its result.

#include <algorithm>
#include <cmath>
#include <functional>
#include <set>
#include <string>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "regulated_element_helpers.hpp"
#include "LSGrid.hpp"
#include "slack_helpers.hpp"

using Catch::Approx;
using ls2g::AlgorithmType;
using ls2g::CplxVect;
using ls2g::IntVect;
using ls2g::LSGrid;
using ls2g::RealVect;
using ls2g::cplx_type;
using ls2g::real_type;

namespace {

const real_type V_SET = 1.03;
const int NB_BUS = 5;

// 5-bus radial feeder 0-1-2-3-4, one load at each of buses 3 and 4, sn_mva = 100.
// Bus 0 carries the slack; the interesting controllers go on buses 1 and 2.
LSGrid make_skeleton()
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    const RealVect vn = RealVect::Constant(NB_BUS, 138.);
    grid.init_bus(static_cast<unsigned int>(NB_BUS), 1, vn, 0, 0);
    const RealVect r = RealVect::Constant(NB_BUS - 1, 0.01);
    const RealVect x = RealVect::Constant(NB_BUS - 1, 0.1);
    const CplxVect h = CplxVect::Zero(NB_BUS - 1);
    Eigen::VectorXi f(NB_BUS - 1), t(NB_BUS - 1);
    for (int i = 0; i < NB_BUS - 1; ++i) { f(i) = i; t(i) = i + 1; }
    grid.init_powerlines(r, x, h, f, t);
    RealVect lp(2), lq(2); lp << 40., 30.; lq << 8., 6.;
    Eigen::VectorXi lb(2); lb << 3, 4;
    grid.init_loads(lp, lq, lb);
    return grid;
}

void add_gens(LSGrid & grid, const std::vector<int> & buses,
              const std::vector<real_type> & v_pu)
{
    const int nb = static_cast<int>(buses.size());
    RealVect p(nb), v(nb), qmin(nb), qmax(nb);
    Eigen::VectorXi b(nb);
    for (int i = 0; i < nb; ++i) {
        p(i) = 0.; v(i) = v_pu[i];
        qmin(i) = -1000.; qmax(i) = 1000.;
        b(i) = buses[i];
    }
    grid.init_generators(p, v, qmin, qmax, b);
}

void add_voltage_svc(LSGrid & grid, int svc_bus, real_type target_vm_pu)
{
    RealVect tv(1), qs(1), sl(1), bmin(1), bmax(1);
    tv << target_vm_pu; qs << 0.; sl << 0.; bmin << -100.; bmax << 100.;
    Eigen::VectorXi reg(1), bus(1);
    reg << svc_bus; bus << svc_bus;
    ls2g_tests::init_svcs_regulating(grid, {1}, tv, qs, sl, bmin, bmax, reg, bus);   // RegulationMode::VOLTAGE
}

CplxVect flat(const LSGrid & g)
{
    return CplxVect::Constant(static_cast<Eigen::Index>(g.total_bus()), cplx_type(1., 0.));
}

// NB: no change_algorithm() here, deliberately. It raises tell_all_changed() on the
// family it switches, which would retire the cache before every single solve and
// make every test below pass whatever the invalidation rule is. NR_SparseLU is
// already the default AC algorithm (LSGrid's constructor), so there is nothing to
// select.
CplxVect solve(LSGrid & g)
{
    return g.ac_pf(flat(g), 30, 1e-11);
}

// gens 0 (slack, bus 0), 1 (bus 1) and 2 (bus 2); 1 and 2 both regulate bus 3
// remotely, i.e. one control group of two members at a bus nothing else pins.
LSGrid make_group_grid()
{
    LSGrid grid = make_skeleton();
    add_gens(grid, {0, 1, 2}, {1.01, V_SET, V_SET});
    ls2g_test::join_slack_gen(grid, 0, 1.);
    ls2g_tests::gen_regulates_bus(grid, 1, 3);
    ls2g_tests::gen_regulates_bus(grid, 2, 3);
    return grid;
}

// gens 0 (slack, bus 0) and 1 (bus 1, regulating it), plus gen 2 (bus 2) regulating bus 3
// remotely but frozen by an outer loop at a reactive limit (flagged can_be_pv, regulator
// off), held in the group it would rejoin (set_hold_frozen_regulators). Nothing here
// needs the bordered block, so every algorithm can do it -- and yet Newton-Raphson's plan
// is not empty: bus 3's group, gen 2 held in it. An algorithm without the block builds
// none of it.
LSGrid make_held_frozen_grid()
{
    LSGrid grid = make_skeleton();
    add_gens(grid, {0, 1, 2}, {1.01, V_SET, V_SET});
    ls2g_test::join_slack_gen(grid, 0, 1.);
    ls2g_tests::gen_regulates_bus(grid, 2, 3);
    grid.set_gen_voltage_regulator_on(2, false);
    grid.set_gen_can_be_pv({false, false, true});
    grid.set_hold_frozen_regulators(true);
    return grid;
}

// two plans that agree on all three layers
void check_same_plan(const ls2g::VoltageControlPlan & got, const ls2g::VoltageControlPlan & expected)
{
    CHECK(got.group_controlled_buses() == expected.group_controlled_buses());
    CHECK(got.pq_slack_buses() == expected.pq_slack_buses());
    REQUIRE(got.controllers().n_controllers() == expected.controllers().n_controllers());
    for (int c = 0; c < got.controllers().n_controllers(); ++c) {
        CHECK(got.controllers().bus(c) == expected.controllers().bus(c));
        CHECK(got.controllers().elem_id(c) == expected.controllers().elem_id(c));
        CHECK(got.controllers().kind(c) == expected.controllers().kind(c));
    }
}

// The whole point, in one helper: `mutate` applied to a grid that has already
// solved must give exactly what it gives on a grid that never had a plan to reuse.
template<class Mutate>
void same_as_freshly_built(Mutate mutate)
{
    LSGrid warm = make_group_grid();
    REQUIRE(solve(warm).size() == NB_BUS);   // a plan is now cached in the AC cache
    mutate(warm);
    const CplxVect v_warm = solve(warm);

    LSGrid cold = make_group_grid();
    mutate(cold);
    const CplxVect v_cold = solve(cold);

    REQUIRE(v_warm.size() == NB_BUS);
    REQUIRE(v_cold.size() == v_warm.size());
    for (Eigen::Index k = 0; k < v_warm.size(); ++k) {
        CHECK(v_warm(k).real() == Approx(v_cold(k).real()).margin(1e-10));
        CHECK(v_warm(k).imag() == Approx(v_cold(k).imag()).margin(1e-10));
    }
}

// same_as_freshly_built, for a change the voltages do not show: the plan the warm grid's
// solve rebuilt must be the one a cold grid builds, and must differ from the one it had
// (`before` / `after`: the group-controlled buses of each), so the test cannot pass on a
// plan left as it was.
template<class Make, class Mutate>
void plan_same_as_freshly_built(Make make, Mutate mutate,
                                const std::set<int> & before, const std::set<int> & after)
{
    REQUIRE(before != after);
    LSGrid warm = make();
    REQUIRE(solve(warm).size() == NB_BUS);
    REQUIRE(warm.get_ac_voltage_control_plan().group_controlled_buses() == before);
    mutate(warm);
    CHECK(warm.get_ac_algo_controler().need_recompute_voltage_control());
    REQUIRE(solve(warm).size() == NB_BUS);

    LSGrid cold = make();
    mutate(cold);
    REQUIRE(solve(cold).size() == NB_BUS);
    CHECK(cold.get_ac_voltage_control_plan().group_controlled_buses() == after);
    check_same_plan(warm.get_ac_voltage_control_plan(), cold.get_ac_voltage_control_plan());
}

}  // namespace


TEST_CASE("the plan a solve reads is the one the cache built", "[voltage_control][cache_reuse]")
{
    LSGrid g = make_group_grid();
    // before any solve the AC cache holds no labelling, so the solver-side layers are
    // empty. Layer 1 is grid ids and answers all the same -- that is what the pv/pq
    // needs while it is still building the labelling the other two are expressed in.
    CHECK(g.get_ac_voltage_control_plan().controllers().n_controllers() == 0);
    CHECK(g.get_group_controlled_buses().count(3) == 1);

    REQUIRE(solve(g).size() == NB_BUS);

    const auto & plan = g.get_ac_voltage_control_plan();
    CHECK(plan.group_controlled_buses().count(3) == 1);
    CHECK(plan.controllers().n_groups() == 1);
    CHECK(plan.controllers().n_controllers() == 2);   // gens 1 and 2
    CHECK(plan.controllers().v_set(0) == Approx(V_SET));
    // ... and it is the same answer the on-demand form gives, which is what makes
    // the cached one trustworthy in the first place
    ls2g::VoltageControlSolverData on_demand;
    g.fill_voltage_control_solver_data(on_demand, true);
    REQUIRE(on_demand.n_controllers() == plan.controllers().n_controllers());
    for (int c = 0; c < on_demand.n_controllers(); ++c) {
        CHECK(on_demand.bus(c) == plan.controllers().bus(c));
        CHECK(on_demand.elem_id(c) == plan.controllers().elem_id(c));
        CHECK(on_demand.kind(c) == plan.controllers().kind(c));
    }
}

// ---------------------------------------------------------------------------
// The on-demand queries, outside the window a solve runs in
// ---------------------------------------------------------------------------
//
// PR #343: get_pq_slack_solver_buses() and fill_voltage_control_solver_data() build a
// fresh plan in the AC cache's labelling, and layer 2 (build_pv_pq) is now part of
// what they build. That labelling may not exist (a grid that never solved, a copy)
// or may leave out a bus a unit has since moved onto. Each read the labelling at the
// unit's bus and indexed a per-solver-bus vector with the result: out of range on an
// empty labelling, at -1 on a bus it left out. The rule the slack buses' voltage role
// had before it joined layer 2 returned on the first and skipped the second, and these
// pin that the queries still answer in both cases.

namespace {

const int NB_BUSBAR = 2;

// make_skeleton's feeder with a second, empty busbar per substation (grid buses 5..9),
// so that a unit can be moved onto a bus the last solve did not label. gens 0 (slack,
// bus 0, NOT regulating: the slack bus is PQ), 1 (bus 1, regulating bus 2 remotely) and
// 2 (bus 4, regulating its own bus).
LSGrid make_two_busbar_grid()
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    const RealVect vn = RealVect::Constant(NB_BUS * NB_BUSBAR, 138.);
    grid.init_bus(static_cast<unsigned int>(NB_BUS), static_cast<unsigned int>(NB_BUSBAR), vn, 0, 0);
    const RealVect r = RealVect::Constant(NB_BUS - 1, 0.01);
    const RealVect x = RealVect::Constant(NB_BUS - 1, 0.1);
    const CplxVect h = CplxVect::Zero(NB_BUS - 1);
    Eigen::VectorXi f(NB_BUS - 1), t(NB_BUS - 1);
    for (int i = 0; i < NB_BUS - 1; ++i) { f(i) = i; t(i) = i + 1; }
    grid.init_powerlines(r, x, h, f, t);
    RealVect lp(2), lq(2); lp << 40., 30.; lq << 8., 6.;
    Eigen::VectorXi lb(2); lb << 3, 4;
    grid.init_loads(lp, lq, lb);
    add_gens(grid, {0, 1, 4}, {1.01, V_SET, V_SET});
    ls2g_test::join_slack_gen(grid, 0, 1.);
    grid.set_gen_voltage_regulator_on(0, false);
    ls2g_tests::gen_regulates_bus(grid, 1, 2);
    return grid;
}

CplxVect flat_all(const LSGrid & g)
{
    return CplxVect::Constant(static_cast<Eigen::Index>(g.total_bus()), cplx_type(1., 0.));
}

}  // namespace

TEST_CASE("the on-demand queries answer when there is no labelling", "[voltage_control][on_demand]")
{
    LSGrid g = make_two_busbar_grid();
    ls2g::VoltageControlSolverData data;

    SECTION("before any solve") {
        CHECK(g.get_pq_slack_solver_buses().empty());
        g.fill_voltage_control_solver_data(data, true);
        CHECK(data.n_controllers() == 0);
    }
    SECTION("on a copy of a solved grid (a copy starts cold)") {
        REQUIRE(g.ac_pf(flat_all(g), 30, 1e-11).size() == NB_BUS * NB_BUSBAR);
        const LSGrid copy(g);
        CHECK(copy.get_pq_slack_solver_buses().empty());
        copy.fill_voltage_control_solver_data(data, true);
        CHECK(data.n_controllers() == 0);
    }
}

TEST_CASE("the on-demand queries skip a unit the last labelling left out", "[voltage_control][on_demand]")
{
    LSGrid g = make_two_busbar_grid();
    REQUIRE(g.ac_pf(flat_all(g), 30, 1e-11).size() == NB_BUS * NB_BUSBAR);
    const int bus_0_solver = g.id_me_to_ac_solver()[0].cast_int();
    REQUIRE(bus_0_solver >= 0);
    REQUIRE(g.get_pq_slack_solver_buses() == std::set<int>{bus_0_solver});

    // gen 2 (a local regulator) onto the empty busbar of its substation: grid bus 9,
    // which the labelling of the solve above does not cover
    g.change_bus_gen(2, ls2g::GridModelBusId(NB_BUS + 4));
    REQUIRE(g.id_me_to_ac_solver()[NB_BUS + 4].cast_int() == ls2g::GenericContainer::_deactivated_bus_id);

    // the slack bus' role does not depend on gen 2, and gen 1 still regulates bus 2
    CHECK(g.get_pq_slack_solver_buses() == std::set<int>{bus_0_solver});
    ls2g::VoltageControlSolverData data;
    g.fill_voltage_control_solver_data(data, true);
    REQUIRE(data.n_controllers() == 1);
    CHECK(data.elem_id(0) == 1);
}

TEST_CASE("an injection-only step reuses the plan", "[voltage_control][cache_reuse]")
{
    // The case the caching exists for: a grid2op step moves P and Q and nothing else.
    // Nothing the plan is made of has changed, so it must not be rebuilt -- and the
    // answer must still be the one a grid with no plan to reuse gives.
    LSGrid g = make_group_grid();
    REQUIRE(solve(g).size() == NB_BUS);
    g.change_p_load(0, 44.);
    g.change_q_load(0, 9.);
    CHECK_FALSE(g.get_ac_algo_controler().need_recompute_voltage_control());

    same_as_freshly_built([](LSGrid & grid){
        grid.change_p_load(0, 44.);
        grid.change_q_load(0, 9.);
    });
}

TEST_CASE("re-declaring the same slack weights reuses the plan", "[voltage_control][cache_reuse]")
{
    // ``LightSimBackend._handle_dist_slack`` calls ``update_slack_weights`` on EVERY
    // step when the distributed slack is on, and that walks every generator writing
    // can_join_slack / slack_weight. Who can join does touch an input of the plan -- which
    // buses are slack buses -- so it must say so, but only when the role actually moves. Saying so unconditionally would
    // retire the plan on every step of every distributed-slack episode.
    LSGrid g = make_group_grid();
    REQUIRE(solve(g).size() == NB_BUS);

    IntVect same_slack(1);
    same_slack << 0;                      // the slack it already has
    g.update_slack_weights_by_id(same_slack);
    CHECK_FALSE(g.get_ac_algo_controler().need_recompute_voltage_control());

    // ... and moving the slack to another generator does retire it
    IntVect other_slack(1);
    other_slack << 1;
    g.update_slack_weights_by_id(other_slack);
    CHECK(g.get_ac_algo_controler().need_recompute_voltage_control());
}

TEST_CASE("every input of the plan retires it", "[voltage_control][cache_reuse]")
{
    // One section per input the three layers read. Each first states that the change
    // is VISIBLE to the control (so the plan is rebuilt at all), then that the solve
    // it produces is the one a grid built that way from scratch gives.
    SECTION("a generator's regulated bus") {
        // gen 2 leaves the group at bus 3 and aims at bus 1 instead: one group of two
        // becomes two groups of one, and bus 1 -- gen 1's OWN bus -- becomes
        // group-controlled. Nothing about that is visible in a vector size.
        LSGrid g = make_group_grid();
        REQUIRE(solve(g).size() == NB_BUS);
        ls2g_tests::gen_regulates_bus(g, 2, 1);
        CHECK(g.get_ac_algo_controler().need_recompute_voltage_control());
        same_as_freshly_built([](LSGrid & grid){ ls2g_tests::gen_regulates_bus(grid, 2, 1); });
    }
    SECTION("a group member's voltage setpoint") {
        // both members must move: a group whose controllers disagree is refused
        LSGrid g = make_group_grid();
        REQUIRE(solve(g).size() == NB_BUS);
        g.change_v_gen(1, 1.05);
        g.change_v_gen(2, 1.05);
        CHECK(g.get_ac_algo_controler().need_recompute_voltage_control());
        same_as_freshly_built([](LSGrid & grid){
            grid.change_v_gen(1, 1.05);
            grid.change_v_gen(2, 1.05);
        });
    }
    SECTION("a group member disconnected") {
        LSGrid g = make_group_grid();
        REQUIRE(solve(g).size() == NB_BUS);
        g.deactivate_gen(2);
        CHECK(g.get_ac_algo_controler().need_recompute_voltage_control());
        same_as_freshly_built([](LSGrid & grid){ grid.deactivate_gen(2); });
    }
    SECTION("a group member moved to another bus") {
        LSGrid g = make_group_grid();
        REQUIRE(solve(g).size() == NB_BUS);
        g.change_bus_gen_python(2, 1);
        CHECK(g.get_ac_algo_controler().need_recompute_voltage_control());
        same_as_freshly_built([](LSGrid & grid){ grid.change_bus_gen_python(2, 1); });
    }
    SECTION("a generator turned pseudo-off") {
        // p crossing 0 flips is_remote_voltage_controller, so it changes who is in the group
        LSGrid g = make_group_grid();
        REQUIRE(solve(g).size() == NB_BUS);
        g.turnedoff_no_pv();
        g.change_p_gen(2, 10.);
        CHECK(g.get_ac_algo_controler().need_recompute_voltage_control());
        same_as_freshly_built([](LSGrid & grid){
            grid.turnedoff_no_pv();
            grid.change_p_gen(2, 10.);
        });
    }
    // can_be_pv decides whether a frozen regulator is held in its group
    // (set_hold_frozen_regulators): it changes who is in the group, and not the voltages
    // of this grid, so the plans are compared rather than the solves. Both ways.
    SECTION("a frozen regulator flagged can_be_pv, frozen regulators held") {
        const auto unflagged = []{
            LSGrid grid = make_held_frozen_grid();
            grid.set_gen_can_be_pv({false, false, false});
            return grid;
        };
        plan_same_as_freshly_built(unflagged,
            [](LSGrid & grid){ grid.set_gen_can_be_pv({false, false, true}); },
            std::set<int>{}, std::set<int>{3});   // gen 2 held in bus 3's group
    }
    SECTION("a frozen regulator no longer flagged can_be_pv, frozen regulators held") {
        plan_same_as_freshly_built(make_held_frozen_grid,
            [](LSGrid & grid){ grid.set_gen_can_be_pv({false, false, false}); },
            std::set<int>{3}, std::set<int>{});   // gen 2 released, the group gone
    }
}

TEST_CASE("a unit that does not regulate, on the bus of a controller, retires the plan",
          "[voltage_control][cache_reuse]")
{
    // It weighs on the share of the reactive power its bus takes. Disconnected, connected back or
    // moved away, it left the share of the previous solve in place: the regulated bus was held, by
    // the wrong reactive powers.
    const auto make = [](){
        LSGrid grid = make_skeleton();
        add_gens(grid, {0, 1, 2, 1}, {1.01, V_SET, V_SET, 1.});
        ls2g_test::join_slack_gen(grid, 0, 1.);
        ls2g_tests::gen_regulates_bus(grid, 1, 3);
        ls2g_tests::gen_regulates_bus(grid, 2, 3);
        grid.set_gen_voltage_regulator_on(3, false);
        return grid;
    };
    const std::vector<std::function<void(LSGrid &)> > steps = {
        [](LSGrid & g){ g.deactivate_gen(3); },
        [](LSGrid & g){ g.reactivate_gen(3); },
        [](LSGrid & g){ g.change_bus_gen_python(3, 4); }};
    LSGrid warm = make();
    REQUIRE(solve(warm).size() == NB_BUS);
    CplxVect previous = solve(warm);
    for (size_t step = 0; step < steps.size(); ++step) {
        CAPTURE(step);
        steps[step](warm);
        const CplxVect v_warm = solve(warm);
        LSGrid cold = make();
        for (size_t done = 0; done <= step; ++done) steps[done](cold);
        const CplxVect v_cold = solve(cold);
        REQUIRE(v_warm.size() == NB_BUS);
        REQUIRE(v_cold.size() == NB_BUS);
        CHECK((v_warm - v_cold).cwiseAbs().maxCoeff() < 1e-9);
        CHECK((v_cold - previous).cwiseAbs().maxCoeff() > 1e-6);   // (it does weigh on it)
        previous = v_cold;
    }
}

TEST_CASE("an SVC appearing and disappearing retires the plan", "[voltage_control][cache_reuse]")
{
    // a voltage-mode SVC is ALWAYS a group controller, so connecting or disconnecting
    // one creates or dissolves a group at the bus it regulates
    LSGrid warm = make_skeleton();
    add_gens(warm, {0, 1}, {1.01, V_SET});
    ls2g_test::join_slack_gen(warm, 0, 1.);
    add_voltage_svc(warm, 2, 1.02);
    REQUIRE(solve(warm).size() == NB_BUS);
    REQUIRE(warm.get_ac_voltage_control_plan().controllers().n_controllers() == 1);

    warm.deactivate_svc(0);
    CHECK(warm.get_ac_algo_controler().need_recompute_voltage_control());
    const CplxVect v_warm = solve(warm);
    REQUIRE(v_warm.size() == NB_BUS);
    CHECK(warm.get_ac_voltage_control_plan().controllers().n_controllers() == 0);

    // the same grid, built with the SVC already off
    LSGrid cold = make_skeleton();
    add_gens(cold, {0, 1}, {1.01, V_SET});
    ls2g_test::join_slack_gen(cold, 0, 1.);
    add_voltage_svc(cold, 2, 1.02);
    cold.deactivate_svc(0);
    const CplxVect v_cold = solve(cold);
    REQUIRE(v_cold.size() == v_warm.size());
    for (Eigen::Index k = 0; k < v_warm.size(); ++k) {
        CHECK(v_warm(k).real() == Approx(v_cold(k).real()).margin(1e-10));
        CHECK(v_warm(k).imag() == Approx(v_cold(k).imag()).margin(1e-10));
    }
}

namespace {

// the slack on bus 0, a generator on bus 1 and an SVC in VOLTAGE mode on bus 2, regulating it
LSGrid make_svc_grid()
{
    LSGrid grid = make_skeleton();
    add_gens(grid, {0, 1}, {1.01, V_SET});
    ls2g_test::join_slack_gen(grid, 0, 1.);
    add_voltage_svc(grid, 2, 1.02);
    return grid;
}

// `prepare` then a solve, then `mutate`: the plan is kept or retired as `retires` says, and
// the next solve is the one of a grid on which both were applied before any solve
template<class Make, class Prepare, class Mutate>
void regulated_bus_change(Make make, Prepare prepare, Mutate mutate, bool retires)
{
    LSGrid warm = make();
    prepare(warm);
    REQUIRE(solve(warm).size() == NB_BUS);
    mutate(warm);
    CHECK(warm.get_ac_algo_controler().need_recompute_voltage_control() == retires);
    const CplxVect v_warm = solve(warm);

    LSGrid cold = make();
    prepare(cold);
    mutate(cold);
    const CplxVect v_cold = solve(cold);

    REQUIRE(v_warm.size() == NB_BUS);
    REQUIRE(v_cold.size() == v_warm.size());
    for (Eigen::Index k = 0; k < v_warm.size(); ++k) {
        CHECK(v_warm(k).real() == Approx(v_cold(k).real()).margin(1e-10));
        CHECK(v_warm(k).imag() == Approx(v_cold(k).imag()).margin(1e-10));
    }
}

}  // namespace

TEST_CASE("a regulated bus retires the plan only when the control reads it", "[voltage_control][cache_reuse]")
{
    // PR #327: set_svc_regulated_bus retired the plan on every call -- the bus the SVC
    // already regulates given again, an SVC that regulates no voltage, a disconnected one.
    // A regulated bus is an input of the plan for a connected element that regulates, and
    // for no other: reconnecting it, or putting it in VOLTAGE mode, retires the plan by itself.
    const auto nothing = [](LSGrid &){};
    SECTION("an SVC given the bus it already regulates") {
        regulated_bus_change(make_svc_grid, nothing, [](LSGrid & g){ ls2g_tests::svc_regulates_bus(g, 0, 2); }, false);
    }
    SECTION("an SVC that regulates no voltage") {
        regulated_bus_change(make_svc_grid, [](LSGrid & g){ g.set_svc_regulation_mode(0, 0); },
                             [](LSGrid & g){ ls2g_tests::svc_regulates_bus(g, 0, 3); }, false);
    }
    SECTION("a disconnected SVC") {
        regulated_bus_change(make_svc_grid, [](LSGrid & g){ g.deactivate_svc(0); },
                             [](LSGrid & g){ ls2g_tests::svc_regulates_bus(g, 0, 3); }, false);
    }
    SECTION("a disconnected generator") {
        regulated_bus_change(make_group_grid, [](LSGrid & g){ g.deactivate_gen(2); },
                             [](LSGrid & g){ ls2g_tests::gen_regulates_bus(g, 2, 1); }, false);
    }
    // ... and it still does whenever the control reads the bus
    SECTION("an SVC given another bus") {
        regulated_bus_change(make_svc_grid, nothing, [](LSGrid & g){ ls2g_tests::svc_regulates_bus(g, 0, 3); }, true);
    }
    SECTION("a disconnected SVC given another bus, then reconnected") {
        regulated_bus_change(make_svc_grid, [](LSGrid & g){ g.deactivate_svc(0); },
                             [](LSGrid & g){ ls2g_tests::svc_regulates_bus(g, 0, 3); g.reactivate_svc(0); }, true);
    }
    SECTION("an SVC given another bus, then put in VOLTAGE mode") {
        regulated_bus_change(make_svc_grid, [](LSGrid & g){ g.set_svc_regulation_mode(0, 0); },
                             [](LSGrid & g){ ls2g_tests::svc_regulates_bus(g, 0, 3); g.set_svc_regulation_mode(0, 1); }, true);
    }
    SECTION("a disconnected generator given another bus, then reconnected") {
        regulated_bus_change(make_group_grid, [](LSGrid & g){ g.deactivate_gen(2); },
                             [](LSGrid & g){ ls2g_tests::gen_regulates_bus(g, 2, 1); g.reactivate_gen(2); }, true);
    }
}

TEST_CASE("a DC cache carries no plan", "[voltage_control][cache_reuse]")
{
    // there is no voltage control in a DC solve: the DC half of the cache must not
    // pay for a plan, and the AC half must not be disturbed by a DC solve either
    LSGrid g = make_group_grid();
    REQUIRE(g.dc_pf(flat(g), 1, 1e-10).size() == NB_BUS);
    CHECK(g.get_ac_voltage_control_plan().controllers().n_controllers() == 0);
    REQUIRE(solve(g).size() == NB_BUS);
    CHECK(g.get_ac_voltage_control_plan().controllers().n_controllers() == 2);
}


// ---------------------------------------------------------------------------
// An algorithm with no bordered block
// ---------------------------------------------------------------------------
//
// Layer 3 is consumed by the VoltageControl component of NRSystem, as are the PQ
// slack buses of layer 2 by Base. Fast-decoupled and Gauss-Seidel hold no NRSystem
// at all, so for them that work is read by nobody -- and layer 2's group step is worse than
// useless: it takes the regulated bus out of PV and leaves NOTHING pinning its
// magnitude. That solve converges, looks plausible, and is wrong (measured 0.36 pu
// away from the Newton answer on a case118 with eight control groups).
//
// So ac_pf refuses such a grid by name, and the plan is not built at all.

namespace {

// gen 1 at bus 1 regulates bus 3 REMOTELY and gen 2 SITS on bus 3 regulating it
// locally. This is the configuration where the two splits differ: without the group
// step gen 2 pins bus 3 as PV, with it gen 2 is enrolled in the group instead and
// bus 3 keeps its own Vm unknown for the bordered voltage row to act on.
LSGrid make_local_and_remote_grid()
{
    LSGrid grid = make_skeleton();
    add_gens(grid, {0, 1, 3}, {1.01, V_SET, V_SET});
    ls2g_test::join_slack_gen(grid, 0, 1.);
    ls2g_tests::gen_regulates_bus(grid, 1, 3);
    return grid;
}

// gens 0 (slack) and 1, both regulating their OWN bus: the ordinary PV case, which
// every algorithm can do
LSGrid make_local_only_grid()
{
    LSGrid grid = make_skeleton();
    add_gens(grid, {0, 1}, {1.01, V_SET});
    ls2g_test::join_slack_gen(grid, 0, 1.);
    return grid;
}

bool contains(const std::string & haystack, const std::string & needle)
{
    return haystack.find(needle) != std::string::npos;
}

// what ac_pf says (empty when it does not throw)
std::string ac_pf_error(LSGrid & g)
{
    try {
        g.ac_pf(flat(g), 30, 1e-11);
    } catch (const std::runtime_error & exc) {
        return exc.what();
    }
    return std::string();
}

}  // namespace


TEST_CASE("an algorithm without the bordered block refuses a controlled grid",
          "[voltage_control][fdpf]")
{
    SECTION("a remote-regulating generator is named") {
        LSGrid g = make_group_grid();       // gens 1 and 2 both regulate bus 3
        g.change_algorithm(AlgorithmType::FDPF_XB_SparseLU);
        const std::string msg = ac_pf_error(g);
        REQUIRE_FALSE(msg.empty());
        CHECK(contains(msg, "generator(s) 1 2"));
        CHECK(contains(msg, "FDPF_XB_SparseLU"));
        CHECK(contains(msg, "change_algorithm"));
    }
    SECTION("a voltage-mode SVC is named -- even a purely local one") {
        // an SVC is ALWAYS a group controller, local or not: its reactive injection
        // is solved for by the bordered block and by nothing else
        LSGrid g = make_local_only_grid();
        add_voltage_svc(g, 2, 1.02);
        g.change_algorithm(AlgorithmType::FDPF_XB_SparseLU);
        const std::string msg = ac_pf_error(g);
        REQUIRE_FALSE(msg.empty());
        CHECK(contains(msg, "SVC(s) 0"));
    }
    SECTION("Gauss-Seidel is refused for the same reason") {
        LSGrid g = make_group_grid();
        g.change_algorithm(AlgorithmType::GaussSeidel);
        CHECK_FALSE(ac_pf_error(g).empty());
    }
    SECTION("... and a grid it CAN do is not refused") {
        LSGrid g = make_local_only_grid();
        g.change_algorithm(AlgorithmType::FDPF_XB_SparseLU);
        const CplxVect v_fdpf = g.ac_pf(flat(g), 200, 1e-10);
        REQUIRE(v_fdpf.size() == NB_BUS);

        // and it agrees with Newton-Raphson, which is the point of not refusing it
        LSGrid ref = make_local_only_grid();
        const CplxVect v_nr = solve(ref);
        REQUIRE(v_nr.size() == NB_BUS);
        for (Eigen::Index k = 0; k < v_nr.size(); ++k) {
            CHECK(v_fdpf(k).real() == Approx(v_nr(k).real()).margin(1e-8));
            CHECK(v_fdpf(k).imag() == Approx(v_nr(k).imag()).margin(1e-8));
        }
    }
}

TEST_CASE("an algorithm without the bordered block builds no plan", "[voltage_control][fdpf]")
{
    // the cost half of the same decision: layers 1 and 3 are not built, so the
    // container walks they cost are not paid either (layer 2, the split, is built for
    // every algorithm, the PQ slack buses with it). On a grid whose Newton-Raphson plan
    // is NOT empty, so that "not built" and "built, and empty" cannot be confused.
    LSGrid nr = make_held_frozen_grid();
    REQUIRE(solve(nr).size() == NB_BUS);
    const auto & nr_plan = nr.get_ac_voltage_control_plan();
    REQUIRE(nr_plan.group_controlled_buses() == std::set<int>{3});
    REQUIRE(nr_plan.controllers().n_controllers() == 1);
    REQUIRE(nr_plan.controllers().elem_id(0) == 2);

    LSGrid g = make_held_frozen_grid();
    g.change_algorithm(AlgorithmType::FDPF_XB_SparseLU);
    REQUIRE(g.ac_pf(flat(g), 200, 1e-10).size() == NB_BUS);

    const auto & plan = g.get_ac_voltage_control_plan();
    CHECK(plan.group_controlled_buses().empty());
    CHECK(plan.controllers().n_controllers() == 0);

    // switching back to Newton-Raphson builds it again (change_algorithm retires
    // everything), so the skip is not a state a later solve can inherit: the plan is
    // the one a grid that never ran fast-decoupled builds, not the empty one above.
    g.change_algorithm(AlgorithmType::NR_SparseLU);
    REQUIRE(solve(g).size() == NB_BUS);
    check_same_plan(g.get_ac_voltage_control_plan(), nr_plan);
}

TEST_CASE("without the bordered block the pv/pq split is the classical one",
          "[voltage_control][fdpf]")
{
    // The part that would be a WRONG ANSWER rather than a slow one. `pre_process_solver`
    // is the entry point ac_pf uses, without the refusal on top, so it is where the two
    // splits can be compared side by side.
    //
    // Newton-Raphson takes bus 3 out of PV, because the group's bordered voltage row is
    // what will set its magnitude. A fast-decoupled build must NOT: it has no such row,
    // and a bus that is neither PV nor pinned by anything is how the 0.36 pu error
    // happens.
    const ls2g::AlgoControl all_changed;   // default ctor: everything changed

    LSGrid nr = make_local_and_remote_grid();
    nr.pre_process_solver(flat(nr), all_changed);
    const std::vector<int> pv_nr = nr.get_pv_solver().to_int_vector();

    LSGrid fd = make_local_and_remote_grid();
    fd.change_algorithm(AlgorithmType::FDPF_XB_SparseLU);
    fd.pre_process_solver(flat(fd), all_changed);
    const std::vector<int> pv_fd = fd.get_pv_solver().to_int_vector();

    // bus 3 is the regulated one; the labelling is the identity here (every bus
    // carries something), but read it back rather than assuming
    const int bus_3_solver = nr.id_me_to_ac_solver()[3].cast_int();
    REQUIRE(bus_3_solver >= 0);
    CHECK(std::find(pv_nr.begin(), pv_nr.end(), bus_3_solver) == pv_nr.end());
    CHECK(std::find(pv_fd.begin(), pv_fd.end(), bus_3_solver) != pv_fd.end());
}


TEST_CASE("the DC split is untouched by the AC algorithm's capability", "[voltage_control][fdpf]")
{
    // The DC family also runs the pv/pq split, and BaseDCAlgo reads `pv`
    // (retrieve_pv_with_slack / extract_slack_bus_id). Whether a bus a control group
    // regulates SHOULD be reclassified in a solve that has no voltage at all is a fair
    // question, but it is not this change's: gating layer 1 on the AC algorithm's
    // capability would have answered it by accident, and silently. So the DC split
    // keeps the group step unconditionally, and this pins that.
    const ls2g::AlgoControl all_changed;

    LSGrid nr = make_local_and_remote_grid();
    nr.pre_process_dc_solver(flat(nr), all_changed);
    const std::vector<int> pv_dc_nr = nr.get_dc_pv_solver().to_int_vector();

    LSGrid fd = make_local_and_remote_grid();
    fd.change_algorithm(AlgorithmType::FDPF_XB_SparseLU);
    fd.pre_process_dc_solver(flat(fd), all_changed);
    const std::vector<int> pv_dc_fd = fd.get_dc_pv_solver().to_int_vector();

    CHECK(pv_dc_nr == pv_dc_fd);
    // ... and it really is the group-aware split, not the classical one: bus 3 has a
    // local regulator on it, and the group takes it back
    const int bus_3_solver = nr.id_me_to_dc_solver()[3].cast_int();
    REQUIRE(bus_3_solver >= 0);
    CHECK(std::find(pv_dc_nr.begin(), pv_dc_nr.end(), bus_3_solver) == pv_dc_nr.end());
}
