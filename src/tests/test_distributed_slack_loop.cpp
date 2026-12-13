// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// OpenLoadFlow's DistributedSlack outer loop (DistributedSlackLoop) in the NROuter_*
// algorithms: the slack bus' mismatch shared on the units flagged "can participate in the
// slack", bounded by their limits, and the same trigger in detection mode. C++14 only.

#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "LSGrid.hpp"
#include "batch_algorithm/BaseBatchSweep.hpp"
#include "powerflow_algorithm/outer_loop/DistributedSlackLoop.hpp"
#include "powerflow_algorithm/outer_loop/ReactiveLimitsLoop.hpp"

using Catch::Approx;
using ls2g::CplxVect;
using ls2g::DistributedSlackLoop;
using ls2g::ErrorType;
using ls2g::LSGrid;
using ls2g::LimitViolation;
using ls2g::LimitViolationType;
using ls2g::OuterLoopStatus;
using ls2g::RealVect;
using ls2g::ReactiveLimitsLoop;
using ls2g::real_type;

namespace {

// buses 0-1-2-3 in a line, a 200 MW load at bus 3; generators at buses 0 (the slack, 50 MW),
// 1 (40 MW) and 2 (60 MW), every one flagged "can participate in the slack" with the given
// weights, between 0 and its `max_p` MW
LSGrid make_grid(const std::vector<real_type> & weights,
                 const std::vector<real_type> & max_p = {1000., 1000., 1000.},
                 const std::vector<real_type> & target_p = {50., 40., 60.},
                 const std::vector<real_type> & min_p = {0., 0., 0.})
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(4, 1, RealVect::Constant(4, 138.), 0, 0);
    Eigen::VectorXi from_id(3), to_id(3);
    from_id << 0, 1, 2;
    to_id << 1, 2, 3;
    grid.init_powerlines(RealVect::Constant(3, 0.01), RealVect::Constant(3, 0.05),
                         CplxVect::Zero(3), from_id, to_id);
    RealVect load_p(1), load_q(1);
    load_p << 200.;
    load_q << 20.;
    Eigen::VectorXi load_bus(1);
    load_bus << 3;
    grid.init_loads(load_p, load_q, load_bus);
    RealVect gen_p(3), gen_v(3), gen_min_q(3), gen_max_q(3);
    gen_p << target_p[0], target_p[1], target_p[2];
    gen_v << 1.02, 1.01, 1.01;
    gen_min_q << -500., -500., -500.;
    gen_max_q << 500., 500., 500.;
    Eigen::VectorXi gen_bus(3);
    gen_bus << 0, 1, 2;
    grid.init_generators(gen_p, gen_v, gen_min_q, gen_max_q, gen_bus);
    grid.add_gen_slackbus(0, 1.);
    RealVect w(3);
    for (int i = 0; i < 3; ++i) w(i) = weights[i];
    grid.set_gen_can_participate_slack({true, true, true}, w);
    RealVect p_min(3), p_max(3);
    for (int i = 0; i < 3; ++i) {
        p_min(i) = min_p[i];
        p_max(i) = max_p[i];
    }
    grid.set_gen_p_limits(p_min, p_max);
    return grid;
}

CplxVect solve(LSGrid & grid)
{
    return grid.ac_pf(CplxVect::Constant(grid.total_bus(), ls2g::cplx_type(1., 0.)), 30, 1e-10);
}

void use_loop(LSGrid & grid, real_type threshold_mw = 1e-6, bool fail_on_residue = true)
{
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    DistributedSlackLoop::Params params;
    params.slack_bus_p_max_mismatch_mw = threshold_mw;
    params.fail_on_residue = fail_on_residue;
    grid.add_outer_loop(std::make_shared<DistributedSlackLoop>(params));
}

// the same loop around the distributed-slack Newton (NROuterDist_*)
void use_loop_in_newton(LSGrid & grid, bool fail_on_residue = true)
{
    grid.change_algorithm("NROuterDist_SparseLU");
    grid.clear_outer_loops();
    DistributedSlackLoop::Params params;
    params.fail_on_residue = fail_on_residue;
    grid.add_outer_loop(std::make_shared<DistributedSlackLoop>(params));
}

// lightsim2grid's own distributed slack on `grid`, the units `in_slack` sharing it with their
// "can participate" weights, the others at their target: what the loop in the Newton must give
// once it has capped the others. The slack set is set from scratch: a unit flagged "can
// participate" whose target was changed (change_p_gen) joined it.
CplxVect solve_with_slack_units(LSGrid & grid, const std::vector<int> & in_slack)
{
    const ls2g::GeneratorContainer & gens = grid.get_generators();
    std::vector<real_type> w;
    for (int gen_id : in_slack) w.push_back(gens.get_can_participate_slack_weight(gen_id));
    for (int gen_id = 0; gen_id < gens.nb(); ++gen_id) grid.remove_gen_slackbus(gen_id);
    for (std::size_t k = 0; k < in_slack.size(); ++k) grid.add_gen_slackbus(in_slack[k], w[k]);
    grid.change_algorithm("NR_SparseLU");
    return solve(grid);
}

RealVect gen_p(const LSGrid & grid)
{
    const auto res_p = std::get<0>(grid.get_generators().get_res());
    RealVect res(res_p.size());
    for (int i = 0; i < res.size(); ++i) res(i) = static_cast<real_type>(res_p(i));
    return res;
}

}  // namespace

TEST_CASE("the loop shares the slack as the in-Newton distributed slack does", "[outer_loop][distributed_slack]")
{
    const std::vector<real_type> weights{1., 2., 3.};
    // the reference: lightsim2grid's in-Newton distributed slack, with the same weights
    LSGrid ref = make_grid(weights);
    ref.add_gen_slackbus(1, 2.);
    ref.add_gen_slackbus(2, 3.);
    ref.change_algorithm("NR_SparseLU");
    const CplxVect V_ref = solve(ref);
    REQUIRE(V_ref.size() == 4);

    LSGrid grid = make_grid(weights);
    use_loop(grid);
    const CplxVect V = solve(grid);
    REQUIRE(V.size() == 4);
    const ls2g::OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    CHECK(stats.nb_outer_iterations >= 1);
    CHECK(grid.get_algo().get_linear_solver_stats().nb_analyze == 1);

    // the loop stops once less than OpenLoadFlow's residue (1e-3 MW) is left
    for (int i = 0; i < 4; ++i) CHECK(std::abs(V(i) - V_ref(i)) < 1e-5);
    const RealVect p = gen_p(grid), p_ref = gen_p(ref);
    for (int i = 0; i < 3; ++i) CHECK(p(i) == Approx(p_ref(i)).margin(2e-3));
    // the shares follow the weights (compared between the two units that are not the slack
    // generator, which also publishes the leftover below the residue)
    CHECK((p(2) - 60.) == Approx(1.5 * (p(1) - 40.)).margin(1e-6));
}

TEST_CASE("a unit at its limit leaves the distribution", "[outer_loop][distributed_slack]")
{
    // generation 150 MW for a 200 MW load: more than 50 MW to share once the losses are in;
    // capped at 70 MW, the third unit (key 3 of 6) stops after taking 10 MW
    LSGrid grid = make_grid({1., 2., 3.}, {1000., 1000., 70.});
    use_loop(grid);
    REQUIRE(solve(grid).size() == 4);
    const RealVect p = gen_p(grid);
    CHECK(p(2) == Approx(70.));
    // the other two shared the rest, in the ratio of their keys (the slack generator also
    // publishes the leftover below OpenLoadFlow's residue, hence the margin)
    CHECK((p(1) - 40.) == Approx(2. * (p(0) - 50.)).margin(3e-3));
    CHECK((p(0) - 50.) + (p(1) - 40.) > 40.);
}

TEST_CASE("every unit at its limit: the solve fails, or the slack bus keeps the rest", "[outer_loop][distributed_slack]")
{
    SECTION("fail_on_residue (OpenLoadFlow's FAIL)") {
        LSGrid grid = make_grid({1., 2., 3.}, {65., 65., 65.});  // 195 MW at most for a 200 MW load
        use_loop(grid, 1e-6, true);
        CHECK(solve(grid).size() == 0);
        CHECK(grid.get_algo().get_error() == ErrorType::OuterLoopFailed);
        CHECK(grid.get_algo().get_outer_loop_stats().failed_loop == "DistributedSlack");
    }
    SECTION("leave it on the slack bus") {
        LSGrid grid = make_grid({1., 2., 3.}, {65., 65., 65.});
        use_loop(grid, 1e-6, false);
        REQUIRE(solve(grid).size() == 4);
        const RealVect p = gen_p(grid);
        CHECK(p(1) == Approx(65.));
        CHECK(p(2) == Approx(65.));
        CHECK(p(0) > 65.);  // the slack generator: its limit plus what is left
    }
}

TEST_CASE("below the threshold nothing moves", "[outer_loop][distributed_slack]")
{
    LSGrid grid = make_grid({1., 2., 3.});
    use_loop(grid, 1e6);  // a mismatch can never be that large here
    REQUIRE(solve(grid).size() == 4);
    CHECK(grid.get_algo().get_outer_loop_stats().nb_outer_iterations == 0);
    const RealVect p = gen_p(grid);
    CHECK(p(1) == Approx(40.));
    CHECK(p(2) == Approx(60.));
}

TEST_CASE("detection mode reports the slack mismatch the loop would share", "[outer_loop][distributed_slack]")
{
    // NRSing_* leaves the whole balancing on the slack generator's bus: what the loop would
    // share. NR_* already shares it on every unit that can join, so there is nothing left
    {
        LSGrid grid = make_grid({1., 2., 3.});
        grid.change_algorithm("NR_SparseLU");
        REQUIRE(solve(grid).size() == 4);
        for (const LimitViolation & v : grid.get_physical_violations(true, 1e-4, 1e-4)) {
            CHECK(v.violation_type != LimitViolationType::SLACK_MISMATCH);
        }
    }
    {
        LSGrid grid = make_grid({1., 2., 3.});
        grid.change_algorithm("NRSing_SparseLU");
        // the default loop list holds a DistributedSlack loop (threshold 1 MW)
        REQUIRE(solve(grid).size() == 4);
        const std::vector<LimitViolation> out = grid.get_physical_violations(true, 1e-4, 1e-4);
        int nb = 0;
        for (const LimitViolation & v : out) {
            if (v.violation_type != LimitViolationType::SLACK_MISMATCH) continue;
            ++nb;
            // what the slack generator injected beyond its target
            CHECK(v.value == Approx(gen_p(grid)(0) - 50.).margin(1e-6));
            CHECK(v.limit == Approx(1.));
        }
        CHECK(nb == 1);
    }
}

TEST_CASE("without any unit flagged, the loop has nothing to do", "[outer_loop][distributed_slack]")
{
    // no distributed slack set up: OpenLoadFlow with distributedSlack off, the single slack kept
    LSGrid grid = make_grid({1., 2., 3.});
    grid.set_gen_can_participate_slack({false, false, false}, RealVect::Zero(3));
    grid.change_algorithm("NROuter_SparseLU");
    grid.reset_outer_loops();  // the default list, DistributedSlack in it
    REQUIRE(solve(grid).size() == 4);
    const ls2g::OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    // left out by is_needed (the other loops of the default list may run)
    for (const auto & it : stats.loop_iterations) CHECK(it.first != "DistributedSlack");
    CHECK(gen_p(grid)(1) == Approx(40.));
}

TEST_CASE("run without a participant: the whole mismatch is residue (#269)", "[outer_loop][distributed_slack]")
{
    // OpenLoadFlow with distributedSlack on and no unit to share the slack on: its loop runs and
    // fails at the first check. The slack unit keeps its flag, so it takes part like any flagged
    // unit (#336): it is at its max_p here, nothing can take the mismatch.
    const auto run = [](bool in_newton, bool fail_on_residue, real_type threshold_mw){
        LSGrid grid = make_grid({1., 2., 3.}, {50., 1000., 1000.});
        grid.set_gen_can_participate_slack({false, false, false}, RealVect::Zero(3));
        grid.change_algorithm(in_newton ? "NROuterDist_SparseLU" : "NROuter_SparseLU");
        grid.clear_outer_loops();
        DistributedSlackLoop::Params params;
        params.slack_bus_p_max_mismatch_mw = threshold_mw;
        params.fail_on_residue = fail_on_residue;
        params.run_without_participant = true;
        grid.add_outer_loop(std::make_shared<DistributedSlackLoop>(params));
        return grid;
    };
    for (bool in_newton : {false, true}) {
        DYNAMIC_SECTION("fail_on_residue, in the Newton: " << (in_newton ? "yes" : "no")) {
            LSGrid grid = run(in_newton, true, 1.);
            CHECK(solve(grid).size() == 0);
            CHECK(grid.get_algo().get_error() == ErrorType::OuterLoopFailed);
            const ls2g::OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
            CHECK(stats.failed_loop == "DistributedSlack");
            CHECK(stats.nb_outer_iterations == 0);  // at the first check
        }
        DYNAMIC_SECTION("leave it on the slack bus, in the Newton: " << (in_newton ? "yes" : "no")) {
            LSGrid grid = run(in_newton, false, 1.);
            REQUIRE(solve(grid).size() == 4);
            CHECK(grid.get_algo().get_outer_loop_stats().status == OuterLoopStatus::STABLE);
            const RealVect p = gen_p(grid);
            CHECK(p(1) == Approx(40.));
            CHECK(p(2) == Approx(60.));
        }
        DYNAMIC_SECTION("below the threshold, in the Newton: " << (in_newton ? "yes" : "no")) {
            LSGrid grid = run(in_newton, true, 1e6);
            REQUIRE(solve(grid).size() == 4);
            CHECK(grid.get_algo().get_outer_loop_stats().status == OuterLoopStatus::STABLE);
        }
    }
}

TEST_CASE("run without a participant off the slack bus: the flagged units on it take the mismatch (#336)",
          "[outer_loop][distributed_slack]")
{
    // every unit flagged "can participate" sits on the slack bus: the slack unit's share is the
    // whole mismatch, within its limits. It used to be left out, and the mismatch failed as residue.
    for (bool in_newton : {false, true}) {
        DYNAMIC_SECTION("in the Newton: " << (in_newton ? "yes" : "no")) {
            LSGrid grid = make_grid({1., 2., 3.});
            grid.set_gen_can_participate_slack({false, false, false}, RealVect::Zero(3));
            grid.change_algorithm(in_newton ? "NROuterDist_SparseLU" : "NROuter_SparseLU");
            grid.clear_outer_loops();
            DistributedSlackLoop::Params params;
            params.slack_bus_p_max_mismatch_mw = 1.;
            params.run_without_participant = true;
            grid.add_outer_loop(std::make_shared<DistributedSlackLoop>(params));
            REQUIRE(solve(grid).size() == 4);
            CHECK(grid.get_algo().get_outer_loop_stats().status == OuterLoopStatus::STABLE);
            const RealVect p = gen_p(grid);
            CHECK(p(0) > 50.);
            CHECK(p(1) == Approx(40.));
            CHECK(p(2) == Approx(60.));
        }
    }
}

TEST_CASE("run without a participant, with one off the slack bus: as without the switch", "[outer_loop][distributed_slack]")
{
    LSGrid ref = make_grid({1., 2., 3.});
    use_loop(ref, 1e-6, true);
    REQUIRE(solve(ref).size() == 4);
    LSGrid grid = make_grid({1., 2., 3.});
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    DistributedSlackLoop::Params params;
    params.slack_bus_p_max_mismatch_mw = 1e-6;
    params.run_without_participant = true;
    grid.add_outer_loop(std::make_shared<DistributedSlackLoop>(params));
    REQUIRE(solve(grid).size() == 4);
    const RealVect p = gen_p(grid), p_ref = gen_p(ref);
    for (int i = 0; i < 3; ++i) CHECK(p(i) == Approx(p_ref(i)).margin(1e-9));
}

TEST_CASE("only the slack unit flagged: the loop leaves it past its limit, no failure", "[outer_loop][distributed_slack]")
{
    // the slack generator keeps its flag (it is in the slack) but has nothing to share with:
    // OpenLoadFlow with distributedSlack off, which converges with it beyond its max_p
    LSGrid grid = make_grid({1., 2., 3.}, {80., 1000., 1000.});
    grid.set_gen_can_participate_slack({false, false, false}, RealVect::Zero(3));
    REQUIRE(grid.get_generators().get_can_participate_slack(0));
    use_loop(grid, 1e-6, true);
    REQUIRE(solve(grid).size() == 4);
    const ls2g::OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    for (const auto & it : stats.loop_iterations) CHECK(it.first != "DistributedSlack");
    const RealVect p = gen_p(grid);
    CHECK(p(0) > 80.);
    CHECK(p(1) == Approx(40.));
    CHECK(p(2) == Approx(60.));
}

// ---------------------------------------------------------------------------------------------
// the loop around the distributed-slack Newton (NROuterDist_*): the Newton shares the slack on the
// units flagged "can participate", the loop only caps the units it pushes past a limit
// ---------------------------------------------------------------------------------------------

TEST_CASE("in the Newton: no unit at a limit, the first solve is the answer", "[outer_loop][distributed_slack]")
{
    const std::vector<real_type> weights{1., 2., 3.};
    LSGrid ref = make_grid(weights);
    const CplxVect V_ref = solve_with_slack_units(ref, {0, 1, 2});
    REQUIRE(V_ref.size() == 4);

    LSGrid grid = make_grid(weights);
    use_loop_in_newton(grid);
    const CplxVect V = solve(grid);
    REQUIRE(V.size() == 4);
    const ls2g::OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    CHECK(stats.nb_outer_iterations == 0);
    CHECK(grid.get_algo().get_linear_solver_stats().nb_analyze == 1);
    // nothing left on the slack bus: the same solution as the in-Newton slack's
    for (int i = 0; i < 4; ++i) CHECK(std::abs(V(i) - V_ref(i)) < 1e-9);
    const RealVect p = gen_p(grid), p_ref = gen_p(ref);
    for (int i = 0; i < 3; ++i) CHECK(p(i) == Approx(p_ref(i)).margin(1e-6));
}

TEST_CASE("in the Newton: a unit pushed past a limit is capped and leaves the slack", "[outer_loop][distributed_slack]")
{
    struct Case { const char * name; std::vector<real_type> max_p, target_p, min_p; int capped; real_type at; };
    const std::vector<Case> cases{
        // 150 MW for a 200 MW load: the third unit would take more than 10 MW
        {"above max_p", {1000., 1000., 70.}, {50., 40., 60.}, {0., 0., 0.}, 2, 70.},
        // 250 MW for the same load: the second unit would drop below 30 MW
        {"below min_p", {1000., 1000., 1000.}, {50., 40., 160.}, {0., 30., 0.}, 1, 30.},
        // the same surplus, the second unit at 5 MW: it would go below 0 MW, its min_p allowing it
        {"across 0 MW", {1000., 1000., 1000.}, {50., 5., 190.}, {-100., -100., -100.}, 1, 0.},
    };
    for (const Case & c : cases) {
        SECTION(c.name) {
            const std::vector<real_type> weights{1., 2., 3.};
            LSGrid grid = make_grid(weights, c.max_p, c.target_p, c.min_p);
            use_loop_in_newton(grid);
            const CplxVect V = solve(grid);
            REQUIRE(V.size() == 4);
            const ls2g::OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
            CHECK(stats.status == OuterLoopStatus::STABLE);
            CHECK(stats.nb_outer_iterations >= 1);
            CHECK(grid.get_algo().get_linear_solver_stats().nb_analyze == 1);
            const RealVect p = gen_p(grid);
            CHECK(p(c.capped) == Approx(c.at).margin(1e-6));

            // the others share the rest by weight, inside the Newton: as lightsim2grid's own
            // distributed slack with the capped unit at its limit
            LSGrid ref = make_grid(weights, c.max_p, c.target_p, c.min_p);
            ref.change_p_gen(c.capped, c.at);
            std::vector<int> others;
            for (int i = 0; i < 3; ++i) if (i != c.capped) others.push_back(i);
            const CplxVect V_ref = solve_with_slack_units(ref, others);
            REQUIRE(V_ref.size() == 4);
            for (int i = 0; i < 4; ++i) CHECK(std::abs(V(i) - V_ref(i)) < 1e-9);
            const RealVect p_ref = gen_p(ref);
            for (int i = 0; i < 3; ++i) CHECK(p(i) == Approx(p_ref(i)).margin(1e-6));
        }
    }
}

TEST_CASE("in the Newton: every unit at its limit fails, or the slack bus keeps the rest", "[outer_loop][distributed_slack]")
{
    SECTION("fail_on_residue (OpenLoadFlow's FAIL)") {
        LSGrid grid = make_grid({1., 2., 3.}, {65., 65., 65.});  // 195 MW at most for a 200 MW load
        use_loop_in_newton(grid, true);
        CHECK(solve(grid).size() == 0);
        CHECK(grid.get_algo().get_error() == ErrorType::OuterLoopFailed);
        CHECK(grid.get_algo().get_outer_loop_stats().failed_loop == "DistributedSlack");
    }
    SECTION("leave it on the slack bus") {
        LSGrid grid = make_grid({1., 2., 3.}, {65., 65., 65.});
        use_loop_in_newton(grid, false);
        REQUIRE(solve(grid).size() == 4);
        CHECK(grid.get_algo().get_linear_solver_stats().nb_analyze == 1);
        const RealVect p = gen_p(grid);
        CHECK(p(1) == Approx(65.).margin(1e-6));
        CHECK(p(2) == Approx(65.).margin(1e-6));
        CHECK(p(0) > 65.);  // the slack generator: its limit plus what is left
        // as a single slack with the two others at their limit
        LSGrid ref = make_grid({1., 2., 3.}, {65., 65., 65.});
        ref.change_p_gen(0, 65.);
        ref.change_p_gen(1, 65.);
        ref.change_p_gen(2, 65.);
        ref.change_algorithm("NRSing_SparseLU");
        const CplxVect V_ref = solve(ref);
        REQUIRE(V_ref.size() == 4);
        const CplxVect V = grid.get_V();
        for (int i = 0; i < 4; ++i) CHECK(std::abs(V(i) - V_ref(i)) < 1e-9);
        CHECK(p(0) == Approx(gen_p(ref)(0)).margin(1e-6));
    }
}

TEST_CASE("in the Newton, without the loop: the single slack", "[outer_loop][distributed_slack]")
{
    // no DistributedSlack loop: nothing is shared, the reference bus takes it all, as NROuter_*
    LSGrid ref = make_grid({1., 2., 3.});
    ref.change_algorithm("NROuter_SparseLU");
    ref.clear_outer_loops();
    const CplxVect V_ref = solve(ref);
    REQUIRE(V_ref.size() == 4);

    LSGrid grid = make_grid({1., 2., 3.});
    grid.change_algorithm("NROuterDist_SparseLU");
    grid.clear_outer_loops();
    const CplxVect V = solve(grid);
    REQUIRE(V.size() == 4);
    for (int i = 0; i < 4; ++i) CHECK(std::abs(V(i) - V_ref(i)) < 1e-9);
    const RealVect p = gen_p(grid), p_ref = gen_p(ref);
    for (int i = 0; i < 3; ++i) CHECK(p(i) == Approx(p_ref(i)).margin(1e-6));
}

namespace {

// generator 1 has a capability curve, its fixed limits are the curve's at its target P
// (40 MW: +-30 MVar), and a voltage it cannot hold: the loops move it to a higher P, where
// its range is wider, and freeze it at that limit
LSGrid make_curve_grid()
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(4, 1, RealVect::Constant(4, 138.), 0, 0);
    Eigen::VectorXi from_id(3), to_id(3);
    from_id << 0, 1, 2;
    to_id << 1, 2, 3;
    grid.init_powerlines(RealVect::Constant(3, 0.01), RealVect::Constant(3, 0.05),
                         CplxVect::Zero(3), from_id, to_id);
    RealVect load_p(1), load_q(1);
    load_p << 200.;
    load_q << 20.;
    Eigen::VectorXi load_bus(1);
    load_bus << 3;
    grid.init_loads(load_p, load_q, load_bus);
    RealVect gen_p0(3), gen_v(3), gen_min_q(3), gen_max_q(3);
    gen_p0 << 50., 40., 60.;
    gen_v << 1.02, 1.06, 1.01;
    gen_min_q << -500., -30., -500.;
    gen_max_q << 500., 30., 500.;
    Eigen::VectorXi gen_bus(3);
    gen_bus << 0, 1, 2;
    grid.init_generators(gen_p0, gen_v, gen_min_q, gen_max_q, gen_bus);
    grid.add_gen_slackbus(0, 1.);
    grid.set_gen_can_participate_slack({true, true, true}, RealVect::Ones(3));
    grid.set_gen_p_limits(RealVect::Zero(3), RealVect::Constant(3, 1000.));
    Eigen::VectorXi curve_gen(2);
    curve_gen << 1, 1;
    RealVect curve_p(2), curve_min_q(2), curve_max_q(2);
    curve_p << 0., 100.;
    curve_min_q << -10., -60.;
    curve_max_q << 10., 60.;
    grid.set_gen_capability_curves(curve_gen, curve_p, curve_min_q, curve_max_q);
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<DistributedSlackLoop>());
    grid.add_outer_loop(std::make_shared<ReactiveLimitsLoop>());
    return grid;
}

void check_no_reactive_violation(const std::vector<LimitViolation> & out)
{
    for (const LimitViolation & v : out) {
        INFO("violation " << static_cast<int>(v.violation_type) << " on " << v.element_id
             << ": " << v.value << " against " << v.limit);
        CHECK_FALSE((v.violation_type == LimitViolationType::HIGH_Q || v.violation_type == LimitViolationType::LOW_Q));
    }
}

}  // namespace

TEST_CASE("the reactive limits a solve's report reads are at the target P the loops gave", "[outer_loop][distributed_slack][reactive_limits]")
{
    LSGrid grid = make_curve_grid();
    REQUIRE(solve(grid).size() == 4);
    REQUIRE(grid.get_algo().get_outer_loop_stats().status == OuterLoopStatus::STABLE);
    const real_type p1 = gen_p(grid)(1);
    REQUIRE(p1 > 45.);
    const real_type q_max = 10. + 50. * p1 / 100.;
    const real_type q1 = std::get<1>(grid.get_generators().get_res())(1);
    REQUIRE(q1 == Approx(q_max).margin(1e-4));
    REQUIRE(q1 > 30. + 1.);

    SECTION("the grid's report") {
        // what the solve did is within the limits it read: nothing for that bus
        check_no_reactive_violation(grid.get_physical_violations(true, 1e-4, 1e-4));
    }
    SECTION("a batch row's") {
        ls2g::ContingencyAnalysis ca(grid);
        ca.set_compute_physical_violations(true);
        ca.add_nk(std::vector<int>());
        ca.compute(CplxVect::Constant(grid.total_bus(), ls2g::cplx_type(1., 0.)), 30, 1e-10);
        REQUIRE(ca.converged_mask()[0]);
        REQUIRE(ca.get_physical_violations().size() == 1);
        check_no_reactive_violation(ca.get_physical_violations()[0]);
        check_no_reactive_violation(ca.get_physical_violations_n());
    }
}

namespace {

// the units a resume point says a DistributedSlack loop left at a bound, (generator id, at its
// upper bound): what an external batch solver reads to start its rows with the same units parked
std::vector<std::pair<int, bool> > parked_in_point(const LSGrid & grid)
{
    const std::shared_ptr<const ls2g::OuterResumePoint> point = grid.get_algo().get_outer_resume_point();
    REQUIRE(point != nullptr);
    REQUIRE(point->loop_names == std::vector<std::string>{"DistributedSlack"});
    std::vector<std::pair<int, bool> > res;
    const std::vector<int> & status = point->state.gen_slack;
    for (std::size_t g = 0; g < status.size(); ++g) {
        if (status[g] == static_cast<int>(ls2g::SlackStatus::AT_UPPER_BOUND)) res.emplace_back(static_cast<int>(g), true);
        if (status[g] == static_cast<int>(ls2g::SlackStatus::AT_LOWER_BOUND)) res.emplace_back(static_cast<int>(g), false);
    }
    CHECK(point->state.storage_slack.empty());
    return res;
}

}  // namespace

TEST_CASE("in the Newton: the resume point tells which units were parked", "[outer_loop][distributed_slack]")
{
    const auto parked_of = parked_in_point;
    SECTION("a unit capped at its max_p") {
        LSGrid grid = make_grid({1., 2., 3.}, {1000., 1000., 70.});
        use_loop_in_newton(grid);
        REQUIRE(solve(grid).size() == 4);
        const std::vector<std::pair<int, bool> > parked = parked_of(grid);
        REQUIRE(parked.size() == 1);
        CHECK(parked[0].first == 2);
        CHECK(parked[0].second);
    }
    SECTION("a unit capped at its min_p") {
        LSGrid grid = make_grid({1., 2., 3.}, {1000., 1000., 1000.}, {50., 40., 160.}, {0., 30., 0.});
        use_loop_in_newton(grid);
        REQUIRE(solve(grid).size() == 4);
        const std::vector<std::pair<int, bool> > parked = parked_of(grid);
        REQUIRE(parked.size() == 1);
        CHECK(parked[0].first == 1);
        CHECK_FALSE(parked[0].second);
    }
    SECTION("no unit at a limit") {
        LSGrid grid = make_grid({1., 2., 3.});
        use_loop_in_newton(grid);
        REQUIRE(solve(grid).size() == 4);
        CHECK(parked_of(grid).empty());
    }
}

TEST_CASE("around the single-slack Newton: the resume point tells the units at a bound", "[outer_loop][distributed_slack]")
{
    // the loop clamps them inside its distribution rather than parking them in a Newton: the
    // point lists them all the same
    const auto parked_of = parked_in_point;
    SECTION("a unit capped at its max_p") {
        LSGrid grid = make_grid({1., 2., 3.}, {1000., 1000., 70.});
        use_loop(grid);
        REQUIRE(solve(grid).size() == 4);
        const std::vector<std::pair<int, bool> > parked = parked_of(grid);
        REQUIRE(parked.size() == 1);
        CHECK(parked[0].first == 2);
        CHECK(parked[0].second);
    }
    SECTION("a unit capped at its min_p") {
        LSGrid grid = make_grid({1., 2., 3.}, {1000., 1000., 1000.}, {50., 40., 160.}, {0., 30., 0.});
        use_loop(grid);
        REQUIRE(solve(grid).size() == 4);
        const std::vector<std::pair<int, bool> > parked = parked_of(grid);
        REQUIRE(parked.size() == 1);
        CHECK(parked[0].first == 1);
        CHECK_FALSE(parked[0].second);
    }
    SECTION("no unit at a limit") {
        LSGrid grid = make_grid({1., 2., 3.});
        use_loop(grid);
        REQUIRE(solve(grid).size() == 4);
        CHECK(parked_of(grid).empty());
    }
}

TEST_CASE("the end state: the units the loop shared on and the ones at a bound, in both modes", "[outer_loop][distributed_slack]")
{
    const int sharing = static_cast<int>(ls2g::SlackStatus::SHARING);
    const int upper = static_cast<int>(ls2g::SlackStatus::AT_UPPER_BOUND);
    const int lower = static_cast<int>(ls2g::SlackStatus::AT_LOWER_BOUND);
    struct Case { const char * name; std::vector<real_type> max_p, target_p, min_p; std::vector<int> expected; };
    const std::vector<Case> cases{
        {"above max_p", {1000., 1000., 70.}, {50., 40., 60.}, {0., 0., 0.}, {sharing, sharing, upper}},
        {"below min_p", {1000., 1000., 1000.}, {50., 40., 160.}, {0., 30., 0.}, {sharing, lower, sharing}},
        {"no unit at a limit", {1000., 1000., 1000.}, {50., 40., 60.}, {0., 0., 0.}, {sharing, sharing, sharing}},
    };
    for (const Case & c : cases) {
        for (int in_newton = 0; in_newton < 2; ++in_newton) {
            DYNAMIC_SECTION(c.name << (in_newton ? ", in the Newton" : ", around a single slack")) {
                LSGrid grid = make_grid({1., 2., 3.}, c.max_p, c.target_p, c.min_p);
                if (in_newton) use_loop_in_newton(grid);
                else use_loop(grid);
                REQUIRE(solve(grid).size() == 4);
                ls2g::OuterEndState end_state;
                grid.get_algo().get_outer_end_state(end_state);
                CHECK(end_state.gen_slack == c.expected);
                // what the grid publishes
                const Eigen::Ref<const ls2g::IntVect> status = grid.get_generators().get_res_slack_status();
                for (int i = 0; i < 3; ++i) CHECK(status(i) == c.expected[static_cast<std::size_t>(i)]);
            }
        }
    }
}

TEST_CASE("the end state: below the threshold, the single-slack loop reports no unit", "[outer_loop][distributed_slack]")
{
    // it shared nothing: the reference bus took the whole mismatch, which the Newton's own
    // reading says
    LSGrid grid = make_grid({1., 2., 3.});
    use_loop(grid, 1e6);
    REQUIRE(solve(grid).size() == 4);
    ls2g::OuterEndState end_state;
    grid.get_algo().get_outer_end_state(end_state);
    CHECK(end_state.gen_slack.empty());
    const Eigen::Ref<const ls2g::IntVect> status = grid.get_generators().get_res_slack_status();
    CHECK(status(0) == static_cast<int>(ls2g::SlackStatus::SHARING));
    CHECK(status(1) == static_cast<int>(ls2g::SlackStatus::NO_SHARE));
    CHECK(status(2) == static_cast<int>(ls2g::SlackStatus::NO_SHARE));
}

TEST_CASE("in the Newton and resumed: a unit kept at its upper bound stays there whatever the sign of what is left",
          "[outer_loop][distributed_slack]")
{
    // PR 341 review. A solve resumed from a point where a unit was parked at its upper bound,
    // whose imbalance against the carried targets is below p_residue_eps_mw: the check keeps
    // the unit parked (nothing to share), but it used to re-derive the side of every parked
    // unit from the sign of that negligible remainder. Slightly negative, the unit sitting at
    // its max_p was then reported at its LOWER bound (res_slack_status, the resume point), and the
    // next resume looked for it there. The load is lowered by much less than p_residue_eps_mw
    // to make that remainder negative.
    LSGrid grid = make_grid({1., 2., 3.}, {1000., 1000., 70.});
    use_loop_in_newton(grid);
    REQUIRE(solve(grid).size() == 4);
    const int upper = static_cast<int>(ls2g::SlackStatus::AT_UPPER_BOUND);
    REQUIRE(grid.get_generators().get_res_slack_status()(2) == upper);
    const std::shared_ptr<const ls2g::OuterResumePoint> point = grid.get_algo().get_outer_resume_point();
    REQUIRE(point != nullptr);

    grid.change_p_load(0, 200. - 1e-4);
    grid.set_outer_resume_point(point);
    REQUIRE(solve(grid).size() == 4);
    CHECK(gen_p(grid)(2) == Approx(70.).margin(1e-6));
    CHECK(grid.get_generators().get_res_slack_status()(2) == upper);
    const std::vector<std::pair<int, bool> > parked = parked_in_point(grid);
    REQUIRE(parked.size() == 1);
    CHECK(parked[0].first == 2);
    CHECK(parked[0].second);
}

TEST_CASE("the end state of a resumed solve: the same in both modes", "[outer_loop][distributed_slack]")
{
    // PR 341 review. A solve resumed from another one's point starts its units from the targets
    // that solve moved them to, so its own mismatch is below the threshold. Around the
    // single-slack Newton the loop then shared nothing in this solve, and reported nothing: the
    // units carrying the moved targets read NO_SHARE, the one at its max_p NO_SHARE too, where
    // the distributed-slack Newton reads SHARING and AT_UPPER_BOUND for the same solution.
    const int sharing = static_cast<int>(ls2g::SlackStatus::SHARING);
    const int upper = static_cast<int>(ls2g::SlackStatus::AT_UPPER_BOUND);
    const std::vector<int> expected{sharing, sharing, upper};
    for (int in_newton = 0; in_newton < 2; ++in_newton) {
        DYNAMIC_SECTION((in_newton ? "in the Newton" : "around a single slack")) {
            LSGrid grid = make_grid({1., 2., 3.}, {1000., 1000., 70.});
            if (in_newton) use_loop_in_newton(grid);
            else use_loop(grid);
            REQUIRE(solve(grid).size() == 4);
            const RealVect p_first = gen_p(grid);
            for (int i = 0; i < 3; ++i) REQUIRE(grid.get_generators().get_res_slack_status()(i) == expected[static_cast<std::size_t>(i)]);
            const std::shared_ptr<const ls2g::OuterResumePoint> point = grid.get_algo().get_outer_resume_point();
            REQUIRE(point != nullptr);

            grid.set_outer_resume_point(point);
            REQUIRE(solve(grid).size() == 4);
            const RealVect p_resumed = gen_p(grid);
            for (int i = 0; i < 3; ++i) CHECK(p_resumed(i) == Approx(p_first(i)).margin(1e-4));
            const Eigen::Ref<const ls2g::IntVect> status = grid.get_generators().get_res_slack_status();
            for (int i = 0; i < 3; ++i) CHECK(status(i) == expected[static_cast<std::size_t>(i)]);
        }
    }
}

namespace {

// a loop that does nothing, but throws from its initialize while `*fail` is set (shared: the
// algorithm runs a clone of it)
class ThrowingLoop final : public ls2g::BaseOuterLoop
{
    public:
        explicit ThrowingLoop(std::shared_ptr<bool> fail): fail_(std::move(fail)) {}

    protected:
        std::string _name() const override { return "Throwing"; }
        void _initialize(ls2g::OuterContext &) override {
            if (*fail_) throw std::runtime_error("ThrowingLoop: told to fail");
        }
        void _detect(const ls2g::OuterContext &, std::vector<LimitViolation> &) const override {}
        OuterLoopStatus _check(ls2g::OuterContext &) override { return OuterLoopStatus::STABLE; }
        std::unique_ptr<ls2g::BaseOuterLoop> _clone() const override {
            return std::unique_ptr<ls2g::BaseOuterLoop>(new ThrowingLoop(*this));
        }

    private:
        std::shared_ptr<bool> fail_;
};

}  // namespace

TEST_CASE("a solve that throws leaves nothing to resume from", "[outer_loop][distributed_slack]")
{
    // PR 342 review. The end state a solve resumes from is read off the loops and the controls
    // when it is asked for, and a solve resets them as it starts. A solve that did not reach
    // its end (here a loop throws, after the targets and the controls were reset) left the
    // previous solve's "there is something to resume from" in place: the resume point then
    // returned, and a solve resuming from it, read a half-reset state -- the units the slack
    // sharing had parked still reported parked, the targets it had moved them to gone. The
    // contract is the last converged solve's state or none.
    auto fail = std::make_shared<bool>(false);
    LSGrid grid = make_grid({1., 2., 3.}, {1000., 1000., 70.});
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ThrowingLoop>(fail));
    DistributedSlackLoop::Params params;
    params.slack_bus_p_max_mismatch_mw = 1e-6;
    grid.add_outer_loop(std::make_shared<DistributedSlackLoop>(params));
    REQUIRE(solve(grid).size() == 4);
    const std::shared_ptr<const ls2g::OuterResumePoint> point = grid.get_algo().get_outer_resume_point();
    REQUIRE(point != nullptr);
    REQUIRE(point->state.gen_target_p.size() == 3);  // the loop moved the units

    *fail = true;
    CHECK_THROWS_AS(solve(grid), std::runtime_error);
    const std::shared_ptr<const ls2g::OuterResumePoint> after = grid.get_algo().get_outer_resume_point();
    // were a point returned, it would have to hold the targets of the last converged solve
    if (after != nullptr) CHECK(after->state.gen_target_p.size() == point->state.gen_target_p.size());
    CHECK(after == nullptr);

    // and the next solve that converges has a state to resume from again
    *fail = false;
    REQUIRE(solve(grid).size() == 4);
    CHECK(grid.get_algo().get_outer_resume_point() != nullptr);
}
