// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// Tests of the outer-loop driver of the NROuter_* algorithms (OuterLoopAlgo): the order in
// which OpenLoadFlow's engine runs, re-runs and stops the loops, and the one-analyze
// premise. The loops here are scripted stand-ins that say STABLE / UNSTABLE / FAILED on cue
// and log every call; the real loops have their own tests. C++14 only (project policy).

#include <complex>
#include <memory>
#include <string>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "LSGrid.hpp"
#include "Solvers.hpp"
#include "powerflow_algorithm/outer_loop/BaseOuterLoop.hpp"
#include "slack_helpers.hpp"

using Catch::Approx;
using ls2g::BaseOuterLoop;
using ls2g::CplxVect;
using ls2g::ErrorType;
using ls2g::LSGrid;
using ls2g::LimitViolation;
using ls2g::OuterContext;
using ls2g::OuterLoopStats;
using ls2g::OuterLoopStatus;
using ls2g::RealVect;
using ls2g::real_type;

namespace {

// radial feeder 0-1-2, slack generator at bus 0, 50 MW / 10 MVar load at bus 2; with
// `pv_gen`, a second generator (10 MW, PV at 1.01 pu) at bus 1
LSGrid make_grid(bool pv_gen = false)
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(3, 1, RealVect::Constant(3, 138.), 0, 0);
    Eigen::VectorXi from_id(2), to_id(2);
    from_id << 0, 1;
    to_id << 1, 2;
    grid.init_powerlines(RealVect::Constant(2, 0.01), RealVect::Constant(2, 0.1),
                         CplxVect::Zero(2), from_id, to_id);
    RealVect load_p(1), load_q(1);
    load_p << 50.;
    load_q << 10.;
    Eigen::VectorXi load_bus(1);
    load_bus << 2;
    grid.init_loads(load_p, load_q, load_bus);
    const int n_gen = pv_gen ? 2 : 1;
    RealVect gen_p(n_gen), gen_v(n_gen), gen_min_q(n_gen), gen_max_q(n_gen);
    Eigen::VectorXi gen_bus(n_gen);
    gen_p(0) = 0.;
    gen_v(0) = 1.02;
    gen_min_q(0) = -1000.;
    gen_max_q(0) = 1000.;
    gen_bus(0) = 0;
    if (pv_gen) {
        gen_p(1) = 10.;
        gen_v(1) = 1.01;
        gen_min_q(1) = -100.;
        gen_max_q(1) = 100.;
        gen_bus(1) = 1;
    }
    grid.init_generators(gen_p, gen_v, gen_min_q, gen_max_q, gen_bus);
    ls2g_test::join_slack_gen(grid, 0, 1.);
    return grid;
}

// a loop that answers its check() calls from a script (its last entry repeats), logs
// "<name>.<call>" for every call, and on UNSTABLE or CHECK_AGAIN nudges every injection so that
// the next Newton solve has something to do; `nudge` is how much, relative (0: nothing changes;
// a tiny one: a change that leaves every bus within tolerance, so the next solve takes no step)
class ScriptedLoop final : public BaseOuterLoop
{
    public:
        ScriptedLoop(std::string name, std::vector<OuterLoopStatus> script,
                     std::shared_ptr<std::vector<std::string> > log,
                     bool needed = true, bool fixes_unrealistic = false, real_type nudge = 0.01):
            name_(std::move(name)), script_(std::move(script)), log_(std::move(log)),
            needed_(needed), fixes_unrealistic_(fixes_unrealistic), nudge_(nudge) {}

    protected:
        std::string _name() const override { return name_; }
        bool _is_needed(const OuterContext &) const override { return needed_; }
        void _initialize(OuterContext &) override {
            calls_ = 0;
            log_->push_back(name_ + ".initialize");
        }
        void _detect(const OuterContext &, std::vector<LimitViolation> &) const override {}
        OuterLoopStatus _check(OuterContext & ctx) override {
            log_->push_back(name_ + ".check" + std::to_string(ctx.iteration));
            const std::size_t pos = std::min(calls_, script_.size() - 1);
            ++calls_;
            const OuterLoopStatus res = script_[pos];
            if (res == OuterLoopStatus::UNSTABLE || res == OuterLoopStatus::CHECK_AGAIN) {
                *ctx.injections->Sbus *= 1. + nudge_;
            }
            return res;
        }
        void _cleanup(OuterContext &) override { log_->push_back(name_ + ".cleanup"); }
        bool _can_fix_unrealistic_state() const override { return fixes_unrealistic_; }
        std::unique_ptr<BaseOuterLoop> _clone() const override {
            return std::unique_ptr<BaseOuterLoop>(new ScriptedLoop(*this));
        }

    private:
        std::string name_;
        std::vector<OuterLoopStatus> script_;
        std::shared_ptr<std::vector<std::string> > log_;
        bool needed_;
        bool fixes_unrealistic_;
        real_type nudge_;
        std::size_t calls_ = 0;
};

// a loop that only reserves a switchable bus (a Vm unknown + a Q equation) for every PV bus
class DeclaringLoop final : public BaseOuterLoop
{
    protected:
        std::string _name() const override { return "Declaring"; }
        void _declare(const OuterContext & ctx) const override {
            const ls2g::SolverBusIdVect & pv = ctx.grid->get_ac_pv_solver();
            for (std::size_t i = 0; i < pv.size(); ++i) ctx.controls->reserve_bus_voltage(pv[i].cast_int());
        }
        void _detect(const OuterContext &, std::vector<LimitViolation> &) const override {}
        OuterLoopStatus _check(OuterContext &) override { return OuterLoopStatus::STABLE; }
        std::unique_ptr<BaseOuterLoop> _clone() const override {
            return std::unique_ptr<BaseOuterLoop>(new DeclaringLoop(*this));
        }
};

// a loop with one real parameter that logs it on every check: which clone the solve runs
class ProbeLoop final : public BaseOuterLoop
{
    public:
        ProbeLoop(real_type eps, std::shared_ptr<std::vector<real_type> > seen):
            eps_(eps), seen_(std::move(seen)) {}

    protected:
        std::string _name() const override { return "Probe"; }
        void _detect(const OuterContext &, std::vector<LimitViolation> &) const override {}
        OuterLoopStatus _check(OuterContext &) override {
            seen_->push_back(eps_);
            return OuterLoopStatus::STABLE;
        }
        std::unique_ptr<BaseOuterLoop> _clone() const override {
            return std::unique_ptr<BaseOuterLoop>(new ProbeLoop(*this));
        }
        ls2g::AlgoConfig _get_params() const override {
            ls2g::AlgoConfig res;
            res.real_params.push_back(eps_);
            return res;
        }

    private:
        real_type eps_;
        std::shared_ptr<std::vector<real_type> > seen_;
};

const OuterLoopStatus S = OuterLoopStatus::STABLE;
const OuterLoopStatus U = OuterLoopStatus::UNSTABLE;
const OuterLoopStatus F = OuterLoopStatus::FAILED;
const OuterLoopStatus C = OuterLoopStatus::CHECK_AGAIN;

CplxVect solve(LSGrid & grid)
{
    return grid.ac_pf(CplxVect::Constant(grid.total_bus(), ls2g::cplx_type(1., 0.)), 30, 1e-8);
}

}  // namespace

TEST_CASE("an outer-loop solve without any loop is the single-slack Newton's", "[outer_loop]")
{
    LSGrid ref = make_grid();
    ref.change_algorithm("NRSing_SparseLU");
    const CplxVect V_ref = solve(ref);
    REQUIRE(V_ref.size() == 3);

    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    const CplxVect V = solve(grid);
    REQUIRE(V.size() == 3);
    for (int i = 0; i < 3; ++i) REQUIRE(V(i) == V_ref(i));

    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    CHECK(stats.nb_outer_iterations == 0);
    CHECK(stats.nr_iterations.size() == 1);
}

TEST_CASE("NROuterDist with no grid leaves the slack on the reference bus, as a single slack does", "[outer_loop]")
{
    // the solver inputs of the radial grid, handed to algorithms that have no grid behind them
    // (the C++ library used on its own): no loop can run, the Newton shares the slack on the
    // reference bus alone
    LSGrid grid = make_grid();
    grid.change_algorithm("NRSing_SparseLU");
    REQUIRE(solve(grid).size() == 3);
    const Eigen::SparseMatrix<ls2g::cplx_type> Ybus = grid.get_Ybus_solver();
    const CplxVect Sbus = grid.get_Sbus_solver();
    const ls2g::IntVect pv = grid.get_pv_solver_numpy();
    const ls2g::IntVect pq = grid.get_pq_solver_numpy();
    const ls2g::IntVect slack_ids = grid.get_slack_ids_solver_numpy();
    const RealVect slack_weights = grid.get_slack_weights_solver();
    REQUIRE(slack_ids.size() == 1);
    const int ref_bus = slack_ids(0);
    // a flat start, the slack bus at its generator's magnitude (which LSGrid seeds, not the algorithm)
    CplxVect V0 = CplxVect::Constant(Ybus.rows(), ls2g::cplx_type(1., 0.));
    V0(ref_bus) = std::abs(grid.get_V_solver()(ref_bus));

    ls2g::NRSing_SparseLU ref;
    REQUIRE(ref.compute_pf(Ybus, V0, Sbus, slack_ids, slack_weights, pv, pq, 30, 1e-10));
    const ls2g::cplx_type mis_ref = ref.get_bus_mismatch()(ref_bus);
    REQUIRE(std::abs(mis_ref.real()) > 0.1);  // the slack takes the load and the losses

    ls2g::NROuterDist_SparseLU algo;
    REQUIRE(algo.compute_pf(Ybus, V0, Sbus, slack_ids, slack_weights, pv, pq, 30, 1e-10));
    CHECK((algo.get_V() - ref.get_V()).cwiseAbs().maxCoeff() < 1e-9);
    // what the slack took is in the reference bus' mismatch, or still reported as absorbed:
    // in one place or the other, not lost
    CHECK(algo.get_bus_mismatch()(ref_bus).real() == Approx(mis_ref.real()).margin(1e-8));
    CHECK(algo.get_slack_absorbed() == Approx(ref.get_slack_absorbed()).margin(1e-8));
}

TEST_CASE("the loops run in passes, as OpenLoadFlow's engine runs them", "[outer_loop]")
{
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    // A changes something twice, B once
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U, U, S}, log));
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("B", std::vector<OuterLoopStatus>{U, S}, log));
    REQUIRE(solve(grid).size() == 3);

    // pass 1: A until stable, then B until stable (B is now the last unstable loop);
    // pass 2: A is checked again (stable), and the pass stops before B -- every other loop
    // has been checked since B's change -- and adds no iteration, so there is no pass 3
    const std::vector<std::string> expected{
        "A.initialize", "B.initialize",
        "A.check0", "A.check1", "A.check2", "B.check0", "B.check1",
        "A.check2",
        "B.cleanup", "A.cleanup"};
    CHECK(*log == expected);

    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    CHECK(stats.nb_outer_iterations == 3);
    CHECK(stats.nb_passes == 2);
    REQUIRE(stats.loop_iterations.size() == 2);
    CHECK(stats.loop_iterations[0].second == 2);
    CHECK(stats.loop_iterations[1].second == 1);
    CHECK(stats.nr_iterations.size() == 4);  // the first solve and one per change
}

TEST_CASE("a whole outer-loop solve is one symbolic analysis", "[outer_loop]")
{
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U, U, U, S}, log));
    REQUIRE(solve(grid).size() == 3);
    REQUIRE(solve(grid).size() == 3);  // and a second solve on the same grid reuses it
    CHECK(grid.get_algo().get_linear_solver_stats().nb_analyze == 1);
}

TEST_CASE("the outer iterations are capped", "[outer_loop]")
{
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U}, log));
    CHECK(solve(grid).size() == 0);
    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::UNSTABLE);
    CHECK(stats.nb_outer_iterations == 20);  // OpenLoadFlow's maxOuterLoopIterations
    // the cap is the grid's
    ls2g::OuterLoopDriverParams driver = grid.get_outer_loop_driver_params();
    driver.max_outer_iterations = 7;
    grid.set_outer_loop_driver_params(driver);
    CHECK(solve(grid).size() == 0);
    CHECK(grid.get_algo().get_outer_loop_stats().nb_outer_iterations == 7);
    CHECK(grid.get_algo().get_error() == ErrorType::TooManyIterations);
}

TEST_CASE("a change re-solved in zero Newton iterations is done", "[outer_loop]")
{
    // A reports a change on every check, but its change leaves every bus within tolerance (a
    // move spread so thinly that no bus exceeds it): the re-solve takes no step and V does not
    // move. Checked again on that same state, A would find what made it act and act again,
    // until the iteration cap. Its change is done: it is not checked again until V moves.
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U}, log, true, false, 1e-12));
    REQUIRE(solve(grid).size() == 3);

    const std::vector<std::string> expected{"A.initialize", "A.check0", "A.cleanup"};
    CHECK(*log == expected);
    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    CHECK(stats.nb_outer_iterations == 1);
    REQUIRE(stats.nr_iterations.size() == 2);
    CHECK(stats.nr_iterations[0] > 0);
    CHECK(stats.nr_iterations[1] == 0);
    // the driver says why A was not checked again
    REQUIRE_FALSE(stats.decisions.empty());
    CHECK(stats.decisions.back().loop == "A");
    CHECK(stats.decisions.back().action == "SETTLED");
    CHECK(stats.decisions.back().outer_iteration == 1);
}

TEST_CASE("a loop that asks to be checked again is, even when nothing changed", "[outer_loop]")
{
    // PhaseControl's first check asks for a second one and changes nothing: the re-solve has
    // nothing to do either, and the second check is the loop's next step, not a repeat
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{C, S}, log, true, false, 0.));
    REQUIRE(solve(grid).size() == 3);

    const std::vector<std::string> expected{"A.initialize", "A.check0", "A.check1", "A.cleanup"};
    CHECK(*log == expected);
    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    REQUIRE(stats.nr_iterations.size() == 2);
    CHECK(stats.nr_iterations[1] == 0);
    for (const auto & d : stats.decisions) CHECK(d.action != "SETTLED");
}

TEST_CASE("a loop that asks to be checked again is, even after a change within tolerance", "[outer_loop]")
{
    // a loop working in steps whose step changed something too small for the Newton to take a
    // step: its next check is its next step, run on the same state
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{C, S}, log, true, false, 1e-12));
    REQUIRE(solve(grid).size() == 3);

    const std::vector<std::string> expected{"A.initialize", "A.check0", "A.check1", "A.cleanup"};
    CHECK(*log == expected);
    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    REQUIRE(stats.nr_iterations.size() == 2);
    CHECK(stats.nr_iterations[1] == 0);
    for (const auto & d : stats.decisions) CHECK(d.action != "SETTLED");
}

TEST_CASE("a loop that says unstable is done after a re-solve with no step, whatever it changed", "[outer_loop]")
{
    // UNSTABLE says the loop changed something: a re-solve that takes no step settles it, without
    // asking whether the change reached the residuals (here it changed nothing at all)
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U, S}, log, true, false, 0.));
    REQUIRE(solve(grid).size() == 3);

    const std::vector<std::string> expected{"A.initialize", "A.check0", "A.cleanup"};
    CHECK(*log == expected);
    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    REQUIRE(stats.nr_iterations.size() == 2);
    CHECK(stats.nr_iterations[1] == 0);
    REQUIRE_FALSE(stats.decisions.empty());
    CHECK(stats.decisions.back().action == "SETTLED");
}

TEST_CASE("a loop whose change was done is checked again once V moves", "[outer_loop]")
{
    // A's change re-solves in zero iterations, B's moves V: on that new state A is checked
    // again (and acts again, re-solved in zero iterations once more)
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U}, log, true, false, 1e-12));
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("B", std::vector<OuterLoopStatus>{U, S}, log));
    REQUIRE(solve(grid).size() == 3);

    // pass 1: A acts (0 iterations: done), B acts (V moves), B stable;
    // pass 2: A on the new state acts (0 iterations: done), then B (stable);
    // pass 3 (pass 2 re-solved) stops before A, the last loop that changed something
    const std::vector<std::string> expected{
        "A.initialize", "B.initialize",
        "A.check0", "B.check0", "B.check1",
        "A.check1",
        "B.check1",
        "B.cleanup", "A.cleanup"};
    CHECK(*log == expected);
    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::STABLE);
    CHECK(stats.nb_outer_iterations == 3);
    CHECK(stats.nb_passes == 3);
    REQUIRE(stats.nr_iterations.size() == 4);
    CHECK(stats.nr_iterations[1] == 0);
    CHECK(stats.nr_iterations[2] > 0);
    CHECK(stats.nr_iterations[3] == 0);
}

TEST_CASE("a failed loop stops the solve", "[outer_loop]")
{
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{F}, log));
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("B", std::vector<OuterLoopStatus>{U, S}, log));
    CHECK(solve(grid).size() == 0);
    const OuterLoopStats stats = grid.get_algo().get_outer_loop_stats();
    CHECK(stats.status == OuterLoopStatus::FAILED);
    CHECK(stats.failed_loop == "A");
    CHECK(grid.get_algo().get_error() == ErrorType::OuterLoopFailed);
    const std::vector<std::string> expected{
        "A.initialize", "B.initialize", "A.check0", "B.cleanup", "A.cleanup"};
    CHECK(*log == expected);
}

TEST_CASE("a loop with nothing to do is left out", "[outer_loop]")
{
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U, S}, log, false));
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("B", std::vector<OuterLoopStatus>{S}, log));
    REQUIRE(solve(grid).size() == 3);
    const std::vector<std::string> expected{"B.initialize", "B.check0", "B.cleanup"};
    CHECK(*log == expected);
}

TEST_CASE("the unrealistic-voltage check", "[outer_loop]")
{
    SECTION("every solve is checked when no loop can fix it") {
        LSGrid grid = make_grid();
        grid.change_algorithm("NROuter_SparseLU");
        grid.clear_outer_loops();
        // every bus is "unrealistic" in a band that excludes 1 pu, and is checked whatever
        // its nominal voltage
        ls2g::OuterLoopDriverParams driver;
        driver.min_realistic_voltage = 1.05;
        driver.max_realistic_voltage = 1.2;
        driver.min_nominal_voltage_realistic_check = 0.;
        grid.set_outer_loop_driver_params(driver);
        CHECK(solve(grid).size() == 0);
        CHECK(grid.get_algo().get_error() == ErrorType::UnrealisticState);
        CHECK(grid.get_algo().get_outer_loop_stats().unrealistic_state);
    }
    SECTION("only buses at or above the nominal voltage threshold are checked") {
        LSGrid grid = make_grid();
        grid.change_algorithm("NROuter_SparseLU");
        grid.clear_outer_loops();
        ls2g::OuterLoopDriverParams driver;
        driver.min_realistic_voltage = 1.05;
        driver.min_nominal_voltage_realistic_check = 180.;  // the grid is 138 kV, below it
        grid.set_outer_loop_driver_params(driver);
        CHECK(solve(grid).size() == 3);
    }
    SECTION("in robust mode, a loop able to fix it postpones the check") {
        auto log = std::make_shared<std::vector<std::string> >();
        LSGrid grid = make_grid();
        grid.change_algorithm("NROuter_SparseLU");
        grid.clear_outer_loops();
        grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U, S}, log, true, true));
        ls2g::OuterLoopDriverParams driver;
        driver.min_realistic_voltage = 1.05;
        driver.min_nominal_voltage_realistic_check = 0.;
        grid.set_outer_loop_driver_params(driver);
        // the loop still ran (the first solve was not rejected), then the check failed
        CHECK(solve(grid).size() == 0);
        CHECK(grid.get_algo().get_error() == ErrorType::UnrealisticState);
        const std::vector<std::string> expected{"A.initialize", "A.check0", "A.check1", "A.cleanup"};
        CHECK(*log == expected);
    }
}

TEST_CASE("a copied grid runs its own loops", "[outer_loop]")
{
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{S}, log));
    LSGrid copy(grid);
    REQUIRE(copy.get_outer_loops().size() == 1);
    CHECK(copy.get_outer_loops()[0] != grid.get_outer_loops()[0]);
    CHECK(copy.get_algo().get_name() == "NROuter_SparseLU");
    REQUIRE(solve(copy).size() == 3);
}

TEST_CASE("the same loop cannot be listed twice", "[outer_loop]")
{
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{S}, log));
    CHECK_THROWS(grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{S}, log)));
}

TEST_CASE("an algorithm without outer loops ignores the list", "[outer_loop]")
{
    auto log = std::make_shared<std::vector<std::string> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NRSing_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ScriptedLoop>("A", std::vector<OuterLoopStatus>{U}, log));
    REQUIRE(solve(grid).size() == 3);
    CHECK(log->empty());
}

TEST_CASE("what a loop declares is reserved in the Jacobian", "[outer_loop]")
{
    LSGrid grid = make_grid(true);
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    REQUIRE(solve(grid).size() == 3);
    const int pv_bus = grid.id_me_to_ac_solver()[1].cast_int();
    const Eigen::Index n_without = grid.get_algo().get_J().rows();
    CHECK(grid.get_algo().get_vm_to_J_col_python()(pv_bus) == -1);

    grid.add_outer_loop(std::make_shared<DeclaringLoop>());
    REQUIRE(solve(grid).size() == 3);
    // the PV bus got a Vm column and a Q row: one more of each
    CHECK(grid.get_algo().get_J().rows() == n_without + 1);
    CHECK(grid.get_algo().get_vm_to_J_col_python()(pv_bus) >= 0);
}

TEST_CASE("a rejected configuration changes nothing", "[outer_loop]")
{
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    const ls2g::AlgoConfig before = grid.get_ac_algo_config();
    ls2g::AlgoConfig cfg = before;
    cfg.int_params[5] = 12;   // a valid driver part ...
    cfg.int_params[3] = 0;    // ... with an invalid Newton part (refactor_every_n)
    CHECK_THROWS(grid.set_ac_algo_config(cfg));
    CHECK(grid.get_ac_algo_config().int_params == before.int_params);
    CHECK(grid.get_ac_algo_config().real_params == before.real_params);
}

TEST_CASE("a loop whose parameter changed is replaced, however small the change", "[outer_loop]")
{
    auto seen = std::make_shared<std::vector<real_type> >();
    LSGrid grid = make_grid();
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ProbeLoop>(1e-7, seen));
    REQUIRE(solve(grid).size() == 3);
    REQUIRE_FALSE(seen->empty());
    CHECK(seen->back() == 1e-7);

    // the same loop, its parameter changed far below what a decimal rendering keeps
    grid.clear_outer_loops();
    grid.add_outer_loop(std::make_shared<ProbeLoop>(1e-9, seen));
    REQUIRE(solve(grid).size() == 3);
    CHECK(seen->back() == 1e-9);
}

TEST_CASE("NROuter declares the capabilities of the Newton it wraps", "[outer_loop]")
{
    // BaseAlgo's contract: each family's constants, readable without an instance, agree with
    // what an instance answers
    using Algo = ls2g::NROuter_SparseLU;
    const Algo algo;
    const bool hvdc = Algo::SUPPORTS_HVDC_DROOP;
    const bool remote = Algo::SUPPORTS_REMOTE_VOLTAGE_CONTROL;
    const bool mismatch = Algo::FILLS_BUS_MISMATCH;
    CHECK(hvdc == algo.supports_hvdc_droop());
    CHECK(remote == algo.supports_remote_voltage_control());
    CHECK(mismatch == algo.fills_bus_mismatch());
    CHECK(hvdc);
    CHECK(remote);
    CHECK(mismatch);
}

namespace {

// a config whose first values are valid and changed, and whose refactor_every_n (int_params[3])
// is refused: the call throws, and must leave every parameter as it was
template<class Algo>
void check_rejected_config_changes_nothing()
{
    Algo algo;
    const ls2g::AlgoConfig before = algo.get_config();
    ls2g::AlgoConfig cfg = before;
    REQUIRE(cfg.int_params.size() >= 4);
    REQUIRE(cfg.real_params.size() >= 6);
    cfg.real_params[0] = 0.5 * before.real_params[0];  // max_dVa
    cfg.real_params[1] = 0.5 * before.real_params[1];  // max_dVm
    cfg.int_params[2] = before.int_params[2] + 1;      // ls_max_iter
    cfg.int_params[3] = 0;                             // refactor_every_n: refused
    CHECK_THROWS(algo.set_config(cfg));
    const ls2g::AlgoConfig after = algo.get_config();
    CHECK(after.int_params == before.int_params);
    CHECK(after.real_params == before.real_params);
}

}  // namespace

TEST_CASE("a rejected AlgoConfig leaves the algorithm as it was", "[outer_loop][algo_config]")
{
    SECTION("the Newton") { check_rejected_config_changes_nothing<ls2g::NR_SparseLU>(); }
    SECTION("the outer-loop driver around it") { check_rejected_config_changes_nothing<ls2g::NROuter_SparseLU>(); }
}
