// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2op platform.

// PR #360: a batch whose worker fails, while solving a row or while being built.
//
// The result matrix is sized without being zeroed: a worker zeroes each row when it takes
// it. A worker that fails stops taking rows, so the rows nobody took are zeroed by the
// worker that failed (it drains the shared queue), and the batch throws. These tests check
// that every row that was not solved in the failing call reads zero -- not what the
// previous call left in the same storage -- and that a worker failing to be built is an
// exception of the batch, not a std::terminate of the process.
//
// The failures come from a test algorithm wrapping NR_SparseLU, registered by name:
//  - it throws from its (k+1)-th solve after the knobs below are set, so that each worker
//    solves k rows and fails on the next one;
//  - its factory throws when asked to, which is how a worker gets built (make_thread_algo).
// The calls that fill the matrix first converge on every row, and the failing call reuses
// the base case and the storage of the matrix (nothing in between drops the outputs), so
// a row that is not zeroed still holds a converged voltage and the checks see it.

#include <atomic>
#include <memory>
#include <stdexcept>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "AlgorithmRegistry.hpp"
#include "LSGrid.hpp"
#include "Solvers.hpp"
#include "batch_algorithm/BaseBatchSweep.hpp"
#include "slack_helpers.hpp"

using ls2g::ContingencyAnalysis;
using ls2g::CplxVect;
using ls2g::InjectionSweep;
using ls2g::LSGrid;
using ls2g::RealVect;
using ls2g::cplx_type;
using ls2g::real_type;

namespace {

using RealMat = Eigen::Matrix<real_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using CplxMat = Eigen::Matrix<cplx_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

const int NB_BUS = 6;
const int NB_GEN = 2;
const int NB_ROWS = 6;
const char * const ALGO_NAME = "__batch_worker_failure_nr__";

// the knobs, read by every instance of the test algorithm (the workers run on threads)
std::atomic<int> g_epoch{0};             // bumped to restart every instance's count
std::atomic<int> g_solves_allowed{-1};   // < 0: never throw; else throw past that many solves
std::atomic<bool> g_factory_throws{false};

void reset_knobs()
{
    g_solves_allowed = -1;
    g_factory_throws = false;
    ++g_epoch;
}

// each instance throws past g_solves_allowed solves since the knobs were last set
void throw_past(int allowed)
{
    g_solves_allowed = allowed;
    ++g_epoch;
}

class FailingNR : public ls2g::NR_SparseLU {
public:
    bool compute_pf(const ls2g::EigenRefConstCplxSpMat & Ybus,
                    const Eigen::Ref<const CplxVect> & V,
                    const Eigen::Ref<const CplxVect> & Sbus,
                    const Eigen::Ref<const ls2g::IntVect> & slack_ids,
                    const Eigen::Ref<const RealVect> & slack_weights,
                    const Eigen::Ref<const ls2g::IntVect> & pv,
                    const Eigen::Ref<const ls2g::IntVect> & pq,
                    int max_iter, real_type tol) override
    {
        const int epoch = g_epoch;
        if(epoch != epoch_){ epoch_ = epoch; nb_solves_ = 0; }
        const int allowed = g_solves_allowed;
        if(allowed >= 0 && nb_solves_ >= allowed){
            throw std::runtime_error("__batch_worker_failure_nr__: deliberate failure of a row");
        }
        ++nb_solves_;
        return ls2g::NR_SparseLU::compute_pf(Ybus, V, Sbus, slack_ids, slack_weights, pv, pq, max_iter, tol);
    }
private:
    int epoch_ = -1;
    int nb_solves_ = 0;
};

void register_algo()
{
    static const bool registered = []{
        ls2g::AlgorithmRegistry::instance().register_solver(
            ALGO_NAME,
            [] {
                if(g_factory_throws) throw std::runtime_error("__batch_worker_failure_nr__: deliberate failure to build");
                return std::unique_ptr<ls2g::BaseAlgo>(new FailingNR());
            });
        return true;
    }();
    (void) registered;
}

// a 6-bus ring (so that no single line splits it) with two loads, a slack and a PV unit
LSGrid make_grid()
{
    LSGrid g;
    g.set_sn_mva(100.);
    g.set_init_vm_pu(1.0);
    g.init_bus(static_cast<unsigned int>(NB_BUS), 1, RealVect::Constant(NB_BUS, 138.), 0, 0);

    Eigen::VectorXi f(NB_BUS), t(NB_BUS);
    for(int i = 0; i < NB_BUS; ++i){ f(i) = i; t(i) = (i + 1) % NB_BUS; }
    g.init_powerlines(RealVect::Constant(NB_BUS, 0.01), RealVect::Constant(NB_BUS, 0.1),
                      CplxVect::Zero(NB_BUS), f, t);

    RealVect lp(2), lq(2); lp << 40., 30.; lq << 8., 6.;
    Eigen::VectorXi lb(2); lb << 3, NB_BUS - 1;
    g.init_loads(lp, lq, lb);

    RealVect p(NB_GEN), v(NB_GEN), q(NB_GEN), qmin(NB_GEN), qmax(NB_GEN);
    Eigen::VectorXi b(NB_GEN);
    p << 0., 25.;
    v << 1.02, 1.01;
    q << 0., 0.;
    qmin << -1000., -1000.;
    qmax << 1000., 1000.;
    b << 0, 1;
    g.init_generators_full(p, v, q, std::vector<bool>{true, true}, qmin, qmax, b);
    ls2g_test::join_slack_gen(g, 0, 1.);
    return g;
}

CplxVect flat() { return CplxVect::Constant(NB_BUS, cplx_type(1., 0.)); }

bool row_is_zero(const CplxMat & V, Eigen::Index row)
{
    return (V.row(row).array() == cplx_type(0., 0.)).all();
}

// every row of the matrix holds a solved voltage
void require_all_rows_solved(const CplxMat & V)
{
    REQUIRE(V.rows() == NB_ROWS);
    for(Eigen::Index r = 0; r < V.rows(); ++r) REQUIRE_FALSE(row_is_zero(V, r));
}

// Each worker t solves row t (its first row is its own, not drawn from the queue), then
// fails on the next row it takes: rows [0, nb_thread) are solved, every other row was
// either taken by a worker that then failed on it, or drained by one: it reads zero. With
// more than twice as many rows as workers, some rows are only ever drained, which is the
// path these tests are about (a taken row is zeroed when it is taken).
void require_only_first_rows(const CplxMat & V, int nb_thread)
{
    REQUIRE(V.rows() == NB_ROWS);
    for(Eigen::Index r = 0; r < V.rows(); ++r){
        if(r < nb_thread) REQUIRE_FALSE(row_is_zero(V, r));
        else REQUIRE(row_is_zero(V, r));
    }
}

void require_all_rows_zero(const CplxMat & V)
{
    REQUIRE(V.rows() == NB_ROWS);
    for(Eigen::Index r = 0; r < V.rows(); ++r) REQUIRE(row_is_zero(V, r));
}

void set_injections(InjectionSweep & sweep)
{
    RealMat gen_p(NB_ROWS, NB_GEN), sgen_p(NB_ROWS, 0), load_p(NB_ROWS, 2), load_q(NB_ROWS, 2);
    for(int i = 0; i < NB_ROWS; ++i){
        const real_type s = 1. + 0.05 * i;
        gen_p(i, 0) = 0.;  gen_p(i, 1) = 25. * s;
        load_p(i, 0) = 40. * s;  load_p(i, 1) = 30. * s;
        load_q(i, 0) = 8. * s;   load_q(i, 1) = 6. * s;
    }
    sweep.modify_gen_p(gen_p);
    sweep.modify_sgen_p(sgen_p);
    sweep.modify_load_p(load_p);
    sweep.modify_load_q(load_q);
}

}  // namespace


TEST_CASE("a contingency analysis whose rows throw leaves the rows it did not solve at zero",
          "[batch][thread_queue][exception_safety]")
{
    register_algo();
    for(int nb_thread : {1, 2}){
        for(bool hdg : {false, true}){
            DYNAMIC_SECTION("nb_thread " << nb_thread << ", handle_disconnected_grid " << hdg){
                reset_knobs();
                LSGrid grid = make_grid();
                ContingencyAnalysis ca(grid);
                ca.change_algorithm(std::string(ALGO_NAME));
                ca.set_handle_disconnected_grid(hdg);   // the masked row loop, or the plain one
                ca.set_nb_thread(nb_thread);
                for(int l = 0; l < NB_ROWS; ++l) ca.add_n1(l);

                ca.compute(flat(), 30, 1e-8);
                require_all_rows_solved(ca.get_voltages());

                // every algorithm solves one row, then throws
                throw_past(1);
                REQUIRE_THROWS_AS(ca.compute(flat(), 30, 1e-8), std::runtime_error);
                REQUIRE(ca.base_case_was_reused());   // the member algorithm solved nothing
                require_only_first_rows(ca.get_voltages(), nb_thread);
            }
        }
    }
}

TEST_CASE("a contingency analysis whose workers cannot be built throws with every row at zero",
          "[batch][thread_queue][exception_safety]")
{
    register_algo();
    for(bool hdg : {false, true}){
        DYNAMIC_SECTION("handle_disconnected_grid " << hdg){
            reset_knobs();
            LSGrid grid = make_grid();
            ContingencyAnalysis ca(grid);
            ca.change_algorithm(std::string(ALGO_NAME));
            ca.set_handle_disconnected_grid(hdg);
            ca.set_nb_thread(2);
            for(int l = 0; l < NB_ROWS; ++l) ca.add_n1(l);
            ca.compute(flat(), 30, 1e-8);
            require_all_rows_solved(ca.get_voltages());

            // a failing row drops the workers (a worker that threw is left mid-row), and
            // leaves its own and the first rows solved
            throw_past(1);
            REQUIRE_THROWS_AS(ca.compute(flat(), 30, 1e-8), std::runtime_error);
            require_only_first_rows(ca.get_voltages(), 2);

            // ... so the next call builds them again: none can be
            reset_knobs();
            g_factory_throws = true;
            REQUIRE_THROWS_AS(ca.compute(flat(), 30, 1e-8), std::runtime_error);
            REQUIRE(ca.base_case_was_reused());
            REQUIRE_FALSE(ca.thread_algos_were_reused());
            require_all_rows_zero(ca.get_voltages());
            reset_knobs();
        }
    }
}

TEST_CASE("an injection sweep whose rows throw leaves the rows it did not solve at zero",
          "[batch][thread_queue][exception_safety]")
{
    register_algo();
    for(int nb_thread : {1, 2}){
        DYNAMIC_SECTION("nb_thread " << nb_thread){
            reset_knobs();
            LSGrid grid = make_grid();
            InjectionSweep sweep(grid);
            sweep.change_algorithm(std::string(ALGO_NAME));
            sweep.set_nb_thread(nb_thread);
            set_injections(sweep);
            sweep.compute(flat(), 30, 1e-8);
            REQUIRE(sweep.get_status() == 1);
            require_all_rows_solved(sweep.get_voltages());

            throw_past(1);
            REQUIRE_THROWS_AS(sweep.compute(flat(), 30, 1e-8), std::runtime_error);
            REQUIRE(sweep.base_case_was_reused());
            require_only_first_rows(sweep.get_voltages(), nb_thread);
        }
    }
}

TEST_CASE("an injection sweep whose workers cannot be built throws instead of terminating",
          "[batch][thread_queue][exception_safety]")
{
    // A worker is built on its own thread: an exception escaping there is a std::terminate
    // of the whole process, and one escaping on the calling thread, with the other threads
    // still joinable, too. The batch must catch it, as the contingency one does, and throw.
    register_algo();
    reset_knobs();
    LSGrid grid = make_grid();
    InjectionSweep sweep(grid);
    sweep.change_algorithm(std::string(ALGO_NAME));
    sweep.set_nb_thread(2);
    set_injections(sweep);
    sweep.compute(flat(), 30, 1e-8);
    require_all_rows_solved(sweep.get_voltages());

    throw_past(1);
    REQUIRE_THROWS_AS(sweep.compute(flat(), 30, 1e-8), std::runtime_error);
    require_only_first_rows(sweep.get_voltages(), 2);

    reset_knobs();
    g_factory_throws = true;
    REQUIRE_THROWS_AS(sweep.compute(flat(), 30, 1e-8), std::runtime_error);
    REQUIRE(sweep.base_case_was_reused());
    REQUIRE_FALSE(sweep.thread_algos_were_reused());
    require_all_rows_zero(sweep.get_voltages());
    reset_knobs();
}
