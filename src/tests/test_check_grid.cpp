// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// Tests for LSGrid::check_grid() (the whole-grid consistency validator) and for
// the solver-output sanity check at the algorithm->grid seam. Everything is
// driven from C++, no python / grid2op / external grid file.
//
// The concern: release wheels are built -O3 -DNDEBUG, so an out-of-range index
// (bus / substation / topology-vector) restored from a well-formed but poisoned
// pickle or binary file would cause an out-of-bounds read/write on the next
// powerflow rather than a clean error. check_grid() (called at the end of
// set_state) must turn every such case into a std::out_of_range / runtime_error.
// These cases also run under valgrind in the cpp_unit_tests workflow, which is
// what proves no out-of-bounds access happens on the poisoned inputs.

#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "LSGrid.hpp"
#include "AlgorithmRegistry.hpp"
#include "AlgorithmTypeNames.hpp"  // name_to_algo_type
#include "powerflow_algorithm/BaseAlgo.hpp"
#include "slack_helpers.hpp"

using ls2g::LSGrid;
using ls2g::CplxVect;
using ls2g::RealVect;
using ls2g::IntVect;
using ls2g::cplx_type;
using ls2g::real_type;

namespace {

// Three 138 kV buses (3 substations, 1 busbar each), two lines 0-1 and 1-2,
// one 50 MW / 10 MVar load at bus 2 and one slack generator (1.02 pu) at bus 0.
// A valid, internally-consistent grid: check_grid() must accept it.
LSGrid make_valid_grid()
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);

    RealVect bus_vn_kv(3);
    bus_vn_kv << 138., 138., 138.;
    grid.init_bus(3, 1, bus_vn_kv, 0, 0);

    RealVect branch_r(2), branch_x(2);
    branch_r << 0.01, 0.01;
    branch_x << 0.1, 0.1;
    const CplxVect branch_h = CplxVect::Zero(2);
    Eigen::VectorXi from_id(2), to_id(2);
    from_id << 0, 1;
    to_id << 1, 2;
    grid.init_powerlines(branch_r, branch_x, branch_h, from_id, to_id);

    RealVect load_p(1), load_q(1);
    load_p << 50.;
    load_q << 10.;
    Eigen::VectorXi load_bus(1);
    load_bus << 2;
    grid.init_loads(load_p, load_q, load_bus);

    RealVect gen_p(1), gen_v(1), gen_min_q(1), gen_max_q(1);
    gen_p << 0.;
    gen_v << 1.02;
    gen_min_q << -1000.;
    gen_max_q << 1000.;
    Eigen::VectorXi gen_bus(1);
    gen_bus << 0;
    grid.init_generators(gen_p, gen_v, gen_min_q, gen_max_q, gen_bus);
    ls2g_test::join_slack_gen(grid, 0, 1.);
    return grid;
}

CplxVect flat_start(const LSGrid & grid)
{
    return CplxVect::Constant(static_cast<int>(grid.total_bus()), cplx_type(1., 0.));
}

// --- accessors into the (deeply nested) StateRes tuple -----------------------
// LOAD_ID -> LoadContainer::StateRes = tuple<OneSideContainer_PQ::StateRes>
//         -> [0] OneSideContainer_PQ::StateRes = tuple<OSC::StateRes, p_mw, q_mvar>
//         -> [0] OneSideContainer::StateRes    = tuple<names, bus_id, status,
//                                                       has_subid, subid,
//                                                       has_topo, pos_topo_vect>
std::vector<int>& load_bus_id(LSGrid::StateRes & st)
{
    return std::get<1>(std::get<0>(std::get<0>(std::get<LSGrid::LOAD_ID>(st))));
}
// GEN_ID -> GeneratorContainer::StateRes, indexed by GeneratorContainer::StateResIdx
std::vector<real_type>& gen_slack_weight(LSGrid::StateRes & st)
{
    return std::get<ls2g::GeneratorContainer::StateResIdx::SLACK_WEIGHT>(std::get<LSGrid::GEN_ID>(st));
}
// AC_ALGO_CONFIG_ID -> tuple<int_params, real_params> (an AlgoConfig)
// int_params  = {scaling_policy, refactor_policy, ls_max_iter, refactor_every_n, constrained_ordering}
// real_params = {max_dVa, max_dVm, ls_c, ls_rho, iw_mu_min, iw_mu_max}
std::vector<int>& ac_algo_int_params(LSGrid::StateRes & st)
{
    return std::get<0>(std::get<LSGrid::AC_ALGO_CONFIG_ID>(st));
}
std::vector<double>& ac_algo_real_params(LSGrid::StateRes & st)
{
    return std::get<1>(std::get<LSGrid::AC_ALGO_CONFIG_ID>(st));
}
std::vector<int>& gen_regulated_type(LSGrid::StateRes & st)
{
    return std::get<ls2g::GeneratorContainer::StateResIdx::REGULATED_TYPE>(std::get<LSGrid::GEN_ID>(st));
}
std::vector<int>& gen_regulated_id(LSGrid::StateRes & st)
{
    return std::get<ls2g::GeneratorContainer::StateResIdx::REGULATED_ID>(std::get<LSGrid::GEN_ID>(st));
}
// SUBSTATION_ID -> SubstationContainer::StateRes = tuple<[0] n_sub,
//   [1] nmax_busbar_per_sub, [2] sub_vn_kv, [3] bus_vn_kv, [4] sub_names,
//   [5] bus_vmin_kv, [6] bus_vmax_kv>
// (there is no bus-status slot: which buses are in the solved system is counted
//  from the elements, whose own status IS serialized -- see BINARY_FORMAT_VERSION 6)
int& sub_n_sub(LSGrid::StateRes & st)
{
    return std::get<0>(std::get<LSGrid::SUBSTATION_ID>(st));
}
int& sub_nmax_busbar(LSGrid::StateRes & st)
{
    return std::get<1>(std::get<LSGrid::SUBSTATION_ID>(st));
}
std::vector<real_type>& sub_sub_vn_kv(LSGrid::StateRes & st)
{
    return std::get<2>(std::get<LSGrid::SUBSTATION_ID>(st));
}
std::vector<real_type>& sub_bus_vn_kv(LSGrid::StateRes & st)
{
    return std::get<3>(std::get<LSGrid::SUBSTATION_ID>(st));
}
std::vector<std::string>& sub_names(LSGrid::StateRes & st)
{
    return std::get<4>(std::get<LSGrid::SUBSTATION_ID>(st));
}
std::vector<real_type>& sub_bus_vmin_kv(LSGrid::StateRes & st)
{
    return std::get<5>(std::get<LSGrid::SUBSTATION_ID>(st));
}
std::vector<real_type>& sub_bus_vmax_kv(LSGrid::StateRes & st)
{
    return std::get<6>(std::get<LSGrid::SUBSTATION_ID>(st));
}
std::vector<int>& ls_to_orig(LSGrid::StateRes & st)
{
    return std::get<LSGrid::LS_TO_ORIG_ID>(st);
}
std::vector<std::string>& init_kwargs_keys(LSGrid::StateRes & st)
{
    return std::get<LSGrid::INIT_KWARGS_KEYS_ID>(st);
}
std::vector<std::string>& init_kwargs_values(LSGrid::StateRes & st)
{
    return std::get<LSGrid::INIT_KWARGS_VALUES_ID>(st);
}
std::vector<int>& bus_fusion_rep(LSGrid::StateRes & st)
{
    return std::get<LSGrid::BUS_FUSION_REP_ID>(st);
}

// A well-behaved AC solver (returns the input voltages, claims convergence).
// Registered under a non-built-in name it stands in for a plugin solver, whose
// AlgorithmType is the catch-all AlgorithmType::Custom.
class PluginLikeAlgo : public ls2g::BaseAlgo {
public:
    PluginLikeAlgo() : ls2g::BaseAlgo(/*is_ac=*/true) {}
    bool compute_pf(const ls2g::EigenRefConstCplxSpMat & /*Ybus*/,
                    const Eigen::Ref<const CplxVect> & V,
                    const Eigen::Ref<const CplxVect> & /*Sbus*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*slack_ids*/,
                    const Eigen::Ref<const RealVect> & /*slack_weights*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pv*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pq*/,
                    int /*max_iter*/, real_type /*tol*/) override
    {
        V_ = V;
        Va_ = V.array().arg();
        Vm_ = V.array().abs();
        n_ = static_cast<int>(V.size());
        nr_iter_ = 1;
        err_ = ls2g::ErrorType::NoError;
        return true;
    }
};

// The DC counterpart of PluginLikeAlgo: IS_AC == false, so LSGrid routes it to
// the DC slot (see LSGrid::change_algorithm, which dispatches on IS_AC).
class DcPluginLikeAlgo : public ls2g::BaseAlgo {
public:
    DcPluginLikeAlgo() : ls2g::BaseAlgo(/*is_ac=*/false) {}
    bool compute_pf_dc(const ls2g::EigenRefConstRealSpMat & /*Bbus*/,
                       const Eigen::Ref<const CplxVect> & V,
                       const Eigen::Ref<const RealVect> & /*Pbus*/,
                       const Eigen::Ref<const ls2g::IntVect> & /*slack_ids*/,
                       const Eigen::Ref<const RealVect> & /*slack_weights*/,
                       const Eigen::Ref<const ls2g::IntVect> & /*pv*/,
                       const Eigen::Ref<const ls2g::IntVect> & /*pq*/) override
    {
        V_ = V;
        Va_ = V.array().arg();
        Vm_ = V.array().abs();
        n_ = static_cast<int>(V.size());
        nr_iter_ = 1;
        err_ = ls2g::ErrorType::NoError;
        return true;
    }
};

// A BaseAlgo that claims convergence but returns V/Va/Vm one entry too long.
class WrongSizeAlgo : public ls2g::BaseAlgo {
public:
    WrongSizeAlgo() : ls2g::BaseAlgo(/*is_ac=*/true) {}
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

// A BaseAlgo that claims convergence but injects a NaN into the result.
class NaNAlgo : public ls2g::BaseAlgo {
public:
    NaNAlgo() : ls2g::BaseAlgo(/*is_ac=*/true) {}
    bool compute_pf(const ls2g::EigenRefConstCplxSpMat & /*Ybus*/,
                    const Eigen::Ref<const CplxVect> & V,
                    const Eigen::Ref<const CplxVect> & /*Sbus*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*slack_ids*/,
                    const Eigen::Ref<const RealVect> & /*slack_weights*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pv*/,
                    const Eigen::Ref<const ls2g::IntVect> & /*pq*/,
                    int /*max_iter*/, real_type /*tol*/) override
    {
        V_ = V;
        if (V_.size() > 0) V_(0) = cplx_type(std::numeric_limits<real_type>::quiet_NaN(), 0.);
        Va_ = V_.array().arg();
        Vm_ = V_.array().abs();
        n_ = static_cast<int>(V_.size());
        nr_iter_ = 1;
        err_ = ls2g::ErrorType::NoError;  // wrongly claims success
        return true;
    }
};


} // namespace

TEST_CASE("check_grid accepts a valid grid and its state round-trip", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    CHECK_NOTHROW(grid.check_grid());

    LSGrid::StateRes st = grid.get_state();
    LSGrid restored;
    CHECK_NOTHROW(restored.set_state(st));  // set_state runs check_grid internally
}

TEST_CASE("check_grid rejects an out-of-range bus id on load (set_state)", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    REQUIRE(load_bus_id(st).size() == 1);
    load_bus_id(st)[0] = 9999;  // >> nb_bus (3)

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::out_of_range);
}

TEST_CASE("check_grid rejects a negative (non-sentinel) bus id", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    load_bus_id(st)[0] = -5;  // -1 would mean "disconnected"; -5 is invalid

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::out_of_range);
}

TEST_CASE("check_grid rejects a connected element sitting on the -1 (disconnected) bus", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    load_bus_id(st)[0] = -1;  // sentinel, but the load's status stays connected

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("check_grid rejects a negative slack weight, not a zero one", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    REQUIRE(gen_slack_weight(st).size() == 1);
    // gen 0 is the (only) slack: with a weight of 0 it takes no share, a valid input
    gen_slack_weight(st)[0] = 0.;
    LSGrid restored;
    CHECK_NOTHROW(restored.set_state(st));

    gen_slack_weight(st)[0] = -1.;
    LSGrid restored_neg;
    CHECK_THROWS_AS(restored_neg.set_state(st), std::runtime_error);
}

TEST_CASE("check_grid rejects a regulated element that does not exist", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    const LSGrid::StateRes good = grid.get_state();
    const int load = static_cast<int>(ls2g::TerminalKind::LOAD);
    {
        LSGrid::StateRes st = good;
        gen_regulated_type(st)[0] = load;
        gen_regulated_id(st)[0] = 0;
        LSGrid restored;
        CHECK_NOTHROW(restored.set_state(st));
    }
    for(const int bad_id : {-1, 9999}){  // no such load
        LSGrid::StateRes st = good;
        gen_regulated_type(st)[0] = load;
        gen_regulated_id(st)[0] = bad_id;
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::out_of_range);
    }
    for(const int bad_type : {-1, 15, 1000000}){  // no such TerminalKind
        LSGrid::StateRes st = good;
        gen_regulated_type(st)[0] = bad_type;
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
    }
    {
        // a generator always regulates something, even while its regulator is off
        LSGrid::StateRes st = good;
        gen_regulated_type(st)[0] = static_cast<int>(ls2g::TerminalKind::NONE);
        LSGrid restored;
        CHECK_THROWS(restored.set_state(st));
    }
    {
        // one vector shorter than the other
        LSGrid::StateRes st = good;
        gen_regulated_id(st).pop_back();
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
    }
}

TEST_CASE("check_grid accepts a valid pos_topo_vect permutation", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    // only the load and the generator carry a pos_topo_vect here: {0, 1} is a
    // valid permutation of [0, 2).
    IntVect load_pos(1); load_pos << 0;
    IntVect gen_pos(1);  gen_pos  << 1;
    grid.set_load_pos_topo_vect(load_pos);
    grid.set_gen_pos_topo_vect(gen_pos);
    CHECK_NOTHROW(grid.check_grid());
}

TEST_CASE("check_grid rejects a duplicated pos_topo_vect entry", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    IntVect load_pos(1); load_pos << 0;
    IntVect gen_pos(1);  gen_pos  << 0;  // collides with the load's slot
    grid.set_load_pos_topo_vect(load_pos);
    grid.set_gen_pos_topo_vect(gen_pos);
    CHECK_THROWS_AS(grid.check_grid(), std::runtime_error);
}

TEST_CASE("check_grid rejects an out-of-range pos_topo_vect entry", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    IntVect load_pos(1); load_pos << 0;
    IntVect gen_pos(1);  gen_pos  << 7;  // only 2 topo slots exist -> out of range
    grid.set_load_pos_topo_vect(load_pos);
    grid.set_gen_pos_topo_vect(gen_pos);
    CHECK_THROWS_AS(grid.check_grid(), std::out_of_range);
}

TEST_CASE("set_pos_topo_vect rejects a negative position immediately", "[check_grid]")
{
    // the upper bound (dim_topo) needs every topology-participating container's
    // element count, not available inside a single container's setter -- but a
    // negative position is never valid regardless of dim_topo, so the setter
    // itself now rejects it right away, rather than only at the point of use
    // inside update_topo().
    LSGrid grid = make_valid_grid();
    IntVect bad(1); bad << -1;
    CHECK_THROWS_AS(grid.set_load_pos_topo_vect(bad), std::out_of_range);
}

TEST_CASE("set_subid rejects a negative substation id immediately", "[check_grid]")
{
    // same reasoning as set_pos_topo_vect above: n_sub is owned by
    // SubstationContainer, not available here, but negative is never valid.
    LSGrid grid = make_valid_grid();
    IntVect bad(1); bad << -1;
    CHECK_THROWS_AS(grid.set_load_to_subid(bad), std::out_of_range);
}

// --- the substation container: the ROOT of the grid's index space ------------
// nb_bus() (= bus_vn_kv_.size()) is the bound every element's bus id is checked
// against, it sizes the per-bus element counts those same ids index, and n_sub_ is
// both the substation-id bound and a modulo divisor (sub_id_of_bus). Nothing
// re-derives them from one another, so a state in which they disagree turns a
// *validated* bus id into an out-of-bounds access. These must be rejected by
// set_state()/check_grid(), never reach a powerflow.
//
// There used to be a case here poisoning a serialized bus-status vector to be
// shorter than the bus count. It is gone with the field: the counts are sized from
// bus_vn_kv_ at restore time and counted from the elements, so a file cannot state
// a length for them at all. That is the stronger version of the same guarantee --
// see "a restored grid counts its own buses" in test_bus_element_count.cpp.

TEST_CASE("check_grid rejects a bus count that disagrees with n_sub * nmax_busbar", "[check_grid][substation]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    sub_nmax_busbar(st) = 1000;  // 3 * 1000 buses claimed, 3 actually stored

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("check_grid rejects a zero substation count (modulo divisor)", "[check_grid][substation]")
{
    // sub_id_of_bus() does `gridmodel_bus_id % n_sub_`: n_sub_ == 0 is an integer
    // division by zero (SIGFPE), the same class of bug as refactor_every_n == 0.
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    sub_n_sub(st) = 0;

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("check_grid rejects an n_sub * nmax_busbar product that overflows", "[check_grid][substation]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    sub_n_sub(st) = 100000;
    sub_nmax_busbar(st) = 100000;  // 10^10 does not fit in the int n_bus_max_

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("check_grid rejects a partially-filled substation names vector", "[check_grid][substation]")
{
    LSGrid grid = make_valid_grid();
    grid.set_substation_names({"a", "b", "c"});
    LSGrid::StateRes st = grid.get_state();
    REQUIRE(sub_names(st).size() == 3);
    sub_names(st).resize(2);  // names are optional, but all-or-nothing

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("check_grid rejects a sub_vn_kv that does not match n_sub", "[check_grid][substation]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    sub_sub_vn_kv(st).resize(1);

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("busbars of one substation must share their nominal voltage", "[check_grid][substation]")
{
    // A gridmodel bus id is `sub_id + (local_bus_id - 1) * n_sub`, and LocalBusId
    // runs 1..nmax_busbar_per_sub. The original check looped local ids
    // [1, nmax_busbar_per_sub), so it compared the reference bus with ITSELF and
    // stopped one busbar short -- with the usual nmax == 2 it checked nothing at
    // all, and the invariant was silently unenforced on every path.
    ls2g::SubstationContainer substations;
    // 2 substations x 3 busbars: sub 0 owns bus ids 0, 2, 4 ; sub 1 owns 1, 3, 5.
    RealVect bad(6);
    bad << 100., 200., 100., 200., 999., 200.;  // sub 0's LAST busbar disagrees
    CHECK_THROWS_AS(substations.init_bus(2, 3, bad), std::runtime_error);

    // the nmax == 2 case, which the old loop could not catch at all
    ls2g::SubstationContainer two_busbars;
    RealVect bad2(4);
    bad2 << 100., 200., 999., 200.;  // sub 0: busbar 1 = 100, busbar 2 = 999
    CHECK_THROWS_AS(two_busbars.init_bus(2, 2, bad2), std::runtime_error);

    // a uniform grid is still accepted (stride is n_sub, not nmax_busbar_per_sub)
    ls2g::SubstationContainer ok;
    RealVect good(6);
    good << 225., 400., 225., 400., 225., 400.;
    CHECK_NOTHROW(ok.init_bus(2, 3, good));
    CHECK_NOTHROW(ok.check_valid());
}

TEST_CASE("check_grid rejects non-uniform busbar voltages restored from a state", "[check_grid][substation]")
{
    // set_state() bypasses init_bus() entirely, so this invariant has to be
    // re-checked on load -- a crafted pickle / binary file could always carry it.
    LSGrid grid = make_valid_grid();  // 3 substations, 1 busbar each
    LSGrid::StateRes st = grid.get_state();
    sub_n_sub(st) = 1;
    sub_nmax_busbar(st) = 3;               // 1 substation x 3 busbars = 3 buses
    sub_bus_vn_kv(st) = {138., 138., 400.};  // its third busbar disagrees

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("check_grid rejects a sub_vn_kv that contradicts bus_vn_kv", "[check_grid][substation]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    // sub_vn_kv is optional, but when present it must be the common nominal
    // voltage of each substation's busbars (== bus_vn_kv on the first n_sub ids).
    sub_sub_vn_kv(st) = {138., 400., 138.};  // substation 1 contradicts its bus

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);

    // the consistent value is accepted
    LSGrid::StateRes ok = grid.get_state();
    sub_sub_vn_kv(ok) = {138., 138., 138.};
    LSGrid restored_ok;
    CHECK_NOTHROW(restored_ok.set_state(ok));
}

TEST_CASE("check_grid rejects vmin/vmax with mismatched presence", "[check_grid][substation]")
{
    // bus_vmin_kv_ and bus_vmax_kv_ are each individually optional (empty OR one
    // entry per bus), but they are consumed *together*:
    // ContingencyAnalysis::check_bus_voltage_violations loops to vmin.size() and
    // then reads vmax(grid_id). One present while the other is empty passes each
    // per-field length check yet makes that loop read past the end of the empty
    // vector (out-of-bounds read on release wheels). check_grid must reject it.
    LSGrid grid = make_valid_grid();  // 3 buses

    // vmin full, vmax empty -> rejected
    LSGrid::StateRes only_min = grid.get_state();
    sub_bus_vmin_kv(only_min) = {90., 90., 90.};
    sub_bus_vmax_kv(only_min) = {};
    LSGrid r1;
    CHECK_THROWS_AS(r1.set_state(only_min), std::runtime_error);

    // vmax full, vmin empty -> rejected
    LSGrid::StateRes only_max = grid.get_state();
    sub_bus_vmin_kv(only_max) = {};
    sub_bus_vmax_kv(only_max) = {160., 160., 160.};
    LSGrid r2;
    CHECK_THROWS_AS(r2.set_state(only_max), std::runtime_error);

    // both present -> accepted
    LSGrid::StateRes both = grid.get_state();
    sub_bus_vmin_kv(both) = {90., 90., 90.};
    sub_bus_vmax_kv(both) = {160., 160., 160.};
    LSGrid r3;
    CHECK_NOTHROW(r3.set_state(both));

    // both empty (the common case, e.g. pandapower-origin grids) -> accepted
    LSGrid::StateRes neither = grid.get_state();
    sub_bus_vmin_kv(neither) = {};
    sub_bus_vmax_kv(neither) = {};
    LSGrid r4;
    CHECK_NOTHROW(r4.set_state(neither));
}

TEST_CASE("init_sub is safe on the live construction path", "[check_grid][substation]")
{
    // sub_vn_kv_ is only sized by the two-argument constructor, which nothing uses:
    // the live path is the default constructor + init_bus(), which leaves it EMPTY.
    // init_sub() wrote n_sub_ doubles into it with an unchecked operator[], ie an
    // out-of-bounds heap write. It must size its destinations instead.
    ls2g::SubstationContainer substations;
    RealVect bus_vn_kv(6);
    bus_vn_kv << 90., 90., 90., 90., 90., 90.;
    substations.init_bus(3, 2, bus_vn_kv);
    REQUIRE(substations.nb_bus() == 6);

    RealVect sub_vn_kv(3);
    sub_vn_kv << 225., 400., 63.;
    REQUIRE_NOTHROW(substations.init_sub(sub_vn_kv));
    // every busbar of a substation inherits that substation's nominal voltage
    // (bus id == sub_id + (busbar - 1) * n_sub)
    CHECK(substations.get_bus_vn_kv()(0) == 225.);
    CHECK(substations.get_bus_vn_kv()(1) == 400.);
    CHECK(substations.get_bus_vn_kv()(2) == 63.);
    CHECK(substations.get_bus_vn_kv()(3) == 225.);
    CHECK(substations.get_bus_vn_kv()(5) == 63.);
    CHECK_NOTHROW(substations.check_valid());

    // a wrong-sized input is still refused
    RealVect too_short(2);
    too_short << 225., 400.;
    CHECK_THROWS(substations.init_sub(too_short));

    // and it refuses to run at all before the substations are declared
    ls2g::SubstationContainer fresh;
    CHECK_THROWS_AS(fresh.init_sub(sub_vn_kv), std::runtime_error);
}

TEST_CASE("substation info is readable on a grid with no substation names", "[check_grid][substation]")
{
    // sub_names_ is OPTIONAL (the pandapower / matpower / powermodels loaders never
    // set it), and SubstationInfo used to read sub_names_[id] unconditionally --
    // an out-of-bounds read of a std::string on any such grid, no poisoned input
    // needed at all.
    LSGrid grid = make_valid_grid();
    REQUIRE(grid.get_substation_names().empty());
    const auto & substations = grid.get_substations();
    for (int sub_id = 0; sub_id < 3; ++sub_id) {
        ls2g::SubstationInfo info(substations, sub_id);
        CHECK(info.id == sub_id);
        CHECK(info.name.empty());
        CHECK(info.vn_kv == 138.);
    }
}

// --- the bus-id mapping vectors ----------------------------------------------

TEST_CASE("a negative (non-sentinel) _ls_to_orig entry is rejected, not indexed", "[check_grid]")
{
    // set_ls_to_orig_internal sizes _orig_to_ls from lpNorm<Infinity>() (the max
    // ABSOLUTE value) and then writes at _orig_to_ls[el]: an entry of -5 sizes the
    // vector from 5 and writes at index -5 -- an out-of-bounds heap write.
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    ls_to_orig(st) = {-5, 1, 2};

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::out_of_range);
}

TEST_CASE("an absurdly large _ls_to_orig entry is rejected, not allocated for", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    ls_to_orig(st) = {std::numeric_limits<int>::max(), 1, 2};

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::out_of_range);
}

TEST_CASE("a valid _ls_to_orig still round-trips", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    ls_to_orig(st) = {2, 0, 1};

    LSGrid restored;
    REQUIRE_NOTHROW(restored.set_state(st));
    const IntVect & back = restored.get_ls_to_orig();
    REQUIRE(back.size() == 3);
    CHECK(back(0) == 2);
    CHECK(back(1) == 0);
    CHECK(back(2) == 1);
}

TEST_CASE("_orig_to_ls and _ls_to_orig really are inverses of each other", "[check_grid]")
{
    // orig bus 0 has no lightsim counterpart; orig 1 -> ls 2, orig 2 -> ls 0,
    // orig 3 -> ls 1. The inverse must therefore be ls 0 -> 2, ls 1 -> 3, ls 2 -> 1.
    LSGrid grid = make_valid_grid();
    IntVect orig_to_ls(4);
    orig_to_ls << -1, 2, 0, 1;
    REQUIRE_NOTHROW(grid.set_orig_to_ls(orig_to_ls));
    const IntVect & back = grid.get_ls_to_orig();
    REQUIRE(back.size() == 3);
    CHECK(back(0) == 2);
    CHECK(back(1) == 3);
    CHECK(back(2) == 1);
}

TEST_CASE("an out-of-range _orig_to_ls entry is rejected, not indexed", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    IntVect orig_to_ls(3);
    orig_to_ls << 0, 1, 99;  // 99 is used to index a 3-slot _ls_to_orig
    CHECK_THROWS_AS(grid.set_orig_to_ls(orig_to_ls), std::out_of_range);
}

TEST_CASE("an out-of-range _bus_fusion_rep entry is rejected", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    bus_fusion_rep(st) = {0, 1, 9999};

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::out_of_range);
}

// --- the serialized _init_kwargs map -----------------------------------------

TEST_CASE("_init_kwargs with more keys than values is rejected, not over-read", "[check_grid]")
{
    // the map is serialized as two parallel vectors whose lengths are stored
    // independently: set_state used to walk the keys and index the values with the
    // same counter, ie construct std::strings from whatever lay past the end.
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    init_kwargs_keys(st) = {"a", "b", "c"};
    init_kwargs_values(st) = {"1"};

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("a consistent _init_kwargs still round-trips", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    init_kwargs_keys(st) = {"sort_index", "buses_for_sub"};
    init_kwargs_values(st) = {"True", "False"};

    LSGrid restored;
    REQUIRE_NOTHROW(restored.set_state(st));
    const auto & kwargs = restored.get_init_kwargs();
    REQUIRE(kwargs.size() == 2);
    CHECK(kwargs.at("sort_index") == "True");
    CHECK(kwargs.at("buses_for_sub") == "False");
}

// --- caller-supplied arrays indexed by position / by element id --------------

TEST_CASE("update_topo rejects arrays that are not dim_topo long", "[check_grid]")
{
    // each container does has_changed(pos_topo_vect_(el_id)) with an unchecked
    // Eigen operator(): the positions are validated, the caller's array length was
    // not, so a short array was simply read past its end.
    LSGrid grid = make_valid_grid();
    IntVect load_pos(1); load_pos << 0;
    IntVect gen_pos(1);  gen_pos  << 1;
    IntVect line_pos1(2); line_pos1 << 2, 3;
    IntVect line_pos2(2); line_pos2 << 4, 5;
    grid.set_load_pos_topo_vect(load_pos);
    grid.set_gen_pos_topo_vect(gen_pos);
    grid.set_line_pos1_topo_vect(line_pos1);
    grid.set_line_pos2_topo_vect(line_pos2);
    REQUIRE_NOTHROW(grid.check_grid());  // 6 topo slots, a valid permutation

    Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> too_short_flags(2);
    too_short_flags << false, false;
    Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> too_short_vals(2);
    too_short_vals << 1, 1;
    CHECK_THROWS_AS(grid.update_topo(too_short_flags, too_short_vals), std::runtime_error);

    // the correctly-sized, no-op call must still work
    Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> flags(6);
    flags << false, false, false, false, false, false;
    Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> vals(6);
    vals << 1, 1, 1, 1, 1, 1;
    CHECK_NOTHROW(grid.update_topo(flags, vals));
}

TEST_CASE("update_topo rejects an out-of-range subid, without check_grid ever running", "[check_grid]")
{
    // subid feeds SubstationContainer::local_to_gridmodel's unchecked arithmetic
    // (sub_id + (busbar - 1) * n_sub) to resolve the target bus: an out-of-range
    // (but small enough) subid can land BY COINCIDENCE on another substation's
    // legitimate bus id, silently reconnecting the element to the WRONG bus instead
    // of raising. set_subid() only rejects a negative id (no access to n_sub here);
    // update_topo() must enforce the full range where that context IS available --
    // and must do so even when check_grid() (which also catches this) was never
    // called, exactly like the pos_topo_vect case above.
    LSGrid grid = make_valid_grid();  // n_sub == 3
    IntVect load_pos(1); load_pos << 0;
    IntVect gen_pos(1);  gen_pos  << 1;
    grid.set_load_pos_topo_vect(load_pos);
    grid.set_gen_pos_topo_vect(gen_pos);
    IntVect bad_subid(1); bad_subid << 99;  // non-negative, so the setter accepts it
    grid.set_load_to_subid(bad_subid);

    // dim_topo counts every topology-participating container structurally (nb loads
    // + nb gens + nb storages + 2*nb lines + 2*nb trafos), not just the ones whose
    // pos_topo_vect was actually set -- make_valid_grid()'s 2 powerlines make it 6,
    // even though only the load (position 0) is exercised here.
    Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> flags(6);
    flags << true, false, false, false, false, false;  // reconnect the load only
    Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> vals(6);
    vals << 1, 1, 1, 1, 1, 1;
    CHECK_THROWS_AS(grid.update_topo(flags, vals), std::out_of_range);
}

TEST_CASE("update_topo rejects reconnecting an element whose subid was never set", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    IntVect load_pos(1); load_pos << 0;
    IntVect gen_pos(1);  gen_pos  << 1;
    grid.set_load_pos_topo_vect(load_pos);
    grid.set_gen_pos_topo_vect(gen_pos);
    // set_load_to_subid() is never called: subid_ stays empty for loads

    // see the dim_topo note above: 6, not 2, even though only the load is touched.
    Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> flags(6);
    flags << true, false, false, false, false, false;  // reconnect the load only
    Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> vals(6);
    vals << 1, 1, 1, 1, 1, 1;
    CHECK_THROWS_AS(grid.update_topo(flags, vals), std::runtime_error);
}

TEST_CASE("update_topo rejects a subid left stale after the container grew", "[check_grid]")
{
    // subid_ is only ever (re)assigned by set_subid() / set_osc_state(); init() does
    // not touch it. Re-initializing a container with MORE elements after set_subid()
    // was called for the smaller count leaves subid_ shorter than the current nb() --
    // indexing el_id then reads past its end. Mirrors
    // _check_pos_topo_vect_filled()'s size() != nb() check, which already guards the
    // analogous case for pos_topo_vect_.
    LSGrid grid = make_valid_grid();  // 1 load, bus 2
    IntVect one_subid(1); one_subid << 0;
    grid.set_load_to_subid(one_subid);  // subid_ sized for exactly 1 load

    // re-initialize loads with 2 elements: subid_ (still size 1) is now stale
    RealVect load_p(2), load_q(2);
    load_p << 50., 30.;
    load_q << 10., 5.;
    Eigen::VectorXi load_bus(2);
    load_bus << 2, 1;
    grid.init_loads(load_p, load_q, load_bus);
    REQUIRE(grid.get_loads().nb() == 2);

    IntVect load_pos(2); load_pos << 0, 1;
    IntVect gen_pos(1);  gen_pos  << 2;
    grid.set_load_pos_topo_vect(load_pos);
    grid.set_gen_pos_topo_vect(gen_pos);

    // dim_topo = 2 loads + 1 gen + 2*2 lines = 7
    Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> flags(7);
    flags << false, true, false, false, false, false, false;  // reconnect load 1 only
    Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor> vals(7);
    vals << 1, 1, 1, 1, 1, 1, 1;
    CHECK_THROWS_AS(grid.update_topo(flags, vals), std::runtime_error);
}

TEST_CASE("update_slack_weights rejects an array that is not nb_gen long", "[check_grid]")
{
    LSGrid grid = make_valid_grid();  // exactly one generator
    Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> too_short(0);
    CHECK_THROWS_AS(grid.update_slack_weights(too_short), std::runtime_error);

    Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor> ok(1);
    ok << true;
    CHECK_NOTHROW(grid.update_slack_weights(ok));
}

// --- solver policy parameters carried by the serialized state ----------------
// AlgoConfig is part of StateRes, so these values arrive from a pickle / binary
// file. refactor_every_n == 0 used to reach `iter % refactor_every_n` and kill
// the process with SIGFPE (integer division by zero); it must be rejected on the
// way in instead.

TEST_CASE("a state with refactor_every_n = 0 is rejected, not divided by", "[check_grid][algo_config]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    REQUIRE(ac_algo_int_params(st).size() >= 4);
    ac_algo_int_params(st)[3] = 0;  // refactor_every_n

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("a state with a negative refactor_every_n is rejected", "[check_grid][algo_config]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    ac_algo_int_params(st)[3] = -3;

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("a state with an out-of-range line-search parameter is rejected", "[check_grid][algo_config]")
{
    LSGrid grid = make_valid_grid();

    SECTION("ls_rho outside (0, 1)") {
        LSGrid::StateRes st = grid.get_state();
        REQUIRE(ac_algo_real_params(st).size() >= 6);
        ac_algo_real_params(st)[3] = 1.5;  // ls_rho
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
    }
    SECTION("non-finite max_dVa") {
        LSGrid::StateRes st = grid.get_state();
        ac_algo_real_params(st)[0] = std::numeric_limits<double>::quiet_NaN();
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
    }
}

TEST_CASE("a valid algo config still round-trips", "[check_grid][algo_config]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    LSGrid restored;
    CHECK_NOTHROW(restored.set_state(st));
    CHECK(restored.get_ac_algo_config().int_params[3] == grid.get_ac_algo_config().int_params[3]);
}

TEST_CASE("a state with an unknown refactor policy is rejected", "[check_grid][algo_config]")
{
    // int_params[1] is a RefactorPolicyType stored as a plain int. An out-of-range
    // value used to be cast to the scoped enum, fall into should_refactor_policy's
    // `default:` branch and round-trip back out of get_config() unchanged.
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    REQUIRE(ac_algo_int_params(st).size() >= 4);
    ac_algo_int_params(st)[1] = 42;

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("a state with an unknown scaling policy is rejected", "[check_grid][algo_config]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    ac_algo_int_params(st)[0] = 42;

    LSGrid restored;
    CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
}

TEST_CASE("built-in vs plugin is decided by the registry, not by AlgorithmType", "[check_grid][plugin]")
{
    // AlgorithmType is a fixed enum of *serialized* solver identities; a built-in
    // only appears in it if a member was added for it. The NRRefactorRetry_* family
    // never got one, so name_to_algo_type() reports those three IN-TREE solvers as
    // AlgorithmType::Custom, exactly like a plugin -- and everything gating on
    // `== Custom` (notably the external-solver output check in
    // LSGrid::process_results) silently mistreated them. Origin is recorded at
    // registration time instead.
    auto & registry = ls2g::AlgorithmRegistry::instance();

    // a built-in that DOES have an AlgorithmType member
    CHECK(registry.is_builtin("NR_SparseLU"));
    CHECK(registry.origin_of("NR_SparseLU") == ls2g::SolverOrigin::Builtin);

    // the real regression: a built-in whose name maps to AlgorithmType::Custom must
    // still be reported as built-in. Only registered when KLU/NICSLU/CKTSO is
    // available, so assert it for whichever of them this build has.
    const std::vector<std::string> refactor_retry = {
        "NRRefactorRetry_KLU", "NRRefactorRetry_NICSLU", "NRRefactorRetry_CKTSO"};
    for (const auto & name : refactor_retry) {
        if (!registry.is_registered(name)) continue;
        INFO("solver " << name);
        CHECK(ls2g::name_to_algo_type(name) == ls2g::AlgorithmType::Custom);  // no enum member
        CHECK(registry.is_builtin(name));                                     // yet in-tree
    }

    // a solver registered the way a plugin does is External, and stays External
    // even though its name likewise maps to Custom.
    registry.register_solver("__origin_probe_external__",
                             [] { return std::unique_ptr<ls2g::BaseAlgo>(new PluginLikeAlgo()); });
    CHECK(ls2g::name_to_algo_type("__origin_probe_external__") == ls2g::AlgorithmType::Custom);
    CHECK_FALSE(registry.is_builtin("__origin_probe_external__"));

    // an unregistered name is reported External (the cautious answer)
    CHECK_FALSE(registry.is_builtin("__never_registered__"));

    // and every name the registry calls built-in really is registered
    for (const auto & name : registry.builtin_algorithm_names()) {
        INFO("builtin " << name);
        CHECK(registry.is_registered(name));
    }
}

TEST_CASE("the selector caches the origin of the algorithm it selects", "[check_grid][plugin]")
{
    auto & registry = ls2g::AlgorithmRegistry::instance();
    registry.register_solver("__origin_probe_selector__",
                             [] { return std::unique_ptr<ls2g::BaseAlgo>(new PluginLikeAlgo()); });

    LSGrid grid = make_valid_grid();
    // default solver is a built-in
    CHECK(grid.get_algo().is_builtin_algo());

    grid.change_algorithm("__origin_probe_selector__");
    CHECK_FALSE(grid.get_algo().is_builtin_algo());

    grid.change_algorithm("NR_SparseLU");
    CHECK(grid.get_algo().is_builtin_algo());
}

TEST_CASE("a solver returning a wrong-sized voltage vector is rejected, not indexed", "[check_grid][plugin]")
{
    ls2g::AlgorithmRegistry::instance().register_solver(
        "__check_grid_wrong_size__",
        [] { return std::unique_ptr<ls2g::BaseAlgo>(new WrongSizeAlgo()); });

    LSGrid grid = make_valid_grid();
    grid.change_algorithm("__check_grid_wrong_size__");
    // the name is not one of the built-ins, so this solver is an *external* one
    // (AlgorithmType::Custom) -- which is exactly the case the output check
    // guards; built-in solvers deliberately skip it.
    REQUIRE(grid.get_algo_type() == ls2g::AlgorithmType::Custom);
    CHECK_THROWS_AS(grid.ac_pf(flat_start(grid), 20, 1e-8), std::runtime_error);
}

TEST_CASE("a solver returning non-finite voltages is reported as non-converged", "[check_grid][plugin]")
{
    ls2g::AlgorithmRegistry::instance().register_solver(
        "__check_grid_nan__",
        [] { return std::unique_ptr<ls2g::BaseAlgo>(new NaNAlgo()); });

    LSGrid grid = make_valid_grid();
    grid.change_algorithm("__check_grid_nan__");
    REQUIRE(grid.get_algo_type() == ls2g::AlgorithmType::Custom);  // external solver
    CplxVect res;
    CHECK_NOTHROW(res = grid.ac_pf(flat_start(grid), 20, 1e-8));
    CHECK(res.size() == 0);                       // diverged => empty result
    CHECK_FALSE(grid.get_algo().converged());     // marked non-converged, no NaN leaked
}

// --- a grid using an external (plugin) solver survives serialization ---------
// The algorithm is stored by registry name, so a plugin solver round-trips (and
// a grid using one can be copied). Storing AlgorithmType instead collapsed every
// plugin onto AlgorithmType::Custom, which made both operations throw.

TEST_CASE("a grid using a plugin solver round-trips through get_state/set_state", "[check_grid][plugin]")
{
    ls2g::AlgorithmRegistry::instance().register_solver(
        "__roundtrip_plugin_algo__",
        [] { return std::unique_ptr<ls2g::BaseAlgo>(new PluginLikeAlgo()); });

    LSGrid grid = make_valid_grid();
    grid.change_algorithm("__roundtrip_plugin_algo__");
    REQUIRE(grid.get_algo_type() == ls2g::AlgorithmType::Custom);

    LSGrid::StateRes st = grid.get_state();
    LSGrid restored;
    REQUIRE_NOTHROW(restored.set_state(st));
    // the *same* plugin solver is selected again, not a silent fallback
    CHECK(restored.get_algo_type() == ls2g::AlgorithmType::Custom);
    CHECK(restored.get_algo().get_name() == "__roundtrip_plugin_algo__");
}

TEST_CASE("a grid using a plugin solver can be copied, and the copy uses that solver", "[check_grid][plugin]")
{
    ls2g::AlgorithmRegistry::instance().register_solver(
        "__copy_plugin_algo__",
        [] { return std::unique_ptr<ls2g::BaseAlgo>(new PluginLikeAlgo()); });

    LSGrid grid = make_valid_grid();
    grid.change_algorithm("__copy_plugin_algo__");

    LSGrid copied = grid.copy();

    // the copy is on the same solver...
    CHECK(copied.get_algo().get_name() == "__copy_plugin_algo__");
    CHECK(copied.get_algo_type() == ls2g::AlgorithmType::Custom);
    // ... and it is a real, working instance of it, not just the name carried
    // over: the factory has to have been called for this powerflow to run.
    // PluginLikeAlgo returns the input voltages, so convergence means it ran.
    const CplxVect V = copied.ac_pf(flat_start(copied), 20, 1e-8);
    REQUIRE(V.size() > 0);
    CHECK(copied.get_algo().converged());

    // the copy is independent: re-selecting on the copy leaves the original be
    copied.change_algorithm("NR_SparseLU");
    CHECK(copied.get_algo().get_name() == "NR_SparseLU");
    CHECK(grid.get_algo().get_name() == "__copy_plugin_algo__");
    CHECK(grid.get_algo_type() == ls2g::AlgorithmType::Custom);
}

TEST_CASE("a grid using a DC plugin solver can be copied, and the copy uses that solver", "[check_grid][plugin]")
{
    // DC plugins land in the other selector (LSGrid routes on BaseAlgo::IS_AC),
    // so copy() has to carry that one across by name too.
    ls2g::AlgorithmRegistry::instance().register_solver(
        "__copy_dc_plugin_algo__",
        [] { return std::unique_ptr<ls2g::BaseAlgo>(new DcPluginLikeAlgo()); });

    LSGrid grid = make_valid_grid();
    grid.change_algorithm("__copy_dc_plugin_algo__");
    REQUIRE(grid.get_dc_algo().get_name() == "__copy_dc_plugin_algo__");
    REQUIRE(grid.get_algo().get_name() == "NR_SparseLU");  // AC slot untouched

    LSGrid copied = grid.copy();
    CHECK(copied.get_dc_algo().get_name() == "__copy_dc_plugin_algo__");
    CHECK(copied.get_dc_algo_type() == ls2g::AlgorithmType::Custom);
    // again: a live instance, proven by running a DC powerflow with it
    const CplxVect V = copied.dc_pf(flat_start(copied), 1, 1e-8);
    REQUIRE(V.size() > 0);
    CHECK(copied.get_dc_algo().converged());
}

TEST_CASE("a grid using a DC plugin solver round-trips through get_state/set_state", "[check_grid][plugin]")
{
    ls2g::AlgorithmRegistry::instance().register_solver(
        "__roundtrip_dc_plugin_algo__",
        [] { return std::unique_ptr<ls2g::BaseAlgo>(new DcPluginLikeAlgo()); });

    LSGrid grid = make_valid_grid();
    grid.change_algorithm("__roundtrip_dc_plugin_algo__");

    LSGrid::StateRes st = grid.get_state();
    LSGrid restored;
    REQUIRE_NOTHROW(restored.set_state(st));
    CHECK(restored.get_dc_algo().get_name() == "__roundtrip_dc_plugin_algo__");
    CHECK(restored.get_dc_algo_type() == ls2g::AlgorithmType::Custom);
}

TEST_CASE("loading a grid whose solver is not registered names it and how to get it", "[check_grid][plugin]")
{
    ls2g::AlgorithmRegistry::instance().register_solver(
        "__vanishing_plugin_algo__",
        [] { return std::unique_ptr<ls2g::BaseAlgo>(new PluginLikeAlgo()); });

    LSGrid grid = make_valid_grid();
    grid.change_algorithm("__vanishing_plugin_algo__");
    LSGrid::StateRes st = grid.get_state();

    // simulate loading in a process where that plugin was never loaded
    std::get<LSGrid::AC_ALGO_NAME_ID>(st) = "__a_plugin_nobody_loaded__";

    LSGrid restored;
    REQUIRE_THROWS_AS(restored.set_state(st), std::runtime_error);
    try {
        LSGrid again;
        again.set_state(st);
    } catch (const std::runtime_error & e) {
        const std::string msg = e.what();
        CHECK(msg.find("__a_plugin_nobody_loaded__") != std::string::npos);   // names the solver
        CHECK(msg.find("load_algorithm_plugin") != std::string::npos);        // says what to do
    }
}

TEST_CASE("a grid whose solver is unavailable still loads without the algorithm", "[check_grid][plugin]")
{
    ls2g::AlgorithmRegistry::instance().register_solver(
        "__escape_hatch_plugin_algo__",
        [] { return std::unique_ptr<ls2g::BaseAlgo>(new PluginLikeAlgo()); });

    LSGrid grid = make_valid_grid();
    grid.change_algorithm("__escape_hatch_plugin_algo__");
    LSGrid::StateRes st = grid.get_state();
    std::get<LSGrid::AC_ALGO_NAME_ID>(st) = "__not_loaded_here__";

    // strict load refuses...
    LSGrid strict;
    CHECK_THROWS_AS(strict.set_state(st), std::runtime_error);

    // ... but the grid data itself loads fine when the solver is not restored,
    // keeping this object's default solver.
    LSGrid lenient;
    REQUIRE_NOTHROW(lenient.set_state(st, /*restore_algorithm=*/false));
    CHECK(lenient.get_algo().get_name() == "NR_SparseLU");   // the default
    CHECK(lenient.get_loads().nb() == grid.get_loads().nb());  // data is there
    CHECK_NOTHROW(lenient.check_grid());
    // and it can still run a powerflow with that default solver
    const CplxVect V = lenient.ac_pf(flat_start(lenient), 20, 1e-8);
    CHECK(V.size() > 0);
}

TEST_CASE("a corrupted solver name is escaped in the error message", "[check_grid][plugin]")
{
    LSGrid grid = make_valid_grid();
    LSGrid::StateRes st = grid.get_state();
    // raw bytes, as a corrupted file would hold: they must not reach what() as-is
    // (pybind11 would raise UnicodeDecodeError instead of our RuntimeError).
    std::get<LSGrid::AC_ALGO_NAME_ID>(st) = std::string("\xff\xfe bad", 7);

    LSGrid restored;
    try {
        restored.set_state(st);
        FAIL("expected set_state to throw");
    } catch (const std::runtime_error & e) {
        const std::string msg = e.what();
        CHECK(msg.find("\xff") == std::string::npos);   // escaped, not raw
        CHECK(msg.find("\\xff") != std::string::npos);
    }
}

// --- the per-generator "can be PV" flag ---------------------------------------

TEST_CASE("can_be_pv is false by default, set for every generator at once, and kept by the state", "[check_grid]")
{
    LSGrid grid = make_valid_grid();
    const int nb_gen = grid.get_generators().nb();
    REQUIRE(nb_gen >= 1);
    for(int g = 0; g < nb_gen; ++g) CHECK_FALSE(grid.get_generators().get_can_be_pv(g));

    std::vector<bool> flags(static_cast<std::size_t>(nb_gen), false);
    flags[0] = true;
    grid.set_gen_can_be_pv(flags);
    CHECK(grid.get_generators().get_can_be_pv(0));
    for(int g = 1; g < nb_gen; ++g) CHECK_FALSE(grid.get_generators().get_can_be_pv(g));
    CHECK(ls2g::GenInfo(grid.get_generators(), 0).can_be_pv);

    // the wrong number of entries is refused, and nothing changes
    std::vector<bool> wrong(static_cast<std::size_t>(nb_gen) + 1, true);
    CHECK_THROWS_AS(grid.set_gen_can_be_pv(wrong), std::runtime_error);
    CHECK(grid.get_generators().get_can_be_pv(0));

    // copy and state round trip
    LSGrid copied = grid.copy();
    CHECK(copied.get_generators().get_can_be_pv(0));
    LSGrid::StateRes st = grid.get_state();
    LSGrid restored;
    REQUIRE_NOTHROW(restored.set_state(st));
    CHECK(restored.get_generators().get_can_be_pv(0));
    for(int g = 1; g < nb_gen; ++g) CHECK_FALSE(restored.get_generators().get_can_be_pv(g));
}
