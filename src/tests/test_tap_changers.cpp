// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// The tap changers of the transformers and the sections of the shunts: the pi model taken at
// the taps (as OpenLoadFlow's Transformers.getTapCharacteristics), moving them, rounding to
// the closest tap, and their state. C++14 only.

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "regulated_element_helpers.hpp"
#include "LSGrid.hpp"
#include "slack_helpers.hpp"

using Catch::Approx;
using ls2g::CplxVect;
using ls2g::LSGrid;
using ls2g::RealVect;
using ls2g::RegulationMode;
using ls2g::TrafoContainer;
using ls2g::cplx_type;
using ls2g::real_type;

namespace {

// buses 0-1-2: a line 0-1, a transformer 1-2 (r, x, b total, ratio, shift in degree), a load
// and a shunt (q_shunt MVar at 1 pu) at bus 2, the slack generator at bus 0
LSGrid make_grid(real_type r, real_type x, real_type b, real_type ratio, real_type shift_deg, real_type q_shunt = 0.)
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(3, 1, RealVect::Constant(3, 138.), 0, 0);
    Eigen::VectorXi line_from(1), line_to(1);
    line_from << 0;
    line_to << 1;
    grid.init_powerlines(RealVect::Constant(1, 0.01), RealVect::Constant(1, 0.1), CplxVect::Zero(1), line_from, line_to);
    RealVect trafo_r(1), trafo_x(1), trafo_ratio(1), trafo_shift(1);
    CplxVect trafo_b(1);
    trafo_r << r;
    trafo_x << x;
    trafo_b << cplx_type(0., b);
    trafo_ratio << ratio;
    trafo_shift << shift_deg;
    Eigen::VectorXi trafo_bus1(1), trafo_bus2(1);
    trafo_bus1 << 1;
    trafo_bus2 << 2;
    grid.init_trafo(trafo_r, trafo_x, trafo_b, trafo_ratio, trafo_shift, {true}, trafo_bus1, trafo_bus2, false);
    RealVect load_p(1), load_q(1);
    load_p << 50.;
    load_q << 20.;
    Eigen::VectorXi load_bus(1);
    load_bus << 2;
    grid.init_loads(load_p, load_q, load_bus);
    RealVect shunt_p(1), shunt_q(1);
    shunt_p << 0.;
    shunt_q << q_shunt;
    Eigen::VectorXi shunt_bus(1);
    shunt_bus << 2;
    grid.init_shunt(shunt_p, shunt_q, shunt_bus);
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

CplxVect solve(LSGrid & grid)
{
    return grid.ac_pf(CplxVect::Constant(3, {1.0, 0.}), 30, 1e-12);
}

const real_type R0 = 0.01, X0 = 0.2, B0 = 0.04;

// a ratio tap changer: positions 0 .. 2, the transformer at position 1
void add_ratio_taps(LSGrid & grid)
{
    grid.set_trafo_ratio_tap_changer(0, 0, 1, {0.95, 1.05, 1.1}, {0., 10., 20.}, {0., 5., 10.},
                                     {0., 0., 0.}, {0., 50., 100.});
}

}  // namespace

TEST_CASE("a ratio tap changer's step gives the pi model", "[tap_changer]")
{
    // given at its current tap: ratio 1.05, the neutral impedance
    LSGrid grid = make_grid(R0, X0, B0, 1.05, 0.);
    add_ratio_taps(grid);
    const ls2g::TrafoInfo info = grid.get_trafos()[0];
    CHECK(info.has_ratio_tap_changer);
    CHECK(info.ratio_tap_position == 1);
    CHECK(info.ratio_low_tap == 0);
    CHECK(info.ratio_high_tap == 2);
    CHECK(!info.has_phase_tap_changer);
    CHECK(info.ratio == Approx(1.05).epsilon(1e-15));
    CHECK(info.r_pu == Approx(R0 * 1.1).epsilon(1e-15));
    CHECK(info.x_pu == Approx(X0 * 1.05).epsilon(1e-15));

    // the same solve as the transformer given with the corrected values
    LSGrid ref = make_grid(R0 * 1.1, X0 * 1.05, B0 * 1.5, 1.05, 0.);
    const CplxVect V = solve(grid);
    REQUIRE(V.size() == 3);
    CHECK((V - solve(ref)).cwiseAbs().maxCoeff() < 1e-12);

    // moved: the ratio and the impedance follow, the Jacobian keeps its pattern
    grid.change_algorithm("NROuter_SparseLU");
    grid.clear_outer_loops();
    REQUIRE(solve(grid).size() == 3);
    grid.change_trafo_ratio_tap(0, 2);
    CHECK(grid.get_trafos()[0].ratio == Approx(1.1 / 1.05 * 1.05).epsilon(1e-15));
    const CplxVect V2 = solve(grid);
    REQUIRE(V2.size() == 3);
    CHECK(grid.get_algo().get_linear_solver_stats().nb_analyze == 1);
    LSGrid ref2 = make_grid(R0 * 1.2, X0 * 1.1, B0 * 2., 1.1, 0.);
    CHECK((V2 - solve(ref2)).cwiseAbs().maxCoeff() < 1e-12);

    // a position outside the table
    CHECK_THROWS(grid.change_trafo_ratio_tap(0, 3));
    CHECK_THROWS(grid.change_trafo_phase_tap(0, 0));  // no phase changer
}

TEST_CASE("a phase tap changer's step gives the shift", "[tap_changer]")
{
    LSGrid grid = make_grid(R0, X0, 0., 1., 10.);
    grid.set_trafo_phase_tap_changer(0, -1, 1, {1., 1., 1.}, {-10., 0., 10.}, {0., 0., 0.}, {-20., 0., 20.},
                                     {0., 0., 0.}, {0., 0., 0.});
    CHECK(grid.get_trafos()[0].shift_rad == Approx(10. / 180. * M_PI).epsilon(1e-15));
    CHECK(grid.get_trafos()[0].x_pu == Approx(X0 * 1.2).epsilon(1e-15));
    grid.change_trafo_phase_tap(0, -1);
    CHECK(grid.get_trafos()[0].shift_rad == Approx(-10. / 180. * M_PI).epsilon(1e-15));
    LSGrid ref = make_grid(R0, X0 * 0.8, 0., 1., -10.);
    const CplxVect V = solve(grid);
    REQUIRE(V.size() == 3);
    CHECK((V - solve(ref)).cwiseAbs().maxCoeff() < 1e-12);
}

TEST_CASE("the closest tap keeps the current one unless another is strictly closer", "[tap_changer]")
{
    LSGrid grid = make_grid(R0, X0, 0., 1., 0.);
    grid.set_trafo_phase_tap_changer(0, 0, 1, {1., 1., 1.}, {-10., 0., 10.}, {0., 0., 0.}, {0., 0., 0.},
                                     {0., 0., 0.}, {0., 0., 0.});
    const real_type deg = M_PI / 180.;
    CHECK(grid.closest_trafo_phase_tap(0, 5. * deg) == 1);   // a tie with position 2
    CHECK(grid.closest_trafo_phase_tap(0, 6. * deg) == 2);
    CHECK(grid.closest_trafo_phase_tap(0, -7. * deg) == 0);
    CHECK_THROWS(grid.closest_trafo_ratio_tap(0, 1.));  // no ratio changer

    // a ratio, the phase changer's rho included
    LSGrid grid2 = make_grid(R0, X0, 0., 1.05, 0.);
    add_ratio_taps(grid2);
    CHECK(grid2.closest_trafo_ratio_tap(0, 0.96) == 0);
    CHECK(grid2.closest_trafo_ratio_tap(0, 1.09) == 2);
}

TEST_CASE("a shift between two taps keeps the shift-dependent impedance", "[tap_changer]")
{
    // set_trafo_shift_dependent_rx: at a tap the step decides, between taps the correction
    // follows the shift, relative to the tap's
    LSGrid grid = make_grid(R0, X0, 0., 1., 0.);
    grid.set_trafo_shift_dependent_rx(true, {{-10. / 180. * M_PI, 0., 10. / 180. * M_PI}}, {{-20., 0., 20.}});
    grid.set_trafo_phase_tap_changer(0, 0, 1, {1., 1., 1.}, {-10., 0., 10.}, {-20., 0., 20.}, {-20., 0., 20.},
                                     {0., 0., 0.}, {0., 0., 0.});
    CHECK(grid.get_trafos()[0].x_pu == Approx(X0).epsilon(1e-15));
    grid.change_shift_trafo(0, 5. / 180. * M_PI);
    CHECK(grid.get_trafos()[0].x_pu == Approx(X0 * 1.1).epsilon(1e-12));
    grid.change_trafo_phase_tap(0, 2);
    CHECK(grid.get_trafos()[0].x_pu == Approx(X0 * 1.2).epsilon(1e-15));
}

TEST_CASE("tap changers and sections survive a copy and a state", "[tap_changer]")
{
    LSGrid grid = make_grid(R0, X0, B0, 1.05, 0., 10.);
    add_ratio_taps(grid);
    ls2g_tests::ratio_tap_regulates_bus(grid, 0, true, 1.01, 0.005, 2);
    grid.set_shunt_sections(0, 1, {0., 0., 0.}, {10., 25., 45.});
    ls2g_tests::shunt_regulates_bus(grid, 0, true, 1.0, 0.01, 2);
    grid.change_trafo_ratio_tap(0, 0);

    LSGrid copy(grid);
    const ls2g::TrafoInfo info = copy.get_trafos()[0];
    CHECK(info.ratio_tap_position == 0);
    CHECK(info.ratio == Approx(0.95).epsilon(1e-15));
    CHECK(info.ratio_regulation_mode == RegulationMode::VOLTAGE);
    CHECK(info.ratio_regulating);
    CHECK(info.ratio_target == 1.01);
    CHECK(info.ratio_deadband == 0.005);
    CHECK(info.ratio_regulated == 2);
    const ls2g::ShuntInfo shunt = copy.get_shunts()[0];
    CHECK(shunt.has_sections);
    CHECK(shunt.section_count == 1);
    CHECK(shunt.max_section_count == 3);
    CHECK(shunt.regulating);
    CHECK(shunt.regulated_bus == 2);

    // the state of the container, and a move back from it
    TrafoContainer trafos;
    TrafoContainer::StateRes state = grid.get_trafos().get_state();
    trafos.set_state(state);
    CHECK(trafos[0].r_pu == Approx(R0).epsilon(1e-15));
    CHECK(trafos.get_tap_changers(false).position(0) == 0);
    // a position outside the table is refused
    std::get<0>(std::get<TrafoContainer::RATIO_TAPS>(state))[0] = 5;
    CHECK_THROWS(trafos.set_state(state));
    // no such load, and "itself" does not say which side
    CHECK_THROWS_AS(grid.set_trafo_ratio_tap_regulation(0, true, 1., 0., ls2g::TerminalKind::LOAD, 1000), std::out_of_range);
    CHECK_THROWS(grid.set_trafo_ratio_tap_regulation(0, true, 1., 0., ls2g::TerminalKind::ITSELF));
}

TEST_CASE("a shunt's sections give its reactive power", "[tap_changer][shunt]")
{
    LSGrid grid = make_grid(R0, X0, 0., 1., 0.);
    grid.set_shunt_sections(0, 2, {0., 0., 0.}, {10., 25., 45.});
    CHECK(grid.get_shunts()[0].target_q_mvar == 25.);
    LSGrid ref = make_grid(R0, X0, 0., 1., 0., 25.);
    const CplxVect V = solve(grid);
    REQUIRE(V.size() == 3);
    CHECK((V - solve(ref)).cwiseAbs().maxCoeff() < 1e-12);

    // a shunt without a table has no count to change: refused, its q kept
    CHECK_THROWS(ref.change_shunt_section_count(0, 0));
    CHECK(ref.get_shunts()[0].target_q_mvar == 25.);

    grid.change_shunt_section_count(0, 0);
    CHECK(grid.get_shunts()[0].target_q_mvar == 0.);
    grid.change_shunt_section_count(0, 3);
    CHECK(grid.get_shunts()[0].target_q_mvar == 45.);
    LSGrid ref3 = make_grid(R0, X0, 0., 1., 0., 45.);
    const CplxVect V3 = solve(grid);
    REQUIRE(V3.size() == 3);
    CHECK((V3 - solve(ref3)).cwiseAbs().maxCoeff() < 1e-12);
    CHECK_THROWS(grid.change_shunt_section_count(0, 4));
    CHECK_THROWS(grid.change_shunt_section_count(0, -1));
}

TEST_CASE("a rejected tap changer or section table leaves the element as it was", "[tap_changer][shunt]")
{
    // the tables are checked before anything is written: a call that throws must not leave
    // a new, shorter table read at the old position (an out-of-bounds read)
    SECTION("a ratio tap changer") {
        LSGrid grid = make_grid(R0, X0, B0, 1., 0.);
        add_ratio_taps(grid);
        grid.change_trafo_ratio_tap(0, 2);
        const CplxVect V = solve(grid);
        REQUIRE(V.size() == 3);
        // two positions, and a position beyond them
        CHECK_THROWS(grid.set_trafo_ratio_tap_changer(0, 0, 5, {0.9, 1.}, {0., 0.}, {0., 0.}, {0., 0.}, {0., 0.}));
        const ls2g::TapChangers & taps = grid.get_trafos().get_tap_changers(false);
        CHECK(taps.high_tap(0) == 2);
        CHECK(taps.position(0) == 2);
        CHECK(taps.rho(0) == 1.1);
        const CplxVect V_after = solve(grid);
        REQUIRE(V_after.size() == 3);
        CHECK((V_after - V).cwiseAbs().maxCoeff() < 1e-12);
    }
    SECTION("a phase tap changer") {
        LSGrid grid = make_grid(R0, X0, B0, 1., 0.);
        grid.set_trafo_phase_tap_changer(0, -1, 1, {1., 1., 1.}, {-5., 0., 5.}, {0., 0., 0.},
                                         {0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.});
        const CplxVect V = solve(grid);
        REQUIRE(V.size() == 3);
        CHECK_THROWS(grid.set_trafo_phase_tap_changer(0, -1, 3, {1.}, {0.}, {0.}, {0.}, {0.}, {0.}));
        const ls2g::TapChangers & taps = grid.get_trafos().get_tap_changers(true);
        CHECK(taps.low_tap(0) == -1);
        CHECK(taps.high_tap(0) == 1);
        CHECK(taps.position(0) == 1);
        const CplxVect V_after = solve(grid);
        REQUIRE(V_after.size() == 3);
        CHECK((V_after - V).cwiseAbs().maxCoeff() < 1e-12);
    }
    SECTION("a shunt's sections") {
        LSGrid grid = make_grid(R0, X0, 0., 1., 0.);
        grid.set_shunt_sections(0, 3, {0., 0., 0., 0.}, {10., 25., 45., 70.});
        const CplxVect V = solve(grid);
        REQUIRE(V.size() == 3);
        // two sections, five asked for
        CHECK_THROWS(grid.set_shunt_sections(0, 5, {0., 0.}, {5., 8.}));
        CHECK(grid.get_shunts().get_max_section_count(0) == 4);
        CHECK(grid.get_shunts().get_section_count(0) == 3);
        CHECK(grid.get_shunts()[0].target_q_mvar == 45.);
        CHECK(grid.get_shunts().section_q(0, 3) == 45.);
        const CplxVect V_after = solve(grid);
        REQUIRE(V_after.size() == 3);
        CHECK((V_after - V).cwiseAbs().maxCoeff() < 1e-12);
    }
}

// ---------------------------------------------------------------------------
// what a state (a pickle, a binary file) holds of the tables is checked on the way in, and a
// position from elsewhere than the table (an algorithm's results) is checked where it is read:
// a table is never read outside itself (docs/security.rst)
// ---------------------------------------------------------------------------

TEST_CASE("a tap changer state whose positions overflow an int is refused", "[tap_changer][state_poisoning]")
{
    using ls2g::TapChangers;
    LSGrid grid = make_grid(R0, X0, B0, 1., 0.);
    add_ratio_taps(grid);
    LSGrid::StateRes good = grid.get_state();
    SECTION("the position minus the lowest one overflows") {
        // accepted once: `1 - INT_MIN` wrapped to a negative, then read as an index
        LSGrid::StateRes st = good;
        auto & taps = std::get<TrafoContainer::RATIO_TAPS>(std::get<LSGrid::TRAFO_ID>(st));
        std::get<TapChangers::LOW_TAP>(taps)[0] = std::numeric_limits<int>::min();
        std::get<TapChangers::POSITION>(taps)[0] = 1;
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
    }
    SECTION("the highest position is past INT_MAX") {
        LSGrid::StateRes st = good;
        auto & taps = std::get<TrafoContainer::RATIO_TAPS>(std::get<LSGrid::TRAFO_ID>(st));
        std::get<TapChangers::LOW_TAP>(taps)[0] = std::numeric_limits<int>::max();
        std::get<TapChangers::POSITION>(taps)[0] = std::numeric_limits<int>::max();
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
    }
    SECTION("the setter refuses the same table") {
        CHECK_THROWS_AS(grid.set_trafo_ratio_tap_changer(0, std::numeric_limits<int>::max(),
                                                         std::numeric_limits<int>::max(), {1., 1.},
                                                         {0., 0.}, {0., 0.}, {0., 0.}, {0., 0.}),
                        std::runtime_error);
        CHECK(grid.get_trafos().get_tap_changers(false).high_tap(0) == 2);  // unchanged
    }
    SECTION("the untouched state is accepted") {
        LSGrid restored;
        REQUIRE_NOTHROW(restored.set_state(good));
        CHECK(restored.get_trafos().get_tap_changers(false).position(0) == 1);
    }
}

TEST_CASE("a shunt state whose fewest sections are outside its table is refused", "[shunt][state_poisoning]")
{
    LSGrid grid = make_grid(R0, X0, 0., 1., 0.);
    grid.set_shunt_sections(0, 1, {0., 0., 0.}, {10., 25., 45.});
    LSGrid::StateRes good = grid.get_state();
    // the ShuntVoltageControl loop walks the table from that count: accepted before, a read
    // count - 1 entries off the table
    for (int bad : {-1, -100000000, 4, 100000000}) {
        LSGrid::StateRes st = good;
        std::get<ls2g::ShuntContainer::MIN_SECTION_COUNT>(std::get<LSGrid::SHUNT_ID>(st))[0] = bad;
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);
    }
    for (int ok : {0, 3}) {
        LSGrid::StateRes st = good;
        std::get<ls2g::ShuntContainer::MIN_SECTION_COUNT>(std::get<LSGrid::SHUNT_ID>(st))[0] = ok;
        LSGrid restored;
        CHECK_NOTHROW(restored.set_state(st));
    }
}

TEST_CASE("check_grid checks the element a tap changer or a shunt's sections regulate", "[tap_changer][shunt][check_grid]")
{
    LSGrid grid = make_grid(R0, X0, 0., 1., 0.);
    add_ratio_taps(grid);
    ls2g_tests::ratio_tap_regulates_bus(grid, 0, true, 1., 0.01, 2);
    grid.set_shunt_sections(0, 1, {0., 0.}, {10., 25.});
    ls2g_tests::shunt_regulates_bus(grid, 0, true, 1., 0.01, 2);
    LSGrid::StateRes good = grid.get_state();
    for (int bad : {-1, 1000000}) {  // no such element
        LSGrid::StateRes st = good;
        auto & taps = std::get<TrafoContainer::RATIO_TAPS>(std::get<LSGrid::TRAFO_ID>(st));
        std::get<ls2g::TapChangers::REGULATED_ID>(taps)[0] = bad;
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::out_of_range);

        LSGrid::StateRes st2 = good;
        std::get<ls2g::ShuntContainer::REGULATED_TYPE>(std::get<LSGrid::SHUNT_ID>(st2))[0] = static_cast<int>(ls2g::TerminalKind::LOAD);
        std::get<ls2g::ShuntContainer::REGULATED_ID>(std::get<LSGrid::SHUNT_ID>(st2))[0] = bad;
        LSGrid restored2;
        CHECK_THROWS_AS(restored2.set_state(st2), std::out_of_range);
    }
    for (int bad : {-1, 15, 1000000}) {  // no such TerminalKind
        LSGrid::StateRes st = good;
        auto & taps = std::get<TrafoContainer::RATIO_TAPS>(std::get<LSGrid::TRAFO_ID>(st));
        std::get<ls2g::TapChangers::REGULATED_TYPE>(taps)[0] = bad;
        LSGrid restored;
        CHECK_THROWS_AS(restored.set_state(st), std::runtime_error);

        LSGrid::StateRes st2 = good;
        std::get<ls2g::ShuntContainer::REGULATED_TYPE>(std::get<LSGrid::SHUNT_ID>(st2))[0] = bad;
        LSGrid restored2;
        CHECK_THROWS_AS(restored2.set_state(st2), std::runtime_error);
    }
    {
        // a tap changer names a side: "itself" does not say which
        LSGrid::StateRes st = good;
        auto & taps = std::get<TrafoContainer::RATIO_TAPS>(std::get<LSGrid::TRAFO_ID>(st));
        std::get<ls2g::TapChangers::REGULATED_TYPE>(taps)[0] = static_cast<int>(ls2g::TerminalKind::ITSELF);
        std::get<ls2g::TapChangers::REGULATED_ID>(taps)[0] = -1;
        LSGrid restored;
        CHECK_THROWS(restored.set_state(st));
    }
    LSGrid restored;
    REQUIRE_NOTHROW(restored.set_state(good));
    CHECK_NOTHROW(restored.check_grid());
}

TEST_CASE("a tap a solve left outside a table replaced since is refused, not read", "[tap_changer][outer]")
{
    LSGrid grid = make_grid(R0, X0, B0, 1., 0.);
    add_ratio_taps(grid);
    // what reads a table at a position from elsewhere: the pi model at those taps
    const TrafoContainer & trafos = grid.get_trafos();
    CHECK_NOTHROW(trafos.pi_block_at(0, 2, 0, 0.));
    CHECK_THROWS_AS(trafos.pi_block_at(0, 3, 0, 0.), std::out_of_range);
    CHECK_THROWS_AS(trafos.pi_block_at(0, -1, 0, 0.), std::out_of_range);
    CHECK_THROWS_AS(trafos.pi_block_at(0, std::numeric_limits<int>::min(), 0, 0.), std::out_of_range);
    // the changer it does not have reads neutral, whatever the position
    CHECK_NOTHROW(trafos.pi_block_at(0, 2, 12345, 0.));
}

TEST_CASE("a tap a solve left on a transformer the grid no longer has is refused, not read", "[tap_changer][outer]")
{
    LSGrid grid = make_grid(R0, X0, B0, 1., 0.);
    add_ratio_taps(grid);
    const TrafoContainer & trafos = grid.get_trafos();
    const int none = std::numeric_limits<int>::min();
    // a solve's positions are one per transformer of that solve: another count is another grid
    CHECK(trafos.moved_taps(false, {}).empty());
    CHECK(trafos.moved_taps(false, {1}).empty());  // where the grid has it
    CHECK(trafos.moved_taps(false, {2}).size() == 1);
    CHECK_THROWS_AS(trafos.moved_taps(false, {none, 2}), std::out_of_range);
    CHECK_THROWS_AS(trafos.moved_taps(true, {none, none}), std::out_of_range);
    // the pi blocks of the moved taps read the transformer's tables: its id is checked first
    CHECK_NOTHROW(trafos.moved_tap_blocks({{0, 2}}, {}));
    CHECK_THROWS_AS(trafos.moved_tap_blocks({{1, 0}}, {}), std::out_of_range);
    CHECK_THROWS_AS(trafos.moved_tap_blocks({}, {{-1, 0}}), std::out_of_range);
}
