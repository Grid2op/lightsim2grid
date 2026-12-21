// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// GridDelta without Python: apply(g1, from_grids(g1, g2)) gives g2, and the refusals. The
// field-by-field oracle (compare_network_input) is checked from Python, in test_grid_delta.py.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "LSGrid.hpp"
#include "grid_delta/GridDelta.hpp"
#include "case_exotic_elements.hpp"
#include "slack_helpers.hpp"

using ls2g::GridDelta;
using ls2g::LSGrid;
using ls2g::GridModelBusId;
using Catch::Matchers::ContainsSubstring;

namespace {

// the exotic grid (one busbar per substation: a bus is its substation), with substation ids
LSGrid make_grid()
{
    LSGrid grid = ls2g_test::make_exotic_elements_grid();
    const int n_sub = grid.get_n_sub();
    auto one_side = [n_sub](const ls2g::GlobalBusIdVect & bus){
        const int nb = static_cast<int>(bus.size());
        ls2g::IntVect res(nb);
        for(int i = 0; i < nb; ++i) res(i) = bus(i).cast_int() % n_sub;
        return res;
    };
    grid.set_load_to_subid(one_side(grid.get_loads().get_bus_id()));
    grid.set_gen_to_subid(one_side(grid.get_generators().get_bus_id()));
    grid.set_sgen_to_subid(one_side(grid.get_static_generators().get_bus_id()));
    grid.set_storage_to_subid(one_side(grid.get_storages().get_bus_id()));
    grid.set_shunt_to_subid(one_side(grid.get_shunts().get_bus_id()));
    grid.set_svc_to_subid(one_side(grid.get_svcs().get_bus_id()));
    grid.set_line_to_sub1_id(one_side(grid.get_lines().get_bus_id_side_1()));
    grid.set_line_to_sub2_id(one_side(grid.get_lines().get_bus_id_side_2()));
    grid.set_trafo_to_sub1_id(one_side(grid.get_trafos().get_bus_id_side_1()));
    grid.set_trafo_to_sub2_id(one_side(grid.get_trafos().get_bus_id_side_2()));
    grid.set_dcline_to_sub1_id(one_side(grid.get_dclines().get_bus_id_side_1()));
    grid.set_dcline_to_sub2_id(one_side(grid.get_dclines().get_bus_id_side_2()));
    return grid;
}

// g1 becomes g2 through the delta, and a delta between the two is then empty
void check_round_trip(const LSGrid & g1, const LSGrid & g2)
{
    const GridDelta delta = GridDelta::from_grids(g1, g2);
    CHECK_FALSE(delta.empty());
    LSGrid g = g1;
    delta.apply(g);
    CHECK(GridDelta::from_grids(g, g2).empty());
    // and the grid's own tolerance is back
    CHECK(g.get_setpoint_change_tol() == g1.get_setpoint_change_tol());
}

}  // namespace

TEST_CASE("GridDelta: a grid and its copy differ by nothing", "[grid_delta]")
{
    const LSGrid g1 = make_grid();
    const LSGrid g2 = g1;
    const GridDelta delta = GridDelta::from_grids(g1, g2);
    CHECK(delta.empty());
    CHECK(delta.nb_entries() == 0);
    LSGrid g = g1;
    delta.apply(g);
    CHECK(GridDelta::from_grids(g, g2).empty());
}

TEST_CASE("GridDelta: set-points, limits and modes go through", "[grid_delta]")
{
    const LSGrid g1 = make_grid();
    LSGrid g2 = g1;
    g2.change_p_load(0, g2.get_loads()[0].target_p_mw + 1.);
    g2.change_q_load(3, -2.);
    g2.change_p_gen_keep_slack(1, 50.);
    g2.change_v_gen(2, 1.03);
    g2.set_gen_q_limits(1, -20., 30.);
    g2.change_ratio_trafo(0, 0.97);
    g2.change_shift_trafo(1, 0.05);
    g2.change_p_shunt(0, 0.5);
    g2.change_v_svc(0, 1.01);
    g2.set_hvdc_active_power_setpoint(0, 1, 20.);
    g2.change_v1_dcline(1, 1.02);
    check_round_trip(g1, g2);
    const GridDelta delta = GridDelta::from_grids(g1, g2);
    const std::vector<std::string> fields = delta.fields();
    CHECK(std::find(fields.begin(), fields.end(), "load_p") != fields.end());
    CHECK(std::find(fields.begin(), fields.end(), "gen_v") != fields.end());
    CHECK(std::find(fields.begin(), fields.end(), "trafo_ratio") != fields.end());
}

TEST_CASE("GridDelta: a change below the grid's set-point tolerance is applied exactly", "[grid_delta]")
{
    const LSGrid g1 = make_grid();
    LSGrid g2 = g1;
    g2.set_setpoint_change_tol(0.);
    const ls2g::real_type p = g2.get_loads()[0].target_p_mw;
    g2.change_p_load(0, std::nextafter(p, 1e9));
    g2.set_setpoint_change_tol(g1.get_setpoint_change_tol());
    check_round_trip(g1, g2);
}

TEST_CASE("GridDelta: statuses, and the set-points of a disconnected element", "[grid_delta]")
{
    const LSGrid g1 = make_grid();
    LSGrid g2 = g1;
    g2.deactivate_load(1);
    g2.change_p_load(1, 7.);           // a disconnected element's set-point is part of it
    g2.deactivate_gen(3);
    g2.change_v_gen(3, 1.04);
    g2.deactivate_powerline(2);
    g2.deactivate_trafo_side2(0);
    g2.deactivate_dcline_side1(0);     // which disables its angle droop, if any
    check_round_trip(g1, g2);

    // and back
    check_round_trip(g2, g1);
}

TEST_CASE("GridDelta: a reconnection after apply finds the set-points of g2", "[grid_delta]")
{
    LSGrid g1 = make_grid();
    g1.deactivate_load(1);
    LSGrid g2 = g1;
    g2.change_p_load(1, 7.);
    LSGrid g = g1;
    GridDelta::from_grids(g1, g2).apply(g);
    g.reactivate_load(1);
    g2.reactivate_load(1);
    CHECK(GridDelta::from_grids(g, g2).empty());
    CHECK(g.get_loads()[1].target_p_mw == 7.);
}

TEST_CASE("GridDelta: the slack", "[grid_delta]")
{
    const LSGrid g1 = make_grid();
    LSGrid g2 = g1;
    ls2g_test::join_slack_gen(g2, 1, 0.4);
    ls2g_test::join_slack_gen(g2, 0, 2.);
    check_round_trip(g1, g2);
    check_round_trip(g2, g1);
}

TEST_CASE("GridDelta: grid-held vectors, empty in g1", "[grid_delta]")
{
    const LSGrid g1 = make_grid();
    REQUIRE(g1.get_gen_reactive_range_max().size() == 0);
    LSGrid g2 = g1;
    ls2g::RealVect range = ls2g::RealVect::Constant(static_cast<Eigen::Index>(g2.get_generators().nb()),
                                                   std::numeric_limits<ls2g::real_type>::quiet_NaN());
    range(2) = 40.;
    g2.set_gen_reactive_range_max(range);
    check_round_trip(g1, g2);
    // and the way back gives the empty vector again
    LSGrid g = g2;
    GridDelta::from_grids(g2, g1).apply(g);
    CHECK(g.get_gen_reactive_range_max().size() == 0);
}

TEST_CASE("GridDelta: names", "[grid_delta]")
{
    LSGrid g1 = make_grid();
    std::vector<std::string> names;
    for(std::size_t i = 0; i < g1.get_loads().nb(); ++i) names.push_back("load_" + std::to_string(i));
    g1.set_load_names(names);
    LSGrid g2 = g1;
    g2.change_p_load(2, 3.);

    SECTION("stored and checked"){
        const GridDelta delta = GridDelta::from_grids(g1, g2, 1e-8, true);
        CHECK(delta.has_names());
        LSGrid g = g1;
        delta.apply(g, true);
        CHECK(GridDelta::from_grids(g, g2).empty());
    }
    SECTION("a wrong name"){
        const GridDelta delta = GridDelta::from_grids(g1, g2, 1e-8, true);
        LSGrid g = g1;
        names[2] = "another";
        g.set_load_names(names);
        CHECK_THROWS_WITH(delta.apply(g, true), ContainsSubstring("named 'load_2'"));
        // nothing written
        CHECK(g.get_loads()[2].target_p_mw == g1.get_loads()[2].target_p_mw);
        // without the check, the ids are what counts
        delta.apply(g);
        CHECK(g.get_loads()[2].target_p_mw == 3.);
    }
    SECTION("names_robust without names"){
        const GridDelta delta = GridDelta::from_grids(g1, g2);
        LSGrid g = g1;
        CHECK_THROWS_WITH(delta.apply(g, true), ContainsSubstring("store_names"));
    }
    SECTION("store_names on an element without one"){
        LSGrid g3 = g1;
        g3.change_p_gen_keep_slack(1, 12.);
        CHECK_THROWS_WITH(GridDelta::from_grids(g1, g3, 1e-8, true), ContainsSubstring("has no name"));
    }
}

TEST_CASE("GridDelta: the refusals", "[grid_delta]")
{
    const LSGrid g1 = make_grid();

    SECTION("a grid without substation ids"){
        const LSGrid raw = ls2g_test::make_exotic_elements_grid();
        CHECK_THROWS_WITH(GridDelta::from_grids(raw, raw), ContainsSubstring("no substation id"));
    }
    SECTION("a different structure"){
        // a tap table (a branch's impedance is a field of the delta)
        LSGrid g2 = g1;
        const std::vector<ls2g::real_type> zero(3, 0.);
        g2.set_trafo_ratio_tap_changer(0, -1, 0, {0.99, 1., 1.01}, zero, zero, zero, zero);
        LSGrid g3 = g2;
        g3.set_trafo_ratio_tap_changer(0, -1, 0, {0.98, 1., 1.02}, zero, zero, zero, zero);
        CHECK_THROWS_WITH(GridDelta::from_grids(g2, g3), ContainsSubstring("structure of trafo 0"));
        // within the tolerance, the same structure
        CHECK_NOTHROW(GridDelta::from_grids(g2, g3, 1.));
    }
    SECTION("applied to a grid with other elements"){
        LSGrid g2 = g1;
        g2.change_p_load(0, 1.);
        const GridDelta delta = GridDelta::from_grids(g1, g2);
        LSGrid other = g1;
        ls2g::RealVect p = ls2g::RealVect::Constant(1, 1.), q = ls2g::RealVect::Constant(1, 0.);
        Eigen::VectorXi bus = Eigen::VectorXi::Constant(1, 0);
        other.init_loads(p, q, bus);
        CHECK_THROWS_WITH(delta.apply(other), ContainsSubstring("the grid has 1 load"));
    }
    SECTION("different line-status flags"){
        LSGrid g2 = g1;
        g2.set_synch_status_both_side(!g1.get_synch_status_both_side());
        const GridDelta delta = GridDelta::from_grids(g1, g2);
        LSGrid g = g1;
        CHECK_THROWS_WITH(delta.apply(g), ContainsSubstring("not supported yet"));
    }
    SECTION("a target whose flags are not g1's"){
        LSGrid g2 = g1;
        g2.change_p_load(0, 1.);
        const GridDelta delta = GridDelta::from_grids(g1, g2);
        LSGrid g = g1;
        g.set_ignore_status_global(!g1.get_ignore_status_global());
        CHECK_THROWS_WITH(delta.apply(g), ContainsSubstring("line-status flags"));
    }
}

TEST_CASE("GridDelta: switches, as a filter", "[grid_delta]")
{
    const LSGrid g1 = make_grid();
    LSGrid g2 = g1;
    g2.change_p_load(0, 11.);
    g2.change_q_load(0, 3.);
    g2.change_v_gen(2, 1.03);
    g2.deactivate_powerline(2);
    const GridDelta delta = GridDelta::from_grids(g1, g2);

    SECTION("one field off"){
        LSGrid g = g1;
        delta.filtered({{"load_p", false}}).apply(g);
        CHECK(g.get_loads()[0].target_p_mw == g1.get_loads()[0].target_p_mw);
        CHECK(g.get_loads()[0].target_q_mvar == 3.);
        CHECK(g.get_generators()[2].target_vm_pu == 1.03);
        CHECK_FALSE(g.get_lines()[2].connected_global);
    }
    SECTION("a group off"){
        LSGrid g = g1;
        const GridDelta part = delta.filtered({{"injections", false}});
        part.apply(g);
        CHECK(g.get_loads()[0].target_p_mw == g1.get_loads()[0].target_p_mw);
        CHECK(g.get_generators()[2].target_vm_pu == g1.get_generators()[2].target_vm_pu);
        CHECK_FALSE(g.get_lines()[2].connected_global);
        const std::vector<std::string> fields = part.fields();
        CHECK(std::find(fields.begin(), fields.end(), "line_status") != fields.end());
        CHECK(std::find(fields.begin(), fields.end(), "load_p") == fields.end());
    }
    SECTION("a field's own switch over its kind's"){
        LSGrid g = g1;
        delta.filtered({{"load", false}, {"load_q", true}}).apply(g);
        CHECK(g.get_loads()[0].target_p_mw == g1.get_loads()[0].target_p_mw);
        CHECK(g.get_loads()[0].target_q_mvar == 3.);
    }
    SECTION("between two groups, false wins"){
        // gen_v is an injection only: no conflict, kept off
        const GridDelta part = delta.filtered({{"injections", false}, {"status", true}});
        const std::vector<std::string> fields = part.fields();
        CHECK(std::find(fields.begin(), fields.end(), "gen_v") == fields.end());
    }
    SECTION("everything on: the same delta"){
        CHECK(delta.filtered({}) == delta);
        CHECK(delta.filtered({{"topology", true}, {"load", true}}) == delta);
    }
    SECTION("an unknown switch"){
        CHECK_THROWS_WITH(delta.filtered({{"load_x", false}}), ContainsSubstring("unknown switch"));
    }
    SECTION("the switch names"){
        const std::vector<std::string> names = GridDelta::switch_names();
        for(const char * name : {"load_p", "gen", "topology", "status", "injections", "slack", "limits", "parameters"}){
            CHECK(std::find(names.begin(), names.end(), name) != names.end());
        }
        CHECK(GridDelta::switch_fields("line").size() == 13);
        CHECK(GridDelta::switch_fields("parameters").size() == 13);
    }
}

TEST_CASE("GridDelta: from arrays, the delta from_grids makes", "[grid_delta]")
{
    const LSGrid g1 = make_grid();
    LSGrid g2 = g1;
    g2.change_p_load(3, 12.5);
    g2.change_p_load(1, 7.);
    g2.deactivate_gen(2);
    g2.change_ratio_trafo(0, 0.97);

    std::map<std::string, std::pair<ls2g::IntVect, ls2g::RealVect> > values;
    ls2g::IntVect ids(2);
    ls2g::RealVect vals(2);
    ids << 3, 1;            // any order
    vals << 12.5, 7.;
    values["load_p"] = {ids, vals};
    ids.resize(1);
    vals.resize(1);
    ids << 2;
    vals << 0.;
    values["gen_status"] = {ids, vals};
    ids << 0;
    vals << 0.97;
    values["trafo_ratio"] = {ids, vals};

    const GridDelta delta = GridDelta::from_arrays(g1, values);
    CHECK(delta == GridDelta::from_grids(g1, g2));
    LSGrid g = g1;
    delta.apply(g);
    CHECK(GridDelta::from_grids(g, g2).empty());
}

TEST_CASE("GridDelta: from arrays, the refusals", "[grid_delta]")
{
    const LSGrid grid = make_grid();
    auto one = [&grid](const std::string & field, int id, ls2g::real_type value){
        ls2g::IntVect ids(1);
        ls2g::RealVect vals(1);
        ids << id;
        vals << value;
        std::map<std::string, std::pair<ls2g::IntVect, ls2g::RealVect> > values;
        values[field] = {ids, vals};
        return GridDelta::from_arrays(grid, values);
    };
    const int n_load = static_cast<int>(grid.get_loads().nb());
    CHECK_THROWS_WITH(one("load_x", 0, 1.), ContainsSubstring("no field is named 'load_x'"));
    CHECK_THROWS_WITH(one("load_p", n_load, 1.), ContainsSubstring("the grid has"));
    CHECK_THROWS_WITH(one("load_status", 0, 2.), ContainsSubstring("is not a boolean"));
    CHECK_THROWS_WITH(one("shunt_section_count", 0, 1.5), ContainsSubstring("is not an integer"));
    CHECK_THROWS_WITH(one("load_bus", 0, 0.), ContainsSubstring("is not a busbar"));

    // a connected load given no busbar: refused by apply, the grid as it was
    LSGrid g = grid;
    CHECK_THROWS_WITH(one("load_bus", 0, -1.).apply(g), ContainsSubstring("would be connected with no busbar"));
    CHECK(GridDelta::from_grids(g, grid).empty());
}

namespace {

// the exotic grid with a ratio tap changer on transformer 0 that scales its impedance, off its
// neutral step
LSGrid make_tapped_grid()
{
    LSGrid grid = make_grid();
    const std::vector<ls2g::real_type> pct = {-5., 0., 5.};
    grid.set_trafo_ratio_tap_changer(0, -1, 1, {0.98, 1., 1.02}, pct, pct, pct, pct);
    return grid;
}

// new impedances for line 2, transformers 0 (with taps) and 1, and new neutral ratios
void new_parameters(LSGrid & g)
{
    const auto line = g.get_lines()[2];
    g.update_one_powerline_parameters(2, line.r_pu * 1.1, line.x_pu * 0.9, line.h1_pu + ls2g::cplx_type(0., 1e-3),
                                      line.h2_pu + ls2g::cplx_type(2e-4, 0.));
    const ls2g::TrafoContainer & trafos = g.get_trafos();
    for(int t : {0, 1}){
        g.update_one_trafo_parameters_full(t, trafos.get_base_r(t) + 0.001, trafos.get_base_x(t) * 0.9,
                                           trafos.get_base_h1(t) + ls2g::cplx_type(0., 1e-4),
                                           trafos.get_base_h2(t) + ls2g::cplx_type(3e-4, 0.));
        g.change_trafo_neutral_ratio(t, trafos.get_base_ratio(t) * 1.01);
    }
}

// the branches' values, the transformers' neutral ones and those at their taps, bit for bit
void check_same_branches(const LSGrid & a, const LSGrid & b)
{
    for(int l = 0; l < static_cast<int>(a.get_lines().nb()); ++l){
        const auto x = a.get_lines()[l], y = b.get_lines()[l];
        CHECK(x.r_pu == y.r_pu);
        CHECK(x.x_pu == y.x_pu);
        CHECK(x.h1_pu == y.h1_pu);
        CHECK(x.h2_pu == y.h2_pu);
    }
    const ls2g::TrafoContainer & ta = a.get_trafos();
    const ls2g::TrafoContainer & tb = b.get_trafos();
    for(int t = 0; t < static_cast<int>(ta.nb()); ++t){
        CHECK(ta.get_base_r(t) == tb.get_base_r(t));
        CHECK(ta.get_base_x(t) == tb.get_base_x(t));
        CHECK(ta.get_base_h1(t) == tb.get_base_h1(t));
        CHECK(ta.get_base_h2(t) == tb.get_base_h2(t));
        CHECK(ta.get_base_ratio(t) == tb.get_base_ratio(t));
        const auto x = ta[t], y = tb[t];
        CHECK(x.r_pu == y.r_pu);
        CHECK(x.x_pu == y.x_pu);
        CHECK(x.h1_pu == y.h1_pu);
        CHECK(x.ratio == y.ratio);
        CHECK(x.shift_rad == y.shift_rad);
    }
}

}  // namespace

TEST_CASE("GridDelta: a branch's impedance and a transformer's neutral values", "[grid_delta]")
{
    const LSGrid g1 = make_tapped_grid();
    LSGrid g2 = g1;
    new_parameters(g2);

    SECTION("held exactly, with tol 0"){
        const GridDelta delta = GridDelta::from_grids(g1, g2, 0.);
        const std::vector<std::string> fields = delta.fields();
        for(const char * name : {"line_r", "line_x", "line_b1", "line_g2", "trafo_r", "trafo_x", "trafo_b1",
                                 "trafo_g2", "trafo_neutral_ratio"}){
            CHECK(std::find(fields.begin(), fields.end(), name) != fields.end());
        }
        check_round_trip(g1, g2);
        check_round_trip(g2, g1);
        LSGrid g = g1;
        delta.apply(g);
        check_same_branches(g, g2);
    }
    SECTION("a transformer's are its neutral values, which its taps apply to"){
        const auto values = GridDelta::read_arrays(g2);
        const ls2g::TrafoContainer & trafos = g2.get_trafos();
        CHECK(values.at("trafo_r").second(0) == trafos.get_base_r(0));
        CHECK(values.at("trafo_b1").second(0) == std::imag(trafos.get_base_h1(0)));
        CHECK(values.at("trafo_neutral_ratio").second(0) == trafos.get_base_ratio(0));
        CHECK(trafos[0].r_pu != trafos.get_base_r(0));  // at the taps
    }
    SECTION("with a tap moved in the same delta"){
        LSGrid g3 = g2;
        g3.change_trafo_ratio_tap(0, -1);
        check_round_trip(g1, g3);
        check_round_trip(g3, g1);
        LSGrid g = g1;
        GridDelta::from_grids(g1, g3, 0.).apply(g);
        check_same_branches(g, g3);
    }
    SECTION("no longer parameters"){
        const auto params = GridDelta::parameters(g1);
        CHECK(params.at("line").second.size() == 0);
        CHECK(GridDelta::parameters(g1).at("trafo").second == GridDelta::parameters(g2).at("trafo").second);
    }
    SECTION("from arrays"){
        std::map<std::string, std::pair<ls2g::IntVect, ls2g::RealVect> > values;
        ls2g::IntVect ids(1);
        ls2g::RealVect vals(1);
        ids << 3;
        vals << 0.0123;
        values["line_x"] = {ids, vals};
        ids << 0;
        vals << 0.25;
        values["trafo_x"] = {ids, vals};
        LSGrid g = g1;
        GridDelta::from_arrays(g1, values).apply(g);
        CHECK(g.get_lines()[3].x_pu == 0.0123);
        CHECK(g.get_trafos().get_base_x(0) == 0.25);
        LSGrid expected = g1;
        const auto line = expected.get_lines()[3];
        expected.update_one_powerline_parameters(3, line.r_pu, 0.0123, line.h1_pu, line.h2_pu);
        const ls2g::TrafoContainer & trafos = expected.get_trafos();
        expected.update_one_trafo_parameters_full(0, trafos.get_base_r(0), 0.25, trafos.get_base_h1(0), trafos.get_base_h2(0));
        check_same_branches(g, expected);
    }
    SECTION("switched off"){
        LSGrid g = g1;
        GridDelta::from_grids(g1, g2).filtered({{"parameters", false}, {"trafo_ratio", false}}).apply(g);
        check_same_branches(g, g1);
    }
}

TEST_CASE("GridDelta: a solve after a branch's impedance changed", "[grid_delta]")
{
    const LSGrid g1 = make_tapped_grid();
    LSGrid g2 = g1;
    new_parameters(g2);
    const ls2g::CplxVect V0 = ls2g::CplxVect::Constant(static_cast<Eigen::Index>(g1.total_bus()), ls2g::cplx_type(1.04, 0.));
    for(bool ac : {true, false}){
        LSGrid g = g1;
        const ls2g::CplxVect before = ac ? g.ac_pf(V0, 30, 1e-10) : g.dc_pf(V0, 1, 1e-10);  // a warm solver
        GridDelta::from_grids(g1, g2).apply(g);
        const ls2g::CplxVect V = ac ? g.ac_pf(V0, 30, 1e-10) : g.dc_pf(V0, 1, 1e-10);
        LSGrid ref = g2;
        const ls2g::CplxVect V_ref = ac ? ref.ac_pf(V0, 30, 1e-10) : ref.dc_pf(V0, 1, 1e-10);
        REQUIRE(V.size() == V_ref.size());
        REQUIRE(V.size() > 0);
        CHECK((V_ref - before).cwiseAbs().maxCoeff() > 1e-6);
        CHECK((V - V_ref).cwiseAbs().maxCoeff() < 1e-10);
    }
}
