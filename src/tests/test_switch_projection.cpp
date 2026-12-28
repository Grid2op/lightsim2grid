// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// The projection of the switches onto the elements (LSGrid::project_switches,
// set_switch_open, update_switches): a switch moves, the labels of its
// substation are recomputed, and every terminal there goes where its component
// says -- through the same mutators a topology-vector action uses, so the bus
// counts, the change flags and the powerflow are the ones that action would
// have produced.

#include <cmath>
#include <stdexcept>
#include <vector>

#include <random>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "LSGrid.hpp"
#include "grid_delta/GridDelta.hpp"
#include "light_env/topo_action.hpp"
#include "slack_helpers.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using ls2g::AlgoControl;
using ls2g::CplxVect;
using ls2g::GridDelta;
using ls2g::IntVect;
using ls2g::LSGrid;
using ls2g::RealVect;
using ls2g::SwitchKind;
using ls2g::TerminalKind;
using ls2g::TopologyKind;
using ls2g::cplx_type;
using ls2g::real_type;

namespace {

using BoolArr = Eigen::Array<bool, Eigen::Dynamic, Eigen::RowMajor>;
using IntArr = Eigen::Array<int, Eigen::Dynamic, Eigen::RowMajor>;

IntVect ivec(std::initializer_list<int> values)
{
    IntVect res(static_cast<Eigen::Index>(values.size()));
    Eigen::Index i = 0;
    for(const int v : values) res(i++) = v;
    return res;
}

// Three substations of two busbars (buses s and s+3), a slack generator in
// substation 0, lines 0-1, 1-2 and a second 0-1, a load in substation 2; wired
// for update_topo (pos_topo_vect: load 0, gen 1, line ends 1 at 2-4, ends 2 at
// 5-7). The detailed topology, switches numbered grid-wide in this order:
//   sub 0 (6 nodes): sections A (node 0) and B (node 1)
//     0: coupler A-B, open        1: gen (node 2) -> A, closed
//     2: gen -> B, open           3: line 0 bay (node 3) -> A, closed
//     4: line 0 bay -> B, open    5: internal connection bay <-> terminal (node 4)
//     6: line 2 end 1 (node 5) -> A, closed (its only way in: A stays live)
//   sub 1 (4 nodes): one section (node 0)
//     7: line 0 end 2 (node 1) breaker, closed   8: line 1 end 1 (node 2) breaker, closed
//     9: line 2 end 2 (node 3) breaker, closed
//   sub 2 (3 nodes): one section (node 0)
//     10: load (node 1) breaker, closed          11: line 1 end 2 (node 2) breaker, closed
// In this state every element is exactly where the plain grid put it: gen,
// line 0 and line 2 on bus 0, line 1 on 1-2, load on bus 2.
LSGrid make_switch_grid()
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    RealVect bus_vn_kv = RealVect::Constant(6, 138.);
    grid.init_bus(3, 2, bus_vn_kv, 0, 0);
    RealVect branch_r(3), branch_x(3);
    branch_r << 0.01, 0.01, 0.02;
    branch_x << 0.1, 0.1, 0.2;
    grid.init_powerlines(branch_r, branch_x, CplxVect::Zero(3), ivec({0, 1, 0}), ivec({1, 2, 1}));
    RealVect load_p(1), load_q(1);
    load_p << 50.;
    load_q << 10.;
    grid.init_loads(load_p, load_q, ivec({2}));
    RealVect gen_p(1), gen_v(1), gen_min_q(1), gen_max_q(1);
    gen_p << 0.;
    gen_v << 1.02;
    gen_min_q << -1000.;
    gen_max_q << 1000.;
    grid.init_generators(gen_p, gen_v, gen_min_q, gen_max_q, ivec({0}));
    ls2g_test::join_slack_gen(grid, 0, 1.);

    grid.set_load_to_subid(ivec({2}));
    grid.set_gen_to_subid(ivec({0}));
    grid.set_line_to_sub1_id(ivec({0, 1, 0}));
    grid.set_line_to_sub2_id(ivec({1, 2, 1}));
    grid.set_load_pos_topo_vect(ivec({0}));
    grid.set_gen_pos_topo_vect(ivec({1}));
    grid.set_line_pos1_topo_vect(ivec({2, 3, 4}));
    grid.set_line_pos2_topo_vect(ivec({5, 6, 7}));

    const int B = static_cast<int>(SwitchKind::BREAKER);
    const int D = static_cast<int>(SwitchKind::DISCONNECTOR);
    const int I = static_cast<int>(SwitchKind::INTERNAL_CONNECTION);
    grid.init_detailed_topology(
        ivec({6, 4, 3}),
        ivec({0, 0, 1, 2}), ivec({0, 1, 0, 0}),
        ivec({0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2}),
        ivec({0, 2, 2, 3, 3, 4, 5, 1, 2, 3, 1, 2}),
        ivec({1, 0, 1, 0, 1, 3, 0, 0, 0, 0, 0, 0}),
        {B, D, D, D, D, I, D, B, B, B, B, B},
        {true, false, true, false, true, false, false, false, false, false, false, false},
        {true, false, false, false, false, false, false, true, true, true, true, true});
    grid.set_load_to_node_id(ivec({1}));
    grid.set_gen_to_node_id(ivec({2}));
    grid.set_line_to_node1_id(ivec({4, 2, 5}));
    grid.set_line_to_node2_id(ivec({1, 2, 3}));
    return grid;
}

CplxVect flat_start(const LSGrid & grid)
{
    return CplxVect::Constant(static_cast<Eigen::Index>(grid.total_bus()), cplx_type(grid.get_init_vm_pu(), 0.));
}

void solve_and_settle(LSGrid & grid)
{
    REQUIRE(grid.dc_pf(flat_start(grid), 30, 1e-10).size() > 0);
    REQUIRE(grid.ac_pf(flat_start(grid), 30, 1e-10).size() > 0);
    grid.unset_changes();
}

std::vector<bool> flags_of(const AlgoControl & c)
{
    return {c.has_dimension_changed(), c.has_pv_changed(), c.has_pq_changed(),
            c.has_slack_participate_changed(), c.need_reset_solver(), c.need_recompute_sbus(),
            c.need_recompute_ybus(), c.has_slack_weight_changed(), c.has_v_changed(),
            c.has_ybus_some_coeffs_zero(), c.has_one_el_changed_bus(), c.has_voltage_control_changed()};
}

void require_same_flags(const LSGrid & a, const LSGrid & b)
{
    CHECK(flags_of(a.get_ac_algo_controler()) == flags_of(b.get_ac_algo_controler()));
    CHECK(flags_of(a.get_dc_algo_controler()) == flags_of(b.get_dc_algo_controler()));
}

void require_counts_exact(LSGrid & grid, const char * what)
{
    INFO("after: " << what);
    const std::vector<std::size_t> incremental = grid.get_substations().get_nb_elements_per_bus();
    CHECK(grid.get_substations().connected_bus_count_is_exact());
    grid.recompute_bus_element_counts();
    const std::vector<std::size_t> & from_scratch = grid.get_substations().get_nb_elements_per_bus();
    REQUIRE(incremental.size() == from_scratch.size());
    for(std::size_t b = 0; b < from_scratch.size(); ++b){
        INFO("bus " << b);
        CHECK(incremental[b] == from_scratch[b]);
    }
}

// some entries of the grid2op topology vector, the rest untouched
void set_topo(LSGrid & grid, std::initializer_list<int> positions, std::initializer_list<int> local_buses)
{
    BoolArr changed = BoolArr::Constant(8, false);
    IntArr values = IntArr::Zero(8);
    auto it_bus = local_buses.begin();
    for(const int pos : positions){ changed(pos) = true; values(pos) = *it_bus++; }
    grid.update_topo(changed, values);
}

void set_switches(LSGrid & grid, std::initializer_list<int> ids, std::initializer_list<bool> open)
{
    BoolArr changed = BoolArr::Constant(12, false);
    BoolArr values = BoolArr::Constant(12, false);
    auto it_open = open.begin();
    for(const int id : ids){ changed(id) = true; values(id) = *it_open++; }
    grid.update_switches(changed, values);
}

real_type max_abs_diff(const CplxVect & a, const CplxVect & b)
{
    REQUIRE(a.size() == b.size());
    return (a - b).cwiseAbs().maxCoeff();
}

}  // anonymous namespace

TEST_CASE("projecting a grid already where its switches say changes nothing", "[LSGrid][switches]")
{
    LSGrid grid = make_switch_grid();
    solve_and_settle(grid);
    grid.project_switches();
    CHECK(grid.get_ac_algo_controler().nothing_changed());
    CHECK(grid.get_dc_algo_controler().nothing_changed());
    CHECK(grid.get_generators()[0].bus_id == 0);
    CHECK(grid.get_lines()[0].bus_1_id == 0);
    CHECK(grid.get_lines()[0].bus_2_id == 1);
    CHECK(grid.get_lines()[1].bus_2_id == 2);
    CHECK(grid.get_lines()[2].bus_1_id == 0);
    CHECK(grid.get_lines()[2].bus_2_id == 1);
    CHECK(grid.get_loads()[0].bus_id == 2);
    require_counts_exact(grid, "a no-op projection");
}

TEST_CASE("moving a bay to the other section is the same as the topology-vector action", "[LSGrid][switches]")
{
    // the generator's and line 0's disconnectors to A open, to B close: both now
    // stand on section B, which becomes bus 3 (substation 0, local bus 2); section
    // A keeps line 2's end and stays bus 0
    LSGrid by_switch = make_switch_grid();
    LSGrid by_topo = make_switch_grid();
    solve_and_settle(by_switch);
    solve_and_settle(by_topo);

    set_switches(by_switch, {1, 2, 3, 4}, {true, false, true, false});
    set_topo(by_topo, {1, 2}, {2, 2});

    CHECK(by_switch.get_generators()[0].bus_id == 3);
    CHECK(by_switch.get_generators()[0].connected);
    CHECK(by_switch.get_lines()[0].bus_1_id == 3);
    CHECK(by_switch.get_lines()[2].bus_1_id == 0);
    CHECK(by_switch.get_substation_topology(0).nb_buses() == 2);
    CHECK(by_switch.get_node_bus()(0) == 0);
    CHECK(by_switch.get_node_bus()(1) == 3);
    CHECK(by_switch.get_busbar_sections()[0].bus_id == 0);
    CHECK(by_switch.get_busbar_sections()[1].bus_id == 3);
    CHECK(by_topo.get_generators()[0].bus_id == 3);
    CHECK(by_topo.get_lines()[0].bus_1_id == 3);
    require_same_flags(by_switch, by_topo);
    require_counts_exact(by_switch, "bay moved by switches");

    // and the two grids solve to the same voltages
    const CplxVect v_switch = by_switch.ac_pf(flat_start(by_switch), 30, 1e-10);
    const CplxVect v_topo = by_topo.ac_pf(flat_start(by_topo), 30, 1e-10);
    REQUIRE(v_switch.size() > 0);
    REQUIRE(v_topo.size() > 0);
    CHECK(max_abs_diff(v_switch, v_topo) < 1e-12);
    // bus 3 is live, and bus 0 still is (line 2's end)
    CHECK(by_switch.get_substations().is_bus_connected(ls2g::GridModelBusId(3)));
    CHECK(by_switch.get_substations().is_bus_connected(ls2g::GridModelBusId(0)));

    SECTION("closing the coupler merges the sections back into one bus")
    {
        by_switch.unset_changes();
        CHECK(by_switch.set_switch_open(0, false));
        CHECK(by_switch.get_substation_topology(0).nb_buses() == 1);
        // section A comes first in the numbering: the merged bus is bus 0
        CHECK(by_switch.get_generators()[0].bus_id == 0);
        CHECK(by_switch.get_lines()[0].bus_1_id == 0);
        CHECK(by_switch.get_busbar_sections()[1].bus_id == 0);
        CHECK(by_switch.get_ac_algo_controler().has_dimension_changed());  // bus 3 left
        require_counts_exact(by_switch, "coupler closed");
        CHECK(by_switch.ac_pf(flat_start(by_switch), 30, 1e-10).size() > 0);
    }
}

TEST_CASE("opening a feeder's breaker disconnects it, like the topology-vector action", "[LSGrid][switches]")
{
    LSGrid by_switch = make_switch_grid();
    LSGrid by_topo = make_switch_grid();
    solve_and_settle(by_switch);
    solve_and_settle(by_topo);

    CHECK(by_switch.set_switch_open(10, true));
    set_topo(by_topo, {0}, {-1});

    CHECK_FALSE(by_switch.get_loads()[0].connected);
    CHECK(by_switch.get_loads()[0].bus_id == -1);
    // its section keeps line 1's end: still a bus
    CHECK(by_switch.get_busbar_sections()[3].connected);
    CHECK(by_switch.get_lines()[1].bus_2_id == 2);
    require_same_flags(by_switch, by_topo);
    require_counts_exact(by_switch, "load breaker opened");
    CHECK(max_abs_diff(by_switch.ac_pf(flat_start(by_switch), 30, 1e-10),
                       by_topo.ac_pf(flat_start(by_topo), 30, 1e-10)) < 1e-12);

    SECTION("closing it again brings the load back onto its bus")
    {
        by_switch.unset_changes();
        CHECK(by_switch.set_switch_open(10, false));
        CHECK(by_switch.get_loads()[0].connected);
        CHECK(by_switch.get_loads()[0].bus_id == 2);
        require_counts_exact(by_switch, "load breaker closed");
    }
    SECTION("a switch already in that position does not move")
    {
        by_switch.unset_changes();
        CHECK_FALSE(by_switch.set_switch_open(10, true));
        CHECK(by_switch.get_ac_algo_controler().nothing_changed());
    }
}

TEST_CASE("opening a line end's breaker: synched ends drop the line, unsynched leave it half-open", "[LSGrid][switches]")
{
    SECTION("synched (the default): both ends off, like the topology vector")
    {
        LSGrid by_switch = make_switch_grid();
        LSGrid by_topo = make_switch_grid();
        solve_and_settle(by_switch);
        solve_and_settle(by_topo);
        CHECK(by_switch.set_switch_open(7, true));
        set_topo(by_topo, {5}, {-1});
        CHECK_FALSE(by_switch.get_lines()[0].connected_global);
        CHECK_FALSE(by_switch.get_lines()[0].connected_1);
        CHECK_FALSE(by_switch.get_lines()[0].connected_2);
        require_same_flags(by_switch, by_topo);
        require_counts_exact(by_switch, "synched line end opened");
        CHECK(max_abs_diff(by_switch.ac_pf(flat_start(by_switch), 30, 1e-10),
                           by_topo.ac_pf(flat_start(by_topo), 30, 1e-10)) < 1e-12);
        by_switch.unset_changes();
        CHECK(by_switch.set_switch_open(7, false));
        CHECK(by_switch.get_lines()[0].connected_global);
        CHECK(by_switch.get_lines()[0].bus_1_id == 0);
        CHECK(by_switch.get_lines()[0].bus_2_id == 1);
        require_counts_exact(by_switch, "synched line end closed again");
        CHECK(by_switch.ac_pf(flat_start(by_switch), 30, 1e-10).size() > 0);
    }
    SECTION("unsynched: the line stays on with its far end open")
    {
        LSGrid grid = make_switch_grid();
        grid.set_synch_status_both_side(false);
        solve_and_settle(grid);
        CHECK(grid.set_switch_open(7, true));
        CHECK(grid.get_lines()[0].connected_global);
        CHECK(grid.get_lines()[0].connected_1);
        CHECK_FALSE(grid.get_lines()[0].connected_2);
        CHECK(grid.get_lines()[0].bus_1_id == 0);
        require_counts_exact(grid, "unsynched line end opened");
    }
}

TEST_CASE("only the substations whose switches moved are projected", "[LSGrid][switches]")
{
    LSGrid grid = make_switch_grid();
    solve_and_settle(grid);
    // an action on the buses of substation 0: the generator has no breaker
    grid.deactivate_gen(0);
    REQUIRE_FALSE(grid.get_generators()[0].connected);
    // a switch move in substation 2 leaves it alone
    CHECK(grid.set_switch_open(10, true));
    CHECK_FALSE(grid.get_generators()[0].connected);
    CHECK_FALSE(grid.get_loads()[0].connected);
    require_counts_exact(grid, "switch elsewhere");
    // nor does a projection of the whole grid; going back to the switches there does
    grid.project_switches();
    CHECK_FALSE(grid.get_generators()[0].connected);
    grid.set_substation_topology_kind(0, TopologyKind::NODE_BREAKER);
    CHECK(grid.get_generators()[0].connected);
    CHECK(grid.get_generators()[0].bus_id == 0);
    CHECK_FALSE(grid.get_loads()[0].connected);  // its breaker is still open
    require_counts_exact(grid, "whole projection");
}

TEST_CASE("the switch positions and the projected elements survive copy and state", "[LSGrid][switches][serialization]")
{
    LSGrid grid = make_switch_grid();
    set_switches(grid, {1, 2, 3, 4}, {true, false, true, false});
    REQUIRE(grid.get_generators()[0].bus_id == 3);
    const IntVect node_bus = grid.get_node_bus();

    SECTION("copy")
    {
        LSGrid copied = grid.copy();
        CHECK(copied.get_node_bus() == node_bus);
        CHECK(copied.get_generators()[0].bus_id == 3);
        CHECK(copied.get_switches()[1].open);
        CHECK_FALSE(copied.get_switches()[2].open);
        // and they keep behaving the same afterwards
        CHECK(copied.set_switch_open(0, false));
        CHECK(grid.set_switch_open(0, false));
        CHECK(copied.get_node_bus() == grid.get_node_bus());
        CHECK(copied.get_generators()[0].bus_id == grid.get_generators()[0].bus_id);
    }
    SECTION("get_state / set_state")
    {
        LSGrid::StateRes state = grid.get_state();
        LSGrid restored;
        restored.set_state(state);
        // a restored grid starts with its bus counts disarmed (recounted before any
        // use); arm them here so the exactness check below has something to compare
        restored.recompute_bus_element_counts();
        CHECK(restored.get_node_bus() == node_bus);
        CHECK(restored.get_generators()[0].bus_id == 3);
        CHECK(restored.get_switches()[1].open);
        CHECK(restored.set_switch_open(0, false));
        CHECK(restored.get_generators()[0].bus_id == 0);
        require_counts_exact(restored, "restored then switched");
        CHECK(restored.ac_pf(flat_start(restored), 30, 1e-10).size() > 0);
    }
}

TEST_CASE("the busbar sections read their bus' voltage after a powerflow", "[LSGrid][switches]")
{
    LSGrid grid = make_switch_grid();
    CHECK_FALSE(grid.get_busbar_sections()[0].has_res);
    REQUIRE(grid.ac_pf(flat_start(grid), 30, 1e-10).size() > 0);
    const RealVect vm = grid.get_Vm();
    const RealVect va = grid.get_Va();
    const auto sections = grid.get_busbar_sections();
    REQUIRE(sections[0].has_res);
    CHECK(sections[0].bus_id == 0);
    CHECK(std::abs(sections[0].res_v_kv - vm(0) * 138.) < 1e-9);
    CHECK(std::abs(sections[0].res_theta_deg - va(0) * ls2g::BaseConstants::my_180_pi_) < 1e-9);
    CHECK(sections[2].bus_id == 1);
    CHECK(std::abs(sections[2].res_v_kv - vm(1) * 138.) < 1e-9);
    // section B is in no valid component: no voltage to report
    CHECK_FALSE(sections[1].connected);
    CHECK(std::isnan(sections[1].res_v_kv));
}

TEST_CASE("a preview gives what update_switches does, and leaves the grid as it is", "[LSGrid][switches]")
{
    LSGrid grid = make_switch_grid();
    solve_and_settle(grid);
    BoolArr changed = BoolArr::Constant(12, false);
    BoolArr open = BoolArr::Constant(12, false);
    const auto bus_of = [](const std::vector<ls2g::TerminalTarget> & targets, TerminalKind kind, int el_id){
        for(const auto & t : targets) if(t.kind == kind && t.el_id == el_id) return t.local_bus;
        return -100;  // not listed
    };

    SECTION("a bay moved to the other section")
    {
        for(const int id : {1, 2, 3, 4}) changed(id) = true;
        open(1) = true;
        open(3) = true;
        const auto targets = grid.preview_switches(changed, open);
        CHECK(targets.size() == 5);  // the generator, both ends of lines 0 and 2
        CHECK(bus_of(targets, TerminalKind::GEN, 0) == 2);
        CHECK(bus_of(targets, TerminalKind::LINE_SIDE_1, 0) == 2);
        CHECK(bus_of(targets, TerminalKind::LINE_SIDE_2, 0) == 1);
        CHECK(bus_of(targets, TerminalKind::LINE_SIDE_1, 2) == 1);
        // nothing moved, nothing flagged
        CHECK(grid.get_ac_algo_controler().nothing_changed());
        CHECK_FALSE(grid.get_switches()[1].open);
        CHECK(grid.get_generators()[0].bus_id == 0);
        CHECK(grid.get_node_bus()(1) == -1);
    }
    SECTION("one end off: both are, unless the ends are not synched")
    {
        changed(7) = true;
        open(7) = true;
        CHECK(bus_of(grid.preview_switches(changed, open), TerminalKind::LINE_SIDE_1, 0) == -1);
        CHECK(bus_of(grid.preview_switches(changed, open), TerminalKind::LINE_SIDE_2, 0) == -1);
        grid.set_synch_status_both_side(false);
        CHECK(bus_of(grid.preview_switches(changed, open), TerminalKind::LINE_SIDE_1, 0) == 1);
        CHECK(bus_of(grid.preview_switches(changed, open), TerminalKind::LINE_SIDE_2, 0) == -1);
    }
}

TEST_CASE("switch positions that make too many buses leave the grid as it was", "[LSGrid][switches]")
{
    // one busbar per substation: section B cannot become a second bus
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(1, 1, RealVect::Constant(1, 138.), 0, 0);
    grid.init_loads(RealVect::Constant(2, 1.), RealVect::Zero(2), ivec({0, 0}));
    grid.set_load_to_subid(ivec({0, 0}));
    const int B = static_cast<int>(SwitchKind::BREAKER);
    grid.init_detailed_topology(ivec({4}), ivec({0, 0}), ivec({0, 1}), ivec({0, 0, 0}), ivec({0, 2, 3}), ivec({1, 0, 1}),
                                {B, B, B}, {false, false, false}, {true, true, true});
    grid.set_load_to_node_id(ivec({2, 3}));
    grid.project_switches();
    CHECK_THROWS_MATCHES(grid.set_switch_open(0, true), std::runtime_error, MessageMatches(ContainsSubstring("nmax_busbar_per_sub")));
    CHECK_FALSE(grid.get_switches()[0].open);
    CHECK(grid.get_loads()[1].bus_id == 0);
    CHECK(grid.set_switch_open(2, true));  // and it still works
    CHECK_FALSE(grid.get_loads()[1].connected);
}

TEST_CASE("update_switches refuses what it cannot apply", "[LSGrid][switches]")
{
    SECTION("no detailed topology")
    {
        LSGrid grid;
        grid.set_sn_mva(100.);
        grid.set_init_vm_pu(1.0);
        RealVect vn = RealVect::Constant(2, 138.);
        grid.init_bus(2, 1, vn, 0, 0);
        BoolArr none(0);
        CHECK_THROWS_MATCHES(grid.update_switches(none, none), std::runtime_error,
                             MessageMatches(ContainsSubstring("no detailed topology")));
        CHECK_THROWS_AS(grid.set_switch_open(0, true), std::runtime_error);
        CHECK_THROWS_AS(grid.project_switches(), std::runtime_error);
    }
    SECTION("arrays of the wrong length")
    {
        LSGrid grid = make_switch_grid();
        BoolArr short_arr = BoolArr::Constant(3, false);
        CHECK_THROWS_MATCHES(grid.update_switches(short_arr, short_arr), std::runtime_error,
                             MessageMatches(ContainsSubstring("one entry per switch")));
    }
    SECTION("a bad switch id, and an internal connection")
    {
        LSGrid grid = make_switch_grid();
        solve_and_settle(grid);
        CHECK_THROWS_AS(grid.set_switch_open(12, true), std::out_of_range);
        CHECK_THROWS_MATCHES(grid.set_switch_open(5, true), std::runtime_error,
                             MessageMatches(ContainsSubstring("internal connection")));
        CHECK(grid.get_ac_algo_controler().nothing_changed());
        CHECK(grid.get_lines()[0].bus_1_id == 0);
    }
}

// ---- bus actions on a grid with switches ----

namespace {

const TopologyKind BB = TopologyKind::BUS_BREAKER;
const TopologyKind NB = TopologyKind::NODE_BREAKER;

std::vector<TopologyKind> kinds_of(const LSGrid & grid)
{
    std::vector<TopologyKind> res;
    for(int sub_id = 0; sub_id < 3; ++sub_id) res.push_back(grid.get_substation_topology_kind(sub_id));
    return res;
}

std::vector<int> open_switches(const LSGrid & grid)
{
    std::vector<int> res;
    for(const auto & sw : grid.get_switches()) if(sw.open) res.push_back(sw.id);
    return res;
}

// the bus of every terminal, -1: disconnected
std::vector<int> buses_of(const LSGrid & grid)
{
    std::vector<int> res;
    const auto & load = grid.get_loads()[0];
    res.push_back(load.connected ? load.bus_id : -1);
    const auto & gen = grid.get_generators()[0];
    res.push_back(gen.connected ? gen.bus_id : -1);
    for(const auto & line : grid.get_lines()){
        res.push_back(line.connected_1 ? line.bus_1_id : -1);
        res.push_back(line.connected_2 ? line.bus_2_id : -1);
    }
    return res;
}

// what the topology vector asks: position -> local bus
void update_topo(LSGrid & grid, const std::vector<std::pair<int, int> > & entries)
{
    BoolArr changed = BoolArr::Constant(8, false);
    IntArr values = IntArr::Constant(8, 0);
    for(const auto & el : entries){
        changed(el.first) = true;
        values(el.first) = el.second;
    }
    grid.update_topo(changed, values);
}

const std::vector<int> START_OPEN{0, 2, 4};

}  // namespace

TEST_CASE("the breakers of a terminal", "[LSGrid][switches][bus_actions]")
{
    LSGrid grid = make_switch_grid();
    CHECK(grid.get_own_breakers(TerminalKind::LOAD, 0) == std::vector<int>{10});
    CHECK(grid.get_own_breakers(TerminalKind::LINE_SIDE_1, 1) == std::vector<int>{8});
    CHECK(grid.get_own_breakers(TerminalKind::LINE_SIDE_2, 1) == std::vector<int>{11});
    // disconnectors only on the way to the sections
    CHECK(grid.get_own_breakers(TerminalKind::GEN, 0).empty());
    CHECK(grid.get_own_breakers(TerminalKind::LINE_SIDE_1, 0).empty());
    // they do not depend on the positions
    grid.set_switch_open(10, true);
    CHECK(grid.get_own_breakers(TerminalKind::LOAD, 0) == std::vector<int>{10});
    CHECK_THROWS(grid.get_own_breakers(TerminalKind::LOAD, 1));
}

TEST_CASE("disconnecting an element opens its breakers", "[LSGrid][switches][bus_actions]")
{
    LSGrid grid = make_switch_grid();
    solve_and_settle(grid);
    const auto start = buses_of(grid);

    SECTION("a load")
    {
        grid.deactivate_load(0);
        CHECK(grid.get_switches()[10].open);
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, NB});
        grid.project_switches();
        CHECK_FALSE(grid.get_loads()[0].connected);
        require_counts_exact(grid, "load off");
        grid.reactivate_load(0);
        CHECK(open_switches(grid) == START_OPEN);
        CHECK(buses_of(grid) == start);
        require_counts_exact(grid, "load on");
    }
    SECTION("a line, both ends")
    {
        grid.deactivate_powerline(1);
        CHECK(open_switches(grid) == std::vector<int>{0, 2, 4, 8, 11});
        // asked again, nothing more happens
        update_topo(grid, {{3, -1}, {6, -1}});
        CHECK(open_switches(grid) == std::vector<int>{0, 2, 4, 8, 11});
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, NB});
        grid.reactivate_powerline(1);
        CHECK(open_switches(grid) == START_OPEN);
        CHECK(buses_of(grid) == start);
    }
    SECTION("a line by one end: the other keeps its breakers")
    {
        grid.deactivate_powerline_side2(1);
        CHECK(open_switches(grid) == std::vector<int>{0, 2, 4, 11});
        CHECK_FALSE(grid.get_lines()[1].connected_1);
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, NB});
        grid.set_switch_open(11, false);
        CHECK(buses_of(grid) == start);
    }
    SECTION("a line that is off already")
    {
        grid.set_switch_open(11, true);
        // the state said again: end 1 is still connected by its switches
        update_topo(grid, {{3, -1}, {6, -1}});
        CHECK(open_switches(grid) == std::vector<int>{0, 2, 4, 11});
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, NB});
        // disconnected explicitly: closing the switch does not bring it back
        grid.deactivate_powerline(1);
        CHECK(open_switches(grid) == std::vector<int>{0, 2, 4, 8, 11});
        grid.set_switch_open(11, false);
        CHECK_FALSE(grid.get_lines()[1].connected_2);
    }
    SECTION("the same with ends that are not synched")
    {
        grid.set_synch_status_both_side(false);
        update_topo(grid, {{6, -1}});
        CHECK(open_switches(grid) == std::vector<int>{0, 2, 4, 11});
        CHECK(grid.get_lines()[1].connected_1);
        CHECK_FALSE(grid.get_lines()[1].connected_2);
    }
    SECTION("reconnected with its other end, an end without a breaker leaves its switches")
    {
        grid.set_switch_open(3, true);  // the disconnector of line 0, end 1
        CHECK_FALSE(grid.get_lines()[0].connected_2);
        grid.reactivate_powerline_side2(0);
        CHECK(buses_of(grid) == start);
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{BB, NB, NB});
        CHECK(grid.get_switches()[3].open);
    }
    SECTION("through an action, as one")
    {
        ls2g::TopoAction action;
        grid.set_max_nb_bus_per_sub(2);
        action.set_line_status(1, -1);
        action.add_element(ls2g::ElementType::load, 0, -1);
        action.check_validity(grid);
        action.apply_to_gridmodel(grid);
        CHECK(open_switches(grid) == std::vector<int>{0, 2, 4, 8, 10, 11});
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, NB});
    }
}

TEST_CASE("without breakers, or when a bus is named, a substation leaves its switches", "[LSGrid][switches][bus_actions]")
{
    LSGrid grid = make_switch_grid();
    solve_and_settle(grid);
    const auto start = buses_of(grid);

    SECTION("a generator without a breaker")
    {
        grid.deactivate_gen(0);
        CHECK(open_switches(grid) == START_OPEN);
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{BB, NB, NB});
        CHECK(grid.get_node_bus()(0) == -1);
        CHECK(grid.get_busbar_sections()[0].bus_id == 0);  // the bus it had on its switches
        CHECK(grid.get_substations()[0].topology_kind == BB);
        grid.reactivate_gen(0);
        CHECK(buses_of(grid) == start);
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{BB, NB, NB});
        grid.set_substation_topology_kind(0, NB);
        CHECK(buses_of(grid) == start);
        CHECK(grid.get_node_bus()(0) == 0);
    }
    SECTION("a line with a breaker at one end only: both substations")
    {
        grid.deactivate_powerline(0);
        CHECK(open_switches(grid) == START_OPEN);
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{BB, BB, NB});
        // the end that has one, alone
        LSGrid other = make_switch_grid();
        other.deactivate_powerline_side2(0);
        CHECK(open_switches(other) == std::vector<int>{0, 2, 4, 7});
        CHECK(kinds_of(other) == std::vector<TopologyKind>{NB, NB, NB});
    }
    SECTION("a bus that is the one of the switches changes nothing")
    {
        update_topo(grid, {{0, 1}, {1, 1}, {2, 1}, {5, 1}, {3, 1}, {6, 1}});
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, NB});
        grid.change_bus_load(0, ls2g::GridModelBusId(2));
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, NB});
        CHECK(grid.get_ac_algo_controler().nothing_changed());
    }
    SECTION("another bus, with a disconnection in the same substation")
    {
        update_topo(grid, {{0, -1}, {6, 2}});
        CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, BB});
        CHECK(open_switches(grid) == START_OPEN);  // the load is off by its bus
        CHECK_FALSE(grid.get_loads()[0].connected);
        CHECK(grid.get_lines()[1].bus_2_id == 5);
        require_counts_exact(grid, "mixed action");
        // the projections elsewhere, and of the whole grid, leave it alone
        grid.set_switch_open(8, true);
        CHECK_FALSE(grid.get_lines()[1].connected_2);
        grid.set_switch_open(8, false);
        grid.project_switches();
        CHECK(grid.get_lines()[1].bus_2_id == 5);
        CHECK_FALSE(grid.get_loads()[0].connected);
        // back to the switches, the bus actions are dropped
        grid.set_substation_topology_kind(2, NB);
        CHECK(buses_of(grid) == start);
    }
    SECTION("a refused action leaves consistent substations")
    {
        BoolArr changed = BoolArr::Constant(8, true);
        IntArr values = IntArr::Constant(8, 2);
        values(7) = 3;  // no such bus, seen last
        CHECK_THROWS(grid.update_topo(changed, values));
        const auto buses = buses_of(grid);
        grid.project_switches();
        CHECK(buses_of(grid) == buses);
    }
}

TEST_CASE("a switch action on a substation off its switches sets them all", "[LSGrid][switches][bus_actions]")
{
    LSGrid grid = make_switch_grid();
    solve_and_settle(grid);
    const auto start = buses_of(grid);
    grid.set_substation_topology_kind(1, BB);
    CHECK(buses_of(grid) == start);
    CHECK(grid.get_ac_algo_controler().nothing_changed());
    CHECK_THROWS_MATCHES(grid.set_switch_open(7, true), std::runtime_error, MessageMatches(ContainsSubstring("BUS_BREAKER")));

    BoolArr changed = BoolArr::Constant(12, false);
    BoolArr open = BoolArr::Constant(12, false);
    changed(7) = changed(8) = true;
    changed(10) = open(10) = true;  // in another substation: refused with the rest
    CHECK_THROWS(grid.update_switches(changed, open));
    CHECK_THROWS(grid.preview_switches(changed, open));
    CHECK_FALSE(grid.get_switches()[10].open);
    CHECK(buses_of(grid) == start);
    changed(9) = true;
    CHECK(grid.preview_switches(changed, open).size() == 7);
    CHECK(grid.get_substation_topology_kind(1) == BB);
    grid.update_switches(changed, open);
    CHECK(kinds_of(grid) == std::vector<TopologyKind>{NB, NB, NB});
    CHECK_FALSE(grid.get_loads()[0].connected);

    // without counting the internal connection of substation 0
    grid.set_substation_topology_kind(0, BB);
    changed = BoolArr::Constant(12, false);
    for(const int sw : {0, 1, 2, 3, 4, 6}) changed(sw) = true;
    open(2) = open(4) = open(0) = true;
    grid.update_switches(changed, open);
    CHECK(grid.get_substation_topology_kind(0) == NB);
}

TEST_CASE("a line put off by a switch comes back at the end that has none", "[LSGrid][switches][bus_actions]")
{
    LSGrid grid = make_switch_grid();
    solve_and_settle(grid);
    // end 1 of line 1 moved to the second bus of substation 1, off its switches
    grid.change_bus1_powerline(1, ls2g::GridModelBusId(4));
    grid.change_bus2_powerline(0, ls2g::GridModelBusId(4));
    REQUIRE(kinds_of(grid) == std::vector<TopologyKind>{NB, BB, NB});
    const auto before = buses_of(grid);
    grid.set_switch_open(11, true);
    CHECK_FALSE(grid.get_lines()[1].connected_1);

    SECTION("by itself")
    {
        grid.set_switch_open(11, false);
        CHECK(buses_of(grid) == before);
    }
    SECTION("in a copy and a restored grid")
    {
        LSGrid copied = grid.copy();
        copied.set_switch_open(11, false);
        CHECK(buses_of(copied) == before);
        LSGrid::StateRes state = grid.get_state();
        LSGrid restored;
        restored.set_state(state);
        CHECK(kinds_of(restored) == kinds_of(grid));
        restored.set_switch_open(11, false);
        CHECK(buses_of(restored) == before);
        // a file that contradicts itself is refused
        std::get<LSGrid::HELD_OFF_ID>(state) = {static_cast<int>(TerminalKind::LOAD), 0};
        CHECK_THROWS(restored.set_state(state));
        std::get<LSGrid::HELD_OFF_ID>(state) = {static_cast<int>(TerminalKind::LINE_SIDE_1), 12};
        CHECK_THROWS(restored.set_state(state));
        std::get<LSGrid::HELD_OFF_ID>(state) = {55, 0};
        CHECK_THROWS(restored.set_state(state));
    }
    SECTION("not if it was disconnected in the meantime")
    {
        grid.deactivate_powerline(1);
        grid.set_switch_open(11, false);
        CHECK_FALSE(grid.get_lines()[1].connected_1);
        CHECK_FALSE(grid.get_lines()[1].connected_2);
        grid.reactivate_powerline(1);
        CHECK(buses_of(grid) == before);
    }
}

TEST_CASE("random bus and switch actions never disagree with the switches", "[LSGrid][switches][bus_actions]")
{
    std::mt19937 rng(0);
    const auto draw = [&](int n){ return static_cast<int>(rng() % static_cast<unsigned>(n)); };
    for(int run = 0; run < 60; ++run){
        LSGrid grid = make_switch_grid();
        const bool synched = run % 2 == 0;
        grid.set_synch_status_both_side(synched);
        grid.set_projection_discards_same_bus_branches(run % 3 == 0);
        grid.recompute_bus_element_counts();  // armed, or there is nothing to compare
        for(int step = 0; step < 40; ++step){
            const int action = draw(9);
            const int line = draw(3);
            INFO("run " << run << ", step " << step << ", action " << action << ", line " << line);
            switch(action){
                case 0:
                case 1:
                {
                    const int sw = draw(12);
                    if(sw == 5) break;
                    const int sub_id = grid.get_switches()[sw].sub_id;
                    if(grid.get_substation_topology_kind(sub_id) == BB) CHECK_THROWS(grid.set_switch_open(sw, true));
                    else grid.set_switch_open(sw, draw(2) == 0);
                    break;
                }
                case 2:
                    grid.deactivate_load(0);
                    CHECK(buses_of(grid)[0] == -1);
                    break;
                case 3:
                    grid.reactivate_load(0);
                    // (its breaker closed, unless its section is on no bus)
                    CHECK_FALSE((grid.get_substation_topology_kind(2) == BB && buses_of(grid)[0] == -1));
                    break;
                case 4:
                    grid.deactivate_powerline(line);
                    CHECK(buses_of(grid)[2 + 2 * line] == -1);
                    CHECK(buses_of(grid)[3 + 2 * line] == -1);
                    break;
                case 5: grid.reactivate_powerline(line); break;
                case 6:
                {
                    const int bus = 1 + draw(2);
                    update_topo(grid, {{2 + line, bus}, {1, 1 + draw(2)}});
                    if(!grid.get_projection_discards_same_bus_branches()){
                        CHECK(buses_of(grid)[2 + 2 * line] == (line == 1 ? 1 : 0) + 3 * (bus - 1));
                    }
                    break;
                }
                case 7:
                    if(draw(2)) grid.deactivate_powerline_side1(line);
                    else grid.reactivate_powerline_side2(line);
                    break;
                case 8: grid.set_substation_topology_kind(draw(3), draw(3) ? NB : BB); break;
                default: break;
            }
            // the elements are where the switches say, in the substations that follow them: a
            // projection of the whole grid moves nothing
            const auto buses = buses_of(grid);
            require_counts_exact(grid, "random action");
            grid.project_switches();
            CHECK(buses_of(grid) == buses);
            // and leaving the switches moves nothing either
            LSGrid copied = grid.copy();
            for(int sub_id = 0; sub_id < 3; ++sub_id) copied.set_substation_topology_kind(sub_id, BB);
            CHECK(buses_of(copied) == buses);
        }
    }
}

// Bus ids are handed out to the live buses of a substation in the order of its busbar sections: with
// the generator and line 0 on section B (bus 3) and line 2 on A (bus 0), opening line 2 leaves A
// alone, and bus 0 is B from then on.
static void both_sections_live(LSGrid & grid)
{
    set_switches(grid, {1, 2, 3, 4}, {true, false, true, false});
    REQUIRE(grid.get_generators()[0].bus_id == 3);
    REQUIRE(grid.get_lines()[2].bus_1_id == 0);
}

TEST_CASE("a regulated busbar section is followed when its bus is renumbered", "[LSGrid][switches][vctrl]")
{
    using ls2g::VoltageRegulatorState;
    LSGrid grid = make_switch_grid();
    both_sections_live(grid);
    grid.set_gen_regulated_element(0, TerminalKind::BUSBAR_SECTION, 1);  // B, the generator's own bus
    solve_and_settle(grid);
    CHECK(grid.get_generators()[0].regulated_bus_id == 3);

    set_switches(grid, {6}, {true});
    REQUIRE(grid.get_generators()[0].bus_id == 0);
    CHECK(grid.get_generators()[0].regulated_bus_id == 0);
    CHECK(grid.get_generators()[0].voltage_regulator_state == VoltageRegulatorState::ON);
    const CplxVect V = grid.ac_pf(flat_start(grid), 30, 1e-10);
    REQUIRE(V.size() > 0);
    CHECK(std::abs(std::abs(V(0)) - 1.02) < 1e-9);

    SECTION("section A, alone, has no bus: suspended until line 2 is back"){
        grid.set_gen_regulated_element(0, TerminalKind::BUSBAR_SECTION, 0);
        CHECK(grid.get_generators()[0].voltage_regulator_state == VoltageRegulatorState::SUSPENDED);
        set_switches(grid, {6}, {false});
        CHECK(grid.get_generators()[0].voltage_regulator_state == VoltageRegulatorState::ON);
        CHECK(grid.get_generators()[0].regulated_bus_id == 0);
        CHECK(grid.get_generators()[0].bus_id == 3);
    }
    SECTION("switches that move nothing raise nothing"){
        solve_and_settle(grid);
        grid.project_switches();
        CHECK(grid.get_ac_algo_controler().nothing_changed());
        CHECK(grid.get_dc_algo_controler().nothing_changed());
    }
}

TEST_CASE("a regulated element that moves raises the flags of the regulation, another one none", "[LSGrid][vctrl]")
{
    LSGrid grid = make_switch_grid();
    grid.set_gen_regulated_element(0, TerminalKind::LOAD, 0);
    solve_and_settle(grid);
    CHECK_FALSE(grid.get_ac_algo_controler().has_pv_changed());
    grid.change_p_load(0, 51.);
    CHECK_FALSE(grid.get_ac_algo_controler().has_pv_changed());
    grid.deactivate_load(0);
    CHECK(grid.get_ac_algo_controler().has_pv_changed());
    CHECK(grid.get_ac_algo_controler().need_recompute_sbus());

    // the regulator is off: nothing to tell, wherever the element goes
    LSGrid off = make_switch_grid();
    off.set_gen_regulated_element(0, TerminalKind::LOAD, 0);
    off.set_gen_voltage_regulator_on(0, false);
    LSGrid local = make_switch_grid();
    local.set_gen_voltage_regulator_on(0, false);
    for(LSGrid * g : {&off, &local}){
        g->unset_changes();
        g->deactivate_load(0);
    }
    require_same_flags(off, local);
}

TEST_CASE("the angle reference when its bus is renumbered", "[LSGrid][switches]")
{
    LSGrid grid = make_switch_grid();
    both_sections_live(grid);
    SECTION("the grid's choice is made again"){
        grid.adopt_angle_ref_bus(0);  // section A
        set_switches(grid, {6}, {true});  // bus 0 is B
        LSGrid fresh = grid.copy();
        CHECK(grid.get_angle_ref_bus() == fresh.choose_angle_ref_bus());
        CHECK(grid.get_ac_algo_controler().has_slack_participate_changed());
    }
    SECTION("and kept while its bus is the same"){
        grid.adopt_angle_ref_bus(3);  // section B
        set_switches(grid, {0}, {false});  // A and B on one bus, 0: bus 3 left the grid
        CHECK(grid.ac_pf(flat_start(grid), 30, 1e-10).size() > 0);
        CHECK(grid.get_angle_ref_bus() != 3);
        LSGrid other = make_switch_grid();
        both_sections_live(other);
        other.adopt_angle_ref_bus(0);
        set_switches(other, {0}, {false});  // bus 0 still holds A
        CHECK(other.get_angle_ref_bus() == 0);
    }
    SECTION("the user's follows its section"){
        CHECK_THROWS_AS(grid.set_angle_ref_bus(3), std::runtime_error);
        grid.set_angle_ref_element(TerminalKind::BUSBAR_SECTION, 1);
        CHECK(grid.get_angle_ref_bus() == 3);
        set_switches(grid, {6}, {true});
        CHECK(grid.get_angle_ref_bus() == 0);
        CHECK(grid.get_angle_ref_bus_by_user());
    }
}

// ---- GridDelta on a grid with switches (field by field against compare_network_input, on random
// pairs of grids: test_grid_delta_switches.py)

TEST_CASE("GridDelta: the switches that move, not the buses that follow", "[LSGrid][switches][grid_delta]")
{
    const LSGrid g1 = make_switch_grid();
    LSGrid g2 = g1.copy();
    set_switches(g2, {1, 2, 3, 4, 10}, {true, false, true, false, true});  // the generator and line 0 on B, the load out
    const GridDelta delta = GridDelta::from_grids(g1, g2);
    for(const auto & section : delta.sections()) CHECK(section.kind == GridDelta::SWITCH);

    LSGrid grid = g1.copy();
    solve_and_settle(grid);
    delta.apply(grid);
    CHECK(grid.get_generators()[0].bus_id == 3);
    CHECK_FALSE(grid.get_loads()[0].connected);
    CHECK(GridDelta::from_grids(grid, g2).empty());
    require_counts_exact(grid, "a delta of switches");
    // on its switches still: the load comes back with its breaker
    set_switches(grid, {10}, {false});
    CHECK(grid.get_loads()[0].connected);
    CHECK(grid.ac_pf(flat_start(grid), 30, 1e-10).size() > 0);
}

TEST_CASE("GridDelta: substations on and off their switches", "[LSGrid][switches][grid_delta]")
{
    const LSGrid g1 = make_switch_grid();
    LSGrid g2 = g1.copy();
    g2.change_bus_load(0, ls2g::GridModelBusId(5));  // no switch leads there
    REQUIRE(g2.get_substation_topology_kind(2) == TopologyKind::BUS_BREAKER);
    for(int way = 0; way < 2; ++way){
        const LSGrid & from = way == 0 ? g1 : g2;
        const LSGrid & to = way == 0 ? g2 : g1;
        LSGrid grid = from.copy();
        GridDelta::from_grids(from, to).apply(grid);
        CHECK(grid.get_loads()[0].bus_id == to.get_loads()[0].bus_id);
        CHECK(grid.get_substation_topology_kind(2) == to.get_substation_topology_kind(2));
        CHECK(GridDelta::from_grids(grid, to).empty());
        require_counts_exact(grid, "a delta on the kind of a substation");
    }
}

TEST_CASE("GridDelta: what a grid with switches refuses leaves it as it was", "[LSGrid][switches][grid_delta]")
{
    const LSGrid g1 = make_switch_grid();
    LSGrid g2 = g1.copy();
    set_switches(g2, {10}, {true});
    const GridDelta delta = GridDelta::from_grids(g1, g2);
    SECTION("another way to project"){
        LSGrid grid = g1.copy();
        grid.set_projection_keeps_main_component(!g1.get_projection_keeps_main_component());
        CHECK_THROWS_WITH(delta.apply(grid), ContainsSubstring("projected"));
        CHECK(grid.get_loads()[0].connected);
    }
    SECTION("an internal connection cannot open"){
        // (as a corrupted file could ask)
        GridDelta::StateRes state = delta.get_state();
        std::get<5>(state).back() = {5};
        GridDelta bad;
        bad.set_state(state);
        LSGrid grid = g1.copy();
        CHECK_THROWS_WITH(bad.apply(grid), ContainsSubstring("internal"));
        CHECK(GridDelta::from_grids(grid, g1).empty());
    }
    SECTION("part of a substation"){
        CHECK_THROWS_WITH(delta.select({}, {{"load", {0}}}, {}, &g1), ContainsSubstring("as a whole"));
        CHECK_THROWS_WITH(delta.select({}, {{"load", {0}}}, {}, nullptr), ContainsSubstring("needs the grid"));
        CHECK(delta.select({}, {}, {2}, &g1) == delta);
        CHECK(delta.drop({}, {}, {2}, &g1).empty());
    }
}
