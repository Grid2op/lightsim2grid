// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// From buses to switches (find_switch_positions, LSGrid::switches_from_buses): the positions found
// put the terminals on the buses asked for, they are found whenever there are some, and few
// switches move. Checked against every combination of positions on small substations.

#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "SwitchSearch.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using ls2g::IntVect;
using ls2g::SubstationTopology;
using ls2g::SwitchKind;
using ls2g::Terminal;
using ls2g::TerminalKind;
using ls2g::find_switch_positions;

namespace {

struct Sub
{
    int nb_nodes = 0;
    std::vector<int> sections;
    std::vector<int> node1, node2;
    std::vector<SwitchKind> kinds;
    std::vector<bool> open;
    std::vector<Terminal> terminals;

    void add_switch(int a, int b, bool is_open, SwitchKind kind = SwitchKind::BREAKER)
    {
        node1.push_back(a);
        node2.push_back(b);
        kinds.push_back(kind);
        open.push_back(is_open);
    }
    void add_terminal(TerminalKind kind, int node)
    {
        terminals.push_back(Terminal{kind, static_cast<int>(terminals.size()), node});
    }
    SubstationTopology make() const
    {
        const auto vect = [](const std::vector<int> & v){ return IntVect(IntVect::Map(v.data(), static_cast<Eigen::Index>(v.size()))); };
        SubstationTopology res;
        res.init(nb_nodes, vect(sections), vect(node1), vect(node2), kinds, open, std::vector<bool>(open.size(), false));
        for(const Terminal & term : terminals) res.add_terminal(term.kind, term.el_id, term.node);
        return res;
    }
};

std::vector<int> buses_of(SubstationTopology & topo)
{
    topo.label(100);
    std::vector<int> res;
    for(const Terminal & term : topo.terminals()) res.push_back(topo.node_bus(term.node));
    return res;
}

std::vector<int> buses_of(const SubstationTopology & topo, const std::vector<bool> & open)
{
    SubstationTopology moved = topo;
    for(int sw = 0; sw < topo.nb_switches(); ++sw){
        if(topo.is_open(sw) != open[static_cast<std::size_t>(sw)]) moved.set_open(sw, open[static_cast<std::size_t>(sw)]);
    }
    return buses_of(moved);
}

// the same groups, whatever their numbers
bool same_groups(const std::vector<int> & a, const std::vector<int> & b)
{
    std::map<int, int> a_to_b, b_to_a;
    for(std::size_t i = 0; i < a.size(); ++i){
        if((a[i] == -1) != (b[i] == -1)) return false;
        if(a[i] == -1) continue;
        if(a_to_b.emplace(a[i], b[i]).first->second != b[i]) return false;
        if(b_to_a.emplace(b[i], a[i]).first->second != a[i]) return false;
    }
    return true;
}

int nb_moved(const SubstationTopology & topo, const std::vector<bool> & open)
{
    int res = 0;
    for(int sw = 0; sw < topo.nb_switches(); ++sw) res += topo.is_open(sw) != open[static_cast<std::size_t>(sw)];
    return res;
}

// the fewest switches to move, trying everything; -1 when nothing works
int fewest_moves(const SubstationTopology & topo, const std::vector<int> & wanted, const std::vector<int> & operable)
{
    int best = -1;
    for(int mask = 0; mask < (1 << operable.size()); ++mask){
        int moves = 0;
        SubstationTopology moved = topo;
        for(std::size_t i = 0; i < operable.size(); ++i){
            if(!((mask >> i) & 1)) continue;
            ++moves;
            moved.set_open(operable[i], !topo.is_open(operable[i]));
        }
        if(best >= 0 && moves >= best) continue;
        if(same_groups(wanted, buses_of(moved))) best = moves;
    }
    return best;
}

// two sections and a coupler (switch 0), and per element a breaker then a disconnector to each section,
// closed on the first one: line 0, line 1, load, generator
Sub two_sections()
{
    Sub sub;
    sub.nb_nodes = 10;
    sub.sections = {0, 1};
    sub.add_switch(0, 1, true);
    const TerminalKind kinds[] = {TerminalKind::LINE_SIDE_1, TerminalKind::LINE_SIDE_1, TerminalKind::LOAD, TerminalKind::GEN};
    for(int i = 0; i < 4; ++i){
        const int bay = 2 + 2 * i;
        sub.add_switch(bay + 1, bay, false);
        sub.add_switch(bay, 0, false, SwitchKind::DISCONNECTOR);
        sub.add_switch(bay, 1, true, SwitchKind::DISCONNECTOR);
        sub.add_terminal(kinds[i], bay + 1);
    }
    return sub;
}

}  // namespace

TEST_CASE("switch search: an element changes busbar section, or goes off", "[SwitchSearch]")
{
    const SubstationTopology topo = two_sections().make();
    const std::vector<bool> now = topo.sw_open();

    SECTION("what the switches give already moves none, whatever the numbers"){
        CHECK(find_switch_positions(topo, {1, 1, 1, 1}) == now);
        CHECK(find_switch_positions(topo, {7, 7, 7, 7}) == now);
    }
    SECTION("two disconnectors for one element"){
        std::vector<bool> expected = now;
        expected[5] = true;
        expected[6] = false;
        CHECK(find_switch_positions(topo, {1, 2, 1, 1}) == expected);
    }
    SECTION("one switch to disconnect it"){
        const std::vector<bool> open = find_switch_positions(topo, {1, 1, -1, 1});
        CHECK(nb_moved(topo, open) == 1);
        CHECK(buses_of(topo, open) == std::vector<int>({1, 1, -1, 1}));
    }
    SECTION("a switch that cannot be operated keeps its position"){
        std::vector<bool> operable(now.size(), true);
        operable[6] = false;  // line 1 cannot go on section 1
        const std::vector<bool> open = find_switch_positions(topo, {1, 2, 1, 1}, operable);
        CHECK(open[6] == now[6]);
        CHECK(same_groups(buses_of(topo, open), {1, 2, 1, 1}));  // the others went there
        CHECK(nb_moved(topo, open) == 6);
    }
}

TEST_CASE("switch search: an impossible request says why", "[SwitchSearch]")
{
    const auto refused = [](const Sub & sub, const std::vector<int> & wanted, const std::string & why){
        CHECK_THROWS_MATCHES(find_switch_positions(sub.make(), wanted, {}, 3), std::runtime_error,
                             MessageMatches(ContainsSubstring(why) && ContainsSubstring("substation 3")));
    };
    SECTION("more buses than what holds them"){
        refused(two_sections(), {1, 2, 3, 4}, "none was found");
    }
    SECTION("two elements nothing separates"){
        Sub sub = two_sections();
        sub.add_switch(3, 7, false, SwitchKind::INTERNAL_CONNECTION);
        refused(sub, {1, 1, 2, 1}, "LINE_SIDE_1 0 and LOAD 2 cannot be separated");
        refused(sub, {-1, 1, -1, 1}, "they are a bus");
    }
    SECTION("an element right on a section"){
        Sub sub = two_sections();
        sub.add_terminal(TerminalKind::SHUNT, 0);
        refused(sub, {1, 1, 1, 1, -1}, "SHUNT 4 cannot be separated from a busbar section");
    }
    SECTION("nothing leads to the others, or to a section"){
        Sub sub = two_sections();
        sub.nb_nodes = 12;
        sub.add_switch(10, 11, true);
        sub.add_terminal(TerminalKind::LOAD, 10);
        refused(sub, {1, 1, 1, 1, 1}, "no path joins LINE_SIDE_1 0 and LOAD 4");
        refused(sub, {1, 1, 1, 1, 2}, "LOAD 4 reaches no busbar section");
    }
    SECTION("a request that makes no sense"){
        const SubstationTopology topo = two_sections().make();
        CHECK_THROWS_AS(find_switch_positions(topo, {1, 1}), std::runtime_error);
        CHECK_THROWS_AS(find_switch_positions(topo, {1, 1, 0, 1}), std::runtime_error);
        CHECK_THROWS_AS(find_switch_positions(topo, {1, 1, 1, 1}, {true}), std::runtime_error);
    }
}

TEST_CASE("switch search: an element on two sections joins them for its bus", "[SwitchSearch]")
{
    // 4 sections. Line 0 can only be with line 1 through load 2, which stands on a node three sections
    // reach; generator 3 has to leave them the right ones
    Sub sub;
    sub.nb_nodes = 12;
    sub.sections = {0, 1, 2, 3};
    sub.add_switch(0, 1, false);
    sub.add_switch(1, 2, false);
    sub.add_switch(4, 5, true);
    sub.add_switch(5, 0, false);
    sub.add_switch(5, 1, true);
    sub.add_switch(6, 7, false);
    sub.add_switch(7, 0, false);
    sub.add_switch(8, 9, false);
    sub.add_switch(9, 2, false);
    sub.add_switch(10, 11, false, SwitchKind::INTERNAL_CONNECTION);
    sub.add_switch(11, 0, true);
    sub.add_switch(11, 1, true);
    sub.add_switch(11, 2, false);
    sub.add_terminal(TerminalKind::LINE_SIDE_1, 4);
    sub.add_terminal(TerminalKind::LINE_SIDE_1, 6);
    sub.add_terminal(TerminalKind::LINE_SIDE_1, 8);
    sub.add_terminal(TerminalKind::LOAD, 10);
    const SubstationTopology topo = sub.make();
    const std::vector<int> wanted = {2, 1, 1, 1};
    CHECK(same_groups(buses_of(topo, find_switch_positions(topo, wanted)), wanted));
}

TEST_CASE("switch search: against every combination of positions", "[SwitchSearch]")
{
    std::mt19937 rng(0);
    // (not a std distribution: they do not draw the same everywhere)
    const auto draw = [&](int nb){ return static_cast<int>(rng() % static_cast<unsigned>(nb)); };
    const TerminalKind kinds[] = {TerminalKind::LOAD, TerminalKind::GEN, TerminalKind::LINE_SIDE_1,
                                  TerminalKind::LINE_SIDE_2, TerminalKind::TRAFO_SIDE_1};
    int nb_possible = 0;
    int nb_impossible = 0;
    int nb_not_fewest = 0;
    for(int round = 0; round < 600; ++round){
        Sub sub;
        if(round % 2 == 0){
            // bays of a breaker and disconnectors around coupled sections
            const int nb_sections = 1 + draw(3);
            sub.nb_nodes = nb_sections;
            for(int s = 0; s < nb_sections; ++s) sub.sections.push_back(s);
            for(int s = 0; s + 1 < nb_sections; ++s) sub.add_switch(s, s + 1, draw(2) == 0);
            while(sub.node1.size() < 7){
                const int bay = sub.nb_nodes++;
                const int terminal = sub.nb_nodes++;
                sub.add_switch(terminal, bay, draw(4) == 0);
                const int on = draw(nb_sections);
                for(int s = 0; s < std::min(nb_sections, 2); ++s) sub.add_switch(bay, (on + s) % nb_sections, s != 0, SwitchKind::DISCONNECTOR);
                sub.add_terminal(kinds[draw(5)], terminal);
            }
        }else{
            // anything
            sub.nb_nodes = 4 + draw(5);
            const int nb_sections = draw(3);
            for(int s = 0; s < nb_sections; ++s) sub.sections.push_back(s);
            for(int i = 0; i < 9; ++i){
                const int a = draw(sub.nb_nodes);
                const int b = draw(sub.nb_nodes);
                if(a == b) continue;
                const bool fixed = draw(10) == 0;
                sub.add_switch(a, b, !fixed && draw(2) == 0, fixed ? SwitchKind::INTERNAL_CONNECTION : SwitchKind::BREAKER);
            }
            for(int node = nb_sections; node < sub.nb_nodes; ++node) if(draw(3) > 0) sub.add_terminal(kinds[draw(5)], node);
            if(sub.terminals.empty()) sub.add_terminal(TerminalKind::LINE_SIDE_1, sub.nb_nodes - 1);
        }
        const SubstationTopology topo = sub.make();
        std::vector<int> can_move;
        std::vector<bool> operable;
        for(int sw = 0; sw < topo.nb_switches(); ++sw){
            operable.push_back(draw(8) > 0);
            if(operable.back() && topo.sw_kind(sw) != SwitchKind::INTERNAL_CONNECTION) can_move.push_back(sw);
        }
        // what other positions give, or anything
        SubstationTopology other = topo;
        if(draw(3) > 0) for(const int sw : can_move) other.set_open(sw, draw(2) == 0);
        std::vector<int> wanted = buses_of(other);
        if(draw(3) == 0) for(int & bus : wanted) if(draw(3) == 0) bus = draw(4) == 0 ? -1 : 1 + draw(3);

        INFO("round " << round);
        const int fewest = fewest_moves(topo, wanted, can_move);
        if(fewest < 0){
            ++nb_impossible;
            CHECK_THROWS_AS(find_switch_positions(topo, wanted, operable), std::runtime_error);
            continue;
        }
        ++nb_possible;
        std::vector<bool> open;
        REQUIRE_NOTHROW(open = find_switch_positions(topo, wanted, operable));
        CHECK(same_groups(buses_of(topo, open), wanted));
        for(int sw = 0; sw < topo.nb_switches(); ++sw){
            if(!operable[static_cast<std::size_t>(sw)]) CHECK(open[static_cast<std::size_t>(sw)] == topo.is_open(sw));
        }
        nb_not_fewest += nb_moved(topo, open) > fewest;
    }
    CHECK(nb_possible > 300);
    CHECK(nb_impossible > 30);
    CHECK(nb_not_fewest <= nb_possible / 50);
}
