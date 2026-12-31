// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "SwitchSearch.hpp"

#include <algorithm>
#include <deque>
#include <functional>
#include <limits>
#include <map>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

namespace ls2g {

namespace {

// How it works. A solution is a label per node (a bus, or off), and the positions follow: open what
// joins two labels, close what a bus needs to hold together.
//  1. decide which busbar section goes to which bus, on a graph reduced to the sections: the cost of
//     a terminal is what it takes to reach a section through its own bay, that of a bus the couplers
//     between its sections. A few cheap answers are kept: they are guesses, a coupler that can serve
//     several pairs of sections being counted once per pair (_section_choices);
//  2. for each guess, and once without any, connect every bus by shortest paths on the real graph,
//     through nodes no other bus uses (_grow_buses);
//  3. give the other nodes to a neighbour, so that few closed switches have to open (_spread), then
//     put back every switch that did not need to move (_polish).
// Every answer goes through _is_valid, so a bad guess costs time and nothing else.

constexpr int kFree = 0;       // a node nobody asked anything of
constexpr int kOff = -1;       // terminals to disconnect; -1, -2, ... when they are kept apart
constexpr int kInf = std::numeric_limits<int>::max() / 4;

// what a path costs: a switch to close first of all; going next to the terminal of another bus is
// the last resort, as this node is probably its bay; and a section is better left to the others
constexpr int kCloseCost = 100;
constexpr int kOtherBayCost = 100000;
constexpr int kSectionCost = 1;

// how many guesses of step 1 are tried, and when none works; and how far step 1 looks
constexpr std::size_t kNbChoices = 3;
constexpr std::size_t kNbChoicesHard = 40;
constexpr int kMaxVisits = 4000;

struct Edge
{
    int u;
    int v;
    int sw;       // id in the substation
    bool closed;  // now
};

using Positions = std::vector<char>;  // one per edge, 1: closed

class SwitchSearch
{
    public:
        SwitchSearch(const SubstationTopology & topo, const std::vector<int> & wanted,
                     const std::vector<bool> & operable, int sub_id):
            topo_(topo), wanted_(wanted), operable_(operable), sub_id_(sub_id) {}

        std::vector<bool> run();

    private:
        // ---- the problem
        void _build();
        void _check_possible() const;
        [[noreturn]] void _fail(const std::string & why) const;
        std::string _name(int term_id) const;
        int _other(int edge, int node) const { return edges_[idx(edge)].u == node ? edges_[idx(edge)].v : edges_[idx(edge)].u; }
        static std::size_t idx(int i) { return static_cast<std::size_t>(i); }
        int _find(int node);
        /// can this bus do without a busbar section
        bool _holds_without_section(int bus) const { return bus_branches_[idx(bus)] >= 1 && bus_feeders_[idx(bus)] >= 2; }

        // ---- the steps
        void _section_choices(std::size_t nb_max, std::vector<std::vector<int> > & out) const;
        bool _grow_buses(const std::vector<int> * sections, const std::vector<int> & order,
                         std::vector<int> & owner, Positions & tree) const;
        bool _join(int bus, std::vector<int> & owner, std::vector<char> & mine, Positions & tree, bool any_section) const;
        void _spread(const std::vector<int> & owner, const Positions & tree, bool off_first, bool off_apart,
                     Positions & positions) const;
        void _polish(Positions & positions);
        // not "_try": MSVC reads it as its __try keyword
        void _try_order(const std::vector<int> * sections, const std::vector<int> & order);
        bool _is_valid(const Positions & positions);
        int _cost(const Positions & positions) const;

    private:
        const SubstationTopology & topo_;
        const std::vector<int> & wanted_;
        const std::vector<bool> & operable_;
        const int sub_id_;

        // the graph of the switches that can move: a node is a set of nodes of the substation
        // that nothing can separate
        int nb_nodes_ = 0;
        std::vector<int> node_of_;     // substation node -> node
        std::vector<Edge> edges_;
        std::vector<int> adj_start_;   // node -> its edges, in adj_
        std::vector<int> adj_;
        std::vector<int> nb_section_;  // on each node
        std::vector<int> nb_feeder_;
        std::vector<int> nb_branch_;
        std::vector<int> want_;        // kFree, kOff or a bus, 1-based
        std::vector<int> sections_;    // the nodes with one
        std::vector<char> next_to_;    // is there the terminal of only one label next to this node: see _build
        std::vector<int> next_label_;
        int nb_bus_ = 0;
        std::vector<int> bus_label_;   // what the caller calls it
        std::vector<int> bus_feeders_;
        std::vector<int> bus_branches_;
        std::vector<std::vector<int> > bus_nodes_;

        // the best answer so far
        bool found_ = false;
        int best_cost_ = 0;
        Positions best_;

        // scratch
        std::vector<int> uf_;
        std::vector<int> comp_section_, comp_feeder_, comp_branch_, comp_want_, bus_comp_;
};

bool is_branch_terminal(TerminalKind kind)
{
    return kind >= TerminalKind::LINE_SIDE_1 && kind <= TerminalKind::HVDC_SIDE_2;
}

void SwitchSearch::_fail(const std::string & why) const
{
    std::ostringstream exc_;
    exc_ << "No position of the switches of substation";
    if(sub_id_ >= 0) exc_ << " " << sub_id_;
    exc_ << " gives these buses: " << why;
    throw std::runtime_error(exc_.str());
}

std::string SwitchSearch::_name(int term_id) const
{
    const Terminal & term = topo_.terminals()[idx(term_id)];
    std::ostringstream res;
    res << terminal_kind_name(term.kind) << " " << term.el_id;
    return res.str();
}

int SwitchSearch::_find(int node)
{
    while(uf_[idx(node)] != node){
        uf_[idx(node)] = uf_[idx(uf_[idx(node)])];
        node = uf_[idx(node)];
    }
    return node;
}

void SwitchSearch::_build()
{
    const auto can_move = [&](int sw){
        return topo_.sw_kind(sw) != SwitchKind::INTERNAL_CONNECTION && (operable_.empty() || operable_[idx(sw)]);
    };
    // the nodes nothing can separate are one
    uf_.resize(idx(topo_.nb_nodes()));
    for(int i = 0; i < topo_.nb_nodes(); ++i) uf_[idx(i)] = i;
    for(int sw = 0; sw < topo_.nb_switches(); ++sw){
        if(!can_move(sw) && !topo_.is_open(sw)) uf_[idx(_find(topo_.sw_node1(sw)))] = _find(topo_.sw_node2(sw));
    }
    node_of_.assign(idx(topo_.nb_nodes()), -1);
    for(int i = 0; i < topo_.nb_nodes(); ++i){
        int & root = node_of_[idx(_find(i))];
        if(root < 0) root = nb_nodes_++;
    }
    for(int i = 0; i < topo_.nb_nodes(); ++i) node_of_[idx(i)] = node_of_[idx(_find(i))];

    for(int sw = 0; sw < topo_.nb_switches(); ++sw){
        const int u = node_of_[idx(topo_.sw_node1(sw))];
        const int v = node_of_[idx(topo_.sw_node2(sw))];
        if(can_move(sw) && u != v) edges_.push_back(Edge{u, v, sw, !topo_.is_open(sw)});
    }
    adj_start_.assign(idx(nb_nodes_ + 1), 0);
    for(const Edge & edge : edges_){
        ++adj_start_[idx(edge.u + 1)];
        ++adj_start_[idx(edge.v + 1)];
    }
    for(int i = 0; i < nb_nodes_; ++i) adj_start_[idx(i + 1)] += adj_start_[idx(i)];
    adj_.resize(2 * edges_.size());
    std::vector<int> at(adj_start_.begin(), adj_start_.end() - 1);
    for(std::size_t e = 0; e < edges_.size(); ++e){
        adj_[idx(at[idx(edges_[e].u)]++)] = static_cast<int>(e);
        adj_[idx(at[idx(edges_[e].v)]++)] = static_cast<int>(e);
    }

    nb_section_.assign(idx(nb_nodes_), 0);
    nb_feeder_.assign(idx(nb_nodes_), 0);
    nb_branch_.assign(idx(nb_nodes_), 0);
    want_.assign(idx(nb_nodes_), kFree);
    for(int bbs = 0; bbs < topo_.nb_busbar_sections(); ++bbs){
        const int node = node_of_[idx(topo_.bbs_node(bbs))];
        if(nb_section_[idx(node)]++ == 0) sections_.push_back(node);
    }
    std::map<int, int> bus_of;  // what the caller calls it -> 1, 2, ...
    std::vector<int> first(idx(nb_nodes_), -1);  // the terminal that said what this node is
    bus_label_.assign(1, 0);
    bus_feeders_.assign(1, 0);
    bus_branches_.assign(1, 0);
    bus_nodes_.resize(1);
    for(std::size_t t = 0; t < wanted_.size(); ++t){
        const Terminal & term = topo_.terminals()[t];
        const std::size_t node = idx(node_of_[idx(term.node)]);
        int bus = kOff;
        if(wanted_[t] != -1){
            const auto inserted = bus_of.emplace(wanted_[t], nb_bus_ + 1);
            bus = inserted.first->second;
            if(inserted.second){
                ++nb_bus_;
                bus_label_.push_back(wanted_[t]);
                bus_feeders_.push_back(0);
                bus_branches_.push_back(0);
                bus_nodes_.emplace_back();
            }
            ++bus_feeders_[idx(bus)];
            if(is_branch_terminal(term.kind)) ++bus_branches_[idx(bus)];
        }
        ++nb_feeder_[node];
        if(is_branch_terminal(term.kind)) ++nb_branch_[node];
        if(want_[node] == kFree){
            want_[node] = bus;
            first[node] = static_cast<int>(t);
            if(bus != kOff) bus_nodes_[idx(bus)].push_back(static_cast<int>(node));
        }else if(want_[node] != bus){
            _fail(_name(first[node]) + " and " + _name(static_cast<int>(t)) + " cannot be separated.");
        }
        if(bus == kOff && nb_section_[node] > 0){
            _fail(_name(static_cast<int>(t)) + " cannot be separated from a busbar section, nor disconnected.");
        }
        if(bus == kOff && nb_branch_[node] >= 1 && nb_feeder_[node] >= 2){
            _fail(_name(first[node]) + " and " + _name(static_cast<int>(t)) + " cannot be separated, they are a bus.");
        }
    }

    // the terminals around each node: none, those of one label (next_label_), or of several
    next_to_.assign(idx(nb_nodes_), 0);
    next_label_.assign(idx(nb_nodes_), kFree);
    for(int node = 0; node < nb_nodes_; ++node){
        for(int k = adj_start_[idx(node)]; k < adj_start_[idx(node + 1)]; ++k){
            const int label = want_[idx(_other(adj_[idx(k)], node))];
            if(label == kFree || (next_to_[idx(node)] == 1 && next_label_[idx(node)] == label)) continue;
            next_to_[idx(node)] = next_to_[idx(node)] == 0 ? 1 : 2;
            next_label_[idx(node)] = label;
        }
    }
}

void SwitchSearch::_check_possible() const
{
    // each bus as if it were alone: what is refused here is impossible
    std::vector<int> seen(idx(nb_nodes_), 0);
    std::vector<int> to_visit;
    for(int bus = 1; bus <= nb_bus_; ++bus){
        const std::vector<int> & nodes = bus_nodes_[idx(bus)];
        bool has_section = false;
        to_visit.assign(1, nodes.front());
        seen[idx(nodes.front())] = bus;
        while(!to_visit.empty()){
            const int node = to_visit.back();
            to_visit.pop_back();
            has_section = has_section || nb_section_[idx(node)] > 0;
            for(int k = adj_start_[idx(node)]; k < adj_start_[idx(node + 1)]; ++k){
                const int other = _other(adj_[idx(k)], node);
                if(seen[idx(other)] == bus || (want_[idx(other)] != kFree && want_[idx(other)] != bus)) continue;
                seen[idx(other)] = bus;
                to_visit.push_back(other);
            }
        }
        const auto term_on = [&](int node){
            for(std::size_t t = 0; t < wanted_.size(); ++t){
                if(node_of_[idx(topo_.terminals()[t].node)] == node) return static_cast<int>(t);
            }
            return 0;  // (never: there is one on every node of a bus)
        };
        for(const int node : nodes){
            if(seen[idx(node)] == bus) continue;
            _fail("no path joins " + _name(term_on(nodes.front())) + " and " + _name(term_on(node)) +
                  " without going through an element that is on another bus, or disconnected.");
        }
        if(!has_section && !_holds_without_section(bus)){
            _fail(_name(term_on(nodes.front())) + " reaches no busbar section, and a bus without one needs two "
                  "elements, one of them a line, a transformer or an HVDC line.");
        }
    }
}

bool SwitchSearch::_is_valid(const Positions & positions)
{
    const std::size_t n = idx(nb_nodes_);
    uf_.resize(n);
    for(std::size_t i = 0; i < n; ++i) uf_[i] = static_cast<int>(i);
    for(std::size_t e = 0; e < edges_.size(); ++e){
        if(!positions[e]) continue;
        const int root_u = _find(edges_[e].u);
        const int root_v = _find(edges_[e].v);
        if(root_u != root_v) uf_[idx(root_u)] = root_v;
    }
    comp_section_.assign(n, 0);
    comp_feeder_.assign(n, 0);
    comp_branch_.assign(n, 0);
    comp_want_.assign(n, kFree);
    bus_comp_.assign(idx(nb_bus_ + 1), -1);
    for(std::size_t i = 0; i < n; ++i){
        const std::size_t root = idx(_find(static_cast<int>(i)));
        comp_section_[root] += nb_section_[i];
        comp_feeder_[root] += nb_feeder_[i];
        comp_branch_[root] += nb_branch_[i];
        if(want_[i] == kFree) continue;
        if(comp_want_[root] == kFree) comp_want_[root] = want_[i];
        else if(comp_want_[root] != want_[i]) return false;  // two buses joined
        if(want_[i] == kOff) continue;
        int & comp = bus_comp_[idx(want_[i])];
        if(comp < 0) comp = static_cast<int>(root);
        else if(comp != static_cast<int>(root)) return false;  // a bus in two parts
    }
    for(std::size_t root = 0; root < n; ++root){
        if(comp_want_[root] == kFree) continue;
        // the rule of SubstationTopology::label
        const bool is_bus = (comp_section_[root] >= 1 && comp_feeder_[root] >= 1) ||
                            (comp_branch_[root] >= 1 && comp_feeder_[root] >= 2);
        if(is_bus != (comp_want_[root] != kOff)) return false;
    }
    return true;
}

int SwitchSearch::_cost(const Positions & positions) const
{
    int res = 0;
    for(std::size_t e = 0; e < edges_.size(); ++e) res += (positions[e] != 0) != edges_[e].closed;
    return res;
}

void SwitchSearch::_section_choices(std::size_t nb_max, std::vector<std::vector<int> > & out) const
{
    out.clear();
    const std::size_t nb_sec = sections_.size();
    if(nb_sec == 0 || nb_bus_ == 0) return;
    std::vector<int> section_at(idx(nb_nodes_), -1);
    for(std::size_t s = 0; s < nb_sec; ++s) section_at[idx(sections_[s])] = static_cast<int>(s);

    // how many switches to close from one node to each section, not crossing another one nor
    // what belongs to another bus
    std::vector<int> dist(idx(nb_nodes_));
    const auto from = [&](int start, int bus){
        std::fill(dist.begin(), dist.end(), kInf);
        std::deque<int> to_visit(1, start);
        dist[idx(start)] = 0;
        while(!to_visit.empty()){
            const int node = to_visit.front();
            to_visit.pop_front();
            if(node != start && nb_section_[idx(node)] > 0) continue;
            for(int k = adj_start_[idx(node)]; k < adj_start_[idx(node + 1)]; ++k){
                const int edge = adj_[idx(k)];
                const int other = _other(edge, node);
                if(want_[idx(other)] != kFree && want_[idx(other)] != bus) continue;
                const int cost = dist[idx(node)] + (edges_[idx(edge)].closed ? 0 : 1);
                if(cost >= dist[idx(other)]) continue;
                dist[idx(other)] = cost;
                if(edges_[idx(edge)].closed) to_visit.push_front(other);
                else to_visit.push_back(other);
            }
        }
        std::vector<int> res(nb_sec);
        for(std::size_t s = 0; s < nb_sec; ++s) res[s] = dist[idx(sections_[s])];
        return res;
    };
    // the terminals that see the sections in the same way count as one
    std::map<std::pair<int, std::vector<int> >, int> bays;
    std::vector<int> forced(nb_sec, kFree);
    for(int bus = 1; bus <= nb_bus_; ++bus){
        for(const int node : bus_nodes_[idx(bus)]){
            if(nb_section_[idx(node)] > 0) forced[idx(section_at[idx(node)])] = bus;
            const std::vector<int> reach = from(node, bus);
            if(*std::min_element(reach.begin(), reach.end()) < kInf) ++bays[std::make_pair(bus, reach)];
        }
    }
    std::vector<std::vector<int> > coupler(nb_sec);
    for(std::size_t s = 0; s < nb_sec; ++s) coupler[s] = from(sections_[s], kFree);
    // a terminal on two sections joins them too, for its own bus
    std::vector<std::vector<std::vector<int> > > joined(idx(nb_bus_ + 1), coupler);
    for(const auto & bay : bays){
        const std::vector<int> & reach = bay.first.second;
        for(std::size_t a = 0; a < nb_sec; ++a){
            for(std::size_t b = 0; b < nb_sec; ++b){
                int & cost = joined[idx(bay.first.first)][a][b];
                if(a != b) cost = std::min(cost, std::max(reach[a], reach[b]));
            }
        }
    }

    // the sections most terminals can use are decided first
    std::vector<int> weight(nb_sec, 0);
    for(const auto & bay : bays){
        for(std::size_t s = 0; s < nb_sec; ++s) if(bay.first.second[s] < kInf) weight[s] += bay.second;
    }
    std::vector<std::size_t> order(nb_sec);
    for(std::size_t s = 0; s < nb_sec; ++s) order[s] = s;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b){ return weight[a] > weight[b]; });

    constexpr int undecided = -2;
    std::vector<int> choice(nb_sec, undecided);
    std::vector<std::pair<int, std::vector<int> > > kept;  // the cheapest ones, sorted
    int nb_visits = 0;
    // what the terminals cost at least with the sections decided so far
    const auto bays_cost = [&](){
        long long res = 0;
        for(const auto & bay : bays){
            int best = kInf;
            bool leaves = false;  // it is on a section it cannot stay on
            for(std::size_t s = 0; s < nb_sec; ++s){
                const int reach = bay.first.second[s];
                if(choice[s] == undecided || choice[s] == bay.first.first) best = std::min(best, reach);
                else if(reach == 0 && choice[s] != kFree) leaves = true;
            }
            if(best >= kInf) return kInf;
            res += static_cast<long long>(bay.second) * (best + (leaves ? 1 : 0));
        }
        return static_cast<int>(std::min<long long>(res, kInf - 1));
    };
    // the couplers that hold the sections of each bus together (a spanning tree), and the ones to open
    const auto couplers_cost = [&](){
        int res = 0;
        for(int bus = 1; bus <= nb_bus_; ++bus){
            std::vector<std::size_t> mine;
            for(std::size_t s = 0; s < nb_sec; ++s) if(choice[s] == bus) mine.push_back(s);
            if(mine.empty()) continue;
            std::vector<int> to_tree(mine.size(), kInf);
            std::vector<char> in_tree(mine.size(), 0);
            to_tree[0] = 0;
            for(std::size_t i = 0; i < mine.size(); ++i){
                std::size_t next = mine.size();
                for(std::size_t j = 0; j < mine.size(); ++j){
                    if(!in_tree[j] && (next == mine.size() || to_tree[j] < to_tree[next])) next = j;
                }
                if(to_tree[next] >= kInf) return kInf;
                in_tree[next] = 1;
                res += to_tree[next];
                for(std::size_t j = 0; j < mine.size(); ++j) to_tree[j] = std::min(to_tree[j], joined[idx(bus)][mine[next]][mine[j]]);
            }
        }
        for(std::size_t a = 0; a < nb_sec; ++a){
            for(std::size_t b = a + 1; b < nb_sec; ++b){
                if(coupler[a][b] == 0 && choice[a] != choice[b] && choice[a] != kFree && choice[b] != kFree) ++res;
            }
        }
        return res;
    };
    const std::function<void(std::size_t)> decide = [&](std::size_t depth){
        if(++nb_visits > kMaxVisits) return;
        const int at_least = bays_cost();
        if(at_least >= kInf || (kept.size() == nb_max && at_least >= kept.back().first)) return;
        if(depth == nb_sec){
            const int couplers = couplers_cost();
            if(couplers >= kInf) return;
            const int cost = at_least + couplers;
            if(kept.size() == nb_max && cost >= kept.back().first) return;
            const auto where = std::upper_bound(kept.begin(), kept.end(), cost,
                                                [](int c, const std::pair<int, std::vector<int> > & el){ return c < el.first; });
            kept.insert(where, std::make_pair(cost, choice));
            if(kept.size() > nb_max) kept.pop_back();
            return;
        }
        const std::size_t s = order[depth];
        if(forced[s] != kFree){
            choice[s] = forced[s];
            decide(depth + 1);
        }else{
            // the bus with the most terminals there now comes first, so that good answers do, and cut the rest
            std::vector<std::pair<int, int> > buses(1, std::make_pair(0, kFree));
            for(int bus = 1; bus <= nb_bus_; ++bus) buses.emplace_back(0, bus);
            for(const auto & bay : bays){
                if(bay.first.second[s] == 0) buses[idx(bay.first.first)].first -= bay.second;
            }
            std::stable_sort(buses.begin(), buses.end(), [](const std::pair<int, int> & a, const std::pair<int, int> & b){ return a.first < b.first; });
            for(const auto & bus : buses){
                choice[s] = bus.second;
                decide(depth + 1);
            }
        }
        choice[s] = undecided;
    };
    decide(0);
    for(const auto & el : kept) out.push_back(el.second);
}

bool SwitchSearch::_join(int bus, std::vector<int> & owner, std::vector<char> & mine, Positions & tree, bool any_section) const
{
    // the shortest path from what this bus holds already (`mine`) to the next node it has to hold,
    // or to a section if it needs any
    std::vector<int> dist(idx(nb_nodes_), kInf);
    std::vector<int> through(idx(nb_nodes_), -1);
    using Item = std::pair<int, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item> > to_visit;
    for(int node = 0; node < nb_nodes_; ++node){
        if(!mine[idx(node)]) continue;
        dist[idx(node)] = 0;
        to_visit.emplace(0, node);
    }
    while(!to_visit.empty()){
        const Item item = to_visit.top();
        to_visit.pop();
        int node = item.second;
        if(item.first > dist[idx(node)]) continue;
        const bool reached = !mine[idx(node)] && (any_section ? nb_section_[idx(node)] > 0 : owner[idx(node)] == bus);
        if(reached){
            while(!mine[idx(node)]){
                mine[idx(node)] = 1;
                owner[idx(node)] = bus;
                tree[idx(through[idx(node)])] = 1;
                node = _other(through[idx(node)], node);
            }
            return true;
        }
        for(int k = adj_start_[idx(node)]; k < adj_start_[idx(node + 1)]; ++k){
            const int edge = adj_[idx(k)];
            const int other = _other(edge, node);
            if(owner[idx(other)] != kFree && owner[idx(other)] != bus) continue;
            int cost = item.first + (edges_[idx(edge)].closed ? 0 : kCloseCost);
            if(owner[idx(other)] == kFree){
                if(nb_section_[idx(other)] > 0) cost += kSectionCost;
                if(next_to_[idx(other)] == 2 || (next_to_[idx(other)] == 1 && next_label_[idx(other)] != bus)) cost += kOtherBayCost;
            }
            if(cost >= dist[idx(other)]) continue;
            dist[idx(other)] = cost;
            through[idx(other)] = edge;
            to_visit.emplace(cost, other);
        }
    }
    return false;
}

bool SwitchSearch::_grow_buses(const std::vector<int> * sections, const std::vector<int> & order,
                               std::vector<int> & owner, Positions & tree) const
{
    constexpr int nobody = -1000;  // a section no bus may use
    owner = want_;
    tree.assign(edges_.size(), 0);
    if(sections != nullptr){
        for(std::size_t s = 0; s < sections_.size(); ++s){
            owner[idx(sections_[s])] = (*sections)[s] == kFree ? nobody : (*sections)[s];
        }
    }
    std::vector<char> mine(idx(nb_nodes_));
    for(const int bus : order){
        std::fill(mine.begin(), mine.end(), 0);
        mine[idx(bus_nodes_[idx(bus)].front())] = 1;
        const auto is_whole = [&](){
            for(int node = 0; node < nb_nodes_; ++node) if(owner[idx(node)] == bus && !mine[idx(node)]) return false;
            return true;
        };
        while(!is_whole()){
            if(!_join(bus, owner, mine, tree, false)) return false;
        }
        bool has_section = false;
        for(const int node : sections_) has_section = has_section || mine[idx(node)];
        if(!has_section && !_holds_without_section(bus) && !_join(bus, owner, mine, tree, true)) return false;
    }
    if(sections != nullptr){
        for(int & el : owner) if(el == nobody) el = kFree;
    }
    return true;
}

void SwitchSearch::_spread(const std::vector<int> & owner, const Positions & tree, bool off_first, bool off_apart,
                           Positions & positions) const
{
    std::vector<int> label = owner;
    if(off_apart){
        int next = kOff;
        for(int & el : label) if(el == kOff) el = next--;
    }
    // a node goes with whoever reaches it first through the closed switches. A section is never off
    std::deque<int> to_visit;
    for(int pass = 0; pass < 2; ++pass){
        const bool off = (pass == 0) == off_first;
        for(int node = 0; node < nb_nodes_; ++node){
            if(off ? label[idx(node)] < 0 : label[idx(node)] > 0) to_visit.push_back(node);
        }
        while(!to_visit.empty()){
            const int node = to_visit.front();
            to_visit.pop_front();
            for(int k = adj_start_[idx(node)]; k < adj_start_[idx(node + 1)]; ++k){
                const int edge = adj_[idx(k)];
                const int other = _other(edge, node);
                if(!edges_[idx(edge)].closed || label[idx(other)] != kFree || (off && nb_section_[idx(other)] > 0)) continue;
                label[idx(other)] = label[idx(node)];
                to_visit.push_back(other);
            }
        }
    }
    // then with the label most of its closed switches lead to
    bool again = true;
    for(int sweep = 0; again && sweep < 4; ++sweep){
        again = false;
        for(int node = 0; node < nb_nodes_; ++node){
            if(owner[idx(node)] != kFree) continue;
            const auto agree = [&](int with){
                int res = 0;
                for(int k = adj_start_[idx(node)]; k < adj_start_[idx(node + 1)]; ++k){
                    const int edge = adj_[idx(k)];
                    res += edges_[idx(edge)].closed && label[idx(_other(edge, node))] == with;
                }
                return res;
            };
            int best = agree(label[idx(node)]);
            for(int k = adj_start_[idx(node)]; k < adj_start_[idx(node + 1)]; ++k){
                const int with = label[idx(_other(adj_[idx(k)], node))];
                if(with == label[idx(node)] || (with < 0 && nb_section_[idx(node)] > 0)) continue;
                const int nb = agree(with);
                if(nb <= best) continue;
                best = nb;
                label[idx(node)] = with;
                again = true;
            }
        }
    }
    positions.resize(edges_.size());
    for(std::size_t e = 0; e < edges_.size(); ++e){
        positions[e] = tree[e] || (edges_[e].closed && label[idx(edges_[e].u)] == label[idx(edges_[e].v)]);
    }
}

void SwitchSearch::_polish(Positions & positions)
{
    bool again = true;
    while(again){
        again = false;
        for(std::size_t e = 0; e < edges_.size(); ++e){
            if((positions[e] != 0) == edges_[e].closed) continue;
            positions[e] = !positions[e];
            if(_is_valid(positions)) again = true;
            else positions[e] = !positions[e];
        }
    }
}

void SwitchSearch::_try_order(const std::vector<int> * sections, const std::vector<int> & order)
{
    std::vector<int> owner;
    Positions tree;
    if(!_grow_buses(sections, order, owner, tree)) return;
    const bool any_off = std::find(want_.begin(), want_.end(), kOff) != want_.end();
    Positions positions;
    for(int variant = 0; variant < (any_off ? 4 : 1); ++variant){
        _spread(owner, tree, variant % 2 == 0, variant >= 2, positions);
        if(!_is_valid(positions)) continue;
        _polish(positions);
        const int cost = _cost(positions);
        if(found_ && cost >= best_cost_) continue;
        found_ = true;
        best_cost_ = cost;
        best_ = positions;
    }
}

std::vector<bool> SwitchSearch::run()
{
    _build();
    _check_possible();
    Positions now(edges_.size());
    for(std::size_t e = 0; e < edges_.size(); ++e) now[e] = edges_[e].closed;
    if(_is_valid(now)){
        best_ = now;
    }else{
        // the buses with the fewest terminals first, and the other way round
        std::vector<int> order(idx(nb_bus_));
        for(int bus = 1; bus <= nb_bus_; ++bus) order[idx(bus - 1)] = bus;
        std::stable_sort(order.begin(), order.end(), [&](int a, int b){
            return bus_nodes_[idx(a)].size() < bus_nodes_[idx(b)].size();
        });
        const std::vector<int> reversed(order.rbegin(), order.rend());
        std::vector<std::vector<int> > choices;
        _section_choices(kNbChoices, choices);
        const auto try_all = [&](const std::vector<int> * sections){
            _try_order(sections, order);
            if(nb_bus_ > 1) _try_order(sections, reversed);
        };
        for(const std::vector<int> & choice : choices) try_all(&choice);
        try_all(nullptr);
        if(!found_){
            _section_choices(kNbChoicesHard, choices);
            for(const std::vector<int> & choice : choices) try_all(&choice);
            // every bus first in its turn
            for(std::size_t k = 1; !found_ && k < order.size(); ++k){
                std::rotate(order.begin(), order.begin() + 1, order.end());
                for(const std::vector<int> & choice : choices) _try_order(&choice, order);
                _try_order(nullptr, order);
            }
        }
        if(!found_) _fail("none was found. Each bus is possible alone, but maybe not with the others.");
    }

    std::vector<bool> res = topo_.sw_open();
    for(std::size_t e = 0; e < edges_.size(); ++e) res[idx(edges_[e].sw)] = !best_[e];
    return res;
}

}  // anonymous namespace

std::vector<bool> find_switch_positions(const SubstationTopology & topo, const std::vector<int> & wanted,
                                        const std::vector<bool> & operable, int sub_id)
{
    const std::vector<Terminal> & terminals = topo.terminals();
    if(wanted.size() != terminals.size()){
        std::ostringstream exc_;
        exc_ << "find_switch_positions: " << wanted.size() << " buses given for " << terminals.size() << " terminals.";
        throw std::runtime_error(exc_.str());
    }
    if(!operable.empty() && operable.size() != static_cast<std::size_t>(topo.nb_switches())){
        std::ostringstream exc_;
        exc_ << "find_switch_positions: 'operable' has " << operable.size() << " entries for " << topo.nb_switches() << " switches.";
        throw std::runtime_error(exc_.str());
    }
    for(const int bus : wanted){
        if(bus >= 1 || bus == -1) continue;
        std::ostringstream exc_;
        exc_ << "find_switch_positions: a terminal goes on a bus numbered from 1, or is disconnected (-1), not " << bus << ".";
        throw std::runtime_error(exc_.str());
    }
    const std::vector<bool> open = SwitchSearch(topo, wanted, operable, sub_id).run();

    // whatever the search did, the answer is what the labels say
    SubstationTopology moved = topo;
    for(int sw = 0; sw < topo.nb_switches(); ++sw){
        if(topo.is_open(sw) != open[static_cast<std::size_t>(sw)]) moved.set_open(sw, open[static_cast<std::size_t>(sw)]);
    }
    moved.label(static_cast<int>(terminals.size()) + topo.nb_busbar_sections(), sub_id);
    std::map<int, int> given;
    std::map<int, int> asked;
    for(std::size_t t = 0; t < terminals.size(); ++t){
        const int bus = moved.node_bus(terminals[t].node);
        const bool same = (bus == -1) == (wanted[t] == -1) &&
                          (bus == -1 || (given.emplace(wanted[t], bus).first->second == bus &&
                                         asked.emplace(bus, wanted[t]).first->second == wanted[t]));
        if(!same) throw std::logic_error("find_switch_positions: the positions found do not give the buses asked, please report it.");
    }
    return open;
}

}  // namespace ls2g
