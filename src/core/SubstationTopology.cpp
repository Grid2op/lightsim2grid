// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "SubstationTopology.hpp"
#include "BaseConstants.hpp"

#include <algorithm>
#include <sstream>
#include <stdexcept>

namespace ls2g {

namespace {

std::string sub_label(int sub_id)
{
    if(sub_id < 0) return "SubstationTopology";
    std::ostringstream res;
    res << "SubstationTopology (substation " << sub_id << ")";
    return res.str();
}

bool is_known_kind(SwitchKind kind)
{
    switch(kind){
        case SwitchKind::BREAKER:
        case SwitchKind::DISCONNECTOR:
        case SwitchKind::LOAD_BREAK_SWITCH:
        case SwitchKind::INTERNAL_CONNECTION:
            return true;
    }
    return false;
}

}  // anonymous namespace

void SubstationTopology::_check(int nb_nodes,
                                const IntVect & bbs_node,
                                const std::vector<std::string> & bbs_names,
                                const IntVect & sw_node1,
                                const IntVect & sw_node2,
                                const std::vector<SwitchKind> & sw_kind,
                                const std::vector<bool> & sw_open,
                                const std::vector<bool> & sw_retained,
                                const std::vector<bool> & sw_fictitious,
                                const std::vector<std::string> & sw_names,
                                int kind,
                                int sub_id)
{
    const std::string who = sub_label(sub_id);
    if(kind != static_cast<int>(TopologyKind::BUS_BREAKER) && kind != static_cast<int>(TopologyKind::NODE_BREAKER)){
        std::ostringstream exc_;
        exc_ << who << ": unknown topology kind (" << kind << ").";
        throw std::runtime_error(exc_.str());
    }
    if(kind == static_cast<int>(TopologyKind::NODE_BREAKER) && nb_nodes <= 0){
        throw std::runtime_error(who + ": it has no node, it cannot be NODE_BREAKER.");
    }
    if(nb_nodes < 0){
        std::ostringstream exc_;
        exc_ << who << ": the number of nodes must be >= 0, got " << nb_nodes << ".";
        throw std::runtime_error(exc_.str());
    }
    const auto check_node = [&](int node, const char * what, Eigen::Index id){
        if((node < 0) || (node >= nb_nodes)){
            std::ostringstream exc_;
            exc_ << who << ": " << what << " " << id << " stands on node " << node
                 << ", out of range [0, " << nb_nodes << ").";
            throw std::out_of_range(exc_.str());
        }
    };

    // busbar sections: on an existing node, one per node at most (IIDM allows
    // one connectable per node, and two sections on one node would be the same
    // section twice for every purpose here)
    std::vector<char> node_has_bbs(static_cast<std::size_t>(nb_nodes), 0);
    for(Eigen::Index i = 0; i < bbs_node.size(); ++i){
        check_node(bbs_node(i), "busbar section", i);
        if(node_has_bbs[static_cast<std::size_t>(bbs_node(i))]){
            std::ostringstream exc_;
            exc_ << who << ": two busbar sections stand on node " << bbs_node(i)
                 << " (busbar section " << i << " and an earlier one); a node holds at most one.";
            throw std::runtime_error(exc_.str());
        }
        node_has_bbs[static_cast<std::size_t>(bbs_node(i))] = 1;
    }
    if(!bbs_names.empty() && (static_cast<Eigen::Index>(bbs_names.size()) != bbs_node.size())){
        std::ostringstream exc_;
        exc_ << who << ": " << bbs_names.size() << " busbar section names for "
             << bbs_node.size() << " busbar sections (names must be either absent or complete).";
        throw std::runtime_error(exc_.str());
    }

    // switches: the four parallel vectors have one entry per switch
    const Eigen::Index nb_sw = sw_node1.size();
    const auto check_sw_len = [&](std::size_t actual, const char * name){
        if(static_cast<Eigen::Index>(actual) != nb_sw){
            std::ostringstream exc_;
            exc_ << who << ": '" << name << "' has " << actual << " entries for " << nb_sw
                 << " switches.";
            throw std::runtime_error(exc_.str());
        }
    };
    check_sw_len(static_cast<std::size_t>(sw_node2.size()), "sw_node2");
    check_sw_len(sw_kind.size(), "sw_kind");
    check_sw_len(sw_open.size(), "sw_open");
    check_sw_len(sw_retained.size(), "sw_retained");
    check_sw_len(sw_fictitious.size(), "sw_fictitious");
    if(!sw_names.empty()) check_sw_len(sw_names.size(), "sw_names");
    for(Eigen::Index i = 0; i < nb_sw; ++i){
        check_node(sw_node1(i), "switch (side 1)", i);
        check_node(sw_node2(i), "switch (side 2)", i);
        if(sw_node1(i) == sw_node2(i)){
            std::ostringstream exc_;
            exc_ << who << ": switch " << i << " joins node " << sw_node1(i)
                 << " to itself.";
            throw std::runtime_error(exc_.str());
        }
        if(!is_known_kind(sw_kind[static_cast<std::size_t>(i)])){
            std::ostringstream exc_;
            exc_ << who << ": switch " << i << " has an unknown kind ("
                 << static_cast<int>(sw_kind[static_cast<std::size_t>(i)]) << ").";
            throw std::runtime_error(exc_.str());
        }
        // an internal connection is a link nobody can open: "open" is not a
        // state it has, and a file claiming otherwise is inconsistent
        if((sw_kind[static_cast<std::size_t>(i)] == SwitchKind::INTERNAL_CONNECTION) &&
           sw_open[static_cast<std::size_t>(i)]){
            std::ostringstream exc_;
            exc_ << who << ": switch " << i << " is an internal connection and is open; "
                 << "an internal connection is always closed.";
            throw std::runtime_error(exc_.str());
        }
    }
}

void SubstationTopology::init(int nb_nodes,
                              const IntVect & bbs_node,
                              const IntVect & sw_node1,
                              const IntVect & sw_node2,
                              const std::vector<SwitchKind> & sw_kind,
                              const std::vector<bool> & sw_open,
                              const std::vector<bool> & sw_retained,
                              const std::vector<bool> & sw_fictitious)
{
    const std::vector<std::string> no_names;
    const std::vector<bool> fictitious = sw_fictitious.empty() ? std::vector<bool>(static_cast<std::size_t>(sw_node1.size()), false) : sw_fictitious;
    _check(nb_nodes, bbs_node, no_names, sw_node1, sw_node2, sw_kind, sw_open, sw_retained, fictitious, no_names,
           static_cast<int>(TopologyKind::BUS_BREAKER), -1);
    nb_nodes_ = nb_nodes;
    bbs_node_ = bbs_node;
    bbs_names_.clear();
    sw_node1_ = sw_node1;
    sw_node2_ = sw_node2;
    sw_kind_ = sw_kind;
    sw_open_ = sw_open;
    sw_retained_ = sw_retained;
    sw_fictitious_ = fictitious;
    sw_names_.clear();
    kept_bbs_bus_ = IntVect();
    kind_ = nb_nodes_ > 0 ? TopologyKind::NODE_BREAKER : TopologyKind::BUS_BREAKER;
    terminals_.clear();
    own_breakers_ready_ = false;
    node_bus_ = IntVect::Constant(nb_nodes_, -1);
    nb_buses_ = 0;
    _invalidate_labels();
}

void SubstationTopology::set_kind(TopologyKind kind)
{
    if(kind == TopologyKind::NODE_BREAKER && nb_nodes_ <= 0){
        throw std::runtime_error("SubstationTopology::set_kind: a substation without nodes cannot be "
                                 "NODE_BREAKER, it has no switches to follow.");
    }
    if(kind == kind_) return;
    if(kind == TopologyKind::BUS_BREAKER){
        IntVect kept(nb_busbar_sections());
        for(int bbs_id = 0; bbs_id < nb_busbar_sections(); ++bbs_id) kept(bbs_id) = bbs_bus(bbs_id);
        kept_bbs_bus_ = kept;
    }else{
        kept_bbs_bus_ = IntVect();
    }
    kind_ = kind;
}

void SubstationTopology::keep_bbs_bus(int bbs_id, int local_bus)
{
    _checked_bbs_id(bbs_id, "keep_bbs_bus");
    if(follows_switches()){
        throw std::runtime_error("SubstationTopology::keep_bbs_bus: the switches of a NODE_BREAKER substation "
                                 "say on which bus its busbar sections are.");
    }
    kept_bbs_bus_(bbs_id) = local_bus;
}

int SubstationTopology::nb_operable_switches() const
{
    return static_cast<int>(std::count_if(sw_kind_.begin(), sw_kind_.end(),
                                          [](SwitchKind kind){ return kind != SwitchKind::INTERNAL_CONNECTION; }));
}

const std::vector<int> & SubstationTopology::own_breakers(TerminalKind kind, int el_id)
{
    if(!own_breakers_ready_) _find_own_breakers();
    for(std::size_t i = 0; i < terminals_.size(); ++i){
        if(terminals_[i].kind == kind && terminals_[i].el_id == el_id) return own_breakers_[i];
    }
    std::ostringstream exc_;
    exc_ << "SubstationTopology::own_breakers: element " << el_id << " (terminal kind "
         << static_cast<int>(kind) << ") does not stand on a node of this substation.";
    throw std::runtime_error(exc_.str());
}

void SubstationTopology::_find_own_breakers()
{
    const std::size_t n = static_cast<std::size_t>(nb_nodes_);
    // the switches of each node, and what else stands on it: a walk ends where it meets a busbar
    // section or a second terminal
    std::vector<std::vector<int> > node_sw(n);
    for(int sw = 0; sw < nb_switches(); ++sw){
        node_sw[static_cast<std::size_t>(sw_node1_(sw))].push_back(sw);
        node_sw[static_cast<std::size_t>(sw_node2_(sw))].push_back(sw);
    }
    std::vector<int> nb_on_node(n, 0);
    for(Eigen::Index i = 0; i < bbs_node_.size(); ++i) ++nb_on_node[static_cast<std::size_t>(bbs_node_(i))];
    for(const Terminal & term : terminals_) ++nb_on_node[static_cast<std::size_t>(term.node)];

    own_breakers_.assign(terminals_.size(), std::vector<int>());
    std::vector<int> reached_by(n, -1);  // the last terminal whose walk reached this node
    std::vector<int> to_visit;
    for(std::size_t t = 0; t < terminals_.size(); ++t){
        const int me = static_cast<int>(t);
        std::vector<int> breakers;
        bool alone = nb_on_node[static_cast<std::size_t>(terminals_[t].node)] == 1;
        to_visit.assign(1, terminals_[t].node);
        reached_by[static_cast<std::size_t>(terminals_[t].node)] = me;
        while(alone && !to_visit.empty()){
            const int node = to_visit.back();
            to_visit.pop_back();
            for(const int sw : node_sw[static_cast<std::size_t>(node)]){
                if(sw_kind_[static_cast<std::size_t>(sw)] == SwitchKind::BREAKER){
                    breakers.push_back(sw);
                    continue;
                }
                const int other = sw_node1_(sw) == node ? sw_node2_(sw) : sw_node1_(sw);
                if(reached_by[static_cast<std::size_t>(other)] == me) continue;
                reached_by[static_cast<std::size_t>(other)] = me;
                if(nb_on_node[static_cast<std::size_t>(other)] > 0) alone = false;
                to_visit.push_back(other);
            }
        }
        if(!alone) continue;
        for(const int sw : breakers){
            // a breaker between two nodes of the walk isolates nothing
            if(reached_by[static_cast<std::size_t>(sw_node1_(sw))] == me &&
               reached_by[static_cast<std::size_t>(sw_node2_(sw))] == me) continue;
            own_breakers_[t].push_back(sw);
        }
        std::sort(own_breakers_[t].begin(), own_breakers_[t].end());
    }
    own_breakers_ready_ = true;
}

bool SubstationTopology::set_open(int sw_id, bool open)
{
    _checked_sw_id(sw_id, "set_open");
    const std::size_t idx = static_cast<std::size_t>(sw_id);
    if(sw_kind_[idx] == SwitchKind::INTERNAL_CONNECTION){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::set_open: switch " << sw_id;
        if(!sw_names_.empty()) exc_ << " ('" << sw_names_[idx] << "')";
        exc_ << " is an internal connection: it is always closed and cannot be operated.";
        throw std::runtime_error(exc_.str());
    }
    if(sw_open_[idx] == open) return false;
    sw_open_[idx] = open;
    _invalidate_labels();
    return true;
}

int SubstationTopology::_find(int node)
{
    // path halving: every other node on the way up is re-pointed at its grandparent
    while(uf_parent_[static_cast<std::size_t>(node)] != node){
        const int parent = uf_parent_[static_cast<std::size_t>(node)];
        const int grand_parent = uf_parent_[static_cast<std::size_t>(parent)];
        uf_parent_[static_cast<std::size_t>(node)] = grand_parent;
        node = grand_parent;
    }
    return node;
}

void SubstationTopology::label(int nmax_busbar_per_sub, int sub_id)
{
    const std::size_t n = static_cast<std::size_t>(nb_nodes_);

    // 1. the components of the closed-switch graph
    uf_parent_.resize(n);
    for(std::size_t i = 0; i < n; ++i) uf_parent_[i] = static_cast<int>(i);
    const int nb_sw = nb_switches();
    for(int sw = 0; sw < nb_sw; ++sw){
        if(sw_open_[static_cast<std::size_t>(sw)]) continue;  // an internal connection is never open
        const int root1 = _find(sw_node1_(sw));
        const int root2 = _find(sw_node2_(sw));
        if(root1 != root2) uf_parent_[static_cast<std::size_t>(root1)] = root2;
    }

    // 2. what each component holds, indexed by root
    std::vector<int> n_bbs(n, 0), n_branch(n, 0), n_feeder(n, 0);
    for(Eigen::Index i = 0; i < bbs_node_.size(); ++i) ++n_bbs[static_cast<std::size_t>(_find(bbs_node_(i)))];
    for(const Terminal & term : terminals_){
        const std::size_t root = static_cast<std::size_t>(_find(term.node));
        ++n_feeder[root];
        switch(term.kind){
            case TerminalKind::LINE_SIDE_1:
            case TerminalKind::LINE_SIDE_2:
            case TerminalKind::TRAFO_SIDE_1:
            case TerminalKind::TRAFO_SIDE_2:
            case TerminalKind::HVDC_SIDE_1:
            case TerminalKind::HVDC_SIDE_2:
                ++n_branch[root];
                break;
            case TerminalKind::LOAD:
            case TerminalKind::GEN:
            case TerminalKind::SGEN:
            case TerminalKind::STORAGE:
            case TerminalKind::SHUNT:
            case TerminalKind::SVC:
            case TerminalKind::BUSBAR_SECTION:  // (never a terminal, see add_terminal)
            case TerminalKind::ITSELF:
            case TerminalKind::NONE:
                break;
        }
    }

    // 3. number the valid components: busbar-section holders first, in busbar-
    //    section order, then the rest by the lowest node one of their TERMINALS
    //    stands on (every valid component has one; a bare node would not let a
    //    loader predict the order from the element tables alone). Into scratch,
    //    so that a component count the layout cannot hold leaves the current
    //    labels alone.
    std::vector<int> root_bus(n, -1);
    int nb_buses = 0;
    const auto number_root = [&](int root){
        const std::size_t r = static_cast<std::size_t>(root);
        if(root_bus[r] != -1) return;
        const bool valid = ((n_bbs[r] >= 1) && (n_feeder[r] >= 1)) ||
                           ((n_branch[r] >= 1) && (n_feeder[r] >= 2));
        if(!valid) return;
        root_bus[r] = ++nb_buses;  // LocalBusId is 1-based
    };
    for(Eigen::Index i = 0; i < bbs_node_.size(); ++i) number_root(_find(bbs_node_(i)));
    // the remaining roots, by lowest terminal node: the terminals themselves,
    // visited in node order, reach every such root in exactly that order
    std::vector<int> terminal_nodes;
    terminal_nodes.reserve(terminals_.size());
    for(const Terminal & term : terminals_) terminal_nodes.push_back(term.node);
    std::sort(terminal_nodes.begin(), terminal_nodes.end());
    for(const int node : terminal_nodes) number_root(_find(node));

    if(nb_buses > nmax_busbar_per_sub){
        std::ostringstream exc_;
        exc_ << sub_label(sub_id) << "::label: the switch positions make " << nb_buses
             << " electrical buses, but the grid's bus layout holds at most " << nmax_busbar_per_sub
             << " per substation (nmax_busbar_per_sub). Declare the substations with a larger "
             << "capacity (init_bus / n_busbar_per_sub).";
        throw std::runtime_error(exc_.str());
    }

    // 4. commit
    node_bus_.resize(nb_nodes_);
    for(std::size_t node = 0; node < n; ++node){
        node_bus_(static_cast<Eigen::Index>(node)) = root_bus[static_cast<std::size_t>(_find(static_cast<int>(node)))];
    }
    nb_buses_ = nb_buses;
    labels_ready_ = true;
}

void SubstationTopology::set_bbs_results(const RealVect & v_kv, const RealVect & theta_deg)
{
    if((v_kv.size() != nb_busbar_sections()) || (theta_deg.size() != nb_busbar_sections())){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::set_bbs_results: " << v_kv.size() << " voltages and "
             << theta_deg.size() << " angles for " << nb_busbar_sections() << " busbar sections.";
        throw std::runtime_error(exc_.str());
    }
    bbs_res_v_kv_ = v_kv;
    bbs_res_theta_deg_ = theta_deg;
    has_bbs_res_ = true;
}

void SubstationTopology::reset_bbs_results()
{
    bbs_res_v_kv_ = RealVect();
    bbs_res_theta_deg_ = RealVect();
    has_bbs_res_ = false;
}

int SubstationTopology::node_bus(int node) const
{
    if((node < 0) || (node >= nb_nodes_)){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::node_bus: node " << node << " is out of range [0, "
             << nb_nodes_ << ").";
        throw std::out_of_range(exc_.str());
    }
    if(!labels_ready_){
        throw std::runtime_error("SubstationTopology::node_bus: the labels have not been computed for "
                                 "the current switch positions (see label()).");
    }
    return node_bus_(node);
}

int SubstationTopology::_checked_bbs_id(int bbs_id, const char * fun_name) const
{
    if((bbs_id < 0) || (bbs_id >= nb_busbar_sections())){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::" << fun_name << ": busbar section id " << bbs_id
             << " is out of range [0, " << nb_busbar_sections() << ").";
        throw std::out_of_range(exc_.str());
    }
    return bbs_id;
}

int SubstationTopology::_checked_sw_id(int sw_id, const char * fun_name) const
{
    if((sw_id < 0) || (sw_id >= nb_switches())){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::" << fun_name << ": switch id " << sw_id
             << " is out of range [0, " << nb_switches() << ").";
        throw std::out_of_range(exc_.str());
    }
    return sw_id;
}

std::string SubstationTopology::bbs_name(int bbs_id) const
{
    _checked_bbs_id(bbs_id, "bbs_name");
    if(bbs_names_.empty()) return "";
    return bbs_names_[static_cast<std::size_t>(bbs_id)];
}

std::string SubstationTopology::sw_name(int sw_id) const
{
    _checked_sw_id(sw_id, "sw_name");
    if(sw_names_.empty()) return "";
    return sw_names_[static_cast<std::size_t>(sw_id)];
}

void SubstationTopology::set_bbs_names(const std::vector<std::string> & names)
{
    if(static_cast<int>(names.size()) != nb_busbar_sections()){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::set_bbs_names: " << names.size() << " names for "
             << nb_busbar_sections() << " busbar sections.";
        throw std::runtime_error(exc_.str());
    }
    bbs_names_ = names;
}

void SubstationTopology::set_sw_names(const std::vector<std::string> & names)
{
    if(static_cast<int>(names.size()) != nb_switches()){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::set_sw_names: " << names.size() << " names for "
             << nb_switches() << " switches.";
        throw std::runtime_error(exc_.str());
    }
    sw_names_ = names;
}

void SubstationTopology::add_terminal(TerminalKind kind, int el_id, int node)
{
    if((node < 0) || (node >= nb_nodes_)){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::add_terminal: element " << el_id << " (terminal kind "
             << static_cast<int>(kind) << ") stands on node " << node << ", out of range [0, "
             << nb_nodes_ << ").";
        throw std::out_of_range(exc_.str());
    }
    if(!is_element_terminal(kind)){
        std::ostringstream exc_;
        exc_ << "SubstationTopology::add_terminal: kind " << static_cast<int>(kind) << " is not the terminal of an element.";
        throw std::runtime_error(exc_.str());
    }
    terminals_.push_back(Terminal{kind, el_id, node});
    own_breakers_ready_ = false;
    _invalidate_labels();
}

SubstationTopology::StateRes SubstationTopology::get_state() const
{
    std::vector<int> bbs_node(bbs_node_.begin(), bbs_node_.end());
    std::vector<int> sw_node1(sw_node1_.begin(), sw_node1_.end());
    std::vector<int> sw_node2(sw_node2_.begin(), sw_node2_.end());
    std::vector<int> sw_kind;
    sw_kind.reserve(sw_kind_.size());
    for(const SwitchKind kind : sw_kind_) sw_kind.push_back(static_cast<int>(kind));
    return StateRes(nb_nodes_, bbs_node, bbs_names_, sw_node1, sw_node2, sw_kind,
                    sw_open_, sw_retained_, sw_fictitious_, sw_names_, static_cast<int>(kind_),
                    std::vector<int>(kept_bbs_bus_.begin(), kept_bbs_bus_.end()));
}

void SubstationTopology::set_state(StateRes & my_state)
{
    // every field comes from a pickle or a binary file: validate everything
    // before assigning anything
    const int nb_nodes = std::get<NB_NODES>(my_state);
    const std::vector<int> & bbs_node_v = std::get<BBS_NODE>(my_state);
    const std::vector<std::string> & bbs_names = std::get<BBS_NAMES>(my_state);
    const std::vector<int> & sw_node1_v = std::get<SW_NODE1>(my_state);
    const std::vector<int> & sw_node2_v = std::get<SW_NODE2>(my_state);
    const std::vector<int> & sw_kind_v = std::get<SW_KIND>(my_state);
    const std::vector<bool> & sw_open = std::get<SW_OPEN>(my_state);
    const std::vector<bool> & sw_retained = std::get<SW_RETAINED>(my_state);
    const std::vector<bool> & sw_fictitious = std::get<SW_FICTITIOUS>(my_state);
    const std::vector<std::string> & sw_names = std::get<SW_NAMES>(my_state);
    const int kind = std::get<TOPOLOGY_KIND>(my_state);

    const IntVect bbs_node = bbs_node_v.empty() ? IntVect() : IntVect::Map(bbs_node_v.data(), bbs_node_v.size());
    const IntVect sw_node1 = sw_node1_v.empty() ? IntVect() : IntVect::Map(sw_node1_v.data(), sw_node1_v.size());
    const IntVect sw_node2 = sw_node2_v.empty() ? IntVect() : IntVect::Map(sw_node2_v.data(), sw_node2_v.size());
    std::vector<SwitchKind> sw_kind;
    sw_kind.reserve(sw_kind_v.size());
    // the cast is what _check validates (an unknown integer becomes an unknown
    // kind, which it rejects), so nothing is trusted here either
    for(const int kind : sw_kind_v) sw_kind.push_back(static_cast<SwitchKind>(kind));

    _check(nb_nodes, bbs_node, bbs_names, sw_node1, sw_node2, sw_kind, sw_open, sw_retained, sw_fictitious, sw_names, kind, -1);
    const std::vector<int> & kept = std::get<KEPT_BBS_BUS>(my_state);
    _check_kept_bbs_bus(kept, static_cast<int>(bbs_node_v.size()), kind, -1);

    nb_nodes_ = nb_nodes;
    kept_bbs_bus_ = kept.empty() ? IntVect() : IntVect::Map(kept.data(), kept.size());
    bbs_node_ = bbs_node;
    bbs_names_ = bbs_names;
    sw_node1_ = sw_node1;
    sw_node2_ = sw_node2;
    sw_kind_ = sw_kind;
    sw_open_ = sw_open;
    sw_retained_ = sw_retained;
    sw_fictitious_ = sw_fictitious;
    sw_names_ = sw_names;
    kind_ = static_cast<TopologyKind>(kind);
    own_breakers_ready_ = false;
    terminals_.clear();  // derived: whoever restores the elements rebuilds it
    node_bus_ = IntVect::Constant(nb_nodes_, -1);
    nb_buses_ = 0;
    _invalidate_labels();
}

void SubstationTopology::_check_kept_bbs_bus(const std::vector<int> & kept, int nb_bbs, int kind, int nmax_busbar_per_sub)
{
    const std::size_t expected = kind == static_cast<int>(TopologyKind::BUS_BREAKER) ? static_cast<std::size_t>(nb_bbs) : 0;
    const bool in_range = std::all_of(kept.begin(), kept.end(), [&](int bus){
        return bus == BaseConstants::_deactivated_bus_id || (bus >= 1 && (nmax_busbar_per_sub < 0 || bus <= nmax_busbar_per_sub));
    });
    if(kept.size() == expected && in_range) return;
    throw std::runtime_error("SubstationTopology: the buses the busbar sections keep without the switches are "
                             "inconsistent (one local bus per section in a BUS_BREAKER substation, none otherwise).");
}

void SubstationTopology::check_valid(int sub_id, int nmax_busbar_per_sub) const
{
    _check_kept_bbs_bus(std::vector<int>(kept_bbs_bus_.begin(), kept_bbs_bus_.end()), nb_busbar_sections(),
                        static_cast<int>(kind_), nmax_busbar_per_sub);
    _check(nb_nodes_, bbs_node_, bbs_names_, sw_node1_, sw_node2_, sw_kind_, sw_open_, sw_retained_, sw_fictitious_,
           sw_names_, static_cast<int>(kind_), sub_id);
    // the terminals are derived, but they are indexed against nb_nodes_ by
    // whoever consumes them: an entry out of range would be a bug in the
    // rebuild, and cheap to refuse here
    for(const Terminal & term : terminals_){
        if((term.node < 0) || (term.node >= nb_nodes_)){
            std::ostringstream exc_;
            exc_ << sub_label(sub_id) << ": a terminal (element " << term.el_id << ", kind "
                 << static_cast<int>(term.kind) << ") stands on node " << term.node
                 << ", out of range [0, " << nb_nodes_ << ").";
            throw std::out_of_range(exc_.str());
        }
    }
}

}  // namespace ls2g
