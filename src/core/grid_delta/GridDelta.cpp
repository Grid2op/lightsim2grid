// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "grid_delta/GridDelta.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>

#include "LSGrid.hpp"
#include "BinaryArchive.hpp"

namespace ls2g {

// ---------------------------------------------------------------------------------------
// The field table.
//
// Each element kind lists its fields once: how to read one from an element of a grid, and
// how to write it through the grid's setters. Both from_grids and apply loop over it, so a
// field is added here and nowhere else. The field names are those of the per-field switches
// (`load_p`, `gen_v`, `line_status`, ...); compare_lsgrid.py's set-point lists name the same
// fields after the element info attributes (a test checks the two stay in step).
//
// A field written by a setter that takes several values at once (a generator's reactive
// limits, an SVC's standby set-points, a branch's three statuses) is a group: its first field
// is the leader, whose writer writes them all, the others are followers.
//
// apply writes phase by phase, in the order of the Phase enum, and within a phase in the
// order of the table: busbars first (a disconnected element can be moved), then statuses (a
// reconnection lands on the busbar just written), tap positions (they set a ratio, written
// after), set-points and limits, control modes (which may check the limits), the slack (each
// of its fields through its own setter, the weights last), and last what a set-point clears
// (an HVDC line's frozen flag, its droop regime).
// ---------------------------------------------------------------------------------------

// The few setters LSGrid does not offer in the form apply needs, reached through the
// friendship LSGrid grants GridDelta (see GridDelta::apply).
struct GridDeltaAccess {
    static void set_shunt_min_section_count(LSGrid & g, int id, int min_count){ g.shunts_.set_min_section_count(id, min_count); }
    static void change_station_v(LSGrid & g, int id, int side, real_type v){ g.hvdc_lines_.change_v_side_nothrow(id, side, v, g.algo_controler_); }
    static void set_station_q(LSGrid & g, int id, int side, real_type q){ g.hvdc_lines_.set_station_q_as_stored(id, side, q, g.algo_controler_); }
    static void set_station_p(LSGrid & g, int id, int side, real_type p){ g.hvdc_lines_.set_station_p_as_stored(id, side, p, g.algo_controler_); }
    static void set_droop_parameters_rad(LSGrid & g, int id, real_type p0, real_type k_rad){
        g.hvdc_lines_.set_droop_parameters_rad(id, p0, k_rad, g.algo_controler_);
    }
    // the stored bus of a disconnected element (or end) set to -1, which no setter writes
    static void forget_bus_load(LSGrid & g, int id){ g.loads_.forget_bus(id, g.algo_controler_, g.substations_); }
    static void forget_bus_gen(LSGrid & g, int id){ g.generators_.forget_bus(id, g.algo_controler_, g.substations_); }
    static void forget_bus_sgen(LSGrid & g, int id){ g.sgens_.forget_bus(id, g.algo_controler_, g.substations_); }
    static void forget_bus_storage(LSGrid & g, int id){ g.storages_.forget_bus(id, g.algo_controler_, g.substations_); }
    static void forget_bus_shunt(LSGrid & g, int id){ g.shunts_.forget_bus(id, g.algo_controler_, g.substations_); }
    static void forget_bus_svc(LSGrid & g, int id){ g.svcs_.forget_bus(id, g.algo_controler_, g.substations_); }
    static void forget_bus_line(LSGrid & g, int id, bool side_1){ g.powerlines_.forget_bus_side(id, side_1, g.algo_controler_, g.substations_); }
    static void forget_bus_trafo(LSGrid & g, int id, bool side_1){ g.trafos_.forget_bus_side(id, side_1, g.algo_controler_, g.substations_); }
    static void forget_bus_dcline(LSGrid & g, int id, bool side_1){ g.hvdc_lines_.forget_bus_side(id, side_1, g.algo_controler_, g.substations_); }
    static void check_regulated_element(const LSGrid & g, const std::string & where, TerminalKind kind, int id,
                                        bool itself_allowed, bool none_allowed){
        g._check_regulated_element(where, kind, id, itself_allowed, none_allowed);
    }
    // no angle reference chosen yet (the next solve applies the rule), which no setter writes
    static void forget_angle_ref_bus(LSGrid & g){ g._choose_angle_ref_bus(-1, false); }
    // ---- the switches: see GridDelta::apply
    using MovedTopologies = LSGrid::MovedTopologies;
    using WishedBuses = LSGrid::WishedBuses;
    using TerminalKey = LSGrid::TerminalKey;
    static TerminalKey terminal_key(TerminalKind kind, int id){ return LSGrid::_terminal_key(kind, id); }
    static bool held_off(const LSGrid & g, TerminalKind kind, int id){ return g.held_off_.count(LSGrid::_terminal_key(kind, id)) != 0; }
    static bool droop_suspended(const LSGrid & g, int id){ return g.suspended_.count(LSGrid::_terminal_key(TerminalKind::HVDC_SIDE_1, id)) != 0; }
    static void suspend_droop(LSGrid & g, int id){ g.suspended_.insert(LSGrid::_terminal_key(TerminalKind::HVDC_SIDE_1, id)); }
    // the substation and the node (-1: none) of one end, and whether its switches say its bus,
    // with the substations of `moved` (nullptr: none) as they are there
    static int sub_of(const LSGrid & g, TerminalKind kind, int id){ return g._terminal_state(kind, id).sub_id; }
    // the status (an EndStatus, see below) and the stored bus of one end
    static std::pair<int, int> connection(const LSGrid & g, TerminalKind kind, int id){
        const LSGrid::TerminalState term = g._terminal_state(kind, id);
        return std::make_pair(term.on ? 1 : (held_off(g, kind, id) ? 2 : 0), term.bus.cast_int());
    }
    static bool has_node(const LSGrid & g, TerminalKind kind, int id){ return g._terminal_state(kind, id).node >= 0; }
    static bool follows_switches(const LSGrid & g, TerminalKind kind, int id, const MovedTopologies * moved){
        const LSGrid::TerminalState term = g._terminal_state(kind, id);
        return term.node >= 0 && g._topology_in(term.sub_id, moved).follows_switches();
    }
    static void set_topologies(LSGrid & g, MovedTopologies & moved, const WishedBuses & wished){ g._commit_switches(moved, false, &wished); }
    // what a delta says of an end that does not follow switches and is off, once the bus actions
    // are reconciled: held off, or not
    static void set_held_off(LSGrid & g, TerminalKind kind, int id, bool held){
        const LSGrid::TerminalState term = g._terminal_state(kind, id);
        if(held && !term.on && !g._follows_switches(term)) g.held_off_.insert(LSGrid::_terminal_key(kind, id));
        else g.held_off_.erase(LSGrid::_terminal_key(kind, id));
    }
    // back on its switches, no element moving: for a substation where the delta itself says that
    // some elements are not where the switches lead
    static void follow_switches_again(LSGrid & g, int sub_id){
        SubstationTopology & topo = g.substations_.topology(sub_id);
        if(topo.follows_switches()) return;
        topo.set_kind(TopologyKind::NODE_BREAKER);
        if(!topo.labels_ready()) g.substations_.label(sub_id);
        for(const Terminal & term : topo.terminals()) g.held_off_.erase(LSGrid::_terminal_key(term.kind, term.el_id));
        if(g.regulates_a_section_) g.algo_controler_.tell_regulated_element_moved();
        g._elements_moved();
    }
    // the bus of a busbar section of a substation that does not follow its switches
    static void keep_bbs_bus(LSGrid & g, int bbs_id, int local_bus){
        SubstationTopology & topo = g.substations_.topology(g.substations_.bbs_sub(bbs_id));
        const int local_id = g.substations_.bbs_local(bbs_id);
        if(topo.bbs_bus(local_id) == local_bus) return;
        topo.keep_bbs_bus(local_id, local_bus);
        if(g.regulates_a_section_) g.algo_controler_.tell_regulated_element_moved();
        g._elements_moved();
    }
    static void set_cut_off(LSGrid & g, int sub_id, bool cut_off){
        std::vector<int> & subs = g.cut_off_subs_;
        const auto it = std::lower_bound(subs.begin(), subs.end(), sub_id);
        const bool is_there = it != subs.end() && *it == sub_id;
        if(cut_off && !is_there) subs.insert(it, sub_id);
        else if(!cut_off && is_there) subs.erase(it);
    }
    static void set_displaced_angle_ref(LSGrid & g, int bus, bool by_user){
        g.displaced_angle_ref_bus_ = bus;
        g.displaced_angle_ref_by_user_ = by_user;
    }
    // the bus the rule chose while that element has none
    static void stand_in_angle_ref_bus(LSGrid & g, int bus){ g._move_angle_ref(bus, false); }
};

namespace {

using VT = GridDelta::ValueType;

struct Cell {
    real_type r = 0.;
    int a = 0;
    int b = 0;
};
using Row = std::vector<Cell>;
using Rows = std::vector<const Row *>;

Cell R(real_type v) { Cell c; c.r = v; return c; }
Cell I(int v) { Cell c; c.a = v; return c; }
Cell B(bool v) { Cell c; c.a = v ? 1 : 0; return c; }
Cell BS(int sub, int busbar) { Cell c; c.a = sub; c.b = busbar; return c; }
Cell EL(TerminalKind kind, int id) { Cell c; c.a = static_cast<int>(kind); c.b = id; return c; }
TerminalKind kind_of(const Cell & c) { return static_cast<TerminalKind>(c.a); }  // (checked by _check_target)

bool same_real(real_type x, real_type y)
{
    if(std::isnan(x) || std::isnan(y)) return std::isnan(x) && std::isnan(y);
    return x == y;
}

/// a value made of two integers
bool is_pair(VT vtype) { return vtype == VT::BUS || vtype == VT::ELEMENT; }

bool same_cell(VT vtype, const Cell & x, const Cell & y)
{
    switch(vtype){
        case VT::REAL: return same_real(x.r, y.r);
        case VT::BUS:
        case VT::ELEMENT: return x.a == y.a && x.b == y.b;
        default: return x.a == y.a;
    }
}

// the status of an end: ST_OFF_FOR_NOW is off as ST_OFF, but put back by a later projection of the
// switches (LSGrid::get_terminals_held_off), as the droop of an HVDC line can be too
enum EndStatus : int {ST_OFF = 0, ST_ON = 1, ST_OFF_FOR_NOW = 2};
Cell end_status(const LSGrid & grid, TerminalKind kind, int id, bool on)
{
    return I(on ? ST_ON : (GridDeltaAccess::held_off(grid, kind, id) ? ST_OFF_FOR_NOW : ST_OFF));
}

enum Phase : int {PH_BUS = 0, PH_STATUS, PH_TAP, PH_SETPOINT, PH_MODE, PH_SLACK, PH_SLACK_WEIGHT,
                  PH_AFTER, PH_GRID, NB_PHASES};

constexpr real_type NaN = std::numeric_limits<real_type>::quiet_NaN();

// ---- buses: a grid bus id is `sub + (busbar - 1) * n_sub` (SubstationContainer) --------
int busbar_of(int bus, int n_sub) { return bus < 0 ? -1 : bus / n_sub + 1; }
Cell bus_cell(int bus, int n_sub) { return bus < 0 ? BS(-1, -1) : BS(bus % n_sub, bus / n_sub + 1); }
int bus_of(int sub, int busbar, int n_sub) { return (busbar < 0 || sub < 0) ? -1 : sub + (busbar - 1) * n_sub; }
int bus_of(const Cell & c, int n_sub) { return bus_of(c.a, c.b, n_sub); }

// a per-element vector held by the grid, an empty one meaning NaN everywhere
real_type grid_vector_at(const Eigen::Ref<const RealVect> & vect, int id)
{
    return vect.size() == 0 ? NaN : vect(id);
}
// the same vector with some entries written, empty again when it holds nothing but NaN
RealVect grid_vector_with(const Eigen::Ref<const RealVect> & vect, int nb, const std::vector<int> & ids,
                          const Rows & rows, int field)
{
    RealVect res = vect.size() == 0 ? RealVect::Constant(nb, NaN) : RealVect(vect);
    for(std::size_t k = 0; k < ids.size(); ++k) res(ids[k]) = (*rows[k])[field].r;
    if(res.array().isNaN().all()) return RealVect();
    return res;
}

struct FieldMeta {
    std::string name;
    VT vtype;
    int phase;
    int leader;  // the field whose writer writes this one (itself for a leader)
};

using Writer = std::function<void(LSGrid &, const std::vector<int> &, const Rows &)>;

class KindDef
{
    public:
        virtual ~KindDef() = default;
        std::string name;
        std::vector<FieldMeta> fields;
        std::vector<Writer> writers;  // empty for a follower

        virtual int nb(const LSGrid & grid) const = 0;
        virtual void read(const LSGrid & grid, int id, Row & row) const = 0;
        // the structure fields of an element, flattened, compared with the tolerance
        virtual void structure(const LSGrid & grid, int id, std::vector<real_type> & out) const = 0;
        // its names (nullptr: a kind without names)
        virtual const std::vector<std::string> * names(const LSGrid & grid) const = 0;
        // the first element without a substation id, -1 if every one has one
        virtual int missing_subid(const LSGrid & grid) const = 0;
        // the substation of the end `side` (1 or 2; 1 for a one-sided element)
        virtual int subid(const LSGrid & grid, int id, int side) const = 0;
        // why the element cannot end with `row` -- a field holds a value its setter refuses --
        // or nothing if it can: asked before anything is written
        virtual std::string refusal(const LSGrid & grid, int id, const Row & row) const = 0;

        int index(const std::string & field_name) const {
            for(std::size_t f = 0; f < fields.size(); ++f) if(fields[f].name == field_name) return static_cast<int>(f);
            return -1;
        }
};

template<class Info>
class KindT final : public KindDef
{
    public:
        using InfoType = Info;
        using Reader = std::function<Cell(const Info &, const LSGrid &, int)>;
        std::function<int(const LSGrid &)> nb_fun;
        std::function<Info(const LSGrid &, int)> info_fun;
        std::function<void(const Info &, const LSGrid &, int, std::vector<real_type> &)> structure_fun;
        std::function<const std::vector<std::string> *(const LSGrid &)> names_fun;
        std::function<int(const LSGrid &)> missing_subid_fun;
        std::function<int(const LSGrid &, int, int)> subid_fun;
        std::vector<Reader> readers;
        // why the element cannot be given the field's value of the row (empty: it can)
        using Check = std::function<std::string(const Info &, const Row &)>;
        std::vector<Check> checks;  // empty for a field every value of which can be written

        // `expected`: the index the caller's enum gives the field, checked
        void add(int expected, const char * field_name, VT vtype, int phase, Reader reader, Writer writer){
            _check_index(expected, field_name);
            fields.push_back(FieldMeta{field_name, vtype, phase, expected});
            readers.push_back(std::move(reader));
            writers.push_back(std::move(writer));
            checks.push_back(Check());
        }
        /// the values field `field` (already added) takes: an integer is a position, a count
        /// or a mode, and its setter refuses the others
        void check(int field, Check fun){
            checks.at(static_cast<std::size_t>(field)) = std::move(fun);
            has_checks_ = true;
        }
        /// a field written by the writer of `leader` (same phase)
        void follow(int expected, const char * field_name, VT vtype, int leader, Reader reader){
            _check_index(expected, field_name);
            fields.push_back(FieldMeta{field_name, vtype, fields.at(static_cast<std::size_t>(leader)).phase, leader});
            readers.push_back(std::move(reader));
            writers.push_back(Writer());
            checks.push_back(Check());
        }

        int nb(const LSGrid & grid) const override { return nb_fun(grid); }
        void read(const LSGrid & grid, int id, Row & row) const override {
            const Info info = info_fun(grid, id);
            row.resize(readers.size());
            for(std::size_t f = 0; f < readers.size(); ++f) row[f] = readers[f](info, grid, id);
        }
        void structure(const LSGrid & grid, int id, std::vector<real_type> & out) const override {
            out.clear();
            if(structure_fun) structure_fun(info_fun(grid, id), grid, id, out);
        }
        const std::vector<std::string> * names(const LSGrid & grid) const override {
            return names_fun ? names_fun(grid) : nullptr;
        }
        int missing_subid(const LSGrid & grid) const override {
            return missing_subid_fun ? missing_subid_fun(grid) : -1;
        }
        int subid(const LSGrid & grid, int id, int side) const override {
            return subid_fun ? subid_fun(grid, id, side) : -1;
        }
        std::string refusal(const LSGrid & grid, int id, const Row & row) const override {
            if(!has_checks_) return std::string();
            const Info info = info_fun(grid, id);
            for(std::size_t f = 0; f < checks.size(); ++f){
                if(!checks[f]) continue;
                // the value the element already has is not written: a field the element has
                // no use for (the tap of a transformer without a changer) stays as it is
                if(same_cell(fields[f].vtype, readers[f](info, grid, id), row[f])) continue;
                const std::string reason = checks[f](info, row);
                if(!reason.empty()) return "the " + fields[f].name + " " + std::to_string(row[f].a) + ": " + reason;
            }
            return std::string();
        }

    private:
        bool has_checks_ = false;
        void _check_index(int expected, const char * field_name) const {
            if(expected != static_cast<int>(fields.size())){
                throw std::logic_error(std::string("GridDelta: field table out of order at ") + name + "." + field_name);
            }
        }
};

// ---- helpers shared by the kinds -------------------------------------------------------

int first_missing(const IntVect & subid, int nb)
{
    if(subid.size() != nb) return nb > 0 ? 0 : -1;
    for(int i = 0; i < nb; ++i) if(subid(i) < 0) return i;
    return -1;
}

template<class Container>
int missing_one_side(const Container & cont) { return first_missing(cont.get_subid(), static_cast<int>(cont.nb())); }

template<class Container>
int missing_two_sides(const Container & cont)
{
    const int nb = static_cast<int>(cont.nb());
    const int m1 = first_missing(cont.get_subid_side_1(), nb);
    if(m1 >= 0) return m1;
    return first_missing(cont.get_subid_side_2(), nb);
}

void push(std::vector<real_type> & out, cplx_type v) { out.push_back(std::real(v)); out.push_back(std::imag(v)); }

// a KindT check: nothing if `value` is one of [low, high], else `what` and the two bounds
std::string in_range(int value, int low, int high, const char * what)
{
    if(value >= low && value <= high) return std::string();
    return std::string(what) + " from " + std::to_string(low) + " to " + std::to_string(high) + ".";
}

// a KindT check of an EndStatus field
template<class Info>
std::function<std::string(const Info &, const Row &)> end_status_check(int field)
{
    return [field](const Info &, const Row & row){
        return in_range(row[static_cast<std::size_t>(field)].a, ST_OFF, ST_OFF_FOR_NOW, "off, on and off until a projection go");
    };
}

// the one-sided structure: substation, node (-1: none) and topology position
template<class Info>
void one_side_structure(const Info & info, std::vector<real_type> & out)
{
    out.push_back(info.sub_id);
    out.push_back(info.node_id);
    out.push_back(info.pos_topo_vect);
}

template<class Info>
void two_sides_structure(const Info & info, std::vector<real_type> & out)
{
    out.push_back(info.sub_1_id);
    out.push_back(info.sub_2_id);
    out.push_back(info.node_1_id);
    out.push_back(info.node_2_id);
    out.push_back(info.pos_1_topo_vect);
    out.push_back(info.pos_2_topo_vect);
}

// a branch's three statuses, reached from any state with the grid's own mutators
template<class Deact, class React, class Deact1, class Deact2, class React1, class React2>
void write_branch_status(int id, bool global, bool side1, bool side2, Deact deact, React react,
                         Deact1 deact1, Deact2 deact2, React1 react1, React2 react2)
{
    if(global){
        react(id);
        if(!side1) deact1(id);
        if(!side2) deact2(id);
    }else{
        deact(id);
        if(side1) react1(id);
        if(side2) react2(id);
    }
}

// ---- the kinds ---------------------------------------------------------------------------
// (each enum lists the fields in the order they are added, checked at registration)

// a slack_status a setter accepts (a SlackStatus)
std::string slack_status_refusal(int value)
{
    if(value >= static_cast<int>(SlackStatus::NO_SHARE) && value <= static_cast<int>(SlackStatus::AT_UPPER_BOUND)) return std::string();
    return "not a SlackStatus (0 to 3)";
}

// a shunt or a tap changer (`regulating`) that regulates nothing (`element`): refused by their setters
std::string regulates_nothing(const Cell & regulating, const Cell & element)
{
    if(regulating.a == 0 || kind_of(element) != TerminalKind::NONE) return std::string();
    return "it would regulate a voltage, and nothing says which (NONE).";
}

// the fields every unit that can take part in balancing the active power carries (see
// SlackParticipation), each written on its own; `set_*` are the LSGrid setters of the kind
template<class Info, class SetCanJoin, class SetWeight, class SetStatus>
void add_slack_fields(KindT<Info> & k, int f_can_join, int f_weight, int f_status,
                      SetCanJoin set_can_join, SetWeight set_weight, SetStatus set_status)
{
    k.add(f_can_join, "can_join_slack", VT::BOOL, PH_SLACK, [](const Info & i, const LSGrid &, int){ return B(i.can_join_slack); },
          [f_can_join, set_can_join](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
              for(std::size_t n = 0; n < ids.size(); ++n) set_can_join(g, ids[n], (*rows[n])[static_cast<std::size_t>(f_can_join)].a != 0);
          });
    k.add(f_weight, "slack_weight", VT::REAL, PH_SLACK_WEIGHT, [](const Info & i, const LSGrid &, int){ return R(i.slack_weight); },
          [f_weight, set_weight](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
              for(std::size_t n = 0; n < ids.size(); ++n) set_weight(g, ids[n], (*rows[n])[static_cast<std::size_t>(f_weight)].r);
          });
    k.add(f_status, "slack_status", VT::INT, PH_SLACK, [](const Info & i, const LSGrid &, int){ return I(static_cast<int>(i.slack_status)); },
          [f_status, set_status](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
              for(std::size_t n = 0; n < ids.size(); ++n) set_status(g, ids[n], static_cast<SlackStatus>((*rows[n])[static_cast<std::size_t>(f_status)].a));
          });
    k.check(f_status, [f_status](const Info &, const Row & row){ return slack_status_refusal(row[static_cast<std::size_t>(f_status)].a); });
}

std::unique_ptr<KindDef> make_load()
{
    auto k = std::unique_ptr<KindT<LoadInfo> >(new KindT<LoadInfo>());
    enum {F_STATUS, F_BUS, F_P, F_Q, F_CAN_JOIN_SLACK, F_SLACK_WEIGHT, F_SLACK_STATUS};
    k->name = "load";
    k->nb_fun = [](const LSGrid & g){ return static_cast<int>(g.get_loads().nb()); };
    k->info_fun = [](const LSGrid & g, int id){ return g.get_loads()[id]; };
    k->names_fun = [](const LSGrid & g){ return &g.get_loads().get_names(); };
    k->missing_subid_fun = [](const LSGrid & g){ return missing_one_side(g.get_loads()); };
    k->subid_fun = [](const LSGrid & g, int id, int){ return g.get_loads().get_subid()(id); };
    k->structure_fun = [](const LoadInfo & info, const LSGrid &, int, std::vector<real_type> & out){ one_side_structure(info, out); };
    k->add(F_STATUS, "status", VT::INT, PH_STATUS, [](const LoadInfo & i, const LSGrid & g, int id){ return end_status(g, TerminalKind::LOAD, id, i.connected); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){ if((*rows[n])[F_STATUS].a == ST_ON) g.reactivate_load(ids[n]);
                   else{ g.deactivate_load(ids[n]); if((*rows[n])[F_BUS].a < 0) GridDeltaAccess::forget_bus_load(g, ids[n]); } }
           });
    k->check(F_STATUS, end_status_check<std::remove_reference<decltype(*k)>::type::InfoType>(F_STATUS));
    k->add(F_BUS, "bus", VT::BUSBAR, PH_BUS,
           [](const LoadInfo &, const LSGrid & g, int id){ return I(busbar_of(g.get_loads().get_bus_id()(id).cast_int(), g.get_n_sub())); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const int bus = bus_of(g.get_loads().get_subid()(ids[n]), (*rows[n])[F_BUS].a, g.get_n_sub());
                   if(bus >= 0) g.change_bus_load(ids[n], GridModelBusId(bus));
                   else if(!g.get_loads().get_status(ids[n])) GridDeltaAccess::forget_bus_load(g, ids[n]);  // else: by the status, once off
               }
           });
    k->add(F_P, "p", VT::REAL, PH_SETPOINT, [](const LoadInfo & i, const LSGrid &, int){ return R(i.target_p_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_p_load(ids[n], (*rows[n])[F_P].r); });
    k->add(F_Q, "q", VT::REAL, PH_SETPOINT, [](const LoadInfo & i, const LSGrid &, int){ return R(i.target_q_mvar); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_q_load(ids[n], (*rows[n])[F_Q].r); });
    add_slack_fields(*k, F_CAN_JOIN_SLACK, F_SLACK_WEIGHT, F_SLACK_STATUS,
                     [](LSGrid & g, int id, bool v){ g.set_load_can_join_slack(id, v); },
                     [](LSGrid & g, int id, real_type w){ g.set_load_slack_weight(id, w); },
                     [](LSGrid & g, int id, SlackStatus st){ g.set_load_slack_status(id, st); });
    return std::unique_ptr<KindDef>(k.release());
}

std::unique_ptr<KindDef> make_sgen()
{
    auto k = std::unique_ptr<KindT<SGenInfo> >(new KindT<SGenInfo>());
    enum {F_STATUS, F_BUS, F_P, F_Q, F_MIN_P, F_MAX_P, F_MIN_Q, F_MAX_Q, F_CAN_JOIN_SLACK, F_SLACK_WEIGHT, F_SLACK_STATUS};
    k->name = "sgen";
    k->nb_fun = [](const LSGrid & g){ return static_cast<int>(g.get_static_generators().nb()); };
    k->info_fun = [](const LSGrid & g, int id){ return g.get_static_generators()[id]; };
    k->names_fun = [](const LSGrid & g){ return &g.get_static_generators().get_names(); };
    k->missing_subid_fun = [](const LSGrid & g){ return missing_one_side(g.get_static_generators()); };
    k->subid_fun = [](const LSGrid & g, int id, int){ return g.get_static_generators().get_subid()(id); };
    k->structure_fun = [](const SGenInfo & info, const LSGrid &, int, std::vector<real_type> & out){ one_side_structure(info, out); };
    k->add(F_STATUS, "status", VT::INT, PH_STATUS, [](const SGenInfo & i, const LSGrid & g, int id){ return end_status(g, TerminalKind::SGEN, id, i.connected); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){ if((*rows[n])[F_STATUS].a == ST_ON) g.reactivate_sgen(ids[n]);
                   else{ g.deactivate_sgen(ids[n]); if((*rows[n])[F_BUS].a < 0) GridDeltaAccess::forget_bus_sgen(g, ids[n]); } }
           });
    k->check(F_STATUS, end_status_check<std::remove_reference<decltype(*k)>::type::InfoType>(F_STATUS));
    k->add(F_BUS, "bus", VT::BUSBAR, PH_BUS,
           [](const SGenInfo &, const LSGrid & g, int id){ return I(busbar_of(g.get_static_generators().get_bus_id()(id).cast_int(), g.get_n_sub())); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const int bus = bus_of(g.get_static_generators().get_subid()(ids[n]), (*rows[n])[F_BUS].a, g.get_n_sub());
                   if(bus >= 0) g.change_bus_sgen(ids[n], GridModelBusId(bus));
                   else if(!g.get_static_generators().get_status(ids[n])) GridDeltaAccess::forget_bus_sgen(g, ids[n]);  // else: by the status, once off
               }
           });
    k->add(F_P, "p", VT::REAL, PH_SETPOINT, [](const SGenInfo & i, const LSGrid &, int){ return R(i.target_p_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_p_sgen(ids[n], (*rows[n])[F_P].r); });
    k->add(F_Q, "q", VT::REAL, PH_SETPOINT, [](const SGenInfo & i, const LSGrid &, int){ return R(i.target_q_mvar); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_q_sgen(ids[n], (*rows[n])[F_Q].r); });
    k->add(F_MIN_P, "min_p", VT::REAL, PH_SETPOINT, [](const SGenInfo & i, const LSGrid &, int){ return R(i.min_p_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   g.set_sgen_limits(ids[n], row[F_MIN_P].r, row[F_MAX_P].r, row[F_MIN_Q].r, row[F_MAX_Q].r);
               }
           });
    k->follow(F_MAX_P, "max_p", VT::REAL, F_MIN_P, [](const SGenInfo & i, const LSGrid &, int){ return R(i.max_p_mw); });
    k->follow(F_MIN_Q, "min_q", VT::REAL, F_MIN_P, [](const SGenInfo & i, const LSGrid &, int){ return R(i.min_q_mvar); });
    k->follow(F_MAX_Q, "max_q", VT::REAL, F_MIN_P, [](const SGenInfo & i, const LSGrid &, int){ return R(i.max_q_mvar); });
    add_slack_fields(*k, F_CAN_JOIN_SLACK, F_SLACK_WEIGHT, F_SLACK_STATUS,
                     [](LSGrid & g, int id, bool v){ g.set_sgen_can_join_slack(id, v); },
                     [](LSGrid & g, int id, real_type w){ g.set_sgen_slack_weight(id, w); },
                     [](LSGrid & g, int id, SlackStatus st){ g.set_sgen_slack_status(id, st); });
    return std::unique_ptr<KindDef>(k.release());
}

std::unique_ptr<KindDef> make_gen()
{
    auto k = std::unique_ptr<KindT<GenInfo> >(new KindT<GenInfo>());
    enum {F_STATUS, F_BUS, F_P, F_Q, F_V, F_MIN_Q, F_MAX_Q, F_MIN_P, F_MAX_P, F_CAN_BE_PV, F_REACTIVE_KEY,
          F_REACTIVE_RANGE_MAX, F_RAW_TARGET_Q, F_VOLTAGE_REGULATOR_ON, F_REGULATED_ELEMENT, F_CAN_JOIN_SLACK,
          F_SLACK_WEIGHT, F_SLACK_STATUS};
    k->name = "gen";
    k->nb_fun = [](const LSGrid & g){ return static_cast<int>(g.get_generators().nb()); };
    k->info_fun = [](const LSGrid & g, int id){ return g.get_generators()[id]; };
    k->names_fun = [](const LSGrid & g){ return &g.get_generators().get_names(); };
    k->missing_subid_fun = [](const LSGrid & g){ return missing_one_side(g.get_generators()); };
    k->subid_fun = [](const LSGrid & g, int id, int){ return g.get_generators().get_subid()(id); };
    k->structure_fun = [](const GenInfo & info, const LSGrid & g, int id, std::vector<real_type> & out){
        one_side_structure(info, out);
        // the capability curve: its points
        const auto & curves = g.get_gen_capability_curves();
        if(static_cast<std::size_t>(id) < curves.size()){
            out.push_back(static_cast<real_type>(curves[static_cast<std::size_t>(id)].size()));
            for(const auto & point : curves[static_cast<std::size_t>(id)]) out.insert(out.end(), point.begin(), point.end());
        }else{
            out.push_back(0.);
        }
    };
    k->add(F_STATUS, "status", VT::INT, PH_STATUS, [](const GenInfo & i, const LSGrid & g, int id){ return end_status(g, TerminalKind::GEN, id, i.connected); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               // the slack is written on its own, later: a reconnection keeps it as it is
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   if(row[F_STATUS].a == ST_ON){
                       g.reactivate_gen_keep_slack(ids[n]);
                   }else{
                       g.deactivate_gen(ids[n]);
                       if(row[F_BUS].a < 0) GridDeltaAccess::forget_bus_gen(g, ids[n]);
                   }
               }
           });
    k->check(F_STATUS, end_status_check<std::remove_reference<decltype(*k)>::type::InfoType>(F_STATUS));
    k->add(F_BUS, "bus", VT::BUSBAR, PH_BUS,
           [](const GenInfo &, const LSGrid & g, int id){ return I(busbar_of(g.get_generators().get_bus_id()(id).cast_int(), g.get_n_sub())); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const int bus = bus_of(g.get_generators().get_subid()(ids[n]), (*rows[n])[F_BUS].a, g.get_n_sub());
                   if(bus >= 0) g.change_bus_gen(ids[n], GridModelBusId(bus));
                   else if(!g.get_generators().get_status(ids[n])) GridDeltaAccess::forget_bus_gen(g, ids[n]);  // else: by the status, once off
               }
           });
    k->add(F_P, "p", VT::REAL, PH_SETPOINT, [](const GenInfo & i, const LSGrid &, int){ return R(i.target_p_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_p_gen_keep_slack(ids[n], (*rows[n])[F_P].r); });
    k->add(F_Q, "q", VT::REAL, PH_SETPOINT, [](const GenInfo & i, const LSGrid &, int){ return R(i.target_q_mvar); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_q_gen(ids[n], (*rows[n])[F_Q].r); });
    k->add(F_V, "v", VT::REAL, PH_SETPOINT, [](const GenInfo & i, const LSGrid &, int){ return R(i.target_vm_pu); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_v_gen(ids[n], (*rows[n])[F_V].r); });
    k->add(F_MIN_Q, "min_q", VT::REAL, PH_SETPOINT, [](const GenInfo & i, const LSGrid &, int){ return R(i.min_q_mvar); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n) g.set_gen_q_limits(ids[n], (*rows[n])[F_MIN_Q].r, (*rows[n])[F_MAX_Q].r);
           });
    k->follow(F_MAX_Q, "max_q", VT::REAL, F_MIN_Q, [](const GenInfo & i, const LSGrid &, int){ return R(i.max_q_mvar); });
    k->add(F_MIN_P, "min_p", VT::REAL, PH_SETPOINT, [](const GenInfo & i, const LSGrid &, int){ return R(i.min_p_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const auto & gens = g.get_generators();
               const int nb = static_cast<int>(gens.nb());
               RealVect lo(nb), hi(nb);
               for(int i = 0; i < nb; ++i){ const GenInfo info = gens[i]; lo(i) = info.min_p_mw; hi(i) = info.max_p_mw; }
               for(std::size_t n = 0; n < ids.size(); ++n){ lo(ids[n]) = (*rows[n])[F_MIN_P].r; hi(ids[n]) = (*rows[n])[F_MAX_P].r; }
               g.set_gen_p_limits(lo, hi);
           });
    k->follow(F_MAX_P, "max_p", VT::REAL, F_MIN_P, [](const GenInfo & i, const LSGrid &, int){ return R(i.max_p_mw); });
    k->add(F_CAN_BE_PV, "can_be_pv", VT::BOOL, PH_SETPOINT, [](const GenInfo & i, const LSGrid &, int){ return B(i.can_be_pv); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const auto & gens = g.get_generators();
               std::vector<bool> flags(gens.nb());
               for(std::size_t i = 0; i < flags.size(); ++i) flags[i] = gens[static_cast<int>(i)].can_be_pv;
               for(std::size_t n = 0; n < ids.size(); ++n) flags[static_cast<std::size_t>(ids[n])] = (*rows[n])[F_CAN_BE_PV].a != 0;
               g.set_gen_can_be_pv(flags);
           });
    k->add(F_REACTIVE_KEY, "reactive_key", VT::REAL, PH_SETPOINT, [](const GenInfo & i, const LSGrid &, int){ return R(i.reactive_key); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.set_gen_reactive_key(ids[n], (*rows[n])[F_REACTIVE_KEY].r); });
    k->add(F_REACTIVE_RANGE_MAX, "reactive_range_max", VT::REAL, PH_SETPOINT,
           [](const GenInfo &, const LSGrid & g, int id){ return R(grid_vector_at(g.get_gen_reactive_range_max(), id)); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               g.set_gen_reactive_range_max(grid_vector_with(g.get_gen_reactive_range_max(), static_cast<int>(g.get_generators().nb()), ids, rows, F_REACTIVE_RANGE_MAX));
           });
    k->add(F_RAW_TARGET_Q, "raw_target_q", VT::REAL, PH_SETPOINT,
           [](const GenInfo &, const LSGrid & g, int id){ return R(grid_vector_at(g.get_gen_raw_target_q(), id)); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               g.set_gen_raw_target_q(grid_vector_with(g.get_gen_raw_target_q(), static_cast<int>(g.get_generators().nb()), ids, rows, F_RAW_TARGET_Q));
           });
    k->add(F_VOLTAGE_REGULATOR_ON, "voltage_regulator_on", VT::BOOL, PH_MODE, [](const GenInfo & i, const LSGrid &, int){ return B(i.voltage_regulator_on); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.set_gen_voltage_regulator_on(ids[n], (*rows[n])[F_VOLTAGE_REGULATOR_ON].a != 0); });
    k->add(F_REGULATED_ELEMENT, "regulated_element", VT::ELEMENT, PH_MODE,
           [](const GenInfo & i, const LSGrid &, int){ return EL(i.regulated_type, i.regulated_id); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   // with its set-point: the nominal voltage it is relative to may change
                   g.set_gen_regulated_element(ids[n], kind_of(row[F_REGULATED_ELEMENT]), row[F_REGULATED_ELEMENT].b, row[F_V].r);
               }
           });
    add_slack_fields(*k, F_CAN_JOIN_SLACK, F_SLACK_WEIGHT, F_SLACK_STATUS,
                     [](LSGrid & g, int id, bool v){ g.set_gen_can_join_slack(id, v); },
                     [](LSGrid & g, int id, real_type w){ g.set_gen_slack_weight(id, w); },
                     [](LSGrid & g, int id, SlackStatus st){ g.set_gen_slack_status(id, st); });
    return std::unique_ptr<KindDef>(k.release());
}

std::unique_ptr<KindDef> make_storage()
{
    auto k = std::unique_ptr<KindT<StorageInfo> >(new KindT<StorageInfo>());
    enum {F_STATUS, F_BUS, F_P, F_Q, F_V, F_MIN_Q, F_MAX_Q, F_MIN_P, F_MAX_P, F_VOLTAGE_REGULATOR_ON, F_REGULATED_ELEMENT,
          F_CAN_JOIN_SLACK, F_SLACK_WEIGHT, F_SLACK_STATUS};
    k->name = "storage";
    k->nb_fun = [](const LSGrid & g){ return static_cast<int>(g.get_storages().nb()); };
    k->info_fun = [](const LSGrid & g, int id){ return g.get_storages()[id]; };
    k->names_fun = [](const LSGrid & g){ return &g.get_storages().get_names(); };
    k->missing_subid_fun = [](const LSGrid & g){ return missing_one_side(g.get_storages()); };
    k->subid_fun = [](const LSGrid & g, int id, int){ return g.get_storages().get_subid()(id); };
    k->structure_fun = [](const StorageInfo & info, const LSGrid &, int, std::vector<real_type> & out){ one_side_structure(info, out); };
    k->add(F_STATUS, "status", VT::INT, PH_STATUS, [](const StorageInfo & i, const LSGrid & g, int id){ return end_status(g, TerminalKind::STORAGE, id, i.connected); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){ if((*rows[n])[F_STATUS].a == ST_ON) g.reactivate_storage_keep_slack(ids[n]);
                   else{ g.deactivate_storage(ids[n]); if((*rows[n])[F_BUS].a < 0) GridDeltaAccess::forget_bus_storage(g, ids[n]); } }
           });
    k->check(F_STATUS, end_status_check<std::remove_reference<decltype(*k)>::type::InfoType>(F_STATUS));
    k->add(F_BUS, "bus", VT::BUSBAR, PH_BUS,
           [](const StorageInfo &, const LSGrid & g, int id){ return I(busbar_of(g.get_storages().get_bus_id()(id).cast_int(), g.get_n_sub())); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const int bus = bus_of(g.get_storages().get_subid()(ids[n]), (*rows[n])[F_BUS].a, g.get_n_sub());
                   if(bus >= 0) g.change_bus_storage(ids[n], GridModelBusId(bus));
                   else if(!g.get_storages().get_status(ids[n])) GridDeltaAccess::forget_bus_storage(g, ids[n]);  // else: by the status, once off
               }
           });
    k->add(F_P, "p", VT::REAL, PH_SETPOINT, [](const StorageInfo & i, const LSGrid &, int){ return R(i.target_p_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_p_storage(ids[n], (*rows[n])[F_P].r); });
    k->add(F_Q, "q", VT::REAL, PH_SETPOINT, [](const StorageInfo & i, const LSGrid &, int){ return R(i.target_q_mvar); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_q_storage(ids[n], (*rows[n])[F_Q].r); });
    k->add(F_V, "v", VT::REAL, PH_SETPOINT, [](const StorageInfo & i, const LSGrid &, int){ return R(i.target_vm_pu); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_v_storage(ids[n], (*rows[n])[F_V].r); });
    k->add(F_MIN_Q, "min_q", VT::REAL, PH_SETPOINT, [](const StorageInfo & i, const LSGrid &, int){ return R(i.min_q_mvar); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n) g.set_storage_q_limits(ids[n], (*rows[n])[F_MIN_Q].r, (*rows[n])[F_MAX_Q].r);
           });
    k->follow(F_MAX_Q, "max_q", VT::REAL, F_MIN_Q, [](const StorageInfo & i, const LSGrid &, int){ return R(i.max_q_mvar); });
    k->add(F_MIN_P, "min_p", VT::REAL, PH_SETPOINT, [](const StorageInfo & i, const LSGrid &, int){ return R(i.min_p_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const auto & sto = g.get_storages();
               const int nb = static_cast<int>(sto.nb());
               RealVect lo(nb), hi(nb);
               for(int i = 0; i < nb; ++i){ const StorageInfo info = sto[i]; lo(i) = info.min_p_mw; hi(i) = info.max_p_mw; }
               for(std::size_t n = 0; n < ids.size(); ++n){ lo(ids[n]) = (*rows[n])[F_MIN_P].r; hi(ids[n]) = (*rows[n])[F_MAX_P].r; }
               g.set_storage_p_limits(lo, hi);
           });
    k->follow(F_MAX_P, "max_p", VT::REAL, F_MIN_P, [](const StorageInfo & i, const LSGrid &, int){ return R(i.max_p_mw); });
    k->add(F_VOLTAGE_REGULATOR_ON, "voltage_regulator_on", VT::BOOL, PH_MODE, [](const StorageInfo & i, const LSGrid &, int){ return B(i.voltage_regulator_on); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.set_storage_voltage_regulator_on(ids[n], (*rows[n])[F_VOLTAGE_REGULATOR_ON].a != 0); });
    k->add(F_REGULATED_ELEMENT, "regulated_element", VT::ELEMENT, PH_MODE,
           [](const StorageInfo & i, const LSGrid &, int){ return EL(i.regulated_type, i.regulated_id); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   g.set_storage_regulated_element(ids[n], kind_of(row[F_REGULATED_ELEMENT]), row[F_REGULATED_ELEMENT].b, row[F_V].r);
               }
           });
    add_slack_fields(*k, F_CAN_JOIN_SLACK, F_SLACK_WEIGHT, F_SLACK_STATUS,
                     [](LSGrid & g, int id, bool v){ g.set_storage_can_join_slack(id, v); },
                     [](LSGrid & g, int id, real_type w){ g.set_storage_slack_weight(id, w); },
                     [](LSGrid & g, int id, SlackStatus st){ g.set_storage_slack_status(id, st); });
    return std::unique_ptr<KindDef>(k.release());
}

}  // namespace


namespace {

std::unique_ptr<KindDef> make_shunt()
{
    auto k = std::unique_ptr<KindT<ShuntInfo> >(new KindT<ShuntInfo>());
    enum {F_STATUS, F_BUS, F_SECTION_COUNT, F_P, F_Q, F_MIN_SECTION_COUNT, F_REGULATING, F_TARGET_VM, F_TARGET_DEADBAND,
          F_REGULATED_ELEMENT};
    k->name = "shunt";
    k->nb_fun = [](const LSGrid & g){ return static_cast<int>(g.get_shunts().nb()); };
    k->info_fun = [](const LSGrid & g, int id){ return g.get_shunts()[id]; };
    k->names_fun = [](const LSGrid & g){ return &g.get_shunts().get_names(); };
    k->missing_subid_fun = [](const LSGrid & g){ return missing_one_side(g.get_shunts()); };
    k->subid_fun = [](const LSGrid & g, int id, int){ return g.get_shunts().get_subid()(id); };
    k->structure_fun = [](const ShuntInfo & info, const LSGrid & g, int id, std::vector<real_type> & out){
        one_side_structure(info, out);
        // the section table
        const auto & p = g.get_shunts().get_section_p_mw(id);
        const auto & q = g.get_shunts().get_section_q_mvar(id);
        out.push_back(static_cast<real_type>(q.size()));
        out.insert(out.end(), p.begin(), p.end());
        out.insert(out.end(), q.begin(), q.end());
    };
    k->add(F_STATUS, "status", VT::INT, PH_STATUS, [](const ShuntInfo & i, const LSGrid & g, int id){ return end_status(g, TerminalKind::SHUNT, id, i.connected); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){ if((*rows[n])[F_STATUS].a == ST_ON) g.reactivate_shunt(ids[n]);
                   else{ g.deactivate_shunt(ids[n]); if((*rows[n])[F_BUS].a < 0) GridDeltaAccess::forget_bus_shunt(g, ids[n]); } }
           });
    k->check(F_STATUS, end_status_check<std::remove_reference<decltype(*k)>::type::InfoType>(F_STATUS));
    k->add(F_BUS, "bus", VT::BUSBAR, PH_BUS,
           [](const ShuntInfo &, const LSGrid & g, int id){ return I(busbar_of(g.get_shunts().get_bus_id()(id).cast_int(), g.get_n_sub())); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const int bus = bus_of(g.get_shunts().get_subid()(ids[n]), (*rows[n])[F_BUS].a, g.get_n_sub());
                   if(bus >= 0) g.change_bus_shunt(ids[n], GridModelBusId(bus));
                   else if(!g.get_shunts().get_status(ids[n])) GridDeltaAccess::forget_bus_shunt(g, ids[n]);  // else: by the status, once off
               }
           });
    // the count sets p and q from the table: before them
    k->add(F_SECTION_COUNT, "section_count", VT::INT, PH_TAP, [](const ShuntInfo & i, const LSGrid &, int){ return I(i.section_count); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_shunt_section_count(ids[n], (*rows[n])[F_SECTION_COUNT].a); });
    k->check(F_SECTION_COUNT, [](const ShuntInfo & i, const Row & row){
        if(!i.has_sections) return std::string("it has no sections.");
        return in_range(row[F_SECTION_COUNT].a, 0, i.max_section_count, "its sections on go");
    });
    k->add(F_P, "p", VT::REAL, PH_SETPOINT, [](const ShuntInfo & i, const LSGrid &, int){ return R(i.target_p_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_p_shunt(ids[n], (*rows[n])[F_P].r); });
    k->add(F_Q, "q", VT::REAL, PH_SETPOINT, [](const ShuntInfo & i, const LSGrid &, int){ return R(i.target_q_mvar); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_q_shunt(ids[n], (*rows[n])[F_Q].r); });
    k->add(F_MIN_SECTION_COUNT, "min_section_count", VT::INT, PH_SETPOINT, [](const ShuntInfo & i, const LSGrid &, int){ return I(i.min_section_count); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n) GridDeltaAccess::set_shunt_min_section_count(g, ids[n], (*rows[n])[F_MIN_SECTION_COUNT].a);
           });
    k->check(F_MIN_SECTION_COUNT, [](const ShuntInfo & i, const Row & row){
        return in_range(row[F_MIN_SECTION_COUNT].a, 0, i.max_section_count, "its fewest sections on go");
    });
    k->add(F_REGULATING, "regulating", VT::BOOL, PH_MODE, [](const ShuntInfo & i, const LSGrid &, int){ return B(i.regulating); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   g.set_shunt_section_regulation(ids[n], row[F_REGULATING].a != 0, row[F_TARGET_VM].r, row[F_TARGET_DEADBAND].r,
                                                  kind_of(row[F_REGULATED_ELEMENT]), row[F_REGULATED_ELEMENT].b);
               }
           });
    k->follow(F_TARGET_VM, "target_vm", VT::REAL, F_REGULATING, [](const ShuntInfo & i, const LSGrid &, int){ return R(i.target_vm_pu); });
    k->follow(F_TARGET_DEADBAND, "target_deadband", VT::REAL, F_REGULATING, [](const ShuntInfo & i, const LSGrid &, int){ return R(i.target_deadband_pu); });
    k->follow(F_REGULATED_ELEMENT, "regulated_element", VT::ELEMENT, F_REGULATING,
              [](const ShuntInfo & i, const LSGrid &, int){ return EL(i.regulated_type, i.regulated_id); });
    for(const int field : {F_REGULATING, F_REGULATED_ELEMENT}){
        k->check(field, [](const ShuntInfo &, const Row & row){ return regulates_nothing(row[F_REGULATING], row[F_REGULATED_ELEMENT]); });
    }
    return std::unique_ptr<KindDef>(k.release());
}

std::unique_ptr<KindDef> make_svc()
{
    auto k = std::unique_ptr<KindT<SvcInfo> >(new KindT<SvcInfo>());
    enum {F_STATUS, F_BUS, F_V, F_Q, F_SLOPE, F_B_MIN, F_B_MAX, F_STANDBY, F_STANDBY_LOW_VM, F_STANDBY_HIGH_VM,
          F_STANDBY_LOW_TARGET_VM, F_STANDBY_HIGH_TARGET_VM, F_B0, F_CAN_BE_PV, F_REGULATION_MODE, F_REGULATED_ELEMENT};
    k->name = "svc";
    k->nb_fun = [](const LSGrid & g){ return static_cast<int>(g.get_svcs().nb()); };
    k->info_fun = [](const LSGrid & g, int id){ return g.get_svcs()[id]; };
    k->names_fun = [](const LSGrid & g){ return &g.get_svcs().get_names(); };
    k->missing_subid_fun = [](const LSGrid & g){ return missing_one_side(g.get_svcs()); };
    k->subid_fun = [](const LSGrid & g, int id, int){ return g.get_svcs().get_subid()(id); };
    k->structure_fun = [](const SvcInfo & info, const LSGrid &, int, std::vector<real_type> & out){ one_side_structure(info, out); };
    k->add(F_STATUS, "status", VT::INT, PH_STATUS, [](const SvcInfo & i, const LSGrid & g, int id){ return end_status(g, TerminalKind::SVC, id, i.connected); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   if(row[F_STATUS].a == ST_ON){
                       g.reactivate_svc(ids[n]);
                   }else{
                       g.deactivate_svc(ids[n]);
                       if(row[F_BUS].a < 0) GridDeltaAccess::forget_bus_svc(g, ids[n]);
                   }
               }
           });
    k->check(F_STATUS, end_status_check<std::remove_reference<decltype(*k)>::type::InfoType>(F_STATUS));
    k->add(F_BUS, "bus", VT::BUSBAR, PH_BUS,
           [](const SvcInfo &, const LSGrid & g, int id){ return I(busbar_of(g.get_svcs().get_bus_id()(id).cast_int(), g.get_n_sub())); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const int bus = bus_of(g.get_svcs().get_subid()(ids[n]), (*rows[n])[F_BUS].a, g.get_n_sub());
                   if(bus >= 0) g.change_bus_svc(ids[n], GridModelBusId(bus));
                   else if(!g.get_svcs().get_status(ids[n])) GridDeltaAccess::forget_bus_svc(g, ids[n]);  // else: by the status, once off
               }
           });
    k->add(F_V, "v", VT::REAL, PH_SETPOINT, [](const SvcInfo & i, const LSGrid &, int){ return R(i.target_vm_pu); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_v_svc(ids[n], (*rows[n])[F_V].r); });
    k->add(F_Q, "q", VT::REAL, PH_SETPOINT, [](const SvcInfo & i, const LSGrid &, int){ return R(i.target_q_mvar); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_q_svc(ids[n], (*rows[n])[F_Q].r); });
    k->add(F_SLOPE, "slope", VT::REAL, PH_SETPOINT, [](const SvcInfo & i, const LSGrid &, int){ return R(i.slope_pu); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.set_svc_slope(ids[n], (*rows[n])[F_SLOPE].r); });
    k->add(F_B_MIN, "b_min", VT::REAL, PH_SETPOINT, [](const SvcInfo & i, const LSGrid &, int){ return R(i.b_min); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n) g.set_svc_b_limits(ids[n], (*rows[n])[F_B_MIN].r, (*rows[n])[F_B_MAX].r);
           });
    k->follow(F_B_MAX, "b_max", VT::REAL, F_B_MIN, [](const SvcInfo & i, const LSGrid &, int){ return R(i.b_max); });
    k->add(F_STANDBY, "standby", VT::BOOL, PH_SETPOINT, [](const SvcInfo & i, const LSGrid &, int){ return B(i.standby); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const auto & svcs = g.get_svcs();
               const int nb = static_cast<int>(svcs.nb());
               std::vector<bool> standby(static_cast<std::size_t>(nb));
               RealVect low(nb), high(nb), low_target(nb), high_target(nb);
               for(int i = 0; i < nb; ++i){
                   const SvcInfo info = svcs[i];
                   standby[static_cast<std::size_t>(i)] = info.standby;
                   low(i) = info.standby_low_vm_pu; high(i) = info.standby_high_vm_pu;
                   low_target(i) = info.standby_low_target_vm_pu; high_target(i) = info.standby_high_target_vm_pu;
               }
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   const int i = ids[n];
                   standby[static_cast<std::size_t>(i)] = row[F_STANDBY].a != 0;
                   low(i) = row[F_STANDBY_LOW_VM].r; high(i) = row[F_STANDBY_HIGH_VM].r;
                   low_target(i) = row[F_STANDBY_LOW_TARGET_VM].r; high_target(i) = row[F_STANDBY_HIGH_TARGET_VM].r;
               }
               g.set_svc_standby(standby, low, high, low_target, high_target);
           });
    k->follow(F_STANDBY_LOW_VM, "standby_low_vm", VT::REAL, F_STANDBY, [](const SvcInfo & i, const LSGrid &, int){ return R(i.standby_low_vm_pu); });
    k->follow(F_STANDBY_HIGH_VM, "standby_high_vm", VT::REAL, F_STANDBY, [](const SvcInfo & i, const LSGrid &, int){ return R(i.standby_high_vm_pu); });
    k->follow(F_STANDBY_LOW_TARGET_VM, "standby_low_target_vm", VT::REAL, F_STANDBY, [](const SvcInfo & i, const LSGrid &, int){ return R(i.standby_low_target_vm_pu); });
    k->follow(F_STANDBY_HIGH_TARGET_VM, "standby_high_target_vm", VT::REAL, F_STANDBY, [](const SvcInfo & i, const LSGrid &, int){ return R(i.standby_high_target_vm_pu); });
    k->add(F_B0, "b0", VT::REAL, PH_SETPOINT, [](const SvcInfo & i, const LSGrid &, int){ return R(i.b0_pu); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const auto & svcs = g.get_svcs();
               const int nb = static_cast<int>(svcs.nb());
               RealVect b0(nb);
               for(int i = 0; i < nb; ++i) b0(i) = svcs[i].b0_pu;
               for(std::size_t n = 0; n < ids.size(); ++n) b0(ids[n]) = (*rows[n])[F_B0].r;
               g.set_svc_b0(b0);
           });
    k->add(F_CAN_BE_PV, "can_be_pv", VT::BOOL, PH_SETPOINT, [](const SvcInfo & i, const LSGrid &, int){ return B(i.can_be_pv); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const auto & svcs = g.get_svcs();
               std::vector<bool> flags(svcs.nb());
               for(std::size_t i = 0; i < flags.size(); ++i) flags[i] = svcs[static_cast<int>(i)].can_be_pv;
               for(std::size_t n = 0; n < ids.size(); ++n) flags[static_cast<std::size_t>(ids[n])] = (*rows[n])[F_CAN_BE_PV].a != 0;
               g.set_svc_can_be_pv(flags);
           });
    // the mode and what it regulates in one group
    k->add(F_REGULATION_MODE, "regulation_mode", VT::INT, PH_MODE, [](const SvcInfo & i, const LSGrid &, int){ return I(i.regulation_mode); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   g.set_svc_regulated_element(ids[n], kind_of(row[F_REGULATED_ELEMENT]), row[F_REGULATED_ELEMENT].b, row[F_V].r);
                   g.set_svc_regulation_mode(ids[n], row[F_REGULATION_MODE].a);
               }
           });
    k->check(F_REGULATION_MODE, [](const SvcInfo &, const Row & row){
        return in_range(row[F_REGULATION_MODE].a, 0, 2, "the modes (OFF, VOLTAGE, REACTIVE_POWER) go");
    });
    k->follow(F_REGULATED_ELEMENT, "regulated_element", VT::ELEMENT, F_REGULATION_MODE,
              [](const SvcInfo & i, const LSGrid &, int){ return EL(i.regulated_type, i.regulated_id); });
    return std::unique_ptr<KindDef>(k.release());
}

// the fields every branch has: three statuses, two busbars, two current limits
enum BranchField {BF_STATUS, BF_STATUS1, BF_STATUS2, BF_BUS1, BF_BUS2, BF_LIMIT1, BF_LIMIT2, BF_END};

template<class Info, class Container>
void add_branch_fields(KindT<Info> & k, TerminalKind end_1,
                       std::function<const Container &(const LSGrid &)> cont,
                       Writer status_writer,
                       std::function<void(LSGrid &, int, int)> bus1, std::function<void(LSGrid &, int, int)> bus2,
                       std::function<void(LSGrid &, int, bool)> forget)
{
    // the busbar of a disconnected end may be "none" (-1): written once the end is off, by
    // the busbar writer if it is off already, else right after the status
    Writer status_then_forget = [cont, status_writer, forget](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
        status_writer(g, ids, rows);
        for(std::size_t n = 0; n < ids.size(); ++n){
            if((*rows[n])[BF_BUS1].a < 0 && !cont(g).get_connected_side_1(ids[n])) forget(g, ids[n], true);
            if((*rows[n])[BF_BUS2].a < 0 && !cont(g).get_connected_side_2(ids[n])) forget(g, ids[n], false);
        }
    };
    k.nb_fun = [cont](const LSGrid & g){ return static_cast<int>(cont(g).nb()); };
    k.info_fun = [cont](const LSGrid & g, int id){ return cont(g)[id]; };
    k.names_fun = [cont](const LSGrid & g){ return &cont(g).get_names(); };
    k.missing_subid_fun = [cont](const LSGrid & g){ return missing_two_sides(cont(g)); };
    k.subid_fun = [cont](const LSGrid & g, int id, int side){ return side == 1 ? cont(g).get_subid_side_1()(id) : cont(g).get_subid_side_2()(id); };
    k.add(BF_STATUS, "status", VT::BOOL, PH_STATUS, [](const Info & i, const LSGrid &, int){ return B(i.connected_global); }, status_then_forget);
    k.follow(BF_STATUS1, "status1", VT::INT, BF_STATUS,
             [end_1](const Info & i, const LSGrid & g, int id){ return end_status(g, end_1, id, i.connected_1); });
    k.follow(BF_STATUS2, "status2", VT::INT, BF_STATUS,
             [end_1](const Info & i, const LSGrid & g, int id){ return end_status(g, other_branch_end(end_1), id, i.connected_2); });
    k.check(BF_STATUS1, end_status_check<Info>(BF_STATUS1));
    k.check(BF_STATUS2, end_status_check<Info>(BF_STATUS2));
    k.add(BF_BUS1, "bus1", VT::BUSBAR, PH_BUS,
          [cont](const Info &, const LSGrid & g, int id){ return I(busbar_of(cont(g).get_bus_id_side_1()(id).cast_int(), g.get_n_sub())); },
          [cont, bus1, forget](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
              for(std::size_t n = 0; n < ids.size(); ++n){
                  const int bus = bus_of(cont(g).get_subid_side_1()(ids[n]), (*rows[n])[BF_BUS1].a, g.get_n_sub());
                  if(bus >= 0) bus1(g, ids[n], bus);
                  else if(!cont(g).get_connected_side_1(ids[n])) forget(g, ids[n], true);
              }
          });
    k.add(BF_BUS2, "bus2", VT::BUSBAR, PH_BUS,
          [cont](const Info &, const LSGrid & g, int id){ return I(busbar_of(cont(g).get_bus_id_side_2()(id).cast_int(), g.get_n_sub())); },
          [cont, bus2, forget](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
              for(std::size_t n = 0; n < ids.size(); ++n){
                  const int bus = bus_of(cont(g).get_subid_side_2()(ids[n]), (*rows[n])[BF_BUS2].a, g.get_n_sub());
                  if(bus >= 0) bus2(g, ids[n], bus);
                  else if(!cont(g).get_connected_side_2(ids[n])) forget(g, ids[n], false);
              }
          });
}

// ... and the current limits of a line or a transformer (an HVDC line has none)
template<class Info, class Container>
void add_branch_limits(KindT<Info> & k,
                       std::function<const Container &(const LSGrid &)> cont,
                       std::function<void(LSGrid &, const RealVect &)> limit1, std::function<void(LSGrid &, const RealVect &)> limit2)
{
    k.add(BF_LIMIT1, "limit1", VT::REAL, PH_SETPOINT, [](const Info & i, const LSGrid &, int){ return R(i.limit_a1_ka); },
          [cont, limit1](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
              const int nb = static_cast<int>(cont(g).nb());
              RealVect lim(nb);
              for(int i = 0; i < nb; ++i) lim(i) = cont(g)[i].limit_a1_ka;
              for(std::size_t n = 0; n < ids.size(); ++n) lim(ids[n]) = (*rows[n])[BF_LIMIT1].r;
              limit1(g, lim);
          });
    k.add(BF_LIMIT2, "limit2", VT::REAL, PH_SETPOINT, [](const Info & i, const LSGrid &, int){ return R(i.limit_a2_ka); },
          [cont, limit2](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
              const int nb = static_cast<int>(cont(g).nb());
              RealVect lim(nb);
              for(int i = 0; i < nb; ++i) lim(i) = cont(g)[i].limit_a2_ka;
              for(std::size_t n = 0; n < ids.size(); ++n) lim(ids[n]) = (*rows[n])[BF_LIMIT2].r;
              limit2(g, lim);
          });
}

std::unique_ptr<KindDef> make_line()
{
    auto k = std::unique_ptr<KindT<LineInfo> >(new KindT<LineInfo>());
    k->name = "line";
    std::function<const LineContainer &(const LSGrid &)> cont = [](const LSGrid & g) -> const LineContainer & { return g.get_lines(); };
    add_branch_fields<LineInfo, LineContainer>(*k, TerminalKind::LINE_SIDE_1, cont,
        [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
            for(std::size_t n = 0; n < ids.size(); ++n){
                const Row & row = *rows[n];
                write_branch_status(ids[n], row[BF_STATUS].a != 0, row[BF_STATUS1].a == ST_ON, row[BF_STATUS2].a == ST_ON,
                    [&g](int i){ g.deactivate_powerline(i); }, [&g](int i){ g.reactivate_powerline(i); },
                    [&g](int i){ g.deactivate_powerline_side1(i); }, [&g](int i){ g.deactivate_powerline_side2(i); },
                    [&g](int i){ g.reactivate_powerline_side1(i); }, [&g](int i){ g.reactivate_powerline_side2(i); });
            }
        },
        [](LSGrid & g, int id, int bus){ g.change_bus1_powerline(id, GridModelBusId(bus)); },
        [](LSGrid & g, int id, int bus){ g.change_bus2_powerline(id, GridModelBusId(bus)); },
        [](LSGrid & g, int id, bool side_1){ GridDeltaAccess::forget_bus_line(g, id, side_1); });
    add_branch_limits<LineInfo, LineContainer>(*k, cont,
        [](LSGrid & g, const RealVect & lim){ g.set_line_current_limit_side1(lim); },
        [](LSGrid & g, const RealVect & lim){ g.set_line_current_limit_side2(lim); });
    k->structure_fun = [](const LineInfo & info, const LSGrid &, int, std::vector<real_type> & out){
        two_sides_structure(info, out);
        out.push_back(info.r_pu);
        out.push_back(info.x_pu);
        push(out, info.h1_pu);
        push(out, info.h2_pu);
    };
    return std::unique_ptr<KindDef>(k.release());
}

std::unique_ptr<KindDef> make_trafo()
{
    auto k = std::unique_ptr<KindT<TrafoInfo> >(new KindT<TrafoInfo>());
    enum {F_RATIO_TAP = BF_END, F_PHASE_TAP, F_RATIO, F_SHIFT, F_RATIO_REGULATING, F_RATIO_TARGET, F_RATIO_DEADBAND,
          F_RATIO_REGULATED_ELEMENT, F_PHASE_REGULATION_MODE, F_PHASE_REGULATING, F_PHASE_TARGET, F_PHASE_DEADBAND,
          F_PHASE_REGULATED_SIDE};
    k->name = "trafo";
    std::function<const TrafoContainer &(const LSGrid &)> cont = [](const LSGrid & g) -> const TrafoContainer & { return g.get_trafos(); };
    add_branch_fields<TrafoInfo, TrafoContainer>(*k, TerminalKind::TRAFO_SIDE_1, cont,
        [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
            for(std::size_t n = 0; n < ids.size(); ++n){
                const Row & row = *rows[n];
                write_branch_status(ids[n], row[BF_STATUS].a != 0, row[BF_STATUS1].a == ST_ON, row[BF_STATUS2].a == ST_ON,
                    [&g](int i){ g.deactivate_trafo(i); }, [&g](int i){ g.reactivate_trafo(i); },
                    [&g](int i){ g.deactivate_trafo_side1(i); }, [&g](int i){ g.deactivate_trafo_side2(i); },
                    [&g](int i){ g.reactivate_trafo_side1(i); }, [&g](int i){ g.reactivate_trafo_side2(i); });
            }
        },
        [](LSGrid & g, int id, int bus){ g.change_bus1_trafo(id, GridModelBusId(bus)); },
        [](LSGrid & g, int id, int bus){ g.change_bus2_trafo(id, GridModelBusId(bus)); },
        [](LSGrid & g, int id, bool side_1){ GridDeltaAccess::forget_bus_trafo(g, id, side_1); });
    add_branch_limits<TrafoInfo, TrafoContainer>(*k, cont,
        [](LSGrid & g, const RealVect & lim){ g.set_trafo_current_limit_side1(lim); },
        [](LSGrid & g, const RealVect & lim){ g.set_trafo_current_limit_side2(lim); });
    k->structure_fun = [](const TrafoInfo & info, const LSGrid & g, int id, std::vector<real_type> & out){
        two_sides_structure(info, out);
        const TrafoContainer & trafos = g.get_trafos();
        // the neutral impedance the taps and the shift apply to, not the one at the taps
        out.push_back(trafos.get_base_r(id));
        out.push_back(trafos.get_base_x(id));
        push(out, trafos.get_base_h1(id));
        push(out, trafos.get_base_h2(id));
        out.push_back(trafos.get_base_ratio(id));
        out.push_back(info.is_tap_side1 ? 1. : 0.);
        out.push_back(trafos.ignore_tap_side_for_shift() ? 1. : 0.);
        // the tap tables
        for(int phase = 0; phase < 2; ++phase){
            const TapChangers & taps = trafos.get_tap_changers(phase == 1);
            if(!taps.has(id)){ out.push_back(0.); continue; }
            out.push_back(1.);
            out.push_back(taps.low_tap(id));
            out.push_back(taps.high_tap(id));
            for(int pos = taps.low_tap(id); pos <= taps.high_tap(id); ++pos){
                out.push_back(taps.rho_at(id, pos));
                out.push_back(taps.alpha_at(id, pos));
                out.push_back(taps.r_factor_at(id, pos));
                out.push_back(taps.x_factor_at(id, pos));
                out.push_back(taps.g_factor_at(id, pos));
                out.push_back(taps.b_factor_at(id, pos));
            }
        }
        // the shift-dependent impedance
        out.push_back(trafos.get_shift_dependent_rx() ? 1. : 0.);
        const auto & alpha = trafos.get_rx_corr_alpha(id);
        const auto & pct = trafos.get_rx_corr_pct(id);
        out.push_back(static_cast<real_type>(alpha.size()));
        out.insert(out.end(), alpha.begin(), alpha.end());
        out.insert(out.end(), pct.begin(), pct.end());
    };
    // the tap positions set the ratio and the shift: before them
    k->add(F_RATIO_TAP, "ratio_tap", VT::INT, PH_TAP, [](const TrafoInfo & i, const LSGrid &, int){ return I(i.ratio_tap_position); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_trafo_ratio_tap(ids[n], (*rows[n])[F_RATIO_TAP].a); });
    k->add(F_PHASE_TAP, "phase_tap", VT::INT, PH_TAP, [](const TrafoInfo & i, const LSGrid &, int){ return I(i.phase_tap_position); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_trafo_phase_tap(ids[n], (*rows[n])[F_PHASE_TAP].a); });
    k->check(F_RATIO_TAP, [](const TrafoInfo & i, const Row & row){
        if(!i.has_ratio_tap_changer) return std::string("it has no ratio tap changer.");
        return in_range(row[F_RATIO_TAP].a, i.ratio_low_tap, i.ratio_high_tap, "the positions of its ratio tap changer go");
    });
    k->check(F_PHASE_TAP, [](const TrafoInfo & i, const Row & row){
        if(!i.has_phase_tap_changer) return std::string("it has no phase tap changer.");
        return in_range(row[F_PHASE_TAP].a, i.phase_low_tap, i.phase_high_tap, "the positions of its phase tap changer go");
    });
    k->add(F_RATIO, "ratio", VT::REAL, PH_SETPOINT, [](const TrafoInfo & i, const LSGrid &, int){ return R(i.ratio); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_ratio_trafo(ids[n], (*rows[n])[F_RATIO].r); });
    k->add(F_SHIFT, "shift", VT::REAL, PH_SETPOINT, [](const TrafoInfo & i, const LSGrid &, int){ return R(i.shift_rad); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.change_shift_trafo(ids[n], (*rows[n])[F_SHIFT].r); });
    k->add(F_RATIO_REGULATING, "ratio_regulating", VT::BOOL, PH_MODE, [](const TrafoInfo & i, const LSGrid &, int){ return B(i.ratio_regulating); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   g.set_trafo_ratio_tap_regulation(ids[n], row[F_RATIO_REGULATING].a != 0, row[F_RATIO_TARGET].r, row[F_RATIO_DEADBAND].r,
                                                    kind_of(row[F_RATIO_REGULATED_ELEMENT]), row[F_RATIO_REGULATED_ELEMENT].b);
               }
           });
    k->follow(F_RATIO_TARGET, "ratio_target", VT::REAL, F_RATIO_REGULATING, [](const TrafoInfo & i, const LSGrid &, int){ return R(i.ratio_target); });
    k->follow(F_RATIO_DEADBAND, "ratio_deadband", VT::REAL, F_RATIO_REGULATING, [](const TrafoInfo & i, const LSGrid &, int){ return R(i.ratio_deadband); });
    k->follow(F_RATIO_REGULATED_ELEMENT, "ratio_regulated_element", VT::ELEMENT, F_RATIO_REGULATING,
              [](const TrafoInfo & i, const LSGrid &, int){ return EL(i.ratio_regulated_type, i.ratio_regulated_id); });
    for(const int field : {F_RATIO_REGULATING, F_RATIO_REGULATED_ELEMENT}){
        k->check(field, [](const TrafoInfo &, const Row & row){ return regulates_nothing(row[F_RATIO_REGULATING], row[F_RATIO_REGULATED_ELEMENT]); });
    }
    k->add(F_PHASE_REGULATION_MODE, "phase_regulation_mode", VT::INT, PH_MODE,
           [](const TrafoInfo & i, const LSGrid &, int){ return I(static_cast<int>(i.phase_regulation_mode)); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const Row & row = *rows[n];
                   g.set_trafo_phase_tap_regulation(ids[n], static_cast<RegulationMode>(row[F_PHASE_REGULATION_MODE].a), row[F_PHASE_REGULATING].a != 0,
                                                    row[F_PHASE_TARGET].r, row[F_PHASE_DEADBAND].r, row[F_PHASE_REGULATED_SIDE].a);
               }
           });
    k->follow(F_PHASE_REGULATING, "phase_regulating", VT::BOOL, F_PHASE_REGULATION_MODE, [](const TrafoInfo & i, const LSGrid &, int){ return B(i.phase_regulating); });
    k->follow(F_PHASE_TARGET, "phase_target", VT::REAL, F_PHASE_REGULATION_MODE, [](const TrafoInfo & i, const LSGrid &, int){ return R(i.phase_target); });
    k->follow(F_PHASE_DEADBAND, "phase_deadband", VT::REAL, F_PHASE_REGULATION_MODE, [](const TrafoInfo & i, const LSGrid &, int){ return R(i.phase_deadband); });
    k->follow(F_PHASE_REGULATED_SIDE, "phase_regulated_side", VT::INT, F_PHASE_REGULATION_MODE, [](const TrafoInfo & i, const LSGrid &, int){ return I(i.phase_regulated); });
    k->check(F_PHASE_REGULATION_MODE, [](const TrafoInfo &, const Row & row){
        const int mode = row[F_PHASE_REGULATION_MODE].a;
        const bool known = mode == static_cast<int>(RegulationMode::FIXED) || mode == static_cast<int>(RegulationMode::ACTIVE_POWER) ||
                           mode == static_cast<int>(RegulationMode::CURRENT_LIMITER);
        return known ? std::string() : std::string("a phase tap changer is FIXED, ACTIVE_POWER or CURRENT_LIMITER.");
    });
    k->check(F_PHASE_REGULATED_SIDE, [](const TrafoInfo &, const Row & row){ return in_range(row[F_PHASE_REGULATED_SIDE].a, 1, 2, "the sides go"); });
    return std::unique_ptr<KindDef>(k.release());
}

std::unique_ptr<KindDef> make_dcline()
{
    auto k = std::unique_ptr<KindT<HvdcLineInfo> >(new KindT<HvdcLineInfo>());
    // no current limits: the two fields after the busbars are not added
    enum {F_CONVERTERS_MODE = BF_LIMIT1, F_P_SETPOINT, F_POWER_FACTOR1, F_POWER_FACTOR2, F_V1, F_V2,
          F_STATION1_P, F_STATION2_P, F_STATION1_Q, F_STATION2_Q, F_STATION1_MIN_Q, F_STATION1_MAX_Q, F_STATION2_MIN_Q, F_STATION2_MAX_Q,
          F_STATION1_CAN_BE_PV, F_STATION2_CAN_BE_PV, F_STATION1_RANGE, F_STATION2_RANGE,
          F_DROOP_P0, F_DROOP_K, F_PMAX_1TO2, F_PMAX_2TO1, F_DROOP_ENABLED, F_STATION1_VREG, F_STATION2_VREG,
          F_STATION1_REGULATED_ELEMENT, F_STATION2_REGULATED_ELEMENT,
          F_STATUS_DROOP, F_AC_EMULATION_FROZEN};
    k->name = "dcline";
    std::function<const HvdcLineContainer &(const LSGrid &)> cont = [](const LSGrid & g) -> const HvdcLineContainer & { return g.get_dclines(); };
    add_branch_fields<HvdcLineInfo, HvdcLineContainer>(*k, TerminalKind::HVDC_SIDE_1, cont,
        [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
            for(std::size_t n = 0; n < ids.size(); ++n){
                const Row & row = *rows[n];
                write_branch_status(ids[n], row[BF_STATUS].a != 0, row[BF_STATUS1].a == ST_ON, row[BF_STATUS2].a == ST_ON,
                    [&g](int i){ g.deactivate_dcline(i); }, [&g](int i){ g.reactivate_dcline(i); },
                    [&g](int i){ g.deactivate_dcline_side1(i); }, [&g](int i){ g.deactivate_dcline_side2(i); },
                    [&g](int i){ g.reactivate_dcline_side1(i); }, [&g](int i){ g.reactivate_dcline_side2(i); });
            }
        },
        [](LSGrid & g, int id, int bus){ g.change_bus1_dcline(id, GridModelBusId(bus)); },
        [](LSGrid & g, int id, int bus){ g.change_bus2_dcline(id, GridModelBusId(bus)); },
        [](LSGrid & g, int id, bool side_1){ GridDeltaAccess::forget_bus_dcline(g, id, side_1); });
    k->structure_fun = [](const HvdcLineInfo & info, const LSGrid &, int, std::vector<real_type> & out){
        two_sides_structure(info, out);
        out.push_back(info.loss_pct);
        out.push_back(info.loss_mw);
        out.push_back(info.r_ohm);
        out.push_back(info.nominal_v_kv);
        out.push_back(info.station_side_1.converter_type);
        out.push_back(info.station_side_1.loss_factor);
        out.push_back(info.station_side_2.converter_type);
        out.push_back(info.station_side_2.loss_factor);
    };
    // the set-point re-derives both stations' targets (an LCC's reactive power with them)
    k->add(F_CONVERTERS_MODE, "converters_mode", VT::INT, PH_SETPOINT, [](const HvdcLineInfo & i, const LSGrid &, int){ return I(i.converters_mode); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n) g.set_hvdc_active_power_setpoint(ids[n], (*rows[n])[F_CONVERTERS_MODE].a, (*rows[n])[F_P_SETPOINT].r);
           });
    k->check(F_CONVERTERS_MODE, [](const HvdcLineInfo &, const Row & row){
        return in_range(row[F_CONVERTERS_MODE].a, 0, 1, "the modes (side 1 rectifier, side 2 rectifier) go");
    });
    k->follow(F_P_SETPOINT, "p_setpoint", VT::REAL, F_CONVERTERS_MODE, [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.p_setpoint_mw); });
    k->add(F_POWER_FACTOR1, "station1_power_factor", VT::REAL, PH_SETPOINT,
           [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.station_side_1.power_factor); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n) g.set_hvdc_power_factors(ids[n], (*rows[n])[F_POWER_FACTOR1].r, (*rows[n])[F_POWER_FACTOR2].r);
           });
    k->follow(F_POWER_FACTOR2, "station2_power_factor", VT::REAL, F_POWER_FACTOR1, [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.station_side_2.power_factor); });
    k->add(F_V1, "v1", VT::REAL, PH_SETPOINT, [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.target_vm_1_pu); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) GridDeltaAccess::change_station_v(g, ids[n], 1, (*rows[n])[F_V1].r); });
    k->add(F_V2, "v2", VT::REAL, PH_SETPOINT, [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.target_vm_2_pu); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) GridDeltaAccess::change_station_v(g, ids[n], 2, (*rows[n])[F_V2].r); });
    // each station's active target: derived from the set-point, written as stored all the
    // same (the derivation was made with the other grid's set-point tolerance)
    for(int side = 1; side <= 2; ++side){
        const int field = side == 1 ? F_STATION1_P : F_STATION2_P;
        k->add(field, side == 1 ? "station1_p" : "station2_p", VT::REAL, PH_SETPOINT,
               [side](const HvdcLineInfo & i, const LSGrid &, int){ return R((side == 1 ? i.station_side_1 : i.station_side_2).target_p_mw); },
               [side, field](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
                   for(std::size_t n = 0; n < ids.size(); ++n) GridDeltaAccess::set_station_p(g, ids[n], side, (*rows[n])[field].r);
               });
    }
    // a VSC station's reactive set-point. An LCC's follows its active power and power factor,
    // written after them; it is written as stored all the same, the derivation having been
    // made with the other grid's set-point tolerance
    for(int side = 1; side <= 2; ++side){
        const int field = side == 1 ? F_STATION1_Q : F_STATION2_Q;
        k->add(field, side == 1 ? "station1_q" : "station2_q", VT::REAL, PH_SETPOINT,
               [side](const HvdcLineInfo & i, const LSGrid &, int){ return R((side == 1 ? i.station_side_1 : i.station_side_2).target_q_mvar); },
               [side, field](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
                   for(std::size_t n = 0; n < ids.size(); ++n) GridDeltaAccess::set_station_q(g, ids[n], side, (*rows[n])[field].r);
               });
    }
    for(int side = 1; side <= 2; ++side){
        const int f_min = side == 1 ? F_STATION1_MIN_Q : F_STATION2_MIN_Q;
        const int f_max = side == 1 ? F_STATION1_MAX_Q : F_STATION2_MAX_Q;
        k->add(f_min, side == 1 ? "station1_min_q" : "station2_min_q", VT::REAL, PH_SETPOINT,
               [side](const HvdcLineInfo & i, const LSGrid &, int){ return R((side == 1 ? i.station_side_1 : i.station_side_2).min_q_mvar); },
               [side, f_min, f_max](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
                   for(std::size_t n = 0; n < ids.size(); ++n) g.set_hvdc_station_q_limits(ids[n], side, (*rows[n])[f_min].r, (*rows[n])[f_max].r);
               });
        k->follow(f_max, side == 1 ? "station1_max_q" : "station2_max_q", VT::REAL, f_min,
                  [side](const HvdcLineInfo & i, const LSGrid &, int){ return R((side == 1 ? i.station_side_1 : i.station_side_2).max_q_mvar); });
    }
    k->add(F_STATION1_CAN_BE_PV, "station1_can_be_pv", VT::BOOL, PH_SETPOINT,
           [](const HvdcLineInfo & i, const LSGrid &, int){ return B(i.station_side_1.can_be_pv); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const auto & dc = g.get_dclines();
               const std::size_t nb = dc.nb();
               std::vector<bool> side1(nb), side2(nb);
               for(std::size_t i = 0; i < nb; ++i){
                   const HvdcLineInfo info = dc[static_cast<int>(i)];
                   side1[i] = info.station_side_1.can_be_pv;
                   side2[i] = info.station_side_2.can_be_pv;
               }
               for(std::size_t n = 0; n < ids.size(); ++n){
                   side1[static_cast<std::size_t>(ids[n])] = (*rows[n])[F_STATION1_CAN_BE_PV].a != 0;
                   side2[static_cast<std::size_t>(ids[n])] = (*rows[n])[F_STATION2_CAN_BE_PV].a != 0;
               }
               g.set_hvdc_can_be_pv(side1, side2);
           });
    k->follow(F_STATION2_CAN_BE_PV, "station2_can_be_pv", VT::BOOL, F_STATION1_CAN_BE_PV,
              [](const HvdcLineInfo & i, const LSGrid &, int){ return B(i.station_side_2.can_be_pv); });
    k->add(F_STATION1_RANGE, "station1_reactive_range_max", VT::REAL, PH_SETPOINT,
           [](const HvdcLineInfo &, const LSGrid & g, int id){ return R(grid_vector_at(g.get_station_reactive_range_max(1), id)); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const int nb = static_cast<int>(g.get_dclines().nb());
               RealVect r1 = grid_vector_with(g.get_station_reactive_range_max(1), nb, ids, rows, F_STATION1_RANGE);
               RealVect r2 = grid_vector_with(g.get_station_reactive_range_max(2), nb, ids, rows, F_STATION2_RANGE);
               // one side all NaN, the other not: both full, as the setter wants them
               if(r1.size() != r2.size()){
                   if(r1.size() == 0) r1 = RealVect::Constant(nb, NaN);
                   if(r2.size() == 0) r2 = RealVect::Constant(nb, NaN);
               }
               g.set_station_reactive_range_max(r1, r2);
           });
    k->follow(F_STATION2_RANGE, "station2_reactive_range_max", VT::REAL, F_STATION1_RANGE,
              [](const HvdcLineInfo &, const LSGrid & g, int id){ return R(grid_vector_at(g.get_station_reactive_range_max(2), id)); });
    k->add(F_DROOP_P0, "droop_p0", VT::REAL, PH_SETPOINT, [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.droop_p0_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n) GridDeltaAccess::set_droop_parameters_rad(g, ids[n], (*rows[n])[F_DROOP_P0].r, (*rows[n])[F_DROOP_K].r);
           });
    k->follow(F_DROOP_K, "droop_k", VT::REAL, F_DROOP_P0, [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.droop_k_mw_per_rad); });
    k->add(F_PMAX_1TO2, "pmax_1to2", VT::REAL, PH_SETPOINT, [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.pmax_1to2_mw); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n) g.set_hvdc_droop_pmax(ids[n], (*rows[n])[F_PMAX_1TO2].r, (*rows[n])[F_PMAX_2TO1].r);
           });
    k->follow(F_PMAX_2TO1, "pmax_2to1", VT::REAL, F_PMAX_1TO2, [](const HvdcLineInfo & i, const LSGrid &, int){ return R(i.pmax_2to1_mw); });
    // ST_OFF_FOR_NOW: a projection switched it off with a station, and switches it on again with it
    k->add(F_DROOP_ENABLED, "droop_enabled", VT::INT, PH_MODE,
           [](const HvdcLineInfo & i, const LSGrid & g, int id){ return I(i.droop_enabled ? ST_ON : (GridDeltaAccess::droop_suspended(g, id) ? ST_OFF_FOR_NOW : ST_OFF)); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               for(std::size_t n = 0; n < ids.size(); ++n){
                   const int value = (*rows[n])[F_DROOP_ENABLED].a;
                   g.set_hvdc_droop_enabled(ids[n], value == ST_ON);
                   if(value == ST_OFF_FOR_NOW) GridDeltaAccess::suspend_droop(g, ids[n]);
               }
           });
    k->check(F_DROOP_ENABLED, end_status_check<HvdcLineInfo>(F_DROOP_ENABLED));
    for(int side = 1; side <= 2; ++side){
        const int field = side == 1 ? F_STATION1_VREG : F_STATION2_VREG;
        k->add(field, side == 1 ? "station1_voltage_regulator_on" : "station2_voltage_regulator_on", VT::BOOL, PH_MODE,
               [side](const HvdcLineInfo & i, const LSGrid &, int){ return B((side == 1 ? i.station_side_1 : i.station_side_2).voltage_regulator_on); },
               [side, field](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
                   for(std::size_t n = 0; n < ids.size(); ++n) g.set_hvdc_station_voltage_regulator_on(ids[n], side, (*rows[n])[field].a != 0);
               });
    }
    for(int side = 1; side <= 2; ++side){
        const int field = side == 1 ? F_STATION1_REGULATED_ELEMENT : F_STATION2_REGULATED_ELEMENT;
        const int field_v = side == 1 ? F_V1 : F_V2;
        k->add(field, side == 1 ? "station1_regulated_element" : "station2_regulated_element", VT::ELEMENT, PH_MODE,
               [side](const HvdcLineInfo & i, const LSGrid &, int){
                   const ConverterStationInfo & station = side == 1 ? i.station_side_1 : i.station_side_2;
                   return EL(station.regulated_type, station.regulated_id);
               },
               [side, field, field_v](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
                   for(std::size_t n = 0; n < ids.size(); ++n){
                       const Row & row = *rows[n];
                       g.set_hvdc_station_regulated_element(ids[n], side, kind_of(row[field]), row[field].b, row[field_v].r);
                   }
               });
        k->check(field, [side, field](const HvdcLineInfo & i, const Row & row){
            const int type = (side == 1 ? i.station_side_1 : i.station_side_2).converter_type;
            if(type != ConverterStationContainer::LCC || kind_of(row[field]) == TerminalKind::ITSELF) return std::string();
            return std::string("an LCC converter station regulates nothing.");
        });
    }
    // enabling the droop resets its regime, a moved set-point clears the frozen flag: after them
    k->add(F_STATUS_DROOP, "status_droop", VT::INT, PH_AFTER, [](const HvdcLineInfo & i, const LSGrid &, int){ return I(i.status_droop); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){ for(std::size_t n = 0; n < ids.size(); ++n) g.set_status_droop_hvdc(ids[n], (*rows[n])[F_STATUS_DROOP].a); });
    k->check(F_STATUS_DROOP, [](const HvdcLineInfo &, const Row & row){
        return in_range(row[F_STATUS_DROOP].a, -1, 1, "the regimes of the droop (saturated 2->1, linear, saturated 1->2) go");
    });
    k->add(F_AC_EMULATION_FROZEN, "ac_emulation_frozen", VT::BOOL, PH_AFTER, [](const HvdcLineInfo & i, const LSGrid &, int){ return B(i.ac_emulation_frozen); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const auto & dc = g.get_dclines();
               std::vector<bool> frozen(dc.nb());
               for(std::size_t i = 0; i < frozen.size(); ++i) frozen[i] = dc[static_cast<int>(i)].ac_emulation_frozen;
               for(std::size_t n = 0; n < ids.size(); ++n) frozen[static_cast<std::size_t>(ids[n])] = (*rows[n])[F_AC_EMULATION_FROZEN].a != 0;
               g.set_hvdc_ac_emulation_frozen(frozen);
           });
    return std::unique_ptr<KindDef>(k.release());
}

// the bus voltage limits: one element per grid bus
struct BusInfo { int id; };

std::unique_ptr<KindDef> make_bus()
{
    auto k = std::unique_ptr<KindT<BusInfo> >(new KindT<BusInfo>());
    enum {F_VMIN, F_VMAX};
    k->name = "bus";
    k->nb_fun = [](const LSGrid & g){ return static_cast<int>(g.total_bus()); };
    k->info_fun = [](const LSGrid &, int id){ return BusInfo{id}; };
    k->structure_fun = [](const BusInfo &, const LSGrid & g, int id, std::vector<real_type> & out){ out.push_back(g.get_bus_vn_kv()(id)); };
    k->add(F_VMIN, "vmin", VT::REAL, PH_SETPOINT, [](const BusInfo &, const LSGrid & g, int id){ return R(grid_vector_at(g.get_bus_vmin_kv(), id)); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               const int nb = static_cast<int>(g.total_bus());
               RealVect vmin = g.get_bus_vmin_kv().size() ? RealVect(g.get_bus_vmin_kv()) : RealVect::Constant(nb, NaN);
               RealVect vmax = g.get_bus_vmax_kv().size() ? RealVect(g.get_bus_vmax_kv()) : RealVect::Constant(nb, NaN);
               for(std::size_t n = 0; n < ids.size(); ++n){ vmin(ids[n]) = (*rows[n])[F_VMIN].r; vmax(ids[n]) = (*rows[n])[F_VMAX].r; }
               g.set_bus_voltage_limits(vmin, vmax);
           });
    k->follow(F_VMAX, "vmax", VT::REAL, F_VMIN, [](const BusInfo &, const LSGrid & g, int id){ return R(grid_vector_at(g.get_bus_vmax_kv(), id)); });
    return std::unique_ptr<KindDef>(k.release());
}

// the grid-level fields: one element
std::unique_ptr<KindDef> make_grid()
{
    auto k = std::unique_ptr<KindT<BusInfo> >(new KindT<BusInfo>());
    enum {F_ANGLE_REF_BUS, F_ANGLE_REF_BY_USER, F_ANGLE_REF_ELEMENT, F_DISPLACED_BUS, F_DISPLACED_BY_USER};
    k->name = "grid";
    k->nb_fun = [](const LSGrid &){ return 1; };
    k->info_fun = [](const LSGrid &, int id){ return BusInfo{id}; };
    k->structure_fun = [](const BusInfo &, const LSGrid & g, int, std::vector<real_type> & out){ out.push_back(g.get_sn_mva()); };
    // the angle reference, whether the user chose it and the element it follows (see
    // LSGrid::set_angle_ref_bus, LSGrid::adopt_angle_ref_bus and LSGrid::set_angle_ref_element)
    k->add(F_ANGLE_REF_BUS, "angle_ref_bus", VT::BUS, PH_GRID,
           [](const BusInfo &, const LSGrid & g, int){ return bus_cell(g.get_angle_ref_bus(), g.get_n_sub()); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               if(ids.empty()) return;
               const Row & row = *rows[0];
               const int bus = bus_of(row[F_ANGLE_REF_BUS], g.get_n_sub());
               if(kind_of(row[F_ANGLE_REF_ELEMENT]) != TerminalKind::NONE){
                   g.set_angle_ref_element(kind_of(row[F_ANGLE_REF_ELEMENT]), row[F_ANGLE_REF_ELEMENT].b);
                   if(!g.get_angle_ref_bus_by_user() && bus >= 0) GridDeltaAccess::stand_in_angle_ref_bus(g, bus);
                   return;
               }
               if(bus < 0){
                   GridDeltaAccess::forget_angle_ref_bus(g);
                   return;
               }
               if(row[F_ANGLE_REF_BY_USER].a != 0) g.set_angle_ref_bus(bus);  // the user's choice...
               else g.adopt_angle_ref_bus(bus);                              // ...or the rule's
           });
    k->follow(F_ANGLE_REF_BY_USER, "angle_ref_bus_by_user", VT::BOOL, F_ANGLE_REF_BUS,
              [](const BusInfo &, const LSGrid & g, int){ return B(g.get_angle_ref_bus_by_user()); });
    k->follow(F_ANGLE_REF_ELEMENT, "angle_ref_element", VT::ELEMENT, F_ANGLE_REF_BUS,
              [](const BusInfo &, const LSGrid & g, int){
                  const auto el = g.get_angle_ref_element();
                  return EL(el.first, el.second); });
    k->check(F_ANGLE_REF_BY_USER, [](const BusInfo &, const Row & row){
        return (row[F_ANGLE_REF_BY_USER].a != 0 && row[F_ANGLE_REF_BUS].a < 0)
            ? std::string("an angle reference chosen by the user on no bus.") : std::string();
    });
    // the reference a projection goes back to (see LSGrid::get_angle_ref_bus_displaced): after the
    // reference, whose setters forget it
    k->add(F_DISPLACED_BUS, "angle_ref_bus_displaced", VT::BUS, PH_GRID,
           [](const BusInfo &, const LSGrid & g, int){ return bus_cell(g.get_angle_ref_bus_displaced().first, g.get_n_sub()); },
           [](LSGrid & g, const std::vector<int> & ids, const Rows & rows){
               if(ids.empty()) return;
               GridDeltaAccess::set_displaced_angle_ref(g, bus_of((*rows[0])[F_DISPLACED_BUS], g.get_n_sub()), (*rows[0])[F_DISPLACED_BY_USER].a != 0);
           });
    k->follow(F_DISPLACED_BY_USER, "angle_ref_bus_displaced_by_user", VT::BOOL, F_DISPLACED_BUS,
              [](const BusInfo &, const LSGrid & g, int){ return B(g.get_angle_ref_bus_displaced().second); });
    return std::unique_ptr<KindDef>(k.release());
}

// The detailed topology. These kinds have no writer: apply gives the substations of the delta to
// the grid at once, before anything else is written.

// the topology of one substation: whether its switches say on which bus its elements are
std::unique_ptr<KindDef> make_substation()
{
    auto k = std::unique_ptr<KindT<BusInfo> >(new KindT<BusInfo>());
    enum {F_TOPOLOGY_KIND, F_CUT_OFF};
    k->name = "substation";
    k->nb_fun = [](const LSGrid & g){ return static_cast<int>(g.get_n_sub()); };
    k->info_fun = [](const LSGrid &, int id){ return BusInfo{id}; };
    k->subid_fun = [](const LSGrid &, int id, int){ return id; };
    k->structure_fun = [](const BusInfo &, const LSGrid & g, int id, std::vector<real_type> & out){
        if(!g.has_detailed_topology()) return;
        const SubstationTopology & topo = g.get_substations().topology(id);
        out.push_back(topo.nb_nodes());
        out.push_back(topo.nb_switches());
        out.push_back(topo.nb_busbar_sections());
    };
    k->add(F_TOPOLOGY_KIND, "topology_kind", VT::INT, PH_BUS,
           [](const BusInfo &, const LSGrid & g, int id){
               return I(static_cast<int>(g.has_detailed_topology() ? g.get_substations().topology(id).kind() : TopologyKind::BUS_BREAKER)); },
           Writer());
    k->check(F_TOPOLOGY_KIND, [](const BusInfo &, const Row & row){
        const int kind = row[F_TOPOLOGY_KIND].a;
        const bool known = kind == static_cast<int>(TopologyKind::NODE_BREAKER) || kind == static_cast<int>(TopologyKind::BUS_BREAKER);
        return known ? std::string() : std::string("a substation is NODE_BREAKER or BUS_BREAKER.");
    });
    // see LSGrid::get_substations_cut_off
    k->add(F_CUT_OFF, "cut_off", VT::BOOL, PH_BUS,
           [](const BusInfo &, const LSGrid & g, int id){
               const std::vector<int> & subs = g.get_substations_cut_off();
               return B(std::binary_search(subs.begin(), subs.end(), id)); },
           Writer());
    return std::unique_ptr<KindDef>(k.release());
}

std::unique_ptr<KindDef> make_switch()
{
    auto k = std::unique_ptr<KindT<BusInfo> >(new KindT<BusInfo>());
    enum {F_OPEN};
    k->name = "switch";
    k->nb_fun = [](const LSGrid & g){ return g.get_substations().nb_switches(); };
    k->info_fun = [](const LSGrid &, int id){ return BusInfo{id}; };
    k->subid_fun = [](const LSGrid & g, int id, int){ return g.get_substations().switch_sub(id); };
    k->structure_fun = [](const BusInfo &, const LSGrid & g, int id, std::vector<real_type> & out){
        const SubstationContainer & subs = g.get_substations();
        const SubstationTopology & topo = subs.topology(subs.switch_sub(id));
        const int local_id = subs.switch_local(id);
        out.push_back(subs.switch_sub(id));
        out.push_back(topo.sw_node1(local_id));
        out.push_back(topo.sw_node2(local_id));
        out.push_back(static_cast<int>(topo.sw_kind(local_id)));
        out.push_back(topo.is_retained(local_id) ? 1. : 0.);
        out.push_back(topo.is_fictitious(local_id) ? 1. : 0.);
    };
    k->add(F_OPEN, "open", VT::BOOL, PH_BUS,
           [](const BusInfo &, const LSGrid & g, int id){
               const SubstationContainer & subs = g.get_substations();
               return B(subs.topology(subs.switch_sub(id)).is_open(subs.switch_local(id))); },
           Writer());
    return std::unique_ptr<KindDef>(k.release());
}

std::unique_ptr<KindDef> make_busbar_section()
{
    auto k = std::unique_ptr<KindT<BusInfo> >(new KindT<BusInfo>());
    enum {F_KEPT_BUS};
    k->name = "busbar_section";
    k->nb_fun = [](const LSGrid & g){ return g.get_substations().nb_busbar_sections(); };
    k->info_fun = [](const LSGrid &, int id){ return BusInfo{id}; };
    k->subid_fun = [](const LSGrid & g, int id, int){ return g.get_substations().bbs_sub(id); };
    k->structure_fun = [](const BusInfo &, const LSGrid & g, int id, std::vector<real_type> & out){
        const SubstationContainer & subs = g.get_substations();
        out.push_back(subs.bbs_sub(id));
        // without a detailed topology, its bus is for good
        out.push_back(g.has_detailed_topology() ? subs.topology(subs.bbs_sub(id)).bbs_node(subs.bbs_local(id)) : subs.bbs_bus(id));
    };
    // the bus a section keeps where its switches do not say it (see SubstationTopology::bbs_bus)
    k->add(F_KEPT_BUS, "kept_bus", VT::BUSBAR, PH_BUS,
           [](const BusInfo &, const LSGrid & g, int id){ return I(busbar_of(g.get_substations().bbs_bus(id), g.get_n_sub())); },
           Writer());
    return std::unique_ptr<KindDef>(k.release());
}

const std::vector<std::unique_ptr<KindDef> > & kinds()
{
    static const std::vector<std::unique_ptr<KindDef> > res = [](){
        std::vector<std::unique_ptr<KindDef> > tmp;
        tmp.push_back(make_load());     // LOAD
        tmp.push_back(make_gen());      // GEN
        tmp.push_back(make_sgen());     // SGEN
        tmp.push_back(make_storage());  // STORAGE
        tmp.push_back(make_shunt());    // SHUNT
        tmp.push_back(make_svc());      // SVC
        tmp.push_back(make_line());     // LINE
        tmp.push_back(make_trafo());    // TRAFO
        tmp.push_back(make_dcline());   // DCLINE
        tmp.push_back(make_bus());      // BUS
        tmp.push_back(make_grid());     // GRID
        tmp.push_back(make_substation());      // SUBSTATION
        tmp.push_back(make_switch());          // SWITCH
        tmp.push_back(make_busbar_section());  // BUSBAR_SECTION
        return tmp;
    }();
    return res;
}

std::size_t value_size(VT vtype)
{
    switch(vtype){
        case VT::REAL: return sizeof(double);
        case VT::BUS:
        case VT::ELEMENT: return 2 * sizeof(std::int32_t);
        default: return sizeof(std::int32_t);
    }
}

Cell cell_of(const GridDelta::Section & s, std::size_t entry)
{
    switch(s.vtype){
        case VT::REAL: return R(s.reals[entry]);
        case VT::BUS:
        case VT::ELEMENT: return BS(s.ints[2 * entry], s.ints[2 * entry + 1]);
        default: return I(s.ints[entry]);
    }
}

void push_cell(GridDelta::Section & s, const Cell & c)
{
    switch(s.vtype){
        case VT::REAL: s.reals.push_back(c.r); break;
        case VT::BUS:
        case VT::ELEMENT: s.ints.push_back(c.a); s.ints.push_back(c.b); break;
        default: s.ints.push_back(c.a); break;
    }
}

int element_of(const GridDelta::Section & s, std::size_t entry)
{
    return s.dense ? static_cast<int>(entry) : s.ids[entry];
}

bool is_status(const FieldMeta & field)
{
    return field.name == "status" || field.name == "status1" || field.name == "status2";
}

// the groups of switches, and the fields ("<kind>_<field>") each covers
const std::vector<std::pair<std::string, std::vector<std::string> > > & switch_groups()
{
    static const std::vector<std::pair<std::string, std::vector<std::string> > > res = [](){
        std::vector<std::string> topology, status;
        for(const auto & kind : kinds()){
            for(const auto & field : kind->fields){
                const bool of_switches = kind->name == "substation" || kind->name == "switch" || kind->name == "busbar_section";
                if(field.vtype == VT::BUSBAR || of_switches) topology.push_back(kind->name + "_" + field.name);
                if(is_status(field)) status.push_back(kind->name + "_" + field.name);
            }
        }
        const std::vector<std::string> injections = {
            "load_p", "load_q", "sgen_p", "sgen_q", "gen_p", "gen_q", "gen_v", "storage_p", "storage_q", "storage_v",
            "shunt_p", "shunt_q", "shunt_section_count", "svc_v", "svc_q", "dcline_converters_mode", "dcline_p_setpoint",
            "dcline_v1", "dcline_v2", "dcline_station1_p", "dcline_station2_p", "dcline_station1_q", "dcline_station2_q"};
        const std::vector<std::string> slack = {
            "gen_can_join_slack", "gen_slack_weight", "gen_slack_status",
            "storage_can_join_slack", "storage_slack_weight", "storage_slack_status",
            "load_can_join_slack", "load_slack_weight", "load_slack_status",
            "sgen_can_join_slack", "sgen_slack_weight", "sgen_slack_status", "grid_angle_ref_bus",
            "grid_angle_ref_bus_by_user", "grid_angle_ref_element", "grid_angle_ref_bus_displaced", "grid_angle_ref_bus_displaced_by_user"};
        const std::vector<std::string> limits = {
            "gen_min_q", "gen_max_q", "gen_min_p", "gen_max_p", "gen_reactive_range_max", "sgen_min_p", "sgen_max_p",
            "sgen_min_q", "sgen_max_q", "storage_min_q", "storage_max_q", "storage_min_p", "storage_max_p",
            "shunt_min_section_count", "svc_b_min", "svc_b_max", "line_limit1", "line_limit2", "trafo_limit1", "trafo_limit2",
            "dcline_pmax_1to2", "dcline_pmax_2to1", "dcline_station1_min_q", "dcline_station1_max_q", "dcline_station2_min_q",
            "dcline_station2_max_q", "dcline_station1_reactive_range_max", "dcline_station2_reactive_range_max",
            "bus_vmin", "bus_vmax"};
        std::vector<std::pair<std::string, std::vector<std::string> > > tmp = {
            {"topology", topology}, {"status", status}, {"injections", injections}, {"slack", slack}, {"limits", limits}};
        // a group names fields that exist
        const std::vector<std::string> fields = GridDelta::all_fields();
        for(const auto & group : tmp){
            for(const auto & name : group.second){
                if(std::find(fields.begin(), fields.end(), name) == fields.end()){
                    throw std::logic_error("GridDelta: the group '" + group.first + "' names an unknown field '" + name + "'");
                }
            }
        }
        return tmp;
    }();
    return res;
}

[[noreturn]] void throw_delta(const std::string & what)
{
    throw std::runtime_error("GridDelta: " + what);
}

std::string where(int kind, int id)
{
    return kinds()[static_cast<std::size_t>(kind)]->name + " " + std::to_string(id);
}

bool same_structure(const std::vector<real_type> & s1, const std::vector<real_type> & s2, real_type tol)
{
    if(s1.size() != s2.size()) return false;
    for(std::size_t i = 0; i < s1.size(); ++i){
        const bool nan1 = std::isnan(s1[i]), nan2 = std::isnan(s2[i]);
        if(nan1 || nan2){ if(nan1 != nan2) return false; continue; }
        if(std::isinf(s1[i]) || std::isinf(s2[i])){ if(s1[i] != s2[i]) return false; continue; }
        if(std::abs(s1[i] - s2[i]) > tol) return false;
    }
    return true;
}

// sets the grid's set-point tolerance for its lifetime, then puts it back, also on an exception
class SetpointTolGuard
{
    public:
        SetpointTolGuard(LSGrid & grid, real_type tol): grid_(grid), saved_(grid.get_setpoint_change_tol()) {
            grid_.set_setpoint_change_tol(tol);
        }
        ~SetpointTolGuard() { grid_.set_setpoint_change_tol(saved_); }
        SetpointTolGuard(const SetpointTolGuard &) = delete;
        SetpointTolGuard & operator=(const SetpointTolGuard &) = delete;
    private:
        LSGrid & grid_;
        real_type saved_;
};

}  // namespace

// ---------------------------------------------------------------------------------------

std::size_t GridDelta::Section::nb_entries() const
{
    return vtype == ValueType::REAL ? reals.size() : (is_pair(vtype) ? ints.size() / 2 : ints.size());
}

bool GridDelta::Section::operator==(const Section & other) const
{
    if(kind != other.kind || field != other.field || vtype != other.vtype || dense != other.dense ||
       ids != other.ids || ints != other.ints || reals.size() != other.reals.size()) return false;
    for(std::size_t i = 0; i < reals.size(); ++i) if(!same_real(reals[i], other.reals[i])) return false;
    return true;
}

bool GridDelta::Header::operator==(const Header & other) const
{
    return counts == other.counts && n_sub == other.n_sub && n_busbar_per_sub == other.n_busbar_per_sub &&
           ignore_status_global_1 == other.ignore_status_global_1 && synch_status_both_side_1 == other.synch_status_both_side_1 &&
           ignore_status_global_2 == other.ignore_status_global_2 && synch_status_both_side_2 == other.synch_status_both_side_2 &&
           has_detailed_topology == other.has_detailed_topology &&
           discards_same_bus_branches == other.discards_same_bus_branches && keeps_main_component == other.keeps_main_component;
}

bool GridDelta::operator==(const GridDelta & other) const
{
    return header_ == other.header_ && sections_ == other.sections_ && has_names_ == other.has_names_ &&
           name_ids_ == other.name_ids_ && names_ == other.names_;
}

const std::vector<std::string> & GridDelta::kind_names()
{
    static const std::vector<std::string> res = [](){
        std::vector<std::string> tmp;
        for(const auto & kind : kinds()) tmp.push_back(kind->name);
        return tmp;
    }();
    return res;
}

std::vector<std::string> GridDelta::kind_fields(const std::string & kind_name)
{
    for(const auto & kind : kinds()){
        if(kind->name != kind_name) continue;
        std::vector<std::string> res;
        for(const auto & field : kind->fields) res.push_back(field.name);
        return res;
    }
    throw std::invalid_argument("GridDelta: unknown element kind '" + kind_name + "'.");
}

std::vector<std::string> GridDelta::all_fields()
{
    std::vector<std::string> res;
    for(const auto & kind : kinds()){
        for(const auto & field : kind->fields) res.push_back(kind->name + "_" + field.name);
    }
    return res;
}

std::vector<std::string> GridDelta::fields() const
{
    std::vector<std::string> res;
    for(const Section & s : sections_){
        const KindDef & kind = *kinds()[static_cast<std::size_t>(s.kind)];
        res.push_back(kind.name + "_" + kind.fields[static_cast<std::size_t>(s.field)].name);
    }
    return res;
}

std::size_t GridDelta::nb_entries() const
{
    std::size_t res = 0;
    for(const Section & s : sections_) res += s.nb_entries();
    return res;
}

// ---- state ---------------------------------------------------------------------------------

GridDelta::StateRes GridDelta::get_state() const
{
    std::vector<int> header(header_.counts.begin(), header_.counts.end());
    header.push_back(header_.n_sub);
    header.push_back(header_.n_busbar_per_sub);
    header.push_back(header_.ignore_status_global_1 ? 1 : 0);
    header.push_back(header_.synch_status_both_side_1 ? 1 : 0);
    header.push_back(header_.ignore_status_global_2 ? 1 : 0);
    header.push_back(header_.synch_status_both_side_2 ? 1 : 0);
    header.push_back(has_names_ ? 1 : 0);
    header.push_back(header_.has_detailed_topology ? 1 : 0);
    header.push_back(header_.discards_same_bus_branches ? 1 : 0);
    header.push_back(header_.keeps_main_component ? 1 : 0);
    std::vector<std::uint8_t> vtypes, encodings;
    std::vector<int> meta;
    std::vector<std::vector<int> > ids, ints;
    std::vector<std::vector<real_type> > reals;
    for(const Section & s : sections_){
        vtypes.push_back(static_cast<std::uint8_t>(s.vtype));
        encodings.push_back(static_cast<std::uint8_t>(RealEncoding::F64));
        meta.push_back(s.kind);
        meta.push_back(s.field);
        meta.push_back(s.dense ? 1 : 0);
        ids.push_back(s.ids);
        ints.push_back(s.ints);
        reals.push_back(s.reals);
    }
    std::vector<std::vector<int> > name_ids(name_ids_.begin(), name_ids_.end());
    std::vector<std::vector<std::string> > names(names_.begin(), names_.end());
    return StateRes(1, header, vtypes, encodings, meta, ids, ints, reals, name_ids, names);
}

void GridDelta::set_state(StateRes & state)
{
    auto bad = [](const std::string & what){ throw_delta("set_state: " + what); };
    if(std::get<0>(state) != 1) bad("unknown layout " + std::to_string(std::get<0>(state)) + ".");
    const std::vector<int> & h = std::get<1>(state);
    if(h.size() != static_cast<std::size_t>(NB_KINDS + 10)) bad("the header has the wrong size.");
    Header header;
    for(int kind = 0; kind < NB_KINDS; ++kind){
        if(h[static_cast<std::size_t>(kind)] < 0) bad("a negative element count.");
        header.counts[static_cast<std::size_t>(kind)] = h[static_cast<std::size_t>(kind)];
    }
    header.n_sub = h[NB_KINDS];
    header.n_busbar_per_sub = h[NB_KINDS + 1];
    if(header.n_sub < 0 || header.n_busbar_per_sub < 0 || header.counts[GRID] != 1 || header.counts[SUBSTATION] != header.n_sub ||
       static_cast<long long>(header.counts[BUS]) != static_cast<long long>(header.n_sub) * header.n_busbar_per_sub){
        bad("the substations, the buses and the grid count are inconsistent.");
    }
    header.ignore_status_global_1 = h[NB_KINDS + 2] != 0;
    header.synch_status_both_side_1 = h[NB_KINDS + 3] != 0;
    header.ignore_status_global_2 = h[NB_KINDS + 4] != 0;
    header.synch_status_both_side_2 = h[NB_KINDS + 5] != 0;
    const bool has_names = h[NB_KINDS + 6] != 0;
    header.has_detailed_topology = h[NB_KINDS + 7] != 0;
    header.discards_same_bus_branches = h[NB_KINDS + 8] != 0;
    header.keeps_main_component = h[NB_KINDS + 9] != 0;

    const auto & vtypes = std::get<2>(state);
    const auto & encodings = std::get<3>(state);
    const auto & meta = std::get<4>(state);
    const auto & ids = std::get<5>(state);
    const auto & ints = std::get<6>(state);
    const auto & reals = std::get<7>(state);
    const std::size_t nb_sections = vtypes.size();
    if(encodings.size() != nb_sections || meta.size() != 3 * nb_sections || ids.size() != nb_sections ||
       ints.size() != nb_sections || reals.size() != nb_sections){
        bad("the sections are inconsistent.");
    }
    std::vector<Section> sections(nb_sections);
    for(std::size_t i = 0; i < nb_sections; ++i){
        Section & s = sections[i];
        s.kind = meta[3 * i];
        s.field = meta[3 * i + 1];
        s.dense = meta[3 * i + 2] != 0;
        if(s.kind < 0 || s.kind >= NB_KINDS) bad("a section of an unknown kind.");
        const KindDef & def = *kinds()[static_cast<std::size_t>(s.kind)];
        if(s.field < 0 || s.field >= static_cast<int>(def.fields.size())) bad("a section of an unknown field.");
        const FieldMeta & field = def.fields[static_cast<std::size_t>(s.field)];
        if(vtypes[i] != static_cast<std::uint8_t>(field.vtype)) bad("the value type of " + def.name + "_" + field.name + " is wrong.");
        if(encodings[i] != static_cast<std::uint8_t>(RealEncoding::F64)) bad("an unknown encoding (only f64 is supported).");
        s.vtype = field.vtype;
        s.ids = ids[i];
        s.ints = ints[i];
        s.reals = reals[i];
        const std::size_t per_entry = is_pair(s.vtype) ? 2 : 1;
        const std::size_t n = s.vtype == VT::REAL ? s.reals.size() : s.ints.size() / per_entry;
        if(s.vtype == VT::REAL ? !s.ints.empty() : (!s.reals.empty() || s.ints.size() % per_entry != 0)){
            bad("the values of " + def.name + "_" + field.name + " do not match its value type.");
        }
        const int nb = header.counts[static_cast<std::size_t>(s.kind)];
        if(s.dense){
            if(!s.ids.empty() || n != static_cast<std::size_t>(nb)) bad("a dense section of the wrong size.");
        }else{
            if(n != s.ids.size() || n == 0) bad("a sparse section of the wrong size.");
            for(std::size_t e = 0; e < n; ++e){
                if(s.ids[e] < 0 || s.ids[e] >= nb || (e > 0 && s.ids[e] <= s.ids[e - 1])) bad("a sparse section with invalid ids.");
            }
        }
    }
    const auto & name_ids = std::get<8>(state);
    const auto & names = std::get<9>(state);
    if(name_ids.size() != static_cast<std::size_t>(NB_KINDS) || names.size() != static_cast<std::size_t>(NB_KINDS)) bad("the names are inconsistent.");
    std::array<std::vector<int>, NB_KINDS> res_name_ids;
    std::array<std::vector<std::string>, NB_KINDS> res_names;
    for(std::size_t kind = 0; kind < static_cast<std::size_t>(NB_KINDS); ++kind){
        if(name_ids[kind].size() != names[kind].size()) bad("the names are inconsistent.");
        for(int id : name_ids[kind]) if(id < 0 || id >= header.counts[kind]) bad("a name of an element that does not exist.");
        if(!has_names && !name_ids[kind].empty()) bad("names in a delta without names.");
        res_name_ids[kind] = name_ids[kind];
        res_names[kind] = names[kind];
    }
    header_ = header;
    sections_ = std::move(sections);
    has_names_ = has_names;
    name_ids_ = res_name_ids;
    names_ = res_names;
}

void GridDelta::save_binary(const std::string & path, bool atomic) const
{
    save_binary_generic(*this, path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR, atomic);
}

GridDelta GridDelta::load_binary(const std::string & path)
{
    return load_binary_generic<GridDelta>(path, VERSION_MAJOR, VERSION_MEDIUM, VERSION_MINOR);
}

// ---- switches ------------------------------------------------------------------------------

std::vector<std::string> GridDelta::switch_names()
{
    std::vector<std::string> res = all_fields();
    for(const auto & kind : kinds()) res.push_back(kind->name);
    for(const auto & group : switch_groups()) res.push_back(group.first);
    return res;
}

std::vector<std::string> GridDelta::switch_fields(const std::string & switch_name)
{
    for(const auto & kind : kinds()){
        if(kind->name == switch_name){
            std::vector<std::string> res;
            for(const auto & field : kind->fields) res.push_back(kind->name + "_" + field.name);
            return res;
        }
        for(const auto & field : kind->fields){
            if(kind->name + "_" + field.name == switch_name) return {switch_name};
        }
    }
    for(const auto & group : switch_groups()){
        if(group.first == switch_name) return group.second;
    }
    throw std::invalid_argument("GridDelta: unknown switch '" + switch_name + "' (see GridDelta.switch_names()).");
}

GridDelta GridDelta::filtered(const std::map<std::string, bool> & switches) const
{
    const std::vector<std::string> fields = all_fields();
    // the field index of the first field of each kind, in all_fields()
    std::array<int, NB_KINDS> offset{};
    {
        int count = 0;
        for(std::size_t kind = 0; kind < kinds().size(); ++kind){
            offset[kind] = count;
            count += static_cast<int>(kinds()[kind]->fields.size());
        }
    }
    // each field's state, and how specific the switch that set it was (0: none, on)
    std::vector<bool> on(fields.size(), true);
    std::vector<int> level(fields.size(), 0);
    for(const auto & sw : switches){
        int sw_level = 1;  // a group
        if(std::find(fields.begin(), fields.end(), sw.first) != fields.end()) sw_level = 3;
        else if(std::find(kind_names().begin(), kind_names().end(), sw.first) != kind_names().end()) sw_level = 2;
        for(const auto & name : switch_fields(sw.first)){
            const std::size_t f = static_cast<std::size_t>(std::find(fields.begin(), fields.end(), name) - fields.begin());
            if(sw_level > level[f]){ level[f] = sw_level; on[f] = sw.second; }
            else if(sw_level == level[f]) on[f] = on[f] && sw.second;
        }
    }
    // the topology of a substation goes whole, as the switches do
    const std::size_t f_open = static_cast<std::size_t>(offset[SWITCH]);
    for(std::size_t f = static_cast<std::size_t>(offset[SUBSTATION]); f < fields.size(); ++f){
        if(level[f] >= 2 && on[f] != on[f_open]){
            throw_delta("filtered: '" + fields[f] + "' and '" + fields[f_open] + "' are switched differently, and the topology "
                        "of a substation is taken or left as a whole: use 'topology' or 'switch'.");
        }
        on[f] = on[f_open];
    }
    auto is_on = [&](const Section & s){ return on[static_cast<std::size_t>(offset[static_cast<std::size_t>(s.kind)] + s.field)]; };

    // the elements whose status changes and is kept, per kind. Through element_of(), here and
    // below: from_grids stores a status and a busbar sparse, a delta read from a state may
    // hold them dense, with no ids and an entry per element
    auto elements_of = [](const Section & s, std::set<int> & into){
        for(std::size_t e = 0; e < s.nb_entries(); ++e) into.insert(element_of(s, e));
    };
    std::array<std::set<int>, NB_KINDS> status_ids;
    for(const Section & s : sections_){
        const KindDef & def = *kinds()[static_cast<std::size_t>(s.kind)];
        if(!is_status(def.fields[static_cast<std::size_t>(s.field)]) || !is_on(s)) continue;
        elements_of(s, status_ids[static_cast<std::size_t>(s.kind)]);
    }

    // ... and those whose status changes but is switched off, per side (a one-sided element
    // is side 1): such an element keeps its status, so a "no bus" (-1) busbar g2 gives it
    // because it is disconnected there cannot be written, and is dropped
    std::array<std::set<int>, NB_KINDS> status_off_ids1, status_off_ids2;
    for(const Section & s : sections_){
        const FieldMeta & field = kinds()[static_cast<std::size_t>(s.kind)]->fields[static_cast<std::size_t>(s.field)];
        if(!is_status(field) || is_on(s)) continue;
        if(field.name != "status2") elements_of(s, status_off_ids1[static_cast<std::size_t>(s.kind)]);
        if(field.name != "status1") elements_of(s, status_off_ids2[static_cast<std::size_t>(s.kind)]);
    }

    // the fields following a flag the delta changes: the entries of such a section that do
    // not go the way of their switch
    std::vector<std::vector<bool> > kept(sections_.size());
    for(std::size_t i = 0; i < sections_.size(); ++i) kept[i].assign(sections_[i].nb_entries(), is_on(sections_[i]));
    _followers_go_with_their_flags(kept);

    GridDelta res;
    res.header_ = header_;
    res.has_names_ = has_names_;
    for(std::size_t i = 0; i < sections_.size(); ++i){
        const Section & s = sections_[i];
        if(std::find(kept[i].begin(), kept[i].end(), !is_on(s)) != kept[i].end()){
            // (only a section following a flag: every other one goes whole, as its switch says)
            Section part;
            part.kind = s.kind;
            part.field = s.field;
            part.vtype = s.vtype;
            for(std::size_t e = 0; e < s.nb_entries(); ++e){
                if(!kept[i][e]) continue;
                part.ids.push_back(element_of(s, e));
                push_cell(part, cell_of(s, e));
            }
            if(part.ids.size() == s.nb_entries()) res.sections_.push_back(s);  // whole: as it is stored
            else if(!part.ids.empty()) res.sections_.push_back(std::move(part));
            continue;
        }
        if(is_on(s)){
            const FieldMeta & field = kinds()[static_cast<std::size_t>(s.kind)]->fields[static_cast<std::size_t>(s.field)];
            const std::set<int> & off = (field.name == "bus2" ? status_off_ids2 : status_off_ids1)[static_cast<std::size_t>(s.kind)];
            if(s.vtype != VT::BUSBAR || off.empty()){
                res.sections_.push_back(s);
                continue;
            }
            Section part;
            part.kind = s.kind;
            part.field = s.field;
            part.vtype = s.vtype;
            for(std::size_t e = 0; e < s.nb_entries(); ++e){
                const int el = element_of(s, e);
                if(s.ints[e] < 0 && off.count(el) != 0) continue;
                part.ids.push_back(el);
                part.ints.push_back(s.ints[e]);
            }
            if(part.ids.size() == s.nb_entries()) res.sections_.push_back(s);  // whole: as it is stored
            else if(!part.ids.empty()) res.sections_.push_back(std::move(part));
            continue;
        }
        // a busbar switched off: kept for the elements whose status changes
        const std::set<int> & keep = status_ids[static_cast<std::size_t>(s.kind)];
        if(s.vtype != VT::BUSBAR || keep.empty()) continue;
        Section part;
        part.kind = s.kind;
        part.field = s.field;
        part.vtype = s.vtype;
        for(std::size_t e = 0; e < s.nb_entries(); ++e){
            const int el = element_of(s, e);
            if(keep.count(el) == 0) continue;
            part.ids.push_back(el);
            part.ints.push_back(s.ints[e]);
        }
        if(part.ids.size() == s.nb_entries()) res.sections_.push_back(s);  // whole: as it is stored
        else if(!part.ids.empty()) res.sections_.push_back(std::move(part));
    }
    _keep_names_of(res);
    return res;
}

void GridDelta::_keep_names_of(GridDelta & res) const
{
    if(!has_names_) return;
    std::array<std::set<int>, NB_KINDS> touched;
    for(const Section & s : res.sections_){
        for(std::size_t e = 0; e < s.nb_entries(); ++e) touched[static_cast<std::size_t>(s.kind)].insert(element_of(s, e));
    }
    for(std::size_t kind = 0; kind < kinds().size(); ++kind){
        for(std::size_t k = 0; k < name_ids_[kind].size(); ++k){
            if(touched[kind].count(name_ids_[kind][k]) == 0) continue;
            res.name_ids_[kind].push_back(name_ids_[kind][k]);
            res.names_[kind].push_back(names_[kind][k]);
        }
    }
}

// ---- select / drop -------------------------------------------------------------------------

namespace {

// the end a branch field belongs to: 1, 2, or 0 for the branch as a whole
int field_side(const std::string & name)
{
    if(name == "status1" || name == "bus1" || name == "limit1" || name == "v1" || name.compare(0, 9, "station1_") == 0) return 1;
    if(name == "status2" || name == "bus2" || name == "limit2" || name == "v2" || name.compare(0, 9, "station2_") == 0) return 2;
    return 0;
}

bool is_two_sided(int kind)
{
    return kind == GridDelta::LINE || kind == GridDelta::TRAFO || kind == GridDelta::DCLINE;
}

// the fields of the detailed topology: apply gives them to the grid substation by substation
bool is_of_switches(int kind)
{
    return kind == GridDelta::SUBSTATION || kind == GridDelta::SWITCH || kind == GridDelta::BUSBAR_SECTION;
}

// the terminal of the end `side` (1 or 2) of an element, NONE for what is no element
TerminalKind terminal_of(int kind, int side)
{
    switch(kind){
        case GridDelta::LOAD: return TerminalKind::LOAD;
        case GridDelta::GEN: return TerminalKind::GEN;
        case GridDelta::SGEN: return TerminalKind::SGEN;
        case GridDelta::STORAGE: return TerminalKind::STORAGE;
        case GridDelta::SHUNT: return TerminalKind::SHUNT;
        case GridDelta::SVC: return TerminalKind::SVC;
        case GridDelta::LINE: return side == 1 ? TerminalKind::LINE_SIDE_1 : TerminalKind::LINE_SIDE_2;
        case GridDelta::TRAFO: return side == 1 ? TerminalKind::TRAFO_SIDE_1 : TerminalKind::TRAFO_SIDE_2;
        case GridDelta::DCLINE: return side == 1 ? TerminalKind::HVDC_SIDE_1 : TerminalKind::HVDC_SIDE_2;
        default: return TerminalKind::NONE;
    }
}

// which ends of an element a field gives the connection (status or busbar) of: bit 0 for the end
// 1 (the only one of a one-sided element), bit 1 for the end 2, none for the other fields
int connection_ends(int kind, const FieldMeta & field)
{
    if(terminal_of(kind, 1) == TerminalKind::NONE) return 0;
    if(!is_status(field) && field.vtype != VT::BUSBAR) return 0;
    if(!is_two_sided(kind)) return 1;
    const int side = field_side(field.name);
    return side == 0 ? 3 : side;
}

using Sections = std::vector<GridDelta::Section>;

// does a substation follow its switches with the delta applied to `grid`
bool is_node_breaker_after(const Sections & sections, const LSGrid & grid, int sub_id)
{
    for(const GridDelta::Section & s : sections){
        if(s.kind != GridDelta::SUBSTATION || s.field != 0) continue;
        for(std::size_t e = 0; e < s.nb_entries(); ++e){
            if(element_of(s, e) == sub_id) return cell_of(s, e).a == static_cast<int>(TopologyKind::NODE_BREAKER);
        }
    }
    return grid.get_substations().topology(sub_id).follows_switches();
}

// the substations the delta changes the topology of
std::vector<int> switched_substations(const Sections & sections, const LSGrid & grid)
{
    std::set<int> res;
    for(const GridDelta::Section & s : sections){
        if(!is_of_switches(s.kind)) continue;
        for(std::size_t e = 0; e < s.nb_entries(); ++e){
            res.insert(kinds()[static_cast<std::size_t>(s.kind)]->subid(grid, element_of(s, e), 1));
        }
    }
    return std::vector<int>(res.begin(), res.end());
}

// the topology of a substation is taken or left as a whole: when part of it is kept, `take` the
// rest too, or refuse
void substations_whole(const Sections & sections, std::vector<std::vector<bool> > & kept, const LSGrid * grid, bool take, const std::string & what)
{
    bool some = false, all = true;
    for(std::size_t i = 0; i < sections.size(); ++i){
        if(!is_of_switches(sections[i].kind)) continue;
        for(const bool k : kept[i]){ some = some || k; all = all && k; }
    }
    if(!some || all) return;
    if(grid == nullptr){
        throw_delta(what + ": this delta changes the topology of substations and not all of it is kept, which needs the "
                    "grid the delta is meant for (it says which substation a switch is in).");
    }
    std::map<int, std::pair<bool, bool> > by_sub;  // is something kept, is something left
    for(int pass = 0; pass < 2; ++pass){
        for(std::size_t i = 0; i < sections.size(); ++i){
            const GridDelta::Section & s = sections[i];
            if(!is_of_switches(s.kind)) continue;
            for(std::size_t e = 0; e < s.nb_entries(); ++e){
                std::pair<bool, bool> & sub = by_sub[kinds()[static_cast<std::size_t>(s.kind)]->subid(*grid, element_of(s, e), 1)];
                if(pass == 0) (kept[i][e] ? sub.first : sub.second) = true;
                else if(sub.first) kept[i][e] = true;
            }
        }
        if(pass != 0 || take) continue;
        for(const auto & el : by_sub){
            if(!el.second.first || !el.second.second) continue;
            throw_delta(what + ": part of the topology of substation " + std::to_string(el.first) + " only, which is taken or "
                        "left as a whole. Name the substation instead (substations=[" + std::to_string(el.first) + "]).");
        }
    }
}

// refuse the connection of an element (`elements`) that the switches of a substation of the delta
// say, unless that substation is taken whole (`sub_on`, with the fields of the switches on)
void check_elements_alone(const Sections & sections, const std::map<std::string, std::vector<int> > & elements,
                          const std::vector<bool> & field_on, const std::vector<char> & sub_on, bool switches_on,
                          const LSGrid * grid, const std::string & what)
{
    const bool has_switches = std::any_of(sections.begin(), sections.end(), [](const GridDelta::Section & s){ return is_of_switches(s.kind); });
    if(!has_switches) return;
    std::vector<int> changed;  // the substations the delta changes the topology of, once a grid is needed
    std::size_t first_field = 0;
    for(int kind = 0; kind < GridDelta::NB_KINDS; ++kind){
        const KindDef & def = *kinds()[static_cast<std::size_t>(kind)];
        const std::size_t first = first_field;
        first_field += def.fields.size();
        const auto named = elements.find(def.name);
        if(named == elements.end() || named->second.empty()) continue;
        int ends = 0;
        for(std::size_t f = 0; f < def.fields.size(); ++f) if(field_on[first + f]) ends |= connection_ends(kind, def.fields[f]);
        if(ends == 0) continue;
        if(grid == nullptr){
            throw_delta(what + ": this delta changes the topology of substations: taking the status or the busbar of an element "
                        "needs the grid the delta is meant for (its substation may be one of them).");
        }
        if(changed.empty()) changed = switched_substations(sections, *grid);
        for(const int id : named->second){
            for(int side = 1; side <= (is_two_sided(kind) ? 2 : 1); ++side){
                if((ends & side) == 0) continue;
                const int sub = def.subid(*grid, id, side);
                if(!std::binary_search(changed.begin(), changed.end(), sub)) continue;
                if(switches_on && sub_on[static_cast<std::size_t>(sub)]) continue;  // taken whole
                if(!GridDeltaAccess::has_node(*grid, terminal_of(kind, side), id) || !is_node_breaker_after(sections, *grid, sub)) continue;
                throw_delta(what + ": the switches of substation " + std::to_string(sub) + " say where " + where(kind, id) +
                            " is, and its topology is taken or left as a whole. Name the substation (substations=[" +
                            std::to_string(sub) + "]), or fields that are no part of the topology.");
            }
        }
    }
}

// a branch's status through the grid's own setters: `which` 0 the branch, 1 or 2 one end
void set_branch_status(LSGrid & g, int kind, int id, int which, bool on)
{
    switch(kind){
        case GridDelta::LINE:
            if(which == 0){ if(on) g.reactivate_powerline(id); else g.deactivate_powerline(id); }
            else if(which == 1){ if(on) g.reactivate_powerline_side1(id); else g.deactivate_powerline_side1(id); }
            else { if(on) g.reactivate_powerline_side2(id); else g.deactivate_powerline_side2(id); }
            break;
        case GridDelta::TRAFO:
            if(which == 0){ if(on) g.reactivate_trafo(id); else g.deactivate_trafo(id); }
            else if(which == 1){ if(on) g.reactivate_trafo_side1(id); else g.deactivate_trafo_side1(id); }
            else { if(on) g.reactivate_trafo_side2(id); else g.deactivate_trafo_side2(id); }
            break;
        default:
            if(which == 0){ if(on) g.reactivate_dcline(id); else g.deactivate_dcline(id); }
            else if(which == 1){ if(on) g.reactivate_dcline_side1(id); else g.deactivate_dcline_side1(id); }
            else { if(on) g.reactivate_dcline_side2(id); else g.deactivate_dcline_side2(id); }
            break;
    }
}

}  // namespace

GridDelta GridDelta::select(const std::vector<std::string> & fields,
                            const std::map<std::string, std::vector<int> > & elements,
                            const std::vector<int> & substations, const LSGrid * grid,
                            CutBranches cut_branches) const
{
    return _masked(fields, elements, substations, grid, true, cut_branches);
}

GridDelta GridDelta::drop(const std::vector<std::string> & fields,
                          const std::map<std::string, std::vector<int> > & elements,
                          const std::vector<int> & substations, const LSGrid * grid,
                          CutBranches cut_branches) const
{
    return _masked(fields, elements, substations, grid, false, cut_branches);
}

GridDelta GridDelta::without(const GridDelta & other, const LSGrid * grid, CutBranches cut_branches) const
{
    if(!(header_ == other.header_)){
        throw_delta("without: the two deltas are not over grids of the same structure (their element counts, "
                    "substations, busbars per substation or line-status flags differ).");
    }
    if(grid != nullptr) _check_target(*grid, false);
    const auto & all = kinds();
    std::array<int, NB_KINDS> offset{};
    int nb_fields = 0;
    for(std::size_t kind = 0; kind < all.size(); ++kind){
        offset[kind] = nb_fields;
        nb_fields += static_cast<int>(all[kind]->fields.size());
    }

    // the values of `other`, per kind and field, by element
    std::vector<std::map<int, Cell> > theirs(static_cast<std::size_t>(nb_fields));
    for(const Section & s : other.sections_){
        auto & dest = theirs[static_cast<std::size_t>(offset[static_cast<std::size_t>(s.kind)] + s.field)];
        for(std::size_t e = 0; e < s.nb_entries(); ++e) dest[element_of(s, e)] = cell_of(s, e);
    }

    // kept: an entry `other` does not hold with the same value
    std::vector<std::vector<bool> > kept(sections_.size());
    for(std::size_t i = 0; i < sections_.size(); ++i){
        const Section & s = sections_[i];
        const auto & mine = theirs[static_cast<std::size_t>(offset[static_cast<std::size_t>(s.kind)] + s.field)];
        kept[i].resize(s.nb_entries());
        for(std::size_t e = 0; e < s.nb_entries(); ++e){
            const auto it = mine.find(element_of(s, e));
            kept[i][e] = it == mine.end() || !same_cell(s.vtype, it->second, cell_of(s, e));
        }
    }

    // the fields one setter writes together (a group of the table: a generator's limits, a
    // regulation and its target...), and the slack fields of a unit, whole: when one is
    // kept, all are. Not the statuses and busbars: an end's
    // connection is taken whole below, and a branch cut as cut_branches says.
    for(int kind = 0; kind < NB_KINDS; ++kind){
        const auto k = static_cast<std::size_t>(kind);
        const KindDef & def = *all[k];
        std::vector<int> unit(def.fields.size());
        for(std::size_t f = 0; f < def.fields.size(); ++f) unit[f] = def.fields[f].leader;
        int slack_unit = -1;
        for(const char * name : {"can_join_slack", "slack_weight", "slack_status"}){
            const int f = def.index(name);
            if(f < 0) continue;
            if(slack_unit < 0) slack_unit = unit[static_cast<std::size_t>(f)];
            unit[static_cast<std::size_t>(f)] = slack_unit;
        }
        for(const char * name : {"status", "status1", "status2", "bus", "bus1", "bus2"}){
            const int f = def.index(name);
            if(f >= 0) unit[static_cast<std::size_t>(f)] = -1;
        }
        if(is_of_switches(kind)) continue;  // by substation, below
        std::set<std::pair<int, int> > taken;  // (unit, element)
        for(int pass = 0; pass < 2; ++pass){
            for(std::size_t i = 0; i < sections_.size(); ++i){
                const Section & s = sections_[i];
                if(s.kind != kind) continue;
                const int u = unit[static_cast<std::size_t>(s.field)];
                if(u < 0) continue;
                for(std::size_t e = 0; e < s.nb_entries(); ++e){
                    const auto key = std::make_pair(u, element_of(s, e));
                    if(pass == 0){ if(kept[i][e]) taken.insert(key); }
                    else if(taken.count(key) != 0) kept[i][e] = true;
                }
            }
        }
    }

    // the topology of a substation, whole too
    substations_whole(sections_, kept, grid, true, "without");

    // the connection of an end (its status and busbar) whole: an end is taken when either is
    // kept, and then both are
    std::array<std::vector<char>, NB_KINDS> end1, end2;
    std::array<bool, NB_KINDS> cut_applies{};
    for(int kind = 0; kind < NB_KINDS; ++kind){
        const auto k = static_cast<std::size_t>(kind);
        end1[k].assign(static_cast<std::size_t>(header_.counts[k]), 0);
        end2[k].assign(static_cast<std::size_t>(header_.counts[k]), 0);
        const KindDef & def = *all[k];
        const bool two = is_two_sided(kind);
        cut_applies[k] = two;
        const int f_status[2] = {def.index(two ? "status1" : "status"), two ? def.index("status2") : -1};
        const int f_bus[2] = {def.index(two ? "bus1" : "bus"), two ? def.index("bus2") : -1};
        auto end_of = [&](int field){
            for(int b = 0; b < 2; ++b){
                if(field >= 0 && (field == f_status[b] || field == f_bus[b])) return b;
            }
            return -1;
        };
        for(int pass = 0; pass < 2; ++pass){
            for(std::size_t i = 0; i < sections_.size(); ++i){
                const Section & s = sections_[i];
                if(s.kind != kind) continue;
                const int b = end_of(s.field);
                if(b < 0) continue;
                auto & taken = b == 0 ? end1[k] : end2[k];
                for(std::size_t e = 0; e < s.nb_entries(); ++e){
                    const auto el = static_cast<std::size_t>(element_of(s, e));
                    if(pass == 0){ if(kept[i][e]) taken[el] = 1; }
                    else if(taken[el]) kept[i][e] = true;
                }
            }
        }
    }
    return _finish(kept, end1, end2, cut_applies, grid, cut_branches, "without");
}

namespace {

// Fields a setter writes from a flag: an element whose flag the delta changes must get them
// from the delta with the flag, or it ends with a combination no setter writes (see
// GridDelta::filtered). Each rule: the flag fields of a kind, then the fields following them.
struct FollowRule {
    std::vector<std::string> flags;
    std::vector<std::string> followers;
};

const std::vector<FollowRule> & follow_rules()
{
    static const std::vector<FollowRule> rules = {
        // a unit made able to join the slack (see SlackParticipation) needs the weight the
        // delta gives it: with the weight it had outside, possibly none, check_grid refuses it
        {{"can_join_slack"}, {"slack_weight"}},
        // an SVC's standby thresholds and set-points are stored NaN where it is not standby
        // (SvcContainer::set_standby), and a standby SVC needs finite thresholds
        {{"standby"}, {"standby_low_vm", "standby_high_vm", "standby_low_target_vm", "standby_high_target_vm"}},
    };
    return rules;
}

}  // namespace

void GridDelta::_followers_go_with_their_flags(std::vector<std::vector<bool> > & kept) const
{
    // the followers of an element whose flags the delta changes are kept if one of those flags
    // is, dropped if none is, whatever their own switch; a follower that changes alone obeys
    // its own
    for(int kind = 0; kind < NB_KINDS; ++kind){
        const KindDef & def = *kinds()[static_cast<std::size_t>(kind)];
        for(const FollowRule & rule : follow_rules()){
            std::vector<int> f_flags, f_followers;
            for(const std::string & nm : rule.flags) if(def.index(nm) >= 0) f_flags.push_back(def.index(nm));
            for(const std::string & nm : rule.followers) if(def.index(nm) >= 0) f_followers.push_back(def.index(nm));
            if(f_flags.empty() || f_followers.empty()) continue;
            std::map<int, bool> flag_kept;  // per element whose flags change: one of them kept
            for(std::size_t i = 0; i < sections_.size(); ++i){
                const Section & s = sections_[i];
                if(s.kind != kind || std::find(f_flags.begin(), f_flags.end(), s.field) == f_flags.end()) continue;
                for(std::size_t e = 0; e < s.nb_entries(); ++e){
                    bool & k = flag_kept[element_of(s, e)];  // false when first seen
                    k = k || kept[i][e];
                }
            }
            if(flag_kept.empty()) continue;
            for(std::size_t i = 0; i < sections_.size(); ++i){
                const Section & s = sections_[i];
                if(s.kind != kind || std::find(f_followers.begin(), f_followers.end(), s.field) == f_followers.end()) continue;
                for(std::size_t e = 0; e < s.nb_entries(); ++e){
                    const auto it = flag_kept.find(element_of(s, e));
                    if(it != flag_kept.end()) kept[i][e] = it->second;
                }
            }
        }
    }
}

GridDelta GridDelta::_masked(const std::vector<std::string> & fields,
                             const std::map<std::string, std::vector<int> > & elements,
                             const std::vector<int> & substations, const LSGrid * grid, bool keep,
                             CutBranches cut_branches) const
{
    const std::string what = keep ? "select" : "drop";
    const auto & all = kinds();
    if(grid != nullptr) _check_target(*grid, false);

    // the fields named
    const std::vector<std::string> names = all_fields();
    std::array<int, NB_KINDS> offset{};
    {
        int count = 0;
        for(std::size_t kind = 0; kind < all.size(); ++kind){
            offset[kind] = count;
            count += static_cast<int>(all[kind]->fields.size());
        }
    }
    std::vector<bool> field_on(names.size(), fields.empty());
    for(const auto & name : fields){
        for(const auto & field : switch_fields(name)){
            field_on[static_cast<std::size_t>(std::find(names.begin(), names.end(), field) - names.begin())] = true;
        }
    }
    // (naming one field of a substation's topology names it whole)
    const auto first_of_switches = field_on.begin() + offset[SUBSTATION];
    const bool switches_on = std::find(first_of_switches, field_on.end(), true) != field_on.end();
    std::fill(first_of_switches, field_on.end(), switches_on);

    // the elements named, per kind and end (a one-sided element, a bus: its end 1)
    const bool every_element = elements.empty() && substations.empty();
    std::array<std::vector<char>, NB_KINDS> end1, end2;
    for(std::size_t kind = 0; kind < all.size(); ++kind){
        end1[kind].assign(static_cast<std::size_t>(header_.counts[kind]), 0);
        end2[kind].assign(static_cast<std::size_t>(header_.counts[kind]), 0);
    }
    for(const auto & el : elements){
        const auto & kinds_ = kind_names();
        const auto it = std::find(kinds_.begin(), kinds_.end(), el.first);
        if(it == kinds_.end() || static_cast<int>(it - kinds_.begin()) == GRID){
            throw_delta(what + ": unknown element kind '" + el.first + "'.");
        }
        const int kind = static_cast<int>(it - kinds_.begin());
        for(int id : el.second){
            if(id < 0 || id >= header_.counts[static_cast<std::size_t>(kind)]){
                throw_delta(what + ": " + where(kind, id) + " does not exist (the delta has " +
                            std::to_string(header_.counts[static_cast<std::size_t>(kind)]) + ").");
            }
            end1[static_cast<std::size_t>(kind)][static_cast<std::size_t>(id)] = 1;
            end2[static_cast<std::size_t>(kind)][static_cast<std::size_t>(id)] = 1;
        }
    }
    std::vector<char> sub_on(static_cast<std::size_t>(header_.n_sub), 0);
    if(elements.count(kind_names()[SUBSTATION]) != 0){
        if(grid == nullptr){
            throw_delta(what + ": naming a substation needs the grid the delta is meant for (it says which switches are in it).");
        }
        // a substation named: its switches and its busbar sections with it
        for(const int kind : {static_cast<int>(SWITCH), static_cast<int>(BUSBAR_SECTION)}){
            for(int id = 0; id < header_.counts[static_cast<std::size_t>(kind)]; ++id){
                const int sub = all[static_cast<std::size_t>(kind)]->subid(*grid, id, 1);
                if(end1[SUBSTATION][static_cast<std::size_t>(sub)]) end1[static_cast<std::size_t>(kind)][static_cast<std::size_t>(id)] = 1;
            }
        }
    }
    if(!substations.empty()){
        if(grid == nullptr){
            throw_delta(what + ": selecting by substation needs the grid the delta is meant for (a delta holds no "
                        "substation ids).");
        }
        for(int sub : substations){
            if(sub < 0 || sub >= header_.n_sub){
                throw_delta(what + ": substation " + std::to_string(sub) + " does not exist (the grid has " +
                            std::to_string(header_.n_sub) + ").");
            }
            sub_on[static_cast<std::size_t>(sub)] = 1;
        }
        for(int kind = 0; kind < NB_KINDS; ++kind){
            if(kind == GRID) continue;
            const KindDef & def = *all[static_cast<std::size_t>(kind)];
            auto & e1 = end1[static_cast<std::size_t>(kind)];
            auto & e2 = end2[static_cast<std::size_t>(kind)];
            for(int id = 0; id < header_.counts[static_cast<std::size_t>(kind)]; ++id){
                if(kind == BUS){
                    if(sub_on[static_cast<std::size_t>(id % header_.n_sub)]) e1[static_cast<std::size_t>(id)] = 1;
                    continue;
                }
                const int sub1 = def.subid(*grid, id, 1);
                if(sub1 >= 0 && sub_on[static_cast<std::size_t>(sub1)]) e1[static_cast<std::size_t>(id)] = 1;
                if(is_two_sided(kind)){
                    const int sub2 = def.subid(*grid, id, 2);
                    if(sub2 >= 0 && sub_on[static_cast<std::size_t>(sub2)]) e2[static_cast<std::size_t>(id)] = 1;
                }
            }
        }
    }

    if(!elements.empty()) check_elements_alone(sections_, elements, field_on, sub_on, switches_on, grid, what);

    auto matches = [&](const Section & s, int el){
        if(!field_on[static_cast<std::size_t>(offset[static_cast<std::size_t>(s.kind)] + s.field)]) return false;
        if(every_element) return true;
        if(s.kind == GRID) return false;
        const auto k = static_cast<std::size_t>(s.kind);
        const auto e = static_cast<std::size_t>(el);
        if(!is_two_sided(s.kind)) return end1[k][e] != 0;
        switch(field_side(all[k]->fields[static_cast<std::size_t>(s.field)].name)){
            case 1: return end1[k][e] != 0;
            case 2: return end2[k][e] != 0;
            default: return end1[k][e] != 0 || end2[k][e] != 0;
        }
    };

    // which entries are kept, per section
    std::vector<std::vector<bool> > kept(sections_.size());
    for(std::size_t i = 0; i < sections_.size(); ++i){
        const Section & s = sections_[i];
        kept[i].resize(s.nb_entries());
        for(std::size_t e = 0; e < s.nb_entries(); ++e) kept[i][e] = matches(s, element_of(s, e)) == keep;
    }
    _followers_go_with_their_flags(kept);
    substations_whole(sections_, kept, grid, false, what);

    // a branch whose two end statuses both change and only one end matches is cut: only when
    // `fields` cover its three statuses (a field naming one end alone asks for a split)
    std::array<bool, NB_KINDS> cut_applies{};
    for(int kind : {static_cast<int>(LINE), static_cast<int>(TRAFO), static_cast<int>(DCLINE)}){
        const auto k = static_cast<std::size_t>(kind);
        const KindDef & def = *all[k];
        bool covered = !every_element;
        for(const char * f : {"status", "status1", "status2"}){
            covered = covered && field_on[static_cast<std::size_t>(offset[k] + def.index(f))];
        }
        cut_applies[k] = covered;
    }
    return _finish(kept, end1, end2, cut_applies, grid, cut_branches, what);
}

GridDelta GridDelta::_finish(std::vector<std::vector<bool> > & kept,
                             const std::array<std::vector<char>, NB_KINDS> & end1,
                             const std::array<std::vector<char>, NB_KINDS> & end2,
                             const std::array<bool, NB_KINDS> & cut_applies,
                             const LSGrid * grid, CutBranches cut_branches, const std::string & what) const
{
    const auto & all = kinds();
    const std::vector<std::string> names = all_fields();
    std::array<int, NB_KINDS> offset{};
    {
        int count = 0;
        for(std::size_t kind = 0; kind < all.size(); ++kind){
            offset[kind] = count;
            count += static_cast<int>(all[kind]->fields.size());
        }
    }

    // a branch whose two end statuses both change, with one end taken (end1 / end2) and the
    // other not, is not split: its statuses are all kept (DELTA) or none (GRID), and so are its
    // busbars (by the coupling below for DELTA, erased after it for GRID)
    std::array<std::set<int>, NB_KINDS> as_in_grid;
    if(cut_branches != CutBranches::SPLIT){
        for(int kind : {static_cast<int>(LINE), static_cast<int>(TRAFO), static_cast<int>(DCLINE)}){
            const auto k = static_cast<std::size_t>(kind);
            if(!cut_applies[k]) continue;
            const KindDef & def = *all[k];
            const int f_status[3] = {def.index("status"), def.index("status1"), def.index("status2")};
            std::map<int, int> ends;  // per element: the end statuses the delta changes (bit 0: side 1, 1: side 2)
            for(const Section & s : sections_){
                if(s.kind != kind || (s.field != f_status[1] && s.field != f_status[2])) continue;
                for(std::size_t e = 0; e < s.nb_entries(); ++e){
                    ends[element_of(s, e)] |= s.field == f_status[1] ? 1 : 2;
                }
            }
            std::set<int> cut;
            for(const auto & p : ends){
                const auto e = static_cast<std::size_t>(p.first);
                if(p.second == 3 && end1[k][e] != end2[k][e]) cut.insert(p.first);
            }
            if(cut.empty()) continue;
            const bool take = cut_branches == CutBranches::DELTA;
            for(std::size_t i = 0; i < sections_.size(); ++i){
                const Section & s = sections_[i];
                if(s.kind != kind || (s.field != f_status[0] && s.field != f_status[1] && s.field != f_status[2])) continue;
                for(std::size_t e = 0; e < s.nb_entries(); ++e){
                    if(cut.count(element_of(s, e)) != 0) kept[i][e] = take;
                }
            }
            if(!take) as_in_grid[k] = std::move(cut);
        }
    }

    // the entries kept, per kind and field, by element
    std::vector<std::map<int, Cell> > entries(names.size());
    for(std::size_t i = 0; i < sections_.size(); ++i){
        const Section & s = sections_[i];
        auto & dest = entries[static_cast<std::size_t>(offset[static_cast<std::size_t>(s.kind)] + s.field)];
        for(std::size_t e = 0; e < s.nb_entries(); ++e) if(kept[i][e]) dest[element_of(s, e)] = cell_of(s, e);
    }

    // a branch keeping part of its statuses: the three it ends with, from the grid's setters
    for(int kind : {static_cast<int>(LINE), static_cast<int>(TRAFO), static_cast<int>(DCLINE)}){
        const KindDef & def = *all[static_cast<std::size_t>(kind)];
        const int f_status[3] = {def.index("status"), def.index("status1"), def.index("status2")};
        std::map<int, int> present, held;  // per element: the bit set of its statuses in the delta / kept
        for(std::size_t i = 0; i < sections_.size(); ++i){
            const Section & s = sections_[i];
            if(s.kind != kind) continue;
            for(int b = 0; b < 3; ++b){
                if(s.field != f_status[b]) continue;
                for(std::size_t e = 0; e < s.nb_entries(); ++e){
                    present[element_of(s, e)] |= 1 << b;
                    if(kept[i][e]) held[element_of(s, e)] |= 1 << b;
                }
            }
        }
        std::vector<int> split;
        for(const auto & p : held) if(p.second != 0 && p.second != present[p.first]) split.push_back(p.first);
        if(split.empty()) continue;
        if(grid == nullptr){
            throw_delta(what + ": " + where(kind, split.front()) + " keeps some of its statuses and not the others, "
                        "which needs the grid the delta is meant for (its statuses then follow the grid's setters).");
        }
        // the kept end statuses through the per-end setters (the global status follows the
        // grid's line-status flags), a kept global status alone through the whole-branch ones
        LSGrid scratch(*grid);
        for(int id : split){
            const int bits = held[id];
            for(int b = 0; b < 3; ++b){
                if(!(bits & (1 << b)) || (b == 0 && (bits & 6))) continue;
                const auto & dest = entries[static_cast<std::size_t>(offset[static_cast<std::size_t>(kind)] + f_status[b])];
                set_branch_status(scratch, kind, id, b, dest.at(id).a == ST_ON);
            }
        }
        for(std::size_t n = 0; n < split.size(); ++n){
            Row now, after;
            def.read(*grid, split[n], now);
            def.read(scratch, split[n], after);
            for(int b = 0; b < 3; ++b){
                const auto f = static_cast<std::size_t>(f_status[b]);
                auto & dest = entries[static_cast<std::size_t>(offset[static_cast<std::size_t>(kind)] + f_status[b])];
                if(same_cell(VT::BOOL, now[f], after[f])) dest.erase(split[n]);
                else dest[split[n]] = after[f];
            }
        }
    }

    // the coupling of a status and its end's busbar (see filtered), on the statuses each end
    // ends with: a status change held takes its end's busbar along, and a "no bus" (-1) of an
    // end whose status change is not held is dropped, that end staying connected
    for(int kind = 0; kind < NB_KINDS; ++kind){
        const KindDef & def = *all[static_cast<std::size_t>(kind)];
        const int f_status[3] = {def.index("status"), def.index("status1"), def.index("status2")};
        const int f_bus[2] = {is_two_sided(kind) ? def.index("bus1") : def.index("bus"), def.index("bus2")};
        if(f_bus[0] < 0) continue;
        auto field_entries = [&](int f) -> std::map<int, Cell> & {
            return entries[static_cast<std::size_t>(offset[static_cast<std::size_t>(kind)] + f)];
        };
        // per end: the elements whose status change is held, and those whose change the delta has
        std::set<int> held[2], present[2];
        for(int b = 0; b < 3; ++b){
            if(f_status[b] < 0) continue;
            for(const auto & entry : field_entries(f_status[b])){
                if(b != 2) held[0].insert(entry.first);
                if(b != 1) held[1].insert(entry.first);
            }
        }
        for(const Section & s : sections_){
            if(s.kind != kind) continue;
            const int b = s.field == f_status[0] ? 0 : s.field == f_status[1] ? 1 : s.field == f_status[2] ? 2 : -1;
            if(b < 0) continue;
            for(std::size_t e = 0; e < s.nb_entries(); ++e){
                if(b != 2) present[0].insert(element_of(s, e));
                if(b != 1) present[1].insert(element_of(s, e));
            }
        }
        for(const Section & s : sections_){
            if(s.kind != kind || s.vtype != VT::BUSBAR) continue;
            const int end = s.field == f_bus[0] ? 0 : 1;
            auto & dest = field_entries(s.field);
            for(std::size_t e = 0; e < s.nb_entries(); ++e){
                const int el = element_of(s, e);
                if(held[end].count(el) != 0) dest[el] = cell_of(s, e);
                else if(present[end].count(el) != 0 && s.ints[e] < 0) dest.erase(el);
            }
        }
        // a branch cut and left as in the grid: neither of its busbars either
        for(int el : as_in_grid[static_cast<std::size_t>(kind)]){
            for(int f : f_bus) if(f >= 0) field_entries(f).erase(el);
        }
    }

    // the sections: a dense one kept whole stays dense, the others are sparse
    GridDelta res;
    res.header_ = header_;
    res.has_names_ = has_names_;
    std::map<int, const Section *> original;
    for(const Section & s : sections_) original[offset[static_cast<std::size_t>(s.kind)] + s.field] = &s;
    for(int kind = 0; kind < NB_KINDS; ++kind){
        const KindDef & def = *all[static_cast<std::size_t>(kind)];
        for(std::size_t f = 0; f < def.fields.size(); ++f){
            const int index = offset[static_cast<std::size_t>(kind)] + static_cast<int>(f);
            const auto & dest = entries[static_cast<std::size_t>(index)];
            if(dest.empty()) continue;
            Section s;
            s.kind = kind;
            s.field = static_cast<int>(f);
            s.vtype = def.fields[f].vtype;
            const auto it = original.find(index);
            s.dense = it != original.end() && it->second->dense &&
                      dest.size() == static_cast<std::size_t>(header_.counts[static_cast<std::size_t>(kind)]);
            for(const auto & entry : dest){
                if(!s.dense) s.ids.push_back(entry.first);
                push_cell(s, entry.second);
            }
            res.sections_.push_back(std::move(s));
        }
    }
    _keep_names_of(res);
    return res;
}

// ---- from_grids ----------------------------------------------------------------------------

namespace {

// write these values of a field in the sections (kept in the order of the table)
void put_cells(Sections & sections, int kind, int field, const std::map<int, Cell> & cells, bool dense)
{
    const auto key = std::make_pair(kind, field);
    auto it = std::lower_bound(sections.begin(), sections.end(), key, [](const GridDelta::Section & s, const std::pair<int, int> & k){
        return std::make_pair(s.kind, s.field) < k; });
    std::map<int, Cell> all_cells = cells;
    const bool is_there = it != sections.end() && it->kind == kind && it->field == field;
    if(is_there){
        dense = dense || it->dense;
        for(std::size_t e = 0; e < it->nb_entries(); ++e) all_cells.emplace(element_of(*it, e), cell_of(*it, e));  // (the new ones win)
    }
    GridDelta::Section s;
    s.kind = kind;
    s.field = field;
    s.vtype = kinds()[static_cast<std::size_t>(kind)]->fields[static_cast<std::size_t>(field)].vtype;
    s.dense = dense;
    for(const auto & el : all_cells){
        if(!dense) s.ids.push_back(el.first);
        push_cell(s, el.second);
    }
    if(is_there) *it = std::move(s);
    else sections.insert(it, std::move(s));
}

// write in the sections every value of `g2` that `g1` does not have, `but_derived`: leaving out what
// the switches of g2 say. Returns whether there was any
bool add_differences(const GridDelta::Header & header, Sections & sections, const LSGrid & g1, const LSGrid & g2, bool but_derived)
{
    const auto & all = kinds();
    const bool has_switches = header.has_detailed_topology;
    bool added = false;
    std::set<int> not_as_switched;  // the substations with an element that is not where their switches lead
    for(std::size_t kind = 0; kind < all.size(); ++kind){
        const KindDef & def = *all[kind];
        const int k = static_cast<int>(kind);
        const int nb = header.counts[kind];
        if(nb == 0) continue;
        std::vector<Row> rows1(static_cast<std::size_t>(nb)), rows2(static_cast<std::size_t>(nb));
        for(int id = 0; id < nb; ++id){
            def.read(g1, id, rows1[static_cast<std::size_t>(id)]);
            def.read(g2, id, rows2[static_cast<std::size_t>(id)]);
        }
        // the ends of each element (bit 0: end 1, bit 1: end 2) that are where the switches of g2 say
        std::vector<int> follow(static_cast<std::size_t>(nb), 0);
        if(has_switches && terminal_of(k, 1) != TerminalKind::NONE){
            for(int id = 0; id < nb; ++id){
                for(int side = 1; side <= (is_two_sided(k) ? 2 : 1); ++side){
                    if(GridDeltaAccess::follows_switches(g2, terminal_of(k, side), id, nullptr)) follow[static_cast<std::size_t>(id)] |= side;
                }
            }
        }
        const auto derived = [&](const FieldMeta & field, int id){
            if(!has_switches) return false;
            if(k == GridDelta::SUBSTATION) return field.name == "cut_off";
            if(k == GridDelta::BUSBAR_SECTION) return g2.get_substations().topology(def.subid(g2, id, 1)).follows_switches();
            return (connection_ends(k, field) & follow[static_cast<std::size_t>(id)]) != 0;
        };
        for(std::size_t f = 0; f < def.fields.size(); ++f){
            const VT vtype = def.fields[f].vtype;
            std::vector<int> ids;
            for(int id = 0; id < nb; ++id){
                if(same_cell(vtype, rows1[static_cast<std::size_t>(id)][f], rows2[static_cast<std::size_t>(id)][f])) continue;
                if(but_derived && derived(def.fields[f], id)) continue;
                ids.push_back(id);
                const int ends = connection_ends(k, def.fields[f]) & follow[static_cast<std::size_t>(id)];
                for(int side = 1; side <= 2; ++side) if(ends & side) not_as_switched.insert(def.subid(g2, id, side));
            }
            if(ids.empty()) continue;
            added = true;
            const std::size_t vsize = value_size(vtype);
            // a status or an own busbar is always sparse: filtered() needs to know which
            // elements change (see the coupling of the two there). So are the switches
            const bool keep_sparse = vtype == VT::BUSBAR || is_status(def.fields[f]) || is_of_switches(k);
            const bool dense = !keep_sparse && ids.size() * (sizeof(std::int32_t) + vsize) >= static_cast<std::size_t>(nb) * vsize;
            std::map<int, Cell> cells;
            for(int id : ids) cells[id] = rows2[static_cast<std::size_t>(id)][f];
            if(dense) for(int id = 0; id < nb; ++id) cells[id] = rows2[static_cast<std::size_t>(id)][f];
            put_cells(sections, k, static_cast<int>(f), cells, dense);
        }
    }
    // such a substation keeps its switches all the same, which apply is told by its tag
    if(!not_as_switched.empty()){
        std::map<int, Cell> tags;
        for(int sub : not_as_switched) tags[sub] = I(static_cast<int>(TopologyKind::NODE_BREAKER));
        put_cells(sections, GridDelta::SUBSTATION, all[GridDelta::SUBSTATION]->index("topology_kind"), tags, false);
    }
    return added;
}

}  // namespace

GridDelta GridDelta::from_grids(const LSGrid & g1, const LSGrid & g2, real_type tol, bool store_names)
{
    if(!(tol >= 0.)) throw_delta("from_grids: the tolerance must be >= 0.");
    GridDelta res;
    Header & header = res.header_;

    // the same grid: substations, busbars, element counts, substation ids, structure
    if(g1.has_detailed_topology() != g2.has_detailed_topology()){
        throw_delta("from_grids: one of the two grids has a detailed topology (the switches of its substations) and "
                    "the other has none. Load both the same way.");
    }
    if(g1.get_n_sub() != g2.get_n_sub() || g1.get_max_nb_bus_per_sub() != g2.get_max_nb_bus_per_sub()){
        throw_delta("from_grids: the two grids do not have the same substations (" +
                    std::to_string(g1.get_n_sub()) + " x " + std::to_string(g1.get_max_nb_bus_per_sub()) + " vs " +
                    std::to_string(g2.get_n_sub()) + " x " + std::to_string(g2.get_max_nb_bus_per_sub()) + " busbars).");
    }
    header.n_sub = g1.get_n_sub();
    header.n_busbar_per_sub = g1.get_max_nb_bus_per_sub();
    {
        const auto & subs1 = g1.get_substations();
        const auto & subs2 = g2.get_substations();
        for(int sub = 0; sub < header.n_sub; ++sub){
            const auto info1 = subs1[sub];
            const auto info2 = subs2[sub];
            if(info1.name != info2.name || info1.nb_max_busbars != info2.nb_max_busbars ||
               !same_structure({info1.vn_kv}, {info2.vn_kv}, tol)){
                throw_delta("from_grids: substation " + std::to_string(sub) + " differs between the two grids.");
            }
        }
        bool same_names = subs1.nb_busbar_sections() == subs2.nb_busbar_sections();  // (else: by the counts, below)
        for(int bbs = 0; same_names && bbs < subs1.nb_busbar_sections(); ++bbs) same_names = subs1.bbs_name(bbs) == subs2.bbs_name(bbs);
        if(subs1.nb_busbar_sections() == subs2.nb_busbar_sections() && !same_names){
            throw_delta("from_grids: the names of the busbar sections differ between the two grids.");
        }
        if(g1.has_detailed_topology()){
            for(int sub = 0; sub < header.n_sub; ++sub){
                if(subs1.topology(sub).nb_switches() == subs2.topology(sub).nb_switches() &&
                   subs1.topology(sub).sw_names() != subs2.topology(sub).sw_names()){
                    throw_delta("from_grids: the names of the switches of substation " + std::to_string(sub) + " differ between the two grids.");
                }
            }
            if(g1.get_projection_discards_same_bus_branches() != g2.get_projection_discards_same_bus_branches() ||
               g1.get_projection_keeps_main_component() != g2.get_projection_keeps_main_component()){
                throw_delta("from_grids: the switches of the two grids are not projected the same way "
                            "(projection_discards_same_bus_branches / projection_keeps_main_component): the same switch "
                            "positions do not give the same grid.");
            }
        }
    }
    const auto & all = kinds();
    for(std::size_t kind = 0; kind < all.size(); ++kind){
        const KindDef & def = *all[kind];
        const int nb1 = def.nb(g1), nb2 = def.nb(g2);
        if(nb1 != nb2){
            throw_delta("from_grids: the two grids do not have the same number of " + def.name + " (" +
                        std::to_string(nb1) + " vs " + std::to_string(nb2) + ").");
        }
        header.counts[kind] = nb1;
        for(const LSGrid * grid : {&g1, &g2}){
            const int missing = def.missing_subid(*grid);
            if(missing >= 0){
                throw_delta("from_grids: " + def.name + " " + std::to_string(missing) + " of the " +
                            (grid == &g1 ? "first" : "second") + " grid has no substation id. Reload the grid "
                            "with an up-to-date converter, which sets one for every element.");
            }
        }
        const std::vector<std::string> * names1 = def.names(g1);
        const std::vector<std::string> * names2 = def.names(g2);
        if(names1 != nullptr && *names1 != *names2){
            throw_delta("from_grids: the names of the " + def.name + " differ between the two grids.");
        }
        std::vector<real_type> s1, s2;
        for(int id = 0; id < nb1; ++id){
            def.structure(g1, id, s1);
            def.structure(g2, id, s2);
            if(!same_structure(s1, s2, tol)){
                throw_delta("from_grids: the structure of " + where(static_cast<int>(kind), id) +
                            " differs between the two grids by more than the tolerance (substation, topology "
                            "position, node, switches or physical parameters).");
            }
        }
    }
    header.ignore_status_global_1 = g1.get_ignore_status_global();
    header.synch_status_both_side_1 = g1.get_synch_status_both_side();
    header.ignore_status_global_2 = g2.get_ignore_status_global();
    header.synch_status_both_side_2 = g2.get_synch_status_both_side();

    header.has_detailed_topology = g1.has_detailed_topology();
    if(header.has_detailed_topology){
        header.discards_same_bus_branches = g1.get_projection_discards_same_bus_branches();
        header.keeps_main_component = g1.get_projection_keeps_main_component();
    }

    // the set-points, compared exactly
    add_differences(header, res.sections_, g1, g2, true);
    if(header.has_detailed_topology){
        // What the switches say was left out: is it all there? Not always, as a projection also looks
        // at the main component, and as g2 can hold elements that are not where its switches lead
        // (an island nothing cleaned up). What the delta does not give is then written in it.
        for(int pass = 0; ; ++pass){
            LSGrid scratch(g1);
            if(!res.sections_.empty()) res.apply(scratch);
            if(!add_differences(header, res.sections_, scratch, g2, false)) break;
            if(pass == 3) throw_delta("from_grids: no delta gives the second grid.");
        }
    }

    if(store_names){
        for(std::size_t kind = 0; kind < all.size(); ++kind){
            const KindDef & def = *all[kind];
            const std::vector<std::string> * names = def.names(g1);
            if(names == nullptr) continue;  // a kind without names (buses, the grid, the switches)
            const int nb = header.counts[kind];
            std::vector<bool> touched(static_cast<std::size_t>(nb), false);
            for(const Section & s : res.sections_){
                if(s.kind != static_cast<int>(kind)) continue;
                for(std::size_t e = 0; e < s.nb_entries(); ++e) touched[static_cast<std::size_t>(element_of(s, e))] = true;
            }
            for(int id = 0; id < nb; ++id){
                if(!touched[static_cast<std::size_t>(id)]) continue;
                if(static_cast<int>(names->size()) != nb || (*names)[static_cast<std::size_t>(id)].empty()){
                    throw_delta("from_grids: store_names is set but " + where(static_cast<int>(kind), id) + " has no name.");
                }
                res.name_ids_[kind].push_back(id);
                res.names_[kind].push_back((*names)[static_cast<std::size_t>(id)]);
            }
        }
    }
    res.has_names_ = store_names;
    return res;
}

// ---- apply ---------------------------------------------------------------------------------

void GridDelta::_check_target(const LSGrid & grid, bool names_robust) const
{
    if(grid.has_detailed_topology() != header_.has_detailed_topology){
        throw_delta(std::string("apply: the grid has ") + (header_.has_detailed_topology ? "no" : "a") + " detailed topology (the "
                    "switches of its substations), the grids the delta was made from had " + (header_.has_detailed_topology ? "one." : "none."));
    }
    if(header_.has_detailed_topology && (grid.get_projection_discards_same_bus_branches() != header_.discards_same_bus_branches ||
                                         grid.get_projection_keeps_main_component() != header_.keeps_main_component)){
        throw_delta("apply: the switches of the grid are not projected as those of the grids the delta was made from "
                    "(projection_discards_same_bus_branches / projection_keeps_main_component).");
    }
    const char * other_grid = " The delta was made for grids with other elements: applied to this one, it "
                              "would not give the grid it was made from.";
    if(grid.get_n_sub() != header_.n_sub || grid.get_max_nb_bus_per_sub() != header_.n_busbar_per_sub){
        throw_delta("apply: the grid has " + std::to_string(grid.get_n_sub()) + " substations of " +
                    std::to_string(grid.get_max_nb_bus_per_sub()) + " busbars, the delta " + std::to_string(header_.n_sub) +
                    " of " + std::to_string(header_.n_busbar_per_sub) + "." + other_grid);
    }
    const auto & all = kinds();
    for(std::size_t kind = 0; kind < all.size(); ++kind){
        const int nb = all[kind]->nb(grid);
        if(nb != header_.counts[kind]){
            throw_delta("apply: the grid has " + std::to_string(nb) + " " + all[kind]->name + ", the delta " +
                        std::to_string(header_.counts[kind]) + "." + other_grid);
        }
    }
    if(header_.ignore_status_global_1 != header_.ignore_status_global_2 ||
       header_.synch_status_both_side_1 != header_.synch_status_both_side_2){
        throw_delta("apply: the delta was made between two grids with different line-status flags "
                    "(ignore_status_global / synch_status_both_side), which is not supported yet.");
    }
    if(grid.get_ignore_status_global() != header_.ignore_status_global_1 ||
       grid.get_synch_status_both_side() != header_.synch_status_both_side_1){
        throw_delta("apply: the grid's line-status flags (ignore_status_global / synch_status_both_side) are not "
                    "those of the grids the delta was made from.");
    }
    for(const Section & s : sections_){
        if(s.kind < 0 || s.kind >= NB_KINDS || s.field < 0 ||
           s.field >= static_cast<int>(all[static_cast<std::size_t>(s.kind)]->fields.size())){
            throw_delta("apply: a section names a field that does not exist.");
        }
        const KindDef & def = *all[static_cast<std::size_t>(s.kind)];
        const int nb = header_.counts[static_cast<std::size_t>(s.kind)];
        const std::size_t n = s.nb_entries();
        if(s.dense ? (n != static_cast<std::size_t>(nb) || !s.ids.empty()) : n != s.ids.size()){
            throw_delta("apply: the section of " + def.name + "." + def.fields[static_cast<std::size_t>(s.field)].name +
                        " has an inconsistent number of entries.");
        }
        for(std::size_t e = 0; e < n; ++e){
            const int id = element_of(s, e);
            if(id < 0 || id >= nb){
                throw_delta("apply: an entry names " + def.name + " " + std::to_string(id) + ", the grid has " +
                            std::to_string(nb) + "." + other_grid);
            }
            const Cell c = cell_of(s, e);
            if(s.vtype == VT::BUSBAR && c.a != -1 && (c.a < 1 || c.a > header_.n_busbar_per_sub)){
                throw_delta("apply: " + where(s.kind, id) + " is put on busbar " + std::to_string(c.a) + ", the grid has " +
                            std::to_string(header_.n_busbar_per_sub) + " per substation." + other_grid);
            }
            if(c.a == ST_OFF_FOR_NOW && !header_.has_detailed_topology && is_status(def.fields[static_cast<std::size_t>(s.field)])){
                throw_delta("apply: " + where(s.kind, id) + " is off until its switches are projected, and the grid has none.");
            }
            if(s.vtype == VT::BUS && !(c.a == -1 && c.b == -1) &&
               (c.a < 0 || c.a >= header_.n_sub || c.b < 1 || c.b > header_.n_busbar_per_sub)){
                throw_delta("apply: an entry of " + where(s.kind, id) + " names busbar " + std::to_string(c.b) +
                            " of substation " + std::to_string(c.a) + ", which the grid does not have." + other_grid);
            }
            if(s.vtype == VT::ELEMENT){
                // (no ITSELF for a tap changer nor the angle reference; NONE is for these and a shunt)
                if(!is_terminal_kind(c.a)) throw_delta("apply: " + where(s.kind, id) + " regulates an element of unknown type " + std::to_string(c.a) + ".");
                GridDeltaAccess::check_regulated_element(grid, "GridDelta::apply: " + where(s.kind, id), kind_of(c), c.b,
                                                         s.kind != TRAFO && s.kind != GRID,
                                                         s.kind == TRAFO || s.kind == SHUNT || s.kind == GRID);
            }
        }
    }
    if(names_robust){
        if(!has_names_) throw_delta("apply: names_robust needs a delta made with store_names.");
        for(std::size_t kind = 0; kind < all.size(); ++kind){
            if(name_ids_[kind].empty()) continue;
            const std::vector<std::string> * names = all[kind]->names(grid);
            for(std::size_t k = 0; k < name_ids_[kind].size(); ++k){
                const int id = name_ids_[kind][k];
                const bool ok = names != nullptr && static_cast<std::size_t>(id) < names->size() &&
                                (*names)[static_cast<std::size_t>(id)] == names_[kind][k];
                if(!ok){
                    throw_delta("apply: " + where(static_cast<int>(kind), id) + " is named '" + names_[kind][k] +
                                "' in the delta, '" + ((names != nullptr && static_cast<std::size_t>(id) < names->size()) ?
                                (*names)[static_cast<std::size_t>(id)] : std::string()) + "' in the grid.");
                }
            }
        }
    }
}

namespace {

// what the switches of the delta do to `grid`, worked out before anything is written: the substations
// that change, as they will be, and where to put the ends that follow no switch once these are in.
// Throws for what a substation cannot be (an internal connection opened, too many buses)
void topology_changes(const GridDelta::Header & header, const Sections & sections, const LSGrid & grid,
                      GridDeltaAccess::MovedTopologies & moved, GridDeltaAccess::WishedBuses & wished)
{
    const SubstationContainer & subs = grid.get_substations();
    const auto & all = kinds();

    std::map<int, TopologyKind> new_kind;
    std::set<int> changed;
    for(const int sub : switched_substations(sections, grid)){
        SubstationTopology & topo = moved.emplace(sub, subs.topology(sub)).first->second;
        const TopologyKind kind = is_node_breaker_after(sections, grid, sub) ? TopologyKind::NODE_BREAKER : TopologyKind::BUS_BREAKER;
        new_kind.emplace(sub, kind);
        if(topo.kind() == kind) continue;
        changed.insert(sub);
        // (its sections keep the buses its switches give them, before these move)
        if(kind == TopologyKind::BUS_BREAKER) topo.set_kind(kind);
    }
    for(const GridDelta::Section & s : sections){
        if(s.kind != GridDelta::SWITCH && s.kind != GridDelta::BUSBAR_SECTION) continue;
        for(std::size_t e = 0; e < s.nb_entries(); ++e){
            const int id = element_of(s, e);
            const int value = cell_of(s, e).a;
            const int sub = all[static_cast<std::size_t>(s.kind)]->subid(grid, id, 1);
            SubstationTopology & topo = moved.at(sub);
            if(s.kind == GridDelta::SWITCH){
                if(topo.is_open(subs.switch_local(id)) != (value != 0)){
                    topo.set_open(subs.switch_local(id), value != 0);
                    changed.insert(sub);
                }
            }else if(new_kind.at(sub) == TopologyKind::BUS_BREAKER && topo.bbs_bus(subs.bbs_local(id)) != value){
                topo.keep_bbs_bus(subs.bbs_local(id), value);
                changed.insert(sub);
            }
        }
    }
    for(const auto & el : new_kind){
        if(changed.count(el.first) == 0){
            moved.erase(el.first);
            continue;
        }
        if(el.second != TopologyKind::NODE_BREAKER) continue;
        SubstationTopology & topo = moved.at(el.first);
        topo.set_kind(el.second);  // refused without nodes
        if(!topo.labels_ready()) topo.label(header.n_busbar_per_sub, el.first);
    }

    // the statuses and the busbars the delta gives, end by end (the global status of a branch
    // follows its ends, or is written after)
    std::map<GridDeltaAccess::TerminalKey, std::pair<int, int> > given;  // terminal -> status, bus (as they are where the delta does not say)
    for(const GridDelta::Section & s : sections){
        const FieldMeta & field = all[static_cast<std::size_t>(s.kind)]->fields[static_cast<std::size_t>(s.field)];
        const int ends = connection_ends(s.kind, field);
        if(ends != 1 && ends != 2) continue;
        const TerminalKind term = terminal_of(s.kind, ends);
        for(std::size_t e = 0; e < s.nb_entries(); ++e){
            const int id = element_of(s, e);
            if(GridDeltaAccess::follows_switches(grid, term, id, &moved)) continue;
            const auto it = given.emplace(GridDeltaAccess::terminal_key(term, id), GridDeltaAccess::connection(grid, term, id)).first;
            const int value = cell_of(s, e).a;
            if(is_status(field)) it->second.first = value;
            else it->second.second = bus_of(GridDeltaAccess::sub_of(grid, term, id), value, header.n_sub);
        }
    }
    for(const auto & el : given){
        wished.emplace(el.first, GridModelBusId(el.second.first == ST_OFF ? GenericContainer::_deactivated_bus_id : el.second.second));
    }
}

// the statuses of a branch that the delta gives part of (its own when `global_given`), the switches
// having given the rest: made to agree, as the containers do (see TwoSidesContainer): an end that
// is off takes the other with it when they are synchronised, and the branch is off with its two ends
void settle_branch_status(const LSGrid & grid, int kind, int id, bool global_given, Row & row)
{
    const bool of_line = kind == GridDelta::LINE, of_trafo = kind == GridDelta::TRAFO;
    const bool synch = of_line ? grid.get_lines().get_synch_status_both_side()
                               : (of_trafo ? grid.get_trafos().get_synch_status_both_side() : grid.get_dclines().get_synch_status_both_side());
    const bool ignore_global = of_line ? grid.get_lines().get_ignore_status_global()
                                       : (of_trafo ? grid.get_trafos().get_ignore_status_global() : grid.get_dclines().get_ignore_status_global());
    const auto switch_off = [&](int field, int side){
        if(row[static_cast<std::size_t>(field)].a != ST_ON) return;
        // (it comes back with what put it off, as after a projection)
        row[static_cast<std::size_t>(field)].a = GridDeltaAccess::follows_switches(grid, terminal_of(kind, side), id, nullptr) ? ST_OFF : ST_OFF_FOR_NOW;
    };
    const bool branch_off = global_given && !ignore_global && row[BF_STATUS].a == 0;
    const bool one_off = row[BF_STATUS1].a != ST_ON || row[BF_STATUS2].a != ST_ON;
    if(branch_off || (synch && one_off)){
        switch_off(BF_STATUS1, 1);
        switch_off(BF_STATUS2, 2);
    }
    row[BF_STATUS].a = ignore_global || row[BF_STATUS1].a == ST_ON || row[BF_STATUS2].a == ST_ON;
}

}  // namespace

void GridDelta::apply(LSGrid & grid, bool names_robust) const
{
    // everything is checked before anything is written
    _check_target(grid, names_robust);
    if(sections_.empty()) return;
    const auto & all = kinds();

    // per kind, the elements the delta touches, and what each must end with: its own values,
    // read before anything is written, with the delta's on top
    std::array<std::vector<int>, NB_KINDS> touched;
    std::array<std::vector<Row>, NB_KINDS> desired;
    std::array<std::vector<int>, NB_KINDS> slot;  // element -> index in touched / desired, -1 if not touched
    for(const Section & s : sections_){
        const std::size_t kind = static_cast<std::size_t>(s.kind);
        if(slot[kind].empty()) slot[kind].assign(static_cast<std::size_t>(header_.counts[kind]), -1);
        for(std::size_t e = 0; e < s.nb_entries(); ++e){
            const int id = element_of(s, e);
            if(slot[kind][static_cast<std::size_t>(id)] >= 0) continue;
            slot[kind][static_cast<std::size_t>(id)] = static_cast<int>(touched[kind].size());
            touched[kind].push_back(id);
        }
    }
    for(std::size_t kind = 0; kind < all.size(); ++kind){
        desired[kind].resize(touched[kind].size());
        for(std::size_t t = 0; t < touched[kind].size(); ++t) all[kind]->read(grid, touched[kind][t], desired[kind][t]);
    }
    const auto put_delta_on_top = [&](){
        for(const Section & s : sections_){
            const std::size_t kind = static_cast<std::size_t>(s.kind);
            for(std::size_t e = 0; e < s.nb_entries(); ++e){
                const int t = slot[kind][static_cast<std::size_t>(element_of(s, e))];
                desired[kind][static_cast<std::size_t>(t)][static_cast<std::size_t>(s.field)] = cell_of(s, e);
            }
        }
    };
    put_delta_on_top();
    // a position, a count or a mode the element cannot take is refused by its setter, by
    // which time the earlier fields are on the grid: refused here, the grid is still as it was
    for(std::size_t kind = 0; kind < all.size(); ++kind){
        for(std::size_t t = 0; t < touched[kind].size(); ++t){
            const std::string refusal = all[kind]->refusal(grid, touched[kind][t], desired[kind][t]);
            if(!refusal.empty()){
                throw_delta("apply: " + where(static_cast<int>(kind), touched[kind][t]) + " cannot be given " + refusal);
            }
        }
    }

    // the switches: the substations of the delta, and the ends it moves that follow none (what
    // cannot be done is refused here too)
    GridDeltaAccess::MovedTopologies moved;
    GridDeltaAccess::WishedBuses wished;
    if(header_.has_detailed_topology) topology_changes(header_, sections_, grid, moved, wished);

    // exact: every change counts, whatever the grid's tolerance (put back on the way out)
    SetpointTolGuard guard(grid, 0.);
    if(!moved.empty()){
        // Projected once, all together. What an element must end with is read again: a projection
        // moves it, and changes more with that (the droop of an HVDC line without one of its
        // stations, the bound of a unit it reconnects). Without a substation that changes, the
        // statuses and buses of the delta are written as any other, below.
        GridDeltaAccess::set_topologies(grid, moved, wished);
        Row now;
        for(std::size_t kind = 0; kind < all.size(); ++kind){
            const KindDef & def = *all[kind];
            for(std::size_t t = 0; t < touched[kind].size(); ++t){
                def.read(grid, touched[kind][t], now);
                desired[kind][t] = now;
            }
        }
        put_delta_on_top();
    }
    if(header_.has_detailed_topology){
        // a branch the delta gives part of the statuses of, and the switches the rest
        for(const int kind : {static_cast<int>(LINE), static_cast<int>(TRAFO), static_cast<int>(DCLINE)}){
            std::vector<int> given(touched[static_cast<std::size_t>(kind)].size(), 0);  // bit 0: the branch, 1 and 2: its ends
            for(const Section & s : sections_){
                if(s.kind != kind || s.field < BF_STATUS || s.field > BF_STATUS2) continue;
                for(std::size_t e = 0; e < s.nb_entries(); ++e){
                    given[static_cast<std::size_t>(slot[static_cast<std::size_t>(kind)][static_cast<std::size_t>(element_of(s, e))])] |=
                        1 << (s.field - BF_STATUS);
                }
            }
            for(std::size_t t = 0; t < given.size(); ++t){
                if(given[t] != 0 && given[t] != 7){
                    settle_branch_status(grid, kind, touched[static_cast<std::size_t>(kind)][t], (given[t] & 1) != 0,
                                         desired[static_cast<std::size_t>(kind)][t]);
                }
            }
        }
    }
    if(!desired[DCLINE].empty()){
        // a droop off until its two stations are there: on if they are
        const KindDef & def = *all[DCLINE];
        const std::size_t f_droop = static_cast<std::size_t>(def.index("droop_enabled"));
        for(Row & row : desired[DCLINE]){
            if(row[f_droop].a == ST_OFF_FOR_NOW && row[BF_STATUS1].a == ST_ON && row[BF_STATUS2].a == ST_ON) row[f_droop].a = ST_ON;
        }
    }
    // a delta gives buses: nothing of it is translated into switches
    LSGrid::BusActionScope bus_actions(grid, false);
    Row current;
    for(int phase = 0; phase < NB_PHASES; ++phase){
        for(std::size_t kind = 0; kind < all.size(); ++kind){
            const KindDef & def = *all[kind];
            if(touched[kind].empty()) continue;
            for(std::size_t f = 0; f < def.fields.size(); ++f){
                const FieldMeta & meta = def.fields[f];
                if(meta.phase != phase || meta.leader != static_cast<int>(f)) continue;
                if(!def.writers[f]) continue;  // the switches: already there
                // the elements where this field, or one its writer writes with it, is not yet
                // what it must be (read now: an earlier writer may have changed it)
                std::vector<int> ids;
                Rows rows;
                for(std::size_t t = 0; t < touched[kind].size(); ++t){
                    def.read(grid, touched[kind][t], current);
                    bool differs = false;
                    for(std::size_t g = f; g < def.fields.size() && !differs; ++g){
                        if(def.fields[g].leader != static_cast<int>(f)) continue;
                        differs = !same_cell(def.fields[g].vtype, current[g], desired[kind][t][g]);
                    }
                    if(differs){
                        ids.push_back(touched[kind][t]);
                        rows.push_back(&desired[kind][t]);
                    }
                }
                if(!ids.empty()) def.writers[f](grid, ids, rows);
            }
        }
    }

    bus_actions.commit();
    if(header_.has_detailed_topology){
        // what the bus actions above, reconciled one by one, cannot tell: the ends that a later
        // projection puts back, and the substations that keep their switches although an element
        // is not where these lead (the delta then says both)
        const std::size_t f_kind = static_cast<std::size_t>(all[SUBSTATION]->index("topology_kind"));
        const std::size_t f_cut_off = static_cast<std::size_t>(all[SUBSTATION]->index("cut_off"));
        std::vector<bool> given_kind(touched[SUBSTATION].size(), false);
        for(const Section & s : sections_){
            if(s.kind != SUBSTATION || s.field != static_cast<int>(f_kind)) continue;
            for(std::size_t e = 0; e < s.nb_entries(); ++e) given_kind[static_cast<std::size_t>(slot[SUBSTATION][static_cast<std::size_t>(element_of(s, e))])] = true;
        }
        for(std::size_t t = 0; t < touched[SUBSTATION].size(); ++t){
            const int sub_id = touched[SUBSTATION][t];
            Row & row = desired[SUBSTATION][t];
            // (a kind the delta does not give is what the bus actions left)
            if(!given_kind[t]) row[f_kind].a = static_cast<int>(grid.get_substations().topology(sub_id).kind());
            else if(row[f_kind].a == static_cast<int>(TopologyKind::NODE_BREAKER)) GridDeltaAccess::follow_switches_again(grid, sub_id);
            GridDeltaAccess::set_cut_off(grid, sub_id, row[f_cut_off].a != 0);
        }
        // the bus a section keeps: nothing where the switches say it, and not given yet where the bus
        // actions took the substation off its switches
        for(std::size_t t = 0; t < touched[BUSBAR_SECTION].size(); ++t){
            const int bbs_id = touched[BUSBAR_SECTION][t];
            if(grid.get_substations().topology(grid.get_substations().bbs_sub(bbs_id)).follows_switches()){
                all[BUSBAR_SECTION]->read(grid, bbs_id, desired[BUSBAR_SECTION][t]);
            }else{
                GridDeltaAccess::keep_bbs_bus(grid, bbs_id, desired[BUSBAR_SECTION][t][0].a);
            }
        }
        for(std::size_t kind = 0; kind < all.size(); ++kind){
            const KindDef & def = *all[kind];
            for(std::size_t f = 0; f < def.fields.size(); ++f){
                const int ends = connection_ends(static_cast<int>(kind), def.fields[f]);
                if(!is_status(def.fields[f]) || (ends != 1 && ends != 2)) continue;
                for(std::size_t t = 0; t < touched[kind].size(); ++t){
                    const TerminalKind term = terminal_of(static_cast<int>(kind), ends);
                    Cell & status = desired[kind][t][f];
                    // (an end on its switches is where they put it: nothing to remember)
                    if(status.a == ST_OFF_FOR_NOW && GridDeltaAccess::follows_switches(grid, term, touched[kind][t], nullptr)) status.a = ST_OFF;
                    GridDeltaAccess::set_held_off(grid, term, touched[kind][t], status.a == ST_OFF_FOR_NOW);
                }
            }
        }
    }

    // every touched element now holds what it must: a field a setter could not reach (or one
    // a later setter changed back) is a bug of the table above, not of the caller
    for(std::size_t kind = 0; kind < all.size(); ++kind){
        const KindDef & def = *all[kind];
        for(std::size_t t = 0; t < touched[kind].size(); ++t){
            def.read(grid, touched[kind][t], current);
            for(std::size_t f = 0; f < def.fields.size(); ++f){
                if(!same_cell(def.fields[f].vtype, current[f], desired[kind][t][f])){
                    throw_delta("apply: the field '" + def.fields[f].name + "' of " + where(static_cast<int>(kind), touched[kind][t]) +
                                " could not be given the value of the delta: the grid was left partly modified.");
                }
            }
        }
    }
}

}  // namespace ls2g
