// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#include "OuterRowView.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "LSGrid.hpp"
#include "BaseOuterLoop.hpp"

namespace ls2g {

// out-of-class definition: the C++14 build odr-uses it (vector::assign takes a const reference)
constexpr int OuterRowView::Units::GRID_BUS;

namespace {

void overlay_targets(std::vector<real_type> & row, const std::vector<real_type> & moved)
{
    for (std::size_t k = 0; k < moved.size(); ++k) {
        if (std::isnan(moved[k])) continue;
        if (row.size() < moved.size()) row.resize(moved.size(), std::numeric_limits<real_type>::quiet_NaN());
        row[k] = moved[k];
    }
}

}  // namespace

void OuterRowView::take_moved_targets(const std::vector<real_type> & gen_target_p,
                                      const std::vector<real_type> & storage_target_p,
                                      const std::vector<real_type> & load_target_p,
                                      const std::vector<real_type> & sgen_target_p)
{
    overlay_targets(gens.target_p, gen_target_p);
    overlay_targets(storages.target_p, storage_target_p);
    overlay_targets(loads.target_p, load_target_p);
    overlay_targets(sgens.target_p, sgen_target_p);
}

const SolverBusLayout & OuterGridView::layout() const
{
    return (row_ != nullptr && row_->layout != nullptr) ? *row_->layout : grid_.get_ac_layout();
}

const SolverBusIdVect & OuterGridView::id_me_to_solver() const { return layout().id_me_to_solver; }

const GlobalBusIdVect & OuterGridView::id_solver_to_me() const { return layout().id_solver_to_me; }

bool OuterGridView::is_masked(int bus_solver) const
{
    const std::vector<int> * m = masked();
    return m != nullptr && std::binary_search(m->begin(), m->end(), bus_solver);
}

bool OuterGridView::control_suspended(TerminalKind unit, int el_id) const
{
    return row_ != nullptr && row_->suspended != nullptr &&
           std::binary_search(row_->suspended->begin(), row_->suspended->end(), std::make_pair(unit, el_id));
}

bool OuterGridView::controller_out(int ctrl_pos) const
{
    return row_ != nullptr && row_->tripped_controllers != nullptr &&
           std::binary_search(row_->tripped_controllers->begin(), row_->tripped_controllers->end(), ctrl_pos);
}

bool OuterGridView::_value(const std::vector<real_type> & v, int id, real_type & res)
{
    if (id < 0 || static_cast<std::size_t>(id) >= v.size()) return false;
    const real_type x = v[static_cast<std::size_t>(id)];
    if (std::isnan(x)) return false;
    res = x;
    return true;
}

namespace {

// the solver bus of a grid bus, -1 when it is not solved
int to_solver(const SolverBusIdVect & id_me_to_solver, int bus_me)
{
    if (bus_me < 0 || bus_me >= static_cast<int>(id_me_to_solver.size())) return -1;
    const int b = id_me_to_solver[bus_me].cast_int();
    return b == BaseConstants::_deactivated_bus_id ? -1 : b;
}

// whether an element of `container` is connected in a row with these overrides
template<class Container>
bool element_on(const Container & container, const OuterRowView::Units * u, int id)
{
    if (id < 0 || id >= container.nb()) return false;
    if (u != nullptr) {
        if (static_cast<std::size_t>(id) < u->off.size() && u->off[static_cast<std::size_t>(id)] != 0) return false;
        // a placed element is on, whatever the grid says
        if (static_cast<std::size_t>(id) < u->bus_solver.size() &&
            u->bus_solver[static_cast<std::size_t>(id)] != OuterRowView::Units::GRID_BUS) return true;
    }
    return container.get_status()[id];
}

template<class Container>
int element_bus_solver(const Container & container, const OuterRowView::Units * u, int id,
                    const SolverBusIdVect & id_me_to_solver)
{
    if (!element_on(container, u, id)) return -1;
    if (u != nullptr && static_cast<std::size_t>(id) < u->bus_solver.size()) {
        const int placed = u->bus_solver[static_cast<std::size_t>(id)];
        if (placed != OuterRowView::Units::GRID_BUS) return placed;
    }
    return to_solver(id_me_to_solver, container.get_bus_id()(id).cast_int());
}

}  // namespace

int OuterGridView::bus_solver(int bus_me) const { return to_solver(id_me_to_solver(), bus_me); }

// ----- generators ----------------------------------------------------------------------

bool OuterGridView::gen_on(int gen_id) const
{
    return element_on(grid_.get_generators(), row_ != nullptr ? &row_->gens : nullptr, gen_id);
}

real_type OuterGridView::sn_mva() const
{
    return grid_.get_sn_mva();
}

int OuterGridView::gen_bus_solver(int gen_id) const
{
    return element_bus_solver(grid_.get_generators(), row_ != nullptr ? &row_->gens : nullptr, gen_id, id_me_to_solver());
}

int OuterGridView::gen_bus_grid(int gen_id) const
{
    if (!gen_on(gen_id)) return -1;
    const int placed = _placed(row_ != nullptr ? &row_->gens : nullptr, gen_id);
    if (placed == OuterRowView::Units::GRID_BUS) return grid_.get_generators().get_bus_id()(gen_id).cast_int();
    const GlobalBusIdVect & to_me = id_solver_to_me();
    return (placed >= 0 && placed < static_cast<int>(to_me.size())) ? to_me[placed].cast_int() : -1;
}

bool OuterGridView::gen_is_local_voltage_controller(int gen_id) const
{
    return gen_on(gen_id) && grid_.get_generators().would_be_local_voltage_controller(gen_id) &&
           !control_suspended(TerminalKind::GEN, gen_id);
}

real_type OuterGridView::gen_target_p(int gen_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->gens.target_p, gen_id, res)) return res;
    return grid_.get_generators().get_target_p()(gen_id);
}

bool OuterGridView::row_sets_gen_target_p(int gen_id) const
{
    real_type res;
    return row_ != nullptr && _value(row_->gens.target_p, gen_id, res);
}

real_type OuterGridView::gen_target_vm(int gen_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->gens.target_vm, gen_id, res)) return res;
    return grid_.get_generators().get_target_vm_pu(gen_id);
}

real_type OuterGridView::gen_slack_weight(int gen_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->gens.slack_weight, gen_id, res)) return res;
    return grid_.get_generators().get_join_slack_weight(gen_id);
}

real_type OuterGridView::gen_target_p_override(const std::vector<real_type> & loops, int gen_id) const
{
    real_type res;
    if (_value(loops, gen_id, res)) return res;
    if (row_ != nullptr && _value(row_->gens.target_p, gen_id, res)) return res;
    return std::numeric_limits<real_type>::quiet_NaN();
}

bool OuterGridView::hvdc_on(int hvdc_id) const
{
    if (row_ == nullptr || static_cast<std::size_t>(hvdc_id) >= row_->hvdc_off.size()) return true;
    return row_->hvdc_off[static_cast<std::size_t>(hvdc_id)] == 0;
}

// ----- storage units -------------------------------------------------------------------

bool OuterGridView::storage_on(int storage_id) const
{
    return element_on(grid_.get_storages(), row_ != nullptr ? &row_->storages : nullptr, storage_id);
}

int OuterGridView::storage_bus_solver(int storage_id) const
{
    return element_bus_solver(grid_.get_storages(), row_ != nullptr ? &row_->storages : nullptr, storage_id, id_me_to_solver());
}

bool OuterGridView::storage_is_local_voltage_controller(int storage_id) const
{
    return storage_on(storage_id) && grid_.get_storages().would_be_local_voltage_controller(storage_id) &&
           !control_suspended(TerminalKind::STORAGE, storage_id);
}

real_type OuterGridView::storage_slack_weight(int storage_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->storages.slack_weight, storage_id, res)) return res;
    return grid_.get_storages().get_join_slack_weight(storage_id);
}

real_type OuterGridView::storage_target_p(int storage_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->storages.target_p, storage_id, res)) return res;
    return grid_.get_storages().get_target_p()(storage_id);
}

bool OuterGridView::row_sets_storage_target_p(int storage_id) const
{
    real_type res;
    return row_ != nullptr && _value(row_->storages.target_p, storage_id, res);
}

real_type OuterGridView::storage_target_vm(int storage_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->storages.target_vm, storage_id, res)) return res;
    return grid_.get_storages().get_target_vm_pu(storage_id);
}

// ----- loads ---------------------------------------------------------------------------

bool OuterGridView::load_on(int load_id) const
{
    return element_on(grid_.get_loads(), row_ != nullptr ? &row_->loads : nullptr, load_id);
}

int OuterGridView::load_bus_solver(int load_id) const
{
    return element_bus_solver(grid_.get_loads(), row_ != nullptr ? &row_->loads : nullptr, load_id, id_me_to_solver());
}

real_type OuterGridView::load_target_q(int load_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->loads.target_q, load_id, res)) return res;
    return grid_.get_loads().get_target_q()(load_id);
}

real_type OuterGridView::load_target_p(int load_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->loads.target_p, load_id, res)) return res;
    return grid_.get_loads().get_target_p()(load_id);
}

bool OuterGridView::row_sets_load_target_p(int load_id) const
{
    real_type res;
    return row_ != nullptr && _value(row_->loads.target_p, load_id, res);
}

real_type OuterGridView::load_slack_weight(int load_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->loads.slack_weight, load_id, res)) return res;
    return grid_.get_loads().get_join_slack_weight(load_id);
}

// ----- static generators ---------------------------------------------------------------

bool OuterGridView::sgen_on(int sgen_id) const
{
    return element_on(grid_.get_static_generators(), row_ != nullptr ? &row_->sgens : nullptr, sgen_id);
}

int OuterGridView::sgen_bus_solver(int sgen_id) const
{
    return element_bus_solver(grid_.get_static_generators(), row_ != nullptr ? &row_->sgens : nullptr, sgen_id,
                           id_me_to_solver());
}

real_type OuterGridView::sgen_target_p(int sgen_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->sgens.target_p, sgen_id, res)) return res;
    return grid_.get_static_generators().get_target_p()(sgen_id);
}

bool OuterGridView::row_sets_sgen_target_p(int sgen_id) const
{
    real_type res;
    return row_ != nullptr && _value(row_->sgens.target_p, sgen_id, res);
}

real_type OuterGridView::sgen_slack_weight(int sgen_id) const
{
    real_type res;
    if (row_ != nullptr && _value(row_->sgens.slack_weight, sgen_id, res)) return res;
    return grid_.get_static_generators().get_join_slack_weight(sgen_id);
}

// ----- a unit that can join, whatever its family ---------------------------------------

namespace {
// `fun` called on the container of `kind`
template<class Fun>
auto on_container(const LSGrid & grid, slack_redistribution::UnitKind kind, Fun fun) -> decltype(fun(grid.get_generators()))
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return fun(grid.get_generators());
        case UnitKind::STORAGE: return fun(grid.get_storages());
        case UnitKind::LOAD: return fun(grid.get_loads());
        default: return fun(grid.get_static_generators());
    }
}
}  // namespace

int OuterGridView::nb_units(slack_redistribution::UnitKind kind) const
{
    return on_container(grid_, kind, [](const auto & c){ return static_cast<int>(c.nb()); });
}

bool OuterGridView::unit_on(slack_redistribution::UnitKind kind, int el_id) const
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return gen_on(el_id);
        case UnitKind::STORAGE: return storage_on(el_id);
        case UnitKind::LOAD: return load_on(el_id);
        default: return sgen_on(el_id);
    }
}

int OuterGridView::unit_bus_solver(slack_redistribution::UnitKind kind, int el_id) const
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return gen_bus_solver(el_id);
        case UnitKind::STORAGE: return storage_bus_solver(el_id);
        case UnitKind::LOAD: return load_bus_solver(el_id);
        default: return sgen_bus_solver(el_id);
    }
}

real_type OuterGridView::unit_target_p(slack_redistribution::UnitKind kind, int el_id) const
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return gen_target_p(el_id);
        case UnitKind::STORAGE: return storage_target_p(el_id);
        case UnitKind::LOAD: return load_target_p(el_id);
        default: return sgen_target_p(el_id);
    }
}

bool OuterGridView::row_sets_unit_target_p(slack_redistribution::UnitKind kind, int el_id) const
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return row_sets_gen_target_p(el_id);
        case UnitKind::STORAGE: return row_sets_storage_target_p(el_id);
        case UnitKind::LOAD: return row_sets_load_target_p(el_id);
        default: return row_sets_sgen_target_p(el_id);
    }
}

real_type OuterGridView::unit_slack_weight(slack_redistribution::UnitKind kind, int el_id) const
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return gen_slack_weight(el_id);
        case UnitKind::STORAGE: return storage_slack_weight(el_id);
        case UnitKind::LOAD: return load_slack_weight(el_id);
        default: return sgen_slack_weight(el_id);
    }
}

real_type OuterGridView::unit_min_p(slack_redistribution::UnitKind kind, int el_id) const
{
    return on_container(grid_, kind, [el_id](const auto & c){ return c.get_min_p(el_id); });
}

real_type OuterGridView::unit_max_p(slack_redistribution::UnitKind kind, int el_id) const
{
    return on_container(grid_, kind, [el_id](const auto & c){ return c.get_max_p(el_id); });
}

bool OuterGridView::unit_can_join(slack_redistribution::UnitKind kind, int el_id) const
{
    return on_container(grid_, kind, [el_id](const auto & c){ return c.get_slack_participation().can_join(el_id); });
}

bool OuterGridView::unit_held(slack_redistribution::UnitKind kind, int el_id) const
{
    return on_container(grid_, kind, [el_id](const auto & c){ return c.get_slack_participation().is_held(el_id); });
}

int OuterGridView::unit_bus_grid_base(slack_redistribution::UnitKind kind, int el_id) const
{
    return on_container(grid_, kind, [el_id](const auto & c){ return c.get_bus_id()(el_id).cast_int(); });
}

// ----- branches ------------------------------------------------------------------------

namespace {

// one side of a branch in a row: -1 when that side is open or its bus is not solved
template<class Container>
int branch_side(const Container & branches, const std::vector<int> & row_bus, int el, int side,
                const SolverBusIdVect & id_me_to_solver)
{
    if (static_cast<std::size_t>(el) < row_bus.size()) {
        const int moved = row_bus[static_cast<std::size_t>(el)];
        if (moved != OuterRowView::Units::GRID_BUS) return moved < 0 ? -1 : moved;
    }
    const bool on = side == 1 ? branches.get_status_side_1()[el] : branches.get_status_side_2()[el];
    if (!on) return -1;
    const int bus_me = (side == 1 ? branches.get_bus_side_1(el) : branches.get_bus_side_2(el)).cast_int();
    return to_solver(id_me_to_solver, bus_me);
}

template<class Container>
bool branch_closed(const Container & branches, const OuterRowView::Branches * b, int el,
                   const SolverBusIdVect & id_me_to_solver, int & bus1, int & bus2)
{
    bus1 = bus2 = -1;
    if (el < 0 || el >= branches.nb()) return false;
    static const std::vector<int> none;
    if (b != nullptr && static_cast<std::size_t>(el) < b->off.size() && b->off[static_cast<std::size_t>(el)] != 0) return false;
    // a row that moves an end reconnects the branch there, whatever the grid's global status
    const bool moved = b != nullptr &&
        ((static_cast<std::size_t>(el) < b->bus1_solver.size() && b->bus1_solver[static_cast<std::size_t>(el)] != OuterRowView::Units::GRID_BUS) ||
         (static_cast<std::size_t>(el) < b->bus2_solver.size() && b->bus2_solver[static_cast<std::size_t>(el)] != OuterRowView::Units::GRID_BUS));
    if (!moved && !branches.get_status_global()[el]) return false;
    bus1 = branch_side(branches, b != nullptr ? b->bus1_solver : none, el, 1, id_me_to_solver);
    bus2 = branch_side(branches, b != nullptr ? b->bus2_solver : none, el, 2, id_me_to_solver);
    return bus1 >= 0 && bus2 >= 0;
}

}  // namespace

bool OuterGridView::line_closed(int line_id, int & bus1_solver, int & bus2_solver) const
{
    return branch_closed(grid_.get_lines(), row_ != nullptr ? &row_->lines : nullptr, line_id,
                         id_me_to_solver(), bus1_solver, bus2_solver);
}

std::array<cplx_type, 4> OuterGridView::trafo_block(int trafo_id) const
{
    const auto * moved = row_ != nullptr ? row_->moved_trafo_blocks : nullptr;
    if (moved != nullptr) {
        const auto it = std::lower_bound(moved->begin(), moved->end(), trafo_id,
            [](const std::pair<int, std::array<cplx_type, 4> > & e, int t) { return e.first < t; });
        if (it != moved->end() && it->first == trafo_id) return it->second;
    }
    const TrafoContainer & trafos = grid_.get_trafos();
    return {trafos.yac_eff_11()(trafo_id), trafos.yac_eff_12()(trafo_id),
            trafos.yac_eff_21()(trafo_id), trafos.yac_eff_22()(trafo_id)};
}

bool OuterGridView::trafo_closed(int trafo_id, int & bus1_solver, int & bus2_solver) const
{
    return branch_closed(grid_.get_trafos(), row_ != nullptr ? &row_->trafos : nullptr, trafo_id,
                         id_me_to_solver(), bus1_solver, bus2_solver);
}

// ----- OuterInjections ----------------------------------------------------------------

real_type OuterInjections::gen_target_p_in_force(const OuterGridView & view, int gen_id) const
{
    if (gen_id >= 0 && static_cast<std::size_t>(gen_id) < gen_target_p.size() &&
        !std::isnan(gen_target_p[static_cast<std::size_t>(gen_id)])) {
        return gen_target_p[static_cast<std::size_t>(gen_id)];
    }
    return view.gen_target_p(gen_id);
}

real_type OuterInjections::storage_target_p_in_force(const OuterGridView & view, int storage_id) const
{
    if (storage_id >= 0 && static_cast<std::size_t>(storage_id) < storage_target_p.size() &&
        !std::isnan(storage_target_p[static_cast<std::size_t>(storage_id)])) {
        return storage_target_p[static_cast<std::size_t>(storage_id)];
    }
    return view.storage_target_p(storage_id);
}

namespace {
real_type target_in_force(const std::vector<real_type> & moved, int el_id, real_type own)
{
    if (el_id >= 0 && static_cast<std::size_t>(el_id) < moved.size() && !std::isnan(moved[static_cast<std::size_t>(el_id)])) {
        return moved[static_cast<std::size_t>(el_id)];
    }
    return own;
}
}  // namespace

real_type OuterInjections::load_target_p_in_force(const OuterGridView & view, int load_id) const
{
    return target_in_force(load_target_p, load_id, view.load_target_p(load_id));
}

real_type OuterInjections::sgen_target_p_in_force(const OuterGridView & view, int sgen_id) const
{
    return target_in_force(sgen_target_p, sgen_id, view.sgen_target_p(sgen_id));
}

const std::vector<real_type> & OuterInjections::unit_target_p(slack_redistribution::UnitKind kind) const
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return gen_target_p;
        case UnitKind::STORAGE: return storage_target_p;
        case UnitKind::LOAD: return load_target_p;
        default: return sgen_target_p;
    }
}

real_type OuterInjections::unit_injection_in_force(const OuterGridView & view, slack_redistribution::UnitKind kind,
                                                   int el_id) const
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return gen_target_p_in_force(view, el_id);
        case UnitKind::STORAGE: return -storage_target_p_in_force(view, el_id);
        case UnitKind::LOAD: return -load_target_p_in_force(view, el_id);
        default: return sgen_target_p_in_force(view, el_id);
    }
}

real_type OuterInjections::move_unit_injection(const OuterGridView & view, slack_redistribution::UnitKind kind,
                                               int el_id, int bus_solver, real_type injection_mw)
{
    using slack_redistribution::UnitKind;
    switch (kind) {
        case UnitKind::GENERATOR: return move_gen_target_p(view, el_id, bus_solver, injection_mw);
        case UnitKind::STORAGE: return move_storage_target_p(view, el_id, bus_solver, -injection_mw);
        case UnitKind::LOAD: return move_load_target_p(view, el_id, bus_solver, -injection_mw);
        default: return move_sgen_target_p(view, el_id, bus_solver, injection_mw);
    }
}

real_type OuterInjections::move_load_target_p(const OuterGridView & view, int load_id, int bus_solver, real_type mw)
{
    const LSGrid & grid = view.grid();
    if (load_target_p.empty()) {
        load_target_p.assign(static_cast<std::size_t>(grid.get_loads().nb()), std::numeric_limits<real_type>::quiet_NaN());
    }
    // load convention: the injection moves the other way. Its reactive target stays (a load's
    // Q follows nothing)
    const real_type delta = load_target_p_in_force(view, load_id) - mw;
    load_target_p[static_cast<std::size_t>(load_id)] = mw;
    _add_injection(bus_solver, cplx_type(delta / grid.get_sn_mva(), 0.));
    return delta;
}

real_type OuterInjections::move_sgen_target_p(const OuterGridView & view, int sgen_id, int bus_solver, real_type mw)
{
    const LSGrid & grid = view.grid();
    if (sgen_target_p.empty()) {
        sgen_target_p.assign(static_cast<std::size_t>(grid.get_static_generators().nb()),
                             std::numeric_limits<real_type>::quiet_NaN());
    }
    const real_type delta = mw - sgen_target_p_in_force(view, sgen_id);
    sgen_target_p[static_cast<std::size_t>(sgen_id)] = mw;
    _add_injection(bus_solver, cplx_type(delta / grid.get_sn_mva(), 0.));
    return delta;
}

void OuterInjections::_add_injection(int bus_solver, const cplx_type & ds)
{
    if (ds == cplx_type(0., 0.)) return;
    (*Sbus)(bus_solver) += ds;
    if (Sbus_target != nullptr) (*Sbus_target)(bus_solver) += ds;
}

real_type OuterInjections::move_gen_target_p(const OuterGridView & view, int gen_id, int bus_solver, real_type mw)
{
    const LSGrid & grid = view.grid();
    const real_type sn_mva = grid.get_sn_mva();
    if (gen_target_p.empty()) {
        gen_target_p.assign(static_cast<std::size_t>(grid.get_generators().nb()), std::numeric_limits<real_type>::quiet_NaN());
    }
    const real_type delta = mw - gen_target_p_in_force(view, gen_id);
    cplx_type ds = {delta / sn_mva, 0.};
    const bool pq = !grid.get_generators().is_regulator_on(gen_id) || view.control_suspended(TerminalKind::GEN, gen_id);
    const real_type q_before = pq ? grid.gen_target_q_at_outer_target(
        gen_id, view.gen_target_p_override(gen_target_p, gen_id)) : 0.;
    gen_target_p[static_cast<std::size_t>(gen_id)] = mw;
    if (pq) ds += cplx_type(0., (grid.gen_target_q_at_outer_target(
        gen_id, view.gen_target_p_override(gen_target_p, gen_id)) - q_before) / sn_mva);
    _add_injection(bus_solver, ds);
    return delta;
}

real_type OuterInjections::move_storage_target_p(const OuterGridView & view, int storage_id, int bus_solver, real_type mw)
{
    const LSGrid & grid = view.grid();
    if (storage_target_p.empty()) {
        storage_target_p.assign(static_cast<std::size_t>(grid.get_storages().nb()), std::numeric_limits<real_type>::quiet_NaN());
    }
    // load convention: the injection moves the other way
    const real_type delta = storage_target_p_in_force(view, storage_id) - mw;
    storage_target_p[static_cast<std::size_t>(storage_id)] = mw;
    _add_injection(bus_solver, cplx_type(delta / grid.get_sn_mva(), 0.));
    return delta;
}

}  // namespace ls2g
