// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// slack_redistribution::prebalance_active_power is OpenLoadFlow's GenerationActivePowerDistributionStep:
// share a mismatch by weight, clamp each unit to [min_p, max_p], a clamped unit leaves the
// pool and what it could not take is shared again. Pure function: tested on its own.

#include <cmath>
#include <limits>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "element_container/SlackRedistribution.hpp"
#include "LSGrid.hpp"

using ls2g::real_type;
using ls2g::slack_redistribution::Participant;
using ls2g::slack_redistribution::Report;
using ls2g::slack_redistribution::UnitKind;
using ls2g::slack_redistribution::prebalance_active_power;
using ls2g::slack_redistribution::default_eps_mw;

namespace {

const real_type NaN = std::numeric_limits<real_type>::quiet_NaN();

Participant unit(int id, real_type inj, real_type w, real_type min_p, real_type max_p){
    Participant p;
    p.kind = UnitKind::GENERATOR;
    p.el_id = id;
    p.bus = id;
    p.injection_mw = inj;
    p.weight = w;
    p.min_p_mw = min_p;
    p.max_p_mw = max_p;
    return p;
}

real_type total(const std::vector<real_type> & v){
    real_type s = 0.;
    for(real_type x : v) s += x;
    return s;
}

}  // namespace

TEST_CASE("prebalance_active_power: no bound, shares by weight in one round", "[slack_redistribution]"){
    std::vector<Participant> units = {unit(0, 10., 1., NaN, NaN), unit(1, 20., 3., NaN, NaN)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, 40., default_eps_mw, new_inj, sat);
    REQUIRE(rep.nb_rounds == 1);
    REQUIRE(rep.nb_saturated == 0);
    REQUIRE_FALSE(rep.all_saturated);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(20., 1e-12));
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(50., 1e-12));
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("prebalance_active_power: a saturated unit leaves the pool, the rest is shared again", "[slack_redistribution]"){
    // equal weights, 40 MW to place: 10 each, but unit 1 can only take 3 and unit 2 only 5
    std::vector<Participant> units = {unit(0, 0., 1., NaN, NaN), unit(1, 0., 1., NaN, 3.),
                                      unit(2, 0., 1., NaN, 5.), unit(3, 0., 1., NaN, NaN)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, 40., default_eps_mw, new_inj, sat);
    REQUIRE(rep.nb_saturated == 2);
    REQUIRE_FALSE(rep.all_saturated);
    CHECK(sat[1] == 1);
    CHECK(sat[2] == 1);
    CHECK(sat[0] == 0);
    CHECK(sat[3] == 0);
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(3., 1e-12));
    CHECK_THAT(new_inj[2], Catch::Matchers::WithinAbs(5., 1e-12));
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(16., 1e-12));
    CHECK_THAT(new_inj[3], Catch::Matchers::WithinAbs(16., 1e-12));
    CHECK_THAT(total(new_inj), Catch::Matchers::WithinAbs(40., 1e-12));
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("prebalance_active_power: a negative mismatch clamps at min_p", "[slack_redistribution]"){
    std::vector<Participant> units = {unit(0, 10., 1., 8., NaN), unit(1, 10., 1., NaN, NaN)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, -10., default_eps_mw, new_inj, sat);
    REQUIRE(rep.nb_saturated == 1);
    CHECK(sat[0] == 1);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(8., 1e-12));
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(2., 1e-12));
}

TEST_CASE("prebalance_active_power: a unit already beyond its bound is never moved back", "[slack_redistribution]"){
    std::vector<Participant> units = {unit(0, 12., 1., NaN, 10.), unit(1, 0., 1., NaN, NaN)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    prebalance_active_power(units, 4., default_eps_mw, new_inj, sat);
    CHECK(sat[0] == 1);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(12., 1e-12));  // not clamped DOWN to 10
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(4., 1e-12));
}

TEST_CASE("prebalance_active_power: a load is unbounded but stops at 0 MW", "[slack_redistribution]"){
    // step 3b of the slack refactor: loads join the pre-pass. In the generator convention a
    // load drawing 5 MW injects -5 MW; with no P limit, only the sign rule bounds it
    Participant load = unit(0, -5., 1., NaN, NaN);
    load.kind = UnitKind::LOAD;
    std::vector<Participant> units = {load, unit(1, 0., 1., NaN, NaN)};
    REQUIRE(ls2g::slack_redistribution::injection_sign(UnitKind::LOAD) == -1.);
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, 20., default_eps_mw, new_inj, sat);
    CHECK(sat[0] == 1);
    CHECK(rep.nb_saturated == 1);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(0., 1e-12));   // shed to 0 MW, not beyond
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(15., 1e-12));  // the rest
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("prebalance_active_power: every unit saturated keeps them all in the slack", "[slack_redistribution]"){
    std::vector<Participant> units = {unit(0, 0., 1., NaN, 1.), unit(1, 0., 1., NaN, 2.)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, 10., default_eps_mw, new_inj, sat);
    REQUIRE(rep.all_saturated);
    CHECK(rep.nb_saturated == 2);
    CHECK(sat[0] == 0);  // cleared: nobody leaves the slack
    CHECK(sat[1] == 0);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(1., 1e-12));
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(2., 1e-12));
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(7., 1e-12));
}

TEST_CASE("prebalance_active_power: every slack unit saturated keeps them in the slack, a flagged unit still moving", "[slack_redistribution]"){
    // unit 0 is the only slack unit and can take 2 MW; unit 1 is only flagged "can
    // participate": it takes the rest, but the solve cannot distribute on it
    std::vector<Participant> units = {unit(0, 30., 1., 0., 32.), unit(1, 40., 1., 0., 100.)};
    units[1].in_slack = false;
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, 10., default_eps_mw, new_inj, sat);
    REQUIRE(rep.all_saturated);
    CHECK(sat[0] == 0);  // cleared: the slack is not left empty
    CHECK(sat[1] == 0);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(32., 1e-12));
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(48., 1e-12));
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(0., 1e-12));
    SECTION("a second slack unit with room: the saturated one leaves the slack as usual"){
        units.push_back(unit(2, 20., 1., 0., 100.));
        const Report rep2 = prebalance_active_power(units, 10., default_eps_mw, new_inj, sat);
        REQUIRE_FALSE(rep2.all_saturated);
        CHECK(sat[0] == 1);
        CHECK(sat[2] == 0);
    }
}

TEST_CASE("prebalance_active_power: no weight to share on, the whole mismatch is not distributed", "[slack_redistribution]"){
    // nothing moved, so nothing was distributed
    std::vector<Participant> units = {unit(0, 30., 0., 0., 100.), unit(1, 40., 0., 0., 40.)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, -10., default_eps_mw, new_inj, sat);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(30., 1e-12));
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(40., 1e-12));
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(-10., 1e-12));
}

TEST_CASE("prebalance_active_power: a unit injecting never crosses 0 MW on the way down", "[slack_redistribution]"){
    // unit 1 has min_p < 0 < max_p: its share (-10) would take it to -8, OLF stops it at 0
    // and the rest goes to unit 0
    std::vector<Participant> units = {unit(0, 30., 1., NaN, NaN), unit(1, 2., 1., -50., 50.)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, -20., default_eps_mw, new_inj, sat);
    REQUIRE(rep.nb_rounds == 2);
    REQUIRE(rep.nb_saturated == 1);
    REQUIRE_FALSE(rep.all_saturated);
    CHECK(sat[1] == 1);
    CHECK(sat[0] == 0);
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(0., 1e-12));
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(12., 1e-12));
    CHECK_THAT(total(new_inj), Catch::Matchers::WithinAbs(12., 1e-12));
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("prebalance_active_power: a unit drawing power never crosses 0 MW on the way up", "[slack_redistribution]"){
    // a charging storage unit (injection -5, range [-50, 50]): a positive mismatch stops it at 0
    std::vector<Participant> units = {unit(0, 30., 1., NaN, NaN), unit(1, -5., 1., -50., 50.)};
    units[1].kind = UnitKind::STORAGE;
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, 20., default_eps_mw, new_inj, sat);
    REQUIRE(rep.nb_rounds == 2);
    REQUIRE(rep.nb_saturated == 1);
    CHECK(sat[1] == 1);
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(0., 1e-12));
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(45., 1e-12));
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("prebalance_active_power: a unit moves freely on its own side of 0 MW", "[slack_redistribution]"){
    // drawing 5 MW, pushed down: only its own min_p bounds it
    std::vector<Participant> units = {unit(0, -5., 1., -50., 50.)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    Report rep = prebalance_active_power(units, -20., default_eps_mw, new_inj, sat);
    REQUIRE(rep.nb_saturated == 0);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(-25., 1e-12));
    // ... and its min_p still holds
    rep = prebalance_active_power(units, -60., default_eps_mw, new_inj, sat);
    REQUIRE(rep.all_saturated);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(-50., 1e-12));
    CHECK_THAT(rep.not_distributed_mw, Catch::Matchers::WithinAbs(-15., 1e-12));
}

TEST_CASE("prebalance_active_power: a unit at exactly 0 MW only moves up", "[slack_redistribution]"){
    std::vector<Participant> units = {unit(0, 30., 1., NaN, NaN), unit(1, 0., 1., -50., 50.)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    Report rep = prebalance_active_power(units, -10., default_eps_mw, new_inj, sat);
    CHECK(sat[1] == 1);
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(0., 1e-12));
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(20., 1e-12));
    rep = prebalance_active_power(units, 10., default_eps_mw, new_inj, sat);
    REQUIRE(rep.nb_saturated == 0);
    CHECK_THAT(new_inj[1], Catch::Matchers::WithinAbs(5., 1e-12));
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(35., 1e-12));
}

TEST_CASE("prebalance_active_power: nothing to share is a no-op", "[slack_redistribution]"){
    std::vector<Participant> units = {unit(0, 5., 1., NaN, NaN)};
    std::vector<real_type> new_inj;
    std::vector<char> sat;
    const Report rep = prebalance_active_power(units, 1e-9, default_eps_mw, new_inj, sat);
    CHECK(rep.nb_rounds == 0);
    CHECK(rep.nb_participants == 1);
    CHECK_THAT(new_inj[0], Catch::Matchers::WithinAbs(5., 1e-12));
    std::vector<Participant> nobody;
    const Report rep2 = prebalance_active_power(nobody, 100., default_eps_mw, new_inj, sat);
    CHECK(rep2.nb_rounds == 0);
    CHECK(new_inj.empty());
}

namespace {

// buses 0-1-2-3 in a row plus a leaf bus 4 off bus 1 (line 3); 60 MW of load on bus 3 and
// 20 MW on bus 4. Gen 0 (bus 0) is the slack; gen 1 (bus 2) sits at its max_p, out of the
// slack, flagged (or not) "can participate in the slack" with the same weight as gen 0.
ls2g::LSGrid make_capped_grid(bool flagged)
{
    ls2g::LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(5u, 1, ls2g::RealVect::Constant(5, 138.), 0, 0);
    Eigen::VectorXi fr(4), to(4);
    fr << 0, 1, 2, 1;
    to << 1, 2, 3, 4;
    grid.init_powerlines(ls2g::RealVect::Constant(4, 0.01), ls2g::RealVect::Constant(4, 0.1),
                         ls2g::CplxVect::Zero(4), fr, to);
    ls2g::RealVect load_p(2), load_q(2);
    load_p << 60., 20.;
    load_q << 10., 5.;
    Eigen::VectorXi load_bus(2);
    load_bus << 3, 4;
    grid.init_loads(load_p, load_q, load_bus);
    ls2g::RealVect gen_p(2), gen_v(2), gen_q(2), min_q(2), max_q(2), min_p(2), max_p(2);
    gen_p << 30., 40.;
    gen_v << 1.02, 1.02;
    gen_q << 0., 0.;
    min_q << -1e3, -1e3;
    max_q << 1e3, 1e3;
    min_p << 0., 0.;
    max_p << 500., 40.;
    Eigen::VectorXi gen_bus(2);
    gen_bus << 0, 2;
    grid.init_generators_full(gen_p, gen_v, gen_q, std::vector<bool>{true, true}, min_q, max_q, gen_bus);
    grid.set_gen_p_limits(min_p, max_p);
    grid.add_gen_slackbus(0, 0.5);
    if(flagged){
        ls2g::RealVect w(2);
        w << 0., 0.5;
        grid.set_gen_can_participate_slack(std::vector<bool>{false, true}, w);
    }
    grid.tell_solver_need_reset();
    return grid;
}

}  // namespace

TEST_CASE("a unit flagged can_participate_slack takes a pre-pass share away from its limit", "[slack_redistribution]"){
    SECTION("flagged: it takes half of what the island takes out, and shares in the Newton"){
        ls2g::LSGrid grid = make_capped_grid(true);
        grid.deactivate_powerline(3);
        const Report rep = grid.consider_only_main_component(true);
        CHECK(rep.nb_participants == 2);
        CHECK_THAT(rep.mismatch_mw, Catch::Matchers::WithinAbs(-20., 1e-9));
        CHECK_THAT(grid.get_gen_target_p()(0), Catch::Matchers::WithinAbs(20., 1e-9));
        CHECK_THAT(grid.get_gen_target_p()(1), Catch::Matchers::WithinAbs(30., 1e-9));
        CHECK(grid.get_generators().is_slack(0));
        CHECK(grid.get_generators().is_slack(1));   // it can join with a positive weight
    }
    SECTION("not flagged: the slack unit takes it all"){
        ls2g::LSGrid grid = make_capped_grid(false);
        grid.deactivate_powerline(3);
        const Report rep = grid.consider_only_main_component(true);
        CHECK(rep.nb_participants == 1);
        CHECK_THAT(grid.get_gen_target_p()(0), Catch::Matchers::WithinAbs(10., 1e-9));
        CHECK_THAT(grid.get_gen_target_p()(1), Catch::Matchers::WithinAbs(40., 1e-9));
    }
    SECTION("the flag is kept by a copy"){
        ls2g::LSGrid grid = make_capped_grid(true);
        const ls2g::LSGrid other = grid.copy();
        CHECK(other.get_generators().get_can_participate_slack(1));
        CHECK_THAT(other.get_generators().get_can_participate_slack_weight(1), Catch::Matchers::WithinAbs(0.5, 1e-15));
    }
}

TEST_CASE("moving a unit that can join changes nothing of its part in the slack", "[slack_redistribution]"){
    // the rejoin rule is gone: whether a unit shares no longer depends on which set-points were
    // changed before, and a set-point is no slack change
    ls2g::LSGrid grid = make_capped_grid(true);
    REQUIRE(grid.get_generators().is_slack(1));
    grid.ac_pf(ls2g::CplxVect::Constant(5, ls2g::cplx_type(1., 0.)), 20, 1e-8);
    grid.change_p_gen(1, 35.);
    CHECK(grid.get_generators().is_slack(1));
    CHECK_FALSE(grid.get_ac_algo_controler().has_slack_participate_changed());
    CHECK_FALSE(grid.get_ac_algo_controler().has_slack_weight_changed());
    CHECK(grid.get_generators().get_can_join_slack(1));
    CHECK_THAT(grid.get_generators().get_slack_weight(1), Catch::Matchers::WithinAbs(0.5, 1e-15));
}

namespace {

// make_capped_grid(true), gen 1 a slack unit held at its max_p (as the bake leaves a unit
// OpenLoadFlow capped there)
ls2g::LSGrid make_held_grid()
{
    ls2g::LSGrid grid = make_capped_grid(true);
    grid.add_gen_slackbus(1, 0.5);
    grid.set_gen_slack_status(1, ls2g::SlackStatus::AT_UPPER_BOUND);
    grid.tell_solver_need_reset();
    return grid;
}

}  // namespace

TEST_CASE("a held unit is released when moved strictly inside its range", "[slack_redistribution]"){
    ls2g::LSGrid grid = make_held_grid();
    CHECK_FALSE(grid.get_generators().is_slack(1));
    CHECK(grid.get_generators().is_slack_held(1));
    grid.change_p_gen(1, 40.);                                   // still at its max_p
    CHECK(grid.get_generators().is_slack_held(1));
    CHECK_FALSE(grid.get_generators().is_slack(1));
    grid.change_p_gen(1, 35.);
    REQUIRE(grid.get_generators().is_slack(1));
    CHECK(grid.get_generators().get_slack_status(1) == ls2g::SlackStatus::NO_SHARE);
    CHECK_THAT(grid.get_generators().get_slack_weight(1), Catch::Matchers::WithinAbs(0.5, 1e-15));
    SECTION("stranded: it stays in the slack, and takes no share until reconnected"){
        grid.deactivate_powerline(1);   // bus 2 (gen 1) and bus 3 cut off
        grid.consider_only_main_component(false);
        CHECK_FALSE(grid.get_generators().get_status()[1]);
        CHECK(grid.get_generators().is_slack(1));
        const ls2g::CplxVect V = grid.ac_pf(ls2g::CplxVect::Constant(5, ls2g::cplx_type(1., 0.)), 20, 1e-8);
        REQUIRE(V.size() > 0);
        CHECK(std::get<0>(grid.get_gen_res())(1) == 0.);
        grid.reactivate_powerline(1);
        grid.reactivate_gen(1);
        const ls2g::CplxVect V2 = grid.ac_pf(ls2g::CplxVect::Constant(5, ls2g::cplx_type(1., 0.)), 20, 1e-8);
        REQUIRE(V2.size() > 0);
        CHECK(std::abs(std::get<0>(grid.get_gen_res())(1) - 35.) > 1e-3);   // its share again
    }
    SECTION("removed by hand: it stays out"){
        grid.remove_gen_slackbus(1);
        CHECK_FALSE(grid.get_generators().get_can_join_slack(1));
        grid.change_p_gen(1, 30.);
        CHECK_FALSE(grid.get_generators().is_slack(1));
    }
}

TEST_CASE("a held unit is released by its reconnection, not by a move while disconnected", "[slack_redistribution]"){
    ls2g::LSGrid grid = make_held_grid();
    grid.deactivate_gen(1);
    grid.change_p_gen(1, 35.);
    CHECK(grid.get_generators().is_slack_held(1));   // disconnected: kept held
    grid.reactivate_gen(1);
    CHECK_FALSE(grid.get_generators().is_slack_held(1));
    CHECK(grid.get_generators().is_slack(1));
    SECTION("reconnected on its bound: still held"){
        ls2g::LSGrid other = make_held_grid();
        other.deactivate_gen(1);
        other.reactivate_gen(1);
        CHECK(other.get_generators().is_slack_held(1));
    }
}

TEST_CASE("a unit the pre-pass stops at 0 MW stays held there", "[slack_redistribution]"){
    // PR #350 review: the pre-pass never lets a unit cross 0 MW (the sign rule), so 0 MW is a
    // bound it may leave a saturated unit on, as min_p and max_p are. release_if_inside counted
    // only min_p and max_p as bounds: a unit held at 0 MW with 0 strictly inside [min_p, max_p]
    // was released by any write of its set-point, the same one included, and by its
    // reconnection, and the Newton could then push it across 0 MW.
    ls2g::LSGrid grid = make_capped_grid(true);
    ls2g::RealVect min_p(2), max_p(2);
    min_p << 0., -50.;
    max_p << 500., 40.;
    grid.set_gen_p_limits(min_p, max_p);
    grid.change_p_gen(1, 10.);
    // less to inject: gen 1 stops at 0 MW on its way down, gen 0 takes the rest
    grid.prebalance_active_power(-30.);
    REQUIRE_THAT(grid.get_gen_target_p()(1), Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE(grid.get_generators().is_slack_held(1));
    CHECK(grid.get_generators().get_slack_status(1) == ls2g::SlackStatus::AT_LOWER_BOUND);

    SECTION("its set-point written again"){
        grid.change_p_gen(1, 0.);
        CHECK(grid.get_generators().is_slack_held(1));
    }
    SECTION("reconnected there"){
        grid.deactivate_gen(1);
        grid.reactivate_gen(1);
        CHECK(grid.get_generators().is_slack_held(1));
    }
    SECTION("moved off it, on its own side of 0 MW: released"){
        grid.change_p_gen(1, 5.);
        CHECK_FALSE(grid.get_generators().is_slack_held(1));
        CHECK(grid.get_generators().get_slack_status(1) == ls2g::SlackStatus::NO_SHARE);
    }
}

TEST_CASE("the *_keep_slack set-point change leaves a held unit held", "[slack_redistribution]"){
    ls2g::LSGrid grid = make_held_grid();
    grid.change_p_gen_keep_slack(1, 35.);
    CHECK(grid.get_generators().is_slack_held(1));
    CHECK_FALSE(grid.get_generators().is_slack(1));
}

namespace {

// the AC then the DC solve of `cached` (which has solved before, and reuses what it
// built) must be those of `fresh` (which never solved): a slack change the cache missed
// would have `cached` solve with its former slack
void check_same_as_fresh(ls2g::LSGrid & cached, ls2g::LSGrid & fresh){
    const ls2g::CplxVect V0 = ls2g::CplxVect::Constant(5, ls2g::cplx_type(1., 0.));
    const ls2g::CplxVect Vc = cached.ac_pf(V0, 20, 1e-10);
    const ls2g::CplxVect Vf = fresh.ac_pf(V0, 20, 1e-10);
    REQUIRE(Vc.size() > 0);
    REQUIRE(Vc.size() == Vf.size());
    CHECK((Vc - Vf).cwiseAbs().maxCoeff() < 1e-12);
    const ls2g::CplxVect Vc_dc = cached.dc_pf(V0, 20, 1e-10);
    const ls2g::CplxVect Vf_dc = fresh.dc_pf(V0, 20, 1e-10);
    REQUIRE(Vc_dc.size() > 0);
    REQUIRE(Vc_dc.size() == Vf_dc.size());
    CHECK((Vc_dc - Vf_dc).cwiseAbs().maxCoeff() < 1e-12);
}

}  // namespace

TEST_CASE("a held unit released back into the slack invalidates the cached slack", "[slack_redistribution][cache_reuse]"){
    const ls2g::CplxVect V0 = ls2g::CplxVect::Constant(5, ls2g::cplx_type(1., 0.));
    ls2g::LSGrid grid = make_held_grid();
    REQUIRE(grid.ac_pf(V0, 20, 1e-10).size() > 0);   // builds and marks the AC cache
    REQUIRE(grid.dc_pf(V0, 20, 1e-10).size() > 0);   // ... and the DC one
    REQUIRE_FALSE(grid.get_ac_algo_controler().has_slack_participate_changed());
    REQUIRE_FALSE(grid.get_dc_algo_controler().has_slack_participate_changed());

    grid.change_p_gen(1, 40.);   // still at its max_p: it stays held, the slack is unchanged
    CHECK_FALSE(grid.get_generators().is_slack(1));
    CHECK_FALSE(grid.get_ac_algo_controler().has_slack_participate_changed());
    CHECK_FALSE(grid.get_dc_algo_controler().has_slack_participate_changed());

    grid.change_p_gen(1, 35.);   // off it: released, back into the slack
    REQUIRE(grid.get_generators().is_slack(1));
    // its bus kept its slot while it was held: a value change
    CHECK_FALSE(grid.get_ac_algo_controler().has_slack_participate_changed());
    CHECK_FALSE(grid.get_dc_algo_controler().has_slack_participate_changed());
    CHECK(grid.get_ac_algo_controler().has_slack_weight_changed());
    CHECK(grid.get_dc_algo_controler().has_slack_weight_changed());
    {
        ls2g::LSGrid fresh = make_held_grid();
        fresh.change_p_gen(1, 35.);
        check_same_as_fresh(grid, fresh);
        grid.ac_pf(V0, 20, 1e-10);
        CHECK(std::abs(std::get<0>(grid.get_gen_res())(1) - 35.) > 1e-3);   // it takes a share
    }

    SECTION("stranded, then reconnected"){
        grid.deactivate_powerline(1);   // bus 2 (gen 1) and bus 3 cut off
        grid.consider_only_main_component(false);
        CHECK(grid.get_generators().is_slack(1));
        CHECK(grid.get_ac_algo_controler().has_slack_participate_changed());
        CHECK(grid.get_dc_algo_controler().has_slack_participate_changed());
        ls2g::LSGrid fresh = make_held_grid();
        fresh.change_p_gen(1, 35.);
        fresh.deactivate_powerline(1);
        fresh.consider_only_main_component(false);
        check_same_as_fresh(grid, fresh);

        grid.reactivate_powerline(1);
        grid.reactivate_gen(1);
        CHECK(grid.get_ac_algo_controler().has_slack_participate_changed());
        CHECK(grid.get_dc_algo_controler().has_slack_participate_changed());
        ls2g::LSGrid fresh2 = make_held_grid();
        fresh2.change_p_gen(1, 35.);
        fresh2.deactivate_powerline(1);
        fresh2.consider_only_main_component(false);
        fresh2.reactivate_powerline(1);
        fresh2.reactivate_gen(1);
        check_same_as_fresh(grid, fresh2);
    }
}

namespace {

// buses 0-1-2-3, bus 0 hanging off bus 1 by line 0 alone, bus 2 tied to bus 1 by two lines (the
// most connected bus of the rest); 100 MW of load on bus 1. Gen 0 (bus 0, 40 MW) is the only
// slack unit; gens 1 (bus 2) and 2 (bus 3), 30 MW each, can participate with weights 1 and 3.
ls2g::LSGrid make_stranded_slack_grid()
{
    ls2g::LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(4u, 1, ls2g::RealVect::Constant(4, 138.), 0, 0);
    Eigen::VectorXi fr(4), to(4);
    fr << 0, 1, 2, 1;
    to << 1, 2, 3, 2;
    grid.init_powerlines(ls2g::RealVect::Constant(4, 0.01), ls2g::RealVect::Constant(4, 0.1),
                         ls2g::CplxVect::Zero(4), fr, to);
    ls2g::RealVect load_p(1), load_q(1);
    load_p << 100.;
    load_q << 10.;
    Eigen::VectorXi load_bus(1);
    load_bus << 1;
    grid.init_loads(load_p, load_q, load_bus);
    ls2g::RealVect gen_p(3), gen_v(3), gen_q(3), min_q(3), max_q(3), min_p(3), max_p(3);
    gen_p << 40., 30., 30.;
    gen_v << 1.02, 1.02, 1.02;
    gen_q << 0., 0., 0.;
    min_q << -1e3, -1e3, -1e3;
    max_q << 1e3, 1e3, 1e3;
    min_p << 0., 0., 0.;
    max_p << 500., 500., 500.;
    Eigen::VectorXi gen_bus(3);
    gen_bus << 0, 2, 3;
    grid.init_generators_full(gen_p, gen_v, gen_q, std::vector<bool>{true, true, true}, min_q, max_q, gen_bus);
    grid.set_gen_p_limits(min_p, max_p);
    grid.add_gen_slackbus(0, 1.);
    ls2g::RealVect w(3);
    w << 0., 1., 3.;
    grid.set_gen_can_participate_slack(std::vector<bool>{false, true, true}, w);
    grid.tell_solver_need_reset();
    return grid;
}

}  // namespace

TEST_CASE("every slack unit stranded: the units that can participate keep their flag", "[slack_redistribution]"){
    ls2g::LSGrid grid = make_stranded_slack_grid();
    grid.deactivate_powerline(0);   // bus 0, and the only slack unit with it, cut off
    const Report rep = grid.consider_only_main_component(true);
    CHECK_THAT(rep.mismatch_mw, Catch::Matchers::WithinAbs(40., 1e-9));
    // nothing is made to join the slack: gen 1 and gen 2 could already
    CHECK(grid.get_generators().is_slack(1));
    CHECK(grid.get_angle_ref_bus() != 0);   // bus 0 left the grid: the rule chose another one
    CHECK_FALSE(grid.get_angle_ref_bus_by_user());
    CHECK_THAT(grid.get_generators().get_slack_weight(1), Catch::Matchers::WithinAbs(1., 1e-15));

    // gen 2 can still participate, and shares what gen 0 produced with the new slack unit
    CHECK(grid.get_generators().get_can_participate_slack(2));
    CHECK_THAT(grid.get_generators().get_can_participate_slack_weight(2), Catch::Matchers::WithinAbs(3., 1e-15));
    CHECK(rep.nb_participants == 2);
    CHECK_THAT(grid.get_gen_target_p()(1), Catch::Matchers::WithinAbs(40., 1e-9));
    CHECK_THAT(grid.get_gen_target_p()(2), Catch::Matchers::WithinAbs(60., 1e-9));

    SECTION("the stranded slack unit, reconnected, takes its share again"){
        // a transient bug of step 2a (docs/dev_notes/slack_handling_refactor.md), fixed by 2b:
        // nothing untags it, and the Newton shares on every unit that can join
        CHECK(grid.get_generators().get_can_join_slack(0));
        CHECK_THAT(grid.get_generators().get_slack_weight(0), Catch::Matchers::WithinAbs(1., 1e-15));
        grid.reactivate_powerline(0);
        grid.reactivate_gen(0);
        CHECK(grid.get_generators().is_slack(0));
        const ls2g::CplxVect V = grid.ac_pf(ls2g::CplxVect::Constant(4, ls2g::cplx_type(1., 0.)), 20, 1e-8);
        REQUIRE(V.size() == 4);
        CHECK(grid.get_algo().get_error() == ls2g::ErrorType::NoError);
        CHECK(std::abs(std::get<0>(grid.get_gen_res())(0) - grid.get_gen_target_p()(0)) > 1e-3);
    }
}

TEST_CASE("a main component without a unit that can join keeps the reference, and reports the mismatch", "[slack_redistribution]"){
    // buses 0-1 (the slack generator, a load) and 2-3-4-5 (a synchronous condenser at 3, at
    // 0 MW, loads at 4 and 5), joined by the line 1-2: open it and the larger part, the main
    // component, has lost the slack with no unit producing in it
    ls2g::LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(6u, 1, ls2g::RealVect::Constant(6, 138.), 0, 0);
    Eigen::VectorXi fr(5), to(5);
    fr << 0, 2, 3, 4, 1;
    to << 1, 3, 4, 5, 2;
    grid.init_powerlines(ls2g::RealVect::Constant(5, 0.01), ls2g::RealVect::Constant(5, 0.1),
                         ls2g::CplxVect::Zero(5), fr, to);
    ls2g::RealVect load_p(3), load_q(3);
    load_p << 20., 15., 10.;
    load_q << 5., 3., 2.;
    Eigen::VectorXi load_bus(3);
    load_bus << 1, 4, 5;
    grid.init_loads(load_p, load_q, load_bus);
    ls2g::RealVect gen_p(2), gen_v(2), min_q(2), max_q(2);
    gen_p << 50., 0.;
    gen_v << 1.02, 1.01;
    min_q << -500., -500.;
    max_q << 500., 500.;
    Eigen::VectorXi gen_bus(2);
    gen_bus << 0, 3;
    grid.init_generators(gen_p, gen_v, min_q, max_q, gen_bus);
    grid.add_gen_slackbus(0, 1.);

    grid.deactivate_powerline(4);
    REQUIRE_NOTHROW(grid.consider_only_main_component(false));
    CHECK_FALSE(grid.get_generators().get_status()[0]);
    // nothing is made to join: the angle reference moves to the main component by the rule
    CHECK_FALSE(grid.get_generators().is_slack(1));
    const int ref = grid.get_angle_ref_bus();
    CHECK(ref >= 2);
    CHECK_FALSE(grid.get_angle_ref_bus_by_user());
    const ls2g::CplxVect V = grid.ac_pf(ls2g::CplxVect::Constant(6, ls2g::cplx_type(1., 0.)), 20, 1e-8);
    REQUIRE(V.size() > 0);
    CHECK(grid.get_algo().get_error() == ls2g::ErrorType::ActivePowerUnbalanced);
    CHECK(std::get<0>(grid.get_gen_res())(1) == 0.);
    // what the main component consumes, losses included, left on the reference
    CHECK(grid.get_active_power_mismatch() > 25.);
    CHECK(grid.get_active_power_mismatch() < 26.);
}
