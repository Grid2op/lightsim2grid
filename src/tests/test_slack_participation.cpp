// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// SlackParticipation on its own: can_join, the raw weight, the held status, the (transitional)
// slack tag, which of them says who shares in the Newton, and the flags each change raises.

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "element_container/SlackParticipation.hpp"
#include "LSGrid.hpp"

using ls2g::DualAlgoControl;
using ls2g::RealVect;
using ls2g::SlackParticipation;
using ls2g::SlackStatus;
using ls2g::real_type;

namespace {

const real_type NaN = std::numeric_limits<real_type>::quiet_NaN();

void clear(DualAlgoControl & ctrl){
    ctrl.ac_algo_controler().tell_none_changed();
    ctrl.dc_algo_controler().tell_none_changed();
}

bool participate_changed(const DualAlgoControl & ctrl){
    return ctrl.ac_algo_controler().has_slack_participate_changed() && ctrl.dc_algo_controler().has_slack_participate_changed();
}

bool weight_changed(const DualAlgoControl & ctrl){
    return ctrl.ac_algo_controler().has_slack_weight_changed() && ctrl.dc_algo_controler().has_slack_weight_changed();
}

}  // namespace

TEST_CASE("a unit's three fields are independent", "[slack_participation]"){
    SlackParticipation slack;
    slack.reset(3);
    DualAlgoControl ctrl;
    clear(ctrl);
    CHECK_FALSE(slack.can_join(0));
    CHECK(slack.weight(0) == 0.);
    CHECK(slack.status(0) == SlackStatus::NO_SHARE);

    slack.set_weight(0, 2., 0., ctrl, "test");
    CHECK(weight_changed(ctrl));
    CHECK_FALSE(participate_changed(ctrl));
    CHECK(slack.join_weight(0) == 0.);           // cannot join: shares with nothing
    clear(ctrl);
    slack.set_can_join(0, true, ctrl);
    CHECK(participate_changed(ctrl));
    CHECK(slack.join_weight(0) == 2.);
    CHECK_FALSE(slack.is_slack(0));              // not tagged: not in the Newton's share
    slack.set_can_join(0, false, ctrl);
    CHECK(slack.weight(0) == 2.);                // kept

    SECTION("a weight is finite and >= 0"){
        for(real_type bad : {-1., NaN, std::numeric_limits<real_type>::infinity()}){
            CHECK_THROWS_AS(slack.set_weight(1, bad, 0., ctrl, "test"), std::runtime_error);
        }
    }
    SECTION("a status is a SlackStatus; SHARING is stored as not held"){
        slack.set_status(1, SlackStatus::SHARING, ctrl, "test");
        CHECK(slack.status(1) == SlackStatus::NO_SHARE);
        CHECK_THROWS_AS(slack.set_status(1, static_cast<SlackStatus>(7), ctrl, "test"), std::runtime_error);
    }
}

TEST_CASE("who shares in the Newton: tagged, can join, not held", "[slack_participation]"){
    SlackParticipation slack;
    slack.reset(2);
    DualAlgoControl ctrl;
    slack.add(0, 1.5, 0., ctrl, "test");
    REQUIRE(slack.is_slack(0));
    CHECK(slack.can_join(0));                    // transitional: the tag sets it
    const std::vector<bool> connected = {true, true};
    CHECK(slack.participates(0, connected));

    clear(ctrl);
    slack.hold(0, true, ctrl);
    CHECK(slack.status(0) == SlackStatus::AT_UPPER_BOUND);
    CHECK_FALSE(slack.is_slack(0));
    CHECK_FALSE(slack.participates(0, connected));
    CHECK(participate_changed(ctrl));            // its bus is no slack bus any more
    CHECK(weight_changed(ctrl));
    CHECK(slack.join_weight(0) == 1.5);          // the pre-pass still moves it
    CHECK(slack.participates(0, connected, true));

    SECTION("holding a unit that is not tagged changes no slack bus"){
        slack.set_can_join(1, true, ctrl);
        slack.set_weight(1, 1., 0., ctrl, "test");
        clear(ctrl);
        slack.hold(1, false, ctrl);
        CHECK_FALSE(participate_changed(ctrl));
        CHECK(weight_changed(ctrl));
    }
    SECTION("removed: it neither shares nor can join"){
        slack.remove(0, ctrl);
        CHECK_FALSE(slack.can_join(0));
        CHECK(slack.status(0) == SlackStatus::NO_SHARE);
    }
    SECTION("untagged: it keeps whether it can join, its weight and its status"){
        slack.untag_all();
        CHECK_FALSE(slack.has_tag(0));
        CHECK(slack.can_join(0));
        CHECK(slack.weight(0) == 1.5);
        CHECK(slack.is_held(0));
    }
}

TEST_CASE("release_if_inside: strictly inside the range, connected", "[slack_participation]"){
    SlackParticipation slack;
    slack.reset(1);
    DualAlgoControl ctrl;
    slack.add(0, 1., 0., ctrl, "test");
    slack.hold(0, true, ctrl);
    CHECK_FALSE(slack.release_if_inside(0, true, 40., 0., 40., ctrl));      // on its bound
    CHECK_FALSE(slack.release_if_inside(0, false, 30., 0., 40., ctrl));     // disconnected
    CHECK_FALSE(slack.release_if_inside(0, true, 0., 0., 40., ctrl));       // on the other one
    REQUIRE(slack.is_held(0));
    clear(ctrl);
    CHECK(slack.release_if_inside(0, true, 30., 0., 40., ctrl));
    CHECK_FALSE(slack.is_held(0));
    CHECK(slack.is_slack(0));
    CHECK(participate_changed(ctrl));
    CHECK_FALSE(slack.release_if_inside(0, true, 30., 0., 40., ctrl));      // not held: nothing to do
    SECTION("no limit on a side (NaN): only the other one holds it"){
        slack.hold(0, false, ctrl);
        CHECK(slack.release_if_inside(0, true, 30., NaN, NaN, ctrl));
    }
}

TEST_CASE("set_can_participate, the API step 4 removes", "[slack_participation]"){
    SlackParticipation slack;
    slack.reset(3);
    DualAlgoControl ctrl;
    slack.add(0, 2., 0., ctrl, "test");
    RealVect w(3);
    w << 1., 0.5, 1.;
    slack.set_can_participate({false, true, false}, w, ctrl, "test");
    CHECK(slack.can_join(0));                    // a tagged unit keeps joining, with its weight
    CHECK(slack.weight(0) == 2.);
    CHECK(slack.can_join(1));
    CHECK(slack.weight(1) == 0.5);
    CHECK_FALSE(slack.is_slack(1));
    CHECK_FALSE(slack.can_join(2));
    slack.set_can_participate({false, false, false}, w, ctrl, "test");
    CHECK_FALSE(slack.can_join(1));
    CHECK(slack.weight(1) == 0.5);               // kept
    w(1) = 0.;
    CHECK_THROWS_AS(slack.set_can_participate({false, true, false}, w, ctrl, "test"), std::runtime_error);
}

TEST_CASE("set_can_participate overwrites a slack unit's Newton weight (transient until step 4)", "[slack_participation]"){
    // SLACK REFACTOR: a known transient bug (docs/dev_notes/slack_handling_refactor.md, "Known
    // transient bugs"), pinned so that the step fixing it edits this case on purpose. A tagged
    // unit the old API flags takes the flagged weight, and the Newton shares by it: two slack
    // units added with the same weight, one flagged with twice that, no longer split the
    // imbalance evenly. Before step 2a the can-participate weight was a field of its own, which
    // the Newton never read. Step 4 removes this API, and the loaders write one weight per unit:
    // this case goes with it.
    SlackParticipation slack;
    slack.reset(2);
    DualAlgoControl ctrl;
    slack.add(0, 1., 0., ctrl, "test");
    slack.add(1, 1., 0., ctrl, "test");
    clear(ctrl);
    RealVect w(2);
    w << 2., 0.;
    slack.set_can_participate({true, false}, w, ctrl, "test");
    CHECK(slack.is_slack(0));
    CHECK(slack.is_slack(1));
    CHECK(slack.weight(0) == 2.);   // the weight the Newton shares by (participates / accumulate_raw)
    CHECK(slack.weight(1) == 1.);
    CHECK(weight_changed(ctrl));
}

TEST_CASE("check_weights refuses a slack unit without a weight", "[slack_participation]"){
    SlackParticipation slack;
    slack.reset(2);
    DualAlgoControl ctrl;
    slack.add(0, 1., 0., ctrl, "test");
    slack.set_can_join(1, true, ctrl);           // can join with no weight: allowed
    CHECK_NOTHROW(slack.check_weights("generator"));
    slack.set_weight(0, 0., 0., ctrl, "test");
    CHECK_THROWS_AS(slack.check_weights("generator"), std::runtime_error);
}

namespace {

// buses 0-1, a generator on bus 0, a load, a storage unit and a static generator on bus 1
ls2g::LSGrid make_one_of_each_grid()
{
    ls2g::LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(2u, 1, RealVect::Constant(2, 138.), 0, 0);
    Eigen::VectorXi fr(1), to(1), bus0(1), bus1(1);
    fr << 0;
    to << 1;
    bus0 << 0;
    bus1 << 1;
    grid.init_powerlines(RealVect::Constant(1, 0.01), RealVect::Constant(1, 0.1), ls2g::CplxVect::Zero(1), fr, to);
    grid.init_generators(RealVect::Constant(1, 10.), RealVect::Constant(1, 1.02), RealVect::Constant(1, -1e3),
                         RealVect::Constant(1, 1e3), bus0);
    grid.init_loads(RealVect::Constant(1, 12.), RealVect::Constant(1, 1.), bus1);
    grid.init_storages(RealVect::Constant(1, -1.), RealVect::Constant(1, 0.), bus1);
    grid.init_sgens(RealVect::Constant(1, 3.), RealVect::Constant(1, 0.), RealVect::Constant(1, 0.),
                    RealVect::Constant(1, 10.), RealVect::Constant(1, -1.), RealVect::Constant(1, 1.), bus1);
    return grid;
}

// a state of `ref`'s family restores, and no longer does once its first unit's slack_status
// is not a SlackStatus
template<class Container>
void check_status_refused_by_set_state(const Container & ref)
{
    typename Container::StateRes state = ref.get_state();
    Container other;
    CHECK_NOTHROW(other.set_state(state));
    for(int bad : {-1, 4, 7}){
        std::get<Container::SLACK_STATUS>(state)[0] = bad;
        CHECK_THROWS_AS(other.set_state(state), std::runtime_error);
    }
}

}  // namespace

TEST_CASE("a restored state refuses a slack_status that is not a SlackStatus", "[slack_participation]"){
    // PR #350 review: the setters (set_*_slack_status) and GridDelta refuse a status outside
    // SlackStatus, but restoring a state -- what a copy, a pickle and load_binary all go through
    // -- took any integer, and `is_held` then read the unit as not held.
    const ls2g::LSGrid grid = make_one_of_each_grid();
    SECTION("generators"){ check_status_refused_by_set_state(grid.get_generators()); }
    SECTION("storage units"){ check_status_refused_by_set_state(grid.get_storages()); }
    SECTION("loads"){ check_status_refused_by_set_state(grid.get_loads()); }
    SECTION("static generators"){ check_status_refused_by_set_state(grid.get_static_generators()); }
}
