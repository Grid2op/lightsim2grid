// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// The DC powerflow shares the imbalance on every unit that can join the slack, by weight, as
// every other solve does (docs/dev_notes/slack_handling_refactor.md). C++14 only.

#include <cmath>
#include <tuple>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "LSGrid.hpp"
#include "slack_helpers.hpp"

using Catch::Approx;
using ls2g::CplxVect;
using ls2g::LSGrid;
using ls2g::RealVect;
using ls2g::real_type;

namespace {

// buses 0-1-2-3 in a line, a 200 MW load at bus 3, generators at buses 0 (the slack), 1 and
// 2 producing 150 MW in total: a 50 MW imbalance in DC (no losses)
LSGrid make_grid()
{
    LSGrid grid;
    grid.set_sn_mva(100.);
    grid.set_init_vm_pu(1.0);
    grid.init_bus(4, 1, RealVect::Constant(4, 138.), 0, 0);
    Eigen::VectorXi from_id(3), to_id(3);
    from_id << 0, 1, 2;
    to_id << 1, 2, 3;
    grid.init_powerlines(RealVect::Constant(3, 0.01), RealVect::Constant(3, 0.05),
                         CplxVect::Zero(3), from_id, to_id);
    RealVect load_p(1), load_q(1);
    load_p << 200.;
    load_q << 20.;
    Eigen::VectorXi load_bus(1);
    load_bus << 3;
    grid.init_loads(load_p, load_q, load_bus);
    RealVect gen_p(3), gen_v(3), gen_min_q(3), gen_max_q(3);
    gen_p << 50., 40., 60.;
    gen_v << 1.02, 1.01, 1.01;
    gen_min_q << -500., -500., -500.;
    gen_max_q << 500., 500., 500.;
    Eigen::VectorXi gen_bus(3);
    gen_bus << 0, 1, 2;
    grid.init_generators(gen_p, gen_v, gen_min_q, gen_max_q, gen_bus);
    ls2g_test::join_slack_gen(grid, 0, 1.);
    return grid;
}

CplxVect dc(LSGrid & grid)
{
    return grid.dc_pf(CplxVect::Constant(grid.total_bus(), ls2g::cplx_type(1., 0.)), 10, 1e-10);
}

RealVect gen_p(const LSGrid & grid)
{
    const auto res_p = std::get<0>(grid.get_generators().get_res());
    RealVect res(res_p.size());
    for (int i = 0; i < res.size(); ++i) res(i) = static_cast<real_type>(res_p(i));
    return res;
}

}  // namespace

TEST_CASE("the DC shares the imbalance on the units that can join, with their weights", "[dc][slack]")
{
    LSGrid grid = make_grid();
    ls2g_test::join_slack_gen(grid, 1, 2.);
    ls2g_test::join_slack_gen(grid, 2, 3.);
    const CplxVect V = dc(grid);
    REQUIRE(V.size() == 4);
    const RealVect p = gen_p(grid);
    CHECK(p(0) == Approx(50. + 50. / 6.));
    CHECK(p(1) == Approx(40. + 100. / 6.));
    CHECK(p(2) == Approx(60. + 150. / 6.));
    // the angle reference stays where the slack unit made it, whoever shares
    CHECK(grid.get_angle_ref_bus() == 0);
    CHECK(std::arg(V(0)) == Approx(0.).margin(1e-15));

    // new weights reach the next DC solve (values only)
    grid.set_gen_slack_weight(1, 1.);
    grid.set_gen_slack_weight(2, 1.);
    REQUIRE(dc(grid).size() == 4);
    const RealVect p2 = gen_p(grid);
    CHECK(p2(0) == Approx(50. + 50. / 3.));
    CHECK(p2(1) == Approx(40. + 50. / 3.));
    CHECK(p2(2) == Approx(60. + 50. / 3.));
}

TEST_CASE("with no other unit able to join: the slack unit alone", "[dc][slack]")
{
    LSGrid grid = make_grid();
    REQUIRE(dc(grid).size() == 4);
    CHECK(gen_p(grid)(0) == Approx(100.));
    CHECK(gen_p(grid)(1) == Approx(40.));
    CHECK(gen_p(grid)(2) == Approx(60.));
}
