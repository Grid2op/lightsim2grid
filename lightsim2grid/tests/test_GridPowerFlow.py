# Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""GridPowerFlow: one grid's powerflow, outer loops included, as pytorch sees it.

As for BatchCPUPowerFlow, the reference for a gradient is a central finite difference
of the same loss, the whole powerflow re-run; and the single grid's gradient is also
the one a one-row batch gives for the same solve.
"""

import unittest
import warnings

import numpy as np
from lightsim2grid.tests._slack_helpers import join_weight, set_gens_can_join

try:
    import torch
    TORCH_AVAILABLE = True
except ImportError:
    TORCH_AVAILABLE = False

try:
    import pandapower.networks  # noqa: F401
    PP_AVAILABLE = True
except ImportError:
    PP_AVAILABLE = False


@unittest.skipUnless(TORCH_AVAILABLE and PP_AVAILABLE, "needs pytorch and pandapower")
class TestGridPowerFlow(unittest.TestCase):
    TOL = 1e-12

    def setUp(self):
        from lightsim2grid.differentiable import GridPowerFlow, BatchCPUPowerFlow
        from test_outer_batch import OUTER
        self._cls = GridPowerFlow
        self._batch_cls = BatchCPUPowerFlow
        self._outer = OUTER
        warnings.filterwarnings("ignore")
        grid = self._grid()
        self.load_p = 1.1 * np.asarray(grid.get_load_target_p()).copy()
        self.load_q = 0.3 * self.load_p
        self.gen_p = np.asarray(grid.get_gen_target_p()).copy()
        self.gen_v = np.asarray([g.target_vm_pu for g in grid.get_generators()])

    def _grid(self):
        """test_outer_batch's case14, short of reactive power: ReactiveLimits switches buses PQ"""
        from test_outer_batch import _grid as _outer_grid
        from lightsim2grid.algorithm import ReactiveLimits
        grid = _outer_grid(distributed=False)
        grid.clear_outer_loops()
        grid.add_outer_loop(ReactiveLimits())
        return grid

    def _make(self, grid=None):
        return self._cls(grid if grid is not None else self._grid(), tol=self.TOL, max_iter=30)

    @staticmethod
    def _loss(V):
        n_bus = V.shape[-1]
        wr = torch.as_tensor(1. + 0.5 * np.arange(n_bus))
        wi = torch.as_tensor(-0.75 + 0.25 * np.arange(n_bus))
        return (wr * V.real + wi * V.imag).sum()

    def _inputs(self):
        return dict(load_p=self.load_p, load_q=self.load_q, gen_p=self.gen_p, gen_v=self.gen_v)

    def _fd(self, name, idx, delta, **inputs):
        out = []
        for sign in (+1., -1.):
            x = {k: v.copy() for k, v in inputs.items()}
            x[name][idx] += sign * delta
            out.append(float(self._loss(self._make()(**{k: torch.tensor(v) for k, v in x.items()}))))
        return (out[0] - out[1]) / (2. * delta)

    def test_gradient_of_every_input(self):
        inputs = self._inputs()
        pf = self._make()
        tensors = {k: torch.tensor(v, requires_grad=True) for k, v in inputs.items()}
        V = pf(**tensors)
        self.assertTrue(pf.converged())
        self._loss(V).backward()
        # what this is about: the loops switched some bus PQ, whose set-point reaches nothing
        self.assertTrue((np.asarray(pf.grid.get_gen_v_share()) == 0.).any())
        for name, t in tensors.items():
            delta = 1e-6 if name == "gen_v" else 1e-4
            for k in range(t.shape[0]):
                fd = self._fd(name, k, delta, **inputs)
                self.assertAlmostEqual(t.grad[k].item(), fd, places=5 if name == "gen_v" else 6,
                                       msg=f"{name}[{k}]: adjoint {t.grad[k].item()} vs fd {fd}")

    def test_same_gradient_as_a_one_row_batch(self):
        inputs = self._inputs()
        single = {k: torch.tensor(v, requires_grad=True) for k, v in inputs.items()}
        self._loss(self._make()(**single)).backward()
        batch = {k: torch.tensor(v[None, :], requires_grad=True) for k, v in inputs.items()}
        pf = self._batch_cls.init_from_grid(self._grid(), algorithm=self._outer, tol=self.TOL, max_iter=30)
        self._loss(pf(**batch)).backward()
        for name in inputs:
            np.testing.assert_allclose(single[name].grad.numpy(), batch[name].grad[0].numpy(),
                                       rtol=1e-8, atol=1e-10, err_msg=name)

    def test_gradcheck(self):
        pf = self._make()
        load_p = torch.tensor(self.load_p, requires_grad=True)
        self.assertTrue(torch.autograd.gradcheck(lambda lp: self._loss(pf(load_p=lp)), (load_p,),
                                                 eps=1e-6, atol=1e-5))

    def test_the_given_grid_is_not_modified(self):
        grid = self._grid()
        before = np.asarray(grid.get_load_target_p()).copy()
        self._make(grid)(load_p=torch.tensor(2. * self.load_p))
        np.testing.assert_array_equal(np.asarray(grid.get_load_target_p()), before)

    def test_a_call_does_not_depend_on_the_previous_one(self):
        pf = self._make()
        V0 = pf(load_q=torch.tensor(self.load_q))
        pf(load_p=torch.tensor(1.2 * self.load_p), load_q=torch.tensor(self.load_q))
        # load_p left out again: the grid's own, not the previous call's
        V2 = pf(load_q=torch.tensor(self.load_q))
        np.testing.assert_allclose(V2.numpy(), V0.numpy(), rtol=0., atol=1e-10)

    def test_backward_of_an_older_forward(self):
        # two graphs, the older one differentiated last: it gets its own gradient
        pf = self._make()
        load_p = torch.tensor(self.load_p, requires_grad=True)
        loss_first = self._loss(pf(load_p=load_p))
        other = torch.tensor(1.01 * self.load_p, requires_grad=True)
        self._loss(pf(load_p=other)).backward()
        loss_first.backward()
        ref = torch.tensor(self.load_p, requires_grad=True)
        self._loss(self._make()(load_p=ref)).backward()
        np.testing.assert_allclose(load_p.grad.numpy(), ref.grad.numpy(), rtol=1e-10, atol=1e-12)
        self.assertGreater(np.abs(other.grad.numpy() - ref.grad.numpy()).max(), 1e-8)

    def test_backward_after_the_grid_changed_is_refused(self):
        pf = self._make()
        load_p = torch.tensor(self.load_p, requires_grad=True)
        loss_first = self._loss(pf(load_p=load_p))
        self._loss(pf(load_p=load_p * 1.01))
        pf.grid.deactivate_powerline(3)   # not an input: the rerun cannot undo it
        with self.assertRaises(RuntimeError):
            loss_first.backward()

    def test_a_powerflow_that_does_not_converge_is_nan_and_has_no_gradient(self):
        pf = self._make()
        load_p = torch.tensor(1e5 * self.load_p, requires_grad=True)
        V = pf(load_p=load_p)
        self.assertFalse(pf.converged())
        self.assertTrue(torch.isnan(V.real).all())
        V.real.nan_to_num(0.).sum().backward()
        self.assertTrue((load_p.grad == 0.).all())

    def _resuming_tap_grid(self):
        """test_outer_batch's tap grid, its solves set to start the loops from where the
        previous one left them (resume_outer_state): a tap resumed inside its dead band stays
        where another solve put it"""
        try:
            from test_outer_batch import _tap_grid, _resume_on
            import pypowsybl  # noqa: F401
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        return _resume_on(_tap_grid())

    def test_a_call_does_not_depend_on_the_previous_one_when_the_grid_resumes(self):
        pf = self._make(self._resuming_tap_grid())
        load_p = np.asarray(pf.grid.get_load_target_p()).copy()
        V0 = pf(load_p=torch.tensor(load_p))
        self.assertTrue(pf.converged())
        pf(load_p=torch.tensor(1.5 * load_p))
        V2 = pf(load_p=torch.tensor(load_p))
        self.assertTrue(pf.converged())
        np.testing.assert_allclose(V2.numpy(), V0.numpy(), rtol=0., atol=1e-10)

    def test_backward_of_an_older_forward_when_the_grid_resumes(self):
        pf = self._make(self._resuming_tap_grid())
        load_p0 = np.asarray(pf.grid.get_load_target_p()).copy()
        load_p = torch.tensor(load_p0, requires_grad=True)
        loss_first = self._loss(pf(load_p=load_p))
        pf(load_p=torch.tensor(1.5 * load_p0))
        loss_first.backward()   # its powerflow run again, from the same start
        ref = torch.tensor(load_p0, requires_grad=True)
        self._loss(self._make(self._resuming_tap_grid())(load_p=ref)).backward()
        np.testing.assert_allclose(load_p.grad.numpy(), ref.grad.numpy(), rtol=1e-10, atol=1e-12)

    def test_flows_at_the_taps_the_loops_settled_on(self):
        try:
            from test_outer_batch import _tap_grid
            import pypowsybl  # noqa: F401
        except ImportError:
            self.skipTest("pypowsybl is not installed")
        pf = self._make(_tap_grid())
        V = pf(load_p=torch.tensor(np.asarray(pf.grid.get_load_target_p()).copy()))
        self.assertTrue(pf.converged())
        ids, _ = pf.grid.get_outer_trafo_admittances()
        self.assertGreater(len(ids), 0)        # a tap did move
        flows = pf.compute_flows(V)
        # the grid's own results of that powerflow, at the taps it settled on
        p_or = flows.p_or_mw.detach().numpy()
        np.testing.assert_allclose(p_or[:pf.n_line], np.asarray(pf.grid.get_line_res1()[0]), rtol=1e-9, atol=1e-8)
        np.testing.assert_allclose(p_or[pf.n_line:], np.asarray(pf.grid.get_trafo_res1()[0]), rtol=1e-9, atol=1e-8)



@unittest.skipUnless(TORCH_AVAILABLE and PP_AVAILABLE, "needs pytorch and pandapower")
class TestGridPowerFlowParkedAtTheLastCheck(unittest.TestCase):
    """NROuterDist_*: a unit DistributedSlack parks at a check whose move is too small to
    re-solve (below moved_fraction * p_residue_eps_mw) still shared the slack in the Newton
    whose Jacobian the backward reads: its set-point reaches the voltages, as every other
    unit's does, and the gradient is that of this solve"""

    TOL = 1e-12

    @staticmethod
    def _grid():
        from test_outer_dist_batch import _Dist
        from lightsim2grid.algorithm import DistributedSlack
        grid = _Dist()._grid()
        grid.clear_outer_loops()
        # no move is large enough to re-solve: the first check parks the capped unit and stops
        grid.add_outer_loop(DistributedSlack(moved_fraction=1e9))
        return grid

    def _make(self):
        from lightsim2grid.differentiable import GridPowerFlow
        return GridPowerFlow(self._grid(), tol=self.TOL, max_iter=30)

    _loss = staticmethod(TestGridPowerFlow._loss)

    def test_gen_p_gradient(self):
        from test_outer_dist_batch import CAPPED_GEN
        warnings.filterwarnings("ignore")
        pf = self._make()
        gen_p0 = np.asarray(pf.grid.get_gen_target_p()).copy()
        gen_p = torch.tensor(gen_p0, requires_grad=True)
        V = pf(gen_p=gen_p)
        self.assertTrue(pf.converged())
        stats = pf.grid.get_algo().get_outer_loop_stats()
        self.assertTrue(any(d.action == "PARK" and d.element_id == CAPPED_GEN for d in stats.decisions))
        self.assertEqual(stats.nb_outer_iterations, 0)
        self._loss(V).backward()
        delta = 1e-4
        for k in range(gen_p0.shape[0]):
            out = []
            for sign in (+1., -1.):
                x = gen_p0.copy()
                x[k] += sign * delta
                out.append(float(self._loss(self._make()(gen_p=torch.tensor(x)))))
            fd = (out[0] - out[1]) / (2. * delta)
            self.assertAlmostEqual(gen_p.grad[k].item(), fd, places=6,
                                   msg=f"gen_p[{k}]: adjoint {gen_p.grad[k].item()} vs fd {fd}")


@unittest.skipUnless(TORCH_AVAILABLE and PP_AVAILABLE, "needs pytorch and pandapower")
class TestGridPowerFlowKeepsTheSlack(unittest.TestCase):
    """PR #298 (review of the 1.3.1 release): a forward wrote every input back on its grid with
    the grid's own setters, the ones left at None included, and `LSGrid.change_p_gen` puts a
    generator able to join the slack back into the slack. A grid whose
    generators are flagged without being slack participants (what `init_from_pypowsybl`
    builds, and `init_from_pandapower(slack_weight_can_participate=True)`) was then solved
    with other slack participants than its own `ac_pf`.

    Checks that a forward given nothing but the grid's own loads lands on `ac_pf`'s voltages,
    and leaves the slack participants of its grid as they were."""

    TOL = 1e-10

    @staticmethod
    def _grid(algo):
        import pandapower.networks as pn
        from lightsim2grid.network import init_from_pandapower
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(pn.case14())
        # every generator out of the slack can share it, none of them does
        flags = [not gen.is_slack for gen in grid.get_generators()]
        set_gens_can_join(grid, flags, np.where(flags, 1., 0.))
        grid.change_algorithm(algo)
        return grid

    def _check(self, algo):
        from lightsim2grid.differentiable import GridPowerFlow
        warnings.filterwarnings("ignore")
        grid = self._grid(algo)
        slack = [gen.is_slack for gen in grid.get_generators()]
        self.assertTrue(any(join_weight(gen) > 0. and not gen.is_slack
                            for gen in grid.get_generators()), "the grid does not show the case")
        v_init = np.ones(grid.total_bus(), dtype=complex)
        ref = np.asarray(grid.copy().ac_pf(v_init, 30, self.TOL))
        self.assertEqual(ref.shape[0], grid.total_bus())

        pf = GridPowerFlow(grid, tol=self.TOL, max_iter=30)
        V = pf(load_p=torch.tensor(np.asarray(grid.get_load_target_p()).copy()))
        self.assertTrue(pf.converged())
        self.assertEqual([gen.is_slack for gen in pf.grid.get_generators()], slack)
        np.testing.assert_allclose(V.numpy(), ref, rtol=0., atol=1e-8)

    def test_newton_sharing_the_slack(self):
        self._check("NR_SparseLU")

    def test_outer_loops(self):
        self._check("NROuter_SparseLU")



@unittest.skipUnless(TORCH_AVAILABLE and PP_AVAILABLE, "needs pytorch and pandapower")
class TestGridPowerFlowParkedLoadsAndSgens(unittest.TestCase):
    """PR #353 review: the DistributedSlack loop of ``NROuterDist_*`` parks loads and static
    generators at a bound (step 3b), and a parked unit sits there whatever its set-point. The
    adjoint knew that of a parked generator only: the ``load_p`` / ``sgen_p`` gradient of a
    parked unit was its bus' multiplier, where its set-point reaches nothing (the finite
    difference is 0). Checks both families against a central finite difference, and that a
    one-row ``BatchCPUPowerFlow`` gives the same gradient."""

    TOL = 1e-12
    _SMALL_LOAD = 4

    @classmethod
    def _grid(cls, family):
        """case14 under NROuterDist with DistributedSlack alone, the generators unable to join:
        for "load", a small load with a large weight, which the loop parks at 0 MW; for "sgen",
        a static generator with little room above its target and a large weight, parked at its
        max_p"""
        import pandapower as pp
        import pandapower.networks as pn
        from lightsim2grid.network import init_from_pandapower
        from lightsim2grid.algorithm import DistributedSlack
        from test_slack_participation import OUTER_DIST
        net = pn.case14()
        pp.create_sgen(net, bus=4, p_mw=1., q_mvar=0., min_p_mw=0., max_p_mw=1.5)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        grid.change_algorithm(OUTER_DIST)
        grid.clear_outer_loops()
        grid.add_outer_loop(DistributedSlack())
        for el in grid.get_generators():
            grid.set_gen_can_join_slack(el.id, False)
        for el in grid.get_loads():
            grid.set_load_can_join_slack(el.id, True)
            grid.set_load_slack_weight(el.id, 500. if (family == "load" and el.id == cls._SMALL_LOAD) else 1.)
        if family == "load":
            grid.change_p_load(cls._SMALL_LOAD, 0.2)
        else:
            grid.set_sgen_can_join_slack(0, True)
            grid.set_sgen_slack_weight(0, 50.)
        return grid

    _loss = staticmethod(TestGridPowerFlow._loss)

    def _check(self, family, name, parked):
        from lightsim2grid.differentiable import GridPowerFlow, BatchCPUPowerFlow
        warnings.filterwarnings("ignore")
        grid = self._grid(family)
        x0 = (np.asarray(grid.get_load_target_p()) if family == "load"
              else np.array([el.target_p_mw for el in grid.get_static_generators()])).copy()
        pf = GridPowerFlow(grid, tol=self.TOL, max_iter=30)
        x = torch.tensor(x0, requires_grad=True)
        V = pf(**{name: x})
        self.assertTrue(pf.converged())
        stats = pf.grid.get_algo().get_outer_loop_stats()
        self.assertTrue(any(d.action == "PARK" and d.element_id == parked for d in stats.decisions),
                        "the grid does not show the case")
        self._loss(V).backward()
        delta = 1e-4
        for k in range(x0.shape[0]):
            out = []
            for sign in (+1., -1.):
                y = x0.copy()
                y[k] += sign * delta
                out.append(float(self._loss(GridPowerFlow(self._grid(family), tol=self.TOL, max_iter=30)(
                    **{name: torch.tensor(y)}))))
            fd = (out[0] - out[1]) / (2. * delta)
            self.assertAlmostEqual(x.grad[k].item(), fd, places=6,
                                   msg=f"{name}[{k}]: adjoint {x.grad[k].item()} vs fd {fd}")
        # the parked unit's set-point reaches nothing
        self.assertAlmostEqual(x.grad[parked].item(), 0., places=9)
        from test_slack_participation import OUTER_DIST
        batch = BatchCPUPowerFlow.init_from_grid(self._grid(family), algorithm=OUTER_DIST, tol=self.TOL, max_iter=30)
        xb = torch.tensor(x0[None, :], requires_grad=True)
        self._loss(batch(**{name: xb})).backward()
        np.testing.assert_allclose(xb.grad[0].numpy(), x.grad.numpy(), rtol=1e-8, atol=1e-10)

    def test_load_p_gradient(self):
        self._check("load", "load_p", self._SMALL_LOAD)

    def test_sgen_p_gradient(self):
        self._check("sgen", "sgen_p", 0)


@unittest.skipUnless(TORCH_AVAILABLE and PP_AVAILABLE, "needs pytorch and pandapower")
class TestGridPowerFlowKeepsTheHeldLoadsAndSgens(unittest.TestCase):
    """PR #353 review: ``LSGrid.change_p_load`` / ``change_p_sgen`` now release a load or static
    generator the pre-pass holds at a bound once its set-point is inside its range, and a
    forward wrote ``load_p`` / ``sgen_p`` with them. One forward moving a held unit off its
    bound released it on the module's grid, so the next forward given the grid's own values
    solved another system than the first: a forward depended on the previous one (PR #298 is
    the same for generators).

    Checks that a forward given the grid's own values lands on ``ac_pf``'s voltages before and
    after a forward that moves the held unit, and that the unit stays held."""

    TOL = 1e-10

    @staticmethod
    def _grid():
        """case14, the loads and a static generator able to join, the pre-pass holding the
        smallest load at 0 MW and the static generator at its max_p"""
        import pandapower as pp
        import pandapower.networks as pn
        from lightsim2grid.network import init_from_pandapower
        from lightsim2grid.lightsim2grid_cpp import SlackStatus
        net = pn.case14()
        pp.create_sgen(net, bus=4, p_mw=10., q_mvar=0., min_p_mw=0., max_p_mw=12.)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            grid = init_from_pandapower(net)
        grid.change_algorithm("NR_SparseLU")
        for el in grid.get_generators():
            grid.set_gen_can_join_slack(el.id, False)
        for el in grid.get_loads():
            grid.set_load_can_join_slack(el.id, True)
            grid.set_load_slack_weight(el.id, 1.)
        grid.set_sgen_can_join_slack(0, True)
        grid.set_sgen_slack_weight(0, 1.)
        small = min(grid.get_loads(), key=lambda el: el.target_p_mw)
        grid.prebalance_active_power(len(grid.get_loads()) * (small.target_p_mw + 1.))
        assert grid.get_loads()[small.id].slack_status == SlackStatus.AT_UPPER_BOUND
        assert grid.get_static_generators()[0].slack_status == SlackStatus.AT_UPPER_BOUND
        return grid, small.id

    def _check(self, name, get, el_id, moved):
        from lightsim2grid.differentiable import GridPowerFlow
        warnings.filterwarnings("ignore")
        grid, _ = self._grid()
        status = get(grid)[el_id].slack_status
        ref = np.asarray(grid.copy().ac_pf(np.ones(grid.total_bus(), dtype=complex), 30, self.TOL))
        self.assertEqual(ref.shape[0], grid.total_bus())
        x0 = np.array([el.target_p_mw for el in get(grid)])
        pf = GridPowerFlow(grid, tol=self.TOL, max_iter=30)
        V0 = pf(**{name: torch.tensor(x0)})
        np.testing.assert_allclose(V0.numpy(), ref, rtol=0., atol=1e-8)
        x1 = x0.copy()
        x1[el_id] = moved
        pf(**{name: torch.tensor(x1)})
        V2 = pf(**{name: torch.tensor(x0)})
        self.assertEqual(get(pf.grid)[el_id].slack_status, status)
        np.testing.assert_allclose(V2.numpy(), ref, rtol=0., atol=1e-8)

    def test_load_p(self):
        _, small = self._grid()
        self._check("load_p", lambda g: g.get_loads(), small, 1.)

    def test_sgen_p(self):
        self._check("sgen_p", lambda g: g.get_static_generators(), 0, 11.)


if __name__ == "__main__":
    unittest.main()
