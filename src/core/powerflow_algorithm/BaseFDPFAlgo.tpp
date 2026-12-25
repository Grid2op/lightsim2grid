// Copyright (c) 2023-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

// inspired from pypower https://github.com/rwl/PYPOWER/blob/master/pypower/fdpf.py

template<class LinearSolver, FDPFMethod XB_BX>
bool BaseFDPFAlgo<LinearSolver, XB_BX>::compute_pf(
    const EigenRefConstCplxSpMat     & Ybus,
    const Eigen::Ref<const CplxVect> & V,
    const Eigen::Ref<const CplxVect> & Sbus,
    const Eigen::Ref<const IntVect>  & slack_ids,
    const Eigen::Ref<const RealVect> & slack_weights,
    const Eigen::Ref<const IntVect>  & pv,
    const Eigen::Ref<const IntVect>  & pq_in,
    int                              max_iter,
    real_type                        tol
)
{
    /**
    This method uses the newton raphson algorithm to compute voltage angles and magnitudes at each bus
    of the system.
    If the Ybus matrix changed, please uses the appropriate method to recomptue it!
    **/
    reset_timer();
    if(!is_linear_solver_valid()) return false;
    if(_solver_control.need_reset_solver() || 
       _solver_control.has_dimension_changed() ||
       _solver_control.ybus_change_sparsity_pattern() ||
       _solver_control.has_ybus_some_coeffs_zero() ||
       _solver_control.has_slack_participate_changed() ||
       _solver_control.has_pv_changed() ||
       _solver_control.has_pq_changed()){
       reset();
    }

    err_ = ErrorType::NoError;  // reset the error if previous error happened
    auto timer = CustTimer();

    // the other slack buses are PV, but for the ones the voltage-control plan has PQ (a load
    // or a static generator joining the active power balancing): see retrieve_pv_pq_with_slack
    Eigen::VectorXi my_pv, pq;
    retrieve_pv_pq_with_slack(slack_ids, pv, pq_in, my_pv, pq);
    // the member, not a local: LSGrid::compute_results needs the converged value to
    // recover the raw per-bus mismatch out of mis_bus_ (see slack_absorbed_)
    //
    // A seed, and only a seed: generation minus load answers the active balance at a
    // flat start of a lossless grid and nowhere else. calibrate_slack_absorbed
    // re-solves that balance on every mismatch this solve evaluates, starting with
    // the first one below -- which is what makes the state converge instead of
    // staying at the guess, as it did for as long as nothing ever wrote to it.
    slack_absorbed_ = std::real(Sbus.sum());  // initial guess for slack_absorbed
    real_type & slack_absorbed = slack_absorbed_;
    // more than one slack BUS, i.e. something to distribute; see dist_slack_ for why
    // a single one makes the whole calibration unobservable.
    dist_slack_ = slack_ids.size() > 1;
    const auto slack_bus_id = slack_ids(0);
    
    // initialize once and for all the "inverse" of these vectors
    const auto n_pv = my_pv.size();
    Eigen::VectorXi pvpq(n_pv + pq.size());
    pvpq << my_pv, pq;  // pvpq = r_[pv, pq]
    const auto n_pvpq = pvpq.size();
    // the reference keeps its angle; its magnitude is solved, as a PQ bus's, when nothing
    // pins it (a bus chosen as a pure angle reference): it joins the Q / Vm half only
    if(slack_ref_vm_is_free(slack_ids)){
        pq.conservativeResize(pq.size() + 1);
        pq(pq.size() - 1) = slack_bus_id;
    }
    const auto n_pq = pq.size();

    // fill the sparse matrix Bp and Bpp (depends on the method: BX or XB)
    bool new_grid_bp_bpp = false;
    if(need_factorize_ ||
       _solver_control.need_reset_solver() || 
       _solver_control.has_dimension_changed() ||
       _solver_control.ybus_change_sparsity_pattern() ||
       _solver_control.has_ybus_some_coeffs_zero() ||
       _solver_control.need_recompute_ybus()
       ){
        // need to extract Bp and Bpp for the whole grid
        grid_Bp_ = Eigen::SparseMatrix<real_type> ();
        grid_Bpp_ = Eigen::SparseMatrix<real_type>(); 
        fillBp_Bpp(grid_Bp_, grid_Bpp_);
        new_grid_bp_bpp = true;
    }

    // init "my" matrices
    // fill the solver matrices Bp_ and Bpp_
    // Bp_ = Bp[array([pvpq]).T, pvpq].tocsc()
    // Bpp_ = Bpp[array([pq]).T, pq].tocsc()
    if(new_grid_bp_bpp ||
       _solver_control.has_slack_participate_changed() ||
       _solver_control.has_pv_changed() ||
       _solver_control.has_pq_changed()
       ){            
        std::vector<int> pvpq_inv(V.size(), -1);
        for(int inv_id=0; inv_id < n_pvpq; ++inv_id) pvpq_inv[pvpq(inv_id)] = inv_id;
        std::vector<int> pq_inv(V.size(), -1);
        for(int inv_id=0; inv_id < n_pq; ++inv_id) pq_inv[pq(inv_id)] = inv_id;
        fill_sparse_matrices(grid_Bp_, grid_Bpp_, pvpq_inv, pq_inv, n_pvpq, n_pq);
        need_factorize_ = true;  // linear solvers need to be reset
    }

    V_ = V;  // V = V0
    Vm_ = V_.array().abs();   // Vm = abs(V)
    Va_ = V_.array().arg();  // Va = angle(V)

    // first check, if the problem is already solved, i stop there
    // compute a first time the mismatch to initialize the slack bus
    evaluate_mismatch_into(Ybus, V, Sbus, slack_bus_id, slack_absorbed, slack_weights);
    // ... and put the distributed slack where that mismatch says it belongs, before
    // anything is read off it: a voltage that already meets the KCL is then converged
    // here, with the right distribution, rather than iterated on because of the seed.
    if(dist_slack_) calibrate_slack_absorbed(slack_absorbed, slack_weights);
    // mis / Vm out of place, so mis_bus_ keeps the raw mismatch -- see has_converged,
    // which does the same and says why.
    mis_over_vm_ = mis_bus_.array() / Vm_.array();
    p_ = mis_over_vm_(pvpq).real();  // P = mis[pvpq].real
    q_ = mis_over_vm_(pq).imag();  // Q = mis[pq].imag
    
    CplxVect tmp_va;
    nr_iter_ = 0; //current step
    // a non finite start (NaN in V) is not a solution, same test as has_converged
    const bool finite_start = mis_over_vm_.allFinite();
    if(!finite_start) err_ = ErrorType::InifiniteValue;
    bool converged = finite_start && _check_for_convergence(p_, q_, tol);
    bool res = true;  // have i converged or not

    while (finite_start & (!converged) & (nr_iter_ < max_iter)){
        nr_iter_++;

        if(need_factorize_){
            initialize();
            if(err_ != ErrorType::NoError){
                // I got an error during the initialization of the linear system, i need to stop here
                res = false;
                break;
            }
        }

        // do the P iteration (for Va)
        solve(_linear_solver_Bp, p_);  //  dVa = -Bp_solver.solve(P)  (solved in place, like the Q iteration below)
        if(err_ != ErrorType::NoError){
            // I got an error during the solving of the linear system, i need to stop here
            res = false;
            break;
        }
        Va_(pvpq) -= p_;  // Va[pvpq] = Va[pvpq] + dVa
        tmp_va.array() = (Va_.array().cos().template cast<cplx_type>() + my_i * Va_.array().sin().template cast<cplx_type>() );  // reused for Q iteration
        if(has_converged(tmp_va, Ybus, Sbus, slack_bus_id, slack_absorbed, slack_weights, pvpq, pq, tol)){
            converged = true;
            break;
        }
        // do the Q iterations (for Vm)
        solve(_linear_solver_Bpp, q_);  //  dVm = -Bpp_solver.solve(Q)
        if(err_ != ErrorType::NoError){
            // I got an error during the solving of the linear system, i need to stop here
            res = false;
            break;
        }
        Vm_(pq) -= q_;
        converged = has_converged(tmp_va, Ybus, Sbus, slack_bus_id, slack_absorbed, slack_weights, pvpq, pq, tol);
    }
    if(!converged){
        if (err_ == ErrorType::NoError) err_ = ErrorType::TooManyIterations;
        res = false;
    }
    // The reported angle is canonical, whatever the solve did to it: the wrap no
    // longer runs inside has_converged (it is invisible to everything in there --
    // see wrap_va), so it runs once, here, on every exit path. `Va_` is meaningful
    // on all of them: it is either the input, or an iterate. A no-op on a converged
    // solve, whose angles are already in range -- wrap_va asks before it acts.
    wrap_va(Va_);
    timer_total_nr_ += timer.duration();
    #ifdef __COUT_TIMES
        {
            const TimerJac tj = get_timers_jacobian();
            std::cout << "Computation time: " << "\n\t timer_initialize_: " << tj.timer_initialize_
                      << "\n\t timer_Fx_: " << timer_Fx_
                      << "\n\t timer_check_: " << timer_check_
                      << "\n\t timer_solve_: " << tj.timer_solve_
                      << "\n\t timer_total_nr_: " << timer_total_nr_
                      << "\n\n";
        }
    #endif // __COUT_TIMES
    return res;
}

template<class LinearSolver, FDPFMethod XB_BX>
void BaseFDPFAlgo<LinearSolver, XB_BX>::fill_sparse_matrices(
    const EigenRefConstRealSpMat & grid_Bp,
    const EigenRefConstRealSpMat & grid_Bpp,
    const std::vector<int>       & pvpq_inv,
    const std::vector<int>       & pq_inv,
    size_t                       n_pvpq,
    size_t                       n_pq)
{
  /**
   Init Bp_ and Bpp_ such that:
    // Bp_ = grid_Bp[array([pvpq]).T, pvpq].tocsc() # splu requires a CSC matrix
    // Bpp_ = grid_Bpp[array([pq]).T, pq].tocsc()
   **/
  aux_fill_sparse_matrices(grid_Bp, pvpq_inv, n_pvpq, Bp_);
  aux_fill_sparse_matrices(grid_Bpp, pq_inv, n_pq, Bpp_);
}

template<class LinearSolver, FDPFMethod XB_BX>
void BaseFDPFAlgo<LinearSolver, XB_BX>::aux_fill_sparse_matrices(
    const EigenRefConstRealSpMat   & grid_Bp_Bpp,
    const std::vector<int>         & ind_inv,
    size_t                         mat_dim,
    Eigen::SparseMatrix<real_type> & res)
{
    // clear previous matrix
    res = Eigen::SparseMatrix<real_type>(mat_dim, mat_dim);
    // compute the coefficients
    std::vector<Eigen::Triplet<real_type> > tripletList;
    tripletList.reserve(grid_Bp_Bpp.nonZeros());
    for (int k = 0; k < grid_Bp_Bpp.outerSize(); ++k){
        for (EigenRefConstRealSpMat::InnerIterator it(grid_Bp_Bpp, k); it; ++it){
            if ((ind_inv[it.row()] >= 0) && (ind_inv[it.col()] >= 0)){
                auto tmp = Eigen::Triplet<real_type>(ind_inv[it.row()], ind_inv[it.col()], it.value());
                tripletList.push_back(tmp);
            }
        }
    }
    // put them in the matrix
    res.setFromTriplets(tripletList.begin(), tripletList.end());
    res.makeCompressed();
}
