// Copyright (c) 2020-2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef YBUSPOLICY_H
#define YBUSPOLICY_H

#include "LSGrid.hpp"
#include "OperationalCheck.hpp"  // BranchRowModel

#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace ls2g {

/** The kinds of element a row trips by a per-element mask of YbusPolicy::Contingency on a
    ScenarioSweep (ContingencyElements on a ContingencyAnalysis): what they stamp is the same in
    every row, so what a row takes back is settled once per batch. **/
enum class InjectionTrip { STORAGE, SVC, HVDC };

/** What one contingency of a ContingencyAnalysis trips: branches (lines then
    transformers, the gridmodel numbering every batch class uses), shunts, loads and
    generators, by their own ids. Ordered field by field, branches first, so a set of
    branch-only contingencies keeps the order a set of branch sets had.

    `branches_side1` / `branches_side2`: the branches the contingency opens at that end
    only, the other end staying connected (half-open, as OpenLoadFlow keeps a branch
    whose breaker opens at one end: it still carries its charging current from the
    other end). A branch is in one of the three branch sets at most.

    `sgens`, `storages`, `svcs`, `hvdcs`: the static generators, storage units, static var
    compensators and HVDC lines (both converter stations) it trips (what they stamp leaves
    the row). **/
struct LS2G_API ContingencyElements {
    std::set<int> branches;
    std::set<int> shunts;
    std::set<int> loads;
    std::set<int> gens;
    std::set<int> branches_side1;
    std::set<int> branches_side2;
    std::set<int> sgens;
    std::set<int> storages;
    std::set<int> svcs;
    std::set<int> hvdcs;

    bool operator<(const ContingencyElements & other) const {
        return std::tie(branches, shunts, loads, gens, branches_side1, branches_side2, sgens, storages, svcs, hvdcs) <
               std::tie(other.branches, other.shunts, other.loads, other.gens, other.branches_side1, other.branches_side2, other.sgens, other.storages, other.svcs, other.hvdcs);
    }
    bool operator==(const ContingencyElements & other) const {
        return std::tie(branches, shunts, loads, gens, branches_side1, branches_side2, sgens, storages, svcs, hvdcs) ==
               std::tie(other.branches, other.shunts, other.loads, other.gens, other.branches_side1, other.branches_side2, other.sgens, other.storages, other.svcs, other.hvdcs);
    }
    const std::set<int> & of(InjectionTrip kind) const {
        switch(kind){
            case InjectionTrip::SVC: return svcs;
            case InjectionTrip::HVDC: return hvdcs;
            case InjectionTrip::STORAGE:
            default: return storages;
        }
    }
    bool empty() const {
        return branches.empty() && shunts.empty() && loads.empty() && gens.empty() &&
               branches_side1.empty() && branches_side2.empty() && sgens.empty() && storages.empty() && svcs.empty() && hvdcs.empty();
    }
    /** trips these too. A branch opened at both ends, by either or by the two together, is
        no longer in the sets of one end **/
    void merge(const ContingencyElements & other) {
        branches.insert(other.branches.begin(), other.branches.end());
        shunts.insert(other.shunts.begin(), other.shunts.end());
        loads.insert(other.loads.begin(), other.loads.end());
        gens.insert(other.gens.begin(), other.gens.end());
        branches_side1.insert(other.branches_side1.begin(), other.branches_side1.end());
        branches_side2.insert(other.branches_side2.begin(), other.branches_side2.end());
        sgens.insert(other.sgens.begin(), other.sgens.end());
        storages.insert(other.storages.begin(), other.storages.end());
        svcs.insert(other.svcs.begin(), other.svcs.end());
        hvdcs.insert(other.hvdcs.begin(), other.hvdcs.end());
        for(int branch_id : branches_side1) if(branches_side2.count(branch_id)) branches.insert(branch_id);
        for(int branch_id : branches){
            branches_side1.erase(branch_id);
            branches_side2.erase(branch_id);
        }
    }
    /** every branch the contingency opens, at both ends or at one (sorted): what carries
        no flow worth reporting, and what the outer loops see as open **/
    std::vector<int> branches_out() const {
        std::set<int> res(branches);
        res.insert(branches_side1.begin(), branches_side1.end());
        res.insert(branches_side2.begin(), branches_side2.end());
        return std::vector<int>(res.begin(), res.end());
    }
};

/**
Policy controlling how (if at all) a `BaseBatchSweep` instantiation's admittance matrix
varies from step to step. The two nested structs below are the only two states this
axis takes; see `BaseBatchSweep.hpp` for how they combine with `SbusPolicy` and
`BatchInitKind` into the four algorithms built on top of this template.

Deliberately free of any back-reference to the owning `BaseBatchSweep`: every method
takes the grid / solver-space state it needs as an explicit parameter, so this struct
can be embedded as a plain member with no CRTP-style cycle.
 **/
struct LS2G_API YbusPolicy
{
    // the per-row branch parameters of ScenarioSweep set_line_parameters /
    // set_trafo_parameters: one row per simulation, one column per branch named
    using ParamRealMat = Eigen::Matrix<real_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    using ParamCplxMat = Eigen::Matrix<cplx_type, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

    /** The branches of one kind (lines, or transformers) whose parameters a ScenarioSweep's
        rows give, and their value in each row: `ids` the elements (container numbering),
        each matrix one row per simulation and one column per id. A NaN cell keeps the
        grid's value (a complex one when either part is NaN). r, x, h1, h2 are in pu, as
        update_physical_parameters takes them -- for a transformer the neutral values, its
        tap changers' corrections applied on top; `ratio` and `shift` (radian) what
        change_ratio / change_shift take, transformers only (no column for lines).
        Empty: never set. **/
    struct BranchParams {
        std::vector<int> ids;
        ParamRealMat r;
        ParamRealMat x;
        ParamCplxMat h1;
        ParamCplxMat h2;
        ParamRealMat ratio;
        ParamRealMat shift;
        bool empty() const { return ids.empty(); }
        void clear() { *this = BranchParams(); }
    };

    /** the topology is fixed for the whole batch (TimeSeries, InjectionSweep): no
        state, no work -- the `BaseBatchSweep` per-step loop's before_step/after_step
        hooks are empty for this policy and the compiler elides them entirely. **/
    struct NOOP {
        static constexpr bool supports_contingency = false;
    };

    /** each step disconnects a set of lines/trafos (branch ids, numbered lines-then-
        trafos), emulated by editing the admittance matrix coefficients rather than
        rebuilding it from scratch (used by ContingencyAnalysis and ScenarioSweep).
        Holds its own Coeff-list bookkeeping, moved verbatim from the pre-refactor
        `ContingencyAnalysis`.

        LS2G_API here (not just on the enclosing YbusPolicy) is required, not
        decorative: this nested struct's methods are defined out-of-line in
        YbusPolicy.cpp (part of lightsim2grid_core) and called directly from
        BaseBatchSweep's inline (header-defined) is_grid_connected_after_contingency()
        / pick_angle_ref_bus(), which get compiled into lightsim2grid_cpp.pyd -- a
        *different* DLL on Windows. MSVC's dllexport does NOT propagate from an
        enclosing class to a nested one, so without this the symbols are simply
        missing from lightsim2grid_core.dll's export table (LNK2001 "unresolved
        external symbol" when linking lightsim2grid_cpp.pyd) even though every
        GCC/Clang build (default symbol visibility is far more permissive) links
        fine regardless. **/
    struct LS2G_API Contingency {
        static constexpr bool supports_contingency = true;

        // registered contingencies (ContingencyAnalysis): what each one trips, see
        // ContingencyElements. A std::set, NOT unordered: callers (my_defaults_vect(),
        // clean_flows()) rely on the ordering, which is the row order. Mutated directly
        // by BaseBatchSweep's add_n1/add_nk/add_contingency/remove_*/... (those stay on
        // BaseBatchSweep: they need the element counts for bounds-checking, which this
        // policy deliberately does not know about).
        std::set<ContingencyElements> li_defaults;
        // li_defaults in row order (ContingencyAnalysis), refreshed with the
        // coefficients by init_li_coeffs: what row i trips, without walking the set, with
        // what its switches disconnect besides (li_projected)
        std::vector<ContingencyElements> li_rows;
        // per row of li_defaults, what the switches disconnect once it is tripped (see
        // BaseBatchSweep::_prepare_projected_trips). Empty: nothing, in any row
        std::vector<ContingencyElements> li_projected;
        // for each entry of li_defaults (ContingencyAnalysis) -- or each row of
        // line_mask/trafo_mask (ScenarioSweep) -- the Ybus coefficients to remove/
        // re-add to emulate it, in the same order. Moved verbatim (as a container)
        // from ContingencyAnalysis::_li_coeffs; ScenarioSweep reuses the same field
        // via init_li_coeffs_from_masks below instead of init_li_coeffs, li_defaults
        // staying empty/unused on that path. A shunt the entry trips is one diagonal
        // coefficient (AC: it is an admittance; nothing in DC, see li_sbus_dp).
        std::vector<std::vector<Coeff> > li_coeffs;
        // aligned with li_coeffs: what to ADD to the entry's injection (solver bus id,
        // per unit), what the matrix edit does not carry:
        //  - DC, a phase shifter the entry disconnects: it is not in the matrix, its
        //    shift is a pair of injections at its two buses
        //    (TrafoContainer::hack_Sbus_for_dc_phase_shifter), so taking its
        //    coefficients out of Bbus leaves them behind -- the opposite pair, here;
        //  - DC, a shunt the entry trips: its active part, which DC puts in Pbus;
        //  - a load, a generator, a static generator or a storage unit the entry trips (ContingencyAnalysis, whose
        //    injection is fixed; ScenarioSweep takes them out of its own per-row
        //    injection, see SbusPolicy::Vary): the opposite of what it stamps, its
        //    active power and, in AC, its reactive power (a generator's only when it
        //    does not regulate voltage, as GeneratorContainer stamps it).
        // Empty for an entry that needs none of that.
        std::vector<std::vector<std::pair<int, cplx_type> > > li_sbus_dp;

        // dense row-aligned contingency masks (ScenarioSweep only): row i, column j
        // True means "deactivate this branch for step i". Empty (0 rows) means "never
        // set" -- treated as all-False. Columns: line_mask has one per powerline,
        // trafo_mask one per trafo; branch ids are numbered lines-then-trafos, same
        // convention as everywhere else in this file.
        Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> line_mask;
        Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> trafo_mask;
        // same, one column per storage unit (ScenarioSweep set_contingency_storages)
        Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> storage_mask;
        // same, one column per SVC (ScenarioSweep set_contingency_svcs)
        Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> svc_mask;
        // same, one column per hvdc line (ScenarioSweep set_contingency_hvdcs)
        Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> hvdc_mask;
        const Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> & mask_of(InjectionTrip kind) const {
            switch(kind){
                case InjectionTrip::HVDC: return hvdc_mask;
                case InjectionTrip::SVC: return svc_mask;
                case InjectionTrip::STORAGE:
                default: return storage_mask;
            }
        }
        // same, one column per shunt (ScenarioSweep set_contingency_shunts): a shunt is
        // an admittance, so it lives with the branches, as a diagonal coefficient
        Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> shunt_mask;

        // ScenarioSweep set_line_parameters / set_trafo_parameters: the parameters the
        // rows give some lines / transformers (see BranchParams). Registrations, like the
        // masks; resolve_branch_models turns them into each row's pi models.
        BranchParams line_params;
        BranchParams trafo_params;

        // per row, the pi model of every branch it gives parameters of its own (sorted by
        // branch id, gridmodel numbering), into `out` (one vector per row; emptied when no
        // parameter was ever set). A row whose cells are all NaN for a branch keeps it
        // out. Raises std::invalid_argument for a model that is not finite (r and x both
        // 0, or x 0 in DC), naming the row and the element.
        void resolve_branch_models(const LSGrid & grid_model,
                                   bool ac_solver_used,
                                   size_t n_line,
                                   Eigen::Index nb_steps,
                                   std::vector<std::vector<BranchRowModel> > & out) const;

        // per row, the branches (gridmodel numbering, lines then trafos, sorted) that
        // the row's topological action disconnects on top of the masks (ScenarioSweep
        // set_topo_actions; see BaseBatchSweep::_maybe_resolve_topology, which fills it
        // once per compute(), less the branches the row's masks take out: the contingency
        // wins, see BaseBatchSweep::_contingency_wins).
        // Empty (0 rows) means "no topological action". Read wherever the masks are:
        // branch_ids_for_row merges the two.
        std::vector<std::vector<int> > topo_branches_off;

        // per row, the branches the row's action places itself: an end moved to another
        // busbar, or a branch disconnected in the base grid reconnected (ScenarioSweep
        // set_topo_actions). Solver numbering. `base_on`: whether the branch is
        // connected in the base grid (its base contribution is then taken out first).
        // The row's contribution goes in with the branch's RAW block (yac_11..22 /
        // ydc_*: both ends closed), at the row's buses -- entries the base pattern
        // may not hold, reserved up front by BaseBatchSweep::_maybe_reserve_union_pattern.
        struct BranchPlacement {
            int branch_id;
            int bus1_solver;
            int bus2_solver;
            bool base_on;
        };
        std::vector<std::vector<BranchPlacement> > topo_branches_moved;

        // builds li_coeffs from li_defaults (see the pre-refactor
        // ContingencyAnalysis::init_li_coeffs). `grid_model`/`n_line` supply what used
        // to come from the owning class's _grid_model/n_line_ members.
        void init_li_coeffs(const LSGrid & grid_model,
                            bool ac_solver_used,
                            const SolverBusIdVect & id_me_to_solver,
                            size_t n_line);

        // builds li_coeffs from line_mask/trafo_mask instead of li_defaults: one entry
        // per row of `nb_steps`, in row order (ScenarioSweep's per-scenario mask is
        // row-aligned with its injections, unlike ContingencyAnalysis's set of
        // distinct scenarios). A row with both masks empty/all-False produces an
        // empty coefficient list for that step (no branch touched).
        // `row_models`: per row, the branches it gives parameters of its own (see
        // BranchRowModel, sorted by branch id; empty, or one vector per row): their
        // stamped block goes from the grid's to the row's, unless the row disconnects
        // the branch (its grid block simply goes) or places it (the row's raw block goes
        // in at the row's buses).
        void init_li_coeffs_from_masks(const LSGrid & grid_model,
                                       bool ac_solver_used,
                                       const SolverBusIdVect & id_me_to_solver,
                                       size_t n_line,
                                       Eigen::Index nb_steps,
                                       const std::vector<std::vector<BranchRowModel> > & row_models = {});

        // per-row branch ids (gridmodel numbering, lines then trafos) implied by
        // line_mask/trafo_mask row `row` -- the ScenarioSweep counterpart of
        // ContingencyAnalysis's my_defaults_vect()-derived skip list (used by
        // BaseBatchSweep::_row_skip_branch_ids to exclude a row's own disconnected
        // branches from that row's current-limit checks), read directly off the row
        // instead of a precomputed cache, merged with topo_branches_off[row]. Empty
        // if neither mask was ever set and no action disconnects a branch on that row.
        std::vector<int> branch_ids_for_row(Eigen::Index row, size_t n_line) const;
        // per-row shunt ids implied by shunt_mask row `row` (sorted, empty if never set)
        std::vector<int> shunt_ids_for_row(Eigen::Index row) const;
        // whether row `row` trips that shunt / load / generator: its contingency
        // (ContingencyAnalysis, li_rows) or its shunt mask (ScenarioSweep; its loads and
        // generators are SbusPolicy::Vary's)
        bool shunt_off_in_row(size_t row, int shunt_id) const {
            if(row < li_rows.size()) return li_rows[row].shunts.count(shunt_id) > 0;
            return shunt_mask.rows() > 0 && static_cast<Eigen::Index>(row) < shunt_mask.rows() &&
                   shunt_id < shunt_mask.cols() && shunt_mask(static_cast<Eigen::Index>(row), shunt_id);
        }
        bool load_off_in_row(size_t row, int load_id) const {
            return row < li_rows.size() && li_rows[row].loads.count(load_id) > 0;
        }
        bool gen_off_in_row(size_t row, int gen_id) const {
            return row < li_rows.size() && li_rows[row].gens.count(gen_id) > 0;
        }
        // what row `row` trips of that kind (sorted): its contingency (ContingencyAnalysis,
        // li_rows) or its mask (ScenarioSweep)
        std::vector<int> ids_for_row(InjectionTrip kind, size_t row) const {
            if(row < li_rows.size()){
                const std::set<int> & ids = li_rows[row].of(kind);
                return std::vector<int>(ids.begin(), ids.end());
            }
            std::vector<int> res;
            const auto & mask = mask_of(kind);
            if(static_cast<Eigen::Index>(row) >= mask.rows()) return res;
            for(Eigen::Index col = 0; col < mask.cols(); ++col){
                if(mask(static_cast<Eigen::Index>(row), col)) res.push_back(static_cast<int>(col));
            }
            return res;
        }
        bool tripped_in_row(InjectionTrip kind, size_t row, int el_id) const {
            if(row < li_rows.size()) return li_rows[row].of(kind).count(el_id) > 0;
            const auto & mask = mask_of(kind);
            return static_cast<Eigen::Index>(row) < mask.rows() && el_id < mask.cols() &&
                   mask(static_cast<Eigen::Index>(row), el_id);
        }
        // whether the contingency (or the masks) of row `row` opens that end (1 or 2) of a
        // branch (gridmodel numbering, lines then transformers)
        bool branch_side_off_in_row(size_t row, int branch_id, int side, int n_line) const {
            if(row < li_rows.size()){
                const std::set<int> & one_side = side == 1 ? li_rows[row].branches_side1 : li_rows[row].branches_side2;
                return li_rows[row].branches.count(branch_id) > 0 || one_side.count(branch_id) > 0;
            }
            const auto & mask = branch_id < n_line ? line_mask : trafo_mask;
            const Eigen::Index col = branch_id < n_line ? branch_id : branch_id - n_line;
            return static_cast<Eigen::Index>(row) < mask.rows() && col < mask.cols() && mask(static_cast<Eigen::Index>(row), col);
        }
        // whether some row trips an element of that kind satisfying `pred`
        template<class Pred>
        bool any_tripped(InjectionTrip kind, Pred pred) const {
            for(const ContingencyElements & cont : li_rows){
                for(int el_id : cont.of(kind)) if(pred(el_id)) return true;
            }
            const auto & mask = mask_of(kind);
            for(Eigen::Index col = 0; col < mask.cols(); ++col){
                if(mask.col(col).any() && pred(static_cast<int>(col))) return true;
            }
            return false;
        }
        // whether any contingency trips a generator (ContingencyAnalysis)
        bool has_gen_off() const {
            for(const ContingencyElements & el : li_defaults) if(!el.gens.empty()) return true;
            for(const ContingencyElements & el : li_projected) if(!el.gens.empty()) return true;
            return false;
        }

        // remove / re-add one contingency's coefficients from/to Ybus (AC) or the
        // algo's own internal Ybus (DC). Whether the grid stays connected after the
        // removal is NOT decided here: BaseBatchSweep settles it once per
        // contingency, before the row loop, from one depth-first search of the base
        // graph (see BusGraph and BaseBatchSweep::_prepare_connectivity) -- a
        // search per row, on a matrix that is the base one but for four entries, was
        // what these two calls used to cost. Neither reads nor writes any
        // Contingency state, so both are static.
        static void remove_from_Ybus(Eigen::SparseMatrix<cplx_type> & Ybus,
                                     const std::vector<Coeff> & coeffs,
                                     bool ac_solver_used,
                                     AlgorithmSelector & algo);
        static void readd_to_Ybus(Eigen::SparseMatrix<cplx_type> & Ybus,
                                  const std::vector<Coeff> & coeffs,
                                  bool ac_solver_used,
                                  AlgorithmSelector & algo);

        private:
            // the row's own contribution of a branch placed by its action, as
            // coefficients to REMOVE (negated: remove_from_Ybus's -= adds them)
            static void _append_placement_coeffs(const BranchPlacement & placement,
                                                 const LSGrid & grid_model,
                                                 bool ac_solver_used,
                                                 size_t n_line,
                                                 std::vector<Coeff> & out,
                                                 const BranchPiModel * model = nullptr);
            // a branch the row gives parameters of its own (and leaves where the grid has
            // it): what the grid stamps for it minus what `model` stamps, on the same
            // entries, into `coeffs`; in DC the change of a phase shifter's injection pair
            // into `sbus_dp` (see li_sbus_dp). Nothing for a branch off in the grid.
            static void _append_param_coeffs(int branch_id,
                                             const BranchPiModel & model,
                                             const LSGrid & grid_model,
                                             bool ac_solver_used,
                                             const SolverBusIdVect & id_me_to_solver,
                                             size_t n_line,
                                             std::vector<Coeff> & coeffs,
                                             std::vector<std::pair<int, cplx_type> > & sbus_dp);
            // what tripping these shunts / loads / generators adds to an entry: a
            // diagonal coefficient per shunt (AC) into `coeffs`, and into `sbus_dp`
            // the injection terms li_sbus_dp describes. An element off in the base grid
            // is not in the matrix nor in the injection: nothing to take out.
            static void _append_shunt_trips(const std::vector<int> & shunt_ids,
                                            const LSGrid & grid_model,
                                            bool ac_solver_used,
                                            const SolverBusIdVect & id_me_to_solver,
                                            std::vector<Coeff> & coeffs,
                                            std::vector<std::pair<int, cplx_type> > & sbus_dp);
            static void _append_load_trips(const std::vector<int> & load_ids,
                                           const LSGrid & grid_model,
                                           bool ac_solver_used,
                                           const SolverBusIdVect & id_me_to_solver,
                                           std::vector<std::pair<int, cplx_type> > & sbus_dp);
            static void _append_gen_trips(const std::vector<int> & gen_ids,
                                          const LSGrid & grid_model,
                                          bool ac_solver_used,
                                          const SolverBusIdVect & id_me_to_solver,
                                          std::vector<std::pair<int, cplx_type> > & sbus_dp);
            static void _append_sgen_trips(const std::set<int> & sgen_ids,
                                           const LSGrid & grid_model,
                                           bool ac_solver_used,
                                           const SolverBusIdVect & id_me_to_solver,
                                           std::vector<std::pair<int, cplx_type> > & sbus_dp);
            // an SVC's b0 (a diagonal coefficient, AC) into `coeffs`, the reactive setpoint of one in
            // REACTIVE_POWER mode into `sbus_dp` (one in VOLTAGE mode is left out of the batch)
            static void _append_svc_trips(const std::set<int> & svc_ids,
                                          const LSGrid & grid_model,
                                          bool ac_solver_used,
                                          const SolverBusIdVect & id_me_to_solver,
                                          std::vector<Coeff> & coeffs,
                                          std::vector<std::pair<int, cplx_type> > & sbus_dp);
            // both converter stations of the line out of `sbus_dp` (what a station stamps: its
            // active setpoint, and the reactive one of a station that does not regulate voltage)
            static void _append_hvdc_trips(const std::set<int> & hvdc_ids,
                                           const LSGrid & grid_model,
                                           bool ac_solver_used,
                                           const SolverBusIdVect & id_me_to_solver,
                                           std::vector<std::pair<int, cplx_type> > & sbus_dp);
            static void _append_storage_trips(const std::set<int> & storage_ids,
                                              const LSGrid & grid_model,
                                              bool ac_solver_used,
                                              const SolverBusIdVect & id_me_to_solver,
                                              std::vector<std::pair<int, cplx_type> > & sbus_dp);
            // shared by init_li_coeffs and init_li_coeffs_from_masks: the Ybus
            // coefficients (up to 4 per branch) that emulate disconnecting exactly
            // `branch_ids` (gridmodel numbering, lines then trafos), and -- in DC -- the
            // phase-shift injections that go with them (see li_sbus_dp), into
            // `dc_shift_dp` (overwritten).
            static std::vector<Coeff> _coeffs_for_branch_ids(const std::vector<int> & branch_ids,
                                                              const LSGrid & grid_model,
                                                              bool ac_solver_used,
                                                              const SolverBusIdVect & id_me_to_solver,
                                                              size_t n_line,
                                                              std::vector<std::pair<int, cplx_type> > & dc_shift_dp);
            // the coefficients (and DC injections, appended to `dc_shift_dp`) that open
            // `branch_ids` at side `open_side` (1 or 2) only, appended to `coeffs`. AC: the
            // branch's block goes, and the Kron-reduced end it keeps comes back (what
            // BranchContainer stamps for a branch open at one end). DC: one open end is
            // the whole branch out, as fillBdc has it. A branch already open at that end
            // in the grid changes nothing; one open at its other end goes entirely.
            static void _append_one_side_trips(const std::set<int> & branch_ids,
                                               int open_side,
                                               const LSGrid & grid_model,
                                               bool ac_solver_used,
                                               const SolverBusIdVect & id_me_to_solver,
                                               size_t n_line,
                                               std::vector<Coeff> & coeffs,
                                               std::vector<std::pair<int, cplx_type> > & dc_shift_dp);
    };
};

} // namespace ls2g

#endif  // YBUSPOLICY_H
