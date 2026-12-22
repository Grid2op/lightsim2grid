// Copyright (c) 2026, RTE (https://www.rte-france.com)
// See AUTHORS.txt
// This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
// If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
// you can obtain one at http://mozilla.org/MPL/2.0/.
// SPDX-License-Identifier: MPL-2.0
// This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

#ifndef LS2G_GRID_DELTA_H
#define LS2G_GRID_DELTA_H

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "ls2g_api.hpp"
#include "Utils.hpp"

namespace ls2g {

class LSGrid;

/**
 * The difference between two grids with the same elements and the same structure: their
 * statuses, buses, set-points, limits, control modes, and their branches' impedances and shunt
 * admittances (a transformer's neutral ones, which its taps apply to, and its neutral ratio).
 * Applied to the first grid, it gives the second, field for field:
 *
 *     GridDelta d = GridDelta::from_grids(g1, g2);
 *     d.apply(g1);   // g1 now equals g2
 *
 * What is "structure" (the same in both grids, compared with a tolerance by `from_grids`) and
 * what is held in a delta (compared exactly, two NaN being equal) is the split of
 * lightsim2grid/network/compare_lsgrid.py, and docs/dev_notes/grid_delta.md lists it. Solver
 * settings and results are neither.
 *
 * A delta is a header (the element count of each kind, the number of substations and of
 * busbars per substation, both grids' line-status flags) and a list of sections, one per
 * (element kind, field) that differs: either the value of every element of the kind (dense)
 * or (id, value) pairs (sparse), whichever is smaller. The bus of an element's own end is
 * stored as its busbar (a LocalBusId, its substation being structure); a bus that is not the
 * element's own (a regulated bus, the reference slack bus) as (substation, busbar).
 *
 * `apply` is lazy: it checks the header and every entry against the target grid, and trusts
 * the caller for the rest (that the target has the structure the delta was made for). It
 * writes through the grid's own setters, so the AlgoControl flags are raised as for any
 * other change, and a warm solver stays warm where it can.
 */
class LS2G_API GridDelta
{
    public:
        // the element kinds, in the order of the header's counts. BUS holds the bus voltage
        // limits (one "element" per grid bus), GRID the grid-level fields (one element).
        enum Kind : int {LOAD = 0, GEN, SGEN, STORAGE, SHUNT, SVC, LINE, TRAFO, DCLINE, BUS, GRID};
        static constexpr int NB_KINDS = 11;

        // how a section's values are stored. BUSBAR: the busbar of the element's own end
        // (1-based, -1 none); BUS: a (substation, busbar) pair ((-1, -1) none).
        enum class ValueType : std::uint8_t {REAL = 0, INT = 1, BOOL = 2, BUSBAR = 3, BUS = 4};
        // how a REAL section's values are encoded in a file; only f64 for now, a lossy one
        // (f32, bf16) can come later without changing the layout
        enum class RealEncoding : std::uint8_t {F64 = 0};

        struct Section {
            int kind = 0;
            int field = 0;                  // index into the field list of the kind
            ValueType vtype = ValueType::REAL;
            bool dense = false;             // every element of the kind, in order, no ids
            std::vector<int> ids;           // sparse: the elements, increasing
            std::vector<real_type> reals;   // REAL
            std::vector<int> ints;          // INT, BOOL, BUSBAR: one per entry; BUS: two

            [[nodiscard]] std::size_t nb_entries() const;
            bool operator==(const Section & other) const;
        };

        struct Header {
            std::array<int, NB_KINDS> counts{};  // GRID: 1
            int n_sub = 0;
            int n_busbar_per_sub = 0;
            // the line-status flags of both grids (see LSGrid::set_ignore_status_global)
            bool ignore_status_global_1 = false;
            bool synch_status_both_side_1 = false;
            bool ignore_status_global_2 = false;
            bool synch_status_both_side_2 = false;
            bool operator==(const Header & other) const;
        };

        GridDelta() = default;

        /**
         * The delta that turns `g1` into `g2`. Throws when a grid has an element without a
         * substation id, when the two do not have the same element counts, substations and
         * busbars per substation, or when their structure differs by more than `tol` (names
         * exactly). With `store_names`, the names of the elements it holds are stored too
         * (see apply's `names_robust`), and an element without a name throws.
         */
        static GridDelta from_grids(const LSGrid & g1, const LSGrid & g2, real_type tol = 1e-8,
                                    bool store_names = false);

        /**
         * The delta that gives elements of `grid` the values of `values`, without a second grid:
         * per field (`<kind>_<field>`, as all_fields names it), the ids of the elements and their
         * values, in any order. The values are real numbers whatever the field: an integer, a
         * boolean (0 or 1), a busbar of the element's own end (1-based, -1 none) or a grid bus id
         * (a regulated bus, the angle reference; -1 none) must be one exactly. The header is
         * `grid`'s, as `from_grids(grid, grid)` makes it, and every element of `grid` needs a
         * substation id. A delta made from the values that `from_grids(g1, g2)` holds equals it.
         *
         * Throws, before anything is built, for an unknown field, an id out of range or given
         * twice in a field, ids and values of different sizes, or a value its field cannot hold.
         * What the values mean for the elements (a tap position the changer has, ...) is checked
         * by apply, as for any delta.
         */
        static GridDelta from_arrays(const LSGrid & grid,
                                     const std::map<std::string, std::pair<IntVect, RealVect> > & values);

        /**
         * Every field of every element of `grid`, as from_arrays takes them: per field, the ids
         * 0 to n - 1 and their values. `from_arrays(g1, read_arrays(g2))` turns g1 into g2 when
         * the two grids share their structure (see from_grids).
         */
        static std::map<std::string, std::pair<IntVect, RealVect> > read_arrays(const LSGrid & grid);

        /**
         * Per kind, the physical parameters of its elements which a delta cannot change and
         * from_grids requires the same (a transformer's tap side and tap tables, its
         * shift-dependent impedance, a generator's capability curve, a shunt's sections, an
         * HVDC line's losses and its stations' types, a bus's nominal voltage, the grid's base
         * power): those of element `id` are `values[offsets[id]:offsets[id + 1]]`, as {kind:
         * (offsets, values)}. Neither the substations of the elements (the grid gives those) nor
         * a branch's impedance and shunt admittances, nor a transformer's neutral ratio, which
         * are fields of a delta, are among them.
         */
        static std::map<std::string, std::pair<IntVect, RealVect> > parameters(const LSGrid & grid);

        /**
         * Write the delta into `grid`. Everything is checked first, and nothing is written
         * unless every check passes: the element counts, substations and busbars per
         * substation of the header, the grid's line-status flags (equal to those of the grid
         * the delta was made from, and the two grids' equal: a delta between grids with
         * different flags is not supported yet), every element id and bus of every entry,
         * and with `names_robust` the name of every element it writes (which needs a delta
         * made with `store_names`).
         *
         * The fields it holds take their values in the delta, the others keep the grid's:
         * a field one setter changes as a side effect of another (opening a converter
         * station disables the angle droop, moving a branch end can change its global
         * status) is written back. The grid's set-point tolerance is 0 for the duration.
         */
        void apply(LSGrid & grid, bool names_robust = false) const;

        // ---- partial application --------------------------------------------------------
        /**
         * The names a switch can take: every field (`load_p`, `line_status`, ...), every kind
         * (`load`, `gen`, ...), and the groups `topology` (the busbars of the elements' own
         * ends), `status` (every status), `injections`, `slack` and `limits`.
         */
        static std::vector<std::string> switch_names();
        /// the fields a switch name stands for
        static std::vector<std::string> switch_fields(const std::string & switch_name);
        /**
         * A copy holding only the sections whose field is switched on: every field is, unless a
         * switch covering it says false. The most specific switch wins (a field's own over its
         * kind's over a group's); between two groups, false wins. An unknown name throws.
         *
         * A status and its element's busbar are coupled: with the status on and the busbar
         * off, the busbar of an element whose status changes is kept, a reconnection needing
         * one. With the status off and the busbar on, an element stays as it is, connected or
         * not, and gets the busbar (apply keeps the fields the delta does not hold).
         *
         * A unit's slack weight (`slack_weight`) follows `can_join_slack`: where the delta
         * changes whether a unit can join the slack, the weight is kept if that field is,
         * dropped if it is not, whatever its own
         * switch says. A weight that changes alone obeys its own switch, and so does
         * `slack_status`. The same goes for an SVC's standby thresholds and set-points,
         * which follow its `standby` flag.
         */
        GridDelta filtered(const std::map<std::string, bool> & switches) const;

        /**
         * What select and drop do with a branch whose two end statuses both change, when only
         * one of its ends matches (a substation at one end): such a branch is never split.
         * DELTA: it switches as in the delta, its three statuses and both busbars. GRID: it
         * keeps the statuses and busbars of the grid the result is applied to. SPLIT: each end
         * is taken on its own, and the statuses it ends with are those the grid's setters give
         * under its line-status flags (one end can then be closed and the other open).
         */
        enum class CutBranches : int {DELTA = 0, GRID = 1, SPLIT = 2};

        /**
         * Part of the delta by field and by element. An entry matches when its field is one
         * of `fields` (switch names: a field, a kind or a group; none: every field) and its
         * element is one of `elements` (element ids per kind name) or has an end at one of
         * `substations` (none of either: every element). `select` keeps the entries that
         * match, `drop` the others.
         *
         * A branch is matched end by end: its `status1`, `bus1`, `limit1`, `v1` and
         * `station1_*` fields at the substation of its side 1, those of side 2 at side 2, its
         * other fields when either end is. `elements` takes a branch whole. The grid-level
         * fields match only when neither `elements` nor `substations` is given.
         *
         * A branch whose two end statuses both change, with one end matching and the other
         * not, is taken as `cut_branches` says (when `fields` cover its three statuses; a
         * field naming one end alone splits it). The status and the busbar of an end, and a
         * slack participant's weights and its flag, are coupled as in `filtered`. When a branch
         * keeps some of its statuses and not others,
         * the statuses it ends with are those the grid's own setters give, under its
         * line-status flags: they are worked out on a copy of `grid` and held as such.
         *
         * `grid` is the grid the result will be applied to: needed for `substations` (a delta
         * holds no substation ids) and for a branch whose statuses are split, and checked
         * against the header as `apply` does. An unknown name, kind, id or substation throws.
         */
        GridDelta select(const std::vector<std::string> & fields,
                         const std::map<std::string, std::vector<int> > & elements,
                         const std::vector<int> & substations,
                         const LSGrid * grid = nullptr,
                         CutBranches cut_branches = CutBranches::DELTA) const;
        /// the complement of `select`, see there (a branch cut is taken as `cut_branches` says, in
        /// both: with DELTA, select and drop both switch it)
        GridDelta drop(const std::vector<std::string> & fields,
                       const std::map<std::string, std::vector<int> > & elements,
                       const std::vector<int> & substations,
                       const LSGrid * grid = nullptr,
                       CutBranches cut_branches = CutBranches::DELTA) const;

        /**
         * The changes of this delta that `other` does not make as well: its entries, but those
         * `other` holds with the same value. Neither is applied first: with `d_a` and `d_b` both
         * from a reference grid, `d_b.without(d_a)` is what `d_b` changes in it that `d_a`
         * does not. Both deltas must have the same header (element counts, substations,
         * busbars per substation, line-status flags).
         *
         * What is set together is taken whole: the connection of an element's end (its status
         * and its busbar), the fields one setter writes, a slack participant's weight with its
         * flag. When one differs from `other`, the others are kept with it. A branch whose two end statuses both
         * change, with the connection of one end differing from `other` and that of the other
         * end not, is taken as `cut_branches` says (see select). `grid`, the grid the result
         * will be applied to, is needed only for a branch whose statuses are split.
         */
        GridDelta without(const GridDelta & other, const LSGrid * grid = nullptr,
                          CutBranches cut_branches = CutBranches::DELTA) const;

        // ---- what it holds ------------------------------------------------------------
        /// "<kind>_<field>" of every field a delta can hold, in their order
        static std::vector<std::string> all_fields();
        /// the kind names ("load", "gen", ...), by Kind
        static const std::vector<std::string> & kind_names();
        /// the field names of a kind ("p", "q", ...), in the order of Section::field
        static std::vector<std::string> kind_fields(const std::string & kind_name);
        /// "<kind>_<field>" of each section, in their order
        [[nodiscard]] std::vector<std::string> fields() const;
        /// the number of values it holds, over all its sections
        [[nodiscard]] std::size_t nb_entries() const;
        [[nodiscard]] bool empty() const { return sections_.empty(); }
        [[nodiscard]] const Header & header() const { return header_; }
        [[nodiscard]] const std::vector<Section> & sections() const { return sections_; }
        [[nodiscard]] bool has_names() const { return has_names_; }
        bool operator==(const GridDelta & other) const;
        bool operator!=(const GridDelta & other) const { return !(*this == other); }

        // ---- state, for pickle and the binary format -----------------------------------
        // /!\ if you change this layout, bump BINARY_FORMAT_VERSION (BinaryArchive.hpp)
        using StateRes = std::tuple<
            int,                                     // layout of this state (1)
            std::vector<int>,                        // header: the counts, n_sub, busbars per substation,
                                                     // the four line-status flags, has_names
            std::vector<std::uint8_t>,               // per section: its ValueType
            std::vector<std::uint8_t>,               // per section: the RealEncoding of its reals (F64)
            std::vector<int>,                        // per section: kind, field, dense
            std::vector<std::vector<int> >,          // per section: its ids
            std::vector<std::vector<int> >,          // per section: its ints
            std::vector<std::vector<real_type> >,    // per section: its reals
            std::vector<std::vector<int> >,          // per kind: the elements named
            std::vector<std::vector<std::string> >   // per kind: their names
            >;
        [[nodiscard]] StateRes get_state() const;
        /// checks the state is consistent (kinds, fields and value types of the table, sizes,
        /// ids in range): a pickle or a file is not trusted input
        void set_state(StateRes & state);

        // the binary format of the grids (BinaryArchive): the same header, format version,
        // size checks and atomic write, under its own type tag. Suggested extension: .lsd
        void save_binary(const std::string & path, bool atomic = true) const;
        static GridDelta load_binary(const std::string & path);
        static const char * binary_type_tag() { return "GridDelta"; }

    private:
        Header header_;
        std::vector<Section> sections_;
        // with store_names: per kind, the elements named (increasing) and their names
        bool has_names_ = false;
        std::array<std::vector<int>, NB_KINDS> name_ids_;
        std::array<std::vector<std::string>, NB_KINDS> names_;

        void _check_target(const LSGrid & grid, bool names_robust) const;
        // the names of the elements `res` still writes
        void _keep_names_of(GridDelta & res) const;
        // filtered / select / drop: given which entries are kept (per section), the fields a
        // setter writes from a flag (a unit's slack weight from its membership) made to go
        // with that flag where the delta changes it
        void _followers_go_with_their_flags(std::vector<std::vector<bool> > & kept) const;
        // select (keep) or drop
        GridDelta _masked(const std::vector<std::string> & fields,
                          const std::map<std::string, std::vector<int> > & elements,
                          const std::vector<int> & substations, const LSGrid * grid, bool keep,
                          CutBranches cut_branches) const;
        // the second half of select / drop / without: given which entries are kept (per section)
        // and which end of each element is taken (to tell a branch cut), the branches cut, the
        // statuses split, the status-busbar coupling, and the result
        GridDelta _finish(std::vector<std::vector<bool> > & kept,
                          const std::array<std::vector<char>, NB_KINDS> & end1,
                          const std::array<std::vector<char>, NB_KINDS> & end2,
                          const std::array<bool, NB_KINDS> & cut_applies,
                          const LSGrid * grid, CutBranches cut_branches, const std::string & what) const;
};

}  // namespace ls2g

#endif  // LS2G_GRID_DELTA_H
