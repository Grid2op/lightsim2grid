# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

from typing import Dict, Mapping, Optional, Tuple

import numpy as np

from ..lightsim2grid_cpp import GridDeltaCPP, LSGrid  # type: ignore


class GridDelta:
    """
    The difference between two grids with the same elements and the same structure, applied to
    the first one to give the second, field for field.

    .. code-block:: python

        from lightsim2grid.network import GridDelta

        delta = GridDelta.from_grids(g1, g2)
        delta.apply(g1)           # g1 now equals g2
        g = delta.apply(g1, copy=True, load_p=False)   # a new grid, the load active powers of g1

    A delta holds the statuses, the buses, the set-points, the limits, the control modes and the
    branches' impedances and shunt admittances that differ, compared exactly (two NaN being
    equal): the fields of the ``ATTR_*_SETPOINTS`` lists of
    :mod:`lightsim2grid.network.compare_lsgrid`. A transformer's are its neutral values (and
    its neutral ratio), which its taps apply to. Everything else is the "structure" (ids, names,
    substations, tap tables and the other physical parameters, see :func:`parameters`) the two
    grids must share, or the solver settings and the results, which a delta ignores. See
    :doc:`/grid_delta`.
    """

    def __init__(self, _cpp=None):
        self._cpp = _cpp if _cpp is not None else GridDeltaCPP()

    # ---- making one ------------------------------------------------------------------
    @classmethod
    def from_grids(cls, g1: LSGrid, g2: LSGrid, tol: float = 1e-8, store_names: bool = False) -> "GridDelta":
        """
        The delta that turns `g1` into `g2`.

        Parameters
        ----------
        g1, g2: :class:`~lightsim2grid.network.LSGrid`
            Two grids with the same elements, substations and busbars per substation, and every
            element given a substation id (every converter does that).
        tol: ``float``
            How far apart the structure (tap tables, ...) of the two grids may be. The fields of a
            delta, a branch's impedance included, are compared exactly.
        store_names: ``bool``
            Also store the names of the elements the delta holds, so that :func:`apply` can check
            them (``names_robust``). Every such element must have a name.

        Raises
        ------
        RuntimeError
            When an element has no substation id, when the two grids do not have the same
            elements, or when their structure differs by more than `tol`.
        """
        return cls(GridDeltaCPP.from_grids(g1, g2, tol, store_names))

    @classmethod
    def from_arrays(cls, grid: LSGrid, values: Mapping[str, Tuple]) -> "GridDelta":
        """
        The delta that gives elements of `grid` the values given, without a second grid: what
        a caller who holds the next state as arrays (a time series, a scenario) applies in one
        call, instead of one setter call per element.

        .. code-block:: python

            delta = GridDelta.from_arrays(grid, {
                "load_p": (load_ids, p_mw),
                "gen_status": (gen_ids, connected),
                "trafo_ratio_tap": (trafo_ids, positions),
            })
            delta.apply(grid)

        Parameters
        ----------
        grid: :class:`~lightsim2grid.network.LSGrid`
            The grid the delta is made for: its element counts, substations and line-status
            flags are the delta's (as for ``from_grids(grid, grid)``). Every element needs a
            substation id.
        values: ``dict``
            Per field, named as in :func:`all_fields` (``"load_p"``, ``"line_status1"``, ...):
            the ids of the elements, in any order but each once, and their values. Every value
            is read as a float, and in an integer field must be an integer exactly: a boolean
            field takes 0 or 1, a busbar field (``*_bus``, ``*_bus1``, ``*_bus2``) the busbar of
            the element's end in its substation (from 1, -1 for none), a bus field (a regulated
            bus, ``grid_angle_ref_bus``) a bus id of the grid (-1 for none).

        Returns
        -------
        :class:`GridDelta`
            Without names (see ``store_names`` of :func:`from_grids`). A delta made from the
            values ``from_grids(g1, g2)`` holds is equal to it.

        Raises
        ------
        RuntimeError
            When a field is unknown, an id is out of range or given twice for a field, ids and
            values differ in size, or a value is not one its field can hold. Whether an element
            can take the value (a tap position its changer has, ...) is checked by :func:`apply`,
            before it writes anything.
        """
        arrays = {}
        for name, (ids, vals) in values.items():
            ids = np.asarray(ids).reshape(-1)
            if ids.size:
                # cast to int32 only what fits: a float id would be truncated, a large one wrapped
                if ids.dtype.kind not in "iu":
                    raise RuntimeError(f"GridDelta: from_arrays: the ids of {name} are {ids.dtype}, not integers.")
                bad = ids[(ids < np.iinfo(np.int32).min) | (ids > np.iinfo(np.int32).max)]
                if bad.size:
                    raise RuntimeError(f"GridDelta: from_arrays: {name} names id {bad[0]}, out of range.")
            arrays[name] = (ids.astype(np.int32), np.asarray(vals, dtype=np.float64).reshape(-1))
        return cls(GridDeltaCPP.from_arrays(grid, arrays))

    @staticmethod
    def read_arrays(grid: LSGrid) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
        """
        Every field of every element of `grid`, as :func:`from_arrays` takes them: per field,
        the ids ``0`` to ``n - 1`` and their values. ``from_arrays(g1, read_arrays(g2))`` turns
        ``g1`` into ``g2`` when the two grids share their structure (see :func:`parameters`):
        what a caller who builds the grid of each state on its own gives to a single grid.
        """
        return GridDeltaCPP.read_arrays(grid)

    @staticmethod
    def parameters(grid: LSGrid) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
        """
        Per kind (``"load"``, ``"line"``, ...), the physical parameters of its elements which a
        delta cannot change and :func:`from_grids` requires the same: a transformer's tap side,
        tap tables and shift-dependent impedance, the capability curves, the shunt sections, an
        HVDC line's losses and its stations' types, a bus's nominal voltage, the grid's base
        power. Those of element ``id`` are ``values[offsets[id]:offsets[id + 1]]``, as
        ``{kind: (offsets, values)}``. The substations of the elements are not among them (the
        grid gives those), nor a branch's impedance and shunt admittances and a transformer's
        neutral ratio, which are fields of a delta (``line_r``, ``trafo_x``, ...).
        """
        return GridDeltaCPP.parameters(grid)

    # ---- using one -------------------------------------------------------------------
    def apply(self, grid: LSGrid, /, copy: bool = False, names_robust: bool = False, **switches) -> LSGrid:
        """
        Write the delta into `grid`, and return it.

        Parameters
        ----------
        grid: :class:`~lightsim2grid.network.LSGrid`
            The grid to modify, in place unless `copy` is set.
        copy: ``bool``
            Leave `grid` untouched and return a modified copy of it.
        names_robust: ``bool``
            Check that every element the delta writes has, in `grid`, the name it had where the
            delta was made (a delta made with ``store_names=True``).
        switches: keyword arguments
            Fields not to apply, see :func:`filtered`: ``load_p=False``, ``topology=False``,
            ``grid=False`` (`grid` is positional only), ...

        Notes
        -----
        Every check is made before anything is written: the element counts, substations and
        busbars per substation; the grid's line-status flags (``ignore_status_global``,
        ``synch_status_both_side``), which must be those of the grids the delta was made from,
        the two being equal; every element id and bus of the delta; and with `names_robust`
        the names. Anything else is trusted: a delta applied to a grid with another structure
        than the one it was made for gives a grid that is neither.

        The fields the delta holds take its values, the others keep the grid's own. The
        grid's set-point tolerance (:func:`~lightsim2grid.network.LSGrid.set_setpoint_change_tol`)
        is ``0`` while it applies, so every value is written exactly, and the grid's setters
        tell the solver what changed as for any other change.
        """
        delta = self.filtered(**switches) if switches else self
        if copy:
            grid = grid.copy()
        delta._cpp.apply(grid, names_robust)
        return grid

    def filtered(self, **switches) -> "GridDelta":
        """
        A copy holding only the fields switched on: every field is, unless a switch covering it
        is ``False``.

        A switch is a field (``load_p``, ``gen_v``, ``line_status``, ``trafo_ratio``, ... see
        :func:`all_fields`), an element kind (``load``, ``gen``, ``sgen``, ``storage``,
        ``shunt``, ``svc``, ``line``, ``trafo``, ``dcline``, ``bus``, ``grid``) or a group:
        ``topology`` (the busbar of the elements' own ends), ``status`` (every status),
        ``injections``, ``slack``, ``limits``, ``parameters`` (a branch's impedance and shunt
        admittances, a transformer's neutral ratio; see :func:`switch_fields`). The most specific
        switch wins (``load=False, load_q=True`` keeps the reactive power of the loads only),
        and between two groups ``False`` wins.

        The status and the busbar of an element go together: with its status switched on and
        its busbar off, an element whose status changes still gets its busbar (a reconnection
        needs one); with its status off and its busbar on, it stays connected or disconnected
        as it was, and gets the busbar.

        A unit's slack weight follows whether it can join (``gen_slack_weight`` follows
        ``gen_can_join_slack``, the same for a storage unit, a load and a static generator):
        where the delta changes whether a unit can join the slack, the weight is kept if that
        field is, dropped if it is not, whatever its own switch. A weight that changes alone, and ``slack_status``, obey their
        own switch. The same goes for an SVC's standby thresholds and set-points
        (``svc_standby_low_vm``, ...), which follow ``svc_standby``.
        """
        return GridDelta(self._cpp.filtered({str(nm): bool(val) for nm, val in switches.items()}))

    @staticmethod
    def _mask_args(fields, elements, substations):
        if fields is None:
            fields = []
        elif isinstance(fields, str):
            fields = [fields]
        elements = {} if elements is None else {str(kind): [int(i) for i in ids] for kind, ids in elements.items()}
        substations = [] if substations is None else [int(sub) for sub in substations]
        return [str(nm) for nm in fields], elements, substations

    _CUT_BRANCHES = ("delta", "grid", "split")

    def select(self, fields=None, elements=None, substations=None, grid: Optional[LSGrid] = None,
               cut_branches: str = "delta") -> "GridDelta":
        """
        A copy holding only the entries that match: their field is one of ``fields`` and their
        element one of ``elements`` or has an end at one of ``substations``.

        Parameters
        ----------
        fields: ``list``
            Switch names (a field, an element kind or a group, see :func:`switch_names`).
            ``None``: every field.
        elements: ``dict``
            Element ids per kind name, *eg* ``{"line": [3], "load": [0, 5]}``.
        substations: ``list``
            Substation ids; an element matches when one of its ends is there.
        grid: :class:`LSGrid`
            The grid the result will be applied to: needed for ``substations`` (a delta holds
            no substation ids), and for a branch keeping some of its statuses only.
        cut_branches: ``str``
            What to do with a branch whose two ends both change status (it is opened or closed
            as a whole) when only one of its ends matches: ``"delta"`` (the default) switches
            it as in the delta, both ends; ``"grid"`` leaves it as it is in the grid the result
            is applied to; ``"split"`` takes each end on its own. See the notes.

        Notes
        -----
        With neither ``elements`` nor ``substations``, every element matches, and the
        grid-level fields too; with either, the grid-level fields never do.

        A branch is matched end by end: its ``status1``, ``bus1``, ``limit1``, ``v1`` and
        ``station1_*`` fields at the substation of its side 1, those of side 2 at side 2, and
        its other fields (its global status, its taps...) when either end matches.
        ``elements`` takes a branch whole. The status and the busbar of an end go together as
        in :func:`filtered`, and so do a slack participant's weights and its flag.

        A branch opened or closed as a whole (its two ends change status) and matched at one
        end only is never split, unless asked: with ``cut_branches="delta"`` it is switched
        as in the delta, its three statuses and the busbars of both ends; with ``"grid"`` it
        keeps its statuses and busbars. This holds when ``fields`` cover the three statuses of
        the branch (``"status"``, the kind name or every field); a field naming one end alone
        (``"line_status1"``) asks for that end only.

        With ``cut_branches="split"``, or when a field names one end alone, each end is taken
        on its own: the statuses the branch ends with are those the grid's own setters give
        under its line-status flags (see :func:`LSGrid.set_synch_status_both_side`), worked
        out on a copy of ``grid``. One end can then be closed and the other open.

        Examples
        --------
        .. code-block:: python

            back = GridDelta.from_grids(g_th, g_t)
            # only the injections of g_t, then the topology of one substation of g_t
            g = back.select(["load_p", "load_q", "gen_p", "storage_p"]).apply(g_th, copy=True)
            back.select(["topology", "status"], substations=[sub], grid=g).apply(g)
            # one line opened or closed as in g_t
            back.select(["status", "topology"], elements={"line": [line_id]}).apply(g)

        A line between substations ``s1`` and ``s2`` is closed in a grid ``grid_a`` and open at
        both ends in a grid ``grid_b``:

        .. code-block:: python

            a_to_b = GridDelta.from_grids(grid_a, grid_b)  # opens the line
            b_to_a = GridDelta.from_grids(grid_b, grid_a)  # closes it, on the busbars of grid_a
            topo = ["topology", "status"]

            # every change but those at s1: the line is open at both ends
            g = a_to_b.drop(topo, substations=[s1], grid=grid_a).apply(grid_a, copy=True)
            # the same, keeping the line as in grid_a: closed
            g = a_to_b.drop(topo, substations=[s1], grid=grid_a, cut_branches="grid").apply(grid_a, copy=True)

            # the changes at s1 only: the line is closed at both ends, on the busbars of grid_a
            g = b_to_a.select(topo, substations=[s1], grid=grid_b).apply(grid_b, copy=True)
            # the same, keeping the line as in grid_b: open
            g = b_to_a.select(topo, substations=[s1], grid=grid_b, cut_branches="grid").apply(grid_b, copy=True)

            # one end only: closed at s1, open at s2
            g = b_to_a.select(topo, substations=[s1], grid=grid_b, cut_branches="split").apply(grid_b, copy=True)

        With ``"delta"``, a part and its complement both switch the line, so applying one after
        the other still gives the whole delta. To count the line with the changes at ``s1``
        (for instance to check that "every change but those at s1" and "the changes at s1,
        undone" give the same grid), take ``"grid"`` in the part that leaves ``s1`` and
        ``"delta"`` in the part that keeps it: the line is closed in both.

        .. code-block:: python

            g1 = a_to_b.drop(topo, substations=[s1], grid=grid_a, cut_branches="grid").apply(grid_a, copy=True)
            g2 = b_to_a.select(topo, substations=[s1], grid=grid_b, cut_branches="delta").apply(grid_b, copy=True)
            # g1 and g2 agree
        """
        return GridDelta(self._cpp.select(*self._mask_args(fields, elements, substations), grid,
                                          self._check_cut(cut_branches)))

    def drop(self, fields=None, elements=None, substations=None, grid: Optional[LSGrid] = None,
             cut_branches: str = "delta") -> "GridDelta":
        """
        A copy without the entries that match: the complement of :func:`select`, with the same
        arguments and the same rules. A branch opened or closed as a whole and matched at one
        end only is taken as ``cut_branches`` says, not as its complement: with ``"delta"``,
        ``select`` and ``drop`` both switch it.

        Examples
        --------
        .. code-block:: python

            # every change from g_t to g_th, but the topology of one substation
            fwd = GridDelta.from_grids(g_t, g_th)
            g = fwd.drop(["topology", "status"], substations=[sub], grid=g_t).apply(g_t, copy=True)
        """
        return GridDelta(self._cpp.drop(*self._mask_args(fields, elements, substations), grid,
                                        self._check_cut(cut_branches)))

    def without(self, other: "GridDelta", grid: Optional[LSGrid] = None, cut_branches: str = "delta") -> "GridDelta":
        """
        The changes of this delta that ``other`` does not make as well: its entries, but those
        ``other`` holds with the same value. Neither delta is applied first, and neither has
        to come before the other in time: with ``d_a`` and ``d_b`` both made from a reference
        grid, ``d_b.without(d_a)`` is what ``d_b`` changes in that grid and ``d_a`` does not.

        Parameters
        ----------
        other: :class:`GridDelta`
            A delta with the same header: the same element counts, substations, busbars per
            substation and line-status flags (typically made from the same reference grid).
        grid: :class:`LSGrid`
            The grid the result will be applied to, needed only for a branch whose statuses
            are split (``cut_branches="split"``).
        cut_branches: ``str``
            What to do with a branch opened or closed as a whole whose two ends do not both
            differ from ``other``, as in :func:`select`: ``"delta"`` (the default), ``"grid"``
            or ``"split"``.

        Notes
        -----
        What is set together is taken together: the connection of an element's end (its status
        and its busbar), the fields one setter writes (a generator's reactive limits, a
        regulation with its target...), a slack participant's weight with its flag. When one
        differs from ``other``, the others are kept with it: a load reconnected on busbar 2 by
        ``other`` and on busbar 3 by this delta is reconnected on busbar 3 by the result.

        The result is a delta from the same reference grid as this one, and applies to it.
        Applied to another grid, it relies on that grid for what it does not hold (a slack
        weight needs the generator to take part in the slack there); its statuses and busbars
        alone do not.

        A branch opened or closed as a whole by this delta (both its ends change status) is
        not split when only one of its ends differs from ``other``, for instance when
        ``other`` opens one of its ends and this delta both: ``"delta"`` keeps its whole
        change (it is opened at both ends), ``"grid"`` leaves it out (it stays as in the grid
        the result is applied to), ``"split"`` keeps the end that differs only.

        The result is a :class:`GridDelta` like any other: :func:`select`, :func:`drop`,
        :func:`apply` and the rest work on it.

        Examples
        --------
        .. code-block:: python

            d_a = GridDelta.from_grids(grid_ref, grid_a)   # changes substation i
            d_b = GridDelta.from_grids(grid_ref, grid_b)   # changes substations i and j, i as d_a does
            r = d_b.without(d_a)                           # substation j only
            g = r.apply(grid_ref, copy=True)               # grid_ref, with substation j as in grid_b
            # its topology part, on top of grid_a
            g = r.select(["topology", "status"]).apply(d_a.apply(grid_ref, copy=True))
        """
        if not isinstance(other, GridDelta):
            raise TypeError(f"without takes a GridDelta, not a {type(other).__name__}")
        return GridDelta(self._cpp.without(other._cpp, grid, self._check_cut(cut_branches)))

    @classmethod
    def _check_cut(cls, cut_branches):
        if cut_branches not in cls._CUT_BRANCHES:
            raise ValueError(f"cut_branches is one of {cls._CUT_BRANCHES}, not {cut_branches!r}")
        return str(cut_branches)

    # ---- what it holds ---------------------------------------------------------------
    def fields(self) -> list:
        """The fields it holds, as ``<kind>_<field>``."""
        return list(self._cpp.fields())

    @staticmethod
    def all_fields() -> list:
        """Every field a delta can hold, as ``<kind>_<field>``."""
        return list(GridDeltaCPP.all_fields())

    @staticmethod
    def switch_names() -> list:
        """Every name a switch of :func:`filtered` can take."""
        return list(GridDeltaCPP.switch_names())

    @staticmethod
    def switch_fields(switch_name: str) -> list:
        """The fields a switch of :func:`filtered` stands for."""
        return list(GridDeltaCPP.switch_fields(switch_name))

    @property
    def has_names(self) -> bool:
        """Whether it was made with ``store_names=True``."""
        return self._cpp.has_names()

    def __len__(self) -> int:
        """The number of values it holds."""
        return self._cpp.nb_entries()

    def __eq__(self, other) -> bool:
        if not isinstance(other, GridDelta):
            return NotImplemented
        return self._cpp == other._cpp

    __hash__ = None

    def __repr__(self) -> str:
        return f"GridDelta({len(self)} values in {len(self.fields())} fields)"

    # ---- its topology, as a TopoAction ----------------------------------------------
    def to_topo_action(self, grid: LSGrid):
        """
        The topology part of the delta, the statuses and busbars of the loads, generators,
        storage units, lines and transformers, as a :class:`lightsim2grid.lightEnv.TopoAction`
        (grid2op semantics), to play it as a row of
        :func:`lightsim2grid.scenarioSweep.ScenarioSweepCPP.set_topo_actions` or in a
        :class:`lightsim2grid.lightEnv.LightEnv`. The set-points are not part of it.

        Parameters
        ----------
        grid: :class:`~lightsim2grid.network.LSGrid`
            The grid the delta is meant for. A delta holds only what differs: the grid says
            the busbar an element is reconnected on when the delta does not move it, and the
            status of an element the delta only moves.

        Returns
        -------
        :class:`lightsim2grid.lightEnv.TopoAction`
            Not checked yet (see its ``check_validity``). Every element of the delta's topology
            is in it: a branch with both its ends (``set_bus`` ``-1`` on both to disconnect it,
            its two busbars otherwise), so that every branch ends on the buses the delta gives
            it whatever its state before.

        Raises
        ------
        ValueError
            On what a ``TopoAction`` cannot express, naming the element: a static generator,
            shunt, SVC or HVDC line moved or switched; one end of a branch opened alone; a busbar
            changed on an element that is disconnected in the end (it does not change the
            powerflow, only a later reconnection, and is not dropped silently).
        """
        from lightsim2grid.lightEnv import TopoAction, ElementType
        state = self._cpp._get_state()
        _, header, vtypes, _, meta, ids, ints, _, _, _ = state
        kinds = list(GridDeltaCPP.kind_names())
        counts = header[:len(kinds)]
        n_sub = header[len(kinds)]
        topo_fields = ("status", "status1", "status2", "bus", "bus1", "bus2")
        # per kind, per topology field: element id -> value
        values = {}
        for sec in range(len(vtypes)):
            kind_id, field_id, dense = meta[3 * sec], meta[3 * sec + 1], meta[3 * sec + 2]
            kind = kinds[kind_id]
            field = GridDeltaCPP.kind_fields(kind)[field_id]
            if field not in topo_fields:
                continue
            sec_ids = range(counts[kind_id]) if dense else ids[sec]
            values.setdefault(kind, {}).setdefault(field, {}).update(zip(sec_ids, ints[sec]))
        for kind, name in (("sgen", "static generator"), ("shunt", "shunt"), ("svc", "SVC"), ("dcline", "HVDC line")):
            if kind in values:
                el_id = min(min(vals) for vals in values[kind].values())
                raise ValueError(f"GridDelta.to_topo_action: {name} {el_id} is moved or switched, which a "
                                 f"TopoAction cannot express.")

        def busbar_of(bus):
            return -1 if bus < 0 else int(bus) // n_sub + 1

        act = TopoAction()
        for kind, el_type, container in (("load", ElementType.load, grid.get_loads()),
                                         ("gen", ElementType.gen, grid.get_generators()),
                                         ("storage", ElementType.storage, grid.get_storages())):
            status = values.get(kind, {}).get("status", {})
            bus = values.get(kind, {}).get("bus", {})
            stored = container.get_bus_id()
            for el_id in sorted(set(status) | set(bus)):
                connected = bool(status[el_id]) if el_id in status else container[el_id].connected
                if not connected:
                    if el_id in bus:
                        raise ValueError(f"GridDelta.to_topo_action: {kind} {el_id} changes busbar but is "
                                         f"disconnected in the end, which a TopoAction cannot express.")
                    act.add_element(el_type, el_id, -1)
                else:
                    busbar = bus[el_id] if el_id in bus else busbar_of(stored[el_id])
                    act.add_element(el_type, el_id, int(busbar))
        for kind, side1, side2, container in (("line", ElementType.line_or, ElementType.line_ex, grid.get_lines()),
                                              ("trafo", ElementType.trafo_hv, ElementType.trafo_lv, grid.get_trafos())):
            vals = values.get(kind, {})
            touched = set().union(*[set(vals.get(nm, {})) for nm in topo_fields])
            stored1, stored2 = container.get_bus_id_side_1(), container.get_bus_id_side_2()
            for el_id in sorted(touched):
                el = container[el_id]
                status = vals.get("status", {}).get(el_id, el.connected_global)
                status1 = vals.get("status1", {}).get(el_id, el.connected1)
                status2 = vals.get("status2", {}).get(el_id, el.connected2)
                if not (bool(status) == bool(status1) == bool(status2)):
                    raise ValueError(f"GridDelta.to_topo_action: {kind} {el_id} has one end opened alone, "
                                     f"which a TopoAction cannot express.")
                bus1 = vals.get("bus1", {})
                bus2 = vals.get("bus2", {})
                if not status:
                    if el_id in bus1 or el_id in bus2:
                        raise ValueError(f"GridDelta.to_topo_action: {kind} {el_id} changes busbar but is "
                                         f"disconnected in the end, which a TopoAction cannot express.")
                    act.add_element(side1, el_id, -1)
                    act.add_element(side2, el_id, -1)
                else:
                    act.add_element(side1, el_id, int(bus1.get(el_id, busbar_of(stored1[el_id]))))
                    act.add_element(side2, el_id, int(bus2.get(el_id, busbar_of(stored2[el_id]))))
        return act

    # ---- files -----------------------------------------------------------------------
    def save_binary(self, path: str, atomic: bool = True) -> None:
        """
        Save the delta to a binary file, the format of :func:`LSGrid.save_binary` (the same
        header, format version and checks) under its own type, so a delta is never read as a
        grid. The suggested extension is ``.lsd``.

        By default the write is atomic: an existing file is only replaced once the new one is
        complete. See :doc:`/binary_serialization` for what such a file can and cannot travel
        across (other machines, other lightsim2grid versions).
        """
        self._cpp.save_binary(path, atomic)

    @classmethod
    def load_binary(cls, path: str) -> "GridDelta":
        """
        A delta saved with :func:`save_binary`. Raises ``RuntimeError`` on a file of another
        type or of an unsupported format, and on a corrupted or truncated one.
        """
        return cls(GridDeltaCPP.load_binary(path))

    # ---- pickle ----------------------------------------------------------------------
    def __getstate__(self):
        return self._cpp._get_state()

    def __setstate__(self, state):
        self._cpp = GridDeltaCPP._from_state(state)
