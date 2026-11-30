# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

from ..lightsim2grid_cpp import GridDeltaCPP, LSGrid  # type: ignore


class GridDelta:
    """
    The difference between two grids with the same elements and the same physical parameters,
    applied to the first one to give the second, field for field.

    .. code-block:: python

        from lightsim2grid.network import GridDelta

        delta = GridDelta.from_grids(g1, g2)
        delta.apply(g1)           # g1 now equals g2
        g = delta.apply(g1, copy=True, load_p=False)   # a new grid, the load active powers of g1

    A delta holds the statuses, the buses, the set-points, the limits and the control modes that
    differ, compared exactly (two NaN being equal): the fields of the ``ATTR_*_SETPOINTS`` lists
    of :mod:`lightsim2grid.network.compare_lsgrid`. Everything else is the "structure" (ids,
    names, substations, physical parameters) the two grids must share, or the solver settings
    and the results, which a delta ignores. See :doc:`/grid_delta`.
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
            How far apart the structure (physical parameters) of the two grids may be. The
            set-points are compared exactly.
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

    # ---- using one -------------------------------------------------------------------
    def apply(self, grid: LSGrid, copy: bool = False, names_robust: bool = False, **switches) -> LSGrid:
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
            Fields not to apply, see :func:`filtered`: ``load_p=False``, ``topology=False``, ...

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
        ``injections``, ``slack``, ``limits`` (see :func:`switch_fields`). The most specific
        switch wins (``load=False, load_q=True`` keeps the reactive power of the loads only),
        and between two groups ``False`` wins.

        The status and the busbar of an element go together: with its status switched on and
        its busbar off, an element whose status changes still gets its busbar (a reconnection
        needs one); with its status off and its busbar on, it stays connected or disconnected
        as it was, and gets the busbar.
        """
        return GridDelta(self._cpp.filtered({str(nm): bool(val) for nm, val in switches.items()}))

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
