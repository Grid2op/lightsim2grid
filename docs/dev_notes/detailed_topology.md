# Detailed topology: what the rest of the library has not caught up with

**Design note, not documentation.** It is not part of the built documentation (the user page is
`docs/detailed_topology.rst`). It records the gaps found when `dev-switches` was brought up to
date with `dev_1.4.1` (December 2026): the detailed topology was written before the outer loops,
the slack refactor, `GridDelta`, the topology actions of the batches and of `LightEnv`, the
remedial actions of `ContingencyAnalysis` and `ContingencyPropagator`, and does not interact with
them yet. The list of what the first version deliberately leaves out (grid2op switch support, the
buses -> switches direction, compacting the per-bus storage, ...) is the `[TODO]` entry of
`CHANGELOG.rst`; it is not repeated here.

Already fixed during the sync: a switch reconnecting a unit held at a bound of the active power
balancing now releases it, as `update_topo` and `reactivate_*` do (`LSGrid::_project_substations`).

## 1. `init_from_pypowsybl(detailed_topology=True, olf_rules=True)` can fail to load

With `olf_rules`, a line or transformer with both ends on the same bus is disconnected, as
OpenLoadFlow discards it (`_olf_rules.branch_on_same_bus`, `_aux_add_lines.py`,
`_aux_add_trafos.py`). The switches still connect it, so the loader's own check that the
projection moves nothing (`_aux_add_detailed_topology.py`, after `project_switches`) raises, and
its message wrongly asks the user to report a disagreement between the loader and pypowsybl.
Reproduced on `create_ieee14()` plus a line with both ends on one bus-breaker bus.

To decide: refuse `olf_rules` with `detailed_topology` (as `fuse_zero_impedance_branches` is),
or make the rule survive a projection -- it is a property of the buses, so a later switch change
would have to apply it again (and undo it when the two ends separate).

Also worth a look: whatever else `olf_rules` (or any loader rule) turns off or on per element
(generators without voltage control are not a topology change, but any rule that disconnects an
element is in the same situation as the branch above).

## 2. `GridDelta` knows nothing of the switches

- A delta stores no switch position and its structure check ignores the node ids and the switch
  graph (`one_side_structure` / `two_sides_structure` in `src/core/grid_delta/GridDelta.cpp`).
  `from_grids(g1, g2).apply(g1)` reproduces g2's element buses but leaves g1's switches: the
  grid's elements and its switches then disagree.
- Nothing notices. `check_grid` only checks the declaration (`SubstationTopology::check_valid`);
  the "projection moves nothing" check exists only in the pypowsybl loader. The next
  `set_switch_open` / `update_switches` in a touched substation re-projects it and silently
  undoes that part of the delta. Busbar-section results are read through the (stale) labels
  (`SubstationContainer::fill_busbar_section_results`).
- `compare_network_input` (`lightsim2grid/network/compare_lsgrid.py`), the oracle of the delta
  tests, compares no switch state, node id or declaration. By that file's own rule the
  declaration and the node ids are structure, the switch positions set-points, the labels
  derived.
- The header's `n_busbar_per_sub` is the switch-capacity bound when a grid is loaded with
  `detailed_topology=True`: a delta between a grid loaded with it and one loaded without is
  refused, and nothing in the header says whether a grid has a detailed topology.

To decide: switch positions as a delta field (then `apply` sets them and projects, and the bus
fields of the described elements become derived), or `from_grids` / `apply` refuse a grid with a
detailed topology until that is done. `docs/grid_delta.rst` and `docs/detailed_topology.rst`
mention each other nowhere.

## 3. Bus labels move with the switches

With a detailed topology a substation's local bus ids are labels computed from the switch
positions: the components holding a busbar section first, in section order, then the others by
their lowest terminal node (`SubstationTopology::label`). Opening a coupler, or a section losing
its last feeder, renumbers the buses. Every stored bus id then silently designates other
equipment:

- the regulated bus of a remote voltage regulator (generators, SVCs, converter stations; a
  local one follows its own bus, `VoltageSourceContainer::_on_change_bus`, whose TODO already
  describes the remote case);
- the voltage-regulation target of the ratio tap changers and of the shunt sections;
- the angle reference (`angle_ref_bus_`), whether the user's choice or the rule's: it is only
  re-chosen when its bus leaves the grid (`_resolve_angle_ref_bus`);
- `GridDelta`'s bus entries (own busbar, `regulated_bus`, `ratio_regulated_bus`,
  `angle_ref_bus`, the per-bus voltage limits) and `GridDelta.to_topo_action`'s busbars.

The detailed topology is what makes a fix possible: a regulated *node* (or element) instead of
a regulated bus, resolved to a bus after each projection. The same holds for the angle
reference.

## 4. No path for switch actions in the batches, `LightEnv` and remedial actions

`TopoAction` (`src/core/light_env/topo_action.hpp`), `ScenarioSweep.set_topo_actions`,
`LightEnv.init_actions` and `ContingencyAnalysis.set_remedial_actions` take bus-level actions
only, and nothing in them knows about switches or node ids.

- The missing piece is a **preview of a projection**: the bus each terminal would get for a given
  set of switch positions, without changing the grid. Today `_project_substation` computes and
  applies in one go, and `_node_target` labels in place. `SubstationTopology` is a value type, so
  copying the touched substations, `set_open` + `label`, then reading `node_bus` is enough; the
  work is splitting `_project_substation` into "targets" and "apply".
- With it, a set of switch changes becomes a `TopoAction` (local bus = label), and plugs into the
  batches (`resolve_row_topo` already works without mutating the grid), the remedial actions
  and `LightEnv` unchanged. Two mismatches to settle: the projection moves shunts, static
  generators, SVCs and HVDC ends, which `TopoAction` cannot express (`TopoAction::Kind`); and
  half-open branch ends, which the batches refuse (`_branch_placement_refusal`).
- After `update_topo`, a `TopoAction` applied by `LightEnv`, or any direct mutator, the grid's
  switch positions are stale and nothing checks it (documented in `docs/detailed_topology.rst`).
  A "this substation is off its switches" flag, or the buses -> switches direction, is needed
  before switch and bus actions can be mixed on one grid.
- `topo_action_from_grid2op` (`lightsim2grid/lightEnv.py`) refuses the action types listed in
  `_UNSUPPORTED_MODIF` and silently drops any other: a switch modification added to grid2op
  would be ignored. Make it an allow-list, or add the switch flag to the list.
- Switch contingencies (an N-1 on a breaker) in the batches are still missing; see section 5 for
  what `ContingencyPropagator` already gives.

## 5. `ContingencyPropagator` reads the node-breaker topology a second time

`lightsim2grid/network/from_pypowsybl/_propagate_contingencies.py` scans pypowsybl itself (the
switches, the busbar sections, the element tables with their nodes, the internal connections per
voltage level) and shares nothing with `_aux_add_detailed_topology.py`. They disagree on:

- **fictitious breakers**: the propagator walks through them; the loader does not read the flag
  and stores a plain breaker;
- **converter stations**: a branch for the loader and for `SubstationTopology::label`, an injection
  for the propagator's "still fed" rule;
- **bus-breaker voltage levels**: synthetic nodes and breakers in the loader, ignored by the
  propagator;
- **dangling lines and three-winding transformers**: equipment for the propagator, absent from the
  loader;
- **internal connections**: read for every node-breaker voltage level by the loader, lazily (only
  where a node with equipment has no switch) by the propagator;
- the bus rule itself: powsybl's `isBusValid` in `label`, the propagator's own "fed" rule in
  `cut_off`.

Running the propagator off an `LSGrid` would need, at least, the fictitious flag stored and a
binding for the node -> terminals index (`SubstationTopology::terminals()` is not bound). The
propagator already turns a busbar-section contingency into the list of what it trips; a breaker
contingency is refused (`add_contingencies` rejects switch names).
