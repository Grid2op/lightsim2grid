# Detailed topology: what the rest of the library has not caught up with

**Design note, not documentation.** It is not part of the built documentation (the user page is
`docs/detailed_topology.rst`). It records the gaps found when `dev-switches` was brought up to
date with `dev_1.4.1` (December 2026): the detailed topology was written before the outer loops,
the slack refactor, `GridDelta`, the topology actions of the batches and of `LightEnv`, the
remedial actions of `ContingencyAnalysis` and `ContingencyPropagator`, and does not interact with
them yet (sections 1-5), and two design ideas for mixing switch and bus actions on one grid
(sections 6-7). The list of what the first version deliberately leaves out (grid2op switch support, the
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
  before switch and bus actions can be mixed on one grid: section 6 proposes the flag, section 7
  the buses -> switches direction.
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

## 6. Proposal: a per-substation view, so that switch and bus actions can be mixed

**Idea (to be designed, nothing implemented).** Each substation (a voltage level in powsybl)
carries a tag saying which description of its topology is authoritative:

- `NODE_BREAKER`: the switches are. Element buses are what the projection of the switch
  positions gives (what the detailed topology does today for every described substation).
- `BUS_BREAKER`: the element buses are. Each element keeps only its bus (`-1` disconnected, as
  always); the switches of the substation are kept but no longer used, neither projected nor
  trusted.

A substation without a detailed topology is `BUS_BREAKER` and stays so.

**Transitions.**

- A *bus-breaker action* on a `NODE_BREAKER` substation is always allowed and turns it
  `BUS_BREAKER`: `update_topo`, `change_bus_*`, `deactivate_*` / `reactivate_*` (a status change
  is a bus action: `-1`), `TopoAction::apply_to_gridmodel` (hence `LightEnv`), `GridDelta.apply`.
  Every element of the substation keeps the bus it had and the action is applied on top. A
  branch is touched at both its substations when its global status changes, at one when only one
  end moves. Changing an injection (p, q, v set-point) is not a topology action and changes no
  tag.
- A *switch action* (`set_switch_open`, `update_switches`) on a `NODE_BREAKER` substation works as
  today: move the switches, project the substation.
- A *switch action* on a `BUS_BREAKER` substation (one with switches, that a bus action took off
  them) is refused, as a first step, **unless it sets every switch of that substation** (decided). That
  gives a complete switch state again: the substation goes back to `NODE_BREAKER` and is
  projected. Later this could be relaxed, e.g. by first computing switches matching the current
  buses (section 7) and then applying a partial switch action on top.

To decide: the exact reading of "every switch". Every operable switch of the substation, or the
retained ones only? Internal connections cannot be operated and stay out of it.

**What it fixes, and what it touches.**

- Section 4's stale-switch problem disappears: a grid never holds switch positions that
  silently contradict its element buses. The mode says which of the two is true, and a
  projection never undoes a bus action, because it skips `BUS_BREAKER` substations.
- `project_switches` projects the `NODE_BREAKER` substations only. Is there an explicit "back to
  node breaker from the current switch positions" call, i.e. accept losing the bus action?
- The tag is grid state: copy, pickle, binary format (a format bump), `check_grid`, and the
  Python surface (`SubstationInfo`, a getter / setter per substation).
- `GridDelta` (section 2): the tag per substation, and the switch positions of the
  `NODE_BREAKER` ones, become delta fields. The bus fields of the elements in `NODE_BREAKER`
  substations are then derived from the switches.
- Bus labels (section 3): in `BUS_BREAKER` the local bus ids are the action's. Going back to
  `NODE_BREAKER` relabels, which is where the stored bus ids (regulated buses, angle reference)
  must be re-resolved.
- Cost: every direct mutator gains one branch on the substation's tag, and only when the grid has
  a detailed topology. `update_topo` sits on grid2op's hot path, so measure it, A/B on a grid
  without a detailed topology, which must not move at all.
- Batches: rows never mutate the grid, so a `TopoAction` row does not flip the base grid's tags.
  A switch action per row would go through the preview of section 4, which only makes sense on a
  `NODE_BREAKER` substation (or with the full switch state, as above).
- pypowsybl's own bus-breaker voltage levels (today: one synthetic node per bus, one synthetic
  breaker per terminal) could simply load as `BUS_BREAKER`. Their bus-breaker switches (between
  buses) are then the open question: keep the synthetic model, or treat those switches as the
  substation's switches in its own view.

## 7. Buses -> switches: which switches give a requested bus assignment

**A separate problem from section 6** (grid2op's `compute_switches_position`, in the `[TODO]` of
`CHANGELOG.rst`). Given a `NODE_BREAKER` substation and a target bus for each of its terminals,
find switch positions whose projection gives that assignment. Preferably the fewest changes
from the current positions, and preferably only switches one is allowed to operate.

**The target is a partition, not labels.** Local bus ids are labels that depend on the switch
positions (section 3). What the switches must produce is the grouping of terminals into buses
plus the disconnected ones; the numbering then follows from `label`. A solution is checked by
projecting it (the preview of section 4) and comparing the partitions. Comparing ids would
reject correct answers.

**Constraints to respect.**

- Every terminal on a bus must reach, through closed switches, the other terminals of that bus,
  and no terminal of another bus. A disconnected terminal must not end up in a component that is
  a bus.
- The resulting component must be a valid bus by powsybl's rule (`SubstationTopology::label`):
  a busbar section with a feeder, or a branch with at least two feeders. Otherwise its terminals
  come out disconnected.
- Internal connections are always closed. `retained` switches are the ones a bus-breaker view
  keeps: they are the natural candidates to operate.
- Practical operation: a feeder moves between sections through its disconnectors, sections are
  split or joined by couplers, and a terminal is disconnected by its breaker. Whether to model
  "a breaker for load, a disconnector off load" (switching sequences) or only the final state is
  a scope decision. The final state is enough for a power flow.

**Approach.** In general this is hard: building one connected set of closed switches per bus,
pairwise disjoint, is a disjoint Steiner tree problem, NP-hard on an arbitrary graph. It stays
cheap here, and needs no advanced numerical solver:

- one substation at a time, and a substation is a small graph (tens of nodes, at most a few
  hundred switches);
- separating two buses is always possible (open more switches), so the only real work is
  connecting each bus; a disconnected terminal is its breaker opened;
- the objective is simple: a switch that does not merge two buses keeps its position, so "fewest
  changes" is "close only what a connection needs, open only what separates".

The plan, in order (revised after the proof of concept below):

1. **The busbar sections first, on a reduced graph.** Map each terminal to the sections it reaches
   through its own bay, without crossing another section (usually terminal -> breaker ->
   disconnector -> section), and each section to the sections it reaches through one coupler.
   Backtrack over the sections, giving each a target bus or none, so that every terminal's bus
   has a section in its bay and the sections of one bus are linked by couplers. This is a
   *candidate generator*, not the answer: the reduced graph over-approximates (a coupler whose
   side lands on several sections links all of them, though it can serve only one pair at a
   time), so each candidate goes through step 2 and the check, and a wrong one is simply dropped.
   This is the heuristic of the ad-hoc switch support in a grid2op branch, where it is the whole
   solver: there, complex substations (a coupler with a side that can land on several sections)
   defeat it. Used only to propose candidates, that weakness costs a rejected candidate, not a
   wrong answer.
2. **Shortest paths on the full switch graph.** Weight a closed switch 0 and an open one 1,
   connect each bus's terminals (and the sections step 1 gave it) by shortest paths through nodes
   no other bus uses (a Steiner tree heuristic). Entering a node next to another bus's terminal
   carries a large penalty: that node is the other terminal's bay, and taking it cuts the
   terminal off its sections. Also run once without step 1 ("free" trees, a few orders of the
   buses), and keep, over all candidates, the answer that changes the fewest switches.
3. **Exact fallback, only if a real substation defeats steps 1 and 2**: a small integer program. A
   0/1 variable per switch and per (node, bus), a flow per bus for the connectivity, the number of
   switches changed as the objective, and the bus validity rule as a few linear constraints.
   Milliseconds with any off-the-shelf solver, e.g. `scipy.optimize.milp` (HiGHS, scipy >= 1.9).
   scipy is only an optional dependency of lightsim2grid today (the `matpower` extra), so this path
   adds an optional dependency; nothing goes into the C++ core. The proof of concept never needed
   it.

Two details that the snapshots showed matter, after the trees are built and the remaining switches
are decided (a switch already closed stays closed unless it joins two buses or puts a terminal to
disconnect on a bus):

- **Disconnecting several terminals behind one breaker**: a group of units fed through a single
  breaker is disconnected by opening that breaker, not each unit's own. Spreading the existing
  closed switches from the disconnected side first finds that; try both sides, keep the cheaper.
- **Terminals to disconnect may share a component** as long as it is not a valid bus; giving
  them one common "disconnected" label first, and one label each only as a fallback, avoids
  opening switches between them for nothing.

Whatever the method, the answer is checked the same way: project it (the preview of section 4)
and compare the partitions with the target, so a search bug can never return a wrong answer
silently. An infeasible request raises with the reason, and naming the terminal: a feeder with no
disconnector to any section of its target bus, or a bus with no busbar section that does not meet
the branch rule. Never a partial answer.

**Output and uses.** The switch changes, as `(switch id, open)` pairs or the `has_changed` /
`new_open` arrays of `update_switches`. It is what section 6 needs to bring a `BUS_BREAKER`
substation back to `NODE_BREAKER` without losing its buses. It is also what grid2op's switch
support (`get_switches_position` after a bus action) needs, and a way to describe a
`TopoAction` in switch terms.

### Proof of concept on real grid snapshots

Pure Python, one voltage level at a time, outside the package (not committed): the switch graph,
busbar sections and terminal nodes read from pypowsybl, steps 1 and 2 above.

**The test.** Take two snapshots of the same day, A and B. For each node-breaker voltage level
whose switch positions differ, start from A's switches and ask for B's bus-view grouping of the
terminals present in both. B's own switches are a solution, so every request is feasible and a
failure is a solver gap; the switches A and B differ by give a reference for "few changes". The
answers are checked independently: all of them applied to network A in pypowsybl at once, its bus
view read back and compared voltage level by voltage level. A second, harder round took the
voltage levels whose layout itself changed between A and B (switches added or removed), with B's
grouping mapped onto A's layout by element id.

**Results** (pairs within each of several days, and the same time on consecutive days, both
directions):

- every request was solved, the layout-changed ones included (on one day the modelling itself
  changed in many voltage levels), and pypowsybl's bus view agreed with every answer, the
  layout-changed ones included: the bus validity rule is reproduced exactly;
- the solver changes fewer switches than the snapshots did between A and B in a sizeable share of
  the cases, the same number otherwise, never more;
- an exhaustive search over every smaller set of switch changes (where small enough to enumerate)
  found the answer minimal in all but a handful of cases, each off by one switch;
- the integer program of step 3 was never needed.

**Time.** In pure Python a voltage level takes a fraction of a millisecond in the typical case and
a few milliseconds in the largest ones; a whole-snapshot difference (hundreds to a thousand
voltage levels) about a second. The tail is the multi-section voltage levels, where step 1 yields
many candidates and each is routed and checked: keeping only the first couple of candidates cuts
the tail several-fold and changes the answer in a few voltage levels only, by a switch. Counting
the elementary operations (an edge visited, a switch checked) and pricing them at what a tight
loop over small integer arrays costs puts a C++ version at microseconds per voltage level, tens of
microseconds in the largest ones (an estimate, not measured). Negligible next to a power flow for
an action touching a few substations, even in Python; C++ pays off for large differences or a
batch running it on every row.

**What each step is worth.** Shortest paths alone (step 2 with free trees) fail on multi-section
layouts: following closed switches costs nothing, so the first bus walks across the couplers and
takes sections that the next bus needs. Deciding the sections first fixes that. Enumerating every
section -> bus map works on small voltage levels but has to fall back to a guess on the largest
ones, where it then fails; the reduced-graph backtracking of step 1 never failed and is the faster
of the two. Step 1 alone costs slightly more switches than step 1 plus free trees; with the free
trees added, the two ways of producing sections give the same answers.

**Not covered by the test**: every switch was allowed to move (no restriction to `retained` or
operable switches), only the final state was sought (no switching sequence), and terminals present
in only one snapshot were left free. The lightsim2grid loader was not involved: the same check
through `init_from_pypowsybl(detailed_topology=True)` is the next step before an implementation.

**Recommendation.** Implement steps 1 and 2 as above (step 1 capped at a couple of candidates),
with the projection check, in Python first
on top of `get_switches` / `get_busbar_sections` / the element node ids (no C++ needed), and the
snapshot-pair test as its validation, with B's switches as the oracle. Move it into C++ only once
the preview projection of section 4 exists and a batch needs it. Keep step 3 as an option, not a
dependency.

