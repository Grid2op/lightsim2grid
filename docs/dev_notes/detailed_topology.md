# Detailed topology: what the rest of the library has not caught up with

**Design note, not documentation.** It is not part of the built documentation (the user page is
`docs/detailed_topology.rst`). It records the gaps found when `dev-switches` was brought up to date
with `dev_1.4.1` (December 2026): the detailed topology was written before the outer loops, the
slack refactor, `GridDelta`, the topology actions of the batches and of `LightEnv`, the remedial
actions of `ContingencyAnalysis` and `ContingencyPropagator`, and does not interact with them yet
(sections 1-5), and two design ideas for mixing switch and bus actions on one grid (sections 6-7),
then the order of the work (section 8). The list of what the first version deliberately leaves out
(grid2op switch support, the buses -> switches direction, compacting the per-bus storage, ...) is
the `[TODO]` entry of `CHANGELOG.rst`; it is not repeated here.

Already fixed during the sync: a switch reconnecting a unit held at a bound of the active power
balancing now releases it, as `update_topo` and `reactivate_*` do (`LSGrid::_project_substations`).

## 1. A projection undoes what the loader switched off

**Done** (step 1 of section 8): `set_projection_discards_same_bus_branches` and
`set_projection_keeps_main_component`. What follows is the problem and the reasoning.

The loader disconnects some elements by a rule of its own, not because of a switch. The projection
only knows the switches, so it connected them again. Two rules are in that case.

**A branch with both ends on one bus (`olf_rules`).** OpenLoadFlow discards it, so the loader
disconnects it (`_olf_rules.branch_on_same_bus`, `_aux_add_lines.py`, `_aux_add_trafos.py`). The
loader's own check that the projection moves nothing (`_aux_add_detailed_topology.py`, after
`project_switches`) then raises: `init_from_pypowsybl(detailed_topology=True, olf_rules=True)` fails
to load, with a message that wrongly asks the user to report a disagreement with pypowsybl.

The fix is to let the projection apply the rule, as it is a property of the buses and the projection
is what computes them: with the rule on, a line or transformer whose two ends come out on the same
bus is disconnected at both, the switches being left alone (`LSGrid::_project_substation`). When the
ends separate, the next projection connects it, with nothing to remember. Both ends are then in the
same substation, so they are always projected together. The rule is a flag of the grid, set by the
loader with `olf_rules`, copied and saved with it (format 28).

Tried on a scratch copy (a few lines): a bus-breaker and a node-breaker network with such a line
load, and opening then closing the coupler between its ends, or another breaker of the substation,
gives the statuses, flows and voltages of a grid freshly loaded from the same switches. In a
`BUS_BREAKER` substation (section 6) nothing is projected, so the rule stays what it is without
switches: applied once, at load.

**What is outside the main component (`only_main_component`, on by default).** The elements out of
the main component are disconnected after the detailed topology is declared and checked, so the load
succeeds. But the next switch change in one of their substations connects them again, or
`project_switches` all of them, and the power flow then diverges. Reproduced without `olf_rules`, on
pypowsybl's four substations network.

The fix: a grid loaded with `only_main_component` remembers it (a flag, copied and saved like the
other one), and a switch change then ends with the clean-up the loader does,
`consider_only_main_component(false)`. The clean-up alone is not enough. It only removes, and a
projection only visits the substations whose switches moved, so what was cut off *elsewhere* would
never come back when the switch that isolated it closes again. The substations holding something
the clean-up took out have to be projected too, before it runs again.

Tried from Python on that network, every switch opened then closed, each time against a fresh load:

- `project_switches()` then the clean-up gives the same statuses, buses and voltages, and closing a
  switch again always restores the grid. The clean-up alone does not;
- two differences remain, both expected. When an opening leaves two largest components of the same
  size, the grid keeps the one of its angle reference, where a fresh load has no past to go by. And
  a unit that is disconnected keeps its slack weight, which has no effect until it is back.

As implemented, only the substations where the clean-up cut something off are projected again (the
grid keeps their list, `cut_off_subs_`), so a bus action made elsewhere is not undone.

The cost is for the grids loaded with `only_main_component` only: each switch change traverses the
grid, so several switches should go through one `update_switches`.

The state a projection ends in is worked out before anything moves, and only the difference is
applied (`LSGrid::_project_onto_main_component`). Connecting again what was cut off, then cutting it
again, flagged the matrix pattern as changed when nothing differed in the end, hence a symbolic
analysis at the next solve. What a projection displaces is remembered, to be put back with the switch:
the angle droops of the HVDC lines (`suspended_`) and the angle reference (`displaced_angle_ref_bus_`).

**Tests.** For both rules: after each switch change, compare with a fresh load from the same
switches, over the loader's options. Neither bug exists without the detailed topology, as both come
from the projection: nothing to fix on `dev_1.4.1`.

## 2. `GridDelta` knows nothing of the switches

**Implemented** (step 4 of section 8). The gaps as they were, then what was decided, then what the
implementation adds.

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

**To implement, in the same format change as the rest** (decided; not refused in the meantime). It
relies on the tag of section 6:

- A delta carries, per substation that differs, its tag and its switch positions. `apply` sets them,
  projects these substations once, then writes the set-points. The buses and statuses of the
  elements of a `NODE_BREAKER` substation are derived, so they are not written. Those of a
  `BUS_BREAKER` one are, as today, and its (unused) switch positions are stored too, or
  `apply(g1, diff(g1, g2))` would not give g2.
- The header says whether the grids have a detailed topology. The structure check compares the node
  ids and the switch graph, `compare_network_input` the tags and the switch positions.
- The regulated elements are stored as `(type, id)` (section 3), so `regulated_bus` and
  `ratio_regulated_bus` leave the delta.
- *A part of a delta* (decided): `select`, `drop` and `without` work per element, and a switch
  belongs to a substation, not to an element. The topology of a `NODE_BREAKER` substation is taken
  or left as a whole, and asking for the topology of one of its elements alone is refused.
- `to_topo_action` speaks of buses: for a `NODE_BREAKER` substation it gives the ones the switches
  of the delta lead to (the preview of section 4).

**What the implementation adds.**

- *Three kinds of fields*, last in the table: `substation` (`topology_kind`, `cut_off`), `switch`
  (`open`), `busbar_section` (`kept_bus`, in a `BUS_BREAKER` substation only). `apply` turns them into
  whole `SubstationTopology`s before anything is written, and commits them in one projection
  (`LSGrid::_commit_switches`), with the buses of the ends that follow no switch: a branch between the
  two kinds of substations must not be put off by the projection, then on again.
- *What a projection remembers is part of the delta*: `held_off_`, `suspended_`, `cut_off_subs_` and the
  displaced angle reference. Without them the two grids are equal until the next switch. The first
  two are a third value of the statuses and of `droop_enabled`, not fields of their own: they say
  something of an end that is off, and must move with it.
- *`from_grids` checks itself*. The projection does not always give what `g2` has: `g2` may hold an
  element its switches connect and that `consider_only_main_component` cut off once, or an island that
  a bus action made and nothing cleaned up. The delta is applied to a copy of `g1`, and what differs is
  added to it, with the tag of the substation so that `apply` keeps it on its switches. The cost is that
  of a copy and of an `apply`, on the grids with a detailed topology only.
- *On another grid than its first*, the delta and the switches can ask for statuses that do not go
  together. The rules of the containers decide (`settle_branch_status`): an end that is off wins.
- *The header* has the detailed topology and the two rules of a projection: with other rules, the same
  switches do not give the same grid. Refused.
- *In a part of a delta*, `{"substation": [s]}` names the topology of `s`. The switches `status=False` and
  `status=True` do nothing to what follows from switches.

## 3. Bus labels move with the switches

With a detailed topology a substation's local bus ids are labels computed from the switch
positions: the components holding a busbar section first, in section order, then the others by
their lowest terminal node (`SubstationTopology::label`). Opening a coupler, or a section losing
its last feeder, renumbers the buses. Every stored bus id then silently designates other
equipment:

- the regulated bus of a remote voltage regulator (generators and SVCs; a local one follows its
  own bus, `VoltageSourceContainer::_on_change_bus`, whose TODO already describes the remote
  case). Converter stations and storage units only regulate their own bus today, so they are
  safe;
- the voltage-regulation target of the ratio tap changers and of the shunt sections;
- the angle reference (`angle_ref_bus_`), whether the user's choice or the rule's: it is only
  re-chosen when its bus leaves the grid (`_resolve_angle_ref_bus`);
- `GridDelta`'s bus entries (own busbar, `regulated_bus`, `ratio_regulated_bus`,
  `angle_ref_bus`, the per-bus voltage limits) and `GridDelta.to_topo_action`'s busbars.

"Local" is itself decided by comparing bus ids (`regulated_bus_id_ == bus_id_`). A unit that
regulates another element standing on its own bus is therefore taken for a local one: when a
switch splits that bus, its target follows the unit instead of staying with the regulated
element.

The problem is wider than the switches. Without a detailed topology no bus is renumbered, but a
regulated element that moves to another bus (`change_bus_*`, `update_topo`) leaves its remote
regulators behind, on the bus it stood on. The fix must hold for local and remote regulation, in
bus-breaker and in node-breaker substations: what is stored is the regulated *element*, see the
proposal below.

Today, checked on small pypowsybl networks (a generator regulating; the bus lightsim2grid stores
after the change against the bus of the regulated element):

| what is regulated, and what changes | bus-breaker | node-breaker |
|---|---|---|
| itself; the unit changes bus / a coupler opens | right | right |
| another element, which changes bus / is on the other side of the coupler | **wrong** | **wrong** |
| another element on the unit's own bus; the two are separated | **wrong** | **wrong** |
| another element, which is disconnected | **keeps its bus** | **keeps its bus** |
| a busbar section whose bus is renumbered | (no section) | **wrong** |

With a coupler, "right" can also be luck: the target on the side that keeps its number.

### How OpenLoadFlow avoids it

Read in the OpenLoadFlow sources (`4b21d7a4`, shortly after v2.3.0), not run. The IIDM grid never
stores a regulated bus: a regulator points at a *terminal*, the connection point of an equipment,
and OpenLoadFlow turns it into a bus when it builds its own network. It has two modes.

**Default: the network is rebuilt at each run.**

- `AbstractLfGenerator.setVoltageControl` (generators, batteries, SVCs, VSC stations) reads the
  bus of the regulating terminal, and the bus id lives only as long as that `LfNetwork`. Tap
  changers and shunts do the same through `LfNetworkLoaderImpl.getLfBus`. A bus renumbered by a
  switch has no effect: the next run resolves the terminal again.
- A regulating terminal on no bus: the voltage control is discarded with a warning. For the units
  of `setVoltageControl`, so it is when the terminal is in another synchronous component.
- The angle reference is chosen by a `ReferenceBusSelector` on each `LfNetwork`, never read from
  a stored bus id.

**Switches operated without a rebuild** (security analysis, or the network cache with
`actionableSwitchesIds`).

- The switches that may move are declared up front, and only those are `retained`; the ones to
  close later are closed first, so that they exist in the model
  (`Networks.retainAndCloseNecessarySwitches`). The network is built on the bus-breaker view.
- Each of them is an `LfSwitch`, a zero-impedance branch between two buses that stay distinct.
  Opening a coupler removes a branch and renumbers nothing. While it is closed, the voltage
  controls of both sides are merged through the zero-impedance network; a control whose
  controlled buses are all disabled is disabled (`VoltageControl.isDisabled`).

### Proposal: regulate an element, not a bus

**Implemented**, the batches included.

**Idea.** A regulator stores *what* it regulates, something physical, and
never a bus. The bus is derived from it, by one rule that does not depend on the kind of
topology. The regulated object is one of:

- **itself** (local regulation), said explicitly and no longer guessed by comparing bus ids;
- **another element**: a load, a generator, a storage unit, a shunt, an SVC, an HVDC end, ... as
  (kind, id), the kinds of `TerminalKind`. For a tap changer, usually one side of its own
  transformer;
- **a busbar section**.

This is IIDM's regulating terminal. pypowsybl accepts an injection or a busbar section as a
generator's `regulated_element_id`, and gives no regulated bus when that element is disconnected,
in both kinds of voltage level.

The regulated bus is then:

| regulated object | `BUS_BREAKER` substation, or no detailed topology | `NODE_BREAKER` substation |
|---|---|---|
| itself | the bus of the unit | the bus of the unit |
| another element | the bus of that element | the bus of that element |
| a busbar section | see below | the bus of its node |

The first two rows need no node: the projection already gives every element its bus, so reading
the element's bus is right in both columns. It is the kind of the *regulated* substation that
counts, not that of the regulator: both may live on one grid (section 6).

**Busbar sections without switches.** An IIDM bus-breaker voltage level has no busbar section, so
the empty cell only arises in two cases:

- a substation taken off its switches (section 6): the section keeps the bus it had, as every
  element of the substation does, until the substation goes back to `NODE_BREAKER`;
- a node-breaker network loaded with `detailed_topology=False`: the sections are not in the grid
  today. As a bus cannot be regulated any more (next paragraph), the loader has to declare at least
  the sections something regulates, each with its name and the bus it is on at load time. No bus is
  renumbered there and no action can move a section, so this is exact.

**Setters (decided).** The `set_xxx_regulated_bus` family goes away on every grid, whatever its
topology: those setters raise, naming the replacement. The new ones take what is regulated: the
unit itself, an element, or a busbar section (interface below). The regulated-bus arguments of
`set_trafo_ratio_tap_regulation`, of the shunt-section regulation and of `init_svcs` follow.
The getters stay: the resolved bus is a result. This is a `[BREAKING]` change; the callers in the
package (the pypowsybl and pandapower loaders, `GridDelta`, the tests) move with it.

**Where it is resolved.** The resolved bus stays stored, as what the solver, the voltage-control
plan and the batches read. `LSGrid` refreshes it in one place, after any change of bus or status
(`change_bus_*`, `update_topo`, `deactivate_*` / `reactivate_*`, a projection), once all the
elements have moved, and raises `tell_pv_changed` only for a generator or an SVC whose regulated
bus really changed. The bus comparison in `VoltageSourceContainer::_on_change_bus` goes away. The
solver may still treat a remote regulator whose target stands on its own bus as a plain PV unit:
that is a fact about the resolved buses, not about what is regulated.

**What it touches.** Every element that regulates a voltage (see "Shared" below). The loader keeps
`regulated_element_id` instead of resolving it (`_aux_regulated_bus_view_ids`). It is grid state:
copy, pickle, binary format (a format bump), `check_grid`, and `GridDelta`, where the regulated
element becomes the field and the bus is derived. A grid with local regulation only must give the
same results, at the same speed, as before.

**What pypowsybl says, and does not.** Generators, SVCs and VSC stations have a
`regulated_element_id`. The ratio tap changers and the shunts only have a `regulating_bus_id`
(pypowsybl 1.15 and 1.16.1), plus a `regulated_side` when a changer regulates its own transformer:
that case is loaded exactly, any other target is only known as a bus. Two ways to get the element:

- upstream, a `regulated_element_id` on both tables: the clean one;
- the XIIDM export of the network, which names it (checked on a tap changer, whose `terminalRef`
  gives the element and the side, and on a shunt, whose `regulatingTerminal` does). A whole export
  and parse at load, so only when a changer or a shunt regulates a bus that is neither its own nor
  one of its transformer's.

**Nothing is inferred (decided).** What is regulated is data: the model does what the source says,
and does not look for what was probably meant. No element is picked on a bus because the source only
names the bus, no busbar section stands for a tripped load because the sensor is probably there, and
a control whose target is out of service is not turned into a local one. A sensor on a busbar is
described by regulating the busbar section. If a source leaves no other way than to infer, it is an
option the user asks for, never a silent default.

**Shared by everything that regulates a voltage (decided).** Local and remote regulation are
written once, not per element type. There are two things to share, at two levels, because the
regulating elements are of two sorts:

| | what is regulated | how the solver holds it |
|---|---|---|
| generators, SVCs, storage units, VSC stations | shared helper | continuous: PV bus or control group |
| shunt sections, ratio tap changers | shared helper | discrete: their outer loop |

1. **What is regulated**: one small class (the object, the rule giving its bus, "suspended", the
   state, the checks), used by all six. This is what makes each of them follow its target.
2. **How the solver holds it**, for the first row only. The four containers already derive from
   `VoltageSourceContainer`, which already stores a regulated bus for each; what is per type is
   `VoltageControlPlan`: `build_groups` looks for remote regulators among the generators and the
   SVCs only, and there is one `_collect_xxx_controllers` per type, with near-identical bodies. One
   templated collection over `VoltageSourceContainer` replaces them, the leaf giving only what
   differs: its reactive range and sharing key, the slope (SVC), what makes it a controller (an
   LCC station never is, a voltage-mode SVC always is).

This gives storage units and VSC stations the remote regulation they lack (#282, and the right fix
for #368). The SVCs have it already. Shunts and tap changers already regulate remotely too, in
`ShuntVoltageControl` / `TransformerVoltageControl` (an `NROuter_*` algorithm is needed): they gain
the first level only, and must not join the control groups, as they move by steps and OpenLoadFlow
gives them a lower priority than the units.

What still depends on the type after the plan, and has to be gone through: the code switching on
`VoltageControlSolverData::Kind` (the reactive output written back by `LSGrid`, the
`ReactiveLimits` loop, `BusQCheck`, the batches, `PowerFlowAdjoint`). `STORAGE` exists there, but
as a unit pinning its own bus, never as a controller, before this step, and its reactive power is in the load
convention. A grid without remote regulation must keep the same controllers in the same order, hence
the same Jacobian and the same results to the last bit.

In two steps, each with its tests against OpenLoadFlow: the shared helper first (no new
capability, the wrong cases of the table above fixed), then the shared collection.

**The angle reference** follows the same rule (decided): an element or a section for the user's
choice. The rule's own choice is simply made again when its bus is renumbered. As implemented,
`set_angle_ref_element` is that choice, and `set_angle_ref_bus` stays for the substations that follow
no switches, as no bus is renumbered there.

OpenLoadFlow's second mode is not a good fit: it needs zero-impedance switch equations in the
Newton, and the list of the switches that may move before the grid is built.

**The regulated element is disconnected**, or its section is on no bus (decided). As in
OpenLoadFlow, the control is suspended: the unit is PQ, at its reactive set-point. As the grid
outlives a solve here, it resumes by itself when the element is back. "Suspended" is derived from
the regulated element, so it is not confused with a regulator the user turned off. Today a
generator keeps the stored bus, and the solve raises if that bus is out of service (`_set_vm_impl`,
`set_vm_throws_on_unresolved`).

The loader has to follow (#369). For a regulated element out of service, busbar section or not, it
falls back to *local* regulation by default (`_aux_add_generators.py`, `_aux_add_svc.py`), on the
belief that OpenLoadFlow does. It does not: it discards the control (checked by a run).
`olf_rules=True` already does the same.

**Batches (decided: follow the element, do not refuse the row).** A row that moves or trips the
regulated element changes the regulated bus for that row only. The batches already have most of what
it takes, at the value level and in a fixed pattern:

- *tripped* (done, `BaseBatchSweep::_prepare_regulated_elements`): the control is suspended for the row.
  The solver sees a controller that is tripped (`set_tripped_controllers`), or a PV bus turned PQ, and
  the reactive set-point of the unit enters the row's injection. The outer loops read which controls
  are suspended in `OuterRowView::suspended`. An element cut off with an island is the same case;
- *moved*: the voltage equation of a group has a single entry on its regulated bus,
  `(v_row, vm_col)`. Reserve one per bus the rows may send the element to, as
  `set_switchable_vm_buses` does for the PV / PQ switches, and move the 1. The new bus needs its
  `|V|` unknown;
- *a unit that becomes remote in a row only* (it regulates another element of its own bus, and the
  row separates them): it is a plain PV unit in the base grid, so its group has to be declared up
  front, for the units whose target some row moves. This is the one new piece.

Two cases are `BATCH_UNSUPPORTED`, whether a unit is suspended or tripped: it stands on the bus of a group
spread over several buses, whose shares would change (`_check_group_shares`), or it hid the control of a
tap changer or a shunt that an outer loop would have to start (`_check_hidden_controls`).

What was done for a row that moves one: the row is played on a copy of the grid, which gives its own
control plan (`LSGrid::plan_voltage_control`), and the algorithm is told, per controller, where it stands,
what it regulates and its weight (`VoltageControlRow`). A group then has no fixed list of units: each
controller has a seat, whose entries are reserved for every bus some row sends it to
(`VoltageControlReach`). A bus such a row brings a unit to, or takes one from, is held by a group in the
whole batch, the base case included, even with one local unit (`LSGrid::set_group_held_buses`). So two
groups can merge, and a PV bus can join one.

The rows still refused: an algorithm without that capability (a plugin, the outer loops), `keep_jacobian`,
held frozen regulators, a control the base grid suspends, a slack bus left without a unit. The test is the usual one: each row against a one-off solve of the same grid.

**A contingency that trips the regulated element itself (decided): the row matches the one-off
solve**, the control is suspended, as everywhere else in the batches. OpenLoadFlow's power flow does
the same, but its security analysis does not for a tripped injection: it keeps the control on the
bus it was built on (checked by tripping the regulated load, the bus stays at its set-point). No
reason for it is stated in its documentation or in the issues found. It reads as a consequence of
its design rather than a choice:

- one `LfNetwork` is built for all the contingencies, for speed (its issue 129), and a voltage
  control only keeps the *bus* its regulating terminal was on at that time. The terminal is not
  looked at again;
- losing a load only shifts the power of its bus (`LfContingency.processLostLoads`), which does not
  reach the voltage controls. They are dropped with the controlled bus, or the last controller;
- where the model does keep the regulated *element*, its loss counts: a phase shifter stops
  regulating the flow of a line that is tripped (`testWithControlledBranchContingency`).

The difference with its security analysis is documented in `docs/security_analysis.rst`.

### Interface, checks and cache of the regulated element

**Interface.** What is regulated is a pair `(type, id)`, for every regulating element:

```python
grid.set_gen_regulated_element(gen_id, TerminalKind.LOAD, load_id, target_vm_pu=1.02)
grid.set_gen_regulated_element(gen_id, TerminalKind.ITSELF)
gen = grid.get_generators()[gen_id]
gen.regulated_type, gen.regulated_id   # what is stored (the id is -1 for ITSELF)
gen.regulated_bus_id                   # derived, read only, -1 when the control is suspended
gen.voltage_regulator_state            # OFF, ON or SUSPENDED, see below
```

- *Local regulation* is the type `ITSELF` (decided), the default: one integer test, the fast path of
  everything below. There is one way to write it: a setter given the unit's own `(type, id)`, as
  IIDM does, stores `ITSELF`. It replaces no solver test: whether the regulated *bus* is the
  unit's own (a plain PV unit) is still asked of the resolved buses.
- *`ITSELF` is for one-sided elements only* (decided): generators, SVCs, storage units, shunts, and
  each converter station, which is one side of its HVDC line. A two-sided element always regulates
  "remotely": a tap changer regulates a side, `(TRAFO_SIDE_1 or TRAFO_SIDE_2, trafo_id)`, its own
  transformer's most of the time, and `ITSELF` is refused there. It comes with rules of its own: a
  transformer open at *either* end controls nothing (OpenLoadFlow drops its control then), even
  when the end it regulates still has a bus. Such rules have no place in local regulation, which is
  the fast path. This one is about the controller, not its target: it is not `SUSPENDED`, and stays
  the outer loop's own test (`TransformerVoltageControlLoop` already skips a transformer not closed
  at both ends).
- *The type* is `TerminalKind` (a load, a generator, side 1 of a line, ...) with `ITSELF`,
  `BUSBAR_SECTION` and `NONE` added. It has the right list already and no release has it, so it is
  better made public and serialized than doubled by one more element enum. It needs explicit
  values, and its "never serialized" comment goes away. As it becomes public, its sides are better
  spelled out, as `VoltageControlSolverData` does: `LINE_SIDE_1`, `TRAFO_SIDE_1`, `HVDC_SIDE_1`
  (they were `LINE_1`, `TRAFO_1`, `HVDC_1`, which read like an element's name). `NONE` is for a tap
  changer or a shunt without a target.
- *The id* is the position in the container of that type, or the grid-wide busbar section id.
- *The set-point* is in pu of the nominal voltage of the regulated bus. An element never leaves its
  substation, so following it never changes that base. Pointing at an element of another nominal
  voltage does: the setter then requires the new target rather than reinterpret the old one.

**State of the regulator (decided).** Three values in place of the `voltage_regulator_on_` boolean:

| `VoltageRegulatorState` | meaning | who sets it |
|---|---|---|
| `OFF` | does not regulate | the user |
| `ON` | regulates | the user, if the target has a bus |
| `SUSPENDED` | asked to regulate, its target has no bus for now | the refresh only |

- The user turns a regulator on or off, and never asks for `SUSPENDED` (refused by the setters):
  "on" gives `ON` or `SUSPENDED` according to the target. The refresh moves between these two only,
  so a regulator the user turned off stays off when the target comes back.
- Local regulation is never `SUSPENDED`: a unit without a bus is disconnected, which its own status
  says already. So `ITSELF` needs no refresh for this either.
- As an `enum class` it does not convert to a boolean: the compiler points at every reader of the
  old flag, and each has to say whether it means "asked to regulate" or "regulates now". What
  decides the solve tests `== ON`. This is the main reason to prefer it to a second boolean.
- `voltage_regulator_on` stays in Python, as what the user asked (true for `ON` and `SUSPENDED`).
  The saved state keeps that boolean too: `SUSPENDED` follows from the elements, and is found again
  on load.
- It is an input state, not to be confused with `VoltageControlStatus`, the *result* of a solve (a
  suspended unit reads `NOT_REGULATING` there), nor with an SVC's standby, hence neither "status"
  nor "standby" in the names. An SVC is suspended in its voltage mode only. The shunt sections and
  the ratio tap changers get the same three values for their own `regulating` flag.

**Serialization.** Each regulating container's `StateRes` carries two integer vectors (type, id) in
place of the regulated bus. The resolved bus and the cache below are never saved: they are a second
copy of what the elements say, rebuilt on load as all derived state is. The same `StateRes` serves
pickle and the binary format. `LSGrid::copy` does not go through it: its copy constructor lists the
members by hand, so anything new held by `LSGrid` itself has to be added there too (the batches work
on such a copy).

- The layout changes: format 28. The grid and `GridDelta` fixtures are regenerated.
- The enum values are guarded as `SwitchKind`'s are: a comment on the enum, and its entry in the
  test of the serialized enum values (`test_binary_serialization.py`). *Renumbering* or removing a
  value needs a new format that no longer reads the old one. *Appending* one needs a new format
  too, as an older version cannot read it, but the previous format can stay readable
  (`SUPPORTED_BINARY_FORMATS`, as format 23 did for 22).

**Checks**, at the level that can make them:

| where | what |
|---|---|
| `set_state` of a container | both vectors have one entry per element; each type is a known value, checked as an integer *before* the cast to the enum |
| setters, and `check_grid` | the id exists in the container of that type; a busbar section exists (none in a grid without sections: said as such, not as an id out of range); `NONE` only if the regulator is off; an LCC station regulates nothing; `ITSELF` is refused for a tap changer |
| loader | the element named by the source exists in the grid, else an error naming both |

`check_grid` already runs at the end of `LSGrid::set_state` (so for a pickle and a file), and
before the first solve after an `init_*`, which covers a container replaced after a target was set.
The setters need the target's container to exist: the loaders set the targets last, as they do the
switches. A target that is *disconnected* is valid: the control is suspended.

**Cache.** Two things are cached: the resolved bus of each regulator (what the solver reads), and
which elements are regulated by something else than themselves.

- *Detection.* Every change of the bus an element holds (moved, connected, disconnected, a topology
  vector, a projection) goes through `GenericContainer::_apply_and_track_buses`. Each container
  gets an `is_regulated_` flag per element, left empty when none of its elements is a remote
  target. The bracket tests it and raises one "regulated buses are stale" flag. A busbar section
  has no such bracket: the projection of its substation raises the flag.
- *Local regulation never enters this.* For `ITSELF`, the unit's own bus is at hand in its own
  `_on_change_bus`, as today. A grid without remote regulation pays one test on an empty vector per
  element moved.
- *A setter* (`set_xxx_regulated_element`) changes the target and raises the "stale" flag, nothing
  more. Pointing at another element of the same bus is thus free for the solver.
- *Refresh.* All the remote regulators are resolved again, at the end of the `LSGrid` call that
  raised the flag: once per `update_topo` or projection, however many elements moved, and nobody
  can read a stale bus. The solver input is built from refreshed buses in any case (the flag is
  tested there too). Refreshing only the regulators of the moved element can come later.
- *What it raises.* The refresh itself is cheap: one array read per remote regulator. The costly
  part is `tell_pv_changed`, which leads to a new symbolic analysis, so it is raised only if the
  resolved bus of a connected, regulating unit really changed. Suspending or resuming also raises
  `tell_recompute_sbus`, as the unit's reactive set-point enters or leaves the injection. For
  shunts and tap changers it is `_tell_outer_regulation_changed`.
- *Rebuilt entirely* after `set_state`, an `init_*` or a change of target.
- *Batches.* Rows never change the grid, so nothing above runs for them. They need the reverse map,
  "who regulates this element", built at the same time as the flags.

**A trap.** The bracket is hot and delicate: a comment there records that an exception path in it
slowed `fillYbus` down. The test must not throw, and has to be measured (instruction count, on
`update_topo` and on a rebuild).

**Busbar sections without switches.** They only exist within a detailed topology today.
`SubstationContainer` needs a light form: name, substation and a fixed bus, filled by the loader
when a node-breaker network is read with `detailed_topology=False`.

**Order of the work.** On top of `dev-switches`, not of `dev_1.4.1`: `TerminalKind`, the sections
and the node ids are only there, and writing a first version without them would mean two formats
and two ways to name a section. #369 and a warning for #368 do not depend on any of this.

1. (done) the `(type, id)` state, its checks and serialization, the resolution and its cache; the old
   setters refused; the loaders and `GridDelta` moved over;
2. (done) `VoltageRegulatorState`, and the suspended controls;
3. (done) the shared collection of the voltage-control plan: storage units and stations (#282, #368);
4. (done) the batches: a row tripping a regulated element, or moving one
   (`BaseBatchSweep::_prepare_regulated_elements`).

## 4. No path for switch actions in the batches, `LightEnv` and remedial actions

`TopoAction` (`src/core/light_env/topo_action.hpp`), `ScenarioSweep.set_topo_actions`,
`LightEnv.init_actions` and `ContingencyAnalysis.set_remedial_actions` take bus-level actions
only, and nothing in them knows about switches or node ids.

- (done, `LSGrid::preview_switches`) The missing piece was a **preview of a projection**: the bus each terminal would get for a given
  set of switch positions, without changing the grid. `SubstationTopology` being a value type, it
  works on copies of the touched substations.
- With it, a set of switch changes becomes a `TopoAction` (local bus = label), and plugs into the
  batches (`resolve_row_topo` already works without mutating the grid), the remedial actions
  and `LightEnv` unchanged. Two mismatches to settle: the projection moves shunts, static
  generators, SVCs and HVDC ends, which `TopoAction` cannot express (`TopoAction::Kind`); and
  half-open branch ends, which the batches refuse (`_branch_placement_refusal`).
- (done, section 6) After `update_topo`, a `TopoAction` applied by `LightEnv`, or any direct mutator,
  the switch positions were stale and nothing said it.
- `topo_action_from_grid2op` (`lightsim2grid/lightEnv.py`) refuses the action types listed in
  `_UNSUPPORTED_MODIF` and silently drops any other: a switch modification added to grid2op
  would be ignored. Make it an allow-list, or add the switch flag to the list.
- Switch contingencies (an N-1 on a breaker) in the batches are still missing; see section 5 for
  what `ContingencyPropagator` already gives.

## 5. `ContingencyPropagator` reads the node-breaker topology a second time

**Done**: `ContingencyPropagator` takes an `LSGrid` with a detailed topology as well as a pypowsybl network. The walk
is the same code (`_NodeBreakerGraph`), with one reader per source. What became of the points below:

- the fictitious flag and the internal connections are read off the grid, all of them;
- the rule of the propagator is unchanged: a converter station is an injection for it, and "fed" is not
  `isBusValid`. It answers what powsybl trips, `label` what is a bus;
- a substation in `BUS_BREAKER` has no switch to walk: nothing propagates there, with a warning when it has some;
- the dangling lines and the three-winding transformers are still absent from the loader, hence from the grid: the
  documentation says to give the network then;
- no binding was needed for the terminals: each element gives its `sub_id` and `node_id`. The loader names the
  converter stations (`set_dcline_station_names`), which a contingency can name;
- a breaker contingency is still refused: it goes with the switch contingencies of section 4.

What follows is the problem as it was.

`lightsim2grid/network/from_pypowsybl/_propagate_contingencies.py` scans pypowsybl itself (the
switches, the busbar sections, the element tables with their nodes, the internal connections per
voltage level) and shares nothing with `_aux_add_detailed_topology.py`. They disagree on:

- **fictitious breakers**: the propagator walks through them; the loader reads the flag (`SwitchInfo.fictitious`)
  and projects them as plain breakers;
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

Running the propagator off an `LSGrid` would need, at least, the fictitious flag (done) and a
binding for the node -> terminals index (`SubstationTopology::terminals()` is not bound). The
propagator already turns a busbar-section contingency into the list of what it trips; a breaker
contingency is refused (`add_contingencies` rejects switch names).

## 6. A per-substation view, so that switch and bus actions can be mixed

**Implemented** (step 2 of section 8), but for what it says of the batches. See "What the implementation adds" below. Each substation (a voltage level in powsybl)
carries a tag saying which description of its topology is authoritative:

- `NODE_BREAKER`: the switches are. Element buses are what the projection of the switch
  positions gives (what the detailed topology does today for every described substation).
- `BUS_BREAKER`: the element buses are. Each element keeps only its bus (`-1` disconnected, as
  always); the switches of the substation are kept but no longer used, neither projected nor
  trusted.

A substation without a detailed topology is `BUS_BREAKER` and stays so.

**Transitions.**

- A *disconnection*, or the reconnection that undoes it, keeps a substation `NODE_BREAKER`: it opens
  or closes the breakers of the element, if it has its own (decided), see below.
- Any other *bus-breaker action* on a `NODE_BREAKER` substation is always allowed and turns it
  `BUS_BREAKER`: `update_topo`, `change_bus_*`, `TopoAction::apply_to_gridmodel` (hence
  `LightEnv`), `GridDelta.apply`. Every element of the substation keeps the bus it had and the
  action is applied on top. A branch is touched at both its substations when its global status
  changes, at one when only one end moves. Changing an injection (p, q, v set-point) is not a
  topology action and changes no tag.
- A *switch action* (`set_switch_open`, `update_switches`) on a `NODE_BREAKER` substation works as
  today: move the switches, project the substation.
- A *switch action* on a `BUS_BREAKER` substation (one with switches, that a bus action took off
  them) is refused, as a first step, **unless it sets every switch of that substation** (decided).
  That gives a complete switch state again: the substation goes back to `NODE_BREAKER` and is
  projected. Later this could be relaxed, e.g. by first computing switches matching the current
  buses (section 7) and then applying a partial switch action on top.

"Every switch" means all of them (decided), the internal connections aside, which are not switches
one can move. IIDM's `retained` mark plays no part in any rule here: it only says which switches its
bus-breaker view shows.

**Disconnecting opens the breaker.** Setting a terminal to `-1` on a `NODE_BREAKER` substation
(`deactivate_*`, or `update_topo` and `TopoAction` with `-1`) has a direct translation in switches,
so there is no reason to give up on them:

- *Which switches*: walk from the terminal's node, through everything but the breakers and whatever
  the positions, and stop at the breakers. If the walk met no busbar section and no other terminal,
  the breakers it stopped at isolate this terminal and nothing else: one usually, two or more when
  the feeder sits between breakers. This depends on the declaration only, so it is computed once,
  with the topology, and kept per terminal.
- *Fictitious breakers are opened like the others* (decided), unlike powsybl, which never opens
  them: on real grid snapshots they are what separates the units and loads behind one real breaker.
  The walk stops at them too, so it finds the nearest breaker, real or not.
- *Disconnectors are never opened* (decided). A terminal with no breaker of its own takes its
  substation to `BUS_BREAKER`. On real grid snapshots this is mostly the tee points (a fictitious
  voltage level joining three line segments, without any breaker), then small substations and low
  voltage levels modelled with disconnectors only.
- *A line or a transformer is taken as a whole* (decided): disconnecting it opens the breakers of
  both ends if both have one, else both substations go `BUS_BREAKER`. Opening one end only concerns
  that end. Whether an element has its breakers is thus one boolean, known from the start.
- The substation is then projected like after any switch change. The terminal comes out
  disconnected, alone and on no section. The others keep their grouping, but may be *renumbered* (a
  section losing its last feeder), or disconnected when what is left is no longer a valid bus: a
  plain deactivation does neither.
- *Reconnecting* (`reactivate_*`) closes the same breakers, and the substation stays `NODE_BREAKER`
  whatever comes out (decided): someone who disconnects an element, then moves other switches, gets
  what the switches say. The element may come back on another bus than the one it left, or stay
  disconnected if its disconnectors are open. With several breakers all are closed, even one that
  was open before the disconnection.
- *A reconnection that names a bus* (`update_topo`, `TopoAction`, `change_bus_*`) is another matter:
  it asks for a bus, so it is a bus action and goes `BUS_BREAKER` (decided). Closing the breaker
  instead could silently give another bus than the one asked.
- An action that mixes disconnections and bus changes in one substation is a bus action there.
- Batch rows do not change the grid, so no tag moves. But a row that trips a feeder may now differ
  from the one-off solve: on a bus without busbar section, held by two feeders, the projection
  disconnects the one that is left, the row keeps it. Such buses exist on real grid snapshots, and
  are few. The row does the same (decided, and done): `BaseBatchSweep::_prepare_projected_trips` plays, on a
  copy of the grid, the rows that trip an element standing on such a bus or between several breakers, and
  trips what the switches disconnect with the rest. It does not cascade: the switches at the other end of a
  branch that goes off do not move. A row whose breakers split a bus is `BATCH_UNSUPPORTED`: the elements of
  the new bus would have to be placed as a topological action places them, on a bus reserved up front.

**What it fixes, and what it touches.**

- Section 4's stale-switch problem disappears: a grid never holds switch positions that
  silently contradict its element buses. The mode says which of the two is true, and a
  projection never undoes a bus action, because it skips `BUS_BREAKER` substations.
- `project_switches` projects the `NODE_BREAKER` substations only. An explicit call takes a
  `BUS_BREAKER` substation back to its switches as they are, which drops the bus actions made on it
  (decided), the disconnections included: its breakers did not move while it was off them.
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
- pypowsybl's own bus-breaker voltage levels load as `BUS_BREAKER` (decided): no more synthetic
  node per bus nor synthetic breaker per terminal, and their switches between buses are ignored. If
  no voltage level of the grid is node-breaker, `detailed_topology=True` raises, as there is
  nothing to read, and `"auto"` loads without.

**What the implementation adds.**

- *An action the switches already satisfy changes nothing*: no breaker moves and no substation leaves
  its switches when the state asked for is the one they give. grid2op sends the state again. For the
  same reason `-1` in `update_topo` does nothing on a terminal that is off already (it may be off
  because of the other end of its branch, or outside the main component), where `deactivate_*`, which
  is explicit, opens its breakers.
- *The tag is not in the way of a disconnection at the other end*: whether a branch has breakers at
  both ends follows from the declaration. If one of its substations is `BUS_BREAKER` at that time,
  the other still opens its breakers.
- *An end in a substation without nodes has no breaker*, so a line between a node-breaker and a
  bus-breaker voltage level, disconnected as a whole, takes the first one to `BUS_BREAKER`. By the
  letter of the rule above. Opening the end that has breakers does not.
- *Terminals held off* (`LSGrid::held_off_`). A line end in a `BUS_BREAKER` substation goes off when a
  switch opens the other end (synched ends), or cuts it off from the main component. No switch says
  that it has to come back when that switch is closed: the grid remembers it, until an explicit action
  on that end. It is grid state: copied, and saved.
- *One action is one action*: a `TopoAction` calls the mutators one by one, and a `GridDelta` too.
  `LSGrid::BusActionScope` gathers what they ask, and works out what it means for the switches once.
- *A delta gives switches or buses, and translates neither*: `GridDelta.apply` moves the switches the delta
  holds (section 2), and no other. A substation it says nothing of is taken off its switches if a
  bus of the delta is not where they lead.
- *The batches* take their private copy of the grid off its switches (`detach_switches`) where they
  solve a row on it: the rows do what they did.

### One format change for everything

The sections above all add to the saved state. They go in together, as format 28:

| what | where | section |
|---|---|---|
| regulated element `(type, id)`, in place of the regulated bus | voltage sources, shunts, ratio tap changers | 3 |
| light busbar sections: name, substation, fixed bus | `SubstationContainer` | 3 |
| angle reference chosen by the user, as `(type, id)` | `LSGrid` | 3 |
| tag `NODE_BREAKER` / `BUS_BREAKER` | per substation | 6 |
| terminals held off | `LSGrid` | 6 |
| the two rules a projection applies again: same bus, main component | `LSGrid` | 1 |
| `fictitious` flag of a switch (only section 5 needs it, but not worth a format change later) | `SubstationTopology` | 5 |
| tags, switch positions and regulated elements in a delta | `GridDelta` | 2 |

Not saved, as they follow from the rest: the resolved buses, the suspended regulators, the breakers
of each element.

## 7. Buses -> switches: which switches give a requested bus assignment

**Implemented**, in C++: `find_switch_positions` (`src/core/SwitchSearch.cpp`) for one substation,
`LSGrid::switches_from_buses` for the grid. Steps 1 and 2 below, without step 3. What differs from the plan:

- `switches_from_buses` takes the `TerminalTarget` that `preview_switches` returns, and returns the arrays
  `update_switches` takes. An element not asked for stays with the ones it is with; a `BUS_BREAKER`
  substation gets all of its switches, so that it goes back to them with the buses it has (section 6);
- a terminal that reaches several sections joins them for its own bus, so it counts as a coupler in step 1;
- once the buses are connected, every switch that moved is tried back in its position, and stays there
  if the buses are still right;
- `operable` keeps some switches in place: closed, they are contracted; open, they are left out;
- a request is said impossible, with the elements concerned, when one of its buses is impossible even
  alone. Otherwise the message says that none was found.

Checked against every combination of positions on small random substations, and with the snapshot pairs of
the proof of concept, through the loader, pypowsybl reading the answers back. The rest of this section
is the analysis it was written from.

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
- Internal connections are always closed. Every other switch may move.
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

**Not covered by the test**: every switch was allowed to move (no restriction to the ones an
operator would use), only the final state was sought (no switching sequence), and terminals present
in only one snapshot were left free. The lightsim2grid loader was not involved: the same check
through `init_from_pypowsybl(detailed_topology=True)` is the next step before an implementation.

**Recommendation.** Implement steps 1 and 2 as above (step 1 capped at a couple of candidates),
with the projection check, in Python first
on top of `get_switches` / `get_busbar_sections` / the element node ids (no C++ needed), and the
snapshot-pair test as its validation, with B's switches as the oracle. Move it into C++ only once
the preview projection of section 4 exists and a batch needs it. Keep step 3 as an option, not a
dependency.

## 8. Order of the work

One pull request per step, into `dev-switches`. The format number changes once, at the first step
that touches the saved state, and the fixtures are regenerated at each.

1. **Section 1** (done): the projection keeps what the loader switched off. Small, and it brings the test
   every later step relies on: after a switch change, the grid is the one a fresh load gives.
2. **Section 6** (done): the tag, disconnecting through the breakers, the way back to the switches, the
   bus-breaker voltage levels. `_project_substation` is split here into "targets" and "apply",
   which gives the preview of section 4. Every topology change gains a test, `update_topo`
   included: measure it before and after, a grid without switches must not slow down.
3. **Section 3** (done): the regulated elements, in the order given there (its batches come at step 5).
4. **Section 2** (done): `GridDelta`. After 2 and 3, as it stores the tags and the regulated elements.
5. **The batches**: a row that trips a regulated element (done), that leaves a feeder alone on a bus
   without section (done), or moves a regulated element (done).
6. **Merge.** Then, with no format change: the switch actions per row and the switch contingencies
   (section 4), the grid2op backend. The propagator (section 5) and buses -> switches (section 7) are done.

Why 6 before 3: the tag decides what a busbar section resolves to, and what a delta holds. The cost
is that between steps 2 and 3 more actions renumber buses (a disconnection projects its
substation), while the regulated buses are still stored as labels: **the branch must not be merged
in between**.

Apart, on `dev_1.4.1`: #369 and a warning for #368. They touch the same loader code as step 3, so
before it.
