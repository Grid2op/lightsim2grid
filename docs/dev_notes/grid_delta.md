# GridDelta: the difference between two grids, applied to another

**Design note, not documentation.** It records the decisions taken, the plan the pull request
followed, commit by commit, what the implementation changed of it ("As implemented" at the
end), and the questions left open. It is not part of the built documentation (`docs/*.rst`,
the user page being `docs/grid_delta.rst`).

## Goal

Two grids `g1` and `g2` with the same elements and the same physical parameters differ by
their setpoints, their topology and a few grid-level settings. A `GridDelta` holds that
difference so that

```python
d = GridDelta.from_grids(g1, g2)
d.apply(g1)            # g1 now equals g2, field for field
```

Uses:

- store many snapshots of one grid as one grid plus small deltas (a bundle file, second PR);
- describe a remedial action or a scenario as data that can be saved, compared and replayed;
- feed `ScenarioSweep.set_topo_actions` / `LightEnv` with the topology part, through
  `TopoAction` (issue #301);
- later: run a batch (`ContingencyAnalysis`, `ScenarioSweep`, `InjectionSweep`) on each of
  `ref`, `apply(ref, d1)`, `apply(ref, d2)`, ... Out of scope here, but the design must not
  block it: every delta is relative to one reference grid, and `apply` on a copy is cheap.

## Decisions taken

| topic | decision |
|---|---|
| what "different" means | setpoints are compared **exactly** (two NaN are equal, a NaN and a number are not); the structure check at diff time uses a tolerance |
| lossy values (fp32, bf16) | later; each section of the file carries a one-byte value type from the start (f64 only for now) |
| results | never in the delta (`res_p` and the like) |
| disconnected elements | their setpoints are in the delta, and so is the bus they keep while disconnected: `apply(g1, d)` must equal `g2` even after a later reconnection |
| bus key | the busbar within the element's substation (`LocalBusId`); a bus that is not the element's own (a regulated bus, the angle reference) as (substation, busbar) |
| grids without substation ids | not supported: the diff raises. The converters are fixed first (prerequisite PR) |
| structure vs delta | see "Field inventory": structure is ids, names, substations, topology positions, r/x/h and admittances, nominal voltages, HVDC r and losses, converter type and losses. Everything else is in the delta, limits, bake flags and control modes included |
| slack | in the delta: `is_slack` and `slack_weight` of generators and storage units, and the angle reference with whether the user chose it. A future batch may ignore them |
| line-status flags | `ignore_status_global` and `synch_status_both_side` are stored in the delta, both grids' values. `apply` raises when the target grid's flags differ from `g1`'s |
| status vs busbar | reconnecting an element uses `g2`'s busbar, whether or not the topology part is applied. With the status part off and the topology part on, a disconnected element stays disconnected but gets `g2`'s busbar for a later reconnection |
| partial application | one switch per (element kind, field), all on by default, plus group names; implemented as a filter that returns a new delta |
| `apply` and the target grid | modifies the grid in place and returns it; `apply(g, d, copy=True)` leaves `g` untouched and returns a new grid |
| how strict `apply` is | **lazy**: no structure hash and no structural values in the delta (they would cost a large share of the delta's space and of its load and apply time). The delta's header holds the element count of every kind, the number of substations and of busbars per substation; `apply` raises when they differ from the target grid's, or when an entry names an element, substation or busbar the target does not have. Anything else is trusted to the caller, and documented as such |
| names | ids address the elements. `from_grids(..., store_names=True)` also stores the names of the elements the delta touches; `apply(..., names_robust=True)` then checks, for each element it writes, that the target grid's element at that id has that name (a constant-time look-up per entry), and raises otherwise, or when the delta holds no names |
| bundle file | the one-grid-plus-N-deltas file needs no names: the grid in it has them |
| Python names | `GridDelta.from_grids(g1, g2)`, `delta.apply(grid, load_p=False, ...)`, grid attribute `setpoint_change_tol` |
| branch | `grid_delta`, cut from `dev_1.3.2` once #325 is merged |
| solver settings | ignored by the diff ("grid, out" in the inventory); `apply` leaves the target's |
| current limits | in the delta |
| capability curves | structure: compared with the tolerance at diff time, never applied |
| different line-status flags between `g1` and `g2` | `apply` raises "not supported yet" |
| `to_topo_action` and a busbar change on an element that stays disconnected | raises, naming the entry, as for the other entries `TopoAction` cannot express |

## Prerequisite pull request: a substation id for every element

`LSGrid` can set the substation of loads, generators, storage units, shunts and both ends
of lines and transformers (`set_load_to_subid`, `set_line_to_sub1_id`, ...), and the
pandapower, pypowsybl, PowerModels and MATPOWER converters fill them. It has **no setter**
for static generators, SVCs, HVDC lines and their converter stations, so no converter can
fill them: a grid loaded from pandapower reads `sub_id == -1` on its static generators. The
containers already hold the data (`OneSideContainer::set_subid`, `set_subid_side_1/2`) and
save it with the rest.

1. `set_sgen_to_subid`, `set_svc_to_subid`, `set_dcline_to_sub1_id`,
   `set_dcline_to_sub2_id` in `LSGrid`, and their bindings. A converter station needs no
   setter of its own: `HvdcLineContainer` is a `TwoSidesContainer<ConverterStationContainer>`,
   whose sides *are* the stations, so `set_subid_side_1/2` sets them.
2. Each converter calls them for the element kinds it produces.
3. A test per converter: every element of a loaded grid has a substation id.

A grid saved before this change has no substation id for these elements, and the diff
raises on it with a message telling to reload the grid with an up-to-date converter.

## The pull request, commit by commit

Each step is one commit with its tests and a short changelog entry.

### Step 1: `setpoint_change_tol`, a grid attribute

The setters skip a change smaller than `BaseConstants::_tol_equal_float`: the value is not
written and no `AlgoControl` flag is raised. That keeps grid2op, which sends every setpoint
at every step, from rebuilding Ybus on float noise, but it makes an exact `apply`
impossible. The constant has three uses, and only the first becomes a grid attribute:

1. "has this value changed" in a setter -- the one this step moves;
2. "is this zero", which changes the model (a generator whose p is below it is treated as
   off, a slack weight below it does not participate, a trafo without phase shift, an SVC
   without slope, ...) -- stays the global constant;
3. consistency checks (voltage setpoints that should agree) -- stays the global constant.

The uses of the first kind:

- `OneSideContainer_PQ.hpp`: `change_p_nothrow`, `change_q_nothrow` and the two
  comparisons in the `_on_change_p` / `_on_change_q` defaults;
- `ShuntContainer.hpp` (`change_p`, `change_q`), `VoltageSourceContainer.hpp` (`change_v`),
  `GeneratorContainer.cpp` (`change_p`), `ConverterStationContainer.cpp` (`change_p`,
  `change_q`, the setpoint change), `TrafoContainer.hpp` (`change_ratio`, `change_shift`);
- `SlackParticipation.hpp` (a weight change, and the flag raised on it) and
  `HvdcLineContainer.cpp` (the p setpoint), which are helpers, not containers: the value is
  passed to them.

Not of the first kind, though they sit next to them: the "pseudo off" tests in
`GeneratorContainer::change_p` and `ConverterStationContainer` (|p| below the constant) are
of the second kind and stay.

Design:

- a member `setpoint_change_tol_` in `GenericContainer`, default `_tol_equal_float`;
  `LSGrid::set_setpoint_change_tol(real_type)` pushes it to every container through
  `_all_containers()` and raises on a negative or non-finite value;
  `get_setpoint_change_tol()`;
- the value written and the flag raised must agree: a ratio written without
  `tell_recompute_ybus()` would make the next solve use a stale Ybus. Every `_on_change_*`
  hook that compares the old and the new value is checked to use the same tolerance;
- persisted: appended to `StateRes` (absent from older pickles and binary files: read as the
  default), `BINARY_FORMAT_VERSION` bumped, `fixup_binary_state` taught the old layout,
  `copy()` keeps it;
- `compare_network_input` compares it under `grid_settings` (`ATTR_GRID_SETTINGS`).

Tests: with the default, a change below the constant is still skipped (today's behaviour);
with `0.`, a one-ulp change of each setter's value is written and raises its flag (an
`ac_pf` after it sees it); the value survives `copy`, pickle and `save_binary`; an old
binary file loads with the default.

Risk to check: the step changes the layout of every container, so of `LSGrid`. A solver
plugin receives an `LSGrid *` (`set_lsgrid`), and the plugin ABI tag only checks Eigen's
configuration. Probably no worse than any other change of `LSGrid`, but to confirm against
`docs/solver_plugin.rst`.

### Step 2: split `compare_lsgrid.py` into structure and setpoints

- Each attribute list becomes a structure list and a setpoint list (the current
  `ATTR_*_INPUT` names stay, as their concatenation).
- `compare_network_input(g1, g2, tol, what="all")`, with `what` one of `"all"`,
  `"structure"`, `"setpoints"`.
- The setpoint lists are completed with every field of the inventory below that they do
  not cover yet (tap positions and tap regulation, shunt sections, current limits, the
  reactive data the bake writes, SVC `b0_pu` and `standby_*_target_vm_pu`, storage voltage
  setpoint, the reference slack bus, ...). Some of them are not exposed by the element
  `Info` classes: those get an attribute, in C++.
- Derived values: a transformer's admittances (`yac_*`, `ydc_*`) follow its ratio and shift,
  which are in the delta, so they are not structure for transformers. They stay compared
  under `"all"`.

Tests: each field of each list is detected by the comparison (one modified grid per field).

### Step 3: `GridDelta` in the C++ core -- the diff and the full apply

Files: `src/core/grid_delta/GridDelta.{hpp,cpp}` (C++14, no Python), registered in the
core's CMake.

**Data.** A header and a list of sections.

- Header: the element count of every kind, `n_sub`, the number of busbars per substation,
  both grids' line-status flags, whether names are stored.
- A section is one (element kind, field): a value type, then either the values of every
  element of the kind (dense, no ids) or `(id, value)` pairs (sparse), whichever is smaller.
  Value types: real, int (a busbar, or a (substation, busbar) pair), bool.
- The busbar of an element's own end is stored alone (its substation is structure); a bus
  that is not the element's (a generator's or an SVC's regulated bus, the reference slack
  bus) is stored as (substation, busbar). `-1` for "none" where the field allows it.
- With `store_names`, one name per element written by a sparse section, the whole name list
  of the kind for a dense one.

**Diff** (`GridDelta::from_grids(g1, g2, tol, store_names)`):

1. raises when a grid lacks substation ids, when the element counts, `n_sub` or the busbars
   per substation differ, or when the structure differs beyond `tol` (the structure fields
   of the inventory, compared in C++: the core is usable without Python, and the Python
   oracle stays an independent implementation);
2. for each setpoint field, compares the two grids exactly and keeps the elements that
   differ, then picks sparse or dense;
3. reads the bus of each end from the containers' bus vectors, not from the element info,
   so the bus a disconnected element keeps is covered;
4. with `store_names`, raises when an element it stores has no name.

**Apply** (`GridDelta::apply(LSGrid &, const ApplyOptions &)`):

1. every check first, nothing written before they all pass: element counts, `n_sub`,
   busbars per substation, the line-status flags, the ids and busbars of every entry, and
   with `names_robust` the name of every element written. So a failed apply leaves the grid
   as it was;
2. `setpoint_change_tol` set to `0.` for the duration (restored by a guard, also on an
   exception);
3. the busbars first (`change_bus_*`, which works on a disconnected element), then the
   statuses (`deactivate_*` / `reactivate_*`, per side for a branch): a reconnection then
   lands on `g2`'s busbar;
4. the setpoints, through the existing setters, so the `AlgoControl` flags are raised as
   for any other change;
5. the slack: `add_gen_slackbus` / `remove_gen_slackbus` (and the storage ones), the
   weights, `set_reference_slack_bus`.

**Tests** (`lightsim2grid/tests/test_grid_delta.py`, through the bindings of step 5 -- or a
first Catch2 test in this step if the bindings come later in the history): for case14,
case118 and the grid of `_exotic_elements_case_ls.py` (every element kind), many `g2` built
from `g1` by random setter calls (setpoints, moves, disconnections, slack changes, a
disconnected element moved):

- `compare_network_input(apply(g1, diff(g1, g2)), g2, tol=0.) == {}`;
- an `ac_pf` from the same start gives the same voltages on both;
- an empty delta for `g1` against itself;
- each refusal: different counts, a grid without substation ids, different line-status
  flags, an id out of range, `names_robust` without names, a wrong name.

### Step 4: the switches, as a filter

- `GridDelta::filtered(mask)` returns a new delta without the sections whose field is off.
  `apply` reads no switch: it applies what is in the delta.
- One switch per (element kind, field), named `<kind>_<field>`: `load_p`, `load_q`,
  `load_status`, `load_bus`, `gen_v`, `line_status`, `trafo_ratio`, ... The full list comes
  from the inventory.
- Groups that set several at once: `topology` (every busbar), `status` (every status),
  `injections`, `slack`, `limits`, and one per element kind (`load`, `gen`, ...).
- The coupling of status and busbar is applied here: with `<kind>_status` on and
  `<kind>_bus` off, the busbar of every element whose status changes is kept (a
  reconnection needs one); with `<kind>_status` off and `<kind>_bus` on, the element stays
  disconnected but gets `g2`'s busbar.

Tests: for a set of switch combinations, `compare_network_input(apply(g1, d.filtered(S)),
g2, tol=0.)` reports exactly the fields switched off, and nothing switched on.

### Step 5: Python bindings, equality, pickle

- `lightsim2grid.network.GridDelta`: `from_grids(g1, g2, tol=..., store_names=False)`,
  `apply(grid, copy=False, names_robust=False, **switches)` (returns the grid it modified,
  or the new one), `filtered(**switches)`, `fields()`, `__len__` (number of entries),
  `__eq__`, pickle.
- A test that the delta's field list matches the setpoint lists of `compare_lsgrid.py`, so
  the two cannot drift apart.
- A user page `docs/grid_delta.rst` (sphinx built with `-W`).

### Step 6: binary save and load

- `save_binary(path)` / `GridDelta.load_binary(path)` through `BinaryArchive`, with its own
  type tag, so the file gets the same header, format version, size validation and atomic
  write as a grid file. Suggested extension `.lsd`, so a delta is not mistaken for a grid.
- Each section starts with its one-byte value type (f64 only for now).
- Tests: the same as `test_binary_serialization.py` does for a grid (round trip, truncated
  or corrupted file, wrong type, unsupported format version), and a committed reference
  file guarding the layout.

### Step 7: `delta.to_topo_action()` (as implemented: `to_topo_action(grid)`)

The topology part of a delta as a `TopoAction`, for `ScenarioSweep.set_topo_actions` and
`LightEnv`. `TopoAction` itself does not change (the rest of #301 is separate).

- Busbars and statuses of loads, generators, storage units, lines and transformers become
  `add_element` / `set_line_status` entries (grid2op numbering: lines then transformers).
- `TopoAction` follows grid2op: `set_bus -1` on one end trips the whole branch, and a
  reconnected branch gets its other end back on its last bus. So a branch whose status
  changes is written with both ends, and every branch ends on `g2`'s buses.
- Raises, naming the entry, on what `TopoAction` cannot express: one branch end opened
  alone, a static generator, shunt, SVC or HVDC moved, a busbar changed on an element that
  stays disconnected (see "Decisions taken").
- The setpoints are not part of it: a sweep row still gets its injections from `modify_*`.

Tests: `apply(g1, d)` and `d.to_topo_action().apply_to_gridmodel(g1)` give the same
topology; a `ScenarioSweep` row played from it matches a single solve on `apply(g1, d)`
with the same injections; each refusal.

## Field inventory

The list each step works from. "Delta" fields are compared exactly by the diff, "structure"
fields with the tolerance, "out" fields are neither: the diff ignores them.

| kind | structure | delta |
|---|---|---|
| substation | id, name, max busbars, nominal voltage | -- |
| load | id, name, substation, topology position | status, busbar, target p, target q, can join slack, slack weight, slack status |
| generator | id, name, substation, topology position, capability curve | status, busbar, target p, target vm, voltage regulator on, regulated bus, min / max q, min / max p, is slack, can join slack, slack weight, slack status, can be pv, reactive range max, raw target q |
| static generator | id, name, substation, topology position | status, busbar, target p, target q, min / max p, min / max q, can join slack, slack weight, slack status |
| storage unit | id, name, substation, topology position | status, busbar, target p, target q, target vm, voltage regulator on, min / max p, min / max q, is slack, can join slack, slack weight, slack status |
| shunt | id, name, substation, topology position, section table | status, busbar, target p, target q, section count, section regulation |
| SVC | id, name, substation, topology position | status, busbar, regulation mode, target vm, target q, slope, b min / b max, b0, regulated bus, standby flags, thresholds and targets, can be pv |
| line | id, name, substations, topology positions | global status, status of each end, busbar of each end, current limits, r, x, h1, h2 (admittances derived) |
| transformer | as a line, plus tap side, tap tables, shift-dependent r/x | as a line (r, x, h1, h2 the neutral ones), plus neutral ratio, ratio, shift, ratio and phase tap positions, tap regulation |
| HVDC line | id, name, substations, topology positions, r, nominal voltage, losses (% and MW) | status of each end, busbar of each end, p setpoint, target vm of each end, converters mode, droop enabled / p0 / k, pmax each way, AC emulation frozen |
| converter station | converter type, loss factor | voltage regulator on, target vm, target q, min / max q, power factor, can be pv, reactive range max |
| grid | number of substations, busbars per substation, `sn_mva` | `ignore_status_global`, `synch_status_both_side`, reference slack bus |
| grid, out | -- | algorithm names and configurations, outer loops and their driver, `init_vm_pu`, uniform voltage start, `keep_vinit_at_group_controlled_buses`, `hold_frozen_regulators`, `dc_distribute_slack_on_can_participate`, `reactive_dispatch_olf`, init kwargs, `ls_to_orig`, bus fusion representatives, `setpoint_change_tol` |

To confirm while writing step 2: the bus voltage limits (`set_bus_voltage_limits`) and the
generator reactive key (`set_gen_reactive_key`), which are not placed yet.

## Open questions

Questions 1 to 5 of the first draft are answered (see "Decisions taken"). Left:

1. **`remap(grid)`** (resolving the stored names against another grid, returning a delta in
   that grid's ids): kept for later, with "addressing by name only".
2. **The bus voltage limits** (`set_bus_voltage_limits`) and **the generator reactive key**
   (`set_gen_reactive_key`): not placed yet. By the rule "limits are delta", both go in the
   delta unless step 2 shows otherwise.

## As implemented

Where the implementation departs from the plan above, and why:

- **Step 1, old binary files.** `BINARY_FORMAT_VERSION` is 23. A file of format 22 still
  loads: the archive now knows the format of the file it reads, and `LSGrid::read_binary_state`
  reads a format-22 state without its last field (the tolerance then takes its default). The
  format-22 fixture is kept to guard that path.
- **Step 1, NaN.** A setter now treats a change from or to NaN as a change, whatever the
  tolerance: `abs(old - new) > tol` was false whenever one side was NaN.
- **Step 2.** A few fields needed a C++ entry point: `set_sgen_limits`, `set_svc_regulated_bus`,
  `reactivate_dcline_side1/2` (one station could be opened, not reconnected),
  `get_gen_capability_curves`, and the binding of `change_q_gen`. The storage regulated bus
  and the transformer ratio regulation mode are derived (local only; VOLTAGE whenever there is
  a ratio tap changer).
- **Step 3, derived values held all the same.** A converter station's active target and an
  LCC station's reactive power follow the line's set-point (and power factor), but a change
  below the grid's set-point tolerance leaves them where they were: an exact copy has to write
  them as stored. They are delta fields (`dcline_station1_p`, `dcline_station1_q`, ...), and a
  station's `target_p_mw` moved from the derived list of `compare_lsgrid.py` to its set-points.
- **Step 3, apply.** For each element the delta touches, apply takes the element's own values
  with the delta's on top, and writes what differs phase by phase (busbars, statuses, tap
  positions, set-points and limits, control modes, the slack, then what joining the slack or
  moving a set-point resets). A field another setter changed as a side effect is written back,
  and a final check throws if a field could not be reached. So "the fields the delta does not
  hold keep the target's values" holds even through coupled setters.
- **Step 3, structure.** A transformer is compared on its neutral values (the ones its taps
  and the shift-dependent impedance apply to) and its tap tables, not on its impedance at its
  taps, which follows the tap position (a delta field).
- **Branch parameters.** A branch's r, x and shunt admittances, and a transformer's neutral
  ratio, moved from the structure to the delta (`line_r` ... `trafo_b2`, `trafo_neutral_ratio`,
  phase "parameters", before the taps): a time series of real grid snapshots whose rows differ
  in one branch's impedance needed a base grid per row. A transformer's are its neutral values,
  so that a tap move and an impedance change compose; its tap tables stay structure.
- **Step 4.** Status and own-busbar sections are always sparse: the coupling of the two needs
  to know which elements change status, which a dense section does not say.
- **Step 7.** `to_topo_action(grid)` takes the grid the delta is meant for: the delta knows
  neither the busbar an element is reconnected on when it does not move it, nor whether an
  element it only moves is connected.
- **No bus (-1).** A converter gives an element disconnected in its source grid `-1` as its
  stored bus (each end of a branch, each station of an HVDC line) and, for a generator or an
  SVC, as its regulated bus. No setter wrote that: `change_bus` refuses `-1`. apply sets it
  through the containers' `forget_bus` (a disconnected element only), right after the status
  when the element is disconnected by the same delta; the regulated-bus setters accept `-1`,
  and an SVC's mode and regulated bus are one group, written in the order that never asks a
  connected SVC in VOLTAGE mode to regulate no bus. Found on consecutive real grid snapshots.
  With the status switched off, `filtered()` drops a "no bus" busbar of an element whose status
  change it drops: that element stays connected, and keeps its bus.
- **Part of a delta by element** (added after the plan, for counterfactual studies of
  topological actions): `select` / `drop` take switch names, element ids per kind and
  substations (with the grid). A branch is matched end by end; one keeping the status of one
  end only is resolved with the grid's per-end setters, which now follow the line-status flags
  (they used to change the end alone).
- **A branch opened or closed as a whole is not split by a substation** (`cut_branches`, the
  user's decision): splitting it gave a half-open branch found in neither grid, and its
  global status (whether it is in the grid at all) depended on the grid each part was applied
  to, so "every change but S" and "the changes at S, undone" disagreed on it. `"delta"`
  (default) switches it whole as in the delta, in a part and in its complement alike, so
  select then drop is still the whole; `"grid"` leaves it untouched; `"split"` is the
  setter-based resolution above. It applies when the delta changes both end statuses and
  `fields` cover the three statuses; a field naming one end alone still splits.
- **`without`** (asked for after `select`): `d_b.without(d_a)` keeps the entries of `d_b` that
  `d_a` does not hold with the same value; no reference grid needed, and what `d_a` changes and
  `d_b` does not is simply not part of it (the user's use case applies it to the reference).
  Named for no time order between the two (the user rejected `beyond`, `xor` is symmetric,
  `not_in` reads as a predicate). The connection of an end (status + busbar) is one unit, and
  a branch opened or closed as a whole whose ends do not both differ follows `cut_branches`,
  through the same second half as `select` (`_finish`). On real snapshots, entry by entry
  split two more kinds of unit, so they are taken whole too: the table's field groups (one
  setter, written together) and a slack weight with `is_slack` (the weight is written for a
  participant only). The result is a delta from the reference: applied to another grid, a
  field it holds can need one it does not (a weight on a generator that grid took out of the
  slack), and apply refuses it; the topology part alone has no such dependency.
- **Found along the way, not fixed here.** In a `ScenarioSweepCPP` with a distributed slack, a
  row with a topological action is wrong, and changes the result of the other rows (reproduced
  with a plain `TopoAction`, no delta involved): issue #326.

## Later

- The bundle file (one grid and N deltas, with an offset index so delta k is read alone)
  and the size / load-time comparison against N full grids: second PR.
- `combine(deltas)`, and the rest of #301 (`TopoAction` gaining the new entries).
- Running a batch on each `apply(ref, d_k)`.
- Lossy value types.
