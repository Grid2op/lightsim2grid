Change Log
===========

[TODO]
--------
- node breaker topology (the "detailed topology": switches, breakers, connectivity nodes and
  busbar sections inside each substation, following pypowsybl's node-breaker view). What the
  first version deliberately leaves out, so it is not forgotten:

  * grid2op ``LightSimBackend`` switch support: build grid2op's ``DetailedTopoDescription``
    from ``get_substations()`` / ``get_switches()`` / ``get_busbar_sections()`` and the
    ``node_id`` of each element, implement ``can_handle_switch()`` /
    ``get_switches_position()``, and route switch actions to ``update_switches``.
  * switch contingencies (an N-1 on a breaker) in the batch algorithms
    (``ContingencyAnalysis`` / ``ScenarioSweep``): they edit Ybus coefficients per branch and
    know nothing of switches.
  * per-node results (voltage / angle of every connectivity node), beyond busbar sections.
  * compacting the per-bus storage: substations are sized for the maximum number of buses any
    switch configuration can produce (``min(n_busbar_sections + n_branch_terminals, n_feeders)``
    per voltage level), so ``total_bus()`` grows a lot on large grids; every O(total_bus)
    vector and scan pays for it.
  * detailed topology combined with ``fuse_zero_impedance_branches``, ``convert_dangling_lines``
    or ``buses_for_sub=True`` in ``init_from_pypowsybl`` (refused for now).
  * flipping the ``init_from_pypowsybl(detailed_topology=...)`` default from ``False`` to
    ``"auto"`` (it changes the local bus numbering of every voltage level).
  * a bulk internal-connections getter upstream in pypowsybl, to drop the per-voltage-level
    ``get_node_breaker_topology`` loop of the loader.
  * a C++ test fixture generated from pypowsybl's ``four_substations`` node-breaker network, by
    extending ``lightsim2grid/tests/_gen_exotic_elements_case.py``'s allowlist with the new
    ``init_detailed_topology`` / ``set_*_to_node_id`` calls.
- ``compute_physical_violations`` in the batches: each converged row builds its own row view, clones
  every outer loop and builds the bus reactive plan once per loop reading it. Reusing the view the row
  was solved with and sharing one plan did not change the timing measurably on the default loop list.
  Follow-up: profile the per-row checks before optimising them.
- ``ScenarioSweep.set_topo_actions`` still refuses, each a value-level extension to write: reactivating a
  generator on the angle reference bus, or one in a voltage-control group (disconnecting them works); a branch with one end open put back on; the DC algorithm; ``keep_jacobian``
  with a generator moved or reactivated.
- ``NRSing_KLU`` (and the other plain KLU algorithms) give up on some real grid snapshots when a
  refactorization meets a zero pivot: they have no refactorization fallback, which ``NROuter_*`` has.
  Follow-up: decide whether the fallback (``set_refactor_fallback``) should be on by default.
- Without ``ReactiveLimits``, a bus' reactive power is split between its units differently from
  OpenLoadFlow (the bus total matches). Follow-up: OpenLoadFlow's dispatch when its reactive limits are off.
- ``PhaseControl``: OpenLoadFlow's current-limiter one-tap move can undo itself depending on how its
  Newton rounds the shift it writes back (see ``PhaseControlLoop.hpp``); not reproduced, so a limiter
  can end one tap apart. Follow-up: decide whether to mirror it or leave it documented.
- OpenLoadFlow's outer loops in the ``NROuter_*`` algorithms: ``FreezingHvdcACEmulation``,
  ``AreaInterchangeControl``, ``SecondaryVoltageControl``, ``TransformerReactivePowerControl`` and
  ``AutomationSystem`` are not there yet, and ``PhaseControl``, ``TransformerVoltageControl`` and
  ``ShuntVoltageControl`` have one mode each, not the incremental ones (plan in
  ``docs/dev_notes/outer_loops_fixed_sparsity.md``).
- Control limits are **enforced** by the outer loops of the ``NROuter_*`` algorithms only
  (``DistributedSlack``, ``ReactiveLimits``): the other algorithms still converge to a state
  ``compute_physical_violations`` then flags (``GenPCheck``, ``BusQCheck``).
  ``docs/dev_notes/nr_control_limits.md`` is a design note for enforcing them inside the Newton
  itself, companion to
  ``docs/dev_notes/outer_loop_checks_missing_data.md``: it argues that reactive limits, slack
  active limits, tap-ratio control, area interchange and secondary voltage control are one
  mathematical object -- a bounded control resource complementary to a regulated quantity --
  expressible as projection rows solved by a semismooth Newton, inside the existing
  fixed-sparsity / value-level-masking contract, with only tap *discreteness* left needing
  iteration around the solve. It also covers state-dependent slack weights (OLF's
  ``balanceType``) and the hydro produce / absorb mode question. Nothing of it is implemented
  and none of its cost claims is benchmarked.
- ``lightsim2grid/network/from_pypowsybl/_olf_bake.py`` has grown past what one file should
  hold. Split it into sub-files along what each rule bakes (taps and sections, generator
  voltage control, reactive-limit switches, SVCs, active power and slack participation),
  so a failing bake points at one readable module rather than at a thousand-line file.
- The bake rewrites the grid silently: a caller cannot tell which decision produced the
  state it is handed. Add an opt-in, off-by-default report of every change
  ``bake_outer_loops`` made -- "gen xxx removed from the slack participants", "batt yyy
  frozen to PQ", "tap zzz fixed at position n" -- in a machine-readable form (json), with
  the rule that decided it.
- ``modify_gen_v`` can only vary a GENERATOR's voltage set-point: there is no
  ``modify_svc_v`` and no ``modify_hvdc_v``. So a generator whose regulated bus is also
  regulated by a voltage-mode SVC or an hvdc converter station cannot be moved by a batch
  at all -- that element keeps asking the bus for its own, fixed magnitude, and a bus has
  only one. Such a row is refused (``_row_gen_v_conflicts``) rather than silently solved
  at whichever set-point was written last, so the limitation is visible rather than
  quiet, but it IS a limitation: those generators are effectively fixed for the whole
  sweep, and their ``gen_v`` gradient is zero. Lifting it means a per-row set-point for
  the other two families as well, and deciding what a control GROUP's set-point means
  when its members are given different ones.
- ``compute_physical_violations`` checks a voltage controller's reactive capability per
  BUS, which is right for the machines that pin it locally but says nothing per element
  where the solver DID solve each one: a generator regulating a remote bus, and the hvdc
  stations sharing one control group, get their own reactive output back
  (``get_controller_q``), so each could be compared against its own ``min_q_mvar`` /
  ``max_q_mvar`` on top of the bus-level check. Report both, without making the bus-level
  one per machine: the split between machines the solver did NOT solve for stays a
  convention (``_split_q_residual_per_bus``).
- ``SubstationContainer::sub_vn_kv_`` is dead state: its only writers (``init_sub()``
  and the two-argument constructor) are called from nowhere, and nothing reads it
  back, so it is empty on every grid every loader produces and in every binary file
  saved so far. It is also redundant -- a substation's nominal voltage is the common
  vn_kv of its buses, i.e. ``sub_vn_kv_[I] == bus_vn_kv_[I]`` for ``I < n_sub``, which
  ``check_valid()`` now enforces when it is present. Decide: either drop it from
  ``StateRes`` (needs a ``BINARY_FORMAT_VERSION`` bump) or have ``init_bus()`` fill it
  and make it mandatory (changes what newly-saved files contain, and can only become
  mandatory once no already-saved file needs to load). See the long note on the member
  itself in ``SubstationContainer.hpp``.
- Remote voltage control fails on a majority of generator / bus pairs, and it looks like a bug
  rather than a data problem. Pointing generator ``g`` at a bus one branch away, with that bus'
  voltage FROM THE BASE SOLUTION as the target, works for some generators and not others: on
  case9241pegase, 895 of the 1445 pairs make a system the Newton-Raphson cannot solve, while the
  remaining 550 converge together in 19 iterations. It is the individual pairs and not the count --
  taking 20 controllers at a time along the generator list, seven windows out of eight converge in 6
  iterations and one does not. At scale it fails on the FIRST iteration with ``InifiniteValue`` or
  ``SolverFactor``, which points at the linear solver or at the Jacobian assembly rather than at the
  data: the base solution satisfies KCL at every bus, so a solution demonstrably exists, and the
  setpoint asked of each controlled bus is the magnitude that bus already holds. Neither feasible
  setpoints nor forbidding control cycles (a strict order on ``(vn_kv, bus id)``) changes it.
  Reproduce with ``benchmarks/make_exotic_grid.cpp``, which works around it by applying the control
  in verified chunks and dropping the ones that do not solve.
- [refacto] have a structure in cpp for the buses
- [refacto] have the id_grid_to_solver and id_solver_to_grid etc. directly in the solver and NOT in the gridmodel.
- [refacto] put some method in the DataGeneric as well as some attribute (_status for example)
- support 3w trafo (as modeled in pandapower)
- improve speed by not performing internal checks 
  (keep check for boundaries and all for python API instead) [see `TODO DEBUG MODE` in c++ code]
- improve speed
- code parrallelism directly in the `Computer` and `SecurityAnalysisCPP` classes
- use the "multi slack hack" (see issue #50) for SecurityAnalysis or Computer for example
- code `helm` powerflow method
- interface with gridpack (to enforce q limits for example)
- maybe have a look at suitesparse "sliplu" tools ?
- pybind11's Eigen support has no ``type_caster`` for ``Eigen::Ref<const
  Eigen::SparseMatrix<...>>`` (only for a concrete, owning ``Eigen::SparseMatrix``):
  its generic sparse caster default-constructs a ``Type value;`` member internally,
  which is impossible for ``Eigen::Ref`` (dense or sparse -- a ``Ref`` must be bound
  to something at construction). pybind11 works around this for *dense* ``Eigen::Ref``
  with a hand-written caster (delayed construction via ``std::unique_ptr``), but ships
  no equivalent for the sparse case. Because of this, every pybind11-exported function
  taking/returning a sparse matrix (``BaseAlgo::compute_pf_with_input_validation``'s
  ``Ybus``/``Bbus``, ``BaseFDPFAlgo::debug_get_Bp_python``/``debug_get_Bpp_python``,
  ``get_J_python``, etc.) uses a bare ``Eigen::SparseMatrix<...>`` instead of the
  ``EigenRefConstCplxSpMat``/``EigenRefConstRealSpMat`` aliases used everywhere else in
  the C++-internal API, which costs one matrix copy per python call. Eigen's
  ``SparseRef.h`` shows the ``Ref`` *can* bind zero-copy onto an
  ``Eigen::Map<SparseMatrix<...>>`` built straight from a scipy CSR/CSC matrix's
  ``data``/``indices``/``indptr`` buffers (our aliases use ``Options=0``, so the
  ``StandardCompressedFormat``-triggered copy path in ``Ref<const SparseMatrix>``'s
  constructor never fires). A custom pybind11 ``type_caster`` specialization for
  ``Eigen::Ref<const Eigen::SparseMatrix<Scalar,...>>`` (mirroring pybind11's own
  dense-``Ref`` ``eigen_map_caster`` pattern: hold the three numpy buffers + a
  ``unique_ptr<Map>``/``unique_ptr<Ref>`` built in ``load()``) would remove that copy
  on the load (python -> C++) direction, which is what matters for ``compute_pf``'s
  hot path. The return (C++ -> python) direction would still copy either way -- python
  needs its own owned object there regardless.
- `GeneratorContainer::is_pseudo_off` (used when ``turnedoff_no_pv`` /
  ``LightSimBackend(turned_off_pv=False)`` is active) is not implemented as
  originally intended: it currently only checks ``target_p == 0`` to decide a
  generator is "pseudo off" (and so should not pin its bus voltage). It was meant
  to emulate PowSyBl OpenLoadFlow's own rule
  (``generatorsWithZeroMwTargetAreNotStarted``,
  ``AbstractLfGenerator.checkIfGeneratorStartedForVoltageControl``), which
  additionally requires ``min_p > 0`` (a generator with ``min_p <= 0`` is allowed
  to legitimately sit at 0 MW and stays a normal voltage-controlling PV bus even
  at ``p == 0``). ``GeneratorContainer`` now stores ``min_p`` (optional, see
  ``set_p_limits`` / ``LSGrid::set_gen_p_limits``), so what is left is to decide
  what ``is_pseudo_off`` should do when a grid has none and then have it check
  ``target_p == 0 AND min_p > 0``, matching OLF. For
  now this OLF-specific behavior is instead reproduced Python-side, on the
  pypowsybl-loading path only, by ``lightsim2grid.network.from_pypowsybl.
  bake_outer_loops`` (see ``_bake_generator_not_started`` in ``_olf_bake.py``),
  which rewrites ``voltage_regulator_on=False`` in the IIDM network for such
  generators before conversion, rather than relying on this C++ mechanism.
- ``fuse_zero_impedance_branches`` (``from_pypowsybl.init()``) deactivates a fused
  branch and leaves its "loser" bus with no elements, so the *reduced* network
  lightsim2grid actually solves no longer knows that bus's voltage or that
  branch's flow. This is invisible to the C++ solve itself (the reduced problem
  is solved correctly), but it means ``LSGrid.get_V()``/``get_lines()`` alone
  cannot answer "what is bus X's voltage" / "what flows through branch Y" for a
  fused-away bus or branch -- only ``LightsimResultNetwork``
  (``_result_network.py``) currently reconstructs these (fused-bus voltage via
  the new ``LSGrid._bus_fusion_rep``; a leaf-endpoint branch's flow via
  Kirchhoff's current law, see ``_reconstruct_fused_branches``), so anyone
  reading the grid directly through the C++ API (or another Python wrapper)
  still sees ``v_mag=0`` / 0 flow. What's implemented is fine for now, but at
  some point this should be pushed down into the C++ core itself (eg have
  ``LSGrid`` report a fused-away bus's voltage as its representative's
  directly, and/or not deactivate a fused branch attached to only one other
  fused branch) so every consumer benefits, not just callers that go through
  ``LightsimResultNetwork``.

TODO: speed directly update the pv, pq, Sbus and Ybus part when updating the elements
      (less error prone and faster to recompute). Then what is passed to the solver 
      is "only" a "mask" of these data when null
TODO: https://github.com/haranjackson/NewtonKrylov for another type of algorithm ?
TODO: in ContingencyAnalysisCpp: add back the `if(!ac_solver_used)` inside the  `remove_from_Ybus`
      in order to perform the "invertibility" check
TODO: in `main.cpp` check the returned policy of pybind11 and also the `py::call_guard<py::gil_scoped_release>()` stuff
TODO: a cpp class that is able to compute (DC powerflow) ContingencyAnalysis and TimeSeries using PTDF and LODF
TODO: integration test with pandapower (see `pandapower/contingency/contingency.py` and import `lightsim2grid_installed` and check it's True)
TODO: speed: `BaseBatchSolverSynch::compute_amps_flows` / `compute_active_power_flows` build
      `Efrom`/`Eto` via `CplxVect(_voltages.col(...))` for every line/trafo element, once per
      call -- a full nb_steps-sized copy each time. `_voltages` is RowMajor, so a column isn't
      contiguous and can't bind to `Eigen::Ref`, and the surrounding ternary also needs a
      common type with `CplxVect::Zero(nb_steps)` for the open-side case. Removing the copy
      would need a control-flow restructure (separate open-side / closed-side code paths),
      not just a reference-type change.
TODO: building ``examples/dist_slack_algorithm`` against a NICSLU/CKTSO-enabled
      ``lightsim2grid_core`` fails: ``NICSLUSolver.hpp`` (pulled in transitively via
      ``Solvers.hpp``) needs NICSLU's own SDK header ``nicslu_cpp.inl`` (and, presumably,
      CKTSO's own headers for ``CKTSOSolver.hpp``), which are a private implementation
      detail not exposed by an installed ``lightsim2grid_core`` CMake package. The plugin's
      ``CMakeLists.txt`` only special-cases SuiteSparse/KLU's headers this way (see the
      comment there), not NICSLU/CKTSO's. Found while verifying the ``-march=native``
      matching fix below against a full ``env_compile_all.sh`` build; not fixed.
TODO: add a CI job that builds one of the example C++ algorithm plugins
      (``examples/dist_slack_algorithm`` or ``examples/external_algorithm``) against a
      ``lightsim2grid_core`` built with ``__COMPILE_MARCHNATIVE=1``, and actually loads +
      runs it (not just compiles it), to catch a regression of the ``-march=native``
      matching mechanism (``lightsim2grid_core_MARCH_NATIVE`` export +
      ``examples/cmake/MatchLightsim2gridBuildFlags.cmake``, see ``docs/solver_plugin.rst``).
      ``.github/workflows/main.yml``'s ``test_march_native`` job and
      ``test_plugin_against_installed`` job each cover half of this (the former builds
      lightsim2grid itself with the flag but does not touch a plugin; the latter builds a
      plugin but never with the flag) -- neither exercises the combination.
TODO: Levenberg-Marquardt damping (a.k.a. Tikhonov-regularized Newton) : adding small decreasing
      lambba coefficients to the diagonal of J to improve its conditionning.
TODO: a "combine mode" axis for ``ScenarioSweepCPP`` choosing between the current
      row-aligned / zipped semantics (row `i`'s injection paired with row `i`'s
      contingency) and a cartesian one ("every registered contingency x every
      injection profile").


[1.4.1] 20xx-xx-xx
--------------------
- [BREAKING] ``BINARY_FORMAT_VERSION`` 26 -> 28: the detailed topology, the node of every terminal
  the rules a projection of the switches applies and the regulated elements are part of the state.
- [BREAKING] a voltage regulator regulates an element or a busbar section, not a bus: ``set_gen_regulated_element``
  and ``set_svc_regulated_element`` replace ``set_gen_regulated_bus`` and ``set_svc_regulated_bus``, which raise.
  ``set_trafo_ratio_tap_regulation`` and ``set_shunt_section_regulation`` take the element too.
- [BREAKING] a regulator whose regulated element is disconnected is suspended, as in OpenLoadFlow
  (``voltage_regulator_state``), and resumes with it; the solve raised, or it regulated its own bus.
- [BREAKING] (C++) ``VoltageRegulatorState`` replaces the ``voltage_regulator_on`` boolean of the containers, and the
  setters of a regulated bus are gone.
- [BREAKING] ``ContingencyAnalysis`` / ``ScenarioSweep``: a row that trips an element another unit regulates, or strands
  its bus, suspends that voltage control: the base grid's was silently kept.
- [BREAKING] ``ContingencyAnalysis`` / ``ScenarioSweep`` on a grid with a detailed topology: a row disconnects what the
  breakers it opens leave on no bus (a feeder alone on a bus without busbar section), as a one-off solve does.
- [BREAKING] (C++ / plugins) ``BaseAlgo`` has new virtual methods for the rows that move a voltage control
  (``supports_moved_voltage_controllers``, ``set_voltage_control_reach``, ``set_row_voltage_control``): rebuild the plugins.
- [BREAKING] ``GridDelta`` and ``compare_network_input``: the regulated buses are replaced by the regulated elements.
- [FIXED] ``init_from_pypowsybl(detailed_topology=True, olf_rules=True)`` failed when a branch has both ends
  on one bus: the projection of the switches now leaves it out too, until its ends are separated.
- [FIXED] a switch change no longer connects again what ``only_main_component`` (the default) left out of a grid
  loaded with ``detailed_topology=True``; the powerflow then diverged.
- [FIXED] opening then closing a switch gives back the angle droop of the HVDC lines and the angle reference it
  displaced, and costs no new analysis of the matrix when its pattern is the same in the end.
- [FIXED] ``consider_only_main_component`` disconnected a half-open line whose open end was last on a bus outside
  the main component, and kept an HVDC line on with no station left in it.
- [FIXED] ``init_from_pypowsybl(detailed_topology=True)``: a generator or a storage unit out of service at load takes
  its share of the active power balancing once a switch connects it.
- [FIXED] a remote voltage regulator follows the element it regulates when a topology change moves it to another bus.
- [FIXED] the ``update_topo`` docstring said ``0`` disconnects a side: it is ``-1``.
- [FIXED] issue #368: ``init_from_pypowsybl`` ignored the ``regulated_element_id`` of the VSC converter stations, which
  held their own bus at a target meant for another one.
- [FIXED] ``init_from_pypowsybl(olf_rules=True)`` with pypowsybl 1.17 and later: a battery whose voltage control
  OpenLoadFlow finds implausible kept regulating.
- [FIXED] ``modify_gen_v``: a row moving a generator away from the set-point of a storage unit regulating the same bus
  is refused, as with a converter station; it was solved at the generator's.
- [FIXED] disconnecting, connecting back or moving a unit that does not regulate, on the bus of a remote regulator,
  left the reactive power shared as before until something else rebuilt the control groups.
- [FIXED] the ``ReactiveLimits`` loop in a batch: a unit held at its limit regulates again when its voltage calls for
  it; another unit of its control group, tripped by the row, counted as holding the group.
- [FIXED] ``modify_gen_v``: a generator the row trips no longer sets the voltage of its control group.
- [FIXED] ``modify_gen_v``: a row that trips a storage unit regulating the bus of a generator was not solved, as if
  their set-points still contradicted each other.
- [FIXED] ``get_gen_results``: a storage unit or a converter station the row trips no longer takes a share of the
  reactive power of the generators of its bus.
- [FIXED] a batch row that trips the generator regulating the bus of a tap changer or of a shunt an outer loop moves is
  ``BATCH_UNSUPPORTED``: it was solved as if they stayed idle.
- [FIXED] a batch row that trips, or an action that places, a unit without voltage control on the bus of a control
  group is ``BATCH_UNSUPPORTED``: the reactive power was shared as in the base grid.
- [FIXED] ``keep_jacobian`` turned on between two ``compute`` of a ``ScenarioSweep``: the actions it does not support
  are refused then too, they were no longer checked.
- [FIXED] ``benchmarks/make_exotic_grid.cpp`` did not compile, then made a grid the solver refuses.
- [ADDED] ``ScenarioSweep.set_topo_actions``: a row can move, or disconnect, an element whose voltage a unit regulates,
  or a generator that regulates another element. The unit regulates the bus its element is on in that row.
- [ADDED] the detailed topology: the switches inside each substation (pypowsybl's node-breaker
  view), read by ``init_from_pypowsybl(detailed_topology=True)`` and operated with
  ``LSGrid.set_switch_open`` / ``update_switches``. See ``docs/detailed_topology.rst``.
- [ADDED] ``LSGrid.get_switches``, ``get_busbar_sections``, ``get_node_bus``,
  ``get_substation_topology`` and the ``node_id`` of every element.
- [ADDED] the ``fictitious`` flag of the switches, read from pypowsybl and part of the saved state.
- [ADDED] bus and switch actions on the same grid: disconnecting an element opens its breakers, any other bus
  action takes its substation off its switches. See ``LSGrid.get_substation_topology_kind``.
- [ADDED] ``LSGrid.preview_switches``: the bus of each element for some switch positions, the grid unchanged.
- [ADDED] ``LSGrid.switches_from_buses``: the way back, which switches to move to have some elements on some buses.
- [ADDED] ``LSGrid.set_angle_ref_element``: an angle reference that follows an element or a busbar section.
- [ADDED] issue #282: storage units and VSC converter stations regulate the voltage of another element, alone or with
  other units (``set_storage_regulated_element``, ``set_hvdc_station_regulated_element``), as in OpenLoadFlow.
- [ADDED] ``GridDelta`` and ``compare_network_input`` on grids with a detailed topology: a delta holds the switches
  that move and the substations off their switches, and not the buses that follow from them.
- [ADDED] ``LSGrid.get_terminals_held_off``, ``get_droops_suspended``, ``get_substations_cut_off`` and
  ``get_angle_ref_bus_displaced``: what a projection of the switches remembers for the next one.
- [ADDED] ``LSGrid.init_busbar_sections``: busbar sections a unit can regulate on a grid without switches.
- [ADDED] ``ContingencyPropagator`` takes an ``LSGrid`` with a detailed topology in place of the pypowsybl network,
  and propagates with its switches where they are.
- [ADDED] ``LSGrid.set_dcline_station_names``: names of the converter stations, set by ``init_from_pypowsybl``.
- [FIXED] ``ContingencyPropagator``: an internal connection to a node above all the others could trip the
  equipment of another voltage level.


[1.4.0] 2026-12-17
--------------------
- [BREAKING] ``ScenarioSweep``: an element both in a row's ``set_contingency_*`` mask and in its
  ``set_topo_actions`` action stays out, the rest of the action applies ("the contingency wins").
  Such a row used to be refused.
- [BREAKING] (C++ / plugins) ``BaseAlgo::get_outer_end_state`` replaces ``get_outer_target_p``,
  ``get_outer_hvdc_status``, ``get_outer_phase_tap``, ``get_outer_ratio_tap`` and
  ``get_outer_shunt_sections``; ``BaseOuterLoop`` gains ``end_state``. Rebuild plugins.
- [BREAKING] (C++ / plugins) ``OuterResumePoint`` holds the loops' end state by element, not clones of the
  loops (``LS2G_HAS_OUTER_RESUME_POINT_STATE``). Rebuild plugins; Python is unchanged.
- [BREAKING] ``NR_*`` with a distributed slack: the Jacobian lays the slack buses other than the
  reference out among the pv / pq buses, no longer after them (see ``get_theta_to_J_col()``).
- [BREAKING] (C++) ``LSGrid::get_free_vm_slack_solver_buses`` is now ``get_pq_slack_solver_buses``,
  ``VoltageControlPlan::free_vm_slack_buses`` ``pq_slack_buses``. Its ``build_free_vm_slack`` and
  ``build_solver_side`` are gone; ``build_pv_pq``, which now fills ``pq_slack_buses``, is no longer ``const``.
- [BREAKING] ``slack_weight`` is a unit's raw weight, kept where it does not share; ``is_slack`` says whether it does.
- [BREAKING] the "can participate" overshoot is gone (``set_*_can_participate_slack_overshoot``): the bake and
  the redistribution hold a capped unit at its limit instead.
- [BREAKING] moving a set-point no longer puts a unit in the slack: it releases a unit held at a limit.
- [BREAKING] a generator at 0 MW is pseudo-off whatever its part in the slack: with
  ``LightSimBackend(turned_off_pv=False)``, a slack generator at 0 MW no longer holds its bus voltage.
- [BREAKING] every connected unit that can join the slack with a positive weight takes its share in the solve,
  loads and static generators included; ``add_gen_slackbus`` now only makes a unit join (slack refactor, step 2b).
- [BREAKING] tripping the only unit that can join no longer fails (``NR_*``) nor goes unreported (``NRSing_*``):
  both report ``ActivePowerUnbalanced``.
- [BREAKING] ``NRSing_*`` fixes the angle of the angle reference alone. Several fixed phasors (several
  ``ext_grid``) need ``LSGrid.set_fixed_phasor_slack(True)``.
- [BREAKING] ``consider_only_main_component`` no longer makes a unit of the main component join the slack: it only
  moves the angle reference there.
- [BREAKING] (C++ / plugins) ``slack_ids(0)`` is the angle reference, possibly with a weight of 0; the other entries
  are the buses of the units that can join. ``BaseAlgo::retrieve_pv_pq_with_slack`` keeps the PQ ones PQ.
- [BREAKING] binary format 25: grids and deltas saved in an older format are refused.
- [BREAKING] ``LightSimBackend`` uses ``NR_*`` by default, also with a single slack unit (it picked ``NRSing_*``,
  which leaves the balancing on the angle reference when an action moves the unit off its busbar).
- [BREAKING] ``LightSimBackend``: a step that cuts off every unit able to take the active power balancing fails
  (``ActivePowerUnbalanced``) instead of giving that role to a unit of the main component.
- [BREAKING] batch algorithms: the angle reference is any bus the fewest rows strand, the grid's own first
  (was: a slack bus, the largest weight first; ``NRSing_*`` keeps to the slack buses). Rows now match ``ac_pf``
  unless one strands it.
- [BREAKING] the loaders write ``can_join_slack`` and one raw ``slack_weight`` per unit, not the old slack API,
  and set the angle reference (slack refactor, step 4a). A caller saying who can join is obeyed for the slack unit too.
- [BREAKING] ``init_from_pandapower``: a NaN or negative ``slack_weight`` of a slack unit is 0, no longer all of
  them 1; a slack unit of weight 0 takes no share beside units with one (``slack_weight_can_participate``).
- [BREAKING] ``init_from_pypowsybl``: OpenLoadFlow's raw key, not normalised; the angle reference is the network's
  ``slackTerminal`` bus, else the grid's rule. Without any participant, no unit is made the slack.
- [BREAKING] ``init_from_pypowsybl(olf_rules=True)``: OpenLoadFlow's participants alone can join; an explicit
  ``gen_slack_id`` only sets the angle reference.
- [BREAKING] ``LSGrid.update_slack_weights``: a generator it leaves out keeps its ``slack_weight``.
- [BREAKING] the old slack API is removed (slack refactor, step 4b): ``add_gen_slackbus`` / ``remove_gen_slackbus``
  (and storage), ``set_*_can_participate_slack``, ``set_reference_slack_bus`` / ``get_reference_slack_bus``,
  ``assign_slack_to_most_connected``, ``redistribute_active_power``, ``set_dc_distribute_slack_on_can_participate``.
  Use ``set_*_can_join_slack``, ``set_*_slack_weight``, ``set_angle_ref_bus`` and ``prebalance_active_power``.
- [BREAKING] ``GenInfo`` / ``StorageInfo``: ``can_participate_slack`` and ``can_participate_slack_weight`` are gone;
  read ``can_join_slack`` and ``slack_weight``.
- [BREAKING] renamed: the batch option and ``consider_only_main_component`` keyword ``redistribute_slack`` to
  ``prebalance_active_power``; ``pick_reference_slack`` to ``pick_angle_ref_bus``; ``get_ref_slack_bus`` /
  ``get_row_ref_slack_bus`` to ``get_angle_ref_bus`` / ``get_row_angle_ref_bus``; the result and report fields
  ``ref_slack_bus`` / ``ref_slack_moved`` to ``angle_ref_bus`` / ``angle_ref_moved``.
- [BREAKING] ``init_from_pypowsybl(can_participate_slack=...)`` and ``BakeResult.can_participate_slack`` are renamed
  ``slack_held_at_limit``.
- [BREAKING] ``GridDelta``: the ``gen_is_slack`` / ``storage_is_slack`` fields are gone, ``can_join_slack`` carries
  the membership. ``compare_network_input`` no longer reports the derived ``is_slack``.
- [BREAKING] binary format 26: the old API's slack mark is no longer saved; older files are refused.
- [BREAKING] (C++ / plugins) ``SlackParticipation`` lost its mark (``has_tag``, ``add``, ``remove``,
  ``set_can_participate``) and ``LS2G_HAS_CAN_PARTICIPATE_SLACK``.
- [BREAKING] (C++ / plugins) ``BaseAlgo::refactorize_J_at_solution`` and ``solve_J_transpose`` (a block of
  right-hand sides): the adjoint's transposed solve out of the algorithm's own linear solver.
- [BREAKING] (C++ / plugins) ``CAN_SOLVE_MAT`` now means a block transposed solve (``solve_transpose_mat``),
  which a linear solver setting it must provide; true for KLU, KLU with static pivots and SparseLU.
- [DEPRECATED] (C++) ``DistributedSlackLoop::parked_units``: read ``res_slack_status``. It now lists the units
  at a bound around ``NROuter_*`` too.
- [DEPRECATED] ``LSGrid.set_dc_distribute_slack_on_can_participate``: no effect, the DC shares on the units that
  can join as every solve does.
- [FIXED] ``ContingencyAnalysis.set_remedial_actions`` given a generator kept no action on the Python
  side, so ``add_strategy`` refused them all.
- [FIXED] ``ScenarioSweep`` / strategies: an action emptying a busbar, the element its contingency trips
  included, left that busbar counted as occupied, so the row was skipped as a split.
- [FIXED] ``ScenarioSweep`` / strategies with several threads: rows whose actions the contingencies took
  out entirely failed to factorize, the busbars those actions name left unmasked by the workers.
- [FIXED] ``ScenarioSweep`` / strategies: an action putting back a branch open at one end was refused
  even when the row's contingency trips that branch, which then simply stays out.
- [FIXED] ``ContingencyAnalysis`` strategies: one remedial action the batch does not support yet made
  ``compute()`` raise, losing every result. Only its strategy is left out now (``BATCH_UNSUPPORTED``).
- [FIXED] ``ScenarioSweep.set_row_seeds`` with ``init_from_n_powerflow``: a bus a seed gave no value
  for started from the caller's ``Vinit``, not from the "n" solve.
- [FIXED] ``ContingencyAnalysis`` strategies with a distributed slack: a warm start could turn the
  strategy's voltages by a constant angle, the seed measured from another reference bus than the batch's.
- [FIXED] ``ContingencyAnalysis.add_strategy`` / ``add_strategies``: registering n strategies took a time
  growing as n^2 (each new one compared with every registered one, in Python and in C++).
- [FIXED] ``NROuterDist_*``: the ``DistributedSlack`` loop failed on what the units could not take
  even below ``slack_bus_p_max_mismatch_mw`` (in a batch row, once its lost power was shared); as
  around ``NROuter_*``, it now stays on the slack bus.
- [FIXED] ``DistributedSlack`` with ``run_without_participant`` (OpenLoadFlow's outer loops) failed when
  every unit flagged "can participate in the slack" sat on the slack bus: they now take the
  mismatch, within their limits (#336).
- [FIXED] a branch opened at both ends then closed at one stayed out of the solver: a line or
  transformer with ``set_synch_status_both_side(False)``, an HVDC line always. It is now on while
  one end is; an HVDC line then drops its angle droop, as when one station is opened (#337).
- [FIXED] ``NROuterDist_*``: a unit a resumed solve kept parked at a bound, with nothing left to share, could be
  reported at the opposite one (``parked_units``, ``res_slack_status``) and released by the next resume.
- [FIXED] ``OuterRowResult.hvdc_regime`` listed a line released back to its own regime, which the grid gives.
- [FIXED] resuming, a loop that sat out the solve resumed from restarted from an older solve's state.
- [FIXED] a slack bus whose voltage only an hvdc converter station holds kept a free voltage: the
  station's set-point now applies, as on any other bus. A generator there regulating another bus is
  therefore refused, as on any other bus.
- [FIXED] ``GridDelta``: an SVC's standby thresholds go with its standby flag. With the flag changing and a
  threshold switched off, ``apply`` raised once the grid was partly written.
- [FIXED] a unit the slack redistribution stops at 0 MW (it never crosses it) stays held there: a set-point write
  or a reconnection at 0 MW no longer puts it back in the Newton's share.
- [FIXED] FDPF and Gauss-Seidel solve the voltage magnitude of a reference bus nothing regulates, instead of
  holding it at its initial value.
- [FIXED] a batch row cutting off every unit that can join is solved, reporting ``ActivePowerUnbalanced`` as a
  one-off solve does, instead of being ``NOT_SIMULATED``.
- [FIXED] the ``DistributedSlack`` outer loop (``NROuter_*``, ``NROuterDist_*``) shares on the loads and static
  generators that can join, as ``NR_*`` does (slack refactor, step 3b).
- [FIXED] ``init_from_pandapower``: a static generator's NaN ``min_p_mw`` / ``max_p_mw`` is no bound, not 0 MW,
  which held it at 0 MW in the slack pre-pass and the ``DistributedSlack`` loop.
- [FIXED] ``NROuterDist_*`` without a ``DistributedSlack`` loop reported a unit held at a bound (a generator, and
  now a load or a static generator) as ``NO_SHARE``, not at that bound as ``NR_*`` does.
- [FIXED] batch ``get_gen_results``: a generator sharing its bus with a load or static generator the row takes out
  of the slack (tripped, or saturated by the pre-pass) published only part of the slack it absorbed.
- [FIXED] ``GridPowerFlow``: a forward wrote ``load_p`` / ``sgen_p`` with setters that now release a held unit,
  so a forward depended on the previous one. Added ``LSGrid.change_p_load_keep_slack`` / ``change_p_sgen_keep_slack``.
- [FIXED] ``NROuterDist_*`` adjoint: a load or static generator the ``DistributedSlack`` loop parks at a bound kept
  a ``load_p`` / ``sgen_p`` gradient. Added ``load_p_indirect_grad`` / ``sgen_p_indirect_grad``.
- [FIXED] ``examples/dist_slack_algorithm``: a bus of the slack the voltage-control plan has PQ (a load joining) was
  solved as PV.
- [FIXED] multi-threaded ``InjectionSweep``: a worker whose algorithm could not be built (a plugin's
  factory throwing) terminated the process; the batch throws instead, as ``ContingencyAnalysis`` does.
- [FIXED] matpower loader: an ``mpc.dcline`` or ``mpc.storage`` table whose rows differ in length is
  refused with an error naming it, not numpy's.
- [ADDED] ``ContingencyAnalysis``: post-contingency remedial actions ("strategies", pypowsybl's operator
  strategies): ``set_remedial_actions``, ``add_strategy``, ``strategy_condition``; results in
  ``run().operator_strategy_results`` and ``get_strategy_flows``. One extra batch, warm started.
- [ADDED] ``ScenarioSweepCPP.set_row_seeds``: per-row starting voltages and outer-loop resume point.
- [ADDED] where a solve left each voltage source and slack unit: ``res_voltage_control_status``,
  ``res_slack_status``, ``res_standby_status`` (SVC), the reactive limits in force
  (``res_min_q_mvar`` / ``res_max_q_mvar``) and an hvdc line's ``res_status_droop``, with vector
  getters on the containers (``lightsim2grid.elements``).
- [ADDED] after an ``NROuter_*`` solve, these statuses say what the outer loops did: the units held at a
  reactive limit, the units the slack was shared on or parked at a bound, the standby SVCs switched on.
- [ADDED] ``OuterRowResult``: the status of each unit and SVC a batch row's outer loops acted on
  (``gen_voltage_control_status``, ...).
- [ADDED] generators, storage units, loads and static generators: ``can_join_slack``, ``slack_weight`` and
  ``slack_status`` (held at an active limit), with their ``LSGrid.set_*`` setters (slack refactor, step 2a).
- [ADDED] ``LSGrid.set_angle_ref_bus`` / ``get_angle_ref_bus``: the angle reference is a bus, kept while it is
  connected, else chosen by a rule (``choose_angle_ref_bus``). Saved with the grid.
- [ADDED] ``LSGrid.get_active_power_balancing`` / ``get_active_power_mismatch``. A mismatch above
  ``set_max_active_power_mismatch_mw`` (0 MW by default) gives ``ErrorType.ActivePowerUnbalanced``.
- [ADDED] batch algorithms: ``get_active_power_balancing`` / ``get_active_power_mismatch`` per row and
  ``max_active_power_mismatch_mw``. A row above it reports ``ActivePowerUnbalanced`` (slack refactor, step 3a).
- [ADDED] ``LimitViolationType.ACTIVE_POWER_UNBALANCED`` (PHYSICAL): the mismatch of a solve or a row that
  reports ``ActivePowerUnbalanced``.
- [ADDED] ``ScenarioSweep``: a row may move or reactivate a unit that can join the slack (a generator, a load,
  a storage unit). It takes its share on the bus the row gives it.
- [ADDED] ``LSGrid.prebalance_active_power``: the batches' ``redistribute_slack`` pre-pass as one function, now
  on loads and static generators too. A load stops at 0 MW. It replaces ``redistribute_active_power``.
- [ADDED] ``ViolationElementType.LOAD`` / ``SGEN``; the outer-loop row results and resume points list the loads'
  and static generators' moved targets and slack statuses.
- [ADDED] ``LSGrid.adopt_angle_ref_bus``: the angle reference as the rule's choice, what the loaders set.
- [ADDED] docs: ``slack.rst``, the slack model (the angle reference, the active power balancing, what each
  algorithm does with them).
- [ADDED] ``LSGrid.sensitivities_JT``: the derivatives of many outputs with respect to every
  generator's target P and voltage set-point, in one call.
- [ADDED] matpower loader: reads the ``mpc.storage`` table PowerModels.jl adds to the format, so a
  ``grid.m`` / ``grid.mat`` environment can have storage units.
- [IMPROVED] a resumed solve's outer loops restart from each unit's status, not each bus's.
  ``OuterResumePoint`` exposes them.
- [IMPROVED] ``NR_*`` with a distributed slack: the slack buses other than the reference are ordinary
  buses taking a share by weight, as the participants of ``NROuterDist_*`` (slack refactor, step 1).
- [IMPROVED] a converged solve reads its per-bus mismatch, sharing buses and outer-loop end state once, shared by
  the active power balance and the published results, instead of once for each.
- [IMPROVED] ``LSGrid.solve_JT`` reuses the forward solve's symbolic analysis, and keeps its one
  refactorization for the next calls until the next powerflow (unless the linear solver has no
  transposed solve). With KLU it re-pivots when the forward's pivots collapsed at the solution.
- [IMPROVED] ``LSGrid.gen_v_indirect_grad`` and the other adjoint reads work out what does not depend on
  lambda once per powerflow, and read lambda without copying it.
- [IMPROVED] (C++) KLU with static pivots solves a block of transposed systems on its own factors in
  chunks of right-hand sides, each factor entry read once per chunk.
- [IMPROVED] multi-threaded batches hand their rows to the threads from a shared queue instead of
  contiguous ranges: a thread drawing expensive rows no longer holds the others back. The results stay
  equivalent but are no longer bit-identical between two calls with the same ``nb_thread``.
- [IMPROVED] the batches no longer zero their result matrix on the calling thread before solving:
  each thread zeroes the rows it takes.


[1.3.2] 2026-12-03
--------------------
- [BREAKING] (C++ / plugins) ``OuterControls::take_pending_vm`` takes a third vector, the buses to
  reach their magnitude within the first step (``NRSystem::set_vm_lift_at``).
- [BREAKING] batch algorithms and ``LSGrid.get_violations``: a solve that ran and failed is no longer always
  ``DIVERGENCE``; new ``UNREALISTIC_STATE`` (with the offending buses), ``OUTER_LOOP_FAILED`` and
  ``SOLVER_FAILED`` violation types. Code filtering on ``DIVERGENCE`` should check them too (#314).
- [FIXED] pypowsybl: a shunt section whose conductance is unset (NaN) put a NaN active power in the
  section table; it is 0, as in OpenLoadFlow.
- [FIXED] a DC algorithm selected by name only (a plugin, or a built-in with no ``AlgorithmType``
  value) was refused by the DC contingency analysis, ``get_ptdf`` and ``get_lodf``.
- [FIXED] batches with outer loops: a row tripping a transformer of a voltage-control group left it in
  the group's ratio mean, so the others took uneven ratios. It now leaves the mean, as in OpenLoadFlow.
- [FIXED] example plugin ``NROuterRebuild_*``: a rebuild keeps the continuous ratio, shift and susceptance
  of the controls that stay on, as OpenLoadFlow does, instead of restarting them from their taps.
- [FIXED] ``NROuterDist_*`` batches seeded from the "n" solve: a row whose imbalance was below the slack
  threshold put the units parked at a limit back in the share, which could cycle until the outer-iteration cap.
- [FIXED] ``NROuter_*``: a bus switched back to PV now reaches its set-point within the next Newton's
  first step, as in OpenLoadFlow, instead of being reset to it by value; next to a nearly zero
  impedance branch, the reset could send the Newton to a low-voltage solution.
- [FIXED] ``set_gen_reactive_key`` on a generator that does not regulate was not seen by a kept
  grid: such a unit on a controller bus counts in that bus' reactive share too.
- [FIXED] pypowsybl 1.17: the converter crashed on a ratio tap changer with no regulating terminal
  (``terminal not found for per unit V``), and could have dropped every ratio tap changer silently.
- [FIXED] pypowsybl 1.17: an SVC's slope is read from the SVC table's new ``slope`` column; it was
  silently dropped once the ``voltagePerReactivePowerControl`` extension was removed.
- [FIXED] pypowsybl 1.17: a battery's voltage regulation is read from (and baked into) the battery
  table's ``regulating`` / ``regulation_value`` columns; it was silently lost with the
  ``voltageRegulation`` extension.
- [FIXED] pypowsybl 1.17: ``bake_outer_loops(bake_remote_voltage_control=True)`` kept the remote
  target voltage instead of the solved terminal one.
- [FIXED] pandapower converter: out of service generators were reconnected when a generator was
  appended for the ``ext_grid`` (#239).
- [FIXED] ``LSGrid.set_shunt_sections`` forwards ``min_section_count`` (default 0), as ``ShuntContainer``
  already took it, and ``ShuntInfo.min_section_count`` exposes it (#270).
- [FIXED] ``init_from_pandapower``: a pandapower grid whose ``sgen`` limit columns (``min_p_mw``, ``max_p_mw``,
  ``min_q_mvar``, ``max_q_mvar``) have ``object`` dtype, as the SimBench grids do, raised a ``TypeError``
  from ``np.isfinite``. The columns are read as float, as the generator converter already does.
- [FIXED] ``ScenarioSweep`` under outer loops with ``init_from_n_powerflow``: a row giving slack weights
  of its own kept the "n" solve's voltage magnitude at the buses it froze, and could converge there
  instead of at the set-point (#316).
- [FIXED] ``ScenarioSweep``: a row slack weight below the solve's threshold (``_tol_equal_float``), which
  the solve ignores, still made the active-power check treat the unit as sharing the slack (#317).
- [FIXED] ``ScenarioSweep`` under outer loops: a row weighting a unit it disconnects made ``compute()``
  refuse the whole batch, and stopped that row resuming the "n" solve's loops; the weight is ignored (#318).
- [FIXED] ``compare_network_input``: a difference on the static generators was dropped when the
  generators had none, and an empty entry added when they had some.
- [FIXED] ``compare_network_input`` compares the bus, status and substation of loads, generators,
  static generators, storage units, shunts and SVCs: an element moved or disconnected went unreported.
- [FIXED] ``compare_network_input``: a value left unset (NaN) in one grid and set in the other was
  reported as equal.
- [FIXED] ``compare_network_input`` compares the bus a disconnected element (or branch end) is
  reconnected on, which its ``bus_id`` does not show.
- [FIXED] a set-point setter ignored a change from or to NaN.
- [FIXED] ``change_bus1_dcline`` / ``change_bus2_dcline`` could not be called from Python (bound to the wrong overload).
- [FIXED] ``deactivate_powerline_side1`` / ``reactivate_*_side2`` (lines, transformers, HVDC lines) changed one end
  alone: the other end now follows with ``synch_status_both_side``, as documented, and the global status follows the ends.
- [FIXED] resuming outer loops from another solve: a target changed on the grid since was overwritten by
  the one the loops had moved it to, and a changed solver labelling misread its voltages (#295).
- [FIXED] ``change_algorithm`` to the ``NROuter_*`` algorithm in place reset it, dropping
  ``resume_outer_state`` and what its loops carried (#295).
- [FIXED] ``batch_unsupported_fallback`` tripped the whole branch for a one-end contingency, and put a half-open
  branch back whole after a row (C++: ``LSGrid::deactivate_powerline_side1_alone`` and the like).
- [FIXED] ``GridDelta.filtered`` / ``select`` / ``drop``: a slack weight kept without its flag, or the reverse, made
  ``apply`` raise halfway; an element's slack weights now follow its ``is_slack``.
- [FIXED] ``reactivate_gen`` / ``reactivate_svc`` reconnected a voltage regulator left with no regulated bus
  (``-1``), which only the next powerflow reported: refused, naming the setter to call.
- [FIXED] ``GridDelta.apply``: a tap position, a section count or a mode out of range (a delta read from a
  file) is refused before anything is written, not halfway.
- [FIXED] ``GridDelta.filtered``: a status or a busbar section stored dense (a delta read from a file) lost the
  status / busbar coupling, or was dropped whole.
- [FIXED] ``compare_network_input(what="setpoints")`` said nothing of two grids with different numbers of buses:
  reported under ``buses``.
- [FIXED] ``ScenarioSweep`` with an ``NROuter_*`` algorithm: a generator a topological action moves or
  reactivates on a bus that is PQ in the base grid left that bus unregulated (Q = 0).
- [FIXED] ``ContingencyAnalysis`` / ``ScenarioSweep``: a ``compute()`` reusing the base case read the
  ``get_violations_n`` of the last row of the previous one.
- [FIXED] ``ContingencyAnalysis`` / ``ScenarioSweep``: ``get_violations_n`` read the current of a transformer
  the outer loops moved at the grid's taps, not at the ones the base case settled on.
- [ADDED] ``ScenarioSweep.set_line_parameters`` / ``set_trafo_parameters``: per-row r, x, h (and a
  transformer's ratio and shift), keeping the batch's single symbolic analysis.
- [ADDED] ``ScenarioSweep.set_gen_slack_weights`` / ``set_storage_slack_weights``: per-row
  distributed-slack weights, on the buses the grid's slack already covers, ``redistribute_slack``
  and the outer loops (``DistributedSlack``) included.
- [ADDED] doc page ``docs/add_linear_solver.rst``: how to add a linear solver (C or C++ API), as a
  plugin or in a fork, with an example plugin (``examples/linear_solver_plugin``).
- [ADDED] ``LSGrid`` setters for what only ``init_*`` used to take: voltage regulation on / off and
  reactive limits (generators, storage units, converter stations), SVC mode, setpoints, slope and
  susceptance range, converter station Q setpoint, loss and power factors, hvdc IIDM setpoint
  (``set_hvdc_active_power_setpoint``), dc line r / nominal voltage and angle-droop parameters. A kept
  grid can be updated in place instead of rebuilt (#299).
- [ADDED] ``update_one_powerline_parameters`` / ``update_one_trafo_parameters_full``: one branch's
  r, x and shunt admittances, without re-sending the whole vectors (#299).
- [ADDED] (C++) ``BranchControl::set_shift`` / ``set_ratio`` and ``ShuntControl::set_b``.
- [ADDED] ``init_from_pypowsybl(olf_parameters=...)`` also maps OpenLoadFlow's Newton step scaling
  (``stateVectorScalingMode`` and its parameters, OpenLoadFlow's default when unset) onto the AC
  algorithm; ``olf_step_scaling`` / ``set_olf_algo_config`` (and ``LightSimBackend.set_olf_algo_config``)
  re-apply it after ``change_algorithm`` (#315).
- [ADDED] ``get_row_errors()`` on the batch classes: the ``ErrorType`` of each row's solve (#314).
- [ADDED] ``OuterLoopStats.unrealistic_voltages`` / ``OuterRowResult.unrealistic_voltages``: the buses the
  realistic-voltage check rejected (#314).
- [ADDED] ``get_ref_slack_bus`` / ``get_row_ref_slack_bus`` on the batch classes, ``ref_slack_bus``
  in ``ContingencyAnalysis.run``: the bus each result's angles are measured from.
- [ADDED] ``SlackRedistributionReport.ref_slack_bus`` / ``ref_slack_moved``: where
  ``consider_only_main_component`` left the angle reference.
- [ADDED] ``SvcContainer.get_bus_id``, as the other one-sided containers have; ``compare_network_input``
  uses it to compare the bus of a disconnected SVC.
- [ADDED] ``LSGrid.set_sgen_to_subid``, ``set_svc_to_subid``, ``set_dcline_to_sub1_id`` / ``set_dcline_to_sub2_id``;
  every converter now sets the substation of static generators, SVCs and HVDC lines.
- [ADDED] ``LSGrid.set_setpoint_change_tol``: the smallest change a set-point setter acts on (``1e-7`` as before;
  ``0.`` for exact copies). Saved with the grid: binary format 23, format 22 still loads.
- [ADDED] ``LSGrid.set_sgen_limits``, ``set_svc_regulated_bus``, ``reactivate_dcline_side1`` / ``side2``,
  ``get_gen_capability_curves``, and the binding of ``change_q_gen``.
- [ADDED] (C++) ``GridDelta`` (``src/core/grid_delta``): the set-points, statuses and buses two grids differ by, applied
  to the first to give the second exactly.
- [ADDED] (C++) ``GridDelta::filtered``: a delta without the fields switched off (per field, per element kind, or
  by group: ``topology``, ``status``, ``injections``, ``slack``, ``limits``).
- [ADDED] ``lightsim2grid.network.GridDelta``: ``GridDelta.from_grids(g1, g2).apply(g1)`` gives ``g2``, with per-field
  switches, ``copy=True``, name checks, ``==`` and pickle (doc page ``docs/grid_delta.rst``).
- [ADDED] ``GridDelta.save_binary`` / ``load_binary``: a delta in the binary format of the grids, its own type (``.lsd``).
- [ADDED] ``GridDelta.to_topo_action(grid)``: the topology part of a delta as a ``TopoAction``, for
  ``ScenarioSweepCPP.set_topo_actions`` and ``LightEnv``.
- [ADDED] ``GridDelta.select`` / ``drop``: part of a delta by field and by element (``elements=``, or ``substations=``
  with the grid), for counterfactual studies of topological actions. A line opened or closed as a whole is not
  split by a substation: ``cut_branches`` switches it as in the delta or leaves it as in the grid.
- [ADDED] ``GridDelta.without(other)``: the changes of a delta that another, made from the same grid, does not
  make as well (what is set together, such as an element's status and busbar, taken together).
- [ADDED] ``TrafoContainer.get_neutral_r_pu`` (and ``x``, ``h1``, ``h2``, ``ratio``), ``get_tap_table``,
  ``get_rx_correction``, ``shift_dependent_rx``: a transformer's values before its taps.
- [ADDED] ``LSGrid.get_outer_resume_point`` / ``set_outer_resume_point``: a whole-grid ``ac_pf`` resumes
  its outer loops, and the targets they moved, from an earlier solve of this grid or of a copy (#295).
- [ADDED] ``get_ref_slack_bus`` / ``get_row_ref_slack_bus`` on the Python ``TimeSerie``, ``InjectionSweep`` and
  ``ScenarioSweep``; ``get_ref_slack_bus`` on ``ContinuationSweepCPP`` / ``ContinuationPowerFlow``, and
  ``CPFResult.ref_slack_bus`` (#326).
- [ADDED] ``set_violation_increase_thresholds`` on ``ContingencyAnalysis`` / ``ScenarioSweep``: ``get_violations``
  can leave out the violations already in the base case and not made worse by a set margin (#302, #311).
- [IMPROVED] ``batch_unsupported_fallback`` also solves the contingencies that strand the batch's
  reference slack (forced or picked), on their main component with another reference.
- [IMPROVED] ``compare_network_input`` compares ``ignore_status_global`` and ``synch_status_both_side``,
  under ``grid_settings``.
- [IMPROVED] ``compare_network_input(..., what="structure" | "setpoints")``; it now also compares current limits, tap
  positions and regulation, shunt sections, SVC standby set-points, the reference slack bus and bus voltage limits;
  a transformer's structure is its neutral impedance and tap tables, its impedance at the taps is derived.
- [IMPROVED] ``LSGrid.set_gen_regulated_bus`` / ``set_svc_regulated_bus`` accept ``-1`` (no regulated bus), as a
  converter gives a disconnected element; a disconnected SVC may be in VOLTAGE mode without one.
- [IMPROVED] ``set_svc_regulated_bus`` / ``set_gen_regulated_bus`` keep the voltage-control plan when the bus
  is unchanged, or the element disconnected or not regulating.
- [IMPROVED] docs: with a distributed slack, a batch with ``handle_disconnected_grid`` or topological
  actions may pick another angle reference than ``ac_pf`` (a rotation); ``set_reference_slack_bus`` aligns them (#326).


[1.3.1] 2026-11-13
--------------------
- [BREAKING] (C++ / plugins) ``BaseAlgo`` gains ``supports_tripped_voltage_controllers``,
  ``set_may_trip_voltage_controllers``, ``set_tripped_voltage_controllers``, ``supports_tripped_hvdc_lines``
  and ``set_tripped_hvdc_lines``. Rebuild plugins.
- [BREAKING] (C++) ``OuterLoopStatus::CHECK_AGAIN``: what a loop working in steps returns for its next check.
  ``UNSTABLE`` now always means a change, settled by a re-solve that takes no Newton step.
- [BREAKING] (C++ / plugins) ``LinearSolverStats`` has a new field: plugins must be rebuilt.
- [BREAKING] (C++ / plugins) ``BaseAlgo::get_adjoint_solve_info``, and ``BaseOuterLoop::adjoint_terms``:
  plugins must be rebuilt.
- [BREAKING] batch classes: ``get_gen_v_target_bus`` / ``get_gen_v_share`` now include generators on buses a
  row may switch PQ, and ``gen_v_indirect_grad`` is weighted per row: weight the direct half by
  ``get_gen_v_share_rows``.
- [BREAKING] ``ContingencyAnalysis`` / ``ScenarioSweep``: a row tripping what the batch does not support (a
  remote-regulating generator, a shunt ``ShuntVoltageControl`` owns) is reported ``BATCH_UNSUPPORTED``, with
  ``get_batch_unsupported_reasons()``, instead of making ``compute()`` raise for the whole batch (#280).
- [FIXED] batches: tripping a generator or storage unit no longer turns PQ a bus a converter station still regulates.
- [FIXED] ``batch_unsupported_fallback``: undoing a row no longer reconnects the open end of a half-open HVDC line,
  which made the following rows diverge.
- [FIXED] batches with outer loops: a voltage-control group losing a controller to an island, its other
  controllers held at a reactive limit, no longer fails: the islanded controller is gone, the regulated bus free.
- [FIXED] ``DistributedSlack`` with ``redistribute_slack``: after sharing a contingency's lost power,
  the loop shares the rest from the row's own targets, as OpenLoadFlow: a unit the share put at a bound stays there.
- [FIXED] outer loops: a loop's change re-solved in zero Newton iterations is done, not redone on the same
  state (``DistributedSlack`` oscillated on a thinly spread move). Recorded as ``SETTLED``. Issue #264.
- [FIXED] (C++) a Jacobian rebuilt while buses are masked or pinned kept their identity rows at the
  positions of the previous pattern.
- [FIXED] gradients with ``NROuterDist_*`` and ``redistribute_slack``: a unit the share of a row's lost power
  put at a bound kept its ``gen_p`` gradient; it is held there, as one the Newton's share parks.
- [FIXED] ``LinearSolverStats`` of the ``*_NICSLU`` algorithms: the factorizations NICSLU runs in place of a
  refactorization (declined or failed) count, as fallbacks. They were counted as refactorizations.
- [FIXED] ``LSGrid``'s result and target getters (``get_gen_res``, ``get_load_target_p``, ...) returned views
  that did not keep the grid alive: read after the grid was collected, they read freed memory.
- [FIXED] the ``gen_v`` gradient of a generator whose bus a batch row keeps pinned PV was 0.
- [FIXED] ``ContingencyPropagator``: breakers right at a terminal whose other switches are breakers stay
  closed, and a node holding only breakers is walked through, as in OpenLoadFlow.
- [FIXED] ``init_from_pandapower``: a shunt draws ``q_mvar * step * (vn_bus / vn_kv) ** 2``, as in
  pandapower: ``step`` and ``vn_kv`` were ignored (#273).
- [FIXED] ``NROuter_*`` with ``resume_outer_state``: a bus ``ReactiveLimits`` freezes again starts from
  its solved magnitude, not its set-point, so re-solving a converged state no longer takes Newton
  iterations (#258).
- [FIXED] A grid built by hand with ``LSGrid.init_*`` is checked (``check_grid``) at its first
  powerflow, ``check_solution`` or batch algorithm: a bus id out of range raises instead of
  crashing or being silently ignored (#259).
- [FIXED] ``ShuntVoltageControl``: switching a regulating shunt off or on between two solves now rebuilds its
  control. The shunts of its bus silently stopped regulating.
- [FIXED] ``ShuntVoltageControl``: moving a regulating shunt to another energized bus between two solves
  now rebuilds its control, which stayed on the former bus.
- [FIXED] pandapower converter: the ``leakage_resistance_ratio_hv`` warning fired for the supported 0.5
  and never for another value (#274).
- [FIXED] pandapower converter: a missing ``tap_side`` became the low voltage side without a warning;
  the tap is now ignored, with a warning, as pandapower does (#274).
- [FIXED] pandapower converter: the "Ideal" tap changer check of the 3-winding transformers could
  not be reached (#274).
- [FIXED] pandapower 3 converter: the magnetising susceptance of a transformer subtracted ``pfe`` instead of
  ``pfe**2`` from ``(i0 . sn)**2`` (#274).
- [FIXED] pandapower 3 converter: with the tap on the low voltage side, the magnetising admittance was
  multiplied by the square of the tap ratio instead of divided by it (#274).
- [FIXED] pandapower converter: the angle of a tap with a ``tap_step_degree`` (asymmetrical or symmetrical)
  is added to the phase shift and its ratio is the modulus of the complex step, as pandapower (#274).
- [FIXED] pandapower converter: a transformer rated for other voltages than its buses (``vn_hv_kv`` /
  ``vn_lv_kv``) lost its off-nominal ratio and impedance base (#274).
- [FIXED] pandapower converter: the tap of a transformer without a ``"Ratio"`` / ``"Symmetrical"``
  ``tap_changer_type`` was applied, where pandapower ignores it (#274).
- [FIXED] pandapower converter: the ``scaling`` of the generators was not read (pandapower multiplies ``p_mw``
  by it).
- [FIXED] pandapower converter: the ``scaling`` of the storage units was not read (pandapower multiplies
  ``p_mw`` and ``q_mvar`` by it).
- [FIXED] pandapower converter: an ext_grid out of service was still made a slack; a grid with no slack left
  is refused with a clear error.
- [FIXED] pandapower converter: svc, tcsc, ssc, vsc, asymmetric static generators and DC-grid elements were
  dropped without a word; they are refused, as motors and wards already were.
- [FIXED] pandapower converter: a grid with a tap controller could not be converted with pandapower 2,
  which names the controller's transformer ``tid`` / ``trafotype``.
- [FIXED] ``GridPowerFlow``: a forward put the generators flagged "can participate in the slack" into the
  slack of its grid, and solved another system than ``ac_pf``.
- [FIXED] ``batch_unsupported_fallback``: undoing a row put the generators and storage units it tripped into
  the slack when they can participate in it, for the rows solved after it.
- [ADDED] ``ContingencyAnalysis.add_contingency`` and ``ContingencyAnalysisCPP.add_contingency``: trip static
  generators, storage units, static var compensators and HVDC lines (``sgens``, ``storages``, ``svcs``, ``hvdcs``,
  ``_ids`` in C++). ``my_contingencies`` returns their lists. Issue #281.
- [ADDED] ``ScenarioSweep``: per-row trips of static generators, storage units, static var compensators and HVDC
  lines (``set_contingency_sgens``, ``_storages``, ``_svcs``, ``_hvdcs``). Issue #281.
- [ADDED] ``ContingencyPropagator.add_contingencies`` (and ``propagate_contingencies``) read powsybl's
  contingency lists, a json file included; ``contingency_ids`` gives their ids. Grouping ignores busbar names.
- [ADDED] (C++) ``BaseAlgo::get_ordering_constraints()``: the Newton system's ordering constraints,
  read-only, so an external solver can order J as ``constrained_ordering`` does (gpusim2grid's GPU batch).
- [ADDED] ``fill_reducing_ordering`` (KLU-based NR algorithms, part of their config): start the ordering
  from minimum fill instead of AMD, for cheaper refactorizations in a batch. Off by default.
- [ADDED] ``load_algorithm_plugin`` takes a plugin's name, found by ``find_algorithm_plugin`` in
  ``LS2G_PLUGIN_PATH`` or in ``examples/*/build`` of an editable install.
- [ADDED] ``examples/build_plugins.py``: builds all the example plugins at once, on any OS.
- [ADDED] batch classes: ``get_row_linear_solver_stats``, ``get_row_J_dim`` / ``get_row_J_nnz``, and
  ``OuterRowResult.decisions_taken``: each row's linear solver work, Jacobian size and loop decisions.
- [ADDED] ``rgrowth_threshold`` of the refactor fallback (NR algorithms, part of their config) and
  ``LinearSolverStats.min_rgrowth``, the smallest pivot growth a solve accepted (KLU, KLU static pivot).
- [ADDED] example plugin ``examples/rebuild_outer_algorithm`` (``NROuterRebuild_*``): the outer loops on a
  Jacobian rebuilt and analyzed again whenever the active equations change, as OpenLoadFlow does.
- [ADDED] (C++) ``NRAlgo::request_factorize``, ``NRSystem::set_controller_q`` and ``NRSystem::masked_buses``,
  for a driver that rebuilds the Newton in the middle of a solve.
- [ADDED] gradients with the outer loops (``NROuter_*``, ``NROuterDist_*``): ``keep_jacobian`` in the batch
  classes, ``solve_JT`` and the bus maps on ``LSGrid``. The last Newton's Jacobian, the loops' decisions held.
- [ADDED] ``lightsim2grid.differentiable.GridPowerFlow``: one grid's powerflow as a pytorch operation.
- [ADDED] ``gen_p_indirect_grad``, ``get_gen_v_share_rows`` and ``get_outer_trafo_admittances`` (batch
  classes and ``LSGrid``); ``compute_flows`` of the pytorch operations uses the taps the loops settled on.
- [ADDED] ``NROuterDist_*`` algorithms: the outer loops around a Newton that shares the slack itself.
  ``DistributedSlack`` only caps the units pushed past ``min_p`` / ``max_p`` / 0 MW, out of the share.
- [ADDED] ``LightSimBackend`` keeps an outer-loop configuration over ``reset()`` / ``copy()``: ``set_outer_loops``,
  ``set_outer_loop_driver_params``, ``set_resume_outer_state``, ``set_olf_outer_loops``, and the matching
  constructor kwargs (#272).
- [ADDED] Outer loops and ``OuterLoopDriverParams`` pickle and deep-copy; ``make_outer_loop`` and
  ``BaseOuterLoop.get_params`` rebuild a loop.
- [ADDED] ``init_from_pandapower`` accepts ``tap_neutral != 0``, gives transformers their ratio tap
  changer (``tap_min`` .. ``tap_max``) and shunts their sections (``max_step``), and reads the
  regulation of pandapower's tap and shunt controllers, for the ``NROuter_*`` outer loops (#273).
- [ADDED] ``init_from_pandapower(slack_weight_can_participate=True)`` (and the backend's
  ``loader_kwargs``): generators with a ``slack_weight`` can participate in the ``DistributedSlack`` loop (#273).
- [ADDED] ``LightSimBackend`` warns when an ``NROuter_*`` algorithm's ``DistributedSlack`` loop has no
  unit off the slack bus to act on (#273).
- [ADDED] ``LSGrid.set_resume_outer_state`` / ``get_resume_outer_state``: a shortcut for the
  ``resume_outer_state`` flag of the ``NROuter_*`` AC algorithm (#258).
- [ADDED] ``DistributedSlack(run_without_participant=True)``: the loop runs, and with ``fail_on_residue``
  fails, without a unit off the slack bus, as OpenLoadFlow does. ``olf_outer_loops``, hence every grid
  ``init_from_pypowsybl`` builds, sets it (#269).
- [ADDED] ``ContingencyAnalysis.batch_unsupported_fallback``: the contingencies reported ``BATCH_UNSUPPORTED``
  are solved after the batch, one at a time, by ``ac_pf`` on a copy of the grid (#280).
- [ADDED] pandapower converter: ideal phase shifters (``tap_changer_type="Ideal"``, ``tap_phase_shifter``),
  no longer refused (#274).
- [ADDED] pandapower converter: transformers with ``parallel != 1``, no longer refused (#274).
- [ADDED] pandapower converter: grids with ``trafo_model="pi"`` (pandapower 3 data), no longer refused (#274).
- [ADDED] pandapower converter: tabular tap changers (``tap_dependency_table``): ratio, angle, ``vk`` and
  ``vkr`` at the current step from ``trafo_characteristic_table``, which was ignored (#274).
- [ADDED] pandapower converter: the second tap changer (``tap2_*`` columns), applied after the first as
  pandapower does; it was ignored (#274).
- [ADDED] pandapower 3 converter: ``leakage_resistance_ratio_hv`` / ``leakage_reactance_ratio_hv`` other than
  0.5 (a shunt admittance per side), which were replaced by 0.5 (#274).
- [ADDED] ``LSGrid.update_trafos_parameters_full``: replace the transformers' r, x and the shunt admittance
  of each side.
- [ADDED] pandapower converter: a phase tap changer (``set_trafo_phase_tap_changer``) for the taps that move the
  phase (asymmetrical, symmetrical, ideal, tabular with an angle), and a ratio one for tabular taps (#274).
- [ADDED] pandapower converter: tabular shunts (``step_dependency_table``): the power of the step from
  ``shunt_characteristic_table``, which was ignored, and its rows as sections, to move them or regulate.
- [ADDED] ``LSGrid.set_uniform_voltage_start``, off by default: the Newton-Raphson starts held buses from the
  voltage passed, as OpenLoadFlow's uniform start does. Fixes a divergence next to a very low impedance branch (#284).
  The batches inherit it, and ``LightSimBackend`` takes it (``uniform_voltage_start``), kept by ``env.reset()``.
- [ADDED] docs: "Loading a pandapower grid" (``from_pandapower.rst``), what the pandapower converter models,
  refuses, and where it differs from ``pp.runpp``.
- [ADDED] ``LSGrid.change_p_gen_keep_slack``: ``change_p_gen`` without putting the generator back into the slack.
- [IMPROVED] batches: a row can trip an HVDC line with a station regulating a voltage. ``OuterRowView`` gains
  a field: rebuild plugins.
- [IMPROVED] batches: a row can trip a voltage-mode static var compensator, which leaves its control group.
- [IMPROVED] batches (AC): a row can trip an HVDC line in AC emulation.
- [IMPROVED] batches: a row can trip a generator of a voltage-control group (remote regulation included).
  Reported ``BATCH_UNSUPPORTED`` only when every controller of a group regulating a slack bus goes.
- [IMPROVED] (C++) masked and PV-pinned buses: their Jacobian positions are found again only when a set
  changes, and only on its rows: batches with outer loops spend noticeably less time outside the solver.
- [IMPROVED] (C++) outer loops: ``TransformerVoltageControl`` and ``DistributedSlack`` work out their groups /
  participants once per solve instead of at every call. ``OuterSolveCache`` gains a field: rebuild plugins.
- [IMPROVED] ``constrained_ordering``: a voltage-control group of several controllers keeps its Q
  columns in the controllers' order: holding one at a reactive limit forces a fresh factorization
  far less often.
- [IMPROVED] pandapower converter: warns when a load has a voltage dependent part (``const_z_*`` /
  ``const_i_*``), which is not modeled (the load draws a constant power).


[1.3.0] 2026-11-03
--------------------
- [BREAKING] The ``*_solver`` getters of ``LSGrid`` and an algorithm's ``get_V`` / ``get_Va`` /
  ``get_Vm`` return copies (``get_Ybus_solver`` as before 1.2.0): later powerflows rebuild what
  they viewed.
- [BREAKING] ``compute_pf`` / ``solve`` of the algorithms (*eg* ``NR_KLU().solve(...)``) take
  named arguments, and their tolerance is ``tol_pu``: in per unit, unlike the ``tol`` (in MVA)
  of ``LSGrid.ac_pf`` and the batch algorithms.
- [BREAKING] ``get_physical_violations`` (grid and batches) reports a bus out of its reactive range, and a
  remote controller at an unrealistic voltage, with ``ReactiveLimits``' own test (OpenLoadFlow's tolerance,
  limits at the target P, robust mode by the loop's parameters).
- [BREAKING] (C++ / plugins) ``BaseAlgo`` gains the outer-loop virtuals: ``supports_outer_loops()``,
  ``set_outer_loops()``, ``get_outer_loop_stats()``, the ``get_outer_*`` readbacks, ``set_outer_row_view()``,
  ``get_outer_resume_point()`` and ``get_outer_control_layout()``: plugins must be rebuilt.
- [BREAKING] New ``ViolationCategory.CONTROL``: a control the solution does not apply rather than a
  physical limit. The PQ -> PV release, standby SVC, hvdc droop release and slack mismatch move there.
- [BREAKING] The hvdc droop limits and the standby SVCs of ``get_physical_violations`` /
  ``compute_physical_violations`` come from the grid's outer loops, and a saturated line reversed
  beyond its other limit is ``HIGH_P`` on that side, as in OpenLoadFlow.
- [BREAKING] ``BINARY_FORMAT_VERSION`` 18 -> 22: the transformers serialize their tap changers,
  the shunts their sections, the SVCs their standby set-points and ``b0`` (and see the
  ``save_binary`` fix above). Files of format 18 no longer load.
- [BREAKING] ``LSGrid.set_remote_voltage_control_vm_range`` is removed, and ``init_from_pypowsybl``'s
  ``remote_voltage_control_vm_range`` deprecated (ignored, with a warning): a remote controller at an
  unrealistic voltage is checked against ``ReactiveLimits``' own realistic range.
- [FIXED] The result arrays of the batch classes read freed memory after the next ``compute`` or ``clear``.
  They are now read-only snapshots that co-own their buffer, still without a copy.
- [FIXED] ``pandapower_compat.dcpf`` always raised: it sized the slack weights per slack bus,
  and called the AC entry point. It now calls the new ``compute_pf_dc`` of the DC solvers.
- [FIXED] Loading a pickle or binary file whose tap changer or shunt section tables are inconsistent
  raises instead of crashing; ``check_grid`` checks the bus they regulate.
- [FIXED] ``get_violations`` after a transformer's tap table was shortened raises instead of reading
  past it.
- [FIXED] ``get_violations`` / ``get_physical_violations`` after ``init_trafo`` replaced the transformers
  of an ``NROuter_*`` solve raise instead of reading their freed tap tables.
- [FIXED] The arrays of ``LSGrid``'s result getters (``get_gen_res``...) and of the hvdc lines'
  ``get_bus_id_side_1`` / ``_2`` keep the grid alive: once the grid was gone, they read freed memory.
- [FIXED] A diverged powerflow resets the element results to NaN in place; it freed the buffers
  the result arrays read.
- [FIXED] ``set_config`` of the ``NR*`` algorithms: a config refused for one value no longer leaves
  the values checked before it applied.
- [FIXED] ``ContingencyAnalysis``: a contingency naming its lines out of order or twice
  (``add_single_contingency(7, 3)``) made ``run()`` and ``get_flows()`` raise ``KeyError``.
- [FIXED] ``ContingencyPropagator``: a branch alone behind an opened breaker, but not right behind it, stays
  in service, as in OpenLoadFlow. ``ContingencyPropagator.dead_ends`` gives them.
- [FIXED] ``BatchCPUPowerFlow``: a generator a row disconnects no longer gets a ``gen_p`` gradient in that row.
- [FIXED] ``ContingencyAnalysis.get_flows`` after ``run`` raised (the flows were never computed).
- [FIXED] ``ContingencyAnalysis`` with a remote voltage regulator: connected rows failed after one
  iteration. A KLU refactorization with a zero or collapsed pivot now re-pivots (no new ``analyze``).
- [FIXED] ``ContinuationSweep``: the correctors read ``tol`` in per unit, not in MVA like the base
  case: they accepted points ``sn_mva`` times less converged than asked.
- [FIXED] documentation: the ``tol`` of ``LightSimBackend``, ``LSGrid.ac_pf`` and the batch
  algorithms is in MVA (divided by ``sn_mva`` internally), and a solver plugin receives it in
  per unit; neither was stated.
- [FIXED] the wheel and the sdist ship the licenses of the bundled SuiteSparse and Eigen code.
- [FIXED] ``save_binary`` / pickle dropped grid settings the outer loops read (capability curves,
  OpenLoadFlow's reactive data, the reference slack bus, a few flags): a grid read back solved to
  another state. Binary format 22.
- [FIXED] ``init_from_pypowsybl``: a battery with a capability curve was left without reactive limits (the
  curve at target P was not read); with ``olf_rules`` the curve is extrapolated as OpenLoadFlow's.
- [FIXED] ``consider_only_main_component`` keeps the largest component, as OpenLoadFlow, not the slack's;
  one that lost every slack unit gets one on its highest-voltage, most connected producing bus.
- [FIXED] (C++) ``LSGrid::generator_results`` refuses a ``storage_no_slack_share`` mask of the wrong size.
- [FIXED] ``assign_slack_to_most_connected`` counted the loads' consumption as production, and left out
  the storage units, which can hold the slack.
- [FIXED] ``init_from_pypowsybl`` failed with "output array is read-only" under pandas' copy-on-write
  (pandas 3): ratio tap changers, hvdc and battery reactive limits.
- [FIXED] ``init_from_pypowsybl``: a ratio tap step's r, x, g and b corrections, and a phase step's g and b,
  were ignored.
- [FIXED] With the refactor fallback on (``NROuter_*``, ``NRRefactorRetry_*``, the batch algorithms),
  a KLU refactorization with too small a pivot growth is factorized again, as OpenLoadFlow does.
- [FIXED] ``bake_outer_loops``: a generator is "not started" below 0.01 MW, not 1e-4 MW
  (OpenLoadFlow compares per-unit values), and a condenser or fictitious one never is.
- [FIXED] the default distributed slack of ``init_from_pypowsybl`` follows OpenLoadFlow's
  participation rule for generators as for batteries: a negative target takes part, a
  target outside the unit's range or an implausible ``max_p`` does not.
- [FIXED] documentation: the Sphinx build has no warning left; a pull request into ``master``
  now fails if it has one (see ``RELEASE.md``).
- [FIXED] building with a recent CKTSO (20261027): its libraries moved to ``rocky8_x64_gcc850`` /
  ``win7_x64``, so CKTSO was silently disabled. The older folders are still found.
- [ADDED] ``compute_pf_dc`` on the python solvers: the DC powerflow entry point, with its inputs checked.
- [ADDED] light environment: a NaN or infinite thermal limit leaves that side of the line out of
  ``rho``. The benchmark limits the origin side only, like grid2op, so both play the same episodes.
- [ADDED] An ``_internal`` twin of each, and of ``get_J_solver`` / ``get_J``: the view, without the
  copy. At the caller's risk: misused, it can corrupt memory (``docs/security.rst``).
- [ADDED] ``ContingencyAnalysis.add_contingency(branch_ids_side1=, branch_ids_side2=)``: a branch opened at one
  end only keeps its charging from the other, as OpenLoadFlow. ``ContingencyPropagator.opened_sides`` gives them.
- [ADDED] ``redistribute_slack`` with outer loops (``NROuter_*``): the ``DistributedSlack`` loop shares
  what a contingency loses before its first solve, as OpenLoadFlow's security analysis does.
- [ADDED] contingencies tripping shunts, loads and generators: ``add_contingency`` /
  ``add_contingency_shunt`` / ``_load`` / ``_gen`` (``ContingencyAnalysis``), ``set_contingency_shunts`` /
  ``set_contingency_loads`` (``ScenarioSweep``), ``shunt_status`` / ``load_status`` (``BatchCPUPowerFlow``).
- [ADDED] ``ContingencyPropagator`` (pypowsybl): adds to each contingency the equipment powsybl
  trips with it on a node-breaker topology (up to the breakers), and groups the ones ending in the
  same tripped set. ``propagate_contingencies`` / ``group_equivalent_contingencies`` as shortcuts.
- [ADDED] (C++ / plugins) the wheel ships the KLU headers (``include/suitesparse/``, on
  ``lightsim2grid::core``'s include path): plugins no longer need a SuiteSparse checkout.
- [ADDED] ``get_algo().get_outer_control_layout()``: the J rows / columns of the phase shifters, ratio
  groups and shunt controllers, for solvers that pose the same system (gpusim2grid).
- [ADDED] ``NR_KLUStaticPivot``, ``NRSing_KLUStaticPivot``, ``NROuter_KLUStaticPivot``: KLU with a
  static-pivot refactorization (Gilbert & Peierls 1988, https://doi.org/10.1137/0909058; KLU,
  Davis & Palamadai Natarajan 2010, https://doi.org/10.1145/1824801.1824814). Opt-in. Rows the
  outer loops switch by value are ordered after the Vm columns that keep their pivot valid.
- [ADDED] ``constrained_ordering`` (``NR*_KLU``, off by default): the same ordering for KLU, which
  then keeps its pivots when the outer loops switch rows. Fifth Newton ``int_params`` entry, before
  ``resume_outer_state``.
- [ADDED] The batch classes run the outer loops: with an ``NROuter_*`` algorithm each row is solved with
  the grid's loops, as a single solve of the row's grid, still with one symbolic analysis per thread.
  ``get_outer_results()`` tells what they did per row. A TimeSeries row resumes from the previous
  row's loops (frozen buses, held controllers, switched SVCs, hvdc regimes, taps, sections).
- [ADDED] ``resume_outer_state`` (``NROuter_*``): a solve starts its loops from where the last one
  left them, for a sequence of solves of a time series.
- [ADDED] With ``init_from_n_powerflow``, a row of ``ContingencyAnalysis``, ``InjectionSweep`` and
  ``ScenarioSweep`` starts its outer loops from where the "n" solve's ended, not from the grid: fewer
  outer iterations.
- [ADDED] ``OuterRowResult.converged``: whether the row converged, which ``status`` (the loops' own) does not tell.
- [ADDED] ``init_from_pypowsybl`` gives the grid the outer loops and driver parameters of the installed
  OpenLoadFlow (or of ``olf_parameters``), read by ``olf_outer_loops``; elsewhere OpenLoadFlow's own defaults.
- [ADDED] ``LSGrid.set_outer_loop_driver_params``: the driver's parameters are the grid's; its loops and
  driver parameters survive a copy, a pickle and ``save_binary``.
- [ADDED] ``OuterLoopStats.decisions``: every decision of the outer loops, with the values it compared.
- [ADDED] With ``olf_rules``, a line or transformer with both ends on the same bus is disconnected,
  as OpenLoadFlow discards it (a phase shifter there carried a flow around itself).
- [ADDED] ``NROuter_*`` algorithms: a single-slack Newton-Raphson run inside OpenLoadFlow's
  outer-loop driver (``LSGrid.add_outer_loop``), one symbolic analysis per solve.
- [ADDED] ``ErrorType.OuterLoopFailed`` and ``ErrorType.UnrealisticState``.
- [ADDED] ``DistributedSlack`` outer loop (``lightsim2grid.algorithm``): OpenLoadFlow's,
  sharing the slack bus' mismatch on the units flagged "can participate", within their limits.
  The units' new P is in the results only, their targets are not modified.
- [ADDED] ``HvdcAcEmulationLimits`` outer loop: OpenLoadFlow's, saturating an AC-emulation hvdc
  line at the limit its droop flow exceeds and releasing it. In the results only.
- [ADDED] ``ShuntVoltageControl`` outer loop (OpenLoadFlow's WITH_GENERATOR_VOLTAGE_CONTROL; not in the
  default list): a bus' regulating shunts solved for their susceptance, then rounded to sections.
- [ADDED] ``LimitViolationType.SHUNT_VOLTAGE_CONTROL``, ``ShuntInfo.res_section_count``.
- [ADDED] ``TransformerVoltageControl`` outer loop (OpenLoadFlow's AFTER_GENERATOR_VOLTAGE_CONTROL; not in
  the default list): ratios solved, then rounded to a tap, low voltage generators frozen meanwhile.
- [ADDED] ``LimitViolationType.TRANSFORMER_VOLTAGE_DEADBAND``, ``TrafoInfo.res_ratio_tap_position``.
- [ADDED] ``PhaseControl`` outer loop (OpenLoadFlow's, continuous then rounded; not in the default list):
  active power phase shifters solved for their shift, current limiters moved tap by tap.
- [ADDED] ``LimitViolationType.PHASE_CONTROL_P`` / ``PHASE_LIMITER_CURRENT`` (``ViolationCategory.CONTROL``),
  ``TrafoInfo.res_phase_tap_position``.
- [ADDED] Tap changers on transformers (``LSGrid.set_trafo_ratio_tap_changer`` / ``..._phase_...``,
  ``change_trafo_ratio_tap``): the pi model at the taps, as OpenLoadFlow's, read by ``init_from_pypowsybl``.
- [ADDED] Shunt sections (``LSGrid.set_shunt_sections``, ``change_shunt_section_count``) and their voltage
  regulation, read by ``init_from_pypowsybl``.
- [ADDED] ``VoltageMonitoring`` outer loop: OpenLoadFlow's, switching an idle standby SVC on at its
  automaton's set-point when the voltage it monitors leaves the thresholds.
- [ADDED] ``ReactiveLimits`` outer loop: OpenLoadFlow's, freezing a bus PQ at its units' reactive
  limit and releasing it, remote voltage control, the robust mode and switched-on monitors included.
- [ADDED] ``LSGrid.set_gen_capability_curves`` / ``gen_limits_at``: reactive limits that follow the
  target P ``DistributedSlack`` moved, in ``ReactiveLimits`` and the results.
- [ADDED] ``LSGrid.set_gen_raw_target_q``: a non-regulating unit's target Q follows its limits at the
  target P ``DistributedSlack`` moved (OpenLoadFlow's ``forceTargetQInReactiveLimits``).
- [ADDED] With ``set_reactive_dispatch_olf``, VSC stations share a bus by their widest reactive range
  over their curve, as generators (``set_station_reactive_range_max``).
- [ADDED] ``LSGrid.set_reactive_dispatch_olf``: a bus' reactive power split between its units as
  OpenLoadFlow does (results only; on with ``init_from_pypowsybl(olf_rules=...)``).
- [ADDED] With ``olf_rules``, reactive limits are OpenLoadFlow's: a generator's capability curve
  extrapolated at its target P (crossed limits are their mean, no float32 rounding), a VSC station's
  read at the power it injects once the hvdc losses are counted.
- [ADDED] ``LSGrid.set_svc_standby`` takes the automaton's set-points, ``LSGrid.set_svc_b0`` its fixed
  susceptance, a shunt carried by the SVC as in OpenLoadFlow.
- [ADDED] ``LimitViolationType.SLACK_MISMATCH``: a single slack absorbing more than the
  ``DistributedSlack`` loop's threshold, on a grid with units off the slack bus flagged to share it.
- [ADDED] ``LSGrid.set_dc_distribute_slack_on_can_participate`` (off by default): ``dc_pf``
  shares the imbalance on the units flagged "can participate" (in their results), as
  OpenLoadFlow's DC start does.
- [ADDED] ``init_from_pypowsybl(olf_rules=True)``: OpenLoadFlow's loading rules (which
  generators may regulate a voltage, target Q clamped into the limits, who shares the slack
  and within what range), shared with ``bake_outer_loops``.
- [ADDED] ``init_from_pypowsybl(olf_rules=...)``: OpenLoadFlow's voltage-control rules for SVCs,
  VSC stations and batteries too, all units of a bus judged together (``_olf_rules.voltage_controllers``).
- [ADDED] With ``olf_rules``, a standby SVC is an idle voltage monitor (``svc_voltage_monitoring``,
  on by default as in OpenLoadFlow), and an SVC's slope is ignored as OpenLoadFlow does by default.
- [ADDED] ``LSGrid.get_algo_name()``: the registry name of the AC algorithm, which also names the
  algorithms without an ``AlgorithmType`` value (``get_algo_type`` reads ``Custom`` for them).
- [IMPROVED] ``TimeSerie``, ``ScenarioSweep`` and ``ContingencyAnalysis`` no longer copy the voltages
  and the active power flows they return; those arrays are now read-only.
- [IMPROVED] light environment: ``LightEnv.assign_time_series`` takes keywords, ``None`` keeping a
  quantity unchanged (eg ``gen_v`` for an environment without ``prod_v``, which crashed the benchmark).
- [IMPROVED] the macOS wheels target macOS 11.0: the Intel ones (macOS 15 before) and the Apple
  Silicon ones (macOS 14 before) now install on macOS 11 and later.

[1.2.0] 2026-10-12
--------------------
- [BREAKING] (C++ / plugins) ``BaseAlgo`` gains the virtual ``distributes_slack()`` (false unless
  overridden, which ``redistribute_slack`` requires) and ``set_voltage_control_v_set`` takes an
  ``Eigen::Ref``: plugins must be rebuilt, and update their overrides.
- [FIXED] ``ScenarioSweep.set_contingency_gens``: masking every generator of a bus a
  voltage-regulating storage unit also holds turned that bus PQ.
- [FIXED] ``ScenarioSweep.modify_gen_v``: a generator a row disconnects no longer has to agree
  with the set-point of the generators left on its bus.
- [ADDED] a documentation page for the light environment (``docs/light_env.rst``) and a
  benchmark against grid2op (``benchmarks/light_env.py``).
- [FIXED] light environment: the ``Protections`` setters accept float32 and read-only arrays.
- [ADDED] ``ScenarioSweep.set_topo_actions``: one topological action per row (disconnections,
  reconnections, a bus split or merged), still on one symbolic analysis. Refusals under [TODO].
- [ADDED] light environment: ``LightEnv.init_actions`` registers checked topological actions,
  which ``step(act_id)`` plays with grid2op-like cooldowns.
- [FIXED] light environment: the protections looped for ever after an overflow disconnection,
  and never reset the overflow counter of a line back in its limits.
- [ADDED] light environment: ``LightEnvObservation``, read-only views on the env's state with no
  copy, returned by ``reset`` / ``step``.
- [ADDED] light environment: ``LightEnv`` can be copied cheaply (``copy`` / ``deepcopy``), and
  moved in C++.
- [FIXED] light environment: the reward and ``info["survival_time"]`` were integer divisions.
- [BREAKING] ``BINARY_FORMAT_VERSION`` 11 -> 18: ``SvcContainer`` serializes the standby automaton
  and the ``can_be_pv`` flag of each SVC, the generators and storage units their "can participate
  in the slack" weight and overshoot, the converter stations their ``can_be_pv`` flag, the hvdc
  lines their AC-emulation frozen flag, the grid its remote voltage control range. Files of
  format 11 no longer load.
- [BREAKING] Operational limit checks ignore a value on its limit up to ``violation_rel_tol``
  (new, default ``1e-9``; ``rel_tol`` of ``LSGrid.get_violations``). They used ``>=`` /
  ``<=``, so the last bit of rounding decided.
- [BREAKING] ``LSGrid.consider_only_main_component()`` now redistributes by default the
  set-points the islanding takes out on the remaining slack units (``redistribute_slack=True``)
  and returns a ``SlackRedistributionReport``. Pass ``False`` for the previous behaviour, as the
  grid2op backend and ``init_from_pypowsybl`` do.
- [BREAKING] ``BINARY_FORMAT_VERSION`` 10 -> 11: ``GeneratorContainer`` serializes the
  ``can_be_pv`` flag. A file saved with format 10 must be re-exported.
- [BREAKING] ``LSGrid.get_Ybus_solver()`` / ``get_dcYbus_solver()`` return a read-only view of the
  grid's matrix, not a copy, valid until a powerflow rebuilds it. Use ``.copy()`` to keep it or
  to pass it to an algorithm's ``compute_pf``.
- [ADDED] Batch classes: ``compute_branch_results()``, P and Q at both ends of every branch per
  row, ``(nb_rows, nb_branch, 4)``; ``get_row_solve_times()`` / ``get_row_nb_iter()``.
- [IMPROVED] The ``init_from_*`` loaders select ``NR_KLU`` / ``DC_KLU`` when KLU is compiled in
  (``NR_SparseLU`` / ``DC_SparseLU`` before); batch classes built from the grid follow.
- [ADDED] Docs: reusing one ``ScenarioSweep`` across scenarios, and threads vs processes.
- [ADDED] Batch classes: ``compute_gen_results`` / ``get_gen_results()``, generator P and Q per row
  by the rules of ``get_gen_res`` (shared with ``LSGrid.compute_results``, not reimplemented).
- [ADDED] ``LSGrid.get_gen_slack_shares()``: each generator's share of the distributed slack.
- [ADDED] ``ScenarioSweepCPP`` / ``ContingencyAnalysisCPP``: ``get_Ybus(row)`` / ``get_dcYbus(row)``,
  the admittance matrix a row was solved with.
- [FIXED] ``compute_branch_results`` / ``get_gen_results`` with ``set_topo_actions``: a branch or
  generator the row moves, reconnects or reactivates was reported on its base bus, or as off.
- [FIXED] DC batch: disconnecting a half-open branch edited Bbus, where DC never stamped it.
- [FIXED] DC batch: a bus whose regulating generators a row disconnects kept their voltage
  setpoint as its magnitude (``dc_pf`` gives the starting one), which skewed the currents.
- [FIXED] A DC batch row that edits no admittance, right after one that did, was solved on the
  previous row's matrix: adding the branches back did not ask for a refactorization.
- [FIXED] DC flows of a phase shifter in the batch flows and in the current-limit checks (batch and
  ``LSGrid.get_violations``): the shift term had the wrong sign and no ``sn_mva`` scaling.
- [FIXED] A DC batch row disconnecting a phase shifter kept its shift injections in Pbus.
- [FIXED] DC ``ContingencyAnalysis`` / ``ScenarioSweep`` with ``nb_thread > 1`` crashed (segfault):
  a fresh worker's solver had no internal Bbus yet when the first outage edited it.
- [FIXED] DC batch with ``handle_disconnected_grid``: rows were solved with a stale Pbus (the base
  case's, or the first row's), ignoring per-row injections and the slack pre-pass.
- [FIXED] ``LSGrid`` pickling converts its state one element at a time: the single huge tuple cast
  overflowed MSVC (C1067) and OOM-killed gcc 8 on ``binding_lsgrid.cpp``.
- [FIXED] ``bake_outer_loops`` no longer freezes a unit at its reactive limit whose bus still has a
  regulating unit with headroom (OpenLoadFlow switches buses, not units).
- [FIXED] The controllers holding a remote bus share it with the other generators of their bus counted
  in that bus' key, as OpenLoadFlow does.
- [FIXED] A unit OpenLoadFlow capped well beyond its active limit stays there in the slack pre-pass
  until the shift has used that up (``set_gen_can_participate_slack_overshoot``, from the bake).
- [FIXED] An SVC carrying a standby automaton has its susceptance range shifted by the automaton's
  ``b0`` (``init_from_pypowsybl`` and ``bake_outer_loops``), as OpenLoadFlow holds that ``b0`` apart.
- [FIXED] ``bake_outer_loops`` freezes a generator with too small a reactive range sharing its
  regulated bus with a controller OpenLoadFlow keeps; it was left regulating.
- [FIXED] ``init_from_pypowsybl`` reads an hvdc line's ``hvdcOperatorActivePowerRange`` as its
  active power limit per direction, like OpenLoadFlow, instead of ``max_p``.
- [FIXED] ``init_from_pypowsybl`` reads the reactive limits of a VSC converter station with a
  capability curve at its target P; it was left unlimited.
- [FIXED] ``bake_saturated_voltage_control`` no longer freezes a unit OpenLoadFlow still regulates
  with some reactive headroom left, only one at its limit.
- [FIXED] ``bake_outer_loops`` applied the standby automaton to non-regulating SVCs and checked the
  SVC's own bus: OpenLoadFlow arms it on voltage-mode SVCs only and monitors their regulated bus.
- [FIXED] ``bake_outer_loops`` froze a voltage-mode SVC within the saturation tolerance of its limit
  even when OpenLoadFlow held its target: SVCs now follow the generators' rule.
- [FIXED] The PQ -> PV release check skipped a ``can_be_pv`` generator frozen a hair inside its
  reactive limit (the bake keeps the output it had): it required its setpoint within ``tol_mva``
  of the limit. A flagged generator is now pinned at the nearer of its limits.
- [FIXED] ``bake_outer_loops`` took a standby SVC OpenLoadFlow switched on for an idle one (its bus
  sits at the setpoint, inside the thresholds). It is read off the SVC's output now, and marked as
  no longer standby.
- [FIXED] ``bake_outer_loops``: a unit dispatched at ``max_p`` / ``min_p`` got a ``target_p`` a
  round-off outside it, so OpenLoadFlow left it out of the slack of the baked grid.
- [FIXED] ``handle_disconnected_grid``: the PQ -> PV release check (``LOW_VOLTAGE_AT_MIN_Q`` /
  ``HIGH_VOLTAGE_AT_MAX_Q``) reported a ``can_be_pv`` generator stranded outside the main
  component when the bus it regulates stayed in it. A stranded machine is now skipped, as when
  the contingency disconnects it (one contingency at a time).
- [FIXED] ``handle_disconnected_grid``: a contingency stranding the bus a voltage-control group
  regulates while some of its controllers stay in the main component ran every Newton iteration
  before being reported as ``DIVERGENCE`` (the frozen magnitude of the stranded bus cannot reach
  the set-point). It is now skipped before the solve (``NOT_SIMULATED``), as the one contingency
  at a time path refuses it ("regulates a disconnected bus"). A group with only some of its
  controllers stranded is still solved: the live ones hold the bus and share among themselves.
- [FIXED] ``handle_disconnected_grid`` diverged on a contingency stranding every controller of a
  voltage-control group of several controllers (*eg* two generators of a plant behind its
  step-up transformer, both regulating its high voltage bus remotely): only a group of one
  controller was handled. Such a group now leaves the solve (its controllers produce no
  reactive power) and its regulated bus, still in the main component, becomes a plain PQ bus,
  as when the controllers are disconnected. Same Jacobian structure for every row.
- [FIXED] ``handle_disconnected_grid`` (``ContingencyAnalysis`` / ``ScenarioSweep``) chose its
  reference slack bus mixing the grid and the solver bus numberings, and the choice never
  reached the solver. On a grid where they differ (disconnected or fused buses), a contingency
  islanding a slack-participating generator could be skipped (``NOT_SIMULATED``) for no reason,
  and one stranding the solver's real reference was not. The reference is now chosen in solver
  numbering and is the one the solver uses; ``pick_reference_slack`` returns a slack bus
  (gridmodel id) and has no effect on the next ``compute``.
- [FIXED] a reference slack bus forced with ``LSGrid.set_reference_slack_bus`` was lost by
  ``LSGrid.copy()``, so by the batch algorithms, which work on a copy of the grid. The batch
  now always keeps it as its reference (the contingencies that strand it are skipped);
  ``pick_reference_slack`` still suggests the automatic choice.
- [FIXED] ``LSGrid.consider_only_main_component`` left the generators / storage units stranded
  outside the main component in the distributed slack: the next powerflow raised
  "One of the slack bus is disconnected". A disconnected slack unit now takes no share until it is
  reconnected (and a forced reference slack bus outside the main component is cleared), as
  OpenLoadFlow only distributes the slack on the main component.
- [FIXED] the DC algorithms' ``get_error()`` stayed ``NotInitError`` after a converged ``dc_pf``
  (the status was only written on failure): it now reports ``NoError``, as the AC ones do.
- [FIXED] the DC active-power imbalance handed to the generator p-limit check
  (``compute_physical_violations``) was summed over every bus, the ones masked by
  ``handle_disconnected_grid`` included; it is now summed over the solved buses only, as the
  DC solver does.
- [FIXED] the OLF-style slack redistribution (``LSGrid.redistribute_active_power``,
  ``consider_only_main_component(redistribute_slack=True)``, the batch algorithms'
  ``redistribute_slack``) could push a unit across 0 MW: a discharging storage unit, or a
  generator with ``min_p < 0``, was driven to a negative injection by a negative mismatch
  (and a charging one to a positive injection by a positive mismatch). OpenLoadFlow never
  changes the sign of a unit's injection: 0 MW is now a bound on the side the unit is not on.
- [FIXED] the power an islanding takes out (``consider_only_main_component``, and the batch
  algorithms with ``handle_disconnected_grid``) did not count the HVDC converter stations
  stranded outside the main component: a contingency islanding the converter of a large
  export left its whole consumption to the unbounded distributed slack of the powerflow, past
  every ``[min_p, max_p]`` and 0 MW bound. The stranded stations' setpoints are now part of
  ``mismatch_mw`` and redistributed like a stranded load / generator (the line's converter
  that stays in the main component keeps injecting, as before).
- [FIXED] ``ContingencyAnalysis``: changing ``handle_disconnected_grid`` or
  ``redistribute_slack`` after a computation returned the previous results.
- [ADDED] ``LSGrid.set_hvdc_ac_emulation_frozen``: an hvdc line frozen at its AC-emulation limit is
  reported (``HVDC_AC_EMULATION_RELEASE``) when its droop asks for less (from the bake).
- [ADDED] ``LSGrid.set_remote_voltage_control_vm_range``: a generator holding a remote bus from an
  unrealistic own-bus voltage is reported (``LOW_VOLTAGE_REMOTE_CONTROL`` /
  ``HIGH_VOLTAGE_REMOTE_CONTROL``), as OpenLoadFlow's robust remote voltage control switches it to
  PQ; ``init_from_pypowsybl`` sets the range of the installed OpenLoadFlow (it differs by version).
- [ADDED] ``bake_outer_loops(bake_hvdc_ac_emulation_limits=True)`` freezes an AC-emulation hvdc line
  OpenLoadFlow saturated to a fixed setpoint at its limit.
- [ADDED] ``LSGrid.cap_slack_at_active_limits``: OpenLoadFlow's slack rule on a solved grid -- a unit
  the solve pushes past an active limit leaves the slack there, and the grid is re-solved.
- [ADDED] ``LSGrid.set_hold_frozen_regulators``: a frozen (``can_be_pv``) remote regulator keeps
  its seat in its voltage-control group, held at its frozen output -- same solution, releasable by
  value.
- [ADDED] Physical check of the idle SVCs under a standby automaton (``LSGrid.set_svc_standby``):
  a regulated bus outside the automaton's thresholds, which OpenLoadFlow's
  ``MonitoringVoltageOuterLoop`` answers by switching the SVC on, is reported as
  ``LOW_VOLTAGE_SVC_STANDBY`` / ``HIGH_VOLTAGE_SVC_STANDBY`` on the new ``ViolationElementType.SVC``.
- [ADDED] ``bake_outer_loops`` also returns the standby SVCs it left idle, and
  ``init_from_pypowsybl(can_be_pv=...)`` flags them with their thresholds.
- [ADDED] The PQ -> PV release check for the SVCs: ``LSGrid.set_svc_can_be_pv`` flags a fixed-Q SVC
  an outer loop froze at a reactive limit, reported as ``LOW_VOLTAGE_AT_MIN_Q`` /
  ``HIGH_VOLTAGE_AT_MAX_Q`` on the SVC. ``bake_outer_loops`` returns the SVCs it froze at a limit.
- [ADDED] ``LSGrid.set_gen_can_participate_slack`` / ``set_storage_can_participate_slack``: a unit
  left out of the slack only because it sat at an active limit takes part in the redistribution
  pre-pass, away from that limit, as OpenLoadFlow lets it. ``bake_outer_loops(...,
  return_details=True)`` returns the units OLF capped, for ``init_from_pypowsybl(can_participate_slack=...)``.
- [ADDED] a unit flagged ``can_participate_slack`` (every slack unit is) and out of the slack
  because it sat at an active limit goes back into it once its set-point moves off that limit.
- [ADDED] The PQ -> PV release check for the VSC converter stations: ``LSGrid.set_hvdc_can_be_pv``
  (``ConverterStationInfo.can_be_pv``), reported on the HVDC line, ``side`` the station's end.
  ``bake_outer_loops`` returns the stations it froze at a reactive limit, in ``can_be_pv``.
- [ADDED] ``LSGrid.set_keep_vinit_at_group_controlled_buses`` (and the batch algorithms'
  ``keep_vinit_at_group_controlled_buses``), off by default: a bus regulated remotely or by an
  SVC keeps its starting magnitude instead of its set-point, so step damping can reach it gradually.
- [ADDED] ``LSGrid.redistribute_active_power(mismatch_mw)``: shares a known active-power
  imbalance on the generators and storage units of the distributed slack as OpenLoadFlow's
  ``DistributedSlack`` outer loop does, with their ``[min_p, max_p]`` bounds (a saturated unit
  leaves the pool, and the distributed slack).
- [ADDED] ``redistribute_slack`` (off by default) on ``ContingencyAnalysis`` and
  ``ScenarioSweep``: the same OLF-style bounded redistribution of the power a row loses (a
  generator contingency, or an island cut off with ``handle_disconnected_grid``) before its
  powerflow, the saturated units leaving that row's distributed slack.
- [ADDED] ``LSGrid.get_physical_violations(ac=True, tol_mva=1e-4)``: the physical-limit checks of
  the batch algorithms (``compute_physical_violations``: reactive capability of the voltage
  controllers, hvdc max power, generators / storage units pushed past their p limits by the
  slack) on the grid's own last ``ac_pf`` / ``dc_pf``.
- [ADDED] ``LSGrid.get_violations(threshold=1., ac=True)``: the operational limit checks of the
  batch algorithms (``compute_limit_violations``: bus voltages against ``[vmin, vmax]``, branch
  currents on both sides against their thermal limits) on the grid's own last ``ac_pf`` /
  ``dc_pf``. The checks moved to ``batch_algorithm/OperationalCheck.hpp`` (same code, same
  namespace).
- [ADDED] ``LSGrid.set_gen_can_be_pv`` / ``GenInfo.can_be_pv``: a per-generator flag (False by
  default, never read by a powerflow) saying that a PQ machine is one an outer loop pinned at
  a reactive limit, so that its PQ -> PV release can be checked. Kept by ``copy``, pickle and
  the binary format.
- [ADDED] the PQ -> PV direction of OpenLoadFlow's ``ReactiveLimits`` loop as a physical
  check: a PQ generator flagged ``can_be_pv``, sitting at its ``min_q`` (resp. ``max_q``),
  whose regulated bus is below (resp. above) its target voltage would regulate again. Reported
  as ``LOW_VOLTAGE_AT_MIN_Q`` / ``HIGH_VOLTAGE_AT_MAX_Q`` on the ``GENERATOR`` (``value`` and
  ``limit`` in kV) by ``LSGrid.get_physical_violations`` (new ``tol_vm_pu`` argument) and by
  the batch algorithms' ``compute_physical_violations`` (new ``physical_violation_tol_vm_pu``
  property); AC only, never enforced.
- [ADDED] ``bake_outer_loops`` returns the ids of the generators it froze at a reactive
  limit, and ``init_from_pypowsybl(can_be_pv=...)`` flags them (``LightsimResultNetwork.
  get_generators`` shows the flag in a ``can_be_pv`` column), so that a lightsim2grid solve
  of the baked grid reports the ones an outer loop would release again.
- [IMPROVED] ``bake_outer_loops`` is faster on large grids: the capability-curve extrapolation is
  vectorised and the bus frame is read once per bake instead of once per step. Same result.
- [IMPROVED] reading the batteries' ``activePowerControl`` extension (pypowsybl <= 1.16.1) goes
  through a JIIDM export restricted to it: ``bake_outer_loops`` and ``init_from_pypowsybl``
  are much faster on large grids with batteries. Same result.
- [IMPROVED] ``ScenarioSweep.redistribute_slack`` also shares, before each row's powerflow, the
  active imbalance its ``modify_gen_p`` / ``modify_sgen_p`` / ``modify_load_p`` create against
  the grid's own targets.
- [IMPROVED] ``LSGrid.get_Ybus()``, ``get_dcYbus()`` and ``get_Bf()`` relabel the solver matrix in
  one pass instead of sorting it again: several times faster on large grids.
- [IMPROVED] The sparse matrices a getter builds (``get_Ybus``, ``get_dcYbus``, ``get_Bf``,
  ``get_Bf_solver``, the batch ``get_Ybus(row)`` / ``get_dcYbus(row)``) reach python without a copy.


[1.1.0] 2026-09-21
--------------------
- [BREAKING] ``BINARY_FORMAT_VERSION`` 4 -> 10: bus connectivity is no longer serialized (it is
  recounted from the elements), and generators and storage units carry new state. Files written
  by an earlier version no longer load.
- [BREAKING] a grid where several elements regulate the same bus with different voltage
  setpoints is now refused, instead of silently keeping whichever was written last.
- [BREAKING] [DEPRECATED] ``LSGrid.deactivate_bus`` / ``reactivate_bus`` are no-ops: a bus is in
  the powerflow iff an active element sits on it. Disconnect its elements instead.
- [BREAKING] ``LSGrid.get_bus_status()`` returns a new list (a copy) instead of a reference to
  an internal vector.
- [BREAKING] (C++) everything a solver family caches now lives in one ``SolverSideCache``. This
  changes ``LSGrid``'s layout: plugins using it across modules (*eg* gpusim2grid) must be rebuilt.
- [FIXED] the fast-decoupled algorithms kept the distributed slack at its initial guess; it is
  re-solved at every iteration now, and FDPF lands on the Newton-Raphson answer.
- [FIXED] fast-decoupled and Gauss-Seidel solved grids with remote or shared voltage control, or
  voltage-mode SVCs, to a wrong answer. ``ac_pf`` now refuses such a grid for these algorithms.
- [FIXED] selecting a fast-decoupled algorithm by name (rather than by enum) failed on the first
  powerflow.
- [FIXED] the active power of generators sharing the distributed slack with storage units (the
  batteries were left out of the participation total).
- [FIXED] a slack bus held by a voltage-regulating storage unit got a free voltage magnitude.
- [FIXED] batch ``modify_gen_v`` ignored the setpoint of a remote-regulating generator.
- [FIXED] hvdc angle droop: the Jacobian now includes the derivative of the dc-line losses. The
  solution was right, but the batch gradients (``solve_JT``) were slightly off.
- [FIXED] the reactive power published for elements sharing a bus could be NaN (converter
  stations with unbounded limits) or counted twice (stations, generators in a control group).
- [FIXED] a converged Newton-Raphson now reports angles in [-pi, pi], as fast-decoupled does.
- [FIXED] a non-converged ``ac_pf`` / ``dc_pf`` no longer resets the algorithm: its last iterate
  stays readable (``max_iter=0`` returned nothing and could crash an external solver).
- [FIXED] a powerflow that throws part-way no longer leaves the grid claiming its solver cache
  is up to date; the next one rebuilds from scratch.
- [FIXED] ``LSGrid.unset_changes()`` called with an unsolved modification made the next
  powerflow solve the old grid. It now leaves that cache invalid.
- [FIXED] ``consider_only_main_component()`` and ``update_topo()`` did not always report buses
  leaving the system, which broke grid2op's ``automatically_disconnect=True``.
- [FIXED] the per-bus connectivity could drift from the elements: after a refused ``change_bus``,
  for a bus holding only an SVC, for an SVC outside the main component, and in
  ``get_bus_status()`` / ``nb_connected_bus()`` before the first powerflow.
- [FIXED] opening one end of a phase-shifting transformer did not invalidate the DC ``Sbus``.
- [FIXED] the batch algorithms wrote part of their solver input into the grid's own cache, and
  reset the grid's own solver.
- [FIXED] the ``ContingencyAnalysisCPP`` binding lacked what the other batch classes gained since
  1.0.0 (``reuse_base_case``, solver stats, ``keep_jacobian`` / ``solve_JT``).
- [FIXED] ``ContingencyAnalysis`` / ``ScenarioSweep`` with ``handle_disconnected_grid``: a
  contingency stranding a lone remote voltage regulator (*eg* behind a tripped transformer) was
  reported as diverged, in particular with KLU.
- [FIXED] ``ContingencyAnalysis``: registering a contingency after a computation left stale
  results, and ``get_flows()`` raised.
- [FIXED] the "n" solve of a ``ScenarioSweep`` with generator contingencies solved its
  switchable buses as PQ.
- [FIXED] the KLU / NICSLU / CKTSO headers could not be included twice in a translation unit.
- [FIXED] ``remove_outer_loops`` could switch ``component_mode`` depending on the process's hash
  seed (pypowsybl >= 1.16).
- [FIXED] ``bake_outer_loops`` follows OpenLoadFlow more closely: voltage controls kept or frozen
  from what the reference solve did, reactive limits (clamping, capability curve extrapolation,
  shared controls) and the default distributed slack (no zero-droop or P-capped units).
- [ADDED] optional active power limits for generators (``set_gen_p_limits``, ``GenInfo.min_p_mw``
  / ``max_p_mw``) and storage units (``set_storage_p_limits``), read by every loader that has them.
- [ADDED] storage units can take part in the distributed slack (``add_storage_slackbus``) and
  regulate the voltage of their bus (``init_storages_full``, ``change_v_storage``), both read from
  pypowsybl as OpenLoadFlow does.
- [ADDED] a reactive sharing key per generator (``set_gen_reactive_key``), read from pypowsybl's
  ``coordinatedReactiveControl``; ``bake_outer_loops(bake_saturated_voltage_control=True)``.
- [ADDED] ``compute_physical_violations``: detection of the limits the solution cannot physically
  reach (a bus' reactive capability, an hvdc line's max power, a generator or battery pushed past
  its P limits by the slack), on the batch algorithms and their python wrappers.
- [ADDED] ``ViolationCategory`` on every ``LimitViolation``: OPERATIONAL, PHYSICAL or SOLVER.
- [ADDED] ``lightsim2grid.differentiable.BatchCPUPowerFlow``: a batch of powerflows as a pytorch
  operation, differentiable with respect to injections and generator voltage setpoints
  (``pip install lightsim2grid[torch]``).
- [ADDED] ``keep_jacobian`` / ``solve_JT`` on the batch algorithms (the adjoint of a sweep), and
  ``solve_transpose`` on the linear solvers.
- [ADDED] ``ContinuationPowerFlow`` / ``run_cpf`` and ``ContinuationSweepCPP``: a continuation
  powerflow tracing the PV curve up to the voltage-collapse nose, with per-element
  ``load_steering`` / ``gen_steering``.
- [ADDED] ``LightSimBackend(loader_method="matpower")``: a grid2op environment can ship a
  MATPOWER case as its powergrid.
- [ADDED] ``ScenarioSweep.set_contingency_gens(mask)``: per-step generator contingencies (only for
  generators regulating their own bus for now).
- [ADDED] ``get_linear_solver_stats()`` / ``get_linear_solver_stats_per_algo()`` on the batch
  classes, and ``set_refactor_fallback`` on every linear solver.
- [ADDED] the batch algorithms' cache as three levels: ``clear_grid_results()``,
  ``clear_batch_inputs()`` and ``clear_batch_outputs()``.
- [ADDED] ``AlgoControl.nothing_changed()`` and ``LSGrid.tell_bus_counts_maybe_poisoned()``.
- [ADDED] (C++) ``VoltageControlPlan``, ``BaseAlgo::get_bus_mismatch()`` /
  ``fills_bus_mismatch()``, ``NRSystem::mismatch_into()`` and new ``AlgoControl`` flags for the
  pv/pq split and voltage setpoints.
- [ADDED] ``benchmarks/cache_profiling/`` (instruction-count audit of the cached powerflow and of
  the batch algorithms) and ``benchmarks/make_exotic_grid.cpp``.
- [ADDED] C++ tests for the fast-decoupled algorithms, the voltage-control plan cache and
  Kirchhoff's law on the published results.
- [IMPROVED] the batch algorithms keep their base case (and their per-thread algorithms) between
  two ``compute()`` calls (``reuse_base_case``, on by default).
- [IMPROVED] ``ContingencyAnalysis`` / ``ScenarioSweep`` decide the connectivity of every N-1 with
  a single graph search instead of one per contingency.
- [IMPROVED] a generator contingency switching a bus PV -> PQ costs no extra symbolic
  factorization (the slot is reserved up front and masked).
- [IMPROVED] faster batch rows: fewer copies, injections built row by row, cached polar form of
  the starting voltage, ``add_all_n1_contingencies`` in one call.
- [IMPROVED] faster Newton-Raphson: cheaper Jacobian assembly and sparsity build, fewer
  allocations per iteration, a better initial distributed slack.
- [IMPROVED] faster fast-decoupled, much faster Gauss-Seidel, and a faster DC matrix build, for
  the same results.
- [IMPROVED] faster result computation (branch flows, currents, shunts, per-bus mismatch read
  off the algorithm).
- [IMPROVED] the voltage-control plan is built once per powerflow, and not at all for
  algorithms that do not use it; fewer spurious cache invalidations.
- [IMPROVED] internal consistency checks on ids produced by the library itself are debug-only;
  every check on a user-supplied id is kept.
- [IMPROVED] bus connectivity is tracked incrementally with per-bus element counts instead of
  being recomputed on every powerflow.
- [IMPROVED] ``-march=native`` (``__COMPILE_MARCHNATIVE=1``) also compiles KLU and SuiteSparse.
- [IMPROVED] every loader tells the ``LSGrid`` which substation each element belongs to;
  a matpower case with ``BASE_KV`` 0 everywhere is read at 1 kV with a warning.
- [IMPROVED] (C++) the element containers share one interface (``BranchContainer``,
  ``BranchEndContainer``, ``VoltageSourceContainer``); ``fillpv_pq`` and ``init_q_vector`` removed.

[1.0.0] 2026-08-28
--------------------
- [BREAKING] solver cache reuse is automatic and on by default, per solver family: a powerflow
  only re-stamps what changed since the previous one, and ``unset_changes()`` is a no-op. Code
  modifying the C++ containers directly must call ``prevent_cache_reuse()``.
- [BREAKING] the AC and DC solver families no longer share any solver-side data (slack weights,
  pv / pq split), see ``get_ac_pv_solver`` / ``get_dc_pv_solver`` and friends.
- [BREAKING] ``LightSimBackend``'s private ``_last_dc`` workaround is removed (no longer needed).
- [BREAKING] ``ContingencyAnalysisCPP.compute()`` raises if the "n" powerflow does not converge,
  instead of returning all-zero voltages.
- [BREAKING] ``TimeSeriesCPP.nb_thread`` > 1 raises (its steps are chained): use
  ``InjectionSweepCPP`` instead.
- [BREAKING] ``BINARY_FORMAT_VERSION`` 1 -> 4 (the solver is stored by name), and pickles of a
  previous version cannot be loaded (new storage and hvdc containers).
- [BREAKING] solver names must match ``[A-Za-z_][A-Za-z0-9_.]{0,63}``.
- [BREAKING] ``load_algorithm_plugin()`` raises ``RuntimeError`` (was ``OSError``) and refuses a
  solver name already registered.
- [BREAKING] drop python 3.8 support.
- [BREAKING] ``lightsim2grid.SolverType`` is no longer exported at the top level: use
  ``lightsim2grid.solver.SolverType`` (pending deprecation) or ``AlgorithmType``.
- [BREAKING] the Newton-Raphson Jacobian rows / columns no longer follow the pandapower ordering
  (see ``get_theta_to_J_col()`` and friends).
- [BREAKING] ``get_timers_jacobian()`` returns 13 elements (prefer the named ``TimerJac``);
  ``LSGrid.get_solver_control()`` is removed (use ``get_ac_algo_controler()`` /
  ``get_dc_algo_controler()``).
- [BREAKING] (C++ / plugins) plugins register through ``LS2G_PLUGIN_ENTRY`` instead of a static
  registrar; ``set_gridmodel`` is now ``set_lsgrid``; ``compute_pf`` takes ``Eigen::Ref`` inputs;
  the linear solvers have ``analyze`` / ``factorize`` / ``refactorize`` and are wrapped in
  ``LinearSolverPolicy``.
- [BREAKING] (C++) the batch algorithms are one template, ``BaseBatchSweep`` in
  ``batch_algorithm/BaseBatchSweep.hpp``: update the includes (python is unchanged).
- [DEPRECATED] ``LightSimBackend``'s ``solver_type`` / ``set_solver_type``, in favour of
  ``algo_type`` / ``set_algo_type``.
- [DEPRECATION PENDING] "solver" is renamed "algorithm" (``lightsim2grid.algorithm``,
  ``NR_KLU`` instead of ``KLU``, ``available_algorithms()``, ``algo_controler``), ``GridModel``
  is renamed ``LSGrid`` (``lightsim2grid.network``) and ``DCLineContainer`` is renamed
  ``HvdcLineContainer``. The old names still work.
- [FIXED] the batch algorithms passed slack bus ids in the wrong numbering to the solver, which
  could make the "n" powerflow diverge (or crash) on grids with disconnected buses.
- [FIXED] the batch algorithms ignored the algorithm and ``AlgoConfig`` of the grid they were
  built from, and could not use a plugin or a name-only solver.
- [FIXED] the "n" powerflow of the batch algorithms used a tolerance ``sn_mva`` times too loose.
- [FIXED] ``TimeSeriesCPP`` dropped part of the injections (storage units, SVCs in reactive
  mode, non-regulating generators' Q, static generators' Q, DC phase shifters).
- [FIXED] the batch algorithms silently ignored remote voltage control and the free voltage of
  distributed-slack participants.
- [FIXED] the batch algorithms reported NaN or wrong flows for half-open lines, and ``get_lodf()``
  could crash on them.
- [FIXED] ``InjectionSweepCPP`` and ``ScenarioSweepCPP`` abandoned every row after the first one
  that failed; ``ScenarioSweep.run()`` raised instead of reporting it.
- [FIXED] ``ScenarioSweepCPP`` flows computed after a ``modify_*`` without a new ``compute()``
  mixed new inputs with stale voltages; they now raise.
- [FIXED] ``LSGrid.unset_changes()`` could make the next powerflow segfault, and ``set_sn_mva()``
  did not invalidate the cached solver input.
- [FIXED] ``dc_pf()`` returned the voltage magnitudes of a previous call.
- [FIXED] a diverging powerflow left the algorithm's state in place for the next call.
- [FIXED] a generator could not remotely regulate a bus another generator regulates locally
  (the two now form a control group, hvdc converter stations included).
- [FIXED] ``KLULinearSolver`` never called ``klu_defaults()``: KLU ran without pivoting safety,
  scaling nor singularity detection, and ``NR_KLU`` could diverge where ``NR_SparseLU`` converged.
- [FIXED] ``init_from_pypowsybl``: tap-changer r / x / g / b corrections were ignored (wrong flows
  through phase shifters), batteries had the wrong sign, a cross-border hvdc line was dropped
  entirely by ``consider_only_main_component``, and it crashed on an inverted reactive capability
  point or a remote regulation target that is disconnected.
- [FIXED] ``LightsimResultNetwork`` reported 0 voltage and flow for buses and branches fused by
  ``fuse_zero_impedance_branches``.
- [FIXED] out-of-bounds reads and writes (crash or memory corruption) on out-of-range ids or
  mis-shaped arrays in the python-exposed methods, now ``IndexError`` / ``RuntimeError``.
- [FIXED] loading a crafted pickle or binary file could corrupt memory (unchecked sizes of
  substations, trafo tables, statuses, mappings...); ``sn_mva``, ``init_vm_pu`` and nominal
  voltages must be finite and positive; overflow and division by zero in the bus count.
- [FIXED] pickling or ``save_binary`` a grid with an ``_ls_to_orig`` mapping failed to restore,
  and the ``AlgoConfig`` was not saved.
- [FIXED] a grid using a plugin solver could not be saved, loaded or copied.
- [FIXED] ``load_algorithm_plugin()`` could abort the interpreter; registration is now atomic
  and raises a python exception on failure.
- [FIXED] built-in ``NRRefactorRetry_*`` solvers paid for the output check meant for plugins.
- [FIXED] ``LSGrid.id_me_to_ac_solver()`` returned the reverse mapping, and ``set_orig_to_ls``
  did not build a true inverse.
- [FIXED] ``ContingencyAnalysisCPP.is_grid_connected_after_contingency()`` could segfault.
- [FIXED] ``init_bus`` never checked that the buses of a substation share a nominal voltage.
- [FIXED] ``get_substations()`` crashed on grids without substation names.
- [FIXED] ``LightSimBackend.set_algo_type`` accepts a solver name, and it survives
  ``env.reset()`` / ``backend.copy()``.
- [FIXED] a ``__COMPILE_MARCHNATIVE=1`` build corrupted the heap (Eigen alignment mismatch
  between the core and the bindings); ``compilation_options`` misreported the flags.
- [FIXED] ``PhysicalLawChecker`` failed on recent grid2op versions.
- [FIXED] ``import lightsim2grid`` printed a deprecation warning.
- [FIXED] ``ContingencyAnalysis`` and ``TimeSerie`` had no API documentation.
- [FIXED] the documentation: wrong or deprecated API in examples, stale statements, broken
  links, Sphinx warnings; plugins built from source missed ``-O3``.
- [FIXED] build and CI: consistent C++ standard detection, compiler warnings, old gcc job.
- [ADDED] ``InjectionSweepCPP`` / ``InjectionSweep``: like ``TimeSeriesCPP`` but every row starts
  from the same voltage, so rows are independent and can run on several threads.
- [ADDED] ``ScenarioSweepCPP`` / ``ScenarioSweep``: both the injections and a line / trafo
  contingency vary per row.
- [ADDED] a setter-based API on the batch algorithms (``modify_gen_p``, ``modify_load_p``,
  ``modify_gen_v``, ... then ``compute()``); an unset axis keeps the grid's own value.
- [ADDED] multi-threaded batches (``nb_thread``), ``nb_converged()``, string-based
  ``change_algorithm`` and ``get_algo_config`` / ``set_algo_config`` on the batch algorithms.
- [ADDED] ``handle_disconnected_grid`` for ``ContingencyAnalysis``: a contingency splitting the
  grid solves its main component, without any extra symbolic factorization (AC and DC).
- [ADDED] limit violations: ``violation_threshold``, ``LimitViolation.name``, and ``GRID`` /
  ``NOT_SIMULATED`` / ``DIVERGENCE`` entries for contingencies that did not converge.
- [ADDED] HVDC lines in the AC and DC powerflow, with VSC / LCC converter stations and angle
  droop, read from pypowsybl.
- [ADDED] static var compensators (``SvcContainer``), and remote voltage control for generators
  and SVCs, read from pypowsybl.
- [ADDED] a dedicated ``StorageContainer``, and ``get_storages()`` / ``get_dclines()`` /
  ``get_svcs()`` / ``get_voltage_levels()``.
- [ADDED] ``init_from_powermodels`` and ``init_from_pf_delta`` loaders.
- [ADDED] ``init_from_pypowsybl``: voltage and thermal limits, and
  ``fuse_zero_impedance_branches`` (as OpenLoadFlow's low impedance branch mode).
- [ADDED] ``LightsimResultNetwork``: a solved grid seen as a pypowsybl ``Network``.
- [ADDED] ``bake_outer_loops``, ``get_pypowsybl_loopfree_parameters`` and ``compare_baked``, to
  compare lightsim2grid against OpenLoadFlow on identical inputs.
- [ADDED] ``LSGrid.save_binary`` / ``load_binary``: a fast binary format, validated on load
  (atomic write, versioned format), and ``load_binary_without_algorithm``.
- [ADDED] ``LSGrid.check_grid()``, run automatically by every loader and on unpickling.
- [ADDED] ``allow_cache_reuse`` / ``prevent_cache_reuse`` (and their AC / DC variants).
- [ADDED] ``AlgorithmRegistry``: external solvers loaded as plugins, with an ABI check.
- [ADDED] ``RefactorRetryLinearSolver`` (``NRRefactorRetry_KLU`` / ``_NICSLU`` / ``_CKTSO``)
  and ``LinearSolverStats``.
- [ADDED] ``get_theta_to_J_col()`` / ``get_vm_to_J_col()`` / ``get_q_to_J_col()`` to read the
  Jacobian layout.
- [ADDED] ``LightSimBackend.set_ac_algo_config`` / ``set_dc_algo_config``, kept across
  ``reset()`` and ``copy()``.
- [ADDED] the ``lightsim2grid_core`` C++ library and its headers ship with the package
  (``docs/cpp_library.rst``).
- [ADDED] a C++ test suite (Catch2), sanitizer and C++14 / C++26 CI jobs, and a "Security"
  documentation page.
- [IMPROVED] the Newton-Raphson Jacobian is built from a central ``NRLedger``, which is what
  allows the hvdc and voltage control extensions.
- [IMPROVED] faster DC algorithms, especially in the batch algorithms; DC is fully separate
  from AC.
- [IMPROVED] input validation of ``ac_pf`` / ``dc_pf`` and of the python-facing solvers.
- [IMPROVED] the linear solvers manage their memory with RAII.
- [IMPROVED] solver enum names match the solver names (*eg* ``AlgorithmType.NR_KLU``).
- [IMPROVED] the benchmarks generate the comments of their documentation pages.
- [IMPROVED] documentation of the bus labelling conventions, loaders, PTDF / LODF, OpenLoadFlow
  outer loops and algorithm tuning.

[0.13.1]  2026-04-21
--------------------
- [BREAKING] when loading a powergrid from pypowsybl with "use_buses_for_sub" tagged
  and disconnected element on the grid will now raise a RuntimeError. Before there were
  some "automatic" bahaviour to try to find a possible bus which could lead to 
  error afterwards.
- [BREAKING] adding a more precise information about linear solvers. The "refactor" timings
  are now also available in solver.get_timers_jacobian() which now returns a tuple of size 10
- [FIXED] an issue where disconnected powerlines could be tagged as "fakely connected"
- [FIXED] some issues when loading a grid from pypowsybl in case of disconnected elements.
- [FIXED] remove the undefined behaviour while maintaining compile time check to prevent 
  wrong conversion from different bus labelling.
- [IMPROVED] the CI to allow automatic push on pypi on new version tag (introduced in version 0.12.0)
- [IMPROVED] reduce code duplication between ContingencyAnalysis and TimeSerie (cpp side)
- [IMPROVED] handling of branches disconnected at only one side: less code duplication and
  it should be working with TimeSeries and ContingencyAnalysis
- [IMPROVED] speed (DC mode): avoid the systematic call to "refactor" when Ybus is not changed
  when using DC approximation.
- [IMPROVED] simplify the future integration of other linear solvers and the logic when linear_solvers
  are called by decoupling "refactor" steps from "solve" steps (they used to be all under the same
  "solve" method).
- [IMPROVED] added "final" and "override" key-words on some methods in src/element_container
  
[0.13.0] 2026-04-15
--------------------
- [PENDING DEPRECATION] the cpp module (lightsim2grid_cpp) will not be usable directly anymore.
  This means that calls like "from lightsim2grid_cpp import XXX" will not work. To replace them 
  you  need to perform "from lightsim2grid.lightsim2grid_cpp import XXX"
- [FIXED] some compilation issues on some systems (*eg* windows when using c++23 standard)
- [FIXED] some issues with "copy on write" and pandas 3 when init from pandapower grid.
- [IMPROVED] cleaner `cktso_lib` (`from lightsim2grid.compilation_options import cktso_lib`) : the file name and extension are omitted
- [IMPROVED] easier build by relying on cmake and scikit_build_core to build the cpp part
- [IMPROVED] SuiteSparse to version 7.12.2 (2026-02-05)

[0.12.2] 2026-02-05
----------------------
- [FIXED] an issue with shunt buses (was set to 1 even if they were disconnected)
- [FIXED] a warning when applying actions on generator voltage setpoints (due to NaN)
- [FIXED] pandapower grid could be modified when importing a grid from pandapower.
- [IMPROVED] add a test to make sure generator types are available if using
  `dist_slack_non_renew` information.
- [IMPROVED] test coverage on shunts (a test needed to be skipped due to float comparison in grid2op)

[0.12.1]  2026-01-09
---------------------
- [FIXED] phase shift transformers are now properly modeled
  for both pandapower (new in this version) and pypowsybl (already
  the case in previous version)
- [FIXED] a performance issue for all "XXXSingleSlack" (*eg* KLUSingleSlack) algorithm (filling of the initial
  Jacobian matrix was extremly slow due to the massive 'insert' of data in the eigen sparse matrix instead 
  of relying on the "setFromTriplets" method)
- [FIXED] an normal "exception" was not catched in the `close()` method of LightSimBackend in case the
  backend was closed before any grid was loaded.
- [ADDED] possibility to pickle independantly all part of the grid (*eg* gridmodel.get_lines()
  can be pickled independantly from anything else) **NB** pickling and un-pickling 
  lightsim2grid objects can only be used for the same lightsim2grid version.
- [ADDED] the `init_from_n_powerflow` property for ContingencyAnalysis (and 
  ContingencyAnalysisCPP). It allows to chose if the computation of the contingencies
  are initialized with the complex voltages resulting of the powerflow in N 
  (`init_from_n_powerflow=True`) or if they are initialized from the 
  given input vector (`init_from_n_powerflow=False`). Defaults to `False`

[0.12.0] 2026-01-06
--------------------
- [BREAKING] for better consistency, and following pypowsybl convention, trafo and lines "side"
  are now called "1" and "2" instead of "hv" / "lv" (for trafo) or "or" / "ex" for powerlines.
  For example, what used to be accessible with `gridmodel.change_bus_powerline_or(...)` is now called
  `gridmodel.change_bus1_powerline()`. This affects powerlines, transformers and dc powerlines but also
  "LineInfo", "TrafoInfo" and "DCPowerlineInfo". See below for a (should-be exhaustive) list of changes.
- [BREAKING] the `init_pp_backend` public attribute is now private (called now `_init_pp_backend`) and 
  optional, meaning it's `None` when the grid is initialized from pypowsybl (for example).
- [FIXED] some issues with the "load_grid_from_pypowsybl" function (and making sure the graph of the structure
  of the lightsim2grid gridmodel matches the one of the pypowsybl grid).
- [FIXED] an issue with the handling of the slack due to a not correct implementation
  of `update_slack_weights_by_id` cpp side (previous slacks were not removed, slacks get_slack_weights
  were prop to target_p which caused issues when all slacks had targetp==0.)
- [FIXED] an issue with serialization / de serialization caused by an error in serializing the solver types.
- [ADDED] in all "xxxInfo"  (*eg* "LoadInfo") information about subtation and position in the topology
  vector, with the `sub_id` / `pos_topo_vect` (for `LoadInfo`, `SGenInfo`, `GenInfo`, `StorageInfo`, `ShuntInfo`)
  and `sub1_id` / `sub2_id` / `pos1_topo_vect` / `pos2_topo_vect` (for `LineInfo`, `TrafoInfo` and `DCLineInfo`)
- [ADDED] possibility to load the pypowsybl grid with extra key-words arguments (by using `pypowsybl_load_kwargs` in the 
  `loader_kwargs` of LightSimBackend)
- [ADDED] possibility to initialize LightSimBackend with an already loaded grid (by using the `grid` key of the
  `loader_kwargs` of LightSimBackend when loading it with pypowsybl)
- [ADDED] possibility to change the ratio (`rho`) of transformers (`gridmodel.change_ratio_trafo(trafo_id, new_rho)`)
- [ADDED] possibility to change the phase shift (`alpha`) of transformers (`gridmodel.change_shift_trafo(trafo_id, new_alpha)`)
- [ADDED] more consistency checkings to avoid "negative buses" cpp side.
- [ADDED] information about the coefficients assigned on the Ybus matrix for `LineInfo` and `TrafoInfo`: `yac_11`, `yac_12`, 
  `yac_21`, `yac_22`, `ydc_11`, `ydc_12`, `ydc_21`, and `ydc_22`
- [ADDED] possibility to have a powerline / transformer connected on only one side (for DC and Newton-Raphson algorithm, not implemented
  for fast-decoupled yet). This means that powerlines / transformers have 3 statuses: one for each side and one "global".
- [ADDED] possibility to choose the way lightsim2grid will internally treat the powerlines status:

  - `ignore_status_global` (`gridmodel.set_ignore_status_global(True)` or `gridmodel.set_ignore_status_global(False)`). If set
     to `False` (default) the the "global" status is synch with all the others. For example you can deactivate both sides of a line by 
     deactivating `status_global` and conversely if you deactivate both side of a given line, then its "status_global" is set 
     to "activated". If `ignore_status_global` is set to `True` then `global_status` is not updated at all and ignored (*NB* in 
     this case, calling `gridmodel.deactivate_line(...)` will deactivate both sides but not the "global status")
  - `synch_status_both_side` (`self.model.set_synch_status_both_side(XXX)`). If set to `True` (default) then the status of each 
    side of any given line will be synched. Meaning that if an action disconnects one side, it will also disconnect the "status_global"
    and the other side (*NB* in this case if the same actions both connects one side and disconnect another, then the outcome is "undefined").
    If `synch_status_both_side` is `False` then each side of the powerline is independant from the other (which can lead to powerline / 
    transformer being connected at only one side).
  - The complete bahviour is tested in `tests/test_line_disco_one_side.py`. Feel free to have a look if you need more information.

- [IMPROVED] Eigen to version 5.0.1 (2025/11/11)
- [IMPROVED] rename all ".h" file to ".hpp" for cpp headers (cpp side). 
- [IMPROVED] consistency of "bus labelling" cpp side (implement compile time check to prevent accidental conversion from 
  `LocalBusId`, `GlobalBusId` / `GridModelBusId` and / or `SolverBusId`)

Table to upgrade the names:

=============================    =======================  =======================
Class Name                       Old Attribute Name       New Attribute Name
=============================    =======================  =======================
TrafoContainer                   get_bus_from             get_bus_id_side_1
TrafoContainer                   get_bus_to               get_bus_id_side_2
TrafoInfo                        bus_hv_id                bus1_id
TrafoInfo                        bus_lv_id                bus2_id
TrafoInfo                        connected                connected_global
TrafoInfo                        h_pu                     h1_pu or h2_pu
TrafoInfo                        is_tap_hv_side           is_tap_side_1
TrafoInfo                        res_p_hv_mw              res_p1_mw
TrafoInfo                        res_q_hv_mvar            res_q1_mvar      
TrafoInfo                        res_v_hv_kv              res_v1_kv    
TrafoInfo                        res_a_hv_ka              res_a1_ka         
TrafoInfo                        res_p_lv_mw              res_p2_mw      
TrafoInfo                        res_q_lv_mvar            res_q2_mvar    
TrafoInfo                        res_v_lv_kv              res_v2_kv     
TrafoInfo                        res_a_lv_ka              res_a2_ka     
TrafoInfo                        res_theta_hv_deg         res_theta1_deg    
TrafoInfo                        res_theta_lv_deg         res_theta2_deg
LineContainer                    get_bus_from             get_bus_id_side_1
LineContainer                    get_bus_to               get_bus_id_side_2
LineInfo                         connected                connected_global
LineInfo                         bus_or_id                bus1_id
LineInfo                         bus_ex_id                bus2_id
LineInfo                         h_pu                     removed
LineInfo                         h_or_pu                  h1_pu
LineInfo                         h_ex_pu                  h2_pu
LineInfo                         res_p_or_mw              res_p1_mw
LineInfo                         res_q_or_mvar            res_q1_mvar      
LineInfo                         res_v_or_kv              res_v1_kv    
LineInfo                         res_a_or_ka              res_a1_ka         
LineInfo                         res_p_ex_mw              res_p2_mw      
LineInfo                         res_q_ex_mvar            res_q2_mvar    
LineInfo                         res_v_ex_kv              res_v2_kv     
LineInfo                         res_a_ex_ka              res_a2_ka     
LineInfo                         res_theta_or_deg         res_theta1_deg    
LineInfo                         res_theta_ex_deg         res_theta2_deg
DCLineContainer                  get_bus_from             get_bus_id_side_1
DCLineContainer                  get_bus_to               get_bus_id_side_2
DCLineInfo                       connected                connected_global
DCLineInfo                       bus_or_id                bus1_id
DCLineInfo                       bus_ex_id                bus2_id
DCLineInfo                       target_vm_or_pu          target_vm1_pu         
DCLineInfo                       target_vm_ex_pu          target_vm2_pu 
DCLineInfo                       gen_or                   gen1         
DCLineInfo                       gen_ex                   gen2
DCLineInfo                       res_p_or_mw              res_p1_mw
DCLineInfo                       res_q_or_mvar            res_q1_mvar      
DCLineInfo                       res_v_or_kv              res_v1_kv          
DCLineInfo                       res_p_ex_mw              res_p2_mw      
DCLineInfo                       res_q_ex_mvar            res_q2_mvar    
DCLineInfo                       res_v_ex_kv              res_v2_kv      
DCLineInfo                       res_theta_or_deg         res_theta1_deg      
DCLineInfo                       res_theta_ex_deg         res_theta2_deg      
=============================    =======================  =======================


[0.11.0] 2025-12-09
----------------------
- [DEPRECATED] python 3.7 builds will no longer be available
- [FIXED] a bug in the import of the grid from pypowsybl
- [FIXED] a bug with phase shifters in case the tap was on the low voltage side
- [FIXED] a bug with active shunt values (wrong sign in the cpp part) and wrong Ybus diagonal coeff
- [FIXED] a bug in DC computation with shunt active values (wrong sign)
- [FIXED] a bug in DC computation with some phase shifters (when tap was not tagged on correct side)
- [FIXED] a bug in FDPF when phase tap changer was not on high voltage side
- [FIXED] a lots of bug in the conversion of pypowsybl grid when using 
  "old" pypowysbl versions.
- [ADDED] compatibility with python 3.14 and python 3.14 build
- [ADDED] compatibility with pandapower >= 3 version when loading a grid 
  (pandapower changed the way it initilizes the transformers model parameters)
- [ADDED] more kwargs arguments are possible in the LightSimBackend `loader_kwargs`
- [ADDED] name of the substations are now read from the grid when initializing from 
  pypowsybl.
- [ADDED] support for multiple slack when reading a grid from pypowsybl.
- [IMPROVED] the way to initialize the transformers from pypowsybl
- [IMPROVED] possibility to load grid with phase shifters from pypowsybl
- [IMPROVED] function to initialize the grid from pypowsybl has now a 
  basic documentation.

[0.10.3] 2025-04-28
----------------------
- [FIXED] remove deprecated use of numpy<2 function in LightSimBackend
- [FIXED] the "copy.deepcopy" of a lightsim2grid backend does not crash anymore 
  (see issues #36 and #97)
- [FIXED] an issue that could lead to a "segfault" if the "runpf" method of
  `LightSimBackend` was called first with is_dc=True and then with is_dc=False
- [IMPROVED] compat with grid2op 1.11.0
- [IMPROVED] now test proper compilation on clang 20 (was limited to clang 18 before)

[0.10.2] 2025-03-07
----------------------
- [FIXED] an error when changing of bus one of the slack (did not trigger the 
  recompute of pv bus ids)
- [FIXED] an issue when turning off a generator: it was still declared as "slack"
  if it was one.
- [FIXED] could not disconnect a generator when it was a slack bus
- [FIXED] voltage was -1 instead of 0 for disconnected elements (load, generator, storage units etc.)
- [ADDED] an option in `LightSimBackend` automatically disconnect load and generators
  if they are not in the main connected component.
- [IMPROVED] refactoring of the c++ side container element to reduce
  code (for "one end" elements such as loads, generators, static generators and shunts)

[0.10.1.post1] 2025-02-xx
----------------------------
- [FIXED] compatibility issue with pypowsybl 1.10.0 version
  ("rho" attribute is now computed directly by pypowsybl in the trafo dataframe).
  
[0.10.1] 2025-01-04
----------------------------
- [FIXED] some timings on the benchmarks were not measured at the right time
- [ADDED] more benchmarks especially for DC powerflow
- [ADDED] a `dcpf` function that can replace the pandapower `dcpf` interal function
- [IMPROVED] benchmark on the documentation
  (clarity of what is done)
- [IMPROVED] consistency of the names and measured times accross the different benchmarks

[0.10.0] 2024-12-17
-------------------
- [BREAKING] disconnected storage now raises errors if some power is produced / absorbed, when using legacy grid2op version,
  you can retrieve the previous behaviour by initializing the `LightSimBackend` with
  `backend = LightSimBackend(..., stop_if_storage_disco=False)`
- [BREAKING] with the new `detachment_is_allowed` feature in grid2op, the kwargs `stop_if_load_disco`,
  `stop_if_gen_disco` (and `stop_if_storage_disco`) are now optional. They are set up from the 
  call to `grid2op.make(...)` and are erased by the `allow_detachment` kwargs. In other words,
  you don't need to set `stop_if_load_disco`, `stop_if_gen_disco` or `stop_if_storage_disco`. It is 
  automatically set by `grid2op.make(..., allow_detachment=XXX)` to have the correct bahaviour.
- [FIXED] an issue with the storage units (when asking it to produce / consume 
  but deactivating them with the same action the grid did not diverge)
- [IMPROVED] add the grid2op "detachement" support (loads and generators are allowed
  to be disconnected from the grid)
- [ADDED] a kwargs `stop_if_storage_disco` to control (in legacy grid2op version) the behaviour 
  of the backend when a storage unit is disconnected.

[0.9.2.post2] 2024-11-29
--------------------------
- [FIXED] The attribute `can_output_theta` (of base `Backend` class)
  was not set to `True` if using the pypowsybl loader.
- [FIXED] the github CI to work properly on many linux buit image
- [IMPROVED] build on python 3.13

[0.9.2.post1] 2024-11-28
--------------------------
- [FIXED] There is still a bug with the pypowsybl 1.8.1 version with the 
  tap changer ratio (unconsistency between what needs to be done and the 
  actual documentation). The fix is to set the const variable `PP_BUG_RATIO_TAP_CHANGER`
  to be at least 1.9.0, otherwise results are wrong.
  
[0.9.2] 2024-10-18
--------------------------
- [ADDED] support loading a grid when everything is NOT on the same bus
  (`topo_vect` used to be wrong in this case). This is especially usefull
  for grid loaded with `pypowsybl`
- [ADDED] a file benchmarking the timings for running powerflow on different
  grid sizes.
- [UPDATED] urls to match the new repo location
- [UPDATED] urls to match new grid2op location

[0.9.1] 2024-09-30
--------------------------
- [FIXED] a bug due to wrong type (in a numpy array) for the element name which lead in turn 
  to a fail assertion (equality between two numpy arrays returning a bool and not an array)
- [FIXED] a bug when init a grid from pypowsybl: the wrong value was used for trafos `h` (double)
- [FIXED] a bug when init a grid from pypowsybl: wrong values for `_ls_to_orig` and `_orig_to_ls`
  was set (and later used)
- [FIXED] yet another bug when init a grid from pypowsybl: the voltage in kV (not in pu)
  could be set due to "wrong" labelling of the bus ids
- [FIXED] yet another bug when init a grid from pypowsybl: the ratio of the transformers 
  sent in lightsim2grid did not take into account the "`rated_u1` `rated_u2`" on both side 
  (only used on one side)
- [FIXED] yet another bug when init a grid from pypowsybl: the ratio of the transformers 
  sent in lightsim2grid did not take into account the ratio in the  `pypow_net.get_ratio_tap_changers()`
- [ADDED] a method for the `ContingencyAnalysisCPP` class that returns, for all contingencies
  in the contingency list, which will be simulated and which causes the grid to be disconnected.
- [ADDED] it is now possible to use "one substation" (voltage level) pypowsybl side is
  one substation in lightsim2grid.
- [IMPROVED] removing a weird `1j * h_` when initializing powerlines and transformers. This was 
  part of a pandapower "hack" which is not present anymore (see 
  https://github.com/Grid2Op/lightsim2grid/issues/88#issue-2443299039)

[0.9.0] 2024-07-29
--------------------------
- [BREAKING] installing pandapower lightsim2grid does not require anymore to install
  pandapower (you can initialize `GridModel` with pypowsybl or pandapower if you want). To make it both
  cleaner and clearer the function `lightsim2grid.gridmodel.init` has been removed.
  Please use `lightsim2grid.gridmodel.init_from_pandapower` or 
  `lightsim2grid.gridmodel.init_from_pypowsybl` from now on
- [BREAKING] the previous `gridmodel.get_ptdf()` function was wrongly labelled with the
  "solver" bus id and not the `gridmodel` bus id which could cause issue when it was computed 
  on some grid configuration. It has now been fixed (so the `gridmodel.get_ptdf` returns the
  proper things). If you want the previous behaviour, you need to use `gridmodel.get_ptdf_solver()`
- [BREAKING] similarly, `gridmodel.get_Ybus()`, `gridmodel.get_dcYbus()`, `gridmodel.get_Sbus()`
  and `gridmodel.get_dcSbus()` now return things in the `gridmodel` bus ordering. For the previous
  behaviour you can use `gridmodel.get_Ybus_solver()`, `gridmodel.get_dcYbus_solver()`,
  `gridmodel.get_Sbus_solver()` and `gridmodel.get_dcSbus_solver()`
- [BREAKING] the more rational logic above also extends to all the functions listed in the 
  table below:

===============================    ===================================================
Function with behaviour change      Name of the new function having the same behaviour
===============================    ===================================================
gridmodel.get_ptdf()                gridmodel.get_ptdf_solver()
gridmodel.get_Ybus()                gridmodel.get_Ybus_solver()
gridmodel.get_dcYbus()              gridmodel.get_dcYbus_solver()
gridmodel.get_Sbus()                gridmodel.get_Sbus_solver()
gridmodel.get_dcSbus()              gridmodel.get_dcSbus_solver()
gridmodel.get_pv()                  gridmodel.get_pv_solver()
gridmodel.get_pq()                  gridmodel.get_pq_solver()
gridmodel.get_slack_ids()           gridmodel.get_slack_ids_solver()
gridmodel.get_slack_ids_dc()        gridmodel.get_slack_ids_dc_solver()
gridmodel.get_slack_weights()       gridmodel.get_slack_weights_solver()
gridmodel.get_V()                   gridmodel.get_V_solver()
gridmodel.get_Va()                  gridmodel.get_Va_solver()
gridmodel.get_Vm()                  gridmodel.get_Vm_solver()
gridmodel.get_J()                   gridmodel.get_J_solver()
gridmodel.get_Bf()                  gridmodel.get_Bf_solver()
===============================    ==================================================

- [FIXED] the `change_solver` in the `ContingencyAnalysis` did not work correctly.
  More specifically the solver type used might not be correct if changed which could 
  lead to wrong Ybus being passed to the solver.
- [FIXED] some compatibility mode with python `3.7`
- [FIXED] a bug when "turned off" generator were not PV (slack was 
  "turned off" when its target P was 0. But still the slack so ends up producing something...)
- [FIXED] (consistency with pandapower) when an intial powerflow is run
  to initialized an AC powerflow, the initial voltages are 1 pu (and 
  not `gridmodel.get_init_vm_pu()` as previously).
- [FIXED] `gridmodel.get_ptdf()` now have the 
  normal "gridmodel" bus id representation and not the "solver" bus ordering.
- [FIXED] `gridmodel.get_lodf()` issue wrong results in case of some
  topological modification
- [FIXED] calls to methods such as `gridmodel.get_pv` or `gridmodel.get_V` 
  or `gridmodel.get_Ybus` could lead to severe crashes (segmentation fault)
  on some (rare) cases. Now an exceptions should be thrown in these cases.
- [FIXED] basic backward compatibility is ensured and tested for legacy grid2op >= 0.9.1.post1
  Not all features are tested and only 1.x versions are tested 
  (ie 1.1 or 1.2 but not 1.2.1, 1.2.2, 1.2.3 etc.) and only for python 3.11
- [FIXED] a bug when using `LightSimBackend` with some old (but not too old) grid2op
  versions.
- [FIXED] various compatibility bugs when using old grid2op versions.
- [ADDED] it is now possible to deactivate the support for shunts by 
  subclassing the LightSimBackend class and setting the `shunts_data_available`
  to `False`
- [IMPROVED] in the `ContingencyAnalysis` class, the underlying cpp model will now
  perform an initial powerflow.
- [IMPROVED] distributed wheels are now compiled (whenever possible) with numpy 2. 
  This makes them compatible with both numpy 1.x.y and numpy 2.z.t versions.
- [IMPROVED] tests are now performed when lightsim2grid is compiled with 
  the latest clang (18) and gcc (14) versions on the CI using python 3.11

[0.8.2.post1] 2024-04-xx
--------------------------
- [FIXED] a "forward compatibility" issue with grid2op 1.10.2
  (due to wrong usage of some internal classes when loading a pandapower grid)

[0.8.2] 2024-04-22
--------------------
- [FIXED] CI was broken after migration to artifact v4, set it back to v3 
  (and make the names of the folder clearer)
- [FIXED] CI when using latest pandapower version (2.14) which broke some previous tests
- [ADDED] the computation of the LODF (line outage distribution factor) in 
  lightsim2grid
- [ADDED] some convenience functions to retrieve in a vectorized way the 
  buses to which each elements of a given container is connected 
  (*eg* `gridmodel.get_lines().get_bus_from()`)
- [ADDED] more binaries (windows `arm64` and macos `arm64`)
- [IMPROVED] remove some compilation warnings for clang
- [IMPROVED] possibility to specify generator used as slack by its name when initializing
  from `pypowsybl`.
- [IMPROVED] removing some warnings when grid2op is not installed
  (it should not raise any warning as lightsim2grid does not require grid2op)

[0.8.1] 2024-03-26
--------------------
- [FIXED] a bug with shunts when `nb_busbar_per_sub` >= 2
- [FIXED] some bugs preventing backward compatibility
- [FIXED] an issue in the computation of gen_q when intialized with pypowsybl
  (some overflow cpp side leading to infinite number in gen_q)
- [FIXED] a bug in the "containers" cpp side (wrong bus was assigned)
  when elements was disconnected, which lead to wrong computations for 
  time series or contingency analysis.
- [FIXED] another bug in ContingencyAnalysis (cpp side) leading to wrong computation
  when a powerline was disconnected
- [FIXED] some broken imports when grid2op was not installed
- [FIXED] missing "typing_extension" as required when installation
- [ADDED] some information of compilation directly in the cpp module
- [ADDED] some information of compilation available in the python `compilation_options`
  module python side
- [ADDED] some convenient methods for `ContingencyAnalysis` python side (most 
  notably the possibility to initialize it from a `LightSimBackend` and to
  change the topology of the grid)
- [ADDED] a "reward" module in lightsim2grid with custom reward
  based on lightsim2grid.
- [ADDED] a class `N1ContingencyReward` that can leverage lightsim2grid to 
  assess the number of safe / unsafe N-1.
- [IMPROVED] time measurments in python and c++
- [IMPROVED] now test lightsim2grid with oldest grid2op version
- [IMPROVED] speed, by accelerating the reading back of the data (now read only once and then
  pointers are re used)
- [IMPROVED] c++ side avoid allocating memory (which allow to gain speed python side too)
- [IMPROVED] type hinting in `LightSimBackend` for all 'public' methods (most 
  notably the one used by grid2op)
- [IMPROVED] now the benchmarks are more verbose (detailing some compilation options)

[0.8.0] 2024-03-18
--------------------
- [BREAKING] now able to retrieve `dcSbus` with a dedicated method (and not with the old `get_Sbus`).
  If you previously used `gridmodel.get_Sbus()` to retrieve the Sbus used for DC powerflow, please use
  `gridmodel.get_dcSbus()` instead.
- [DEPRECATED] in the cpp class: the old `SecurityAnalysisCPP` has been renamed `ContingencyAnalysisCPP`
  (you should not import it, but it you do you can `from lightsim2grid.securityAnalysis import ContingencyAnalysisCPP` now)
- [DEPRECATED] in the cpp class: the old `Computers` has been renamed `TimeSerieCPP`
  (you should not import it, but it you do you can `from lightsim2grid.time_serie import TimeSerieCPP` now)
- [FIXED] now voltage is properly set to 0. when shunts are disconnected
- [FIXED] now voltage is properly set to 0. when storage units are disconnected
- [FIXED] a bug where non connected grid were not spotted in DC
- [FIXED] a bug when trying to set the slack for a non existing genererator
- [FIXED] a bug in init from pypowsybl when some object were disconnected. It raises
  an error (because they are not connected to a bus): now this function properly handles
  these cases.
- [FIXED] a bug leading to not propagate correctly the "compute_results" flag when the 
  environment was copied (for example)
- [FIXED] a bug where copying a lightsim2grid `GridModel` did not fully copy it
- [FIXED] a bug in the "topo_vect" comprehension cpp side (sometimes some buses 
  might not be activated / deactivated correctly)
- [FIXED] a bug when reading a grid initialize from pypowsybl (trafo names where put in place 
  of shunt names)
- [FIXED] read the docs was broken
- [FIXED] a bug when reading a grid from pandapower for multiple slacks when slack 
  are given by the "ext_grid" information.
- [FIXED] a bug in "gridmodel.assign_slack_to_most_connected()" that could throw an error if a 
  generator with "target_p" == 0. was connected to the most connected bus on the grid
- [FIXED] backward compat with "future" grid2op version with a 
  better way to copy `LightSimBackend`
- [ADDED] sets of methods to extract the main component of a grid and perform powerflow only on this
  one.
- [ADDED] possibility to set / retrieve the names of each elements of the grid.
- [ADDED] embed in the generator models the "non pv" behaviour. (TODO need to be able to change Q from python side)
- [ADDED] computation of PTPF (Power Transfer Distribution Factor) is now possible
- [ADDED] (not tested) support for more than 2 busbars per substation
- [ADDED] a timer to get the time spent in the gridmodel for the powerflow (env.backend.timer_gridmodel_xx_pf)
  which also include the time 
- [ADDED] support for more than 2 busbars per substation (requires grid2op >= 1.10.0)
- [ADDED] possibility to retrieve the bus id of the original iidm when initializing from pypowsybl 
  (`return_sub_id` kwargs). This is a "beta" feature and will be adressed in a better way
  in a near future.
- [ADDED] possibility to continue the grid2op 'step' when the solver converges but a load or a 
  generator is disconnected from the grid.
- [IMPROVED] now performing the new grid2op `create_test_suite` 
- [IMPROVED] now lightsim2grid properly throw `BackendError`
- [IMPROVED] clean ce cpp side by refactoring: making clearer the difference (linear) solver
  vs powerflow algorithm and move same type of files in the same directory. This change
  does not really affect python side at the moment (but will in future versions)
- [IMPROVED] CI to test on gcc 13 and clang 18 (latest versions to date)
- [IMPROVED] computation speed: grid is not read another time in some cases.
  For example, if load and generators do not change, then Sbus is not
  recomputed. Likewise, if the topology does not change, then the Ybus 
  is not recomputed either see https://github.com/Grid2Op/lightsim2grid/issues/72

[0.7.5.post1] 2024-03-14
-------------------------
- [FIXED] backward compat with "future" grid2op version with a 
  better way to copy `LightSimBackend`
  
[0.7.5] 2023-10-05
--------------------
- [FIXED] a bug in DC powerflow when asking for computation time: it was not reset to 0. when
  multiple powerflows used the same solver
- [FIXED] a bug in AC and DC powerflow when shunts had active values
- [ADDED] possibility to initialize a powergrid based on pypowsybl 
  see https://github.com/Grid2Op/lightsim2grid/issues/53
- [ADDED] some more algorithm to perform powerflow: Fast Decoupled Powerflow (in BX and XB variant)
  see https://github.com/Grid2Op/lightsim2grid/issues/63
- [ADDED] build lightsim2grid for python 3.12
- [ADDED] support for non distributed slack but multiple slack buses
  see https://github.com/Grid2Op/lightsim2grid/issues/50 (ONLY FOR AC powerflow)
- [IMPROVED] now shipping `src` and `eigen` directory in the source of 
  lightsim2grid to allow their installation if wheels are not provided.
- [IMPROVED] in the underlying cpp GridModel powerlines can now have 2
  different values for the `h` parameters (`h_or` and `h_ex`).
- [IMPROVED] now lightsim2grid is able to load a pandapower network with non
  contiguous non starting at 0 bus index

[0.7.3/4] 2023-08-24
--------------------
- [FIXED] a bug where, when you disconnect a load (or gen), the next action cannot be performed
  if it modifies the load (or gen), because you "cannot change the value of a disconnected load (or gen)"
- [FIXED] read-the-docs template is not compatible with latest sphinx version (7.0.0)
  see https://github.com/readthedocs/sphinx_rtd_theme/issues/1463
- [IMPROVED] initialize the underlying "PandaPowerBackend" without numba
- [IMPROVED] grid2op import to be more compliant with renaming of uppercased file names
- [IMPROVED] decoupling of the PandapowerBackend class and the class "internally" used by LightSimBackend
  when loading the grid. This caused some issue, *eg* https://github.com/Grid2Op/grid2op/issues/508

[0.7.2] 2023-06-06
--------------------
- [FIXED] a bug in the `init` function that caused issue when importing a grid with multiple slack
  on some cases
- [FIXED] some bugs in the "SecurityAnalysis" and "TimeSerie" modules especially in DC mode.
- [FIXED] a bug in the DC comptuation: some "divergence" were not catched
- [FIXED] a bug in the "Computer" (cpp) class where the intial voltage could lead to generator not
  participating correctly to the voltage regulation (wrong output voltage level).
- [FIXED] a bug in the "set_bus" of shunt (wrong bus was assigned cpp side)
- [FIXED] an issue when slack bus is added from ext grid (wrong active power value - sign issue)
- [ADDED] support for the CKTSO linear solver (on linux), which is slightly faster than SparseLU, KLU and NICSLU
  (this requires a compilation from source)
- [ADDED] support for distributed slack bus in `LightSimBackend`
- [ADDED] support for "generator with p=0. do not participate in voltage regulation" in `LightSimBackend`
- [ADDED] support for the DC computation for "SecurityAnalysis" and "TimeSerie" modules
- [ADDED] support for DC powerline (in lightsim, they are still not handled in grid2op)
- [IMPROVED] now that multiple slacks is fully supported, the warnings when importing a grid with multiple slacks
  are irrelevant. They have been removed.
- [IMPROVED] the documentation on the "sovlers" part
- [IMPROVED] move the "how to compile" section of the readme in the documentation
- [IMPROVED] `SuiteSparse` is upgraded to version 5.13 (issue with build system based on cmake and BLAS for SuiteSparse >= 6.0)
- [IMPROVED] upgrade to eigen `3.4.0` (stable release)

[0.7.1] 2023-01-11
---------------------
- [BREAKING] drop support for numpy version < 1.20 (to be consistent with grid2op)
- [FIXED] a compatibility issue with grid2op 1.7.2 (missing another backend attribute
  when the environment is copied) see https://github.com/rte-france/Grid2Op/issues/360
- [FIXED] now an error if thrown if the bus indexes in the pandapower grid are not contiguous
  or do not start at 0 (thanks Roman Bolgaryn for spotting this issue)
- [ADDED] automatic build for python 3.11
- [ADDED] support for numpy >= 1.24 (some deprecation *eg** np.str and np.bool are removed)

[0.7.0.post1] 2022-06-20
-------------------------
- [FIXED] a compatibility issue with grid2op 1.7.1 (missing a backend attribute
  when environment is copied)

[0.7.0] 2022-05-30
---------------------
- [ADDED] improved time measurments
- [ADDED] Possibility to set, at creation time, the type of solver used, number
  of iterations and precisions with 
  `LightSimBackend(max_iter=..., tol=..., solver_type=...)`
- [IMPROVED] scripts to load the pandapower grid (json format)
- [IMPROVED] update the automatic tests on more recent compilers.

[0.6.1.post2] 2022-02-08
-------------------------
- [FIXED] add support for python 3.10 now that scipy does (and add proper tests in CI)

[0.6.1.post1] 2022-02-02
-------------------------
- [FIXED] support for python3.7 (and add proper tests in CI)

[0.6.1] 2022-02-01
--------------------
- [BREAKING] the behaviour of the `newton_pf` function is not 
  consistent with pandapower default concerning distributed slack.
- [FIXED] an issue in the distributed slack case spotted by pandapower team 
  thanks to them (see https://github.com/e2nIEE/pandapower/pull/1455)
- [IMPROVED] lightsim2grid will now use the single slack algorithm if the 
  grids counts only one slack bus (performance increase)

[0.6.0] 2021-12-17
-------------------
- [BREAKING] change the interface of the `newton_pf` function to reflect pandapower change in their
  latest version (arguments `ref` has been added). You can still use the old `newton_pf` function, with the
  old signature by importing `newtonpf_old` instead or explicitly importing the new one by importing `newtonpf_new`
- [BREAKING] `SecurityAnalysis` now also returns the active flows when calling `security_analysis.get_flows()`
- [BREAKING] change the file names (python side) to be compliant with pep 8. You can no longer
  do things like `from lightsim2grid.LightSimBackend import LightSimBackend` change it to
  `from lightsim2grid import LightSimBackend` (preferred method)
- [BREAKING] change the file names (python side) to be compliant with pep 8. You can no longer
  do things like `from lightsim2grid.initGridModel import init` change it to
  `from lightsim2grid.gridmodel import init` (preferred method) (same for `GridModel` class)
- [FIXED] a bug that lead to the wrong computation of the dc powerflow in case of `sn_mva != 1.` and phase shifters.
- [FIXED] bug preventing to use the NICSLU linear solver in the `GridModel`
- [FIXED] compilation warnings on clang (missing virtual destructor, unused variables, etc.)
- [FIXED] a bug in the `SecurityAnalysisCPP`: when it diverges for some contingencies, the others were not simulated properly.
- [FIXED] `LightSimBackend` now contains members for `shunts` and `***_theta` as it does for the other quantities. This improves the consistency, but most importantly
  fixes some bugs when used in earlier grid2op versions
- [ADDED] possibility to compute the active flows using the `BaseMultiplePower` 
- [ADDED] possibility to change linear solver used when performing a DC solver
- [ADDED] possibility to make powerflow with distributed slack bus (only for newton raphson at the moment)
- [ADDED] access (read only) to the element of a lightsim2grid grid with the `get_XXX` (*eg* `get_loads()`) methods (see documentation)
- [ADDED] direct access to the solver used in the grid model python side
- [ADDED] unittest in circleci.
- [ADDED] all kind of solvers based on different linear solvers (Eigen sparse LU, KLU or NICSLU) for Newton Raphson and
  DC approximation (9 solvers in total)
- [IMPROVED] use of `steady_clock` to retrieve the ellapse time c++ side
- [IMPROVED] refactoring of the c++ part to use template mecanism instead of inheritance for the
  Newton Raphson and DC solvers.
- [IMPROVED] `GridModel` now contains two different solvers, one for AC powerflow and one for DC powerflow.
- [IMPROVED] error message in the solver are now embedded in an Enum instead of being integers, for better readibility.
- [IMPROVED] error message when the powerflow diverge (error are read from c++ now)

[0.5.5] 2021-11-10
-------------------
- [ADDED] possibility to perform dc powerflow
- [ADDED] a class to compute flows on whole time series when the Ybus does not change (see `TimeSerie`)
- [ADDED] a class to compute flows on multiple contingencies, when Sbus does not change (see `SecurityAnalysis`).
- [IMPROVED] running speed of Newton Raphson solvers with better filling of sparse matrices
- [IMPROVED] upgrade to SuiteSparse `v5.10.1`
- [IMPROVED] upgrade to eigen `3.4.0` (stable release)
- [IMPROVED] clean the compilation warnings on microsoft windows (force the conversion from
  `Eigen::EigenBase<Derived>::Index` to `int` using `static_cast`)
- [IMPROVED] add the proper optimization flag for windows (`/O2` instead of `-03` on linux / macos)
- [IMPROVED] high performance gain when topology is not changed between steps (gain obtained by 
  reusing the previous Ybus)

[0.5.4] 2021-08-20
------------------
- [FIXED] a bug for static generator (wrong signed convention were used in some part of the c++ code). This has
  no impact at all for provided grid2op environments.
- [FIXED] An issue where the backend could get "stuck" in a wrong state because of the way the Vinit was computed (see
  `Issue 30 <https://github.com/Grid2Op/lightsim2grid/issues/30>`_)
- [ADDED] experimental support for the `NICSLU` linear solver (requires a proper license and library, see
  https://github.com/chenxm1986/nicslu for more information. Support does not include multi threaded at the moment).
- [IMPROVED] minor performance improvements for the solvers based on Newton Raphson (faster filling of the Jacobian
  matrix after the first iteration)

[0.5.3] 2021-08-11
-------------------
- [FIXED] minor issues in the benchmark (some time measurments were wrong)
- [ADDED] lightsim2grid package now can be distributed on pypi
- [ADDED] compilation of SuiteSparse using cmake
- [ADDED] compatibility with the KLU linear solver on windows based systems.
- [IMPROVED] the package should now be available on pypi

[0.5.2] 2021-07-26
-------------------
- [FIXED] `GridModel` now properly throw "out_of_range" exception when trying to change the bus of non existing
  elements
- [FIXED] wrong units were displayed for the iterators for lines and transformers.
- [ADDED] now able to retrieve the powerlines parameters python side.
- [IMPROVED] more explicit error messages when the building of the `Ybus` matrix fails.
- [IMPROVED] now the solver is not reset when using the `backend._grid.check_solution`
- [IMPROVED] upgrade SuiteSparse to version `v5.10.1`
- [IMPROVED] upgrade eigen to version `3.4-rc1`

[0.5.1] 2021-04-09
-------------------
- [FIXED] yet another compilation issue with clang (see
  `Issue 22 <https://github.com/Grid2Op/lightsim2grid/issues/22>`_)
- [ADDED] circleci to check compilation for gcc
- [ADDED] circleci to check compilation for clang
- [ADDED] circleci to check compilation for msvc
- [ADDED] function to read the voltage angle from the backend
- [ADDED] compatibility with grid2op 1.5.0 (up to an issue with the storage units)

[0.5.0] 2021-03-01
-------------------
- [FIXED] a compilation issue on macos
- [FIXED] a compilation issue on windows (missing import of vector in `DataConverter.h`)
- [FIXED] an import issue (with `lightsim2grid.SolverType`)
- [FIXED] a bug that lead to the wrong computation of the ratio of the trafo when the tap on hv side.
- [FIXED] wrong timing was measured in the "solver powerflow time" of pandapower in the benchmarks
- [FIXED] a broken handling of shunt modification (wrong bus was assigned)
- [FIXED] an issue in `LightSimBackend.copy` that prevent the copied environment from being reset.
- [FIXED] errors are now raised when pandapower grid cannot be converted in lightsim2grid (*eg.* when
  unsupported elements are present)
- [ADDED] a variant of the Gauss Seidel method which does the update in a "synchronous" fashion
- [ADDED] a function that, given a complex vector is able to check kicchoff's law violation.
- [ADDED] Support for phase shifter (modeled as trafo with an extra parameter `shift`)
- [ADDED] Experimental support for `sn_mva` pandapower parameter.
- [UPDATED] github issue template
- [IMPROVED] warnings are issued when some of the pandapowergrid attributes have been automatically replaced
  when converting to / from pandapower

[0.4.0] - 2020-10-26
---------------------
- [ADDED] the Gauss Seidel method for AC powerflow is now available
- [ADDED] possibility to change easily the solver types from python side

[0.3.0] - 2020-10-06
-------------------------
- [ADDED] Support for pickle for the lightsim Backend.
- [ADDED] LightSim should now be compatible with windows (implementation of a powerflow mode without
  using the SuiteSparse KLU linear solver but rather the Eigen SparseLU one)
- [ADDED] start of the documentation.

[0.2.4] - 2020-08-20
--------------------
- [FIXED] issue for copying environment

[0.2.3] - 2020-08-03
--------------------
- [UPDATED] consistent behaviour between grid2op.PandaPowerBackend and LightSimBackend for action that
  set the bus of only one extremity of a powerline.
- [ADDED] compatibility with grid2op 1.2.0

[0.2.2] - 2020-06-25
---------------------
- [UPDATED] removing the `-march=native` that causes some difficulty for some compilers
- [ADDED] compatibility with grid2op 1.0.0

[0.2.1] - 2020-06-xx
--------------------
- [FIXED] update of the `topo_vect` attribute in class `LightSimBackend` when reset.
- [ADDED] a github issue template

[0.2.0] - 2020-06-15
--------------------
- [ADDED] the changelog
- [FIXED] the import of files when elements where not in service
- [FIXED] a bad catch of a divergence in the solver
- [IMPROVED] the speed to apply the actions
- [FIXED] tests for the backend in grid2op and here are not identical without (too much) duplicates
