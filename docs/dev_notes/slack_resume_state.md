# α and `active_power_mismatch` in the outer loops' resume state

**Status note, not documentation.** One of the internal follow-ups of
`slack_handling_refactor.md` ("Out of scope", the last row). It describes an extension of
`OuterResumePoint` and the speed claim it rests on, which has to be measured before the
extension is worth its code. It is not part of the built documentation (`docs/*.rst`).

## Today

A solve resuming from another one (a batch row from the "n" solve, a whole-grid solve from
`LSGrid::set_outer_resume_point`) starts its outer loops from `OuterResumePoint`
(`OuterRowView.hpp`): the units held at a reactive limit or parked at a slack bound, the
SVCs switched on, the hvdc regimes, the tap and section positions, the active targets the
loops moved (`gen_target_p`, `storage_target_p`, with the input each had), and the voltages.

It does not hold:

- the share of the slack the solve ended with, α (`MultiSlack::slack_absorbed`), nor what
  the refactor will call `active_power_mismatch` (the part no unit could take);
- the targets of the units that will be able to join after the refactor and cannot today:
  loads and static generators (`can_join_slack` on four containers, step 2).

## The extension

Add α, `active_power_mismatch` and the targets of every unit that can join to the resume
state. A resumed solve then runs `prebalance_active_power` with them before its first
Newton: each unit starts at the target the seed left it plus its share of what the row
changes, rather than at its input target, so the `DistributedSlack` loop's first pass finds
little left to share.

It does **not** buy anything inside one Newton: the Newton re-derives α from the balance at
its own starting voltages (`NRSystem::calibrate_slack_absorbed`, `MultiSlack::absorb_balance`)
whatever value it is handed. The gain, if there is one, is in the outer loop: fewer passes,
and fewer Newton iterations on the first one.

## What to measure before writing it

Per the `fix-optimize-document` skill (A/B by instruction count or wall clock):

- the number of outer passes and of Newton iterations of a batch resumed from the "n"
  solve (`ScenarioSweep`, `ContingencyAnalysis` with `NROuterDist_*`), with and without the
  seeded targets, on a large real grid snapshot where the `DistributedSlack` loop moves
  many units;
- the same for a `TimeSeries` whose consecutive rows resume from each other.

If the first pass of the loop is already cheap there, the extension is not worth it.

## Questions it raises

- A row whose weights differ from the seed's (a unit tripped, a weight changed): α is a
  share per unit of weight, so it reads against the row's own total weight; the targets of
  the units the row removes are dropped, as `gen_input_p` already does for a changed input.
- `active_power_mismatch` of the seed: a starting value for the row's, or only reported?
  A row that changes nothing should end with the seed's.
- The resume state is plain data shared read-only by every worker; the new members keep it
  so (element-keyed vectors, NaN where nothing applies).
