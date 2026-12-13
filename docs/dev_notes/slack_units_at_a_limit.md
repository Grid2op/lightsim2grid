# Units that can join the slack, at one of their active limits

**Status note, not documentation.** One of the internal follow-ups of
`slack_handling_refactor.md` ("Out of scope", the at_min / at_max row): what to do with a
unit that can join the slack when it sits at, or is driven to, one of its active limits. It
records where that is decided today and what has to be settled; it changes no code. It is
not part of the built documentation (`docs/*.rst`).

## Where it is decided today

Three places, with three answers:

| where | what it does with a unit at a bound |
|---|---|
| the Newton (`MultiSlack`, `NR_*`) | nothing: the slack is shared by fixed weights, with no limit, so a unit can converge past `min_p_mw` / `max_p_mw`. The batches flag it afterwards (`GenPCheck`, `compute_physical_violations`) |
| the `DistributedSlack` outer loop (`DistributedSlackLoop`, `NROuter_*` / `NROuterDist_*`) | around a distributed-slack Newton, *parks* it: its weight goes to 0 for the next Newton, its target to the bound (`parked_`, `parked_high_`), and it is reported `AT_LOWER_BOUND` / `AT_UPPER_BOUND` in `res_slack_status`. A resumed solve parks it again (`_keep_parked`) |
| the pre-pass (`slack_redistribution::distribute`: the batches' `redistribute_slack`, `LSGrid::redistribute_active_power`, `consider_only_main_component`) | clamps its share to `[min_p, max_p]`, takes it out of the pool and re-shares the rest; never makes a unit cross 0 MW; *holds* the units it saturates at that bound (`slack_status`, on the grid: a held slack unit takes no share in the next Newton, the setters release it); when every unit of the Newton's slack saturates, keeps them all in it (`all_saturated`) and reports what no unit could take (`not_distributed_mw`) |

## What the refactor fixes, and what it leaves

The refactor makes `can_join_slack` the only membership and the weight a value
(`slack_handling_refactor.md`, "Who can join"): a unit parked at a bound is the loop's
state, never the grid's, and a weight of 0 in a row is a value, not a change of pattern.
`prebalance_active_power` becomes the one function the loop and the pre-pass both call.

It does not say which rule that function applies. The questions, to settle against
OpenLoadFlow's `DistributedSlack` loop and its `GenerationActivePowerDistributionStep`
before writing it:

1. **A unit already at a bound at the start of the solve**, in the direction the mismatch
   would push it: left out of the share before the first Newton, or given its share and
   parked by the loop's first pass? The two converge to the same point but not in the same
   number of Newton solves, and the pre-pass and the loop must agree.
2. **A unit beyond its bound at the start** (a set-point outside `[min_p, max_p]`): pulled
   back to the bound, left where it is and excluded, or excluded from participating at all?
   The pre-pass used to have an answer for one case only, a unit flagged "can participate"
   that a reference solve left beyond a limit carrying the excess as an overshoot. Step 2a
   of the refactor removed it: the bake holds such a unit at that limit (`slack_status`) and
   the pre-pass moves it from there, so the question is open for every unit.
3. **The 0 MW rule** ("we don't want to change the generation sign"): it is a bound of its
   own, at a value that is not one of the unit's limits. Whether a unit stopped at 0 counts
   as parked at a bound (and how `res_slack_status` reports it).
4. **Every unit saturated.** Today the pre-pass keeps them all in the slack, so a bound has
   to give in the Newton. With the new model, the rest could go to `active_power_mismatch`
   at `angle_ref_bus` instead, which reports it rather than hides it in one unit's
   violation. That is a change of answer, and it decides what `all_saturated` means.
5. **Reporting.** A unit the pre-pass saturates and one the loop parks should read the same
   in `res_slack_status`, whichever placed it there.
6. **Releasing.** The loop releases a parked unit when the mismatch reverses. The pre-pass
   has no second round. Whether a resumed row may release a unit its seed parked (today a
   unit kept parked by `_keep_parked` stays so for the whole first pass).

## Tests to write first

- A unit at its upper bound with a positive mismatch, a unit at its lower bound with a
  negative one, each solved by `NROuterDist_*` alone and by a batch row with
  `redistribute_slack`: same targets, same statuses.
- A unit set beyond its bound: the answer chosen for question 2, pinned.
- Every unit saturated, single solve and batch row: the answer chosen for question 4.
