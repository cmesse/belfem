# The temperature tie acts in the equations; a tape on the rotation axis is refused by name

**Date:** 2026-12-26
**Purpose:** The two leftovers of DR-214: ( 1 ) show that the temperature tie over a period changes a result and survives a
restart, and test two refusals; ( 4 ) a tape with a corner on the axis of a rotational period.
**Module:** `tests/fem`, `src/mesh` ( `append_thin_shell_facets` ), `src/fem/kernel` ( `DofData` ), documents
**AIs involved:** Claude Opus 5.6 ( plan, code, tests, runs ). Plan jury and code jury, blind: Fable ( Claude agent ), Codex
`gpt-6.3-astra`/high, Grok `grok-4.7`/high. Check of the fixes: `gpt-6.3-astra`/high. Language sweep: `gpt-6-luna`/medium.
**Status:** Leftover ( 1 ) done. Leftover ( 4 ): refusal, fixture and guide; Christian ruled that this
closes DR-214. Live register 11, archive 208.
**Verification:** Sandbox `/tmp/belfem_coating`, release/Blaze and debug/Armadillo: `ctest` 19 of 19 in both, with `femmpi` on 2
and 4 ranks; `test_fem` 13 of 13 whole runs in release. Afterwards one line changed ( the bit set is freed earlier ); the three
fem suites passed again in both. Deliberate breaks: tie off, tie with weight 0.999, no check of the pair table, no check of the
axis each fail the intended test; without the check for a chain of pairs the solver ends with a segmentation fault.
**Exchange:** `tmp/ai_exchange/review_period_axis_*.md`. Plan: `todo/closed/periodic_thin_shell_tie.md`, section 6c.

## Summary

A wire mesh of eight identical layers has no special plane. If a heater moves by one layer, the temperature field must move with
it. It does, within 1e-9 K in the test and 1e-13 K as measured with a shift of three layers. With the tie off the test fails;
on another wire mesh the mismatch over the period was 1.86 K after 10 ms without the tie and 0 with it. A run interrupted after
three steps and resumed agrees with the uninterrupted one to 1e-13 K, on 1, 2 and 4 ranks. Dumps of 1 rank resumed on 4, of 4 on
1 and of 4 on 4: temperature norm and voltage equal to 13 digits.

`tapestack3d` to 60 ms, with and without the tie: voltage 1.7e-7 relative apart, temperature less than 1e-6 K. The stack is
heated evenly along the period, so nothing should move there.

## The axis

The first draft of the plan wanted to lift the refusal. Codex pointed out that `SimplicialComplex::create_complex` removes every
slave node, and a node on the axis is its own slave. A prototype in the sandbox showed the consequence: a tape driven with 1 A
runs to the end with a loss of 1e-35 W. The same tape without terminals in a field ramp works ( loss 9.5 % below the formula of
a round disk on 64 nodes ), but its saved mesh does not load again. A treatment of the axis belongs in the closed core. The
refusal stays, names the cause, and now looks at every node of every tape; before, it saw only edges in a period plane.

## Found on the way

- The segmentation fault of 2026-12-21 after a refusal ( 4 of 13 runs ) did not come back: address sanitizer, 15 runs with
  scribbled memory, 13 whole runs. Its cause is not known.
- `load_memdump` needs the currents to be set first. Otherwise the magnetic matrix has one column: an assertion in debug, a
  rejected step in release. `belfem.cpp` has the right order; only a new driver can get it wrong.
- Several tests ( `GhostSwitch`, `AdmissionRefusals`, `PenaltyUnits` ) write to fixed names in the shared temporary directory, so
  two runs of `test_fem` on one machine disturb each other. Not changed.
- Rule of Christian: a parallel test that has not passed on four ranks has not passed. It is in `CLAUDE.md`.
