# The magnetic step test compares the work of the residual with the loss

**Date:** 2026-12-26
**Purpose:** DR-222: a step accepted at a relative residual of 1e-7 could take most of its dissipated energy from the residual.
**Module:** `src/fem/kernel` ( `Controller`, `SolverData` ), `src/fem/maxwell` ( background field ), `src/io`, tests, input contract
**AIs involved:** Claude Opus 5.6 ( measurements, plan, code, runs ). Plan jury and code jury, blind: Fable ( Claude agent ), Codex
`gpt-6.3-astra`/high, Grok `grok-4.7`/high. Three checks of the fixes and the comment sweep: `gpt-6.3-astra`. Language: `gpt-6-luna`/medium.
**Status:** Done, DR-222 struck.
**Verification:** Sandbox `/tmp/belfem_coating`, release/Blaze and debug/Armadillo: `ctest` 19 of 19 in both, the parallel suites on 2 and 4 ranks;
`EnergyTolerance.*` also on 1, 2 and 4 ranks. Seven deliberate breaks, each noticed by the intended test ( fallback removed, limit removed, no waiver,
plain sum of the two parts, no 2D check, `stoi`, wrong direction component ). Deck runs in the table below.
**Literature References:** Bathe 2016, §8.4.4, Eq. 8.121; Belytschko et al. 2014, Eq. 6.3.64 ( both with the last increment )
**Exchange:** `tmp/ai_exchange/review_energy_{convergence,code,fix,fix2,fix3,comments,docs}*.md`. Plan: `todo/closed/energy_convergence_measure.md`.

## Summary

ε = ‖Ax−b‖/‖b‖ runs over all rows. In `disk_ramp` at 1.1 s the potential rows of the air have ‖b‖ = 1.2e4, the edge rows of the
superconductor 2.9e-4 with ‖r‖ = 9.3e-4: at ε = 1e-7 the superconductor is not solved. Up to 1.18 s the accepted steps dissipated 437 J, of
which 406 J came from the residual. The 984 J of the register ( older binary, full deck ) was not rerun.

The work of the residual on the state, W = |Σ x·r| over node dofs plus the same over the others, is the energy that the residual adds in the
step. W over the dissipation is close to the relative error of the loss. A state that meets `tolerance` is now accepted only if this ratio is
at most `energy tolerance` ( 1e-3 ).

| deck, 1e-7 with the test against 1e-11 without | loss error | iterations |
|---|---|---|
| `disk_ramp`, full 2 s: 30.94 against 30.92 J, bound 87 J | 6.7e-4 | 1390 / 1256 |
| `disk_ramp` to 0.3 s ( also on 4 ranks ) | 3.6e-5 | 246 / 245 |
| `tapestack2d_layered` to 0.9 s | 3.3e-4 | 232 / 233 |
| `disk_pulse` to 0.13 s | 4.1e-4 | 295 / 296 |

`tape_quench_usermat`, the deck with a residual floor, took 28 steps and 320 iterations with and without the test ( 90 minutes ).
`undulator2d` and `costheta`, which have no loss, are unchanged. No deck had a step above the limit.

## Rulings ( Christian )

Enforced, on by default, 0.1 %. A step that cannot reach it is accepted with a message, not cut. Voltages in decks without dissipation are
outside; the input reference says so. In 2D a background field with Bz ≠ 0 is an error. `get_reals` uses `to_real` like `get_real`.

## What the reviews and runs found

- All three code reviews: once an extra solve raised the residual above the target, the step could still be cut. Reproduced: 9 attempts for 6
  steps on a small deck. The controller now goes back to the first state that met the target and missed the limit, and waives the test.
- Astra, on that repair: temperature, counters and relaxation were not restored. They are now. Its last check found nothing above P2; the
  iteration budget is corrected. Left: after a fallback up to one solve too many counts against timestep growth.
- "No test when the loss is at round-off" ( proposed by all three, approved ) let an unsolved step through, whose loss is tiny as well: excess
  6248 in a test. Only a loss of exactly zero skips the test.
- The parallel logic held in every review: `dotQ` is summed on rank 0 only, so rank 0 decides and broadcasts.

## Found along the way

- A background field never worked on a 2D mesh: three components were assigned to a vector of two. Fixed, with a test of size and direction
  in the air.
- `Section::get_reals` read components with `std::stoi`: `0.7` became `0`. Its only caller is `direction`; both shipped decks use `0, 0, 1`.

## Not covered

A changed current with `min iterations : 0` ( Astra, medium-high confidence: the first measurement can mix the new current with old fields;
present before ). The exit on a stalled thermal field does not measure the magnetic residual again ( present before ).
