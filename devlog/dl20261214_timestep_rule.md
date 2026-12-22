# The step control halves Δt only after a failed attempt ( DR-217, DR-216 )

**Date:** 2026-12-14
**Purpose:** `tape_with_contact_and_defect` did not finish: the controller cut Δt after accepted steps until the iteration count met
`target iterations`, although shorter steps saved hardly any iterations.
**Module:** `src/fem/kernel` ( `cl_FEM_Controller`, `fn_FEM_timestep_control.hpp` ), `tests/fem`, input contract, example decks
**AIs involved:** Claude Opus 5.5 ( primary ). Plan juries: round 1 Codex `gpt-6.3-astra`/high and Grok `grok-4.7`/high, rounds 2 and 3 the same two at xhigh
with Claude Fable 5.2 blind. Code jury: the same three seats. Review of the fixes: Codex `gpt-6.3-astra`/xhigh, Grok `grok-4.7`/xhigh. Mathematics and replays: two
other Claude sessions ( Lean, Maxima ). Comments swept by Codex `gpt-6.2-sol`/high, documents by `gpt-6.3-astra`/high.
**Status:** DR-216 closed. DR-217 open until the two long runs are read. DR-218 ( tolerances of the decks ) and the relaxation ramp ( R7 ) follow.
**Verification:** `make check` in a sandbox, release/Blaze and debug/Armadillo, 17 of 17 each, optional suites not built. After the last one-line change `test_fem` alone
again in both. Runs below.
**Literature References:** Messe et al. 2023 §4; Hairer et al. 1993 §III.5, Table 5.1 and Exercise 2
**Exchange:** `review_timestep_payoff`, `review_timestep_rule`, `review_timestep_grid`, `review_timestep_code`, `review_timestep_fixes` ( with `_fable` twins )

## Summary

The rule of Messe et al. 2023, §4 is back: Δt is halved after a failed attempt, kept after an accepted one, and grows if the step took fewer than half of the allowed
iterations. It had been in the controller for five days in December 2025 and was replaced without a recorded reason; code and documents cited the paper for the
replacement, a target count that the paper does not contain.

The controller now keeps the Δt it asks for ( the wish ) apart from the step it takes. The steps divide the way to the next save point or the end evenly, and none is
longer than twice the last one. Growth per step is at most 1.5, 1.5, 1.4, 1.2 and 1.1 at orders 1 to 5; at BDF5 it was 1.2, above the limit of 1.127 for steady growth.
`target iterations` prints a notice and has no effect; a later release refuses it ( Christian ). 17 decks dropped it.

## What the reviews changed

- The first plan, a veto on cuts that do not pay, failed in three versions. The plan jury's counterexamples were reproduced.
- **Trimming only the last step in front of a save point** gives 11, 1, 11, 1 and grows by 26 % per interval at BDF5 ( Codex ). Hence the even division.
- **A row of doublings after a very short step** ( all three code seats ): worst amplification 1e15 at BDF5 over 400 random starts. The wish is now at most twice the step
  taken: 61. The mathematics session had recommended this before; I had preferred the faster regrowth, which was wrong.
- **The segregated loop could run without end**: 14 thermal substeps of 3600 s miss the magnetic time by 1.4e-12 s. The last substep now lands on it.
- The review of the fixes found that a rounded last substep could discard the whole magnetic step ( Codex ), and that a restart with fixed steps kept a short step
  for good ( Grok ). Both fixed.
- A failure below the minimum step lifted the wish back to the minimum and allowed 15 doublings in a row ( Codex, replay by the Cohomologies session ). A failure
  now never raises the wish; at most three ratios above the growth limit follow each other.
- Not fixed: a step below 1e-12 s skips the thermal problem, and a 1e-10 s step does not move a clock beyond some days.

The amplification figures are searches with y' = 0, not bounds. The proof that the step cannot shrink without end is for an earlier version of the rule.

## Runs

| Run | Result |
|---|---|
| `tape_with_contact_and_defect` from 280 ms | past 319 ms, running; before: stuck at 286 ms. 300 ms with one failure and 364 solves; voltage at 290 ms +0.07 % against fixed 0.1 ms |
| `disk_ramp`, tolerance 1e-11 | 107 steps, 1150 solves, loss within 0.01 % of the reference; the old rule needs 425 solves per 100 ms |
| `costheta` | 705 solves, old rule 680; B within 0.75 % rms |
| `rutherford`, coarse mesh | 411 solves, old rule 417; the old rule overshoots the end time |
| `tapestack2d_racetrack` at 4.4 ms | 2780 solves, old rule 3161 |
| `tape_quench_usermat` at 1.67 ms | 130 solves, old rule 123; stopped, both rules stay near 0.05 ms |
| save interval 7 and 210 ms against fixed 2 ms ( DR-216 ) | B 4.0e-4, J 1.9e-3 rms, loss 0.3 % |
| two ranks against one | same steps, J within 3e-7 rms |

## Found on the way

- DR-218: `disk_ramp` and `disk_pulse` converge to a wrong loss at their shipped tolerance.
- DR-215: with MPI the excess in `dotQ` depends on the partition. `disk_ramp` writes half as much on two ranks as on one; the fields agree.

## Open

The reproducer through the fast phase and the rest of `tapestack2d_racetrack`; the tolerances of the decks; R7.
