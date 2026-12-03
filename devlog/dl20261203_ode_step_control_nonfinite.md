# ODE integrators: a right-hand side that is not finite, and a step-size floor

**Date:** 2026-12-03
**Purpose:** `RK45` and `DOP853` grew the step by 5 % when the error estimate was not a number, and accepted steps of
round-off size. Both now shorten the step and end with a status.
**Module:** `src/numerics/ode`, `tests/ode`
**AIs involved:** Claude Fable 5.2 (fix, tests); code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high

## Defect

- The step control read `tolb > 0` to choose between the error formula and a growth of 5 %. A stage outside the
  domain of the right-hand side makes `tolb` not a number; both comparisons are false, so the step grew by 5 % on
  each of up to 1000 attempts, the first derivative was kept, and the call returned `MAXIT` after 5001 (RK45) or
  11001 (DOP853) evaluations, also when the first derivative itself was not finite or the step length was fixed.
- Near a singular point the control shrank the step until the two solutions agreed to the last bit; the error was
  then exactly zero, the step was accepted, and a march crept on in steps of round-off size without end.

## Change

- First derivative not finite: `MAXIT` after one evaluation.
- Error estimate not finite: with a fixed step `MAXIT` after one attempt; with step control the step is halved.
- No step of ten units of round-off of `t` or less is attempted, except the last one up to `aTmax`: the call
  returns `MAXIT`. The factor ten is a choice, not from a source; a shorter step that would still advance `t` is
  given up.
- `Status::MAXIT` now reads "no step accepted: too many iterations, right-hand side not finite, or step below the
  resolution of t".

## Evidence

Eleven new tests on `y' = sqrt( 1 - t )`: shortening, fixed step, start outside the domain, stored step below
the floor, march to the end of the domain (each for RK45 and DOP853), and a trapped last step below the floor
(RK45). Five of the first six were run against the integrators before the change and failed (5001 and 11001
evaluations instead of 6 and 1). With the floor removed, the four floor tests fail. `test_ode` passes 54 of 54 in a
sandbox tree (Blaze, release). `make check` was not run on the whole tree.

## Code jury (2026-12-03), reconciled

Record: `tmp/ai_exchange/review_ode_step_control_nonfinite.md`. Both: changes needed.

| # | Finding | By | Verdict | Action |
|---|---|---|---|---|
| J1 | The floor was read only after a rejection; an accepted step of round-off size (error exactly zero) returned `OK`, so a march could still creep | Codex, Grok | confirmed | the floor is read before each attempt |
| J2 | The floor gives up a retry that might still advance `t` | Codex, Grok | confirmed, by design | stated in the comment |
| J3 | A negative step is accepted without error control (`tolb < 0`); the trap makes one when `t0 > aTmax`, as in the example `ode.cpp` | Codex, Grok | confirmed, older than this change | open |
| J4 | Tests did not pin the return path, the stored step, or the DOP853 paths | Codex, Grok | confirmed | five tests added, assertions on `aT`, `aY`, `aStep`; mutation run |
| J5 | `MAXIT` comment missed the floor | Codex, Grok | confirmed | comment widened |
| J6 | The first version of this entry said the floor ends the creep of accepted steps; it did not | Grok | confirmed | J1 |

## Open

- Negative steps (J3).
- `t0 = 0` has no floor (the floor is relative to `t`).
- The `TODO` at the 5 % growth for an error of exactly zero stays.
- No test of a halving after a trapped attempt.
