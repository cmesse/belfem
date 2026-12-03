# ODE integrators: a right-hand side that is not finite, and a step-size floor

**Date:** 2026-12-03
**Purpose:** `RK45` and `DOP853` grew the step by 5 % when the error estimate was not a number, and accepted steps of
round-off size. Both now shorten the step and end with a status.
**Module:** `src/numerics/ode`, `tests/ode`
**AIs involved:** Claude Fable 5.2 (fix, tests). No jury round on this change.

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
- A step that the control shrank to ten units of round-off of `t` or less ends the call with `MAXIT`.
- `Status::MAXIT` now reads "no step accepted: too many iterations, or the right-hand side is not finite".

## Evidence

Six new tests (`NonFiniteStageShortensStep`, `NonFiniteStageFixedStepReturnsMaxit`, `NonFiniteStartReturnsMaxit`,
`MarchToDomainEndReturnsMaxit` for RK45; the first and third for DOP853) on `y' = sqrt( 1 - t )`. Five of them
were run against the integrators before the change and failed (status `MAXIT` instead of `OK`, 5001 and 11001
evaluations instead of 6 and 1). After the change `test_ode` passes 49 of 49 in a sandbox tree (Blaze, release).
Run, not reviewed by a second model. `make check` was not run on the whole tree.

## Open

- `t0 = 0` has no floor (the floor is relative to `t`).
- The `TODO` at the 5 % growth for an error of exactly zero stays.
