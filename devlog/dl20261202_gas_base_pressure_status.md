# Gas::base_pressure and Gas::expand: statuses for states without a solution

**Date:** 2026-12-02
**Purpose:** `Gas::base_pressure` and `Gas::expand` ended the run on supersonic states that have no base pressure
and on their own non-convergence. They return a status now, so a caller with a stop or retry policy can use them.
**Module:** `src/physics/gasmodels`
**AIs involved:** Claude Opus 5.5 / Fable 5.2 (plan, implementation, checks); Codex `gpt-6.1-terra`/high and Grok
`grok-4.7`/high (plan jury, code jury); Codex `gpt-6-luna`/medium (language sweep of the usage guide)
**Plan:** `todo/gas_base_pressure_status.md` (complete)

## Why

A probe over 144 states (default air, 105-2500 K, Mach 0.5-6, area ratios 1.2 and 2.0, one process per state) ended
28 runs with `BELFEM_ERROR` on the previous code: 16 at 105 K (table floor), 10 with "no base pressure found" (150 K
from Mach 3, 300 K at Mach 6), 2 with a stagnation temperature beyond the caloric table (2500 K, Mach 6). These are
states without a solution, not misuse (`doc/coding_philosophy.md`, third category of error handling).

Christian's rulings: domain limits become statuses, iteration caps inside callees stay errors and are documented; the
value-returning overloads keep their distinct messages; values unchanged.

## What changed

- `[[nodiscard]] bool base_pressure( T, p, u, aPb, aPhi )`: false, with `aPb = p` and `aPhi` = NaN, if T ≤
  `gTmin` + 10 K, if the stagnation temperature or the first Newton step towards it, T + u²/(2 cp), is not below
  `gTmax`, if the recompression shock detaches during the search, or if the matching condition is not met down to
  `gTmin` + 10 K. A non-ideal gas model and u ≤ c stay errors and are checked before the statuses. The velocity may
  alias an output.
- The value-returning overloads call the same routine and keep one message per exit (a private exit code).
- `expand`: false, outputs at the inlet state, when `base_pressure` has no solution, when the supersonic bracket is
  empty or its root search does not converge, and when the subsonic Newton meets a singular Jacobian or its
  iteration cap with the residual still above the tolerance. `A2 < A1` and a non-ideal gas on the supersonic branch
  stay errors.
- Tests `BasePressureNoState`, `BasePressureStatusValue`; usage guide; the guide now names the area ratio of its
  16 % example as `A1/A2`.

## Evidence

| Check | Result |
|---|---|
| 144-state probe, before and after (sandbox clone at b4afbab, Blaze release) | no abort left except the retained contract (the probe hands `base_pressure` a subsonic state, 16 runs); all 116 `expand` results and all 100 base pressures with φ that existed before are identical as hexadecimal floats |
| gas-table and gas-model suites | 22 + 72 on Armadillo and Blaze, debug and release; zero warnings in the changed files |
| `make check` | 19/19, sandbox clone in `/tmp` with `USE_GASMODELS=ON`, run by Claude |

Wrong turns the jury caught: an output written before the velocity was read (aliasing); a converged 100th Newton
pass reported as a failure; an enthalpy gate that did not cover the overshoot of the stagnation Newton.

## Open

- The iteration caps inside `T_from_h`, `total`, the normal shock, the dividing-streamline solver and the expansion
  wave still abort. None fired in the probe.
- The detached-shock exits inside the bracket, the singular Jacobian and the caps of `expand` are reached by no test
  or probe state.
