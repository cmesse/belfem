# Gas::base_pressure and Gas::expand: statuses for states without a solution

**Date:** 2026-12-02
**Purpose:** A caller with a retry or stop policy above it cannot use `Gas::base_pressure` or `Gas::expand` on an
arbitrary supersonic state: both end the run with `BELFEM_ERROR` when the state has no solution or an iteration does
not converge. They return a status instead, as `expand` already does for a step without a supersonic root.
**Module:** `src/physics/gasmodels`
**AIs involved:** Claude Opus 5.5 / Fable 5.2 (plan)
**AIs involved (jury):** Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high (plan round 1: both *revise*)
**Status:** ✅ COMPLETE (2026-12-02): `Gas::base_pressure` has a status overload, `Gas::expand` returns false for states without a solution and for its own non-convergence. Evidence: a 144-state probe before and after (no abort left but the retained contract; all 116 step results and 100 base pressures bit-identical), gas suites 22 + 72 on four build variants with zero warnings, `make check` 19/19 in a sandbox tree. Plan and code jury reconciled (§6, §7). Residual: the iteration caps inside callees still abort (documented); the two detached-shock exits inside the bracket are reached by no test or scan state.

> **Scope guards:**
> - Values are unchanged: every state that returns a result today returns the same result, bit for bit.
> - Contract violations stay errors: a non-ideal gas model on the supersonic branch, a subsonic state handed to
>   `base_pressure`, and `A2 < A1` in `expand`. A caller can test all three before the call.
> - No new physics: no subsonic root, no detached-shock model.

---

## 1. Current Behaviour

| Site (`cl_Gas.cpp`) | Condition | Today | Kind |
|---|---|---|---|
| `expand`, `:3397` | `A2 < A1` | error | contract |
| `expand`, `:3498` | subsonic Newton: 100 iterations | error | non-convergence |
| `expand`, `:3511` | supersonic step, non-ideal gas | error | contract |
| `expand`, `:3545` | supersonic bracket not finite or empty | error | no solution |
| `expand`, `:3582` | supersonic root search: 200 iterations | error | non-convergence |
| `base_pressure`, `:4486` | upstream T within 10 K of the caloric table floor | error | no solution |
| `base_pressure`, `:4515` | recompression detaches before the residual changes sign | error | no solution |
| `base_pressure`, `:4531` | no sign change down to the table floor | error | no solution |
| `base_pressure`, `:4537`, `:4550` | recompression detaches inside the bracket / at the root | error | no solution |

`expand` is `[[nodiscard]] bool` already and returns false, with the outputs at the inlet state, when the supersonic
balance has no supersonic root or the root lowers the entropy (`:3548-3551`, `:3591-3596`). `base_pressure` returns
the pressure by value (`cl_Gas.hpp:761-764`); its callers are `expand` (`:3516`) and five lines of
`tests/physics/gasmodels/cl_GM_Gas_PrandtlMeyer.cpp` (`:332, 356, 385, 386, 473`).

**Bottom line:** five "no solution" and two "non-convergence" conditions are recoverable states reported as aborts
(`doc/coding_philosophy.md`, third category of error handling).

## 2. Design

- New: `[[nodiscard]] bool base_pressure( T, p, u, real & aPb, real & aPhi ) const`. False, with `aPb = p` and
  `aPhi` = NaN, for the four "no solution" conditions of the table. It still errors on a non-ideal gas or a subsonic
  state (the expansion-wave object checks both).
- The two value-returning overloads stay as they are for existing callers and tests: they call the new function and
  keep one `BELFEM_ERROR` ("no base pressure for …") when it returns false.
- `expand`: the supersonic branch calls the new function and returns false when it does; the bracket and the
  convergence conditions (`:3545`, `:3582`) return false with the outputs at the inlet state; so does the subsonic
  iteration cap (`:3498`). `A2 < A1` and the non-ideal gas stay errors.
- The header comment of both functions lists the false conditions and the conditions that still error.

Rejected: an enum of reasons. No caller distinguishes them today; the message that the value-returning overload
prints names the state, and a caller with a policy needs only "no result".

## 3. Steps

- [x] R1 `base_pressure` status overload; value overloads on top of it.
- [x] R2 `expand`: false for the conditions above.
- [x] R3 Tests in `cl_GM_Gas_PrandtlMeyer.cpp`: (a) upstream temperature 5 K above the table floor returns false
  with `aPb = p`; (b) the existing base-pressure and step values are unchanged (existing pins); (c) a scan over
  Mach 1.05-6 and 150-2500 K never aborts, and where the status is true the pressure lies in (0, p]; (d) `expand`
  with a state of (a) returns false with the outputs at the inlet state.
- [x] R4 Usage guide: the status and its conditions, in the section on `expand` and the base pressure; language sweep.
- [x] R5 Gates: gas-model suite on Armadillo and Blaze, debug and release, zero warnings; `make check` in a sandbox
  tree with `USE_GASMODELS=ON`.

## 4. What Could Break

| Risk | Guard |
|---|---|
| A caller that relied on the abort now reads a pressure after a false | value overloads keep the error; the status overload is `[[nodiscard]]` |
| The detachment conditions are not reachable by a test | the scan (c) records which conditions it reaches; unreached ones are stated in the devlog |
| Subsonic `expand` values move | `ExpandSubsonicUnchanged` keeps its 1e-13 pin |

## 5. Open Questions

- O1 whether the value-returning overloads should be removed once no caller needs them.

## 6. Jury Round 1 (2026-12-02), Reconciled

Record: `tmp/ai_exchange/review_gas_base_pressure_status.md`. Each finding was re-read at the cited lines (C =
confirmed). Rulings by Christian, 2026-12-02: domain limits become statuses, iteration caps inside callees stay
errors and are documented; the value-returning overloads keep their distinct messages.

| # | Finding | By | Verdict | Amendment (binding) |
|---|---|---|---|---|
| A1 | Callees abort too: the expansion-wave constructor (`:3755` table floor, `:4057` stagnation temperature above the table, `:4067`, `:4129` caps), `T_from_h` (`:3028` outside the table, `:3048` cap), `total` (`:3199`), the normal shock (`:4668`), the dividing-streamline solver (`:4307`) | Codex, Grok | C | **Statuses (false):** upstream T ≤ table floor + 10 K; total enthalpy h + u²/2 ≥ h(gTmax) (the stagnation state leaves the table); total enthalpy below h(floor + 10 K) in `expand`. All three are tested inside `base_pressure`/`expand` before a callee runs, so the enthalpies handed to `T_from_h` stay inside the table. **Still errors, documented in the header and the guide:** the iteration caps of the stagnation and sonic solves, `T_from_h`, `total`, the normal shock and the dividing-streamline solver (none observed to fire) |
| A2 | Order: a non-ideal gas or a non-supersonic state must still error at any temperature | Grok | C | `base_pressure` checks ideal gas and u > c itself, first; then the statuses; then builds the wave. The retained check is "not supersonic" (u ≤ c), which includes Mach 1 |
| A3 | A singular Jacobian in the subsonic Newton aborts in `gesv` before the cap | Codex | C | `gesv( …, false )` and info ≠ 0 returns false (`fn_gesv.hpp:213-222`) |
| A4 | The subsonic branch has overwritten T2, p2, u2 when the cap fires; `aPhi` and `aPb` are written by rejected trials | Codex, Grok, Claude | C | one failure exit per function that restores the outputs: `expand` to the inlet state, `base_pressure` to `aPb = p`, `aPhi = BELFEM_QUIET_NAN`; tested, including `u1` aliasing `u2` |
| A5 | "Bit for bit" is not what the existing pins measure (tolerances 0.1 to 1e-13) | Codex, Grok | C | a table of states is evaluated by the code before and after the change in the same sandbox build; the outputs (T2, p2, u2, p_b, φ) are compared as hexadecimal floats. Reported in the devlog as the evidence; the tree's tests keep their tolerances |
| A6 | A boolean cannot record which exit a scan reached | Codex, Grok | C | a private reason code (`enum class`, file-local use) feeds the value overloads' distinct messages (ruling) and lets the tests name the exit through a test-visible accessor of the last reason; public status stays `bool` |
| A7 | The scan Mach 1.05-6 × 150-2500 K leaves the table at its hot, fast corner (stagnation above 13000 K) | Grok | C | the scan stays; with A1 that corner returns false. The scan asserts: no abort, and true ⇒ 0 < p_b < p |
| A8 | `aPb = p` on failure lies inside the success range | Grok | C | success is p_b < p strictly (a turning flow expands); header states both sentinels |
| A9 | Test (d) must name a supersonic step, A2 > A1, ideal gas, and call the status overload | Grok | C | test states fixed: default air, 105 K, Mach 2, A2/A1 = 1.2 |
| A10 | The equal-area tolerance returns true before the `A2 > A1` error, also for a tiny narrowing | Codex | C | documented as is; not changed |
| A11 | Retained errors and the value overloads need tests | Codex | C | death tests are not used in this suite; the retained errors are documented and the value overloads are exercised by the existing five calls |
| A12 | Plan not in `todo/README.md` | Grok | C | index line added |
| A13 | The usage guide's sentence that a missing base pressure aborts (`gasmodels_usage_guide.md:972-973`) becomes false | Grok | C | R4 |

Claude's pre-registered items 1, 3 and 4 coincide with A4, A1 and A9; item 2 (the wave constructor near Mach 1) is
covered by the scan from Mach 1.05; item 6 (name) is settled by keeping the overload set.

## 7. Code Jury (2026-12-02), Reconciled

Codex `gpt-6.1-terra`/high and Grok `grok-4.7`/high on the own-files diff. Each finding re-read at the lines.

| Finding | By | Verdict | Resolution |
|---|---|---|---|
| The velocity is passed by reference and an output is written before it is read; `base_pressure( T, p, u, u )` broke | Codex | confirmed | the velocity is copied first in both overloads; aliasing tested for both |
| The subsonic Newton tests its tolerance only on loop entry, so a residual that converged on the 100th pass was reported as a failure | Grok | confirmed (order pre-existing; before, it aborted) | the failure exit requires the residual above the tolerance |
| The enthalpy gate is not the check of the stagnation Newton, whose first step T + u²/(2 cp) overshoots | Grok | confirmed | that first step is gated as well; the header and the guide state it |
| Header and guide: two detached exits unnamed, the floor is T ≤ gTmin + 10 K, the guide's example comment, the dividing streamline missing in `expand`'s list | Grok | confirmed | wording corrected |
| No test for an unbracketed state, a singular Jacobian or an iteration cap | Codex | partly | a state without a sign change (150 K, Mach 3) is pinned; the detached exits, the singular Jacobian and the caps are reached by no state found, stated in the Status line |
| New tests sat after the include guard; one test asserted only T2 | Grok | confirmed | moved; p2 and u2 asserted |
| Mach 1.05 may have no Korst root; 2500 K at Mach 6 may be on the table | Grok | refuted by execution | both tests pass on four build variants |

Deviation from amendment A6: there is no accessor for the exit reason. The reason is a private enum that feeds the
messages of the value-returning overloads; the tests reach three exits by construction (floor, stagnation off the
table, no sign change).
