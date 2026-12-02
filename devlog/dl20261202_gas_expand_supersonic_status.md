# Gas::expand: a supersonic step without an admissible supersonic state returns false

**Date:** 2026-12-02
**Purpose:** `Gas::expand` aborted when a weak supersonic stream crossed a large step. The abort was physics, not a
solver defect: Korst's base pressure is too high for a supersonic state downstream. `expand` now returns a
`[[nodiscard]] bool`, and its supersonic branch is a bracketed 1-D root search instead of an undamped 3-D Newton.
**Module:** `src/physics/gasmodels`, `tests/physics/gasmodels`
**AIs involved:** Claude (probe, plan, implementation); plan jury, code jury and confirmation pass: Codex
`gpt-6.1-terra`/high and Grok `grok-4.7`/high; Codex `gpt-6-luna`/medium (language sweep of the guide paragraph)
**Status:** committed to `devel` and pushed; `make check` 19 of 19 on a default Blaze release tree (addendum)
**Verification:** `test_gastables` 22/22 and `test_gasmodels` 70/70 on Armadillo release, Armadillo debug, Blaze
release and Blaze debug (scratch trees, GCC with `-Werror`). Probe map Ma1 {1.05, 1.12, 1.2, 1.3, 1.5, 2, 3} ×
A2/A1 {1.05, 1.2, 1.5, 2, 3} at 300 K and 1e5 Pa: the 15 former aborts return false, the 20 former successes
return true and match an independent 1-D root scan to 4 digits.
**Exchange:** `tmp/ai_exchange/review_gas_expand_status.md`

## Diagnosis

The supersonic branch solves m u2 + p2 A2 = m u1 + p1 A1 + p_b (A2 − A1), together with mass and total enthalpy, where
p_b is the Korst base pressure. The balance has a subsonic root and a supersonic one. Default air at 300 K, 1e5 Pa,
Ma1 1.1194, A2/A1 1.5: p_b = 0.642 p1. The supersonic root (Ma2 1.991) has Δs/R = −0.099; the subsonic root (Ma2 0.579,
p2/p1 1.396) has +0.222. The supersonic root reaches Δs = 0 at p_b ≈ 0.545 p1. Korst p_b/p1 falls with Ma1: 0.668 (1.05),
0.642 (1.12), 0.610 (1.2), 0.570 (1.3), 0.495 (1.5), 0.345 (2), 0.243 (2.5). On the map every former abort has either
an inadmissible supersonic root or none at all, and every admissible case passed. Korst's theory also loses validity
close to Ma 1; that limit is documented, not changed.

## What landed

* Christian ruled a status instead of an abort, and a perfect-gas analytic seed for the real-gas iteration.
* For an ideal gas, mass and energy fix T2 and p2 as functions of u2, so the balance is f(u2) = u2 + R T2/u2 − J with
  df/du2 = (1 − 1/Ma2²)/γ2 (dT/du = −u/cp and R/cp = (γ−1)/γ hold for temperature-dependent cp). On the supersonic
  side f increases monotonically. The supersonic root therefore exists exactly when f(u*) ≤ 0 ≤ f(u_top), where u*
  is the sonic point (found by bisecting Ma(u2) = 1) and u_top is the speed at gTmin + 10 K, the floor of
  `base_pressure`.
* The seed is the larger root of the perfect-gas quadratic (γ+1)/(2γ) u² − J u + (γ−1)/γ (cp1 T1 + u1²/2) = 0, with
  the inlet γ. The iteration is a Newton step safeguarded by the bracket.
* `false` on: no supersonic root above 110 K, Ma2 ≤ 1 (a double root at the sonic point, as the old strict check),
  or an entropy drop of 1e-12 R or more. The outputs then hold the inlet state. `u1` is copied first, so an
  in-place call is safe. Still aborts: A2 < A1, a non-ideal gas, a `base_pressure` failure, a broken bracket, and
  loop exhaustion.
* `momentum_duct` deleted; its only caller was this branch. The subsonic branch is unchanged apart from reading the
  copy of `u1`.
* Tests: `ExpandSupersonicNoState` covers the entropy rejection, the absent root, in-place calls on both, the same
  stream passing A2/A1 1.2, and a success case with mass, momentum and energy at 1e-9. Every existing call is
  wrapped in `ASSERT_TRUE`, and the equal-area test now also asserts `u2`.
* Usage guide, "Duct Area Changes": the status, its two causes, and the aborts that remain. The example runs
  `compress` only on success.

## Juries

Plan jury, both "approve with changes": `false` must not claim absence after one undamped Newton landed subsonic
(P1); the `u1` reference aliases `u2` in an in-place call; the contract must state the code's entropy predicate;
`[[nodiscard]]` on the declaration, since GCC's `-Wall -Werror` turns an ignored status into a build failure. The
ruling on P1 led to the monotone 1-D reduction, which proves absence rather than inferring it. Code jury: Codex "not
ready". A loop that exhausted its cap would publish an unguarded Newton proposal as success; the floor was
documented as the table minimum instead of 110 K; the guide example called `compress` after a false; a sonic double
root was accepted. Grok raised P3s only: an error label, the test gaps, the fixed 100-step sonic bisection. All
seven fixed. Confirmation pass: both approve. The three remaining P3s (guide tolerance wording, a NaN-safe final
predicate, the bracket-abort text) are in this commit.

## Filed

* A precompiled caller still links against the old symbol and no longer aborts: rebuild dependants.
* The derivative is checked by algebra (both auditors re-derived it), not pinned by a test.

## Files Updated

`src/physics/gasmodels/cl_Gas.{cpp,hpp}`, `src/physics/gasmodels/doc/gasmodels_usage_guide.md`,
`tests/physics/gasmodels/{cl_GM_Gas_PrandtlMeyer.cpp,cl_GM_Gas_Enthalpy_Entropy.cpp}`, `devlog/README.md`.

## Addendum, same day: make check

`make check` on a fresh default-option sandbox tree (Blaze release, Maxwell, ARPACK, PETSc, STRUMPACK on, gas models
on, nonfree off) at this state plus the comment trims: 19 of 19 suites pass, including the MPI suites at 2 and 4
ranks. Debug and Armadillo trees ran the gas suites only.

Comments trimmed after the commit (`4f8c72a` and the commit carrying this addendum): stage headings that restated
the code, and a history remark in a test comment.

Found on the way, not fixed: a tree configured with `-DUSE_ARPACK=OFF` does not link `test_circuit`,
`test_homology` or `test_fem`: `cl_FEM_DofMgr_EigenValues.cpp` references `arpack_si_step` and `arpack_si_extract`
unconditionally. The default configuration is unaffected.
