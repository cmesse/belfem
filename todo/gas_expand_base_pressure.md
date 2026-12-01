# Gas::expand: base pressure for a supersonic step (Korst)

**Date:** 2026-12-01
**Purpose:** A supersonic stream that passes a backward-facing step (the base of a strut injector, a
sudden duct widening) loses total pressure in the base region. `Gas::expand` treats the supersonic
step as isentropic, which loses nothing. Replace that closure by the base pressure of the Korst
theory and the duct momentum balance. **Decided 2026-12-01, Christian: Korst only, no flag** (an
isentropic step is the limit of a smooth, attached widening, which the 1D ODE handles through dA/dx;
a sudden step always loses, as the subsonic Borda-Carnot branch already does). Existing supersonic
`expand` results change; there is no in-tree caller.
**Module:** `src/physics/gasmodels` (`cl_Gas.hpp`, `cl_Gas.cpp`), tests in `tests/physics/gasmodels`
**AIs involved:** Claude (plan, implementation), Codex and Grok (plan and code jury)
**Status:** ✅ COMPLETE (2026-12-01). `expand` closes the supersonic step with the Korst base pressure; `base_pressure`, `korst_dividing_velocity` public; `shock` and `total` on member scratch. Gas-model suite 66/66 on Armadillo and Blaze out of tree; `make check` 19/19 in a sandbox tree (`/tmp`, `USE_GASMODELS=ON`, run by Claude at Christian's request). Plan jury and one code jury round (§6, §7). Residual: no published Korst table at hand (O2: the coding check is an independent perfect-gas implementation within 5 % and Hastings' empirical relation within 10 %); one base_pressure call costs 0.15-0.5 s. Asked for by Christian on 2026-12-01: "an optional bool flag in the
expand routine. isentropic by default, korst opt in. this is important for backwards compatibility.
once validated, the update in the open belfem core should go into both mirrors upstream for devel."

> **Scope guards:**
> - Signature of `expand` unchanged (no flag, no ABI change).
> - The subsonic branch (Borda-Carnot, `cl_Gas.cpp` `Gas::expand`, subsonic part) is untouched.
> - Supported gas models for the supersonic branch: ideal gas with temperature-dependent cp
>   (`is_idgas()`, as `prandtl_meyer` requires, `cl_Gas.cpp:3660-3661`); behaviour for other
>   equations of state per O4.
> - `compress` is untouched.
> - Out of scope: approaching boundary layer, mass bleed into the base, base heating, axisymmetric
>   bases (Korst's theory as used here is two-dimensional, turbulent, thin approaching boundary layer).

---

## 1. Current behaviour

| Branch | Closure | Evidence |
|---|---|---|
| subsonic step | mass, momentum with base pressure = upstream pressure, energy (Borda-Carnot) | `cl_Gas.cpp`, `Gas::expand`, subsonic part (Rist, Kap. 9.1.1, Eq. 9.15) |
| supersonic step | mass, entropy, energy (isentropic) | `cl_Gas.cpp`, `Gas::expand`, `else // supersonic`, `isentropic_duct` |

Measured in a scramjet combustor case (scratch, Ma 3.45 at a 17.5 % strut base, against 3D RANS): the
1D model loses 21 % total pressure between 100 and 300 mm, the RANS averages 38 %; the difference
sits behind the strut base. A note on a wrong turn, so it is not repeated: a momentum balance with
base pressure **equal** to the upstream pressure, applied at supersonic speed, *gains* 3.2 % total
pressure there (second law violated); only base pressures below about 0.83 p1 lose. That is why the
supersonic branch cannot simply reuse the subsonic closure.

**Bottom line:** the supersonic step needs a base pressure below the upstream pressure, and that
value has to come from a base-flow theory, not from the duct balance.

## 2. Mechanism

Source: *A review of selected methods of predicting base flow environment in supersonic flow*,
report H-64-008, July 1964, NASA CR, NTRS 19650010823, "Korst's Theory", Eqs. (K1)-(K10),
pp. 4-8 (read from the rendered pages), after Korst et al. 1954-1959.

With zero approaching boundary layer (η_p = 0) the mixing layer has the error-function profile
u/u_IIa = ½(1 + erf η) (K5). With no mass bleed (G_d = 0) the dividing and the jet-boundary
streamlines coincide, η_d = η_j, and η_j follows from the momentum integral (K8) with the Crocco
number C_IIa² = u_IIa²/(2 h_t) and Λ = T_0/T_0a = 1 (adiabatic base). The base pressure p_b is the
pressure for which, after the corner expansion to p_b and the recompression that turns the stream
back by the same angle (assumptions 1, 4, 5, p. 5), the total pressure of the dividing streamline
equals the static pressure behind the recompression shock (assumption 6).

Real-gas building blocks that BELFEM already has:

| Step | Routine |
|---|---|
| corner expansion from (T1, p1, u1) to p_b, angle θ | `Gas::prandtl_meyer` (thermally perfect, exact simple wave), angle found by a 1D root on p = p_b |
| recompression by θ | `Gas::shock( T, p, u, alpha, ... )` (oblique, weak branch) |
| dividing streamline total pressure | `Gas::total` at h = h_t − (φ_d u_b)²/2, p = p_b |
| duct balance | p1 A1 + p_b (A2 − A1) + ṁ u1 = p2 A2 + ṁ u2, mass, energy; supersonic root |

φ_d = ½(1 + erf η_j) from (K8) with Λ = 1: a one-dimensional root in η_j over integrals of the erf
profile, evaluated by Gauss quadrature. In the incompressible limit C → 0 it reduces to the familiar
0.587 (the value the review quotes on p. 4 for Chapman's laminar case; for the turbulent profile the
limit has to be computed, not assumed).

## 3. Steps

- [x] **R1** Interface: `expand` signature unchanged; new public `const` function
      `base_pressure( T, p, u )` (returns p_b; φ_d through an optional output); Doxygen states the
      Korst closure, the source, hypotheses (J1, J2) and scope.
- [x] **R2** `base_pressure`: one unknown θ (J3), forward `prandtl_meyer`, φ_d from (K8) at the
      expanded Crocco number (J1, J4, J8), recompression by oblique-shock residual on the expanded
      state with the real γ (J2), dividing-streamline total pressure by `T_from_h` and `total`.
- [x] **R3** Supersonic branch: momentum datum ṁu1 + p1 A1 + p_b (A2 − A1) (J6), mass, energy;
      supersonic root by Newton from the isentropic solution, relative residuals < 1e-10;
      `BELFEM_ERROR` if no supersonic root or (s2 − s1)/R < −1e-12 (second law). (after: R2)
- [x] **R4** Tests (in `cl_GM_Gas_PrandtlMeyer.cpp`, already registered, J11): (a) subsonic case
      unchanged against numbers frozen from today's binary, equal-area return, Ma1 = 1; (b) supersonic:
      s2 ≥ s1, mass, momentum and energy residuals < 1e-10; (c) φ_d(C → 0) = 0.6163 (turbulent, J5) and against a published value (O2); (d) p_b/p1 against a published
      Korst value at one Mach number (O2).
- [x] **R5** Usage guide paragraph (Duct Area Changes) and Codex language sweep.
- [x] **R6** Code jury, both backends out of tree, `make check` by Christian, devlog, commit; push
      `devel` to both mirrors (GitHub and GitLab) on Christian's standing word of 2026-12-01.

## 4. Open questions

- **O1** Jet spreading parameter σ (K10) drops out of p_b for G_d = 0 (η is scaled by σ); confirm in
  the implementation that p_b does not depend on σ.
- **O2** Reference value for the test (d): a Korst p_b/p1 at a stated Mach number from a primary or
  secondary source with a page; the review notes (p. 8) that Korst over-predicts base pressure
  against experiments (Nash, Cooke). Which reference counts?
- **O3** Real gas: Korst is a perfect-gas theory (Crocco number, constant γ in (K8)). The plan uses
  the real-gas routines for expansion, shock and total state and the Crocco number from h_t; state
  this as a hypothesis in the Doxygen.

## 5. Gate

R4 (a)-(c) in `make check-fast` on both backends; R4 (d) against the O2 reference within 5 %; the
scramjet scratch case: total pressure behind the base compared with the RANS curve (report, not a
pass/fail).

## 6. Plan jury round 1 (Codex gpt-6.1-terra/high, Grok grok-4.7/high), reconciled

| # | Finding | Raised by | Resolution |
|---|---|---|---|
| J1 | Crocco number u²/(2 h_t) depends on the enthalpy datum (CEA standard state) | Codex | Use Korst's perfect-gas form with the local γ of the expanded stream: C² = ((γ−1)/2 Ma²)/(1 + (γ−1)/2 Ma²), datum-free; stated as hypothesis (O3) |
| J2 | `prandtl_meyer` is ideal-gas only; `shock` walk uses γ = 1.4 and an air correlation (`cl_Gas.cpp:4299-4319, 4543`) | both | Supported scope `is_idgas()` (O4 for others); the recompression shock is solved by a residual of the oblique-shock relations on the expanded state inside the Korst solver, with its own bracket from the Mach angle and the real γ, not via `Gas::shock` |
| J3 | Nested roots, aborts inside residual evaluations; non-convergence vs proven absence | both | One unknown: the turning angle θ; `prandtl_meyer` called forward; bracket [0, θ_max) where θ_max keeps the recompression attached; the residual never calls an aborting routine; one `BELFEM_ERROR` after the bracket is exhausted, naming the state |
| J4 | State shocked was unspecified; `u_b` undefined; (K8) evaluated before the fan | Grok | Recompression acts on the expanded freestream (T_IIa, p_b, u_IIa), turned by +θ; dividing streamline u_d = φ_d u_IIa at p_b, T from `T_from_h( h_t − u_d²/2 )`, total pressure by `total`; φ_d evaluated inside the residual at C_IIa |
| J5 | 0.587 contradiction | both | Computed: turbulent erf profile, C → 0, Λ = 1: η_j = 0.2092, φ_j = 0.6163 (∫φ(1−φ) = 1/√(2π)); 0.587 is Chapman's laminar value. Test R4(c) needs a published turbulent φ_j with page (O2) |
| J6 | Momentum datum: must be ṁu1 + p1 A1 + p_b (A2 − A1), not p_b A2; exit test 1e-10 relative; entropy test scaled (s2 − s1)/R | Grok | Adopted |
| J7 | Bit-identity test needs frozen numbers; private helper untestable | both | Moot for the default (no flag). φ_d and p_b exposed through a public `const` function `base_pressure( T, p, u )` documented as such |
| J8 | (K8) quadrature: improper limits, rule unstated | Grok | erf profile integrals on η ∈ [−6, 6] (tails < 1e-17) with an adaptive or high-order rule; cached weights in `mutable` scratch |
| J9 | Allocations in `total` / `shock` per call | both | Only one `total` call per residual; scratch as members; measure (a 1D code calls `expand` once per step) |
| J10 | Validation gate O2 undecided; Korst biased vs experiments | both | Gate = Korst theory value (coding check); experiments only reported (O2) |
| J11 | Citation not in `doc/literature_references.md`; plan not in `todo/README.md`; tests only built with `USE_GASMODELS=ON`; new test file needs CMake entry | Grok | Add the reference entry; register the plan; put tests into `cl_GM_Gas_PrandtlMeyer.cpp` or add the file to `tests/physics/gasmodels/CMakeLists.txt`; gate states the configure flag |
| J12 | Ma1 = 1 and A1 ≈ A2 edge cases | both | Equal-area early return stays first; Ma1 ≤ 1 stays on the subsonic branch; test both |

Open after round 1: **O2** (published turbulent Korst values for the coding check), **O4** (non-ideal EOS: error or fall back).

## 7. Code jury round 1 (Codex gpt-6.1-terra/high, Grok grok-4.7/high), reconciled

| # | Finding | Raised by | Resolution |
|---|---|---|---|
| C1 | Scan errors at the first detached sample without searching the interval before it; bisection used failed residuals | both | Attachment boundary bisected, root sought on its attached side; every bisection evaluation and the final one checked |
| C2 | Detachment decided at the sampled maximum of the deflection | Codex | Golden search for the true maximum before declaring detachment |
| C3 | Aborts on non-convergence instead of a status | both | Kept: `expand` has no retry path above it, `isentropic_duct` does the same (decided 2026-12-01, Christian) |
| C4 | `shock` and `total` allocate per call inside the search | both | Member scratch (`mTotal*`, `mShock*`), results bit-identical (kept, Christian 2026-12-01) |
| C5 | Ma1 = 1 went to the supersonic branch | Grok | `tMa1 <= 1.0` takes the subsonic branch; test `ExpandSonic` |
| C6 | Header called the recompression a real-gas shock | Grok | Reworded: ideal gas with temperature-dependent cp |
| C7 | Gate looser than planned; the 16 % in the guide unchecked | Grok | Tests `BasePressureKorstPerfectGas` (5 %) and the p0 ratio 0.842 in `ExpandSupersonicBase` |
| C8 | Error message without the state; page range inconsistent; Gauss-rule comment stale | Grok | Fixed |
