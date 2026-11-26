# Transport extrapolation below the lowest interval: Sutherland's law instead of the tangent of ln X

**Date:** 2026-11-25
**Purpose:** The rocket project's 1976-standard-atmosphere gas tables need μ and λ of atomic O and H between 187 K
and 1000 K, below their trans.inp records (both start at 1000 K). Christian asked which extrapolation BELFEM uses
and whether a Sutherland-shaped law fitted to the high-temperature data would be more accurate; after the
comparison he approved replacing it ("Approved. Make that fix in the BELFEM code").
**Module:** `src/physics/gastables` (`cl_GT_TransportPolySutherland.{hpp,cpp}` new; `cl_GT_RefGas.cpp`,
`cl_GT_TransportPoly.hpp`, `CMakeLists.txt`, `doc/README.md`, `doc/gastables_usage_guide.md`);
`tests/physics/gastables/cl_GT_TransportSutherland.cpp`; `doc/literature_references.md`
**AIs involved:**
- Claude Opus 5.5 (primary);
- code jury: Codex `gpt-6.1-terra`/high and Grok `grok-4.7`/high;
- language sweep: Codex `gpt-6-luna`/medium.
No separate plan round: the plan was the user-approved comparison below.
**Status:** COMPLETE
**Literature References:**
- Sutherland 1893 (Phil. Mag. 36:507–531; DOI checked against Crossref).
- Poling, Prausnitz & O'Connell 2001, eqs. (9-3.9) and (9-4.3), for the Chapman–Enskog comparison.
- NIST Chemistry WebBook, SRD 69, Thermophysical Properties of Fluid Systems, as the reference data.
**Verification:** in a separate build `cmake-build-gas` (USE_GASMODELS=ON, USE_TEST=ON, Release; the shared trees
were not touched), `test_gastables` 17 passed and `test_gasmodels` 31 passed. `make check` was not run.
**Exchange:** `tmp/ai_exchange/review_transport_sutherland.md`

## Summary

**The defect.** `RefGas::create_cryo_poly_transport` continued the lowest CEA interval, ln X = A ln T + B/T + C/T² + D,
below its T_min as the tangent of ln X in T. X was then an exponential in T that stayed near X(T_min) down to 0 K.
- **Atomic O:** μ(200 K) was 0.52 μ(1000 K), and μ(100 K) still 24 µPa s.
- **Rest of the gas set:** every species is affected wherever its record starts well above the temperatures used,
  which means atomic O, H and N, NO, other radicals and ions.

**The fix.** `TransportPolySutherland` is the interval below the lowest tabulated one:
ln X = ln β + 3/2 ln T − ln(T + S).
- **Matching:** β and S are matched to the value and slope n = d ln X/d ln T at T_min: S = T_min/(3/2 − n) − T_min.
  The join is C¹, and the class supplies analytic first and second derivatives.
- **Fallback:** where 1/2 < n < 3/2 fails, or n comes within 1e-6 of 3/2 (where S overflows), the interval is the
  power law X = X0 (T/T0)ⁿ, also matched.
- **Floor:** below min(1 K, T_min/2) the value is constant. Without it, `Gas::remix_transport`, which samples
  mixtures from T = 0 and divides species values in the mixing rules, turned μ(0) = 0 into 0/0. The coupled spline
  solve then spread the NaN to every temperature; test_gasmodels AirProp and HighpressureTransport failed until the
  floor went in.
- **Interval choice:** the match now uses the interval with the smallest T_min, not element 0 of the unsorted list.

## Evidence (probes in the rocket session's scratch; numbers recorded here)

**1. Nine gases whose records reach 200 K** (Ar, He, Ne, Kr, Xe, N₂, O₂, H₂, CO₂). Built from the ≥ 1000 K
coefficients only, each form is compared with the record's own low-temperature fit at 200 K:

| Extrapolation | Error at 200 K |
|---|---|
| tangent | +71 % to +132 % |
| Sutherland fitted on 1000–1500 K | −34 % to −4 % |
| Sutherland matched at 1000 K | −27 % to −1 % |
| power law | −5 % to +34 % |
| Chapman–Enskog with an LJ potential fitted on 1000–1500 K (Poling 9-3.9/9-4.3) | −31 % to +1 % |

The fitted LJ parameters were unphysical (ε/k 311 K for He, 449 K for O). A wider window (1000–5000 K) made every
form worse.

**2. NIST WebBook, 0.01 MPa, 10 gases.**
- **BELFEM's own records** (`share/fluid/trans.inp`) agree with NIST within 1.9 % at 200–300 K; N₂, O₂ and Ar μ
  within 0.6 %. Christian's caution about CEA data below 273 K (newer CEA caps at 300 K) does not apply to these
  merged records.
- **The matched Sutherland interval at 300 K:**

  | Property | Error at 300 K |
  |---|---|
  | μ: N₂, O₂, Ar, Kr, Xe, CH₄ | −2 % to −7 % |
  | μ: He, Ne, H₂ | −12 % to −16 % |
  | λ, monatomic | follows μ |
  | λ, polyatomic | up to −22 % (+13 % for CO₂) |
  | the tangent, for comparison | +37 % to +112 % |

- **At 200 K** μ is low by 4–27 %, at 100 K by 18–50 %.

**3. Christian's NIST fits** (`nonfree/physics/tables/crtrans.inp`, shareable with auditors by his ruling) agree
with the live NIST data within about 2 % at 200–300 K. At 100 K the gap is 7.6 % for N₂ λ.

**4. Atomic O and H** (no NIST data). By analogy, O (mass 16) is probably 10–20 % low at 200 K and H about 25 % low.
- **μ_O in µP at 186.9 / 300 / 500 K:** tangent 260 / 284 / 334; Sutherland 93 / 160 / 271.
- **Effect in the rocket's standard atmosphere** (Wilke mixing, estimate): the tangent overstated the mixture μ by
  2 % at 100 km and 6 % at 110–120 km.

## Code jury (round 1)

Both auditors confirmed the matching, the derivatives, the units (rawpoly in tabulated units, mScale from the base)
and the ownership. Both partly audited a moved tree: the 1 K floor was added after dispatch. Confirmed and fixed:
- **R1:** 0·∞ at 0 K. Removed by the floor.
- **R2:** element 0 was assumed lowest. Now the smallest T_min; glue construction still runs on file order, which
  is pre-existing.
- **R3:** conductivity was not validated. NIST test for Ar and N₂ λ added.
- **R4:** Sutherland 1893 covers viscosity only. The conductivity use and the C1 fit are declared as BELFEM's
  choices.
- **R6:** the slope step at the floor. Documented.
- **R7:** the λ/μ comment. Reworded.
- **R8:** dates and devlog paths in source comments. Removed, per `doc/commenting_guidelines.md`.
- **R9:** stale `file:line` in the README and usage guide. Updated.
- **R10:** the T_min check came after a log. Moved.
- **R11:** overflow as n → 3/2. Handled.
- **R12:** T_min ≤ 1 K. Handled.
- **R13:** member naming. Fixed.

Recorded, not changed:
- **R14:** the electron record falls back to T^4.23, as before.
- **R15:** the hot side above the highest interval is still the tangent of ln X (a follow-up).

## Tests (`tests/physics/gastables/cl_GT_TransportSutherland.cpp`)

| Test | What it checks |
|---|---|
| `C1_join` | value and slope at T0; analytic vs finite-difference derivatives |
| `argon_validation` | μ within 7 % of Ar's own 250–1000 K fit at 300 K; the tangent > +40 % as falsifier |
| `power_law_fallback` | the matched power law for n outside (1/2, 3/2) |
| `finite_at_zero` | positive and finite at 0 K, constant below 1 K |
| `atomic_oxygen` | factory gas: continuity, μ(200)/μ(1000) in (0.10, 0.25) (the tangent gave 0.52), λ/μ |
| `conductivity_vs_NIST` | Ar λ within 7 %, N₂ λ within 18 % at 300 K; the tangent > +40 % as falsifier |
| `edge_cases` | n → 3/2; T0 < 1 K |

## Open

- **Atomic species:** below 1000 K, accuracy rests on analogy. Published O–O and H–H collision integrals (Levin
  et al. 1990, Wright et al. 2005) would settle it; they are not in the library.
- **Polyatomic conductivity:** the Sutherland shape lacks the internal-energy part (−10 % to −30 % at 200 K).
- **Hot-side extrapolation:** still the tangent (R15).
- **Full suite:** `make check` not run.
