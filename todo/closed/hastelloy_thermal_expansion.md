# Hastelloy C-276: replace the retracted thermal expansion

**Date:** 2026-12-13
**Purpose:** The expansion coefficient of the builtin `hastelloy` is fitted to a figure its authors
retracted. Replace the curve above the split temperature; the Grueneisen branch below it stays.
**Module:** `src/physics/materials` (+ `tests/physics`)
**AIs involved:** Claude (plan), Codex and Grok (plan jury)
**Status:** ✅ COMPLETE (2026-12-13). Curve approved by Christian. `make check` 19 of 19 in a sandbox
( Blaze, release, all optional suites ); the new test fails on the old curve and passes on the new one. Plan and
code juries: Codex gpt-6.1-terra high, Grok grok-4.7 high. Left open: O2 ( cp( RT ) and lambda against Lu's paper ).

> **Scope guards:**
> - Only alpha of Hastelloy C-276. `cp`, `lambda`, `rho`, `E`, `nu` keep their data; `cp` moves
>   through its dilation term only (§3).
> - The value cp(RT) = 427 J/(kg K) is not touched (§5, O2).
> - No change to `SplineLookupTable` or to another material.

---

## 1. Current behaviour and how it fails

`HastelloyC276::create_alpha` (`cl_Material_HastelloyC276.cpp:168-200`) holds a cubic in T fitted to
Fig. 2 of Lu, Choi, Zhou 2008 (10.1063/1.2899058), held at its maximum above 226 K. Below the split,
min( 0.618 debye0K, 273.15 ) = 231.4 K ( debye0K = 374.3 K from beta; not the fitted Debye temperature of §3 ), `create_alpha_cryo` (`:203-213`) attaches alpha = C( T ) cp( T ).

The authors retracted Fig. 2 (erratum, J. Appl. Phys. 127, 039901 (2020), 10.1063/1.5141940; read in
full): x-ray diffraction without a reference sample, "significant systematic measurement errors", no
corrected data.

| quantity | BELFEM today | independent | source |
|---|---|---|---|
| expansion 10..273 K | 0.297 % | 0.194 % | Clark 1968, dilatometer, Hastelloy C (quoted in the erratum) |
| same | 0.297 % | 0.219 % | Radcliff, Walsh, Reed 2019, dilatometer, C-276 rod |
| contraction 293..4 K | 0.331 % | 0.239 % | Radcliff 2019 |
| mean alpha 24..100 C | 17.0e-6 | 11.2e-6 | Haynes data sheet C-276 |
| mean alpha 24..600 C | 17.1e-6 | 13.8e-6 | Haynes data sheet C-276 |

`thermal_expansion_from_heat_capacity.md` §7b already says that 17e-6 is high against handbook values.

**Who reads alpha.** No file outside `src/physics/materials` calls `alpha( T )` or asks for
`MaterialProperty::alpha` (grep over `src/`). The thermal and Maxwell kernels read the density at
`gTroom` (`mt_thermal_phi.cpp:32`, `cl_FEM_Calculator.cpp:144`), where the expansion is zero. Inside the
module alpha enters `density( T )`, `grueneisen( T )` and, through `cp_from_debye`
(`cl_Material_Metal.cpp:615-624`), cp above 100 K. The last one reaches a thermal run.

**Bottom line:** the form of the branch below the split is kept as a modelling assumption; the curve it is
anchored on is too high by a factor of about 1.5, and the values of the branch move with it.

## 2. The new curve

Above the split, a straight line held constant above the last datasheet temperature, 873.15 K:

    alpha( T ) = 12.0e-6 + 5.0e-9 ( T - 293.15 )  [1/K]

Below the split the anchored branch: same code, refitted to the new anchor. **The line is fitted so that the composite curve,
branch included, meets the data as dL/L**, not alpha against alpha: doc §7, "fit dL/L, not alpha".

Data: 19 points of dL/L from 4 to 273 K (Radcliff 2019, slide 15) and the six mean coefficients of the
Haynes data sheet (24 C to 100..600 C). Least squares over the residuals divided by 0.004 % and by 0.15e-6; the
two numbers balance the sets and are not measured uncertainties. The fit gives 11.96 and 5.09; halving or
doubling the weight of one set moves it to 11.74..12.03 and 4.7..6.2. The rounded values lie in that range.

Radcliff 2019, C-276 rod, dL/L [%] against 293.15 K, digitised from slide 15 ( T [K]: value ): 4: -0.2391,
10: -0.2382, 15: -0.2372, 20: -0.2360, 30: -0.2329, 40: -0.2292, 50: -0.2252, 60: -0.2203, 70: -0.2154,
77: -0.2117, 90: -0.2043, 100: -0.1978, 125: -0.1793, 150: -0.1584, 175: -0.1349, 200: -0.1044,
225: -0.0770, 250: -0.0474, 273: -0.0191.

| | today | new | data |
|---|---|---|---|
| expansion 10..273 K | 0.2966 % | 0.2039 % | Clark 0.194, Radcliff 0.219 |
| contraction 293..4 K | 0.3309 % | 0.2280 % | Radcliff 0.239 |
| rms / max against Radcliff dL/L | 0.084 / 0.102 % | 0.0055 / 0.011 % | |
| mean alpha 24 C to 100, 200, 300, 400, 500, 600 C [1e-6] | 17.0..17.1 | 12.2 12.5 12.7 13.0 13.3 13.5 | 11.2 12.0 12.7 13.1 13.3 13.8 |
| alpha at 20, 50, 77, 100, 150 K [1e-6] | 0.32 3.29 6.97 9.76 13.9 | 0.22 2.24 4.74 6.64 9.54 | |
| Grueneisen parameter at the split | 2.55 | 1.71 | nickel 1.8..1.9 |

The numbers come from a Python port of `create_cp`, `cp_from_debye`, `create_alpha_cryo` and
`create_low_temperature_alpha`. The port reproduces the "Hastelloy, after" row of doc §7b within 0.2 %
( 6.97 against 6.96 at 77 K ) and the retracted 0.297 %. It is no gate; R7 compares with the binary.

**Quality of the data.** The 19 points were digitised by the open Project-Rat library from the slide; a
reading of the slide at 4, 100, 200 and 250 K agrees. The slide shows a smoothed curve, not raw points.
Clark's table was not available, and Clark's alloy is Hastelloy C, similar to C-276 and not the same.

**Slope at the split.** The value is continuous, the slope is not: 1.4e-8 below, 0.5e-8 /K^2 above ( today
2.2e-8 and 0 ). Accepted: nothing reads d(alpha)/dT, and the old curve has the larger step.

**Rejected:**
- *A dL/L Bezier like the pure metals.* The slide's curve has no usable slope below 100 K, so the branch
  would still need the anchored form; three more parameters for data that fix two.
- *alpha = C cp / K at all temperatures.* Above room temperature K follows nu -> 0.49 and loses meaning.
- *A parabola above the split.* rms 0.0052 instead of 0.0055 %.
- *Scaling the old cubic.* Its shape is the retracted data, with a maximum at 226 K that is not physical.

## 3. Side effects

| property | change | class |
|---|---|---|
| alpha | factor 0.68 to 0.71 up to 293 K, 0.88 at 1200 K | intended |
| cp below 100 K | none | fitted polynomials, do not read alpha |
| cp 100..250 K | at most +1.2 % (200 K) | beam polynomial ends on the Debye tail |
| cp at 293.15 K | none | the Debye temperature is refitted to 427 |
| cp at 400, 600, 1000 K | -1.1, -2.0, -2.4 % | dilation term |
| cp at 1600 K | -10 % | K( T ) diverges with nu -> 0.49; the old dilation term was too large |
| fitted Debye temperature | 367.8 -> 316.7 K | a fit parameter; see R-a |
| density( 4 K ) / density( 293 K ) | 1.0100 -> 1.0069 | follows alpha; see O3 |
| rho, lambda, E, nu | none | |

**Risk R-a.** The bracket `x0 = 300` in `create_cp` (`:397`) is now only 17 K below the root:
cp_from_debye( 293.15, 300 ) - 427 falls to +2.2 J/(kg K), and -72 at 700. The root is still found, but a
small change of alpha or of cp( RT ) would leave the bracket, and `create_cp` would store the last iterate
without an error: it tests neither the sign change nor the final residual. The comment "only crosses above about 350 K" becomes false.

**R-b, checked and closed.** The line does not vanish at 0 K, so the provisional alpha spline differs from
the final one near 0 K. `create_cp` samples it only at 250 K and above, where both are the same line:
density differs by 4e-10 relative.

**R-c.** `Alloy` reads alpha of its components (`cl_Material_Alloy.cpp:380`). The components are pure
metals from a chemical formula; no shipped deck uses Hastelloy as one.

## 4. Ordered steps

- [x] **R1** `create_alpha`: the line and its hold value; `mTAlphaPlateau` = 873.15 K. The solve for the
      maximum of the cubic (`:181-185`) is deleted: for a line it divides by zero. Cite Radcliff 2019, the Haynes data sheet and the erratum.
- [x] **R2** `create_alpha_cryo`: anchor on the new curve; correct the comment about the old polynomial.
- [x] **R3** `create_cp`: bracket from 200 instead of 300 K, a `BELFEM_ERROR` if its ends have the same sign
      and one after the loop if the residual is above 1e-9 J/(kg K). Both comments corrected ( `:386`, `:394-396` ).
- [x] **R4** Header: data sources and the comment on the plateau.
- [x] **R5** Test `tests/physics/test_MaterialExpansion.cpp` (new), **added to `SOURCES` in
      `tests/physics/CMakeLists.txt`**. Public `alpha( T )`, integrated numerically: (a) dL/L at the 19 points
      of §2 within 0.015 % ( fit: 0.011, old curve: up to 0.10 ); (b) 10..273 K inside [ 0.185, 0.225 ] %;
      (c) the Haynes coefficients as secants from 24 C within 10 % ( largest 9.1 % at 100 C ); (d) alpha
      positive and rising, 4..293 K. Raw `alpha_custom` through a probe class: (e) equal values on both sides
      of the split and of 873.15 K. Public `cp`: (f) 427 at 293.15 K; finite, positive and rising from 20 to
      1600 K; no jump at 100 and 250 K.
- [x] **R6** Docs: `thermal_expansion_from_heat_capacity.md` §7b (table, text), `material_property_sources.md`
      (alpha source, 427 is the Haynes data sheet, reference rows with the names the source comments use), the stale
      `cl_Material_Metal.cpp:612`. `check_citations.py`. Language sweep.
- [x] **R7** Gate: in a sandbox under `/tmp`, `material hastelloy` before and after, cp and alpha against
      the port; the new test fails on the old curve;
      `make check`; the repository's example decks are not rerun.
- [x] **R8** Devlog, index line; a note that results with `builtin : hastelloy` above 100 K move with cp.

## 5. Open questions (for Christian)

- **O1** **RESOLVED 2026-12-13, Christian: the line of §2.** The question was: The two dilatometer results differ by 13 %; the new curve lies
  between them. Clark's table (Cryogenics 8, 282 (1968), 10.1016/S0011-2275(68)80003-7) would help, though for Hastelloy C.
- **O2** Not part of this plan: Project-Rat reports that Lu's own cp at room temperature is 392, not
  427 J/(kg K), and that BELFEM's lambda is 17 to 28 % below Lu's Fig. 6 at 10..20 K. Not checked
  against Lu's paper. With 392 the fit to Radcliff improves slightly (rms 0.0045 %).
- **O3** The thin-shell mesh does not contract, so `density( T )` is served but not used by a kernel.
  No action.

## 6. Definition of done

- [x] Christian approved the numbers of §2.
- [x] R1 to R8 done, both juries reconciled, `make check` green.

## 7. Audit trail

- Exchange thread: `tmp/ai_exchange/review_hastelloy_expansion.md`.
- Codex: test not in the CMake list, cp untested, no residual test, data not recorded, slope at the split not
  stated, "sound" too strong. Grok: the two Debye temperatures mixed up, second stale comment, division by zero
  in the plateau solve, jump test blind behind the spline, citations gate. All confirmed in the source and taken
  over. Refuted by the port: Grok's concern that cp keeps a provisional density ( 4e-10 ).
- Code round: test name and tolerance, a wrong slope comment in the test, two stale line citations, the rounded
  corner at 873.15 K, the 13 % not to be read as an uncertainty. All corrected; none touched the curve.
- Found by the new test on the old source: raw alpha jumped by 0.07 % at the split, because the split ( 231.35 K )
  lies above the old plateau ( 226.34 K ) while the anchor came from the cubic.
