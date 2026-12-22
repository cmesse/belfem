# Hastelloy C-276: the retracted thermal expansion is replaced

**Date:** 2026-12-13
**Purpose:** Replace the expansion coefficient of the builtin `hastelloy`, whose source figure was retracted.
**Module:** `src/physics/materials`, `tests/physics`
**AIs involved:** Claude (plan, code), Codex gpt-6.1-terra high and Grok grok-4.7 high (plan jury and code jury), Codex gpt-6-luna medium (language pass)
**Status:** done, committed on `devel`
**Verification:** `make check` 19 of 19 in a sandbox under `/tmp` (Blaze, release, all optional suites, serial and MPI suites); the new test fails on the old source and passes on the new one; `material hastelloy` before and after
**Literature References:** Lu 2008, Lu 2020 (erratum), Radcliff 2019, Clark 1968, Haynes C-276 data sheet (`material_property_sources.md`)
**Exchange:** `review_hastelloy_expansion`

## What prompted it

`HastelloyC276::create_alpha` was fitted to Fig. 2 of Lu 2008. The authors retracted that figure in 2020: x-ray
diffraction without a reference sample, significant systematic errors, no corrected data. The old class
reproduced the retracted value, 0.297 % between 10 and 273 K. **Ruling (Christian): the line below, out of
four options** ( closer to the data sheet, wait for Clark's paper, leave as is ).

## What landed

Above the split at 231 K: alpha = 12.0e-6 + 5.0e-9 ( T - 293.15 ), constant above 873.15 K. Below it the
anchored c_p branch, same code, new anchor. The two coefficients are a least-squares fit of the composite curve
as dL/L to 19 points of Radcliff 2019 and to the six mean coefficients of the Haynes sheet.

| | old | new | data |
|---|---|---|---|
| expansion 10..273 K | 0.297 % | 0.204 % | Radcliff 0.219, Clark 0.194 ( Hastelloy C ) |
| contraction 293..4 K | 0.331 % | 0.228 % | Radcliff 0.239 |
| mean alpha 24..100 C | 17.0e-6 | 12.2e-6 | Haynes 11.2e-6 |
| alpha at 77 K | 6.96e-6 | 4.74e-6 | |

`create_cp` fits a Debye temperature to cp( 293.15 K ) = 427. With the new curve the root moves from 368 to 317 K,
17 K above the old lower end of the search. The search now starts at 200 K and stops with an error if its ends
have the same sign or the result has not converged.

**Effect on runs.** No kernel reads alpha. Binary, old against new: rho, lambda, E, nu identical; cp unchanged
below 100 K and at 293 K, at most +1.2 % ( 213 K ) in between, -1.1 % at 400 K, -2.0 % at 600 K, -2.4 % at 1000 K,
-9.9 % at 1600 K. Thermal results with `builtin : hastelloy` above 100 K move accordingly.

## What the juries changed

Plan: the test was missing from the CMake list, cp had no test, the old plateau solve would have divided by zero
for a line, the Debye loop stored its last iterate without a check, the 19 points were not recorded. Code: a wrong
slope comment and a misleading name in the test, two stale line citations, the 13 % between the dilatometers not
to be read as an uncertainty of the curve. Refuted by a port of the formulas: that cp keeps a provisional density
( 4e-10 relative ).

The new test also found that the old raw alpha jumped by 0.07 % at the split, which lay above the old plateau.

## Open Questions

- Project-Rat, which ported this class, reports that Lu's own cp at room temperature is 392, not 427 J/(kg K),
  and that lambda is 17 to 28 % below Lu's Fig. 6 at 10 to 20 K. Not checked against the paper; material data,
  so Christian decides.
- cp still rises steeply above about 1400 K, because nu approaches 0.49 and the bulk modulus grows. Old behaviour,
  less strong now.
- The Radcliff points were read from a slide by Project-Rat; spot-checked at 4, 100, 200 and 250 K. Clark's table
  (10.1016/S0011-2275(68)80003-7) was not available.

## Files Updated

`cl_Material_HastelloyC276.{cpp,hpp}`, `tests/physics/test_MaterialExpansion.cpp` (new), `tests/physics/CMakeLists.txt`,
`thermal_expansion_from_heat_capacity.md`, `material_property_sources.md`
