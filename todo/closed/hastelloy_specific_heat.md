# Hastelloy C-276: specific heat follows the measurement at 30 K and above 120 K

**Date:** 2026-12-13
**Purpose:** cp of the builtin `hastelloy` is 9 % above the measurement from 200 to 300 K and up to 12 % above it near 30 K.
**Module:** `src/physics/materials` (+ `tests/physics`)
**AIs involved:** Claude, Codex and Grok (jury)
**Status:** ✅ COMPLETE (2026-12-13). `make check` 19 of 19 in a sandbox ( Blaze, release, all optional suites ); the new test fails on the old
code and passes on the new one. Plan and code juries: Codex gpt-6.1-terra high, Grok grok-4.7 high. Left open: O1, O2.

> **Scope guards:**
> - Only cp of Hastelloy C-276. `lambda`, `rho`, `E`, `nu` and the straight line of alpha above its split keep their data.
> - alpha below the split ( 231 K ) moves, because that branch is alpha = C( T ) cp( T ) by construction (§3).
> - Lu's two formulas ( 15..40 K and 40..120 K ) keep their coefficients; so does the polynomial below 8.9 K. `rho` here is the resistivity; the mass density follows alpha and moves by less than 0.03 %.

## 1. Defect

`HastelloyC276::create_cp` (`cl_Material_HastelloyC276.cpp:274-438`), compared with the measured curve of
Lu, Choi, Zhou 2008 ( 10.1063/1.2899058 ). The paper itself could not be opened; the curve was read from the vector
graphics of Fig. 3 of Lu et al., arXiv 1704.04275 ( same first author ), which replots it: 190 points, 2..303 K.

| T | measured | today | |
|---|---|---|---|
| 30 K | 20.2 | 22.7 | +12 % |
| 40 K | 43.3 | 46.9 | +8 % |
| 77 K | 163 | 162 | −0.5 % |
| 150 K | 310 | 328 | +6 % |
| 200 K | 353 | 384 | +9 % |
| 293 K | 390 | 427 | +9 % |

- **30 K:** the formula for 15..40 K is in the code, but a root search leaves it at about 19 K and bridges to 56 K, so that
  the bridge has its inflection point there. The bridge is too high.
- **Above 120 K:** the Debye tail is fitted to 427 J/(kg K) at 293.15 K, a typical value of the Haynes data sheet, and the
  bridge from 100 to 250 K carries that down. The measurement reaches 392 at 300 K. ( 3R/M = 403 for the alloy. )

Effect: the heat taken up between 77 and 300 K is 77.6 kJ/kg against 72.4 measured, +7 %.

## 2. Fix

| piece | today | new |
|---|---|---|
| Lu 15..40 K | 15 to ~19 K | 15 to 40 K |
| cubic bridge | ~19 to 56.3 K, start found by root search | 40 to 56.3 K ( end unchanged: inflection point of the next formula ) |
| Lu 40..120 K | 56.3 to 100 K | 56.3 to 120 K |
| cubic bridge | 100 to 250 K | 120 to 300 K |
| Debye tail | from 250 K, 427 at 293.15 K | from 300 K, **392 at 300 K** |

The only new material value is 392 at 300 K; 40 and 120 K are the limits of Lu's formulas. The first bridge loses its continuous
second derivative at 56.3 K, which the root search had enforced; nothing needs it. Moving the anchor alone does not work: the Debye tail is steeper than the data, and with the
old bridge cp is 4 to 5 % low around 200 K. The root search for the first bridge goes away.

## 3. What moves ( Python port of the class )

| range | mean / max deviation from the data, today | new |
|---|---|---|
| 25..42 K | +10.5 / 12.5 % | −0.1 / 0.9 % |
| 42..60 K | +4.3 / 6.5 % | +2.6 / 3.4 % |
| 60..100 K | −0.1 / 0.9 % | same |
| 100..160 K | +4.0 / 6.5 % | +1.7 / 1.9 % |
| 160..230 K | +8.8 / 9.1 % | +0.3 / 1.2 % |
| 230..304 K | +9.2 / 9.7 % | −0.8 / 1.3 % |

- cp: 293.15 K 388.7, 400 K 433 ( was 455 ), 600 K 488 ( 498 ). Above 300 K there are no data; the tail is an extrapolation.
- cp rises monotonically; steepest slope 3.4 J/(kg K) per kelvin at 50 K. Heat 77..300 K: 72.7 kJ/kg.
- alpha: 77 K 4.74e-6 → 5.20e-6, 150 K 9.54e-6 → 10.07e-6, unchanged from the split upward. Contraction 293..4 K 0.228 % →
  0.236 % ( measured 0.239 % ), expansion 10..273 K 0.204 % → 0.212 % ( measured 0.194 and 0.219 % ). Largest deviation from the
  dilatometer points 0.010 % ( was 0.011 % ). alpha/cp still falls monotonically.
- The fitted Debye temperature goes from 317 to 541 K. It stays a fitting parameter. Nothing outside the class reads it.

## 4. Steps

- [x] **R1** `create_cp`: the switches and anchor of §2; delete the root search for T2.
- [x] **R2** `tests/physics/test_MaterialExpansion.cpp`: the value 427 goes; twelve points of the measured curve from 25 to 300 K within 4 %
  ( today's code fails at 31, 39, 157, 199, 249 and 300 K at least ), a walk over the raw law for value and slope at the joins, the anchor, and the existing
  walk to 1600 K ( rise, no jump ) stays.
- [x] **R3** documents: class header; `material_property_sources.md` ( cp row, source row, both places on lambda; the claim that lambda is Wiedemann-Franz only is wrong, the code adds a
  phonon polynomial without a recorded source ), `thermal_expansion_from_heat_capacity.md` ( both tables, last paragraph of the Hastelloy part ).
- [x] **R4** gate: the new test fails on today's code and passes on the new one; `make check` in a sandbox under `/tmp`.

## 5. Open

- **O1** cp above 300 K has no data in this class.
- **O2** lambda is 12 to 16 % below the author's points at 10..20 K; left as it is. The 17 to 28 % in the devlog of the expansion fix are
  Project-Rat's reading and are too large.
