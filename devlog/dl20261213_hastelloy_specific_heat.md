# Hastelloy C-276: the specific heat follows the measurement

**Date:** 2026-12-13
**Purpose:** Correct cp of the builtin `hastelloy` near 30 K and above 120 K.
**Module:** `src/physics/materials`, `tests/physics`
**AIs involved:** Claude (plan, code), Codex gpt-6.1-terra high and Grok grok-4.7 high (plan jury and code jury), Codex gpt-6-luna medium (language pass)
**Status:** done, committed on `devel`
**Verification:** `make check` 19 of 19 in a sandbox under `/tmp` (Blaze, release, all optional suites); the new test fails on the old source ( 8 of 12 points ) and passes on the new one; two mutations ( anchor 393, slope at 56 K off by 3 % ) each turn a test red. Armadillo not run.
**Literature References:** Lu 2008, Lu 2017 (arXiv 1704.04275), Haynes C-276 data sheet (`material_property_sources.md`)
**Exchange:** `review_hastelloy_cp`

## What prompted it

The open question of the expansion fix ( [dl20261213_hastelloy_thermal_expansion](dl20261213_hastelloy_thermal_expansion.md) ): Project-Rat
reports cp(RT) = 392, not 427, and lambda 17 to 28 % low. Christian asked for a check, then: "fix the hastelloy as you suggest"
( cp at 30 K and above 120 K, lambda untouched ).

## What the check found

The 2008 paper could not be downloaded. Its first author replots the Hastelloy data in arXiv 1704.04275, Figs. 3 ( cp ) and 4 ( lambda ),
as vector graphics; 190 cp and 58 lambda points were taken from the marker coordinates and the axis ticks.

| T | measured | before | after |
|---|---|---|---|
| 30 K | 20.2 | 22.7 | 20.2 |
| 40 K | 43.3 | 46.9 | 43.7 |
| 77 K | 163 | 162 | 162 |
| 150 K | 310 | 328 | 316 |
| 200 K | 353 | 384 | 356 |
| 300 K | 392 | 429 | 392 |

- 30 K: Lu's formula for 15..40 K was in the code, but a root search left it at about 19 K, so that the bridge to 56 K had its
  inflection point at its end. The bridge was too high.
- Above 120 K: the Debye tail was fitted to the data sheet's typical value.
- lambda: 12 to 16 % low at 9 to 20 K, 6 % low at 150 to 200 K. Project-Rat's 17 to 28 % rests on points read too high below 30 K.
  This replaces the figure in the devlog of the expansion fix.

## What landed

Bridges 40 to 56.3 K and 120 to 300 K, Debye tail from 300 K fitted to 392 there. The root search is gone. An anchor change alone was
rejected: with the old bridge cp falls 4 to 5 % low around 200 K, because the Debye tail is steeper than the data.

alpha below 231 K is tied to cp and refitted: 77 K 4.74e-6 to 5.20e-6. Contraction 293 to 4 K 0.228 to 0.236 % ( dilatometer 0.239 % ).

## What the juries changed

Plan: six pieces meet, not five; the walk to 1600 K had to stay; the lowest switch is 8.9 K. Code: the join test had copied
coefficients and would have passed at the wrong place if they drifted, so it now walks the whole raw law; a tight test of the anchor;
the source table gave the inflection point as a limit of Lu's formula.

## Open Questions

- No cp data above 300 K. The tail gives 433 at 400 K and 488 at 600 K.
- The slope of cp is 0.30 at 260 K and 0.51 J/(kg K^2) at 300 K, where the data flatten to 0.24.
- The phonon part of lambda has no recorded source.

## Files Updated

`cl_Material_HastelloyC276.{cpp,hpp}`, `tests/physics/test_MaterialExpansion.cpp`, `material_property_sources.md`,
`thermal_expansion_from_heat_capacity.md`, `todo/closed/hastelloy_specific_heat.md`, `todo/README.md`.
