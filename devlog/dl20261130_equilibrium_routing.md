# All-gas lists use the element-potential equilibrium

**Date:** 2026-11-30
**Purpose:** the all-gas routine returned an element present below 1e-9 as zero and conserved small elements poorly.
Christian decided the routing, the refusal below 1e-12 and documenting the limit (relayed).
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, `cl_Gas.hpp`, docs), `tests/physics/gasmodels`
**AIs involved:** Claude (measurements, change, tests); code jury: Codex, Grok
**Status:** committed 2026-12-01 together with the cure of the low-temperature case
(`dl20261201_equilibrium_component_switch.md`); the regression for lists fed with absent elements was closed by the
dependent-elements change; `make check` 19/19 (Blaze release)
**Plan:** `todo/gas_equilibrium_limits.md` (R2)

## What changed

* A list of two or more species without ions is solved by the routine that handled lists with condensed species
  (Gordon and McBride 1994); its convergence criterion is unchanged. Ionised lists keep the other routine.
* The usage guide states the two paths and the trace limit; the module README example passes a feed (a zero vector is
  refused since 8565f6a).

## What a caller sees differently

* Mole fractions move by up to 2.4e-9 (air, methane and oxygen, water and argon traces, 200 to 12900 K).
* An element below 1e-12 of the largest is refused with an error; before, it was returned as zero.
* A species between about 1e-20 and 1e-9 is returned non-zero.
* Default air: largest element error 2.5e-6 (before 3.0e-6), median 3.4e-9 (before 2e-10).

## Measured

Out of tree, Armadillo and Blaze, old routine against new, same states:

| lists | states | failures before / after | largest element error before / after |
|---|---|---|---|
| default air | 425 | 0 / 0 | 3.0e-6 / 2.5e-6 |
| methane and oxygen | 2030 | 0 / 0 | 9.8e-7 / 1.1e-12 |
| water or argon trace in nitrogen | 3400 | 9 to 13 / 0 | see the guide's table |

A balance relative to each element's own amount does not converge for a trace bound in a compound (plan, section 6a);
correcting the dominant species after convergence makes the elements exact but not the species, because the trace is
below the convergence tolerance. Neither is part of this change.

## Not covered

Dependent species lists (still an error), ionised lists.
