# The element-potential equilibrium switches to components after a singular solve

**Date:** 2026-12-01
**Purpose:** cold states near stoichiometry stopped with a singular system; cure it so the routing of all-gas lists can
be committed with it.
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, `cl_Gas.hpp`, usage guide), `tests/physics/gasmodels`
**AIs involved:** Claude (change, measurements); code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high; Codex
`gpt-6-luna`/medium language sweep of the guide paragraph
**Status:** committed with the routing (`dl20261130_equilibrium_routing.md`); `make check` 19/19 (Blaze release), gas
suite 60/60 on Armadillo and Blaze
**Plan:** `todo/gas_equilibrium_singular.md` (R1b, O4)

## What changed

* `compute_equilibrium_condensed` iterates on `mEqTable`, a per-call copy of the formation table. On the first `gesv`
  with a positive status, `switch_to_components` picks as many components as there are kept balances (present
  condensed species, then gas species by current amount, Gram-Schmidt over the kept rows), inverts their element
  matrix by Gauss-Jordan and rewrites the table and the element amounts in that basis; the iteration continues from
  its amounts with a fresh iteration count. Coefficients within 1e-10 of a multiple of 1/24 are snapped, so the major
  species get exact zeros in the other balances. After convergence the element balances are checked in the original
  basis to 1e-10 of the largest element.
* One switch per call. A second singular solve, species that span fewer balances than kept, or a pivot below 1e-8 give
  today's error. No restarts and no reduction: the plan's S1-S3 were dropped for the switch (O4).
* Adapted from Gordon and McBride 1994, §3.6, which also drops one balance; keeping the count lets an excess of one
  element keep a balance of its own.

## Measured

Out of tree, probes linked against the release build trees, routed tree with and without the switch:

| map | states | singular without / with | solved before: changed | recovered states |
|---|---|---|---|---|
| low T: H2/O2 and CH4/O2, offsets 1e-3 to 1e-14 both signs, reversed list, scaled feed, radical-only lists; 1 Pa-300 bar, 200-450 K | 32 589 | 2369 / 0 | 0 of 30 220 (all 17 digits, Blaze) | element fractions within 1.4e-12 of the feed; 1974 also answered by devel's all-gas routine, mole fractions within 5.1e-10 |
| wide: air, CH4/O2, water traces, H2/O2, the dependent lists, graphite lists, NH3, ions; 10 Pa-100 bar, 200-6000 K | 1064 | 112 / 112 | 0 of 952 | none |

* The 112 are `CO2, N2, C(gr)` and `CH4, N2, C(gr)` fed without graphite: the species span fewer balances than kept, so
  the switch is refused and today's error stays (documented in the guide).
* Armadillo against Blaze, with the switch: the same states fail, results within 6.8e-14.
* Against devel's all-gas routine (the routing's own change): no state lost on either map; differences up to 2.1e-9, in
  traces that routine returns as zero below 1e-9.
* The new test `Equilibrium_CoincidentBalances` fails with the switch disabled (singular error) and passes with it.

## Audit

Code jury, round 1: no P0, no P1. Codex and Grok confirm the basis change and its consistent use in the step, the
condensed test and the multipliers, and that a state never singular cannot move. Applied, P2: a pivot guard in the
inversion (Grok, Codex), an insertion sort for the candidate order instead of `std::stable_sort`, which may allocate
(Codex), the citation marked as an adaptation (Codex). Probe outputs identical before and after these fixes on both
backends. Not changed: the 1e-10 tolerance is not carried through the basis change, so a converged switched state
could be refused by the final balance check, or iterate longer, when the component matrix scales strongly (both); an
error, not a wrong mixture, and not seen in the maps. Exchange `review_eq_component_switch`.

## Not covered

Graphite lists fed without graphite (O4); lists in which two or more pairs of balances coincide; a condensed component
removed after the switch that makes the system singular again (error by design); Linux builds.
