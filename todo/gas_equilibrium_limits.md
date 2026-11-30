# Limits of the older gas routines: trace amounts, inputs, dependent lists, cubic models, build difference

**Date:** 2026-11-29
**Purpose:** repair or refuse what the all-gas chemical equilibrium and the cubic gas models do silently or cannot do,
and settle why the two linear algebra backends give property values that differ by up to about 2.4e-6.
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, `cl_GM_EoS_Cubic.cpp`), `tests/physics/gasmodels`
**AIs involved:** Claude (exploration, measurements, plan); plan jury: Codex, Grok
**Status:** PLAN, audited (both approve with changes, folded in 2026-11-29); approved with the decisions of section 4
(Christian, relayed). Input checks committed (8565f6a). Order decided 2026-11-30: R3 (dependent elements) before the
routing; R3 committed. The routing (R2) is coded and waits uncommitted: decided 2026-11-30 (Christian, relayed) that the
low-temperature case of section 6b is cured in the solver first; all-gas lists keep the old routine until the routing
passes its acceptance sweep without a regression.

> **Scope guards:** no change to the mixture-with-condensed-species results except where a step says so. No change to
> thermodynamic data. Nothing under `nonfree/`. Spline coefficients are not touched without a separate approval (O5).

## 1. Current behaviour

Measured 2026-11-29 out of tree against the Armadillo build (high confidence, run):

| # | Case | Today |
|---|---|---|
| L1 | all-gas list, a species or element below 1e-9 (`N2` with 5e-10 `Ar`; `H2O` 5e-10 in air species) | set to zero without a message; the element is gone, also from later calls (`cl_Gas.cpp`, end of the all-gas branch) |
| L1 | same through the condensed-species routine | 5e-10 kept, but returned as 5.008e-10: its balance residual is absolute (1e-10 of the largest element, `cl_Gas.cpp:2415`), 0.16 % of this trace; below 1e-12 of the largest element refused |
| L2 | `T <= 0`, `p <= 0`, `T` not a number, a negative or all-zero feed (the cases probed, `p7.out`) | all-gas: returns not-a-number for every species, no message; condensed routine: refuses them, but passes an infinite `T` or `p`, has no length check on the feed and lets a fraction in [-1e-12, 0) into the element amounts; a one-species list is not checked at all |
| L3 | species list whose element columns are linearly dependent (`N2`, `H2O`) | both routines stop with a singular-matrix error; such a list is legitimate (nothing can react) |
| L4 | Peng-Robinson or Soave-Redlich-Kwong gas listing a species without critical data (`N`, `O`, `H`; also at zero fraction) | cannot be built: "No physical gas root for T=nan" |
| L5 | Armadillo against Blaze build | mole fractions differ by up to 8.5e-7, species properties by up to 2.4e-6, mixture properties by up to 2.1e-6 (test states, to 6000 K) |

Correction: an earlier note (devlog of c94f8e0, "Open") says the all-gas branch ignores the status of its linear
solve. It does not: `gesv` stops with an error by default (`fn_gesv.hpp:261`). To be corrected in that devlog.

## 2. Findings that decide the options

- **One routine could serve most lists.** `compute_equilibrium_condensed` run on two all-gas lists (7 species of air; 9
  of methane and oxygen; 300-6000 K, 100 Pa to 300 bar, 117 states each, `p9.cpp`, `p9.out`): no failure, finite output,
  mole fractions equal to the all-gas routine's within 1e-9, about twice as fast. Relative differences up to 2e-4 occur
  for species above 1e-7; which routine is the more accurate there is not checked. Two inventories are not proof of
  replacement. It refuses ionised species, with or without a condensed one (a test pins this), and a one-species list
  never reaches either solver (`cl_Gas.cpp:2051`), which must stay so: a single molecule such as `H2O` has dependent
  element columns. The only caller in `src` is `remix_to_equilibrium`.
- **L4: the construction failure has one cause, the support behind it does not follow.** `init_common` gives species
  without critical data `a = b = 0`; the starting guess of the mixture's critical temperature
  (`eval_critical_point`, `cl_GM_EoS_Cubic.cpp:797-805`) sums over all species, and `0 * NaN` is not zero. Restricting
  the sum to species with data, renormalised, builds the lists tried (scratch copy), and an all-data list prints the same
  15 figures. Not covered by that: a list whose species with data are all at zero fraction (the sum divides by zero, at
  construction or at a later remix) or at a tiny one (the guess runs away); the species-wise volume of a species without
  data stays at its initial zero instead of an ideal-gas volume (`cl_GM_EoS_Cubic.cpp:602,919,943`); mixture critical
  data feed the high-pressure transport (`cl_Gas.cpp:891-905,1160-1181`), untested. The physical meaning of a radical
  with `a = b = 0` rests on the code, not on literature.
- **L5 cause.** `vector /= scalar` and `matrix * vector` round differently in the last bit; polynomials with
  coefficients in absolute temperature (joining polynomials, every cubic spline) amplify this by up to 1e10. With the
  three places written as loops in a scratch copy, species properties, frozen mixtures, equilibrium compositions and
  caloric values agree between the builds to 1e-14; transport after an equilibrium still differs by 3.4e-7. Both builds
  are equally far from the data they interpolate (transport splines miss their knots by up to 2.1e-6 at 6000 K). One
  cubic with coefficients in `T` is off by 6e-7 at 6000 K, in `T - T_k` exact to printed precision.

## 3. How this relates to the active-species plan

The active-species plan (`gas_active_species.md`, to be written) proposes: a species is inactive exactly when its mole
fraction is **0.0**, no threshold. What becomes exactly zero is then decided here, by the equilibrium: today anything
below 1e-9 (all-gas) or at the floor `ln(n_j/n) = -46`, about 1e-20 (condensed routine). One ruling settles both: **O1**.

## 4. Open questions (Christian decides)

- [x] **O1** trace amounts in all-gas lists. Decided 2026-11-30: route to the element-potential routine every list of
  two or more species that holds no ion, with that routine's balance criterion unchanged (1e-10 of the most abundant
  element); an element below 1e-12 of the largest is refused; the limit below about 1e-7 is documented with measured
  numbers. No relative criterion, no correction after convergence, no change of basis (section 6a). Ionised lists stay on
  the other routine; ions with a condensed species stay refused; a one-species list keeps its path.
- [x] **O2** (8565f6a) inputs: always-active errors for a wrong vector length, a value that is not finite, `T <= 0`, `p <= 0`, a
  fraction below -1e-12 and a sum that is not positive; fractions in [-1e-12, 0) set to zero before use; the one-species
  path checks the same `T` and `p`. Proposed: yes, in both routines.
- [x] **O3** (decided: (a)) dependent element columns. (a) Balance an independent set of elements, chosen over **all species that can
  take part, gas and condensed candidates** (`CO2` with graphite is parallel in the gas alone and independent with the
  solid), with a stated rank tolerance, and check every dropped balance afterwards; full-rank systems keep their matrix
  unchanged; the ion branch the same or a message. (b) Refuse with a message that names the cause (the present one
  blames condensed species). (c) Leave. Proposed: (a).
- [x] **O4** (decided: (a)) cubic models and species without critical data. (a) Refuse such a list at construction, naming the species.
  (b) Support it: critical-point guess over species with data, an error whenever their summed fraction is zero or below
  a stated bound, species-wise volume and transport defined and tested; needs a source for the mixing rule. (c) Supply
  critical data (needs a source). **Proposed: (a)** now; (b) only with literature behind it. (Changed after the audit.)
- [x] **O5** build difference: superseded by `gas_backend_alignment.md` (900a851).
- [x] **O6** (decided) non-convergence stays an abort. `doc/coding_philosophy.md` asks for a status where a caller can retry;
  `compute_equilibrium` returns nothing today. Proposed: not part of this plan.

## 5. Steps (each: code, test with a falsifier, both builds, code jury, report before commit)

- ~~**R1** wider thresholds for the build difference~~ (superseded, O5).
- [x] **R2a** (O2) input checks; 8565f6a.
- [ ] **R2** (O1) routing. Tests: dispatch of one-species, ion, inert lists; a scaled feed, alternating inventories and
  absent elements on one object, one element only; a trace kept and conserved to bounds above the measured errors;
  reference compositions within their tolerances. Falsifier: the routing undone. Documentation of the limit.
- [x] **R3** (O3) element-potential routine balances the independent columns; the other routine names the cause. Tests:
  lists that cannot react return the feed; a reaction between species of equal element proportions against the
  equilibrium condition; an element becoming absent between calls; the refusals. Falsifier: columns chosen from the gas
  species only.
- [ ] **R4** (O4) test: PR and SRK refuse `N`, `O`, `H` by name, build every list they build today with unchanged values.
- [ ] **R5** usage guide and module README; correct the devlog note on the solve status.

## 6a. Measured: a relative balance fails for bound traces

Water as a trace in nitrogen (list of 10 species, 250-12900 K, 10 Pa-300 bar, 425 states per level), run out of tree:

| criterion | trace 1e-11 | 5e-10 | 1e-7 | 1e-3 |
|---|---|---|---|---|
| relative per element (tried, not taken): states that do not converge | 419 | 412 | 126 | 0 |
| absolute (taken): all converge, median element error | 2.5 | 8e-3 | 1e-8 | 3e-13 |
| old all-gas routine: element lost | all | all | 59 % of states off by more than 1e-6 | - |

An inert trace (argon) meets 1e-10 with the relative criterion in all states. For water, nearly all of H and O sit in
one species, so the split between the leftover H2 and O2 hangs on balance differences far below the round-off of the
element amounts; the system is close to singular and the minor species jump from step to step. A lower species floor
(-90) and 5000 iterations do not help (889 and 882 of the same states still fail).

## 6b. Found by the routing's code jury: absent elements leave dependent columns

A list that is independent as a whole, fed so that an element is absent or nearly so, leaves species whose elements
only occur together; the element-potential routine stops with a singular system where the other routine answers.
Run out of tree, old against routed, at 600, 2000 and 4000 K, 1 bar:

| list | feed | routed |
|---|---|---|
| `N2, H2O, CO, C` | `N2`, `H2O` | error at all three |
| `N2, H2O, CO, CH4` | `N2`, `H2O` | error at all three |
| `CO2, N2, NO, H2` | `CO2` | error at all three |
| `H2O, Ar, OH, H, CO` | `H2O`, `Ar` | error at 600 K only: the species that separate H from O are too small |

Acceptance for R2: these cases, old against new, with the other routine's answer as reference, beside the earlier
sweeps. The last is numerical rather than structural; what remains of it after R3 is measured and put to Christian,
with which real cases reach it and the effect on a result.

## 6. Not covered

Linux builds; temperatures above 6000 K in L5 (one cubic is off 4e-6 at 12000 K); the heat-capacity spline's distance of 1e-4 from the data polynomial near
215 K (equal on both builds, not looked into); callers outside this repository, which see whatever O1 changes in `remix_to_equilibrium`.

## 7. Audit trail

2026-11-29, Codex `gpt-6.1-terra`/high and Grok `grok-4.7`/high, both approve with changes. Folded in: routing for ions,
solids and one-species lists (Grok); relative balance criterion and ratio form of the trace test (both); rank over all
candidate species (Grok); zero critical-data fraction, species-wise volume and transport, hence O4 proposal changed
(both); input checks the condensed routine lacks (both); named tolerances in R1 (both). Probe sources and outputs:
`tmp/gaseq/backend/` of the calling tool. Exchange `review_gas_limits`.
