# Equilibrium states where two element balances coincide

**Date:** 2026-11-30
**Purpose:** the element-potential equilibrium stops with a singular system at low temperature when two element balances
differ only through species that are, or are driven during the iteration, below round-off. Cure it inside that routine,
acting only after a singular solve, so that the routing of all-gas lists (`gas_equilibrium_limits.md`, R2) can follow.
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, `cl_Gas.hpp`), `tests/physics/gasmodels`
**AIs involved:** Claude (measurements, plan); plan jury: Codex, Grok
**Status:** DONE 2026-12-01: the component switch of §6b is in the source (O4: switch only; S1-S3 of §3 are superseded
and not built; graphite lists fed without graphite stay an error), tests and code jury done, committed with the routing
(`devlog/dl20261201_equilibrium_component_switch.md`). Open: O5. Christian decided 2026-11-30 (relayed) that this comes before
the routing; all-gas lists keep their present routine until the routing passes its acceptance sweep.

> **Scope guards:** no change of any result of a state that solves today in the element-potential routine (same bits).
> No change of thermodynamic data, of the convergence criteria or of the old all-gas routine. Nothing under `nonfree/`.

## 1. Current behaviour

Measured 2026-11-30, Armadillo, out of tree: the routine all-gas lists use today (907422a) against the routed tree
(907422a plus the uncommitted routing); 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000, 1200, 1500, 2000, 3000 K at
100 Pa, 1 bar, 100 bar (42 states per list and feed). Probes `p36.cpp`, `p37.cpp`, outputs `o36_*`, `o37_*` in
`tmp/gaseq/backend/` of the calling tool.

| list | feed | routed: singular | today's routine fails |
|---|---|---|---|
| `H2O, Ar, OH, H, CO` | water, argon | 20 states: to 600 K at 100 Pa, to 700 K above | 10 states, to 400 K |
| `H2O, OH, H, N2` | water, nitrogen | the same 20 states | none |
| `H2, O2, H2O, OH, H, O` | H2 : O2 = 2.000001 : 1 | 6 states, 200-300 K | none |
| the same | 2.00000001 : 1 | 5 states, 250-300 K | none |
| `CH4, O2, CO2, H2O, CO, H2, OH, H, O, N2` | CH4 : O2 = 0.999999 : 2 | 4 states, 200-250 K | none |
| the same | 0.9999999999 : 2 | 4 states, 200-300 K | 9 states, 200-300 K |

No failure in the 42 states of: the H2/O2 list fed exactly 2 : 1, pure water, 4 : 1, with an H2 excess (of the 2 mol
fed) of 1e-2 to 1e-5, 1e-10 or 1e-12, or short by 1e-3, 1e-6 or 1e-10; the CH4 list stoichiometric, lean, in air, with
a CH4 excess (of 1 mol) of 1e-2 to 1e-12, or short by 1e-3. Wherever both answer, mole fractions agree within 9.3e-10.
At 1 bar the excess H2 of the 2.000001 : 1 feed, 4.9999975e-7 expected at 200-600 K, comes back from the routed routine
within 2e-14 of that wherever it answers, and from today's routine low by 1e-10 to 3e-10.

So the failures reach lists that hold H2 and O2, in a narrow band of feeds near stoichiometry, at 300 K and below.

Older, same message, independent of the routing: `CO2, N2, C(gr)` fed CO2 and N2, and `CH4, N2, C(gr)` fed CH4 and N2.

## 2. Cause

* The matrix of the correction equations (`cl_Gas.cpp:2247` ff.) has one row per kept element balance. Two rows differ
  only by the amounts of the species that do not hold the two elements in the common proportion. A species at the floor
  `ln(n_j/n) = -46` (`cl_Gas.cpp:2384`, `:2574`), about 1e-20, vanishes against amounts of order one, the rows coincide
  and the solve reports a singular matrix (`cl_Gas.cpp:2503`). (high: algebra and the error site)
* Gordon and McBride 1994, §3.6, Eq. (3.11), describe this singularity, name stoichiometric hydrogen and oxygen at low
  temperature as the example, and give two remedies: reset the species that were set to zero to `1e-6` and restart, at
  most twice; failing that, take one of the larger species holding both elements as a component, reduce the number of
  components by one and switch components. §3.2 (4) also lowers the floor to `ln(n_j/n) = -80` after a singular matrix.
  The routine implements neither.
* Two kinds of state arrive there. (A) The answer itself has no distinguishing species above round-off: the
  radical-only lists (`n_OH = n_H`, far below 1e-16 at 300 K). (B) The answer needs such a species, here the excess H2
  or O2 of 1e-6 to 1e-10. In both the stop depends on the path: it needs an iterate with an exactly zero pivot, and
  today's routine, or this one at a neighbouring temperature, solves states of the same kind. (medium: inferred from
  the feeds that fail; no iterate has been traced)
* The graphite case is (A) in another form: the selection of independent balances counts graphite as a candidate
  (`cl_Gas.cpp:2369`), which makes carbon and oxygen independent, but graphite is absent and the gas holds them one to
  two. (high)

## 3. Cure

All of it sits behind a failed solve: `gesv` returning a positive status (an exactly zero pivot,
`fn_gesv.hpp:218`). A solve that succeeds takes the same path with the same arithmetic as today. A negative status stays
an error. Scope: lists without ions, which is all this routine accepts.

* **S1 restart.** Every gas species held at the floor (`mEqLog` equal to `ln n + floor`) is reset to `1e-6` of the gas
  moles, amount and logarithm both, and the floor is lowered to `ln(n_j/n) = -80` for the rest of the call. Total gas
  moles and present phases are kept, the iteration counter restarts, matrix and right-hand side are rebuilt. At most two
  restarts per call; with no species at the floor, S2 follows at once. The step control (`tSize`) does not change. The
  report resets `n_j = 1e-6` and, after a singular matrix, raises its cutoff for dropping species to 80; the form here is
  an adaptation to a routine that clamps instead of dropping.
* **S2 one reduced balance.** After the restarts, on a further singular matrix or a restarted iteration that does not
  converge: the significant species are the gas species with `n_j/n > 1e-8` and the present condensed species. The
  independent balances are selected over them (`select_independent_elements`, its tolerance). A further species keeps
  their proportion when its element vector lies in the span of theirs to that tolerance; the others are set aside. Only
  a deficiency of **one** is handled: one balance dropped, one null direction `ν` in element space with `a_s·ν = 0` for
  every species kept and `r_j = a_j·ν` non-zero for every species set aside. The feed must satisfy `|ν·b| <= 1e-10` of
  the most abundant element, every element must keep a gas carrier, and a singularity among present condensed phases is
  not this case. Otherwise today's error. The set is rebuilt whenever the present phases change.
* **S3 the missing multiplier.** The kept species see only `a·π` of the reduced solution. The set-aside ones see
  `π = π_reduced + z ν`, with one unknown `z`: a gas species has `ln(n_j/n) = a_j·π(z) - g_j - ln(p/p0)`, a condensed
  one may stay absent only if `g_c - a_c·π(z) >= 0` (the test of Eq. (3.7)). The dropped balance is `Σ r_j n_j(z) = ν·b`
  over the set-aside gas species.
  - Gas species with both signs of `r`: the sum rises with `z`, one root; solve it (a scalar Newton iteration, the idea
    of the report's ion balance, Eqs. (3.13)-(3.15), applied to a null direction), then test the condensed ones at it.
  - One sign only, or none: `ν·b` must vanish within the bound; accept if some `z` exists at which every set-aside gas
    amount is negligible and every set-aside condensed species passes its test, else error.
  - Accept only if the set-aside amounts **together** are below `1e-10` of the gas and the balances of all elements,
    set-aside amounts included, meet `1e-10` of the most abundant one. The amounts are returned (O1).

S3 is what keeps S2 from turning an error into a wrong number, so the three are one change. It lives in a function of
its own that takes arrays, so that a test can hand it a wrong candidate. S1 and S2 are not yet shown to cure the
failing states; R1 finds out first.

Where S2 differs from the report: the report removes one component and switches the component basis of the system; the
plan keeps the element basis, solves the reduced balances and sets the species that do not fit aside. It reuses the
selection already in the source and is judged by S3. R1 also tries the narrower start of resetting only the species
that carry the dropped direction. Rejected: a component basis from the major species for every list; it changes the
bits of every state that works, and Christian declined a change of basis for the trace limit.

## 4. Cost and risk

| | |
|---|---|
| Code | about 200 lines: restart and reduction in `compute_equilibrium_condensed`, one function for S3 (estimate) |
| Run time | none for a state that solves today; a failing state runs up to some four iterations before it answers or errs |
| Lists that work today | all-gas lists keep their present routine until R5. In the element-potential routine no state that solves changes: a design argument (the new code is entered on a failed solve only), to be shown bit for bit on both backends and on repeated calls of one object |
| New risk | a state that ends in an error today would end in numbers. S3 checks balances, amounts and condensed phases; the convergence tests do not resolve traces below about 1e-10, as for states that solve today |
| Backends | whether a pivot is exactly zero can depend on the last bit, so Armadillo and Blaze may take different paths; both are held to the same reference |
| Left as today | a nearly singular system the solve accepts (it can give a poor step; none seen in the maps), an iteration that stops on a first pass, two or more dropped balances, dependent condensed phases |
| Remainder | feeds off the maps may still fail, as an error |

## 5. Acceptance

- [ ] **A** every existing gas test, the 190 K graphite refusal with its message among them; every state of the two maps,
  of the earlier routing sweeps and with graphite present in the feed that the routed tree solves today: identical bits
  with and without the cure, on both backends, also when called after a recovered state on the same object.
- [ ] **B** the two radical-only lists at all 42 states, 300 and 600 K among them: solved.
- [ ] **C** every state of the near-stoichiometric maps: solved. The feed with CH4 short by 1e-10 sits on the feed bound
  of S2 and proves nothing about S2.
- [ ] **D** the two graphite lists fed without graphite return the feed within 1e-10, 300-4000 K.
- [ ] For every recovered state of B-D: balances of all elements, equilibrium conditions of the species above 1e-10 and
  the condensed test hold; mole fractions within 1e-9 of today's routine where it answers; selected states, also where it
  does not, against a 60-digit solution computed out of tree. Scaled feeds and permuted species lists give the same.
- [ ] **E** the routing's full sweep (`gas_equilibrium_limits.md` §6b and the earlier ones): no state today's routine
  answers is lost or differs by more than 1e-9.
- [ ] Errors that must remain: two dropped balances; a set-aside condensed phase that should be present; a set-aside
  amount above the bound.
- [ ] Falsifiers, each red: S1 off (near-stoichiometric states); S2 off (radical-only lists, graphite lists); S3 given a
  shifted multiplier or a candidate with a set-aside species too large, tested directly. Each path is shown to run.

## 6. Ordered steps

- [x] **R1** (scratch) trace the iterates and the failed matrix of one (A), one (B) and one graphite state; S1 alone,
  then with S2, and the narrower restart, on both maps; record what cures what. If states remain, stop and report.
- [x] **R2** (after R1) ~~S1-S3~~ the component switch in the source.
- [x] **R3** tests, both builds, acceptance A-C; D not met (graphite stays an error, O4).
- [x] **R4** code jury.
- [x] **R5** the routing: E on the maps of the devlog, usage guide; committed together with R2 at Christian's request.

## 6a. Result of R1

2026-11-30, Armadillo only, scratch copy of the routed tree with S1 and S2 switched in; S3 not built, set-aside species
returned as zero. Probes `p38.cpp`, `p40.cpp`, outputs `r1/` in `tmp/gaseq/backend/` of the calling tool.

* Maps of §1 plus two graphite lists (1554 states): 157 fail without the cure, 2 with S1 and S2 (one feed in two lists
  of runs: H2 : O2 = 2.000001 : 1 at 250 K, 100 Pa). No state that solved without the cure changed in 17 digits. The
  narrower restart gives the same counts as the full one.
* S1 alone cures neither the radical-only nor the graphite lists; S2 alone cures no near-stoichiometric state. S2 was
  entered for those two kinds only.
* Dense scan (200-450 K in steps of 5 K, 1 Pa to 300 bar, offsets 1e-5 to 1e-10 in half decades; 21114 states):
  3049 fail without the cure, **186 remain**: 73 with H2 in excess (offsets 1e-6 to 1e-8, 200-265 K) and 113 with CH4
  short (1e-5.5 to 1e-10, 200-410 K). Today's routine answers 174 of them. All 918 radical-only states are cured. No
  solved state changed.
* Three restarts leave 145, five leave 111; a reset to 1e-4 leaves 193, to 1e-8 240.
* Recovered states: element fractions within 1e-11 of the feed; where today's routine answers, mole fractions within
  5.1e-10. Graphite lists return the feed (200-3000 K).
* Trace of the remaining feed: the excess H2 falls to the floor early, the opposite O2 then decays until every
  distinguishing species sits at the floor; after each restart the same happens again. (high for this state; the CH4
  ones not traced)
* Apart from the cure: on the dense scan 25 states the routed tree already solves differ from today's routine by more
  than 1e-9, up to 2.2e-9 (CH4 excess 1e-8.5). In the one inspected, today's routine returns zero for a species the
  routed one gives as 5.5e-10, below the former's 1e-9 cutoff. (medium: one state, no reference solution)

## 6b. Result of R1b

2026-11-30, Armadillo only, scratch. After a failed solve the balances are rewritten in a basis of components: the most
abundant independent species (present condensed ones first), as many as there are kept balances. Formation coefficients
and element amounts are transformed, small rationals snapped so that the major species have exact zeros in the other
balances; the iteration continues from its state. Patch `patch_r1b.py`, probes `p38.cpp`, `p40.cpp`, `p41.cpp`, outputs
`r1b/`.

This is an adaptation of Gordon and McBride 1994, §3.6: the report names a larger species holding both elements as a
component **and reduces the number of components by one**, which cannot carry an excess of one element. The trial keeps
the number, so the excess gets a balance of its own, in which the major species do not appear.

* Switch alone, no restarts, no reduction: all 157 failing map states except the 84 graphite ones are cured; all 3049
  of the dense scan; all 2383 of a further scan (offsets 1e-3 to 1e-4.5, 6.25, 7.75, 1e-10.5 to 1e-14 and exact; the
  same feed scaled and with reversed species order). One switch per failing state. No solved state changed in 17 digits.
* Adding reduction cures the graphite states; it was entered for them only. Restarts add nothing.
* Recovered states: element fractions within 1e-11 of the feed; mole fractions within 5.1e-10 of today's routine where
  it answers (491 dense and 390 further recovered states have no such reference); excess H2 or O2 up to 450 K within
  1.2e-11 absolute of the feed arithmetic. Traces near 1e-10 are therefore not resolved: 7.9e-11 returned for 6.7e-11.
* The floor at -46 or -80 after the switch changes nothing above 3e-14.
* Not tried: Blaze; lists in which two or more pairs of balances coincide; the checks of S3.
* The 25 states of §6a differing by more than 1e-9: in all of them today's routine returns zero for CH4 and CO, which
  the routed one gives below 1e-9; the routed element fractions are closer to the feed (3.8e-12 against 1.5e-11).
  (high: the pattern; no 60-digit reference)

## 7. Open questions

- [x] **O1** computed amounts. What a set-aside species returns. Proposed: the amount S3 computes, treated like any other species (the
  routine zeroes only what sits at its floor, and the routing is meant to keep traces). Alternative: zero.
- [x] **O2** yes. S2 drops one balance after a failed solve only. Proposed: take it; it is the report's remedy in a narrower
  form.

- [x] **O3** the states S1 and S2 leave (§6a): second trial, component switch.
- [x] **O4** switch only, graphite left as today's error (2026-12-01).
- [ ] **O5** the routing's bound of 1e-9 against today's routine, which its cutoff exceeds (§6b).

## 8. Audit trail

2026-11-30, Codex `gpt-6.1-terra`/high and Grok `grok-4.7`/high, both approve with changes. Folded in: the missing
multiplier as a null direction, not one free multiplier per dropped element, which would be wrong for the set-aside
species (Grok); stability of set-aside condensed phases (both); set-aside predicate defined, one dropped balance only,
rebuild on phase changes (both); aggregate amount and full balances in the accept test (both); restart contract and the
report's cutoff stated correctly (both); S2 also after a restarted iteration that does not converge (Grok); cause
reworded as path dependent (Grok); O1 proposal changed, the 1e-9 zeroing belongs to the other routine (both); acceptance
cases, both backends, direct test of S3 (both). Exchange `plan_eq_singular`, `plan_eq_singular_grok`.
