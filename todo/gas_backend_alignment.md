# Build the polynomial coefficients accurately, so that both linear algebra backends give the same gas properties

**Date:** 2026-11-29
**Purpose:** remove the round-off of up to 1e-5 in the coefficients of the gas splines and joining polynomials, which
also makes the Armadillo and the Blaze build differ, by solving each small system in `u = T/1024` and recovering the
coefficients in `T`.
**Module:** `src/numerics/spline`, `src/physics/gastables`, `tests`
**AIs involved:** Claude (tracing, measurements, plan); plan jury of the earlier alignment plan: Codex, Grok
**Status:** PLAN, reworked and audited 2026-11-29 (Codex: method retained, plan rejected as written for its claims and
tests; Grok: approve with changes; both folded in below, not re-audited); approved by Christian (relayed), with
derivatives, integrals and entropy to work after recovery; R1-R3 done, two code jury rounds reconciled, committed;
`make check` owed. Replaces the plan to align
vector operations (audited, superseded). Method asked by Christian (relayed): solve the system in a scaled temperature,
1024 accepted, "as long as you recover the values correctly"; no slowdown.

> **Scope guards:** only how coefficients are computed. Stored layout, file formats and every evaluation (the hot path)
> are unchanged. Nothing under `nonfree/`.

## 1. Where the error comes from

Mixture transport splines of default air against exact rational arithmetic on the same data (`c0/split.py`,
`c0/split2.py`), 3000-6000 K, largest relative error, above 6000 K in brackets:

| | miss of the data | change for data 1e-15 apart |
|---|---|---|
| today (`create_truss_poly`, closed formula) | 0.9-1.8e-6 (1-2e-5) | 1.2-1.8e-6 |
| of that: evaluation in absolute `T` | 8e-13 | |
| closed formula in `T/1000` | 1.0-1.2e-6 | the same |
| closed formula in `T/1024` | bit-for-bit today's | |
| today with the constant term corrected | 3-6e-10 (2-4e-9) | 4-6e-10 |
| 4 x 4 system solved per piece (scaled by 1000, 1024 or not at all) | 1-2e-12 (1-3e-10) | 1-2e-12 |

The table is for 3000-6000 K. Above 6000 K the evaluation in absolute `T` costs up to 1.4e-10, and the solved
coefficients still move by 3e-10 for data 1e-15 apart: the power basis at large `T/dT`, about `eps * T/dT`, which this
change does not remove. The closed formula cancels terms that are `(T/dT)^3` times the result. **On these data solving
the system is what removes the error; scaling by 1000, 1024 or not at all gives the same level.** 1024 is used because
rescaling by powers of two is exact in binary (short of overflow).

## 2. Change

| # | Place | Change |
|---|---|---|
| 1 | `fn_Create_Truss_Poly.hpp` (every `Spline`) | solve the 4 x 4 system of values and slopes at both ends in `u = x/1024` by elimination with row pivoting; `c1 x 2^-10`, `c2 x 2^-20`, `c3 x 2^-30` |
| 2 | `fn_GT_create_glue_poly.hpp` (heat joint) | the same for the 5 x 5 system (value and slope at both ends, value in the middle) |
| 3 | transport joint, `cl_GT_RefGas.cpp` call of `create_fifth_order_beam_poly` | pass knots, slopes and curvatures in `u`; rescale the coefficients (the function and its material callers unchanged) |
| 4 | `cl_GT_RefGas.cpp:404`, `tRHS /= constant::Rm` | element-wise division |

No fixed order of summation in the transport sums, no correction of constant terms: neither adds anything once 1-3 are
in. The 4 x 4 and 5 x 5 eliminations are scalar code on the stack, the same operations on both backends; the quintic
joint still goes through `gesv`, as today. The elimination has no pivot threshold: coincident knots give values that are
not finite, as the closed formula does (spacing is checked by a debug assertion only, `cl_Spline.cpp:474-478`); a debug
assertion on the pivot is added. Computation is in `real` whatever the template type, as today.

## 3. Measured (scratch copy `w_solvediv`, both builds; 200-12900 K)

Sampled: default air frozen; 16 compositions obtained by one equilibrium each (air 2500-9000 K, methane and oxygen
900-3600 K), each then swept frozen over temperature at 1 bar. Not sampled: Helmholtz and cubic models, ions,
condensed species, the mass-based remix, a regenerated material table.

**Between the builds**, relative (enthalpy near its zero left out; mole fractions absolute):

| quantity | today | with the change |
|---|---|---|
| species cp, h, mu, lambda | up to 3e-5 (`h` 2e-4 near its zero) | equal to the printed 17 digits |
| frozen and equilibrium cp, h, s, R | up to 3.5e-5 | 8e-15 (`h` 2e-13 near its zero) |
| frozen mixture mu, lambda | up to 3.3e-5 | 1.2e-15 |
| mu, lambda after an equilibrium | 2.6e-6 to 6000 K, 4.5e-5 above | 8e-14 |
| equilibrium mole fractions | 8.9e-7 | 1.9e-15 |

Without change 4: caloric values stay 3e-9 apart (species `cp` 3e-6 in the joints).

**Accuracy:** the mixture transport splines reproduce their table values to 3.2e-13 at the worst knot, near 13000 K
(today 2.1e-6 to 6000 K, 2.6e-5 above).

**Recovery of the coefficients** (`p14.cpp`; both builds, identical output): every spline piece, joining quartic and
quintic evaluated in absolute `T` reproduces its end values to 4.4e-16 and its slopes to 1.8e-15; a wrong power of two
on one coefficient gives errors of 0.1 to 1.6. Evaluating the same coefficients in `u` is identical by construction
(the rescaling is exact), so that comparison is no test.

**Speed**, best of five, one machine, default air, Armadillo / Blaze:

| call | today | with the change |
|---|---|---|
| re-mix of transport, ms | 53.1 / 52.6 | 51.0 / 52.1 |
| re-mix of heat, ms | 0.174 / 0.183 | 0.169 / 0.182 |
| `mu` and `h` at one temperature, ns | 13.5 / 13.7 | 13.2 / 13.5 |
| building a gas, ms | 151 / 151 | 142 / 144 |

An earlier 10 % slowdown reported for the alignment of operations was timing noise: single-change builds all measure
within 3 %.

**Values that move** (the removed error), per build, to 6000 K (above): frozen `cp` 1.5e-6 (1.3e-5), `h` 1.9e-6
(2.1e-5), `mu` 1.5e-6 (1.8e-5), `lambda` 1.8e-6 (3.5e-5); after an equilibrium `mu`, `lambda` 3.1e-6 (3.8e-5); species
values up to 3.2e-5 over all temperatures.

## 4. Proposed acceptance figures

- Between the two builds, for the mixtures and states sampled above plus a mass-based remix, a condensed mixture and one
  Peng-Robinson and one Helmholtz gas (to be measured in R3; a miss goes to the user): 1e-12 relative to 12900 K,
  enthalpy near its zero absolute with the bound stated in the test; mole fractions 1e-13 absolute.
- Polynomials reproduce their conditions in absolute `T`, relative: cubic values 1e-12 and slopes 1e-11 for `x/dx` up
  to 1e4; the heat joint 1e-13 and 1e-12 (measured 2e-15); the transport quintic through its joints, curvature of the
  logarithm 2e-9 (measured 3e-10). Nearly coincident knots: finite numbers only.
- Speed: best of at least five interleaved runs of today and the change on one machine, spread reported; re-mix and
  property evaluation within 3 % of today's best, building a gas and a material spline not slower. (Single runs on the
  machine used spread by up to 10 %.)

## 5. Affected

- Every `Spline` built by the code shares change 1: gas splines, the cubic departure splines, entropy rows and
  integrals, extrapolation past the ends, and the splines that materials build from samples
  (`cl_Material_SplineLookupTable`, the metals). They move by their present round-off, not yet measured for materials.
- Splines **loaded** from files keep the old coefficients: `cl_Material_BhSplineCurve` and `share/material/bhdata.hdf5`,
  and any group written by `Spline::save`, until regenerated; same format. Metal resistivity caches store values.
- Suites on the scratch copy, both builds: spline (`tests/math/test_Spline.cpp`) 29 of 29, gas tables 18 of 18, gas
  models 41 of 44. The material suites were not run.
- Pins to re-record, the failing values being the same on both builds (largest move 1.8e-6): `DefaultAir_Frozen` (`cp`,
  `h`, `s`, `mu`, `lambda`), `DefaultAir_Dissociates` (composition and `R`), `Equilibrium_Gas_Reference` (`R`, `s`,
  `h`). With them re-recorded, no threshold has to widen. Re-recorded values show change, not accuracy; the balance and
  recovery tests are the independent checks.
- Readers outside this repository see the shifts of anything rebuilt, and no format change.

## 6. Order with other work

This comes before the tolerance question, the default-air commit and the species reordering: all three depend on what
the builds agree to.

## 7. Steps

- [x] **R1** changes 1-4 and the pivot assertion.
- [x] **R2** tests: recovery of cubic, quartic (all three values and both slopes) and quintic (values, slopes,
  curvatures) with finite results asserted, on several offsets (negative, zero, large) and spacings including a nearly
  coincident pair, and a wrong-power falsifier (`tests/math`, `tests/physics/gastables`); continuity of entropy and
  integral rows; re-recorded gas pins; a mixture value that fails if change 4 is reverted on Blaze.
- [x] **R3** math, gas-table, gas-model and material suites on both builds; the cross-build comparison of section 4; the
  timing probe; code jury; report; commit; devlog corrects the note on the failed linear solve in the devlog of c94f8e0.
- [ ] **R4** (after R3) commit the default air species.

## 8. Not covered

Another compiler, processor or operating system; above 12900 K. One Helmholtz and one Peng-Robinson gas were probed
in R3 (see the devlog), other Helmholtz and cubic gases were not.
