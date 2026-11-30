# Spline and joint coefficients solved instead of expanded; both backends agree

**Date:** 2026-11-29
**Purpose:** the coefficients of the gas splines and joining polynomials carried round-off up to 1e-5 (2e-5 above
6000 K), and the Armadillo and Blaze builds differed by it. Method asked by Christian (relayed): solve in a scaled
temperature, 1024 accepted, "as long as you recover the values correctly", no slowdown; derivatives, integrals and
entropy must still work.
**Module:** `src/numerics/spline`, `src/physics/gastables`, `tests`
**AIs involved:** Claude (tracing, change, tests); plan jury: Codex, Grok; code jury: Codex `gpt-6.1-terra`/high and
Grok `grok-4.7`/high, then Codex `gpt-6-astra`/high and Grok `grok-4.7`/high
**Status:** IN PROGRESS: both code jury rounds reconciled; committed to `devel` (Christian's word, relayed);
`make check` owed
**Plan:** `todo/gas_backend_alignment.md`

## Cause

`create_truss_poly` and the heat joint expanded closed formulas in absolute `x`, whose terms are `(x/dx)^3` times
their sum. The result depends on the last bit of the data, and the two backends round the data differently (a vector
divided by a scalar, order of sums). Solving the small system of conditions for each polynomial removes the error.
Scaling the abscissa alone does not; `S = 1024` is used because the way back is exact in binary.

## What changed

* `fn_Solve_Small.hpp` (new): Gaussian elimination with row pivoting, scalar code on the stack.
* `create_truss_poly`, `create_glue_poly` (heat joint): solved in `u = x/1024`, coefficients rescaled to `x`.
* `RefGas`: the transport quintic gets knots, slopes and curvatures in `u`, coefficients rescaled; the joint's
  right-hand side is divided element by element.
* Stored layout, file formats and evaluation are unchanged. Derivative, integral and entropy are formed from the
  stored coefficients in `x`, as before.

## Measured

Compiled out of tree against the libraries of an Armadillo and a Blaze build.

* Tests of the commit's content, both builds: spline 31, gas tables 22, gas models 42 passed (four further gas-model
  tests belong to the uncommitted default-air change).
* Material tests (with the new spline sources, and with the old ones): 159 passed, 1 skipped, 4 failed on both builds
  and in both states because their plugin library is not built in that tree.
* Broken copies, each turning a test red: a wrong power of `S` in the cubic, the quartic and the quintic; a changed
  entropy term; the old cubic; the old quartic; the vector division restored (Blaze); a slope or a curvature passed
  without its factor `S`.
* Between the builds, default air frozen and equilibrium states, a mass-based remix, a condensed mixture and a
  Peng-Robinson mixture, to 12900 K: largest relative difference 2.1e-15 in `R`, 7.2e-15 in `cp`, `s`, `mu`,
  `lambda`, 4.8e-13 in `h`; mole fractions 3.3e-15 absolute. Before: up to 2e-5, mole fractions 3e-9. A Helmholtz
  nitrogen gas is identical on both builds before and after. (Measured with the default-air change present.)
* Joints at their boundaries, before to after, seven species: heat `cp` 9.2e-9 to 1.1e-9, `H` 2.2e-10 to 2.3e-10,
  transport 8.7e-8 unchanged (junctions below the smoothing threshold get no joint).
* Entropy at the heat joints, 14 species, 75 boundaries, largest mismatch in units of `R`: before 1.0e-8 (Armadillo)
  and 1.7e-8 (Blaze), after 1.0e-8 on both; the same 14 boundaries exceed 1e-9 before and after. It is round-off, not
  the method: the narrow joint at 6000 K is a quartic in absolute `T` whose integration constant reaches 1e9 `R` and
  cancels terms of that size, so single boundaries move up or down with the last bit (2.7e-9 to 1.0e-8 over the seven
  species on Armadillo). Chaining the constants a second time after the reference shift would halve the largest value
  (4.8e-9) at construction cost only; it is not part of this change.
* Time, best of nine interleaved runs, old to new, Armadillo / Blaze: gas construction 131 to 127 / 128 to 125 ms,
  transport remix 40.1 to 39.7 / 39.1 to 39.2 ms, heat remix 0.155 to 0.155 / 0.170 to 0.167 ms, `mu` and `h` at one
  temperature 14.4 to 14.5 / 14.4 to 14.4 ns, a 2000-point spline 1.34 to 1.16 / 1.35 to 1.27 ms. The runs on
  the loaded machine spread by up to 37 % for the spline and up to 15 % otherwise.

## Audit

Codex: reject pending changes; Grok: approve with changes. Neither found a wrong power or sign.

| Finding | Outcome |
|---|---|
| no direct test of the changed quartic; joint tests blind to `dCpdT` and to the quintic curvature (both) | added |
| integral continuity at knots claimed, not checked (Codex) | added |
| slopes times 1024 overflow above 1.7e305, where the old formula did not (Codex) | left: far outside any property table |
| nearly coincident knots are only checked to give finite numbers (both) | the test says so; at `x/dx = 1e6` the old formula misses by 512 on a step of 1 |
| gas-model count short by four, default-air pins not re-recorded (Grok) | those four tests are the uncommitted air change |
| timing claim wider than the measurement (both) | stated as measured; material construction not timed apart from `Spline` |
| singular conditions are caught by a debug assertion only (Grok) | left, as planned |

Second round, after the tests were added: both approve with changes, no fault in the method or a value. The quartic
test's tolerance accepted a wrong result at its hardest case, the integral check at the knots admitted a jump of 0.02,
one assertion could not fail, and two tolerances were wide: tolerances set from measured residuals (quartic 2e-15,
`dcp/dT` 3.4e-9, curvature 3.4e-10, integral 1e-3 on 2e10), the assertion removed, a README row made precise.
`belfem::create_glue_poly` (materials side) keeps its closed formula and shares its include guard with the gas
function; both predate this change.

## Values that move

The removed error: to 6000 K up to a few 1e-6 in mixture properties (a few 1e-5 above), species values up to 3e-5.
Regression values of `cl_GM_Gas_Equilibrium` were recorded again; they show the change, the balance and continuity
tests are the independent checks. Material splines move by their own round-off, not measured separately. Splines
loaded from files keep their stored coefficients.

## Correction

`dl20261129_gas_equilibrium_mole_fraction.md` says the all-gas equilibrium ignores the status of its linear solve.
That is wrong: `gesv` aborts on failure by default.

## Not covered

Another compiler, processor or operating system; above 12900 K; the construction time of a material (its splines are
`Spline` objects, which were timed).
