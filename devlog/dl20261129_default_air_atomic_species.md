# Default air lists N, NO and O

**Date:** 2026-11-29
**Purpose:** the default gas (standard air) could not dissociate: its list had no atomic species and no NO. Christian
ruled to add the three with zero mole fraction (relayed); "O N and NO are relevant when we create the gastables for
reentry". No ions.
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`); `tests/physics/gasmodels/cl_GM_Gas_Air.cpp`
**AIs involved:** Claude (change, tests); code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high
**Status:** IN PROGRESS: code jury reconciled, the changed tests not audited again; committed to `devel` (Christian's word, relayed); `make check` owed
**Verification:** gas-model and gas-table tests compiled out of tree against the libraries of an Armadillo and a Blaze
build, on top of 900a851: `test_gasmodels` 46 passed and `test_gastables` 22 passed on both. The new tests fail with `O`
left out and with a non-zero start fraction. `make check` was not run.

## What changed

`Gas::Gas()` appends `N`, `NO`, `O`, each with zero mole fraction, behind the 14 species it had, whose positions stay.

## Measured

Measured on c94f8e0, before the coefficient change of `dl20261129_gas_spline_coefficients.md`:

* Frozen properties (`R, M, cp, cv, h, s, rho, gamma, c, mu, lambda, Pr`, temperature and isentrope inversions) at 4
  pressures from 1e2 to 1e7 Pa and 100 to 6000 K: identical to 17 digits to the 14-species list.
* Equilibrium (on the corrected all-gas routine, c94f8e0): 17 species at 600 to 6000 K and 1e2, 1e5, 1e7 Pa against a
  separate Gibbs minimisation with the library's formation Gibbs values: largest mole-fraction difference 6.5e-10. No
  state of the sweep 200 to 6000 K failed.
* Cost, three runs against c94f8e0: construction about 120 to 146 ms (+20 %), remix about 38 to 52 ms (+35 %),
  equilibrium at 3000 K about 90 to 142 us (+55 %); evaluating cp and mu is unchanged (about 13 ns).
* No stored gas table was found in the repository, no existing test called an equilibrium on default air. Code that
  builds on default air sees 17 species instead of 14.

## Audit

Codex and Grok, both approve with changes, none to the constructor. Tests tightened afterwards (not audited again):
frozen properties compared exactly with the 14-species mixture built in the same test; composition and `R` of the hot
states pinned; the species lookup stops the test on a miss.

## After the coefficient change

The reference values of `cl_GM_Gas_Air.cpp` were recorded again on 900a851: frozen ones from the 14-species list,
compositions of the hot states from the separate minimisation (agreement 7e-11). Until that change the hot states
differed between Armadillo and Blaze by up to 3e-5 in transport values; now by less than 1e-14.

## Open

* A Peng-Robinson gas whose list holds atomic `N` or `O`, even at zero, cannot be built: the two have no critical data
  and the mixing of the critical point takes every species (seen with `N2, O2, Ar, N, O`; older than this change;
  default air is an ideal gas). Part of the repair of the older gas routines.
* `make check` with `USE_GASMODELS=ON` in a user build tree.
* Default air has no ions: ionisation above about 6000 K needs a list of its own.
