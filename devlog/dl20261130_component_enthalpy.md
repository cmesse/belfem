# The enthalpy of one component divides by the molar mass once

**Date:** 2026-11-30
**Purpose:** `Gas::h( aIndex, T, p )` returned the species enthalpy divided by the molar mass twice, too large by a
factor of 1/M (31 to 990 for the species of the test). A finite-rate combustion solver outside the open tree takes
its energy equation from it; Christian approved the correction (relayed).
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, docs), `tests/physics/gasmodels`
**AIs involved:** Claude (tracing, change, test); code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high
**Status:** committed to `devel` (Christian's word, relayed); `make check` owed
**Verification:** gas-model tests compiled out of tree against the libraries of an Armadillo and a Blaze build:
56 passed on both. The new test fails without the change. `make check` was not run.

## What changed

`RefGas::h` returns J/kg; the second division is gone. `cp( aIndex )` and `dcpdT( aIndex )` divide a molar spline and
were right. New test `Gas_Component_Enthalpy`: for an ideal gas the component enthalpies, weighted by the mass
fractions, are the mixture enthalpy, and each integrates its `cp`. Two documents state the unit.

## Open

* The departure term of a cubic gas has no test of its own.
* The line is as old as the first commit of this repository; no caller or test in it used the value.
