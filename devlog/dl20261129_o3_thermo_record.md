# The O3 heat record: entropy constant above 1000 K

**Date:** 2026-11-29
**Purpose:** `S` of `O3`, evaluated from `share/fluid/thermo.inp`, jumped by 184 `R` at 1000 K.
**Module:** `share/fluid`; `tests/physics/gastables/cl_GT_InputThermo.cpp`
**AIs involved:** Claude (finding, change, test); plan and code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high
**Status:** IN PROGRESS: code jury reconciled (both approve with changes; wording corrected, number and test unchanged);
committed to `devel`; `make check` owed
**Verification:** gas-table tests compiled out of tree: 18 passed on an Armadillo and on a Blaze build; the new test
fails with the old constant on both. Gas-model tests: 44 passed on Armadillo in a working tree that also holds the
uncommitted default-air change; on Blaze three tests of the equilibrium and of that change exceed their tolerances,
before and after this change. `make check` was not run.

## Change

One number: the entropy constant of the 1000-6000 K interval, `1.668809490D+02` to `-1.730308800D+01`, the value that
makes the two intervals continuous at 1000 K.

## Evidence

- Source: NIST-JANAF Thermochemical Tables, ozone, table O-056 (<https://janaf.nist.gov/tables/O-056.txt>, retrieved
  2026-11-29). With the new constant the upper interval matches its 51 rows: `cp` within 0.004 and `S` within 0.008
  J/(mol K), `H - H(298.15)` within 0.003 kJ/mol.
- A continuity check over the 71 records of the file leaves one record with a jump above 0.01 at an interval boundary,
  `CH3O2` at 1000 K, where `cp` itself jumps.
- A created gas does not use this constant. The reader loads it, and `RefGas::finalize_thermo` then rebuilds the integration constants of the intervals
  other than the one that holds 298.15 K. Default air, frozen and in equilibrium, and the formation Gibbs values of its
  species were identical to 17 digits on a copy of the data with the new value. A direct evaluation of the file changes, as does a
  `RefGas` that has only read the data and is not finalised.

## Open

- The record's polynomial gives `H(298.15) = 0`, not the formation enthalpy; the library anchors it from the header.
- `scripts/fluidprop/build_tables.py` would replace this record on a rebuild of the file.
- The new test reads the file that `data_path()` finds, as the other data tests do: with `BELFEM_DATA` set to another
  directory it tests that copy.
- `make check` with `USE_GASMODELS=ON` in a user build tree.
