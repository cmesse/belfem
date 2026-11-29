# The O3 heat record: entropy constant above 1000 K

**Date:** 2026-11-29
**Purpose:** correct the entropy integration constant of the 1000-6000 K interval of `O3` in `share/fluid/thermo.inp`,
which makes the file's entropy jump at 1000 K.
**Module:** `share/fluid` (read by `src/physics/gastables`)
**AIs involved:** Claude (exploration, plan); plan jury: Codex, Grok
**Status:** approved by Christian 2026-11-29 (relayed); R1-R3 done, code jury reconciled; `make check` owed. Asked by Christian 2026-11-29 ("try to fix it", relayed).

> **Scope guards:** one number of one record. No change to the code that reads it. Nothing under `nonfree/`.

## 1. Evidence

- `share/fluid/thermo.inp:139-146`: the record is marked "Generated from https://janaf.nist.gov/tables/O-056.html".
  Evaluated as written (NASA nine-coefficient form), `S/R` is 35.726 from the lower and 219.910 from the upper interval at
  1000 K; `H/RT` and `cp/R` are continuous there (to 3.5e-9 and 7e-4). (high; run)
- Source, retrieved 2026-11-29: NIST-JANAF Thermochemical Tables, ozone, table O-056
  (<https://janaf.nist.gov/tables/O-056.txt>), `Cp`, `S`, `H-H(298.15)` from 0 to 6000 K. (high)
- With the upper constant `b2 = -17.303088` (continuity with the lower interval) the record reproduces the table:
  lower interval, 10 rows from 200 to 1000 K: `cp` and `S` within 0.033 J/(mol K), `H-H298` within 0.006 kJ/mol;
  upper interval, 51 rows: 0.004, 0.008 J/(mol K), 0.003 kJ/mol (bounds for either value of the gas constant,
  8.31451 or the library's 8.314463; at 2000 K `S` = 336.462 against 336.469 with the latter). The constant fitted to the 51 tabulated
  entropies alone is -17.30247 (spread 0.00019), 6e-4 from the continuity value, within the table's rounding. (high; run)
- The library does not use that constant. `RefGas::finalize_thermo` takes the entropy at 298.15 K from the interval
  that holds that temperature (for `O3` the lower one; for a record such as `N2` it is another, whose constant therefore
  does count), rebuilds the constants of the other intervals from continuity (`cl_GT_RefGas.cpp`,
  `fix_reference_points`) and anchors the enthalpy at `Hf + Href` (both from the record's header lines). With a copy of `share/` holding the corrected constant, default air frozen (4 pressures,
  100-6000 K) and in equilibrium (200-6000 K), and the formation Gibbs values of its 17 species, are identical to the
  last printed digit (17). (high; run)
- The record's polynomial gives `H(298.15) = 0`, not the formation enthalpy (the polynomial of `CH2O`, `thermo.inp:488`, does the same); the library sets
  `H(298.15) = Hf + Href` = 142674 + 10351 J/mol, and `Gas::Gibbs` removes `Href` again. The header values equal the
  table's `delta-f H` and `H(298.15)-H(0)`. Not a fault for the library; a reader that takes the polynomial as it
  stands misses the formation enthalpy. (high; run, table, audit)

## 2. Change

`share/fluid/thermo.inp`, last line of the `O3` record: `1.668809490D+02` becomes `-1.730308800D+01` (continuity value).
Expected effect on the library: none. Effect on a direct evaluation above 1000 K: `S` lower by 184.18 R.

## 3. Open questions

- [x] **O1** continuity value (-17.303088) or table fit (-17.30247)? **RESOLVED 2026-11-29 → continuity**: the two
  differ by 6e-4 in `S/R`, above the tolerance of R2.
- [ ] **O2** also refer the record's enthalpy to the formation enthalpy, as the other records do (changes both `b1`)?
  Proposed: no; separate question, and the library's anchoring would have to be re-checked.
- [ ] **O3** `CH3O2` is the only other of the 71 records with a jump above 0.01 at an interval boundary (1000 K: `H/RT`
  0.73, `S/R` 0.97, `cp/R` 2.9: here `cp` itself jumps, so no constant repairs it). Not part of this change; its source
  was not looked up.

## 4. Steps

- [x] **R1** change the number; run the continuity check over all records (only `CH3O2` remains).
- [x] **R2** a gas-table test in `tests/physics/gastables`: `InputThermo::read_data`, **no** `finalize` (a factory gas
  or `Gas` repairs the constant and cannot be a falsifier); `S/Rm` of the two `O3` polynomials at 1000 K agrees to 1e-4,
  and the upper one at 2000 K matches the table's 336.469 J/(mol K) to 0.01. Falsifier: the old number.
- [x] **R3** existing gas-table and gas-model tests on an Armadillo and a Blaze build.

## 5. Risks

- `scripts/fluidprop/build_tables.py` builds the table from supplied vendor records: a rebuild would replace this whole
  record with the vendor's `O3`, polynomials included; the number came in by hand and the script does not produce it.
- A data directory set through `BELFEM_DATA` other than `share/` keeps its own copy.
- A copy of this record outside this repository is not touched.
