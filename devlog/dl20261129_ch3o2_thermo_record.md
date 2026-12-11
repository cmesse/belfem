# The CH3O2 heat record: lower interval repaired to the cited table

**Date:** 2026-11-29
**Purpose:** the 200-1000 K interval of `CH3O2` in `share/fluid/thermo.inp` disagreed with the table of the article it
cites, by 17 J/(mol K) in `cp` at 900 K, and jumped at 1000 K.
**Module:** `share/fluid`; `tests/physics/gastables`
**AIs involved:** Claude (finding, change, tests); plan and code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high
**Status:** IN PROGRESS: code jury reconciled (both approve with changes: the created-gas test now selects the
polynomials; wording); committed to `devel` (Christian, relayed); `make check` owed
**Verification:** gas-table tests compiled out of tree: 20 passed on an Armadillo and on a Blaze build; both new tests
fail with the old numbers on both. Gas-model tests: 44 passed on Armadillo in a working tree that also holds the
uncommitted default-air change; none uses this species. `make check` was not run.

## Change

Three numbers of the lower interval: `a6` from `4.643979209e-09` to `1.755732000e-09`, fitted by least squares on `cp` at
300-900 K to the table of Tsang and Hampson 1986 (J. Phys. Chem. Ref. Data 15, page 1278), and the two integration
constants so that enthalpy and entropy are continuous at 1000 K. The record's first line says that `a6` is a fit. The
upper interval and the header are unchanged.

## Evidence

- Raw polynomials after the change: `cp` within 0.29 and `S` within 0.105 J/(mol K) of the table at 300-900 K; at
  1000 K, not used in the fit, `cp` is 102.75 against 102.59 of the upper interval.
- A created gas: `H(298.15)` unchanged (from the header), `S(298.15)` 262.52 (was 262.79), from 1005 K on `H` lower by
  5.96 kJ/mol and `S` by about 8.1 J/(mol K).
- Continuity over the 71 records: no jump above 0.01 at an interval boundary except the 0.020 in `cp/R` of this record,
  which the library's joining polynomial at 995-1005 K smooths.

## Open

- Which digit of the old coefficient was wrong, and how the upper interval was fitted beyond the table's 1500 K, are not
  known.
- The table's formation enthalpy, 28.03 kJ/mol at 300 K, differs from the header's 28.93; newer data differ much more.
- `scripts/fluidprop/build_tables.py` would bring the old numbers back on a rebuild.
- The head of `thermo.inp` says records are reproduced from the source apart from added low-temperature intervals; the
  repaired records of `O3` and `CH3O2` are exceptions, marked at the record or in the devlog.
- `make check` with `USE_GASMODELS=ON` in a user build tree.
