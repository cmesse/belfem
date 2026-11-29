# The CH3O2 heat record: lower interval repaired to the cited table

**Date:** 2026-11-29
**Purpose:** repair the 200-1000 K interval of `CH3O2` in `share/fluid/thermo.inp`, which disagrees with the table of
the article it cites and jumps in heat capacity at 1000 K.
**Module:** `share/fluid` (read by `src/physics/gastables`)
**AIs involved:** Claude (finding, plan); plan jury: Codex, Grok
**Status:** PLAN, audited (both approve with changes, folded in 2026-11-29); ruling "Repair to the cited source" (Christian 2026-11-29, relayed); R1-R3 done, code jury reconciled (both approve with changes), committed on Christian's word; `make check` owed.

> **Scope guards:** three numbers and the comment of one record. The upper interval and the header stay. Nothing outside
> this repository.

## 1. Evidence

- The record (`share/fluid/thermo.inp:536-543`) cites Tsang and Hampson 1986 (J. Phys. Chem. Ref. Data 15, 1087,
  doi 10.1063/1.555759). Its page 1278 tabulates `cp` and `S` of `CH3O2` at 300, 500, ..., 1500 K; no polynomial, nothing
  above 1500 K. (high; read from the page)
- Upper interval against the table, 1100-1500 K: `cp` within 0.30, `S` within 0.09 J/(mol K). Lower interval: `cp`
  +3.3 at 500 K, +8.2 at 700 K, +17.5 at 900 K; at 1000 K it gives 126.8 where the upper interval gives 102.6. (high; run)
- The library takes the lower interval as reference and rebuilds the upper constants from continuity
  (`cl_GT_RefGas.cpp`, `fix_reference_points`), so above 1000 K its `H` is 6.0 kJ/mol and its `S` 8.1 J/(mol K) higher
  than with the repaired lower interval. (high; run)
- Changing `a6` alone explains it: a least-squares fit on `cp` at 300-900 K gives `a6 = 1.755732e-9` (stored
  4.643979e-9) with `cp` within 0.29; at 1000 K, not used in the fit, `cp` is 102.75 (upper 102.59). No other single
  coefficient fits better than 1.5 J/(mol K). Which digit went wrong, if one did, is not known. (high that the fit
  matches; low on the cause)

## 2. Change

| number | stored | new | origin |
|---|---|---|---|
| `a6` | 4.643979209e-09 | 1.755732000e-09 | fit to the cited table |
| `b1` | 6.420101444e+03 | 6.414873647e+03 | `H` continuous at 1000 K |
| `b2` | -7.651358221e+00 | -7.658328610e+00 | `S` continuous at 1000 K |

The record's first line gains "a6 below 1000 K fitted to its table".

Raw polynomials after the change: `S` within 0.105 J/(mol K) of the table at 300-900 K; `H(298.15)` 28.889 kJ/mol
against the header's formation enthalpy 28.933; `S(298.15)` 262.52 against 262.79 stored (the table interpolates to
about 262.58); a jump of 0.020 in `cp/R` remains at 1000 K (0.16 J/(mol K), the size of the table misses).

The table also gives a formation enthalpy, 28.03 kJ/mol at 300 K, about 0.9 below the header's 28.93. The header stays:
this repair is of the heat-capacity polynomial, and moving `Hf` would move every absolute enthalpy of the species.

Effect on a created gas: `H(298.15)` stays at `Hf + Href` = 39168.0 J/mol (`cl_GT_RefGas.cpp:237-276`; the new `b1` is
absorbed by that anchoring); `S(298.15)` shifts by -0.27 J/(mol K), taken from the polynomial; `cp` changes between 200
and about 1005 K (a joining polynomial spans 995-1005 K, before and after, and smooths the small jump); from 1005 K on
`H` is lower by about 6.0 kJ/mol and `S` by about 8.1 J/(mol K). Before this change no source file, test or example named the species.

The coefficient line after the change (four 16-character fields and the blank one):

```
 1.755732000D-09-1.632426746E-13                 6.414873647E+03-7.658328610E+00
```

## 3. Open question

- [x] **O1** constants: continuity at 1000 K (taken; both auditors accept) or the stored `H` and `S` at 298.15 K (`b1` 6.425807206e+03,
  `b2` -7.625841930e+00; `S` then within 0.375 of the table, jumps of 0.011 in `H/RT` and 0.032 in `S/R`).

## 4. Steps

- [x] **R1** the three numbers and the comment; continuity check over all records (only this record's `cp` jump of 0.02
  remains above 0.01).
- [x] **R2** gas-table test, `InputThermo::read_data` without `finalize`: `cp` at 300, 500, 700, 900 K within 0.3 and `S`
  within 0.15 J/(mol K) of the table; at 1000 K `H/RT` and `S/R` of the two intervals within 1e-4, `cp/R` within 0.03.
  A second check on the
  created gas: `H(298.15)` = 39168.0 J/mol to 0.1, `S(298.15)` = 262.52 to 0.01, and `H(2000)` lower than the old
  record's by 6.0 kJ/mol to 0.1 (value pinned). Falsifier: the stored numbers.
- [x] **R3** gas-table and gas-model tests on both builds; code jury; own commit.

## 5. Risks

- The table's own enthalpy rests on an older estimate and its `cp` on estimated frequencies; newer data differ much
  more (formation enthalpy near 12 kJ/mol). The ruling is to repair to the cited source.
- `scripts/fluidprop/build_tables.py` copies vendor records: a rebuild brings the old numbers back.
