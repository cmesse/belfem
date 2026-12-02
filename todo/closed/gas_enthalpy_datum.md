# Gas Enthalpy Datum: Standard Convention So That dh = T ds Holds Along Equilibrium Isobars

**Date:** 2026-12-01
**Purpose:** `Gas::h` of a mixture whose composition changes is inconsistent with `Gas::s` and with the
chemical equilibrium, because `RefGas::H` uses a hybrid datum (H(0 K) = ΔHf(298.15 K)) while
`Gas::Gibbs()` and the absolute entropy use the standard one (H(298.15 K) = ΔHf(298.15 K)). The fix
anchors `RefGas::H` on the standard datum, so one convention holds everywhere.
**Module:** `src/physics/gastables` (+ `src/physics/gasmodels` tests and docs)
**AIs involved:** Claude (finding, plan); plan and code jury: Codex, Grok
**Status:** ✅ COMPLETE (2026-12-02): standard datum H(298.15) = ΔHf in the RefGas factory, datum-free energy scale in the flow solvers, three new tests, 17 pins re-pinned against predicted shifts; gas suites green on Armadillo/Blaze × debug/release (scratch trees). Owed: `make check`. Filed: DR-206 (supersonic `expand` entropy abort at Ma 1.12, A2/A1 1.5, predates this change). Devlog `devlog/dl20261202_gas_enthalpy_datum.md`.
the nonfree property table that exposed the defect.

> **Scope guards:**
> - Gibbs energies, equilibrium compositions, entropies, cp and all enthalpy *differences at fixed
>   composition* stay bit-identical or move by round-off only.
> - Absolute h moves by a per-species constant; tests that pin absolute h are re-pinned only after
>   their shift is shown to equal that constant.
> - The flow solvers that scale their energy residual by absolute total enthalpy get a datum-free
>   scale in the same change (jury round 1, both seats).
> - Out of scope: transport, the equilibrium solver, `Gas::h( k, T, p )`'s formula (a nonfree
>   module depends on it; its values shift by the same per-species constant).

---

## 1. Current Behaviour and How It Fails

| Item | State | Evidence |
|---|---|---|
| RefGas datum | factory anchors H(298.15) = ΔHf + [H(298.15) − H(0)], i.e. H(0) = ΔHf | `cl_GT_RefGas.cpp:237,267-279`; contract `cl_GT_RefGas.hpp:228-250` |
| Equilibrium | `Gibbs()` uses H(T) − H_ref() + ΔHf with H_ref() = H(298.15): the standard enthalpy | `cl_Gas.cpp:1893-1897`, `cl_GT_RefGas.cpp:946-948` |
| Entropy | absolute (third law), `idgas_s` | `cl_Gas.cpp:1004-1009` |
| Mixture h | Σ x_i H_i / M from the RefGas splines: hybrid datum | `cl_Gas.cpp:874-898` |

Per species the two data differ by δ_i = H_i(298.15) − H_i(0) (N2 8670, O2 8680, O 6725, N 6197,
NO 9179 J/mol, probe). At fixed composition the constant cancels; when the composition changes,
dh = T ds + Σ δ_i dn_i. δ is not a linear combination of element potentials, so the term does not
vanish under element conservation.

Measured (probe, 31-species air, isobars 1e-3, 1e3, 1e5 Pa, 300 → 13000 K in 1 K steps): Gas::s versus
∫ dh/T from Gas::h differs by up to 2.9e-3 of s, jumping at the O2, N2 and ionisation steps; with
Σ Y_i δ_i / M_i removed from h the difference is ≤ 6e-6 (quadrature and the 1e-9 composition floor).
Reaction enthalpies are off by Σ ν δ: 4.8 kJ/mol for O2 → 2O, 3.7 kJ/mol for N2 → 2N (about 1 %).
The header's claim that no consumer can see the difference (`cl_GT_RefGas.hpp:241-246`) is false for
every reacting mixture: equilibrium shocks, expansions and stagnation states of default air.

**Bottom line:** one line in the RefGas factory sets the datum; changing it to the standard one makes
h, s and G consistent without touching any formula.

## 2. Architecture

Fix (a), chosen: `tHref = mData.Hf()` at `cl_GT_RefGas.cpp:237`, so the polynomials are shifted to
H(298.15) = ΔHf (the convention of the thermodynamic data, McBride, Zehe & Gordon 2002 — section to be
cited from the source by the literature skill). Then `H_ref()` = ΔHf, and `Gibbs()` and `Hf()`
(H − H_ref + ΔHf = H) return the same values as now up to round-off.

Rejected (b): subtract Σ x_i δ_i in `Gas::remix_heat`. It would leave `RefGas::H` and `Gas::h( k, T, p )`
on the hybrid datum, two conventions in one module.

## 3. Gap Table

| # | Consumer | Effect of (a) | Class | Citation |
|---|---|---|---|---|
| 1 | `Gas::Gibbs`, `Gas::Hf` | unchanged values | (a) | `cl_Gas.cpp:1853-1905` |
| 2 | `Gas::h`, `T_from_h`, flow routines | absolute h shifts by −Σ Y_i δ_i / M_i; differences at fixed composition unchanged; reacting differences corrected | (c) | `cl_Gas.cpp:874-898` |
| 3 | Helmholtz offset `mH0`, `mU0` (+= Href / M) | shifts by the same −δ / M as the ideal gas: Helmholtz and ideal gas stay aligned | (c) check | `cl_GM_Helmholtz.cpp:59-61` |
| 4 | gastables tool `main.cpp` prints H, Href | output values shift | (a) | `src/physics/gastables/main.cpp:86-101` |
| 5 | a nonfree module that re-references per species | datum-free per species: unchanged | (a) | message 2026-12-01 |
| 6 | tests pinning absolute h | re-pin, shift must equal −Σ Y_i δ_i / M_i | (c) | `cl_GM_Gas_Air.cpp:86`, `cl_GM_Gas_Equilibrium.cpp:266`, `cl_GM_Gas_Consistency.cpp:186`, `cl_GT_RefGas.cpp:164-166`, `cl_GM_Gas_Airprop.cpp:83,154` |
| 7 | `cl_GM_Gas_ReferenceState.cpp:57` ratio h_Helmholtz / h_ideal at T0 | both ≈ 0 at 298 K for N2: ill-conditioned ratio | (c) | rewrite as a difference scaled by cp T |
| 8 | docs: RefGas header contract, gastables README line 130, gas usage guide | state the standard datum | (c) | |
| 9 | flow solvers: energy residual and Jacobian row divided by h + u²/2 | near zero for air near 298 K: non-finite row or datum-dependent stopping test | (c) | `cl_Gas.cpp:3315,3331,3341,3350`; `3405,3459,3469,3478,3482`; `3568`; `4511,4533-4535`; `4634` |
| 10 | nonfree consumers of absolute `Gas::h` | to be checked on the nonfree side | (b) | message to the owning session |

## 4. Plan

- [x] **R1** grep `src/`, `nonfree/`, `python/`, `examples/` for absolute uses of `h(`, `H(`, `H_ref`,
  `Href`, `h_ref`, relative tolerances on h and logs of h; extend the gap table.
- [x] **R2** `cl_GT_RefGas.cpp:237`: anchor on ΔHf; rewrite the caloric contract at
  `cl_GT_RefGas.hpp:228-250` (not the input setter at `:539-544`, which documents the file field),
  `cl_Gas.hpp:880-881`, `gastables/doc/README.md:130`, `gastables/doc/gastables_usage_guide.md:714-726`.
- [x] **R2b** flow solvers of row 9: divide the energy residual and its Jacobian row by a datum-free
  scale E* = cp(T1, p1) T1 + u1² / 2 of the solver's inlet state, evaluated once on entry; the Newton
  step is unchanged by a row scale, the stopping test becomes datum-free. Under the old datum h + u²/2
  of air is close to cp T + u²/2, so the stopping behaviour stays comparable.
- [x] **R3** new test `Gas_Enthalpy_Entropy_Consistency` (tests/physics/gasmodels): default air,
  `compute_equilibrium` + `remix` at every kelvin of the isobar 1e3 Pa, 400 → 6000 K; trapezoid of
  dh / T_mid on the stored h; assert at every 100 K |∫ dh/T − (s − s300)| ≤ 1e-5 · max |s|. Run red on
  the current code before the edit; record a 0.5 K refinement to show the residual is quadrature.
- [x] **R3b** new test: `isentropic_duct` / `expand` of default air at 300 K, 101325 Pa, 10 m/s
  converges and conserves h + u²/2 to 1e-9 of cp T (red under the new datum without R2b).
- [x] **R4** re-pin, each shift predicted from the **old** object's `H_ref() − data()->Hf()` (the file's
  sensible field), recorded in the devlog before the pin is edited, new = old − shift to 1e-9:
  `cl_GT_RefGas.cpp:164,166` (molar, CH3O2: 39168.001 → 28932.501; `:165` is S, unchanged);
  `cl_GT_RefGas.cpp:81-92` (N2 molar table, minus 8670.104 per entry; Cp, S, μ, λ unchanged);
  `cl_GM_Gas_Air.cpp:72-86` column 2; `cl_GM_Gas_Consistency.cpp:177-190` column 2;
  `cl_GM_Gas_Equilibrium.cpp:237-266` column 4 (one shift per composition, Σ x_i (…) / M).
  Not re-pinned: `cl_GM_Gas_Airprop.cpp:83,157` (adds the live h(298.15); literature table stays).
  Rewrite `cl_GM_Gas_ReferenceState.cpp:57,81` as ( h_Helmholtz − h_ideal ) / ( cp T ).
- [x] **R5** gate: gas-table and gas-model test executables, both backends (Armadillo and Blaze), debug
  and release, in scratch trees with tests on; `scripts/check_comments.py`, `check_citations.py`.
- [x] **R6** commit to devel, push `origin` and `mirror-repo` devel (never main); tell the owning
  session; then regenerate the nonfree table.

## 5. Gates

1. R3 red before, green after.
2. Every moved pin moves by exactly the predicted constant (R4).
3. `Gibbs`, s, cp at the pinned states equal before/after to 1e-13 relative (absolute 1e-13 · scale for
   values near zero); equilibrium mole fractions to the solver tolerance (1e-9 absolute).
4. All gas-table and gas-model tests pass on both backends, debug and release.

## 6. Open Questions

- **O1** Does any code rely on h > 0 or on h(0 K) = 0 for the elements? (R1)
- **O2** Release note wording: absolute enthalpies of every gas change; differences at fixed
  composition do not.

## 7. Audit Trail

Plan jury round 1, 2026-12-01: Codex `gpt-6.1-terra`/high and Grok `grok-4.7`/high, both approve with
changes. Folded in: datum-free energy scale of the flow solvers (both, P1), corrected re-pin inventory
and molar/mass shift rule (Grok P1, Codex P2), ReferenceState rewrite, R3 specification. Record:
`tmp/ai_exchange/review_gas_enthalpy_datum.md`.
