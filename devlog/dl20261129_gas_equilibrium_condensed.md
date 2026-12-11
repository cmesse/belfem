# Chemical equilibrium with condensed species: pure phases, gas moles in R and mixing

**Date:** 2026-11-29
**Purpose:** `Gas::compute_equilibrium` treated graphite as a gas, and `R` counted its moles. Found while comparing a
fuel-rich gas generator with an external program (588 K against about 720 K, of which this defect explains the
composition and the gas constant). Christian asked to audit and fix it and to commit to `devel` (relayed).
**Module:** `src/physics/gasmodels` (`cl_Gas.{hpp,cpp}`, `doc/README.md`); `src/physics/gastables`
(`cl_GT_RefGas.{hpp,cpp}`, `cl_GT_InputThermo.cpp`, usage guide); `tests/physics/gasmodels/cl_GM_Gas_Equilibrium.cpp`;
`todo/gas_equilibrium_condensed_species.md`
**AIs involved:** Claude (plan and code); plan and code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high
**Status:** IN PROGRESS: reconciled and committed to `devel`; `make check` owed
**Literature References:** Gordon and McBride 1994, NASA RP-1311 part I, Eqs. (2.18), (2.24)-(2.26), (3.1)-(3.7), §5.
**Verification:** the touched modules and their tests compiled out of tree and linked against the library of
`cmake-build-gas` (built before this change; no shared build tree touched): `test_gasmodels` 40 passed,
`test_gastables` 17 passed. New tests turn red when the fix is broken (pressure term on carbon, condensed moles in `R`,
mixing over all fractions, no inclusion, no removal, mass-fraction balance, gas-fraction cutoff, ions or traces
accepted). `make check` was not run. `check_doc_claims.py` 38/38.
**Exchange:** `tmp/ai_exchange/gas_equilibrium_condensed.md` (language sweep of the README section: Codex `gpt-6-luna`/medium, applied)

## Summary

A mixture that lists a condensed species is now solved after Gordon and McBride: unit activity, one equation per
present condensed phase, inclusion and removal by the Gibbs criterion. `R` counts gas moles, the mixing entropy and the
transport mixing run over gas species. A mixture without condensed species takes the previous arithmetic; its values
are pinned by a test recorded before the change.

## Audit

Plan round: the test residual mixed units, the entropy formula and the non-ideal-gas rule were undefined, singular
cases unspecified, two falsifiers could not turn red. Code round: ions silently dropped, `R` wrong below a gas fraction
of `1e-6`, trace elements dropped, allocations per call, gaps in the tests. All answered in the plan and the code;
the second code state was not audited again.

## Open

- `make check` with `USE_GASMODELS=ON` in a user build tree.
- `h` of a species carries `H(298)-H(0)` on top of the NASA value; a reacting enthalpy balance written with `Gas::h`
  does not cancel it (plan O4).
- Seen on the way, unchanged: `RefGasFactory` cannot create `Br2(L)`; the transport splines amplify a change in the last
  digits of a mole fraction to about 1e-8.
