# Chemical equilibrium of gas mixtures: partial pressures take the mole fraction

**Date:** 2026-11-29
**Purpose:** `Gas::compute_equilibrium` was wrong for a list without a condensed species whenever the number of moles
changes. Found by a new test of hot air; Christian ruled to fix it in its own commit (relayed).
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`); `tests/physics/gasmodels/cl_GM_Gas_Equilibrium.cpp`
**AIs involved:** Claude (finding, fix, tests); code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high
**Status:** IN PROGRESS: code jury reconciled and committed to `devel` (Christian's word, relayed); `make check` owed
**Verification:** gas-model and gas-table tests compiled out of tree against the library of `cmake-build-gas`:
`test_gasmodels` 40 passed, `test_gastables` 17 passed; with the fix removed `Equilibrium_Gas_Reference` fails (mole
fractions and stationarity). `make check` was not run.

## Defect

The chemical potential in the iteration took `ln( p/p_ref n_j )`, with `n_j` the moles per mole of the input, where the
partial pressure needs `n_j / sum n`. The routine returned the equilibrium composition at the pressure `p * n/n0`. The
line dates from the release commit (f81dd84, 2026-09-05). The routine for mixtures with a condensed species (24036f2)
normalises correctly and is not affected.

`remix_to_equilibrium` starts from the current composition, so repeated calls converged to the correct equilibrium:
air species at 6000 K and 1 bar, `R` after calls 1 to 5: 373.47, 377.38, 377.540, 377.5466, 377.5469 J/(kg K), the
fixed routine 377.5469 at once. A single call from an unreacted mixture was wrong; a caller that iterates ended near the
right state.

## Measured

693 states (methane and oxygen over O/F 0.35 to 6, 0.1 to 300 bar, 600 to 4000 K; air species, 0.001 to 100 bar, 300 to
6000 K) against a separate Gibbs minimisation (element potentials and total moles, `scipy` root, states accepted below a residual of 1e-9, largest met 1.3e-14):

| property data of the separate solver | old routine, largest mole-fraction error | fixed |
|---|---|---|
| evaluated from `share/fluid/thermo.inp` | 0.13 (`R` 8.3 %) | 1.7e-5 |
| the library's `Gas::Gibbs` values | – | 1.1e-9 |

No state failed to converge with either routine.

## The test that pinned wrong values

24036f2 added `Equilibrium_Gas_Unchanged`, holding values of the old routine to 1e-12; neither that plan's nor that
code's jury saw the defect. It is replaced by `Equilibrium_Gas_Reference`: mole fractions from the separate
minimisation with the data file (5e-6), element balance (1e-8), stationarity of every species above 1e-6 against fitted
multipliers (1e-6), and `R, s, mu, lambda, h` as regression values of the fixed library.

## Affected earlier results

Every result of `compute_equilibrium` or `remix_to_equilibrium` on a list without a condensed species in which the
number of moles differs from the input's: all releases since f81dd84, including callers outside this repository. Frozen
mixtures and mixtures with a condensed species are not affected.

## Audit

Codex and Grok, both approve with changes, no source change asked for. Both found the residual threshold of the separate
solver misstated here (corrected above). Both point at the limitations below that predate this change. Grok notes that of
the three states of the reference test only 3200 K separates the old routine from the fixed one (the mole number hardly
changes at 900 and 1800 K).

## Open

- `make check` with `USE_GASMODELS=ON` in a user build tree.
- On a Blaze build `Equilibrium_Gas_Reference` fails as committed: its regression values were recorded on Armadillo,
  and at one state `R`, `s`, `lambda` and `h` differ by 3e-8, 2e-8, 1e-7 and 5e-7 relative, above the thresholds. The
  composition and balance checks pass. The cause of the difference is being traced.
- The library's formation Gibbs values differ from a direct evaluation of the data file by up to about 3e-4 in
  `G/(Rm T)`; the gas constant the data were fitted with accounts for most of it, about 4e-5 is not explained.
- The iteration converges on an absolute step: species near 1e-8 are accurate to about 1e-4 relative, and the test's
  absolute tolerances do not see errors in traces.
- Amounts below 1e-9 are raised before the iteration and set to zero after it, so a feed holding an element only in such
  an amount loses it (`N2` with 5e-10 of `Ar` returns no argon, before and after this change); a later call keeps the loss.
- The all-gas branch ignores the status of its linear solve and does not check `T`, `p` or the sign of the input.
