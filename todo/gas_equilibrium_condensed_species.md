# Chemical equilibrium with condensed species

**Date:** 2026-11-29
**Purpose:** `Gas::compute_equilibrium` treats a condensed species such as graphite as a gas. Solve mixtures that hold
condensed species with pure condensed phases of unit activity, and make the ideal-gas mixture constant and mixing
entropy count gas moles only.
**Module:** `src/physics/gasmodels` (secondary: `src/physics/gastables`)
**AIs involved:** Claude (exploration, plan), Codex and Grok (audit)
**Status:** IN PROGRESS: implemented and code audit reconciled 2026-11-29; 40 gas-model and 17 gas-table tests pass in an out-of-tree build
against a library built earlier (not `make check`); committed to `devel` after the user saw the audit result (2026-11-29, Christian, relayed; no push). The state after the audit fixes was not audited again.

> **Scope guards:**
> - Open BELFEM only. Nothing under `nonfree/`.
> - Assigned temperature and pressure only (what `compute_equilibrium` offers). No derivatives of a shifting
>   equilibrium with condensed matter, no condensed volume, no velocity or temperature slip, no transport properties of
>   condensed mixtures.
> - Mixtures without a condensed species take the present code path, unchanged.

## 1. Evidence

- `cl_Gas.cpp:1917` forms `mu = mu0 + Rm T ln( p/p_ref X )` for every species; a pure condensed phase has no
  `ln( p X )` term. (high; read)
- An independent Gibbs minimisation with the NASA data, methane/oxygen at O/F 0.1418, 112.5 bar, 587.97 K: unit
  activity for carbon gives CH4 80.97, H2O 11.97, C(gr) 6.12 mole %, equal to the composition RPA 1.2.6 prints; treating
  carbon as a gas gives C(gr) 3.21, CH4 85.26, the pattern of the present routine. (high; one script run by the author)
- With that composition `Gas` returns R = 519.8 against 488.0 J/(kg K), density 36.81 against 39.20 kg/m3: `remix_R`
  (`cl_Gas.cpp:696-718`) and `remix_mass` (`cl_Gas.cpp:619-650`) divide `Rm` by a molar mass that counts condensed
  moles as gas. `cp` agrees. (high; run)
- The phase field of a `thermo.inp` record is read at `cl_GT_InputThermo.cpp:138-149` into
  `RefGas::set_liquid_flag`, which marks only the value 1. No code reads the flag. (high; grep)
- No caller of `compute_equilibrium` / `remix_to_equilibrium` in `src/`. `GASMODELS.DISABLED_Gibbs` is the only
  equilibrium-related test and is disabled. (high; grep)

## 2. Method

Gordon and McBride 1994 (NASA Reference Publication 1311, part I; public report, retrieved from the NASA technical
report server), assigned temperature and pressure:

| Item | Equation | Printed page |
|---|---|---|
| gas corrections `dln n_j = sum_i a_ij pi_i + dln n - mu_j/RT` | (2.18) without its temperature term | 6 |
| element balances | (2.24) without temperature | 7 |
| one equation per present condensed species `sum_i a_ij pi_i = mu_j/RT` | (2.25) | 7 |
| total gas moles | (2.26) without temperature | 7 |
| step control | (3.1)-(3.3), SIZE = 18.420681, 9.2103404 | 14 |
| updates | (3.4) | 15 |
| convergence | (3.5), (3.6a) | 15 |
| inclusion of a condensed species `mu0/RT - sum_i a_ij pi_i < 0`, most negative first, one at a time; removal when its moles come out negative | (3.7) | 15-16 |

**Conventions** (BELFEM basis, to be typed exactly so):

- `A(j,e) = mFormationTable(species j, element e)`: atoms of `e` in `j` over atoms in the element's reference molecule.
- Dimensionless potential of a gas species `mu_j/(Rm T) = Gibbs_j(T)/(Rm T) + ln( (p/p_ref) n_j/n_gas )`, `p` in Pa,
  `p_ref` = 1 bar; of a condensed species `Gibbs_j(T)/(Rm T)` (zero for graphite). Multipliers `pi_e` dimensionless.
- `n` of equation (2.26) is an independent unknown, not `sum n_j`, during the iteration.
- Element amounts `b_e = sum_j A(j,e) x_j` from the mole fractions passed in.

**Start, damping, phases.** Gas amounts uniform; the condensed species present are those with a positive input
fraction (the report starts from the previous point's phases). Step control (3.1)-(3.3): (3.1) carries the report's
caps (factor e^0.4 on `n`, e^2 on a gas species above SIZE). After convergence, first remove the present condensed
species with the most negative amount; otherwise include the absent one with the most negative (3.7) value; one change
at a time, then converge again. At most `4 N` phase changes and 200 iterations per phase set.

**Deviations from the report:** the ratios (3.5) and the element residual (3.6a) both converge to `1e-10` (report
`0.5e-5`, `1e-6`; the present routine `1e-9`); gas species are floored at `ln(n_j/n) = -46` rather than zeroed, and
the report's change of SIZE for trace elements (p. 14) is not needed with that floor; phase switching between two
phases of one substance (§3.5) and the singularity remedies of §3.6 are not implemented.

**Refused (`BELFEM_ERROR`), never a silent result:** `T <= 0`, `p <= 0`, non-positive sum or a negative fraction of the
input; ionized species in a list with condensed species; an element amount below `1e-12` of the largest; an element with
a positive amount and no gas species carrying it; a condensed species that is the only carrier of such an element and is
outside its data range; two condensed species of identical composition in one list; a singular iteration matrix
(dependent condensed set), reported as such; no gas left (`n_gas < 1e-10` of the total); no convergence within the limits.
An element with exactly zero amount is taken out together with every species that contains it. A condensed species whose
temperature lies outside the intervals of its data record (the original ones, stored before BELFEM adds its
extrapolating polynomials) is not offered.

**Mixture properties** (ideal gas only; a non-ideal-gas model with a condensed component is refused at construction):

| Property | With condensed components |
|---|---|
| `R` (`remix`, `remix_mass`) | `Rm X_gas / M`, `X_gas` the gas mole fraction; `rho, v, cv, gamma, c, ds/dp` follow |
| mixing entropy | `-sum_gas y ln y`, `y = x / X_gas` (report (2.17)): `s = sum_j x_j S_j(T)/M - R ( ln(p/p_ref) + sum_gas y ln y )` |
| `h, cp, M` | unchanged: all species, `M` per mole of all species (do not form `R` as `Rm/M`) |
| `mu, lambda` | gas species only, fractions renormalised over them (report §5, p. 21: transport of condensed species is not included) |
| derivatives, `total`, isentropes | **frozen** composition |

A mixture without a condensed component takes the present arithmetic, branch for branch.

## 3. Open questions

- [x] **O1** scope of mixture properties → ideal-gas model only: `R = Rm n_gas / (n_total M)`, so `rho, v, c` follow;
  the mixing entropy sums over gas mole fractions; `h, cp, M` unchanged. Other gas models: a mixture with a condensed
  species is refused by `compute_equilibrium`, their mixing rules are untouched. **RESOLVED 2026-11-29 → proposed, for the
  audit.**
- [x] **O2** source → RP-1311 obtained. **RESOLVED 2026-11-29.**
- [x] **O3** every nonzero phase value is condensed; species flag renamed `is_condensed` (no reader existed).
- [ ] **O4** observation, not fixed here: a species' `h` is the NASA value plus `H(298)-H(0)`
  (`cl_GT_RefGas.cpp:229`), shared with the real-fluid models (test `Gas_ReferenceState`); the shift does not cancel
  over a reaction. `Gibbs` removes it; an enthalpy balance written with `Gas::h` does not. For the user.

## 4. Steps

- [x] **R1** tests first, `tests/physics/gasmodels/cl_GM_Gas_Equilibrium.cpp`:
  1. generator state: species `CH4, C2H6, CO, CO2, H2, H2O, C(gr), O2`; input methane and oxygen at O/F 0.1418 by mass,
     carbon zero; `T` = 587.97 K, `p` = 1.125e7 Pa; mole fractions against values of the independent Python minimisation
     run with **this list**, frozen in the test before the code, to 2e-4;
  2. element balance against the input to 1e-9 relative at five states (500-1500 K, O/F 0.1-1.0);
  3. stationarity, multipliers fitted in the test from the gas rows (never taken from the solver):
     `|Gibbs_j/(Rm T) + ln((p/p_ref) n_j/n_gas) - sum A pi| <= 1e-6` for gas species above 1e-8; the same without the
     logarithm for a present condensed species; `Gibbs_j/(Rm T) - sum A pi >= -1e-8` for an absent one;
  4. oxygen-rich state, 1500 K, **input with carbon positive**: C(gr) = 0, gas fractions equal those of the list without
     C(gr) to 1e-7;
  5. an all-gas mixture: composition, `R`, `s`, `mu` equal to values recorded from the code before the change, to 1e-12;
  6. at the generator state `R` = 488.0 ± 0.2 J/(kg K), `rho` = 39.20 ± 0.05 kg/m3; `s` against the sum of the table
     above formed from single-species gases to 1e-10; `remix_mass` and `remix` agree; `mu` equals that of the mixture
     without the condensed species;
  7. refusals: carbon only in C(gr); two identical condensed species; a cubic model with C(gr);
  8. phase field: `C(gr)` and `Br2(L)` condensed, `CH4` not.
- [x] **R2** (after R1) `compute_equilibrium`: private routine when the list holds a condensed species; work storage
  members sized once.
- [x] **R3** (after R2) `remix_R`, `remix_mass`, `update_mixture_entropy`, transport mixing; mask built once.
- [x] **R4** species flag `is_condensed` (every nonzero phase value), original data range kept, comments,
  `gasmodels` README and the `gastables` usage guide.

**Falsifiers:** `ln( p X )` restored for carbon; condensed moles counted in `R`; mixing entropy over all fractions;
inclusion test skipped; removal skipped; balance from mass fractions.

## 5. Verification and definition of done

The new tests and the existing gas-model tests pass. The author compiles the touched modules and their tests out of
tree against an existing build (no shared build tree is touched); `make check` with `USE_GASMODELS=ON` in a user build
tree is the remaining gate and is named in the Status line until run. Code jury before the commit.

## 6. Risks

- Switching a condensed species on and off may need damping beyond (3.1)-(3.3) (medium).
- Code that assumed mole fractions sum over gas species only (none found in `src/`) (low).

## Findings during implementation

- Test 8 uses `C(gr)`, `O2`, `CH4`: the factory cannot create `Br2(L)` (assertion in `create_glue_polys_heat`), also
  without this change.
- The transport splines amplify a change in the last digits of a mole fraction to about `1e-8` relative (measured on a
  gas-only mixture); the transport test uses `1e-7`. Not caused or changed here.
- Falsifiers run on a copy of the sources, each turning a test red: `ln( p X )` on carbon, condensed moles in `R`,
  mixing entropy over all fractions, inclusion skipped, removal skipped, balance from mass fractions. Using all
  fractions for transport stays green: no condensed species has transport data and the mixing formula does not depend on
  the scale of the fractions, so that change guards a case the data do not hold.

## 7. Audit trail

- Code round, 2026-11-29: ions silently dropped (now refused), gas constant wrong for a gas fraction below `1e-6`
  (now summed over gas components), trace elements dropped (now refused), per-call allocations (member lists, fixed
  system size), test gaps (small species, little gas, remix path, range, refusals). Noted, kept: the denominator of
  (3.5) uses the magnitude of a condensed amount while it is negative.
- Plan round 1, 2026-11-29: both auditors asked for revision: test residual in mixed units, entropy formula unstated,
  contradiction on non-ideal remix, transport, singular cases, seeds that could not turn the tests red, oracle species
  list, extrapolated data ranges. All taken into this version.

- `tmp/ai_exchange/gas_equilibrium_condensed.md`
