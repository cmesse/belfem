# Gas::expand: the supersonic step carries the Korst base pressure

**Date:** 2026-12-01
**Purpose:** A supersonic stream past a backward-facing step lost no total pressure in `Gas::expand` (isentropic
closure). It now closes the step with the base pressure of Korst's theory and the duct momentum balance.
**Module:** `src/physics/gasmodels`
**AIs involved:** Claude (plan, implementation, checks); Codex `gpt-6.1-terra`/high and Grok `grok-4.7`/high (plan jury,
code jury); Codex `gpt-6-luna`/medium (language sweep of the usage guide)
**Plan:** `todo/gas_expand_base_pressure.md` (complete)

## Why

In a scramjet combustor case (strut injector, Ma 3.45 at the base, area ratio 0.825), a 1D model lost 21 % total
pressure between 100 and 300 mm where 3D RANS averages lost 38 %; the gap sat behind the strut base. With the Korst step
(and the strut faces in the wetted perimeter of the scratch geometry) the 1D curve follows the RANS total pressure
within about 1 bar from 150 mm on (36.7 vs 35.7 bar at 150 mm, 18.0 vs 17.0 at 900 mm).

Christian's rulings: Korst only, no flag ("an isentropic step is the limit of a smooth widening, which belongs to the
duct equations"); non-ideal gases error on a supersonic step; errors on non-convergence kept (no retry path above
`expand`); the allocation fix kept.

A wrong turn on the way: a momentum balance with base pressure equal to the upstream pressure at supersonic speed
gains total pressure (+3.2 % at Ma 3.45), and the supersonic branch had in fact been isentropic since the ASC 2026
release; an early claim that `expand` violated the second law was retracted.

## What changed

- `expand`, supersonic branch: mass, momentum with ṁu1 + p1 A1 + p_b (A2 − A1), energy (`momentum_duct`, Newton from the
  isentropic solution, relative residuals < 1e-10); errors if not supersonic or if the entropy falls. Sonic inflow takes
  the subsonic branch.
- `base_pressure( T, p, u )`: Korst (NASA CR H-64-008 1964, Eqs. K5, K8, assumptions 1-6): one unknown, the base
  temperature on the upstream isentrope; corner expansion through `prandtlmeyer::Wave`, dividing streamline from (K8)
  with Λ = 1 at the Crocco number of the expanded stream (local γ), total pressure by `T_from_h` and `total`,
  recompression by a weak oblique shock built on the normal `shock` (golden search for the detachment maximum).
- `korst_dividing_velocity( C² )` public; `init_gauss_rule` shared with `prandtl_meyer`.
- `shock` (normal) and `total` use member scratch instead of local matrices; results bit-identical.
- Usage guide, two reference rows (`Hastings 1965`, NASA CR H-64-008).

## Evidence

| Check | Result |
|---|---|
| φ_d(C²) against scipy adaptive quadrature | equal to 1e-15 (0.6163 at C² = 0; 0.587 is Chapman's laminar value) |
| p_b/p1, cold air, against an independent perfect-gas Korst script | Ma 2: 0.345 vs 0.347; Ma 3: 0.173 vs 0.180 |
| against Beastall-Eggink (Hastings 1965, Eq. 1, Fig. 14) | within about 6 % for Ma 2-3 |
| subsonic branch | bit-identical to a7fd7a7 |
| gas-model suite out of tree | 66/66 Armadillo and Blaze |
| `make check` | 19/19, sandbox clone in `/tmp` with `USE_GASMODELS=ON`, run by Claude at Christian's request |

## Open

- No published Korst table at hand; the review notes that Korst over-predicts base pressure against experiments
  (Nash, Cooke).
- One `base_pressure` call costs 0.15-0.5 s (200-step walk, Newton over composite Gauss integrals).
