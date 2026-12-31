# Automatic integration rules for QUAD, HEX and PENTA18

**Date:** 2026-12-30
**Purpose:** decide whether the default rules integrate stiffness and mass matrices of tensor elements exactly
**Module:** `src/fem/interpolation`, `src/numerics`
**AIs involved:** found and measured by another session; plan Claude (Opus 5.6)
**Status:** CLOSED 2026-12-31. HEX27 takes 3x3x3 points by default ( version 3 ). HEX8, HEX20, QUAD and PENTA18 stay as they are by
ruling: their default mass is not exact, see the finding

## Finding ( measured on the reference element )

`IntegrationScheme::GAUSS` promises exactness by total degree, and `auto_integration_order` picks 4, 7, 10 for linear, quadratic
and cubic elements. A tensor element of order p has mass products of degree 2p in every direction, for HEX27 a total degree of 12.

| Element | Points today | Stiffness, energy / exact | Mass, energy / exact | Points of the exact tensor rule |
|---|---|---|---|---|
| HEX27 | 34 | 0.697 to 1.616 | 0.654 to 2.969 | 27 |
| HEX20 | 34 | 1 | 0.727 to 1 | 27 |
| HEX8 | 14 | 1 | 1 to 1.727 | 8 |
| QUAD9 | 12 | 1 | 1 to 1.318 | 9 |
| QUAD16 | 28 | 1 | 1 to 1.076 | 16 |
| PENTA18 | 40 | 1 | 0.430 to 1 | none in the code |

Exact in both: QUAD4, QUAD8, HEX64, PENTA6, PENTA15, TRI3/6/10, TET4/10/20. In a steady HEX27 heat problem the wall
temperature changes by at most 0.71 K.

Transient test of the same session ( unit cube, own Python code with the rules of the core, time integrated exactly ): the centre
temperature with HEX27 is wrong by 0.0104 with 34 points and by 0.0071 with 27 at t = 0.03, n = 4 elements per edge, exact value 0.772.
At n = 6 it is 0.0022 against 0.0016. The lowest decay rate has the same error with both rules. HEX8 with 14 points and with 2x2x2
agrees within 1e-4 at n = 4, so there the argument is cost, not accuracy. The effect vanishes with refinement.
Not tested: distorted elements, the other types, edge elements, a run through the core.
The files of the measurement were volatile and are not kept.

## Independent check ( 2026-12-30, `tmp/integration_rules/check/` )

Points and weights printed from the core, own shape functions and exact integrals in Python. The whole table is confirmed to all
digits given, and the rules with p + 1 points per direction are exact for every QUAD and HEX type. No stiffness matrix of QUAD or
HEX is rank deficient.

Poisson problem and lowest eigenvalue on the unit cube with HEX27, n = 2, 4, 6 elements per edge, straight and distorted:

| Rule | L2 error, n = 6 | Energy-norm error, n = 6 | Eigenvalue error, n = 6 | Orders between n = 4 and 6 |
|---|---|---|---|---|
| 34 points, today | 5.02e-4 | 1.990e-2 | 1.01e-4 | 2.97, 2.03, 3.91 |
| 27 points | 5.01e-4 | 1.970e-2 | 1.03e-4 | 2.97, 2.01, 3.96 |

On the distorted mesh the two rules differ by at most 1.1 % at n = 6. **The present rule costs no order of convergence.**

## Literature

- Hughes 2000, §4.1, "Effect of Numerical Quadrature": the full rate of convergence holds if the rule is exact for monomials up to
  total degree kbar + k - 2m, kbar the highest degree in the shape functions. For HEX27 that is 6 + 2 - 2 = 6; the 34-point rule has 7.
  HEX20 needs 4, HEX8 needs 2, QUAD9 needs 4, QUAD16 needs 7. All present rules satisfy this. Rank deficiency is a separate condition.
- Zienkiewicz & Taylor 2013, Vol. 1, §6.8.5.2: 2x2x2 points keep the rate for parabolic bricks; more points can even be a disadvantage.
- Bathe 2016, §5.5.5 and Table 5.9: always use "full" integration, the order that is exact on undistorted elements: 2x2, 3x3, 4x4
  points for 4-, 9- and 16-node elements. The proposal is this recommendation. For HEX27 the present rule misses it.

So the finding is right, but it is no defect of accuracy in the sense of convergence. For the change speak exact matrices on
undistorted elements, fewer points ( 27 for 34, 8 for 14, 216 to 64 for HEX64 ), and the usual meaning of "Gauss rule". Against it
speaks that all results on QUAD and HEX shift.

## Who is affected ( R2, read from the code and the decks )

- No shipped deck has HEX or QUAD elements in its mesh. 3D tapes on triangles give PENTA layers, which this plan does not touch.
- 2D tape decks get QUAD layers from the shell extrusion. They carry the power law, whose integrand is no polynomial, so fewer
  points there change results for a reason the table does not measure. A change of QUAD rules would shift these decks.
- `populate_for_master` / `populate_for_slave` take an explicit order and the rule of the facet geometry; both sides stay equal.
- Known users of HEX27: a nonfree module ( heat conduction; sets `GAUSSCLASSIC` itself ).

## Plan jury ( 2026-12-31, version 2 = 3x3x3 for HEX20 and HEX27 at order 0 )

Astra rejects, Grok and Fable approve with changes. What it settled:

- HEX27 with 34 points fails the patch test on curved elements ( Fable, own Python ): nodal error of a linear field up to 1e-3 of range 6
  with displaced mid nodes, not smaller under refinement if the displacement is a fixed fraction of h; 1e-15 with 3x3x3.
  So "costs no order of convergence" above holds for the smooth distortion tested, not in general.
- HEX20 has no such defect ( stiffness exact, patch error at most 4e-6 ) and gets slightly worse with k( T ). It leaves the plan.
- 3x3x3 has total degree 5, the 34 points 7. With a strong k( T ) on a coarse mesh 3x3x3 is worse ( k = exp( 2.5 T ), n = 2: 6.8e-4
  against 2.3e-4; reversed at n = 4 ). Support is Bathe 2016 §5.5.5 and Zienkiewicz & Taylor 2013 §6.8.5, not Hughes §4.1.
- Astra: the quartic fit of `fem::postproc` `Gradient` needs 35 independent samples; four bricks at a boundary node give 31 with 27 points,
  35 with 34. Confirmed by own calculation. But nothing in src, tests or nonfree uses the class, and with 34 points it is singular
  already at edges ( 34 ) and corners ( 30 ) of a box of straight elements.
- Only `IntegrationData::populate` is live; the element overload of `initialize_integration_points` has no caller.
- `GAUSSCLASSIC` with order 0 gives 125 points; order 3 or 4 gives 27. That module sets `GAUSSCLASSIC` and order 3, so it has 27 today.
- PENTA18: order 8 ( 50 points, in the code ) is exact for the mass. No kernel block accepts PENTA18 today.

## Proposal ( version 3 )

- **D1** HEX27 only, order 0 and scheme `GAUSS` only: `gauss_hex` with 3 points per direction, chosen in `IntegrationData::populate`.
- **D2** Everything else stays: HEX20, QUAD, facets, explicit orders, names, `auto_integration_order`, `compute_volume`.
- **D3** Tests: 27 points through a kernel block; exact mass and stiffness; a curved HEX27 that fails with 34 points; explicit order 7
  still 34 points; `test_IntegrationAuto` takes HEX27 as the one exception. Guide and the comment of the geometry overload are updated.

## Steps

- [x] **R1** repeat the table with an independent check, literature
- ~~**R1a** thin shell types and the axisymmetric weight~~ not needed: version 2 leaves QUAD alone
- [x] **R2** list who is affected: shipped decks by element type, facets ( the points of both sides must agree ), edge elements,
  code that uses a certain point, tests with reference values
- [x] **R3** plan jury: Fable, Astra, Grok ( started 2026-12-31 on the word of Christian: "let's do a jury round for the Hex27 and work on it" )
- [x] **R4** decision by Christian, 2026-12-31: HEX27 only; names, `GAUSSCLASSIC` and PENTA18 unchanged
- [x] **R5** code, tests, code jury ( Fable, Astra, Grok: approve with changes, all mandatory ones made ), sweep, all suites in both builds
