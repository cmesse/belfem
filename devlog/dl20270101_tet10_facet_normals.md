# TET10 facets get their own normal and area

**Date:** 2027-01-01
**Purpose:** DR-235, `Calculator::normal_tet_curved`
**Module:** fem/kernel
**AIs involved:** Claude Opus 5.6 ( change, test ); jury: Fable, gpt-6.3-astra high, grok-4.7 high; comment sweep gpt-6-luna medium
**Status:** done, DR-235 struck
**Verification:** all 21 test programs in Release/Blaze and Debug/Armadillo ( cache checked ), MPI on 2 and 4 ranks; `FacetNormals.Tet10` fails on the old code
**Exchange:** `review_tet10_normal`, found in `review_curved_flag_second_order`

## Summary

The formula took row 1 of the Jacobian for node 1 and row 2 for node 2. The shape functions are N0 = xi, N1 = zeta, N2 = eta, N3 = tau, so
on a straight element the rows are nodes 0, 2 and 1, each relative to node 3. Faces 0 and 2 therefore got each other's plane and area, and
all four normals pointed inward. Straight TET10 were affected too, because every second-order element counts as curved today.

## Who was affected

Surface integrals on TET10: heat flux, convection, symmetry and background field. `MaxwellFactory` stops for every second-order mesh, so in
practice only the heat terms were reachable. `maxwell::TMatrix` is linear in the normal, but that stop comes before it: no stored `.bfm`
weight depends on the sign. No shipped deck uses TET10. TET20 and TET35 use the same function and are not tested.

## The test

`tests/fem/test_FacetNormals.cpp` compares normal and area at every integration point with the cross product of the facet's own derivatives,
and checks that the normals sum to zero and give three times the volume. TET10, PENTA15, PENTA18, HEX20 and HEX27, straight and curved.
A first version checked only the integrals; Astra showed that it accepts a normal of wrong length with a matching area.

## Open Questions

- The bubble functions of TET4 and TET10 for faces 0 and 2 are exchanged, each vanishes on its own face ( `cl_IFG_TET4A.hpp`,
  `cl_IFG_TET4C.hpp`; found by Astra, TET4 read again ). Enrichment is always off, so nothing uses them. Not changed.
- The curved flag of straight second-order elements: `todo/curved_flag_second_order.md`, audited, not coded.

## Files Updated

- `src/fem/kernel/cl_FEM_Calculator.cpp`
- `tests/fem/test_FacetNormals.cpp` ( new ), `tests/fem/CMakeLists.txt`
- `todo/curved_flag_second_order.md` ( new ), `todo/README.md`, `todo/debt_register_closed.md`
