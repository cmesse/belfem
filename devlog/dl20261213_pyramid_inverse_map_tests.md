# Tests of the inverse map of the pyramids

**Date:** 2026-12-13
**Purpose:** Christian: write the tests for the inverse check of the pyramids, then DR-211 can be closed
and committed. Follows `dl20261213_pyramid_conforming_shape_functions` and `dl20261213_inside_pyra`.
**Module:** `tests/fem` (`test_ElementMapper.cpp`); no source change
**AIs involved:** Claude Fable 5.2 (tests, gates). Codex `gpt-6.1-terra`/high and Grok `grok-4.7`/high on
the test diff.
**Status:** COMPLETE. With this the three pyramid commits go to `devel`.
**Verification:** `make check-fast` in an own build tree of the worktree (debug, Armadillo, non-free sources linked
in, Python binding off): 10 of 10 suites; `ElementMapper.*` 12 of 12. Mutants in scratch builds: with the box check
of before, `PyramidOutsidePointsAreRejected` and `PyramidAcceptanceBand` fail (96 expectations); with the
polynomial functions of before, `PyramidFacetPointsAreFoundOnTheFacet` fails. Serial only.
**Exchange:** `review_pyramid_inverse_tests`

## Summary

Six tests, each on PYRA5, PYRA13 and PYRA14:

| Test | Maps | What it pins | Fails for |
|---|---|---|---|
| `PyramidRoundTrip` | straight, affine, curved | forward with the element's functions, then the Newton inverse; points on faces, apex edges, the base, next to a corner and to the apex | a non-converging or wrong inverse |
| `PyramidInverseOfAnAffineMap` | straight, affine | the physical point comes from the affine map itself, not from the shape functions | functions that do not reproduce linear fields in the interior |
| `PyramidNodesAreFoundAtTheirParametricPositions` | straight, affine, curved | every mesh node maps back to its column of `param_coords`, apex included | a node order that differs between mesh and interpolation |
| `PyramidFacetPointsAreFoundOnTheFacet` | affine, curved | a point placed on a facet by the facet type's functions, in the order of `get_nodes_of_facet`, lies in the pyramid at the matching position | the old polynomial functions (DR-211) |
| `PyramidOutsidePointsAreRejected` | straight, affine, curved | twelve outside points, each of the six bounding planes crossed | the old box check |
| `PyramidAcceptanceBand` | straight, affine | 1e-10 beyond each bounding plane is inside, 1e-8 is outside | the old box check; a wrong tolerance |

`curved_3d` moves the corner nodes too, so the base of the PYRA5 is warped and its map is rational.

## What the tests cannot see

- A round trip is consistent for any nodal basis: `PyramidRoundTrip` and the node test pass with the old
  functions. Conformity is seen by the facet test here and by `LagrangeInterpolation.PYRA*FacetTraces`.
- `curved_3d` is mild (coefficients 0.03 to 0.05). A strongly curved pyramid, or one that nearly degenerates
  at the apex, is not tested. The apex node of the curved elements is found; why the iteration converges
  there, where the gradient depends on the direction, was not analysed.
- Outside points of the curved elements are made by extrapolating the element's own functions. Grok rated
  a failure of that as possible (40 %); it does not occur for these points.

## What the jury found

- The outside points crossed only two of the four triangular faces (Codex). All four now, and the base.
- The round trip shares its oracle with the code under test (Codex, and my own pre-registered point).
  `PyramidInverseOfAnAffineMap` uses the affine map as the oracle.
- Nothing tested either side of the 1e-9 tolerance (Codex). `PyramidAcceptanceBand`.
- The point list was misnamed and its comment wrong (Grok). Renamed, comment counts the points.
- The facet test's expected position was checked by Grok against the facet node orders, the reversed base
  order included: right.

## Files Updated

- `tests/fem/test_ElementMapper.cpp`
- `todo/closed/pyramid_conforming_shape_functions.md` (the carried item is done)
