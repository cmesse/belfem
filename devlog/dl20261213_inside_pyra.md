# The inverse element map tests the pyramid, not its bounding box

**Date:** 2026-12-13
**Purpose:** `ElementMapper::inside_pyra` accepted the box |ξ|, |η| ≤ 1, 0 ≤ ζ ≤ 1. Found again by Grok in
the jury of the pyramid shape functions (`dl20261213_pyramid_conforming_shape_functions`); on record since
INC-239 (`dl20260505_element_mapper_second_sweep`). Christian: fix it in a commit of its own.
**Module:** `src/fem/interpolation` (`cl_IF_ElementMapper`), `tests/fem`
**AIs involved:** Claude Fable 5.2 (fix, test, gates). Codex `gpt-6.1-terra`/high and Grok `grok-4.7`/high on
the diff.
**Status:** COMPLETE.
**Verification:** `make check-fast` in an own build tree of the worktree (debug, Armadillo, non-free sources linked
in, Python binding off) at b3fc1e1 plus both pyramid changes: 10 of 10 suites. The extended test built in scratch
against the mapper of HEAD fails on 7 points. Serial only.
**Exchange:** `review_inside_pyra`

## Summary

The reference pyramid of `param_coords` is |ξ|, |η| ≤ 1 − ζ, 0 ≤ ζ ≤ 1. `inside_pyra` now tests that set,
with `BELFEM_MESH_EPSILON` added to the half width `1 − ζ`, in the manner of `inside_tet`. A point beside a
triangular face was reported as inside the pyramid before.

`ElementMapper.OutsidePointsAreRejected` gains, on the affine PYRA5: three points in the old box and outside
the pyramid, four points 1e-6 beside a triangular face (outside); four points on triangular faces, one on
an edge to the apex, the apex, and two more interior points (inside).

## What the jury found

Both auditors: the predicate is BELFEM's reference pyramid and the test points are classified correctly.

- The contract comment in `cl_IF_ElementMapper.hpp` still stated the box (Grok). Reworded.
- No point on a face, on an edge, at the apex or near the tolerance (both). Added.
- For ζ in (−ε, 0) the half width exceeds 1 + ε by at most ε (Grok). Left, like the other half-space
  tolerances.

## Open

- `cl_EdgeCutter.cpp:454-469` asks the mapper whether a projected point lies in a facet's parent element.
  A point beside a triangular face is now refused by the pyramid. What the cutter does when neither
  parent claims the point was not traced, and neither auditor answered it.
- Only an affine PYRA5 is tested; PYRA13 and PYRA14 share the predicate. A curved pyramid is not tested.
- A Newton iteration that does not converge still aborts (`cl_IF_ElementMapper.cpp`, `evaluate_general`;
  Codex: against the documented policy, older than this change).

## Files Updated

- `src/fem/interpolation/cl_IF_ElementMapper.cpp`, `cl_IF_ElementMapper.hpp`
- `tests/fem/test_ElementMapper.cpp`
