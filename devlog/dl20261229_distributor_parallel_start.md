# Distributor: two meshes that did not start on several ranks

**Date:** 2026-12-29
**Purpose:** Record of two old defects in the mesh distribution and their fix.
**Module:** mesh
**AIs involved:** Claude Opus 5.6 (plan, code, tests); plan and code jury, blind: Fable, Astra (gpt-6.3-astra, high), Grok (grok-4.7, high); comment sweep: gpt-6-luna, medium.
**Status:** done; plan in `todo/closed/distributor_mesh_without_ties.md`
**Verification:** all suites pass in two sandbox builds (Release/Blaze, Debug/Armadillo), the MPI programs on 2 and 4 ranks. The sandbox also held the uncommitted `bdf5`, thermal sub-step and resistivity changes; none touches the files of this commit, but the full run was not made without them.

## Summary

Two kinds of mesh stopped at startup on two or more ranks. Serial runs were not affected, and since both ended in an abort, no finished run is wrong.

**A mesh in which nothing is tied** (no cuts, thin shells, periodic planes or other constraints), for example a plain cube. Rank 0 sends no tie data if there are none,
but the workers called `ProtoMesh::create_t_matrices` all the same and read an empty list: index error in debug, segmentation fault in release.
`Distributor::run` now makes the call only if `mNumberOfAllTMatrices > 0`; that number is broadcast. Found by the session that plans the radiation module.

**A second-order mesh with boundary facets.** `Distributor::flag_curved_facets` sent positions in the facet list, and `ProtoMesh::create_facet_extra` looked them up as IDs
("Key 0 not found in map"). It now sends the IDs, as the version for elements does. Noticed by Fable in the audit of the first fix, then reproduced.

## Tests

`tests/fem/test_Distributor.cpp`, in `femmpi`: `AMeshWithoutHangingBasesReachesEveryRank` and `ASecondOrderMeshWithFacetsReachesEveryRank`.
Without any fix the first fails, with the first fix only the second fails, with both they pass; both builds, 2 and 4 ranks.

## What the jury changed

All three approved both fixes with changes, and all changes were to the tests. The first version called `collect` on every rank and would have hung (Astra, Grok).
It also summed areas only, which hides lost and doubled elements; it now compares the sum of the owned IDs.
The second test had expectations that always hold and facets on one side only; it now has facets on four sides with IDs apart from the indices.
The auditors have not read the final version of the tests.

## Open Questions

- Not tested: ties on some ranks only; a solve on a mesh without ties.
- Control points that are no source of a tie are not sent to the workers. No present mesh has them.
- Facet IDs are assumed unique and not checked.
