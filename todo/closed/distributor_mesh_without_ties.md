# Parallel start: meshes without hanging bases, second-order meshes with facets

**Date:** 2026-12-29
**Purpose:** The kernel must start on several ranks if no basis has sources, and if a second-order mesh has facets.
**Module:** mesh
**Status:** done 2026-12-29, approved by Christian; all suites pass in both builds, MPI on 2 and 4 ranks. Record: `devlog/dl20261229_distributor_parallel_start.md`.

## Defect

`Distributor::populate_t_matrices`, `send_t_matrices` and `receive_t_matrices` return if `mNumberOfAllTMatrices` is 0. `Distributor::run` calls
`ProtoMesh::create_t_matrices` on the workers all the same, and that reads the empty `mNumTargets`: index error in debug, segmentation fault in
release. Reported with a reproducer by the session for the radiation module; repeated in the debug build on 2 and 4 ranks. Serial runs are not affected.
The faulty call is as old as the first commit of the repository's present history or older; not traced further.

## Fix

- [x] R1 `Distributor::run` calls `create_t_matrices` only if `mNumberOfAllTMatrices > 0`. The number is broadcast with the other counts.
  The skipped call to `collect_hanging_basis` would only leave the lists empty, as they are.
- [x] R2 Test `Distributor.AMeshWithoutHangingBasesReachesEveryRank` in `femmpi`, 2 and 4 ranks: the kernel starts, every rank owns elements, the sum of the owned element IDs is the exact one.
- [x] R3 `Distributor::flag_curved_facets` sends facet IDs. Today it sends indices, and `ProtoMesh::create_facet_extra` looks them up as IDs; the
  version for elements converts. Reproduced: a second-order box with boundary facets stops on 2 and 4 ranks with "Key 0 not found in map",
  both builds; the same box in first order starts. Not a wrong geometry: a second-order
  element counts as curved until the checker clears the flag.
- [x] R4 Test `Distributor.ASecondOrderMeshWithFacetsReachesEveryRank`, same place.

## Gate

Each test fails without its fix and passes with it, both builds, 2 and 4 ranks; the whole `femmpi` suite passes.

## Audits, 2026-12-29

Fable, Astra and Grok: approve with changes. Cause, place of the guard and the case "ties exist, but none for one worker" confirmed by reading.
Taken: the first test called `collect` on every rank and would have hung; it only summed areas, which hides lost and doubled elements.
Not covered by a test: ties on some ranks only; fields and a solve on a mesh without ties.

## Found beside it

- Control points that are no source of a tie are not sent to the workers ( Fable, Astra ). The comment in the source says that no present mesh has them.

## Code audits, 2026-12-29

Fable, Astra and Grok: approve with changes. Both fixes right and complete, tests too weak ( expectations that always hold, facets on one side only ). Taken: facets on four
sides, facet IDs apart from the indices, sum of the owned IDs. Facet IDs are assumed unique, not checked; older, not part of this change.
Not taken: a linear facet beside a second-order element ( Grok ); no such mesh is known, and the change can only set its flag right.
