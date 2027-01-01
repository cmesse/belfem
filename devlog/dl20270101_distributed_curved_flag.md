# The curved flag of first-order elements reaches every rank

**Date:** 2027-01-01
**Purpose:** Record DR-234: the repair in the mesh distributor, its test, and what is not covered
**Module:** `src/mesh`
**AIs involved:** Claude (Opus 5.6), Codex (gpt-6.3-astra, high), Grok (grok-4.7, high), Claude Fable as blind third seat, Codex (gpt-6-luna, medium) for the comments

## What changed

`CurvedElementChecker` flags warped QUAD4, PENTA6, PENTA6TS and HEX8 on rank 0. Seven functions of `cl_Mesh_Distributor.cpp` returned at once on a
first-order mesh, so the flag stayed there. The returns are gone, sender and receiver together; an empty list is sent as an empty list. The mesh guide no
longer names the exception.

**Effect:** `Calculator::dV_ts` without edge function takes the determinant of the first integration point when the flag is missing. A warped thermal
layer element therefore had a slightly wrong volume on ranks above 0. Maxwell runs flag again on every rank ( read, not run ) and should not change.

## Test

`tests/fem/test_DistributedCurvedFlag.cpp`: 8 x 8 x 2 PENTA6TS of 1 m, all but the first column twisted, and a straight mesh. Flags of elements and facets by
construction, the volume against Simpson on the corner coordinates. In the MPI program and, with MUMPS and HDF5, in the serial one.

## Audit

Plan and code by all three seats; all accept the source change unchanged. **The weak part was my test.** The first geometry hid the wrong volume, because
the first integration point lies at mid-height. After the audit: the serial registration had no MUMPS guard, the twisted elements could all fall to rank 0, and
eight elements were blind in the volume check. Codex re-read the corrected test on `4c95fac`: no P0 to P2.

## Evidence

- All 21 suites passed in debug ( Armadillo ) and release ( Blaze ) on `4c95fac` plus this change; the distributor and shell stack tests also on 2 and 4 ranks.
- The test against the old distributor ( base `5a7ca1d`, linked separately, both builds alike ): 136 wrong flags and 40 wrong volumes on 2 ranks, 310 and 84
  on 4, every rank above 0 red. One rank passes, as expected.

## Not covered

- The test does not check that a rank received all its entities; a missing one would not be noticed ( P3 of the re-read ).
- QUAD4TS in a 3D mesh ( no supported configuration found ), a mesh without facets, a rank without elements.

## Open for Christian

The warp check compares a volume with the fixed limit 2e-9 m³. Elements of about 1 mm or smaller are never flagged, on any rank ( read ). Not part of DR-234.
