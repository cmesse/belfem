# A processed mesh read by its path knows its dimension

**Date:** 2026-12-31
**Purpose:** `Mesh( path )` with a `.bfm` or `.hdf5` file left the mesh with 0 dimensions
**Module:** `src/mesh`
**AIs involved:** Claude (Opus 5.6); jury on the diff: Fable, Codex (gpt-6.3-astra, high), Grok (grok-4.7, high)
**Verification:** the new test fails without the fix and passes with it, Release/Blaze and Debug/Armadillo. All 21 test programs passed in both builds, the MPI ones on 2 and 4 ranks; they ran together with the uncommitted restart after corners. Seven parallel runs first hit their time limit on a loaded machine and passed when repeated
**Exchange:** `review_bfm_dimension`

**Correction, 2026-12-31:** the runs called Debug/Armadillo here used a build that had fallen back to Release/Blaze ( the CMake cache in
`/tmp` had been deleted, the reconfigure took the defaults ). So this text shows one configuration only. A real Debug/Armadillo build,
settings checked, later passed all 21 test programs on `d571776` plus the tied side coating ( `7421d40` ), the MPI ones on 2 and 4 ranks. This commit alone was not
repeated in it. What the 2D file does in debug without the fix is not known.

## Summary

`BfmFile::load` set the dimension only when it allocated the mesh itself. If the mesh passes itself in, as the path constructor does,
`mNumberOfDimensions` stayed 0. Consequences:

- 2D file: `ProtoMesh::create_nodes` takes the 3D branch and reads a third row of a matrix with two rows. In the test the
  coordinates of three nodes were wrong, without a message ( release ).
- 3D file: `scale_mesh` moves all nodes to the origin, and the Exodus writer gets 0 dimensions ( read, not run ).

Now `load` sets the dimension in both cases. Affected: `visualize`, `msh2exo`, and any caller that gives the constructor a processed
mesh. The `belfem` program is not affected, it reads through `BfmFile( path )`.

## Limits

- The test runs on one rank; the broadcast of the dimension is not tested, also not by the parallel suites.
- Older, separate, not changed ( Astra, Fable ): the path constructor broadcasts from rank 0 also if the master is another rank.

## Files Updated

`src/mesh/cl_Mesh_BfmFile.cpp`, `tests/mesh/test_BfmFile.cpp`
