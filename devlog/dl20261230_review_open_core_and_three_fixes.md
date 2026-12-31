# Review of the open-core changes of two other sessions, and three fixes

**Date:** 2026-12-30
**Purpose:** decide which changes to the open core stay; repair the defects the review confirmed
**Module:** `src/mesh`, `src/sparse`, `src/fem/kernel`
**AIs involved:** Claude (Opus 5.6). Review and code jury: Fable, `gpt-6.3-astra` high, `grok-4.7` high; second reading and comment sweep `gpt-6.3-astra` and `gpt-6.1-terra` medium
**Verification:** all suites in Release/Blaze and Debug/Armadillo, the MPI programs on 2 and 4 ranks, on the then current
`devel` together with the open `bdf5`, thermal step and resistivity changes; after a prose sweep the mesh, sparse, math and
physics suites, 112 field tests and `sparsempi`, `femmpi` again. Six breaks, one per part of the fixes, fail their tests.
The writer compiles without Exodus
**Exchange:** `review_open_core`, `fix3`, `fix3_v2`

**Correction, 2026-12-31:** the runs called Debug/Armadillo here used a build that had fallen back to Release/Blaze ( the CMake cache in
`/tmp` had been deleted, the reconfigure took the defaults ). So this text shows one configuration only. A real Debug/Armadillo build,
settings checked, later passed all 21 test programs on `d571776` plus the tied side coating ( `7421d40` ), the MPI ones on 2 and 4 ranks. This commit alone was not
repeated in it.

## What prompted it

Christian asked for a jury review of everything two other sessions had changed or proposed in the open
core, with the default to reject what is no bug fix. Neither had committed anything there; the review covered two texts, a
guard, a plan, a proposal, and my own three commits of 2026-12-29.

## Rulings (Christian, 2026-12-30)

| Item | Ruling |
|---|---|
| Line elements in a 3D mesh | allowed; VTK writes them, Exodus does not. The radiation session codes it in a sandbox |
| Heat conduction on HEX20, HEX27, HEX64 (`6817a8f`) | stays. Astra and Fable had voted against it as an extension |
| Third element at a facet, Exodus side sets, serial solvers | repair |
| Text on the constant Jacobian of thermal layers | corrected, shortened, committed as `1b46eed` |

## What landed

**ExodusWriter.** Exodus numbers elements in the order of the written blocks. The writer sorts the blocks by id but took the
element numbers of side sets from the order of the mesh. If the two differ, a side set names an element of another block,
without a message. ParaView 6.1 then shows the side set on the wrong body; with line elements in the file its older reader
crashed. The numbers now come from the written blocks. Blocks of lines in a 3D mesh are left out, a side set on an element
that is not in the file is refused, and so is a mesh without any element to write. Whether a shipped deck has unsorted
blocks was not checked.

**Mesh::populate_element_neighbors.** A third element at one facet was written past the end of a container with two slots.
It is now an error that names the three elements. The only caller works on the extracted mesh of a thin shell, where branching
tapes are refused earlier.

**Solver.** The constructor exchanged the settings for every type, so a SuperLU solver created on rank 0 alone
( `Spline::update_data` ) left messages that a later receive took for its own data. SuperLU, UMFPACK and PARDISO do not
exchange settings any more; their wrappers never read them.

## What the juries changed

All three seats confirmed the three defects. Astra and Fable found that the first version of the writer did not compile
without Exodus. All asked for the refusal of element number 0, for the corrected contract of `DofManager::set_solver` and the
guides, and for stronger tests: two elements per block, 2D meshes that keep their lines, a solver on a rank other than 0, and
a check that parallel solvers still take the settings of rank 0. Not taken: memory that is not released after an error that
ends the program; stale element indices of a mesh that was changed and not finalized again, which `Mesh::save` excludes.

## Open Questions

- `ex_put_map` writes the element ids as an order map; `ex_put_id_map` would be the right call. Older than this change.
- `cl_Spline.cpp` tests `BELFEM_UMFPACK`, a macro that no build defines; the build defines `BELFEM_SUITESPARSE`.

## Files Updated

`cl_Mesh_ExodusWriter.{hpp,cpp}`, `cl_Mesh.cpp`, `cl_Solver.{hpp,cpp}`, `cl_FEM_DofManager.hpp`, `sparse_usage_guide.md`,
`io_usage_guide.md`; new `test_ExodusWriter.cpp`, `test_MeshNeighbors.cpp`, `test_SerialSolverMPI.cpp`

## Addendum, same day: the third element in `FaceFactory`

The cohomologies session read that `FaceFactory::find_face_owners` drops a third element at one face without a message, and that
`CutFactory::run` creates the faces before `Mesh::populate_element_neighbors` can report it. The element then has a null face
pointer in the cut generation ( read, not reproduced ). The same check now stands in `find_face_owners`; approved by Christian.
Blind code audit by Fable 5.2, `gpt-6.3-astra` high and `grok-4.7` high: no valid mesh reaches the error, two approve, Astra after
removal of a test comment. `.bfm` files and the distributor build their faces from stored owners and do not pass this check.
Gates: all suites in both builds, MPI programs on 2 and 4 ranks, run together with the uncommitted order rule for BDF3 and BDF4;
the mesh suite again with the final test. The new test fails without the check.

Open, from Fable, low confidence, not traced to a deck: a quadrilateral face is keyed by its three lowest corner indices. At the
corner of a thin shell with one duplicated node, both sides could get the same key and be joined again.
