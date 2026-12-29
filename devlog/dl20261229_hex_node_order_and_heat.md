# Hex elements: node flip, surfaces after a flip, heat conduction on second- and third-order hexes

**Date:** 2026-12-29
**Purpose:** Record of the defects in the flip of mirrored hexes and of the fix; HEX20, HEX27 and HEX64 admitted for equations without edge unknowns.
**Module:** fem/kernel, mesh
**AIs involved:** Claude Opus 5.6 (plan, code, tests); code jury, blind: Fable, Astra (gpt-6.3-astra, high; two readings), Grok (grok-4.7, high); comment sweep: gpt-6-luna, medium. Another session reported the stop on HEX27.
**Status:** done; plan in `todo/closed/hex_node_order_and_heat.md`
**Verification:** all suites pass in two sandbox builds (Release/Blaze, Debug/Armadillo), the MPI programs on 2 and 4 ranks. The sandbox also held the uncommitted `bdf5`, thermal sub-step and resistivity changes, which share no file with this commit; the full run was not made without them.

## Summary

The shape functions and the reordering from Gmsh to Exodus are right; this was checked against the parameter coordinates before anything was changed (HEX20, HEX27, HEX64). Christian first stopped the change and then set the order: HEX8 first, then the lists of HEX20 and HEX27 from the coordinates.

**Surfaces after a flip.** `MeshChecker` exchanges xi and eta of an element with negative volume, which renames its sides. Facets linked before kept the old side number and node order.
With a film condition on such a face, reversed HEX8 elements gave temperatures wrong by 6 to 23 K without a message, depending on the number of ranks. Reached by programs that build the `Kernel` from a mesh with links; `belfem` creates the links after the check (read, not run).
`relink_facets` now finds the side again on master and slave and stops if the facet does not have exactly the nodes of that side.

**Swap lists.** The lists of HEX20 and HEX27 were no mirror image of the element in any node order. New: (1,3)(5,7)(8,11)(9,10)(13,15)(16,19)(17,18), for HEX27 also (23,25)(24,26). HEX8 and HEX64 were right.

**Heat conduction.** `Calculator::allocate_memory` stopped on HEX20, HEX27 and HEX64 for lack of edge functions, also without edge unknowns. They now pass unless the equation has `edge_h`. `CurvedElementChecker` got a case for HEX64, without which no kernel could be built.

## Tests

`tests/fem/test_HexHeatConduction.cpp`, in `femmpi`: copper box with films, heat flux along each axis, all 48 symmetries of the cube as node orders; error against the 1D balance below 1e-6 K for the four types.
A serial test covers the flip on a mesh that is not finalized. The test fails with the old lists, without the new links, with only the master linked, with the old slave orientation kept, and with the facet list of the mesh instead of the sidesets.

## What did not work

Repairing the surfaces with `unfinalize()` and `finalize()` in the `Kernel` made the side numbers consistent and moved the facets to the wrong place: the facet nodes are copied from the stale side.
A distorted HEX64 test was dropped, since it passed with the opposite answer of the curvature check too: elements of higher order start as curved and the flag is never cleared.

## What the jury changed

Fable and Astra found that the mixed node order covered 12 of 48 symmetries. Astra rejected the first version: facets of an unfinalized mesh were missed, and facet nodes were overwritten without a check; in the second reading the check was extended to the slave. Grok approved.
Refused: neighbor lists indexed by side, which are only created for tapes after the check. No auditor has read the last version of the node check, and no test triggers its stop.

## Open Questions

- PENTA15 and PENTA18 have one wrong pair, 6 and 9 instead of 6 and 8; corrected on the same day, `dl20261229_penta_flip.md`.
- The 34-point rule for quadratic hexes is not exact for the stiffness of HEX27: energy ratio 0.70 to 1.62 on the reference cube, no additional zero-energy modes. Not changed.
- A sideset with outer facets first and inner facets later has no integration on the slave; older, not reproduced.
- Only static heat conduction was run on HEX20, HEX27 and HEX64.

## Files Updated

`src/fem/kernel/cl_MeshChecker.{hpp,cpp}`, `src/fem/kernel/cl_FEM_Calculator.cpp`, `src/mesh/cl_Mesh_CurvedElementChecker.{hpp,cpp}`, `tests/fem/test_HexHeatConduction.cpp`, `tests/fem/CMakeLists.txt`
