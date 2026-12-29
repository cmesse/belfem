# Hex elements: flipping of mirrored elements, heat conduction on HEX20, HEX27 and HEX64

**Date:** 2026-12-29
**Purpose:** A mesh may list the nodes of a hex in any of the 48 orders that describe the same cube; heat conduction must run on all four hex types and give the same result.
**Module:** fem/kernel, mesh
**Status:** done 2026-12-29, see `devlog/dl20261229_hex_node_order_and_heat.md`. Order of work set by Christian: HEX8 first, then HEX20 and HEX27 from the parameter coordinates, HEX64 too.

## Findings

1. HEX8: `MeshChecker` puts every node in the right place, but facets linked before the check keep the old side number and node order of the element.
   With a film condition on such a face the heat problem gave temperatures wrong by 6 to 23 K without a message, depending on the number of ranks.
   Reached by programs that build the `Kernel` from a mesh finalized with connectivities. The `belfem` program reads a Gmsh mesh without links and creates them after the check.
2. The swap lists of HEX20 and HEX27 are no mirror image of the element. HEX8 and HEX64 are right.
   Node positions after reading a Gmsh mesh and the side definitions were compared with the parameter coordinates for HEX20, HEX27 and HEX64 ( HEX8: sides only ): all right.
3. `Calculator::allocate_memory` refused HEX20, HEX27 and HEX64 for lack of edge functions, also if the equation has no edge unknowns.
   The readers of the edge data, `MaxwellPostprocessor::update_dofs_nedelec` and `maxwell::l2_h`, belong to equations with `edge_h` in `all_fields`.
4. `CurvedElementChecker` has no case for HEX64, so no kernel could be built with it.

## Fix

- [x] R1 `MeshChecker::relink_facets`: after a swap, each facet of a swapped element gets its side, node order and orientation on the slave again. It goes through the sidesets, since the facet list of the mesh is empty before `finalize`, and stops if a facet does not have exactly the nodes of its new side, on the master and on the slave.
- [x] R2 Swap lists of HEX20 and HEX27: the exchange of xi and eta, from `param_coords`.
- [x] R3 HEX20, HEX27 and HEX64 pass `allocate_memory` if the equation does not have `edge_h`; with it they stop as before.
- [x] R4 HEX64 always counts as curved. Elements of higher order start as curved and the checker never clears the flag of a volume element, so the returned value has no effect today and no test pins it.
- [x] R5 Test `HexHeatConduction.*` in `femmpi`: copper box with films, heat flux along each axis, normal node order and all 48 symmetries of the cube; sides, node order, normals and slaves of the facets on nine planes; the flip on a mesh that is not finalized.
- [x] R6 Audit, all suites, devlog, commit after Christian has seen the result.

## Evidence

- Sandbox with Gmsh-ordered meshes of 36 elements, straight and distorted, three node orders, three axes, 1 and 4 ranks, two builds: the error against the 1D balance does not depend on the node order
  ( HEX8 5e-3 K distorted, 7e-9 K straight; HEX20 5e-4 and 3e-7; HEX27 4e-6 and 3e-7; HEX64 2e-7 and 1e-7 ).
- R5 on 1, 2 and 4 ranks, two builds: 30 of 30 runs pass. The part on the unfinalized mesh is serial.
- The test fails with the old lists, without the new links, with only the master linked, with the old orientation kept, and with the facet list of the mesh instead of the sidesets.
- Only static heat conduction was run. The other equations without `edge_h` are admitted too, but were not run on these types.

## Found beside it, not part of this change

- The swap lists of PENTA15 and PENTA18 have one wrong pair: 6 and 9 instead of 6 and 8 ( corrected 2026-12-29, `devlog/dl20261229_penta_flip.md` ). Other types checked and right: TRI10, TRI15, TET10, TET20. Not checked: TET35, HEX8TB. A flipped PENTA15 or PENTA18 with linked facets now stops, on the sides that contain the wrong pair.
- `SideSet::impose_alpha` creates the fields `alpha` and `Tinf` but does not write the values per side set; the caller has to.
- The integration rule for quadratic hexes ( order 7, 34 points ) is not exact for the stiffness of HEX27: on the reference cube with constant conductivity the energy of a field that is not constant is between 0.70 and 1.62 times the exact value, without additional zero-energy modes. HEX20 uses the same rule.
- A sideset with outer facets first and inner facets later has no integration on the slave ( `cl_FEM_SideSet.cpp`, type of the first facet ); older than this change, not reproduced.
