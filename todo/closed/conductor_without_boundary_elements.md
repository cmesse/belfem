# Refuse a Conductor Whose Boundary Has No Elements in the Mesh

**Date:** 2026-12-13
**Purpose:** DR-212. A conductor that borders air is coupled to it only through a sideset of the mesh file. Where the
mesh has no line ( 2D ) or surface ( 3D ) elements on that boundary, the conductor runs uncoupled and converges. The
setup shall stop with an error that names the place and the remedy.
**Module:** `src/fem/maxwell` (`MaxwellFactory`), `tests/fem`, `doc/input_file_reference.md`
**AIs involved:** Claude (plan, implementation), Codex and Grok (plan jury, code jury)
**Status:** ✅ COMPLETE (2026-12-13). The check and its tests are in, DR-212 is closed. Verified by `make check`, by a Gmsh
mesh with Physical groups ( refused, the old binary ran on it ) and by the setup of five shipped decks with bulk conductors.
Residual: a reused `.bfm` skips the check, documented.

## Facts

- `MaxwellFactory::create_hanging_edges_and_facets` couples conductor edges to phi only for sidesets of type
  `InterfaceCondAir`, and `InterfaceCondFerro` in h-phi. `ThinShell` facets are coupled by the same function, part 2.
- The type of a sideset is inferred in `Topology::detect_sideset_types` from its first facet. A facet that is in no
  sideset is never visited.
- `Topology::sideset_type` treats `Buffer` as `Air`. Conductor against `Coil` is refused there.
- Gmsh 4.15.2, conductor square in air, executed: without Physical groups 40 line elements; with Physical groups for the
  two regions only, no line elements; with `Mesh.SaveAll = 1` in addition, 40 again. No shipped `.geo` has Physical groups.
- BELFEM without these elements, executed ( first mesh of the test for DR-210 ): conductor edge dofs 0, stiffness part
  of `U` exactly 0, no message.

## Steps

- [x] **R1** `MaxwellFactory::refuse_uncoupled_conductor_facets()`, private, rank 0, called in `create_cuts` after
  `mTopology->run()` / `synchronize_maps()` and before `fix_facet_masters()`: the mesh is not cut yet, so both sides of
  a face share their nodes. No file of the cut pipeline changes.
  1. Return if there is no conductor block, or no block of type `Air`, `Buffer` or `Ferro`.
  2. Mark in a `DynamicBitset` with `6 * number_of_elements` bits ( element index, local facet ) both sides of every
     facet in a sideset of type `InterfaceCondAir`, `InterfaceCondFerro` or `ThinShell`.
  3. Flag all nodes of the phi blocks.
  4. For each facet of each conductor element that is not marked and has only flagged corner nodes: look among the
     elements of its first corner node for one in a phi block that has all corner nodes of the facet. If there is one, the
     facet is an uncoupled interface: count it and keep the first.
  5. Unflag the nodes. If the count is not zero: `BELFEM_ERROR` with the count, the two blocks, the element and the
     remedy.
- [x] **R2** tests in `tests/fem/test_WarmRestartFrameIndex.cpp` or a file of its own, through `MaxwellFactory`:
  (a) the wire mesh without sideset 28 is refused; (b) with one of the four lines missing it is refused; (c) the complete
  mesh passes; (d) a conductor one element thick, whose inner facets have all nodes on the boundary, passes.
  (e) 3D: one tetrahedral conductor in air, with and without its surface triangles.
- [x] **R3** one paragraph in `doc/input_file_reference.md` §8 next to "One master domain type per interface sideset",
  with a language sweep. Three comment lines in `input_schema.yaml` ( code jury ).
- [x] **R4** close DR-212.

## Risks

- A mesh that runs today is refused. Intended for uncoupled conductors. False refusals are looked for with the whole
  suite and the setup of the shipped decks with bulk conductors.
- A reused `.bfm` skips the check, like the check on mixed master types. To be stated in the document.
- `number_of_facets` of a supported volume element is at most 6.
- Cost: one pass over conductor elements; the neighbour search runs only for unmarked facets with all nodes on phi blocks.
- The node-to-element connectivity must exist at this point. If not, `connect_nodes_to_elements`.

## Gate

The tests above, each refusal test failing without R1; `make check`; setup of `tapestack3d`,
`helix`, `disk_pulse`, `rlc_circuit` and `tapestack2d_racetrack` passes ( changed by the plan jury: the CORC decks and
`tape_with_contact_and_defect` have no bulk conductor ).

## Open Questions

- **O1** Should a sideset that exists but has another type, for example a deck that declares the conductor boundary as
  `conductor symmetry`, be refused too? Proposal: yes, the coupling is missing just the same. The message says "no
  interface sideset". **RESOLVED 2026-12-13: yes ( Christian: "good plan" ), with a message that names the sideset and its type.**
