# Setup refuses a conductor whose boundary has no elements in the mesh

**Date:** 2026-12-13
**Purpose:** DR-212. Christian chose a check in the code over a note in the documentation.
**Module:** `src/fem/maxwell` (`MaxwellFactory`), `tests/fem`
**AIs involved:** Claude Opus 5.5 (plan, implementation, gates). Codex `gpt-6.3-astra`/high and Grok `grok-4.7`/high on the plan and
on the code.
**Status:** COMPLETE.
**Verification:** `make check` in a sandbox under `/tmp` on 97e36ef plus this change (Blaze, release, all optional suites on): 19 of 19 suites
pass. Old and new binary on three real Gmsh meshes, table below. Serial only.
**Exchange:** `review_conductor_boundary`

## Summary

The edges of a conductor are tied to `phi` by a loop over sidesets. A facet that is in no sideset stays untied, and the run
converges. Christian's first view was that this cannot happen, because Gmsh always writes the sidesets. That holds without Physical
groups. With Physical groups for the blocks only, Gmsh 4.15.2 writes no boundary elements.

Copper square in air, 100 A sine, third step:

| mesh | old binary, U in V/m | new binary |
|---|---|---|
| no Physical groups | 0.190777 | 0.190777 |
| Physical groups for both blocks | 0.007066, no message | stops, 8 facets |
| the same with `Mesh.SaveAll = 1` | 0.190777 | 0.190777 |

In the 3D `helix` deck the same omission already failed before, since the points and terminals are gone too ( "Key 2 not found
in map" ). The silent case needs a deck that names no point and no sideset.

## What landed

`refuse_uncoupled_conductor_facets` marks both sides of each facet in an `InterfaceCondAir`, `InterfaceCondFerro` or `ThinShell`
sideset, one bit per element and local facet, and then looks for unmarked conductor facets with a phi element across. It runs in
`create_cuts` before the cuts, while both sides still share nodes. No cut file changed.

## What the juries changed

- Two test files used a copper strip without boundary lines, so their tests ran on an uncoupled conductor. Both meshes have the
  lines now, and the tests pass unchanged ( Codex ).
- Clear the node flags first: the Gmsh reader leaves every node flagged ( all three ).
- Compare facets, not corner sets ( both ). Refuse an interface facet with one element only, which the coupling loop would
  dereference ( Codex ). Keep the total apart from the cause of the first facet ( both ).
- A deck gate with bulk conductors, since the CORC decks have none ( both ).

## Residual

A reused `.bfm` skips the check, and its checksum does not include boundary elements, so a repaired mesh beside an old `.bfm`
stays uncoupled. The input reference says to delete the file. Making the cache notice would invalidate every existing `.bfm`.

## Other results of the day

Rim air value probe for the cohomology campaign, setup only, not committed: on 4110 rim edges of four shipped decks all air
elements give the edge the same cut content. The campaign keeps the data and the patch.
