# A restart file knows the discretization it was written on

**Date:** 2026-12-26 ( begun 2026-12-25 )
**Purpose:** Leftovers ( 2 ) and ( 3 ) of DR-214: a restart on another numbering of the same mesh is refused; a mesh cannot
be saved after the setup has removed its node sources.
**Module:** `src/mesh` ( `cl_Mesh` ), `tests/fem`, `doc/input_file_reference.md`, `doc/input_schema.yaml`
**AIs involved:** Claude Opus 5.6 ( plan, code, tests, runs ). Plan jury and code jury, blind: Fable ( Claude agent ), Codex
`gpt-6.3-astra`/high, Grok `grok-4.7`/high. Check of the fixes: `gpt-6.3-astra`/high. Language sweep: `gpt-6-luna`/medium.
**Status:** Done. DR-214 stays open for the effect of the temperature tie with its two missing refusal tests, and for the
shell corner on a rotation axis.
**Verification:** Sandbox `/tmp/belfem_coating`, release/Blaze and debug/Armadillo: `ctest` 19 of 19 in both; twelve deliberate
breaks each failed the intended assertion. After that only two tests, one comment and one sentence changed, and
`PeriodicThinShell.*` 9, `SideCoating.*` 9 and `BufferRim.*` 18 passed in both. Restarts of a wire on 1 and 2 ranks and
across the two builds, both ways, accepted; final values equal to about 13 digits in the first column of
`iv_results.csv`.
**Exchange:** `tmp/ai_exchange/review_dump_discretization*.md`. Plan: `todo/periodic_thin_shell_tie.md`, section 6b.

## Summary

`Mesh::checksum()` is computed on the base mesh, before cuts, layers and ties, and kept. A dump was matched to the mesh by
it and by the counts of edges and faces. The register said that exchanging `source` and `target` of the period is not
seen. Measured: it was refused on all six decks tried, and so were exchanged terminals, a reversed tape side and another
cut algorithm, but each time because a count or the length of `phi` happened to differ. On the wire the edge count agrees
while all 263 edge ids name other edges. No deck with equal counts was found.

A dump now carries `discretization`, an FNV-1a hash over nodes, edges, faces, elements, facets, abstract nodes and period
pairs in the order of the containers, and `layer_thicknesses`. `load_meta` refuses another value of either. Leftover
( 3 ) was closed in the code by dbe32e2; it has a test on the periodic tape now.

## Rulings ( Christian )

- Another layer thickness is refused. 20 to 30 um was accepted before, and the restart brought back the old element volumes
  ( 3.46e-10 for 4.27e-10 m3 ), which the postprocessor uses as weights.
- A dump without the two entries is accepted with a line in the log.

## What the tests and the juries found

- **The first version refused a valid restart.** Facets were hashed by their nodes. On the `GeometryOnly` sheet of a tape a
  fresh mesh and the saved one list nodes of different sides ( 17 of 491 facets on the periodic tape; the same kind of
  sheet on eight of nine further decks ), with equal master, slave and face index. Facets are hashed by their elements
  now. Fable had asked for exactly this test, the dump of the fresh mesh on the saved one, in the plan round.
- **The widths of coated walls were left out** ( Fable, Codex ). Grok held that the checksum sees them; a run accepted 20 to
  40 um. They are in the list now.
- **A dump with the tag and without the thicknesses skipped the comparison** ( Codex ). Refused now.

## Afterwards, on 4 ranks

The commit reported restarts on 1 and 2 ranks only. Christian's rule of the same day: a parallel test counts from four ranks
on. Run after the commit, release build, wire and periodic tape with a buffer: 1 to 4, 4 to 1, 4 to 4 and 1 to 1, all resumed,
none refused; currents after 4 ms equal to 13 digits.

## Open

- Second-order meshes: a second-order wire stops in the setup with an index error in the debug build, before any code of
  this change. So the faces in the tag are untested. By source ( Fable, Codex ), faces of second-order shells would be
  rebuilt from the air element after a load and the tag would differ; such shells are not supported today.
- The histories of the circuit are stored by the order of its components; exchanging two of one kind is not seen ( Codex, by
  source, not run ). Recorded as O12 in the plan.

## Files Updated

`src/mesh/cl_Mesh.hpp/.cpp`, `tests/fem/test_PeriodicThinShell.cpp`, `test_SideCoating.cpp`, `test_BufferRim.cpp`,
`doc/input_file_reference.md`, `doc/input_schema.yaml`, `todo/periodic_thin_shell_tie.md`, `todo/debt_register.md`,
`todo/README.md`, `devlog/campaigns/release_1.0.md`
