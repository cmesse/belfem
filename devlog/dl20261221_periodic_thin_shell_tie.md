# The layers of a thin shell are tied over the period; DR-214 stays open for its leftovers

**Date:** 2026-12-21
**Purpose:** Land the fix of DR-214 that had been waiting uncommitted in the devel tree since 2026-12-18: on a periodic deck no
inner level of a thin shell and no buffer was tied between the two period planes. Rebuild the gates, which had been run in a
workspace that no longer exists, and have the fixes made after jury round 3 read by the auditors.
**Module:** `src/mesh` ( `cl_Mesh_Periodicity`, `cl_Mesh_PeriodicityFactory`, `cl_Element_PENTA6TS.hpp`, `meshtools.cpp` ),
`src/fem/kernel` ( `cl_ThinShellFactory.cpp`, `cl_FEM_Controller.cpp` ), `src/fem/maxwell` ( `cl_MaxwellFactory.cpp`,
`fn_mesh_config_tag.hpp` ), `tests/fem/test_PeriodicThinShell.cpp`, `tests/mesh/test_Periodicity.cpp`, input contract, register.
**AIs involved:** Claude Fable 5.2 ( this session: landing, round 4, gates ); the fix and rounds 1 to 3 are the work of the session
of 2026-12-17/18. Code jury, four rounds: Codex `gpt-6.3-astra`/high ( round 1 ) and /xhigh ( rounds 2 to 4 ), Grok `grok-4.7`/high
( all four ). Language sweep of the guide and the input reference on 2026-12-17: Codex `gpt-6.1-terra`/medium.
**Status:** The tie is committed. DR-214 stays open for four leftovers ( plan steps R10 to R13 ).
**Verification:** end-to-end and focused regression on a copy of the working tree in `/tmp/dr214_landing` ( volatile ), sources
identical to the tree by `diff -rq` of `src`, `tests`, `config`: `make check-fast` 8 of 8 in release/Blaze and in debug/Armadillo;
`test_fem --gtest_filter='PeriodicThinShell*'` 5 of 5 in both, none skipped; `corc_twolayer` as shipped to 0.1 s on one rank against
the solver built from `53fece1` on the same mesh, and on two ranks. Not run: `make check` in the shared build trees.
**Literature References:** none needed for the landing. The buffer's jump is Ampere's law on a loop next to the tape; the
formulation of the buffer is that of Messe et al. 2023.
**Exchange:** `review_periodic_shell_tie` ( four rounds with their reconciliation tables ), `sweep_periodic_shell_tie_docs`.

## What was wrong

`CutFactory::run` pairs the surface nodes of the two period planes, saves the pairs, and then unfinalizes the mesh, which clears
the partner pointer of every listed node and empties both lists ( `Periodicity::reset_nodes` ). The thin shells are made after
that. `ThinShellFactory::flag_periodic_nodes` walked the empty lists, `create_nodes_on_layers` pairs a layer node only if its
surface node has a partner, and `create_periodic_sideset` builds the wrapper facets, through which edges are matched, from flags
that were never set. So every inner level of a tape and both faces of its buffer ended freely at the two planes. The two
outermost levels were tied all the same, through the air or the conductor they hang on.

## What the source does now

- `Periodicity::link_node_pairs()` refills the lists and the partners from the saved pairs and keeps the backup.
  `MaxwellFactory::create_thinshells` calls it before `flag_periodic_nodes()`, and a second time before the mesh is unfinalized
  for the autopins: `unfinalize` clears the partners of listed nodes only, and `find_autopins` must see none, because a free jump
  does not join two phi components.
- Edges: `create_periodic_sideset` makes wrapper facets on the lateral facets of the shell prisms. `PENTA6TS` returns two edges
  for facets 0 to 2 ( none through the thickness ), `element_type_of_facet` knows the type, and
  `PeriodicityFactory::append_thin_shell_facets` pairs the wrapper facets by the partners of their corner nodes.
  `select_sidesets` skips these sidesets, because the extruded nodes of a tilted tape are off the plane.
- Buffer: `Periodicity::set_entity_dependencies` leaves one node pair ( A0, B0 ) free on each connected cap of a buffer and
  gives every other slave B the sources A ( +1 ), B0 ( +1 ), A0 ( −1 ). A cap is the end of a tape's buffer on the period plane:
  the buffer nodes on the master plane that hang together through buffer elements ( `collect_buffer_caps`, a union-find ). Two
  tapes give two caps. Slave = master was tried first and refused by a measurement: on a one-turn CORC it sets the jump of
  −25.195 A to zero and `dotQ` goes from 1.3609e-12 W to 1.3696e-2 W. Contract final, Christian, 2026-12-21.
- `create_nodes_on_layers` refuses a surface partner that is not in the same shell, with two messages: the stack is upside down
  on one plane ( change the sign of all sideset IDs of the tape at one of the two nodes ), or the tape continues in another
  `thinshell` section ( name both in one ).
- Files from before the tie. The mesh configuration text gets the line `periodic.thinshell = tied` for a deck with a `layers`
  section and a `periodic` block. A cache without it is rebuilt. A `.bfm` that a deck names is refused if the loaded mesh has thin
  shells, a period from the file or from the deck, and no such line; the line is read from the loaded mesh and the mesh has an
  owner until it is admitted. A `memdump.hdf5` without `periodic_thinshell` in its meta group is refused: the tie turns slave
  edges, so the saved edge history has the wrong sign there ( twisted box, `dotQ` 9.24e-5 W instead of 4.20e-5 W after a restart ).

## The juries

Rounds 1 to 3 ( 2026-12-17 ) are in the exchange with their tables. What they changed: round 1 found that a `.bfm` and a dump
from before the change would be reused ( both shown by a reproducer, both fixed with the marks above ), that the layer partners
merged gauge components ( fixed with the second relink ), and that a facet with a known key replaced another ( refused now ).
Round 2 found that a `.bfm` which brings its own period was admitted by a deck without a `periodic` block ( the assertion failed
before the fix ), that the "upside down" message named one sideset ID where the tape has several, and that no test pinned the
second relink ( shown by a mutation; one gauge pin per buffer is asserted now, and the mutation fails the two-tape case with 1
pin instead of 2 ). Round 3 found the marker read from the file a second time and a mesh without an owner when the refusal
throws; both fixed, and those fixes were the subject of round 4.

Refuted in rounds 1 to 3, each by a probe or a run: a coated tape leaves outer cap edges untied; ghost twins are tied once;
a twist leaves extruded nodes on the plane; `check_ties` fails on the hanging buffer slave; a tape one element wide hides an
upside-down stack.

Round 4 ( today, the fixes after round 3 and the test file ). Both confirm that the marker is read from the loaded mesh and
that the mesh is owned until admitted. Neither names a file written by the factory that gets through with free layers.

| finding | raised by | verdict | evidence |
|---|---|---|---|
| The one-tape fixture's `target : 9, 10, 28` is not on the slave plane, so four cases throw in the constructor | Grok | REFUTED. The ids are vertices, gmsh point tags read through `Mesh::vertex`, not node ids; tag 28 is node 15 at ( 4, 3, 4 ). The cases ran | regression |
| The two-tape targets 563, 567, 106 are not nodes on z = 6 | Grok | REFUTED, the same misreading: the tags are nodes 123, 124, 43, all at z = 6 | regression |
| Exchanging node ids 1 and 38 moves the deck's source vertex | Grok | REFUTED: `box_mesh` maps the node ids of the point elements too | regression |
| A refusal in the constructor of `MaxwellFactory` leaks `mInputFile` and the materials where errors throw | both | CONFIRMED by source. True of every error in that constructor, older than the change, test builds only. Not changed | source |
| `load_memdump` reads the mesh meta data before it refuses a dump without the mark | both | CONFIRMED. Declined by Christian: the refusal aborts in production | source |
| The refusal of an old dump is pinned on "cannot be resumed", which the missing-BDF message shares | Codex | CONFIRMED, fixed: "without the periodic ties" | regression |
| `load_memdump( "bare.hdf5" )` passes if the file is absent | Codex | CONFIRMED, fixed: the file must exist | regression |
| The two-tape case does not show that its second setup read the saved mesh | Codex, own | CONFIRMED, fixed: `box.bfm` must not be rewritten | regression |
| Direct HDF5 calls without `#ifdef BELFEM_HDF5` | Codex | CONFIRMED, fixed as in `tests/mesh/test_BfmFile.cpp` | compile |
| A fixed copper-copper edge unknown would pass `check_ties` | Codex | CONFIRMED as a hole; no code path does that. Not changed | source |
| A mesh saved again after setup keeps the line and loses the buffer sources | Codex ( round 3 already ) | not run; no caller in `src/` saves a `.bfm` after setup. Plan step R12 | source |
| The admission is a stamp, not a check of the pairs | both ( round 3 already ) | CONFIRMED, by design: a hand-made file with the line passes | source |
| The fixtures are not in git | Codex, own | CONFIRMED: `*.msh` is ignored outside `more/gmsh/`. `.gitignore` admits `tests/meshes/*.msh` now | `git status` |

The four test fixes were applied on Christian's word after the round and have been read by no auditor; they are in the test
file only, and both configurations were rebuilt and rerun with them.

## Gates

The workspace in which the fix had been built and tested ( `/tmp/dr214_fix` ) was gone, and with it every object built from
these sources. Everything below was built today from a copy of the working tree.

| gate | result |
|---|---|
| `make check-fast`, release/Blaze | 8 of 8; `fem` 129 to 159 s |
| `make check-fast`, debug/Armadillo | 8 of 8; `fem` 210 to 277 s |
| `PeriodicThinShell.*`, both configurations | 5 of 5, none skipped, 2.4 to 5.9 s per case |
| `test_mesh --gtest_filter='*eriodic*'`, debug/Armadillo | 12 of 12 |
| `corc_twolayer` as shipped, to its first save at 0.1 s ( 2.2 A per tape ), one and two ranks, release/Blaze | see below |

`corc_twolayer`, the solver of `53fece1` against the working tree, same `corc.msh` ( 85238 nodes ):

| | without the tie | with the tie |
|---|---|---|
| thin shell facets tied | none | 798 |
| periodic edges tied | 11633 | 12545 ( 912 more: 6 tapes, 19 cap edges, 8 levels ) |
| buffer caps with a free pair | - | 6 |
| largest cap mismatch of an inner level | 2.25e-6 A, on the level the film shares with the buffer; 2.3e-5 to 1.3e-4 of the range per tape | 0 on all six levels |
| buffer jump, outer / inner cable layer | −26.395 A / +0.005 A on all 120 cap nodes | the same |
| U_1 to U_6 | 3.025449e-6 to 3.006327e-6 V | equal to 2e-8 |
| U_7 ( the core, 0.005 A ) | −1.1493e-11 V | −1.1529e-11 V |

The jump is what Ampere's law asks next to a tape of the outer layer: twelve tape currents of 2.2 A less the 0.005 A of the
core. The solve finds it in both runs; the tie does not impose it. The old mismatch reproduces the 2.3 µA measured on
2026-12-13. Readers: `controls/period_caps_per_tape.py` and `controls/corc_twolayer_buffer_jump.py` of the review campaign's
repository.

Two ranks, same deck and mesh, with the tie: 798 facets tied and 6 caps as on one rank, cap mismatch 0 on all six levels, buffer
jump −26.395 A and +0.005 A, U_1 to U_6 equal to the one-rank run to 3e-8, U_7 −1.1563e-11 V.

What these gates do not cover: `make check` in the shared build trees; the Tier 2 MPI suites; a state with current passing
between layers at a period plane ( the mismatch was 5.5e-3 A at 2.2 s of this deck without the tie ); a rotational period.

## Why the row stays open

Christian ruled today that a register row closes only when it is resolved, and that work is not deferred by filing new rows.
The rule is now in the register's manual. The four leftovers of this subject therefore stay in DR-214 and in the plan:

1. **R10, the temperature is not tied over the period.** `MaxwellFactory::create_postprocessors` keeps a node's sources only
   where they lie in air, buffer or ferro blocks, before the thermal kernel exists. Round 1 counted 0 condensed temperature dofs
   in three coupled runs ( not repeated today ). The same stripping keeps the buffer's free jump out of the temperature, so a
   temperature tie needs sources of its own. Three shipped decks are periodic and thermal, all with straight tapes.
2. **R11, a dump does not record the mesh configuration.** Exchanging `source` and `target` of the period between a run and its
   restart turns other edges and is not seen; bulk conductors included.
3. **R12, a mesh saved again after setup** keeps the line and loses the buffer's node sources. API only.
4. **R13, a shell corner on the axis of a rotational period** is refused; by source, no fixture.

A documented limit, not a leftover: a buffer whose nodes all lie on the two planes ( a tape one element long ) has no node for
its gauge pin and is refused with a message ( guide, "Not covered" ).

## Other things this session did

- Two commits of finished work that was waiting in the tree: `908e846` ( `tapestack3d_quench` at 1e-11, `tape_quench_usermat`
  at 1e-9, addendum 2 of `dl20261216_example_deck_tolerances` ) and `53fece1` ( rows DR-223 and DR-224, `rutherford` at 3 mm ).
- The stamp of my round-4 pre-registration in the exchange ( "10:40" ) was an estimate; `date` gave 10:04.
- A second session filed DR-225 in the register's working tree while this one ran. Its row and the count are not in this commit.

## Files Updated

- `src/mesh/cl_Mesh_Periodicity.{hpp,cpp}`, `src/mesh/cl_Mesh_PeriodicityFactory.{hpp,cpp}`, `src/mesh/cl_Element_PENTA6TS.hpp`,
  `src/mesh/meshtools.cpp`
- `src/fem/kernel/cl_ThinShellFactory.cpp`, `src/fem/kernel/cl_FEM_Controller.cpp`
- `src/fem/maxwell/cl_MaxwellFactory.cpp`, `src/fem/maxwell/fn_mesh_config_tag.hpp`
- `tests/fem/test_PeriodicThinShell.cpp` ( new ), `tests/fem/CMakeLists.txt`, `tests/mesh/test_Periodicity.cpp`,
  `tests/meshes/periodic_tape_tet4.{geo,msh}`, `tests/meshes/periodic_two_tapes_tet4.{geo,msh}` ( new ), `.gitignore`
- `src/mesh/doc/thin_shell_geometry_and_periodicity.md`, `doc/input_file_reference.md`, `doc/input_schema.yaml`
- `todo/periodic_thin_shell_tie.md`, `todo/README.md`, `todo/debt_register.md`, `devlog/campaigns/release_1.0.md`
