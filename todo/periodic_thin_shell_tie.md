# Periodic decks: tie the inner levels of a thin shell over the period ( DR-214 )

**Date:** 2026-12-13
**Purpose:** On a periodic deck with thin shells, no node and no edge of a tape's inner levels or
of its buffer is tied between the two period planes. This file records what is broken, what a
correct tie has to satisfy, how it is made, and the gate.
**Module:** `src/mesh` ( periodicity ), `src/fem/kernel` ( thin-shell factory ), `src/fem/maxwell`
( factory ), `src/homology` ( cut factory, open part )
**AIs involved:** Claude ( reading, probes read ), Codex and Grok ( two blind re-derivations of
the cause from the source, 2026-12-13 )
**Status:** THE TIE IS COMMITTED ( 2026-12-21, steps R1 to R9 ). DR-214 stays open for R10 to R13: Christian
ruled on 2026-12-21 that a register row closes only when it is resolved, so the leftovers stay here and get no
rows of their own. The contract is one free pair per connected buffer cap, which is one per end of a tape on
the period plane ( Christian, 2026-12-21 ). Four jury rounds are reconciled; none found a way to admit free
layers through a file the factory wrote. Gates on a copy of the tree in `/tmp/dr214_landing` ( R9 ); `make check`
in the shared build trees has not run.

> **Scope guards**
> - The cohomology core is not involved. `CutFactory::run` is in an open file and stays unchanged.
> - No change to the cut pipeline, to the DOF manager or to a kernel. The tie is made of node and
>   edge sources, as for air nodes and conductor edges.

---

## 1. Current behaviour

Order of calls on a fresh periodic mesh with thin shells ( rank 0 ), read three times
independently with the same result ( confidence high ):

| # | Where ( token ) | What happens |
|---|---|---|
| 1 | `CutFactory::run`, `create_periodicity`, `backup_node_pairs` | The surface nodes of the two planes are paired and the pairs are saved |
| 2 | `CutFactory::run`, last `unfinalize` → `Mesh::unfinalize` → `Periodicity::reset_nodes` | For every listed node the partner pointer is cleared; both lists are emptied. The saved pairs stay |
| 3 | `MaxwellFactory::create_thinshells`, `flag_periodic_nodes` | Walks `master_nodes()` and `slave_nodes()`, which are empty: flags 4 and 5 are set on no node |
| 4 | `ThinShellFactory::create_nodes_on_layers`, test `is_periodic()` | A new layer node is paired, and its pair saved ( `add_node_pair_to_backup` ), only if its surface node has a partner. None has |
| 5 | `ThinShellFactory::flag_layer_nodes`, `create_periodic_sideset` | Copies flags 4 and 5 to the layer nodes and builds wrapper facets from them. No flags, no facets: the function returns null |
| 6 | `MaxwellFactory::create_magnetic_kernel`, `Periodicity::update` → `restore_node_pairs` | Restores the saved pairs. The layer nodes were never saved |

Two mechanisms are broken, and they are separate: the **partner pointers** ( step 4, the layer
node pairs ) and the **flags** ( step 5, the wrapper facets through which edges are matched ).
Restoring one does not restore the other.

What is tied anyway: the two outermost levels of a tape. Their edges hang on the air or on the
conductor next to the tape ( `MaxwellFactory::hang_thinshell_edges_on_nodes_bottom` and its three
siblings ), and that neighbour is periodic. Not tied: every inner level, and both faces of a
buffer, whose edges hang on the buffer's own potential nodes ( `ThinShellFactory::create_buffers` ).

Evidence from files:

| Source | Finding |
|---|---|
| Probe at setup, `tapestack3d` and `corc_twolayer` | Lists 0 / 0 when the shells are built; of 9784 and 21720 tape surface nodes, 0 have a partner; every tape and buffer block has 0 periodic nodes and 0 periodic cap edges; air and bulk conductors are tied |
| Saved mesh ( `.bfm` ) of `tapestack3d`, `tape_with_contact_and_defect` and `corc_twolayer` | `periodic/nodes` and `periodic/edges` contain no cap node and no cap edge of any tape level ( 288, 36 and 228 cap edges per level, both planes together ). The outer levels and the levels at the buffer are listed as hanging, the others are free unknowns |
| `corc_twolayer`, one saved step | The buffer's period jump is uniform to 10⁻⁵ of its value without a tie ( the solve finds it ); the current direction at the cap level differs by about 1 % from mid-period |
| `tape_with_contact_and_defect`, three checkpoints | The two caps differ by at most 0.003 A on any level. This says nothing about the defect: the deck is mirror-symmetric about mid-period, and a symmetric solution has equal caps without a tie |

**Bottom line:** the tie is not made because the cut factory's last `unfinalize` clears what the
thin-shell factory reads, and the later restore knows only the pairs saved before the shells
existed.

## 2. History ( bounded )

- Before `71fd3810` ( 2026-06-05 ): `Mesh::unfinalize` did not reset periodic nodes; the shell
  factory gave partners and flags 1 and 2 to layer nodes; `collect_nodes_from_flags_12` collected
  them after the shells. A path that paired layer nodes existed.
- `71fd3810`: `collect_nodes_from_flags_12` is removed from the source, the reset enters
  `unfinalize`, `flag_periodic_nodes` appears.
- `6d30b862` ( 2026-06-11 ): `add_node_pair_to_backup` enters the shell factory.

Not established: that a solve before 2026-06-05 imposed the tie correctly. The search stops here.
`src/mesh/doc/thin_shell_geometry_and_periodicity.md` describes the tie as working.

## 3. What a correct tie has to satisfy ( to be decided, O1 )

1. Every edge of an inner level on the slave plane has the value of its partner on the master
   plane, with the orientation of the pair accounted for.
2. A buffer keeps its period jump. The current in the conductors next to a buffer is periodic if
   grad phi is, so phi( slave ) - phi( master ) is one constant on each **connected cap** of a
   buffer; its value is the current through the period plane on one side of the buffer, which the
   solve determines. Slave = master forces it to zero, which is right only where symmetry makes it
   zero ( measured, section 5 ).
3. The two outermost levels stay as they are ( tied through the neighbour ); a second, direct tie
   must not over-constrain them.
4. The result is the same on a fresh mesh and on a reloaded enriched mesh ( `.bfm` ):
   `create_thinshells` returns early when shells exist, and `node_pairs_restored()` skips the
   update. The saved mesh must carry the layer pairs.
5. A twisted period ( `corc_garber_effect` ) maps a layer level to the same level.

## 4. Obstacles found by reading

| # | Obstacle | Where | Confidence |
|---|---|---|---|
| D1 | With flags restored, `create_periodic_sideset` builds wrapper facets on prism facets 0 to 2 without an edge container. `PeriodicityFactory` then asks the master element for the facet's edges, and `ElementTemplate< 6, 6, 6, 5, 1 >::get_edges_of_facet` implements facets 3 and 4 only and throws otherwise | `cl_ThinShellFactory.cpp` `create_periodic_sideset`; `cl_Mesh_PeriodicityFactory.cpp` "bulk conductor caps"; `cl_Element_PENTA6TS.hpp` | source high; that the call is reached, medium |
| D2 | `PeriodicityFactory::select_sidesets` accepts sidesets by their position on the plane. A straight tape has its thickness in the plane, a helical one may not: the two geometries can behave differently | `cl_Mesh_PeriodicityFactory.cpp` `select_sidesets` | medium |
| D3 | The reset of step 2 is right for what it was written for; removing it changes every periodic deck. Restoring the lists after it, or saving and restoring flags with the pairs, are the two candidate places | `Periodicity::reset_nodes`, `CutFactory::run` | — |
| D4 | No test builds a periodic thin-shell mesh through the factories. `tests/homology/test_CohomologyPeriodic.cpp` wires periodicity by hand | — | high |

## 5. Measurement: slave = master against one free pair

Release/Blaze, one rank, base `b2ef022`. `tapestack3d` to 50 ms; `corc_twolayer` with one turn to
0.2 s at 4.2 A per tape; last saved step.

| | untied ( before ) | slave = master on every node | one free pair per buffer |
|---|---|---|---|
| `tapestack3d`, `dotQ` | 5.2522e-18 W | same to 1e-5 | same to 1e-5 |
| CORC, `dotQ` | 1.3609e-12 W | 1.3696e-2 W | 1.3609e-12 W |
| CORC, `U_1` | 1.5123e-6 V | 1.0853e-3 V | 1.5123e-6 V |
| CORC, buffer jump, outer cable layer | -25.195 A | 0 | -25.195 A |
| CORC, largest cap mismatch of a level | 4.1e-6 A | 0 | 0 |

Slave = master is therefore refused on a helical tape: the 25.2 A ( 6 tapes x 4.2 A ) that the jump
balanced flow through the metal layers instead.

## 6. Steps

- [x] **R1** Contract of section 3, item 2: one free pair per buffer ( Christian, 2026-12-17 ), refined to one per
  connected cap, which is the same for a tape that crosses the planes once. A cap is the end of a tape's layer on
  a period plane: the nodes of the buffer on the master plane that hang together through buffer elements. Two
  tapes give two caps, also in one `thinshell` section. Final ( Christian, 2026-12-21 ).
- [x] **R2** `MaxwellFactory::create_thinshells` calls the new `Periodicity::link_node_pairs()` before
  `flag_periodic_nodes()`. It refills the lists and the partner pointers from the saved pairs and
  keeps the backup, to which the shell factory adds the layer pairs. `restore_node_pairs()` uses it.
- [x] **R3** `Periodicity::set_entity_dependencies`: on each connected buffer cap the first pair
  ( A0, B0 ) stays free; every other slave B has the sources A ( +1 ), B0 ( +1 ), A0 ( -1 ). The caps
  come from a union-find over the buffer elements' master nodes ( `collect_buffer_caps` ). All other
  nodes keep the rule of the air nodes.
- [x] **R4** Edges. The wrapper facets of `create_periodic_sideset` need the facet type of the prism
  ( `element_type_of_facet` ) and its lateral edges ( `get_edges_of_facet` facets 0 to 2: two edges,
  none through the thickness ). `PeriodicityFactory::append_thin_shell_facets` pairs the wrapper
  facets by the partners of their corner nodes; `select_sidesets` skips these sidesets, because the
  extruded nodes of a tilted tape are off the plane.
- [x] **R5** `create_nodes_on_layers` refuses a surface partner that is not in the same shell. Two causes, two
  messages: the partner is on the other face ( the stack is upside down on one plane; a negative
  sideset ID corrects it ), or it belongs to another `thinshell` section ( name both tapes in one ).
- [x] **R5a** Files from before the tie ( jury ). A `.bfm` without the config line `periodic.thinshell = tied` is
  rebuilt when it is a cache and refused when the deck names it. A `memdump.hdf5` without the mark
  `periodic_thinshell` is refused: the tie turns slave edges, so the saved edge history has the
  wrong sign there ( twisted box, `dotQ` 9.24e-5 W instead of 4.20e-5 W after the restart ).
- [x] **R5b** Round 2 of the jury. A `.bfm` that brings its own period was admitted by a deck without a
  `periodic` block: the line is now required of the loaded mesh ( thin shells, period from the file or the deck ),
  not of the deck text. The "upside down" message names all sideset IDs of the tape. One gauge pin per buffer is
  asserted, which pins the second `link_node_pairs()`; the dump test loads a real dump.
- [x] **R5c** Round 3 of the jury, on R5b only: no admission path found. The line is read from the loaded mesh
  ( not from the file a second time ), the mesh is owned until it is admitted, the admitted file is set up and
  its ties and a dump round trip are tested, the two-tape case also runs on the reloaded mesh.
- [x] **R6** Tests: `tests/fem/test_PeriodicThinShell.cpp` ( factory: straight, twisted, opposite edges, stale files,
  two tapes that swap places; fresh and reloaded ); `tests/mesh/test_Periodicity.cpp` ( a buffer with two caps ).
- [x] **R7** Gates. Mutations ( no first relink, no second relink, slave = master, no edge flip ) caught.
  On the last sources: `check-fast` release/Blaze 8 of 8; mesh and fem tests debug/Armadillo. 1, 2 and 4 ranks on
  the twisted box; the other periodic decks. `tapestack3d` and the one-turn CORC to the end, CORC also on two
  ranks, with the build before R5b: `dotQ` and `U_1` within 1e-5 of the old code, all cap nodes and edges tied.
- [x] **R8** `src/mesh/doc/thin_shell_geometry_and_periodicity.md` §5 and §6, `doc/input_file_reference.md` and
  `doc/input_schema.yaml` ( restart, cache stamp, periodic block ), swept by Codex. Register, devlog
  `dl20261221_periodic_thin_shell_tie`, commit.
- [x] **R9** Landing, 2026-12-21. The workspace of R7 was gone, so everything was built again from the devel
  tree. Round 4 of the jury on the fixes after round 3 ( Codex `gpt-6.3-astra`/xhigh, Grok `grok-4.7`/high ): no
  admission path; Grok's three findings that the fixtures name no period plane are refuted ( the ids are gmsh
  point tags, and the cases ran ); four test weaknesses fixed on Christian's word ( the refusal of an old dump is
  pinned on its own text, the dump of the admitted file must exist, the two-tape case must reuse the saved
  mesh, `#ifdef BELFEM_HDF5` ). `.gitignore` admits `tests/meshes/*.msh`; without it the two fixtures would not
  have been committed. Gates: `make check-fast` 8 of 8 in release/Blaze and debug/Armadillo, `PeriodicThinShell.*`
  5 of 5 in both, 3 to 6 s per case. `corc_twolayer` as shipped to its first save ( 0.1 s, 2.2 A per tape, one
  rank ) against the solver of `53fece1` on the same mesh:

  | | without the tie | with the tie |
  |---|---|---|
  | thin shell facets tied | none | 798 |
  | periodic edges tied | 11633 | 12545 ( 912 more: 6 tapes, 19 cap edges, 8 levels ) |
  | buffer caps with a free pair | - | 6 |
  | largest cap mismatch of an inner level | 2.25e-6 A ( the level the film shares with the buffer ) | 0 |
  | buffer jump, outer / inner cable layer | -26.395 A / +0.005 A | -26.395 A / +0.005 A |
  | U_1 to U_6 | 3.0254e-6 V, 3.0063e-6 V | equal to 2e-8 |

  The jump is what Ampere's law asks next to an outer tape: 12 tape currents of 2.2 A less the 0.005 A of the
  core. It is found by the solve in both runs. The same deck on two ranks with the tie: the same counts, mismatch
  0, the same jump, U_1 to U_6 equal to the one-rank run to 3e-8.
- [ ] **R10** The temperature is not tied over the period ( was O4 ). `MaxwellFactory::create_postprocessors`
  keeps a node's sources only where they lie in air, buffer or ferro blocks, and it runs before the thermal
  kernel exists. Read in the source; in jury round 1 a probe counted 0 condensed temperature dofs in three
  coupled runs ( workspace gone, not repeated ). The stripping is also what keeps the buffer's free jump out of
  the temperature, and the test of this plan asserts that a buffer's slave node is not hanging when the thermal
  kernel reads it, so a temperature tie has to be made of its own sources. Periodic and thermal among the shipped
  decks: `tapestack3d`, `tapestack3d_quench`, `tape_with_contact_and_defect`. First step: repeat the probe on
  `tapestack3d` and compare the temperature on the two planes pair by pair.
  Read on 2026-12-21 ( source only ): `ThermalFactory` has no periodic and no hanging-node handling of its own
  ( no hit for `periodic`, `hanging` or `source` in `cl_ThermalFactory.cpp` ); its blocks are Conductor, ThinShell,
  Ferro and Buffer ( `block_is_supported` ), and the thermal field takes whatever node sources the mesh has when
  `create_thermal_kernel` runs, after the magnetic kernel. Two things follow, neither shown on a run. The node
  sources are one set for both fields, and on a buffer node they cannot serve both: phi needs the three sources
  of the free jump, the temperature needs slave = master. And on a deck with a bulk conductor the slave nodes on
  the conductor's surface are air nodes too, so they may keep their air sources and tie the temperature on the
  surface only; the probe has to look at such a deck ( `helix` with a thermal section ) as well. Design question
  for Christian before a plan: sources written for the thermal field after the magnetic dofs exist, or
  constraints per field in the dof manager.
- [ ] **R11** A dump does not record the mesh configuration ( was O5 ). Exchanging `source` and `target` of the
  period, or any other change that turns edges, between a run and its restart is not seen; bulk conductors
  included. Remedy to be planned: the configuration tag in the dump, checked at the load.
- [ ] **R12** A mesh saved again after `create_magnetic_kernel` keeps the line `periodic.thinshell = tied` and
  loses the buffer's node sources, which `create_postprocessors` filtered ( jury rounds 3 and 4, Codex; not run ).
  No caller in `src/` saves a `.bfm` after setup. To be shown on a test first.
- [ ] **R13** A shell with a corner on the axis of a rotational period is refused by `append_thin_shell_facets`
  ( was O6; by source, no fixture ). Show it on a fixture, then lift it or name it in the guide.

## 7. Open questions

- **O1** Contract for a buffer. **RESOLVED 2026-12-21 ( Christian ):** no added unknown and no cut; one pair per
  connected cap stays free. Slave = master was tried first and refused by section 5.
- **O2** Priority. **RESOLVED 2026-12-16 → P2 (Christian).** Its effect on the loss and the voltages per
  turn is below the mesh noise ( debt register, DR-214 ).
- **O3** A tape that continues in another tape over the period ( a period shorter than its pitch ).
  **RESOLVED by measurement:** it is tied if both tapes are in one `thinshell` section and their faces match
  ( box with two tapes and half a turn: 24 of 24 cap nodes and 16 of 16 cap edges per layer block ).
  Two sections for such tapes stay refused; the old code ran them without a tie.
- **O4**, **O5**, **O6** are steps R10, R11 and R13 now.
- **O7** Declined ( Christian, 2026-12-21 ): moving the check of a dump's mark ahead of `load_meta` in
  `Controller::load_memdump`. The refusal aborts in production; the order matters only where the error is
  caught.
- **O8** Not part of this plan: a `BELFEM_ERROR` thrown in the constructor of `MaxwellFactory` leaves
  `mInputFile` and the materials without an owner, because the destructor does not run ( jury round 4, both;
  true of every error in that constructor, test builds only ).

## 8. Threads and records

- Debt register row DR-214.
- The probes, readers and reports are in the review campaign's own repository ( not part of
  BELFEM ): the runs report, the report on the saved unknowns, and the plan-jury threads of
  2026-12-13.
