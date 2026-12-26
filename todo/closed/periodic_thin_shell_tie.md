# Periodic decks: tie the inner levels of a thin shell over the period ( DR-214 )

**Date:** 2026-12-13
**Purpose:** On a periodic deck with thin shells, no node and no edge of a tape's inner levels or
of its buffer is tied between the two period planes. This file records what is broken, what a
correct tie has to satisfy, how it is made, and the gate.
**Module:** `src/mesh` ( periodicity ), `src/fem/kernel` ( thin-shell factory ), `src/fem/maxwell`
( factory ), `src/homology` ( cut factory, open part )
**AIs involved:** Claude ( reading, probes read ), Codex and Grok ( two blind re-derivations of
the cause from the source, 2026-12-13 )
**Status:** THE TIE OF THE LAYERS ( R1 to R9 ) AND THE TIE OF THE TEMPERATURE ( R10b, R10c, R10f ) ARE COMMITTED
( 2026-12-21 ). R10 to R12 ARE DONE ( 2026-12-26 ). R13: a tape on the rotation axis is refused by
name, with a fixture and a line in the guide; Christian ruled on 2026-12-26 that this closes DR-214. CLOSED. He ruled on 2026-12-21 that a
register row closes only when it is resolved, so the leftovers stay here and get no rows of their own. The
contract is one free pair per connected buffer cap, which is one per end of a tape on the period plane
( Christian, 2026-12-21 ). Seven jury rounds are reconciled. Gates on a copy of the tree in `/tmp/dr214_landing`;
`make check` in the shared build trees has not run.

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
- [x] **R10** The temperature is not tied over the period ( was O4 ). `MaxwellFactory::create_postprocessors`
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
  Probe on 2026-12-21 ( a print in a sandbox copy of `ThermalFactory::create_thermal_kernel`, release/Blaze, one
  rank, stopped after setup; `tapestack3d` as shipped and `helix` with a thermal section added in the sandbox ):

  | | `helix` | `tapestack3d` |
  |---|---|---|
  | thermal unknowns | 16128 | 95863 |
  | of which with a source ( tied to anything ) | 0 | 0 |
  | thermal nodes on the slave plane | 492 | 1540 |
  | thermal nodes with a mesh source | 7982 | 3015 |
  | of which the source is a node of a thermal block | 0 | 0 |
  | thermal slave nodes whose partner is a thermal node on the master plane | 492 of 492 | 1540 of 1540 |

  So the tie is missing on a bulk conductor as well, not only on thin shells, and the reading above ( "the surface
  may be tied" ) was wrong. The thermal nodes that have a mesh source are the conductor-side twins of the
  conductor-air interface; their one source is the air node at the same place ( on the slave plane: the air node
  on the master plane, the chain being flattened ). The air node has no temperature, `create_dofwise_t_matrices_master`
  finds no unknown of the same type on the source and leaves the dof free. The node pairs are complete: every
  thermal node on the slave plane, layer nodes and interface twins included, has a partner pointer to a thermal
  node of the same kind on the master plane. A master has a pointer to its slave too, so the side is told by the
  slave list, not by `is_periodic()`.
  What it means for the three shipped decks, by argument and not by a run: all are straight, and the two with a
  defect have it at mid-length, so the problem is mirror-symmetric about the middle of the period; the periodic
  solution then has no heat flux through the period planes, which is what the free ( adiabatic ) planes give.
  A twisted periodic conductor with a thermal section has no such symmetry.
  **Decision ( Christian, 2026-12-21 ): the temperature is tied in the thermal field, from the node pairs.** The
  mesh node sources stay the magnetic field's. Declined: adiabatic planes by ruling; node sources rewritten for
  the thermal kernel. Plan in section 6a; steps R10a to R10f.

- [x] **R11** ( done 2026-12-26, section 6b ) A dump does not record the mesh configuration ( was O5 ). Exchanging `source` and `target` of the
  period, or any other change that turns edges, between a run and its restart is not seen; bulk conductors
  included. Remedy to be planned: the configuration tag in the dump, checked at the load.
- [x] **R12** ( done 2026-12-26: saving is refused ) A mesh saved again after `create_magnetic_kernel` keeps the line `periodic.thinshell = tied` and
  loses the buffer's node sources, which `create_postprocessors` filtered ( jury rounds 3 and 4, Codex; not run ).
  No caller in `src/` saves a `.bfm` after setup. To be shown on a test first.
- [x] **R13** ( done by 6c.B as a named limit ) A shell with a corner on the axis of a rotational period is refused by `append_thin_shell_facets`
  ( was O6; by source, no fixture ). Show it on a fixture, then lift it or name it in the guide.

## 6a. Plan for R10: the thermal field ties its unknowns over the period

Second version, after the plan jury of 2026-12-21 ( Codex gpt-6.3-astra/high, Grok grok-4.7/high; exchange
`review_periodic_shell_tie`, round 5 ). What the jury changed is marked ( J ).

**Defect.** On a periodic deck with a thermal section no temperature unknown is tied between the period planes
( probe above: 0 of 16128 and 0 of 95863 ). The planes are adiabatic walls instead of a period.

**Why the existing mechanism gives nothing.** `DofData::collect_hanging_dofs` ( rank 0 ) takes as candidates
the dofs whose mesh basis has sources, and `DofData::create_dofwise_t_matrices_master` gives a node dof the dofs
of the same type on the node's mesh sources. The mesh sources are written for phi, and after the magnetic field
is made `create_postprocessors` keeps a source only where the source node is in an air, buffer or ferro block
of the topology, then clears the ferro nodes ( `cl_MaxwellFactory.cpp:2753-2837` ). What is left on a thermal node
is the air twin of an interface node, which has no temperature. ( J ) A thermal node whose remaining source is a
thermal node would be tied today; by source that is a bulk buffer block, not a ferro block as first written here.

**Mechanism of the fix.** Rank 0, `src/fem/kernel/cl_FEM_DofMgr_DofData.cpp`; nothing changes in `src/mesh` or
in `MaxwellFactory`.

1. A weak form says whether it ties its node dofs by the periodic node pairs: `virtual bool
   IWG::ties_nodes_over_period() const`, `false` in the base, `true` in `IWG_MaxwellThermal`. A general rule
   ( "tie every node dof on a slave node whose sources give nothing" ) is wrong: it would tie the free pair
   ( A0, B0 ) of a buffer cap in the magnetic field and set the buffer's jump to zero. The generic heat forms
   ( `IWG_StaticHeatConduction`, `IWG_TransientHeatConduction` ) keep the base: outside `MaxwellFactory` nobody
   strips the mesh sources, and they tie through those.
2. ( J ) A new `DofData::tie_node_dofs_over_period()`, called in `collect_hanging_dofs` directly after
   `create_dofwise_t_matrices_master()` and before the list of hanging dofs is rebuilt from `is_hanging()`
   ( `:2010-2050` ). After the mesh-source pass, so that a dof it tied is seen as tied; before the rebuild, so that
   no candidate has to be marked. No node flag and no partner pointer is read: the function walks
   `Periodicity::master_nodes()` and `slave_nodes()`, which are paired by index, and looks the dofs up by id
   ( `node_dof_id`, `dof_exists` ). For a pair ( A, B ) and each dof type:
   - A is B ( a node on both planes ): nothing. The pointer differs between a fresh mesh and a cached one
     ( `cl_Mesh_PeriodicityFactory.cpp:832-840` against `.hpp:226-230` ); the lists do not.
   - neither node has the dof: nothing ( air ).
   - one has it and the other has not: `BELFEM_ERROR` naming both nodes. The two planes carry different blocks.
   - the slave's dof has sources already: it must be the master's dof alone, weight 1; anything else is an error.
   - the master's dof has sources: error ( a chain; the readers expand one level,
     `cl_FEM_DofManager.cpp:1276-1318`, `cl_FEM_DofMgr_SolverData.cpp:2516-2525` ).
   - otherwise `slave->set_source( master, 1.0 )`.
   A mesh with a periodicity and empty lists is an error too: a cache without the pair table loads without a
   word ( `cl_Mesh_BfmFile.cpp:2025-2028` ). The number of ties goes to the setup log.
3. ( J ) Worker ranks: where a worker makes a source dof it does not have, the node must be on its submesh
   ( `:2289`, today a debug assert inside `Mesh::node` ). An always-active `BELFEM_ERROR( mMesh->node_exists( id ) )`
   with the node id, so that a missing master stops the run instead of reading past a map.
   The mesh distributor puts a slave's mesh sources on its rank ( `cl_Mesh_Distributor.cpp:526-569, 902-917` ), which
   covers a slave whose magnetic source is its master. It does not cover the free pair of a buffer cap or a
   slave that took over its master's sources. **Contingency:** if the gate on 2, 3, 4 and 8 ranks hits the
   error, the distributor has to close over the periodic partners; that is a change in `src/mesh` and comes
   back to Christian as an amendment before it is written.
4. Everything after that is the existing path: the hanging dofs and their source ids go to the other ranks by
   dof id ( barriers 1 to 6 ), `DofManager` builds the element T-matrices from `Dof::source`, and `SolverData`
   recovers the value of a hanging dof after every accepted update.
5. ( J ) Old dumps. `Calculator::qold` reads the history of an element's own dof from the field
   ( `cl_FEM_Calculator.cpp:2729-2753` ), and a hanging dof's field entry is written only after an update. A dump
   written before the tie holds slave temperatures that were free, at every history level, and they would enter
   the right-hand side as saved. Decision O9 below; the plan assumes the refusal: `save_memdump` writes
   `periodic_temperature` when the mesh has a periodicity and the run a thermal kernel, `load_memdump` refuses a
   dump without it in that case, with the message of the layer mark ( delete it, or `restart : false` ).

**What could break.**

| # | risk | how the plan meets it |
|---|---|---|
| 1 | the magnetic field changes | the hook is `false` for every form but `IWG_MaxwellThermal`; gate: voltages and dof counts of a magnetic run unchanged to the last digit |
| 2 | ( J ) a chain, a self-source, a null or one-sided pair | refused by name in step 2; `set_source` itself checks nothing ( `cl_FEM_Dof.cpp:176-187` ) |
| 3 | a mesh read from the `.bfm` cache | probed on `tapestack3d`: 1540 of 1540 pairs after "Reusing processed mesh"; the test runs fresh and saved; an empty table is refused |
| 4 | ( J ) two or more ranks: the master's node is not on the worker | step 3; gate on 2, 3, 4, 8 ranks; contingency named |
| 5 | ( J ) a thermal Dirichlet value on the plane | a bearing and an ordinary sideset node forward to the source; a duplicate node is fixed directly ( `cl_FEM_SideSet.cpp:329-336` ) and would be overwritten from its master. `ThermalFactory` has no thermal conditions on sidesets today; recorded as not supported, not exercised |
| 6 | ( J ) a restart from a dump written before the tie | step 5 |
| 7 | numbers of the shipped thermal decks move | measured in R10e against thresholds; a larger move stops the landing |
| 8 | second-order nodes or any thermal node on a plane that the periodicity did not pair | not seen by this change: the tie covers what is paired. Stated in the guide as a limit, not fixed here |
| 9 | ( J ) a refusal thrown between `new DynamicBitset` ( `:1975` ) and its `delete` ( `:2052` ) | leaks one bitset where errors throw ( test builds ); production aborts. Accepted, or the two bitsets become locals if the jury on the code asks |

**Literature.** Not required: no new formulation. The tie is the master-slave elimination the dof manager
already performs for phi and for the edge unknowns.

**Steps.**

- [x] **R10a** Read before writing ( answered by the jury and re-read ): a node on both planes is listed with
  itself on a fresh mesh and without a pointer on a cached one; a node dof has no source when the node loop
  starts, and the branch `tDof->number_of_sources() == 1` at its head cannot run ( `set_source` asserts zero
  sources ). That branch is older than this plan and is reported, not touched.
- [x] **R10b** `src/fem/iwg/cl_IWG.hpp/.cpp`: the hook. `src/fem/thermal/cl_IWG_MaxwellThermal.hpp`: the override.
- [x] **R10c** `src/fem/kernel/cl_FEM_DofMgr_DofData.hpp/.cpp`: `tie_node_dofs_over_period()` as in step 2, its
  call, the check of step 3. `src/fem/kernel/cl_FEM_Controller.cpp`: the dump mark of step 5, if O9 is decided so.
  Done 2026-12-21. After the code jury the check of the master moved behind the loop, so that a chain ( A, B ),
  ( C, A ) is stopped in either order; both auditors re-read it.
- [x] **R10d** Tests ( the rest: 6c, A4 ).
  1. `tests/fem/test_PeriodicThinShell.cpp`, a case that builds the thermal kernel on the one-tape fixture
     ( bulk temperature set by a guard as in `tests/fem/test_ThinShellSelection.cpp:64-69` ), straight and twisted,
     fresh and saved mesh. Looked up in the thermal manager by dof id, for every pair of the lists: both or
     neither carry a temperature; the slave's dof has one source, the master's dof, weight 1; the master has
     none. The number of ties equals a count made from the geometry of the fixture ( levels times cap nodes;
     Codex reads 15, to be confirmed ), not from the code under test. The magnetic assertions of `check_ties`
     ( free jump, one free pair ) run again after the thermal kernel exists. On the present source the case
     must fail with 0 ties; shown by running it before R10c.
  2. ( J ) A fixture with a bulk conductor, `tests/meshes/periodic_wire_tet4.geo/.msh`: a straight wire through
     a periodic box. The same assertions; the count from the wire's nodes on the plane, interface twins
     included. Without it the twin path is covered by a sandbox run only.
  3. ( J ) The refusals: a pair table removed from a saved mesh; a dump without the mark ( if O9 ).
  Items 1 and 2 are done ( 15 and 12 ties, both fail with the hook off ), of item 3 the dump without the mark.
  NOT done: the refusal of a mesh without its pair table, and a test of the chain check. The chain test was
  written and dropped ( Christian, 2026-12-21 ): in release/Blaze `test_fem` ended with SIGSEGV in 4 of 13 runs.
  The refusal throws in the middle of the thermal dof-manager setup; where the invalid access sits is not
  found. A refusal thrown there is not safe to unwind in a test build.
- [x] **R10e** ( 3, 4, 7: 6c, A1 to A3; 5: 6c, A5; 6: a magnetic deck does not call the temperature tie ) Gates, sandbox in `/tmp`, release/Blaze and debug/Armadillo. Run on 2026-12-21: 1 and 2 ( 1540 on
  `tapestack3d` and 492 on `helix` with a thermal section, each on 1, 2, 3, 4, 8 ranks, no worker stop ), and a
  debug run of three coupled steps of `tapestack3d` without an assertion. NOT run: 3, 4, 7 ( the off-centre
  defect deck stalls at 0.175 s with a step of 0.09 ms, with and without the tie, and never heats; at a uniform
  77 K the mismatch is 3.9e-10 K without the tie and 0 with it ), 5 beyond the first step, 6. The next attempt
  needs a small asymmetric coupled case that heats within minutes.
  1. `make check-fast` in both; the new cases in both, none skipped.
  2. The probe of 2026-12-21 again: unknowns with a source 492 on `helix` with a thermal section, 1540 on
     `tapestack3d`, fresh and cached mesh; setup on 2, 3, 4 and 8 ranks without the error of step 3.
  3. Effect. `helix` cannot show it ( a uniformly loaded helix has no heat flow along the conductor ). The deck
     is `tape_with_contact_and_defect` with the defect and its mesh refinement moved to z = 2.5 mm of 10 mm.
     From the dump, with the node pairs of the processed mesh: the largest |T( slave ) - T( master )| before
     the change must exceed 1e-3 K once the defect heats, or the gate is void; after it the difference is
     exactly 0 ( the slave's value is a copy ).
  4. ( J ) Assembly, not only reconstruction: a period has no origin, so the deck with the defect at 2.5 mm
     and the shipped one at 5 mm must give the same peak temperature rise and voltage at the same time, up to
     the difference of the two meshes. Before the change they differ by the wall; the gate asks that the
     difference shrinks by at least a factor of 10 with the tie. One against two ranks: the temperature field
     of the dump equal to 1e-9 relative.
  5. No move where none is expected: `tapestack3d` to its first saves, before and after. Thresholds: voltages
     to 1e-6 relative, temperatures to 1e-6 K. The mesh is a translate between its end faces, not a mirror
     image about its middle, so a small move is possible; a larger one stops the landing and is reported.
  6. A magnetic deck ( `corc_twolayer` to 0.1 s ): dof counts and voltages equal to the run of R9.
  7. ( J, if O9 ) Restart: a run interrupted at a save and resumed against the uninterrupted run, on the
     off-centre deck; the same voltages and temperatures to the solver's reproducibility.
- [x] **R10f** Records: `src/mesh/doc/thin_shell_geometry_and_periodicity.md` ( what is tied in which field, the
  limits of risks 5 and 8; `:78` says today that the temperature is not tied ), `src/mesh/doc/periodicity.md:176`
  ( names a function that is not in the tree ), `doc/input_file_reference.md` at `periodic` ( `:916` ) and the
  schema's note, Codex sweep of the touched guide text, devlog, register row.

Older than this plan, found on the way, reported and not touched: the dead branch of R10a;
`ThermalFactory` selects blocks but no sidesets before it would call `impose_dirichlet` ( Codex, not verified ).

## 6b. Plan for R11 and R12: the dump knows its discretization

**Status:** DONE 2026-12-26 ( R11, R12 ). Plan jury and code jury with Fable, Codex gpt-6.3-astra/high and Grok
grok-4.7/high; O10 and O11 ruled by Christian. What the plan jury changed is marked ( J ).

**Measured ( sandbox on c75453f, release/Blaze, one rank; a dump of deck A is loaded into the setup of deck B ).**

| Change from A to B | nodes | edges | edge ids with the same nodes in the same order | load today |
|---|---|---|---|---|
| none, wire / tape | 296 / 296, 386 / 386 | 263 / 263, 1344 / 1344 | all, all | accepted |
| `source` and `target` exchanged, wire | 296 / 322 | 263 / 263 | 0 of 263 | refused, length of `phi` |
| the same, tape: straight or twisted, with or without buffer ( 4 decks ) | 386 / 376 | 1344 / 1300 | 21 | refused, edge count |
| the same, two tapes | 890 / 839 | 3176 / 3087 | 86 | refused |
| terminals exchanged, wire | 296 / 301 | 263 / 263 | 0 | refused, length of `phi` |
| terminals and period exchanged, wire | 296 / 318 | 263 / 263 | 0 | refused, length of `phi` |
| input and output curves exchanged, tape | 386 / 391 | 1344 / 1352 | 36 | refused |
| tape side reversed ( `-32` ) | 386 / 383 | 1344 / 1334 | 41 | refused |
| cut algorithm `pellikka`, wire | 296 / 304 | 263 / 263 | 0 | refused, length of `phi` |
| layer thickness 20 to 30 um | 386 / 386 | 1344 / 1344 | all | **accepted** |

So the statement of R11, "is not seen", is too strong for these decks: each exchange is refused, but by a count
that happens to differ. `Mesh::checksum()` never sees it, because the factory computes it on the base mesh before
cuts, layers and ties and it is kept from then on. On the wire the edge count agrees while every edge id names
another edge. A deck with equal counts would be resumed with a wrong edge history; none was found.

( J, Codex; then run ) The accepted thickness restart also restores the hidden element field `_Volumes`: the sum over
the shell is 4.267e-10 m3 before the load and 3.462e-10 m3 after it, the value of the old thickness. It is read by
`cl_FEM_Postprocessor.cpp` only, as the weight of the recovery, so the output fields are affected and not the solve.

**Mechanism.** `Mesh::save_meta` writes one more scalar, `discretization`; `Mesh::load_meta` compares it after the
counts and refuses with a message that names the likely causes. FNV-1a, not `std::hash`, so that the value does not
depend on the standard library. Hashed in the order of the containers, each list after its length ( J ), because the
fields of a dump are vectors by index:
1. the id of each node; the id and the ordered node ids of each edge and each face;
2. ( J, all three ) the same for each element; for each facet its id and its master and slave with the face index on
   them. Not the nodes of a facet: on the `GeometryOnly` sheet of a tape a fresh mesh lists nodes of the other side
   than the saved one ( 17 of 491 on the periodic tape ), and a valid restart was refused in the first version;
3. ( J, Codex ) the ids of the abstract nodes, which decide which current goes where, and of the master and slave
   nodes of the period, which carry the temperature tie.
( J ) Computed at every call and never kept, on rank 0, without communication. Node sources stay out: the setup
strips them before the load, and the marks of the dump cover them. Node coordinates stay out: layer coordinates are
computed and not equal to the last bit between builds.

- [x] **R11a** `src/mesh/cl_Mesh.hpp/.cpp`: the function, the write, the comparison.
- [x] **R11b** Tests in `tests/fem/test_PeriodicThinShell.cpp`, each refusal pinned by the new message ( J ):
  ( 1 ) a dump written on the fresh mesh loads on the cached one; ( 2 ) counts fit, one thing differs: an edge turned
  by `insert_node`, two nodes exchanged in the container, two nodes exchanged in an element; each is accepted today;
  ( 3 ) a dump without the scalar, as ruled in O10; ( 4 ) another thickness, as ruled in O11. The exchanged wire is no
  test of this change, it is refused today ( J ).
- [x] **R11c** `doc/input_file_reference.md` at `restart`: which changes of a deck refuse a dump.
- [x] **R12a** A test only: after `create_magnetic_kernel` on the periodic tape with a buffer, `Mesh::save( "x.bfm" )`
  is refused ( `Mesh::mark_node_ties_removed`, in the source since dbe32e2 ). The gate in the register row, that
  such a file passes `check_ties`, is replaced by the refusal. ( J ) It asserts that no file was written, and which
  nodes lost sources: Grok reads that a periodic conductor slave raises the flag, not a buffer node.
- [x] **R11d** Gates: both builds, all suites; deliberate breaks: comparison removed, edges, node order and
  elements left out one at a time, the mark in `create_postprocessors` removed; a restart on 1 rank of a dump written on
  2 ranks and the reverse; a dump of debug/Armadillo read by release/Blaze ( J ). Faces exist for second-order
  elements only and no such fixture exists: not tested, stated here ( J ).

**Open**
- **O10** **RESOLVED 2026-12-26 ( Christian ): accept, with a line in the log.** A dump without the scalar. Codex and Grok: refuse, as for the other marks. Fable and my first proposal:
  accept, because no deck was found that resumes wrongly, and a refusal voids every dump of every deck.
- **O11** **RESOLVED 2026-12-26 ( Christian ): refuse.** The thicknesses are a list of their own in the dump, compared to
  1e-9 relative; the widths of coated walls are in it ( code jury: 20 to 40 um was accepted ). Layer thickness. The hash above does not see it. Hashing the node coordinates would, but then a mesh
  rebuilt by another compiler could be refused for the last bit. Is a restart with another thickness an error?
  Codex and Grok: refuse. Fable: allow, the sheet current is kept and the change is of the kind of another Jc. If
  refused: compare the thickness as text with twelve digits, not the coordinates. If allowed: `_Volumes` must be left
  out of the restored fields.
- **O12** ( Codex, by source, not run ) The histories of the circuit are stored by the order of its components;
  exchanging two components of one kind is not seen. Not part of this plan.

## 6c. Plan for the rest of R10 ( R10d, R10e ) and for R13

**Status:** DONE 2026-12-26; Christian ruled that the named limit of part B closes the row. Plan jury ( Fable, Codex
`gpt-6.3-astra`/high, Grok `grok-4.7`/high ): three times approve with changes. Code jury, same seats: three times approve
with changes; fixes checked by Codex. Rule since 2026-12-26: a parallel test that has not passed on four ranks has not passed.

**What the plan jury changed.** The energy balance is dropped: it holds without the tie as well. The shift of the heater is
done on a mesh of eight identical layers, so the shifted field must be equal and no tolerance for the mesh is needed. The
closed core drops self-paired nodes ( Codex ), which led to the stop rule of part B.

**Measured ( sandbox on dd457c8, release/Blaze ).**
- Heated wire. `periodic_wire_tet4.msh`, period 4 mm, copper, start 77 K, a heat load of 1e9 W/m3 for |z - 1 mm| < 0.6 mm
  set by `Material::set_user_defined_heating`, 1 A, five coupled steps to 10 ms, 4 s of run time. Largest
  |T( slave ) - T( master )|: 1.86 K without the tie ( `tie_node_dofs_over_period` returns at once ), 0 with it. Highest
  temperature 79.64 K without, 79.19 K with it.
- Wedge of 90 degrees about z, r < 4 mm, |z| < 2 mm; planes theta = 0 and 90 degrees; 64 nodes. Tape: the sector r < 2 mm
  of z = 0, so its corner is on the axis. Refused with and without a buffer: "node 104 of periodic thin shell facet 1592
  has no partner or is on the other plane".
- The same wedge with a bulk conductor r < 2 mm, |z| < 1 mm instead of the tape: refused by `InterfaceProcessor`,
  "periodic partner 96 of interface node 97 was not duplicated in any interface set".

### Part A: R10

- [x] **A1** ( done: the test compares the whole field: heater at the plane against heater one layer further, 1e-13 K apart ) `tests/fem/test_PeriodicThinShell.cpp`: the heated wire. Asserts: ( 1 ) mismatch exactly 0 at every step;
  ( 2 ) the mean rise equals the heat put in: the integral of rho cp ( T - 77 K ) over the wire against load times volume
  times time, by the quadrature of the test; ( 3 ) a period has no origin: the heater at 1 mm and at 2 mm gives the same
  highest temperature up to the difference of the meshes, which is measured first; without the tie the two differ by
  more. The effect gate of R10e.3 and the assembly gate of R10e.4 are met by this deck instead of the defect deck.
- [x] **A2** ( done: 1e-13 K apart, voltage equal to 1e-13 relative ) Restart of the heated wire: interrupted after three steps and resumed, against the uninterrupted run;
  temperatures and voltage equal to 1e-9 relative.
- [x] **A3** ( done: `femmpi` on 2 and 4 ranks; dumps 1 to 4, 4 to 1, 4 to 4 in the sandbox ) MPI: A1 and A2 in the suite `femmpi`, which is registered on 2 and 4 ranks; T gathered on rank 0 equal to the
  serial reference to 1e-9 relative. Also a dump of 1 rank resumed on 4 and the reverse.
- [x] **A4** ( done: in one test, on the real setup. The SIGSEGV of 2026-12-21 did not come back: address sanitizer, 15 runs with scribbled memory, 13 whole runs of `test_fem`. Its cause is not known ) The two refusals without a test ( a chain of pairs; a mesh without its pair table ). A first test of the chain
  ended with SIGSEGV in 4 of 13 release runs after the throw. First find the invalid access ( debug build and address
  sanitizer in the sandbox ). If it is in the destructors after a throw in the setup, test the checks through a function
  of their own that takes the two lists and the dof map, called on a finished kernel.
- [x] **A5** ( done: `tapestack3d` to 60 ms, voltage 1.7e-7 relative and temperature less than 1e-6 K apart; `corc_twolayer` dropped, a magnetic deck does not call the tie ) R10e.5 and .6: `tapestack3d` to its first saves and `corc_twolayer` to 0.1 s, with the tie against without it.

### Part B: R13, a tape corner on the axis

A node on the axis lies on both planes and is its own partner. By source:
1. `append_thin_shell_facets` takes the side of a facet from `node( 0 )`. An axis node is in the list of the master plane, so
   a slave facet is taken for a master facet or its axis nodes are refused.
2. `Periodicity::set_entity_dependencies` has no test for A == B: it gives the node itself as its source. The thermal tie
   skips such pairs, this function does not.
3. A buffer cap that contains an axis node: phi( B ) - phi( A ) is one value on the cap and 0 on the axis, so it is 0 on
   the whole cap. The code may choose any pair of the cap as the free one.
4. `crosslink()` skips A == B, so after a load from the `.bfm` such a node has no partner pointer; a fresh mesh has one.

- [ ] ~~**B1**~~ `append_thin_shell_facets`: the side from the nodes that are on one plane only; axis nodes enter the key with
  their own id; a facet with all nodes on the axis is an error.
- [ ] ~~**B2**~~ `set_entity_dependencies`: skip A == B for nodes and for edges with both ends on the axis; a cap with an axis node
  gets no free pair, every other slave has its master as the one source.
- [ ] ~~**B3**~~ Read and, where needed, correct the other readers of the pairs: `match_edges`, `collect_buffer_caps`,
  `check_rims_over_period`, `close_buffer_rims`, `crosslink`, `DofData`, `Distributor`.
- [ ] ~~**B4**~~ Fixtures: `tests/meshes/periodic_wedge_tape_tet4.geo/.msh` and the full disk of the same mesh size. Tests: every
  level is tied, no node is its own source, fresh and saved mesh; and a loss. A copper disk of radius R and thickness t
  in a slowly rising axial field: E = - r B'/2, P = pi t B'^2 R^4 / ( 8 rho ). The wedge must give a quarter of the full disk
  and the formula, both within the error of the mesh, which is measured by refinement.
- [ ] ~~**B5**~~ The same on 4 ranks.
- [x] **B6** ( only the measured case is known; not in the guide ) A bulk conductor on the axis stays refused: the check sits in `InterfaceProcessor`, cut code, which this session
  reports and does not change. The guide and `doc/input_file_reference.md` name the limit.

**Result of part B: the stop rule applies.** Prototype of B1 to B3 in the sandbox, quarter of a round tape:
- driven with 1 A: runs, loss 1e-35 W. The complex has no axis, the cut stage finds one cut, and the current on it does
  nothing.
- no terminals, field ramp of 1 T/s: loss 2.71e-8 W against 2.99e-8 W of the formula on 64 nodes; no node is its own source.
- the same from the saved mesh: "Key 73 not found in map".
A treatment of the axis in the complex is a change of the closed core. So: fixture `periodic_wedge_tape_tet4`, a refusal that
names the cause and looks at every node of every tape, the guide, the schema. ~~B1 to B5~~ are not done. B6: only the measured
case of a bulk conductor is known to be refused; it is not in the guide.

**Stop rule.** If B2 or B3 needs a change in the cut code or the closed core, part B ends with the fixture, the named limit
in the guide and a report; the row then closes on the ruling of Christian.

**Gates.** Both builds: all suites, `femmpi` on 2 and 4 ranks; deliberate breaks: tie off, side test of B1, skip of B2, the cap
rule of B2; the shipped periodic decks set up fresh and from the cache with unchanged tie counts.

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

- **O9** ( R10 ) A dump of a coupled periodic run written before the temperature tie. My first proposal, to
  accept it, was wrong ( jury ): the saved slave temperatures of every history level enter the right-hand side.
  Refuse it with a mark as for the layers ( proposed ), reconcile it on load ( copy the master's value over the
  slave's in the temperature and each history field; more code in the restart path ), or accept it for decks
  that are mirror-symmetric and say so. **Decided ( Christian, 2026-12-21 ): refuse it.** `save_memdump` writes
  `meta/periodic_temperature`, `load_memdump` refuses a periodic coupled dump without it.

## 8. Threads and records

- Debt register row DR-214.
- The probes, readers and reports are in the review campaign's own repository ( not part of
  BELFEM ): the runs report, the report on the saved unknowns, and the plan-jury threads of
  2026-12-13.
