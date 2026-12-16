# Periodic decks: tie the inner levels of a thin shell over the period ( DR-214, handover )

**Date:** 2026-12-13
**Purpose:** On a periodic deck with thin shells, no node and no edge of a tape's inner levels or
of its buffer is tied between the two period planes. This file hands the defect over to a session
that may edit: what is broken, what a correct tie has to satisfy, what stands in the way, and the
gate. It proposes no patch.
**Module:** `src/mesh` ( periodicity ), `src/fem/kernel` ( thin-shell factory ), `src/fem/maxwell`
( factory ), `src/homology` ( cut factory, open part )
**AIs involved:** Claude ( reading, probes read ), Codex and Grok ( two blind re-derivations of
the cause from the source, 2026-12-13 )
**Status:** HANDOVER, not implemented. Written by a review session that does not edit the cut
pipeline. Not approved as a plan; the contract of section 3 needs Christian's decision ( O1 ).

> **Scope guards**
> - Nothing here is implemented. No step may be ticked by the session that wrote this file.
> - The cohomology core is not involved. `CutFactory::run` is in an open file.
> - The size of the effect on a result is not known ( section 5 ).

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
2. A buffer keeps its period jump. Its potential on the slave plane is the potential on the master
   plane **plus a constant per buffer face**, which the solve determines today
   ( −122.38 A in `corc_twolayer` ). Slave = master on the buffer's potential nodes would force
   that jump to zero and is wrong.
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

## 5. What is not known

- The size of the error in a result. Decks whose solution is mirror-symmetric about the period
  plane cannot show it ( `tapestack3d`, `tapestack3d_quench` with its defect at mid-length,
  `tape_with_contact_and_defect` ). `rutherford` has one layer and so no inner level. In `pancake`
  the stack lies inside the sector and does not reach the planes ( deck script, not run ). The
  three CORC decks have helical tapes with inner levels that cross the planes; they are the ones
  exposed. A solve of `corc_twolayer` with a checkpoint is asked for elsewhere.
- Whether a restored tie reaches D1.

## 6. Steps for the session that implements

- [ ] **R1** Decide the contract of section 3 with Christian ( O1 ), in particular item 2.
- [ ] **R2** A setup test that fails today: a small periodic deck with one tape of three layers
  and a buffer, built through `MaxwellFactory`; assert on the final independent unknowns and
  their signed source rows ( every inner cap edge has its partner as source; the buffer faces
  have partner plus one shared constant ), straight and tilted.
- [ ] **R3** Restore the pairs and the flags for the shell factory ( D3 ), and save the layer
  pairs with the mesh ( contract item 4 ).
- [ ] **R4** D1 and D2, as far as R3 reaches them.
- [ ] **R5** Gate: R2 passes; `corc_twolayer` to a save, the buffer's jump unchanged and the
  cap mismatch per level at rounding; the shipped periodic decks unchanged where section 5 says
  they cannot differ.
- [ ] **R6** `src/mesh/doc/thin_shell_geometry_and_periodicity.md` §5 and §6.

## 7. Open questions

- **O1** The contract for a buffer ( item 2 ): one free constant per buffer face and period, as
  the solve produces today, or a constant fixed from the cut's currents.
- **O2** Priority. **RESOLVED 2026-12-16 → P2 (Christian).** Raised to P1 on 2026-12-15 for the cap mismatch of `corc_twolayer` at 2.2 s ( 2.5 · 10⁻² of the range on one tape's cap ); lowered again after its effect on the loss and the voltages per turn was measured over 1, 2 and 4 turns and against a reseeded mesh and found below the mesh noise ( debt register, DR-214 ).

## 8. Threads and records

- Debt register row DR-214.
- The probes, readers and reports are in the review campaign's own repository ( not part of
  BELFEM ): the runs report, the report on the saved unknowns, and the plan-jury threads of
  2026-12-13.
