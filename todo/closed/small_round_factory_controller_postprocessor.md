# Small round: DR-221, DR-226, DR-227

**Date:** 2026-12-28
**Purpose:** Close three register rows of small, mostly latent defects in one plan and one code round.
**Module:** fem/maxwell, fem/kernel, mesh, python/belfem_conf, tests, docs
**Status:** DONE. R1 to R11 done 2026-12-28 ( `devlog/dl20261228_small_round.md` ), DR-221 struck; R12 done 2026-12-28, DR-226 struck. R13 done 2026-12-30, DR-227 struck. Plan and code read by Fable 5.2, Astra 6.3 high and Grok 4.7 high; ruled 2026-12-28 ( Christian ): commit with the points under "Left out".

## 1. Findings against today's source ( d5f8c38 )

| ID | Row | Site ( searchable token ) | State |
|---|---|---|---|
| D1 | 221 | `Controller::initialize_magnetic` does not clear `mThermalStalled`; `initialize_timestep` and `reset_timestep` do | open, no reachable trigger |
| D2 | 226 (1) | `create_hanging_edges_and_facets`: `if ( tFacets.size() == 0 ) break;` | open, no deck known |
| D3 | 226 (2) | same function, PART 3: `to_master_orientation( tFacet, tSlaveNodes, tMasterNodes )` has source and target swapped against the first-order call `( tFacet, tSlaveNodesTemp, tSlaveNodes )` | open, unreachable: second order is refused before |
| D4 | 226 (3) | source filter: `tNode->source( s )->is_flagged() && tNode->entity_type()`, twice | open, always true today |
| D5 | 226 (4) | `last_write_time` in `test_PeriodicThinShell.cpp`, five places | open, measured |
| D6 | 226 (4) | `read_mesh`: `substr( … ) == "bfm"`; `Mesh` takes `hdf5` and any case as processed file | open, read |
| D7 | 226 (5) | saved `J` wrong at nodes next to a buffer | open, measured. Cause read by all three seats and in the source: the thin-shell map types buffer blocks as `ThinShell`, the conductor recovery takes every shell block without `jc`, and evaluates `C * edge_h` on the buffer; its elements then enter the patches of the shared interface nodes. Not yet shown by a run |
| D8 | 226 (6), (10) | `background` in 2D | probably settled by 791d262 ( "background fields work in 2D" ); to be confirmed by a run |
| D9 | 226 (7) | 2D deck, two tapes, one with an end on an antisymmetry plane and a curve on it: "Thin cut 1 is empty" | open; the cut code is not touched |
| D10 | 226 (8) | tape in the outer boundary: its rim would count as open. In 3D `check_thin_shell_block_sides` refuses it already; in 2D the cut factory dereferences the missing slave first | open, no deck known |
| D11 | 226 (9) | terminals of a finished mesh are compared only where a buffer tape has an open edge ( end of `check_buffer_edges` ) | open; also terminal pairs of circuits |
| D12 | 226 (11) | PETSc SEGV of `pancake`, once, under load | not reproduced |
| D13 | 226 (12) | `row()` in `side_coating.hpp` drops a NaN weight | open |
| D14 | 226 (13) | T-junction inside one section: edge with three facets gets no tie and no message | open, no deck known |
| D15 | 227 (1) | relative residual 0/0; `tAtRest` in `residual()` handles it only behind `mAcceptZeroLoad`, which only circuit decks set | open for decks without a circuit |
| D16 | 227 (2) | stability of BDF5 on the reachable step sequences rests on a search | open |
| D17 | 227 (3) | `input_file_reference.md`: "the controller applies ×1.5 growth" | open |
| D18 | new | comments in `belfem.cpp` ( twice ): "the remaining currents are 0"; they stay free unknowns | open |

## 2. Steps

- [x] **R1** ( D1 ) clear the flag in `initialize_magnetic`. No run can set it there: source trace, no test, no break.
- [x] **R2** ( D2, D3, D4 ) `continue`; `to_master_orientation( tFacet, tMasterNodes, tSlaveNodes )`; the type of the source at both sites. Unreachable: source trace, no break.
- [x] **R3** ( D6 ) one predicate for "processed mesh" at the three type tests ( `read_mesh`, `Mesh` on read and on save ), lower case, `bfm` and `hdf5`. The name of the
  cache file stays as it is; a deck's own mesh must never become its cache path. `input_schema.yaml` waives `unit` for `.bfm` only, and `python/belfem_conf`
  ( `validate.py`, `mesh.py` ) knows `.bfm` only: both follow. Test: `.BFM` and `.hdf5` load without `unit` and get the same refusals, by text.
- [x] **R4** ( D11 ) one comparison of the terminal records for every loaded mesh, after `check_buffer_edges` and outside its three returns; the old conditional one goes.
  `create_terminal_list` appends, so it is called once. No record and no terminals: accept. No record but terminals: refuse, own sentence. The text says "in the same order".
  It proves equal IDs, not equal curves; not extended. Tests: a bulk deck, a closed tape, a circuit pair, two terminals swapped, a changed amplitude accepted. Refusals run serially.
- [x] **R5** ( D14 ) amended during the work: a branching tape never got as far as the rim code. With and without a buffer, in 2D and in 3D, setup aborted with
  "facet container of node N is full before all facets are added"; the same meshes run without the branch. So the refusal covers every tape and stands before the cuts,
  in `check_thin_shell_facets` ( with R6 ). `ThinShellFactory` stays as it was. Test: T-shaped tape, refused with the new sentence.
- [x] **R6** ( D10 ) the two-sidedness check also in 2D, before the cuts, over every facet, generated periodic facets excluded.
- [x] **R7** ( D7 ) first show it: J per element from `edge_h` against the saved J on both copper faces of the ramp deck. Then take buffer blocks out of the conductor recovery
  and its count. On a rank whose list becomes empty, the base class falls back to all blocks of the type: must stay empty, and the rank must still take part in the
  communication. Test: slope at the inner copper face equals the outer one, voltages unchanged; fresh and loaded; 1, 2 and 4 ranks. Not in scope: a node between two
  metals ( copper and silver ) averages both; documented.
- [x] **R8** ( D15 ) the both-zero branch holds for every deck and keeps returning `BELFEM_EPS`; `mAcceptZeroLoad`, its setter and the call go. Controller conditions unchanged.
  Tests without a circuit: at rest, then driven; zero load with a residual is not accepted; NaN is not accepted. Print one notice if a step had neither load nor field.
- [x] **R9** ( D9 ) document it in the input reference; the inner tape of the same section is valid, so a refusal per section would be wrong.
- [x] **R10** ( D5, D13 ) set the file time back by an hour and read it back before the second setup; `! ( std::abs( w ) <= 1e-12 )` with a poisoned row as test.
- [x] **R11** ( D17, D18 ) growth limits per order in the input reference; the comments in `belfem.cpp`. Language sweep; `input_schema.yaml` for R3 and R4.
- [x] **R12** ( D8, D12 ) 2D `background` deck: the field in the air has the imposed size and direction. `pancake` cached, three times, alone and beside other runs.
- [x] **R13** ( D16 ) done 2026-12-30 by a changed rule instead of the search, see `todo/closed/bdf5_order_drop_at_jumps.md`.

Breaks: R3, R4, R5, R6, R7, R8 and both parts of R10, one per independent change. Suites in both builds, MPI programs on 1, 2 and 4 ranks, counting executed cases.

## 3. Open Questions

- **O1 — BDF5 certificate.** An exact search takes about two hours of computing. Without it DR-227 stays open with this one point.
- **O2 — R4 refuses decks that name a finished `.bfm` and give it other terminals on purpose.** Today they can run with currents on the wrong conductors. A prepared `.bfm` without its `.msh` then has no cure but to list the terminals as at its build.

- **Rulings 2026-12-28 ( Christian ).** O2: refuse on every loaded mesh. O1: compute the exact search when the machine is less busy; DR-227 closes only if it succeeds.
  DR-226 ( 11 ): `pancake` three times alone and three times beside other solvers; without a crash it counts as not reproducible.

## Left out ( 2026-12-28 )

- A processed mesh that is linked to `memdump.hdf5` under another name is not noticed; only the name itself is refused. Astra asked for a check of the file identity.
- No test covers a rank whose list of blocks is empty ( `Postprocessor::mBlocksAreGiven` ); its break passes unnoticed.
- `residual()` still lifts a relative residual below 1 to `BELFEM_EPS` for a load below machine epsilon; older than this round.
- The deck checker has no automated test for the conditional `materials` section; tried by hand on four altered decks.
- Two different sidesets that hold the same facet get the message on a branching tape, or none if the facet stands alone.
- For the next change there: the message on changed terminals in `MaxwellFactory` names only `.bfm`, not `.hdf5`; `belfem-conf check` accepts an empty `materials` section and asks for `materials` where `layers` is unused; an unprocessed mesh saved as `.hdf5` counts as finished.

## 4. Definition of Done

DR-221 after R1. DR-226 when every point is resolved or ruled, ( 11 ) included. DR-227 after R8, R11 and O1. No strike with a residue.
