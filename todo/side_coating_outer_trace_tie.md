# Side Coating: Tie the Wall's Outer Traces to the Air

**Date:** 2026-12-22
**Purpose:** Give the edge-coating wall ( `edge coating : on` ) the resistance of its design ( DR-213 ).
Mechanism in one sentence: every outer edge of a wall hangs with weight 1 on the rim edge of the tape's
bottom level, which is itself anchored to the air, so the outer trace is the air value including the jump
of a cut; a setup check refuses a rim where the top level has another value.
**Module:** `src/fem/kernel` ( `ThinShellFactory` ), `src/fem/maxwell` ( mesh cache tag ), `tests/fem`
**AIs involved:** Claude ( plan, code ); jury: Codex `gpt-6.3-astra`, Grok `grok-4.7`, Fable
**Status:** implemented 2026-12-22, tied by default since 2026-12-31 ( §8 ). At the first commit: `ctest` 19/19 in Release/Blaze and Debug/Armadillo ( sandbox ), incl. `femmpi` on 2 and 4 ranks. R8.5 done. Open: D6, the quench ( both runs of the tape deck continue ). DR-213 stays open for ( f ), ( g ) and the quench.

> **Scope guards:**
> - The switch is not readable from a deck ( ruling 2026-08-26, DR-53 ). Tied is the default since the ruling on O1, 2026-12-31.
> - Not touched: `mFuseEdges` ( the fuse without a wall ), the wall kernel, the cohomology core, the
>   anchors in `MaxwellFactory`.
> - DR-213 ( d ), the field of a buffer master in `compute_h_side_connector`, stays in the row.
> - 3D, first order, open side curves: the limits the wall has today.

---

## 1. Current Behaviour and How It Fails

| Failure | Mechanism | Evidence |
|---|---|---|
| The wall's resistance grows with its width | the outer edges have no sources and are free unknowns; free means a perfect conductor on the outer face | `cl_ThinShellFactory.hpp`, `SideLayer` constructor, `if( aFuseSideEdges )`; switch `mFuseEdgesWhenHavingSideConnectors = false`. Lean: `stackLeast_strictMonoOn` ( any number of gaps, a resistivity per gap, mass term ) |
| With the switch on, `sidecoatings` collapsed its timestep ( 2.0825 ms, magnetic residual floor about 2e-6, fuse off passes; INC-058 ) | the constructor ties to `aReferenceEdges( e )->node( k )`, the temporary mid-surface edge. `create_temporary_edges` builds it from original nodes, so it never sees a cut. Where a cut crosses the rim, the air elements read a duplicate and the outer levels carry `Δφ ± λ`, the wall's outer edge `Δφ` | constructor source read; the same defect was found for the interior fuse and repaired there by `compute_side_authority`; `SideLayer` was left out of that repair ( `todo/deferred/side_edge_fusing_cut_aware_plan.md` §4b, "D14" ) |

That the second row explains the collapse is a **hypothesis ( medium )**: the deck and its dump are gone.

**The objection on record** ( same file, §4a e ): 90 of 348 rim stacks had a different λ content at the
top and at the bottom level, so one value per rim edge would be wrong. A later probe compared every
volume element at every rim edge: no two *air* elements differ on 4110 rim edges of four shipped decks;
on `tapestack3d` the 52 edges with a difference are those where a *solder conductor* element differs
from the air elements. The probe is evidence for one air value on those decks, not a guarantee; R3 checks it on every mesh.

**Bottom line:** the wall needs its outer trace tied, and the existing tie reads the wrong nodes.

## 2. Architecture: Hang the Outer Edges on the Bottom Rim Edge

The two *inner* edges of a wall already are copies that hang 1:1 on a rim edge of their level ( `SideLayer`,
`tDupI->add_source( tEdge, 1.0 )` ). The outer edges of **all** levels get the same kind of source: the rim
edge of level 0, `aLayers( 0 )->Edges( e )`. The anchor pass ties that edge later to the φ element or, on a
conductor facet, to the conductor's edge. The wall inherits the jump of a cut, the periodic rewrite and the
conductor case from it. Node order and sign are those of the temporary edge on every level.

**What is left to check: top = bottom.** At the end of `create_hanging_edges_and_facets`, per rim edge, the
level-0 and the level-N rim edge are expanded into signed independent sources ( recursive, by pointer,
nothing mutated, zero weights dropped ) and compared. Different: `BELFEM_ERROR` with the edge and both rows.
This is a rim with two air values, e.g. one shared by two shells.

> **Superseded ( v1 ):** a search over the φ elements at the rim edge, all candidates to agree. Plan jury,
> Fable P0: on a rim shared by two shells the duplicates carry no `original()` link
> ( `cl_CutFactory.cpp:1343` ), so the upper air elements are never candidates, the search agrees with itself
> and ties the wall to the bottom value in silence. It also compared before the periodic rewrite
> ( Astra, Grok, Fable ).

Rejected: rescaling the wall's resistivity ( the width dependence has the other sign ); a penalty or a
multiplier ( a new parameter or a zero diagonal ).

## 3. Gap Table

| # | State | Handled today? | Class | Citation / rationale |
|---|---|---|---|---|
| 1 | chain outer edge → level-0 edge → nodes or conductor edge | yes, the inner copy of level 0 has the same chain | (a) | `DofData::create_dofwise_t_matrices_master`, 1:1 branch and `tDeferredEdgeDofs` |
| 2 | sign, node order | yes | (a) | layer edges copy the temporary edge's order; weight 1 as for the inner copies |
| 3 | both sheets with ghost facets | constructor loop covers both | (a) | same source for `d = 0, 1` |
| 4 | periodic slave plane | resolved through the level-0 edge | (a) | `set_entity_dependencies` runs before the anchors; the check runs after both |
| 5 | MPI | source closure to a fixed point; the check for a missing source is debug-only | (a), gate | `cl_Mesh_Distributor.cpp:526-577` |
| 6 | `.bfm` cache and a deck that names a `.bfm` | **no** | (c) | the tag is deck-only; a named `.bfm` only warns ( `cl_MaxwellFactory.cpp:307-325` ) |
| 7 | memdump | **no** | (c) | checksum and entity counts do not see a tie; a restart would load the history of free traces |
| 8 | inner and outer edge on the same φ nodes | yes | (a) | `DofManager::consolidate_dofs` merges repeated sources |

## 4. Ordered Steps

- [x] **R1 — The tie.** `SideLayer` gets the level-0 layer in place of the reference-edge source; with the
  switch on every outer edge gets one source, weight 1. Remove the dead `connect_side_edges( SideLayer *, … )`.
  With the switch off, ids, order and sources are as today.
- [x] **R2 — The switch** stays out of the deck and `false`, but becomes settable from C++, so that a test
  can turn it on: one accessor, read by the factory, the tag and the checks. A `constexpr` would leave R1
  as dead code in every CI build ( Fable ).
- [x] **R3 — The check** top = bottom, as in §2. (after: R1)
- [x] **R4 — Persistence.** (after: R2) Precedent: `periodic.thinshell = tied`.
  (a) `mesh_config_text`: line `coating.outer = tied`, only with the switch on and a coated tape
  ( `get_bool` ), so no cache of today becomes invalid. (b) a deck that names a `.bfm` with coating walls is
  refused if the line and the switch disagree, both directions. (c) same for `load_memdump` through a mark
  in `meta/`. No mark means free. A cache of a hand-flipped August build carries no line: delete by hand.
- [x] **R5 — Test of the wall element** ( `TS_TestWall` ): the full symmetric 4×4 matrix `∫ CᵀC dV`, times
  the length L, against the closed form ( `EF_HEX8TB::C` holds 1/L, so L normalizes to the cross-section ).
  Then a lumped 23 / 0.2 / 72 µm stack, inner values 0, 1, 1, 0:

  | w [µm] | outer free | outer tied to 0 |
  |---|---|---|
  | 5 | 0.26952 | 6.46895 |
  | 10 | 0.46729 | 3.37789 |
  | 20 | 0.66987 | 1.97578 |

  Reference: exact rational control, recomputed independently by Astra and Fable. For this profile the tied
  value has its minimum at 40.8 µm and rises again, an error of the single element across the wall; that
  width depends on profile and stack and is no general limit. This tests an unchanged kernel: a regression
  test, not the controlled transfer test of DR-213.
- [x] **R6 — Test of the tie on a real mesh**, next to `test_PeriodicThinShell` ( its generated periodic tape,
  buffer included, `edge coating : on` ), fresh and reloaded: every outer wall dof has the same signed sources
  as the bottom and the top rim dof of its station; the switch off gives free outer dofs; a cut must cross
  the rim, asserted by count, else the old source passes too; the check of R3 fires on a two-valued rim;
  the refusals of R4.
- [x] **R7 — Documents:** `side_coating_wall_element.md` §3, §6 and status, the comment at the switch, Codex
  language sweep. No deck key, so the input contract is unchanged.
- [ ] **R8 — Gates, Christian runs** (after: R1–R6), each run in its own directory, cold start, cache deleted
  1. `make check-fast` in both backends and both modes; the MPI suites; R6 also on 2 ranks if the fixture allows.
  2. Switch off, `tape_with_contact_and_defect`, rebuilt mesh: residual history identical to before.
  3. Switch on, setup only, `tape_with_contact_and_defect` and `tapestack3d`: no refusal; print how many rim
     edges carry a cut term. If the count is zero on both, these decks cannot test the collapse hypothesis.
  4. Switch on, both decks: `tapestack3d` over its ramp, the other past the defect. Pass: no timestep at the
     floor, the magnetic tolerance of the deck is reached in every accepted step.
     State 2026-12-22: the stack has no rejected step up to 1275 ms tied, 1025 ms free. The tape deck was stopped
     at 163 ms tied ( 16 rejections, Δt 0.24 ms ) and 157 ms free ( 14, 0.33 ms ): it stalls with free walls too,
     so it cannot judge the tie, and the defect phase was not passed. At 150 ms the voltages differ by 0.09 %.
  5. **Controlled transfer, owed by DR-213:** a defined current from one half of the tape to the other,
     5, 10, 20 µm, one step history, dissipated power read; must fall with the width. The deck does not exist;
     how to impose the current per half is O4. Without it DR-213 stays open.
     **Done 2026-12-22**, test `SideCoating.TransferVoltageAgainstWidth`: free rises, tied falls, within 0.1 % of the prediction.

## 5. Open Design Questions

- **O1 — default.** Ruled by Christian 2026-12-31: tied. Steps in §8.
- **O2 — end faces.** The bottom and top face of the wall have both edges tied, so they are air faces
  like the outer one. For the plated tape that is right only if the plating ends with the outer layer;
  the copper of the wall and of the outer layer are joined through the inner face. No change proposed.
  On the inner tapes of `tapestack3d` these faces touch solder.
- **O3 — a rim with two air values** is refused by R3. The CORC deck of August ( 90 of 348 stacks ) may be such
  a case: with the tie as default it would go from running to refused.
- ~~**O4 — the transfer deck.** The cut imposes the tape's total current, there is no unknown per half.~~ Solved
  2026-12-22 by the geometry: tape between two leads, current from lead to lead.

## 6. What Would Refute This Plan

- R3 refuses a shipped coated deck: the rim has two air values and the probe's result does not carry over.
- R8.4 collapses although R3 passes: the tie is consistent and the cause is another one. The
  switch then stays off and DR-213 stays open with that result.

## 7. Definition of Done

DR-213 is struck only if R8 is green including R8.5, its setup test for ( b ) is done, O1 is ruled, and ( d ) is resolved or ruled. Otherwise the row
gets the results and stays.

## 8. Tied as the Default ( ruling 2026-12-31 )

`tape_with_contact_and_defect`, both settings, every 10 ms up to 280 ms ( J/Jc 1.38, T_max 77.02 K, no quench yet ): J in the
superconductor equal to 0.07 % of its peak, node-to-node roughness at the rim equal ( 4.7 % ), in the silver lower when tied
( 5.2 against 8.8 % ), highest J of the coating 25 % lower, voltage and `dotQ` 0.4 % higher, 3 % fewer step attempts. Node values
are averages over elements; a pattern inside single elements would not show.

- [x] D1 `tie_coating_trace()` returns true at the start. The switch stays, not a deck key: tests and comparisons need both settings.
- [x] D2 Caches and restart files need no new code: the tag line `coating.outer = tied` rebuilds an old cache made from a `.msh`;
      a named `.bfm` with free walls and a restart file without `coating_tied` are refused ( existing tests `FilesWithAnotherTieAreRefused` ).
- [x] D3 A rim whose bottom and top edge resolve to different sources is now refused at setup ( `check_coating` ). Accepted: one outer
      value cannot represent both.
- [x] D4 Guides: `side_coating_wall_element.md` §3.4, the summary of implemented parts, `input_file_reference.md` and `input_schema.yaml` ( `edge coating` ).
- [x] D5 Gates: 21 of 21 programs in Release/Blaze and Debug/Armadillo, MPI on 2 and 4 ranks; setup and two steps of the four shipped
      decks that name `edge coating` ( two have it off, run with it on ), on 1 and 4 ranks, no refusal. A deck without coating keeps
      its tag ( tested ) and builds no wall ( read ).
- [ ] D6 Not settled here: behaviour during a quench ( both runs continue ), the other open points of DR-213.

## 9. Audit Trail

Exchange: `tmp/ai_exchange/review_side_coating_tie.md`. The default: `tie_default*`.
