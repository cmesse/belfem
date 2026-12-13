# Debt Register

**Purpose:** the live set of open items across all campaigns, with the blocking-1.0 column as
the release lens. Retired rows move to [debt_register_closed.md](debt_register_closed.md). The
canonical examples cited below now live there.

## Freeze lens

Every open row now carries a second tag beside its `[CODE]`/`[RULING]`/`[RUN]` kind:

- **`[F]`** — settle **before the design freeze**. Reserved for rows whose resolution changes a
  **user-visible contract**: a default, an input key's meaning, which examples ship, or a
  documented convention. After the freeze these become expensive or breaking to change.
- **`[P]`** — post-freeze. Internal defects, performance, test coverage, verification runs.
  A freeze locks design, not bug fixing, so these are safe to carry.
- **`[W]`** — watch. Latent hazards with no current trigger and no reachable caller; no action
  is owed unless something starts firing.

**The `[F]` list is EMPTY.**

Everything else open is `[P]` (4 rows) or `[W]` (1 rows), with no untagged rows remaining.
Nothing in those two groups needs a decision this week; they need time, which is the one thing
the freeze does not take away. The per-recount history is in git.

**Maintenance (protocol §11):** a session that resolves or creates an open item updates this
register in the same session. IDs are stable and are never reused. **Prefer extending an existing
row over filing a new one ( policy set 2026-08-29, Christian ):** when a session's own gate or audit
turns up a finding in the same contract or subsystem as the row being worked, widen that row's scope
cell and put the work in its plan, rather than branching a fresh ID. New rows are for genuinely
separate subsystems. The register had been inflating one ID per finding.

What follows is the operating manual for the register. It is not history — the per-pass narrative
this preamble used to carry is in git, which is what git is for.

## How to read a row

A ~~struck ID and description~~ means the row is **retired** — no design/code/ruling work remains.
The status column stays unstruck because closure evidence, surviving gates, and waivers live
there. The strike itself is not verification evidence: **struck is not verified.**

When a row's description and status cell disagree, **the status cell is the verdict** on whether
the item is open — but a stale description is still currentness work, not permission to read past
it. A dead clause inside a still-live row is struck in place. **The row supersedes examples in this
preamble:** where an example and the row conflict, the row wins.

Writing `closed` in the status cell and striking the ID and description are **two separate
actions**. A row marked closed in status but never struck is live work for the next sweep.

## When to strike

Strike the ID and description only when the work is finished with **no residual**. A row stays live
when it is merely downgraded, part-done, or still waiting on a decision, a design question, or an
unwritten test. A residual living in another session or artifact is still a residual.

**Exception, Christian's call — the DR-42/DR-49 pattern:** when the *design* work is finished and
the residue is a single run, Christian may strike the row anyway. Record the exception; the gate
survives in the status column, and **struck is not verified** applies with full force. Christian
may instead retire the gate *with* the row — write that in the status cell, never infer it.

A static sweep may recommend a strike, or a by-design / already-fixed / nothing-actionable closure;
it does not issue the ruling. **"Pending run" is not a row a static sweep can close.**

When a row's amendment history outgrows human readability, **compact it** and say so in the row.
Git carries the generations; the register carries the current state.

## How a sweep gathers evidence

**For what the source does today, the evidence is the tree — never the plan and never the devlog.**
Verify on disk, not by inference. Rulings and waivers are exceptions: the recorded decision is the
evidence.

If the source still matches an unstruck row's claim, leave it. Classifying what rows are *waiting
on* from their status columns is a different pass from a currentness sweep — useful, but say which
one you ran, and never report one as the other.

A stale row is neither reliably pessimistic nor reliably optimistic. Sweeps have found debt already
paid, debt **larger** than recorded, and written claims that were simply false. If a claim is
refuted, rewrite what survives — it is often narrower and different. Do not close a false row and
lose the real defect underneath it.

Uncommitted tree state is not closure. Commit state can change a row's *argument* — unreferenced
dead code rather than abort-shadowed — without changing its severity.

A cleanup row that is ready to execute pins its exact change set. Before closing a plan, lift its
leftovers into this register. Detailed residuals stay in the owning plan; this register is not a
second copy of it.

## Closure evidence (protocol §11)

Use this ladder, weakest first, for register evidence: **AI agreement → single-voice static source
trace/review → standalone probe → clean compile/link → named suite gate → named
production/end-to-end run that can observe the row.** A strike does not move a row up this ladder;
only the status evidence does. Say **reviewed** for static-only work and **verified** only when an
executable gate passed.

**Agreement is the weakest tier.** In this register, it has repeatedly done no work: promote a
finding on a re-read of the tree, not on a vote. Flag single-raiser rows as such, and keep
confidence in a mechanical file:line trace separate from confidence in any arithmetic riding on it.

**Pick a gate that can observe the defect.** For the canonical residual-invariant Jacobian/history
case, use Newton-iteration count, not a physics-output comparison.

**A status cell records what a run did *not* cover** as well as what it did. A waived gate is named
there.

Honest closures can be something other than "the test went green": already fixed in tree, stale or
moot decision, by-design, or out-of-scope. Record which one — never dress a decision as run
evidence.

A core-controller termination change is not applied on a static finding. It takes plan+audit →
code+audit with both vendors, plus an A/B.

## Standing traps

1. **A grep-shaped absence is not a functional gap.** Prove the thing is unavailable, not merely
   absent from the one function you read; trace the alternative routes first. Canonical: DR-19:
   the connector record is deliberately absent from the shell record because the coating block
   types and wall-to-facet links ship by two other explicit channels. That false positive survived
   a jury round, a row edit, and two independent reads before the code refuted it. Retract a false
   positive in the row; do not quietly delete it.
2. **Follow the ID you cite.** A plausible ID copied forward without being followed is the same
   defect class this register exists to catch. The always-active `set_currents` guard that broke
   every parallel run is **`61bbfa11`** — not DR-24, the periodic free-cut `mPrescribedCurrents`
   row. That wrong citation stayed in this register for two passes.
3. **When a row names N sites, count them in source.** Canonical: DR-45 — three `INFO` sites, not
   two, with the Matrix-RHS `solve` overload still gated on `rank() == 0` after the commit that
   supposedly fixed it.
4. **A commit can pass its own acceptance test and still leave the neighborhood wrong** — an
   adjacent input-contract key, a comment, or a document. The acceptance test clears the change,
   not what sits beside it.
5. **A source comment that asserts as fact what every other artifact in the same commit correctly
   hedges is itself debt.** The register row is allowed to be the better-calibrated statement,
   and has been.

## Triage

Every live row waits on a **run**, a **ruling**, or **code work** — or a named mix. Classify before
planning: a ruling costs a sentence from Christian, runs batch together, and only the code-work
residue needs a full audit round.

Each live row carries that classification as a tag in its ID cell:

| tag | meaning |
|---|---|
| `[RUN]` | the only residue is executing a named gate. Inputs exist, no code, no decision — autopilot-ready |
| `[RUN-BLOCKED]` | a run gate whose inputs are gone or whose upstream is unfixed. **Not** autopilot-ready; the row says what died |
| `[RULING]` | needs a sentence from Christian — a strike, a commit, a scope call. No machine time |
| `[CODE]` | code remains, so it takes the standing plan+audit → code+audit round |
| `[MIXED]` | a named combination; the row states the order |

The tags are a **classification pass from the status columns as written** — not a currentness
sweep, and no source was re-verified to place them. Re-derive a tag whenever a row's status
changes; a tag is the cheapest thing in the row to let go stale.

**`[RUN-BLOCKED]` is the tag that earns its keep.** Three gates have already died because the
dump or the deck they named was deleted between the fix and the run. When a row's gate depends on
an artifact, name the artifact in the status cell and say it must be kept — see the evidence rule
above, and expect the default to be deletion.

| ID                          | area | severity | status | reproducer | blocking-1.0? |
|-----------------------------|---|---|---|---|---|
| DR-29 **[CODE]** **[P]**    | homology: coreduce worklist port (#1/#2a) + stale-adjacency cleanup (#10) — sequenced after rectification guards/tests | P2 | deferred — **confirmed open 2026-08-13, and #10 is more specific than recorded.** ~~The live path `coreduce_complexCCR()` → `pGeneralizedCocombine(p)`~~ **live-path clause corrected 2026-08-30: production is `coreduce_complexPellikkaGeneralized()` (`cl_MaxwellFactory.hpp:48` default + `mSuggestHomologies` hardcoded true `cl_CutFactory.hpp:91`), which re-enters `pCoreduce(p+1)` after each cocombine phase — CCR is opt-in.** `pGeneralizedCocombine` (body `:1119-1228`) is a single forward pass with an inner backward scan — no worklist, no queue, no neighbor re-enqueue. The Pellikka path `pCoreduce` (`cl_SimplicialComplex.hpp:338-400`) is the older full-rescan form. **#10 pinned:** the stale-adjacency cleanup blocks (`:1175-1196`) sit inside `if ( tNeighborIDs.size() > 0 )` (`:1175`), yet `remove_kcochainFromMap` runs unconditionally (`:1223-1224`) and only deletes the cochain and erases the map entry (`hpp:320-332`) — so when there is no valid neighbor the removed IDs stay referenced in adjacent boundary maps. **Three-way analysis round 2026-08-30 (Claude + Codex sol/xhigh + Grok 4.6/xhigh, blind jury, reconciled):** #10 confirmed as an elementary coreduction pair whose bookkeeping is skipped; a production-reachable abort cascade was constructed independently by both auditors (3-D, zero-neighbor skip leaves dead face in a tet boundary → later merges shrink it to a dead raw singleton → `pCoreduce` raw `size()==1` picks the dead ID → `Map::operator()` abort `hpp:369`, all build types) — order-dependent, the "every change breaks it" mechanism: safety today is by phase ordering only, unchecked and undocumented. **Refuted and must not be "fixed":** the Smith matrices from `createMatrixFromCoboundaryMap` are CORRECT — δ∘δ=0 makes the live-restriction exactly the retracted operator (Codex derivation, independently re-verified); do not mirror merges into (p−1) coboundary rows and do not switch the matrix source to boundary maps. Fix plan (design only, nothing touched): (0) debug invariant — live↔live row/column agreement + mD·mD=0; (1) #10 cleanup unconditional AND find()-guarded incl. the `(p+2)` walk `:1190-1194`; (2) `pCoreduce` pair test live-and-unit (Mrozek §4 ±1 check missing); (3) worklist port last, FIFO+membership set, dequeue revalidation, component-aware omit seeding — `pCocombine` is NOT a template (LIFO `Cell::pop`, sorting `unique()`, unguarded pop). Report for Gregory: session 2026-08-30, `devlog/dl20260830_dr29_coreduce_analysis.md`. **HANDED OFF 2026-08-30 (Christian): the report went to Gregory Giard, who develops this module and decides what happens to it. The row stays DEFERRED pending his call. The fix plan above is a proposal for him, not a queued task — no BELFEM-side session should self-start it, and the analysis does not need redoing.** **AI EDIT BAN 2026-08-31 (Christian + Gregory):** the cohomology core (`cl_Cohomology`, `cl_Homology`, `cl_SimplicialComplex`, `cl_Chain`, `cl_Cochain`, `fn_Smith`) is closed to AI edits regardless of session edit approval — `doc/ai_collaboration_protocol.md` §7.1. This row is read-and-report only; steps (0)-(3) are executable by Gregory, or under his named authorization, and by nobody else. | Betti/cut-count comparison; step-0 invariant green on annulus×3 algorithms + both periodic 3-D fixtures, debug AND release — gates apply only if Gregory adopts the plan | no |
| DR-71 **[MIXED]** **[W]**   | homology **the `mSuggestHomologies == false` branch of `CutFactory::compute_cohomologies` is unreachable and broken in two independent ways.** Found 2026-08-13 while building the DR-23 layer fixture. The flag is hardcoded `true` (`cl_CutFactory.hpp:91`, comment: "this needs to be turned on for the incidence matrix to work!"), so the `reduce_complex*` calls inside `if (!mSuggestHomologies)` never execute in production. When forced: (1) running reduce AND coreduce together zeroes the SNF input — reduce guts the chain side (all top cells omitted), coreduce guts the cochain side, and `createMatrixFromCoboundaryMap` then sees only zero maps, so every surviving 1-cochain becomes a "generator"; (2) `pGeneralizedCombine` carries an unbounded iterator walk (`cl_SimplicialComplex.cpp:873-878`): the `while` advances `it2` with no `end()` bound and the `if (it2 == tSimplicesMap.end()) continue;` below it is unreachable-as-guard — when no boundary simplex qualifies, `++it2` walks past `end()` (UB; observed as a 99%-CPU infinite loop). The sibling cocombine loop (`:1139-1148`) IS bounded (breaks at `begin()`), so the defect is one-sided. NOT triggered from any production path today. Per-symptom reproducers: **(1) reproduces on any well-formed mesh** — force `mSuggestHomologies = false` so reduce and coreduce both run, and the SNF input zeroes by composition; **(2) was observed only through the malformed complex** (the DR-23 `aComputeConnectivities = false` fixture bug, which empties every edge coboundary so no boundary simplex ever qualifies and `++it2` walks past `end()`) — on a well-formed complex the loop may happen to terminate, but the missing bound and the dead guard are structural either way. Options when touched: bound the loop like its sibling, or retire the dead branch outright. **SPLIT BY THE AI EDIT BAN 2026-08-31** (`doc/ai_collaboration_protocol.md` §7.1): defect (2), the unbounded `++it2` at `cl_SimplicialComplex.cpp:873-878`, is INSIDE the banned core and is Gregory's alone; defect (1) and the "retire the dead branch" option live in `cl_CutFactory.cpp:278-281,295-298,329-332`, which the ban does NOT cover. Do not treat this row as wholly closed to AI work, and do not treat the banned half as actionable | P3 | open — latent; no production path reaches it | (1): any mesh with `mSuggestHomologies` forced false; (2): the `tests/homology/` annulus built with `aComputeConnectivities = false`, then `reduce_complexCCR` | no |
| DR-207 **[CODE]** **[P]**  | homology / fem/maxwell / docs ( files open to AI ): **gaps in the cut pipeline found by a read-only review of its mathematics.** ( 1 ) `CutFactory::unflag_symmetry_sidesets` lists `AirSymmetry`, `Symmetry`, `FerroSymmetry` and `ConductorSymmetry` but not `BufferSymmetry`, although `Topology`, the field list and `IWG_Maxwell` treat that type like `AirSymmetry` and `doc/input_file_reference.md` offers `buffer symmetry`. The list ( 2025-10-09 ) predates the type ( 2026-04-08 ), so this is an omission; a deck that uses it computes its cut without that plane unflagged. ( 2 ) `CutProcessor::collect_facets` drops an emitted cut edge in 2D when both neighbours lie in the band, in 3D only when both neighbours emit it. The rules differ where two sheets of one cut with the same orientation touch; the 2D rule then removes an edge with a real jump. The two dimensions shared one rule until 2025-06-24; no commit gives a reason for the split. ( 3 ) `MaxwellBoundaryConditionFactory` compares the number of input and output groups, not their sizes, and `suggest_Homology` splits the joined list at half its length: input `[1,2]` with output `[3]` builds the loops from sidesets 1 and 2,3. 3D only. `ElectricalCircuitFactory` joins the groups of a terminal pair the same way and has the same gap. The split is right when the output group has as many sidesets as the input group or one more, and wrong otherwise. ( 4 ) `doc/input_file_reference.md` lacks two rules: the sense of positive current when input and output are the same internal surface ( from the element with the higher id to the one with the lower id ), and that every outer boundary of the φ region needs a sideset. ( 5 ) No stage refuses prisms, pyramids or hexahedra in a φ block by their type: `CutProcessor` sets `mElementType` from the dimension and `max_element_order()` alone, and `CutFactory::check_element_types` has no caller. **Corrected 2026-12-12:** such a mesh is not silently read as tetrahedra. `CutData::determine_cut_case_3d` runs first and knows only the seven tetrahedron patterns; enumerated over all nonzero closed cochains with values −1, 0, 1 on one element, its table rejects every one on a prism ( 86 of 86 ) and a pyramid ( 34 of 34 ) and 486 of 494 on a hexahedron, which is an error exit; no run was made. What is wrong is the message, which blames the generator. **Added 2026-12-13:** the eight hexahedron patterns the table does not reject are read as tetrahedron cases, and `determine_cut_case_2d` reads three edges and tests no type, so a quadrilateral whose first three edges match a triangle pattern is read as a triangle; its coefficient sum is an assert. For those the defect is a wrong cut, not a wrong message. 2D ( quadrilaterals ) not examined. No shipped 3D deck is affected as far as its geometry file shows ( 6 ) `MaxwellFactory::check_thin_shell_block_sides` tests master against slave blocks inside one sideset only. Two adjoining sidesets of one shell whose slave sides lie on opposite faces of the tape pass it, for example when one of them has the wrong sign in the deck; the tape is then torn or left open where they meet. ( 7 ) `CutFactory::duplicate_nodes_on_face_sidesets` marks a whole side curve as open as soon as one of its nodes lies on a side curve of another shell, so nodes on a free part of that rim are duplicated too, and `close_terminal_loop` marks the curve closed without testing that the return pass meets the first. Needs two `thinshell` sections that touch at a rim. ( 8 ) The same function pairs the duplicate of a periodic node through `mThinShellDuplicates( tB->index() )` without testing that the partner `tB` has a duplicate; if it has none, its index is the `gNoIndex` sentinel ( 9 ) In 2D nothing checks that a tape has its two sides in different blocks. `align_thin_shell_facets` and `check_thin_shell_block_sides` run in 3D only ( `tPropagate` in `MaxwellFactory::fix_facet_masters` ). If one block is master side at one facet of a tape and slave side at another, the relink moves the elements on both sides and the tape is not slit; no check refuses this. Which side is master in 2D follows the element ids, so the slit rests on the mesher numbering every block as one id range ( 10 ) `CutProcessor::relink_elements` sizes its bitset buffer from the assumed type ( `TRI3`/`TET4` for `max_element_order() == 1`, else `TRI6`/`TET10` ) and `relink_element` loops over the element's own node count; an element with more nodes than assumed ( cubic simplex, or a non-simplex that got past ( 5 ) ) reads past the buffer, and `Cell` checks the index by assert only ( 11 ) `CutProcessor` allocates its `CutData` with `new` at the start of its constructor, does its work in the same constructor and frees them in the destructor; a failed check inside the constructor throws in a debug build, the destructor then does not run, and a test that catches the error leaks them ( 12 ) thin shell with `edge coating : off` and no fusing ( the default rim ): nothing forces the current through the rim face of a layer to zero, so the layers on one side of a buffer do not keep their current along a free rim. Measured on `examples/tapestack3d_quench` at 1.45 s and 1.65 s ( 330 A, film at up to 1.19 of its critical current at one rim ): along the rim the stream function of the half that holds the film moves by 0.02 to 0.05 A between stations, of about 41 A per tape, irregularly; that of the substrate half is constant to 1e-5 A. The two halves do not exchange current across the buffer. `src/fem/maxwell/doc/side_coating_wall_element.md` §3.1 calls the do-nothing rim "a zero-impedance lateral redistribution path"; that holds between layers on one side of a buffer and not across it, and the document gives no size for the loss ( 13 ) nothing tests the relinked mesh against the generator. `CutProcessor` prunes emitted cut faces that have an edge on fewer than two faces, from every rim that is not on a listed sideset, and stops only when more than a quarter of the faces is pruned. Only the nodes of the faces that are left get a duplicate. A node that then misses its duplicate in some elements and would not have had one in others gives two different jumps on a shared edge; if all such nodes are lost together the jumps agree everywhere and the circulation is wrong, with nothing to see on any edge | P2 | open — filed 2026-12-12; ( 5 ) to ( 9 ) added the same day; ( 10 ) to ( 12 ) added 2026-12-13; **code deferred by Christian ( 2026-12-12 ): no change to the cohomology and cut code before the formal proofs of that pipeline are finished.** Evidence: reviewed, not verified; BELFEM was not run. ( 6 ) to ( 8 ) source trace by two Claude sessions, ( 8 ) raised by Grok; ( 6 ) and ( 7 ) also in a Python model ( ( 6 ) gives 2 or 3 independent cuts where 1 is right, ( 7 ) a terminal chain that is not closed ). No deck with ( 6 ) or ( 8 ) is known; no shipped 3D deck has touching shells, so none reaches ( 7 ). ( 9 ) read by Claude and Grok; in a Python model the four shipped 2D decks with thin shells are slit correctly on Gmsh 4.15.2 meshes, because Gmsh numbers the elements block by block; with the element ids permuted at random almost no tape is. ( 1 ) and ( 3 ) source trace, single voice; ( 2 ) and the current sense in ( 4 ) derived independently by Claude, Codex and Grok; ( 2 ) also in a Python model, where the 3D rule gave a consistent cut in 2400 of 2400 random cases and the 2D rule did not. Grok holds that the 3D rule would be wrong in 2D because the kept edge has cochain weight 0; not accepted, every emitted edge has weight 0. No shipped deck uses `buffer symmetry` or unequal groups. Fix candidates: ( 1 ) one more type in the condition; ( 2 ) flag an element in the 2D branch only when `tCase > 0`, **which is not enough by itself ( 2026-12-13 ):** the 2D sideset builder in `cl_CutData.cpp` flags all elements of the cut, asserts that exactly one neighbour of a thin-cut edge is flagged and takes that one as master, so a kept edge with both neighbours in the band fails the assert in debug and gets `element( 0 )` as master in release; the master must become the element that emitted the edge, with a test through the whole `CutProcessor`. Christian, 2026-12-13: stays open, no code change, until a deck reaches the case; ( 3 ) compare the group sizes beside the existing group-count check, in both parsers; Christian, 2026-12-13: refuse every unequal pair, the wish for unequal groups goes to Gregory; ( 4 ) two sentences, plus `doc/input_schema.yaml` where a rule changes the contract. A plan for ( 1 ), ( 3 ) to ( 6 ), ( 8 ) and ( 9 ) with the findings of one plan-jury round is `todo/cut_pipeline_review_fixes.md`; not implemented. ( 10 ) source trace by Codex, re-read by Claude; ( 11 ) Codex, re-read by Claude ( `core/assert.hpp`: throws where assertions are active, aborts otherwise ), harmless in a run that aborts. ( 13 ) model and Lean, no BELFEM run: with pruning inside the allowance 23 of 82 passing model runs had an edge with two jumps and one lost the current; without pruning none of 7 350 did; in a second model 368 flag sets that lose heads keep equal jumps on every edge and 862 of 878 loops in them carry the wrong sum. The condition under which the relink is right is a theorem ( every node left without a duplicate would have had one in every element around it ). End to end in the model no generated cut passed with a wrong field, so no deck is known to be affected. ( 12 ) is the only item with a BELFEM run behind it: unmodified release binary, serial, two saved states, read from the Exodus files on the rim x = −2 mm of all eight tapes; before the deck's defect switches on, so the size once the film quenches is not known. That a free rim does not conserve current was derived independently by Claude, Codex and Grok from the element; an earlier claim of this review that the two halves are joined at a free rim is refuted by the same measurement. Fix candidates: ( 10 ) covered by the element-type refusal of the plan; ( 12 ) a sentence in the design document now, and a ruling whether the size is acceptable for the default rim; ( 13 ) a setup check after pruning: every node that is the head of a cut edge with coefficient 1 in some element and has no duplicate must be such a head in every element that contains it, and at least one face must be left per cut; or refuse any pruning away from a protected rim | ( 1 ) a periodic-free 3D deck with a `buffer symmetry` plane, cut compared with the same deck under `air symmetry`; ( 2 ) unit test on a 2D cochain with two touching sheets; ( 3 ) a deck with `input terminals : [1,2]`, `output terminals : [3]` must be refused; ( 12 ) run `examples/tapestack3d_quench` to 1.65 s and, per tape, take φ on the two faces of the buffer block and at the air node of the rim along z: lower face minus air must be constant if the film half keeps its current; ( 13 ) a 3D deck whose φ region has an outer boundary without a sideset, so that the cut's rim there is pruned: sum the potential differences of the relinked mesh along a closed edge path around the conductor and compare with the current | no |
| DR-208 **[CODE]** **[P]**  | homology ( **closed core, report to Gregory** ): **six findings from the same review.** ( 1 ) `Cohomology::clean_spfa` adds coboundaries of nodes that lie on a symmetry plane, where the cochain must stay zero; the result is then not closed next to the plane. ( 2 ) `rectify_greedy_sweeps` can report a stall on a generator whose coefficients are already all −1, 0 or 1; the dense fallback then returns a valid but denser representative. ( 3 ) In the output branch of `Homology::suggest_Homology` the terminal curves are added with −1 whatever `tCoeff` is. When input and output are the same surface the boundary term changes its sign and the curve term does not, so the two loops are not opposite if a tape touches that surface ( 4 ) `SimplicialComplex::pGeneralizedCombine` ( chain side ) searches a unit entry with a `while` that tests for the end of the list only afterwards; a boundary list without a live unit entry is read past its end. The cochain twin tests correctly. `CutFactory` does not reach it: its calls need `mSuggestHomologies = false`, and nothing sets that ( 5 ) `SolveInt` ( `fn_Smith.cpp` ) has the test of its second loop inverted: for the rows past the rank it reports failure when the transformed right-hand side is zero and accepts a nonzero one. The loop also runs to the number of columns where it must run over the rows, so a tall system is not tested to the end and a wide one is read past the right-hand side. The source the file names, Kaczynski et al. 2004, Algorithm 3.54, has both the right way round ( 6 ) `SolveInt` reports failure by printing "Failure" and returning an empty matrix. Its two callers, `quotientGroup` in `cl_Cohomology.cpp` and in `cl_Homology.cpp`, do not test the result and read `tv( j, 0 )` from it for every column | P2 | open — filed 2026-12-12; ( 4 ) and ( 5 ) added the same day; ( 6 ) added 2026-12-13; for Gregory, and deferred with DR-207 until the proofs are finished. Evidence: reviewed, not verified; Python models, no BELFEM run. ( 1 ) reached in the model end to end on a spiral coil on its mid-plane: a plane node fired for 4 of 120 and 1 of 30 generators, all five came out not closed. Remedy that worked in the model: tie the plane nodes to one ground node; forbidding them to fire makes the sweeps stall. ( 2 ) remedy: test for unit coefficients before reporting a stall. ( 3 ) source trace plus model; no shipped deck has a tape across an internal terminal, reachability unknown. ( 5 ) read by Claude, Codex and Grok, the book compared on the page; not reached today: both callers ( `quotientGroup` in `cl_Cohomology.cpp` and `cl_Homology.cpp` ) pass independent columns and a right-hand side in their span, the loop is then empty and the result right ( proved for a model of the routine with unbounded integers ). ( 6 ) read by Claude, the unchecked result also named by Codex and Grok in a statement audit; not reached today for the same reason as ( 5 ). Remedy for ( 6 ): test the result and stop with an error. Remedy for ( 5 ): loop over the rows from `t`, fail on a nonzero entry; `tu` starts at zero already | ( 1 ) a spiral conductor on a symmetry plane, 1.75 turns or more, with a closedness check on each generator after cleaning; ( 2 ) unit test with a finished generator; ( 3 ) a closed conductor with a tape through its internal terminal; ( 5 ) unit test: A = ( 1, 0 )ᵀ with b = ( 0, 1 )ᵀ must fail, A = ( 1 0 ; 0 0 ) with b = ( 1, 0 )ᵀ must be solved | no |
| DR-213 **[MIXED]** **[P]** | fem/kernel + fem/maxwell ( thin shell, `edge coating : on` ): **the side-coating wall does not have the resistance of its design.** `ThinShellFactory::create_side_connectors` builds one wall element per rim edge and layer gap. Its two inner unknowns hang on the rim edges of the two levels; its two outer ones get sources only under `mFuseEdgesWhenHavingSideConnectors`, which is `false` in the header and assigned nowhere, and the overload `connect_side_edges( SideLayer *, … )` that would tie them has no caller. With free outer traces the element's least energy for a difference between its two levels is `ρ · x ( 1 + x² ) / ( 1 + 4x² )` with x = width / gap: for a thin wall ρ·w/d, the resistance of the layer's rim face crossed over the wall's width. It grows with the width. `src/fem/maxwell/doc/side_coating_wall_element.md` gives `r′ = ρ_Cu·h_path/t_w`, which falls with the width, and describes the outer traces as tied to the air trace. For the stack of that document the free wall has 0.34 of the tied wall's transfer resistance at the default width ( 20 µm ) and 0.011 at 2.5 µm | P2 | open — filed 2026-12-13. The code facts are read ( the flag, the missing caller, the kernel `K += ρ CᵀC` in `h_side_connector` ). The numbers come from a model of that kernel in exact rationals on the design document's stack, with the levels' rim values prescribed, one resistivity for all gaps and the mass term left out; "resistance" here is the dissipation for that prescribed profile, not a ratio of a voltage and a current taken from a run; the closed form is proved for one element, the growth with the width for a stack of any number of gaps ( machine-checked; the stack statement is not yet read by an auditor ). **No BELFEM run.** Whether a result of a shipped deck changes is not measured: in a run the layers decide the profile. Codex and Grok each derived the one-element formula and the direction blind; the stack's numbers were not audited and nothing was run. With the switch on, the deck `sidecoatings` is on record as having collapsed its time step, so tying is not a one-line repair: first the run below, then a ruling | one straight tape with `edge coating : on` at two wall widths, a current driven from one half to the other across the buffer: the wall's voltage or loss must fall with the width as `r′` does. Rising with the width confirms the row | no |
