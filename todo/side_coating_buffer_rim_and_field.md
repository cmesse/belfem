# No Potential Step Across a Buffer at the Rim of a Tape, and the Right Field in the Wall Over It

**Date:** 2026-12-22
**Purpose:** Close the loss-free current path at the rims of every buffer layer ( DR-207 ( 12 ), DR-213 ( b ) ) and repair the field
over the buffer ( DR-213 ( d ) ). Mechanism in one sentence: at a free rim the two faces of a buffer share one potential, so no
current can run in the buffer, neither along the rim nor into its side face.
**Module:** `src/fem/maxwell`, `src/fem/kernel`, `tests/fem`
**AIs involved:** Claude ( plan ); jury: Codex `gpt-6.3-astra`, Grok `grok-4.7`, Fable
**Savegame 2026-12-23, 15:20 ( machine shut down, nothing committed, HEAD `f4404ae` ).** State of the working tree: the deck-text comparison is replaced by a
record in the mesh ( `Mesh::rim_planes()`, `rim_curves()`, dataset `thinshells/rims` ) and one check on every setup ( `MaxwellFactory::check_buffer_edges` ).
Gates with this state: 19 of 19 suites in release/Blaze and debug/Armadillo ( sandbox, gone after the shutdown ); deck setups NOT run with this state.
Astra ( xhigh ) checked it: its four earlier reproducers are closed, verdict reject with three new findings, verified by source in
`tmp/ai_exchange/review_buffer_rim_delta.md` ( last section ) with four proposed fixes that are NOT applied and need Christian's approval.
**To resume:** ( 1 ) get the decision on the four fixes, above all fix 2, the stored terminal list, which reaches beyond the buffer; ( 2 ) rebuild the sandbox
in `/tmp/belfem_coating` ( rel: `cmake -DUSE_DEBUG=OFF`, dbg: `-DUSE_DEBUG=ON -DUSE_MATRIX_ARMADILLO=ON -DUSE_MATRIX_BLAZE=OFF`; scripts in
`tmp/ai_exchange/savegame_buffer_rim/`: `par.sh`, `full.sh`, `setup2.sh`; after a mutation check `touch` the restored sources, rsync keeps old times );
( 3 ) apply the approved fixes, all suites in both builds, `setup2.sh` on the seven decks ( copy `share/material/superox.hdf5` into `pancake` ), fresh and from
the cache; ( 4 ) Astra once more; ( 5 ) comment check, devlog, campaign page ( DR-207 blocks 1.0, not yet recorded there ), register ( DR-207, DR-213; DR-226 has
items 7 and 8 already ), R5 to R7 below, commit to `devel` without push. Still owed after that: `rutherford`, the long quench comparison old against new.

**Status:** v3 implemented; R1 to R4h done. Nine delta rounds with Astra after the code jury closed the routes through reused mesh files ( R4c ). After the
fifth rejection the concept was second-guessed ( R4d ): measurements, Lean rows and a blind jury on the math ( Astra, Grok, Fable ) keep the rule as it is and
reject "closed on every boundary". After the sixth, seventh and eighth rejection five more deck routes were closed ( R4e to R4g ). The ninth check ( R4h ) found three more decks, none of which reaches a wrong result ( O7 to O9 ); by ruling the audit loop ends there. Committed 2026-12-25, not pushed. Owed: the long quench comparison of R5 with O4, then O1.

**Rulings ( Christian, 2026-12-22 ):** the condition is D = 0 at the rim; it holds for every tape with a buffer, coated or not, always on; the
defect blocks release 1.0.

> **Scope guards:**
> - Not touched: the wall kernel, the cohomology core, the input contract ( no key ).
> - The outer tie of the wall keeps its switch and its default. The default is O1.
> - Second order tapes: O2.

---

## 0. Measured

D = φ_up − φ_low across the buffer at a rim station. D_right − D_left is a net current along the tape that no layer carries.

**Defect** ( release/Blaze; 1 A or 64 A constant, 77 K ):

| case | reference | with buffer, today |
|---|---|---|
| 3D periodic, copper 20 / 1 µm / copper 20, 2 mm wide, uncoated, free or tied walls | 113 µV ( ρL/A of 40 µm copper ) | 0; decay time 6.1 ms, 2.9 ms on a finer mesh, 29 ms for 0.2 µm |
| 2D, same cross section | 28.2 mV/m | 2.6 µV/m at 52 ms |
| 3D periodic, the layers of `tapestack3d_quench`, YBCO power law, Ic 32 A, driven at 64 A | 1.642 mV ( Hastelloy in place of the buffer ) | 0.41 mV at 55 ms, 0.081 mV at 175 ms; 13 to 17 A in the sheet at 55 ms |
| `tapestack3d`, 730 A, below Ic | | 3.8 A in eight sheets, 0.5 % |

So a tape above its critical current loses its voltage and its heat. No shipped quench deck has been run for this; `tapestack3d_quench` took 9.7 h
to 4 s in earlier runs.

**Prototype of the rule** ( hanging the upper rim node on the lower one; own binary in the sandbox ):

| case | result |
|---|---|
| 3D copper, coarse and fine mesh; coated with free walls | 112.815 µV, constant |
| 2D copper | 28.204 mV/m at 100 ms ( Hastelloy: 28.203 ) |
| YBCO at 64 A | 1.642268 mV to 300 ms ( Hastelloy: 1.642255 ) |
| free-wall transfer case, 20 µm | unchanged to 10 digits |
| 3D copper, not periodic, ends at terminals | 112.815 µV, constant ( today: 11 pV at 200 ms ) |
| 3D copper on 4 ranks; from the cache | 112.815 µV, constant |
| `tapestack3d`, 60 ms, coated, free walls | U agrees with today's to 5e-7, no rejected step; the current is only 0.22 A |
| YBCO at 64 A with heating, periodic on 1 and 4 ranks, terminals on 4 | D = 0 at the rim, T_up − T_low = −3.4 µK there: the temperature is not tied |

The prototype finds the rim from the buffer elements and the z range of the tape, not by the search of §2. Tied walls are not measured with it.

---

## 1. Current Behaviour and How It Fails

| Failure | Mechanism | Evidence |
|---|---|---|
| Loss-free current along the rim | the lower and the upper face of a buffer have independent nodes up to the rim, so D is free there. The buffer has magnetic energy and no Joule term | §0 |
| ( b ) loss-free current into the buffer's side face | the circulations of the two rim edges differ by D_i − D_{i+1} | register row |
| ( d ) the wall over the buffer evaluates its resistivity at a field that is none | `compute_h_side_connector`: `mWork = Em * mReferenceCalc->q()`; `Em` holds edge functions, `q()` of a buffer holds six potentials | source read, four readers |
| ( e ) the wall reads its master at the mirrored point on side 2 | `side_connector_xi_eta`, case 2 of both walls: edge 2 runs from node 2 to node 0, the formula runs the other way than in cases 0 and 1 | source read, Astra and Claude; medium-high |

**Literature.** Alves et al. 2022a, §II.B: the nodes and edges of the shell surface are duplicated "except nodes and edges on its lateral
boundaries". That model has no step at the rim. In BELFEM the outer traces have the same property; the buffer inside does not.

**What the rule neglects.** The normal field in the buffer at the rim node, D = −∫h_n dn: about 1.6 mA at 10 mT and 0.2 µm. Inside the tape D stays free.

---

## 2. Design

**Rim rule.** For every buffer layer of a thin shell and every node of a free rim: the upper node gets the lower node as its one source, weight 1.

- *Free rim:* an edge ( 2D: an end node ) that belongs to one facet of this shell and to no facet of a domain boundary ( a sideset without slaves ) and no terminal
  curve in 3D. The test is on the edge, by its original nodes. All stations of such an edge count, also those on a period, symmetry or terminal
  plane. The side curves are not used: `CurveFactory::select_edges` tests the end nodes and drops a rim edge that joins two boundary planes, without a
  message; and 2D has none.
- *Collect, then apply:* the pairs ( lower node, upper node ) are collected in `ThinShellFactory::create`, where the layers and the surface numbering
  still exist, once per station and shell. Shells that share a rim have their own layer nodes, so each gets its own pairs. `MaxwellFactory` applies them on rank 0,
  on a fresh mesh only, periodic or not, after `Periodicity::set_entity_dependencies` and before the save. A loaded mesh has them already.
- *Slave plane:* skipped, by the list of slave nodes and not by "is dependent": the free slave node of a cap has no source, and tying it would close a circle.
  φ_B = φ_A + jump gives D_B = D_A = 0. Where the free pair is a rim node, the expansion leaves a source of weight 0; tested, not removed.
- *Buffers in contact:* all levels of the run hang on its lowest node.
- *Pins:* `find_autopins` runs earlier. A pin that has become an upper rim node moves to its lower node. No abort. ( v2 was wrong: an uncoated tape has no recovery
  sideset. A coated tape one element wide is refused today already and stays refused. )
- *Temperature:* `create_postprocessors` removes these sources before the thermal kernel exists, as for the caps; measured, §0. A thermal factory
  built directly on a mesh skips that step: refuse a mesh with a dependent buffer node there.
- *Buffer as outermost layer:* refuse, before any edge gets sources. Today a release build crashes with a segmentation fault and a debug build stops at
  an assertion ( both run ).
- *Second order:* the factory refuses it already; the rule is first order.

**Files.** The rule is stored in the `.bfm` as hanging nodes. The tag text gets the line `buffer.rim = closed` for every deck with layers, because the tag does not
know which material is a buffer; so every thin-shell cache is rebuilt once. A `.bfm` named directly and a restart dump are judged by the mesh: if it has
buffer layers and the stored text ( the dump: its mark ) lacks the rule, it is refused.

**( d ).** For a buffer master the coefficients in place of `q()` are the circulations of −∇φ along the local edges:

    s_0( φ_0−φ_1 ), s_1( φ_1−φ_2 ), s_2( φ_2−φ_0 ), s_3( φ_3−φ_4 ), s_4( φ_4−φ_5 ), s_5( φ_5−φ_3 )

with the edge signs s of the element. Computed once per element in `prepare_side_connector_frame`, in member scratch.

**( e ).** Exchange the signs in case 2 of both walls ( derived by Fable and Astra from the node order; Grok objects that left and right must sample alike, which the opposite
sense of the two curves answers ). The test on coordinates, both walls, both reversal states, decides before the change.

---

## 3. Ordered Steps

- [x] **R1 — tests of ( d ) and ( e ), then the fixes.** ( d ): potentials with different in-plane gradients on the two faces, a constant added, edge signs of
  both kinds, all three sides, both walls. ( e ): the mapped point equals the wall's own point at two values of ψ. Both must fail before the fix.
- [x] **R2 — the rim rule**, 3D and 2D, with pins, the outermost-buffer refusal and the thermal refusal. The assertion `EXPECT_FALSE( tMaster->is_hanging() )` in
  `test_PeriodicThinShell.cpp` changes to the expected rows.
- [x] **R3 — files**: tag, direct `.bfm`, restart dump, each with a test that an old file is rebuilt or refused. ( after: R2 )
- [x] **R4 — tests of the rule.** ( after: R2 )
  - ( a ) constant current in copper / buffer / copper, 3D periodic, 3D with terminals, 2D: the voltage equals ρL/A after many decay times. Fails today by 100 %.
  - ( b ) the same with walls, free and tied; `TransferVoltageAgainstWidth` unchanged.
  - ( c ) dof rows: D = 0 at every rim node, D free inside, the jump of a cap still free, also with the free pair on the rim. The expected stations come from the geometry, not from the code's list. Two buffers in contact, three tapes,
    from the cache, 2 and 4 ranks. ~~Twisted, solder, ghost~~: setup runs in `SideCoating.*` and `PeriodicThinShell.*`, without a check of the rim stations.
  - ( d ) ~~a half tape on a symmetry plane: no rule on the plane. A tape one element long and one a single element wide.~~
    **Changed by measurement, 2026-12-22.** A half tape on `air symmetry` ( B x n = 0 ) with an open step on the plane lost its voltage like the open rim
    ( 55.0 mV/m with copper in place of the buffer, 0 with the buffer after 100 ms ), so a symmetry plane counts as a rim; the normal field is zero there. On an
    antisymmetry plane the step is a real field and stays open; an imposed transport current is refused there ( ruling
    Christian, 2026-12-22 ). In 3D the cut generation refuses it already.
    A tape one element long and one a single element wide stop in the cut generation today, with or without the rule, so there is no test for them.
  - ( e ) added 2026-12-22: eddy currents in a perpendicular ramp of 0.1 T/s ( 3D, copper / buffer / copper ). On the outer copper faces J has a slope of
    3.779e7 A/m3 with the rule and 3.783e7 with Hastelloy in place of the buffer; the free step inside the tape takes no induced current away.
  - ( e ) the temperature of a rim node is not tied, fresh and from the cache, 1 and 4 ranks.
  - ( f ) the sheet current D_right − D_left is 0.
- [x] **R4b — findings of the code jury**: save of a `.bfm` after the ties are gone refused; tie tag in the dump, symmetry planes compared for a direct `.bfm`;
  empty `layers` and a period plane without facets refused; temperature test on 1, 2 and 4 ranks; pin assertion; 3D half tape. A period plane without
  facets had left the whole period out without a message, for every periodic deck, so the check sits in `PeriodicityFactory::update_periodicity`.
  The refusal at an antisymmetry plane first stopped `tapestack_circuit`: a terminal curve of a tape made of two surfaces runs along both faces of the opened
  shell. The rim search now maps the second face to the first; test with a split tape.
- [x] **R4c — delta rounds ( Astra, 2026-12-24 and 25 )**: edge data in the mesh file in place of a text comparison ( `thinshells/rims` ); terminal record
  ( `nodes/terminals` ), compared where a tape with a buffer has an open long edge ( ruling: buffer decks only, the general case is DR-226 ); fingerprint of
  buffer blocks, ties with source and weight, abstract nodes ( `thinshells/rim_tag`; rulings: add it, extend it ); a named `.bfm` with a buffer and another
  configuration tag is refused ( ruling ); a drive through a curve that is no terminal curve of a tape is refused beside an open edge; a layer whose material
  changed kind since the build is refused on a loaded mesh ( ruling; it crashed before ); two curve keys with one number are refused ( ruling ).
- [x] **R4d — second-guessing ( Christian, 2026-12-25: "step back and rethink", then "measure first", then "jury the math first" )**. Sandbox prototypes,
  removed again; outputs in `tmp/cohomologies/controls/output/buffer_edge/`. Lean: `tmp/cohomologies/lean/CohomologyProofs/BufferEdge.lean`, list
  `tmp/cohomologies/todo/proof_list_buffer_edge.md`.
  - Steady 1 A with D = 0 on every boundary but period planes: 1.00012 of Ohm in twelve cases. Outer field on a half tape: loss within 0.04 % of the present
    rule, but D at the plane 0 against −1.69e-3 A, where the full tape has −1.78e-3 A at its centre.
  - Jury on the math, blind, three seats: the algebra holds; only the two long edges need the tie for the tape's current; on an antisymmetry plane D is
    allowed, so closing it is wrong; zero, not a free constant ( a free constant keeps the flux through the buffer at its start value ). The rule stays.
  - A terminal curve along a symmetry plane removed the ties there ( Astra, fifth report, reproduced ): refused in `collect_buffer_rims` ( ruling:
    keep the rule, finish ). Tests for equal terminal counts with another curve, a circuit drive, and the curve on the plane.
- [x] **R4e — Astra's sixth report ( 2026-12-25 )**: its three earlier findings closed; two new ones, both reproduced in the sandbox, class "a deck
  with a curve that no condition uses". Rulings ( Christian ): refuse, and apply the reload fix with the three tests.
  - A declared curve along a long edge inside the mesh took the tie from that edge ( 8 tied stations of 15 fell to 4 ): `collect_buffer_rims` refuses a
    declared-curve edge that is an edge of a side curve; a terminal of a tape with a buffer lies on the outer boundary. `pancake` and `corc_twolayer`:
    every sideset that holds a declared curve is one-sided ( checked on the meshes ). Dropped prototype: "only driven curves are terminals" would take
    the terminal status from the tape ends of `tapestack3d`, `tapestack3d_quench` and `pancake`, which drive solid terminals.
  - A build with a `background` block on a symmetry plane and a curve on it, reloaded without the block, passed the refusal of the fresh build: planes
    that hold only terminal curves are recorded as `RimEdge::Terminal`; a reload is refused if such a plane is a symmetry plane then.
  - Tests: `CurveInsideTheMeshIsRefused`, the background build and reload, the second of two shells, duplicate curve numbers in 2D, the same terminals
    in another order. Breaks n12 to n17.
  - Found on the way: the deck setups ran their second leg as a warm restart, not as a cold reload of the cached mesh; script repaired.
- [x] **R4f — Astra's seventh report ( 2026-12-25 )**: the two findings of the sixth closed, no shipped deck newly refused; two new decks, both reproduced,
  Astra's own class "built only to pass the check". Ruling ( Christian ): apply both, then check 8.
  - 2D: a curve over sidesets of two shells ( `1 : 10, 15` ) belongs to the shell of its first sideset, so a buffered tape with an open edge was driven
    through it unrecorded. `ThinShellFactory` now gets the declared curves; a curve of another shell with two or more nodes on an open tape is recorded as open.
  - 3D: a long edge of one element has both ends on the caps and is no side-curve edge ( `select_edges` tests the end nodes ), so the guard of R4e missed a
    declared curve on it ( 4 tied stations of 8 fell to 2; such a mesh does get through the cut generation ). The guard now uses the plane loop's own notion: every
    boundary edge of a declared curve must lie in a facet of a typed one-sided sideset. Mesh `soldered_tapes_one_cell_tet4`.
  - Test: the two sidesets of the symmetry plane one at a time. Breaks n18 to n21.
  - The counter "reused" of the deck script read a line that is printed in verbose mode only. The second leg did load the cached mesh all along ( no cuts
    created, `.bfm` not rewritten ); the note in R4e holds only for the warm start that came on top.
- [x] **R4g — Astra's eighth report ( 2026-12-25 )**: the findings of the seventh closed, no shipped deck newly refused, no further drive of an open tape
  found; one new deck ( medium confidence, class "built only to pass the check" ), reproduced. Ruling ( Christian ): apply, then check 9.
  - A periodic slave takes its step from its master, and `close_buffer_rims` skips it. With a symmetry declared on part of one side only
    ( `periodic_two_tapes_tet4`, sidesets 61 and 145 ) a rim node at one end of the period has a partner that is no rim node, and the tie is lost.
    `check_rims_over_period` refuses a periodic pair of which one node is a rim node and the other is not.
  - "A curve runs along an open tape of another shell" is decided by a step with both ends on that tape, not by two shared nodes.
  - Breaks n20 ( new pattern ), n22, n23. `pancake` of the gate run before was stopped by the harness for low memory; the gates now run one after the other.
- [x] **R4h — the ninth check ( 2026-12-25 )**: the full check with `gpt-6.3-astra` was stopped three times by the vendor's safeguard
  ( `codex_error_info: "cyber_policy"`, after 23, 49 and 34 tool calls, no report; the third brief explained the project ). Split by invariant it came
  back: period check, approve with changes; curves, reject. The full brief with `gpt-6.2-astra` ( retired model, Christian's suggestion ) was not stopped:
  reject. All three: the eighth report's finding is closed, no shipped deck is refused. Their three decks were run and none gives an accepted drive or a
  missing tie ( O7 to O9 ). Ruling ( Christian ): close the test gaps, then commit; this replaces "until Astra approves".
  - Tests: the period mismatch with the tie at the master end only ( break n24, a check in one direction ). No deck separates "a step along the tape" from
    "one shared node": a curve of one shell that meets the tape of another in one node is refused before, "found 1 tip nodes"; the break n23 is dropped.
- [ ] **R5 — gates**, sandbox: all suites in both builds; YBCO at 2 Ic against the Hastelloy reference; `tapestack3d` to 1 s; setup of all eight example
  decks with a buffer; a tape without a buffer: `.bfm` content as before, except the tag. A shipped quench deck to its transition, old against new, is long ( hours ) and runs last.
- [ ] **R6 — documents**: design document, thin-shell guide, register, devlog. Results of every deck with a buffer change; say so in the release notes.
  Interim result 2026-12-27, `tapestack3d_quench`, uncoated, old code against new, same deck ( energy test off in the new run ); both runs have ended:

  | t in s | I in A | U new in V | U old in V |
  |---|---|---|---|
  | 5.0 | 1000 | 2.10e-6 | 2.03e-6 |
  | 6.0 | 1200 | 8.06e-6 | 4.87e-6 |
  | 6.5 | 1300 | 6.86e-5 | 1.25e-5 |
  | 6.7 | 1340 | 8.34e-4 | 1.61e-5 |
  | 6.75 | 1350 | 1.18e-2 | 1.70e-5 |
  | 9.4 | 1880 | - | 2.39e-5 |
  | 10.0 | 2000 | - | 2.25e-5 |

  The new run has a thermal runaway: T_max 80.3 K at 6.725 s, 89.2 K at 6.759 s. There the timestep fell from 0.24 ms to the minimum of 0.1 ns, the PETSc
  solve of the temperature failed 8 times in a row, and the run stopped at 6.7594 s. The old run reaches 10 s and 2000 A without a quench, T_max 79.3 K. Cause of the collapse,
  as of 2026-12-27: the magnetic Newton iteration cycles ( -86 dB, back to -69 dB, same numbers again ) at fixed temperature, at every timestep. Leading
  suspect: `resistivity type : piecewise` jumps at J3 when n < 4 ( 23 to 65 % of rho_n below, 100 % above ), and `sp-ap.hdf5` falls below n = 4 from
  about 88.4 K at 0.3 T. Found by Claude and, independently, by Astra; not proven, no point was seen crossing J3 yet. Two restarts from 6.75 s are to
  decide ( `/tmp/belfem_coating/quench/knot`: original law with a log of the points near J3; `join`: law made continuous below n = 4 ). A restart with
  `riva` diverged from the first step and was stopped; it decides nothing. Separate defect, reproduced with a 60 x 60 matrix: the serial PETSc wrapper
  stays bound to the first matrix it was given ( `PETSC::link_matrix()` ), so the thermal Newton solves with the Picard matrix, and changed values are
  not announced to PETSc; probable cause of the last eight failures.

  Rims, 2026-12-28, from the tangential H at the layer levels of the saved fields ( nodal averages ). Totals over the eight tapes at mid length, A:

  | t in s | I | buffer, old | buffer, new | below the buffer, old | below, new |
  |---|---|---|---|---|---|
  | 5.0 | 1000 | 17.6 | 1.7 | 0.1 | 0.0 |
  | 6.5 | 1300 | 83.1 | 1.9 | 1.1 | 3.7 |
  | 6.7 | 1340 | 114.9 | 2.1 | 1.4 | 40.3 |

  In the old code the insulating buffer carries up to 9 % of the current ( up to 45 A in the defected tape at 6.7 s ); the new code leaves 0.2 %, of either
  sign, the size of the averaging error. New code, exchange over the bare rims: under 0.01 A per tape at 5 s, 1.0 A into the substrate side of the defected
  tape at 6.5 s, 9.3 A at 6.7 s ( 11 A in its neighbour ). The substrate side of the defected ( topmost ) tape faces air, so its 9.3 A can only come over the
  rims. What a run with insulating rims would give was not computed.
- [ ] **R7 — O1**, then DR-213 can be struck; DR-207 ( 12 ) with R5.

## 4. Open Questions

- **O1 — tied walls as the default ( Christian ).** Not needed for the rim rule.
  2026-12-28, Christian: leans to tied, but unphysical oscillations of J count as much as the wrong trend of the resistance. Both are to be measured, tied
  against free, on the coated decks before the default changes.
- **O2, O3 of v2** are settled: second order is refused today; tapes with terminals are measured.
- **O4 — what a bare rim means ( Christian ).** With the tie, a 3D rim without coating joins the conductors on the two sides of the buffer at no
  resistance: transfer box, uncoated, 1 A, 19.2044 µV, the leads alone ( coated 10 µm: 19.9245 free, 21.1975 tied ). All three seats: nothing in the code
  opposes it; before the tie the free step took the difference up ( no exchange in sound states, 2.67 A of 112.7 A at a defect ). `tapestack3d_quench` is
  uncoated and expects its sharing through the solder. Ruling 2026-12-25: measure first, in the long quench comparison of R5 read the current that changes
  sides at the rims of `tapestack3d_quench`, old code against new; then decide. An insulating rim needs u = l = g + κ per rim, one κ free per tape, and
  equal rim circulations on the levels between conducting layers ( `mFuseEdges`, off ). Side connectors stay opt-in: decks run without them in every case.
  **Ruled 2026-12-28 ( Christian ): a bare rim joins both sides without resistance; document it in the thin-shell guide and the input reference.**
- **O5 — symmetry plane, 3D ( Fable, inferred, not run ).** The tie leaves the common value of the two buffer faces free along the plane edge
  ( `BufferSymmetry` is assigned nowhere, so no Dirichlet value reaches the layer nodes ), a bridge the full tape does not have at its centre. Control: 3D half
  tape on a symmetry plane against the full tape, with a defect or a transfer. No shipped deck with a buffer declares a symmetry plane.
- **O6 — open edge on one patch, drive on the patch that continues it over a period ( Astra, unknown ).** `collect_buffer_rims` joins tapes by surface
  connectivity before the period; `TapesThatSwapPlacesAreTied` has such a topology. Not established whether the cut and terminal code admits the drive.
- **O7 — an unused curve on an antisymmetry plane hides the open edge in the record ( Astra 6.3, run ).** `half_tape_tet4`, antisymmetry on 35 and 54,
  `3 : 35 @ 31`: the curve's edges leave the edge map before the open tapes are marked, so the planes are stored as terminal planes and curves 1 and 2 as
  closed. Not reached: the driven fresh deck is refused by the cut generation with and without the curve, and a reused mesh under a deck with a curve
  condition has another stamp. Two rules were tried on paper and refuse valid decks ( every declared curve of a driven tape used by a condition: the 2D
  decks with an input curve only; per shell: a shell with several tapes ). The code cannot tell an end from a long edge on such a plane without the deck.
- **O8 — an outer boundary without sidesets ( Astra 6.2, run ).** A half tape whose plane x = 0 has no facets is tied there as at a real edge. The driven
  deck is refused by the cut generation, "Thin cut 0 is empty". What such a boundary means for the field was not looked at.
- **O9 — a declared curve across the inside of a tape ( Astra 6.2, run ).** `3 : 46 @ 37` on `periodic_two_tapes_tet4` follows a line that two patches
  share; it is accepted and takes no tie ( 36 of 54 pairs tied with and without it ). The refusal of a curve inside the mesh covers boundary edges only.
- Not re-checked on a reused mesh: the period check ( the fingerprint holds single-source nodes; no committed version writes such a file ).
- Recorded, as designed or latent: the typed periodic enumerators ( `AirPeriodic`, … ) would count as open if a sideset ever carried one, none does; an edge
  on two planes is classified by the open or the period plane over the symmetry plane; a bulk drive beside an open edge only warns.

## 5. What Would Refute This Plan

- A physical case in which D ≠ 0 at a free rim matters: a conductor that connects the two faces around the rim is the coating, where D = 0 still holds.
- A zero pivot or a lost pin on any example deck with a buffer.
- `tapestack3d` below Ic changes by more than the sheet current explains.

## 6. Definition of Done

R1 to R6 ticked; DR-207 ( 12 ) settled; DR-213 struck after O1.
