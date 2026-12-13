# Cut Pipeline: Fixes From the Review of Its Mathematics (DR-207, Open Files)

**Date:** 2026-12-13
**Purpose:** Close the items of DR-207 that lie in files open to AI: one omission in the symmetry
list of the cut factory, four setup checks that refuse an input the pipeline misreads, one rule of the
2D thin cut that differs from the 3D rule, and two missing rules in the input reference. Each code
step is one small hunk with its own test.
**Module:** `src/homology` ( `cl_CutFactory`, `cl_CutProcessor`, `cl_CutData` ), `src/fem/maxwell`
( `cl_MaxwellBoundaryConditionFactory`, `cl_MaxwellFactory` ), `doc/input_file_reference.md`
**AIs involved:** Claude ( plan ), Codex and Grok ( plan jury, code jury )
**Status:** PLAN, audited once ( Codex gpt-6.3-astra, Grok grok-4.7, 2026-12-13 ) and revised; the
revision is not re-read by an auditor. **Not implemented.** Christian approved R1 to R4 and R6 on
2026-12-13 and then ruled the same day that the session which wrote this plan does not fix the
cohomology code; it documents and reports. The plan is the handover for whoever implements it: the
decisions O1, O6 and O7 stand, the code steps need a new approval of the edits. R8 stays open in
the register ( D1 ).

> **Scope guards:**
> - **The cohomology core is not touched** ( `cl_Cohomology`, `cl_Homology`, `cl_SimplicialComplex`,
>   `cl_Chain`, `cl_Cochain`, `fn_Smith` ). DR-208 stays a report for Gregory. Where a defect sits in
>   the core, this plan refuses the input in an open file and says so.
> - `cl_MaxwellFactory.*` is being edited for DR-212; R5 and R7 start after that commit.
> - No change to a deck, a mesh file or material data.
> - Item ( 7 ) of DR-207 ( two thin shells that touch at a rim ) is not planned here, see O2.

---

## 1. Current Behaviour and How It Fails

All claims are from reading the source and from exact Python models outside BELFEM. BELFEM was not
run for any of them. Confidence is given per row.

| # | DR-207 | Failure | Mechanism | Evidence |
|---|---|---|---|---|
| F1 | ( 1 ) | A `buffer symmetry` plane is not taken out of the complex | `CutFactory::unflag_symmetry_sidesets` tests `AirSymmetry`, `Symmetry`, `FerroSymmetry`, `ConductorSymmetry`; `BufferSymmetry` is missing | `cl_CutFactory.cpp`, token `unflag_symmetry_sidesets`; high that the type is missing, medium that a deck needs it ( none shipped uses the key ) |
| F2 | ( 3 ) | Input `[1,2]`, output `[3]` builds the loops from sidesets 1 and 2,3 | `MaxwellBoundaryConditionFactory::create_conditions` compares the number of groups only and joins input and output into one list; `Homology::suggest_Homology` splits that list at half its length | `cl_MaxwellBoundaryConditionFactory.cpp`, token `same number of input and output terminals`; `cl_Homology.cpp`, token `aTerminals(i).size()/2`; high |
| F3 | ( 5 ) | A prism, pyramid, hexahedron or quadrilateral in a φ block is either refused with "Inadmissible cut edge pattern", which blames the generator, or **read as a simplex**: the tables read edges 0 to 2 ( 2D ) or 0 to 5 ( 3D ) and test no type | `CutProcessor` takes `mElementType` from the dimension and `max_element_order()`; `CutData` runs the triangle or tetrahedron table on every element; `CutFactory::check_element_types` has no caller and tests uniformity only | `cl_CutProcessor.cpp`, token `mElementType(`; `cl_CutData.cpp`, tokens `determine_cut_case_2d`, `Inadmissible cut edge pattern`; high for the mechanism; which patterns pass was enumerated in 3D ( 8 of 494 on a hexahedron ), named by example in 2D |
| F4 | ( 6 ) | Two adjoining sidesets of one shell with slave sides on opposite faces of the tape pass the check | `MaxwellFactory::check_thin_shell_block_sides` compares master and slave blocks inside one sideset | `cl_MaxwellFactory.cpp`, token `check_thin_shell_block_sides`; medium ( source trace and model, no deck known ) |
| F5 | ( 2 ) | In 2D an emitted cut edge is dropped when both neighbours lie in the band; where two sheets of one cut with the same orientation touch, an edge with a real jump is lost | `CutProcessor::collect_facets`, 2D branch, flags every element of the cut; the 3D branch flags an element only when it emits a face ( `0 < tCase && tCase < 5` ) | `cl_CutProcessor.cpp`, token `remove self canceling edges`; medium ( three independent derivations, model: 3D rule consistent in 2400 of 2400 random cases, 2D rule not; no deck known that reaches it ) |
| F6 | ( 8 ) | The periodic partner of a tape node is looked up without a test that it has a duplicate | `CutFactory::duplicate_nodes_on_face_sidesets` indexes `mThinShellDuplicates( tB->index() )`; without a duplicate the index is the `gNoIndex` sentinel | `cl_CutFactory.cpp`, token `mThinShellDuplicates( tB->index() )`; medium, reachability unknown |
| F7 | ( 9 ) | In 2D nothing refuses a tape whose two sides are not in different blocks at every facet | `align_thin_shell_facets` and `check_thin_shell_block_sides` run in 3D only ( `tPropagate` in `MaxwellFactory::fix_facet_masters` ) | `cl_MaxwellFactory.cpp`, token `tPropagate`; medium; the four shipped 2D decks are slit correctly in the model because Gmsh numbers elements block by block |
| F8 | ( 4 ) | Two rules are not written down | sense of positive current when input and output are one internal surface ( from the element with the higher id to the one with the lower id ); every outer boundary of the φ region needs a sideset | `doc/input_file_reference.md`, terminals section |

**Bottom line:** one omission, one rule that differs between 2D and 3D without a recorded reason, and
five inputs that are misread or crash without a message that names the cause.

## 2. Approach

Refuse at setup, with `BELFEM_ERROR`, in the open file that first sees the input. Setup code runs
once, so the message survives a release build. Each refusal names the entity ( block, sideset,
element id ) and the rule.

Rejected: supporting unequal terminal groups ( F2 ) by passing the split index to
`suggest_Homology`. That changes the core. See O1.

## 3. Steps

- [ ] **R1** ( F8 ) `doc/input_file_reference.md`: the rule that every outer boundary of the φ region
  needs a sideset, in one wording with the paragraph DR-212 adds on the conductor boundary. The
  sentence on the sense of positive current for one internal surface waits for O5. Place: section 8
  `topology`, directly behind the paragraph that begins "A conductor's boundary must have elements in
  the mesh file" ( DR-212 ). That check, `MaxwellFactory::refuse_uncoupled_conductor_facets`, covers
  conductor against air, buffer and ferro, not outer boundaries. A new test mesh with a bulk conductor
  needs line or surface elements between conductor and air, or that check refuses it. Codex language
  sweep. No jury round owed.
- [ ] **R2** ( F1 ) `CutFactory::unflag_symmetry_sidesets`: add `DomainType::BufferSymmetry` to the
  condition. A buffer symmetry plane is a φ boundary with φ = 0 like an air symmetry plane
  ( `cl_Topology.cpp`, token `case DomainType::BufferSymmetry`; `cl_MaxwellFactory.cpp`, token
  `Phi symmetry corresponds to a constant phi` ), so the step changes the cut of a deck that has one.
- [ ] **R3** ( F2 ) one size test for a pair of terminal groups, used by **both**
  `MaxwellBoundaryConditionFactory::create_conditions` and `ElectricalCircuitFactory`
  ( token `same number of input and output terminals` in each ), before the lists are joined, for
  the terminal and the curve keys. Which sizes are refused is O1. Same step: the rule in
  `doc/input_file_reference.md` ( terminals and circuit sections ) and `doc/input_schema.yaml`.
- [ ] **R4** ( F3 ) one pass over all elements of the φ blocks **before the complex is built**
  ( `CutFactory`, before `SimplicialComplex` is created, and before `CutProcessor` allocates ):
  refuse every element whose type is not one of `TRI3`, `TRI6` ( 2D ) or `TET4`, `TET10` ( 3D ), and a
  mesh whose φ blocks mix orders, since `CutProcessor` assumes one type. Message: element id, type,
  block. `check_element_types` is replaced by this pass.
- [ ] **R5** ( F4, after DR-212 ) a check of the final orientation, **after
  `flip_thin_shell_sidesets` and before `create_cuts_sub_master`**: for two facets of one
  `thinshell` section that share an edge and lie in different sidesets, the windings must agree
  ( `mesh::check_facet_orientation` ). The facet-to-facet connectivity of `fix_facet_masters` is
  reset by then, so the step either keeps it until after the flip or finds the pairs through the
  shared edge. An edge with three or more facets of the shell is skipped. Tests: unsigned, one
  sideset flipped, both flipped, a flip that repairs a wrong mesh orientation.
- [ ] **R6** ( F6 ) `CutFactory::duplicate_nodes_on_face_sidesets`: test that the periodic partner of
  a duplicated tape node is in the duplication set, before the indices are reset and before
  anything is allocated. Hardening; no input is known that reaches it.
- [ ] **R7** ( F7, after DR-212 ) move the call of `check_thin_shell_block_sides` out of the
  `tPropagate` condition so that it runs in 2D, and run it again after `flip_thin_shell_sidesets`
  in both dimensions.
- [ ] ~~**R8** ( F5 ) flag an element in the 2D branch of `collect_facets` only when it emits.~~
  **On hold, see D1.** The 2D sideset builder depends on the present rule.

## 3a. Defects of the Plan Found by the Jury

- **D1 ( CRITICAL for R8 ).** Found by Codex, confirmed by Claude in the source. The 2D branch of the
  sideset builder in `cl_CutData.cpp` flags all elements of the cut and takes as master of a
  thin-cut edge the one neighbour that is flagged ( token `Invalid cut pattern`: an assert that
  exactly one is ). An edge kept with both neighbours in the band, which is what R8 produces, fails
  that assert in debug and takes `element( 0 )` in release, whichever emitted it. R8 therefore needs
  a second change ( the master of a kept edge is the element that emitted it ) and a test through
  the whole `CutProcessor` constructor: master, duplicated end nodes, sign of the jump, both
  orders of the neighbours, and a pair that does cancel. Not planned further until O6 is answered.
- **D2 ( HIGH ).** Found by both. R5 as first written tested before the deck-signed flip. Fixed in R5.
- **D3 ( HIGH ).** Found by both and pre-registered. R3 covered one of two parsers. Fixed in R3.
- **D4 ( HIGH ).** Found by Codex. A matching `.bfm` next to the mesh skips the cut computation, so a
  before-and-after comparison can compare two cached meshes. Fixed in G3; O7.
- **D5 ( LOW ).** Found by Codex. `CutProcessor` allocates `CutData` with `new` in its constructor
  and frees in its destructor; an error thrown in between leaks in the tests that catch errors.
  The existing errors there do the same. R4 avoids adding one by running before the allocation.

## 4. What Could Break

| Step | Risk | Guard |
|---|---|---|
| R2 | a deck with `buffer symmetry` gets another cut | intended; none shipped; gate G2a |
| R3 | a deck with unequal groups that is read correctly today is refused | O1 decides; none shipped |
| R4 | a deck with quadrilaterals or other elements in a φ block that runs today is refused | such a deck is read as triangles or tetrahedra today; no shipped `.geo` recombines a φ surface as far as read |
| R5, R7 | a correct deck refused | tests with the block layout of the shipped tape decks; all shipped thin-shell decks must still start |

R2 and R4 change results or admit fewer inputs, not only R8.

## 5. Gates

Christian runs builds and tests. Nothing below has run.

- **G1** compile both backends, `make check-fast`.
- **G2** refusal tests: R3 in `tests/fem/test_AdmissionRefusals.cpp` and
  `tests/circuit/test_TerminalPairGroups.cpp` ( factories built from a deck section, no mesh ).
  R4 to R7 need a small hand-built mesh each; serial, since the other ranks wait in a barrier
  during cut construction.
- **G2a** for R2: a 3D deck without periodicity with one `buffer symmetry` plane; its cut is compared
  with the same deck under `air symmetry`.
- **G3** every shipped deck with a thin shell or a cut starts and gives the same cut sidesets as
  before. Both runs from a fresh mesh: no `.bfm` beside the `.msh`.
- **G4** `scripts/check_comments.py` on the touched paths; `scripts/check_doc_claims.py` after R1.

## 6. Open Questions

- **O1** RESOLVED 2026-12-13 → refuse every B ≠ A ( decided 2026-12-13, Christian ); the wish for
  unequal groups goes to Gregory with DR-208. Unequal terminal groups. The core splits the joined list at half its length. With A input
  and B output sidesets that is right for B = A and for B = A + 1 ( found by Grok ), wrong
  otherwise. Choices: refuse every B ≠ A; refuse only what is misread ( B ≠ A and B ≠ A + 1 ). A
  general split is a change to the core and goes to Gregory.
- **O2** DR-207 ( 7 ), touching shells: not planned, needs a rule for a shared rim.
- ~~**O3**~~ RESOLVED 2026-12-13 → both elements of a tape facet are on the facet in
  `fix_facet_masters`; the per-sideset block check needs no propagation ( Codex, Grok, Claude ).
- ~~**O4**~~ RESOLVED 2026-12-13 → a buffer symmetry plane is a φ boundary ( all three ).
- **O5** The sentence on the sense of positive current when input and output are one internal
  surface. `reorient_generators` multiplies every generator by −1 afterwards, and for a tape on
  that surface the core is wrong ( DR-208 ( 3 ) ). Write it for bulk terminals only, or wait for
  Gregory?
- **O6** RESOLVED 2026-12-13 → leave open in the register and correct the row's fix candidate; no
  code change ( decided 2026-12-13, Christian ). R8. No deck is known that reaches the case ( two sheets of one cut with the same
  orientation that touch, 2D ). The fix is two coupled changes and a test through the whole
  processor. Do it, or leave the row open in the register?
- **O7** RESOLVED 2026-12-13 → leave the tag; the devlog and the gate say that a `.bfm` must be
  deleted to get the new cut ( decided 2026-12-13, Christian ). A `.bfm` written before these fixes is reused afterwards, because its tag holds the deck
  settings and no revision of the cut pipeline. Leave it, or add a revision to the tag?

## 7. Records

DR-207 in `todo/debt_register.md`. Models and derivations: the cohomology review, reports 3, 4 and 8
of that campaign. Exchange slug: `review_cut_pipeline_review_fixes`.
