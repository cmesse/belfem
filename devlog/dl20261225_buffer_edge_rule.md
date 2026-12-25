# No potential step across a buffer at the long edges of a tape: the rule, its guards, nine audit rounds, a vendor filter

**Date:** 2026-12-25 ( work of 2026-12-22 to 2026-12-25 )
**Purpose:** Close the loss-free current path at the long edges of every buffer layer ( DR-207 ( 12 ), DR-213 ( b ) ) and
repair the field the coating wall reads over a buffer ( DR-213 ( d ), ( e ) ).
**Module:** `src/fem/kernel` ( `ThinShellFactory`, `fn_buffer_rim`, `FEM_Calculator`, `FEM_Controller` ), `src/fem/maxwell`
( `MaxwellFactory`, `fn_mesh_config_tag` ), `src/fem/thermal`, `src/mesh` ( mesh file, periodicity ), `tests/fem`
**AIs involved:** Claude Fable 5.2 ( plan, code, tests, measurements, Lean ). Plan jury and code jury: Codex
`gpt-6.3-astra` ( medium, high, then xhigh ), Grok `grok-4.7`/high, Fable ( Claude agent ). Delta rounds on the fixes,
one seat: `gpt-6.3-astra`/xhigh, eight full reports; the ninth as two split tasks of `gpt-6.3-astra`/xhigh and one full
report of `gpt-6.2-astra`/xhigh ( retired model ). Jury on the mathematics, blind: `gpt-6.3-astra`/xhigh, `grok-4.7`/high,
Fable ( fresh Claude agent ). Language sweeps: `gpt-6-luna`/medium, eight.
**Status:** Committed to `devel`, not pushed. DR-207 ( 12 ) and DR-213 stay open: the comparison old against new on a
shipped quench deck through its transition is owed, with it the ruling on the bare 3D edge ( O4 ); DR-213 waits for the
default of the tied walls ( O1 ). O5 to O9 recorded open. The audit loop ended by ruling after the ninth check, with
verdicts approve with changes, reject, reject, on findings that reach no wrong result.
**Verification:** Sandbox `/tmp/belfem_coating`, release / Blaze and debug / Armadillo, built with `-Werror`: `ctest` 19 of 19
in both on the final source of `src/`; after the last change, which touched the test file only, `BufferRim.*` 17 of 17
in both. 23 deliberate breaks of the new code each failed the intended test. Seven shipped decks set up fresh and from
the cached mesh, two steps each, no error. Static only: the cut code, MPI above the suites' two and four ranks. Not run:
a quench deck through its transition.
**Literature References:** Alves et al. 2022a, §II.B ( the shell's nodes and edges are duplicated "except nodes and edges
on its lateral boundaries" ).
**Exchange:** `tmp/ai_exchange/review_buffer_rim_code*.md`, `review_buffer_rim_delta*.md`, `review_buffer_rim_fix2…fix9_codex.md`,
`sweep_buffer_rim_docs…docs8.md`; mathematics: `tmp/cohomologies/tmp/ai_exchange/buffer_edge_r1_*.md`.
Plan: `todo/side_coating_buffer_rim_and_field.md`.

## Summary

D = φ_up − φ_low is the step of the scalar potential across a buffer layer at a station of the tape. The two faces of a
buffer had independent nodes up to the long edge, so D was free there, and D_right − D_left is a net current along the
tape that no layer carries: magnetic energy, no Joule term. A copper / buffer / copper tape at 1 A lost its whole voltage
( 113 µV to 0, decay time 6.1 ms at a 1 µm buffer, 29 ms at 0.2 µm ); YBCO driven at 2 Ic fell from 1.642 mV to 0.081 mV
in 175 ms; `tapestack3d` at 730 A held 3.8 A in its eight sheets. Coating walls, free or tied, did not prevent it.

**The rule ( Christian, 2026-12-22 ): D = 0 at the long edge, for every tape with a buffer, coated or not, always on.** The
upper node of a buffer at an edge station takes the lower node as its one source. With it the copper tape holds
112.815 µV, 2D 28.204 mV/m, YBCO at 64 A 1.642268 mV ( Hastelloy in place of the buffer: 1.642255 ).

What the rule had to learn after the first version:

| boundary of the tape | step D | why |
|---|---|---|
| long edge inside the mesh | tied | the rule |
| symmetry plane ( B × n = 0 ) | tied | a half tape with an open step on the plane lost its voltage like an open edge ( 55.0 mV/m to 0 ) |
| antisymmetry plane, any other typed one-sided plane | free; a driven tape there is refused | the normal field is real there. Probe in an outer field: −1.69e-3 A at the plane, −1.78e-3 A at the centre of the full tape |
| period plane | periodic | the jump of a cap is common to both nodes |
| inside a declared terminal curve ( 3D ) | free | the terminal feeds the layers |
| untyped sideset | ignored | a cut, which may end at an edge |

## What landed

- **Edge search and tie**: `ThinShellFactory::collect_buffer_rims` ( stations, plane kinds, open tapes ),
  `mesh::close_buffer_rims` ( the tie, the slave plane of a period is skipped by the slave list ), `fn_buffer_rim.{hpp,cpp}`.
  Pins that became upper nodes move to the lower node. A buffer as outermost layer is refused ( it crashed before ). The
  temperature is not tied; a thermal factory built directly on a mesh with tied buffer nodes is refused.
- **( d )** the wall over a buffer master reads the circulations of −∇φ along the local edges in place of `q()`, which for a
  buffer holds six potentials; **( e )** the wall read its master at the mirrored point on side 2 of both walls.
- **Record in the mesh file** in place of a comparison of deck text: plane kinds and curves ( `thinshells/rims` ), the ordered
  terminal list ( `nodes/terminals` ), a fingerprint of buffer blocks, ties with source and weight, and abstract nodes
  ( `thinshells/rim_tag` ). `MaxwellFactory::check_buffer_edges` runs on every setup, fresh or loaded. The stamp gets
  `buffer.rim = closed`, so every thin-shell cache is rebuilt once; a named `.bfm` and a restart dump without the rule are
  refused.
- **Refusals, each with a test** ( `tests/fem/test_BufferRim.cpp`, 17 tests ): a current, voltage or circuit through a tape
  with an open long edge; a drive through a curve that is no terminal curve of a tape, beside an open edge; a reused mesh
  whose plane kinds, terminals ( also in another order ), ties or buffer blocks differ; a named `.bfm` with a buffer and
  another stamp; a layer whose material changed between conductor and insulator since the build ( it crashed before:
  segmentation fault in release ); two curve keys with one number; a terminal curve on a symmetry plane; a declared
  curve along a long edge inside the mesh; a mesh built while a `background` block overrode the symmetry of a plane
  that holds a terminal curve; a curve of one shell that runs on along the open tape of another; a period whose two ends
  disagree on where the step is tied ( `mesh::check_rims_over_period` ).
- **Found on the way and fixed**: a period plane without facets left the whole period out without a message, for every
  periodic deck ( `PeriodicityFactory::update_periodicity` ). A terminal curve of a tape made of two surfaces runs along
  both faces of the opened shell; the search maps the second face to the first ( it first stopped `tapestack_circuit` ).

## The audit rounds

Plan jury and code jury ( three seats ) gave the first set of fixes ( R4b in the plan ). Then Astra alone checked each
fix round ( first report: `review_buffer_rim_delta_codex.md` ) and rejected eight times; the ninth check is the section below. Its findings never touched the rule. All went at the guards: the code has no
geometric notion of "long edge", "end" or "plane kind", it reads them from the deck ( declared curves, sideset types ), and
it freezes the result in a mesh file that another deck may reuse. Each round Astra wrote one more deck on that route.

| report | found | answer |
|---|---|---|
| 1 | a named `.bfm` passes the refusal; an empty period survives a reload; one open passive tape stops a driven tape beside it; tapes driven through solder escape; plane lists compared as text ( `5:6` against `5,6` ) | check on the named file; refusal per tape; warning for a bulk drive beside an open edge; empty period refused on load |
| 2 | a driven curve added after the build; two declarations of one plane; the bulk warning lost on reload; an id range that wraps | the comparison of deck text replaced by a record in the mesh file and one check on every setup, by sideset types |
| 3 | a named `.bfm` whose buffer block the deck retypes; a reused mesh gives the k-th current of the run to the k-th conductor of the build; a file with its ties removed | terminal record ( ruling: where a tape with a buffer has an open edge; the general case is DR-226 ); fingerprint of the ties |
| 4 | retyping in one of several shells; a drive through the outer boundary curve; swapped conductors and a changed tie weight in an edited file | a named `.bfm` with a buffer needs the stamp of its build ( ruling ); refusal of a curve that is no terminal curve; fingerprint extended |
| 5 | an unused curve on a symmetry plane takes the ties there; a material that changes kind, crash; duplicate curve numbers | refusals ( rulings ) |
| 6 | an unused curve along a long edge inside the mesh ( 8 tied stations of 15 fell to 4 ); the symmetry-curve refusal passed by a reload after a `background` block was removed | refusal ( ruling: a terminal of a tape with a buffer lies on the outer boundary ), first by the side curves; plane kind `Terminal` in the record |
| 7 | 2D: one curve over tapes of two shells drives a buffered tape with an open edge unrecorded; 3D: a long edge of one element is no side-curve edge, so the guard of round 6 missed it ( 4 tied stations of 8 fell to 2 ) | a curve that runs along an open tape of another shell is recorded as open; the guard asks for a facet of a typed one-sided sideset in place of the side curves |
| 8 | periodic mesh with a symmetry on part of one side: a rim node whose periodic partner is no rim node loses its tie ( 21 of 76 pairs tied, accepted ); lesser: two shared nodes do not show that a curve runs along a tape | `check_rims_over_period` refuses such a pair; a step with both ends on the open tape decides |
| 9 | three runs, see below: an unused curve on an antisymmetry plane hides the open edge in the record; a half tape meshed without its outer boundary lines; an unused curve across the inside of a tape; two test gaps | none reaches a wrong result ( run ); recorded as O7 to O9; the period test also has the tie at the master end only |

Every finding was reproduced in the sandbox or read in the source before it was accepted, and no fix was applied
inside the round that raised it. None of Astra's decks is a shipped deck.

**The ninth check and the vendor's filter.** The full check with `gpt-6.3-astra` was stopped three times with
"This content was flagged for possible cybersecurity risk" ( `codex_error_info: "cyber_policy"` in the session files;
threads `01a2aef0…`, `01a2aef3…`, `01a2af02…`; after 23, 49 and 34 tool calls and 184,316, 300,375 and 220,023 tokens
as printed; no report, `last_agent_message: null` ). The second brief was reworded, the third explained the project and
its vocabulary; neither helped. In each session the last item before the stop is a hidden reasoning step, and the
visible messages hold no security wording, so the stop is not the model's own judgment. My reading, not confirmed: a
review that asks for input which a validation wrongly accepts has the outline of a search for a vulnerability. Christian
asked a chat instance of the model, which pointed to the separate misuse monitor and to open issues of the client with
the same picture ( #67677, #68502, #70392, checked to exist ), and proposed to split the audit by invariant. That worked:
two tasks of about 600 words each, limited to a handful of files, came back from `gpt-6.3-astra` ( period check: approve
with changes; curves: reject ). The unsplit brief to `gpt-6.2-astra` was not stopped ( reject ). A report for the vendor is
in `tmp/ai_exchange/codex_cyber_policy_report.md`; sending it is Christian's.

All three runs say that the eighth report's finding is closed and that no shipped deck is refused. Their three decks
were run ( O7 to O9 ): one leaves a wrong record that no route turns into an accepted drive, one is refused by the cut
generation, one takes no tie. Ruling: close the test gaps and commit; this replaces "until Astra approves". For two
rounds the audits had found corners of the guards and no wrong result.

**Second-guessing after the fifth rejection** ( Christian: "we might have a conceptional mistake somewhere", then "jury the
math first" ). Sandbox prototypes with D closed on every boundary but period planes gave 1.00012 of Ohm's law in twelve
steady cases. Lean rows ( `tmp/cohomologies/lean/CohomologyProofs/BufferEdge.lean`, eight theorems, `lake build` 9129 jobs,
no `sorry`, standard axioms ) and a Maxima control ( decay ratio 5 against a measured 4.75 ) gave the algebra. The blind
jury of three accepted the theorems and rejected my reading of them: only the two long edges need the tie for the tape's
current; on an antisymmetry plane the step is physical, so closing it there is wrong; and the tie must be zero, not a
free constant, because a free constant keeps the flux through the buffer at its start value. The rule stayed as it was.
What the checker caught: nothing false. What the jury caught: the sentence I had put around the theorems.

A first answer to the sixth report, "only curves that a condition uses are terminals", closed both findings in the
sandbox and was dropped: `tapestack3d`, `tapestack3d_quench` and `pancake` drive solid terminals and name no tape curve
in a condition, so their tape ends would have lost their terminal status.

Two of my own records were wrong and are corrected here. The plan said that a tape one element long stops in the cut
generation; the one-cell mesh of round 7 gets through. And the deck script's counter of reused meshes read a line that
is printed in verbose mode only, so it showed 0 throughout; the second leg did load the cached mesh ( no cuts created,
`.bfm` not rewritten ), in the earlier runs with a warm start from the dump on top.

## Open

- **O4, the bare long edge in 3D.** With the tie, an uncoated long edge joins the conductors on the two sides of the
  buffer at no resistance: transfer box uncoated 19.2044 µV ( the leads alone ), coated 10 µm free 19.9245 µV, tied
  21.1975 µV. Before the tie a sound tape did not exchange there. `tapestack3d_quench` is uncoated, and its comment
  says the sharing goes through the solder. Ruling: measure the current that changes sides at its edges in the long
  quench comparison, then decide. Side connectors stay opt-in; every deck must run without them.
- **O7 to O9** ( ninth check, each run ): an unused curve along an antisymmetry plane hides the open edge in the stored
  record ( the driven deck is refused by the cut generation, a reused mesh by its stamp; two candidate rules refuse valid
  decks ); a half tape meshed without its outer boundary lines is tied there and refused by the cut generation when
  driven; a declared curve across the inside of a tape is accepted and takes no tie ( 36 of 54 pairs with and without ).
  Not separable by a deck: "a step along the tape" against "one shared node" ( the touching deck stops earlier, "found 1
  tip nodes" ). The period check is not repeated on a reused mesh.
- **O5** ( Fable, inferred, not run ): on a symmetry plane the tie leaves the common value of the two faces free along the
  plane edge, a bridge the full tape does not have. **O6** ( Astra, unknown ): an open edge on one patch and the drive on
  the patch that continues it over a period.
- **O1**: tied walls as the default of `mesh::tie_coating_trace()`. Christian's decision; then DR-213 can be struck.
- **Owed runs**: a shipped quench deck through its transition, old code against new ( hours ); `tapestack2d_layered` at
  length; `rutherford`.
- DR-226 gained two items: a background field in a 2D mesh fails ( 3-component direction against a 2-row gradient ); a
  segmentation fault of `pancake` seen once and not reproduced.

## Gates

All in the sandbox; nothing was built or run in the shared build trees.

| gate | result |
|---|---|
| build, both configurations | 0 warnings in the touched files |
| `ctest`, release / Blaze and debug / Armadillo | 19 of 19 in both ( on the final `src/`; the later change is test-only ) |
| `BufferRim.*` after the last test change | 17 of 17 in both |
| deliberate breaks ( one line of the new code disabled or weakened, the suite rebuilt ) | n1 to n22 and n24: each fails the intended test; n23 ( one shared node in place of a step ) dropped, no valid deck separates the two |
| steady current against Ohm's law | 1.00012 in periodic, terminal, coated free and tied, 2D, 2D and 3D on a symmetry plane ( `SteadyCurrentKeepsItsVoltage`, 1e-3 ) |
| deck setups, fresh ( cuts created ) and cold from the cached mesh ( no cuts created, `.bfm` not rewritten ), to the second step | `tapestack3d` 1600 tied edge nodes, `tapestack3d_quench` 1600, `tape_with_contact_and_defect` 200, `corc_twolayer` 2160, `tapestack_circuit` 204, `tapestack2d_layered` 22, `pancake` 16352: no error, no rejected step |
| comments, whitespace | `scripts/check_comments.py` on the source and test paths: 0 blocks, 0 warnings; `git diff --check` clean |
| language sweeps | eight ( `gpt-6-luna`, medium ) over the two documents; applied, no technical flag |

`pancake` needs about 17 GiB; run beside the deliberate breaks it had the harness stop the whole gate run once for low
memory. The gates then ran one after the other.

The deck script's stop pattern never matched ( it looked for `BDF1 2`, the second step prints `BDF2` ), so every setup ran
to its timeout until the pattern was repaired; and its second leg warm-started from the dump of the first until the dump
was removed between the legs. Both are scripts of this session, not of the repository.

## Cost

Four days. Plan and code: about one. Nine delta rounds at two to three hours each, three stopped runs of the ninth
check ( 2.3, 5.8 and 4.5 million tokens of session total, mostly cached input, for no report ), the second-guessing with its
measurements, Lean file and jury about half a day. One machine shutdown in between ( savegame in the plan file and
`tmp/ai_exchange/savegame_buffer_rim/` ).

## Files Updated

- `src/fem/kernel/fn_buffer_rim.{hpp,cpp}` ( new ), `cl_ThinShellFactory.{hpp,cpp}`, `cl_FEM_Calculator.{hpp,cpp}`,
  `cl_FEM_Controller.cpp`, `CMakeLists.txt`
- `src/fem/maxwell/cl_MaxwellFactory.{hpp,cpp}`, `fn_mesh_config_tag.hpp`; `src/fem/thermal/cl_ThermalFactory.{hpp,cpp}`
- `src/mesh/cl_Mesh.{hpp,cpp}`, `cl_Mesh_BfmFile.cpp`, `cl_Mesh_PeriodicityFactory.cpp`
- `tests/fem/test_BufferRim.cpp` ( new, 17 tests ), `support/steady_current.hpp` ( new ), `support/periodic_tape.hpp`,
  `support/side_coating.hpp`, `test_PeriodicThinShell.cpp`, `test_SideCoating.cpp`, `test_SideCoatingMPI.cpp`, `CMakeLists.txt`
- `tests/meshes/`: `tape_tri3`, `half_tape_tri3`, `half_tape_tet4`, `half_tape_and_conductor_tri3`, `split_tape_tet4`,
  `three_tapes_tri3`, `two_tapes_one_open_tri3`, `three_tapes_one_open_tri3`, `soldered_tapes_one_cell_tet4`, each `.geo` and `.msh`
- `doc/input_file_reference.md`, `doc/input_schema.yaml`, `src/mesh/doc/thin_shell_geometry_and_periodicity.md`,
  `src/fem/maxwell/doc/side_coating_wall_element.md`
- `todo/side_coating_buffer_rim_and_field.md` ( new; stays in `todo/`, its long gate is owed ), `todo/README.md`,
  `todo/debt_register.md` ( DR-207, DR-213, DR-226; live 12, archive 207 ), `devlog/campaigns/release_1.0.md`
- Not in this repository: `tmp/cohomologies` ( `BufferEdge.lean`, proof list, Maxima control ), uncommitted there.
