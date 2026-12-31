# Campaign: Release 1.0 (September lens)

**Status seed:** 2026-08-05 — every claim `[seeded — confirm]` until Christian's
correction pass. This page aggregates; the row-level truth is
`todo/debt_register.md` (blocking-1.0 column).
**Branch:** `main` + `sideconnectors` (merge unit TBD)

## What 1.0 means `[seeded — confirm]`

Open-source release of the framework (literature/ and nonfree/ stay out).
METHODOLOGY.md + cross-review + falsification tooling are part of the public story.

## Blocking rows — refreshed 2026-08-10 against the register

**Still open (14).** Most are *run* gates, not code:

| kind | rows |
|---|---|
| needs a run | DR-02 (kernel-collapse §4.1 — Gate B done on helix; thermal `T_h` coverage owed, and its decks need repair first) · DR-06 (−1.9 K dip) · DR-08 (−58.74 dB freeze) · DR-09 (4-proc coupled verify) · DR-15 (greg2 smoke, Gregory) · DR-18 (side-connector smoke) · DR-22 (bfm save→reload) · DR-34 (STRUMPACK S4 rank sweep) · DR-38 (circuit restart) · DR-52 (greg3 A/B — code is committed, only the run remains) |
| needs code | DR-19 (side-connector FEM wiring — far advanced) · DR-21 (bfm checksum ignores processing options) · DR-23 (SPFA rectifier has zero checked-in tests) · DR-42 (LAPACK/spline test debt, Christian) |
| needs a ruling | *(none — DR-54 was the last one, closed 2026-08-10)* |

**Closed since the seed:** ~~DR-01~~ (stale decision) · ~~DR-03/04/05~~ (premises dissolved
or fixed) · ~~DR-10~~ (Anderson landed, `6b2a2b98`) · ~~DR-12~~ (orientation trust flag) ·
~~DR-20~~ · ~~DR-24~~ · ~~DR-25~~ · ~~DR-32~~ · ~~DR-44~~ · ~~DR-47~~ (HEX8TB factory case;
`Hex8TbUnitCirculation` re-enabled 2026-08-10) · ~~DR-48~~ · ~~DR-50~~ · ~~DR-51~~ ·
~~DR-55~~ · ~~DR-57/58~~ (first-run repair, `bc578b5e`) · ~~DR-54~~ (`examples/corc` replaced
with the working 6-tape model, verified from a clean dir). **Downgraded:** DR-13 (uint8 →
uint16 facet capacity). **Non-blocking but live:** DR-53 (fusing flags stay `false`) ·
DR-59 (latent landmines in the retired parallel rho builder).

**Commit state (2026-08-10):** working tree clean; the bundle that gated several of these —
Anderson residual fix, PID controller, material first-run repair — is in history
(`4f2c11cd`, `1d6ef305`, `bc578b5e`). No open row is waiting on a commit any more.

## Dormant campaigns folded in `[seeded — confirm]`

- **periodic** (branches `periodic`, `periodic_new` both unmerged — diff before trusting
  any periodic audit): validation debt = DR-23/24/25/27/28; twisted-helix + single-layer
  corc are the regression decks.
- **double-corc** (seam campaign complete 2026-07-16, uncommitted parts since landed):
  residual = D1 kernel-collapse handoff (`todo/handoff_double_corc_d1_session.md`),
  half-cut conductor watch, T8 port (= DR-23).

## Open decisions for the cut `[seeded — confirm]`

- Merge order: sideconnectors → main vs feature-gated; periodic branches' fate.
- ~~FVM module in or out of 1.0 (DR-41 assumes out).~~ **Ruled 2026-08-14: out —
  removed from the open tree (unfinishable before release).**
- Umbrella naming question (dl20260615_architecture_structure_review).
- Version at tag time: CMake says 0.9.0; bump to 1.0.0 (README/banner/doxygen inherit).
- CITATION.cff co-author list to be completed from the SUST DOI record.

## Release packaging state — 2026-08-14

Rulings: **`USE_TEST=ON` is the release default** (docs + bidirectional claim
probe updated) and **FVM is out** (see above). Landed in the working tree:
rewritten root `README.md` (front door), `CITATION.cff`, published
`doc/getting_started.md` user entry point, `PROJECT_NUMBER` from the CMake
version, the doc-sweep's false-claim fixes (Maxwell XML fiction, fixed-bug
banners, wrong CMake flags/class names/geo names), and a genuine 0-warning
doxygen state (four pre-existing CWD-resolved README-link warnings fixed).
Details: dl20260814_doc_sweep_fixes_and_release_packaging. Owed gates: real
`make doc` and `make check` on the reconfigured tree (Christian).

## Dated entries

- **2026-09-30** — DR-190 and DR-191 struck (the post-catch dangling field closed; `KEEP(40)` named from the MUMPS driver and zeroed on a fresh pool; Silver's low-field Kohler cubics, stored into the wrong vector since they were written, repaired; tin's cubic accepted by ruling), DR-113's verified `make check` leg recorded. Open: 7 rows, none `[F]`. `dl20260930_dr113_dr190_dr191_residues`.
- **2026-09-29** — the freeze list is empty: DR-168 (the only `[F]` row) struck — `h_ghost` assembles the SWIP average flux, verified against Ern, Stephansen & Zunino 2009 Eqs. 7/8/15/16. DR-190 narrowed (gate half refuted, leak fixed), DR-191 fixed in part (Kohler switch), DR-159's premise refuted (the log's Picard line is the lagged residual; the deck converges to its 1e-7 every step, marginally). `dl20260929_dr159_dr168_dr190_dr191`.
- **2026-10-01** — DR-159 struck (premise refuted), residue re-filed as DR-192: at `tolerance : 1e-11` + Anderson two builds of the same source agree to ~1e-10 through 1 ms (the loose tolerance was the divergence), but the target sits on the linear-solve floor (40 rejections, 4× runtime) — ruled 2026-10-02: the deck ships 1e-10 + Anderson (two builds agree to 3e-8 at 1 ms, no rejection), DR-192 struck — live 6, archive 181. The iteration line now prints at the head and names the state (print-only, two juries); the 2026-09-29 "lagged Picard residual" mechanism was wrong and is corrected in the register. `dl20261001_dr159_refile_dr192_picard_line`.
- **2026-10-03** — DR-105 weekend campaign: the long rerun discharged twice on the hybrid; the "parallel wall" replaced by a measured controller defect ( stall guard + floor retry replay, serial too ); plan v2 for the fix approved; the 1770 K is the model outside its 199–303 K tables. `dl20261003_dr105_weekend_campaign`. R1 landed the same evening ( reason-aware floor retry; `dl20261003_dr105_floor_retry_suspension` ), verified by execution the same evening ( the suspended floor retry converged where HEAD replayed twenty times ). The np 8 pure-Picard run then completed 0.3 s, matching the hybrid's T_max to 0.1 K: the 1770 K is the model under both algorithms, tables' envelope 199 K.
- **2026-10-05** — DR-105 struck on Christian's ruling (R1 landed and verified by execution 2026-10-03; R3b and O4 dropped); residue ( 3 ), the usermat tables' 199 K validity envelope, re-filed as DR-193 [P] — live 6, archive 182. `dl20261005_todo_tidy_and_retirement_rule`.
- **2026-10-08** — DR-194 and DR-197 struck (Yufan session, `f681f98`); DR-113 struck on the DR-105 weekend's debug parallel runs, re-read at the source; DR-122 fixed (LINE3 terminal-loop closure, plus the live LINE2 arclength order the plan jury found) and struck; DR-103's midside guard found never landed, correction on the closed row — live 5 (DR-29, DR-71, DR-177, DR-193, DR-196), archive 188. `dl20261008_dr113_dr122_clearance`.
- **2026-10-09** — DR-196 struck on Christian's ruling after the 20-turn `pancake_tape` run (DrClean session): the 2026-10-06 assertion reproduces on `f9b9421` and is gone since `c1d2bf7`; on `00b7972` every original with duplicates has a φ dof and the first solve's singularity is three φ null pivots on element-less originals where the two cut sheets coincide — recorded, not re-filed. The deck left the examples in `f6618b9`. Live 4 ( `[P]` 2, `[W]` 2 ), archive 189. `dl20261009_pancake_tape_run_and_removal.md`
- **2026-10-09** — DR-177 struck on Christian's ruling: `Chain` keys are simplex indices (all 60 fill sites pass `->index()`, `Cochain` was already `index_t`); he retyped the 15 `id_t` sites in the two Chain files himself (closed core) and snake_cased the chain/cochain accessors, tests and guide followed, homology tests green on the default build; the INT64 gate has no SCLS flavor and did not run — live 3 (DR-29, DR-71, DR-193), archive 191. `dl20261009_dr177_chain_index_keys`.
- **2026-12-12** — DR-193, DR-200, DR-204, DR-205, DR-206 and DR-209 struck ( DR-209, `iv_results.csv` lost at a warm restart, was filed and fixed the same day ), DR-203 moved to the closed register; DR-210 filed ( `U` of the first step after a restart ) — live 5 ( DR-29, DR-71, DR-207, DR-208, DR-210 ), archive 200. `dl20261212_debt_rows_193_200_204_205_206`.
- **2026-12-12** — DR-210 struck ( `U` of the first step after a start or restart has its inductive part ); DR-211 filed ( pyramid shape functions not continuous across triangular faces ) and DR-212 ( a conductor without boundary elements is silently uncoupled ) — live 6 ( DR-29, DR-71, DR-207, DR-208, DR-211, DR-212 ), archive 201. `dl20261212_iv_first_voltage`.
- **2026-12-13** — DR-211 struck ( PYRA5 / PYRA13 / PYRA14 carry rational Lagrange functions that are the TRI3 / TRI6 functions on the triangular faces; `make check-fast` in a sandbox ) — live 5 ( DR-29, DR-71, DR-207, DR-208, DR-212 ), archive 202. `dl20261213_pyramid_conforming_shape_functions`.
- **2026-12-13** — DR-212 struck ( setup stops if a conductor facet against air, buffer or ferro has no element in the mesh or a sideset that does not couple ) — live 4 ( DR-29, DR-71, DR-207, DR-208 ), archive 203. `dl20261213_conductor_boundary_elements`.
- **2026-12-14** — DR-216 struck ( the steps divide the way to the next save point ); DR-217 ( step control, blocks 1.0 ) is in the source, two long runs owed; DR-218 ( deck tolerances, blocks 1.0 ) decided, not done — live 10 ( DR-29, DR-71, DR-207, DR-208, DR-213, DR-214, DR-215, DR-217, DR-218, DR-219 ). `dl20261214_timestep_rule`.
- **2026-12-15** — DR-217 struck under the DR-42 exception ( the published step rule is in; A/B against v0.9.5 on every example deck; the fast-phase gate survives, no deck reaches it in reasonable time ); DR-220 filed ( no time-error control, P2, not blocking ); DR-221 filed ( watch: the segregated path never clears the thermal-stall flag ) — live 10 ( DR-29, DR-71, DR-207, DR-208, DR-213, DR-214, DR-215, DR-218, DR-220, DR-221 ), archive 206. `dl20261215_timestep_rule_ab`.
- **2026-12-16** — DR-218 struck with residue ( Christian ): seven gated decks FAILed at their shipped magnetic tolerance ( `disk_ramp` loss 31× at 1e-7 ); nine decks now 1e-11, `tape_quench_usermat` 1e-10 ( residual floor ~1.2e-10 ); residue: corc decks, `pancake`, `tapestack3d_quench`, gantry's small coils ( to DR-220 ) — live 9 ( DR-29, DR-71, DR-207, DR-208, DR-213, DR-214, DR-215, DR-220, DR-221 ), archive 207.
- **2026-12-16** — DR-215 struck ( a saved `dotQ` is one element pass summed over all ranks; test and two-rank run ); DR-214 raised to P1 on 2026-12-15 and back to P2 after the cap effect on `corc_twolayer` was measured below the mesh noise — live 8 ( DR-29, DR-71, DR-207, DR-208, DR-213, DR-214, DR-220, DR-221 ), archive 208.
- **2026-12-21** — DR-214: the layers of a thin shell are tied over the period ( committed; `check-fast` in two configurations, `corc_twolayer` A/B against the old solver ); the row stays open for four leftovers ( temperature tie, dump without mesh configuration, mesh saved after setup, shell corner on a rotation axis ). Ruling ( Christian ): a row closes only when it is resolved, and leftovers get no rows of their own. Since 2026-12-16 filed: DR-222 ( P1, a stop at 1e-7 can break energy conservation ), DR-223, DR-224 — live 11 at `53fece1`, archive 208. `dl20261221_periodic_thin_shell_tie`.
- **2026-12-21** — DR-214, leftover 1: the temperature is tied over the period ( committed; `check-fast` in two configurations, tie counts on 1 to 8 ranks ); its effect gate, assembly check and restart comparison did not run, so the leftover and the row stay open — live 11, archive 207. `dl20261221_periodic_temperature_tie`.
- **2026-12-22** — DR-213: the outer edges of the coating wall can be tied to the air ( committed behind a C++ switch, off by default; sandbox `ctest` in two configurations ); the controlled transfer test has no deck, so the row stays open. DR-226 filed ( three slips in `MaxwellFactory`, a cache test with a blind spot; P3, not blocking ) — live 12, archive 207. `dl20261222_side_coating_outer_trace_tie`.
- **2026-12-22** — DR-213: the controlled transfer test is in the suite and confirms the row and the tie; open are ( b ) the loss-free current at the buffer's rim, ( d ) the field of a buffer master, and the default of the switch — live 12, archive 207. `dl20261222_side_coating_transfer_test`.
- **2026-12-25** — DR-207 ( 12 ), DR-213 ( b ), ( d ): the step of a buffer is tied to zero at the long edges of every tape and on symmetry planes ( committed, not pushed; all suites in two sandbox builds, seven shipped decks set up fresh and from the cached mesh ). Both rows stay open: old against new on a shipped quench deck through its transition is owed, with it the ruling on the bare 3D edge, which now joins the conductors on the two sides of the buffer; DR-213 also waits for the default of the tied walls. Results of every deck with a buffer change: release note. Live 12, archive 207. `dl20261225_buffer_edge_rule`.
- **2026-12-26** — DR-214, leftovers 2 and 3: a dump of another numbering, layer thickness or coating width is refused, a mesh cannot be saved after its ties are gone; the row stays open for the effect of the temperature tie and the shell corner on a rotation axis
- **2026-12-26** — DR-214, leftover 1: the temperature tie is shown to act in the equations, restart and four ranks included; leftover 4: a tape on the rotation axis stays refused, by name and with a fixture; DR-214 struck ( Christian ) — live 11, archive 208. `dl20261226_period_heat_and_axis`.
- **2026-12-26** — DR-222: the magnetic step test compares the work of the residual with the loss; `disk_ramp` at 1e-7 agrees with 1e-11 to 0.07 %; DR-222 struck — live 10, archive 209. `dl20261226_energy_convergence_measure`.
- **2026-12-26** — DR-224: TET10 face functions agree from both sides; 2D shell gradient normal to the facet; HEX8 true determinant; DR-224 struck — live 10, archive 210. `dl20261226_tet10_face_functions`.
- **2026-12-27** — DR-228 ( filed 2026-12-26 ): fixed values on sidesets work for the temperature and on several ranks for φ; contradicting prescribed values stop the setup; DR-228 struck — live 10, archive 211. `dl20261227_dirichlet_on_sidesets`.
- **2026-12-28** — DR-220, part 2: circuit and field are solved with the same terminal currents; the shipped `tapestack_circuit` warns about its step; DR-220 struck — live 9, archive 212. `dl20261228_implicit_circuit_coupling`.
- **2026-12-28** — Small round: saved `J` beside a buffer, terminals of a finished mesh, a step at rest; DR-221 struck, DR-207 ( 12 ) settled and no longer blocking, DR-226 and DR-227 reduced to runs — live 8, archive 213. `dl20261228_small_round`.
- **2026-12-28** — DR-229 ( filed the same day ): on one process every PETSc solve uses the matrix it is given; DR-229 struck — live 8, archive 214. `dl20261228_petsc_one_process_matrix`.
- **2026-12-28** — DR-226: the 2D `background` run gives the imposed field, `pancake` passes six runs without a crash; DR-226 struck — live 7, archive 215. `dl20261228_small_round`.
- **2026-12-30** — DR-227: `bdf5` lowers its order at a jump of the step size and is zero stable for every sequence of steps; DR-227 struck — live 7, archive 217. `dl20261230_bdf5_order_drop_and_thermal_catch_up`.
- **2026-12-31** — DR-213: the coating wall is tied by default ( ruling ); the row stays open for the pure-metal gate, the gauge term and a comparison during a quench. `dl20261231_side_coating_tied_by_default`.

todo/debt_register.md (the row-level lens) · dl20260615_architecture_structure_review ·
dl20260805_cross_review_tooling · dl20260809_todo_currentness_sweep ·
dl20260810_examples_and_rho_database_repair (first-run repair; DR-54 is the residue)
