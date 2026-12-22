# The temperature is tied over the period; a TERM signal during a METIS ordering is swallowed

**Date:** 2026-12-21
**Purpose:** First leftover of DR-214 ( plan step R10 ): on a periodic deck with a thermal section no temperature unknown
was tied between the two period planes. Find out why, decide the design, build it, and gate it.
**Module:** `src/fem/kernel` ( `cl_FEM_DofMgr_DofData`, `cl_FEM_Controller.cpp` ), `src/fem/iwg/cl_IWG.hpp`,
`src/fem/thermal/cl_IWG_MaxwellThermal.hpp`, `tests/fem/test_PeriodicThinShell.cpp`, `tests/meshes/periodic_wire_tet4.*`,
`src/mesh/doc`, input contract.
**AIs involved:** Claude Fable 5.2. Plan jury ( round 5 ): Codex `gpt-6.3-astra`/high, Grok `grok-4.7`/high. Code jury
( round 6 ) and narrow re-read of the chain check ( round 7 ): Codex `gpt-6.3-astra`/xhigh, Grok `grok-4.7`/high. Comment
sweep and language sweep of the guides, the input reference and the schema note: Codex `gpt-6.1-terra`/medium.
**Status:** The tie is committed. Plan step R10 is NOT ticked: the effect gate, the assembly check and the restart
comparison did not run ( section "Gates that did not run" ). DR-214 stays open.
**Verification:** focused regression and setup runs on a copy of the working tree in `/tmp/dr214_landing` ( volatile ),
release/Blaze and debug/Armadillo; table below. `make check` in the shared build trees has not run.
**Exchange:** `tmp/ai_exchange/review_periodic_shell_tie.md`, rounds 5 to 7; `sweep_periodic_temperature_comments.md`,
`sweep_periodic_temperature_docs.md`.

## Summary

The node sources of a Maxwell mesh are written for φ. `MaxwellFactory::create_postprocessors` keeps a source only where
the source node lies in an air, buffer or ferro block, so a thermal node keeps at most the air twin of an interface
node, which carries no temperature, and `DofData::create_dofwise_t_matrices_master` leaves the temperature free. The
planes were adiabatic, on bulk conductors as well as on thin shells. The thermal weak form now opts in
( `IWG::ties_nodes_over_period()` ) and `DofData::tie_node_dofs_over_period()` gives the temperature on each slave node
its master's temperature as its one source, read from the paired lists `Periodicity::master_nodes()` /
`slave_nodes()`. The mesh sources are not touched, so the buffer keeps its jump in φ.

## What was measured before the change

A print in a sandbox copy of `ThermalFactory::create_thermal_kernel`, release/Blaze, one rank:

| | `helix` with a thermal section added | `tapestack3d` as shipped |
|---|---|---|
| thermal unknowns | 16128 | 95863 |
| of them with a source | 0 | 0 |
| thermal nodes on the slave plane | 492 | 1540 |
| thermal nodes with a mesh source, all one source, an air node | 7982 | 3015 |
| thermal slave nodes whose partner is a thermal node on the master list | 492 of 492 | 1540 of 1540, also from the cached mesh |

Refuted on the way: my reading that the conductor surface might be tied through its air sources ( 0 unknowns tied ), and
my sentence that a ferro block ties its temperature today ( Grok: the ferro sources are reset,
`cl_MaxwellFactory.cpp:2822-2837` ).

## Decisions ( Christian, 2026-12-21 )

- The temperature is tied in the thermal field, from the node pairs. Declined: adiabatic planes by ruling; rewriting
  the mesh sources between the two kernels.
- A dump of a periodic coupled run written before the tie is refused ( `meta/periodic_temperature` ). My first
  proposal, to accept it, was wrong: `Calculator::qold` reads the history of an element's own dof from the field, so
  the saved slave values would enter the right-hand side ( Codex, confirmed in the source ).
- After the code jury: all three confirmed fixes are applied ( chain check after the loop, cache-reuse assertions,
  two test cleanups ).
- The test of the chain check is dropped, the check stays ( below ).
- Commit with the remaining gates open.

## What the source does now

- `IWG::ties_nodes_over_period()`, false by default, true in `IWG_MaxwellThermal`.
- `DofData::collect_hanging_dofs()`, rank 0: after `create_dofwise_t_matrices_master()` and before the hanging list is
  rebuilt, `tie_node_dofs_over_period()` walks the pairs. A node that is its own partner is skipped. A pair that carries
  the dof on one node only stops setup ( "the two period planes do not cut the same blocks" ), as does a mesh that is
  periodic without a table of pairs, and a slave that already depends on something other than its master. A second
  pass over the masters, after all pairs are tied, stops setup if a master hangs itself: the readers of a hanging dof
  expand one level only, and the in-loop check of round 6 saw the chain ( A, B ), ( C, A ) in one order only.
- Worker branch of the same function: `BELFEM_ERROR` if the node of a source dof is not on the worker's part of the
  mesh, in place of a failed map lookup.
- `Controller::save_memdump` writes `meta/periodic_temperature` on a periodic mesh whose thermal form ties;
  `load_memdump` refuses such a dump without the key.

## The juries

**Plan ( round 5 ).** No P0, both say the design works. Confirmed and folded into the plan: a worker may lack the
master's node; old dumps; `set_source` checks nothing; one-sided pairs and an empty cached pair table; the fixture needs
`gTbulk`, a count that does not come from the code under test, and the twin path of a bulk conductor in a test.

**Code ( round 6 ).** No P0. Confirmed: the chain order ( both auditors and my pre-registration ); the thermal tests
did not show that their second pass read the saved mesh; the dump test left its file open on a failed assertion; a
standalone `ThermalFactory( file, Mesh * )` on a mesh with the buffer sources of φ now stops at setup, where it
used to impose the jump of φ on the temperature without a word ( no caller in `src/` or `tests/` ); two gauges with
different values on the two nodes of a pair overwrite one another, as on every condensed pair ( `Bearing` forwards a
fix to the source, so a gauge on a slave node pins the master ); the dump mark records that the solver ties, not which
pairs ( plan step R11 ); `tBefore` leaks and the workers wait at barrier 1 if a refusal throws on rank 0, an older
window; the header comment said "before collecting hanging dofs" ( corrected ). Refuted: Grok's reading that lines of
`check_ties` were outside the subject ( they are in HEAD ).

**Narrow re-read ( round 7 ).** Both accept the pass after the loop.

**Comments.** Codex shortened four of the comments I had added and deleted one; all five applied.

## The chain test, dropped

`ChainsOfTemperaturePairsAreRefused` appended ( C, A ) to the pair lists of the wire fixture, in both orders, and
expected the refusal. Its first version failed for a reason of its own: the node filter was in the unit of the `.geo`
while the nodes are in metres, so it picked air nodes and no chain was built. With the filter relative to the box it
passed in debug/Armadillo every time and in release/Blaze 9 times; in 4 release runs `test_fem` ended with SIGSEGV.
Print markers in a sandbox copy show the production path complete in the passing runs ( "13 tied", chain found at pair
12 and at pair 58, caught ). The refusal throws in the middle of the thermal dof-manager setup, where production
aborts. Where the invalid access sits was not found: `lldb` cannot attach on this host, and there is no sanitizer
build. The check has no test in the suite. With the pass switched off in the sandbox copy, the binary ended without a
result line.

## Gates

| gate | result |
|---|---|
| `make check-fast`, release/Blaze, final sources on `c24fe4e` | 8 of 8; `fem` 135 s ( 167 s on `67982fd` ) |
| `make check-fast`, debug/Armadillo, final sources on `c24fe4e` | 8 of 8; `fem` 217 s ( 241 s on `67982fd` ) |
| `PeriodicThinShell.*`, both, on both tips | 8 of 8 |
| the three new cases with the hook returning false ( sandbox copy ) | fail: 0 ties in `TemperatureIsTiedOnEveryLevel` and `TemperatureOfAWireIsTied`, `H5Ldelete` on a missing key in the dump case |
| tie counts in the tests | 15 on the one-tape fixture ( three cap nodes on five levels ), 12 on the wire ( 4 inside, 8 on its surface ) |
| `tapestack3d`, release, setup to the first magnetic iteration | "periodic node dofs : 1540 tied" on 1, 2, 3, 4, 8 ranks, fresh mesh; 1 and 2 ranks also from the cached mesh; thermal unknowns 95863 → 94323; no worker stop |
| `helix` with a thermal section, release | 492 tied on 1, 2, 3, 4, 8 ranks, and from the cached mesh on 4 |
| `tapestack3d`, debug/Armadillo, one rank | three coupled time steps with the ties, thermal assembly and solve included, no assertion |
| `tapestack3d`, release, first step, before and after | the same MUMPS analysis ( maximum frontal size 3859 ), step accepted at 5 ms in both |
| `scripts/check_comments.py` on the touched sources | 0 blocks, 0 warnings |
| `check_doc_claims.py`, `check_citations.py`, `check_wrapper_policy.py` | 38 of 38; all resolve; no direct call in `src/` |

## Gates that did not run

- **Effect.** The deck `tape_with_contact_and_defect` with the defect and its refinement moved to z = 2.5 mm stalls:
  27 rejected steps and a step size of 0.09 ms at 0.175 s without the tie, 7 rejections by 0.136 s with it. Heating
  starts near 0.3 s and was never reached. What it shows at a uniform 77 K: largest |T( slave ) − T( master )| over
  the 962 pairs 3.9 · 10⁻¹⁰ K without the tie, exactly 0 with it. That the tie changes a result is not shown.
- **Assembly** ( off-centre against centred defect ) and **restart** ( interrupted against uninterrupted ): not run.
- `corc_twolayer` to 0.1 s against the run of R9, and `tapestack3d` to its first saves before and after: not run
  beyond the first step above.

## A TERM signal during a METIS ordering is swallowed

Found while gating, older than this change. Two setup runs of `tapestack3d` that my script stopped with TERM right
after the first "Magnetic Picard" line did not end: one reported MUMPS error −53 and went on with half the step, one
died with signal 4. Cause: METIS reports its own errors with signals. `gk_sigtrap` ( GKlib, linked into `libmetis` )
installs a handler for TERM and ABRT for the length of an ordering; the handler jumps out and METIS returns an error.
MUMPS does not notice and analyses with the ordering it was left with ( maximum frontal size 32405 instead of 3859,
`INFOG(1) = 0` ), and the factorization fails with −53; the soft-fail path rejects the step. Shown with an interposer on
`signal` ( one handler for signal 15, `gk_sigthrow` from `gk_sigtrap` ) and on three solvers: with the temperature tie
( −53 twice, signal 4 once ), without it ( −53 ), and the solver of `53fece1` ( signal 11 ). Without a signal no run of
the day showed a garbled analysis. Outside an ordering TERM ends the solver. The centred-defect run that showed one
−53 had been sent TERM by me seconds before.

Christian chose the fix in SCLS and asked for it on SCLS devel at once ( SCLS `f7dc15d`, not pushed ): GKlib no longer
installs a handler, its error exit jumps to the open trap directly, and the four `raise` of METIS's `meshpart.c` do
the same, so an internal METIS error still returns an error code. Checked with the original and the patched library
built into `/tmp/scls_metis_patch`: on `tapestack3d`, TERM 0.4 s after the first magnetic iteration starts, the
installed METIS let the solver live twice ( once with a frontal size of 43289 and −53 ) and crash once; with the
patched `libmetis` first on the library path the solver ended by TERM in 3 of 3. No installed library has changed;
the rebuild of the SCLS flavors is open. Plan and gate table: `todo/gklib_signal_trap.md` in the SCLS repository.

## Other

- The session stalled from about 14:14 to 18:56 on a debugger call that could not attach; nothing ran in that time.
- `git reflog` shows no rewrite of devel today. The Cohomologies session had prepared one for Christian's approval
  and dropped it; the gas modules left the open tree as an ordinary commit ( `c24fe4e` ), which touches none of the
  files of this change. The gates above were repeated on that tip.

## Files Updated

`src/fem/iwg/cl_IWG.hpp`, `src/fem/thermal/cl_IWG_MaxwellThermal.hpp`, `src/fem/kernel/cl_FEM_DofMgr_DofData.hpp/.cpp`,
`src/fem/kernel/cl_FEM_Controller.cpp`, `tests/fem/test_PeriodicThinShell.cpp`, `tests/meshes/periodic_wire_tet4.geo/.msh`
( new ), `doc/input_file_reference.md`, `doc/input_schema.yaml`, `src/mesh/doc/thin_shell_geometry_and_periodicity.md`,
`src/mesh/doc/periodicity.md`, `todo/periodic_thin_shell_tie.md`, `todo/debt_register.md` ( row DR-214 ),
`devlog/README.md`.
