# Warm restart overwrote the last Exodus frame

**Date:** 2026-12-09
**Purpose:** a warm restart from `memdump.hdf5` lost one saved result file. Find the mechanism, fix
it, and pin it with a test.
**Module:** `src/fem/kernel` (`Controller::load_memdump`), `tests/fem`
**AIs involved:** Claude Opus 5.5 (primary). Codex `gpt-6.2-astra`/high (plan review, code review),
both Codex-only through the CBorg gateway by the user's decision. Grok absent: no Grok CLI on this
machine. A two-voice jury on the commit is owed.
**Status:** COMPLETE for the frame index. `iv_results.csv` truncation on restart (Issue 2) open.
Two-voice jury owed (DR-206).
**Verification:** reproducer on the NI coil x10 deck (`save every : 50 ms`, killed after the 50 ms
frame, restarted), old vs fixed binary; `make check-fast` 2026-12-09 19:14, all suites pass,
`WarmRestart.FirstFrameFollowsTheDumpedFrame` OK. The test has not been shown to fail against the
old line.
**Exchange:** `tmp/ai_exchange/review_warm_restart_exodus_index.md`
**Plan:** `todo/warm_restart_exodus_index.md`

## Summary

`load_memdump` restored the Exodus counter to the index of the frame the dumped run had **already
written**, so the first save after a restart wrote `<label>.e-s.<N>` again (`EX_CLOBBER`,
`cl_Mesh_ExodusWriter.cpp:157`). Fix: `mMeshTimeStep = mKernel->mesh()->time_step() + 1 ;`
(`cl_FEM_Controller.cpp:5329`). One frame per restart was lost before; none now.

## Mechanism

Counter states are rank 0's: `save()` runs only there (`cl_FEM_Controller.cpp:3946`).

| step | code | counter |
|---|---|---|
| step start | `mesh()->time_step() = mMeshTimeStep` (`:245`, `:370`) | mesh N, controller N |
| Exodus save | `tMesh->save( aFilename ); ++mMeshTimeStep ;` (`:3968-3969`) | mesh N, controller N+1 |
| dump | `Mesh::save_meta` stores `timestep = mTimeStep` (`cl_Mesh.cpp:2878`) | dump N |
| warm start | `mMeshTimeStep = mesh()->time_step()` (old `:5327`) | controller N |
| first save after restart | writes `.e-s.<N>` | previous run's frame N overwritten |

Every dump follows an Exodus save: the only callers of `save_memdump` are the two driver loops,
`belfem.cpp:246-248` and `:302-304`, each `save_IV → save → save_memdump` in one block
(`hphirun`/`hphiTrun` not built, `src/executables/CMakeLists.txt:43-48`). That is a property of the
drivers, not an enforced contract (`save_memdump` is public and unchecked). [high, source trace]

## Option A over Option B

A: `+1` on load. B: store the next index in the dump, either by moving the mesh counter forward in
`save()` (B1) or as a new `meta` key (B2). A chosen: every existing dump holds the last-written
index and B1 can't tell old from new, so B1 leaves existing dumps overwriting; B2 needs A as its
fallback anyway; B1 also splits the `timestep`/`timestamp` pair, which today both describe frame N.
A's assumption fails safe: a dump written without a frame would skip one index, not lose one. No
`UINT_MAX` guard on the `+1` (Codex F5; unreachable, and the live `++` has the same limit; user's
decision).

## Reviews (Codex only)

Plan review, `gpt-6.2-astra`/high, 5 findings, all confirmed by source trace and folded into plan
v2: F1 the reproducer passes falsely on a cold rerun, so the gate now requires the restart banner,
`T2 > tN` and `.<N+1>` absent after run 1; F2 a fresh controller's dump is refused on load
(`mDeltaTime` starts NaN, `cl_FEM_Controller.hpp:49`; zero BDF step count refused,
`cl_IWG_Timestep.cpp:670`), so the test steps before dumping; F3 the counter table is rank 0 only;
F4 the checkpoint contract and the `H5F_ACC_TRUNC` crash window (`cl_HDF5.cpp:47`) qualified;
F5 the wrap above.

Code review, `gpt-6.2-astra`/high: `+1` approved. Four test findings, all confirmed: C1 the
Poisson fixture is direct-mode and `set_params`' `set_algorithm( Picard )` aborts on it
(`cl_IWG.cpp:84`); C2 a base IWG has one penalty slot (`cl_IWG.cpp:47`) and `set_params` writes and
reads slots 0–2; C3 the test needs a `BELFEM_EXODUS` skip; C4 fixed temp names collide. C1 and C2
also expose an unchecked assumption of `Controller::set_params` (iterative magnetic IWG with three
penalty slots); it always holds in production (`IWG_Maxwell`), so it was left alone.

The first dispatch produced no audit: `scripts/scls_env.sh` refused the toolchain (`/opt/scls/gcc/bin`
absent here; `cmake` and `mpicxx` live in `/opt/scls/mkl/bin`; no `~/Applications/python`), and
then neither CLI was installed. Rounds ran with a one-run override, `PATH=/opt/scls/mkl/bin:$PATH
SCLS_PY_PREFIX=/usr`. Codex reads its key from `CBORG_API_KEY` (`~/.codex/config.toml`,
`model_provider = "cborg"`), not from `codex login`.

## The test

`tests/fem/test_WarmRestartFrameIndex.cpp`, registered in the `USE_MAXWELL` block. It builds the
problem as `belfem.cpp` does, from the strip mesh, deck and constant gauge of
`test_AutoPinGauge.cpp`: `MaxwellFactory` → `create_magnetic_kernel` → `create_controller` →
`load_memdump`. Run 1 takes four steps, writes frames 1 and 2 at steps 3 and 4 (frame index 2 ≠
running step 4, so restoring the wrong counter also fails) and dumps; run 2 reloads, steps once,
and checks `time_step() == 3` and that `.e-s.00003` is written.

Two earlier fixture designs failed. A hand-built Poisson kernel failed C1/C2 (static). A hand-built
copy of `test_BackgroundField.cpp`'s `BackgroundHexStack` failed at run time in the first
`make check-fast`: `impose_bc` aborts with "The boundary condition does not have a Dof Manager"
(`cl_FEM_PhysicalBoundaryCondition.cpp:227`) and would next dereference a null `mFunction`
(`:231`). The factories supply both (`cl_MaxwellBoundaryConditionFactory.cpp:583`, `:639`);
`BackgroundHexStack` never steps, so it never needed them. Lesson: a fixture copied from a test
that never steps time can't carry a test that does; build through the factory.

## Gates

Reproducer, NI coil x10, `time_whole` of each frame:

| frame | old binary | fixed binary |
|---|---|---|
| `.00001` | 0.10 s (0.05 s overwritten) | 0.05 s, written before the kill |
| `.00002` | 0.15 s | 0.10 s |
| `.00003` | 0.20 s | 0.15 s |
| `.00004` | — | 0.20 s |

Warm path confirmed indirectly: `iv_results.csv` starts at 0.10 s in both runs (Issue 2); the
banner log was not kept. I and U agree between the binaries to ~1e-9 relative.

`make check-fast`, 19:14: core 58, containers 575, linalg 307, math 364 (+1 skip), mesh 135,
homology 58, circuit 127, fem 344 (+1 skip) passed. The test's banner: `resuming at t = 4.0000 ms,
next step 5, delta t = 1.0000 ms`.

No other deck was run: the line sits inside `if ( tExists )`, so cold starts are unchanged, and
`mMeshTimeStep` is read only by the Exodus/VTK file naming (`cl_Mesh.cpp:366-385`,
`cl_Mesh_VtkWriter.cpp:68`) and by the thermal mesh counter (`:286`), which no writer reads. The
coupled warm restart is the one path not run.

## Also found this session

- **Issue 2, open:** `iv_results.csv` is truncated at the first save after a warm restart —
  `mFirstIVSave` starts `true` (`cl_FEM_Controller.hpp:468`) and `save_IV` opens with
  `std::ios::trunc` (`cl_FEM_Controller.cpp:4106`). Both reproducer runs lost the 0.05 s row.
- **Stale user-material plugins call the wrong function after `d9044f4`.** That commit added the
  virtual `Material::d2mudH2` (`cl_Material.hpp:995`), shifting every later vtable slot by one. A
  plugin built before it (`NI_coi/clean_x10_check/MatData/build/usermat.so`, 2026-10-06, against
  `belfem-0.9.201_commit`) calls `set_user_defined_function` through the slot now held by
  `set_bh_curve` (`:1081`, the virtual just before `:1130`), which aborts with "not implemented for
  material cu" (`cl_Material.cpp:680`, recovered with `journalctl -t belfem`). Rebuild every plugin
  against the running tree. No version or ABI stamp is checked at `dlsym`
  (`cl_Material_UserDefined.cpp:45`); one in `belfem_user_api.hpp` would turn this into a named
  error. [high]

## Open Questions

- Two-voice jury (Codex + Grok) on the commit, on a machine with both CLIs.
- Show the new test failing against the old line (mutation check).
- Issue 2, the IV csv truncation.
- A plugin ABI stamp.
- `scripts/scls_env.sh` does not recognise this machine's SCLS layout.

## Files Updated

- `src/fem/kernel/cl_FEM_Controller.cpp` — the `+1` with a two-line comment
- `tests/fem/test_WarmRestartFrameIndex.cpp` — new
- `tests/fem/CMakeLists.txt` — registration under `USE_MAXWELL`
- `todo/warm_restart_exodus_index.md` — the plan
