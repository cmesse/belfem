# Warm Restart Overwrites the Last Exodus Frame

**Date:** 2026-12-09
**Purpose:** A warm restart from `memdump.hdf5` writes its first Exodus frame under the index of
the previous run's last frame, so that frame is lost. Fix: the loader resumes the output counter at
the dumped index + 1.
**Module:** `src/fem/kernel` (`Controller::load_memdump`)
**AIs involved:** Claude (diagnosis + plan), Codex + Grok (plan jury, code jury)
**Status:** CLOSED 2026-12-12 — fix and test landed in `725f72c`; two-voice jury done, its test findings corrected; mutation check passed in a scratch debug build (§5.1). The truncated `iv_results.csv` is DR-209. Devlogs `dl20261209_warm_restart_exodus_index.md`, `dl20261212_debt_rows_193_200_204_205_206.md`.

> **Scope guards:**
> - Only the Exodus `.e-s` frame index. The `iv_results.csv` truncation on warm restart
>   (`mFirstIVSave`, `cl_FEM_Controller.cpp:4106`) is a separate defect, out of scope here.
> - The memdump format does not change: no key added, no key's meaning changed.
> - Driver loops (`src/executables/belfem.cpp`) and `Mesh::save` are not touched.

---

## 1. Current Behaviour and How It Fails

Counter states below are **rank 0's**: `save()` runs only there (`cl_FEM_Controller.cpp:3946`), so workers' `mMeshTimeStep` drifts after the first save. Rank 0 writes the Exodus file and the dump, so the diagnosis is unaffected.

| Step | Code | Counter state (rank 0) |
|---|---|---|
| a step begins | `cl_FEM_Controller.cpp:245` (coupled), `:370` (segregated magnetic): `mesh()->time_step() = mMeshTimeStep` | mesh = `N`, controller = `N` |
| Exodus save | `cl_FEM_Controller.cpp:3968-3969`: `tMesh->save( aFilename ); ++mMeshTimeStep ;` — writes `<label>.e-s.<N>` (`cl_Mesh.cpp:360-385`) | mesh = `N`, controller = `N+1` |
| dump | `save_memdump` → `Mesh::save_meta` stores `timestep = mTimeStep` (`cl_Mesh.cpp:2878`) | dump = `N` |
| warm start | `load_meta` restores `mTimeStep` (`cl_Mesh.cpp:2895`); `mMeshTimeStep = mKernel->mesh()->time_step();` (`cl_FEM_Controller.cpp:5327`) | controller = `N` |
| first save after restart | writes `<label>.e-s.<N>` again | **previous run's frame `N` overwritten** |

Dump call sites (the only ones in the built tree; `hphirun`/`hphiTrun` are commented out in
`src/executables/CMakeLists.txt:43-48`): `belfem.cpp:246-248` and `:302-304`, each
`save_IV → save( tExodusFile ) → save_memdump` inside one `if ( save() || final )` block. So every
dump the current drivers write records the index of the frame just written. This is a property of
the drivers, not an enforced contract: `save_memdump` is public (`cl_FEM_Controller.hpp:589`) and
does not check that a frame was written. `mMesh` and `mKernel->mesh()` are the same
object (`cl_FEM_Controller.cpp:81`). [confidence: high — source trace]

**Bottom line:** the dumped `timestep` is the *last written* index, and the loader treats it as the
*next* one.

## 2. Mechanism and the Rejected Alternative

Load side: `mMeshTimeStep = mKernel->mesh()->time_step() + 1 ;` at `cl_FEM_Controller.cpp:5327`.

Rejected — storing the next index in the dump (move the mesh counter forward in `save()`, or a new
`meta` key): existing dumps hold the last-written index and can't be told apart from new ones, so
the first variant leaves every existing dump overwriting, and the second needs the `+1` fallback
anyway. The first variant also breaks the `timestep`/`timestamp` pairing (both describe frame `N`
today).

## 3. Plan Steps

- [x] **R1** — change `cl_FEM_Controller.cpp:5327` as in §2, with a comment of at most two lines:
  the dumped `timestep` is the last Exodus index written, because the drivers dump right after
  `save()`. No `UINT_MAX` guard unless O2 decides otherwise.
- [x] **R2** — regression test (see O1), in `tests/fem/`, registered in `tests/fem/CMakeLists.txt`.
  Observable: `mesh()->time_step()` after `initialize_timestep()` on the reloaded controller (`:245`),
  no new accessor.
- [x] **R3** — `scripts/check_comments.py` on the changed files; syntax gate
  (`-fsyntax-only -std=gnu++17` with the tree's warning flags).
- [x] **R4** — code jury on an own-files-only diff (R7).
- [◐] **R5** — gate, run by the user (see §5). Reproducer run 2026-12-09 on the NI coil x10 deck
  (`save every : 50 ms`, killed after the 50 ms frame, restarted). Old binary: 3 frames, `.00001`
  holds t = 0.10 s — the 0.05 s frame was overwritten. Patched binary: 4 frames at 0.05 / 0.10 /
  0.15 / 0.20 s. Warm path confirmed indirectly: `iv_results.csv` starts at 0.10 s in both runs
  (truncated on restart, the out-of-scope Issue 2); banner log not kept. `make check-fast` 1st run: only the new test failed, in its hand-built fixture (boundary condition without dof manager/function); test reworked onto the `MaxwellFactory` path of `test_AutoPinGauge.cpp`; 2nd run (19:14) all suites pass, `WarmRestart.FirstFrameFollowsTheDumpedFrame` OK (1.65 s), its banner reads `resuming at t = 4.0000 ms, next step 5`. Not yet shown to fail against the old line (optional mutation check).
- [◐] **R6** — devlog + `devlog/README.md`; optional one sentence in the `restart` row of
  `doc/input_file_reference.md` (then a Codex language sweep; no key changes, so the schema is
  not touched).

## 4. What Could Break

| Risk | Assessment |
|---|---|
| A reader of `mMeshTimeStep` between `load_memdump` and the first step | `mesh()->time_step()` is reassigned from `mMeshTimeStep` at the start of every step (`:245`, `:370`); `mMesh2->set_time_step( mMeshTimeStep )` (`:286`) also runs inside a step. No other reader found. [medium-high — grep of `mMeshTimeStep`, `time_step()`] |
| A dump not preceded by an Exodus save | not reachable from the current drivers (§1). If one is added later, the mesh counter would already be `N+1` and the loader would skip to `N+2`: a gap, no loss |
| Crash after the Exodus write, before `save_memdump` opens the dump | the previous complete dump (`N-1`) is on disk; the restart recomputes step `N` and rewrites the orphan file `N` — correct |
| Crash inside `save_memdump` | `FileMode::NEW` truncates the previous dump on create (`cl_HDF5.cpp:47`, `H5F_ACC_TRUNC`); the rerun is cold, not off by one. Pre-existing, out of scope |
| Old dumps | for dumps the loader otherwise accepts (the BDF triple is mandatory, `cl_FEM_Controller.cpp:5341`) `timestep` has the same meaning, so `+1` is right |
| `uint` wrap at `UINT_MAX` | `N+1` would wrap to 0 (`typedefs.hpp:30`). Needs 4.3e9 frames; the live `++` at `:3969` has the same limit. See O2 |
| Postprocessing that globs `.e-s.*` | numbering stays contiguous; only the duplicate index disappears |
| MPI | `time_step()` is broadcast before line 5327 (`:5324`); every rank computes the same `+1` at restart entry. Later saves increment on rank 0 only (pre-existing, harmless: only rank 0 writes) |

## 5. Gate

1. **Reproducer (user runs),** in a fresh directory with a short deck (e.g. `examples/dipole`):
   - run 1 with `simulation time` T1. Record the last index `N` and its actual time `tN`
     (`ncdump -v time_whole`; `tN` can exceed T1, the final save fires at `time >= simulation time`).
     Confirm `.e-s.<N+1>` does not exist;
   - set T2 > `tN` and rerun. Pass only if all hold: the log shows the `WARM RESTART` banner at `tN`;
     `.e-s.<N>` still holds `tN`; `.e-s.<N+1>` exists with a time > `tN`.
   - Without the banner check a cold rerun passes falsely (it rewrites `1..N` with the same times).
     Before the fix, `.e-s.<N>` holds the first restarted step's time.
2. **`make check-fast`** (and R2 passing).

### 5.1 What DR-206 still owes (planned 2026-12-12, Claude Opus 5.5)

- [x] **R7** Two-voice jury on `725f72c`, source and test only
  (`tmp/ai_exchange/review_warm_restart_exodus_index.diff`), at the critical-framework depth. It covers
  the plan (§1–§4) and the code in one round, because both were reviewed by Codex alone.
- [x] **R8** Mutation check, in a scratch worktree and a scratch build tree (the shared trees stay
  untouched): build `test_fem`, run `--gtest_filter=WarmRestart.*` → pass; revert the `+ 1` at
  `cl_FEM_Controller.cpp:5329`, rebuild, run → must fail with `tRestartedStep` 2 instead of 3 and no
  `.e-s.00003`; restore, run → pass.
- [x] **R9** (DR-209) `iv_results.csv` is truncated by the first save after a warm restart (`mFirstIVSave`,
  `cl_FEM_Controller.cpp:4106`): out of scope here, gets its own register row so that closing this plan
  does not lose it.
- [x] **R10** DR-206 struck and archived, this plan moved to `todo/closed/`. (after: R7–R9)

## 6. Open Questions

- **O1** — the regression test's form. `Controller` has never been built in a unit test.
  The `LinkedPoisson` fixture (`tests/fem/test_BdfTimestepMethod.cpp:676-735`) builds a Kernel with
  an `IWG_Timestep` and a linked DofManager, enough for the `Controller` constructor.
  Revised design (Codex F2): a fresh controller's dump is rejected on load — `mDeltaTime` starts NaN
  (`cl_FEM_Controller.hpp:49`, load check `cl_FEM_Controller.cpp:5232`) and an unstepped IWG has
  step count 0 (`cl_IWG_Timestep.cpp:670`). So: `set_params` with a timestep section (the only route
  to a finite `mDeltaTime`, `cl_FEM_Controller.hpp:565`; needs an `input::Section` built in the
  test) → `initialize_timestep()` → `save` → `save_memdump`; fresh fixture + controller →
  `load_memdump` → `initialize_timestep()` → assert `mesh()->time_step() == N + 1`. Use a case where
  the running step differs from the frame index, so restoring the wrong counter also fails.
  Fallback: reproducer only, gap logged in `todo/test_gap_backlog.md`. [feasibility: medium]
  **RESOLVED 2026-12-09 → attempt the test now (decided, user).**
- **O2** — guard the `+1` against `UINT_MAX` with a `BELFEM_ERROR` (Codex F5)? Recommendation: no;
  unreachable, and the live increment has the same limit. User's call.
  **RESOLVED 2026-12-09 → no guard (decided, user).**

## 7. Audit Trail

- `tmp/ai_exchange/review_warm_restart_exodus_index.md` — plan round 2026-12-09: first dispatch
  failed (no CLIs installed); Codex-only rerun (`gpt-6.2-astra` / `high`, via CBorg) by user
  decision, 5 findings, all confirmed by source trace, folded in as v2. Grok absent: a two-voice
  round (plan + code) is owed on a machine with both CLIs.
