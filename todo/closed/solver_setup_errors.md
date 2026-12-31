# Solver errors in setup, shutdown and retry

**Date:** 2026-12-31
**Purpose:** DR-233. The cases that DR-232 left open: PETSc setup calls, creating and releasing a MUMPS instance, and the MUMPS retry that
loses the warning about dropped entries.
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6), Codex (Astra), Grok, Fable
**Status:** CLOSED 2026-12-31. Implemented, audited, corrected, corrections re-read by Codex, all suites passed in debug and release. Record: `devlog/dl20261231_solver_setup_errors.md`.

> **Scope guards:** no solver option, default or input key changes. PARDISO is DR-231. A PETSc call that fails on one rank while the others wait
> inside the same call cannot be repaired by the wrapper.

## 1. Current behaviour

| # | Case | Mechanism | Can it occur? | Evidence (sandbox) |
|---|---|---|---|---|
| D1 | the installed PETSc does not know the preconditioner: a release build goes on with PETSc's default | the status of `PCSetType`, `KSPSetType` and others is checked with `BELFEM_ASSERT` only | **yes: `preconditioner : spai` in a deck; SCLS builds PETSc without SPAI** | run, release: `ilu` on 1 rank, `bjacobi` on 4; PETSc prints an error, BELFEM does not stop |
| D2 | MUMPS drops an entry out of range and runs out of workspace in the same solve: the solution of an incomplete matrix without a message | `escalate_workspace()` repeats with JOB 5; MUMPS clears INFO(1) at entry and only an analysis reports dropped entries | needs a defect of the assembly; none is known | run, 1 and 4 ranks, debug and release: no error. Without the workspace failure the same entry is reported |
| D3 | a PETSc setup call fails on one rank: that rank raises alone | every rank checks its own status | no case known ( memory ) | by reading |
| D4 | the instance pool is full on one rank only: that rank returns, the others wait in `DMUMPS` | `mumpstools_create_solver` decides per rank | no: create and free are collective | failure injected, 4 ranks: time limit reached |
| D5 | MUMPS reports an error on release: rank 0 raises, before the state is cleared and also out of the destructor; the other ranks go on | `MUMPS::free()` | no case known | failure injected, 4 ranks: rank 0 stays "initialized" |
| D6 | after a hard MUMPS error the wrapper still takes its factors for valid | `mMatrix` is reset on a soft failure only | only if the caller catches the error | run: `freeze_factorization()` accepts the matrix |

D1 is a defect of a normal run. D2 is a silent wrong result behind another defect. D3 to D6 are hardening, asked for by Christian on 2026-12-31.

## 2. Change

- [x] R1 `petsctools_check( status, function )`: reduces a flag and raises on all ranks, also in release. Used for every PETSc call whose failure changes the
  solution. Left: `KSPView`, `KSPGetIterationNumber` ( print only ), the destroy calls, `PetscFinalize`.
- [x] R2 the retry repeats the same JOB: after JOB 6 it analyses again. One line less. Alternative: the master scans the indices ( about ten lines, no second analysis ).
- [x] R3 `mumpstools_create_solver`: the barrier before JOB -1 becomes an `MPI_ALLREDUCE` of "slot found"; the status is INFOG(1), the same on every rank.
- [x] R4 `MUMPS::free()` finishes the cleanup and then prints an error of JOB -2 to stderr on every rank, instead of raising. **Behaviour change:** a release
  build no longer aborts there.
- [x] R5 a hard MUMPS error resets `mMatrix` and the frozen scope, as a soft one does.
- [x] R6 six tests in `test_SparseMPI.cpp`: retry with a dropped entry, ninth instance, hard error, unknown preconditioner, unknown Krylov method, the check itself.
- [x] R7 input contract, both files, and the guide: `spai` needs a PETSc with SPAI and is refused otherwise.

- [x] R8 ( after the code round, Christian: repair ) `petsctools_get_local_vector` and `petsctools_set_local_vector` restore the array before the collective check.

Not repaired: if a PETSc object was created on some ranks only, the ranks differ in what they clean up. No trigger is known; release aborts.

## 3. Cost

R1 adds about twelve one-integer reductions per PETSc solve on several ranks. 4 ranks, 40 unknowns, 3000 solves, two pairs of runs: 4.18 against 4.26 ms and 3.37 against
3.41 ms per solve ( new against old, busy machine ): not measurable ( measured with ten ). R2: one more analysis per retry, up to five, only when the workspace fails right after an analysis.

## 4. Gate

The six new tests on 1, 2 and 4 ranks, debug and release, red on the old code where the build can show it ( D1 only in release ). A slot missing on one rank only and a failing JOB -2 cannot be triggered
by a test; the injected failures are run once in the sandbox, old against new. Then `test_sparse`, `test_sparsempi`, mutants, and all suites once in debug and release.
