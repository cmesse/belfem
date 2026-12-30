# Solver errors that only one rank raises

**Date:** 2026-12-30
**Purpose:** DR-232. When MUMPS refuses a matrix against frozen factors, or `KSPSolve` returns an error, all ranks shall
raise the error together, so that a caller that catches it can go on. The master judges, every rank gets the verdict.
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6), Codex (Astra), Grok, Fable
**Status:** CLOSED 2026-12-30. Implemented, audited, corrected after the code round, all suites passed in debug and release. Record: `devlog/dl20261230_solver_errors_on_one_rank.md`.

> **Scope guards:** hardening. No solver option, default, input key or result changes. An error that PETSc returns on one
> rank while the others are still inside `KSPSolve` cannot be repaired by the wrapper. PARDISO is DR-231.

## 1. Current behaviour

A failed check aborts the job in release (`src/core/assert.hpp:162-167`). In debug it throws on the failing rank, as `assert.hpp`
intends. Without a handler no destructor ran in our build ( the language leaves it open ), the process ends and mpirun stops the others (small MPI program, 4 ranks: 2 s).
**With a `catch` on the way the destructors run, and `MUMPS::free()` waits for the other ranks** (same program with a rethrow:
time limit reached). One such path is known in `src`: the table build of an alloy (`cl_Material_Alloy.cpp:233-246`) solves with
MUMPS through `cl_DatabaseProjector.cpp`. It needs D6, thus a defect of the assembly, in a debug build on several ranks. Read, not run.
Otherwise only a test catches.

| # | Failure | Mechanism | Evidence (debug, 4 ranks) |
|---|---|---|---|
| D1 | `KSPSolve` error: one rank raises, the others wait in the `allreduce` of the verdict | `if( rank == tBadProc )` around the check, `PETSC::solve` | run: only rank 0 prints error 91, the test hangs. All ranks had returned 91 |
| D2 | a wrong matrix is refused by the master; the others wait for the job and take the next broadcast for it | the master raises in `select_job()`, before `broadcast( tJob )` | run: the job dies with MUMPS error -3 |
| D3 | `freeze_factorization()` refuses on the master only | check inside the master branch | run: three ranks report no exception |
| D4 | after a refused freeze the scope is armed, on the master without an identity | `mArmed = true` before the check | run: `factorization_is_frozen()` is true on all ranks. The next solve would be JOB 3 for any matrix |
| D5 | after a refused solve the matrix stays in the Fortran index base | `set_indexing_base( Fortran )` before `select_job()`, restored only at the end | run: `indexing_base()` is 1 on the master after the refusal |
| D6 | entries out of range that MUMPS dropped are reported on the master only; the analysis without them is kept | `check_warnings()` reads the local INFO(1) | run: the job dies. INFOG(1) is 1 on all ranks |
| D7 | NaN in the solution of PETSc, debug only: rank 0 raises, the others wait in the barrier | check after `collect_lhs` on rank 0 | run with PREONLY, no preconditioner, NaN in the right-hand side: time limit reached |

## 2. Change

- [x] R1 `MUMPS::freeze_factorization`: the master compares, one `int` is broadcast, all raise, then arm. A refused second freeze keeps
  the first. The contract in `cl_SolverWrapper.hpp` and the guide say "collective".
- [x] R2 `MUMPS::check_frozen()` on the master, before the matrix is touched. A refusal travels as a negative code in the place of the JOB,
  and `check_job()` raises on all ranks. **No additional message**, and the workers never read their own `mArmed` ( all three auditors
  questioned the separate broadcast of the first version ). The shape message loses its six numbers.
- [x] R3 `PETSC::solve`: `allreduce` of a flag "`KSPSolve` failed", as STRUMPACK does; every rank prints its own code. Replaces collect, search
  and broadcast.
- [x] R4 dropped entries: the bit is tested in INFOG(1), which is the same on all ranks. No message. `mMatrix` is reset, so that the next
  solve analyses again. ( The frozen scope is not touched: an analysis never runs while the factors are frozen. )
- [x] R5 NaN check of PETSc, debug only: verdict of the master is broadcast.
- [x] R6 tests in `test_SparseMPI.cpp`, one per defect: `PetscReportsAnErrorOfKspSolveOnEveryRank` (message names `KSPSolve()`),
  `MumpsRefusesToFreezeAnotherMatrixOnEveryRank` (not frozen afterwards), `MumpsRefusesAnotherMatrixWhileFrozenOnEveryRank` (both overloads, index
  base, still frozen), `MumpsReportsDroppedEntriesOnEveryRank` (solves right afterwards), `PetscReportsANanSolutionOnEveryRank`.
  In `test_Solver.cpp`, one rank: refusal of a changed shape and of reallocated arrays, which no test covers today.

## 3. Left as it is

- `MUMPS::free()`: the master alone reports a failed JOB -2 and then keeps its solver ID. No case is known, and none could be produced.
- A failed creation of the MUMPS instance can differ between ranks (`cl_SolverMUMPS.cpp:252-287`, and the checks of `mSolverID`). The registry is
  kept in step by collective calls.
- Local errors of PETSc in setup, setters and vector access. The library gives no common verdict there.
- MUMPS drops an entry AND runs out of workspace in the same solve: the retry reuses the analysis and clears the warning, so the
  result belongs to an incomplete matrix without a message. Read in the source of MUMPS 5.8.2, not run. No assembly in BELFEM is known
  to produce such an entry. Christian, 2026-12-30: record only.
- After a hard MUMPS error `mMatrix` stays set; only a caller that catches the error could notice.
- The root of the broadcasts stays 0, as in the neighbouring calls; no solver with another master is built.

## 4. Gate

`test_sparse` on 1 rank and `test_sparsempi` on 2 and 4 ranks, started by CTest, debug and release. Fifteen mutants, at least one per defect, each turns
a test red. A test that hangs counts as red. Then all suites once in debug and release.
Prototype, debug, 4 ranks: the five parallel tests are red or hang on the old code and pass on the new one.
