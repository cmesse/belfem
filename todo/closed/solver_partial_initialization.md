# A solver whose setup stops halfway must stay safe to destroy and to use again

**Date:** 2026-12-29
**Purpose:** DR-230. After BELFEM has refused a setup, a solver wrapper must be safe to destroy, must not count as
initialized, and must solve the next good system. After an error inside PETSc only safe cleanup is attempted; PETSc
does not promise more.
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6), Codex (Astra), Grok, Fable
**Status:** CLOSED 2026-12-29, DR-230 struck. Three code rounds; the changes after the third were not re-read. Record: `devlog/dl20261229_solver_partial_initialization.md`

> **Scope guards:** the relink on every solve on one process (DR-229) stays, with its five `PetscSolve` tests in
> `tests/sparse/test_Solver.cpp`. No change to a solver option, a default or an input key. Failures in `solve()` after a
> complete setup are out of scope. PARDISO is out of scope, DR-231: it needs MKL (Christian, 2026-12-29).

## 1. Current behaviour

A failed `BELFEM_ERROR` throws in debug builds and in `test_sparse`, and aborts otherwise (`src/core/assert.cpp:301`).
D1 to D7 therefore show in debug builds and tests. D8 shows in release builds.

| # | Failure | Mechanism | Evidence |
|---|---|---|---|
| D1 | undefined handles are destroyed | flag set first (`cl_SolverPETSC.cpp:349`), refusals at `:351-365`; no initial values in `st_SolverPetscData.hpp:54-67` and for `mNumCols`; `free()` destroys them (`:427-444`) | run: SIGSEGV in 8 of 8 runs when new memory is filled with a pattern, 0 of 8 without |
| D2 | second `delete` of the distributed matrix | `free()` does not reset `mDistMatrix` (`:432-435`) | run, 2 ranks: solve, `free()`, refused setup, destruction: SIGSEGV, also without the fill |
| D3 | half a setup is used | the flag stays true after the failure, so `solve()` skips the setup | run: after a refused CSC matrix a good one fails too; after a refused tolerance (`:494`) the next solve returns an error of 4.6e-5, a fresh solver 3.7e-13; after a refused 40 x 50 matrix a 30 x 30 one is refused |
| D4 | the other ranks wait for ever | CSC check on rank 0 only (`:357-362`) | run, 2 ranks |
| D5 | STRUMPACK: null or half-made solver at the next solve | flag first (`cl_SolverSTRUMPACK.cpp:93`); refusals of the distributed format (`:154-159`) and of a Krylov method such as CG (`strumpacktools.cpp`) | run: SIGSEGV, on 2 ranks and on 1 |
| D6 | UMFPACK: same order | `cl_SolverUMFPACK.cpp:43` | read |
| D7 | unnoticed failures of the setup | four KSP statuses unchecked (`cl_SolverPETSC.cpp:475-497`), vectors checked with `BELFEM_ASSERT` | read. The settings applied in every `solve()` have the same weakness and are out of scope |
| D8 | STRUMPACK solves the transposed system | a CSC matrix is caught only by a `BELFEM_ASSERT` on rank 0 (`cl_SolverSTRUMPACK.cpp:230`) | run, release, 1 rank: error 0.31 against A, 1e-15 against its transpose. Debug, 2 ranks (Fable): the other rank waits. The solver data of the FEM kernel only creates CSR |
| D9 | PETSc on several ranks solves the transposed system | nothing compares the format of a later matrix with the first one; on one process DR-229 does | run, release, 2 ranks: CSR, then CSC: error 0.31 against A, 2e-12 against its transpose |
| D10 | a matrix that is not square is handed to STRUMPACK and UMFPACK | no check | read |
| D11 | PETSc with METIS ordering, build without METIS: the ranks wait | METIS is called on rank 0 only; ParMETIS and PT-Scotch were refused in `Solver`, METIS was not | read, compiled without METIS |
| D12 | a right-hand side that is too short is read past its end | STRUMPACK checks it with `BELFEM_ASSERT` on several ranks only, MUMPS and UMFPACK not at all | read; the tests are red without the check |
| D13 | STRUMPACK and PETSc on several ranks read a deleted matrix | `DistMatrix` keeps a pointer to the first matrix and asks it for its rows in every solve | read; the test that deletes the first matrix is red on the old code; that test was removed again, it promised more than the contract |

D13 is not an error under the contract: the matrix object stays the same until `free()` ( Christian, 2026-12-29 ). D8 to D10 and D12 do not occur in BELFEM's own use.

**Bottom line:** the flag means "setup has started" where the code needs "setup is complete".

## 2. Approach

The flag becomes true as the last act of a complete setup, as in `MUMPS::initialize`. Cleanup releases what exists and
does not ask the flag. A refusal that depends on data of rank 0 is decided there, broadcast, and raised on every rank.

## 3. Steps

- [x] **R1** null values for the five PETSc handles; remove `PETSC::mNumCols`.
- [x] **R2** `Wrapper`: a protected guard against a second setup, called first by every wrapper but PARDISO; `Wrapper::initialize()` last.
  It also puts the wrapper back on the communicator's list, in its old slot, before anything is created; today a wrapper that was freed and used again
  is missing there. Correct the comment of `is_initialized()`.
  `PETSC::release()`: Krylov solver, matrix, vectors, then the distributed matrix; no PETSc call for a null handle, never
  raises, sets everything to null, `mPC` too (it belongs to the Krylov solver). `free()` is `release()` plus
  `Wrapper::free()`; `initialize()` calls `release()`, never `free()`.
- [x] **R3** `PETSC::initialize`: rank 0 decides on the format (~~a symmetric CSC matrix stays allowed~~ CSR only, O4),
  on the number of right-hand sides and on a square matrix; one broadcast on every rank, no refusal by a single rank before it.
- [x] **R3b** `PETSC::solve`: rank 0 compares the format with that of the first solve; the verdict travels with the vector lengths ( D9, found during the implementation ).
- [x] **R4** check the four KSP statuses and the vector allocation with `BELFEM_ERROR`.
- [x] **R5** STRUMPACK: `release()` split from `free()`; before anything is created refuse, on all ranks together, a CSC
  matrix, more than one right-hand side and an unknown distributed format; always active, the CSC check on every solve ( D8 ).
- [x] **R6** UMFPACK: guard first, flag last. SUPERLU: the same, and the options object is reused instead of deleted and
  allocated. MUMPS: only the guard, for the registration. ~~PARDISO~~: DR-231.
- [x] **R7** tests. `test_Solver.cpp`, one process: PETSc refused for CSC, two right-hand sides, a 40 x 50 matrix and a
  tolerance of 2; STRUMPACK for CG and CSC, twice. After each: not initialized, still on the communicator's list, then a
  good solve or, for STRUMPACK with CG, the same refusal. Solve, `free()`, refused, good solve. A second `initialize()` is
  refused and the solver still works. ~~A symmetric CSC matrix is accepted.~~ CSC is refused in every symmetry mode ( O4 ). The PETSc wrapper is also built in memory filled with a pattern ( D1 ).
  `test_SparseMPI.cpp`, 2 and 4 ranks: CSC for PETSc and STRUMPACK, distributed format for STRUMPACK, solve, `free()`,
  refused, destroyed. Throwing is switched on only around refusals that every rank raises, and restored on every path.
  Residuals come from the test's own matrix.
- [x] **R9** ( D10, D11 ) square check in STRUMPACK and UMFPACK; METIS refused in `Solver` on every rank if it is not linked.
- [x] **R10** ( D12 ) STRUMPACK, MUMPS and UMFPACK refuse a right-hand side of another length, on all ranks together; STRUMPACK also a matrix of another size than at the setup.
- [x] **R11** ( D13 ) after the setup `DistMatrix` uses its stored row count.
- [x] **R12** SuperLU: debug assert that the arrays are those of the first solve. MUMPS: `free()` keeps the sizes for its error message.
- [x] **R8** gates: `test_sparse` and `test_sparsempi` on 2 and 4 ranks, debug and release, then all suites. UMFPACK in a
  local build with `USE_SUITESPARSE=ON` (GPL, not distributed).
  Each repair is taken out once and must turn a test red. Exceptions: R4 and the order in `release()`, reviewed only.

## 4. What could break

- STRUMPACK with a CSC matrix stops in a release build instead of returning a wrong result ( R5 ).
- An unknown PETSc option on the command line stops the run instead of being only printed ( R4 ).
- A failure on one rank alone, such as a failed allocation, still leaves the flags different and the collectives of the ranks unmatched. Not covered.
- After a late refusal on one process the PETSc matrix points at the caller's arrays until the next setup or the
  destructor. Nothing reads them: `MatDestroy` does not look at borrowed arrays.
- One small broadcast per setup; STRUMPACK one more per solve, PETSc one more number in an existing one.

## 5. Open questions

- **O1** RESOLVED 2026-12-29 by the jury: UMFPACK is in the SCLS stack and can be run. PARDISO cannot: DR-231.
- **O2** RESOLVED 2026-12-29, two seats to one: registering again is part of R2, because reuse after `free()` is documented (`cl_Solver.hpp:151-155`).
- **O3** RESOLVED 2026-12-29, Christian: D8 is repaired here.

- **O4** RESOLVED 2026-12-29, Christian: CSR only. Second gap in the check of the PETSc matrix format (code jury, 2026-12-29). After D4, D8 and D9 an unsymmetric CSC matrix still gets through if
  the symmetry mode is undefined or is changed after the setup; run, error 0.31. The cause is one design choice: PETSc
  reads every matrix by rows, and a CSC matrix is accepted on the caller's word that it is symmetric. Proposal: accept CSR only, checked on every solve, as in
  STRUMPACK. No caller in the tree uses a symmetric CSC matrix with PETSc.
- **O5** RESOLVED 2026-12-29, Christian: D12 and D13, older defects found by the second code round, are repaired here, D12 also in MUMPS and UMFPACK.

## 6. Definition of done

- [x] every row of section 1 has a step
- [x] tests red on the old code, green on the new one, 1, 2 and 4 ranks, both builds
- [x] DR-230 struck without residue, plan moved to `closed/`

## 7. Audit trail

- `tmp/ai_exchange/petsc_one_process_matrix.md`, first report of D1
- `tmp/ai_exchange/review_solver_partial_initialization.md`, 40 points of three auditors, reconciled; own entry in `…_claude.md`
- second and third code round: `…_r2.md`, `…_r3.md`, both reconciled
