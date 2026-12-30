# Solver errors of one rank are raised on all ranks

**Date:** 2026-12-30
**Purpose:** Record DR-232: MUMPS and PETSc refuse on all ranks together, and what this does not cover
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6), Codex (gpt-6.3-astra, high), Grok (grok-4.7, high), Claude Fable as blind third seat, Codex (gpt-6-luna, medium) for the language

## What this is

**Hardening, chosen by Christian.** I had first called it a possible hang and corrected that: in release a failed check aborts the job, in
debug the throwing process ends and mpirun stops the others. A hang needs a `catch` on the way: a test, or by reading the table build of
an alloy in debug.

## What changed

| Case | Before (debug, 4 ranks, run) | Now |
|---|---|---|
| `KSPSolve` returns an error | rank 0 raised, the others waited | a flag is reduced, all raise, each names its own code |
| freeze with the wrong matrix | the master raised alone, and the scope stayed armed | all raise; not armed, and an earlier freeze is kept |
| solve with another matrix while frozen | the job died with MUMPS -3 | the refusal travels in place of the JOB; the index base is untouched |
| MUMPS drops entries out of range | the master raised alone, the bad analysis stayed | all raise from INFOG(1); the next solve analyses again |
| NaN in the solution of PETSc, debug only | rank 0 raised, the others waited | all raise |

MUMPS needs no additional message in a solve. PETSc needs one instead of three, and one more in debug.

## Audit

No auditor rejected the plan or the code. Corrected after the code round: ranks without the warning reported "0 faulty entries"; the
Blaze build copied the right-hand side before the refusal; a line without effect; missing tests. A re-read by Codex then found that one of
the new tests set a PETSc option on one rank only, which a debug build of PETSc may answer with a hang. The edits after this re-read
( that test, one unfreeze, the wording of the contract ) were not re-read.

## Evidence

- `test_sparse` on 1 rank, `test_sparsempi` on 2 and 4 ranks, debug ( Armadillo ) and release ( Blaze ): passed on the final code.
- 15 mutants, each turns a test red. The five for the last two changed tests were repeated on the final tests.
- All suites: release 21 of 21. Debug 18 of 21; `femmpi_np4` and `femtimempi` on 2 and 4 ranks reached their CTest limit ( 300 and 900 s )
  on a busy machine without a failed test. Repeated in parts without the limit: every test passed or skipped itself, none failed.
- The suites ran on `67dbeb2` plus this change. Afterwards only comments changed.

## Not covered

- MUMPS drops an entry and runs out of workspace in the same solve: the retry clears the warning. Read in MUMPS 5.8.2, not run. No assembly
  is known that produces such an entry. Christian: record only.
- Errors inside PETSc's own setup calls; a MUMPS setup or shutdown that fails on one rank only.
- A debug build of PETSc: that branch of the test was not run here.
- PARDISO is DR-231.
