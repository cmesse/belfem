# Solver errors in setup, shutdown and retry

**Date:** 2026-12-31
**Purpose:** Record DR-233: the solver cases that DR-232 left open, and what is still not covered
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6), Codex (gpt-6.3-astra, high; re-read xhigh), Grok (grok-4.7, high), Claude Fable as blind third seat, Codex (gpt-6-luna, medium) for the comments

## What changed

| Case | Before | Now |
|---|---|---|
| **PETSc does not know the preconditioner** ( `preconditioner : spai`; PETSc from SCLS has no SPAI ) | release solved with `ilu` or `bjacobi`, without a BELFEM error | all ranks raise at the first solve |
| **MUMPS drops an entry and runs out of workspace in the same solve** | the retry cleared the warning, the solution belonged to an incomplete matrix | the retry repeats the JOB with its analysis, the warning is reported |
| a PETSc call fails on one rank | that rank raised alone, in debug only | `petsctools_check` reduces a flag, all raise, also in release |
| no free MUMPS slot on one rank only | the others waited in MUMPS | all refuse |
| MUMPS reports an error on release | rank 0 raised before the cleanup, also out of the destructor | cleanup first, then one line per rank on stderr. **A release build no longer aborts there** |
| a hard MUMPS error | the wrapper took its factors for valid | analysis and factors are discarded |

The first two are defects, the second only behind an assembly error; none is known. The rest is hardening, chosen by Christian.
The guide no longer says that rank 0 supplies the solver settings: every rank sets them, with the same arguments. The input contract says in
both files that `spai` needs a PETSc with SPAI.

## Rulings by Christian

- A failing MUMPS shutdown is reported, the run goes on.
- The retry analyses again instead of scanning the indices: less code, one more analysis per retry.
- A PETSc vector that could be opened is closed before the collective error, though no case is known.

## Audit

Plan and code by all three seats; no defect of a normal run was found in the code. Corrected afterwards: the shutdown report ( the old one could
itself raise in the destructor ), tests that accepted too much, outdated comments. **My own error:** I had tightened a residual limit from
the approved 1e-6 to 1e-9 after the last run; it failed on 1 and 2 ranks and went back. Codex re-read the corrections and accepted them, with
remarks on wording only.

The wording remarks were then corrected ( one error text, comments, the name of one test, `Cell` for `std::vector` in a test, one sentence of the
memory guide ). **These last edits were not re-read by an auditor**, only swept for language.

## Evidence

- All 21 suites passed in debug ( Armadillo ) and release ( Blaze ), with raised time limits, on `903a37d` plus this change.
  After the last wording edits only `test_sparse` ( 1 rank ) and `test_sparsempi` ( 2 and 4 ranks ) were repeated, in both builds: passed.
  `8bfabe1` ( mesh reader, another session ) came in between and is not part of these runs.
- The six new tests also on 1 rank, by hand: CTest registers `test_sparsempi` on 2 and 4.
- Six mutants red on 4 ranks before the corrections. The one for the hard error was repeated on the corrected test, the one for the slot was not.
- By injected failure only, 4 ranks, old against new: a slot missing on one rank, a failing JOB -2, a vector that does not open on one rank.
  **The ninth-instance test does not prove the agreement on the slot**; the old code refuses a full pool too.
- Cost of the checks per PETSc solve: not measurable ( 4.18 against 4.26 ms ).

## Not covered

- PETSc objects created or assembled on some ranks only; a PETSc call that fails while the others wait inside it.
- A failing creation of a MUMPS instance ( JOB -1 ): its slot; no trigger but a broken installation.
- PARDISO is DR-231.

## Follow-up 2027-01-01

Leftovers removed from `cl_SolverMUMPS`: the members `mNumRows` and `mNumNonZeros` ( their only reader was the old shutdown message ) and two
parameters of `error_message()` that nothing read. Codex ( gpt-6.1-terra, high ), Grok and Fable found the removal of the members safe; the
parameters were read by Codex alone. `test_sparse` and `test_sparsempi` on 2 and 4 ranks passed in debug and release, no other suite.
