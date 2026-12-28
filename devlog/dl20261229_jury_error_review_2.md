# What the jury caught on 27 and 28 December

**Date:** 2026-12-29
**Purpose:** second round of the review of 2026-12-27: file the new errors of Claude and see whether the rules added then took effect
**Module:** doc/lessons_learned.md, doc/lessons_learned_evidence.md, .claude/skills/code-with-jury
**Verification:** documents only. The cited passages of INC-600 to INC-618 were opened again before filing; the counts rest on the readers' ledgers.

## Method

Three readers, one ledger each, local in `tmp/ai_exchange/error_ledger_20261229/`: Dirichlet, PETSc and CMake; circuit
coupling; small round and piecewise law. Left out: the nonfree threads and the cohomology threads, which have their own ledger.

## Result

179 rows, three of them repeats: 15 P0, 44 P1, 78 P2, 42 P3. 86 first caught in a plan, 45 from an earlier fix ( 30 of them in the
circuit thread ). The P0 are all from the circuit thread, where the ledger takes the auditor's grade; several need extreme values.

| Pattern | Evidence | Now in |
|---|---|---|
| A point of the jury gets no answer and comes back | four of four threads with two rounds; a P0 among them | new card L-26, skill step 5 |
| A test or a stopping rule compared with itself | circuit solver, material law | L-01, L-04, skill step 4 |
| One guard repaired five times | rounding allowance of the circuit | L-25 |
| A guard that infinity or a NaN passes | Dirichlet tolerance, step at rest | L-16 |
| A refusal on rank 0 only | four times in the circuit thread | L-11, skill step 4 |

## Did the rules of 2026-12-27 take effect

- Seen: deliberate breaks per fix, with the uncaught ones reported; "not re-read" stated in 4003702; in PETSc no error came from a fix.
- Not seen: a pre-registration on file, in any of the five threads. It may have been kept elsewhere.
- Broken: untracked files missing from the diff, twice; a plan step missing in the diff, twice.
- The stop at a second gap: no record of it in the circuit thread, where new versions followed the reports within minutes. The
  current as an unknown, which removed five findings at once, came with the fifth version. In the small round one case went to Christian.

The skill now asks for things that can be looked up: an own entry on disk, the untracked files compared with the diff, the number
of points and of answers, and the words "second gap in" in the plan.

## Corrected

DR-226 ( 13 ), filed by this session on 2026-12-27 and reported as confirmed from the source, was wrong: a branching tape never reached
the rim code. INC-614.

## Open

- `st_SolverPetscData.hpp` gives the PETSc handles no null values; if `initialize()` stops halfway, the destructor destroys undefined
  handles. Named in the plan and in the code round of DR-229, no answer on record. In no register.
- The piecewise law was uncommitted when it was read; its dispositions may change.
- The new steps are still procedure. No script checks them.
