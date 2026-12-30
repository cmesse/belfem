# Solver wrappers: a refused setup leaves a solver that can be destroyed and used again

**Date:** 2026-12-29
**Purpose:** Record DR-230: what was repaired in the solver wrappers, and what of it is hardening only
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6), Codex (gpt-6.3-astra, high and xhigh), Grok (grok-4.7, high and xhigh), Claude Fable as blind third seat, Codex (gpt-6-luna, medium) for the language

## What this is, and what it is not

Most of it is **hardening**. No case was found in which BELFEM's own use of the solvers gave a wrong result: the FEM kernel hands
square CSR matrices with fitting right-hand sides to PETSc and STRUMPACK and keeps its matrix. The crashes after a refused setup need a
failed check that throws, which happens in debug builds and tests; a release build aborts at the refusal. Christian asked for this review
of the list after the third jury round, when a repair was proposed for a case the contract excludes.

## The contract

Christian, 2026-12-29: once the solver is initialized, only the values of the matrix change. Same object, same size, format and
pattern until `free()`. Written down in `cl_Solver.hpp` and in the solver guide, Common Pitfalls 6.

## What changed

| Change | Kind |
|---|---|
| The flag "initialized" is set last; cleanup releases what exists; a freed wrapper is registered again | hardening |
| PETSc and STRUMPACK take square CSR matrices only, checked on every solve, all ranks refuse together | hardening. Before, a CSC matrix could give the solution of the transposed system in release |
| PETSc with METIS ordering in a build without METIS is refused at construction | reachable from a deck; the input schema already said so |
| STRUMPACK, MUMPS, UMFPACK refuse a right-hand side with another number of rows; STRUMPACK another matrix size | hardening |
| UMFPACK refuses a matrix that is not square | hardening |
| `DistMatrix` uses its stored row count after the setup | not an error under the contract; kept, it is simpler |
| `MUMPS::free()` keeps the two sizes for its error message | the kernel deletes the matrix before the solver; matters only if MUMPS reports an error at that point |
| SuperLU: debug assert that the arrays are those of the first solve | hardening, Christian's proposal |

## Uses that worked and are refused now

- A symmetric CSC matrix with PETSc ( Christian's decision; no caller ).
- Splines in a build without SuperLU fall back to STRUMPACK with a CSC matrix. In release that was right for a symmetric spline matrix.
- PETSc with `metis` on one process without METIS: the setting was ignored.

## Gates

macOS, gfortran 16.1; debug with Armadillo, release with Blaze.

| Check | Result |
|---|---|
| `test_sparse` | debug 145, release 142, UMFPACK variant 153 passed |
| `test_sparsempi` on 2 and 4 ranks, both builds | 19 passed on every rank |
| sources and tests without PETSc, without STRUMPACK, without both, without METIS | compile |
| each repair taken out once | red, except STRUMPACK's early refusal of the distributed format: the later check refuses the same input |
| all suites, both builds | 21 of 21 passed; the final SuperLU test was run after that in `test_sparse` only |

Two tests did not do their work at first: a mutant of the SuperLU assert did not compile and the old binary passed, and then the test passed
without the assert, because it had freed the first arrays. It now keeps them alive and fails without the assert.

## Not done

- The changes after the third round ( assert, MUMPS sizes, tests, comments ) were not re-read by an auditor.
- A failing MUMPS teardown was not produced; that repair is read only.
- UMFPACK is not part of any regular build. PARDISO is DR-231.
- Older, by reading ( Codex ): the checks on frozen MUMPS factors and an error inside `KSPSolve` are raised on one rank only.
- `solver::MUMPS` with a master other than rank 0 would skip the new check; no such solver is built.
