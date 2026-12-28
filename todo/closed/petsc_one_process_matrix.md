# PETSc on one process keeps the matrix of the first solve

**Date:** 2026-12-28
**Purpose:** DR-229; every solve uses the matrix it is given, on one process as on several
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6); found by Fable
**Status:** CLOSED 2026-12-28 ( DR-229 struck ). Implemented, audited by three seats, all suites in both builds on 1, 2 and 4 ranks. Record: `devlog/dl20261228_petsc_one_process_matrix.md`

## Defect

`PETSC::solve` on several processes sends the values of `aMatrix` to PETSc on every call. On one process it does
not look at `aMatrix`. `initialize` links the PETSc matrix once to the arrays of the first matrix ( `link_matrix`,
`MatCreateSeqAIJWithArrays`, no copy ); `petsctools_notify_matrix_update` exists and has no caller.

- Another matrix in a later call: PETSc solves the first one.
- The same matrix with new values: the operator is current, the preconditioner stays the first one. With `lu` and
  `preonly` the answer is that of the first matrix.

In the thermal loop the system matrix and the Jacobian are two matrices that share the structure arrays and differ in
the values. Picard comes first, so the system matrix is the linked one. A Newton step is therefore a Picard step
with the preconditioner of the first assembly of the run. A converged result is right, because the outer loop tests
the residual of the freshly assembled matrix. A caller without an outer loop has no such test.

## Steps

- [x] **R1** `solve`, one process: link the matrix on every call. Check first that rows, columns, right-hand side
  and format are those of the first call ( the vectors have a fixed length ); destroy the old PETSc matrix,
  create the new one on the arrays of `aMatrix`, hand it to the Krylov solver; check every status. The old matrix is
  destroyed without a look at its arrays ( Fable, run with unreadable memory ). Not taken: relink only if addresses and
  sizes differ. `SpMatrix::operator=` can put another pattern of the same size at the same address; with a
  notification only, `lu` then returned a wrong answer without an error ( Fable, run ).
- [x] **R2** remove `petsctools_link_matrix` and `petsctools_notify_matrix_update`, which nothing calls; correct the
  comment on repeated solves in `solve`.
- [x] **R3** tests, one process, residual computed from the test's own matrix: A, B with the same pattern, C with
  another pattern, A again; the child of a matrix ( the thermal case ); another pattern written to the same addresses; values changed in place
  with `lu` + `preonly`; the same with `ilu`, `asm`, `jacobi` and a cap of iterations that only a fresh preconditioner
  keeps; a soft failure, then a good solve; another size is refused.
- [x] **R4** gates: suites in both builds, 1, 2 and 4 ranks; one of the affected decks before and after.

## What could break

A new preconditioner per solve costs time that the old one saved, `lu` also a new ordering. A failed factorization
( zero pivot ) can now occur at any solve instead of only at the first, and it aborts, as on several processes. The
thermal solves of the four affected decks take other iterates and may take other steps.
