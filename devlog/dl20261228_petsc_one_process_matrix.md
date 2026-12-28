# PETSc on one process solves the matrix it is given

**Date:** 2026-12-28
**Purpose:** DR-229
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6); found by Fable. Plan and code jury: Fable, `gpt-6.3-astra` high, `grok-4.7` high; sweeps `gpt-6-luna` medium
**Verification:** all suites in Release/Blaze and Debug/Armadillo ( sandbox ), MPI programs on 2 and 4 ranks; the sparse suites once more after the last rewording of comments and one message
**Exchange:** `petsc_one_process_matrix`

## Summary

On one process `PETSC::solve` linked the PETSc matrix once, to the arrays of the first matrix, and never looked at
`aMatrix` again. A second matrix was ignored; new values in the same arrays changed the operator but not the
preconditioner. In the thermal loop the system matrix and the Jacobian are two matrices with common structure, and Picard
comes first: a Newton step was a Picard step with the preconditioner of the first assembly. Converged results were right,
because the outer loop tests the residual of the current matrix.

## What landed

`solve` checks rows, columns, right-hand side and format against the first call, before the solution vector is touched,
and `relink_matrix` replaces the PETSc matrix on every call. There is no test for equal addresses: `SpMatrix::operator=` can put
another pattern of the same size at the same address, and with a notification alone `lu` then returned a wrong answer
without an error. The old matrix is destroyed without a look at its arrays ( Fable, run with unreadable memory ).
`petsctools_link_matrix` and `petsctools_notify_matrix_update` had no caller and are gone.

## What the juries changed

All seats approved both rounds with changes. Code round: the size check moved ahead of the resize of the solution, the
status of `MatDestroy` and the format are checked, the test overwrites the arrays in place instead of relying on the
allocator, and a wrong right-hand side alone is tested. Fable found that the first test file did not compile.

## Evidence

Five `PetscSolve` tests, four of them new. Caught: the old code ( 4 tests fail ), notification only ( 2 ), relink only if the
address differs ( 2 ), the same plus notification ( 1 ), no check of the right-hand side, no check of the format. A missing
check of the columns is not caught: PETSc refuses the matrix itself.

`tape_with_contact_and_defect` to 40 ms, old against new: same steps, none rejected, 48 against 46 iterations, J equal to
4e-6 of its maximum. The tape does not heat there, so this shows no harm and no gain. The gain in a quench is not measured.

## Files Updated

`cl_SolverPETSC.{hpp,cpp}`, `petsctools.{hpp,cpp}`, `test_Solver.cpp`, `sparse_usage_guide.md`, `todo/closed/petsc_one_process_matrix.md`
