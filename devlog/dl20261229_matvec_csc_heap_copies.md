# `matvec_csc`: the per-thread copies of the result are on the heap

**Date:** 2026-12-29
**Purpose:** Record the repair of the CSC product for builds with `USE_BELFEM_OPENMP=ON`
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6), Codex (gpt-6.3-astra, high), Grok (grok-4.7, high), Claude Fable as blind third seat, Codex (gpt-6-luna, medium) for the language

## Why

DR-155 was closed by switching BELFEM's own threading off. The defect stayed in the source: with the switch on,
`reduction(+:y)` puts one copy of the result on each thread's stack, and a large product crashes. Christian asked for the
repair as long as the default build does not change.

## What changed

- `splinalg.f90`, `matvec_csc`: one allocatable column per thread, a parallel loop over the matrix columns, then a parallel
  sum over the rows. With one thread, or if the allocation fails, the serial loop runs. All of it is inside `#ifdef BELFEM_OMP`.
- `test_SpMatrix.cpp`: a test that calls the kernel directly, with integers and a closed form, up to 300,000 rows. The two
  tests that set the thread count now restore it.
- `doc/parallel_execution.md`, the sparse README and guide, `CMakeLists.txt`: they described the crash as present. The switch stays off.

## Gates

macOS, gfortran 16.1, Armadillo, debug flags for the test; `OMP_STACKSIZE` unset.

| Check | Result |
|---|---|
| old kernel, switch on, 4 threads, 2,000,000 rows | crash; 1,000 rows right |
| first draft of the new kernel, same case | relative error 1.5e-16 |
| default build, `splinalg.f90` at -O2, 32- and 64-bit indices | same assembly before and after |
| matrix tests, kernel with the switch on, and off | 78 of 78 each |
| kernel with bounds checks; forced allocation failure | new test and thread-count test pass |
| all copies summed / no return / copy not cleared / one copy summed / `y` not reset | the new test fails for each |
| test file without OpenMP | compiles |

Not run: Linux, Intel compilers, the whole suite with the switch on, any timing. The nightly builds have the switch off.

## Jury

The plan round accepted the design and asked for a test that fixes the thread count, a dirtied heap, a team smaller than the
maximum, and no barrier per copy. The code round found no fault in the kernel. Two seats found that the test did not compile without
OpenMP (an unused variable under `-Werror`), and all three found sentences in the guides that said too much. All are repaired; these last
repairs were not re-read by an auditor. Kept on purpose: the allocation in every call, because the switch is meant for measurements.
