# `matvec_csc`: take the per-thread copies of the result off the thread stacks

**Date:** 2026-12-29
**Purpose:** With `USE_BELFEM_OPENMP=ON` the CSC product crashes for large matrices. Repair it without changing the default build.
**Module:** `src/sparse`
**AIs involved:** Claude (Opus 5.6); analysis supplied by Christian
**Status:** CLOSED 2026-12-29. Reviewed by three auditors as plan and as code; gates below run on macOS with gfortran 16.1.

> **Scope guards:** `USE_BELFEM_OPENMP` stays OFF by default. No change to `matvec_csr`, to the ARPACK kernels or to MKL builds.
> The default build must run the same serial loop as today. Follows DR-155 (closed by switching the threading off).

## 1. Current behaviour

`matvec_csc` (`src/sparse/splinalg.f90:69-139`) scatters each column into `y`. Under `BELFEM_OMP` it uses
`reduction(+:y)`; `y` is an explicit-shape dummy, so gfortran puts one copy of `n * 8` bytes on each thread's stack. A worker
has 2 MiB on macOS, hence the limit of 262,144 rows. The kernel serves CSC products and transposed CSR products
(one call, `cl_SpMatrix.cpp:1589`).

Run on macOS, 4 threads, `OMP_STACKSIZE` unset: n = 1,000 right, n = 2,000,000 crash. The copy of the main thread is on the
main stack (8 MiB), so near 1,048,576 rows one thread is not enough to avoid the crash either (by reading, not run).

`-fopenmp` is on in every default build because the solvers need it. Only the `#ifdef BELFEM_OMP` keeps the
directives silent, so every new line belongs inside it.

## 2. Approach

One shared array `w( n, threads )`, allocated before the parallel region, one column per thread. Then add the columns to `y`
with a loop over rows that is parallel as well.

Compared with an allocatable copy inside the region and a critical block: the allocation status is tested once, outside the
region, so a failed allocation can fall back to the serial loop, and the summation is not serialized.
Compared with only raising `OMP_STACKSIZE`: that depends on the user's environment.

## 3. Steps

**Tightened after the plan jury:** `w` is `allocatable`; the parallel path returns, so the serial loop cannot add the product again;
`num_threads(nt)`; the team size is asked for by each thread and never shared; one region for clearing, scattering and summing; the
row loops use the same static schedule with `nowait`, so there is no barrier per copy; the test sets the thread count itself, uses
exact integers, empty rows, garbage in `y` and a dirtied heap, and has a team smaller than the maximum.

- [x] **R1** `matvec_csc` under `BELFEM_OMP`: `nt = omp_get_max_threads()`; with one thread or a failed allocation run the serial
  loop. Otherwise: each thread clears its own column, `omp do` over the matrix columns, then for each thread's copy an `omp do` over the rows.
  The team can be smaller than the maximum: take its real size inside the region and never read a column that no thread has cleared.
- [x] **R2** the serial loop stays textually as it is, after the `#endif`. Shorten the comment to what holds now.
- [x] **R3** test in `tests/sparse/test_SpMatrix.cpp`: call the kernel directly with a rectangular matrix of more than 262,144 rows, both
  index bases, `y` filled with garbage before, against a sum made row by row in the test. It runs in every build; only a build with the switch on tests R1.
- [x] **R4** documents: `doc/parallel_execution.md` (the section on `OMP_STACKSIZE` and the note on bitwise results),
  `src/sparse/doc/README.md`, `src/sparse/doc/sparse_usage_guide.md`, the comment at `CMakeLists.txt:82-88`. The switch stays off,
  the reason is then only that no gain has been measured.
- [x] **R5** gates: old and new kernel with 1, 2 and 4 threads and `OMP_STACKSIZE` unset; bounds checking; a team smaller than
  the maximum; a failed allocation; the machine code of the default build before and after; `test_sparse` in both builds and once with
  the switch on.

## 4. What could break

- Results with the switch on differ from the serial ones in the last bits, as they did with the reduction.
- Memory: `n * 8` bytes per thread on the heap for the time of the call, allocated on every call. For small matrices this costs more than
  it saves; no threshold is proposed, because nothing has been measured and the switch is meant for measurements.
  This is a deliberate exception to the rule against allocation in repeated calls. A saved buffer would stay allocated and would be shared
  by two threads that call the kernel. Where the system promises more memory than it has, `stat` does not report the shortage.
- No nightly build has the switch on, so the threaded path is tested only by hand.
- The `nowait` on the row loops is right only while all of them use the same static schedule. The test does not reliably catch a change
  of the schedule; the comment in the kernel is the guard.
- With the switch on, the ARPACK kernels are threaded too. They use no array reduction; not tested here.

## 5. Open questions

- **O1** Does the switch deserve to be on by default after this? Proposal: no. The product runs on rank 0 only and is small beside assembly and factorization.

## 6. Definition of done

- [x] the old kernel fails and the new one passes the large case with the switch on
- [x] the default build runs the same serial code
- [x] documents say what holds
