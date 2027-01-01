# A build without ARPACK links again

**Date:** 2027-01-01
**Purpose:** Guard of the shift-invert eigenvalue solve
**Module:** fem/kernel
**AIs involved:** Claude Opus 5.6 ( change ); jury: Fable, gpt-6.3-astra high, grok-4.7 high; comment sweep gpt-6-luna medium
**Status:** done
**Verification:** sandbox build Release/Blaze with `USE_ARPACK=OFF`, `USE_PARPACK=OFF`: the old code fails to link, the new one builds, 21 of 21 tests pass, MPI on 2 and 4 ranks
**Exchange:** `review_curved_flag_second_order` ( item B )

## Summary

`EigenValues::run_shift_invert` calls `arpack_si_step` and `arpack_si_extract` but was guarded by `BELFEM_MUMPS` only. With
`USE_ARPACK=OFF` these two symbols are missing, and `belfem`, `test_circuit`, `test_homology`, `test_fem`, `test_femmpi` and
`test_femtimempi` did not link. The guard now needs both libraries. With ARPACK on, the compiled code is unchanged.

## What the jury added

All three seats approve the guard and found no other unguarded call. In a build without ARPACK the condition number of a deck still stops the
run: `compute_conditioning` asks for the largest eigenvalue first, and `run()` refuses with "Reconfigure with USE_ARPACK=ON". The comment in
`cl_FEM_Controller.cpp` promises NaN instead. Left as it is, because the deck asks for something the build can not do.

`USE_PARPACK` is on by default and needs ARPACK, so both options have to be switched off. With Armadillo, the configure still links the
ARPACK library itself ( `config_matrix.cmake`, read ).

## Not run

A Debug build and a build with Armadillo without ARPACK.

## Files Updated

- `src/fem/kernel/cl_FEM_DofMgr_EigenValues.cpp`
