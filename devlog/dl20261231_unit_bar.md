# The unit reader knows `bar`

**Date:** 2026-12-31
**Purpose:** a missing pressure unit
**Module:** `src/core`
**AIs involved:** Claude (Opus 5.6); reported by another session
**Verification:** `StringTools.*`, 53 tests, passed in Release/Blaze and Debug/Armadillo. No other suite ran with it, no jury ( quick fix by ruling of Christian )

**Correction, 2026-12-31:** the runs called Debug/Armadillo here used a build that had fallen back to Release/Blaze ( the CMake cache in
`/tmp` had been deleted, the reconfigure took the defaults ). So this text shows one configuration only. A real Debug/Armadillo build,
settings checked, later passed all 21 test programs on `d571776` plus the tied side coating ( `7421d40` ), the MPI ones on 2 and 4 ranks. This commit alone was not
repeated in it.

## Summary

`unit_to_si` read `mbar` and `kbar` but stopped at `bar`. It now returns 1e5 Pa. A new test holds the factors and the dimension
of `Pa`, `kPa`, `MPa`, `GPa`, `mbar`, `bar`, `kbar` and `atm`. The input documents list no pressure units, so they stay as they are.

## Files Updated

`src/core/stringtools.cpp`, `tests/core/test_StringTools.cpp`
