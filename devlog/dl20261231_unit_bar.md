# The unit reader knows `bar`

**Date:** 2026-12-31
**Purpose:** a missing pressure unit
**Module:** `src/core`
**AIs involved:** Claude (Opus 5.6); reported by another session
**Verification:** `StringTools.*`, 53 tests, passed in Release/Blaze and Debug/Armadillo. No other suite ran with it, no jury ( quick fix by ruling of Christian )

## Summary

`unit_to_si` read `mbar` and `kbar` but stopped at `bar`. It now returns 1e5 Pa. A new test holds the factors and the dimension
of `Pa`, `kPa`, `MPa`, `GPa`, `mbar`, `bar`, `kbar` and `atm`. The input documents list no pressure units, so they stay as they are.

## Files Updated

`src/core/stringtools.cpp`, `tests/core/test_StringTools.cpp`
