# The chemical equilibrium refuses inputs it cannot use

**Date:** 2026-11-30
**Purpose:** `compute_equilibrium` returned not-a-number for a bad state or feed on the all-gas path and checked
nothing for a one-component list. Christian decided the checks and their own commit (relayed).
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, `cl_Gas.hpp`, usage guide),
`tests/physics/gasmodels/cl_GM_Gas_Equilibrium.cpp`
**AIs involved:** Claude (change, tests); code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high
**Status:** IN PROGRESS: code jury reconciled, the changed tests not audited again; committed to `devel` (Christian's
word, relayed); `make check` owed
**Verification:** gas-model tests compiled out of tree on an Armadillo and a Blaze build: 48 passed on both. A copy
without the call turns both new tests red. `make check` was not run.

## What changed

One check, at the start of `compute_equilibrium`, for every path: wrong length, a value that is not finite, `T` or `p`
not positive, a fraction below `-1e-12`, a sum that is not positive and finite are errors; fractions in `[-1e-12, 0)`
are set to zero. The condensed-species routine's own checks are folded into it. Results for non-negative valid inputs
are computed as before.

## What a caller sees differently

* A one-component list: any feed returned 1 before; a feed that is zero, negative, not finite or of another length is
  now an error. `remix_to_equilibrium` does not call the routine for one component.
* An all-zero feed of an all-gas list is now an error.
* A negative entry within round-off is zero before the element amounts are formed, so such a feed changes by at most
  `1e-12` per species; an element carried only by such an entry is absent.

## Audit

Codex: approve with changes; Grok: approve. Applied: tests for the inclusive bound, both signs of infinity, a short
vector and a sum that overflows; the single-component list named in the test as the one that shows a missing check;
"finite sum" and the zeroing in header and guide; the guide's `1e-9` floor sentence limited to the all-gas path. Left:
after a caught error the caller's vector may hold zeroed round-off entries.
