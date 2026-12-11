# The viscosity and conductivity rules run over the species present

**Date:** 2026-11-30
**Purpose:** a remix spent time on species at zero mole fraction in the two mixture rules. Christian decided: only
these two rules, species at exactly zero, a list of positions rebuilt at each remix, no data moved (relayed).
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, `cl_Gas.hpp`, README), `tests/physics/gasmodels`
**AIs involved:** Claude (change, tests); plan jury and code jury: Codex, Grok
**Status:** IN PROGRESS: code jury reconciled, the revised test not audited again; committed to `devel` (Christian's word, relayed); `make check` owed
**Plan:** `todo/gas_active_species.md`

## What changed

`remix_transport` lists the positions with a transport fraction that is not zero; the two interaction routines loop over
that list and the matrix is cleared first. The mixture sums are unchanged, including the full matrix-vector product.

## Measured

Out of tree, Armadillo and Blaze, on top of 7e7f151:

* Gas-model tests: 51 passed on both, and 51 on the Armadillo build with assertions. New: the list equals the species
  with a non-zero transport fraction after every change; viscosity and conductivity at all 2601 table temperatures
  equal, to the last bit, the same rules with every species listed (11 states of 6 mixtures); a species without
  conductivity data leaves its row and column zero.
* Broken copies, each red: list from the mole fractions; list with the `BELFEM_EPSILON_X` threshold; conductivity
  zeroing branches dropped; matrix not cleared (build with assertions only: in a release build no value can show it).
* Remix of transport, best of 25 interleaved runs, before to after, Armadillo / Blaze: default air (3 of 17 at zero)
  54.8 to 39.3 / 52.8 to 37.5 ms; nine species with 4 at zero 16.5 to 7.0 / 16.5 to 7.0 ms; nine species none at zero:
  medians 18.3 to 18.3 / 17.8 to 18.0 ms.

## Audit

Both approve with changes; the list, the loops and the bit argument held. Applied: the test pinned values that depend on
compiler, library and processor, replaced by the same-run reference, which also covers every table temperature;
bit comparison instead of `==`; two comments that repeated the code removed.

## Not covered

No shipped species has a viscosity without a conductivity and the transport file holds no species pairs: the first is
tested by switching a flag off, the interaction-table branch is not tested. A term of an absent species that was not
finite would have made the old result not-a-number and no longer does. `make check`.
