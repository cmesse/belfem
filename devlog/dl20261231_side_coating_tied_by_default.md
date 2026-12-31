# The side coating is tied to the rim by default

**Date:** 2026-12-31
**Purpose:** give the coating wall of `edge coating : on` the resistance of its design in every deck ( DR-213 )
**Module:** fem/kernel ( `fn_coating_trace`, `Controller` ), fem/maxwell ( `MaxwellFactory` ), tests/fem
**AIs involved:** Claude Opus 5.6; plan and code jury Fable, `gpt-6.3-astra` high, `grok-4.7` high; language sweep `gpt-6.1-terra` medium; final wording `gpt-6.3-astra` medium
**Status:** committed to `devel`, not pushed; ruling by Christian 2026-12-31 ( tied is the default )
**Verification:** 21 of 21 test programs in Release/Blaze and Debug/Armadillo ( settings checked in the CMake cache ), the MPI ones on 2 and 4 ranks. The four shipped decks that name `edge coating` ran setup and two steps with it on, on 1 and 4 ranks, before the last changes to messages, guides and tests
**Exchange:** `tie_default*`

## Summary

With free outer edges the resistance of the wall grows with its width, against its design. Tied, it falls; the transfer test agrees
with the model to 0.1 %. `mesh::tie_coating_trace()` is now true from the start. There is no deck key; C++ can still set it to false
for comparisons.

The open question was whether the tie adds oscillations of J. `tape_with_contact_and_defect`, both settings, a save every 10 ms up to
280 ms ( J/Jc 1.38, T_max 77.02 K, no quench yet ):

| | free | tied |
|---|---|---|
| J in the superconductor | | equal to 0.07 % of its peak |
| roughness at the rim, superconductor, near the defect | 4.7 % | 4.7 % |
| roughness at the rim, silver, near the defect / away from it | 8.8 / 27 % | 5.2 / 15 % |
| highest J in the coating | | 25 % lower |
| voltage, `dotQ` | | 0.4 % higher |

Roughness is the distance of a node value from the mean of its neighbours. Node values are averages over elements, so a pattern
inside single elements would not show.

## What changes for a deck with `edge coating : on`

- A mesh cache without `coating.outer = tied` in its tag is rebuilt. A named `.bfm` or `.hdf5` mesh with free walls is refused, and so is
  a restart file without `coating_tied`.
- Setup stops where the bottom and the top edge of a coated rim are not the same combination of unknowns. None of the four decks does.
- No current crosses the outer, top or bottom face of the wall. Contact between solder and coating is not modelled.

## What the jury changed

All three found that `TheTagNeedsACoatedTape` compared two equal settings under the new default. The tests of the default no longer set the
switch themselves, on one rank and on several. `WrongTiesAreFound` now also covers a wrong sign and one additional cut. The messages for a
refused mesh, rim or restart file name what the user can do; Astra and Grok corrected them twice ( the coating width must be removed as well,
a named mesh must be rebuilt ).

## Open

The comparison during a quench ( both runs continue ), the pure-metal gate ( f ) and the gauge term ( g ) of DR-213. A real mesh with
two values at one rim is not among the tests.
