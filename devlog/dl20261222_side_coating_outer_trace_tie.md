# The coating wall's outer edges can be tied to the air; the switch stays off and DR-213 stays open

**Date:** 2026-12-22
**Purpose:** With `edge coating : on` the outer edges of the wall are free unknowns, so its transfer resistance grows with
its width ( DR-213 ). Give them the air value, behind a switch, and make sure no saved file mixes the two kinds of wall.
**Module:** `src/fem/kernel` ( `cl_ThinShellFactory`, `fn_coating_trace`, `cl_FEM_Controller.cpp` ), `src/fem/maxwell`
( `cl_MaxwellFactory.cpp`, `fn_mesh_config_tag.hpp`, wall design document ), `src/mesh/cl_Mesh_BfmFile.cpp`, `tests/fem`
**AIs involved:** Claude Opus 5.6 ( plan, code ). Plan jury and code jury: Codex `gpt-6.3-astra`/high, Grok
`grok-4.7`/high, Fable ( blind Claude agent; effort not recorded, shares the author's vendor ). Comment and language
pass: Codex `gpt-6.3-astra`/medium.
**Status:** Implemented, switch off by default and not a deck key. DR-213 stays open: the controlled transfer test has no deck.
**Verification:** `ctest` 19 of 19 in release/Blaze and debug/Armadillo in a sandbox ( `/tmp/belfem_coating`, volatile );
deck runs below. `make check` in the shared build trees has not run.
**Exchange:** `tmp/ai_exchange/review_side_coating_tie.md`

## Summary

`mesh::tie_coating_trace()` replaces `mFuseEdgesWhenHavingSideConnectors`. With it on, every outer edge of a wall, on
all levels, hangs with weight 1 on the level-0 rim edge of its station. That edge is anchored to the air or to a
conductor later, so the outer edge inherits the jump of a cut, the periodic tie and the value of a soldered face. The
old code behind the switch tied to `aReferenceEdges( e )->node( k )`, original mid-surface nodes that never carry a cut
jump: where a cut crosses the rim it gave another value than the levels of the tape have. The interior fuse had been
repaired for this in August, the wall had not. That this caused the time-step collapse of `sidecoatings` is a
hypothesis ( medium ); the deck is gone.

The Lean proofs ( `SideWall.lean`, `SideWallMass.lean` in the cohomology repository ) gave the direction: free outer
edges make the resistance grow for any number of gaps, tied ones have a lower bound that falls as 1/width. They are
about a model of the kernel, not about the C++.

## What landed

- `mesh::check_coating()` runs on rank 0 when all edge sources are final, on a new mesh, a reused cache and a named
  `.bfm`. It aborts if the walls disagree with the switch, if a wall hangs on another station or with another weight,
  or if the bottom and the top rim edge resolve to different sources, since one outer value cannot represent both.
- The mesh cache tag has `coating.outer = tied`, only with the switch on and a coated tape, so no cache of today becomes
  invalid. A restart dump carries `meta/coating_tied`; no mark means free, and the other kind is refused.
- `BfmFile::save_thinshell_data` stored one seam per coating block while the factory makes one per side curve:
  `tapestack3d` kept 2 of 16, and the facets of the other 14 had no edges after a reload. All are stored now. A cache
  written before keeps its 2 until it is rebuilt. No effect of the loss was seen over three steps.
- `side_coating_wall_element.md` §3.4: free and tied, with the table of the element.

## The juries

**Plan.** P0 ( Fable ): my first design searched the air elements at each rim edge for the value. Where two shells share
a rim, `CutFactory` makes duplicates without a link to the original ( `cl_CutFactory.cpp:1343` ), so the search would
have seen one side only and tied to a wrong value without an error. The design was replaced by the hang on the bottom
rim. P1, confirmed: the comparison must run after the periodic ties ( all three ); a named `.bfm` and the dump were not
covered ( Astra, Fable ); a `constexpr` switch would leave the wiring untested, and the tests must have a cut on the rim
( Fable ). Refuted: a surplus factor L in the element test ( Grok ), since C carries 1/L.

**Code.** No P0, no defect in the tie. Confirmed and fixed: a loaded mesh was not checked for station and weight, mixed
walls passed the dump check, the tag line appeared on decks without coating, a source-count guard was missing, and the
tests lacked the top rim, two ranks, a ghost and solder. Refuted: Grok's reading that a live `connect_side_edges` was
deleted; the `Layer *` overload is still there and in use. The six fixes were not read again by the jury.

**Comments.** Astra found three misleading comments; corrected. Not followed: its doubt that the magnetic kernel takes
the cut unknowns off the mesh nodes, which a test had shown. So cuts have to be counted before the kernel exists.

## Gates

| gate | result |
|---|---|
| `ctest`, release/Blaze and debug/Armadillo | 19 of 19 each, with the new `femmpi` on 2 and 4 ranks; afterwards only comments changed ( compared with comments stripped ) and both trees were rebuilt |
| wall element against exact integration, 5 / 10 / 20 µm | free 0.270 / 0.467 / 0.670, tied 6.469 / 3.378 / 1.976, recomputed by Astra and Fable. Prescribed inner values 0, 1, 1, 0; one element across is too coarse above about 41 µm for this profile |
| switch off, against the unmodified solver | text dumps of the `.bfm`: `tape_with_contact_and_defect` identical, `tapestack3d` differs in the seam list only. First 10 ms agree within the solver's scatter |
| switch on, both decks, fresh and cached, 10 ms | no refusal; 200 rim edges with 2 cut on the tape, 1600 with 52 on the stack; 16 seams stored |
| switch on, 1, 2, 4 ranks, tape deck, before the six fixes | same steps to 60 ms, results agree |
| `tapestack3d`, before the six fixes | no rejected step to 3175 ms tied and 2925 ms free ( runs not finished ); voltages agree to about 1e-6 relative at 0.5 to 1.1 s |
| `tape_with_contact_and_defect`, before the six fixes | stopped by me at 163 ms tied ( 16 rejections ) and 157 ms free ( 14 ) of 1 s, Δt about 0.3 ms. It stalls with free walls too, so it cannot judge the tie; the defect phase was not reached |

`h5diff` skips variable-length data without a word: it returned 0 on two files whose seam lists differ. Compare `h5dump`
output instead.

## Open

- **The controlled transfer test of DR-213**: a defined current from one half of the tape to the other at three widths.
  A cut imposes the total current of a tape, so a deck for this needs a design of its own ( plan O4 ). In the runs above
  tied and free walls give the same voltage, so the designed resistance is shown for the element only.
- DR-213 ( b ) and ( d ), and whether the tied wall becomes the default ( plan O1, Christian ).
- A refused setup that is caught in a test leaves some factory data behind; a normal run ends there.
- DR-226 filed: three slips in `MaxwellFactory` and a cache test with a one-second blind spot, none about the coating.

## Files Updated

Sources and tests as listed under Module; new `tests/fem/test_SideCoating.cpp`, `test_SideCoatingMPI.cpp`,
`test_femmpi_main.cpp`, `support/`, `tests/meshes/periodic_soldered_tapes_tet4.*`; `todo/side_coating_outer_trace_tie.md`,
`todo/README.md`, `todo/debt_register.md`, `devlog/campaigns/release_1.0.md`.
