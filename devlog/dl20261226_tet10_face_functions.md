# The face functions of a TET10 agree from both sides

**Date:** 2026-12-26
**Purpose:** DR-224: sign of the second-order face functions, and the two further candidates of the row ( `EF_QUAD4TS`, `EF_HEX8` ).
**Module:** `src/fem/interpolation/nedelec`, `src/mesh` ( `Face` ), `tests/fem`, `tests/mesh`
**AIs involved:** Claude Opus 5.6 ( plan, code, runs ). Plan jury and code jury, blind: Fable ( Claude agent ), Codex `gpt-6.3-astra`/high, Grok
`grok-4.7`/high; all six verdicts approve with changes. Check of the repairs and comment sweep: `gpt-6.3-astra`/high. Language: `gpt-6-luna`/medium.
**Status:** Done, DR-224 struck.
**Verification:** Sandbox `/tmp/belfem_coating`, release/Blaze and debug/Armadillo: `ctest` 19 of 19 in both on the final code, the parallel suites on 2 and
4 ranks. The new tests fail on the old source. Eighteen different deliberate breaks, each noticed ( minus per case, wrong picks, missing owner, stale orientation,
line of centres, stacking side, thickness, determinant, volume checks, cache, absolute coordinates ).
**Literature References:** Monk 2003, Ch. 5 ( tangential trace ); Alves et al. 2022b, §3.1 ( thickness problem along the local normal )
**Exchange:** `tmp/ai_exchange/review_tet10_face*.md`. Plan: `todo/closed/tet10_face_function_orientation.md`.

## Summary

`combine_functions` took the right two of the three raw functions for the neighbour of a face and negated both. The raw function of corner a is
8 ( 2bc ∇a − ac ∇b − ab ∇c ). It is symmetric in b and c, so the direction in which an element walks the face does not matter and no sign is due.
Two auditors computed all 48 pairings ( facet of the owner, facet of the neighbour, orientation ) from the source text: the pick was right in all, the
sign wrong in all, and nothing else compensated it. The minus is gone; `E`, `C` and `G` use the same routine.

No deck reaches this today: a new h-φ mesh of order 2 stops in `create_hanging_edges_and_facets`. The guide says so now.

## Rulings ( Christian )

- **2D shell:** ∇η is along the facet normal, sign from the stacking side, as in 3D. It was along the line of centres. Equal on flat tapes and uniform
  arcs; at the end of a curved tape with 5° facets 1.25° off, −2.4e-4 in the curl. A missing thickness is measured along the normal too.
- **HEX8:** the true determinant everywhere. For bricks thinner than 10 µm or flatter than 100 : 1 the weight was height times area, for det J below 2.2e-15
  the inverse as well. Exact on rectangular bricks, the only allowed shape; √2 on the sheared test brick. The proof audit of the cohomology session
  found the same weight independently.

## Found along the way

- `EF_TET10::link` read the owner of a face without a check; periodic meshes and partitions have faces without one.
- The constructor of such a face stopped every debug build ( "Container not populated" ): the node order was checked before the face had nodes.
  Reproduced with the old source, then fixed.
- Astra, on the repairs: a flat brick away from the origin got a volume from rounding. The coordinates are now relative to node 0. A failed
  evaluation no longer marks its point as done. A shell without normal distance is refused in release too.

## Not covered

- The linking of the dofs in `fem::Element` is modelled in the test, not run ( the fixture uses the constructor without dofs ).
- Order-2 periodic faces: the orientation that `fix_face_slaves` stores is relative to the element's own walk, and the weights are not implemented.
- No order-2 run.
