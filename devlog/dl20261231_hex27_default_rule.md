# HEX27 takes 3x3x3 Gauss points by default

**Date:** 2026-12-31
**Purpose:** the default rule of HEX27 integrates the stiffness of an undistorted element exactly
**Module:** `src/fem/interpolation`
**AIs involved:** Claude (Opus 5.6); plan and code jury: Fable, Codex (gpt-6.3-astra, high; second reading of the code medium), Grok (grok-4.7, high); language sweep Codex (gpt-6.1-terra, medium); finding by another session
**Verification:** all 21 test programs passed in Release/Blaze and Debug/Armadillo, the MPI ones on 2 and 4 ranks. They ran together with the uncommitted restart after corners, not with this change alone. With the old rule the new test fails for mass, stiffness and the curved element
**Literature References:** Bathe 2016, §5.5.5, Table 5.9
**Exchange:** `hex27_rule`, `hex27_code`

**Correction, 2026-12-31:** the runs called Debug/Armadillo here used a build that had fallen back to Release/Blaze ( the CMake cache in
`/tmp` had been deleted, the reconfigure took the defaults ). So this text shows one configuration only. A real Debug/Armadillo build,
settings checked, later passed all 21 test programs on `d571776` plus the tied side coating ( `7421d40` ), the MPI ones on 2 and 4 ranks. This commit alone was not
repeated in it.

## Summary

With order 0 and scheme `GAUSS`, `IntegrationData::populate` gave HEX27 the 34-point rule of order 7. It is exact by total degree,
but the matrices of a tensor element have higher mixed degrees. Largest entry errors on the reference element against 7x7x7 points
( Astra and Fable, own calculations ): mass 3.8e-2, stiffness 0.77, integrated gradients of a curved element 8.6e-4.
With 3x3x3 points all three are at roundoff. HEX27 now takes these; nothing else changes.

## What the juries changed

- The first draft changed QUAD, all HEX and the names. It would have moved the results of the 2D tape decks; reduced before the jury.
- Fable: HEX20 has an exact stiffness with 34 points and gets slightly worse with a strong k( T ), so it left the plan. The 34-point rule
  fails the patch test on curved HEX27, and the error does not shrink if the displacement is a fixed fraction of h.
- Astra rejected the plan and preferred that callers choose `GAUSSCLASSIC`. Its reason: the quartic fit of `Gradient` needs 35 independent
  samples, four bricks at a boundary node give 31 with 27 points. Confirmed, but nothing in the open tree or in nonfree uses the class, and
  with 34 points it is singular already at edges ( 34 ) and corners ( 30 ) of a box. Christian decided for the change.
- Code jury: no error in the code. Too broad sentences on curved elements in the comment and the guide, and a misplaced test heading,
  are corrected; explicit orders 4, 6 and 7 and the 343 points of the reference are now tested.

## Known limits

- 3x3x3 has degree 5 per direction. With k = exp( 2.5 T ) and 2 elements per edge its error is 6.8e-4 against 2.3e-4 with 34 points; at 4
  elements it is the better one ( Fable ). `GAUSSCLASSIC` with order 6 gives 4x4x4.
- Facets of HEX27 keep the 12-point rule, which is not exact on curved faces.
- `Gradient` has no rank check.
- The default mass of HEX8, HEX20, QUAD9, QUAD16 and PENTA18 is not exact; left by ruling.

## Files Updated

`src/fem/interpolation/cl_IF_IntegrationData.cpp`, `src/fem/interpolation/fn_IF_initialize_integration_points.hpp` ( comment ),
`src/fem/interpolation/doc/interpolation_usage_guide.md`, `tests/fem/test_IntegrationAuto.cpp`, `tests/fem/test_HexHeatConduction.cpp`,
`todo/closed/integration_rules_quad_hex.md`
