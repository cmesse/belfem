# Straight second-order elements lose the curved flag

**Date:** 2027-01-01
**Purpose:** let the mesh checker decide for second-order elements too
**Module:** mesh, fem/kernel
**AIs involved:** Claude Opus 5.6 ( change, tests ); plan and code jury: Fable, gpt-6.3-astra high, grok-4.7 high; comment and guide sweeps gpt-6-luna medium
**Status:** done; plan `todo/closed/curved_flag_second_order.md`
**Verification:** all 21 test programs in Release/Blaze and Debug/Armadillo ( cache checked ), MPI on 2 and 4 ranks. No example deck was run; none uses second-order elements
**Exchange:** `review_curved_flag_second_order`, `review_curved_flag_code`, `review_curved_flag_code2`, `review_curved_flag_final`, `review_curved_flag_final2`, `sweep_since_push`

## Summary

Second-order elements are created as curved, and `CurvedElementChecker` only ever set the flag. It now clears it when the mid-nodes lie at the
averages of their corners and the four-sided faces are plane. TRI6 and TET10 take the shortcuts for straight elements again; the
calculation of second-order hexes and prisms hardly reads the flag. The speed was not measured.

## What clearing the flag would have broken

- `Calculator::J( k )` and the axisymmetric radii read a table for straight elements at an index of the domain rule. With order 0 it is shorter
  ( TRI6 7 against 15 points, TET10 11 against 46 ). With the new checker on the old calculator, both stop. The table is gone.
- `Pipette::measure_higher_order` called a function that is never set for second-order prisms and hexes. Crash reproduced.
- Other ranks create second-order elements as curved and only get the IDs of curved ones. `ProtoMesh::create_element_extra` and
  `create_facet_extra` clear the flags first. Only the distributor calls them, so `.bfm` loading is unchanged. With the old file the new MPI test fails on 2
  and 4 ranks.

## Tolerance

The smaller of 8 eps times the largest coordinate and 1e-9 times the smallest altitude, estimated as corner measure / extent^( d-1 ). If eps times
the largest coordinate alone exceeds the second value, the element stays curved. Fable's model, about 3900 random elements: no admitted bend changes the
Jacobian by more than 2.4e-8. About 95 % of ordinary straight elements lose the flag, all of them up to an aspect ratio of 10, HEX20 and HEX27 64 %
between 100 and 1000.

## What the jury changed

Astra: tolerance near and far from the origin, tapered elements, midpoint residuals from differences, `.bfm` loading, areas per element in the MPI test.
Fable: thin surfaces in 3D, curved elements on other ranks in the MPI test. Grok: the gap on the other ranks. Fable and Grok approved the state before
the last corrections. **Refused:** Astra's last safeguard for the residual; its example is 1.14 times the limit and changes the area by 1.07e-9.

The first test run of the final version did not compile in Debug, and the MPI lines after it came from an older program. The script now stops when a build fails.

## Open Questions

- Warped first-order elements on other ranks: DR-234.
- `check_quad4` and `check_quad4_face` compare a volume with `2e-9`, so warped layers of a tape are never flagged. For Christian.
- `Pipette::set_facet_type` does not set the number of dimensions and nodes. Only facets other than LINE2 and TRI3 are affected, and no supported thin shell uses them.
