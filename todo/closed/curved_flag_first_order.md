# Curved flag of first-order elements on every rank ( DR-234 )

**Date:** 2026-12-31
**Purpose:** Send the curved flag of warped first-order elements and facets to the other ranks
**Module:** mesh
**Status:** CLOSED 2027-01-01 ( DR-234 struck ). R1, R2 and R4 done in the commit that closes this plan; record in `devlog/dl20270101_distributed_curved_flag.md`.

## Defect

- [x] **D1 ( HIGH )** `CurvedElementChecker` flags warped QUAD4, PENTA6, PENTA6TS and HEX8 on rank 0. In `cl_Mesh_Distributor.cpp`
  `flag_curved_elements`, `flag_curved_facets`, `send_element_extra` ( both branches ), `receive_element_extra`,
  `send_facet_extra` and `receive_facet_extra` return for `mMaxElementOrder == 1` before the IDs are collected or sent.
  The number that changes is the volume weight of a layer element without edge function: `Calculator::dV_ts` takes the determinant
  at the first point when the flag is missing. That is PENTA6TS, and by reading QUAD4TS in a 3D mesh. HEX8 and QUAD4 lose the flag
  too, but their weight is computed per point; solid PENTA6 stops at setup; a 2D mesh flags no first-order element.
- **D2 — FALSE POSITIVE ( retracted 2026-12-31 )** `ProtoMesh::create_facet_extra` returns on an empty neighbor list before it reads
  the curved IDs. The list always holds at least its count when the mesh has facets ( all three auditors ).

Maxwell runs flag again on every rank ( `MaxwellFactory::create_magnetic_kernel` ), so they do not show D1 ( read, not run ).

## Steps

- [x] **R1** Test first, with a kernel built without the Maxwell factory. ( a ) Flags of all elements and facets compared by ID with
  rank 0, on a warped mesh and a straight one, with warped elements owned by a rank above 0. ( b ) On a warped PENTA6TS block
  the sum of `dV` against an independent pointwise determinant. Both must fail on the present code on 2 and 4 ranks; one rank
  needs a serial case, because the MPI program starts at two.
- [x] **R2** Remove the seven early returns, so that sender and receiver change together. An empty list is sent as an empty list.
- ~~**R3** D2, if it can happen.~~ It cannot.
- [x] **R4** Code jury, comment sweep, all suites in Release/Blaze and Debug/Armadillo, MPI on 2 and 4 ranks.

## Alternative

Call `flag_curved_elements()` on every rank after the distribution, as the Maxwell factory does. It needs no message and would work
for the types the checker knows. R2 is preferred because it carries over the state of rank 0 instead of computing it again.

## Open questions

- **O1 RESOLVED 2026-12-31** no other reader of the flag changes its result for a first-order element ( three auditors, read ).
- **O2 RESOLVED 2026-12-31** `mMaxElementOrder` loses its last reader; its slot in the broadcast array stays.

## Outside this plan

`check_penta6` tests whether the side faces are plane. Plane faces do not make the determinant constant, so a tapered layer
element stays unflagged on every rank and gets the determinant of the first point ( Astra, read ). This does not depend on the
number of ranks and falls under the ruling on `dV_ts`.

**Straight second-order elements keep the flag ( DONE 2027-01-01 in `010f948`, see `curved_flag_second_order.md` ).** They are created with it, and `CurvedElementChecker` only sets it on volume
elements. The version of 2022-07 cleared it when an element was straight; the one of 2023-10-17 no longer does ( archive repository,
read ). The results are right, the shortcuts for straight elements are never taken. Two things stand in the way of clearing it again:
( a ) with integration order 0, `Calculator` fills the linear table with the rule of the linear type ( order 4 ) and the domain table
with order 7, and `J( k )` reads the linear one at an index of the domain rule; ( b ) the distributor sends only the IDs of curved
elements, and on the other ranks a second-order element starts as curved. Christian decides whether this is repaired.

**The warp check has a fixed limit.** `CurvedElementChecker` compares a volume with 2e-9 m³, whatever the size of the element, so
elements of about 1 mm or smaller are never flagged, on any rank ( read ). Christian decides whether this is changed.
