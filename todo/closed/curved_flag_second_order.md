# Straight second-order elements lose the curved flag

**Date:** 2027-01-01
**Purpose:** Let the mesh checker clear the curved flag of straight second-order elements
**Module:** mesh, fem/kernel
**Status:** DONE 2027-01-01. R1 and R2 in 622590a ( DR-235 ), R3 to R8 in the commit that closes this plan. Warped first-order elements on the other ranks stay with DR-234. The repeat of the liner run is up to the nonfree session.

## Defects

- [x] **D1** A second-order element is created with the flag ( `ElementTemplate` constructor ). `CurvedElementChecker` only sets the flag on
  volume elements, so a straight one keeps it and never takes the shortcuts for straight elements. The version of 2022-07 cleared it.
- [x] **D5 ( HIGH, corrected 2027-01-01 )** `Calculator::normal_tet_curved` takes row 1 of the Jacobian for node 1 and row 2 for node 2; the
  shape functions of TET4 and TET10 have it the other way round. Faces 0 and 2 get the plane and the area of each other, and all
  four normals point inward. Recomputed from the formulas of the source on a skewed tetrahedron by Claude and Fable. `normal_tet_straight` is
  right. Every TET10 facet is affected, because every TET10 counts as curved: symmetry, background field, heat flux and convection.
  The weights of hanging facets are not: `MaxwellFactory` stops for second-order meshes before it computes them. Filed as DR-235.

Hidden today, active as soon as the flag is cleared:

- [x] **D2 ( HIGH )** `Calculator::J( k )` reads `mLinearIntegration` at an index of the domain rule. With integration order 0 the two tables
  have different rules ( TRI6 7 and 15 points, TET10 11 and 46, HEX27 14 and 27 ). `dV_axsymmx` and `dV_axsymmy` read `phi( k )` alike.
- [x] **D3 ( HIGH )** `check_midpoint` allows a mid-node to be off by 1e-9 m, whatever the size of the element: 0.1 % of an edge of 1 µm.
- [x] **D4** `check_penta18` does not test x of node 15. It is the only gap.
- [x] **D6 ( HIGH )** `Pipette::measure_higher_order` calls `mVolumeFunctionLinear`, which is never set for PENTA15, PENTA18, HEX20 and HEX27. The
  kernel constructor reaches it for every block. Its linear table is also built for the second-order type.

## Steps

- [x] **R1** `tests/fem/test_FacetNormals.cpp`: normals and areas of TET10, PENTA15, PENTA18, HEX20 and HEX27 against the corner nodes and, also for curved
  elements, against the divergence theorem. On the old code only TET10 fails.
- [x] **R2** Correct `normal_tet_curved` ( DR-235 ). Own commit. No stored file depends on it.
- ~~**R2a** Check the weights of `maxwell::TMatrix::process` before the sign changes.~~ The code can not be reached. Whoever enables it has to check
  the sign, and that `TMatrix` fills its facet table with order 4 and its master table with order 7.
- [x] **R3** `J( k )` and the axisymmetric radii take the domain table for every element; `mLinearIntegration` and `mXc` go. The map of a
  straight element is the same in both tables ( recomputed for all types, 1e-12 ). Replaces the copying of points between tables.
- [x] **R4** `Pipette`: second-order prisms and hexes always take the full rule.
- [x] **R5** `CurvedElementChecker`: clear the flag of second-order types only ( numeric order 2, with the serendipity types ), so that first-order
  layers and `dV_ts` keep their numbers. ~~A facet without master and slave keeps its flag.~~ Its flag is cleared as before. `check_hex64` keeps saying curved. Add
  the test of D4.
- [x] **R6** Tolerance relative to the smallest altitude of the element, estimated as measure / extent^( d-1 ), plus a floor for rounding at
  the distance from the origin. In doubt an element stays curved, which costs time and no accuracy.
- [x] **R7** Test of flag and tolerance: every mid-node in every direction, sizes 1 m and 1 µm, aspect ratio 1000, and far from the origin.
  Compare `J`, `dV`, `B` with the flag set and cleared, with relinking in between, on a hex whose Jacobian varies. Volumes by `Pipette` with a
  fresh and a reused instance.
- [x] **R8** Other ranks: they create second-order elements as curved and only receive the IDs of curved ones. Clear the flags of the submesh
  before the IDs are set. Lands together with R5. ~~Waits for the DR-234 commit.~~ It only needed `ProtoMesh`. Test on 2 and 4 ranks
  without the Maxwell factory: flags, volumes and normals by ID against rank 0.
- [x] **R9** Code jury, comment sweep, all suites in Release/Blaze and Debug/Armadillo, MPI on 2 and 4 ranks. Then the liner run of the
  nonfree session.

## Who reads the flag

`Calculator` ( `J`, `dV_tri6_tet10`, `dV_ts`, `dV_axsymm*`, normals of TRI, QUAD and TET ), `EF_TRI6`, `EF_TET10`, `phi_tri6_tet10`,
`Pipette::measure_higher_order`. Second-order layers stop at setup, so the ruling on `dV_ts` is not touched. No shipped deck uses
second-order elements.

## Open questions

- **O1 RESOLVED 2027-01-01** no step moves nodes after the last flagging ( three auditors, read ).
- **O2** No assembly on a facet without a master was found; the flag of such a facet is cleared, as before this change.

## Outside this plan

`check_quad4` and `check_quad4_face` compare a volume in m³ with `2e-9`. A warped layer element of a tape ( edges around 1 mm and below ) is
therefore never flagged. Changing it would change the volume weight of thermal layers; Christian decides.
