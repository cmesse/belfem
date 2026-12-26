# The Two Face Functions of a TET10 Have the Same Trace From Both Sides ( DR-224 )

**Date:** 2026-12-26
**Purpose:** A TET10 that is the neighbour of a face takes minus the owner's face functions, so the tangential field jumps on every
interior face. Drop the sign, prove it on two tetrahedra, and settle the two further candidates of the row.
**Module:** `src/fem/interpolation/nedelec`, `tests/fem`
**AIs involved:** Claude Opus 5.6 ( plan ); plan audit Fable, Astra, Grok
**Status:** DONE 2026-12-26 ( DR-224 struck ). Devlog dl20261226_tet10_face_functions

> **Scope guards:**
> - Second-order elements stay a proof of concept ( `nedelec.md` §6.5 ). This plan makes the basis conform; it does not validate h-φ runs of order 2.
> - First-order elements change only as ruled in O1 and O2. No change to the dof numbering or to `cl_FEM_Element.cpp`.

## 1. Current behaviour and how it fails

`EF_TET10::link` sets `mT[ f ]` to 0 for the owner of face f and to `orientation_on_slave()` ( 1, 2, 3 ) otherwise. `combine_functions` takes two
of the three raw functions of the face; cases 1 to 3 pick the two that sit on the owner's first two nodes and negate them.

By hand, and in exact arithmetic on two tetrahedra with a common face ( all six walks of the face, one point ): on a face with barycentrics a, b, c the raw function of corner a is 8 ( 2bc ∇a − ac ∇b − ab ∇c ) ( `mU`, `mV`, `mW` in `precompute` ).
It is symmetric in b and c. Its tangential trace depends on the corner alone, not on the order in which an element walks the face. So the
two sides agree without a sign, and the minus makes them opposite. `cl_FEM_Element.cpp` links the face dofs without a sign.

## 2. Gap table

| # | Item | Today | Class |
|---|---|---|---|
| G1 | sign of the neighbour's face functions | minus in cases 1, 2, 3 | defect, R2 |
| G2 | a test that enters the switch | none ( N-53 ) | gap, R1 |
| G3 | `EF_QUAD4TS::link`: ∇η along the line between the edge centres, length 2 / d | equals the facet normal on a flat tape and on a uniform arc; off by ( θ1 − θ0 ) / 4 where the turning angle differs between the two ends of a facet ( end of a curved tape, start of a bend, unequal facets ). 5° facets: 1.25°, curl −2.4e-4, tangential part of the gradient 2.2e-2 ( Fable, transcription of `link` ). `EF_PENTA6TS::link` ( 3D ) uses the facet normal | defect, small, O1 |
| G4 | `EF_HEX8`: on a flagged element ( thinner than 10 µm or aspect ratio above 100 ) the integration weight is always 0.125 `mApproxVolume`; the inverse uses it too if \|det J\| < 2.2e-15 | exact on rectangular bricks, the only allowed geometry ( `nedelec.md` §6.6 ); on a sheared element with edges ( L, 0, 0 ), ( 0, L, 0 ), ( h, 0, h ) the weight is 41 % too large | silent outside the allowed geometry, O2 |
| G5 | `EF_TET10::link` reads `master()->id()` without a check | the master is null on periodic neighbour faces ( `cl_Mesh_PeriodicityFactory.cpp`, `set_master( nullptr` ) and can be at the outer edge of a partition ( `cl_Mesh_Distributor.cpp` ) | crash, R2 |
| G6 | `fix_face_slaves` takes the orientation from the element that built the face, so it is always 1 with the same walk: the pick is then corners 0 and 2 ( Fable, by a transcription ). A tied periodic face has one source with a NaN weight; the order-2 consumer in `cl_FEM_DofMgr_DofData.cpp` reads two weights per node | order-2 periodic decks in 3D are not implemented | report only, §6 |
| G7 | a new 3D or 2D h-φ mesh of order 2 stops in `create_hanging_edges_and_facets` ( "Not implemented for higher order" ) | so no order-2 deck with a fresh mesh reaches the wrong sign | report only, replaces R4 |

All 48 pairings ( owner face, neighbour face, orientation ) were computed by two auditors from the source text: the pick is right in all, the sign is
wrong in all, no other place compensates it. The second-order edge functions agree from both sides.

## 3. Ordered steps

- [x] **R1** Fixture of two TET10 with a common face, faces and edges shared and built by `mesh::Face` as in a mesh, det J > 0 in both. All 12 cases
  ( neighbour face, orientation ), several unsymmetric points inside the face:
  - tangential trace of each face function, and normal component of its curl, equal from both sides; edge pairs in the linker's order;
  - each face function against its formula in barycentrics, so that an error common to both sides shows;
  - straight: ∇u of a full quadratic u is reproduced with one set of unknowns; curved ( displaced mid nodes ): the gradient of the nodal interpolant
    Σ u_k ∇N_k instead, since ∇u itself is not in the space there;
  - the existing curl and gradient checks on the neighbour with `mT` = 1, 2, 3;
  - a face without a master ( G5 ).
- [x] **R2** Drop the minus in cases 1, 2, 3; `C()` and `G()` use the same routine. `link` takes the orientation when the element is the slave of the
  face and has no master of its own there. Swapped names in the comments of face 1 corrected.
- [x] **R3** G3 and G4 as ruled, each with a test that fails first: unequal bend, both stacking sides; flagged brick, rotated brick and sheared
  element above and below the threshold.
- ~~**R4** order-2 run end to end~~ not possible, G7.
- [x] **R5** `nedelec.md`, `nedelec_derivation.md`: one sentence on why no sign is needed; §6.5 names G6 and G7. N-53, register, devlog.

## 4. Design questions

- **O1** RULED 2026-12-26: facet normal. ∇η of the 2D thin shell: ± facet normal with 2 / thickness, sign from the side of the stack ( all three auditors, as in 3D ), or as today?
- **O2** RULED 2026-12-26: true determinant. HEX8: the true determinant for weight and inverse, or as today? Nothing changes on rectangular bricks.

## 5. Definition of done

- [x] R1 passes in both builds; the minus back in any one case, the two picks of a case exchanged, and the third function taken each fail it.
- [x] All suites in both builds. O1 and O2 ruled, or found to be no defect with the evidence recorded.

## 6. Out of scope, reported

G6 and G7: h-φ of order 2 needs the interface, cut and periodic parts before a deck can run. This stays a documented limit of the second-order elements.
