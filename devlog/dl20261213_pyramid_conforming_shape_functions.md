# Conforming Lagrange functions for the pyramids

**Date:** 2026-12-13
**Purpose:** DR-211: the nodal functions of PYRA5, PYRA13 and PYRA14 were polynomials whose traces on the
triangular faces are not the TRI3 / TRI6 functions. Christian's idea: derive the right functions and their
derivatives with Maxima and extend the test.
**Module:** `src/fem/interpolation` (`lagrange/cl_IF_PYRA*.hpp`, `doc/maxima/pyramid`), `tests/fem`
**AIs involved:** Claude Fable 5.2 (derivation, implementation, gates). Codex `gpt-6.3-astra`/high and Grok
`grok-4.7`/high on the plan, the Maxima scripts and the C++ in one round.
**Status:** COMPLETE. DR-211 struck. `inside_pyra` follows in its own commit (`dl20261213_inside_pyra`).
**Literature References:** Gillette 2016, eq. (2.4), (2.5), (3.1), (3.6), Theorem 5.1 (pp. 218, 219, 222; rendered pages read)
**Verification:** `pyramid.py check`, 30 of 30 conditions on the entries parsed from the three headers. `make check-fast`
in an own build tree of the worktree (debug, Armadillo, non-free sources linked in, Python binding off) at b3fc1e1 plus
this change: 10 of 10 suites; the focused filter `LagrangeInterpolation.*:ElementMapper.*:Integration*:FacetIntegrationPoints.PYRA*`
77 of 77 tests. The new facet test built in scratch against the old headers fails 647 expectations, all on the
triangular faces. Serial only; no solver and no mesh with pyramids was run.
**Exchange:** `review_pyramid_shape_functions`

## Summary

With `t = 1 - zeta` and `r = xi eta / t` the three elements now span

| Element | Space | Gillette 2016 | Triangular face | Base |
|---|---|---|---|---|
| PYRA5 | P1 + { r } | eq. (3.1), r = 1 | TRI3 | QUAD4 |
| PYRA13 | P2 + { r, r xi, r eta } | eq. (3.6), r = 2 | TRI6 | QUAD8 |
| PYRA14 | P2 + { r, r xi, r eta, r² } | eq. (3.1), r = 2 | TRI6 | QUAD9 |

and the functions are the nodal bases for the nodes of `param_coords`. The paper gives the spaces and their
traces; the nodal bases are derived here. Its reference pyramid has the apex above a corner of the base
[0,1]²; `xi_G = ( xi + 1 - zeta ) / 2`, likewise eta, maps BELFEM's onto it.

In `a = xi / t`, `b = eta / t`, `t` the functions and their gradients are polynomials. The C++ evaluates
them in these coordinates (`fn_IF_pyramid_collapse.hpp`). At the apex `N` returns the nodal values,
`dNdXi` the limit along the axis (`a = b = 0`; the gradient there depends on the direction of approach),
and `d2NdXi2` raises `BELFEM_ERROR`, because the second derivatives are unbounded.

## How the node numbering is kept

Nothing is typed by hand. `pyramid.py emit` reads the node coordinates from `param_coords` in the three
headers, lets `derive.mac` solve the nodal conditions, and writes the bodies of `N`, `dNdXi` and `d2NdXi2`.
`pyramid.py check` reads `param_coords` and every entry back from the headers, comments stripped, and lets
`conditions.mac` test ten conditions per element without using the derivation: nodal values, membership in
Gillette's space, reproduction of P_p, vanishing of the other functions and polynomial traces of the order
on each triangular face, the same on the base with Q1 / serendipity / Q2, gradient, boundedness of the
gradient, Hessian in the row order ξξ ηη ζζ ηζ ξζ ξη.

The runtime side takes the node order from the mesh: `test_pyramid_facet_traces` gets each facet's nodes from
`get_nodes_of_facet` and its type from `element_type_of_facet`, and compares the pyramid functions on the
facet with that type's own Lagrange functions.

## What changes for users

- Results on meshes with pyramids change. Second-order results change more: the old PYRA14 mass matrix was
  not integrated exactly at the automatic order 7 (3e-7 against the 125-point rule); the new functions are
  polynomials in the collapsed coordinates of the conical rules and are exact (1e-16, also Codex against
  analytic integrals).
- `project_linear_field_to_higher_mesh` (`cl_FEM_DofMgr_FieldData.cpp:924`) evaluates the PYRA5 functions at
  the mid nodes of the edges to the apex: 0.4375, 0.0625, -0.0625, 0.0625, 0.5 before, 0.5, 0, 0, 0, 0.5 now.
- `d2NdXi2` at the apex is an error. The Gauss points never lie there.

## What the jury found

Neither auditor found a wrong function, gradient, Hessian entry, facet trace or node assignment. Codex
recomputed all of it with an own exact-rational calculation on the C++ assignments; Grok did PYRA5 and
parts of PYRA13 by hand. Confirmed and applied:

- No paper had been opened (both). Codex named Gillette 2016; opened, cited, and tested as a condition.
- The checker counted a commented-out assignment (Codex). Comments are stripped; `pyramid.py selftest`.
- The apex test did not pin the axial limit of `dNdXi`, and its near-apex points left the element by
  rounding (Codex). Both fixed.
- README: the Hessian does divide by `t` (Grok). Plan: wrong line in `FieldData`, effect understated (Grok).
- `inside_pyra` accepts the box, not the pyramid (Grok; on record since INC-239). Own commit.

Both auditors: keep `BELFEM_ERROR` in `d2NdXi2` although it is a per-point function; the apex is a legal
coordinate and an assert would leave the division in release.

## Open

- A curved PYRA13 / PYRA14 has no test of the inverse map. Outside the element the functions grow like
  `xi eta / t` near `zeta = 1`; Christian ruled that they need to be right inside the element only.
- `initialize_shape_function` has no caller; fed the apex it would leak its function object on the error
  (Codex). Not changed, no row.
- No mesh with pyramids was run through a solver.

## Files Updated

- `src/fem/interpolation/lagrange/fn_IF_pyramid_collapse.hpp` (new), `cl_IF_PYRA5.hpp`, `cl_IF_PYRA13.hpp`, `cl_IF_PYRA14.hpp`
- `src/fem/interpolation/doc/maxima/pyramid/` (new): `derive.mac`, `conditions.mac`, `pyramid.py`, `README.md`
- `src/fem/interpolation/doc/README.md`, `interpolation_usage_guide.md`, `doc/literature_references.md`
- `tests/fem/test_LagrangeInterpolation.cpp`
- `todo/closed/pyramid_conforming_shape_functions.md`, `todo/README.md`, `todo/debt_register.md`, `todo/debt_register_closed.md`, `devlog/campaigns/release_1.0.md`
