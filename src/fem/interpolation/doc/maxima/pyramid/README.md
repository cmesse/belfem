# Pyramid Lagrange functions: derivation and zero-test

**Date:** 2026-12-12
**Purpose:** The derivation behind `N`, `dNdXi` and `d2NdXi2` of `cl_IF_PYRA5.hpp`, `cl_IF_PYRA13.hpp` and `cl_IF_PYRA14.hpp`, and the symbolic test that the C++ satisfies the conditions the functions were derived from. Not API, not built; needs Maxima and Python 3.
**Module:** `src/fem/interpolation`

## Why the functions are rational

A polynomial that is nodal on the pyramid cannot have a polynomial trace of the element order on all four triangular faces: on a face through the apex the bilinear term ξη of the base turns into a term the neighbouring tetrahedron does not have. The functions here add the rational terms that remove this. With

    t = 1 − ζ,   r = ξ η / t

the spaces are

| Element | Space | Trace on a triangular face | Trace on the base |
|---|---|---|---|
| PYRA5  | P1 + { r } | TRI3 | QUAD4 |
| PYRA13 | P2 + { r, r ξ, r η } | TRI6 | QUAD8 |
| PYRA14 | P2 + { r, r ξ, r η, r² } | TRI6 | QUAD9 |

and the functions are the nodal basis of that space for the nodes `param_coords` states.

## Literature

The spaces are those of Gillette 2016 (SMAI J. Comput. Math. 2, 215-228): the first family, eq. (3.1), p. 219, with r = 1 for PYRA5 and r = 2 for PYRA14, and the serendipity family, eq. (3.6), p. 219, with r = 2 for PYRA13. Gillette states eq. (3.1) to be the construction of Nigam and Phillips (his reference 26, Section 4.1; not opened here). Theorem 5.1 and the text before it, p. 222, give the traces: polynomials of total degree at most r on the triangular faces, of degree at most r in each variable on the base for the first family, and of superlinear degree at most r on the base for the serendipity family.

His reference pyramid, p. 218, has the base [0,1]² and the apex ( 0, 0, 1 ) above a corner; BELFEM's has the base [-1,1]² and the apex above the centre. The affine map

    ξ_G = ( ξ + 1 − ζ ) / 2,   η_G = ( η + 1 − ζ ) / 2,   ζ_G = ζ

takes one to the other. With his eq. (2.5), p. 218, the spaces become span{ a^i b^j t^c : 0 ≤ i, j ≤ c ≤ r } in the coordinates a, b, t below, without i = j = 2 for the serendipity family; `conditions.mac` tests that every function lies in it.

The paper gives spaces and degrees of freedom, not nodal functions. The nodal basis for BELFEM's nodes is derived here (`derive.mac`), and the conditions of the gate are what makes it right.

## Collapsed coordinates and the apex

In a = ξ / t, b = η / t, t the functions and their first derivatives are polynomials, with |a|, |b| ≤ 1 in the element. The C++ evaluates them in these coordinates (`fn_IF_pyramid_collapse.hpp`), so `N` and `dNdXi` divide nothing by t except ξ and η themselves. The second derivatives carry one more factor 1/t.

At the apex (t = 0):

- `N` has a limit, the nodal values. It does not depend on a, b.
- `dNdXi` is bounded but its limit depends on the direction of approach, that is on a, b. The C++ takes a = b = 0, the limit along the axis. With that choice the reference element still maps onto itself (Σ ∂N_i/∂ξ_d ξ_e,i = δ_de).
- `d2NdXi2` is unbounded; the C++ refuses the apex with `BELFEM_ERROR`.

The Gauss points of the pyramid never lie on the apex.

## Files

| File | Content |
|---|---|
| `derive.mac` | solves the nodal conditions for the three spaces and prints every entry of N, dN, d2N in a, b, t |
| `conditions.mac` | the zero-test: 10 conditions per element on a table of entries |
| `pyramid.py` | `check`: reads `param_coords` and every entry from the three headers and runs `conditions.mac` on them. `emit`: runs `derive.mac` and writes the three function bodies into the headers |

The node coordinates are read from the C++ in both directions, so the node numbering has one source, `param_coords`.

## Gate

    MAXIMA=/opt/maxima/bin/maxima python3 pyramid.py check     # "all 30 conditions hold", exit 0
    MAXIMA=/opt/maxima/bin/maxima python3 pyramid.py selftest  # the reader ignores commented-out entries

`check` does not use `derive.mac`. For each element it tests, on the expressions parsed from the header:

1. N_i( x_j ) = δ_ij, the apex taken as the limit t → 0;
2. every N_i lies in the space of Gillette 2016;
3. every polynomial up to the element order is reproduced (this includes the partition of unity);
4. on each triangular face the functions of the nodes off that face vanish;
5. on each triangular face the remaining traces are polynomials of the element order, so with 1. they are the TRI3 / TRI6 functions;
6. on the base the functions of the nodes off the base vanish;
7. on the base the remaining traces lie in the space of the QUAD4 / QUAD8 / QUAD9 with these nodes, so with 1. they are its functions;
8. `dNdXi` is the gradient of `N`;
9. `dNdXi` is a polynomial in a, b, t;
10. `d2NdXi2` is the Hessian of `N` in the row order ξξ, ηη, ζζ, ηζ, ξζ, ξη.

The runtime side is `tests/fem/test_LagrangeInterpolation.cpp`: the facet traces against the facet type's own Lagrange functions in the node order `get_nodes_of_facet` gives, the behaviour up to the apex and the axial limit of `dNdXi` at it, and the central-difference checks of both derivatives.
