# Conforming Lagrange Functions for the Pyramids (DR-211)

**Date:** 2026-12-12
**Purpose:** The nodal functions of PYRA5, PYRA13 and PYRA14 were polynomials whose traces on the triangular faces are not the TRI3 / TRI6 functions, so a pyramid did not match a neighbouring tetrahedron or pyramid across such a face. They are replaced by the rational nodal bases that do, generated and zero-tested with Maxima, and the test gains the missing facet-trace and apex checks.
**Module:** `src/fem/interpolation` (+ `tests/fem`)
**AIs involved:** Claude (derivation, implementation), Codex and Grok (audit of the Maxima scripts and the C++)
**Status:** ✅ COMPLETE (2026-12-13). PYRA5, PYRA13 and PYRA14 carry the rational nodal bases of the spaces of Gillette 2016; on the triangular faces they are the TRI3 / TRI6 functions, on the base the QUAD4 / QUAD8 / QUAD9 functions. Verified: `pyramid.py check` 30 of 30 on the C++ text; `make check-fast` in an own build tree of the worktree (debug, Armadillo, non-free sources linked in, Python binding off) at b3fc1e1 plus this change: 10 of 10 suites, with the new facet-trace and apex tests in `test_fem`; the facet test fails on the old headers (647 expectations, scratch build). Two jury rounds, findings applied (§8). `inside_pyra` (O3) is fixed in the commit after this one. The inverse map of the three pyramids, curved ones included, is tested in the commit after that (`dl20261213_pyramid_inverse_map_tests`). Carried, no row: `initialize_shape_function` has no caller and would leak on an error.

> **Scope guards:**
> - One commit, separate from everything else (decided 2026-12-12, Christian). Not pushed.
> - The functions need to be right inside the element only (decided 2026-12-12, Christian). Points outside it, such as iterates of the inverse map, are not a requirement.
> - Node numbering: the C++ `param_coords` is the only source; the mesh's facet tables are the reference for the runtime test (Christian, 2026-12-12: the node enumeration is the easy trap).
> - No change to quadrature, to the mesh classes or to any other element. The cohomology core is not touched.
> - Literature: the spaces are those of Gillette 2016, eq. (3.1) and (3.6) (opened 2026-12-12, rendered pages 218, 219, 222). The nodal basis for BELFEM's nodes is an own derivation and stands on the conditions in §6.

---

## 1. Current Behaviour and How It Fails

- D1 (HIGH) — `cl_IF_PYRA5.hpp::N` at HEAD is `0.25 * ( tau ± xieta ± xi ± eta )`. On the face of nodes 0, 1, 4 (η = −(1−ζ)) the functions of the two nodes off the face are ±ξζ/4, not zero. The same holds along the edges to the apex: at the mid point of the edge 0–4 the function of node 0 is 0.4375, not 0.5. PYRA13 and PYRA14 have the same defect: the facet test fails for each of the three on HEAD's headers.
  Evidence (probe rung): the new facet test, built against the headers of HEAD, fails 647 expectations, all on facets 0 to 3 and none on the base.
- Found by the cohomology session (SymPy / Maxima control); filed as DR-211 in a debt-register edit that so far exists only in the working tree of the main checkout (`todo/debt_register.md` there; HEAD ends at DR-210).

## 2. Approach

With t = 1 − ζ and r = ξη/t the spaces are P1 + { r } (PYRA5), P2 + { r, rξ, rη } (PYRA13), P2 + { r, rξ, rη, r² } (PYRA14); the functions are the nodal bases for the nodes of `param_coords`. In a = ξ/t, b = η/t, t they and their gradients are polynomials, and the C++ evaluates them in these coordinates.

Apex (t = 0): `N` returns the limit (the nodal values); `dNdXi` the limit along the axis (a = b = 0), under which the reference element still maps onto itself; `d2NdXi2` raises `BELFEM_ERROR` because the second derivatives are unbounded.

## 3. Files

| File | Change |
|---|---|
| `src/fem/interpolation/lagrange/fn_IF_pyramid_collapse.hpp` | new: ( ξ, η, ζ ) → ( a, b, t ), with the apex convention |
| `src/fem/interpolation/lagrange/cl_IF_PYRA5.hpp`, `cl_IF_PYRA13.hpp`, `cl_IF_PYRA14.hpp` | `N`, `dNdXi`, `d2NdXi2` replaced (written by `pyramid.py emit`); `param_coords` and the rest untouched |
| `src/fem/interpolation/doc/maxima/pyramid/` | new: `derive.mac`, `conditions.mac`, `pyramid.py`, `README.md` |
| `tests/fem/test_LagrangeInterpolation.cpp` | new: `test_pyramid_facet_traces`, `test_pyramid_apex`, six TESTs; the existing checks kept |
| `src/fem/interpolation/doc/README.md`, `interpolation_usage_guide.md` | index entry; the apex behaviour |

## 4. Ordered Steps

- [x] R1 — derive the three bases in Maxima for the nodes read from `param_coords` (`derive.mac`).
- [x] R2 — zero-test that reads the entries back from the C++ (`pyramid.py check`, `conditions.mac`): 27 conditions hold.
- [x] R3 — tests first: facet traces against the facet type's Lagrange functions in the node order of `get_nodes_of_facet`; values and gradients up to the apex; refusal of `d2NdXi2` at the apex. Fails on HEAD's headers, passes on the new ones (probe rung).
- [x] R4 — the three headers and the helper.
- [x] R5 — jury on the Maxima scripts and the C++; fixes (§8).
- [x] R6 — the gate, run by Claude in a sandbox build at Christian's request (2026-12-13), 10 of 10 suites: `make check-fast` (or the `LagrangeInterpolation.*`, `ElementMapper.*`, `Integration*`, `FacetIntegrationPoints.PYRA*` tests of `test_fem`), and `pyramid.py check`, `pyramid.py selftest`.
- [x] R7 — devlog `dl20261213_pyramid_conforming_shape_functions`, DR-211 struck, commit.

## 5. Open Design Questions

- O1 — `dNdXi` at the apex: limit along the axis (chosen) or an error like `d2NdXi2`? Chosen because the Kronecker test and callers that evaluate at nodes get a finite, regular Jacobian. For Christian if the jury disagrees.
- O3 — `ElementMapper::inside_pyra` (`cl_IF_ElementMapper.cpp:422-430`) accepts the box |ξ|, |η| ≤ 1, 0 ≤ ζ ≤ 1, not the pyramid |ξ|, |η| ≤ 1 − ζ (Grok, confirmed by reading). Older than this change and not touched by it; in the gap the rational functions grow like ξη/t, the old polynomials did not. For an affine pyramid the map stays affine and nothing changes. **RESOLVED 2026-12-13 → fix in a commit of its own (decided by Christian).** Done in the working tree: the check is |ξ|, |η| ≤ 1 − ζ + tolerance (`cl_IF_ElementMapper.cpp`, contract in the `.hpp`), `test_ElementMapper.cpp` gains points beside, on and 1e-6 off the triangular faces, an edge point and the apex. Probe: the mapper of HEAD fails the new outside points, the fixed one passes. Jury (Codex gpt-6.1-terra / high, Grok grok-4.7 / high, `tmp/ai_exchange/review_inside_pyra.md`): predicate correct; stale header contract and missing boundary cases found and fixed. Not done: a curved PYRA13 / PYRA14 case (outside the scope guard); the corner ζ ∈ (−ε, 0), where the half width exceeds 1 + ε by at most ε, left as it is, like the other half-space tolerances. The defect was already on record as INC-239 (`devlog/dl20260505_element_mapper_second_sweep.md:26`).
- O2 — the old PYRA14 polynomial mass matrix was not integrated exactly at the automatic order 7 (difference 3e-7 to the 125-point rule, probe); the new functions are (1e-16). No action; recorded because results on PYRA14 meshes change by more than the conformity fix alone.

## 6. What Was Checked, and on Which Rung

| Check | Result | Rung |
|---|---|---|
| `pyramid.py check`: the entries parsed from the three headers (comments stripped) satisfy nodality, membership in the space of Gillette 2016, reproduction of P_p, vanishing and polynomial traces on the four triangular faces, base traces in Q1 / S2 / Q2, gradient and Hessian consistency | 30 of 30 | symbolic, on the C++ text |
| Codex: the same properties by an own exact-rational calculation on the C++ assignments, without the Maxima scripts; mass and stiffness against analytic integrals | pass; 8e-17 and 2e-15 | auditor's probe |
| `test_LagrangeInterpolation.cpp` built in scratch with the real compile flags against the worktree's factory, linked to the existing `libbelfem` | 30 of 30 pass; against HEAD's headers the six new tests fail | probe (own binary, not `test_fem`) |
| mass and stiffness of the reference pyramid, automatic order against the 125-point rule | equal to 1e-15 for all three | probe |
| `test_ElementMapper.cpp` with the worktree's mapper and factory | 7 of 7 pass | probe |
| `scripts/check_comments.py`, `check_citations.py`, `check_doc_claims.py` | clean | script |
| `make check-fast` in an own build tree of the worktree (debug, Armadillo, non-free sources linked in, Python binding off) | 10 of 10 suites; the focused filter of R6 77 of 77 tests | named suite gate |
| MPI runs, any solver, a mesh with pyramids | not run | — |

## 7. What Could Break

- Results on meshes with pyramids change (that is the fix); second-order results more than first-order ones.
- Callers that evaluate at nodes: `cl_FEM_DofMgr_FieldData.cpp:924` evaluates the linear functions at the nodes of the higher-order element and uses the values of the non-corner nodes (`:945`). At the mid nodes of the edges to the apex the old PYRA5 functions gave 0.4375, 0.0625, −0.0625, 0.0625, 0.5; the new give 0.5, 0, 0, 0, 0.5. The projection of a linear field to a higher-order pyramid mesh therefore changes at those nodes; that is part of the fix.
- `cl_IF_ElementMapper.cpp` iterates with `dNdXi` and may leave the element; outside it the functions are the same rational expressions and grow like ξη/t near the plane ζ = 1.
- A caller of `d2NdXi2` at the apex now gets an error. `cl_IF_IntegrationData.cpp:405` evaluates at the quadrature points it has just built. `initialize_shape_function` takes any point matrix but has no caller; if it is ever fed the apex, the error also leaks the function object it holds by raw pointer (`fn_IF_initialize_shape_function.cpp:35-66`; Codex, latent, not changed here).

## 8. Audit Trail

- `tmp/ai_exchange/review_pyramid_shape_functions.md` — pre-registration, Codex, Grok, reconciliation.

| Finding | By | Verdict | Action |
|---|---|---|---|
| No wrong function, gradient, Hessian entry, facet trace or Voigt row | Codex (own exact calculation), Grok (by hand for PYRA5 and parts of PYRA13) | — | none |
| No literature opened for a formulation | Codex, Grok | confirmed | Gillette 2016 opened, cited in the headers, README and literature index; membership in his spaces added as a condition |
| The apex test does not pin the axial convention of `dNdXi` | Codex | confirmed | test compares every entry at the apex with the value next to it on the axis |
| The near-apex points of the test leave the element by rounding; the "3 t" comment is wrong | Codex | confirmed | the lateral coordinates use the distance as ζ represents it; comment says 4 t |
| The checker reads commented-out entries | Codex | confirmed | comments are stripped before parsing; `pyramid.py selftest` |
| README: "nothing is divided by t" is false for the Hessian | Grok | confirmed | reworded |
| `FieldData.cpp:910` is the wrong line and the effect is understated | Grok | confirmed | §7 |
| `initialize_shape_function` is not a live caller; exception path leaks | Grok, Codex | confirmed, latent | recorded in §7, no change |
| `inside_pyra` accepts the box, not the pyramid | Grok | confirmed, older than this change | O3, for Christian |
| DR-211 is not in this tree | Grok | confirmed | wording in §1; the row lives in the main checkout's working tree |
| Gate should include `FacetIntegrationPoints.PYRA*` | Codex | accepted | R6 |
| `BELFEM_ERROR` in a per-point function against the frequency rule | Grok | both auditors: keep it, the apex is a legal coordinate | none |
