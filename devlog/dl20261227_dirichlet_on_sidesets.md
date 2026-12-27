# Fixed values on sidesets work for the temperature and on several ranks

**Date:** 2026-12-27
**Purpose:** DR-228: a thermal `dirichlet` crashed at setup, a magnetic one gave a wrong field on more than one rank.
**Module:** `src/fem/kernel` ( `DofManager`, `PhysicalBoundaryCondition`, `SideSet` ), `src/fem/thermal`, `src/fem/maxwell`, `tests/fem`
**AIs involved:** Claude Opus 5.6 ( measurements, plan, code, runs ). Plan jury and code jury, blind: Fable ( Claude agent ), Codex `gpt-6.3-astra`/high, Grok `grok-4.7`/high. Two more readings by `gpt-6.3-astra`/high.
Sweeps: `gpt-6.3-astra`/medium, `gpt-6.1-terra`/medium, `gpt-6-luna`/medium.
**Status:** Done, DR-228 struck.
**Verification:** Sandbox `/tmp/belfem_coating`, release/Blaze and debug/Armadillo. All 21 suites passed in both builds, MPI suites on 2 and 4 ranks. After that four small corrections and wording; then the affected tests again: 76 on one rank, 10 each on 2 and 4 ranks, both builds. 27 deliberate breaks: 25 caught, control passes. The two others remove one of two checks for a cut duplicate each; either check alone refuses the test mesh, with both removed the test fails.
**Literature References:** none ( own construction )
**Exchange:** `tmp/ai_exchange/review_dirichlet_*.md`. Plan: `todo/closed/dirichlet_on_sidesets.md`.

## Summary

The solve takes fixed values from the dofs of rank 0 only. The old call fixed the nodes of the facets each rank owns, and the values of the other ranks reached rank 0 once, at setup, as 0. On a bar in air 24 of 55 boundary
nodes stayed at 0 on 2 ranks and 27 on 4 ranks, without a message. The thermal field creates no sidesets, so the same call ended in a null pointer.

`DofManager::fix_nodes_on_sidesets` now collects the nodes on rank 0 from the facets of the mesh, and each step writes their values. The thermal condition uses the same path and needs no sideset of its own.

## Rulings ( Christian )

- Two different prescribed values at one node are a contradiction and stop the setup. A first ruling ( last one wins, warn ) was replaced. A natural condition beside a prescribed one is no contradiction: in a Poisson problem
  with symmetry on one axis and a value on the other, the value defines the origin. In BELFEM `antisymmetry` is natural for φ; `air`, `buffer` and `ferro symmetry` set φ = 0 and do count.
- The scope was cut to the core after the first version supported far sides of cuts, both sides of interfaces and gauge pins that nobody had asked for. Such cases now stop with a message.
- The core computes in SI. A user function returns SI values, temperatures in K, so a missing conversion of `units` is no defect. Claude and two auditors had taken it for one; the rule was written nowhere. It is now §5 of the core
  principles in `doc/coding_philosophy.md` and stands in both input documents.

## What the juries changed

Plan: automatic pins on a component that a condition already fixes, pinning at the source of a periodic pair, interfaces whose facet lies on the side without the field. Code, first round: approve, approve, reject ( Astra ), above
all for overlaps without a message. Second reading, reject: equal constants in K and °C were refused, `sidesets : 5, 6@tape` dropped an entry, the check at a cut trusted any duplicate whose original is fixed, and a test expected that. Third
reading, approve with changes: an infinite amplitude passed the new tolerance.

## Left on purpose

- `SideSet::impose_dirichlet` fixes a duplicated node of a symmetry plane itself, the contradiction check looks at its source. No deck known.
- An automatic gauge pin may be left out wrongly with periodic buffer layers or thin-shell duplicates ( read by two auditors, not reproduced ). A thermal model without a free temperature leaves an empty system ( read, not run ).
- Three constants that differ in the 12th digit are accepted or refused depending on their order. The error names a bearing by its point, not by its label.
- One uniform φ on a connected boundary only shifts φ; a test shows that the field does not change. The magnetic condition matters between two separate surfaces.
