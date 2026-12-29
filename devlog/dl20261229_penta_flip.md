# PENTA15 and PENTA18: one wrong pair in the flip of mirrored elements

**Date:** 2026-12-29
**Purpose:** Record of the corrected swap lists and of the test that covers the lists of 20 element types.
**Module:** fem/kernel
**AIs involved:** Claude Opus 5.6 (code, test); code jury, blind: Fable, Astra (gpt-6.3-astra, high), Grok (grok-4.7, high); comment sweep: gpt-6-luna, medium.
**Status:** done
**Verification:** in two sandbox builds (Release/Blaze, Debug/Armadillo) all tests of `test_fem` with the first version of the new test, the final version of the new test, and `femmpi` on 2 and 4 ranks pass. The other suites were not repeated after the change. The sandbox also held the uncommitted `bdf5`, thermal sub-step and resistivity changes.

## Summary

`MeshChecker` flips an element with negative volume by an exchange of node pairs. In the lists of PENTA15 and PENTA18, node 6 went to 9 instead of 8.
Nodes 6 and 8 are the middles of two bottom edges, which trade places when corners 1 and 2 do; node 9 is the middle of a vertical edge and stays. A flipped element had nodes 6, 8 and 9 in the wrong place.
Elements in normal order were never affected, and PENTA6 was right. By reading, equations on PENTA15 and PENTA18 volumes stop at setup in `Calculator::allocate_memory`, so no result is known to be wrong.

## Tests

`tests/fem/test_MeshChecker.cpp` mirrors one element of each type, lets the checker flip it, and compares every node with the linear map of the corners and the sign of the Jacobian near every node.
With the old pair PENTA15 and PENTA18 fail. An extra exchange of the corners 0 and 3 in PENTA6, Astra's example, passed the first version of the test and is caught now.
Any other list that is a mirror symmetry of the element passes too, which is correct behaviour.

## Open Questions

- TRI15 and TET35: `mesh::number_of_nodes` returns 0 for them, so the volume check stops with an unclear matrix error. Not changed; both are missing in the test, as are HEX8TB and the other thin-shell types.

## Files Updated

`src/fem/kernel/cl_MeshChecker.hpp`, `tests/fem/test_MeshChecker.cpp`, `tests/fem/CMakeLists.txt`
