# Every rank gets complete thin shell stacks

**Date:** 2027-01-01
**Purpose:** repair of the crash with three or more layers on several ranks ( DR-236 )
**Module:** mesh
**AIs involved:** Claude Opus 5.6 ( change, tests ); plan and code jury: Fable, gpt-6.3-astra high, grok-4.7 high; sweeps gpt-6-luna medium
**Status:** done; plan `todo/closed/thin_shell_complete_layers_on_every_rank.md`
**Verification:** all 21 test programs in Release/Blaze and Debug/Armadillo ( cache checked ), MPI on 2 and 4 ranks; afterwards only comments, two messages and the new tests changed, and the new tests ran again in both builds. Five deck runs on 4 ranks before and after, with restart
**Exchange:** `review_thin_shell_layers`, `sweep_ts`

## Summary

`Distributor::select_entities` took the master and slave of a shell facet, but not the layers between. Another session reported the crash for two TRI3
shells with a common edge, three layers and no volume elements on 4 ranks. `complete_thin_shells` now selects a facet and its whole stack
together, with master and slave. The check in `create_thinshells` is active in every build.

## What the tests showed on the old code

- Two strips, three layers, facets on the layers: segmentation fault in Release, assertion and then a hang in Debug, on 2 and on 4 ranks. That two
  ranks ran in the report was luck of the partition.
- Second defect ( Astra, from the code ): layers can arrive without their facet. A periodic tape with a buffer had 22 elements per layer and 17 facets on 2
  ranks. If a rank misses all facets of a shell, `compute_element_volumes` would write past the end of its ID list. No run is known that reached this.
- On 4 ranks the same tape had a facet without its layers. The completion therefore runs in both directions, unlike the audited plan.

## What the code audit changed

- The closure loop selected the duplicates of a node, but not always the original. One line; older than this change.
- The first version of the tests passed several wrong repairs. Six were built and run on 2 and 4 ranks: no master and slave, facet to stack only, stack to
  facet only, last shell only, every stack everywhere, no original. Each fails at least one test now.
- Kept as Debug checks: a facet or element that sources add after the completion. Nobody found a mesh that trips them.

## Decks

`corc_twolayer`, `tapestack3d`, the same with ghost interfaces, `tape_with_contact_and_defect`, `tapestack2d_layered`; two steps and two more after a
restart. Currents and voltages of the driven circuits agree to better than 1e-6; larger relative differences only in values at rounding level.

## Files Updated

`cl_Mesh_Distributor.hpp/.cpp`, `cl_ProtoMesh.cpp`, `tests/fem/test_ShellStacksMPI.cpp` ( new ), `tests/fem/CMakeLists.txt`,
`src/mesh/doc/mesh_contracts_and_invariants.md`, register, plan
