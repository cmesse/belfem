# Every rank gets complete thin shell stacks ( DR-236 )

**Date:** 2027-01-01
**Purpose:** Stop the crash in `ProtoMesh::create_thinshells` when a rank holds only some layers of a thin shell
**Module:** mesh
**Status:** DONE 2027-01-01, closed with DR-236. Two differences from the plan: the completion also runs from a facet to its stack ( periodic tape on 4 ranks ), and the closure loop selects the original of a duplicate node ( Astra, code audit ). Fable, Astra and Grok read the code; details in `devlog/dl20270101_thin_shell_stacks_on_every_rank.md`.

## Defect

- [x] **D1 ( HIGH )** `Distributor::select_entities` takes the master and slave elements of every selected facet ( comment "pick master and slave
  elements of all facets" ). Nothing adds the other layers of the same stack. If a shell facet points to its first and last layer, a rank
  can receive both without the layers between. `ProtoMesh::create_thinshells` skips a shell only if it has no block at all; for some of them,
  `ThinShell::set_thicknesses` dereferences `nullptr`. In Debug the `BELFEM_ASSERT` before it throws on one rank. Found by another session: two TRI3
  shells with a common edge, three PENTA6TS layers, no volume elements, 4 ranks: segmentation fault in Release, hang in Debug. Two layers
  or two ranks run. Read by Claude, not yet reproduced here.

- [x] **D2 ( HIGH, Astra; read by Claude )** A rank can hold layers of a shell without its facets. The side set is then empty and is dropped, and
  `create_thinshells` skips the shell. `cl_FEM_Kernel.cpp` counts the ghost elements of the layers per shell ( `tNumNotMyElements` ), but fills
  `tNotMyIDs` from all elements, so it writes past the end. No run is known that reaches it. Completing the layers without the facets would make it more likely.

## Who can reach it

- **Shell facets that point to the layers** ( heat only, no volume ): yes. `ThinShellFactory` leaves the facets on the elements they had; the
  reporting session points them to the first and last layer itself. In Fable's model of the selection, three layers give the crash condition in 194 of 300
  random partitions on 4 ranks and in 87 on 2, two layers never. That two ranks ran was luck.
- **Air or solder next to the shell, one shell or two with a common edge:** no partial stack ( three auditors by reading, model 0 of 300 ). The facets point to the
  volumes, the layer nodes belong to one shell only, and a rank that owns a layer element owns the stack.
- **Periodic decks with a buffer layer:** partial stacks are possible, because the periodic condition of the buffer selects nodes of other stacks. In the model
  88 of 300 partitions on 4 ranks have them and none meets the crash condition, because the rank holds every block through other stacks. Not run in BELFEM. `tapestack3d`
  is such a deck; that it runs shows only that it does not crash.

## Steps

- [x] **R1** Tests first, in the MPI program, on 2 and 4 ranks, with `ThinShellFactory` and without the Maxwell factory. The owners are set by hand, so that
  the case does not depend on METIS. Every shell facet gets a master and a slave, because `partition_mesh` reads both: ( a ) two strips of TRI3 with a
  common edge, three layers, facets on the first and last layer; ( b ) the same between two solid blocks; ( c ) two layers as control; ( d ) a periodic
  tape with a buffer; ( e ) one case with edge coating. On every rank, by ID: a layer element is present exactly if its whole stack and its shell facet are, and ghost volumes
  equal those of the owner. ( a ) has to fail on the old code.
- [x] **R2** `Distributor::select_entities`, after the masters and slaves are selected and before the nodes of the selected elements are: for each `ThinShell` and each index
  `e`, if the element `e` of one block is selected, select the element `e` of all blocks, the shell facet `e`, its nodes, and its master and slave. `BELFEM_ERROR` if a block and
  the shell differ in the number of elements.
- [x] **R3** `ProtoMesh::create_thinshells`: the `BELFEM_ASSERT` on the number of blocks becomes a `BELFEM_ERROR`. It can not stop a deck that runs today: the same
  condition dereferences `nullptr` in Release.
- [x] **R4** Sources that are added after R2 ( periodic meshes ) can bring a facet or an element. Extend the source check of the Debug build: master and slave of every
  selected facet, and all layers of every selected layer element, are selected. If a test or a deck trips it, repeat R2 inside the closure loop.
- [x] **R5** Code jury, comment sweep, all suites in Release/Blaze and Debug/Armadillo, MPI on 2 and 4 ranks. `corc_twolayer`, `tapestack3d` and a tape deck on 4 ranks for
  a few steps, before and after: same results to solver tolerance, and a restart.

## Alternatives

| | Why not |
|---|---|
| A rank without the full stack gets no `ThinShell` object | every user of a shell would have to accept layers without a shell; this is D2 |
| Message only ( R3 ) | the reported model still does not run |

## Open questions

- **O1 RESOLVED 2027-01-01** A wall of the coating arrives with at least one layer element of its stack ( three auditors, read, medium ); R2 completes the rest. Tested by R1 ( e ).
- **O2 RESOLVED 2027-01-01** Possible in principle for facets, no present mesh found; see R4.
- **O3 RESOLVED 2027-01-01** The order is the same in all blocks; the kernel relies on it for the owners and for the volumes.
