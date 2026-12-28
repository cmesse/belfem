# Saved J beside a buffer, terminals of a finished mesh, a step at rest

**Date:** 2026-12-28
**Purpose:** DR-221, DR-226 and DR-227 in one round; the ruling on the bare tape edge ( DR-207, point 12 )
**Module:** `src/fem/maxwell` ( `MaxwellFactory` ), `src/fem/kernel` ( `SolverData`, `Postprocessor`, `Controller` ), `src/mesh`, `python/belfem_conf`, `tests/fem`
**AIs involved:** Claude Opus 5.6 ( plan, code, runs ). Plan jury and code jury, blind: Fable ( Claude agent ), Codex `gpt-6.3-astra`/high, Grok `grok-4.7`/high.
The fixes were read twice more by Astra. Language: five sweeps, `gpt-6.1-terra` and `gpt-6-luna`/medium.
**Status:** DR-221 struck. DR-226 struck after the closing runs below; DR-227 open.
**Verification:** Sandbox `/tmp/belfem_coating`, release/Blaze and debug/Armadillo: all suites pass, the MPI programs on 2 and 4 ranks. After the last corrections the
affected tests and the MPI programs ran again; only comments changed after that. Every break is caught but one ( below ).
**Exchange:** `tmp/ai_exchange/small_round_*.md`. Plan: `todo/small_round_factory_controller_postprocessor.md`.

## Summary

- **Saved `J` beside a buffer** ( DR-226, 5 ). The output step typed every shell block as a conductor, so the insulating buffer entered the averages of its neighbour nodes.
  The solution was never affected. The buffer blocks now keep their type and are left out. In layers of one metal, the saved `J` is uniform through the layer to 1e-6.
- **Terminals of a finished mesh** ( DR-226, 9; ruling Christian ). Every loaded mesh is refused if the deck lists other terminals or another order. A file without a
  terminal record is accepted if its configuration tag is that of the deck, because the tag holds the terminals.
- **Tapes that are not supported** ( DR-226, 8 and 13 ): on the outer boundary, branching, or a sideset listed twice. They are refused by name before the cuts. A branching
  tape had never worked: setup aborted in the node tables, with or without a buffer, in 2D and 3D.
- **A step at rest** ( DR-227, 1 ). If every entry of the load and of the residual is zero, the step is accepted, in every deck.
- `.BFM` and `.hdf5` are treated like `.bfm`. A mesh called `memdump.hdf5` is refused, because the run writes its restart data there.
- `belfem-conf` asks for `materials` only where a layer or a domain needs it; `examples/dipole` has none and was wrongly reported.
- **Bare tape edge** ( DR-207, 12; ruling Christian ): it joins the conductors on both sides of a buffer without resistance. Documented with the measured currents.

## What the checks found

- `arma::norm` of a vector of zeros and one NaN is 0. My first rule for a step at rest used norms and could have accepted such a state ( found by Astra, reproduced ).
  A second version with a safer norm would have accepted a load of 1e-200. The rule now looks at the entries.
- The break for the saved `J` first passed unnoticed, because it changed only a count. With the old block type put back, the test fails on 1 and on 4 ranks.
- Five tests of the step control had used the 0/0 residual to force a rejection. They now put a NaN into the load through a circuit without terminals, which takes the same
  path as before. A first version forced a circuit failure instead and no longer reached the general message at the retry limit ( found by Astra ).
- My MPI script did not set `BELFEM_TESTRANKS`; the launcher check failed until it did.

## Open Questions

- DR-226: a run of a 2D `background` deck, and `pancake` three times alone and three times beside other solvers.
- DR-227: the exact search for `bdf5`.
- Left out, listed in the plan: a mesh linked to `memdump.hdf5` under another name ( asked for by Astra ), and a test for a rank without a block to evaluate; that break
  passes unnoticed.

## Closing runs for DR-226

- **2D `background`.** `bar_in_air_tri3`, a copper bar in air, ramp to 0.1 T within 0.1 s in direction ( 0.6, 0.8, 0 ), saved at 1 s, on 1 and 4 processes. Every node that belongs to an element holds B = ( 0.06, 0.08 ) T, largest deviation 2.4e-7 T. Four copies of nodes that no element uses hold 0.
- **`pancake`.** Three runs alone and three beside six other solvers, load up to about 100, swap nearly full: all exit 0. The PETSc crash counts as not reproducible ( ruling Christian ); its cause is not established.
- **Seen on the way:** in the `background` run the field is constant after the ramp, the rate is rounding noise, and the controller still warns of an error of the time derivative far above 100 %. The results are not affected. Not changed.
