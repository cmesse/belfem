# A saved step's loss is one element pass; DR-215 struck. DR-214's cap effect measured, back to P2

**Date:** 2026-12-16
**Purpose:** Fix DR-215 ( the `dotQ` written for every saved step was twice the dissipation on one rank and ( 1 + f )/2 of the
one-rank value on two ), and measure DR-214 before deciding its priority.
**Module:** `src/fem/kernel/cl_FEM_Controller.cpp` ( `save_IV` ), `src/fem/maxwell/matrices/mt_maxwell_h.hpp` ( comment ),
`tests/fem/test_WarmRestartFrameIndex.cpp` ( one test ), `src/fem/maxwell/doc/maxwell_usage_guide.md` §9.3, debt register, todo plans.
**AIs involved:** Claude Opus 5.5 ( primary, session Cohomologies 2 ). Plan jury and code jury: Codex `gpt-6.3-astra`/high, Grok
`grok-4.7`/high. Language sweep of the guide paragraph: Codex `gpt-6-luna`/medium.
**Status:** DR-215 struck ( Christian ). DR-214 raised to P1 on 2026-12-15, back to P2 on 2026-12-16 ( Christian ) after the
measurement below. Plan `todo/closed/dotq_saved_step_second_pass.md`.
**Verification:** sandbox `/tmp/dr215_gate`, `a274cb7` plus the three source files, release/Blaze, built and run on Christian's
request: `make check-fast` 8/8; the new test fails with the fix removed; `disk_ramp` to 0.2 s on one and two ranks. DR-214 runs in
`/tmp/dr214_period` with the relab dev binary `f1838ed`.
**Literature References:** none needed ( output bookkeeping; the measurement design is linear extrapolation in the turn count ).
**Exchange:** `review_dotq_second_pass` ( plan round, code round, reconciliation tables, the own-files diff ).

## DR-215

`Controller::save_IV` runs `compute_full_matrices()` before a step is written. That reaches the same element kernels as the Jacobian
assembly ( `h_picard`, `h_newton_mu0`, `h_newton_mu`, `h_side_connector`, `h_side_connector_newton` ), and each adds its ohmic power to
the global through `save_dotQ` ( `+=` ). The pass was not bracketed by `reset_dotQ` / `collect_dotQ`, so the written value was the
step's last assembly D plus rank 0's share D₀ of the extra pass: 2D on one rank, ( 1 + f ) D with f = D₀/D on two, i.e.
( 1 + f )/2 of the one-rank value ( `disk_ramp`: f = 0, exactly half ).

Fix ( D1 ): the three lines `reset_dotQ(); compute_full_matrices(); collect_dotQ();`. The written value is now one pass at the final
fields, summed over the ranks. Side effect, accepted: the pass that used to only add now also overwrites, so a value the segregated
path or a thermal stall left behind is replaced by the one at the fields being written.

Test ( D2 ), `WarmRestart.SaveIVKeepsTheOhmicPowerOfTheStep`, on the wire fixture: solve one step from the dump, read `dotQ` after
`finalize`, overwrite it with −1, call `save_IV` twice; each time the value must come back to the step's within 1e-12 relative. The
overwrite was Codex's code-round point: without it, a `save_IV` that does nothing would pass.

Plan jury: both approved D1. Accepted: the planned probe `element_rho · |J|² · V` is not the kernel's `Σ ρ|j|² w dV` ( dropped );
"converged" and "exactly doubled" overstated ( the extra pass sees the committed fields, not a converged Newton state in every exit );
the two-rank value is ( 1 + f )/2, not one half in general; the `save_dotQ` comment needed rewording; a permanent test instead of a
probe; G3 needs a cold start. No P0 or P1. Code jury: both approved. Applied after the round on Christian's word: Grok's comment wording,
Codex's −1 overwrite; not re-read by an auditor. Left: no MPI unit test for the collect ( G2 covers it ), sideset kernels ( none
calls it ), the allocation in `collect_dotQ`. Refuted: Grok's "one copper cell" ( `wire_mesh` is a 5 × 5 GridMesh ).

Gates:

| gate | result |
|---|---|
| `make check-fast` | 8/8, 130 s; no compiler warning in the touched files ( 23 × the linker's duplicate `-rpath` notice ) |
| D2 with the three lines reverted | fails: 1.1546 against 2.1546, i.e. −1 + D; restored, passes |
| `disk_ramp` 0.2 s, 1e-11, 1 vs 2 ranks | ten saved times on both; `dotQ` agrees to 2.2 · 10⁻⁸ ( max at 0.16 s ) |

Residue, records only: checkpoints, Exodus files and IV tables written before the fix keep the doubled value. Loss figures recorded
before it carry the factor ( the DR-218 row says so ); ratios between runs of one binary on one rank, as in DR-218's gate and the
DR-214 measurement below, do not.

## DR-214: what the untied layers do to the result

Model: a run over n turns gives Q(n) = n q + e for a per-turn quantity q and an end-plane term e. Two estimates of e: 2 Q(1) − Q(2)
and 2 Q(2) − Q(4), from `corc_twolayer` with `C.numTurns` 1, 2 and 4 ( whole turns map each tape onto itself ), same deck to 2.2 s.
Noise floor: a second 2-turn mesh with `Mesh.RandomSeed = 7` in the volume step ( 85 290 against 85 238 nodes, identical topology
file ). Runs: 1 turn 1808 s, 4 turns 7752 s, reseeded 2 turns 3366 s, serial.

| quantity, relative to q | 2Q(1) − Q(2) | 2Q(2) − Q(4) | reseed |
|---|---|---|---|
| U per tape, ≤ 0.9 s | −5 · 10⁻⁴ | −2 · 10⁻³ | ~10⁻⁵ |
| U per tape, 1.2–2.2 s, largest | 2.2 · 10⁻² | 4.8 · 10⁻² | 1.8 · 10⁻² |
| dotQ, 0.6–2.2 s, largest | −2.2 · 10⁻¹ ( 0.9 s ) | 9.4 · 10⁻² ( 0.9 s ) | 2.3 · 10⁻¹ ( 1.4 s ) |
| dotQ at 2.2 s | 3.5 · 10⁻⁴ | 3.1 · 10⁻³ | −1.3 · 10⁻³ |
| cap mismatch, film/buffer level, largest per tape | 2.5 · 10⁻² ( 1 turn ) | 2.3 · 10⁻² ( 4 turns ) | 2.5 · 10⁻² ( 2 turns ) |

Reading: before the loss sets in, the two estimates disagree by four times at 10⁻⁵ noise, so the difference depends on the turn count
through the mesh, not through a fixed cap term, and is at most 0.2 %. After it sets in, the reseed scatter is as large as both
estimates and follows the 1-vs-2 estimate save by save ( both share the original 2-turn run ), so no cap effect is resolved. The
mismatch at the caps itself is the same for every period length; other levels stay near 10⁻⁵. Blind spot: an error per unit length
is in q, not in e; only the tie itself can show it.

Christian set DR-214 back to P2. Not filed, by his choice: the 23 % mesh scatter of the loss during the 1.3–1.7 s rise, larger than
anything the caps do.

Cost: three CORC runs 3.6 h of one core, alongside the DR-218 queue of another session; the 2-turn reference was already on disk.
