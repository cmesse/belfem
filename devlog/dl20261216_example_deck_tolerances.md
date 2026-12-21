# Example deck tolerances against 1e-11; DR-218 struck with residue

**Date:** 2026-12-16
**Purpose:** Settle DR-218: does each example deck's shipped nonlinear magnetic `tolerance` give the same loss and voltage as 1e-11,
and if not, which value does the deck get.
**Module:** `examples/*/input.conf` ( ten decks ), two example READMEs, `doc/input_file_reference.md` §4.2, debt register, todo plan.
No C++ change.
**AIs involved:** Claude Opus 5.5 ( primary ). Plan jury ( 2026-12-15 ): Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high. Code jury
( 2026-12-16 ): the same two. Language sweeps: Codex `gpt-6-luna`/medium, twice.
**Status:** DR-218 struck with residue ( Christian, 2026-12-16 ). Plan `todo/closed/example_deck_tolerances.md`.
**Verification:** one night of runs in `/tmp/belfem_dr218`, devel binary `f1838ed` ( `git diff f1838ed HEAD -- src tests config CMakeLists.txt
share` empty ), serial, release/Blaze; scored by the gate script `tolgate.py`. The decks themselves were not rerun after the edit: each edited
`input.conf` is byte-equal to the arm B that ran, `target iterations` aside. `tape_quench_usermat` at 1e-10 did not run.
**Literature References:** Messe et al. 2023, §4, the sentence after Eq. 13 ( Newton to ε = 1e-11 against checkerboarding ).
**Exchange:** `review_example_deck_tolerances` ( plan round, code round, both sweeps; gate script and its output kept as
`..._tolgate.py` and `..._gate_output.txt` ).

## Summary

Every deck that was gated FAILs at its shipped value. The worst is `disk_ramp` at 1e-7: its loss is 31 times the converged one, and its
dissipation rises during the hold, where it should decay, which is the checkerboarding Messe et al. 2023 warn of. Nine decks now run at 1e-11,
`tape_quench_usermat` at 1e-10, and the input reference says the 1e-6 default may be too loose.

## The gate

Two arms per deck from the same binary: A is the shipped deck, B the same deck with only the magnetic `tolerance` at 1e-11, and C at 1e-12 as
the bracket. Voltage: rms over the save times, per channel, divided by that channel's peak in the tight arm; a channel counts if its peak in
either arm is at least 1e-3 of the largest one ( O1, O3: Christian ). Loss: ∫dotQ dt over the common saved interval, dotQ linear between
saves. 1 % limit. Any metric FAIL fails the deck; a missing metric is NOT SHOWN.

| deck | shipped | A vs B | B vs C ( 1e-12 ) | cost of B |
|---|---|---|---|---|
| disk_ramp | 1e-7 | loss 31× | loss 3e-5 | 0.92× solves, same steps |
| disk_pulse | 1e-7 | loss 2.6× ( 5–425 ms ) | loss 5e-6 ( to 305 ms ) | ≥ 35× steps; 425 of 500 ms in 2 h |
| tapestack2d_layered | 1e-7 | loss 1.3 % | 6e-7 | 0.5× solves |
| costheta | 1e-8 | U 1.6 % | U 0.33 % | 2.5× solves |
| undulator2d | 1e-8 | loss 1.7 %, U 3.7 % ( to 240 s ) | 0.27 %, U 0.88 % ( to 190 s ) | 2.2× solves |
| gantry | 1e-7 | U 2.1 % large coils, 5.5 % small; loss 0.10 % | U 0.74 % large, 4.6 % small; loss 0.08 % | 1.2× solves |
| tape_with_contact_and_defect | 1e-7 | U 4.7 % ( 3.3 µV channel ); loss 0.05 % | not run | 5× steps |
| tapestack3d | 1e-7 | U 8e-8 ( to 3 s ) | — | 1.0 |
| racetrack_usermat | 1e-7 | U 2e-7 ( to 200 s ) | — | 1.0 |
| tape_quench_usermat | 1e-7 | not shown: B wrote no row | — | Δt ~5 µs |

No arm B accepted a step at stall or ended in a floor abort. `tapestack3d` and `racetrack_usermat` already converge to round-off at 1e-7,
so 1e-11 costs nothing there ( O5: Christian chose to tighten the 1e-7 decks of the slow set ).

## Decisions ( Christian, 2026-12-16 )

- `disk_pulse` 1e-11 despite the cost: the fast run's loss is not a result. Its README now states the run time and the 2.6 factor with its window.
- `gantry` 1e-11. Its coils below 10 % of the largest peak differ by ~5 % between 1e-11 and 1e-12 as well, with different accepted step
  sequences: a time-discretisation effect, carried to DR-220 as evidence.
- `tape_with_contact_and_defect` 1e-11 without a bracket.
- `tape_quench_usermat` 1e-10. At 1e-11 Picard and the Newton escalation both stop at ~1.2e-10, every stall cuts the step, and Δt stays near
  5 µs against ~0.1 ms at 1e-7. I first reported that level as ~1e-5: I read the log's dB column as 20·log10, but it is 10·log10
  ( `cl_FEM_Controller.cpp`, `real dB = 10. * std::log10( aEpsilon )` ). Grok's challenge of the promotion predicate exposed it, and
  Christian decided again on the corrected number.

## What the code jury changed

Codex ( changes requested ) and Grok ( do not land as written ) agreed that the gate as written was not met for gantry and
tape_with_contact; that was already Christian's decision, and the close is a strike with residue rather than a pass. Applied on
Christian's word: the `tapestack3d_quench` deck comment still called its 1e-9 tighter than the parent's 1e-7; the `disk_pulse` README number
now carries its window; the input reference says "may be too loose … about 30" instead of a flat claim; the gate's channel floor looks at
both arms ( Codex: a channel near zero in B but large in A was excluded; on `tape_with_contact_and_defect` `U_2` is 1.0e-7 in A and 7.6e-12 in B,
no verdict changed ), and a zero loss in both arms no longer scores PASS; the remaining §4.2 line citations in the input reference were
stale and now cite tokens. Grok also found the plan's library column wrong ( every deck names a library ) and that the register's
`disk_ramp` cost ( 4.6× iterations, screening binary ) disagrees with this gate ( 0.92× solves, same steps, current binary ); the register
row now carries the gate's number. Grok noted that the source comments at the Picard-to-Newton switch call the handoff "Eq. 13" and use
1e-4 where the paper's handoff is ε_p = 1e-3 before Eq. 13; not changed here.

## Residue

No verdict over the horizon: `corc_twolayer`, `pancake` ( 1e-9 ), `corc_garber_effect`, `corc_periodic_bc` ( 1e-10 ), `tapestack3d_quench`
( 1e-9, now looser than its parent ), `tape_quench_usermat` at 1e-10. Gated in part: `undulator2d` 240 of 540 s, `disk_pulse` 425 of 500 ms.
Kept on screening evidence ( pass on binary `89877c4` ): `dipole`, `helix`, `rlc_circuit`, `tapestack_circuit`, `tapestack2d_racetrack`.
The gate script changes after the code round ( floor over both arms, zero loss ) did not get their own jury round; they change no verdict.

## Files Updated

`examples/{costheta,disk_ramp,disk_pulse,tapestack2d_layered,undulator2d,gantry,tape_with_contact_and_defect,tapestack3d,racetrack_usermat,
tape_quench_usermat}/input.conf`, `examples/tapestack3d_quench/input.conf` ( comment ), `examples/disk_pulse/README.md`,
`examples/tapestack3d_quench/README.md`, `doc/input_file_reference.md`, `todo/closed/example_deck_tolerances.md`, `todo/README.md`,
`todo/debt_register.md`, `todo/debt_register_closed.md`, `devlog/campaigns/release_1.0.md`.

## Addendum: an energy bound replaces the citation

Christian, 2026-12-16: the 1e-11 recommendation in Messe et al. 2023 has no evidence behind it and is not used as a reason. He expected
the decks to have worked in earlier versions; the usermat decks are the known exception. The v0.9.5 runs from 2026-12-14 give the same
disk losses at 1e-7 as devel ( `disk_ramp` 2023 against 1968, `disk_pulse` 191 against 191, `tapestack2d_layered` 1.76 against 1.76 ). The
0.9.5 release notes list no thermal fix and no change to the convergence test, and the three decks have no thermal field. So the
behaviour predates 0.9.4, or it was always there.

A bound that is independent of the solver: with a uniform applied field, the energy the source supplies is μ0∫|m| dHa, so the
dissipation is at most B_a·m_max. For a fully penetrated cylinder m_max = π·Jc·R³·d/3 = 70.7 A·m² ( Jc 1e8 A/m², R 38.1 mm, d 12.2 mm ).
With the power law, J/Jc ≈ ( E/Ec )^(1/n) ≈ 1.23 at the edge field E ≈ R/2·dB/dt. That gives ≤ 87 J for `disk_ramp`, and ≤ 190 J for
`disk_pulse` with two ramps at 10 T/s. BELFEM's dissipation is half of ∫dotQ ( DR-215 ): `disk_ramp` 984 J at 1e-7, which is 11 times the
bound, and 31 J at 1e-11. `disk_pulse` gives 96 J and 37 J, both within its bound, so the bound does not decide that deck. The deck's
full-penetration field is μ0·Hp = 1.94 T ( Hp = Jc·d/2·ln( 2R/d + √( 1 + (2R/d)² ) ) ), so the 1 T ramp penetrates partly, which fits a
value well below the bound. This is a hand calculation with constant Jc; a field-dependent Jc only lowers the bound. Reviewed, not
verified.

Open, and not part of DR-218: why a looser stop breaks energy conservation instead of only losing accuracy. A candidate, not checked:
‖b‖ in ε = ‖Ax−b‖/‖b‖ is dominated by the air or background-field rows, so a relative 1e-7 is loose in the superconductor.

## Addendum 2 (2026-12-17): night 2, the residue decks

Binary f1838ed as before, one rank each, `tolgate.py` as fixed by the code jury.

- `tapestack2d_racetrack` ( shipped 1e-7 ) over the full 20 ms: 1e-7 against 1e-11 PASS ( U rms 0.31 %, loss 3e-7 ), 1e-11 against 1e-12 PASS ( 0.12 %, 2e-7 ). Kept at 1e-7.
- `tapestack3d_quench` ( 1e-9 ) against 1e-11 to 3.3 s, the common horizon: FAIL, loss 2.1 %, the small channel U_2 ( 0.3 % of the largest peak ) 16 % rms, the large one 0.11 %. 1e-11 is also cheaper: it reached 4 s in 9.7 h with 149 steps, while 1e-9 stopped at the 12 h cap at 3.3 s with 272. Set to 1e-11 by the rule ( FAIL → 1e-11 ); no 1e-12 bracket.
- `tape_quench_usermat` at 1e-10: the same floor as at 1e-11, Picard and Newton stall at −99.3 to −99.6 dB ( 10·log10, so ~1.15e-10 ), 7 stalls, 1 ms in 2.5 h against 5 ms at 1e-7. Set to 1e-9 ( Christian ), about 9× above the floor, not gated. The floor is recorded under DR-222.
- `doc/input_file_reference.md`: "Ten example decks use `1e-11`."
