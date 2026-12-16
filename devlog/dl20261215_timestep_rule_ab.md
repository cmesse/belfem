# The new step rule against v0.9.5 on every example deck; DR-217 struck, slower growth after a failure reverted

**Date:** 2026-12-15
**Purpose:** Settle DR-217 with the owed long runs: A/B of the shipped rule ( v0.9.5 ) against devel `f1838ed` on all example decks,
accuracy against fine references, and a try at the one cost left ( `costheta` ).
**Module:** `src/fem/kernel` ( `cl_FEM_Controller`, `fn_FEM_timestep_control.hpp` ), debt register, todo plans. No source change is committed.
**AIs involved:** Claude Opus 5.5 ( primary; one recommendation by Claude Fable 5.2 ). Plan jury and code jury of the slower growth: Codex
`gpt-6.3-astra`/high and Grok `grok-4.7`/high, same two for the question round on two fixes. Earlier assessment of the true-residual line
search ( 2026-12-14 ): Codex and Grok at high, then xhigh.
**Status:** DR-217 struck under the DR-42 exception ( Christian ), fast-phase gate surviving. DR-220 and DR-221 filed. Slower growth after a
failure cancelled and reverted. R7 ( relaxation ) carried.
**Verification:** runs in `/tmp` sandboxes, release/Blaze, serial, `OMP_NUM_THREADS=1`. The reverted rule passed 27 of 27 timestep tests in its
sandbox; nothing of it remains. No `make check` this session: the tree's source is unchanged.
**Exchange:** `review_timestep_growth_after_rejection` ( plan, code and question rounds; final diff kept as `..._final.diff` ),
`review_newton_true_residual`.

## Summary

The release and devel ran the 0.9.5 decks as pairs, 2.5 h cap per run, compared up to the simulated time both reached; work is magnetic plus
thermal iterations including failed attempts. Devel does less work on almost every deck ( −74 % on `tape_with_contact_and_defect`, where the
release collapses at 282 ms, −50 % on `tapestack_circuit`, −24 % on `gantry` ), the same on the rest, and 12 % more on `costheta`. Its
largest ratio of successive steps is 2.0, the release's 276. `rutherford` fails at setup in both ( `clean_spfa` assertion ).

## Accuracy against references

References: devel binary, steps 4 to 10 times below devel's median, tolerance 100 times tighter. Voltage error per channel over the
channel's largest reference voltage, first row excluded, rms / max:

| Deck | Release | Devel |
|---|---|---|
| `undulator2d`, 410 s | 4.27 / 77.5 % | 2.30 / 22.7 % |
| `gantry`, 11 s | 5.20 / 34.6 % | 5.11 / 20.3 % |
| `tapestack2d_layered`, 15 s | 2.47 / 31.6 % | 2.53 / 32.4 % |
| `tapestack_circuit`, 61.5 ms | 9.78 / 25.7 % | 14.9 / 40.3 % |

`tapestack_circuit` writes every step; the reference ( 0.018 to 0.1 ms, at most 3.3 % between samples ) is interpolated. Devel runs at the
deck's `maximum timestep` of 0.5 ms throughout, the release fell to 0.08 ms after 50 ms only because its attempts failed. Christian chose
the test: devel at 0.25 ms gives 5.23 / 13.0 % with 4385 iterations against the release's 5254; at 0.1 ms 0.51 / 2.30 % with 7577. The
error is the deck's step limit. Neither controller estimates a time error → **DR-220** ( P2, not blocking ): a predictor–corrector error
estimate as a growth limit is the candidate.

## Noise

Two runs of one binary are not always equal. `costheta` repeats bit for bit ( 758 iterations, the same steps ), so its +12 % is real.
`gantry` does not: +2.1 % by 7 s, +0.4 % at 14 s; on BDF5 decks single steps took 24 vs 27, 8 vs 9, and 41 vs 9 plus a failure at an identical
Δt. Differences of a few percent on those decks are noise.

## Slower growth after a failure: tried, reverted

`costheta` fails in a cycle: after a failure at Δ the step holds at Δ/2, grows by 1.5 and fails again below Δ. Plan: after a failed attempt
grow by at most 1.1 until an accepted step reaches the failed size ( Christian chose the start at the retry, not a knee at 0.75 Δ ).
Plan jury: 3 of 9 rejections were the first regrowth, which the knee missed; rejection counts were one too high on four decks ( unfinished
last attempts counted ). Code jury, all confirmed: an existing controller test failed ( 3.3 vs 4.5 ms ), the constant was odr-used
( `inline constexpr` ), the docs overstated the limit for the step taken and ignored the order dependence, and a step accepted on a
stalled thermal residual cleared the memory ( guard added ).

| Deck | BDF | Failed, devel → rule | Iterations |
|---|---|---|---|
| `costheta` | 1 | 9 → 5 | −0.5 % |
| `undulator2d` | 1 | 47 → 27 | +2.4 % |
| `tapestack_circuit` | 1 | 5 → 19 | **+38.8 %** |
| three BDF5 decks | 5 | equal | within 1 % |
| `disk_ramp`, `dipole` | – | 0 | `iv_results.csv` byte-identical |

Mechanism on `tapestack_circuit`: after a failure at 52.3 ms the slow climb held Δt at 0.07 to 0.1 ms, where attempts failed and halved for
about 6 ms; when full growth resumed, 0.089 → 0.134 ms took 17 iterations instead of 41 to 68. On `costheta` the steps kept near the
failed size are the expensive ones. Reverted on Christian's approval; plan in `todo/cancelled/`. `costheta`'s +12 % is accepted. Next
suspect: the stall guard ( 5 iterations, 0.2 dB ), which stopped most failed attempts after 6 to 18 of 100 iterations, some at −77 dB
against −80 dB; testable with `stall window` and `stall tolerance`, no source change.

## DR-217 closed

Checklist of the plan: step ratios and one deck per class of limits met. The fast phase is out of reach: the reproducer peaks at 77.86 K by
1 s, `tape_quench_usermat` stays at 0.03 to 0.06 ms with both rules and was stopped at 22 ms. Christian struck the row under the DR-42
exception with that gate surviving. Plan moved to `todo/closed/`.

**DR-221** ( watch, P3 ): `initialize_magnetic` does not clear `mThermalStalled`; only the coupled loop's `initialize_timestep` and
`reset_timestep` do, and only `iterate_coupled` sets it. Raised by Grok, call sites traced in `belfem.cpp` and the controller.

## Also this session

- The true-residual line search for the magnetic Newton iteration ( assessed 2026-12-14 ) is archived as cancelled, "not worth it now";
  the earlier Picard line search was retired for the same reason and the relaxation sequence works.
- For the cohomology session: a setup-only cut probe on `pancake` with its probe binary ( `ddd0444f…` ), deck and mesh at `8058fa8`. Peak
  12.5 GB; a first attempt stopped at my 9 GB guard. Their reading: both terminal chains are closed loops of 36 air edges with ±1, the zero
  row of the pairing is the period cut. Files in `/tmp/belfem_pancake_probe/handoff/`.

## Files Updated

- `todo/closed/timestep_shrink_without_payoff.md` ( moved; §7.2, R6, checklist, Status )
- `todo/cancelled/timestep_growth_after_rejection.md`, `todo/cancelled/newton_true_residual_line_search.md` ( new )
- `todo/README.md`, `todo/debt_register.md` ( DR-217 out, DR-220, DR-221, freeze lens ), `todo/debt_register_closed.md` ( DR-217 struck ),
  `todo/code_findings_from_comment_sweep_3.md` ( path )
- `devlog/campaigns/release_1.0.md`
