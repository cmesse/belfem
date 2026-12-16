# Timestep Growth After a Rejected Attempt

**Date:** 2026-12-15
**Purpose:** Stop the cycle in which the controller grows the step back to, or above, a size that
just failed and fails again. After a rejected attempt the step grows by at most 1.1 per accepted
step until an accepted step passes the failed size.
**Module:** `src/fem/kernel` (`fn_FEM_timestep_control.hpp`, `cl_FEM_Controller.{hpp,cpp}`)
**AIs involved:** Claude (plan), Codex gpt-6.3-astra/high and Grok grok-4.7/high (plan jury, round 1)
**Status:** CANCELLED 2026-12-15 — implemented, gated and reverted. The A/B ( §7 ) showed the rule halves rejections on costheta but saves no work there and costs +39 % iterations on tapestack_circuit; Christian approved dropping it. The patch is kept in `tmp/ai_exchange/review_timestep_growth_after_rejection_final.diff` until the sweep; nothing was committed

> **Scope guards:**
> - Only the growth of the requested step. The halving after a rejection, the hold of three steps,
>   the growth threshold (half of `max iterations`), the 2× caps and `divide_timestep` are unchanged.
> - No new input key. No change to the relaxation (R7 of `todo/closed/timestep_shrink_without_payoff.md`).
> - A run without a rejected attempt takes exactly the same steps as now.

---

## 1. Current Behaviour and How It Fails

After a rejection, `reset_timestep` sets the wish to half the failed step
(`cl_FEM_Controller.cpp:2405`) and holds growth for `mGrowthHoldSteps = 3` accepted steps
(`:2496`, `cl_FEM_Controller.hpp:278`). Then `grow_timestep` multiplies the wish by the BDF growth
limit g (1.5 up to order 2, 1.4, 1.2, 1.1 at orders 3, 4, 5) after every step that took fewer than
half of `max iterations` (`fn_FEM_timestep_control.hpp:39-66`). The failed size is forgotten.
`src/fem/doc/timestepping_strategy.md:92-94` already describes the resulting cycle.

costheta (BDF1, `max iterations : 100`), devel f1838ed, `/tmp/belfem_relab/runs/costheta.dev/run.log`.
Rejected size over the previous rejected size, in order:
0.741, 1.103, 0.741, 1.103, 1.070, 1.091, 1.125, 0.727.

- Three rejections are the **first** growth after the halved retry (Δ_f/2 × 1.5, divided by the
  end-time split to 0.73–0.74 Δ_f).
- Five are the **second** growth, at 1.07–1.13 Δ_f.
- The critical size moves with the ramp: 486.96 ms is accepted and then rejected at the same size
  (steps 5 and 6); after the rejection at 310 ms, 448 ms is accepted five times. Δ_f is the size of
  one failed attempt, not a ceiling.

`timestep rejected` banners in the devel runs of the A/B (an attempt cut by the wall-clock cap is
not counted):

| Deck | BDF order | rejected | role in the gate |
|---|---|---|---|
| costheta | 1 | 9 | efficacy |
| undulator2d | 1 | 47 (30 above 0.75 of the previous rejected size, Codex) | efficacy |
| tapestack_circuit | 1 | 5 | efficacy |
| tapestack2d_racetrack | 5 | 17 | control |
| tape_with_contact_and_defect | 5 | 6 | control |
| gantry | 5 | 1 | control |

21 % of costheta's iterations go into rejected attempts, against 9 % in v0.9.5 (§7.2 of
`todo/closed/timestep_shrink_without_payoff.md`).

**Bottom line:** after a rejection the controller returns to the failed size in two growth steps.
On costheta both of them fail at times. The size of the last rejection is the only evidence the
controller has about the iteration, and the growth rule discards it.

## 2. Design

### 2.1 The rule

- `reset_timestep` stores Δ_f = `mDeltaTime`, the attempt just rejected, for every `ResetReason`
  (the `Circuit` path also prints "Time step not convergent", `:2312`). A newer rejection
  overwrites it, **except** on the floor branch, where the retry is not shorter
  (`:2409`): there Δ_f stays as it was.
- `adjust_timestep`, first: an accepted step `mDeltaTime ≥ ( 1 − gTimestepGridSlack )·Δ_f` clears
  Δ_f (NaN).
- `grow_timestep`, only on its growth path (not under hold, not under a thermal stall, not at
  2N ≥ N_max): the factor is min( g, `gTimestepGrowthAfterRejection` = 1.1 ) while Δ_f is set,
  g otherwise. The caps (Δt_max, twice the step taken) follow unchanged.

From the retry Δ_f/2 the wish reaches Δ_f after ⌈ln 2 / ln 1.1⌉ = 8 growth steps instead of 2.
On costheta all eight regrowth rejections lie on that path.

Properties:
- No rejection → Δ_f never set → the same steps as now. Checked bit for bit on `disk_ramp`
  (grows without rejection) and `dipole`.
- At BDF5, g = 1.1 already: no change there. tapestack2d_racetrack, tape_with_contact_and_defect,
  gantry and tape_quench_usermat are regression controls, not evidence for the rule.
- The rule lowers a growth factor and adds no shrink; its candidate C satisfies w ≤ C ≤ g·w before
  the existing caps. The DR-217 collapse (a shrink after accepted steps) cannot come back through it.
- After an accepted step passes Δ_f, the next growth uses g again. The success disproves the
  memory; the jump is the same as today's growth after any accepted step.
- The checkpoint does not store Δ_f, as it does not store the hold; a warm restart starts without it.

Hairer et al. 1993, §II.4 (after Eq. 4.13) advise no growth right after a rejection (facmax = 1);
the hold of three steps does that. The factor 1.1 is the BDF5 limit already in the code; using it
after a rejection is a design choice without a literature source and is recorded as such.

### 2.2 Not proposed

- Knee at 0.75 Δ_f (first draft): leaves the three first-regrowth rejections on costheta unchanged.
- No growth after an iteration jump: preceded 9 of 85 rejections; changes runs without rejection.
- Decay of Δ_f with time (O2).

### 2.3 Expected effect, not shown

Codex's in-memory replay of the moving-threshold test (`tests/fem/test_TimestepControl.cpp:297-337`)
with the knee at 0.75 gave 30 % fewer rejections at orders 1–3, ±2 % accepted steps, no change at
BDF5. Steps kept near the critical size can cost more iterations per simulated second than halved
ones (costheta: 284 ms took 45 iterations, 147 ms took 8). The gate decides.

## 3. Steps

- [x] **R1** `fn_FEM_timestep_control.hpp`: `constexpr real gTimestepGrowthAfterRejection = 1.1`;
  `grow_timestep` takes `const bool aAfterRejection` and applies min( g, 1.1 ) on its growth path.
- [x] **R2** `cl_FEM_Controller.hpp/.cpp`: `real mDeltaTimeRejected = BELFEM_QUIET_NAN`; set in
  `reset_timestep` before the floor test, kept on the floor branch; cleared at the top of
  `adjust_timestep`; passed to `grow_timestep` as `! std::isnan( mDeltaTimeRejected )`. State is
  set on every rank (both functions run on every rank; `mDeltaTime` is rank-consistent).
- [x] **R3** `tests/fem/test_TimestepControl.cpp`:
  - `false` reproduces every existing case;
  - `true`: 1.1 at orders 1–4, 1.1 at order 5, unchanged under hold and at 2N ≥ N_max, caps unchanged;
  - lifecycle, with a small driver that mirrors `reset_timestep`/`adjust_timestep`: set, overwrite
    by a newer rejection, kept on a floor retry, cleared by an accepted step at Δ_f within the
    slack, not cleared by a step shortened by the grid below Δ_f;
  - the moving-threshold replay counts rejections with and without the rule; the test asserts fewer
    at order 1 and equal at order 5.
- [x] **R4** Docs: `src/fem/doc/timestepping_strategy.md:72-94` (table row and the cycle paragraph),
  `doc/input_file_reference.md` (`max iterations` row and the internal-constant list at :370-376),
  the growth note in `doc/input_schema.yaml:593`. Codex language sweep on the `.md` lines.
- [x] **R5** Code jury (same slug).
- [x] **R6** Gate in `/tmp/belfem_growth`, after the reference runs end. Baseline: the unpatched
  devel f1838ed binary from `/tmp/belfem_relab/dev`, same release decks, same horizons:
  - `make check-fast` in release/Blaze and debug/Armadillo;
  - bit for bit: `disk_ramp`, `dipole`;
  - efficacy (BDF1): costheta, undulator2d, tapestack_circuit to the A/B end times;
  - controls (BDF5): tapestack2d_racetrack, tape_with_contact_and_defect, gantry;
  - compare up to the common simulated time: rejected attempts, magnetic + thermal iterations
    including rejected work, voltages at the saved times (first row excluded) against the
    reference runs where one exists;
  - pass: fewer total iterations on costheta and undulator2d; no deck more than 2 % more
    iterations; voltage error against the reference not larger than the baseline's by more than
    0.5 % rms.

- [x] **R7** Reverted: code, tests and docs back to HEAD `8d8d621`.

## 4. Open Questions

- **O1** RESOLVED 2026-12-15 → slow growth from the retry, factor 1.1 (Christian).
- **O2** Decay of Δ_f with time. Deferred until a run shows harmful persistence; clearing on
  passing Δ_f retires it after at most eight growth steps.
- **O3** RESOLVED in the plan: a floor retry keeps the older Δ_f (Grok).

## 5. Records

- Exchange: `tmp/ai_exchange/review_timestep_growth_after_rejection.md` (pre-registration, Codex,
  Grok, reconciliation).
- A/B v0.9.5 vs devel: §7.2 of `todo/closed/timestep_shrink_without_payoff.md`.

## 6. Side finding for the register

- `Controller::initialize_magnetic` never clears `mThermalStalled` ( it is cleared in `initialize_timestep` and `reset_timestep` ). Dormant: the flag is set only in `solve_coupled`. A stall latch on the segregated path would hold growth for the rest of the run. Raised by Grok in the code round, 2026-12-15; to be filed in `todo/debt_register.md` at the close.

## 7. Result of the gate ( 2026-12-15 )

Patched f1838ed against the unpatched devel binary, release decks, compared up to the simulated
time both runs reached; iterations include the work of rejected attempts. Runs at the 9000 s cap
are compared up to the shorter one's end.

| Deck | BDF | Common t | Rejected, devel → rule | Iterations, devel → rule |
|---|---|---|---|---|
| costheta | 1 | 12 s ( both done ) | 9 → 5 | 758 → 754 ( −0.5 % ); in rejected attempts 161 → 95 |
| undulator2d | 1 | 540 s | 47 → 27 | 9493 → 9722 ( +2.4 % ) |
| tapestack_circuit | 1 | 115.7 ms | 5 → 19 | 5354 → 7429 ( **+38.8 %** ) |
| tapestack2d_racetrack | 5 | 9.88 ms | 13 → 13 | 6303 → 6303 |
| tape_with_contact_and_defect | 5 | 310 ms | 6 → 6 | 1384 → 1375 ( −0.7 % ) |
| gantry | 5 | 14 s | 1 → 1 | 1279 → 1276 ( −0.2 % ) |
| disk_ramp, dipole | – | 2 s ( done ) | 0 → 0 | equal; `iv_results.csv` byte-identical |

Pass criteria of R6 failed: costheta not cheaper, undulator2d and tapestack_circuit more than 2 %
dearer. `make check-fast` and the voltage comparison were not run; the iteration result decides.

**Why it fails.** The rule assumes steps just below the failed size converge and larger ones do
not. tapestack_circuit contradicts it: after a rejection at 52.3 ms the slow climb held the step at
0.07–0.1 ms, where attempts failed and halved repeatedly for about 6 ms of simulated time; when
full growth resumed, the step jumped from 0.089 ms ( 41–68 iterations ) to 0.134 ms ( 17 ). On
costheta the steps kept near the failed size are the expensive ones ( 26–51 iterations at
218–327 ms ), which eats what the avoided rejections save. The failed size also moves: one costheta
rejection came at the size accepted one step earlier.

**Noise.** Iteration counts are not reproducible between two runs of the same binary: on the BDF5
decks, where the rule cannot act, gantry took 24 vs 27 iterations at an identical step,
tape_with_contact 8 vs 9, racetrack 41 vs 9 plus a rejection. A repeated devel run of gantry took 2.1 %
more by 7 s. costheta, in contrast, repeated bit for bit ( 758 iterations, the same steps ), so its result is
exact. Differences of a few percent on the other decks are noise; the +39 % on tapestack_circuit is not.

**What remains.** Most rejected attempts on costheta and tapestack_circuit ended on a flat
residual, stopped by the stall guard ( 5 iterations, 0.2 dB ) after 6–18 of 100 iterations, some at
−77 dB against −80 dB. That is the next suspect, to be tested with the deck keys `stall window` and
`stall tolerance` and no source change.

