# The Timestep Shrinks Although Shrinking Saves No Iterations

**Date:** 2026-12-13
**Purpose:** Bring back the step rule of Messe et al. 2023, §4. The present controller cuts Δt until the iteration count
meets `target iterations`; where the count barely depends on Δt, a healthy run slows down until it does not finish.
**Module:** `src/fem/kernel` (`cl_FEM_Controller.{hpp,cpp}`), `tests/fem`, documents
**AIs involved:** Claude Opus 5.5 (investigation, plan); plan jury round 1: Codex gpt-6.3-astra / high, Grok grok-4.7 / high;
round 2: the same two at xhigh and Claude Fable 5.2 (blind entry first); mathematics: a second Claude session (Lean, Maxima)
**Status:** CLOSED 2026-12-15 — DR-217 struck under the DR-42 exception ( Christian ). R1 to R6 done: the rule in `89877c4`, the A/B against
v0.9.5 in §7.2. Surviving gate: a deck that reaches a fast phase ( §7 ). Carried: R7 ( relaxation, own plan ), DR-220 ( time-error control ).

> **Scope guards:**
> - No change of the convergence test, of the halving after a failed attempt, of the guards (stall, watchdog,
>   divergence) or of the line search.
> - No new `input.conf` key.
> - The step up to and after a save point (DR-216) is part of this change: with R1 alone it can give an unstable BDF5
>   sequence (§6.1).
> - The relaxation ramp (§4, R7) and the field-angle term of the HTS tangent (O4) are separate changes with their own gates.
> - No error estimator for the time integration. BELFEM has none; this plan does not claim one (O3).

---

## 1. Current Behaviour and How It Fails

Reproducer: `examples/tape_with_contact_and_defect` from a 280 ms checkpoint, one thread. `target iterations` 6,
`max iterations` 30, BDF5.

| Failure | Mechanism | Evidence |
|---|---|---|
| Δt falls from 0.83 ms to 0.0065 ms at 286 ms of 1 s, with no rejected attempt | `Controller::adjust_timestep` sizes Δt after an accepted step from e = N / N_target (PID). While N stays above target it keeps shrinking Δt, also when that does not lower N | run log; a model of the rule gives 46 of 49 steps within 1 % (Fable) |
| N does not fall with Δt | most of N is the relaxation ramp. The factor is halved to 0.25 after the first Newton solve in 47 of 50 steps and grows back by some 20 % per solve | run log and source (§6.2) |
| The last step before a save point is cut to the rest, the next one returns to full size: ratios up to 155 in logs | the kept Δt is put back after the growth limit | `adjust_timestep`, `mDeltaTimeTemporary` (DR-216) |
| A step longer than the save interval skips save points and can pass the end time | the save grid takes the last point in reach | same |
| On BDF5 a growing Δt is not zero-stable | the growth limit is 1.2 at order 4 and above; the largest stable steady ratio is 1.281 at order 4 and 1.127 at order 5 | computed twice, independently (§6.1) |

The fall ends where N equals the target: at 0.0065 ms and 6 iterations, 128 times below the start, at some 920 iterations
per simulated millisecond. A fixed step of 0.5 ms needs 28. If N cannot reach the target at all, the steps of the
present rule add up to a bounded time however many are taken (proved in Lean for the rule with its clamps; the lower
limit of Δt is not in the model).

Fit N ∝ Δt^p over the hard phase: p = 0.07 (shipped), 0.23 (target 12), 0.14 (constant Jc).

**Bottom line:** the rule regulates a quantity that has a floor. With the target near that floor the step pays for it.

## 2. Architecture: the Published Rule

Messe et al. 2023, §4: halve Δt after a failed attempt; grow it when a step took fewer than half of the allowed
iterations; otherwise keep it. An accepted step never shrinks Δt. BELFEM adds its growth limit by BDF order and
the hold of two steps after a failure; both stay.

The rule was in the controller from 2025-12-04 to 2025-12-09 and was replaced without a recorded reason (§6.4). Later
comments and documents cite the paper for the target rule, which it does not contain.

Rejected alternatives:

- **A veto on cuts that do not pay.** Three versions failed (§6.5). No rule on the history of Δt and N can tell a cut
  that paid from a count that fell by itself: for each there is a second model with counts that ignore Δt and the same
  history (proved in Lean).
- **Raise `target iterations` in the deck.** Advice for a user today (12 on this deck, run to 293 ms). As a fix it moves
  the fixed point to another N.
- **Never shrink, keep the target for growth.** Run in the sandbox: one failure at 291.7 ms halved Δt, and with
  N of 22 above the target of 6 it never grew back.

## 3. Gap Table

| # | State | Needed for | Handled today? | Class | Rationale |
|---|---|---|---|---|---|
| G1 | The allowed iterations of the deck | R1 | `mMaxNumIterations`, doubled for retries at the minimum step and restored in `finalize` | (a) | `finalize` restores the deck value before it calls `adjust_timestep`; keep that order, else the threshold is up to 4 times too large for one step |
| G2 | Wish and step taken are two numbers | R2b | one number and a temporary; only the step is in the checkpoint | (c) | R2b |
| G3 | Three accepted steps without growth after a failure | R1 | a gate on `mIteration0` plus a hold of two, inside the non-legacy branches | (c) | one counter, see R2b |
| G4 | Warm restart | R1 | `mCtrlErr*` start at 1 | (c) | the count history goes; hold, wish and BDF history stay. Test a restart inside the hold |
| G5 | All ranks take the same φ | R1 | N and limits yes; `order_active()` is cached per rank at the first assembled element | (c) | `order_pending()` follows from the history, which every rank shifts |
| G6 | Thermal state | R1 | the thermal count only lowers `mCouplingFactor`; keep that block | open | O2 |

## 4. Ordered Steps

- [x] **R0** Prototype from the 280 ms checkpoint, with and without the growth limit (§4.0).
- [x] **R1** The rule of §2 in `adjust_timestep`, as a free function of N, k_max and the active order, so that it can be
      tested alone. The PID, its gains and history, and the legacy square-root switch go: nothing would use them.
- [x] **R2** Growth limit 1.1 at active order 5; 1.2 at order 4, 1.4 at 3 and 1.5 below stay. R1 multiplies by the full
      limit, so R1 must not land without it.
- [x] **R2b** Steps that fit the save grid (§6.1), computed at the start of every attempt in `initialize_timestep` and `initialize_magnetic`. Closes
      DR-216. In detail:
      - The wish w is a member of its own. `mDeltaTime` stays the step taken; `adjust_timestep` and `reset_timestep` write w only.
      - d is the way to the next save point or to the end time, whichever comes first. The next save point is the first one more
        than 1e-6 intervals ahead; the division count is ceil( d / c - 1e-6 ). The last step of a division is computed as grid minus
        time; the time is never assigned, because the segregated loop compares two clocks with 1e-12 s.
      - The floor logic of `reset_timestep` tests w. After a failure w = max( s/2, min( Δt_min, s ) ); a floor retry is counted when the next s is not shorter than
        the failed one.
      - `save()` loses the term Δt_min in its tolerance; else a short step before a save point is stored as well.
      - The hold becomes a counter of three accepted steps, armed by a failure. It replaces the `mIteration0` gate, which takes an accepted step
        with N = 0 for a failure.
      - The order comes from `order_pending()`, not `order_active()`, which is stale on a rank without elements.
      - Checkpoint: w gets a field; a file without it reads `delta_time`. The limit of 2 uses the last step in the stored BDF history. The hold is not stored.
      - With `adapt timestep : false` the step is not divided, as today.
      - `save every` must be positive: `BELFEM_ERROR` at setup.
- [x] **R3** `target iterations`: O1.
- [x] **R4** Unit tests of the function: 2 N below, equal to and above k_max, odd k_max; each order; hold; limits; an accepted
      step with N = 0, kept apart from a failure. Replay tests of wish and grid: first step 6, largest 11, save interval 12, N = 6, BDF5
      (R1 with the trim of today: 11, 1, 11, 1) must give equal steps; restart 1 before a save point with w = 10 must give one doubling and then growth by g ( after the code jury; before: 1, 2, 4, 4, 5, 5, 10 ); 100 intervals
      of 0.02 in 100 steps; no ratio above 2; every save point and the end time are met; way shorter
      than the wish; s below the minimum step. Tests of the controller: failure, hold, restart inside the hold, return from the minimum
      step, the same Δt on two ranks. Reference values: the rows of the Lean table that do not involve a trim; they predate R2b.
- [x] **R5** Documents: `src/fem/doc/timestepping_strategy.md` §2 and §3, `src/fem/kernel/doc/nonlinear_controller_theory.md` §5,
      `src/fem/kernel/doc/bdf_timestepping_theory.md` §5, `doc/input_file_reference.md`, `doc/input_schema.yaml`, decks and READMEs
      under `examples/` that set the key, CHANGELOG. The wrong citation of Messe et al. 2023 goes. Language sweep.
- [x] **R2c** Fixes of the code jury, approved by Christian on 2026-12-14: the wish is at most twice the step just taken; g follows the order of the
      next step; a failure never raises the wish; the limit of the wish at a restart holds with adaptive steps only; the last thermal substep takes the rest of the way to the magnetic time; a step that does not advance the time is an error.
- [x] **R6** A/B against the shipped rule (§7). Met 2026-12-15 (§7.2); the accuracy of `tapestack_circuit` at its 0.5 ms limit is DR-220.
- [ ] **R7** (carried: separate plan and review, not started)  The relaxation ramp, §6.2. A model predicts 7 iterations per step
      instead of 10 at 0.2 ms. It does not replace R1: 7 is above the target of 6.

### 4.0 Result of the prototypes

`tape_with_contact_and_defect` from the 280 ms checkpoint ( BDF5, nonlinear tolerance 1e-7 ). N counts solves.

| Run | Reached (ms) | Δt (ms) | Failed attempts | U_1 at 290 ms against fixed 0.1 ms |
|---|---|---|---|---|
| shipped | 286.2, stopped | 0.83 down to 0.0065 | 0 | not reached |
| release 0.9.3 | 285.2, stopped | identical to shipped in Δt and N for the 11 steps compared | 0 | not reached |
| R1 without R2 | 301, stopped | 1.44, after the failure 0.72 | 1 | +0.036 % |
| R1 with R2 | 302, stopped | 0.83 to 1.11 | 0 to 300 ms, then 1 | +0.058 % |
| R1, R2, R2b ( the rule of §6.1 ) | 360, stopped | 0.48 to 1.11 | 3 ( 2 of them after 300 ms ) | +0.075 % |
| fixed 0.2 ms / 0.5 ms | 290 / 295.5 | | | -0.011 % / +0.032 % |

R1 with R2 takes 360 solves from 280 to 300 ms, 18 per simulated millisecond. The failure came on the first full step after
a trimmed one ( 0.028 to 1.108 ms ); whether the jump caused it is not shown. From 284.7 ms on N is 21 or 22 of 30, and some 15 of
these solves are the relaxation factor climbing from 0.08 back to 1 (R7). So the size of 1.1 ms is set by that
defect: **R7 will move the step, and has to repeat the accuracy gates.** The failure with R2b
shows the same: the attempt with 1.094 ms spent its 30 iterations at -66 dB ( -70 needed ) after ω had reached 1, the residual had risen by 5 dB
and ω had been halved three times. The run without R2b passed the same stretch with 1.108 ms and 22 iterations; the first 20 iterations of the
two are alike within about 3 dB. At this step size success or failure of an attempt is close to chance. At 300 ms the peak temperature is only 0.19 K above the bath.

Against fixed 0.2 ms steps from 300 ms on, the complete rule agrees in U_1 to 0.02 % at 310 and 320 ms and to 0.01 % at 330 and 340 ms.
Largest ratio of successive steps: 1.25.

`costheta` ( Picard only, BDF1, 100 allowed, target 20 by default, no save grid; whole run of 12 s ), the deck where a large step does fail:

| Rule | Accepted | Failed | Iterations, accepted + failed |
|---|---|---|---|
| shipped | 54 | 5 | 618 + 62 = 680 |
| R1 | 54 | 12 | 603 + 172 = 775, 14 % more |
| R1, R2, R2b | 53 | 11 | 625 + 234 = 859, 26 % more |

`disk_ramp` ( bulk disk, BDF2, isothermal, constant Jc ) with the tolerance tightened to 1e-11:

| Rule | Δt (ms) | Failed | Iterations per 100 ms |
|---|---|---|---|
| shipped | 1.0, for a while 0.1; N of about 5 | 0 | 425 ( to 820 ms, stopped at 880 ) |
| R1 | 20, the maximum, N of 10 to 16 | 0 | 57.5 ( whole run ) |

At 0.4 s both agree to 0.02 % rms in B, 0.09 % rms in J and 0.06 % in the loss. At the shipped tolerance of 1e-7 this deck cannot
compare anything: the shipped rule does not reproduce its own J ( DR-218 ), and both rules run at 20 ms. With R2b the run gives the
same loss to 0.02 % and J to 0.006 % rms, 1149 against 1150 solves, and the largest ratio falls from 16.8 to 2.6. The complete rule: whole run in 110
steps and 1146 solves, no failure, largest ratio 2.000. `disk_pulse` at 1e-11: both rules at the
maximum of 5 ms, same loss to 320 ms.

`tapestack2d_racetrack` ( target 50, maximum 100, tolerance 1e-7 ), fields not compared:

| Rule | Accepted | Failed | Solves | Reached (ms) | Largest ratio |
|---|---|---|---|---|---|
| shipped | 428 | 22 | 14994 | 19.93 | 82 |
| R1 | 373 | 46 | 13269 | 20.0 | 332 |
| R1, R2, R2b | 350 | 30 | 12655 | 17.0, running | 2.0 |

Work per time: N ∝ Δt^p with p between 0.2 and 0.5 in all Newton runs, from the trimmed steps, so shrinking raises the cost there.

## 5. Open Design Questions (not silently decided)

- **O1** What becomes of `target iterations`? (i) accepted, without effect, with a notice when a deck sets it; (ii) the
  count below which Δt grows, default k_max / 2; (iii) refused at start, as the schema does with `expk`, which was parsed and never used.
  17 of 21 example decks set the key. Proposal: (i) for one release, then (iii). With (ii) a deck that sets 6, as eight examples do,
  keeps the fault of the third rejected alternative. **Decided by Christian, 2026-12-14: (i) for one release, then (iii); the example decks drop
  the key now.**
- **O2** May Δt grow after a step that was accepted although the thermal problem had stalled or spent its iterations? The code
  allows such a step. Proposal: no growth after it. In the segregated loop the thermal step is Δt over the coupling factor, so halving that
  factor can more than double the thermal step: existing behaviour, to be tested, not changed here.
- **O3** The present rule also limited the time error in hard phases, by accident and without a measure. R1 gives that up;
  `maximum timestep` remains, and nothing else. Proposal: accept it, state it in the documents, show the size on the reproducer (§7), and
  keep an error estimate as a separate item.
- **O6** Decks that set no limit get k_max = 100 and a target of 20 today. Under R1 their Δt grows until N reaches 50. That means
  larger steps than today in easy phases, more iterations per step and a larger time error. Proposal: accept, with `maximum timestep`
  as the user's handle; the A/B must show the size on one such deck.
- **O7** On a deck with a sharp limit R1 pays for the failures: 14 and 26 % more iterations on `costheta` in two runs. Proposal: accept; the shipped rule
  costs 4 to 8 times too much on the other side.
- **O5** 2 `min iterations` ≥ k_max stops all growth. Stated in the reference; not refused, since a deck with few iterations can be
  meant so.
- **O4** The field-angle term of the HTS tangent. In a thin shell it needs the unknowns of the neighbouring volumes
  (derived, not tested). Separate.

## 6. Design

### 6.1 The rule

```
attempt s failed              w = max( s / 2, min( Δt_min, s ) ), no growth for three accepted steps
accepted, 2 N < k_max         w = min( g w, Δt_max, 2 s ),  g = 1.5, 1.4, 1.2, 1.1 at order ≤ 2, 3, 4, 5 of the next step
accepted, otherwise           w = min( w, 2 s )
start of every attempt        c = min( w, Δt_max, 2 × last accepted step );  s = d / ceil( d / c )
                              d = way to the next save point or the end time
```

Since s ≤ c, two successive accepted steps never have a ratio above 2, also after a restart close to a save point. The order limit g bounds the wish; s follows it
in whole divisions. A step can no longer be longer than the save interval: on `tape_with_contact_and_defect` and `tapestack3d` that halves the
largest possible step.

**Why w is tied to s.** Without the term 2 s a step far below the wish is followed by a row of doublings. That happens when a run ended shortly
behind a save point and is extended. At BDF5, 100 ns behind a save point of 20 ms, a disturbance then grows by 2e13; over 400 random starts the worst
figure was 1e15 at BDF5 and 3e9 at BDF4. With the term the worst figures are 61 and 27. The price is paid only there: about 120 short steps
instead of 17 from 100 ns to 20 ms at BDF5.

**Why a failure never raises w.** With w = max( s/2, Δt_min ) a failed step below the minimum sets w back to the minimum. A failure before every accepted step
then doubles the step 15 times in a row ( replay by the Cohomologies session ); with the form above at most three ratios above g follow each other.

The order is the larger one of the two equations. s can fall below the minimum step while w does not; it is not clamped then, or the grid would be missed.

**Why the save grid belongs here.** With the trim of today, first step 6, largest 11, save interval 12 and N = 6 give
11, 1, 11, 1, … under R1; at BDF5 a disturbance grows by 26 % per save interval ( Codex; own replay: 7.7e5 over 50 intervals ). Divided
evenly the steps are 6, 6, 6. Replay of 400 decks per order, half of them with failed
attempts, half started off the grid: largest ratio 2.000 at every order, worst amplification 4, 11, 30 and 64 at orders 2 to 5. For the steps of 11
and 1 alone the period map gives 1.262 per interval; the replay figure contains the start-up as well.

Largest steady growth ratio with zero stability: 2.414, 1.618, 1.281, 1.127 for BDF2 to BDF5 (Maxima, and an own
recomputation from the interpolating polynomial). At order 5 and 1.2 the parasitic root
is 1.1997, a factor of 38 in 20 steps ( 203 from the worst start in the maximum norm ), in the limit without diffusion. Any
sequence of steps with ratios in (0, g] is stable for y' = 0 at g = 2.4, 1.5, 1.2 and 1.1 for BDF2 to BDF5 ( Lyapunov certificates checked in
integers over the whole range; not audited; without the start-up of the order ). So reductions of any size are harmless. At BDF2 this covers the ratio of 2
at a save point as well; at order 3 the rule was checked exactly
afterwards; at order 4 the worst pattern found decays by 0.92 to 0.93 per step, without a proof; at order 5 only a search exists ( largest
amplification 5.4, then decay ). Stability at orders 4 and 5 needs both limits, g and 2; neither 1.2 nor 1.1 may be raised. `nonlinear_controller_theory.md` §5 says that the present limit keeps the ratios inside the
zero-stability bounds; at order 5 it does not. `bdf_timestepping_theory.md` gives the bounds for arbitrary sequences and
needs the steady ones beside them. Whether this has harmed a run is not known.

Search of the step patterns the final rule can repeat on a deck ( Cohomologies session, 2026-12-14, Gripenberg pruning to depth 200,
floating-point matrices, exact rule states ): orders 2 to 5, every sample deck searched to the end decays at least like 0.99 per step;
largest growth per step of a repeatable pattern 0.333, 0.426, 0.561, 0.709. Exact follow-up ( all closed walks up to length 10 of the rule's state graph on about 50 decks
per order, period maps in rationals, Schur-Cohn ): all 571, 292 and 118 patterns at orders 3, 4 and 5 contract. Some are slower than the constant
step: 0.4593 per step at order 3 ( constant 0.4264 ), 0.5725 at order 4 ( constant 0.5609 ), each from a doubled step followed by a drop. Not
covered: longer walks, mixtures of patterns ( joint spectral radius ), 28 skipped decks, the ramp, an off-grid start, the end time.
Exact certificate of the float search ( rational norm matrix, Sylvester test ): every deck the float search finished is certified at orders
2, 3 and 4 ( 75, 75 and 69 decks ), mixtures of patterns included: every product of BDF matrices along any run of the frozen rule
decays at least like 0.99^n. Two deliberately wrong rules are refused. Order 5 is not certified. Not covered: decks over 20000 states,
the order ramp, an off-grid start or restart, the end time, y' = λ y, and whether the C++ implements the rule. Not searched: 21 of 99 decks at order 5 ( more than 20000
states, among them every deck without a save grid ), 3 undecided at the path limit. Not covered: the order ramp, a start or restart off
the grid, the end time, y' = λ y. Evidence, not a certificate.

**Restart** (Lean `FrozenRule.lean`, `half_cand_le_step_after_accept`, audited, campaign commit 459e474). On a save grid without end time, from
any restart, also one whose dumped step is longer than the way to the next save point, every proposal after the first accepted step, failed ones
included, is at least half its candidate; only the opening proposal and failures before it can fall below. Replay: 120 000 runs, 5.2 M
restart proposals, none below after the first accepted step. Recovery after a first step d takes at least 1 + log_g( c*/4d ) steps, 56 at
g = 1.1 for d = 2^-10 of the save interval (`rule_restart.py`), as designed: one doubling, then growth by g. A dump on a save point of the
same grid is harmless; a short first step needs an off-grid dump ( an end time off the grid, then a later end; or a new or finer save grid
on restart ), and loading does not check the new grid against the dump. Not covered: the end time, the C++.

**No stall** (Lean, not audited, for an earlier rule without the term 2 s; not proved for the present one, where an accepted short step lowers w). Let D be a step size such that no attempt at or below D fails, whatever its count. Then the
wish never falls below m = min( w_0, D/2 ), a save interval P takes at most ceil( P/m ) accepted steps, and any end time is reached after a
bounded number of attempts. Conditions: Δt_min ≤ D/2, and none of the other stops of the controller fires first ( eight failures of the linear solver in a
row, the limit of retries at the minimum step ). With a sharp limit one attempt in 11.3, 7.8, 6.1 and 5.7 fails for g = 1.1, 1.2, 1.4 and 1.5.
That such a D exists for a given problem is not proved; the runs test it.

What to expect of the rule, for N = max( N_min, c Δt^p ):

- Without a save grid and g^p ≤ 2, that is p below 1.7 at g = 1.5 and 3.8 at g = 1.2: no failure after the first accepted step. With a grid s can
  double where the division count falls from 2 to 1, so a failure is possible there.
- If attempts fail with a chance that does not depend on Δt, the rule can shrink without end once more than one attempt in 11.3 fails at BDF5 ( one in 5.7 to
  7.8 below ). The failures of the reproducer near 1.1 ms are of this kind in part (§4.0), one more reason for R7.
- A sharp limit on Δt: it cycles between growth and failure, the share of failures as above. A failed attempt can cost up to k_max solves, so
  decks with k_max = 100 pay most. The cost stays bounded.
- N_min at or above k_max / 2: Δt never grows, and every failure halves it for good. A deck with a small `max iterations`
  can get there; the document must say so.

### 6.2 Why the count does not fall (for R7, not changed here)

After a Newton solve `SolverData::solve_from_residual` recomputes the residual at the updated unknowns with the matrix
assembled before the update. For a power law with exponent n and no mass that gives (1 - ω/n) times the old residual, against
(1 - ω) at the new state (Maxima); measured on the reproducer: 1 - 0.18 ω. So the value the controller reads is close to the residual
before the solve, although the comment at that place says that the recomputation avoids this. The relaxation test after the first
Newton solve therefore judges the last Picard solve and halves Newton's factor. The doubling of the factor needs the
residual to halve twice; a damped exact Newton step gives 1 - ω, so it cannot qualify at ω ≤ 0.5. Candidate test for R7,
with the residual at the new state: accept the solve if the ratio is at most 1 - ω/2 (proved for a power law without mass, from above the
solution; not for mass, vectors, temperature or Jc( B, angle )), and not near the residual floor.

The retry after a divergence starts with the deck's ω. `reset_timestep` keeps the reduced factor when the residual is above 0 dB, but the
driver loop calls `initialize_timestep` or `initialize_magnetic` before the next attempt, and both set ω back to `mOmega0` (read, not run;
F13 of `code_findings_from_comment_sweep_3.md`). R7 decides one of two: carry the factor into the retry, or delete the branch that keeps it.
Carrying a small ω into a retry makes the climb back to 1 longer, so it has to be measured, not assumed.

### 6.3 What the literature does (2026-12-13)

| Source (opened) | After an accepted step with many iterations | After a failed attempt | Growth |
|---|---|---|---|
| Messe et al. 2023, §4 | Δt kept | Δt / 2 | × 1.5 if fewer than half of the allowed iterations |
| Dular et al. 2020 (authors' preprint), HTS, h and a | Δt kept | Δt / 2 | × 2 if fewer than a quarter (limit 60 for h) |
| CVODE, Mathematical Considerations | no rule on the count; an error test sets Δt | Δt / 4 if the solver fails with a current Jacobian | error test |
| Stokke, Kumar, Radu 2026 (arXiv 2601.16640), Alg. 4 | Δt kept | Δt / 2, from an estimator | × 2 if fewer than 5 or 10 |
| Olm, Badia, Martin 2017 (arXiv 1707.09783), §5.2, HTS | Δt × κ / N, shrinks for N above κ = 5 | not stated there | same formula |
| Gupta et al. 2019 (arXiv 1905.12978), §4.1.3 | × 0.75 above 8 iterations, kept from 4 to 8 | not read | × 1.1 below 4 |
| Hassane Maina & Ackerer 2017, Eq. 19 | three zones, constants by the user | not read | idem |

Two HTS sources and BELFEM's own paper never shrink Δt on the count of an accepted step. The shipped controller does,
and `adjust_timestep` and `nonlinear_controller_theory.md` §5 cite Messe et al. 2023, Section 4 for it: that citation
does not hold. No source opened describes the endless shrinking seen here. Duarte et al. (arXiv 1604.00355), §4, report
an iteration count that hardly depends on Δt, with the tolerance changed at the same time.
Söderlind 1998 (CWI Quarterly 11(1), §5) gives the reason: larger steps that converge more slowly are acceptable as long as
the total work per unit time falls. For fixed-point iteration the convergence rate is proportional to Δt; for modified Newton a
rate that worsens without a change of Δt points to the Jacobian, whose remedy is a new Jacobian, not a smaller
step. BELFEM's tangent lacks the field-angle term (O4), so this may apply here; not shown.
Not opened: Valli et al. 2002, Gustafsson & Söderlind 1997, D'Haese et al. 2007, the Abaqus manual.

### 6.4 How the rule changed (archive of the older history and this repository)

| Commit, date, author | Rule after an accepted step | Reason on record |
|---|---|---|
| snapshot d5e432e5, 2023-10-22 | driver `hphirun` runs at a fixed Δt; the paper's rule is not in the archive | - |
| df6a1042, 2024-11-21, Giard | `src/lbl/axi.cpp`: × 1.5 below half of the allowed iterations, / 2 on failure: the paper's rule | none |
| 257042d8, 2024-12-08, Messe | new `Controller`: ( ε₀/ε · N₀/N )^0.25, both against the previous step; a constant count does not shrink Δt | none |
| 18685f8f, 2025-12-04, Giard | the paper's rule, marked `#HACK` | none |
| 865a222a, 2025-12-09, Giard | ( N_target / N )^0.25, target a fixed number; error factor computed, then set to 1 | none; message "Modifying the adapting time stepping" |
| b8e6de59, 2026-06-26, Messe ( probably AI-assisted; the file does not say ) | ( N_target / N )^0.5, clamp 0.5 to 1.5 | `todo/closed/timestep_controller_cleanup.md`: removes the dead error factor, takes the target rule for the rule of Messe et al. 2023, § 4 |
| 1d6ef305, 2026-08-09, Messe ( AI-assisted ) | PID on N / N_target | damp the response to the quantized count |

Since 865a222a a constant count above target shrinks Δt without end.

### 6.5 The veto that failed (first version of this plan)

Hold Δt once a cumulative cut has not lowered N in proportion to a record of Δt and N. Version 1 (median of three counts):
counts 7, 7, 6, 6 at target 6 take Δt to 1 % in the replay; on the reproducer two steps at 22 iterations took it from 0.36 to
0.07 ms at 297 ms. Version 2 (paired means): three such steps took it from 0.35 to 0.063 ms. Version 3 (three counts in a
row above the record): reached 300 ms at 0.22 ms, fails the burst of three in the replay. A smooth relaxation rule, ω
multiplied by exp( -asinh( 2 ln r ) / 2 ), was run with it: where the residual stops falling, ω runs a closed cycle
between 0.72 and 1 and the step ends at the iteration limit.

## 7. Definition-of-Done Checklist

- [x] Reproducer from 280 ms with R1, R2 and R2b: passes 300 ms; at most 28 solves per simulated millisecond, the cost of fixed 0.5 ms steps, failed
      attempts included; U_1 at 290 ms within 0.5 % of fixed 0.1 ms.
- [~] Reproducer through the fast phase ( not reachable, 2026-12-15: the reproducer peaks at 77.86 K by 1 s, `tape_quench_usermat`
      stays at 0.03 to 0.06 ms with both rules; survives as the gate of the struck DR-217 ): the time at which the peak temperature passes 80 K and U_1 at equal times within 1 % of fixed
      0.2 ms. If the deck does not get there in a reasonable time, say so and take `tape_quench_usermat`.
- [x] One deck of each class of limits ( 2026-12-15, §7.1 and §7.2; `tape_quench_usermat` stopped at 22 ms, see above ). Same end time, failures counted and reported:
      30 / 6 `disk_ramp` at 1e-11, B, J and loss within 1 % rms, not more iterations than shipped;
      100 / 20 `costheta` and `tape_quench_usermat`, at most 30 % more iterations (set after the prototype, which took 26 %), voltage or field within 1 %;
      60 / 6 `rutherford` or `corc_twolayer`, the same limits;
      100 / 50 `tapestack2d_racetrack`, the same limits; if the shipped rule does not reproduce itself within 1 % the deck is
      inconclusive and is repeated at a tighter tolerance.
- [x] ( 2026-12-15: largest 2.0 on every example deck, §7.2; save points: the DR-216 run ) No ratio of successive steps above 2 in any of these logs, from full-precision values; every save point and the end time met once.
- [x] DR-216: the same deck with a short and a long save interval against small fixed steps at a common time.
- [x] Work is compared in calls of the linear solver, with failed attempts and line-search trials; N counts bodies only.
- [x] A segregated run: the sequences of magnetic and thermal steps are reported.
- [x] The unit tests of R4 pass; the first group fails against the shipped rule. 387 tests of `test_fem` pass in debug with Armadillo, 385 of 385 that
      run in release with Blaze before the last two were added. Each mutant of the new functions makes a test fail.
- [x] `make check` passes on both build trees (run by Christian or on his word). Sandbox, 2026-12-14, 17 of 17 each.
- [x] Both input documents say what `target iterations` does; no document cites Messe et al. 2023 for a target count.

### 7.1 Results with the code of the checkout ( sandbox build, 2026-12-14 )

| Run | Result |
|---|---|
| reproducer | 300 ms with one failed attempt, 364 solves, 18 per simulated ms; U_1 at 290 ms +0.07 % against fixed 0.1 ms |
| `disk_ramp`, 1e-11 | 107 steps, 1150 solves, no failure; loss within 0.01 %, J 1.2e-4 rms against the prototype; largest ratio 2.000 |
| `costheta` | 53 accepted, 9 failed, 705 solves, 4 % more than shipped; B within 0.75 % rms; ends at 12 s |
| `rutherford`, coarse mesh | 160 steps and 411 solves, shipped 163 and 417; same voltage; shipped has a ratio of 12.8 and ends at 15.1 s of 15 |
| DR-216, `disk_ramp` with `save every` 7 and 210 ms | against fixed 2 ms at 0.21 and 0.42 s: B 4.0e-4, J 1.9e-3 rms; loss within 0.3 % |
| segregated, reproducer deck, factor 4 | magnetic 5 ms, after three failures 2.5 and 1.25 ms; the factor falls from 4 to 1 as before, then both steps are equal |
| segregated, factor 14 | magnetic 5, then 10 ms; every last thermal substep meets the magnetic time |
| `disk_ramp` at BDF5, stopped at 100.0001 ms, extended | no failure; growth by 1.1 per step back to 20 ms |
| `disk_ramp` on 1 and 2 ranks | same 30 steps; B and J agree to 3e-7 rms |
| `tapestack2d_racetrack` at 4.4 ms | 74 accepted, 4 failed, 2780 solves; shipped 89, 3 and 3161, 12 % fewer; largest ratio 1.63 |
| `tape_quench_usermat` at 1.67 ms | 130 solves, shipped 123; the rule without the grid at 22 ms: 708 solves, shipped 853. Stopped there: both rules stay near 0.03 to 0.06 ms, and 300 ms are out of reach |

Finished: the reproducer to 1000 ms ( 317 accepted, 7 failed, 5753 solves ) and `tapestack2d_racetrack` to 20 ms ( 392 accepted, 29 failed,
14582 solves against 15248 for a build with the shipped rule; voltage within 0.6 % rms ).

### 7.2 R6: v0.9.5 against devel `f1838ed` on all example decks ( sandbox `/tmp/belfem_relab`, 2026-12-15 )

Both binaries ran the 0.9.5 decks ( devel ignores `target iterations` with a notice; the devel decks switch edge coating on in two decks,
which changes the physics ), as pairs started together, 2.5 h cap per run, compared up to the time both reached. Work = magnetic plus
thermal iterations, failed attempts included. Voltage at common save points, first row excluded: it differs on purpose, the release
writes no inductive part there.

| Deck | Work, devel against release | Failed, rel → dev | Voltage | Reading |
|---|---|---|---|---|
| `tape_with_contact_and_defect` | −74 % | 1 → 4 | 0.26 % rms | release collapses at 282 ms, devel at 310 ms after the same wall time |
| `tapestack_circuit` | −50 % | 7 → 1 | 18 % rms | release 61 ms, devel 116 ms; accuracy open |
| `gantry` | −24 % | 0 → 1 | 2 to 11 % on the ramp | release 11.4 s, devel 14 s; accuracy open |
| `corc_garber_effect`, `undulator2d`, `tapestack2d_racetrack`, `racetrack_usermat` | −5 to −9 % | similar; `undulator2d` 31 → 48 | 0.1 %, 1 to 17 %, 0.7 %, − | `undulator2d` accuracy open |
| `corc_periodic_bc`, `disk_pulse`, `tapestack2d_layered`, `tape_quench_usermat`, `tapestack3d` | −2 to +2 % | equal | ≤ 0.25 %; `tapestack2d_layered` 1 % rms, 2.7 % max | |
| `corc_twolayer`, `dipole`, `disk_ramp`, `helix`, `rlc_circuit`, `tapestack3d_quench`, `pancake` | equal | equal | ≤ 0.2 % | |
| `costheta` | **+12 %** | 5 → 9 | < 0.5 % | fails the 10 % limit |
| `rutherford` | − | − | − | both fail at setup ( `clean_spfa` assertion ) |

Largest ratio of successive steps: up to 276 in the release, 2.0 in devel. `tapestack2d_layered` runs at the maximum step in both
versions, so its 2.7 % is not a step-size effect. Reference runs ( step 4 to 10 times below devel's median, tolerance 100 times tighter,
devel binary ) for `gantry`, `undulator2d`, `tapestack_circuit` and `tapestack2d_layered`: running, `runs/*.ref`.

Voltage against the reference at its save points ( first row excluded; error per channel over the channel's largest |U_ref| ):

| Deck | Up to | Release rms / max | Devel rms / max |
|---|---|---|---|
| `gantry` | 11 s | 5.20 / 34.6 % | 5.11 / 20.3 % |
| `tapestack2d_layered` | 15 s | 2.47 / 31.6 % | 2.53 / 32.4 % |
| `tapestack_circuit` | 61.5 ms | 9.8 / 25.7 % | **14.9 / 40.3 %** |
| `undulator2d` | 410 s | 4.27 / 77.5 % | 2.30 / 22.7 % |

`tapestack_circuit` writes every step, so the reference ( adaptive, 0.018 to 0.1 ms, smooth: at most 3.3 % between samples ) is
interpolated onto each run's times. Devel runs at the deck's `maximum timestep` of 0.5 ms throughout; the release falls to 0.08 ms
after 50 ms, where devel's error is 21 % rms against the release's 10 %. Neither controller estimates a truncation error, so the step is
set by convergence cost alone; the release's smaller steps came from its failures, not from the accuracy. Neither version is within
1 % on this deck.
Test chosen by Christian ( 2026-12-15 ): devel on `/tmp` copies of the deck with `maximum timestep` 0.1 and 0.25 ms, to 62 ms
( `runs/tapestack_circuit.dev_m*` ); if the error falls below the release's at less work, the loss is the deck's step limit.

| `tapestack_circuit` to 61.5 ms | rms / max | rms after 50 ms | accepted / failed | iterations |
|---|---|---|---|---|
| release, 0.5 ms | 9.78 / 25.7 % | 10.2 % | 280 / 7 | 5254 |
| devel, 0.5 ms | 14.9 / 40.3 % | 20.5 % | 128 / 1 | 2643 |
| devel, 0.25 ms | 5.23 / 13.0 % | 7.96 % | 283 / 14 | 4385 |
| devel, 0.1 ms | 0.51 / 2.30 % | 0.31 % | 737 / 48 | 7577 |

At 0.25 ms devel is closer to the reference than the release with 17 % fewer iterations: the loss at 0.5 ms is the deck's step limit,
not the rule. The missing error control is filed as DR-220. **R6 met** on that reading: devel equal or better on `undulator2d`,
`gantry`, `tapestack2d_layered`, and on `tapestack_circuit` at an equal step budget.

**`costheta` ( Picard, ω = 1, `max iterations` 100 ).** The growth condition, fewer than half of `max iterations`, is 50 here, so
every step qualifies. After a failure at Δ the step holds at Δ/2, then grows by 1.5 and fails again below Δ: 487 ok then fail, 361 fail,
398, 295, 325, 348, 379, 427, 310 ms. The step before a failure took 22 to 34 iterations against 4 to 11 on the held steps, and the rule
does not read that. 21 % of the iterations go to failed attempts ( release 9 % ). Same cycle, cheaper, on `undulator2d` and
`tapestack2d_racetrack` ( `max iterations` 100 ). A design question for a separate plan; not R7, which is about ω.

**The cycle stays; costheta's +12 % is an accepted cost ( Christian, 2026-12-15 ).** Slower growth after a failure was implemented,
gated and reverted ( `cancelled/timestep_growth_after_rejection.md` ): costheta 9 → 5 failures at equal work, `tapestack_circuit`
+39 %. A repeated devel run of costheta took the same 758 iterations at the same steps, so the +12 % is real; `gantry` and the
other BDF5 decks are not reproducible to a few percent ( second run +2.1 % by 7 s ).
Next suspect for the failed attempts: the stall guard ( 5 iterations, 0.2 dB ), which stopped most of them after 6 to 18 of 100
iterations, some at −77 dB against −80 dB.

## 8. Audit Trail

- Code jury: `tmp/ai_exchange/review_timestep_code.md` (Codex gpt-6.3-astra, Grok grok-4.7, verification) and `review_timestep_code_fable.md`. Comments
  swept by Codex gpt-6.2-sol / high, documents by gpt-6.3-astra / high.

- Round 3, save grid: `tmp/ai_exchange/review_timestep_grid.md` (Codex, Grok) and `review_timestep_grid_fable.md`.
- Round 2, second version: `tmp/ai_exchange/review_timestep_rule.md` (Codex, Grok, verification) and `review_timestep_rule_fable.md`.
- Round 1 on the veto: `tmp/ai_exchange/review_timestep_payoff.md`. Both auditors asked for a revision; their counterexamples
  were reproduced and led to §6.5.
- Blind entry for round 2 and the trace of the halving: `tmp/ai_exchange/review_timestep_payoff_fable.md`.
- Mathematics (not audited): `tmp/cohomologies/doc/reports/report_17_timestep_mathematics.md`.
- Earlier plans on collapsing steps, with other causes (guards that cut steps, a penalty that scales with Δt):
  `todo/cancelled/timestep_collapse_mitigation_design.md`, `todo/cancelled/timestep_collapse_residual_floor_plan.md`.
