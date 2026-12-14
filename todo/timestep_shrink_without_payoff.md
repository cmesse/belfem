# The Timestep Shrinks Although Shrinking Saves No Iterations

**Date:** 2026-12-13
**Purpose:** Keep the timestep of a hard but healthy transient at a useful size. The step control
cuts Δt until the iteration count meets `target iterations`; where the count barely depends on Δt it
cuts without end. The plan stops a cut that has not paid. A smoother relaxation rule was tried with it
and is not ready; it is kept here as an open item.
**Module:** `src/fem/kernel` (`cl_FEM_Controller.{hpp,cpp}`), `tests/fem`, documents
**AIs involved:** Claude (investigation, plan); Codex gpt-6.3-astra / high and Grok grok-4.7 / high (plan jury, round 1)
**Status:** HIGH PRIORITY (DR-217, P1). PLAN, audited once (both auditors: revise), rule revised twice (§6.1); the second version collapsed on the reproducer at 296.6 ms, the third reached 300 ms but fails the same pattern in the replay (D3). R1 as written in §6.1 is therefore not proposed for approval; the rule of Messe et al. 2023 (§6.4) is being run. Not approved. No source modified. The prototypes live in a sandbox.

> **Scope guards:**
> - No change of the convergence test, of the cut after a rejected attempt, of the guards (stall,
>   watchdog, divergence), of the accept test of the line search, or of the legacy step rule.
> - No new `input.conf` key.
> - The missing field-angle term of the HTS tangent is a separate, larger item (O4).
> - No error estimator for the time integration. BELFEM has none today, and this plan does not
>   claim one (O3).

---

## 1. Current Behaviour and How It Fails

Reproducer: `examples/tape_with_contact_and_defect` from its 280 ms checkpoint. `target iterations`
is 6, `max iterations` 30, BDF5. Above 110 A the defect pushes current into the stabilizer.

| Failure | Mechanism | Evidence |
|---|---|---|
| Δt falls from 0.83 ms to 0.0065 ms by 286.1 ms; at that step the rest of the run is some 110 000 steps | `Controller::adjust_timestep` sizes Δt from e = N / N_target of this and the previous step (PID). It never asks whether the last cut lowered N | `cl_FEM_Controller.cpp`, `adjust_timestep`, the `mCtrlErr0` block |
| ω is halved after a Newton step that did its job | the adaptation tail compares `mEpsilon` with `mEpsilon0`, the result of the previous trip, measured with the previous matrix. The accept test of the line search uses the pre-update residual of the current assembly | `iterate_coupled`: `tLogEpsilonRef` against the tail `if( mEpsilon < mEpsilon0 )` |
| A residual 6 % higher costs half of ω, one 4 % higher costs nothing | Messe et al. 2023, Eq. 14, has a smooth growth branch and a fixed factor 0.5 as its other branch; the 5 % band moves the jump, it does not remove it | same tail, `tOmega *= mAlpha` |

**The numbers for the first row.** Fit N ∝ Δt^p over the accepted steps of the hard phase:

| Run | Δt range (ms) | p |
|---|---|---|
| shipped | 0.008 to 0.53 | 0.07 |
| `target iterations : 12` | 0.05 to 1.03 | 0.23 |
| smooth relaxation | 0.007 to 0.64 | 0.13 |
| smooth relaxation, field angle of Jc frozen per step | 0.07 to 0.21 | 0.11 |
| constant Jc | 0.56 to 7.4 | 0.14 |

A controller that drives N to N_target settles at Δt* = Δt (N_target / N)^(1/p). With N = 11,
N_target = 6 and p = 0.1 that is a factor of about 400 (14 at p = 0.23, so the size is an
illustration, the direction is not). It is a fixed point of the rule, not a property
of the physics. The cost of the interval 284 to 286 ms, in iterations per simulated millisecond:

| Run | iterations per ms | Δt (ms) |
|---|---|---|
| shipped | 97 | 0.36 down to 0.015 |
| fixed Δt = 0.5 ms | 26 | 0.5 |
| `target iterations : 12` | 17 | 1.0 |
| smooth relaxation only | 28 | 0.29 to 0.48 |

The smooth relaxation alone then collapses as well: 144 iterations per ms between 286 and 288 ms, Δt
down to 0.007 ms. It lowers N, and leaves p small.

U_1 at 290 ms is 1.55124e-4 V with the fixed step and 1.55110e-4 V with target 12: 0.01 % apart
at two large step sequences. No small-step reference exists at that time, because the shipped rule does
not get there.

**Bottom line:** the collapse comes from a step rule that assumes a smaller step is a cheaper step.
In this regime it is not. The relaxation rule raises N above the target and so starts the fall.

## 2. Architecture: Stop a Cut That Has Not Paid

Keep the PID on the iteration count. Add one veto: while the count stays above target, remember the
step and the count at which shrinking began, and hold Δt once a cumulative cut has not lowered the
count in proportion. The rule needs no new signal. It blocks shrinking only; a growing φ of the PID passes as today.

Rejected alternatives:

- **Raise `target iterations` in the deck.** It works here (the table above) and is the advice for a user
  today. As a fix it moves the same fixed point to another N.
- **Minimize N / Δt directly.** With p < 1 the cheapest step is always a larger one, so the rule
  would climb until an attempt is rejected, and nothing in BELFEM bounds the time error on the way.
- **The textbook step length** (Nocedal & Wright, Eq. 3.58) as relaxation rule. Run in the sandbox: near
  the residual floor it drove ω to 0.01 and Δt to 0.03 ms.

Literature: step sizes should change by small amounts and continually, and step-ratio bounds matter for
multistep methods (Arévalo & Söderlind 2017, J. Comput. Math., doi:10.4208/jcm.1611-m2015-0404,
Section 3 and 4). Gustafsson & Söderlind 1997 (SIAM J. Sci. Comput. 18(1):23-40,
doi:10.1137/S1064827595287109) treats the coordination of the nonlinear solver with the step control.
**It was not opened**; it has to be read before the thresholds of §6.1 are called literature-based.

## 3. Gap Table

| # | State | Needed for | Handled today? | Class | Citation / rationale |
|---|---|---|---|---|---|
| G1 | Δt and N at the start of a shrinking episode | R1 | no | (c) | new members, accepted steps only |
| G2 | The last three iteration counts | R1 | partly (`mCtrlErr0..2`, reset to 1 on a cut) | (c) | the count scatters (12, 12, 16, 22); means of three, of ln Δt and ln N over the same steps, so that a count is never paired with a step it does not belong to |
| G3 | Reset on a rejected attempt | R1 | `reset_timestep` resets `mCtrlErr*` | (c) | the window is emptied, the record stays: a cleared record would grant one more free cut after the halving |
| G4 | Steps trimmed to the save grid | R1 | `mDeltaTimeTemporary` overrides φ afterwards | (c) | `mDeltaTimeTemporary` is set at entry exactly when the step just solved was trimmed; such a step enters neither record nor window. The veto acts on φ before the BDF growth clamp, in the PID branch only |
| G5 | Warm restart | R1 | `mCtrlErr*` start at 1 | (a) | the record starts empty, so each restart may cost one more unpaid cut of 20 % or more; accepted and documented |
| ~~G6~~ | Residual of the committed state at the previous head, and the ω used since | R2 | `tEpsilonHead` is local | (c) | valid only if the previous trip ran a Newton body; with R2 out of the delivery, not needed |
| ~~G7~~ | Segregated loops and the thermal relaxation | R2 | same tail in `iterate_magnetic`, `iterate_thermal`, thermal part of `iterate_coupled` | (b) | O5; R1 sits in `adjust_timestep` and serves all loops |

### 3.1 Cross-cutting findings

- `adjust_timestep` must return the same φ on every rank. N and Δt are the same on every rank today;
  R1 uses nothing else.
- The hold can be a ratchet: a rejected attempt halves Δt, and at a steady count above target nothing grows
  it again. (After a sharp drop of the count the proportional term does, today and with R1.) O1 asks
  whether the hold should allow a return.
- Shrinking has been an unintended guard of the time error in hard phases. R1 removes part of it
  (O3).

## 4. Ordered Steps

- [x] **R0** Prototype in the sandbox: R1 alone, and R1 with R2, from the 280 ms checkpoint. Result in
      §4.0.
- [ ] **R1** (after: R0) The veto in `adjust_timestep`, as a free function with no controller state in its
      signature other than the record and the window, so that it can be tested alone (§6.1). Counts are
      floored at 1, as in the PID.
- [ ] ~~**R2** Smooth relaxation of the coupled magnetic Newton (§6.2).~~ Not part of this plan's
      delivery: it fails on a residual that stops falling (§4.0, D1). Goes on as O5.
- [ ] **R3** Unit tests. Must fail against the shipped rule: a count that does not depend on Δt; N ∝ Δt^0.1;
      the repeating counts 7, 7, 6, 6 at target 6; a slow rise from 7 to 20. Must hold before and after: N ∝ Δt
      reaches its target; counts below target; one outlier; a trimmed step; a rejected attempt; the legacy
      rule untouched.
- [ ] **R4** Documents: `src/fem/doc/timestepping_strategy.md` §3,
      `src/fem/kernel/doc/nonlinear_controller_theory.md` §5, the note of `target iterations` in
      `doc/input_schema.yaml` and `doc/input_file_reference.md`; `doc/literature_references.md` for any new
      source. Then the language sweep.
- [ ] **R5** A/B, shipped binary against the new one (§7).

### 4.0 Result of the prototype (2026-12-13)

Forty minutes each, from the 280 ms checkpoint, one thread. The veto was the first
version of §6.1 (median of the counts, record closed at target), which the audit refuted afterwards.

| Run | Reached | Δt (ms) | Rejected | iterations per ms, 284-286 / 286-288 / 288-290 |
|---|---|---|---|---|
| R1 alone | 290.4 ms | 0.53, from 288 ms on 0.36 | 0 | 22 / 28 / 35 |
| R1 with R2 | 288.1 ms | 0.64 down to 0.09 | 2 | 19 / 54 / - |
| shipped, for comparison | 286.2 ms | 0.36 down to 0.0065 | 0 | 97 / - / - |

U_1 at 290 ms is 1.55110e-4 V with R1, against 1.55124e-4 V (fixed 0.5 ms) and 1.55110e-4 V (target
12).

- **The second cut to 0.36 ms** at 288 ms came from the reopening test: counts 13, 14, 20, median 14, record
  N_r = 9, and 14 > 13.5. The record was taken when the phase was still cheap. The cut was 33 %; one step
  can cost up to half, and nothing gives it back (O1).
- **D2 (HIGH, first version).** In the longer run two steps in a row took 22 iterations (295.4 and 295.7 ms). The
  median opened the record at 22, the count went back to 12 by itself, and the rule counted that as a
  saving: Δt fell from 0.36 to 0.07 ms at 297.2 ms. Hence the three samples in §6.1.
- **The second version** (paired means, reopening on the mean) reached 290.3 ms in 40 minutes at 0.35 ms, no
  rejection, 31 / 38 / 44 iterations per ms. U_1 at 290 ms is 1.55089e-4 V.
- **D3 (HIGH, second and third version).** Three steps in a row at 22 iterations (295.9 to 296.6 ms) and a return to 12
  took the second version from 0.35 to 0.063 ms. The third version reopens on three such steps as well
  (replay: 0.13 of the start). Its run from 290 ms reached 300 ms at 0.22 ms with no rejection, but the
  longest burst it met was 18, 19, 17, just below its threshold. A count that falls by itself after a cut
  looks the same as a cut that paid, so a longer window only moves the fault to a longer burst. Taking each
  paid cut as the new record is worse when bursts repeat (4e-4).
- **D1 (HIGH, R2 only).** Where the residual stops falling near -60 dB, ω runs a closed cycle between 0.72 and
  1.0: the residual rises by 1.7 dB, ω falls to 0.72, the residual falls by 1.7 dB, the factor is the inverse
  one and ω is back at 1. The step ends at the iteration limit. A factor that is symmetric in ln r has no
  memory and undoes its own damping. The shipped rule does not show this cycle, because a halving takes
  several steps to earn back.

## 5. Open Design Questions (not silently decided)

- **O1** May Δt grow back while N stays above target? (i) no, as today; (ii) yes, by at most 10 % per
  step after five held steps, never above the Δt at which the episode began. (i) loses Δt for good
  at each reopening, see §4.0. Proposal: (i) now, because (ii) climbs back towards rejected steps and was not
  tried.
- **O2** Reopening at 1.5 N_r lets a slowly rising count cut a few times (7 to 20 at p = 0.1: Δt ends at 0.31 of its
  start, against 1e-5 shipped). Lower thresholds were not better in the replay. Proposal: keep 1.5.
- **O3** Is an iteration-based control without an error estimate acceptable for hard phases? The plan
  keeps the present state and says so in the document. An estimator is a separate item.
- **O4** The field-angle term of the HTS tangent. With the angle frozen Newton takes 6 iterations at every
  step, and larger steps are then rejected. It lowers N; the fits above do not show that it raises p.
- **O5** The relaxation rule. The tail compares with the wrong residual (§1), and the jump at the edge of
  the noise band is real; both stay for now. A smooth rule needs a memory: growth slower than decay, or
  a ceiling at the ω where the residual last rose. It would replace both branches of Messe et al. 2023,
  Eq. 14, for the coupled magnetic Newton, so it is Christian's decision. Not decided.
- **O6** The step after a save point is not limited. `adjust_timestep` clamps φ (1.2 at active order 4 and above, for
  zero stability) and then puts back the Δt from before the trim. Logged ratios between the two steps: 3 to 155 at
  save points from 250 ms on. The iteration counts after those steps are mostly those of the steps before the trim
  (one 22 after a ratio of 10.8), so it does not explain the stall. The effect on the time error is not measured.
  Not part of R1; filed as DR-216.

## 6. Design

### 6.1 Veto (R1)

Let a = ln Δt and b = ln max( N, 1 ) of the accepted, untrimmed step just taken, (x_r, y_r) the record, and x, y
the means of a and b over the last one to three steps after the record, y_min the smallest b of three.

```
no record, or a >= x_r                          record = ( a, b ), window empty, use phi
otherwise append ( a, b ) to the window; with fewer than two samples use phi
three samples and y_min > y_r + ln 1.5          the problem got harder: record = ( x, y_min ), window empty,
                                                use phi
x_r - a > ln 1.25  and  y_r - y < 0.5 ( x_r - x )
                                                the cut has not paid: phi = max( phi, 1 )
otherwise                                       use phi
```

The record survives a step at or below target. Closing it there was the fault of the first version: counts
7, 7, 6, 6 took Δt to 1 % in 200 steps.

Replay with the shipped PID, target 6, 200 steps, final Δt over initial Δt / mean of the last 20 counts:

| Count | shipped | first version | this version |
|---|---|---|---|
| 12 at every Δt | 1e-18 / 12 | 0.48 / 12 | 0.59 / 12 |
| 7, 7, 6, 6 repeating | 0.01 / 6.5 | 0.01 / 6.5 | 0.78 / 6.5 |
| 11 Δt^0.1 | 0.005 / 6 | 0.53 / 10 | 0.63 / 11 |
| 12 Δt^0.5 | 0.28 / 6 | 0.55 / 9 | 0.65 / 10 |
| 11 Δt | 0.58 / 6 | 0.58 / 6 | 0.58 / 6 |
| 7, then 20 Δt | 0.32 / 6 | 0.32 / 6 | 0.31 / 6 |
| one count of 7, then 11 Δt | 0.57 / 6 | 0.72 / 8 | 0.76 / 8 |
| 12, with two steps at 22 now and then | 1e-20 / 13 | 0.14 / 13 | 0.59 / 13 |
| the counts logged on the reproducer | 1e-19 / 12 | 0.10 / 12 | 0.50 / 12 |
| 12 Δt^0.2 with outliers | 0.015 / 6.5 | 0.06 / 8.4 | 0.08 / 8.4 |

A count that ignores Δt, with up to 30 % scatter, 400 random sequences of 300 steps: smallest Δt 1e-48 shipped, 2e-6
first version, 0.05 this version.

The row "one count of 7" is a hold where a cut would still pay. It costs nothing while attempts are accepted: N / Δt
is the same within 5 %. It leaves the count closer to the iteration limit.

The constants 1.25, 0.5 and 1.5 are choices, checked by the replay and one deck, not derived from a
source. 0.5 asks for a saving of at least the square root of the cut.

### 6.2 Smooth relaxation (R2, tried, not delivered)

With r = ε_head(k+1) / ε_head(k), the ratio of two residuals of committed states:

```
omega <- clamp( omega * exp( -1/2 asinh( 2 ln r ) ), omega_min, omega_max )
```

The factor is 1 at r = 1 and behaves like 1/r next to it. It is 1.76 at r = 1/2, 0.57 at r = 2 and 0.33
at r = 10. There is no jump and no noise band. It fails by D1.

### 6.3 No shrinking on the count (candidate)

phi = max( phi, 1 ) in the PID branch. A count above target stops growth but does not shrink Δt; a rejected attempt
still halves it. The cost per simulated time is N / Δt, proportional to Δt^(p-1) for N proportional to Δt^p, so a cut
lowers the cost only for p > 1. Measured here: p = 0.07 to 0.23.

What it gives up: for p near 1 the count stays above target (11 Δt stays at 11, 20 Δt at 20 in the replay), closer to
the iteration limit, so more attempts may be rejected; and Δt no longer falls in hard phases, which
also guarded the time error (O3). It needs no record and no thresholds. To be shown: the reproducer past
300 ms, a deck with p near 1, and the accuracy gate of §7.

### 6.4 What the literature does (2026-12-13)

| Source (opened) | After an accepted step with many iterations | After a failed attempt | Growth |
|---|---|---|---|
| Messe et al. 2023, §4 | Δt kept | Δt / 2 | × 1.5 if fewer than half of the allowed iterations |
| Dular et al. 2020 (authors' preprint), HTS, h and a | Δt kept | Δt / 2 | × 2 if fewer than a quarter (limit 60 for h) |
| CVODE, Mathematical Considerations | no rule on the count; an error test sets Δt | Δt / 4 | error test |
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

Candidate from this, replacing §6.3: keep Δt above half of `max iterations`, grow below it, halve on a failed attempt. It
also gives Δt a way back after a halving (O1). Runs on the reproducer are under way, with and without the growth limit of the BDF order. Open: what `target iterations` means then.

### 6.5 How the rule changed (archive of the older history and this repository)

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

## 7. Definition-of-Done Checklist

- [x] R0 shows Δt staying above 0.1 ms to 290 ms on the reproducer, with no new rejections (R1 alone).
- [ ] The unit tests of §4 R3 pass; the first group fails against the shipped rule.
- [ ] `make check` passes on both build trees (run by Christian or on his word).
- [ ] A/B on decks with `target iterations` 6, 20 and 50, among them one that converges well today:
      accepted steps, rejected attempts, iterations per simulated time, and the U(t) curve. A healthy
      deck must keep its step sequence, because the veto must not fire there.
- [ ] Time error on the reproducer, at 285 and 290 ms: fixed steps of 0.2 and 0.1 ms agree within 0.5 % in U_1
      and 1 mK in T_max, and the new rule agrees with the 0.1 ms run within 1 % and 5 mK. U_1 is a
      first-order backward difference over the last step, so each value is reported with that step.
- [ ] The run passes 300 ms.

## 8. Audit Trail

- Exchange thread: `tmp/ai_exchange/review_timestep_payoff.md`. Codex: the median pairs a count with the wrong
  step; counts around the target defeat the rule; the accuracy gate had no number. Grok: prose and formula
  of the hold differ; where the veto sits against the save-grid restore and the BDF clamp; the reopening is
  not tested. All confirmed against source or by replay and taken in.
- Earlier plans on collapsing steps: `todo/cancelled/timestep_collapse_mitigation_design.md`,
  `todo/cancelled/timestep_collapse_residual_floor_plan.md`. Those collapses came from guards that cut
  steps and from a penalty that scales with Δt. Here no attempt of the shipped rule was rejected between
  284 and 286 ms; the fall comes from accepted steps.
