# Timestepping Strategy {#fem_timestepping_strategy}

**Date:** 2026-12-14
**Purpose:** How BELFEM chooses the timestep: time integration schemes, the step-size
rule, steps that fit the save grid, failure and floor policy, warm-start behavior, and the
literature behind the design.
**Module:** `src/fem` (`kernel/cl_FEM_Controller.{hpp,cpp}`, `iwg/cl_IWG_Timestep.{hpp,cpp}`)

Companion document: `src/fem/kernel/doc/nonlinear_controller_theory.md` covers the *inner*
loop (Picard/Newton hybrid, relaxation adaptation, stagnation guards, watchdogs). This
document covers the *outer* loop: how Δt grows, shrinks, is bounded, and is restored across
restarts.

---

## 1. Two Nested Controllers

Every timestep runs two feedback loops:

1. **Inner (per iteration):** the nonlinear solver adapts the relaxation ω after each
   iterate (Messe et al. 2023, Eq. 14) and switches between Picard and Newton
   (`cl_FEM_Controller.cpp`, the loop inside `solve_coupled`). Its outcome — the iteration count for an
   accepted step, or failure — is the *cost signal* for the outer loop.
2. **Outer (per step):** `adjust_timestep()` updates the requested Δt after an accepted step.
   `reset_timestep()` reduces it after a rejection. `next_timestep()` computes the actual step.
   This document describes the outer loop.

The inner loop treats small residual changes as noise: when an iterate stays within the
**neutral band** (`mOmegaNoiseBand`, 5% ≈ 0.2 dB) of its predecessor, the controller holds
ω and the divergence counter instead of decaying them. Without that band, "improvement" at
a residual noise floor is a coin flip, and the strict-decrease rule collapses ω
geometrically to its minimum, freezing the iteration. The stagnation band (`stall
tolerance`, default 0.2 dB) is set to the same noise scale so the Newton→Picard demotion can
fire on a flat residual.

## 2. Time Integration Schemes

The default and validated baseline is **BDF1** (implicit Euler; Messe et al. 2023,
Eq. 9). BDF2–BDF5 are available with variable-step coefficients and a startup ramp
(`cl_IWG_Timestep.cpp`, `compute_bdf_coefficients`): during the first steps of a BDF-p run,
the scheme uses the highest order supported by the populated history. A warm restart from a
memdump that carries the BDF state (written since 2026-08-15) resumes at the earned order. If the
`scheme` needs more history than the dump holds, the run starts at the highest order the stored states allow and climbs.
Since 2026-08-30 that state is mandatory: an older dump without it is refused by name rather
than re-anchoring the ramp from BDF1, because every dump the current writer produces carries it.

If successive steps grow by a constant factor, BDF2 to BDF5 lose zero stability at the ratios
in the second column (Hairer et al. 1993, §III.5, Exercise 2). The controller uses the BDF order
of the startup ramp for the next step to select the growth limit (`timestep_growth_limit`).

| order | steady ratio at which stability is lost | max growth per step |
|---|---|---|
| 1 | none | 1.5 |
| 2 | 2.414 | 1.5 |
| 3 | 1.618 | 1.4 |
| 4 | 1.280 | 1.2 |
| 5 | 1.127 | 1.1 |

Do not increase the growth limits for orders 4 and 5. At every order, a step is at most
twice the last accepted step (§3.2). Guidance: HTS flux-front transients have limited temporal
regularity, so orders above 2 rarely justify their tighter ratio bounds and higher
perturbation sensitivity. Prefer `bdf1` or `bdf2`; treat `bdf5` as experimental. BDF5 is
also only A(α)-stable (α ≈ 51.8°).

**BDF3, BDF4 and BDF5 lower their order at a jump.** A step is a jump if its length divided by the length of the previous step exceeds the limit in the second column. The order returns to that of the scheme over the following steps
(`bdf_order_after_jump` in `fn_FEM_timestep_control.hpp`). A new jump starts the sequence again.

| scheme | limit | orders of the jump and the steps after it | after more than a doubling |
|---|---|---|---|
| `bdf3` | 1.599 | 2, 2, 3 | 1, 2, 3 |
| `bdf4` | 1.249 | 2, 3, 3, 4 | 1, 2, 3, 4 |
| `bdf5` | 1.104 | 2, 3, 4, 4, 5 | 1, 2, 3, 4, 5 |

A step more than twice as long occurs after a corner of a source (§3.4), in thermal substeps, and at a restart with `adapt timestep : false`.
The rule changes the order, not the step size. With it, the three schemes are zero stable for every sequence of steps
(`bdf_timestepping_theory.md`, §5).

- With `bdf5`, the first steps of a run grow by 1.5, 1.4 and 1.2. These are jumps, so a run that grows freely reaches order 5 at step 8.
- Jumps also occur when fewer steps fit before the next save point, and when Δt recovers after a rejection.
  A deck with few steps per save interval may therefore run many steps below the order of the scheme.
- The magnetic and thermal equations apply the rule separately to their own steps. The log shows the order of the magnetic equation.
- The rule does not apply to the separate time integration of circuit elements.

## 3. Step-Size Control

### 3.1 The rule

The controller stores the requested Δt (`mDeltaTimeWish`) separately from the actual Δt
(`mDeltaTime`). It updates the requested Δt using the rule from Messe et al. 2023, Section 4.
The growth factor depends on the BDF order.

| event | requested Δt |
|---|---|
| accepted, 2 · iterations < `max iterations` | × growth limit (§2), at most `maximum timestep` and twice the step just taken |
| accepted, otherwise | unchanged, at most twice the step just taken |
| attempt rejected | half of the step that failed, at least `minimum timestep`; the failed step itself if that is shorter than `minimum timestep` |

**The controller never reduces Δt because of the iteration count of an accepted step.**
In HTS problems, changing Δt often has little effect on the iteration count. A controller that
tries to reach a target count can therefore keep reducing Δt. Each shorter step still costs
almost as much as the previous step.

After a rejection, the controller disables growth for the next three accepted steps.
It also disables growth for a step accepted with a stalled thermal residual.

Three consequences for a deck:

- If `min iterations` is at least half of `max iterations`, Δt never increases.
  A reduction after a rejection is then permanent.
- The controller warns if the estimated error of the time derivative exceeds `time error tolerance`, but does not reduce Δt
  because of it. A smaller `maximum timestep` or a higher order `scheme` usually reduces this error. It
  also depends on the solution and the excitation.
  Choose its value according to the time scale of the problem. Check the result by repeating the run with a smaller value.
- If convergence fails above a particular Δt, the controller may repeatedly increase Δt until a step fails.
  The next accepted steps use half the failed step size. These retries cost extra iterations.
  Δt then increases again.

### 3.2 Steps that fit the save grid

At the start of every attempt `divide_timestep` (`fn_FEM_timestep_control.hpp`) computes the step:

```
c = min( requested Δt, maximum timestep, 2 × last accepted step )
d = time remaining until the next save point or the end time, whichever comes first
s = d / ceil( d / c )
```

While the requested Δt remains constant, the steps to the next save point are equal.
Shortening only the last step before each save point would cause alternating long and short steps.
This can reduce stability at high BDF orders.

- A step is at most twice the previous step, even after a rejection or restart. After a very short step,
  Δt doubles once. Further growth follows the limits in §2. If a run stops shortly after a save point
  and resumes with BDF5, it may take many short steps to return to the previous step size.
- A step is never longer than `save every`.
- The step shown in the log can be shorter than both the requested Δt and `minimum timestep`.
- The last step ends at `simulation time`.

With `adapt timestep : false`, the controller skips this division. The properties above no longer apply.
The controller saves a frame only when a step ends at a scheduled save time.

### 3.3 Thermal substeps

In a segregated run, the thermal substep equals the magnetic step divided by the coupling factor.
The last thermal substep ends at the magnetic time. If a substep is too short for the clock to resolve accurately,
the thermal equation takes the rest of the magnetic step at once. After a step with few thermal iterations,
the controller halves the coupling factor if it is above 1. The thermal substep can then more than double.
The growth limits above do not apply to thermal substeps.

### 3.4 Corners of the sources

At a corner, a source changes its slope: at the start and the end of a `ramp`, and at the peaks of a `triangle`. A BDF formula that uses
states from both sides of a corner gives a wrong time derivative. The terminal voltage then swings for several steps, and the loss is wrong.
The controller knows the corners of all sources: the magnetic and thermal boundary conditions, and the sources of a circuit.

**Order.** A step after a corner uses no state from before it. The first step runs at order 1, the next at most at order 2, and so on.
This applies to both the magnetic and thermal equations, regardless of which source has the corner. It also applies with `adapt timestep : false`.
The order is the lowest allowed by the startup ramp, the jump rule (§2) and the corner.

**Step size**, with `resolve corners : true` (the default) and `adapt timestep : true`:

1. A step ends on the corner. A corner and a save point closer together than a millionth of the step (or of `save every`, if shorter) are treated as one point.
2. The next step is a tenth of the requested Δt, but not shorter than `minimum timestep`. It may be more than twice as long as the step before it.
3. Each following step is at most twice as long as the one before. The requested Δt does not change until the next doubling would reach it,
   or would reach `save every` if that is shorter.
4. If a short step needs half of the allowed iterations or more, or is accepted on a stalled thermal residual, its size becomes the requested Δt. After a rejection, the rules of §3.1 apply.

A corner costs about five extra steps. For a triangle wave, this is about 30 % more steps with ten steps per half period, and about 60 % more with five.
With `resolve corners : false`, the step that contains the corner keeps its order, and the voltage at its end is wrong.

**Limits.** Each corner has a tolerance of 1e-11 of its time or period for the rounding of the clock. With `adapt timestep : false`, the rounding can
exceed it after several hundred thousand steps; the order then drops one step late. Two corners slightly further apart than this tolerance cause a step
between them, which can be shorter than `minimum timestep`. After a warm restart between a corner and the full step, the step sizes and orders can differ from those in an uninterrupted run, and more steps are needed to reach the full step. No step uses a state from before the corner.

**Not detected:** jumps of the value (`square`, `sawtooth`, switches), `userdefined` functions, diodes, and steep sigmoids.
For these, use a small `maximum timestep`.

**Time error.** The estimate leaves out steps whose states lie on both sides of a corner. Their number is reported at the end of the run.

## 4. Failure Policy and the Timestep Floor

A rejected timestep is an **expected algorithmic failure**, not an error: it feeds the retry
policy (cut ×0.5, restore the savepoint, re-run) rather than aborting — see the error-tier
discussion in `doc/coding_philosophy.md`. Two terminal conditions bound the retries:

1. **Persistently singular systems:** a soft solver failure (e.g. MUMPS INFOG(1) = −10) cuts
   the timestep; eight consecutive such cuts abort (`mSolverFailCount`).
2. **The timestep floor:** a cut cannot reduce the requested Δt below `minimum timestep`.
   If the next attempt cannot use a shorter step, the controller **increases the iteration budgets**. Each floor retry
   doubles `max iterations` and `watchdog window` (both fields), up to
   `mFloorEscalationCap = 4` times the deck values, prints a warning box, and retries at the
   minimum. A slowly converging attempt gets the iterations it needs; the budgets return to
   the deck values with the next accepted step. The retry addresses the failure that occurred:
   `reset_timestep` receives the cut reason. When a cut caused by the magnetic stagnation guard
   finds Δt already at the minimum, the guard's Picard verdict is **suspended** for the rest of
   the floor regime. Newton escalation keeps its one chance per attempt, and Newton→Picard
   demotion is unaffected. The cut that first pins Δt at the minimum still applies the clamp, so
   the first attempt at the minimum runs with the guard armed; suspension starts with the first
   floor retry. Without suspension, a stall-cut attempt at the floor is replayed: the guard fires
   as soon as its window is full and flat, before the raised ceiling is consulted, and the next
   attempt's initializer restores the deck's relaxation, so the magnetic iteration block of every
   retry (twenty by default) reproduces one attempt to printed precision. With suspension, the
   attempt is bounded by the raised iteration budget and by the watchdog when its conditions
   hold: no new residual minimum for its window, the residual above 10× tolerance, and ω not
   rising. That is why the retry raises those budgets.
3. **The floor backstop:** escalation is not unbounded. After `floor retries` consecutive
   attempts at the minimum (default 20, `0` disables the backstop) the run stops with a
   diagnosis. The rationale is that a residual which responds to neither the timestep nor a
   4× iteration budget will not converge by repeating the attempt, and an unattended job
   would otherwise spend its entire allocation at the floor. Everything up to the last
   accepted step is already on disk, so this is a bounded loss.

A residual floor independent of Δt (solver noise floor, κ(A)·ε_mach, a model inconsistency)
is exactly the case that walks into the backstop: more iterations at a smaller step cannot
remove it. Diagnose it, then either fix the cause or accept it — see below.

The sanctioned way to *accept* a run whose residual sits at a known noise floor above the
relative tolerance is the **absolute tolerance** escape: `absolute tolerance` in the
`nonlinear` (magnetic) and `nonlinear thermal` sections terminates the loop on the absolute
residual ‖Ax−b‖. It is dimensional and disabled (0.0) by default. The magnetic `energy tolerance`
applies to this exit too. If a state on the floor cannot meet it, the test is waived with a warning.

To *measure* whether a floor is κ(A)·ε_mach, enable
`solver { compute conditioning : true ; }`. The timestep footer then shows each field's
spectral ratio, `|λ|max/|λ|min`, on its own row. You can also set the key per field in
`linear magnetic { }` / `linear thermal { }`; a per-field setting overrides the shorthand.

Since 2026-08-30 this key controls the **eigenvalue estimate only**. The MUMPS error-analysis
rows are a separate, independent diagnostic behind their own key:

```
solver
{
    compute conditioning : true ;    // |λ|max/|λ|min rows  — ARPACK, one extra solve/step/field
    mumps error analysis : true ;    // MUMPS ADD COND1/COND2 rows — ICNTL(11), no extra solve
}
```

The two report **different quantities and must not be compared**. `compute conditioning`
computes the matrix's spectral ratio alone. That ratio equals κ₂ only for a normal matrix;
the h-φ Jacobian is not normal, hence the label. `mumps error analysis` reports the
Arioli–Demmel–Duff COND1/COND2 pair: a componentwise 1-norm condition estimate for the solved
*system with its actual right-hand side*. On the same tapestack3d thermal operator, the
ratio was 2.96e7 while COND1 was in the 1e4–1e5 range. Both are correct; they answer
different questions.

Two separate things make the numbers differ. It is worth being precise about both: a gap of
several orders of magnitude can look like a bug until its causes are clear.

**They are different quantities.** COND1 is a componentwise estimate that includes the
right-hand side: it answers "how much forward error can this particular solve carry?" The
spectral ratio is a property of the matrix alone and ignores the right-hand side entirely; it
answers "how hard is this problem?" A favorable right-hand side on a badly scaled matrix can
give a small COND1 and a large ratio, and neither is wrong.

**Under Newton they are also computed from different matrices.** The eigenvalue path takes
the assembled system matrix, while a Newton body solves the tangent matrix — the same system
matrix plus the `dJdx` term. So the ratio measures the difficulty of the *problem*, and COND1
measures the conditioning of the *solve that actually ran*. This is by design, not a
discrepancy to reconcile: the ratio is the more useful of the two for deciding whether a
residual floor is conditioning-limited, precisely because it does not move when the tangent
does. Under Picard the two operators coincide.

With both keys on for a MUMPS field, the footer's closing block reads:

```
   │                    Time for eigenvalue analysis    :           412 ms │
   │                    |λ|max/|λ|min, Magnetic         :        1.43e8   │
   │                    MUMPS ADD COND1, Magnetic       :        2.10e4   │
   │                    |λ|max/|λ|min, Thermal          :        1.21e6   │
   │                    MUMPS ADD COND1, Thermal        :        3.40e3   │
   │                    Time error of rate, step / run  :   1.2 /   0.9 % │
   │                    Time for timestep iteration     :      0 min 23 s │
   ├───────────────────────────────────────────────────────────────────────┤
   │                    2026-08-30  21:41:07                               │
   └───────────────────────────────────────────────────────────────────────┘
```

Rows appear only for the diagnostics a field asked for. The time error is on by default (`time error tolerance`);
its row appears with the first estimate, and an undefined value is `n/a`. A `MUMPS ADD COND2` row joins its
COND1 when its term can contribute; it is omitted, not printed as `n/a`, when it cannot —
usually because no matrix row fell into its category, and also in the rare case where rows
did but omega2 is exactly zero.

Both diagnostics sample **once per timestep, at the first iterate**. For the ADD pair, the
controller arms MUMPS's error analysis for that single solve and disarms it immediately.
Before 2026-08-10, leaving it armed ran the analysis for every solve of every iteration,
even though only one value per step was read. The first iterate is also the better sample because it
is assembled at the converged previous step. This lets the series be read as a trend. Nothing in the
iteration scheme consumes either number, which is why one sample per step suffices.

The eigen estimate costs one extra solve per timestep per field, timed in the footer. Once
the ratio exceeds about `tolerance / ε_mach`, it cannot resolve the small end of the
spectrum. A mixed h-φ system reaches ~1e17; there the row prints `n/a` and a one-line
banner explains why. The ADD pair is inexpensive but available only with MUMPS. Elsewhere, the key is a no-op
and the parser warns.

## 5. Warm Starts

Restarting is **opt-out** (since 2026-08-10): by default a rerun resumes from an existing
`memdump.hdf5`, restoring fields, time, and Δt. It announces the resume point with a WARM RESTART banner
(this resume used to happen silently). A deck sets
`timestep { restart : false ; }` to ignore the dump (a log line says so) and start fresh;
the dump is then overwritten at the first save.

The memdump (`save_memdump` / `load_memdump`) stores the last actual step (`delta_time`) and the
requested Δt (`delta_time_wish`) in the `meta` group. The loader limits the requested Δt to the
`minimum`/`maximum timestep` range and **caps it at the deck's `initial timestep`**.
With `adapt timestep : true`, the first step after restart is also limited to twice the last step before restart.
If `delta_time_wish` is absent, the loader uses `delta_time`. If both keys are absent,
it uses the deck value. The dump does not store the pause in growth after a rejection.

**Why a restart may not re-enter at the earned step.** In the measured cases, the first
post-restart Δt determined whether the process entered the pathological solver path, and
reducing Δt afterwards did not recover it. Measured on tapestack3d from one dump: re-entering at the earned 50 ms gives a first preconditioned residual of 1.1e4 with
every linear solve hitting its iteration cap, the step grinds and is rejected. Shrinking
to 25 ms *within the same process* leaves it at 9.9e3. Re-entering the same dump at 5 ms
gives 0.903 in 16 Krylov iterations, converges in two Picard iterates, and that process then
climbs back to 50 ms and stays healthy. A *live* run at the identical state and Δt is also
healthy, so the earned step is not itself too large. What differs is the step the process
started from. Working hypothesis, inferred from measurements and source tracing but not
independently proven: solver-entry state derived from the first Jacobian is reused later in
the process, and because BDF assembles `J = αM + ΔtK`, a large first Δt may put that reused
state in a worse regime.

At BDF5, Δt increases according to `initial × 1.1ⁿ`. On tapestack3d, increasing Δt from 5 ms
to the save interval of 25 ms takes at least 17 steps. More steps are needed when `initial timestep`
is much smaller than the usual step size. These extra steps cost less than a long sequence
of iterations that ends in rejection.

**This deliberately reverses only the Δt half of the original restart-cliff policy.** The Δt half is
reverted; the BDF-history half (`bdf_h`, `bdf_step_count`, `bdf_last_dt`) is kept, and it is
what actually prevents the order cliff, and the two are separable. `bdf_last_dt` alone cannot determine a safe restart limit.
The last completed step may be too large for the first step of a new solver process. The BDF history *spacing* is persisted with it (`bdf_h`, `bdf_step_count`,
`bdf_last_dt` — the last being the just-completed step the first post-restart shift pushes
into the history). A resumed run
therefore continues at its earned order if the dump holds the states for it. Its coefficients then match the
uninterrupted trajectory if the scheme and the next step size are unchanged. Dumps without these keys are refused (since 2026-08-30): they can
only have been written by a binary predating 2026-08-15, and silently rebuilding the order from
BDF1 was the restart cliff this feature exists to remove. Use `restart : false` to ignore such
a dump and start fresh.

## 6. Deck Keys (quick reference)

See `doc/input_file_reference.md` §4.2–§4.4 for the authoritative list. The outer loop reads
`initial/minimum/maximum timestep`, `simulation time`, `adapt timestep`, `scheme`, `save
every`, `floor retries` and `max iterations`. The controller ignores `target iterations` and prints a notice if the deck contains it.
A future release will reject this key. The deck cannot change the growth limits or the number
of accepted steps for which growth pauses after a rejection.

## 7. Literature

- Messe et al. 2023, Section 4 — BDF1, the relaxation rule of Eq. 14, and the step rule: halve after a
  failed attempt, grow by 1.5 after a step that took fewer than half of the allowed iterations.
- Hairer, Nørsett & Wanner 1993, §III.5 — stability of BDF methods on variable steps: Table 5.1 for arbitrary
  sequences, Exercise 2 for a constant ratio.
- Brenan, Campbell & Petzold 1996, *Numerical Solution of Initial-Value Problems in
  Differential-Algebraic Equations*, SIAM. doi:10.1137/1.9781611971224 (not held in `./literature/`)
