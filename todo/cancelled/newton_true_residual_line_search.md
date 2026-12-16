# Assessment: Judging the Magnetic Newton Iteration by the True Residual

**Date:** 2026-12-14
**Purpose:** Record an idea for the magnetic Newton iteration, the measurements made on it, and the reasons for not
pursuing it, so the question is not reopened without new evidence.
**Module:** `src/fem/kernel` (`Controller::iterate_coupled`, `SolverData::solve_from_residual`)
**AIs involved:** Claude Opus 5.5 (idea, sandbox prototype, assessment); Maxima and Lean for the one-element model.
Plan jury on the first version (a plan to build it): Codex `gpt-6.3-astra`/high, Grok `grok-4.7`/high. Assessment jury on the
second version: Codex `gpt-6.3-astra`/xhigh, Grok `grok-4.7`/xhigh. Both rounds: `tmp/ai_exchange/review_newton_true_residual.md`.
**Status:** CANCELLED 2026-12-14, verdict "not worth it now". Assessment audited in two rounds; both auditors kept the
verdict and rejected several of the first reasons, which this version drops or corrects. No source change. The one defect
found on the way, the dead ω carry in `reset_timestep` (F13 of `code_findings_from_comment_sweep_3.md`), is handled
separately.

---

## 1. The Idea

After a Newton solve the controller computes the residual of the new state with the matrix of the old state,
`A(x_old) x_new - b` (`cl_FEM_DofMgr_SolverData.cpp:2214-2215`; below: the *lagged* residual), and both the Newton line
search (`cl_FEM_Controller.cpp:1184-1300`) and the relaxation rule of Messe et al. 2023, Eq. 14 (`:1677-1731`) decide on it.
The idea was:

1. judge every Newton trial by the residual of the trial state, reassembled (the *true* residual);
2. start every Newton solve at ω = 1 instead of carrying ω, and backtrack along the same direction if the trial fails a
   sufficient-decrease test (Boyd & Vandenberghe, Algorithm 10.2);
3. switch from Picard to Newton on the residual of the present state, one iteration earlier.

Point 2 is the "memoryless line search" that the reviewers of 2026-07-30 recommended
(`devlog/dl20260730_hphi_ts17_controller_strategy.md`, item 5) and that `todo/closed/anderson_picard_acceleration_plan.md`
put out of scope. No record shows it built in the checkout. Point 1 is the open half of finding C2 of 2026-08-09 (§5).

## 2. What Is True About It

**The lagged residual is not the residual of the new state, and the error goes both ways.** For one element,
`r(x) = m x + x^n - b`, the lagged residual after a Newton step of length ω is `1 - ω (x^n + m x)/(n x^n + m x)` of the old
one, `1 - ω/n` without mass, while with an exact tangent the true residual is `1 - ω` of the old one to first order (Maxima;
Lean `stored_residual`, `share_mass`, `share_no_mass`, `true_residual_deriv` in
`tmp/cohomologies/lean/CohomologyProofs/TimestepAlgebra.lean`; `far_step` gives `(1 - 1/n)^n`, 0.358 at n = 20, near the
measured 0.36 below, the deck's exponent not checked). Measured on full Newton steps in the sandbox, true against lagged
ratio: 0.06 against 0.65 (`tapestack2d_layered`, 1e-11), 0.36 against 0.95 (same deck, 1e-7), 0.25 against 0.88
(`tape_with_contact_and_defect`). In the other direction, one accepted step at ω = 0.25 showed a lagged residual of 2.525e-7
against a head of 2.664e-7 while the true residual was 2.249e-2, 84 405 times larger (`/tmp/belfem_r7/runs/layE/run.log:1746`).
The same gap, lagged 1e-2 to 1e-3 against true 1e-7, was already measured on `corc_periodic_bc` on 2026-09-30.

Not shown: that the lag is what keeps ω low. 66 to 91 % of the magnetic solves of the Newton decks ran at ω < 1, but Eq. 14
compares a lagged residual with the previous lagged residual (`cl_FEM_Controller.cpp:1692`), so a steady lag fraction largely
cancels; the halving at the switch (`:954`) and the α cut on rises explain the low ω as well.

**Fewer magnetic iterations on smooth spans.** Magnetic body iterations, current controller (A) against the full variant (E),
counted from the logs by the first-round auditor:

| Deck | Span | A | E | Note |
|---|---|---|---|---|
| `tapestack2d_layered`, 1e-7 | 0 to 2.95 s | 702 | 257 | 55 of 185 full steps needed a halving |
| `tapestack2d_layered`, 1e-11 | 0 to 3 s | 664 | 263 | no full step rejected; 592 assemblies in E against 730 in A |
| `tape_with_contact_and_defect`, from 280 ms | 4 steps | 37 | 22 | thermal iterations also fell, 25 → 8 |

Agreement of the outputs over the 30 saved steps (maximum relative difference of the voltage; relative difference of the
summed dissipation `dotQ`): A/E at 1e-11, 4.8e-6 and 1.1e-6; A/E at 1e-7, 2.8 % and 0.45 %, with `dotQ` at 0.3 s differing
by a factor 3.5 although both runs met their tolerance. So at 1e-11 both controllers reach the same answer with E cheaper in
assemblies; at 1e-7 the controller choice changes the output more than the tolerance suggests. Wall times exist only as
whole seconds on a loaded machine and are not a performance result.

This is the case for the idea, and 1e-11 is the regime Messe et al. 2023 recommend after the Picard stage.

## 3. Why It Is Not Worth It Now

The first version of this file gave seven reasons. The assessment jury rejected or weakened four of them; they are kept here,
struck or corrected, because the next person to have the idea will reach for the same arguments.

**R-1. ~~The variant that only corrects the measurement made things worse.~~** Withdrawn. Variant B (1455 printed lines
against 788 on the 1e-7 deck, 5 failed attempts) changed the merit, the start ω and the handoff at once; no run changed
only the measurement. What remains: **no measurement-only comparison exists**, so the gain in §2 cannot be credited to the
true residual rather than to the new handoff (Newton kept once accepted, the switch one iteration earlier).

**R-2. Full ω at a change of algorithm has failed in this controller before.** The ts34 "Newton kick": the promotion entered
Newton at full ω, one step jumped above the switch, demoted straight back and cycled
(`devlog/dl20260806_greg_corc_convergence_regression.md`, finding 2); `nonlinear_controller_theory.md` (lines 78–82) records
that "the first full step after a promotion routinely overshoots from a nearly-converged iterate". The archive adds ts66, a
Picard resume at full ω after a Newton stall that bounced and used up the backtracking budget, and the opposite failure ts39,
Picard inheriting a Newton ω of 0.03 and losing about 15 iterations (`/tmp/belfem_backup`, commit `caf27959`). The halving
at every switch comes from these cases. Corrected weight: these failures happened under a permissive acceptance window (a
rise of up to 0.3 decade accepted, `:1186-1187`); a strict decrease test on the true residual would have rejected the ts34
step. This is history, not a measurement on the variant.

**R-3. Our Newton direction is sometimes uphill, and backtracking cannot repair a bad direction.** The tangent lacks the
field-angle term of Jc (O4 of `todo/closed/timestep_shrink_without_payoff.md`). On the coupled deck at −64 dB the true residual rose at
every sampled ω from 1 down to 0.002 (`/tmp/belfem_r7/runs/tcE/run.log:320-330`). Nocedal & Wright 2006, Example 11.2 shows
Newton with exact line search on ½‖r‖² attracted to a non-root; the termination argument of Boyd & Vandenberghe,
Algorithm 10.2 rests on the exact Newton identity (Eq. 10.23). Corrected scope: the rise is a sampled relative norm with a
moving denominator, not a measured directional derivative, and later trials on the same run did decrease
(`tcE/run.log:405-416`). And the same step argues the other way too: its lagged residual (3.532e-7) was below the head
(4.026e-7), inside the 0.3-decade window, so **today's lagged test would have accepted a step that was 4.5 times worse in
truth**. The fair reading: the incomplete tangent limits what any line search can promise, and a true-residual check would
help as a guard against accepting bad steps, not as a source of progress.

**R-4. ~~A line search has failed in this controller before.~~** Corrected. The Picard line search was retired on
2026-08-07 because, within one frozen assembly, every relaxed Picard trial measures exactly `(1 - ω) r` and the search
cannot rank trials (`devlog/dl20260807_greg3_false_convergence_jury.md`, Addendum 2). The Newton line search was kept and
runs today (`:1184-1300`). The idea is therefore not "add a line search" but "change what the existing Newton line search
measures", which is the C2 question of §5.

**R-5. Implicit integrators protect Newton with the step size.** Hairer & Wanner 1996, §IV.8 (printed pp. 120–121): the stage
equations are solved by simplified Newton with a frozen Jacobian, the iteration is monitored by its contraction rate Θ_k,
and if Θ_k ≥ 1 or the projected error after k_max iterations exceeds the tolerance, the step is restarted with h/2; no line
search appears. BELFEM has this structure: Eq. 14 inside the step, a Δt cut on failure, and since 89877c4 a Δt rule that
halves only after a failed attempt. Corrected weight: this is a precedent, not an exclusion; PETSc, for example, combines a
BDF integrator with an SNES line search, so damping and step rejection coexist in practice.

**R-6. The cost moves as well as shrinks.** Each Newton trial needs one more assembly. At 1e-11 E still used fewer assemblies
in total (592 against 730), so on that span the cost fell. In a magnetic-only run the trial's assembly could serve as the
next head, but only under a reuse contract that does not exist (`compute_residual` is one-shot per assembly,
`cl_FEM_DofMgr_SolverData.cpp:2053`); in a coupled run the thermal update moves the state in between and the extra assembly
stays. The first version claimed the thermal work tripled on the coupled deck; it fell (§2).

**R-7. The change surface is large and the evidence is short.** The plan jury found five P1 items: the earlier switch needs
`mIteration > 0` as well as a fresh residual; the acceptance test needs a captured entry residual, the absolute tolerance and
a choice of norm; exhaustion restores a stale residual pair, `dotQ` and resistivities; the first counts were printed lines;
the literature was overstated. P2: the relaxation floor (the prototype went below `min relaxation`), assembly reuse, hanging
degrees of freedom on a shortened step, scratch allocation per pass, the watchdog sparing a rising ω (`:785-789`), two
ranks. All runs covered a few seconds of smooth evolution; **none ran through a quench**, which is where the controller
earns its keep.

**R-8. The question was left open twice on purpose.** C2 (2026-08-09): Newton solves with the consistent tangent but is
judged by the lagged residual; "what ε should mean for Newton iterates" was routed to Christian and left open
(`devlog/dl20260809_pid_timestep_controller.md:29,241`). On 2026-09-30 the true head was added to the output and every
decision kept the lagged value (`todo/closed/picard_line_head_residual.md`, scope guards). Neither ruling was made against
evidence this prototype overturns; the prototype adds iteration counts, not a new mechanism.

**Verdict.** Not worth it now. On smooth spans at 1e-11 the variant reached the same answer with fewer iterations and
assemblies; that is real. It is not enough because no run isolates the measurement from the handoff redesign (R-1), the
lagged residual errs in both directions and our Newton direction is sometimes uphill, so the effect is not a simple bias one
correction removes (§2, R-3), rollback and reuse contracts are unsolved (R-6, R-7), at loose tolerance the outputs differ
more than the tolerance suggests (§2), nothing ran through a quench (R-7), and the switch at full ω has a failure history
in this controller (R-2). The second jury round did not find a reason to build it and did not find a reason it cannot work.

## 4. What Would Reopen It

Cheapest first:

1. **A print, no control change.** Print the true and the lagged residual side by side on every accepted and rejected Newton
   trial for a run through a quench. This settles how often today's test accepts an uphill step (R-3) and how often it rejects
   a good one, at the cost of one assembly per trial in a diagnostic run only.
2. **A measurement-only variant.** Change only what the existing Newton line search compares (true instead of lagged), keep ω
   carry, the switch and Eq. 14. This is the comparison R-1 lacks.
3. **Feed Eq. 14 the true head.** The next head assembly already holds the true residual of the previous state; giving it to
   the relaxation rule costs no assembly. It addresses the measurement without a redesign.
4. A complete tangent (the field-angle term of Jc): the Newton direction is then a descent direction near the solution, and
   R-3 falls away.
5. The 1e-11 tolerance becoming the cost that matters (DR-218): if tighter decks make the magnetic Newton tail the bottleneck,
   the 1e-11 row of §2 is the reason to look again.

Any variant must then run `tape_with_contact_and_defect` to its end (U_1 against fixed steps) and be no worse than the
current controller.

## 5. Records

- **C2, 2026-08-09:** the lagged-residual judgement of Newton raised as P1 and left open
  (`devlog/dl20260809_pid_timestep_controller.md`).
- **2026-08-10, "honest reference":** the Newton line search's reference became the pre-update residual of the current
  assembly, trials stayed lagged; greg5 went from death at 8.2 s after 629 attempts to the full 15 s in 169. In the code today.
- **2026-09-30:** true head printed, all decisions on the lagged value (`todo/closed/picard_line_head_residual.md`).
- **2026-08-07:** Picard line search retired, Newton line search kept
  (`devlog/dl20260807_greg3_false_convergence_jury.md`, Addendum 2).
- **Switch failures:** ts34 (`devlog/dl20260806_greg_corc_convergence_regression.md`), ts66 and ts39 (archive commit
  `caf27959` in `/tmp/belfem_backup`).
- **2022:** an adaptive relaxation replaced by a fixed ω per deck (archive commit `d5e645b2`); Eq. 14 came later.
- **This work:** sandbox `/tmp/belfem_r7` (prototype diff in `src`, variants A to E in `runs/`, volatile); first version of
  this file as a build plan in the session scratchpad; jury thread `tmp/ai_exchange/review_newton_true_residual.md`;
  Maxima `r7.mac` (scratch); Lean `TimestepAlgebra.lean`.
- **Literature opened:** Messe et al. 2023, Eqs. 12–14; Hairer & Wanner 1996, §IV.8; Nocedal & Wright 2006, Example 11.2
  and Algorithm 11.4; Boyd & Vandenberghe, Algorithm 10.2 and Eq. 10.23.
