# An energy measure for the magnetic convergence test ( DR-222 )

**Date:** 2026-12-26
**Purpose:** A magnetic step is accepted on ‖Ax−b‖/‖b‖ over all rows. With a background field this can accept a step whose
residual supplies most of the dissipated energy. The solver shall measure that energy and not accept such a step.
**Module:** `src/fem/kernel` ( `SolverData`, `Controller` ), input contract, tests
**AIs involved:** Claude Opus 5.6 ( measurements, plan ); plan audit Fable, Astra, Grok
**Status:** DONE 2026-12-26 ( DR-222 struck ) with the rulings below; devlog dl20261226_energy_convergence_measure

> **Scope guards:**
> - The time-discretisation error is DR-220. The tolerances of the example decks stay as they are.
> - The thermal loop is not changed.
> - No change to the closed cohomology core, and no change of the residual that Newton, the line search and the stall test use.

## 1. Current behaviour and how it fails

`SolverData::compute_residual` forms r = Ax − b at the committed state, `residual()` returns ‖r‖/‖b‖, and `Controller` accepts at
`tEpsilonHead <= mRelativeEpsilonTarget` or `tEpsilonHeadAbs <= mAbsoluteEpsilonTarget` ( `cl_FEM_Controller.cpp`, `tConvergedM` ).

Measured with a print in a sandbox build ( release, Blaze, one rank, source of `119cd46` ). `disk_ramp`, `tolerance : 1e-7`, t = 1.1 s:

| rows | ‖b‖ | ‖r‖ |
|---|---|---|
| nodes ( air potential ) | 1.2e4 | 5.5e-4 |
| edges ( superconductor ) | 2.9e-4 | 9.3e-4 |

ε is 8.9e-8 and the step is accepted, while the edge residual is three times the edge right-hand side.

**The energy identity.** The BDF system is J = αM + Δt K with r = Jx − b, so x·r = x·( αMx − history ) + Δt x·Kx − Δt x·f, the energy
balance of the step in joules ( per metre in 2-D ), for BDF1 to BDF5. W = x·r is work that enters the step from the unsolved
equations. It is a residual work, not an exact physical balance: Δt x·Kx also holds the gauge term, the ghost and symmetry penalties and
the weak background term, which dotQ does not count; above BDF1 the mass term is not the change of stored energy; the reaction of a
prescribed current is outside. The dissipation is therefore a scale, and the table shows how well it serves.

| deck | tolerance | dissipated ΣPΔt, J | ΣW, J | share | loss error against 1e-11 |
|---|---|---|---|---|---|
| `disk_ramp` to 0.22 s | 1e-7 | 3.302 | 3.09 | 0.94 | 11.4× |
| | 1e-8 | 0.4032 | 0.121 | 0.30 | 39 % |
| | 1e-9 | 0.29791 | 7.6e-3 | 2.6e-2 | 2.6 % |
| | 1e-11 | 0.29043 | 1.8e-5 | 6e-5 | reference |
| `disk_pulse` to 85 ms | 1e-7 | 0.2539 | 0.151 | 0.60 | 39 % |
| | 1e-8 | 0.19182 | 1.04e-2 | 5.4e-2 | 5.2 % |
| | 1e-9 | 0.18280 | 4.6e-4 | 2.5e-3 | 0.28 % |
| | 1e-11 | 0.18230 | 2.1e-6 | 1e-5 | reference |
| `tapestack2d_layered` to 4 s, per metre | 1e-7 | 3.111e-2 | 4.4e-4 | 1.4e-2 | 1.0 % |
| | 1e-11 | 3.0805e-2 | 1e-8 | 4e-7 | reference |

`disk_ramp` at 1e-7 over the accepted steps to 1.18 s: 437 J dissipated, W = 406 J, 31 J left. To 0.94 s: 236 J, W = 212 J, 24 J left,
against 22.7 J at 1e-11. The probe's dotQ equals the saved one. ( An earlier draft said 2955 J; that sum contained the unfinished last
step. The register's 984 J is the full deck on an older binary and was not rerun. )

Where the measure has nothing to say: `costheta` dissipates nothing, `undulator2d` nothing in the first 0.5 s ( ΣPΔt 5e-50 J ).
In the first 20 ms of `disk_ramp` PΔt is below 1e-11 J while W is rounding, up to 1e-9 J.
W at round-off is at most 3e-16 of S = Σ|xᵢbᵢ| in all logs.

**Bottom line:** one norm over rows of different size lets the largest block hide the superconductor; the work of the residual,
compared with the dissipation, shows it and is close to the error of the loss.

## 2. Architecture

One number, W, computed where r already exists, and one more condition at the certified exit. It is the third criterion of
Bathe 2016, §8.4.4, Eq. 8.121 and of Belytschko et al. 2014, Eq. 6.3.64 in kind, with two differences: the residual works on the state
and not on the last increment, and the scale is the dissipation. The increment form δ·r was measured as well: 0.9 J per step on
`disk_ramp` at 1e-7, 5 % of PΔt, where the true share is above 90 %, so it understates.

Rejected:
- A norm per block of rows. The edge right-hand side is only the history term, so its scale vanishes in a virgin conductor; node rows
  and edge rows have different units; every new block type needs a scale of its own.
- A tighter default for `tolerance`. No value fits all decks: `tape_quench_usermat` stalls at 1.2e-10.
- Σ|xᵢrᵢ|: it cannot cancel, but it depends on the constant of the potential.
- |W| alone ( first draft ): edge and node parts have opposite signs in 11 of 14 dissipating steps of `disk_ramp` at 1e-8, so the
  share reads 0.42 where the parts give 0.71. The rule uses |W_edge| + |W_node|. Cancellation inside one family remains possible.

### 2.1 The rule, tried in a sandbox

η = 1e-3, `tolerance : 1e-7`, one rank, against the same deck at 1e-11 over the same steps:

| deck | loss error, today | with the rule | residual evaluations today / rule / 1e-11 |
|---|---|---|---|
| `disk_ramp` to 0.16 s | 335 % | 0.02 % | 73 / 120 / 121 |
| `disk_pulse` to 85 ms | 39 % ( table in §1 ) | 0.03 % | – / 106 / 109 |
| `tapestack2d_layered` to 0.45 s | 3.1 % | 0.013 % | 61 / 104 / 97 |

The rule costs about as much as 1e-11. Its gain is that it asks for what the loss needs, whatever the tolerance and the size of the air.
Giving up after five extra solves is wrong: six steps of `disk_ramp` were still converging and the error stayed at 9 %. With twenty, no
step was given up. Not tried: `tape_quench_usermat`, thermal coupling, more than one rank.

## 3. Gap table

| # | Item | Today | Class |
|---|---|---|---|
| G1 | W and S at the committed state | not computed | c, R1 |
| G2 | acceptance without regard to energy | `tConvergedM` | c, R2 |
| G3 | a step that cannot reach the share | – | b, O2 |
| G4 | decks without dissipation | – | c, R2 |
| G5 | input key, documents | – | c, R4 |

## 4. Ordered steps

- [x] **R1** `SolverData::compute_residual`, on the master after r is formed, magnetic field only: W_edge, W_node ( compensated sums ) and
  S = Σ|xᵢbᵢ| of b before the product. No allocation.
- [x] **R2** ( after R1 ) One predicate, used at both heads ( `iterate_coupled`, `iterate_magnetic` ): |W_edge| + |W_node| ≤ max( η·D, 1e-14·S )
  with D = Δt·dotQ of the head assembly. `collect_dotQ` leaves the sum on rank 0 only, so rank 0 decides and broadcasts the decision.
  A non-finite value fails. D = 0 exactly: the condition does not apply. `mMagneticHitTarget`, thermal gate, promotion, Anderson and
  line search stay on ε alone. BDF schemes only.
- [x] **R3** ( after R2 ) Below `tolerance` the stall test and the watchdog are off, and the iteration limit cuts the step
  ( `ResetReason::Budget` ). So: a history of the share over body solves, cleared with the attempt and on a change of algorithm; when the
  share has stopped falling, or the iteration limit is reached with ε met, the step is handled by O2, in both loops, through the head so
  that the measured state is the accepted one. The decision is latched for the attempt, else a thermal update restarts the loop.
- [x] **R4** Key `energy tolerance` in the magnetic `nonlinear` section ( η; 0 switches the test off ), in both input documents. The
  accepted step's share is printed in the step footer.
- [x] **R5** Tests: (a) W on a small system against hand values, with edge and node parts that cancel; shift of the potential; (b) a small
  conductor in a background field at 1e-7: the loss agrees with 1e-11 with the rule on and misses it with the rule off; (c) no
  dissipation, exactly zero and `undulator2d`-like tiny: no step is lost; (d) a share that cannot be reached ends as O2 says, without
  a cut, in both loops; (e) coupled with heat; voltage-driven; thin shell with coating; changed current with `min iterations : 0`;
  (f) (b) on 1, 2 and 4 ranks, loss equal within η.
- [x] **R6** Gates: all suites in both builds; the three decks of §2.1 ( `disk_ramp` over its full 2 s, `disk_pulse` to 0.13 s, `tapestack2d_layered` to 0.9 s ); `tape_quench_usermat` keeps its step size; the
  number of steps of the shipped decks, since `grow_timestep` looks at the iteration count.

Differences of the code from these steps: the sums are plain, since the rounding of r dominates; the work is also computed for the thermal
system and not used; the test runs for every time scheme; progress is judged on the work, not on the share. If the attempt fails after an energy
miss, the controller goes back to the first state that met `tolerance` and waives the test. Not tested: changed current with
`min iterations : 0`, thin shell with coating in a test of its own ( the decks ran ), `tape_quench_usermat` beyond its first 28 steps.

## 5. Design questions

- **O1** RULED 2026-12-26: enforced, 1e-3. ( Christian ) Refuse to accept, or only warn? And the default of η. The share is close to the relative loss error, so 1e-3
  asks for about 0.1 %.
- **O2** RULED 2026-12-26: accepted with a message, never cut for it. ( Christian ) A step that cannot reach η: accept with a message and a count at the end of the run, or cut?
- ~~**O3**~~ Cancellation: two parts by dof type ( all three auditors ). A sum per conductor ( Grok ) is left out: an edge row belongs to
  no single block at an interface.
- **O4** RULED 2026-12-26: outside DR-222, stated in the input reference. The voltage error of decks without dissipation ( `costheta` 1.6 % at 1e-8 ) is not covered. Leftover of DR-222 or not part of it?

## 7. Definition of done

- [x] `disk_ramp` at 1e-7 gives a loss within the energy bound of 87 J and within η of the 1e-11 run: 30.94 against 30.92 J over 2 s.
- [x] R5 and R6 passed, parallel tests on four ranks.
- [x] Both input documents and the register updated.

## 8. Audit trail

Exchange `review_energy_convergence_{codex,grok}`; own findings and reconciliation in `review_energy_convergence.md`.

Plan audit 2026-12-26: Fable, Codex `gpt-6.3-astra`/high, Grok `grok-4.7`/high, blind, each approve with changes. All three: R3 did not stop
the cut at the iteration limit; cancellation. Fable and Astra: dotQ is on rank 0 only, ranks could decide differently. Fable and Grok: D = 0 is
the wrong off-switch. Grok: the joules of §1 did not match the register, which exposed the unfinished step in the sum. Checked in the
source: `collect_dotQ`, both heads, the watchdog, the budget exits. Taken from one seat: remeasure as Astra asks for changed currents ( test R5 e ).
