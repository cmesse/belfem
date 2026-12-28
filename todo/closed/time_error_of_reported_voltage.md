# The Time Error of the Reported Voltage ( DR-220 )

**Date:** 2026-12-26
**Purpose:** A run can report a voltage that is off by tens of percent without a warning. Measured causes: two first-order steps outside the time
scheme, and no estimate of the error of the scheme itself.
**Module:** `src/fem/kernel` ( `Controller` ), `src/circuit` ( `FEMTwoTerminals` ), `src/fem/iwg` ( `IWG_Timestep` )
**AIs involved:** Claude Opus 5.6 ( measurements, plan ); plan jury Fable, Astra, Grok
**Status:** DONE 2026-12-28, DR-220 struck. Part 1 ( R1, R2c, R3 to R16 ) 2026-12-27; R2b in `implicit_circuit_coupling.md`.

> **Scope guards**
> - No change of the default scheme, of the growth rule, of the convergence test or of the zero-stability limits.
> - The thermal equation gets no estimate here.
> - Nothing in the closed cohomology core is touched.

## 1. What was measured

Single 2D tape ( copper 20 µm, YBCO 1.6 µm, copper 20 µm; 4 mm wide, Ic 64 A ), 50 A sine at 50 Hz, 0 to 15 ms, tolerance 1e-11, `adapt timestep`
on. Reference: BDF3 at 0.02 ms. rms errors from 1 ms on. "file" is the voltage of `iv_results.csv`; "own" is the same solution with the time derivative of the
scheme's order. Sandbox only.

| scheme, `maximum timestep` | file | own | loss | η ( §3 ) |
|---|---|---|---|---|
| BDF1 0.05 / 0.25 / 1 ms | 0.81 / 4.0 / 15.3 % | same | −0.6 / −3.2 / −12.2 % | 0.96 / 4.5 / 16.4 % |
| BDF2 0.05 / 0.25 / 1 ms | 0.83 / 4.1 / 15.5 % | 0.01 / 0.17 / 2.3 % | 0.02 / 0.4 / 4.0 % | 0.11 / 1.1 / 5.1 % |
| BDF3 0.125 / 0.25 / 0.5 ms | 2.1 / 4.0 / 7.9 % | 0.03 / 0.09 / 0.24 % | 0.00 / 0.02 / 0.4 % | 0.36 / 1.1 / 2.5 % |
| BDF5 0.125 / 0.25 / 0.5 ms | 2.1 / 4.1 / 7.4 % | 0.03 / 0.11 / 0.21 % | −0.01 / −0.05 / 0.01 % | 0.5 / 2.2 / 4.5 % |

## 2. Defects

- **D1 The voltage output is first order for every scheme.** `Controller::save_IV` forms U = M ( u_n − u_{n−1} ) / Δt + K u_n. The equations were solved with the
  BDF derivative of the active order, so for BDF2 to BDF5 U is not the voltage of the solved system. It feeds `iv_results.csv` and the U globals of the mesh.
- **D2 The circuit uses the tape current of the last step.** The circuit is solved once, at the start of a step; `FEMTwoTerminals::compute_current` returns the last
  FEM current. In `tapestack_circuit` the currents at the node add up to zero with the tape current of the step before ( 2e-6 ), and miss up to 11 % with that
  of the same step. A lumped model with the inductance fitted from the run gives, for the node voltage over 5 ms with BDF2: lagged 18.7 / 10.3 / 5.3 % at 0.5 / 0.25 / 0.125 ms, linear extrapolation
  3.5 / 0.94 / 0.25 %, implicit 5.3 / 1.5 / 0.4 %. In BELFEM BDF2 at 0.5 ms is 16 % from BDF2 at 0.1 ms over 5.5 ms ( that reference has the lag too ).
  BDF1 at 0.5 ms shows 6 %; a partial cancellation of two errors is assumed, not shown.
- **D3 Nothing estimates the error of the scheme.** `adjust_timestep` sees iterations only.
- **D4 A failed circuit solve does not end the attempt** ( Astra; read again ). `initialize_timestep` rolls the step back and returns, but `belfem.cpp` then calls `solve_coupled`,
  which iterates once before it looks at `mReset`. The segregated loop has the same order. Not run.

## 3. Steps

- [x] **R1** ( D1 ) The rate in `save_IV` is ( α u_n − q ) / Δt, q = β_0 u_{n−1} − β_1 u_{n−2} + β_2 u_{n−3} − … with the signs of `collect_qhist`, the active magnetic order and the coefficients of
  the accepted step. Order 1 does not read `mBeta` ( NaN there ). The equation object provides the formula; the history is read from the numbered fields through the
  mapping of `full_lhs_from_fields`, including fixed dofs. BDF1 output unchanged, compared numerically.
- ~~**R2** linear extrapolation of the tape current~~ Withdrawn: unstable for passive circuits. L1 parallel to a tape inductance L_t is unbounded for
  L1 > L_t / 3 ( BDF2 ), a source resistance R for R h / L_t > 2/3 ( BDF1 ). Found by all three auditors, recomputed. The present lag has limits too: L1 > L_t, R h / L_t > 2 ( BDF1 ).
- [x] **R2b** ( D2 ) Implicit coupling. Per step the circuit is reduced to U = V_0 − Z I at the terminal pairs ( one extra circuit solve per pair ); Z enters the rows of the terminal
  currents in the field matrix. After the field has converged the circuit is solved once more with the accepted current, so its histories hold no predicted value.
  Several pairs couple through a small dense block, which changes the matrix graph. Diodes and switches need a new linearisation. Prototype in the sandbox first: the two unstable examples, the node sum, and `tapestack_circuit`.
  Prototype done 2026-12-27; measurements and plan in `implicit_circuit_coupling.md`.
- [x] **R2c** ( D2 ) Node sum with the tape current of the same step: printed per step, warning above the limit of O1. Needed until R2b is in.
- [x] **R3** ( D3 ) Per accepted step, order p: e = Δt / ( t_n − t_{n−p−1} ) ( u_n − predictor ), predictor = polynomial through the last p + 1 states. e / Δt is the leading error of the
  **rate of change**, not of the state ( Fable: ratio 1.00 ± 0.08 on random step ratios, p ≤ 4; the error of the state is smaller, about e / ( 1 + α ( p + 1 ) ) · ( p + 1 ) at equal steps ).
  Over a run η = √( Σ eᵀMe/Δt / Σ dᵀMd/Δt ), d = u_n − u_{n−1}. Computed in `finalize` on every accepted step, not in `save_IV`, which runs only on saved steps ( 17 of the example decks set `save every` ).
  One extra assembly of M: about 0.5 s of 15 to 25 s per step on `tapestack_circuit`; it must not touch `dotQ`. The states are kept on rank 0 beside `mLHS`, advanced once per accepted step, and go
  into the restart file with the sums. No value during the ramp.
- [x] **R4** Footer line and one line at the end of the run, named "time error of the rate" ( `eta` is the ghost penalty ); a warning names `maximum timestep` and `scheme`. It says what it cannot see: the circuit, the thermal steps, the solver tolerance.
- [x] **R4b** ( D4 ) The driver checks `reset()` after `initialize_timestep` and `initialize_magnetic`.
- [x] **R5** Tests, each able to fail: polynomial histories of degree p and p + 1 with unequal steps, orders 1 to 5, in the ramp; a terminal driven by a voltage reports that voltage, all orders, unequal steps, after a rejection and a
  restart ( fails today for p ≥ 2 ); a driven current with known R and L; η independent of `save every`; restart in the ramp and at BDF5 on the same steps; a failed circuit solve; the two unstable circuits; 1, 2 and 4 ranks.
- [x] **R6** Input reference, schema, circuit guide, BDF guide, `maxwell_usage_guide.md`. An old `iv_results.csv` continued after a restart holds old and new values: say so.

## 4. Open questions

- **O1** RULED 2026-12-26: warn above 5 %, with an input key; the step control is unchanged.
- **O2** RULED 2026-12-26: implicit coupling ( R2b ), prototype and own plan jury before source edits; R2c until then.
- **O3** ~~Old circuit register~~ falls away with R2. Restart files without the states of R3 are accepted; the estimate starts again.
- **O4** Answered: no value in the ramp, reads high at a kink, sound for unequal steps.

- **O5** RULED 2026-12-26: a restart with a scheme that needs more states than the dump holds climbs from the order the states allow.

## 5. Corrections after the code audit

Evidence: E = seen in a run, C = calculated, S = read in the source.

| ID | Finding | Evidence |
|---|---|---|
| F1 | `estimate_time_error` asks `order_active()`. On a rank without elements this is the order of an earlier step, so the ranks can disagree on whether to assemble, which hangs | S; no run with an empty rank is known, the partitioning does not exclude one |
| F2 | `restore_history` reads one level more than the integrator needs. A dump written with bdf1 has no such level for bdf2 | E: segmentation fault; `devel` continues the run |
| F3 | A step with zero increment is left out of both sums | C: states 0, 1, 2, 2 at bdf1 give 0 instead of 0.5 |
| F4 | The second `save_IV` of a step does not refresh `dotQ` | E: `WarmRestart.SaveIVKeepsTheOhmicPowerOfTheStep` fails in both builds; the other 18 suites pass |
| F5 | The estimate overwrites `dotQ` on unsaved steps; in segregated runs with the loss at the final temperature | S; no consumer in the driver |
| F6 | With `min iterations : 0` a step can be accepted without a solve. The imposed current is then in the dofs, but not in the field that is saved and becomes history. Older than this work; the default is 2 | E: up to 7.9 A at an amplitude of 30 A, tolerance 0.5 |
| F7 | The footer clips the percentages without a mark; limit 0 does not stop the sums of the circuit | S |
| F8 | Two deliberate breaks were seen by no new test: the failed circuit solve ignored, and the loss not reset. One did not compile | E |
| F9 | Documents: e is Δt times the difference of the two derivatives; the first estimate comes at step p+1; "too large at higher orders" is an observation on one deck; the imposed voltage is reported only if the state has converged and the temperature has not changed since; the thin-shell sidesets are not in the mass matrix | S |

Second plan audit, 2026-12-26: Astra, Grok and Fable approve with changes. The steps below contain the changes. The verdict words are now the same for all
three: "reject" means that a fault needs another design or that a known regression stays.

- [x] **R7** ( F1 ) `estimate_time_error` uses `order_pending()`, which is the same on all ranks.
- [x] **R8** ( F2 ) The step count of each equation never exceeds the number of earlier states that its numbered fields really hold.
  a) The dump stores min( count, order of the run that writes ), for the magnetic and for the thermal equation.
  b) On load, rank 0 counts the consecutive numbered fields that the dump contains with the length of the parent, for every dof field. The count is limited by
  this number and by the new order, broadcast, and only then are fields distributed; today the distribution on several ranks reads an empty edge field first.
  c) `restore_history` reads as many levels as the limited count says.
  Consequence ( O5 ): a run continued with a scheme that needs more states starts at the order the states allow and climbs, as at the
  start of a run. bdf2 to bdf4 then runs order 3 and 4 instead of stopping ( edge fields, one rank ) or taking zeros for a state ( nodal fields ).
  Limit: a dump of an older version that went from a higher to a lower order contains old deep levels that nobody can recognise. It is documented.
- [x] **R9** ( F3 ) Both sums grow whenever both products are valid; only the ratio of the step needs an increment. Round-off is 1e-14 Σ |v_i ( M v )_i|, the scale of
  the energy test. A negative product within it counts as zero. Beyond it, or if a product is not finite, the step is left out and shown as `n/a`; the end of
  the run says how many steps were left out, so that an incomplete estimate is never silent.
- [x] **R10** ( F4, F5 ) `update_full_matrices` keeps the loss that belongs to the matrices, per rank, and restores the previous `dotQ`. `save_IV` alone writes the kept loss,
  at every call. `load_memdump` makes the matrices invalid. The failing test stays as it is. A saved step with separately solved heating shows the loss at the final
  temperature, as before.
- [x] **R11** ( F6 ) If `min iterations` is 0, the fixed dof values are written into the fields ( with the loop the solve uses, hanging dofs included ) and distributed
  before the first assembly of the attempt; the same for the thermal equation with its own key. The first draft did this in `finalize`, which is too late for the
  heating of the same step, and the step would have been accepted with matrices of the old current. Decks with `min iterations` of 1 or more are not touched.
- [x] **R12** ( F7 ) Step and run value are formatted separately by one function: `n/a` if there is none, `>999` above the width. Limit 0 stops the circuit sums; the circuit
  still gets its current and voltage. Sums of a run in which the estimate was off for a while cover the steps with the estimate.
- [x] **R13** The history hands out the slot to fill, so no state is copied; products go into a member buffer with `multiply`. `StepHistory::step()` and the capacity
  argument go. Restored sums must be finite and not negative.
- [x] **R14** Tests. Each names the fault it must see; no rank-local `ASSERT` before a collective call.
  a) sums: equal steps, states 0, 1, 2, 2 give 0.5 with the last ratio undefined; a small and a large negative product; a product that is not finite;
  b) restart with another scheme after at least 5 steps: 1 to 2, 2 to 3, 2 to 4, 3 to 2, and the chains 4 to 2 to 4 and 1 to 2 to 3. Checked at every step: order,
  voltage = imposed voltage, step at which the estimate starts;
  c) restart after 1 and 2 steps of bdf3, with the absolute time checked, so that a cold start cannot pass;
  d) dumps as older versions wrote them: count above the order, no sums; same scheme, and bdf1 to bdf2; an edge field that is too short;
  e) the existing comparison with divided differences across a restart stays; the version with equal steps is dropped, it cannot see a wrong step size;
  f) a mark in `dotQ` survives `finalize( false )` on every rank; with separately solved heating, the kept loss differs from the mark and equals a fresh assembly;
  g) failed circuit solve: a mark set after the failed start survives `solve_coupled` and `solve_magnetic`;
  h) F6: the test asserts that no solve ran, then dofs = fields before the heating reads them, and the voltage after a restart; also for the temperature;
  i) footer with `n/a` and overflow, warning of the circuit, limit 0 with a circuit, negative limit refused;
  j) F1: the test sets one rank to coefficients of an older order before `finalize`, at three stored states of bdf3. With `order_active()` that rank assembles
  alone, so the test runs under a time limit in ctest;
  k) current-driven bar with R and L from outside: R = ρ / A, L from two static field energies, not fitted to the voltages.
- [x] **R15** ( F9 ) Documents: the five points of F9; `input_file_reference.md` and `input_schema.yaml` for limit 0 and for a restart with another scheme; the reference value of the
  ratio is the first difference; no general claim "proportional to Δt" for the circuit; the BDF guide names both places that hold the signs; "error of the rate" in
  `timestepping_strategy.md`; `finalize` and `save_IV` are collective. The warning says that it does not see the circuit, the heating or the solver tolerance.
  `maxwell_usage_guide.md`. Astra sweeps the comments; the wrong comment on the second rollback goes.
- [x] **R16** ( done 2026-12-27; numbers in `devlog/dl20261227_time_error_of_voltage.md` ) Gate: all suites in both builds, serial and with 2 and 4 ranks; the eleven breaks again plus one per correction R7 to R12, each with the test that sees it;
  the restarts bdf1 to bdf2 and bdf2 to bdf4 with the program; on the 2D tape the same currents and iteration counts as `devel`, and voltages equal to the "own order" column of §1.

What R2c became: the footer shows the change of the terminal currents during the step, not the node sum. Both agree if one tape hangs at the node.
R4b stands in `solve_coupled` and `solve_magnetic`, not in the driver, so that every driver has it.

## 6. Done when

- [x] U converges with the order of the scheme on a linear problem; on the deck of §1 it is within 0.5 % for BDF2 and BDF3 at 0.25 ms.
- [x] `tapestack_circuit` at its shipped `maximum timestep`: voltage within a stated tolerance of a fine reference, or a warning. First 10 ms: 11 % off, with a warning ( 6.1 % ). With `scheme : bdf2` 6.7 % off without one: the estimate does not see the circuit.
- [x] All suites in both builds, with four ranks.
