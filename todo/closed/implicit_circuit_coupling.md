# Implicit Coupling of Circuit and Field

**Date:** 2026-12-27
**Purpose:** The lumped circuit and the magnetic field are solved with the same terminal currents. The circuit is linearised around the present terminal currents
at every field iteration, U = V_0 − Z I; V_0 enters the right-hand side and Z the matrix rows of the terminal currents.
**Module:** `src/fem/kernel`, `src/circuit`, `src/numerics/sources`
**AIs involved:** Claude (prototype, plan, code); Fable, Astra, Grok (plan jury, code jury)
**Status:** DONE 2026-12-28, DR-220 struck; record in `devlog/dl20261228_implicit_circuit_coupling.md`. Not pushed. Second part of DR-220 ( R2b of `time_error_of_reported_voltage.md` ).

> **Scope guards:**
> - Ruling Christian 2026-12-26: couple implicitly, prototype first, plan jury before source edits.
> - No new circuit elements, no adaptive step control for circuit events, no change to the BDF order of the circuit elements ( default 1 ).
> - Decks without a circuit keep their matrix pattern and their results.

## 1. Current behaviour

`Controller::initialize_timestep` and `initialize_magnetic` solve the circuit once per step on rank 0, with the terminal currents of the step before ( `FEMTwoTerminals::compute_current` ).
The voltages are fixed for the whole step ( `Controller::impose_voltage_bcs`, `tRHS( … ) += tBC->value()*mDeltaTime` ). `compute_circuit_current` hands the new current to the next step.

| Failure | Mechanism | Evidence |
|---|---|---|
| D1 unbounded solution, run ends normally | explicit coupling, unstable for a parallel inductor or resistor that is large against the inductance of the conductor | runs L, R, S below: 1e46, 1e41, 1e17 A |
| D2 current missing at the node | current of the step before | `tapestack_circuit`: up to 24 % of the source current at 0.5 ms |
| D3 first order in time | same | run N, `bdf2`: 1.95, 0.46, 0.17, 0.08 % at 0.5, 0.25, 0.1, 0.05 ms |
| D4 abort when a current moves into a real diode | Newton iteration of the circuit without a limit on the diode voltage; overflow in `Diode::dIdV` | run Q: 40 and 43 rejected attempts, then abort; the coupling alone does not repair it |

## 2. Prototype

`/tmp/belfem_coating/cir/prototype.diff` ( second version ), switched by an environment variable, so both schemes come from one binary. At every field assembly, rank 0:
1. reads the terminal currents I from the abstract dofs and solves the circuit with them, up to 20 Newton iterations from the last circuit state;
2. solves J x_k = e_k once per pair with the circuit Jacobian J, e_k = +1 at node +, −1 at node − ; Z_jk = ( x_k at node + of j ) − ( x_k at node − of j ). The circuit residual counts the terminal current as leaving node +, so dU/dI = −Z;
3. puts s_j Δt U_j on the right-hand side as today, s = 1 / length in 2D, 1 in 3D. The field residual is computed from this;
4. after the residual, adds s_j Δt Z_jk to the system matrix and the Jacobian, and s_j Δt Z_jk I_k to the right-hand side that Newton keeps for the residual after its update. So the reference of the residual and the
   round-off floor of the energy test contain U and never Z I.

**Nonlinear elements.** Each keeps its own linearisation point, so no law is evaluated at an unlimited argument.
- Diode, i( v ) = Is ( exp( v / Vt ) − 1 ) + G v, G = 1e-12 S ( O2 ), linearised at v_l. After a solve with node voltage v the exponential part of the linearised current is i_e = Is ( exp( v_l / Vt ) − 1 + exp( v_l / Vt ) ( v − v_l ) / Vt );
  the new v_l is Vt ln( 1 + i_e / Is ) for v > 0, else v.
- Superconductor element, V( i ) = V_c ( |i| / Ic )^n sign( i ) + 1e-6 V_c i / Ic, V_c = Ec ℓ. Its current is an unknown of its own, as for voltage sources and switches, with the row v+ − v− − V( i_l ) − V'( i_l ) ( i − i_l ) = 0; i_l is the last current, at most doubled per pass above Ic.
  A conductance would be 1e12 S and more at zero current and would push the other terms of the node out of the matrix. The added resistance ( 1.7e-12 Ω for 60 A, 100 µV; 1e-6 of the voltage at Ic ) keeps two such elements in parallel from being singular at zero current. n < 1 is refused, n = 1 is a resistor.

- Resistors from 0 to 0.1 Ω carry their current as an unknown too, row v+ − v− − R i = 0. As a conductance 15 µΩ in series with a cold diode makes the matrix singular in double precision. `rlc_circuit` has 0.1 mΩ.

**Residual.** The currents of all other resistors, inductors and capacitors are computed from the voltage difference, not as difference of two large products.

**Solved** means, after at least one pass:
- at every node, ground included: |current sum| + sum of the errors of the diode laws ≤ 1e-15 A + sum of 1e-9 |i| over its elements. Error of the diode law: Is exp( v_l / Vt ) ( exp( d ) − 1 − d ), d = ( v − v_l ) / Vt, not solved for d > 30;
- superconductor element, and small resistor with its own law: |v − V( i )| ≤ V'( i_l ) ( 1e-9 |i| + 1e-15 A ) + 4 ε ( |v+| + |v−| );
- rows of voltage sources and closed switches: 1e-9 of their own voltages; open switch: the tolerance of its nodes.
If only the first condition fails and the sum stays below that tolerance + 4 ε |g| ( |v+| + |v−| ) of the elements at the node, the solve continues for three more passes and is then accepted: a stiff resistor at a high potential with a small current cannot do better.

Limits: a current below 1e-9 of the sum at its node is not resolved. Superconductor elements in parallel share the current by the added resistance where the power law is below it, and at a common potential far above V_c the split is uncertain by rounding ( Astra: 1.1 % for 64 A at 16 V ); their sum is exact.

Tests of the circuit alone in the sandbox ( `drv.cpp`, `drvs.cpp`, `drvn.cpp` ), 20 000 random cases each:
- diode, resistor, terminal pair at one node, against bisection: 1688 wrong voltages called solved by the second version, none now;
- superconductor element, resistor, terminal pair, against bisection: none wrong, 603 needed more than one call;
- networks of 3 to 5 nodes with diodes, resistors and superconductor elements, element laws and node balance evaluated independently at the saved state: none singular; deviation above 1e-8 in none of 19 996 ( 4975 without superconductor elements, 5468 grounded, 9553 ungrounded );
  4 never solved, each with several diodes and superconductor elements, in a cycle of the iteration, reported as *not solved yet*;
- 15 µΩ and cold diode in series, 1 A: 0.838156 V; 15 nΩ between two shunts of 89 MΩ: 1 V and 44.74 MΩ;
- weak shunts beside an ungrounded superconductor element ( 1 MΩ, 1 µA ): 1 V and 5e5 Ω; superconductor element and diode in series, 1 A from a cold start: 0.838141 V; n = 1 at zero current: Z = 1.66667e-6 Ω.

**Three results of the circuit solve.** *Solved*: the field gets exactly the circuit voltage that is saved. *Not solved yet*: finite, but 20 passes did not suffice; the field uses the present linearisation, corrected by its residual, and iterates on, and the step cannot be accepted.
*Failed*: singular or not finite, in a pass or in the final factorisation; all ranks reject the step, and the rollback of the step restores the circuit.

### Measurements

2D copper bar ( `tests/meshes/bar_in_air_tri3.msh` ), 100 A sine source at 25 Hz, 20 ms, field and circuit of equal order. Error = rms of the terminal voltage over 1 to 19.5 ms, relative to the coupled `bdf2` run at 0.02 ms.

| Run | Beside the bar | Present | Coupled |
|---|---|---|---|
| N | inductor 0.1 µH, `bdf2` | 1.95 / 0.46 / 0.17 / 0.08 % at 0.5 / 0.25 / 0.1 / 0.05 ms | 0.21 / 0.051 / 0.0073 / 0.0016 % |
| L | inductor 10 µH, `bdf2`, 0.5 ms | 1e46 A | 0.15 % |
| L | the same, coupled `bdf1` at 0.5 / 0.25 / 0.1 / 0.05 ms | not run | 0.73 / 0.35 / 0.14 / 0.07 % |
| R | resistor 20 mΩ, `bdf2` | 1e36 A at 0.5 ms, 1e50 A at 0.25 ms, 0.7 % at 0.05 ms | 0.07 % at 0.5 ms |
| D | diode Is 1 A, Vt 1 mV, 1 Ω | 673 A where 8 A is right ( 0.5 ms, halved to 0.25 ) | 0.09 % at 0.25 ms |
| S | switch opens at 5.01 ms, dump 10 mΩ | 1e17 A | bounded; 5.7 / 2.1 / 1.1 % at 0.5 / 0.1 / 0.05 ms, first order, since the switch acts at the first step end after its time |
| Q | switch opens, bar current moves into a diode Is 1e-14 A, Vt 26 mV, 10 Ω beside it | abort | runs at 0.5, 0.1 and 0.02 ms, no rejected step |
| U | 5 V source, switch opens, freewheel diode in series with 50 mΩ, nothing beside it | 1e33 A, then abort | runs at 0.5, 0.1 and 0.02 ms, no rejected step; current 5e-6 A after 0.1 ms, then blocked |
| T | superconductor element, Ic 60 A, n 20 | abort at 19.3 ms after 40 rejected attempts ( 0.1 and 0.02 ms ) | runs at 0.5, 0.1 and 0.02 ms, no rejected step |
| W | resistor 1 kΩ | 1e152 A, step cut without end | runs, 3 iterations per step |
| Y | as U, but the 50 mΩ on the source side of the diode | not run | runs, no rejected step; second version: 43 rejected attempts, stuck at 1.2 ms |
| X | current switches from a resistor to 1 mΩ + ( diode Is 1e-14 A beside 10 Ω ) | not run | runs, diode takes 94 A |
| V | inductor 10 µH, source is zero for the first 3 ms | abort in the first step, field residual 0 / 0 | runs |

Independent reference: the present scheme on run N at 0.05, 0.02 and 0.01 ms differs from the coupled run at 0.01 ms by 0.082, 0.033 and 0.016 %, so it converges linearly to the coupled result.
Current sum at the node, coupled: 1e-6 of the source amplitude, which is the number of digits in the output file.
Iterations per step are the same as today on the bar ( 3 ). First version: D, S, L on 1, 2 and 4 ranks and after a restart identical.
Second version: U and T on 1, 2 and 4 ranks, and restarted at 7 ms, differ by at most 6e-16 A and 1e-29 V.
Third version: all runs repeated, equal to the second to 5e-15 A; U, T, Y on 1, 2 and 4 ranks equal to 5e-15 A.

`tapestack_circuit` ( 3D, two terminal pairs, L 2.5 µH, C 100 F, superconductor ), first 10 ms, `bdf2`, errors against the coupled run at 0.1 ms:

| | Δt | current missing at the node | tape current | node voltage | Picard iterations | rejected steps |
|---|---|---|---|---|---|---|
| present | 0.5 ms | 24 % | 16.4 % | 26 % | 254 | 0 |
| coupled | 0.5 ms | 0.0004 % | 2.0 % | 6.7 % | 293 | 2 |
| present | 0.25 ms | 12 % | 6.8 % | 16 % | 724 | 1 |
| coupled | 0.25 ms | 0.0005 % | 0.44 % | 1.4 % | 541 | 1 |

`rlc_circuit` ( 3D, series circuit, so all currents are equal ), `bdf2`, 0.4 ms, at 8 ms: present 2978 A in the inductor and 3994 A in the resistor, coupled 3853 A in both; at 0.2 ms ( 8.2 ms ) 2932 / 3448 A and 3379 A. Coupled on 4 ranks identical to 1.

After a rejected step the runs of `tapestack_circuit` kept the shorter step, so the coupled errors at 0.5 and 0.25 ms contain parts at 0.125 ms and give no order. Coupled at 0.5 ms on 4 ranks: file identical to 1 rank. Both prototype versions give these numbers.
The rejections are those of the Picard iteration with the superconductor; both schemes have them.

Not settled: a current source connected to nothing but terminal pairs has no finite Z. The circuit matrix is singular and the run stops,
today at the first solve, with the prototype after the smallest step is reached. The same holds for a node that an open switch leaves without any other element.

## 3. Plan

- [x] **R1** `Circuit::linearize( I, U, Z )` in the interface and in `ElectricalCircuit`, with the three results of section 2. Member scratch, one factorisation for all pairs ( matrix right-hand side of `SUPERLU` ). All solves of the final factorisation are checked for failure and finite values. After *failed* the caller must roll the step back; no restore inside.
- [x] **R2** ( D4 ) Linearisation point in `Diode` ( mVl, volts ) and `Superconductor` ( mIl, amperes ), the current of the latter and of resistors below 0.1 Ω as unknown, residual and stopping rule of section 2 ( O2 ), n < 1 refused in both circuit factories. The point is set from the restored state after a rejected step and after a restart, and the element current is computed from it before the first use.
- [x] **R3** `SUPERLU` reports a singular matrix instead of aborting on a request of its own that only the circuit makes. The existing soft-fail switch is not used: the controller arms it for the field solvers, and with SuperLU only rank 0 would see the failure. The message with the pivot index is kept in the log.
- [x] **R4** ( D1, D2, D3 ) Controller: `impose_voltage_bcs` puts s Δt U on the right-hand side and returns the result; a new step after `compute_residual` adds the Z terms. Sites: head of `iterate_coupled` and of `iterate_magnetic`. A line-search trial assembles at the same committed state, so it reuses U and Z of the head and solves no circuit.
  With a circuit the result is broadcast at both heads before the next collective call; *failed* takes `reset_timestep( ResetReason::Circuit )` on all ranks; *not solved yet* keeps the residual test and the latch `mMagneticHitTarget` from passing, and thermal stall evidence is not counted. If the retries run out while the circuit is the reason, the message names the circuit, node or element and defect.
  The Z I term goes to the kept right-hand side only when Newton solves.
- [x] **R5** One mapping pair → abstract dof, built once and checked with `BELFEM_ERROR`: one free dof per pair, and every matrix entry of the block exists after allocation.
- [x] **R6** Matrix pattern: `SolverData` links the abstract dofs of the `CircuitVoltage` conditions with each other on the master. Decks without a circuit or with one pair keep their pattern.
- [x] **R7** The circuit solve at the start of a step goes; `set_timestep`, `shift`, `compute_MNA_matrix` stay. `Controller::solve_circuit` and its box go. The empty `mCircuitCurrentBCs` path stays as it is.
- [x] **R8** End of step: no further solve, since every accepted exit has assembled at the accepted currents; `compute_circuit_current` hands current and voltage to the pairs, an assertion compares the currents.
  `FEMTwoTerminals::shift_back` restores current and voltage of the accepted step.
- [x] **R9** The lag of the circuit current goes ( footer, warning, `Controller::circuit_lag` ). The restart file keeps its five sums, the two of the lag are written as zero and ignored, so old and new files load both ways.
- [x] **R10** Field residual 0 / 0 counts as converged only for the magnetic field of a deck with a circuit; every other field keeps its behaviour ( `test_ControllerTimestep.cpp` uses 0 / 0 to force a rejection ).
- [x] **R11** Tests. Done as `test_CircuitLinearize.cpp` and `test_CircuitCoupling.cpp`. Not written as listed: the bar with a diode, the comparison of L with a tenth of the step ( the law of L is checked per step instead ), the run that repeats the accepted steps of a rejected one.
  - Circuit alone, against bisection: diode beside a resistor with small Is and large current, from a blocked start; superconductor element beside a resistor, both signs, cold; blocked diode and resistor in both orders; two superconductor elements in parallel at 110 A of 2 × 60 A, n 20 and 40; ten diodes in parallel; Is 1e-33 A; a negative resistor between two sources; floating superconductor element at 0.1 Ic; the circuits at the end of section 2; element currents directly after a rejected step and after a restart; 1 µΩ with 10 µA at 1 V;
    singular circuit gives *failed*; Z against finite differences of U( I ). The last call returns the voltage that the circuit holds.
  - Bar: R against I = Is R / ( R + R_bar ); L against a run at a tenth of the step; U, T, V, Y run through; N second order; the terminal row at the end of a step, from the full matrices as for the reported voltage, equals U / length.
  - Linear bar with constant resistivity and linear circuit: one undamped Picard step ( ω = 1, `min iterations : 0` ) from a perturbed state meets the target at the next head, Δt and length not 1. For Newton the increment is computed through `DofManager` directly and compared
    with a dense solve, and the residual after the update must be at rounding level.
  - Two pairs that share a circuit path, Z_11 ≠ Z_22, unequal lengths, beside a prescribed current and a prescribed voltage, on 1, 2 and 4 ranks.
  - A replacement `Circuit` that returns *failed* or *not solved yet* on rank 0: common rejection on 4 ranks with a time limit; no acceptance with `min iterations : 0`, with a waived energy test and after a thermal stall.
  - Rejected step and retry against a run that takes the same accepted steps. Restart with diode and superconductor element; old file with a lag in it. Deck without a circuit: same matrix positions.
  - `test_TimeError.cpp` ( lag, failed circuit solve at the start of a step ) is adapted; its cases for restart, rejection and output stay.
- [x] **R12** Documents: circuit guide ( coupled solve, output timing, circuits without a finite Z, the leakage ), `doc/input_file_reference.md` and `doc/input_schema.yaml` ( `time error tolerance` no longer covers the lag ), literature Dular et al. 1999, Codex sweep.
- [x] **R13** Gates: all suites in both builds, MPI suites on 2 and 4 ranks, `tapestack_circuit` on 1 and 4 ranks, `rlc_circuit`; deliberate breaks: sign of Z, transposed block with unequal lengths, Δt or length missing, Z missing in the Jacobian, in the Newton right-hand side, Z added before the residual,
  diode law test omitted, ε term omitted, broadcast omitted ( stops at the time limit ), pattern omitted, *not solved yet* accepted.

Known limits, documented and not changed: the circuit elements integrate with their own order ( default 1 ), so `bdf2` in the field alone gives first order; a switch acts at the first step end after its time; the line search of a Newton trial sees the linearised circuit.

## 4. Open questions

- **O1** Results of every deck with a circuit change. Christian saw the size of the change in the numbers above; whether an example needs new reference values is checked in R13.
- **O2** Leakage of the diode, 1e-12 S. For: circuit simulators do the same ( ngspice, `gmin` 1e-12 S across each junction ); without it a blocked diode in series with the terminal leaves the circuit singular or without a solution for a field iterate with reverse current. Against ( Astra ): it changes the element law, at −5 V 5 pA instead of 10 fA,
  and gives a floating node a path to ground. Ruling Christian 2026-12-27: yes, fixed 1e-12 S, documented.
- **O3** Settled by the current as unknown: the added resistance shrinks to 1e-6 V_c / Ic. A restart file from an older version has one value less per superconductor element and per resistor below 0.1 Ω and is refused with the existing message ( of the examples: `rlc_circuit` ).

## 5. First jury round, 2026-12-27

All three confirm sign, Δt and 1 / length of the rows, the pattern change on the master alone, and that Z does not enter the converged result. Taken into the second version:

| Finding | By | Answer |
|---|---|---|
| A stop on the update accepts a circuit with 1 A missing ( cold superconductor element ) or an infinite voltage | all | node balance, R2 |
| The limit on the diode voltage fails from reverse bias and without a resistor beside the diode | Fable, Astra | linearisation voltage, R2; run U |
| Z I dilutes the residual and the energy floor | Fable, Astra | Z after the residual, R4 |
| A singular circuit aborts instead of rejecting | all | R1, R3 |
| A field trial can ask for a current outside the range of the circuit | Astra | *not solved yet*, R1, R4; run U |
| The solve after acceptance can fail and is superfluous | Fable, Astra | R8 |
| Terminal current of a rejected step stays in the pair | Astra, Grok | R8 |
| Element currents after a restart | Astra | R2 |
| Restart file needs five sums | all | R9 |
| Field residual 0 / 0 without excitation | Astra | reproduced ( run V ), R10 |
| Tests that a wrong coupling would pass | all | R11 |
| Missing matrix entry is written past the end without a message | all | R5 |

Not taken into this plan, older and independent of the coupling: suspicion that serial PETSc keeps the first matrix when Picard changes to Newton ( Astra, not reproduced ); the circuit output file is truncated at a restart, so the rows before it are lost ( seen );
both ends of an element on ground are not refused ( Astra ).

## 6. Second jury round, 2026-12-27

| Finding | By | Answer |
|---|---|---|
| A diode that is still closed passes the node balance | Fable, Astra | reproduced on the circuit alone, R2 |
| The node balance never passes because of rounding | Fable, Astra | reproduced ( run Y ), R2 |
| The soft-fail switch is armed for the field solvers, SuperLU as field solver would hang | Astra | confirmed in the source, R3 |
| Failure of the final factorisation unchecked; voltage for the field differs from the saved one; incomplete restore | Astra | R1 |
| Trial of the line search advances the circuit | Astra | R4, one site less |
| 0 / 0 rule changes decks without a circuit and an existing test | Astra, Grok | R10 |
| Latch of the magnetic target ignores the circuit; message of a circuit that is never solved | Fable, Astra | R4 |
| Superconductor: exponent overflow; slope bound not in the plan; law not satisfied at the saved voltage | Astra, Grok | voltage over current, section 2 |
| Tests that cannot be built or cannot fail | all | R11, R13 |
| Leakage changes the element law | Astra | O2 |

Closing check of the third version ( Astra ): reuse of U and Z in the line search, the SuperLU request, the final factorisation, the rollback and the 0 / 0 rule confirmed. Open points, all in the circuit solver, answered in the fourth version:
parallel superconductor elements ( section 2, O3 ), one tolerance shared by all elements of a node ( ten diodes ), diode with Is 1e-33 A, sign of a negative resistor in the ε term, own scales for source and switch rows, Z test without a slope bound, thermal stall while the circuit is unsolved.

Check of the fourth version ( Astra ): the points above confirmed as answered. New: the conductance of the superconductor element cancels weak shunts and a blocked diode in series ( wrong by 4.9 %, or singular ); wrong tangent for n = 1; element current after a rejected step off by 0.8 A of 33 A.
All three answered by the current as unknown. Not taken: diode with Is 1e-307 A, the exponential leaves the number range; the solve reports *failed*.

Check of the fifth version ( Astra ): current as unknown, matrix, signs, adjacency, restore and refusal of old restart files confirmed. New: small resistors have the same weakness ( singular, or impedance wrong by 25 % ), answered by the same means; common potential above parallel superconductor elements, documented as limit;
exponent above 600 is reported as *failed*, not capped; intermediate values are checked for being finite ( R1 ).

## 7. Code audit, 2026-12-27

Fable and Grok approve with changes, Astra rejects; all three confirm signs, scale, Δt, Newton and Picard increments, acceptance and the order of the MPI calls.

| Finding | By | Answer |
|---|---|---|
| `set_circuit( nullptr )`, called by the executable for every deck without a circuit, dereferences the pointer | all but Grok | guard; the test support now calls it like the executable |
| Ground is judged by the sum of the other rows, but with the tolerance of its own currents: circuits with an almost currentless ground are never accepted | Fable | allowance per element 4 ε ( G ( abs v+ + abs v- ) + abs i ); magnet circuit 13 of 40 currents unsolved without it, none with it ( model ) |
| 128 F beside 8 GΩ: 9.54 V accepted instead of 10 V | Astra | reproduced by Fable; needs conductances 1e15 apart; documented as limit |
| Two cancelling 16384 A sources beside 7e-13 A: a third of the voltage | Astra, second reading | reproduced with the compiled solver; error 0.07 % at a ratio of 1e13; documented as limit |
| Missing matrix entries are written to the spare slot in release | all | `BELFEM_ERROR` in `add_dof_coupling`; one pair links itself |
| U, Z infinite after the subtraction | Astra | *failed* |
| `load_state()` refuses on rank 0 only; a file without circuit state is accepted | Astra | caught, broadcast, refused on all ranks, the opening of the group included |
| Circuit time drifts by the subtraction after a rejected step, a switch acts one step late | Astra | time restored by assignment |
| Both ends of an element on one node: write outside the matrix or double graph entries | Astra, Grok, Fable | refused, terminal pairs excepted; a circuit with ground alone refused on all ranks |
| Overflow of the superconductor law far above Ic | Astra | ends as a law miss, never as accepted ( Fable, model ); left |

Left: voltages near 1e308 V that overflow with the scale 1 / length; a dump whose circuit time was edited by hand; memory failure inside SuperLU stops rank 0 only. Older and general: a processed mesh named in the deck keeps its terminals although the deck has changed ( warning only ), DR-226 ( 9 ).
The auditors called the `SUPERCONDUCTOR` case in `compute_jacobian_and_rhs` dead code; the compiler requires it ( `-Werror=switch` ).

## 8. Done when

DR-220 is struck when R1 to R13 are done and `time_error_of_reported_voltage.md` and this plan move to `todo/closed/`.
