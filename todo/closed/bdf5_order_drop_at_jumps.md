# BDF5: a lower order at a step that jumps

**Date:** 2026-12-29
**Purpose:** make `bdf5` provably zero stable for every deck: the controller keeps its step sizes, the scheme lowers its order where a step is much longer than the one before
**Module:** fem/iwg ( `IWG_Timestep` ), fem/kernel ( `Controller::adjust_timestep`, `fn_FEM_timestep_control.hpp` )
**Status:** DONE 2026-12-30, all steps, see `devlog/dl20261230_bdf5_order_drop_and_thermal_catch_up.md`. Plan and code audited by three blind seats ( Fable, gpt-6.3-astra high, grok-4.7 high ). Belonged to DR-227 ( 2 ).

## 1. Facts

- F1. BDF5 is zero stable for every sequence of ratios in ( 0, 1.1044 ]: exact check of 33 619 751 inequalities, none failed. The same forms fail at 1.111.
- F2. A step can be up to twice its predecessor when fewer steps fit the way to a save point, after a rejection and after a very short step. For today's rule neither a proof nor a counterexample is known.
- F3. With orders 2, 3, 4, 4 from the jump on and then 5, the block at least halves the energy: exact check of 491 328 boxes for a jump in [ 1.1, 2.00001 ] and three ratios in ( 0, 1.1044 ].
- F4. Proof text and checkers: `controls/timestep/bdf5_jump/proof.md` of the cohomologies repository, §8.3 and §10; read by three seats, their repairs are in the text.
- F5. An order-p step reads the step sizes `mDeltaTime`, `mH( 0 .. p-2 )`, that is p - 1 ratios.

## 2. The rule

With r_1 the ratio of the coming step to the last one, r_2 the ratio before it, and so on: let p be the order of today's ramp. Only if the scheme is `bdf5`: let j be the smallest index in 1 .. p - 1 with r_j > G. If there is none, the order is p, otherwise min( j + 1, 4 ). If that step more than doubles, the order is j instead.

- D1. Stateless: the order is a function of `mDeltaTime`, `mH` and `mStepCount`. Rejected steps, savepoints, restart files and thermal sub-steps need nothing new, each equation sees its own ratios. It goes into `ramped_order()`, the only place that decides the order.
- D2. G = 1.104, a little below the checked 1.1044, so that rounding of the ratio cannot matter. The upper limit is a doubled step plus the slack of the grid division, `gTimestepRatioMax * ( 1 + 2 gTimestepGridSlack )`; every doubling by the controller stays below it, and it lies inside the checked range up to 2.00001. No literal of its own ( Christian, 2026-12-29 ).
- D3. The growth limit must not follow the lowered order: `adjust_timestep` asks for `order_pending() + 1`, which gives 1.4 after a drop to order 2; that step would be a jump again, and the order would stay at 2 while the step grows. It uses the order of the startup ramp instead, still plus one and capped at the order of the scheme. Step sizes are then those of today for the same iteration counts.
- D4. Ratios above the upper limit occur for thermal sub-steps ( coupling factor; a full sub-step after a short remainder can be of any ratio ) and with `adapt timestep : false`. F3 does not cover them. Order 1 at such a step makes the newest difference zero for y' = 0, and orders 2, 3, 4 after it read zeros only, so the block ends with zero energy.
- D5. Startup: the ramp lets the first steps grow by 1.5, 1.4 and 1.2. Under the rule these are jumps, so the ramp becomes some steps longer. Today's growth stays: over the eleven shipped `bdf5` decks, without rejections, it gives 139 steps below order 5 against 187 with growth by 1.1 from the first step ( Fable, `c_startup.py` ), and no step size changes.
- D6. `bdf3` and `bdf4` keep today's behaviour; the guides say that they are not proved for all decks.
- D7. The log header names the order of the magnetic equation. In a segregated run the thermal equation has not been shifted at that point, and the maximum over both hides a drop.
- D8. Circuit elements integrate with their own variable-step BDF ( `src/numerics/ode/cl_BDF.cpp` ). The rule and the proof cover the field equations only; the guide says so.

## 3. Steps

- [x] **R1** proof: second reading of §8.3 of the proof text with D1, D2, D4 ( mixed blocks, startup, restart in the middle of a block, a new jump inside a block ). Read by three seats, argument holds. Added to the text: the order-1 case and mixed blocks; W defined at step boundaries with the entry energy kept through the first three steps; products that start inside a block; the norm bound 18.2 at 2.00001 ( 18.13 by Astra, 18.07 by Fable ).
- [x] **R2** `fn_FEM_timestep_control.hpp`: constant G and a free function `limit_bdf5_order( aOrder, aDeltaTime, aH )`; unit tests on its own.
- [x] **R3** `IWG_Timestep::ramped_order()` uses it; a second getter gives the order of the ramp alone; `adjust_timestep` uses that one.
- [x] **R4** tests: ( a ) table of ratio sequences against orders, written from the block description and not from the formula: j = 1 .. 4 on both sides of both limits, ramp order 1 .. 5, two jumps, unused `mH` slots zero or huge; ( b ) the unstable word 2, 121/200, 2, 11/10, 121/200, 2, 121/200 repeated: the products grow with order 5 alone and stay bounded with the rule; further words, because this one passes with wrong rules: constant 1.5, constant 4, ( 1.104, 1.104, 1.104, 4 ), ( 1.104, 4, 4 ), ( 2, 2, 4 ); ( c ) reset, savepoint and restart in the middle of a block give the same orders as the run without them, for the same accepted steps, a jump at j = 4 included; ( d ) the next growth after a drop is 1.1 once the ramp has ended, and 1.5, 1.4, 1.2 during it; ( e ) thermal sub-steps with a changed coupling factor; ( f ) on 1, 2 and 4 ranks every rank has the same order, a rank without elements included; ( g ) `bdf2` to `bdf4` unchanged; ( h ) polynomials up to the active order are exact during a block and not one degree higher. Existing tests with ratios above G get admissible ratios for the full order: `test_BdfTimestepMethod.cpp` ( `VariableStepIsExactOnPolynomials`, `WeightsAndDefectAreExactOnPolynomials`, `RoundTripMatchesUninterruptedRun` ); `test_TimeError.cpp` to be run.
- [x] **R5** deliberate breaks for every part of the rule.
- [x] **R6** runs, old against new: `gantry`, `tapestack2d_racetrack`, `tape_with_contact_and_defect`: steps, rejections, iterations, currents, loss; difference compared with that of a run with half the `maximum timestep`.
- [x] **R7** documents: `timestepping_strategy.md` ( §2, §3.2 ), `bdf_timestepping_theory.md` §5 with the corrected reading of Table 5.1 ( for orders 3 to 5 the bounds are two-sided ), input reference and schema for `scheme`; proof text and checkers to a durable place. Language sweep.
- [x] **R8** gates: all suites in both builds, MPI on 1, 2 and 4 ranks; result to Christian.

## 4. Risks

- The lower order after a save point costs accuracy where the solution is smooth. R6 measures it.
- The energy estimate and the voltage use the active order ( `order_pending()`, `rate_weights` ); both already handle the ramp.
- `order_pending()` between `shift_fields()` and the setting of `delta_time` sees ratio 1. Every caller must come after it.

- [x] **R9** ( own commit; Christian 2026-12-29: in this round ) the driver ended the thermal catch-up at a distance of 1e-12 s, so a segregated magnetic step below 1 ps skipped the thermal equation. The loop now asks `Controller::thermal_is_behind()`; the last sub-step already lands exactly on the magnetic time. The tolerance had also hidden rounding remainders of the clock ( Fable, Astra ): at t = 3600 s, 1 us in 7 sub-steps leaves 4.5e-13 s, an eighth solve and a jump in the ratios. `land_substep` therefore lands if less than 1.5 sub-steps remain, since the way is always a whole number of them, and takes the whole way if a sub-step is below 100 units of the clock; without the latter the loop might not end and the sub-steps would not add up to the way. Tests: a step of 0.5 ps with restart; five cases of `land_substep`. Second reading by Fable: approve; 2 million replayed states, no violation. Known: from about an hour of simulated time, a step at the default floor of 1e-10 s is below the bound for factors of 2 and more, and a retry after a thermal rejection there can take the whole rest of the way.

## 5. Definition of done

R1 to R8 done, DR-227 ( 2 ) reworded: proved for `bdf5` with the changed rule. DR-227 is struck only if nothing else in the row is open.
