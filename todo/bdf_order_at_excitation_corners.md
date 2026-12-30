# BDF: lower order after a corner of the excitation

**Date:** 2026-12-29
**Purpose:** Keep BDF2 to BDF5 from differentiating across a known corner of a source.
**Module:** fem/iwg, fem/kernel, numerics/sources, circuit
**Status:** plan jury: Astra, Grok, Fable approve with changes; folded in below. D3 ruled by Christian: short steps, with a switch. Second plan round on D3, D8, D9: approve with changes, folded in.
Owed before coding: exact block check for D8, the comparison runs. No source edited. Separate from, and after, `closed/bdf5_order_drop_at_jumps.md`.

## Defect

A BDF formula of order p uses p earlier states. If the imposed current has a corner between them, the derivative is wrong until
the corner has left the stencil. `examples/gantry` ( bdf5, 0.5 s steps, ramp ends at 9.99 s ): the sum of I·U, relative to 10 s, is
-1.26, +1.43, -0.84, +0.20 at 10.5 to 12 s instead of about 0. The BDF5 derivative of the ramp alone gives -1.29, +1.45, -0.87, +0.21.
State and saved fields are affected less; how much on an HTS deck is not measured.

## Evidence so far

| Claim | Rung |
|---|---|
| Multistep methods need a restart at a discontinuity of a low derivative | Gear 1980; Hairer et al. 1993, §II.6; SUNDIALS usage notes; ngspice `dctran.c` ( order 1, step cut to 0.1 ) |
| Order 1 removes the swings of the imposed part | computed on the gantry step sequence ( Fable ), linear slab ( Claude ) |
| Landing on 9.99 s costs 62 to 65 steps instead of 37, because the save point 10 s follows after 0.01 s | replica of the controller, no rejections ( Fable ) |
| Loss after the corner of a ramp-hold: today -5.3 %, cap +8.2 % ( n = 25 ); slope reversal +11.1 % and +1.6 %. First order in the step. Against the exact integral +1.0 % and +14.5 %: part of today's good figure is a cancellation with the trapezoid | nonlinear 1D slab, two independent versions ( Fable, twice ). Not confirmed on a deck |
| Loss error after the corner, worst / mean of 20 cases ( 5 positions, hold and reversal, n = 25 and 40 ): today 14.7 / 6.7 %, B 15.9 / 7.8 %, G 2.3 / 0.9 %. State error 3.4e-2, 3.3e-2, 2.5e-3. G costs 4.6 steps per corner; triangle with 10 steps per half period +46 % | same slab ( Fable ) |
| One short step and then the full step does not lower the loss error ( mean 4.2 %, worst 11 % ) | same slab ( Fable ) |
| G needs the loss summed over all steps: from save points only its worst error is 14.7 % | same slab ( Fable ) |

## Design

- **D1 Order cap.** A step starting at or after a corner may use only states that do not lie before the corner:
  order ≤ 1 + number of earlier steps that start at or after the corner. The order is the minimum of startup ramp, BDF5 jump rule and cap.
- **D2 No state.** The cap follows from the clock, the step history and the deck. Rejection, save point and warm restart need nothing extra.
  The step count is not set to 0: the loader refuses such a dump.
  The start times come from the accepted clock of the equation ( `mTime0`, `mTime02` ) minus the step history, with a slack of at least
  `gTimestepGridSlack`. The cap is computed again on every attempt, before the header is printed.
- **D3 Short steps after a corner** ( ruling 2026-12-29, with a switch ). With `adapt timestep : true`:
  - A step ends on the corner. Target of `divide_timestep`: the earliest of next corner, save point and end time. A corner within the slack of
    another target merges with it; without `save every` the slack is relative to the step.
  - The next step has order 1 and a tenth of the wanted step, not below `minimum timestep`. It is exempt from the limit of twice the last
    step, because order 1 reads no ratio. Then the existing limit in `divide_timestep` gives the doubling until the wanted step is back.
  - Landing step and short steps leave the wanted step as it is: neither the cut to twice the step taken nor growth.
  - Doubling only while fewer than half of the allowed iterations are used; otherwise the wanted step becomes the step taken.
  - A rejection ends the recovery: today's halving and hold apply, no second tenth.
  - A warm restart inside the recovery keeps today's caps, so its step sizes differ. Documented; the orders stay right.
  - A clamped tenth ( wanted step near the minimum ) is reported once.
- **D8 Order at growing steps.** A jump rule for BDF3 and BDF4, independent of the switch.
  Proved bounds for arbitrary sequences: BDF3 1.6, BDF4 1.25; the constants in the code lie slightly below, as with BDF5.
  Orders after a jump: 2, 2, then 3 and 2, 3, 3, then 4; above the doubling limit 1, 2, 3 and 1, 2, 3, 4. The hard-coded 4 in
  `bdf5_order_after_jump` becomes K-1; with 2, 3 for BDF3 the block check fails.
  Computed part exact, none failed, all negative controls rejected ( Fable, 2026-12-29 ). It covers startup, nested jumps and the corner cap;
  the step after a corner may have any size. The argument around it is by hand; second reader Astra:
  sound; the repairs of the text are in, also for BDF5 ( `bdf5_repairs.md` ).
  Published sufficient bounds are 1.501 and 1.101 ( Wang & Ruuth 2008 ). Text and forms: `tmp/ai_exchange/dr227/bdf34/`, durable home owed.
  The ratio 5/4 of the save grid then counts as a jump for BDF4.
  This changes bdf3 and bdf4 decks without corners ( startup, save grid, after a rejection ) and replaces the statement of
  `bdf5_order_drop_at_jumps.md` that only BDF5 changes. No shipped deck uses bdf3 or bdf4.
- **D9 Switch.** `resolve corners : true | false` in the `timestep` section, default true. With false, and with `adapt timestep : false`, only D1 and D8 act.
  An explicit `true` beside `adapt timestep : false` is refused with a message.
  Then the step containing the corner keeps its order and its end node has a wrong
  derivative, from +0.95 of the ramp slope ( corner just before the node, `gantry` ) to -1.24 ( just after a node ). The guide says so.
- **D4 Known corners:** ramp ( offset, offset + period ), triangle ( T/4 + k·T/2 - phase/omega ); the latest one over all sources of the
  equation, field conditions included. The ramp uses t - offset, the periodic family t + phase/omega.
  Not covered: jumps of the value ( square, sawtooth, switches; O4 ), `userdefined`, diodes, a steep sigmoid. The guide says so.
- **D10 Loss sum.** BELFEM writes the loss rate `dotQ` only at save points; no sum exists. From saved points alone the loss after a corner stays up
  to 14.7 % wrong. New mesh global: sum of Δt·dotQ over the accepted steps, added in `finalize`, kept in the restart file.
- **D7 Thermal equation:** its own sources only. Joule heat follows the magnetic solution, whose corner a thermal substep cannot recover.
- **D5 Scope:** BDF2 to BDF5; the thermal equation with its own clock. Circuit inductors and capacitors have their own history and are
  of order 1 by default; higher orders there are O2.
- **D6 Time-error estimate:** steps whose stencil contains a corner are left out and counted.

## Open

- **O4** Jumps of the value: the step containing the jump must itself be of order 1, otherwise the sum of U·dt is 1.5 to 2.3 times too large. Own round.
- **O5** Ramp of period 0 returns 0·∞ at its start ( older ): refuse it at setup.
- **O2** Circuit elements of order above 1: same cap, or documented limit.
- **O3** `userdefined`: a deck key with the corner times, only if a user needs it.

## Steps

- [ ] R1 `SourceFunction`: last corner at or before a time ( all ranks, no allocation ); rounding of the clock counts as reached
- [ ] R2 Ramp and triangle sources of the circuit from rank 0 to all ranks at setup
- [ ] R3 `IWG_Timestep`: the cap in `next_order()`; the controller sets the last corner per step and equation
- [ ] R4 `StepHistory`: D6
- [ ] R4b D10, with a restart test and 1, 2 and 4 ranks
- [ ] R4a Landing and short steps in `divide_timestep`, `grow_timestep` and the controller; D8 in `IWG_Timestep`; key D9 with schema
- [ ] R5 `gantry`, one HTS ramp-hold with losses, one triangle: old, cap only, and the variant of O1, against a run about eight times finer
      with the corner on the save grid. Loss over a fixed window after the corner with the same rule on the same save points, relative to
      the loss of the cycle; the first five save points; sum of U·dt against L·ΔI; steps, rejections, iterations
- [ ] R6 Guides, `doc/input_file_reference.md` and `doc/input_schema.yaml`

## Gate and falsifiers

1. Bar with a ramp and hold, bdf2 to bdf5, corner on, just before and just after a save point: U = R·I + L·dI/dt at every step that starts at or
   after the corner, and the known error at the node that ends the corner step. Order and polynomial degree recover exactly.
2. Piecewise linear input: exact derivative at all nodes after the corner, also after a rejection, with a warm restart at each of the next
   five steps, with thermal substeps, on 1, 2 and 4 ranks.
3. Take out: the cap, one step of the count, each of the three places in the controller, the thermal clock, the rounding rule, the sign of the
   phase, one source of several. Each must turn a test red.
4. A deck without corners and with bdf1, bdf2 or bdf5 must give bitwise the same steps and results; with `resolve corners : false` the step
   sizes are today's in every scheme; also `adapt timestep : false`, empty ranks and the omitted steps of D6.
5. Exact list of steps, orders and wanted step after a corner: on, one rounding unit beside and inside the slack of a save point; two close
   corners; rejection of the short step; `minimum timestep`; many iterations.
6. Order table of BDF3 and BDF4 on both sides of each limit; six doublings in a row stay bounded with the rule and grow without it.
7. Take out: landing, the tenth, the frozen wanted step, each limit, the default of the key. Each must turn a test red.
8. R5 also with a quarter instead of a tenth, one bdf4 run, and the loss as D10 sums it.
