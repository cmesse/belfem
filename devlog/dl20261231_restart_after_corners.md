# BDF restarts after a corner of the excitation

**Date:** 2026-12-31
**Purpose:** no BDF formula differentiates across a known corner of a source; short steps after it; the loss summed over time
**Module:** fem/iwg ( `IWG_Timestep` ), fem/kernel ( `Controller`, `StepHistory`, `fn_FEM_timestep_control.hpp` ), numerics/sources, circuit
**AIs involved:** Claude Opus 5.6; plan and code jury Fable, `gpt-6.3-astra` high, `grok-4.7` high, several rounds each; last changes read by Fable only; comment and language sweeps `gpt-6.1-terra` medium
**Status:** committed to `devel`, not pushed; rulings by Christian 2026-12-29 ( short steps, with a switch ) and 2026-12-31 ( commit )
**Verification:** all 21 test programs pass in Release/Blaze and Debug/Armadillo, the MPI ones on 2 and 4 ranks ( some after a repeat, the machine was loaded ). Afterwards one comment changed and one test got stricter; the 37 step control tests passed again in both builds
**Literature References:** Gear 1980; Hairer, Nørsett & Wanner 1993, §II.6; Wang & Ruuth 2008
**Exchange:** `review_corner_restart*`, `corner_plan*`, `corner_code*`, `corner_after_audit.diff`

**Correction, 2026-12-31:** the runs called Debug/Armadillo here used a build that had fallen back to Release/Blaze ( the CMake cache in
`/tmp` had been deleted, the reconfigure took the defaults ). So this text shows one configuration only. A real Debug/Armadillo build,
settings checked, later passed all 21 test programs on `d571776` plus the tied side coating ( `7421d40` ), the MPI ones on 2 and 4 ranks. This commit alone was not
repeated in it.

## Summary

- **Order.** After a corner of a `ramp` or `triangle` no scheme uses a state from before it. The corners of all sources, circuit and
  boundary conditions, limit the magnetic and the thermal equation. Also with `adapt timestep : false` and `resolve corners : false`.
- **Steps.** With `adapt timestep`, a step ends on the corner, the next is a tenth of the wanted step, then the steps double up to
  min( wanted step, `save every` ). Key `resolve corners`, default true; `true` beside `adapt timestep : false` is refused.
- **`bdf3`, `bdf4`** lower their order at a jump like `bdf5`, limits 1.599 and 1.249. Proof: `controls/timestep/bdf5_jump/proof_bdf34.md`
  of the cohomologies repository; computed part exact, argument by hand, second reader Astra.
- **`Q`**, a mesh global: loss summed over every accepted step, in J, kept in the restart file. `Q` and `dotQ` are refused as terminal labels.
- The time error estimate leaves out steps whose states lie on both sides of a corner and reports their number.

## Results

`gantry`, `bdf5`, largest error of 464 coil voltages against steps of 50 ms; peak 78 mV, ramp ends at 9.99 s:

| Rule | Steps | up to 9.6 s | 10 s | later |
|---|---|---|---|---|
| before | 51 | 2.6 mV | 22 mV | 32 mV |
| order only | 51 | 2.6 mV | 22 mV | 0.05 mV |
| order and short steps | 57 | 2.6 mV | 0.02 mV | 0.01 mV |

The 2.6 mV are at the first saved time. A small superconductor bar, ramp and hold and triangle, bdf1 to bdf5, against 50 times shorter
steps: largest voltage error 238 / 165 / 2.6 % of the peak, loss error 30 / 8 / 2.9 %; 4 to 6 more steps for the ramp, 3 to 17 for the triangle.

## What the juries changed

- Earlier versions could lose a save point beside a corner; one rule,
  `reaches_save_point`, now decides on saving. A list of 63 combinations of interval, offset and step pins it.
- Corners of all sources limit both equations; the plan had only the sources of the equation itself.
- The end rule alone gives up to 15 % too much loss, the average alone 6 to 11 % too little for `bdf1`; `Q` uses the first for steps of
  order 1 and the second otherwise.
- My first restart test expected doubling after every restart. The doubling state is not in the restart file: after a restart the
  steps grow by the normal factor. More steps, no state from before the corner, same bound on the step ratio.

## Known limits

- Not detected: jumps of the value ( `square`, `sawtooth`, switches ), `userdefined`, diodes, steep sigmoids. A step with a jump of the
  value would have to be of order 1 itself.
- Circuit elements of order above 1 have their own history and no such limit.
- `T_max` and `T_bulk` can still be overwritten by a terminal label ( older ).
- A ramp of period 0 returns 0 times infinity at its start ( older ).
- With `adapt timestep : false` the rounding of the clock can exceed the tolerance after several hundred thousand steps; the order then
  drops one step late.
- The list of deliberate breaks in the plan was not run as a whole.
- The comparisons used one deck and one small bar; no run on a large superconductor deck.

## Files Updated

`src/circuit/`, `src/numerics/sources/`, `src/fem/iwg/cl_IWG_Timestep.hpp`, `src/fem/kernel/`, `src/fem/maxwell/cl_MaxwellFactory.cpp`, the tests in
`tests/fem` and `tests/circuit`, `doc/input_file_reference.md`, `doc/input_schema.yaml`, four guides, `todo/closed/bdf_order_at_excitation_corners.md`
