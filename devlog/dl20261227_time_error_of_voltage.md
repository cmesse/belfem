# The reported voltage uses the time derivative of the scheme, and the run estimates its time error

**Date:** 2026-12-27
**Purpose:** DR-220, part 1: right voltage formula, error estimate with a warning, warning for the lag of the circuit, restart with another scheme.
**Module:** `src/fem/kernel` ( `Controller`, `StepHistory`, `DofManager` ), `src/fem/iwg` ( `IWG_Timestep` ), `tests/fem`
**AIs involved:** Claude Opus 5.6 ( measurements, plan, code, runs ). Two plan juries and two code juries, blind: Fable ( Claude agent ), Codex
`gpt-6.3-astra`/high, Grok `grok-4.7`/high. Three further checks of the repairs, the first with a comment sweep: `gpt-6.3-astra`/high. Language: `gpt-6-luna`/medium.
**Status:** Part 1 done. DR-220 stays open for the coupled circuit solve ( R2b ).
**Verification:** Sandbox `/tmp/belfem_coating`, release/Blaze and debug/Armadillo. The full run passed except for the `fem` suites: an assertion of a new test was wrong ( it asked for a longer last step, BDF5 after a restart takes a shorter one ), and the 4-rank suite ran into its limit of 300 s. After the correction of the tests, with no change to `src/`: `fem`, `femmpi` and the new `femtimempi` pass in both builds, the last two on 2 and 4 ranks. All 15 deliberate breaks of the last version are caught, the unbroken control passes. Program runs on the 2D tape at 0.5 ms ( BDF1, 2, 3, 5 ): steps, iteration counts and currents identical to the old code; restarts BDF1 to 2 and BDF2 to 4 run through, the second climbs over order 3.
**Literature References:** Hairer et al. 1993, §III.5 ( leading error of a BDF step as a divided difference )
**Exchange:** `tmp/ai_exchange/review_time_error*.md`. Plan: `todo/time_error_of_reported_voltage.md`.

## Summary

`save_IV` built dq/dt from the last two states, whatever `scheme` was set. The solved fields had the order of the scheme, the voltage in
`iv_results.csv` did not. It now uses the weights of the step ( `IWG_Timestep::rate_weights` ). On a 2D tape with a 50 Hz sine at 0.5 ms the rms error of
the voltage falls from 7.9 % to 0.6 % ( BDF2 ) and 0.24 % ( BDF3 ); currents and iteration counts are those of the old code, and BDF1 is unchanged.

Per accepted step of order p the controller compares the derivatives of order p+1 and p in the mass norm and sums over the run. Above
`time error tolerance` ( new key, 5 % ) the run ends with a warning that names `maximum timestep` and `scheme`. The same limit applies to the change of the
terminal currents during a step, since the circuit is solved with those of the step before. Nothing here controls the step.

## Rulings ( Christian )

- Warn above 5 %, do not limit the step. A restart whose scheme needs more history than the file holds climbs from the order the file allows.
- Circuit: couple it implicitly, prototype first. That is part 2.
- The reading of second-order unknowns after a restart is fixed here, not only registered.

## What the juries found

Astra rejected three versions, each time with defects the other two seats had not weighted. They were regressions, not design faults:

- A rank without elements kept the order of an earlier step and would have entered a collective assembly alone. With that rule put back, four ranks hang.
- A `bdf1` run continued with `bdf2` crashed; a file with too few states could pass zeros or unfilled memory as a state. The loader now counts the levels that
  were read and have the right length.
- A step accepted without a solve kept the old imposed current in the fields, so the output and the heating saw the wrong value. The fixed values are
  now written and distributed before the first assembly.
- `DofData::init_dof_values` compared the dof type with the position of the field. With two dofs per edge and face, the second edge dof and both face dofs were
  never read back after a restart or a rejected step. Older than this work and not reachable today, because a new order-2 h-φ mesh stops at setup.
- A release MPI test that provoked a refusal ended all ranks. Refusals are tested in the serial program only.

The extrapolation of the circuit current, part of the first plan, was dropped: all three seats found it unstable.

## Carried

- R2b. For an inductor beside the tape larger than the tape's own inductance the present coupling is unstable ( calculated, not run ).
- Restart files of older versions can contain deeper states of an earlier run at a higher order; the loader cannot tell them from valid ones.
- New row DR-228: a thermal `dirichlet` condition on a sideset crashes at setup.
