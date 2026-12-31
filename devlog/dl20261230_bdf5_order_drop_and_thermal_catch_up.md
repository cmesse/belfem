# BDF5 lowers its order at a jump; the thermal equation always catches up

**Date:** 2026-12-30
**Purpose:** `bdf5` provably zero stable for every step sequence ( DR-227 ); a segregated magnetic step below 1 ps no longer skips the thermal equation
**Module:** fem/iwg ( `IWG_Timestep` ), fem/kernel ( `Controller`, `fn_FEM_timestep_control.hpp` ), executables
**AIs involved:** Claude Opus 5.6; proof by Fable 5.2; plan jury and code jury each with Fable 5.2, `gpt-6.3-astra` high, `grok-4.7` high; comment sweeps `gpt-6.3-astra` and `gpt-6.1-terra` medium
**Status:** committed to `devel` in two commits, not pushed; rulings by Christian 2026-12-29 ( change the controller; thermal step in this round ) and 2026-12-30 ( commit both )
**Verification:** all suites pass in both builds ( Release/Blaze, Debug/Armadillo ), the MPI programs on 2 and 4 ranks; nine deliberate breaks of the order rule are each caught by at least two tests; the thermal fix alone, without the rule: 60 time tests, `femmpi` and `femtimempi` on 2 and 4 ranks, both builds
**Literature References:** Hairer, Nørsett & Wanner 1993, Eq. III.5.21 and Table 5.1
**Exchange:** `review_bdf5_order_drop*`, `review_bdf5_code*`, `review_thermal_catch_up*`, `review_thermal_clock`

**Correction, 2026-12-31:** the runs called Debug/Armadillo here used a build that had fallen back to Release/Blaze ( the CMake cache in
`/tmp` had been deleted, the reconfigure took the defaults ). So this text shows one configuration only. A real Debug/Armadillo build,
settings checked, later passed all 21 test programs on `d571776` plus the tied side coating ( `7421d40` ), the MPI ones on 2 and 4 ranks. This commit alone was not
repeated in it.

## Summary

A step more than 1.104 times as long as the one before is a jump. BDF5 runs it at order 2 and the next three steps at orders 3, 4, 4;
if the step more than doubles, at orders 1, 2, 3, 4. Step sizes are chosen as before. With this rule a perturbation of the stored
states stays bounded for y' = 0 on every sequence of step sizes. For the old rule neither a proof nor a counterexample is known: a
step can be twice its predecessor at a save point or after a rejection, while the order stayed at 5.

The driver ended the thermal catch-up at a distance of 1e-12 s, so a shorter magnetic step skipped the thermal equation. It now
asks `Controller::thermal_is_behind()`. The old tolerance had also hidden rounding remainders of the clock, which would have cost an
extra solve and a jump of the step ratio; `land_substep` takes such a remainder together with the last sub-step.

## The proof

Computed parts in exact integers: 33 619 751 inequalities for ratios up to 1.1044, 491 328 boxes for a jump of 1.1 to 2.00001 and
the three steps after it, none failed. The argument around them is by hand. Three seats read it and repaired it: the rule needs an
upper limit for a jump ( with ratio 4 at every step the first version stayed at order 2 and grew by 16/9 per step ), and blocks cut
short by a new jump and steps of order 1 had not been treated. Text, checkers and data: `controls/timestep/bdf5_jump/` of the
cohomologies repository ( 28d2aa9, not pushed ). A small part of both checks was repeated from that folder.

Not covered: accuracy at the lowered orders, stiff decay, rounding, the BDF of the circuit elements. BDF3 and BDF4 keep their
behaviour and are not proved for all decks; the same rule would work with limits 1.6 and 1.25 ( `proof_bdf34.md` ).

## Old rule against new rule

Error against the old rule with half the `maximum timestep`:

| Deck | Steps old / new | Voltage error old / new |
|---|---|---|
| `gantry`, up to 9 s | 46 / 51 ( whole run ) | 0.07 / 0.21 mV |
| `gantry`, 10 to 12 s, after the corner of the ramp | | 60 / 60 mV |
| `tapestack2d_racetrack`, peak 582 mV | 408 / 483, rejected 32 / 40 | 0.05 / 0.22 mV |
| `tape_with_contact_and_defect` | same | identical to 1e-8 |

The rule costs steps and a little accuracy; what it buys is the proof. The 60 mV after a corner is a separate matter: the
multistep formula reads states from before the corner ( `todo/bdf_order_at_excitation_corners.md`, next ).

## Open Questions

- Restart of the order after a corner of the excitation, with short steps ( ruled, not started ).
- From about an hour of simulated time, a step at the default floor of 1e-10 s is too short for the clock to divide into sub-steps;
  the thermal equation then takes the whole step at once.
