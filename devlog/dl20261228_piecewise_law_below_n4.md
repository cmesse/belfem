# The piecewise resistivity law is continuous for n below 4

**Date:** 2026-12-28
**Purpose:** remove the jump that stalled `tapestack3d_quench` near 89 K
**Module:** `src/physics/materials`
**AIs involved:** Claude (Opus 5.6). Plan and code jury: Fable, `gpt-6.3-astra` high, `grok-4.7` high; comment sweep `gpt-6.1-terra` medium
**Verification:** `tapestack3d_quench` from 6.75 s to 438 K; all suites in Release/Blaze and Debug/Armadillo, the MPI programs
on 2 and 4 ranks ( 2026-12-30 ), together with the open `bdf5` and thermal step changes
**Exchange:** `piecewise_law_below_n4`, `piecewise_law_sweep`

## Summary

Between J1 = Jc 10^(2.5/n) and J3 = J1 (rho_n/rho_1)^(1/3), `resistivity type : piecewise` joined the power law to the
normal state by a Bezier curve that is a function of J only for n >= 4. Below that the resistivity stepped to rho_n at
J3; at the stalled point of the quench run ( 89.21 K, n = 3.16 ) from 45 % to 100 %. One integration point crossed the
step back and forth, Newton cycled and the time step collapsed. The table `sp-ap.hdf5` falls below n = 4 from about 88 K.

Christian ruled for the fixed slope: for n - 1 < `mNff` ( 3 ) the blend is rho = rho_1 (J/J1)^3, the line that the Bezier
curve becomes at n = 4. It reaches rho_n at the same J3 as before. n >= 4 takes the old statements.

## What landed

One helper, `piecewise_fixed_slope`, and a branch before J2 is formed in 8 value, 8 dJ and 2 dT overloads. This also
removes the overflow of J2 near n = 1. dT is -(1 + 3) rho dln(J1)/dT, without rho_n; dB stays zero in the blend, as in the
Bezier curve. `resistivity_laws.md` no longer sends decks with small n to `riva`, except where n is floored to 1.

The quench run `tapestack3d_quench`, restarted at 6.75 s with the new law, passes the point where it stalled: 92.6 K at
6.765 s, 101 K at 6.778 s, 438 K at 6.9125 s, where I stopped it. 237 steps, 7 rejected, smallest step 15 us. The step grows
again above 93 K. The floor `minimum timestep : 0.1 ns` was never reached and stays in the deck.

What stays: kinks of the slope at J1 and J3 for n < 4, a jump of dT at n = 4 where n depends on T, the drop to rho_n at J1
if rho_1 > rho_n, and the ill-conditioned coefficient near n = 7.

## What the juries changed

All seats confirmed the formulas and approved both rounds with changes. Plan: Jc and n that depend on T in the dT test,
overloads that need `jc_custom` and `n_custom`, n close to 1. Code: the first test compared the law with itself and let an
exponent of 3.1, a law that ignores the defect, and a branch in the wrong regime pass; it now compares all sixteen
overloads with the closed form in three regimes. Four sentences in the documents promised too much.

## Files Updated

`powerlaws.hpp`, `cl_Material.{hpp,cpp}`, `test_MaterialDerivatives.cpp`, `resistivity_laws.md`, module `README.md`,
`input_file_reference.md`, `input_schema.yaml`, `todo/closed/piecewise_law_below_n4.md`
