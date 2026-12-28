# The lumped circuit and the magnetic field are solved with the same terminal currents

**Date:** 2026-12-28
**Purpose:** DR-220, part 2: implicit coupling of circuit and field; DR-220 struck.
**Module:** `src/circuit`, `src/fem/kernel` ( `Controller`, `SolverData` ), `src/numerics/sources`, `src/sparse` ( `SUPERLU` ), `tests/circuit`, `tests/fem`
**AIs involved:** Claude Opus 5.6 ( prototype, plan, code, runs ). Plan jury ( two rounds ) and code jury, blind: Fable ( Claude agent ), Codex `gpt-6.3-astra`/high,
Grok `grok-4.7`/high. Three further plan checks by Astra; the fixes after the code jury read by Fable and Astra. Language: `gpt-6.1-terra` and `gpt-6-luna`/medium.
**Status:** Done, DR-220 struck. Not pushed.
**Verification:** Sandbox `/tmp/belfem_coating`, release/Blaze and debug/Armadillo: all 21 suites pass in both builds, the MPI suites on 2 and 4 ranks. 34 of 35 deliberate
breaks are caught, two of them only after the full run ( below ). Runs: `rlc_circuit`, `tapestack_circuit` on 1 and 4 ranks, one 2D deck without a circuit.
**Literature References:** Dular et al. 1999 ( natural coupling of circuit and H-formulation )
**Exchange:** `tmp/ai_exchange/circuit_*.md`. Plan: `todo/closed/implicit_circuit_coupling.md`.

## Summary

The circuit was solved once per step with the terminal currents of the step before. It is now linearised around the present terminal currents at every field
iteration, U = V_0 − Z I; the block Δt Z enters the rows of the terminal currents and links the terminals of one circuit in the matrix. A step is accepted only if
the circuit is solved too. Superconductor elements and resistors below 0.1 Ω carry their current as an unknown, a diode has a leakage of 1e-12 S ( ruling Christian ).

| Example | Before | Now |
|---|---|---|
| `rlc_circuit`, 0.4 ms, series currents at 8 ms | L 2978 A, R 3994 A | 3852.75 A in L, C and R |
| `tapestack_circuit`, BDF2, 0.5 ms: worst current missing at the node | 24 % | 0.0004 % |
| same: rms error of tape current / node voltage against 0.1 ms, coupled | 16 % / 26 % | 2.0 % / 6.7 % |
| same: field iterations to 10 ms | 254 | 293 |

Output on 1 and 4 ranks is identical. The 2D deck without a circuit agrees with part 1 to rounding ( 0 on one rank, at most 2e-11 on 4 ranks and with BDF5 ).

## What changes for users

- Results of every deck with a circuit change.
- Refused: a restart file without circuit state or of another circuit ( so also older files with superconductor elements or resistors below 0.1 Ω ), an element with both
  ends on one node ( terminal pairs excepted ), a circuit with ground alone, a superconductor exponent below 1.
- Three old tests that built shorted elements became one test that expects the refusal.

## What the juries found

Plan: Astra rejected five versions, from the third on for the circuit solver alone, each time with a real error. Code: Fable and Grok approve with changes, Astra reject. The
table is in section 7 of the plan. The worst was mine: the executable calls `set_circuit( nullptr )` for a deck without a circuit, and the first version dereferenced it; no
test called it that way. Fable approved the fixes. Astra rejected again for a current 2e16 times smaller than its neighbours: 0.25 instead of 0.75 V, reproduced; at 1e13 the
error is 0.07 %. Christian: document it as a limit, fix three small points, commit.

## What the breaks found

In the full run three breaks passed unnoticed. The refusal of a restart on rank 0 only needs the debug build on 4 ranks and hangs there. The correction of the voltage while the
circuit is pending had no test; without it the first call is off by 3.9e-4 V instead of 3.7e-5 V, accepted states are not affected; test added. "Terminals not linked in the matrix"
stays unnoticed, because the test meshes have these entries anyway; `add_dof_coupling` stops if one is missing.

## Left on purpose

- The time error of the circuit itself has no estimate. The shipped `tapestack_circuit` ( BDF1, first 10 ms ) is off by 11 % in voltage and warns ( 6.1 % ). With BDF2 at 0.5 ms it is
  off by 6.7 % and does **not** warn: the estimate of 1.7 % sees the field only, as the text of the warning says.
- Parts of a circuit that hang on ground by a conductance 1e15 times smaller than their neighbours, and currents 1e16 times smaller: documented.
- Voltages near 1e308 V; a dump with a circuit time edited by hand; a memory failure inside SuperLU stops rank 0 only.
- A processed mesh named in the deck keeps the terminals of its build: DR-226 ( 9 ), now with the circuit case.
