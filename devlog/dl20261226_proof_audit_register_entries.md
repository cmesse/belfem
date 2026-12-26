# Register entries from the audit of the cohomology proofs

**Date:** 2026-12-26
**Purpose:** file the code findings of the proof audit that no open row carried, and correct six register sentences the proofs contradict
**Module:** todo/debt_register.md ( homology, mesh periodicity, fem/maxwell, fem/kernel )

## What was done

The Lean proofs of the cut pipeline ( review campaign, own repository, not part of BELFEM ) were audited in
full: 80 Lean files in 12 groups, each read blind by Fable 5.2, Codex `gpt-6.3-astra` ( high ) and Grok
`grok-4.7` ( high ), then every cited line opened again by a fourth read per group. No false or empty
theorem. The audit's Part B compared the model with the C++ and with this register. Register only; no
source file was changed.

| Row | Change |
|---|---|
| DR-207 | new items ( 15 ) periodicity factory, ( 16 ) boundary conditions and input groups, ( 17 ) `BeltedTree`, ( 18 ) `CutData`, ( 19 ) second order behind the order guard; ( 3 ) "3D only" struck; ( 5 ) quadrilaterals counted, 6 of 18 patterns pass; ( 13 ) the sentence on the pruning theorem carries its premises |
| DR-208 | new items ( 7 ) generators summed over a copy of the cell map, ( 8 ) no test of the delivered pairing, ( 9 ) inputs on both period planes, ( 10 ) completion rows depend on the raw basis, ( 11 ) `int` without overflow test, ( 12 ) five smaller ones; ( 1 ) reach wider; ( 2 ) the fallback is not valid on a symmetry plane, and the remedy is incomplete |
| DR-213 | the opening no longer cites the removed flag; ( f ) the pure-metal gate of the wall is commented out, ( g ) gauge term |
| DR-29 | "production-reachable" struck: the abort is excluded for the driver model on starts without periodicity; open on periodic starts and for plain `pCocombine` |
| DR-227 | new row: 0/0 residual on a zero step, BDF5 searched and not certified, the user text on step growth |

## Evidence

Reviewed, not verified: nothing was run in BELFEM. Read by this session: the map copy ( with a test of
its own: a copy of a `std::unordered_map` keeps the order with the SCLS `g++` in 35 of 35 cases and with
Apple clang and libc++ in 0 of 35 ), the Smith factor in the recombination, the commented gate of the
coating, the erase in `BeltedTree`, the residual of DR-227 ( 1 ). The rest rests on the three readers and
the fourth read.

## Not filed here

The thin `EF_HEX8` weight ( the estimated volume as integration weight on every flagged element ) is
already item G4 of the open plan `todo/tet10_face_function_orientation.md` of the session that works on
DR-224; DR-224 was left to that session.

## Cost

36 blind reads, 12 verification reads, about five hours of wall time; the register edit about one hour.
