# The controlled transfer test of DR-213 runs: free walls rise with the width, tied walls fall; the row stays open

**Date:** 2026-12-22
**Purpose:** Build the test DR-213 asks for: a defined current from one half of the tape to the other, three wall widths,
one step history.
**Module:** `tests/fem` ( `SideCoating.TransferVoltageAgainstWidth` ), `tests/meshes/tape_between_leads_tet4.*`
**AIs involved:** Claude Opus 5.6 ( deck, test ). Jury, blind: Codex `gpt-6.3-astra`/high, Grok `grok-4.7`/high, Fable
( Claude agent, effort not recorded ).
**Status:** Test committed. DR-213 stays open for ( b ), ( d ) and the default of the switch.
**Verification:** `test_fem` in release/Blaze and debug/Armadillo in a sandbox ( `/tmp/belfem_coating`, volatile ).
**Exchange:** `tmp/ai_exchange/review_side_coating_transfer.md`, `…_codex.md`, `…_grok.md`

## Summary

A cut imposes the total current of a tape, so no condition sets the current of one half. The geometry can: the tape lies
between two copper leads that fill the height of a periodic box, and 1 A goes from lead to lead. The field is h_z, about
±I/(2L) in the two air regions and 0 in the buffer, so the inner values of each wall are 1, 0, 0, 1 of the air value and its
loss is known before the run. No fit: ΔU = ρ I/(2L) · Δloss, ρ from the material.

| width | free: loss, share in copper at the buffer, U | tied: loss, share, U |
|---|---|---|
| 5 µm | 0.42915, 0.138, 19.689 µV | 3.03333, 1, 22.627 µV |
| 10 µm | 0.63824, 0.353, 19.924 µV | 1.76667, 1, 21.198 µV |
| 20 µm | 0.81731, 0.577, 20.126 µV | 1.38333, 1, 20.765 µV |

Stack 20 / 1 / 20 µm, 77 K, copper RRR 50, 212 nodes. The five voltage differences give ρ = 2.2563e-9 Ω m, the material 2.26e-9;
a mesh with 1308 nodes gives 2.2565e-9. This confirms the row and shows that the tie repairs the trend. The leads take about
19.2 µV.

With free walls the rest of the current runs along the outer face, which the free edges make a perfect conductor. My first
statement, that all current must cross the walls in copper, holds for tied walls only ( Astra, Fable ).

Against the continuum with the same inner profile ( 3.0262, 1.7341, 1.2426 ) the tied element is 0.2, 1.9 and 11 % too high. Its
loss w/30 + 43/(3w) has its minimum at 20.7 µm, so "falls with the width" is shown for these widths only.

## The jury

All three: approve the test with changes, do not close the row. All recomputed the six losses. Confirmed and applied: a run of
NaN voltages passed ( Astra ); the split between the walls is now asserted ( Fable ), as is the current in the copper ( Astra ) and
the settled voltage; the tolerance comment gave the field as reason, but the metal law returns ρ(T) below 1 mT
( `cl_Material_Metal.cpp`, `rho_kohler` ). The changes were not read again.

The test cannot see: a loss that is the same in all cases, ( b ), ( d ), and more than one rank.

## Open in DR-213

- ( b ) Along a rim the upper and the lower face of the buffer carry independent values, so current can enter the buffer's side
  face without loss. Candidate: the two values are equal at a coated rim.
- ( d ) `compute_h_side_connector` applies edge functions to the node potentials of a buffer master. Candidate: −∇φ. This deck cannot
  measure the effect, the field of its buffer is zero at any current.
- The default of the switch ( Christian ), after ( b ) and ( d ).
