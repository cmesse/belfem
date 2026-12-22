# Voltage of the first step after a start or restart

**Date:** 2026-12-12
**Purpose:** DR-210, found by Codex in the plan jury of DR-209: the first `U` after a restart lacks its
inductive part.
**Module:** `src/fem/kernel` (`Controller`, `DofManager`), `tests/fem`
**AIs involved:** Claude Opus 5.5 (plan, implementation, gates). Codex `gpt-6.3-astra`/high and Grok
`grok-4.7`/high on the plan and on the code.
**Status:** COMPLETE. DR-211 and DR-212 filed.
**Verification:** `make check` in a sandbox under `/tmp` (Blaze, release, all optional suites on): 19 of 19 suites pass. Two mutants
in a scratch debug build fail the new test. Serial only.
**Exchange:** `review_iv_first_voltage`

## Summary

`save_IV` computes `U = M ( mLHS - mLHS0 ) / dt + K mLHS`. In a new process both vectors are empty, and `finalize`
set `mLHS0 = mLHS`, so the first derivative was zero. `init_full_lhs` now fills `mLHS` from the fields
right after `shift_fields` in `initialize_timestep` and `initialize_magnetic`.

| case | U at 4 ms |
|---|---|
| five steps without a stop | 0.2204790669 |
| dump at 3 ms, restart, before | 0.2146062656 |
| dump at 3 ms, restart, after | equal to 1e-9 |
| variant: dof values instead of fields | 0.4577 |

## Why the fields

After a restart the free dofs are seeded, the fixed ones are not. The fields hold both, because every solve
writes all dofs back. The lookup goes through `Dof::field_index()`; the plan had `dof_fields()( type_id )`, which is
wrong where an edge carries two dofs (both auditors).

A step accepted without a solve leaves the fields of fixed dofs one step behind (Codex). It needs
`min iterations : 0`; the default is 2. Accepted.

## Consequence

The first row of `iv_results.csv` and the first `U_` global of every cold run change: they now contain the
step from the initial fields. The solution does not change.

## Filed

DR-212: the first test mesh had no line elements on the copper boundary. The run converged with the copper uncoupled
from the air. DR-211 comes from the session "Cohomologies 2": pyramid shape functions are not continuous across
triangular faces.
