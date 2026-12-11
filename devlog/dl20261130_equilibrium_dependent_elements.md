# Elements that only occur together give one balance in the equilibrium

**Date:** 2026-11-30
**Purpose:** the element-potential equilibrium stopped with a singular system when the species taking part held two
elements in fixed proportion (water as the only carrier of H and O; carbon absent from a feed). Step R3 of the repair
plan; Christian decided it comes before the routing of all-gas lists (relayed).
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, `cl_Gas.hpp`), `tests/physics/gasmodels`
**AIs involved:** Claude (change, tests); code jury: Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high
**Status:** committed (Christian, relayed); code jury reconciled, the changed tests and bound not audited again;
`make check` owed
**Plan:** `todo/gas_equilibrium_limits.md` (R3)

## What changed

* Before the iteration the independent element columns are chosen over every species that can take part, gas and
  condensed candidates, by Gram-Schmidt with a relative tolerance of 1e-8. Only those balances enter the system; all
  balances still enter the convergence test. With independent columns the system is the same as before.
* A feed whose amounts do not match the proportions the species hold fixed (a dropped balance violated by more than
  1e-10 of the largest element) is an error saying so. This is the linear condition only: a feed that would need a
  negative amount of some species fails later, in the iteration.
* The other routine (all-gas and ionised lists) now stops on a dependent list with a message that names the cause,
  where it stopped inside the linear solver.

## Measured

Out of tree, Armadillo and Blaze, on d2c4352:

* Gas-model tests: 55 passed on both, among them a reaction with a dropped balance (`2 OH` and `H2O2`) against the
  equilibrium condition written out. Broken copies, each red: columns chosen from the gas species only; no column
  dropped; formability not checked; no message in the other routine.
* Condensed lists with independent columns give the same numbers as before.
* With the routing of all-gas lists applied on top (not committed), at 300, 600, 1200, 2000, 4000 K, 1 bar, against
  the routine all-gas lists use today:

| list, feed | result |
|---|---|
| `N2, H2O, CO, C`: N2, H2O | same |
| `N2, H2O, CO, CH4`: N2, H2O | same |
| `CO2, N2, NO, H2`: CO2 | same |
| `H2O, Ar, OH, H, CO`: H2O, Ar | within 1e-10 from 1200 K; error at 300 and 600 K (today: error at 300 only) |
| `H2O, OH, H, N2`: H2O, N2 | within 1e-10 from 1200 K; error at 300 and 600 K (today: none) |
| `N2, H2O`: both | solved at all five (today: error) |

The remaining errors are numerical, not structural: the list separates H from O only through radicals, whose amounts
at low temperature are below the round-off of the element amounts. A hydrogen-oxygen list that holds H2 and O2 shows it
too, in a narrow band of feeds near stoichiometry at 300 K and below (`todo/gas_equilibrium_singular.md`). Christian decided (relayed) that this case is cured in the solver before any routing.

## Audit

Both approve with changes; the selection, the zero multipliers of the dropped balances and every later use of them
held. Applied: the formability bound set to the iteration's balance bound (was ten times looser); the message and this
record narrowed to the linear condition; a test with a reaction and a dropped balance; the old routine's message tested
on an ionised list, which stays on it after the routing, with an independent ionised list that must solve; the
one-element call checks every fraction.

## Not covered

A condensed candidate within its data range that makes the columns independent while it is absent still gives a
singular system, as before:
`CO2, N2, C(gr)` fed CO2 and N2, `CH4, N2, C(gr)` fed CH4 and N2. `make check`.
