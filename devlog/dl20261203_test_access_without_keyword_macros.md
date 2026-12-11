# Gas tests: access to non-public members without redefining keywords

**Date:** 2026-12-03
**Purpose:** Twelve test files of the gas tables and gas models reached non-public members with
`#define private public` and `#define protected public`. The macros are gone; the tests go through one friend
struct per module.
**Module:** `src/physics/gastables`, `src/physics/gasmodels`, `tests/physics/gastables`, `tests/physics/gasmodels`
**AIs involved:** Claude Fable 5.2 (plan, implementation, checks); Codex `gpt-6.1-terra`/high and Grok
`grok-4.7`/high (plan jury, code jury)
**Plan:** `todo/test_access_without_keyword_macros.md` (complete)

## Why

A translation unit that includes a standard library header must not define a macro named like a keyword (C++17
[macro.names]); the tests did so ahead of `typedefs.hpp`, which includes `<string>` and others. Where the macros
reached a class definition, the test also saw other tokens for that class than the library was compiled with
([basic.def.odr]).

## What changed

- `gastables::TestAccess` and `gasmodels::TestAccess` are forward-declared in seven headers and befriended by
  `GasData`, `RefGas`, `HeatPoly`, `TransportPoly`, `EoS_Cubic`, `Helmholtz` and `Gas` (the last with the qualified
  name, because `Gas` is `belfem::Gas`). No library class gained a public member.
- The structs are defined in `tests/physics/gastables/GT_TestAccess.hpp` and
  `tests/physics/gasmodels/GM_TestAccess.hpp`: static inline functions that return a reference to the member or
  forward the call.
- The twelve test files lost their macro lines; each member access goes through the struct, or through a public
  accessor where one returns the same value (`T_min()`, `T_max()`, `RefGas::M()`, `Gas::component()`).
  `HeatPoly::enthalpy_constant()` and `entropy_constant()` return the member times `Rm` and were not used; the
  thermo test reads the stored members.
- The gas model tests gained the gas table test directory as include directory.

## Decisions (user)

- All twelve files, not a subset.
- Friend declarations, not public accessors and not derived probe classes.

## Jury

Plan round: both seats *revise*, 13 findings, all confirmed (plan §6). The ones that would not have compiled or would
have changed a value: an unqualified friend inside `Gas` names another type; a second friend in `RefGas` would have
put a gas model name into a gas table header; the `Rm`-scaled getters.
Code round: no defect in the rewrite. Accepted and stated in the friend comment: the installed headers befriend a
struct the library never defines, so client code that defines it reaches every member of those classes (plan §7).

## Evidence

| Gate | Result |
|---|---|
| grep for the macro lines in `src`, `tests`, `examples` | empty |
| outcomes per test name before and after, `test_gastables` and `test_gasmodels`, Armadillo and Blaze, debug and release | identical in all four: 22 cases; 72 run plus 5 disabled |
| warnings | none that the tree before the change does not give (one, in `cl_GM_EoS_Hydrogen.cpp`, unchanged) |
| test diff read line by line | macro lines, includes and access rewrites only; no assertion, reference value, tolerance or `DISABLED_` prefix changed |
| each of the seven friend lines removed in turn | every test file that includes the access header of that module fails with an access error |
| `make check` in a sandbox tree (Blaze, release) | all suites pass |
| `scripts/check_comments.py` on the touched files | no block |

Found by the sandbox build and fixed before the gates: tests that open both namespaces need the qualified
`gasmodels::TestAccess`.

## Not done

- The disabled tests `DISABLED_Cubic_Departure` and `DISABLED_Cubic_State` stay disabled; they compile.
- Their `reinterpret_cast` from `EoS *` to `EoS_Cubic *` is as it was.
