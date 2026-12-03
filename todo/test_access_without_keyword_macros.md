# Gas tests: access to non-public members without redefining keywords

**Date:** 2026-12-03
**Purpose:** Twelve test files reach non-public members with `#define private public` and
`#define protected public` around their includes. A translation unit that includes a standard library header must not define a macro
named like a keyword (C++17 [macro.names]). Where the macros reach a class definition, the test also sees other
tokens for that class than the library was compiled with, which the one-definition rule forbids ([basic.def.odr]).
The macros go; the tests reach what they need through one friend struct per module.
**Module:** `src/physics/gastables`, `src/physics/gasmodels`, `tests/physics/gastables`, `tests/physics/gasmodels`
**AIs involved:** Claude Fable 5.2 (plan)
**AIs involved (jury):** Codex `gpt-6.1-terra`/high, Grok `grok-4.7`/high (plan round 1: both *revise*)
**Status:** ✅ COMPLETE (2026-12-03): the macro lines are gone from all twelve files; seven classes befriend one test struct per module. Evidence: identical test outcomes by name on four build variants, each friend line mutated, `make check` in a sandbox tree. Plan and code jury reconciled (§6, §7).

> **Scope guards:**
> - No test changes what it checks: same reference values, same tolerances, same enabled/disabled state.
> - No new public member in any library class. The headers gain forward declarations and friend lines only.
> - No change to `friend void deriv_test` in `cl_GM_Helmholtz.hpp`; it is the precedent, not part of this change.

---

## 1. Current State

`grep -rnE "define +(private|protected)" src tests examples` finds twelve files, all under `tests/physics`.
With the macro lines removed, the compiler reports these accesses (sandbox build, GCC, both test targets):

| Test file | Non-public member used | Declared in |
|---|---|---|
| `gastables/cl_GT_InputData.cpp` | `GasData::set_label` (protected) | `cl_GT_GasData.hpp` |
| `gastables/cl_GT_InputThermo.cpp` | `RefGas::mHeatPolys`; `HeatPoly::mCoefficients`, `mTmin`, `mTmax`, `mEnthalpyConstant`, `mEntropyConstant` | `cl_GT_RefGas.hpp`, `cl_GT_HeatPoly.hpp` |
| `gastables/cl_GT_InputTransport.cpp` | `RefGas::mViscosityPolys`, `mConductivityPolys`; `TransportPoly::mCoefficients`, `mTmin`, `mTmax` | `cl_GT_RefGas.hpp`, `cl_GT_TransportPoly.hpp` |
| `gastables/cl_GT_HeatPoly.cpp` | `RefGas::mHeatPolys` | |
| `gastables/cl_GT_RefGas.cpp` | `RefGas::mHeatPolys`, `mViscosityPolys`, `mConductivityPolys`; `TransportPoly::mCoefficients` | |
| `gastables/cl_GT_RefGas_Consistency.cpp` | `RefGas::mData` | |
| `gasmodels/cl_GM_EoS_Cubic_Departure.cpp` | `EoS_Cubic::a`, `dadT` (private) | `cl_GM_EoS_Cubic.hpp` |
| `gasmodels/cl_GM_EoS_Cubic_State.cpp` | `EoS_Cubic::a` | |
| `gasmodels/cl_GM_EoS_Hydrogen_Vapor.cpp` | `Helmholtz::pi_vap`, `dpvap_dT` (protected) | `cl_GM_Helmholtz.hpp` |
| `gasmodels/cl_GM_EoS_Methane_Vapor.cpp` | `Helmholtz::pi_vap`, `dpvap_dT` | |
| `gasmodels/cl_GM_EoS_Oxygen_Vapor.cpp` | `EoS_Oxygen::pi_vap` (protected override), `Helmholtz::dpvap_dT` | `cl_GM_EoS_Oxygen.hpp` |
| `gasmodels/cl_GM_Gas_Transport_Species.cpp` | `Gas::mComponents`, `mTransportSpecies`, `mWorkMatrix`, `mWorkTemperature` (protected, written), `Gas::transport_fractions` (private); `RefGas::mHaveConductivity` (written) | `cl_Gas.hpp`, `cl_GT_RefGas.hpp` |

`T_min()` and `T_max()` are public on both polynomial classes already; the tests that read `mTmin`/`mTmax` switch
to them and need no friend for it. `RefGas::mData.M()` has the public equivalent `RefGas::M()`
(`cl_GT_RefGas.hpp:813-816`), and `Gas::mComponents( k )` the public `Gas::component( k )` (`cl_Gas.hpp:1480`).
The public `HeatPoly::enthalpy_constant()` and `entropy_constant()` are **not** equivalents: they return the member
times `constant::Rm` (`cl_GT_HeatPoly.cpp:140-166`), and the thermo test compares the raw members; those two stay
on the friend path.

**Bottom line:** eight library classes are involved; for three of the uses a public accessor exists already.

## 2. Design

- Two structs, declared but not defined in the library:
  `belfem::gastables::TestAccess` and `belfem::gasmodels::TestAccess`. Each affected header forward-declares the
  struct of its module and carries one friend line in the class. Classes inside the struct's namespace write
  `friend struct TestAccess ;`. `Gas` is `belfem::Gas`, outside `belfem::gasmodels`, and writes
  `friend struct gasmodels::TestAccess ;` after a forward declaration in that namespace.
  `gastables::RefGas` befriends only the struct of its own module: the transport test of `Gas` clears
  `mHaveConductivity` through `gastables::TestAccess`, so no gastables header names a gasmodels type.
  `tests/physics/gasmodels/CMakeLists.txt` gains the gastables test directory as include directory.
- The definitions live with the tests, one header per test directory:
  `tests/physics/gastables/GT_TestAccess.hpp` and `tests/physics/gasmodels/GM_TestAccess.hpp`. Each is a struct of
  `static inline` functions that return a reference to the member or forward the call, for example
  `static Cell< HeatPoly * > & heat_polys( RefGas & aGas ) { return aGas.mHeatPolys ; }` and
  `static real a( const EoS_Cubic & aEoS, const real T ) { return aEoS.a( T ) ; }`.
  Every test file of an executable includes the same header, so the definitions in its translation units are
  token-identical, as the one-definition rule requires for a class defined in several translation units.
- `pi_vap` is virtual; the access function takes a `const Helmholtz &` and makes the unqualified call
  `aEoS.pi_vap( aT )`, which dispatches to the oxygen override, so `EoS_Oxygen` needs no friend line. A qualified
  `Helmholtz::pi_vap` would test the wrong polynomial.
- Signatures follow the members: `mCoefficients` is `const Vector< real >` and comes back as
  `const Vector< real > &` from a `const HeatPoly &` or `const TransportPoly &`; `mTransportSpecies` as
  `Cell< index_t > &`, `mWorkTemperature` as `real &`, `mWorkMatrix` as `Matrix< real > &` (the test writes the
  first two). The test headers are framework code: arguments carry the `a` prefix (`aT`, `aGas`).
- The test files drop the four macro lines and replace each member access by the access function. Nothing else in
  them changes.

Rejected, by the user's ruling: public const accessors (new public API for the benefit of tests) and derived probe
classes with using-declarations (cannot reach members of objects the library constructs itself).

A library header that names a test struct costs one forward declaration and one friend line per class; a build
without tests never sees a definition and needs none.

## 3. Steps

- [x] R1 Forward declarations and friend lines in `cl_GT_GasData.hpp`, `cl_GT_RefGas.hpp`, `cl_GT_HeatPoly.hpp`,
      `cl_GT_TransportPoly.hpp`, `cl_GM_EoS_Cubic.hpp`, `cl_GM_Helmholtz.hpp`, `cl_Gas.hpp` (there: `struct TestAccess ;`
      in the forward-declaration block of `namespace gasmodels`, `:41-46`, and the qualified friend line).
- [x] R2 `GT_TestAccess.hpp`, `GM_TestAccess.hpp`.
- [x] R3 The twelve test files: macro lines out, accesses through the structs or the existing public accessors.
- [x] R4 Gates (§4).
- [x] R5 Devlog, index lines, this file's status.

## 4. Gates

| Gate | Passes if |
|---|---|
| G1 grep | `grep -rnE "define +(private|protected)" src tests examples` is empty |
| G2 build | `test_gastables` and `test_gasmodels` build with no warning that the tree before the change does not give, Armadillo and Blaze, debug and release |
| G3 tests | the same tests pass, fail or are disabled as before the change, by name, in all four variants |
| G4 outcomes | the gtest XML of both suites before and after lists the same test names with the same results |
| G4b diff review | every changed test line is a macro line, an include, or a member access rewritten to the access function or a public accessor; no assertion, reference value, tolerance or `DISABLED_` prefix changes (checked by reading `git diff -U0 tests/`) |
| G5 mutation | each friend line removed in turn: the build fails with an access error in a test that uses that class |
| G6 `make check` | passes in a sandbox tree |
| G7 `scripts/check_comments.py` on the touched paths | no block |

## 5. Open Points

- O1 The disabled tests `GASMODELS.DISABLED_Cubic_Departure` and `GASMODELS.DISABLED_Cubic_State` stay disabled; this change must still compile them (both call the private `a`).
- O2 Whether the layout of a class as seen by the test differed from the library's under the macros (access
  specifiers may reorder members across access sections only in theory; no mainstream ABI does) is not examined;
  the change removes the question.

## 6. Plan Jury Round 1 (2026-12-03), Reconciled

Record: `tmp/ai_exchange/test_access_without_keyword_macros.md`. Each finding was re-read at the cited lines. C = confirmed.

| # | Finding | By | Verdict | Amendment |
|---|---|---|---|---|
| A1 | An unqualified friend inside `belfem::Gas` names `belfem::TestAccess`, not the gasmodels struct | Codex, Grok | C | qualified friend after a forward declaration (§2, R1) |
| A2 | "RefGas befriends both" needs a forward declaration of a gasmodels type in a gastables header and inverts the layering | Grok | C | second friend dropped; the transport test calls `gastables::TestAccess` (§2) |
| A3 | `enthalpy_constant()`/`entropy_constant()` scale by `Rm`; substituting them changes reference values while compiling | Grok | C | substitution forbidden in §1 |
| A4 | "one definition in the program" is wrong: token-identical definitions per translation unit | Codex, Grok | C | §2 reworded |
| A5 | The layout claim of the purpose paragraph overreaches | Codex, Grok | C | purpose reworded: [macro.names] and [basic.def.odr] |
| A6 | `Gas::component( k )` is public | Grok | C | §1; the count is three |
| A7 | Accessor signatures: const coefficients, writable transport cache | Grok | C | §2 |
| A8 | G4 compares outcomes, not assertions | Codex | C | G4 renamed, G4b diff review added |
| A9 | G5 with one friend line proves one friend line | Codex, Grok | C | each friend line mutated in turn |
| A10 | G2 "zero warnings" has no baseline | Grok | C | no new warnings against the tree before the change |
| A11 | The oxygen vapor call must stay unqualified | Grok | C | §2 |
| A12 | O1 names one of two disabled tests | Grok | C | O1 |
| A13 | Test-header arguments need the `a` prefix | Grok | C | §2 |

## 7. Code Jury Round 1 (2026-12-03), Reconciled

Record: `tmp/ai_exchange/review_test_access_without_keyword_macros.md`.

| # | Finding | By | Verdict | Action |
|---|---|---|---|---|
| C1 | `GT_TestAccess.hpp` and `GM_TestAccess.hpp` are untracked; a commit of the tracked diff alone would not compile | Codex | C | both files are part of the commit |
| C2 | The installed headers befriend a struct the library never defines: a client that defines `gastables::TestAccess` or `gasmodels::TestAccess` reaches every member of the befriending classes, and a second definition inside one test executable is an ODR violation without a diagnostic. The friend comment said "defined by the unit tests only", which no build step enforces | Grok | C | inherent to the ruled mechanism (friend declarations); access control is not a security boundary. The comment now states the consequence. Accepted, reported to the user |
| C3 | The disabled cubic tests reach `EoS_Cubic` through `reinterpret_cast` | Grok | C, pre-existing | not part of this change |
