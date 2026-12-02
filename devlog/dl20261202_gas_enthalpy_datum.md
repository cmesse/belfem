# Gas enthalpy datum: H(298.15 K) = ΔHf, so dh = T ds holds along equilibrium isobars

**Date:** 2026-12-02
**Purpose:** `Gas::h` of a mixture whose composition changes was inconsistent with `Gas::s` and with the chemical
equilibrium. The RefGas factory now anchors every species on the standard datum, and the flow solvers scale their
energy residual by a datum-free quantity.
**Module:** `src/physics/gastables`, `src/physics/gasmodels`, `tests/physics/gas*`
**AIs involved:** Claude (finding, plan, implementation, probes); plan jury and code jury: Codex `gpt-6.1-terra`/high
and Grok `grok-4.7`/high; Codex `gpt-6-luna`/medium (language sweep of the usage guide)
**Status:** committed to `devel`; `make check` not run (gas suites only, see Verification)
**Verification:** `test_gastables` 22/22 and `test_gasmodels` 69/69 on Armadillo release, Armadillo debug, Blaze
release, Blaze debug (scratch trees, gas test targets only). New consistency test red before the change, green after;
new zero-total-enthalpy flow test red with the anchor change alone, green with the energy scale.
**Plan:** `todo/closed/gas_enthalpy_datum.md`
**Exchange:** `tmp/ai_exchange/review_gas_enthalpy_datum.md`

## What prompted it

An equilibrium-air property table built in a nonfree module (31 species with ions) failed its entropy gate: the table's
s, integrated from its own h, differed from `Gas::s` by up to 2.9e-3. A probe showed the same difference between `Gas::s` and ∫ dh/T of `Gas::h`
along equilibrium isobars, with no table involved: 2e-8 below 1000 K, then jumps of 1e-3 at the O2 step, 2e-3 at N2,
more at ionisation. Christian ruled: fix the gas model before the release, then regenerate the table.

## Cause

`RefGas::H` used a hybrid datum: the factory shifted every species so that H(298.15) = ΔHf + [H(298.15) − H(0)], that
is H(0 K) = ΔHf (`cl_GT_RefGas.cpp:237`). `Gas::Gibbs()` and `Gas::Hf()` form H − H_ref() + ΔHf with
H_ref() = H(298.15), which is the standard enthalpy, and the entropy is absolute. Per species the two data differ by
δ_i = H_i(298.15) − H_i(0) (N2 8670, O2 8680, O 6725, N 6197, NO 9179 J/mol). At fixed composition the constant cancels;
along an equilibrium path dh = T ds + Σ δ_i dn_i, and δ is not a combination of element potentials. Reaction enthalpies
from `Gas::h` were off by Σ ν δ: 4.8 kJ/mol for O2 → 2O, 3.7 kJ/mol for N2 → 2N, about 1 %.

Confirmed by probe: subtracting Σ Y_i δ_i / M_i from `Gas::h` reduces the isobar mismatch from 2.9e-3 to ≤ 6e-6 of s
(31-species air, 1e-3, 1e3, 1e5 Pa, 300–13000 K). The header claim that no consumer could see the difference was
false for every reacting mixture.

## What landed

* `cl_GT_RefGas.cpp`: `tHref = mData.Hf()`. `H_ref()` then returns ΔHf, so `Gibbs()` and `Hf()` keep their values
  (they cancel the anchor algebraically). Caloric contract in `cl_GT_RefGas.hpp`, the setter comment, `cl_Gas.hpp`
  (component enthalpy), the gastables README and usage guide rewritten for the standard datum.
* `cl_Gas.cpp`: the energy residual and its Jacobian row in `isentropic_duct`, the subsonic Newton of `expand`,
  `momentum_duct` and the stopping norm of the normal `shock` are divided by cp T + u²/2 (inlet, or the entry guess of
  the two duct helpers) instead of the absolute total enthalpy, which is near zero for air near 298 K under the new
  datum. The entropy row was already datum-free.
* Tests: `Gas_Enthalpy_Entropy_Consistency` (default air, 1e3 Pa, 400–6000 K, 1 K trapezoid, 1e-5 of max s),
  `Expand_Slow_Near_Reference`, `Flow_Zero_Total_Enthalpy` (subsonic expand and compress, normal shock, supersonic
  expand at an inlet total enthalpy of exactly zero).

## Evidence

* Consistency test red before at 42 of 56 checkpoints (27.8 J/(kg K) at 6000 K, 2.7e-3 of s), green after. Residual
  after the fix 4.8e-6 of max s at 1 K and 4.8e-6 at 0.5 K: it is not quadrature; its source is not traced (the
  equilibrium's 1e-9 composition floor is the likely candidate).
* With the anchor change alone, `ExpandSubsonicUnchanged` (pinned to 1e-13 against the previous release) moved by
  1.1e-7 and `Flow_Zero_Total_Enthalpy` failed; with the energy scale both pass, the former at its old pin.
* Re-pins. Each shift was predicted from the old library's H_ref() − ΔHf before the edit (molar for `RefGas`,
  Σ x_i (…) / M for `Gas::h`, the equilibrium cases with their own composition). All 17 values match the prediction to
  9.8e-12 of the value; relative to the shift, all within 1e-9 except frozen air at 6000 K, 2.4e-7 of the shift
  (0.070 J/kg, spline evaluation of values near 7e6 J/kg; Grok). CH3O2 H(298.15) 39168.001 → 28932.501 J/mol.
* cp moved by up to 2.2e-9, s by 1.1e-12, dcp/dT by 4e-5 at 6000 K, outside the plan's 1e-13 gate. Cause: the
  per-species heat spline interpolates sampled H (`cl_GT_RefGas.cpp:1258-1265`), and its solve sees values of another
  magnitude. Against the exact polynomial: spline cp off by up to 9e-8 before and after, new closer at every state;
  dcp/dT off by 1.05e-2 at 6000 K before and after. The rows of `DefaultAir_Frozen` and `Gas_Mixture_AllBackends`
  were re-pinned whole and hold at 1e-12 on both backends.
* `Gas_ReferenceState`: the Helmholtz/ideal-gas enthalpy ratios were 0/0 at 298.15 K for H2, O2, N2; now
  ( h_Helmholtz − h_ideal ) / ( cp T ): ≤ 2.5e-10 at 298.15 K, worst 3.15e-4 (CH4) at 273.15 K, tolerance 5e-4.
* The N2 enthalpy table test keeps its literature values (H − H(0)) and adds the record's 8670.104 J/mol.

## Juries

Plan jury: both approve with changes. Both found the flow solvers' division by absolute total enthalpy (P1); Grok
corrected the re-pin inventory in both directions (missed the N2 table test and the 273 K ratio; `Airprop` must not be
re-pinned because it adds the live h(298.15); the RefGas pins are molar); both asked for the consistency test to be
specified and run red first. Code jury: Grok approve, Codex approve with changes: the slow-expansion test could not
detect a restored denominator (added the zero-total-enthalpy test and the mutation run), the refinement and the
polynomial comparisons were to be recorded (above), and the identity needs fixed element amounts (added to the
contract and the guide). Grok showed the pin agreement depends on the denominator (both stated above) and that the
entry-state energy scale cannot collapse on the existing calls.

## Filed

* **DR-206**: supersonic `Gas::expand` aborts with "the supersonic step lowers the entropy" for default air at
  Ma 1.12, A2/A1 = 1.5 (300 K, 1e5 Pa); identical on the original sources of HEAD 9799efe, so it predates this change
  and belongs to the Korst step (7a4ab45). A2/A1 = 1.05 and 1.2 pass. Reported to the session that owns the Korst step.
* Consumers of absolute `Gas::h` in the nonfree modules are to be checked there; absolute h of every gas moved
  (air at 300 K: 296 kJ/kg → −2.4 kJ/kg). Differences at fixed composition are unchanged.

## Files Updated

`src/physics/gastables/cl_GT_RefGas.{cpp,hpp}`, `src/physics/gastables/doc/{README.md,gastables_usage_guide.md}`,
`src/physics/gasmodels/cl_Gas.{cpp,hpp}`, `tests/physics/gasmodels/{CMakeLists.txt,cl_GM_Gas_Enthalpy_Entropy.cpp,
cl_GM_Gas_Air.cpp,cl_GM_Gas_Consistency.cpp,cl_GM_Gas_Equilibrium.cpp,cl_GM_Gas_ReferenceState.cpp}`,
`tests/physics/gastables/cl_GT_RefGas.cpp`, `todo/closed/gas_enthalpy_datum.md`, `todo/README.md`,
`todo/debt_register.md`, `devlog/README.md`.
