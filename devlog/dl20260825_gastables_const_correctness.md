# Devlog 2026-08-25 — Gas Tables: const Evaluators, and the M()/R() Reference Audit

**Date:** 2026-08-25
**Topic:** The const-correctness exercise carried one level down from `gasmodels` into
`gastables`, plus a read-only check of the downstream consumers outside the open tree for
callers that depend on `Gas::M()` / `Gas::R()` returning a live reference
**Module:** `src/physics/gastables`
**AIs involved:** Claude
**Claude Confidence:** high on the gastables change (compiler-proven, no `mutable` needed),
high on the consumer check being a true negative (search record kept in the nonfree devlog)
**Related:** `dl20260825_gasmodels_const_correctness.md`

## Summary

`RefGas` is now const-correct, 100 signatures across `cl_GT_RefGas.{hpp,cpp}`. The
module needs **no `mutable` whatsoever** — see below, this is the interesting result.
Separately, the downstream consumers outside the open tree were searched for the one usage
pattern that a future `M()`/`R()` change would silently break. None was found; the search
record is kept in the nonfree devlog.

## gastables needed no `mutable`

The prediction going in was that `RefGas` would look like `Gas`: caching evaluators needing
`mutable` scratch. That was wrong, and worth writing down because it explains why this
module was so much cheaper to fix.

`HeatPoly`, `TransportPoly` and `GasData` were **already** fully const-correct — every
evaluator on them was const before this session. And `RefGas` does not memoize at all:

```cpp
RefGas::Cp( const real T ) const
{
    return this->find_heat_poly( T )->Cp( T );   // cl_GT_RefGas.cpp:1029
}
```

`find_heat_poly` (`cl_GT_RefGas.cpp:770`) is a plain interval lookup with no memo. The
class holds `mHeatPolys`, `mViscosityPolys`, `mConductivityPolys`, three `Spline`s, a
`GasData` and a set of flags — all of it built once by the factory and read-only thereafter.
There is nothing a property call would want to write. So `Cp`, `H`, `S`, `cp`, `h`, `s`,
`mu`, `lambda`, all their derivatives, the twelve `poly_*` and twelve `spline_*` dispatch
targets, `zero`, and the three `find_*_poly` helpers all became const with zero `mutable`
added. Confirmed by compiling all 21 module TUs and both test suites.

The contrast with `gasmodels` (65 `mutable` members) is the whole point: caching lives in
the mixture layer, not the species layer.

Two further changes:

- The twelve `RefGas::*` member function pointers (`mFunctionCp` … `mFunctiond2LambdadT2`,
  `cl_GT_RefGas.hpp:116-149`) took `const` in their types, since `set_mode`
  (`cl_GT_RefGas.cpp:834`) assigns the now-const `poly_*` / `spline_*` / `zero` members
  to them.
- `find_heat_poly` / `find_viscosity_poly` / `find_conductivity_poly` now return
  `const HeatPoly *` / `const TransportPoly *`. They were const methods handing out a
  writable pointer — a const hole. All 18 call sites only use const poly methods, so
  closing it cost nothing.

What stays non-const is exactly the build-time surface: `add_*`, `create_*`, `delete_*`,
`finalize*`, `fix_*`, `set_*`/`unset_*`, `set_mode`. Plus `data()` and the three
`*_spline()` getters, which deliberately hand out writable handles; `data()` already had a
`const` overload returning `const GasData *`.

## The M() / R() reference audit

`Gas::M( T, p )` and `Gas::R( T, p )` return `const real &` into the state cache. Returning
`real` by value instead would silently freeze any caller that binds the reference once and
expects it to follow a later remix. The downstream consumers outside the open tree were
searched for such a binding: **none exists**. Every call site consumes the value at once.
The search terms and the per-site record are kept in the nonfree devlog.

## Correction to the gasmodels session

The warning comment added to `cl_Gas.hpp:339` in the companion session claims that the
reference returned by `M()`/`R()` is overwritten by the next property call at a different
state. **That is wrong.** `Statevals::reset()` (`cl_GM_Statevals.hpp:224`) clears only the
bitset, and `update_Tp()` (`:168`) resets bits and writes only the T and p slots. The M and
R slots are written in exactly three places, all remix/init paths (`cl_Gas.cpp:678,684`,
`753,759`, `789,790`). The reference is stable for the lifetime of the `Gas` and changes
only on remix. Corrected in this session: the comment now states the actual behaviour and
notes that both methods currently ignore T and p, the parameters being there for a derived
model whose mixture dissociates.

## Verification

Not "verified" in the executable-gate sense — no test was run.

- **Reviewed, compiler-proven:** 21 gastables TUs, 14 gasmodels TUs, 7 gastables test TUs
  and 19 gasmodels test TUs all compile clean with `-fsyntax-only`.
- **Not run:** `make check`. `USE_GASMODELS=OFF` in both build trees, so neither module nor
  its tests are currently built.

## The API changes that followed (same session, decided by Christian)

With the audit in hand, the deferred questions were settled:

**`Gas::M( T, p )` and `Gas::R( T, p )` now return `real` by value.** The live-view
behaviour was real and worked, but it was undiscoverable: a caller who wanted it had to
know, and a caller who did not had no way to tell. A `real` is a register return, so the
copy costs nothing. All 17 in-tree call sites already copied immediately; the archive
audit above is the evidence that nothing outside relied on the reference. The header
comment written earlier in the day was rewritten again to describe the new contract.

**Paired const / writable accessors.** `Gas::data( index )` gained a const overload
returning `const gastables::GasData *`, matching the pair `RefGas::data()` already had.
`RefGas::heat_spline()`, `viscosity_spline()` and `conductivity_spline()` gained const
overloads returning `const Spline *`. Overload resolution picks by the constness of the
handle.

**Pointers stay stored writable.** `Gas::mComponents` remains `Cell< RefGas * >` rather
than becoming `Cell< const RefGas * >` — Christian's convention, and it keeps the build
paths simple. Where a const method only reads a component, it binds its own read-only
handle at the point of use:

```cpp
const gastables::RefGas * tComponent = mComponents( aIndex );
```

Applied in `Gas::h`, `cp`, `dcpdT` (the component-wise trio) and in both interaction
loops, `evaluate_viscosity_interaction` and `evaluate_conductivity_interaction`, where it
also hoists the `Cell` indexing out of the inner loop. Not applied in `cea_mu`,
`cea_lambda` and `print`, which make a single const call through the pointer inside a
condition or a printf argument — a named local there would be noise, not enforcement.

**Note the scope of that guarantee, honestly:** the local handle enforces read-only use
*within the function*. It does not stop the next person writing `mComponents( k )->finalize()`
in some other const method. Only `Cell< const RefGas * >` would enforce class-wide. That
trade-off was made deliberately in favour of simple build paths.

## Verification of the API changes

Beyond recompiling all 61 TUs, two compile-only probes were written:

- a **positive** probe driving the whole read-only surface through `const Gas &` and
  `const gastables::RefGas &` — caloric, transport, coefficients, `M`/`R` by value, the
  const `data()` and const spline overloads, the component-wise accessors and `total()`.
  Compiles clean.
- a **negative** probe asserting the guarantee bites. All four attempts are rejected:
  `remix()` on a const `Gas`, `finalize()` on a const `RefGas`, assigning `data( 0 )` to a
  writable `GasData *`, and assigning `heat_spline()` to a writable `Spline *`.

The second probe is the one that matters: it shows the const is load-bearing rather than
decoration.

## Open

- `Gas::component( index )` still returns `gastables::RefGas * &` and `components()` returns
  the writable `Cell`, with no const twin. Same family as `data()`; not touched because
  nothing needed it yet.
- `EoS::parent()` returns a non-const `Gas *`; left as is, nothing in the module calls it.
- A stale copy of the gas models outside the open tree defines a second CMake target named
  `gasmodels`. Only reachable with `USE_NONFREE` and `USE_GASMODELS` both on; not investigated.
- `cl_GM_EoS_Nitrogen.cpp` is still unbuildable and still absent from `CMakeLists.txt`
  ( see the companion devlog ).
