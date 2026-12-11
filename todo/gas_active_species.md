# Transport mixing: loop over the species that are present

**Date:** 2026-11-29
**Purpose:** make the viscosity and conductivity mixture rules cheaper for lists that hold species at zero mole
fraction, by looping over the positions of the species present.
**Module:** `src/physics/gasmodels` (`cl_Gas.cpp`, `cl_Gas.hpp`), `tests/physics/gasmodels`
**AIs involved:** Claude (exploration, prototype, plan); plan jury of the wider first version: Codex, Grok
**Status:** PLAN, reduced to the two mixture rules on Christian's decisions (relayed 2026-11-29: "We can skip them for
mixture rules such as viscosity or thermal conductivity"; for the equilibrium "they must all be considered"; skipped is
"exactly zero only"; a list of positions rebuilt at each remix); audited (both approve with changes, folded in
2026-11-30, not re-audited); approved for code (relayed 2026-11-30); R1-R3 done, code jury reconciled, committed; `make check` owed.

> **Scope guards:** `evaluate_viscosity_interaction` and `evaluate_conductivity_interaction` only. Each build returns
> the same bits as before wherever every term the old code formed is finite. No species moves in memory, no index seen
> by a caller changes. No threshold above zero. The equilibrium, the heat spline, the cubic sums and every per-species
> query are untouched. Nothing under `nonfree/`.

## 1. Current behaviour

`remix_transport` calls `cea_mu` and `cea_lambda` at 2601 temperatures (`cl_Gas.cpp:912-920`, `:1433-1491`). Each call
evaluates the property of every listed species and an interaction term for every ordered pair
(`cl_Gas.cpp:1280-1430`), then multiplies the full matrix by the transport fractions (`transport_fractions()`: the
mole fractions, or those of the gas components if the list holds a condensed one). A species with fraction zero costs
its row, its column and its property splines, and contributes nothing. On default air (17 species, 3 at zero) a remix
takes about 54 ms, nearly all of it transport.

## 2. Change

* A `Cell<index_t>` member, sized once, filled at the start of `remix_transport` with every `k` whose
  `transport_fractions()( k ) != 0.0`, in ascending order: not the mole fractions, not the `BELFEM_EPSILON_X` test.
  `remix_transport` is the only caller of the two mixture rules, and the fractions do not change while it runs.
* `evaluate_viscosity_interaction`: the matrix is set to zero, then the present branches run with both indices taken
  from the list (the stores of zero for the diagonal and for species without viscosity stay).
* `evaluate_conductivity_interaction`: the present branches with both indices from the list, **including the ones that
  set an entry or a row back to zero** for a species lacking conductivity or viscosity. No clearing here: it would
  destroy the viscosity terms the same temperature has just built.
* `cea_mu`, `cea_lambda`: unchanged, including the full matrix-vector product (a shorter product sums in another
  order and changes the last bits) and the `BELFEM_EPSILON_X` test.

**Why the bits stay, and when they need not.** An unlisted column today adds `term x 0.0` to each product row, and an
unlisted row is never read because its fraction fails the `BELFEM_EPSILON_X` test. A stored zero adds the same **if the
term is finite**. The term depends on the omitted species: its viscosity (a divisor) or the interaction polynomial of the
pair. If one is zero or not finite at some temperature, today's result is not-a-number or infinite there and the new
one is not; that difference is accepted. R2 asserts over the 2601 temperatures that the terms of the tested lists are
finite, so a pin cannot differ for this reason unnoticed. Nothing is claimed about shipped records beyond those lists.
Bit identity is a result tested per build, not proven.

## 3. Expected gain

A scratch prototype that skipped by testing each fraction (not a list, and also in the heat and cubic loops) measured,
per remix with heat and transport: default air 54.2 to 41.6 ms (-23 %), a methane-oxygen list with 4 of 9 species at zero
17.7 to 8.1 ms (-54 %). Nearly all of a remix is transport, so the reduced change should keep most of this; it is
measured again in R3. After an equilibrium only species that come out exactly zero are skipped (elements absent from
the feed, species at the floor of the element-potential routine); tiny non-zero ones are not.

## 4. Steps (code jury; report before commit)

- [x] **R1** the list and the two loops; after each evaluation a debug assertion that every row and column
  outside the list holds zero (the list itself is checked against the fractions by a test).
- [x] **R2** tests on each build, over mixtures with species present and absent (default air through molar and mass
  remix, a condensed species with a mole fraction, one species present, a one-species gas, a species with its
  conductivity flag switched off): the list equals the species with a non-zero transport fraction; viscosity and
  conductivity at every temperature of the transport tables equal, to the last bit, the same rules with every species
  listed, formed in the same run (replaces pinned values, which would not carry to another machine); a species without
  conductivity data leaves its row and column zero. Falsifiers: list from the mole fractions; list with the epsilon
  threshold; matrix not cleared (build with assertions); conductivity zeroing branches dropped.
- [x] **R3** timing, best of at least five interleaved runs; module README.

Found in R2: no shipped species has a viscosity without a conductivity and the transport file holds no species pairs,
so the test switches one species' conductivity flag off, and the table-pair branch stays untested.

## 5. Not covered

The heat spline and cubic loops (could be shortened the same way); the cost of the 2601-point transport remix as such;
Helmholtz models (one species).

## 6. Audit trail

2026-11-29, wider version (index lists for the heat spline, cubic and transport loops): Codex `gpt-6.1-terra`/high and
Grok `grok-4.7`/high, both approve with changes. Exchange `review_gas_active`. The present version keeps their points
that apply to transport: the list comes from the transport fractions, and every unlisted row and column holds zero.

2026-11-30, this version: the same two, both approve with changes. Folded in: the bit contract tied to finite computed
terms (both); the output pins cannot catch a wrong list or a stale column, so the list is tested directly (both); the
conductivity zeroing branches named (Grok); fixtures for the epsilon range, missing conductivity and table pairs (both).
Exchange `gas_active_plan3`.
