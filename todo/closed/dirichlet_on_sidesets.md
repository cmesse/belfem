# Dirichlet Conditions on Sidesets ( DR-228 )

**Date:** 2026-12-27
**Purpose:** A thermal `dirichlet` condition crashes at setup, a Maxwell one gives a wrong field on more than one rank. Both use the same line; the plan sets
the values on the master, as `gauge` does.
**Module:** `src/fem/kernel` ( `DofManager`, `PhysicalBoundaryCondition`, `SideSet` ), `src/fem/thermal`, `src/fem/maxwell`
**AIs involved:** Claude Opus 5.6 ( measurements, plan, code ); plan and code jury Fable, Astra, Grok
**Status:** DONE 2026-12-27 ( DR-228 struck ), reduced to its core ( O3 ). Devlog dl20261227_dirichlet_on_sidesets

> **Scope guards**
> - Prescribed values on sidesets only. `neumann` for the thermal part stays refused.
> - No change to `gauge`, `bearing`, currents, voltages or the weak `background` field.
> - Nothing in the closed cohomology core is touched.

## 1. Defects

- [x] **D1** ( HIGH, stops at setup ) `ThermalFactory::create_thermal_kernel` calls `sideset( tID )->impose_dirichlet( 0.0 )` ( `cl_ThermalFactory.cpp`, case `Dirichlet` ), but the thermal
  equation selects no sidesets, so `create_sidesets()` is skipped and `SideSetData::sideset()` returns the null `mEmptySideset`.
- [x] **D2** ( HIGH, silent wrong result, more than one rank ) `PhysicalBoundaryCondition::impose_bc` calls `SideSet::impose_dirichlet` on every rank. A `fem::SideSet` holds the nodes of the facets
  its rank owns ( `SideSetData::create_sidesets` ). The solve takes the fixed values from the master's dofs only ( `SolverData`, `mFixedValuesScratch` ); the other ranks' values reach the
  master once, in `synchronize_dirichlet_bcs`, at setup, where the factory imposes 0. Measured on 6d5a5ac, bar in air with 55 nodes on the outer boundary, sine: 24 nodes keep 0 on 2 ranks, 27 on 4 ranks, in
  every step; none on one rank. A constant value goes the same way ( read, not run ).
- [x] **D3** ( LOW, no effect measured, §3 ) The Maxwell factory marks the fem group `BackgroundField`; only the per-step `SideSet::impose_dirichlet` changes it to `Dirichlet` and `GeometryOnly`. An active group of
  that type would assemble `background_phi`. The default outer boundary is inactive anyway, so nothing happens there.
- [x] **D4** ( MEDIUM, read ) A Maxwell `dirichlet` on a sideset whose detected type is not in the list of `MaxwellFactory` ( e.g. an inner surface between two air blocks, or conductor and air ) has no fem group; the
  shared empty sideset is used and nothing is fixed, without a message, on any number of ranks. Found by Fable.
- [x] **D5** ( MEDIUM, read ) The case `Dirichlet` of `impose_bc` evaluates the function again instead of using `mValue`, so its scale is lost ( no effect in a deck: a user function returns SI values ), while the published
  global has it. Found by Fable, Astra and Grok; Grok would keep it, the other two and I would not.

## 2. Steps

As built it differs from the steps in three points: R1 b) and e) refuse what does not follow from a node the condition fixes, R5 is an error instead of a warning, and a thermal `userdefined` keeps its SI contract.

- [x] **R1** ( D1, D2, D4 ) New `DofManager::impose_dirichlet( sideset id, value, dof type )`, master only, over the facets of the mesh sideset: the master holds the full mesh and all dofs, as `Bearing::impose_dirichlet`
  relies on. No collective inside; an unknown dof type is refused.
  a) Nodes of a facet: its own; if none of them has the dof and the facet has a slave, the nodes on the slave side ( a conductor surface whose master is the air element ). Nodes without the dof are skipped. Since the code jury: the side with more nodes of the field is fixed, and a node of the other side or of the far side of a cut whose value is then not determined stops the setup.
  b) A hanging dof is decided by its sources, not by `is_duplicate()`: one source with weight 1 is pinned at the source ( periodic pairs, interface twins ); a duplicate with more sources ( the far side of a cut ) is
  skipped, because it follows its original; any other is refused, as today.
  c) A free dof after `initialize()` is an error, as in `Bearing`.
  d) The dofs are collected once at setup and kept per sideset; a step only writes values.
  e) At setup one line reports how many nodes were fixed and how many facets are covered in part or not at all. No covered facet at all is an error by name.
- [x] **R2** ( D3 ) `MaxwellFactory` sets type `Dirichlet` and mode `GeometryOnly` on the fem group, on every rank that has one ( `sideset_exists` ), in the present loop and before the automatic pins. The type of the mesh sideset
  stays: selection, dof tables and cache depend on it. The factory's own loop over the nodes becomes the call of R1.
- [x] **R3** The thermal equation still selects no sidesets, so no dofs appear on air nodes and nothing is assembled there. `ThermalFactory` calls R1.
- [x] **R4** ( D5 ) `impose_bc` passes `mValue`.
- [x] **R5** ( O1 ) `link_dirichlet_conditions` stops at a node with two different prescribed values and names both conditions.
- [x] **R6** `SideSet::impose_dirichlet` stays for the symmetry planes ( 0, at setup ) and the standalone programs; its comment says that on several ranks a value set after setup does not reach the solver.
- [x] **R7** Documents: both input documents describe the thermal condition, the skipped nodes, the overlap rule and the refusals. Language sweep by Codex.
- [x] **R8** Tests. On 1, 2 and 4 ranks, each with the check that some boundary nodes lie on no facet of the master:
  a) heat, constant against ramp, segregated ( with substeps ) and coupled: the nodes hold the value in every step, the end state is the steady solution of a reference with constant conductivity;
  b) Maxwell, sine and constant: every node holds the value; field on 4 ranks equal to 1 rank within 1e-10, on one rank equal to the old path; a symmetry plane stays at 0;
  c) periodic wire with interface twins, temperature prescribed on the slave plane only: master and slave hold it; d) facet whose master is the air element; e) second order: mid nodes hold the value;
  f) an inner surface ( D4 ); g) `userdefined` in K; h) a rejected step and a restart in the middle of a ramp give the values of the uninterrupted run; i) `min iterations : 0`; j) type and mode of the group on every rank;
  k) serial: unknown sideset, no node with the dof, first fix after `initialize()`, overlap as ruled in O1.
- [x] **R9** Gate: all suites in both builds, 2 and 4 ranks. Breaks: old call in `impose_bc`; only the master's facets; type left at `BackgroundField` ( seen by j ); setup call removed ( seen by R1 c ); decision by
  `is_duplicate()` ( seen by c ); slave side not used; `mValue` not used. Comments swept by Codex, code jury with all three seats.

## 3. Prototype ( sandbox, release )

R1 and R3 as above. Heat: 80 K constant against a ramp to 82 K, after 14 steps 0.0083 K from the linear profile ( k depends on T ), the same number on 1, 2 and 4 ranks, segregated and coupled.
Maxwell: 55 of 55 nodes hold the value in four steps on 1, 2 and 4 ranks. D3: with the type left at `BackgroundField` the fields `phi` and `edge_h` are bitwise those of the old path on one rank ( a weak term on a sideset whose nodes are all fixed only enters
rows that are not solved ); 4 ranks against 1 rank 2e-13. So D3 has no effect on this deck; R2 closes the time before the first step.

## 4. Open questions

- **O1** RULED 2026-12-27 ( Christian, replaces his first ruling "last one wins, warn" ): different prescribed values on one node are a contradiction and stop the setup, by the names of both conditions. This covers
  `dirichlet` sidesets, planes with phi = 0 ( `air`, `buffer`, `ferro symmetry` ), bearings and gauge points. Equal constants are allowed; a waveform against anything else is refused. A natural condition ( `antisymmetry` ) next to a prescribed one is no
  contradiction, the prescribed value defines the node.
- **O3** RULED 2026-12-27 ( Christian ): scope reduced to the core: the crash, the wrong values on several ranks, the contradiction error. What cannot be set cleanly stops with a message.
  RULED again 2026-12-27 after the second code audit by Astra ( reject ): equality up to rounding, section names in the error, `@` entries and the relation of a cut duplicate; note the next point only.
  RULED 2026-12-27 ( Christian ): a user function always returns SI units, temperatures in K. The unit findings ( Astra F11, R2 ) are no defect; the rule was undocumented and now stands in both input documents.
  RULED 2026-12-27 after the third reading by Astra ( approve with changes ): refuse infinite values, correct the message, state the tolerance and the unit `-`, check the sign of the jump. Left on purpose: constants that differ in the 12th digit are
  accepted or refused depending on the order of three sections, and the error names a bearing by its point, not by its label.
  Noted, not touched: `SideSet::impose_dirichlet` fixes a duplicated node of a symmetry plane itself, while the contradiction check looks at its source; the plane's zero may then not hold ( Astra, read; no deck known ).
  Noted, not touched: Astra and Grok suspect that an automatic gauge pin can be left out wrongly with periodic buffer layers or thin-shell duplicates ( read, not reproduced; partly older code ); a thermal model in which every
  temperature is prescribed leaves an empty system ( Astra, read, not run ).
- **O2** ANSWERED by the jury: workers never use their own values of fixed dofs. The first assembly of a step reads the boundary field of the step before on every rank, also on one, so the coefficients lag by one iteration; the
  right-hand side has the new value. Same for `gauge`, unchanged by this plan.

## 5. Done when

- [ ] Both conditions hold their values in every step on 1, 2 and 4 ranks; all suites pass in both builds.
