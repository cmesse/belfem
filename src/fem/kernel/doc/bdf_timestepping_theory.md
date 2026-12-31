# Variable-Step BDF Time Integration (BDF1–BDF5) {#fem_kernel_bdf_timestepping_theory}

**Date:** 2026-07-31
**Purpose:** Theory and implementation reference for BELFEM's variable-step backward
differentiation formula (BDF) time integrators, including the startup order ramp, the
step-size history, and the savepoint mechanism used by the coupled controller.
**Module:** `src/fem/iwg` (`cl_IWG_Timestep`), consumed by `src/fem/kernel` (`cl_FEM_Controller`)

---

## 1. Baseline: the implicit Euler step

BELFEM's transient solvers advance a semi-discrete system

```
M dq/dt + K q = f
```

with an implicit (backward) scheme. The first-order baseline is the implicit Euler step
(Messe et al. 2023, Eq. 9):

```
( M + h K ) q_{n+1} = h f + M q_n ,      h = Δt
```

Both `M` and `K` may depend on the solution (nonlinear materials), so each step is iterated
by the nonlinear controller (see `nonlinear_controller_theory.md`). The scheme family is
selected per equation via `IWG_Timestep::set_timestepping_method()`
(`cl_IWG_Timestep.hpp`); the θ-schemes (forward, Crank–Nicolson, Galerkin, backward) and
the higher-order BDF members share one dispatch (`src/sparse/en_SolverEnums.hpp:46-61`).

## 2. Variable-step BDF-p

A BDF scheme of order p replaces the time derivative at `t_{n+1}` by the derivative of the
Lagrange polynomial interpolating the p+1 states `q_{n+1}, q_n, …, q_{n+1-p}`. Because the
adaptive controller changes the step size, BELFEM uses the **variable-step** coefficients:
with the upcoming step `h = Δt` and the previous steps `h_1, h_2, …` (stored newest-first in
`mH`, `cl_IWG_Timestep.cpp`), define the cumulative sums

```
S_2 = h + h_1 ,   S_3 = S_2 + h_2 ,   S_4 = S_3 + h_3 ,   S_5 = S_4 + h_4 .
```

The discrete system solved each step is

```
( α M + h K ) q_{n+1} = h f + M ( β_0 q_n − β_1 q_{n-1} + β_2 q_{n-2} − β_3 q_{n-3} + β_4 q_{n-4} )
```

truncated to the active order. `IWG_Timestep::collect_qhist()` combines
the history for the assembly. `rate_weights()` supplies the signed weights of q̇ for the reported voltage. `bdf2()` is the
corresponding assembly wrapper for the canonical shape (`cl_IWG_Timestep.cpp`).

The coefficients follow from differentiating the interpolating polynomial at `t_{n+1}`
(`compute_bdf_coeffs_2()` … `compute_bdf_coeffs_5()`, `cl_IWG_Timestep.cpp`).
For BDF2:

```
α   = ( 2h + h_1 ) / S_2
β_0 = S_2 / h_1
β_1 = h² / ( h_1 S_2 )
```

**Fixed-step sanity check.** For h = h_1 these reduce to α = 3/2, β_0 = 2, β_1 = 1/2 — the
classical BDF2 stencil (3/2 q_{n+1} − 2 q_n + 1/2 q_{n-1}) / h = q̇. The higher orders reduce
to the classical fixed-step coefficients the same way.

For BDF3 the same construction gives

```
α   = 1 + h/S_2 + h/S_3
β_0 = S_2 S_3 / ( h_1 ( h_1 + h_2 ) )
β_1 = h² S_3 / ( S_2 h_1 h_2 )
β_2 = h² S_2 / ( S_3 ( h_1 + h_2 ) h_2 )
```

and orders 4 and 5 extend the pattern with S_4, S_5 (`cl_IWG_Timestep.cpp`).

## 3. Startup ramp

A BDF-p step needs p history states, which do not exist at the beginning of a run. Instead of
seeding with a lower-accuracy bootstrap of the full history, BELFEM ramps the order: step k
runs BDF-min(k, p). BDF5 can run below this order during and after a step that is much longer than the one before (§5). A warm restart is different since 2026-08-15: the memdump carries the
field history AND the integrator state (`bdf_h`, `bdf_step_count`, `bdf_last_dt`), so a
resumed run continues at its earned order if the dump holds the states for it. The coefficients then match the uninterrupted run
if the scheme and the next step size are unchanged.
Since 2026-08-30 the integrator state is mandatory: a dump written by an older binary lacks the
keys and is refused by name. The ramp (`compute_bdf_coefficients()`) is therefore reached on a cold start and on a restart
whose dump lacks the history it needs (§6). The active order `mOrderActive` also selects the matching
history truncation in `collect_qhist()`, so an unpopulated `mH` slot is never read (debug
builds assert this, `IWG_Timestep::compute_bdf_coefficients()`).

## 4. Step-size history, rejection, and savepoints

Three mechanisms keep the variable-step history consistent with the adaptive controller:

| Mechanism | What it does | Where |
|---|---|---|
| `shift_fields()` | pushes the accepted state into the history ring and the completed step onto `mH(0)` | `cl_IWG_Timestep.cpp` |
| `reset_fields()` | reverses one shift for a rejected timestep attempt: un-shifts the fields and the step-size history, including the deepest slot `mH(3)` (read by BDF5), which the shift would otherwise discard — `shift_fields` keeps a one-deep backup (`mHDropped`) for exactly this reversal, and the savepoint transports it | `cl_IWG_Timestep.cpp` |
| savepoint (`make_savepoint` / `restore_savepoint`) | deep copy of fields, `mH`, `Δt` and the step counter; restores across **any number** of shifts — required because the thermal equation may sub-step several times inside one magnetic step | `cl_IWG_Timestep.hpp` |

Coefficients are recomputed **lazily**: shifting or resetting marks them dirty
(`mCoeffsDirty`), and `compute_jacobian_and_rhs()` recomputes them on first use, after the
upcoming `Δt` is known (`cl_IWG_Timestep.hpp`). This ordering matters: the
coefficients depend on the *upcoming* step and the *already shifted* history.

## 5. Stability and accuracy notes

- In their classical fixed-step form, BDF1 and BDF2 are A-stable; BDF3–BDF5 are A(α)-stable with decreasing wedge angle
  (general theory: Bathe, Ch. 9 for implicit time integration in FEM; the classical BDF
  stability results are standard ODE literature). For the strongly damped
  magneto-thermal systems targeted here, the A(α) restriction is rarely binding; caution is
  only warranted for weakly damped oscillatory modes.
- Zero stability with variable timesteps requires a limit on the ratio of successive step sizes.
  This limit decreases as the BDF order increases. Hairer et al. 1993, §III.5, give two sets
  of bounds for BDF2 to BDF5, both from Grigorieff 1983.
  - 2.414, 1.127, 1.019 and 1.003 ensure stability for arbitrary sequences (Table 5.1). For BDF3 to BDF5, the table also
    limits how much a step may shrink: it covers ratios down to 0.836, 0.979 and 0.997. The controller does not keep these lower limits.
  - 2.414, 1.618, 1.280 and 1.127 are the limits if all steps grow by the same ratio (Exercise 2).

  The factors by which the controller increases the requested Δt are below the second set of bounds. The maximum factor is 1.5 for orders 1 and 2,
  1.4 for order 3, 1.2 for order 4 and 1.1 for order 5 (`timestep_growth_limit`).
  An actual step can be twice the previous step when fewer steps are needed to reach the next save point,
  after a rejection, or after a very short step (`divide_timestep`, `grow_timestep`).
  After a corner of a source, a step can be many times longer than the previous one.
  Neither set of bounds covers these increases at orders 3 to 5. BDF3, BDF4 and BDF5 therefore lower their order there.
  The controller prevents consecutive increases of this size because they are unstable at orders 4 and 5.
- **BDF5 is zero stable for every sequence of steps** because it lowers its order after a large increase (`bdf_order_after_jump`).
  The argument uses the equation y' = 0 in exact arithmetic. The state is the four newest differences between successive solutions. The argument has three parts:
  - *Ratios up to 1.1044.* One quadratic form for each range of the last three ratios decreases at every order-5 step by at least the factor 3999/4000.
    This was checked with exact integer arithmetic: 33 619 751 inequalities. The check of these forms does not pass at 1.111.
  - *A ratio between 1.1 and 2.00001.* Orders 2, 3, 4 and 4 read only one, two, three and three differences. After these four steps, the state depends only on
    the newest difference before the jump, and its form is at most half as large as before. This was checked exactly for 491 328 ranges of the four ratios, the three after the jump being at most 1.1044.
    A second jump within these steps starts from a difference that is not larger.
  - *A larger ratio.* A first-order step makes the newest difference zero. Orders 2, 3 and 4 then read only zeros, so all four differences are zero after four steps.
    A smaller jump within these steps does not change this: the order never exceeds the number of zero differences by more than one.

  The code uses 1.104 and a doubled step as limits. Both lie inside the checked ranges, so a rounded ratio still selects a covered case.
  The startup ramp, and the ramp after a restart with too few stored states, add a bounded number of steps.
  The steps between the computed checks are proved by hand. The result says that perturbations stay bounded for y' = 0.
  It does not cover rounding errors in the solution, how accurate a step is, or how strongly stiff components are damped.
- **BDF3 and BDF4 are zero stable for every sequence of steps** with the same rule. The limits are 1.599 and 1.249, inside the checked bounds of 1.6 and 1.25.
  The orders are 2 and 2 for BDF3, and 2, 3 and 3 for BDF4. The argument has the same three parts, with two and three differences as the state.
- **Corners of a source** lower the order further (`bdf_order_after_corner`). The first step after a corner has order 1 and makes the newest difference zero.
  Each later order is at most one higher than the number of steps since the corner, as after a larger ratio above. The proofs cover this for all three schemes and for any size of the first step.
- **Implicit schemes overestimate unstable modes.** For a locally unstable mode
  dy/dt = λy with λ > 0 (thermal runaway during a quench), implicit Euler produces the
  growth factor 1/(1 − λh), which exceeds the exact e^{λh} and diverges as λh → 1.
  Unconditional stability therefore does **not** imply accuracy through a quench transient:
  the step size must resolve the runaway timescale. This is a property of the method, not a
  defect; it is the reason the temporal resolution of quench simulations must be verified by
  a step-size sensitivity study.

## 6. Terminal voltage and error estimate

The terminal voltage in `iv_results.csv` is the terminal component of M·q̇ + K·q. `rate_weights()` supplies the coefficients of
q̇ for the order used in the step. At every BDF order, this voltage equals an imposed one if the terminal row has converged,
the temperature has not changed since the magnetic solve, and only volume elements contribute to that row. The solver tolerance limits the residual of the whole system. It gives
no relative error bound for an individual voltage.

The controller estimates the leading error of q̇ from the difference between the derivatives of order p+1 and p
(Hairer et al. 1993, §III.5). Multiplied by h, this difference is

    e = h / ( tₙ − tₙ₋ₚ₋₁ ) · ( qₙ − qₙ* ),

where qₙ* is the value at tₙ of the polynomial of degree p through the p+1 previous states. The step's relative error is
√( eᵀMe / dᵀMd ) with d = qₙ − qₙ₋₁. The value for the run is √( Σ eᵀMe/h / Σ dᵀMd/h ). M contains the volume elements, not the
thin-shell sidesets. A step is left out and counted if a product is negative beyond round-off or a sum would become non-finite.

- The estimate describes the derivative. The error of the state is usually smaller.
- It gives no error bound for an individual terminal voltage. On one 2-D tape with a sinusoidal current, it was close to the
  relative voltage error with BDF1 and several times larger with BDF2, BDF3 and BDF5. A kink in the excitation can make it large.
- It needs p+2 states. A cold run reaches this number at step p+1, a restart can reach it earlier.
- The value of a step is undefined if the state does not change; the footer then shows `n/a`. The value for the run can still be
  defined.
- `StepHistory` holds the accepted states. A warm restart rebuilds them from the history fields and restores the sums of the run.

A restart can use another scheme. The step count is limited to the number of earlier states in the restart file, except that BDF1
can resume without any. If the scheme needs more history, the order climbs as at the start of a run. An earlier state counts only
if its field was read from the file and has the length of the current field. Order 2 or higher requires at least one.
One case cannot be recognized: an older version could continue a run at a lower order and leave deeper levels of the first run in
its restart file. The loader takes these for valid states.

## 7. Quick reference

| Item | Value / location |
|---|---|
| Scheme selection | `set_timestepping_method( EulerMethod, aHaveStiffness )`, `cl_IWG_Timestep.hpp` |
| Supported schemes | Static, θ-family (θ = 0, ½, ⅔, 1), BDF2…BDF5, derivative/mass/stiffness-only (`src/sparse/en_SolverEnums.hpp:46-61`) |
| Coefficients | `compute_bdf_coefficients()` + `compute_bdf_coeffs_p()`, `cl_IWG_Timestep.cpp` |
| History combination | `collect_qhist()` |
| Startup ramp | step k runs at most BDF-min(k, p); BDF3 to BDF5 run lower after a jump (`bdf_order_after_jump`) |
| Weights of the derivative | `rate_weights()`, `cl_IWG_Timestep.cpp` |
| Error estimate | `estimate_time_error()`, `cl_FEM_Controller.cpp`; `StepHistory::defect()` |
| Rejection handling | `reset_fields()` (one step) / savepoints (multi-step, coupled) |

## 8. Literature

- Messe et al. 2023, Section 4 — implicit Euler baseline (Eq. 9), residual and
  iteration framework the BDF steps are embedded in.
- Bathe, Ch. 9 — implicit direct time integration in finite element analysis.
- Variable-step BDF coefficient construction via Lagrange differentiation and the classical
  BDF stability theory (A-stability of orders 1–2, A(α)-stability of 3–5, step-ratio bounds)
  are standard numerical ODE results; see e.g. Hairer & Wanner, *Solving Ordinary
  Differential Equations II* (not part of the local reference library).
