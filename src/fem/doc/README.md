# FEM Module — Cross-Cutting Documentation {#fem_index}

**Date:** 2026-08-09
**Purpose:** Documentation that spans the fem submodules (`kernel`, `iwg`, `maxwell`, ...).
Submodule-specific documentation lives in `src/fem/<submodule>/doc/`.

| Document | Content |
|---|---|
| [timestepping_strategy.md](timestepping_strategy.md) | Time integration schemes (BDF1–5, growth limits, startup ramp), step-size selection, alignment with save times, failed steps and retries at the minimum timestep, restoration of Δt and BDF history after a restart, literature |

Related:
- `src/fem/kernel/doc/nonlinear_controller_theory.md` — the inner nonlinear loop
  (Picard/Newton hybrid, relaxation adaptation, guards)
- `doc/input_file_reference.md` — deck keys
