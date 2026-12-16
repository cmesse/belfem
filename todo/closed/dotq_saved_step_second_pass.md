# dotQ in a saved step: the second element pass

**Date:** 2026-12-15
**Purpose:** Plan for DR-215: the `dotQ` written for every saved step holds a second element pass
**Module:** fem/kernel ( controller, output )

**Status:** D1–D3 in the working tree after plan jury and code jury
( `tmp/ai_exchange/review_dotq_second_pass.md` ); the two code-round fixes ( comment wording, the
test overwrites the global before `save_IV` ) were applied afterwards and not re-read by an
auditor. G1 and G2 passed on 2026-12-16 in a sandbox ( `a274cb7` plus the three files,
release/Blaze, Christian asked for the sandbox run ): `make check-fast` 8/8, and D2 fails on the
unfixed source ( 1.1546 against 2.1546 after the −1 overwrite ); `disk_ramp` to 0.2 s at 1e-11 gives
the same ten saved times on one and two ranks, `dotQ` agreeing to 2.2 · 10⁻⁸. **CLOSED 2026-12-16:** DR-215 struck, devlog
`devlog/dl20261216_dotq_saved_step.md`.

## Defect

`Controller::save_IV` ( `cl_FEM_Controller.cpp`, token `Controller::save_IV` ) begins with
`mKernel->dofmgr()->compute_full_matrices()`. That pass calls `IWG_Maxwell::compute_mkf` for each
owned element of each active block. `compute_mkf` calls `mFunMKF`, the same kernels that assemble
the Jacobian ( `h_picard`, `h_newton_mu0`, `h_newton_mu`, `h_side_connector`,
`h_side_connector_newton` ). Each one adds its element's `rho |j|^2` to the mesh global through
`save_dotQ` ( `mt_maxwell_h.hpp`, `+=` ). Nothing zeros the global before this pass, and
`collect_dotQ()` is not called after it. `belfem.cpp` calls `save_IV` before `save` ( Exodus )
and `save_memdump`, on every rank, in both the coupled and the segregated loop.

The written value is therefore D + D₀. Here D is the last magnetic assembly of the step, summed
over the ranks. D₀ is rank 0's own part of the save-time pass. When both passes see the same
state:
- on one rank, the written value is 2D. The ratio measured on four checkpoints of
  `tape_with_contact_and_defect` was 1.99996.
- on two ranks, it is ( 1 + f )/2 of the one-rank value, where f = D₀/D. `disk_ramp` on two ranks
  wrote half the one-rank value, the case f = 0.

When the states differ, the two passes can see different material states. This happens on the
segregated path, where thermal sub-steps run before `save_IV`, and on acceptance at a thermal
stall.

The solution is not affected: the global is written by the kernels and the controller and read
nowhere else in `src/`.

## Fix

- [x] **D1** In `Controller::save_IV`, bracket the full-matrix pass like every other assembly,
  outside the `mCommRank == 0` block:

  ```cpp
  this->reset_dotQ();
  mKernel->dofmgr()->compute_full_matrices();
  this->collect_dotQ();
  ```

  Afterwards, the value written for a saved step is the dissipation at the accepted step's final
  fields, summed over all ranks. This holds on both driver paths, because the bracket is inside
  `save_IV`.

  `reset_dotQ` runs on every rank, because `collect_dotQ` does not clear the parts held by the
  other ranks. `compute_full_matrices` is already collective ( `comm_barrier`,
  `collect_matrices` ), so the added collect brings no new collective condition.

  Comments:
  - None are added at the bracket; the three other brackets carry none.
  - `// Compute the full matrices` above the call repeats the call, so it is deleted.
  - The comment on `save_dotQ` ( `mt_maxwell_h.hpp` ) names the step's last assembly as the
    source of the written value. That stops being the right description, so it shrinks to the
    contract, in two lines:

    ```cpp
    // Add one element's ohmic power in watts to the mesh-wide "dotQ" global.
    // The controller zeros it before each element pass and sums it over the ranks after.
    ```
- [x] **D2** Regression test in `tests/fem/test_WarmRestartFrameIndex.cpp`, on the wire fixture
  that already calls `finalize( true )` and `save_IV( "" )`. After an accepted step with nonzero
  loss, it reads `dotQ` ( the bracketed last assembly ) and calls `save_IV( "" )` twice. Each time,
  `dotQ` must equal the value read before, to 10⁻¹² relative, and the value must be positive.
  Before the fix the first call doubles it. One comment line, giving the reference and the
  tolerance.

  Open point for the implementer: confirm that the fixture's accepted step ends on a certified
  exit with no body. Only then do both passes see the same state. If the step does not end that
  way, compare against one more bracketed assembly at the final fields instead.
- [x] **D3** `src/fem/maxwell/doc/maxwell_usage_guide.md` §9.3, Lifecycle. The pair also
  brackets the full-matrix pass in `save_IV`, so a saved step reports the dissipation at its
  final fields. Draft, at the section's density:

  > `reset_dotQ()` and `collect_dotQ()` bracket each `compute_jacobian_and_rhs()`, and the element
  > pass that `Controller::save_IV` runs before a step is written. The value written for a
  > timestep is therefore the dissipation at that timestep's final fields, summed over all ranks;
  > it is not an average over the nonlinear iterations.

  The Codex language sweep runs on the changed paragraph before it lands.
- [x] **D4** Debt register: strike DR-215 after the gate. Devlog.

Not changed: the per-iteration brackets, the kernels, `collect_dotQ` itself, and the retired
`hphirun`/`hphiTrun`, which are not built.

## What could break

- A caller without a `dotQ` global would now fail in `reset_dotQ`, an unchecked map lookup,
  instead of failing in `compute_mkf`. Every caller today is a Maxwell run, which creates the
  global ( `belfem.cpp`, `test_WarmRestartFrameIndex.cpp` ).
- A future sideset kernel that calls `save_dotQ` would count in the iterations but not in the
  saved value, because `compute_full_matrices` walks blocks, not sidesets. No sideset kernel calls
  it today.
- Restart: `load_memdump` restores the stored value on rank 0, and the first magnetic bracket
  zeros it before anything reads it. Checkpoints written before the fix keep the doubled value.

## Gate ( Christian runs builds and binaries )

- **G1** `make check-fast`, including D2. D2 must fail on the unfixed source. That is checked
  once, by building the test before D1 or with D1 reverted.
- **G2** `disk_ramp` to 0.2 s at `tolerance : 1e-11`, on one and on two ranks, each in its own
  clean directory ( or `restart : false` ). Both runs must give the same nonempty list of saved
  times, and the written `dotQ` must agree to 10⁻⁴ relative at every one of them. Before the fix
  the ratio is ( 1 + f )/2 of the one-rank value.

The earlier probe, `element_rho · |J|² · volume`, is dropped. `element_rho` is a volume mean of ρ
alone, so that product is not the kernel's `Σ ρ|j|² w dV`.
