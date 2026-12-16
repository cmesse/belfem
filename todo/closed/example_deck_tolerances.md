# Example Deck Tolerances ( DR-218 )

**Date:** 2026-12-15
**Purpose:** Make the shipped example decks converge the magnetic field tightly enough that their loss and
voltages do not depend on the nonlinear tolerance. Mechanism: each deck runs twice from the same deck copy
and binary, once at its shipped `nonlinear magnetic` `tolerance` and once at `1e-11`
( Messe et al. 2023, §4, after Eq. 13 ); a deck whose loss or voltage moves by more than 1 % gets the tighter value.
**Module:** `examples/` ( decks and READMEs ); `doc/input_file_reference.md` §4.2 ( guidance only )
**AIs involved:** Claude ( plan, gate script, runs ); plan jury round 1: Codex ( gpt-6.1-terra / high ) and
Grok ( grok-4.7 / high )
**Status:** CLOSED 2026-12-16 — DR-218 struck with residue ( Christian ). Ten decks changed ( nine to 1e-11, `tape_quench_usermat` to 1e-10 ); plan and code juries reconciled; residue decks named in the archived DR-218 row

> **Scope guards:**
> - Christian's ruling of 2026-12-13 stands: the decks get tighter tolerances, **the convergence test in the
>   controller stays**. No source file changes. The `[MIXED]` tag of DR-218 stays for the record; its code
>   half is closed by that ruling, not by this plan.
> - Only the `tolerance` key inside `nonlinear magnetic` ( or `nonlinear` ) changes. The thermal tolerance,
>   the linear solver keys, the step keys and `relative tolerance` stay as shipped.
> - No material data is touched ( ruling of 2026-12-12 ).
> - Sandboxes live in `/tmp/belfem_dr218`; nothing runs in the checkout.
> - DR-215 ( `dotQ` is twice the dissipation ) is not fixed here. Both arms run on one rank, where the factor
>   is the same, so the ratio the gate reads is unaffected.
> - DR-220 ( no time-error estimate ) is not fixed here. R4 only reports whether a difference survives on a
>   common step sequence; it does not change a value.

---

## 1. Current behaviour and how it fails

The controller stops the magnetic iteration when the relative residual ε = ‖A x − b‖ / ‖b‖ of the iterate
falls below `tolerance` ( `SolverData::residual`, `cl_FEM_DofMgr_SolverData.cpp`; the tolerance is read in
`Controller::set_params`, token `"tolerance"` ). The class default is 1e-6. A loose value is accepted
silently.

| Deck | Magnetic `tolerance` | Library | Evidence so far |
|---|---|---|---|
| `disk_ramp` | 1e-7 | default | loss over 2 s too large by a factor of 32; J not reproducible ( 27 % rms ) — DR-218 row |
| `disk_pulse` | 1e-7 | default | loss over 320 ms too large by a factor of 2.6 — DR-218 row |
| `tapestack2d_layered` | 1e-7 | STRUMPACK | loss +1.3 % over 15 s; voltage 0.5 % rms — screening |
| `gantry` | 1e-7 | STRUMPACK | loss +1.2 % to 1 s; one coil 108 % rms of its own peak — screening, 1.5 s only |
| `undulator2d` | 1e-8, Picard | STRUMPACK | loss −7.5 % at 20 s; voltage 1.2 % rms — screening, 20 s only |
| `costheta` | 1e-8 | default | voltage 1.6 % rms with different step sequences; 0.05 % on one fixed sequence — screening |
| `tapestack_circuit` | 1e-8 | default | loss 0.16 %, voltage 0.15 % rms — screening |
| `tapestack2d_racetrack` | 1e-7 | STRUMPACK | loss and voltage below 1e-4 — screening, 1.4 ms only |
| `rlc_circuit`, `dipole` | 1e-8 | default | identical to 1e-10 or better — screening |
| `helix` | 1e-6, Picard | default | converges to round-off ( ε 2e-16 ) in one step either way — screening |
| `corc_twolayer` | 1e-9 | MUMPS | converges to round-off either way — screening, 0.3 s only |
| `tapestack3d` | 1e-7 | MUMPS | no usable screening ( thermal edit aborted arm B, §6 ) |
| `tape_with_contact_and_defect` | 1e-7 | MUMPS | same |
| `tapestack3d_quench` | 1e-9 | MUMPS | none |
| `tape_quench_usermat` | 1e-7 | MUMPS | none; 2 ms of 300 ms in 2.5 h |
| `racetrack_usermat` | 1e-7 | default | none; 70 s of 5000 s in 2.5 h |
| `pancake` | 1e-9 | MUMPS | none; 0.1 s of 10 s in 2.5 h, 12.5 GB |
| `corc_garber_effect`, `corc_periodic_bc` | 1e-10 | default, STRUMPACK | none; under 1 ms of 20 ms in 2.5 h |
| `rutherford` | 1e-9 | MUMPS | aborts at setup ( `clean_spfa` assertion ) with both binaries of the 2026-12-15 A/B |

"Default" means the deck names no `library`; the build picks the first available direct solver.

**Bottom line:** at least four decks quote a loss or a voltage that is off by more than 1 % because the
magnetic iteration stops too early, and nothing in their output says so.

## 2. Approach

A two-arm comparison per deck:

- **Arm A:** the deck as committed at `HEAD`.
- **Arm B:** the same copy with one edit, the magnetic `tolerance` set to `1e-11`.
- Same binary, mesh file, plugin build and `BELFEM_DATA`. One MPI rank, `OMP_NUM_THREADS=1`. Both arms keep
  the deck's `simulation time`; a run is stopped from outside ( wall cap, or a watcher that ends arm B once
  its IV table has passed arm A's last time ), because the controller fits steps to the end time
  ( `src/fem/doc/timestepping_strategy.md`, §3.2 ) and a shorter end time would change the grid.

**Decision rule.** A deck that FAILs gets `tolerance : 1e-11`, whatever the cause of the difference. A
tighter tolerance cannot add nonlinear error; if the difference is partly time discretisation, that is
reported against DR-220 ( R4 ) and does not keep the loose value. A deck that PASSes keeps its value.

**Is 1e-11 converged?** Shown so far only for `disk_ramp` ( 1e-12 agrees to 0.003 % up to 1.96 s, DR-218
row ). Every deck that changes therefore also gets a 1e-12 run to the same horizon ( R4 ); 1e-11 must be
within 1 % of it.

**STRUMPACK decks.** Five decks solve the magnetic system with STRUMPACK, whose outer GMRES stops at the
default relative tolerance of 1e-10 ( `src/sparse/strumpacktools.cpp` ). The controller measures the true
residual A x − b, not GMRES's estimate, so a step reaches 1e-11 only if the solves deliver it. The
screening shows they do: accepted residuals at 1e-11 had a maximum of 5.2e-12 on `gantry`, 9.8e-12 on
`tapestack2d_layered` and 1.0e-11 on `undulator2d`. The gate's `accepted at stall` count catches a deck
where they do not.

**Picard decks.** `undulator2d` and `helix` iterate with Picard only. Messe et al. 2023 state 1e-11 for the
Newton stage, but ε is the same residual for both schemes, so a Picard iterate at 1e-11 satisfies the same
balance; it may cost more solves. The screening run of `undulator2d` reached 1e-11 with 2179 solves against
2032 at 1e-8. Whether `undulator2d` should switch to Newton is outside this plan.

**Rejected alternative:** 1e-11 for every deck. Decks that already pass would pay more iterations for no
gain; Christian's ruling is that the value per deck follows from the gate.

**Note on cost:** tighter is not always slower. In the screening `tapestack2d_layered` took 2939 solves at
1e-11 against 5776 at 1e-7, and DR-218 records 1259 against 1365 for `disk_ramp`.

## 3. The gate

`/tmp/belfem_dr218/tolgate.py <dirA> <dirB> --tmin <T> [--loss]`. Each metric gets its own status; the deck
FAILs if any metric FAILs, is NOT SHOWN if no metric FAILs but one is missing, and PASSes otherwise.

1. **Voltage.** Horizon T = the smaller of the two arms' last `iv_results.csv` times; NOT SHOWN if T < T_min
   or if every voltage of arm B is zero. Counted: every `U_*` column whose peak in arm B is at least 1e-3 of
   the largest channel peak; the excluded channels are printed. Metric: rms over arm A's save times ≤ T of
   ( U_A − U_B ), divided by the channel's own peak in B; the worst channel decides ( O1, O3 ). Arm B is
   interpolated linearly onto A's save times; the script reports whether the grids match.
2. **Loss.** Q = ∫ `dotQ` dt over [ the later of the two first save times, the earlier of the two last
   readable save times ], both endpoints inserted, `dotQ` linear between saves, trapezoidal. NOT SHOWN if
   that interval ends before T_min. With `--loss` ( every deck whose Exodus output carries `dotQ` ), an arm
   with fewer than two readable files makes the loss NOT SHOWN, never absent. Metric |Q_A / Q_B − 1|.
3. **Information, not verdict:** accepted and rejected steps, steps accepted at stall, magnetic solves, the
   median and largest accepted residual, whether the accepted step sequences are equal, the worst max-norm,
   and the worst rms against the largest peak of all channels.

A deck that FAILed the screening and is NOT SHOWN in the gate stays open; it does not join the residue.

## 4. Steps

- [x] **R1 — sandbox.** `/tmp/belfem_dr218/` with the `HEAD` examples ( `git archive HEAD examples` ), the
      meshes from `/tmp/belfem_dr217/tol/*.mesh` ( Gmsh 4.15.2, `-format msh22` ), plugins built against
      `/tmp/belfem_relab/dev/src`. Binary `/tmp/belfem_relab/dev/build/bin/belfem`, built from `f1838ed`;
      `git diff f1838ed HEAD -- src config CMakeLists.txt share` is empty ( checked 2026-12-15 ), so it is
      the `HEAD` code. `BELFEM_DATA=/tmp/belfem_relab/dev/src/share`. Record the binary's sha256.
- [x] **R2 — reuse of arm A.** The runs of 2026-12-14 ( `/tmp/belfem_relab/runs/<deck>.dev` ) used this
      binary, that share and those plugins on the v0.9.5 decks. Checked 2026-12-15 by `diff` against
      `/tmp/belfem_relab/rel/src/examples`: for `costheta`, `dipole`, `disk_ramp`, `gantry`, `helix`,
      `rlc_circuit`, `tapestack2d_layered`, `tapestack_circuit`, `tapestack2d_racetrack`, `corc_twolayer`
      the deck differs from `HEAD` only by the `target iterations` line, which this binary ignores
      ( `cl_FEM_Controller.cpp`, token `"target iterations"` ), and every other file is identical. For
      these, arm A is that run and arm B is a copy of its directory ( deck, mesh, built plugin ) with the
      outputs removed and the one line edited. Fresh arm A for the others. Done 2026-12-15
      ( `/tmp/belfem_dr218/prep.sh`, `settol.py` ): every arm B differs from its arm A by the one line;
      binary sha256 `4ee728ef…4f9f94`. `corc_twolayer` dropped from the reuse list by O5.
- [x] **R3 — runs.** Arm B for every gated deck, the fresh arms A, at most 4 runs at once, none started
      while less than 8 GB is free. Caps and horizons in §5.
      **Scope cut 2026-12-15 ( Christian: "just test the relevant decks over night" ):** one night, the decks
      that can change. Run: `disk_ramp`, `disk_pulse`, `tapestack2d_layered`, `costheta`, `gantry`,
      `undulator2d` ( each with its 1e-12 bracket queued now ), `tape_with_contact_and_defect`, and the
      three O5 decks at 1e-7. Dropped, with the screening as their evidence: `dipole`, `helix`,
      `rlc_circuit`, `tapestack_circuit`, `tapestack2d_racetrack` ( all PASS in the screening, none with a
      thermal tolerance the screening's `sed` could have changed ); `tapestack3d_quench` ( 1e-9, 12 h per
      arm; recorded with the O5 gap ).
      **Done 2026-12-16.** Results ( `tolgate.py`, arm A 1e-7/1e-8 against B 1e-11, bracket B against C 1e-12 ):

      | deck | A vs B | worst metric | B vs C | cost B / A |
      |---|---|---|---|---|
      | disk_ramp | FAIL | loss 31× ( A 1968, B 61.8; A's dotQ 20–500× too high and growing ) | loss 3e-5 | 0.9 solves |
      | disk_pulse | FAIL | loss 2.6× ( to 0.425 s ) | loss 5e-6 | ≥ 35× steps, 0.425 of 0.5 s in the 2 h cap |
      | tapestack2d_layered | FAIL | loss 1.3 % ( U 0.55 % ) | 6e-7 | 0.5 solves |
      | costheta | FAIL | U 1.6 % rms | U 0.33 % | 2.5 solves |
      | undulator2d | FAIL | loss 1.7 %, U 3.7 % ( to 240 s ) | 0.27 %, U 0.88 % ( to 190 s ) | 2.2 solves; 240 of 540 s in 3 h |
      | gantry | FAIL | U 5.5 % on coils < 10 % of the largest peak, 2.1 % on the large ones; loss 0.10 % | U 4.6 % small coils, 0.74 % large; loss 0.08 % | 1.2 solves |
      | tape_with_contact_and_defect | FAIL | U 4.7 % on a 3.3 µV channel; loss 0.05 % | not run | 5× steps, 0.19 of 0.32 s in 3 h |
      | tapestack3d ( O5 ) | PASS | U 8e-8 to 3.0 s; both arms converge to round-off | — | 1.0 |
      | racetrack_usermat ( O5 ) | PASS | U 2e-7 to 200 s; both near round-off | — | 1.0 |
      | tape_quench_usermat ( O5 ) | NOT SHOWN | B wrote no IV row; 12 Picard stalls at ~1.2e-10 ( −99.4 dB, 10·log10 ), Newton escalation stays there, each ends in a step cut, Δt held at ~5 µs | — | 0.74 ms against A's 5 ms in 2.5 h, ~7× |

      No arm B accepted at stall or ended in a floor abort. Gantry's small coils differ by ~5 % between
      1e-11 and 1e-12 as well, with different accepted step sequences, so that part is not a tolerance
      effect. Gate-script defect found: a loss of 0 in both arms ( costheta writes no dotQ ) scores PASS
      instead of NOT SHOWN.
- [x] **R4 — bracket and attribution.** For every deck that FAILs: ( a ) a 1e-12 run to the same horizon;
      1e-11 must be within 1 % of it, else the deck goes back to Christian. ( b ) If the accepted step
      sequences differ, both arms again with `adapt timestep : false` and `initial timestep` = `maximum
      timestep` = arm A's median accepted step. A rejection still halves the step
      ( `Controller::reset_timestep` ), so the result counts only if the script reports equal accepted
      sequences. It is limited evidence: it says whether the difference survives on that one sequence, and
      it is reported against DR-220. It does not change the decision rule of §2.
      **Done 2026-12-16.** ( a ) Brackets pass for costheta, disk_ramp, disk_pulse, tapestack2d_layered,
      undulator2d; gantry passes on coils with at least 10 % of the largest peak ( 0.74 % ) and in loss
      ( 0.08 % ), its smaller coils differ by ~5 % at 1e-11 against 1e-12 as well — Christian 2026-12-16:
      1e-11, the small-coil spread goes to DR-220 as evidence. tape_with_contact_and_defect has no bracket.
      ( b ) not run: Christian's decisions made it moot.
- [x] **R5 — values.** FAIL → `tolerance : 1e-11`. If arm B accepted any step at stall or ended in a floor
      abort, the deck goes back to Christian with the numbers instead; more rejected steps alone is the
      ordinary cost of a tighter target and is not a veto. PASS → unchanged. NOT SHOWN → see O5.
      **Done 2026-12-16:** 1e-11 in costheta, disk_ramp, disk_pulse, tapestack2d_layered, undulator2d, gantry,
      tape_with_contact_and_defect ( FAIL ) and tapestack3d, racetrack_usermat ( O5 ). tape_quench_usermat ( O5 ): 1e-10,
      not gated — at 1e-11 its residual floors at ~1.2e-10 ( Christian 2026-12-16, after the code jury caught my
      misreading of the dB column ).
      Costs accepted by Christian 2026-12-16: disk_pulse ≥ 35× steps, tape_with_contact 5×.
- [x] **R6 — edits.** The changed `input.conf` lines. `examples/tapestack3d_quench/README.md` says the deck
      tightens "both nonlinear tolerances to 1e-9"; it is rewritten to the values the deck then has. In
      `doc/input_file_reference.md` §4.2, row `tolerance`: one sentence that the default of 1e-6 is too loose
      for loss and voltage with a power-law superconductor and that Messe et al. 2023 ( §4, after Eq. 13 )
      iterate to 1e-11; and the stale line citations of that row ( `:2911-2918`, and the section reference
      above the table ) replaced by tokens. No key changes its meaning, so `doc/input_schema.yaml` does not
      change. The touched paragraph and every touched README sentence get the Codex language sweep. Deck
      comments next to a changed value follow `doc/commenting_guidelines.md`: at most one short line, no
      dates, no register IDs; `scripts/check_comments.py` runs on every committed path.
      **Done 2026-12-16.** No deck comment was added. The `tapestack3d_quench` README now says its magnetic
      1e-9 is looser than `tapestack3d`'s 1e-11 and untested over a quench; `disk_pulse` README states the
      run time. Codex sweep ( gpt-6-luna/medium ) applied, with its factual flag ( "the example decks" → "ten
      of the example decks" → "nine" after the quench deck went to 1e-10 ). check_comments and check_citations clean.
      Code-jury fixes ( Christian 2026-12-16, all five ): the `tapestack3d_quench` deck comment, the `disk_pulse`
      README's window ( 5–425 ms ), "may be too loose … about 30", the gate's channel floor over both arms ( and a
      zero loss is left out when `--loss` is not asked ), and the remaining §4.2 line citations → tokens. A second
      luna sweep over the two revised sentences, applied. Gate output regenerated: verdicts unchanged.
- [x] **R7 — code jury and close.** The diff of R6, the gate script and the gate output for every deck go to
      Codex and Grok. Then the register: DR-218 is struck only if every deck that FAILed now runs at 1e-11
      with its bracket passed, and the decks without a full-horizon verdict are named with the interval
      their evidence covers ( O5 decides whether that is enough ); devlog; commit.

## 5. Horizons and caps

T_min is the time by which the deck has shown what its loss or voltage depends on: the hold after a ramp,
or a defect that switches on. "Full" is the whole `simulation time`. Wall times are from the 2026-12-14 runs
at the shipped tolerance.

| Deck | Sim. time | T_min | What T_min covers | Cap | Arm A |
|---|---|---|---|---|---|
| `costheta` | 12 s | full | 10 s ramp and hold | 1 h | reuse |
| `dipole` | 2 s | full | one period | 1 h | reuse |
| `disk_ramp` | 2 s | full | ramp and hold | 2 h | reuse |
| `disk_pulse` | 500 ms | full | pulse, hold, relaxation | 2 h | fresh |
| `helix` | 20 s | full | ramp and hold | 3 h | reuse |
| `rlc_circuit` | 80 ms | full | discharge | 3 h | reuse |
| `tapestack2d_layered` | 15 s | full | ramp and hold | 2 h | reuse |
| `gantry` | 15 s | 12 s | 10 s ramp and 2 s hold | 4 h | reuse ( reached 14 s ) |
| `tapestack_circuit` | 150 ms | 100 ms | transient | 8 h | reuse ( reached 115.7 ms ) |
| `tapestack2d_racetrack` | 20 ms | 10 ms | half the run | 3 h | reuse ( reached 11.3 ms ) |
| `undulator2d` | 1200 s | 540 s | as far as arm A reached | 4 h | fresh |
| `tape_with_contact_and_defect` | 1 s | 300 ms | past the sigmoid | 4 h | fresh |
| `tapestack3d_quench` | 10 s | 4 s | defect fully on at 3.5 s | 12 h | fresh ( 1.7 s took 2.5 h ) |
| `corc_twolayer` | 15 s | O5 | hold needs 11 s, about 12 h at 2.2 s per 2.5 h | — | — |
| `tapestack3d` | 10 s | O5 | hold needs 10 s, about 20 h | — | — |
| `racetrack_usermat` | 5000 s | O5 | 70 s of 5000 s took 2.5 h | — | — |
| `tape_quench_usermat`, `pancake`, `corc_garber_effect`, `corc_periodic_bc` | — | O5 | too slow ( §1 ) | — | — |
| `rutherford` | — | — | setup abort | — | — |

Estimated wall time for the gated rows with 4 runs at once: about 14 h, plus 1e-12 brackets for the decks
that FAIL ( about 6 more runs ). Two nights.

## 6. Screening evidence ( not the gate )

`/tmp/belfem_dr217/tol/<deck>.{ship,1e-11}`, run on 2026-12-14 with the binary of `89877c4` ( the same
step rule as `HEAD` ). Two reasons it cannot be the gate: its `sed` changed **every** line that begins
with `tolerance`, the thermal ones included, and most runs were stopped early to free the machine. It
is the reason for the expectations in §1. It also shows the trap R1 avoids: `tapestack3d` and
`tape_with_contact_and_defect` aborted at setup in arm B because the thermal tolerance of 1e-11 was below
the PETSc thermal linear tolerance ( `Controller::check_iterative_solver_headroom`, which gates PETSc only ).
No deck uses PETSc for the magnetic field.

## 7. Open questions

- **O1 — normalisation of the voltage.** Per channel ( the script ) or against the largest channel?
  On `gantry` one coil's voltage, 0.4 % of the largest, moves by 108 % of itself, while against the
  largest peak the worst rms is 1.1 %. Per channel is stricter and is what a user reading that coil sees.
  **RESOLVED 2026-12-15 → per channel** ( Christian ).
- **O2** — merged into O5.
- **O3 — rms or max.** The register says "within 1 %". The script reads rms over the horizon for voltage
  and the integral for loss; the max-norm is printed and is several times larger on decks with sharp
  transients ( `costheta` 1.6 % rms, 11.7 % max ). **RESOLVED 2026-12-15 → rms** ( Christian ).
- **O4 — a wrong citation.** The 1e-11 criterion and the checkerboarding passage are in Messe et al. 2023,
  §4 "Time stepping strategy", after Eq. 13 ( p. 8 of the extraction ), not in §2.7 "Kernel" as the DR-218
  row says. The row is corrected when it is next rebuilt. `CLAUDE.md` cites the 1e-11 rule without a
  section; its routing line "Why isn't this converging? → Messe et al. 2023 §2.7" points at the kernel
  section, which discusses direct solvers, and is left as it is.
- **O5 — decks that cannot be gated over their hold or quench in reasonable time** ( `corc_twolayer`,
  `tapestack3d`, `racetrack_usermat`, `tape_quench_usermat`, `pancake`, `corc_garber_effect`,
  `corc_periodic_bc` ). Either keep their values and record the evidence gap, or set 1e-11 on the strength
  of the literature and the decks that were gated, with a short run of arm B to show the deck still runs.
  **RESOLVED 2026-12-15** ( Christian ): `tapestack3d`, `racetrack_usermat` and `tape_quench_usermat` ( the
  three at 1e-7 ) get 1e-11, each with a 2.5 h run of both arms to show it still runs and what it costs; the
  four at 1e-9 and 1e-10 keep their values and are recorded with the evidence gap.
- **O6 — closure.** The register's criterion is "every example … within 1 %". With O5 open, that cannot be
  met in full. Christian decides whether DR-218 is struck with a named residue ( as DR-217 was ) or stays
  open.

## 8. Audit trail

- Exchange: `tmp/ai_exchange/review_example_deck_tolerances.md`
- Screening comparison: `/tmp/belfem_dr217/tol/`; gate script `/tmp/belfem_dr218/tolgate.py`, copy for the
  jury at `tmp/ai_exchange/review_example_deck_tolerances_tolgate.py`
- Plan jury round 1 changed: the shipped-tolerance table ( `helix` 1e-6, `tapestack2d_racetrack` 1e-7 ), the
  solver sentence ( five STRUMPACK decks ), the gate script ( per-metric verdicts, loss interval clipped at
  both ends, expected loss never silently dropped, zero-voltage rule, stall count, step-sequence check ),
  R3 ( no shorter end time ), R4 ( a bracket for every changed deck; the fixed sequence as limited
  evidence ), R5 ( a stall accept is the veto, not extra rejections ), R6 ( no claim that every example
  uses 1e-11 ), the horizons ( `tapestack3d_quench` to 4 s; early-ramp-only windows moved to O5 ).
