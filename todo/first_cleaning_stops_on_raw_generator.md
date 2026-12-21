# The first cleaning stops setup on a generator that recombination would replace

**Date:** 2026-12-17
**Purpose:** `examples/rutherford` stops at setup on its 4 mm air mesh although both cuts the solver would use are
thin. The run stops earlier, in the cleaning at the end of the `Cohomology` constructor, on a raw generator
that the recombination replaces a moment later. This plan makes that first test provisional.
**Module:** `src/homology`: closed core (`cl_Cohomology`), one call in `cl_CutFactory`
**AIs involved:** Claude (plan, model), Codex and Grok (audit)
**Status:** TRIED IN A SANDBOX on Christian's order (2026-12-17), two code juries: safe to propose to Gregory, with open points (§9). The
repository's source is not modified. Option A is not enough for every mesh: at 4.5 mm the final cut is not thin. A second patch in
an open file, the shift of appendix A, was tried on 2026-12-18 and makes 4.5 mm set up with the right currents (§10).
**The code change is in the closed core: Gregory makes it or authorizes it** (protocol §7.1). Debt register: DR-223.

> **Scope guards:**
> - A deck that sets up today gives the same cuts, bit for bit.
> - No change to reduction, Smith form, recombination or the thin-cut test itself.
> - A final cut without a thin representative still stops the run. Thick cuts stay out of scope.

---

## 1. Current behaviour and how it fails

`CutFactory::compute_cohomologies` does three things in a row (3D and 2D, every algorithm, when homologies are
suggested):

1. `new Cohomology( … )`. It computes a raw basis of H¹ and **ends with `clean()`** (first cleaning).
2. `updatekGeneratorsFromHomology`. It replaces the generators by integer combinations: one row per terminal condition,
   the rest free cuts.
3. `clean()` again (second cleaning), on the generators the solver gets.

Each cleaning asks, per generator, whether the class has a representative with coefficients in {−1, 0, 1}
(row U2: yes iff no closed walk of `N` steps has a pairing above `N`). If not, it aborts with "no thin cut exists here".
Both print the same text, so the message does not say which one stopped.

**Measured on the 4 mm mesh** (devel f1838ed, `-v 4`, `tmp/ai_exchange/dr223/run_4mm_verbose.txt`): the log ends inside
"Computing Smith normal form", before its "done" line and before any "rectified" line. It is the **first** cleaning. On
the 3 mm mesh the log shows both.

**BELFEM's raw generators on that mesh**, from the probe build's log (unmodified reduction, logging only), mapped onto an
independent model of the mesh (`dr223/raw_class.py`, output `raw_class_4mm_output.txt`). `m` is the loop around a tape, `a` the
two-edge axial loop in the outer air. A thin cut may cross `a` at most twice.

| generator | pairing with (m, a) | thin? | used by the solver? |
|---|---|---|---|
| raw 0 | (−3, −4) | **no** | no, replaced in step 2 |
| raw 1 | (1, 1) | yes | no, replaced in step 2 |
| terminal cut after step 2 | ±(1, 1) | yes | yes |
| free cut after step 2 | (0, −1) | yes | yes |

The two rows "after step 2" use the Lean campaign's transcription of the recombination, not BELFEM itself, because
BELFEM never gets there. They are the same for either generator order, either sign, and one or both terminal columns
visible. BELFEM sees one column on a periodic deck, because the slave edges are not in the complex; the transcription then
prints `exact: False`, which is expected there (Lean campaign, report 06). The test that counts is the pairing with the
folded loop `m`, and it is ±1.

**Bottom line:** the abort is true of raw generator 0, and in the model it is irrelevant to the deck. Only G1 shows that for BELFEM. The raw basis comes from the order of the
reduction, so it can change with every mesh. That explains why 3 mm passes, and would explain why the deck set up in
September 2026 on another 4 mm mesh (15 073 nodes, today 15 100). That old mesh was not rerun.

This is improvement V6 of the Lean campaign (`tmp/cohomologies/todo/improvements.md`). Its record said the early stop was possible in principle
and not seen in 360 model runs. `rutherford` is the first real case.

## 2. Why the first test can be provisional

- **The recombination does not need thin generators.** It uses only the pairings with the suggested loops. Those
  depend on the class alone if the loop is closed (Lean, `Pairing.lean`, row P1). Cleaning stays inside the class.
- **The second cleaning tests everything the solver gets**, so no thick cut can slip through. It does not test the
  current: see G-f.
- **Closed loops are a reading, not a check.** Bulk loops are boundaries; thin-shell curves are closed by
  `close_terminal_loop`. Two exceptions are on record (row P1). On those a cleaned and an uncleaned generator could pair
  differently. This concerns only a generator the first cleaning could not clean, so only decks that stop today.

The jury of August 2026 (`devlog/dl20260825_spfa_double_run_jury.md`) voted to keep both cleanings and left one question to a
product decision: whether an early stop on a raw class may be hidden. This plan keeps both cleanings
and answers that question with a case where the early stop is wrong.

## 3. The change

**Recommended, A: provisional first cleaning.**

1. Both constructors get an argument, default as today. `CutFactory` sets it at its four construction sites when homologies
   are suggested. It reaches only the constructor's own cleaning. It is **not** a member that the second `clean()` could read.
2. With it, a raw generator without a thin representative is **left as it is**. The branch sits directly after the first
   feasibility test: before the diagnostic block, which changes flags and element levels and writes `error.exo`, and before the
   greedy sweeps and the unit test.
3. That branch clears the potentials `tTheta` (the solver keeps old values at unchanged size), steps the generator counter and the
   progress bar, logs one line at the default level, and goes on.
4. If any generator was left, the whole of `remove_cut_pockets` is skipped in this first call, because it ends with a unit
   test. The clean-up of flags and progress bar still runs.
5. New refusals in the recombination (G-c, G-f), active only after a generator was left.
6. The second call stays strict and still aborts.

| Alternative | Why not |
|---|---|
| B: skip the first cleaning when homologies are suggested (V6 as written) | Simpler and saves one pass, but the cleaning result depends on its starting point, so most decks would get other cut surfaces (not those whose raw generators are already thin). Same classes, but every reference result would need a new comparison. Gregory may prefer it (O1) |
| C: shift the terminal cut by the free cut (first version of this plan) | Acts after step 2, which the failing run never reaches. Not needed here. Kept in appendix A for a deck whose **final** cut is not thin |
| D: finer air mesh (3 mm, the deck today) | Works by the accident of the raw basis. 1.5 times the nodes |

## 4. What could break

| # | Risk | Answer |
|---|---|---|
| G-a | Direct users of the constructor rely on clean generators (four test files; the factory without suggested homologies) | flag default unchanged |
| G-b | `remove_cut_pockets` aborts on a coefficient above 1 and reads the other generators for overlap | skipped if any generator was left |
| G-c | Uncleaned coefficients are larger (23 here), and the recombination multiplies `int` | here far from overflow (23 × 3). In general not bounded: form the pairings and the sums of step 2 in 64 bit and refuse above the limit `clean_spfa` already uses (0x3FFFFFFF). The Smith routine itself: O3 |
| G-d | A final cut may pass U2 and still stop in the pruning guard, or be realized wrongly (row T1) | same risk as for every deck today; G1 looks at the current per crossing |
| G-f | **Wrong current instead of a stop.** If one bracket holds k crossings of one conductor, the recombination uses the transposed Smith diagonal and the cut pairs k² instead of 1 with the group's loop. This exists today (`devlog/dl20260919_smith_inverse_report_for_gregory.md`), but a raw generator that is not thin may hide it behind the first abort | refuse unless the terminal rows reproduce the requested conditions on every visible column. (`s < t` is not enough: pairings (80, −40; 2, −1) have factor 1 and still give twice the current.) Where a generator was left; for all decks: O4 |
| G-g | Symmetry planes: cleaning may fire nodes on them (DR-208, finding 1) | exists today, and a left generator is not fired at all in the first call. Named for Gregory, no change here |
| G-e | The message does not say which cleaning stopped | the factory can only reach it in the second cleaning now; the log line of item 3 precedes it. Text unchanged |

## 5. Ordered steps

- [x] **R1**: find out which cleaning stops and what the raw classes are (§1).
- [x] **R1b**: jury round 2 and amendment.
- [ ] **R2**: Gregory rules on O1. Nothing below starts before that.
- [ ] **R3** (after: R2; Gregory, or an AI with his named authorization): the change of §3.
- [ ] **R4** (after: R3): tests in `tests/homology`:
      (i) a raw generator that is not thin. The constructor takes its generators from the reduction, so the fixture must be found:
      search small two-hole meshes, or split the recombination test off with `set_coefficient` as `test_CutData.cpp` does;
      without the argument the constructor aborts, with it the generator is unchanged and no `error.exo` is written;
      (ii) the same through recombination and second cleaning: thin cuts, and pairing ±1 with the terminal loop folded onto
      the master plane; (iii) a final class without a thin representative still aborts; (iv) a thin basis comes out identical to
      today's with the argument; (v) two crossings in one bracket are refused; (vi) a feasible generator after a left one.
- [x] **R4b**: sandbox trial and two code juries (§9).
- [x] **R4c**: sandbox trial of the shift (appendix A) in an open file, two code juries (§10).
- [ ] **R5**: code jury on Gregory's version.
- [ ] **R6**: gates below.
- [ ] **R7**: `cohomology_algorithms.md` ("Cleaning runs twice"), `homology_usage_guide.md` (promises clean generators from every constructor), devlog, DR-223, rutherford's air mesh (O2).

## 6. Gates

- [ ] **G1** the 4 mm deck sets up, and at `I_1 = 30 A` each crossing carries 30 A within 3 %, and Ampère around the cable gives
      5 × `I_1` within 1 %, measured at z = L/2 as in September 2026 (then 29.5 to 30.0 A and 4.998 × `I_1`, with another tape material).
      Same measurement on the 3 mm deck with today's code as control.
- [ ] **G2** the nine periodic examples (`rutherford` on its 3 mm mesh) and two others (`racetrack_usermat`, `tape_quench_usermat`): cuts identical before and after, computed fresh (an existing `.bfm`
      would skip the cohomology). Compare cut sidesets, abstract nodes, duplicates and relinked elements.
- [ ] **G3** `make check-fast` (Christian runs it).

## 7. Open questions

- **O1** (Gregory): A or B, and who writes it.
- ~~**O5** (Christian, Gregory): also try the shift of appendix A, for meshes like 4.5 mm?~~ Tried on Christian's order (§10).
- **O6** (Gregory): should the shift go in with option A, later, or not at all? It lives in an open file and needs one call in `CutFactory`.
- **O7** (Gregory): the shift's guard recognises five crossings in one bracket on every mesh tried and on no other deck. Use the same
  test as an always-on refusal (O4)?
- **O2** (Christian): after the fix, should `rutherford` go back to the 4 mm air mesh?
- **O3** (Gregory): 64-bit arithmetic inside the Smith routine as well? Not needed for any known deck.
- **O4** (Gregory): refuse `s < t` for every deck, not only where a generator was left? It would stop decks that run today with k² times
  the pairing. No shipped deck has more than one crossing per bracket.

## 8. Audit trail

Exchange: `tmp/ai_exchange/review_terminal_cut_free_shift.md` (round 1, on the first version) and
`tmp/ai_exchange/review_first_cleaning.md` (round 2, on this one).
- Round 1, Codex: the constructor also cleans, so the planned change might never be reached. **Confirmed** by the verbose
  run; it refuted the first version. Codex also derived that thin raw generators would have bounded the recombined one.
- Round 1, both: division by a negative pairing must round inwards; trial arithmetic in 64 bit; the free cut must be a
  surplus row; `I_2` shifts by `−q I_1`. They apply to appendix A only.
- Round 2 (Grok's first run failed with HTTP 403, the rerun passed): both confirm the cause and prefer A. Codex added G-f, the 64-bit
  sums, `tTheta` and the branch point; Grok added that the argument must not stick to the second call, and asked for the 3 mm control.
  Not followed: Grok's doubt about the terminal columns (tested, same result) and about the Lean file (it compiles).

## 9. Sandbox trial, 2026-12-17

Copy of b2ef022 in `/tmp/belfem_dr223`, release, Blaze. Patch, tests, scripts and results: `tmp/ai_exchange/dr223/` (`dr223.diff`,
`dr223_tests.diff`). Juries: `review_dr223_sandbox_fix.md`, `review_dr223_sandbox_fix_r2.md`.

| Gate | Result |
|---|---|
| Homology tests | 65 of 65, 7 of them new |
| Deliberate faults in the patch | 6 noticed. Not noticed by a test: `tTheta` not cleared; zero columns not skipped. Not tried: pairing range check removed |
| `rutherford`, setup | without the patch it stops at 6, 4.5, 4 mm and passes at 8, 5, 3.5, 3, 2 mm. With it only **4.5 mm** stops, in the second cleaning |
| G1 | 29.62 to 30.01 A in every crossing at 30 A, on 3, 4 and 6 mm. Ampère around the cable (Codex, independent): 149.9 to 150.1 A |
| 3 mm, with and without patch | fields agree to 3e-11 |
| G2 | 15 example decks (all nine periodic ones) and 8 `rutherford` variants that set up today: same stored cuts. `gantry` and `tapestack2d_racetrack` store the same curve segment ids in another order, and do so from run to run without the patch |
| Five crossings in one bracket | refused at 4, 4.5, 6 mm. Accepted as today at 3, 3.5, 5 mm: the unpatched 5 mm run gives **16.6 A per crossing for 3.33 A requested** |
| G3 `make check-fast` | not run |

- `I_2` is −0.094 A at 3 mm and 29.906 A at 4 and 6 mm. The terminal cut there contains the free cut once, so `I_2` shifts by `I_1`.
  The field is the same. Nobody should read `I_2` as a physical current without that.
- **4.5 mm:** the final terminal cut fails on a loop of 90 edges. In the model's basis `g + k f` is thin for k = −1, 0, 1 (BELFEM's recombined cut is the model's `g + 2 f`), so a thin cut with the
  same current exists and the message "no thin cut exists here" is wrong for this mesh. Appendix A would find it.
- **Thick cuts** (`thick_cut_overlay_block.md`, O13): the branch keeps the integer coefficients and records a status that every cleaning
  rewrites, so a left raw generator is never a reason for a thick cut. O13 still needs its own policy and a readable status. The flag must
  not become that policy.
- **Open:** integer range in the Smith routine, the kernel step and the product before the new checks (O3, Codex has examples with entries of
  50 000; largest here: 23). Coefficients of the coboundary are not in the range check. A zero column is taken as a loop on the slave plane,
  without proof. No periodic unit test.

## 10. Sandbox trial of the shift, 2026-12-18

Second patch on top of §9, same sandbox. New open file `src/homology/fn_shift_terminal_cuts.{hpp,cpp}` and one call in
`CutFactory::compute_cohomologies` between the recombination and `clean()`. The closed core is not edited by it. Patch, tests and
evidence: `tmp/ai_exchange/dr223/` (`dr223_shift.diff`, `dr223_shift_tests.diff`). Juries: `review_dr223_shift.md`, `review_dr223_shift_r2.md`.
The corrections after the second jury only add refusals and were not audited again.

**What it does.** For each terminal cut `g` with coefficients beyond ±1 it runs the feasibility test of `clean_spfa`. On failure the loop
gives `N`, `P = ⟨g,γ⟩`, `Q = ⟨f,γ⟩`, and the interval `|P + q Q| ≤ N` is intersected and bisected until a `q` passes the test or none is
left. Then `g ← g + q f`. A `q` is only returned after it passed the test, so wrong bounds cannot produce a wrong cut, and `clean()`
still runs afterwards.

**It changes nothing unless all of this holds** (each item is a test):
1. the generators are the terminal cuts and exactly one free cut;
2. the free cut pairs with no terminal loop;
3. each terminal cut pairs +1 with its input loop, −1 with its output loop (3D), 0 with the loops of other conditions. A loop that no
   generator sees is not tested (slave plane), but one loop per condition must be seen;
4. every terminal loop is closed on the edges of the complex after the fold;
5. coefficients and pairings stay in the integer range;
6. the cut fails the test at `q = 0`.

| Gate | Result |
|---|---|
| Homology tests | 81 of 81, 16 of them for the shift (two-hole and three-hole strip, periodic bar with a hole) |
| Deliberate faults in the new file | 19: 17 fail a named test, one crashes the test binary, one is not noticed (closure tested without the fold) |
| `rutherford` 4.5 mm | loop of 90 steps, `P = −95`, `Q = 45`, interval 1 … 4, `q = 2` passes. Setup passes |
| G1 at 4.5 mm | 29.62 to 30.01 A per crossing at 30 A on three planes, 149.45 A at L/2. Ampère (Codex, independent): 150.0000 A. `I_2 = −0.094 A` |
| G2 | 30 decks and meshes that set up with §9 alone: same stored cuts (15 example decks, 12 `rutherford` air sizes from 2 to 8 mm, 3 five-crossing variants) |
| `rutherford`, 13 air sizes | 8, 7, 6, 5.5, 5, 4.5, 4.2, 4, 3.8, 3.5, 3, 2.5, 2 mm all set up. Without any patch 6, 4.5 and 4 mm stop |
| Five crossings in one bracket | item 3 fails and is logged at 3, 3.5, 5 and 8 mm, on no other deck. 3, 3.5, 5 mm still set up as today (O4, O7) |
| G3 `make check-fast`, debug build, Armadillo, MPI > 1 | not run. The full run used an earlier build of the patch; the final build stores the same cuts |

- **Found by the juries and closed.** Before the shift, a wrong terminal cut that was also not thin stopped setup by accident. The shift
  would have removed that stop in three cases: a cut that pairs a multiple with its loop (item 3), an open terminal chain (item 4), a
  second surplus cut that pairs with a terminal and carries part of the current (item 1).
- **`I_2` after a shift** is the free coefficient of the new basis, `x − q I_1`. `q` is not unique, so `I_2` is a basis-dependent number.
- **Thick cuts:** the shift is one way to get a thin cut and must not be the policy. The call is unconditional today because
  `clean()` refuses every non-unit cut. With O13 the factory decides: try the shift, then a thick cut, or a thick cut directly.
  The helper returns a count; a status per cut is still owed.
- **Open:** the helper repeats conventions of the closed core (arcs, slave fold, in/out order); a drift fails closed. Slave-plane
  loops are not tested, as in §9. A loop shared by two conditions stops the shift if it is visible and is not recognised if it is not.
  Decks with more than one free cut never get a shift.

## Appendix A: contingency, if a final terminal cut is not thin

A terminal cut `g` may be replaced by `g + q f`, with `f` a free cut: the terminal pairings stay (row P4), and the field
as a cochain stays too (`field_same_after_shift`). For one free cut, `q` can be found exactly: each failing walk with `N`
steps and pairings `P = ⟨g,γ⟩`, `Q = ⟨f,γ⟩` leaves only `|P + q Q| ≤ N`. Intersect, take the middle, repeat. `Q = 0` or an empty
interval proves that no shift works. Round the bounds to the inside of the admissible range for either sign of `Q`. In the model this solved all
153 starts on three meshes. Thin multiples: k = −1 … 1 at 4 mm, −2 … 2 at 3 mm, −3 … 3 at 2 mm. **A mesh that
needs it is now known: `rutherford` at 4.5 mm (§9).** A separate step in an open file, not part of option A.

```lean
import CohomologyProofs.UnitRep

/-! Which integer shifts `k` can make `g + k f` unit. `γ` is a closed chain, the certificate. -/

namespace CohomologyProofs

variable {E V : Type*} [Fintype E] [Fintype V] [DecidableEq V] (src tgt : E → V)

/-- Every shift with a unit representative keeps the pairing with `γ` within the length of `γ`. -/
theorem shift_in_range (g f γ : E → ℤ) (hγ : ∀ v, bdry src tgt γ v = 0) (k : ℤ)
    (h : ∃ θ : V → ℤ, ∀ e, |g e + k * f e - (θ (tgt e) - θ (src e))| ≤ 1) :
    |∑ e, g e * γ e + k * ∑ e, f e * γ e| ≤ ∑ e, |γ e| := by
  by_contra hlt
  push Not at hlt
  obtain ⟨θ, hθ⟩ := h
  refine no_unit_rep_of_long_pairing (fun e => g e + k * f e) γ ?_
    ⟨fun e => -(θ (tgt e) - θ (src e)), ?_, fun e => by simpa [sub_eq_add_neg] using hθ e⟩
  · have : ∑ e, (g e + k * f e) * γ e = ∑ e, g e * γ e + k * ∑ e, f e * γ e := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun e _ => by ring
    simpa [this] using hlt
  · have h0 := pairing_coboundary_eq_zero src tgt (fun _ => False) θ γ (by simp) (fun v _ => hγ v)
    simp only [neg_mul, Finset.sum_neg_distrib, h0, neg_zero]

/-- A certificate that the free cut does not see rules out every shift at once. -/
theorem no_shift_of_blind_certificate (g f γ : E → ℤ) (hγ : ∀ v, bdry src tgt γ v = 0)
    (hf : ∑ e, f e * γ e = 0) (hlong : ∑ e, |γ e| < |∑ e, g e * γ e|) :
    ¬ ∃ k : ℤ, ∃ θ : V → ℤ, ∀ e, |g e + k * f e - (θ (tgt e) - θ (src e))| ≤ 1 := by
  rintro ⟨k, h⟩
  have := shift_in_range src tgt g f γ hγ k h
  rw [hf, mul_zero, add_zero] at this
  omega

/-- The admissible shifts lie between bounds that hold for all certificates seen so far. If a lower
bound from one exceeds an upper bound from another, no shift works. -/
theorem no_shift_of_empty_interval (g f : E → ℤ) (lo hi : ℤ)
    (hlo : ∀ k : ℤ, (∃ θ : V → ℤ, ∀ e, |g e + k * f e - (θ (tgt e) - θ (src e))| ≤ 1) → lo ≤ k)
    (hhi : ∀ k : ℤ, (∃ θ : V → ℤ, ∀ e, |g e + k * f e - (θ (tgt e) - θ (src e))| ≤ 1) → k ≤ hi)
    (h : hi < lo) :
    ¬ ∃ k : ℤ, ∃ θ : V → ℤ, ∀ e, |g e + k * f e - (θ (tgt e) - θ (src e))| ≤ 1 := by
  rintro ⟨k, hk⟩
  have h1 := hlo k hk
  have h2 := hhi k hk
  omega

/-- The bounds one certificate gives when the free cut sees it, for a positive pairing `Q`. -/
theorem bounds_of_certificate (P Q N k : ℤ) (h : |P + k * Q| ≤ N) : -N - P ≤ k * Q ∧ k * Q ≤ N - P := by
  have := abs_le.mp h
  constructor <;> linarith [this.1, this.2]

/-- The current shift `q` fails its own certificate, so the next interval does not contain it: the
number of candidates drops at every step. -/
theorem current_shift_excluded (P Q N q : ℤ) (h : N < |P + q * Q|) :
    ¬ (-N - P ≤ q * Q ∧ q * Q ≤ N - P) := by
  rintro ⟨h1, h2⟩
  exact absurd (abs_le.mpr ⟨by linarith, by linarith⟩ : |P + q * Q| ≤ N) (not_le.mpr h)

/-- Imposed current `I` on `g`, free coefficient `x` on `f`: the same field with `g + q f` and
the free coefficient `x - q I`. The map `x ↦ x - q I` is a bijection because `x` is unconstrained. -/
theorem field_same_after_shift {R H : Type*} [CommRing R] [AddCommGroup H] [Module R H]
    (g f : H) (I x q : R) : I • g + x • f = I • (g + q • f) + (x - q * I) • f := by
  simp only [smul_add, sub_smul, smul_smul, mul_comm q I]
  abel

end CohomologyProofs
#print axioms CohomologyProofs.shift_in_range
#print axioms CohomologyProofs.no_shift_of_blind_certificate
#print axioms CohomologyProofs.no_shift_of_empty_interval
#print axioms CohomologyProofs.current_shift_excluded
#print axioms CohomologyProofs.field_same_after_shift
```
