# The piecewise resistivity law jumps for n < 4

**Date:** 2026-12-28
**Purpose:** make `resistivity type : piecewise` continuous in J for every n > 1; it stalls `tapestack3d_quench` near 89 K
**Module:** `src/physics/materials`
**AIs involved:** Claude (Opus 5.6); analysis Fable
**Status:** PLAN, ruled by Christian 2026-12-28 ("fix the slope"), plan approved with changes by Fable, Astra and Grok ( all formulas confirmed; changes to tests and wording folded in )

> **Scope guards:** n >= 4 keeps its results bit for bit. No material data is touched. The Bezier root near
> n = 7, the zero dB tangent in the blend and the kinks of the tangents stay as they are.

## Defect

Between J1 = Jc 10^(2.5/n) and J3 = J1 (rho_n/rho_1)^(1/m), m = `mNff` = 3, the law is a quadratic Bezier
curve in log J, log rho with the middle point J2 = J1 (rho_n/rho_1)^(1/(n-1)). It is a function of J only
for J2 <= J3, that is n - 1 >= m. For n < 4 the curve passes J3 and turns back; the code takes the first
crossing, so rho steps at J3 from rho_n (rho_1/rho_n)^q, q = (2(4-n)/(7-n))^2, to rho_n. At the stalled point
of the quench run (89.21 K, n = 3.16) that is 45 % to 100 %. The log shows one point crossing J3 back and
forth while the magnetic residual cycles; with a law without the step the run passed.

## Fix

For n - 1 < m the blend is the straight line of slope m in log-log space, the limit of the present blend at
n - 1 = m:

    rho = rho_1 (J/J1)^m ,   J1 < J <= J3        ( rho = rho_n at J3 by the definition of J3 )
    drho/dJ = m rho / J
    drho/dT = -(1 + m) rho dln(J1)/dT ,  dln(J1)/dT = Jc'/Jc - 2.5 ln(10) n'/n^2
              ( rho_1 J1 = ec 10^2.5 , so dln(rho_1) = -dln(J1) )
    drho/dB = 0, as in the present blend

What stays or is new: at n = 4 the value is continuous, but dT jumps if n depends on T; for n < 4 the
slope jumps at J1, from n - 1 to 3, and at J3, from 3 to 0 ( for n > 4 the Bezier curve arrives at J3 with slope 0 ). If rho_1 > rho_n ( very small Jc ), rho drops at J1, for every n, as before. The dT formula
assumes that the floor `mRhoMin` does not bind; it is zero and has no setter.

## Steps

- [ ] **R1** `powerlaws.hpp`: one helper for the value; a branch `n - 1 < mNff` before J2 is formed in the 8 value,
  8 dJ and 2 dT overloads. This also removes the overflow of J2 near n = 1. The assertion n > 1 stays.
- [ ] **R2** `cl_Material.cpp`, warning on the n table: the piecewise law asserts at n = 1 instead of "degenerates below 4".
- [ ] **R3** tests. Eight value and eight dJ overloads for n from 1 + 1e-12 to 4 - 1e-9 ( subclass with `jc_custom`
  and `n_custom` ): continuous at J1 and J3, rho not falling in J, dJ against differences. dT with Jc(T), n(T) and a
  defect D = 0.1. Old and new law compared bit for bit for n >= 4 in the sandbox ( not a suite test: `pow` differs by
  platform ).
- [ ] **R4** documents: `resistivity_laws.md` ( section 3, tables, pitfalls ), Doxygen of the law, a sentence in
  `input_file_reference.md` and `input_schema.yaml`.
- [ ] **R5** gates: suites in both builds, breaks, restart of `tapestack3d_quench` from 6.75 s to above 93 K.
- [ ] **R6** afterwards: the 0.1 ns floor in the deck and its comment, judged by the steps of R5.
- [ ] **R7** separate entry and commit: PETSc on one process keeps the first matrix.
