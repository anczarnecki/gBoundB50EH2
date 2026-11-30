# HANDOFF: gBoundB50EH2

The state of the project for the next session. Every session updates this file: what it verified or corrected, and
where to resume. The audit session of gBoundB60 wrote the first version on 29 Nov 2026, together with the plan
(Section 00 of `gBoundB50EH2.pdf`).

## 0. Resume point

The project is closed (29 Nov 2026). b50(EH) = −0.769918(1) (session 02; section 8, `results/b50EH.md`, report
Section 02) agrees with Mariusz Puchalski's blind value −0.770(1), which Andrzej gave after ours was final. Prompt 03
was not needed: session 02 recorded the comparison. Nothing remains to run.

Session 03 (29 Nov 2026, Andrzej's request) put b51 = 56π/135 and b50(EH) into gBoundB60's `paper/b63.tex`, a new
Sec. VI (gBoundB60 commit 3b8a391). Silicon is now +2.0(1.1)e-10, 1.9σ, and Eq. (rest) is 33(18). The numbers are
checked by gBoundB60's `calc/b62_paper_numbers.py`. Report Section 03.

Then Andrzej asked to "keep both clauses; add representative diagrams as figure(s)". Both are done: gBoundB60
commits 82dd3ba and 387ecc8 (Fig. 1, `paper/diagrams.tex`). Nothing remains to run.

## 1. The goal and the formulas that end the project

For 1S, Δg = (α/π)²(Zα)⁵ [b51 L + b50(EH)], with L = ln(Zα)⁻²; the diagrams are those of Fig. 1 of arXiv:2008.07550.

    tau(z) = Q^4 T(Q)/(16 lambda^4),  z = Q^2/m^2,  t = ln z,  m = 1,  lambda = m Z alpha,  E5 = int d^3Q/(2 pi)^3 T
    tau(z) = K0 + K1 sqrt(z) + O(z)                                                (small z)
    2 K1 h = int dt e^(-t/2) [tau(e^t) - (K0 + K1 e^(t/2))/(1 + e^t)] - pi K0      Eq. (ht)
    b50(EH) = b51 (2h - 1 - 2 ln 2)                                                 Eq. (b50)

## 2. Numbers the calculation must reproduce (`python3 calc/plan_numbers.py`, about 2 s)

- Check 1, the 1/Q⁴ term: K0 must give b40(EH) = (16 − 19π²)/108 = −1.588171 (arXiv:1611.04875, Eq. (9)).
- Check 2, the 1/Q³ term: K1/K0 = 56π²/(5(16 − 19π²)) = −0.644461 (m = 1). The published b51 would give −0.322231.
- b51 = 56π/135 = 1.303179; the published value is 28π/135.
- A model τ gives the same h from Eq. (b50) and from Eq. (ht).
- Precision target: b50(EH) to 1e-3, so h to about 4e-4.

## 3. The division of work with gBoundB50EH (decided 29 Nov 2026 by the audit session)

- gBoundB50EH (`~/gitProjects/gBoundB50EH`, read only; its session 01 ran as `gboundb50eh-ed`): the series of τ by
  regions. At small z the hard region uses SHELL3 and the soft region the Euler–Heisenberg vertex; large z uses MINCER
  and SHELL3. It also does checks 1 and 2 exactly, and writes the coefficients, in the τ above, to its `results/`.
- Here: the integrands, the Sinc table, Eq. (ht), b50(EH), and checks 1 and 2 numerically from the Sinc values at
  small z.

## 4. Facts carried over from gBoundB60's audit (29 Nov 2026)

- Eq. (8) of 2008.07550 already contains both time orderings of the electron's Coulomb and Pauli vertices. It misses
  the c2 term that was dropped when the Lagrangian was linearized in the nucleus field, in Robert's notes near line
  429.
- `calc/eh_static_check.py`: the full static potential is 2.0000 times Eq. (8) in the S wave.
- `calc/eh_split_check.py`: the split is (a) c1 0, (b) dropped 1, (c) kept 1.
- arXiv:1711.00190 kept, of the diagrams with B on an electron loop, only the magnetic-loop class. arXiv:2007.12244
  (all orders) has only magnetic-loop classes. b50(EH) has never been published.

## 5. Facts read in the templates (29 Nov 2026)

- VolkovC50/B50 (37bfaa1), from its README:
  - B50 = −24.2651173(5); τ2 is in units of (α/4π)²; 19 diagrams;
  - the Sinc table has t = −3 to 5 in steps of 0.5, at h = 0.5: 4 h on 64 cores of helios;
  - `sinc2 -n 2 (-z z1,.. | -t t0:t1:dt | -T t1,..) -h H -e 1e-14 -m 9`; looser pruning is wrong by up to 1e-3 at
    z = 0.05;
  - Sinc at z = 1 alone, at h = 1.5, plus the series through z³ and z⁻², gave B50 to 0.05%.
- gBoundB60 hard, `calc/d4/gen.py --vertex M` (d69eb21):
  - the A vertex γ^μM, with the derivative in q by dual numbers at q = 0;
  - q leaves through the Coulomb vertices, −q/2 each;
  - the projector `[gP(muM), gP(nuM)]`, gP(i) = γ^i − p^i p̸ (line 127).
  It has no closed fermion loops.
- B60Volkov/B60 (42d2714): sinc3 (two or three Coulomb vertices) and sincvec3 (AVX-512). sincvec3 equals sinc3
  within 3e-16. For two Coulomb vertices at h = 0.5 it is 2.6 times faster, since the quad fallback dominates there;
  elsewhere it is 9 to 23 times faster.

## 6. The questions of session 01, answered (29 Nov 2026)

- No Dexp = 0 coefficient arises (Dexp >= 1 everywhere). But single loop orders converge only if q runs through loop
  lines alone (route A, al = 0); at al = 1/2 they diverge, and their sum, though finite, is wrong (section 7).
- Cost: section 7.  Lattice step: 0.5 for the CAB functions, 0.75 for the ACB ones.
- The factor: tau_d = -F_d/2 (TAUNORM in gen.py), verified against gBoundB50EH's exact series.
- At large z, tau falls like z^-2 times logarithms (summary of gBoundB50EH; our values at z = 20 and 100 agree).

## 7. Session 01 (29 Nov 2026): what holds, and where to resume

- Production integrands: route A, `gen/integrands_al0.h` (the 9 Furry representatives; binary `bin/sincvec_al0` on
  helios, `$SCRATCH/gBoundB50EH2`). Five functions suffice: diagram indices 0, 1, 2 (CAB.MCAB, CAB.MCBA, CAB.MACB) and
  3, 5 (ACB.MCAB, ACB.MACB), and tau = 2 (S0 + S1 + S2) + 2 S3 + S5, since mirror partners are equal (verified).
  `integrands_al0m.h` has the same five functions with the factors 2 inside; no binary was built (none is needed).
- `gen/b50eh.py` reads both kinds of file. The header comes from the file name (`_al0_` or `_al0m_`), and every row's
  diagram index is checked against `gen/integrands_<set>.json`.
- Verified:
  - point tests (`tests/out/`);
  - the outer position equals gBoundB50EH's exact series (through z^3 since its commit 1a820de) to 2e-8 for
    z <= 0.02, and the middle position to 4e-7, its lattice error at h = 0.75
    (`python3 calc/smallz.py results/s01/s01v_al0_*.out`). Our ACB at h = 0.75 lies about 2e-7 below the series at
    z = 0.002 to 0.02, a smooth lattice error; it moves b50 by about 5e-6 if the table is used from t = -5;
  - tau(1) = -0.76314776.
- Route B (al = 1/2) is wrong: B - A = 1/9 at z = 1 for each outer position, growing like z^-3/2. Do not use
  `integrands_al12sum.h`.
- Cost per function and z on 64 cores (sincvec3, -e 1e-14 -m 9):
  - CAB: 49 s at h = 0.5, 10 s at h = 0.75;
  - ACB.MCAB: 390 s at h = 0.75, 145 s at h = 1.0;
  - ACB.MACB: 215 s at h = 0.75, 80 s at h = 1.0.
  Errors: the CAB functions are about 3/z each and cancel to K0/2, so their absolute error grows like 1/z (h = 0.75:
  3e-6 at z = 0.01). At h = 0.5 it is below 2e-8 down to z = 0.001.
- The Sinc table of session 02, submitted 29 Nov 2026, 21:54 CET. Nodes t = n/2, n = -10..14 without 0; z = 1 is in
  results/s01/. Helios jobs 27062762-27062769, with outputs in `$SCRATCH/gBoundB50EH2/results/`:
  - `s01v_al0_T6a_h{0.5,0.75}.out` and `..._T6b_...`: the CAB functions, at even and odd n;
  - `s01v_al0_T7{a,b,c,d,e,f}_h{0.75,1.0}.out`: the ACB functions, 4 nodes each in order of n.
  Each T7 job takes about an hour (4 nodes x 14 min); all eight ran from 21:54 CET, so the table should be complete
  by about 23:00 CET. The copies of the T files in session 01's commit are partial.
- Resume (session 02):
  - `rsync -a plganczarnecki@helios.cyfronet.pl:/net/scratch/hscra/plgrid/plganczarnecki/gBoundB50EH2/results/ results/s01/`;
  - `cd ~/gitProjects/gBoundB50EH2/gen && python3 b50eh.py ~/gitProjects/gBoundB50EH/results/series_small_z.res none -5 7 0.5 ../results/s01/s01v_al0_*.out`.

## 8. Session 02 (29 Nov 2026): the table and b50(EH)

- Result: b50(EH) = −0.769918(1), h = 0.8977472(4), with L = ln (Zα)⁻² and b51 = 56π/135
  (`python3 calc/budget.py results/s01/s01v_al0_*.out`, about 10 s). By position: outer two +0.193 (with the
  constants of Eq. (b50)), middle −0.963.
- Inputs: the table (helios jobs 27062762–27062769, all completed; nodes t = −5..7 step 0.5), the check runs
  (27064142–27064148: ACB at h = 0.5 and CAB at 0.375 at t = −4, −3, −1.5, 0, 2, 4.5), all in `results/s01/`;
  gBoundB50EH's `series_small_z.res` (through z³) and `series_large_z.res` (z⁻² term, its commit 98cb559).
- Central choice: series for t < −3, table for −3 ≤ t ≤ 7, the exact z⁻² term above; trapezoid step 0.5.
- Verified:
  - every output row's S(2h) equals a direct run at 2h to 4e-12, so each part has four steps;
  - the Sinc error falls like exp(−c/h), c = 16 to 19; ACB at h = 0.75 errs by −4e-7 at z = 0.007, −1e-13 at
    z = 1100 (extrapolated); CAB at h = 0.5 below 1e-10 (pruning level: h = 0.375 differs by 3e-11 to 6e-11);
  - outer position minus tauO = −0.020 z^(7/2) at t ≤ −2.5 (the series' next term), the same at h = 0.5 and 0.375;
  - table minus the z⁻² term ≈ z⁻³ (24 ln² z − 24 ln z − 35) for z ≥ 150; −1.26% of the z⁻² term at z = 1100;
  - b50eh.py: the per-position split sums to the total.
- Error budget (linear sum): lattice 6e-7 (extrapolated; the bound |S(h) − S(next h)| gives 1e-4), series
  truncation 3e-7 (measured at t = −3: Sinc − series = +0.011 z^(7/2)), trapezoid 2e-7, tail 1e-7. Joins: ta = −5
  instead of −3 changes b50 by −3.5e-6, the ACB lattice error at small z.
- Check runs (ACB h = 0.5): the error of ACB at h = 0.75 is −1.8e-7, −1.2e-7, −3.7e-8, −3.3e-9, −1.8e-10,
  −2.6e-12 at t = −4, −3, −1.5, 0, 2, 4.5, i.e. 0.5 to 1.2 times its extrapolation (conservative at small z).
- Code: `gen/b50eh.py` has compute() and the tail models none, noneL2, fit3 besides a series file;
  `calc/table_check.py` (lattice errors, check runs, smoothness, both ends) and `calc/budget.py` (the number and its
  budget) are new.
- Delivered: gBoundB60's L session (gboundb60low-05), by message. gBoundB50EH had no live session at the end, so
  its note is `results/TO_gBoundB50EH.md`. L recomputed silicon with both light-by-light terms (gBoundB60low
  2cc379c): exp − th = +2.0(1.1)e-10, 1.9σ; 33(18) units left for b61 L + b60. The report uses these numbers.
- Blind comparison: Mariusz's −0.770(1), from Andrzej, agrees (8e-5 apart, a tenth of his error); L was told.
  The two b50(EH) projects stay separate (claude.org, 29 Nov 2026).

