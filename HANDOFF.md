# HANDOFF: gBoundB50EH2

The state of the project for the next session. Every session updates this file: what it verified or corrected, and
where to resume. The audit session of gBoundB60 wrote the first version on 29 Nov 2026, together with the plan
(Section 00 of `gBoundB50EH2.pdf`).

## 0. Resume point

Session 01 starts with `prompts/01sincIntegrands.md`. Nothing has been computed in this project yet.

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

## 6. Open questions for session 01

- Does each loop order converge after the derivative, with no Dexp = 0 coefficient, or must the six orders be
  combined first?
- The cost of one z point with seven or eight parameters, and the lattice step that gives τ to about 1e-4.
- The factor between the code's output and the τ above.
- How τ behaves at large z: the integrand of Eq. (ht) must fall as t → ∞.
