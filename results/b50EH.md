# b50(EH) for other projects (gBoundB50EH2, session 02, 29 Nov 2026)

    b50(EH) = -0.769918(1)          h = 0.8977472(4)

- Blind check (29 Nov 2026): Mariusz Puchalski's own value, −0.770(1), which Andrzej gave us after ours was final,
  agrees: ours lies 8e-5 above it, a tenth of his error.
- Convention: Δg(1S) = (α/π)² [ (Zα)⁴ b40(EH) + (Zα)⁵ (b51 L + b50(EH)) + ... ], L = ln (Zα)⁻², b51 = 56π/135 (the
  logarithm with Mariusz Puchalski's factor 2; arXiv:2008.07550 printed 28π/135), b40(EH) = (16 − 19π²)/108.
  A logarithm ln (Zα)⁻² + a would move the constant by −a b51.
- Diagrams: the light-by-light diagrams with the magnetic field on the electron loop, one Coulomb photon from the
  nucleus to the loop and two photons from the loop to the bound electron (Fig. 1 of arXiv:2008.07550).
- Method: b50(EH) = b51 (2h − 1 − 2 ln 2), with h from Eq. (ht) of gBoundB50EH2.pdf: Sinc table of τ(z) at
  z = 0.05 to 1100 (sincvec3 on helios), gBoundB50EH's exact series below z = 0.05 (through z³) and above z = 1100
  (its z⁻² term), trapezoid rule at step 0.5 in ln z. Script: `calc/budget.py`; report Section 02.
- Error budget (in b50, added linearly): lattice of the table 6e-7 (extrapolated, confirmed by check runs one step
  finer at five nodes; the bound |S(h) - S(next h)| gives 1e-4), series truncation below z = 0.05 3e-7, trapezoid
  2e-7, tail above z = 1100 1e-7.
- Worth (Z = 14): −4.6e-11 in g of silicon; −7.5 units of (α/π)²(Zα)⁶; b51 L = 5.95, so the constant lowers the
  (Zα)⁵ light-by-light term by 13 per cent.
- Split by the position of the line's Coulomb vertex: outer two +0.193 (with the constants of Eq. (b50)), middle
  −0.963.
