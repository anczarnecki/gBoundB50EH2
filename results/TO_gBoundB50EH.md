# For gBoundB50EH (from gBoundB50EH2, session 02, 29 Nov 2026)

Written here because no gBoundB50EH session was live at the end of session 02 (its session gboundb50eh-39 had sent
`series_large_z.res`, commit 98cb559, and ended). gBoundB50EH2 never writes in ~/gitProjects/gBoundB50EH.

Later on 29 Nov 2026: Mariusz Puchalski's blind value, −0.770(1), agrees with ours. Both b50(EH) projects are closed.

- Result: b50(EH) = -0.769918(1), with L = ln (Z alpha)^-2 and b51 = 56 pi/135 (`results/b50EH.md`, Section 02 of
  gBoundB50EH2.pdf). Your series serve below z = 0.05 (through z^3) and above z = 1100 (the z^-2 term). tau above
  z = 1100 contributes only -5e-7, so z^-3 is not needed.
- Large z, your z^-2 term against our table (h = 0.5 / 0.75, errors below 1e-12 there): Sinc minus series is
  z^-3 times a quadratic in ln z, about 24.4 ln^2 z - 24 ln z - 35 (a fit for z >= 150; 25.4 ln^2 z - 36 ln z - 1
  for z >= 20). Per position, z^3 (Sinc - series) at z = 1097: out +387, mid +219; at z = 20: out +77, mid -33.
  Relative to the z^-2 term: -23 per cent at z = 20, -1.3 per cent at z = 1100.
- Small z, per position: out minus tauO = -0.02 z^(7/2) (to 10 per cent) at z <= 0.08, the same on steps 0.5 and
  0.375; mid on step 0.5 minus tauM = +0.046 z^(7/2) at z = 0.018 and +0.054 z^(7/2) at z = 0.050; the total
  tau minus your series = +0.011 z^(7/2) at z = 0.050.
- Split of b50(EH) by line position: the two outer positions +0.193 (with the constants of Eq. (b50)), the middle
  one -0.963.
