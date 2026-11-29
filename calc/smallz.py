#!/usr/bin/env python3
"""smallz.py -- checks 1 and 2, and the comparison with gBoundB50EH's small-z series, from the Sinc values of route A
(al = 0) (gBoundB50EH2, session 01).

  cd ~/gitProjects/gBoundB50EH2 && python3 calc/smallz.py results/s01/s01v_al0_*.out

The series: gBoundB50EH's results/series_small_z.res (exact coefficients through z^(5/2), per line position: tauO and
tauI for the outer positions, tauM for the middle one; the next term is O(z^3 ln z)).  Read only.
For every z of the files the script assembles, at each lattice step h,
  CAB = S(CAB.MCAB) + S(CAB.MCBA) + S(CAB.MACB)    (an outer position; ABC, its mirror image, is equal)
  ACB = 2 S(ACB.MCAB) + S(ACB.MACB)               (the middle position; ACB.MCBA = ACB.MCAB, its mirror image)
  tau = 2 CAB + ACB,
takes the finest h for each part, estimates its lattice error as the difference to the next coarser h (an upper
bound, since the Sinc error falls exponentially in 1/h; nan: one h only), and prints tau and the differences to the
series.  Then checks 1 and 2 from our values alone: a fit of the outer position at h = 0.5, z <= 0.5, to the eight
terms of the series through z^(5/2), all free, gives K0/2 and K1/2.  The files may come from integrands_al0.h or
integrands_al0m.h (b50eh.file_set).
"""
import collections
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'gen'))
from b50eh import file_set, load_series, series_func  # noqa: E402

SERIES = os.path.expanduser('~/gitProjects/gBoundB50EH/results/series_small_z.res')
K0 = (16 - 19 * math.pi ** 2) / 108
K1 = 14 * math.pi ** 2 / 135
CAB_W = ('Cab|MCab', 'Cab|MCba', 'Cab|MaCb')
ACB_W = ('aCb|MCab', 'aCb|MaCb')


def main():
    sO, sM, sT = (series_func(load_series(SERIES, n)) for n in ('tauO', 'tauM', 'tau'))
    vals = collections.defaultdict(dict)        # (z, h) -> word -> S
    for fn in sys.argv[1:]:
        dset = file_set(fn)
        for line in open(fn):
            if line.startswith('#') or not line.strip():
                continue
            w = line.split()
            i, word = int(w[2]), w[3]
            assert dset[i][0] == word, f'{fn}: diagram {i} is {dset[i][0]}, not {word}'
            vals[(float(w[1]), float(w[4]))][word] = float(w[5]) / dset[i][1]      # per diagram
    part = collections.defaultdict(dict)        # ('CAB' or 'ACB', z) -> h -> value
    for (z, h), ws in vals.items():
        if all(k in ws for k in CAB_W):
            part[('CAB', z)][h] = sum(ws[k] for k in CAB_W)
        if all(k in ws for k in ACB_W):
            part[('ACB', z)][h] = 2 * ws['aCb|MCab'] + ws['aCb|MaCb']

    def best(p, z):
        hs = sorted(part.get((p, z), {}))
        if not hs:
            return None
        v = part[(p, z)][hs[0]]
        return v, hs[0], (abs(v - part[(p, z)][hs[1]]) if len(hs) > 1 else float('nan'))

    print('Differences to the series through z^(5/2); err = |S(h) - S(next coarser h)|; z^3|ln z| is the size of the '
          'series\' next term.')
    print('      z    CAB - tauO   (h, err)          ACB - tauM   (h, err)          tau             err(tau)  '
          'tau - series  z^3|ln z|')
    rows = []
    for z in sorted({z for (_, z) in part}):
        c, a = best('CAB', z), best('ACB', z)
        if c is None or a is None:
            continue
        dO, dM = c[0] - float(sO(z)), a[0] - float(sM(z))
        tau = 2 * c[0] + a[0]
        rows.append((z, tau, max(c[1], a[1])))
        print(f'  {z:6g}  {dO:+.2e}   ({c[1]:4.2f}, {c[2]:.0e})    {dM:+.2e}   ({a[1]:4.2f}, {a[2]:.0e})    '
              f'{tau:+.9f}  {2 * c[2] + a[2]:.0e}     {tau - float(sT(z)):+.2e}      {z ** 3 * abs(math.log(z)):.0e}')
    # checks 1 and 2 from our values alone: the outer position carries all of K0 and K1 (gBoundB50EH)
    zs = np.array(sorted(z for (p, z) in part if p == 'CAB' and 0.5 in part[(p, z)] and z <= 0.5))
    if len(zs) >= 9:
        y = np.array([part[('CAB', z)][0.5] for z in zs])
        L = np.log(zs)
        A = np.stack([np.ones_like(zs), np.sqrt(zs), zs, zs * L, zs ** 1.5, zs * zs, zs * zs * L, zs ** 2.5], axis=1)
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        print(f'Checks 1 and 2 from the outer position alone (h = 0.5, {len(zs)} points z <= 0.5, the eight terms of '
              f'the series through z^(5/2), all free):')
        print(f'  K0 = 2 a0 = {2 * c[0]:+.8f} (exact {K0:+.8f}, rel. {2 * c[0] / K0 - 1:+.1e}); '
              f'K1 = 2 a1 = {2 * c[1]:+.7f} (exact {K1:+.7f}, rel. {2 * c[1] / K1 - 1:+.1e})')

if __name__ == '__main__':
    main()
