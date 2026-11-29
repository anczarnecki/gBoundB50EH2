#!/usr/bin/env python3
"""budget.py -- b50(EH) from the Sinc table and gBoundB50EH's series, with its error budget (gBoundB50EH2, session 02).

  cd ~/gitProjects/gBoundB50EH2 && python3 calc/budget.py results/s01/s01v_al0_*.out

The central value is Eq. (ht) by gen/b50eh.py's compute(): the trapezoid sum in t = ln z with step 0.5; the small-z
series of gBoundB50EH (exact, through z^3) at the nodes t < TA, the Sinc table at TA <= t <= TB, and above TB the tail
model TAIL fitted to the last Sinc nodes (or gBoundB50EH's large-z series, when LARGE names its file).  The errors:
  lattice    sum over the Sinc nodes of weight x |extrapolated error of the finest step| (calc/table_check.py), and,
             as a bound, weight x |S(finest) - S(next coarser)|;
  series     the series' truncation at the nodes t < TA: the difference Sinc - series at the first node at or above TA
             whose lattice error is below 1e-9 (a check run), scaled down like z^(7/2), the series' next power;
  trapezoid  step 1 against 0.5 (a bound: the error falls like exp(-2 pi^2/step));
  tail       the change over tb = TB - 1 .. TB with the large-z series (else also over the three tail models).
The joins are also varied (TA = -5 .. -2.5), as a check of the first two items.  TAIL is gBoundB50EH's exact
large-z series (its z^-2 term, results/series_large_z.res, commit 98cb559) when that file exists, else 'fit3'.
"""
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'gen'))
sys.path.insert(0, HERE)
from b50eh import B51, compute, load_series, read_sinc, series_func  # noqa: E402
import table_check as tc  # noqa: E402

SMALL = os.path.expanduser('~/gitProjects/gBoundB50EH/results/series_small_z.res')
LARGE = os.path.expanduser('~/gitProjects/gBoundB50EH/results/series_large_z.res')
HT, TA, TB = 0.5, -3.0, float(os.environ.get('TB', 7))
TAIL = LARGE if os.path.exists(LARGE) else 'fit3'      # gBoundB50EH's exact z^-2 term (98cb559), else a fit


def main():
    files = sys.argv[1:]
    ms = load_series(SMALL)
    sinc = read_sinc(files, HT)
    r = compute(ms, sinc, TA, TB, HT, TAIL)
    K1 = float(r['K1'])
    b50 = r['b50']
    print(f'Central: ta = {TA}, tb = {TB}, step {HT}, tail {TAIL}: {r["note"]}')
    print(f'  h = {mp.nstr(r["h"], 12)},  b50(EH) = {mp.nstr(b50, 10)}')
    # where b50 comes from: b50 = b51 (I/K1 - pi K0/K1 - 1 - 2 ln 2), I = the trapezoid sum of Eq. (ht)
    K0, K1m, tn = r['K0'], r['K1'], r['tau_of_n']
    f = lambda n: HT * mp.e ** (-n * HT / 2) * (tn(n) - (K0 + K1m * mp.e ** (n * HT / 2)) / (1 + mp.e ** (n * HT)))
    pieces = [('series, t < ta', range(int(-90 / HT), r['na'])), ('Sinc table', range(r['na'], r['nb'] + 1)),
              ('tail, t > tb', range(r['nb'] + 1, int(60 / HT) + 1))]
    print('  b50 = ' + ' + '.join(f'{mp.nstr(B51 * mp.fsum(f(n) for n in ns) / K1m, 6)} ({name})' for name, ns in pieces)
          + f' + {mp.nstr(B51 * (-mp.pi * K0 / K1m - 1 - 2 * mp.log(2)), 6)} (constants)\n')

    # lattice, from table_check's extrapolation (the finest step of each node)
    P = tc.parts(tc.read(files))
    lat_est, lat_bnd, worst = 0.0, 0.0, []
    for n in range(r['na'], r['nb'] + 1):
        w = float(B51) * HT * math.exp(-n * HT / 2) / K1
        for p, k in (('CAB', 2), ('ACB', 1)):
            v = P[(p, n)]
            hl = sorted(v)
            _, est, _ = tc.extrapolate(v, hl[0])
            lat_est += w * k * abs(est)
            lat_bnd += w * k * abs(v[hl[1]] - v[hl[0]])
            worst.append((w * k * abs(est), n * HT, p))
    worst.sort(reverse=True)
    print(f'lattice:   {lat_est:.1e} (extrapolated), largest from ' +
          ', '.join(f't = {t:g} {p} ({x:.0e})' for x, t, p in worst[:3]) + f'; bound {lat_bnd:.1e}')

    # series truncation: at the first exact-enough node from TA to TA + 1
    fs = series_func(ms)
    ser = math.nan
    for n in range(r['na'], r['na'] + int(1 / HT) + 1):
        errs = []
        for p, k in (('CAB', 2), ('ACB', 1)):
            v = P[(p, n)]
            errs.append(k * abs(tc.extrapolate(v, min(v))[1]))
        if all(e < 1e-9 for e in errs):          # False for nan
            z = math.exp(n * HT)
            d = float(sinc[n][0] - fs(z))
            c = d / z ** 3.5
            ser = sum(float(B51) * HT * math.exp(-m * HT / 2) / K1 * abs(c) * math.exp(3.5 * m * HT)
                      for m in range(int(-90 / HT), r['na']))
            print(f'series:    {ser:.1e}: at t = {n * HT:g}, Sinc - series = {d:+.2e} = {c:+.4f} z^(7/2), applied to '
                  f't < {TA:g}')
            break
    else:                                       # session 01's residuals: 0.05 z^(7/2) (mid), -0.022 z^(7/2) (outer)
        c = 0.05 + 2 * 0.022
        ser = sum(float(B51) * HT * math.exp(-m * HT / 2) / K1 * c * math.exp(3.5 * m * HT)
                  for m in range(int(-90 / HT), r['na']))
        print(f'series:    {ser:.1e}: no exact node near ta; |next term| <= {c} z^(7/2) (session 01), at t < {TA:g}')

    # trapezoid
    r2 = compute(ms, sinc, TA, TB, HT, TAIL, step=2)
    trap = abs(float(r2['b50'] - b50))
    print(f'trapezoid: {trap:.1e} (step 1 against 0.5; a bound)')

    # tail: with the large-z series, the change over tb = TB - 1 .. TB (its next term, z^-3 ln^2 z, shows there);
    # without it, the spread of the three models as well
    have_large = os.path.exists(LARGE)
    tails = ['none', 'noneL2', 'fit3'] + ([LARGE] if have_large else [])
    spread = {}
    for tb in (TB - 1, TB - 0.5, TB):
        for tl in tails:
            x = compute(ms, sinc, TA, tb, HT, tl)['b50']
            spread[(tb, tl)] = float(x - b50)
            print(f'           tb = {tb:4g}, tail {os.path.basename(tl):20}: b50 {mp.nstr(x, 10)} '
                  f'({float(x - b50):+.1e})')
    tail = max(abs(x) for (tb, tl), x in spread.items() if tl == TAIL or not have_large)
    tt = B51 / K1m * HT * mp.fsum(mp.e ** (-n * HT / 2) * r['fl'](mp.e ** (n * HT)) for n in range(r['nb'] + 1, 121))
    print(f'           (tau above tb = {TB:g} contributes {mp.nstr(tt, 3)} to b50)')
    print(f'tail:      {tail:.1e} (the largest change above' +
          (f' with the large-z series)' if have_large else '); gBoundB50EH\'s large-z series is not yet written'))

    # the joins, as a check
    print('joins (check): b50 with the small-z series below ta')
    for ta in (-5, -4.5, -4, -3.5, -3, -2.5):
        x = compute(ms, sinc, ta, TB, HT, TAIL)['b50']
        print(f'           ta = {ta:4g}: b50 = {mp.nstr(x, 10)} ({float(x - b50):+.1e})')

    # the split by line position: the outer positions carry K0 and K1 (half each), the middle one neither
    sO, sM = (series_func(load_series(SMALL, x)) for x in ('tauO', 'tauM'))
    lO, lM = ((series_func(load_series(LARGE, x)) for x in ('tauO', 'tauM')) if os.path.exists(LARGE) else
              (lambda z: P[('CAB', r['nb'])][min(P[('CAB', r['nb'])])] * (mp.e ** (r['nb'] * HT) / z) ** 2,
               lambda z: P[('ACB', r['nb'])][min(P[('ACB', r['nb'])])] * (mp.e ** (r['nb'] * HT) / z) ** 2))

    def pos(n, part, s, l):
        z = mp.e ** (n * HT)
        return s(z) if n < r['na'] else (l(z) if n > r['nb'] else mp.mpf(P[(part, n)][min(P[(part, n)])]))
    IO = mp.fsum(HT * mp.e ** (-n * HT / 2) * (pos(n, 'CAB', sO, lO) - (K0 + K1m * mp.e ** (n * HT / 2)) / 2 /
                                                (1 + mp.e ** (n * HT))) for n in range(int(-90 / HT), 121))
    IM = mp.fsum(HT * mp.e ** (-n * HT / 2) * pos(n, 'ACB', sM, lM) for n in range(int(-90 / HT), 121))
    bO = B51 * (2 * IO - mp.pi * K0) / K1m - B51 * (1 + 2 * mp.log(2))
    bM = B51 * IM / K1m
    print(f'by position: b50 = {mp.nstr(bO, 8)} (the two outer positions, with the constants of Eq. (b50)) + '
          f'{mp.nstr(bM, 8)} (the middle one); sum - b50 = {mp.nstr(bO + bM - b50, 2)}')

    tot = lat_est + (0 if math.isnan(ser) else ser) + trap + tail
    print(f'\nb50(EH) = {mp.nstr(b50, 8)} +- {tot:.0e}  (lattice + series + trapezoid + tail, added linearly)')
    print(f'h = {mp.nstr(r["h"], 9)}; with the lattice bound instead of its estimate: +- {tot - lat_est + lat_bnd:.0e}')


if __name__ == '__main__':
    main()
