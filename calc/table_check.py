#!/usr/bin/env python3
"""table_check.py -- checks of the Sinc table of tau on the nodes t = ln z = n/2 (gBoundB50EH2, session 02).

  cd ~/gitProjects/gBoundB50EH2 && python3 calc/table_check.py results/s01/s01v_al0_*.out

The table (route A, al = 0) has two parts per node, in values per diagram:
  CAB = S0 + S1 + S2       (an outer position of the line's Coulomb vertex; ABC, its mirror image, is equal)
  ACB = 2 S3 + S5          (the middle position; ACB.MCBA = ACB.MCAB)
  tau = 2 CAB + ACB.
Each output row of sincvec3 holds S(h) and S(2h), the sum on the even sub-lattice, which equals a direct run at 2h to
4e-12 (session 02).  So every part has four or five steps: CAB 0.5, 0.75, 1.0, 1.5 (and 0.375 at the nodes of the
check runs F6), ACB 0.75, 1.0, 1.5, 2.0 (and 0.5 at the nodes of F7*).

1. The lattice error of every node.  The Sinc error falls like exp(-c/h).  For each part, e(h) = P(h) - P(finest) at
   the three coarser steps gives c and the error of the finest step by extrapolation ('est').  The bound is
   |P(finest) - P(next coarser)| (b50eh.py's), which bounds the error of the coarser step.  Both enter b50 with the
   weight of the node in Eq. (ht), b51 ht e^(-t/2)/K1.
2. Where a node has a finer check run, the error of the production step is measured directly and compared with the
   estimate.
3. Smoothness in t: the second and fourth differences of tau, and the lattice errors e(1.0) of ACB, node by node.
4. The small-z nodes against gBoundB50EH's exact series, per position, at each step.
5. The large-z nodes against gBoundB50EH's exact z^-2 term (98cb559), per position: z^3 (Sinc - series) is its
   next term, O(z^-3 ln^2 z), with the ratio to the z^-2 term.
"""
import collections
import math
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'gen'))
from b50eh import file_set, load_series, series_func  # noqa: E402

SERIES = os.path.expanduser('~/gitProjects/gBoundB50EH/results/series_small_z.res')
LARGE = os.path.expanduser('~/gitProjects/gBoundB50EH/results/series_large_z.res')
HT = 0.5
K1 = 14 * math.pi ** 2 / 135
B51 = 56 * math.pi / 135
PARTS = {'CAB': (('Cab|MCab', 1), ('Cab|MCba', 1), ('Cab|MaCb', 1)), 'ACB': (('aCb|MCab', 2), ('aCb|MaCb', 1))}
PROD = {'CAB': 0.5, 'ACB': 0.75}                 # the production steps of the table


def read(files):
    """(n, word) -> {h: S per diagram}, from S(h) and S(2h); a direct run wins over a sub-lattice sum"""
    direct, sub = collections.defaultdict(dict), collections.defaultdict(dict)
    for fn in files:
        dset = file_set(fn)
        for line in open(fn):
            if line.startswith('#') or not line.strip():
                continue
            w = line.split()
            t, i, word, h = float(w[0]), int(w[2]), w[3], float(w[4])
            assert dset[i][0] == word, f'{fn}: diagram {i} is {dset[i][0]}, not {word}'
            n = round(t / HT)
            if abs(t - n * HT) > 1e-9:
                continue
            direct[(n, word)][h] = float(w[5]) / dset[i][1]
            sub[(n, word)][2 * h] = float(w[6]) / dset[i][1]
    out = {}
    for k in set(direct) | set(sub):
        d = dict(sub.get(k, {}))
        d.update(direct.get(k, {}))
        out[k] = d
    return out


def parts(rows):
    """(part, n) -> {h: value}, at the steps every function of the part has"""
    out = {}
    for n in sorted({n for n, _ in rows}):
        for p, ws in PARTS.items():
            if not all((n, w) in rows for w, _ in ws):
                continue
            hs = set.intersection(*(set(rows[(n, w)]) for w, _ in ws))
            if hs:
                out[(p, n)] = {h: sum(f * rows[(n, w)][h] for w, f in ws) for h in hs}
    return out


def extrapolate(v, hf, npts=3):
    """the error of the step hf from the coarser steps: e(h) = v(h) - v(hf) ~ A exp(-c/h), fitted to the npts steps
    above hf (least squares in ln|e| against 1/h); returns (c, e(hf), sign consistent)"""
    hs = sorted(h for h in v if h > hf + 1e-12)[:npts]
    if len(hs) < 2:
        return math.nan, math.nan, False
    e = [v[h] - v[hf] for h in hs]
    same = all(x * e[0] > 0 for x in e)
    xs, ys = [1 / h for h in hs], [math.log(abs(x)) for x in e]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    c = -sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    a = my + c * mx
    return c, math.copysign(math.exp(a - c / hf), e[0]), same


def main():
    rows = read(sys.argv[1:])
    P = parts(rows)
    nodes = sorted(n for (p, n) in P if p == 'CAB' and ('ACB', n) in P)
    print(f'Nodes t = {nodes[0] * HT:g} .. {nodes[-1] * HT:g}: {len(nodes)} with both parts.\n')

    # 1. lattice errors at the finest step of every node (the values b50eh.py uses)
    print('1. Lattice errors at the finest step of each node (b50eh.py uses it), in tau = 2 CAB + ACB, and their '
          'weight in b50.')
    print('   est: extrapolated from the three coarser steps; c: the exponent of exp(-c/h); bound: |P(finest) - '
          'P(next)|.')
    print('    t       w     CAB  h    est   (c)     bound      ACB  h    est   (c)     bound   | w x |est|  w x bound')
    rate = collections.defaultdict(list)
    contrib = {}                                 # n -> (w |est|, w bound) in b50
    for n in nodes:
        t = n * HT
        w = B51 * HT * math.exp(-t / 2) / K1
        line, e_sum, b_sum = f'  {t:5.1f}  {w:6.3f}', 0.0, 0.0
        for p, k in (('CAB', 2), ('ACB', 1)):
            v = P[(p, n)]
            hl = sorted(v)
            c, est, same = extrapolate(v, hl[0])
            if same and abs(hl[0] - PROD[p]) < 1e-12:
                rate[p].append(c)
            bnd = abs(v[hl[1]] - v[hl[0]])
            e_sum += k * abs(est)
            b_sum += k * bnd
            line += f'   {hl[0]:5.3f} {k * est:+8.1e} ({c:4.1f}{" " if same else "?"}) {k * bnd:8.1e}'
        contrib[n] = (w * e_sum, w * b_sum)
        print(line + f'  | {w * e_sum:8.1e}  {w * b_sum:8.1e}')
    for ta in (-5, -4, -3.5, -3, -2.5):
        sel = [contrib[n] for n in nodes if n * HT >= ta - 1e-9]
        print(f'   nodes t >= {ta:4}: w x |est| = {sum(x for x, _ in sel):.1e}, w x bound = '
              f'{sum(y for _, y in sel):.1e} in b50')
    for p in PARTS:
        if rate[p]:
            print(f'   {p} at its production step {PROD[p]}: c = {min(rate[p]):.1f} .. {max(rate[p]):.1f} over '
                  f'{len(rate[p])} nodes')

    # 2. the check runs: the production step against a finer one
    print('\n2. Check runs: the error of the production step, measured against the finer step, and its estimate from '
          'the steps above it.')
    for (p, n), v in sorted(P.items(), key=lambda x: (x[0][1], x[0][0])):
        hf = min(v)
        if hf < PROD[p] - 1e-12 and PROD[p] in v:
            k = 2 if p == 'CAB' else 1
            meas = k * (v[PROD[p]] - v[hf])
            vp = {h: x for h, x in v.items() if h >= PROD[p] - 1e-12}
            _, est, _ = extrapolate(vp, PROD[p])
            _, est2, _ = extrapolate(vp, PROD[p], 2)
            print(f'   t = {n * HT:5.1f} {p}: e(h = {PROD[p]}) = {meas:+.2e}, measured against h = {hf}; estimated '
                  f'{k * est:+.2e} from three steps, {k * est2:+.2e} from two (measured/estimated = '
                  f'{meas / (k * est):.2f}, {meas / (k * est2):.2f})')

    # 3. smoothness in t
    print('\n3. Smoothness in t: tau at the finest steps, its second and fourth differences, and e(1.0) of ACB.')
    tau = {}
    for n in nodes:
        tau[n] = 2 * P[('CAB', n)][min(P[('CAB', n)])] + P[('ACB', n)][min(P[('ACB', n)])]
    print('    t        tau               d2 tau        d4 tau       e(1.0) ACB')
    for n in nodes:
        d2 = tau[n + 1] - 2 * tau[n] + tau[n - 1] if n - 1 in tau and n + 1 in tau else math.nan
        d4 = (tau[n + 2] - 4 * tau[n + 1] + 6 * tau[n] - 4 * tau[n - 1] + tau[n - 2]
              if all(m in tau for m in range(n - 2, n + 3)) else math.nan)
        a = P[('ACB', n)]
        e1 = a[1.0] - a[min(a)] if 1.0 in a else math.nan
        print(f'  {n * HT:5.1f}  {tau[n]:+.12f}  {d2:+.6e}  {d4:+.6e}  {e1:+.3e}')

    # 4. small z against the series
    sO, sM = (series_func(load_series(SERIES, x)) for x in ('tauO', 'tauM'))
    print('\n4. Small z: Sinc minus gBoundB50EH\'s series through z^3 (next term z^(7/2)), per position and step.')
    for n in nodes:
        if n * HT > -2.5:
            break
        z = math.exp(n * HT)
        c, a = P[('CAB', n)], P[('ACB', n)]
        sc = '  '.join(f'h={h}: {c[h] - float(sO(z)):+.1e}' for h in sorted(c)[:3])
        sa = '  '.join(f'h={h}: {a[h] - float(sM(z)):+.1e}' for h in sorted(a)[:3])
        print(f'   t = {n * HT:4.1f}  z^(7/2) = {z ** 3.5:.1e}   CAB - tauO: {sc}\n'
              f'                                   ACB - tauM: {sa}')

    # 5. large z against the large-z series
    if os.path.exists(LARGE):
        lO, lM, lT = (series_func(load_series(LARGE, x)) for x in ('tauO', 'tauM', 'tau'))
        print('\n5. Large z: z^3 (Sinc - series) for the z^-2 term of gBoundB50EH (next term z^-3 ln^2 z), per position, '
              'and the ratio of the difference to the z^-2 term.')
        for n in nodes:
            if n * HT < 2.9:
                continue
            z = math.exp(n * HT)
            c, a = P[('CAB', n)], P[('ACB', n)]
            dO, dM = c[min(c)] - float(lO(z)), a[min(a)] - float(lM(z))
            dT = 2 * dO + dM
            print(f'   t = {n * HT:4.1f}  z = {z:7.1f}:  out {z ** 3 * dO:+9.2f}   mid {z ** 3 * dM:+9.2f}   tau '
                  f'{z ** 3 * dT:+9.2f}   (tau - series)/series = {dT / float(lT(z)):+.2e}   '
                  f'z^3 (tau - series)/ln^2 z = {z ** 3 * dT / math.log(z) ** 2:+.2f}')


if __name__ == '__main__':
    main()
