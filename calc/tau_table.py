#!/usr/bin/env python3
"""tau_table.py -- tau(z) from Sinc outputs of gen/sinc3.c or gen/sincvec3.cc (gBoundB50EH2, session 01).

For each file and each z: tau = the sum of S(h) over the diagrams (S includes the Furry partner, MULT 2), the step-2h
sum, their difference (an estimate of the error of S(2h), so a generous one for S(h)), and the sums per line position
CAB, ACB, ABC.  For z < 0.5 also tau - K0 - K1 sqrt(z), with K0 = b40(EH) = (16 - 19 pi^2)/108 and K1 = 14 pi^2/135
(gBoundB50EH, results/series_small_z.res, commit 537a247), and that remainder over z.
A file is complete for a z only if it has all line positions (9 representatives at al = 0, or 3 sums).
usage: tau_table.py file.out ...
"""
import collections
import math
import sys

K0 = (16 - 19 * math.pi ** 2) / 108
K1 = 14 * math.pi ** 2 / 135


def read(fn):
    rows = []
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        w = line.split()
        rows.append(dict(z=float(w[1]), d=int(w[2]), word=w[3], h=float(w[4]), S=float(w[5]), S2=float(w[6]),
                         nev=int(w[7]), sec=float(w[10]), nq=int(w[11]), name=w[-1]))
    return rows


def main():
    for fn in sys.argv[1:]:
        rows = read(fn)
        byz = collections.defaultdict(list)
        for r in rows:
            byz[(r['z'], r['h'])].append(r)
        print(f'== {fn}')
        for (z, h), rs in sorted(byz.items()):
            lines = collections.OrderedDict((k, [0.0, 0.0]) for k in ('Cab', 'aCb', 'abC'))
            for r in rs:
                lines[r['word'][:3]][0] += r['S']
                lines[r['word'][:3]][1] += r['S2']
            n = len(rs)
            full = n in (3, 9)
            tau = sum(r['S'] for r in rs)
            tau2 = sum(r['S2'] for r in rs)
            sec = sum(r['sec'] for r in rs)
            nev = sum(r['nev'] for r in rs)
            print(f'z = {z:g}, h = {h:g}: {n} functions{"" if full else " (incomplete)"}, {sec:.0f} s, '
                  f'{nev:.2e} points')
            print(f'   tau(h) = {tau:+.10f}   tau(2h) = {tau2:+.10f}   diff = {tau - tau2:+.2e}')
            print('   per line position: ' + '   '.join(f'{k.upper()} {v[0]:+.8f} (2h: {v[0] - v[1]:+.1e})'
                                                         for k, v in lines.items()))
            for r in rs:
                print(f'      {r["name"]:10s} {r["S"]:+.10f}  S(h)-S(2h) {r["S"] - r["S2"]:+.2e}  {r["sec"]:8.1f} s'
                      f'  {r["nev"]:.2e} pts  {r["nq"]} quad')
            if full and z < 0.5:
                rem = tau - K0 - K1 * math.sqrt(z)
                print(f'   small z: K0 + K1 sqrt z = {K0 + K1 * math.sqrt(z):+.8f}; tau - K0 - K1 sqrt z = {rem:+.3e}, '
                      f'/z = {rem / z:+.4f};  (tau - K0)/sqrt z = {(tau - K0) / math.sqrt(z):+.5f} (K1 = {K1:.5f})')


if __name__ == '__main__':
    main()
