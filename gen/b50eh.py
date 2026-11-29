#!/usr/bin/env python3
"""b50eh.py -- b50(EH) from the Sinc table of tau(z) and the series at both ends (gBoundB50EH2, session 01), modelled
on VolkovC50/B50/b50.py (37bfaa1; copy in gen/B50/b50.py).

  2 K1 h = Int dt e^(-t/2) [tau(e^t) - (K0 + K1 e^(t/2))/(1 + e^t)] - pi K0,   t = ln z       (Eq. (ht) of the plan)
  b50(EH) = b51 (2 h - 1 - 2 ln 2),   b51 = 56 pi/135                                      (Eq. (b50))

K0 = tau(0) and K1, the sqrt(z) coefficient, are read from the small-z series.  The t integral is the trapezoid sum
with step ht over the whole line; its error falls like exp(-2 pi^2/ht) when tau is analytic for |arg z| < pi.  Nodes
t < ta take the small-z series, t > tb the large-z series, the others the Sinc table.  Without a large-z series
('none'), the nodes t > tb take c z^-2 matched to the last Sinc node: gBoundB50EH's leading power with its logarithms
ignored, so an estimate.

The Sinc table: outputs of sinc3 or sincvec3 for route A (al = 0; gen/README.md), either the nine Furry
representatives (integrands_al0.h) or the five of gen.py --mirror (integrands_al0m.h).  tau at a node is the sum of S
over its functions; in a file of the nine, a missing mirror partner is taken equal to its partner.

Series files: VolkovC50/B50/expand/assemble.py's format, 'L tau = ( ... );', in the symbols sz = sqrt(z), z (or zc),
Lz = ln z, Pi, z3, z5, ln2.

usage: b50eh.py small.res large.res|none|noneL2|fit3 ta tb ht sinc.out [sinc.out ...]   (tail_func: the tail models)
       b50eh.py --test      Eq. (ht) by the trapezoid sum against mpmath's quadrature, on a model tau
"""
import json
import os
import re
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from diagrams import Diagram  # noqa: E402

mp.mp.dps = 30
B51 = 56 * mp.pi / 135
SZ, Z, LZ = sp.symbols('sz z Lz', positive=True)
SYMS = dict(sz=SZ, z=Z, zc=Z, Lz=LZ, Pi=sp.pi, z3=sp.zeta(3), z5=sp.zeta(5), ln2=sp.log(2), gE=sp.EulerGamma)


def load_series(path, name='tau'):
    """[(a, b, c)]: the monomials c z^a ln^b z (a a half-integer, c an mpf) of 'L <name> = (...)' (name = tau, or
    gBoundB50EH's tauO, tauI, tauM for the line positions out, in, mid)"""
    txt = open(path).read()
    txt = '\n'.join(l for l in txt.splitlines() if not l.startswith('*')).replace('\n', ' ')
    m = re.search(r'L ' + name + r' = \((.*?)\);', txt)
    assert m, f'{path}: no "L {name} = (...);"'
    e = sp.expand(sp.sympify(m.group(1).replace('^', '**'), locals=SYMS).subs(SZ, sp.sqrt(Z)))
    out = {}
    for t in sp.Add.make_args(e):
        pw = t.as_powers_dict()
        a, b = sp.Rational(pw.get(Z, 0)), int(pw.get(LZ, 0))
        c = sp.simplify(t / Z ** a / LZ ** b)
        assert not c.has(Z) and not c.has(LZ), t
        assert not c.free_symbols, f'{path}: unknown symbols {c.free_symbols} in {t}'
        out[(a, b)] = out.get((a, b), 0) + c
    return [(a, b, mp.mpf(str(sp.N(c, 40)))) for (a, b), c in sorted(out.items())]


def series_func(ms):
    def f(z):
        z = mp.mpf(z)
        L = mp.log(z)
        return mp.fsum(c * z ** mp.mpf(a) * L ** b for a, b, c in ms)
    return f


def file_set(fn):
    """the header a Sinc output was made with, from its name (runs/s01_pts.sbatch writes s01v_<set>_<tag>_h<h>.out):
    [(word, factor)] by diagram index, from gen/integrands_<set>.json.  The output itself does not name its header,
    and the nine-function al0 and the five-function al0m share their words but not their factors."""
    m = re.search(r'_(al0m|al0)_', os.path.basename(fn))
    assert m, f'{fn}: the name must contain _al0_ or _al0m_ (the header of gen/ it was computed with)'
    meta = json.load(open(os.path.join(HERE, f'integrands_{m.group(1)}.json')))
    return [(d['word'], d.get('factor', 1)) for d in meta]


def read_sinc(files, ht):
    """node n -> (tau, its lattice error, the coarsest of the finest steps used): tau = the sum over the nine Furry
    representatives of S at the finest h of the files, a representative and its mirror partner pooled; the error is
    the sum of |S(finest h) - S(next coarser h)| (an upper bound; nan if a function has one h only).  Rows of an al0m
    file are divided by their factor, so both headers give values per diagram."""
    rows = {}                                   # (n, word) -> {h: S per diagram}
    for fn in files:
        dset = file_set(fn)
        for line in open(fn):
            if line.startswith('#') or not line.strip():
                continue
            w = line.split()
            t, i, word, h, S = float(w[0]), int(w[2]), w[3], float(w[4]), mp.mpf(w[5])
            assert dset[i][0] == word, f'{fn}: diagram {i} is {dset[i][0]} in its header, not {word}'
            n = round(t / ht)
            if abs(t - n * ht) > 1e-9:
                continue
            rows.setdefault((n, word), {})[h] = S / dset[i][1]
    nodes = {}
    for (n, word), hs in rows.items():
        nodes.setdefault(n, {})[word] = hs
    out = {}
    for n, ws in sorted(nodes.items()):
        tau, err, hmax, ok = mp.mpf(0), mp.mpf(0), 0, True
        for d in (Diagram(l, 'M' + p) for l in ('Cab', 'aCb', 'abC') for p in ('Cab', 'Cba', 'aCb')):
            hs = dict(ws.get(d.mirror().word(), {}))      # mirror partners are equal (to 1e-15): pool their steps
            hs.update(ws.get(d.word(), {}))
            if not hs:
                ok = False
                continue
            hl = sorted(hs)
            tau += hs[hl[0]]
            err += abs(hs[hl[0]] - hs[hl[1]]) if len(hl) > 1 else mp.nan
            hmax = max(hmax, hl[0])
        if ok:
            out[n] = (tau, err, hmax)
        else:
            print(f'# node t = {n * ht:g}: incomplete ({sorted(ws)})')
    return out


def eq_ht(tau_of_n, ht, K0, K1, nlo, nhi, step=1):
    """the trapezoid sum of Eq. (ht): returns h"""
    s = mp.mpf(0)
    for n in range(nlo - nlo % step, nhi + 1, step):
        t = n * ht
        z = mp.e ** t
        s += mp.e ** (-t / 2) * (tau_of_n(n) - (K0 + K1 * mp.e ** (t / 2)) / (1 + z))
    return (step * ht * s - mp.pi * K0) / (2 * K1)


def test():
    """a model with the small-z form K0 + K1 sqrt z + O(z) and a z^-2 fall-off: Eq. (ht) by quadrature against the
    trapezoid sum (the machinery of this script; the plan's formulas are tested in calc/plan_numbers.py)"""
    K0, K1 = (16 - 19 * mp.pi ** 2) / 108, 14 * mp.pi ** 2 / 135
    tau = lambda z: (K0 + K1 * mp.sqrt(z) + 3 * z) / (1 + z) ** 2 + K1 * z * mp.sqrt(z) / (1 + z) ** 2
    f = lambda t: mp.e ** (-t / 2) * (tau(mp.e ** t) - (K0 + K1 * mp.e ** (t / 2)) / (1 + mp.e ** t))
    hq = (mp.quad(f, [-mp.inf, -10, 0, 10, mp.inf]) - mp.pi * K0) / (2 * K1)
    print(f'model: h by quadrature {mp.nstr(hq, 15)}')
    for ht in (1.0, 0.5, 0.25):
        h = eq_ht(lambda n: tau(mp.e ** (n * ht)), ht, K0, K1, int(-90 / ht), int(90 / ht))
        print(f'  trapezoid, ht = {ht}: h = {mp.nstr(h, 15)}, difference {mp.nstr(h - hq, 3)}')
    ok = abs(eq_ht(lambda n: tau(mp.e ** (n * 0.5)), 0.5, K0, K1, -180, 180) - hq) < 1e-12
    print('ok' if ok else 'FAIL')


def tail_func(sinc, nb, ht, large):
    """tau above the last Sinc node t_b = nb ht: gBoundB50EH's large-z series (a file), or a model matched to the
    Sinc table (an estimate; gBoundB50EH's leading power is z^-2 times a quadratic in ln z):
      none    c z^-2, matched at t_b;
      noneL2  c z^-2 (ln z / ln z_b)^2, matched at t_b;
      fit3    z^-2 (a + b ln z + c ln^2 z), fitted to the nodes t_b - 2 ht, t_b - ht, t_b."""
    zb = mp.e ** (nb * ht)
    if large == 'none':
        c = sinc[nb][0] * zb ** 2
        return lambda z: c / z ** 2, f'tau = c z^-2 above t = {nb * ht:g}, matched there (an estimate)'
    if large == 'noneL2':
        c = sinc[nb][0] * zb ** 2 / mp.log(zb) ** 2
        return (lambda z: c * mp.log(z) ** 2 / z ** 2,
                f'tau = c z^-2 (ln z/ln z_b)^2 above t = {nb * ht:g}, matched there (an estimate)')
    if large == 'fit3':
        ns = (nb - 2, nb - 1, nb)
        A = mp.matrix([[1, n * ht, (n * ht) ** 2] for n in ns])
        y = mp.matrix([sinc[n][0] * mp.e ** (2 * n * ht) for n in ns])
        a, b, c = mp.lu_solve(A, y)
        return (lambda z: (a + b * mp.log(z) + c * mp.log(z) ** 2) / z ** 2,
                f'tau = z^-2 (a + b ln z + c ln^2 z) above t = {nb * ht:g}, fitted to the last three nodes '
                f'(a = {mp.nstr(a, 5)}, b = {mp.nstr(b, 5)}, c = {mp.nstr(c, 5)}; an estimate)')
    return series_func(load_series(large)), f'tau = the large-z series of {large} above t = {nb * ht:g}'


def compute(ms, sinc, ta, tb, ht, large='none', step=1):
    """Eq. (ht) and Eq. (b50) from the small-z series ms (load_series), the Sinc table (read_sinc) on the nodes
    ta <= t <= tb, and the tail above tb (tail_func).  Returns a dict: h, b50, K0, K1, na, nb, the functions fs (small
    z), fl (large z) and tau_of_n, and the note on the tail."""
    m0 = {(a, b): c for a, b, c in ms}
    K0, K1 = m0.get((0, 0), mp.mpf(0)), m0.get((sp.Rational(1, 2), 0), mp.mpf(0))
    assert (0, 1) not in m0, 'a ln z term at z^0'
    fs = series_func(ms)
    na, nb = int(mp.ceil(ta / ht - 1e-9)), int(mp.floor(tb / ht + 1e-9))
    missing = [n for n in range(na, nb + 1) if n not in sinc]
    assert not missing, f'Sinc nodes missing at t = {[n * ht for n in missing]}'
    fl, note = tail_func(sinc, nb, ht, large)
    tau_of_n = lambda n: fs(mp.e ** (n * ht)) if n < na else (fl(mp.e ** (n * ht)) if n > nb else sinc[n][0])
    h = eq_ht(tau_of_n, ht, K0, K1, int(-90 / ht), int(60 / ht), step)
    return dict(h=h, b50=B51 * (2 * h - 1 - 2 * mp.log(2)), K0=K0, K1=K1, na=na, nb=nb, fs=fs, fl=fl,
                tau_of_n=tau_of_n, note=note)


def main():
    if sys.argv[1:] == ['--test']:
        return test()
    small, large, ta, tb, ht = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    ms = load_series(small)
    sinc = read_sinc(sys.argv[6:], ht)
    r = compute(ms, sinc, ta, tb, ht, large)
    r2 = compute(ms, sinc, ta, tb, ht, large, step=2)
    h, b50, K0, K1, na, nb, fs, fl = (r[k] for k in ('h', 'b50', 'K0', 'K1', 'na', 'nb', 'fs', 'fl'))
    print(f'# {r["note"]}')
    print(f'K0 = {mp.nstr(K0, 12)}, K1 = {mp.nstr(K1, 12)}; Sinc nodes t = {na * ht:g} .. {nb * ht:g}, step {ht:g}')
    print(f'h = {mp.nstr(h, 12)},  b50(EH) = b51 (2h - 1 - 2 ln 2) = {mp.nstr(b50, 12)}')
    print(f'  trapezoid with step 2 ht changes b50 by {mp.nstr(r2["b50"] - b50, 3)}')
    print('  node    t        z     tau(Sinc)      lattice err  h     small-z series - Sinc   large-z - Sinc   '
          'weight in b50')
    lat = mp.mpf(0)
    for n in range(na, nb + 1):
        z = mp.e ** (n * ht)
        w = B51 * 2 * ht * mp.e ** (-n * ht / 2) / (2 * K1)
        tau, err, hh = sinc[n]
        lat += w * err
        print(f'  {n:4d} {n * ht:6.2f} {mp.nstr(z, 6):>9} {mp.nstr(tau, 12):>16} {mp.nstr(err, 2):>8} {hh:5.2f} '
              f'{mp.nstr(fs(z) - tau, 3):>12} {mp.nstr(fl(z) - tau, 3):>16} {mp.nstr(w, 3):>10}')
    print(f'  lattice: sum of weight x err = {mp.nstr(lat, 3)} in b50 (an upper bound)')


if __name__ == '__main__':
    main()
