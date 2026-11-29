#!/usr/bin/env python3
"""B50 (photons only) from the expansions of tau2 at small and large z and the Sinc sums between.

  B50 = (1/4 pi) Reg Int_0^oo dz z^(-3/2) tau2(z)
      = (1/4 pi) [ Int dt e^(-t/2) (tau2(e^t) - c0/(1+e^t)) - pi c0 ],    t = ln z,
c0 = tau2(0) (tau2 has no z^0 ln z).  The t integral is the trapezoid sum with step ht over
the whole line, error ~ exp(-2 pi^2/ht) since tau2 is analytic for |arg z| < pi.  Nodes with
t < ta take the small-z series, t > tb the large-z series, the others the Sinc sums (the first
Sinc file; the others only estimate its error).  The second series files, if given, estimate
the truncation of the first.  One loop (--a50): tau1 exact (tests/tau1_exact.py) between ta and tb,
A50 = (1/pi) [ ... - pi c0 ] with c0 + c1 ln z subtracted.

usage: b50.py [--a50] small.res[,small_lower.res] large.res[,large_lower.res] ta tb ht [sinc.out ...]
runs/b50.sh writes results/B50_result.log with it.
"""
import os
import sys
import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'expand'))
from series import load, monomials, func  # noqa: E402

mp.mp.dps = 30


def read_sinc(fn, ht):
    """node n -> (sum S(h), sum S(2h), number of diagrams, h)"""
    out = {}
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        w = line.split()
        t = float(w[0])
        n = round(t / ht)
        if abs(t - n * ht) > 1e-9:
            continue
        a = out.setdefault(n, [mp.mpf(0), mp.mpf(0), 0, float(w[4])])
        a[0] += mp.mpf(w[5])
        a[1] += mp.mpf(w[6])
        a[2] += 1
    return out


def main():
    args = sys.argv[1:]
    a50 = args and args[0] == '--a50'
    if a50:
        args = args[1:]
    key = 'tau1' if a50 else 'tau2'
    small = [load(f)[key] for f in args[0].split(',')]
    large = [load(f)[key] for f in args[1].split(',')]
    ta, tb, ht = float(args[2]), float(args[3]), float(args[4])
    sinc = [read_sinc(f, ht) for f in args[5:]]
    pref = 1 / mp.pi if a50 else 1 / (4 * mp.pi)

    m0 = {(a, b): c for a, b, c in monomials(small[0]) if a == 0}
    c0 = mp.mpf(str(sp.N(m0.get((0, 0), 0), 40)))
    c1 = mp.mpf(str(sp.N(m0.get((0, 1), 0), 40)))
    assert set(m0) <= {(0, 0), (0, 1)} and (a50 or not c1), m0
    fs = [func(e) for e in small]
    fl = [func(e) for e in large]
    if a50:
        sys.path.insert(0, os.path.join(HERE, 'tests'))
        import tau1_exact
        mid = lambda n: tau1_exact.tau_exact(mp.e**(n * ht))
    else:
        mid = lambda n: sinc[0][n][0]

    nlo, nhi = int(-90 / ht), int(40 / ht)
    na, nb = int(mp.ceil(ta / ht - 1e-9)), int(mp.floor(tb / ht + 1e-9))

    def g(n, f):
        t = n * ht
        z = mp.e**t
        return mp.e**(-t / 2) * (f - (c0 + c1 * t) / (1 + z))

    def total(fsm, flg, step=1):
        s = mp.mpf(0)
        for n in range(nlo - nlo % step, nhi + 1, step):
            z = mp.e**(n * ht)
            f = fsm(z) if n < na else (flg(z) if n > nb else mid(n))
            s += g(n, f)
        return pref * (step * ht * s - mp.pi * c0)

    B = total(fs[0], fl[0])
    print(f'{"A50" if a50 else "B50"} = {mp.nstr(B, 15)}   (ht={ht}, series below t={ta}, above t={tb};'
          f' c0={mp.nstr(c0, 12)})')
    if a50:
        ex = mp.pi * (mp.mpf(139) / 32 - 2 * mp.log(2))
        print(f'  exact pi(139/32 - 2 ln 2) = {mp.nstr(ex, 15)}, difference {mp.nstr(B - ex, 3)}')
    print(f'  trapezoid: step 2ht changes it by {mp.nstr(total(fs[0], fl[0], 2) - B, 3)}')
    if len(fs) > 1:
        print(f'  small-z series of lower order changes it by {mp.nstr(total(fs[1], fl[0]) - B, 3)}')
    if len(fl) > 1:
        print(f'  large-z series of lower order changes it by {mp.nstr(total(fs[0], fl[1]) - B, 3)}')
    if not a50:
        lin = quad2 = mp.mpf(0)
        print('  node   t      z          tau2(Sinc)         S(h)-S(2h)  other h - this  small-z ser - S   large-z ser - S')
        for n in range(na, nb + 1):
            S, S2, nd, h = sinc[0][n]
            assert nd == 19, (n, nd)
            z = mp.e**(n * ht)
            d = [s[n][0] - S for s in sinc[1:] if n in s]
            dn = max([abs(x) for x in d] + [abs(S - S2) * 0])
            w = pref * ht * mp.e**(-n * ht / 2)
            lin += w * dn
            quad2 += (w * dn)**2
            print(f'  {n:4d} {n * ht:5.2f} {mp.nstr(z, 6):>10} {mp.nstr(S, 15):>20} {mp.nstr(S - S2, 2):>10}'
                  f' {", ".join(mp.nstr(x, 2) for x in d):>14} {mp.nstr(fs[0](z) - S, 3):>16} {mp.nstr(fl[0](z) - S, 3):>16}')
        print(f'  Sinc error (from the other h): linear sum {mp.nstr(lin, 3)}, in quadrature {mp.nstr(mp.sqrt(quad2), 3)}')
        # moving the switch points by one node
        for n, f, lab in ((na, fs[0], 'small-z series at t=%.2f' % (na * ht)),
                          (nb, fl[0], 'large-z series at t=%.2f' % (nb * ht))):
            z = mp.e**(n * ht)
            print(f'  {lab} instead of Sinc: changes B50 by {mp.nstr(pref * ht * mp.e**(-n * ht / 2) * (f(z) - sinc[0][n][0]), 3)}')


if __name__ == '__main__':
    main()
