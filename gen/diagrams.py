#!/usr/bin/env python3
"""diagrams.py -- the 18 Euler-Heisenberg diagrams of b50(EH) (gBoundB50EH2, session 01, 29 Nov 2026).

An electron line p -> p carries three vertices: the photons a and b from the electron loop and the Coulomb
vertex C (Coulomb momentum -Q).  A closed electron loop carries four: the magnetic vertex M (momentum q -> 0),
its Coulomb vertex C (momentum +Q) and the photons a and b.  A diagram is a pair of words.

  line word: the line's vertices in the order of the Dirac chain, position 1 = outgoing end, 3 = incoming end
             (as VolkovC50/B50/diagrams.py).  Photon a always precedes photon b: the two photons are
             interchangeable, and the six loop orders contain both of their orders on the loop.  So the line
             words are Cab, aCb, abC.
  loop word: M followed by the other three loop vertices in the order of the trace
             Tr[V1 S(P1) V2 S(P2) V3 S(P3) V4 S(P4)]: S(Pi) joins Vi and V(i+1), S(P4) joins V4 and V1 = M.

Code word Cab|MCab (C name D2_Cab_MCab); catalog name CAB.MCAB (photons A, B in the order of their vertices on
the line, as the template's names; C the Coulomb vertices; M the magnetic vertex).  3 line words x 6 loop words
= 18 diagrams.  Furry's theorem: the loop read backwards, MXYW -> MWYX, has the same value point by point (four
vertices, so the sign (-1)^4).  The representative of a Furry pair is its alphabetically first loop word: nine
representatives, MULT = 2 (the driver doubles them, as B60Volkov's sinc3).

Momenta (m = 1): p = (1, 0), Q = (0, Q) with z = Q^2, q = (0, q) the momentum of the magnetic field.  Injected at
the vertices:
  loop:  M: +q,  C: Q - (1 - al) q,  a: -ka,  b: -kb;
  line:  a: +ka, b: +kb, C: -Q - al q;  p enters at position 3 and leaves at position 1;
  ka + kb = Q + al q.
al is the share of q that leaves through the line's Coulomb vertex (1/2: -q/2 at each Coulomb vertex, the hard
series' choice; 0: all of q leaves through the loop's Coulomb vertex).  Loop momenta l (P4 = l) and k: ka = k
(routing 'a', the default) or kb = k (routing 'b', a test: the integrand must not change).  Propagators:
  loop line i carries P_i, with P_(i-1) = P_i + K(V_i) and P_4 = l;
  line segment m (between positions m and m+1) carries p + the momenta injected at positions m+1..3;
  photon a carries ka, photon b carries kb (from the loop to the line).
A line without loop momentum (a segment next to an outer Coulomb vertex) is a tree line: no parameter, the
constant 1/((p +- (Q + al q))^2 - 1).  If the loop lines carry l and k with opposite signs, l -> -l, so that
the matrix of the quadratic form has a non-negative off-diagonal element (the contraction basis of gen.py).

usage: diagrams.py [-v]     the catalog: one line per diagram (-v: the lines and their momenta)
"""
import itertools
import sys
from fractions import Fraction

LINE_WORDS = ['Cab', 'aCb', 'abC']
LOOP_WORDS = ['M' + ''.join(w) for w in itertools.permutations('Cab')]
BASIS = ('l', 'k', 'p', 'Q', 'q')


def mom(**kw):
    """a momentum: dict over BASIS with Fraction coefficients"""
    return {b: Fraction(kw.get(b, 0)) for b in BASIS}


def add(*ms):
    out = mom()
    for m in ms:
        for b in BASIS:
            out[b] += m[b]
    return out


def neg(m):
    return {b: -v for b, v in m.items()}


def mstr(m):
    s = ''
    for b in BASIS:
        c = m[b]
        if c == 0:
            continue
        cs = '' if abs(c) == 1 else f'{abs(c)}'
        s += ('-' if c < 0 else '+') + cs + b
    return (s[1:] if s.startswith('+') else s) or '0'


class Diagram:
    def __init__(self, line, loop, al=Fraction(1, 2), routing='a'):
        assert line in LINE_WORDS and loop in LOOP_WORDS, (line, loop)
        self.line, self.loop, self.al, self.routing = line, loop, Fraction(al), routing

    # ---- names
    def word(self):
        return f'{self.line}|{self.loop}'

    def cname(self):
        return f'{self.line}_{self.loop}'

    def name(self):
        return f'{self.line.upper()}.{self.loop.upper()}'

    def furry(self):
        return Diagram(self.line, 'M' + self.loop[:0:-1], self.al, self.routing)

    def is_rep(self):
        return self.loop <= self.furry().loop

    def rep(self):
        """the Furry representative of this diagram's pair"""
        return self if self.is_rep() else self.furry()

    def mirror(self):
        """the line read backwards with the photons relabeled (a <-> b), as a Furry representative:
        Cab|MCab -> abC|MCba.  The Sinc sums of mirror partners agree to 1e-15 (session 01, z = 0.05 to 100)."""
        sw = {'a': 'b', 'b': 'a', 'C': 'C', 'M': 'M'}
        line = ''.join(sw[c] for c in self.line[::-1])
        loop = ''.join(sw[c] for c in self.loop)
        return Diagram(line, loop, self.al, self.routing).rep()

    def is_mirror_rep(self):
        """the representative of the mirror pair among Furry representatives: the line word Cab before abC"""
        m = self.mirror()
        order = {w: i for i, w in enumerate(LINE_WORDS)}
        return (order[self.line], self.loop) <= (order[m.line], m.loop)

    # ---- momenta
    def photon_momenta(self):
        al = self.al
        if self.routing == 'a':
            ka = mom(k=1)
            kb = add(mom(Q=1, q=al), neg(ka))
        else:
            kb = mom(k=1)
            ka = add(mom(Q=1, q=al), neg(kb))
        return ka, kb

    def lines(self):
        """the propagators, in the order of the parameters x[] (x[0] = photon a, the Cheng-Wu parameter):
        photon a, photon b, loop lines P1..P4, the line segments with loop momentum.  Tree segments come last
        (no parameter).  Each: dict(label, kind 'e'|'g', mass, mom, tree, where)"""
        al = self.al
        ka, kb = self.photon_momenta()
        Kloop = {'M': mom(q=1), 'C': mom(Q=1, q=al - 1), 'a': neg(ka), 'b': neg(kb)}
        Kline = {'a': ka, 'b': kb, 'C': mom(Q=-1, q=-al)}
        out = [dict(label='a', kind='g', mass=0, mom=ka, where=('photon', 'a')),
               dict(label='b', kind='g', mass=0, mom=kb, where=('photon', 'b'))]
        P = {4: mom(l=1)}
        for i in (4, 3, 2):
            P[i - 1] = add(P[i], Kloop[self.loop[i - 1]])
        assert add(P[1], Kloop[self.loop[0]]) == P[4]
        for i in (1, 2, 3, 4):
            out.append(dict(label=f'L{i}', kind='e', mass=1, mom=P[i], where=('loop', i)))
        S = {3: mom(p=1)}
        for m in (2, 1):
            S[m] = add(S[m + 1], Kline[self.line[m]])
        assert add(S[1], Kline[self.line[0]]) == mom(p=1)
        segs = [dict(label=f's{m}', kind='e', mass=1, mom=S[m], where=('line', m)) for m in (1, 2)]
        for ln in out + segs:
            ln['tree'] = ln['mom']['l'] == 0 and ln['mom']['k'] == 0
        out += [s for s in segs if not s['tree']] + [s for s in segs if s['tree']]
        # orientation of l: non-negative off-diagonal element of the quadratic form
        prods = set(ln['mom']['l'] * ln['mom']['k'] for ln in out) - {0}
        assert len(prods) <= 1, prods
        if prods == {-1}:
            for ln in out:
                ln['mom'] = dict(ln['mom'], l=-ln['mom']['l'])
        return out

    def par_lines(self):
        return [ln for ln in self.lines() if not ln['tree']]

    def tree_lines(self):
        return [ln for ln in self.lines() if ln['tree']]

    def furry_perm(self):
        """x-index map to the Furry partner: x'[perm[i]] = x[i] (the loop lines reversed)"""
        par = self.par_lines()
        perm = list(range(len(par)))
        idx = {ln['label']: n for n, ln in enumerate(par)}
        for i in (1, 2, 3, 4):
            perm[idx[f'L{i}']] = idx[f'L{5 - i}']
        return perm


def diagrams(al=Fraction(1, 2), routing='a', reps=False):
    out = [Diagram(li, lo, al, routing) for li in LINE_WORDS for lo in LOOP_WORDS]
    return [d for d in out if d.is_rep()] if reps else out


def catalog(verbose=False):
    ds = diagrams()
    print(f'# {len(ds)} diagrams, {sum(d.is_rep() for d in ds)} up to Furry (al = 1/2, routing a)')
    print('# name       word      Furry partner  rep  params  dims  tree lines  lines with q')
    for d in ds:
        par, tree = d.par_lines(), d.tree_lines()
        withq = [ln['label'] for ln in d.lines() if ln['mom']['q'] != 0]
        print(f"{d.name():11s} {d.word():9s} {d.furry().name():13s} {'*' if d.is_rep() else ' ':3s}  "
              f"{len(par):6d} {len(par) - 1:5d}  {','.join(t['label'] for t in tree) or '-':10s}  {','.join(withq)}")
        if verbose:
            for ln in d.lines():
                print(f"      {ln['label']:3s} {ln['kind']}  {mstr(ln['mom']):22s} {'tree' if ln['tree'] else ''}")


if __name__ == '__main__':
    catalog('-v' in sys.argv)
