#!/usr/bin/env python3
"""Radiative corrections on the electron line between two static Coulomb vertices.

An n-photon diagram is a word of N = 2 + 2n vertices along the electron line, read
in the order of the Dirac chain (position 1 = outgoing end, N = incoming end):
'C' (Coulomb vertex, gamma^0) or a photon label a (radiative vertex gamma^nu_a).
The incoming electron has p = (m,0), the right Coulomb vertex injects q = (0,q),
the left one removes it, photon a carries k_a from its right end to its left end.
Segment s_m (between positions m and m+1) carries

    p + sum_{a spans m} k_a + q [cl <= m < cr].

Subgraphs are vertex ranges [i,j] with the segments inside and the photons with both
ends inside.  UV-divergent ones (Volkov): self-energy (no C, no external photon,
1PI) and vertex (one external photon vertex: one C, or one photon with a single end
inside; 1PI).  Coulomb blocks play the role of Volkov's I[G]: ranges that contain
both C, no external photon, and are 1PI outside the C span (zero-loop block [cl,cr]
when the C are adjacent).

Forest formula (Volkov, papers/1705.05800 eq. 10-11, with A -> P on blocks):

  sum_{F contains G} sum_{G' in F, block} (-1)^{|F|-1} prod_{G'' in F} M^{G'}_{G''}

  M = P (G''=G'),  U (G'' UV),  0 (G'' block inside G'),
      L (block, G' < G'' < G),  L - U (G'' = G != G').

P replaces a block by <block at external momenta p> gamma^mu; U, L act on vertex
functions at zero momentum transfer and P^2 = m^2 (U: a, L: a + m b + m^2 c), U on a
self-energy gives a(m^2) + b(m^2) Pslash.
"""
import itertools
import json
import sys


def pairings(items):
    if not items:
        yield []
        return
    a = items[0]
    for i in range(1, len(items)):
        rest = items[1:i] + items[i + 1:]
        for p in pairings(rest):
            yield [(a, items[i])] + p


class Diagram:
    def __init__(self, N, cl, cr, photons):
        self.N, self.cl, self.cr = N, cl, cr
        self.ph = sorted(tuple(sorted(p)) for p in photons)  # photon a: (i_a, j_a)
        self.lab = {}
        for m in range(1, N + 1):
            self.lab[m] = 'C' if m in (cl, cr) else None
        for a, (i, j) in enumerate(self.ph):
            self.lab[i] = a
            self.lab[j] = a

    # -- basic structure
    def word(self):
        return ''.join('C' if self.lab[m] == 'C' else 'abcdef'[self.lab[m]] for m in range(1, self.N + 1))

    def span(self, m):
        """photons spanning segment m"""
        return frozenset(a for a, (i, j) in enumerate(self.ph) if i <= m < j)

    def hasq(self, m):
        return self.cl <= m < self.cr

    def irreducible(self):
        return all(self.span(m) for m in range(1, self.N) if not self.hasq(m))

    def mirror(self):
        N = self.N
        return Diagram(N, N + 1 - self.cr, N + 1 - self.cl, [(N + 1 - j, N + 1 - i) for (i, j) in self.ph])

    def key(self):
        return (self.cl, self.cr, tuple(self.ph))

    # -- subgraphs
    def rng(self, i, j):
        inside = lambda m: i <= m <= j
        intph = [a for a, (u, v) in enumerate(self.ph) if inside(u) and inside(v)]
        extph = [a for a, (u, v) in enumerate(self.ph) if inside(u) != inside(v)]
        cs = [c for c in (self.cl, self.cr) if inside(c)]
        segs = list(range(i, j))
        spanned = lambda m: any(self.ph[a][0] <= m < self.ph[a][1] for a in intph)
        return intph, extph, cs, segs, spanned

    def subgraphs(self):
        """all candidate forest elements: dict name -> info"""
        out = []
        for i in range(1, self.N + 1):
            for j in range(i + 1, self.N + 1):
                intph, extph, cs, segs, spanned = self.rng(i, j)
                lines = frozenset([('s', m) for m in segs] + [('g', a) for a in intph])
                kind = None
                if len(cs) == 2 and not extph:
                    if all(spanned(m) for m in segs if not self.hasq(m)):
                        kind = 'block'
                elif intph and all(spanned(m) for m in segs):
                    if not cs and not extph:
                        kind = 'se'
                    elif (len(cs) == 1 and not extph) or (not cs and len(extph) == 1):
                        kind = 'vtx'
                if kind:
                    ext = None
                    if kind == 'vtx':
                        ext = ('C', cs[0]) if cs else ('g', extph[0])
                    out.append(dict(i=i, j=j, kind=kind, lines=lines, intph=intph, ext=ext))
        return out

    def forests(self):
        subs = self.subgraphs()
        G = [s for s in subs if s['i'] == 1 and s['j'] == self.N]
        assert len(G) == 1 and G[0]['kind'] == 'block', self.word()
        G = G[0]
        others = [s for s in subs if s is not G]

        def compatible(a, b):
            la, lb = a['lines'], b['lines']
            return la <= lb or lb <= la or not (la & lb)

        res = []
        for r in range(len(others) + 1):
            for comb in itertools.combinations(others, r):
                if all(compatible(a, b) for a, b in itertools.combinations(comb, 2)):
                    res.append([G] + list(comb))
        return G, res

    def terms(self):
        """Volkov terms: list of dict(sign, ops: list of (subgraph, op))"""
        G, forests = self.forests()
        out = []
        for F in forests:
            blocks = [s for s in F if s['kind'] == 'block']
            for Gp in blocks:
                if any(b is not Gp and b['lines'] < Gp['lines'] for b in blocks):
                    continue  # U on a block (UV convergent) is zero
                ops = []
                for s in F:
                    if s is Gp:
                        op = 'P'
                    elif s['kind'] == 'block':
                        op = 'LmU' if s is G else 'L'
                    else:
                        op = 'U'
                    ops.append((s, op))
                out.append(dict(sign=(-1) ** (len(F) - 1), ops=ops))
        return out

    # -- line classes (Schwinger parameters) of the whole graph
    def classes(self):
        """parametrized lines: photons and segments with loop momentum; segments with
        the same momentum share one parameter (power = multiplicity)"""
        cls = []
        for a in range(len(self.ph)):
            cls.append(dict(kind='g', ph=a, span=frozenset([a]), q=False, segs=[]))
        for m in range(1, self.N):
            sp = self.span(m)
            if not sp:
                continue  # tree segment (carries p+q, fixed)
            for c in cls:
                if c['kind'] == 's' and c['span'] == sp and c['q'] == self.hasq(m):
                    c['segs'].append(m)
                    break
            else:
                cls.append(dict(kind='s', span=sp, q=self.hasq(m), segs=[m]))
        return cls


def diagrams(nph):
    N = 2 + 2 * nph
    seen, out = {}, []
    for cl, cr in itertools.combinations(range(1, N + 1), 2):
        rpos = [m for m in range(1, N + 1) if m not in (cl, cr)]
        for pr in pairings(rpos):
            d = Diagram(N, cl, cr, pr)
            if d.irreducible():
                out.append(d)
    # group mirror pairs
    groups = []
    used = set()
    for d in out:
        if d.key() in used:
            continue
        m = d.mirror()
        used.add(d.key())
        mult = 1
        if m.key() != d.key():
            used.add(m.key())
            mult = 2
        groups.append((d, mult))
    return groups


# ---------------------------------------------------------------- factor structure
def factor_tree(d, term):
    """For a term, build the nested factors (forest elements with children).
    Returns list of factors (outermost last) with chains described abstractly."""
    ops = term['ops']
    elems = [s for s, _ in ops]
    opof = {id(s): o for s, o in ops}

    def children(E):
        inner = [s for s in elems if s is not E and s['lines'] < E['lines']]
        return [s for s in inner if not any(t is not s and s['lines'] < t['lines'] for t in inner)]

    # the projection kind of each factor and its kinematics
    facs = []
    order = sorted(elems, key=lambda s: len(s['lines']))
    index = {}
    for E in order:
        op = opof[id(E)]
        ch = sorted(children(E), key=lambda s: s['i'])
        own_ph = [a for a in E['intph'] if not any(a in c['intph'] for c in ch)]
        # kinematics: 'full' (P on G), 'block' (P on G' != G), 'zero' (U/L/LmU)
        if op == 'P':
            kin = 'full'  # lines carry p (+ q in the C span); outer momenta -> 0
        else:
            kin = 'zero'  # P^2 = m^2, external photon (or effective vertex) momentum 0
        if E['kind'] == 'block' and op == 'P':
            proj = 'avg'
        elif E['kind'] == 'se':
            proj = 'se'
        else:
            proj = 'vtx'
        # chain
        chain = []
        m = E['i']
        while m <= E['j']:
            c = next((c for c in ch if c['i'] == m), None)
            if c is not None:
                chain.append(('ins', index[id(c)]))
                m = c['j']
            else:
                lab = d.lab[m]
                if lab == 'C':
                    ext = (E['kind'] == 'vtx' and E['ext'] == ('C', m))
                    chain.append(('mu',) if ext else ('g0',))
                else:
                    if lab in E['intph']:
                        chain.append(('nu', lab))
                    else:
                        chain.append(('mu',))  # external photon vertex of a vertex factor
            if m < E['j']:
                sp = d.span(m)
                chain.append(('seg', m, sorted(a for a in sp if a in own_ph), d.hasq(m)))
            m += 1
        f = dict(elem=(E['i'], E['j']), kind=E['kind'], op=op, proj=proj, kin=kin,
                 own_ph=own_ph, children=[index[id(c)] for c in ch], chain=chain,
                 child_kinds=[(index[id(c)], c['kind'], opof[id(c)]) for c in ch])
        index[id(E)] = len(facs)
        facs.append(f)
    return facs


def describe(nph):
    groups = diagrams(nph)
    tot = sum(m for _, m in groups)
    print(f'# {nph}-photon diagrams: {tot} irreducible, {len(groups)} up to mirror symmetry')
    for d, mult in groups:
        subs = d.subgraphs()
        cls = d.classes()
        nterms = len(d.terms())
        tree = [m for m in range(1, d.N) if not d.span(m)]
        print(f'{d.word():8s} x{mult}  classes={len(cls)} dims={len(cls) - 1} tree={tree} '
              f'subgraphs=' + ','.join(f"{s['kind']}[{s['i']},{s['j']}]" for s in subs)
              + f'  terms={nterms}')
    return groups


if __name__ == '__main__':
    nph = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    groups = describe(nph)
    if '-v' in sys.argv:
        for d, mult in groups:
            print('====', d.word())
            for t in d.terms():
                print('  ', '+' if t['sign'] > 0 else '-',
                      ' '.join(f"{o}{s['kind']}[{s['i']},{s['j']}]" for s, o in t['ops']))
