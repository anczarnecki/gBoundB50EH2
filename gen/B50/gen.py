#!/usr/bin/env python3
"""Volkov-subtracted Schwinger-parametric integrands of the electron factor, any number of
radiative photons, as C code.  The Dirac traces are taken by FORM.

Conventions (as SINC/gen.py): m = 1, p = (1,0), q = (0,q), z = q^2.  Each photon is a loop:
(alpha/4pi) Int d^4k/(i pi^2) gamma^nu ... gamma_nu / k^2, electron propagators
S = (pslash + 1)/(p^2 - 1), Coulomb vertices gamma^0 = pslash, <X> = Tr[(1 + pslash) X]/4.
Loop lines are written with positive denominators D = m^2 - P^2, S = -(Pslash + 1)/D,
1/k^2 = -1/D_k, which gives the overall sign (-1)^(electron lines + photons); tree lines
(p + q, no loop momentum) give -1/z each.

A term of Volkov's forest formula (diagrams.py) is a product of nested factors.  Each factor
is a subgraph reduced by its children, with its own loop momenta (its own photons) and its
own Schwinger parameters:
  P    block at the external momenta p (q through the Coulomb span), projected with < >;
  U    self-energy at P^2 = m^2 (a + b Pslash) or vertex at zero transfer (a gamma^mu);
  L    reduced block at zero transfer: a + b + c;  LmU on the whole graph: b + c.
The factors are combined under one overall scale lambda: Delta = sum Delta_f,
U = prod U_f, and lambda gives Gamma(Dexp)/Delta^Dexp with Dexp = sum(powers) - 2 nph - J,
J = number of Gaussian contractions.  Dexp = 0 parts are summed over the terms as
-c ln Delta (their coefficients cancel point by point).

Output: integrands<nph>.h with one function per diagram, x[] = class parameters
(x[0] = 1, Cheng-Wu), and a table of the diagrams.
usage: gen.py nph [form-binary] [--diag W1,W2,..] [--out FILE]
  --diag: only these diagrams (code words such as aCbacCbc, or catalog names such as ABCADBCD),
          in this order; the functions keep the names D<nph>_<n> of the full list and the
          table INDEX<nph> gives n.  Default output integrands<nph>_<name1>_...h.
Factors with three own loops (L = 3) write each contraction sum_{a in S, b in S'} A^-1_ab of
two line spans S, S' as one expanded polynomial (one ew per pair of spans).  GEN_SPANPAIRS=1
(a test) does the same for L = 2; the default output for nph = 1, 2 is unchanged.
"""
import itertools
import math
import os
import re
import subprocess
import sys

from diagrams import diagrams

FORM = os.environ.get('FORM', 'form')
SPANPAIRS = bool(os.environ.get('GEN_SPANPAIRS'))  # test only: the L = 3 contraction basis also for L = 2
NEGLOG = []  # factors whose polynomials have negative coefficients (reported, not an error)


# ------------------------------------------------------------------ factor trees
def classes_of(d):
    cls = d.classes()
    seg2cls, ph2cls = {}, {}
    for ci, c in enumerate(cls):
        c['power'] = 1 if c['kind'] == 'g' else len(c['segs'])
        if c['kind'] == 'g':
            ph2cls[c['ph']] = ci
        for m in c['segs']:
            seg2cls[m] = ci
    return cls, seg2cls, ph2cls


def build_factors(d, term, cls, seg2cls, ph2cls):
    ops = term['ops']
    elems = [s for s, _ in ops]
    opof = {id(s): o for s, o in ops}

    def children(E):
        inn = [s for s in elems if s is not E and s['lines'] < E['lines']]
        return [s for s in inn if not any(t is not s and s['lines'] < t['lines'] for t in inn)]

    order = sorted(elems, key=lambda s: len(s['lines']))
    facs, index = [], {}
    for E in order:
        op = opof[id(E)]
        ch = sorted(children(E), key=lambda s: s['i'])
        own_ph = [a for a in E['intph'] if not any(a in c['intph'] for c in ch)]
        if op == 'P':
            assert E['kind'] == 'block'
            proj, kin = 'avg', 'full'
        elif op == 'U':
            assert E['kind'] in ('se', 'vtx')
            proj, kin = E['kind'], 'zero'
        else:
            assert E['kind'] == 'block' and op in ('L', 'LmU')
            proj, kin = 'vtx', 'zero'
        # where is the open vertex (proj vtx)?
        open_pos = None
        if proj == 'vtx':
            if E['kind'] == 'vtx':
                e = E['ext']
                if e[0] == 'C':
                    open_pos = e[1]
                else:
                    a = e[1]
                    i_a, j_a = d.ph[a]
                    open_pos = i_a if E['i'] <= i_a <= E['j'] else j_a
            else:
                bl = [c for c in ch if c['kind'] == 'block']
                assert len(bl) == 1
                open_pos = bl[0]['i']
        slots = []
        m = E['i']
        while True:
            c = next((c for c in ch if c['i'] == m), None)
            if c is not None:
                ci = index[id(c)]
                cf = facs[ci]
                if open_pos is not None and c['i'] <= open_pos <= c['j']:
                    role = ('open',)
                elif cf['kind'] == 'se':
                    role = ('se', m - 1)            # segment to its left (same class on the right)
                    assert m - 1 >= E['i'] and c['j'] < E['j']
                    assert seg2cls.get(m - 1) == seg2cls.get(c['j']), 'SE between different classes'
                elif cf['kind'] == 'vtx':
                    ext = c['ext']
                    if ext[0] == 'C':
                        role = ('C',)
                    else:
                        assert ext[1] in own_ph, 'vertex child with a photon external to the parent'
                        role = ('ph', ext[1])
                else:
                    raise RuntimeError('block child outside an L/LmU factor')
                slots.append(('child', ci, role))
                m = c['j']
            else:
                lab = d.lab[m]
                if m == open_pos:
                    slots.append(('open',))
                elif lab == 'C':
                    slots.append(('C',))
                else:
                    assert lab in own_ph, (d.word(), E, lab)
                    slots.append(('ph', lab))
            if m == E['j']:
                break
            slots.append(('seg', m))
            m += 1
        # lines of the factor
        segs = [s[1] for s in slots if s[0] == 'seg']
        segcls = sorted(set(seg2cls[m] for m in segs if m in seg2cls))
        for ci in segcls:
            assert all(mm in segs for mm in cls[ci]['segs']), 'class split between factors'
        lines = [ph2cls[a] for a in own_ph] + segcls
        f = dict(idx=len(facs), rng=(E['i'], E['j']), kind=E['kind'], op=op, proj=proj, kin=kin,
                 own_ph=own_ph, slots=slots, lines=lines, segcls=segcls,
                 children=[index[id(c)] for c in ch], ext=E.get('ext'))
        index[id(E)] = len(facs)
        facs.append(f)
    return facs


# ------------------------------------------------------------------ per-factor kinematics
def span_f(d, f, m):
    """own photons of factor f spanning segment m"""
    return [a for a in f['own_ph'] if d.ph[a][0] <= m < d.ph[a][1]]


def hasq_f(d, f, m):
    return f['kin'] == 'full' and d.hasq(m)


def seg_info(d, f, cls):
    """[(class, own-photon indices spanning it, hasq)] for the segment classes of factor f"""
    own = f['own_ph']
    out = []
    for ci in f['segcls']:
        m0 = cls[ci]['segs'][0]
        out.append((ci, tuple(own.index(a) for a in span_f(d, f, m0)), hasq_f(d, f, m0)))
    return out


def factor_algebra(d, f, cls, ph2cls):
    """Linear algebra of factor f as expanded polynomials in its parameters (sympy), so that the
    C code evaluates them without cancellations:
      U = det A,  IB[a] = U (A^-1 b)_a,  IC[a] = U (A^-1 c)_a,  Delta = (D0 + z D1)/U,
      E: the contractions A^-1_ab in a positive basis (L = 1: 1/U; L = 2: alpha/U, beta/U,
      gamma/U with A^-1 = [[beta+gamma, -gamma], [-gamma, alpha+gamma]]/U)."""
    import sympy as sp
    own = f['own_ph']
    L = len(own)
    si = seg_info(d, f, cls)
    if L == 0 and not si:
        return None
    X = {}
    for ci, _, _ in si:
        X[ci] = sp.Symbol(f'x{ci}')
    for a in own:
        X[ph2cls[a]] = sp.Symbol(f'x{ph2cls[a]}')
    A = sp.Matrix(L, L, lambda a, b: (X[ph2cls[own[a]]] if a == b else 0) +
                  sum((X[ci] for ci, s, _ in si if a in s and b in s), sp.Integer(0)))
    bv = [sum((X[ci] for ci, s, _ in si if a in s), sp.Integer(0)) for a in range(L)]
    cv = [sum((X[ci] for ci, s, q in si if a in s and q), sp.Integer(0)) for a in range(L)]
    Qt = sum((X[ci] for ci, s, q in si if q), sp.Integer(0))
    if L == 0:
        # lines without own loop momentum (P on the zero-loop block): 1/(m^2 - (p+q)^2) = 1/z
        assert f['kin'] == 'full' and all(q for _, _, q in si)
        gens = sorted(X.values(), key=lambda s_: int(s_.name[1:]))
        return dict(L=0, U=sp.Integer(1), IB=[], IC=[], D0=sp.Integer(0), D1=Qt, E={}, Ainv={},
                    gens=gens, neg=[])
    U = sp.expand(A.det())
    adj = A.adjugate()
    IB = [sp.expand(sum(adj[a, b] * bv[b] for b in range(L))) for a in range(L)]
    IC = [sp.expand(sum(adj[a, b] * cv[b] for b in range(L))) for a in range(L)]
    D0 = sp.expand(sum(bv[a] * IB[a] for a in range(L)))
    D1 = sp.expand(U * Qt - sum(cv[a] * IC[a] for a in range(L)))
    if L == 1:
        E = {'0': sp.Integer(1)}
        Ainv = {(0, 0): {'0': 1}}
    elif L == 2 and not SPANPAIRS:
        E = {'a': sp.expand(adj[1, 1] + adj[0, 1]), 'b': sp.expand(adj[0, 0] + adj[0, 1]),
             'g': sp.expand(-adj[0, 1])}
        Ainv = {(0, 0): {'b': 1, 'g': 1}, (1, 1): {'a': 1, 'g': 1}, (0, 1): {'g': -1}}
        if E['g'] == 0:  # no line shared by the two loops
            del E['g']
            Ainv = {k: {e: c for e, c in v.items() if e != 'g'} for k, v in Ainv.items()}
    elif L <= 3:
        # one basis element per pair of line spans: W(S, S') = U sum_{a in S, b in S'} A^-1_ab,
        # expanded (the cancellations between the entries of adj happen here, symbolically)
        spans = sorted(set(s for _, s, _ in si if s))
        names = iter('0123456789hijklmnopqrstuvwxyz')
        E, W, seen = {}, {}, {}
        for n1, S1 in enumerate(spans):
            for S2 in spans[n1:]:
                p = sp.expand(sum(adj[a, b] for a in S1 for b in S2))
                if p == 0:
                    continue
                sgn = -1 if sp.Poly(p, *X.values()).coeffs()[0] < 0 else 1
                q = sp.expand(sgn * p)
                if q not in seen:
                    seen[q] = next(names)
                    E[seen[q]] = q
                W[(S1, S2)] = {seen[q]: sgn}
        Ainv = {}
    else:
        raise NotImplementedError('factors with more than three own loops')
    Ainv[(1, 0)] = Ainv.get((0, 1), {})
    gens = sorted(X.values(), key=lambda s: int(s.name[1:]))
    neg = [nm for nm, p in [('U', U), ('D0', D0), ('D1', D1)] + [(f'IB{a}', IB[a]) for a in range(L)] +
           [(f'E{e}', p) for e, p in E.items()]
           if p != 0 and any(c < 0 for c in sp.Poly(p, *gens).coeffs())]
    out = dict(L=L, U=U, IB=IB, IC=IC, D0=D0, D1=D1, E=E, Ainv=Ainv, gens=gens, neg=neg)
    if L == 3 or (L == 2 and SPANPAIRS):
        out['W'] = W
    return out


def cpoly(expr, gens):
    """expanded integer polynomial in x's -> C"""
    import sympy as sp
    if expr == 0:
        return '((REAL)0)'
    P = sp.Poly(expr, *gens)
    out = []
    for mon, co in P.terms():
        fac = []
        for g, e in zip(gens, mon):
            if e:
                nm = f'x[{g.name[1:]}]'
                fac.append(nm if e == 1 else f'P{e}({nm})')
        co = int(co)
        s = '*'.join(fac)
        if abs(co) != 1 or not fac:
            s = f'((REAL){abs(co)})' + ('*' + s if s else '')
        out.append(('-' if co < 0 else '+') + s)
    s = ''.join(out)
    return '(' + (s[1:] if s[0] == '+' else s) + ')'


# ------------------------------------------------------------------ FORM strings
def numerator_exprs(d, f, cls, seg2cls, variant, alg):
    """Gaussian-averaged chain of factor f for a variant (tuple of '1'/'P' per SE child, in the
    order of f['children'] restricted to SE children).  Returns {j: string} for each projection
    component: dict comp -> {j: FORM expression}."""
    # expand child SE slots into the variant
    se_children = [s for s in f['slots'] if s[0] == 'child' and s[2][0] == 'se']
    vmap = {s[1]: v for s, v in zip(se_children, variant)}
    items = []   # list of (type, data): 'C','ph','open','seg','pslash','childC','childph','childopen'
    for s in f['slots']:
        if s[0] == 'child':
            role = s[2]
            if role[0] == 'se':
                if vmap[s[1]] == 'P':
                    items.append(('pslash', role[1]))
            elif role[0] == 'open':
                items.append(('open',))
            elif role[0] == 'C':
                items.append(('C',))
            else:
                items.append(('ph', role[1]))
        else:
            items.append(s)
    own = f['own_ph']
    lam = [i for i, it in enumerate(items) if it[0] in ('seg', 'pslash') and span_f(d, f, it[1])]

    def sidx(m):
        return [own.index(a) for a in span_f(d, f, m)]

    def wname(i, k):
        """sum_{a in span i, b in span k} A^-1_ab in the basis ew* of factor_algebra"""
        if 'W' in alg:  # L = 3: one basis element per pair of spans
            S1, S2 = sorted([tuple(sorted(sidx(items[i][1]))), tuple(sorted(sidx(items[k][1])))])
            co = alg['W'].get((S1, S2), {})
            s = ''.join(f'{c:+d}*ew{e}' for e, c in sorted(co.items()) if c)
            return f'({s})' if s else None
        co = {}
        for a in sidx(items[i][1]):
            for b in sidx(items[k][1]):
                for e, c in alg['Ainv'].get((a, b), {}).items():
                    co[e] = co.get(e, 0) + c
        s = ''.join(f'{c:+d}*ew{e}' for e, c in sorted(co.items()) if c)
        return f'({s})' if s else None

    def slot_str(it, paired, ridx, open_as):
        t = it[0]
        if t == 'C':
            return 'g_(1,p)'
        if t == 'ph':
            return f'g_(1,nu{it[1]})'
        if t == 'open':
            return 'g_(1,mu)' if open_as == 'mu' else 'g_(1,p)'
        m = it[1]
        if paired:
            return f'g_(1,r{ridx})'
        ci = seg2cls.get(m)
        if ci is None:  # tree segment (full kinematics only)
            assert hasq_f(d, f, m)
            base = 'g_(1,p)+g_(1,q)'
        else:
            # u = 1 - sum ib, v = hasq - sum ic (ib, ic = shifts of the loop momenta), so that
            # the soft limits (ib, ic -> 0) cancel symbolically.  After the shift every line of a
            # full-kinematics factor has a q component.
            sp_ = sidx(m)
            base = '(1' + ''.join(f'-ib{a}' for a in sp_) + ')*g_(1,p)'
            if f['kin'] == 'full':
                base += '+(' + ('1' if hasq_f(d, f, m) else '0') + ''.join(f'-ic{a}' for a in sp_) + ')*g_(1,q)'
        return f'({base}+gi_(1))' if t == 'seg' else f'({base})'

    def strings(open_as):
        out = {}
        for r in range(0, len(lam) + 1, 2):
            for sub in itertools.combinations(lam, r):
                for match in perfect_matchings(list(sub)):
                    ws = [wname(i, k) for i, k in match]
                    if any(w is None for w in ws):
                        continue
                    pairidx = {}
                    for n, (i, k) in enumerate(match):
                        pairidx[i] = n + 1
                        pairidx[k] = n + 1
                    body = '*'.join(slot_str(it, i in pairidx, pairidx.get(i), open_as)
                                    for i, it in enumerate(items))
                    coef = '*'.join(['(-1/2)*' + w for w in ws]) or '1'
                    out.setdefault(len(match), []).append(f'{coef}*{body}')
        return {j: '+'.join(v) for j, v in out.items()}

    comps = {}
    if f['proj'] == 'avg':
        for j, s in strings(None).items():
            comps.setdefault('avg', {})[j] = f'(1/4)*(gi_(1)+g_(1,p))*({s})'
    elif f['proj'] == 'se':
        for j, s in strings(None).items():
            comps.setdefault('a', {})[j] = f'(1/4)*({s})'
            comps.setdefault('b', {})[j] = f'(1/4)*g_(1,p)*({s})'
    else:
        # vertex projections, combined inside FORM (the traces cancel in the soft limits):
        # T1 = Tr[gamma_mu X^mu], T2 = Tr[X(mu -> pslash)], T3 = Tr[pslash X(mu -> pslash)]
        smu, sp_ = strings('mu'), strings('p')
        for j in sorted(set(smu) | set(sp_)):
            T1 = f'g_(1,mu)*({smu[j]})' if j in smu else '0'
            T2 = f'({sp_[j]})' if j in sp_ else '0'
            T3 = f'g_(1,p)*({sp_[j]})' if j in sp_ else '0'
            if f['op'] == 'U':
                e = f'(1/12)*({T1}-{T3})'
            elif f['op'] == 'L':
                e = f'(1/4)*({T2}+{T3})'
            else:
                e = f'(1/12)*(3*{T2}+4*{T3}-{T1})'
            comps.setdefault('o', {})[j] = e
    return comps, len(lam) // 2


def perfect_matchings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for i in range(1, len(lst)):
        rest = lst[1:i] + lst[i + 1:]
        for m in perfect_matchings(rest):
            yield [(a, lst[i])] + m


# ------------------------------------------------------------------ FORM run
def run_form(exprs, tag, workdir):
    """exprs: list of (name, string).  Returns {name: polynomial string}."""
    syms = set(['z'])
    for _, s in exprs:
        syms.update(re.findall(r'\b(ib\d+|ic\d+|ew[0-9a-z])\b', s))
    syms.discard('z')
    idx = set(re.findall(r'\b(nu\d+|r\d+)\b', ' '.join(s for _, s in exprs)))
    prog = ['#-', 'Off statistics;', 'Format 250;', 'Format nospaces;',
            'Symbols z' + ''.join(',' + s for s in sorted(syms)) + ';',
            'Vectors p,q;', 'Indices mu' + ''.join(',' + i for i in sorted(idx)) + ';']
    for name, s in exprs:
        prog.append(f'L {name} = {s};')
    prog += ['trace4,1;', '.sort', 'id p.p = 1;', 'id q.q = -z;', 'id p.q = 0;', '.sort']
    out = os.path.join(workdir, f'{tag}.out')
    prog.append(f'#remove <{out}>')
    for name, _ in exprs:
        prog.append(f'#write <{out}> "{name}=%E;", {name}')
    prog.append('.end')
    frm = os.path.join(workdir, f'{tag}.frm')
    with open(frm, 'w') as fh:
        fh.write('\n'.join(prog) + '\n')
    r = subprocess.run([FORM, '-q', frm], capture_output=True, text=True, cwd=workdir)
    if r.returncode != 0:
        sys.stderr.write(r.stdout[-3000:] + r.stderr[-3000:])
        raise RuntimeError('FORM failed for ' + tag)
    txt = open(out).read().replace('\n', '').replace(' ', '')
    res = {}
    for chunk in txt.split(';'):
        if '=' in chunk:
            k, v = chunk.split('=', 1)
            res[k] = v
    return res


TOK = re.compile(r'[A-Za-z_][A-Za-z_0-9]*|\d+|\^|[-+*/()]')


def to_c(poly):
    if poly == '0' or poly == '':
        return '((REAL)0)'
    toks = TOK.findall(poly)
    assert ''.join(toks) == poly, poly[:200]
    out = []
    i = 0
    while i < len(toks):
        t = toks[i]
        if i + 2 < len(toks) and toks[i + 1] == '^':
            n = int(toks[i + 2])
            base = t if not t.isdigit() else f'((REAL){t})'
            out.append(f'P{n}({base})')
            i += 3
            continue
        out.append(f'((REAL){t})' if t.isdigit() else t)
        i += 1
    return ''.join(out)


# ------------------------------------------------------------------ C code for one diagram
def gen_diagram(d, mult, nph, workdir, dname):
    cls, seg2cls, ph2cls = classes_of(d)
    terms = d.terms()
    ncls = len(cls)
    Ntot = sum(c['power'] for c in cls)
    J0 = Ntot - 2 * nph  # Dexp = J0 - J
    ne = sum(c['power'] for c in cls if c['kind'] == 's')
    ntree = sum(1 for m in range(1, d.N) if not d.span(m))
    gsign = (-1) ** (ne + nph)
    # Cheng-Wu: x[0] = parameter of photon 0, class order as in cls (photons first)
    assert cls[0]['kind'] == 'g'
    exprs = []
    tinfo = []
    for ti, t in enumerate(terms):
        facs = build_factors(d, t, cls, seg2cls, ph2cls)
        finfo = []
        for f in facs:
            alg = factor_algebra(d, f, cls, ph2cls)
            if alg and alg['neg']:
                NEGLOG.append(f"{d.word()} term {ti} factor {f['idx']}: negative coefficients in {alg['neg']}")
            nse = sum(1 for s in f['slots'] if s[0] == 'child' and s[2][0] == 'se')
            variants = list(itertools.product('1P', repeat=nse))
            vinfo = []
            for vi, v in enumerate(variants):
                comps, jmax = numerator_exprs(d, f, cls, seg2cls, v, alg)
                names = {}
                for comp, byj in comps.items():
                    for j, s in byj.items():
                        nm = f't{ti}f{f["idx"]}v{vi}j{j}{comp}'
                        exprs.append((nm, s))
                        names[(comp, j)] = nm
                vinfo.append(dict(v=v, names=names, jmax=jmax))
            finfo.append(dict(f=f, variants=vinfo, alg=alg))
        tinfo.append(dict(sign=t['sign'], facs=finfo))
    polys = run_form(exprs, dname, workdir)

    C = []
    w = C.append
    w(f'/* diagram {d.word()}  x{mult}: {ncls} classes, Ntot={Ntot}, {len(terms)} terms */')
    for ci, c in enumerate(cls):
        desc = f"photon {'abcdef'[c['ph']]}" if c['kind'] == 'g' else \
            f"segments {c['segs']} span {''.join('abcdef'[a] for a in sorted(c['span']))}{' +q' if c['q'] else ''}"
        w(f'/*   x[{ci}]: {desc}, power {c["power"]} */')
    w(f'static REAL FN({dname})(const REAL *x, REAL z) {{')
    w('  REAL val = 0, lgsum = 0, lgchk = 0, asum = 0, Dref = 0;')
    for ti, T in enumerate(tinfo):
        w(f'  {{ /* term {ti}: sign {T["sign"]:+d}: ' +
          ' '.join(f"{F['f']['op']}{F['f']['kind']}[{F['f']['rng'][0]},{F['f']['rng'][1]}]" for F in T['facs']) + ' */')
        w('    REAL Dtot = 0, UU = 1;')
        for F in T['facs']:
            f = F['f']
            k = f['idx']
            alg = F['alg']
            # parameters of the factor: U, the shifts ib/ic, the contraction basis ew, Delta --
            # all from expanded polynomials (no cancellations between large terms)
            if alg is None:
                w(f'    REAL U{k} = 1, Dl{k} = 0;')
            elif alg['L'] == 0:
                w(f'    REAL U{k} = 1, Dl{k} = z*{cpoly(alg["D1"], alg["gens"])};')
            else:
                g = alg['gens']
                w(f'    REAL U{k} = {cpoly(alg["U"], g)}, iU{k} = 1/U{k};')
                for a in range(alg['L']):
                    w(f'    REAL ib{k}_{a} = {cpoly(alg["IB"][a], g)}*iU{k};')
                    if f['kin'] == 'full':
                        w(f'    REAL ic{k}_{a} = {cpoly(alg["IC"][a], g)}*iU{k};')
                for e, p in alg['E'].items():
                    w(f'    REAL ew{k}_{e} = {cpoly(p, g)}*iU{k};')
                dl = cpoly(alg['D0'], g)
                if f['kin'] == 'full' and alg['D1'] != 0:
                    dl += f'+z*{cpoly(alg["D1"], g)}'
                w(f'    REAL Dl{k} = ({dl})*iU{k};')
            w(f'    Dtot += Dl{k}; UU *= U{k}*U{k};')
            # numerators and the output of the factor: out{k}_{comp}[J]
            JM = 2 * nph + 2
            outs = {'avg': ['avg'], 'se': ['a', 'b'], 'vtx': ['o']}[f['proj']]
            for oc in outs:
                w(f'    REAL out{k}_{oc}[{JM}] = {{0}};')
            # children outputs: SE children give a, b; others give o or avg
            se_children = [s[1] for s in f['slots'] if s[0] == 'child' and s[2][0] == 'se']
            oth_children = [s[1] for s in f['slots'] if s[0] == 'child' and s[2][0] != 'se']
            for vi, V in enumerate(F['variants']):
                for (comp, j), nm in sorted(V['names'].items()):
                    cexpr = re.sub(r'\b(ib|ic|ew)([0-9a-z])\b', lambda m_: f'{m_.group(1)}{k}_{m_.group(2)}',
                                   to_c(polys[nm]))
                    w(f'    REAL N{k}_{vi}_{comp}_{j} = {cexpr};')
                # combination: loop over child J's
                chs = [(c, ('a' if V['v'][n] == '1' else 'b')) for n, c in enumerate(se_children)] + \
                      [(c, None) for c in oth_children]
                comps_present = sorted(set(c for c, _ in V['names']))
                js = sorted(set(j for _, j in V['names']))
                loops = []
                ind = '    '
                w(ind + '{')
                for n, (c, sel) in enumerate(chs):
                    cf = tinfo_fac(T, c)
                    selname = sel if sel else ('avg' if cf['proj'] == 'avg' else 'o')
                    w(ind + f'  for (int J{n} = 0; J{n} < {JM}; J{n}++) {{ REAL C{n} = out{c}_{selname}[J{n}]; if (C{n} == 0) continue;')
                prod = '*'.join([f'C{n}' for n in range(len(chs))]) or '1'
                Jsum = '+'.join([f'J{n}' for n in range(len(chs))]) or '0'
                for j in js:
                    if f['proj'] == 'avg':
                        w(ind + f'    if ({Jsum}+{j} < {JM}) out{k}_avg[{Jsum}+{j}] += {prod}*N{k}_{vi}_avg_{j};')
                    elif f['proj'] == 'se':
                        w(ind + f'    if ({Jsum}+{j} < {JM}) {{ out{k}_a[{Jsum}+{j}] += {prod}*N{k}_{vi}_a_{j}; '
                                f'out{k}_b[{Jsum}+{j}] += {prod}*N{k}_{vi}_b_{j}; }}')
                    else:
                        w(ind + f'    if ({Jsum}+{j} < {JM}) out{k}_o[{Jsum}+{j}] += {prod}*N{k}_{vi}_o_{j};')
                for n in range(len(chs)):
                    w(ind + '  }')
                w(ind + '}')
        top = T['facs'][-1]['f']
        topname = f'out{top["idx"]}_' + ('avg' if top['proj'] == 'avg' else 'o')
        w('    if (Dref == 0) Dref = Dtot;  /* the log coefficients sum to zero: ln(Delta/Dref) */')
        w(f'#ifdef TERMDEBUG')
        w(f'    TV[{ti}] = 0; TL[{ti}] = 0; NTV = {ti + 1};')
        w(f'#endif')
        w(f'    for (int J = 0; J <= {J0}; J++) {{')
        w(f'      REAL c = {topname}[J]/UU; int D = {J0} - J;')
        w(f'      if (D == 0) {{ REAL lg = LOG(Dtot/Dref), e = c*lg; lgsum += ({T["sign"]})*e; lgchk += ({T["sign"]})*c; '
          f'asum += FABS(c)*(FABS(lg) + 2);')
        w(f'#ifdef TERMDEBUG')
        w(f'        TL[{ti}] += ({T["sign"]})*e;')
        w(f'#endif')
        w('      }')
        w(f'      else {{ REAL g = 1; for (int n = 2; n < D; n++) g *= n; REAL e = c*g/POWI(Dtot, D); val += ({T["sign"]})*e; asum += FABS(e);')
        w(f'#ifdef TERMDEBUG')
        w(f'        TV[{ti}] += ({T["sign"]})*e;')
        w(f'#endif')
        w('      }')
        w('    }')
        w(f'    for (int J = {J0 + 1}; J < {2 * nph + 2}; J++) if ({topname}[J] != 0) BADJ = 1;')
        w('  }')
    def meas_of(ci, n):  # x^(n-1)/(n-1)!
        if n == 2:
            return f'x[{ci}]'
        if n == 3:
            return f'x[{ci}]*x[{ci}]/((REAL)2)'
        return '*'.join([f'x[{ci}]'] * (n - 1)) + f'/((REAL){math.factorial(n - 1)})'
    meas = '*'.join(meas_of(ci, c['power']) for ci, c in enumerate(cls) if c['power'] > 1) or '1'
    pref = f'(({gsign})*((REAL){mult}))' + ''.join(['*(-1/z)'] * ntree)
    w('  LGCHK = lgchk;')
    w(f'  NOISE = (double)FABS({pref}*({meas})*asum);')
    w(f'  return {pref}*({meas})*(val - lgsum);')
    w('}')
    return '\n'.join(C), dict(name=dname, word=d.word(), mult=mult, ncls=ncls, dim=ncls - 1, Ntot=Ntot,
                              nterms=len(terms), nexpr=len(exprs))


_TINFO = {}


def tinfo_fac(T, idx):
    for F in T['facs']:
        if F['f']['idx'] == idx:
            return F['f']
    raise KeyError(idx)


def name_of(word):
    """the catalog name: photons lettered A, B, D, E, .. (C = Coulomb vertex) in the order of
    their first vertex; the alphabetically first of the word and its mirror image (as sinc.c)"""
    P = 'ABDEFGHI'
    out = []
    for w in (word, word[::-1]):
        mp = {}
        s_ = ''
        for c in w:
            if c.islower():
                mp.setdefault(c, P[len(mp)])
                c = mp[c]
            s_ += c
        out.append(s_)
    return min(out)


def main():
    args = sys.argv[1:]
    sel, outname = None, None
    if '--diag' in args:
        i = args.index('--diag')
        sel = args[i + 1].split(',')
        del args[i:i + 2]
    if '--out' in args:
        i = args.index('--out')
        outname = args[i + 1]
        del args[i:i + 2]
    nph = int(args[0])
    global FORM
    if len(args) > 1:
        FORM = args[1]
    workdir = os.path.abspath(f'form{nph}')
    os.makedirs(workdir, exist_ok=True)
    groups = diagrams(nph)
    todo = list(enumerate(groups))
    if sel is not None:
        todo = []
        for w in sel:
            hit = [(n, g) for n, g in enumerate(groups) if w in (g[0].word(), name_of(g[0].word()))]
            if len(hit) != 1:
                sys.exit(f'gen.py: no unique diagram {w} at nph={nph}')
            todo.append(hit[0])
        if outname is None:
            outname = f'integrands{nph}_' + '_'.join(name_of(g[0].word()) for _, g in todo) + '.h'
    H = ['/* generated by gen.py -- do not edit.  REAL, FN, LOG, FABS, POWI, P2.., BADJ, LGCHK, NOISE from the includer. */']
    meta = []
    for n, (d, mult) in todo:
        dname = f'D{nph}_{n}'
        code, info = gen_diagram(d, mult, nph, workdir, dname)
        H.append(code)
        info['n'] = n
        meta.append(info)
        print(f"{dname:7s} {info['word']:8s} x{mult} dim={info['dim']} Ntot={info['Ntot']} "
              f"terms={info['nterms']} exprs={info['nexpr']}", flush=True)
    H.append(f'static REAL (*const FN(DIAG{nph})[])(const REAL *, REAL) = {{' + ', '.join('FN(' + m['name'] + ')' for m in meta) + '};')
    H.append(f'#ifndef META{nph}')
    H.append(f'#define META{nph}')
    H.append(f'static const int NDIAG{nph} = {len(meta)};')
    H.append(f'static const int DIM{nph}[] = {{' + ', '.join(str(m['dim']) for m in meta) + '};')
    H.append(f'static const char *WORD{nph}[] = {{' + ', '.join('"' + m['word'] + '"' for m in meta) + '};')
    if sel is not None:
        H.append(f'#define HAVE_INDEX{nph}')
        H.append(f'static const int INDEX{nph}[] = {{' + ', '.join(str(m['n']) for m in meta) + '};')
        H.append(f'static const int MULT{nph}[] = {{' + ', '.join(str(m['mult']) for m in meta) + '};')
    H.append('#endif')
    with open(outname or f'integrands{nph}.h', 'w') as fh:
        fh.write('\n'.join(H) + '\n')
    for line in NEGLOG:
        print('# note:', line)


if __name__ == '__main__':
    main()
