#!/usr/bin/env python3
"""gen.py -- Schwinger-parametric integrands of tau(z) for the 18 Euler-Heisenberg diagrams of b50(EH) (diagrams.py),
as C code; the Dirac traces by FORM.  gBoundB50EH2, session 01, 29 Nov 2026.

Built from VolkovC50/B50/gen.py (37bfaa1; copy in gen/B50/): its conventions, its FORM runner, its polynomial and C
writers (run_form, to_c, cpoly, perfect_matchings) and its contraction basis for two loops.  New: a closed electron
loop (two traces), no Volkov forest (one factor per diagram, no subtraction), the magnetic vertex M on the loop with
the q-derivative, and the projector of gBoundB60's hard series (gen/d4/gen.py, --vertex M, d69eb21):
    <X> = Tr[(1 + pslash) [gP(muM), gP(nuM)] X]/96,   gP(i) = gamma^i - p^i pslash.
Headers have B60Volkov's format (gen/B60/sinc3.c, sincvec3.cc): f(const REAL *x, const REAL *kin), kin[0] = z, and
the tables NDIAG, NPH, NCOUL, DIM, MULT, WORD; MULT = 2 for a Furry representative (the driver doubles it).

Conventions (as B50): m = 1, p = (1, 0), Q = (0, Q), z = Q^2 (Q.Q = -z in FORM), photons in Feynman gauge, Coulomb
vertices gamma^0 = pslash, electron propagators S = (Pslash + 1)/(P^2 - 1), each loop Int d^4l/(i pi^2).  Lines with
loop momentum get positive denominators D = m^2 - P^2 (S = -(Pslash + 1)/D, 1/k^2 = -1/D) and Schwinger parameters
x_i; x[0] = 1 (photon a, Cheng-Wu), the scale lambda is integrated analytically.  For loop momenta (l, k) and line
momenta P_i = c_i.(l, k) + r_i, r_i = rho_ip p + rho_iQ Q + rho_iq q:
    A_ab = sum_i x_i c_ia c_ib,  beta_v,a = sum_i x_i c_ia rho_iv,  U = det A,
    shift (l, k) -> (l, k) - A^-1 B:  ib_a = (A^-1 beta_p)_a, ic_a = (A^-1 beta_Q)_a, iq_a = (A^-1 beta_q)_a,
    Delta = sum_i x_i (m_i^2 - r_i^2) + B.A^-1.B = (D0 + z D1)/U + 2 dQ Q.q + (p.q terms) + O(q^2),
    <l'_a l'_b> = -g (A^-1)_ab/(2 lambda),  A^-1 = [[ewb + ewg, -ewg], [-ewg, ewa + ewg]],
    ewa = (A_ll - A_lk)/U, ewb = (A_kk - A_lk)/U, ewg = A_lk/U  (B50's basis; A_lk >= 0 by diagrams.py).
With N parametrized lines and J contractions, lambda gives Gamma(D_J)/Delta^D_J, D_J = N - 4 - J >= 1 (no Gamma(0)).

The magnetic vertex gamma^muM sits on the loop; the derivative d/dq_nuM at q = 0 acts on every line that carries q:
  - numerators: the q-linear part, qslash -> gamma^nuM (FORM: the symbol eq marks it);  -> W1_J
  - Delta: -Gamma(D+1)/Delta^(D+1) 2 dQ Q^nuM;  tree lines (p +- (Q + al q), no parameter):
    d(-1/D_t) = (-1/z) 2 rho_tQ rho_tq Q^nuM/z.  Both multiply the q = 0 numerator times Q^nuM;  -> W0_J
  (p^nuM terms vanish in the projector.)  So, with T = sum_t 2 rho_tQ rho_tq / z,
    F_d = (-1)^N (-1/z)^nt U^-2 sum_J { W1_J Gamma(D_J)/Delta^D_J + W0_J [T Gamma(D_J)/Delta^D_J - 2 dQ Gamma(D_J+1)/Delta^(D_J+1)] },
  W_J = the projected traces <..> above with J contractions, F_d in units of (alpha/4 pi)^2 (B50's tau units).
  The Coulomb potentials are not differentiated: at al = 1/2 they are even in q; at other al their derivative
  multiplies the amplitude with the magnetic vertex at zero momentum, which vanishes after the sum over the six
  loop orders (Ward identity), as does the change of al itself (gen/README.md).
Normalization (gen/README.md, derivation in notes): tau_d = -F_d/2 is the plan's tau (Section 00 of gBoundB50EH2.pdf),
in units where tau(0) = K0 = b40(EH) = (16 - 19 pi^2)/108.  The generated functions return tau_d (TAUNORM = -1/2).

usage: gen.py [--al A] [--routing a|b] [--all | --sum | --mirror | --diag W1,W2,..] [--out FILE] [--form CMD]
  --al: share of q through the line's Coulomb vertex (default 1/2);  --routing b: kb = k (a test)
  --all: all 18 diagrams with MULT = 1 (tests);  default: the 9 Furry representatives, MULT = 2
  --sum: one function per line position, the sum of its three representatives at the same x (al = 1/2:
         the loop's divergence cancels point by point; but see gen/README.md: this route is wrong)
  --mirror: the 5 representatives under Furry and mirror (Diagram.mirror: the line read backwards),
         a mirror pair's function times 2, MULT = 2: tau = the sum of the 5 S values
  --diag: names (CAB.MCAB) or words (Cab|MCab), in this order, MULT 1 each
  --out: default integrands.h (all/diag: integrands_all.h, integrands_<names>.h)
"""
import itertools
import json
import math
import os
import re
import subprocess
import sys
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from diagrams import Diagram, diagrams  # noqa: E402

FORM = os.environ.get('FORM', os.path.expanduser('~/ac/form/bin/form'))
TAUNORM = Fraction(-1, 2)
GPM, GPN = '(g_(1,muM)-p(muM)*g_(1,p))', '(g_(1,nuM)-p(nuM)*g_(1,p))'   # as gen/d4/gen.py
MPROJ = f'({GPM}*{GPN}-{GPN}*{GPM})'
NEGLOG = []


def fs(c):
    """Fraction -> FORM/C rational string"""
    c = Fraction(c)
    return f'{c.numerator}' if c.denominator == 1 else f'{c.numerator}/{c.denominator}'


# ------------------------------------------------------------------ the algebra of one diagram (sympy)
def algebra(d):
    par = d.par_lines()
    n = len(par)
    X = sp.symbols(f'x0:{n}')
    R = lambda c: sp.Rational(c.numerator, c.denominator)
    c = [(R(ln['mom']['l']), R(ln['mom']['k'])) for ln in par]
    rho = [{v: R(ln['mom'][v]) for v in 'pQq'} for ln in par]
    A = sp.zeros(2, 2)
    for i in range(n):
        for a in range(2):
            for b in range(2):
                A[a, b] += X[i] * c[i][a] * c[i][b]
    A = A.applyfunc(sp.expand)
    beta = {v: [sp.expand(sum(X[i] * c[i][a] * rho[i][v] for i in range(n))) for a in range(2)] for v in 'pQq'}
    U = sp.expand(A.det())
    adj = A.adjugate().applyfunc(sp.expand)
    S = {v: [sp.expand(sum(adj[a, b] * beta[v][b] for b in range(2))) for a in range(2)] for v in 'pQq'}
    quad = lambda u, w: sp.expand(sum(u[a] * adj[a, b] * w[b] for a in range(2) for b in range(2)))
    m2 = [1 if ln['kind'] == 'e' else 0 for ln in par]
    D0 = sp.expand(U * sum(X[i] * (m2[i] - rho[i]['p'] ** 2) for i in range(n)) + quad(beta['p'], beta['p']))
    D1 = sp.expand(U * sum(X[i] * rho[i]['Q'] ** 2 for i in range(n)) - quad(beta['Q'], beta['Q']))
    DQ = sp.expand(-U * sum(X[i] * rho[i]['q'] * rho[i]['Q'] for i in range(n)) + quad(beta['q'], beta['Q']))
    E = {'a': sp.expand(A[0, 0] - A[0, 1]), 'b': sp.expand(A[1, 1] - A[0, 1]), 'g': A[0, 1]}
    out = dict(n=n, X=X, U=U, S=S, D0=D0, D1=D1, DQ=DQ, E=E)
    neg = [nm for nm, p in [('U', U), ('D0', D0), ('D1', D1)] + [(f'E{e}', p) for e, p in E.items()]
           if p != 0 and any(co < 0 for co in sp.Poly(p, *X).coeffs())]
    if neg:
        NEGLOG.append(f'{d.name()}: negative coefficients in {neg}')
    return out


def cpoly(expr, gens):
    """expanded polynomial in x's with rational coefficients -> C (B50's cpoly, rationals added)"""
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
        co = sp.Rational(co)
        s = '*'.join(fac)
        a = abs(co)
        if a != 1 or not fac:
            cs = f'((REAL){a.p})' if a.q == 1 else f'(((REAL){a.p})/((REAL){a.q}))'
            s = cs + ('*' + s if s else '')
        out.append(('-' if co < 0 else '+') + s)
    s = ''.join(out)
    return '(' + (s[1:] if s[0] == '+' else s) + ')'


# ------------------------------------------------------------------ FORM strings
def contraction(ci, cj):
    """sum_ab ci_a cj_b (A^-1)_ab in the basis ewa, ewb, ewg"""
    (l1, k1), (l2, k2) = ci, cj
    co = {'ewb': l1 * l2, 'ewa': k1 * k2, 'ewg': (l1 - k1) * (l2 - k2)}
    s = ''.join(f'{fs(c) if c < 0 else "+" + fs(c)}*{e}' for e, c in co.items() if c)
    return f'({s})' if s else None


def lincomb(terms):
    """[(coefficient Fraction, symbol or '')] -> FORM string, or None if zero"""
    s = ''
    for co, sym in terms:
        if co == 0:
            continue
        cs = fs(co)
        if sym:
            s += ('+' if co > 0 else '') + (f'{cs}*{sym}' if abs(co) != 1 else ('-' if co < 0 else '') + sym)
        else:
            s += ('+' if co > 0 else '') + cs
    if not s:
        return None
    return s[1:] if s.startswith('+') else s


def numerator(ln, t, with_q):
    """(Pslash + 1) of an electron line after the shift, without its loop-momentum part (t: the trace)"""
    m = ln['mom']
    cl, ck = m['l'], m['k']
    parts = []
    for v, s in (('p', 'ib'), ('Q', 'ic'), ('q', 'iq')):
        if v == 'q' and not with_q:
            continue
        co = lincomb([(m[v], ''), (-cl, f'{s}0'), (-ck, f'{s}1')])
        if co is None:
            continue
        g = 'nuM' if v == 'q' else v
        parts.append(('eq*' if v == 'q' else '') + f'({co})*g_({t},{g})')
    parts.append(f'gi_({t})')
    return '(' + '+'.join(parts) + ')'


def vertex(v, t):
    return {'M': f'g_({t},muM)', 'C': f'g_({t},p)', 'a': f'g_({t},nu0)', 'b': f'g_({t},nu1)'}[v]


def form_exprs(d):
    """{(J, w): FORM string}, w = 1 (numerator derivative) or 0 (q = 0 numerator times Q(nuM))"""
    L = {ln['label']: ln for ln in d.lines()}
    # the two chains: items ('v', vertex) or ('n', line label)
    loop = []
    for i in range(4):
        loop += [('v', d.loop[i]), ('n', f'L{i + 1}')]
    line = []
    for m in range(3):
        line.append(('v', d.line[m]))
        if m < 2:
            line.append(('n', f's{m + 1}'))
    items = [(2, it) for it in loop] + [(1, it) for it in line]
    lam = [n for n, (t, it) in enumerate(items) if it[0] == 'n' and not L[it[1]]['tree']]
    cvec = {n: (L[items[n][1][1]]['mom']['l'], L[items[n][1][1]]['mom']['k']) for n in lam}
    out = {}
    for w in (1, 0):
        for r in range(0, len(lam) + 1, 2):
            for sub in itertools.combinations(lam, r):
                for match in perfect_matchings(list(sub)):
                    ws = [contraction(cvec[i], cvec[k]) for i, k in match]
                    if any(x is None for x in ws):
                        continue
                    pidx = {}
                    for nn, (i, k) in enumerate(match):
                        pidx[i] = pidx[k] = nn + 1
                    fac = {1: [], 2: []}
                    for nn, (t, it) in enumerate(items):
                        if it[0] == 'v':
                            fac[t].append(vertex(it[1], t))
                        elif nn in pidx:
                            fac[t].append(f'g_({t},r{pidx[nn]})')
                        else:
                            fac[t].append(numerator(L[it[1]], t, w == 1))
                    coef = '*'.join(['(-1/2)*' + x for x in ws]) or '1'
                    body = '*'.join(fac[2]) + f'*(1/96)*(gi_(1)+g_(1,p))*{MPROJ}*' + '*'.join(fac[1])
                    extra = '' if w == 1 else 'eq*Q(nuM)*'
                    out.setdefault((len(match), w), []).append(f'{extra}{coef}*{body}')
    return {k: '+'.join(v) for k, v in out.items()}


def perfect_matchings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for i in range(1, len(lst)):
        rest = lst[1:i] + lst[i + 1:]
        for m in perfect_matchings(rest):
            yield [(a, lst[i])] + m


# ------------------------------------------------------------------ FORM run (B50's run_form, two traces)
def run_form(exprs, tag, workdir):
    syms = set()
    for _, s in exprs:
        syms.update(re.findall(r'\b(ib\d|ic\d|iq\d|ew[abg])\b', s))
    idx = sorted(set(re.findall(r'\b(r\d+)\b', ' '.join(s for _, s in exprs))))
    prog = ['#-', 'Off statistics;', 'Format 250;', 'Format nospaces;',
            'Symbols z,eq' + ''.join(',' + s for s in sorted(syms)) + ';',
            'Vectors p,Q;', 'Indices muM,nuM,nu0,nu1' + ''.join(',' + i for i in idx) + ';']
    for name, s in exprs:
        prog.append(f'L {name} = {s};')
    prog += ['if (count(eq,1) != 1) discard;', 'id eq = 1;', '.sort',
             'trace4,2;', '.sort', 'trace4,1;', 'contract;', '.sort',
             'id p.p = 1;', 'id Q.Q = -z;', 'id p.Q = 0;', '.sort']
    out = os.path.join(workdir, f'{tag}.out')
    prog.append(f'#remove <{out}>')
    for name, _ in exprs:
        prog.append(f'#write <{out}> "{name}=%E;", {name}')
    prog.append('.end')
    frm = os.path.join(workdir, f'{tag}.frm')
    with open(frm, 'w') as fh:
        fh.write('\n'.join(prog) + '\n')
    r = subprocess.run([FORM, '-q', os.path.basename(frm)], capture_output=True, text=True, cwd=workdir)
    if r.returncode != 0:
        sys.stderr.write(r.stdout[-3000:] + r.stderr[-3000:])
        raise RuntimeError('FORM failed for ' + tag)
    txt = open(out).read().replace('\n', '').replace(' ', '')
    res = {}
    for chunk in txt.split(';'):
        if '=' in chunk:
            k, v = chunk.split('=', 1)
            res[k] = v
    for k, v in res.items():
        assert not re.search(r'[A-Za-z_]\(|\.', v), f'{tag} {k}: unreduced objects in FORM output: {v[:200]}'
    return res


TOK = re.compile(r'[A-Za-z_][A-Za-z_0-9]*|\d+|\^|[-+*/()]')


def to_c(poly):
    """B50's to_c"""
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


# ------------------------------------------------------------------ C code of one diagram
def gen_diagram(d, workdir, mult, factor=1):
    alg = algebra(d)
    n, X = alg['n'], alg['X']
    exprs = form_exprs(d)
    names = {k: f't{k[0]}w{k[1]}' for k in exprs}
    polys = run_form([(names[k], s) for k, s in sorted(exprs.items())], d.cname(), workdir)
    trees = d.tree_lines()
    nt = len(trees)
    T = sum(2 * t['mom']['Q'] * t['mom']['q'] for t in trees)      # times 1/z
    sign = (-1) ** n * (-1) ** nt
    pref = Fraction(sign) * TAUNORM * factor
    Js = sorted(set(J for J, _ in exprs))
    C = []
    w = C.append
    par = d.par_lines()
    w(f'/* {d.name()} ({d.word()}), Furry partner {d.furry().name()}: {n} parameters, dim {n - 1}, '
      f'tree lines {",".join(t["label"] for t in trees) or "none"}, al = {fs(d.al)}, routing {d.routing}'
      + (f'; times {factor} (with its mirror partner {d.mirror().name()})' if factor != 1 else '') + ' */')
    for i, ln in enumerate(par):
        from diagrams import mstr
        w(f'/*   x[{i}]: {ln["label"]} ({"photon" if ln["kind"] == "g" else "electron"}) {mstr(ln["mom"])} */')
    for t in trees:
        from diagrams import mstr
        w(f'/*   tree: {t["label"]} {mstr(t["mom"])} */')
    w(f'static REAL FN(D2_{d.cname()})(const REAL *x, const REAL *kin) {{')
    w('  const REAL z = kin[0];')
    w(f'  REAL U = {cpoly(alg["U"], X)}, iU = 1/U;')
    for v, s in (('p', 'ib'), ('Q', 'ic'), ('q', 'iq')):
        for a in range(2):
            w(f'  REAL {s}{a} = {cpoly(alg["S"][v][a], X)}*iU;')
    for e, p in alg['E'].items():
        w(f'  REAL ew{e} = {cpoly(p, X)}*iU;')
    w(f'  REAL Dl = ({cpoly(alg["D0"], X)}+z*{cpoly(alg["D1"], X)})*iU, iD = 1/Dl;')
    w(f'  REAL dQ = {cpoly(alg["DQ"], X)}*iU;')
    w(f'  REAL T = ((REAL){T.numerator})/((REAL){T.denominator})/z;' if T else '  REAL T = 0;')
    w('  REAL val = 0, asum = 0;')
    w('  (void)ib0; (void)ib1; (void)ic0; (void)ic1; (void)iq0; (void)iq1; (void)ewa; (void)ewb; (void)ewg; (void)T;')
    for J in Js:
        D = n - 4 - J
        assert D >= 1, (d.name(), J, D)
        w1 = to_c(polys.get(names.get((J, 1)), '0')) if (J, 1) in exprs else '((REAL)0)'
        w0 = to_c(polys.get(names.get((J, 0)), '0')) if (J, 0) in exprs else '((REAL)0)'
        w(f'  {{ /* J = {J}: Dexp = {D} */')
        w(f'    REAL w1 = {w1};')
        w(f'    REAL w0 = {w0};')
        w(f'    REAL g = ((REAL){math.factorial(D - 1)})*POWI(iD, {D}), g1 = ((REAL){math.factorial(D)})*POWI(iD, {D + 1});')
        w('    REAL e1 = w1*g, e2 = w0*T*g, e3 = -2*w0*dQ*g1;')
        w('    val += e1 + e2 + e3; asum += FABS(e1) + FABS(e2) + FABS(e3);')
        w('  }')
    pc = f'((REAL)({pref.numerator}))/((REAL){pref.denominator})' + ''.join(['/z'] * nt)
    w(f'  NOISE = (double)FABS(({pc})*asum*iU*iU);')
    w(f'  return ({pc})*val*iU*iU;')
    w('}')
    info = dict(name=d.name(), word=d.word(), cname=d.cname(), mult=mult, factor=factor, dim=n - 1, n=n,
                labels=[ln['label'] for ln in par], furry=d.furry().name(), furry_perm=d.furry_perm(),
                al=fs(d.al), routing=d.routing, nterms={names[k]: polys[names[k]].count('+') + polys[names[k]].count('-') + 1
                                                         for k in exprs if names[k] in polys})
    return '\n'.join(C), info


def main():
    args = sys.argv[1:]
    opt = {}
    for key in ('--al', '--routing', '--diag', '--out', '--form'):
        if key in args:
            i = args.index(key)
            opt[key] = args[i + 1]
            del args[i:i + 2]
    allmode = '--all' in args
    summode = '--sum' in args
    mirrormode = '--mirror' in args
    al = Fraction(opt.get('--al', '1/2'))
    routing = opt.get('--routing', 'a')
    global FORM
    FORM = opt.get('--form', FORM)
    if '--diag' in opt:
        todo = []
        for wd in opt['--diag'].split(','):
            hit = [d for d in diagrams(al, routing) if wd in (d.name(), d.word(), d.cname())]
            if len(hit) != 1:
                sys.exit(f'gen.py: no diagram {wd}')
            todo.append((hit[0], 1))
        outname = opt.get('--out', 'integrands_' + '_'.join(d.cname() for d, _ in todo) + '.h')
    elif allmode:
        todo = [(d, 1) for d in diagrams(al, routing)]
        outname = opt.get('--out', 'integrands_all.h')
    elif summode:
        todo = [(d, 0) for d in diagrams(al, routing, reps=True)]
        outname = opt.get('--out', 'integrands_sum.h')
    elif mirrormode:
        todo = [(d, 2) for d in diagrams(al, routing, reps=True) if d.is_mirror_rep()]
        outname = opt.get('--out', 'integrands_mirror.h')
    else:
        todo = [(d, 2) for d in diagrams(al, routing, reps=True)]
        outname = opt.get('--out', 'integrands.h')
    here = os.path.dirname(os.path.abspath(__file__))
    workdir = os.path.join(here, 'form')
    os.makedirs(workdir, exist_ok=True)
    H = [f'/* generated by gBoundB50EH2/gen/gen.py ({" ".join(sys.argv[1:])}) -- do not edit.  tau_d in the units where '
         f'tau(0) = b40(EH).  REAL, FN, FABS, POWI, P2.., NOISE from the includer. */']
    meta = []
    for d, mult in todo:
        factor = (1 if d.mirror().name() == d.name() else 2) if mirrormode else 1
        code, info = gen_diagram(d, workdir, mult, factor)
        H.append(code)
        meta.append(info)
        print(f"{info['name']:10s} {info['word']:9s} x{mult} dim={info['dim']} terms={info['nterms']}", flush=True)
    if summode:
        # one function per line word: the three Furry representatives at the same x (MULT = 2 doubles them); the
        # loop's logarithmic UV divergence cancels point by point in this sum (tests/check_integrands.c, part 5)
        sums = []
        for lw in dict.fromkeys(m['word'].split('|')[0] for m in meta):
            ms = [m for m in meta if m['word'].startswith(lw + '|')]
            assert len(set(m['dim'] for m in ms)) == 1
            H.append(f'/* {lw.upper()}: the sum of ' + ', '.join(m['name'] for m in ms) + ' at the same x */')
            H.append(f'static REAL FN(D2_{lw}_SUM)(const REAL *x, const REAL *kin) {{')
            H.append('  REAL s = 0, nz = 0;')
            for m in ms:
                H.append(f"  s += FN(D2_{m['cname']})(x, kin); nz += NOISE;")
            H.append('  NOISE = (double)FABS(nz);')
            H.append('  return s;')
            H.append('}')
            sums.append(dict(name=lw.upper() + '.SUM', word=lw + '|SUM', cname=lw + '_SUM', mult=2, dim=ms[0]['dim'],
                             n=ms[0]['n'], labels=ms[0]['labels'], furry='', furry_perm=list(range(ms[0]['n']))))
        meta = sums
    H.append('static REAL (*const FN(DIAG)[])(const REAL *, const REAL *) = {' +
             ', '.join(f"FN(D2_{m['cname']})" for m in meta) + '};')
    H.append('#ifndef META')
    H.append('#define META')
    H.append(f'static const int NDIAG = {len(meta)}, NPH = 2, NCOUL = 2;')
    H.append('static const int DIM[] = {' + ', '.join(str(m['dim']) for m in meta) + '};')
    H.append('static const int MULT[] = {' + ', '.join(str(m['mult']) for m in meta) + '};')
    H.append('static const char *WORD[] = {' + ', '.join('"' + m['word'] + '"' for m in meta) + '};')
    H.append('#endif')
    # tests (tests/check_integrands.c): the Furry partner's index in this header (-1: absent) and the map of the
    # parameters, x'[FPERM[d][i]] = x[i]
    names = [m['name'] for m in meta]
    H.append('#if defined(TESTMETA) && !defined(TESTMETA_DONE)')
    H.append('#define TESTMETA_DONE')
    H.append('static const int FURRY[] = {' + ', '.join(str(names.index(m['furry']) if m['furry'] in names else -1)
                                                      for m in meta) + '};')
    H.append('static const int FPERM[][8] = {' + ', '.join('{' + ', '.join(map(str, m['furry_perm'])) + '}'
                                                         for m in meta) + '};')
    H.append('static const char *LABELS[][8] = {' + ', '.join('{' + ', '.join(f'"{x}"' for x in m['labels']) + '}'
                                                              for m in meta) + '};')
    H.append('#endif')
    with open(outname, 'w') as fh:
        fh.write('\n'.join(H) + '\n')
    with open(re.sub(r'\.h$', '', outname) + '.json', 'w') as fh:
        json.dump(meta, fh, indent=1)
    for line in NEGLOG:
        print('# note:', line)
    print(f'wrote {outname}')


if __name__ == '__main__':
    main()
