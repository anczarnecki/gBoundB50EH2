#!/usr/bin/env python3
"""Volkov-subtracted Schwinger-parametric integrands of the forward amplitude with nC static
Coulomb vertices, any number of radiative photons, as C code.  The Dirac traces are taken by
FORM.  nC = 2 is B50's electron factor; nC = 3 is the hard three-Coulomb amplitude of A60 (one
loop) and of b_F + b_H of B60 (two loops).

Copied from VolkovC50/B50/gen.py (read-only there) on 2026-11-22 and extended to nC = 3.  For
nC = 2 the integrands are B50's with z -> z1, q -> q1, except that the mirror factor is no
longer inside the function: the driver adds it (table MULT).

Conventions (as B50): m = 1, p = (1,0).  Each photon is a loop
(alpha/4pi) Int d^4k/(i pi^2) gamma^nu ... gamma_nu / k^2, so a diagram is in units of
(alpha/4pi)^nph (tau units; a = tau/4^nph in units of (alpha/pi)^nph).  Electron propagators
S = (pslash + 1)/(p^2 - 1), Coulomb vertices gamma^0 = pslash, <X> = Tr[(1 + pslash) X]/4.
Segment m of a word (B60/diagrams3.py) carries

    p + sum_{a spans m} k_a + Q_{r(m)},   Q_r = (0, K_r),  Q_0 = Q_nC = 0,   r(m) = kline(m).

Invariants: z1 = K1^2, z2 = K2^2, w = K1.K2 (3-vectors) and z12 = |K1 - K2|^2 = z1 + z2 - 2w,
passed as kin = {z1, z2, z12, w}.  nC = 3: z1 = k1^2, z2 = k2^2, w = k1 k2 c (HARD/a3.c's
K1 = (0,0,k1), K2 = k2 (0, sqrt(1-c^2), c)).  nC = 2: z1 = z = q^2 (the rest unused).
Loop lines are written with positive denominators D = m^2 - P^2, S = -(Pslash + 1)/D,
1/k^2 = -1/D_k, which gives the overall sign (-1)^(electron lines + photons); tree lines
(p + Q_r, no loop momentum) give -1/z_r each.

A term of Volkov's forest formula (diagrams3.py) is a product of nested factors.  Each factor
is a subgraph reduced by its children, with its own loop momenta (its own photons) and its
own Schwinger parameters:
  P    block at the external momenta (p; Q_r inside the Coulomb span), projected with < >;
  U    self-energy at P^2 = m^2 (a + b Pslash) or vertex at zero transfer (a gamma^mu);
  L    reduced block at zero transfer: a + b + c;  LmU on the whole graph: b + c.
Only P factors see the Coulomb momenta.  For a factor with L own loops (matrix A, linear terms
b p + cv1 Q1 + cv2 Q2), the shift l -> l - ib p - ic Q1 - jc Q2 (ib = U A^-1 b / U, ...) leaves

    U Delta_f = D0 + z1 E1 + z2 E2 + z12 E12,     M_rs = cv_r^T adj(A) cv_s,
    E1 = U Qt1 - M11 - M12,  E2 = U Qt2 - M22 - M12,  E12 = M12,

(Qt_r = sum of the parameters of the lines with Q_r; nC = 2: E1 = B50's D1).  These are the
2-forest sums of the three Coulomb momenta K1, K2 - K1, -K2, so every coefficient is positive.
The factors are combined under one overall scale lambda: Delta = sum Delta_f,
U = prod U_f, and lambda gives Gamma(Dexp)/Delta^Dexp with Dexp = sum(powers) - 2 nph - J,
J = number of Gaussian contractions.  Dexp = 0 parts are summed over the terms as
-c ln Delta (their coefficients cancel point by point).

Output: one function per diagram, FN(D<nph>_<word>)(const REAL *x, const REAL *kin),
x[] = class parameters (x[0] = 1, Cheng-Wu), and the tables NDIAG, NPH, NCOUL, DIM, MULT, WORD.
MULT = 2: the word represents a mirror pair (diagrams3.diagrams; mirror K1 <-> K2); the pair's
value at (K1, K2) is f(K1, K2) + f(K2, K1) (nC = 2: 2 f).  A word that is not a representative
(a mirror image, for the tests) gets MULT = 1.

Vertex E (gBoundB60 session 21, for C' of 1707.08518 and D4a):  --vertex E writes, for each diagram, the
derivative d/dE at E = 1 of its Volkov-subtracted summand with t = (E, 0) in place of p in every electron line of
every P factor (loop lines, tree lines, the P-slash of reduced self-energies), Coulomb vertices gamma0 and the
projector (1 + gamma0)/4 fixed: dS/dE = -S gamma0 S, the insertion of -gamma0 at zero momentum on every line.
The U, L, LmU factors (zero transfer, on shell) stay at p, unless GEN_ET=1 puts the L and LmU factors at t too.
In parameters: U Delta_f gains (1 - E^2) U X_f (X_f = the factor's electron parameters), so
dDelta_f/dE = -2 (U X_f - D0)/U; a tree line p + Q_r (no parameter) gives 1/(E^2 - 1 - z_r), d ln/dE = 2/z_r;
the numerators are polynomials in E (FORM gives the value and the derivative at E = 1).  The C code carries every
E-dependent quantity with its derivative (dual numbers) and returns the derivative of the summand.

IR subtraction by rescaled copies (session 21):  --copies n1,n2,..:r1,r2,..  replaces each summand f(x; K) by
    f(x; K) - sum_i c_i r_i^(-nh) f(x_soft, x_hard / r_i; sqrt(r_i) K),   sum_i c_i r_i^n = 1 for n in {n1, n2, ..},
x_hard = the classes of lines that carry a Coulomb momentum (nh of them).  In the soft-photon region (x_soft ~ l,
x_hard ~ l^2) the summand is sum_n z^n G_n(x_soft, z x_hard) to the orders that diverge, with powers n in the given
set, so the copies cancel it point by point.  The z integral of the copies is the integral itself, scaled: with
Int dz z^(-3/2) f(r z) = r^(1/2) Int dz z^(-3/2) f(z), the subtracted integral is FCOPY = 1 - sum_i c_i r_i^(1/2)
times the unsubtracted one (in dimensional regularization, where the latter is finite).  Divide by FCOPY.

Vertex M (gBoundB60 session 30, for C'' of 1707.08518 and D4a; nC = 2):  --vertex M writes, for each word, the sum
over the two-letter words of diagrams3.py: the A vertex gamma^muM ('M') on each segment, or in the FW small component
at an end (edge, -gamma^muM/2 next to u-bar or u, no propagator), and the q-derivative -c gamma^nuM ('N') on each
segment with its charge c (q enters at A and leaves through the two Coulomb vertices, q/2 each: c = [A right of the
segment] - #(C right of it)/2; the Coulomb propagators are even in q).  A letter adds a segment to the class of its
line, so all two-letter words of a word share its classes and are summed at the same x.  Projector (d = 4):
<X> = Tr[(1 + pslash) [gP(muM), gP(nuM)] X]/96, gP(i) = gamma^i - p^i pslash, the spatial antisymmetric projection
(t1 - t2 + t3)/(2(d-1)(d-2)) of hard/calc/d4/dreg/gendia.py, whose normalization (relative to the Lamb kernel's
<X> = Tr[(1 + pslash) X]/4) gives C''.  Forests: a self-energy with one letter is a vertex at zero transfer (U); in a
term the factor that holds both letters (the P block, or the L or LmU block whose own lines carry them) is projected
with the M projector, the others as for the plain kernel; an LmU factor with letters is UV convergent (U = 0, so
LmU = L).  Split terms (session 38): when the letters lie in two nested blocks F1 (inner) and F2 (outer), F1 and the
blocks between pass a matrix with the free index L of F1's letter, B^L = c_g gamma^L + c_h gamma^L pslash + (p^L
terms, which the M projector kills), from the traces T1 = Tr[gamma_L B], T2 = Tr[p_L B], T3 = Tr[p_L pslash B],
T4 = Tr[pslash gamma_L B]: c_g = (T1 - T3)/12, c_h = (T4 - T2)/12 (exact after the average over the direction of
Q1, which nothing above F1 sees); the parent's open vertex takes gamma^L or gamma^L pslash (a variant), and F2 is
M-projected.  Kept when F2 carries its letter on its own lines or on a U vertex child (its loop is then UV
convergent, U = 0); dropped and listed when F2's letter is the FW edge alone (IR finite there: the M projector kills
the leading soft term; its loop would need a U for a matrix vertex).  GEN_MDROP=1 drops all split terms (sessions
30, 32).  MULT = 1: both members of each mirror pair are written (the mirror relation is a check).

usage: gen.py nph [--nc NC] [--diag W1,W2,..] [--out FILE] [--form CMD] [--vertex E|M] [--copies N:R]
  --nc:   number of Coulomb vertices (default 3)
  --diag: code words (any valid word: a representative such as aCCbCab or its mirror image
          abCaCCb) or catalog names (ABCACCB: the representative), in this order.
          Default: all representatives.
  --out:  default integrands<nC>_<nph>.h, with --diag integrands<nC>_<nph>_<word1>_...h
  --form: the FORM command (default $FORM, else 'form'); ./form_helios.sh runs FORM on helios.
Factors with three own loops (L = 3) write each contraction sum_{a in S, b in S'} A^-1_ab of
two line spans S, S' as one expanded polynomial (one ew per pair of spans), as B50.
"""
import itertools
import math
import os
import re
import subprocess
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from diagrams3 import Diagram, diagrams  # noqa: E402

FORM = os.environ.get('FORM', 'form')
SPANPAIRS = bool(os.environ.get('GEN_SPANPAIRS'))  # test only: the L = 3 contraction basis also for L = 2
NEGLOG = []  # factors whose polynomials have negative coefficients (reported, not an error)
SHIFT = {1: 'ic', 2: 'jc'}  # names of the Q1, Q2 shifts of the loop momenta
VERTEX = None  # 'E': the energy derivative; 'M': the magnetic vertex (see the docstring)
ET = bool(os.environ.get('GEN_ET'))  # vertex E: L and LmU factors also at t = (E, 0)
# vertex E, partial derivative (session 32, the soft factors of the two-loop IR logs): only the segments listed in
# GEN_ESEG (positions m = 1..N-1 of the word) carry t = (E, 0), in the factors that factor_has_E puts at t.  A class
# of n segments of which k are listed enters Delta with weight k/n (exact for the first derivative at E = 1); a tree
# line adds 2/z_r to the log-derivative of the prefactor only if listed; a reduced self-energy's P-slash is at t if
# a segment inside the self-energy is listed (in a two-loop diagram the soft photon's vertex U inside the loop gives
# that term, session 32).  The p-shift of the loop momenta splits as ibt t + (ib - ibt) p, ibt from the listed
# segments' linear terms with the same weights (the first version put the whole shift at t on the listed lines only:
# right for words with one electron loop line, wrong for CaCa's segments 2, 3 and aCCa's; fixed in session 32).
# Summed over all segments, the partial derivatives give the full one.
ESEG = frozenset(int(a) for a in os.environ['GEN_ESEG'].split(',')) if os.environ.get('GEN_ESEG') else None
# vertex M: [gP(muM), gP(nuM)], gP(i) = gamma^i - p^i pslash
GPM, GPN = '(g_(1,muM)-p(muM)*g_(1,p))', '(g_(1,nuM)-p(nuM)*g_(1,p))'
MPROJ = f'({GPM}*{GPN}-{GPN}*{GPM})'
MSPLIT = []  # vertex M: terms dropped because their letters lie in two factors (reported)
MINLINE = bool(os.environ.get('GEN_MINLINE'))  # vertex M, test: tree blocks under a parent with a letter as matrices
MDROP = bool(os.environ.get('GEN_MDROP'))  # vertex M: drop every split term (the headers of sessions 30 and 32)
MKEEP = []  # vertex M: split terms kept with a matrix block (session 38; reported)
SOFTLOG = []  # one-leg soft counterterms built (session 38; reported)


SOFT = os.environ.get('GEN_SOFT')  # one-leg soft counterterms (session 38, soft_split): '1'; vertex M test: '4'
# both-legs soft counterterm (session 44, bl_split): vertex E at two loops (also inside --vertex EM).  Weights of the
# twin's value V and E derivative D in E (the soft factor sigma_0 has A = -1/2, the valley A_E = 2 L1_W + 4 E1_W),
# and of D in M (A_M = -E1_W): E gets -4 V - 8 D, M +2 D, so 8E + 32M gets -32 V (16 x sigma_A = -2 sigma_0).
BL = bool(os.environ.get('GEN_BL')) and os.environ.get('GEN_BL') != '2'
BLKV, BLKD, BLKM = -4, -8, 2
BLLOG = []  # both-legs soft counterterms built (session 44; reported)
# point-by-point both-legs twin (session 53, GEN_BL=2, bl2_split): vertex E at two loops with GEN_ET=1 (also inside
# --vertex EM).  Each LmU term of the leg-to-leg photon s (top factor LmU of the whole graph, own photon s only, one
# block child B) is replaced by its twin, with the same sign: the LmU factor becomes the soft factor S, at t, with only
# its J = 0 orders (no contraction of s's loop momentum), whose open vertex takes B's structures as variants; B passes
# its matrix instead of its projection: a P block W = w0 + w1 pslash as (n, p) = (Tr[W]/4, Tr[pslash W]/4), an L block
# Lambda^mu = a gamma^mu + b p^mu + c p^mu pslash as (u, n, p) = (a, b, c).  S's open vertex: u -> gamma^mu with LmU's
# projection (3 T2 + 4 T3 - T1)/12; n -> 1 and p -> pslash with < > (= LmU's projection of p^mu X).  B is evaluated at
# the soft loop's shifted energy (1 - ib) E to first order (k = l - ib t): with E_B the energy of B's own lines and
# Psi(E, E_B) the term, the twin's E derivative is Psi_E + (1 - ib) Psi_B - ib Psi_EB (Psi_BB dropped: it carries the
# undifferentiated, log-level S, so it is IR finite).  The twins sum to -(T0 + T2)_approx, the soft-s limit of the
# terms with s inside the top factor, point by point; their integral, with that of the dropped LmU terms, joins the
# add-back (hard/HANDOFF.md Sec. 5d).
BL2 = os.environ.get('GEN_BL') == '2'
# one-loop components of a hard word (session 53, GEN_WPROJ=n|p; the integral of the GEN_BL=2 twins needs them): the
# top factor's projection < > = Tr[(1 + pslash) X]/4 becomes n: Tr[X]/4 or p: Tr[pslash X]/4 (W = w_n + w_p pslash),
# and a top LmU = b + c its n: b = T2/4 or p: c = (4 T3 - T1)/12 (the L block's structures of the twin); so the
# headers of n and p sum to the plain one.  One loop, no vertex or vertex E.
WPROJ = os.environ.get('GEN_WPROJ')
assert WPROJ in (None, 'n', 'p'), WPROJ


def outs_of(f):
    """the output components of factor f"""
    if f.get('abc'):      # both-legs twin (GEN_BL=2): the hard child's structures
        return ['n', 'p'] if f['proj'] == 'avg' else ['u', 'n', 'p']
    if f.get('mat'):
        return ['g', 'h', 'k', 'l'] if f.get('mat4') else ['g', 'h']
    return {'avg': ['avg'], 'se': ['a', 'b'], 'vtx': ['o']}[f['proj']]


def soft_specs(d, cls, seg2cls):
    """one-leg soft valleys of diagram d (session 38): [(s, leg)] for each photon s with exactly one end at an external
    leg whose eikonal run (the segments from the leg inward, joined only by letters) is a whole class of span {s}
    outside the Coulomb span; vertex M: only runs that carry both letters, the one configuration with a log (a class
    split by a self-energy, e.g. CNaCMbba, has none)"""
    out = []
    zl = getattr(d, 'zl', None) or {}
    for s, (i, j) in enumerate(d.ph):
        if (i == 1) == (j == d.N):
            continue
        leg = 'L' if i == 1 else 'R'
        m, step = (d.N - 1, -1) if leg == 'R' else (1, 1)
        run, nlet = [m], 0
        while (m if leg == 'R' else m + 1) in zl:      # the inner end of segment m is a letter: the run goes on
            nlet += 1
            m += step
            run.append(m)
        ci = seg2cls.get(run[0])
        if ci is None or set(cls[ci]['span']) != {s} or cls[ci]['k']:
            continue
        if sorted(cls[ci]['segs']) != sorted(run) or nlet != (2 if zl else 0) or getattr(d, 'edge', None):
            continue
        out.append((s, leg))
    return out


def soft_split(d, facs, s, leg, cls, seg2cls, ph2cls):
    """one-leg soft counterterm (session 38): the top factor F (P or LmU on the whole graph) that owns the soft photon s
    splits into the soft factor S (photon s and the eikonal run next to the leg: its segments and letters) and the hard
    factor H (the rest; s's inner vertex stays gamma^sigma).  E: S carries t and the numerator 1, so only its
    denominator is differentiated (UV finite, the doubled eikonal of the log); H stays at E = 1, with the leg's leading
    numerator (pslash + 1) gamma_sigma appended (leg R; prepended for L) and F's projection.  M: S carries the letters,
    the exact numerator and the M projection, with gamma^sigma at H's point; H is the scalar <p_sigma W^sigma> (open
    vertex -> pslash, as F's L projection).  GEN_SOFT=4 (test): H enters S as a matrix with index nu_s and all four
    structures, the exact soft limit.  Integrals with a photon mass (session 38, hard/calc/d4/softint): E's soft factor
    is 2 (ln(1/lambda) - 1), M's -(ln(1/lambda) - 1) (its four structures: -ln(1/lambda) + (1, 0, 1/2, 1/2) on the
    right leg, + (1, 1, 1/2, 1/2) on the left), so in 8E + 32M the counterterms' integrals cancel exactly, valley by
    valley.  Returns the new factor list (H in F's place, S last), or None if F does not own s."""
    F = facs[-1]
    if s not in F['own_ph'] or F['op'] not in ('P', 'LmU') or any(x[0] == 'edge' for x in F['slots']):
        return None
    if VERTEX == 'M' and not F.get('mproj'):
        return None
    ci_e = seg2cls[d.N - 1 if leg == 'R' else 1]
    sl = list(F['slots'])
    if leg == 'L':
        sl = sl[::-1]
    k = len(sl) - 1                               # the leg vertex; then the run inward: seg (Z seg)*
    assert sl[k] == ('ph', s), (d.word(), F['slots'])
    while True:
        assert sl[k - 1][0] == 'seg' and seg2cls.get(sl[k - 1][1]) == ci_e, (d.word(), F['slots'])
        k -= 1
        if sl[k - 1][0] != 'Z':
            break
        k -= 1
    run, rest = sl[k:], sl[:k]
    if leg == 'L':
        run, rest = run[::-1], rest[::-1]
    nS, nH = len(facs), F['idx']
    H = dict(F, own_ph=[a for a in F['own_ph'] if a != s], segcls=[c for c in F['segcls'] if c != ci_e], noE=True,
             zl=[], mproj=False)
    H['lines'] = [ph2cls[a] for a in H['own_ph']] + H['segcls']
    S = dict(idx=nS, rng=F['rng'], kind='soft', op='S', proj='avg', kin='full', own_ph=[s], segcls=[ci_e],
             lines=[ph2cls[s], ci_e], children=[nH], ext=None, zl=[d.lab[x[1]] for x in run if x[0] == 'Z'],
             mproj=False)
    if VERTEX == 'E':
        H['slots'] = rest + [('app', s, 'R')] if leg == 'R' else [('app', s, 'L')] + rest
        S['slots'] = [('child', nH, ('H',))] + run if leg == 'R' else run + [('child', nH, ('H',))]
        S['const'] = True
    else:
        assert len(S['zl']) == 2 and not any(x[0] == 'Z' for x in rest), (d.word(), F['slots'])
        S['slots'] = [('child', nH, ('open',))] + run if leg == 'R' else run + [('child', nH, ('open',))]
        S['matidx'], S['mproj'] = f'nu{s}', True
        if SOFT == '4':   # test: H as a matrix with all four structures, the exact soft limit point by point
            H['slots'] = rest
            H['mat'], H['mat4'] = f'nu{s}', True
            S['matchild'], S['matcomp'] = nH, 'ghkl'
        else:             # H the scalar <p_sigma W^sigma> = <W^sigma (pslash + 1) gamma_sigma>/2, S with gamma^sigma
            # at H's point: the four structures share the leading soft term, so the difference is integrable
            H['slots'] = rest + [('app', s, 'R')] if leg == 'R' else [('app', s, 'L')] + rest
            H['proj'], H['apphalf'] = 'avg', True
            S['openg'] = True
    kids = [dict(c, noE=True) for c in facs[:-1]]      # the hard factor's children: at E = 1 too
    return kids + [H, S]


def bl_split(d, facs, s):
    """both-legs soft counterterm (session 44; derivation: hard/calc/d4/addback, report Sec. 44).  For the photon s that
    runs from leg to leg, the forest terms whose top factor is LmU of the whole graph with s as its only own photon
    (child: the block B of everything inside s) sum to -LmU x W~, W~ the forest-subtracted hard word.  In the soft
    valley of s the integrand keeps, point by point in the hard parameters, A_E = 2 w~ + 4 dw~ and A_M = -dw~ (dw~ the
    E derivative of W~): the soft factors of the hard word's matrix (d/dE <Gamma_t(1)> - K_E, d/dE U_t) and of all four
    structures of its momentum derivative share their log coefficients (addback/onshell2.frm: 4, 4; 8, 8, 8, 8 for E,
    -2 for M), so 8E + 32M keeps 16 w~.  The twin replaces the top factor by the soft factor sigma_0: photon s and the
    eikonal class, numerator 1, at E = 1 (UV finite, A = -1/2; with a photon mass its integral is -ln(1/lambda) + O(lambda));
    the hard factors keep their E.  Returns the new factor list, or None."""
    F = facs[-1]
    if F['op'] != 'LmU' or F['own_ph'] != [s] or F['zl'] or len(F['children']) != 1:
        return None
    S = dict(F, kind='soft', op='S', proj='avg', kin='full', const=True, noE=True, zl=[], mproj=False)
    return [dict(c) for c in facs[:-1]] + [S]


def bl2_split(d, facs, s):
    """point-by-point both-legs twin (session 53, GEN_BL=2; see the comment at BL2): for a term whose top factor F is LmU
    of the whole graph with s as its only own photon and one block child B, the twin's factors: B and its children
    unchanged except that B passes its structures ('abc'), and F as the soft factor ('twin': J = 0 only, the open
    vertex takes B's structures, B shifted to the energy (1 - ib) E).  Returns the new factor list, or None."""
    F = facs[-1]
    if F['op'] != 'LmU' or F['own_ph'] != [s] or F['zl'] or len(F['children']) != 1:
        return None
    kids = [dict(c) for c in facs[:-1]]
    ci = F['children'][0]
    B = kids[ci]
    assert B['idx'] == ci and B['kind'] == 'block' and B['op'] in ('P', 'L'), (d.word(), B['op'], B['kind'])
    assert ('child', ci, ('open',)) in F['slots'], (d.word(), F['slots'])
    B['abc'] = True
    S = dict(F, twin=True, matchild=ci, matcomp='np' if B['op'] == 'P' else 'unp')
    return kids + [S]


def factor_has_E(f):
    """does the factor's chain carry t = (E, 0) (vertex E)?"""
    return VERTEX == 'E' and not f.get('noE') and (f['kin'] == 'full' or (ET and f['op'] in ('L', 'LmU')))


# ------------------------------------------------------------------ diagrams from words
def diagram_of_word(word):
    """the Diagram of a code word (positions 1..N, 'C' = Coulomb vertex, letters = photons)"""
    N = len(word)
    cs = [i + 1 for i, ch in enumerate(word) if ch == 'C']
    ends = {}
    for i, ch in enumerate(word):
        if ch != 'C':
            ends.setdefault(ch, []).append(i + 1)
    assert all(len(v) == 2 for v in ends.values()), word
    d = Diagram(N, cs, [tuple(v) for v in ends.values()])
    assert d.irreducible(), word
    return d


# ------------------------------------------------------------------ factor trees
def classes_of(d):
    cls = d.classes()
    seg2cls, ph2cls = {}, {}
    for ci, c in enumerate(cls):
        c.setdefault('segs', [])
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
                if e[0] in ('C', 'M', 'N'):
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
                    role = ('se', m - 1, (c['i'], c['j']))   # segment to its left (same class on the right); its range
                    assert m - 1 >= E['i'] and c['j'] < E['j']
                    assert seg2cls.get(m - 1) == seg2cls.get(c['j']), 'SE between different classes'
                elif cf['kind'] == 'vtx':
                    ext = c['ext']
                    if ext[0] == 'C':
                        role = ('C',)
                    elif ext[0] in ('M', 'N'):
                        role = ('Z', ext[1])            # vertex M: the letter's vertex at zero transfer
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
                elif lab in ('M', 'N'):
                    slots.append(('Z', m))
                else:
                    assert lab in own_ph, (d.word(), E, lab)
                    slots.append(('ph', lab))
            if m == E['j']:
                break
            slots.append(('seg', m))
            m += 1
        edge = getattr(d, 'edge', None)
        if edge and (E['i'], E['j']) == (1, d.N):     # vertex M: the FW edge sits outside the whole chain
            if edge == 'L':
                slots.insert(0, ('edge',))
            else:
                slots.append(('edge',))
        # vertex M: the letters this factor's chain carries (own, from vertex children, the edge)
        zl = [d.lab[s[1]] for s in slots if s[0] == 'Z'] + ['M' for s in slots if s[0] == 'edge'] + \
             [d.lab[s[2][1]] for s in slots if s[0] == 'child' and s[2][0] == 'Z']
        # lines of the factor
        segs = [s[1] for s in slots if s[0] == 'seg']
        segcls = sorted(set(seg2cls[m] for m in segs if m in seg2cls))
        for ci in segcls:
            assert all(mm in segs for mm in cls[ci]['segs']), 'class split between factors'
        lines = [ph2cls[a] for a in own_ph] + segcls
        f = dict(idx=len(facs), rng=(E['i'], E['j']), kind=E['kind'], op=op, proj=proj, kin=kin,
                 own_ph=own_ph, slots=slots, lines=lines, segcls=segcls,
                 children=[index[id(c)] for c in ch], ext=E.get('ext'), zl=zl, mproj=False)
        index[id(E)] = len(facs)
        facs.append(f)
    return facs


# ------------------------------------------------------------------ per-factor kinematics
def span_f(d, f, m):
    """own photons of factor f spanning segment m"""
    return [a for a in f['own_ph'] if d.ph[a][0] <= m < d.ph[a][1]]


def kq_f(d, f, m):
    """the Coulomb momentum Q_r of segment m inside factor f (0: none; zero transfer: none)"""
    return d.kline(m) if f['kin'] == 'full' else 0


def seg_info(d, f, cls):
    """[(class, own-photon indices spanning it, r of Q_r)] for the segment classes of factor f"""
    own = f['own_ph']
    out = []
    for ci in f['segcls']:
        m0 = cls[ci]['segs'][0]
        out.append((ci, tuple(own.index(a) for a in span_f(d, f, m0)), kq_f(d, f, m0)))
    return out


def factor_algebra(d, f, cls, ph2cls):
    """Linear algebra of factor f as expanded polynomials in its parameters (sympy), so that the
    C code evaluates them without cancellations:
      U = det A,  IB[a] = U (A^-1 b)_a,  IC[r][a] = U (A^-1 cv_r)_a,
      U Delta = D0 + z1 E1 + z2 E2 + z12 E12,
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
    gens = sorted(X.values(), key=lambda s_: int(s_.name[1:]))
    KS = sorted(set(k for _, _, k in si if k))          # Coulomb momenta in the factor
    Qt = {r: sum((X[ci] for ci, _, k in si if k == r), sp.Integer(0)) for r in (1, 2)}
    if L == 0:
        # lines without own loop momentum (P on a zero-loop block): 1/(m^2 - (p+Q_r)^2) = 1/z_r
        assert f['kin'] == 'full' and all(k for _, _, k in si)
        return dict(L=0, U=sp.Integer(1), IB=[], IC={}, D0=sp.Integer(0), E1=Qt[1], E2=Qt[2],
                    E12=sp.Integer(0), KS=KS, E={}, Ainv={}, gens=gens, neg=[])
    A = sp.Matrix(L, L, lambda a, b: (X[ph2cls[own[a]]] if a == b else 0) +
                  sum((X[ci] for ci, s, _ in si if a in s and b in s), sp.Integer(0)))
    bv = [sum((X[ci] for ci, s, _ in si if a in s), sp.Integer(0)) for a in range(L)]
    cv = {r: [sum((X[ci] for ci, s, k in si if a in s and k == r), sp.Integer(0)) for a in range(L)]
          for r in KS}
    U = sp.expand(A.det())
    adj = A.adjugate()
    IB = [sp.expand(sum(adj[a, b] * bv[b] for b in range(L))) for a in range(L)]
    IC = {r: [sp.expand(sum(adj[a, b] * cv[r][b] for b in range(L))) for a in range(L)] for r in KS}
    D0 = sp.expand(sum(bv[a] * IB[a] for a in range(L)))
    M = {(r, s): sp.expand(sum(cv[r][a] * IC[s][a] for a in range(L))) for r in KS for s in KS}
    zero = sp.Integer(0)
    M12 = M.get((1, 2), zero)
    E1 = sp.expand(U * Qt[1] - M[(1, 1)] - M12) if 1 in KS else zero
    E2 = sp.expand(U * Qt[2] - M[(2, 2)] - M12) if 2 in KS else zero
    E12 = M12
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
    chk = [('U', U), ('D0', D0), ('E1', E1), ('E2', E2), ('E12', E12)] + \
          [(f'IB{a}', IB[a]) for a in range(L)] + [(f'E{e}', p) for e, p in E.items()]
    neg = [nm for nm, p in chk if p != 0 and any(c < 0 for c in sp.Poly(p, *gens).coeffs())]
    out = dict(L=L, U=U, IB=IB, IC=IC, D0=D0, E1=E1, E2=E2, E12=E12, KS=KS, E=E, Ainv=Ainv,
               gens=gens, neg=neg)
    if L == 3 or (L == 2 and SPANPAIRS):
        out['W'] = W
    if ESEG is not None:
        # GEN_ESEG: the p-shift ib = ibt + (ib - ibt), where ibt = U (A^-1 b_t)_a / U comes from the linear terms of
        # the listed segments (class weights k/n, as in dDelta), which carry t; the rest of the shift stays at p
        wc = {ci: sp.Rational(sum(1 for m_ in cls[ci]['segs'] if m_ in ESEG), len(cls[ci]['segs'])) for ci, _, _ in si}
        btv = [sum((wc[ci] * X[ci] for ci, s, _ in si if a in s), sp.Integer(0)) for a in range(L)]
        IBT = [sp.expand(sum(adj[a, b] * btv[b] for b in range(L))) for a in range(L)]
        den = [math.lcm(*[int(sp.fraction(c_)[1]) for c_ in sp.Poly(p_, *gens).coeffs()]) if p_ != 0 else 1
               for p_ in IBT]
        out['IBT'] = [(sp.expand(p_ * n_), n_) for p_, n_ in zip(IBT, den)]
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
def numerator_exprs(d, f, cls, seg2cls, variant, alg, raw=False):
    hasE = factor_has_E(f)

    def pe_of(m, se=None):  # segment m at t = (E, 0)?  (GEN_ESEG: only the listed segments; the P-slash of a reduced
        # self-energy se = (i, j): if a segment inside it is listed, as the soft photon's vertex U inside the loop gives)
        if not hasE:
            return ''
        if ESEG is None:
            return '*ee'
        return '*ee' if (any(s_ in ESEG for s_ in range(se[0], se[1])) if se else m in ESEG) else ''
    if f.get('unit') or f.get('const'):  # vertex M: a tree block inlined into its parent as a matrix; one-leg soft
        return {'avg': {0: '1'}}, 0      # counterterm, vertex E: the soft factor's numerator 1 (soft_split)
    inl = None
    if f.get('inline') is not None:     # vertex M: the chain of the inlined tree block (no loops: one string)
        pf = f['inline']
        inl = numerator_exprs(d, dict(pf, unit=False), cls, seg2cls, (), pf['alg'], raw=True)
        assert list(inl) == [0], inl
        inl = inl[0]
    """Gaussian-averaged chain of factor f for a variant (tuple of '1'/'P' per SE child, in the
    order of f['children'] restricted to SE children).  Returns {j: string} for each projection
    component: dict comp -> {j: FORM expression}."""
    # expand child SE slots into the variant
    se_children = [s for s in f['slots'] if s[0] == 'child' and s[2][0] == 'se']
    vmap = {s[1]: v for s, v in zip(se_children, variant)}
    items = []   # list of (type, data): 'C','ph','open','seg','pslash'
    for s in f['slots']:
        if s[0] == 'child':
            role = s[2]
            if role[0] == 'se':
                if vmap[s[1]] == 'P':
                    items.append(('pslash', role[1], role[2]))
            elif role[0] == 'open':
                # vertex M, split term (session 38): the open vertex is the matrix of the block child below, its
                # structure gamma^L ('g') or gamma^L pslash ('h') by the last entry of the variant
                items.append(('open', variant[-1]) if s[1] == f.get('matchild') else
                             ('open', 'g') if f.get('openg') else ('open',))
            elif role[0] == 'C':
                items.append(('C',))
            elif role[0] == 'Z':
                items.append(('Z', role[1]))
            else:
                items.append(('ph', role[1]))
        else:
            items.append(s)
    own = f['own_ph']
    KS = alg['KS'] if alg else []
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
        if t == 'Z':        # vertex M: the A vertex, or the q-derivative -c gamma^nuM with its charge c
            v = d.zl[it[1]]
            return 'g_(1,muM)' if v[0] == 'M' else f'({-Fraction(v[1])})*g_(1,nuM)'
        if t == 'edge':     # vertex M: the A vertex in the FW small component, -gamma^muM/(2m)
            return '(-1/2)*g_(1,muM)'
        if t == 'app':      # one-leg soft counterterm, vertex E: the leg's leading numerator (pslash + 1) gamma_sigma
            h_ = '(1/2)*' if f.get('apphalf') else ''      # vertex M: <p_sigma W^sigma>
            return h_ + (f'(g_(1,p)+gi_(1))*g_(1,nu{it[1]})' if it[2] == 'R' else f'g_(1,nu{it[1]})*(g_(1,p)+gi_(1))')
        if t == 'open':
            if len(it) > 1 and it[1] in 'unp':   # both-legs twin (GEN_BL=2): the hard child's structure
                if it[1] == 'u':
                    return 'g_(1,mu)' if open_as == 'mu' else 'g_(1,p)'
                return 'gi_(1)' if it[1] == 'n' else 'g_(1,p)'
            if len(it) > 1:     # the matrix child's structure: gamma^L, gamma^L pslash, p^L, p^L pslash
                L_ = f['matidx']
                return {'g': f'g_(1,{L_})', 'h': f'g_(1,{L_})*g_(1,p)', 'k': f'p({L_})', 'l': f'p({L_})*g_(1,p)'}[it[1]]
            if open_as == 'inline':
                return f'({inl})'
            return 'g_(1,mu)' if open_as == 'mu' else 'g_(1,p)'
        m = it[1]
        if paired:
            return f'g_(1,r{ridx})'
        ci = seg2cls.get(m)
        if ci is None:  # tree segment (full kinematics only): p + Q_r
            r = kq_f(d, f, m)
            assert r, (d.word(), m)
            base = f'g_(1,p){pe_of(m, it[2] if t == "pslash" else None)}+g_(1,q{r})'
        else:
            # u = 1 - sum ib, v_r = [Q_r on the line] - sum ic_r (the shifts of the loop
            # momenta), so that the soft limits (ib, ic -> 0) cancel symbolically.  After the
            # shift every line of a full-kinematics factor has every Q_r of the factor.
            sp_ = sidx(m)
            pe = pe_of(m, it[2] if t == 'pslash' else None)
            if ESEG is not None and hasE and sp_:
                # GEN_ESEG: own momentum t (listed) or p, and the shift -ibt t - (ib - ibt) p (session 32)
                base = (f'(({"1" if pe else "0"}' + ''.join(f'-ibt{a}' for a in sp_) + ')*ee+(' +
                        ('0' if pe else '1') + ''.join(f'-ib{a}+ibt{a}' for a in sp_) + '))*g_(1,p)')
            else:
                base = '(1' + ''.join(f'-ib{a}' for a in sp_) + ')*g_(1,p)' + pe
            if f['kin'] == 'full':
                r0 = kq_f(d, f, m)
                for r in KS:
                    base += ('+(' + ('1' if r0 == r else '0') + ''.join(f'-{SHIFT[r]}{a}' for a in sp_) +
                             f')*g_(1,q{r})')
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

    if raw:
        return strings(None)
    comps = {}
    if f.get('twin'):
        # both-legs twin (GEN_BL=2): the soft factor at J = 0 only; its open vertex takes the hard child's structure
        # u (gamma^mu, LmU's projection), n (1) or p (pslash) with < >, LmU's projection of p^mu X
        if variant[-1] == 'u':
            smu, sp_ = strings('mu'), strings('p')
            T1 = f'g_(1,mu)*({smu[0]})' if 0 in smu else '0'
            T2 = f'({sp_[0]})' if 0 in sp_ else '0'
            T3 = f'g_(1,p)*({sp_[0]})' if 0 in sp_ else '0'
            comps['o'] = {0: f'(1/12)*(3*{T2}+4*{T3}-{T1})'}
        else:
            comps['o'] = {0: f'(1/4)*(gi_(1)+g_(1,p))*({strings(None)[0]})'}
        return comps, 0
    if f.get('abc'):
        # both-legs twin (GEN_BL=2): the hard child passes its structures: a P block W = w0 + w1 pslash as
        # n = Tr[W]/4, p = Tr[pslash W]/4; an L block a gamma^mu + b p^mu + c p^mu pslash as u = a = (T1 - T3)/12,
        # n = b = T2/4, p = c = (4 T3 - T1)/12 (traces as below; their sums are the plain projections)
        if f['proj'] == 'avg':
            for j, s in strings(None).items():
                comps.setdefault('n', {})[j] = f'(1/4)*({s})'
                comps.setdefault('p', {})[j] = f'(1/4)*g_(1,p)*({s})'
        else:
            assert f['op'] == 'L', f
            smu, sp_ = strings('mu'), strings('p')
            for j in sorted(set(smu) | set(sp_)):
                T1 = f'g_(1,mu)*({smu[j]})' if j in smu else '0'
                T2 = f'({sp_[j]})' if j in sp_ else '0'
                T3 = f'g_(1,p)*({sp_[j]})' if j in sp_ else '0'
                comps.setdefault('u', {})[j] = f'(1/12)*({T1}-{T3})'
                comps.setdefault('n', {})[j] = f'(1/4)*{T2}'
                comps.setdefault('p', {})[j] = f'(1/12)*(4*{T3}-{T1})'
        return comps, len(lam) // 2
    if f.get('mat'):
        # vertex M, split term (session 38): the matrix of the letter with index L, B^L = c_g gamma^L + c_h gamma^L pslash
        # (+ p^L terms), c_g = (T1 - T3)/12, c_h = (T4 - T2)/12 (docstring); a block child at the open vertex: pslash
        L_ = f['mat']
        for j, s in strings('p').items():
            comps.setdefault('g', {})[j] = f'(1/12)*(g_(1,{L_})*({s})-p({L_})*g_(1,p)*({s}))'
            comps.setdefault('h', {})[j] = f'(1/12)*(g_(1,p)*g_(1,{L_})*({s})-p({L_})*({s}))'
            if f.get('mat4'):   # one-leg soft counterterm, vertex M: also c_k (p^L) = (4 T2 - T4)/12, c_l (p^L pslash)
                comps.setdefault('k', {})[j] = f'(1/12)*(4*p({L_})*({s})-g_(1,p)*g_(1,{L_})*({s}))'   # = (4 T3 - T1)/12
                comps.setdefault('l', {})[j] = f'(1/12)*(4*p({L_})*g_(1,p)*({s})-g_(1,{L_})*({s}))'
    elif f['mproj']:
        # vertex M: the factor that carries both letters, M-projected; at a block (L, LmU) with the open vertex
        # -> pslash (L) or -> the inlined tree block (a matrix), and U = 0 (a vertex with letters is UV convergent)
        assert f['proj'] == 'avg' or f['op'] in ('L', 'LmU'), f
        for j, s in strings(None if f['proj'] == 'avg' else ('inline' if inl is not None else 'p')).items():
            comps.setdefault('avg' if f['proj'] == 'avg' else 'o', {})[j] = f'(1/96)*(gi_(1)+g_(1,p))*{MPROJ}*({s})'
    elif f['proj'] == 'avg':
        top = WPROJ and tuple(f['rng']) == (1, d.N)
        proj = {'n': 'gi_(1)', 'p': 'g_(1,p)'}[WPROJ] if top else '(gi_(1)+g_(1,p))'
        for j, s in strings(None).items():
            comps.setdefault('avg', {})[j] = f'(1/4)*{proj}*({s})'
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
            elif WPROJ and tuple(f['rng']) == (1, d.N):
                assert f['op'] == 'LmU', f
                e = f'(1/4)*{T2}' if WPROJ == 'n' else f'(1/12)*(4*{T3}-{T1})'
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
    """exprs: list of (name, string).  Returns {name: polynomial string}.  The program and its
    output are in workdir, with relative names (so that FORM may run elsewhere: form_helios.sh)."""
    syms = set()
    for _, s in exprs:
        syms.update(re.findall(r'\b(ibt\d+|ib\d+|ic\d+|jc\d+|ew[0-9a-z])\b', s))
    idx = set(re.findall(r'\b(nu\d+|r\d+|muM|nuM)\b', ' '.join(s for _, s in exprs)))
    prog = ['#-', 'Off statistics;', 'Format 250;', 'Format nospaces;',
            'Symbols z1,z2,w,ee,de' + ''.join(',' + s for s in sorted(syms)) + ';',
            'Vectors p,q1,q2;', 'Indices mu' + ''.join(',' + i for i in sorted(idx)) + ';']
    for name, s in exprs:
        prog.append(f'L {name} = {s};')
    prog += ['trace4,1;', '.sort', 'id p.p = 1;', 'id q1.q1 = -z1;', 'id q2.q2 = -z2;',
             'id q1.q2 = -w;', 'id p.q1 = 0;', 'id p.q2 = 0;', '.sort']
    names = [n for n, _ in exprs]
    if VERTEX == 'E':   # value and derivative at E = 1
        prog += ['id ee = 1 + de;', 'if ( count(de,1) > 1 ) discard;', 'Bracket de;', '.sort']
        for name, _ in exprs:
            prog += [f'L {name}V = {name}[1];', f'L {name}D = {name}[de];']
        prog += ['.sort', 'Drop ' + ','.join(n for n, _ in exprs) + ';', '.sort']
        names = [n + s for n, _ in exprs for s in ('V', 'D')]
    out = f'{tag}.out'
    prog.append(f'#remove <{out}>')
    for name in names:
        prog.append(f'#write <{out}> "{name}=%E;", {name}')
    prog.append('.end')
    frm = os.path.join(workdir, f'{tag}.frm')
    with open(frm, 'w') as fh:
        fh.write('\n'.join(prog) + '\n')
    cmd = FORM.split()
    if os.path.sep in cmd[0] and os.path.exists(cmd[0]):
        cmd[0] = os.path.abspath(cmd[0])  # a relative path (./form_helios.sh): FORM runs in workdir
    r = subprocess.run(cmd + ['-q', frm], capture_output=True, text=True, cwd=workdir)
    if r.returncode != 0:
        sys.stderr.write(r.stdout[-3000:] + r.stderr[-3000:])
        raise RuntimeError('FORM failed for ' + tag)
    txt = open(os.path.join(workdir, out)).read().replace('\n', '').replace(' ', '')
    res = {}
    for chunk in txt.split(';'):
        if '=' in chunk:
            k, v = chunk.split('=', 1)
            res[k] = v
    missing = [n for n in names if n not in res]
    if missing:
        raise RuntimeError(f'FORM output of {tag} lacks {missing[:5]}')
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
def gen_diagram(d, mult, nph, workdir, dname, polys=None, tag='', collect=False):
    """C code of one diagram.  Batches (vertex M: the two-letter words of a word in one FORM run): a first call with
    collect=True returns the FORM expressions (names prefixed by tag), a second with their results in polys the code."""
    cls, seg2cls, ph2cls = classes_of(d)
    terms = d.terms()
    ncls = len(cls)
    Ntot = sum(c['power'] for c in cls)
    J0 = Ntot - 2 * nph  # Dexp = J0 - J
    ne = sum(c['power'] for c in cls if c['kind'] == 's')
    tree = [d.kline(m) for m in range(1, d.N) if not d.span(m)]   # tree segments: their Q_r
    assert all(tree), d.word()
    gsign = (-1) ** (ne + nph)
    # Cheng-Wu: x[0] = parameter of photon 0, class order as in cls (photons first)
    assert cls[0]['kind'] == 'g'
    exprs = []
    tinfo = []
    nskip = nkeep = nsoft = nbl = 0
    specs = soft_specs(d, cls, seg2cls) if SOFT and nph == 2 else []
    blph = [s_ for s_, (i_, j_) in enumerate(d.ph) if i_ == 1 and j_ == d.N] if BL and VERTEX == 'E' and nph == 2 else []
    bl2ph = [s_ for s_, (i_, j_) in enumerate(d.ph) if i_ == 1 and j_ == d.N] if BL2 and VERTEX == 'E' and nph == 2 else []
    assert not (bl2ph and (not ET or ESEG is not None)), 'GEN_BL=2 needs GEN_ET=1 and no GEN_ESEG'
    nbl2 = 0
    assert not (specs and ESEG is not None), 'GEN_SOFT with GEN_ESEG'
    for ti, t in enumerate(terms):
        if os.environ.get('GEN_NOBLOCK') and any(o == 'P' and s is not t['ops'][0][0] for s, o in t['ops']):
            nskip += 1           # test only: no infrared block counterterms (the P factor is a proper sub-block)
            continue
        facs = build_factors(d, t, cls, seg2cls, ph2cls)
        if VERTEX == 'M':
            assert sum(len(f['zl']) for f in facs) == 2, (d.word(), ti)
            pf = next(f for f in facs if f['op'] == 'P')
            par = [f for f in facs if pf['idx'] in f['children']]
            own_letter = par and any(s[0] == 'Z' or (s[0] == 'child' and s[2][0] == 'Z') for s in par[0]['slots'])
            if MINLINE and own_letter and not pf['own_ph'] and not pf['children']:
                # the hard block is a tree and a letter sits on its parent's own lines: the block enters the parent
                # as a matrix (the exact soft limit), the parent is UV convergent (U = 0) and holds both letters
                # (with only the FW edge the parent stays UV divergent: not inlined)
                pf['unit'] = True
                par[0]['inline'] = pf
                par[0]['zl'] = par[0]['zl'] + pf['zl']
            hold = [f for f in facs if len(f['zl']) == 2]
            desc = ' '.join(f"{f['op']}{f['kind']}[{f['rng'][0]},{f['rng'][1]}]{''.join(f['zl'])}" for f in facs)
            if not hold and not MDROP:
                # split term (session 38, docstring): the letters lie in two nested blocks F1 (inner) and F2 (outer)
                hl = sorted((f for f in facs if f['zl']), key=lambda f: f['rng'][1] - f['rng'][0])
                assert len(hl) == 2 and all(f['kind'] == 'block' and len(f['zl']) == 1 for f in hl), (d.word(), ti)
                F1, F2 = hl
                if any(s[0] == 'Z' or (s[0] == 'child' and s[2][0] == 'Z') for s in F2['slots']):
                    Lm = 'muM' if F1['zl'][0] == 'M' else 'nuM'
                    g_ = F1
                    while g_ is not F2:      # F1 and the blocks between pass the matrix up
                        g_['mat'] = Lm
                        par_ = [h for h in facs if g_['idx'] in h['children']]
                        assert len(par_) == 1 and par_[0]['kind'] == 'block', (d.word(), ti)
                        par_[0]['matchild'], par_[0]['matidx'] = g_['idx'], Lm
                        g_ = par_[0]
                    hold = [F2]
                    nkeep += 1
                    if not collect:
                        MKEEP.append(f'{d.word()} term {ti}: {desc}')
            if not hold:          # the letters lie in two factors: dropped (docstring)
                nskip += 1
                if not collect:
                    MSPLIT.append(f'{d.word()} term {ti}: {desc}')
                continue
            hold[0]['mproj'] = True

        def build_info(facs_, ti_):
            finfo = []
            for f in facs_:
                alg = factor_algebra(d, f, cls, ph2cls)
                f['alg'] = alg
                if alg and alg['neg'] and not collect:
                    NEGLOG.append(f"{d.word()} term {ti_} factor {f['idx']}: negative coefficients in {alg['neg']}")
                nse = sum(1 for s in f['slots'] if s[0] == 'child' and s[2][0] == 'se')
                # variants: '1'/'P' per SE child; vertex M split term: 'g'/'h' (the matrix block child's structure)
                # last; one-leg soft counterterm: 'g'/'h'/'k'/'l'
                variants = list(itertools.product(*(['1P'] * nse + ([f.get('matcomp', 'gh')] if f.get('matchild')
                                                                    is not None else []))))
                vinfo = []
                for vi, v in enumerate(variants):
                    comps, jmax = numerator_exprs(d, f, cls, seg2cls, v, alg)
                    names = {}
                    for comp, byj in comps.items():
                        for j, s in byj.items():
                            nm = f'{tag}t{ti_}f{f["idx"]}v{vi}j{j}{comp}'
                            exprs.append((nm, s))
                            names[(comp, j)] = nm
                    vinfo.append(dict(v=v, names=names, jmax=jmax))
                finfo.append(dict(f=f, variants=vinfo, alg=alg))
            return finfo
        tw = next((nf for nf in (bl2_split(d, facs, s_) for s_ in bl2ph) if nf is not None), None)
        if tw is not None:
            # GEN_BL=2: the LmU term of the leg-to-leg photon is replaced by its point-by-point twin (same sign)
            nbl2 += 1
            tinfo.append(dict(sign=t['sign'], facs=build_info(tw, f'{ti}w'), ti=f'{ti}w', twin=True))
            if not collect:
                BLLOG.append(f"{d.word()} term {ti}: twin (GEN_BL=2): " +
                             ' '.join(f"{f['op']}{f['kind']}[{f['rng'][0]},{f['rng'][1]}]" +
                                      (f"({''.join(outs_of(f))})" if f.get('abc') else '') +
                                      ('(J=0)' if f.get('twin') else '') for f in tw))
            continue
        tinfo.append(dict(sign=t['sign'], facs=build_info(facs, ti), ti=ti))
        for s_, leg in specs:
            nf = soft_split(d, facs, s_, leg, cls, seg2cls, ph2cls)
            if nf is None:
                continue
            nsoft += 1
            tinfo.append(dict(sign=-t['sign'], facs=build_info(nf, f'{ti}s{s_}'), ti=f'{ti}s{s_}', ct=True))
            if not collect:
                SOFTLOG.append(f"{d.word()} term {ti}: photon {'abcdef'[s_]} leg {leg}: " +
                               ' '.join(f"{f['op']}{f['kind']}[{f['rng'][0]},{f['rng'][1]}]{''.join(f['zl'])}"
                                        for f in nf))
        for s_ in blph:
            nf = bl_split(d, facs, s_)
            if nf is None:
                continue
            nbl += 1
            tinfo.append(dict(sign=t['sign'], facs=build_info(nf, f'{ti}b'), ti=f'{ti}b', bl=True))
            if not collect:
                BLLOG.append(f"{d.word()} term {ti}: photon {'abcdef'[s_]} both legs: " +
                               ' '.join(f"{f['op']}{f['kind']}[{f['rng'][0]},{f['rng'][1]}]{''.join(f['zl'])}"
                                        for f in nf))
    if collect:
        return exprs
    if polys is None:
        polys = run_form(exprs, dname, workdir)
    EV = VERTEX == 'E'

    def poly_of(nm, der=False):
        if not EV:
            return polys[nm]
        return polys[nm + ('D' if der else 'V')]

    C = []
    w = C.append
    w(f'/* diagram {d.word()} = {d.name()}  mult {mult}: {ncls} classes, Ntot={Ntot}, {len(terms)} terms' +
      (' -- vertex E: the derivative d/dE at E = 1' + (' (L, LmU at t)' if ET else '') if EV else '') +
      (f' -- vertex M: {nskip} split terms dropped' + (f', {nkeep} kept as matrices' if nkeep else '')
       if VERTEX == 'M' else '') + (f' -- {nsoft} one-leg soft counterterms subtracted' if nsoft else '') +
      (f' -- {nbl} both-legs soft counterterms subtracted' if nbl else '') +
      (f' -- {nbl2} LmU terms replaced by point-by-point both-legs twins' if nbl2 else '') +
      (f' -- GEN_WPROJ={WPROJ}: the top factor projected on its component {WPROJ}' if WPROJ else '') + ' */')
    for ci, c in enumerate(cls):
        desc = f"photon {'abcdef'[c['ph']]}" if c['kind'] == 'g' else \
            f"segments {c['segs']} span {''.join('abcdef'[a] for a in sorted(c['span']))}" + \
            (f" +K{c['k']}" if c['k'] else '')
        w(f'/*   x[{ci}]: {desc}, power {c["power"]} */')
    w(f'static REAL FN({dname})(const REAL *x, const REAL *kin) {{')
    w('  const REAL z1 = kin[0], z2 = kin[1], z12 = kin[2], w = kin[3];')
    w('  (void)z1; (void)z2; (void)z12; (void)w;')
    w('  REAL val = 0, lgsum = 0, lgchk = 0, asum = 0, Dref = 0;')
    if EV:
        w('  REAL dval = 0, dlgchk = 0, dasum = 0;')
    JM = max(2 * nph + 2, J0 + 1)  # vertex M: the letters raise Ntot, hence J0
    if nbl:
        w('  REAL blD = 0; (void)blD;')
    blblocks = []
    for T in tinfo:
        i0 = len(C)
        w(f'  {{ /* term {T["ti"]}: sign {T["sign"]:+d}: ' +
          ' '.join(f"{F['f']['op']}{F['f']['kind']}[{F['f']['rng'][0]},{F['f']['rng'][1]}]" for F in T['facs']) + ' */')
        w('    REAL Dtot = 0, UU = 1;' + (' REAL dDtot = 0;' if EV else ''))
        for F in T['facs']:
            f = F['f']
            k = f['idx']
            alg = F['alg']
            # parameters of the factor: U, the shifts ib/ic/jc, the contraction basis ew, Delta --
            # all from expanded polynomials (no cancellations between large terms)
            if alg is None:
                w(f'    REAL U{k} = 1, Dl{k} = 0;' + (f' REAL dDl{k} = 0;' if EV else ''))
            else:
                g = alg['gens']
                kpart = ''.join(f'+{zn}*{cpoly(alg[en], g)}' for zn, en in (('z1', 'E1'), ('z2', 'E2'), ('z12', 'E12'))
                                if alg[en] != 0)
                if alg['L'] == 0:
                    w(f'    REAL U{k} = 1, Dl{k} = {kpart[1:] if kpart else "0"};')
                else:
                    w(f'    REAL U{k} = {cpoly(alg["U"], g)}, iU{k} = 1/U{k};')
                    for a in range(alg['L']):
                        w(f'    REAL ib{k}_{a} = {cpoly(alg["IB"][a], g)}*iU{k};')
                        if 'IBT' in alg and factor_has_E(f):
                            p_, n_ = alg['IBT'][a]
                            w(f'    REAL ibt{k}_{a} = {cpoly(p_, g)}' + (f'/((REAL){n_})' if n_ != 1 else '') + f'*iU{k};')
                        for r in alg['KS']:
                            w(f'    REAL {SHIFT[r]}{k}_{a} = {cpoly(alg["IC"][r][a], g)}*iU{k};')
                    for e, p in alg['E'].items():
                        w(f'    REAL ew{k}_{e} = {cpoly(p, g)}*iU{k};')
                    w(f'    REAL Dl{k} = ({cpoly(alg["D0"], g)}{kpart})*iU{k};')
                if EV:
                    if factor_has_E(f) and f['segcls']:
                        import sympy as sp
                        if ESEG is None:
                            Xf = sum((sp.Symbol(f'x{ci}') for ci in f['segcls']), sp.Integer(0))
                            W = sp.expand(alg['U'] * Xf - alg['D0'])
                            Wden = 1
                        else:   # dDelta/dE = -2 (U X_t - b^T adj b_t)/U, the class weights k/n (see ESEG)
                            wc = {ci: sp.Rational(sum(1 for m_ in cls[ci]['segs'] if m_ in ESEG), len(cls[ci]['segs']))
                                  for ci in f['segcls']}
                            Xt = sum((wc[ci] * sp.Symbol(f'x{ci}') for ci in f['segcls']), sp.Integer(0))
                            sinf = seg_info(d, f, cls)
                            bt = [sum((wc[ci] * sp.Symbol(f'x{ci}') for ci, s_, _ in sinf if a in s_), sp.Integer(0))
                                  for a in range(alg['L'])]
                            W = sp.expand(alg['U'] * Xt - sum((alg['IB'][a] * bt[a] for a in range(alg['L'])), sp.Integer(0)))
                            Wden = math.lcm(*[int(sp.fraction(c_)[1]) for c_ in sp.Poly(W, *g).coeffs()]) if W != 0 else 1
                            W = sp.expand(W * Wden)
                        if W != 0 and any(c_ < 0 for c_ in sp.Poly(W, *g).coeffs()):
                            NEGLOG.append(f"{d.word()} term {T['ti']} factor {k}: U X - D0 has negative coefficients")
                        w(f'    REAL dDl{k} = -2*{cpoly(W, g)}' + (f'/((REAL){Wden})' if Wden != 1 else '') +
                          (f'*iU{k};' if alg['L'] else ';'))
                    else:
                        w(f'    REAL dDl{k} = 0;')
            w(f'    Dtot += Dl{k}; UU *= U{k}*U{k};' + (f' dDtot += dDl{k};' if EV else ''))
            # numerators and the output of the factor: out{k}_{comp}[J]
            outs = outs_of(f)
            if f.get('twin'):   # GEN_BL=2: value, E derivative (soft and spectators), B's own, and the mixed one
                w(f'    REAL A0{k}[{JM}] = {{0}}, AE{k}[{JM}] = {{0}}, AL{k}[{JM}] = {{0}}, AEL{k}[{JM}] = {{0}};')
            for oc in (outs if not f.get('twin') else []):
                w(f'    REAL out{k}_{oc}[{JM}] = {{0}};' + (f' REAL dout{k}_{oc}[{JM}] = {{0}};' if EV else '') +
                  (f' REAL oout{k}_{oc}[{JM}] = {{0}}, mout{k}_{oc}[{JM}] = {{0}};' if f.get('abc') else ''))
            # children outputs: SE children give a, b; others give o or avg
            se_children = [s_[1] for s_ in f['slots'] if s_[0] == 'child' and s_[2][0] == 'se']
            oth_children = [s_[1] for s_ in f['slots'] if s_[0] == 'child' and s_[2][0] != 'se']
            for vi, V in enumerate(F['variants']):
                for (comp, j), nm in sorted(V['names'].items()):
                    for der in ((False, True) if EV else (False,)):
                        cexpr = re.sub(r'\b(ibt|ib|ic|jc|ew)([0-9a-z])\b', lambda m_: f'{m_.group(1)}{k}_{m_.group(2)}',
                                       to_c(poly_of(nm, der)))
                        w(f'    REAL {"d" if der else ""}N{k}_{vi}_{comp}_{j} = {cexpr};')
                # combination: loop over child J's
                chs = [(c, ('a' if V['v'][n] == '1' else 'b')) for n, c in enumerate(se_children)] + \
                      [(c, V['v'][-1] if c == f.get('matchild') else None) for c in oth_children]
                js = sorted(set(j for _, j in V['names']))
                ind = '    '
                w(ind + '{')
                for n, (c, sel) in enumerate(chs):
                    cf = tinfo_fac(T, c)
                    selname = sel if sel else ('avg' if cf['proj'] == 'avg' else 'o')
                    if EV and f.get('twin'):   # the shifted hard child B: also its own and mixed derivatives
                        w(ind + f'  for (int J{n} = 0; J{n} < {JM}; J{n}++) {{ REAL C{n} = out{c}_{selname}[J{n}], '
                                f'dC{n} = dout{c}_{selname}[J{n}], oC{n} = oout{c}_{selname}[J{n}], '
                                f'mC{n} = mout{c}_{selname}[J{n}]; '
                                f'if (C{n} == 0 && dC{n} == 0 && oC{n} == 0 && mC{n} == 0) continue;')
                    elif EV:
                        w(ind + f'  for (int J{n} = 0; J{n} < {JM}; J{n}++) {{ REAL C{n} = out{c}_{selname}[J{n}], '
                                f'dC{n} = dout{c}_{selname}[J{n}]; if (C{n} == 0 && dC{n} == 0) continue;')
                    else:
                        w(ind + f'  for (int J{n} = 0; J{n} < {JM}; J{n}++) {{ REAL C{n} = out{c}_{selname}[J{n}]; if (C{n} == 0) continue;')
                nch = len(chs)
                prod = '*'.join([f'C{n}' for n in range(nch)]) or '1'
                dprod = '+'.join('*'.join([f'dC{n}'] + [f'C{m}' for m in range(nch) if m != n]) for n in range(nch)) or '0'
                Jsum = '+'.join([f'J{n}' for n in range(nch)]) or '0'
                if f.get('twin'):
                    assert nch == 1 and js == [0] and outs == ['o'], (d.word(), T['ti'], nch, js, outs)
                for j in js:
                    for oc in outs:
                        Nn = f'N{k}_{vi}_{oc}_{j}'
                        if f.get('twin'):
                            # Psi = S(E) B(E_B): A0 value; AE d/dE (S and B's spectator children); AL d/dE_B (B's own
                            # numerator); AEL the mixed derivative
                            Jx = f'{Jsum}+{j}'
                            stmt = (f'A0{k}[{Jx}] += C0*{Nn}; AE{k}[{Jx}] += (dC0 - oC0)*{Nn} + C0*d{Nn}; '
                                    f'AL{k}[{Jx}] += oC0*{Nn}; AEL{k}[{Jx}] += mC0*{Nn} + oC0*d{Nn};')
                            w(ind + f'    if ({Jx} < {JM}) {{ {stmt} }}')
                            continue
                        stmt = f'out{k}_{oc}[{Jsum}+{j}] += {prod}*{Nn};'
                        if EV:
                            stmt += f' dout{k}_{oc}[{Jsum}+{j}] += ({dprod})*{Nn} + {prod}*d{Nn};'
                        if f.get('abc'):    # the twin's hard child: its own derivative and the mixed one
                            stmt += (f' oout{k}_{oc}[{Jsum}+{j}] += {prod}*d{Nn}; '
                                     f'mout{k}_{oc}[{Jsum}+{j}] += ({dprod})*d{Nn};')
                        w(ind + f'    if ({Jsum}+{j} < {JM}) {{ {stmt} }}')
                for n in range(nch):
                    w(ind + '  }')
                w(ind + '}')
        top = T['facs'][-1]['f']
        topname = f'out{top["idx"]}_' + ('avg' if top['proj'] == 'avg' else 'o')
        sg = T['sign']
        if T.get('twin'):
            # GEN_BL=2: B at the shifted energy (1 - ib) E to first order: the E derivative Psi_E + (1 - ib) Psi_B
            # - ib Psi_EB, value Psi - ib Psi_B, with F = Gamma(D)/Delta^D; Delta_E' = the derivative of every Delta but
            # B's own (S, B's children), Delta_B' = B's own; ib the soft loop's p-shift
            kS, kB = top['idx'], top['matchild']
            w(f'    for (int J = 0; J <= {J0}; J++) {{')
            w(f'      REAL a0 = A0{kS}[J]/UU, ae = AE{kS}[J]/UU, al = AL{kS}[J]/UU, ael = AEL{kS}[J]/UU; int D = {J0} - J;')
            w('      if (D == 0) { if (a0 != 0 || ae != 0 || al != 0 || ael != 0) BADJ = 1; continue; }')
            w('      REAL g = 1; for (int n = 2; n < D; n++) g *= n; REAL F = g/POWI(Dtot, D), F1 = -D*F/Dtot, '
              'F2 = -(D + 1)*F1/Dtot;')
            # Delta_E' as the direct sum over the other factors: dDtot - dDl_B cancels where B's own derivative is
            # large (photon b soft inside B), losing digits that the noise estimate does not see (session 53)
            kE = [F['f']['idx'] for F in T['facs'] if F['f']['idx'] != kB]
            dEs = ' + '.join(f'dDl{k}' for k in kE) if kE else '0'
            w(f'      REAL dE_ = {dEs}, dB_ = dDl{kB}, ib_ = ib{kS}_0;')
            w('      REAL pE = ae*F + a0*F1*dE_, pB = al*F + a0*F1*dB_, pEB = ael*F + ae*F1*dB_ + al*F1*dE_ + a0*F2*dE_*dB_;')
            w(f'      val += ({sg})*(a0*F - ib_*pB); dval += ({sg})*(pE + (1 - ib_)*pB - ib_*pEB);')
            w('      asum += FABS(a0*F) + FABS(ib_*pB); dasum += FABS(ae*F) + FABS(a0*F1*dE_) + FABS(al*F) + FABS(a0*F1*dB_) '
              '+ FABS(ib_)*(FABS(ael*F) + FABS(ae*F1*dB_) + FABS(al*F1*dE_) + FABS(a0*F2*dE_*dB_));')
            w('    }')
            w(f'    for (int J = {J0 + 1}; J < {JM}; J++) if (A0{kS}[J] != 0 || AE{kS}[J] != 0 || AL{kS}[J] != 0 || '
              f'AEL{kS}[J] != 0) BADJ = 1;')
            w('  }')
            continue
        w('    if (Dref == 0) Dref = Dtot;  /* the log coefficients sum to zero: ln(Delta/Dref) */')
        w(f'    for (int J = 0; J <= {J0}; J++) {{')
        w(f'      REAL c = {topname}[J]/UU; int D = {J0} - J;' + (f' REAL dc = d{topname}[J]/UU;' if EV else ''))
        if EV and T.get('bl'):
            # both-legs soft counterterm (vertex E, session 44, bl_split): weights BLKV of the value, BLKD of the E
            # derivative (through the hard factors; the soft factor is at E = 1); blD collects the derivative for M
            w(f'      if (D == 0) {{ REAL lg = LOG(Dtot/Dref); REAL v_ = -c*lg, d_ = -dc*lg - c*dDtot/Dtot; '
              f'dval += ({sg})*(({BLKV})*v_ + ({BLKD})*d_); blD += ({sg})*d_; dlgchk += ({sg})*(({BLKV})*c + ({BLKD})*dc); '
              f'dasum += FABS(c)*(FABS(lg) + 2) + FABS(dc)*(FABS(lg) + 2) + FABS(c*dDtot/Dtot); }}')
            w(f'      else {{ REAL g = 1; for (int n = 2; n < D; n++) g *= n; REAL iD = 1/POWI(Dtot, D); '
              f'REAL v_ = c*g*iD, d_ = (dc - c*D*dDtot/Dtot)*g*iD; dval += ({sg})*(({BLKV})*v_ + ({BLKD})*d_); '
              f'blD += ({sg})*d_; dasum += FABS(v_) + FABS(dc*g*iD) + FABS(c*D*dDtot/Dtot*g*iD); }}')
        elif EV and T.get('ct'):
            # one-leg soft counterterm (vertex E): only its derivative, through the soft factor's Delta, enters;
            # its value is not differentiated through the tree lines (DPREF), which lie in the hard factor at E = 1
            w(f'      if (D == 0) {{ REAL lg = LOG(Dtot/Dref); REAL de_ = -dc*lg - c*dDtot/Dtot; dval += ({sg})*de_; '
              f'dlgchk += ({sg})*dc; dasum += FABS(dc)*(FABS(lg) + 2) + FABS(c*dDtot/Dtot); }}')
            w(f'      else {{ REAL g = 1; for (int n = 2; n < D; n++) g *= n; REAL iD = 1/POWI(Dtot, D); '
              f'REAL de_ = (dc - c*D*dDtot/Dtot)*g*iD; dval += ({sg})*de_; dasum += FABS(dc*g*iD) + FABS(c*D*dDtot/Dtot*g*iD); }}')
        elif EV:
            w(f'      if (D == 0) {{ REAL lg = LOG(Dtot/Dref), e = c*lg; lgsum += ({sg})*e; lgchk += ({sg})*c; dlgchk += ({sg})*dc; '
              f'REAL de_ = -dc*lg - c*dDtot/Dtot; dval += ({sg})*de_; asum += FABS(c)*(FABS(lg) + 2); dasum += FABS(dc)*(FABS(lg) + 2) + FABS(c*dDtot/Dtot); }}')
            w(f'      else {{ REAL g = 1; for (int n = 2; n < D; n++) g *= n; REAL iD = 1/POWI(Dtot, D), e = c*g*iD; val += ({sg})*e; asum += FABS(e); '
              f'REAL de_ = (dc - c*D*dDtot/Dtot)*g*iD; dval += ({sg})*de_; dasum += FABS(dc*g*iD) + FABS(c*D*dDtot/Dtot*g*iD); }}')
        else:
            w(f'      if (D == 0) {{ REAL lg = LOG(Dtot/Dref), e = c*lg; lgsum += ({sg})*e; lgchk += ({sg})*c; '
              f'asum += FABS(c)*(FABS(lg) + 2); }}')
            w(f'      else {{ REAL g = 1; for (int n = 2; n < D; n++) g *= n; REAL e = c*g/POWI(Dtot, D); val += ({sg})*e; asum += FABS(e); }}')
        w('    }')
        w(f'    for (int J = {J0 + 1}; J < {JM}; J++) if ({topname}[J] != 0' + (f' || d{topname}[J] != 0' if EV else '') + ') BADJ = 1;')
        w('  }')
        if T.get('bl'):
            blblocks.append(C[i0:])

    def meas_of(ci, n):  # x^(n-1)/(n-1)!
        if n == 2:
            return f'x[{ci}]'
        if n == 3:
            return f'x[{ci}]*x[{ci}]/((REAL)2)'
        return '*'.join([f'x[{ci}]'] * (n - 1)) + f'/((REAL){math.factorial(n - 1)})'
    meas = '*'.join(meas_of(ci, c['power']) for ci, c in enumerate(cls) if c['power'] > 1) or '1'
    pref = f'((REAL)({gsign}))' + ''.join(f'*(-1/z{r})' for r in tree)
    if EV:
        # tree lines p + Q_r: 1/(E^2 - 1 - z_r), d ln/dE = 2/z_r at E = 1
        dlog = '+'.join(f'2/z{d.kline(m)}' for m in range(1, d.N) if not d.span(m) and (ESEG is None or m in ESEG)) or '0'
        w(f'  const REAL PREF = {pref}, MEAS = {meas}, DPREF = PREF*({dlog});')
        w('  LGCHK = (double)(FABS(lgchk) + FABS(dlgchk));')
        w('  NOISE = (double)(FABS(PREF*MEAS)*dasum + FABS(DPREF*MEAS)*asum);')
        w('  return PREF*MEAS*dval + DPREF*MEAS*(val - lgsum);')
    else:
        w('  LGCHK = lgchk;')
        w(f'  NOISE = (double)FABS({pref}*({meas})*asum);')
        w(f'  return {pref}*({meas})*(val - lgsum);')
    w('}')
    blname = None
    if blblocks:
        # the both-legs counterterms alone, their E derivative (BLKM times it goes to vertex M in --vertex EM)
        blname = f'{dname}_bl'
        w(f'/* diagram {d.word()}: the E derivative of its {nbl} both-legs soft counterterms alone (bl_split) */')
        w(f'static REAL FN({blname})(const REAL *x, const REAL *kin) {{')
        w('  const REAL z1 = kin[0], z2 = kin[1], z12 = kin[2], w = kin[3];')
        w('  (void)z1; (void)z2; (void)z12; (void)w;')
        w('  REAL val = 0, lgsum = 0, lgchk = 0, asum = 0, Dref = 0;')
        w('  REAL dval = 0, dlgchk = 0, dasum = 0, blD = 0;')
        w('  (void)val; (void)lgsum; (void)lgchk; (void)asum; (void)dval;')
        for blk in blblocks:
            C.extend(blk)
        w(f'  const REAL PREF = {pref}, MEAS = {meas};')
        w('  LGCHK = (double)FABS(dlgchk);')
        w('  NOISE = (double)(FABS(PREF*MEAS)*dasum);')
        w('  return PREF*MEAS*blD;')
        w('}')
    return '\n'.join(C), dict(name=dname, word=d.word(), mult=mult, ncls=ncls, dim=ncls - 1, Ntot=Ntot,
                              nterms=len(terms), nexpr=len(exprs), nskip=nskip, nkeep=nkeep, nsoft=nsoft,
                              nbl=nbl, blname=blname, nbl2=nbl2)


def word_diagram(lab, edge=None):
    """the Diagram of a label list ('C', photon index, ('M',), ('N', charge)) with an optional FW edge"""
    cs = [i + 1 for i, x in enumerate(lab) if x == 'C']
    ends, zl = {}, {}
    for i, x in enumerate(lab):
        if isinstance(x, tuple):
            zl[i + 1] = x
        elif x != 'C':
            ends.setdefault(x, []).append(i + 1)
    d = Diagram(len(lab), cs, [tuple(ends[a]) for a in sorted(ends)], zl=zl, edge=edge)
    assert d.irreducible(), lab
    return d


def m_words(d0):
    """vertex M: the two-letter words of word d0 (nC = 2, routing (1/2, 1/2)): the A vertex on each segment or at an
    edge, the q-derivative on each segment of that word whose charge is nonzero"""
    assert d0.nC == 2 and not d0.zl
    base = [d0.lab[m] for m in range(1, d0.N + 1)]
    awords = [(base[:s] + [('M',)] + base[s:], None) for s in range(1, d0.N)] + [(base, 'L'), (base, 'R')]
    out = []
    for lab, edge in awords:
        for s in range(1, len(lab)):          # segment s: between positions s and s + 1
            right = lab[s:]
            c = Fraction(1 if (edge == 'R' or ('M',) in right) else 0) - Fraction(right.count('C'), 2)
            if c:
                out.append(word_diagram(lab[:s] + [('N', c)] + lab[s:], edge))
    return out


def tinfo_fac(T, idx):
    for F in T['facs']:
        if F['f']['idx'] == idx:
            return F['f']
    raise KeyError(idx)


def main():
    args = sys.argv[1:]
    opts = {}
    for o in ('--diag', '--out', '--form', '--nc', '--vertex', '--copies'):
        if o in args:
            i = args.index(o)
            opts[o] = args[i + 1]
            del args[i:i + 2]
    nph = int(args[0])
    nC = int(opts.get('--nc', 3))
    global FORM, VERTEX
    VERTEX = opts.get('--vertex')
    assert VERTEX in (None, 'E', 'M', 'EM'), VERTEX
    assert not WPROJ or (nph == 1 and VERTEX in (None, 'E')), 'GEN_WPROJ: one loop, no vertex or vertex E'
    if '--form' in opts:
        FORM = opts['--form']
    workdir = os.path.abspath(f'form{nC}_{nph}' + (VERTEX or '') + ('t' if VERTEX == 'E' and ET else '') +
                              ('p' + '_'.join(map(str, sorted(ESEG))) if ESEG is not None and VERTEX == 'E' else ''))
    os.makedirs(workdir, exist_ok=True)
    groups = diagrams(nph, nC)
    todo = [(d, mult) for d, mult in groups]
    outname = opts.get('--out')
    if '--diag' in opts:
        todo = []
        for wd in opts['--diag'].split(','):
            hit = [(d, m) for d, m in groups if wd in (d.word(), d.name())]
            if len(hit) == 1:
                todo.append(hit[0])
            elif not hit and set(wd) - set('C') <= set('abcdef') and wd.count('C') == nC:
                todo.append((diagram_of_word(wd), 1))  # e.g. a mirror image: no mirror factor
            else:
                sys.exit(f'gen.py: no unique diagram {wd} at nph={nph}, nC={nC}')
        if outname is None:
            outname = f'integrands{nC}_{nph}_' + '_'.join(d.word() for d, _ in todo) + '.h'
    if outname is None:
        outname = f'integrands{nC}_{nph}' + (VERTEX or '') + ('t' if VERTEX == 'E' and ET else '') + '.h'
    H = ['/* generated by B60/gen.py -- do not edit.  REAL, FN, LOG, FABS, POWI, P2.., BADJ, LGCHK, NOISE from the includer.',
         f'   nph = {nph}, nC = {nC}; f(x, kin), kin = {{z1, z2, z12, w}}; units (alpha/4pi)^nph; no mirror factor inside. */']
    meta = []
    if VERTEX in ('M', 'EM'):
        # every word once (both members of a mirror pair, MULT = 1); per word the sum of its two-letter words.
        # EM (session 30, D4a = 8 C' + 32 C''): per word 8 x (vertex E with GEN_ET) + 32 x (vertex M), at the same x
        assert nC == 2, 'vertex M: routing (1/2, 1/2) at nC = 2 only'
        assert VERTEX == 'M' or ET, 'vertex EM: set GEN_ET=1'
        comb = VERTEX == 'EM'
        allw = []
        for d, mult in todo:
            allw.append(d)
            if mult == 2 and '--diag' not in opts:
                allw.append(d.mirror())
        for d0 in allw:
            if comb:
                VERTEX = 'E'
                codeE, infoE = gen_diagram(d0, 1, nph, workdir, f'D{nph}E_{d0.word()}')
                H.append(codeE)
            VERTEX = 'M'
            ws = m_words(d0)
            exprs = []
            for k, dw in enumerate(ws):
                exprs += gen_diagram(dw, 1, nph, workdir, f'D{nph}_{dw.word()}', tag=f'w{k}', collect=True)
            polys = run_form(exprs, f'D{nph}M_{d0.word()}', workdir)
            ncls0 = len(classes_of(d0)[0])
            names, nsk, nkp, nso = [], 0, 0, 0
            for k, dw in enumerate(ws):
                code, info = gen_diagram(dw, 1, nph, workdir, f'D{nph}_{dw.word()}', polys=polys, tag=f'w{k}')
                assert info['ncls'] == ncls0, (dw.word(), info['ncls'], ncls0)
                H.append(code)
                names.append(info['name'])
                nsk += info['nskip']
                nkp += info['nkeep']
                nso += info['nsoft']
            sname = f'D{nph}M_{d0.word()}'
            hardm = sum(1 << ci for ci, c in enumerate(classes_of(d0)[0]) if c['kind'] == 's' and c['k'])
            if os.environ.get('GEN_MWORDS'):     # test only: the table lists the two-letter words one by one
                for nm, dw in zip(names, ws):
                    meta.append(dict(name=nm, word=dw.word(), mult=1, ncls=ncls0, dim=ncls0 - 1, hardm=hardm))
                continue
            H.append(f'/* vertex M of word {d0.word()}: the sum of its {len(ws)} two-letter words */')
            H.append(f'static REAL FN({sname})(const REAL *x, const REAL *kin) {{')
            H.append('  REAL v = 0; double nz = 0, lg = 0;')
            for nm in names:
                H.append(f'  v += FN({nm})(x, kin); nz += NOISE; lg += LGCHK;')
            H.append('  NOISE = nz; LGCHK = lg; return v;')
            H.append('}')
            if comb:
                VERTEX = 'EM'
                assert infoE['ncls'] == ncls0
                cname = f'D{nph}EM_{d0.word()}'
                H.append(f'/* D4a of word {d0.word()}: 8 x vertex E + 32 x vertex M at the same x */')
                H.append(f'static REAL FN({cname})(const REAL *x, const REAL *kin) {{')
                H.append(f'  REAL e = FN({infoE["name"]})(x, kin); double nz = 8*NOISE, lg = 8*LGCHK;')
                H.append(f'  REAL m = FN({sname})(x, kin); nz += 32*NOISE; lg += 32*LGCHK;')
                if infoE.get('blname'):     # both-legs counterterm of M: BLKM x the E derivative of E's twins
                    H.append(f'  m += ({BLKM})*FN({infoE["blname"]})(x, kin); nz += {32 * abs(BLKM)}*NOISE; '
                             f'lg += {32 * abs(BLKM)}*LGCHK;')
                H.append('  NOISE = nz; LGCHK = lg; return 8*e + 32*m;')
                H.append('}')
                sname = cname
            meta.append(dict(name=sname, word=d0.word(), mult=1, ncls=ncls0, dim=ncls0 - 1, hardm=hardm))
            print(f"{sname:12s} {d0.name():10s} x1 dim={ncls0 - 1} words={len(ws)} exprs={len(exprs)} "
                  f"split terms dropped={nsk}" + (f" kept={nkp}" if nkp else '') + (f" soft={nso}" if nso else ''), flush=True)
    for d, mult in (todo if VERTEX not in ('M', 'EM') else []):
        dname = f'D{nph}_{d.word()}'
        code, info = gen_diagram(d, mult, nph, workdir, dname)
        H.append(code)
        info['hardm'] = sum(1 << ci for ci, c in enumerate(classes_of(d)[0]) if c['kind'] == 's' and c['k'])
        meta.append(info)
        print(f"{dname:12s} {d.name():10s} x{mult} dim={info['dim']} Ntot={info['Ntot']} "
              f"terms={info['nterms']} exprs={info['nexpr']}" + (f" soft={info['nsoft']}" if info['nsoft'] else '') +
              (f" both-legs={info['nbl']}" if info['nbl'] else '') +
              (f" twins={info['nbl2']}" if info['nbl2'] else ''), flush=True)
    cop = None
    if '--copies' in opts:
        from fractions import Fraction as Fr
        import sympy as sp
        ns, rs = opts['--copies'].split(':')
        ns = [int(a) for a in ns.split(',')]
        rs = [Fr(a) for a in rs.split(',')]
        assert len(ns) == len(rs) and Fr(1) not in rs
        Mx = sp.Matrix([[sp.Rational(r.numerator, r.denominator)**n for r in rs] for n in ns])
        cs = list(Mx.solve(sp.Matrix([1] * len(ns))))
        F = 1 - sum(c * sp.sqrt(sp.Rational(r.numerator, r.denominator)) for c, r in zip(cs, rs))
        cop = (ns, rs, cs, F)
        H.append(f'/* copies: powers {ns}, ratios {[str(r) for r in rs]}, c = {[str(c) for c in cs]}, '
                 f'FCOPY = {sp.nsimplify(F)} = {sp.N(F, 20)} */')
        H.append('static const int FN(HARDM)[] = {' + ', '.join(str(m['hardm']) for m in meta) + '};')
        H.append('static REAL (*const FN(DIAGRAW)[])(const REAL *, const REAL *) = {' +
                 ', '.join('FN(' + m['name'] + ')' for m in meta) + '};')
        H.append('static REAL FN(subcopies)(int d, const REAL *x, const REAL *kin, int nx) {')
        H.append('  REAL v = FN(DIAGRAW)[d](x, kin); double nz = NOISE, lg = LGCHK; REAL xc[16], kc[4];')
        for r, c in zip(rs, cs):
            rr = f'((REAL){r.numerator}/(REAL){r.denominator})'
            cc = f'((REAL)({sp.Rational(c).p})/(REAL)({sp.Rational(c).q}))'
            H.append(f'  {{ const REAL r = {rr}, c = {cc}; REAL pw = c;')
            H.append('    for (int i = 0; i < nx; i++) { int h = (FN(HARDM)[d] >> i) & 1; xc[i] = h ? x[i]/r : x[i]; if (h) pw /= r; }')
            H.append('    for (int i = 0; i < 4; i++) kc[i] = kin[i]*r;')
            H.append('    v -= pw*FN(DIAGRAW)[d](xc, kc); nz += (double)FABS(pw)*NOISE; lg += LGCHK; }')
        H.append('  NOISE = nz; LGCHK = lg; return v;')
        H.append('}')
        for k_, m in enumerate(meta):
            H.append(f'static REAL FN(S_{m["name"]})(const REAL *x, const REAL *kin) {{ return FN(subcopies)({k_}, x, kin, {m["ncls"]}); }}')
        H.append('static REAL (*const FN(DIAG)[])(const REAL *, const REAL *) = {' +
                 ', '.join('FN(S_' + m['name'] + ')' for m in meta) + '};')
    else:
        H.append('static REAL (*const FN(DIAG)[])(const REAL *, const REAL *) = {' +
                 ', '.join('FN(' + m['name'] + ')' for m in meta) + '};')
    H.append('#ifndef META')
    H.append('#define META')
    H.append(f'static const int NDIAG = {len(meta)}, NPH = {nph}, NCOUL = {nC};')
    H.append('static const int DIM[] = {' + ', '.join(str(m['dim']) for m in meta) + '};')
    H.append('static const int MULT[] = {' + ', '.join(str(m['mult']) for m in meta) + '};')
    H.append('static const char *WORD[] = {' + ', '.join('"' + m['word'] + '"' for m in meta) + '};')
    if cop:
        H.append(f'static const double FCOPY = {float(cop[3]):.17g};')
    H.append('#endif')
    with open(outname, 'w') as fh:
        fh.write('\n'.join(H) + '\n')
    print('wrote', outname, flush=True)
    for line in NEGLOG:
        print('# note:', line)
    for line in MSPLIT:
        print('# split term dropped:', line)
    for line in MKEEP:
        print('# split term kept:', line)
    for line in SOFTLOG:
        print('# soft counterterm:', line)
    for line in BLLOG:
        print('# both-legs soft counterterm:', line)


if __name__ == '__main__':
    main()
