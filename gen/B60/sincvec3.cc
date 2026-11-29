/* sincvec3.cc -- VolkovC50/SincVec/sincvec.cc (read-only there) for the integrands of B60/gen.py:
   kinematic points (k1, k2, c) for nC = 3 (z for nC = 2) as in B60/sinc3.c, mirror pairs summed in
   the summand (pair mode), one header of any nph (vecify.py).  Everything else is SincVec's.

   SincVec: the pruned Sinc lattice sums of B50/sinc.c (sinc2), with the integrand
   evaluated at VW points at once (REAL = VD of vec.h; VW = 8 for AVX-512).

   The scan is sinc2's: a climb and a coarse pass with step 4h, then one OpenMP task per fine
   (k0,k1) column, each a recursive scan of the remaining coordinates: along each coordinate,
   from the argmax of the previous slab, outward until MISS consecutive slabs have no point
   above the threshold eps*max.  What changes is the innermost coordinate.  A line along it is
   scanned up from st and down from st-1; both directions are filled into the VW lanes of one
   vector evaluation (VW/2 each, fewer for a direction that is about to stop), sinc2's stopping
   rule is applied point by point, and the points beyond a stop are discarded (column ndisc).
   Lanes flagged by the round-off test (NOISE) or not finite are redone in scalar __float128,
   lazily, in sinc2's order, only if they are before the stop.  The line is then summed (Kahan,
   up then down, and the even sublattice for S(2h)) in sinc2's order.  So the pruned region, nev
   and the sums are those of sinc2; built with -ffp-contract=off -DEXACT_LOG they agree with
   sinc2 bit for bit.

   x_i = exp(k_i h) comes from tables (the same values as sinc2's exp(k*h), expq(k*h)).  The
   tasks run in the order of decreasing size (from the coarse pass), which balances the threads;
   the task sums are added in sinc2's order, so the results do not depend on it.

   usage: sincvec3 [-d i,j,..] (-P k1,k2,c[:..] | -s | -z z1,.. | -t t0:t1:dt | -T t1,..) [-h h] [-e eps]
                  [-m miss | -u dist] [-1] [-c depth] [-p 0|1] [-v]
     -P / -s: nC = 3 points on the command line / as lines "k1 k2 c" on stdin (as sinc3)
     -1: the word alone (no mirror partner)
     -u dist: miss = ceil(dist/h), the margin of the pruning as a distance in u = ln x
     -c depth: levels of the coarse pass run as parallel tasks (default dim-2, all)
     -p 0|1: one line per vector evaluation, or two lines (default 1 for nph >= 3); -C: coarse pass only
     -j n: threads of the coarse pass (default 64)
     -M n: miss of the coarse pass (step 4h; default: the fine pass's miss).  With -u dist the fine
          margin is dist in u at every h, and -M keeps the coarse margin 4 h n from growing with it
          (added 2026-11-23, session A, notes/B60_grid.md 4c)
     -Q rho: keep a quad value whose noise is <= rho |value| even if it exceeds the absolute
          tolerance 1e-3 eps max (default 0: sinc2's rule, such points count as beyond quad and are
          set to 0).  Added 2026-11-23 (session A): at small k2 that rule drops resolved points
          (notes/B60_grid.md 4c).  The PROF line gives, for the points set to 0 in the fine pass,
          their number, sum of values, sum of |values| and sum of noise estimates (in S units).
   output per diagram and point (as sinc3, plus ndisc before the name):
     nC = 3:  k1 k2 c diag word mult h S(h) S(2h) nev max edge seconds nquad nbad ndisc name
     nC = 2:  t z diag word h S(h) S(2h) nev max edge seconds nquad nbad ndisc name
   stderr: one PROF line per row (where the busy time goes) */
#include <math.h>
#include <omp.h>
#include <quadmath.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <x86intrin.h>

#include <algorithm>
#include <array>
#include <vector>

#ifdef PROF
#define TICK() __rdtsc()
#else
#define TICK() 0ULL
#endif

#include "vec.h"

/* diagnostics written by the generated integrands, one set per REAL */
static thread_local int BADJ;
static thread_local double LGCHK_d, NOISE_d, LGCHK_q, NOISE_q;
static thread_local VD LGCHK_v, NOISE_v;

#define REAL double
#define FN(n) n##_d
#define LOG log
#define FABS fabs
#define NOISE NOISE_d
#define LGCHK LGCHK_d
#include "wrapv.h"
#undef REAL
#undef FN
#undef LOG
#undef FABS
#undef NOISE
#undef LGCHK
#define REAL __float128
#define FN(n) n##_q
#define LOG logq
#define FABS fabsq
#define NOISE NOISE_q
#define LGCHK LGCHK_q
#include "wrapv.h"
#undef REAL
#undef FN
#undef LOG
#undef FABS
#undef NOISE
#undef LGCHK
#define REAL VD
#define FN(n) n##_v
#define LOG vlog
#define FABS vfabs
#define NOISE NOISE_v
#define LGCHK LGCHK_v
#include "wrapv.h"
#undef REAL
#undef FN
#undef LOG
#undef FABS
#undef NOISE
#undef LGCHK

#define MAXD 10
#define KMAX 4000
/* levels of the coarse pass whose two directions run as parallel tasks (option -c; default
   dim - 2: all levels above the last two; at h = 2 this made the 9-dim coarse pass 5.6x faster
   than depth 3, at h = 0.5 the 6-dim one 1.3-1.6x) */
static int CDEPTH = -1;
static int COARSE_ONLY = 0; /* option -C: stop after the coarse pass (tests) */
/* option -j: threads of the coarse pass (default 64: on 192 threads its task tree only gains
   contention; 64 made it 1.4x (aCbCab) to 3x (ABCADBCD, h = 1.5) faster there) */
static int CTHREADS = 64;
#define NK (2 * KMAX + 1)
typedef double (*fund_t)(const double *, const double *);
typedef __float128 (*funq_t)(const __float128 *, const __float128 *);
typedef VD (*funv_t)(const VD *, const VD *);

/* a kinematic point: kin = {z1, z2, z12, w} at the point [0] and at its mirror image [1] (sinc3.c) */
struct point {
  double k1, k2, c, z;   /* nC = 3: k1 k2 c; nC = 2: z */
  double kd[2][4];
  __float128 kq[2][4];
  VD kv[2][4];
};
static void set_point3(point *P, double k1, double k2, double c) {
  P->k1 = k1; P->k2 = k2; P->c = c; P->z = 0;
  for (int m = 0; m < 2; m++) {
    double a = m ? k2 : k1, b = m ? k1 : k2;
    P->kd[m][0] = a * a; P->kd[m][1] = b * b;
    P->kd[m][2] = (a - b) * (a - b) + 2 * a * b * (1 - c);
    P->kd[m][3] = a * b * c;
    __float128 A = a, B = b, C = c;
    P->kq[m][0] = A * A; P->kq[m][1] = B * B;
    P->kq[m][2] = (A - B) * (A - B) + 2 * A * B * (1 - C);
    P->kq[m][3] = A * B * C;
    for (int j = 0; j < 4; j++) P->kv[m][j] = VD(P->kd[m][j]);
  }
}
static void set_point2(point *P, double z) {
  memset((void *)P, 0, sizeof *P);
  P->z = z;
  for (int m = 0; m < 2; m++) {
    P->kd[m][0] = z; P->kq[m][0] = z;
    for (int j = 0; j < 4; j++) P->kv[m][j] = VD(P->kd[m][j]);
  }
}

/* x = exp(k h) for |k| <= KMAX, as sinc2 computes it */
struct Tab {
  double h;
  double *e;
  __float128 *q;
};
static void tab_init(Tab *T, double h) {
  T->h = h;
  T->e = (double *)malloc(sizeof(double) * NK);
  T->q = (__float128 *)malloc(sizeof(__float128) * NK);
  for (int k = -KMAX; k <= KMAX; k++) {
    T->e[k + KMAX] = exp(k * h);
    T->q[k + KMAX] = expq((__float128)k * (__float128)h);
  }
}
static inline double TX(const Tab *T, int k) { return abs(k) <= KMAX ? T->e[k + KMAX] : exp(k * T->h); }
static inline __float128 TQ(const Tab *T, int k) {
  return abs(k) <= KMAX ? T->q[k + KMAX] : expq((__float128)k * (__float128)T->h);
}

struct ctx {
  fund_t fd; funq_t fq; funv_t fv;
  int dim; double h; const point *P; int pair; double thr; int miss;
  long nev; double edge;  /* edge: a scan reached |k| = KMAX */
  double s2;              /* sum over the even sublattice (k_i all even) */
  int rec;                /* record the (k0,k1) occupancy (coarse pass) */
  double qtol;            /* recompute in quad if the double round-off exceeds this (absolute);
                             qtol < 0: relative to |summand| */
  long nq, nbad;          /* points done in quad; points beyond quad */
  double badv, bada, badn; /* points beyond quad (set to 0): sum of their quad values, |values|, noise */
  long ndisc, nbat;       /* lanes evaluated beyond a stop; vector evaluations */
  unsigned long long cv, cq;  /* cycles in the vector integrand, in quad */
  const Tab *T;
};
/* the values of the lines in progress, per thread: two lines, up and down, NK + 1 each */
static thread_local double *line_buf;
static double *get_line_buf() {
  if (!line_buf) line_buf = (double *)malloc(sizeof(double) * 4 * (NK + 1));
  return line_buf;
}
/* option -p: 1 = the paired line scan (scan_pair), 0 = one line per vector evaluation (scan_line
   only).  Default: 1 for nph >= 3.  The results are the same; the speed is not: on ABCADBCD the
   pairing saves 3-40% of the time (lanes used 0.74 -> 0.77 with miss 3, 0.54 -> 0.89 with miss 2),
   on the two-loop integrands (30% of the time outside the integrand) it costs 2-12%. */
static int PAIR = -1;
static void ctx_init(ctx *c, fund_t fd, funq_t fq, funv_t fv, int dim, double h, const point *P, int pair,
                     double thr, int miss, double qtol, const Tab *T) {
  memset((void *)c, 0, sizeof(*c));
  c->fd = fd; c->fq = fq; c->fv = fv; c->dim = dim; c->h = h; c->P = P; c->pair = pair; c->thr = thr; c->miss = miss;
  c->qtol = qtol; c->T = T;
}
static void ctx_add(ctx *c, const ctx *b) {  /* the counters of a sub-scan */
  c->nev += b->nev; c->nq += b->nq; c->nbad += b->nbad; c->ndisc += b->ndisc; c->nbat += b->nbat;
  c->badv += b->badv; c->bada += b->bada; c->badn += b->badn;
  c->cv += b->cv; c->cq += b->cq; c->s2 += b->s2;
  if (b->edge > 0) c->edge = 1;
}

/* occupancy of the coarse pass in (K0,K1): max and argmax of the remaining coordinates, and the
   number of points (an estimate of the size of the fine tasks) */
#define OFF 600
#define OW (2 * OFF + 1)
static float *occ_mx, *occ_n;
static int *occ_am; /* OW*OW*MAXD */
static int VERB = 0;
static double QREL = 0; /* -Q: keep quad values with noise <= QREL |v| */
static int CMISS = -1;   /* -M: miss of the coarse pass (default: miss) */

static double quad(ctx *c, const int *k) {
  unsigned long long t0 = TICK();
  __float128 xq[MAXD + 1], jq = 1;
  xq[0] = 1;
  for (int i = 0; i < c->dim; i++) { xq[i + 1] = TQ(c->T, k[i]); jq *= xq[i + 1]; }
  c->nq++;
  __float128 fq = c->fq(xq, c->P->kq[0]);
  double nzq = NOISE_q;
  if (c->pair == 1) { fq += c->fq(xq, c->P->kq[1]); nzq += NOISE_q; }
  else if (c->pair == 2) { fq *= 2; nzq *= 2; }
  __float128 vq = jq * fq;
  double v = (double)vq;
  double noise = 2e-34 * (double)jq * nzq;
  double tol = c->qtol >= 0 ? c->qtol : -c->qtol * fabs(v);
  c->cq += TICK() - t0;
  if (!isfinite(v) || (noise > tol && !(noise <= QREL * fabs(v)))) {
    c->nbad++;
    if (isfinite(v)) { c->badv += v; c->bada += fabs(v); c->badn += noise; }
    return 0;
  }
  return v;
}

/* the vector integrand with the mirror partner; NOISE_v is left as the sum of the two */
static inline VD fvpair(const ctx *c, const VD *xv) {
  VD v = c->fv(xv, c->P->kv[0]);
  if (c->pair == 1) {
    VD n0 = NOISE_v;
    v += c->fv(xv, c->P->kv[1]);
    NOISE_v += n0;
  } else if (c->pair == 2) {
    v *= VD(2.0);
    NOISE_v *= VD(2.0);
  }
  return v;
}

/* one point in scalar double (the climb) */
static double summand(ctx *c, const int *k) {
  double x[MAXD + 1], jac = 1;
  x[0] = 1;
  for (int i = 0; i < c->dim; i++) { x[i + 1] = TX(c->T, k[i]); jac *= x[i + 1]; }
  c->nev++;
  double fdv = c->fd(x, c->P->kd[0]), nzd = NOISE_d;
  if (c->pair == 1) { fdv += c->fd(x, c->P->kd[1]); nzd += NOISE_d; }
  else if (c->pair == 2) { fdv *= 2; nzd *= 2; }
  double v = jac * fdv;
  double noise = 2.3e-16 * jac * nzd;
  double tol = c->qtol >= 0 ? c->qtol : -c->qtol * fabs(v);
  if (isfinite(v) && noise <= tol) return v;
  return quad(c, k);
}

/* the innermost coordinate d = dim-1 at fixed k[0..d-1]: sinc2's loop over k[d] (up from st[d],
   then down from st[d]-1), VW points per evaluation */
static double scan_line(ctx *c, int *k, const int *st, double *mx, int *am) {
  const int d = c->dim - 1;
  const Tab *T = c->T;
  VD xv[MAXD + 1];
  double jac0 = 1;
  int even0 = 1;
  xv[0] = VD(1.0);
  for (int i = 0; i < d; i++) {
    double xi = TX(T, k[i]);
    xv[i + 1] = VD(xi);
    jac0 *= xi;
    if (k[i] & 1) even0 = 0;
  }
  const VD jv(jac0), c23(2.3e-16);
  double *lb = get_line_buf();
  double *buf[2] = {lb, lb + NK + 1};
  int n[2] = {0, 0}, nxt[2] = {st[d], st[d] - 1}, act[2] = {1, 1}, ms[2] = {0, 0};
  const int stp[2] = {1, -1};
  for (int r = 0; r < 2; r++)
    if (abs(nxt[r]) > KMAX) { act[r] = 0; c->edge = 1; }
  while (act[0] || act[1]) {
    /* lanes: VW/2 per direction; a direction in its tail (ms > 0: the last points were below the
       threshold) gets only the points it needs to stop, the other one the rest */
    int nl[2], room[2];
    room[0] = act[0] ? KMAX - nxt[0] + 1 : 0;
    room[1] = act[1] ? nxt[1] + KMAX + 1 : 0;
    if (act[0] && act[1]) {
      nl[0] = VW / 2; nl[1] = VW - VW / 2;
      int need0 = c->miss - ms[0], need1 = c->miss - ms[1];
      if (ms[0] > 0 && need0 < nl[0]) { nl[0] = need0; nl[1] = VW - need0; }
      else if (ms[1] > 0 && need1 < nl[1]) { nl[1] = need1; nl[0] = VW - need1; }
    } else if (act[0]) { nl[0] = VW; nl[1] = 0; }
    else { nl[0] = 0; nl[1] = VW; }
    nl[0] = std::min(nl[0], room[0]);
    nl[1] = std::min(nl[1], room[1]);
    if (act[1]) nl[1] = std::min(room[1], VW - nl[0]);
    if (act[0]) nl[0] = std::min(room[0], VW - nl[1]);
    int kl[VW];
    int l = 0;
    for (int j = 0; j < nl[0]; j++) kl[l++] = nxt[0] + j;
    for (int j = 0; j < nl[1]; j++) kl[l++] = nxt[1] - j;
    for (; l < VW; l++) kl[l] = kl[0];
    VD xin;
    for (int j = 0; j < VW; j++) xin.v[j] = T->e[kl[j] + KMAX];
    xv[d + 1] = xin;
    unsigned long long t0 = TICK();
    VD jac = jv * xin;
    VD v = jac * fvpair(c, xv);
    VD noise = (c23 * jac) * NOISE_v;
    c->cv += TICK() - t0;
    c->nbat++;
    /* sinc2's rule, point by point, per direction */
    l = 0;
    for (int r = 0; r < 2; r++) {
      for (int j = 0; j < nl[r]; j++, l++) {
        if (!act[r]) { c->ndisc++; continue; }
        int kk = kl[l];
        double vl = v.v[l];
        double tol = c->qtol >= 0 ? c->qtol : -c->qtol * fabs(vl);
        c->nev++;
        if (!(isfinite(vl) && noise.v[l] <= tol)) { k[d] = kk; vl = quad(c, k); }
        buf[r][n[r]++] = vl;
        if (fabs(vl) >= c->thr) ms[r] = 0;
        else if (++ms[r] >= c->miss) act[r] = 0;
        nxt[r] = kk + stp[r];
      }
      if (act[r] && abs(nxt[r]) > KMAX) { act[r] = 0; c->edge = 1; }
    }
    c->ndisc += VW - nl[0] - nl[1];
  }
  /* sinc2's order: up, then down */
  double sum = 0, cmp = 0;
  *mx = 0;
  memcpy(am, st, sizeof(int) * MAXD);
  for (int r = 0; r < 2; r++)
    for (int j = 0; j < n[r]; j++) {
      int kk = r ? st[d] - 1 - j : st[d] + j;
      double s = buf[r][j];
      if (even0 && !(kk & 1)) c->s2 += s;
      double y = s - cmp, t = sum + y;
      cmp = (t - sum) - y; sum = t;
      double m = fabs(s);
      if (m > *mx) { *mx = m; memcpy(am, k, sizeof(int) * MAXD); am[d] = kk; }
    }
  return sum;
}

/* levels d = dim-2 and dim-1 together.  In sinc2 the two directions along d (up from st[d], down
   from st[d]-1) are independent: both start from st.  So the current line of each direction is
   scanned in the same vector evaluations: up to four sub-scans (two lines, each up and down).
   The lanes go first to every sub-scan up to the points it can use for sure (miss - ms in its
   tail, miss otherwise: no stop can come before), then to the sub-scans not in their tail, then
   to any.  Each line is that of sinc2 (start, stopping rule, quad, Kahan sum, max), and the lines
   are combined in sinc2's order: the up lines as they finish (they finish in order), the down
   lines after them, and so are their values on the even sublattice (c->s2). */
struct dline { double s, m; int kd, kam; };
static thread_local std::vector<dline> *dl_buf;
static thread_local std::vector<double> *ds2_buf;
static double scan_pair(ctx *c, int *k, const int *st, double *mx, int *am) {
  const int d = c->dim - 2, e = d + 1;
  const Tab *T = c->T;
  if (!dl_buf) { dl_buf = new std::vector<dline>; ds2_buf = new std::vector<double>; }
  std::vector<dline> &down = *dl_buf;
  std::vector<double> &s2down = *ds2_buf;
  down.clear();
  s2down.clear();
  VD xv[MAXD + 1];
  double jac0 = 1;
  int even0 = 1;
  xv[0] = VD(1.0);
  for (int i = 0; i < d; i++) {
    double xi = TX(T, k[i]);
    xv[i + 1] = VD(xi);
    jac0 *= xi;
    if (k[i] & 1) even0 = 0;
  }
  const VD jv(jac0), c23(2.3e-16);
  double *lb = get_line_buf();
  struct line { int kd, st, n[2], nxt[2], act[2], ms[2]; double *buf[2]; double xd; };
  line ln[2];
  int run[2] = {1, 1}, miss2[2] = {0, 0}, kk[2] = {st[d], st[d] - 1}, st2[2] = {st[e], st[e]};
  double sum = 0, cmp = 0;
  *mx = 0;
  memcpy(am, st, sizeof(int) * MAXD);
  auto start = [&](int R) {
    line &q = ln[R];
    q.kd = kk[R]; q.st = st2[R];
    q.n[0] = q.n[1] = 0; q.nxt[0] = q.st; q.nxt[1] = q.st - 1;
    q.act[0] = q.act[1] = 1; q.ms[0] = q.ms[1] = 0;
    q.buf[0] = lb + (2 * R) * (NK + 1); q.buf[1] = lb + (2 * R + 1) * (NK + 1);
    q.xd = TX(T, q.kd);
    for (int r = 0; r < 2; r++)
      if (abs(q.nxt[r]) > KMAX) { q.act[r] = 0; c->edge = 1; }
  };
  /* a finished line: its sum and max in sinc2's order; then the next line of its direction */
  auto finish = [&](int R) {
    line &q = ln[R];
    int even = even0 && !(q.kd & 1);
    double ls = 0, lc = 0, lm = 0;
    int kam = q.st;
    for (int r = 0; r < 2; r++)
      for (int j = 0; j < q.n[r]; j++) {
        int kp = r ? q.st - 1 - j : q.st + j;
        double v = q.buf[r][j];
        if (even && !(kp & 1)) { if (R == 0) c->s2 += v; else s2down.push_back(v); }
        double y = v - lc, t = ls + y;
        lc = (t - ls) - y; ls = t;
        if (fabs(v) > lm) { lm = fabs(v); kam = kp; }
      }
    if (R == 0) {
      double y = ls - cmp, t = sum + y;
      cmp = (t - sum) - y; sum = t;
      if (lm > *mx) { *mx = lm; memcpy(am, k, sizeof(int) * MAXD); am[d] = q.kd; am[e] = kam; }
    } else
      down.push_back(dline{ls, lm, q.kd, kam});
    if (c->rec && d == 1 && abs(k[0]) < OFF && abs(q.kd) < OFF) {
      long cell = (long)(k[0] + OFF) * OW + (q.kd + OFF);
      if (lm > occ_mx[cell]) {
        occ_mx[cell] = (float)lm;
        int *oa = occ_am + cell * MAXD;
        memcpy(oa, k, sizeof(int) * MAXD); oa[d] = q.kd; oa[e] = kam;
      }
      occ_n[cell] += (float)(q.n[0] + q.n[1]);
    }
    if (lm >= c->thr) { miss2[R] = 0; st2[R] = kam; }
    else if (++miss2[R] >= c->miss) { run[R] = 0; return; }
    kk[R] += R ? -1 : 1;
    if (abs(kk[R]) > KMAX) { c->edge = 1; run[R] = 0; return; }
    start(R);
  };
  auto settle = [&](int R) { while (run[R] && !ln[R].act[0] && !ln[R].act[1]) finish(R); };
  for (int R = 0; R < 2; R++) {
    if (abs(kk[R]) > KMAX) { c->edge = 1; run[R] = 0; }
    else start(R);
    settle(R);
  }
  while (run[0] || run[1]) {
    int sr[4], ss[4], cap0[4], room[4], tail[4], nl[4], ns = 0;
    for (int R = 0; R < 2; R++)
      if (run[R])
        for (int r = 0; r < 2; r++)
          if (ln[R].act[r]) {
            const line &q = ln[R];
            int rm = r ? q.nxt[1] + KMAX + 1 : KMAX - q.nxt[0] + 1;
            sr[ns] = R; ss[ns] = r; room[ns] = rm; tail[ns] = q.ms[r] > 0;
            cap0[ns] = std::min(rm, q.ms[r] > 0 ? c->miss - q.ms[r] : c->miss);
            nl[ns] = 0; ns++;
          }
    int left = VW;
    for (int ph = 0; ph < 3 && left > 0; ph++) {
      int any = 1;
      while (left > 0 && any) {
        any = 0;
        for (int i = 0; i < ns && left > 0; i++) {
          int cap = ph == 0 ? cap0[i] : (ph == 1 && tail[i]) ? cap0[i] : room[i];
          if (nl[i] < cap) { nl[i]++; left--; any = 1; }
        }
      }
    }
    int kl[VW], lr[VW], l = 0;
    VD xdv, xin;
    for (int i = 0; i < ns; i++) {
      const line &q = ln[sr[i]];
      for (int j = 0; j < nl[i]; j++, l++) {
        kl[l] = ss[i] ? q.nxt[1] - j : q.nxt[0] + j;
        lr[l] = sr[i];
      }
    }
    for (int j = l; j < VW; j++) { kl[j] = kl[0]; lr[j] = lr[0]; }
    for (int j = 0; j < VW; j++) { xdv.v[j] = ln[lr[j]].xd; xin.v[j] = T->e[kl[j] + KMAX]; }
    xv[d + 1] = xdv;
    xv[e + 1] = xin;
    unsigned long long t0 = TICK();
    VD jac = (jv * xdv) * xin;
    VD v = jac * fvpair(c, xv);
    VD noise = (c23 * jac) * NOISE_v;
    c->cv += TICK() - t0;
    c->nbat++;
    c->ndisc += left;
    /* sinc2's rule, point by point, per sub-scan */
    l = 0;
    for (int i = 0; i < ns; i++) {
      line &q = ln[sr[i]];
      int r = ss[i];
      for (int j = 0; j < nl[i]; j++, l++) {
        if (!q.act[r]) { c->ndisc++; continue; }
        int kp = kl[l];
        double vl = v.v[l];
        double tol = c->qtol >= 0 ? c->qtol : -c->qtol * fabs(vl);
        c->nev++;
        if (!(isfinite(vl) && noise.v[l] <= tol)) { k[d] = q.kd; k[e] = kp; vl = quad(c, k); }
        q.buf[r][q.n[r]++] = vl;
        if (fabs(vl) >= c->thr) q.ms[r] = 0;
        else if (++q.ms[r] >= c->miss) q.act[r] = 0;
        q.nxt[r] = kp + (r ? -1 : 1);
      }
      if (q.act[r] && abs(q.nxt[r]) > KMAX) { q.act[r] = 0; c->edge = 1; }
    }
    for (int R = 0; R < 2; R++) settle(R);
  }
  /* the down lines, in order, after the up lines (sinc2's order) */
  for (const dline &b : down) {
    double y = b.s - cmp, t = sum + y;
    cmp = (t - sum) - y; sum = t;
    if (b.m > *mx) { *mx = b.m; memcpy(am, k, sizeof(int) * MAXD); am[d] = b.kd; am[e] = b.kam; }
  }
  for (double v : s2down) c->s2 += v;
  return sum;
}

static double scan(ctx *c, int d, int *k, const int *st, double *mx, int *am) {
  if (d == c->dim - 1) return scan_line(c, k, st, mx, am);
  if (PAIR && d == c->dim - 2) return scan_pair(c, k, st, mx, am);
  double sum = 0, cmp = 0;
  *mx = 0;
  memcpy(am, st, sizeof(int) * MAXD);
  for (int dir = 0; dir < 2; dir++) {
    int st2[MAXD], miss = 0, step = dir ? -1 : 1;
    memcpy(st2, st, sizeof(int) * MAXD);
    for (int kk = dir ? st[d] - 1 : st[d];; kk += step) {
      if (abs(kk) > KMAX) { c->edge = 1; break; }
      k[d] = kk;
      double m;
      int a[MAXD];
      long nev0 = c->nev;
      double s = scan(c, d + 1, k, st2, &m, a);
      double y = s - cmp, t = sum + y;
      cmp = (t - sum) - y; sum = t;
      if (m > *mx) { *mx = m; memcpy(am, a, sizeof(int) * MAXD); }
      if (c->rec && d == 1 && abs(k[0]) < OFF && abs(kk) < OFF) {
        long cell = (long)(k[0] + OFF) * OW + (kk + OFF);
        if (m > occ_mx[cell]) { occ_mx[cell] = (float)m; memcpy(occ_am + cell * MAXD, a, sizeof(int) * MAXD); }
        occ_n[cell] += (float)(c->nev - nev0);
      }
      if (m >= c->thr) { miss = 0; for (int i = d + 1; i < c->dim; i++) st2[i] = a[i]; }
      else if (++miss >= c->miss) break;
    }
  }
  return sum;
}

/* the coarse pass in parallel, with the result of scan(): at levels d < depth the two directions
   (up from st[d], down from st[d]-1) are independent in sinc2 (each starts from st), so they run
   as two OpenMP tasks; their slab sums, maxima and argmaxima are kept and combined in sinc2's
   order (up, then down; Kahan).  The occupancy cells (k0,k1) are each written by one slab.
   Only the sum over the even sublattice (c->s2, not used from the coarse pass) is added in
   another order. */
struct slab { double s, m; std::array<int, MAXD> a; };
static double scan_par(ctx *c, int d, int *k, const int *st, double *mx, int *am, int depth) {
  if (depth <= 0 || d >= c->dim - 2) return scan(c, d, k, st, mx, am);
  std::vector<slab> R[2];
  ctx C[2];
  for (int dir = 0; dir < 2; dir++) {
#pragma omp task default(shared) firstprivate(dir)
    {
      ctx *cd = &C[dir];
      *cd = *c;
      cd->nev = cd->nq = cd->nbad = cd->ndisc = cd->nbat = 0;
      cd->badv = cd->bada = cd->badn = 0;
      cd->cv = cd->cq = 0;
      cd->s2 = 0;
      cd->edge = 0;
      int kd[MAXD], st2[MAXD], miss = 0, step = dir ? -1 : 1;
      memcpy(kd, k, sizeof(int) * MAXD);
      memcpy(st2, st, sizeof(int) * MAXD);
      for (int kk = dir ? st[d] - 1 : st[d];; kk += step) {
        if (abs(kk) > KMAX) { cd->edge = 1; break; }
        kd[d] = kk;
        slab b;
        long nev0 = cd->nev;
        b.s = scan_par(cd, d + 1, kd, st2, &b.m, b.a.data(), depth - 1);
        if (cd->rec && d == 1 && abs(kd[0]) < OFF && abs(kk) < OFF) {
          long cell = (long)(kd[0] + OFF) * OW + (kk + OFF);
          if (b.m > occ_mx[cell]) { occ_mx[cell] = (float)b.m; memcpy(occ_am + cell * MAXD, b.a.data(), sizeof(int) * MAXD); }
          occ_n[cell] += (float)(cd->nev - nev0);
        }
        R[dir].push_back(b);
        if (b.m >= cd->thr) { miss = 0; for (int i = d + 1; i < cd->dim; i++) st2[i] = b.a[i]; }
        else if (++miss >= cd->miss) break;
      }
    }
  }
#pragma omp taskwait
  double sum = 0, cmp = 0;
  *mx = 0;
  memcpy(am, st, sizeof(int) * MAXD);
  for (int dir = 0; dir < 2; dir++) {
    ctx_add(c, &C[dir]);
    for (const slab &b : R[dir]) {
      double y = b.s - cmp, t = sum + y;
      cmp = (t - sum) - y; sum = t;
      if (b.m > *mx) { *mx = b.m; memcpy(am, b.a.data(), sizeof(int) * MAXD); }
    }
  }
  return sum;
}

/* coordinate ascent on the lattice of step h from k = 0 */
static double climb(ctx *c, int *k) {
  memset(k, 0, sizeof(int) * MAXD);
  double best = fabs(summand(c, k));
  for (int it = 0; it < 10000; it++) {
    int moved = 0;
    for (int i = 0; i < c->dim; i++)
      for (int s = -1; s <= 1; s += 2) {
        k[i] += s;
        double v = fabs(summand(c, k));
        if (v > best) { best = v; moved = 1; }
        else k[i] -= s;
      }
    if (!moved) break;
  }
  return best;
}

struct result {
  double S, S2, mx;
  long nev, nq, nbad, ndisc, nbat;
  double badv, bada, badn; /* fine pass: the points beyond quad, in S units */
  long nbadf;
  int edge;
  double busy, cv, cq, idle;  /* fine pass, core-seconds: busy, vector integrand, quad; idle fraction */
  double tcoarse;             /* wall time of the climb and the coarse pass */
  long ntask;
};
static double TSC; /* rdtsc ticks per second */

static result run(fund_t fd, funq_t fq, funv_t fv, int dim, const point *P, int pair, double h, double eps, int miss,
                  const Tab *Tf, const Tab *Tc, int verbose) {
  result R;
  memset(&R, 0, sizeof(R));
  int k[MAXD] = {0}, am[MAXD], st[MAXD];
  double w0 = omp_get_wtime();
  /* coarse pass, step 4h (its lattice is a sublattice of the fine one) */
  ctx cc;
  ctx_init(&cc, fd, fq, fv, dim, 4 * h, P, pair, 0, CMISS > 0 ? CMISS : miss, -1e-8, Tc);
  double mx = climb(&cc, st);
  if (verbose) {
    fprintf(stderr, "  climb: max %.3e at k =", mx);
    for (int i = 0; i < dim; i++) fprintf(stderr, " %d", st[i]);
    fprintf(stderr, " (nev %ld, quad %ld, beyond quad %ld)\n", cc.nev, cc.nq, cc.nbad);
  }
  cc.thr = eps * mx * 1e-3;
  cc.qtol = 0.1 * cc.thr; /* the coarse pass only needs to know what is above its threshold */
  if (dim >= 3) {
    for (long n = 0; n < (long)OW * OW; n++) occ_mx[n] = occ_n[n] = 0;
    cc.rec = 1;
  }
  double m;
  int depth = CDEPTH >= 0 ? CDEPTH : dim - 2;
  if (depth > 0 && dim >= 3) {
    int nt = CTHREADS > 0 ? std::min(CTHREADS, omp_get_max_threads()) : omp_get_max_threads();
#pragma omp parallel num_threads(nt)
#pragma omp single
    scan_par(&cc, 0, k, st, &m, am, depth);
  } else
    scan(&cc, 0, k, st, &m, am);
  if (m > mx) mx = m;
  if (verbose) {
    fprintf(stderr, "  coarse max %.3e at u =", m);
    for (int i = 0; i < dim; i++) fprintf(stderr, " %.1f", am[i] * 4 * h);
    fprintf(stderr, "  (coarse nev %ld, quad %ld, beyond quad %ld, %.2f s)\n", cc.nev, cc.nq, cc.nbad,
            omp_get_wtime() - w0);
  }
  R.mx = mx;
  R.nev += cc.nev; R.nq += cc.nq; R.nbad += cc.nbad; R.ndisc += cc.ndisc; R.nbat += cc.nbat;
  R.tcoarse = omp_get_wtime() - w0;
  if (COARSE_ONLY) return R;
  double thr = eps * mx;
  /* fine pass */
  if (dim <= 2) {
    double w1 = omp_get_wtime();
    ctx c;
    ctx_init(&c, fd, fq, fv, dim, h, P, pair, thr, miss, 1e-3 * thr, Tf);
    for (int i = 0; i < dim; i++) st[i] = 4 * am[i];
    R.S = scan(&c, 0, k, st, &m, am) * pow(h, dim);
    R.S2 = c.s2 * pow(2 * h, dim);
    R.nev += c.nev; R.nq += c.nq; R.nbad += c.nbad; R.ndisc += c.ndisc; R.nbat += c.nbat;
    R.nbadf = c.nbad;
    R.badv = c.badv * pow(h, dim); R.bada = c.bada * pow(h, dim); R.badn = c.badn * pow(h, dim);
    R.edge = c.edge > 0;
    R.cv += c.cv / TSC; R.cq += c.cq / TSC;
    R.busy += omp_get_wtime() - w1;
    return R;
  }
  /* tasks: fine (k0,k1) within one coarse cell of an occupied coarse cell */
  int K0lo = OFF, K0hi = -OFF, K1lo = OFF, K1hi = -OFF;
  double othr = eps * mx * 1e-3;
  for (int a = -OFF + 1; a < OFF; a++)
    for (int b = -OFF + 1; b < OFF; b++)
      if (occ_mx[(long)(a + OFF) * OW + b + OFF] > othr) {
        if (a < K0lo) K0lo = a;
        if (a > K0hi) K0hi = a;
        if (b < K1lo) K1lo = b;
        if (b > K1hi) K1hi = b;
      }
  long n0 = 4 * (K0hi - K0lo + 2) + 1, n1 = 4 * (K1hi - K1lo + 2) + 1;
  long ntask = n0 * n1;
  double *ts = (double *)calloc(ntask, sizeof(double)), *ts2 = (double *)calloc(ntask, sizeof(double));
  /* the tasks with an occupied neighbour cell, largest first */
  std::vector<long> tl, tbc;
  std::vector<float> tw;
  for (long t = 0; t < ntask; t++) {
    int k0 = 4 * (K0lo - 1) + (int)(t / n1), k1 = 4 * (K1lo - 1) + (int)(t % n1);
    int A = (int)floor(k0 / 4.0 + 0.5), B = (int)floor(k1 / 4.0 + 0.5);
    double best = 0;
    long bc = -1;
    for (int da = -1; da <= 1; da++)
      for (int db = -1; db <= 1; db++) {
        int a = A + da, b = B + db;
        if (abs(a) >= OFF || abs(b) >= OFF) continue;
        long cell = (long)(a + OFF) * OW + b + OFF;
        if (occ_mx[cell] > best) { best = occ_mx[cell]; bc = cell; }
      }
    if (best <= othr) continue;
    tl.push_back(t);
    tbc.push_back(bc);
    tw.push_back(occ_n[bc]);
  }
  std::vector<long> ord(tl.size());
  for (size_t i = 0; i < ord.size(); i++) ord[i] = i;
  std::stable_sort(ord.begin(), ord.end(), [&](long a, long b) { return tw[a] > tw[b]; });
  long nev = 0, nq = 0, nbad = 0, ndisc = 0, nbat = 0;
  double badv = 0, bada = 0, badn = 0;
  unsigned long long cbusy = 0, cv = 0, cq = 0;
  int edge = 0;
  double w1 = omp_get_wtime();
#pragma omp parallel reduction(+ : nev, nq, nbad, ndisc, nbat, cbusy, cv, cq, badv, bada, badn) reduction(| : edge)
  {
    unsigned long long b0 = __rdtsc();
#pragma omp for schedule(dynamic, 1) nowait
    for (long n = 0; n < (long)ord.size(); n++) {
      long t = tl[ord[n]], bc = tbc[ord[n]];
      int k0 = 4 * (K0lo - 1) + (int)(t / n1), k1 = 4 * (K1lo - 1) + (int)(t % n1);
      ctx c;
      ctx_init(&c, fd, fq, fv, dim, h, P, pair, thr, miss, 1e-3 * thr, Tf);
      int kk[MAXD] = {0}, s2[MAXD] = {0}, a2[MAXD];
      kk[0] = k0; kk[1] = k1;
      for (int i = 2; i < dim; i++) s2[i] = 4 * occ_am[bc * MAXD + i];
      double mm;
      ts[t] = scan(&c, 2, kk, s2, &mm, a2);
      ts2[t] = c.s2;
      nev += c.nev; nq += c.nq; nbad += c.nbad; ndisc += c.ndisc; nbat += c.nbat;
      badv += c.badv; bada += c.bada; badn += c.badn;
      cv += c.cv; cq += c.cq;
      edge |= c.edge > 0;
    }
    cbusy += __rdtsc() - b0;
  }
  double wf = omp_get_wtime() - w1;
  double S = 0, S2 = 0, cs = 0, cs2 = 0;
  for (long t = 0; t < ntask; t++) {
    double y = ts[t] - cs, u = S + y; cs = (u - S) - y; S = u;
    y = ts2[t] - cs2; u = S2 + y; cs2 = (u - S2) - y; S2 = u;
  }
  free(ts); free(ts2);
  R.S = S * pow(h, dim);
  R.S2 = S2 * pow(2 * h, dim);
  R.nev += nev; R.nq += nq; R.nbad += nbad; R.ndisc += ndisc; R.nbat += nbat;
  R.nbadf = nbad;
  R.badv = badv * pow(h, dim); R.bada = bada * pow(h, dim); R.badn = badn * pow(h, dim);
  R.edge = edge;
  R.busy += cbusy / TSC; R.cv += cv / TSC; R.cq += cq / TSC;
  R.idle = 1 - cbusy / TSC / (wf * omp_get_max_threads());
  R.ntask = (long)tl.size();
  if (verbose) fprintf(stderr, "  tasks %ld of %ld (K0 %d..%d, K1 %d..%d)\n", R.ntask, ntask, K0lo, K0hi, K1lo, K1hi);
  return R;
}

/* the diagram's name: the photons lettered A, B, D, E, ... (C is the Coulomb vertex) in the
   order of their first vertex; the alphabetically first of the word and its mirror image */
static void name_of(const char *w, char *out) {
  static const char P[] = "ABDEFGHI";
  int n = strlen(w);
  char s[2][64];
  for (int r = 0; r < 2; r++) {
    char map[26] = {0};
    int next = 0;
    for (int i = 0; i < n; i++) {
      char c = w[r ? n - 1 - i : i];
      if (c >= 'a' && c <= 'z') {
        if (!map[c - 'a']) map[c - 'a'] = P[next++];
        c = map[c - 'a'];
      }
      s[r][i] = c;
    }
    s[r][n] = 0;
  }
  strcpy(out, strcmp(s[0], s[1]) <= 0 ? s[0] : s[1]);
}

int main(int argc, char **argv) {
  int nd = 0, dl[256], miss = 3, verbose = 0, single = 0, fromstdin = 0;
  double h = 0.5, eps = 1e-12, dist = 0;
  int np = 0;
  static point pts[1024];
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "-h")) h = atof(argv[++i]);
    else if (!strcmp(argv[i], "-e")) eps = atof(argv[++i]);
    else if (!strcmp(argv[i], "-m")) miss = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-u")) dist = atof(argv[++i]);
    else if (!strcmp(argv[i], "-v")) verbose = VERB = 1;
    else if (!strcmp(argv[i], "-1")) single = 1;
    else if (!strcmp(argv[i], "-s")) fromstdin = 1;
    else if (!strcmp(argv[i], "-c")) CDEPTH = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-C")) COARSE_ONLY = 1;
    else if (!strcmp(argv[i], "-p")) PAIR = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-j")) CTHREADS = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-Q")) QREL = atof(argv[++i]);
    else if (!strcmp(argv[i], "-M")) CMISS = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-d")) {
      char *s = strdup(argv[++i]), *tok = strtok(s, ",");
      while (tok) { dl[nd++] = atoi(tok); tok = strtok(NULL, ","); }
    } else if (!strcmp(argv[i], "-P")) {
      char *s = strdup(argv[++i]), *tok = strtok(s, ":");
      while (tok) {
        double a, b, c;
        if (sscanf(tok, "%lf,%lf,%lf", &a, &b, &c) != 3) { fprintf(stderr, "bad point %s\n", tok); return 1; }
        set_point3(&pts[np++], a, b, c);
        tok = strtok(NULL, ":");
      }
    } else if (!strcmp(argv[i], "-z")) {
      char *s = strdup(argv[++i]), *tok = strtok(s, ",");
      while (tok) { set_point2(&pts[np++], atof(tok)); tok = strtok(NULL, ","); }
    } else if (!strcmp(argv[i], "-t")) {
      double t0, t1, dt;
      sscanf(argv[++i], "%lf:%lf:%lf", &t0, &t1, &dt);
      for (int n = 0; t0 + n * dt <= t1 + 1e-9; n++) set_point2(&pts[np++], exp(t0 + n * dt));
    } else if (!strcmp(argv[i], "-T")) { /* explicit t values */
      char *s = strdup(argv[++i]), *tok = strtok(s, ",");
      while (tok) { set_point2(&pts[np++], exp(atof(tok))); tok = strtok(NULL, ","); }
    } else { fprintf(stderr, "unknown option %s\n", argv[i]); return 1; }
  }
  if (fromstdin) {
    double a, b, c;
    while (np < 1024 && scanf("%lf %lf %lf", &a, &b, &c) == 3) set_point3(&pts[np++], a, b, c);
  }
  if (dist > 0) miss = (int)ceil(dist / h - 1e-9);
  if (PAIR < 0) PAIR = NPH >= 3;
  fund_t *Dd = (fund_t *)DIAG_d;
  funq_t *Dq = (funq_t *)DIAG_q;
  funv_t *Dv = (funv_t *)DIAG_v;
  if (nd == 0) for (int i = 0; i < NDIAG; i++) dl[nd++] = i;
  for (int n = 0; n < nd; n++)
    if (dl[n] < 0 || dl[n] >= NDIAG || DIM[dl[n]] > MAXD) { fprintf(stderr, "bad diagram %d\n", dl[n]); return 1; }
  { /* rdtsc ticks per second */
    double a = omp_get_wtime();
    unsigned long long r0 = __rdtsc();
    while (omp_get_wtime() - a < 0.2) {}
    TSC = (__rdtsc() - r0) / (omp_get_wtime() - a);
  }
  occ_mx = (float *)malloc(sizeof(float) * OW * OW);
  occ_n = (float *)malloc(sizeof(float) * OW * OW);
  occ_am = (int *)malloc(sizeof(int) * OW * OW * MAXD);
  Tab Tf, Tc;
  tab_init(&Tf, h);
  tab_init(&Tc, 4 * h);
  printf("# sincvec3 nph=%d nC=%d h=%g eps=%g miss=%d threads=%d VW=%d pair=%d%s", NPH, NCOUL, h, eps, miss,
         omp_get_max_threads(), VW, PAIR, single ? " single (no mirror partner)" : "");
  if (QREL > 0) printf(" quad-rel=%g", QREL);
  if (CMISS > 0) printf(" coarse-miss=%d", CMISS);
  printf("\n");
  if (NCOUL == 3) printf("# k1 k2 c diag word mult h S(h) S(2h) nev max edge seconds nquad nbad ndisc name\n");
  else printf("# t z diag word h S(h) S(2h) nev max edge seconds nquad nbad ndisc name\n");
  for (int ip = 0; ip < np; ip++) {
    const point *P = &pts[ip];
    for (int n = 0; n < nd; n++) {
      int i = dl[n];
      int pair = 0;
      if (!single && MULT[i] == 2) pair = (NCOUL == 2 || P->k1 == P->k2) ? 2 : 1;
      double t0 = omp_get_wtime();
      result R = run(Dd[i], Dq[i], Dv[i], DIM[i], P, pair, h, eps, miss, &Tf, &Tc, verbose);
      double sec = omp_get_wtime() - t0;
      char name[64];
      name_of(WORD[i], name);
      if (NCOUL == 3)
        printf("%.15g %.15g %.15g %d %s %d %g %.17g %.17g %ld %.3e %d %.1f %ld %ld %ld %s\n", P->k1, P->k2, P->c, i,
               WORD[i], single ? 1 : MULT[i], h, R.S, R.S2, R.nev, R.mx, R.edge, sec, R.nq, R.nbad, R.ndisc, name);
      else
        printf("%.15g %.15g %d %s %g %.17g %.17g %ld %.3e %d %.1f %ld %ld %ld %s\n", log(P->z), P->z, i, WORD[i], h,
               R.S, R.S2, R.nev, R.mx, R.edge, sec, R.nq, R.nbad, R.ndisc, name);
      fflush(stdout);
      double b = R.busy > 0 ? R.busy : 1;
      fprintf(stderr, "PROF %s h=%g: %.1f s (coarse %.1f s), %.3g points/s; fine pass: busy %.1f core-s", name,
              h, sec, R.tcoarse, R.nev / sec, R.busy);
#ifdef PROF
      fprintf(stderr, ", integrand %.3f, quad %.3f, scan %.3f", R.cv / b, R.cq / b, 1 - (R.cv + R.cq) / b);
#endif
      (void)b;
      fprintf(stderr, ", idle %.3f; lanes used %.3f; tasks %ld", R.idle,
              R.nbat ? (double)(R.nbat * VW - R.ndisc) / (R.nbat * VW) : 1.0, R.ntask);
      fprintf(stderr, "; beyond quad (fine): %ld, sum %.6e, sum|.| %.6e, noise %.3e\n", R.nbadf, R.badv, R.bada,
              R.badn);
    }
  }
  return 0;
}
