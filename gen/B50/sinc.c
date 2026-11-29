/* sinc.c -- Sinc (trapezoidal) lattice sums of the Volkov-subtracted electron factor,
   any dimension, with pruning (sincFeyn, papers/2611.11292).

   For diagram D with classes x[0..dim] (x[0] = 1, Cheng-Wu) and u_i = ln x_i on the lattice
   u = k h, the integral is  h^dim sum_k  prod_i x_i  f(x, z).

   The summand is significant on a region R = { |s| > eps max|s| } of the lattice, roughly a
   polytope in u.  It is found by recursive scans: along each coordinate, starting from the
   argmax of the previous slab, outward until MISS consecutive slabs have no point above the
   threshold.  A coarse pass (step 4h) gives the maximum and the support in the first two
   coordinates; the fine pass runs one task per (k0,k1) column near that support (OpenMP),
   each a recursive scan of the remaining coordinates.  The sum over the even sublattice gives
   the step-2h result at no cost: |S(h) - S(2h)| estimates the error of S(2h); the error of
   S(h) is about its square (relative), since the error falls as exp(-c/h).

   usage: sinc -n nph [-d i,j,..] (-z z1,z2,.. | -t t0:t1:dt | -T t1,t2,..) [-h h] [-e eps] [-m miss] [-v]
   (nph = 3: one diagram per binary, from a header of `gen.py 3 --diag NAME`, built with
   -DINTEGRANDS3='"integrands3_NAME.h"'; diag is then the index in that header)
   output per diagram and z:  t z diag word h S(h) S(2h) nev max edge seconds nquad nbad name
   (word: the code word of diagrams.py; name: the name of the catalog B50/doc/B50_diagrams.pdf) */
#include <math.h>
#include <omp.h>
#include <quadmath.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* thread-local diagnostics written by the generated integrands */
static _Thread_local double LGCHK;   /* sum of the Gamma(0) coefficients (must vanish) */
static _Thread_local int BADJ;       /* contraction beyond Dexp = 0 (must not happen) */
static _Thread_local double NOISE;   /* |prefactor| * sum of |terms|: round-off scale */

/* the integrands, once in double and once in __float128 */
#define REAL double
#define FN(n) n##_d
#define LOG log
#define FABS fabs
#include "wrap.h"
#undef REAL
#undef FN
#undef LOG
#undef FABS
#define REAL __float128
#define FN(n) n##_q
#define LOG logq
#define FABS fabsq
#include "wrap.h"
#undef REAL
#undef FN
#undef LOG
#undef FABS

#define MAXD 10
#define KMAX 4000
typedef double (*fund_t)(const double *, double);
typedef __float128 (*funq_t)(const __float128 *, __float128);
typedef struct {
  fund_t fd; funq_t fq; int dim; double h; double z; double thr; int miss;
  long nev; double edge;  /* edge: a scan reached |k| = KMAX */
  double s2;              /* sum over the even sublattice (k_i all even) */
  int rec;                /* record the (k0,k1) occupancy (coarse pass) */
  double qtol;            /* recompute in quad if the double round-off exceeds this (absolute);
                             qtol < 0: relative to |summand| */
  long nq, nbad;          /* points done in quad; points beyond quad */
} ctx;

/* occupancy of the coarse pass in (K0,K1): max and argmax of the remaining coordinates */
#define OFF 600
#define OW (2 * OFF + 1)
static float *occ_mx;
static int *occ_am;  /* OW*OW*MAXD */

static int VERB = 0;
static double summand(ctx *c, const int *k) {
  double x[MAXD + 1], jac = 1;
  x[0] = 1;
  for (int i = 0; i < c->dim; i++) { x[i + 1] = exp(k[i] * c->h); jac *= x[i + 1]; }
  c->nev++;
  if (VERB && (c->nev % 1000000) == 0) {
    fprintf(stderr, "    [nev %ld nq %ld nbad %ld at k =", c->nev, c->nq, c->nbad);
    for (int i = 0; i < c->dim; i++) fprintf(stderr, " %d", k[i]);
    fprintf(stderr, "]\n");
  }
  double v = jac * c->fd(x, c->z);
  double noise = 2.3e-16 * jac * NOISE;
  double tol = c->qtol >= 0 ? c->qtol : -c->qtol * fabs(v);
  if (isfinite(v) && noise <= tol) return v;
  __float128 xq[MAXD + 1], jq = 1;
  xq[0] = 1;
  for (int i = 0; i < c->dim; i++) { xq[i + 1] = expq((__float128)k[i] * (__float128)c->h); jq *= xq[i + 1]; }
  c->nq++;
  __float128 vq = jq * c->fq(xq, (__float128)c->z);
  v = (double)vq;
  noise = 2e-34 * (double)jq * NOISE;
  tol = c->qtol >= 0 ? c->qtol : -c->qtol * fabs(v);
  if (!isfinite(v) || noise > tol) { c->nbad++; return 0; }
  return v;
}

static double scan(ctx *c, int d, int *k, const int *st, double *mx, int *am) {
  if (d == c->dim) {
    double v = summand(c, k);
    *mx = fabs(v);
    memcpy(am, k, sizeof(int) * MAXD);
    int even = 1;
    for (int i = 0; i < c->dim; i++) if (k[i] & 1) { even = 0; break; }
    if (even) c->s2 += v;
    return v;
  }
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
      double s = scan(c, d + 1, k, st2, &m, a);
      double y = s - cmp, t = sum + y;
      cmp = (t - sum) - y; sum = t;
      if (m > *mx) { *mx = m; memcpy(am, a, sizeof(int) * MAXD); }
      if (c->rec && d == 1 && abs(k[0]) < OFF && abs(kk) < OFF) {
        long cell = (long)(k[0] + OFF) * OW + (kk + OFF);
        if (m > occ_mx[cell]) { occ_mx[cell] = (float)m; memcpy(occ_am + cell * MAXD, a, sizeof(int) * MAXD); }
      }
      if (m >= c->thr) { miss = 0; for (int i = d + 1; i < c->dim; i++) st2[i] = a[i]; }
      else if (++miss >= c->miss) break;
    }
  }
  return sum;
}

/* coordinate ascent on the lattice of step h from k = 0 */
static double climb(ctx *c, int *k) {
  int am[MAXD];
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
  (void)am;
  return best;
}

typedef struct { double S, S2, mx; long nev, nq, nbad; int edge; } result;

static result run(fund_t fd, funq_t fq, int dim, double z, double h, double eps, int miss, int verbose) {
  result R = {0, 0, 0, 0, 0, 0, 0};
  int k[MAXD] = {0}, am[MAXD], st[MAXD];
  /* coarse pass, step 4h (its lattice is a sublattice of the fine one) */
  ctx cc = {fd, fq, dim, 4 * h, z, 0, miss, 0, 0, 0, 0, -1e-8, 0, 0};
  double mx = climb(&cc, st);
  if (verbose) {
    fprintf(stderr, "  climb: max %.3e at k =", mx);
    for (int i = 0; i < dim; i++) fprintf(stderr, " %d", st[i]);
    fprintf(stderr, " (nev %ld, quad %ld, beyond quad %ld)\n", cc.nev, cc.nq, cc.nbad);
  }
  cc.thr = eps * mx * 1e-3;
  cc.qtol = 0.1 * cc.thr;   /* the coarse pass only needs to know what is above its threshold */
  if (dim >= 3) {
    for (long n = 0; n < (long)OW * OW; n++) occ_mx[n] = 0;
    cc.rec = 1;
  }
  double m;
  scan(&cc, 0, k, st, &m, am);
  if (m > mx) mx = m;
  if (verbose) {
    fprintf(stderr, "  coarse max %.3e at u =", m);
    for (int i = 0; i < dim; i++) fprintf(stderr, " %.1f", am[i] * 4 * h);
    fprintf(stderr, "  (coarse nev %ld, quad %ld, beyond quad %ld)\n", cc.nev, cc.nq, cc.nbad);
  }
  R.mx = mx;
  R.nev += cc.nev; R.nq += cc.nq; R.nbad += cc.nbad;
  double thr = eps * mx;
  /* fine pass */
  if (dim <= 2) {
    ctx c = {fd, fq, dim, h, z, thr, miss, 0, 0, 0, 0, 1e-3 * thr, 0, 0};
    for (int i = 0; i < dim; i++) st[i] = 4 * am[i];
    R.S = scan(&c, 0, k, st, &m, am) * pow(h, dim);
    R.S2 = c.s2 * pow(2 * h, dim);
    R.nev += c.nev; R.nq += c.nq; R.nbad += c.nbad;
    R.edge = c.edge > 0;
    return R;
  }
  /* tasks: fine (k0,k1) within one coarse cell of an occupied coarse cell */
  int K0lo = OFF, K0hi = -OFF, K1lo = OFF, K1hi = -OFF;
  double othr = eps * mx * 1e-3;
  for (int a = -OFF + 1; a < OFF; a++)
    for (int b = -OFF + 1; b < OFF; b++)
      if (occ_mx[(long)(a + OFF) * OW + b + OFF] > othr) {
        if (a < K0lo) K0lo = a; if (a > K0hi) K0hi = a;
        if (b < K1lo) K1lo = b; if (b > K1hi) K1hi = b;
      }
  long n0 = 4 * (K0hi - K0lo + 2) + 1, n1 = 4 * (K1hi - K1lo + 2) + 1;
  long ntask = n0 * n1;
  double *ts = calloc(ntask, sizeof(double)), *ts2 = calloc(ntask, sizeof(double));
  long nev = 0, nq = 0, nbad = 0;
  int edge = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : nev, nq, nbad) reduction(| : edge)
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
    ctx c = {fd, fq, dim, h, z, thr, miss, 0, 0, 0, 0, 1e-3 * thr, 0, 0};
    int kk[MAXD] = {0}, s2[MAXD] = {0}, a2[MAXD];
    kk[0] = k0; kk[1] = k1;
    for (int i = 2; i < dim; i++) s2[i] = 4 * occ_am[bc * MAXD + i];
    double mm;
    ts[t] = scan(&c, 2, kk, s2, &mm, a2);
    ts2[t] = c.s2;
    nev += c.nev; nq += c.nq; nbad += c.nbad;
    edge |= c.edge > 0;
  }
  double S = 0, S2 = 0, cs = 0, cs2 = 0;
  for (long t = 0; t < ntask; t++) {
    double y = ts[t] - cs, u = S + y; cs = (u - S) - y; S = u;
    y = ts2[t] - cs2; u = S2 + y; cs2 = (u - S2) - y; S2 = u;
  }
  free(ts); free(ts2);
  R.S = S * pow(h, dim);
  R.S2 = S2 * pow(2 * h, dim);
  R.nev += nev; R.nq += nq; R.nbad += nbad;
  R.edge = edge;
  if (verbose) fprintf(stderr, "  tasks %ld (K0 %d..%d, K1 %d..%d)\n", ntask, K0lo, K0hi, K1lo, K1hi);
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
  int nph = 1, nd = 0, dl[64], miss = 3, verbose = 0;
  double h = 0.5, eps = 1e-12;
  int nz = 0;
  static double tv[4096];
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "-n")) nph = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-h")) h = atof(argv[++i]);
    else if (!strcmp(argv[i], "-e")) eps = atof(argv[++i]);
    else if (!strcmp(argv[i], "-m")) miss = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-v")) verbose = VERB = 1;
    else if (!strcmp(argv[i], "-d")) {
      char *s = strdup(argv[++i]), *tok = strtok(s, ",");
      while (tok) { dl[nd++] = atoi(tok); tok = strtok(NULL, ","); }
    } else if (!strcmp(argv[i], "-z")) {
      char *s = strdup(argv[++i]), *tok = strtok(s, ",");
      while (tok) { tv[nz++] = log(atof(tok)); tok = strtok(NULL, ","); }
    } else if (!strcmp(argv[i], "-t")) {
      double t0, t1, dt;
      sscanf(argv[++i], "%lf:%lf:%lf", &t0, &t1, &dt);
      for (int n = 0; t0 + n * dt <= t1 + 1e-9; n++) tv[nz++] = t0 + n * dt;
    } else if (!strcmp(argv[i], "-T")) {  /* explicit t values */
      char *s = strdup(argv[++i]), *tok = strtok(s, ",");
      while (tok) { tv[nz++] = atof(tok); tok = strtok(NULL, ","); }
    }
  }
  int ndiag = 0;
  fund_t *Dd = 0;
  funq_t *Dq = 0;
  const int *DIM = 0;
  const char **W = 0;
  if (nph == 1) { ndiag = NDIAG1; Dd = (fund_t *)DIAG1_d; Dq = (funq_t *)DIAG1_q; DIM = DIM1; W = WORD1; }
#ifdef TWO
  else if (nph == 2) { ndiag = NDIAG2; Dd = (fund_t *)DIAG2_d; Dq = (funq_t *)DIAG2_q; DIM = DIM2; W = WORD2; }
#endif
#ifdef INTEGRANDS3
  else if (nph == 3) { ndiag = NDIAG3; Dd = (fund_t *)DIAG3_d; Dq = (funq_t *)DIAG3_q; DIM = DIM3; W = WORD3; }
#endif
  if (!Dd) { fprintf(stderr, "nph=%d not compiled in\n", nph); return 1; }
  if (nd == 0) for (int i = 0; i < ndiag; i++) dl[nd++] = i;
  occ_mx = malloc(sizeof(float) * OW * OW);
  occ_am = malloc(sizeof(int) * OW * OW * MAXD);
  printf("# sinc nph=%d h=%g eps=%g miss=%d threads=%d\n", nph, h, eps, miss, omp_get_max_threads());
  printf("# t z diag word h S(h) S(2h) nev max edge seconds nquad nbad name\n");
  for (int iz = 0; iz < nz; iz++) {
    double t = tv[iz], z = exp(t);
    for (int n = 0; n < nd; n++) {
      int i = dl[n];
      double t0 = omp_get_wtime();
      result R = run(Dd[i], Dq[i], DIM[i], z, h, eps, miss, verbose);
      char name[64];
      name_of(W[i], name);
      printf("%.15g %.15g %d %s %g %.17g %.17g %ld %.3e %d %.1f %ld %ld %s\n", t, z, i, W[i], h, R.S, R.S2,
             R.nev, R.mx, R.edge, omp_get_wtime() - t0, R.nq, R.nbad, name);
      fflush(stdout);
    }
  }
  return 0;
}
