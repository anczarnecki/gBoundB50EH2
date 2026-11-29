/* sinc3.c -- Sinc (trapezoidal) lattice sums of the Volkov-subtracted forward amplitude with nC
   Coulomb vertices (B60/gen.py), any dimension, with pruning.  This is VolkovC50/B50/sinc.c
   (sinc2) with the kinematics of HARD/a3.c: nC = 3 points (k1, k2, c); nC = 2 points z = q^2
   (B50's tau, for the tests).  The lattice, the pruning, the coarse pass and the quad fallback
   are sinc2's, unchanged.

   For diagram D with classes x[0..dim] (x[0] = 1, Cheng-Wu) and u_i = ln x_i on the lattice
   u = k h, the integral is  h^dim sum_k  prod_i x_i  f(x, kin).
   Mirror pairs (MULT = 2): the summand is f(x, K1, K2) + f(x, K2, K1), i.e. the pair's value
   (nC = 2, or k1 = k2: 2 f).  -1: the word alone (f at the given point; mirror tests).

   The summand is significant on a region R = { |s| > eps max|s| } of the lattice, roughly a
   polytope in u.  It is found by recursive scans: along each coordinate, starting from the
   argmax of the previous slab, outward until MISS consecutive slabs have no point above the
   threshold.  A coarse pass (step 4h) gives the maximum and the support in the first two
   coordinates; the fine pass runs one task per (k0,k1) column near that support (OpenMP),
   each a recursive scan of the remaining coordinates.  The sum over the even sublattice gives
   the step-2h result at no cost: |S(h) - S(2h)| estimates the error of S(2h).

   build (helios):  gcc -O2 -march=znver4 -fopenmp -DINTEGRANDS='"integrands3_2_X.h"' -o sinc3_X sinc3.c -lquadmath -lm
   build (local, double only, no OpenMP):  cc -O2 -DNOQUAD -DINTEGRANDS='"..."' -o sinc3_X sinc3.c -lm
   usage: sinc3 [-d i,j,..] (-P k1,k2,c[:k1,k2,c..] | -s | -z z1,.. | -t t0:t1:dt | -T t1,..)
                [-h h] [-e eps] [-m miss | -u dist] [-1] [-v]
     -P / -s: nC = 3 points on the command line / as lines "k1 k2 c" on stdin;
     -z / -t / -T: nC = 2 points z = q^2 / t = ln z (B50's options);
     -u dist: miss = ceil(dist/h) (SincVec's option: the pruning margin as a distance in u).
   output per diagram and point:
     nC = 3:  k1 k2 c diag word mult h S(h) S(2h) nev max edge seconds nquad nbad name
     nC = 2:  t z diag word h S(h) S(2h) nev max edge seconds nquad nbad name   (B50's columns)
   S is in units of (alpha/4pi)^nph and includes the mirror partner (unless -1). */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
static double wtime(void) { return omp_get_wtime(); }
static int nthreads(void) { return omp_get_max_threads(); }
#else
#include <time.h>
static double wtime(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static int nthreads(void) { return 1; }
#endif

/* thread-local diagnostics written by the generated integrands */
static _Thread_local double LGCHK;   /* sum of the Gamma(0) coefficients (must vanish) */
static _Thread_local int BADJ;       /* contraction beyond Dexp = 0 (must not happen) */
static _Thread_local double NOISE;   /* |prefactor| * sum of |terms|: round-off scale */

#ifndef INTEGRANDS
#error "build with -DINTEGRANDS='\"integrands<nC>_<nph>[_words].h\"' (gen.py)"
#endif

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
#ifndef NOQUAD
#include <quadmath.h>
typedef __float128 QREAL;
#define REAL __float128
#define FN(n) n##_q
#define LOG logq
#define FABS fabsq
#include "wrap.h"
#undef REAL
#undef FN
#undef LOG
#undef FABS
#endif

#define MAXD 10
#define KMAX 4000
typedef double (*fund_t)(const double *, const double *);
#ifndef NOQUAD
typedef __float128 (*funq_t)(const __float128 *, const __float128 *);
#else
typedef void *funq_t;
#endif

/* a kinematic point: kin = {z1, z2, z12, w} at the point and at its mirror image */
typedef struct {
  double k1, k2, c, z;   /* nC = 3: k1 k2 c; nC = 2: z */
  double kd[2][4];
#ifndef NOQUAD
  __float128 kq[2][4];
#endif
} point;

static void set_point3(point *P, double k1, double k2, double c) {
  P->k1 = k1; P->k2 = k2; P->c = c; P->z = 0;
  for (int m = 0; m < 2; m++) {
    double a = m ? k2 : k1, b = m ? k1 : k2;
    P->kd[m][0] = a * a; P->kd[m][1] = b * b;
    P->kd[m][2] = (a - b) * (a - b) + 2 * a * b * (1 - c);
    P->kd[m][3] = a * b * c;
#ifndef NOQUAD
    __float128 A = a, B = b, C = c;
    P->kq[m][0] = A * A; P->kq[m][1] = B * B;
    P->kq[m][2] = (A - B) * (A - B) + 2 * A * B * (1 - C);
    P->kq[m][3] = A * B * C;
#endif
  }
}

static void set_point2(point *P, double z) {
  memset(P, 0, sizeof *P);
  P->z = z;
  for (int m = 0; m < 2; m++) {
    P->kd[m][0] = z;
#ifndef NOQUAD
    P->kq[m][0] = z;
#endif
  }
}

typedef struct {
  fund_t fd; funq_t fq; int dim; double h; const point *P; int pair; double thr; int miss;
  long nev; double edge;  /* edge: a scan reached |k| = KMAX */
  double s2;              /* sum over the even sublattice (k_i all even) */
  int rec;                /* record the (k0,k1) occupancy (coarse pass) */
  double qtol;            /* recompute in quad if the double round-off exceeds this (absolute);
                             qtol < 0: relative to |summand| */
  long nq, nbad;          /* points done in quad; points beyond quad */
} ctx;

/* f at the point, plus the mirror partner (pair 1: f at the mirror point; pair 2: twice f) */
static double feval_d(const ctx *c, const double *x, double *noise) {
  double v = c->fd(x, c->P->kd[0]), nz = NOISE;
  if (c->pair == 1) { v += c->fd(x, c->P->kd[1]); nz += NOISE; }
  else if (c->pair == 2) { v *= 2; nz *= 2; }
  *noise = nz;
  return v;
}
#ifndef NOQUAD
static __float128 feval_q(const ctx *c, const __float128 *x, double *noise) {
  __float128 v = c->fq(x, c->P->kq[0]);
  double nz = NOISE;
  if (c->pair == 1) { v += c->fq(x, c->P->kq[1]); nz += NOISE; }
  else if (c->pair == 2) { v *= 2; nz *= 2; }
  *noise = nz;
  return v;
}
#endif

/* occupancy of the coarse pass in (K0,K1): max and argmax of the remaining coordinates */
#define OFF 600
#define OW (2 * OFF + 1)
static float *occ_mx;
static int *occ_am;  /* OW*OW*MAXD */

static int VERB = 0;
static double summand(ctx *c, const int *k) {
  double x[MAXD + 1], jac = 1, nz;
  x[0] = 1;
  for (int i = 0; i < c->dim; i++) { x[i + 1] = exp(k[i] * c->h); jac *= x[i + 1]; }
  c->nev++;
  if (VERB && (c->nev % 1000000) == 0) {
    fprintf(stderr, "    [nev %ld nq %ld nbad %ld at k =", c->nev, c->nq, c->nbad);
    for (int i = 0; i < c->dim; i++) fprintf(stderr, " %d", k[i]);
    fprintf(stderr, "]\n");
  }
  double v = jac * feval_d(c, x, &nz);
  double noise = 2.3e-16 * jac * nz;
  double tol = c->qtol >= 0 ? c->qtol : -c->qtol * fabs(v);
  if (isfinite(v) && noise <= tol) return v;
#ifndef NOQUAD
  __float128 xq[MAXD + 1], jq = 1;
  xq[0] = 1;
  for (int i = 0; i < c->dim; i++) { xq[i + 1] = expq((__float128)k[i] * (__float128)c->h); jq *= xq[i + 1]; }
  c->nq++;
  __float128 vq = jq * feval_q(c, xq, &nz);
  v = (double)vq;
  noise = 2e-34 * (double)jq * nz;
  tol = c->qtol >= 0 ? c->qtol : -c->qtol * fabs(v);
  if (!isfinite(v) || noise > tol) { c->nbad++; return 0; }
  return v;
#else
  c->nq++;           /* no quad: count the point as one that needed it, keep the double value */
  if (!isfinite(v)) { c->nbad++; return 0; }
  return v;
#endif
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

typedef struct { double S, S2, mx; long nev, nq, nbad; int edge; } result;

static result run(fund_t fd, funq_t fq, int dim, const point *P, int pair, double h, double eps, int miss,
                  int verbose) {
  result R = {0, 0, 0, 0, 0, 0, 0};
  int k[MAXD] = {0}, am[MAXD], st[MAXD];
  /* coarse pass, step 4h (its lattice is a sublattice of the fine one) */
  ctx cc = {fd, fq, dim, 4 * h, P, pair, 0, miss, 0, 0, 0, 0, -1e-8, 0, 0};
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
    ctx c = {fd, fq, dim, h, P, pair, thr, miss, 0, 0, 0, 0, 1e-3 * thr, 0, 0};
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
        if (a < K0lo) K0lo = a;
        if (a > K0hi) K0hi = a;
        if (b < K1lo) K1lo = b;
        if (b > K1hi) K1hi = b;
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
    ctx c = {fd, fq, dim, h, P, pair, thr, miss, 0, 0, 0, 0, 1e-3 * thr, 0, 0};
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
  static const char Pn[] = "ABDEFGHI";
  int n = strlen(w);
  char s[2][64];
  for (int r = 0; r < 2; r++) {
    char map[26] = {0};
    int next = 0;
    for (int i = 0; i < n; i++) {
      char c = w[r ? n - 1 - i : i];
      if (c >= 'a' && c <= 'z') {
        if (!map[c - 'a']) map[c - 'a'] = Pn[next++];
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
  double h = 0.5, eps = 1e-12, udist = -1;
  int np = 0;
  static point pts[4096];
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "-h")) h = atof(argv[++i]);
    else if (!strcmp(argv[i], "-e")) eps = atof(argv[++i]);
    else if (!strcmp(argv[i], "-m")) miss = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-u")) udist = atof(argv[++i]);
    else if (!strcmp(argv[i], "-v")) verbose = VERB = 1;
    else if (!strcmp(argv[i], "-1")) single = 1;
    else if (!strcmp(argv[i], "-s")) fromstdin = 1;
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
    } else if (!strcmp(argv[i], "-T")) {  /* explicit t values */
      char *s = strdup(argv[++i]), *tok = strtok(s, ",");
      while (tok) { set_point2(&pts[np++], exp(atof(tok))); tok = strtok(NULL, ","); }
    } else { fprintf(stderr, "unknown option %s\n", argv[i]); return 1; }
  }
  if (fromstdin) {
    double a, b, c;
    while (np < 4096 && scanf("%lf %lf %lf", &a, &b, &c) == 3) set_point3(&pts[np++], a, b, c);
  }
  if (udist > 0) miss = (int)ceil(udist / h);
  fund_t *Dd = (fund_t *)DIAG_d;
#ifndef NOQUAD
  funq_t *Dq = (funq_t *)DIAG_q;
#endif
  if (nd == 0) for (int i = 0; i < NDIAG; i++) dl[nd++] = i;
  occ_mx = malloc(sizeof(float) * OW * OW);
  occ_am = malloc(sizeof(int) * OW * OW * MAXD);
  printf("# sinc3 nph=%d nC=%d h=%g eps=%g miss=%d threads=%d%s%s\n", NPH, NCOUL, h, eps, miss, nthreads(),
         single ? " single (no mirror partner)" : "",
#ifdef NOQUAD
         " NOQUAD"
#else
         ""
#endif
  );
  if (NCOUL == 3) printf("# k1 k2 c diag word mult h S(h) S(2h) nev max edge seconds nquad nbad name\n");
  else printf("# t z diag word h S(h) S(2h) nev max edge seconds nquad nbad name\n");
  for (int ip = 0; ip < np; ip++) {
    const point *P = &pts[ip];
    for (int n = 0; n < nd; n++) {
      int i = dl[n];
      int pair = 0;
      if (!single && MULT[i] == 2) pair = (NCOUL == 2 || P->k1 == P->k2) ? 2 : 1;
      double t0 = wtime();
#ifndef NOQUAD
      result R = run(Dd[i], Dq[i], DIM[i], P, pair, h, eps, miss, verbose);
#else
      result R = run(Dd[i], 0, DIM[i], P, pair, h, eps, miss, verbose);
#endif
      char name[64];
      name_of(WORD[i], name);
      if (NCOUL == 3)
        printf("%.15g %.15g %.15g %d %s %d %g %.17g %.17g %ld %.3e %d %.1f %ld %ld %s\n", P->k1, P->k2, P->c, i,
               WORD[i], single ? 1 : MULT[i], h, R.S, R.S2, R.nev, R.mx, R.edge, wtime() - t0, R.nq, R.nbad, name);
      else
        printf("%.15g %.15g %d %s %g %.17g %.17g %ld %.3e %d %.1f %ld %ld %s\n", log(P->z), P->z, i, WORD[i], h,
               R.S, R.S2, R.nev, R.mx, R.edge, wtime() - t0, R.nq, R.nbad, name);
      fflush(stdout);
    }
  }
  return 0;
}
