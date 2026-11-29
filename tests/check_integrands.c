/* check_integrands.c -- point-by-point checks of the integrands of gen/gen.py (gBoundB50EH2, session 01).
   Modelled on VolkovC50/B50/tests/check_integrands.c (copy in tests/B50/).

   For each diagram of the header INTEGRANDS, at z:
   1. random points u in [-U, U]^dim (x = e^u): double against the high-precision build (__float128 with -DQUAD,
      else long double), the worst relative difference, and the worst one relative to the round-off estimate NOISE;
   2. the Furry partner in the same header (FURRY, FPERM): f_d(x) against f_d'(x'), the loop lines reversed;
   3. with -DINTEGRANDS2 (a header of the same diagrams, e.g. routing b): f(x) against f2(x) point by point;
   4. decay along rays u0 + t e, t = 20 -> 30, for every e in {-1, 0, 1}^dim and 200 random unit e: the worst
      log-slope of |summand| = |prod x_i f| per unit t (must be < 0: the integral converges in that direction).
   usage: check_integrands z [U] [seed]
   build (local):  cc -O2 -I../gen -DTESTMETA -DINTEGRANDS='"integrands_all.h"' -o check check_integrands.c -lm
   build (helios): gcc -O2 -DQUAD -DTESTMETA ... -lquadmath -lm */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef QUAD
#include <quadmath.h>
typedef __float128 HP;
#define HFABS fabsq
#define HEXP expq
#else
typedef long double HP;
#define HFABS fabsl
#define HEXP expl
#endif

static double NOISE;
#define POWI_DEF(T, nm) static inline T nm(T x, int n) { T r = 1; while (n-- > 0) r *= x; return r; }

#define REAL double
#define FN(n) n##_d
#define FABS fabs
#include "wrapt.h"
#include INTEGRANDS
#include "unwrapt.h"
#undef REAL
#undef FN
#undef FABS
#define REAL HP
#define FN(n) n##_h
#define FABS HFABS
#include "wrapt.h"
#include INTEGRANDS
#include "unwrapt.h"
#undef REAL
#undef FN
#undef FABS
#ifdef INTEGRANDS2
#define REAL HP
#define FN(n) n##_h2
#define FABS HFABS
#include "wrapt.h"
#include INTEGRANDS2
#include "unwrapt.h"
#undef REAL
#undef FN
#undef FABS
#endif

static double urand(void) { return (double)rand() / RAND_MAX; }

static HP fh(int d, const double *u, double z) {
  HP x[9], kin[4] = {z, 0, 0, 0};
  x[0] = 1;
  for (int i = 0; i < DIM[d]; i++) x[i + 1] = HEXP((HP)u[i]);
  return DIAG_h[d](x, kin);
}
static double summand(int d, const double *u, double z) {  /* prod x_i f, in high precision */
  double j = 0;
  for (int i = 0; i < DIM[d]; i++) j += u[i];
  return (double)(fh(d, u, z) * HEXP((HP)j));
}

int main(int argc, char **argv) {
  double z = argc > 1 ? atof(argv[1]) : 1.0, Ur = argc > 2 ? atof(argv[2]) : 4.0;
  srand(argc > 3 ? atoi(argv[3]) : 7);
  int fail = 0;
  printf("# check_integrands z=%g, points in [-%g,%g]^dim, high precision: %s\n", z, Ur, Ur,
#ifdef QUAD
         "__float128"
#else
         "long double"
#endif
  );
  printf("# diag name dim | double-hp: max rel, max rel/noise | Furry: partner max rel | header2: max rel | "
         "worst ray slope (dir)\n");
  for (int d = 0; d < NDIAG; d++) {
    int n = DIM[d];
    double mrel = 0, mnoise = 0, mfur = 0, m2 = 0;
    for (int r = 0; r < 2000; r++) {
      double u[8], xd[9], kd[4] = {z, 0, 0, 0};
      for (int i = 0; i < n; i++) u[i] = Ur * (2 * urand() - 1);
      xd[0] = 1;
      for (int i = 0; i < n; i++) xd[i + 1] = exp(u[i]);
      double vd = DIAG_d[d](xd, kd);
      double nz = 2.3e-16 * NOISE;
      HP vh = fh(d, u, z);
      double rel = fabs((double)(vd - vh)) / (fabs((double)vh) + 1e-300);
      if (rel > mrel) mrel = rel;
      double rn = fabs((double)(vd - vh)) / (nz + 1e-300);
      if (rn > mnoise) mnoise = rn;
#ifdef TESTMETA
      if (FURRY[d] >= 0) {
        int e = FURRY[d];
        HP xp[9], kin[4] = {z, 0, 0, 0}, xh[9];
        xh[0] = 1;
        for (int i = 0; i < n; i++) xh[i + 1] = HEXP((HP)u[i]);
        /* parameter i of d (x[i], i = 0..n) is parameter FPERM[d][i] of the partner */
        for (int i = 0; i <= n; i++) xp[FPERM[d][i]] = xh[i];
        HP scale = xp[0];
        for (int i = 0; i <= n; i++) xp[i] /= scale;   /* Cheng-Wu: x'[0] = 1; f is homogeneous */
        HP vp = DIAG_h[e](xp, kin);
        /* f is homogeneous of degree -(n+1) in all parameters together (with x[0] free) */
        HP vpp = vp * HEXP(-(HP)(n + 1) * logl((long double)scale));
        double rf = fabs((double)(vpp - vh)) / (fabs((double)vh) + 1e-300);
        if (rf > mfur) mfur = rf;
      }
#endif
#ifdef INTEGRANDS2
      {
        HP xh[9], kin[4] = {z, 0, 0, 0};
        xh[0] = 1;
        for (int i = 0; i < n; i++) xh[i + 1] = HEXP((HP)u[i]);
        HP v2 = DIAG_h2[d](xh, kin);
        double r2 = fabs((double)(v2 - vh)) / (fabs((double)vh) + 1e-300);
        if (r2 > m2) m2 = r2;
      }
#endif
    }
    /* rays */
    double worst = -1e9;
    char wdir[64] = "";
    int ndir = 1;
    for (int i = 0; i < n; i++) ndir *= 3;
    for (int s = 1; s < ndir + 200; s++) {
      double e[8], nrm = 0;
      if (s < ndir) {
        int t = s;
        for (int i = 0; i < n; i++) { e[i] = (t % 3) - 1; t /= 3; nrm += e[i] * e[i]; }
        if (nrm == 0) continue;
      } else {
        for (int i = 0; i < n; i++) { e[i] = 2 * urand() - 1; nrm += e[i] * e[i]; }
        nrm = sqrt(nrm);
        for (int i = 0; i < n; i++) e[i] /= nrm;
      }
      double u1[8], u2[8];
      for (int i = 0; i < n; i++) { u1[i] = 20 * e[i]; u2[i] = 30 * e[i]; }
      double a = fabs(summand(d, u1, z)), b = fabs(summand(d, u2, z));
      double slope = (log(b + 1e-300) - log(a + 1e-300)) / 10;
      if (a == 0 && b == 0) slope = -99;
      if (slope > worst) {
        worst = slope;
        char *p = wdir;
        for (int i = 0; i < n; i++) p += sprintf(p, "%s%.2g", i ? "," : "", e[i]);
      }
    }
    int bad = worst > -0.2;
    fail |= bad;
    printf("%2d %-10s %d | %.1e %.1e | %d %.1e | %.1e | %+.2f (%s)%s\n", d, WORD[d], n, mrel, mnoise,
#ifdef TESTMETA
           FURRY[d],
#else
           -1,
#endif
           mfur, m2, worst, wdir, bad ? "  <- no decay" : "");
  }
  printf(fail ? "# FAIL: some ray does not decay\n" : "# all rays decay\n");
  /* 5. the sum over the loop orders of each line word (diagrams with the same WORD before '|', same parameters) */
  printf("# sums over the loop orders of each line word: worst ray slope (dir)\n");
  for (int d0 = 0; d0 < NDIAG; d0++) {
    int first = 1;
    for (int d1 = 0; d1 < d0; d1++) if (!strncmp(WORD[d1], WORD[d0], 3)) first = 0;
    if (!first) continue;
    int n = DIM[d0], ndir = 1, cnt = 0;
    for (int d1 = 0; d1 < NDIAG; d1++) if (!strncmp(WORD[d1], WORD[d0], 3)) cnt++;
    for (int i = 0; i < n; i++) ndir *= 3;
    double worst = -1e9;
    char wdir[64] = "";
    for (int s = 1; s < ndir + 200; s++) {
      double e[8], nrm = 0;
      if (s < ndir) {
        int t = s;
        for (int i = 0; i < n; i++) { e[i] = (t % 3) - 1; t /= 3; nrm += e[i] * e[i]; }
        if (nrm == 0) continue;
      } else {
        for (int i = 0; i < n; i++) { e[i] = 2 * urand() - 1; nrm += e[i] * e[i]; }
        nrm = sqrt(nrm);
        for (int i = 0; i < n; i++) e[i] /= nrm;
      }
      double u1[8], u2[8], a = 0, b = 0, aa = 0, ba = 0;
      for (int i = 0; i < n; i++) { u1[i] = 20 * e[i]; u2[i] = 30 * e[i]; }
      for (int d1 = 0; d1 < NDIAG; d1++)
        if (!strncmp(WORD[d1], WORD[d0], 3)) {
          double va = summand(d1, u1, z), vb = summand(d1, u2, z);
          a += va; b += vb; aa += fabs(va); ba += fabs(vb);
        }
      /* round-off floor of the high-precision sum: 1e-16 of the sum of |terms| */
      double slope = (log(fmax(fabs(b), 1e-16 * ba) + 1e-300) - log(fmax(fabs(a), 1e-16 * aa) + 1e-300)) / 10;
      if (a == 0 && b == 0) slope = -99;
      if (slope > worst) {
        worst = slope;
        char *p = wdir;
        for (int i = 0; i < n; i++) p += sprintf(p, "%s%.2g", i ? "," : "", e[i]);
      }
    }
    printf("   %.3s (%d loop orders): %+.2f (%s)%s\n", WORD[d0], cnt, worst, wdir, worst > -0.2 ? "  <- no decay" : "");
  }
  return 0;
}
