/* pointwise checks of the two-loop integrands: Gamma(0) coefficients cancel (LGCHK), no
   contractions beyond Dexp = 0 (BADJ), and decay of the summand prod(x) f along rays.
   usage: check_integrands [z]   (build in tests/ with -I..) */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <quadmath.h>
static double LGCHK; static int BADJ; static double NOISE;
#define TWO
#define REAL double
#define FN(n) n##_d
#define LOG log
#define FABS fabs
#include "wrap.h"
static double summ(int d, const double *u, double z) {
  double x[9]; x[0] = 1; double j = 1;
  for (int i = 0; i < DIM2[d]; i++) { x[i + 1] = exp(u[i]); j *= x[i + 1]; }
  return j * FN(DIAG2)[d](x, z);
}
int main(int argc, char **argv) {
  double z = argc > 1 ? atof(argv[1]) : 1.0;
  srand(7);
  for (int d = 0; d < NDIAG2; d++) {
    int n = DIM2[d];
    double lg = 0, mxv = 0; int bad = 0;
    for (int r = 0; r < 200; r++) {
      double u[8];
      for (int i = 0; i < n; i++) u[i] = 10.0 * rand() / RAND_MAX - 5;
      BADJ = 0;
      double v = summ(d, u, z);
      if (BADJ) bad++;
      if (fabs(LGCHK) > lg) lg = fabs(LGCHK);
      if (fabs(v) > mxv) mxv = fabs(v);
    }
    /* rays: each +-coordinate, and +-(all), from u = 0; report the worst log-slope */
    double worst = -1e9; int wdir = 0;
    for (int dir = 0; dir < 2 * n + 2; dir++) {
      double e[8] = {0};
      if (dir < 2 * n) e[dir / 2] = (dir & 1) ? -1 : 1;
      else for (int i = 0; i < n; i++) e[i] = (dir & 1) ? -1 : 1;
      double u1[8], u2[8];
      for (int i = 0; i < n; i++) { u1[i] = 20 * e[i]; u2[i] = 30 * e[i]; }
      double a = fabs(summ(d, u1, z)), b = fabs(summ(d, u2, z));
      double slope = (log(b + 1e-300) - log(a + 1e-300)) / 10;
      if (slope > worst) { worst = slope; wdir = dir; }
    }
    printf("%2d %-8s dim %d  max|s| %.2e  max|LGCHK| %.1e  BADJ %d  worst ray slope %+.2f (dir %d)\n",
           d, WORD2[d], n, mxv, lg, bad, worst, wdir);
  }
}
