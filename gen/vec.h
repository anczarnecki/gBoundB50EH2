/* vec.h -- VD: VW doubles evaluated at once (GCC vector extensions), the REAL of the batched
   integrands.  The generated code uses REAL only through arithmetic, casts from int, FABS,
   LOG, and the tests `C == 0` (skip a term) and `out[J] != 0` (BADJ).  Here == is true when
   all lanes are equal and != when any lane differs, so a term is skipped only when it vanishes
   in every lane (a lane with C = 0 then adds 0*N, which is 0 unless N is not finite; such a
   lane goes to quad), and BADJ is raised if any lane has a contraction beyond Dexp = 0.

   vlog: fdlibm's log (e_log.c, error < 1 ulp) on all lanes at once, without its branches;
   lanes that are not positive normal numbers (0, subnormal, negative, inf, nan) use log().
   -DEXACT_LOG: log() lane by lane, to reproduce the scalar double code bit for bit. */
#pragma once
#include <math.h>
#include <stdint.h>

#ifndef VW
#define VW 8
#endif

typedef double v_d __attribute__((vector_size(8 * VW)));
typedef int64_t v_i __attribute__((vector_size(8 * VW)));
typedef uint64_t v_u __attribute__((vector_size(8 * VW)));

struct VD {
  v_d v;
  VD() = default;
  VD(double a) : v(a - (v_d){}) {}  /* broadcast (x - (+0) == x for every x) */
  static VD raw(v_d a) { VD r; r.v = a; return r; }
  VD &operator+=(const VD &b) { v += b.v; return *this; }
  VD &operator-=(const VD &b) { v -= b.v; return *this; }
  VD &operator*=(const VD &b) { v *= b.v; return *this; }
  VD &operator/=(const VD &b) { v /= b.v; return *this; }
};

static inline VD operator+(const VD &a, const VD &b) { return VD::raw(a.v + b.v); }
static inline VD operator-(const VD &a, const VD &b) { return VD::raw(a.v - b.v); }
static inline VD operator*(const VD &a, const VD &b) { return VD::raw(a.v * b.v); }
static inline VD operator/(const VD &a, const VD &b) { return VD::raw(a.v / b.v); }
static inline VD operator-(const VD &a) { return VD::raw(-a.v); }
static inline VD operator+(const VD &a) { return a; }

static inline bool v_all(v_i m) {
  int64_t r = -1;
  for (int i = 0; i < VW; i++) r &= m[i];
  return r != 0;
}
static inline bool v_any(v_i m) {
  int64_t r = 0;
  for (int i = 0; i < VW; i++) r |= m[i];
  return r != 0;
}
static inline bool operator==(const VD &a, const VD &b) { return v_all(a.v == b.v); }
static inline bool operator!=(const VD &a, const VD &b) { return v_any(a.v != b.v); }

static inline VD vfabs(const VD &a) {
  return VD::raw((v_d)((v_u)a.v & (v_u){} + 0x7fffffffffffffffULL));
}

static inline VD vlog(const VD &xx) {
#ifdef EXACT_LOG
  VD r;
  for (int i = 0; i < VW; i++) r.v[i] = log(xx.v[i]);
  return r;
#else
  const double ln2_hi = 6.93147180369123816490e-01, ln2_lo = 1.90821492927058770002e-10,
               Lg1 = 6.666666666666735130e-01, Lg2 = 3.999999999940941908e-01,
               Lg3 = 2.857142874366239149e-01, Lg4 = 2.222219843214978396e-01,
               Lg5 = 1.818357216161805012e-01, Lg6 = 1.531383769920937332e-01,
               Lg7 = 1.479819860511658591e-01;
  v_d x = xx.v;
  v_u ix = (v_u)x;
  /* not a positive normal number: 0, subnormal, negative, inf or nan */
  v_i spec = (ix - 0x0010000000000000ULL) >= 0x7fe0000000000000ULL;
  v_u hx = ix & 0x000fffffffffffffULL;
  v_u i = (hx + 0x00095f6400000000ULL) & 0x0010000000000000ULL; /* mantissa >= sqrt(2): halve */
  v_i k = (v_i)(ix >> 52) - 1023 + (v_i)(i >> 52);
  v_d f = (v_d)(hx | (i ^ 0x3ff0000000000000ULL)) - 1.0;   /* x = 2^k (1 + f), sqrt(2)/2 <= 1+f < sqrt(2) */
  v_d s = f / (2.0 + f);
  v_d z = s * s, w = z * z;
  v_d t1 = w * (Lg2 + w * (Lg4 + w * Lg6));
  v_d t2 = z * (Lg1 + w * (Lg3 + w * (Lg5 + w * Lg7)));
  v_d R = t2 + t1;
  v_d hfsq = 0.5 * f * f;
  v_d dk = __builtin_convertvector(k, v_d);
  v_d r = dk * ln2_hi - ((hfsq - (s * (hfsq + R) + dk * ln2_lo)) - f);
  if (v_any(spec))
    for (int j = 0; j < VW; j++)
      if (spec[j]) r[j] = log(x[j]);
  return VD::raw(r);
#endif
}
