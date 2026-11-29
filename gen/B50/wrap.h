/* wrap.h: included once per floating type, with REAL, FN(name), LOG, FABS defined.
   Pulls in the generated integrands with type-specific helper functions. */
static inline REAL FN(powi)(REAL x, int n) { REAL r = 1; while (n-- > 0) r *= x; return r; }
static inline REAL FN(p2)(REAL x) { return x * x; }
static inline REAL FN(p3)(REAL x) { return x * x * x; }
static inline REAL FN(p4)(REAL x) { REAL y = x * x; return y * y; }
static inline REAL FN(p5)(REAL x) { REAL y = x * x; return y * y * x; }
static inline REAL FN(p6)(REAL x) { REAL y = x * x * x; return y * y; }
static inline REAL FN(p7)(REAL x) { REAL y = x * x * x; return y * y * x; }
static inline REAL FN(p8)(REAL x) { REAL y = x * x; y = y * y; return y * y; }
#define POWI FN(powi)
#define P2 FN(p2)
#define P3 FN(p3)
#define P4 FN(p4)
#define P5 FN(p5)
#define P6 FN(p6)
#define P7 FN(p7)
#define P8 FN(p8)
#include "integrands1.h"
#ifdef TWO
#include "integrands2.h"
#endif
#ifdef INTEGRANDS3
#include INTEGRANDS3
#endif
#undef POWI
#undef P2
#undef P3
#undef P4
#undef P5
#undef P6
#undef P7
#undef P8
