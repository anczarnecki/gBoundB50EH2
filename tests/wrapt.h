/* wrapt.h: helpers for one floating type REAL with name prefix FN, for including a gen.py header in tests
   (gen/B60/wrap.h without the #include of the header).  unwrapt.h undoes the macros. */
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
