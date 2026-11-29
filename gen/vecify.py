#!/usr/bin/env python3
"""vecify.py -- a header of B60/gen.py -> the generic header of sincvec3.cc (VolkovC50/SincVec/
vecify.py with gen.py's new signature f(const REAL *x, const REAL *kin)).

  NOISE = (double)FABS(...);   ->  NOISE = FABS(...);          (the round-off scale per lane)
  static REAL FN(D..)(...)     ->  static FNATTR REAL FN(D..)(...)   (an attribute hook)

usage: vecify.py integrands3_2.h [out.h]     (default out: ./integrands3_2_g.h)
"""
import os
import re
import sys

FUN = r'^static REAL FN\((D\d+_\w+)\)\(const REAL \*x, const REAL \*kin\) \{$'


def vecify(src):
    nfun = len(re.findall(FUN, src, re.M))
    out, nn = re.subn(r'^  NOISE = \(double\)FABS\((.*)\);$', r'  NOISE = FABS(\1);', src, flags=re.M)
    assert nn == nfun > 0, (nn, nfun)
    out, nf = re.subn(FUN, r'static FNATTR REAL FN(\1)(const REAL *x, const REAL *kin) {', out, flags=re.M)
    assert nf == nfun
    assert '(double)' not in out, 'another (double) cast in the generated code'
    head = ('/* processed by B60/vecify.py: generic in REAL (double, __float128, VD); NOISE per lane */\n'
            '#ifndef FNATTR\n#define FNATTR\n#endif\n')
    return head + out, nfun


def main():
    src = sys.argv[1]
    dst = sys.argv[2] if len(sys.argv) > 2 else re.sub(r'\.h$', '', os.path.basename(src)) + '_g.h'
    out, n = vecify(open(src).read())
    with open(dst, 'w') as fh:
        fh.write(out)
    print(f'{src} -> {dst}: {n} functions')


if __name__ == '__main__':
    main()
