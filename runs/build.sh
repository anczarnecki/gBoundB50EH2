#!/bin/bash
# Build the Sinc engine gen/sinc3.c for headers of gen/ into bin/, and the point checks of tests/ in __float128, on a
# compute node (GCC/14.3.0 does not run on helios's login node).  Pattern: B60Volkov/B60/runs/build.sh (42d2714).
# usage: runs/build.sh [gen/integrands_X.h ...]   (default: gen/integrands_al0.h gen/integrands_al12sum.h)
#   bin/sinc_X for gen/integrands_X.h;
#   bin/check_all: the 18 diagrams at al = 1/2 (gen/integrands_all.h) against routing b (integrands_all_rb.h);
#   bin/check_all_al0: the 18 diagrams at al = 0 (gen/integrands_all_al0.h).
set -e
cd "$(dirname "$0")/.."
module load GCC/14.3.0 >/dev/null 2>&1 || true
mkdir -p bin
H=("$@")
[ ${#H[@]} -eq 0 ] && H=(gen/integrands_al0.h gen/integrands_al12sum.h)
newer() { local b=$1; shift; [ -x $b ] || return 0; for f in "$@"; do [ $f -nt $b ] && return 0; done; return 1; }
for h in "${H[@]}"; do
  s=$(basename $h .h); b=bin/sinc_${s#integrands_}
  newer $b $h gen/sinc3.c gen/wrap.h || continue
  ( gcc -O2 -march=znver4 -fopenmp -DINTEGRANDS="\"$(basename $h)\"" -o $b.tmp$$ gen/sinc3.c -lquadmath -lm \
    && mv $b.tmp$$ $b && echo "built $b" ) &
done
CK="gcc -O2 -march=znver4 -DQUAD -DTESTMETA -Igen -Itests"
if newer bin/check_all gen/integrands_all.h gen/integrands_all_rb.h tests/check_integrands.c; then
  ( $CK -DINTEGRANDS='"integrands_all.h"' -DINTEGRANDS2='"integrands_all_rb.h"' -o bin/check_all \
    tests/check_integrands.c -lquadmath -lm && echo "built bin/check_all" ) &
fi
if newer bin/check_all_al0 gen/integrands_all_al0.h tests/check_integrands.c; then
  ( $CK -DINTEGRANDS='"integrands_all_al0.h"' -o bin/check_all_al0 tests/check_integrands.c -lquadmath -lm \
    && echo "built bin/check_all_al0" ) &
fi
wait
