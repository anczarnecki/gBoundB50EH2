#!/bin/bash
# Build sincvec3 (AVX-512, 8 lanes; B60Volkov's SincVec engine) for headers of gen/ into bin/, on a helios compute
# node.  Pattern: B60Volkov/B60/runs/build_vec.sh (42d2714): -ffp-contract=off, the vector log (our integrands have
# no logarithm, so -DEXACT_LOG changes nothing but the engine's own logs).
# usage: runs/build_vec.sh gen/integrands_X.h ...   ->  bin/sincvec_X
set -e
cd "$(dirname "$0")/.."
module load GCC/14.3.0 >/dev/null 2>&1 || true
mkdir -p bin
OPT="-O2 -march=znver4 -ffp-contract=off -fopenmp"
for h in "$@"; do
  g=${h%.h}_g.h
  python3 gen/vecify.py $h $g
  s=$(basename $h .h); b=bin/sincvec_${s#integrands_}
  ( g++ $OPT -DINTEGRANDS="\"$(basename $g)\"" -o $b.tmp$$ gen/sincvec3.cc -lquadmath -lm && mv $b.tmp$$ $b \
    && echo "built $b" ) &
done
wait
