#!/bin/bash
# Session 01: sincvec3 (AVX-512) against sinc3 at z = 1, h = 1.5 (the nine representatives at al = 0 and the three
# sums over the loop orders at al = 1/2), then z = 1 at h = 1.0 with sincvec3, strict pruning (-e 1e-14 -m 9).
# usage (in $SCRATCH/gBoundB50EH2): sbatch runs/s01_vec.sbatch
#SBATCH -J b50eh_v01
#SBATCH -A plgqedlamb-cpu
#SBATCH -p plgrid
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=32G
#SBATCH -t 03:00:00
#SBATCH -o logs/%x.%j.log
set -e
cd $SLURM_SUBMIT_DIR
module load GCC/14.3.0 >/dev/null 2>&1
runs/build_vec.sh gen/integrands_al0.h gen/integrands_al12sum.h
export OMP_NUM_THREADS=64
S="-e 1e-14 -m 9"
for H in 1.5 1.0; do
  for R in al0 al12sum; do
    date
    bin/sincvec_$R -z 1 -h $H $S > results/s01v_${R}_z1_h$H.out 2> logs/s01v_${R}_z1_h$H.prof
  done
done
date
