#!/bin/bash
# Session 01: sincvec3 values of tau_d at small z (checks 1 and 2: z = 0.05, 0.1, 0.2) and large z (20, 100), both
# routes (al = 0: nine representatives; al = 1/2: three sums over the loop orders), strict pruning (-e 1e-14 -m 9).
# usage (in $SCRATCH/gBoundB50EH2): sbatch runs/s01_z.sbatch [h] [z1,z2,..]    (default h = 1.5, the five z)
#SBATCH -J b50eh_z01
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
H=${1:-1.5}
Z=${2:-0.05,0.1,0.2,20,100}
export OMP_NUM_THREADS=64
S="-e 1e-14 -m 9"
for R in al0 al12sum; do
  date
  bin/sincvec_$R -z $Z -h $H $S > results/s01v_${R}_z${Z//,/_}_h$H.out 2> logs/s01v_${R}_z${Z//,/_}_h$H.prof
done
date
