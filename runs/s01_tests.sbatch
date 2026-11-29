#!/bin/bash
# Session 01: the point checks in __float128 (double against quad, Furry pairs, routing a against b, decay along
# rays; tests/check_integrands.c) at z = 1, 0.05, 20, then the first Sinc values at z = 1, lattice step h = 1.5,
# strict pruning (-e 1e-14 -m 9, as VolkovC50/B50): the nine Furry representatives at al = 0 (each convergent) and
# the three sums over the loop orders at al = 1/2; the cost of a point at h = 1.0 for one 6- and one 7-dim diagram.
# usage (in $SCRATCH/gBoundB50EH2): sbatch runs/s01_tests.sbatch
#SBATCH -J b50eh_t01
#SBATCH -A plgqedlamb-cpu
#SBATCH -p plgrid
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=32G
#SBATCH -t 01:30:00
#SBATCH -o logs/%x.%j.log
set -e
cd $SLURM_SUBMIT_DIR
module load GCC/14.3.0 >/dev/null 2>&1
runs/build.sh
mkdir -p tests/out results
for z in 1 0.05 20; do
  bin/check_all $z 4 7 > tests/out/check_all_z$z.out &
  bin/check_all_al0 $z 4 7 > tests/out/check_all_al0_z$z.out &
done
wait
export OMP_NUM_THREADS=64
S="-e 1e-14 -m 9"
date
bin/sinc_al0 -z 1 -h 1.5 $S > results/s01_al0_z1_h1.5.out
date
bin/sinc_al12sum -z 1 -h 1.5 $S > results/s01_al12sum_z1_h1.5.out
date
bin/sinc_al0 -d 0,3 -z 1 -h 1.0 $S > results/s01_al0_z1_h1.0_d0d3.out
date
