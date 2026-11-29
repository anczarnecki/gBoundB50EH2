#!/bin/bash
# Session 01: the convergence in the lattice step at z = 1: the six-dimensional functions (line positions CAB and ABC)
# at h = 0.75 with sincvec3, both routes, strict pruning (-e 1e-14 -m 9); with h = 1.5 and 1.0 of s01_vec.sbatch.
# usage (in $SCRATCH/gBoundB50EH2): sbatch runs/s01_h075.sbatch
#SBATCH -J b50eh_h01
#SBATCH -A plgqedlamb-cpu
#SBATCH -p plgrid
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=32G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x.%j.log
set -e
cd $SLURM_SUBMIT_DIR
module load GCC/14.3.0 >/dev/null 2>&1
export OMP_NUM_THREADS=64
S="-e 1e-14 -m 9"
date
bin/sincvec_al0 -d 0,1,2,6,7,8 -z 1 -h 0.75 $S > results/s01v_al0_z1_h0.75_6dim.out 2> logs/s01v_al0_z1_h0.75.prof
date
bin/sincvec_al12sum -d 0,2 -z 1 -h 0.75 $S > results/s01v_al12sum_z1_h0.75_6dim.out 2> logs/s01v_al12sum_z1_h0.75.prof
date
