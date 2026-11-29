#!/bin/bash
# Session 01: sincvec3 values at chosen points: route R (al0 or al12sum), diagrams D, points z, lattice steps H,
# strict pruning (-e 1e-14 -m 9).  The independent diagrams of route A (al0) are 0,1,2 (CAB; ABC equal) and 3,5
# (ACB.MCAB = ACB.MCBA, ACB.MACB): tau = 2 (S0 + S1 + S2) + 2 S3 + S5.
# usage (in $SCRATCH/gBoundB50EH2): sbatch -J <name> -t <hh:mm:ss> runs/s01_pts.sbatch R D z1,z2,.. h1,h2,.. TAG
#SBATCH -A plgqedlamb-cpu
#SBATCH -p plgrid
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=32G
#SBATCH -o logs/%x.%j.log
set -e
cd $SLURM_SUBMIT_DIR
module load GCC/14.3.0 >/dev/null 2>&1
export OMP_NUM_THREADS=64
for H in ${4//,/ }; do
  date
  bin/sincvec_$1 -d $2 -z $3 -h $H -e 1e-14 -m 9 > results/s01v_$1_$5_h$H.out 2> logs/s01v_$1_$5_h$H.prof
done
date
