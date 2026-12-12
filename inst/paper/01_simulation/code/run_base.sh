#!/bin/bash
#SBATCH --job-name=mhpca_base
#SBATCH --cpus-per-task=5
#SBATCH --output=logs_base/base_%A_%a.out
# Baselines for the HPCA simulation: PCA / sparse PCA on the vector part (Mhpca on Hd(Z)) and
# Happ & Greven MFPCA on the curves. Same data as the main run (set.seed(rep)).
# Submit once per sample size: NIDX=1 (N=500), 2 (N=1000), 3 (N=2000); --array=1-270
# task t -> setting 3*((t-1)/10)+NIDX, replicates 10*((t-1)%10)+1 .. +10
module load R/4.2.2
export R_LIBS_USER=$HOME/R/raj-4.2.2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
t=${SLURM_ARRAY_TASK_ID}
k=$(( (t - 1) / 10 )); ch=$(( (t - 1) % 10 ))
setting=$(( 3 * k + NIDX ))
r0=$(( 10 * ch + 1 )); r1=$(( r0 + 9 ))
Rscript sim_task_base.R $setting $r0 $r1 ${SLURM_CPUS_PER_TASK} results_base/raw
