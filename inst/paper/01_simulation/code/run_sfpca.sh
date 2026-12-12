#!/bin/bash
#SBATCH --job-name=mhpca_sfpca
#SBATCH --cpus-per-task=5
#SBATCH --output=logs_sfpca/sfpca_%A_%a.out
# Nie & Cao (2020) sparse FPCA on the curves only, same data as the main run (set.seed(rep)).
# lambda x roughness grid chosen by the authors' reconstruction AIC; Err(psi) also stored for every grid point.
# Submit once per sample size: NIDX=1 (N=500), 2 (N=1000), 3 (N=2000); --array=1-270
module load R/4.2.2
export R_LIBS_USER=$HOME/R/raj-4.2.2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SFPCA_PILOT=1 SFPCA_LAMBDAS=0,0.001,0.002,0.005,0.01 SFPCA_GAMMAR=1e-11,1e-10,1e-9 SFPCA_NBASIS=50 SFPCA_RIDGE=0 SFPCA_PCALAM=1e-8
t=${SLURM_ARRAY_TASK_ID}
k=$(( (t - 1) / 10 )); ch=$(( (t - 1) % 10 ))
setting=$(( 3 * k + NIDX ))
r0=$(( 10 * ch + 1 )); r1=$(( r0 + 9 ))
Rscript sim_task_sfpca.R $setting $r0 $r1 ${SLURM_CPUS_PER_TASK} results_sfpca/raw
