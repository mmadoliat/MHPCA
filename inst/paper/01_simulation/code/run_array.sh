#!/bin/bash
# run_array.sh -- one Slurm array per sample size N (NIDX=1,2,3 -> N=500,1000,2000).
# 540 tasks per array: 27 settings x 20 chunks of 5 replicates (reps 1..100, seed = rep).
#SBATCH --job-name=hpca_sim
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --output=logs/%x_%A_%a.log
module load R/4.2.2
export R_LIBS_USER=$HOME/R/raj-4.2.2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
t=$SLURM_ARRAY_TASK_ID
k=$(( (t - 1) / 20 ))          # 0..26 : which of the 27 settings with this N
ch=$(( (t - 1) % 20 ))         # 0..19 : which chunk of 5 replicates
setting=$(( 3 * k + NIDX ))    # settings with idx %% 3 == NIDX-1
r0=$(( 5 * ch + 1 )); r1=$(( r0 + 4 ))
tag=$(printf "set%02d_.*_reps%03d-%03d.rds" $setting $r0 $r1)
if ls results/raw 2>/dev/null | grep -q -E "$tag"; then echo "exists: $tag"; exit 0; fi
echo "host=$(hostname) setting=$setting reps=$r0-$r1"
Rscript sim_task.R $setting $r0 $r1 5 results/raw
