#!/bin/bash
# How the replication was launched on raj (2026-11-05). Run from the project directory
# containing sim_task.R, run_array.sh, aggregate.R. R library: $HOME/R/raj-4.2.2 (R 4.2.2 module),
# with R6, fda, expm, foreach, doParallel and MHPCA (mhpca-refactor working copy, HEAD 46fd776).
mkdir -p logs results/raw
# one array per sample size: 27 settings x 20 chunks of 5 replicates = 540 tasks, 5 CPUs each
sbatch --array=1-540 --time=01:30:00 --mem=5G  --export=ALL,NIDX=1 run_array.sh   # N = 500
sbatch --array=1-540 --time=02:30:00 --mem=8G  --export=ALL,NIDX=2 run_array.sh   # N = 1000
sbatch --array=1-540 --time=04:30:00 --mem=18G --export=ALL,NIDX=3 run_array.sh   # N = 2000
# pending tasks were also allowed on the ai partition: scontrol update jobid=<id> partition=batch,ai
# after all tasks finish:
#   Rscript aggregate.R                 -> results/summary/*.csv
#   Rscript make_figures.R results/summary <out_dir> avg_MRSE_summary.xlsx   (run locally)
