#!/bin/bash
# run_v2_on_raj.sh -- Slurm job used for the revision fits (raj, R 4.2.2, MHPCA mhpca-refactor in $HOME/R/raj-4.2.2).
# Stage into the job directory: brca_v2_fits.R, the three data files (brca_hoxa_beta_filtered.csv,
# brca_hoxa_expr.csv, brca_hoxa_probes_filtered.csv) and the stored outputs of the original fit
# (main_tuning.csv main_fd_coefs.csv main_nfd_loadings.csv main_scores.csv smooth_main_fd_coefs.csv
#  smooth_main_nfd_loadings.csv smooth_main_scores.csv smooth_main_tuning.csv, from brca_hpca_fit.R).
# Runtime ~4 min on 64 cores (two full-protocol fits of ~75 s each). Outputs go to ./out (copy to work/fits).
#SBATCH -p batch
#SBATCH -c 64
#SBATCH --mem=64G
#SBATCH -t 01:30:00
module load R/4.2.2; export R_LIBS_USER=$HOME/R/raj-4.2.2
Rscript brca_v2_fits.R out 64 20261108 > v2.stdout 2>&1
