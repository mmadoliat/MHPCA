#!/bin/bash
# run_brca_on_raj.sh -- the two Slurm jobs used for the TCGA BRCA HOXA analysis (raj cluster, R 4.2.2,
# MHPCA mhpca-refactor as installed in $HOME/R/raj-4.2.2). Run from a directory that contains
# brca_hpca_fit.R and the data files brca_hoxa_beta_filtered.csv, brca_hoxa_expr.csv,
# brca_hoxa_probes_filtered.csv (from brca_prepare_hybrid_data.py).
#   Job A: main fit (50-fold CV, 1-SE rule; ~103 s on 64 cores), min-rule fit, smoothing-only reference
#          and sensitivity fits (K=40/80, CpG-index domain, omega/2, 2*omega).
#   Job B: 100 re-tuned fits on random 80% subsamples (array, 16 cores each).

cat > jobA.sh <<'EOF'
#!/bin/bash
#SBATCH -p batch
#SBATCH -c 64
#SBATCH --mem=64G
#SBATCH -t 02:00:00
module load R/4.2.2; export R_LIBS_USER=$HOME/R/raj-4.2.2
mkdir -p out
Rscript brca_hpca_fit.R main   out K=60 nfold=50 ncores=64              > out/main.stdout 2>&1
Rscript brca_hpca_fit.R main   out K=60 nfold=50 ncores=64 pick=min tag=main_min > out/main_min.stdout 2>&1
Rscript brca_hpca_fit.R smooth out K=60 tag=smooth_main                 > out/smooth_main.stdout 2>&1
Rscript brca_hpca_fit.R smooth out K=40 tag=smooth_K40                  > out/smooth_K40.stdout 2>&1
Rscript brca_hpca_fit.R smooth out K=80 tag=smooth_K80                  > out/smooth_K80.stdout 2>&1
Rscript brca_hpca_fit.R smooth out K=60 domain=index knots=uniform tag=smooth_index > out/smooth_index.stdout 2>&1
Rscript brca_hpca_fit.R smooth out K=60 wmult=0.5 tag=smooth_w05        > out/smooth_w05.stdout 2>&1
Rscript brca_hpca_fit.R smooth out K=60 wmult=2   tag=smooth_w2         > out/smooth_w2.stdout 2>&1
EOF

cat > jobB.sh <<'EOF'
#!/bin/bash
#SBATCH -p batch
#SBATCH -c 16
#SBATCH --mem=16G
#SBATCH -t 03:00:00
#SBATCH -o logs/sub_%a.out
module load R/4.2.2; export R_LIBS_USER=$HOME/R/raj-4.2.2
Rscript brca_hpca_fit.R sub_cv out K=60 nfold=50 ncores=16 b=${SLURM_ARRAY_TASK_ID}
EOF

mkdir -p out logs
sbatch jobA.sh
sbatch --array=1-100%60 jobB.sh
# afterwards (locally): CV/GCV curves are exported from out/main_CVs_*.rds and out/main_GCVs.rds to
# fits/main_cv_curves.csv and fits/main_gcv_curves.csv (see the R snippet in the report), then
#   python brca_analysis_figures.py
