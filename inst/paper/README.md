# Code and Supplementary Material for the paper

The Supplementary Material (PDF), and the R code (and three Python scripts for the TCGA data) behind the simulation study and the data analyses of

> Mahmoudiandehkordi, S., Zhao, Y. and Maadooliat, M.
> *Smooth and Sparse Principal Components for Hybrid Functional and Vector Data.*

Run `citation("MHPCA")` for the reference. After installing MHPCA, this folder is at
`system.file("paper", package = "MHPCA")`.

| Folder | Paper | Supplementary Material |
|---|---|---|
| `01_simulation/` | Section 6 | S1 Additional simulation results |
| `02_yeast/` | Section 2 (Figure 2.1), Section 7 | S2 Additional results for the yeast data |
| `03_tcga_brca/` | -- | S3 TCGA breast cancer analysis, S4 Additional results for the TCGA data |

The Supplementary Material itself (S1-S4, 33 pages) is in `supplementary_material.pdf` in this folder:

```r
browseURL(system.file("paper", "supplementary_material.pdf", package = "MHPCA"))
```

Comments inside the scripts use the numbering of an earlier draft: Appendix C = S1, Appendix D = S2,
Section 8 = S3, Appendix E = S4.

## General notes

- Model fits were run with R 4.2.2 on a Slurm cluster, using MHPCA from the `mhpca-refactor` branch (commit 46fd776).
  The `.sh` files are the Slurm launch scripts used there; adapt their module and library lines to your system.
- Figures and tables were drawn afterwards, on a laptop, from the saved fits with ggplot2 and the shared theme
  `code/hpca_theme.R` (`theme_hpca()`, palettes, `save_hpca()`; the same file in each folder). `save_hpca()` writes a PDF
  at the printed size and a 200-dpi PNG next to it.
- Each folder is self-contained. Run its scripts from the folder itself (for example `setwd(".../01_simulation")`),
  because they `source("code/...")` and read `data/`, `in/` or `out/` by relative path.
- Data files and fitted `.rds` objects are not included. Both data sets are public; the steps below rebuild them.

## 01_simulation (Section 6, S1)

Three groups of N curves and W-dimensional vectors, 81 settings (N = 500/1000/2000, W = 30/60/90, sigma = 0.1/0.3/0.5,
three sparsity scenarios) x 100 replicates.

**On the cluster**

| Step | Script |
|---|---|
| Simulate and fit HPCA / ReHPCA, one Slurm array task per setting x replicate | `code/sim_task.R` (`run_array.sh`, `submit_on_raj.sh`) |
| Baselines: PCA / sparse PCA on the vectors, FPCA-PACE on the curves | `code/sim_task_base.R` (`run_base.sh`) |
| Sparse FPCA of Nie and Cao (2020) on the curves | `code/sim_task_sfpca.R`, `code/sfpca_nc.R` (`run_sfpca.sh`) |
| Weight ablation (HPCA with the ReHPCA weight) | `code/sim_task_hpcaw.R` |
| Collect per-replicate results into CSV files in `data/` | `code/aggregate.R`, `aggregate_base.R`, `aggregate_sfpca.R` |
| One Scenario III replicate with all methods (setting 5: N = 1000, W = 30, sigma = 0.3; replicate 68), written to `data/onerep_set05_rep068.rds` | `code/one_rep_all.R` |

**Figures and tables** (`Rscript code/run_all.R` from `01_simulation/`; `code/common.R` loads the CSVs)

| Output | Paper | Script |
|---|---|---|
| `PC_k_W__w.pdf` (9 panels), `sim_legend.pdf` | Figure 6.1 | `make_fig61.R` |
| `tab_sim_vector_loadings.tex` | Table 6.2 | `make_tables.R` |
| `fig_sim_psi_onerep.pdf`, `fig_sim_scores_onerep.pdf` | S1.1 Estimates for one replicate | `make_onerep_figs.R` |
| `fig_sim_score_sparsity.pdf` | S1.2 Recovery of the zero scores | `make_appendix_figs.R` |
| `fig_sim_err_psi_oracle.pdf`, `fig_sim_err_v.pdf`, `tab_sim_baselines.tex` | S1.3 Comparison with single-block methods | `make_appendix_figs.R`, `make_tables.R` |
| weight ablation rows of `tab_sim_baselines.tex` | S1.4 Weight of the two parts | `make_tables.R` |
| `tab_sim_runtime.tex` | S1.5 Computing time | `make_tables.R` |

Table 6.1 (simulation design) is written directly in the paper.

## 02_yeast (Sections 2 and 7, S2)

Data: `spls::yeast`, n = 542 genes: alpha-factor expression curves at 18 time points (Spellman et al. 1998) and
ChIP-chip binding scores for 106 transcription factors (Lee et al. 2002).

**On the cluster** (R 4.2.2 with MHPCA, fda, funData, MFPCA, SuperPCA 0.4.0)

1. Save the data where the fit scripts expect it:
   ```r
   data(yeast, package = "spls"); saveRDS(yeast, "yeast_xy.rds")
   ```
2. Main fit (GCV for alpha, 10-fold CV with the 1-SE rule for the sparsity levels), 20 fold-seed refits and the omega
   sensitivity fits: `code/upstream_main_fit/yeast_fits_1se.R`, `yeast_fits.R`, `yeast_fits_ext.R`. Each fit is saved as
   an `.rds` file, and `export_fits.R` writes it to JSON (loadings, scores, tuning curves, k-means labels). The fit
   scripts also write `yeast_info.rds` (x, y, omega, Gram matrix).
3. Comparison fits, in a folder that contains `yeast_info.rds`:
   ```sh
   PARTS=mhpca,hfv Rscript yeast_v2_fits.R   # unregularized and smooth-only MHPCA, HFV-PCA   (< 5 s)
   PARTS=sup       Rscript yeast_v2_fits.R   # SupSFPCA                                      (42 s)
   PARTS=suppca    Rscript yeast_v2_fits.R   # SupPCA                                        (< 1 s)
   ```
   HFV-PCA is a re-implementation following Jang (2021). SupSFPCA and SupPCA use the R package SuperPCA 0.4.0 with its
   default tuning.

**Figures** (any R >= 4.1 with ggplot2, dplyr, tidyr, patchwork, cluster, mclust; fda is not needed)

Put the outputs of steps 2-3 where the scripts look for them:

- `in/`: `yeast_info.rds`, `main_fit_gene_scores_clusters.csv`, `main_fit_tf_loadings.csv`,
  `main_fit_functional_loadings.csv`, `main_fit_bspline_coefs.csv`, `yeast_fit_metrics_all.csv`,
  `fout/out/pap_omega_1se.rds` (main fit) and `f1se/out/seedXX_omega_1se.rds` (fold-seed refits);
- `out/data/`: `yeast_v2_fits_mhpca_hfv.rds`, `yeast_v2_fits_sup.rds`, `yeast_v2_fits_suppca.rds`.

The `main_fit_*.csv` and `yeast_fit_metrics_all.csv` files are tables extracted from the main fit and the fits of
step 2; no script in this folder writes them.

Then, from `02_yeast/`, run `Rscript code/prep_yeast_main.R` (writes `out/data/yeast_main.rds`) and
`Rscript code/run_all_figures.R`. Figures are written to `out/figures/`.

| Output | Paper | Script |
|---|---|---|
| `fig_yeast_raw.pdf` | Figure 2.1 | `fig_yeast_raw.R` |
| `fig_yeast_loadings.pdf` | Section 7, functional loadings | `fig_yeast_loadings.R` |
| `fig_yeast_meanpm.pdf` | Section 7, mean +/- multiples of each PC | `fig_yeast_meanpm.R` |
| `fig_yeast_methods.pdf` | Section 7, comparison with other methods | `fig_yeast_methods.R` |
| `fig_yeast_scores.pdf` | Section 7, scores | `fig_yeast_scores.R` |
| `fig_yeast_gcv.pdf` | S2.1 Smoothing parameter | `fig_yeast_tuning.R` |
| `fig_yeast_cv.pdf`, `fig_yeast_seeds.pdf` | S2.2 Sparsity parameters | `fig_yeast_tuning.R` |
| `fig_yeast_tf_heatmap.pdf` | S2.4 TF loadings | `fig_yeast_tf_heatmap.R` |
| `fig_yeast_cluster_curves.pdf`, `fig_yeast_silhouette.pdf` | S2.5 Clusters of genes | `fig_yeast_clusters.R` |

The two yeast tables (`tab_yeast_hpca.tex`, `tab_yeast_sensitivity.tex`) are not written by a script here; their values
come from the fits of step 2.

## 03_tcga_brca (S3, S4)

TCGA breast cancer (BRCA) samples (868: 783 tumours, 85 normal tissues): HM450 methylation of 496 CpG probes in the
HOXA cluster (chr7:27.13-27.26 Mb, hg19) as the functional part, expression of 67 genes as the vector part.

**Data preparation** (Python 3 with numpy, pandas, requests, xenaPython; needs internet access to tcga.xenahubs.net,
pancanatlas.xenahubs.net, api.gdc.cancer.gov and github.com). Run in `data_prep/`, in this order:

1. `1_hoxa_prepare_data.py` downloads HM450 beta values for the probes in the HOXA window, RNA-seq (HiSeqV2) for the
   67 genes and the clinical matrix from the UCSC Xena TCGA hub. It writes `hoxa_beta.csv`, `hoxa_expr.csv`,
   `hoxa_probes.csv` and `hoxa_clin.csv` (506 probes).
2. `2_brca_prepare_hybrid_data.py` reads those files and `pam50_centroids.csv` (genefu `pam50.robust` centroids, included).
   It removes 10 probes flagged by the Zhou et al. (2017) HM450 mask (leaving 496), adds PanCanAtlas PAM50 calls and
   ABSOLUTE tumour purity, assigns gene groups and the hg19 gene track, and rescales probe position to [0, 1]. It writes
   `brca_hoxa_beta_filtered.csv`, `brca_hoxa_expr.csv`, `brca_hoxa_probes_filtered.csv`, `brca_hoxa_clinical.csv`,
   `brca_gene_groups.csv` and `hoxa_gene_track_hg19.csv`.

Beta values are on [0, 1] here; `brca_v2_fits.R` multiplies them by 100 (percent), which gives omega = 0.363.

**On the cluster**

| Step | Script |
|---|---|
| Main HPCA fit (GCV for alpha, 50-fold CV for the sparsity levels), 100 subsample refits, sensitivity fits | `code/brca_hpca_fit.R`, `code/export_cv_curves.R` (`run_brca_on_raj.sh`; 64 cores) |
| Percent-scale fit, unregularized and smooth-only fits, CPEV | `code/brca_v2_fits.R` (`run_v2_on_raj.sh`) |

**Interpretation and validation** (Python 3 with numpy, pandas, scipy, scikit-learn, matplotlib)

`code/brca_analysis_figures.py`, run from a folder that contains `data/` (the prepared CSVs), `fits/out/` (main and
sensitivity fits) and `subfits/out/` (the 100 subsample refits). It computes the score associations, k-means agreement
with the PAM50 groups, gene-group enrichment, the sensitivity summary and the subsample zero frequencies, and writes
`tables/tab_brca_sensitivity.tex`, `tab_brca_kmeans.tex`, `tab_brca_enrichment.tex` and CSV files in `results/`.
Its figures are from an earlier draft; the figures in the paper are the R versions below.

**Figures and tables** (ggplot2 >= 3.5, patchwork, dplyr, tidyr, cluster, mclust; about 1 minute)

Put the prepared CSVs, the fit outputs, the three `.tex` tables and `brca_subsample_gene_zero_freq.csv` from the Python
step in `data/`, then run `Rscript code/brca_figures_v2.R` from `03_tcga_brca/`.
It sources `brca_figures_v2_prep.R`, the figure scripts below and `brca_tables_v2.R`, and writes to `figures/`,
`tables/` and `results/`.

| Output | Paper | Script |
|---|---|---|
| `fig_brca_raw_curves.pdf` | S3, methylation curves by group | `brca_fig_r1.R` |
| `fig_brca_functional_loadings.pdf` | S3, functional loadings | `brca_fig_r2.R` |
| `fig_brca_mean_pm.pdf` | S3, mean +/- multiples of each PC | `brca_fig_r3.R` |
| `fig_brca_scores.pdf` | S3, scores | `brca_fig_r4.R` |
| `fig_brca_gene_loadings.pdf` | S3, gene loadings | `brca_fig_r5.R` |
| `tab_brca_tuning.tex` | S3, tuning parameters | `brca_tables_v2.R` |
| `fig_brca_cluster_means.pdf`, `fig_brca_silhouette.pdf` | S4, clusters | `brca_fig_a12.R` |
| `fig_brca_tuning_curves.pdf`, `fig_brca_stability.pdf` | S4, tuning curves and subsample stability | `brca_fig_a34.R` |
| `fig_brca_expression_groups.pdf` | S4, expression by group | `brca_fig_r5.R` |
| `tab_brca_pve.tex` | S4, explained variance | `brca_tables_v2.R` |

| `tab_brca_enrichment.tex`, `tab_brca_kmeans.tex`, `tab_brca_sensitivity.tex` | S4 | `brca_analysis_figures.py` (copied into `tables/` by `brca_tables_v2.R`) |

## Software

- Model fits: R with MHPCA, fda, parallel, doParallel, data.table, funData, MFPCA, DiceKriging, timeSeries,
  SuperPCA (0.4.0), jsonlite, spls.
- Figures and tables: ggplot2, patchwork, dplyr, tidyr, data.table, cluster, mclust.
- TCGA data preparation and validation: Python 3 with numpy, pandas, requests, xenaPython, scipy, scikit-learn and
  matplotlib.

These packages are needed only to rerun the analyses; MHPCA itself does not depend on them.
