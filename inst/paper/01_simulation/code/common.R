# common.R -- shared loading of the per-replicate metrics (Section 6 / Appendix C figures and tables)
# Run all scripts from the bundle root:  Rscript code/<script>.R
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source("code/hpca_theme.R")
DATA <- "data"; FIG <- "paper/figures"; TAB <- "paper/tables"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE); dir.create(TAB, showWarnings = FALSE, recursive = TRUE)
keys <- c("setting", "N", "sparse", "weights", "noise", "rep", "component")
m  <- fread(file.path(DATA, "metrics_per_rep.csv"))            # HPCA, ReHPCA
b  <- fread(file.path(DATA, "metrics_baselines_per_rep.csv"))  # MFPCA_u10/u30/ps50 (curves), PCA, sPCA (vector)
sf <- fread(file.path(DATA, "metrics_sfpca_per_rep.csv"))      # SFPCA (Nie & Cao 2020), AIC-tuned
# method labels used in the paper: MFPCA_u30 = FPCA-PACE (uFPCA, 30 basis functions), the main curves-only FPCA
b[method == "MFPCA_u30", method := "FPCA-PACE"]
b[method == "MFPCA_u10", method := "FPCA-PACE (10 basis)"]
b[method == "MFPCA_ps50", method := "FPCA (pen. splines)"]
# SFPCA oracle: grid point with the smallest mean error over the three PCs (uses the truth; appendix only)
tg <- fread(file.path(DATA, "sfpca_tuning_grid_per_rep.csv"))
tg[, emean := (e1 + e2 + e3) / 3]
orc <- tg[tg[, .I[which.min(emean)], by = .(setting, rep)]$V1]
orc <- melt(orc, id.vars = c("setting", "rep"), measure.vars = c("e1", "e2", "e3"), variable.name = "c", value.name = "err_psi")
orc[, component := as.integer(substr(as.character(c), 2, 2))][, method := "SFPCA (oracle)"]
orc <- merge(orc, unique(m[, ..keys]), by = c("setting", "rep", "component"))
E <- rbindlist(list(m[, c(keys, "method", "err_psi"), with = FALSE],
                    b[!is.na(err_psi), c(keys, "method", "err_psi"), with = FALSE],
                    sf[, c(keys, "method", "err_psi"), with = FALSE],
                    orc[, c(keys, "method", "err_psi"), with = FALSE]))
# factor labels exactly as in the original figure (sparse code 1 = high score sparsity; noise 0.5 = high noise)
lab_factors <- function(d) {
  d[, sparse_lab := factor(c("high sparse", "middle sparse", "low sparse")[sparse],
                           levels = c("high sparse", "middle sparse", "low sparse"))]
  d[, noise_lab := factor(ifelse(noise == 0.5, "high noise", ifelse(noise == 0.3, "middle noise", "low noise")),
                          levels = c("high noise", "middle noise", "low noise"))]
  d[, N_f := factor(N, levels = c(500, 1000, 2000))]
  d
}
