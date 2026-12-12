# yeast_fig_common.R -- shared setup for the yeast figures (local R; needs ggplot2, dplyr, tidyr, splines; no fda).
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr)})
source("code/hpca_theme.R")
info  <- readRDS("in/yeast_info.rds")               # x: 542 x 106 TF binding, y: 542 x 18 log ratios, omega_paper, G, Craw
genes <- read.csv("in/main_fit_gene_scores_clusters.csv", stringsAsFactors = FALSE)
phases <- c("G1", "S", "S/G2", "G2/M", "M/G1")
genes$phase[!(genes$phase %in% phases)] <- NA
genes$phase_f <- factor(genes$phase, levels = phases)
tg <- seq(0, 119, length.out = 18); tt <- seq(0, 119, length.out = 239)
omega <- info$omega_paper
# cubic B-spline basis of fda::create.bspline.basis(c(0,119), 16) (equally spaced knots)
brk <- seq(0, 119, length.out = 14)
bsp <- function(t) splines::splineDesign(knots = c(rep(0, 3), brk, rep(119, 3)), x = t, ord = 4, outer.ok = TRUE)
Btt <- bsp(tt)
mean_curve <- as.vector(Btt %*% rowMeans(info$Craw))     # mean curve on the data scale
pc_lab <- function(k) paste0("PC", k)
fig_dir <- "out/figures"; dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
