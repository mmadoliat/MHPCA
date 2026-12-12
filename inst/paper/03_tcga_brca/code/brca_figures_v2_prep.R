# =============================================================================
# brca_figures_v2.R -- all figures of Section 8 / Appendix E (TCGA BRCA HOXA methylation), drawn with
# the shared paper theme (hpca_theme.R). Run from the folder that contains data/, fits/, prev/ and code/:
#   Rscript code/brca_figures_v2.R
#   data/  : brca_hoxa_beta_filtered.csv brca_hoxa_expr.csv brca_hoxa_probes_filtered.csv brca_hoxa_clinical.csv
#            hoxa_gene_track_hg19.csv brca_gene_groups.csv brca_subsample_gene_zero_freq.csv
#   fits/  : outputs of brca_v2_fits.R (raj): reported_pc_*, smooth_rep_pc_*, unreg_pc_*, summaries, gram.csv,
#            data_coefs_pct_centred.csv, mean_curve_pct_fine.csv, omega.csv, units_check.csv
#   prev/fits/ : outputs of the original analysis (brca_hpca_fit.R): out/main_*, out/sub_cv_b###_*,
#            main_cv_curves.csv, main_gcv_curves.csv
# Writes figures/*.pdf + *.png and results/*.csv
# =============================================================================
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(cluster)})
source("code/hpca_theme.R")
dir.create("figures", showWarnings = FALSE); dir.create("results", showWarnings = FALSE)
PCS <- paste0("PC", 1:4); FITS <- names(hpca_fit_cols)          # Unregularized, Smooth, HPCA (smooth and sparse)
GORD <- names(brca_group_cols)
rd <- function(f) read.csv(f, check.names = FALSE)

# ---- data -------------------------------------------------------------------
beta  <- as.matrix(read.csv("data/brca_hoxa_beta_filtered.csv", row.names = 1, check.names = FALSE))
expr  <- as.matrix(read.csv("data/brca_hoxa_expr.csv", row.names = 1, check.names = FALSE))
prb   <- rd("data/brca_hoxa_probes_filtered.csv")
cl    <- rd("data/brca_hoxa_clinical.csv"); stopifnot(identical(cl$sampleID, rownames(beta)))
grp   <- factor(cl$group, levels = GORD)
ggrp  <- rd("data/brca_gene_groups.csv")
track <- rd("data/hoxa_gene_track_hg19.csv")
meth  <- 100 * beta                                                # methylation in percent
N <- nrow(meth); P <- ncol(meth)
pos_of_t <- function(t) min(prb$pos) + t * (max(prb$pos) - min(prb$pos))   # t in [0,1] -> hg19 bp
Mb <- function(x) x / 1e6
xlim_mb <- Mb(range(prb$pos))
om <- rd("fits/omega.csv"); omega <- om$omega[om$scale == "percent"]

# ---- fits (weighted space; percent scale; identical to the beta-scale fit) ---
G   <- as.matrix(rd("fits/gram.csv"))
tf  <- rd("fits/reported_pc_fd_loadings_fine.csv")$t
dtf <- c(diff(tf) / 2, 0) + c(0, diff(tf) / 2)                     # trapezoid weights on the fine grid
load_fit <- function(tag) {
  list(F = as.matrix(rd(sprintf("fits/%s_fd_loadings_fine.csv", tag))[, PCS]),
       B = as.matrix(rd(sprintf("fits/%s_fd_coefs.csv", tag))[, PCS]),
       V = as.matrix(rd(sprintf("fits/%s_nfd_loadings.csv", tag))[, PCS]),
       U = as.matrix(rd(sprintf("fits/%s_scores.csv", tag))[, PCS]),
       S = rd(sprintf("fits/%s_summary.csv", tag)))
}
fits <- list("Unregularized" = load_fit("unreg_pc"), "Smooth" = load_fit("smooth_rep_pc"),
             "HPCA (smooth and sparse)" = load_fit("reported_pc"))
genes <- rd("fits/reported_pc_nfd_loadings.csv")$gene
# unit hybrid norm (Sec. 5 normalizes in the alpha-norm; for display all fits are put on ||v||_H = 1)
# and data-scale scores s_ik = u_ik * <z_i, v_k> / ||v_k|| so that z_i ~ sum_k s_ik v_k
for (nm in names(fits)) {
  f <- fits[[nm]]; h <- sqrt(f$S$hyb_norm2)
  f$F <- sweep(f$F, 2, h, "/"); f$B <- sweep(f$B, 2, h, "/"); f$V <- sweep(f$V, 2, h, "/")
  f$Sc <- sweep(f$U, 2, f$S$d / h, "*"); fits[[nm]] <- f
}
hcos <- function(a, b, j, k) {                                     # hybrid cosine between comp j of a and k of b
  num <- sum(a$B[, j] * (G %*% b$B[, k])) + sum(a$V[, j] * b$V[, k])
  num / sqrt((sum(a$B[, j] * (G %*% a$B[, j])) + sum(a$V[, j]^2)) * (sum(b$B[, k] * (G %*% b$B[, k])) + sum(b$V[, k]^2)))
}
# sign convention of the paper: mean of psi_k over the domain > 0 for HPCA; other fits aligned to HPCA
H <- fits[["HPCA (smooth and sparse)"]]
sg <- sign(colSums(H$F * dtf))
flip <- function(f, s) { f$F <- sweep(f$F, 2, s, "*"); f$B <- sweep(f$B, 2, s, "*"); f$V <- sweep(f$V, 2, s, "*")
                         f$U <- sweep(f$U, 2, s, "*"); f$Sc <- sweep(f$Sc, 2, s, "*"); f }
fits[["HPCA (smooth and sparse)"]] <- H <- flip(H, sg)
match_tab <- NULL
for (nm in c("Unregularized", "Smooth")) {
  f <- fits[[nm]]
  C <- outer(1:4, 1:4, Vectorize(function(j, k) hcos(H, f, j, k)))
  perm <- apply(abs(C), 1, which.max); stopifnot(!any(duplicated(perm)))
  f$F <- f$F[, perm]; f$B <- f$B[, perm]; f$V <- f$V[, perm]; f$U <- f$U[, perm]; f$Sc <- f$Sc[, perm]
  colnames(f$F) <- colnames(f$B) <- colnames(f$V) <- colnames(f$U) <- colnames(f$Sc) <- PCS
  f$S <- f$S[perm, ]; s <- sign(C[cbind(1:4, perm)])
  fits[[nm]] <- flip(f, s)
  match_tab <- rbind(match_tab, data.frame(fit = nm, PC = PCS, matched = perm, hybrid_cos = abs(C[cbind(1:4, perm)])))
}
# check against the signed loadings of the original analysis
old <- rd("data/brca_functional_loadings_fine_signed.csv")
chk_sign <- sapply(1:4, function(j) cor(old[[PCS[j]]], H$F[, j]))
stopifnot(all(chk_sign > 0.999))
pve <- fits[["HPCA (smooth and sparse)"]]$S$pve
pve_lab <- sprintf("%.1f%%", 100 * pve)
write.csv(rbind(data.frame(fit = "HPCA (smooth and sparse)", PC = PCS, matched = 1:4, hybrid_cos = 1), match_tab),
          "results/brca_fit_matching.csv", row.names = FALSE)
pve_tab <- bind_rows(lapply(names(fits), function(nm) data.frame(fit = nm, PC = PCS, pve = fits[[nm]]$S$pve,
                     cpev = cumsum(fits[[nm]]$S$pve), d = fits[[nm]]$S$d, fd_share = fits[[nm]]$S$fd_share)))
write.csv(pve_tab, "results/brca_pve_cpev.csv", row.names = FALSE)
pos_f <- pos_of_t(tf)

# zero region(s) of the HPCA functional loadings
runs <- function(z) { r <- rle(z); e <- cumsum(r$lengths); s <- e - r$lengths + 1; data.frame(s = s[r$values], e = e[r$values]) }
zero_reg <- bind_rows(lapply(1:4, function(j) { r <- runs(abs(H$F[, j]) < 1e-12)
  if (nrow(r)) data.frame(PC = PCS[j], start = pos_f[r$s], end = pos_f[r$e]) else NULL }))
zero_reg$n_cpg <- sapply(seq_len(nrow(zero_reg)), function(i) sum(prb$pos >= zero_reg$start[i] & prb$pos <= zero_reg$end[i]))

# gene track (protein-coding HOXA genes + HOTAIRM1/HOTTIP), packed in two rows
short <- function(g) sub("^HOXA", "A", g)
gt <- track %>% filter(!grepl("-AS", gene)) %>% arrange(start)
ends <- c(); gt$row <- NA
for (i in seq_len(nrow(gt))) { k <- which(ends < gt$start[i] - 2500)[1]; if (is.na(k)) { ends <- c(ends, gt$end[i]); k <- length(ends) } else ends[k] <- gt$end[i]; gt$row[i] <- k }
gt$y <- -1.7 * (gt$row - 1); gt$lab <- short(gt$gene)
track_plot <- function(base = 8) {
  ggplot() +
    geom_segment(data = data.frame(x = Mb(prb$pos)), aes(x = x, xend = x, y = -1.7 * max(gt$row) + 0.2, yend = -1.7 * max(gt$row) + 0.75), colour = "grey55", linewidth = 0.15) +
    geom_segment(data = gt, aes(x = Mb(start), xend = Mb(end), y = y, yend = y), linewidth = 2.2, colour = "grey30") +
    geom_text(data = gt, aes(x = Mb((start + end) / 2), y = y + 0.75, label = lab), size = (base - 1.5) / .pt, fontface = "italic") +
    scale_x_continuous(limits = xlim_mb, expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(-1.7 * max(gt$row) + 0.15, 1.3)) +
    theme_hpca(base) + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
                             panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), plot.margin = margin(0, 4, 0, 3))
}
cat("prep ok: omega =", omega, " PVE =", pve_lab, "\n"); print(zero_reg); print(match_tab)
