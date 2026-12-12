# =============================================================================
# brca_v2_fits.R -- revision fits for the TCGA BRCA HOXA hybrid PCA (Section 8).
#  1. Units check: methylation in percent (0-100) instead of beta in [0,1].
#     omega = SS_x / SS_f is then 1e4 times smaller, but omega^{1/2} * curve is unchanged,
#     so every fit must be identical. Verified three ways:
#       (a) the weighted coefficient matrices of the two scales,
#       (b) refits with the reported tuning fixed, on both scales,
#       (c) the full protocol (GCV + 50-fold CV, 1-SE) on both scales with the same RNG seed.
#  2. Overlay fits for Fig. R2: Unregularized hybrid PCA (alpha = 0, no sparsity) and
#     Smooth (roughness penalty by GCV, no sparsity), same data / basis / omega.
#  3. CPEV (Section 5) of every fit, and exports for the plots (data coefficients,
#     Gram matrix, basis evaluated on the fine grid, mean curve).
# Usage: Rscript brca_v2_fits.R <outdir> <ncores> [seed]
# Inputs in cwd: brca_hoxa_beta_filtered.csv brca_hoxa_expr.csv brca_hoxa_probes_filtered.csv
#                main_tuning.csv main_fd_coefs.csv main_nfd_loadings.csv main_scores.csv
#                smooth_main_fd_coefs.csv smooth_main_nfd_loadings.csv smooth_main_scores.csv
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
outdir <- args[1]; ncores <- as.integer(args[2]); seed <- if (length(args) > 2) as.integer(args[3]) else 20261108L
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressPackageStartupMessages({library(MHPCA); library(fda)})
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
logf <- function(...) { m <- sprintf(...); message(m); cat(m, "\n", file = file.path(outdir, "v2_log.txt"), append = TRUE) }
if (ncores > 1) doParallel::registerDoParallel(ncores)
quiet <- function(e) tryCatch({ utils::capture.output(o <- suppressMessages(suppressWarnings(e))); o },
                              error = function(err) err)

beta <- as.matrix(read.csv("brca_hoxa_beta_filtered.csv", row.names = 1, check.names = FALSE))
expr <- as.matrix(read.csv("brca_hoxa_expr.csv", row.names = 1, check.names = FALSE))
probes <- read.csv("brca_hoxa_probes_filtered.csv")
stopifnot(identical(rownames(beta), rownames(expr)), identical(colnames(beta), probes$probe))
N <- nrow(beta); P <- ncol(beta); W <- ncol(expr); K <- 60; ncomp <- 4
argv <- probes$t
br <- unique(c(0, quantile(argv, probs = seq(0, 1, length.out = K - 2))[-c(1, K - 2)], 1))
bs <- create.bspline.basis(c(0, 1), norder = 4, breaks = br); stopifnot(bs$nbasis == K)
mbs <- basismfd$new(bs)
G <- inprod(bs, bs)                                   # Gram matrix of the B-splines
tf <- seq(0, 1, length.out = 2001)
Bf <- eval.basis(tf, bs); Bp <- eval.basis(argv, bs)
Zs <- scale(expr); ss_x <- sum(Zs^2)

getcoef <- function(mf) { cc <- mf$coefs; if (is.list(cc)) cc <- cc[[1]]; as.matrix(cc) }   # K x N
build <- function(mult) {                             # mult = 1 (beta) or 100 (percent)
  Xc <- sweep(mult * beta, 2, colMeans(mult * beta))
  mf0 <- MHPCA::mfd$new(argv, t(Xc), mbs); mv0 <- MHPCA::mvmfd$new(list(mf0))
  ss_y <- sum(norm_mvmfd(mv0)^2); omega <- ss_x / ss_y
  mf <- MHPCA::mfd$new(argv, t(sqrt(omega) * Xc), mbs); mv <- MHPCA::mvmfd$new(list(mf))
  list(mv = mv, Z = nfd(Zs), omega = omega, ss_y = ss_y, C0 = getcoef(mf0), Cw = getcoef(mf), mult = mult)
}
Dfr <- build(1); Dpc <- build(100)
logf("beta scale : ss_y=%.6f omega=%.6f", Dfr$ss_y, Dfr$omega)
logf("pct  scale : ss_y=%.4f omega=%.8f ; ratio omega_fr/omega_pc=%.6f", Dpc$ss_y, Dpc$omega, Dfr$omega / Dpc$omega)
logf("(a) max |weighted coefs beta - weighted coefs pct| = %.3e (max |coef| %.3e)", max(abs(Dfr$Cw - Dpc$Cw)), max(abs(Dfr$Cw)))
logf("    check ss_y vs sum c'Gc: %.6e", Dpc$ss_y - sum(diag(t(Dpc$C0) %*% G %*% Dpc$C0)))

tu <- read.csv("main_tuning.csv")
alpha_grid <- 2^seq(-30, 8, by = 1)
sp_u <- as.integer(seq(0, N - 8, by = 20)); sp_fd <- 0:(K - 2); sp_nfd <- 0:(W - 2)
runfit <- function(type, D) {
  hd <- Hd(D$mv, D$Z); t0 <- proc.time()[["elapsed"]]
  fit <- switch(type,
    fixed = quiet(Mhpca(hd_obj = hd, method = "power", ncomp = ncomp,
                  smooth_tuning = list(a1 = tu$alpha[1:ncomp]),
                  sparse_tuning_u = tu$sel_u[1:ncomp], sparse_tuning_fd = tu$sel_fd[1:ncomp],
                  sparse_tuning_nfd = tu$sel_nfd[1:ncomp],
                  centerfns = FALSE, alpha_orth = FALSE, smoothing_type = "basispen",
                  sparse_type_u = "SCAD", sparse_type_fd = "SCAD", sparse_type_nfd = "SCAD",
                  sparse_CV = FALSE, smooth_GCV = FALSE, pen_u = TRUE, pen_fd = TRUE, pen_nfd = TRUE)),
    unreg = quiet(Mhpca(hd_obj = hd, method = "power", ncomp = ncomp,
                  smooth_tuning = list(a1 = rep(0, ncomp)), centerfns = FALSE, alpha_orth = FALSE,
                  smoothing_type = "basispen", smooth_GCV = FALSE, sparse_CV = FALSE)),
    smooth = quiet(Mhpca(hd_obj = hd, method = "power", ncomp = ncomp,
                  smooth_tuning = list(a1 = alpha_grid), centerfns = FALSE, alpha_orth = FALSE,
                  smoothing_type = "basispen", smooth_GCV = TRUE)),
    cv = { set.seed(seed)
           quiet(Mhpca(hd_obj = hd, method = "power", ncomp = ncomp,
                  smooth_tuning = list(a1 = alpha_grid),
                  sparse_tuning_u = sp_u, sparse_tuning_fd = sp_fd, sparse_tuning_nfd = sp_nfd,
                  centerfns = FALSE, alpha_orth = FALSE, smoothing_type = "basispen",
                  sparse_type_u = "SCAD", sparse_type_fd = "SCAD", sparse_type_nfd = "SCAD",
                  nfold_u = 50, nfold_fd = 50, nfold_nfd = 50, cv.pick = "1se",
                  sparse_CV = TRUE, smooth_GCV = TRUE, pen_u = TRUE, pen_fd = TRUE, pen_nfd = TRUE,
                  parallel = ncores > 1, sparse_iter = 1)) })
  if (inherits(fit, "error")) { logf("ERROR %s: %s", type, conditionMessage(fit)); return(NULL) }
  list(fit = fit, time_s = proc.time()[["elapsed"]] - t0)
}
num1 <- function(x) { x <- unlist(x); if (length(x)) as.numeric(x)[1] else NA }
get1 <- function(lst, j) { if (is.null(lst) || length(lst) < j) NA else num1(lst[[j]]) }
extract <- function(ft) {
  fit <- ft$fit
  pcm <- fit$pc_hd$mf
  B <- sapply(1:ncomp, function(j) { cc <- pcm[j]$coefs; if (is.list(cc)) cc <- cc[[1]]; as.numeric(cc) })
  V <- t(fit$pc_hd$nf$data[[1]])                       # W x ncomp
  U <- fit$lsv
  list(B = B, V = V, U = U,
       alpha = sapply(1:ncomp, function(j) get1(fit$smooth_tuning, j)),
       sel_u = sapply(1:ncomp, function(j) get1(fit$sparse_tuning_u, j)),
       sel_fd = sapply(1:ncomp, function(j) get1(fit$sparse_tuning_fd, j)),
       sel_nfd = sapply(1:ncomp, function(j) get1(fit$sparse_tuning_nfd, j)), time_s = ft$time_s)
}
# CPEV of Section 5 in the hybrid geometry of the weighted data D:
#   A_il = <z_i, v_l> = x_i' v_l + (omega^{1/2} c_i)' G b_l ; Wg = Gram of the PCs ;
#   ||Z^(r)||^2 = tr(A_r Wg_r^{-1} A_r') ; total = ||Z||^2 ; also d_l = u_l' A_l (score scale).
cpev <- function(e, D) {
  A <- Zs %*% e$V + t(D$Cw) %*% G %*% e$B
  Wg <- t(e$V) %*% e$V + t(e$B) %*% G %*% e$B
  tot <- ss_x + sum(diag(t(D$Cw) %*% G %*% D$Cw))
  cum <- sapply(1:ncomp, function(r) sum(diag(A[, 1:r, drop = FALSE] %*% solve(Wg[1:r, 1:r, drop = FALSE], t(A[, 1:r, drop = FALSE])))))
  d <- colSums(e$U * A)
  list(cpev = cum / tot, pve = diff(c(0, cum)) / tot, total = tot, d = d, hyb_norm2 = diag(Wg),
       fd_share = colSums(e$B * (G %*% e$B)) / diag(Wg))
}
write_fit <- function(e, cp, tag, D) {
  colnm <- paste0("PC", 1:ncomp)
  fl <- Bf %*% e$B; colnames(fl) <- colnm
  write.csv(data.frame(t = tf, fl), file.path(outdir, paste0(tag, "_fd_loadings_fine.csv")), row.names = FALSE)
  B <- e$B; colnames(B) <- colnm; write.csv(data.frame(k = 1:K, B), file.path(outdir, paste0(tag, "_fd_coefs.csv")), row.names = FALSE)
  V <- e$V; colnames(V) <- colnm; write.csv(data.frame(gene = colnames(expr), V), file.path(outdir, paste0(tag, "_nfd_loadings.csv")), row.names = FALSE)
  U <- e$U; colnames(U) <- colnm; write.csv(data.frame(sample = rownames(beta), U), file.path(outdir, paste0(tag, "_scores.csv")), row.names = FALSE)
  write.csv(data.frame(comp = 1:ncomp, alpha = e$alpha, sel_u = e$sel_u, sel_fd = e$sel_fd, sel_nfd = e$sel_nfd,
                       pve = cp$pve, cpev = cp$cpev, d = cp$d, hyb_norm2 = cp$hyb_norm2, fd_share = cp$fd_share,
                       n_zero_u = colSums(e$U == 0), n_zero_coef = colSums(abs(e$B) < 1e-12),
                       n_zero_gene = colSums(e$V == 0), omega = D$omega, scale = D$mult, time_s = e$time_s),
            file.path(outdir, paste0(tag, "_summary.csv")), row.names = FALSE)
}
# align sign/order of fit b to fit a by the hybrid cosine (used only for difference reporting)
cmp <- function(a, b, label) {
  dB <- max(abs(a$B - b$B)); dV <- max(abs(a$V - b$V)); dU <- max(abs(a$U - b$U))
  logf("%-40s max|dB|=%.2e max|dV|=%.2e max|dU|=%.2e ; tuning a: u=%s fd=%s nfd=%s alpha=%s | b: u=%s fd=%s nfd=%s alpha=%s",
       label, dB, dV, dU, paste(a$sel_u, collapse = "/"), paste(a$sel_fd, collapse = "/"), paste(a$sel_nfd, collapse = "/"),
       paste(log2(a$alpha), collapse = "/"), paste(b$sel_u, collapse = "/"), paste(b$sel_fd, collapse = "/"),
       paste(b$sel_nfd, collapse = "/"), paste(log2(b$alpha), collapse = "/"))
  data.frame(comparison = label, max_abs_diff_fd_coef = dB, max_abs_diff_gene = dV, max_abs_diff_score = dU)
}
reported <- list(B = as.matrix(read.csv("main_fd_coefs.csv")[, -1]), V = as.matrix(read.csv("main_nfd_loadings.csv")[, -1]),
                 U = as.matrix(read.csv("main_scores.csv")[, -1]), alpha = tu$alpha, sel_u = tu$sel_u, sel_fd = tu$sel_fd, sel_nfd = tu$sel_nfd)
smooth_rep <- list(B = as.matrix(read.csv("smooth_main_fd_coefs.csv")[, -1]), V = as.matrix(read.csv("smooth_main_nfd_loadings.csv")[, -1]),
                   U = as.matrix(read.csv("smooth_main_scores.csv")[, -1]), alpha = read.csv("smooth_main_tuning.csv")$alpha,
                   sel_u = NA, sel_fd = NA, sel_nfd = NA)
res <- list()
for (cfg in list(c("fixed", "fr"), c("fixed", "pc"), c("unreg", "pc"), c("unreg", "fr"), c("smooth", "pc"), c("cv", "fr"), c("cv", "pc"))) {
  D <- if (cfg[2] == "fr") Dfr else Dpc
  f <- runfit(cfg[1], D); if (is.null(f)) next
  e <- extract(f); cp <- cpev(e, D); tag <- paste(cfg, collapse = "_")
  write_fit(e, cp, tag, D); res[[tag]] <- e
  logf("%s done in %.1f s; PVE %s ; CPEV %s", tag, e$time_s, paste(sprintf("%.4f", cp$pve), collapse = "/"), paste(sprintf("%.4f", cp$cpev), collapse = "/"))
}
# CPEV of the reported (stored) fits on the percent scale
for (nm in c("reported", "smooth_rep")) { e <- get(nm); cp <- cpev(e, Dpc); e$time_s <- NA; write_fit(e, cp, paste0(nm, "_pc"), Dpc)
  logf("%s: PVE %s CPEV %s d %s", nm, paste(sprintf("%.4f", cp$pve), collapse = "/"), paste(sprintf("%.4f", cp$cpev), collapse = "/"), paste(sprintf("%.3f", cp$d), collapse = "/")) }
cm <- rbind(
  if (!is.null(res$fixed_fr)) cmp(reported, res$fixed_fr, "reported fit vs fixed-tuning refit (beta)"),
  if (!is.null(res$fixed_pc)) cmp(reported, res$fixed_pc, "reported fit vs fixed-tuning refit (percent)"),
  if (!is.null(res$fixed_pc)) cmp(res$fixed_fr, res$fixed_pc, "fixed-tuning refit: beta vs percent"),
  if (!is.null(res$unreg_pc)) cmp(res$unreg_fr, res$unreg_pc, "unregularized: beta vs percent"),
  if (!is.null(res$smooth_pc)) cmp(smooth_rep, res$smooth_pc, "stored Smooth fit (beta) vs Smooth refit (percent)"),
  if (!is.null(res$cv_pc)) cmp(res$cv_fr, res$cv_pc, "full protocol, same seed: beta vs percent"),
  if (!is.null(res$cv_pc)) cmp(reported, res$cv_pc, "reported fit vs full protocol new seed (percent)"))
write.csv(cm, file.path(outdir, "units_check.csv"), row.names = FALSE)
# plot exports (percent scale)
write.csv(data.frame(Bf), file.path(outdir, "basis_fine.csv"), row.names = FALSE)
write.csv(data.frame(G), file.path(outdir, "gram.csv"), row.names = FALSE)
C0 <- t(Dpc$C0); colnames(C0) <- paste0("c", 1:K)
write.csv(data.frame(sample = rownames(beta), C0), file.path(outdir, "data_coefs_pct_centred.csv"), row.names = FALSE)
mu <- colMeans(100 * beta); mfm <- MHPCA::mfd$new(argv, matrix(mu, ncol = 1), mbs)
write.csv(data.frame(t = tf, mean_pct = as.numeric(Bf %*% getcoef(mfm))), file.path(outdir, "mean_curve_pct_fine.csv"), row.names = FALSE)
write.csv(data.frame(scale = c("beta", "percent"), ss_x = ss_x, ss_y = c(Dfr$ss_y, Dpc$ss_y), omega = c(Dfr$omega, Dpc$omega)),
          file.path(outdir, "omega.csv"), row.names = FALSE)
logf("all done")
