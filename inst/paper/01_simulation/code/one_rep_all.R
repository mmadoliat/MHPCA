# =============================================================================
# one_rep_all.R -- re-runs ONE replicate of the Section 6 simulation with every
# method and stores the fitted curves, scores and vector loadings for the
# appendix figures (estimated vs true psi, true vs estimated scores).
# Data generation, HPCA and ReHPCA calls are copied verbatim from sim_task.R
# (same set.seed(rep), same draw order, HPCA fitted before ReHPCA so the CV
# folds of ReHPCA use the same random stream as the main run); FPCA-PACE from
# sim_task_base.R (MFPCA_u30); SFPCA (AIC) from sim_task_sfpca.R with the grid
# of run_sfpca.sh. Err(psi) is recomputed so it can be checked against the
# stored per-replicate metrics.
# Usage: Rscript one_rep_all.R <setting> <rep> <outfile.rds>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
setting <- as.integer(args[1]); i <- as.integer(args[2]); outfile <- args[3]
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressPackageStartupMessages({library(MHPCA); library(fda); library(funData); library(MFPCA); library(DiceKriging)})
source("sfpca_nc.R")
idx <- setting - 1L
om <- idx %/% 27 + 1; L <- (idx %/% 9) %% 3 + 1; ind <- (idx %/% 3) %% 3 + 1; trend <- idx %% 3 + 1
Sparsity_level <- c(1, 2, 3); weights_level <- c(30, 60, 90)
Noise_level <- c(0.5, 0.3, 0.1); Sample_level <- c(500, 1000, 2000)
sparse <- Sparsity_level[om]; weights <- weights_level[L]; noise <- Noise_level[ind]; N <- Sample_level[trend]
message(sprintf("setting %d: N=%d sparse=%d W=%d noise=%.1f rep=%d", setting, N, sparse, weights, noise, i))
generate_coefficient_matrix <- function(N, sd_vec = c(0, 0.9, 0.5), type) {
  if (type == 1) { N1 <- as.integer(N * 0.40); N2 <- as.integer(N * 0.35); N3 <- as.integer(N * 0.25)
  } else if (type == 2) { N1 <- as.integer(N * 0.50); N2 <- as.integer(N * 0.35); N3 <- as.integer(N * 0.15)
  } else { N1 <- as.integer(N * 0.60); N2 <- as.integer(N * 0.35); N3 <- as.integer(N * 0.05) }
  a <- rnorm(N1, 0, sd_vec[1]); b <- rnorm(N1, 0, sd_vec[2]); g <- rnorm(N1, 0, sd_vec[3])
  cc <- rnorm(N2, 0, sd_vec[1]); d <- rnorm(N2, 0, sd_vec[2]); hh <- rnorm(N2, 0, sd_vec[3])
  e <- rnorm(N3, 0, sd_vec[1]); f <- rnorm(N3, 0, sd_vec[2]); l <- rnorm(N3, 0, sd_vec[3])
  M2 <- cbind(rbind(t(b), t(a), t(g)), rbind(t(hh), t(d), t(cc)), rbind(t(e), t(l), t(f)))
  t(M2)
}
group_sizes <- function(N, type) {
  p <- switch(type, c(0.40, 0.35, 0.25), c(0.50, 0.35, 0.15), c(0.60, 0.35, 0.05))
  as.integer(N * p)
}


set.seed(i)
Q = generate_coefficient_matrix(N, type = sparse)
col_norms <- sqrt(colSums(Q^2)); Q <- sweep(Q, 2, col_norms, "/")
d = 50; t = seq(0, 1, length.out = d); t2 = seq(0, 1, length.out = d * 2)
f13 <- c(sin(2*pi*t), rep(0, d), -1*sin(1*pi*t2)); f12 <- c(sin(2*pi*t2), rep(0, d), rep(0, d))
f11 <- c(rep(0, d), sin(2*pi*t), rep(0, d), rep(0, d))
V1 = cbind(f13/norm(f13, type = "2"), f12/norm(f12, type = "2"), f11/norm(f11, type = "2"))
X = Q %*% diag(c(70, 65, 60)) %*% t(V1) + matrix(rnorm(N * length(V1[, 1]), sd = noise), nrow = N)
number_of_basis_1d = 150; argval2 <- seq(0, 1, len = length(V1[, 1]))
bs111 <- create.bspline.basis(c(0, 1), number_of_basis_1d); mdbs111 <- basismfd$new(bs111)
scaling_factor_tfunction <- 1/sqrt(mean(diag(var(t(X)))))
X <- t(scaling_factor_tfunction * t(X))
dddd_1_noise <- MHPCA::mfd$new(argval2, t(X), mdbs111)
dddd_mv_noise <- MHPCA::mvmfd$new(list(dddd_1_noise))
FPC_v <- MHPCA::mfd$new(argval2, V1, mdbs111)
N_m = weights
u1 = c(rnorm(N_m/3, mean = 5, sd = 0.1), rep(0, N_m/3), rep(0, N_m/3))
u2 = c(rep(0, N_m/3), rnorm(N_m/3, mean = 3, sd = 0.1), rep(0, N_m/3))
u3 = c(rep(0, N_m/3), rep(0, N_m/3), rnorm(N_m/3, mean = 1, sd = 0.1))
V_z = rbind(u1/norm(u1, type = "2"), u2/norm(u2, type = "2"), u3/norm(u3, type = "2"))
Z = Q %*% diag(c(70, 65, 60)) %*% V_z + matrix(rnorm(N * length(V_z[1, ]), sd = noise), nrow = N)
scaling_factor_vector <- 1/sqrt(mean(diag(var(Z)))); z <- scaling_factor_vector * Z; Z = nfd(z)
w_top <- (dddd_mv_noise - mean(dddd_mv_noise)) |> norm_mvmfd() |> sum()
w_bottom <- sum(apply(sweep(z, 1, colMeans(Z), "-"), 1, norm, "2"))
w_half <- sqrt(w_top/w_bottom)
sparse_tuning_u = as.integer(seq(from = 1, by = N/10, length.out = 10))
smooth_tuning = list(a1 = 2^seq(-25, 5, length.out = 7))
sparse_tuning_fd <- as.integer(seq(1, number_of_basis_1d - 1, length.out = 30))
sparse_tuning_nfd <- as.integer(seq(0, N_m - 1, length.out = 7))
tm <- c()
t0 <- proc.time()[["elapsed"]]
nonreg <- Mhpca(hd_obj = Hd(dddd_mv_noise, Z), method = "power", ncomp = 3,
                smooth_tuning = smooth_tuning, centerfns = F, alpha_orth = F,
                smoothing_type = "coefpen", smooth_GCV = T)
tm["HPCA"] <- proc.time()[["elapsed"]] - t0; t0 <- proc.time()[["elapsed"]]
reg <- Mhpca(hd_obj = Hd(dddd_mv_noise, w_half * Z), method = "power", ncomp = 3,
             smooth_tuning = smooth_tuning, sparse_tuning_u = sparse_tuning_u,
             sparse_tuning_fd = sparse_tuning_fd, centerfns = F, alpha_orth = F,
             sparse_tuning_nfd = sparse_tuning_nfd, smoothing_type = "coefpen",
             sparse_type_u = "SCAD", sparse_type_fd = "SCAD", sparse_type_nfd = "SCAD",
             nfold_u = 50, nfold_fd = 50, nfold_nfd = 50, sparse_CV = T, smooth_GCV = T,
             pen_u = T, pen_fd = T, pen_nfd = T, parallel = FALSE, sparse_iter = 1)
tm["ReHPCA"] <- proc.time()[["elapsed"]] - t0; t0 <- proc.time()[["elapsed"]]
# ---- FPCA-PACE (MFPCA package, uFPCA, 30 basis functions) on the curves only
pace <- MFPCA(multiFunData(list(funData(argvals = argval2, X = X))), M = 3,
              uniExpansions = list(list(type = "uFPCA", nbasis = 30, npc = 5)))
tm["FPCA-PACE"] <- proc.time()[["elapsed"]] - t0; t0 <- proc.time()[["elapsed"]]
# ---- SFPCA (Nie & Cao 2020), AIC-tuned, grid of run_sfpca.sh
b_sf <- create.bspline.basis(c(0, 1), 50); xfd <- Data2fd(argval2, t(X), b_sf)
tab <- expand.grid(lambda = c(0, 0.001, 0.002, 0.005, 0.01), gamma_R = c(1e-11, 1e-10, 1e-9)); best <- NULL
for (g in seq_len(nrow(tab))) {
  set.seed(2e6 + i)
  f <- tryCatch(sfpca_nc_fit(xfd, b_sf, 3, tab$lambda[g], 0, tab$gamma_R[g], 1e-8), error = function(e) e)
  if (inherits(f, "error") || !is.finite(f$AIC)) next
  if (is.null(best) || f$AIC < best$AIC) { best <- f; best$lambda <- tab$lambda[g]; best$gamma_R <- tab$gamma_R[g] }
}
tm["SFPCA"] <- proc.time()[["elapsed"]] - t0
# ---- common post-processing: unit mfd norm, sign aligned with the truth (as in Err(psi))
proc_curves <- function(pcm, mname) {
  do.call(rbind, lapply(1:3, function(j) {
    cond <- MHPCA::inprod_mfd(pcm[j], FPC_v[j]); sg <- (cond/abs(cond))[1, 1]
    pcj  <- pcm[j] * (1/MHPCA::norm_mfd(pcm[j]))
    err  <- MHPCA::norm_mfd(sg * pcj - (1/MHPCA::norm_mfd(FPC_v[j])) * FPC_v[j])
    ev <- pcj$eval(argval2); if (is.list(ev)) ev <- ev[[1]]
    data.frame(method = mname, component = j, t = argval2, value = sg * as.numeric(ev), err_psi = err, sign = sg)
  }))
}
curves <- rbind(
  proc_curves(nonreg$pc_hd$mf, "HPCA"), proc_curves(reg$pc_hd$mf, "ReHPCA"),
  proc_curves(MHPCA::mfd$new(argval2, t(pace$functions[[1]]@X), mdbs111), "FPCA-PACE"),
  proc_curves(MHPCA::mfd$new(argval2, eval.fd(argval2, best$estsn), mdbs111), "SFPCA"))
truth <- do.call(rbind, lapply(1:3, function(j) {
  ev <- ((1/MHPCA::norm_mfd(FPC_v[j])) * FPC_v[j])$eval(argval2); if (is.list(ev)) ev <- ev[[1]]
  data.frame(method = "True", component = j, t = argval2, value = as.numeric(ev), err_psi = 0, sign = 1) }))
gs <- group_sizes(N, sparse); grp <- rep(1:3, gs)
sg_of <- function(mname, j) curves$sign[curves$method == mname & curves$component == j][1]
scores <- do.call(rbind, lapply(c("HPCA", "ReHPCA"), function(mname) {
  res <- if (mname == "HPCA") nonreg else reg
  do.call(rbind, lapply(1:3, function(j) data.frame(method = mname, component = j, unit = seq_len(N), group = grp,
    true = Q[, j], est = sg_of(mname, j) * res$lsv[, j]))) }))
vload <- do.call(rbind, lapply(c("HPCA", "ReHPCA"), function(mname) {
  res <- if (mname == "HPCA") nonreg else reg; vn <- res$pc_hd$nf$data[[1]]
  do.call(rbind, lapply(1:3, function(j) { vj <- vn[j, ]; sg <- sign(sum(vj * V_z[j, ])); if (sg == 0) sg <- 1
    data.frame(method = mname, component = j, coord = seq_along(vj), true = V_z[j, ], est = sg * vj / sqrt(sum(vj^2))) })) }))
out <- list(setting = setting, rep = i, N = N, sparse = sparse, W = weights, noise = noise, w_half = w_half,
            curves = rbind(truth, curves), scores = scores, vload = vload, time = tm,
            sfpca_sel = c(lambda = best$lambda, gamma_R = best$gamma_R),
            sel = list(u = reg$sparse_tuning_u, fd = reg$sparse_tuning_fd, nfd = reg$sparse_tuning_nfd))
saveRDS(out, outfile)
print(aggregate(err_psi ~ method + component, data = curves, FUN = function(x) round(x[1], 5)))
print(tm)
