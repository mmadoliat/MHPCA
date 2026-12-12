# sim_task_hpcaw.R -- ablation for the HPCA simulation: unregularized HPCA (GCV smoothing only)
# fitted to the SAME data as the main run but with the vector part multiplied by w_half,
# i.e. the same relative weight of the two parts as used by ReHPCA. Data generation is copied
# verbatim from sim_task.R (set.seed(rep), same draw order).
# Usage: Rscript sim_task_hpcaw.R <ncores> <out.csv>
args <- commandArgs(trailingOnly = TRUE); ncores <- as.integer(args[1]); outcsv <- args[2]
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressPackageStartupMessages({library(MHPCA); library(fda); library(parallel)})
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

eval_id <- function(true_mask, est_vec, tol = 0) {      # from soroush_plot_nfd.R
  est_mask <- as.integer(abs(est_vec) > tol); p <- length(est_vec)
  z0 <- sum(true_mask == 0L); nz0 <- sum(true_mask == 1L)
  cz0 <- sum(true_mask == 0L & est_mask == 0L); cnz <- sum(true_mask == 1L & est_mask == 1L)
  c(true_zeros = z0, true_nonzeros = nz0, ciz = cz0, cinz = cnz,
    mcr = 1 - (cz0 + cnz) / p)                           # unrounded (original rounds to 2 dp)
}


run_one <- function(setting, i) {
idx <- setting - 1L
om <- idx %/% 27 + 1; L <- (idx %/% 9) %% 3 + 1; ind <- (idx %/% 3) %% 3 + 1; trend <- idx %% 3 + 1
Sparsity_level <- c(1, 2, 3); weights_level <- c(30, 60, 90)
Noise_level <- c(0.5, 0.3, 0.1); Sample_level <- c(500, 1000, 2000)
sparse <- Sparsity_level[om]; weights <- weights_level[L]; noise <- Noise_level[ind]; N <- Sample_level[trend]
{
  t0 <- proc.time()[["elapsed"]]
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


  ta <- proc.time()[["elapsed"]]
  res <- tryCatch({ utils::capture.output(o <- suppressMessages(
           Mhpca(hd_obj = Hd(dddd_mv_noise, w_half * Z), method = "power", ncomp = 3,
                 smooth_tuning = smooth_tuning, centerfns = F, alpha_orth = F,
                 smoothing_type = "coefpen", smooth_GCV = T))); o }, error = function(e) e)
  tb <- proc.time()[["elapsed"]]
  if (inherits(res, "error")) return(data.frame(setting = setting, rep = i, component = NA, err_psi = NA, err_v = NA,
                                                w_half = w_half, time = tb - ta, error = conditionMessage(res)))
  pcm <- res$pc_hd$mf; vn <- res$pc_hd$nf$data[[1]]
  out <- list()
  for (j in 1:3) {
    cond <- MHPCA::inprod_mfd(pcm[j], FPC_v[j])
    pcj  <- pcm[j] * (1/MHPCA::norm_mfd(pcm[j]))
    err  <- MHPCA::norm_mfd((cond/abs(cond))[1, 1] * pcj - (1/MHPCA::norm_mfd(FPC_v[j])) * FPC_v[j])
    vj <- vn[j, ]; vt <- V_z[j, ]; sgn <- sign(sum(vj * vt)); if (sgn == 0) sgn <- 1
    err_v <- sqrt(sum((sgn * vj / sqrt(sum(vj^2)) - vt)^2))
    out[[j]] <- data.frame(setting = setting, N = N, sparse = sparse, weights = weights, noise = noise, rep = i,
                           method = "HPCA_w", component = j, err_psi = err, err_v = err_v,
                           w_half = w_half, time = tb - ta, error = "")
  }
  do.call(rbind, out)
}
}
grid <- expand.grid(rep = 1:100, setting = 1:81)
ord <- order(-((grid$setting - 1) %% 3), grid$rep)      # largest N first for load balance
res <- mclapply(ord, function(k) tryCatch(run_one(grid$setting[k], grid$rep[k]),
                error = function(e) data.frame(setting = grid$setting[k], rep = grid$rep[k], component = NA,
                  err_psi = NA, err_v = NA, w_half = NA, time = NA, error = conditionMessage(e))),
                mc.cores = ncores, mc.preschedule = FALSE)
cols <- c("setting","N","sparse","weights","noise","rep","method","component","err_psi","err_v","w_half","time","error")
res <- lapply(res, function(d) { for (cc in setdiff(cols, names(d))) d[[cc]] <- NA; d[, cols] })
out <- do.call(rbind, res)
write.csv(out, outcsv, row.names = FALSE)
message(sprintf("done: %d rows, %d errors", nrow(out), sum(out$error != "" & !is.na(out$error))))
