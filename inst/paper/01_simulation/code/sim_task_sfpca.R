# =============================================================================
# sim_task_sfpca.R -- Nie & Cao (2020) sparse FPCA baseline (curves only) for the
# replication of HPC code/mhpca_simulation.R (v6) with the
# MHPCA mhpca-refactor branch. Data generation is copied line-by-line from the
# original (same set.seed(i) per replicate, same draw order), so each
# replicate's data set is identical to the original run. Only the Mhpca()
# argument names are mapped to the refactor API:
#   K_fold_* -> nfold_*, penalize_* -> pen_*, n_cores -> parallel (off; we
#   parallelize over replicates instead).
# Usage: Rscript sim_task.R <setting 1..81> <rep_from> <rep_to> <ncores> <outdir>
# Setting index uses the same mapping as slurm_mhpca.sh.
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
setting <- as.integer(args[1]); rep_from <- as.integer(args[2]); rep_to <- as.integer(args[3])
ncores  <- as.integer(args[4]); outdir <- args[5]
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressPackageStartupMessages({library(MHPCA); library(fda); library(parallel); library(DiceKriging)})
source("sfpca_nc.R")

idx <- setting - 1L
om <- idx %/% 27 + 1; L <- (idx %/% 9) %% 3 + 1; ind <- (idx %/% 3) %% 3 + 1; trend <- idx %% 3 + 1
Sparsity_level <- c(1, 2, 3); weights_level <- c(30, 60, 90)
Noise_level <- c(0.5, 0.3, 0.1); Sample_level <- c(500, 1000, 2000)
sparse <- Sparsity_level[om]; weights <- weights_level[L]; noise <- Noise_level[ind]; N <- Sample_level[trend]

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


one_rep <- function(i) {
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
  # ---- Nie & Cao (2020) sparse FPCA on the curves only ----
  nb <- as.integer(Sys.getenv("SFPCA_NBASIS", "50"))
  b_sf <- create.bspline.basis(c(0, 1), nb)
  xfd <- Data2fd(argval2, t(X), b_sf)
  lambdas <- as.numeric(strsplit(Sys.getenv("SFPCA_LAMBDAS", "0,0.01,0.03,0.1,0.3,1,3"), ",")[[1]])
  gRs     <- as.numeric(strsplit(Sys.getenv("SFPCA_GAMMAR", "1e-9,1e-7,1e-5"), ",")[[1]])
  ridge   <- as.numeric(Sys.getenv("SFPCA_RIDGE", "0"))
  pca_lam <- as.numeric(Sys.getenv("SFPCA_PCALAM", "1e-8"))
  pilot   <- Sys.getenv("SFPCA_PILOT", "0") == "1"
  errfun <- function(estsn) {
    Fm <- t(eval.fd(argval2, estsn))                         # 3 x 200 on the same grid
    pcm <- MHPCA::mfd$new(argval2, t(Fm), mdbs111)           # same 150-B-spline representation as FPC_v
    sapply(1:3, function(j) {                                 # identical Err(psi) formula to sim_task.R
      cond <- MHPCA::inprod_mfd(pcm[j], FPC_v[j]); pcj <- pcm[j] * (1/MHPCA::norm_mfd(pcm[j]))
      MHPCA::norm_mfd((cond/abs(cond))[1, 1] * pcj - (1/MHPCA::norm_mfd(FPC_v[j])) * FPC_v[j]) })
  }
  zero_share <- function(estsn) {                            # share of grid set exactly to 0, inside / outside true support
    ev <- eval.fd(argval2, estsn); tz <- abs(V1) < 1e-12
    rbind(true_zero = sapply(1:3, function(j) mean(abs(ev[tz[, j], j]) < 1e-10)),
          true_nonzero = sapply(1:3, function(j) mean(abs(ev[!tz[, j], j]) < 1e-10)))
  }
  t1 <- proc.time()[["elapsed"]]
  grid_rows <- list(); best <- NULL
  tab <- expand.grid(lambda = lambdas, gamma_R = gRs)
  for (g in seq_len(nrow(tab))) {
    set.seed(2e6 + i)                                          # fscad uses a random start
    f <- tryCatch(sfpca_nc_fit(xfd, b_sf, 3, tab$lambda[g], ridge, tab$gamma_R[g], pca_lam), error = function(e) e)
    if (inherits(f, "error") || !is.finite(f$AIC)) { grid_rows[[g]] <- data.frame(tab[g, ], AIC = NA, e1 = NA, e2 = NA, e3 = NA); next }
    e <- if (pilot) errfun(f$estsn) else rep(NA_real_, 3)
    grid_rows[[g]] <- data.frame(tab[g, ], AIC = f$AIC, e1 = e[1], e2 = e[2], e3 = e[3])
    if (is.null(best) || f$AIC < best$AIC) { best <- f; best$lambda <- tab$lambda[g]; best$gamma_R <- tab$gamma_R[g] }
  }
  t2 <- proc.time()[["elapsed"]]
  rows <- list(); errs <- character()
  if (is.null(best)) errs <- "SFPCA: no grid point converged" else {
    e <- errfun(best$estsn); zs <- zero_share(best$estsn)
    for (j in 1:3) rows[[j]] <- data.frame(setting = setting, N = N, sparse = sparse, weights = weights, noise = noise,
      rep = i, method = "SFPCA", component = j, err_psi = e[j], sel_lambda = best$lambda, sel_gammaR = best$gamma_R,
      zero_in_true_zero = zs["true_zero", j], zero_in_true_nonzero = zs["true_nonzero", j], stringsAsFactors = FALSE)
  }
  list(metrics = do.call(rbind, rows), grid = do.call(rbind, grid_rows), errors = errs, rep = i,
       time = c(data = t1 - t0, sfpca = t2 - t1))
}

nam <- sprintf("sfpca_set%02d_N%d_sp%d_W%d_noise%.1f_reps%03d-%03d", setting, N, sparse, weights, noise, rep_from, rep_to)
message("Running ", nam, " on ", ncores, " cores")
out <- mclapply(rep_from:rep_to, function(i) tryCatch(one_rep(i), error = function(e) list(fatal = conditionMessage(e), rep = i)),
                mc.cores = ncores, mc.preschedule = FALSE)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
saveRDS(out, file.path(outdir, paste0(nam, ".rds")))
ok <- sum(vapply(out, function(o) is.null(o$fatal), logical(1)))
message(sprintf("Saved %s: %d/%d replicates ok", nam, ok, length(out)))
