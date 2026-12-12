# =============================================================================
# sim_task_base.R -- baselines (PCA/sPCA on vector part, Happ-Greven MFPCA on curves)
# for the replication of HPC code/mhpca_simulation.R (v6) with the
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
suppressPackageStartupMessages({library(MHPCA); library(fda); library(parallel); library(funData); library(MFPCA)})
# MFPCA (Happ & Greven 2018) variants fitted to the curves only; set with env var MFPCA_VARIANTS
mf_all <- list(
  MFPCA_u10  = list(type = "uFPCA", nbasis = 10, npc = 5),
  MFPCA_u30  = list(type = "uFPCA", nbasis = 30, npc = 5),
  MFPCA_ps50 = list(type = "splines1Dpen", k = 50))
mf_use <- strsplit(Sys.getenv("MFPCA_VARIANTS", paste(names(mf_all), collapse = ",")), ",")[[1]]
do_vec <- Sys.getenv("DO_VEC", "1") == "1"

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
  # ---- data generation: identical code and RNG order to sim_task.R / mhpca_simulation.R ----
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
  X <- t(scaling_factor_tfunction * t(X))          # same scaled curves that HPCA/ReHPCA were fitted to
  FPC_v <- MHPCA::mfd$new(argval2, V1, mdbs111)
  N_m = weights
  u1 = c(rnorm(N_m/3, mean = 5, sd = 0.1), rep(0, N_m/3), rep(0, N_m/3))
  u2 = c(rep(0, N_m/3), rnorm(N_m/3, mean = 3, sd = 0.1), rep(0, N_m/3))
  u3 = c(rep(0, N_m/3), rep(0, N_m/3), rnorm(N_m/3, mean = 1, sd = 0.1))
  V_z = rbind(u1/norm(u1, type = "2"), u2/norm(u2, type = "2"), u3/norm(u3, type = "2"))
  Z = Q %*% diag(c(70, 65, 60)) %*% V_z + matrix(rnorm(N * length(V_z[1, ]), sd = noise), nrow = N)
  scaling_factor_vector <- 1/sqrt(mean(diag(var(Z)))); z <- scaling_factor_vector * Z; Z = nfd(z)
  sparse_tuning_u = as.integer(seq(from = 1, by = N/10, length.out = 10))
  sparse_tuning_nfd <- as.integer(seq(0, N_m - 1, length.out = 7))

  fit <- function(expr) tryCatch({ utils::capture.output(o <- suppressMessages(expr)); o },
                                 error = function(e) e)
  # ---- functional-only: Happ & Greven MFPCA on the scaled curves (one element on [0,1]) ----
  mfd_dat <- multiFunData(list(funData(argvals = argval2, X = X)))
  mf_fit <- list(); mf_time <- c()
  for (nm in mf_use) {
    t1 <- proc.time()[["elapsed"]]
    mf_fit[[nm]] <- fit(MFPCA(mfd_dat, M = 3, uniExpansions = list(mf_all[[nm]])))
    mf_time[nm] <- proc.time()[["elapsed"]] - t1
  }
  # ---- vector-only models: Hd(Z) -> ordinary PCA / sparse PCA ----
  ta <- proc.time()[["elapsed"]]
  pca <- if (do_vec) fit(Mhpca(hd_obj = Hd(Z), method = "power", ncomp = 3, centerfns = F, alpha_orth = F)) else NULL
  tb <- proc.time()[["elapsed"]]
  set.seed(1e6 + i)    # own seed for the CV folds, independent of other fits
  spca <- if (!do_vec) NULL else fit(Mhpca(hd_obj = Hd(Z), method = "power", ncomp = 3, centerfns = F, alpha_orth = F,
                    sparse_tuning_u = sparse_tuning_u, sparse_tuning_nfd = sparse_tuning_nfd,
                    sparse_type_u = "SCAD", sparse_type_nfd = "SCAD", nfold_u = 50, nfold_nfd = 50,
                    sparse_CV = T, pen_u = T, pen_nfd = T, parallel = FALSE, sparse_iter = 1))
  tc <- proc.time()[["elapsed"]]

  gs <- group_sizes(N, sparse); grp <- rep(1:3, gs); zero_grp <- c(3L, 1L, 2L)
  rows <- list(); errs <- character()
  for (nm in names(mf_fit)) {
    res <- mf_fit[[nm]]
    if (inherits(res, "error")) { errs <- c(errs, paste(nm, conditionMessage(res))); next }
    Fm <- res$functions[[1]]@X                         # 3 x 200 eigenfunctions on argval2
    pcm <- MHPCA::mfd$new(argval2, t(Fm), mdbs111)       # same B-spline representation as FPC_v
    for (j in 1:3) {                                     # identical Err(psi) formula to sim_task.R
      cond <- MHPCA::inprod_mfd(pcm[j], FPC_v[j])
      pcj  <- pcm[j] * (1/MHPCA::norm_mfd(pcm[j]))
      err  <- MHPCA::norm_mfd((cond/abs(cond))[1, 1] * pcj - (1/MHPCA::norm_mfd(FPC_v[j])) * FPC_v[j])
      rows[[length(rows) + 1]] <- data.frame(setting = setting, N = N, sparse = sparse, weights = weights,
        noise = noise, rep = i, method = nm, component = j, err_psi = err, err_v = NA_real_,
        true_zeros = NA_real_, true_nonzeros = NA_real_, ciz = NA_real_, cinz = NA_real_, mcr = NA_real_,
        score_zero_truegrp = NA_real_, score_zero_other = NA_real_, sel_u = NA_real_, sel_fd = NA_real_,
        sel_nfd = NA_real_, sel_alpha = NA_real_, stringsAsFactors = FALSE)
    }
  }
  for (mname in if (do_vec) c("PCA", "sPCA") else character()) {
    res <- if (mname == "PCA") pca else spca
    if (inherits(res, "error")) { errs <- c(errs, paste(mname, conditionMessage(res))); next }
    pc <- res$pc_hd
    vn <- if (inherits(pc, "hd")) pc$nf$data[[1]] else pc$data[[1]]   # ncomp x W
    if (nrow(vn) != 3 && ncol(vn) == 3) vn <- t(vn)
    lsv <- res$lsv
    for (j in 1:3) {
      vj <- vn[j, ]; vt <- V_z[j, ]
      sgn <- sign(sum(vj * vt)); if (sgn == 0) sgn <- 1
      err_v <- sqrt(sum((sgn * vj / sqrt(sum(vj^2)) - vt)^2))
      id <- eval_id(as.integer(vt != 0), vj)
      uj <- lsv[, j]
      rows[[length(rows) + 1]] <- data.frame(
        setting = setting, N = N, sparse = sparse, weights = weights, noise = noise, rep = i,
        method = mname, component = j, err_psi = NA_real_, err_v = err_v,
        true_zeros = id[["true_zeros"]], true_nonzeros = id[["true_nonzeros"]],
        ciz = id[["ciz"]], cinz = id[["cinz"]], mcr = id[["mcr"]],
        score_zero_truegrp = mean(uj[grp == zero_grp[j]] == 0), score_zero_other = mean(uj[grp != zero_grp[j]] == 0),
        sel_u = if (mname == "sPCA") as.numeric(unlist(res$sparse_tuning_u[[j]]))[1] else NA_real_,
        sel_fd = NA_real_,
        sel_nfd = if (mname == "sPCA") as.numeric(unlist(res$sparse_tuning_nfd[[j]]))[1] else NA_real_,
        sel_alpha = NA_real_, stringsAsFactors = FALSE)
    }
  }
  list(metrics = do.call(rbind, rows), errors = errs,
       time = c(data = ta - t0 - sum(mf_time), mf_time, pca = tb - ta, spca = tc - tb))
}

nam <- sprintf("base_set%02d_N%d_sp%d_W%d_noise%.1f_reps%03d-%03d", setting, N, sparse, weights, noise, rep_from, rep_to)
message("Running ", nam, " on ", ncores, " cores")
out <- mclapply(rep_from:rep_to, function(i) tryCatch(one_rep(i), error = function(e) list(fatal = conditionMessage(e), rep = i)),
                mc.cores = ncores, mc.preschedule = FALSE)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
saveRDS(out, file.path(outdir, paste0(nam, ".rds")))
ok <- sum(vapply(out, function(o) is.null(o$fatal), logical(1)))
message(sprintf("Saved %s: %d/%d replicates ok", nam, ok, length(out)))
