# =============================================================================
# brca_hpca_fit.R -- regularized HPCA of TCGA BRCA hybrid data:
#   functional part: HOXA-cluster 450k methylation (beta) curve over hg19 chr7 position
#   vector part    : expression (log2 RSEM+1, z-scored) of 67 genes
# Protocol mirrors the yeast analysis of the paper (Sec. 7): B-spline basis, centring,
# omega = (total variation of vector part)/(total variation of functional part) applied
# as omega^{1/2} on the functional part, sequential power algorithm, roughness by GCV,
# degrees of sparsity of scores / B-spline coefficients / gene loadings by K-fold CV.
#
# Usage: Rscript brca_hpca_fit.R <mode> <outdir> [key=value ...]
#   mode = main        full protocol (smoothing GCV + SCAD sparsity CV)
#          smooth      smoothing only (GCV), for sensitivity variants
#          boot_cv     bootstrap resample (seed=b) + full protocol re-tuned
#          sub_cv      80% subsample without replacement (seed=2000+b) + full protocol re-tuned
#          boot_fixed  bootstrap resample (seed=b) with tuning fixed at main-fit values
#   keys: K (60) domain (coord|index) knots (quantile|uniform) nfold (50) ncomp (4)
#         wmult (1) b (bootstrap index) ncores (1) tuning (path to main tuning csv)
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]; outdir <- args[2]
kv <- list(K = "60", domain = "coord", knots = "quantile", nfold = "50", ncomp = "4",
           wmult = "1", b = "0", ncores = "1", tuning = "", pick = "1se", ugrid = "20")
for (a in args[-(1:2)]) { p <- strsplit(a, "=")[[1]]; kv[[p[1]]] <- p[2] }
K <- as.integer(kv$K); nfold <- as.integer(kv$nfold); ncomp <- as.integer(kv$ncomp)
wmult <- as.numeric(kv$wmult); b <- as.integer(kv$b); ncores <- as.integer(kv$ncores)
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressPackageStartupMessages({library(MHPCA); library(fda)})
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
tag <- if (grepl("^boot|^sub", mode)) sprintf("%s_b%03d", mode, b) else mode
if (!is.null(kv$tag)) tag <- kv$tag
logf <- function(...) { m <- sprintf(...); message(m); cat(m, "\n", file = file.path(outdir, paste0(tag, "_log.txt")), append = TRUE) }

beta <- as.matrix(read.csv("brca_hoxa_beta_filtered.csv", row.names = 1, check.names = FALSE))
expr <- as.matrix(read.csv("brca_hoxa_expr.csv", row.names = 1, check.names = FALSE))
probes <- read.csv("brca_hoxa_probes_filtered.csv")
stopifnot(identical(rownames(beta), rownames(expr)), identical(colnames(beta), probes$probe))
N <- nrow(beta); P <- ncol(beta); W <- ncol(expr)

idx <- seq_len(N)
if (grepl("^boot", mode)) { set.seed(1000 + b); idx <- sample.int(N, N, replace = TRUE) }
if (mode == "sub_cv") { set.seed(2000 + b); idx <- sort(sample.int(N, round(0.8 * N), replace = FALSE)) }
N <- length(idx)
beta <- beta[idx, , drop = FALSE]; expr <- expr[idx, , drop = FALSE]

# ---- domain and basis --------------------------------------------------------
argv <- if (kv$domain == "coord") probes$t else (seq_len(P) - 1) / (P - 1)
if (kv$knots == "quantile") {
  br <- unique(c(0, quantile(argv, probs = seq(0, 1, length.out = K - 2))[-c(1, K - 2)], 1))
  bs <- create.bspline.basis(c(0, 1), norder = 4, breaks = br)
} else bs <- create.bspline.basis(c(0, 1), nbasis = K, norder = 4)
stopifnot(bs$nbasis == K)
mbs <- basismfd$new(bs)

# ---- centring, standardization, omega ---------------------------------------
Xc <- sweep(beta, 2, colMeans(beta))                 # centred beta curves (probe-wise)
Zs <- scale(expr)                                     # each gene centred and scaled to unit variance
mf0 <- MHPCA::mfd$new(argv, t(Xc), mbs); mv0 <- MHPCA::mvmfd$new(list(mf0))
ss_y <- sum(norm_mvmfd(mv0)^2)                         # sum_i ||y_i - ybar||_H^2 (curves already centred)
ss_x <- sum(Zs^2)                                      # sum_i ||x_i - xbar||^2
omega <- wmult * ss_x / ss_y
mf <- MHPCA::mfd$new(argv, t(sqrt(omega) * Xc), mbs); mv <- MHPCA::mvmfd$new(list(mf))
Z <- nfd(Zs)
logf("mode=%s N=%d P=%d W=%d K=%d domain=%s knots=%s nfold=%d ncomp=%d ss_y=%.4f ss_x=%.1f omega=%.3f (wmult=%.2f)",
     mode, N, P, W, K, kv$domain, kv$knots, nfold, ncomp, ss_y, ss_x, omega, wmult)

# ---- tuning grids ---------------------------------------------------------------
alpha_grid <- 2^seq(-30, 8, by = 1)
sp_u   <- as.integer(seq(0, N - 8, by = as.integer(kv$ugrid)))   # number of zero scores
sp_fd  <- 0:(K - 2)                                  # number of zero B-spline coefficients
sp_nfd <- 0:(W - 2)                                  # number of zero gene loadings
if (ncores > 1) { doParallel::registerDoParallel(ncores) }
quiet <- function(e) tryCatch({ utils::capture.output(o <- suppressMessages(suppressWarnings(e))); o },
                              error = function(err) err)
t0 <- proc.time()[["elapsed"]]
if (mode %in% c("main", "boot_cv", "sub_cv")) {
  fit <- quiet(Mhpca(hd_obj = Hd(mv, Z), method = "power", ncomp = ncomp,
                     smooth_tuning = list(a1 = alpha_grid),
                     sparse_tuning_u = sp_u, sparse_tuning_fd = sp_fd, sparse_tuning_nfd = sp_nfd,
                     centerfns = FALSE, alpha_orth = FALSE, smoothing_type = "basispen",
                     sparse_type_u = "SCAD", sparse_type_fd = "SCAD", sparse_type_nfd = "SCAD",
                     nfold_u = nfold, nfold_fd = nfold, nfold_nfd = nfold, cv.pick = kv$pick,
                     sparse_CV = TRUE, smooth_GCV = TRUE, pen_u = TRUE, pen_fd = TRUE, pen_nfd = TRUE,
                     parallel = ncores > 1, sparse_iter = 1))
} else if (mode == "smooth") {
  fit <- quiet(Mhpca(hd_obj = Hd(mv, Z), method = "power", ncomp = ncomp,
                     smooth_tuning = list(a1 = alpha_grid), centerfns = FALSE, alpha_orth = FALSE,
                     smoothing_type = "basispen", smooth_GCV = TRUE))
} else if (mode == "boot_fixed") {
  tu <- read.csv(kv$tuning)
  fit <- quiet(Mhpca(hd_obj = Hd(mv, Z), method = "power", ncomp = ncomp,
                     smooth_tuning = list(a1 = tu$alpha[seq_len(ncomp)]),
                     sparse_tuning_u = tu$sel_u[seq_len(ncomp)], sparse_tuning_fd = tu$sel_fd[seq_len(ncomp)],
                     sparse_tuning_nfd = tu$sel_nfd[seq_len(ncomp)],
                     centerfns = FALSE, alpha_orth = FALSE, smoothing_type = "basispen",
                     sparse_type_u = "SCAD", sparse_type_fd = "SCAD", sparse_type_nfd = "SCAD",
                     sparse_CV = FALSE, smooth_GCV = FALSE, pen_u = TRUE, pen_fd = TRUE, pen_nfd = TRUE))
}
el <- proc.time()[["elapsed"]] - t0
if (inherits(fit, "error")) { logf("ERROR: %s", conditionMessage(fit)); quit(status = 1) }
logf("fit done in %.1f s; fields: %s", el, paste(names(fit), collapse = ","))
if (mode %in% c("main", "smooth")) saveRDS(fit, file.path(outdir, paste0(tag, "_fit.rds")))

# ---- export ---------------------------------------------------------------------
num1 <- function(x) { x <- unlist(x); if (length(x)) as.numeric(x)[1] else NA }
get1 <- function(lst, j) { if (is.null(lst) || length(lst) < j) NA else num1(lst[[j]]) }
pcm <- fit$pc_hd$mf; vn <- fit$pc_hd$nf$data[[1]]
evalj <- function(j, tt) { ev <- pcm[j]$eval(tt); if (is.list(ev)) ev <- ev[[1]]; as.numeric(ev) }
tf <- seq(0, 1, length.out = 2001)
fl  <- sapply(seq_len(ncomp), evalj, tt = argv)
flf <- sapply(seq_len(ncomp), evalj, tt = tf)
cf <- tryCatch(sapply(seq_len(ncomp), function(j) { cc <- pcm[j]$coefs; if (is.list(cc)) cc <- cc[[1]]; as.numeric(cc) }),
               error = function(e) matrix(NA, K, ncomp))
if (is.null(dim(cf))) cf <- matrix(NA, K, ncomp)
colnames(fl) <- colnames(flf) <- colnames(cf) <- paste0("PC", seq_len(ncomp))
write.csv(data.frame(probe = probes$probe, pos = probes$pos, t = argv, fl), file.path(outdir, paste0(tag, "_fd_loadings.csv")), row.names = FALSE)
write.csv(data.frame(t = tf, flf), file.path(outdir, paste0(tag, "_fd_loadings_fine.csv")), row.names = FALSE)
write.csv(data.frame(k = seq_len(nrow(cf)), cf), file.path(outdir, paste0(tag, "_fd_coefs.csv")), row.names = FALSE)
vv <- t(vn); colnames(vv) <- paste0("PC", seq_len(ncomp))
write.csv(data.frame(gene = colnames(expr), vv), file.path(outdir, paste0(tag, "_nfd_loadings.csv")), row.names = FALSE)
sc <- fit$lsv; colnames(sc) <- paste0("PC", seq_len(ncomp))
write.csv(data.frame(sample = rownames(beta), sc), file.path(outdir, paste0(tag, "_scores.csv")), row.names = FALSE)
tun <- data.frame(comp = seq_len(ncomp),
  alpha = sapply(seq_len(ncomp), function(j) get1(fit$smooth_tuning, j)),
  sel_u = sapply(seq_len(ncomp), function(j) get1(fit$sparse_tuning_u, j)),
  sel_fd = sapply(seq_len(ncomp), function(j) get1(fit$sparse_tuning_fd, j)),
  sel_nfd = sapply(seq_len(ncomp), function(j) get1(fit$sparse_tuning_nfd, j)),
  fd_norm = sapply(seq_len(ncomp), function(j) MHPCA::norm_mfd(pcm[j])),
  nfd_norm = sqrt(rowSums(vn^2)),
  n_zero_scores = colSums(sc == 0), n_zero_genes = rowSums(vn == 0),
  n_zero_coefs = colSums(abs(cf) < 1e-12), n_zero_probes = colSums(abs(fl) < 1e-12))
tun$value <- tryCatch(as.numeric(fit$values)[seq_len(ncomp)], error = function(e) NA)
tun$omega <- omega; tun$K <- K; tun$domain <- kv$domain; tun$knots <- kv$knots; tun$nfold <- nfold
tun$time_s <- el; tun$mode <- mode; tun$b <- b; tun$ss_y <- ss_y; tun$ss_x <- ss_x; tun$wmult <- wmult
write.csv(tun, file.path(outdir, paste0(tag, "_tuning.csv")), row.names = FALSE)
for (nm in c("CVs_u", "CVs_fd", "CVs_nfd", "GCVs")) {
  x <- fit[[nm]]
  if (!is.null(x)) saveRDS(x, file.path(outdir, paste0(tag, "_", nm, ".rds")))
}
print(tun)
logf("done")
