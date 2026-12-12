# yeast_v2_fits.R -- fits needed for the revised yeast figures (run on raj, R 4.2.2, MHPCA mhpca-refactor).
# Unregularized and smooth-only HPCA variants with the data, centering, 16 B-splines and omega of the main fit
# (pap_omega_1se); HFV-PCA (re-implementation following Jang 2021, see below); SupSFPCA and SupPCA (R package SuperPCA 0.4.0).
# Input : yeast_info.rds (x = 542 x 106 TF binding, y = 542 x 18 alpha-factor log ratios, omega_paper, G, Craw)
# Output: yeast_v2_fits_<parts>.rds (env PARTS = any of mhpca,hfv,sup; PARTS=suppca runs SupPCA only)
suppressPackageStartupMessages({library(MHPCA); library(fda)})
info <- readRDS("yeast_info.rds"); x <- info$x; y <- info$y
t0 <- 0; t1 <- 119; tg <- seq(t0, t1, length.out = ncol(y)); tt <- seq(t0, t1, length.out = 239)
bb <- fda::create.bspline.basis(c(t0, t1), 16)
w  <- info$omega_paper                                   # 0.687: equal total variation of the two parts
hd <- Hd(mfd$new(tg, t(y) * sqrt(w), basismfd$new(bb)), nfd(x))
G  <- fda::inprod(bb, bb); P2 <- fda::bsplinepen(bb, 2)
Xc <- scale(x, scale = FALSE)                          # centered TF binding scores
A  <- 2^(-10:1)
parts <- Sys.getenv("PARTS", "mhpca,hfv,sup")     # run the parts separately if wanted
out <- list(omega = w, tt = tt, tg = tg, G = G, P2 = P2,
            df = data.frame(log2a = -10:20, df = sapply(2^(-10:20), function(a) sum(diag(solve(G + a * P2, G))))))

extract <- function(res, time) {
  ev <- res$pc_hd$eval(tt); if (is.list(ev)) ev <- ev[[1]]
  list(time = time, values = res$values, lsv = unclass(res$lsv), fcoef = unclass(res$pc_hd$mf$coefs)[[1]] %||% unclass(res$pc_hd$mf$coefs),
       vload = unclass(res$pc_hd$nf$data[[1]]), feval = ev, scores = unclass(t(inprod_hd(res$pc_hd, hd))),
       sel_alpha = tryCatch(unlist(res$smooth_tuning), error = function(e) NA), GCVs = tryCatch(res$GCVs, error = function(e) NULL))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
run_mhpca <- function(...) {
  set.seed(123)
  tm <- system.time(invisible(capture.output(res <- suppressMessages(Mhpca(hd_obj = hd, method = "power", ncomp = 4, centerfns = TRUE,
          alpha_orth = FALSE, smoothing_type = "basispen", parallel = FALSE, ...)))))
  extract(res, tm[["elapsed"]])
}
if (grepl("mhpca", parts)) {
# (1) Unregularized hybrid PCA: no roughness penalty (alpha = 0), no sparsity
out$unreg  <- run_mhpca(smooth_tuning = list(a1 = 0), smooth_GCV = FALSE, sparse_CV = FALSE)
# (2) Smooth: roughness penalty only, alpha from the grid of the main fit by GCV, no sparsity
out$smooth <- run_mhpca(smooth_tuning = list(a1 = A), smooth_GCV = TRUE, sparse_CV = FALSE)
cat("unreg/smooth done; smooth alpha:", out$smooth$sel_alpha, "\n")

# (3) Check: unregularized hybrid PCA by a direct SVD of Z = [X_c, C_c^T G^{1/2}] (Section 5 basis representation)
eg <- eigen(G, symmetric = TRUE); Gh <- eg$vectors %*% diag(sqrt(eg$values)) %*% t(eg$vectors); Ghi <- solve(Gh)
C  <- info$Craw * sqrt(w); Cc <- C - rowMeans(C)
Z  <- cbind(Xc, t(Cc) %*% Gh); sv <- svd(Z, nu = 4, nv = 4)
B  <- fda::eval.basis(tt, bb)
out$svd <- list(d = sv$d, v_tf = sv$v[1:ncol(x), ], fcoef = Ghi %*% sv$v[-(1:ncol(x)), ], u = sv$u,
                feval = B %*% (Ghi %*% sv$v[-(1:ncol(x)), ]), total_SS = sum(Z^2))

}
if (grepl("hfv", parts)) {
# (4) HFV-PCA (Jang 2021, Stat. Med. 40:5152). The code used for the earlier figure (happ_hpca_file.R) is not available,
#     so the method is re-implemented from its estimation scheme: univariate FPCA of the curves (PACE, MFPCA package,
#     pve = 0.99), then the eigen-decomposition of the covariance of [omega^{1/2} * FPC scores, centered TF scores].
#     The same omega as HPCA weights the functional part; all 106 TF coordinates are kept.
suppressPackageStartupMessages({library(funData); library(MFPCA)})
fdat <- funData::funData(argvals = list(tg), X = y)
pace <- MFPCA::PACE(fdat, nbasis = 10, pve = 0.99)
phi  <- pace$functions@X                                   # npc x 18, orthonormal in L2[0,119]
xi   <- pace$scores                                        # 542 x npc
H    <- cbind(sqrt(w) * xi, Xc)
eh   <- eigen(crossprod(H) / (nrow(H) - 1), symmetric = TRUE)
M    <- ncol(xi)
out$hfv <- list(npc = M, values = eh$values[1:4], psi_tg = t(phi) %*% eh$vectors[1:M, 1:4], v_tf = eh$vectors[-(1:M), 1:4],
                scores = H %*% eh$vectors[, 1:4], pace_pve = pace$npc)
cat("HFV-PCA: npc", M, "\n")

}
if (grepl("sup", parts)) {
# (5) SupSFPCA and SupPCA (Li et al. 2016) from SuperPCA 0.4.0: primary data X = centered expression (542 x 18),
#     supervision Y = centered TF binding (542 x 106), rank 4, package defaults.
suppressPackageStartupMessages(library(SuperPCA))
Yc <- scale(y, scale = FALSE)
if (parts != "suppca") {
  tm1 <- system.time(sf <- tryCatch(SupSFPCA(Xc, Yc, 4), error = function(e) e))
  out$supsfpca <- if (inherits(sf, "error")) list(error = conditionMessage(sf)) else c(sf[intersect(names(sf), c("B", "V", "U", "se2", "Sf"))], time = tm1[["elapsed"]])
}
# Compatibility shim: SuperPCA 0.4.0's SupPCA calls timeSeries::colStdevs, which current timeSeries no longer exports.
# It is replaced by the identical column standard deviation apply(z, 2, sd); the method itself is unchanged.
SupPCA_fix <- SuperPCA::SupPCA
src <- gsub("timeSeries::colStdevs", "(function(z) apply(z, 2, stats::sd))", deparse(SupPCA_fix), fixed = TRUE)
SupPCA_fix <- eval(parse(text = src)); environment(SupPCA_fix) <- asNamespace("SuperPCA")
tm2 <- system.time(sp <- tryCatch(SupPCA_fix(Xc, Yc, 4), error = function(e) e))
out$suppca <- if (inherits(sp, "error")) list(error = conditionMessage(sp)) else c(sp[intersect(names(sp), c("B", "V", "U", "se2", "Sf"))], time = tm2[["elapsed"]])
cat("SupSFPCA:", if (is.null(out$supsfpca)) "not run" else if (is.null(out$supsfpca$error)) "ok" else out$supsfpca$error, " SupPCA:", if (is.null(out$suppca$error)) "ok" else out$suppca$error, "\n")
}
out$sessionInfo <- capture.output(sessionInfo())
saveRDS(out, paste0("yeast_v2_fits_", gsub(",", "_", parts), ".rds"))
cat("DONE\n")
