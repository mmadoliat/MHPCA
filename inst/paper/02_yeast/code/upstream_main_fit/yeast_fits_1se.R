
suppressPackageStartupMessages({library(MHPCA); library(fda); library(parallel)})
d <- readRDS("yeast_xy.rds"); x <- d$x; colnames(x) <- sub("_YPD$","",colnames(x)); y <- d$y
t0 <- 0; t1 <- 119; tg <- seq(t0, t1, length.out = ncol(y))
bb <- fda::create.bspline.basis(c(t0,t1), 16)
G <- fda::inprod(bb, bb)
tt <- seq(t0, t1, length.out = 239)
# block totals in raw units
mf_raw <- mfd$new(tg, t(y), basismfd$new(bb))
Craw <- mf_raw$coefs                       # 16 x 542
Cc <- Craw - rowMeans(Craw)
SSf_raw <- sum(diag(t(Cc) %*% G %*% Cc))
SSx_raw <- sum(scale(x, scale = FALSE)^2)
omega_paper <- SSx_raw / SSf_raw
s2y <- mean(diag(var(t(y)))); s2x <- mean(diag(var(x)))
info <- list(SSf_raw = SSf_raw, SSx_raw = SSx_raw, omega_paper = omega_paper,
             s2y_code = s2y, s2x_code = s2x, omega_code_equiv = s2x / s2y,
             share_fun_code = (SSf_raw/s2y) / (SSf_raw/s2y + SSx_raw/s2x),
             G = G, Craw = Craw, x = x, y = y)
saveRDS(info, "yeast_info.rds")
cat("omega_paper", omega_paper, " omega_code_equiv", s2x/s2y, "\n")

make_hd <- function(scale, mult = 1) {
  v1 <- t(y)
  if (scale == "code") { v1 <- v1 / sqrt(s2y); xs <- x / sqrt(s2x); w <- 1 }
  else { w <- omega_paper * mult; v1 <- v1 * sqrt(w); xs <- x }
  list(hd = Hd(mfd$new(tg, v1, basismfd$new(bb)), nfd(xs)), w = w, xs = xs)
}
A_rmd <- 2^seq(-30, 0, length.out = 40); A_pap <- 2^(-10:1)
G_rmd <- list(u = as.integer(seq(0, 80, length.out = 3)), nfd = as.integer(seq(0, 105, length.out = 3)), fd = as.integer(seq(0, 15, length.out = 3)))
G_pap <- list(u = 0:541, nfd = 0:105, fd = 0:15)
cfgs <- list(
  list(name = "rmd_exact", scale = "code", A = A_rmd, g = G_rmd, pick = "1se", seed = 123, pre = TRUE),
  list(name = "rmd_min",   scale = "code", A = A_rmd, g = G_rmd, pick = "min", seed = 123, pre = TRUE),
  list(name = "pap_code_min", scale = "code", A = A_pap, g = G_pap, pick = "min", seed = 123),
  list(name = "pap_code_1se", scale = "code", A = A_pap, g = G_pap, pick = "1se", seed = 123),
  list(name = "pap_omega_min", scale = "omega", A = A_pap, g = G_pap, pick = "min", seed = 123),
  list(name = "pap_omega_1se", scale = "omega", A = A_pap, g = G_pap, pick = "1se", seed = 123),
  list(name = "pap_omega_ebic", scale = "omega", A = A_pap, g = G_pap, pick = "min", seed = 123, sel = "ebic"))
for (m in c(0.25, 0.5, 2, 4)) cfgs[[length(cfgs)+1]] <- list(name = sprintf("omega_x%s_min", m), scale = "omega", mult = m, A = A_pap, g = G_pap, pick = "min", seed = 123)
for (s in 1:20) {
  cfgs[[length(cfgs)+1]] <- list(name = sprintf("seed%02d_code_min", s), scale = "code", A = A_pap, g = G_pap, pick = "min", seed = s)
  cfgs[[length(cfgs)+1]] <- list(name = sprintf("seed%02d_omega_min", s), scale = "omega", A = A_pap, g = G_pap, pick = "min", seed = s)
}
A_ext <- 2^(-10:20)
cfgs <- list(list(name = "ext_omega_1se", scale = "omega", A = A_ext, g = G_pap, pick = "1se", seed = 123))
for (m in c(0.25, 0.5, 2, 4)) cfgs[[length(cfgs)+1]] <- list(name = sprintf("omega_x%s_1se", m), scale = "omega", mult = m, A = A_pap, g = G_pap, pick = "1se", seed = 123)
for (s in 1:20) {
  cfgs[[length(cfgs)+1]] <- list(name = sprintf("seed%02d_code_1se", s), scale = "code", A = A_pap, g = G_pap, pick = "1se", seed = s)
  cfgs[[length(cfgs)+1]] <- list(name = sprintf("seed%02d_omega_1se", s), scale = "omega", A = A_pap, g = G_pap, pick = "1se", seed = s)
}
dir.create("out", showWarnings = FALSE)
safe <- function(e) tryCatch(e, error = function(err) paste("ERR:", conditionMessage(err)))
run <- function(cfg) {
  out <- tryCatch({
    set.seed(cfg$seed)
    h <- make_hd(cfg$scale, if (is.null(cfg$mult)) 1 else cfg$mult)
    if (isTRUE(cfg$pre)) invisible(capture.output(suppressMessages(Mhpca(hd_obj = h$hd, method = "power", ncomp = 4, smooth_tuning = list(a1 = cfg$A), centerfns = TRUE, alpha_orth = FALSE, smoothing_type = "basispen"))))
    args <- list(hd_obj = h$hd, method = "power", ncomp = 4, parallel = FALSE, sparse_iter = 1, centerfns = TRUE, alpha_orth = FALSE,
                 smooth_tuning = list(a1 = cfg$A), smooth_GCV = TRUE, smoothing_type = "basispen",
                 sparse_tuning_u = cfg$g$u, sparse_tuning_nfd = cfg$g$nfd, sparse_tuning_fd = cfg$g$fd,
                 nfold_u = 10, nfold_nfd = 10, nfold_fd = 10, sparse_CV = TRUE, pen_u = TRUE, pen_nfd = TRUE, pen_fd = TRUE,
                 cv.pick = cfg$pick, sparse_selection_method = if (is.null(cfg$sel)) "cv" else cfg$sel)
    warn <- character()
    tm <- system.time(invisible(capture.output(res <- withCallingHandlers(suppressMessages(do.call(Mhpca, args)),
             warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }))))
    ev <- res$pc_hd$eval(tt)
    list(cfg = cfg[setdiff(names(cfg), "g")], grids = lapply(cfg$g, range), w = h$w, time = tm[["elapsed"]], warnings = unique(warn),
         sel_u = safe(unlist(res$sparse_tuning_u)), sel_nfd = safe(unlist(res$sparse_tuning_nfd)), sel_fd = safe(unlist(res$sparse_tuning_fd)),
         sel_alpha = safe(unlist(res$smooth_tuning)), values = safe(res$values),
         lsv = safe(unclass(res$lsv)), fcoef = safe(unclass(res$pc_hd$mf$coefs)), vload = safe(unclass(res$pc_hd$nf$data[[1]])),
         feval = safe(ev[[1]]), tt = tt, scores = safe(unclass(t(inprod_hd(res$pc_hd, h$hd)))),
         CVs_u = safe(res$CVs_u), CVs_nfd = safe(res$CVs_nfd), CVs_fd = safe(res$CVs_fd), GCVs = safe(res$GCVs),
         eBIC = safe(list(res$eBICs_u, res$eBICs_nfd, res$eBICs_fd)), tfnames = colnames(x))
  }, error = function(e) list(cfg = cfg[setdiff(names(cfg), "g")], error = conditionMessage(e)))
  saveRDS(out, file.path("out", paste0(cfg$name, ".rds")))
  cat(format(Sys.time()), cfg$name, if (!is.null(out$error)) paste("ERROR", out$error) else sprintf("%.1fs u=%s nfd=%s fd=%s a=%s", out$time,
      paste(out$sel_u, collapse = "/"), paste(out$sel_nfd, collapse = "/"), paste(out$sel_fd, collapse = "/"), paste(signif(out$sel_alpha,3), collapse = "/")), "\n", file = "progress.log", append = TRUE)
  cfg$name
}
only <- Sys.getenv("ONLY", ""); if (nzchar(only)) cfgs <- Filter(function(c) c$name %in% strsplit(only, ",")[[1]], cfgs)
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))
invisible(mclapply(cfgs, run, mc.cores = min(ncores, length(cfgs)), mc.preschedule = FALSE))
cat("DONE\n", file = "progress.log", append = TRUE)
