# prep_yeast_main.R -- collects what the figures need from the stored raj fits (no refitting).
# Inputs: in/fout/out/pap_omega_1se.rds (main fit: omega = 0.687, 1-SE rule, fold seed 123) and the
#         20 fold-seed refits in/f1se/out/seedXX_omega_1se.rds (from yeast_1se.tgz); metrics in/yeast_fit_metrics_all.csv.
source("code/yeast_fig_common.R")
dir.create("out/data", recursive = TRUE, showWarnings = FALSE)
m <- readRDS("in/fout/out/pap_omega_1se.rds")
stopifnot(identical(unname(m$sel_u), c(58L, 300L, 380L, 442L)), all(unname(m$sel_nfd) == c(31, 11, 36, 35)))
met <- read.csv("in/yeast_fit_metrics_all.csv"); mm <- met[met$fit == "pap_omega_1se", ]
cpev <- unlist(mm[paste0("cpev_PC", 1:4)]); pve <- diff(c(0, cpev))
seeds <- sprintf("in/f1se/out/seed%02d_omega_1se.rds", 1:20)
refit <- lapply(seeds, function(f) { r <- readRDS(f); list(feval = r$feval, sel_u = r$sel_u, sel_nfd = r$sel_nfd, sel_fd = r$sel_fd, vload = r$vload) })
# align signs of the refits to the main fit (inner product of the functional parts on the 239-point grid)
fe <- lapply(refit, function(r) { s <- sign(colSums(r$feval * m$feval)); sweep(r$feval, 2, s, "*") })
band <- do.call(rbind, lapply(1:4, function(k) {
  Fk <- sapply(fe, function(f) f[, k])
  data.frame(time = tt, pc = k, lo = apply(Fk, 1, quantile, 0.05), hi = apply(Fk, 1, quantile, 0.95))
}))
abs_cor <- sapply(1:4, function(k) sapply(fe, function(f) abs(cor(f[, k], m$feval[, k]))))
main <- list(feval = m$feval, fcoef = m$fcoef[[1]], vload = m$vload, lsv = m$lsv, scores = m$scores, values = m$values,
             tfnames = m$tfnames, sel_u = m$sel_u, sel_nfd = m$sel_nfd, sel_fd = m$sel_fd, sel_alpha = m$sel_alpha,
             CVs_u = m$CVs_u, CVs_nfd = m$CVs_nfd, CVs_fd = m$CVs_fd, GCVs = m$GCVs, cpev = cpev, pve = pve, w = m$w, time = m$time)
seedsel <- do.call(rbind, lapply(seq_along(refit), function(i) data.frame(seed = i, pc = 1:4, u = refit[[i]]$sel_u,
                     nfd = refit[[i]]$sel_nfd, fd = refit[[i]]$sel_fd)))
saveRDS(list(main = main, band = band, abs_cor = abs_cor, seedsel = seedsel), "out/data/yeast_main.rds")
cat("PVE (%):", round(100 * pve, 1), " CPEV:", round(100 * cpev, 1), "\n")
cat("zero coefs:", sapply(1:4, function(k) paste(which(abs(main$fcoef[, k]) < 1e-12), collapse = ",")), "\n")
cat("min |cor| refits:", round(apply(abs_cor, 2, min), 3), " median:", round(apply(abs_cor, 2, median), 3), "\n")
