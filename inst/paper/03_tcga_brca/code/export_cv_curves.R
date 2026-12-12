# export_cv_curves.R -- convert the CV / GCV score objects saved by brca_hpca_fit.R (main fit) to CSV.
# Needs no fda/MHPCA (plain lists of matrices). Run from the folder that contains fits/out/.
R <- "fits/out/"
out <- list()
for (blk in c("u", "fd", "nfd")) {
  x <- readRDS(paste0(R, "main_CVs_", blk, ".rds"))
  for (j in 1:4) { m <- x[[j]]; if (is.list(m)) m <- m[[1]]; d <- as.data.frame(m); names(d) <- c("degree", "cv", "se")
    d$block <- blk; d$PC <- j; out[[length(out) + 1]] <- d }
}
write.csv(do.call(rbind, out), "fits/main_cv_curves.csv", row.names = FALSE)
g <- readRDS(paste0(R, "main_GCVs.rds"))
write.csv(do.call(rbind, lapply(1:4, function(j) data.frame(PC = j, log2alpha = seq(-30, 8), gcv = g[[j]]))),
          "fits/main_gcv_curves.csv", row.names = FALSE)
