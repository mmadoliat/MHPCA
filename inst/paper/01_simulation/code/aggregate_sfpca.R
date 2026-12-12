# aggregate_sfpca.R -- collect SFPCA RDS -> CSV (selected fit, full tuning grid, timing, failures)
rd <- "results_sfpca"
fs <- list.files(file.path(rd, "raw"), pattern = "^sfpca_set.*\\.rds$", full.names = TRUE)
met <- list(); grd <- list(); tim <- list(); fail <- list()
for (f in fs) for (x in readRDS(f)) {
  if (!is.null(x$fatal)) { fail[[length(fail) + 1]] <- data.frame(file = basename(f), rep = x$rep, msg = x$fatal); next }
  if (length(x$errors)) fail[[length(fail) + 1]] <- data.frame(file = basename(f), rep = x$rep, msg = paste(x$errors, collapse = " | "))
  if (!is.null(x$metrics)) met[[length(met) + 1]] <- x$metrics
  s <- as.integer(sub("^sfpca_set(\\d+)_.*", "\\1", basename(f)))
  grd[[length(grd) + 1]] <- cbind(setting = s, rep = x$rep, x$grid)
  tim[[length(tim) + 1]] <- data.frame(setting = s, rep = x$rep, part = names(x$time), sec = as.numeric(x$time))
}
od <- file.path(rd, "summary"); dir.create(od, showWarnings = FALSE, recursive = TRUE)
M <- do.call(rbind, met); write.csv(M, file.path(od, "metrics_sfpca_per_rep.csv"), row.names = FALSE)
write.csv(do.call(rbind, grd), file.path(od, "sfpca_tuning_grid_per_rep.csv"), row.names = FALSE)
write.csv(do.call(rbind, tim), file.path(od, "timing_sfpca_per_rep.csv"), row.names = FALSE)
F <- if (length(fail)) do.call(rbind, fail) else data.frame(file = character(), rep = integer(), msg = character())
write.csv(F, file.path(od, "failures_sfpca.csv"), row.names = FALSE)
cat("files", length(fs), "rows", nrow(M), "reps", nrow(unique(M[, c("setting", "rep")])), "failures", nrow(F), "\n")
