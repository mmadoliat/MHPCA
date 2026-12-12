# aggregate_base.R -- collect baseline RDS -> CSV
args <- commandArgs(trailingOnly = TRUE); rd <- if (length(args)) args[1] else "results_base"
fs <- list.files(file.path(rd, "raw"), pattern = "^base_set.*\\.rds$", full.names = TRUE)
met <- list(); tim <- list(); fail <- list()
for (f in fs) for (x in readRDS(f)) {
  if (!is.null(x$fatal)) { fail[[length(fail) + 1]] <- data.frame(file = basename(f), rep = x$rep, msg = x$fatal); next }
  m <- x$metrics; met[[length(met) + 1]] <- m
  if (length(x$errors)) fail[[length(fail) + 1]] <- data.frame(file = basename(f), rep = m$rep[1], msg = paste(x$errors, collapse = " | "))
  tim[[length(tim) + 1]] <- data.frame(setting = m$setting[1], N = m$N[1], rep = m$rep[1], part = names(x$time), sec = as.numeric(x$time))
}
od <- file.path(rd, "summary"); dir.create(od, showWarnings = FALSE, recursive = TRUE)
M <- do.call(rbind, met); write.csv(M, file.path(od, "metrics_baselines_per_rep.csv"), row.names = FALSE)
write.csv(do.call(rbind, tim), file.path(od, "timing_baselines_per_rep.csv"), row.names = FALSE)
F <- if (length(fail)) do.call(rbind, fail) else data.frame(file = character(), rep = integer(), msg = character())
write.csv(F, file.path(od, "failures_baselines.csv"), row.names = FALSE)
cat("files", length(fs), "rows", nrow(M), "reps", nrow(unique(M[, c("setting", "rep")])), "failures", nrow(F), "\n")
print(table(M$method))
