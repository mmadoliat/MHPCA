# aggregate.R -- combine results/raw/*.rds into compact tables.
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
fs <- list.files("results/raw", pattern = "\\.rds$", full.names = TRUE)
met <- list(); cur <- list(); tim <- list(); bad <- list()
for (f in fs) {
  for (o in readRDS(f)) {
    if (!is.null(o$fatal)) { bad[[length(bad) + 1]] <- data.frame(file = basename(f), rep = o$rep, msg = o$fatal); next }
    if (length(o$errors)) bad[[length(bad) + 1]] <- data.frame(file = basename(f), rep = o$metrics$rep[1], msg = paste(o$errors, collapse = " | "))
    met[[length(met) + 1]] <- o$metrics
    cur[[length(cur) + 1]] <- o$curves
    tim[[length(tim) + 1]] <- data.frame(setting = o$metrics$setting[1], rep = o$metrics$rep[1],
                                         t_data = o$time[["data"]], t_hpca = o$time[["hpca"]], t_rehpca = o$time[["rehpca"]])
  }
}
met <- do.call(rbind, met); tim <- do.call(rbind, tim)
dir.create("results/summary", showWarnings = FALSE)
write.csv(met, "results/summary/metrics_per_rep.csv", row.names = FALSE)
write.csv(tim, "results/summary/timing_per_rep.csv", row.names = FALSE)
if (length(bad)) write.csv(do.call(rbind, bad), "results/summary/failures.csv", row.names = FALSE)
cur <- do.call(rbind, cur)
key <- interaction(cur$setting, cur$method, cur$component, cur$t, drop = TRUE, lex.order = TRUE)
q <- function(p) tapply(cur$value, key, quantile, probs = p, names = FALSE)
first <- !duplicated(key)
band <- cur[first, c("setting", "method", "component", "t")]
band <- band[order(band$setting, band$method, band$component, band$t), ]
k2 <- as.character(interaction(band$setting, band$method, band$component, band$t, drop = TRUE, lex.order = TRUE))
band$q05 <- q(0.05)[k2]; band$q25 <- q(0.25)[k2]; band$q50 <- q(0.5)[k2]
band$q75 <- q(0.75)[k2]; band$q95 <- q(0.95)[k2]; band$mean <- tapply(cur$value, key, mean)[k2]
write.csv(band, "results/summary/curve_bands.csv", row.names = FALSE)
cat(sprintf("files=%d reps=%d metric_rows=%d failures=%d\n", length(fs), nrow(tim), nrow(met), length(bad)))
