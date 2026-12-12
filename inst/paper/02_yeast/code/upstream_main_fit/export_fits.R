
export_fit <- function(path, outdir) {
  f <- readRDS(path); nm <- f$cfg$name
  if (!is.null(f$error)) { jsonlite::write_json(list(name = nm, error = f$error), file.path(outdir, paste0(nm, ".json")), auto_unbox = TRUE); return(nm) }
  sc <- f$scores
  set.seed(123); km1 <- kmeans(sc, centers = 5)
  set.seed(123); km100 <- kmeans(sc, centers = 5, nstart = 100)
  lsv <- f$lsv
  set.seed(123); kmu <- kmeans(lsv, centers = 5, nstart = 100)
  out <- list(name = nm, cfg = f$cfg, w = f$w, time = f$time, warnings = f$warnings,
    sel_u = unname(f$sel_u), sel_nfd = unname(f$sel_nfd), sel_fd = unname(f$sel_fd), sel_alpha = unname(f$sel_alpha),
    values = f$values, lsv = unname(lsv), fcoef = unname(f$fcoef[[1]]), vload = unname(f$vload), tfnames = f$tfnames,
    feval = unname(f$feval), tt = f$tt, scores = unname(sc), GCVs = f$GCVs,
    km1 = km1$cluster, km100 = km100$cluster, km100_lsv = kmu$cluster, km1_tot = km1$tot.withinss, km100_tot = km100$tot.withinss,
    CVs_u = lapply(f$CVs_u, function(z) if (is.list(z)) unname(z[[1]]) else unname(z)),
    CVs_nfd = lapply(f$CVs_nfd, function(z) if (is.list(z)) unname(z[[1]]) else unname(z)),
    CVs_fd = lapply(f$CVs_fd, function(z) if (is.list(z)) unname(z[[1]]) else unname(z)))
  jsonlite::write_json(out, file.path(outdir, paste0(nm, ".json")), digits = NA, auto_unbox = TRUE, null = "null")
  nm
}
