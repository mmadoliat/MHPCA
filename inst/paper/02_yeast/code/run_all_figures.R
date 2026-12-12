# run_all_figures.R -- redraws every yeast figure of the bundle (local R with ggplot2, dplyr, tidyr, patchwork, cluster, mclust).
# Run from the bundle root after placing the inputs (see code/README.md) under in/ and out/data/.
for (f in c("prep_yeast_main.R", "fig_yeast_raw.R", "fig_yeast_loadings.R", "fig_yeast_meanpm.R", "fig_yeast_scores.R",
            "fig_yeast_methods.R", "fig_yeast_tf_heatmap.R", "fig_yeast_clusters.R", "fig_yeast_tuning.R")) {
  message("== ", f); source(file.path("code", f), local = new.env())
}
