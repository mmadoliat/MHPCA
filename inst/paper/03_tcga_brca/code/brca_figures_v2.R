# =============================================================================
# brca_figures_v2.R -- master script: draws every figure and table of Section 8 / Appendix E.
# Run from the bundle's work folder (containing code/, data/, fits/, prev/):  Rscript code/brca_figures_v2.R
# Order matters (later parts use objects of earlier ones).
# =============================================================================
for (f in c("brca_figures_v2_prep.R", "brca_fig_r1.R", "brca_fig_r2.R", "brca_fig_r3.R", "brca_fig_r4.R",
            "brca_fig_r5.R", "brca_fig_a12.R", "brca_fig_a34.R", "brca_tables_v2.R")) {
  message("== ", f); source(file.path("code", f))
}
writeLines(capture.output(sessionInfo()), "results/sessionInfo_figures.txt")
