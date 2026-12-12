# hpca_theme.R -- ONE plotting style for every figure of the HPCA paper (simulation and both applications).
# Usage:  source("hpca_theme.R");  p <- ggplot(...) + theme_hpca();  save_hpca(p, "figures/name.pdf", width = 6.5, height = 4)
# Rules (apply to all figures):
#   * ggplot2 only; theme_hpca() on every plot; no titles inside the figure except panel titles / facet strips.
#   * Full text width = 6.5 in; half width = 3.2 in. Never rescale in LaTeX beyond width=\textwidth (fonts stay 8-9 pt).
#   * Facet strips grey with black text; legend at the bottom, no legend title unless needed.
#   * Colours only from the palettes below. Exactly-zero regions/entries are shown in light grey ("zero_grey").
#   * Draw every PDF at its FINAL printed size (e.g. 2.05 in wide for a cell of a 3x3 grid, base_size 7);
#     wrap legends with guides(fill = guide_legend(nrow = 2)) when they do not fit; one shared legend per multi-panel figure.
#   * Curves: linewidth 0.6 for fitted functions, 0.15-0.25 with alpha for raw curves.
suppressPackageStartupMessages(library(ggplot2))

hpca_base_size <- 9

theme_hpca <- function(base_size = hpca_base_size, legend = "bottom") {
  theme_bw(base_size = base_size) %+replace%
    theme(
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = "grey90", linewidth = 0.3),
      panel.border      = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
      strip.background  = element_rect(fill = "grey85", colour = "grey40", linewidth = 0.4),
      strip.text        = element_text(size = base_size, colour = "black", margin = margin(2, 2, 2, 2)),
      axis.text         = element_text(size = base_size - 1, colour = "grey20"),
      axis.title        = element_text(size = base_size),
      axis.ticks        = element_line(colour = "grey40", linewidth = 0.3),
      legend.position   = legend,
      legend.title      = element_blank(),
      legend.text       = element_text(size = base_size - 0.5),
      legend.key.size   = unit(0.9, "lines"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(-4, 0, 0, 0),
      plot.title        = element_text(size = base_size + 1, hjust = 0, margin = margin(0, 0, 4, 0)),
      plot.margin       = margin(3, 4, 3, 3)
    )
}

# ---- simulation methods (HPCA / ReHPCA keep the colours of the original Figure 6.1) ----
hpca_method_cols <- c(
  "HPCA"      = "#F8766D",   # unregularized hybrid PCA (original salmon)
  "ReHPCA"    = "#CD9600",   # regularized hybrid PCA (original ochre)
  "FPCA-PACE" = "#00BFC4",   # curves only
  "SFPCA"     = "#619CFF",   # sparse FPCA, Nie & Cao (2020), curves only
  "PCA"       = "#7CAE00",   # vector only
  "sPCA"      = "#C77CFF"    # sparse PCA, vector only
)
scale_fill_methods   <- function(...) scale_fill_manual(values = hpca_method_cols, ...)
scale_colour_methods <- function(...) scale_colour_manual(values = hpca_method_cols, ...)

# ---- real-data fits: the reported fit is called HPCA (smooth and sparse) ----
hpca_fit_cols  <- c("Unregularized" = "grey55", "Smooth" = "black", "HPCA (smooth and sparse)" = "#C0143C")
hpca_fit_ltys  <- c("Unregularized" = "solid",  "Smooth" = "22",    "HPCA (smooth and sparse)" = "solid")
hpca_fit_lwds  <- c("Unregularized" = 0.35,     "Smooth" = 0.55,    "HPCA (smooth and sparse)" = 0.75)
scale_fit <- function() list(scale_colour_manual(values = hpca_fit_cols),
                             scale_linetype_manual(values = hpca_fit_ltys),
                             scale_linewidth_manual(values = hpca_fit_lwds, guide = "none"))
hpca_accent  <- "#C0143C"   # main estimate / highlighted curve
hpca_band    <- "grey80"    # subsample / variability bands
zero_grey    <- "#F4C6D0"   # shading of intervals where a functional loading is exactly zero
zero_cell    <- "grey75"    # heatmap cells that are exactly zero

# mean +/- c * psi plots
hpca_pm_cols <- c("mean" = "black", "plus" = "#C0143C", "minus" = "#2166AC")

# ---- group palettes ----
yeast_phase_cols <- c("G1" = "#E69F00", "S" = "#56B4E9", "S/G2" = "#009E73", "G2/M" = "#0072B2", "M/G1" = "#D55E00")
brca_group_cols  <- c("Normal tissue" = "grey35", "LumA" = "#2166AC", "LumB" = "#67A9CF",
                      "Her2" = "#7B3294", "Basal" = "#E66101", "Normal-like" = "#B8A44C")

# diverging fill for loading heatmaps (zero entries drawn separately in zero_cell)
scale_fill_loading <- function(lim, ...) scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                                              midpoint = 0, limits = c(-lim, lim), name = "loading", ...)

save_hpca <- function(p, file, width = 6.5, height = 4) {
  ggsave(file, plot = p, width = width, height = height, units = "in", device = grDevices::pdf, useDingbats = FALSE)
  png_file <- sub("\\.pdf$", ".png", file)
  ggsave(png_file, plot = p, width = width, height = height, units = "in", dpi = 200)
  invisible(file)
}
