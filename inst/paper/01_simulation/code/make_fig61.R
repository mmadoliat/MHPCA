# make_fig61.R -- Figure 6.1 (fig:sim-psi): nine files PC_k_W__w.pdf, same design as the original
# (title "PC k, W = w"; rows high/middle/low sparse, columns high/middle/low noise; x = N; log y),
# now with HPCA, ReHPCA, FPCA-PACE and SFPCA (AIC). Each file is drawn at its printed size
# (0.31\textwidth = 2.02 in); the legend is a separate file sim_legend.pdf placed under the grid.
source("code/common.R")
meths <- c("HPCA", "ReHPCA", "FPCA-PACE", "SFPCA")
D <- lab_factors(E[method %in% meths])
D[, method := factor(method, levels = meths)]
cat("rows per method:\n"); print(D[, .N, by = method])
cell_w <- 2.02; cell_h <- 2.10; bs <- 7
panel <- function(k, w, ylim) {
  dd <- D[component == k & weights == w]
  ggplot(dd, aes(N_f, err_psi, fill = method)) +
    geom_vline(xintercept = c(1.5, 2.5), linetype = "dashed", colour = "grey55", linewidth = 0.25) +
    geom_boxplot(width = 0.8, linewidth = 0.15, outlier.size = 0.05, outlier.stroke = 0.1, outlier.alpha = 0.5,
                 fatten = 1.5, position = position_dodge(width = 0.85)) +
    facet_grid(rows = vars(sparse_lab), cols = vars(noise_lab), switch = "both") +
    scale_y_log10(limits = ylim, breaks = c(0.003, 0.01, 0.03, 0.1, 0.3, 1),
                  labels = c("0.003", "0.01", "0.03", "0.1", "0.3", "1")) +
    scale_x_discrete(labels = c("500" = "0.5k", "1000" = "1k", "2000" = "2k")) +
    scale_fill_methods(drop = FALSE) +
    labs(title = sprintf("PC %d, W = %d", k, w), x = NULL, y = NULL) +
    theme_hpca(base_size = bs, legend = "none") +
    theme(strip.placement = "outside", strip.text = element_text(size = bs - 1, margin = margin(1.5, 1.5, 1.5, 1.5)),
          axis.text.x = element_text(size = bs - 1.5), axis.text.y = element_text(size = bs - 1.5),
          axis.ticks.x = element_blank(), panel.grid.major.x = element_blank(),
          panel.spacing = unit(1.5, "pt"), plot.title = element_text(size = bs, hjust = 0.5, face = "bold", margin = margin(0, 0, 2, 0)),
          plot.margin = margin(1, 2, 1, 1))
}
for (k in 1:3) {
  yl <- range(D[component == k, err_psi]) * c(0.9, 1.1)
  for (w in c(30, 60, 90)) save_hpca(panel(k, w, yl), file.path(FIG, sprintf("PC_%d_W__%d.pdf", k, w)), width = cell_w, height = cell_h)
}
# shared legend
lg <- ggplot(data.frame(method = factor(meths, levels = meths), x = 1, y = 1), aes(x, y, fill = method)) +
  geom_boxplot(linewidth = 0.2) + scale_fill_methods(labels = c("HPCA", "ReHPCA", "FPCA-PACE (curves only)", "SFPCA (curves only)")) +
  theme_hpca(base_size = 8) + guides(fill = guide_legend(nrow = 1))
g <- ggplotGrob(lg); leg <- g$grobs[[grep("^guide-box", vapply(g$grobs, function(x) x$name, ""))[1]]]
leg_plot <- patchwork::wrap_elements(full = leg) + theme(plot.margin = margin(0, 0, 0, 0))
save_hpca(leg_plot, file.path(FIG, "sim_legend.pdf"), width = 6.5, height = 0.25)
cat("done\n")
