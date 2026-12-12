
# ---- R5: gene loadings heatmap (design of the old Fig 8.3) --------------------------------
grp_short <- c("HOXA cis" = "HOXA cis", "Flanking control" = "flank", "Proliferation" = "proliferation",
               "Luminal" = "luminal", "Basal" = "basal-high", "HER2 amplicon" = "HER2")
Zs <- scale(expr); stopifnot(identical(colnames(expr), genes))
mz <- sapply(GORD, function(g) colMeans(Zs[grp == g, , drop = FALSE]))      # genes x groups
gord <- data.frame(gene = genes, group = ggrp$group[match(genes, ggrp$gene)],
                   d = mz[, "LumA"] - mz[, "Basal"]) %>%
  mutate(group = factor(grp_short[group], grp_short)) %>% arrange(group, d)
gene_levels <- gord$gene
heat_df <- function(V, rows) {
  data.frame(gene = rep(genes, times = ncol(V)), row = rep(rows, each = length(genes)), val = as.vector(V)) %>%
    left_join(gord[, c("gene", "group")], by = "gene") %>%
    mutate(gene = factor(gene, gene_levels), row = factor(row, rev(rows)))
}
heat_plot <- function(df, lim, zero_cells = TRUE) {
  ggplot(df, aes(gene, row)) +
    geom_tile(aes(fill = ifelse(zero_cells & val == 0, NA, val)), colour = "white", linewidth = 0.15) +
    { if (zero_cells) geom_tile(data = df[df$val == 0, ], fill = zero_cell, colour = "white", linewidth = 0.15) } +
    facet_grid(~ group, scales = "free_x", space = "free_x") +
    scale_fill_loading(lim, na.value = zero_cell, guide = guide_colourbar(barwidth = unit(5, "cm"), barheight = unit(0.25, "cm"))) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
    theme_hpca() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.6, face = "italic"),
                         panel.spacing.x = unit(1.2, "pt"), panel.grid = element_blank(), panel.grid.major = element_blank(),
                         strip.text = element_text(size = 7.5, margin = margin(2, 0, 2, 0)), strip.clip = "off", plot.margin = margin(3, 12, 3, 3), axis.ticks.x = element_line(linewidth = 0.2))
}
hv <- heat_df(H$V, PCS)
lim_v <- ceiling(max(abs(H$V)) * 100) / 100
p_r5 <- heat_plot(hv, lim_v)
save_hpca(p_r5, "figures/fig_brca_gene_loadings.pdf", width = 6.5, height = 2.6)
gl <- data.frame(gene = genes, group = gord$group[match(genes, gord$gene)], H$V)
write.csv(gl, "results/brca_gene_loadings_unitnorm.csv", row.names = FALSE)
cat("zero genes per PC:", colSums(H$V == 0), " lim", lim_v, "\n")
# appendix: vector-part overview, mean z-scored expression by group
hz <- heat_df(mz, GORD)
p_a5 <- heat_plot(hz, ceiling(max(abs(mz)) * 10) / 10, zero_cells = FALSE)
save_hpca(p_a5, "figures/fig_brca_expression_groups.pdf", width = 6.5, height = 2.9)
