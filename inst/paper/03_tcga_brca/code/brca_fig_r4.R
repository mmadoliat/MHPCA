
# ---- R4: scores. (a) PC1 vs PC2 by group; (b) PC2 scores by unit, Smooth vs HPCA -------------
# PC2 is shown in (b): it has the most exactly-zero scores of the informative components (180 of 868)
# and the strongest group signal (AUC 0.993, non-basal vs basal tumours).
jb <- 2
scd <- data.frame(sample = rownames(meth), group = grp, PC1 = H$Sc[, 1], PC2 = H$Sc[, 2])
p_a <- ggplot(scd, aes(PC1, PC2, colour = group)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 0.55, alpha = 0.8) +
  scale_colour_manual(values = brca_group_cols) +
  labs(x = sprintf("PC1 score (%s)", pve_lab[1]), y = sprintf("PC2 score (%s)", pve_lab[2]), title = "(a)") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.8, alpha = 1))) + theme_hpca()
ord <- order(grp, H$Sc[, jb])                                         # units ordered by group, then by HPCA score
idx <- integer(N); idx[ord] <- seq_len(N)
sb <- bind_rows(
  data.frame(fit = "Smooth", unit = idx, group = grp, s = fits[["Smooth"]]$Sc[, jb]),
  data.frame(fit = "HPCA (smooth and sparse)", unit = idx, group = grp, s = H$Sc[, jb]))
sb$fit <- factor(sb$fit, c("Smooth", "HPCA (smooth and sparse)"))
nz <- sb %>% group_by(fit) %>% summarise(n0 = sum(s == 0))
fit_lab <- setNames(sprintf("%s: %d zero scores", c("Smooth", "HPCA"), nz$n0[match(levels(sb$fit), nz$fit)]), levels(sb$fit))
gb <- data.frame(x = cumsum(table(grp))[-length(GORD)] + 0.5)
p_b <- ggplot(sb, aes(unit, s, colour = group)) +
  geom_vline(data = gb, aes(xintercept = x), colour = "grey75", linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_point(size = 0.45, alpha = 0.8) +
  facet_wrap(~ fit, nrow = 1, labeller = labeller(fit = fit_lab)) +
  scale_colour_manual(values = brca_group_cols) +
  scale_x_continuous(breaks = NULL, expand = expansion(mult = 0.01)) +
  labs(x = "samples, ordered by group", y = "PC2 score", title = "(b)") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.8, alpha = 1))) + theme_hpca()
p_r4 <- (p_a + p_b + plot_layout(widths = c(1, 2.1))) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_hpca(p_r4, "figures/fig_brca_scores.pdf", width = 6.5, height = 3.0)
print(nz)
