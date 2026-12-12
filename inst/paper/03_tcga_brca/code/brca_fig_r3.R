
# ---- R3: mean +/- c * psi_k on the data scale (Zhao et al. Fig D.4 style) -----------------
Sc <- H$Sc                                                         # data-scale scores of the HPCA fit
cmult <- 2 * apply(Sc, 2, sd)
mu <- rd("fits/mean_curve_pct_fine.csv")$mean_pct
pm <- bind_rows(lapply(1:4, function(j) {
  dlt <- cmult[j] * H$F[, j] / sqrt(omega)                        # back to percent: divide by omega^{1/2}
  data.frame(PC = PCS[j], x = Mb(pos_f), mean = mu, plus = mu + dlt, minus = mu - dlt)
})) %>% pivot_longer(c(mean, plus, minus), names_to = "curve", values_to = "y")
pm$curve <- factor(pm$curve, c("mean", "plus", "minus"))
mk <- pm %>% filter(curve != "mean") %>% group_by(PC, curve) %>% slice(seq(1, n(), by = 80)) %>% ungroup()
pm_leg <- c(mean = "mean", plus = "mean + c\u00d7PC", minus = "mean \u2013 c\u00d7PC")
mk$curve <- factor(mk$curve, levels(pm$curve))
pm_lab <- setNames(sprintf("%s (%s)", PCS, pve_lab), PCS)
p_r3 <- ggplot(pm, aes(x, y, colour = curve)) +
  geom_line(aes(linewidth = curve)) +
  geom_point(data = mk, aes(shape = curve), size = 2.6) +
  facet_wrap(~ PC, ncol = 2, labeller = labeller(PC = pm_lab)) +
  scale_colour_manual(values = hpca_pm_cols, labels = pm_leg) +
  scale_shape_manual(values = c(mean = NA, plus = "+", minus = "\u2013"), labels = pm_leg, drop = FALSE) +
  scale_linewidth_manual(values = c(mean = 0.6, plus = 0.45, minus = 0.45), guide = "none") +
  scale_x_continuous(breaks = c(27.14, 27.18, 27.22), expand = expansion(mult = 0.01)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) + coord_cartesian(ylim = c(0, 100)) +
  labs(x = "chr7 position (Mb, hg19)", y = "methylation (%)") + theme_hpca()
save_hpca(p_r3, "figures/fig_brca_mean_pm.pdf", width = 6.5, height = 4.4)
write.csv(data.frame(PC = PCS, sd_score = apply(Sc, 2, sd), c = cmult,
                     max_abs_shift_pct = sapply(1:4, function(j) max(abs(cmult[j] * H$F[, j] / sqrt(omega))))),
          "results/brca_mean_pm_constants.csv", row.names = FALSE)
print(read.csv("results/brca_mean_pm_constants.csv"))
