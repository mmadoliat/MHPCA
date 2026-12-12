# fig_yeast_meanpm.R -- R3: mean curve +/- c_k psi_k(t), back-transformed to the data scale (Section 7)
source("code/yeast_fig_common.R")
Y <- readRDS("out/data/yeast_main.rds"); M <- Y$main
ck <- 2 * apply(M$scores, 2, sd)                      # c_k = 2 x SD of the PC-k scores <z_i, v_k>
pve <- round(100 * M$pve, 1)
lab <- sprintf("PC%d (%.1f%%)", 1:4, pve)
d <- bind_rows(lapply(1:4, function(k) {
  dev <- ck[k] * M$feval[, k] / sqrt(omega)            # curves were multiplied by omega^{1/2} in the fit
  data.frame(time = tt, panel = lab[k], mean = mean_curve, plus = mean_curve + dev, minus = mean_curve - dev)
})) %>% pivot_longer(c(mean, plus, minus), names_to = "curve") %>%
  mutate(curve = factor(curve, levels = c("mean", "plus", "minus")), panel = factor(panel, levels = lab))
mk <- d %>% filter(curve != "mean", (round(time * 2) %% 12) == 0)    # a marker every 6 min
labs_pm <- c(mean = "mean", plus = expression("mean" + c[k] * psi[k]), minus = expression("mean" - c[k] * psi[k]))
p <- ggplot(d, aes(time, value, colour = curve)) +
  geom_line(aes(linewidth = curve)) +
  geom_point(data = mk, aes(shape = curve), size = 3.2) +
  facet_wrap(~ panel, nrow = 2) +
  scale_colour_manual(values = hpca_pm_cols, labels = labs_pm) +
  scale_shape_manual(values = c(plus = "+", minus = "\u2013"), labels = labs_pm[2:3], guide = "none") +
  scale_linewidth_manual(values = c(mean = 0.6, plus = 0.45, minus = 0.45), guide = "none") +
  scale_x_continuous(breaks = seq(0, 119, by = 14), expand = expansion(mult = 0.01)) +
  labs(x = "Time after release from alpha-factor arrest (min)", y = "Expression (log ratio)") +
  guides(colour = guide_legend(override.aes = list(shape = c(NA, "+", "\u2013"), size = c(NA, 3.2, 3.2)))) +
  theme_hpca()
save_hpca(p, file.path(fig_dir, "fig_yeast_meanpm.pdf"), width = 6.5, height = 4.4)
cat("c_k:", round(ck, 2), "\n")
