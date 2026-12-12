# make_onerep_figs.R -- Appendix C figures from one replicate (setting 5: N = 1000, W = 30, sigma = 0.3,
# Scenario III / high score sparsity; replicate 68 = the replicate whose 12 errors (4 methods x 3 PCs) are
# closest to the medians of the setting). Input: data/onerep_set05_rep068.rds from code/one_rep_all.R (raj).
#   fig_sim_psi_onerep.pdf  (fig:sim-psi-onerep)    estimated vs true psi_1..3, panels per method (cf. Zhao et al. Fig. 6.3)
#   fig_sim_scores_onerep.pdf (fig:sim-scores-onerep) true vs estimated scores, HPCA and ReHPCA (cf. Zhao et al. Fig. D.2)
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source("code/hpca_theme.R"); FIG <- "paper/figures"
o <- readRDS("data/onerep_set05_rep068.rds")
stopifnot(o$N == 1000, o$sparse == 1, o$W == 30, o$noise == 0.3, o$rep == 68)
cv <- as.data.table(o$curves)
meths <- c("HPCA", "ReHPCA", "FPCA-PACE", "SFPCA")
tru <- cv[method == "True", .(component, t, truth = value)]
est <- merge(cv[method %in% meths], tru, by = c("component", "t"))
est[, method := factor(method, levels = meths)][, pc := factor(paste0("PC ", component))]
# intervals where the true loading is exactly zero (shaded), from the exact design on the 200-point grid (sim_task.R):
# psi_1 = 0 on [1/4, 1/2]; psi_2 = 0 on [1/2, 1]; psi_3 = 0 on [0, 1/4] and [1/2, 1]
d <- 50; tg <- seq(0, 1, len = 4 * d)
zmask <- cbind(c(rep(FALSE, d), rep(TRUE, d), rep(FALSE, 2 * d)), c(rep(FALSE, 2 * d), rep(TRUE, 2 * d)),
               c(rep(TRUE, d), rep(FALSE, d), rep(TRUE, 2 * d)))
zr <- rbindlist(lapply(1:3, function(j) { r <- rle(zmask[, j]); e <- cumsum(r$lengths); s <- e - r$lengths + 1
  data.table(component = j, xmin = tg[s][r$values], xmax = tg[e][r$values]) }))
zr <- zr[rep(seq_len(.N), each = length(meths))][, method := factor(rep(meths, length.out = .N), levels = meths)]
zr[, pc := factor(paste0("PC ", component))]
lab <- unique(est[, .(method, pc, err_psi)])[, txt := sprintf("Err = %.3f", err_psi)]
p <- ggplot(est) +
  geom_rect(data = zr, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = zero_grey, alpha = 0.6) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
  geom_line(aes(t, truth, linetype = "true loading"), colour = "black", linewidth = 0.45) +
  geom_line(aes(t, value, colour = method), linewidth = 0.6) +
  geom_text(data = lab, aes(x = 0.98, y = Inf, label = txt), hjust = 1, vjust = 1.4, size = 2.3, colour = "grey20") +
  facet_grid(pc ~ method) +
  scale_colour_methods(guide = "none") + scale_linetype_manual(values = c("true loading" = "22")) +
  scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(x = "t", y = expression(hat(psi)[m*"'"](t))) + theme_hpca(base_size = 8) +
  theme(axis.text.x = element_text(size = 6.5))
save_hpca(p, file.path(FIG, "fig_sim_psi_onerep.pdf"), width = 6.5, height = 4.3)
# ---------------- scores
sc <- as.data.table(o$scores)
zero_grp <- c(3L, 1L, 2L)                       # group in which component m' is absent (sim_task.R)
sc[, truezero := group == zero_grp[component]]
sc[, cls := factor(ifelse(truezero, "true score zero", "true score nonzero"), levels = c("true score nonzero", "true score zero"))]
sc[, method := factor(method, levels = c("HPCA", "ReHPCA"))][, pc := factor(paste0("PC ", component))]
st <- sc[, .(txt = sprintf("zero: %.0f%% / %.0f%%", 100 * mean(est[truezero] == 0), 100 * mean(est[!truezero] == 0))), by = .(method, pc)]
lim <- max(abs(c(sc$true, sc$est)))
p2 <- ggplot(sc, aes(true, est, colour = cls)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.25, linetype = "22") +
  geom_point(size = 0.35, alpha = 0.6, stroke = 0) +
  geom_text(data = st, aes(x = -lim * 0.95, y = lim * 0.95, label = txt), inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.3, colour = "grey20") +
  facet_grid(method ~ pc) + coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  scale_colour_manual(values = c("true score nonzero" = unname(hpca_pm_cols["minus"]), "true score zero" = unname(hpca_pm_cols["plus"]))) +
  labs(x = "true score", y = "estimated score") + theme_hpca(base_size = 8) +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1)))
save_hpca(p2, file.path(FIG, "fig_sim_scores_onerep.pdf"), width = 6.5, height = 4.6)
cat("score stats:\n"); print(st)
cat("score corr:\n"); print(sc[, .(r = cor(true, est)), by = .(method, pc)])
