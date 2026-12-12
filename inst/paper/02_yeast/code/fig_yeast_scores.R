# fig_yeast_scores.R -- R4: (a) PC1-PC2 scores by Spellman phase; (b) score vector u_2 of the Smooth and the HPCA fits,
# genes ordered by phase class and, within a class, by Spellman's peak time (analogue of Zhao et al. 2025, Fig. 7.2)
source("code/yeast_fig_common.R"); library(patchwork)
Y <- readRDS("out/data/yeast_main.rds"); M <- Y$main
V <- readRDS("out/data/yeast_v2_fits_mhpca_hfv.rds")
ph <- as.character(genes$phase); ph[is.na(ph)] <- "unlabelled"
phl <- c(phases, "unlabelled"); cols <- c(yeast_phase_cols, unlabelled = "grey60")
# (a) projection scores <z_i, v_k> of the HPCA fit
sa <- data.frame(s1 = M$scores[, 1], s2 = M$scores[, 2], phase = factor(ph, levels = phl))
cm <- sa %>% filter(phase != "unlabelled") %>% group_by(phase) %>% summarise(s1 = mean(s1), s2 = mean(s2), .groups = "drop")
pa <- ggplot(sa, aes(s1, s2, colour = phase)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_point(size = 0.7, alpha = 0.75) +
  geom_point(data = cm, aes(fill = phase), shape = 23, size = 2.6, colour = "black", stroke = 0.5, show.legend = FALSE) +
  scale_colour_manual(values = cols, drop = FALSE) + scale_fill_manual(values = cols) +
  labs(x = "PC1 score", y = "PC2 score", title = "(a) HPCA scores, PC1 vs PC2") +
  theme_hpca() + theme(plot.title = element_text(size = 9))
# (b) u_2: score vector of the second component (unit norm)
k <- 2
u_s <- V$smooth$lsv[, k]; u_s <- u_s * sign(sum(u_s * M$lsv[, k]))
ord <- order(factor(ph, levels = phl), genes$phase_order, na.last = TRUE)
idx <- integer(length(ord)); idx[ord] <- seq_along(ord)
sb <- bind_rows(data.frame(fit = "Smooth", u = u_s), data.frame(fit = "HPCA (smooth and sparse)", u = M$lsv[, k])) %>%
  mutate(gene = rep(idx, 2), phase = factor(rep(ph, 2), levels = phl), fit = factor(fit, levels = c("Smooth", "HPCA (smooth and sparse)")),
         zero = u == 0)
nz <- sb %>% group_by(fit) %>% summarise(n0 = sum(zero), .groups = "drop") %>%
  mutate(lab = sprintf("%d of 542 scores exactly zero", n0))
short <- c("Smooth" = "Smooth", "HPCA (smooth and sparse)" = "HPCA")
fl <- sprintf("%s (%d zeros)", short[as.character(nz$fit)], nz$n0)
sb$fit_lab <- factor(fl[match(sb$fit, nz$fit)], levels = fl)
pb <- ggplot(sb, aes(gene, u, colour = phase)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_point(size = 0.55, alpha = 0.8) +
  facet_wrap(~ fit_lab, nrow = 1) +
  scale_colour_manual(values = cols, drop = FALSE) +
  labs(x = "Gene (ordered by phase class and peak time)", y = expression(u[i2]), title = expression("(b) Score vector " * bold(u)[2] * " of PC2")) +
  theme_hpca() + theme(plot.title = element_text(size = 9))
p <- (pa + pb + plot_layout(widths = c(1, 2.05), guides = "collect")) &
  theme(legend.position = "bottom") & guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1)))
save_hpca(p, file.path(fig_dir, "fig_yeast_scores.pdf"), width = 6.5, height = 3.0)
# numbers for the text
z <- M$lsv[, k] == 0
cat("PC2 zero scores by phase:\n"); print(table(factor(ph, levels = phl), z))
amp <- apply(info$y, 1, function(r) diff(range(r)))
cat("median range zero/nonzero:", round(median(amp[z]), 2), round(median(amp[!z]), 2), "\n")
cat("cor(u smooth, u HPCA) nonzero genes:", round(cor(u_s[!z], M$lsv[!z, k]), 3), "\n")
