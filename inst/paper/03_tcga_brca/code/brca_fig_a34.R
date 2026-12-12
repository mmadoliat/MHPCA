
# ---- A3: tuning curves (scree, GCV, 50-fold CV) -------------------------------------------
# Scree from the basis representation: Gram square root G^{1/2}; methylation-only and weighted hybrid
eg <- eigen(G, symmetric = TRUE); Gh <- eg$vectors %*% diag(sqrt(pmax(eg$values, 0))) %*% t(eg$vectors)
Cm <- C0 %*% Gh                                                     # N x K, ||row||^2 = ||y_i - ybar||_H^2 (percent)
sv_m <- svd(Cm, nu = 0, nv = 0)$d^2; sv_h <- svd(cbind(scale(expr), sqrt(omega) * Cm), nu = 0, nv = 0)$d^2
scree <- data.frame(k = rep(1:8, 2), share = c(sv_m[1:8] / sum(sv_m), sv_h[1:8] / sum(sv_h)),
                    data = rep(c("methylation curves", "hybrid data (weighted)"), each = 8))
write.csv(scree, "results/brca_scree_v2.csv", row.names = FALSE)
p_s <- ggplot(scree, aes(k, 100 * share, colour = data)) + geom_vline(xintercept = 4, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.1) +
  scale_colour_manual(values = c("methylation curves" = "black", "hybrid data (weighted)" = hpca_accent)) +
  scale_x_continuous(breaks = 1:8) + labs(x = "component", y = "variance share (%)", title = "(a) scree") +
  theme_hpca(8) + theme(legend.position = "inside", legend.position.inside = c(0.62, 0.82),
                                 legend.background = element_blank(), legend.key.size = unit(0.7, "lines"), legend.text = element_text(size = 6.5))
tu <- rd("prev/fits/out/main_tuning.csv")
gcv <- rd("prev/fits/main_gcv_curves.csv") %>% group_by(PC) %>% mutate(rel = gcv / min(gcv)) %>% ungroup() %>% mutate(PC = paste0("PC", PC))
gsel <- data.frame(PC = PCS, log2alpha = log2(tu$alpha)) %>% left_join(gcv, by = c("PC", "log2alpha"))
p_g <- ggplot(gcv, aes(log2alpha, rel)) + geom_line(linewidth = 0.45) +
  geom_point(data = gsel, colour = hpca_accent, size = 1.5) + facet_wrap(~ PC, nrow = 1) +
  scale_y_log10() + labs(x = expression(log[2] ~ alpha), y = "GCV / min GCV", title = "(b) GCV for the roughness penalty") + theme_hpca(8)
cv <- rd("prev/fits/main_cv_curves.csv") %>% group_by(block, PC) %>%
  mutate(m = min(cv), rel = cv / m, lo = (cv - se) / m, hi = (cv + se) / m) %>% ungroup() %>%
  mutate(PC = paste0("PC", PC), block = factor(block, c("u", "fd", "nfd"),
         c("scores (u)", "B-spline coefficients (fd)", "gene loadings (nfd)")))
cv_lv <- levels(cv$block)
sel <- bind_rows(data.frame(block = "scores (u)", PC = PCS, degree = tu$sel_u),
                 data.frame(block = "B-spline coefficients (fd)", PC = PCS, degree = tu$sel_fd),
                 data.frame(block = "gene loadings (nfd)", PC = PCS, degree = tu$sel_nfd)) %>%
  left_join(cv %>% mutate(block = as.character(block)), by = c("block", "PC", "degree")) %>%
  mutate(block = factor(block, cv_lv))
cv_panel <- function(b, ttl) {
  ggplot(cv[cv$block == b, ], aes(degree, rel)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = hpca_band) +
    geom_line(linewidth = 0.4) + geom_point(data = sel[sel$block == b, ], colour = hpca_accent, size = 1.5) +
    facet_wrap(~ PC, nrow = 1, scales = "free_y") + labs(x = NULL, y = "CV / min CV", title = ttl) + theme_hpca(8)
}
p_cv <- cv_panel("scores (u)", "(c) 50-fold CV: number of zero scores") /
        cv_panel("B-spline coefficients (fd)", "(d) 50-fold CV: number of zero B-spline coefficients") /
        (cv_panel("gene loadings (nfd)", "(e) 50-fold CV: number of zero gene loadings") + labs(x = "degree of sparsity (number of zeros)"))
p_a3 <- (p_s + p_g + plot_layout(widths = c(1, 3))) / p_cv + plot_layout(heights = c(1, 3))
save_hpca(p_a3, "figures/fig_brca_tuning_curves.pdf", width = 6.5, height = 6.2)

# ---- A4: stability over 100 re-tuned subsample refits -------------------------------------------
zf <- zfreq %>% mutate(PC = factor(PC, PCS))
p_z <- ggplot(zf, aes(x, freq)) +
  geom_rect(data = zr, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = zero_grey) +
  geom_area(fill = hpca_band, colour = "black", linewidth = 0.35) +
  facet_wrap(~ PC, ncol = 1) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  scale_x_continuous(limits = xlim_mb, expand = expansion(mult = 0.01)) +
  labs(x = "chr7 position (Mb, hg19)", y = expression("share of refits with" ~ psi[k](t) == 0), title = "(a)") + theme_hpca(8)
gz <- rd("data/brca_subsample_gene_zero_freq.csv"); names(gz)[1] <- "gene"
show_g <- gz$gene[apply(gz[, PCS], 1, max) >= 0.2]
gzl <- gz %>% filter(gene %in% show_g) %>% pivot_longer(all_of(PCS), names_to = "PC", values_to = "freq") %>%
  left_join(data.frame(gene = rep(genes, 4), PC = rep(PCS, each = length(genes)), zero_full = as.vector(H$V == 0)), by = c("gene", "PC")) %>%
  mutate(gene = factor(gene, rev(gene_levels[gene_levels %in% show_g])), PC = factor(PC, PCS))
p_gz <- ggplot(gzl, aes(PC, gene, fill = freq)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_tile(data = gzl[gzl$zero_full, ], fill = NA, colour = hpca_accent, linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", freq)), size = 5.5 / .pt) +
  scale_fill_gradient(low = "white", high = "grey45", limits = c(0, 1)) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL, title = "(b)") +
  theme_hpca(8) + theme(axis.text.y = element_text(face = "italic"), panel.grid.major = element_blank(), legend.position = "none")
p_a4 <- p_z + p_gz + plot_layout(widths = c(2.3, 1))
save_hpca(p_a4, "figures/fig_brca_stability.pdf", width = 6.5, height = 4.0)
print(scree[scree$k <= 5, ])
