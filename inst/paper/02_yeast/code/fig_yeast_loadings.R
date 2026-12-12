# fig_yeast_loadings.R -- R2: functional loadings psi_k(t) of the four hybrid PCs (Section 7)
source("code/yeast_fig_common.R")
Y <- readRDS("out/data/yeast_main.rds"); M <- Y$main
V <- readRDS("out/data/yeast_v2_fits_mhpca_hfv.rds")
align <- function(F) sweep(F, 2, sign(colSums(F * M$feval)), "*")
fits <- list("Unregularized" = align(V$unreg$feval), "Smooth" = align(V$smooth$feval), "HPCA (smooth and sparse)" = M$feval)
pve <- round(100 * M$pve, 1)
interp <- c("oscillation over both cycles: G1 and M/G1 genes (+) vs S, S/G2 and G2/M genes (\u2212)",
            "quarter-cycle shift of PC1: G2/M and M/G1 genes (+) vs G1 and S genes (\u2212)",
            "level in the first vs the second cycle",
            "transient in the first 10 min after release; mainly a TF component")
ttl <- sprintf("PC%d (%.1f%%) \u2013 %s", 1:4, pve, interp)
lev <- ttl
df <- bind_rows(lapply(names(fits), function(nm) data.frame(time = tt, value = as.vector(fits[[nm]]),
        pc = rep(1:4, each = length(tt)), fit = nm))) %>% mutate(fit = factor(fit, levels = names(hpca_fit_cols)), panel = factor(ttl[pc], levels = lev))
band <- Y$band %>% mutate(panel = factor(ttl[pc], levels = lev))
# B-spline basis functions whose HPCA coefficient is exactly zero (no interval of psi is exactly zero, since no four
# consecutive coefficients vanish); marked by a cross at the peak of that basis function
pk <- tt[apply(Btt, 2, which.max)]
zc <- do.call(rbind, lapply(1:4, function(k) { j <- which(abs(M$fcoef[, k]) < 1e-12); if (length(j)) data.frame(pc = k, time = pk[j]) }))
rng <- df %>% group_by(panel) %>% summarise(lo = min(value), hi = max(value), .groups = "drop")
zc <- zc %>% mutate(panel = factor(ttl[pc], levels = lev)) %>% left_join(rng, by = "panel") %>% mutate(y = lo - 0.06 * (hi - lo))
p <- ggplot(df, aes(time, value)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(data = band, aes(x = time, ymin = lo, ymax = hi, fill = "5\u201395% band of HPCA over 20 CV-fold refits"), inherit.aes = FALSE) +
  geom_line(aes(colour = fit, linetype = fit, linewidth = fit)) +
  geom_point(data = zc, aes(time, y, shape = "peak of a B-spline whose HPCA coefficient is zero"), size = 1.6, stroke = 0.6, colour = "black") +
  facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  scale_fit() + scale_fill_manual(values = hpca_band) + scale_shape_manual(values = 4) +
  scale_x_continuous(breaks = seq(0, 119, by = 14), expand = expansion(mult = 0.01)) +
  labs(x = "Time after release from alpha-factor arrest (min)", y = expression(psi[k](t))) +
  guides(colour = guide_legend(order = 1, nrow = 1), linetype = guide_legend(order = 1, nrow = 1),
         fill = guide_legend(order = 2), shape = guide_legend(order = 3)) +
  theme_hpca() + theme(strip.text = element_text(hjust = 0, size = 8.5), legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
save_hpca(p, file.path(fig_dir, "fig_yeast_loadings.pdf"), width = 6.5, height = 6.4)
cat("corr with HPCA  unreg:", round(sapply(1:4, function(k) cor(fits[[1]][, k], M$feval[, k])), 3),
    " smooth:", round(sapply(1:4, function(k) cor(fits[[2]][, k], M$feval[, k])), 3), "\n")
