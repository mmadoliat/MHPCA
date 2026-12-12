
# ---- subsample refits: alignment, band, zero frequencies ---------------------------
sub_files <- sprintf("prev/subfits/out/sub_cv_b%03d_fd_loadings_fine.csv", 1:100)
sub_files <- sub_files[file.exists(sub_files)]; stopifnot(length(sub_files) == 100)
perms <- as.matrix(expand.grid(1:4, 1:4, 1:4, 1:4)); perms <- perms[apply(perms, 1, function(r) length(unique(r)) == 4), ]
l2 <- function(a, b) sum(a * b * dtf)
subF <- array(NA, c(length(tf), 4, length(sub_files))); subZ <- subF; cosH <- matrix(NA, length(sub_files), 4)
for (b in seq_along(sub_files)) {
  Fb <- as.matrix(rd(sub_files[b])[, PCS]); Vb <- as.matrix(rd(sub("fd_loadings_fine", "nfd_loadings", sub_files[b]))[, PCS])
  C <- matrix(NA, 4, 4)
  for (j in 1:4) for (k in 1:4) C[j, k] <- (l2(H$F[, j], Fb[, k]) + sum(H$V[, j] * Vb[, k])) /
      sqrt((l2(H$F[, j], H$F[, j]) + sum(H$V[, j]^2)) * (l2(Fb[, k], Fb[, k]) + sum(Vb[, k]^2)))
  pr <- perms[which.max(apply(perms, 1, function(r) sum(abs(C[cbind(1:4, r)])))), ]
  s <- sign(C[cbind(1:4, pr)]); cosH[b, ] <- abs(C[cbind(1:4, pr)])
  for (j in 1:4) { f <- s[j] * Fb[, pr[j]]
    subZ[, j, b] <- abs(f) < 1e-12
    subF[, j, b] <- f * sqrt(l2(H$F[, j], H$F[, j]) / l2(f, f)) }
}
band <- bind_rows(lapply(1:4, function(j) data.frame(PC = PCS[j], x = Mb(pos_f),
          lo = apply(subF[, j, ], 1, quantile, 0.05), hi = apply(subF[, j, ], 1, quantile, 0.95))))
zfreq <- bind_rows(lapply(1:4, function(j) data.frame(PC = PCS[j], x = Mb(pos_f), freq = rowMeans(subZ[, j, ]))))
stab <- data.frame(PC = PCS, median_cos = apply(cosH, 2, median), q05_cos = apply(cosH, 2, quantile, 0.05),
                   n_refits_with_zero = sapply(1:4, function(j) sum(apply(subZ[, j, ], 2, any))))
write.csv(stab, "results/brca_subsample_stability.csv", row.names = FALSE); print(stab)

# ---- R2: functional loadings, three fits, band, zero region, gene track ------------
interp <- c(PC1 = "cluster-wide hypermethylation (tumour vs normal)",
            PC2 = "HOXA7\u2013HOXA13 methylation with the luminal programme",
            PC3 = "HOXA1\u2013HOXA5 methylation with HOXA expression",
            PC4 = "HOXA1\u2013A5 vs HOXA10\u2013A13 contrast, zero over HOXA7\u2013A9")
pc_lab <- setNames(sprintf("%s (%s) \u2013 %s", PCS, pve_lab, interp[PCS]), PCS)
floads <- bind_rows(lapply(names(fits), function(nm) bind_rows(lapply(1:4, function(j)
  data.frame(fit = nm, PC = PCS[j], x = Mb(pos_f), y = fits[[nm]]$F[, j])))))
floads$fit <- factor(floads$fit, FITS)
zr <- zero_reg %>% mutate(xmin = Mb(start), xmax = Mb(end))
zr_lab <- zr %>% group_by(PC) %>% summarise(x = (min(xmin) + max(xmax)) / 2) %>%
  left_join(floads %>% filter(fit == "HPCA (smooth and sparse)") %>% group_by(PC) %>% summarise(ytop = max(y)), by = "PC")
p_load <- ggplot() +
  geom_rect(data = zr, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = zero_grey) +
  geom_text(data = zr_lab, aes(x = x, y = Inf, label = "exactly zero"), vjust = 1.4, size = 7 / .pt, colour = hpca_accent) +
  geom_ribbon(data = band, aes(x = x, ymin = lo, ymax = hi, fill = "subsample 5\u201395% band")) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(data = floads, aes(x, y, colour = fit, linetype = fit, linewidth = fit)) +
  facet_wrap(~ PC, ncol = 1, scales = "free_y", labeller = labeller(PC = pc_lab)) +
  scale_fit() + scale_fill_manual(values = c(hpca_band)) +
  scale_x_continuous(limits = xlim_mb, expand = expansion(mult = 0.01)) +
  labs(x = "chr7 position (Mb, hg19)", y = expression(psi[k](t))) +
  guides(colour = guide_legend(order = 1, override.aes = list(linewidth = c(0.35, 0.55, 0.75))),
         linetype = guide_legend(order = 1), fill = guide_legend(order = 2)) +
  theme_hpca() + theme(strip.text = element_text(hjust = 0, margin = margin(2, 4, 2, 4)),
                       legend.key.width = unit(1.6, "lines"))
p_r2 <- track_plot() / p_load + plot_layout(heights = c(0.55, 5.85))
save_hpca(p_r2, "figures/fig_brca_functional_loadings.pdf", width = 6.5, height = 6.4)
