
# ---- R1: methylation curves by group (replaces old Fig 8.1) ------------------------
# Curves are the K = 60 B-spline representations used in the fit (percent scale), evaluated on a
# 401-point grid; raw probe values are too jagged at this scale to show group differences.
Bf_all <- as.matrix(rd("fits/basis_fine.csv")); C0 <- as.matrix(rd("fits/data_coefs_pct_centred.csv")[, -1])
stopifnot(identical(rd("fits/data_coefs_pct_centred.csv")$sample, rownames(meth)))
mu_f <- rd("fits/mean_curve_pct_fine.csv")$mean_pct
sub_i <- seq(1, length(tf), by = 5)                                   # 401 grid points
Yc <- sweep(C0 %*% t(Bf_all[sub_i, ]), 2, mu_f[sub_i], "+")           # N x 401 curves (percent)
xg <- Mb(pos_f[sub_i])
mlong <- data.frame(sample = rep(rownames(meth), times = length(sub_i)), group = rep(grp, times = length(sub_i)),
                    x = rep(xg, each = N), y = as.vector(Yc))
gm <- bind_rows(lapply(GORD, function(g) data.frame(group = g, x = xg, y = colMeans(Yc[grp == g, , drop = FALSE]))))
om_all <- data.frame(x = xg, y = mu_f[sub_i])
ncount <- table(grp)
lab_g <- setNames(sprintf("%s (n = %d)", GORD, as.integer(ncount[GORD])), GORD)
mlong$group <- factor(mlong$group, GORD); gm$group <- factor(gm$group, GORD)
p_r1 <- ggplot(mlong, aes(x, y)) +
  geom_line(aes(group = sample), colour = "grey55", alpha = 0.10, linewidth = 0.15) +
  geom_line(data = gm, aes(colour = group), linewidth = 0.6) +
  geom_line(data = om_all, colour = "black", linetype = "22", linewidth = 0.35) +
  facet_wrap(~ group, nrow = 2, labeller = labeller(group = lab_g)) +
  scale_colour_manual(values = brca_group_cols, guide = "none") +
  scale_x_continuous(breaks = c(27.14, 27.18, 27.22), expand = expansion(mult = 0.01)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) + coord_cartesian(ylim = c(0, 100)) +
  labs(x = "chr7 position (Mb, hg19)", y = "methylation (%)") + theme_hpca()
save_hpca(p_r1, "figures/fig_brca_raw_curves.pdf", width = 6.5, height = 3.6)
