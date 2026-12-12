# make_appendix_figs.R -- Appendix C figures drawn from the per-replicate metrics:
#   fig_sim_score_sparsity.pdf (fig:sim-score-sparsity), fig_sim_err_v.pdf (fig:sim-err-v),
#   fig_sim_err_psi_oracle.pdf (fig:sim-sfpca-oracle)
source("code/common.R")
# ---------------- score-sparsity recovery (cf. Zhao et al. 2025, Fig. D.3)
S <- rbindlist(list(m[method == "ReHPCA"], b[method == "sPCA"]), fill = TRUE)
S <- lab_factors(S)
S <- melt(S, id.vars = c(keys, "method", "sparse_lab"), measure.vars = c("score_zero_truegrp", "score_zero_other"),
          variable.name = "metric", value.name = "share")
S[, metric := factor(metric, levels = c("score_zero_truegrp", "score_zero_other"),
                     labels = c("true zero scores set to zero", "nonzero scores set to zero"))]
S[, pc := factor(paste0("PC ", component))]
S[, method := factor(method, levels = c("ReHPCA", "sPCA"))]
p <- ggplot(S, aes(sparse_lab, share, fill = method)) +
  geom_boxplot(width = 0.7, linewidth = 0.2, outlier.size = 0.1, outlier.alpha = 0.4, position = position_dodge(0.8)) +
  facet_grid(metric ~ pc, scales = "free_y") +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  scale_x_discrete(labels = c("high sparse" = "high", "middle sparse" = "middle", "low sparse" = "low")) +
  scale_fill_methods(labels = c("ReHPCA", "sparse PCA (vector part only)")) +
  labs(x = "sparsity of the scores", y = "share of scores") + theme_hpca(base_size = 8) +
  theme(panel.spacing.y = unit(8, "pt"))
save_hpca(p, file.path(FIG, "fig_sim_score_sparsity.pdf"), width = 6.5, height = 3.6)
# ---------------- Err(v) for HPCA, ReHPCA, PCA, sPCA
Vv <- rbindlist(list(m[, c(keys, "method", "err_v"), with = FALSE], b[method %in% c("PCA", "sPCA"), c(keys, "method", "err_v"), with = FALSE]))
Vv <- lab_factors(Vv)
Vv[, method := factor(method, levels = c("HPCA", "ReHPCA", "PCA", "sPCA"))]
Vv[, pc := factor(paste0("PC ", component))]
Vv[, sig := factor(paste0("sigma == ", noise))]
p <- ggplot(Vv, aes(N_f, err_v, fill = method)) +
  geom_boxplot(width = 0.8, linewidth = 0.2, outlier.size = 0.08, outlier.alpha = 0.4, position = position_dodge(0.85)) +
  facet_grid(pc ~ sig, labeller = labeller(sig = label_parsed)) +
  scale_y_log10() + scale_fill_methods(labels = c("HPCA", "ReHPCA", "PCA (vector part only)", "sparse PCA (vector part only)")) +
  labs(x = expression(N), y = expression(Err(hat(bold(v))[m*"'"]))) + theme_hpca(base_size = 8) +
  guides(fill = guide_legend(nrow = 1))
save_hpca(p, file.path(FIG, "fig_sim_err_v.pdf"), width = 6.5, height = 4.6)
# ---------------- Err(psi): curves-only methods incl. tuning variants (SFPCA oracle only here)
meths <- c("HPCA", "ReHPCA", "FPCA-PACE", "SFPCA", "SFPCA (oracle)")
Ep <- lab_factors(E[method %in% meths])
Ep[, method := factor(method, levels = meths)]
Ep[, pc := factor(paste0("PC ", component))]
Ep[, sig := factor(paste0("sigma == ", noise))]
cols5 <- c(hpca_method_cols[c("HPCA", "ReHPCA", "FPCA-PACE", "SFPCA")], "SFPCA (oracle)" = "#B9D3FF")
p <- ggplot(Ep, aes(N_f, err_psi, fill = method)) +
  geom_boxplot(width = 0.85, linewidth = 0.2, outlier.size = 0.08, outlier.alpha = 0.4, position = position_dodge(0.9)) +
  facet_grid(pc ~ sig, labeller = labeller(sig = label_parsed)) +
  scale_y_log10() + scale_fill_manual(values = cols5, labels = c("HPCA", "ReHPCA", "FPCA-PACE", "SFPCA (AIC)", "SFPCA (oracle)")) +
  labs(x = expression(N), y = expression(Err(hat(psi)[m*"'"]))) + theme_hpca(base_size = 8) +
  guides(fill = guide_legend(nrow = 1))
save_hpca(p, file.path(FIG, "fig_sim_err_psi_oracle.pdf"), width = 6.5, height = 4.6)
cat("done\n")
