# fig_yeast_methods.R -- functional parts of the first four PCs from HPCA, HFV-PCA, SupSFPCA and SupPCA
# (redraw of the earlier hpca_comparison_real_data3.pdf from fits re-run on raj; see yeast_v2_fits.R)
source("code/yeast_fig_common.R")
Y <- readRDS("out/data/yeast_main.rds"); M <- Y$main
V <- readRDS("out/data/yeast_v2_fits_mhpca_hfv.rds"); Sp <- readRDS("out/data/yeast_v2_fits_sup.rds")
if (file.exists("out/data/yeast_v2_fits_suppca.rds")) Sp$suppca <- readRDS("out/data/yeast_v2_fits_suppca.rds")$suppca
stopifnot(is.null(Sp$supsfpca$error), is.null(Sp$suppca$error))
trap <- function(t, f) sum(diff(t) * (head(f, -1) + tail(f, -1)) / 2)
unitL2 <- function(t, F) sweep(F, 2, sqrt(apply(F, 2, function(f) trap(t, f^2))), "/")
h_tt <- unitL2(tt, M$feval)                                    # HPCA functional parts, unit L2 norm on [0, 119]
h_tg <- unitL2(tg, bsp(tg) %*% M$fcoef)
comp <- list("HFV-PCA" = V$hfv$psi_tg, "SupSFPCA" = Sp$supsfpca$V, "SupPCA" = Sp$suppca$V)
comp <- lapply(comp, function(F) { F <- unitL2(tg, as.matrix(F)); sweep(F, 2, sign(colSums(F * h_tg)), "*") })
meth_cols <- c("HPCA" = hpca_accent, "HFV-PCA" = "#2166AC", "SupSFPCA" = "#CD9600", "SupPCA" = "#7CAE00")
meth_lty  <- c("HPCA" = "solid", "HFV-PCA" = "22", "SupSFPCA" = "solid", "SupPCA" = "42")
lab <- sprintf("PC%d", 1:4)
d <- bind_rows(data.frame(method = "HPCA", time = tt, value = as.vector(h_tt), pc = rep(lab, each = length(tt))),
               bind_rows(lapply(names(comp), function(nm) data.frame(method = nm, time = tg, value = as.vector(comp[[nm]]), pc = rep(lab, each = length(tg)))))) %>%
  mutate(method = factor(method, levels = names(meth_cols)))
p <- ggplot(d, aes(time, value, colour = method, linetype = method)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(aes(linewidth = method)) +
  geom_point(data = filter(d, method != "HPCA"), size = 0.8, show.legend = FALSE) +
  facet_wrap(~ pc, nrow = 2) +
  scale_colour_manual(values = meth_cols) + scale_linetype_manual(values = meth_lty) +
  scale_linewidth_manual(values = c("HPCA" = 0.8, "HFV-PCA" = 0.55, "SupSFPCA" = 0.45, "SupPCA" = 0.45), guide = "none") +
  scale_x_continuous(breaks = seq(0, 119, by = 14), expand = expansion(mult = 0.01)) +
  labs(x = "Time after release from alpha-factor arrest (min)", y = "Functional loading (unit L2 norm)") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.7))) +
  theme_hpca()
save_hpca(p, file.path(fig_dir, "fig_yeast_methods.pdf"), width = 6.5, height = 4.4)
sim <- sapply(comp, function(F) sapply(1:4, function(k) cor(F[, k], h_tg[, k])))
dist <- sapply(comp, function(F) sapply(1:4, function(k) sqrt(trap(tg, (F[, k] - h_tg[, k])^2))))
rownames(sim) <- rownames(dist) <- lab
cat("correlation with HPCA (18 time points):\n"); print(round(sim, 2)); cat("L2 distance:\n"); print(round(dist, 2))
cat("SupSFPCA zero loadings per PC:", colSums(Sp$supsfpca$V == 0), "; times:", Sp$supsfpca$time, Sp$suppca$time, "\n")
saveRDS(list(cor = sim, dist = dist, npc_hfv = V$hfv$npc), "out/data/yeast_methods_similarity.rds")
