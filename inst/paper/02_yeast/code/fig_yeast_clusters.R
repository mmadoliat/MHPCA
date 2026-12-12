# fig_yeast_clusters.R -- A1: cluster-mean curves of k-means (k = 5) on the HPCA scores; A2: average silhouette vs k
# and phase composition of the clusters (appendix; analogues of Zhao et al. 2025, Figs. D.5-D.6)
source("code/yeast_fig_common.R"); library(patchwork); library(cluster)
Y <- readRDS("out/data/yeast_main.rds"); M <- Y$main; S <- M$scores
ph <- as.character(genes$phase); ph[is.na(ph)] <- "unlabelled"
# k-means with 100 random starts (seed 123), clusters numbered by the cycle order of their dominant phase
# (the labels in main_fit_gene_scores_clusters.csv, column kmeans5_cycle_ordered, were made the same way)
set.seed(123); km <- kmeans(S, 5, nstart = 100)
cl <- genes$kmeans5_cycle_ordered
stopifnot(mclust::adjustedRandIndex(km$cluster, cl) == 1)
D <- dist(S)
sil <- sapply(2:10, function(k) { set.seed(123); mean(silhouette(kmeans(S, k, nstart = 100)$cluster, D)[, 3]) })
sil_df <- data.frame(k = 1:10, sil = c(0, sil))
kbest <- sil_df$k[which.max(sil_df$sil)]
lab <- ph != "unlabelled"
ari <- mclust::adjustedRandIndex(cl[lab], ph[lab])
set.seed(123); km_raw <- kmeans(info$y, 5, nstart = 100); ari_raw <- mclust::adjustedRandIndex(km_raw$cluster[lab], ph[lab])
set.seed(123); km4 <- kmeans(S, 4, nstart = 100); ari4 <- mclust::adjustedRandIndex(km4$cluster[lab], ph[lab])
# --- A1: cluster-mean curves
y <- info$y
dom <- sapply(1:5, function(j) { t <- table(factor(ph[cl == j & lab], levels = phases)); names(t)[which.max(t)] })
share <- sapply(1:5, function(j) { t <- table(factor(ph[cl == j & lab], levels = phases)); max(t) / sum(t) })
rngm <- sapply(1:5, function(j) diff(range(colMeans(y[cl == j, , drop = FALSE]))))
strip <- sprintf("Cluster %d (n = %d)\n%.0f%% %s, range %.1f", 1:5, as.vector(table(cl)), 100 * share, dom, rngm)
long <- data.frame(gene = rep(seq_len(nrow(y)), times = 18), time = rep(tg, each = nrow(y)), value = as.vector(y),
                   cl = rep(cl, times = 18)) %>% mutate(panel = factor(strip[cl], levels = strip))
cm <- long %>% group_by(panel, cl, time) %>% summarise(m = mean(value), .groups = "drop") %>% mutate(phase = dom[cl], what = "Cluster mean")
pm <- bind_rows(lapply(1:5, function(j) data.frame(panel = strip[j], time = tg, m = colMeans(y[ph == dom[j], ]), phase = dom[j]))) %>%
  mutate(panel = factor(panel, levels = strip), what = "Mean of the dominant phase class")
pA1 <- ggplot(long, aes(time, value)) +
  geom_line(aes(group = gene), colour = "grey55", alpha = 0.2, linewidth = 0.2) +
  geom_line(data = pm, aes(y = m, colour = phase, linetype = what), linewidth = 0.55) +
  geom_line(data = cm, aes(y = m, colour = phase, linetype = what), linewidth = 0.8) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = yeast_phase_cols, breaks = phases, drop = FALSE) +
  scale_linetype_manual(values = c("Cluster mean" = "solid", "Mean of the dominant phase class" = "22")) +
  scale_x_continuous(breaks = c(0, 56, 112)) + coord_cartesian(ylim = c(-2.6, 2.6)) +
  labs(x = "Time after release from alpha-factor arrest (min)", y = "Expression (log ratio)") +
  guides(colour = guide_legend(order = 1, nrow = 1), linetype = guide_legend(order = 2, nrow = 1)) +
  theme_hpca() + theme(strip.text = element_text(size = 7.5), legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
save_hpca(pA1, file.path(fig_dir, "fig_yeast_cluster_curves.pdf"), width = 6.5, height = 2.9)
# --- A2: silhouette and phase composition
pS <- ggplot(sil_df, aes(k, sil)) +
  geom_vline(xintercept = kbest, linetype = "22", colour = "grey40", linewidth = 0.4) +
  geom_line(colour = "black", linewidth = 0.5) + geom_point(size = 1.4) +
  geom_point(data = filter(sil_df, k == 5), colour = hpca_accent, size = 2.4, shape = 21, stroke = 0.9) +
  scale_x_continuous(breaks = 1:10) + labs(x = "Number of clusters k", y = "Average silhouette width", title = "(a) Choice of k") +
  theme_hpca() + theme(plot.title = element_text(size = 9))
comp <- data.frame(cl = factor(cl), phase = factor(ph, levels = c(phases, "unlabelled"))) %>% count(cl, phase)
pC <- ggplot(comp, aes(x = cl, y = n, fill = phase)) + geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  coord_flip() + scale_x_discrete(limits = rev(levels(comp$cl)), labels = function(z) paste("Cluster", z)) +
  scale_fill_manual(values = c(yeast_phase_cols, unlabelled = "grey75")) +
  labs(x = NULL, y = "Number of genes", title = "(b) Phase classes in the k = 5 clusters") +
  guides(fill = guide_legend(nrow = 1)) + theme_hpca() + theme(plot.title = element_text(size = 9))
pA2 <- (pS + pC + plot_layout(widths = c(1, 1.35), guides = "collect")) & theme(legend.position = "bottom", legend.key.size = unit(0.7, "lines"))
save_hpca(pA2, file.path(fig_dir, "fig_yeast_silhouette.pdf"), width = 6.5, height = 2.6)
res <- list(sil = sil_df, kbest = kbest, ari = ari, ari_raw = ari_raw, ari_k4 = ari4, sizes = as.vector(table(cl)), dom = dom, share = share, range = rngm,
            nmi = NA)
saveRDS(res, "out/data/yeast_clusters.rds")
cat("silhouette:", round(sil_df$sil, 3), " best k:", kbest, "\nARI k=5:", round(ari, 3), " raw curves:", round(ari_raw, 3), " k=4:", round(ari4, 3), "\n")
cat("sizes:", res$sizes, " dominant:", dom, " share:", round(share, 2), " range:", round(rngm, 2), "\n")
