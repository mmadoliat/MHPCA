
# ---- A1/A2: k-means on the HPCA scores, cluster-mean curves, silhouette -----------------------
# Scores = unit-norm score vectors u_k of the fit (as in the original analysis; ARI 0.26 with k = 6).
U <- H$U
set.seed(0); km6 <- kmeans(U, centers = 6, nstart = 50, iter.max = 100)
ari <- mclust::adjustedRandIndex(km6$cluster, grp)
ct <- table(cluster = km6$cluster, group = grp)
maj <- apply(ct, 1, function(r) names(r)[which.max(r)])
cl_order <- order(match(maj, GORD), -apply(ct, 1, max))
cl_new <- match(km6$cluster, cl_order)                       # relabel clusters by majority group
ct2 <- table(cluster = cl_new, group = grp); maj2 <- maj[cl_order]
write.csv(as.data.frame.matrix(ct2), "results/brca_kmeans6_crosstab_v2.csv")
cl_lab <- setNames(sprintf("Cluster %d (n = %d): %d %s", 1:6, as.integer(rowSums(ct2)),
                           sapply(1:6, function(k) ct2[k, maj2[k]]), maj2), 1:6)
cm_long <- data.frame(sample = rep(rownames(meth), times = length(sub_i)), cl = rep(cl_new, times = length(sub_i)),
                      x = rep(xg, each = N), y = as.vector(Yc))
cmean <- bind_rows(lapply(1:6, function(k) data.frame(cl = k, x = xg, y = unname(colMeans(Yc[cl_new == k, , drop = FALSE])))))
gmean <- bind_rows(lapply(1:6, function(k) data.frame(cl = k, group = maj2[k], x = xg, y = unname(colMeans(Yc[grp == maj2[k], , drop = FALSE])))))
gmean$group <- factor(gmean$group, GORD)
p_a1 <- ggplot(cm_long, aes(x, y)) +
  geom_line(aes(group = sample), colour = "grey55", alpha = 0.10, linewidth = 0.15) +
  geom_line(data = gmean, aes(colour = group), linetype = "22", linewidth = 0.5) +
  geom_line(data = cmean, colour = hpca_accent, linewidth = 0.6) +
  facet_wrap(~ cl, nrow = 2, labeller = labeller(cl = cl_lab)) +
  scale_colour_manual(values = brca_group_cols, drop = TRUE, labels = function(l) paste("mean of", l)) +
  scale_x_continuous(breaks = c(27.14, 27.18, 27.22), expand = expansion(mult = 0.01)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) + coord_cartesian(ylim = c(0, 100)) +
  labs(x = "chr7 position (Mb, hg19)", y = "methylation (%)") +
  guides(colour = guide_legend(nrow = 1)) + theme_hpca() + theme(strip.text = element_text(size = 7.5))
save_hpca(p_a1, "figures/fig_brca_cluster_means.pdf", width = 6.5, height = 3.9)
# silhouette vs k
D <- dist(U)
sil <- bind_rows(lapply(2:10, function(k) { set.seed(0); kk <- kmeans(U, centers = k, nstart = 50, iter.max = 100)
  data.frame(k = k, avg_sil = mean(silhouette(kk$cluster, D)[, 3]), ari = mclust::adjustedRandIndex(kk$cluster, grp)) }))
write.csv(sil, "results/brca_silhouette.csv", row.names = FALSE)
p_a2 <- ggplot(sil, aes(k, avg_sil)) + geom_line(linewidth = 0.5) + geom_point(size = 1.4) +
  geom_point(data = sil[sil$k == 6, ], colour = hpca_accent, size = 2.2) +
  scale_x_continuous(breaks = 2:10) + labs(x = "number of clusters k", y = "average silhouette width") + theme_hpca()
save_hpca(p_a2, "figures/fig_brca_silhouette.pdf", width = 3.2, height = 2.4)
cat("k-means k=6 ARI =", round(ari, 3), "\n"); print(ct2); print(sil)
