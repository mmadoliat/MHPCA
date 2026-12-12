# fig_yeast_tf_heatmap.R -- R5-style compact heatmap of TF loadings (appendix only)
source("code/yeast_fig_common.R")
Y <- readRDS("out/data/yeast_main.rds"); M <- Y$main
tf <- read.csv("in/main_fit_tf_loadings.csv", stringsAsFactors = FALSE)
stopifnot(identical(tf$TF, M$tfnames))
L <- t(M$vload); colnames(L) <- paste0("PC", 1:4); rownames(L) <- M$tfnames
R <- sweep(L, 2, apply(abs(L), 2, max), "/")                 # loading relative to the largest |v| of its component
top <- unique(unlist(lapply(1:4, function(k) M$tfnames[order(-abs(L[, k]))[1:8]])))
wang <- tf$TF[as.character(tf$wang2007) %in% c("TRUE", "True")]
oth <- setdiff(top, wang)
keep <- c(wang, oth)
# order within group by the component with the largest |relative loading|, then by sign
ordr <- function(v) { a <- apply(abs(R[v, , drop = FALSE]), 1, which.max); s <- sapply(seq_along(v), function(i) R[v[i], a[i]]); v[order(a, -s)] }
keep <- c(ordr(wang), ordr(oth))
grp <- ifelse(keep %in% wang, "21 cell-cycle TFs of Wang et al. (2007)", "other leading TFs")
nsel <- colSums(L != 0); nw <- colSums(L[wang, ] != 0)
rowlab <- sprintf("PC%d (%d TFs; %d of 21)", 1:4, nsel, nw)
d <- expand.grid(tf = keep, pc = 1:4, stringsAsFactors = FALSE) %>%
  mutate(v = R[cbind(match(tf, rownames(R)), pc)], zero = L[cbind(match(tf, rownames(L)), pc)] == 0,
         grp = factor(grp[match(tf, keep)], levels = unique(grp)), tf = factor(tf, levels = keep),
         row = factor(rowlab[pc], levels = rev(rowlab)), tfl = paste0(substr(tf, 1, 1), tolower(substring(tf, 2))))
d$tfl <- factor(d$tfl, levels = unique(d$tfl[order(d$tf)]))
p <- ggplot(d, aes(tfl, row)) +
  geom_tile(aes(fill = ifelse(zero, NA, v)), colour = "white", linewidth = 0.3) +
  geom_tile(data = filter(d, zero), fill = zero_cell, colour = "white", linewidth = 0.3) +
  facet_grid(~ grp, scales = "free_x", space = "free_x") +
  scale_fill_loading(1, na.value = zero_cell, breaks = c(-1, -0.5, 0, 0.5, 1)) +
  labs(x = NULL, y = NULL) + guides(fill = guide_colourbar(title = "relative\nloading")) +
  theme_hpca(legend = "right") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5), panel.grid.major = element_blank(),
        legend.title = element_text(size = 7.5), legend.key.height = unit(0.9, "lines"), legend.key.width = unit(0.5, "lines"),
        strip.text = element_text(size = 7.5))
save_hpca(p, file.path(fig_dir, "fig_yeast_tf_heatmap.pdf"), width = 6.5, height = 2.5)
cat("TFs shown:", length(keep), " (Wang", length(wang), "+ other", length(oth), ")\n")
