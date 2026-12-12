# fig_yeast_tuning.R -- A3: GCV over alpha and CV over the degrees of sparsity for the main fit;
# A4: degrees of sparsity selected with 20 other CV fold assignments (appendix)
source("code/yeast_fig_common.R"); library(patchwork)
Y <- readRDS("out/data/yeast_main.rds"); M <- Y$main
V <- readRDS("out/data/yeast_v2_fits_mhpca_hfv.rds")
pc_cols <- c(PC1 = "black", PC2 = hpca_accent, PC3 = "#2166AC", PC4 = "grey55")
# ---- A3a: GCV and effective df
A <- 2^(-10:1)
g <- bind_rows(lapply(1:4, function(k) data.frame(pc = paste0("PC", k), log2a = log2(A), gcv = M$GCVs[[k]] / M$GCVs[[k]][1])))
dfa <- V$df
df_at <- function(l) approx(dfa$log2a, dfa$df, xout = l)$y
pG <- ggplot(g, aes(log2a, gcv, colour = pc)) + geom_line(linewidth = 0.5) + geom_point(size = 1.1) +
  scale_colour_manual(values = pc_cols) +
  scale_x_continuous(breaks = seq(-10, 0, by = 2), sec.axis = sec_axis(~ ., breaks = c(-10, -6, -2, 1), labels = function(b) sprintf("%.2f", df_at(b)), name = "effective df (of 16)")) +
  labs(x = expression(log[2] * alpha), y = expression("GCV(" * alpha * ") / GCV(" * 2^-10 * ")"), title = "(a) GCV over the smoothing grid") +
  theme_hpca() + theme(plot.title = element_text(size = 9))
pD <- ggplot(dfa, aes(log2a, df)) +
  annotate("rect", xmin = -10, xmax = 1, ymin = -Inf, ymax = Inf, fill = hpca_band, alpha = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(data = filter(dfa, log2a %in% c(1, 8, 20)), size = 1.3) +
  labs(x = expression(log[2] * alpha), y = "effective df", title = "(b) Effective df; shaded: grid used") +
  theme_hpca() + theme(plot.title = element_text(size = 9))
pA3a <- (pG + pD + plot_layout(widths = c(1.3, 1), guides = "collect")) & theme(legend.position = "bottom")
save_hpca(pA3a, file.path(fig_dir, "fig_yeast_gcv.pdf"), width = 6.5, height = 2.7)
# ---- A3b: CV curves
typ <- c(CVs_u = "Scores (of 542)", CVs_fd = "B-spline coefficients (of 16)", CVs_nfd = "TF loadings (of 106)")
cvd <- bind_rows(lapply(names(typ), function(nm) bind_rows(lapply(1:4, function(k) {
  z <- M[[nm]][[k]]; if (is.list(z)) z <- z[[1]]
  data.frame(type = typ[nm], pc = paste0("PC", k), gamma = z[, "gamma"], cv = z[, "CV"], se = z[, "SE"]) })))) %>%
  mutate(type = factor(type, levels = typ))
sel <- cvd %>% group_by(type, pc) %>% summarise(gmin = gamma[which.min(cv)], thr = min(cv) + se[which.min(cv)],
                                                g1se = max(gamma[cv <= thr]), .groups = "drop")
selc <- sel %>% tidyr::pivot_longer(c(gmin, g1se), names_to = "rule", values_to = "g") %>%
  mutate(rule = factor(c(gmin = "minimum CV", g1se = "one-SE rule (selected)")[rule], levels = c("minimum CV", "one-SE rule (selected)")))
cvd <- cvd %>% group_by(type, pc) %>% mutate(z = (cv - min(cv)) / se[which.min(cv)], zlo = z - se / se[which.min(cv)], zhi = z + se / se[which.min(cv)]) %>% ungroup()
pCV <- ggplot(cvd, aes(gamma, z)) +
  geom_ribbon(aes(ymin = zlo, ymax = zhi), fill = hpca_band) +
  geom_line(linewidth = 0.4) +
  geom_hline(yintercept = 1, colour = "grey50", linetype = "22", linewidth = 0.3) +
  geom_vline(data = selc, aes(xintercept = g, colour = rule, linetype = rule), linewidth = 0.45) +
  facet_grid(pc ~ type, scales = "free_x") +
  coord_cartesian(ylim = c(-1.2, 5)) +
  scale_colour_manual(values = c("minimum CV" = "grey40", "one-SE rule (selected)" = hpca_accent)) +
  scale_linetype_manual(values = c("minimum CV" = "22", "one-SE rule (selected)" = "solid")) +
  labs(x = "Degree of sparsity (number of entries set to zero)", y = "(CV \u2212 min CV) / SE at the minimum") +
  theme_hpca()
save_hpca(pCV, file.path(fig_dir, "fig_yeast_cv.pdf"), width = 6.5, height = 5.4)
# ---- A4: selected degrees across fold seeds
met <- read.csv("in/yeast_fit_metrics_all.csv")
get <- function(rule) bind_rows(lapply(1:20, function(s) { r <- met[met$fit == sprintf("seed%02d_omega_%s", s, rule), ]
  data.frame(seed = s, rule = rule, pc = paste0("PC", 1:4), u = unlist(r[paste0("zero_u_PC", 1:4)]),
             nfd = 106 - unlist(r[paste0("nTF_PC", 1:4)]), fd = unlist(r[paste0("zero_fcoef_PC", 1:4)])) }))
ss <- bind_rows(get("min"), get("1se")) %>% tidyr::pivot_longer(c(u, nfd, fd), names_to = "what", values_to = "deg")
lab3 <- c(u = "Scores set to zero", nfd = "TF loadings set to zero", fd = "B-spline coefficients set to zero")
ss <- ss %>% mutate(what = factor(lab3[what], levels = lab3), rule = factor(c(min = "minimum CV", `1se` = "one-SE rule")[rule], levels = c("minimum CV", "one-SE rule")))
earlier <- data.frame(pc = rep(paste0("PC", 1:4), 3), what = factor(rep(lab3, each = 4), levels = lab3),
                      deg = c(84, 280, 377, 450, 35, 29, 42, 27, 4, 0, 0, 1), src = "earlier version (dissertation)")
mainf <- data.frame(pc = rep(paste0("PC", 1:4), 3), what = factor(rep(lab3, each = 4), levels = lab3),
                    deg = c(M$sel_u, M$sel_nfd, M$sel_fd), src = "main fit (fold seed 123)")
pts <- bind_rows(earlier, mainf)
pA4 <- ggplot(ss, aes(pc, deg)) +
  geom_point(aes(colour = rule), position = position_jitterdodge(jitter.width = 0.25, jitter.height = 0, dodge.width = 0.7, seed = 1), size = 0.9, alpha = 0.85) +
  geom_point(data = pts, aes(shape = src), size = 2.2, stroke = 0.6, colour = "black") +
  facet_wrap(~ what, scales = "free_y") +
  scale_colour_manual(values = c("minimum CV" = "grey60", "one-SE rule" = hpca_accent)) +
  scale_shape_manual(values = c("earlier version (dissertation)" = 8, "main fit (fold seed 123)" = 5)) +
  labs(x = NULL, y = "Selected degree of sparsity") +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 2)), shape = guide_legend(order = 2)) +
  theme_hpca()
save_hpca(pA4, file.path(fig_dir, "fig_yeast_seeds.pdf"), width = 6.5, height = 2.7)
rng <- ss %>% group_by(rule, what, pc) %>% summarise(r = paste0(min(deg), "-", max(deg)), .groups = "drop") %>% tidyr::pivot_wider(names_from = pc, values_from = r)
print(as.data.frame(rng)); print(as.data.frame(sel))
