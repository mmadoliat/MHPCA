# fig_yeast_raw.R -- R1: raw expression curves by Spellman phase (Section 2, replaces raw_expression.pdf)
source("code/yeast_fig_common.R")
y <- info$y
long <- data.frame(gene = rep(seq_len(nrow(y)), times = ncol(y)), time = rep(tg, each = nrow(y)), value = as.vector(y),
                   phase = rep(genes$phase, times = ncol(y)))
grp_lev <- c(phases, "All genes")
n_by <- c(table(factor(genes$phase, levels = phases)), "All genes" = nrow(y))
strip <- setNames(sprintf("%s (n = %d)", grp_lev, n_by[grp_lev]), grp_lev)
raw <- bind_rows(filter(long, !is.na(phase)) %>% mutate(panel = phase), mutate(long, panel = "All genes")) %>%
  mutate(panel = factor(strip[panel], levels = strip))
gm <- raw %>% group_by(panel, time) %>% summarise(m = mean(value), .groups = "drop") %>%
  mutate(group = sub(" \\(.*", "", as.character(panel))) %>% filter(group != "All genes")
om <- long %>% group_by(time) %>% summarise(m = mean(value), .groups = "drop")
om <- tidyr::crossing(om, panel = factor(strip, levels = strip))
cols <- c(yeast_phase_cols, "All genes" = "black")
p <- ggplot(raw, aes(time, value)) +
  geom_line(aes(group = gene), colour = "grey55", alpha = 0.18, linewidth = 0.2) +
  geom_line(data = om, aes(y = m, linetype = "Overall mean"), colour = "black", linewidth = 0.5) +
  geom_line(data = gm, aes(y = m, colour = group), linewidth = 0.75) +
  facet_wrap(~ panel, nrow = 2) +
  scale_colour_manual(values = cols, breaks = phases, name = NULL, labels = paste(phases, "mean")) +
  scale_linetype_manual(values = c("Overall mean" = "22"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 119, by = 28), expand = expansion(mult = 0.01)) +
  coord_cartesian(ylim = c(-2.6, 2.6)) +
  labs(x = "Time after release from alpha-factor arrest (min)", y = "Expression (log ratio)") +
  guides(colour = guide_legend(nrow = 1, order = 1, override.aes = list(linewidth = 0.9)), linetype = guide_legend(order = 2)) +
  theme_hpca()
save_hpca(p, file.path(fig_dir, "fig_yeast_raw.pdf"), width = 6.5, height = 3.6)
cat("clipped values outside [-2.6, 2.6]:", sum(abs(y) > 2.6), "of", length(y), "\n")
