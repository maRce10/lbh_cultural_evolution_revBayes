# Figure 4 of the manuscript: relative fit of the relaxed vs global clock.
# Adapted from the clock chunks of Figures_and_tables.Rmd; the innermost lines mark
# natural log Bayes factors of +-1, the threshold for support used in the text.
# Run from the project root.
library(tidyverse)
library(rcartocolor)

ml <- read.table("output/revbayes/marginal_likelihoods/ml_results.tsv", header = TRUE)

clck <- ml |>
  select(!c(burnin, generations)) |>
  pivot_wider(values_from = c(SS_lnML, PS_lnML, seconds), names_from = clock, id_cols = c(lek, alignment, historical, times, replicate)) |>
  mutate(log10BF = (SS_lnML_Uexp - SS_lnML_global) / log(10),
         hist_group = if_else(historical == "full", "full", "recent/extant"),
         times = fct_recode(times, "none" = "extant"),
         alignment = fct_recode(alignment, "MAFFT-agnostic" = "agnostic", "MAFFT-optimal" = "optimal", "PRANK-TN93" = "prank"))
stopifnot(!anyNA(clck$log10BF))

threshold <- log10(exp(1))

p <- ggplot(clck, aes(y = log10BF, x = times, fill = alignment, color = alignment)) +
  geom_hline(yintercept = 0, color = "grey", lty = 3) +
  geom_hline(yintercept = c(-2, 2), color = "grey", lty = 1) +
  geom_hline(yintercept = c(-1, 1), color = "grey", lty = 2) +
  geom_hline(yintercept = c(-threshold, threshold), color = "grey", lty = 4) +
  geom_point(position = position_jitter(width = .2, height = 0, seed = 1), size = 1.5, alpha = .7) +
  facet_grid(hist_group ~ lek) +
  scale_color_carto_d(palette = "Prism") +
  scale_fill_carto_d(palette = "Prism") +
  labs(x = "Historical sampling times", y = expression("log"[10]*(BF["relaxed vs global"]))) +
  theme_bw(base_size = 7) +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.box = "horizontal")

ggsave("manuscript/Figures/Fig4_V2.png", p, width = 180, height = 90, units = "mm", device = png, dpi = 600)
cat(nrow(clck), "points\n")
