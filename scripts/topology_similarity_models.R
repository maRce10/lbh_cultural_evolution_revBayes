# Regression models of the topological similarity between RevBayes models
# (output/revbayes/topology_similarity/model_pairs.csv, from scripts/topology_similarity.R).
#
# Response: log of the ASDSF between two models divided by the ASDSF between two runs of the same model, for
# clades of song types. 0 means the two models differ as much as two runs of the same model (same topologies);
# a coefficient b means they differ exp(b) times more.
# Random effects: lek, and both models of the pair (multi-membership), as each model is in several pairs.
#
#   contrast:   log_ratio ~ 0 + contrast + (1 | lek) + (1 | mm(model1, model2))
#   song types: the same plus the (scaled, log) number of song types compared, as a check that the differences
#               between contrasts are not due to the number of song types
#   alignment:  alignment pairs only, log_ratio ~ 0 + levels + (1 | lek) + (1 | mm(model1, model2)), to see which
#               alignments differ most. Each model is in only two alignment pairs, so the standard deviation of the
#               model effect has a boundary-avoiding gamma(2, 8) prior
#
# Run from the project root (a few minutes):
#   Rscript scripts/topology_similarity_models.R

suppressMessages(library(brms))

sim_dir <- "./output/revbayes/topology_similarity"
pairs <- read.csv(file.path(sim_dir, "model_pairs.csv"))
pairs$log_ratio <- log(pairs$ratio_song_type)
pairs$contrast <- factor(pairs$contrast, levels = c("alignment", "historical", "dataset", "none"))
pairs$song_types <- as.numeric(scale(log(pairs$shared_song_types)))

priors <- c(prior(normal(0, 2), class = "b"), prior(exponential(1), class = "sd"), prior(exponential(1), class = "sigma"))
fit <- function(formula, data, name)
  brm(formula, data = data, family = gaussian(), prior = priors, chains = 4, cores = 4, iter = 10000,
      control = list(adapt_delta = 0.999, max_treedepth = 15), seed = 1, backend = "cmdstanr",
      file = file.path(sim_dir, name), file_refit = "always")

m_contrast <- fit(log_ratio ~ 0 + contrast + (1 | lek) + (1 | mm(model1, model2)), pairs, "model_contrast")
m_song_types <- fit(log_ratio ~ 0 + contrast + song_types + (1 | lek) + (1 | mm(model1, model2)), pairs, "model_contrast_song_types")
# alignment pairs: each model is in only two pairs, so the standard deviation of the model effect is weakly
# identified and the sampler meets a funnel near 0 (divergent transitions with exponential(1) and exponential(3)).
# A gamma(2, 8) prior (mean 0.25, zero density at 0) keeps it away from that boundary
priors_alignment <- c(prior(normal(0, 2), class = "b"), prior(exponential(1), class = "sd", group = "lek"),
                      prior(gamma(2, 8), class = "sd", group = "mmmodel1model2"), prior(exponential(1), class = "sigma"))
m_alignment <- brm(log_ratio ~ 0 + levels + (1 | lek) + (1 | mm(model1, model2)),
                   data = droplevels(pairs[pairs$contrast == "alignment", ]), family = gaussian(), prior = priors_alignment,
                   chains = 4, cores = 4, iter = 10000, control = list(adapt_delta = 0.999, max_treedepth = 15),
                   seed = 1, backend = "cmdstanr", file = file.path(sim_dir, "model_alignment"), file_refit = "always")

for (m in list(m_contrast, m_song_types, m_alignment)) {
  print(summary(m))
  cat("divergent transitions:", sum(subset(nuts_params(m), Parameter == "divergent__")$Value), "\n")
}
