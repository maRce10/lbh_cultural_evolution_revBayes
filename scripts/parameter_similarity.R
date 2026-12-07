# Similarity of the fossilized birth-death and clock parameters between RevBayes models: do different alignments,
# historical records and datasets lead to the same estimates? Uses the .log files of the two MCMC runs of each model
# in output/revbayes/mcmc_runs/ (relaxed clock) and the pairs of models of scripts/topology_similarity.R
# (output/revbayes/topology_similarity/model_pairs.csv).
#
# For each pair and parameter:
#   - the posterior median and 95% interval of each model (both runs pooled)
#   - the Kolmogorov-Smirnov distance between the posteriors of the two models (0 = the same distribution, 1 = no
#     overlap) and, as the baseline, between the two runs of each model (averaged over the two models)
#   - the difference between the medians in units of posterior standard deviation (mean of the two models)
#
# Parameters: speciation, extinction, diversification and turnover rates, sampling rate of historical records (psi),
# origin time, age of the extant song types, number of sampled ancestors, mean clock rate and the gamma shape of the
# site rates. psi and the number of sampled ancestors are only compared between models with historical records.
#
# Run from the project root (about a minute):
#   Rscript scripts/parameter_similarity.R

in_dir <- "./output/revbayes/mcmc_runs"
out_dir <- "./output/revbayes/topology_similarity"

params <- c("speciation_rate", "extinction_rate", "diversification", "turnover", "psi", "origin_time", "age_extant",
            "num_samp_anc", "branch_rates_mean", "alpha_song")
fossil_params <- c("psi", "num_samp_anc")

pairs <- read.csv(file.path(out_dir, "model_pairs.csv"))[, c("lek", "contrast", "model1", "model2", "levels")]
mods <- unique(c(pairs$model1, pairs$model2))
logs <- lapply(setNames(mods, mods), function(m)
  lapply(c(run1 = "run1", run2 = "run2"), function(r)
    read.delim(file.path(in_dir, m, paste0(m, "_", r, ".log")))[, params]))

ks <- function(a, b) suppressWarnings(unname(ks.test(a, b)$statistic))

res <- list()
for (k in seq_len(nrow(pairs))) for (v in params) {
  p <- pairs[k, ]
  if (v %in% fossil_params && p$contrast == "none") next
  a1 <- logs[[p$model1]]$run1[[v]]; a2 <- logs[[p$model1]]$run2[[v]]
  b1 <- logs[[p$model2]]$run1[[v]]; b2 <- logs[[p$model2]]$run2[[v]]
  a <- c(a1, a2); b <- c(b1, b2)
  q <- function(x) quantile(x, c(0.025, 0.5, 0.975), names = FALSE)
  qa <- q(a); qb <- q(b)
  res[[length(res) + 1]] <- data.frame(p, parameter = v,
    median1 = qa[2], lower1 = qa[1], upper1 = qa[3], median2 = qb[2], lower2 = qb[1], upper2 = qb[3],
    ks = ks(a, b), ks_runs = (ks(a1, a2) + ks(b1, b2)) / 2,
    std_diff = (qb[2] - qa[2]) / ((sd(a) + sd(b)) / 2))
}
out <- do.call(rbind, res)
write.csv(out, file.path(out_dir, "parameter_pairs.csv"), row.names = FALSE)

print(aggregate(cbind(ks, ks_runs, abs_std_diff = abs(std_diff)) ~ contrast + parameter, out, function(x) round(median(x), 2)))
