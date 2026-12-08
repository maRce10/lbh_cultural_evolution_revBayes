# Convergence of the sRanges runs (scripts/sranges/run_sranges.sh) and comparison of their parameters with the
# fossilized birth-death models with sampled ancestors (SA) run in RevBayes on the same bounds datasets
# (output/revbayes/mcmc_runs/<lek>_<alignment>_<historical>_bounds_Uexp).
#
# Both models have the same data, substitution model, relaxed clock and priors; they differ in the tree prior. In SA
# the first and last year of a song type are two separate samples, in sRanges they are the two ends of one range.
#
# Parameters: speciation, extinction, diversification and turnover rates, sampling rate (psi), origin time, root
# age, mean clock rate and gamma shape of the site rates. The root age of the RevBayes runs is computed from their
# trees (500 per run), as it is not in their logs.
#
# Convergence of each sRanges dataset: effective sample size of each run, potential scale reduction factor and the
# Kolmogorov-Smirnov distance between the two runs. The first 10% of each run is discarded.
# Comparison: posterior medians and 95% intervals, the Kolmogorov-Smirnov distance between the sRanges and SA
# posteriors (both runs pooled), with the distance between runs as reference, and the difference between medians
# in posterior standard deviations (positive when sRanges is larger).
#
# Run from the project root, after the runs:
#   Rscript scripts/sranges/sranges_comparison.R <cores>

suppressMessages({ library(coda); library(ape) })
args <- commandArgs(TRUE)
cores <- if (length(args) > 0) as.integer(args[1]) else 8
sr_dir <- "./output/sranges"
rb_dir <- "./output/revbayes/mcmc_runs"
burnin <- 0.1
n_trees <- 500

params <- c("speciation_rate", "extinction_rate", "diversification", "turnover", "psi", "origin_time", "root_age",
            "clock_rate", "alpha")

read_sr <- function(id, seed) {
  d <- read.delim(file.path(sr_dir, sprintf("%s_SR.%d.log", id, seed)), comment.char = "#")
  d <- d[-seq_len(floor(nrow(d) * burnin)), ]
  data.frame(speciation_rate = d$birth, extinction_rate = d$death, diversification = d$birth - d$death,
             turnover = d$death / d$birth, psi = d$psi, origin_time = d$origin, root_age = d$tree.height,
             clock_rate = d$clockMean, alpha = d$alpha)
}

# root age of a RevBayes tree: distance from the root to a tip plus the age of that tip
root_ages <- function(model, run, ages) {
  d <- read.delim(file.path(rb_dir, model, paste0(model, "_", run, ".trees")))
  d <- d[unique(round(seq(1, nrow(d), length.out = n_trees))), ]
  vapply(d$fbd_tree, function(x) {
    tr <- read.tree(text = x)
    node.depth.edgelength(tr)[1] + ages[tr$tip.label[1]]
  }, 0, USE.NAMES = FALSE)
}

read_rb <- function(model, run, ages) {
  d <- read.delim(file.path(rb_dir, model, paste0(model, "_", run, ".log")))
  list(log = data.frame(speciation_rate = d$speciation_rate, extinction_rate = d$extinction_rate,
                        diversification = d$diversification, turnover = d$turnover, psi = d$psi,
                        origin_time = d$origin_time, clock_rate = d$branch_rates_mean, alpha = d$alpha_song),
       root_age = root_ages(model, run, ages))
}

ks <- function(a, b) suppressWarnings(unname(ks.test(a, b)$statistic))
q <- function(x) quantile(x, c(0.025, 0.5, 0.975), names = FALSE)

ids <- sub("_SR[.]xml$", "", list.files("./scripts/sranges/xml", "[.]xml$"))
res <- parallel::mclapply(ids, mc.cores = cores, mc.preschedule = FALSE, function(id) {
  parts <- strsplit(id, "_")[[1]]
  lek <- parts[1]; alignment <- parts[2]; historical <- parts[3]
  tax <- read.delim(file.path("./data/processed/taxa", paste0(lek, "_bounds_", historical, "_taxa.tsv")))
  ages <- setNames(tax$min_age, tax$taxon)
  s1 <- read_sr(id, 101); s2 <- read_sr(id, 102)
  model <- paste0(id, "_Uexp")
  r1 <- read_rb(model, "run1", ages); r2 <- read_rb(model, "run2", ages)
  conv <- do.call(rbind, lapply(params, function(v) {
    psrf <- tryCatch(gelman.diag(mcmc.list(mcmc(s1[[v]]), mcmc(s2[[v]])), autoburnin = FALSE)$psrf[1, 1],
                     error = function(e) NA)
    data.frame(dataset = id, lek, alignment, historical, parameter = v,
               ess_run1 = unname(effectiveSize(s1[[v]])), ess_run2 = unname(effectiveSize(s2[[v]])),
               psrf = psrf, ks_runs = ks(s1[[v]], s2[[v]]))
  }))
  cmp <- do.call(rbind, lapply(params, function(v) {
    a1 <- if (v == "root_age") r1$root_age else r1$log[[v]]
    a2 <- if (v == "root_age") r2$root_age else r2$log[[v]]
    a <- c(a1, a2); b <- c(s1[[v]], s2[[v]])
    qa <- q(a); qb <- q(b)
    data.frame(dataset = id, lek, alignment, historical, parameter = v,
               median_sa = qa[2], lower_sa = qa[1], upper_sa = qa[3],
               median_sr = qb[2], lower_sr = qb[1], upper_sr = qb[3],
               ks = ks(a, b), ks_runs_sa = ks(a1, a2), ks_runs_sr = ks(s1[[v]], s2[[v]]),
               std_diff = (qb[2] - qa[2]) / ((sd(a) + sd(b)) / 2))
  }))
  list(conv = conv, cmp = cmp)
})
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) stop(paste(res[bad], collapse = "\n"))
conv <- do.call(rbind, lapply(res, `[[`, "conv"))
cmp <- do.call(rbind, lapply(res, `[[`, "cmp"))
write.csv(conv, file.path(sr_dir, "sranges_convergence.csv"), row.names = FALSE)
write.csv(cmp, file.path(sr_dir, "sranges_vs_sa.csv"), row.names = FALSE)

conv$min_ess <- pmin(conv$ess_run1, conv$ess_run2)
by_dataset <- merge(aggregate(min_ess ~ dataset, conv, min), aggregate(psrf ~ dataset, conv, max))
cat("datasets with ESS < 200 or PSRF > 1.05 in any parameter:\n")
print(subset(by_dataset, min_ess < 200 | psrf > 1.05))
print(aggregate(cbind(ks, ks_runs_sa, ks_runs_sr, std_diff) ~ parameter, cmp, function(x) round(median(x), 2)))
