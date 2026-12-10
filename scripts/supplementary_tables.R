# Supplementary tables S1-S3 for the manuscript (run from the project root)
#   S1: MCMC diagnostics of the 57 relaxed-clock models
#   S2: posterior predictive p-values and effect sizes
#   S3: repeatability of the manual tone/trill sections
suppressMessages({library(coda)})
out <- "manuscript/supplementary"
dir.create(out, showWarnings = FALSE)

## Table S1 --------------------------------------------------------------
d <- "output/revbayes/mcmc_runs"
models <- list.files(d); models <- models[grepl("_Uexp$", models)]
key <- c("Likelihood", "speciation_rate", "extinction_rate", "diversification", "turnover", "psi",
         "origin_time", "age_extant", "branch_rates_mean", "alpha_song")
nex <- function(m) {
  p <- strsplit(m, "_")[[1]]   # lek, alignment, historical, times, clock
  f <- sprintf("data/processed/nexus/%s_%s_%s_%s_alignment.nex", p[1], p[2], p[4], p[3])
  x <- readLines(f); dm <- grep("dimensions", x, ignore.case = TRUE, value = TRUE)[1]
  c(taxa = as.integer(sub(".*ntax=([0-9]+).*", "\\1", dm, ignore.case = TRUE)),
    sites = as.integer(sub(".*nchar=([0-9]+).*", "\\1", dm, ignore.case = TRUE)))
}
topo <- read.csv("output/revbayes/topology_convergence/topology_convergence.csv")
s1 <- do.call(rbind, lapply(models, function(m) {
  runs <- sort(list.files(file.path(d, m), pattern = "_run[0-9]\\.log$", full.names = TRUE))
  l <- lapply(runs, function(f) { x <- read.delim(f); x[-seq_len(floor(0.25 * nrow(x))), ] })  # 25% burn-in
  v <- intersect(key, names(l[[1]])); v <- v[sapply(v, function(x) sd(l[[1]][[x]]) > 0)]
  br <- grep("^branch_rates\\.[0-9]+\\.$", names(l[[1]]), value = TRUE)
  ml <- function(x) mcmc.list(lapply(l, function(z) mcmc(z[[x]])))
  psrf <- function(x) gelman.diag(ml(x), autoburnin = FALSE)$psrf[1, 1]
  ess <- function(x) min(sapply(l, function(z) effectiveSize(z[[x]])))
  pk <- sapply(v, psrf); ek <- sapply(v, ess); pb <- sapply(br, psrf)
  p <- strsplit(m, "_")[[1]]; tp <- topo[topo$model == m, ]
  data.frame(lek = p[1], alignment = c(agnostic = "MAFFT-agnostic", optimal = "MAFFT-optimal", prank = "PRANK-TN93")[p[2]],
             historical = p[3], times = p[4], t(nex(m)), runs = length(l),
             max_psrf = max(pk), min_ess = min(ek), lowest_ess_parameter = v[which.min(ek)],
             branch_rates = length(br), branch_rates_psrf_above_1.05 = sum(pb > 1.05), max_psrf_branch_rate = max(pb),
             asdsf = tp$asdsf_song_type, max_clade_difference = tp$max_diff_song_type, row.names = NULL)
}))
s1 <- s1[order(match(s1$lek, c("BR1", "TR1", "HC1", "CCE", "SUR")), s1$alignment, match(s1$historical, c("full", "recent", "none")), s1$times), ]
write.csv(s1, file.path(out, "TableS1_mcmc_diagnostics.csv"), row.names = FALSE)

## Table S2 --------------------------------------------------------------
pps <- read.delim("output/revbayes/pps/pps_results.tsv")
pps <- pps[grepl("Excluding Ambiguous", pps$statistic), ]
pps$statistic <- sub(" Excluding Ambiguous", "", pps$statistic)
pps$alignment <- c(agnostic = "MAFFT-agnostic", optimal = "MAFFT-optimal", prank = "PRANK-TN93")[pps$alignment]
names(pps)[names(pps) == "times"] <- "occurrences"
s2 <- pps[, c("lek", "alignment", "historical", "occurrences", "statistic", "lower_1tailed", "upper_1tailed", "two_tailed", "effect_size")]
s2$two_tailed <- pmin(s2$two_tailed, 1)
s2 <- s2[order(match(s2$lek, c("BR1", "TR1", "HC1", "CCE", "SUR")), s2$alignment, s2$historical, s2$occurrences, s2$statistic), ]
write.csv(s2, file.path(out, "TableS2_posterior_predictive.csv"), row.names = FALSE)

## Table S3 --------------------------------------------------------------
# written by scripts/song_segment_coding.qmd
rep <- read.csv("output/song_coding/repeatability_by_years.csv")
agr <- read.csv("output/song_coding/agreement_2019_coding.csv")
s3 <- rbind(
  data.frame(comparison = paste("Same song type, recordings", c("in consecutive years", "2-5 years apart", "more than 5 years apart", "any years apart")),
             song_types = rep$song_types, pairs = rep$pairs, agreement = rep$agreement, kappa = rep$kappa),
  data.frame(comparison = c("Present vs previous coding, same song type", "Present vs previous coding, different song types of the same lek",
                            "Previous coding, same song type"),
             song_types = agr$song_types[c(1, 2, 4)], pairs = agr$pairs[c(1, 2, 4)], agreement = agr$agreement[c(1, 2, 4)], kappa = agr$kappa[c(1, 2, 4)]))
write.csv(s3, file.path(out, "TableS3_repeatability.csv"), row.names = FALSE)
