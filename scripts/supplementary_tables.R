# Supplementary tables S1-S5 for the manuscript (run from the project root)
#   S1: MCMC diagnostics of the 57 relaxed-clock models
#   S2: posterior predictive p-values and effect sizes
#   S3: repeatability of the manual tone/trill sections
#   S4: effects of data treatments and alignment on diversification parameters
#   S5: placement of the intermediate records of song types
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
  l <- lapply(runs, read.delim)   # samples start after the burn-in of 100,000 iterations
  two <- l[1:2]
  v <- intersect(key, names(l[[1]])); v <- v[sapply(v, function(x) sd(l[[1]][[x]]) > 0)]
  br <- grep("^branch_rates\\.[0-9]+\\.$", names(l[[1]]), value = TRUE)
  psrf <- function(x) gelman.diag(mcmc.list(lapply(two, function(z) mcmc(z[[x]]))), autoburnin = FALSE)$psrf[1, 1]
  pk <- sapply(v, psrf); pb <- sapply(br, psrf)
  # all parameters except the branch rates, as in Figures_and_tables.Rmd
  all <- grep("Iteration|branch_rates", names(l[[1]]), value = TRUE, invert = TRUE)
  all <- all[sapply(all, function(x) sd(l[[1]][[x]]) > 0)]
  mh <- mcmc.list(lapply(two, function(z) mcmc(z[all])))
  ek <- effectiveSize(mh)         # effective sample size of the pooled runs
  mp <- gelman.diag(mh, autoburnin = FALSE, transform = TRUE)$mpsrf
  p <- strsplit(m, "_")[[1]]; tp <- topo[topo$model == m, ]
  data.frame(lek = p[1], alignment = c(agnostic = "MAFFT-agnostic", optimal = "MAFFT-optimal", prank = "PRANK-TN93")[p[2]],
             historical = p[3], times = p[4], t(nex(m)), runs = length(l),
             max_psrf = max(pk), mpsrf = mp, min_ess = min(ek), lowest_ess_parameter = names(ek)[which.min(ek)],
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

## Tables S4 and S5 -------------------------------------------------------
# posterior samples of all runs, without the first 25% of each run
post <- lapply(setNames(models, models), function(m) do.call(rbind, lapply(
  sort(list.files(file.path(d, m), pattern = "_run[0-9]\\.log$", full.names = TRUE)),
  function(f) { x <- read.delim(f); x[-seq_len(floor(0.25 * nrow(x))), ] })))
pars <- c("speciation_rate", "extinction_rate", "diversification", "turnover", "origin_time", "age_extant")
info <- as.data.frame(do.call(rbind, strsplit(models, "_")))[, 1:4]
names(info) <- c("lek", "alignment", "historical", "times"); rownames(info) <- models
contrast <- function(a, b, type) do.call(rbind, lapply(pars, function(q) {
  x <- post[[a]][[q]]; y <- post[[b]][[q]]
  f <- if (q %in% pars[1:2]) log else identity   # rates are log-transformed
  data.frame(comparison = type, lek = info[a, "lek"],
             alignment = if (type == "alignment") "" else info[a, "alignment"],
             historical = if (grepl("record", type)) "" else info[a, "historical"],
             times = if (type == "bounds vs all") "" else if (info[b, "historical"] == "none" && type == "alignment") "" else info[a, "times"],
             treatment_a = switch(sub(" .*", "", type), historical = info[a, "historical"], bounds = "bounds", alignment = info[a, "alignment"]),
             treatment_b = switch(sub(" .*", "", type), historical = info[b, "historical"], bounds = "all", alignment = info[b, "alignment"]),
             parameter = q, median_a = median(x), median_b = median(y),
             d = (median(f(x)) - median(f(y))) / sqrt((var(f(x)) + var(f(y))) / 2),
             p_a_larger = mean(sample(x, 2000, TRUE) > sample(y, 2000, TRUE)))
}))
set.seed(1101)
s4 <- list()
for (a in models) for (b in models) if (a != b && info[a, "lek"] == info[b, "lek"]) {
  x <- info[a, ]; y <- info[b, ]
  h <- paste(x$historical, y$historical)
  type <- if (x$alignment == y$alignment && x$times == y$times && h == "full recent") "historical record"
    else if (x$alignment == y$alignment && h %in% c("recent none", "full none")) "historical record"
    else if (x$alignment == y$alignment && x$historical == y$historical && x$times == "bounds" && y$times == "all") "bounds vs all"
    else if (x$historical == y$historical && x$times == y$times &&
             paste(x$alignment, y$alignment) %in% c("prank optimal", "prank agnostic", "optimal agnostic")) "alignment"
  if (!is.null(type)) s4[[length(s4) + 1]] <- contrast(a, b, type)
}
s4 <- do.call(rbind, s4)
s4 <- s4[order(match(s4$comparison, c("historical record", "bounds vs all", "alignment"))), ]
write.csv(s4, file.path(out, "TableS4_parameter_contrasts.csv"), row.names = FALSE)
print(table(s4$comparison) / length(pars))

s5 <- do.call(rbind, lapply(models[info$times == "all"], function(a) {
  b <- sub("_all_", "_bounds_", a)
  added <- nex(a)[["taxa"]] - nex(b)[["taxa"]]
  anc <- median(post[[a]]$num_samp_anc) - median(post[[b]]$num_samp_anc)
  data.frame(lek = info[a, "lek"], alignment = c(agnostic = "MAFFT-agnostic", optimal = "MAFFT-optimal", prank = "PRANK-TN93")[[info[a, "alignment"]]],
             historical = info[a, "historical"], added = added, ancestors = anc, percent = round(100 * anc / added))
}))
s5 <- s5[order(match(s5$lek, c("BR1", "TR1", "HC1", "CCE", "SUR")), s5$historical, s5$alignment), ]
write.csv(s5, file.path(out, "TableS5_intermediate_records.csv"), row.names = FALSE)
