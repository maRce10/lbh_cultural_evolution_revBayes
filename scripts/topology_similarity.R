# Topological similarity between RevBayes models: do different alignments, historical records and datasets lead
# to the same tree topologies? Uses the two MCMC runs of each model in output/revbayes/mcmc_runs/ (relaxed clock).
#
# Pairs of models of the same lek that differ in one factor:
#   - alignment (optimal, agnostic, prank), same dataset and historical records: same taxa
#   - historical records (full vs recent), same alignment and dataset
#   - dataset (all vs bounds), same alignment and historical records
#   - no historical records (extant_none) vs each other dataset, same alignment
# When the two models have different taxa, all their trees are pruned to the taxa they share, once for the pair.
#
# For each pair:
#   - ASDSF between the clade frequencies of the two models (clades with a frequency of at least 0.1 in one of
#     them), the largest difference in clade frequency and the number of conflicting clades (frequency of at least
#     0.9 in one model and at most 0.1 in the other). Each run of one model is compared with each run of the other
#     (4 comparisons) and the results averaged
#   - the baseline: the ASDSF between the two runs of the same model, on the same pruned taxa, averaged over the
#     two models. Two models are as similar as two runs of the same model when the ratio is close to 1
#   - a scaled index for song type clades: 0 when the two models differ as much as two runs of the same model, 1
#     when they differ as much as two unrelated topologies with the same uncertainty. The unrelated topologies are
#     simulated by shuffling the song type names in the clades of the second model (n_perm shuffles)
#   - the retention of well-supported song type clades: of the clades with a frequency of at least 0.9 in one model
#     (both runs pooled), the proportion with a frequency of at least 0.5 in the other model (both directions
#     pooled), and the same between the two runs of each model as the baseline
# Tree space of the alignments: for each lek, dataset and historical records, 100 trees of each alignment (50 per
# run), Robinson-Foulds distances on song type clades and classical multidimensional scaling to 2 dimensions.
#
# Models that did not converge (output/revbayes/topology_convergence/topology_convergence.csv) are excluded.
#
# Run from the project root (a few minutes with 16 cores):
#   Rscript scripts/topology_similarity.R <cores>

suppressMessages({ library(ape); library(phangorn) })

args <- commandArgs(TRUE)
cores <- if (length(args) > 0) as.integer(args[1]) else 16
in_dir <- "./output/revbayes/mcmc_runs"
out_dir <- "./output/revbayes/topology_similarity"
dir.create(out_dir, showWarnings = FALSE)

min_freq <- 0.1     # clades included in the ASDSF
n_trees <- 1000     # trees per run used (evenly spaced)
n_space <- 50       # trees per run in the tree space
n_perm <- 20        # shuffles of song type names for the scaled index

# models and their factors
conv <- read.csv("./output/revbayes/topology_convergence/topology_convergence.csv")
excluded <- conv$model[conv$asdsf > 0.02 | conv$max_diff > 0.1]
mods <- conv[!conv$model %in% excluded, c("model", "lek", "alignment", "historical", "dataset")]

# pairs of models differing in one factor
pairs <- list()
for (i in seq_len(nrow(mods) - 1)) for (j in (i + 1):nrow(mods)) {
  a <- mods[i, ]; b <- mods[j, ]
  if (a$lek != b$lek) next
  same <- c(alignment = a$alignment == b$alignment, historical = a$historical == b$historical,
            dataset = a$dataset == b$dataset)
  none <- xor(a$dataset == "extant", b$dataset == "extant")
  contrast <- if (none && same["alignment"]) "none" else if (sum(!same) == 1 && !none) names(same)[!same] else next
  other <- if (a$dataset == "extant") b else a
  levels <- if (contrast == "none") paste0("none vs ", other$dataset, "_", other$historical) else
    paste(sort(c(a[[contrast]], b[[contrast]])), collapse = " vs ")
  pairs[[length(pairs) + 1]] <- data.frame(lek = a$lek, contrast = contrast, model1 = a$model, model2 = b$model,
                                           levels = levels)
}
pairs <- do.call(rbind, pairs)
cat(nrow(pairs), "pairs\n"); print(table(pairs$lek, pairs$contrast))

read_run <- function(model, run, n) {
  d <- read.delim(file.path(in_dir, model, paste0(model, "_", run, ".trees")))
  d <- d[unique(round(seq(1, nrow(d), length.out = n))), ]
  tr <- read.tree(text = d$fbd_tree)
  class(tr) <- "multiPhylo"
  tr
}

prune <- function(trees, keep) {
  drop <- setdiff(trees[[1]]$tip.label, keep)
  if (length(drop) == 0) return(trees)
  out <- lapply(trees, drop.tip, tip = drop)
  class(out) <- "multiPhylo"
  out
}

clade_freq <- function(trees, level = "taxon") {
  if (level == "song_type") {
    # a tree contains a song type clade if any of its nodes has exactly that set of song types
    key_labs <- sub("-[0-9]{4}$", "", trees[[1]]$tip.label)
    n_all <- length(unique(key_labs))
    trees <- .compressTipLabel(trees)
    key_labs <- sub("-[0-9]{4}$", "", attr(trees, "TipLabel"))
    per_tree <- lapply(trees, function(tr) {
      k <- unique(vapply(prop.part(tr), function(p) paste(sort(unique(key_labs[p])), collapse = " "), ""))
      n <- lengths(strsplit(k, " "))
      k[n > 1 & n < n_all]
    })
    tab <- table(unlist(per_tree))
    return(setNames(as.numeric(tab) / length(trees), names(tab)))
  }
  trees <- .compressTipLabel(trees)
  labs <- attr(trees, "TipLabel")
  pp <- prop.part(trees)
  keys <- vapply(pp, function(p) paste(sort(labs[p]), collapse = " "), "")
  f <- attr(pp, "number") / length(trees)
  keep <- lengths(pp) > 1 & lengths(pp) < length(labs)
  setNames(f[keep], keys[keep])
}

# frequencies of the same clades with the song type names shuffled (a one-to-one map, so keys stay unique)
shuffle_freq <- function(fr, map)
  setNames(fr, vapply(strsplit(names(fr), " "), function(x) paste(sort(map[x]), collapse = " "), ""))

# mean clade frequencies of two runs
pool_freq <- function(a, b) {
  k <- union(names(a), names(b))
  fa <- a[k]; fa[is.na(fa)] <- 0
  fb <- b[k]; fb[is.na(fb)] <- 0
  setNames((fa + fb) / 2, k)
}

# well-supported clades (>= 0.9) of a found at >= 0.5 in b: c(number, kept)
retained <- function(a, b) {
  hi <- names(a)[a >= 0.9]
  fb <- b[hi]; fb[is.na(fb)] <- 0
  c(length(hi), sum(fb >= 0.5))
}

compare_freq <- function(a, b) {
  k <- union(names(a), names(b))
  fa <- a[k]; fa[is.na(fa)] <- 0
  fb <- b[k]; fb[is.na(fb)] <- 0
  use <- pmax(fa, fb) >= min_freq
  d <- abs(fa - fb)
  c(asdsf = if (any(use)) mean(d[use] / sqrt(2)) else 0, max_diff = if (length(d)) max(d) else 0,
    conflicts = sum(pmax(fa, fb) >= 0.9 & pmin(fa, fb) <= 0.1))
}

res <- parallel::mclapply(seq_len(nrow(pairs)), mc.cores = cores, mc.preschedule = FALSE, function(k) {
  set.seed(k)
  p <- pairs[k, ]
  runs <- list()
  runs$m1r1 <- read_run(p$model1, "run1", n_trees); runs$m1r2 <- read_run(p$model1, "run2", n_trees)
  runs$m2r1 <- read_run(p$model2, "run1", n_trees); runs$m2r2 <- read_run(p$model2, "run2", n_trees)
  shared <- intersect(runs$m1r1[[1]]$tip.label, runs$m2r1[[1]]$tip.label)
  pruned <- lapply(runs, prune, keep = shared)
  cmp <- function(level) {
    f <- lapply(pruned, clade_freq, level = level)
    between <- rowMeans(sapply(list(c("m1r1", "m2r1"), c("m1r1", "m2r2"), c("m1r2", "m2r1"), c("m1r2", "m2r2")),
                               function(x) compare_freq(f[[x[1]]], f[[x[2]]])))
    within <- rowMeans(sapply(list(c("m1r1", "m1r2"), c("m2r1", "m2r2")), function(x) compare_freq(f[[x[1]]], f[[x[2]]])))
    c(between, runs = within)
  }
  tx <- cmp("taxon"); st <- cmp("song_type")
  # scaled index and retention of well-supported clades (song types)
  f <- lapply(pruned, clade_freq, level = "song_type")
  song_types <- unique(sub("-[0-9]{4}$", "", shared))
  asdsf_null <- mean(vapply(seq_len(n_perm), function(i) {
    map <- setNames(sample(song_types), song_types)
    mean(sapply(list(c("m1r1", "m2r1"), c("m1r1", "m2r2"), c("m1r2", "m2r1"), c("m1r2", "m2r2")),
                function(x) compare_freq(f[[x[1]]], shuffle_freq(f[[x[2]]], map))[["asdsf"]]))
  }, 0))
  f1 <- pool_freq(f$m1r1, f$m1r2); f2 <- pool_freq(f$m2r1, f$m2r2)
  ret <- retained(f1, f2) + retained(f2, f1)
  ret_runs <- retained(f$m1r1, f$m1r2) + retained(f$m1r2, f$m1r1) + retained(f$m2r1, f$m2r2) + retained(f$m2r2, f$m2r1)
  data.frame(p, taxa1 = Ntip(runs$m1r1[[1]]), taxa2 = Ntip(runs$m2r1[[1]]), shared_taxa = length(shared),
             shared_song_types = length(unique(sub("-[0-9]{4}$", "", shared))),
             asdsf = tx[["asdsf"]], max_diff = tx[["max_diff"]], conflicts = tx[["conflicts"]],
             asdsf_runs = tx[["runs.asdsf"]], max_diff_runs = tx[["runs.max_diff"]],
             asdsf_song_type = st[["asdsf"]], max_diff_song_type = st[["max_diff"]], conflicts_song_type = st[["conflicts"]],
             asdsf_runs_song_type = st[["runs.asdsf"]], asdsf_null_song_type = asdsf_null,
             supported_clades = ret[1], retained_clades = ret[2],
             supported_clades_runs = ret_runs[1], retained_clades_runs = ret_runs[2])
})
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) stop(paste(res[bad], collapse = "\n"))
out <- do.call(rbind, res)
out$ratio <- out$asdsf / out$asdsf_runs
out$ratio_song_type <- out$asdsf_song_type / out$asdsf_runs_song_type
out$scaled_song_type <- (out$asdsf_song_type - out$asdsf_runs_song_type) / (out$asdsf_null_song_type - out$asdsf_runs_song_type)
out$retention <- out$retained_clades / out$supported_clades
out$retention_runs <- out$retained_clades_runs / out$supported_clades_runs
write.csv(out, file.path(out_dir, "model_pairs.csv"), row.names = FALSE)

# tree space of the alignments of each lek, dataset and historical records (same taxa). The distance between two
# trees is the number of song type clades found in only one of them (a Robinson-Foulds distance on song type
# clades), as for the clade frequencies, because the order of the years of a song type is arbitrary
song_type_clades <- function(tr) {
  key_labs <- sub("-[0-9]{4}$", "", tr$tip.label)
  n_all <- length(unique(key_labs))
  k <- unique(vapply(prop.part(tr), function(p) paste(sort(unique(key_labs[p])), collapse = " "), ""))
  n <- lengths(strsplit(k, " "))
  k[n > 1 & n < n_all]
}
groups <- unique(mods[, c("lek", "dataset", "historical")])
space <- parallel::mclapply(seq_len(nrow(groups)), mc.cores = cores, mc.preschedule = FALSE, function(g) {
  m <- mods[mods$lek == groups$lek[g] & mods$dataset == groups$dataset[g] & mods$historical == groups$historical[g], ]
  cl <- list(); lab <- NULL
  for (i in seq_len(nrow(m))) for (r in c("run1", "run2")) {
    tr <- read_run(m$model[i], r, n_space)
    cl <- c(cl, lapply(tr, song_type_clades))
    lab <- rbind(lab, data.frame(model = m$model[i], alignment = m$alignment[i], run = r, sample = seq_along(tr)))
  }
  u <- unique(unlist(cl))
  b <- t(vapply(cl, function(x) u %in% x, logical(length(u))))
  d <- as.matrix(dist(b * 1, method = "manhattan"))
  xy <- if (sum(d) == 0) matrix(0, nrow(d), 2) else suppressWarnings(cmdscale(d, k = 2))
  if (ncol(xy) < 2) xy <- cbind(xy, 0)
  stopifnot(nrow(lab) == nrow(xy))
  data.frame(groups[g, ], lab, x = xy[, 1], y = xy[, 2], row.names = NULL)
})
write.csv(do.call(rbind, space), file.path(out_dir, "tree_space_alignments.csv"), row.names = FALSE)

cat("excluded:", excluded, "\n")
print(aggregate(cbind(asdsf, asdsf_runs, ratio, max_diff, conflicts) ~ contrast, out, median))
print(aggregate(cbind(asdsf_song_type, asdsf_runs_song_type, ratio_song_type, max_diff_song_type, conflicts_song_type) ~ contrast, out, median))
print(aggregate(cbind(scaled_song_type, supported_clades, retained_clades, supported_clades_runs, retained_clades_runs) ~ contrast, out,
                function(x) round(mean(x), 2)))
