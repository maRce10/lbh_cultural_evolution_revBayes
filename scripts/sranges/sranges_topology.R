# Topological similarity between the sRanges runs (BEAST2) and the SA models (RevBayes) on the same 24 bounds
# datasets, with the measures of scripts/topology_similarity.R on song type clades:
#   - ASDSF between the clade frequencies of the two models (each run against each run, averaged) and between the
#     two runs of each model (baseline)
#   - the scaled index: 0 when sRanges and SA differ as much as two runs of the same model, 1 when they differ as
#     much as two unrelated topologies with the same uncertainty (song type names shuffled in the sRanges clades)
#   - the retention of well-supported clades: of the clades with a frequency of at least 0.9 in one model (both
#     runs pooled), the proportion found at a frequency of at least 0.5 in the other (both directions pooled)
# Both models have the same taxa. The first 10% of each sRanges run is discarded (RevBayes runs have a separate
# burn-in); 1000 evenly spaced trees per run.
#
# Run from the project root:
#   Rscript scripts/sranges/sranges_topology.R <cores>

suppressMessages(library(ape))
args <- commandArgs(TRUE)
cores <- if (length(args) > 0) as.integer(args[1]) else 8
sr_dir <- "./output/sranges"
rb_dir <- "./output/revbayes/mcmc_runs"
burnin <- 0.1
n_trees <- 1000
min_freq <- 0.1
n_perm <- 20

as_multi <- function(x) { class(x) <- "multiPhylo"; x }

read_sr <- function(id, seed) {
  x <- read.nexus(file.path(sr_dir, sprintf("%s_SR.%d.trees", id, seed)))
  x <- x[-seq_len(floor(length(x) * burnin))]
  x <- x[unique(round(seq(1, length(x), length.out = n_trees)))]
  as_multi(lapply(seq_along(x), function(i) collapse.singles(x[[i]])))
}

read_rb <- function(model, run) {
  d <- read.delim(file.path(rb_dir, model, paste0(model, "_", run, ".trees")))
  d <- d[unique(round(seq(1, nrow(d), length.out = n_trees))), ]
  as_multi(lapply(d$fbd_tree, function(x) collapse.singles(read.tree(text = x))))
}

# frequency of each song type clade (a node with exactly that set of song types, without single song types or
# all of them)
clade_freq <- function(trees) {
  per_tree <- lapply(trees, function(tr) {
    labs <- sub("-[0-9]{4}$", "", tr$tip.label)
    n_all <- length(unique(labs))
    k <- unique(vapply(prop.part(tr), function(p) paste(sort(unique(labs[p])), collapse = " "), ""))
    n <- lengths(strsplit(k, " "))
    k[n > 1 & n < n_all]
  })
  tab <- table(unlist(per_tree))
  setNames(as.numeric(tab) / length(trees), names(tab))
}

shuffle_freq <- function(fr, map)
  setNames(fr, vapply(strsplit(names(fr), " "), function(x) paste(sort(map[x]), collapse = " "), ""))

pool_freq <- function(a, b) {
  k <- union(names(a), names(b))
  fa <- a[k]; fa[is.na(fa)] <- 0
  fb <- b[k]; fb[is.na(fb)] <- 0
  setNames((fa + fb) / 2, k)
}

retained <- function(a, b) {
  hi <- names(a)[a >= 0.9]
  fb <- b[hi]; fb[is.na(fb)] <- 0
  c(length(hi), sum(fb >= 0.5))
}

asdsf <- function(a, b) {
  k <- union(names(a), names(b))
  fa <- a[k]; fa[is.na(fa)] <- 0
  fb <- b[k]; fb[is.na(fb)] <- 0
  use <- pmax(fa, fb) >= min_freq
  if (any(use)) mean(abs(fa - fb)[use] / sqrt(2)) else 0
}

ids <- sub("_SR[.]xml$", "", list.files("./scripts/sranges/xml", "[.]xml$"))
res <- parallel::mclapply(seq_along(ids), mc.cores = cores, mc.preschedule = FALSE, function(k) {
  set.seed(k)
  id <- ids[k]
  parts <- strsplit(id, "_")[[1]]
  model <- paste0(id, "_Uexp")
  tr <- list(sa1 = read_rb(model, "run1"), sa2 = read_rb(model, "run2"), sr1 = read_sr(id, 101), sr2 = read_sr(id, 102))
  if (!setequal(tr$sa1[[1]]$tip.label, tr$sr1[[1]]$tip.label)) stop("different taxa in ", id)
  f <- lapply(tr, clade_freq)
  combos <- list(c("sa1", "sr1"), c("sa1", "sr2"), c("sa2", "sr1"), c("sa2", "sr2"))
  between <- mean(sapply(combos, function(x) asdsf(f[[x[1]]], f[[x[2]]])))
  runs_sa <- asdsf(f$sa1, f$sa2); runs_sr <- asdsf(f$sr1, f$sr2)
  song_types <- unique(sub("-[0-9]{4}$", "", tr$sa1[[1]]$tip.label))
  null <- mean(vapply(seq_len(n_perm), function(i) {
    map <- setNames(sample(song_types), song_types)
    mean(sapply(combos, function(x) asdsf(f[[x[1]]], shuffle_freq(f[[x[2]]], map))))
  }, 0))
  fa <- pool_freq(f$sa1, f$sa2); fb <- pool_freq(f$sr1, f$sr2)
  ret <- retained(fa, fb) + retained(fb, fa)
  ret_runs <- retained(f$sa1, f$sa2) + retained(f$sa2, f$sa1) + retained(f$sr1, f$sr2) + retained(f$sr2, f$sr1)
  clades <- union(names(fa), names(fb))
  sup <- data.frame(dataset = id, clade = clades, sa = unname(ifelse(is.na(fa[clades]), 0, fa[clades])),
                    sr = unname(ifelse(is.na(fb[clades]), 0, fb[clades])))
  list(sum = data.frame(dataset = id, lek = parts[1], alignment = parts[2], historical = parts[3],
                        taxa = Ntip(tr$sa1[[1]]), song_types = length(song_types),
                        asdsf = between, asdsf_runs_sa = runs_sa, asdsf_runs_sr = runs_sr, asdsf_null = null,
                        supported_clades = ret[1], retained_clades = ret[2],
                        supported_clades_runs = ret_runs[1], retained_clades_runs = ret_runs[2]),
       support = sup[pmax(sup$sa, sup$sr) >= min_freq, ])
})
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) stop(paste(res[bad], collapse = "\n"))
out <- do.call(rbind, lapply(res, `[[`, "sum"))
out$asdsf_runs <- (out$asdsf_runs_sa + out$asdsf_runs_sr) / 2
out$scaled <- (out$asdsf - out$asdsf_runs) / (out$asdsf_null - out$asdsf_runs)
out$retention <- out$retained_clades / out$supported_clades
out$retention_runs <- out$retained_clades_runs / out$supported_clades_runs
write.csv(out, file.path(sr_dir, "sranges_topology.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "support")), file.path(sr_dir, "sranges_clade_support.csv"), row.names = FALSE)

print(out[, c("dataset", "asdsf", "asdsf_runs", "asdsf_null", "scaled", "supported_clades", "retained_clades")], digits = 2)
cat("median scaled index:", round(median(out$scaled), 2), "\n")
cat("retention:", sum(out$retained_clades), "/", sum(out$supported_clades), " runs:",
    sum(out$retained_clades_runs), "/", sum(out$supported_clades_runs), "\n")
