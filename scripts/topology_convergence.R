# Convergence of tree topologies between the two independent MCMC runs of each RevBayes model
# (output/revbayes/mcmc_runs/<model>/<model>_run1.trees and _run2.trees, relaxed clock).
#
# For each model:
#   - clade (split) frequencies in each run, for clades of taxa (song type x year) and of song types (a song type
#     is counted in a clade when any of its years is there, as in the RevBayes and BEAST2 comparison)
#   - ASDSF: average standard deviation of clade frequencies between runs, for clades with a frequency of at least
#     0.1 in one of the runs (as in MrBayes), and the largest difference in clade frequency
#   - the same between the first and second half of each run (stationarity within runs)
#   - topological ESS of each run: effective sample size of the Robinson-Foulds distance to a focal tree, median
#     over 20 focal trees taken from the run (pseudo-ESS, Lanfear et al. 2016, Genome Biol Evol 8: 2319-2332)
#   - ASDSF between runs using the first k samples of each run, to show whether it stabilizes
#   - tree space (as in archive/source/custom_treespace.R): 100 trees evenly spaced along each run, rooted
#     Robinson-Foulds distances among the 200 trees, classical MDS to 2 dimensions, and the overlap of the two
#     runs in that space (mean kernel density overlap, PhenotypeSpace::space_similarity), compared with the
#     overlap expected if both runs sampled the same distribution (mean over 20 random shuffles of the run labels)
#
# The .trees files already exclude the burn-in (100,000 generations): 300,000 generations sampled every 100.
#
# Run from the project root (about 2 min with 16 cores):
#   Rscript scripts/topology_convergence.R <cores>

suppressMessages({ library(ape); library(phangorn); library(coda); library(PhenotypeSpace) })

args <- commandArgs(TRUE)
cores <- if (length(args) > 0) as.integer(args[1]) else 16
in_dir <- "./output/revbayes/mcmc_runs"
out_dir <- "./output/revbayes/topology_convergence"
dir.create(out_dir, showWarnings = FALSE)

min_freq <- 0.1        # clades included in the ASDSF
n_focal <- 20          # focal trees for the topological ESS
cum_steps <- 10        # points of the cumulative ASDSF
n_space <- 100         # trees per run in the tree space
n_perm <- 20           # label shuffles for the expected tree space overlap

read_run <- function(model, run) {
  d <- read.delim(file.path(in_dir, model, paste0(model, "_", run, ".trees")))
  tr <- read.tree(text = d$fbd_tree)
  class(tr) <- "multiPhylo"
  tr
}

# clade frequencies of a set of trees, as named vectors (clades as sorted labels, without single labels or all of them)
clade_freq <- function(trees, level = c("taxon", "song_type")) {
  level <- match.arg(level)
  labs <- trees[[1]]$tip.label
  trees <- .compressTipLabel(trees)
  pp <- prop.part(trees)
  key_labs <- if (level == "taxon") labs else sub("-[0-9]{4}$", "", labs)
  n_all <- length(unique(key_labs))
  if (level == "taxon") {
    keys <- vapply(pp, function(p) paste(sort(key_labs[p]), collapse = " "), "")
    f <- attr(pp, "number") / length(trees)
    size <- lengths(pp)
    keep <- size > 1 & size < n_all
    return(setNames(f[keep], keys[keep]))
  }
  # song types: a tree contains a song type clade if any of its nodes has exactly that set of song types
  per_tree <- lapply(trees, function(tr) {
    parts <- prop.part(tr)
    k <- unique(vapply(parts, function(p) paste(sort(unique(key_labs[p])), collapse = " "), ""))
    k[lengths(strsplit(k, " ")) > 1 & lengths(strsplit(k, " ")) < n_all]
  })
  tab <- table(unlist(per_tree))
  setNames(as.numeric(tab) / length(trees), names(tab))
}

compare_freq <- function(a, b) {
  k <- union(names(a), names(b))
  fa <- a[k]; fa[is.na(fa)] <- 0
  fb <- b[k]; fb[is.na(fb)] <- 0
  use <- pmax(fa, fb) >= min_freq
  d <- abs(fa - fb)
  c(asdsf = if (any(use)) mean(d[use] / sqrt(2)) else 0,      # sd of two values = |a - b| / sqrt(2)
    max_diff = max(d), n_clades = sum(use))
}

topo_ess <- function(trees) {
  set.seed(1)
  focal <- sample(length(trees), n_focal)
  ess <- vapply(focal, function(i) {
    dist <- RF.dist(trees, trees[[i]], rooted = TRUE)
    if (sd(dist) == 0) return(length(trees))
    as.numeric(effectiveSize(dist))
  }, 1)
  median(ess)
}

# tree space of the two runs: MDS of rooted RF distances among n_space trees evenly spaced along each run
tree_space <- function(r1, r2, model) {
  idx <- function(tr) unique(round(seq(1, length(tr), length.out = n_space)))
  i1 <- idx(r1); i2 <- idx(r2)
  trees <- c(r1[i1], r2[i2])
  d <- as.matrix(RF.dist(.compressTipLabel(trees), rooted = TRUE))
  xy <- if (sum(d) == 0) matrix(0, nrow(d), 2) else cmdscale(d, k = 2)
  if (ncol(xy) < 2) xy <- cbind(xy, 0)
  pts <- data.frame(model = model, run = rep(c("run1", "run2"), c(length(i1), length(i2))),
                    sample = c(i1, i2), x = xy[, 1], y = xy[, 2])
  overlap <- function(run) if (sum(d) == 0) 1 else
    space_similarity(run ~ x + y, data = data.frame(run, x = pts$x, y = pts$y), method = "mean.density.overlap", pb = FALSE)$overlap
  set.seed(1)
  list(points = pts, overlap = overlap(pts$run), overlap_null = mean(replicate(n_perm, overlap(sample(pts$run)))))
}

models <- list.files(in_dir)
models <- models[file.exists(file.path(in_dir, models, paste0(models, "_run2.trees")))]

res <- parallel::mclapply(models, mc.cores = cores, mc.preschedule = FALSE, function(m) {
  r1 <- read_run(m, "run1"); r2 <- read_run(m, "run2")
  n <- min(length(r1), length(r2))
  half <- function(tr, h) tr[if (h == 1) seq_len(floor(length(tr) / 2)) else (floor(length(tr) / 2) + 1):length(tr)]

  between <- lapply(c(taxon = "taxon", song_type = "song_type"), function(l) compare_freq(clade_freq(r1, l), clade_freq(r2, l)))
  within <- sapply(list(run1 = r1, run2 = r2), function(tr)
    compare_freq(clade_freq(half(tr, 1), "taxon"), clade_freq(half(tr, 2), "taxon"))["asdsf"])

  k <- unique(round(seq(n / cum_steps, n, length.out = cum_steps)))
  cum <- data.frame(model = m, samples = k, asdsf = vapply(k, function(i)
    compare_freq(clade_freq(r1[seq_len(i)], "taxon"), clade_freq(r2[seq_len(i)], "taxon"))["asdsf"], 1))

  space <- tree_space(r1, r2, m)

  list(summary = data.frame(model = m, taxa = Ntip(r1[[1]]), trees_run1 = length(r1), trees_run2 = length(r2),
                            asdsf = between$taxon[["asdsf"]], max_diff = between$taxon[["max_diff"]],
                            clades = between$taxon[["n_clades"]],
                            asdsf_song_type = between$song_type[["asdsf"]], max_diff_song_type = between$song_type[["max_diff"]],
                            asdsf_halves_run1 = within[[1]], asdsf_halves_run2 = within[[2]],
                            ess_run1 = topo_ess(r1), ess_run2 = topo_ess(r2), space_overlap = space$overlap, space_overlap_null = space$overlap_null),
       cumulative = cum, space = space$points)
})

bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) stop("failed models: ", paste(models[bad], collapse = ", "), "\n", paste(res[bad], collapse = "\n"))

summ <- do.call(rbind, lapply(res, `[[`, "summary"))
p <- regmatches(summ$model, regexec("^([A-Z0-9]+)_([a-z]+)_([a-z]+)_([a-z]+)_([A-Za-z]+)$", summ$model))
summ <- data.frame(model = summ$model, lek = sapply(p, `[`, 2), alignment = sapply(p, `[`, 3),
                   historical = sapply(p, `[`, 4), dataset = sapply(p, `[`, 5), clock = sapply(p, `[`, 6), summ[, -1])
write.csv(summ, file.path(out_dir, "topology_convergence.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "cumulative")), file.path(out_dir, "cumulative_asdsf.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "space")), file.path(out_dir, "tree_space.csv"), row.names = FALSE)

cat(nrow(summ), "models\n")
print(summary(summ[, c("asdsf", "max_diff", "asdsf_song_type", "ess_run1", "ess_run2", "space_overlap", "space_overlap_null")]))
