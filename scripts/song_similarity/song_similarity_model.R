# Song similarity between song types of the same study site: are songs of the same lek more similar, and does
# dissimilarity grow with the time between song types? Rerun of the model of the first version of the study
# (archive/source/regression_models.qmd) on the new 5 ms sequences (scripts/song_segment_coding.qmd,
# data/processed/song_sequences_by_song_type_all_leks.csv).
#
# Distance: optimal matching (weighted edit distance) with the costs intended in the first version: substitution 1
# within tones (d, p, u) or within trills (f, s, m), 2 between them, insertion or deletion 3, divided by the length
# of the longer sequence times the indel cost, which is what TraMineR's seqdist(method = "OM", norm = "maxlength")
# returned in the first version.
#
# The first version passed the substitution matrix with rows in the order d, p, u, s, m, f, but TraMineR applies it
# in the order of the alphabet (d, f, m, p, s, u), so the costs actually used were scrambled (e.g. d-f and p-s,
# tone-trill substitutions, cost 1). The function below reproduces those distances exactly when given the matrix in
# alphabet order (checked before use), and then uses the intended costs.
#
# Two models: "new" (5 ms sequences) and "old_corrected" (20-segment coding of the first version with the intended
# costs), to separate the effect of the new coding from that of the costs.
#
# Model, as in the first version: distance ~ same_lek * year.diff + (1 | mm(song1, song2)), Gaussian, brms, pairs
# of song types from the same study site; year.diff is the shortest time between the years in which the two song
# types were recorded.
#
# Run from the project root:
#   Rscript scripts/song_similarity/song_similarity_model.R new
#   Rscript scripts/song_similarity/song_similarity_model.R old_corrected
# Writes output/song_similarity/pairs_<data>.csv, song_similarity_model_<data>.rds and om_check.csv

suppressMessages(library(brms))
out_dir <- "./output/song_similarity"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

which_data <- commandArgs(TRUE)[1]
stopifnot(which_data %in% c("new", "old_corrected"))

# intended substitution costs
states <- c("d", "p", "u", "s", "m", "f")
sm <- matrix(2, 6, 6, dimnames = list(states, states)); diag(sm) <- 0
sm[c("d", "p", "u"), c("d", "p", "u")] <- 1; sm[c("s", "m", "f"), c("s", "m", "f")] <- 1; diag(sm) <- 0
# costs used in the first version: the same matrix read in alphabet order
sm_v1 <- sm; dimnames(sm_v1) <- list(sort(states), sort(states))
indel <- 3

om <- function(x, y, S = sm) {
  x <- strsplit(x, "")[[1]]; y <- strsplit(y, "")[[1]]
  n <- length(x); m <- length(y)
  d <- matrix(0, n + 1, m + 1)
  d[, 1] <- (0:n) * indel; d[1, ] <- (0:m) * indel
  for (i in seq_len(n)) for (j in seq_len(m))
    d[i + 1, j + 1] <- min(d[i, j + 1] + indel, d[i + 1, j] + indel, d[i, j] + S[x[i], y[j]])
  d[n + 1, m + 1] / (max(n, m) * indel)
}

pair_distances <- function(seqs, ids) {
  p <- t(combn(seq_along(seqs), 2))
  data.frame(song1 = ids[p[, 1]], song2 = ids[p[, 2]],
             distance = unlist(parallel::mclapply(seq_len(nrow(p)), function(k) om(seqs[p[k, 1]], seqs[p[k, 2]]), mc.cores = 16)))
}

# check against the first version (TraMineR, 20-segment coding, costs in alphabet order)
old_fit <- readRDS("./archive/data/processed/song_similarity_model.rds")
old_dat <- read.csv("./data/raw/segments_by_song_type.csv")
old_seq <- apply(old_dat[, grep("^X", names(old_dat))], 1, paste, collapse = "")
set.seed(1)
chk <- old_fit$data[sample(nrow(old_fit$data), 300), c("song1", "song2", "distance")]
chk$ours <- mapply(function(a, b) om(old_seq[old_dat$song.type == a], old_seq[old_dat$song.type == b], sm_v1), chk$song1, chk$song2)
write.csv(chk, file.path(out_dir, "om_check.csv"), row.names = FALSE)
cat("largest difference with TraMineR distances:", max(abs(chk$distance - chk$ours)), "\n")
stopifnot(max(abs(chk$distance - chk$ours)) < 1e-8)

dat <- if (which_data == "new") read.csv("./data/processed/song_sequences_by_song_type_all_leks.csv") else
  data.frame(lek = old_dat$lek, song.type = old_dat$song.type, sequence = old_seq)
years <- read.csv("./data/raw/year_range_by_song_type.csv", stringsAsFactors = FALSE)
lek_site <- c(BR1 = "BR", BR2 = "BR", CCE = "LS", CCL = "LS", LOC = "LS", SAT = "LS", SJA = "LS", STR = "LS",
              SUR = "LS", TR1 = "TR", TR2 = "TR", HC1 = "HC", HC2 = "HC")
dat <- dat[dat$lek %in% names(lek_site) & dat$song.type %in% years$song.type, ]

pairs <- pair_distances(dat$sequence, dat$song.type)
pairs$lek1 <- dat$lek[match(pairs$song1, dat$song.type)]
pairs$lek2 <- dat$lek[match(pairs$song2, dat$song.type)]
pairs <- pairs[lek_site[pairs$lek1] == lek_site[pairs$lek2], ]
yr <- split(years$year, years$song.type)
pairs$year.diff <- mapply(function(a, b) min(abs(outer(yr[[a]], yr[[b]], "-"))), pairs$song1, pairs$song2)
pairs$min.year.1 <- sapply(yr[pairs$song1], min); pairs$min.year.2 <- sapply(yr[pairs$song2], min)
pairs$same_lek <- pairs$lek1 == pairs$lek2
write.csv(pairs, file.path(out_dir, paste0("pairs_", which_data, ".csv")), row.names = FALSE)
cat(nrow(pairs), "pairs of", length(unique(c(pairs$song1, pairs$song2))), "song types\n")

fit <- brm(distance ~ same_lek * year.diff + (1 | mm(song1, song2)), data = pairs, family = gaussian(),
           chains = 3, cores = 3, iter = 5000, control = list(adapt_delta = 0.99, max_treedepth = 15),
           seed = 1, file = file.path(out_dir, paste0("song_similarity_model_", which_data, ".rds")), file_refit = "on_change")
print(summary(fit))
