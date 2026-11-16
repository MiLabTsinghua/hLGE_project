#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(URD); library(parallel)})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("Usage: 02_random_walks.R <pseudotime.rds> <terminal_tip_cells.csv> <output_dir> [workers]")
input <- normalizePath(args[[1]], mustWork = TRUE)
tip_file <- normalizePath(args[[2]], mustWork = TRUE)
out <- args[[3]]
workers <- if (length(args) >= 4L) as.integer(args[[4]]) else 4L
if (workers < 1L || workers > 4L) stop("workers must be between 1 and 4")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

urd <- readRDS(input)
tips <- read.csv(tip_file, stringsAsFactors = FALSE)
mapping <- c("D1 MSN" = "1", "D2 MSN" = "2", "D1D2 Hybrid" = "3")
expected <- c(1235L, 986L, 303L)
observed <- as.integer(table(factor(tips$tip, levels = names(mapping))))
if (!identical(observed, expected) || anyDuplicated(tips$cell)) stop("Terminal tip cell list failed validation")
idx <- match(tips$cell, rownames(urd@group.ids))
if (anyNA(idx)) stop("Some tip cells are absent from the URD object")
urd@group.ids$tip.clusters <- NA_character_
urd@group.ids[idx, "tip.clusters"] <- unname(mapping[tips$tip])
root <- rownames(urd@group.ids)[urd@group.ids$stage == "GW10_IPC"]
if (length(root) != 2849L) stop("Expected 2,849 GW10_IPC root cells")

logistic <- list(x0 = 0.0002103898, k = -7274.748)
transition <- pseudotimeWeightTransitionMatrix(urd, "pseudotime", logistic.params = logistic)
simulate_walk <- get("simulateRandomWalk", asNamespace("URD"))
walks_per_tip <- c("1" = 26667L, "2" = 26667L, "3" = 26666L)
chunks_per_tip <- 8L
chunk_sizes <- lapply(walks_per_tip, function(n) {
  sizes <- rep(n %/% chunks_per_tip, chunks_per_tip)
  if (n %% chunks_per_tip) sizes[seq_len(n %% chunks_per_tip)] <- sizes[seq_len(n %% chunks_per_tip)] + 1L
  sizes
})
tasks <- expand.grid(tip = names(walks_per_tip), chunk = seq_len(chunks_per_tip), stringsAsFactors = FALSE)
tasks$n <- mapply(function(tip, chunk) chunk_sizes[[tip]][chunk], tasks$tip, tasks$chunk)
chunk_dir <- file.path(out, "walk_chunks")
dir.create(chunk_dir, showWarnings = FALSE)
chunk_file <- function(tip, chunk) file.path(chunk_dir, sprintf("tip_%s_chunk_%02d.rds", tip, chunk))

pending <- which(!mapply(function(tip, chunk) file.exists(chunk_file(tip, chunk)), tasks$tip, tasks$chunk))
if (length(pending)) {
  results <- parallel::mclapply(pending, function(i) {
    tip <- tasks$tip[i]; chunk <- tasks$chunk[i]
    tip_cells <- rownames(urd@group.ids)[!is.na(urd@group.ids$tip.clusters) & urd@group.ids$tip.clusters == tip]
    set.seed(20261021L + as.integer(tip) * 100L + chunk)
    walks <- simulate_walk(start.cells = tip_cells, transition.matrix = transition, end.cells = root,
                           n = tasks$n[i], end.visits = 1, max.steps = 5000, verbose.freq = 250L)
    if (length(walks) != tasks$n[i]) stop("Walk count mismatch")
    saveRDS(walks, chunk_file(tip, chunk))
    i
  }, mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
  if (any(vapply(results, inherits, logical(1), "try-error"))) stop("A random-walk chunk failed")
}

paths <- mapply(chunk_file, tasks$tip, tasks$chunk)
walks <- setNames(lapply(names(walks_per_tip), function(tip) {
  ix <- which(tasks$tip == tip)
  chunks <- lapply(ix, function(i) readRDS(paths[i]))
  if (sum(lengths(chunks)) != walks_per_tip[[tip]]) stop("Per-tip walk count mismatch")
  do.call(c, chunks)
}), names(walks_per_tip))
if (sum(lengths(walks)) != 80000L) stop("Expected 80,000 total random walks")
urd <- processRandomWalksFromTips(urd, walks, verbose = FALSE)
saveRDS(urd, file.path(out, "random_walks_80000.rds"), compress = "xz")
write.csv(data.frame(tip = names(lengths(walks)), walks = as.integer(lengths(walks))),
          file.path(out, "walk_counts.csv"), row.names = FALSE)
