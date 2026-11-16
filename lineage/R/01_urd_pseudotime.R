#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(URD)
  library(Matrix)
  library(destiny)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: 01_urd_pseudotime.R <input_seurat.rds> <output_dir> [workers]")
input <- normalizePath(args[[1]], mustWork = TRUE)
out <- args[[2]]
workers <- if (length(args) >= 3L) as.integer(args[[3]]) else 4L
if (workers < 1L || workers > 4L) stop("workers must be between 1 and 4")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(20261012L)

seu <- readRDS(input)
seu <- JoinLayers(seu, assay = "RNA")
md <- seu[[]]
required <- c("gw", "combined_source", "MSN_anno_v2")
if (!all(required %in% names(md))) stop("Missing required metadata: ", paste(setdiff(required, names(md)), collapse = ", "))

source <- as.character(md$combined_source)
gw <- toupper(gsub("[^A-Za-z0-9]", "", as.character(md$gw)))
msn <- as.character(md$MSN_anno_v2)
msn_map <- c("Pre MSN 1" = "Pre MSN1", "Pre MSN 2" = "Pre MSN2", "Pre MSN 3" = "Pre MSN3",
             "D1 MSN" = "D1 MSN", "D2 MSN" = "D2 MSN", "D1 D2 Hybrid" = "D1D2 Hybrid")
label <- rep(NA_character_, nrow(md))
label[source == "IPC"] <- paste0(gw[source == "IPC"], "_IPC")
label[source == "MSN"] <- unname(msn_map[msn[source == "MSN"]])
if (anyNA(label) || any(!nzchar(label))) stop("Some cells could not be assigned URD labels")
md$URD_label <- label
if (ncol(seu) != 39372L) stop("Expected 39,372 cells")

counts <- GetAssayData(seu, assay = "RNA", layer = "counts")
urd <- createURD(count.data = counts, meta = md, min.cells = 3, min.counts = 3)
cells <- rownames(urd@group.ids)
urd@group.ids$stage <- as.character(md[cells, "URD_label"])
urd@group.ids$source <- as.character(md[cells, "combined_source"])
root <- cells[urd@group.ids$stage == "GW10_IPC"]
if (length(root) != 2849L) stop("Expected 2,849 GW10 IPC root cells")
writeLines(root, file.path(out, "root_cells.txt"))

seu <- FindVariableFeatures(seu, assay = "RNA", selection.method = "vst", nfeatures = 2000, verbose = FALSE)
features <- intersect(VariableFeatures(seu), rownames(GetAssayData(seu, assay = "RNA", layer = "data")))
if (length(features) < 100L) stop("Too few variable features")
urd@var.genes <- features
data <- GetAssayData(seu, assay = "RNA", layer = "data")[features, , drop = FALSE]
dm <- destiny::DiffusionMap(t(as.matrix(data)), n_pcs = 20)
urd <- importDM(urd, dm)
saveRDS(urd, file.path(out, "diffusion_map.rds"))
rm(counts, data, dm, seu); invisible(gc())

flood_once <- function(tm, start.cells) {
  cells <- rownames(tm)
  pt <- rep(NA_real_, length(cells)); names(pt) <- cells
  visited <- rep(FALSE, length(cells)); names(visited) <- cells
  pt[start.cells] <- 0; visited[start.cells] <- TRUE
  iteration <- 0L
  while (any(!visited)) {
    iteration <- iteration + 1L
    pending <- !visited
    sub <- tm[pending, visited, drop = FALSE]
    probability <- 1 - exp(Matrix::rowSums(log1p(-sub)))
    new <- names(probability)[stats::rbinom(length(probability), 1L, probability) == 1L]
    if (!length(new)) break
    visited[new] <- TRUE
    pt[new] <- iteration
  }
  pt
}

tm <- floodBuildTM(urd)
floods <- parallel::mclapply(seq_len(50L), function(i) flood_once(tm, root), mc.cores = workers)
floods <- as.data.frame(floods)
rownames(floods) <- rownames(tm)
urd <- floodPseudotimeProcess(urd, floods, floods.name = "pseudotime")
stopifnot("pseudotime" %in% names(urd@pseudotime))
write.csv(data.frame(cell = rownames(urd@group.ids), label = urd@group.ids$stage,
                     pseudotime = urd@pseudotime[rownames(urd@group.ids), "pseudotime"]),
          file.path(out, "pseudotime_by_cell.csv"), row.names = FALSE)
saveRDS(urd, file.path(out, "pseudotime.rds"))
writeLines(c("URD pseudotime calculated by 50 flood simulations from all GW10_IPC cells.",
             "Root cells: 2,849; workers capped at 4; RNG seed: 20261012."),
           file.path(out, "README.txt"))
