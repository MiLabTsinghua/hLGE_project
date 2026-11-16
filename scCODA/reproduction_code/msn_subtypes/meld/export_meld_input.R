#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: export_msn_meld_input.R <MSN_rds> <output_dir> <n_pcs>")

rds_path <- args[[1]]
out_dir <- args[[2]]
n_pcs <- as.integer(args[[3]])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

LABEL_COL <- "MSN_anno_v2"

obj <- readRDS(rds_path)
md <- obj@meta.data
if (!LABEL_COL %in% colnames(md)) stop("column not found: ", LABEL_COL)
keep <- !is.na(md[[LABEL_COL]])
cells <- rownames(md)[keep]

pca_all <- Embeddings(obj, "pca")
n_pcs <- min(n_pcs, ncol(pca_all))
pca <- pca_all[cells, seq_len(n_pcs), drop = FALSE]
colnames(pca) <- paste0("PC", seq_len(ncol(pca)))

umap_all <- Embeddings(obj, "umap_cca")
umap <- umap_all[cells, seq_len(min(2, ncol(umap_all))), drop = FALSE]
colnames(umap) <- paste0("UMAP", seq_len(ncol(umap)))

sample <- as.character(md[cells, "sample"])
gw <- as.character(md[cells, "gw"])
age <- as.integer(sub("GW", "", gw, fixed = TRUE))
source <- sub("_.*", "", sample)
stage <- ifelse(age >= 18, "late", "early")

meta <- data.frame(
  cell = cells, sample = sample, gw = gw, age = age,
  source = source, stage = stage,
  MSN_anno_v2 = as.character(md[cells, LABEL_COL]),
  strio_annotation = as.character(md[cells, "MSN_anno_strio_matrix_preMSN"]),
  stringsAsFactors = FALSE, row.names = NULL
)

write.csv(meta, file.path(out_dir, "MSN_MELD_metadata.csv"), row.names = FALSE, quote = TRUE)
write.csv(data.frame(cell = cells, pca, check.names = FALSE),
          file.path(out_dir, "MSN_MELD_PCA30.csv"), row.names = FALSE, quote = FALSE)
write.csv(data.frame(cell = cells, umap, check.names = FALSE),
          file.path(out_dir, "MSN_MELD_UMAP.csv"), row.names = FALSE, quote = FALSE)

writeLines(c(
  paste0("Input RDS: ", rds_path),
  paste0("Label column: ", LABEL_COL),
  paste0("MSN cells: ", length(cells)),
  paste0("PCA dimensions exported: ", ncol(pca)),
  "MELD condition: early = GW10/GW13; late = GW18/GW26",
  "source derived from sample prefix: previous/new"
), file.path(out_dir, "export_summary.txt"))
