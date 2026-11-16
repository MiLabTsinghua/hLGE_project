#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: export_l2_meld_input.R <L2_rds> <output_dir> <n_pcs>")

rds_path <- args[[1]]
out_dir <- args[[2]]
n_pcs <- as.integer(args[[3]])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(rds_path)
md <- obj@meta.data
annotation <- as.character(md[["L2_annotation_0901"]])
claim_types <- c("MSN", "IN", "Astrocyte", "OPC")
keep <- !is.na(annotation) & annotation %in% claim_types
cells <- rownames(md)[keep]
md_sub <- md[cells, , drop = FALSE]

pca_all <- Embeddings(obj, "pca")
n_pcs <- min(n_pcs, ncol(pca_all))
pca <- pca_all[cells, seq_len(n_pcs), drop = FALSE]
colnames(pca) <- paste0("PC", seq_len(ncol(pca)))

umap_all <- Embeddings(obj, "umap_final")
umap <- umap_all[cells, seq_len(min(2, ncol(umap_all))), drop = FALSE]
colnames(umap) <- paste0("UMAP", seq_len(ncol(umap)))

annotation_sub <- as.character(md_sub[["L2_annotation_0901"]])
sample <- as.character(md_sub[["sample"]])
gw <- as.character(md_sub[["gw"]])
age <- as.integer(md_sub[["age"]])
source <- sub("_.*", "", sample)
stage <- ifelse(age >= 26, "GW26", "pre_GW26")
claim_group <- ifelse(annotation_sub %in% c("MSN", "IN"), "Neurogenic", "Glial")

meta <- data.frame(
  cell = cells, sample = sample, gw = gw, age = age,
  source = source, stage = stage, L2_annotation = annotation_sub,
  claim_group = claim_group, stringsAsFactors = FALSE, row.names = NULL
)

write.csv(meta, file.path(out_dir, "L2_MELD_metadata.csv"), row.names = FALSE, quote = TRUE)
write.csv(data.frame(cell = cells, pca, check.names = FALSE),
          file.path(out_dir, "L2_MELD_PCA30.csv"), row.names = FALSE, quote = FALSE)
write.csv(data.frame(cell = cells, umap, check.names = FALSE),
          file.path(out_dir, "L2_MELD_UMAP.csv"), row.names = FALSE, quote = FALSE)
writeLines(c(
  paste0("Input RDS: ", rds_path),
  paste0("Claim-relevant L2 cells: ", length(cells)),
  paste0("PCA dimensions exported: ", ncol(pca)),
  "MELD condition: pre_GW26 = GW10/GW13/GW18; GW26 = GW26",
  "Neurogenic = MSN + IN; Glial = Astrocyte + OPC"
), file.path(out_dir, "export_summary.txt"))
