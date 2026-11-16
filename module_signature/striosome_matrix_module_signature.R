#!/usr/bin/env Rscript
# Build striosome and matrix expression signatures, then score them in GW25 spatial data.
# Usage:
#   Rscript striosome_matrix_module_signature.R <reference.rds> <spatial.RData> <output_dir>
# The spatial RData file must contain a Seurat object named GW25_STR.
# This ranks genes by aggregated expression log2 fold change; it is not a statistical DE test.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript striosome_matrix_module_signature.R <reference.rds> <spatial.RData> <output_dir>", call. = FALSE)
}
reference_file <- args[[1]]
spatial_file <- args[[2]]
out_dir <- args[[3]]

# Analysis settings
assay_name <- "RNA"
identity_column <- "ident"
striosome_label <- "striosomeMSN"
matrix_label <- "matrixMSN"
top_n <- 100L
ctrl <- 100L
seed <- 42L

if (!file.exists(reference_file)) stop("Reference RDS not found: ", reference_file)
if (!file.exists(spatial_file)) stop("Spatial RData not found: ", spatial_file)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

reference <- readRDS(reference_file)
if (!inherits(reference, "Seurat")) stop("Reference input is not a Seurat object.")
if (!assay_name %in% Assays(reference)) stop("Reference object is missing assay: ", assay_name)
if (!identity_column %in% colnames(reference[[]])) stop("Reference metadata is missing column: ", identity_column)
labels <- as.character(reference[[identity_column]][, 1])
if (!all(c(striosome_label, matrix_label) %in% labels)) {
  stop("Reference ident values must include '", striosome_label, "' and '", matrix_label, "'.")
}

# Aggregate raw counts by identity, then normalize the aggregated profiles.
DefaultAssay(reference) <- assay_name
pseudobulk <- AggregateExpression(
  reference,
  assays = assay_name,
  group.by = identity_column,
  return.seurat = TRUE,
  verbose = FALSE
)
pseudobulk <- NormalizeData(pseudobulk, assay = assay_name, verbose = FALSE)
expr <- GetAssayData(pseudobulk, assay = assay_name, layer = "data")
if (!all(c(striosome_label, matrix_label) %in% colnames(expr))) {
  stop("Aggregated expression is missing one or both expected groups.")
}

striosome_expr <- expr[, striosome_label]
matrix_expr <- expr[, matrix_label]
ranked <- data.frame(
  gene = rownames(expr),
  normalized_pseudobulk_striosome = as.numeric(striosome_expr),
  normalized_pseudobulk_matrix = as.numeric(matrix_expr),
  log2FC_matrix_vs_striosome = log2(as.numeric(matrix_expr) + 1) - log2(as.numeric(striosome_expr) + 1),
  stringsAsFactors = FALSE
)
ranked <- ranked[order(ranked$log2FC_matrix_vs_striosome, decreasing = TRUE), , drop = FALSE]
ranked$rank_matrix <- seq_len(nrow(ranked))
ranked$rank_striosome <- nrow(ranked) - seq_len(nrow(ranked)) + 1L
write.csv(ranked, file.path(out_dir, "signature_gene_ranking.csv"), row.names = FALSE)

n <- min(top_n, nrow(ranked))
matrix_genes <- head(ranked$gene, n)
striosome_genes <- tail(ranked$gene, n)
write.csv(data.frame(gene = matrix_genes), file.path(out_dir, "matrix_signature_genes.csv"), row.names = FALSE)
write.csv(data.frame(gene = striosome_genes), file.path(out_dir, "striosome_signature_genes.csv"), row.names = FALSE)

# Load the spatial Seurat object from the supplied RData file.
env <- new.env(parent = emptyenv())
loaded_names <- load(spatial_file, envir = env)
if (!"GW25_STR" %in% loaded_names || !inherits(env$GW25_STR, "Seurat")) {
  stop("Spatial RData must contain a Seurat object named GW25_STR.")
}
spatial <- env$GW25_STR
if (!assay_name %in% Assays(spatial)) stop("Spatial object is missing assay: ", assay_name)
DefaultAssay(spatial) <- assay_name
spatial <- NormalizeData(spatial, assay = assay_name, verbose = FALSE)

matrix_features <- intersect(matrix_genes, rownames(spatial))
striosome_features <- intersect(striosome_genes, rownames(spatial))
if (length(matrix_features) < 5L || length(striosome_features) < 5L) {
  stop("Fewer than five signature genes matched the spatial object (matrix: ",
       length(matrix_features), "; striosome: ", length(striosome_features), ").")
}
spatial <- AddModuleScore(spatial, features = list(matrix_features), name = "MatrixSignature", ctrl = ctrl, seed = seed)
spatial <- AddModuleScore(spatial, features = list(striosome_features), name = "StriosomeSignature", ctrl = ctrl, seed = seed)
saveRDS(spatial, file.path(out_dir, "GW25_STR_with_module_scores.rds"))

# Save spatial coordinates and scores as a portable table; inspect coordinate names if this errors.
coords <- GetTissueCoordinates(spatial)
if (!all(c("x", "y") %in% colnames(coords))) {
  stop("Tissue coordinates must have x and y columns; found: ", paste(colnames(coords), collapse = ", "))
}
score_table <- data.frame(
  barcode = rownames(coords),
  x = coords$x,
  y = coords$y,
  matrix_score = spatial[[]][rownames(coords), "MatrixSignature1"],
  striosome_score = spatial[[]][rownames(coords), "StriosomeSignature1"],
  row.names = NULL
)
write.csv(score_table, file.path(out_dir, "spatial_module_scores.csv"), row.names = FALSE)

# Relative-score blend, matching the original exploratory visualization.
scale01 <- function(x) {
  limits <- quantile(x, c(0.02, 0.98), na.rm = TRUE)
  if (!is.finite(diff(limits)) || diff(limits) == 0) return(rep(0, length(x)))
  pmin(pmax((x - limits[[1]]) / diff(limits), 0), 1)
}
m <- scale01(score_table$matrix_score)
s <- scale01(score_table$striosome_score)
keep <- (m > 0.5 | s > 0.5) & is.finite(score_table$x) & is.finite(score_table$y)
blend <- data.frame(x = score_table$x[keep], y = score_table$y[keep], color = rgb(m[keep], 0, s[keep]))
p <- ggplot(blend, aes(x, y, color = color)) +
  geom_point(size = 0.35) + scale_color_identity() + coord_fixed() + theme_void() +
  labs(title = "Matrix signature (red) and striosome signature (blue)",
       subtitle = "Spots with either scaled module score > 0.5")
ggsave(file.path(out_dir, "matrix_striosome_module_blend.png"), p,
       width = 6, height = 6, dpi = 300, bg = "transparent")

message("Finished. Matched genes — matrix: ", length(matrix_features),
        "; striosome: ", length(striosome_features), ". Output: ", normalizePath(out_dir))

