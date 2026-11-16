#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat); library(SeuratObject); library(Matrix); library(data.table)})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6L) stop("Usage: 04_export_pyscenic_inputs.R <source_seurat.rds> <final_tree.rds> <umap_seurat.rds> <tf_list.txt> <gene_list.txt> <output_dir> [reduction]")
source_file <- normalizePath(args[[1]], mustWork = TRUE)
tree_file <- normalizePath(args[[2]], mustWork = TRUE)
umap_file <- normalizePath(args[[3]], mustWork = TRUE)
tf_file <- normalizePath(args[[4]], mustWork = TRUE)
gene_file <- normalizePath(args[[5]], mustWork = TRUE)
out <- args[[6]]
reduction <- if (length(args) >= 7L) args[[7]] else "umap_harmony_theta2"
dir.create(file.path(out, "01_input"), recursive = TRUE, showWarnings = FALSE)

obj <- JoinLayers(readRDS(source_file), assay = "RNA")
tree <- readRDS(tree_file)
umap_obj <- readRDS(umap_file)
cells <- rownames(tree@group.ids)
md <- obj[[]]
if (length(cells) != 39372L || !setequal(cells, rownames(md))) stop("Source and tree cell IDs do not match")
idx <- match(cells, rownames(md))
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
if (!setequal(colnames(counts), cells)) stop("Count matrix cell IDs differ from tree")
counts <- counts[, cells, drop = FALSE]
genes <- unique(trimws(readLines(gene_file)))
genes <- genes[nzchar(genes)]
genes <- intersect(genes, rownames(counts))
tfs <- intersect(unique(trimws(readLines(tf_file))), genes)
if (length(genes) != 19369L || length(tfs) != 1600L) stop("Gene or TF reference list differs from the recorded analysis")
counts <- counts[genes, , drop = FALSE]

branch <- as.character(tree@group.ids$branch)
celltype <- as.character(tree@group.ids$plot_celltype)
segment <- as.character(tree@group.ids$segment)
pseudotime <- as.numeric(tree@pseudotime[cells, "pseudotime"])
sample <- as.character(md$sample[idx])
gw <- toupper(gsub("[^A-Za-z0-9]", "", as.character(md$gw[idx])))
metadata <- data.frame(cell_id = cells, sample = sample, gw = gw, age = gw, celltype = celltype,
                       branch = ifelse(is.na(branch), "Unassigned", branch), segment = segment,
                       pseudotime = pseudotime, stringsAsFactors = FALSE)
write.csv(metadata, file.path(out, "01_input", "cell_metadata.csv"), row.names = FALSE, na = "")
writeLines(genes, file.path(out, "01_input", "expression_genes.txt"))
writeLines(tfs, file.path(out, "01_input", "tf_genes.txt"))

write_counts <- function(cell_index, path) {
  writeLines(paste(c("Cell", genes), collapse = ","), path)
  chunk_size <- 250L
  for (start in seq(1L, length(cell_index), by = chunk_size)) {
    ii <- cell_index[start:min(start + chunk_size - 1L, length(cell_index))]
    block <- data.table::as.data.table(as.matrix(t(counts[, ii, drop = FALSE])))
    data.table::setnames(block, genes)
    block <- cbind(data.table::data.table(Cell = colnames(counts)[ii]), block)
    data.table::fwrite(block, path, append = TRUE, col.names = FALSE, quote = FALSE)
  }
}

assigned <- which(metadata$branch %in% paste0("branch", 1:5))
extra <- which(metadata$branch == "Unassigned")
if (length(assigned) != 29736L || length(extra) != 9636L) stop("Branch assignment counts differ from the recorded analysis")
write_counts(assigned, file.path(out, "01_input", "expr_counts.csv"))
write_counts(extra, file.path(out, "01_input", "expr_counts_extra.csv"))

embeddings <- Seurat::Embeddings(umap_obj, reduction = reduction)
if (nrow(embeddings) != 39372L || !setequal(rownames(embeddings), cells) || ncol(embeddings) < 2L)
  stop("UMAP reduction is missing cells or does not contain two dimensions")
xy <- as.data.frame(embeddings[, 1:2, drop = FALSE])
names(xy) <- c("UMAP1", "UMAP2")
xy$cell_id <- rownames(xy)
write.table(xy, file.path(out, "umap_coordinates.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(c("source_cells 39372", paste("GRN_cells", length(assigned)),
             paste("AUCell_extra_cells", length(extra)), paste("genes", length(genes)),
             paste("TFs", length(tfs)), "expression_value raw RNA counts"),
           file.path(out, "01_input", "export_summary.txt"))
