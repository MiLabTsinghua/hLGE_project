#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

set.seed(20260924)

base <- "/home/cyf/LGE_review/basic_pipeline/05_cross_species_mapping/reproduce_4001_kanchor200_kweight5_20260924"
root <- file.path(base, "signature_correlation_20260924")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
for (d in c("results", "figures", "logs")) dir.create(file.path(root, d), showWarnings = FALSE)

log_file <- file(file.path(root, "logs", "run.log"), "wt")
sink(log_file, split = TRUE)
sink(log_file, type = "message", append = TRUE)
on.exit({
  sink(type = "output")
  sink(type = "message")
  close(log_file)
}, add = TRUE)

human <- readRDS(file.path(base, "objects", "human_reference_original_umap_cca.rds"))
mouse <- readRDS(file.path(base, "objects", "mouse_transferred_original_umap_cca.rds"))

stopifnot("human_label" %in% colnames(human@meta.data))
stopifnot("anchor_predicted_human_label" %in% colnames(mouse@meta.data))

human_labels <- c("D1 matrix", "D1 striosome", "D2 matrix", "D2 striosome",
                  "D1 D2 Hybrid", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3")
terminal_labels <- setdiff(human_labels, "D1 D2 Hybrid")

H <- GetAssayData(human, assay = "RNA", layer = "data")
M <- GetAssayData(mouse, assay = "RNA", layer = "data")
common <- intersect(rownames(H), rownames(M))

markers <- c("DACH1", "PDYN", "RXRG", "ID4", "DRD1", "DRD2", "ADORA2A",
             "PENK", "TAC1", "FOXP1", "FOXP2", "BCL11B", "EBF1", "ISL1",
             "SIX3", "GSX2", "PAX6", "MEIS2", "ZNF503")
features <- intersect(unique(c(VariableFeatures(human), VariableFeatures(mouse), markers)), common)
if (length(features) < 100) features <- common

H <- as.matrix(H[features, , drop = FALSE])
M <- as.matrix(M[features, , drop = FALSE])

average_by_label <- function(x, labels, wanted) {
  out <- vapply(wanted, function(lbl) {
    ids <- which(as.character(labels) == lbl)
    if (length(ids) == 0) return(rep(NA_real_, nrow(x)))
    rowMeans(x[, ids, drop = FALSE])
  }, numeric(nrow(x)))
  rownames(out) <- rownames(x)
  colnames(out) <- wanted
  out
}

correlation_matrix <- function(human_labels_use, mouse_labels_use) {
  human_avg <- average_by_label(H, human$human_label, human_labels_use)
  mouse_avg <- average_by_label(M, mouse$anchor_predicted_human_label, mouse_labels_use)
  out <- matrix(NA_real_, nrow = length(human_labels_use), ncol = length(mouse_labels_use),
                dimnames = list(human_labels_use, mouse_labels_use))
  for (i in seq_along(human_labels_use)) {
    for (j in seq_along(mouse_labels_use)) {
      out[i, j] <- suppressWarnings(cor(human_avg[, i], mouse_avg[, j],
                                         method = "spearman", use = "pairwise.complete.obs"))
    }
  }
  out
}

write_matrix <- function(x, path) {
  write.table(data.frame(human_label = rownames(x), x, check.names = FALSE),
              path, sep = "\t", row.names = FALSE, quote = FALSE)
}

plot_heatmap <- function(x, title, path, width, height) {
  df <- as.data.frame(as.table(x), stringsAsFactors = FALSE)
  colnames(df) <- c("human_label", "mouse_label", "correlation")
  df$human_label <- factor(df$human_label, levels = rev(rownames(x)))
  df$mouse_label <- factor(df$mouse_label, levels = colnames(x))
  p <- ggplot(df, aes(mouse_label, human_label, fill = correlation)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.2f", correlation)), size = 3) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-1, 1), name = "Spearman\nr") +
    coord_fixed() +
    theme_classic(base_size = 11) +
    theme(axis.title = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = 9)) +
    labs(title = title)
  ggsave(path, p, width = width, height = height, dpi = 180)
  ggsave(sub("\\.png$", ".pdf", path), p, width = width, height = height)
}

cat("Human cells:", ncol(H), "Mouse cells:", ncol(M), "\n")
cat("Common signature genes:", length(features), "\n")
cat("Human labels:\n"); print(table(human$human_label))
cat("Mouse transferred labels:\n"); print(table(mouse$anchor_predicted_human_label))

cor8 <- correlation_matrix(human_labels, human_labels)
write_matrix(cor8, file.path(root, "results", "human_x_mouse_signature_correlation_8class.tsv"))
plot_heatmap(cor8, "Human × Mouse signature correlation (8 classes)",
             file.path(root, "figures", "human_x_mouse_signature_correlation_8class.png"), 10, 8)

cor7 <- correlation_matrix(terminal_labels, terminal_labels)
write_matrix(cor7, file.path(root, "results", "human_x_mouse_signature_correlation_7terminal.tsv"))
plot_heatmap(cor7, "Human × Mouse signature correlation (7 terminal classes)",
             file.path(root, "figures", "human_x_mouse_signature_correlation_7terminal.png"), 9, 7.5)

write.table(data.frame(gene = features), file.path(root, "results", "signature_genes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(capture.output(sessionInfo()), file.path(root, "logs", "sessionInfo.txt"))
cat("COMPLETE\n")
