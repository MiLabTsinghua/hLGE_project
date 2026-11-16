#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

set.seed(20260924)

base <- "/home/cyf/LGE_review/basic_pipeline/05_cross_species_mapping/reproduce_4001_kanchor200_kweight5_20260924"
root <- file.path(base, "reference_marker_correlation_20260924")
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

Idents(human) <- human$human_label
markers_all <- FindAllMarkers(
  human,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.10,
  logfc.threshold = 0.25,
  test.use = "wilcox",
  verbose = FALSE
)
fc_col <- if ("avg_log2FC" %in% colnames(markers_all)) "avg_log2FC" else "avg_logFC"
markers_all <- markers_all %>%
  mutate(delta_pct = pct.1 - pct.2) %>%
  arrange(cluster, desc(.data[[fc_col]]), desc(delta_pct), p_val_adj)
write.table(markers_all, file.path(root, "results", "reference_all_positive_markers.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

top_n <- 50L
marker_sets <- lapply(human_labels, function(lbl) {
  x <- markers_all %>%
    filter(cluster == lbl, delta_pct >= 0.05) %>%
    slice_head(n = top_n) %>%
    pull(gene)
  if (length(x) < 10) {
    x <- markers_all %>% filter(cluster == lbl) %>% slice_head(n = top_n) %>% pull(gene)
  }
  unique(x)
})
names(marker_sets) <- human_labels
marker_table <- bind_rows(lapply(names(marker_sets), function(lbl) {
  data.frame(human_label = lbl, marker_rank = seq_along(marker_sets[[lbl]]), gene = marker_sets[[lbl]])
}))
write.table(marker_table, file.path(root, "results", "reference_top50_specific_markers.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

H <- GetAssayData(human, assay = "RNA", layer = "data")
M <- GetAssayData(mouse, assay = "RNA", layer = "data")
common <- intersect(rownames(H), rownames(M))
H <- as.matrix(H[common, , drop = FALSE])
M <- as.matrix(M[common, , drop = FALSE])

average_by_label <- function(x, labels, wanted) {
  out <- vapply(wanted, function(lbl) {
    ids <- which(as.character(labels) == lbl)
    if (!length(ids)) return(rep(NA_real_, nrow(x)))
    rowMeans(x[, ids, drop = FALSE])
  }, numeric(nrow(x)))
  rownames(out) <- rownames(x)
  colnames(out) <- wanted
  out
}

H_avg <- average_by_label(H, human$human_label, human_labels)
M_avg <- average_by_label(M, mouse$anchor_predicted_human_label, human_labels)

score_matrix <- function(h_labels, m_labels) {
  score <- matrix(NA_real_, nrow = length(h_labels), ncol = length(m_labels),
                  dimnames = list(h_labels, m_labels))
  n_used <- score
  for (h in h_labels) {
    genes <- intersect(marker_sets[[h]], rownames(H_avg))
    for (m in m_labels) {
      genes2 <- intersect(genes, rownames(M_avg))
      n_used[h, m] <- length(genes2)
      if (length(genes2) >= 5) {
        score[h, m] <- suppressWarnings(cor(H_avg[genes2, h], M_avg[genes2, m],
                                             method = "spearman", use = "pairwise.complete.obs"))
      }
    }
  }
  list(score = score, n_used = n_used)
}

write_matrix <- function(x, path, row_name = "human_label") {
  write.table(data.frame(setNames(list(rownames(x)), row_name), x, check.names = FALSE),
              path, sep = "\t", row.names = FALSE, quote = FALSE)
}

plot_heatmap <- function(x, title, path, width, height) {
  df <- as.data.frame(as.table(x), stringsAsFactors = FALSE)
  colnames(df) <- c("human_label", "mouse_label", "score")
  df$human_label <- factor(df$human_label, levels = rev(rownames(x)))
  df$mouse_label <- factor(df$mouse_label, levels = colnames(x))
  p <- ggplot(df, aes(mouse_label, human_label, fill = score)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.2f", score)), size = 3) +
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

cat("Reference cells:", ncol(H), "Mouse cells:", ncol(M), "Common genes:", length(common), "\n")
cat("Top markers per class:", top_n, "\n")
print(table(human$human_label))
print(table(mouse$anchor_predicted_human_label))

res8 <- score_matrix(human_labels, human_labels)
write_matrix(res8$score, file.path(root, "results", "reference_marker_similarity_8class.tsv"))
write_matrix(res8$n_used, file.path(root, "results", "reference_marker_genes_used_8class.tsv"))
plot_heatmap(res8$score, "Reference-specific marker similarity (8 classes)",
             file.path(root, "figures", "reference_marker_similarity_8class.png"), 10, 8)

res7 <- score_matrix(terminal_labels, terminal_labels)
write_matrix(res7$score, file.path(root, "results", "reference_marker_similarity_7terminal.tsv"))
write_matrix(res7$n_used, file.path(root, "results", "reference_marker_genes_used_7terminal.tsv"))
plot_heatmap(res7$score, "Reference-specific marker similarity (7 terminal classes)",
             file.path(root, "figures", "reference_marker_similarity_7terminal.png"), 9, 7.5)

writeLines(capture.output(sessionInfo()), file.path(root, "logs", "sessionInfo.txt"))
cat("COMPLETE\n")
