#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(dplyr)})

base <- "/home/cyf/LGE_review/basic_pipeline/05_cross_species_mapping/reproduce_4001_kanchor200_kweight5_20260924"
root <- file.path(base, "score_profile_dot_matrix_20260924")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
for (d in c("results", "figures", "logs")) dir.create(file.path(root, d), showWarnings = FALSE)

lf <- file(file.path(root, "logs", "run.log"), "wt")
sink(lf, split = TRUE); sink(lf, type = "message", append = TRUE)
on.exit({sink(type = "output"); sink(type = "message"); close(lf)}, add = TRUE)

mouse <- readRDS(file.path(base, "objects", "mouse_transferred_original_umap_cca.rds"))
meta <- mouse@meta.data

labels <- c("D1 matrix", "D1 striosome", "D2 matrix", "D2 striosome",
            "D1 D2 Hybrid", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3")
score_cols <- paste0("prediction.score.", gsub(" ", ".", labels))
stopifnot(all(score_cols %in% colnames(meta)))

score_df <- as.data.frame(meta[, score_cols, drop = FALSE])
colnames(score_df) <- labels
score_df$mouse_cluster <- as.character(meta$mouse_label)
score_df$transferred_label <- as.character(meta$anchor_predicted_human_label)

make_dot_data <- function(group_col, threshold = 0.1) {
  long <- do.call(rbind, lapply(labels, function(lbl) {
    data.frame(group = score_df[[group_col]], label = lbl, score = score_df[[lbl]])
  }))
  long %>% group_by(group, label) %>% summarise(
    mean_score = mean(score, na.rm = TRUE),
    fraction_above_threshold = mean(score > threshold, na.rm = TRUE),
    n_cells = sum(!is.na(score)),
    .groups = "drop"
  )
}

plot_dot <- function(dat, title, path, width, height) {
  dat$group <- factor(dat$group, levels = rev(unique(dat$group)))
  dat$label <- factor(dat$label, levels = labels)
  p <- ggplot(dat, aes(label, group, color = mean_score, size = fraction_above_threshold)) +
    geom_point(alpha = 0.9) +
    scale_color_viridis_c(limits = c(0, 1), name = "Mean\nprediction score") +
    scale_size(range = c(0.5, 8), limits = c(0, 1), name = "Fraction\nscore > 0.1") +
    theme_classic(base_size = 11) +
    theme(axis.title = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 9)) +
    labs(title = title)
  ggsave(path, p, width = width, height = height, dpi = 180)
  ggsave(sub("\\.png$", ".pdf", path), p, width = width, height = height)
}

cluster_dat <- make_dot_data("mouse_cluster")
write.table(cluster_dat, file.path(root, "results", "score_profile_by_mouse_cluster.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
plot_dot(cluster_dat, "Prediction-score profile by original mouse cluster",
         file.path(root, "figures", "score_profile_dot_matrix_mouse_clusters.png"), 11, 7.5)

label_dat <- make_dot_data("transferred_label")
write.table(label_dat, file.path(root, "results", "score_profile_by_transferred_label.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
plot_dot(label_dat, "Prediction-score profile by transferred mouse label",
         file.path(root, "figures", "score_profile_dot_matrix_transferred_labels.png"), 10, 7.5)

writeLines(capture.output(sessionInfo()), file.path(root, "logs", "sessionInfo.txt"))
cat("COMPLETE\n")
