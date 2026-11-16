#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})

base <- "/home/cyf/LGE_review/basic_pipeline/05_cross_species_umap_projection_seurat_subsetLGENeuron_mouse_7890_20260924"
root <- file.path(base, "sct_k_anchor50_kweight5")
dir.create(file.path(root, "results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "figures"), recursive = TRUE, showWarnings = FALSE)

src <- file.path(root, "results", "sct_k_anchor50_kweight5_prediction_scores.tsv")
dat <- read.delim(src, check.names = FALSE, stringsAsFactors = FALSE)

labels <- c("Pre MSN 1", "Pre MSN 2", "Pre MSN 3",
            "D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix",
            "D1 D2 Hybrid")
score_cols <- paste0("prediction.score.", gsub(" ", ".", labels))
stopifnot(all(score_cols %in% colnames(dat)))

score_df <- as.data.frame(dat[, score_cols, drop = FALSE])
colnames(score_df) <- labels
score_df$transferred_label <- as.character(dat$predicted.id)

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

profile <- make_dot_data("transferred_label")
write.table(profile, file.path(root, "results", "sct_k5_score_profile_by_transferred_label.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

plot_aligned <- function(dat, keep_labels, suffix, title, width, height) {
  x <- dat %>% filter(group %in% keep_labels, label %in% keep_labels)
  x$mouse_label <- factor(x$group, levels = keep_labels)
  x$human_label <- factor(x$label, levels = rev(keep_labels))
  p <- ggplot(x, aes(mouse_label, human_label, color = mean_score,
                     size = fraction_above_threshold)) +
    geom_point(alpha = 0.9) +
    scale_color_viridis_c(limits = c(0, 1), name = "Mean\nprediction score") +
    scale_size(range = c(1, 16), limits = c(0, 1), name = "Fraction\nscore > 0.1") +
    scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE) +
    theme_classic(base_size = 11) +
    theme(axis.title.x = element_text(size = 12, face = "bold"),
          axis.title.y = element_text(size = 12, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 9)) +
    labs(title = title, x = "Mouse label", y = "Human label")
  png <- file.path(root, "figures", paste0("sct_k5_score_profile_dot_matrix_aligned_", suffix, ".png"))
  ggsave(png, p, width = width, height = height, dpi = 180)
  ggsave(sub("\\.png$", ".pdf", png), p, width = width, height = height)
}

plot_aligned(profile, labels, "8class",
             "Aligned human × mouse SCT prediction-score profile (8 classes)", 10, 8)
plot_aligned(profile, setdiff(labels, "D1 D2 Hybrid"), "7terminal",
             "Aligned human × mouse SCT prediction-score profile (7 terminal classes)", 9, 7.5)

writeLines(c("Rows = human labels; columns = mouse transferred labels; order identical.",
             "Color = mean prediction score; point size = fraction of cells with score > 0.1."),
           file.path(root, "results", "sct_k5_score_profile_dot_matrix_definition.txt"))
cat("COMPLETE\n")
