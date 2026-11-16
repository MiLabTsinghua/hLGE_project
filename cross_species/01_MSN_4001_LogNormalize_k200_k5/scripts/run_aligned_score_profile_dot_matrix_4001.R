#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})

base <- "/home/cyf/LGE_review/basic_pipeline/05_cross_species_mapping/reproduce_4001_kanchor200_kweight5_20260924"
src <- file.path(base, "score_profile_dot_matrix_20260924", "results", "score_profile_by_transferred_label.tsv")
root <- file.path(base, "score_profile_dot_matrix_20260924")

dat <- read.delim(src, check.names = FALSE, stringsAsFactors = FALSE)
labels8 <- c("Pre MSN 1", "Pre MSN 2", "Pre MSN 3",
             "D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix",
             "D1 D2 Hybrid")
labels7 <- c("Pre MSN 1", "Pre MSN 2", "Pre MSN 3",
             "D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix")

plot_aligned <- function(labels, suffix, title, width, height) {
  x <- dat %>% filter(group %in% labels, label %in% labels)
  x$mouse_label <- factor(x$group, levels = labels)
  x$human_label <- factor(x$label, levels = rev(labels))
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
  png <- file.path(root, "figures", paste0("score_profile_dot_matrix_aligned_", suffix, ".png"))
  ggsave(png, p, width = width, height = height, dpi = 180)
  ggsave(sub("\\.png$", ".pdf", png), p, width = width, height = height)
}

plot_aligned(labels8, "8class", "Aligned human × mouse prediction-score profile (8 classes)", 10, 8)
plot_aligned(labels7, "7terminal", "Aligned human × mouse prediction-score profile (7 terminal classes)", 9, 7.5)

writeLines("Rows = human labels; columns = mouse transferred labels; order identical.",
           file.path(root, "results", "aligned_plot_definition.txt"))
