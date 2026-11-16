#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr); library(readr)})

root <- "/home/cyf/LGE_review/basic_pipeline/05_cross_species_umap_projection_seurat_subsetLGENeuron_mouse_7890_20260924/sct_k_anchor50_kweight5"
infile <- file.path(root, "results", "sct_k_anchor50_kweight5_prediction_scores.tsv")
outdir <- file.path(root, "figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dat <- read.delim(infile, check.names = FALSE, stringsAsFactors = FALSE)
score_cols <- grep("^prediction.score.(?!max$)", names(dat), value = TRUE, perl = TRUE)
score_labels <- sub("^prediction.score.", "", score_cols)
score_labels <- gsub("\\.", " ", score_labels)
score_labels <- gsub("^D1 striosome$", "D1 striosome", score_labels)
score_labels <- gsub("^D1 matrix$", "D1 matrix", score_labels)
score_labels <- gsub("^D2 striosome$", "D2 striosome", score_labels)
score_labels <- gsub("^D2 matrix$", "D2 matrix", score_labels)
score_labels <- gsub("^D1 D2 Hybrid$", "D1 D2 Hybrid", score_labels)
score_labels <- gsub("^Pre MSN 1$", "Pre MSN 1", score_labels)
score_labels <- gsub("^Pre MSN 2$", "Pre MSN 2", score_labels)
score_labels <- gsub("^Pre MSN 3$", "Pre MSN 3", score_labels)

long <- dat %>%
  select(predicted.id, all_of(score_cols)) %>%
  pivot_longer(cols = all_of(score_cols), names_to = "score_label", values_to = "score") %>%
  mutate(score_label = factor(score_label, levels = score_cols, labels = score_labels),
         predicted.id = factor(predicted.id, levels = c("D1 matrix", "D1 striosome", "D2 matrix", "D2 striosome", "D1 D2 Hybrid", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3")))

means <- long %>% group_by(predicted.id, score_label) %>% summarise(mean_score = mean(score, na.rm = TRUE), .groups = "drop")
write.table(means, file.path(root, "results", "sct_k5_prediction_profile_by_label.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

g_mean <- ggplot(means, aes(score_label, predicted.id, fill = mean_score)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", mean_score)), size = 3.1) +
  scale_fill_viridis_c(limits = c(0, 1), name = "Mean score") +
  labs(x = "Candidate label score", y = "Assigned label", title = "SCT prediction-score profile by assigned label") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), axis.title = element_blank())
ggsave(file.path(outdir, "sct_k5_prediction_profile_mean_heatmap.png"), g_mean, width = 10, height = 5.8, dpi = 220)

dat$cell_order <- order(match(dat$predicted.id, levels(long$predicted.id)), -dat$prediction.score.max)
dat <- dat[order(dat$cell_order), ]
dat$cell_rank <- seq_len(nrow(dat))
all_long <- dat %>%
  select(cell_rank, predicted.id, all_of(score_cols)) %>%
  pivot_longer(cols = all_of(score_cols), names_to = "score_label", values_to = "score") %>%
  mutate(score_label = factor(score_label, levels = score_cols, labels = score_labels))
g_all <- ggplot(all_long, aes(score_label, cell_rank, fill = score)) +
  geom_raster() +
  scale_y_reverse(expand = c(0, 0)) +
  scale_fill_viridis_c(limits = c(0, 1), name = "Score") +
  labs(x = "Candidate label score", y = "Cells (grouped by assigned label)", title = "SCT prediction-score profile for all 7,890 mouse cells") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
ggsave(file.path(outdir, "sct_k5_prediction_profile_all_cells_heatmap.png"), g_all, width = 10, height = 12, dpi = 180)

writeLines(capture.output(sessionInfo()), file.path(root, "logs", "prediction_profile_sessionInfo.txt"))
cat("COMPLETE\n")
