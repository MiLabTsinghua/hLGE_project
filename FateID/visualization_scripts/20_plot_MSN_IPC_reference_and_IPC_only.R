suppressPackageStartupMessages(library(ggplot2))

base <- "/home/cyf/LGE_review/fate_experiments_20260923/RGC_MSN_TF_4class_reproducible_0923"
fv <- file.path(base, "fate_visualizations")
out <- file.path(fv, "MSN_IPC_reference_and_IPC_only")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

coords <- read.csv(file.path(fv, "MSN_IPC_latent_Harmony_theta1_PCA30_UMAP_coordinates.csv"),
                   stringsAsFactors = FALSE)
prob <- read.csv(file.path(fv, "MSN_IPC_probability_umap_values.csv"),
                 stringsAsFactors = FALSE)
fates <- c("D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix")
prob_cols <- c("D1_striosome", "D1_matrix", "D2_striosome", "D2_matrix")
pal <- c("D1 striosome" = "#00f2f7", "D1 matrix" = "#9b4aff",
         "D2 striosome" = "#00993e", "D2 matrix" = "#e3007f")
stopifnot(all(c("source", "fate", "UMAP_1", "UMAP_2") %in% names(coords)),
          all(c("source", "fate", "UMAP_1", "UMAP_2", prob_cols) %in% names(prob)),
          any(coords$source == "MSN reference"), any(prob$source == "IPC"))

ref <- coords[coords$source == "MSN reference", , drop = FALSE]
ref$fate <- factor(ref$fate, levels = fates)
p_ref <- ggplot(ref, aes(UMAP_1, UMAP_2, color = fate)) +
  geom_point(size = 0.6, alpha = 0.85, stroke = 0) + coord_equal() +
  scale_color_manual(values = pal, drop = FALSE) + theme_classic(base_size = 12) +
  labs(title = "D1/D2 MSN reference cells",
       subtitle = "Reference cells only; coordinates from the MSN + IPC latent UMAP",
       color = "Reference label", x = "UMAP 1", y = "UMAP 2")
ggsave(file.path(out, "MSN_IPC_reference_D1D2_labels_only.png"), p_ref,
       width = 8, height = 7, dpi = 260)
ggsave(file.path(out, "MSN_IPC_reference_D1D2_labels_only.pdf"), p_ref,
       width = 8, height = 7)

ipc <- prob[prob$source == "IPC", , drop = FALSE]
for (i in seq_along(prob_cols)) {
  col <- prob_cols[i]
  p <- ggplot(ipc, aes(UMAP_1, UMAP_2, color = .data[[col]])) +
    geom_point(size = 0.7, alpha = 0.88, stroke = 0) + coord_equal() +
    scale_color_viridis_c(option = "magma", limits = c(0, 1),
                          breaks = c(0, 0.25, 0.5, 0.75, 1), name = "Probability") +
    theme_classic(base_size = 12) +
    labs(title = paste0("IPC FateID probability: ", fates[i]),
         subtitle = "IPC cells only; coordinates from the MSN + IPC latent UMAP",
         x = "UMAP 1", y = "UMAP 2")
  ggsave(file.path(out, paste0("IPC_only_probability_", col, ".png")), p,
         width = 8, height = 7, dpi = 260)
  ggsave(file.path(out, paste0("IPC_only_probability_", col, ".pdf")), p,
         width = 8, height = 7)
}

write.csv(rbind(
  data.frame(file = "MSN_IPC_reference_D1D2_labels_only.png", type = "reference labels"),
  data.frame(file = paste0("IPC_only_probability_", prob_cols, ".png"), type = "IPC probability")
), file.path(out, "figure_manifest.csv"), row.names = FALSE, quote = FALSE)
writeLines(c(
  "Five figures generated from existing MSN + IPC latent UMAP coordinates.",
  "One figure shows only D1/D2 MSN reference cells with their four labels.",
  "Four figures show only IPC cells, one FateID probability per figure.",
  "No UMAP, batch correction, or FateID calculation was rerun."
), file.path(out, "README.txt"))
cat("Saved five MSN + IPC latent-space figures; MSN reference cells:", nrow(ref),
    "IPC query cells:", nrow(ipc), "\n")
