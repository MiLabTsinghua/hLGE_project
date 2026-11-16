suppressPackageStartupMessages(library(ggplot2))

base <- "/home/cyf/LGE_review/fate_experiments_20260923/RGC_MSN_TF_4class_reproducible_0923"
out <- file.path(base, "fate_visualizations", "MSN_RGC_reference_and_RGC_only")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

coords <- read.csv(
  file.path(base, "fate_visualizations", "MSN_RGC_latent_Harmony_theta1_PCA30_UMAP_coordinates.csv"),
  stringsAsFactors = FALSE
)
prob <- read.csv(
  file.path(base, "fate_visualizations", "MSN_RGC_probability_umap_values.csv"),
  stringsAsFactors = FALSE
)

fates <- c("D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix")
prob_cols <- c("D1_striosome", "D1_matrix", "D2_striosome", "D2_matrix")
pal <- c(
  "D1 striosome" = "#00f2f7",
  "D1 matrix" = "#9b4aff",
  "D2 striosome" = "#00993e",
  "D2 matrix" = "#e3007f"
)

stopifnot(all(c("source", "fate", "UMAP_1", "UMAP_2") %in% names(coords)))
stopifnot(all(c("source", "fate", "UMAP_1", "UMAP_2", prob_cols) %in% names(prob)))

ref <- coords[coords$source == "MSN reference", , drop = FALSE]
ref$fate <- factor(ref$fate, levels = fates)

p_ref <- ggplot(ref, aes(UMAP_1, UMAP_2, color = fate)) +
  geom_point(size = 0.6, alpha = 0.85, stroke = 0) +
  coord_equal() +
  scale_color_manual(values = pal, drop = FALSE) +
  theme_classic(base_size = 12) +
  labs(
    title = "D1/D2 MSN reference cells",
    subtitle = "Reference cells only; coordinates from the MSN + RGC latent UMAP",
    color = "Reference label",
    x = "UMAP 1",
    y = "UMAP 2"
  )
ggsave(file.path(out, "MSN_RGC_reference_D1D2_labels_only.png"), p_ref, width = 8, height = 7, dpi = 260)
ggsave(file.path(out, "MSN_RGC_reference_D1D2_labels_only.pdf"), p_ref, width = 8, height = 7)

rgc <- prob[prob$source == "RGC", , drop = FALSE]
for (i in seq_along(prob_cols)) {
  col <- prob_cols[i]
  p <- ggplot(rgc, aes(UMAP_1, UMAP_2, color = .data[[col]])) +
    geom_point(size = 0.7, alpha = 0.88, stroke = 0) +
    coord_equal() +
    scale_color_viridis_c(
      option = "magma",
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      name = "Probability"
    ) +
    theme_classic(base_size = 12) +
    labs(
      title = paste0("RGC FateID probability: ", fates[i]),
      subtitle = "RGC cells only; coordinates from the MSN + RGC latent UMAP",
      x = "UMAP 1",
      y = "UMAP 2"
    )
  ggsave(file.path(out, paste0("RGC_only_probability_", col, ".png")), p, width = 8, height = 7, dpi = 260)
  ggsave(file.path(out, paste0("RGC_only_probability_", col, ".pdf")), p, width = 8, height = 7)
}

write.csv(
  rbind(
    data.frame(file = "MSN_RGC_reference_D1D2_labels_only.png", type = "reference labels"),
    data.frame(file = paste0("RGC_only_probability_", prob_cols, ".png"), type = "RGC probability")
  ),
  file.path(out, "figure_manifest.csv"), row.names = FALSE, quote = FALSE
)

writeLines(c(
  "Five figures generated from the existing MSN + RGC latent UMAP coordinates.",
  "One figure shows only the D1/D2 MSN reference cells with their four labels.",
  "Four figures show only RGC cells, one continuous FateID probability per figure.",
  "No UMAP, batch correction, or FateID calculation was rerun."
), file.path(out, "README.txt"))
