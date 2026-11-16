suppressPackageStartupMessages({
  library(ggplot2)
  library(viridis)
})

base <- "/home/cyf/LGE_review/fate_experiments_20260923/RGC_MSN_TF_4class_reproducible_0923"
src <- file.path(base, "fate_visualizations", "MSN_RGC_IPC_latent_Harmony_theta1_PCA30_probability_umaps.rds")
out <- file.path(base, "fate_visualizations", "probability_pdfs")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

x <- readRDS(src)
prob_cols <- c("D1_striosome", "D1_matrix", "D2_striosome", "D2_matrix")
titles <- c("D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix")
groups <- list(RGC = x$RGC, IPC = x$IPC)

for (group_name in names(groups)) {
  dat <- groups[[group_name]]
  for (i in seq_along(prob_cols)) {
    col <- prob_cols[i]
    p <- ggplot(dat, aes(UMAP_1, UMAP_2, color = .data[[col]])) +
      geom_point(size = 0.55, alpha = 0.82, stroke = 0) +
      coord_equal() +
      scale_color_viridis_c(option = "magma", limits = c(0, 1), breaks = c(0, .25, .5, .75, 1), name = "Probability") +
      theme_classic(base_size = 12) +
      labs(
        title = paste("MSN reference +", group_name),
        subtitle = paste(titles[i], "FateID probability"),
        x = "UMAP 1",
        y = "UMAP 2"
      )
    ggsave(
      file.path(out, paste0("MSN_", group_name, "_probability_", prob_cols[i], ".pdf")),
      p,
      device = cairo_pdf,
      width = 7,
      height = 6,
      units = "in"
    )
  }
}

writeLines(c(
  "Eight independent PDFs exported from the baseline MSN+RGC and MSN+IPC probability maps.",
  "Four fates per query group: D1_striosome, D1_matrix, D2_striosome, D2_matrix.",
  "Coordinates are unchanged from the corresponding baseline UMAPs.",
  "Color scale is fixed from 0 to 1 across all PDFs."
), file.path(out, "README.txt"))
