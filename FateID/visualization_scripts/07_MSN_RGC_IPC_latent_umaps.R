suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(uwot)
})

base <- "/home/cyf/LGE_review/fate_experiments_20260923/RGC_MSN_TF_4class_reproducible_0923"
exp <- "/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE"
obj_rgc <- readRDS(file.path(base, "results", "RGC_fate_4class_final_0924.rds"))
ipc_prob <- read.csv(file.path(exp, "IPC_hierarchical", "results", "IPC_hierarchical_probabilities.csv"), stringsAsFactors = FALSE)
md <- read.csv(file.path(exp, "prepared_allcells", "prepared", "cell_metadata_selected.csv"), stringsAsFactors = FALSE)
latent <- readRDS(file.path(exp, "harmony_theta1_PCA30", "harmony_theta1_PCA30.rds"))

pal <- c(
  "D1 striosome" = "#00f2f7",
  "D1 matrix" = "#9b4aff",
  "D2 striosome" = "#00993e",
  "D2 matrix" = "#e3007f"
)

ref <- md[md$group %in% c("D1", "D2") & !is.na(md$fate) & md$fate != "", , drop = FALSE]
ref_latent_cells <- paste0(ref$group, "_", ref$cell)
ref_label <- ref$fate

rgc_cells <- Cells(obj_rgc)
rgc_latent_cells <- paste0("RGC_", rgc_cells)
rgc_label <- sub("^RGC \\(", "", as.character(obj_rgc[[]][rgc_cells, "RGC_fate_4class"]))
rgc_label <- sub("\\)$", "", rgc_label)

ipc_latent_cells <- ipc_prob$cell
ipc_label <- ipc_prob$predicted_fate

stopifnot(all(ref_latent_cells %in% rownames(latent)))
stopifnot(all(rgc_latent_cells %in% rownames(latent)))
stopifnot(all(ipc_latent_cells %in% rownames(latent)))
stopifnot(!anyDuplicated(c(ref_latent_cells, rgc_latent_cells, ipc_latent_cells)))

make_plot <- function(query_name, query_cells, query_labels) {
  latent_cells <- c(ref_latent_cells, query_cells)
  x <- latent[latent_cells, , drop = FALSE]
  coords <- data.frame(
    latent_cell = latent_cells,
    source = c(rep("MSN reference", length(ref_latent_cells)), rep(query_name, length(query_cells))),
    fate = factor(c(ref_label, query_labels), levels = names(pal)),
    stringsAsFactors = FALSE,
    row.names = latent_cells
  )
  set.seed(20260927)
  u <- uwot::umap(
    x,
    n_neighbors = 50,
    min_dist = 0.6,
    spread = 1,
    metric = "euclidean",
    n_threads = 2,
    seed = 20260927,
    verbose = FALSE
  )
  coords$UMAP_1 <- u[, 1]
  coords$UMAP_2 <- u[, 2]
  coords$cell <- sub("^[^_]+_", "", coords$latent_cell)

  p <- ggplot(coords, aes(UMAP_1, UMAP_2, color = fate)) +
    geom_point(size = 0.52, alpha = 0.78, stroke = 0) +
    coord_equal() +
    scale_color_manual(values = pal, drop = FALSE) +
    theme_classic(base_size = 12) +
    labs(
      title = paste("MSN reference +", query_name, "in latent space"),
      subtitle = "Harmony theta=1, PCA30; four-fate colors",
      color = "FateID label",
      x = "UMAP 1",
      y = "UMAP 2"
    )
  p_source <- ggplot(coords, aes(UMAP_1, UMAP_2, color = fate)) +
    geom_point(size = 0.45, alpha = 0.78, stroke = 0) +
    facet_wrap(~source) +
    coord_equal() +
    scale_color_manual(values = pal, drop = FALSE) +
    theme_classic(base_size = 12) +
    labs(
      title = paste("MSN reference +", query_name, "in latent space"),
      subtitle = "Same UMAP, split by source",
      color = "FateID label",
      x = "UMAP 1",
      y = "UMAP 2"
    )
  list(coords = coords, plot = p, plot_source = p_source)
}

out <- file.path(base, "fate_visualizations")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

rgc <- make_plot("RGC", rgc_latent_cells, rgc_label)
ipc <- make_plot("IPC", ipc_latent_cells, ipc_label)

saveRDS(
  list(RGC = rgc$coords, IPC = ipc$coords, latent_space = "Harmony theta=1, PCA30", colors = pal),
  file.path(out, "MSN_RGC_IPC_latent_Harmony_theta1_PCA30_UMAPs.rds")
)
write.csv(rgc$coords, file.path(out, "MSN_RGC_latent_Harmony_theta1_PCA30_UMAP_coordinates.csv"), row.names = FALSE, quote = FALSE)
write.csv(ipc$coords, file.path(out, "MSN_IPC_latent_Harmony_theta1_PCA30_UMAP_coordinates.csv"), row.names = FALSE, quote = FALSE)
ggsave(file.path(out, "MSN_RGC_latent_Harmony_theta1_PCA30_UMAP_four_fates.png"), rgc$plot, width = 8, height = 7, dpi = 260)
ggsave(file.path(out, "MSN_IPC_latent_Harmony_theta1_PCA30_UMAP_four_fates.png"), ipc$plot, width = 8, height = 7, dpi = 260)
ggsave(file.path(out, "MSN_RGC_latent_Harmony_theta1_PCA30_UMAP_four_fates_by_source.png"), rgc$plot_source, width = 12, height = 6, dpi = 260)
ggsave(file.path(out, "MSN_IPC_latent_Harmony_theta1_PCA30_UMAP_four_fates_by_source.png"), ipc$plot_source, width = 12, height = 6, dpi = 260)

writeLines(c(
  "Two UMAPs were computed from the same FateID Harmony latent space:",
  "(1) MSN reference + RGC query; (2) MSN reference + IPC query.",
  "MSN reference = all selected D1/D2 terminal reference cells in the FateID input.",
  "Harmony theta=1, PCA30; uwot n_neighbors=50, min_dist=0.6, spread=1, metric=euclidean, seed=20260927.",
  "Colors: D1 striosome #00f2f7; D1 matrix #9b4aff; D2 striosome #00993e; D2 matrix #e3007f."
), file.path(out, "README_MSN_RGC_IPC_latent_umaps.txt"))
