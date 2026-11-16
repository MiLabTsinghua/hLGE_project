#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})

base <- "/home/cyf/LGE_review/basic_pipeline/05_cross_species_umap_projection_seurat_subsetLGENeuron_mouse_7890_20260924"
root <- file.path(base, "sct_k_anchor50_kweight5")
figdir <- file.path(root, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

# Use the same plotting inputs and exact layer geometry as the 4001-cell script.
human <- readRDS(file.path(base, "objects", "human_reference_original_umap_cca.rds"))
mu <- read.delim(file.path(root, "results", "sct_k_anchor50_kweight5_projection_coordinates.tsv"),
                stringsAsFactors = FALSE, check.names = FALSE)
hu_coord <- as.data.frame(Embeddings(human, "umap_cca"))
colnames(hu_coord)[1:2] <- c("UMAP_1", "UMAP_2")
hu_coord$cell <- rownames(hu_coord)
hu_coord$label <- as.character(human$human_label)
hu_coord$species <- "human"

cols <- c("D1 matrix"="#3B82F6", "D1 striosome"="#60A5FA",
          "D2 matrix"="#EF4444", "D2 striosome"="#F97316",
          "D1 D2 Hybrid"="#8B5CF6", "Pre MSN 1"="#10B981",
          "Pre MSN 2"="#14B8A6", "Pre MSN 3"="#A3A3A3")

savefig <- function(p, n, w = 10, h = 7) {
  ggsave(file.path(figdir, paste0(n, ".png")), p, width = w, height = h, dpi = 150)
  ggsave(file.path(figdir, paste0(n, ".pdf")), p, width = w, height = h)
}

p <- ggplot() +
  geom_point(data = hu_coord, aes(UMAP_1, UMAP_2), color = "grey88", size = .2, alpha = .45) +
  geom_point(data = mu, aes(UMAP_1, UMAP_2, color = label), size = .35, alpha = .85) +
  scale_color_manual(values = cols, drop = FALSE) +
  theme_classic() +
  labs(title = "Mouse by transferred label on original 0901 UMAP", color = "Transferred label")

savefig(p, "sct_k5_mouse_by_transferred_label_original_umap_cca_exact4001_style")
# Keep the previous convenient filename synchronized with the exact 4001-style plot.
savefig(p, "sct_k5_mouse_projected_original_umap_cca")
cat("COMPLETE\n")
