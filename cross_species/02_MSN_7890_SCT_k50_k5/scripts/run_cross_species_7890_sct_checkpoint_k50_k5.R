#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(dplyr)})
options(future.globals.maxSize = 8 * 1024^3)
future::plan("sequential")

set.seed(20260924)
base <- "/home/cyf/LGE_review/basic_pipeline/05_cross_species_umap_projection_seurat_subsetLGENeuron_mouse_7890_20260924"
root <- file.path(base, "sct_k_anchor50_kweight5")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
for (d in c("results", "objects", "figures", "logs")) dir.create(file.path(root, d), showWarnings = FALSE)

lf <- file(file.path(root, "logs", "run.log"), "wt")
sink(lf, split = TRUE); sink(lf, type = "message", append = TRUE)
on.exit({sink(type = "output"); sink(type = "message"); close(lf)}, add = TRUE)

human_sct_path <- file.path(base, "objects", "human_sct_checkpoint.rds")
mouse_sct_path <- file.path(base, "objects", "mouse_sct_checkpoint.rds")
human_pca_path <- file.path(base, "objects", "human_sct_pca_checkpoint.rds")
features_path <- file.path(base, "objects", "sct_transfer_features.rds")

if (file.exists(human_sct_path) && file.exists(mouse_sct_path)) {
  cat("Loading existing SCT checkpoints...\n")
  human <- readRDS(human_sct_path)
  mouse <- readRDS(mouse_sct_path)
} else {
  human0 <- readRDS(file.path(base, "objects", "human_reference_original_umap_cca.rds"))
  mouse0 <- readRDS(file.path(base, "objects", "mouse_transferred_original_umap_cca.rds"))
  cat("Running SCTransform on human reference...\n")
  human <- SCTransform(human0, assay = "RNA", new.assay.name = "SCT",
                       variable.features.n = 3000, return.only.var.genes = FALSE,
                       vst.flavor = "v2", verbose = TRUE)
  saveRDS(human, human_sct_path)
  cat("Saved:", human_sct_path, "\n")
  cat("Running SCTransform on mouse query...\n")
  mouse <- SCTransform(mouse0, assay = "RNA", new.assay.name = "SCT",
                       variable.features.n = 3000, return.only.var.genes = FALSE,
                       vst.flavor = "v2", verbose = TRUE)
  saveRDS(mouse, mouse_sct_path)
  cat("Saved:", mouse_sct_path, "\n")
}

coord <- Embeddings(human, "umap_cca")
colnames(coord) <- c("UMAP_1", "UMAP_2")
common <- intersect(rownames(human), rownames(mouse))
markers <- intersect(c("DACH1", "PDYN", "RXRG", "ID4", "DRD1", "DRD2", "ADORA2A",
                       "PENK", "TAC1", "FOXP1", "FOXP2", "BCL11B", "EBF1", "ISL1",
                       "SIX3", "GSX2", "PAX6", "MEIS2", "ZNF503"), common)

if (file.exists(features_path)) {
  transfer_features <- readRDS(features_path)
} else {
  transfer_features <- SelectIntegrationFeatures(list(human, mouse), nfeatures = 3000)
  transfer_features <- intersect(unique(c(transfer_features, markers)), common)
  saveRDS(transfer_features, features_path)
}
cat("SCT transfer features:", length(transfer_features), "\n")

if (file.exists(human_pca_path)) {
  cat("Loading existing SCT PCA checkpoint...\n")
  human <- readRDS(human_pca_path)
} else {
  human <- RunPCA(human, assay = "SCT", features = transfer_features, npcs = 50, verbose = TRUE)
  saveRDS(human, human_pca_path)
  cat("Saved:", human_pca_path, "\n")
}

anchors <- FindTransferAnchors(
  reference = human, query = mouse,
  normalization.method = "SCT", reference.assay = "SCT", query.assay = "SCT",
  features = transfer_features, reference.reduction = "pca", dims = 1:30,
  k.anchor = 50, k.filter = NA, k.score = 30, verbose = TRUE
)
cat("Anchors:", nrow(anchors@anchors), "\n")

pred <- TransferData(anchorset = anchors, refdata = human$human_label,
                     dims = 1:30, k.weight = 5, verbose = TRUE)
mouse$anchor_predicted_human_label_sct_k5 <- as.character(pred$predicted.id)
mouse$anchor_prediction_score_sct_k5 <- pred$prediction.score.max

coord_obj <- TransferData(anchorset = anchors, refdata = t(coord), dims = 1:30,
                          k.weight = 5, verbose = TRUE)
mu <- as.data.frame(t(as.matrix(GetAssayData(coord_obj, layer = "data"))))
colnames(mu)[1:2] <- c("UMAP_1", "UMAP_2")
mu$cell <- rownames(mu); mu$label <- mouse$anchor_predicted_human_label_sct_k5
mu$score <- mouse$anchor_prediction_score_sct_k5; mu$species <- "mouse"
hu <- as.data.frame(coord); hu$cell <- rownames(hu); hu$label <- human$human_label; hu$species <- "human"

expected <- c("D1 matrix", "D1 striosome", "D2 matrix", "D2 striosome",
              "D1 D2 Hybrid", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3")
counts <- as.data.frame(table(factor(mu$label, levels = expected)))
colnames(counts) <- c("label", "n")
counts$normalization <- "SCT"; counts$k_anchor <- 50L; counts$k_weight <- 5L
write.table(counts, file.path(root, "results", "sct_k_anchor50_kweight5_label_counts.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

summary <- data.frame(normalization = "SCT", k_anchor = 50L, k_filter = NA,
                      k_score = 30L, k_weight = 5L, anchors = nrow(anchors@anchors),
                      cells = nrow(mu), mean_score = mean(mu$score, na.rm = TRUE),
                      median_score = median(mu$score, na.rm = TRUE),
                      min_score = min(mu$score, na.rm = TRUE))
write.table(summary, file.path(root, "results", "sct_k_anchor50_kweight5_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(mu, file.path(root, "results", "sct_k_anchor50_kweight5_projection_coordinates.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
pred_df <- as.data.frame(pred); pred_df$cell_id <- rownames(pred_df)
write.table(pred_df, file.path(root, "results", "sct_k_anchor50_kweight5_prediction_scores.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
saveRDS(human, file.path(root, "objects", "human_sct_reference_k5.rds"))
saveRDS(mouse, file.path(root, "objects", "mouse_sct_transferred_k5.rds"))

cols <- c("D1 matrix" = "#3B82F6", "D1 striosome" = "#60A5FA",
          "D2 matrix" = "#EF4444", "D2 striosome" = "#F97316",
          "D1 D2 Hybrid" = "#8B5CF6", "Pre MSN 1" = "#10B981",
          "Pre MSN 2" = "#14B8A6", "Pre MSN 3" = "#A3A3A3")
ggsave(file.path(root, "figures", "sct_k5_mouse_projected_original_umap_cca.png"),
       ggplot() + geom_point(data = hu, aes(UMAP_1, UMAP_2), color = "grey88", size = .2, alpha = .35) +
       geom_point(data = mu, aes(UMAP_1, UMAP_2, color = label), size = .35, alpha = .85) +
       scale_color_manual(values = cols, drop = FALSE) + theme_classic() +
       labs(title = "7890-cell mouse projected to original human umap_cca (SCT, k.weight=5)", color = "Transferred label"),
       width = 10, height = 7, dpi = 180)
ggsave(file.path(root, "figures", "sct_k5_mouse_prediction_score_umap.png"),
       ggplot(mu, aes(UMAP_1, UMAP_2, color = score)) + geom_point(size = .35, alpha = .85) +
       scale_color_viridis_c(name = "Score") + theme_classic() +
       labs(title = "SCT prediction score on original human umap_cca (k.weight=5)"),
       width = 8, height = 7, dpi = 180)

writeLines(capture.output(sessionInfo()), file.path(root, "logs", "sessionInfo.txt"))
cat("COMPLETE\n")
