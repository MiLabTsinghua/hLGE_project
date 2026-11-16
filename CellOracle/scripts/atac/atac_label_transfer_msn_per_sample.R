#!/usr/bin/env Rscript
# Identify MSN cells independently in each ATAC sample. Merge only after MSN selection.

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(rtracklayer)
  library(GenomicRanges)
  library(ggplot2)
})

set.seed(42)
project <- normalizePath(Sys.getenv("LGE_PROJECT_ROOT"), mustWork = TRUE)
atac_root <- file.path(project, "in-silico_pertubation", "ATAC", "cellranger_atac")
out_dir <- file.path(project, "in-silico_pertubation", "ATAC", "MSN_label_transfer_per_sample")
compat_dir <- file.path(project, "in-silico_pertubation", "ATAC", "MSN_label_transfer", "input_compat")
l1_rdata <- file.path(project, "annotation", "L1", "L1_filtered_merged.rdata")
l2_rds <- file.path(project, "annotation", "L2", "remove_other_GE", "IN_MSN_final_clustered.rds")
gtf_path <- file.path(project, "in-silico_pertubation", "ATAC", "reference",
                      "refdata-cellranger-arc-GRCh38-2024-A", "genes", "genes.gtf.gz")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

samples <- c(GW12 = "GW12_LGE")
score_cutoff <- 0.50

first_column <- function(object, candidates) {
  hit <- intersect(candidates, colnames(object[[]]))
  if (!length(hit)) stop("Missing metadata field: ", paste(candidates, collapse = ", "))
  hit[[1]]
}

balanced_cells <- function(object, label, maximum_per_label) {
  split_cells <- split(colnames(object), object[[label]][, 1])
  unlist(lapply(split_cells, function(cells) sample(cells, min(length(cells), maximum_per_label))), use.names = FALSE)
}

add_predictions <- function(query, anchors, labels, prefix) {
  pred <- as.data.frame(TransferData(
    anchorset = anchors, refdata = labels, weight.reduction = query[["lsi"]],
    dims = 2:min(30, ncol(Embeddings(query, "lsi")))
  ))
  score_columns <- setdiff(colnames(pred), c("predicted.id", "prediction.score.max"))
  pred$prediction.score.margin <- if (length(score_columns) > 1) {
    top2 <- t(apply(as.matrix(pred[, score_columns, drop = FALSE]), 1, sort, decreasing = TRUE))
    top2[, 1] - top2[, 2]
  } else NA_real_
  colnames(pred) <- paste0(prefix, "_", colnames(pred))
  AddMetaData(query, pred)
}

read_atac <- function(sample_id, run_id, annotation) {
  outs <- file.path(atac_root, run_id, "outs")
  counts <- Read10X_h5(file.path(outs, "filtered_peak_bc_matrix.h5"))
  if (is.list(counts)) counts <- counts[[1]]
  fragments <- file.path(compat_dir, paste0(sample_id, ".fragments.signac.tsv.gz"))
  if (!file.exists(fragments) || !file.exists(paste0(fragments, ".tbi"))) {
    stop("Missing prebuilt Signac-compatible fragments: ", fragments)
  }
  assay <- CreateChromatinAssay(counts = counts, sep = c(":", "-"), fragments = fragments,
                                annotation = annotation, min.cells = 1, min.features = 1)
  object <- CreateSeuratObject(assay, assay = "ATAC", project = sample_id)
  object$sample <- sample_id
  object$barcode_original <- colnames(object)
  object
}

cat("Loading annotation and RNA references\n")
annotation <- rtracklayer::import(gtf_path)
annotation <- annotation[annotation$type == "gene"]
if (!"gene_name" %in% colnames(mcols(annotation))) annotation$gene_name <- annotation$gene_id
if (!"gene_biotype" %in% colnames(mcols(annotation))) annotation$gene_biotype <- annotation$gene_type

load(l1_rdata)
if (!exists("merged")) stop("Expected object named merged in ", l1_rdata)
ref_l1 <- merged
rm(merged)
DefaultAssay(ref_l1) <- "RNA"
l1_col <- first_column(ref_l1, c("L1_annotated", "L1_unified", "celltype_all"))
ref_l1$transfer_L1 <- as.character(ref_l1[[l1_col]][, 1])
ref_l1 <- subset(ref_l1, cells = colnames(ref_l1)[!is.na(ref_l1$transfer_L1) & ref_l1$transfer_L1 != "NA"])
ref_l1 <- subset(ref_l1, cells = balanced_cells(ref_l1, "transfer_L1", 2500))
ref_l1 <- NormalizeData(ref_l1, verbose = FALSE)
ref_l1 <- FindVariableFeatures(ref_l1, nfeatures = 3000, verbose = FALSE)

ref_l2 <- readRDS(l2_rds)
DefaultAssay(ref_l2) <- "RNA"
l2_col <- first_column(ref_l2, c("L2_unified", "LGE_type"))
ref_l2$transfer_L2 <- as.character(ref_l2[[l2_col]][, 1])
ref_l2 <- subset(ref_l2, cells = colnames(ref_l2)[ref_l2$transfer_L2 %in% c("MSN", "IN")])
ref_l2 <- subset(ref_l2, cells = balanced_cells(ref_l2, "transfer_L2", 5000))
ref_l2 <- NormalizeData(ref_l2, verbose = FALSE)
ref_l2 <- FindVariableFeatures(ref_l2, nfeatures = 3000, verbose = FALSE)

for (sample_id in names(samples)) {
  cat("\nProcessing ", sample_id, "\n", sep = "")
  atac <- read_atac(sample_id, samples[[sample_id]], annotation)
  atac <- RunTFIDF(atac)
  atac <- FindTopFeatures(atac, min.cutoff = "q0")
  atac <- RunSVD(atac, reduction.name = "lsi")
  atac <- RunUMAP(atac, reduction = "lsi", dims = 2:min(30, ncol(Embeddings(atac, "lsi"))),
                  reduction.name = "umap")
  activity <- GeneActivity(atac, extend.upstream = 2000, extend.downstream = 0)
  atac[["ACTIVITY"]] <- CreateAssayObject(counts = activity)
  atac <- NormalizeData(atac, assay = "ACTIVITY", normalization.method = "LogNormalize",
                        scale.factor = 10000, verbose = FALSE)

  cat("  L1 LGE gate\n")
  l1_features <- intersect(VariableFeatures(ref_l1), rownames(atac[["ACTIVITY"]]))
  l1_anchors <- FindTransferAnchors(reference = ref_l1, query = atac,
                                    reference.assay = "RNA", query.assay = "ACTIVITY",
                                    reduction = "cca", features = l1_features)
  atac <- add_predictions(atac, l1_anchors, ref_l1$transfer_L1, "L1")

  cat("  L2 MSN/IN decision\n")
  l2_features <- intersect(VariableFeatures(ref_l2), rownames(atac[["ACTIVITY"]]))
  l2_anchors <- FindTransferAnchors(reference = ref_l2, query = atac,
                                    reference.assay = "RNA", query.assay = "ACTIVITY",
                                    reduction = "cca", features = l2_features)
  atac <- add_predictions(atac, l2_anchors, ref_l2$transfer_L2, "L2")
  atac$MSN_high_confidence <- atac$L1_predicted.id == "LGE_derived_Neuron" &
    atac$L1_prediction.score.max >= score_cutoff &
    atac$L2_predicted.id == "MSN" & atac$L2_prediction.score.max >= score_cutoff

  metadata <- atac[[]]
  metadata$cell <- rownames(metadata)
  write.csv(metadata, file.path(out_dir, paste0(sample_id, "_all_cells_label_transfer.csv")), row.names = FALSE)
  write.table(metadata[metadata$MSN_high_confidence, ],
              file.path(out_dir, paste0(sample_id, "_MSN_high_confidence_barcodes.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  ggsave(file.path(out_dir, paste0(sample_id, "_label_transfer.pdf")),
         DimPlot(atac, group.by = "MSN_high_confidence", reduction = "umap") +
           ggtitle(paste0(sample_id, " high-confidence MSN")), width = 8, height = 7)
  saveRDS(subset(atac, subset = MSN_high_confidence),
          file.path(out_dir, paste0(sample_id, "_MSN_high_confidence.rds")))
  cat("  High-confidence MSN: ", sum(atac$MSN_high_confidence), "/", ncol(atac), "\n", sep = "")
  rm(atac, activity, l1_anchors, l2_anchors)
  gc()
}
