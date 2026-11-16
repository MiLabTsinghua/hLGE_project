#!/usr/bin/env Rscript

# Preserve the existing GW12 MSN barcodes and add high-confidence IPCs
# selected from the same GW12 ATAC dataset using the merged RNA reference.

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(rtracklayer)
  library(GenomicRanges); library(Matrix); library(future); library(ggplot2)
})
future::plan("sequential")
set.seed(42)

project <- normalizePath(Sys.getenv("LGE_PROJECT_ROOT"), mustWork = TRUE)
atac_root <- file.path(project, "in-silico_pertubation", "ATAC")
run_dir <- file.path(atac_root, "cellranger_atac", "GW12_LGE", "outs")
transfer_dir <- file.path(atac_root, "MSN_label_transfer_per_sample")
compat_dir <- file.path(atac_root, "MSN_label_transfer", "input_compat")
reference_rds <- file.path(project, "hirechical_anno", "final_version_0923",
                           "MSN_annotation_0923_plus_IPC_0928.rds")
final_dir <- file.path(atac_root, "IPC_MSN_GW12_only")
out_dir <- paste0(final_dir, ".incomplete")
score_cutoff <- 0.50

if (dir.exists(final_dir) || dir.exists(out_dir))
  stop("Refusing to overwrite existing output/staging directory: ", final_dir)
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
sink(file.path(out_dir, "selection.log"), split=TRUE)

prior <- read.csv(file.path(transfer_dir, "GW12_all_cells_label_transfer.csv"),
                  check.names=FALSE, stringsAsFactors=FALSE)
msn_tbl <- read.delim(file.path(transfer_dir, "GW12_MSN_high_confidence_barcodes.tsv"),
                      check.names=FALSE, stringsAsFactors=FALSE)
stopifnot(all(c("cell","L1_predicted.id","L1_prediction.score.max") %in% names(prior)),
          "barcode_original" %in% names(msn_tbl), !anyDuplicated(prior$cell))
msn_cells <- unique(as.character(msn_tbl$barcode_original))
if (length(msn_cells) != nrow(msn_tbl) || !all(msn_cells %in% prior$cell))
  stop("Existing MSN barcode set is inconsistent with the GW12 transfer table")

gate <- prior$L1_predicted.id == "Progenitor" &
  prior$L1_prediction.score.max >= score_cutoff
candidate_cells <- setdiff(prior$cell[!is.na(gate) & gate], msn_cells)
cat("GW12 cells:", nrow(prior), "; preserved MSN:", length(msn_cells),
    "; L1 Progenitor gate:", sum(gate, na.rm=TRUE),
    "; IPC/MSN transfer candidates:", length(candidate_cells), "\n")
if (!length(candidate_cells)) stop("No candidates passed the L1 Progenitor gate")

reference <- readRDS(reference_rds)
if (!inherits(reference, "Seurat") || !"combined_source" %in% names(reference[[]]))
  stop("Invalid combined IPC/MSN RNA reference")
DefaultAssay(reference) <- "RNA"
reference$transfer_source <- as.character(reference$combined_source)
reference <- subset(reference, cells=colnames(reference)[reference$transfer_source %in% c("IPC","MSN")])
if (!setequal(unique(reference$transfer_source), c("IPC","MSN")))
  stop("Reference must contain IPC and MSN")
rna_layers <- Layers(reference[["RNA"]])
if (length(grep("^counts", rna_layers)) > 1L || length(grep("^data", rna_layers)) > 1L)
  reference <- JoinLayers(reference, assay="RNA")
set.seed(42)
ref_cells <- unlist(lapply(split(colnames(reference), reference$transfer_source), function(z)
  sample(z, min(length(z), 5000L))), use.names=FALSE)
reference <- subset(reference, cells=ref_cells)
reference <- NormalizeData(reference, assay="RNA", normalization.method="LogNormalize",
                           scale.factor=10000, verbose=FALSE)
reference <- FindVariableFeatures(reference, assay="RNA", nfeatures=3000, verbose=FALSE)
cat("Reference cells by label:\n"); print(table(reference$transfer_source))

gtf <- file.path(atac_root, "reference", "refdata-cellranger-arc-GRCh38-2024-A",
                 "genes", "genes.gtf.gz")
annotation <- rtracklayer::import(gtf)
annotation <- annotation[annotation$type=="gene"]
if (!"gene_name" %in% colnames(mcols(annotation))) annotation$gene_name <- annotation$gene_id
if (!"gene_biotype" %in% colnames(mcols(annotation))) annotation$gene_biotype <- annotation$gene_type
counts <- Read10X_h5(file.path(run_dir, "filtered_peak_bc_matrix.h5"))
if (is.list(counts)) counts <- counts[[1L]]
if (ncol(counts)!=nrow(prior) || !setequal(colnames(counts), prior$cell))
  stop("ATAC matrix barcodes do not match existing GW12 transfer table")
counts <- counts[, match(prior$cell, colnames(counts)), drop=FALSE]
if (!all(candidate_cells %in% colnames(counts))) stop("Candidate barcodes absent from ATAC matrix")
fragments <- file.path(compat_dir, "GW12.fragments.signac.tsv.gz")
if (!file.exists(fragments) || !file.exists(paste0(fragments,".tbi")))
  stop("Missing Signac-compatible GW12 fragments")
assay <- CreateChromatinAssay(counts=counts, sep=c(":","-"), fragments=fragments,
                              annotation=annotation, min.cells=1, min.features=1)
atac <- CreateSeuratObject(assay, assay="ATAC", project="GW12")
atac$sample <- "GW12"; atac$barcode_original <- colnames(atac)
atac <- RunTFIDF(atac, verbose=FALSE)
atac <- FindTopFeatures(atac, min.cutoff="q0")
atac <- RunSVD(atac, reduction.name="lsi", verbose=FALSE)
dims_use <- 2:min(30, ncol(Embeddings(atac,"lsi")))
atac <- RunUMAP(atac, reduction="lsi", dims=dims_use, reduction.name="umap", verbose=FALSE)
query <- subset(atac, cells=candidate_cells)
activity <- GeneActivity(query, extend.upstream=2000, extend.downstream=0)
query[["ACTIVITY"]] <- CreateAssayObject(counts=activity)
query <- NormalizeData(query, assay="ACTIVITY", normalization.method="LogNormalize",
                       scale.factor=10000, verbose=FALSE)
features <- intersect(VariableFeatures(reference), rownames(query[["ACTIVITY"]]))
if (length(features)<500) stop("Too few shared variable features: ", length(features))
anchors <- FindTransferAnchors(reference=reference, query=query,
  reference.assay="RNA", query.assay="ACTIVITY", reduction="cca", features=features,
  verbose=TRUE)
pred <- as.data.frame(TransferData(anchorset=anchors, refdata=reference$transfer_source,
  weight.reduction=query[["lsi"]], dims=dims_use, verbose=TRUE))
if (nrow(pred)!=length(candidate_cells) || !all(rownames(pred) %in% candidate_cells))
  stop("IPC/MSN transfer returned an incomplete or unexpected cell set")
pred$prediction.score.margin <- NA_real_
score_cols <- setdiff(names(pred), c("predicted.id","prediction.score.max"))
if (length(score_cols)>=2L) {
  top2 <- t(apply(as.matrix(pred[,score_cols,drop=FALSE]),1,sort,decreasing=TRUE))
  pred$prediction.score.margin <- top2[,1]-top2[,2]
}
pred$cell <- rownames(pred)
pred$L1_prediction.score.max <- prior$L1_prediction.score.max[match(pred$cell,prior$cell)]
pred$IPC_high_confidence <- pred$predicted.id=="IPC" &
  pred$prediction.score.max>=score_cutoff
ipc_cells <- pred$cell[!is.na(pred$IPC_high_confidence) & pred$IPC_high_confidence]
if (length(intersect(msn_cells,ipc_cells))) stop("New IPC calls overlap preserved MSN barcodes")

atac$IPC_predicted.id <- NA_character_
atac$IPC_prediction.score.max <- NA_real_
atac@meta.data[pred$cell,"IPC_predicted.id"] <- as.character(pred$predicted.id)
atac@meta.data[pred$cell,"IPC_prediction.score.max"] <- pred$prediction.score.max
atac$IPC_MSN_group <- "Other"
atac@meta.data[msn_cells,"IPC_MSN_group"] <- "Existing MSN"
atac@meta.data[ipc_cells,"IPC_MSN_group"] <- "New IPC"
selected <- c(msn_cells,ipc_cells)
if (anyDuplicated(selected)) stop("Combined barcodes are not unique")

meta <- atac[[]]; meta$cell <- rownames(meta)
write.csv(meta,file.path(out_dir,"GW12_all_cells_IPC_MSN_label_transfer.csv"),row.names=FALSE)
write.csv(pred,file.path(out_dir,"GW12_L1_Progenitor_candidates_IPC_MSN_predictions.csv"),row.names=FALSE)
selected_meta <- meta[match(selected,meta$cell),,drop=FALSE]
write.table(selected_meta,file.path(out_dir,"GW12_IPC_MSN_high_confidence_barcodes.tsv"),
  sep="\t",quote=FALSE,row.names=FALSE)
cat("Predicted candidate labels by score cutoff:\n")
print(addmargins(table(pred$predicted.id,pred$prediction.score.max>=score_cutoff)))
cat("Preserved MSN:",length(msn_cells),"; new IPC:",length(ipc_cells),
    "; combined:",length(selected),"\n")

xy <- as.data.frame(Embeddings(atac,"umap")[,1:2,drop=FALSE])
names(xy) <- c("UMAP_1","UMAP_2")
xy$group <- atac@meta.data[rownames(xy),"IPC_MSN_group"]
p <- ggplot(xy,aes(UMAP_1,UMAP_2)) +
  geom_point(data=xy[xy$group=="Other",],color="#D9D9D9",size=.35,alpha=.35) +
  geom_point(data=xy[xy$group=="Existing MSN",],color="#2C7FB8",size=.7) +
  geom_point(data=xy[xy$group=="New IPC",],color="#E69F00",size=.7) +
  coord_equal() + theme_classic(base_size=13) +
  labs(title="GW12 ATAC: preserved MSN + newly selected IPC",
       subtitle=paste0("MSN n=",length(msn_cells),"; new IPC n=",length(ipc_cells)),
       x="UMAP_1",y="UMAP_2")
ggsave(file.path(out_dir,"GW12_IPC_MSN_selection_umap.pdf"),p,width=8,height=7)
ggsave(file.path(out_dir,"GW12_IPC_MSN_selection_umap.png"),p,width=8,height=7,dpi=300)
saveRDS(subset(atac,cells=selected),
        file.path(out_dir,"GW12_IPC_MSN_high_confidence.rds"),compress=TRUE)

peaks <- read.delim(file.path(run_dir,"filtered_peak_bc_matrix","peaks.bed"),
  header=FALSE,sep="\t",stringsAsFactors=FALSE)
if (nrow(counts)!=nrow(peaks)) stop("ATAC matrix/peak BED row mismatch")
names(peaks)[1:3] <- c("chr","bp1","bp2")
m <- counts[,match(selected,colnames(counts)),drop=FALSE]
keep <- peaks$chr %in% c(paste0("chr",1:22),"chrX","chrY") &
  Matrix::rowSums(m>0)>=10
m <- m[keep,,drop=FALSE]; peaks <- peaks[keep,,drop=FALSE]
rownames(m) <- make.unique(paste(peaks$chr,peaks$bp1,peaks$bp2,sep="_"))
colnames(m) <- selected
matrix_dir <- file.path(out_dir,"filtered_peak_bc_matrix")
dir.create(matrix_dir,showWarnings=FALSE)
Matrix::writeMM(m,file.path(matrix_dir,"matrix.mtx"))
write.table(selected,file.path(matrix_dir,"barcodes.tsv"),quote=FALSE,
  row.names=FALSE,col.names=FALSE)
write.table(peaks[,1:3],file.path(out_dir,"peaks.bed"),sep="\t",quote=FALSE,
  row.names=FALSE,col.names=FALSE)
if (system2("gzip",c("-f",file.path(matrix_dir,"matrix.mtx")))!=0 ||
    system2("gzip",c("-f",file.path(matrix_dir,"barcodes.tsv")))!=0)
  stop("Failed to compress exported ATAC matrix")
summary <- data.frame(
  metric=c("GW12_filtered_ATAC_total","preserved_existing_MSN","L1_Progenitor_score_ge_0.5",
    "IPC_MSN_classifier_candidates","new_IPC_prediction_score_ge_0.5","combined_IPC_MSN_total",
    "retained_peak_count"),
  value=c(ncol(counts),length(msn_cells),sum(gate,na.rm=TRUE),length(candidate_cells),
    length(ipc_cells),length(selected),nrow(m)))
write.table(summary,file.path(out_dir,"selection_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out_dir,"sessionInfo.txt"))
cat("Exported peak matrix:",nrow(m)," peaks x ",ncol(m)," cells\n",sep="")
cat("Completed successfully.\n")
sink()
if (!file.rename(out_dir, final_dir)) stop("Could not finalize output directory: ", final_dir)
cat("Final output:", final_dir, "\n")

