experiment_lib <- "/home/cyf/LGE_review/hirechical_anno/pooled_striosome_matrix_DEG_GO_20261030/Rlib"
.libPaths(c(experiment_lib, .libPaths()))
suppressPackageStartupMessages(library(Seurat))
future::plan("sequential")

input <- "/home/cyf/LGE_review/hirechical_anno/final_version_0923/MSN_annotated_0923.rds"
out <- "/home/cyf/LGE_review/hirechical_anno/pooled_striosome_matrix_DEG_GO_20261030"
dir.create(file.path(out, "results"), recursive=TRUE, showWarnings=FALSE)

obj <- readRDS(input)
label_col <- "MSN_anno_strio_matrix_preMSN"
stopifnot(label_col %in% colnames(obj[[]]))
labels <- c("D1 striosome", "D2 striosome", "D1 matrix", "D2 matrix")
obj <- subset(obj, subset = MSN_anno_strio_matrix_preMSN %in% labels)
obj$compartment <- ifelse(grepl("striosome$", obj[[label_col]][,1]), "striosome", "matrix")
obj$D1_D2_compartment <- paste0(ifelse(grepl("^D1", obj[[label_col]][,1]), "D1", "D2"), "_", obj$compartment)
DefaultAssay(obj) <- "RNA"
obj[["SCT"]] <- NULL
obj[["integrated"]] <- NULL
obj <- NormalizeData(obj, verbose=FALSE)

counts <- as.data.frame(table(sample=obj$sample, gw=obj$gw, class=obj[[label_col]][,1]),
                        stringsAsFactors=FALSE)
write.csv(counts, file.path(out, "results", "cell_counts_by_sample_age_class.csv"), row.names=FALSE, quote=FALSE)
write.csv(as.data.frame(table(class=obj[[label_col]][,1], compartment=obj$compartment)),
          file.path(out, "results", "cell_counts_by_class_and_compartment.csv"), row.names=FALSE, quote=FALSE)

Idents(obj) <- "compartment"
deg <- FindMarkers(obj, ident.1="striosome", ident.2="matrix", assay="RNA", slot="data",
                   test.use="wilcox", logfc.threshold=0, min.pct=0.1, verbose=FALSE)
deg$gene <- rownames(deg)
fc_col <- if ("avg_log2FC" %in% colnames(deg)) "avg_log2FC" else "avg_logFC"
deg <- deg[order(deg$p_val_adj, -abs(deg[[fc_col]])), c("gene", setdiff(colnames(deg), "gene")), drop=FALSE]
write.csv(deg, file.path(out, "results", "pooled_striosome_vs_matrix_DEG_all.csv"), row.names=FALSE, quote=FALSE)
sig <- deg[!is.na(deg$p_val_adj) & deg$p_val_adj < 0.05 & abs(deg[[fc_col]]) >= 0.25, , drop=FALSE]
write.csv(sig, file.path(out, "results", "pooled_striosome_vs_matrix_DEG_FDR05_absLog2FC025.csv"), row.names=FALSE, quote=FALSE)
write.csv(head(deg[deg[[fc_col]] > 0, , drop=FALSE], 100), file.path(out, "results", "top100_striosome_up.csv"), row.names=FALSE, quote=FALSE)
write.csv(head(deg[deg[[fc_col]] < 0, , drop=FALSE], 100), file.path(out, "results", "top100_matrix_up.csv"), row.names=FALSE, quote=FALSE)
summary <- data.frame(
  input_rds=input, label_column=label_col, cells=ncol(obj), genes_tested=nrow(deg),
  striosome_cells=sum(obj$compartment == "striosome"), matrix_cells=sum(obj$compartment == "matrix"),
  striosome_up_FDR05_absLog2FC025=sum(sig[[fc_col]] >= 0.25),
  matrix_up_FDR05_absLog2FC025=sum(sig[[fc_col]] <= -0.25),
  stringsAsFactors=FALSE
)
write.csv(summary, file.path(out, "results", "DEG_summary.csv"), row.names=FALSE, quote=FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "results", "sessionInfo.txt"))
cat("Completed pooled terminal MSN DEG; output:", out, "\n")
