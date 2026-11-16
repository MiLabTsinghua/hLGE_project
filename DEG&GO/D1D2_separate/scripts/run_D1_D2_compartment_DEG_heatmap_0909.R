#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(pheatmap)})

root <- "/home/cyf/LGE_review/hirechical_anno"
marker_dir <- "/home/cyf/Da_Mi/code/marker_summary"
out_root <- file.path(root, "compartment_DEG_heatmap_0909_max5000")
max_cells <- 5000
dir.create(out_root, recursive=TRUE, showWarnings=FALSE)

read_marker_set <- function(path) {
  x <- trimws(readLines(path, warn=FALSE))
  unique(trimws(unlist(strsplit(x[x != ""], ",", fixed=TRUE))))
}

row_zscore <- function(m, eps=1e-8) {
  mu <- rowMeans(m, na.rm=TRUE)
  sdv <- apply(m, 1, sd, na.rm=TRUE)
  sdv[is.na(sdv) | sdv < eps] <- 1
  z <- (m - mu) / sdv
  z[!is.finite(z)] <- 0
  z
}

plot_heatmap <- function(mat, out_png, anno_col=NULL, anno_row=NULL,
                         gaps_col=NULL, title=NULL, width=3000, height=2400,
                         fontsize_row=6) {
  mat <- row_zscore(mat)
  clip <- 2.5
  mat[mat > clip] <- clip
  mat[mat < -clip] <- -clip
  br <- seq(-clip, clip, length.out=101)
  cols <- colorRampPalette(c("#176BA0", "black", "#EE9A3A"))(100)
  png(out_png, width=width, height=height, res=220)
  pheatmap(mat, color=cols, breaks=br, scale="none", cluster_rows=FALSE,
           cluster_cols=FALSE, annotation_col=anno_col, annotation_row=anno_row,
           gaps_col=gaps_col, show_colnames=FALSE, show_rownames=TRUE,
           fontsize_row=fontsize_row, border_color=NA, main=title)
  dev.off()
}

run_one <- function(tag, infile, ident_col, ident1, ident2) {
  message("Loading ", tag)
  x <- readRDS(infile)
  stopifnot(all(c(ident_col, "sample", "gw") %in% colnames(x@meta.data)))
  DefaultAssay(x) <- "RNA"
  if (inherits(x[["RNA"]], "Assay5") && length(Layers(x[["RNA"]])) > 1) {
    x <- JoinLayers(x, assay="RNA")
  }
  x <- NormalizeData(x, verbose=FALSE)
  Idents(x) <- x[[ident_col, drop=TRUE]]
  stopifnot(all(c(ident1, ident2) %in% levels(Idents(x))))

  message(tag, ": FindMarkers")
  deg <- FindMarkers(x, ident.1=ident1, ident.2=ident2, assay="RNA", slot="data",
                     test.use="wilcox", min.pct=0.05, logfc.threshold=0.10)
  fc_col <- if ("avg_log2FC" %in% colnames(deg)) "avg_log2FC" else "avg_logFC"
  deg$gene <- rownames(deg)
  deg <- deg %>% arrange(p_val_adj, desc(abs(.data[[fc_col]])))
  write.csv(deg, file.path(out_root, paste0(tag, "_DEG_striosome_vs_matrix.csv")), row.names=FALSE)

  sig <- deg %>% filter(!is.na(p_val_adj), p_val_adj < 0.10)
  strio_set <- read_marker_set(file.path(marker_dir, "striosome_markers_specific.txt"))
  matrix_set <- read_marker_set(file.path(marker_dir, "matrix_markers_specific.txt"))
  strio_top <- sig %>% filter(.data[[fc_col]] > 0) %>% arrange(p_val_adj, desc(.data[[fc_col]])) %>% pull(gene) %>% unique() %>% head(200)
  matrix_top <- sig %>% filter(.data[[fc_col]] < 0) %>% arrange(p_val_adj, .data[[fc_col]]) %>% pull(gene) %>% unique() %>% head(200)
  features <- intersect(unique(c(strio_top, matrix_top)), rownames(x[["RNA"]]))
  expr_all <- GetAssayData(x, assay="RNA", layer="data")
  features <- intersect(features, rownames(expr_all))
  writeLines(features, file.path(out_root, paste0(tag, "_topDEG_features.txt")))
  write.table(data.frame(gene=features,
                         marker_type=ifelse(features %in% strio_set & features %in% matrix_set, "Both",
                           ifelse(features %in% strio_set, "Striosome marker",
                             ifelse(features %in% matrix_set, "Matrix marker", "Other DEG")))),
              file.path(out_root, paste0(tag, "_topDEG_marker_types.tsv")), sep="\t", quote=FALSE, row.names=FALSE)

  gene_type <- rep("Other DEG", length(features)); names(gene_type) <- features
  gene_type[features %in% strio_set] <- "Striosome marker"
  gene_type[features %in% matrix_set] <- "Matrix marker"
  both <- features[features %in% strio_set & features %in% matrix_set]
  gene_type[both] <- "Both"
  anno_row <- data.frame(marker=as.character(gene_type), row.names=features,
                         stringsAsFactors=FALSE)

  avg <- AverageExpression(x, assays="RNA", group.by=ident_col, slot="data", verbose=FALSE)$RNA
  avg <- avg[features, c(ident1, ident2), drop=FALSE]
  anno_col <- data.frame(compartment=factor(c(ident1, ident2), levels=c(ident1, ident2)))
  rownames(anno_col) <- c(ident1, ident2)
  plot_heatmap(avg, file.path(out_root, paste0(tag, "_heatmap_average_topDEG.png")),
               anno_col=anno_col, anno_row=anno_row, title=paste0(tag, " striosome vs matrix"),
               width=1400, height=max(1800, 25*nrow(avg)), fontsize_row=7)

  meta <- x@meta.data
  grp <- factor(meta[[ident_col]], levels=c(ident1, ident2))
  names(grp) <- rownames(meta)
  cells <- rownames(meta)[!is.na(grp)]
  cells <- cells[order(grp[cells])]
  set.seed(20260211)
  if (length(cells) > max_cells) {
    c1 <- cells[grp[cells] == ident1]; c2 <- cells[grp[cells] == ident2]
    n1 <- round(max_cells * length(c1) / (length(c1) + length(c2)))
    n1 <- min(length(c1), max(0, n1))
    n2 <- max_cells - n1
    if (n2 > length(c2)) {
      n2 <- length(c2)
      n1 <- min(length(c1), max_cells - n2)
    }
    cells <- c(sample(c1, n1), sample(c2, n2))
    cells <- cells[order(factor(grp[cells], levels=c(ident1, ident2)))]
  }
  cells <- intersect(cells, colnames(expr_all))
  cells <- cells[order(factor(grp[cells], levels=c(ident1, ident2)))]
  expr <- as.matrix(expr_all[features, cells, drop=FALSE])
  anno_cell <- data.frame(compartment=as.character(grp[cells]), row.names=cells,
                          stringsAsFactors=FALSE)
  n1 <- sum(anno_cell$compartment == ident1)
  percell_png <- file.path(out_root, paste0(tag, "_heatmap_perCell_topDEG.png"))
  percell_title <- paste0(tag, " top DEG per cell (max ", max_cells, " cells; proportional sampling)")
  percell_gap <- if(n1 > 0 && n1 < ncol(expr)) n1 else NULL
  tryCatch(
    plot_heatmap(expr, percell_png, anno_col=anno_cell, anno_row=anno_row,
                 gaps_col=percell_gap, title=percell_title,
                 width=4000, height=2600, fontsize_row=5),
    error=function(e) {
      message(tag, ": annotated per-cell heatmap failed; retrying without annotation bars: ", conditionMessage(e))
      plot_heatmap(expr, percell_png, anno_col=NULL, anno_row=NULL,
                   gaps_col=percell_gap, title=percell_title,
                   width=4000, height=2600, fontsize_row=5)
    })
  writeLines(c(paste0("Input: ", infile), paste0("Cells: ", ncol(x)),
    paste0("Group column: ", ident_col), paste0("Comparison: ", ident1, " vs ", ident2),
    "FindMarkers: Wilcoxon; min.pct=0.05; logfc.threshold=0.10; p_val_adj<0.10",
    paste0("Heatmap features: up to 200 significant genes per direction; max cells=", max_cells,
           "; per-cell sampling preserves the original group proportions"),
    "Expression: RNA data slot; row-wise z-score; clip +/-2.5",
    paste0("Per-cell heatmap cells: ", ncol(expr))), file.path(out_root, paste0(tag, "_README.txt")))
  message(tag, ": done; DEG=", nrow(deg), "; heatmap features=", length(features))
}

run_one("D1", file.path(root,"08_D1_MSN_annotation/D1_MSN_0901.rds"), "D12_anno_v1", "D1 striosome", "D1 matrix")
run_one("D2", file.path(root,"09_D2_MSN_annotation/D2_MSN_0901.rds"), "D12_anno_v1", "D2 striosome", "D2 matrix")
message("All D1/D2 compartment DEG and heatmaps completed")
