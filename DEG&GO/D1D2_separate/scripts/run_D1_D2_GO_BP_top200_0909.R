#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

root <- "/home/cyf/LGE_review/hirechical_anno"
deg_root <- file.path(root, "compartment_DEG_heatmap_0909_max5000")
out_root <- file.path(root, "compartment_DEG_GO_BP_0909")
dir.create(out_root, recursive=TRUE, showWarnings=FALSE)
TOP_N <- 200

symbol_to_entrez <- function(symbols) {
  symbols <- unique(na.omit(symbols))
  if (!length(symbols)) return(data.frame(SYMBOL=character(), ENTREZID=character()))
  z <- suppressMessages(bitr(symbols, fromType="SYMBOL", toType="ENTREZID",
                             OrgDb=org.Hs.eg.db, drop=FALSE))
  z <- z[!is.na(z$ENTREZID), , drop=FALSE]
  z[!duplicated(z$ENTREZID), , drop=FALSE]
}

get_universe <- function(infile, min_cells=20) {
  x <- readRDS(infile)
  DefaultAssay(x) <- "RNA"
  counts <- GetAssayData(x, assay="RNA", layer="counts")
  symbols <- rownames(counts)[Matrix::rowSums(counts > 0) >= min_cells]
  map <- symbol_to_entrez(symbols)
  list(object=x, map=map, expressed_symbols=symbols)
}

pick_top200 <- function(deg, direction, n=TOP_N) {
  fc_col <- if ("avg_log2FC" %in% colnames(deg)) "avg_log2FC" else "avg_logFC"
  deg <- deg[!is.na(deg$p_val_adj) & deg$p_val_adj < 0.10, , drop=FALSE]
  deg$gene <- as.character(deg$gene)
  if (direction == "striosome") {
    z <- deg[deg[[fc_col]] > 0, , drop=FALSE]
    z <- z[order(z$p_val_adj, -z[[fc_col]]), , drop=FALSE]
  } else {
    z <- deg[deg[[fc_col]] < 0, , drop=FALSE]
    z <- z[order(z$p_val_adj, z[[fc_col]]), , drop=FALSE]
  }
  head(z, n)
}

run_go <- function(tag, genes, universe_map) {
  gene_map <- symbol_to_entrez(genes)
  write.table(gene_map, file.path(out_root, paste0(tag, "_top200_SYMBOL_to_ENTREZ.tsv")),
              sep="\t", quote=FALSE, row.names=FALSE)
  writeLines(genes, file.path(out_root, paste0(tag, "_top200_genes.txt")))
  message(tag, ": top genes=", length(genes), "; mapped ENTREZ=", nrow(gene_map))
  if (nrow(gene_map) < 10) return(NULL)

  ego <- enrichGO(
    gene=unique(gene_map$ENTREZID),
    universe=unique(universe_map$ENTREZID),
    OrgDb=org.Hs.eg.db, keyType="ENTREZID", ont="BP",
    pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.20,
    minGSSize=10, maxGSSize=500, readable=TRUE
  )
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    writeLines("No significant GO:BP terms under pvalueCutoff=0.05 and qvalueCutoff=0.20.",
               file.path(out_root, paste0(tag, "_GO_BP_no_significant_terms.txt")))
    return(NULL)
  }
  tab <- as.data.frame(ego)
  write.csv(tab, file.path(out_root, paste0(tag, "_GO_BP.csv")), row.names=FALSE)
  saveRDS(ego, file.path(out_root, paste0(tag, "_GO_BP.rds")))

  p <- dotplot(ego, showCategory=min(20, nrow(tab))) +
    ggtitle(paste0(tag, " GO:BP")) +
    theme(plot.title=element_text(hjust=0.5, face="bold"))
  ggsave(file.path(out_root, paste0(tag, "_GO_BP_dotplot.png")), p,
         width=10, height=8, dpi=220, limitsize=FALSE)
  ggsave(file.path(out_root, paste0(tag, "_GO_BP_dotplot.pdf")), p,
         width=10, height=8, limitsize=FALSE)
  message(tag, ": GO:BP terms=", nrow(tab))
  ego
}

extract_adhesion <- function(tag, ego) {
  if (is.null(ego)) return(data.frame())
  tab <- as.data.frame(ego)
  keep <- grepl("cell.?cell adhesion|cell adhesion|cell junction|adhesion molecule",
                paste(tab$ID, tab$Description), ignore.case=TRUE)
  z <- tab[keep, , drop=FALSE]
  if (nrow(z)) z$analysis <- tag
  z
}

message("Loading current final D1/D2 objects and DEG tables")
d1 <- get_universe(file.path(root, "08_D1_MSN_annotation/D1_MSN_0901.rds"))
d2 <- get_universe(file.path(root, "09_D2_MSN_annotation/D2_MSN_0901.rds"))
write.table(d1$map, file.path(out_root, "D1_GO_universe_SYMBOL_to_ENTREZ.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
write.table(d2$map, file.path(out_root, "D2_GO_universe_SYMBOL_to_ENTREZ.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

d1_deg <- read.csv(file.path(deg_root, "D1_DEG_striosome_vs_matrix.csv"), check.names=FALSE)
d2_deg <- read.csv(file.path(deg_root, "D2_DEG_striosome_vs_matrix.csv"), check.names=FALSE)

d1_strio <- pick_top200(d1_deg, "striosome")
d1_matrix <- pick_top200(d1_deg, "matrix")
d2_strio <- pick_top200(d2_deg, "striosome")
d2_matrix <- pick_top200(d2_deg, "matrix")

ego <- list(
  D1_striosome=run_go("D1_striosome", d1_strio$gene, d1$map),
  D1_matrix=run_go("D1_matrix", d1_matrix$gene, d1$map),
  D2_striosome=run_go("D2_striosome", d2_strio$gene, d2$map),
  D2_matrix=run_go("D2_matrix", d2_matrix$gene, d2$map)
)

adhesion <- do.call(rbind, lapply(names(ego), function(n) extract_adhesion(n, ego[[n]])))
if (nrow(adhesion)) {
  write.csv(adhesion, file.path(out_root, "cell_cell_adhesion_GO_BP_terms.csv"), row.names=FALSE)
} else {
  writeLines("No enriched cell-cell adhesion/cell-junction BP term detected in the four analyses.",
             file.path(out_root, "cell_cell_adhesion_GO_BP_terms.txt"))
}

summary <- data.frame(
  analysis=names(ego),
  top200_genes=c(length(d1_strio$gene), length(d1_matrix$gene), length(d2_strio$gene), length(d2_matrix$gene)),
  mapped_entrez=c(
    length(unique(symbol_to_entrez(d1_strio$gene)$ENTREZID)),
    length(unique(symbol_to_entrez(d1_matrix$gene)$ENTREZID)),
    length(unique(symbol_to_entrez(d2_strio$gene)$ENTREZID)),
    length(unique(symbol_to_entrez(d2_matrix$gene)$ENTREZID))
  ),
  significant_GO_BP=sapply(ego, function(z) if (is.null(z)) 0L else nrow(as.data.frame(z))),
  stringsAsFactors=FALSE
)
write.csv(summary, file.path(out_root, "GO_BP_summary.csv"), row.names=FALSE)
writeLines(c(
  "GO analysis on current final D1/D2 RDS.",
  "DEG source: compartment_DEG_heatmap_0909_max5000/D1_DEG_striosome_vs_matrix.csv and D2_DEG_striosome_vs_matrix.csv.",
  "Top genes: p_val_adj < 0.10; up to 200 striosome-up and 200 matrix-up genes per dataset.",
  "Enrichment: clusterProfiler::enrichGO, OrgDb=org.Hs.eg.db, ont=BP, BH adjustment, pvalueCutoff=0.05, qvalueCutoff=0.20.",
  "Universe: RNA genes expressed in at least 20 cells in the corresponding final object, mapped from SYMBOL to ENTREZID.",
  "cell_cell_adhesion_GO_BP_terms.csv contains enriched adhesion/junction-related BP terms when present."
), file.path(out_root, "README.txt"))
message("GO-BP analysis completed: ", out_root)
