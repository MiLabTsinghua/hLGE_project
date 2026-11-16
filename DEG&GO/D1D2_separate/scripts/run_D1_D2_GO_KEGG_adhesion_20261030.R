suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

root <- "/home/cyf/LGE_review/hirechical_anno"
deg_dir <- file.path(root, "compartment_DEG_heatmap_0909_max5000")
old_go <- file.path(root, "compartment_DEG_GO_BP_0909")
out <- file.path(root, "compartment_pathway_enrichment_20261030")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

map_ids <- function(symbols) {
  x <- unique(na.omit(as.character(symbols)))
  z <- suppressMessages(bitr(x, fromType = "SYMBOL", toType = "ENTREZID",
                             OrgDb = org.Hs.eg.db, drop = TRUE))
  unique(z$ENTREZID)
}

run_enrichment <- function(genes, universe, contrast, mode, kind) {
  ids <- map_ids(genes)
  tag <- paste(contrast, mode, kind, sep = "_")
  if (length(ids) < 10L) return(data.frame())
  if (kind == "GO_BP") {
    fit <- enrichGO(gene = ids, universe = universe, OrgDb = org.Hs.eg.db,
                    keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                    pvalueCutoff = 0.05, qvalueCutoff = 0.20,
                    minGSSize = 10, maxGSSize = 500, readable = TRUE)
  } else {
    fit <- enrichKEGG(gene = ids, universe = universe, organism = "hsa",
                      keyType = "ncbi-geneid", pAdjustMethod = "BH",
                      pvalueCutoff = 0.05, qvalueCutoff = 0.20,
                      minGSSize = 10, maxGSSize = 500)
    if (!is.null(fit) && nrow(as.data.frame(fit)))
      fit <- setReadable(fit, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  }
  tab <- if (is.null(fit)) data.frame() else as.data.frame(fit)
  write.csv(tab, file.path(out, paste0(tag, ".csv")), row.names = FALSE)
  if (nrow(tab)) {
    saveRDS(fit, file.path(out, paste0(tag, ".rds")))
    p <- dotplot(fit, showCategory = min(20L, nrow(tab))) +
      ggtitle(paste(contrast, mode, kind, sep = " — ")) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    ggsave(file.path(out, paste0(tag, "_dotplot.png")), p,
           width = 10, height = 8, dpi = 220, limitsize = FALSE)
    ggsave(file.path(out, paste0(tag, "_dotplot.pdf")), p,
           width = 10, height = 8, limitsize = FALSE)
  }
  tab
}

contrasts <- c("D1_striosome", "D1_matrix", "D2_striosome", "D2_matrix")
all_results <- list()
summary <- list()
for (contrast in contrasts) {
  lineage <- substr(contrast, 1, 2)
  direction <- if (grepl("striosome$", contrast)) "striosome" else "matrix"
  deg <- read.csv(file.path(deg_dir, paste0(lineage,
                    "_DEG_striosome_vs_matrix.csv")), check.names = FALSE)
  universe_map <- read.delim(file.path(old_go,
                    paste0(lineage, "_GO_universe_SYMBOL_to_ENTREZ.tsv")),
                    check.names = FALSE)
  universe <- unique(as.character(universe_map$ENTREZID))
  fc <- deg$avg_log2FC
  selected <- if (direction == "striosome") fc > 0 else fc < 0
  full_sig <- deg$gene[!is.na(deg$p_val_adj) & deg$p_val_adj < 0.10 & selected]
  top200 <- readLines(file.path(old_go, paste0(contrast, "_top200_genes.txt")),
                      warn = FALSE)
  writeLines(full_sig, file.path(out, paste0(contrast, "_significant_directional_genes.txt")))
  for (mode in c("all_significant", "top200_sensitivity")) {
    genes <- if (mode == "all_significant") full_sig else top200
    for (kind in c("GO_BP", "KEGG")) {
      tab <- run_enrichment(genes, universe, contrast, mode, kind)
      key <- paste(contrast, mode, kind, sep = "_")
      all_results[[key]] <- tab
      summary[[key]] <- data.frame(
        analysis = key, input_genes = length(unique(genes)),
        mapped_input_genes = length(map_ids(genes)),
        significant_terms = nrow(tab), stringsAsFactors = FALSE
      )
    }
  }
}

adhesion_tabs <- lapply(names(all_results), function(nm) {
  tab <- all_results[[nm]]
  if (!nrow(tab)) return(NULL)
  tab$analysis <- nm
  tab
})
adhesion_tabs <- Filter(Negate(is.null), adhesion_tabs)
if (length(adhesion_tabs)) {
  cols <- unique(unlist(lapply(adhesion_tabs, names)))
  adhesion_tabs <- lapply(adhesion_tabs, function(tab) {
    missing <- setdiff(cols, names(tab))
    for (nm in missing) tab[[nm]] <- NA
    tab[, cols, drop = FALSE]
  })
  res <- do.call(rbind, adhesion_tabs)
  adhesion <- grepl("adhesion|cell.?junction|cell adhesion molecule|CAMs",
                    paste(res$ID, res$Description), ignore.case = TRUE) |
              res$ID == "hsa04514"
  write.csv(res[adhesion, ], file.path(out, "cell_adhesion_pathway_terms_all.csv"),
            row.names = FALSE)
}
write.csv(do.call(rbind, summary), file.path(out, "enrichment_summary.csv"),
          row.names = FALSE)
writeLines(c(
  "D1/D2 striosome-versus-matrix pathway enrichment",
  "Contrasts use existing D1 and D2 DEG tables; no differential testing was rerun.",
  "Primary gene sets: direction-specific genes with adjusted p < 0.10 (positive avg_log2FC = striosome-up; negative = matrix-up).",
  "Sensitivity analysis: the existing direction-specific Top 200 genes used in the original GO analysis.",
  "GO:BP and KEGG (hsa) enrichment are run separately for each D1/D2 direction.",
  "Universe: existing lineage-specific RNA genes detected in at least 20 cells, mapped to Entrez IDs.",
  "Enrichment uses BH adjustment, pvalueCutoff=0.05, qvalueCutoff=0.20, minGSSize=10, maxGSSize=500.",
  "Cell-adhesion-related GO/KEGG terms are collected in cell_adhesion_pathway_terms_all.csv; KEGG hsa04514 is explicitly included when returned.",
  "Original compartment_DEG_GO_BP_0909 outputs are left unchanged."
), file.path(out, "README.txt"))
cat("Finished pathway enrichment in", out, "\n")
