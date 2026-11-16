#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript run_dach1_overlap_GO.R <overlap_genes.tsv> <pooled_DEG_all.csv> <output_dir>")
}
overlap_file <- args[[1L]]
deg_file <- args[[2L]]
out_dir <- args[[3L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

overlaps <- read.delim(overlap_file, check.names = FALSE, stringsAsFactors = FALSE)
deg <- read.csv(deg_file, check.names = FALSE, stringsAsFactors = FALSE)
required <- c("DEG_p_adj_cutoff", "KO_direction", "pooled_DEG_direction", "gene")
if (!all(required %in% names(overlaps))) stop("Overlap table is missing required columns")
if (!"gene" %in% names(deg)) stop("Pooled DEG table must contain a gene column")

key <- function(x) toupper(trimws(as.character(x)))
universe_symbols <- unique(key(deg$gene))
universe_symbols <- universe_symbols[!is.na(universe_symbols) & nzchar(universe_symbols)]
universe_map <- suppressMessages(bitr(
  universe_symbols, fromType = "SYMBOL", toType = "ENTREZID",
  OrgDb = org.Hs.eg.db, drop = TRUE
))
universe_map <- unique(universe_map[, c("SYMBOL", "ENTREZID")])
universe_ids <- unique(universe_map$ENTREZID)
write.table(data.frame(symbol = universe_symbols),
            file.path(out_dir, "GO_BP_universe_symbols.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(universe_map, file.path(out_dir, "GO_BP_universe_SYMBOL_to_ENTREZ.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

overlaps <- overlaps[overlaps$DEG_p_adj_cutoff == 0.05, , drop = FALSE]
all_terms <- list()
summaries <- list()
for (ko_direction in unique(overlaps$KO_direction)) {
  for (deg_direction in unique(overlaps$pooled_DEG_direction)) {
    current <- overlaps[
      overlaps$KO_direction == ko_direction &
        overlaps$pooled_DEG_direction == deg_direction, , drop = FALSE
    ]
    symbols <- intersect(unique(key(current$gene)), universe_symbols)
    input_map <- suppressMessages(bitr(
      symbols, fromType = "SYMBOL", toType = "ENTREZID",
      OrgDb = org.Hs.eg.db, drop = TRUE
    ))
    input_ids <- unique(input_map$ENTREZID)
    tag <- paste(ifelse(grepl("Upregulated", ko_direction), "KO_up", "KO_down"),
                 ifelse(grepl("Striosome", deg_direction), "striosome_DEG", "matrix_DEG"),
                 sep = "_")
    if (length(input_ids) < 10L || !length(universe_ids)) {
      summaries[[tag]] <- data.frame(
        set = tag, overlap_symbols = length(symbols), mapped_input = length(input_ids),
        universe_symbols = length(universe_symbols), universe_entrez = length(universe_ids),
        tested_terms = 0L, FDR05_terms = 0L
      )
      next
    }
    fit <- enrichGO(
      gene = input_ids, universe = universe_ids, OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
      pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 10, maxGSSize = 500,
      readable = TRUE
    )
    tab <- as.data.frame(fit)
    tab$set <- tag
    significant <- tab[!is.na(tab$p.adjust) & tab$p.adjust < 0.05, , drop = FALSE]
    write.csv(tab, file.path(out_dir, paste0(tag, "_GO_BP_all_terms.csv")), row.names = FALSE)
    write.csv(significant, file.path(out_dir, paste0(tag, "_GO_BP_FDR05.csv")), row.names = FALSE)
    if (nrow(significant)) {
      p <- dotplot(fit, showCategory = min(15L, nrow(significant))) +
        ggtitle(gsub("_", " ", tag)) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      ggsave(file.path(out_dir, paste0(tag, "_GO_BP_dotplot.pdf")), p,
             width = 10, height = max(6, 0.55 * min(15L, nrow(significant))))
      ggsave(file.path(out_dir, paste0(tag, "_GO_BP_dotplot.png")), p,
             width = 10, height = max(6, 0.55 * min(15L, nrow(significant))), dpi = 300)
    }
    all_terms[[tag]] <- tab
    summaries[[tag]] <- data.frame(
      set = tag, overlap_symbols = length(symbols), mapped_input = length(input_ids),
      universe_symbols = length(universe_symbols), universe_entrez = length(universe_ids),
      tested_terms = nrow(tab), FDR05_terms = nrow(significant)
    )
  }
}

if (length(all_terms)) {
  write.csv(do.call(rbind, all_terms), file.path(out_dir, "GO_BP_all_sets_all_terms.csv"),
            row.names = FALSE)
}
if (length(summaries)) {
  write.csv(do.call(rbind, summaries), file.path(out_dir, "GO_BP_summary.csv"),
            row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(out_dir, "GO_BP_sessionInfo.txt"))
cat("DACH1 overlap GO:BP completed with the full tested pooled DEG universe.\n")
