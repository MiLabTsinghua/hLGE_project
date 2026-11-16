suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript run_pooled_GO.R <pooled_DEG_output_dir>")
root <- args[[1L]]
res <- file.path(root, "results")
deg <- read.csv(file.path(res, "pooled_striosome_vs_matrix_DEG_all.csv"), check.names=FALSE)
fc_col <- if ("avg_log2FC" %in% names(deg)) "avg_log2FC" else "avg_logFC"
bg_sym <- unique(na.omit(as.character(deg$gene)))

map_ids <- function(symbols) {
  z <- suppressMessages(bitr(unique(symbols), fromType="SYMBOL", toType="ENTREZID",
                             OrgDb=org.Hs.eg.db, drop=TRUE))
  unique(z$ENTREZID)
}
universe <- map_ids(bg_sym)
summary <- list()

for (direction in c("striosome_up", "matrix_up")) {
  keep <- !is.na(deg$p_val_adj) & deg$p_val_adj < 0.05 & abs(deg[[fc_col]]) >= 0.25
  keep <- keep & if (direction == "striosome_up") deg[[fc_col]] > 0 else deg[[fc_col]] < 0
  symbols <- unique(as.character(deg$gene[keep]))
  ids <- map_ids(symbols)
  tag <- paste0(direction, "_GO_BP")
  ego <- enrichGO(gene=ids, universe=universe, OrgDb=org.Hs.eg.db,
                  keyType="ENTREZID", ont="BP", pAdjustMethod="BH",
                  pvalueCutoff=1, qvalueCutoff=1, minGSSize=10,
                  maxGSSize=500, readable=TRUE)
  tab <- as.data.frame(ego)
  sig <- tab[!is.na(tab$p.adjust) & tab$p.adjust < 0.05, , drop=FALSE]
  write.csv(tab, file.path(res, paste0(tag, "_all_terms.csv")), row.names=FALSE)
  write.csv(sig, file.path(res, paste0(tag, "_FDR05.csv")), row.names=FALSE)
  saveRDS(ego, file.path(res, paste0(tag, ".rds")))
  if (nrow(sig)) {
    sig_plot <- head(sig[order(sig$p.adjust), , drop=FALSE], 15L)
    sig_plot$GeneRatio_num <- vapply(strsplit(sig_plot$GeneRatio, "/", fixed=TRUE),
                                     function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
    labels <- vapply(sig_plot$Description,
                     function(x) paste(strwrap(x, width=32), collapse="\n"), character(1))
    sig_plot$Description_plot <- factor(labels, levels=rev(labels))
    p <- ggplot(sig_plot, aes(x=GeneRatio_num, y=Description_plot)) +
      geom_point(aes(size=Count, color=-log10(p.adjust))) +
      scale_size(range=c(3, 9), name="Gene count") +
      scale_color_gradient(low="#2D7FA8", high="#D55E00", name="-log10(BH adj. p)") +
      labs(title=ifelse(direction == "striosome_up", "Striosome-enriched GO:BP", "Matrix-enriched GO:BP"),
           x="Gene ratio", y=NULL) +
      theme_bw(base_size=12) +
      theme(plot.title=element_text(hjust=0.5, face="bold"),
            axis.text.y=element_text(lineheight=0.95), panel.grid.minor=element_blank())
    fig_height <- max(10, 0.85 * nrow(sig_plot))
    ggsave(file.path(res, paste0(tag, "_dotplot.pdf")), p, width=11, height=fig_height)
    ggsave(file.path(res, paste0(tag, "_dotplot.png")), p, width=11, height=fig_height, dpi=220)
  } else {
    writeLines("No GO:BP terms passed BH-adjusted p < 0.05.",
               file.path(res, paste0(tag, "_no_significant_terms.txt")))
  }
  summary[[direction]] <- data.frame(
    direction=direction, input_DEG_symbols=length(symbols), mapped_Entrez=length(ids),
    background_tested_symbols=length(bg_sym), background_mapped_Entrez=length(universe),
    GO_BP_terms_tested=nrow(tab), GO_BP_FDR05_terms=nrow(sig), stringsAsFactors=FALSE)
}
write.csv(do.call(rbind, summary), file.path(res, "GO_BP_summary.csv"), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(res, "GO_sessionInfo.txt"))
cat("Pooled GO:BP completed.\n")
