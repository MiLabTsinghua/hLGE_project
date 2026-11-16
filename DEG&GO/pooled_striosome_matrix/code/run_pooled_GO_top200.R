args <- commandArgs(trailingOnly=FALSE)
script_arg <- sub("^--file=", "", args[grep("^--file=", args)])
root <- normalizePath(file.path(dirname(script_arg), ".."), winslash="/", mustWork=TRUE)
.libPaths(c(file.path(root, "Rlib_top200"), .libPaths()))
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})
res <- file.path(root, "results")
out <- file.path(res, "GO_BP_Top200")
dir.create(out, recursive=TRUE, showWarnings=FALSE)

deg <- read.csv(file.path(res, "pooled_striosome_vs_matrix_DEG_all.csv"), check.names=FALSE)
fc_col <- if ("avg_log2FC" %in% names(deg)) "avg_log2FC" else "avg_logFC"
bg_sym <- unique(na.omit(as.character(deg$gene)))
universe <- suppressMessages(bitr(bg_sym, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db, drop=TRUE))
universe <- unique(universe$ENTREZID)
summary <- list()

for (direction in c("striosome_up", "matrix_up")) {
  top <- read.csv(file.path(out, paste0(direction, "_Top200_DEG.csv")), check.names=FALSE)
  ids <- suppressMessages(bitr(unique(top$gene), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db, drop=TRUE))
  ids <- unique(ids$ENTREZID)
  ego <- enrichGO(gene=ids, universe=universe, OrgDb=org.Hs.eg.db,
                  keyType="ENTREZID", ont="BP", pAdjustMethod="BH",
                  pvalueCutoff=1, qvalueCutoff=1, minGSSize=10,
                  maxGSSize=500, readable=TRUE)
  tab <- as.data.frame(ego)
  sig <- tab[!is.na(tab$p.adjust) & tab$p.adjust < 0.05, , drop=FALSE]
  tag <- paste0(direction, "_Top200_GO_BP")
  write.csv(tab, file.path(out, paste0(tag, "_all_terms.csv")), row.names=FALSE)
  write.csv(sig, file.path(out, paste0(tag, "_FDR05.csv")), row.names=FALSE)
  saveRDS(ego, file.path(out, paste0(tag, ".rds")))
  if (nrow(sig)) {
    d <- head(sig[order(sig$p.adjust), , drop=FALSE], 15L)
    d$GeneRatio_num <- vapply(strsplit(d$GeneRatio, "/", fixed=TRUE), function(z) as.numeric(z[1])/as.numeric(z[2]), numeric(1))
    labels <- vapply(d$Description, function(x) paste(strwrap(x, width=32), collapse="\n"), character(1))
    d$Description_plot <- factor(labels, levels=rev(labels))
    p <- ggplot(d, aes(GeneRatio_num, Description_plot)) +
      geom_point(aes(size=Count, color=-log10(p.adjust))) +
      scale_size(range=c(3, 9), name="Gene count") +
      scale_color_gradient(low="#2D7FA8", high="#D55E00", name="-log10(BH adj. p)") +
      labs(title=paste(ifelse(direction=="striosome_up", "Striosome-up", "Matrix-up"), "Top 200 GO:BP"), x="Gene ratio", y=NULL) +
      theme_bw(base_size=12) + theme(plot.title=element_text(hjust=.5, face="bold"), axis.text.y=element_text(lineheight=.95), panel.grid.minor=element_blank())
    h <- max(10, .85*nrow(d))
    ggsave(file.path(out, paste0(tag, "_dotplot.pdf")), p, width=11, height=h)
    ggsave(file.path(out, paste0(tag, "_dotplot.png")), p, width=11, height=h, dpi=220)
  } else writeLines("No GO:BP terms passed BH-adjusted p < 0.05.", file.path(out, paste0(tag, "_no_significant_terms.txt")))
  summary[[direction]] <- data.frame(direction=direction, selected_DEGs=nrow(top), mapped_Entrez=length(ids), background_tested_symbols=length(bg_sym), background_mapped_Entrez=length(universe), GO_BP_terms_tested=nrow(tab), GO_BP_FDR05_terms=nrow(sig))
}
write.csv(do.call(rbind, summary), file.path(out, "GO_BP_Top200_summary.csv"), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "GO_BP_Top200_sessionInfo.txt"))
cat("Top200 GO:BP completed. Results: ", out, "\n")





