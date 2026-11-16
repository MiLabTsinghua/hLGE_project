#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(dplyr)})
base <- "/home/cyf/LGE_review/cross_species/RGC_mouse716_to_humanRGC_20260925"
input <- file.path(base,"lognormalize_lowanchor_sweep_20260926","objects","mouse_kanchor5_kweight5.rds")
root <- file.path(base,"lognormalize_lowanchor_sweep_20260926","score_profile_dot_matrix")
dir.create(root,recursive=TRUE,showWarnings=FALSE)
for (d in c("results","figures","logs")) dir.create(file.path(root,d),showWarnings=FALSE)
lf <- file(file.path(root,"logs","run.log"),"wt")
sink(lf,split=TRUE); sink(lf,type="message",append=TRUE)
on.exit({sink(type="output");sink(type="message");close(lf)},add=TRUE)

mouse <- readRDS(input)
meta <- mouse@meta.data
labels <- c("RGC (D1 matrix)","RGC (D1 striosome)","RGC (D2 matrix)","RGC (D2 striosome)")
score_cols <- setNames(paste0("prediction.score.",make.names(labels)),labels)
missing <- setdiff(unname(score_cols),colnames(meta))
if (length(missing)) stop("Missing score columns: ",paste(missing,collapse=", "))
score_df <- as.data.frame(meta[,unname(score_cols),drop=FALSE]); colnames(score_df) <- labels
score_df$mouse_cluster <- as.character(meta$mouse_label)
score_df$transferred_label <- as.character(meta$predicted_human_label)

make_dot_data <- function(group_col,threshold=.1) {
  long <- do.call(rbind,lapply(labels,function(lbl) data.frame(group=score_df[[group_col]],label=lbl,score=score_df[[lbl]])))
  long %>% group_by(group,label) %>% summarise(mean_score=mean(score,na.rm=TRUE),fraction_above_threshold=mean(score>threshold,na.rm=TRUE),n_cells=sum(!is.na(score)),.groups="drop")
}
plot_dot <- function(dat,title,path,width,height) {
  dat$group <- factor(dat$group,levels=rev(unique(dat$group))); dat$label <- factor(dat$label,levels=labels)
  p <- ggplot(dat,aes(label,group,color=mean_score,size=fraction_above_threshold)) + geom_point(alpha=.9) +
    scale_color_viridis_c(limits=c(0,1),name="Mean\nprediction score") +
    scale_size(range=c(1,16),limits=c(0,1),name="Fraction\nscore > 0.1") +
    theme_classic(base_size=11) + theme(axis.title=element_blank(),axis.text.x=element_text(angle=45,hjust=1),axis.text.y=element_text(size=9)) + labs(title=title)
  ggsave(path,p,width=width,height=height,dpi=180); ggsave(sub("\\.png$",".pdf",path),p,width=width,height=height)
}

cluster_dat <- make_dot_data("mouse_cluster")
write.table(cluster_dat,file.path(root,"results","score_profile_by_mouse_cluster.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
plot_dot(cluster_dat,"Prediction-score profile by native mouse RGC cluster",file.path(root,"figures","score_profile_dot_matrix_mouse_clusters.png"),11,7.5)
label_dat <- make_dot_data("transferred_label")
write.table(label_dat,file.path(root,"results","score_profile_by_transferred_label.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
plot_dot(label_dat,"Prediction-score profile by transferred mouse RGC fate",file.path(root,"figures","score_profile_dot_matrix_transferred_labels.png"),10,7.5)
writeLines(c("Rows = groups; columns = human RGC fate labels.","Score = Seurat TransferData prediction score.","Dots = mean score (color) and fraction of cells with score > 0.1 (size)."),file.path(root,"results","plot_definition.txt"))
writeLines(capture.output(sessionInfo()),file.path(root,"logs","sessionInfo.txt"))
cat("COMPLETE\\n")
