suppressPackageStartupMessages({library(ggplot2)})

root <- "/home/cyf/LGE_review/cross_species/final_20260926/03_RGC_716_LogNormalize_k5_k5"
dat <- read.delim(file.path(root, "results", "score_profile_by_transferred_label.tsv"))
human_labels <- c("RGC (D1 striosome)", "RGC (D1 matrix)",
                  "RGC (D2 striosome)", "RGC (D2 matrix)")
dat$group <- factor(dat$group, levels=human_labels)
dat$label <- factor(dat$label, levels=rev(human_labels))

p <- ggplot(dat, aes(x=group, y=label, color=mean_score,
                     size=fraction_above_threshold)) +
  geom_point(alpha=.9) +
  scale_color_viridis_c(limits=c(0, 1), name="Mean\nprediction score") +
  scale_size(range=c(1, 16), limits=c(0, 1),
             name="Fraction\nscore > 0.1") +
  theme_classic(base_size=11) +
  theme(axis.title=element_text(size=10),
        axis.text.x=element_text(angle=45, hjust=1),
        axis.text.y=element_text(size=9)) +
  labs(title="RGC prediction-score profile by transferred mouse labels",
       x="Mouse query group (transferred label)",
       y="Human reference fate")

stem <- file.path(root, "figures",
                  "score_profile_dot_matrix_transferred_labels_humanY_mouseX")
ggsave(paste0(stem, ".png"), p, width=9, height=7.5, dpi=180)
ggsave(paste0(stem, ".pdf"), p, width=9, height=7.5)
writeLines(c("Y-axis: human reference RGC fate labels.",
             "X-axis: mouse query cells grouped by transferred human label.",
             "Color: mean Seurat TransferData prediction score.",
             "Dot size: fraction of cells with score > 0.1."),
           file.path(root, "results",
                     "score_profile_dot_matrix_transferred_labels_humanY_mouseX_definition.txt"))
