suppressPackageStartupMessages({
  library(ggplot2)
})

base <- "/home/cyf/LGE_review/fate_experiments_20260923/RGC_MSN_TF_4class_reproducible_0923"
exp <- "/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE"
out <- file.path(base, "fate_visualizations")

fates <- c("D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix")
prob_cols <- c("D1_striosome", "D1_matrix", "D2_striosome", "D2_matrix")

rgc_prob <- read.csv(file.path(exp, "RGC_hierarchical", "results", "RGC_hierarchical_probabilities.csv"), stringsAsFactors = FALSE)
ipc_prob <- read.csv(file.path(exp, "IPC_hierarchical", "results", "IPC_hierarchical_probabilities.csv"), stringsAsFactors = FALSE)
umaps <- readRDS(file.path(out, "MSN_RGC_IPC_latent_Harmony_theta1_PCA30_UMAPs.rds"))

make_probability_table <- function(coords, query_prob) {
  coords$fate <- as.character(coords$fate)
  n <- nrow(coords)
  p <- matrix(0, nrow = n, ncol = length(fates), dimnames = list(coords$latent_cell, prob_cols))

  ref <- coords$source == "MSN reference"
  p[cbind(which(ref), match(coords$fate[ref], fates))] <- 1

  q <- !ref
  qprob <- query_prob[match(coords$latent_cell[q], query_prob$cell), prob_cols, drop = FALSE]
  stopifnot(!anyNA(qprob))
  p[q, ] <- as.matrix(qprob)

  out <- cbind(coords[, c("latent_cell", "cell", "source", "UMAP_1", "UMAP_2", "fate")], as.data.frame(p, check.names = FALSE))
  out
}

plot_probability <- function(dat, title_text, file_name) {
  long <- do.call(rbind, lapply(prob_cols, function(g) {
    data.frame(
      latent_cell = dat$latent_cell,
      UMAP_1 = dat$UMAP_1,
      UMAP_2 = dat$UMAP_2,
      source = dat$source,
      fate = g,
      probability = dat[[g]],
      stringsAsFactors = FALSE
    )
  }))
  long$fate <- factor(long$fate, levels = prob_cols, labels = fates)
  p <- ggplot(long, aes(UMAP_1, UMAP_2, color = probability)) +
    geom_point(size = 0.5, alpha = 0.82, stroke = 0) +
    facet_wrap(~fate, ncol = 2) +
    coord_equal() +
    scale_color_viridis_c(option = "magma", limits = c(0, 1), breaks = c(0, .25, .5, .75, 1), name = "Probability") +
    theme_classic(base_size = 12) +
    labs(title = title_text, subtitle = "Same UMAP coordinates; continuous FateID probabilities", x = "UMAP 1", y = "UMAP 2")
  ggsave(file.path(out, file_name), p, width = 11, height = 9, dpi = 260)
  p
}

rgc_dat <- make_probability_table(umaps$RGC, rgc_prob)
ipc_dat <- make_probability_table(umaps$IPC, ipc_prob)

saveRDS(
  list(RGC = rgc_dat, IPC = ipc_dat, fates = fates, probability_columns = prob_cols),
  file.path(out, "MSN_RGC_IPC_latent_Harmony_theta1_PCA30_probability_umaps.rds")
)
write.csv(rgc_dat, file.path(out, "MSN_RGC_probability_umap_values.csv"), row.names = FALSE, quote = FALSE)
write.csv(ipc_dat, file.path(out, "MSN_IPC_probability_umap_values.csv"), row.names = FALSE, quote = FALSE)

plot_probability(rgc_dat, "MSN reference + RGC: FateID probability maps", "MSN_RGC_latent_Harmony_theta1_PCA30_UMAP_probability_maps.png")
plot_probability(ipc_dat, "MSN reference + IPC: FateID probability maps", "MSN_IPC_latent_Harmony_theta1_PCA30_UMAP_probability_maps.png")

writeLines(c(
  "Probability maps use the previously generated MSN+RGC and MSN+IPC UMAP coordinates.",
  "Four panels per figure show continuous FateID probabilities for D1 striosome, D1 matrix, D2 striosome, and D2 matrix.",
  "MSN reference cells are represented as one-hot terminal probabilities; RGC/IPC retain their hierarchical FateID probabilities.",
  "Color scale is fixed from 0 to 1 across both figures."
), file.path(out, "README_probability_umaps.txt"))
