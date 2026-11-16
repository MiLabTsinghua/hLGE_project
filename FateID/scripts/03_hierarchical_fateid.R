# Hierarchical RGC FateID: fixed reference/global space, adapt=FALSE.
base <- "/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/prepared_allcells"
space <- "/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/harmony_theta1_PCA30/harmony_theta1_PCA30.rds"
query_group <- Sys.getenv("QUERY_GROUP", "RGC")
query_tag <- tolower(query_group)
out <- Sys.getenv("OUTDIR", "/home/cyf/LGE_review/fate_experiments_20260922/RGC_hierarchical_global_Harmony_theta1_adaptFALSE")
dir.create(file.path(out, "results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "logs"), recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({ library(FateID); library(ggplot2) })

inp <- readRDS(file.path(base, "prepared/fateid_inputs.rds")); md <- inp$metadata
h <- readRDS(space); y <- inp$y; names(y) <- rownames(md)
stopifnot(identical(rownames(h), rownames(md)))
query <- rownames(md)[md$group == query_group]
stopifnot(length(query) > 0)
fate_ids <- setNames(match(c("D1 striosome","D1 matrix","D2 striosome","D2 matrix"), inp$partition_levels), c("D1_striosome","D1_matrix","D2_striosome","D2_matrix"))
stopifnot(!anyNA(fate_ids))
set.seed(20260921)
refs <- lapply(fate_ids, function(k) sample(names(y)[y == k], min(sum(y == k), 750L)))
stopifnot(min(lengths(refs)) == 750L)

run_two_fates <- function(ref_a, ref_b, name_a, name_b) {
  keep <- c(query, ref_a, ref_b)
  yy <- y[keep]; yy[ref_a] <- 1L; yy[ref_b] <- 2L
  fb <- fateBias(x = t(h[keep, , drop = FALSE]), y = yy, tar = c(1L, 2L),
                 minnr = 5L, minnrh = 20L, adapt = FALSE, confidence = .75,
                 nbfactor = 5L, use.dist = FALSE, seed = 12345, verbose = TRUE)
  p <- as.data.frame(fb$probs); tc <- grep("^t", names(p), value = TRUE)
  stopifnot(length(tc) == 2L); names(p)[match(tc, names(p))] <- c(name_a, name_b)
  p$cell <- rownames(p); p <- p[match(query, p$cell), , drop = FALSE]
  z <- as.matrix(p[, c(name_a, name_b), drop = FALSE]); z <- z / rowSums(z)
  p[, c(name_a, name_b)] <- z
  list(fb = fb, probabilities = p)
}

cat(format(Sys.time()), "Stage 1: D1 vs D2\n")
s1 <- run_two_fates(c(refs$D1_striosome, refs$D1_matrix), c(refs$D2_striosome, refs$D2_matrix), "D1", "D2")
cat(format(Sys.time()), "Stage 2: D1 striosome vs matrix\n")
s2d1 <- run_two_fates(refs$D1_striosome, refs$D1_matrix, "D1_striosome_cond", "D1_matrix_cond")
cat(format(Sys.time()), "Stage 2: D2 striosome vs matrix\n")
s2d2 <- run_two_fates(refs$D2_striosome, refs$D2_matrix, "D2_striosome_cond", "D2_matrix_cond")

p <- data.frame(cell = query, GW = md[query, "gw"],
                P_D1 = s1$probabilities$D1, P_D2 = s1$probabilities$D2,
                P_D1_striosome_given_D1 = s2d1$probabilities$D1_striosome_cond,
                P_D1_matrix_given_D1 = s2d1$probabilities$D1_matrix_cond,
                P_D2_striosome_given_D2 = s2d2$probabilities$D2_striosome_cond,
                P_D2_matrix_given_D2 = s2d2$probabilities$D2_matrix_cond)
p$D1_striosome <- p$P_D1 * p$P_D1_striosome_given_D1; p$D1_matrix <- p$P_D1 * p$P_D1_matrix_given_D1
p$D2_striosome <- p$P_D2 * p$P_D2_striosome_given_D2; p$D2_matrix <- p$P_D2 * p$P_D2_matrix_given_D2
four <- c("D1_striosome", "D1_matrix", "D2_striosome", "D2_matrix")
stopifnot(all(abs(rowSums(p[, four]) - 1) < 1e-8))
p$predicted_fate <- sub("_", " ", four[max.col(as.matrix(p[, four]))])
p$max_score <- apply(p[, four], 1, max)
saveRDS(list(stage_D1_D2 = s1$fb, stage_D1_compartment = s2d1$fb, stage_D2_compartment = s2d2$fb, probabilities = p, reference_cells = refs), file.path(out, "results", paste0(query_group, "_hierarchical_fateid.rds")))
write.csv(p, file.path(out, "results", paste0(query_group, "_hierarchical_probabilities.csv")), row.names = FALSE, quote = FALSE)
tab <- as.data.frame(table(GW = p$GW, fate = p$predicted_fate), stringsAsFactors = FALSE)
tab$proportion <- ave(tab$Freq, tab$GW, FUN = function(x) x / sum(x))
write.csv(tab, file.path(out, "results", paste0(query_group, "_hierarchical_summary_by_GW.csv")), row.names = FALSE, quote = FALSE)

coords <- as.data.frame(uwot::umap(h[query, , drop = FALSE], n_neighbors = 30, min_dist = .6, metric = "cosine", n_threads = 2, seed = 20260921, verbose = FALSE))
names(coords) <- c("UMAP_1", "UMAP_2"); coords$cell <- query
coords$GW <- p$GW; coords$predicted_fate <- p$predicted_fate; coords$D1_D2 <- ifelse(p$P_D1 >= p$P_D2, "D1", "D2")
pal4 <- c("D1 striosome" = "#B2182B", "D1 matrix" = "#EF8A62", "D2 striosome" = "#2166AC", "D2 matrix" = "#67A9CF")
p1 <- ggplot(coords, aes(UMAP_1, UMAP_2, color = predicted_fate)) + geom_point(size = .22, alpha = .7) + facet_wrap(~GW) + coord_equal() + theme_classic() + scale_color_manual(values = pal4, drop = FALSE) + labs(title = paste(query_group, "hierarchical FateID"), color = "Four-fate prediction")
p2 <- ggplot(coords, aes(UMAP_1, UMAP_2, color = D1_D2)) + geom_point(size = .22, alpha = .7) + facet_wrap(~GW) + coord_equal() + theme_classic() + scale_color_manual(values = c(D1 = "#D55E00", D2 = "#0072B2")) + labs(title = paste(query_group, "hierarchical FateID: stage 1"), color = "D1/D2")
ggsave(file.path(out, "figures", paste0(query_group, "_hierarchical_four_fates_umap_by_GW.png")), p1, width = 12, height = 7, dpi = 220)
ggsave(file.path(out, "figures", paste0(query_group, "_hierarchical_D1_D2_umap_by_GW.png")), p2, width = 12, height = 7, dpi = 220)
writeLines(c(paste(query_group, "hierarchical FateID"), "", "Stage 1: D1 versus D2 using pooled equal-size D1 and D2 terminal reference cells.", "Stage 2: striosome versus matrix independently within D1 and D2.", "Final probability = lineage probability x within-lineage conditional probability.", "Fixed: global Harmony theta=1 PCA30, 750 cells per terminal subtype, minnr=5, minnrh=20, nbfactor=5, adapt=FALSE."), file.path(out, "README.md"))
cat(format(Sys.time()), "DONE\n")
