#!/usr/bin/env Rscript

root <- "FateID_final_20260928"
out <- file.path(root, "visualizations_and_objects/FateID_probability_heatmaps_assigned_only_20261027")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

fates <- c("D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix")
prob_cols <- c("D1_striosome", "D1_matrix", "D2_striosome", "D2_matrix")
threshold <- 0.75

read_fate_data <- function(type) {
  f <- file.path(root, "core_fateid", paste0(type, "_hierarchical/results/", type,
                                               "_hierarchical_probabilities.csv"))
  d <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(all(c("cell", "GW", "predicted_fate", "max_score", prob_cols) %in% names(d)),
            !anyDuplicated(d$cell), all(is.finite(d$max_score)),
            max(abs(rowSums(as.matrix(d[, prob_cols, drop = FALSE])) - 1)) < 1e-8)
  d$final_label <- ifelse(d$max_score >= threshold, d$predicted_fate, "unassigned")
  stopifnot(all(d$final_label == "unassigned" | d$final_label %in% fates))
  d
}

draw_heatmap <- function(d, type) {
  assigned <- d[d$final_label != "unassigned", , drop = FALSE]
  assigned$final_label <- factor(assigned$final_label, levels = fates)
  set.seed(20261027)
  idx <- unlist(lapply(fates, function(g) {
    ix <- which(assigned$final_label == g)
    if (!length(ix)) integer() else ix[sample.int(length(ix))]
  }), use.names = FALSE)
  stopifnot(length(idx) == nrow(assigned))
  mat <- as.matrix(assigned[idx, prob_cols, drop = FALSE])
  colnames(mat) <- fates
  n_by_group <- as.integer(table(factor(assigned$final_label[idx], levels = fates)))

  draw <- function(path, pdf = FALSE) {
    if (pdf) grDevices::pdf(path, width = 15, height = 4.8, useDingbats = FALSE)
    else grDevices::png(path, width = 3600, height = 1152, res = 240)
    on.exit(grDevices::dev.off(), add = TRUE)
    colors <- grDevices::colorRampPalette(c("#2D7FA8", "#111111", "#FFC15E"))(101)
    layout(matrix(c(1, 2), nrow = 1), widths = c(18, 1.5))
    par(mar = c(4.8, 7, 4.2, 0.2), family = "sans", xaxs = "i", yaxs = "i")
    n <- nrow(mat)
    image(seq(0.5, n + 0.5, by = 1), seq(0.5, 4.5, by = 1),
          z = mat[, 4:1, drop = FALSE], col = colors, zlim = c(0, 1),
          axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
    axis(2, at = 4:1, labels = fates, las = 1, tick = FALSE, cex.axis = 0.95)
    ends <- cumsum(n_by_group)
    starts <- c(1L, head(ends, -1L) + 1L)
    axis(1, at = (starts + ends) / 2,
         labels = paste0(fates, "\n(n=", n_by_group, ")"),
         tick = FALSE, line = 0.55, cex.axis = 0.85)
    for (b in c(1.5, 2.5, 3.5)) abline(h = b, col = "white", lwd = 1.2)
    title(paste(type, "FateID probabilities by assigned class"),
          line = 2.1, cex.main = 1.2, font.main = 2)
    mtext("High-confidence assigned cells only (max probability >= 0.75); original probabilities, not renormalized.",
          side = 3, line = 0.5, cex = 0.8)
    par(mar = c(4.8, 0.2, 4.2, 3), family = "sans")
    yy <- seq(0, 1, length.out = 101)
    image(c(0.5, 1.5), yy,
          matrix((yy[-1] + yy[-length(yy)]) / 2, nrow = 1),
          col = colors, zlim = c(0, 1), axes = FALSE,
          xlab = "", ylab = "", useRaster = TRUE)
    abline(h = 0.75, col = "#111111", lty = 2, lwd = 1.5)
    axis(4, at = seq(0, 1, 0.25), labels = sprintf("%.2f", seq(0, 1, 0.25)),
         las = 1, cex.axis = 0.8)
  }

  prefix <- paste0(type, "_FateID_probability_heatmap_assigned_only")
  draw(file.path(out, paste0(prefix, ".png")))
  draw(file.path(out, paste0(prefix, ".pdf")), pdf = TRUE)
}

rgc <- read_fate_data("RGC")
ipc <- read_fate_data("IPC")
draw_heatmap(rgc, "RGC")
draw_heatmap(ipc, "IPC")

make_table <- function(d, type) {
  data.frame(
    cell_type = type,
    cell = d$cell,
    GW = d$GW,
    D1_striosome_probability = d$D1_striosome,
    D1_matrix_probability = d$D1_matrix,
    D2_striosome_probability = d$D2_striosome,
    D2_matrix_probability = d$D2_matrix,
    max_probability = d$max_score,
    final_FateID_label_075 = d$final_label,
    check.names = FALSE
  )
}
combined <- rbind(make_table(rgc, "RGC"), make_table(ipc, "IPC"))
stopifnot(nrow(combined) == nrow(rgc) + nrow(ipc),
          all(abs(rowSums(combined[, c("D1_striosome_probability", "D1_matrix_probability",
                                      "D2_striosome_probability", "D2_matrix_probability")]) - 1) < 1e-8))
write.csv(combined, file.path(out, "RGC_IPC_FateID_probabilities_and_final_labels.csv"),
          row.names = FALSE, quote = TRUE)

writeLines(c(
  "RGC and IPC FateID probability heatmaps and combined per-cell table.",
  "Heatmaps include only cells assigned to one of the four fates at max_score >= 0.75; unassigned cells are omitted from the heatmap, not reassigned.",
  "Displayed four fate probabilities are the original probabilities and are not renormalized after filtering.",
  "Cell order is shuffled within each assigned fate with seed 20261027. Color scale is shared: #2D7FA8 at 0, #111111 at 0.5, #FFC15E at 1; dashed colorbar mark at 0.75.",
  "The combined CSV includes all RGC and IPC cells, their four original fate probabilities, max probability, GW, cell type, and final label; max_score < 0.75 is labeled unassigned.",
  "Inputs: core_fateid/RGC_hierarchical/results/RGC_hierarchical_probabilities.csv and core_fateid/IPC_hierarchical/results/IPC_hierarchical_probabilities.csv."
), file.path(out, "README.md"))
cat(normalizePath(out), "\n")
