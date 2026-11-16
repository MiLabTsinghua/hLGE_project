suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(scales)
})

input <- "/home/cyf/LGE_review/cross_species/final_20260926/02_MSN_7890_SCT_k50_k5/objects/mouse_sct_transferred_k5.rds"
out <- "/home/cyf/LGE_review/cross_species/final_20260926/02_MSN_7890_SCT_k50_k5"
dir.create(file.path(out, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "results"), recursive = TRUE, showWarnings = FALSE)

o <- readRDS(input)
label <- as.character(o@meta.data[["anchor_predicted_human_label_sct_k5"]])
stopifnot(!anyNA(label))

collapse_label <- function(x) {
  ifelse(grepl("striosome", x, ignore.case = TRUE), "MSN (Striosome)",
  ifelse(grepl("matrix", x, ignore.case = TRUE), "MSN (Matrix)",
  ifelse(x == "D1 D2 Hybrid", "D1/D2-Hybrid", x)))
}

group <- collapse_label(label)
group_levels <- c("Pre MSN 1", "Pre MSN 2", "Pre MSN 3",
                  "MSN (Striosome)", "MSN (Matrix)", "D1/D2-Hybrid")
group <- factor(group, levels = group_levels)
timepoint <- paste0("E", as.character(o@meta.data[["timepoint"]]))
timepoint <- factor(timepoint, levels = paste0("E", 11:17))

count_data <- data.frame(timepoint = timepoint, group = group) |>
  count(timepoint, group, name = "n") |>
  group_by(timepoint) |>
  mutate(proportion = n / sum(n)) |>
  ungroup()
write.table(count_data,
            file.path(out, "results", "sct_k5_timepoint_label_proportions.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

palette <- c(
  # Exact palette used in the original Da_Mi figure code.
  "Pre MSN 1" = "#847BB0",
  "Pre MSN 2" = "#C2C777",
  "Pre MSN 3" = "#D57964",
  "MSN (Striosome)" = "#4BEEDD",
  "MSN (Matrix)" = "#025CA8",
  "D1/D2-Hybrid" = "#9092DD"
)

p_prop <- ggplot(count_data, aes(timepoint, proportion, fill = group)) +
  geom_col(width = 0.78, color = NA) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  scale_fill_manual(values = palette, drop = FALSE) +
  labs(x = NULL, y = "Cell proportion", fill = "Cell class") +
  theme_classic(base_size = 13) +
  theme(legend.position = "right")
ggsave(file.path(out, "figures", "sct_k5_timepoint_label_proportions.png"),
       p_prop, width = 7.2, height = 5.2, dpi = 300)
ggsave(file.path(out, "figures", "sct_k5_timepoint_label_proportions.pdf"),
       p_prop, width = 7.2, height = 5.2)

expr <- tryCatch(GetAssayData(o, assay = "RNA", layer = "data"),
                 error = function(e) GetAssayData(o, assay = "RNA", slot = "data"))
gene <- rownames(expr)[match("DACH1", toupper(rownames(expr)))]
stopifnot(!is.na(gene))
dach1 <- as.numeric(expr[gene, colnames(o), drop = TRUE])
dot_data <- data.frame(group = group, expression = dach1) |>
  filter(!is.na(group)) |>
  group_by(group) |>
  summarise(avg_expression = mean(expression, na.rm = TRUE),
            percent = mean(expression > 0, na.rm = TRUE) * 100,
            n_cells = n(), .groups = "drop") |>
  mutate(group = factor(group, levels = rev(group_levels)))
write.table(dot_data,
            file.path(out, "results", "sct_k5_DACH1_dotplot_by_label.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

er <- range(dot_data$avg_expression)
cb <- c(er[1], er[1] + .36 * diff(er), er[1] + .46 * diff(er),
        er[1] + .62 * diff(er), er[2])
cv <- (cb - er[1]) / diff(er)
p_dot <- ggplot(dot_data, aes(x = "DACH1", y = group,
                              size = percent, color = avg_expression)) +
  geom_point() +
  scale_color_gradientn(colors = c("#2c7fb8", "#1b4d6a", "#000000",
                                   "#4a2a12", "#a6611a"), values = cv) +
  scale_size_area(max_size = 15) +
  labs(x = NULL, y = NULL, color = "Average\nexpression", size = "Percentage (%)") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(face = "italic"),
        axis.text.y = element_text(angle = 35, hjust = 1))
ggsave(file.path(out, "figures", "sct_k5_DACH1_dotplot_by_label.png"),
       p_dot, width = 6.2, height = 6.2, dpi = 300)
ggsave(file.path(out, "figures", "sct_k5_DACH1_dotplot_by_label.pdf"),
       p_dot, width = 6.2, height = 6.2)

cat("COMPLETE\n")
