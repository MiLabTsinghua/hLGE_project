suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

base <- "/home/cyf/LGE_review/fate_experiments_20260923/RGC_MSN_TF_4class_reproducible_0923"
exp <- "/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE"
out <- file.path(base, "fate_visualizations", "GW_fate_composition_threshold075")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

threshold <- 0.75
fates <- c("D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix", "unassigned")
pal <- c(
  "D1 striosome" = "#00f2f7",
  "D1 matrix" = "#9b4aff",
  "D2 striosome" = "#00993e",
  "D2 matrix" = "#e3007f",
  "unassigned" = "#BDBDBD"
)
gw_levels <- c("GW10", "GW13", "GW18", "GW26")

read_query <- function(source, file) {
  d <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  d$source <- source
  d$gw <- factor(d$GW, levels = gw_levels)
  d$display_fate <- ifelse(d$max_score >= threshold, d$predicted_fate, "unassigned")
  d$display_fate <- factor(d$display_fate, levels = fates)
  d
}

rgc <- read_query(
  "RGC",
  file.path(exp, "RGC_hierarchical", "results", "RGC_hierarchical_probabilities.csv")
)
ipc <- read_query(
  "IPC",
  file.path(exp, "IPC_hierarchical", "results", "IPC_hierarchical_probabilities.csv")
)
all_queries <- bind_rows(rgc, ipc)

counts <- all_queries %>%
  count(source, gw, display_fate, name = "n") %>%
  complete(source, gw, display_fate, fill = list(n = 0)) %>%
  group_by(source, gw) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup()
write.csv(counts, file.path(out, "GW_fate_composition_threshold075.csv"), row.names = FALSE, quote = FALSE)

plot_stacked <- function(source_name) {
  d <- counts %>% filter(source == source_name)
  p <- ggplot(d, aes(gw, proportion, fill = display_fate)) +
    geom_col(width = 0.78, color = "white", linewidth = 0.15) +
    scale_fill_manual(values = pal, drop = FALSE) +
    scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
    theme_classic(base_size = 13) +
    labs(
      title = paste0(source_name, ": fate composition by developmental stage"),
      subtitle = "Cells with max FateID probability < 0.75 are shown as unassigned",
      x = "Developmental stage",
      y = "Fraction of cells",
      fill = "Fate"
    )
  ggsave(file.path(out, paste0(source_name, "_GW_fate_composition_threshold075.png")), p, width = 8, height = 6, dpi = 260)
  ggsave(file.path(out, paste0(source_name, "_GW_fate_composition_threshold075.pdf")), p, width = 8, height = 6)
}

plot_stacked("RGC")
plot_stacked("IPC")

bubble <- all_queries %>%
  filter(display_fate != "unassigned") %>%
  group_by(source, gw, display_fate) %>%
  summarise(
    n = n(),
    total = sum(all_queries$source == first(source) & all_queries$gw == first(gw)),
    proportion = n / total,
    mean_probability = mean(max_score),
    .groups = "drop"
  ) %>%
  complete(source, gw, display_fate, fill = list(n = 0, proportion = 0, mean_probability = NA_real_)) %>%
  filter(display_fate != "unassigned")

write.csv(bubble, file.path(out, "GW_fate_bubble_summary_threshold075.csv"), row.names = FALSE, quote = FALSE)

p_bubble <- ggplot(bubble, aes(gw, display_fate)) +
  geom_point(aes(size = proportion, color = mean_probability), alpha = 0.9) +
  facet_wrap(~source, ncol = 1) +
  scale_size_area(max_size = 14, limits = c(0, max(bubble$proportion, na.rm = TRUE)), name = "Fraction") +
  scale_color_viridis_c(option = "magma", limits = c(0.75, 1), na.value = "grey85", name = "Mean max\nprobability") +
  theme_classic(base_size = 13) +
  labs(
    title = "High-confidence FateID composition across developmental stages",
    subtitle = "Point size = fraction of all cells; color = mean max FateID probability",
    x = "Developmental stage",
    y = "Fate"
  )
ggsave(file.path(out, "RGC_IPC_GW_fate_bubble_threshold075.png"), p_bubble, width = 9, height = 8, dpi = 260)
ggsave(file.path(out, "RGC_IPC_GW_fate_bubble_threshold075.pdf"), p_bubble, width = 9, height = 8)

writeLines(c(
  "GW fate-composition plots based on the existing hierarchical FateID probabilities.",
  "Threshold: max_score >= 0.75; lower-confidence cells are displayed as unassigned.",
  "Stacked bars: denominator is all query cells within each source and GW.",
  "Bubble plot: point size is the fraction of all cells; color is mean max FateID probability among high-confidence cells.",
  "No FateID, batch correction, or UMAP was rerun."
), file.path(out, "README.txt"))
