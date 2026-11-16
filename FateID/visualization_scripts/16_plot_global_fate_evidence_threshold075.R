suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

base <- "/home/cyf/LGE_review/fate_experiments_20260923/RGC_MSN_TF_4class_reproducible_0923"
exp <- "/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE"
out <- file.path(base, "fate_visualizations", "global_fate_evidence_threshold075")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

threshold <- 0.75
fates <- c("D1 striosome", "D1 matrix", "D2 striosome", "D2 matrix", "unassigned")
fate_pal <- c(
  "D1 striosome" = "#00f2f7",
  "D1 matrix" = "#9b4aff",
  "D2 striosome" = "#00993e",
  "D2 matrix" = "#e3007f",
  "unassigned" = "#BDBDBD"
)
confidence_pal <- c(
  "low (<0.50)" = "#D9D9D9",
  "intermediate (0.50-0.75)" = "#F2B134",
  "high (>=0.75)" = "#176BA0"
)

read_query <- function(source, file) {
  d <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  d$source <- source
  d$max_score <- as.numeric(d$max_score)
  d$confidence <- cut(
    d$max_score,
    breaks = c(-Inf, 0.5, threshold, Inf),
    labels = names(confidence_pal),
    right = FALSE
  )
  d$fate_display <- ifelse(d$max_score >= threshold, d$predicted_fate, "unassigned")
  d$fate_display <- factor(d$fate_display, levels = fates)
  d
}

rgc <- read_query("RGC", file.path(exp, "RGC_hierarchical", "results", "RGC_hierarchical_probabilities.csv"))
ipc <- read_query("IPC", file.path(exp, "IPC_hierarchical", "results", "IPC_hierarchical_probabilities.csv"))
queries <- bind_rows(rgc, ipc)

confidence <- queries %>%
  count(source, confidence, name = "n") %>%
  complete(source, confidence, fill = list(n = 0)) %>%
  group_by(source) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup()
confidence_all <- queries %>%
  count(confidence, name = "n") %>%
  complete(confidence, fill = list(n = 0)) %>%
  mutate(source = "RGC + IPC", total = sum(n), proportion = n / total)
confidence <- bind_rows(confidence, confidence_all)

fate <- queries %>%
  count(source, fate_display, name = "n") %>%
  complete(source, fate_display, fill = list(n = 0)) %>%
  group_by(source) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup()
fate_all <- queries %>%
  count(fate_display, name = "n") %>%
  complete(fate_display, fill = list(n = 0)) %>%
  mutate(source = "RGC + IPC", total = sum(n), proportion = n / total)
fate <- bind_rows(fate, fate_all)

write.csv(confidence, file.path(out, "global_confidence_summary_threshold075.csv"), row.names = FALSE, quote = FALSE)
write.csv(fate, file.path(out, "global_fate_coverage_summary_threshold075.csv"), row.names = FALSE, quote = FALSE)

p_conf <- ggplot(confidence, aes(source, proportion, fill = confidence)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  geom_text(
    aes(label = ifelse(proportion >= 0.04, paste0(round(100 * proportion), "%"), "")),
    position = position_stack(vjust = 0.5), size = 4.2, color = "black"
  ) +
  scale_fill_manual(values = confidence_pal, drop = FALSE) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
  theme_classic(base_size = 13) +
  labs(
    title = "Confidence of FateID assignments",
    subtitle = "High-confidence cells have max FateID probability >= 0.75",
    x = NULL,
    y = "Fraction of cells",
    fill = "Assignment confidence"
  )
ggsave(file.path(out, "global_confidence_composition_threshold075.png"), p_conf, width = 8.5, height = 6, dpi = 260)
ggsave(file.path(out, "global_confidence_composition_threshold075.pdf"), p_conf, width = 8.5, height = 6)

p_fate <- ggplot(fate, aes(source, proportion, fill = fate_display)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  geom_text(
    aes(label = ifelse(proportion >= 0.025, paste0(round(100 * proportion), "%\n(n=", n, ")"), "")),
    position = position_stack(vjust = 0.5), size = 3.5, color = "black", lineheight = 0.9
  ) +
  scale_fill_manual(values = fate_pal, drop = FALSE) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
  theme_classic(base_size = 13) +
  labs(
    title = "Overall FateID fate coverage",
    subtitle = "Four fate classes are shown separately; low-confidence cells are unassigned",
    x = NULL,
    y = "Fraction of cells",
    fill = "Fate"
  )
ggsave(file.path(out, "global_fate_coverage_threshold075.png"), p_fate, width = 8.5, height = 6, dpi = 260)
ggsave(file.path(out, "global_fate_coverage_threshold075.pdf"), p_fate, width = 8.5, height = 6)

writeLines(c(
  "Global FateID evidence plots; developmental stage is intentionally not used.",
  "Confidence plot: low <0.50, intermediate 0.50–0.75, high >=0.75.",
  "Fate coverage plot: high-confidence predictions retain the four FateID classes; lower-confidence cells are unassigned.",
  "The RGC + IPC bar pools both query populations; RGC and IPC bars are shown separately for comparison.",
  "No FateID, batch correction, or UMAP was rerun."
), file.path(out, "README.txt"))
