#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(URD); library(Seurat); library(ggplot2)})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("Usage: 03_build_tree_and_figures.R <random_walks.rds> <source_seurat.rds> <output_dir>")
walk_file <- normalizePath(args[[1]], mustWork = TRUE)
seurat_file <- normalizePath(args[[2]], mustWork = TRUE)
out <- args[[3]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

urd <- readRDS(walk_file)
seu <- readRDS(seurat_file)
md <- seu[[]]
cells <- rownames(urd@group.ids)
if (length(cells) != 39372L || !setequal(cells, rownames(md))) stop("URD and Seurat cell IDs do not match")
idx <- match(cells, rownames(md))

tree <- URD::buildTree(
  object = urd, pseudotime = "pseudotime", tips.use = c("1", "2", "3"),
  divergence.method = "preference", weighted.fusion = TRUE,
  cells.per.pseudotime.bin = 90, bins.per.pseudotime.window = 5,
  p.thresh = 0.4, minimum.visits = 48, visit.threshold = 0.8,
  min.cells.per.segment = 1, min.pseudotime.per.segment = 0.001,
  save.all.breakpoint.info = FALSE, verbose = FALSE
)

segment <- as.character(tree@group.ids$segment)
segment_to_branch <- c("5" = "branch1", "4" = "branch2", "2" = "branch3", "3" = "branch4", "1" = "branch5")
branch <- unname(segment_to_branch[segment])
stage <- as.character(tree@group.ids$stage)
celltype <- sub("^GW[0-9]+_IPC$", "IPC", stage)
celltype_levels <- c("IPC", "Pre MSN1", "Pre MSN2", "Pre MSN3", "D1D2 Hybrid", "D1 MSN", "D2 MSN")
if (anyNA(celltype) || any(!celltype %in% celltype_levels)) stop("Unexpected URD stage label")
age <- toupper(gsub("[^A-Za-z0-9]", "", as.character(md$gw[idx])))
if (anyNA(age) || !setequal(unique(age), c("GW10", "GW13", "GW18", "GW26"))) stop("Unexpected age values")
layer <- ifelse(celltype == "IPC", "Layer 1",
         ifelse(celltype == "Pre MSN1", "Layer 2",
         ifelse(celltype %in% c("Pre MSN2", "Pre MSN3"), "Layer 3", "Layer 4")))

tree@group.ids$plot_celltype <- factor(celltype, levels = celltype_levels)
tree@group.ids$age <- factor(age, levels = c("GW10", "GW13", "GW18", "GW26"))
tree@group.ids$layer <- factor(layer, levels = paste("Layer", 1:4))
tree@group.ids$branch <- factor(branch, levels = paste0("branch", 1:5))
plots <- list(
  celltype = list(column = "plot_celltype", colors = c("#009688", "#6A4C93", "#9E9D24", "#C73E1D", "#5C6BC0", "#F18F01", "#FF6B6B"),
                  title = "URD tree colored by cell type"),
  age = list(column = "age", colors = c("#AB47BC", "#00ACC1", "#FFA000", "#EC407A"),
             title = "URD tree colored by gestational age"),
  layer = list(column = "layer", colors = c("#009688", "#6A4C93", "#D2D755", "#C47764"),
               title = "URD tree colored by developmental layer")
)
for (name in names(plots)) {
  spec <- plots[[name]]
  p <- plotTree(tree, spec$column, discrete.colors = spec$colors, cell.size = 0.12, cell.alpha = 0.82) +
    labs(title = spec$title, x = NULL, y = "Pseudotime") +
    theme(plot.title = element_text(hjust = 0.5, size = 14),
          legend.title = element_blank(), legend.position = "right")
  ggsave(file.path(out, paste0("URDTree_", name, ".png")), p, width = 6.4, height = 10.5, dpi = 240, bg = "white")
  ggsave(file.path(out, paste0("URDTree_", name, ".pdf")), p, width = 6.4, height = 10.5, bg = "white")
}

pt <- as.numeric(tree@pseudotime[cells, "pseudotime"])
assignments <- data.frame(cell = cells, celltype = celltype, age = age, layer = layer,
                          branch = ifelse(is.na(branch), "Unassigned", branch),
                          segment = segment, pseudotime = pt, stringsAsFactors = FALSE)
write.csv(assignments, file.path(out, "cell_branch_assignments.csv"), row.names = FALSE, na = "")
write.csv(data.frame(segment = names(segment_to_branch), branch = unname(segment_to_branch)),
          file.path(out, "segment_to_branch.csv"), row.names = FALSE)
saveRDS(tree, file.path(out, "URDTree_final.rds"), compress = "xz")
writeLines(c(
  "Fixed final tree settings: 80,000 random walks; preference divergence; bin=90; window=5; p.thresh=0.4; weighted fusion; minimum.visits=48; visit.threshold=0.8.",
  "Tip IDs: 1=D1 MSN; 2=D2 MSN; 3=D1D2 Hybrid.",
  "Branch map: segment 5=branch1, segment 4=branch2, segment 2=branch3, segment 3=branch4, segment 1=branch5.",
  "Layer labels: 1=IPC; 2=Pre MSN1; 3=Pre MSN2/Pre MSN3; 4=D1 MSN/D2 MSN/D1D2 Hybrid.",
  "Unassigned cells are preserved; no manual assignment or segment relabeling is performed."),
  file.path(out, "README.txt"))
