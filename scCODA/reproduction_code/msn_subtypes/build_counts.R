#!/usr/bin/env Rscript
## Rebuild data/MSN_counts.csv (sample x MSN cell-type counts) from the MSN object.
##
## The counts in this file are what run_ilr_final.py and run_sccoda_final.py consume.
## The original v1 table was generated from MSN_anno_v1 (26,140 cells after dropping
## the 1,472 cells that column left unlabelled). This script uses MSN_anno_v2, which
## labels all 27,612 cells, so the 1,472 recovered cells are included.
##
## Usage: Rscript build_msn_counts.R <MSN_rds> <out_csv>

suppressPackageStartupMessages(library(SeuratObject))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: build_msn_counts.R <MSN_rds> <out_csv>")
rds_path <- args[[1]]
out_csv <- args[[2]]

CELL_TYPES <- c("D1 D2 Hybrid", "D1 MSN", "D2 MSN", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3")
LABEL_COL <- "MSN_anno_v2"

obj <- readRDS(rds_path)
md <- obj@meta.data
if (!LABEL_COL %in% colnames(md)) stop("column not found: ", LABEL_COL)
if (any(is.na(md[[LABEL_COL]]))) stop(LABEL_COL, " has NA - refusing to build counts")

lab <- as.character(md[[LABEL_COL]])
extra <- setdiff(unique(lab), CELL_TYPES)
if (length(extra)) stop("unexpected labels: ", paste(extra, collapse = ", "))

samples <- sort(unique(as.character(md$sample)))
tab <- table(factor(as.character(md$sample), levels = samples),
             factor(lab, levels = CELL_TYPES))
counts <- data.frame(sample = samples, as.data.frame.matrix(tab, check.names = FALSE),
                     check.names = FALSE, row.names = NULL)[, c("sample", CELL_TYPES)]

write.csv(counts, out_csv, row.names = FALSE, quote = TRUE)
cat("label column:", LABEL_COL, "\n")
cat("cells:", nrow(md), "-> total counted:", sum(counts[, CELL_TYPES]), "\n")
cat("wrote", out_csv, "\n")
print(counts, row.names = FALSE)
