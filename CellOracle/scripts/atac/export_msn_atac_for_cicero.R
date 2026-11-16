#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Matrix))

project <- normalizePath(Sys.getenv("LGE_PROJECT_ROOT"), mustWork = TRUE)
atac_root <- file.path(project, "in-silico_pertubation", "ATAC", "cellranger_atac")
barcode_root <- file.path(project, "in-silico_pertubation", "ATAC", "MSN_label_transfer_per_sample")
out <- file.path(project, "in-silico_pertubation", "celloracle_DACH1_results", "MSN_ATAC")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

for (sample_id in c("GW12")) {
  run_id <- paste0(sample_id, "_LGE")
  matrix_dir <- file.path(atac_root, run_id, "outs", "filtered_peak_bc_matrix")
  sample_out <- file.path(out, sample_id)
  matrix_out <- file.path(sample_out, "filtered_peak_bc_matrix")
  dir.create(matrix_out, recursive = TRUE, showWarnings = FALSE)

  cat("Loading raw matrix for ", sample_id, "\n", sep = "")
  matrix_path <- file.path(matrix_dir, "matrix.mtx")
  barcodes_path <- file.path(matrix_dir, "barcodes.tsv")
  peaks_path <- file.path(matrix_dir, "peaks.bed")
  all_barcodes <- read.delim(barcodes_path, header = FALSE, stringsAsFactors = FALSE)[[1]]
  msn <- read.delim(file.path(barcode_root, paste0(sample_id, "_MSN_high_confidence_barcodes.tsv")),
                    stringsAsFactors = FALSE)
  wanted <- msn$barcode_original
  columns <- match(wanted, all_barcodes)
  if (anyNA(columns)) stop("Missing MSN barcodes in Cell Ranger matrix: ", sample_id)

  m <- as(Matrix::readMM(matrix_path)[, columns, drop = FALSE], "dgCMatrix")
  peaks <- read.delim(peaks_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  if (nrow(m) != nrow(peaks)) stop("Matrix/peaks mismatch: ", sample_id)
  colnames(m) <- wanted
  colnames(peaks)[1:3] <- c("chr", "bp1", "bp2")
  keep <- peaks$chr %in% c(paste0("chr", 1:22), "chrX", "chrY") & Matrix::rowSums(m > 0) >= 10
  m <- m[keep, , drop = FALSE]
  peaks <- peaks[keep, , drop = FALSE]
  rownames(m) <- make.unique(paste(peaks$chr, peaks$bp1, peaks$bp2, sep = "_"))
  Matrix::writeMM(m, file.path(matrix_out, "matrix.mtx"))
  write.table(colnames(m), file.path(matrix_out, "barcodes.tsv"), quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  write.table(peaks[, 1:3], file.path(sample_out, "peaks.bed"), sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  system2("gzip", c("-f", file.path(matrix_out, "matrix.mtx")))
  system2("gzip", c("-f", file.path(matrix_out, "barcodes.tsv")))
  cat(sample_id, ": ", ncol(m), " MSN cells, ", nrow(m), " peaks\n", sep = "")
  rm(m, peaks); gc()
}
