#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
set.seed(42)
suppressPackageStartupMessages({
  library(Matrix); library(monocle); library(cicero); library(irlba); library(uwot); library(Biobase)
})

input_dir <- normalizePath(Sys.getenv("IPC_MSN_ATAC_DIR"), mustWork = TRUE)
evidence_dir <- Sys.getenv("IPC_MSN_EVIDENCE_DIR")
if (!nzchar(evidence_dir)) stop("Set IPC_MSN_EVIDENCE_DIR to a new, empty output directory")
outdir <- file.path(evidence_dir, "cicero")
if (dir.exists(outdir)) stop("Refusing to overwrite existing Cicero output: ", outdir)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
logmsg <- function(...) { cat(format(Sys.time()), ..., "\n"); flush.console() }

logmsg("Reading combined IPC+MSN ATAC matrix")
m <- Matrix::readMM(gzfile(file.path(input_dir, "filtered_peak_bc_matrix", "matrix.mtx.gz")))
m <- as(m, "dgCMatrix")
barcodes <- read.delim(gzfile(file.path(input_dir, "filtered_peak_bc_matrix", "barcodes.tsv.gz")),
                       header = FALSE, stringsAsFactors = FALSE)
peaks <- read.delim(file.path(input_dir, "peaks.bed"), header = FALSE, sep = "\t",
                    stringsAsFactors = FALSE)
if (ncol(m) != nrow(barcodes) || nrow(m) != nrow(peaks))
  stop("Matrix dimensions do not match barcode/peak files")
if (anyDuplicated(barcodes[[1]]) || anyDuplicated(paste(peaks[[1]], peaks[[2]], peaks[[3]])))
  stop("Duplicate cell barcodes or peak coordinates found")
colnames(m) <- as.character(barcodes[[1]])
colnames(peaks)[1:3] <- c("chr", "bp1", "bp2")
rownames(m) <- paste(peaks$chr, peaks$bp1, peaks$bp2, sep = "_")
rownames(peaks) <- rownames(m)
logmsg("Input dimensions:", nrow(m), "peaks x", ncol(m), "cells")

peak_counts <- Matrix::colSums(m > 0)
write.csv(data.frame(barcode = names(peak_counts), detected_peaks = as.integer(peak_counts)),
          file.path(outdir, "detected_peaks_per_cell.csv"), row.names = FALSE)
peak_table <- data.frame(chr = peaks$chr, bp1 = peaks$bp1, bp2 = peaks$bp2,
                         peak = rownames(peaks), stringsAsFactors = FALSE)
write.csv(peak_table, file.path(outdir, "all_peaks.csv"))

libsize <- Matrix::colSums(m); libsize[libsize == 0] <- 1
idf <- log1p(ncol(m) / pmax(1, Matrix::rowSums(m > 0)))
tfidf <- Matrix::Diagonal(x = idf) %*% m %*% Matrix::Diagonal(x = 1 / libsize)
nv <- min(30, ncol(m) - 1, nrow(tfidf) - 1)
lsi <- irlba::irlba(t(tfidf), nv = nv, nu = nv, maxit = 500)
lsi_coords <- lsi$u; rownames(lsi_coords) <- colnames(m)
atac_umap <- uwot::umap(lsi_coords, n_neighbors = min(30, nrow(lsi_coords) - 1),
                         min_dist = 0.3, metric = "cosine", n_threads = 1,
                         verbose = FALSE)
rownames(atac_umap) <- rownames(lsi_coords)
write.csv(atac_umap, file.path(outdir, "atac_lsi_umap.csv"))

all_conns <- list()
for (ch in unique(peaks$chr)) {
  logmsg("Cicero chromosome", ch)
  idx <- which(peaks$chr == ch)
  subm <- m[idx, , drop = FALSE]
  subpeaks <- peaks[idx, , drop = FALSE]
  if (nrow(subm) < 2) next
  featureinfo <- data.frame(gene_short_name = rownames(subm), chr = subpeaks$chr,
                            bp1 = subpeaks$bp1, bp2 = subpeaks$bp2,
                            row.names = rownames(subm))
  cellinfo <- data.frame(cells = colnames(subm), row.names = colnames(subm))
  cds <- monocle::newCellDataSet(subm,
    phenoData = Biobase::AnnotatedDataFrame(cellinfo),
    featureData = Biobase::AnnotatedDataFrame(featureinfo),
    expressionFamily = negbinomial.size())
  cds <- monocle::detectGenes(cds)
  cds <- estimateSizeFactors(cds)
  cicero_cds <- cicero::make_cicero_cds(cds,
    reduced_coordinates = atac_umap[colnames(subm), , drop = FALSE],
    size_factor_normalize = TRUE, silent = TRUE)
  chrom_len <- data.frame(chr = ch, length = max(as.numeric(subpeaks$bp2)))
  con <- cicero::run_cicero(cicero_cds, genomic_coords = chrom_len,
                            window = 500000, sample_num = 50, silent = TRUE)
  con$chromosome <- ch
  write.csv(con, file.path(outdir, paste0("cicero_", ch, ".csv")),
            row.names = FALSE, quote = FALSE)
  all_conns[[ch]] <- con
  rm(cds, cicero_cds, subm, con); gc()
}
if (!length(all_conns)) stop("Cicero returned no chromosome-level connections")
connections <- do.call(rbind, all_conns)
write.csv(connections, file.path(outdir, "cicero_connections.csv"),
          row.names = FALSE, quote = FALSE)
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
logmsg("Completed. Total Cicero links:", nrow(connections))
