#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Matrix); library(monocle); library(cicero); library(irlba); library(uwot); library(Biobase)
})

project <- normalizePath(Sys.getenv("LGE_PROJECT_ROOT"), mustWork = TRUE)
base <- file.path(project, "in-silico_pertubation", "celloracle_DACH1_results", "MSN_ATAC")
all_connections <- list()
all_peaks <- list()

for (sample_id in c("GW12")) {
  matrix_dir <- file.path(base, sample_id, "filtered_peak_bc_matrix")
  peaks_bed <- file.path(base, sample_id, "peaks.bed")
  outdir <- file.path(base, sample_id, "cicero")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  logmsg <- function(...) { cat(format(Sys.time()), sample_id, ..., "\n"); flush.console() }
  logmsg("Loading matrix")
  m <- Matrix::readMM(gzfile(file.path(matrix_dir, "matrix.mtx.gz")))
  m <- as(m, "dgCMatrix")
  barcodes <- read.delim(gzfile(file.path(matrix_dir, "barcodes.tsv.gz")), header = FALSE)
  peaks <- read.delim(peaks_bed, header = FALSE, sep = "\t")
  colnames(peaks)[1:3] <- c("chr", "bp1", "bp2")
  if (ncol(m) != nrow(barcodes) || nrow(m) != nrow(peaks)) stop("Matrix dimensions do not match for ", sample_id)
  colnames(m) <- as.character(barcodes[[1]])
  rownames(m) <- make.unique(paste(peaks$chr, peaks$bp1, peaks$bp2, sep = "_"))
  rownames(peaks) <- rownames(m)
  all_peaks[[sample_id]] <- data.frame(chr = peaks$chr, bp1 = peaks$bp1, bp2 = peaks$bp2,
                                       peak = rownames(peaks), sample = sample_id)
  libsize <- Matrix::colSums(m); libsize[libsize == 0] <- 1
  idf <- log1p(ncol(m) / pmax(1, Matrix::rowSums(m > 0)))
  tfidf <- Diagonal(x = idf) %*% m %*% Diagonal(x = 1 / libsize)
  nv <- min(30, ncol(m) - 1, nrow(tfidf) - 1)
  lsi <- irlba::irlba(t(tfidf), nv = nv, nu = nv, maxit = 500)
  lsi_coords <- lsi$u; rownames(lsi_coords) <- colnames(m)
  atac_umap <- uwot::umap(lsi_coords, n_neighbors = min(30, nrow(lsi_coords) - 1),
                          min_dist = 0.3, metric = "cosine", n_threads = 2, verbose = FALSE)
  rownames(atac_umap) <- rownames(lsi_coords)
  write.csv(atac_umap, file.path(outdir, "atac_lsi_umap.csv"), quote = FALSE)
  conns <- list()
  for (ch in unique(peaks$chr)) {
    idx <- which(peaks$chr == ch); subm <- m[idx, , drop = FALSE]; subpeaks <- peaks[idx, , drop = FALSE]
    if (nrow(subm) < 2) next
    featureinfo <- data.frame(gene_short_name = rownames(subm), chr = subpeaks$chr,
                              bp1 = subpeaks$bp1, bp2 = subpeaks$bp2, row.names = rownames(subm))
    cellinfo <- data.frame(cells = colnames(subm), row.names = colnames(subm))
    cds <- monocle::newCellDataSet(subm, phenoData = Biobase::AnnotatedDataFrame(cellinfo),
                                   featureData = Biobase::AnnotatedDataFrame(featureinfo),
                                   expressionFamily = negbinomial.size())
    cds <- monocle::detectGenes(cds); cds <- estimateSizeFactors(cds)
    cicero_cds <- cicero::make_cicero_cds(cds, reduced_coordinates = atac_umap[colnames(subm), , drop = FALSE],
                                          size_factor_normalize = TRUE, silent = TRUE)
    chrom_len <- data.frame(chr = ch, length = max(as.numeric(subpeaks$bp2)))
    con <- cicero::run_cicero(cicero_cds, genomic_coords = chrom_len, window = 500000,
                              sample_num = 50, silent = TRUE)
    con$chromosome <- ch
    write.csv(con, file.path(outdir, paste0("cicero_", ch, ".csv")), row.names = FALSE, quote = FALSE)
    conns[[ch]] <- con
    rm(cds, cicero_cds, subm, con); gc()
  }
  if (length(conns)) {
    con <- do.call(rbind, conns)
    write.csv(con, file.path(outdir, "cicero_connections.csv"), row.names = FALSE, quote = FALSE)
    all_connections[[sample_id]] <- con
  }
  rm(m, peaks, conns); gc()
}

merged_peaks <- unique(do.call(rbind, all_peaks))
merged_connections <- do.call(rbind, all_connections)
combined_dir <- file.path(base, "combined")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(merged_peaks, file.path(combined_dir, "all_peaks.csv"), row.names = FALSE, quote = FALSE)
write.csv(merged_connections, file.path(combined_dir, "cicero_connections.csv"), row.names = FALSE, quote = FALSE)
cat(format(Sys.time()), "Completed MSN-specific Cicero\n")
