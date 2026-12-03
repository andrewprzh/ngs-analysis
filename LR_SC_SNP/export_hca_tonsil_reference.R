#!/usr/bin/env Rscript
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

# Export the HCA tonsil atlas (Massoni-Badosa et al. 2024, Bioconductor HCATonsilData) as an RCTD reference, in the
# format of export_rctd_reference.py: PREFIX.counts.mtx.gz (genes x cells), PREFIX.genes.tsv.gz (Ensembl ids),
# PREFIX.cells.tsv.gz (cell, type), PREFIX.stats.txt.
# Only cells of the given assay (default 3P scRNA-seq, not multiome nuclei) are used; types with fewer than MIN_CELLS
# cells are dropped and larger types are subsampled to MAX_CELLS (seed 0), as RCTD does by default.
# Usage: Rscript export_hca_tonsil_reference.R PREFIX [LABEL_COLUMN=annotation_level_1] [ASSAY=3P]

suppressMessages({
    library(HCATonsilData)
    library(SingleCellExperiment)
    library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
prefix <- args[1]
label_column <- if (length(args) >= 2) args[2] else "annotation_level_1"
assay_name <- if (length(args) >= 3) args[3] else "3P"
MIN_CELLS <- 25
MAX_CELLS <- 10000

sce <- HCATonsilData(assayType = "RNA", cellType = "All")
sce <- sce[, sce$assay == assay_name & !is.na(colData(sce)[[label_column]])]
labels <- as.character(colData(sce)[[label_column]])
counts <- table(labels)
set.seed(0)
keep <- unlist(lapply(names(counts)[counts >= MIN_CELLS], function(t) {
    cells <- which(labels == t)
    if (length(cells) > MAX_CELLS) sample(cells, MAX_CELLS) else cells
}))
keep <- sort(keep)
matrix <- as(as(counts(sce)[, keep], "CsparseMatrix"), "dgCMatrix")
if (any(matrix@x != round(matrix@x))) stop("counts are not integers")

writeMM(matrix, paste0(prefix, ".counts.mtx"))
system2("gzip", c("-f", paste0(prefix, ".counts.mtx")))
writeLines(rowData(sce)$gene_id, gzfile(paste0(prefix, ".genes.tsv.gz")))
write.table(data.frame(cell = colnames(sce)[keep], type = labels[keep]), gzfile(paste0(prefix, ".cells.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)
kept <- table(labels[keep])
stats <- c(sprintf("counts from\tcounts (%s cells)", assay_name), sprintf("cells\t%d", length(keep)),
           sprintf("genes\t%d", nrow(matrix)),
           sprintf("%s\t%d\t%d", names(counts), as.integer(counts), ifelse(is.na(kept[names(counts)]), 0L,
                                                                          as.integer(kept[names(counts)]))))
writeLines(stats, paste0(prefix, ".stats.txt"))
cat(stats, sep = "\n")
