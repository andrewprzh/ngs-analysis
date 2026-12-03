#!/usr/bin/env Rscript
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################
#
# RCTD (spacexr) in doublet mode on Visium HD units (segmented cells or bins) counted by IsoQuant.
#
# Spatial counts: an IsoQuant grouped gene count matrix (PREFIX.gene_grouped_GROUPING_counts.{matrix.mtx,
# features.tsv,barcodes.tsv}, genes x groups). Units are the rows of --coords (unit, [in_tissue,] x, y); with an
# in_tissue column only units under tissue are used. Gene ids lose their versions; _PAR_Y genes are dropped. nUMI is
# the unit's total over all IsoQuant genes, so --umi_min applies to the molecules the depth report shows.
# Reference: export_rctd_reference.py / export_hca_tonsil_reference.R output (REF.counts.mtx.gz genes x cells,
# REF.genes.tsv.gz, REF.cells.tsv.gz with cell, type). --type_map (type, merged_type) merges reference types.
#
# RCTD runs as run.RCTD(doublet_mode = "doublet") with default settings except UMI_min; fitBulk and choose_sigma_c
# use all units, then fitPixels runs on chunks of --chunk_size units (units are fit independently; this only keeps
# RCTD's dense per-worker copy of the counts and its result gathering small).
#
# Outputs: OUT.results.tsv.gz (unit, x, y, nUMI, spot_class, first_type, second_type, ..., the doublet weights),
# OUT.weights.tsv.gz (full-mode weights, normalized to sum 1), OUT.stats.txt, OUT.rctd.rds (RCTD object with
# results, without the spatial counts).

suppressPackageStartupMessages({
  library(spacexr)
  library(Matrix)
  library(data.table)
})

# --isoquant_prefix  IsoQuant output prefix, e.g. OUT/LABEL/LABEL
# --grouping         IsoQuant grouping name, e.g. barcode or file2_col3
# --coords           unit coordinates: unit, [in_tissue,] x, y (tsv, may be gzipped)
# --reference        reference prefix (REF.counts.mtx.gz, REF.genes.tsv.gz, REF.cells.tsv.gz)
# --type_map         optional tsv without header: reference type, merged type
# --umi_min          RCTD UMI_min [100, RCTD's default]
# --cores            RCTD max_cores [16]
# --chunk_size       units per fitPixels call [10000]
# --seed             seed for RCTD's reference subsampling and sigma fitting [0]
# --output           output prefix
parse_options <- function(argv) {
  args <- list(type_map = NULL, umi_min = 100, cores = 16, chunk_size = 10000, seed = 0)
  if (length(argv) %% 2 != 0 || !all(startsWith(argv[c(TRUE, FALSE)], "--"))) stop("usage: --option value ...")
  for (k in seq(1, length(argv), by = 2)) args[[sub("^--", "", argv[k])]] <- argv[k + 1]
  for (a in c("umi_min", "cores", "chunk_size", "seed")) args[[a]] <- as.integer(args[[a]])
  for (a in c("isoquant_prefix", "grouping", "coords", "reference", "output"))
    if (is.null(args[[a]])) stop("--", a, " is required")
  args
}
args <- parse_options(commandArgs(trailingOnly = TRUE))
set.seed(args$seed)

# fread of gzipped files needs R.utils, which is not installed: read them through zcat
fread_any <- function(fname, ...) {
  if (grepl("\\.gz$", fname)) fread(cmd = paste("zcat", shQuote(fname)), ...) else fread(fname, ...)
}

log_msg <- function(...) cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ..., "\n", sep = "")
stats <- list()
add_stat <- function(name, value) { stats[[name]] <<- value; log_msg(name, ": ", value) }

read_mtx <- function(fname) {
  header <- 0
  con <- if (grepl("\\.gz$", fname)) gzfile(fname, "r") else file(fname, "r")
  repeat {
    line <- readLines(con, n = 1)
    header <- header + 1
    if (!startsWith(line, "%")) break
  }
  close(con)
  dims <- as.numeric(strsplit(trimws(line), "\\s+")[[1]])
  entries <- fread_any(fname, skip = header, header = FALSE, col.names = c("i", "j", "x"))
  sparseMatrix(i = entries$i, j = entries$j, x = as.numeric(entries$x), dims = dims[1:2])
}

# reference
log_msg("reading reference ", args$reference)
ref_counts <- read_mtx(paste0(args$reference, ".counts.mtx.gz"))
ref_genes <- fread_any(paste0(args$reference, ".genes.tsv.gz"), header = FALSE)$V1
ref_cells <- fread_any(paste0(args$reference, ".cells.tsv.gz"))
dimnames(ref_counts) <- list(ref_genes, ref_cells$cell)
if (anyDuplicated(ref_genes)) {  # Ensembl ids duplicated after removing versions: sum them
  gene_factor <- factor(ref_genes, levels = unique(ref_genes))
  ref_counts <- as(fac2sparse(gene_factor) %*% ref_counts, "CsparseMatrix")
  rownames(ref_counts) <- levels(gene_factor)
}
cell_types <- ref_cells$type
if (!is.null(args$type_map)) {
  type_map <- fread(args$type_map, header = FALSE, col.names = c("type", "merged"))
  missing <- setdiff(unique(cell_types), type_map$type)
  if (length(missing) > 0) stop("types missing from --type_map: ", paste(missing, collapse = ", "))
  cell_types <- type_map$merged[match(cell_types, type_map$type)]
}
cell_types <- factor(make.names(cell_types))  # RCTD needs syntactic names
names(cell_types) <- ref_cells$cell
add_stat("reference cells", ncol(ref_counts))
add_stat("reference types", nlevels(cell_types))
reference <- Reference(ref_counts, cell_types, colSums(ref_counts))
rm(ref_counts)

# spatial units
base <- sprintf("%s.gene_grouped_%s_counts", args$isoquant_prefix, args$grouping)
log_msg("reading ", base)
counts <- read_mtx(paste0(base, ".matrix.mtx"))
genes <- sub("\t.*", "", readLines(paste0(base, ".features.tsv")))
groups <- sub("\t.*", "", readLines(paste0(base, ".barcodes.tsv")))  # "NA" (reads without a group) stays a name
dimnames(counts) <- list(genes, groups)
if (any(counts@x != round(counts@x))) stop("non-integer counts in ", base)
nUMI_all <- colSums(counts)
keep_genes <- !grepl("_PAR_Y$", genes)
counts <- counts[keep_genes, ]
rownames(counts) <- sub("\\.\\d+$", "", rownames(counts))
if (anyDuplicated(rownames(counts))) stop("duplicated gene ids after removing versions")

coords <- fread_any(args$coords, colClasses = list(character = 1))
setnames(coords, 1, "unit")
add_stat("units in coords", nrow(coords))
if ("in_tissue" %in% names(coords)) {
  coords <- coords[in_tissue == 1]
  add_stat("units under tissue", nrow(coords))
}
coords <- coords[unit %in% groups]
add_stat("units with molecules", nrow(coords))
counts <- counts[, coords$unit]
nUMI <- nUMI_all[coords$unit]
add_stat("molecules in these units", sum(nUMI))
coords_df <- data.frame(x = coords$x, y = coords$y, row.names = coords$unit)
puck <- SpatialRNA(coords_df, counts, nUMI)
rm(counts)

# RCTD: run.RCTD(doublet_mode = "doublet") split into its steps, with fitPixels on chunks
rctd <- create.RCTD(puck, reference, max_cores = args$cores, UMI_min = args$umi_min)
rm(puck, reference)
add_stat("units passing RCTD filters (UMI_min, counts_MIN)", ncol(rctd@spatialRNA@counts))
add_stat("genes used for fitting", length(rctd@internal_vars$gene_list_reg))
rctd@config$RCTDmode <- "doublet"
log_msg("fitBulk")
rctd <- fitBulk(rctd)
log_msg("choose_sigma_c")
rctd <- choose_sigma_c(rctd)
add_stat("sigma_c", rctd@internal_vars$sigma)

units <- colnames(rctd@spatialRNA@counts)
chunks <- split(units, ceiling(seq_along(units) / args$chunk_size))
puck_all <- rctd@spatialRNA
results <- vector("list", length(chunks))
for (k in seq_along(chunks)) {
  log_msg("fitPixels chunk ", k, " of ", length(chunks), " (", length(chunks[[k]]), " units)")
  part <- rctd
  part@spatialRNA <- spacexr:::restrict_puck(puck_all, chunks[[k]])
  part <- fitPixels(part, doublet_mode = "doublet")
  results[[k]] <- part@results
}
rm(part)
res <- list(
  results_df = do.call(rbind, lapply(results, `[[`, "results_df")),
  weights = do.call(rbind, lapply(results, `[[`, "weights")),
  weights_doublet = do.call(rbind, lapply(results, `[[`, "weights_doublet")),
  score_mat = do.call(c, lapply(results, `[[`, "score_mat")),
  singlet_scores = do.call(c, lapply(results, `[[`, "singlet_scores"))
)
rctd@results <- res
rctd@internal_vars$cell_types_assigned <- TRUE

# outputs
df <- res$results_df
out <- data.table(unit = rownames(df), x = puck_all@coords[rownames(df), "x"], y = puck_all@coords[rownames(df), "y"],
                  nUMI = puck_all@nUMI[rownames(df)], df,
                  first_weight = res$weights_doublet[rownames(df), "first_type"],
                  second_weight = res$weights_doublet[rownames(df), "second_type"])
fwrite(out, paste0(args$output, ".results.tsv.gz"), sep = "\t")
weights <- as.matrix(normalize_weights(res$weights))
fwrite(data.table(unit = rownames(weights), round(weights, 4)), paste0(args$output, ".weights.tsv.gz"), sep = "\t")

add_stat("units typed", nrow(df))
for (cl in levels(df$spot_class)) add_stat(paste("spot_class", cl), sum(df$spot_class == cl))
confident <- df$spot_class %in% c("singlet", "doublet_certain")
type_table <- table(df$first_type[confident])
for (t in names(sort(type_table, decreasing = TRUE)))
  add_stat(paste("first_type (singlet or doublet_certain)", t), type_table[[t]])
writeLines(paste(names(stats), unlist(stats), sep = "\t"), paste0(args$output, ".stats.txt"))
rctd@spatialRNA@counts <- rctd@spatialRNA@counts[, 0]
saveRDS(rctd, paste0(args$output, ".rctd.rds"))
log_msg("done")
