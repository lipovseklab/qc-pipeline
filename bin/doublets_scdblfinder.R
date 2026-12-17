#!/usr/bin/env Rscript
# scDblFinder doublet calls, one unit per task (a batch, or a smaller unit such as a barcode well). Two modes:
#
#   unit <adata.h5ad> <seed> <stream> [doublet rate, or NA for scDblFinder's own]
#       One unit's nuclei (doublets_inputs.py writes one file per unit). Writes doublets_scdblfinder_<stream>.rds
#       (doublet_scdblfinder: singlet / doublet; doublet_scdblfinder_score; one row per nucleus).
#   join <barcodes.txt> <rds>...
#       The units together, in the nuclei's order in barcodes.txt. Writes doublets_scdblfinder.csv and
#       version_scdblfinder.txt.
#
# The calls are the same as one scDblFinder run with samples = unit and BPPARAM = MulticoreParam(RNGseed = seed),
# which runs each unit on its own (multiSampleMode "split") with the random stream of its place among the units:
# BiocParallel gives the k-th unit the seed's stream advanced k - 1 substreams. <stream> is that place (1-based, in
# the unit's category order, as R reads the factor).
suppressPackageStartupMessages(library(scDblFinder))

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]

if (mode == "unit") {
  suppressPackageStartupMessages({library(anndataR); library(BiocParallel)})
  adata_path <- args[2]
  seed       <- as.integer(args[3])
  stream     <- as.integer(args[4])
  rate       <- if (length(args) >= 5 && args[5] != "NA") as.numeric(args[5]) else NULL

  sce <- read_h5ad(adata_path)$as_SingleCellExperiment()
  counts(sce) <- assay(sce, "counts")
  # the random stream BiocParallel would give this unit (BiocParallel 1.44 internals; checked in the tests)
  bp <- asNamespace("BiocParallel")
  RNGkind("L'Ecuyer-CMRG")
  assign(".Random.seed", bp$.rng_iterate_substream(bp$.rng_init_stream(seed), stream - 1L), envir = globalenv())
  sce <- scDblFinder(sce, nfeatures = sum(rowData(sce)$highly_variable), dbr = rate, verbose = FALSE)
  results <- data.frame(doublet_scdblfinder = sce$scDblFinder.class, doublet_scdblfinder_score = sce$scDblFinder.score,
                        row.names = colnames(sce))
  saveRDS(results, sprintf("doublets_scdblfinder_%04d.rds", stream))
} else if (mode == "join") {
  barcodes <- readLines(args[2])
  results <- do.call(rbind, lapply(args[-(1:2)], readRDS))
  if (!setequal(rownames(results), barcodes) || nrow(results) != length(barcodes))
    stop("the units' nuclei are not the nuclei of barcodes.txt")
  write.csv(results[barcodes, , drop = FALSE], "doublets_scdblfinder.csv")
  writeLines(as.character(packageVersion("scDblFinder")), "version_scdblfinder.txt")
} else {
  stop("mode must be unit or join")
}
