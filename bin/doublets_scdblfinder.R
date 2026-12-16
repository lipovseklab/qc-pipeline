#!/usr/bin/env Rscript
# scDblFinder doublet calls within each unit (a batch, or a smaller unit such as a barcode well).
# Usage: doublets_scdblfinder.R <adata.h5ad> <unit column> <cpus> <seed> [doublet rate per unit, or NA for scDblFinder's own]
# Writes doublets_scdblfinder.csv (doublet_scdblfinder: singlet / doublet; doublet_scdblfinder_score) and
# version_scdblfinder.txt.
library(scDblFinder)
library(anndataR)
library(BiocParallel)

args       <- commandArgs(trailingOnly = TRUE)
adata_path <- args[1]
unit       <- args[2]
cpus       <- as.integer(args[3])
seed       <- as.integer(args[4])
rate       <- if (length(args) >= 5 && args[5] != "NA") as.numeric(args[5]) else NULL

set.seed(seed)
bp <- MulticoreParam(cpus, RNGseed = seed)

sce <- read_h5ad(adata_path)$as_SingleCellExperiment()
counts(sce) <- assay(sce, "counts")
sce <- scDblFinder(sce, samples = unit, nfeatures = sum(rowData(sce)$highly_variable), dbr = rate, BPPARAM = bp)

results <- data.frame(doublet_scdblfinder = sce$scDblFinder.class, doublet_scdblfinder_score = sce$scDblFinder.score,
                      row.names = colnames(sce))
write.csv(results, "doublets_scdblfinder.csv")
writeLines(as.character(packageVersion("scDblFinder")), "version_scdblfinder.txt")
