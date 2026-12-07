#!/usr/bin/env Rscript
# Count-split cluster checks, edgeR part (step cluster_checks). Two modes:
#
#   pairs <lfc> <fdr> <min_replicates> <min_nuclei>
#       In the working folder: for each half-A clustering (pb_B_<key>.csv.gz, nuclei_<key>.csv, pairs_<key>.csv from
#       bin/countsplit.py split), samples with fewer than min_nuclei nuclei dropped (as in mode dge), one quasi-likelihood fit of the half-B pseudobulk (cluster x replicate), design ~ 0 + cluster +
#       replicate, and each neighbouring pair tested as a contrast with glmTreat(lfc): genes significantly beyond the
#       fold change at FDR < fdr. A pair is tested only if both clusters are in >= min_replicates of the same
#       replicates. Writes edger2_pairs_<key>.csv (a, b, graph_share, replicates, tested, de_treat, de_qlf_lfc).
#
#   dge <lfc> <fdr> <min_replicates> <min_nuclei> [gmt]
#       The final clusters on the medoid split's half B (pb_B_clusters_countsplit.csv.gz, nuclei_per_sample.csv):
#       samples with fewer than min_nuclei nuclei dropped, one QL fit as above, every pair of clusters with
#       glmQLFTest and glmTreat(lfc); camera (GO BP sets of 15-500 tested genes) per pair when a GMT file is given;
#       unique markers (up against every other cluster at FDR < fdr); mean log2 CPM per cluster (TMM, prior count 2,
#       mean over replicates). A pair in fewer than min_replicates shared replicates is labelled "cell type + age"
#       (or + whatever separates the replicates): its contrast is across replicates, not paired.
#       Writes pairs.csv, pairwise_de.csv.gz, camera.csv.gz, unique_markers.csv, logcpm.csv, fit_info.txt.
#
# Contrasts run in parallel over the task's cores (NXF_TASK_CPUS, else 1).
suppressPackageStartupMessages({library(edgeR); library(parallel)})
checked <- function(r) {
  bad <- vapply(r, function(x) is.null(x) || inherits(x, "try-error"), NA)
  if (any(bad)) stop(sum(bad), " parallel task(s) failed or were killed")
  r
}
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
LFC <- as.numeric(args[2]); FDR <- as.numeric(args[3]); MIN_REP <- as.integer(args[4])
cores <- max(1L, as.integer(Sys.getenv("NXF_TASK_CPUS", "1")))
SET_MIN <- 15; SET_MAX <- 500

fit_all <- function(pb) {
  cl <- factor(sub("\\|.*", "", colnames(pb)))
  cl <- factor(cl, levels = levels(cl)[order(suppressWarnings(as.integer(levels(cl))), levels(cl))])
  rep <- factor(sub(".*\\|", "", colnames(pb)))
  design <- if (nlevels(rep) > 1) model.matrix(~ 0 + cl + rep) else model.matrix(~ 0 + cl)
  colnames(design) <- sub("^cl", "c", colnames(design))
  # ~ 0 + cluster + replicate is not of full rank when clusters and replicates fall into separate groups (for
  # example clusters seen only at some ages, when age and replicate are confounded). The cluster columns come first,
  # so the columns that limma finds not estimable are replicate columns: drop them and say so.
  aliased <- limma::nonEstimable(design)
  if (!is.null(aliased)) {
    message("design not of full rank: replicate columns dropped (", paste(aliased, collapse = ", "), ")")
    design <- design[, setdiff(colnames(design), aliased), drop = FALSE]
  }
  dge <- DGEList(pb)
  dge <- normLibSizes(dge[filterByExpr(dge, design = design), , keep.lib.sizes = FALSE])
  # no residual degrees of freedom (as many samples as design columns): nothing can be tested
  fit <- if (ncol(pb) > ncol(design)) glmQLFit(dge, design) else NULL
  if (is.null(fit)) message("no residual degrees of freedom (", ncol(pb), " samples, ", ncol(design), " design columns): no tests")
  list(fit = fit, dge = dge, design = design, cl = cl, rep = rep,
       aliased = if (is.null(aliased)) "" else paste(aliased, collapse = ";"))
}
contrast <- function(m, a, b) {
  con <- setNames(numeric(ncol(m$design)), colnames(m$design))
  con[[paste0("c", a)]] <- 1; con[[paste0("c", b)]] <- -1
  con
}
shared <- function(m, a, b) length(intersect(m$rep[m$cl == a], m$rep[m$cl == b]))

drop_small <- function(pb, nuclei_file, min_nuclei) {
  n <- read.csv(nuclei_file, colClasses = c("character", "integer"))
  small <- n$sample[n$nuclei < min_nuclei]
  list(pb = pb[, setdiff(colnames(pb), small), drop = FALSE], small = small)
}

if (mode == "pairs") {
  MIN_NUCLEI <- as.integer(args[5])
  for (f in list.files(".", pattern = "^pairs_.*\\.csv$")) {
    key <- sub("^pairs_(.*)\\.csv$", "\\1", f)
    pairs <- read.csv(f, colClasses = c("character", "character", "numeric"))
    out <- file.path(".", paste0("edger2_pairs_", key, ".csv"))
    if (nrow(pairs) == 0) {
      write.csv(cbind(pairs, replicates = integer(0), tested = integer(0), de_treat = integer(0), de_qlf_lfc = integer(0)),
                out, row.names = FALSE)
      next
    }
    d <- drop_small(read.csv(paste0("pb_B_", key, ".csv.gz"), row.names = 1, check.names = FALSE),
                    paste0("nuclei_", key, ".csv"), MIN_NUCLEI)
    if (length(d$small)) message(key, ": ", length(d$small), " samples below ", MIN_NUCLEI, " nuclei left out")
    if (length(unique(sub("\\|.*", "", colnames(d$pb)))) < 2) {
      # fewer than two clusters with samples left: nothing can be tested, so every pair stays apart (untested)
      message(key, ": fewer than 2 clusters with samples of >= ", MIN_NUCLEI, " nuclei: all pairs untested")
      write.csv(cbind(pairs, replicates = 0L, tested = NA, de_treat = NA, de_qlf_lfc = NA), out, row.names = FALSE)
      next
    }
    m <- fit_all(d$pb)
    one <- function(i) {
      a <- pairs$a[i]; b <- pairs$b[i]; n <- shared(m, a, b)
      if (n < MIN_REP || is.null(m$fit)) return(c(replicates = n, tested = NA, de_treat = NA, de_qlf_lfc = NA))
      con <- contrast(m, a, b)
      tr <- topTags(glmTreat(m$fit, contrast = con, lfc = LFC), n = Inf)$table
      ql <- topTags(glmQLFTest(m$fit, contrast = con), n = Inf)$table
      c(replicates = n, tested = nrow(tr), de_treat = sum(tr$FDR < FDR), de_qlf_lfc = sum(ql$FDR < FDR & abs(ql$logFC) > LFC))
    }
    r <- do.call(rbind, checked(mclapply(seq_len(nrow(pairs)), one, mc.cores = cores)))
    write.csv(cbind(pairs, r), out, row.names = FALSE)
    message(key, ": ", nrow(pairs), " pairs, ", sum(r[, "de_treat"] == 0, na.rm = TRUE), " with 0 genes, ",
            sum(is.na(r[, "tested"])), " untested; QL prior df ",
            if (is.null(m$fit)) "none" else round(median(m$fit$df.prior), 1))
  }
} else if (mode == "dge") {
  MIN_NUCLEI <- as.integer(args[5]); gmt <- if (length(args) > 5) args[6] else ""
  pb <- read.csv("pb_B_clusters_countsplit.csv.gz", row.names = 1, check.names = FALSE)
  all_cl <- unique(sub("\\|.*", "", colnames(pb)))
  d <- drop_small(pb, "nuclei_per_sample.csv", MIN_NUCLEI); pb <- d$pb; small <- d$small
  # camera.csv.gz is always written (header only without a GMT or matching sets), so a rerun into the same outdir
  # never leaves an older camera table beside new DGE tables
  write_camera <- function(cam) {
    if (is.null(cam)) cam <- data.frame(a = character(), b = character(), set = character(), NGenes = integer(),
                                        Direction = character(), PValue = numeric(), FDR = numeric())
    gz <- gzfile("camera.csv.gz", "w"); write.csv(cam, gz, row.names = FALSE); close(gz)
  }
  lost <- setdiff(all_cl, unique(sub("\\|.*", "", colnames(pb))))
  if (length(lost))
    warning("clusters with every sample below ", MIN_NUCLEI, " nuclei, left out of the DGEs: ", paste(lost, collapse = ", "))
  # empty tables with the same columns as a full run, so readers get zero rows, not missing columns
  no_dges <- function(reason) {
    message(reason, ": no cluster DGEs")
    write.csv(data.frame(a = character(), b = character(), shared_replicates = integer(), kind = character(),
                         up_in_a = integer(), up_in_b = integer(), total = integer()), "pairs.csv", row.names = FALSE)
    gz <- gzfile("pairwise_de.csv.gz", "w")
    write.csv(data.frame(a = character(), b = character(), gene = character(), logFC = numeric(), logCPM = numeric(),
                         F = numeric(), PValue = numeric(), FDR = numeric(), PValue_treat = numeric(),
                         FDR_treat = numeric()), gz, row.names = FALSE); close(gz)
    write_camera(NULL)
    write.csv(data.frame(cluster = character(), gene = character(), min_logFC = numeric(), median_logFC = numeric(),
                         max_FDR = numeric(), rank = integer()), "unique_markers.csv", row.names = FALSE)
    write.csv(data.frame(gene = character()), "logcpm.csv", row.names = FALSE)
    writeLines(c(paste("edgeR", packageVersion("edgeR"), "limma", packageVersion("limma"), R.version.string),
                 paste("no cluster DGEs:", reason),
                 paste("clusters left out (all samples < min nuclei)", paste(lost, collapse = ";"))), "fit_info.txt")
    quit(save = "no", status = 0)
  }
  if (length(setdiff(all_cl, lost)) < 2)
    no_dges(paste("fewer than 2 clusters with samples of >=", MIN_NUCLEI, "nuclei"))
  m <- fit_all(pb)
  if (is.null(m$fit)) no_dges("no residual degrees of freedom")
  levs <- levels(m$cl)
  pr <- t(combn(levs, 2))
  pairs <- data.frame(a = pr[, 1], b = pr[, 2])
  pairs$shared_replicates <- vapply(seq_len(nrow(pairs)), function(i) shared(m, pairs$a[i], pairs$b[i]), 0L)
  pairs$kind <- ifelse(pairs$shared_replicates >= MIN_REP, "cell type", "cell type + age")
  one_pair <- function(i) {
    con <- contrast(m, pairs$a[i], pairs$b[i])
    ql <- topTags(glmQLFTest(m$fit, contrast = con), n = Inf, sort.by = "none")$table
    tr <- topTags(glmTreat(m$fit, contrast = con, lfc = LFC), n = Inf, sort.by = "none")$table
    data.frame(a = pairs$a[i], b = pairs$b[i], gene = rownames(ql), logFC = ql$logFC, logCPM = ql$logCPM, F = ql$F,
               PValue = ql$PValue, FDR = ql$FDR, PValue_treat = tr$PValue, FDR_treat = tr$FDR)
  }
  de <- do.call(rbind, checked(mclapply(seq_len(nrow(pairs)), one_pair, mc.cores = cores)))
  # selection on full precision; values rounded only when written
  num <- c("logFC", "logCPM", "F", "PValue", "FDR", "PValue_treat", "FDR_treat")
  de_out <- de; de_out[num] <- lapply(de_out[num], signif, 4)
  gz <- gzfile("pairwise_de.csv.gz", "w"); write.csv(de_out, gz, row.names = FALSE); close(gz)
  rm(de_out)
  sig <- de[de$FDR_treat < FDR, ]
  k <- paste(pairs$a, pairs$b)
  pairs$up_in_a <- as.integer(table(factor(paste(sig$a, sig$b)[sig$logFC > 0], levels = k)))
  pairs$up_in_b <- as.integer(table(factor(paste(sig$a, sig$b)[sig$logFC < 0], levels = k)))
  pairs$total <- pairs$up_in_a + pairs$up_in_b
  write.csv(pairs, "pairs.csv", row.names = FALSE)

  # unique markers: up in a cluster against every other cluster (QL F, FDR < FDR), ranked by the smallest logFC
  um <- do.call(rbind, lapply(levs, function(c) {
    d1 <- de[de$a == c, ]; d1$other <- d1$b
    d2 <- de[de$b == c, ]; d2$other <- d2$a; d2$logFC <- -d2$logFC
    d <- rbind(d1, d2)
    lfc <- tapply(d$logFC, list(d$gene, d$other), identity)
    fdr <- tapply(d$FDR, list(d$gene, d$other), identity)
    up <- rowSums(lfc > 0 & fdr < FDR, na.rm = TRUE) == length(levs) - 1
    if (!any(up)) return(NULL)
    r <- data.frame(cluster = c, gene = rownames(lfc)[up], min_logFC = round(apply(lfc[up, , drop = FALSE], 1, min), 3),
                    median_logFC = round(apply(lfc[up, , drop = FALSE], 1, median), 3),
                    max_FDR = signif(apply(fdr[up, , drop = FALSE], 1, max), 4))
    r <- r[order(-r$min_logFC), ]; r$rank <- seq_len(nrow(r)); r
  }))
  if (is.null(um)) um <- data.frame(cluster = character(), gene = character(), min_logFC = numeric(),
                                    median_logFC = numeric(), max_FDR = numeric(), rank = integer())
  write.csv(um, "unique_markers.csv", row.names = FALSE)

  # mean log2 CPM per cluster (over replicates), for dot plots
  lc <- cpm(m$dge, log = TRUE, prior.count = 2)
  mean_lc <- sapply(levs, function(c) rowMeans(lc[, m$cl == c, drop = FALSE]))
  write.csv(round(mean_lc, 3), "logcpm.csv")

  # camera, GO BP
  nsets <- 0
  cam <- NULL
  if (nzchar(gmt) && file.exists(gmt)) {
    lines <- strsplit(readLines(gmt), "\t")
    sets <- setNames(lapply(lines, function(x) x[-(1:2)]), vapply(lines, `[`, "", 1))
    idx <- ids2indices(sets, rownames(m$dge))
    idx <- idx[lengths(idx) >= SET_MIN & lengths(idx) <= SET_MAX]
    nsets <- length(idx)
    if (nsets > 0) dge_c <- estimateDisp(m$dge, m$design)
    one_camera <- function(i) {
      r <- camera(dge_c, idx, m$design, contrast = contrast(m, pairs$a[i], pairs$b[i]))
      data.frame(a = pairs$a[i], b = pairs$b[i], set = rownames(r), NGenes = r$NGenes, Direction = r$Direction,
                 PValue = signif(r$PValue, 4), FDR = signif(r$FDR, 4))
    }
    if (nsets > 0) cam <- do.call(rbind, checked(mclapply(seq_len(nrow(pairs)), one_camera, mc.cores = cores)))
  }
  write_camera(cam)
  writeLines(c(paste("edgeR", packageVersion("edgeR"), "limma", packageVersion("limma"), R.version.string),
               paste("genes tested", nrow(m$dge), "samples", ncol(m$dge), "dropped (< min nuclei)", paste(small, collapse = ";")),
               paste("clusters left out (all samples < min nuclei)", paste(lost, collapse = ";")),
               paste("replicate columns dropped (design not of full rank)", m$aliased),
               paste("QL prior df median", round(median(m$fit$df.prior), 2)),
               paste("GO BP sets", nsets)), "fit_info.txt")
  message(length(levs), " clusters, ", nrow(pairs), " pairs (", sum(pairs$kind != "cell type"), " 'cell type + age'), ",
          nrow(um), " unique markers, ", nsets, " GO BP sets")
} else {
  stop("mode must be pairs or dge")
}
