#!/usr/bin/env Rscript
# Clusters stage, edgeR part (bin/clusters.py writes the inputs). The modes:
#
#   pairs <lfc> <fdr> <min_replicates> <min_nuclei>
#       In the working folder (one count split), for each start resolution <res>: the half-B counts
#       (<res>_counts.mtx.gz, genes x samples; <res>_samples.csv; genes.txt) and the neighbouring pairs
#       (<res>_pairs.csv). Each pair is tested with glmTreat(lfc) only: the genes significantly beyond the fold change
#       at FDR < fdr. Writes <res>_edger.csv (a, b, graph_share, replicates, test, genes_tested, de_treat,
#       de_treat_unpaired). A pair is merged by bin/clusters.py when de_treat is 0; a pair that was not tested (NA) is
#       never merged. de_treat_unpaired is reported only: the glmTreat gene count of an 'across replicates' pair that
#       shares at least 1 replicate, from the same fit (NA for every other pair). It shows how many untested pairs
#       would merge at a lower min_replicates. A pair that shares no replicate cannot be tested (NA).
#
#   dge <lfc> <fdr> <min_replicates> <min_nuclei> <max_nuclei> <seed> [gmt]
#       The final clusters on the medoid split's half B (dge_counts.mtx.gz, dge_samples.csv, genes.txt): every pair
#       of clusters (glmQLFTest and glmTreat), each cluster against the mean of the others (markers), unique markers
#       (up against every other cluster), mean log2 CPM per cluster, and camera (GO BP sets of 15-500 tested genes)
#       for every pair and every cluster against the rest when a GMT file is given. A pair that shares no replicate
#       is not tested (test "sharing no replicate (cannot be tested)"): no gene rows, no camera, NA counts in
#       pair_summary; its contrast would be indirect, through other clusters (see mode pairs). Unique markers are up
#       against every other cluster the cluster was tested against.
#       Writes dge_pairs.csv.gz, dge_markers.csv.gz, camera_go.csv.gz, pair_summary.csv, logcpm.csv, fit_info.txt.
#
#   dge_fit <lfc> <fdr> <min_replicates> <min_nuclei> <max_nuclei> <seed> [gmt]
#   dge_chunk <lfc> <fdr> <min_replicates> <min_nuclei> <first> <last>
#   dge_combine <lfc> <fdr> <min_replicates> <min_nuclei>
#       Mode dge in three steps, so the contrasts can run in several tasks; the outputs are the same. dge_fit makes
#       the shared fit and the pair table, and writes dge_fit.rds and jobs.txt (the number of contrasts: the pairs,
#       then each cluster against the rest). dge_chunk runs contrasts <first> to <last> (1-based) in a folder with
#       dge_fit.rds, and writes dge_chunk_<first>.rds. dge_combine reads dge_fit.rds and every dge_chunk_*.rds and
#       writes the files of mode dge.
#
# Samples. With a replicate column, a sample is the half-B counts of one cluster in one replicate (pseudobulk), and
# one fit covers every cluster: design ~ 0 + cluster + replicate. A pair in >= min_replicates shared replicates is a
# 'paired' test; fewer, and the test is 'across replicates' (cluster and replicate are confounded); in mode pairs such
# a pair is not tested, so never merged (with 1 or more shared replicates, its gene count is reported only, as
# de_treat_unpaired). Samples of fewer than min_nuclei nuclei are left out.
# Without one (replicate empty), a sample is one nucleus ('nucleus-level' test): each comparison is its own fit of
# the nuclei it compares, design ~ 0 + group. The p-values are too small (nuclei of one animal are not independent).
# The expression filter is filterByExpr in both cases; per nucleus with min.count 1 and min.prop 0.1 (a gene counts
# if seen in 10% of the smaller group's nuclei), since a single nucleus rarely holds 10 counts of a gene.
#
# Parallel over the task's cores (NXF_TASK_CPUS, else 1): in mode pairs, the fits of all resolutions, then the pairs
# of all resolutions; in modes dge and dge_chunk, the contrasts.
suppressPackageStartupMessages({library(edgeR); library(Matrix); library(parallel)})

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
LFC <- as.numeric(args[2]); FDR <- as.numeric(args[3]); MIN_REP <- as.integer(args[4]); MIN_NUCLEI <- as.integer(args[5])
# a pair that shares no replicate must never be a 'paired' test (the schema also sets minimum 1)
if (is.na(MIN_REP) || MIN_REP < 1) stop("min_replicates must be at least 1")
cores <- max(1L, as.integer(Sys.getenv("NXF_TASK_CPUS", "1")))
SET_MIN <- 15; SET_MAX <- 500                     # camera: GO sets of 15-500 tested genes (fixed; docs/stages/clusters.md)
# filterByExpr without a replicate (one sample = one nucleus); with one, its defaults
NUCLEUS_FILTER <- list(min.count = 1, min.total.count = 15, large.n = 10, min.prop = 0.1)
# the test labels of the tables; reports/clusters_tables.py TESTS holds the same strings for the report
PAIRED <- "paired"; ACROSS <- "across replicates"; NUCLEUS <- "nucleus-level"
NO_SHARED <- "sharing no replicate (cannot be tested)"

# log lines as the Python scripts write them (bin/core/log.py): `<time> INFO <message>` on stderr
log_info <- function(...) {
  now <- Sys.time()                                 # Python's asctime: 2026-12-15 10:00:00,123
  message(format(now, "%Y-%m-%d %H:%M:%S"), sprintf(",%03d", as.integer(as.numeric(now) %% 1 * 1000)), " INFO ", ...)
}

checked <- function(r) {
  bad <- vapply(r, function(x) is.null(x) || inherits(x, "try-error"), NA)
  if (any(bad)) stop(sum(bad), " parallel task(s) failed or were killed")
  r
}
gz_csv <- function(df, path) { gz <- gzfile(path, "w"); write.csv(df, gz, row.names = FALSE); close(gz) }
cluster_order <- function(x) { u <- unique(x); u[order(suppressWarnings(as.integer(u)), u)] }

# the counts (genes x samples) and the sample table. Left out: pseudobulk samples below min_nuclei, and (one sample
# per nucleus) every nucleus of a cluster below min_nuclei. Either way a pair with such a cluster is not tested, so it
# is never merged: a cluster of a few nuclei has no power and would merge with all its neighbours.
read_input <- function(prefix) {
  # na.strings: a replicate called "NA" stays a name; an empty field (no replicate) stays ""
  samples <- read.csv(paste0(prefix, "_samples.csv"), colClasses = c("character", "character", "character", "integer"),
                      na.strings = character())
  counts <- as(readMM(paste0(prefix, "_counts.mtx.gz")), "CsparseMatrix")
  dimnames(counts) <- list(readLines("genes.txt"), samples$sample)
  samples$replicate[is.na(samples$replicate)] <- ""
  nucleus <- all(samples$replicate == "")
  sizes <- table(samples$cluster)
  small <- if (nucleus) samples$sample[samples$cluster %in% names(sizes)[sizes < MIN_NUCLEI]]
           else samples$sample[samples$nuclei < MIN_NUCLEI]
  keep <- !samples$sample %in% small
  list(counts = counts[, keep, drop = FALSE], samples = samples[keep, ], nucleus = nucleus, small = small)
}

# one QL fit of the columns `cols` with groups `group` (and replicates, pseudobulk); NULL fit if no residual df
fit_of <- function(d, cols, group, with_replicate) {
  group <- factor(group, levels = cluster_order(group))
  y <- DGEList(as.matrix(d$counts[, cols, drop = FALSE]))
  rep <- factor(d$samples$replicate[match(cols, d$samples$sample)])
  design <- if (with_replicate && nlevels(rep) > 1) model.matrix(~ 0 + group + rep) else model.matrix(~ 0 + group)
  colnames(design) <- sub("^group", "g", colnames(design))
  # ~ 0 + cluster + replicate is not of full rank when clusters and replicates fall into separate sets (clusters
  # seen only in some replicates). The cluster columns come first, so the columns limma finds not estimable are
  # replicate columns: drop them and record it.
  aliased <- limma::nonEstimable(design)
  if (!is.null(aliased)) design <- design[, setdiff(colnames(design), aliased), drop = FALSE]
  keep <- if (with_replicate) filterByExpr(y, design = design)
          else do.call(filterByExpr, c(list(y, design = design), NUCLEUS_FILTER))
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  fit <- if (ncol(y) > ncol(design) && nrow(y) > 0) glmQLFit(y, design) else NULL
  list(fit = fit, y = y, design = design, group = group, rep = rep,
       aliased = if (is.null(aliased)) "" else paste(aliased, collapse = ";"))
}
contrast <- function(m, a, b = NULL) {          # a - b, or a - mean(all other groups)
  con <- setNames(numeric(ncol(m$design)), colnames(m$design))
  others <- if (is.null(b)) setdiff(levels(m$group), a) else b
  con[[paste0("g", a)]] <- 1
  con[paste0("g", others)] <- -1 / length(others)
  con
}
shared <- function(d, a, b) {
  s <- d$samples
  length(intersect(s$replicate[s$cluster == a], s$replicate[s$cluster == b]))
}
# the columns of a nucleus-level comparison: every sample of a and of b (b NULL: a sample of the rest, at most
# max_nuclei, so 'against the rest' has the same size limit as a cluster). The rest takes an equal share from each
# other cluster, floor(max_nuclei / other clusters) nuclei (all of a smaller cluster), so a large cluster does not
# outweigh the others: as with replicates, where the rest is the mean of the other clusters. The sample is seeded per
# cluster (seed + its position), not once for the script: the clusters run in forked workers, whose random streams
# differ per run.
nucleus_cols <- function(d, a, b, max_nuclei = Inf, seed = 0L) {
  s <- d$samples
  if (!is.null(b)) return(list(cols = s$sample[s$cluster %in% c(a, b)], group = s$cluster[s$cluster %in% c(a, b)]))
  rest <- s$sample[s$cluster != a]
  if (length(rest) > max_nuclei) {
    set.seed(seed + match(a, cluster_order(s$cluster)))
    others <- setdiff(cluster_order(s$cluster), a)
    share <- max(1L, floor(max_nuclei / length(others)))
    rest <- sort(unlist(lapply(others, function(o) {
      x <- s$sample[s$cluster == o]
      if (length(x) > share) sample(x, share) else x
    })))
  }
  list(cols = c(s$sample[s$cluster == a], rest), group = c(rep(a, sum(s$cluster == a)), rep("rest", length(rest))))
}
tables_of <- function(m, con) {
  ql <- topTags(glmQLFTest(m$fit, contrast = con), n = Inf, sort.by = "none")$table
  tr <- topTags(glmTreat(m$fit, contrast = con, lfc = LFC), n = Inf, sort.by = "none")$table
  data.frame(gene = rownames(ql), logFC = ql$logFC, logCPM = ql$logCPM, F = ql$F, p = ql$PValue, FDR = ql$FDR,
             p_treat = tr$PValue, FDR_treat = tr$FDR)
}

if (mode == "pairs") {
  # one row of <res>_edger.csv; the one list of its columns (NA: not tested)
  row_of <- function(n = NA, test = NA, tested = NA, treat = NA, unpaired = NA)
    data.frame(replicates = as.integer(n), test = as.character(test), genes_tested = as.integer(tested),
               de_treat = as.integer(treat), de_treat_unpaired = as.integer(unpaired))
  # only glmTreat runs (BH, as topTags in tables_of): it alone decides a merge. An 'across replicates' pair
  # (unpaired) keeps its count as de_treat_unpaired.
  test_pair <- function(m, a, b, n, test, unpaired = FALSE) {
    if (is.null(m$fit) || !all(paste0("g", c(a, b)) %in% colnames(m$design))) return(row_of(n, test))
    fdr <- p.adjust(glmTreat(m$fit, contrast = contrast(m, a, b), lfc = LFC)$table$PValue, "BH")
    if (unpaired) return(row_of(n, test, unpaired = sum(fdr < FDR)))
    row_of(n, test, length(fdr), sum(fdr < FDR))
  }
  # one resolution: its inputs and (pseudobulk, more than one cluster) its fit; m NULL: one fit per pair
  prepare <- function(f) {
    res <- sub("_pairs\\.csv$", "", f)
    pairs <- read.csv(f, colClasses = c("character", "character", "numeric"))
    if (nrow(pairs) == 0) return(list(res = res, pairs = pairs))
    d <- read_input(res)
    if (length(d$small)) log_info(res, ": ", length(d$small), if (d$nucleus) " nuclei of clusters" else " samples",
                                 " below ", MIN_NUCLEI, " nuclei left out")
    # one cluster left: no fit (test_pair gives NA)
    m <- if (d$nucleus) NULL else if (length(unique(d$samples$cluster)) > 1)
           fit_of(d, d$samples$sample, d$samples$cluster, TRUE) else list(fit = NULL)
    list(res = res, pairs = pairs, d = d, m = m)
  }
  # pair i of resolution x
  one <- function(x, i) {
    d <- x$d; a <- x$pairs$a[i]; b <- x$pairs$b[i]
    if (d$nucleus) {
      if (!all(c(a, b) %in% d$samples$cluster)) return(row_of(NA, NUCLEUS))   # a cluster below min_nuclei: not tested
      nc <- nucleus_cols(d, a, b)
      return(test_pair(fit_of(d, nc$cols, nc$group, FALSE), a, b, NA, NUCLEUS))
    }
    n <- shared(d, a, b)
    if (n >= MIN_REP) return(test_pair(x$m, a, b, n, PAIRED))
    # too few shared replicates: not tested by rule 1, so never merged. With 1 or more shared, the count is the test
    # rule 1 would make at a lower min_replicates (same fit and contrast): reported only, as de_treat_unpaired.
    # With none shared, rule 1 cannot test the pair at any minimum, so NA: the fit's contrast would be indirect
    # (through other clusters' replicate effects, assuming every cluster changes the same way across replicates),
    # or, with no cluster linking the two, set by which replicate terms are dropped (replicate name order).
    if (n >= 1) return(test_pair(x$m, a, b, n, ACROSS, unpaired = TRUE))
    row_of(n, ACROSS)
  }
  # speed: the fits of all resolutions run at once (each fit is single-core), then the pairs of all resolutions
  # share the cores. The order does not change a result.
  files <- list.files(".", pattern = "_pairs\\.csv$")
  xs <- checked(mclapply(files, prepare, mc.cores = max(1L, min(cores, length(files)))))
  jobs <- do.call(rbind, lapply(seq_along(xs), function(k) data.frame(k = rep(k, nrow(xs[[k]]$pairs)),
                                                                       i = seq_len(nrow(xs[[k]]$pairs)))))
  rows <- checked(mclapply(seq_len(NROW(jobs)), function(j) one(xs[[jobs$k[j]]], jobs$i[j]), mc.cores = cores))
  for (k in seq_along(xs)) {
    x <- xs[[k]]; out <- paste0(x$res, "_edger.csv")
    if (nrow(x$pairs) == 0) { write.csv(cbind(x$pairs, row_of()[0, ]), out, row.names = FALSE); next }
    r <- do.call(rbind, rows[jobs$k == k])
    write.csv(cbind(x$pairs, r), out, row.names = FALSE)
    log_info(x$res, ": ", nrow(x$pairs), " pairs, ", sum(r$de_treat == 0, na.rm = TRUE), " with 0 genes, ",
            sum(is.na(r$de_treat)), " not tested (", sum(r$de_treat_unpaired == 0, na.rm = TRUE),
            " sharing a replicate with 0 genes, reported only; ", sum(r$test == ACROSS & r$replicates == 0, na.rm = TRUE),
            " sharing no replicate)")
  }
} else if (mode %in% c("dge", "dge_fit", "dge_chunk", "dge_combine")) {
  if (mode %in% c("dge", "dge_fit")) {
    MAX_NUCLEI <- as.integer(args[6]); SEED <- as.integer(args[7])
    gmt <- if (length(args) > 7) args[8] else ""
    d <- read_input("dge")
    levs <- cluster_order(d$samples$cluster)
    sets <- NULL
    if (nzchar(gmt) && file.exists(gmt)) {
      lines <- strsplit(readLines(gmt), "\t")
      sets <- setNames(lapply(lines, function(x) x[-(1:2)]), vapply(lines, `[`, "", 1))
    }
  } else list2env(readRDS("dge_fit.rds"), environment())   # dge_chunk, dge_combine: the state dge_fit saved
  camera_of <- function(m, con, contrast_name, g1, g2) {
    if (is.null(sets) || is.null(m$fit)) return(NULL)
    idx <- ids2indices(sets, rownames(m$y))
    idx <- idx[lengths(idx) >= SET_MIN & lengths(idx) <= SET_MAX]
    if (!length(idx)) return(NULL)
    r <- camera(m$ydisp, idx, m$design, contrast = con)
    data.frame(contrast = contrast_name, group1 = g1, group2 = g2, set = rownames(r), n_genes = r$NGenes,
               direction = r$Direction, p = signif(r$PValue, 4), FDR = signif(r$FDR, 4))
  }
  with_disp <- function(m) { if (!is.null(sets) && !is.null(m$fit)) m$ydisp <- estimateDisp(m$y, m$design); m }
  # pseudobulk: one fit of every cluster (and its dispersion for camera), shared by all contrasts
  if (mode %in% c("dge", "dge_fit")) {
    global <- if (d$nucleus) NULL else if (length(levs) > 1) with_disp(fit_of(d, d$samples$sample, d$samples$cluster, TRUE))
              else list(fit = NULL, y = matrix(nrow = 0, ncol = 0), aliased = "")
    pr <- if (length(levs) > 1) t(combn(levs, 2)) else matrix(character(), 0, 2)
    pairs <- data.frame(group1 = pr[, 1], group2 = pr[, 2])
    # rep(): one final cluster gives no pairs, and a 0-row table takes no length-1 value
    pairs$replicates_shared <- if (d$nucleus) rep(NA_integer_, nrow(pairs)) else
      vapply(seq_len(nrow(pairs)), function(i) shared(d, pairs$group1[i], pairs$group2[i]), 0L)
    # no shared replicate: not tested, as in rule 1 (the contrast would be indirect, through other clusters' replicate
    # effects, or set by the replicate name order); markers against the rest still include the cluster
    pairs$test <- if (d$nucleus) rep(NUCLEUS, nrow(pairs)) else
      ifelse(pairs$replicates_shared >= MIN_REP, PAIRED, ifelse(pairs$replicates_shared >= 1, ACROSS, NO_SHARED))
    # one job per contrast: the pairs, then each cluster against the rest (none with one final cluster)
    n_jobs <- nrow(pairs) + if (length(levs) > 1) length(levs) else 0L
  }
  if (mode == "dge_fit") {
    # everything the chunks and dge_combine need; the job count tells the pipeline how many chunks to run
    saveRDS(list(MAX_NUCLEI = MAX_NUCLEI, SEED = SEED, d = d, levs = levs, sets = sets, global = global,
                 pairs = pairs, n_jobs = n_jobs), "dge_fit.rds")
    writeLines(as.character(n_jobs), "jobs.txt")
    log_info(length(levs), " clusters, ", n_jobs, " contrasts")
    quit(save = "no")
  }
  if (d$nucleus) {
    pair_fit <- function(a, b) { nc <- nucleus_cols(d, a, b, MAX_NUCLEI); with_disp(fit_of(d, nc$cols, nc$group, FALSE)) }
    rest_fit <- function(a) { nc <- nucleus_cols(d, a, NULL, MAX_NUCLEI, SEED); with_disp(fit_of(d, nc$cols, nc$group, FALSE)) }
    rest_con <- function(m, a) contrast(m, a, "rest")
  } else {
    # one final cluster: no fit (a one-level design), so no pairs and no markers
    pair_fit <- function(a, b) global
    rest_fit <- function(a) global
    rest_con <- function(m, a) contrast(m, a)
  }

  one_pair <- function(i) {
    if (pairs$test[i] == NO_SHARED) return(list(de = NULL, cam = NULL))
    a <- pairs$group1[i]; b <- pairs$group2[i]; m <- pair_fit(a, b)
    if (is.null(m$fit)) return(list(de = NULL, cam = NULL))
    con <- contrast(m, a, b)
    list(de = cbind(group1 = a, group2 = b, test = pairs$test[i], tables_of(m, con)),
         cam = camera_of(m, con, "pair", a, b))
  }
  one_rest <- function(a) {
    m <- rest_fit(a)
    if (is.null(m$fit)) return(list(de = NULL, cam = NULL))
    con <- rest_con(m, a)
    list(de = cbind(cluster = a, test = if (d$nucleus) NUCLEUS else "against the mean of the rest", tables_of(m, con)),
         cam = camera_of(m, con, "vs rest", a, "rest"))
  }
  one_job <- function(j) if (j <= nrow(pairs)) one_pair(j) else one_rest(levs[j - nrow(pairs)])
  if (mode == "dge_chunk") {
    # jobs <first> to <last> (1-based; last < first: none)
    first <- as.integer(args[6]); last <- as.integer(args[7])
    jobs <- if (last >= first) first:last else integer()
    out <- checked(mclapply(jobs, one_job, mc.cores = cores))
    saveRDS(list(first = first, out = out), sprintf("dge_chunk_%08d.rds", first))
    log_info(length(jobs), " contrasts from ", first)
    quit(save = "no")
  }
  out <- if (mode == "dge") checked(mclapply(seq_len(n_jobs), one_job, mc.cores = cores)) else {
    chunks <- lapply(sort(Sys.glob("dge_chunk_*.rds")), readRDS)
    chunks <- chunks[order(vapply(chunks, `[[`, 0L, "first"))]
    x <- do.call(c, lapply(chunks, `[[`, "out"))
    if (length(x) != n_jobs) stop("the chunks hold ", length(x), " contrasts, not ", n_jobs)
    x
  }
  pr_out <- out[seq_len(nrow(pairs))]
  # against the rest needs a rest: with one final cluster there are no markers (empty tables)
  rest_out <- out[setdiff(seq_len(n_jobs), seq_len(nrow(pairs)))]
  de <- do.call(rbind, lapply(pr_out, `[[`, "de"))
  if (is.null(de)) de <- data.frame(group1 = character(), group2 = character(), test = character(), gene = character(),
                                    logFC = numeric(), logCPM = numeric(), F = numeric(), p = numeric(), FDR = numeric(),
                                    p_treat = numeric(), FDR_treat = numeric())
  num <- c("logFC", "logCPM", "F", "p", "FDR", "p_treat", "FDR_treat")
  rounded <- function(x) { x[num] <- lapply(x[num], signif, 4); x }

  # genes up or down beyond the fold change (glmTreat) per pair
  sig <- de[de$FDR_treat < FDR, ]
  k <- paste(pairs$group1, pairs$group2)
  pairs$up_in_group1 <- as.integer(table(factor(paste(sig$group1, sig$group2)[sig$logFC > 0], levels = k)))
  pairs$up_in_group2 <- as.integer(table(factor(paste(sig$group1, sig$group2)[sig$logFC < 0], levels = k)))
  pairs$total <- pairs$up_in_group1 + pairs$up_in_group2
  untested <- pairs$test == NO_SHARED
  pairs[untested, c("up_in_group1", "up_in_group2", "total")] <- NA_integer_
  write.csv(pairs, "pair_summary.csv", row.names = FALSE)

  # markers: each cluster against the rest, with `unique` = up (QL F, FDR < fdr) against every other cluster it was
  # tested against (a pair sharing no replicate is not tested)
  mk <- do.call(rbind, lapply(rest_out, `[[`, "de"))
  if (is.null(mk)) mk <- data.frame(cluster = character(), test = character(), gene = character(), logFC = numeric(),
                                    logCPM = numeric(), F = numeric(), p = numeric(), FDR = numeric(),
                                    p_treat = numeric(), FDR_treat = numeric())
  mk$unique <- rep(FALSE, nrow(mk)); mk$min_logFC_vs_others <- rep(NA_real_, nrow(mk))
  for (c in levs) {
    d1 <- de[de$group1 == c, ]; d1$other <- d1$group2
    d2 <- de[de$group2 == c, ]; d2$other <- d2$group1; d2$logFC <- -d2$logFC
    dd <- rbind(d1, d2)
    if (!nrow(dd)) next
    lfc <- tapply(dd$logFC, list(dd$gene, dd$other), identity)
    fdr <- tapply(dd$FDR, list(dd$gene, dd$other), identity)
    n_tested <- sum((pairs$group1 == c | pairs$group2 == c) & !untested)
    up <- rownames(lfc)[rowSums(lfc > 0 & fdr < FDR, na.rm = TRUE) == n_tested]
    rows <- mk$cluster == c & mk$gene %in% up
    mk$unique[rows] <- TRUE
    mk$min_logFC_vs_others[rows] <- round(apply(lfc[mk$gene[rows], , drop = FALSE], 1, min, na.rm = TRUE), 3)
  }
  gz_csv(rounded(de), "dge_pairs.csv.gz")
  gz_csv(rounded(mk), "dge_markers.csv.gz")
  cam <- do.call(rbind, c(lapply(pr_out, `[[`, "cam"), lapply(rest_out, `[[`, "cam")))
  if (is.null(cam)) cam <- data.frame(contrast = character(), group1 = character(), group2 = character(),
                                      set = character(), n_genes = integer(), direction = character(), p = numeric(),
                                      FDR = numeric())
  gz_csv(cam, "camera_go.csv.gz")

  # mean log2 CPM per cluster (over its samples), for dot plots. No sample left (all below min_nuclei): the genes
  # only, since DGEList refuses an empty matrix
  if (ncol(d$counts)) {
    y <- normLibSizes(DGEList(as.matrix(d$counts)))
    lc <- cpm(y, log = TRUE, prior.count = 2)
    cl <- d$samples$cluster[match(colnames(lc), d$samples$sample)]
    write.csv(round(sapply(levs, function(c) rowMeans(lc[, cl == c, drop = FALSE])), 3), "logcpm.csv")
  } else writeLines(c('""', dQuote(rownames(d$counts), FALSE)), "logcpm.csv")   # write.csv adds a trailing comma
  writeLines(c(paste("edgeR", packageVersion("edgeR"), "limma", packageVersion("limma"), R.version.string),
               paste("test:", if (d$nucleus) NUCLEUS else "pseudobulk (cluster x replicate)"),
               paste("samples", ncol(d$counts), "left out (< min nuclei)", paste(d$small, collapse = ";")),
               if (!d$nucleus) paste("genes tested", nrow(global$y), "; replicate columns dropped (not of full rank)",
                                     global$aliased, "; QL prior df median",
                                     if (is.null(global$fit)) "none" else round(median(global$fit$df.prior), 2)),
               paste("GO BP sets in the GMT", if (is.null(sets)) 0 else length(sets)),
               # fixed settings, for the Methods (bin/clusters.py dge_settings reads the "setting" lines)
               paste("setting camera set size", SET_MIN, SET_MAX),
               paste("setting expression filter", if (d$nucleus)
                 paste0("filterByExpr, ", paste(names(NUCLEUS_FILTER), NUCLEUS_FILTER, sep = " = ", collapse = ", "))
                 else "filterByExpr, edgeR defaults")), "fit_info.txt")
  log_info(length(levs), " clusters, ", nrow(pairs), " pairs (", sum(pairs$test == ACROSS), " across replicates, ",
          sum(pairs$test == NO_SHARED), " sharing no replicate: not tested), ",
          sum(mk$unique), " unique markers")
} else {
  stop("mode must be pairs or dge")
}
