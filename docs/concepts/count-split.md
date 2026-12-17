# Testing clusters with count splitting

The clusters stage keeps only the clusters that the counts support. You do not choose a clustering resolution by
eye. This page explains how. For the settings and outputs, see [Clusters](../stages/clusters.md).

## Tools used

This method would not be possible without the packages and methods below. Please cite them when you use the results
([Citations](../citations.md)).

| Package or method | What it does here | Version | Licence |
|---|---|---|---|
| [Count splitting](https://doi.org/10.1093/biostatistics/kxac047) (method) | splits each count into halves A and B | – | – |
| [edgeR](https://bioconductor.org/packages/edgeR) | tests each pair on half B (glmTreat) | 4.8.2 | GPL-2.0+ |
| [TopOMetry](https://github.com/davisidarta/topometry) | the graph of half A | 1.0.2 | MIT |
| [igraph](https://igraph.org/python/) Leiden (default) or [leidenalg](https://github.com/vtraag/leidenalg) (`qc_leiden`) | clusters half A | 0.11.9, 0.10.2 | GPL-2.0+, GPL-3.0+ |

The scstages split, in Python, gives the same result as the R package
[countsplit](https://anna-neufeld.github.io/countsplit/) 4.0.0 with the same theta. Each report's Provenance tab gives
the versions of your run.

## The problem

- If you make clusters from some data, then test them on the same data, the test almost always finds differences.
  This is a problem because the clustering already split the nuclei on the differences it found.
- This means that a test on the same counts cannot tell you whether two clusters are really different.
- This practice is known as double dipping.

## Count splitting

Count splitting splits every count of every nucleus into two halves, A and B.

- **Half A** makes the clusters.
- **Half B** tests them.
- The two halves are independent draws from the same nuclei. A test on half B does not reuse the data that made the
  clusters.

How a count is split:

- In the original method, each count goes to half A or half B with a probability of one half, like tossing a coin
  for each read. This gives independent halves when the counts follow a Poisson distribution
  ([Neufeld et al. 2024](https://doi.org/10.1093/biostatistics/kxac047)).
- Real counts vary more than a Poisson distribution expects. So the stage uses the negative binomial version
  ([Neufeld et al. 2023](https://doi.org/10.48550/arXiv.2307.12985)). For each count, it first draws the share
  that goes to half A from a beta distribution, then splits the count with that share.
- The beta distribution depends on the gene's dispersion (theta). The stage estimates theta for each gene within
  groups of similar nuclei: see [Estimating dispersion](estimating-dispersion.md).

## Process

The stage makes 10 splits (`clusters_splits`). Split *i* uses the seed `seed` + *i*, so that each split draws
different halves. With one seed for all, the 10 splits would be 10 copies of the same split. The seeds still make the
whole run repeatable.

The stage clusters and tests each split, chooses the start resolution, then combines the splits with two rules.

### In each split

1. Split the counts into halves A and B.
2. Make the graph of half A on the scope's basis, from the genes found in at least 3 nuclei of half A.
3. Make Leiden clusters on the graph, at each resolution of `clusters_resolutions`.
4. Find the neighbours. Two clusters are neighbours when more than 2% (`clusters_min_share`) of one cluster's graph
   weight goes to the other. Only neighbours are tested.
5. Test each neighbour pair on half B (see [Pair testing](#pair-testing)).
6. Apply the rule for [merging clusters](#merging-clusters).

### Pair testing

**Merging clusters can compare two clusters only in the replicates where both clusters have nuclei.** Where the two
clusters never meet, no test can tell a cell-type difference from a replicate difference.

The test is [edgeR](https://bioconductor.org/packages/edgeR) glmTreat. It counts the genes that differ by more than
2-fold (`clusters_lfc`: 1), at an FDR below 0.05 (`clusters_fdr`). Each sample depends on the number of shared
replicates. A shared replicate holds at least 10 nuclei (`clusters_min_nuclei`) of each of the two clusters. Each test has
a label in the `test` column of the tables.

| Label | When | One sample is | Model | Used for merging? |
|---|---|---|---|---|
| `paired` | the clusters share at least 3 replicates ¹ | one cluster in one replicate (pseudobulk) | `~ 0 + cluster + replicate` | yes |
| `across replicates` | they share 1 or 2 replicates | the same | the same ² | no ³ |
| `sharing no replicate (cannot be tested)` | they share no replicate | – | not tested ⁴ | no |
| `nucleus-level` | there is no replicate column in the experiment | one nucleus, at most 1,000 per cluster ⁵ | `~ 0 + cluster` | yes |

1. `clusters_min_replicates`.
2. Replicate terms that cannot be estimated are dropped, and listed in `fit_info.txt`.
3. The gene count is reported only.
4. No gene rows are added to `dge_pairs.csv.gz`, and the pair's counts in `pair_summary.csv.gz` are blank.
5. `clusters_max_nuclei`, a random sample with the run's seed.

#### Pairs with 1 or 2 shared replicates

- With few shared replicates, a difference between two replicates (for example, two animals of different ages) can
  look like a difference between the clusters.
- With 3 or more, the test can see how much the replicates vary, and judge the clusters against that.
- So the merge rule leaves these pairs apart, and they stay as separate clusters.

The stage still makes the test, and reports the gene count without using it.

- The report's start-resolution table shows how many of these pairs have no different genes.
- A high number says that `clusters_min_replicates` keeps many clusters apart. Look at those clusters' marker genes.
- To merge them, lower `clusters_min_replicates`. Fewer shared replicates means less power, so do this only with a
  reason.

#### Pairs with no shared replicate

- Every nucleus of cluster A comes from replicates that hold no nuclei of cluster B.
- So any difference between A and B is also a difference between replicates.
- No setting changes this. The marker genes of the two clusters decide whether they are different cell types.

#### Without a replicate column

- A pseudobulk test needs replicates: [edgeR](https://bioconductor.org/packages/edgeR) cannot measure how much a gene varies from one sample per cluster.
- So the stage uses each nucleus as a sample, with the same filter, fit and test.
- The p-values are underestimated: they are reported as smaller than the data support, because nuclei of one animal
  are not independent. The report says so. See [Replicates and batches](replicates.md).

#### Pair labels in the outputs

| Output | Paired | 1 or 2 shared | 0 shared |
|---|---|---|---|
| `merge_tests.csv.gz`: `de_treat` | gene count | empty | empty |
| `merge_tests.csv.gz`: `de_treat_unpaired` | empty | gene count ¹ | empty |
| `splits_summary.csv` | "pairs tested", "pairs merged" | "pairs not tested" ² | "pairs not tested" ³ |

1. Reported only. The merge rule does not use it.
2. A pair with 0 genes is also in "across-replicates pairs sharing a replicate, 0 genes (would merge if tested)".
3. Also in "across-replicates pairs sharing no replicate (cannot be tested)".

Without a replicate column, the two across-replicates columns are empty (not 0), and the report leaves them out.

### Merging clusters

**Two neighbours merge when no gene differs between them.**

- The test gives a gene count for each pair. A pair with 0 genes merges.
- A pair that is not tested never merges. A pair is not tested when its clusters share too few replicates, or when a
  cluster has too few nuclei. See [Pair testing](#pair-testing).
- A pseudobulk sample with fewer than 10 nuclei (`clusters_min_nuclei`) is not used. Without a replicate column, a
  cluster with fewer than 10 nuclei is not used.
- A cluster of a few nuclei has no power to show a difference. Without this limit, it would merge with all its
  neighbours.

### Start resolution

The start resolution is the Leiden resolution of the half-A clusters. The stage chooses it, not you.

1. It tries each value of `clusters_resolutions` in order (default 0.6, 0.8, 1.0).
2. It uses the first value at which at least half of the splits merge one pair or more.
3. If no value does this, it uses the last one. The stage then warns you: the log says so, and the clusters report
   shows a warning on its Overview tab.

The stage tests one value at a time in all splits. It tests the next value only when fewer than half of the splits
merged a pair, so the values after the start resolution are not tested. `clusters_resolutions` holds at most 4 values.

The stage starts with clusters a little too small, so that the merge rule has pairs to merge. Then the counts
decide which clusters stay apart.

### Split selection

**The stage keeps the split that agrees best with all the others.**

- It compares every pair of splits with the ARI.
- It keeps the split with the highest mean ARI to the others: the medoid split.

### Cluster selection

**A cluster of the selected split stays only if at least `clusters_min_found` of the `clusters_splits` splits find
it again (5 of 10 by default).**

- A split finds the cluster when the cluster's best match in that split has a Jaccard index of at least 0.6
  (`clusters_min_jaccard`).
- A cluster stays if at least 5 of the 10 splits find it (`clusters_min_found`). The selected split counts as one
  of them.
- Each cluster that does not stay joins the kept cluster that most of its nuclei go to in the other splits.
- The final clusters are numbered by size. Cluster 0 is the largest.

## Cluster DGEs are descriptive

After the rules, the stage tests every pair of final clusters, and each cluster against the rest, on half B of the
selected split. These are the cluster DGEs.

- Use them to describe and name the clusters.
- Do not count them as a second test that two clusters differ, as the merges were chosen with the same half B.
- A pair that stayed apart by chance therefore looks different, and fold changes near the cut-off are too large.

## Limits of the test

- **Assumption.** The test assumes that a replicate shifts every cluster by the same amount. This is the standard
  pseudobulk assumption.
- **Fewer shared replicates, less power.** A pair with 1 shared replicate rests on one side-by-side comparison. Its
  count is a guide to the minimum, not a merge.
- **Indirect comparisons.** One model holds all clusters. So a comparison can also run through a third cluster C:
  (A − C) minus (B − C). This is valid only if C changes across replicates as A and B would. The merge rule uses it
  only together with at least the minimum of shared replicates.
- **Cluster DGEs.** The cluster DGEs do not test pairs with 0 shared replicates. Without a linking cluster, the
  estimate would depend on which replicate terms the fit drops, and so on the order of the replicate names. These
  pairs are labelled `sharing no replicate (cannot be tested)`.

## Repeatability

TopOMetry builds its neighbour index (hnswlib) on all cores. The order in which the threads add the nuclei changes
the index. So the graph of each half A, and so the clusters, can differ a little between runs with the same settings
and seed.

- Two runs of the same data gave close clusters (ARI > 0.8) with the default `clusters_min_found` (5). With a higher
  `clusters_min_found`, the final clusters can differ more: compare two runs before you rely on small clusters.
- A one-core build gives the same graph every time. On large datasets it is orders of magnitude slower. The clusters
  stage always uses all its cores and has no setting for this.
- The 2-D maps can also move a little between runs. They are for display only.
- The count splits themselves are seeded: the same seed gives the same halves A and B.

## References

Every package and method on this page, with versions and licences: [Citations](../citations.md).

- Count splitting: Neufeld A, Gao LL, Popp J, Battle A, Witten D. *Biostatistics* 25:270–287 (2024).
  [doi:10.1093/biostatistics/kxac047](https://doi.org/10.1093/biostatistics/kxac047)
- Negative binomial count splitting: Neufeld A, et al. arXiv:2307.12985 (2023).
  [doi:10.48550/arXiv.2307.12985](https://doi.org/10.48550/arXiv.2307.12985). countsplit 4.0.0
- edgeR: Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. *Nucleic Acids Res* 53:gkaf018 (2025).
  [doi:10.1093/nar/gkaf018](https://doi.org/10.1093/nar/gkaf018). Version 4.8.2
- Pseudobulk tests across replicates: Squair JW, et al. *Nat Commun* 12:5692 (2021).
  [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)
- TREAT (glmTreat): McCarthy DJ, Smyth GK. *Bioinformatics* 25:765–771 (2009).
  [doi:10.1093/bioinformatics/btp053](https://doi.org/10.1093/bioinformatics/btp053)
- TopOMetry: Sidarta-Oliveira D, Domingos AI, Velloso LA. *eLife* 13:100361 (2026).
  [doi:10.7554/eLife.100361](https://doi.org/10.7554/eLife.100361). Version 1.0.2
- Leiden: Traag VA, Waltman L, van Eck NJ. *Sci Rep* 9:5233 (2019).
  [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z). leidenalg 0.10.2
- hnswlib: Malkov YA, Yashunin DA. *IEEE Trans Pattern Anal Mach Intell* 42:824–836 (2020).
  [doi:10.1109/TPAMI.2018.2889473](https://doi.org/10.1109/TPAMI.2018.2889473). Version 0.8.0
