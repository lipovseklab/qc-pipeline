# Clusters: count-split cluster checks

Step `cluster_checks` finds the clusters that the counts support, so that you do not choose a clustering resolution by
eye. Use its clusters and cluster DGEs to assign cell types, and as the clusters of step `analysis`.

This page is about clusters, not about cNMF. Today the step runs inside the cNMF steps, on the subsets of step
`cluster`. Use the subset `- {}` for the whole dataset.

## Run it

1. Run step `cluster` (see [cnmf.md](cnmf.md)). It makes the subsets and runs TopOMetry.
2. Add `replicate` to the `cnmf:` block of `run.yaml`: the obs column with the **biological** replicate (animal, pool
   or donor). The step does not guess it.
3. Set `step: cluster_checks` and run the same command, with the same `outdir`:

   ```bash
   nextflow run lipovseklab/qc-pipeline -r <version> -profile ucl_myriad -params-file run.yaml
   ```

4. Look at `cluster_checks/clusters.csv` and `lineage.csv`: which clusters the step kept, and which it merged.
5. To use these clusters in step `analysis`, add `cluster_labels` and `clusters` (see
   [below](#use-the-clusters-in-step-analysis)).

A subset of 50,000 nuclei takes about 1 hour on Myriad.

## How it works

Step `cluster_checks` tests the clusters of step `cluster`. A cluster that the counts do not support merges with a
neighbour. The step uses count splitting (Neufeld et al. 2024, Biostatistics 25(1):270-287,
doi:10.1093/biostatistics/kxac047, and the negative binomial version, arXiv:2307.12985). Each count goes into two
halves, A and B. The step finds clusters on half A and tests them on half B. Thus the test does not use the same
counts that made the clusters.

**What each split does:**

1. Split the raw counts into halves A and B. The step estimates the overdispersion in each group of
   `countsplit_theta_groups` × `replicate`.
2. Run TopOMetry on half A and make multiscale Leiden clusters.
3. Find the pairs of neighbouring clusters on the half-A graph.
4. Test each pair on half B with edgeR: a pseudobulk for each cluster × replicate, design `~ 0 + cluster + replicate`,
   glmTreat against a 2-fold change.

**How the step combines the splits:**

1. **Start resolution.** Start slightly over-clustered, then merge down. The step starts at `countsplit_start`. If no
   pair merges (median over the splits), it tries the next resolution, up to `countsplit_max_start`.
2. **Rule 1: merge.** In each split, two neighbours with 0 genes beyond the fold change merge.
3. **Rule 2: medoid.** The step keeps the split that agrees best with all the others (highest mean adjusted Rand
   index).
4. **Rule 3: reproducible.** The step keeps a cluster of the medoid split if it is found in at least
   `countsplit_min_found` splits. Each other cluster merges into the cluster that most of its cells go to.
5. **Cluster DGEs.** edgeR tests every pair of final clusters on half B of the medoid split. A cluster whose
   samples all have fewer than `countsplit_min_nuclei` nuclei is left out, with a warning. If `gmt` is given,
   camera tests the GO sets for each pair.

**What the cluster DGEs can show.** Rule 1 is the test that two neighbours differ: half A made the clusters and
half B tested them. The cluster DGEs are a new fit on the final clusters, after the merges were chosen with the same
half B. They are descriptive: you only see the neighbour pairs that passed, a pair that passed by chance looks
different, and the fold changes of genes near the cut-off are too large. Use the cluster DGEs to describe and name
the clusters. Do not count them as a second, separate test that two clusters differ.

When clusters and replicates fall into separate groups (for example clusters found only at some ages, when each age
is a different replicate), the edgeR design is not of full rank. The step then drops the replicate columns that
cannot be estimated, and writes them in `fit_info.txt`. A pair in fewer than `countsplit_min_replicates` shared
replicates has the kind "cell type + age" in `pairs.csv`: its difference can come from the replicates too.

TopOMetry's nearest-neighbour search runs in parallel and is not fully reproducible. Two runs can give slightly
different clusters.

## Use the clusters in step `analysis`

Step `analysis` shows these results in the cluster tab of `report.html` only when its clusters are the count-split
clusters. So add these two settings to the subset; they also make the usage summaries use these clusters.
`cluster_labels` must be an absolute path:

```yaml
cluster_labels: /home/<user>/Scratch/my-analysis/results/cnmf/<tag>/cluster_checks/clusters_countsplit.csv
clusters: clusters_countsplit
```

## Outputs

The step writes these files in `<outdir>/cnmf/<tag>/cluster_checks/`:

| file | what |
|---|---|
| `clusters_countsplit.csv` | the final cluster of each cell. Use it as `cluster_labels` |
| `clusters.csv` | each cluster of the medoid split: nuclei, cell types, median best Jaccard, splits found in, kept or merged |
| `lineage.csv` | each start cluster, through rule 1 and rule 3, to its final cluster |
| `merges.csv` | each merge and the rule that made it |
| `start_resolution.csv` | the median number of merged pairs at each start resolution |
| `merges_per_split.csv` | clusters, pairs tested, pairs merged and pairs not tested, for each split |
| `ari.csv` | the adjusted Rand index between each two splits |
| `pairs.csv`, `pairwise_de.csv.gz` | the cluster DGEs: genes for each pair of final clusters |
| `unique_markers.csv` | genes higher in one cluster than in every other cluster |
| `logcpm.csv` | the mean log CPM of each gene in each cluster |
| `camera.csv.gz` | GO sets for each pair. Without `gmt`, the table has no rows |
| `meta.json`, `fit_info.txt` | the settings, the seeds, the medoid split and the package versions |

## Settings

All settings go in the `cnmf:` block of the dataset in `run.yaml`, as for the other steps. A setting inside a subset
replaces it for that subset only. Only `replicate` has no default.

| setting | default | what |
|---|---|---|
| `replicate` | — | the obs column with the **biological** replicate. The step needs it |
| `countsplit_splits` | `10` | the number of count splits (seeds 0 to n − 1) |
| `countsplit_start` | `0.6` | the first start resolution of the multiscale clusters on half A |
| `countsplit_max_start` | `1.0` | the highest start resolution. See [Cluster checks](#cluster-checks) |
| `countsplit_theta_groups` | `topo_clusters_ms_res0.4` | the obs column of the groups that the overdispersion is estimated in, for each replicate |
| `countsplit_min_share` | `0.02` | two clusters are neighbours when this share of the graph weight of one goes to the other |
| `countsplit_lfc` | `1` | merge rule: the log2 fold change that glmTreat tests against (1 means 2-fold) |
| `countsplit_fdr` | `0.05` | merge rule: the FDR. Two neighbours with 0 genes beyond the fold change merge |
| `countsplit_min_replicates` | `3` | two clusters in fewer shared replicates are not tested and do not merge |
| `countsplit_min_jaccard` | `0.6` | a cluster is found in another split when its best Jaccard index there is at least this |
| `countsplit_min_found` | `6` | the pipeline keeps a cluster that it finds in at least this number of splits (itself included) |
| `countsplit_min_nuclei` | `10` | a pseudobulk sample (cluster × replicate) with fewer nuclei is not used, in the merge tests and the cluster DGEs. A replicate counts as shared only with enough nuclei in both clusters |

## Resources

`conf/base.config` sets the cores, memory and time of the four jobs:

| job | what | cores, memory, time |
|---|---|---|
| `cluster_checks_split` | one split: TopOMetry on half A | 8, 32 GB, 6 h |
| `cluster_checks_test` | the edgeR tests of one split | 4, 8 GB, 2 h |
| `cluster_checks_combine` | the rules, over all splits | 2, 32 GB, 2 h |
| `cluster_checks_dge` | the cluster DGEs | 4, 16 GB, 4 h |

One split of a subset of 50,000 nuclei takes about 50 minutes on 8 cores. A job that stops for memory or time runs
once more, with twice the memory and time.
