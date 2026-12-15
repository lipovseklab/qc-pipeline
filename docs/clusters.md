# Clusters stage

The clusters stage finds the clusters that the counts support, so that you do not choose a clustering resolution by
eye. Use its clusters and cluster DGEs to assign cell types. The programmes and communication stages use them.

The stage runs on the whole dataset and on each subset in `subsets`. Each of these is a **scope**. The scopes run side
by side, and each writes its own folder.

## Run it

1. Put the **biological** replicate (animal, pool or donor) in the `replicate` column of the samplesheet. Without it,
   the tests use one sample per nucleus ([see below](#no-replicate-column)).
2. Set `stop: clusters` in `run.yaml` (the later stages are not built yet).
3. Optional: add subsets. A subset is a name and either `column` + `values`, or `where`:

   ```yaml
   subsets:
     - {name: coastal, column: habitat, values: [coast, estuary]}
     - {name: deep, where: {zone: [abyssal, hadal], season: winter}}
   ```

   The name goes into column and file names (`cluster_coastal`, `clusters_coastal/`). Use letters, digits and `_`.
   Do not use `all`.

4. Run the pipeline. To start from an earlier run's outliers AnnData, add `--start clusters`:

   ```bash
   nextflow run lipovseklab/scstages -r <version> -profile ucl_myriad -params-file run.yaml
   ```

   An outdir that holds an earlier run stops the run at launch: use a new `outdir`, add `-resume`, or set
   `overwrite: true`.

5. Open `clusters/reports/clusters_report.html` (or `clusters_<subset>/reports/clusters_report_<subset>.html`).
   The tab **Clusters › Split process** shows which clusters the stage kept and which it merged.

## How it works

The stage uses count splitting (Neufeld et al. 2023, Biostatistics 25(1):270-287, doi:10.1093/biostatistics/kxac047,
and the negative binomial version, arXiv:2307.12985). Each count goes into two halves, A and B. The stage finds
clusters on half A and tests them on half B. Thus a test does not use the counts that made the clusters.

**Prepare (once per scope):**

1. Keep the nuclei with `qc_pass` (all nuclei if the column is not there) that are in the scope.
2. Remove genes detected in fewer than `clusters_min_cells_per_gene` of these nuclei.
3. Run TopOMetry on the full counts: the basis, the graph and the 2-D maps of the scope. With `clusters_basis: auto`,
   the basis is the winner of TopOMetry's geometry-preservation scores.
4. Make the dispersion groups ([see below](#dispersion-groups)): Leiden at `clusters_dispersion_resolution` on the
   scope's graph (seed `seed`, `qc_leiden`), or the obs column `clusters_dispersion_groups`. They go into
   `dispersion_group[_<subset>]`.

**Each split (`clusters_splits` splits, seeds `seed`, `seed` + 1, …):**

1. Split the raw counts into halves A and B. Each gene's overdispersion is estimated within each dispersion group ×
   replicate (the group alone without a replicate column).
2. Make the TopOMetry graph of half A on the scope's basis, from the genes in at least 3 nuclei of half A. Make
   Leiden clusters at each of `clusters_resolutions`.
3. Find the neighbouring clusters: two clusters are neighbours when more than `clusters_min_share` of the graph weight
   of one goes to the other.
4. Test each neighbour pair on half B with edgeR: glmTreat against a 2^`clusters_lfc`-fold change.

**Combine the splits:**

1. **Start resolution.** The first of `clusters_resolutions` at which the median number of merged pairs over the
   splits is above 0, i.e. at least half the splits merge a pair. If there is none, the last.
2. **Rule 1: merge.** In each split, two neighbours with 0 genes beyond the fold change (FDR < `clusters_fdr`) merge.
3. **Rule 2: medoid.** The stage keeps the split that agrees best with all the others (highest mean adjusted Rand
   index).
4. **Rule 3: reproducible.** A cluster of the medoid split stays if at least `clusters_min_found` splits find it
   (best Jaccard ≥ `clusters_min_jaccard`). Each other cluster joins the kept cluster that most of its nuclei go to
   in the other splits.
5. The final clusters are numbered by size: 0 is the largest.

**Cluster DGEs (half B of the medoid split):**

- every pair of final clusters;
- each cluster against the rest (markers): with replicates, the mean of the other clusters; without, the pooled
  nuclei of the other clusters (one group, so large clusters weigh more). And the genes higher in a cluster than in every other
  cluster it was tested against (`unique`; `min_logFC_vs_others` covers the same clusters);
- camera on GO biological process, for each pair and each cluster against the rest, when the species file gives the
  GO gene sets (`bin/helpers/fetch_resources.py`). Only sets of 15–500 tested genes are used (fixed in
  `bin/clusters_edger.R`).

**What the cluster DGEs can show.** Rule 1 is the test that two neighbours differ. The cluster DGEs are a new fit on
the final clusters, after the merges were chosen with the same half B. They are descriptive: a pair that passed by
chance looks different, and the fold changes of genes near the cut-off are too large. Use the cluster DGEs to describe
and name the clusters. Do not count them as a second test that two clusters differ.

### Tests and their labels

Each test has a label in the `test` column of the tables:

| label | when | sample | model |
|---|---|---|---|
| `paired` | the two clusters share at least `clusters_min_replicates` replicates | the nuclei of one cluster in one replicate (pseudobulk) | `~ 0 + cluster + replicate` |
| `across replicates` | they share fewer | the same | the same; the replicate columns that cannot be estimated are dropped (`fit_info.txt`) |
| `nucleus-level` | there is no replicate column | one nucleus | `~ 0 + cluster` |
| `sharing no replicate (cannot be tested)` | cluster DGEs only: they share no replicate | – | not tested |

A pair `across replicates` is not merged by rule 1: its difference can also be a difference between replicates.
Rule 1 does not use its test. The cluster DGEs do test it, and label it `across replicates`, if the two clusters share
at least 1 replicate. A pair that shares none is not tested in the cluster DGEs either: no gene or GO rows, empty
counts in `pair_summary.csv.gz`, and the label `sharing no replicate (cannot be tested)`. The rule 1 table
(`merge_tests.csv.gz`) keeps the label `across replicates` for it, with `replicates` 0. The cluster's markers against
the rest still use every cluster.

The rule 1 step still tests each `across replicates` pair that shares at least 1 replicate, with the same fit as the
`paired` pairs, and writes its glmTreat gene count to `de_treat_unpaired` (`merge_tests.csv.gz`; empty for every
other pair). This is the test rule 1 would make at a lower `clusters_min_replicates`: the same fit and contrast. The
count is reported only: rule 1 reads only `de_treat`, so the clusters do not change. It shows how many pairs would
merge at a lower minimum (`splits_summary.csv` and the report's start-resolution table).

A pair whose clusters share no replicate (with at least `clusters_min_nuclei` nuclei of each) is never tested by
rule 1, at any minimum. Its `de_treat_unpaired` is empty, and the summary counts it as "sharing no replicate". The fit
could still give a number, but it would not be a direct comparison. If other clusters link the two through shared
replicates, the number is indirect: it assumes every cluster changes the same way across replicates. If no cluster
links them, it depends on which replicate terms the fit drops. Marker genes decide these pairs, not a test.

A pseudobulk sample with fewer than `clusters_min_nuclei` nuclei is not used. A replicate counts as shared only with
enough nuclei in both clusters. Without a replicate column, a cluster with fewer than `clusters_min_nuclei` nuclei is
not used. A pair that loses a cluster this way is not tested, so rule 1 does not merge it: a cluster of a few nuclei
has no power, and would otherwise merge with all its neighbours.

### Dispersion groups

The split needs each gene's overdispersion: how much more its counts vary than chance alone gives. The stage
estimates it around an expected count for each nucleus: the rate of the nucleus's group in its replicate × the
nucleus's size factor (method of moments). The groups decide what counts as noise:

- **Too coarse** (the replicate only): differences between cell types count as noise. The overdispersion is too high,
  the halves become negatively correlated, and real differences shrink in half B. Rule 1 then merges too often.
- **Too fine**: part of a real difference goes into the group rates. The overdispersion is a little low, the halves
  share some signal, and rule 1 merges a little less (more clusters that are not real).

Near the cell-type level both errors are small. A little too coarse leans towards merging, the safer side; only a
grouping far too coarse, such as the replicate alone, makes rule 1 merge real clusters.

The default is Leiden at `clusters_dispersion_resolution` (0.4) on the scope's own graph: about the level of the main
cell types. Set `clusters_dispersion_groups` to an obs column (e.g. your cell-type labels) to use it instead. The
groups only set the split. They are not clusters: they are never merged or kept. The record
(`uns['<record>']['dispersion']`) and the Methods tab give the number of groups and their sizes. A small group has
little weight, because the overdispersion is one value per gene over all nuclei.

The QC stage's clusters (`cluster_qc`) are not used: they are made on every nucleus before the outlier filter and,
for a subset, on the whole data.

### No replicate column

Without a replicate, the tests use one sample per nucleus, with the same rules: filterByExpr, the quasi-likelihood fit
and glmTreat. Each test uses at most `clusters_max_nuclei` random nuclei per cluster (seeded per cluster, so the
sample does not depend on the number of cores). A gene is tested only if at least 10% of the nuclei of the smaller
cluster detect it (fixed in `bin/clusters_edger.R`).

p-values are smaller than with replicates, because nuclei of one animal are not independent. The report says so.

### Repeatability

TopOMetry builds its neighbour index (hnswlib) on all cores. The order in which the threads add the nuclei changes the
index, so the graph and the clusters can differ a little between runs with the same settings and seed. On the test
data, two runs gave a cluster ARI of 0.84-1.0 across the resolutions, and 1.0 at the chosen resolution. A one-core
build gives the same graph every time, but on large datasets it is many times slower, so the pipeline does not use
it. The 2-D maps (MAP, PaCMAP) can also move a little between runs; they are for display only.

## Outputs

Each scope writes a folder: `clusters/` for the whole data, `clusters_<subset>/` for a subset. `<record>` is
`clusters` or `clusters_<subset>`.

| file | what |
|---|---|
| `anndatas/adata_<record>.h5ad` | the scope's nuclei and genes: log-normalised `X`, raw counts in `layers['counts']`, the final cluster (`cluster[_<subset>]`) and its support (the share of splits that found it), the dispersion groups (`dispersion_group[_<subset>]`), the TopOMetry basis, graph and maps, and the record `uns['<record>']` |
| `reports/clusters_report[_<subset>].html` | the clusters report: one self-contained page |
| `tables/<record>.xlsx` | one tab per cluster: its markers and GO sets against the rest; an info tab |
| `tables/lineage.csv` | each start cluster of the medoid split, through rule 1 and rule 3, to its final cluster |
| `tables/clusters_summary.csv` | each cluster after rule 1: nuclei, median best Jaccard, splits found in, kept or merged |
| `tables/splits_summary.csv` | for each split and resolution: clusters, pairs tested, merged and not tested, and the `across replicates` pairs that share a replicate with 0 genes (would merge if tested) or share no replicate (cannot be tested); reported only, empty without a replicate column |
| `tables/ari.csv`, `splits.csv.gz` | the adjusted Rand index between splits; each nucleus's clusters in each split |
| `tables/merge_tests.csv.gz` | every rule 1 test of every split and resolution, and whether it merged its pair; `de_treat_unpaired` for the `across replicates` pairs that share a replicate (reported only) |
| `tables/dge_pairs.csv.gz`, `pair_summary.csv.gz` | the cluster DGEs for each pair of final clusters, and the gene counts per pair |
| `tables/dge_markers.csv.gz` | each cluster against the rest, with `unique`, `pct_in` and `pct_out` |
| `tables/camera_go.csv.gz` | GO sets for each pair and each cluster against the rest |
| `tables/cluster_logcpm.csv.gz` | the mean log CPM of each gene in each cluster |
| `topographs/topograph_<subset>.pkl` | the scope's TopOGraph (full counts) |
| `topographs/topograph_<subset>_split<seed>.pkl` | the medoid split's TopOGraph (half A); every split's with `clusters_save_topographs: all`. None with the PCA basis |

Every long table has a `subset` column first, so the tables of all scopes can be joined. `ari.csv` (split × split)
and `cluster_logcpm.csv.gz` (gene × cluster) are matrices: they have no `subset` column.

## Settings

See the Clusters section of the [Settings page](reference/settings.md). The replicate column comes from the samplesheet.

TopOMetry and Leiden use the QC stage's settings, for the full counts and for every half A: `qc_n_neighbors`,
`qc_id_*`, `qc_pca_comps`, `qc_pca_npcs`, `qc_n_hvgs`, `qc_projections` and `qc_leiden`. The stage record and the
workbook's info tab list them with the `clusters_*` settings.

## Resources

`conf/base.config` sets the cores, memory and time by label:

| job | label |
|---|---|
| `clusters_prepare`, `clusters_split` | `process_high` |
| `clusters_test`, `clusters_dge` | `process_medium` |
| `clusters_combine`, `clusters_finish`, `clusters_report` | `process_low` |

A job that stops for memory or time runs once more, with twice the memory and time.
