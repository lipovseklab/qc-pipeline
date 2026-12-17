# Clusters

The clusters stage finds the clusters that the counts support, and the genes that mark each one. Use its clusters and
cluster DGEs (differential gene expression) to name the cell types. The programmes and communication stages use the
clusters too.

How the clusters are tested is on its own page: [Testing clusters with count splitting](../concepts/count-split.md).

## Tools used

This stage would not be possible without the packages below. Please cite them when you use the results
([Citations](../citations.md)).

| Package | What it does here | Version | Licence |
|---|---|---|---|
| [edgeR](https://bioconductor.org/packages/edgeR) | the tests on half B (quasi-likelihood fit, glmTreat), the cluster DGEs | 4.8.2 | GPL-2.0+ |
| [limma](https://bioconductor.org/packages/limma) | camera gene-set tests | 3.66.0 | GPL-2.0+ |
| [TopOMetry](https://github.com/davisidarta/topometry) | the basis, graphs and maps of each scope and each half A | 1.0.2 | MIT |
| [leidenalg](https://github.com/vtraag/leidenalg), [python-igraph](https://python.igraph.org) | Leiden clusters | 0.10.2, 0.11.9 | GPL-3.0+, GPL-2.0+ |

The stage also uses [Scanpy](https://scanpy.readthedocs.io) 1.12.5 (normalisation, gene filter),
[anndata](https://anndata.readthedocs.io) 0.12.10, [scikit-learn](https://scikit-learn.org) 1.8.0 (adjusted Rand
index), [R](https://www.r-project.org) 4.5.3 (runs edgeR and limma), [NumPy](https://numpy.org) 2.4.2 and
[pandas](https://pandas.pydata.org) 2.3.3. Each report's Provenance tab gives the versions of your run.

Count splitting follows [Neufeld et al. 2024](https://doi.org/10.1093/biostatistics/kxac047). The scstages split, in Python, gives the same result as the R package
[countsplit](https://anna-neufeld.github.io/countsplit/) 4.0.0. Please cite Neufeld et al. 2024 for it.

## Process

For the whole data and for each subset (each is a scope, with its own output folder):

1. **Prepare.** Keep the nuclei that passed QC (`qc_pass`) and belong to the scope. Remove genes found in fewer than 3
   of them (`clusters_min_cells_per_gene`). Run TopOMetry on the full counts: the basis, the graph and the 2-D maps.
2. **Dispersion groups.** Make Leiden clusters at resolution 0.4 on the scope's graph, or use your column. The
   count split uses them to estimate each gene's theta. See [Estimating dispersion](../concepts/estimating-dispersion.md).
3. **Split.** Make 10 count splits. In each, cluster half A at each start resolution. Test neighbouring clusters on
   half B, one resolution at a time, until at least half of the splits merge a pair.
4. **Combine.** Apply the cluster merge rule, split selection and cluster selection. Number the final clusters by
   size.
5. **Identify the cluster DGEs.** On half B of the selected split, test:
    - every pair of final clusters
    - each cluster against the rest (marker genes). With replicates, "the rest" is the mean of the other clusters,
      so each cluster counts the same. Without replicates, "the rest" is the nuclei of the other clusters, up to
      1,000 in all (`clusters_max_nuclei`). Above that cap, each other cluster gives an equal share. A smaller
      cluster gives all its nuclei
    - the genes unique to each cluster (`unique`): significantly higher in the cluster in each of its pairwise
      tests (quasi-likelihood F-test, FDR below the cut-off). Pairs that were not tested do not count
    - [camera](https://doi.org/10.1093/nar/gks461) on [GO gene sets](../reference/resources.md#go-biological-processes),
      for each pair and each cluster against the rest, when the GO file is there.

   With replicates, one edgeR fit serves every test. The tests run in tasks of `clusters_dge_chunk_size` contrasts
   each (a contrast is a pair, or a cluster against the rest).
6. **Report.** Write the clusters report, the tables and the workbook.

## Running the stage

1. Put the biological replicate in the samplesheet's `replicate` column, if you have one. See
   [Replicates and batches](../concepts/replicates.md).
2. Optional: add subsets in the params file (see [Stage overview](index.md#scopes-and-subsets)).
3. Optional: get the GO gene sets (see [Resource files](../reference/resources.md)).
4. Run the pipeline. The clusters stage runs after outliers. To start here from a saved AnnData, set
   `start: clusters` and `adata` (see [Starting from a saved AnnData](index.md#starting-from-a-saved-anndata)).
   An outdir that holds an earlier run stops the run at launch: use a new `outdir`, add `-resume`, or set
   `overwrite: true` (see [Running again into the same folder](index.md#running-again-into-the-same-folder)).
5. Open `clusters/reports/clusters_report.html`. See [Clusters report](clusters-report.md).

## The input AnnData

With `start: clusters`, the input AnnData must have:

- raw counts, in `layers['counts']`, `.raw` or X
- the obs columns that your settings name: the subset columns, `clusters_dispersion_groups` and `clusters_describe`.

Optional: `qc_pass` (without it, every nucleus is used) and the replicate column.

- The launch check only checks that the `clusters_dispersion_groups` column is there. The stage checks its values in
  each scope before TopOMetry runs.
- A replicate column named `dispersion_group` or `dispersion_group_<subset>` stops the run at launch: the stage writes
  these columns.

## Key features

| Report tab | Look for |
|---|---|
| Clusters › Final splits | agreement between the splits (ARI), and the final clusters on the map |
| Clusters › Split process | the start resolution table, and which clusters the merge rule and cluster selection kept |
| Clusters › DE dot plot | the genes unique to each cluster |
| Clusters › DE contrasts | the genes and GO sets that differ between a cluster and its closest clusters |

## Options

You can change these options to suit your data.

| Setting | Default | Change it when |
|---|---|---|
| `subsets` | none | you want to identify clusters for only a part of the data, for example one cell type |
| `clusters_min_replicates` | 3 | many pairs share too few replicates (the report counts them). Lower only with a reason: fewer replicates, less power |
| `clusters_resolutions` | 0.6, 0.8, 1.0 | the stage uses the last value and still merges nothing: add a higher value |
| `clusters_lfc` | 1 (2-fold change) | you want the merge rule to need larger differences (higher) or smaller ones (lower) |
| `clusters_describe` | none | you want an obs column (for example, earlier labels) shown next to each cluster |
| `clusters_dispersion_groups` | none (Leiden at `clusters_dispersion_resolution`, 0.4) | you have trusted cell-type labels to estimate theta within. See [Estimating dispersion](../concepts/estimating-dispersion.md) |
| `clusters_max_nuclei` | 1,000 | no replicate column, and tests are slow |
| `clusters_save_topographs` | `selected` | you want the TopOGraph of every split: set `all` (large files) |

TopOMetry and Leiden use the QC stage's settings (`qc_n_neighbors`, `qc_id_*`, `qc_pca_*`, `qc_n_hvgs`,
`qc_projections`, `qc_leiden`). All settings: [Settings](../reference/settings.md#clusters).

## Outputs

Each scope writes a folder: `clusters/` for the whole data, `clusters_<subset>/` for a subset. `<record>` is
`clusters` or `clusters_<subset>`.

Main files:

| File | What it holds |
|---|---|
| `anndatas/adata_<record>.h5ad` | the scope's nuclei, with the final clusters, their support and the TopOMetry maps (details below) |
| `reports/clusters_report[_<subset>].html` | the clusters report |
| `tables/<record>.xlsx` | one tab per cluster with its marker genes and GO sets against the rest, and an info tab |

Tables in `tables/`:

| File | What it holds |
|---|---|
| `dge_markers.csv.gz` | each cluster against the rest, with `unique`, `pct_in`, `pct_out` |
| `dge_pairs.csv.gz`, `pair_summary.csv.gz` | the DGEs of each pair of final clusters, and the gene counts per pair |
| `camera_go.csv.gz` | GO sets of each pair and of each cluster against the rest |
| `cluster_logcpm.csv.gz` | mean log CPM of each gene in each cluster |
| `clusters_summary.csv`, `lineage.csv` | each cluster through the merge rule, and each start cluster to its final cluster |
| `splits_summary.csv`, `merge_tests.csv.gz` | per split and resolution, the counts of pairs tested and merged, and (`merge_tests`) every test |
| `ari.csv`, `splits.csv.gz` | agreement between splits, and each nucleus's cluster in each split |

The AnnData holds log-normalised `X`, raw counts in `layers['counts']`, the final cluster (`cluster[_<subset>]`),
its support (the share of splits that found it), the dispersion groups (`dispersion_group[_<subset>]`), the TopOMetry
basis, graph and maps, and the record `uns['<record>']`. `topographs/` holds the scope's TopOGraph and the selected
split's (none with `clusters_basis: pca`).

Every long table has a `subset` column first, so you can join the tables of all scopes.

## Known limits

!!! note "Pairs that share no replicate are not tested"
    Two clusters with no replicate in common cannot be compared directly: every difference between them could also
    be a difference between replicates. The cluster DGEs do not test these pairs. They are labelled
    `sharing no replicate (cannot be tested)`, with no gene rows and blank counts in `pair_summary.csv.gz`. Use the
    marker genes against the rest for these clusters. See
    [Pair testing](../concepts/count-split.md#pair-testing).

- Without a replicate column, the tests use nuclei as samples, and the p-values are underestimated: they are reported as smaller than the data support. See
  [Testing clusters › Without a replicate column](../concepts/count-split.md#without-a-replicate-column).
- When more than half of the tested pairs are across replicates, cluster and replicate are confounded. The report
  then warns on the cluster tabs: read the gene lists as descriptive. See
  [Replication warnings](clusters-report.md#replication-warnings).
- The split check flags dispersion groups that look too coarse. It is a note, not a stop. See
  [Estimating dispersion › Checking the groups](../concepts/estimating-dispersion.md#checking-the-groups).
- Gene sets of 15 to 500 tested genes only (fixed). Without a replicate column, a gene is tested only if 10% of the
  nuclei of the smaller cluster detect it (fixed).
- The graphs and the clusters can differ a little between runs with the same settings and seed. TopOMetry builds its
  neighbour index on all cores, and the thread order changes it. On the test data, two runs gave a cluster ARI of
  0.84 to 1.0 across the resolutions, and 1.0 at the chosen resolution. The clusters stage has no setting for a
  one-core build. See [Count splitting › Repeatability](../concepts/count-split.md#repeatability).

## Resources

| Task | Size label |
|---|---|
| `clusters_prepare`, `clusters_split` | `process_high` |
| `clusters_test`, `clusters_dge_chunk` | `process_medium`, with 24 h |
| `clusters_dge_fit` | `process_medium`, with 1 core and 24 h |
| `clusters_dge_combine` | `process_medium` |
| `clusters_combine`, `clusters_finish`, `clusters_report` | `process_low` |

## References

Every package and its licence is listed on [Citations](../citations.md).

- Count splitting: Neufeld A, Gao LL, Popp J, Battle A, Witten D. *Biostatistics* 25:270–287 (2024).
  [doi:10.1093/biostatistics/kxac047](https://doi.org/10.1093/biostatistics/kxac047)
- edgeR: Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. *Nucleic Acids Res* 53:gkaf018 (2025).
  [doi:10.1093/nar/gkaf018](https://doi.org/10.1093/nar/gkaf018). Version 4.8.2
- camera: Wu D, Smyth GK. *Nucleic Acids Res* 40:e133 (2012).
  [doi:10.1093/nar/gks461](https://doi.org/10.1093/nar/gks461). limma 3.66.0
- TopOMetry: Sidarta-Oliveira D, Domingos AI, Velloso LA. *eLife* 13:100361 (2026).
  [doi:10.7554/eLife.100361](https://doi.org/10.7554/eLife.100361). Version 1.0.2
- Leiden: Traag VA, Waltman L, van Eck NJ. *Sci Rep* 9:5233 (2019).
  [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z). leidenalg 0.10.2
- GO gene sets: Merico D, Isserlin R, Stueker O, Emili A, Bader GD. *PLoS One* 5:e13984 (2010).
  [doi:10.1371/journal.pone.0013984](https://doi.org/10.1371/journal.pone.0013984)
