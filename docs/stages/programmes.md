# Programmes

The programmes stage finds gene expression programmes (GEPs: sets of genes that are used together) with
[cNMF](https://doi.org/10.7554/eLife.43803) (consensus non-negative matrix factorisation;
[GitHub](https://github.com/dylkot/cNMF)). It chooses the number of programmes, k, by a rule. Then it describes
each programme: which clusters use it, its genes, and enriched gene sets.

- How k is chosen: [Choosing the number of programmes](../concepts/choosing-k.md).
- How to judge a programme: [Interpreting programmes](../concepts/interpreting-programmes.md).

## Tools used

This stage would not be possible without the packages below. Please cite them when you use the results
([Citations](../citations.md)).

| Package | What it does here | Version | Licence |
|---|---|---|---|
| [cNMF](https://github.com/dylkot/cNMF) | the factorisations and the consensus programmes | 1.7.1 | MIT |
| [decoupler](https://decoupler.readthedocs.io) | gene-set enrichment (ULM) | 2.3.1 | BSD-3-Clause |

The stage also uses [Scanpy](https://scanpy.readthedocs.io) 1.12.5 (marker and programme scores per nucleus,
`score_genes`), [scikit-learn](https://scikit-learn.org) 1.8.0 (NMF and k-means inside cNMF),
[anndata](https://anndata.readthedocs.io) 0.12.10, [NumPy](https://numpy.org) 2.4.2,
[pandas](https://pandas.pydata.org) 2.3.3, and [Plotly](https://plotly.com/python/) 7.2.0,
[Jinja](https://jinja.palletsprojects.com) 3.1.6 and [openpyxl](https://openpyxl.readthedocs.io) 3.1.5 for the report
and the Excel workbook. Each report's Provenance tab gives the versions of your run.

The k rule, the threshold per k (the first gap), the active clusters
([Kneedle](https://doi.org/10.1109/ICDCSW.2011.20)) and the marker rule
([Tsukahara et al. 2021](https://doi.org/10.1016/j.cell.2021.11.022)) are implemented in scstages. They follow the
cited methods (see References).

## Process

For the whole data and for each subset (each scope has its own output folder):

1. **Prepare.** Take the scope's nuclei (those with a cluster label) and the clusters stage's highly variable genes.
   Make the [k grid](#the-k-grid). Run `cnmf prepare` on the raw counts. A nucleus with no counts on these genes gets
   no usage, and the report counts these nuclei.
2. **Factorise.** Run cNMF `programmes_n_iters` times (100) for each k of the grid. Each task runs
   `programmes_stride` factorisations (10) on one core.
3. **Choose k.** Apply the [k rule](#the-k-rule), or use `programmes_selected_k`.
4. **Consensus.** Build the programmes of the chosen k, after [cNMF thresholding](#cnmf-thresholding).
5. **Describe.** For each programme, find:
    - its usage in each nucleus
    - eta², the share of the usage variance that lies between clusters
    - its active clusters
    - its marker genes and programme genes
    - a marker score and a programme score for each nucleus
    - two enrichments: by score and within cluster
6. **Report.** Write the programmes report, the tables and the workbook.

## Rules

Full details and examples: [Choosing the number of programmes](../concepts/choosing-k.md).

### The k grid

The k grid is the list of k values that cNMF runs.

- The grid starts at the number of clusters, rounded up to the step (`programmes_k_step`, default 10).
- It has 6 values (`programmes_k_steps`), each one step apart.
- Example: 17 clusters give 20, 30, 40, 50, 60, 70.
- `programmes_k` replaces the grid with your own values.

### The k rule

The rule increases k step by step. It stops at the first step that adds no new reliable programme.

- **Reliable:** at least a share r of the runs find the programme. The largest value of
  `programmes_k_rule_reproducibility` (default 0.9) gives k. The report also shows the other values (default 0.8),
  for information.
- **New:** a reliable programme with no match at the previous k of the grid.
- The rule picks the k before the first step that adds no new reliable programme.
- If no step stops the rule, the stage uses the last usable k.

### cNMF thresholding

Before it builds the consensus, cNMF leaves out the run components that are far from all the others. The local
density threshold sets which ones.

- The stage sets the threshold for each k, in the first gap above the main peak of that k's histogram of local
  densities: the middle of the first run of 2 or more empty bins (60 bins, as the report draws them).
- If there is no gap, or the cut would leave out half of the components or more, or keep fewer than k, the stage
  keeps every component.
- The rule is permissive on purpose: a cut in the tail keeps a few outlier components, which matters less than a
  cut in the main group, which drops real ones.
- `programmes_threshold` sets one threshold for every k instead. A k where it keeps fewer than k components is
  left out of the k rule.

## Running the stage

1. Run the clusters stage first, or start from an AnnData that has its outputs (below).
2. Optional: set `programmes_order` to an ordered obs column, for example age.
3. Optional: set `programmes_group` to a column that splits the heatmap rows into blocks, for example tissue.
4. Optional: get the gene sets for the enrichment (see [Resource files](../reference/resources.md)). Without them,
   the stage skips the enrichment.
5. Run the pipeline. A run without labels stops after this stage.
6. Open `programmes/reports/programmes_report.html` (see [Programmes report](programmes-report.md)). The tab
   **Programmes › Choosing k** shows how k was chosen.

## The input AnnData

With `start: programmes`, the input AnnData must have:

- raw counts in `layers['counts']` (or `.raw`), for cNMF
- log-normalised counts in `X` (normalise total, then natural log1p), for the gene tests and the scores. The input
  check stops a run with log2 or log10 values. If the check cannot tell the base, it warns and assumes the natural
  log.

And for each scope (the whole data and each subset):

- `cluster[_<subset>]`: the nuclei with a label that pass QC are the scope's nuclei
- the basis and 2-D map of the clusters stage (`X_basis[_<subset>]`, `X_projection[_<subset>]`)
- `highly_variable[_<subset>]` in `var`, unless `programmes_hvgs` gives a gene list.

Optional: `qc_pass`. The stage uses only nuclei with `qc_pass`, and records how many labelled nuclei failed QC
(`uns['programmes[_<subset>]']['qc']`). Without the column, it uses every nucleus within a cluster and warns.

One AnnData holds every scope. The input check names anything that is missing before a task runs. A new run of the
stage replaces only the programmes columns of the scopes it runs.

The report names the clusters as the clusters stage did (`clusters_describe`, from its record in `uns`). An AnnData
without that record gives the cluster labels only.

## Options

You can change these options to suit your data.

| Setting | Default | Change it when |
|---|---|---|
| `programmes_selected_k` | none (the rule) | you want a k other than the rule's, e.g. `{all: 40}` |
| `programmes_k_steps` | 6 | the report's chosen k says that every step added a new reliable GEP: add steps. With `programmes_k` set, add k values there instead |
| `programmes_k_step` | 10 | you want a finer or coarser grid |
| `programmes_k` | from the clusters | you want your own k values |
| `programmes_order` | none | you have an ordered condition, for example age |
| `programmes_group` | none | you want the heatmap rows in blocks, for example by tissue |
| `programmes_stride` | 10 | factorisation tasks run out of time (24 h each). Lower it: each task then runs fewer factorisations, and the stage runs more tasks |

All settings: [Settings](../reference/settings.md#programmes-cnmf).

## Outputs

Each scope writes a folder: `programmes/` for the whole data, `programmes_<subset>/` for a subset. `<record>` is
`programmes` or `programmes_<subset>`.

Main files:

| File | What it holds |
|---|---|
| `anndatas/adata_<record>.h5ad` | the clusters AnnData of the scope, with the columns below |
| `reports/programmes_report[_<subset>].html` | the programmes report |
| `tables/<record>.xlsx` | one tab per programme with its marker genes, programme genes and significant gene sets, and an info tab |

Tables in `tables/`:

| File | What it holds |
|---|---|
| `geps.csv.gz` | one row per programme: eta², active clusters, gene counts, top genes, reproducibility |
| `gene_scores.csv.gz` | the top genes of each programme, with their scores and the marker rule |
| `programme_genes.csv.gz` | each programme, active cluster and gene: correlation with usage inside the cluster |
| `usage_summary.csv.gz` | mean usage of each programme per cluster |
| `enrichment.csv.gz` | every gene set of both enrichments, with adjusted p-values |
| `k_rule_steps.csv.gz`, `k_rule_geps.csv.gz` | the k rule: each k of the grid, and each of its programmes |

### Columns added

`[_<subset>]` is added for a subset. `<n>` is the programme number.

| Where | Name | What it holds |
|---|---|---|
| obs | `GEP[_<subset>]_<n>` | the usage of one programme, for maps |
| obsm | `GEP[_<subset>]_usage` | all usages |
| obsm | `GEP[_<subset>]_marker_score`, `GEP[_<subset>]_programme_score` | marker and programme scores ¹ |
| varm | `cnmf[_<subset>]_scores`, `cnmf[_<subset>]_tpm` | cNMF gene scores and TPM per programme |
| var | `cnmf[_<subset>]_used` | the genes given to cNMF |
| uns | `programmes[_<subset>]` | the record: k, how it was chosen, the threshold, gene lists, settings, versions |

1. The programme score names are in `uns['<record>']['programme_score_names']`, as
   `GEP[_<subset>]_<n>_cluster_<c>_programme`. `<c>` is the cluster name with each run of other characters than
   letters and digits replaced by one `_`.

## Resources

| Task | Size |
|---|---|
| `programmes_prepare`, `programmes_consensus`, `programmes_finish` | `process_medium` |
| `programmes_factorize` | 1 core, 8 GB, 24 h each. Lower `programmes_stride` if tasks run out of time |
| `programmes_report` | `process_low` |

## References

Every package and method that this stage uses, with versions and licences: [Citations](../citations.md).

- cNMF: Kotliar D, Veres A, Nagy MA, et al. *eLife* 8:e43803 (2019).
  [doi:10.7554/eLife.43803](https://doi.org/10.7554/eLife.43803). Version 1.7.1
- Kneedle: Satopää V, Albrecht J, Irwin D, Raghavan B. *ICDCSW* (2011).
  [doi:10.1109/ICDCSW.2011.20](https://doi.org/10.1109/ICDCSW.2011.20)
- Marker rule: Tsukahara T, et al. *Cell* 184:6326–6343 (2021).
  [doi:10.1016/j.cell.2021.11.022](https://doi.org/10.1016/j.cell.2021.11.022); Brann DH, et al. *Cell* (2026).
  [doi:10.1016/j.cell.2026.03.051](https://doi.org/10.1016/j.cell.2026.03.051)
- decoupler: Badia-i-Mompel P, et al. *Bioinform Adv* 2:vbac016 (2022).
  [doi:10.1093/bioadv/vbac016](https://doi.org/10.1093/bioadv/vbac016). Version 2.3.1
- Scanpy (`score_genes`): Wolf FA, Angerer P, Theis FJ. *Genome Biol* 19:15 (2018).
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0). Version 1.12.5
- Gene sets: see [Resource files](../reference/resources.md#references).

*[eta²]: The share of the usage variance that lies between clusters. Near 1: the programme follows the clusters (cell identity). Near 0: it varies inside clusters (a cell state or activity)
*[active clusters]: Clusters where the GEP is active: those before the knee of the sorted mean usages (Kneedle)
*[marker genes]: Genes that follow the programme across groups of nuclei (clusters), by the marker rule
*[programme genes]: Genes that follow the programme inside one active cluster (Spearman correlation with usage above 0.2)
*[marker score]: A score per nucleus from the programme's marker genes (Scanpy score_genes), on every nucleus
*[programme score]: A score per nucleus from the programme genes of one active cluster, on that cluster's nuclei only
*[enrichments]: Gene-set tests (decoupler ULM, a linear model of gene values): by score uses the cNMF gene scores. Within cluster uses each gene's correlation with usage inside an active cluster
