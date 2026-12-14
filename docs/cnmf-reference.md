# cNMF: all settings and details

Use this page to look up a setting or an output. To run the cNMF steps, start with [cnmf.md](cnmf.md).

1. [Settings](#settings), grouped by step
2. [How subsets work](#how-subsets-work)
3. [Run name and `-resume`](#run-name-and--resume)
4. [Outputs](#outputs)
5. [Containers and resources](#containers)

Step `cluster_checks` is gone in v2: the clusters stage replaces it ([clusters.md](clusters.md)). This page is
rewritten with the programmes stage.

A [technical note for maintainers](#technical-note-for-maintainers-gene-names-and-cnmf-171-usages) is at the end.

## Settings

All settings go in the `cnmf:` block of the dataset in `run.yaml`. A setting directly under `cnmf:` applies to
every subset. A setting inside a subset replaces it for that subset only.

```yaml
datasets:
  - name: alldata
    adata: /path/to/adata_ctype.h5ad
    cnmf:
      column: ctype            # applies to every subset
      k: [20, 30, 40]
      subsets:
        - value: HC            # this subset uses its own k
          k: [10, 15, 20]
          selected_k: 15
        - value: SC
```

### Subsets

| setting | default | what |
|---|---|---|
| `column` | — | the obs column that the subsets come from. `value` needs it |
| `value` | — | in a subset: the value of `column` to keep |
| `where` | — | in a subset, instead of `value`: `{column: value or [values]}`. The subset keeps the cells that match every column |
| `name` | — | with `where`: the folder name of the subset. Use letters, digits, `_`, `.` and `-` only |
| `hvgs` | — | whole dataset only: a gene list (one gene per line) to use instead of the TopOMetry HVGs |

### Step `cnmf`

| setting | default | what |
|---|---|---|
| `k` | `[20, 30, 40]` | the numbers of components to factorise |
| `n_iters` | `100` | the number of cNMF runs (replicates) for each `k` |
| `stride` | `10` | the number of cNMF runs in one job |
| `seed` | `42` | the seed for `cnmf prepare`. A run folder made with a different seed stops the run, so that runs are never mixed |
| `recluster` | `false` | make the subset and run TopOMetry again, also when step `cluster` already made them |
| `k_rule` | `true` | the k rule over the run's `k` values (step `cnmf`, needs two or more) and the reliability of each GEP of `selected_k` (step `consensus`). See [Choosing k](#choosing-k) |
| `k_rule_reproducibility` | `[0.8, 0.9]` | k rule: a GEP is reliable if at least this share of the cNMF runs find it. Each value gets its own suggestion |
| `k_rule_threshold` | `0.1` | k rule: the local density threshold of the consensus that the rule rebuilds at each k |
| `k_rule_cosine` | `0.9` | k rule and reliability: the cosine similarity at which two GEPs count as the same |

### Step `consensus`

| setting | default | what |
|---|---|---|
| `selected_k` | — | the `k` that you chose from the k selection plot. The pipeline does not continue with a subset that has no `selected_k` |
| `threshold` | `2` | the local density threshold. The default `2` removes nothing |

### Step `analysis`: groups and replicates

| setting | default | what |
|---|---|---|
| `clusters` | `clusters` | the obs column with the clusters, for example `topo_clusters_ms_res0.6` |
| `cluster_labels` | — | a CSV file with cell labels to add to `obs` before the analysis. See [Cluster labels](#cluster-labels) |
| `replicate` | — | the obs column with the **biological** replicate (animal, pool, donor, culture or run) |
| `batch` | the dataset's `batch` | the obs column with the processing batch (plate or run). It colours the replicate plots. `none` means no batch |
| `celltype_group` | `tissue`, `ctype` or `predicted_celltype` | the obs column that splits the heatmaps, the dot plot and the replicate plots. `none` means no split |

### Step `analysis`: genes

| setting | default | what |
|---|---|---|
| `min_cells` | `20` | the smallest group of cells that the analysis summarises (heatmap rows, replicate markers, membership groups, DGE clusters) |
| `n_top_genes` | `100` | the number of top genes for each GEP by score, in `top<n>_genes.csv` |
| `membership_genes` | `200` | the number of top genes for each GEP that the membership rule tests |
| `membership_r2` | `0.5` | membership rule: the R² (with a positive slope) of group-mean expression on group-mean usage |
| `membership_rho` | `0.5` | membership rule: the Spearman correlation of the same values |

### Step `analysis`: figures and report

| setting | default | what |
|---|---|---|
| `age` | `age_pretty` | the obs column with the age labels |
| `projection` | `projection` | the obsm key of the embedding for the maps |
| `summary_cols` | age, clusters, `ctype_detailed` | the columns of the projection summary. The analysis does not use a column that is missing |
| `report` | `true` | write `report.html`, one interactive file. It needs a browser from 2023 or later |
| `report_cells` | `30000` | the number of cells in the maps of the report. The sample keeps every cluster. `0` means all cells |
| `cluster_checks` | what step `cluster_checks` wrote | the folder of cluster-check tables for the report's cluster tab. By default the report uses `<outdir>/cnmf/<tag>/cluster_checks/` if step `cluster_checks` made it. `none` leaves the tab out. Another folder must be an absolute path |
| `gep_checks` | what step `consensus` wrote | the folder of GEP-check tables for the report's programme tab. By default the report uses `<outdir>/cnmf/<tag>/gep_checks/` if it holds any tables. If step `consensus` wrote `reliability.json` there, the folder is used only when it was made for this `selected_k` and `threshold`. `none` leaves the tables out. Another folder must be an absolute path. See [GEP checks](#gep-checks) |

### Other settings

| setting | default | what |
|---|---|---|
| `superplot_genes` | `false` | also draw replicate plots of the first three genes of each GEP, for example for a supplement |
| `superplot_max_points` | `0` | replicate plots show cells as violin outlines. A plot with this number of cells or fewer shows points instead |
| `geps_per_page` | `6` | the number of GEPs on one page of the multi-GEP figures. `0` means one page |
| `formats` | `png,pdf` | the figure formats |
| `analysis_dir` | `analysis` | the name of the output folder. Use a different name to keep a second analysis of the same subset |

Two more settings: `cluster_color` (default `ctype`) is the obs column next to the clusterings in the comparison
plot. `run_name` replaces the cNMF run name (see [Run name](#run-name-and--resume)).

### Cluster labels

Use `cluster_labels` when you chose or merged clusters after the pipeline's clustering, for example after
stability checks. The CSV file must follow these rules:

1. The first column contains the cell barcodes.
2. Each other column is one labelling. `clusters` can name one of these columns.
3. Every cell of the subset has a label. No label starts with `=`, `+`, `-` or `@`.
4. No column has the name of a column that is already in `obs`.
5. Give the absolute path. The analysis ignores barcodes that are not in the subset.

## How subsets work

**Folder names.** A subset with `value` goes to `<outdir>/cnmf/<column>_<value>`. A subset with `where` goes to
`<outdir>/cnmf/<name>`. The whole dataset goes to `<outdir>/cnmf/<dataset name>`. In a folder name, the pipeline
changes each character that is not a letter, a digit, `.`, `_` or `-` to `_`. For example, `Hair cell` gives
`ctype_Hair_cell`.

**The whole dataset.** An entry without `value` or `where` (`- {}`) uses the whole dataset. A dataset with no
`subsets` does the same. TopOMetry selects the HVGs, unless the entry gives `hvgs:`. With `hvgs:`, the step starts at
`cnmf prepare`.

**Results of an earlier analysis.** If `adata` already contains results, the pipeline renames them before
TopOMetry, so that nobody mistakes them for the results of this run:

- GEP usage columns (`GEP_<n>`) and clusterings (`topo_clusters_*`, `pca_leiden_*`, with their colours) get the
  prefix `parent_`, for example `parent_GEP_3`. In a subset of a subset, the next level gets `parent2_`, then
  `parent3_`.
- The pipeline removes `obsp`, `varm` and `uns`, but it keeps the colours in `uns`.
- TopOMetry keeps the earlier `basis` and `projection` as `X_basis_before_<label>` and
  `X_projection_before_<label>`, and compares them with its own.
- The pipeline keeps all annotations: cell types, ages, replicate, batch and `clusters`.

**Reuse of step `cluster`.** Step `cnmf` starts each subset from the files of step `cluster`
(`anndatas/counts_<tag>.h5ad`, `hvgs_<tag>.csv`, `anndatas/adata_topometry_<tag>.h5ad`). Thus cNMF and the
analysis use the clusters that you chose. Step `cluster` saves a record of each subset in
`anndatas/subset_<tag>.json`. The record contains the selection, the input path, size and date, and the sha256 of
each file that the step wrote.

Step `cnmf` uses the files only if the subset, the input and the files agree with the record. If they do not agree,
the run stops. This happens when the subset or the input changed, or when a copy of the files did not finish. Then
do one of these:

- Give the subset a new `name`
- Use a new `outdir`
- Add `recluster: true` to the subset

**Input.** `adata` needs raw counts in `.raw` or in `layers['counts']`. A subset with 0 cells stops the run.

## GEP checks

The report's programme tab can show more about each GEP. Give a folder with some or all of these tables as
`gep_checks`. The report shows what it finds, and leaves out the rest. Step `consensus` makes `reliability.csv` (with
`k_rule: true`); the other tables come from your own checks.

## Choosing k

With `k_rule: true` (the default), step `cnmf` adds the **k rule** to the k selection plot. For each `k` of the run
it rebuilds the consensus GEPs the way cNMF does (local density threshold `k_rule_threshold`). Then:

- a GEP's **reproducibility** is the share of the cNMF runs that have a component at cosine `k_rule_cosine` or more to it;
- a GEP is **reliable** if its reproducibility is at least `k_rule_reproducibility`;
- a reliable GEP is **new** at k if no GEP at the previous k of the grid matches it.

The rule suggests the k before the first step of the grid that adds no new reliable GEP. If every step adds one, it
suggests nothing: add higher values of `k`. The suggestion depends on the steps between your `k` values (finer steps
stop earlier), so report the steps with the k you choose. It is a suggestion: you still set `selected_k`.

Files in `<outdir>/cnmf/<tag>/k_rule/`: `k_rule.png` (new reliable GEPs per step), `new_reliable.csv`,
`per_gep.csv` (every GEP at every k; these GEP numbers are the rule's own, not cNMF's) and `k_rule.json` (settings and
suggestions; `k requested` and `k used`). A k with too few replicate components below the threshold is left out
and named in `k_rule.json`.

After step `consensus`, `<outdir>/cnmf/<tag>/gep_checks/reliability.csv` has one row per GEP of `selected_k`, with
cNMF's GEP numbers: its reproducibility, its cosine to cNMF's own consensus (should be 1) and its best match at the
neighbouring `k` values of the grid (rebuilt as the k rule builds them). `reliability.json` records the `selected_k`
and `threshold` it was made for, the checksum of `reliability.csv`, when it was written and the description the report
shows. Step `analysis` uses the folder by default only if they match and the checksum is right, so do not edit
`reliability.csv` (copy it elsewhere instead). A folder of your own tables, with no `reliability.json`, is used as
it is, unless it has a `reliability.csv` (its k is then not known: set `gep_checks` to the folder to use your own). A
resumed run that reuses the cached task copies its `k_rule/` and `reliability.*` files again, so they always describe
the settings of that run. The pipeline does not write `meta.json`: it stays yours. Other tables you put
in `gep_checks/` stay. They stay also when you change `selected_k`: step
`consensus` warns, and step `analysis` warns while they are older than `reliability.csv`. Move them out if they were
made for the old k: the report joins tables to GEPs by number. The neighbouring k
are the nearest ones the k rule could use.

| file | columns | what |
|---|---|---|
| `reliability.csv` | `gep`, then any columns | for example the share of the cNMF runs that find the GEP again |
| `eta2.csv` | `gep`, `eta2` | the share of the variance of usage that the clusters explain |
| `using.csv` | `gep`, `using` | the clusters that use the GEP, separated by `;`. Without this file, the report takes the clusters before the knee of the cluster mean usages |
| `within.csv.gz` | `gep`, `cluster`, `gene`, `score rank`, `within rho` | the Spearman ρ of each gene's expression with usage, inside each using cluster. Genes above `programme rho` are the programme genes |
| `ulm_within.csv.gz` | `db`, `gep`, `cluster`, `set`, `score`, `padj` | enrichment on the within-cluster ρ |
| `meta.json` | text | a description of each table, and `programme rho` (default `0.2`) |

## Run name and `-resume`

**Run name.** Step `cnmf` gives each run the name `cnmf_<tag>_<YYYYMMDD>`. It writes the name in
`<outdir>/cnmf/<tag>/pipeline_info/run_name.txt`. Later runs into the same `outdir` read the name from that file.
These are a resume on another day, step `consensus` and step `analysis`. To use a different name, give `run_name`.

**Resume.** `-resume` continues the newest run in the folder where you run the command. To continue an older run,
give its session ID from `nextflow log`, not its run name. Do not resume a run while one of its jobs is still
running (`squeue -u $USER` shows the jobs).

## Outputs

```
<outdir>/cnmf/<tag>/
    <run_name>/                 cNMF run folder (k selection plot, spectra, usages, consensus files)
    anndatas/                   adata_<tag>.h5ad (subset), adata_topometry_<tag>.h5ad, counts_<tag>.h5ad (cNMF input)
    hvgs_<tag>.csv              the HVGs given to cNMF
    topometry/                  TopOMetry plots and object
    clustering/                 clustree_<series>.png, cluster_comparison_on_embedding_<series>.png
    k_rule/                     step cnmf: the k rule (k_rule.png, new_reliable.csv, per_gep.csv, k_rule.json)
    gep_checks/                 step consensus: reliability.csv, reliability.json (the report's programme tab)
    cluster_checks/             step cluster_checks (see clusters.md)
    analysis/                   step analysis, see below
    pipeline_info/run_name.txt
<outdir>/pipeline_info/         provenance.json (latest run), provenance_<date-time>_<step>.json, and the
                                execution trace, report and timeline of each run
```

The pipeline makes the clustree and cluster comparison plots for each clustering series in the TopOMetry AnnData:
`pca` (`pca_leiden_res*`), `topo` (`topo_clusters_res*`) and `topo_ms` (`topo_clusters_ms_res*`). Compare the
latent spaces in these plots before you choose `clusters`.

### Step `analysis`

```
<outdir>/cnmf/<tag>/analysis/
    csvs/       top100_genes.csv (by score), top_genes_filtered.csv (kept genes only, same layout),
                gep_genes.csv (membership rule), gsea_progeny.csv, gsea_gobp.csv, gsea_collectri.csv
                (every gene set, both directions, with BH-adjusted p), gep_use.csv,
                gep_mean_usage_{by_cluster,by_age,cluster_age}.csv, dge_by_cluster.csv
    excel/      the same tables, one sheet per GEP. The gsea files contain only significant sets
                (adjusted p < 0.05), in both directions
    figures/    usage heatmaps, projection summary, one page per 6 GEPs for genes and enrichment,
                gene heatmap by age, superplots/, marker dot plot
                elements/   each panel as a separate file
    anndatas/   adata_cnmf_<tag>.h5ad          usages in obs, gene scores in varm
    report.html                                all of the above in one interactive file
    analysis_call.txt, analysis_call.json      how the analysis ran
```

[conventions.md](conventions.md) explains what the analysis calculates, and why. It covers mean usage, the minimum
group of 20 cells, the membership rule, the enrichment plots, the colours and the replicate plots.

About these files:

- **`report.html`** contains values for each cell and the `obs` columns, but no cell barcodes. Its Methods tab
  shows the command with the full input paths. Share it only as you share the AnnData. An old `cnmf-analysis`
  image without `plotly` and `jinja2` cannot make the report. The analysis then gives a warning and continues.
- **`analysis_call.txt` and `.json`** record the `nextflow run` command, the run name, the session ID, the full
  `gep_analysis.py` command, the input files (paths, sizes, dates) and the package versions.
- **Expression.** The gene panels and the DGE use log-normalised expression of all genes in 3 or more cells
  (`normalize_total` to 1e4, then `log1p`).
- **DGE.** `dge_by_cluster.csv` compares each cluster with all other cells (Wilcoxon, `tie_correct=True`). It does
  not include clusters with fewer than `min_cells` cells.
- **Figures** are PNG and PDF. Points are raster images and text is editable. Age uses the seaborn `husl` palette.
  Each cluster column has one palette for all figures, stored in the output AnnData (`uns['<column>_colors']`).

`notebooks/gep_analysis_template.ipynb` shows the same analysis one step at a time, with the functions in
`bin/gep_lib`.

## Containers

The cNMF steps use four images in `container_dir`:

- `cnmf_env.sif`: cNMF 1.7.1 from BioContainers
- `cnmf-analysis.sif`: the analysis
- `clustree.sif`: the clustree plots
- `utricle-qc.sif`: TopOMetry

Download them from a clone of this repository. With `--build`, the script builds them instead. On Myriad, the
profile `ucl_myriad` sets `container_dir` to `~/Scratch/containers`:

```bash
bin/helpers/setup-containers.sh --dest ~/Scratch/containers cnmf_env cnmf-analysis clustree utricle-qc
```

Without `--dest`, the images go to `containers/` in the clone. Then set `container_dir` to that folder in `run.yaml`.

The reference files for the enrichment are not in the repository. [cnmf.md](cnmf.md#reference-files-for-step-analysis)
shows how to download them. [conventions.md](conventions.md#reference-data-and-licences) lists their sources and
licences.

## Resources

`conf/base.config` sets the memory and time for each label: `cnmf_small`, `cnmf_topometry`, `cnmf_factorize`,
`cnmf_combine`, `cnmf_consensus` and `cnmf_analysis`. The values come from runs on Myriad with subsets of 7,000 to
13,000 cells. When a job stops for memory or time, the pipeline runs it once more with twice the resources. Two
steps differ. `cnmf_combine` tries up to three times (4, 8, then 12 GB). `cnmf_factorize` tries again after any
failure, because a new attempt skips the runs that finished. A much larger subset can need more.

Step `cluster_checks` has its own resources: see [clusters.md](clusters.md#resources).

## Technical note for maintainers: gene names and cNMF 1.7.1 usages

At the end of `consensus`, cNMF 1.7.1 calculates the usages again:

```python
spectra_tpm_rf = spectra_tpm.loc[:, hvgs].div(tpm_stats.loc[hvgs, '__std'], axis=1)
```

`spectra_tpm` has the gene names of the cNMF file `tpm.h5ad`. `tpm_stats` has plain strings. The problem occurs
when the input AnnData stores the gene names in the pandas nullable `string` type. Files written with
`anndata.settings.allow_write_nullable_strings` can do this. Then:

1. `tpm.h5ad` keeps the `string` type.
2. `pandas` aligns the two tables by sorting the genes alphabetically.
3. The refit pairs spectra and data by position, on different genes.
4. `*.usages.k_*.consensus.txt` contains noise. The spectra, gene scores and top genes are correct.

With plain gene names, the result is correct. Thus the pipeline converts names and text columns to plain strings
(`bin/plain_strings.py`) at two points:

- When the subset, TopOMetry, counts and analysis scripts read their input
- In every script, immediately before it writes an h5ad file

No pipeline output contains `string` arrays, so the pipeline uses the usages from cNMF without changes. With pandas
3, text read from these files still shows as the pandas default `str` type, with NaN as the missing value. This is
how pandas 3 reads plain strings. anndata writes this type with its default settings.

Run folders that versions before 1.0.0 prepared, from an input with `string` gene names, can contain wrong usages.
No check finds them now. Make such a run again in a new `outdir`, or in the same `outdir` with `recluster: true` on
the subset. Without `recluster: true`, step `cnmf` uses the old subset files (counts included) when their record
agrees, with or without `-resume`. The old gene names then go to `cnmf prepare` again.
