# cNMF: gene expression programs

The cNMF steps run [cNMF](https://github.com/dylkot/cNMF) on an annotated dataset, on the whole dataset or on
subsets of it (e.g. one cell type each), and then analyse the gene expression programs (GEPs). They are separate
runs on the same `outdir`, because choices have to be made by looking at plots in between:

| step | does | you then choose |
|---|---|---|
| `cluster` (optional) | per subset: subset → TopOMetry (HVGs, clusterings); cluster comparison + clustree plots. No factorizing | which clusters are stable, and from their number the range of `k` |
| `cnmf` | per subset: subset → TopOMetry (HVGs, clusterings) → `cnmf prepare` → `factorize` → `combine` + k selection plot; cluster comparison + clustree plots | `selected_k` and `threshold` from the k selection plot (`docs/conventions.md`, Choosing k and GEPs) |
| `consensus` | `cnmf consensus` for the chosen k + usage refit (below) | `clusters` from the clustree plots |
| `analysis` | GEP usages into the AnnData, top genes, the genes of each GEP, PROGENy + GO BP + CollecTRI enrichment, DGE by cluster, figures | |

Copy `examples/cnmf.yaml`, edit it, and run each step with the same file, changing only `step` and adding the
choices (`k`, `selected_k`, `threshold`, `clusters`) to the subsets. The file then records every choice of the run.
After step `cluster`, step `cnmf` starts each subset from the files step `cluster` published (`anndatas/counts_<tag>.h5ad`,
`hvgs_<tag>.csv`, `anndatas/adata_topometry_<tag>.h5ad`), so the clusters you chose are the ones cNMF and the analysis
use; `recluster: true` makes it subset and run TopOMetry again.

```bash
nextflow run lipovseklab/qc-pipeline -r <version> -profile ucl_myriad -params-file run.yaml
```

Run in `tmux` or `screen` on a login node: Nextflow submits the jobs and has to stay alive meanwhile.

## Settings

Under the dataset in `run.yaml`:

```yaml
datasets:
  - name: alldata
    adata: /path/to/adata_ctype.h5ad
    cnmf:
      column: ctype            # settings here apply to every subset ...
      k: [20, 30, 40]
      subsets:
        - value: HC            # ... and can be overridden per subset
          k: [10, 15, 20]
          selected_k: 15
        - value: SC
```

- Each entry under `subsets` is one cNMF run on the cells with `obs[column] == value`, in the folder
  `<outdir>/cnmf/<column>_<value>` (characters other than letters, digits, `.`, `_` and `-` in the value become
  `_`, so `Hair cell` gives `ctype_Hair_cell`).
- For several columns or several values, give `where` and a `name` instead of `value`: the cells matching every
  column (any of its values), in the folder `<outdir>/cnmf/<name>`. For example, two time points in one tissue:
  ```yaml
        - name: late_stroma
          where:
            timepoint: [day7, day14]
            tissue: stroma
  ```
- An entry without `value` or `where` (`- {}`), or no `subsets` at all, runs on the **whole dataset**, in
  `<outdir>/cnmf/<dataset name>`. TopOMetry selects its HVGs, unless the entry gives `hvgs:` (a gene list, one per
  line), which skips TopOMetry and starts from `cnmf prepare` on `adata`.
- Results of an earlier analysis in `adata` are set aside before TopOMetry, so they can't be mistaken for this run's:
  GEP usage columns (`GEP_<n>`) and clusterings (`topo_clusters_*`, `pca_leiden_*`, with their colours) get the prefix
  `parent_` (e.g. `parent_GEP_3`; in a subset of a subset, results already set aside keep their names and the next
  level gets `parent2_`, `parent3_`, ...); `obsp`, `varm` and `uns` (except colours) are dropped. TopOMetry keeps the
  parent's `basis` and `projection` as `X_basis_before_<label>` / `X_projection_before_<label>` and compares them
  with its own. The label is the `name` of a `where` subset, the dataset name for the whole dataset, and the `value`
  for a value subset (with characters other than letters, digits, `_`, `.` and `-` replaced by `_`; the folder is
  `<column>_<label>`). Annotations (cell types, ages, replicate, batch, `clusters`) are kept. A whole-dataset entry
  with `hvgs:` goes through the same step (then straight to `cnmf prepare`), and its analysis uses that AnnData.
- Each subset's definition (selection, input path, size and modification time) is saved as
  `anndatas/subset_<tag>.json` once TopOMetry has finished, with the sha256 of each file it wrote. Step `cnmf`
  reuses a published clustering only if both match; if the subset or input changed, or the files don't match the
  record (an interrupted copy), the run stops (use a new `name` or outdir, or `recluster: true`).
- The `adata` needs raw counts in `.raw` (or `layers['counts']`); a subset with 0 cells stops the run.

| setting | step | default | meaning |
|---|---|---|---|
| `column` | cnmf | — | obs column the subsets are taken from (needed with `value`) |
| `value` | cluster, cnmf | — | per subset: the value of `column` to keep |
| `where` | cluster, cnmf | — | per subset, instead of `value`: `{column: value or [values]}`, cells matching every column |
| `name` | all | — | with `where`: the subset's folder name (letters, digits, `_`, `.`, `-`) |
| `recluster` | cnmf | `false` | subset and run TopOMetry again even when step `cluster` has published them |
| `k` | cnmf | `[20, 30, 40]` | numbers of components to factorize |
| `n_iters` | cnmf | `100` | iterations (replicates) per k |
| `stride` | cnmf | `10` | factorize iterations per job |
| `seed` | cnmf | `42` | `cnmf prepare` seed; a run folder made with another seed stops the run (no silent mixing) |
| `hvgs` | cnmf | — | whole dataset only: gene list to use instead of TopOMetry's HVGs |
| `run_name` | all | see below | cNMF run name |
| `cluster_color` | cnmf | `ctype` | obs column shown next to the clusterings in the comparison plot (skipped if missing) |
| `selected_k` | consensus, analysis | — | the k chosen from the k selection plot; subsets without it are skipped |
| `threshold` | consensus, analysis | `2` | local density threshold (`2` = no filtering) |
| `clusters` | analysis | `clusters` | obs column with the clusters, chosen from the clustree plots, e.g. `topo_clusters_ms_res0.6` |
| `cluster_labels` | analysis | — | CSV of cell labels joined into `obs` before the analysis, for clusters chosen or merged after the pipeline's clustering (e.g. after stability checks). First column: the cell barcodes; then one column per labelling, whose name `clusters` can give. Every cell of the subset needs a label; extra barcodes are ignored; a column already in `obs` is an error. Absolute path |
| `projection` | cnmf, analysis | `projection` | obsm key of the embedding to plot on |
| `age` | analysis | `age_pretty` | obs column with the age labels |
| `summary_cols` | analysis | age, clusters, `ctype_detailed` | columns for the projection summary (missing ones are skipped) |
| `replicate` | analysis | — | obs column naming the **biological** replicate (animal, pool, donor, culture, run) for the SuperPlots |
| `batch` | analysis | the dataset's `batch` | obs column naming the processing batch (plate, run); colours the SuperPlots, and a replicate in several batches is the unweighted mean of them; `none` for no batch |
| `celltype_group` | analysis | `tissue`, `ctype` or `predicted_celltype` | obs column the heatmaps, dot plot and SuperPlots are split by; `none` for no split |
| `superplot_genes` | analysis | `false` | also draw SuperPlots of each GEP's first three genes, e.g. for a supplement |
| `superplot_max_points` | analysis | `0` | SuperPlots show cells as violin outlines; a figure with no more cells than this shows points instead |
| `report` | analysis | `true` | write `report.html`: a self-contained interactive report (light and dark; needs a browser from 2023 or later) |
| `report_cells` | analysis | `30000` | cells shown in the report's maps, a subsample keeping every cluster (`0` = all) |
| `min_cells` | analysis | `20` | smallest group of cells summarised: heatmap rows, SuperPlot markers, membership groups, DGE clusters |
| `n_top_genes` | analysis | `100` | top genes per GEP by score, saved in `top<n>_genes.csv` |
| `membership_genes` | analysis | `200` | top genes per GEP tested with the membership rule |
| `membership_r2` | analysis | `0.5` | membership rule: R² (positive slope) of group-mean expression on group-mean usage |
| `membership_rho` | analysis | `0.5` | membership rule: Spearman correlation of the same values |
| `geps_per_page` | analysis | `6` | GEPs per page in the multi-GEP figures (`0` = one page) |
| `formats` | analysis | `png,pdf` | figure formats |
| `analysis_dir` | analysis | `analysis` | output folder name; use another to keep a second analysis of the same subset |

**Run name.** The `cnmf` step names each run `cnmf_<tag>_<YYYYMMDD>` and records it in
`<outdir>/cnmf/<tag>/pipeline_info/run_name.txt`. Later runs into the same outdir (a resume on another day,
`consensus`, `analysis`) read it from there; give `run_name` to override it.

**Resuming.** `-resume` continues the latest run in the launch folder; to continue a specific run, give its session
ID (`nextflow log`), not its run name. Don't resume while one of its jobs is still running (`qstat`).

## Usage refit

cNMF 1.7.1 ends `consensus` with a refit of the usages:

```python
spectra_tpm_rf = spectra_tpm.loc[:, hvgs].div(tpm_stats.loc[hvgs, '__std'], axis=1)
```

`spectra_tpm` carries the gene names of cNMF's `tpm.h5ad`, `tpm_stats` plain strings. If the input AnnData stores gene
names in pandas' nullable `string` type (as files written with `anndata.settings.allow_write_nullable_strings` can),
`tpm.h5ad` keeps them, pandas aligns the two by sorting the genes alphabetically, and the refit then pairs spectra and
data by position on different genes: `*.usages.k_*.consensus.txt` is noise, while spectra, gene scores and top genes
are fine. With plain names the result is correct.

The pipeline therefore stores names and text columns as plain strings when the subset, TopOMetry, counts and
analysis scripts read their input, and every script does so again right before it writes an h5ad file
(`bin/plain_strings.py`), so no pipeline output holds `string` arrays. (Code running with pandas 3 still shows text
read from these files as pandas' default `str` type, whose missing value is NaN: that is how pandas 3 reads plain
strings, and anndata writes it with its default settings.)
The `consensus` step still runs `bin/refit_usage.py` afterwards: it repeats the refit on plain arrays with cNMF's own
function and settings, writes `<run_name>.usages.k_<k>.dt_<threshold>.consensus.refit.txt` next to cNMF's files, and
**stops if cNMF's own usages differ from it** (any GEP with r < 0.99; `--min_r`). That can happen for run folders
prepared before this change from an input with `string` gene names (folders prepared from plain names are fine):
their `consensus.txt` usages are wrong and the `refit.txt` ones right. To rebuild such a folder, rerun the `cnmf`
step without `-resume`, or into a new `outdir`, so that `cnmf prepare` runs again. It also prints how well each GEP's usage follows the mean expression of its top 10
genes (about 0.5–0.9 when right, about 0 when the genes are mispaired). The analysis reads the refitted file.

## Analysis

What is computed, and why, is described in **[conventions.md](conventions.md)**: mean usage (no cut-off, every GEP
shown), the 20-cell minimum group, the membership rule for the genes of a GEP, enrichment display, colours and
SuperPlots.

One-off setup on a machine with internet access (compute nodes may have none), in a clone of this repo:

```bash
# the image is in your container_dir: ~/Scratch/containers on Myriad, containers/ for a default build
apptainer exec <container_dir>/cnmf-analysis.sif python bin/fetch_resources.py   # writes assets/resources/ (PROGENy, GMT, CollecTRI)
```

`nextflow run lipovseklab/qc-pipeline` runs its own cached copy of the code, which does not have these files, so
give their **absolute** paths in `run.yaml` (top level, next to `container_dir`):

```yaml
gmt: /path/to/qc-pipeline/assets/resources/MOUSE_GO_bp_no_GO_iea_symbol.gmt
collectri: /path/to/qc-pipeline/assets/resources/collectri_mouse.parquet
progeny: /path/to/qc-pipeline/assets/resources/progeny_mouse_top500.parquet
```

The files are downloaded, not stored in the repository; their sources and licences are listed in
[conventions.md](conventions.md#reference-data-and-licences).

Outputs go to `<outdir>/cnmf/<tag>/analysis/`:

```
csvs/       top100_genes.csv (by score), top_genes_filtered.csv (kept genes only, same layout),
            gep_genes.csv (membership rule), gsea_progeny.csv, gsea_gobp.csv, gsea_collectri.csv
            (every gene set, both directions, with BH-adjusted p), gep_use.csv, gep_mean_usage_{by_cluster,by_age,cluster_age}.csv,
            dge_by_cluster.csv
excel/      top100_genes.xlsx, top_genes_filtered.xlsx, gep_genes.xlsx, gsea_progeny.xlsx, gsea_gobp.xlsx, gsea_collectri.xlsx
            (one sheet per GEP; gsea: significant sets only, adjusted p < 0.05, both directions)
figures/    gep_usage_mean_by_cluster, gep_usage_mean_by_age, gep_usage_heatmap_cluster_age, projection_summary,
            gep_megaplot_GEP01-06, gep_usage_genes_GEP01-06, gep_progeny_GEP01-06, gep_gobp_GEP01-06,
            gep_collectri_GEP01-06, gene_heatmap_by_age, superplots/, marker_dotplot, ...
            elements/   every panel on its own
anndatas/   adata_cnmf_<tag>.h5ad                                    (usages in obs, gene scores in varm)
report.html interactive report of the above, one self-contained file  (setting `report`)
analysis_call.txt, analysis_call.json                                 (how it was run)
```

- `report.html` holds per-cell values and `obs` columns (no cell barcodes), and its Methods tab shows the command with
  full input paths: share it with the same care as the AnnData. It needs a `cnmf-analysis` image that has `plotly` and
  `jinja2`; with an older one the report is skipped with a warning, so rebuild the image.
- `analysis_call.txt` / `.json` record the `nextflow run` command, run name and session ID, the `gep_analysis.py`
  command with every option written out, the input files (paths, sizes, dates) and the package versions.
- Gene panels and the DGE use log-normalised expression of all genes (genes in ≥ 3 cells, `normalize_total` to
  1e4, `log1p`). `dge_by_cluster.csv`: each cluster against the rest (Wilcoxon, `tie_correct=True`); clusters with
  fewer than `min_cells` cells are left out.
- Figures are PNG and PDF (points rasterised, text editable). Age uses seaborn's `husl` palette; each cluster column
  gets one palette used by every figure, stored in the output AnnData (`uns['<column>_colors']`).
- `notebooks/gep_analysis_template.ipynb` lays out the same steps one by one with the functions in `bin/gep_lib`.

## Outputs

```
<outdir>/cnmf/<tag>/
    <run_name>/                 cNMF run folder (k selection plot, spectra, usages, consensus files)
    anndatas/                   adata_<tag>.h5ad (subset), adata_topometry_<tag>.h5ad, counts_<tag>.h5ad (cNMF input)
    hvgs_<tag>.csv              the HVGs given to cNMF
    topometry/                  TopOMetry plots and object
    clustering/                 clustree_<series>.png, cluster_comparison_on_embedding_<series>.png
    analysis/                   see above
    pipeline_info/run_name.txt
<outdir>/pipeline_info/         provenance.json, execution trace/report/timeline of each run
```

The clustree and cluster comparison plots are made for every clustering series in the TopOMetry AnnData — `pca`
(`pca_leiden_res*`), `topo` (`topo_clusters_res*`) and `topo_ms` (`topo_clusters_ms_res*`) — so the latent spaces can
be compared before choosing `clusters`.

## Containers

`cnmf_env.sif` (cNMF 1.7.1 from BioContainers), `cnmf-analysis.sif`, `clustree.sif`, and `utricle-qc.sif` for
TopOMetry, all in `container_dir`. Build them into that folder from a clone of this repo, e.g. on Myriad (where the
`ucl_myriad` profile sets `container_dir` to `~/Scratch/containers`):

```bash
bin/helpers/setup-containers.sh --dest ~/Scratch/containers cnmf_env cnmf-analysis clustree utricle-qc
```

Without `--dest` the images go to the clone's `containers/`; then set `container_dir` to that folder in `run.yaml`.

## Resources

Set per label in `conf/base.config` (`cnmf_small`, `cnmf_topometry`, `cnmf_factorize`, `cnmf_combine`,
`cnmf_consensus`, `cnmf_analysis`), sized from the 2026 Myriad runs on the paper subsets (7–13k cells). Failed jobs
killed for memory or time are retried once with twice the resources. A much larger subset may need more.
