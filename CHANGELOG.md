# scstages: Changelog

All notable changes to scstages are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and version numbers follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [2.0.0] - 2026-12-16

v2.0.0 rebuilds the pipeline as a chain of stages. Each stage reads one AnnData and writes one.

Highlights:

- **Stages**: cellbender (optional) → qc → doublets → outliers → clusters → programmes → communication. `start` and
  `stop` choose the stages. A run can start at any stage from a saved AnnData (`adata`).
- **Input checks**: before any task runs, the first stage's contract check names every missing or wrong part of the
  input in one message.
- **New stages**: count-split clusters with dispersion groups and pseudobulk edgeR tests (clusters); cNMF over a k
  grid with the k rule (programmes); LIANA+ per replicate with "n of N" agreement (communication).
- **Replicates**: a `replicate` column in the samplesheet gives pseudobulk tests and per-replicate summaries.
  Without one, the stages run at nucleus level and say so.
- **One-command setup** (`bin/helpers/setup.sh`): the images, the resource files and a params file.
- **Reports**: one self-contained HTML report per stage, with Methods, Provenance and References tabs, CSV and Excel
  tables.
- **Documentation site** on GitHub Pages.

Breaking changes from 1.x:

- **v1 run files do not work.** `run.yaml`, `step:` and the v1 steps (`qc`, `outliers`, `all`, `cluster`,
  `cluster_checks`, `cnmf`, `consensus`, `analysis`) are removed. Give a samplesheet (`input`) and a params file.
- **Settings have new names**: flat names by stage (`<stage>_<name>`, for example `qc_min_cells_per_gene`). The
  launch check stops a run that gives an unknown setting. `qc_min_cells` and `clusters_min_cells` get a message with
  the new name.
- **The repository is renamed** `qc-pipeline` → `scstages`. GitHub forwards the old address. The images move to
  `ghcr.io/lipovseklab/scstages/`. The v1 images stay under `ghcr.io/lipovseklab/qc-pipeline/`.
- **Outliers are flagged, not removed**: `qc_pass` and one `qc_<rule>` column per rule (`pass`, `fail`, `not tested`).
  The later stages use only nuclei with `qc_pass`. A nucleus without a `qc_pass` value counts as failed, with a
  warning. Without the column, every nucleus is used.
- **Outputs move** to `<stage>/anndatas`, `<stage>/tables` and `<stage>/reports`. The reports replace the loose PNG
  plots, `qc_stats` and the filtering summary.
- **The cell-typing step** (`celltype_csv`) is removed. Label clusters yourself, then start at communication with
  `labels`.
- **Results differ from 1.x**: the outlier rule changed, and vaeda uses a seeded generator.

### `Added`

- **Stages**: cellbender (optional) → qc → doublets → outliers → clusters → programmes → communication. `start` and
  `stop` choose the stages. Without `labels`, a run stops after programmes.
- **Input check (contract)** for the first stage: every missing or wrong part in one message, before any task runs.
  The passed check is in `pipeline_info/contract_check_<stage>.txt`.
- **Samplesheet** (`input`): the AnnData and the names of its batch, sample, replicate and gene-symbol columns.
  Settings go in a params file.
- **Settings by stage**, with flat names (`<stage>_<name>`). One source (`assets/settings.yaml`) makes the schema,
  the defaults and the settings page.
- **`overwrite`** setting and an outdir check at launch: a new run stops if the outdir holds an earlier run's results,
  unless `-resume` or `overwrite: true`.
- **Species files** (`species`: `mouse`, `human`): gene sets by name, chromosome and biotype; optional GTF
  (`genes_gtf`); gene IDs with a symbols column.
- **One `seed`** (444) for every random step, recorded by each stage.
- **Subsets** (`subsets`): clusters, programmes and communication run on the whole data and on each subset. A subset
  can set its own `compare_within` (an obs column, or null for none); without it, the subset uses
  `communication_compare_within`.
- **Outlier flags**: every rule gives `pass`, `fail` or `not tested` per nucleus (`qc_<rule>`), plus `qc_pass` and
  `qc_first_fail`. Nothing is removed. Ambient RNA flag per QC cluster (`qc_ambient`).
- **QC report**: steps, CellBender, doublets, damage, outliers, TopOMetry and clusters in one page, with Methods,
  Provenance and References. The Inputs table shows file dates. % doublets per well as a plate grid (`report_well`,
  default `doublets_unit`). The small maps of the Damage panel draw about 8,000 nuclei, sampled from every QC
  cluster.
- **TopOMetry basis and map** (`qc_basis`, `clusters_basis`: `auto`): chosen together. Each map is paired with the
  basis it is made from; the pair with the best mean of PF1, PJS and SP wins.
- **Clusters stage**: count-split clusters with a merge rule, split selection and cluster selection; cluster DGEs and
  GO sets (camera); pseudobulk tests with a replicate column, nucleus-level tests without one; a count of the pairs
  that share too few replicates to test. The split estimates theta within dispersion groups (Leiden at
  `clusters_dispersion_resolution` 0.4 on each scope's graph, or `clusters_dispersion_groups`), in obs
  `dispersion_group[_<subset>]`.
  - **Split check**: in each count split, a dispersion group is flagged as too coarse when more than 5% of its genes
    have negatively correlated half-A and half-B residuals within half-A clusters × replicate. The Methods tab lists
    the groups flagged in half or more of the splits, the share of Poisson-like genes and the median theta.
  - Pairs of clusters that share no replicate are not tested (label `sharing no replicate (cannot be tested)`). The
    report lists them.
  - A cluster of the selected split is kept when at least `clusters_min_found` (5) of the 10 splits find it.
- **Replication warning**: the cluster tabs and the Overview warn when there are no replicates (p-values and FDRs are
  then underestimated), when most cluster pairs share too few replicates to pair, or when a scope has fewer
  replicates than `clusters_min_replicates` (the merge rule can then merge no pair).
- **Programmes stage**: cNMF over a k grid; the k rule with cNMF outlier removal per k; marker genes and programme
  genes; two enrichments; scores per nucleus. The density threshold per k is the first gap above the main peak of
  the local-density histogram (with no gap, every component is kept). The report shows usage by cluster and by
  sample, a cluster × sample heatmap, and the GEPs anti-correlated within each cluster (Spearman ρ < −0.3).
- **Communication stage**: LIANA+ `rank_aggregate` once per replicate; an edge rule below the tied block of
  specificity ranks (`communication_edges`); "n of N" replicate agreement, optionally within a condition
  (`communication_compare_within`); caveat labels from the resource and an optional adjacency table; a report, CSV
  tables and an Excel workbook per sender group; the report lists every pathway and the top N per interaction type.
  `communication_report.py` remakes the report without running LIANA+ again.
- **Profiles**: `local`, `slurm`, `ucl_myriad`; nf-core institutional configs on request (`custom_config_base`).
- **Reports**: "Download all figures" (SVG and PNG); CSV and Excel for every table; one Excel workbook per stage and
  scope. A **report command** on the Provenance tab, with a pointer to `pipeline_info/provenance.json`. The clusters
  and programmes reports have a Projection tab with three maps, one by sample (report option `--sample`).
- **Provenance**: `provenance.json` gives the path and sha256 of each reference file the run can read.
  `fetch_resources.py` writes a `<file>.json` record (source, date, sha256) beside each file. When `-resume` runs
  other code than the earlier run in `outdir`, the log warns that cached tasks can keep the earlier code's results.
  The Provenance tab of a report shows no local folders.
- **Resource files**: `resources_dir` (one folder for all resource files); `fetch_resources.py --species` (mouse,
  human; file names from the species file); `build_liana_resource.py` builds the ligand–receptor list from
  CellChatDB v2 and connectomeDB2020, without R, with `--commercial-location-sources` for commercial use.
- **Start from a saved AnnData** (`adata`): a run that starts after its first stage can read an AnnData that is not
  in the samplesheet, for example one a run wrote. It is checked against the stage's contract.
- **CellBender version** (`cellbender_version`) for CellBender outputs made elsewhere (`cellbender_h5`); without it,
  the stage reads the version from `cellbender_<batch>.log`.
- **One-command setup**: `bin/helpers/setup.sh --species <mouse|human> --dest <dir>` gets the images
  (setup-containers.sh), makes the reference files in them (fetch_resources.py, build_liana_resource.py) and writes
  `<dir>/scstages.yaml` (`container_dir`, `resources_dir`) for `-params-file`. It logs to `<dir>/setup.log` and is safe
  to run again: it keeps what is there, and never changes a `scstages.yaml` that sets other folders. `<dir>` may not
  hold spaces, quotes or shell characters (the pipeline refuses them). `--vaeda`, `--build`, `--force` as for
  setup-containers.sh, which now warns when a kept image is not the registry's image for this version.
- **References**: every report has a References list with a DOI or URL for each tool and method; `CITATIONS.md`
  lists them all, with the licences.
- **Documentation site** (Zensical, published on GitHub Pages by `.github/workflows/docs.yml`): Quickstart, Install,
  First run, Your data, Running on a cluster; a page per stage and per report; concept pages (replicates, count
  splitting, dispersion, choosing k, interpreting programmes, provenance); Settings, Columns, Resource files,
  Containers, Troubleshooting, Development and testing, Planned updates, Citations, and this changelog. The README
  is shorter and points to the site.
- `docs/reference/columns.md`, generated from `assets/columns.yaml`.
- CI: on a tag push, the tag must be `v<manifest.version>` and CHANGELOG.md must have the release heading. A test
  checks the report scripts with `node --check`.
- **How to cite scstages**: `CITATION.cff` (GitHub's "Cite this repository") and a "How to cite" block at the top of
  `CITATIONS.md` and the Citations page. The README names the authors.

### `Changed`

- **Outlier rule**: reads first, then genes, on the log1p scale, 4 MADs per QC cluster; caps: reads 75,000,
  mitochondrial 1%, nuclear rRNA 3%. The rRNA rule counts nuclear rRNA genes only.
- **Doublets** are their own stage, per batch or per `doublets_unit`; `doublets_rate` for scDblFinder.
- **Leiden** uses igraph by default (`qc_leiden`).
- **Missing replicate values are refused**: clusters, programmes (before cNMF) and communication (labelled nuclei)
  stop when a nucleus of the scope has no replicate. Blank text (`''`, `nan`, `None`) counts as missing. A blank
  `clusters_dispersion_groups` value is refused too.
- Cluster markers without replicates: the rest takes an equal share of nuclei from each other cluster (it was a
  random sample of all other nuclei, so the largest clusters supplied most of it).
- The `geps.csv` column `using clusters` is now `active clusters`.
- **vaeda image** rebuilt from conda-forge and PyPI (no Anaconda `defaults`, no test.pypi), from lock files like the
  other images, on a base image pinned by tag and digest. vaeda itself comes from its repository at commit
  7b4979c12d92 (0.0.30 was on test.pypi only); pip checks the source archive against its sha256. Its simulated
  doublets now use a seeded NumPy Generator, so **vaeda's doublet calls differ from v1**. No CUDA packages: the
  pipeline runs vaeda on the CPU.
- **TopOMetry** builds its neighbour index on all cores. Repeat runs can differ slightly (see "Reproducibility and
  provenance" on the documentation site).
- **Images** (`v2.0.0`, `bin/helpers/setup-containers.sh`): one slim image per stage (`scanpy`, `doublets`,
  `clusters`, `programmes`, `communication`), built from one template (`containers/conda.def`), from conda-forge and
  bioconda only, with lock files and licence texts in `/licenses/`. R in an image uses only the image's own packages,
  also when the host sets `R_LIBS`, `R_LIBS_USER` or `R_LIBS_SITE` and with `Rscript --vanilla`. The pip record of a
  build (`envs/<name>.pip.txt`, `containers/pip_record.py`) keeps a package installed from a URL as
  `name @ URL#sha256=<hash>`.
- **Outputs**: `<stage>/anndatas`, `tables`, `reports`. Tables as `.csv.gz` with a `subset` column first.
- `docs/parameters.md` is now `docs/reference/settings.md` (generated).
- **Doc links**: code comments and error messages name the pages of the documentation site. The two messages for a
  missing ligand–receptor resource give the site URL. A test checks that every doc page and site link named in the
  code exists. The samplesheet `name` message says the name is recorded in the provenance (it is not used in file
  names).
- The old pages `docs/getting-started.md`, `docs/clusters.md`, `docs/programmes.md` and `docs/communication.md` are
  replaced by the documentation site.

### `Removed`

- `run.yaml`, `step:` and the v1 steps (`qc`, `outliers`, `all`, `cluster`, `cluster_checks`, `cnmf`, `consensus`,
  `analysis`).
- The cell-typing step (`celltype_csv`).
- `mito_mad_floor` and the per-cluster mitochondrial MAD rule.
- Loose PNG plots, `qc_stats` and the filtering summary: the reports replace them.
- The v1 QC image and the `cnmf-analysis`, `clustree` and `r-clustering` images.

## [1.2.0] - 2026-12-08

### `Added`

- Analysis report: a **cluster tab** (count-split clusters, merges, ARI between splits, cluster DGEs with dot plots
  and GO sets) and a **programme tab** (per GEP: using clusters, programme genes by within-cluster ρ, enrichment,
  usage per cluster and age as decile boxen with a marker per replicate). The cluster tab uses what step
  `cluster_checks` wrote for the subset; `cluster_checks: none` leaves it out. The programme tab takes extra tables
  from `gep_checks` (see `docs/cnmf-reference.md`, GEP checks).
- Step `cluster_checks` (optional, between `cluster` and `cnmf`): tests the clusters of step `cluster` by negative
  binomial count splitting (Neufeld et al. 2024; arXiv:2307.12985). In each of 10 splits, TopOMetry clusters half A
  and edgeR tests neighbouring clusters on half B; neighbours with 0 genes beyond 2-fold merge. The start resolution
  is 0.6, moved up to at most 1.0 while the median number of merged pairs across splits is 0. The medoid split gives the clusters; a cluster is kept if it
  is found in 6 of 10 splits. Also writes the cluster DGEs (every pair of the final clusters that have samples of at least
  `countsplit_min_nuclei` nuclei; edgeR on half B; camera GO sets with `gmt`).
  `clusters_countsplit.csv` can go to step `analysis` as `cluster_labels`. Settings `countsplit_*`; see
  `docs/clusters.md`.
- Pre-run checks. The run stops at the start if a container image that the step needs is missing, with the
  command that gets it. The first task checks the input AnnData (`bin/check_input.py`): unique barcodes and gene
  names, the obs columns the step needs, raw counts, and `mt-` genes for steps qc and outliers; it lists every
  problem at once in the error message (a passed check is recorded in `pipeline_info/input_check_<step>.txt`). A run that is not from a release tag gives a
  warning.
- Outliers: `mito_max` and `mito_mad_floor` set the mitochondrial % rule, which was fixed at "> 5 MADs above the
  cluster median and > 1%, or > 5%".
- `docs/getting-started.md`: setup on Myriad, a test run, making the input AnnData (Parse `split-pipe`), what to
  look at after each step, and common errors; linked from the README.
- `docs/cnmf.md` is now a short guide with only the settings a user chooses; everything else moved to
  `docs/cnmf-reference.md`.
- Container images: `bin/helpers/setup-containers.sh` downloads the lab's images from `ghcr.io/lipovseklab/qc-pipeline`
  (v1.1.0, checked against their sha256; `utricle-qc` is the image of the v1.1.0 QC runs) instead of building them;
  `--build` builds them as before.

### `Changed`

- Doublets: **scDblFinder only by default** (was scDblFinder and vaeda). The new setting `doublets` chooses
  `scdblfinder` (default), `vaeda` or `both`; `doublet_column` stays `scDblFinder_calls`, or `vaeda_calls` with
  `doublets: vaeda`. The outlier step already used `scDblFinder_calls`, so its results do not change. To reproduce
  a v1.1.0 QC run, set `doublets: both`. The `vaeda`
  image is downloaded only when named (`setup-containers.sh vaeda`).
- `celltype_csv` is optional. Without it, the QC and outlier plots show the clusters without rough cell-type labels.
- Outliers: **every nucleus above 1% mitochondrial is now an outlier** (`mito_max` default 1; was 5). Nuclei are
  expected to have very few mitochondrial reads, and a fixed 1% replaces the per-cluster MAD rule between 1% and 5%.
  To reproduce a run of v1.1.0 or earlier, set `mito_max: 5` (as `examples/outliers.yaml` does).
- Outlier plots: the zoomed mito% panel shows up to twice the lower of `mito_max` and `mito_mad_floor` (was up to 1%),
  so outliers near the cut-off are visible.
- `ucl_myriad` profile: every job asks for at least 2 cores, because Myriad's default QOS refuses 1-core jobs. Users
  no longer set a QOS in `~/.nextflow/config`.

### `Removed`

- **scSHC** (cluster stability) and the setting `skip_scSHC`: step `cluster_checks` (count splitting) replaces it.
  A run file that still sets `skip_scSHC` runs, with a warning. The `r-clustering` image is unchanged (it still
  contains scSHC), so the v1.1.0 image and its sha256 stay valid.
- `containers/doublets.def` and `envs/doublets.yml`: unused.

### `Fixed`

- Per-nucleus tables (doublet calls, CellBender cell probabilities, simple cell types, count-split clusters) are read
  with one shared reader (`bin/obs_table.py`): barcodes stay text (pandas read barcodes that all look like numbers,
  e.g. `001`, as numbers) and values are matched to nuclei by barcode. A repeated barcode stops the step, as do
  doublet calls for other nuclei or with values other than singlet/doublet. Before, CellBender probabilities could
  duplicate rows, and CellBender or simple-cell-type barcodes that matched nothing left the values empty without a
  message (simple cell types now warn when some nuclei have no row).
- Outlier plots: the library-size scatter and the zoomed mito% boxen could draw outliers grey and kept nuclei
  red (the scatter's palette was a set, which has no order); outliers are now always red.
- Provenance of several runs into one outdir: each run now also writes its own
  `pipeline_info/provenance_<date-time>_<step>.json` (same date-time as its execution trace/report/timeline), so a
  later run (e.g. step `analysis` after `consensus`) no longer leaves only the latest record. `provenance.json` still
  describes the latest run; `run.record` names the run's own copy.

## [1.1.0] - 2026-12-03

### `Added`

- cNMF analysis: `cluster_labels`, a CSV of cell labels (barcodes in the first column, then one column per
  labelling) joined into `obs` before the analysis, so `clusters` can name clusters chosen or merged after the
  pipeline's clustering, e.g. after stability checks. Every cell needs a label; a column already in `obs` or starting
  with `GEP_` is an error, and nothing is changed unless the whole file is valid. The file is listed in
  `analysis_call.json`.

### `Removed`

- cNMF: the usage refit check after consensus (`cnmf_refit_usage`, `bin/refit_usage.py`, the
  `*.consensus.refit.txt` files) and the analysis option `--usage_source`. Gene names reach cNMF as plain strings
  (since 1.0.0), so cNMF's own `*.usages.k_*.consensus.txt` is correct, and the analysis reads it. Older run folders
  prepared from `string` gene names are no longer caught (docs/cnmf.md, Gene names).

## [1.0.0] - 2026-12-02

### `Added`

- cNMF: `step: cluster` runs only subset → TopOMetry → cluster comparison + clustree, so the clusters (and from their
  number the range of k) are chosen before factorizing. Step `cnmf` on the same outdir then starts each subset from
  the files step `cluster` published (`anndatas/counts_<tag>.h5ad`, `hvgs_<tag>.csv`, `anndatas/adata_topometry_<tag>.h5ad`)
  if they were made from the same subset of the same input, and stops otherwise; `recluster: true` redoes them.
  The record (`anndatas/subset_<tag>.json`) also holds the sha256 of each file, checked on a compute node
  (`cnmf_reuse_check`) before prepare, so a set left mixed by an interrupted copy is not reused.
- cNMF: subsets by several columns and several values: `where: {column: value or [values]}` with a folder `name`, e.g.
  a range of ages within one tissue. `column` + `value` still works.
- cNMF analysis: `docs/conventions.md` states the rules of the GEP analysis (choosing k and GEPs, mean usage, minimum
  group size, membership rule, enrichment display, colours, dot plot, SuperPlots) as methods text, with references and the licences of the
  reference data.
- cNMF analysis: the genes of each GEP follow a membership rule: of the top 200 genes by cNMF score
  (`membership_genes`), those whose group-mean log-normalised expression follows the GEP's group-mean usage across
  cluster x age groups (linear regression R² > 0.5 with a positive slope, `membership_r2`; Spearman rho > 0.5,
  `membership_rho`). Every tested gene is in `csvs/gep_genes.csv` / `excel/gep_genes.xlsx`; the kept genes, in the
  layout of `top100_genes.csv` (which is unchanged), are in `top_genes_filtered.csv` / `.xlsx`. With fewer than 5
  groups no gene is kept by the rule, with a warning in the log and the report. Gene panels, SuperPlots, the
  gene heatmap and the report use the kept genes in score order, falling back to the top genes by score (with a note)
  for a GEP that keeps none.
- cNMF analysis: PROGENy pathway activity per GEP (decoupler ULM; mouse, top 500 genes per pathway), shown first. Needs
  the new `progeny` file: rerun `python bin/fetch_resources.py` and add `progeny:` to `run.yaml`.
- cNMF analysis report: an Enrichment tab (PROGENy first, then GO BP and CollecTRI) with a ranked table of gene sets for
  each GEP; the GEP explorer lists the GEP's genes with R² and Spearman rho.
- cNMF analysis: `report.html`, a self-contained interactive report with tabs (overview, projection, obs explorer, GEPs,
  SuperPlots, heatmaps, dot plot, methods) in light and dark. Needs the rebuilt `cnmf-analysis` container (plotly,
  jinja2); without them the report is skipped with a warning.
- cNMF analysis: SuperPlots (Lord et al. 2020) of GEP usage by age (top genes with `superplot_genes`), with means over a
  configurable biological `replicate` column, coloured by `batch`; cells are shown as violin outlines (as points, in
  mixed order, for figures with up to `superplot_max_points` cells; default 0).
- cNMF analysis: heatmap of each GEP's genes by age.
- cNMF analysis: marker dot plot from the cluster DGE table (each gene listed once), split by cell type.
- `tests/python/` (pytest), run in CI.

### `Changed`

- cNMF: results of an earlier analysis in the input AnnData are set aside before TopOMetry, for subsets and the whole
  dataset alike, so they can't be mistaken for the run's own: `GEP_<n>`, `topo_clusters_*` and `pca_leiden_*` columns
  (and their colours) get the prefix `parent_`; `obsp`, `varm` and `uns` (except colours) are dropped. The whole
  dataset now also goes through the subset process (published as `anndatas/adata_<name>.h5ad`, with the subset's
  definition in `subset_<name>.json`); `cnmf_subset` gets memory from the input's size.

- cNMF analysis: usage heatmaps (by cluster, by age, cluster x age) show the **mean usage** of each group on a fixed 0-1
  scale instead of the % of cells above a usage cut-off; every GEP is shown. `usage_cutoff` and `all_geps` are removed
  (a run.yaml that still sets them stops with an unknown-setting message); `csvs/gep_use.csv` describes each GEP but no
  longer filters. The SuperPlots drop the "fraction of cells above the cut-off" panel (their markers are mean usages).
  Figures renamed: `gep_usage_pct_by_*` -> `gep_usage_mean_by_*`, `gep_usage_topgenes_*` -> `gep_usage_genes_*`.
- cNMF analysis: `gep_usage_heatmap_cluster_age` is one heatmap: a row per cluster x age group (blocks by cluster, age
  colour strip), a column per GEP.
- cNMF analysis: the smallest group summarised is 20 cells (`min_cells`, new run.yaml setting; was 10), used for the
  heatmaps, SuperPlots, membership groups and DGE clusters.
- cNMF analysis: gene colour scales on projections (figures and report) end at the 99th percentile over all cells, or,
  for genes detected in under 1% of cells, the 99th percentile among expressing cells (was: the maximum).
- cNMF analysis: enrichment significance uses the Benjamini-Hochberg adjusted p-value within each GEP (adjusted
  p < `--pval`, 0.05; previously raw p). Plots show enriched gene sets only (significant, positive score); the CSV
  tables keep every gene set in both directions, with p, adjusted p and a `significant` column; the Excel workbooks keep
  the significant sets, both directions. The report lists every PROGENy pathway and at most the 50 strongest
  significant GO / CollecTRI sets per GEP.
- cNMF analysis figures use a light-to-dark UCL purple ramp (replaces viridis); heatmaps are split into cell-type blocks
  (`celltype_group`) without frames, on a fixed 0-1 scale and with one GEP order; projection panels have corner
  arrows, italic gene names, the percentage of nuclei each gene is detected in, and colour bars labelled with 0 and
  their maximum; enrichment plots are thin lines with dots instead of bars.
- Every step writes its AnnData files with plain strings (`bin/plain_strings.py`, `write_plain`): names, text columns
  and categories of obs, var and `.raw` (including `.raw.varm`), and DataFrames and arrays in `obsm`, `varm` and
  `uns`, are converted from pandas' nullable `string` type right before the write, as are text columns, arrays and
  indexes of any string type that have missing values (values unchanged; missing values stay missing), and text
  Series and Index in `uns` are stored as arrays. Missing cell or gene names are the exception: the write stops with
  an error naming `obs_names`/`var_names`, so correct them before writing.
  `conf/base.config` no longer sets `ANNDATA_ALLOW_WRITE_NULLABLE_STRINGS`, so pipeline outputs can be read and
  written again with anndata's default settings (files written with it broke `write_h5ad` in downstream code, and cNMF's `consensus`, docs/cnmf.md).
  obs/var text columns that were stored as `string` now come back as categoricals, so downstream code that assigns
  new labels to them must add the categories first (e.g. `.cat.add_categories`) or convert them with
  `.astype(object)`, which keeps missing values (`.astype(str)` turns them into the text `nan` under pandas 2).

### `Fixed`

- cNMF analysis: the 99th-percentile colour cap of the projection panels was ignored by scanpy (a NumPy number was
  returned), so panels were scaled to the maximum.
- cNMF analysis figures: age colours span all age categories (seaborn 'husl', in age order), not only the ages present,
  so an age has the same colour in every subset.
- QC cluster plots for TopOMetry's spectral latent space (e.g. `spectral_scaffold`): `clustree` plotted the PCA
  clusterings and the comparison plot showed none (it looked for `topo_clusters_res_*`). Both now use the series of
  the chosen latent space. Multiscale spaces (as in the paper run) were not affected.
- cNMF usages: when the input stored gene names in pandas' nullable `string` type, cNMF 1.7.1's `consensus` paired
  genes in alphabetical order in its final usage refit, so `*.consensus.txt` usages were noise (the refit file was
  right). The subset, TopOMetry, counts and analysis scripts now store names and text columns (including `.raw`) as
  plain strings when they read their input (`bin/plain_strings.py`), and the refit step stops if cNMF's own usages
  differ from it (`refit_usage.py --min_r`, default 0.99).
- `ucl_myriad`: CellBender jobs ask for 20 GB of job temporary space (`--gres=gpu:1,tmpfs:20G`); with Myriad's
  default 100 MB, saving the checkpoint failed ("file write failed"). Tested on a Myriad GPU node with the test data.
- Relative `adata`, `celltype_csv`, `cellbender_csv` and `qc_stats` paths in run.yaml are taken from the launch folder
  (tasks failed with "Not a valid path value").
- Test data: `test/adata_test.h5ad` is now built by `test/make_test_data.py` from a public Parse Biosciences mouse lymph
  node nuclei dataset (CC BY 4.0) plus simulated empty droplets; `test/celltype_test.csv` lists lymph node markers.
  `test/generate_test_from_raw.py` is removed.
- run.yaml checks: blank required settings count as missing; dataset `name` may only use letters, digits, `_`, `.`
  and `-`; text settings may not contain spaces or line breaks; a misspelt top-level setting (e.g. `outdri`) now stops the run.
- Provenance guard: a copy of the pipeline that isn't tracked by the git repository around it, or a failed
  `git status`, is no longer taken for a clean commit. An unreadable `.sha256` cache or an image-hashing error no
  longer stops the final `provenance.json` from being written.
- `bin/helpers/setup-containers.sh` keeps images that already exist (`--force` rebuilds), so it can be rerun after a
  failure, and can build single images (`setup-containers.sh utricle-qc`).
- README: minimum Nextflow is 25.10 (nf-schema 2.5.1 needs >= 25.04); `skip_cellbender: false` needs a GPU;
  `container_dir` must be an absolute path when running `lipovseklab/qc-pipeline` from GitHub.
- cNMF: a rerun with another `--seed` in an existing run folder no longer mixes old and new spectra: PREP records the
  seed in `<run>/cnmf_seed.txt` and stops on a mismatch (or on factorize results with no seed record).
- cNMF: TopOMetry PCA asks for at most `min(100, cells - 1, genes - 1)` components, so small subsets no longer fail.
- cNMF: run and sample names are limited to letters, digits, `_`, `.` and `-` (they are used in shell commands).
- cNMF: the Myriad profile uses `apptainer`, like the QC pipeline, so the two configs no longer enable two engines.
- cNMF README: `apptainer pull <file> <URI>` argument order and the correct image tag (`cnmf:1.7.1--pyhdfd78af_0`).
- `containers/utricle-qc.def` had a typo (`reBootstrap`) that stopped it building.

### `Changed`

- cNMF analysis figures keep colours already stored in the AnnData (`uns['<column>_colors']`, e.g. a project's fixed
  cell type and cluster colours) instead of replacing them; new colours are made only for columns without them.
- New colours (for groups without stored ones) are UCL colours: the 13 core UCL colours first, in an order that stays
  distinct for colour-blind readers, then tints and shades (no near-black or near-white; 54 in all), placed on the
  projection so that groups that touch get the most different colours (`bin/ucl_palette.py`, shared with our paper
  notebooks).
- Cluster plots: QC/outliers and the cNMF steps share one implementation (`bin/cluster_series.py`, `bin/clustree_series.R`
  in `clustree.sif`); `bin/clustree.R` is removed. QC's `combine_clusters` writes the cluster table that the
  `clustree` step plots, so `clustree` now runs after it. File names are unchanged. On the paper outlier run the
  comparison plot is byte-identical and the clustree tree is the same, with clusters in numeric order (0, 1, 2, ...)
  instead of text order (0, 1, 10, ...).
- `ucl_myriad` profile: Myriad's new operating system and Slurm scheduler (`myriad-ng`) instead of SGE. QC and
  outlier steps get memory and time sized from the paper runs (Slurm's default is 1 GB per core), CellBender goes to
  the `gpu` partition with `--gres=gpu:1`, and steps without a time limit get 24 h. README: load Java 17+ on Myriad.
- cNMF is part of the main pipeline: `step: cnmf`, `consensus` and `analysis`, driven by the same `run.yaml` as QC
  (a `cnmf:` block under the dataset, with one entry per subset; `examples/cnmf.yaml`, `docs/cnmf.md`). This replaces
  `analysis/cnmf/` with its own `main.nf`, configs, samplesheet and `--sample`/`--selected_k` flags: the chosen k,
  threshold and clusters are now written per subset in `run.yaml`. Outputs go to `<outdir>/cnmf/<tag>/`. The images
  come from `container_dir` like the QC images (`setup-containers.sh cnmf_env cnmf-analysis clustree`).
- cNMF: `--step refit_usage` is gone; the consensus step always refits (rerun it to refit). Task logs are no longer
  copied to `<tag>/logs/` and the per-sample `trace.txt` is not kept: Nextflow's execution trace and report in
  `pipeline_info/` cover every run. A run name recorded in the outdir is reused, so `--run_date` is not needed to
  resume on another day.
- One `bin/topometry.py` for QC and cNMF: the cNMF copy's extra outputs (gene filter before HVG selection, HVG list,
  counts) are behind `--cnmf_outputs`. The PCA size guard for small subsets now applies to QC too (no change for
  datasets with more than 100 cells and HVGs). The cNMF clustree script is `bin/clustree_series.R`.
- vaeda runs on the CPU (no `--nv`): the paper run did (its TensorFlow found no CUDA libraries, and its calls match a
  CPU rerun exactly), and on the paper data a GPU run on a 5 GB GPU ran out of memory after 40 min.
- `ucl_myriad` profile: `container_dir` defaults to `~/Scratch/containers`; `queueSize` 800 for the cNMF factorize jobs.
- A stray word on the command line (e.g. `threshold 0.5` without `--`) stops the run, for every step.
- CI lints the whole pipeline.
- `bin/helpers/setup-containers.sh` passes `APPTAINER_BUILD_OPTS` to `apptainer build` (on WSL:
  `APPTAINER_BUILD_OPTS=--ignore-subuid` when a build stops with "failed to mount binfmt_misc filesystem").
- `bin/helpers/setup-containers.sh --dest <folder>` puts the images where `container_dir` points (e.g.
  `~/Scratch/containers`, the `ucl_myriad` default) instead of the clone's `containers/`.
- cNMF: a numeric subset value matches a numeric (or numeric categorical) obs column; `summary_cols` reach the
  analysis as one comma-separated list; a whole-dataset run with `hvgs` gives cNMF the raw counts (`.raw` or
  `layers['counts']`, via `bin/cnmf_counts.py`) instead of `X`; subsets without `selected_k` need no earlier run for
  consensus/analysis; `topometry.py --min_cells` sets both gene filters; the factorize and combine retry exceptions
  are no longer overridden by the common cNMF retry rule.

- Container recipes: removed the WSL `ssl_verify false` workaround; pinned `cellbender==0.3.0`, `scikit-misc==0.5.2`
  and `hnswlib` to the versions in the image used for the paper runs; dropped machine-specific `prefix:` lines.
- `bin/helpers/setup-containers.sh` works from any folder and stops on the first error.
- `params/cellbender_params.csv` moved to `examples/cellbender.csv`.

### `Removed`

- `analysis/cnmf/scripts/` (the older qsub route; the Nextflow pipeline replaces it) and the duplicate
  `analysis/cnmf/envs/utricle-qc.{def,yml}` (the QC pipeline's `containers/utricle-qc.def` is the one recipe).
- `bin/helpers/myriad.sh` (called a script that no longer exists), `bin/helpers/nextflow-rsync.sh` (replaced by the
  run archiving in the project repo) and the unused `params/join_params.csv`.

### `Added`

- Provenance guard: the pipeline stops on uncommitted code unless `--allow_dirty true`, and every run writes
  `pipeline_info/provenance.json` (commit, tag, command, settings, status, container sha256).
- CI on pull requests: `nextflow lint` and nf-test stub runs (`.github/workflows/ci.yml`).
- Stubs for the CellBender branch (`get_batches`, `split_adata`, `run_cellbender`, `join_adatas`,
  `plot_barcode_rank`) and a stub test with `skip_cellbender: false`.
- Restructured the pipeline into nf-core directory conventions: `main.nf`
  entry point, `workflows/qc_pipeline.nf` (named workflow), `workflows/outlier_removal.nf`
  (standalone second entry point), `modules/local/<name>/main.nf` (one process
  per module directory), `conf/base.config` + per-profile `conf/*.config`,
  `nextflow_schema.json`.
- Added `params.celltype_csv` to `workflows/outlier_removal.nf`, replacing a
  hardcoded absolute path to `test/celltype_test.csv` in the previous
  `outlier_removal.nf`, so the pipeline is portable outside its original
  checkout location.

### `Notes`

- Ported from the flat pipeline in the parent `nextflow/` directory
  (2026-08-24). Only the modules/scripts actually used by
  `qc-pipeline.nf` and `outlier_removal.nf` were carried over.

[unreleased]: https://github.com/lipovseklab/scstages/compare/v2.0.0...HEAD
[2.0.0]: https://github.com/lipovseklab/scstages/compare/v1.2.0...v2.0.0
[1.2.0]: https://github.com/lipovseklab/scstages/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/lipovseklab/scstages/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/lipovseklab/scstages/releases/tag/v1.0.0
