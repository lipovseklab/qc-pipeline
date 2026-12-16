# scstages: Changelog

All notable changes to scstages are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and version numbers follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### `Added`

- **`report_well`** (report only; no results change): an obs column of wells. The QC report shows % doublets per well
  as a plate grid, also when doublets are called per batch. Default: `doublets_unit`, as before.
- **JS syntax check** (no results change): `tests/python/test_report_js.py` runs `node --check` on each report
  script, so CI finds a syntax error before a report is empty. Skipped where `node` is not installed.
- **Programmes report, Cluster × sample heatmap** (no results change): with a sample column, the Heatmaps tab always
  has a Cluster × sample view (one block per cluster, one row per sample). Samples are in samplesheet order;
  `programmes_order` sorts them by its value first. The usage-by-sample plot uses the same order.
- **Programmes report, anti-correlated GEPs** (no results change): inside each cluster, the Spearman ρ between GEP
  usages. The GEP explorer names the GEPs anti-correlated with the GEP (ρ < −0.3, `--anti-rho`) in its active
  clusters; in Within a cluster, GEP B lists only the GEPs anti-correlated with GEP A. A cluster that is not tested
  (too few nuclei with usage) is named as such.
- **Reference files in provenance** (no results change): `provenance.json` gives the path and sha256 of each
  reference file the run can read (species file, `genes_gtf`, gene sets, ligand-receptor resource,
  `communication_resource`, `programmes_hvgs`), taken when the run ends. `fetch_resources.py` writes `<file>.json`
  beside each file (source, date, sha256); a file already there, or a record it cannot read, gets an unknown source.
- **Programmes report, Usage by cluster** (no results change): clusters on the x axis, GEP usage on y, one decile
  boxen per order value inside each cluster (order colours). New: usage by sample, one boxen per sample, in order
  value order. Both plots are short (one third of the earlier height). No warning when there is no order column.
- **Reports** (no results change): the QC report's Damage panel links its sources (DOIs in the species files); the
  clusters report's TopOMetry tab has the eigenvalue plots, as in the QC report.
- **`-resume` warning** (wording/docs only; no results change): when the pipeline code is not the same as the earlier
  run's in `outdir` (another commit, or edited files), the log warns that cached tasks can keep the earlier code's
  results. `provenance.json` keeps the code of every launch since the last fresh run (`pipeline.code_history`: commit,
  edited files, label), so each later `-resume` warns too. Launches are compared on the commit, so a moved tag warns.
- **Documentation site** (Zensical, published on GitHub Pages by `.github/workflows/docs.yml`): Quickstart, Install,
  First run, Your data, Running on a cluster; a page per stage and per report; concept pages (replicates, count
  splitting, dispersion, choosing k, interpreting programmes, provenance); Settings, Columns, Resource files,
  Containers, Troubleshooting, Development and testing, Planned updates, Citations, and this changelog. The README
  is shorter and points to the site.
- **Split check** (step `clusters`): in each count split, a dispersion group is flagged as too coarse when more than
  5% of its genes have negatively correlated half-A and half-B residuals within half-A clusters × replicate. The
  Methods tab lists the groups flagged in half or more of the splits, the share of Poisson-like genes and the median
  theta.
- **Replication warning**: the cluster tabs and the Overview warn when there are no replicates or when most cluster
  pairs share too few replicates to pair.
- **Damage tab** in the QC report. The Inputs table shows file dates.
- **`overwrite`** setting and an outdir check at launch: a new run stops if the outdir holds an earlier run's results,
  unless `-resume` or `overwrite: true`.
- **Report command** on the Provenance tab, with a pointer to `pipeline_info/provenance.json`.
- `docs/reference/columns.md`, generated from `assets/columns.yaml`.
- CI: on a tag push, the tag must be `v<manifest.version>` and CHANGELOG.md must have the release heading.
- **compare_within per subset**: a `subsets` entry can set `compare_within` (an obs column, or null for none). Without
  it, the subset uses `communication_compare_within`. The Excel info tab shows each scope's value.
- **One-command setup**: `bin/helpers/setup.sh --species <mouse|human> --dest <dir>` gets the images
  (setup-containers.sh), makes the reference files in them (fetch_resources.py, build_liana_resource.py) and writes
  `<dir>/scstages.yaml` (`container_dir`, `resources_dir`) for `-params-file`. It logs to `<dir>/setup.log` and is safe
  to run again: it keeps what is there, and never changes a `scstages.yaml` that sets other folders. `<dir>` may not
  hold spaces, quotes or shell characters (the pipeline refuses them). `--vaeda`, `--build`, `--force` as for
  setup-containers.sh, which now warns when a kept image is not the registry's image for this version.

- **k rule** (`k_rule: true`, default): step `cnmf` rebuilds the consensus at every `k` of the run and counts the new
  reliable GEPs per step of the grid (reliable = found in >= 0.8 / 0.9 of the runs at cosine >= 0.9; new = no match
  at the previous k). It suggests the k before the first step that adds none (`k_rule/k_rule.png`, tables). Step
  `consensus` then writes each GEP's reproducibility at `selected_k` with cNMF's GEP numbers
  (`gep_checks/reliability.csv`), which the report's programme tab now uses by default (`gep_checks: none` leaves it
  out). New settings `k_rule`, `k_rule_reproducibility`, `k_rule_threshold`, `k_rule_cosine`; the k rule settings
  don't invalidate a resumed factorisation. `bin/k_rule.py`; docs/cnmf-reference.md, "Choosing k".
  - A k with too few replicate components below `k_rule_threshold` is left out of the rule (named in `k_rule.json`).
  - `gep_checks/` is used by default when it holds tables; if it has a `reliability.json` (from step consensus), only
    when that matches `selected_k` and `threshold` and its checksum of `reliability.csv` is right (otherwise step
    analysis warns and leaves it out). `reliability.json` also records when it was written and the report's
    description, so the pipeline never writes `meta.json`; your own tables there stay, and steps consensus and
    analysis warn when they may belong to an earlier k.
  - A resumed run that reuses a cached k rule or reliability task copies its results again (`overwrite: true`).
  - The neighbour matches in `reliability.csv` are rebuilt as the k rule builds them (`k_rule_threshold`).

### `Changed`

- **Ambient RNA flag** (wording/docs only; no results change): settings, column meanings, log messages and code
  comments say "ambient RNA flag", as the reports do, not "ambient label". The column (`qc_ambient`) and the record
  keys keep their names.
- **Communication report, Type list** (no results change): with a type chosen, Table and Dot plot show the top N of
  that type in each pairing (new column `rank_in_type`). Before, they showed only that type's share of the top N over
  all types.
- **Reports, Provenance tab** (no results change): no local folders. A pipeline script shows as its path in the
  pipeline (e.g. `bin/qc_report.py`); other paths, absolute or relative with folders (commands, settings such as the
  labels file), show as the file name. The report command is quoted per argument, so a path with spaces stays one
  item.
- **Communication report, Pathways tab** (no results change): every pathway with enough edges in at least one
  replicate is listed, the same list in every replicate and view (a pathway with no edge shows 0), as a bar chart
  on the right; click a bar to open the pathway. Sort by only sorts the bars. "sends / receives" shows only when a
  group is picked.
- **cNMF density threshold per k** (step `programmes`; changes results): the first gap above the main peak of the
  local density histogram (the middle of the first run of 2 or more empty bins, of the 60 the report draws),
  instead of Otsu's method. Otsu cut inside the main group at most k. With no gap, every component is kept. The rule
  is permissive on purpose. `k_rule_steps.csv` keeps the threshold as used (not rounded to 4 decimals).
- **`clusters_min_found` default 6 → 5** (step `clusters`; changes results): a cluster of the selected split stays
  when at least 5 of the 10 splits find it (half, the selected split included).
- **TopOMetry basis choice** (steps `qc` and `clusters`, `*_basis: auto`; changes results): the basis and the map
  are chosen together. Each map is paired with the basis it is made from; a pair scores the mean of the basis's and
  the map's mean of PF1, PJS and SP; the best pair wins. Before, the basis with the best SP was chosen first, then
  its best map. A basis with a lower mean can now win when its map is much better. The record names the rule
  (`basis_rule`); the TopOMetry tab of an older record does not state the pair rule.
- **QC report**: the batch column is called "batch" on every tab (the subtitle names the obs column), and the Steps
  tab chooses a batch with buttons. The ambient label is called the ambient RNA flag. CellBender plots and table have
  titles. Outliers: a "kept nuclei only" toggle; under each cluster, its kept nuclei and their % of its singlets; the
  table has kept and kept (%) after singlets. Damage panel: a table groups the genes by function (the reason's text
  before ";"); one gene's map shows its reason under the name.
- **Cluster DGEs: a pair of clusters that shares no replicate is not tested** (label `sharing no replicate (cannot be
  tested)`). It has no gene or GO rows, and its `pair_summary` counts are empty. `unique` markers and
  `min_logFC_vs_others` cover the clusters that were tested. The report lists the untested clusters. **Results
  differ from earlier runs** with such pairs.
- **Missing replicate values are refused**: clusters, programmes (before cNMF) and communication (labelled nuclei)
  stop when a nucleus of the scope has no replicate. Blank text (`''`, `nan`, `None`) counts as missing. A blank
  `clusters_dispersion_groups` value is refused too.
- **compare_within** is checked on the labelled nuclei only, and each needs a value. It may not name a column that
  the stage writes (e.g. `edge`, `edge_rule`).
- **Settings renamed**: `qc_min_cells` is now `qc_min_cells_per_gene`, `clusters_min_cells` is now
  `clusters_min_cells_per_gene`. The old names stop the run with a message.
- The `geps.csv` column `using clusters` is now `active clusters`.
- Cluster markers without replicates: the rest takes an equal share of nuclei from each other cluster (it was a
  random sample of all other nuclei, so the largest clusters supplied most of it).
- Steps `programmes` and `communication` use only nuclei that pass QC (`qc_pass`). In all three later stages
  (clusters, programmes, communication) a missing `qc_pass` counts as failed, with a warning that gives the count
  (step clusters kept NaN as passed).
- `docs/parameters.md` is now `docs/reference/settings.md` (generated).
- The old pages `docs/getting-started.md`, `docs/clusters.md`, `docs/programmes.md` and `docs/communication.md` are
  replaced by the documentation site.
- The no-replicate warning says that p-values and FDRs are underestimated.
- **vaeda image** rebuilt from conda-forge and PyPI (no Anaconda `defaults`, no test.pypi), from lock files like the
  other images, on a base image pinned by tag and digest. vaeda itself comes from its repository at commit
  7b4979c12d92 (0.0.30 was on test.pypi only). Its simulated doublets now use a seeded NumPy Generator, so **vaeda's
  doublet calls differ from v1**. No CUDA packages: the pipeline runs vaeda on the CPU.
- **Release images** `v2.0.0` (`bin/helpers/setup-containers.sh`).
  - R in the images uses only the image's library, also when the host sets `R_LIBS`, `R_LIBS_USER` or `R_LIBS_SITE`
    and with `Rscript --vanilla` (a direct `apptainer exec` passes host variables in; pipeline tasks never had them).
  - pip checks the vaeda source archive against its sha256; `/licenses/packages.tsv` names its commit as the version.
  - The pip record of a build (`envs/<name>.pip.txt`) keeps a package installed from a URL as `name @ URL`
    (`containers/pip_record.py`).
- Clusters and programmes reports: the Projection tab shows three maps in a line, and adds a map by sample (the
  samplesheet's `sample` column; new report option `--sample`). "Nuclei in the maps" is shown only when the maps hold
  a sample of the nuclei.
- Clusters report: the text uses the terms of the docs (merge rule, split selection, cluster selection) in place of
  "rule 1" and "rule 3". The table files keep their column names. Methods is rewritten in sections (count splitting,
  clusters, pair tests, cluster DGEs). Mean ARI has 2 decimals; the across-replicates warning is shorter; the DE dot
  plot gene names are not in italics.
- Programmes report: the GEP explorer shows the usage and five genes (3 programme genes by within-cluster ρ, 2 marker
  genes) in a 2 × 3 grid, with the draw-order control above it. Usage by cluster has clusters as rows and usage
  along x (one panel per order value). The by-cluster heatmap shows its row dendrogram. These two tabs scroll as a
  page, with no inner scroll box. The overview column "against" is now "genes against", with a note.
- Communication report: the edge-count heatmap is titled "edges per sender → receiver", with a note on what an edge
  is; the dot plot grows with the number of pairs; Methods follows the sections and terms of the stage docs (and no
  longer points to an Uptake tab that does not exist).

### `Fixed`

- **Reports, shared plots** (no results change): Plotly wrote axis domains back into a shared layout object, so a
  plot drawn after another could lose its subplot layout (QC report: the damage grid drew every gene in one box after
  a single-gene map). `draw()` now gives Plotly a copy.
- **TopOMetry tab** (no results change): the colour bars of the scores table get a fixed width beside each block, so
  they no longer overlap the next block on a narrow page.
- **QC report, Damage panel** (no results change): the small maps of the grid draw about 8,000 nuclei each,
  sampled from every QC cluster (at least 20 each); the large map draws the whole sample. The tab opens faster. The Outliers note says what a purple cluster number
  means (the ambient RNA flag).
- **Communication report, Table downloads** (no results change): types whose names differ only in punctuation (e.g.
  `A/B` and `A B`) get different file names (`A-B`, `A-B-2`).
- Reports: the TopOMetry scores table no longer falls back to Plotly's orange default colours; one colour scale per
  score group (local, global, mean), over bases and maps, with a colour bar each.
- QC report: going from one damage-panel gene back to the grid no longer breaks the plots (the hidden plot is freed).
- Clusters and programmes reports: on a window narrower than 1000 px, the Final splits plots no longer collapse to
  zero height.
- Clusters report: a scope with fewer replicates than `clusters_min_replicates` (for example one pool) now gets a
  warning on the Overview and cluster tabs: the merge rule can merge no pair (pairs that share fewer replicates are
  tested and reported, but cannot merge). Before, the report was silent.
- **Doc links**: code comments and two error messages (the missing ligand–receptor resource) named doc pages that
  the new site moved; they now name the new pages, and the messages give the site URL. A test checks that every doc
  page and site link named in the code exists. The samplesheet `name` message says the name is recorded in the
  provenance (it is not used in file names).
- Reports: diverging colour scales no longer fall back to Plotly's red default (the last stop could round to just
  above 1).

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
