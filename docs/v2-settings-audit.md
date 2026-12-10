# v2 settings audit

Working document for the v2.0.0 restructure (build step 1). It lists every setting in v1.2.0 (main at c3cecc3):
where it is set today, its default, where it goes in v2, and whether it is checked before the run. When v2 is
built, the "v2" columns become `docs/usage.md` and `nextflow_schema.json`; this file is then deleted.

Key for **Now**:
- `run` = top-level setting in `run.yaml`
- `ds` = key of the dataset entry (`datasets: [ ... ]`)
- `cnmf` = key of the dataset's `cnmf:` block (or of one of its `subsets:` entries)
- `fixed` = hard-coded in a script or module; the user cannot change it

Key for **Checked now**: `schema` = type-checked by nf-schema; `main.nf` = checked in main.nf (unknown keys, types);
`–` = not checked.

Key for **v2 home**: `sheet` = samplesheet column (facts about the data); `params` = params file (top level);
`params.<stage>` = a setting of one stage; `subset` = per subset entry; `remove` = goes.

---

## 1. Summary

| | Count |
|---|---|
| Settings a user can change today | 72 (9 run, 13 dataset, 45 cnmf + 5 subset keys) |
| Hard-coded settings that change results | 24 (section 7); in v2 all become settings except vaeda's internals |
| Settings type-checked before the run | all: run and dataset by nf-schema + main.nf; cnmf block only by main.nf (nf-schema can't check list entries) |
| Seeds | 12 places: 9 fixed in code, 1 a setting (cNMF), 1 implicit (PCA), report sampling (display only); section 8 |
| Old profiles holding dataset paths | 2 (`conf/alldata.config`, `conf/postnatal.config`): remove |

v2 will have ~75 user settings over 6 stages (after removals, plus LIANA and the outlier rule). That is enough for
a docs site (section 9).

---

## 2. Run settings (top level)

| Setting | Now | Default | v2 home | v2 name / change | Checked now |
|---|---|---|---|---|---|
| step | run | – (required) | params | replaced by `start` + `stop` (stage names: cellbender, qc, outliers, clusters, programmes, communication) | schema |
| datasets | run | – | sheet | replaced by `input: samplesheet.csv`; one row per dataset | schema (list) |
| outdir | run | `results` | params | same | schema |
| container_dir | run | `${projectDir}/containers` | params | same | schema |
| allow_dirty | run | false | params | same | schema |
| trace_report_suffix | run | date-time | params | same (rarely set) | schema |
| gmt, collectri, progeny | run | `assets/resources/*` | params.programmes | same; also used by clusters (camera GO) | schema |

## 3. Dataset settings (`ds`)

| Setting | Default | v2 home | v2 name / change | Checked now |
|---|---|---|---|---|
| name | – (required) | sheet | `name` | schema, main.nf |
| adata | – (required) | sheet | `adata` | schema, main.nf (exists) |
| batch | `plate` | sheet | `batch` (obs column) | schema, main.nf |
| sample | `sample` | sheet | `sample` (obs column) | schema, main.nf |
| – (new) | – | sheet | `replicate` (obs column; optional, one replicate if blank) | – |
| celltype_csv | none | – | **remove** with the cell-typing step (cell types come after the stop) | schema, main.nf |
| skip_cellbender | true | params | replaced by `cellbender: true / overrides.csv` (absent = already cell-called) | schema, main.nf |
| cellbender_csv | none | params.cellbender | overrides only (batch, expected_cells, total_droplets) | schema, main.nf |
| doublets | `scdblfinder` | params.qc | `qc.doublets` (scdblfinder, vaeda, both) | schema, main.nf |
| clusters | – (required for outliers) | params.outliers | `outliers.clusters`; default: the QC cluster column at `qc.resolution` | schema, main.nf |
| doublet_column | from `doublets` | params.outliers | same | schema, main.nf |
| mito_max | 1 | params.outliers | `outliers.mito_max` | schema, main.nf |
| mito_mad_floor | 1 | – | **remove** (mito MAD rule dropped, decided 10 Dec) | schema, main.nf |
| qc_stats | none | – | **remove**: counts travel in `uns['qc']` | schema, main.nf |

## 4. cNMF block (`cnmf`) and subsets

Today one block serves five steps (cluster, cluster_checks, cnmf, consensus, analysis). In v2 the cluster settings go
to the clusters stage, the rest to programmes. Subsets move to the top of params (shared by clusters, programmes and
communication).

**Subset selection**

| Setting | Default | v2 home | v2 name / change | Checked now |
|---|---|---|---|---|
| column | none | params | `subsets: [{name, column, values}]` | main.nf (text) |
| value | – | subset | `values` (list) | main.nf |
| where | – | subset | `where` ({column: value(s)}, all must match) | main.nf |
| name | – | subset | `name` (required in v2; used in column names, e.g. `cluster_mature`) | main.nf |
| run_name | auto | subset | **remove** (derived from `name`) | main.nf (text) |
| hvgs | none | params.programmes | `programmes.hvgs` (optional gene list) | main.nf (text) |
| recluster | false | – | **remove** (stages are explicit in v2) | main.nf (bool) |

**Clusters stage** (from `countsplit_*`, `cluster_color`, `projection`)

| Setting | Default | v2 name | Checked now |
|---|---|---|---|
| countsplit_splits | 10 | `clusters.splits` | main.nf |
| countsplit_start | 0.6 | `clusters.start_resolution` | main.nf |
| countsplit_max_start | 1.0 | `clusters.max_start_resolution` | main.nf |
| countsplit_theta_groups | `topo_clusters_ms_res0.4` | `clusters.theta_groups` (default: the QC cluster column) | main.nf |
| countsplit_min_share | 0.02 | `clusters.min_share` | main.nf |
| countsplit_lfc | 1 | `clusters.lfc` | main.nf |
| countsplit_fdr | 0.05 | `clusters.fdr` | main.nf |
| countsplit_min_replicates | 3 | `clusters.min_replicates` (fewer shared: "cell type + age", no merge) | main.nf |
| countsplit_min_jaccard | 0.6 | `clusters.min_jaccard` | main.nf |
| countsplit_min_found | 6 | `clusters.min_found` | main.nf |
| countsplit_min_nuclei | 10 | `clusters.min_nuclei` | main.nf |
| cluster_color | `ctype` | `clusters.describe` (optional obs column; **default none**) | main.nf |
| projection | `projection` | `projection` (shared; obsm key) | main.nf |
| – (new) | 3 | `clusters.min_cells` (gene re-filter, decided 10 Dec) | – |

**Programmes stage** (cNMF)

| Setting | Default | v2 name | Checked now |
|---|---|---|---|
| k | [20, 30, 40] | `programmes.k` (a list overrides the grid) | main.nf |
| – (new) | 10 | `programmes.k_step`: the grid starts at the number of clusters and goes up in this step (k rule) | – |
| n_iters | 100 | `programmes.n_iters` | main.nf |
| stride | 10 | `programmes.stride` | main.nf |
| seed | 42 | `seed` (one pipeline seed, section 8) | main.nf |
| selected_k | none | `programmes.selected_k` per subset (default: k rule) | main.nf |
| threshold | 2 | `programmes.threshold` per subset (default: per-k from the density histogram) | main.nf |
| k_rule | true | `programmes.k_rule` | main.nf |
| k_rule_reproducibility | [0.8, 0.9] | `programmes.k_rule_reproducibility` | main.nf |
| k_rule_threshold | 0.1 | `programmes.k_rule_threshold` | main.nf |
| k_rule_cosine | 0.9 | `programmes.k_rule_cosine` | main.nf |
| clusters | `clusters` | **remove** (the clusters stage's column) | main.nf |
| cluster_labels | none | **remove** (labels are the communication stage's input) | main.nf |
| cluster_checks, gep_checks | auto | **remove** (stages hand these on) | main.nf |
| age | `age_pretty` | `order` (optional obs column with an ordered condition, e.g. age); **default none** | main.nf |
| summary_cols | age, clusters, ctype_detailed | `programmes.summary_cols` (default: order, clusters) | main.nf |
| replicate | none | **sheet** `replicate` | main.nf |
| batch | dataset batch | **sheet** `batch` | main.nf |
| celltype_group | tissue / ctype / predicted_celltype | `programmes.group` (default: clusters) — v1.2.0's fallbacks are project names | main.nf |
| min_cells | 20 | `min_cells_group` (shared by programmes and communication) | main.nf |
| n_top_genes | 100 | `programmes.n_top_genes` | main.nf |
| membership_genes | 200 | `programmes.membership_genes` | main.nf |
| membership_r2 | 0.5 | `programmes.membership_r2` | main.nf |
| membership_rho | 0.5 | `programmes.membership_rho` | main.nf |
| superplot_max_points | 0 | **remove**: SuperPlots are not used (k60 run made them as files; no report tab or figure uses them) | main.nf |
| superplot_genes | false | **remove** (same) | main.nf |
| report | true | **remove** (every stage writes its report) | main.nf |
| report_cells | 30000 | `report.max_cells` (shared by all reports) | main.nf |
| geps_per_page | 6 | `report.geps_per_page` | main.nf |
| formats | `png,pdf` | `report.formats` | main.nf |
| analysis_dir | `analysis` | **remove** (fixed layout `<outdir>/<stage>/<subset>/`) | main.nf |

## 5. Communication stage (new; from `analysis/liana/` in the project repo)

| Setting | Paper value | v2 name |
|---|---|---|
| resource | CellChatDB v2 + connectomeDB2020 (deduplicated) | `communication.resource` (file; fetch script builds the default) |
| input values | log1p | **X must hold log-normalised counts** (normalise_total, then natural log1p). The contract reader stops if X looks like raw counts (whole numbers) or not natural-log scale. LIANA itself only half-checks: it prints "Assuming that counts were `natural` log-normalized!" (`_liana_pipe.py:512`) and stops only if values are too large to be logs (`:632`); its docs say the same. |
| expr_prop | 0.05 | `communication.expr_prop` |
| min_cells | 60 (= 3 / expr_prop) | derived; documented |
| n_perms | 1000 | `communication.n_perms` |
| seed | 1337 | `seed` (section 8) |
| edge rule | below the p = 0 tie | `communication.edges` (`below_tie`, `rank`) |
| groups | labels | `labels` (CSV or column) |
| adjacency table (caveats) | project repo | `communication.adjacency` (optional CSV; no default: tissue-specific) |

## 6. New settings from the v2 plan

| Setting | Default | Notes |
|---|---|---|
| start, stop | qc, programmes (communication with labels) | `stop` = last stage run |
| labels | none | CSV path or `{column: name}` |
| subsets | none (whole dataset) | list of `{name, column, values}` or `{name, where}` |
| cellbender | absent | `true` or overrides CSV; `cellbender_h5: folder` for runs done elsewhere |
| qc.min_genes | 200 | hard-coded in v1.2.0 (section 7) |
| qc.min_cells | 3 | hard-coded in v1.2.0 |
| qc.resolutions | [0.2, 0.4, 0.6, 0.8, 1, 1.2] | hard-coded in v1.2.0 |
| qc.basis | auto | which graph gets the Leiden series and which map the reports use. `auto` (default): the winners of TopOMetry's geometry-preservation comparison (basis: best SP, then PF1, PJS; projection: best mean of PF1, PJS, SP), as `find_best_embedding` already picks them in v1.2.0. A name (e.g. `ms_spectral_scaffold`) overrides. The comparison table and the choice go in the report and `uns`. In v1.2.0 Leiden ran on all three graphs before the choice; v2 evaluates first and clusters only the chosen graph |
| qc.pca_comps, qc.pca_npcs | 100, 40 | PCA baseline (comparison plot): components computed, PCs used for its graph. Hard-coded in v1.2.0 |
| qc.n_jobs | all cores | TopOMetry threads. 1 makes the graph exactly reproducible, but is **not recommended**: the whole-data run took 3.5 h on ~4.4 cores, so one core means most of a day |
| qc.resolution | 0.4 | the one outliers uses |
| qc.leiden | igraph | chosen after a check on real data (outlier outcome nearly unchanged; several times faster). v1.2.0 used leidenalg |
| doublets.unit, doublets.rate | per batch, auto | optional, warning above ~half a unit |
| outliers.nmads | 4 | hard-coded at 3 in v1.2.0 (v1 runs) |
| outliers.transform | log1p | new; v1.2.0 used raw values |
| outliers.reads_max | 75000 | hard-coded in v1.2.0 |
| outliers.rrna_max | 3 | new; no rRNA rule in v1.2.0 |
| outliers.ambient_column, outliers.ambient_max | background_fraction, 0.5 | label only |
| seed | 444 | one seed for every random step (section 8; ) |

---

## 7. Hard-coded settings that change results

| What | Where | Value | v2 |
|---|---|---|---|
| Minimal filter: genes per nucleus | `bin/minimal_filter.py:25` | 200 | `qc.min_genes` |
| Minimal filter: nuclei per gene | `bin/minimal_filter.py:26` | 3 | `qc.min_cells` |
| Outlier MADs | `bin/outlier_filter.py:241` | 3 | `outliers.nmads` (4) |
| Reads cap | `bin/outlier_filter.py:241` | 75,000 | `outliers.reads_max` |
| Mito MAD rule | `bin/outlier_filter.py` | 5 MADs above floor | remove |
| Leiden resolutions | `bin/topometry.py:95` | 0.2–1.2 (6) | `qc.resolutions` |
| Graphs clustered | `bin/topometry.py` (fit_adata) | pca, topo, topo_ms | `qc.cluster_graphs` (default ms) |
| Projections | `bin/topometry.py` | MAP, PaCMAP | `qc.projections` |
| Neighbours (TopOMetry) | `bin/topometry.py:123` | 30 (= npcs) | `qc.n_neighbors` |
| PCA baseline | `bin/topometry.py:21-29` | ≤ 100 comps, 40 PCs, cosine | `qc.pca_comps`, `qc.pca_npcs` |
| HVGs and scaling | `tp.sc.preprocess` defaults | TopOMetry defaults | record in `uns`; expose `qc.n_hvgs` |
| Intrinsic dimension (ID) | `bin/topometry.py`; TopOGraph defaults | estimator `fsa`, `id_ks` 50, quantile 0.99, 128–1024 components; summary of fsa + mle | `qc.id_method` (fsa or mle; TopOMetry has only these two), `qc.id_ks`, `qc.id_quantile`, `qc.id_min_components`, `qc.id_max_components`. These matter: the ID estimate sets how many eigencomponents the basis keeps. The fsa + mle summary stays as a report table |
| Gene filter for cNMF subsets | `bin/topometry.py --min_cells` | 3 | `clusters.min_cells` |
| CellBender learning rate | `modules/local/run_cellbender` | 5e-5 | `cellbender.learning_rate` |
| CellBender FPR, epochs | CellBender defaults | 0.01, 150 | `cellbender.fpr`, `cellbender.epochs` |
| scDblFinder settings | `bin/run_scDblFinder.R` | defaults, per batch | `doublets.rate` (above) |
| vaeda settings | `bin/run_vaeda.py:23` | defaults, `filter_genes=False` | keep. `filter_genes=False` stops vaeda picking its own 2,000 HVGs: `prep_doublets.py` already subsets to the pipeline's HVGs, so vaeda and scDblFinder see the same genes (vaeda's docs recommend filtering first when it is off) |
| k rule KMeans | `bin/k_rule.py:79` | n_init 10 | `programmes.k_rule_n_init` |
| Count-split Leiden | `bin/countsplit.py:164` | TopOMetry ms, random_state 42 | `seed` |
| Parse metric names | `main.nf:86` | tscp_count, mread_count, gene_count | `metrics` map (other platforms name these differently) |
| Report sampling | `gep_lib/qc.py` (VIOLIN_MAX), `gep_lib/report.py` | fixed caps | `report.max_cells` |
| Ambient-flag column | QC report draft (project repo) | background_fraction | `outliers.ambient_column` |

---

## 8. Seeds (reproducibility)

| Step | Where | Seed now | Deterministic? | v2 |
|---|---|---|---|---|
| CellBender | inside CellBender 0.3.2 (`run.py:82`) | 1234, fixed; no setting | No on GPU (CUDA float sums) | record version + GPU; say so in docs |
| scDblFinder | `run_scDblFinder.R:3,14` | `set.seed(42)`, `RNGseed = 42` | Yes for one cpus value | `seed`; record cpus |
| vaeda | `run_vaeda.py:23` | 42 | GPU/TF: not guaranteed | `seed` |
| PCA (baseline) | `topometry.py:25` | scanpy default 0 (implicit) | Yes (arpack) | pass `seed` |
| TopOMetry kNN + fit | `topometry.py:103-124` | random_state 42; `n_jobs=-1` | **No**: parallel approximate kNN | `seed`; `qc.n_jobs` (1 = reproducible, but not recommended: most of a day for the whole data) |
| Leiden (TopOMetry) | `topometry.py:38,105` | 42 | Yes given the same graph | `seed` |
| Count splits | `countsplit.py:126` | split index 0..n-1 | Yes | `seed + i` |
| Count-split Leiden | `countsplit.py:164` | 42 | Yes given the graph | `seed` |
| cNMF prepare / factorize | `cnmf_prep` | 42 (setting) | Yes (per-iteration seeds from it) | `seed` |
| k rule KMeans | `k_rule.py:79` | 1 | Yes | `seed` |
| LIANA permutations | project repo | 1337 | Yes | `seed` |
| Report subsampling | `gep_lib/qc.py`, `report.py`, `superplot.py` | 0 / SEED | Yes | keep (display only) |

Proposal: one `seed` setting (default 444, ) passed to every step above; each step records the seed it used in
`uns['<stage>']`. Steps that can't be made deterministic (GPU, parallel kNN) are listed in the docs and the report's
Provenance tab. A reproducibility test: the end-to-end test run twice, compare cluster labels (ARI) and kept nuclei.

---

## 9. Docs site?

Yes. ~75 settings over 6 stages, plus the AnnData column glossary and the output tables, is too much for one README.
- MkDocs (Material theme) on GitHub Pages: free for a public repo, built by a GitHub Action from `docs/`.
- Pages: Getting started, Usage (one section per stage), Parameters (generated from `nextflow_schema.json` with
  `nf-core pipelines schema docs`, so it can't drift), Output (files, tables, AnnData columns), Conventions,
  Reproducibility (section 8), Changelog.
- Read the Docs works too, but needs a separate account; GitHub Pages keeps everything in the repo.
- Build step 7.

## 10. Remove in v2

- `conf/alldata.config`, `conf/postnatal.config`: old dataset profiles (paths, `csv_paths`); unused since run.yaml.
- `qc_stats`, `mito_mad_floor`, `recluster`, `report`, `analysis_dir`, `run_name`, `clusters` / `cluster_labels` /
  `cluster_checks` / `gep_checks` in the cnmf block (stages hand these on).
- Project-specific defaults: `cluster_color: ctype`, `age: age_pretty`, `celltype_group` fallbacks,
  `countsplit_theta_groups: topo_clusters_ms_res0.4` → neutral defaults.

---

## 11. Code elegance (before building; )

Found by reading `bin/`, `modules/`, `workflows/`, `conf/` and `main.nf` (c3cecc3). Ordered by what they save.

**Two copies of the same logic**
1. **Outlier rule in two places.** `bin/outlier_filter.py` (`is_outlier`, `get_outliers`; what the pipeline runs)
   and `gep_lib/qc.py` (`outlier_thresholds`; what the QC report and the 10 Dec decisions used). v2: one
   implementation in `gep_lib/qc.py`; `outlier_filter.py` becomes a thin command that calls it and writes the flags.
2. **Two UCL palettes.** `bin/ucl_palette.py` and `gep_lib/style.py` both define `UCL_BASE` and categorical
   palettes. v2: one module (`gep_lib/palettes.py`); `ucl_palette.py` re-exports it for old imports.
3. **Input checks twice.** Types in `main.nf` (Groovy, ~250 lines) and columns in `bin/check_input.py`. v2: the
   schema checks types (nf-schema can check a samplesheet and nested params once the `datasets:` list goes), and
   one Python contract reader checks the AnnData per stage.

**Old per-step outputs the QC report replaces**
4. `qc_plots.py`, `plt_proportion.py`, `filtering_summary.py`, `report_stats.py`, `plot_barcode_rank.py` and the
   plots inside `outlier_filter.py` (~680 lines) draw what the QC report now shows. v2: the stages write
   counts to `uns`; the report draws them; these scripts and their modules go.
5. `cell_typing.py` + `celltype_csv` (marker table naming QC clusters): **drop** ().

**Repeated boilerplate in every script**
6. `sys.path.insert(0, <bin>)` in 13 scripts. v2: `env { PYTHONPATH = "${projectDir}/bin" }` in nextflow.config
   (Nextflow passes it into the container); delete the 13 lines.
7. Logging: 3 scripts use `logging` (two different formats), 12 use `print`. v2: `gep_lib.log.get(name)` with the
   lab format (`'{asctime} {levelname} {message}'`, `style='{'`), used everywhere.
8. Reading and writing AnnData: 21 scripts call `read_h5ad` directly; writes go through `plain_strings`. v2:
   `gep_lib.io.read(path, stage)` (reads + contract check + logs shape) and `gep_lib.io.write(adata, path, stage,
   record)` (plain strings + the `uns['<stage>']` record + checksum). One place for provenance.
9. `matplotlib.use('Agg')` in 10 scripts: **not needed**. Matplotlib ≥ 3.0 falls back to Agg when there is no display.
   v2: delete the 10 lines; set `MPLBACKEND=Agg` once in nextflow.config `env {}` so a cluster with X forwarding
   can't pick a GUI backend.
10. `--descriptor` (51 uses) and `name` mean the same thing: v2 uses `name` only.

**Nextflow**
11. `main.nf` is 897 lines: settings defaults, checks, image checks and the cNMF run builder. v2: settings in the
    schema; helper functions in `lib/` (Groovy classes Nextflow loads automatically) or a `utils` subworkflow, as
    in nf-core; `main.nf` only wires stages.
12. 21 QC/outlier modules have no resource label (they run on the default). v2: labels `process_small /
    process_medium / process_gpu` (nf-core names) in `base.config`; the cNMF labels map onto them.
13. Per-batch split → tool → join (`get_batches`, `split_adata`, `join_adatas`) is written out for each doublet
    tool and CellBender. v2: one `PER_BATCH` subworkflow that takes the tool as a process.

**Names that tie the pipeline to one project**
14. Container `utricle-qc.sif` (13 modules), `containers/utricle-qc.def`, `envs/utricle-qc.yml`, the manifest
    description, and the comment in `ucl_palette.py` pointing to a project repo. v2: `qc.sif`, a neutral
    description (rewrite agreed), no project-repo references.

**Tests**
15. Python tests cover `gep_lib`; the QC scripts have stub tests only. With 1 and 8, the outlier rule and the flags
    get unit tests on a small synthetic table (the CI env is Python 3.12; see `tests/python`).

Effect: roughly 900 lines fewer in `bin/`, one implementation per rule, and each script ~20 lines of setup shorter.
Items 1–3 and 8 go into build step 1–3; the rest into build step 7 (elegance pass), unless they block a stage.

---

## 12. Running on Myriad, a workstation or another cluster

What `conf/ucl_myriad.config` holds today, sorted by who it applies to:

| Setting | Myriad only | Any Slurm/HPC | Move to |
|---|---|---|---|
| executor slurm, queueSize 800, submitRateLimit, poll intervals | | ✓ | a generic `slurm` profile |
| every job ≥ 2 cores (Myriad QOS refuses 1-core jobs) | ✓ | | stays in `ucl_myriad` |
| default walltime 24 h (Myriad has none); 48 h limit on 2+ cores | ✓ | | stays |
| GPU: `queue 'gpu'`, `--gres=gpu:1,tmpfs:20G` (CellBender needs tmpfs) | ✓ (names) | idea applies | stays; docs say what to set elsewhere |
| container_dir `~/Scratch/containers`, apptainer cache in Scratch, `--no-mount /scratch` | ✓ | | stays |
| memory/time per process (QC 24 GB, TopOMetry 64 GB / 12 h, scDblFinder 150 → 400 GB, vaeda 40 GB) | | ✓ (sizes come from the data, not the cluster) | `conf/base.config` labels |
| retry on exit 130–145 / 104 (killed for memory or time), once | | ✓ | `conf/base.config` |

v2 profiles:
- `ucl_myriad`: only the Myriad lines above; includes `slurm`.
- `slurm`: generic Slurm settings; with nf-core's institutional configs, `-profile <cluster>` works on any of the
  ~100 clusters listed there (nf-core/configs; loaded with `custom_config_base`, as nf-core pipelines do).
- `local` (new): workstation. `executor.cpus` / `executor.memory` cap the machine; GPU tasks `maxForks = 1`
  (one GPU); apptainer or docker. Today a workstation run uses the default local executor with base.config, which
  works but lets TopOMetry and scDblFinder start together and run out of memory.
- `test`: the CI data.
- Resource sizes: base.config labels `process_small / medium / high / gpu` with the sizes measured on real runs; a cluster or
  workstation profile only scales them down (`resourceLimits`, Nextflow ≥ 24.04), so the same sizes work everywhere.
- Docs page "Running on another cluster": executor, GPU queue and options, container engine and bind paths,
  scratch, and the resource limits. No account settings in the repo (they stay in `~/.nextflow/config`).

## 13. Logs in v2

Each script logs through `gep_lib.log` in the lab format; Nextflow keeps each task's log (`.command.log`), and the
stage copies them to `<outdir>/pipeline_info/logs/<stage>.log`. The report's Provenance tab links to them.
Example (outliers stage):

```
2026-12-11 09:14:02 INFO outliers: read qc/atlas.h5ad: 50,000 nuclei x 30,000 genes (qc stage, v2.0.0, 3f2a1bc)
2026-12-11 09:14:02 INFO outliers: settings: clusters qc_cluster, nmads 4 (log1p), reads_max 75000, mito_max 1, rrna_max 3, seed 444
2026-12-11 09:14:05 INFO outliers: doublets: 4,000 (scDblFinder_calls)
2026-12-11 09:14:09 INFO outliers: reads_low 1,000 · reads_high 500 · reads_cap 800 · genes_low 400 · genes_high 200 · mito 5,000 · rrna 300 (nuclei can fail several)
2026-12-11 09:14:09 WARNING outliers: QC cluster 30 has 25 singlets; its MADs rest on fewer than 50 nuclei
2026-12-11 09:14:12 INFO outliers: kept 38,000 of 50,000 (76.0%); ambient flag: 1 cluster, 400 kept nuclei
2026-12-11 09:14:40 INFO outliers: wrote outliers/atlas.h5ad (2.1 GB, sha256 1a2b3c…) and outliers/thresholds.csv
```
(Numbers illustrative.) Rules for the text: one line per step, numbers with thousands separators, a WARNING for
anything a person should look at, no progress bars or tool chatter at INFO (tools' own output goes to DEBUG).

## 14. Names for graphs, bases, projections and per-subset columns

**One rule: `<thing>_<scope>[_<detail>]`.** The scope is always the second part, so a name reads the same way
everywhere:
- `<scope>` = `qc` for objects of the QC stage, or the **subset name** for a subset run;
- the whole-data analysis (clusters, programmes, communication on all nuclei) has **no scope part**. So `mature`
  (or any subset name) appears only in names that belong to that subset, never in whole-data names.

| Thing | Whole data | QC stage | Subset `mature` |
|---|---|---|---|
| basis (graph space) | `obsm['X_basis']` | `obsm['X_basis_qc']` | `obsm['X_basis_mature']` |
| map for reports | `obsm['X_projection']` | `obsm['X_projection_qc']` | `obsm['X_projection_mature']` |
| other projections | `obsm['X_PaCMAP']` | `obsm['X_PaCMAP_qc']` | `obsm['X_PaCMAP_mature']` |
| graph | `obsp['connectivities']`, `obsp['distances']` | `obsp['connectivities_qc']` | `obsp['connectivities_mature']` |
| neighbour record (scanpy) | `uns['neighbors']` | `uns['neighbors_qc']` | `uns['neighbors_mature']` |
| clusters | `cluster`, `cluster_support` | `cluster_qc` (+ `cluster_qc_res0.2` … in a file) | `cluster_mature`, `cluster_support_mature` |
| GEP usage | `GEP_12` | – | `GEP_mature_12` |
| GEP gene-set scores | `GEP_12_marker`, `GEP_12_cluster_7_programme` | – | `GEP_mature_12_marker`, `GEP_mature_12_cluster_7_programme` |
| stage record | `uns['clusters']` | `uns['qc']` | `uns['clusters']['mature']` |

- For GEPs the "thing" is `GEP`, so the scope comes straight after it (`GEP_mature_12`), then the detail. That is
  the same rule as `X_basis_mature`, not an exception.
- Scanpy names graphs `<key>_connectivities` by default; v2 writes `connectivities_<scope>` and points
  `uns['neighbors_<scope>']['connectivities_key']` at it, so `sc.tl.leiden(neighbors_key='neighbors_mature')` still
  works.
- `uns['<stage>']['embedding']` records which TopOMetry basis and projection each key holds, the comparison scores,
  k and seed, so `X_basis` never hides which method it is.
- Subset embeddings live in the subset's own AnnData (`<outdir>/clusters_mature/`). When `join_stage` copies them
  onto the whole data, nuclei outside the subset get NaN rows (obsm must cover every nucleus); graphs are not
  copied.
- Reports and plots take `projection: mature` (or nothing for the whole data) and look the key up.

## 15. Other species (chicken next)

What ties v1.2.0 to mouse, and the v2 fix:

| Mouse-specific today | Where | v2 |
|---|---|---|
| mito genes = names starting `mt-` | `outlier_filter.py:193`, `qc_plots.py:18`, `check_input.py:136` | `genes.mito`: prefix, chromosome (`MT`) or a gene list; chicken annotations may not use an `mt-` prefix (to check in our GTF), so chromosome `MT` from a GTF is the robust default |
| "ribo" = names starting `Rrp` or `Rp` | `outlier_filter.py:194` | `genes.ribo`. Note `Rrp*` are rRNA-processing genes, not ribosomal proteins: a v1.2.0 slip (only plotted, no rule) |
| rRNA = a hand list of mouse gene names | outside the pipeline (rRNA rule ≤ 3%) | `genes.rrna`: biotype `rRNA` / `Mt_rRNA` from a GTF, plus an optional extra list in run settings |
| "hemo" = names starting `Hb` | `outlier_filter.py:195` | `genes.hemo` or drop |
| GO gene sets: Bader lab mouse GMT | `fetch_resources.py:22` | Bader lab has human, mouse, rat only. Other species: build a GMT from the GO annotation file (EBI GOA has chicken) in `fetch_resources.py --species` |
| PROGENy, CollecTRI: mouse | `fetch_resources.py` | human networks translated by orthologs (decoupler's `translate_net`, HCOP; HCOP covers chicken, to confirm with a test) |
| LIANA resource: mouse CellChatDB + connectomeDB | project repo | human resource translated by orthologs (`li.rs.translate_resource`) |
| Gene name case: mouse Title case | many `str.startswith` checks | chicken symbols are upper case; v2 compares case-insensitively and reports matches per list |
| Unnamed genes | – | chicken has many genes with only an Ensembl ID; GMT and LR matching use symbols, so the docs and report say how many genes had no symbol |

Proposal:
- A `species` setting naming a file `assets/species/<name>.yaml`: mito / rRNA / ribo rules, gene-name case, and the
  resource files. `mouse` and `human` ship with the pipeline; `chicken` follows in a later PR.
- `genes.gtf` (optional): annotates `var` with chromosome and biotype, which makes mito and rRNA exact for any
  species.
- The contract reader reports per gene set how many genes matched (e.g. "mito: 13 genes on MT"), and stops if a
  rule's set is empty.
- Tissue-specific lists stay out (as now).
- Test: a small public chicken dataset in CI alongside the mouse one (source and licence in the test README).
