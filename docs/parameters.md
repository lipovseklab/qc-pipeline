# Parameters

<!-- Built from assets/settings.yaml by bin/helpers/build_schema.py. Edit that file, not this one. -->

Every setting, by stage. Write the ones you change in your params file; the rest keep these defaults.

## Run

What to run, on what, and where the results go.

| Parameter | Default | Description |
|---|---|---|
| `input` (required) | – | Samplesheet (CSV): the dataset's AnnData and the names of its batch, sample and optional replicate and gene_symbols columns (assets/schema_input.json). One row per run for now. |
| `adata` | – | An AnnData to start from instead of the samplesheet's, e.g. one a run wrote. The samplesheet still gives the batch, sample and other column names. Only for a run that starts after its first stage (set start); checked against the start stage's contract. |
| `outdir` | `results` | Folder for all results. |
| `overwrite` | `false` | true: write over an earlier run in outdir. false (default): a run stops at launch if outdir holds an earlier run (pipeline_info/provenance.json), unless it is started with -resume. Files the new run does not make stay. |
| `start` | – | First stage to run; default: cellbender when cellbender is set, else qc. A later stage reads an AnnData written by an earlier run (or elsewhere), checked against the stage's contract. Use doublets to call doublets again on a saved qc AnnData (TopOMetry does not run again). (one of `cellbender`, `qc`, `doublets`, `outliers`, `clusters`, `programmes`, `communication`) |
| `stop` | – | Last stage to run. Default: programmes, or communication when labels are given. Not qc or doublets: the doublets and outliers stages always follow qc. (one of `cellbender`, `outliers`, `clusters`, `programmes`, `communication`) |
| `labels` | – | Cell-type labels for communication on the whole data: the name of an obs column that holds them, or a CSV (barcode,label or cluster,label; cluster = the whole-data clusters). A subset uses its own labels when its entry has them, else these (an obs column <name>_<subset> first, when present). Nuclei without a label are left out. |
| `subsets` | – | Subsets to run clusters, programmes and communication on, besides the whole dataset: a list of {name, column, values} or {name, where}, each with optional labels (an obs column or a CSV; cluster = the subset's clusters). The name (letters, digits, _) goes into column names, e.g. `cluster_<name>`. |
| `species` | `mouse` | Species file (`assets/species/<name>.yaml`): the gene sets for QC metrics and the reference resources. |
| `genes_gtf` | – | Optional GTF: adds chromosome and biotype to the genes, so mitochondrial and rRNA genes are also found by annotation (a gene counts if its annotation or its name matches). |
| `seed` | `444` | One seed for every random step; each stage records it. (≥ 0) |
| `container_dir` | – | Folder holding the apptainer images. |
| `resources_dir` | – | Folder with the reference files the species file names (GO gene sets, PROGENy, CollecTRI, the ligand-receptor resource): written by bin/helpers/fetch_resources.py and bin/helpers/build_liana_resource.py. Default: the pipeline's assets/resources. Set it when the pipeline runs from GitHub (nextflow run lipovseklab/scstages), whose copy has no reference files. |
| `allow_dirty` | `false` | Run even if the pipeline code has uncommitted changes (test runs only). |

## CellBender (optional)

Cell calling and the ambient estimate per batch. Leave out if the input is already cell-called.

| Parameter | Default | Description |
|---|---|---|
| `cellbender` | – | auto to run CellBender with its own estimates of expected cells and droplets, or a CSV of overrides per batch (batch, expected_cells, total_droplets_included). |
| `cellbender_h5` | – | Folder of CellBender outputs from a run done elsewhere; the stage reads the cell calls and estimates only. Files: cellbender_<batch>.h5, and optionally cellbender_<batch>_metrics.csv and cellbender_<batch>.log (CellBender's log, which gives its version). |
| `cellbender_version` | – | With cellbender_h5: the CellBender version that made the files, for the reports. Default: read from the cellbender_<batch>.log files in the folder; without them the reports say 'not in input'. |
| `cellbender_learning_rate` | `5e-05` | CellBender learning rate. (> 0) |
| `cellbender_fpr` | `0.01` | CellBender target false positive rate. (≥ 0; < 1) |
| `cellbender_epochs` | `150` | CellBender training epochs. (≥ 1) |
| `cellbender_min_probability` | `0.5` | Barcodes with a CellBender cell probability above this are kept as nuclei. (≥ 0; < 1) |

## QC

QC metrics, minimal filter, TopOMetry and QC clusters.

| Parameter | Default | Description |
|---|---|---|
| `qc_min_genes` | `200` | Nuclei with fewer genes than this are removed before anything else. (≥ 0) |
| `qc_min_cells` | `3` | Genes detected in fewer nuclei than this are removed. (≥ 0) |
| `qc_n_hvgs` | – | Highly variable genes for TopOMetry; default: TopOMetry's own. (≥ 100) |
| `qc_basis` | `auto` | Basis whose graph is clustered and whose map the reports use. auto = the winner of TopOMetry's geometry-preservation comparison. |
| `qc_resolutions` | `[0.2, 0.4, 0.6, 0.8, 1.0, 1.2]` | Leiden resolutions for the QC cluster series. |
| `qc_resolution` | `0.4` | The resolution whose clusters the outlier rule uses. (≥ 0) |
| `qc_leiden` | `igraph` | Leiden implementation. (one of `igraph`, `leidenalg`) |
| `qc_n_neighbors` | `30` | Neighbours for TopOMetry's graphs. (≥ 2) |
| `qc_projections` | `["MAP", "PaCMAP"]` | TopOMetry projections to compute. |
| `qc_id_method` | `fsa` | Intrinsic-dimension estimator; it sets how many components the basis keeps. (one of `fsa`, `mle`) |
| `qc_id_ks` | `50` | Neighbourhood size for the intrinsic-dimension estimate. (≥ 2) |
| `qc_id_quantile` | `0.99` | Quantile of the local estimates used as the global intrinsic dimension. (≥ 0; ≤ 1) |
| `qc_id_min_components` | `128` | Fewest components the basis keeps. (≥ 2) |
| `qc_id_max_components` | `1024` | Most components the basis keeps. (≥ 2) |
| `qc_pca_comps` | `100` | PCA baseline: components computed. (≥ 2) |
| `qc_pca_npcs` | `40` | PCA baseline: components used for its graph and map. (≥ 2) |
| `qc_n_jobs` | – | Threads for TopOMetry in the qc stage; default: all the task's cores. With more than one thread, the graph, the QC clusters and the 2-D maps can differ slightly between runs (the maps more so). 1 builds the neighbour index on one core, so the QC graph is expected to be the same between runs, but this is not tested and is much slower. The clusters stage always uses all its cores. (≥ 1) |

## Doublets

Doublet calls within each unit, on the qc stage's AnnData. A nucleus is a doublet if either method calls it.

| Parameter | Default | Description |
|---|---|---|
| `doublets_method` | `scdblfinder` | Doublet method(s). (one of `scdblfinder`, `vaeda`, `both`) |
| `doublets_unit` | – | obs column to call doublets within, if smaller than a batch (e.g. a barcode well); default: the batch. Units with fewer than 500 nuclei give a warning. |
| `doublets_rate` | – | Expected doublet rate per unit, for scDblFinder only; default: scDblFinder's own estimate. (≥ 0; ≤ 1) |

## Outliers

Per QC cluster, on singlets. Reads first, then genes; hard caps; an ambient label. Every failing rule is recorded.

| Parameter | Default | Description |
|---|---|---|
| `outliers_clusters` | – | obs column with the clusters the limits are computed in; default: the QC clusters at qc_resolution. |
| `outliers_doublet_column` | – | obs column with the doublet calls; default: doublet (the doublets stage's call). |
| `outliers_nmads` | `4` | Median absolute deviations from the cluster median for the reads and genes limits. (≥ 0) |
| `outliers_transform` | `log1p` | Scale the reads and genes limits are computed on. (one of `log1p`, `none`) |
| `outliers_reads_max` | `75000` | Hard cap on reads per nucleus (0 = none). (≥ 0) |
| `outliers_mito_max` | `1` | Hard cap on the mitochondrial share (%). (≥ 0; ≤ 100) |
| `outliers_rrna_max` | `3` | Hard cap on the nuclear rRNA share (%). (≥ 0; ≤ 100) |
| `outliers_ambient_column` | `background_fraction` | obs column with the ambient estimate per nucleus (CellBender). |
| `outliers_ambient_max` | `0.5` | A QC cluster whose median ambient estimate is above this is labelled ambient (label only, nothing is removed). (≥ 0; ≤ 1) |
| `outliers_min_nuclei` | `10` | QC clusters with fewer singlets than this get no limits: their nuclei are 'not tested' for the reads and genes rules. (≥ 1) |
| `outliers_metrics` | `{"reads": "mread_count", "transcripts": "tscp_count", "genes": "gene_count"}` | obs columns holding the reads, transcripts and genes per nucleus (names differ between platforms). |

## Clusters

Gene re-filter, count-split clustering, cluster DGEs and GO. Runs on the whole dataset and on each subset.

| Parameter | Default | Description |
|---|---|---|
| `clusters_min_cells` | `3` | Genes detected in fewer kept nuclei than this are removed. (≥ 0) |
| `clusters_basis` | `auto` | Basis whose graph is clustered, for the full counts and every half A. auto = the winner of TopOMetry's geometry-preservation comparison on the full counts. (one of `auto`, `ms_spectral_scaffold`, `spectral_scaffold`, `pca`) |
| `clusters_splits` | `10` | Count splits. (≥ 2) |
| `clusters_resolutions` | `[0.6, 0.8, 1.0]` | Start resolutions of the half-A clusters, tried in order: the first at which at least half the splits merge a pair (median merged pairs above 0) is used (the last if none is). |
| `clusters_dispersion_resolution` | `0.4` | Leiden resolution of the dispersion groups, on the scope's graph. The count split estimates each gene's overdispersion within dispersion group x replicate, so the groups should separate the cell types. (> 0) |
| `clusters_dispersion_groups` | – | Optional obs column to use as the dispersion groups instead of Leiden (no missing values in the scope). |
| `clusters_min_share` | `0.02` | Neighbouring clusters: share of half-A graph weight to the other. (≥ 0; ≤ 1) |
| `clusters_lfc` | `1` | Merge rule: genes beyond 2^lfc-fold (edgeR glmTreat) ... (≥ 0) |
| `clusters_fdr` | `0.05` | ... at this FDR; a pair with none is merged. (≥ 0; ≤ 1) |
| `clusters_min_replicates` | `3` | A pair in fewer shared replicates is not tested by the merge rule, so not merged. The cluster DGEs still test it, labelled across replicates (cluster and replicate confounded). (≥ 1) |
| `clusters_min_jaccard` | `0.6` | A cluster is found in another split if its best Jaccard is at least this. (≥ 0; ≤ 1) |
| `clusters_min_found` | `6` | A cluster is kept if found in at least this many splits (at most clusters_splits). (≥ 1) |
| `clusters_min_nuclei` | `10` | Pseudobulk samples with fewer nuclei are dropped from the tests (no replicate column: clusters with fewer nuclei). A pair that loses a cluster is not tested, so not merged. (≥ 1) |
| `clusters_max_nuclei` | `1000` | No replicate column: nuclei per cluster (a seeded random sample) in each nucleus-level edgeR test. At least clusters_min_nuclei. (≥ 10) |
| `clusters_describe` | – | Optional obs column shown next to the clusters (its two most common values per cluster). |
| `clusters_save_topographs` | `selected` | Keep the TopOGraph of the selected split only, or of every split (large). (one of `selected`, `all`) |

## Programmes (cNMF)

cNMF over a k grid, the k rule, consensus and the GEP analysis.

| Parameter | Default | Description |
|---|---|---|
| `programmes_k` | – | k values; default: k_steps values from the number of clusters rounded up to k_step, in steps of k_step. |
| `programmes_k_step` | `10` | Step of the k grid. (≥ 1) |
| `programmes_k_steps` | `6` | Number of k values in the default grid. If the k rule does not stop in the grid, the stage says so: add steps. (≥ 2) |
| `programmes_n_iters` | `100` | Factorisations per k. (≥ 1) |
| `programmes_stride` | `10` | Factorisations per task (each task runs one cNMF worker). (≥ 1) |
| `programmes_hvgs` | – | Optional gene list for cNMF; default: the clusters stage's HVGs. |
| `programmes_selected_k` | – | Chosen k per scope, by name: `all` for the whole data, else the subset's name, e.g. {all: 40, neurons: 20}. A scope not named here uses the k rule. Each k must be in that scope's grid. |
| `programmes_threshold` | – | One local density threshold for every k (the k rule and the consensus); default: per k, the valley of the density histogram (Otsu). (> 0) |
| `programmes_k_rule_reproducibility` | `[0.8, 0.9]` | A GEP is reliable if found in at least this share of the runs. |
| `programmes_k_rule_cosine` | `0.9` | Cosine at which two GEPs count as the same. (≥ 0; ≤ 1) |
| `programmes_group` | – | Optional obs column that splits the heatmap rows into blocks (e.g. tissue). |
| `programmes_order` | – | Optional obs column with an ordered condition (e.g. age): usage by cluster × order, and marker genes over cluster × order groups. |
| `programmes_min_cells_group` | `20` | Smallest group of nuclei summarised. (≥ 1) |
| `programmes_membership_genes` | `200` | Top genes per GEP tested with the membership rule. (≥ 1) |
| `programmes_membership_r2` | `0.5` | Membership rule: R² of group-mean expression on group-mean usage. (≥ 0; ≤ 1) |
| `programmes_membership_rho` | `0.5` | Membership rule: Spearman correlation of the same values. (≥ 0; ≤ 1) |
| `programmes_programme_rho` | `0.2` | Programme genes: within-cluster Spearman correlation with usage above this. (≥ 0; ≤ 1) |

## Communication (LIANA+)

Ligand-receptor analysis between labelled groups, one LIANA+ run per replicate. Needs log-normalised counts in X and labels (the labels setting).

| Parameter | Default | Description |
|---|---|---|
| `communication_resource` | – | Ligand-receptor resource: a CSV with ligand and receptor columns (complex subunits joined by _); other columns are labels shown in the tables and the report. Default: the species file's, in resources_dir (built once with bin/helpers/build_liana_resource.py). |
| `communication_expr_prop` | `0.05` | Share of a group's nuclei that must express each gene of an interaction. (≥ 0; ≤ 1) |
| `communication_min_nuclei` | `60` | Smallest group in a replicate's run. 60 with expr_prop 0.05: a gene counts if at least 3 nuclei of the group express it. (≥ 1) |
| `communication_n_perms` | `1000` | Permutations for the specificity p-values. (≥ 0) |
| `communication_edges` | `below_tie` | Edge rule. below_tie: specificity_rank below the value shared by the interactions whose only support is a permutation p-value of 0 (one value per run). rank: specificity_rank below 0.01. (one of `below_tie`, `rank`) |
| `communication_top_n` | `10` | Interactions per sender-receiver pairing in the report table and dot plots (ties kept). (≥ 1) |
| `communication_compare_within` | – | Optional obs column (e.g. age): replicates are compared only with replicates of the same value. A value with one replicate is labelled 'not replicated'. Default: every replicate of the scope. |
| `communication_adjacency` | – | Optional CSV of which groups touch (group_a, group_b, relation: contact, near, distant or unsure), for caveat labels. Tissue-specific. |

## Reports

Settings shared by every report.

| Parameter | Default | Description |
|---|---|---|
| `report_max_cells` | `30000` | Nuclei shown in the report maps (0 = all). (≥ 0) |
