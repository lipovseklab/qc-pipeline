# Settings

<!-- Built from assets/settings.yaml by bin/helpers/build_schema.py. Edit that file, not this one. -->

<div class="cols-settings" markdown>

This page gives the default of every setting, by stage. The pipeline uses these defaults unless you change them in
your params file.

Only `input` is required. Every other setting is optional.

## Run-level settings

Write these in your params file. The samplesheet (`input`) names the dataset's AnnData and its columns.

| Setting | Default | Description |
|---|---|---|
| `input` | – | Samplesheet (CSV). It gives the dataset's AnnData and the names of its batch, sample, and optional replicate and gene_symbols columns (assets/schema_input.json). One row per run. |
| `adata` | – | An AnnData to start from instead of the samplesheet's, for example from a previous scstages run. The samplesheet still gives the batch, sample, and other column names.<br><br>Only for a run that starts after its first stage (set `start`). The stage checks it against the start stage's contract. |
| `outdir` | `results` | Folder for all results. |
| `overwrite` | `false` | `false`: a run stops at launch if outdir holds an earlier run (pipeline_info/provenance.json), unless you start it with `-resume`.<br><br>`true`: the run writes over an earlier run in outdir. Only new files with the same name as old files are overwritten. This can leave a mixture of files from the two runs. |
| `start` | – | The first stage to run. Default: cellbender when `cellbender` is set, else qc.<br><br>One of `cellbender`, `qc`, `doublets`, `outliers`, `clusters`, `programmes`, or `communication`.<br><br>A later stage reads an AnnData written by an earlier run, or made elsewhere. The stage checks it against its contract. |
| `stop` | – | The last stage to run. Default: programmes, or communication when `labels` is given.<br><br>One of `cellbender`, `outliers`, `clusters`, `programmes`, or `communication`.<br><br>Not qc or doublets, because the doublets and outliers stages always follow qc. |
| `labels` | – | Cell-type labels for the communication stage. Give the name of an obs column that holds them, or a CSV.<br><br>The CSV has the columns barcode,label or cluster,label. Here, cluster means the whole-data clusters.<br><br>Nuclei without a label are left out. For labels in a subset, see `subsets`. |
| `subsets` | – | Subsets to run clusters, programmes, and communication on, in addition to the whole dataset.<br><br>A list of {name, column, values} or {name, where}. The name (letters, digits, and _) goes into column names, for example `cluster_<name>`.<br><br>Each entry can have its own labels: an obs column, or a CSV in which cluster means the subset's clusters. Without them, the subset uses the obs column `<labels>_<subset>` if present, else `labels`.<br><br>Each entry can have its own compare_within: an obs column, or null for none. Default: `communication_compare_within`. |
| `species` | `mouse` | Species file (`assets/species/<name>.yaml`). It gives the gene sets for QC metrics and the reference resources. |
| `genes_gtf` | – | GTF file. It adds chromosome and biotype to the genes, so mitochondrial and rRNA genes are also found by annotation. A gene counts if its annotation or its name matches. |
| `seed` | `444` | One seed for every random step, recorded at each stage. (≥ 0) |
| `container_dir` | – | Folder that holds the Apptainer images. |
| `resources_dir` | – | Folder with the reference files named in the species file (GO gene sets, PROGENy, CollecTRI, and the ligand-receptor resource). Default: the pipeline's assets/resources.<br><br>The setup script writes the files (bin/helpers/fetch_resources.py and bin/helpers/build_liana_resource.py).<br><br>Set it when the pipeline runs from GitHub (`nextflow run lipovseklab/scstages`), because that copy has no reference files. |
| `allow_dirty` | `false` | Run even if the pipeline code has uncommitted changes. For test runs only. |

## CellBender

Cell calling and the ambient estimate per batch. Skip this stage if the input holds only called cells.

| Setting | Default | Description |
|---|---|---|
| `cellbender` | – | Default: the stage does not run.<br><br>`auto`: run CellBender with its own estimates of expected cells and droplets.<br><br>A CSV path: overrides per batch (batch, expected_cells, total_droplets_included). |
| `cellbender_h5` | – | Folder of CellBender outputs from a run done elsewhere. The stage reads only the cell calls and the estimates.<br><br>Files: `cellbender_<batch>.h5`, and optionally `cellbender_<batch>_metrics.csv` and `cellbender_<batch>.log` (CellBender's log, which gives its version). The h5 contents the stage reads are listed in [Columns](columns.md#cellbender-files-made-elsewhere). |
| `cellbender_version` | – | With `cellbender_h5`: the CellBender version that made the files, for the reports. Default: read from the `cellbender_<batch>.log` files in the folder. Without them, the reports say 'not in input'. |
| `cellbender_learning_rate` | `5e-05` | CellBender learning rate. (> 0) |
| `cellbender_fpr` | `0.01` | CellBender target false positive rate. (0–1) |
| `cellbender_epochs` | `150` | CellBender training epochs. (≥ 1) |
| `cellbender_min_probability` | `0.5` | Barcodes with a CellBender cell probability above this are kept as nuclei. (0–1) |

## QC

QC metrics, minimal filter, TopOMetry, and QC clusters.

| Setting | Default | Description |
|---|---|---|
| `qc_min_genes` | `200` | Nuclei with fewer genes than this are removed before QC. (≥ 0) |
| `qc_min_cells_per_gene` | `3` | Genes detected in fewer nuclei than this are removed. (≥ 0) |
| `qc_n_hvgs` | – | Highly variable genes for TopOMetry. Default: TopOMetry's own. (≥ 100) |
| `qc_basis` | `auto` | Basis whose graph is clustered and whose map the reports use. `auto`: the basis-and-map pair with the best mean geometry-preservation score (PF1, PJS, SP). |
| `qc_resolutions` | `[0.2, 0.4, 0.6, 0.8, 1.0, 1.2]` | Leiden resolutions for the QC cluster series. A list. For one resolution, give a list of one, for example `[0.4]`. It must hold `qc_resolution`. |
| `qc_resolution` | `0.4` | The resolution whose clusters the outlier rule uses. (≥ 0) |
| `qc_leiden` | `igraph` | Leiden implementation. One of `igraph` or `leidenalg`. |
| `qc_n_neighbors` | `30` | Neighbours for TopOMetry's graphs. (≥ 2) |
| `qc_projections` | `["MAP", "PaCMAP"]` | TopOMetry projections to compute. |
| `qc_id_method` | `fsa` | Intrinsic-dimension estimator. It sets how many components the basis keeps. One of `fsa` or `mle`. |
| `qc_id_ks` | `50` | Neighbourhood size for the intrinsic-dimension estimate. (≥ 2) |
| `qc_id_quantile` | `0.99` | Quantile of the local estimates used as the global intrinsic dimension. (0–1) |
| `qc_id_min_components` | `128` | Fewest components the basis keeps. (≥ 2) |
| `qc_id_max_components` | `1024` | Most components the basis keeps. (≥ 2) |
| `qc_pca_comps` | `100` | PCA: components computed. (≥ 2) |
| `qc_pca_npcs` | `40` | PCA: components used for its graph and map. (≥ 2) |
| `qc_n_jobs` | – | Threads for TopOMetry in the qc stage. Default: all the task's cores.<br><br>With more than one thread, the graph, the QC clusters, and the 2-D maps can differ slightly between runs. The maps differ more.<br><br>`1`: the neighbour index is built on one core, so the QC graph is expected to be the same between runs. This is not tested and is much slower.<br><br>The clusters stage always uses all its cores. (≥ 1) |

## Doublets

Doublet calls within each unit, on the qc stage's AnnData.

| Setting | Default | Description |
|---|---|---|
| `doublets_method` | `scdblfinder` | Doublet method. One of `scdblfinder`, `vaeda`, or `both`.<br><br>With `both`, a nucleus is a doublet if either method calls it. |
| `doublets_unit` | – | obs column to call doublets within, if smaller than a batch (for example a barcode well). Default: the batch.<br><br>Units with fewer than 500 nuclei give a warning. |
| `doublets_rate` | – | Expected doublet rate per unit, for scDblFinder only. Default: scDblFinder's own estimate. (0–1) |

## Outliers

Limits per QC cluster, on singlets, plus hard caps and an ambient RNA flag. Every failing rule is recorded.

| Setting | Default | Description |
|---|---|---|
| `outliers_clusters` | – | obs column with the clusters to compute limits within. Default: the QC clusters at `qc_resolution`. |
| `outliers_doublet_column` | – | obs column with the doublet calls. Default: doublet (the doublets stage's call). |
| `outliers_nmads` | `4` | Median absolute deviations from the cluster median for the reads and genes limits. (≥ 0) |
| `outliers_transform` | `log1p` | Scale the reads and genes limits are computed on. `log1p`: log(1 + x).<br><br>`none`: the raw counts. The limits are then the same number of counts above and below the median. Read and gene counts are right-skewed, so the lower limit is often below 0: few nuclei fail for low counts, and more fail for high counts. |
| `outliers_reads_max` | `75000` | Hard cap on reads per nucleus. `0`: no cap. (≥ 0) |
| `outliers_mito_max` | `1` | Hard cap on the mitochondrial share (%). `100`: no filter. (0–100) |
| `outliers_rrna_max` | `3` | Hard cap on the nuclear rRNA share (%). `100`: no filter. `0`: the rule is off (not tested). (0–100) |
| `outliers_ambient_column` | `background_fraction` | obs column with the ambient estimate per nucleus (CellBender). |
| `outliers_ambient_max` | `0.5` | A QC cluster whose median ambient estimate is above this gets the ambient RNA flag. This is a flag only: nothing is removed. (0–1) |
| `outliers_min_nuclei` | `10` | QC clusters with fewer singlets than this get no cluster-wise limits. Their nuclei are 'not tested' for the reads and genes rules. (≥ 1) |
| `outliers_metrics` | `{"reads": "mread_count", "transcripts": "tscp_count", "genes": "gene_count"}` | obs columns that hold the reads, transcripts, and genes per nucleus. The names differ between platforms. |

## Clusters

Gene re-filter, count-split clustering, cluster DGEs, and GO. Runs on the whole dataset and on each subset.

| Setting | Default | Description |
|---|---|---|
| `clusters_min_cells_per_gene` | `3` | Genes detected in fewer kept nuclei than this are removed. (≥ 0) |
| `clusters_basis` | `auto` | Basis whose graph is clustered, for the full counts and every half A. `auto`: the basis-and-map pair with the best mean geometry-preservation score (PF1, PJS, SP) on the full counts.<br><br>One of `auto`, `ms_spectral_scaffold`, `spectral_scaffold`, or `pca`. |
| `clusters_splits` | `10` | Number of count splits. Each split repeats the clustering and the tests on a new random split of the counts. (≥ 2) |
| `clusters_resolutions` | `[0.6, 0.8, 1.0]` | Start resolutions of the half-A clusters, tried in order. The stage uses the first resolution at which at least half the splits merge a pair. If none does, it uses the last. The later resolutions are not tested. At most 4. |
| `clusters_dispersion_resolution` | `0.4` | Leiden resolution of the dispersion groups, on the scope's graph. The count split estimates each gene's dispersion within dispersion group × replicate, so the groups should separate the cell types. (> 0) |
| `clusters_dispersion_groups` | – | obs column to use as the dispersion groups instead of Leiden. It must have no missing values in the scope. |
| `clusters_min_share` | `0.02` | Neighbouring clusters: the share of half-A graph weight to the other cluster. (0–1) |
| `clusters_lfc` | `1` | Merge rule: a gene counts as differentially expressed when it is beyond 2^lfc-fold (edgeR glmTreat) at `clusters_fdr`. (≥ 0) |
| `clusters_fdr` | `0.05` | Merge rule: the FDR below which a gene counts as differentially expressed. A pair with no differentially expressed genes is merged. (0–1) |
| `clusters_min_replicates` | `3` | The fewest shared replicates for the merge rule to test a pair. A pair with fewer is not merged.<br><br>The cluster DGEs still test it, labelled across replicates (cluster and replicate confounded). If the two clusters share no replicate, the DGEs do not test it either. (≥ 1) |
| `clusters_min_jaccard` | `0.6` | A cluster is found in another split if its best Jaccard is at least this. (0–1) |
| `clusters_min_found` | `5` | A cluster is kept if it is found in at least this many splits (at most `clusters_splits`). (≥ 1) |
| `clusters_min_nuclei` | `10` | Pseudobulk samples with fewer nuclei are dropped from the tests. Without a replicate column, clusters with fewer nuclei are dropped.<br><br>A pair that loses a cluster is not tested, so not merged. (≥ 1) |
| `clusters_max_nuclei` | `1000` | Without a replicate column: the number of nuclei per cluster in each nucleus-level edgeR test. A seeded random sample selects them. At least `clusters_min_nuclei`. (≥ 10) |
| `clusters_describe` | – | obs column shown next to the clusters. The report shows its two most common values per cluster. |
| `clusters_dge_chunk_size` | `50` | Contrasts per cluster DGE task. A contrast is one pair of final clusters, or one cluster against the rest. Lower it if these tasks run out of time. The results do not change. (≥ 1) |
| `clusters_save_topographs` | `selected` | Keep the TopOGraph of the selected split only, or of every split. One of `selected` or `all`. |

## Programmes (cNMF)

cNMF over a k grid, the k rule, consensus, and the GEP analysis.

| Setting | Default | Description |
|---|---|---|
| `programmes_k` | – | k values. Default: `programmes_k_steps` values, from the number of clusters rounded up to `programmes_k_step`, in steps of `programmes_k_step`. |
| `programmes_k_step` | `10` | Step size of the k grid. (≥ 1) |
| `programmes_k_steps` | `6` | Number of k values in the default grid. If the k rule does not stop in the grid, the stage says so. Consider adding more steps by increasing this number. (≥ 2) |
| `programmes_n_iters` | `100` | Factorisations per k. (≥ 1) |
| `programmes_stride` | `10` | Factorisations per task. Each task runs one cNMF worker. (≥ 1) |
| `programmes_hvgs` | – | Gene list for cNMF. Default: the clusters stage's HVGs. |
| `programmes_selected_k` | – | Default: the k rule chooses k for each scope.<br><br>To choose k yourself, give it per scope by name: `all` for the whole data, else the subset's name, for example {all: 40, neurons: 20}. A scope not named here uses the k rule. Each k must be in that scope's grid. |
| `programmes_threshold` | – | Default: per k, the first gap above the main peak of the local density histogram.<br><br>A number: one local density threshold for every k, in the k rule and the consensus. (> 0) |
| `programmes_k_rule_reproducibility` | `[0.8, 0.9]` | A GEP is reliable if it is found in at least this share of the runs. The largest value gives k; the others are reported for information. |
| `programmes_k_rule_cosine` | `0.9` | Cosine at which two GEPs count as the same. (0–1) |
| `programmes_group` | – | obs column that splits the heatmap rows into blocks (for example tissue). |
| `programmes_order` | – | obs column with an ordered condition (for example age). The stage then summarises usage by cluster × order, and finds marker genes over cluster × order groups. |
| `programmes_min_cells_group` | `20` | Smallest group of nuclei summarised. (≥ 1) |
| `programmes_membership_genes` | `200` | Top genes per GEP tested with the membership rule. (≥ 1) |
| `programmes_membership_r2` | `0.5` | Membership rule: R² of group-mean expression on group-mean usage. (0–1) |
| `programmes_membership_rho` | `0.5` | Membership rule: Spearman correlation of the same values. (0–1) |
| `programmes_programme_rho` | `0.2` | Programme genes: within-cluster Spearman correlation with usage above this. (0–1) |

## Communication (LIANA+)

Ligand-receptor analysis between labelled groups, one LIANA+ run per replicate. Needs log-normalised counts in X and labels (the `labels` setting).

| Setting | Default | Description |
|---|---|---|
| `communication_resource` | – | Ligand-receptor resource. Default: the species file's, in `resources_dir` (built by the setup script).<br><br>Your own: a CSV with ligand and receptor columns. Complex subunits are joined by _. Other columns are labels shown in the tables and the report. |
| `communication_expr_prop` | `0.05` | Share of a group's nuclei that must express each gene of an interaction. (0–1) |
| `communication_min_nuclei` | `60` | Smallest group in a replicate's run. For a group of 60 nuclei with `communication_expr_prop` 0.05, a gene counts if at least 3 express it. (≥ 1) |
| `communication_n_perms` | `1000` | Permutations for the specificity p-values. (≥ 0) |
| `communication_edges` | `below_tie` | Edge rule.<br><br>`below_tie`: specificity_rank below the value shared by the interactions whose only support is a permutation p-value of 0 (one value per run).<br><br>`rank`: specificity_rank below 0.01. |
| `communication_top_n` | `10` | Interactions per sender-receiver pairing in the report table and dot plots. Ties are kept. (≥ 1) |
| `communication_compare_within` | – | Default: every replicate of the scope is compared with every other.<br><br>An obs column (for example age): replicates are compared only with replicates of the same value. A value with one replicate is labelled 'not replicated'.<br><br>A subset's own compare_within replaces this for that subset. |
| `communication_adjacency` | – | CSV of which groups touch (group_a, group_b, relation: contact, near, distant, or unsure), for caveat labels. Tissue-specific. |

## Reports

Settings shared by every report.

| Setting | Default | Description |
|---|---|---|
| `report_max_cells` | `30000` | Nuclei shown in the report maps. `0`: all. (≥ 0) |
| `report_well` | – | obs column of a well (or another part of a batch, e.g. a barcode well). The QC report shows the doublet rate of each as a plate grid. Report only: doublets are still called within `doublets_unit`. Default: `doublets_unit`. |

</div>
