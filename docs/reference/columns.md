# Columns

<!-- Built from assets/columns.yaml by bin/helpers/build_schema.py. Edit that file, not this one. -->

<div class="cols-columns" markdown>

Every column, embedding, and graph that the stages read or write.

- **Your input** lists what you provide. Every later section lists what that stage writes (its outputs).
- A later stage reads the outputs of the stages before it.

- Names follow one rule: `<thing>_<scope>[_<detail>]`.
- `{scope}` stands for `_<subset>` for a subset, and nothing for the whole data. The QC stage's scope is `qc`.
- **If empty** says what a missing value means. A dash: values are never missing.

## Your input

You provide these in the input AnnData.

| Name | Where | Type | Meaning | If empty |
|---|---|---|---|---|
| `batch` | obs | category | Processing batch (for example plate, library, or lane). Doublets are called per batch, or per `doublets_unit` if you set it. Named by the samplesheet's batch column. | – |
| `sample` | obs | category | Sample the nucleus came from. Named by the samplesheet's sample column. | – |
| `replicate` | obs | category | Biological replicate (for example animal, pool, or donor). Optional. Without it, there are no per-replicate tests. Named by the samplesheet's replicate column. | – |
| `counts` | X | integer matrix | Raw counts: finite, non-negative whole numbers. Nuclei are the rows, genes are the columns. | – |
| `mread_count` ¹ | obs | integer | Reads per nucleus. | – |
| `tscp_count` ¹ | obs | integer | Transcripts (UMIs) per nucleus. | – |
| `gene_count` ¹ | obs | integer | Genes detected per nucleus. | – |

1. The default name. Give your own names with the `reads`, `transcripts`, and `genes` keys of `outliers_metrics` ([Settings](settings.md#outliers)).

### CellBender files made elsewhere

With `cellbender_h5`, the stage reads these from each `cellbender_<batch>.h5`. CellBender writes all of them.

| Name | Where in the h5 | Type | Meaning |
|---|---|---|---|
| `barcodes_analyzed` | `metadata/` | strings | The barcodes CellBender analysed. |
| `cell_probability` | `droplet_latents/` | number | The probability that the barcode holds a nucleus (0–1). |
| `background_fraction` | `droplet_latents/` | number | The share of the barcode's counts that is ambient RNA (0–1). |
| `learning_curve_train_epoch`, `learning_curve_train_elbo`, `learning_curve_test_epoch`, `learning_curve_test_elbo` | `metadata/` | number | The training curves, for the QC report. Optional. |

## CellBender

The CellBender stage writes these.

| Name | Where | Type | Meaning | If empty |
|---|---|---|---|---|
| `background_fraction` | obs | number | CellBender's estimate of the share of the nucleus's counts that is ambient RNA (0-1). Only the estimate is used; the counts stay raw. | CellBender was not run on this nucleus's batch. |
| `cell_probability` | obs | number | CellBender's probability that the barcode holds a nucleus (0-1). Nuclei above cellbender_min_probability are kept. | CellBender was not run on this nucleus's batch. |
| `cellbender` | uns | record | The run per batch: barcodes, analysed barcodes and called nuclei, the knee and training curves, CellBender's metrics and version. The QC report's CellBender tab. | – |

## QC

The qc stage writes these.

| Name | Where | Type | Meaning | If empty |
|---|---|---|---|---|
| `pct_mito` | obs | number | Share of the nucleus's counts from mitochondrial genes (%), by the species file's mito set. | – |
| `pct_rrna` | obs | number | Share of the nucleus's counts from nuclear rRNA genes (%), by the species file's rrna set. | – |
| `pct_ribo` | obs | number | Share of the nucleus's counts from ribosomal protein genes (%). Shown, never used to remove nuclei. | – |
| `pct_hemo` | obs | number | Share of the nucleus's counts from haemoglobin genes (%). Shown, never used to remove nuclei. | – |
| `qc_damage_panel` | obsm | table (nuclei x genes) | Share of the nucleus's counts (%) for each gene of the species file's damage panel. Shown on the QC report's Damage panel tab, never used to remove nuclei. Absent when the species file has no panel genes in the data. | – |
| `n_genes` | obs | integer | Genes detected in the nucleus, counted by the minimal filter (Scanpy filter_cells) before genes are removed. | – |
| `n_cells` | var | integer | Nuclei in which the gene is detected, counted by the minimal filter (Scanpy filter_genes) after nuclei are removed. | – |
| `cluster_qc` | obs | category | QC clusters at qc_resolution, on the graph of the QC basis. The outlier limits are computed per QC cluster. | – |
| `cluster_qc_res<r>` | obs | category | QC clusters at each resolution r of qc_resolutions (e.g. cluster_qc_res0.4). cluster_qc is the one at qc_resolution. The QC report's clustree uses them all. | – |
| `id_<method>_k<k>{scope}` | obs | number | Local intrinsic dimension of the nucleus (TopOMetry; method qc_id_method, k nearest neighbours), one column per k. The scope's record names the one the reports show (uns['qc']['local_id'], uns['clusters{scope}']['local_id']). Written by: QC, Clusters. | – |
| `X_basis_qc` | obsm | matrix | The QC basis: the embedding the QC graph is built on, a TopOMetry basis or Scanpy PCA (uns['qc']['basis'] says which). | – |
| `X_projection_qc` | obsm | matrix (2 columns) | The QC map shown in the reports. | – |
| `X_<map>_qc` | obsm | matrix | Every TopOMetry basis and map of the qc stage (e.g. X_msTopoMAP_qc, X_ms_spectral_scaffold_qc, X_pca_qc). X_basis_qc and X_projection_qc are copies of the chosen ones (uns['qc']['basis'], ['projection']). | – |
| `connectivities_qc` | obsp | sparse matrix | The QC graph the QC clusters come from (uns['neighbors_qc'] points at it). | – |
| `highly_variable_qc` | var | bool | Highly variable genes TopOMetry chose in the qc stage. The doublet callers use them. | – |
| `qc` | uns | record | The run: species and gene sets, the damage panel genes and their reasons, the minimal filter, the steps per batch, the TopOMetry choices and scores, the intrinsic dimension, the QC clusters' resolutions and the versions. | – |

## Doublets

The doublets stage writes these.

| Name | Where | Type | Meaning | If empty |
|---|---|---|---|---|
| `doublet` | obs | category (singlet, doublet) | Doublet call used by the outliers stage: the single method's call, or doublet if either method calls it when doublets_method is both. | – |
| `doublet_scdblfinder` | obs | category (singlet, doublet) | scDblFinder's call, within each doublet unit (default: the batch). | scDblFinder was not run (doublets_method is vaeda). |
| `doublet_vaeda` | obs | category (singlet, doublet) | vaeda's call, within each doublet unit (default: the batch). | vaeda was not run (doublets_method is scdblfinder). |
| `doublet_<method>_score` | obs | number | The doublet score of each method that ran (doublet_scdblfinder_score, doublet_vaeda_score), 0–1. Higher = more likely a doublet. The method's call (`doublet_<method>`) comes from it. | As for the method's call. |
| `doublets` | uns | record | The run: the methods, the doublet unit, the expected rate and the versions. | – |

## Outliers

The outliers stage writes these.

| Name | Where | Type | Meaning | If empty |
|---|---|---|---|---|
| `qc_pass` | obs | boolean | True if the nucleus passed every outlier rule. Later stages keep these nuclei; nothing is deleted from the file. | – |
| `qc_first_fail` | obs | category | The first rule the nucleus failed, in rule order (doublet, reads, genes, reads cap, mito, rRNA). | The nucleus passed every rule. |
| `qc_<rule>` | obs | category (pass, fail, not tested) | The result of one rule (qc_doublet, qc_reads, qc_genes, qc_reads_max, qc_mito, qc_rrna). Every failing rule is recorded, not only the first. 'not tested': the rule is off, the run has no reads column (reads and reads cap only), or the nucleus's cluster has fewer than outliers_min_nuclei singlets for a median and MAD. | – |
| `qc_ambient` | obs | boolean | True if the nucleus's QC cluster has a median ambient estimate above outliers_ambient_max (the ambient RNA flag). A flag only: nothing is removed. | The nucleus has no ambient estimate (CellBender gave none for it). Without any estimate (CellBender not run) the column is not written. |
| `outliers` | uns | record | The run: the settings, the limits of each cluster, the clusters with the ambient RNA flag and the nuclei per rule. | – |

## Clusters

The clusters stage writes these.

| Name | Where | Type | Meaning | If empty |
|---|---|---|---|---|
| `counts` | layers | integer matrix | Raw counts, kept next to the normalised X. | – |
| `cluster{scope}` | obs | category | Clusters kept by the count-split rule (found in at least clusters_min_found splits after merging). | The nucleus is not in this run (outside the subset, or not qc_pass). |
| `cluster_support{scope}` | obs | number | Share of the splits in which the nucleus's cluster was found (0-1). | As for the clusters. |
| `dispersion_group{scope}` | obs | category | The groups the count split estimates each gene's overdispersion within (with the replicate): Leiden at clusters_dispersion_resolution on the scope's graph, or the clusters_dispersion_groups column. Not clusters: they are never merged or kept. | As for the clusters. |
| `X_basis{scope}` | obsm | matrix | The basis the graph is built on: the embedding of the best basis-and-map pair (a TopOMetry basis, or Scanpy PCA when the pca and UMAP_on_PCA pair scores best), or the one the basis setting names (uns['clusters{scope}']['basis'] says which). | – |
| `X_projection{scope}` | obsm | matrix (2 columns) | The map shown in the reports. | – |
| `X_<map>{scope}` | obsm | matrix | Every TopOMetry basis and map of the scope (e.g. X_msTopoMAP, X_pca). X_basis{scope} and X_projection{scope} are copies of the chosen ones. | – |
| `highly_variable{scope}` | var | bool | The highly variable genes of the scope (TopOMetry on the scope's counts). The programmes stage factorises these unless programmes_hvgs gives a gene list. | – |
| `connectivities{scope}` | obsp | sparse matrix | The graph the clusters come from (uns['neighbors{scope}'] points at it). | – |
| `cluster{scope}_colors` | uns | list of colours | One colour per cluster, in category order (Scanpy's convention), placed so that clusters that touch on the map differ most. | – |
| `clusters{scope}` | uns | record | The run: the scope and its nuclei and genes, the TopOMetry choices, the dispersion groups, the split rules and their results, the cluster names, the column names, the settings and the versions. | – |

## Programmes

The programmes stage writes these.

| Name | Where | Type | Meaning | If empty |
|---|---|---|---|---|
| `GEP{scope}_<n>` | obs | number | Usage of gene expression programme n (cNMF): the share of the nucleus's expression from this programme. Usages of one nucleus sum to 1. | The nucleus has no counts on the cNMF genes. |
| `GEP{scope}_usage` | obsm | matrix (nuclei x GEPs) | The usages of every GEP (the same values as the `GEP{scope}_<n>` columns). | – |
| `GEP{scope}_marker_score` | obsm | matrix (nuclei x GEPs) | Score of each GEP's marker genes in the nucleus, by Scanpy `score_genes` on X. The marker genes are the genes that pass the membership rule (they follow the GEP's usage across clusters). One column per GEP. Every nucleus is scored; the score is NaN for a GEP with no marker genes. | – |
| `GEP{scope}_programme_score` | obsm | matrix (nuclei x programme scores) | Score of a GEP's programme genes in one active cluster, by Scanpy `score_genes` on X. The programme genes are the genes whose expression follows the GEP's usage inside the cluster. One column per GEP and active cluster, named `GEP{scope}_<n>_cluster_<c>_programme` in `uns['programmes{scope}']['programme_score_names']`. Only the nuclei of that cluster are scored. | The nucleus is not in that cluster. |
| `cnmf{scope}_scores` | varm | matrix (genes x GEPs) | cNMF gene scores (z-scored spectra): how specific each gene is to each GEP. | – |
| `cnmf{scope}_tpm` | varm | matrix (genes x GEPs) | cNMF spectra in transcripts per million: each GEP's expression profile. | – |
| `cnmf{scope}_used` | var | boolean | True for the genes cNMF factorised (the cNMF genes). | – |
| `programmes{scope}` | uns | record | The run: k, how it was chosen, the density threshold, the grid, the gene lists of each GEP, the column names and the settings. | – |

## Communication

The clusters stage writes `log_normalised`. The communication stage writes the rest.

| Name | Where | Type | Meaning | If empty |
|---|---|---|---|---|
| `log_normalised` | X | number matrix | The clusters stage writes it to X: each nucleus's counts are scaled to a total of 10,000, then log1p (natural log of 1 + x). The raw counts stay in `layers['counts']`. Communication (LIANA+) needs this in X. If you start at communication with your own AnnData, put log-normalised counts in X. | – |
| `labels` | obs | category | Cell-type labels for communication, one column per scope. Named by the labels setting (whole data) or a subset's own labels. A subset without its own labels uses the column `<labels>_<subset>` when it exists, else the column `<labels>`. Here `<labels>` is the name given in the `labels` setting. | The nucleus has no label: it is left out of communication. |
| `label{scope}` | obs | category | The labels read from a labels CSV (barcode,label or cluster,label), written to the scope's communication AnnData. | The CSV gives the nucleus (or its cluster) no label. |
| `communication{scope}` | uns | record | The run: the labels column and its source, the replicates and their edge cut-offs, the resource and the databases it names, the number of interactions and edges, the tables written, the settings and the versions. | – |

</div>
