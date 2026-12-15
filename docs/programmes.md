# Programmes stage

The programmes stage finds gene expression programmes (GEPs) with consensus NMF (cNMF; Kotliar et al. 2019,
eLife 8:e43803, doi:10.7554/eLife.43803). It chooses the number of GEPs (k) by a rule, and it describes each GEP:
which clusters use it, its marker genes, its genes inside each cluster that uses it, and enriched gene sets.

Like the clusters stage, it runs on the whole data and on each subset in `subsets`. Each of these is a **scope**.

## Run it

1. Run the clusters stage first, or start from an AnnData that has its outputs ([see below](#start-at-programmes)).
2. Optional: set `programmes_order` to an obs column with an ordered condition (for example age), and
   `programmes_group` to a column that splits the heatmap rows into blocks (for example tissue).
3. Optional: download the gene sets for the enrichment (`bin/helpers/fetch_resources.py --species <species> --outdir <folder>`)
   and set `resources_dir` to that folder. Without them, the stage skips the enrichment.
4. Run the pipeline with `stop: programmes`, or with a later stop.
5. Open `programmes/reports/programmes_report.html` (or `programmes_<subset>/reports/programmes_report_<subset>.html`).
   The tab **Programmes › Choosing k** shows how the stage chose k.

## How it works

**Prepare (once per scope):**

1. Keep the nuclei of the scope: the nuclei with a label in `cluster[_<subset>]`.
2. Take the cNMF genes: the clusters stage's highly variable genes (`highly_variable[_<subset>]`), or the gene list in
   `programmes_hvgs`.
3. Make the k grid: `programmes_k_steps` values in steps of `programmes_k_step`, from the number of clusters rounded up
   to the step. For example, 23 clusters and the defaults give 30, 40, 50, 60, 70, 80. Set `programmes_k` to use
   your own values.
4. Run `cnmf prepare` on the raw counts. A nucleus with no counts on the cNMF genes gets no usage. The report counts
   these nuclei.

**Factorize:** cNMF factorises the data `programmes_n_iters` times for each k. Each task runs `programmes_stride`
factorisations on one core.

**Choose k (the k rule):**

1. For each k, rebuild the consensus at the density threshold of that k (below). The rule judges the GEPs the stage
   would keep at that k, so a reliable GEP is also clean of outlier components.
2. The **reproducibility** of a GEP is the share of runs with a component at cosine ≥ `programmes_k_rule_cosine` to it.
   A GEP is **reliable** at a cut-off r when its reproducibility is at least r (`programmes_k_rule_reproducibility`).
3. A reliable GEP is **new** at k when no GEP of the previous k of the grid matches it (cosine ≥
   `programmes_k_rule_cosine`).
4. For each r, the rule picks the k before the first step that adds no new reliable GEP.
5. The stage uses the smallest pick. If no step stops the rule, the stage uses the last usable k and says so: add
   steps to the grid (`programmes_k_steps` or `programmes_k`).

A k is usable when at least k replicate components lie below its threshold. Per-k thresholds always keep enough; with
`programmes_threshold` set, a k may not, and it is then listed as skipped and never chosen (a `programmes_selected_k`
that is not usable stops the run). With one usable k (for example one value in `programmes_k`), the stage uses it
without the rule. With none, the stage stops.

`programmes_selected_k` overrides the rule for the scopes it names: `all` for the whole data, else the subset's name,
e.g. `{all: 40, neurons: 20}`. Each k must be in that scope's grid: if it is not, the run stops after that scope's
prepare, before its factorisations (other scopes may have started theirs). A new `selected_k` with `-resume` reuses
the factorisations: only the consensus and later steps run again. A scope it does not name uses the rule. A name that is not a scope stops the run at launch. The rule depends on the
step of the grid: a finer grid stops earlier. Report the step with k.

**Density threshold:** before the consensus, cNMF removes the components that are far from their neighbours. The stage
finds the threshold for each k from the histogram of local densities of that k:

- The cut is at the valley between the main mode and the outlier mode (Otsu 1979, doi:10.1109/TSMC.1979.4310076).
  When several cuts score the same, the cut is in the middle of the first run of tied cuts.
- When the cut would remove half of the components or more, or keep fewer than k, there is no outlier mode. The stage
  then keeps every component (threshold 2.0).

`programmes_threshold` replaces the per-k threshold with one value for every k, in the rule and in the consensus.

**Consensus:** cNMF makes the consensus GEPs of the chosen k at its threshold. The stage also records the
reproducibility of each GEP, and its best match at the k below and above.

**Describe each GEP (finish):**

| what | how |
|---|---|
| usage | cNMF usage, scaled to sum to 1 in each nucleus |
| eta² | the share of the variance of usage between clusters. Reported only, not a filter. |
| active clusters | the clusters before the knee of the cluster mean usages, sorted high to low (Kneedle; Satopää et al. 2011, doi:10.1109/ICDCSW.2011.20) |
| marker genes | of the top `programmes_membership_genes` genes by cNMF score, the genes whose group-mean expression follows group-mean usage across cluster (× order) groups: R² > `programmes_membership_r2` with a positive slope, and Spearman > `programmes_membership_rho`. A group has at least `programmes_min_cells_group` nuclei. With fewer than 5 groups, no gene is kept and the report says so. |
| programme genes | for each active cluster, the same top genes whose expression follows usage across the nuclei of that cluster: Spearman rho > `programmes_programme_rho` |
| enrichment by score | decoupler ULM (Badia-i-Mompel et al. 2022) on the cNMF gene scores, in both directions |
| enrichment within cluster | decoupler ULM on the within-cluster rho of every gene detected in at least 5% of the cluster's nuclei |
| marker score | `scanpy.tl.score_genes` of the marker genes, on every nucleus |
| programme score | `scanpy.tl.score_genes` of a cluster's programme genes, on that cluster's nuclei only (empty elsewhere) |

Marker genes tell the GEPs apart across the data. Programme genes show what a GEP does inside one cluster. A GEP of
one cell type has marker genes. A GEP that several cell types share can have few marker genes but programme genes in
each cluster that uses it.

The enrichment uses three collections, when they are there: PROGENy pathways (Schubert et al. 2018), GO biological
process (Bader lab GMT, without electronic annotations; sets of more than 15 and fewer than 500 genes) and CollecTRI
regulons (Müller-Dott et al. 2023). p-values are adjusted with Benjamini-Hochberg within each GEP (and cluster) and
collection. A set is significant at an adjusted p < 0.05.

The stage keeps every GEP. It does not filter GEPs by usage or by reproducibility: the report shows both.

## Outputs

Each scope writes a folder: `programmes/` for the whole data, `programmes_<subset>/` for a subset. `<record>` is
`programmes` or `programmes_<subset>`.

| file | what |
|---|---|
| `anndatas/adata_<record>.h5ad` | the clusters AnnData of the scope, with the columns below |
| `reports/programmes_report[_<subset>].html` | the report: one self-contained page |
| `tables/<record>.xlsx` | one tab per GEP: its genes with the marker rule, its programme genes per active cluster, its significant gene sets; an info tab |
| `tables/geps.csv.gz` | one row per GEP: eta², active clusters, gene counts, top genes, reproducibility, matches at the neighbouring k |
| `tables/gene_scores.csv.gz` | the top genes of each GEP: rank, cNMF score, TPM, R², Spearman, marker or not |
| `tables/programme_genes.csv.gz` | each GEP × active cluster × gene: within-cluster rho, programme or against |
| `tables/usage_summary.csv.gz` | mean usage of each GEP per cluster (× order × replicate) |
| `tables/enrichment.csv.gz` | every gene set of both enrichments, with adjusted p-values (`padj`, Benjamini-Hochberg by decoupler) and `significant` |
| `tables/k_rule_steps.csv.gz`, `k_rule_geps.csv.gz` | the k rule: each k of the grid (new reliable GEPs per r, threshold) and each of its GEPs |

Every table has a `subset` column first, so the tables of all scopes can be joined.

Columns added to the AnnData (`[_<subset>]` for a subset; `<n>` is the GEP number):

| where | name | what |
|---|---|---|
| obs | `GEP[_<subset>]_<n>` | usage, for maps |
| obsm | `GEP[_<subset>]_usage` | all usages |
| obsm | `GEP[_<subset>]_marker_score` | marker scores, one column per GEP |
| obsm | `GEP[_<subset>]_programme_score` | programme scores; the column names are in `uns['<record>']['programme_score_names']` as `GEP[_<subset>]_<n>_cluster_<c>_programme` |
| varm | `cnmf[_<subset>]_scores`, `cnmf[_<subset>]_tpm` | cNMF gene scores and TPM per GEP |
| var | `cnmf[_<subset>]_used` | the cNMF genes |
| uns | `programmes[_<subset>]` | the record: k, how it was chosen, the threshold, the gene lists, the settings and versions. The programme gene lists are keyed by the cluster as written in the score names (`<c>`: each run of characters other than letters and digits becomes one `_`, with no `_` at either end) |

## Start at programmes

With `--start programmes`, the input AnnData must have:

- raw counts in `layers['counts']` (or `.raw`), for cNMF;
- log-normalised counts in X (normalise_total, then natural log1p), for the marker and programme genes and the scores.

And for each scope (the whole data and each subset):

- `cluster[_<subset>]`: the nuclei with a label are the nuclei of that scope;
- the basis and 2-D map of the clusters stage (`X_basis[_<subset>]`, `X_projection[_<subset>]`);
- `highly_variable[_<subset>]` in var, unless `programmes_hvgs` gives a gene list.

One AnnData holds every scope. The contract check names anything that is missing before a task runs. A re-run of the
stage on an AnnData that has programmes columns for a scope replaces that scope's columns only.

The report names the clusters as the clusters stage did (`clusters_describe`, from its record in `uns`). An
AnnData without that record gives the cluster labels only.

## Settings

See the Programmes section of the [Settings page](reference/settings.md).

## Resources

`conf/base.config` sets the cores, memory and time:

| job | size |
|---|---|
| `programmes_prepare`, `programmes_consensus`, `programmes_finish` | `process_medium` |
| `programmes_factorize` | 1 core, 8 GB, 24 h: lower `programmes_stride` if tasks run out of time |
| `programmes_report` | `process_low` |

A job that stops for memory or time runs once more, with twice the memory and time.

## Reference data and licences

`bin/helpers/fetch_resources.py --species <species>` downloads the gene set files into one folder (`--outdir`; the pipeline
reads `resources_dir`, by default its own `assets/resources`). They are not part of this repository. The species file
(`assets/species/<species>.yaml`, `resources:`) names each file and the GO URL, so the script and the pipeline agree.
Mouse and human are supported (decoupler gives human natively and translates it to mouse).

| file (mouse; human alike) | source | licence |
|---|---|---|
| `progeny_mouse_top500.parquet` | PROGENy, through OmniPath and decoupler (`dc.op.progeny(organism=<species>, top=500)`) | Apache 2.0 (as OmniPath lists it) |
| `MOUSE_GO_bp_no_GO_iea_symbol.gmt` (human: `Human_GO_bp_no_GO_iea_symbol.gmt`) | Bader lab gene sets from the Gene Ontology | CC BY 4.0 (Gene Ontology) |
| `collectri_mouse.parquet` | CollecTRI, through OmniPath and decoupler (`dc.op.collectri(organism=<species>)`) | composite: each source database keeps its own licence (as OmniPath lists them) |

**CollecTRI and commercial use.** The CollecTRI file that decoupler downloads (Zenodo record 8192729) is CC BY 4.0,
but its source databases keep their own licences. OmniPath marks one of them, GEREDB, as AFL 3.0 for academic use.
About a fifth of the mouse network's rows cite GEREDB (8,024 of 43,226 in the file of December 2026). decoupler
2.3.1 does not filter by licence (`dc.op.collectri` ignores its `license` argument). For commercial use, check
GEREDB's terms, or remove the rows whose sources are GEREDB only.

## Technical note: gene names and cNMF 1.7.1 usages

At the end of `consensus`, cNMF 1.7.1 aligns two gene tables by name. If the input stores gene names in the pandas
nullable `string` type, pandas sorts one table, and the usages pair spectra and data on different genes. With plain
gene names the result is correct. Every script of the pipeline writes plain strings (`bin/plain_strings.py`), so the
stage uses the cNMF usages without changes.
