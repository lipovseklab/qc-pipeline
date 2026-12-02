# Conventions of the GEP analysis

The rules the `analysis` step (`bin/gep_analysis.py`, functions in `bin/gep_lib`) follows when it summarises cNMF
gene expression programs (GEPs), written so they can be quoted in a methods section. Defaults are given as the
setting name in `run.yaml` (see [cnmf.md](cnmf.md)) and the command line option of `gep_analysis.py`.

## Expression values

Gene panels, gene heatmaps, the membership rule and the differential expression use log-normalised expression of all
genes detected in at least three cells: raw counts scaled to 10,000 counts per cell (`normalize_total`) and
log-transformed (`log1p`), without scaling to unit variance (Wolf et al. 2018).

## Choosing k and GEPs

cNMF (Kotliar et al. 2019) factorises the data many times for each number of components k and combines the replicate
runs into consensus GEPs. k is chosen in steps:

1. **Range of k.** k is taken from the number of programmes expected: at least the number of cell types or stable
   clusters in the data, and higher to leave room for activity programmes shared between cell types. A wide range is
   tested in coarse steps (e.g. 10), and refined around promising values.
2. **Density threshold per k.** Before the consensus, replicate components far from their neighbours (outliers) are
   removed with a local density threshold. The threshold is chosen for each k from that k's histogram of local
   densities, at the gap between the main peak and the outliers, rather than one value for all k.
3. **Stability and error.** cNMF's k selection plot (stability, as the silhouette of the clustered replicate components,
   against reconstruction error) shortlists values of k where stability is high before the error stops improving.
4. **Reproducibility of each GEP.** For each consensus GEP, the share of replicate runs that contain a component with
   cosine similarity of at least 0.9 to it measures how reproducible that GEP is. GEPs are also matched across
   neighbouring values of k (a GEP tree), which shows where a GEP splits into two at higher k or merges at lower k.
5. **Interpretation.** Among the stable, reproducible solutions, k is decided by what the GEPs describe: whether they
   separate known cell types and activities, or split one programme into fragments without a distinct gene content.

**Differences in usage between groups** (e.g. ages within a cell type) are judged against their reproducibility with a
split-half test within cell types: the cells of each group are split at random into two halves, the group mean usages
are computed in each half, and the two sets of means are correlated, repeated over many random splits. Where technical
replicates exist (e.g. the same sample processed twice), the same comparison between technical replicates gives a
second, technical estimate.

The pipeline makes the k selection plot for each subset and runs the consensus for the chosen k and threshold
(`selected_k`, `threshold`; see [cnmf.md](cnmf.md)); the reproducibility, GEP tree and split-half checks are not part of
it.

## GEP usage is summarised as mean usage

cNMF gives each cell a usage of each GEP; usages are scaled to add up to 1 in every cell, so a cell's usages say how
its expression is split between the GEPs. A group of cells (a cluster, an age, a cluster x age group) is summarised by
the **mean usage** of each GEP over its cells, on the same 0–1 scale. All usage heatmaps share a fixed colour scale
from 0 to 1, so heatmaps of different subsets and runs can be compared directly.

No usage cut-off is applied, and **no GEP is left out**: a GEP used by few cells simply has low mean usage. Counting
the cells above a cut-off depends on the cut-off chosen and hides how strongly a GEP is used; filtering GEPs by such a
count would remove programs used by small or rare populations. `csvs/gep_use.csv` describes each GEP (mean usage over
all cells, highest mean usage in any cluster and that cluster) but is not used to filter.

The three usage heatmaps are: by cluster; by age (within each cell type); and cluster x age, a single heatmap with one
row per cluster x age group that has cells, rows grouped into one block per cluster, ages in chronological order within
each block and marked by an age colour strip. Clusters are grouped by cell type (`celltype_group`) and ordered within
it by hierarchical clustering (average linkage) of their mean usage. GEPs (columns) are ordered so that each sits next
to the rows that use it most (each GEP is placed by the row in which it peaks), and this order is shared by all three
heatmaps and the gene heatmap.

## Minimum group size

A group of fewer than **20 cells** (`min_cells`, `--min_cells`) is not summarised anywhere: such a group is grey in
the heatmaps, left out of the SuperPlots (replicate x batch markers) and of the membership rule, and clusters below it
are left out of the differential expression. Means from a handful of cells are dominated by sampling noise.

## Genes of a GEP: the membership rule

cNMF's gene score (`gene_spectra_score`) ranks genes by how specific they are to a GEP; it does not show whether a
gene's expression follows the GEP across the data. Each GEP's genes are therefore chosen in two steps:

1. Its **top 200 genes** by cNMF gene score (`membership_genes`, `--membership_genes`).
2. Groups of cells are formed: cluster x age groups with at least `min_cells` cells (clusters alone if there is no age
   column). For each group, the mean log-normalised expression of each gene and the mean usage of the GEP are
   computed. A gene is **kept** if, across groups, a linear regression of its mean expression on the GEP's mean usage
   has **R² > 0.5 with a positive slope** (`membership_r2`) and the **Spearman correlation is > 0.5**
   (`membership_rho`). This follows Tsukahara et al. (2021) and Brann et al. (2026). With fewer than **5 groups** the
   correlations mean little, so no gene is kept by the rule (R² and the correlation are still reported) and every
   GEP falls back as below; the log and the report say so.

The kept genes, in order of their cNMF score, are the genes shown for the GEP: the first three in the gene panels,
SuperPlots and gene heatmap, all of them in the report. A GEP with no kept gene falls back to its top genes by score,
and the report says so. `csvs/gep_genes.csv` (and `excel/gep_genes.xlsx`, one sheet per GEP) lists every tested gene:
GEP, gene, rank, score, R², Spearman correlation, slope sign and whether it was kept. `top<n>_genes.csv` lists the top
genes by score alone (`n_top_genes`); `top_genes_filtered.csv` (and `.xlsx`) lists the kept genes of each GEP in score
order, in the same layout (one column per GEP), so the two can be compared directly. A GEP with no kept gene has an
empty column there.

## Enrichment

Each GEP's gene scores are compared with three collections of gene sets using decoupler's univariate linear model
(ULM; Badia-i-Mompel et al. 2022), which regresses the gene scores on each set's (weighted) membership and reports the
t-value of the slope as the score:

1. **PROGENy** pathway footprints (Schubert et al. 2018): 14 signalling pathways, the 500 most responsive genes of each
   with their weights, as recommended for single-cell data (Holland et al. 2020); human footprints translated to mouse
   orthologues by decoupler. Shown first.
2. **GO biological process** gene sets (Bader lab GMT, without electronically inferred annotations), keeping sets of
   more than 15 and fewer than 500 genes.
3. **CollecTRI** transcription factor regulons (Müller-Dott et al. 2023), with signed weights.

A positive score means the set's genes have high scores in the GEP (enriched); a negative score means low scores.
p-values are adjusted for the number of gene sets tested with the Benjamini-Hochberg procedure, within each GEP and
database; a set is **significant** if its adjusted p-value is below 0.05 (`--pval`). **Plots show enriched sets
only**: significant and with a positive score, the 10 highest (`--top_terms`). **The CSV tables keep every set in both
directions** (`csvs/gsea_<database>.csv`), with the p-value, the adjusted p-value and a `significant` column; the Excel
workbooks (`excel/gsea_<database>.xlsx`, one sheet per GEP) hold the significant sets, in both directions. In the
report, each GEP is one comparison: a table of the gene sets ranked by score (every PROGENy pathway; for GO and
CollecTRI the significant sets, at most the 50 strongest by absolute score, with the full table in the CSV).

## Colours

- Expression, usage and percentages use one light-to-dark UCL purple ramp (white or light grey for zero, dark purple
  for high), in every figure and in the report.
- **Gene colour scale on projections.** For each gene, the colour scale ends at the 99th percentile of its expression
  over all cells. For a gene detected in fewer than 1% of the cells that percentile is 0, which would draw the gene as
  unexpressed; the scale then ends at the 99th percentile among the cells that express it. A gene detected in no cell
  gets no limit. Cells above the limit get the top colour, and the colour bar marks the limit with "≥". Cells are drawn
  in order of their value, highest on top.
- **Ages** get colours from seaborn's `husl` palette spread over **all** age categories of the data, in chronological
  order, so an age has the same colour in every subset and figure. Colours already stored in the AnnData
  (`uns['<column>_colors']`) are kept.

## Marker dot plot

Marker genes come from a Wilcoxon rank-sum test (tie-corrected) of each cluster against all other cells. The dot plot
lists **each gene once**, under the cluster where it ranks highest, so a gene shared by clusters does not appear twice.
Dot size is the percentage of cells in which the gene is detected; colour is the mean log-normalised expression,
scaled per gene. These cell-level tests rank markers; they are not tests between biological replicates.

## SuperPlots

GEP usage by age is shown as SuperPlots (Lord et al. 2020): all cells in the background (violin outlines), one marker
per biological replicate (the mean usage of its cells), and a bar at the mean over replicates with the standard
deviation for three or more replicates. The **biological replicate** (`replicate`: animal, pool, donor, culture) and
the **processing batch** (`batch`: plate, run, library) are columns named by the user; neither is assumed. A replicate
measured in several batches gets one marker per batch, and its value is the unweighted mean of those, so a batch with
more cells does not count for more. Without a replicate column no n, mean or SD is given. No statistical tests are
drawn.

## References

- Badia-i-Mompel, P. et al. decoupleR: ensemble of computational methods to infer biological activities from omics
  data. Bioinformatics Advances 2, vbac016 (2022).
- Brann, D. H., Tsukahara, T., Tau, C. et al. & Datta, S. R. A spatial code governs olfactory receptor choice and
  aligns sensory maps in the nose and brain. Cell 189, 3358–3379 (2026). doi:10.1016/j.cell.2026.03.051.
- Holland, C. H. et al. Robustness and applicability of transcription factor and pathway analysis tools on single-cell
  RNA-seq data. Genome Biology 21, 36 (2020).
- Kotliar, D. et al. Identifying gene expression programs of cell-type identity and cellular activity with single-cell
  RNA-Seq. eLife 8, e43803 (2019).
- Lord, S. J. et al. SuperPlots: communicating reproducibility and variability in cell biology. J Cell Biol 219,
  e202001064 (2020).
- Müller-Dott, S. et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate
  estimation of transcription factor activities. Nucleic Acids Research 51, 10934–10949 (2023).
- Schubert, M. et al. Perturbation-response genes reveal signaling footprints in cancer gene expression. Nature
  Communications 9, 20 (2018).
- Tsukahara, T. et al. A transcriptional rheostat couples past activity to future sensory responses. Cell 184,
  6326–6343 (2021). https://doi.org/10.1016/j.cell.2021.11.022
- Wolf, F. A., Angerer, P. & Theis, F. J. SCANPY: large-scale single-cell gene expression data analysis. Genome
  Biology 19, 15 (2018).

## Reference data and licences

The gene set files are downloaded by `bin/fetch_resources.py` and are not part of this repository.

| file | source | licence |
|---|---|---|
| `progeny_mouse_top500.parquet` | PROGENy, via OmniPath and decoupler (`dc.op.progeny(organism='mouse', top=500)`) | Apache 2.0 (as listed by OmniPath) |
| `MOUSE_GO_bp_no_GO_iea_symbol.gmt` | Bader lab gene sets from the Gene Ontology | CC BY 4.0 (Gene Ontology) |
| `collectri_mouse.parquet` | CollecTRI, via OmniPath and decoupler (`dc.op.collectri(organism='mouse')`) | composite: each source database keeps its own licence (as listed by OmniPath) |
