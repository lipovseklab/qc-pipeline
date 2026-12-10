# Conventions of the GEP analysis

This page gives the rules that the `analysis` step follows when it summarises cNMF gene expression programs (GEPs).
The code is `bin/gep_analysis.py`, with functions in `bin/gep_lib`. You can quote the text in a methods section.
Each default shows its setting in `run.yaml` (see [cnmf-reference.md](cnmf-reference.md)) and its option of
`gep_analysis.py`.

1. [Expression values](#expression-values) and [choosing k](#choosing-k-and-geps)
2. [Usage summaries](#gep-usage-is-summarised-as-mean-usage) and the [minimum group size](#minimum-group-size)
3. [Genes of a GEP](#genes-of-a-gep-the-membership-rule) and [enrichment](#enrichment)
4. [Colours](#colours), the [marker dot plot](#marker-dot-plot) and [SuperPlots](#superplots)
5. [References](#references) and [reference data](#reference-data-and-licences)

## Expression values

Gene panels, gene heatmaps, the membership rule and the differential expression use log-normalised expression. This
includes all genes detected in at least three cells. The pipeline scales raw counts to 10,000 counts per cell
(`normalize_total`), then log-transforms them (`log1p`). It does not scale genes to unit variance (Wolf et al. 2018).

## Choosing k and GEPs

cNMF (Kotliar et al. 2019) factorises the data many times for each number of components k. It then combines the
replicate runs into consensus GEPs. Choose k in these steps:

1. **Range of k.** Start from the number of programmes that you expect. This is at least the number of cell types
   or stable clusters in the data. Go higher to leave room for activity programmes that cell types share. Test a
   wide range in coarse steps (for example 10), then test more values near the good ones.
2. **Density threshold for each k.** Before the consensus, a local density threshold removes replicate components
   that are far from their neighbours (outliers). Choose the threshold for each k from the histogram of local
   densities of that k. Put it in the gap between the main peak and the outliers. Do not use one value for all k.
3. **Stability and error.** The cNMF k selection plot shows stability against reconstruction error. Stability is
   the silhouette of the clustered replicate components. Select the values of k where stability is high before the
   error stops improving.
4. **Reproducibility of each GEP.** For each consensus GEP, count the share of replicate runs that contain a
   component with cosine similarity of 0.9 or more to it. This share measures how reproducible the GEP is. Also match
   GEPs across neighbouring values of k (a GEP tree). The tree shows where a GEP splits into two at a higher k, or
   merges at a lower k.
   **The k rule** turns this into a suggestion. A GEP is reliable if at least a share r of the runs find it (r = 0.8
   and 0.9 are both shown). A reliable GEP is new at k if no GEP at the previous k of the grid matches it (cosine
   0.9 or more). The rule suggests the k before the first step of the grid that adds no new reliable GEP. On
   simulated data with a known number of programmes it finds that number. The answer depends on the grid step:
   finer grids stop earlier. So report the step with the k you choose.
5. **Interpretation.** Among the stable, reproducible solutions, choose k by what the GEPs describe. Good GEPs
   separate known cell types and activities. Bad ones split one programme into parts without a distinct gene
   content.

**Differences in usage between groups** (for example ages within a cell type) need a reproducibility test. Use a
split-half test within cell types:

1. Split the cells of each group at random into two halves.
2. Calculate the group mean usages in each half.
3. Correlate the two sets of means.
4. Repeat over many random splits.

If technical replicates exist (for example the same sample processed twice), the same comparison between them gives
a second, technical estimate.

The pipeline makes the k selection plot for each subset, and the k rule next to it (`k_rule/`). It runs the
consensus for the chosen k and threshold (`selected_k`, `threshold`, see [cnmf.md](cnmf.md)), and then the
reproducibility of each GEP of that k, with its best match at the neighbouring k of the grid
(`gep_checks/reliability.csv`, shown in the report's programme tab). The split-half check is not part of the
pipeline.

## GEP usage is summarised as mean usage

cNMF gives each cell a usage of each GEP. The usages add up to 1 in every cell. Thus the usages of a cell show how
its expression divides between the GEPs. The pipeline summarises a group of cells by the **mean usage** of each GEP
over its cells, on the same 0–1 scale. A group is a cluster, an age, or a cluster x age group. All usage heatmaps share
one fixed colour scale from 0 to 1. Thus you can compare heatmaps of different subsets and runs directly.

The pipeline applies no usage cut-off, and it **keeps every GEP**. A GEP that few cells use has a low mean usage. A
count of the cells above a cut-off depends on the cut-off, and it hides how strongly cells use a GEP. A filter on such
a count would remove programmes that small or rare populations use. `csvs/gep_use.csv` describes each GEP: the mean
usage over all cells, the highest mean usage in a cluster, and that cluster. The pipeline does not use this file as
a filter.

There are three usage heatmaps:

1. By cluster
2. By age, within each cell type
3. Cluster x age: one heatmap with one row for each cluster x age group that has cells. The rows form one block for
   each cluster. Within a block, the ages are in time order, with an age colour strip.

The pipeline groups clusters by cell type (`celltype_group`). Within a cell type, it orders them by hierarchical
clustering (average linkage) of their mean usage. It places each GEP column next to the row where that GEP has its
highest usage. All three heatmaps and the gene heatmap use this column order.

## Minimum group size

The pipeline does not summarise a group of fewer than **20 cells** (`min_cells`, `--min_cells`) anywhere:

- The heatmaps show such a group in grey
- The SuperPlots (replicate x batch markers) and the membership rule do not include it
- The differential expression does not include clusters below this size

Means from a few cells contain mostly sampling noise.

## Genes of a GEP: the membership rule

The cNMF gene score (`gene_spectra_score`) ranks genes by how specific they are to a GEP. It does not show whether
the expression of a gene follows the GEP across the data. Thus the pipeline selects the genes of each GEP in two
steps:

1. It takes the **top 200 genes** of the GEP by cNMF gene score (`membership_genes`, `--membership_genes`).
2. It forms groups of cells: cluster x age groups with at least `min_cells` cells (clusters alone if there is no age
   column). For each group, it calculates the mean log-normalised expression of each gene and the mean usage of the
   GEP. It **keeps** a gene when, across groups, both of these are true:
   - A linear regression of the mean expression of the gene on the mean usage of the GEP has **R² > 0.5 with a
     positive slope** (`membership_r2`)
   - The **Spearman correlation is > 0.5** (`membership_rho`)

This follows Tsukahara et al. (2021) and Brann et al. (2026). With fewer than **5 groups**, the correlations mean
little. The rule then keeps no gene (the R² and the correlation are still reported), and every GEP uses the fallback
below. The log and the report say so.

The kept genes, in order of their cNMF score, are the genes that the pipeline shows for the GEP. The gene panels,
SuperPlots and gene heatmap show the first three. The report shows all of them. A GEP with no kept gene shows its top
genes by score instead, and the report says so.

The gene tables:

- `csvs/gep_genes.csv` (and `excel/gep_genes.xlsx`, one sheet per GEP) lists every tested gene: GEP, gene, rank,
  score, R², Spearman correlation, slope sign, and whether the rule kept it.
- `top<n>_genes.csv` lists the top genes by score only (`n_top_genes`).
- `top_genes_filtered.csv` (and `.xlsx`) lists the kept genes of each GEP in score order. It has the same layout as
  `top<n>_genes.csv` (one column per GEP), so you can compare the two directly. A GEP with no kept gene has an empty
  column.

## Enrichment

The pipeline compares the gene scores of each GEP with three collections of gene sets. It uses the decoupler
univariate linear model (ULM, Badia-i-Mompel et al. 2022). ULM regresses the gene scores on the (weighted) membership
of each set. The score is the t-value of the slope. The collections are:

1. **PROGENy** pathway footprints (Schubert et al. 2018): 14 signalling pathways, with the 500 most responsive genes
   of each and their weights. Holland et al. (2020) recommend this size for single-cell data. decoupler translates
   the human footprints to mouse orthologues. The pipeline shows PROGENy first.
2. **GO biological process** gene sets (Bader lab GMT, without electronically inferred annotations). The pipeline
   keeps sets of more than 15 and fewer than 500 genes.
3. **CollecTRI** transcription factor regulons (Müller-Dott et al. 2023), with signed weights.

A positive score means that the genes of the set have high scores in the GEP (enriched). A negative score means low
scores. The pipeline adjusts the p-values for the number of gene sets tested, with the Benjamini-Hochberg procedure,
within each GEP and database. A set is **significant** when its adjusted p-value is below 0.05 (`--pval`).

- **Plots show enriched sets only**: significant and with a positive score, the 10 highest (`--top_terms`).
- **The CSV tables keep every set in both directions** (`csvs/gsea_<database>.csv`), with the p-value, the adjusted
  p-value and a `significant` column.
- The Excel workbooks (`excel/gsea_<database>.xlsx`, one sheet per GEP) contain the significant sets, in both
  directions.
- In the report, each GEP is one comparison, with a table of the gene sets ranked by score. The table shows every
  PROGENy pathway. For GO and CollecTRI it shows the significant sets, at most the 50 strongest by absolute score.
  The CSV has the full table.

## Colours

- Expression, usage and percentages use one light-to-dark UCL purple ramp in every figure and in the report. Zero is
  white or light grey. High values are dark purple.
- **Gene colour scale on projections.** For each gene, the colour scale ends at the 99th percentile of its
  expression over all cells. For a gene detected in fewer than 1% of the cells, that percentile is 0. The gene would
  then look unexpressed. Thus the scale ends at the 99th percentile among the cells that express the gene. A gene
  detected in no cell gets no limit. Cells above the limit get the top colour, and the colour bar marks the limit
  with "≥". The pipeline draws cells in order of their value, with the highest on top.
- **Ages** get colours from the seaborn `husl` palette, spread over **all** age categories of the data, in time order.
  Thus an age has the same colour in every subset and figure. The pipeline keeps colours that the AnnData already
  stores (`uns['<column>_colors']`).

## Marker dot plot

Marker genes come from a Wilcoxon rank-sum test (tie-corrected) of each cluster against all other cells. The dot plot
lists **each gene once**, under the cluster where it ranks highest. Thus a gene that two clusters share does not
appear twice. The dot size is the percentage of cells in which the gene is detected. The colour is the mean
log-normalised expression, scaled per gene. These cell-level tests rank markers. They are not tests between
biological replicates.

## SuperPlots

The pipeline shows GEP usage by age as SuperPlots (Lord et al. 2020):

- All cells in the background, as violin outlines
- One marker per biological replicate: the mean usage of its cells
- A bar at the mean over replicates, with the standard deviation when there are three or more replicates

The user names two columns. The pipeline assumes neither of them:

- The **biological replicate** (`replicate`: animal, pool, donor or culture)
- The **processing batch** (`batch`: plate, run or library)

A replicate measured in several batches gets one marker per batch. Its value is the unweighted mean of those
markers, so a batch with more cells does not count for more. Without a replicate column, the plots give no n, mean
or SD. The plots show no statistical tests.

## Reports

Every HTML report of the pipeline uses one layout and style: `bin/gep_lib/templates/base.html.j2`, `report.css` and
`base.js`. New reports (for example the QC report) reuse these files.

- One self-contained file. It works offline. It holds no cell barcodes.
- Key numbers as tiles (number large, label under it): in the header, or at the top of the first tab.
- Text: 15 px system font. Plot notes are short bullet points under the plot.
- No boxes around plots. Thin lines. One accent colour (UCL purple). Light and dark themes.
- A tab fits a laptop screen (about 1440 × 860) where possible.
- Every report has a **Provenance** tab: when it was made, the full command, every setting, the software versions and
  the inputs. Runs through Nextflow add the pipeline version and git commit.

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

`bin/fetch_resources.py` downloads the gene set files. They are not part of this repository.

| file | source | licence |
|---|---|---|
| `progeny_mouse_top500.parquet` | PROGENy, through OmniPath and decoupler (`dc.op.progeny(organism='mouse', top=500)`) | Apache 2.0 (as OmniPath lists it) |
| `MOUSE_GO_bp_no_GO_iea_symbol.gmt` | Bader lab gene sets from the Gene Ontology | CC BY 4.0 (Gene Ontology) |
| `collectri_mouse.parquet` | CollecTRI, through OmniPath and decoupler (`dc.op.collectri(organism='mouse')`) | composite: each source database keeps its own licence (as OmniPath lists them) |
