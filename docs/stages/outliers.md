# Outliers

The outliers stage flags nuclei that look damaged, empty, or like potential doublets or multiplets. It tests each
nucleus against limits from its own QC cluster, plus a few fixed caps. **It flags nuclei. It does not remove them.**
The subsequent stages use only the nuclei that pass (`qc_pass`).

## Tools used

The rule follows the published methods below, so please cite them when you use the results
([Citations](../citations.md)).

| Method | What it gives here | Reference |
|---|---|---|
| MAD outlier rule ([scater](https://bioconductor.org/packages/scater); [single-cell best practices](https://www.sc-best-practices.org)) | limits at a number of MADs from the median, on the log1p scale | [McCarthy et al. 2017](https://doi.org/10.1093/bioinformatics/btw777); [Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w) |
| [ddqc](https://github.com/ayshwaryas/ddqc) | limits per QC cluster, not one limit for all nuclei | [Subramanian et al. 2022](https://doi.org/10.1186/s13059-022-02820-w) |

The stage uses [anndata](https://anndata.readthedocs.io) 0.12.10, [SciPy](https://scipy.org) 1.17.1 (median absolute
deviation), [pandas](https://pandas.pydata.org) 2.3.3 and [NumPy](https://numpy.org) 2.4.2. Each report's Provenance
tab gives the versions of your run.

## The rules, in order

| Rule | Fails a nucleus when | Limits from |
|---|---|---|
| `doublet` | the doublets stage called it a doublet | – |
| `reads` | its reads are more than 4 MADs from its cluster's median, on the log1p scale | the singlets of its QC cluster |
| `genes` | its genes are more than 4 MADs from its cluster's median, on the log1p scale | the singlets of its cluster that passed the reads rule and the reads cap |
| `reads_max` | it has more than 75,000 reads | fixed cap |
| `mito` | more than 1% of its counts are mitochondrial | fixed cap |
| `rrna` | more than 3% of its counts are nuclear rRNA | fixed cap |

The table shows the default settings. To change them, see [Settings](#settings). To skip a cap:

- `outliers_reads_max: 0` or `outliers_rrna_max: 0`: the rule is off.
- `outliers_mito_max: 100` (%): no nucleus can fail.

- MAD (median absolute deviation) measures spread around the median. Four MADs is a wide limit.
- The reads and genes limits are computed on the log1p scale (`outliers_transform`), so that the limits suit skewed
  counts.
- **Reads first, then genes.** The genes limits come only from nuclei that passed the reads rule. A few nuclei with
  extreme reads then do not widen the genes limits.
- The limits come from singlets, but apply to every nucleus of the cluster.
- The caps are the same for every nucleus. Nuclei have very little mitochondrial RNA, so a 1% cap suits nuclei.

## Pass, fail, not tested

Each rule writes one column, `qc_<rule>`, with one of three values:

| Value | Meaning |
|---|---|
| `pass` | the nucleus passed this rule |
| `fail` | the nucleus failed this rule |
| `not tested` | the rule did not run for this nucleus (below) |

| Rule | Not tested when |
|---|---|
| `reads` | its QC cluster has fewer than 10 singlets (`outliers_min_nuclei`), or the data has no reads column |
| `genes` | fewer than 10 singlets are left after the reads rule and the reads cap |
| `reads_max` | `outliers_reads_max` is 0, or the data has no reads column |
| `rrna` | `outliers_rrna_max` is 0 |
| `doublet`, `mito` | always tested |

A nucleus that fails one rule is still tested by the others, so it can fail several rules. Two more columns sum them up:

- `qc_pass`: True if the nucleus failed no rule.
- `qc_first_fail`: the first rule it failed, in the order above. Empty if it passed. The QC report's step funnel
  counts each nucleus once, by this column.

## Ambient RNA flag

The ambient RNA flag marks QC clusters made mostly of ambient RNA. **It is a flag only. It removes no nuclei.**

- For each QC cluster, take the median ambient share (`background_fraction`, from CellBender) of its passing nuclei.
- If the median is above 0.5 (`outliers_ambient_max`), every nucleus of the cluster gets `qc_ambient` = True.
- Without an ambient estimate (no CellBender), there is no `qc_ambient` column. A nucleus without an ambient value
  gets NA.

Look at flagged clusters in the QC report before you decide to keep or remove them.

## Single-cell data

The defaults are for nuclei. For whole cells:

- `outliers_mito_max` 1% fails most cells. Whole cells often have 5–20% mitochondrial reads. Raise the cap.
- The rRNA rule counts nuclear rRNA. Check it with your data, or set `outliers_rrna_max: 0` to skip it.

The pipeline is not tested on single-cell data. A cells mode is planned (see [Planned updates](../reference/planned-updates.md)).

## Running the stage again

To try other limits on a saved QC or doublets AnnData:

```yaml
start: outliers
outliers_mito_max: 2
```

## The input AnnData

When you start here, the AnnData must have, besides everything in the QC page's
[input table](qc.md#the-input-anndata):

- `pct_mito` (and `pct_rrna` while the rRNA rule is on), and the QC clusters (`cluster_qc`, or `outliers_clusters`)
- `X_projection_qc` in obsm
- the doublet calls (`doublet`, or `outliers_doublet_column`).

## Outputs

| File | What |
|---|---|
| `outliers/anndatas/adata_outliers.h5ad` | every nucleus of the input, with the flags |
| `outliers/tables/outliers_limits.csv` | per QC cluster: singlets, the reads and genes limits (raw scale; empty = not tested), the ambient median, the failures per rule, the nuclei that pass |
| `qc/reports/qc_report.html` | the [QC report](qc-report.md) |

Columns added: `qc_doublet`, `qc_reads`, `qc_genes`, `qc_reads_max`, `qc_mito`, `qc_rrna`, `qc_pass`,
`qc_first_fail`, `qc_ambient` in obs. Record: `uns['outliers']`.

## Settings

| Setting | Default | Meaning |
|---|---|---|
| `outliers_clusters` | `cluster_qc` | the obs column with the groups the limits come from |
| `outliers_doublet_column` | `doublet` | the obs column with the doublet calls |
| `outliers_nmads` | 4 | MADs from the cluster median for the reads and genes limits |
| `outliers_transform` | `log1p` | the scale of the reads and genes limits (`log1p` or `none`) |
| `outliers_reads_max` | 75000 | reads cap (0 = no cap) |
| `outliers_mito_max` | 1 | mitochondrial cap, % |
| `outliers_rrna_max` | 3 | nuclear rRNA cap, % (0 = no rRNA rule) |
| `outliers_ambient_column` | `background_fraction` | the obs column with the ambient share |
| `outliers_ambient_max` | 0.5 | the cluster median above which a cluster gets the ambient RNA flag |
| `outliers_min_nuclei` | 10 | clusters with fewer singlets get no reads or genes limits |
| `outliers_metrics` | `{reads: mread_count, transcripts: tscp_count, genes: gene_count}` | the obs columns of the metrics |

## References

Every package and method that this stage uses, with versions and licences: [Citations](../citations.md).

- MAD outlier rule (emulated): Heumos L, et al. Best practices for single-cell analysis across modalities. *Nat Rev
  Genet* 24:550–572 (2023). [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w);
  McCarthy DJ, et al. Scater. *Bioinformatics* 33:1179–1186 (2017).
  [doi:10.1093/bioinformatics/btw777](https://doi.org/10.1093/bioinformatics/btw777)
- MAD limits per cluster (ddqc): Subramanian A, et al. Biology-inspired data-driven quality control for scientific
  discovery in single-cell transcriptomics. *Genome Biol* 23:267 (2022).
  [doi:10.1186/s13059-022-02820-w](https://doi.org/10.1186/s13059-022-02820-w)
