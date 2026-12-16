# Programmes report

<!-- Screenshots: post-v2 (notes/post-v2.md). -->

The programmes report shows the outputs of the [programmes stage](programmes.md) for one scope, in one page. It shows
how k was chosen, and what each gene expression programme (GEP) is.

- File: `programmes/reports/programmes_report.html`, or
  `programmes_<subset>/reports/programmes_report_<subset>.html` for a subset. One self-contained page: it opens
  offline in any browser.
- The results tables have CSV and Excel buttons. Plain tables, for example on the Provenance tab, have none. **Download
  all figures** saves every plot as SVG and PNG in one zip.

## Tools used

This report would not be possible without the open-source packages below. Please cite them when you use the results
([Citations](../citations.md)).

| Package | What it does here | Version | Licence |
|---|---|---|---|
| [Plotly](https://plotly.com/python/) (plotly.js) | every interactive plot and the figure download | 7.2.0 | MIT |
| [Jinja](https://jinja.palletsprojects.com) | the HTML page template | 3.1.6 | BSD-3-Clause |
| [pandas](https://pandas.pydata.org) | the tables | 2.3.3 | BSD-3-Clause |
| [openpyxl](https://openpyxl.readthedocs.io) | the Excel downloads | 3.1.5 | MIT |
| [Matplotlib](https://matplotlib.org) | colour handling and the report palettes | 3.10.8 | Matplotlib licence (BSD-style) |

The usage plots are SuperPlots ([Lord et al. 2020](https://doi.org/10.1083/jcb.202001064)): the spread of every
nucleus, with the mean of each replicate on top. The boxen plots follow seaborn's `boxenplot`
([Waskom 2021](https://doi.org/10.21105/joss.03021)). Both are reimplemented in Python with Plotly. The results come from the programmes stage: see its [Tools used](programmes.md#tools-used).

Versions are those in the v2.0.0 images. Each report's Provenance tab gives the versions of your run.

## Tabs

| Tab | Shows |
|---|---|
| Overview, Projection, TopOMetry, Explore obs | the scope's nuclei and maps, as in the [clusters report](clusters-report.md#tabs). Projection also has a map by condition (`programmes_order`) |
| Clusters | the clusters stage's results, when the scope has them |
| Programmes | the GEPs, in six views (below) |
| Methods | each step in words, with its settings |
| Provenance | the report command, settings, software versions, inputs |
| References ¹ | every tool used or emulated, with version and DOI |

1. A tab of its own when there are more than 8 references. Otherwise under Provenance.

The Provenance tab gives the command that wrote the report. The pipeline run's own command, settings, and code
version are in `pipeline_info/provenance.json` in the run's output folder. See
[Reproducibility and provenance](../concepts/provenance.md).

## The Programmes tab

| View | Shows | Look for |
|---|---|---|
| Choosing k | new reliable GEPs at each k, local density at each k, and the grid table | where the new reliable GEPs stop ³ |
| Overview | the active clusters of every GEP. A table of every GEP, with its programme genes and genes against ¹. | GEPs used by one cluster (identity) or by many (state or activity) |
| GEP explorer | one GEP. The GEPs anti-correlated with it inside its active clusters. Six maps in a 2 × 3 grid (usage, 3 programme genes, 2 marker genes). Tables of programme genes and marker genes, and enrichments. | what the GEP does |
| Within a cluster | the GEPs of one cluster: the spread of usage, and how two GEPs share the nuclei. GEP B lists the GEPs anti-correlated with GEP A in the cluster (Spearman ρ of usage < −0.3, set by `--anti-rho` of `programmes_report.py`). Nuclei without usage are left out. | GEPs with high spread: only part of the cluster uses them. Two GEPs that split a cluster. |
| Usage by cluster ² | SuperPlots: clusters along x, usage on y, decile boxen with replicate means. Below: one boxen per sample | a GEP that changes between conditions, with replicate means that agree. A sample that differs from the others. |
| Heatmaps ⁴ | mean usage by cluster (with the row tree), by condition, by cluster × condition, and by cluster × sample. Scale: log2 enrichment ⁵ (default) or usage 0–1. | the overall pattern of all GEPs. A sample that differs from the others in one cluster. GEPs a group uses less than average. |

1. The numbers of genes whose expression goes up (programme genes) or down (genes against) with usage, inside the
   active clusters. See [Two kinds of gene](#two-kinds-of-gene).
2. With `programmes_order`, each cluster has one boxen per condition value, in the condition's colours, and the
   samples are sorted by condition first. The by-sample plot needs the samplesheet's sample column.
3. The plot has one line for each reliability level (default 80% and 90%). The line of the largest level gives k.
   The other lines are for information. See
   [Choosing the number of programmes](../concepts/choosing-k.md).
4. With a sample column, the Cluster × sample view is always there: one block of rows per cluster, one row per
   sample. Samples (here and in the by-sample usage plot) are in samplesheet order: the order of the sample column's
   categories. With `programmes_order`, they are sorted by condition first, and the strip shows the condition colour.
   The by-condition views need `programmes_order`.
5. log2 enrichment: log2((group mean + 0.01) / (the GEP's mean over every nucleus + 0.01)). 0 (white) is average,
   purple is more used, heritage blue is less used. The 0.01 keeps a mean of 0 finite. Colours end at ±3 (8-fold).
   Hover gives the value.

### Reading the local-density plot

- One panel is one k. One bar is the number of components (k × runs) in a bin of local density.
- Local density: the mean distance of a component to its nearest neighbours. High values are outliers.
- The y-axis (number of components) is on a log scale, so that the few outlier components stay visible.
- The dotted line shows the threshold: components to its right are left out of the consensus (cNMF thresholding).
  The purple panel (bars and title) indicates the chosen k.

### Reading the boxen plots

- One band between each pair of neighbouring deciles, from the 10th to the 90th percentile. Bands get wider and
  darker towards the median.
- The line shows the median and the markers show the mean of each replicate. The raw values are shown.
- The report runs no statistical tests between groups: it gives no p-values for differences in usage.

## Two kinds of gene

| | Marker genes | Programme genes |
|---|---|---|
| Question | which genes track GEP usage across clusters? | which genes track GEP usage inside one cluster where the GEP is active? |
| Rule | R² > 0.5 with a positive slope, and Spearman ρ > 0.5, across clusters (cluster × condition groups with `programmes_order`) | Spearman ρ > 0.2 across the nuclei of one cluster. Genes with ρ < −0.2 are flagged `against` |
| Use | identify genes correlated with a GEP across clusters and cell types | identify genes that increase (or, `against`, decrease) with GEP usage within a cell type |

See [Interpreting programmes](../concepts/interpreting-programmes.md).

## Limits

- It does not remove GEPs. Every GEP is shown. η² (the share of the variance of usage that the clusters explain)
  and reliability are reported, not used to sort or filter.
- It does not test usage between groups. The boxen plots show the data only.

## References

Every package and method that this report uses, with versions and licences: [Citations](../citations.md). The
report's own References list names only the tools that its run used.

- cNMF: Kotliar D, Veres A, Nagy MA, et al. *eLife* 8:e43803 (2019).
  [doi:10.7554/eLife.43803](https://doi.org/10.7554/eLife.43803). Version 1.7.1
- Kneedle: Satopää V, Albrecht J, Irwin D, Raghavan B. *ICDCSW* 166–171 (2011).
  [doi:10.1109/ICDCSW.2011.20](https://doi.org/10.1109/ICDCSW.2011.20)
- Marker rule: Tsukahara T, et al. *Cell* 184:6326–6343 (2021).
  [doi:10.1016/j.cell.2021.11.022](https://doi.org/10.1016/j.cell.2021.11.022)
- decoupler (ULM): Badia-i-Mompel P, et al. *Bioinform Adv* 2:vbac016 (2022).
  [doi:10.1093/bioadv/vbac016](https://doi.org/10.1093/bioadv/vbac016). Version 2.3.1
- SuperPlots (emulated): Lord SJ, Velle KB, Mullins RD, Fritz-Laylin LK. *J Cell Biol* 219:e202001064 (2020).
  [doi:10.1083/jcb.202001064](https://doi.org/10.1083/jcb.202001064)
- seaborn boxen plots (emulated): Waskom ML. *J Open Source Softw* 6:3021 (2021).
  [doi:10.21105/joss.03021](https://doi.org/10.21105/joss.03021)
- Matplotlib: Hunter JD. *Comput Sci Eng* 9:90–95 (2007).
  [doi:10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55). Version 3.10.8
- Colours: the [UCL colour palette](https://www.ucl.ac.uk/brand-and-experience/brand/visual-guidelines/colour) (UCL
  brand guidelines), with lighter and darker shades when a plot needs more colours.

*[R²]: Coefficient of determination: the share of the variance in a gene's group means that GEP usage explains. 1 = a perfect straight-line fit
*[Spearman ρ]: Spearman rank correlation: how well two values rise and fall together, by rank. 1 = same order, 0 = no relation, −1 = opposite order
*[active clusters]: Clusters where the GEP is active: those before the knee of the sorted mean usages (Kneedle)
