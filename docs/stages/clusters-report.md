# Clusters report

<!-- Screenshots: post-v2 (notes/post-v2.md). -->

The clusters report shows the outputs of the [clusters stage](clusters.md) for one scope, in one page.

- File: `clusters/reports/clusters_report.html`, or `clusters_<subset>/reports/clusters_report_<subset>.html` for a
  subset. One self-contained page: it opens offline in any browser.
- The results tables have CSV and Excel buttons. Plain tables, for example on the Provenance tab, have none. **Download
  all figures** saves every plot as SVG and PNG in one zip.
- The file holds values per nucleus (a sample of the nuclei, every cluster kept). It does not write the barcodes
  (obs names), but it does write each obs text column with 100 values or fewer. Check those columns, and treat the
  file as data when you share it.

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

The results in the report come from the clusters stage: see its [Tools used](clusters.md#tools-used).

Versions are those in the v2.0.0 images. Each report's Provenance tab gives the versions of your run.

## Tabs

| Tab | Shows | Look for |
|---|---|---|
| Overview | key numbers ¹ and warnings. Nuclei by cluster, by step and by replicate. | a warning ² |
| Projection | three maps in a line: by cluster, replicate and sample ³ | how your metadata is distributed across the clusters |
| TopOMetry | scores of each basis and map, the intrinsic dimension, and the maps | why the stage chose its basis and map |
| Explore obs | any obs column on any map, or two columns as a scatter | the distribution of any metadata column, on the map or against another column |
| Clusters | the count-split results, in four views (below) | – |
| Methods | each step in words, with its settings | – |
| Provenance | the report command, settings, software versions, inputs | – |
| References ⁴ | every tool used or emulated, with version and DOI | – |

1. "Nuclei in the maps (a sample)" shows only when the maps show a sample of the nuclei (more than
   `report_max_cells`).
2. No replicate column, no merge at any resolution, pairs that share too few replicates, or no GO results. See
   [Replication warnings](#replication-warnings).
3. A map for each of these columns that the data has. Explore obs shows any other column.
4. A tab of its own when there are more than 8 references. Otherwise under Provenance.

The Provenance tab gives the command that wrote the report. The pipeline run's own command, settings, and code
version are in `pipeline_info/provenance.json` in the run's output folder. See
[Reproducibility and provenance](../concepts/provenance.md).

## The Clusters tab

| View | Shows | Look for |
|---|---|---|
| Final splits | agreement between the 10 splits (ARI), and the final clusters on the map | ARI near 1 (replicable clusters). If ARI is low, the clusters depend on the split |
| Split process | the start resolution table. Each start cluster through the merge rule and cluster selection. | which clusters merged, and why |
| DE dot plot | the genes unique to each cluster ¹ | clusters with no unique genes ² |
| DE contrasts | one cluster against its closest clusters: genes up and down, GO sets | what separates two close clusters |

1. Significantly higher in the cluster in each of its pairwise tests against the other clusters.
2. Such a cluster differs from each neighbour, but no gene separates it from all of them at once.

### Replication warnings

When replication is thin, a warning sits at the top of Split process, DE dot plot and DE contrasts, and in Overview.
There are two cases:

- No replicate column:
    - each nucleus is one sample, so the p-values and FDRs are underestimated: they are reported as smaller than the
      data support
    - use them to rank genes, not as evidence on their own
- More than half of the tested pairs are across replicates:
    - cluster and replicate are confounded, so a gene difference can also be a replicate difference
    - read the gene lists as descriptive

With only a few pairs across replicates, Overview gives a shorter note and the cluster tabs give no warning. See
[Testing clusters › Pair testing](../concepts/count-split.md#pair-testing).

### Reading the dot plot

- One row is one cluster. One column is one gene.
- Size: the % of the cluster's nuclei that detect the gene.
- Colour: edgeR log CPM, scaled to the range of the gene across clusters.

### Reading the start resolution table

- One row is one Leiden resolution, over all splits.
- The stage uses the first resolution at which at least half the splits merge a pair. If none does, it uses the
  last.
- The resolutions after the start resolution are not tested. Their test columns are empty.
- Pairs that share too few replicates are not merged. The table counts them in two columns: pairs that would merge
  if tested, and pairs that cannot be tested at all. See
  [Pair testing](../concepts/count-split.md#pair-testing).

## Cluster names

Clusters are numbered in descending order of size: cluster 0 is the largest.

With `clusters_describe`, the report also gives each cluster a name: the two most common values of that column
among its nuclei, with their shares. Names guide interpretation. On their own, they are not a robust cell type
annotation.

## Limits

- Cell types. The stage finds clusters that the counts support. Cell type annotation needs expert manual review:
  see [Your own labels](../your-data.md#5-your-own-labels).
- Exact p-values without a replicate column. The tests then use nuclei as samples, and the p-values are underestimated: they are reported as smaller than the data support.

## References

Every package and method that this report uses, with versions and licences: [Citations](../citations.md). The
report's own References list names only the tools that its run used.

- Count splitting: Neufeld A, Gao LL, Popp J, Battle A, Witten D. *Biostatistics* 25:270–287 (2024).
  [doi:10.1093/biostatistics/kxac047](https://doi.org/10.1093/biostatistics/kxac047)
- countsplit (emulated): Neufeld A, et al. arXiv:2307.12985 (2023).
  [doi:10.48550/arXiv.2307.12985](https://doi.org/10.48550/arXiv.2307.12985). Version 4.0.0
- edgeR: Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. *Nucleic Acids Res* 53:gkaf018 (2025).
  [doi:10.1093/nar/gkaf018](https://doi.org/10.1093/nar/gkaf018). Version 4.8.2
- TREAT (glmTreat): McCarthy DJ, Smyth GK. *Bioinformatics* 25:765–771 (2009).
  [doi:10.1093/bioinformatics/btp053](https://doi.org/10.1093/bioinformatics/btp053). edgeR 4.8.2
- camera: Wu D, Smyth GK. *Nucleic Acids Res* 40:e133 (2012).
  [doi:10.1093/nar/gks461](https://doi.org/10.1093/nar/gks461). limma 3.66.0
- GO gene sets: Merico D, Isserlin R, Stueker O, Emili A, Bader GD. *PLoS One* 5:e13984 (2010).
  [doi:10.1371/journal.pone.0013984](https://doi.org/10.1371/journal.pone.0013984)
- Leiden: Traag VA, Waltman L, van Eck NJ. *Sci Rep* 9:5233 (2019).
  [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z). leidenalg 0.10.2
- TopOMetry: Sidarta-Oliveira D, Domingos AI, Velloso LA. *eLife* 13:100361 (2026).
  [doi:10.7554/eLife.100361](https://doi.org/10.7554/eLife.100361). Version 1.0.2
- Matplotlib: Hunter JD. *Comput Sci Eng* 9:90–95 (2007).
  [doi:10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55). Version 3.10.8
- Colours: the [UCL colour palette](https://www.ucl.ac.uk/brand-and-experience/brand/visual-guidelines/colour) (UCL
  brand guidelines), with lighter and darker shades when a plot needs more colours.
