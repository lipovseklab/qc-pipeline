# QC report

The QC report shows the outputs of the CellBender, qc, doublets and outliers stages, in one page. It runs after the
outliers stage and reads the records those stages wrote into the AnnData.

- File: `qc/reports/qc_report.html`. One self-contained page: it opens offline in any browser.
- Every table has CSV and Excel buttons. **Download all figures** saves every plot as SVG and PNG in one zip, as it
  is shown (theme and choices).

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

The tree across resolutions follows [clustree](https://github.com/lazappi/clustree) ([Zappia & Oshlack 2018](https://doi.org/10.1093/gigascience/giy083)), reimplemented in Python.

Versions are those in the v2.0.0 images. Each report's Provenance tab gives the versions of your run.


## Header

Tiles with the key numbers: nuclei in, doublets, other outliers, nuclei that pass, nuclei with the ambient RNA flag
(if any), QC clusters and batches.

## Tabs

| Tab | Shows | Look for |
|---|---|---|
| Steps | nuclei (or reads) left after each step and each outlier rule | a step that removes far more in one batch than in others |
| CellBender ¹ | knee plots, training curves, metrics and ambient share per batch | training curves that did not settle, or a batch with a high ambient share |
| Doublets | calls on the map, % doublets per batch, and agreement between methods. With `report_well` (or `doublets_unit`), % doublets per well as a plate grid. | doublets between clusters (expected). A batch or well with many more doublets. |
| Outliers | limits per cluster, a scatter of two metrics, a map by first failed rule, and a table | a cluster that loses most of its nuclei: it may be a real cell type |
| Damage panel ² | the panel genes on the map, as a grid or one gene at a time | a cluster or batch with unusual levels, for example low *Malat1* |
| TopOMetry | scores of each basis and map, the intrinsic dimension, and the maps | why the stage chose its basis and map |
| Clusters | maps by cluster, batch and sample, and a tree across resolutions | outliers in one cluster, a stable resolution, or batches that do not mix |
| Methods | each step in words, with its settings | – |
| Provenance | the report command, settings, software versions, inputs | – |
| References ³ | every tool used or emulated, with version and DOI | – |

1. Only when the CellBender stage ran.
2. Only when the AnnData has the damage panel. The panel is shown only: it removes no nuclei.
   *Malat1* is a long non-coding RNA that stays in the nucleus. Low *Malat1* suggests a droplet or well that holds
   cytoplasm or debris, not an intact nucleus ([Montserrat-Ayuso and Esteve-Codina
   2024](https://doi.org/10.1186/s12864-024-11015-5)).
3. A tab of its own when there are more than 8 references. Otherwise under Provenance.

The Provenance tab gives the command that wrote the report. The pipeline run's own command, settings, and code
version are in `pipeline_info/provenance.json` in the run's output folder. See
[Reproducibility and provenance](../concepts/provenance.md).

The QC clusters group similar nuclei for the outlier limits. On their own, they are not a robust cell type classification.

## Reading the flags

The Outliers tab and the Steps tab use the `qc_<rule>` columns of each nucleus. Each is `pass`, `fail` or
`not tested`. See [Outliers](outliers.md#pass-fail-not-tested).

- The **Steps** funnel counts each nucleus once, at the first rule it failed (`qc_first_fail`). A rule late in the
  order can show few nuclei, even if many nuclei fail it as well as an earlier rule.
- The **Outliers** table has one row per QC cluster: singlets, kept (number and % of singlets), then the median and
  limits of each metric, and the nuclei removed by each rule. It also counts each nucleus once, at its first failed
  rule.
- `outliers_limits.csv` counts every failure per rule (`fail_<rule>`).
- Empty limits in a cluster mean "not tested": the cluster had too few singlets.

## Ambient RNA flag

Only with CellBender. The ambient share of a nucleus is CellBender's estimate of the share of its counts that is
ambient RNA (`background_fraction`, 0 to 1).

- The Outliers tab has an ambient view: the median ambient share of each QC cluster, over its nuclei that pass QC. A
  line marks 0.5 (half of the counts ambient).
- A cluster whose median is above `outliers_ambient_max` (default 0.5) gets the flag `qc_ambient` on all its nuclei.
- The Steps table has a row "Ambient RNA flag (flag only)". It counts the flagged nuclei that pass QC. **The flag
  removes no nuclei.**

The estimate is less certain for single-nucleus data, and how much less depends on the method:

- CellBender was built for droplet-based single-cell data.
- Split-and-pool methods have no empty droplets. CellBender learns the ambient profile from the barcodes with the
  fewest counts instead.

Use the flag to find clusters to check, not to remove them.

## References

Every package and method that this report uses, with versions and licences: [Citations](../citations.md). The
report's own References list names only the tools that its run used.

- CellBender (if run): Fleming SJ, et al. *Nat Methods* 20:1323–1335 (2023).
  [doi:10.1038/s41592-023-01943-7](https://doi.org/10.1038/s41592-023-01943-7). Version 0.3.2
- Scanpy: Wolf FA, Angerer P, Theis FJ. *Genome Biol* 19:15 (2018).
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0). Version 1.12.5
- anndata: Virshup I, et al. *J Open Source Softw* 9:4371 (2024).
  [doi:10.21105/joss.04371](https://doi.org/10.21105/joss.04371). Version 0.12.10
- TopOMetry: Sidarta-Oliveira D, Domingos AI, Velloso LA. *eLife* 13:100361 (2026).
  [doi:10.7554/eLife.100361](https://doi.org/10.7554/eLife.100361). Version 1.0.2
- Leiden: Traag VA, Waltman L, van Eck NJ. *Sci Rep* 9:5233 (2019).
  [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z). leidenalg 0.10.2
- igraph: Csardi G, Nepusz T. *InterJournal Complex Systems* 1695 (2006); igraph C library, Zenodo.
  [doi:10.5281/zenodo.3630268](https://doi.org/10.5281/zenodo.3630268). python-igraph 0.11.9
- scDblFinder: Germain PL, et al. *F1000Research* 10:979 (2022).
  [doi:10.12688/f1000research.73600.2](https://doi.org/10.12688/f1000research.73600.2). Version 1.24.10
- vaeda (if run): Schriever H, Kostka D. *Bioinformatics* 39:btac720 (2023).
  [doi:10.1093/bioinformatics/btac720](https://doi.org/10.1093/bioinformatics/btac720). Repository commit 7b4979c
- MAD outlier rule (emulated): Heumos L, et al. *Nat Rev Genet* 24:550–572 (2023).
  [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w); McCarthy DJ, et al. *Bioinformatics*
  33:1179–1186 (2017). [doi:10.1093/bioinformatics/btw777](https://doi.org/10.1093/bioinformatics/btw777)
- MAD limits per cluster (ddqc, emulated): Subramanian A, et al. *Genome Biol* 23:267 (2022).
  [doi:10.1186/s13059-022-02820-w](https://doi.org/10.1186/s13059-022-02820-w)
- clustree (emulated): Zappia L, Oshlack A. *GigaScience* 7:giy083 (2018).
  [doi:10.1093/gigascience/giy083](https://doi.org/10.1093/gigascience/giy083)
- Damage panel, *MALAT1*: Montserrat-Ayuso T, Esteve-Codina A. *BMC Genomics* 25:1124 (2024).
  [doi:10.1186/s12864-024-11015-5](https://doi.org/10.1186/s12864-024-11015-5)
- Damage panel, *CDK8*: Friedson B, et al. *Mol Biol Cell* 36:ar2 (2025).
  [doi:10.1091/mbc.E24-04-0164](https://doi.org/10.1091/mbc.E24-04-0164)
- Matplotlib: Hunter JD. *Comput Sci Eng* 9:90–95 (2007).
  [doi:10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55). Version 3.10.8
- Colours: the [UCL colour palette](https://www.ucl.ac.uk/brand-and-experience/brand/visual-guidelines/colour) (UCL
  brand guidelines), with lighter and darker shades when a plot needs more colours
