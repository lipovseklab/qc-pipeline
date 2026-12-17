# Communication report

<!-- Screenshots: post-v2 (notes/post-v2.md). -->

The communication report shows the outputs of the [communication stage](communication.md) for one scope, in one
page. It shows which groups signal to which, through which ligand–receptor pairs, and in how many replicates.

- File: `communication/reports/communication_report.html`, or
  `communication_<subset>/reports/communication_report_<subset>.html` for a subset. One self-contained page: it opens
  offline in any browser.
- The results tables have CSV and Excel buttons. Plain tables, for example on the Provenance tab, have none. **Download
  all figures** saves every plot as SVG and PNG in one zip.
- The file holds results per group, not per nucleus. The full tables are the stage's CSV files.
- To change what the report shows (for example more pathways), remake it in seconds: see
  [Remake the report](communication.md#remake-the-report).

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

The circle plot follows CellChat's ([Jin et al. 2021](https://doi.org/10.1038/s41467-021-21246-9)), reimplemented
in Python with Plotly. The results come from the communication stage: see its
[Tools used](communication.md#tools-used).

Versions are those in the v2.0.0 images. Each report's Provenance tab gives the versions of your run.

## Header controls

- **Replicate**: each tab shows one replicate's LIANA+ run. Choose the replicate here.
- **Show**: all interactions, or research-backed only (the interactions with a research article behind them, from the
  resource's `evidence` label). Your choice applies to every tab.
- **Type**: all types, contact, secreted, ECM, other types, or no type. Your choice redraws every tab from the
  interactions of that type. Observed / expected is then within that type. Table and Dot plot show the top N of
  that type in each pairing (column `rank_in_type`), not the share of the overall top N. The list shows only when the resource has a
  `type` column with more than one type (the LIANA+ consensus resource has none).

## Tabs

| Tab | Shows | Look for |
|---|---|---|
| Overview | each run's edge rule, cut-off, interactions and edges. Nuclei per group and replicate. | groups below the size limit in some replicates |
| Network | a circle plot of sender → receiver pairings | the strongest partners of a group |
| Heatmaps | senders × receivers: edges, and the normalised edge count | pairings with more edges than expected |
| Pathways ¹ | one pathway as a sender × receiver heatmap with its top ligand–receptor pairs. Beside it, a bar per pathway with enough edges in at least one replicate (the same list in every replicate) | which pathways carry a pairing, and which pathways a group sends or receives |
| Dot plot | one group's top ligand–receptor pairs, as sender or receiver | the pairs behind a pairing |
| Table | the top interactions of each pairing, with replicate agreement and caveats | interactions that are edges in most replicates |
| Methods | each step in words, with its settings | – |
| Provenance | the report command, settings, software versions, inputs | – |
| References ² | every tool used or emulated, with version and DOI | – |

1. Only when the resource has a `pathway` column.
2. A tab of its own when there are more than 8 references. Otherwise under Provenance.

The Provenance tab gives the command that wrote the report. The pipeline run's own command, settings, and code
version are in `pipeline_info/provenance.json` in the run's output folder. See
[Reproducibility and provenance](../concepts/provenance.md).

## Reading the plots

### Network

- One node is one group. Node size: the nuclei in the group.
- Arrows point from sender to receiver. A ring on a node: signals within the group.
- Line width: the number of edges, or the normalised edge count (see [Normalisation](#normalisation)).
- Grey lines depend on the line width and the view:
    - Normalised edge count, in "all pairings", "what a group sends" or "what a group receives": pairings at or
      below expected.
    - Edge count, in "what a group sends" or "what a group receives": pairings outside the 4 strongest.
    - The views of each sender's or receiver's strongest pairings have no grey lines.

### Heatmaps

- One row is a sender group, one column a receiver group.
- Colour: the normalised edge count (see [Normalisation](#normalisation)).
    - Blue: fewer edges than expected.
    - White: as expected.
    - Purple: more edges than expected.
    - Empty: no edge.
- Uptake receptors (for example scavenger and cargo receptors) are counted apart. They take up their ligand rather
  than signal.

### Normalisation

Why it is needed:

- Some groups have many edges with every partner, for example, because they express many ligands or receptors.
- A raw edge count then ranks their pairings high, even when nothing links that sender to that receiver.
- Normalisation removes each group's overall level. A pairing stands out only when it has more edges than the
  sender's and the receiver's overall levels predict.

How it is computed, for a sender \(s\) and a receiver \(r\):

\[
\text{expected}_{s,r} = \frac{\text{mean edges of } s \text{ per pairing} \times \text{mean edges of } r \text{ per pairing}}{\text{mean edges per pairing, over all pairings}}
\]

\[
\text{normalised edge count}_{s,r} = \log_2 \left( \frac{\text{edges}_{s,r}}{\text{expected}_{s,r}} \right)
\]

The report labels this value "observed / expected (log2)".

- 0: as many edges as expected.
- +1: twice as many edges as expected.
- −1: half as many edges as expected.

### Dot plot

- Size: specificity, as −log10 `specificity_rank`.
- Colour: magnitude, as 1 − `magnitude_rank`.
- Faded dots: weaker evidence.
- Orange outline: a caveat. Hover over the dot for the reason.

## Replicate agreement (n of N)

Each interaction says in how many replicates it is an edge (n), out of the replicates that tested both groups (N).
An interaction found in 1 of 1 replicates is not replicated. See
[Communication › Replicate agreement](communication.md#replicate-agreement-n-of-n).

## Limits

- That two groups touch. Contact-type interactions between groups that do not touch get a caveat only when you give
  an adjacency table (`communication_adjacency`).
- That a signal is active. LIANA+ scores expression of ligand and receptor genes, not protein or signalling.

## References

Every package and method that this report uses, with versions and licences: [Citations](../citations.md). The
report's own References list names only the tools that its run used.

- LIANA+: Dimitrov D, et al. *Nat Cell Biol* 26:1613–1622 (2024).
  [doi:10.1038/s41556-024-01469-w](https://doi.org/10.1038/s41556-024-01469-w). Version 2.1.2. The log2FC method
  comes from the original LIANA paper: Dimitrov D, et al. *Nat Commun* 13:3224 (2022).
  [doi:10.1038/s41467-022-30755-0](https://doi.org/10.1038/s41467-022-30755-0)
- CellChat circle plot (emulated): Jin S, et al. *Nat Commun* 12:1088 (2021).
  [doi:10.1038/s41467-021-21246-9](https://doi.org/10.1038/s41467-021-21246-9)
- CellChatDB v2: Jin S, Plikus MV, Nie Q. *Nat Protoc* 20:180–219 (2025).
  [doi:10.1038/s41596-024-01045-4](https://doi.org/10.1038/s41596-024-01045-4)
- connectomeDB2020: Hou R, et al. *Nat Commun* 11:5011 (2020).
  [doi:10.1038/s41467-020-18873-z](https://doi.org/10.1038/s41467-020-18873-z)
- CellPhoneDB: Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R. *Nat Protoc* 15:1484–1506 (2020).
  [doi:10.1038/s41596-020-0292-x](https://doi.org/10.1038/s41596-020-0292-x)
- Connectome: Raredon MSB, et al. *Sci Rep* 12:4187 (2022).
  [doi:10.1038/s41598-022-07959-x](https://doi.org/10.1038/s41598-022-07959-x)
- NATMI: Hou R, Denisenko E, Ong HT, Ramilowski JA, Forrest ARR. *Nat Commun* 11:5011 (2020).
  [doi:10.1038/s41467-020-18873-z](https://doi.org/10.1038/s41467-020-18873-z)
- SingleCellSignalR: Cabello-Aguilar S, et al. *Nucleic Acids Res* 48:e55 (2020).
  [doi:10.1093/nar/gkaa183](https://doi.org/10.1093/nar/gkaa183)
- Robust rank aggregation: Kolde R, Laur S, Adler P, Vilo J. *Bioinformatics* 28:573–580 (2012).
  [doi:10.1093/bioinformatics/btr709](https://doi.org/10.1093/bioinformatics/btr709)
- Matplotlib: Hunter JD. *Comput Sci Eng* 9:90–95 (2007).
  [doi:10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55). Version 3.10.8
- Colours: the [UCL colour palette](https://www.ucl.ac.uk/brand-and-experience/brand/visual-guidelines/colour) (UCL
  brand guidelines), with lighter and darker shades when a plot needs more colours.

*[edge]: An interaction that passes the edge rule in one replicate
*[edges]: Interactions that pass the edge rule in one replicate
*[pairing]: One sender group and one receiver group
*[pairings]: Sender and receiver groups, one pair at a time
*[n of N]: Replicate agreement. n = replicates where the interaction is an edge. N = replicates that tested both groups
