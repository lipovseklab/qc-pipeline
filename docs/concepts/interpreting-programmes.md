# Interpreting programmes

**The programmes stage does not filter programmes.** It keeps every gene expression programme (GEP) of the chosen
k, and it reports facts about each one. You judge which programmes to use.

## Tools used

This method would not be possible without the packages and methods below. Please cite them when you use the results
([Citations](../citations.md)).

| Package or method | What it does here | Version | Licence |
|---|---|---|---|
| [Marker rule](https://doi.org/10.1016/j.cell.2021.11.022) (method) | marker genes | – | – |
| [Kneedle](https://doi.org/10.1109/ICDCSW.2011.20) (method) | the clusters where each programme is active | – | – |
| [decoupler](https://decoupler.readthedocs.io) | both enrichments (ULM) | 2.3.1 | BSD-3-Clause |
| [Scanpy](https://scanpy.readthedocs.io) | scores per nucleus | 1.12.5 | BSD-3-Clause |

Versions are those in the v2.0.0 images. Each report's Provenance tab gives the versions of your run.

## Programme outputs

| Fact | What it is | How to read it |
|---|---|---|
| reproducibility | the share of the 100 cNMF runs that find the programme | near 1: stable. Low: it may not come back in another run |
| usage | how much each nucleus uses the programme ¹ | shown on maps and per cluster |
| eta² | the share of the usage variance that lies between clusters | near 1: cell identity. Near 0: a cell state or activity ² |
| active clusters | the clusters where the programme is active ³ | – |
| marker genes | genes that track usage across clusters | see below |
| programme genes | genes that track usage inside one active cluster | see below |
| enriched gene sets | pathways, GO terms and transcription factor targets | two methods, below |

1. The usages of one nucleus sum to 1.
2. Near 1, the programme follows the clusters. Near 0, it varies inside clusters.
3. Those before the knee of the sorted mean usages (Kneedle).

eta² and reproducibility are reported, not used as filters. There is no clear cut between an identity programme
and a state programme.

## Marker genes and programme genes

The stage tests the top 200 genes of each programme (by cNMF score, `programmes_membership_genes`) in two ways.

| | Marker genes | Programme genes |
|---|---|---|
| Question | which genes track usage across groups of nuclei? | which genes track usage inside one cluster? |
| Groups | clusters of at least 20 nuclei ¹ | the nuclei of one cluster where the programme is active |
| Rule | R² > 0.5 with a positive slope, and Spearman ρ > 0.5 ² | Spearman ρ > 0.2 ³ |
| Settings | `programmes_membership_r2`, `programmes_membership_rho` | `programmes_programme_rho` |
| Score per nucleus | marker score, on every nucleus | programme score, on that cluster's nuclei only |

1. Or cluster × order groups (for example cluster × age) with `programmes_order`.
2. Group-mean expression against group-mean usage.
3. Expression against usage, per nucleus. Genes with ρ < −0.2 are flagged `against`.

### Using the two lists

- The marker genes of a programme used by one cell type often overlap with the cluster's marker genes.
- For cell identity, use the cluster DGEs from the clusters stage. They are descriptive: the stage chose the merges
  on the same half B (see [Cluster DGEs are descriptive](count-split.md#cluster-dges-are-descriptive)).
- A programme that several cell types share can have few marker genes, but programme genes in each cluster where it
  is active.
- Use the programme genes to explore what a programme does within a cell type, for example through enrichment.

### Markers with few groups

A group is a cluster with at least 20 nuclei. With `programmes_order` (for example age), a group is one cluster at
one value of that column, for example cluster 3 at one age.

The marker rule fits a line through one point per group: the group's mean expression of the gene against its mean
usage of the programme. With fewer than 5 groups, R² and ρ rest on too few points:
they can be high by chance. So the stage still reports R² and ρ, but the marker rule keeps no gene, and the report
says so.

## Programme enrichment

| Enrichment | Gene values | Shows |
|---|---|---|
| by score | the programme's cNMF gene scores | what the programme is, including cell-identity genes |
| within cluster | each gene's correlation with usage inside an active cluster ¹ | what changes with the programme inside that cell type |

1. Genes in at least 5% of the cluster's nuclei.

How the enrichment is run:

- Method: decoupler's univariate linear model (ULM), in both directions. For each gene set, ULM fits the gene values
  against set membership. The score is the t-value of the slope. It is not a rank test.
- Gene sets: PROGENy pathways, GO biological process, and CollecTRI transcription factor targets, when the resource
  files are there. See [Resource files](../reference/resources.md).
- p-values are adjusted with Benjamini–Hochberg within each programme (and cluster) and collection. A set is
  significant at an adjusted p below 0.05.
- Read the enrichments as a description of the programme, not as proof.

## References

Every package and method on this page, with versions and licences: [Citations](../citations.md).

- Marker rule: Tsukahara T, et al. *Cell* 184:6326–6343 (2021).
  [doi:10.1016/j.cell.2021.11.022](https://doi.org/10.1016/j.cell.2021.11.022); Brann DH, et al. *Cell* (2026).
  [doi:10.1016/j.cell.2026.03.051](https://doi.org/10.1016/j.cell.2026.03.051)
- Kneedle: Satopää V, Albrecht J, Irwin D, Raghavan B. *ICDCSW* 166–171 (2011).
  [doi:10.1109/ICDCSW.2011.20](https://doi.org/10.1109/ICDCSW.2011.20)
- decoupler: Badia-i-Mompel P, et al. *Bioinform Adv* 2:vbac016 (2022).
  [doi:10.1093/bioadv/vbac016](https://doi.org/10.1093/bioadv/vbac016). Version 2.3.1
- Scanpy (`score_genes`): Wolf FA, Angerer P, Theis FJ. *Genome Biol* 19:15 (2018).
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0). Version 1.12.5
- PROGENy: Schubert M, et al. *Nat Commun* 9:20 (2018).
  [doi:10.1038/s41467-017-02391-6](https://doi.org/10.1038/s41467-017-02391-6)
- CollecTRI: Müller-Dott S, et al. *Nucleic Acids Res* 51:10934–10949 (2023).
  [doi:10.1093/nar/gkad841](https://doi.org/10.1093/nar/gkad841)
- Gene Ontology: The Gene Ontology Consortium. *Genetics* 224:iyad031 (2023).
  [doi:10.1093/genetics/iyad031](https://doi.org/10.1093/genetics/iyad031)

*[eta²]: The share of the usage variance that lies between clusters. Near 1: the programme follows the clusters (cell identity). Near 0: it varies inside clusters (a cell state or activity)
*[active clusters]: Clusters where the GEP is active: those before the knee of the sorted mean usages (Kneedle)
*[active cluster]: A cluster where the GEP is active: one before the knee of the sorted mean usages (Kneedle)
*[R²]: Coefficient of determination: the share of the variance in a gene's group means that GEP usage explains. 1 = a perfect straight-line fit
*[Spearman ρ]: Spearman rank correlation: how well two values rise and fall together, by rank. 1 = same order, 0 = no relation, −1 = opposite order
