# Replicates and batches

**Pseudoreplication** is treating measurements that are not independent as if they were. In single-nucleus data,
nuclei from one animal share its genetics, its environment, and its preparation. They are not independent samples.
A test that counts each nucleus, or each technical repeat, as a replicate finds far more differences than the data
support ([Lazic 2010](https://doi.org/10.1186/1471-2202-11-5);
[Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2)). The pipeline avoids this by testing across
biological replicates, when you name them.

The samplesheet names up to three obs columns that describe where each nucleus came from: `batch`, `sample` and
`replicate`. **The `replicate` column must hold biological replicates only.**

## Biological and technical replicates

| Kind | What it is | Examples | Independent? |
|---|---|---|---|
| biological replicate | material from a different animal, donor or pool | animal 1 and animal 2, or pool A and pool B | yes |
| technical replicate | the same material measured again | one suspension split over two plates or lanes | no |

A pool is one suspension made from several animals together. A pool is one biological replicate, however many
animals it holds. Two plates loaded from the same pool are technical replicates of one biological replicate.

## The three columns

| Column | Holds | Used for |
|---|---|---|
| `batch` (required) | the processing batch: plate, library, lane | CellBender and doublets run per batch. QC plots show it. |
| `sample` (required) | the sample a nucleus came from ¹ | colours in the QC report |
| `replicate` (optional) | the biological replicate | tests and summaries in the clusters, programmes and communication stages |

1. It can be the same column as `batch` or `replicate`.

## Effect of `replicate` on each stage

| Stage | With a replicate column | Without one |
|---|---|---|
| Clusters | pseudobulk edgeR tests ¹ | nucleus-level tests: p-values underestimated ² |
| Programmes | usage per cluster × replicate | usage per cluster |
| Communication | one LIANA+ run per replicate, with replicate agreement (n of N) | one run. Every interaction is "not replicated". |

1. One sample is one cluster in one replicate. Pairs that share too few replicates are not merged.
2. The nuclei of one animal are counted as independent samples, so the p-values are reported as smaller than the
   data support. The tests are labelled `nucleus-level`.

With a replicate column, every nucleus that a stage uses must have a value. A nucleus without one stops the stage.
Empty text, `nan` and `None` count as missing.

## Common set-ups

| Your design | `batch` | `replicate` |
|---|---|---|
| One animal per sample, one plate | plate | animal |
| Each sample split over two plates (technical) | plate | sample, not plate |
| Pools of animals, one pool per condition | plate | pool |
| One sample per condition, no repeats | plate | leave empty |

**When condition and replicate are the same thing** (one replicate per condition, for example one pool per age),
cluster and condition can be confounded. A cluster found only in one replicate cannot be tested against a cluster
found only in another. See [Pair testing](count-split.md#pair-testing).

## Limits

- It does not check that `replicate` holds biological replicates. Only you know the design.
- It does not sum technical replicates for you. Name the biological replicate in `replicate`, and the pseudobulk
  samples sum every nucleus of that replicate.

## References

- Pseudoreplication: Lazic SE. *BMC Neurosci* 11:5 (2010).
  [doi:10.1186/1471-2202-11-5](https://doi.org/10.1186/1471-2202-11-5)
- False discoveries in single-cell DGE: Squair JW, et al. *Nat Commun* 12:5692 (2021).
  [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)
- Pseudoreplication in single-cell studies: Zimmerman KD, Espeland MA, Langefeld CD. *Nat Commun* 12:738 (2021).
  [doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1)
