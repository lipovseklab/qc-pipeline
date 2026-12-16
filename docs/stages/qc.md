# Quality control

The qc stage computes QC metrics, removes nuclei with very few genes, and makes the QC clusters. The doublets and
outliers stages then work within those clusters.

## Tools used

This stage would not be possible without the packages below. Please cite them when you use the results
([Citations](../citations.md)).

| Package | What it does here | Version | Licence |
|---|---|---|---|
| [Scanpy](https://scanpy.readthedocs.io) | the minimal filter, normalisation, neighbours | 1.12.5 | BSD-3-Clause |
| [TopOMetry](https://github.com/davisidarta/topometry) | the bases, graphs, maps and their scores; intrinsic dimension | 1.0.2 | MIT |
| [leidenalg](https://github.com/vtraag/leidenalg), [python-igraph](https://python.igraph.org) | Leiden clusters | 0.10.2, 0.11.9 | GPL-3.0+, GPL-2.0+ |
| [hnswlib](https://github.com/nmslib/hnswlib) | nearest neighbours for TopOMetry | 0.8.0 | Apache-2.0 |
| [PaCMAP](https://github.com/YingfanWang/PaCMAP), [UMAP](https://umap-learn.readthedocs.io) | 2-D maps | 0.9.1, 0.5.12 | Apache-2.0, BSD-3-Clause |

The stage also uses [anndata](https://anndata.readthedocs.io) 0.12.10, [scikit-learn](https://scikit-learn.org) 1.8.0
(PCA baseline and scores), [NumPy](https://numpy.org) 2.4.2, [pandas](https://pandas.pydata.org) 2.3.3 and
[SciPy](https://scipy.org) 1.17.1. Each report's Provenance tab gives the versions of your run.

## Process

1. **Metrics.** For each gene set of the species file, the share of each nucleus's counts: `pct_mito`, `pct_rrna`,
   `pct_ribo`, `pct_hemo` (mouse and human). The outlier rule uses `pct_mito` and `pct_rrna`. `pct_ribo` and
   `pct_hemo` are only stored in the AnnData: no report shows them and no rule uses them. Also the damage panel: a few genes that mark damaged nuclei or
   cytoplasm carry-over, as % of counts. The QC report shows them on its Damage panel tab. They remove no nuclei.
2. **Minimal filter.** Remove nuclei with fewer than 200 genes (`qc_min_genes`). Then remove genes found in fewer
   than 3 nuclei (`qc_min_cells_per_gene`). **This is the only step of the pipeline that removes nuclei.**
3. **TopOMetry.** Normalise, find highly variable genes, and build several representations of the data (bases) and
   2-D maps. Also build a PCA basis as a baseline. Score how well each basis and each map keeps the data's shape
   (PF1, PJS, SP). With `qc_basis: auto`, pick the basis and the map together: each map is paired with the basis it
   is made from, a pair scores the mean of the two means, and the best pair wins. PCA and its UMAP are one of the
   pairs, so `auto` picks them when they score best.
4. **QC clusters.** Leiden clusters on the basis's graph at each of `qc_resolutions`. The clusters at `qc_resolution`
   (0.4) become `cluster_qc`.

## Glossary

| Word | Meaning |
|---|---|
| basis | a reduced representation of the data (fewer dimensions than genes), from which the graph is built |
| graph | each nucleus linked to its nearest neighbours in the basis |
| Leiden | a method that finds groups (clusters) of densely linked nuclei in the graph |
| resolution | a Leiden setting: higher gives more, smaller clusters |
| intrinsic dimension | an estimate of how many dimensions the data really has. TopOMetry uses it to set the basis size |

## Choosing the QC cluster resolution

The outlier limits come from each QC cluster separately.

- Each cluster should hold one cell type. Cell types with different depths in one cluster give wrong limits.
- Clusters should not be very small. A limit from a few nuclei is not reliable. Clusters with fewer than 10 singlets
  get no cluster-specific reads or genes limits (`outliers_min_nuclei`). Their nuclei still get the fixed limits:
  the 75,000-read cap, the mitochondrial and rRNA caps, and the 200-gene minimal filter.
- A cell type split over a few large clusters is fine.

The QC report's **Clusters › Across resolutions** tab shows how clusters split as the resolution goes up. To use
another resolution, set `qc_resolution` (it must be one of `qc_resolutions`) and run again with `-resume`.

## The input AnnData

The stage reads the samplesheet's AnnData (or the `adata` setting). Before any task runs, the pipeline checks that
the file holds these parts:

| Part | Needs |
|---|---|
| `X` | raw counts (whole numbers) of cell-called nuclei |
| obs | the `batch` and `sample` columns, and reads, transcripts and genes per nucleus (`outliers_metrics`, default `mread_count`, `tscp_count`, `gene_count`) |
| genes | unique names. Mitochondrial genes found by the species file. rRNA genes while the rRNA rule is on. |

If your gene names are IDs, give the symbols column as `gene_symbols` in the samplesheet. With `genes_gtf`, the
species gene sets also match genes by chromosome and biotype.

## Outputs

| File | What |
|---|---|
| `qc/anndatas/adata_qc.h5ad` | the nuclei after the minimal filter, with the metrics, TopOMetry results and QC clusters |
| `qc/topographs/topograph_qc.pkl` | the TopOMetry object, to reuse in Python |

The QC report comes after the outliers stage: see [QC report](qc-report.md).

### Columns added

- obs:
    - one `pct_<gene set>` per gene set of the species file (`pct_mito`, `pct_rrna`, `pct_ribo`, `pct_hemo`)
    - `cluster_qc`
    - one `cluster_qc_res<resolution>` per resolution (for example `cluster_qc_res0.4`)
- var: `highly_variable_qc`.
- obsm: `X_basis_qc`, `X_projection_qc`, one `X_<map>_qc` per 2-D map, and `qc_damage_panel`.
- obsp: `connectivities_qc`.
- uns: `uns['qc']`, the stage's record.

Every column: [Columns](../reference/columns.md).


## Options

You can change these options to suit your data.

| Setting | Default | Change it when |
|---|---|---|
| `qc_resolution` | 0.4 | QC clusters mix cell types (higher) or are very small (lower) |
| `qc_min_genes` | 200 | your platform or tissue gives fewer genes per nucleus |
| `outliers_metrics` | Parse column names | your platform names the reads, transcripts and genes columns differently |
| `species`, `genes_gtf` | `mouse`, none | other species; gene names that the name rules do not find |

The mitochondrial and rRNA caps (`outliers_mito_max`, default 1%, and `outliers_rrna_max`, default 3%) belong to the
outliers stage: see [Outliers](outliers.md).

`qc_n_neighbors`, `qc_id_*`, `qc_pca_*`, `qc_n_hvgs`, `qc_projections` and `qc_leiden` also apply to the clusters
stage. All settings: [Settings](../reference/settings.md#qc).

## Repeatability

TopOMetry builds its neighbour index (hnswlib) on all cores. The order in which the threads add the nuclei changes
the index. So the graph and the clusters can differ a little between runs with the same settings and seed.

- On the test data, two runs gave a cluster ARI of 0.84 to 1.0 across the resolutions, and 1.0 at the chosen
  resolution.
- With `qc_n_jobs: 1`, TopOMetry builds the neighbour index on one core, so the QC graph is expected to be the same
  between runs. This is not tested. On large datasets it is orders of magnitude slower, so it is not recommended.
  It applies to the QC stage only: the clusters stage always uses all its cores.
- The 2-D maps can also move a little between runs. They are for display only.

## References

Every package that this stage uses, with versions and licences: [Citations](../citations.md).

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
- hnswlib: Malkov YA, Yashunin DA. *IEEE Trans Pattern Anal Mach Intell* 42:824–836 (2020).
  [doi:10.1109/TPAMI.2018.2889473](https://doi.org/10.1109/TPAMI.2018.2889473). Version 0.8.0
- PaCMAP: Wang Y, Huang H, Rudin C, Shaposhnik Y. *J Mach Learn Res* 22:201 (2021).
  [jmlr.org/papers/v22/20-1061](https://jmlr.org/papers/v22/20-1061.html). Version 0.9.1
- UMAP: McInnes L, Healy J, Melville J. arXiv:1802.03426 (2018).
  [doi:10.48550/arXiv.1802.03426](https://doi.org/10.48550/arXiv.1802.03426). Version 0.5.12
