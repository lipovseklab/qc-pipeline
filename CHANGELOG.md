# scstages: Changelog

All notable changes to scstages are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and version numbers follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Programmes report heatmaps: a log2 enrichment scale (the default) next to usage, to show GEPs a group uses less than average.

### Changed

- The reference to cite scstages is now "scstages: a modular Nextflow pipeline for single-nucleus RNA-seq"
  ([Citations](https://lipovseklab.github.io/scstages/citations/)).
- Report Methods tabs give each rule's numbers from the run's record.
- k rule: the largest `programmes_k_rule_reproducibility` (default 0.9) gives k. The others are shown for information. Same k as before.
- Clusters merge tests run one start resolution at a time and stop at the start resolution. `clusters_resolutions` holds at most 4 values. Same clusters.
- Clusters merge tests run glmTreat only, which is faster. `merge_tests.csv.gz` no longer has `de_qlf_lfc`. Same merges.
- `clusters_test` and the cluster DGE tasks get 24 h (was 6 h), for large data sets.
- Cluster DGEs run in chunks of `clusters_dge_chunk_size` contrasts (new setting, default 50), one task each. Same results.

### Fixed

- scDblFinder reference: the year is 2022 (the cited version 2 of the article).

## [2.0.0] - 2026-12-16

scstages 2.0.0 rebuilds the pipeline as a chain of stages: each reads one AnnData, writes one, and makes a report.

### Added

- Stages from CellBender to cell–cell communication; a run can start and stop at any stage
  ([Stages](https://lipovseklab.github.io/scstages/stages/)).
- An input check that lists every problem with the input before the run starts.
- Clusters stage: clusters tested by count splitting, with cluster DGEs and GO sets
  ([Clusters](https://lipovseklab.github.io/scstages/stages/clusters/)).
- Programmes stage: gene expression programmes (cNMF) with a rule to choose k
  ([Programmes](https://lipovseklab.github.io/scstages/stages/programmes/)).
- Communication stage: ligand–receptor analysis (LIANA+) per replicate
  ([Communication](https://lipovseklab.github.io/scstages/stages/communication/)).
- Tests and summaries by replicate, with a warning when there are too few replicates
  ([Replicates](https://lipovseklab.github.io/scstages/concepts/replicates/)).
- Subsets: the later stages run on parts of the data as well as on all of it.
- One self-contained HTML report per stage, with methods, provenance, references and tables to download.
- A pass, fail or not-tested flag per nucleus for every QC rule.
- One command that sets up the images and the reference files
  ([Install](https://lipovseklab.github.io/scstages/install/)).
- A run stops if its output folder holds an earlier run, unless you resume or set `overwrite`.
- Checksums of the reference files in the provenance record, and a warning when `-resume` runs other code.
- Profiles for Slurm and UCL Myriad.
- A documentation site (<https://lipovseklab.github.io/scstages/>).
- A citation file and a "How to cite" section.

### Changed

- **Breaking:** v1 run files and settings no longer work; see
  [Your data](https://lipovseklab.github.io/scstages/your-data/).
- The repository is renamed from `qc-pipeline` to `scstages`, and the images move to `ghcr.io/lipovseklab/scstages`.
- Outliers are flagged, not removed; the later stages use only the nuclei that pass QC.
- The outlier rule tests reads first, then genes, with fixed limits on reads, mitochondrial and rRNA fractions
  ([Outliers](https://lipovseklab.github.io/scstages/stages/outliers/)).
- Doublet calling is its own stage.
- One smaller image per stage, built from locked package lists, with the package licences.
- vaeda's doublet calls are reproducible.

### Removed

- The cell-typing step: label the clusters yourself, then start at the communication stage.
- The PNG plots and summary tables that the reports replace.
- The 1.x images `cnmf-analysis`, `clustree` and `r-clustering`.

## [1.2.0] - 2026-12-08

### Added

- A cluster tab and a programme tab in the analysis report.
- An optional step that tests the clusters by count splitting.
- Checks before a run: missing images and problems in the input AnnData.
- Settings for the mitochondrial outlier rule.
- A getting-started guide.
- Downloads of the lab's images.

### Changed

- scDblFinder is the only doublet caller by default.
- The cell-type file is optional.
- Every nucleus above 1% mitochondrial reads is an outlier (was 5%).
- On UCL Myriad, every job asks for at least 2 cores.

### Removed

- scSHC cluster stability: count splitting replaces it.

### Fixed

- Barcodes that look like numbers stay text, and per-nucleus tables are matched by barcode.
- The outlier plots always show outliers in red.
- Each run into a shared output folder keeps its own provenance record.

## [1.1.0] - 2026-12-03

### Added

- The cNMF analysis takes your own cluster labels from a CSV.

### Removed

- The usage refit check after the cNMF consensus, which is no longer needed.

## [1.0.0] - 2026-12-02

### Added

- cNMF in the main pipeline, from the same run file as QC.
- cNMF subsets by several columns and values.
- A gene membership rule for each programme, PROGENy pathways and enrichment tables.
- An interactive analysis report, SuperPlots, gene heatmaps and a marker dot plot.
- A provenance record for every run; a run stops on uncommitted code.
- CI: lint, stub tests and Python tests.

### Changed

- Usage heatmaps show the mean usage on a fixed 0–1 scale.
- The smallest group that is summarised is 20 cells.
- Enrichment uses adjusted p-values.
- Figures use UCL colours and keep the colours stored in the AnnData.
- Outputs are written with plain strings, so anndata reads and writes them with its default settings.
- The UCL Myriad profile uses the new Slurm system.
- vaeda runs on the CPU.
- The pipeline follows the nf-core folder layout.

### Removed

- The old cNMF scripts and unused helper scripts.

### Fixed

- cNMF usages were wrong when gene names had pandas' nullable string type.
- Colour limits of the projection panels, age colours, and the QC cluster plots of spectral spaces.
- CellBender on UCL Myriad ran out of temporary space.
- Relative paths and misspelt settings in the run file.
- TopOMetry failed on small subsets.

[unreleased]: https://github.com/lipovseklab/scstages/compare/v2.0.0...HEAD
[2.0.0]: https://github.com/lipovseklab/scstages/compare/v1.2.0...v2.0.0
[1.2.0]: https://github.com/lipovseklab/scstages/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/lipovseklab/scstages/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/lipovseklab/scstages/releases/tag/v1.0.0
