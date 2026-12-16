# scstages

**Authors:** [Rachel Honeyghan-Williams](https://profiles.ucl.ac.uk/94388-rachel-honeyghanwilliams) (developer, contact) · Marcela Lipovsek (principal investigator) · [Lipovsek Lab](https://www.lipovsek-lab.org/), [UCL Ear Institute](https://www.ucl.ac.uk/ear)

scstages is a modular Nextflow pipeline for single-nucleus RNA-seq. It takes raw counts in one AnnData file. It gives
you quality-controlled nuclei, tested clusters and gene expression programmes. After you assign the cell types, it
also gives cell–cell communication.

!!! note "Built for single-nucleus data"
    The pipeline is built and tested for single-nucleus RNA-seq. Single-cell data needs different QC limits, for
    example a higher mitochondrial cap. See [Outliers](stages/outliers.md#single-cell-data).

## The stages

```mermaid
flowchart LR
  cb["cellbender<br/>(optional)"] --> qc --> doublets --> outliers --> clusters --> programmes
  programmes -. "manual cell type<br/>annotation" .-> communication
```

| Stage | What it does | Main output |
|---|---|---|
| [CellBender](stages/cellbender.md) (optional) | Calls nuclei in unfiltered matrices and estimates ambient RNA | called cells |
| [QC](stages/qc.md) | Removes nuclei with very few genes, computes QC metrics, makes QC clusters | QC AnnData |
| [Doublets](stages/doublets.md) | Calls doublets in each batch | doublet calls |
| [Outliers](stages/outliers.md) | Flags outlier nuclei in each QC cluster | pass / fail flags, [QC report](stages/qc-report.md) |
| [Clusters](stages/clusters.md) | Finds the clusters that the counts support, and their marker genes | clusters AnnData, clusters report |
| [Programmes](stages/programmes.md) | Finds gene expression programmes with [cNMF](https://github.com/dylkot/cNMF) ([Kotliar et al. 2019](https://doi.org/10.7554/eLife.43803)) and describes them | programmes AnnData, programmes report |
| [Communication](stages/communication.md) | Ligand–receptor analysis between labelled groups (LIANA+) | communication report |

## Starting at any stage

Each stage reads one AnnData file and writes one (one per scope when you set subsets). You can start at any stage with
an AnnData from an earlier run, or one that you made yourself. Before any task runs, the pipeline checks that the file
has what the stage needs. It lists every missing part in one message.

## Stopping point

Without cell-type labels, the pipeline stops after the programmes stage, because the next stage needs manual cell
type annotation. You assign the cell types, then run the communication stage. With `labels` set, a run goes on to
the communication stage. See [Your own labels](your-data.md#5-your-own-labels).

## Getting started

| You want to | Read |
|---|---|
| The commands only: set up and test | [Quickstart](quickstart.md) |
| Install the pipeline | [Install](install.md) |
| Check your setup on the test data | [First run](first-run.md) |
| Run your own data | [Your data](your-data.md) |
| Run on a Slurm cluster | [Running on a cluster](hpc.md) |
| Look up a setting | [Settings](reference/settings.md) |
| Write a methods section | the stage pages, then [Citations](citations.md) |

!!! note "Built for single-nucleus data"
    The pipeline is built and tested for single-nucleus RNA-seq. Single-cell data needs different QC limits, for
    example a higher mitochondrial cap. See [Outliers](stages/outliers.md#single-cell-data).

## Built on open-source tools

This pipeline would not be possible without the open-source packages it is built on:
[CellBender](https://github.com/broadinstitute/CellBender) ([paper](https://doi.org/10.1038/s41592-023-01943-7)),
[Scanpy](https://scanpy.readthedocs.io) ([paper](https://doi.org/10.1186/s13059-017-1382-0)),
[anndata](https://anndata.readthedocs.io) ([paper](https://doi.org/10.21105/joss.04371)),
[TopOMetry](https://github.com/davisidarta/topometry) ([paper](https://doi.org/10.7554/eLife.100361)),
[Leiden](https://github.com/vtraag/leidenalg) ([paper](https://doi.org/10.1038/s41598-019-41695-z)),
[igraph](https://python.igraph.org) ([Zenodo](https://doi.org/10.5281/zenodo.3630268)),
[scDblFinder](https://bioconductor.org/packages/scDblFinder) ([paper](https://doi.org/10.12688/f1000research.73600.2)),
[vaeda](https://github.com/kostkalab/vaeda) ([paper](https://doi.org/10.1093/bioinformatics/btac720)),
[edgeR](https://bioconductor.org/packages/edgeR) ([paper](https://doi.org/10.1093/nar/gkaf018)),
[limma](https://bioconductor.org/packages/limma) ([paper](https://doi.org/10.1093/nar/gkv007)),
[cNMF](https://github.com/dylkot/cNMF) ([paper](https://doi.org/10.7554/eLife.43803)),
[decoupler](https://decoupler.readthedocs.io) ([paper](https://doi.org/10.1093/bioadv/vbac016)) and
[LIANA+](https://liana-py.readthedocs.io) ([paper](https://doi.org/10.1038/s41556-024-01469-w)). Each stage page
names the packages it uses, under **Tools used**. [Citations](citations.md) lists every package and method, with
version, reference and licence. Please cite them when you use the results.

## Licensing

The pipeline code has the MIT licence. The tools and data it uses keep their own licences: see
[Licences](reference/licences.md).
