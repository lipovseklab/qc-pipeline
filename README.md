# scstages

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![Docs](https://img.shields.io/badge/docs-GitHub%20Pages-blue)](https://lipovseklab.github.io/scstages/)

A Nextflow pipeline for single-nucleus RNA-seq, in stages:

```
cellbender (optional) → qc → doublets → outliers → clusters → programmes → (your labels) → communication
```

- One AnnData in, one AnnData out, per stage (one per scope with subsets). Start at any stage; the input is checked
  first.
- Tested clusters (count splitting), gene expression programmes (cNMF) and ligand–receptor analysis (LIANA+).
- One self-contained HTML report per stage, with methods, provenance and references.
- Built and tested for single-nucleus RNA-seq. Single-cell data needs different QC limits.

**Documentation: <https://lipovseklab.github.io/scstages/>**

Changes: [CHANGELOG.md](CHANGELOG.md) and the [release notes](https://github.com/lipovseklab/scstages/releases).

## Quick start

You need Nextflow 25.10 or later, Java 17 or later, and Apptainer.

1. Download a release and run the setup script. It gets the images and the resource files:

    ```bash
    curl -L https://github.com/lipovseklab/scstages/archive/refs/tags/v2.0.0.tar.gz | tar xz
    cd scstages-*/
    bin/helpers/setup.sh --species mouse --dest ~/scstages
    ```

2. Run the test data:

    ```bash
    nextflow run lipovseklab/scstages -r v2.0.0 -profile test,local -params-file ~/scstages/scstages.yaml
    ```

3. Open `results_test/qc/reports/qc_report.html`.

Then read [Your data](https://lipovseklab.github.io/scstages/your-data/) to run your own.

## Citing

> Honeyghan-Williams R, Lipovsek M. scstages: a modular Nextflow pipeline for single-nucleus RNA-seq. Version 2.0.0.
> Lipovsek Lab, UCL Ear Institute, University College London. <https://github.com/lipovseklab/scstages> (2026).

Please also cite the tools that your run used: see [CITATIONS.md](CITATIONS.md). [CITATION.cff](CITATION.cff) has
the same reference ("Cite this repository" on GitHub).

## Authors

- Rachel Honeyghan-Williams: developer, contact.
- Marcela Lipovsek: principal investigator.

[Lipovsek Lab](https://www.lipovsek-lab.org/), UCL Ear Institute, University College London.

Contact: Rachel Honeyghan-Williams, rachel.s.williams@ucl.ac.uk. For problems with the pipeline, please open a
[GitHub issue](https://github.com/lipovseklab/scstages/issues).

## Licences

The pipeline code has the MIT licence ([LICENSE](LICENSE)). The tools and data it uses keep their own licences
(see below).

<!-- --8<-- [start:licences] -->
| Tool or database | Version | Licence | Academic use | Commercial use | Reference | Notes |
|---|---|---|---|---|---|---|
| [Nextflow](https://www.nextflow.io) | 25.10 | Apache-2.0 | yes | yes | [doi](https://doi.org/10.1038/nbt.3820) |  |
| [nf-schema](https://github.com/nextflow-io/nf-schema) | 2.5.1 | Apache-2.0 | yes | yes | [GitHub](https://github.com/nextflow-io/nf-schema) |  |
| [Apptainer](https://apptainer.org) |  | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.1371/journal.pone.0177459) |  |
| [CellBender](https://github.com/broadinstitute/CellBender) | 0.3.2 | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.1038/s41592-023-01943-7) |  |
| [Scanpy](https://scanpy.readthedocs.io) | see each report's Provenance | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.1186/s13059-017-1382-0) |  |
| [anndata](https://anndata.readthedocs.io) | see each report's Provenance | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.21105/joss.04371) |  |
| [NumPy](https://numpy.org) | see each report's Provenance | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.1038/s41586-020-2649-2) |  |
| [pandas](https://pandas.pydata.org) | see each report's Provenance | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.25080/Majora-92bf1922-00a) |  |
| [SciPy](https://scipy.org) | see each report's Provenance | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.1038/s41592-019-0686-2) |  |
| [scikit-learn](https://scikit-learn.org) | see each report's Provenance | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.48550/arXiv.1201.0490) |  |
| [TopOMetry](https://github.com/davisidarta/topometry) | 1.0.2 | MIT | yes | yes | [doi](https://doi.org/10.7554/eLife.100361) |  |
| [cNMF](https://github.com/dylkot/cNMF) | 1.7.1 | MIT | yes | yes | [doi](https://doi.org/10.7554/eLife.43803) |  |
| [vaeda](https://github.com/kostkalab/vaeda) | commit 7b4979c | MIT | yes | yes | [doi](https://doi.org/10.1093/bioinformatics/btac720) |  |
| [Plotly](https://plotly.com/python/) | 7.2.0 | MIT | yes | yes | [website](https://plotly.com/python/) |  |
| [openpyxl](https://openpyxl.readthedocs.io) | 3.1.5 | MIT | yes | yes | [website](https://openpyxl.readthedocs.io) |  |
| [decoupler](https://decoupler.readthedocs.io) | 2.3.1 | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.1093/bioadv/vbac016) |  |
| [LIANA+](https://liana-py.readthedocs.io) | 2.1.2 | BSD-3-Clause | yes | yes | [doi](https://doi.org/10.1038/s41556-024-01469-w) |  |
| [omnipath](https://github.com/saezlab/omnipath) (Python client) | 1.0.12 | MIT | yes | yes | [doi](https://doi.org/10.15252/msb.20209923) | the resource helper (communication image) |
| [rdata](https://github.com/vnmabus/rdata) | 1.1.0 | MIT | yes | yes | [GitHub](https://github.com/vnmabus/rdata) | the resource helper (communication image) |
| [scDblFinder](https://bioconductor.org/packages/scDblFinder) | 1.24.10 | GPL-3.0 | yes | yes | [doi](https://doi.org/10.12688/f1000research.73600.2) | copyleft on distribution |
| [edgeR](https://bioconductor.org/packages/edgeR) | 4.8.2 | GPL-2.0-or-later | yes | yes | [doi](https://doi.org/10.1093/nar/gkaf018) | copyleft on distribution |
| [limma](https://bioconductor.org/packages/limma) | 3.66.0 | GPL-2.0-or-later | yes | yes | [doi](https://doi.org/10.1093/nar/gkv007) | copyleft on distribution |
| [python-igraph](https://python.igraph.org) | 0.11.9 | GPL-2.0-or-later | yes | yes | [doi](https://doi.org/10.5281/zenodo.3630268) | copyleft on distribution |
| [leidenalg](https://github.com/vtraag/leidenalg) | 0.10.2 | GPL-3.0-or-later | yes | yes | [doi](https://doi.org/10.1038/s41598-019-41695-z) | copyleft on distribution |
| [R](https://www.r-project.org) | 4.5 | GPL-2 or GPL-3 | yes | yes | [r-project.org](https://www.r-project.org) |  |
| [Gene Ontology](https://geneontology.org) ([Bader lab GMT](https://baderlab.org/GeneSets)) | release in the file name | CC BY 4.0 (GO) | yes | yes | [doi](https://doi.org/10.1093/genetics/iyad031); [doi](https://doi.org/10.1371/journal.pone.0013984) | the GMT itself states no licence: download it; do not commit it |
| [PROGENy](https://saezlab.github.io/progeny/) | via decoupler | Apache-2.0 | yes | yes | [doi](https://doi.org/10.1038/s41467-017-02391-6) |  |
| [CollecTRI](https://github.com/saezlab/CollecTRI) | via decoupler | composite (CC BY 4.0 file) | yes | partial | [doi](https://doi.org/10.1093/nar/gkad841) | one source (GEREDB, about 1 in 5 rows) is marked academic-only by OmniPath |
| [CellChatDB v2](https://github.com/jinworks/CellChat) | CellChat 2 | GPL-3.0 | yes | yes | [doi](https://doi.org/10.1038/s41596-024-01045-4) | the communication resource is a modified copy, so it is released under GPL-3.0 |
| [connectomeDB2020](https://github.com/asrhou/NATMI) | Hou et al. 2020 | CC BY 4.0 | yes | yes | [doi](https://doi.org/10.1038/s41467-020-18873-z) |  |
| [OmniPath](https://omnipathdb.org) (location labels) |  | each source keeps its own licence | yes | no, by default | [doi](https://doi.org/10.15252/msb.20209923) | by default the resource uses every source; some are CC BY-NC and one states no licence. `build_liana_resource.py --commercial-location-sources` leaves them out |
| [HCOP](https://www.genenames.org/tools/hcop/) orthologs |  | CC0 (HGNC data) | yes | yes | [doi](https://doi.org/10.1093/bib/bbab155) | for resources of other species |
| [nf-core/configs](https://github.com/nf-core/configs) `ucl_myriad` profile | – | MIT | yes | yes | [nf-core/configs](https://github.com/nf-core/configs/blob/master/conf/ucl_myriad.config) | basis of `conf/ucl_myriad.config` |
| Test data ([Parse mouse lymph node nuclei](https://www.parsebiosciences.com/datasets/performance-of-evercode-wt-in-mouse-lymph-node-nuclei/)) |  | CC BY 4.0 | yes | yes | [dataset page](https://www.parsebiosciences.com/datasets/performance-of-evercode-wt-in-mouse-lymph-node-nuclei/) | see `tests/data/README.md` |
<!-- --8<-- [end:licences] -->
