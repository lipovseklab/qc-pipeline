# scstages

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![Docs](https://img.shields.io/badge/docs-GitHub%20Pages-blue)](https://lipovseklab.github.io/scstages/)

A modular Nextflow pipeline for single-nucleus RNA-seq, in stages:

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
(see [Licences](https://lipovseklab.github.io/scstages/reference/licences/) in the docs).

