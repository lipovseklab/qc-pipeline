# Planned updates

These changes are planned for releases after v2.0.0. They are not in the pipeline yet. The order is not fixed.

| Planned change | Details |
|---|---|
| Additional species | Species files and resource files for species other than mouse and human |
| Docker images | The images also in Docker format, for Docker or Podman. Today the images are Apptainer files |
| Cells mode | One setting that switches the QC defaults for whole-cell data, for example a higher mitochondrial cap. Today the pipeline is built and tested for nuclei only |
| Commercial-use option | One setting that uses only resource sources that allow commercial use. Today you build such a resource yourself (see [Resource files](resources.md)) |
| Ligand–receptor resource built by the pipeline | The pipeline builds the communication stage's resource file itself, once, and keeps it. Today the setup script builds it before the first run |
| Several datasets per run | A samplesheet with more than one row. Today a run takes one dataset |
| Interaction stage | A stage after communication that links ligands to the genes they change in the receiving cells, for example with NicheNet |

To ask for a change or report a problem, open an issue on
[GitHub](https://github.com/lipovseklab/scstages/issues).
