# qc-pipeline

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.1.0-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.1.0)

**New to the pipeline? Start with [docs/getting-started.md](docs/getting-started.md).** It takes you from a new
account to a first real run.

This pipeline does quality control of mouse single-nucleus RNA-seq data, then finds gene expression programs with
cNMF:

1. Cell calling (CellBender), doublet detection (scDblFinder, or vaeda as an option) and a minimal filter
2. Dimensionality reduction (TopOMetry) and clustering (Leiden, with clustree)
3. Outlier removal
4. Gene expression programs (cNMF) in the annotated data

The layout follows nf-core conventions (`main.nf`, `workflows/`, `modules/local/<name>/main.nf`, `conf/`,
`nextflow_schema.json`). Nobody has run `nf-core pipelines lint` on it yet.

## Documentation

| page | read it when |
|---|---|
| [docs/getting-started.md](docs/getting-started.md) | you use the pipeline for the first time |
| [docs/clusters.md](docs/clusters.md) | you check clusters by count splitting (step `cluster_checks`) |
| [docs/cnmf.md](docs/cnmf.md) | you run the cNMF steps |
| [docs/cnmf-reference.md](docs/cnmf-reference.md) | you look up a cNMF setting or output |
| [docs/conventions.md](docs/conventions.md) | you write a methods section, or want to know why the analysis does something |
| This README | you look up a QC setting, a profile or the tests |

## Running

1. Copy an example: `cp examples/outliers.yaml run.yaml` (or `qc.yaml`, `all.yaml`, `cnmf.yaml`).
2. Edit `step`, `outdir` and the dataset entry. Remove the `container_dir` line if your profile sets it (for example
   `ucl_myriad`), or set it to the absolute path of your image folder. Write only the settings that are different
   from the defaults. For step `analysis`, also set `gmt`, `collectri` and `progeny` to the reference files (see
   [docs/cnmf.md](docs/cnmf.md#reference-files-for-step-analysis)).
3. Run the pipeline:
   ```bash
   nextflow run lipovseklab/qc-pipeline -r <version> -profile ucl_myriad -params-file run.yaml
   ```

Always give `-r` with the newest release from the [tags page](https://github.com/lipovseklab/qc-pipeline/tags).
Without `-r`, Nextflow runs the copy that it downloaded the first time.

### Steps

QC steps:

| step | what it does | input `adata` |
|---|---|---|
| `qc` | cell calling (optional) → QC plots and statistics → minimal filter → TopOMetry → clustering → doublets | raw or cell-called adata |
| `outliers` | outlier removal per cluster (MAD) → QC plots → filtering summary → TopOMetry → clustering | `qc/anndatas/adata_doublets.h5ad` from a qc run |
| `all` | `qc`, then `outliers` on its output | raw or cell-called adata |

cNMF steps (see [docs/cnmf.md](docs/cnmf.md)):

| step | what it does | input `adata` |
|---|---|---|
| `cluster` | optional, before `cnmf`: subset → TopOMetry → clusterings and clustree. Use it to choose clusters and the range of k | annotated adata (raw counts) |
| `cluster_checks` | optional, after `cluster`: count-split cluster checks and cluster DGEs (see [docs/clusters.md](docs/clusters.md)). Needs `replicate` | the same as `cluster`, same outdir |
| `cnmf` | cNMF for each subset: subset → TopOMetry (HVGs) → prepare → factorize → combine, and the k selection plot | annotated adata (raw counts). It uses the output of step `cluster` |
| `consensus` | cNMF consensus for the chosen k | the same as `cnmf`, same outdir |
| `analysis` | GEP analysis: usages, top genes, enrichment, DGE and figures | the same as `cnmf`, same outdir |

The outputs go to `<outdir>/qc/`, `<outdir>/outliers/` and `<outdir>/cnmf/<subset>/`.

### The run file (instead of a samplesheet)

There is no samplesheet. `run.yaml` holds what a samplesheet would hold:

- One entry under `datasets`, with the input `adata` and its columns (`batch`, `sample`)
- The settings of the step
- For the cNMF steps: the `cnmf:` block with the subsets. Each subset is one cNMF run

```yaml
datasets:
  - name: atlas
    adata: /path/to/annotated.h5ad
    cnmf:
      column: ctype
      k: [20, 30, 40]
      subsets:
        - value: HC                  # cells with ctype == HC
        - name: late_stroma          # cells that match every column (any of the listed values)
          where:
            timepoint: [day7, day14]
            tissue: stroma
        - {}                         # the whole dataset
```

Use the same file for every cNMF step of an analysis. Change only `step`, and add each choice when you make it (`k`,
`selected_k`, `threshold`, `clusters`). The file then records the whole analysis.

From step `qc` to step `outliers`, also change `adata` to `<qc outdir>/qc/anndatas/adata_doublets.h5ad`, and add
`clusters` and `qc_stats` (see [Dataset settings](#dataset-settings)). Step `all` does this for you.

The pipeline checks the run file before it starts. These stop the run with a message that says what to correct:

- A setting with a spelling mistake
- A value of the wrong type (`skip_cellbender: "yes"`)
- A required setting that is missing
- An input file that does not exist
- A container image that the step needs and that is not in `container_dir`

Then the first task checks the input AnnData (`bin/check_contract.py`), before any other task reads it. It lists every
problem at once in the error message. When the check passes, what it found is in `pipeline_info/contract_check_<stage>.txt`.
It checks:

- Barcodes (`obs_names`) or gene names that occur more than once
- An obs column that the step needs and that is missing or has empty values (for step `qc`: the batch and sample
  columns, `tscp_count`, `mread_count`, `gene_count`)
- Counts that are not raw: negative, not whole numbers, or not finite
- No mitochondrial genes (names that start with `mt-`), for steps `qc` and `outliers`

Steps `qc`, `outliers`, `cluster` and `cnmf` have this check. Steps `consensus`, `analysis` and `cluster_checks` read
the pipeline's own outputs, so they have no input check, and neither has a `cnmf` run that only reuses what step
`cluster` published. Step `all` checks the input of `qc`; the outlier step then reads what `qc` wrote.

A run that is not from a release tag (for example from a branch) gives a warning. Use a release for results that
you keep.

### Provenance: every result has a commit

- **The pipeline stops if its code has uncommitted changes.** Thus you can always trace results to the exact code.
  A run from GitHub with `-r <tag>` always passes. For a test run from a changed local copy, add `--allow_dirty true`.
- **Each run writes `<outdir>/pipeline_info/provenance.json`.** It records:
  - The commit, the tag (`git describe`), and the changed files (with `--allow_dirty`)
  - The run name, session ID, command line, profile and Nextflow version
  - The dataset settings after defaults, and all parameters
  - The final status
  - The sha256 of each container image in `container_dir`. The pipeline caches it next to the image as
    `<image>.sif.sha256`
- **Each run also keeps its own copy**, `provenance_<date-time>_<step>.json`. `provenance.json` always describes
  the newest run into the outdir. The copies have the same names as the execution trace, report and timeline files.
  Thus steps that run into the same outdir one after another (for example `cnmf`, `consensus`, `analysis`) each keep
  their record. `run.record` in the JSON names the copy.

## Dataset settings

Write one entry under `datasets:`. The pipeline runs one dataset per run.

For all steps:

| setting | default | what |
|---|---|---|
| `name` | — | a short name for the output file names (`alldata`) |
| `adata` | — | the input AnnData (see [Steps](#steps)) |
| `batch` | `plate` | the obs column with the batch |
| `sample` | `sample` | the obs column that colours the QC plots |

For steps `qc` and `all`:

| setting | default | what |
|---|---|---|
| `celltype_csv` | — | optional: a marker table for simple cell typing (format below). It gives each cluster a rough label in the plots |
| `doublets` | `scdblfinder` | the doublet method: `scdblfinder`, `vaeda`, or `both`. vaeda needs the `vaeda` image: `setup-containers.sh vaeda` |
| `skip_cellbender` | `true` | `adata` is already cell-called (see below) |
| `cellbender_csv` | — | CellBender settings for each batch: `batch, total_droplets_included, expected_cells` (example: `examples/cellbender.csv`) |

For steps `outliers` and `all`:

| setting | default | what |
|---|---|---|
| `clusters` | — | the obs column with the clusters for the MADs, for example `topo_clusters_ms_res0.4` |
| `doublet_column` | `scDblFinder_calls` | the obs column with the `doublet` and `singlet` calls. With `doublets: vaeda` the default is `vaeda_calls`. `doublet_union` removes a doublet called by either method. For an outlier run on a vaeda-only QC output, set `doublets: vaeda` or this column |
| `mito_max` | `1` | remove every nucleus above this mitochondrial %. v1.1.0 and earlier used 5 |
| `mito_mad_floor` | `1` | with a higher `mito_max`: also remove nuclei more than 5 MADs above their cluster median mitochondrial %, if above this % |
| `qc_stats` | — | step `outliers` alone: the `qc/reports/stats` folder of the qc run, so that the filtering summary covers every stage |

For the cNMF steps: `cnmf`, the cNMF settings and subsets ([docs/cnmf.md](docs/cnmf.md)).

### Run-wide settings

- **`outdir`** (default `results`): the output folder.
- **`container_dir`**: the folder with the `.sif` images. The default is `<pipeline>/containers`. With
  `-profile ucl_myriad`, it is `~/Scratch/containers`.

**Container images.** The images are not in git. Download them once with `bin/helpers/setup-containers.sh`, in a
clone of this repository:

- The script downloads the images from the lab's GitHub registry, and compares each with its sha256.
- `--build` builds them from `containers/*.def` instead.
- `--dest <folder>` puts them in a different folder, for example `--dest ~/Scratch/containers` on Myriad.

Then set `container_dir` in `run.yaml` to the **absolute** path of that folder, unless the profile already points
there. `nextflow run lipovseklab/qc-pipeline` runs its own copy of the code, which has no images.

You can also copy images to another machine. Keep their timestamps (`rsync -t` or `scp -p`) and copy the
`.sif.sha256` files too. If you do not, the first run calculates the hash of every image for `provenance.json`,
which takes a few minutes.

**Cell calling.** The default `skip_cellbender: true` needs an `adata` that is already **cell-called**. This means
that nuclei with `cell_probability < 0.5` are removed, for example by a separate CellBender run. In this mode, the
pipeline removes no empty droplets.

With `skip_cellbender: false`, `adata` must be the full unfiltered matrix, and the machine needs an NVIDIA GPU.
`run_cellbender` runs with `--cuda`, and the container gets `--nv`. vaeda runs on the CPU. On the data it was
developed with, a GPU run of vaeda ran out of GPU memory.

**`celltype_csv`** has **no header row**. Column 1 is a cell-type label. The other columns are marker gene symbols.
Rows can have different lengths (see `test/celltype_test.csv`). The pipeline ignores markers that are not in
`adata.var_names`, so check that the gene symbols agree with your gene names.

## Requirements

- [Nextflow](https://www.nextflow.io/) 25.10 or later. CI tests version 25.10.4. nf-schema 2.5.1 and workflow
  outputs need it.
- [Apptainer or Singularity](https://apptainer.org/). All processes run in prebuilt containers.

## Profiles

Profiles hold machine settings only. Dataset settings always go in `run.yaml`.

- **`test`**: a small public dataset, `test/adata_test.h5ad`. It has 600 Parse mouse lymph node nuclei and
  simulated empty droplets (CC BY 4.0, see `test/README.md`). It runs step `all`, and `nf-test` uses it.
- **`ucl_myriad`**: UCL Myriad with its new operating system and the Slurm scheduler. See [Myriad](#myriad).

### Myriad

Log in to `myriad-ng.rc.ucl.ac.uk`. The old SGE half of Myriad is closing. The images are in
`~/Scratch/containers`, unless `run.yaml` sets `container_dir`.

Run Nextflow from a login node, inside `tmux` or `screen`, so that it continues after a lost connection. Nextflow
needs Java 17 or later, and the system Java is 8. Thus load Java inside the session, because a running tmux server
keeps its old `PATH`:

```bash
tmux new -s qc
module load openjdk/21.0.3_9/gcc-12.3.0-kx7sucd
nextflow run lipovseklab/qc-pipeline -r <version> -profile ucl_myriad -params-file run.yaml
```

The address can connect you to different login nodes. Write down the name of the node (`hostname`), so that you
can return to `tmux` later.

**Resources.** CellBender jobs go to the `gpu` partition with `--gres=gpu:1,tmpfs:20G`. CellBender needs the
temporary space for its checkpoint. The other steps get memory and time from `conf/ucl_myriad.config`, sized from
earlier runs.

**2 cores or more per job.** Myriad's default QOS refuses jobs on 1 core. The profile therefore gives every job
at least 2 cores, so you do not need to set anything.

**Other account options.** If your account needs a different option, write it in a file and give the file with
`-c`. This file loads after the profile. Repeat the GPU request for CellBender in it, for example:

```
process {
    clusterOptions = '--qos=<name>'
    withName: run_cellbender { clusterOptions = '--gres=gpu:1,tmpfs:20G --qos=<name>' }
}
```

## Testing

```bash
nf-test test                                   # stub runs: qc (with and without CellBender), outliers, all,
                                               # cnmf, consensus, analysis, and the run.yaml checks
nextflow lint . -exclude nf-test.config        # syntax check (needs Nextflow >= 25.04; CI uses 25.10.4)
```

The analysis code has its own tests: `pytest tests/python` (packages: `tests/python/requirements.txt`). Stub runs
need no containers or data. CI runs both checks on every pull request (`.github/workflows/ci.yml`).

## License

Released under the standard MIT license.
