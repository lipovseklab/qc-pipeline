# Doublets

The doublets stage finds doublets: droplets or wells that hold two or more nuclei. It calls them within each batch,
because doublets can only form between nuclei that were barcoded in the same experiment.

## Tools used

This stage would not be possible without the doublet callers below. Please cite the one you use
([Citations](../citations.md)).

| Package | What it does here | Version | Licence |
|---|---|---|---|
| [scDblFinder](https://bioconductor.org/packages/scDblFinder) | doublet calls (default) | 1.24.10 | GPL-3.0 |
| [vaeda](https://github.com/kostkalab/vaeda) | doublet calls (optional) | repository commit 7b4979c | MIT |

The stage also uses [R](https://www.r-project.org) 4.5.3 and
[BiocParallel](https://bioconductor.org/packages/BiocParallel) 1.44.0 (the seeded random stream of each unit),
[anndataR](https://github.com/scverse/anndataR) 1.0.2 (reads the AnnData into R) and
[TensorFlow](https://www.tensorflow.org) 2.8.0 (runs vaeda's model). Each report's Provenance tab gives the versions
of your run.

## Process

1. Prepare the inputs: the raw counts, the unit column (the batch, or a smaller `doublets_unit`) and the highly
   variable genes. A unit with fewer than 500 nuclei gives a warning: the callers are less reliable on few nuclei.
2. Run each chosen method. Each method calls doublets within each unit. scDblFinder runs one task per unit; vaeda
   runs once, on the whole dataset.
3. Combine the calls: **a nucleus is a doublet if any method calls it.** The result is the obs column `doublet`.

The stage flags doublets. It does not remove them. The outliers stage fails every nucleus with `doublet` =
`doublet` (rule `doublet`).

## Methods

| `doublets_method` | Runs | Image |
|---|---|---|
| `scdblfinder` (default) | scDblFinder (R) | `doublets` |
| `vaeda` | vaeda (Python, on the CPU) | `vaeda` (get it by name: `setup-containers.sh --dest <dir> vaeda`) |
| `both` | both. A doublet if either calls it. | both |

## Settings

| Setting | Default | Meaning |
|---|---|---|
| `doublets_method` | `scdblfinder` | the method(s), above |
| `doublets_unit` | the batch | an obs column to call doublets within, if smaller than a batch (for example a barcode well) |
| `doublets_rate` | scDblFinder's own estimate | the expected doublet rate per unit, scDblFinder only. vaeda has no rate setting |

**Choose the unit by how the nuclei were loaded.** Nuclei can form a doublet only if they were in the same
droplet, well or lane. In split-and-pool methods, set `doublets_unit` to the first-round well column, if
each well held one sample.

**To see doublet rates per well without calling within wells**, set `report_well` to the well column. The QC report
then shows % doublets per well as a plate grid. The calls do not change.

**Unit values must be unique across batches.** The stage calls doublets on all batches together, and groups nuclei by
the unit value only. Two batches with the same well names (for example `A1`) are pooled into one unit. If well names
repeat across batches, add a column that joins batch and well (for example `plate1_A1`) and name that column.

## Running the stage again

To call doublets again on a saved QC AnnData, for example with another method:

```yaml
start: doublets
doublets_method: both
```

The stage drops the old calls first. TopOMetry does not run again.

## The input AnnData

When you start here, the AnnData must have, besides everything in the QC page's
[input table](qc.md#the-input-anndata):

- `pct_mito` (and `pct_rrna` while the rRNA rule is on), and the QC clusters (`cluster_qc`, or `outliers_clusters`)
- `X_projection_qc` in obsm and `highly_variable_qc` in var
- the `doublets_unit` column, if set.

These are what the qc stage writes.

## Outputs

| File | What |
|---|---|
| `doublets/anndatas/adata_doublets.h5ad` | the QC AnnData with the calls |
| `doublets/tables/doublets_scdblfinder.csv`, `doublets_vaeda.csv` | each method's call and score per nucleus |

Columns added: `doublet`, `doublet_scdblfinder`, `doublet_scdblfinder_score`, `doublet_vaeda`,
`doublet_vaeda_score` in obs (by method). Record: `uns['doublets']`.

## Resources

Each task asks for cores, memory and time by its label. The pipeline sets the sizes in `conf/base.config`, for every
profile.

| Task | Label | Cores | Memory | Time |
|---|---|---|---|---|
| `doublets_inputs`: the inputs | `process_low` | 2 | 24 GB | 2 h |
| `doublets_scdblfinder`: one task per unit | `process_single`, with more memory and time | 1 | 32 GB | 4 h |
| `doublets_scdblfinder_join`: the units together | `process_single` | 1 | 6 GB | 1 h |
| `doublets_vaeda`: one task, all units | `process_high` | 8 | 64 GB | 12 h |
| `doublets_combine`: the combined call | `process_low` | 2 | 24 GB | 2 h |

- scDblFinder runs one task per unit, so a task needs the memory of one unit only. The calls are the same as one run
  over all units. A task that runs out of memory or time is retried once, with twice as much.
- On a workstation (`-profile local`), no task asks for more cores or memory than the machine has.
- To change a size, add a `withName` block (one task) or a `withLabel` block (every task with that label) to a `-c`
  config. See [Task sizes](../hpc.md#task-sizes).

## References

Every package that this stage uses, with versions and licences: [Citations](../citations.md).

- scDblFinder: Germain PL, Lun A, Garcia Meixide C, Macnair W, Robinson MD. *F1000Research* 10:979 (2022).
  [doi:10.12688/f1000research.73600.2](https://doi.org/10.12688/f1000research.73600.2). Version 1.24.10
- vaeda: Schriever H, Kostka D. *Bioinformatics* 39:btac720 (2023).
  [doi:10.1093/bioinformatics/btac720](https://doi.org/10.1093/bioinformatics/btac720). Repository commit 7b4979c
