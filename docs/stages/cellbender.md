# CellBender

The CellBender stage calls nuclei in unfiltered count matrices. It also estimates, for each nucleus, the share of its
counts that comes from ambient RNA. The stage is optional.

What ambient RNA is in a nuclei preparation:

- It is RNA free in the suspension, which a droplet or well captures with a nucleus.
- It comes from cells and nuclei that broke during the preparation. It holds both cytoplasmic and nuclear RNA
  ([Caglayan et al. 2022](https://doi.org/10.1016/j.neuron.2022.09.010)).
- Cytoplasm that stays attached to a nucleus is a different problem. CellBender counts it as the nucleus's own RNA.
  The QC report's Damage panel tab helps to find it (for example, low *Malat1* or high ER chaperone genes).

**The counts stay raw.** The stage keeps the called nuclei and records the estimates. It does not use CellBender's
corrected counts.

## Tools used

This stage would not be possible without CellBender. Please cite it when you use the results
([Citations](../citations.md)).

| Package | What it does here | Version | Licence |
|---|---|---|---|
| [CellBender](https://github.com/broadinstitute/CellBender) | calls nuclei and estimates the ambient share of each barcode | 0.3.2 | BSD-3-Clause |

The stage also uses [anndata](https://anndata.readthedocs.io) 0.12.10, [h5py](https://www.h5py.org) 3.15.1,
[NumPy](https://numpy.org) and [pandas](https://pandas.pydata.org) to read and write the files. Each report's
Provenance tab gives the versions of your run.

## Use cases

| Your input | Use |
|---|---|
| already cell-called, for example Parse `DGE_filtered` or 10x `filtered_feature_bc_matrix` | leave out `cellbender` and `cellbender_h5` |
| unfiltered, and you have an NVIDIA GPU | `cellbender: auto`, or a CSV of settings per batch |
| unfiltered, and you ran CellBender elsewhere | `cellbender_h5: <folder>` |

Without CellBender, the QC report has no CellBender tab and no ambient RNA flag.

## Process

1. List the batches (the samplesheet's `batch` column).
2. Split the AnnData into one file per batch.
3. Run `cellbender remove-background` on each batch, on a GPU.
4. Join the results: add `cell_probability` and `background_fraction` to each barcode. Keep the barcodes with a cell
   probability above 0.5 (`cellbender_min_probability`).

With `cellbender_h5`, steps 2 and 3 do not run. The stage reads the h5 files from the folder.

## Running the stage

**Run CellBender in the pipeline**

1. Make sure the machine or cluster profile has a GPU (see [Running on a cluster](../hpc.md)).
2. Set `cellbender: auto` in the params file. CellBender then estimates the expected cells and the droplets itself.
3. If the estimates are wrong for a batch, give a CSV instead (below).

The setup gets the CellBender image with the other images (see [Install](../install.md)).

**Use CellBender outputs from elsewhere**

1. Put one `cellbender_<batch>.h5` per batch in a folder. Optional: `cellbender_<batch>_metrics.csv` and
   `cellbender_<batch>.log`.
2. Set `cellbender_h5: <folder>`. No GPU and no CellBender image are needed.

The reports give the CellBender version that made the files:

1. `cellbender_version`, when you set it. It wins over the log files.
2. Else, the version in the `.log` files (CellBender's line `CellBender <version>`).
3. Else, the reports say "not in input".

File names may hold only letters, digits and `_ . + -`.

## The settings CSV

One row per batch. A batch without a row, or a blank value, uses CellBender's own estimate.

```csv
batch,total_droplets_included,expected_cells
plate1,20000,10000
plate2,30000,15000
```

- Values must be whole numbers.
- Rows for batches not in the data are ignored.

## The input AnnData

The stage reads the samplesheet's AnnData (or the `adata` setting). Before any task runs, the pipeline checks that
the file holds these parts:

| Part | Needs |
|---|---|
| `X` | raw counts of every barcode, not cell-called |
| obs | the `batch` and `sample` columns, and the reads, transcripts and genes columns (`outliers_metrics`) |
| genes | mitochondrial genes found by the species file. rRNA genes while the rRNA rule is on. |

## Outputs

| File | What |
|---|---|
| `cellbender/anndatas/adata_cellbender.h5ad` | the called nuclei, raw counts, with `cell_probability` and `background_fraction` in obs and the record in `uns['cellbender']` |
| `cellbender/outputs/cellbender_<batch>.h5`, `..._metrics.csv` | CellBender's own outputs (only when the pipeline ran CellBender) |
| `cellbender/reports/cellbender_<batch>_report.html`, `.log` | CellBender's own report and log (same) |

### Running the stage again

A new run with the same `outdir` stops at launch unless you add `-resume` or set `overwrite: true`. See
[Running again into the same folder](index.md#running-again-into-the-same-folder).

## Settings

| Setting | Default | Meaning |
|---|---|---|
| `cellbender` | none | `auto`, or a CSV of settings per batch |
| `cellbender_h5` | none | folder of CellBender outputs from elsewhere |
| `cellbender_version` | none (then read from the `.log` files) | with `cellbender_h5`: the CellBender version, for the reports. It wins over the `.log` files |
| `cellbender_min_probability` | 0.5 | barcodes with a cell probability above this are kept |
| `cellbender_epochs` | 150 | training epochs |
| `cellbender_learning_rate` | 5e-05 | learning rate |
| `cellbender_fpr` | 0.01 | target false positive rate |

## Resources

One task per batch, label `process_gpu`: 4 cores, 32 GB, 12 h, one GPU. The generic `slurm` profile does not ask
for a GPU: add the request for your cluster in a `-c` config (see [Running on a cluster](../hpc.md)).

## References

Every package that this stage uses, with versions and licences: [Citations](../citations.md).


- Ambient RNA of nuclear and non-nuclear origin in single-nucleus data: Caglayan E, Liu Y, Konopka G. *Neuron*
  110:4043–4056 (2022). [doi:10.1016/j.neuron.2022.09.010](https://doi.org/10.1016/j.neuron.2022.09.010)

- CellBender: Fleming SJ, et al. Unsupervised removal of systematic background noise from droplet-based single-cell
  experiments using CellBender. *Nat Methods* 20:1323–1335 (2023).
  [doi:10.1038/s41592-023-01943-7](https://doi.org/10.1038/s41592-023-01943-7). Version 0.3.2.
