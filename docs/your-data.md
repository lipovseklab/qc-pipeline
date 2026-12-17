# Your data

A run needs three files:

| File | Holds |
|---|---|
| the input AnnData (`.h5ad`) | raw counts, and obs columns with the experimental metadata |
| the samplesheet (`.csv`) | where the AnnData is, and which obs columns are the batch, sample and replicate |
| the params file (`.yaml`) | your choices: stages, settings that differ from the defaults |

The pipeline is built and tested for single-nucleus RNA-seq. For whole cells, see
[Outliers](stages/outliers.md#single-cell-data).

## 1. The input AnnData

One `.h5ad` file holds every batch of the dataset.

| Part | Holds | Notes |
|---|---|---|
| `X` | raw counts, nuclei × genes, whole numbers | integer counts: not normalised, not log-transformed |
| `obs_names` | barcodes, unique across all batches | two batches can use the same barcode. Add the batch name to each barcode |
| `var_names` | gene names, unique | gene symbols are best. See [Gene symbols or gene IDs](#gene-symbols-or-gene-ids) |
| `obs[<batch>]` | the batch, for example the plate, library or lane | required |
| `obs[<sample>]` | the sample, for example the experimental condition | required |
| `obs[<replicate>]` | the biological replicate | optional. Read [Replicates and batches](concepts/replicates.md) first. |
| reads, transcripts and genes per nucleus | three obs columns | Parse names by default (`mread_count`, `tscp_count`, `gene_count`). For other names, set `outliers_metrics`. |

Start from cell-called nuclei, or from all barcodes if the CellBender stage will call them (see
[CellBender](stages/cellbender.md)).

### Gene symbols or gene IDs

Use gene symbols (for example `Actb`) as `var_names`, and keep the IDs in a var column.

- The species file finds the mitochondrial and rRNA genes by their symbols.
- The gene sets and the ligand–receptor list use symbols.
- With gene IDs as `var_names`, give the var column with the symbols as `gene_symbols` in the samplesheet. The QC
  stages and the communication stage then use the symbols.
- The gene-set tests in the clusters and programmes stages use `var_names` only. With gene IDs, they find no genes.
- A GTF (`genes_gtf`) lets the QC stages find the mitochondrial and rRNA genes by chromosome and biotype.

### Example: Parse Evercode output

Each `split-pipe` output folder (`DGE_filtered/` or `DGE_unfiltered/`) holds the counts (`count_matrix.mtx`, or
`DGE.mtx` in older versions), `cell_metadata.csv` and `all_genes.csv`. This code joins the folders of all plates into
one file:

```python
import anndata as ad, pandas as pd, scipy.io

# 1. The split-pipe output folder of each batch (here, each plate). Keys are the batch names.
folders = {'plate1': 'path/to/plate1/all-sample/DGE_filtered',
           'plate2': 'path/to/plate2/all-sample/DGE_filtered'}

# 2. Read each folder into its own AnnData (one "part" per batch).
parts = []
for batch, d in folders.items():
    X = scipy.io.mmread(f'{d}/count_matrix.mtx').tocsr()           # DGE.mtx in older split-pipe versions
    obs = pd.read_csv(f'{d}/cell_metadata.csv', index_col='bc_wells')
    var = pd.read_csv(f'{d}/all_genes.csv').set_index('gene_id')    # gene IDs are unique, symbols are not
    if X.shape == (len(var), len(obs)):                             # must be nuclei x genes
        X = X.T.tocsr()
    a = ad.AnnData(X=X, obs=obs, var=var[['gene_name']])
    a.obs['plate'] = batch
    a.obs_names = [f'{bc}__{batch}' for bc in a.obs_names]          # unique across batches
    parts.append(a)

# 3. Check that every plate has the same genes (the same reference genome).
for batch, a in zip(folders, parts):
    if not a.var_names.equals(parts[0].var_names):
        raise ValueError(f'{batch} has other genes than the first plate: use one reference for all plates')

# 4. Join the parts into one AnnData. merge='same' keeps var['gene_name'].
adata = ad.concat(parts, merge='same')

# 5. Use gene symbols as var_names, and keep the IDs in var['gene_id'].
adata.var['gene_id'] = adata.var_names
adata.var_names = adata.var['gene_name'].astype(str)
adata.var_names_make_unique()

# 6. Save the input AnnData, at the path the samplesheet gives.
adata.write_h5ad('data/my_dataset_raw.h5ad')
```

Check the file before a run:

1. `adata.X.max()` is a whole number much larger than 1. A small decimal number means normalised data.
2. `adata.obs['plate'].value_counts()` shows every batch.
3. The mitochondrial genes are there, for example `adata.var_names.str.startswith('mt-').sum()` for mouse.

The pipeline checks all of this too, before any task runs. See
[the input check](stages/index.md#the-input-check-contract).

## 2. The samplesheet

A CSV file with one row for the dataset.

```csv
name,adata,batch,sample,replicate,gene_symbols
my_dataset,data/my_dataset_raw.h5ad,plate,sample,animal,
```

| Column | Required | Meaning |
|---|---|---|
| `name` | yes | a short name for the dataset, recorded in the provenance (letters, digits, `_ . -`) |
| `adata` | yes | the AnnData. A relative path is taken from the samplesheet's folder. No spaces or shell characters |
| `batch` | yes | the obs column with the batch (for example the plate) |
| `sample` | yes | the obs column with the sample (for example the condition) |
| `replicate` | no | the obs column with the biological replicate; empty if none |
| `gene_symbols` | no | the var column with gene symbols, if `var_names` are gene IDs; empty if not |

A run takes one dataset (one row).

## 3. The params file

A YAML file with your choices. Write only the settings that differ from the defaults. Every setting is on
[Settings](reference/settings.md).

```yaml
input: samplesheet.csv
outdir: results
container_dir: /path/to/containers
resources_dir: /path/to/resources

species: mouse
# cellbender: auto              # only for unfiltered input; see the CellBender page

# subsets:                      # clusters and programmes of parts of the data
#   - {name: neurons, column: cell_class, values: ['neuron']}

# programmes_order: age         # an ordered condition
```

Run it:

```bash
nextflow run lipovseklab/scstages -r <version> -profile <local|slurm> -params-file params.yaml
```

The pipeline checks the params file before it starts. A misspelt setting, a value of the wrong type, or a missing file
stops the run at once, with a message.

### Reuse settings across projects

Nextflow takes one params file per run. For settings that stay the same in every project (for example
`container_dir`, `resources_dir`, and `species`), put them in a config file with a `params` block:

```groovy
// lab.config
params {
    container_dir = '/path/to/containers'
    resources_dir = '/path/to/resources'
    species       = 'mouse'
}
```

Give it with `-c`, next to the project's params file:

```bash
nextflow run lipovseklab/scstages -r <version> -profile slurm -c lab.config -params-file params.yaml
```

- A setting in the params file replaces the same setting in `lab.config`.
- The provenance record holds the final value of every setting, whichever file it came from. Keep `lab.config` with
  the results too.
- Use a profile only for where the pipeline runs (executor, queue, and task sizes), not for analysis settings. See
  [Running on a cluster](hpc.md).

## 4. After the run

1. Open `qc/reports/qc_report.html`. Check the [QC report](stages/qc-report.md).
2. If needed, change a QC setting and run again with `-resume`. Finished tasks are not repeated.
3. Open the [clusters report](stages/clusters-report.md) and the
   [programmes report](stages/programmes-report.md).
4. Name the cell types, and give them to the communication stage. See
   [Your own labels](#5-your-own-labels) below.

Keep the params file, the samplesheet and `pipeline_info/` with the results. See
[Reproducibility and provenance](concepts/provenance.md).

## 5. Your own labels

The pipeline stops after the programmes stage, because the next stage needs manual cell type annotation. Read the
clustering and programmes reports first.

### Cell types

1. Name the cell types, from the clusters, their marker genes and their programmes.
2. Give the cell types in one of two ways:
    - **A column in the AnnData.** Open the programmes AnnData (`programmes/anndatas/adata_programmes.h5ad`) in a
      notebook. Add a column with the cell type of each nucleus, for example by mapping each cluster to a name. The
      column can have any name, for example `cell_type`. Save the AnnData under a new name: do not overwrite the
      pipeline's file.
    - **A CSV.** Write a CSV with two columns: `cluster,label` (one row per cluster) or `barcode,label` (one row per
      nucleus). The AnnData stays as it is.
3. Run again from the communication stage, with `labels` set to the column name or the CSV:

    ```yaml
    start: communication
    adata: my_labelled.h5ad     # the new AnnData; with a CSV, the programmes AnnData
    labels: cell_type           # or: labels: my_labels.csv
    ```

    An outdir that holds an earlier run stops the run at launch: use a new `outdir`, add `-resume`, or set
    `overwrite: true`.

### Subsets

You can also run the clusters, programmes and communication stages on a part of the data, for example some ages or
some cell types. Each part is a subset.

1. Add an obs column that marks the nuclei of the subset, for example `age` or `cell_class`. Add it to the AnnData
   that the clusters stage reads: the input AnnData, or the AnnData you start from.
2. Name each subset in the params file, with `column` and `values` (or `where`, for more than one column). See
   [Scopes and subsets](stages/index.md#scopes-and-subsets).
3. The clusters stage then clusters each subset on its own (`cluster_<subset>`).

Labels for subsets:

- A subset can have its own `labels` in its entry. A subset's own CSV names that subset's clusters
  (`cluster_<subset>`).
- A subset without its own `labels` uses the top-level `labels`. For a column, the stage first tries
  `<column>_<subset>`, then `<column>`. For a CSV, it matches the nuclei by the whole data's clusters.
- A subset that uses the top-level labels and has no labelled nuclei is skipped, with a warning.
- Nuclei without a label (empty or missing) are left out. So are labelled nuclei that failed QC (`qc_pass`).

*[batch]: A group of nuclei processed together, for example one plate, library or sequencing lane
*[sample]: One biological sample as processed, for example the experimental condition or time point
