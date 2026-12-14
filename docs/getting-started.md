# Getting started

Start with step 1. Do the steps in order.

1. [One-time setup](#1-one-time-setup): about 20 minutes, most of it a 16 GB download
2. [Test the setup](#2-test-the-setup-with-the-test-data): one command, then wait for Slurm
3. [Make the input AnnData](#3-make-the-input-anndata) from your `split-pipe` output
4. [Write `run.yaml`](#4-write-runyaml): copy an example and change four lines
5. [Run each step](#5-run-each-step-and-what-to-look-at-after-it), and look at the plots after it

If something goes wrong, see [When something goes wrong](#7-when-something-goes-wrong). To keep your results
traceable, see [Keep the record](#6-keep-the-record).

The commands are for UCL Myriad (`-profile ucl_myriad`). On another Linux machine with Apptainer, do not use the
`module` line, and use your own profile.

## 1. One-time setup

Log in to `myriad-ng.rc.ucl.ac.uk`. Work inside `tmux`, so that a lost connection does not stop your work:

```bash
tmux new -s setup
module load openjdk/21.0.3_9/gcc-12.3.0-kx7sucd     # Nextflow needs Java 17 or later. The system Java is 8.
```

**Install Nextflow.** Do this once. It puts `nextflow` in `~/bin`:

```bash
mkdir -p ~/bin && cd ~/bin
curl -s https://get.nextflow.io | bash
nextflow -version                                  # must be 25.10 or later
```

If `nextflow -version` says `command not found`, `~/bin` is not on your `PATH`. Run `export PATH=$HOME/bin:$PATH`
for this session, and add the same line to `~/.bashrc` for later sessions.

**Clone the pipeline.** You need the clone for two setup scripts. The runs do not use the clone. Nextflow
downloads its own copy of the pipeline.

```bash
mkdir -p ~/Scratch && cd ~/Scratch
git clone https://github.com/lipovseklab/qc-pipeline.git
```

**Download the container images.** Every step runs in an Apptainer image. The images are not in git. Download them
once into `~/Scratch/containers`. The profile `ucl_myriad` looks for them in that folder.

```bash
cd ~/Scratch/qc-pipeline
bin/helpers/setup-containers.sh --dest ~/Scratch/containers
```

The script downloads about 16 GB:

- The lab's images, from the lab's GitHub registry. The script compares each image with its recorded sha256.
- CellBender and cNMF, from their public registries.

If the script stops, run it again. It keeps the images that are already there. With `--build`, the script builds
the lab's images from `containers/*.def` instead. A build takes an hour or more.

**Download the reference files** into one folder. The clusters, programmes and communication stages use them. The
download needs internet, so do it on a login node, once per species. The commands run inside the images that you
downloaded:

```bash
cd ~/Scratch/qc-pipeline
apptainer exec ~/Scratch/containers/programmes.sif python bin/fetch_resources.py --species mouse \
    --outdir ~/Scratch/resources
```

The ligand-receptor resource (only for the communication stage) is built, not downloaded. It takes about 4 minutes:

```bash
apptainer exec ~/Scratch/containers/communication.sif python bin/helpers/build_liana_resource.py --species mouse \
    --out ~/Scratch/resources/cellchat_connectome_mouse.csv.gz
```

Then give the folder to every run: set `resources_dir` to its full path (for example `/home/<you>/Scratch/resources`;
`~` is not allowed). A run from GitHub uses its own copy of the pipeline, which has no reference files. See
[docs/communication.md](communication.md#resource).

## 2. Test the setup with the test data

The `test` profile runs steps `qc` and `outliers` on 600 public nuclei that come with the pipeline. The test shows
that Nextflow, Slurm and the images work before you use hours on real data.

```bash
mkdir -p ~/Scratch/qc-test && cd ~/Scratch/qc-test
nextflow run lipovseklab/qc-pipeline -r <version> -profile test,ucl_myriad --outdir results_test
```

`-r` sets the pipeline version. Replace `<version>` with the newest version on the
[releases page](https://github.com/lipovseklab/qc-pipeline/tags). Always give `-r`. Without it,
Nextflow runs the copy that it downloaded the first time, which is not always the newest release.

The setup works when both of these are true:

- The run ends with `Succeeded`.
- `results_test/pipeline_info/provenance.json` contains `"status": "completed"`.

## 3. Make the input AnnData

The pipeline starts from one `.h5ad` file that holds all your batches (plates, sublibraries or runs). The file
needs these parts:

| part | contents | used for |
|---|---|---|
| `X` | **raw integer counts**, nuclei × genes | every step normalises from raw counts |
| `var_names` | unique gene symbols. Mitochondrial gene names start with `mt-` (mouse) | the mitochondrial % |
| `obs['tscp_count']`, `obs['mread_count']`, `obs['gene_count']` | transcripts, mapped reads and genes per nucleus. Parse `split-pipe` writes them in `cell_metadata.csv` | QC plots and outlier rules |
| `obs[<batch>]`, `obs[<sample>]` | the batch and the sample of each nucleus. The default column names are `plate` and `sample` | cell calling and statistics per batch. Colours in the QC plots |
| `obs_names` | unique across batches. The same barcode can occur in two batches | every step |

For Parse Evercode data, each `split-pipe` output folder (`DGE_unfiltered/` or `DGE_filtered/`) contains three
files:

- The count matrix: `DGE.mtx`, or `count_matrix.mtx` in newer versions of `split-pipe`
- `cell_metadata.csv`
- `all_genes.csv`

This code combines the folders of all plates into one file:

```python
import anndata as ad, pandas as pd, scipy.io

folders = {'plate1': 'path/to/plate1/all-sample/DGE_filtered',   # batch name -> split-pipe output folder
           'plate2': 'path/to/plate2/all-sample/DGE_filtered'}
parts = []
for batch, d in folders.items():
    X = scipy.io.mmread(f'{d}/DGE.mtx').tocsr()                      # or count_matrix.mtx
    obs = pd.read_csv(f'{d}/cell_metadata.csv', index_col='bc_wells')
    var = pd.read_csv(f'{d}/all_genes.csv').set_index('gene_id')     # gene IDs are unique, symbols are not
    if X.shape == (len(var), len(obs)):                              # must be nuclei x genes
        X = X.T.tocsr()
    a = ad.AnnData(X=X, obs=obs, var=var[['gene_name']])
    a.obs['plate'] = batch
    a.obs_names = [f'{bc}__{batch}' for bc in a.obs_names]         # unique across batches
    parts.append(a)
adata = ad.concat(parts, join='outer', fill_value=0)               # plates aligned by gene ID
symbols = pd.concat([p.var['gene_name'] for p in parts])           # gene symbols of every plate, one per ID
adata.var['gene_name'] = symbols[~symbols.index.duplicated()].reindex(adata.var_names).to_numpy()
adata.var['gene_id'] = adata.var_names
adata.var_names = adata.var['gene_name'].astype(str)                # gene symbols, made unique once
adata.var_names_make_unique()
adata.write_h5ad('adata_raw.h5ad')
```

Before you run the pipeline, check these three things:

1. `adata.X.max()` is a whole number much larger than 1. A small decimal number means log-normalised data.
2. `adata.var_names` contains genes that start with `mt-`.
3. `adata.obs['plate'].value_counts()` shows every batch.

**Cell calling.** `DGE_filtered` contains only the nuclei that `split-pipe` called. With these files, keep the
default `skip_cellbender: true`. To use CellBender instead:

1. Start from `DGE_unfiltered`.
2. Set `skip_cellbender: false`.
3. Give `cellbender_csv` (the README tells you how).

CellBender needs the GPU partition.

**Cell-type markers** (`celltype_csv`, optional). This is a CSV file with no header and one row per cell type. Each
row has the label, then the marker genes of that cell type (example: `test/celltype_test.csv`). The pipeline uses
the file to give each cluster a first, rough label in the QC plots. Without it, the plots show the clusters only.

## 4. Write `run.yaml`

Make a folder for the analysis, and copy an example from the clone:

```bash
mkdir -p ~/Scratch/my-analysis && cd ~/Scratch/my-analysis
cp ~/Scratch/qc-pipeline/examples/qc.yaml run.yaml
```

Then edit `run.yaml`:

1. Set `outdir` and `adata`. Use absolute paths. Set `celltype_csv` too, or remove its line.
2. Change `batch` and `sample` if your columns have other names.
3. Remove the `container_dir` line. The profile `ucl_myriad` already points to `~/Scratch/containers`.

You do not need to write a setting that keeps its default value. The README lists all the settings. The pipeline
checks `run.yaml` before it starts. A wrong setting stops the run at once, with a message, not hours later.

## 5. Run each step, and what to look at after it

Every step uses the same command. Run it from the analysis folder, in `tmux`:

```bash
module load openjdk/21.0.3_9/gcc-12.3.0-kx7sucd
nextflow run lipovseklab/qc-pipeline -r <version> -profile ucl_myriad -params-file run.yaml
```

Write down the login node name (`hostname`). You need it to return to `tmux` later.

Nextflow stays on the login node and sends each task to Slurm as a job. `squeue -u $USER` lists the jobs. If a run
stops, correct the cause and run the same command again with `-resume`. Nextflow does not repeat the tasks that
finished.

### Step `qc`

This step does:

1. Cell calling (optional)
2. QC metrics
3. A minimal filter: at least 200 genes per nucleus, and genes in at least 3 nuclei
4. TopOMetry, and clusterings at Leiden resolutions 0.2 to 1.2
5. Doublet calls (scDblFinder by default; set `doublets: vaeda` or `both` for vaeda)

Then look at these folders:

- `qc/plots/filtering/`: counts, genes and mitochondrial % per batch, before and after each filter. Look for a
  batch that is different from the others.
- `qc/plots/topometry/`: the embeddings. Batches must mix within each cell type.
- `qc/plots/clusters/`: the projection, coloured by each clustering, and the clustree plot.
- `qc/plots/doublets/`: the agreement between the two doublet callers.
- `qc/reports/stats/`: the nuclei and reads that each stage keeps.

**Choose the clustering for step `outliers`** from `qc/plots/clusters/`. The outlier thresholds come from each
cluster separately, so:

- Each cluster must contain only one cell type. Cell types with different depths in one cluster give wrong thresholds.
- Clusters must not be very small. A threshold from a few dozen nuclei is not reliable.
- A cell type split into a few large clusters is correct.

The input for the next step is `qc/anndatas/adata_doublets.h5ad`.

### Step `outliers`

This step removes:

- Doublets (scDblFinder calls)
- Every nucleus above 1% mitochondrial (setting `mito_max`)
- Nuclei with outlying counts or genes, within each cluster
- Every nucleus with more than 75,000 mapped reads

Then it runs TopOMetry and clustering again on the nuclei that remain.

Change `step` in your file to `outliers`. Then set:

- `adata` to the output of step `qc`
- `qc_stats` to `<qc outdir>/qc/reports/stats`
- `clusters` to the clustering that you chose

`examples/outliers.yaml` shows these settings. If you start from it instead, set or remove `celltype_csv` and remove
the `container_dir` line, as in [step 4](#4-write-runyaml). Remove its `mito_max` and `mito_mad_floor` lines too. They
keep the 5% rule of v1.1.0 and earlier.

Then look at these folders:

- `outliers/plots/qc/`: the share of outliers in each cluster, and the values that the rules removed. Examine a
  cluster that loses most of its nuclei. It can be a real cell type with an unusual depth.
- `outliers/reports/`: the log, with the number of nuclei that each rule removed, and the outlier table.
- `outliers/plots/topo/` and `outliers/plots/clusters/`: the new embedding and clusterings.

The output is `outliers/anndatas/adata_clusters.h5ad`. It contains the nuclei that remain, with their embedding
and clusterings. Annotate the cell types in this file (outside the pipeline). Then continue with the cNMF steps.

### Steps `cluster`, `cnmf`, `consensus`, `analysis`

These steps find gene expression programs in the annotated data. Read [programmes.md](programmes.md). It tells you what to
choose after each step.

## 6. Keep the record

- Run from GitHub with `-r <version>`. Use the same version for every step of an analysis.
- Keep `run.yaml` with the results. Add each choice to it when you make it (`clusters`, `k`, `selected_k`).
- Write the reason for a choice as a comment next to it, for example
  `clusters: topo_clusters_ms_res0.4   # one cluster per cell type in clustree`.
- Each run writes `<outdir>/pipeline_info/provenance.json` and its own `provenance_<date-time>_<step>.json`. These
  files record the code version, the settings and the image checksums. Keep them with the results.
- The system does not make a backup of `~/Scratch`. Copy the finished results to storage that has a backup, for
  example your group's research data storage.

## 7. When something goes wrong

**The run does not start:**

| message or symptom | cause and correction |
|---|---|
| `java: command not found`, or a Java version error | Load Java first: `module load openjdk/21.0.3_9/gcc-12.3.0-kx7sucd`. Do this in every new `tmux` window. |
| `The pipeline code has uncommitted changes` | You ran a local copy that you changed. Run from GitHub (`nextflow run lipovseklab/qc-pipeline -r <version>`), or commit the change. |
| `needs these container images, not found` | The message names the images and gives the command that gets them. Also check that `container_dir` is the **absolute** path of the image folder. On Myriad, remove the line. The profile then uses `~/Scratch/containers`. |
| `The input AnnData ... is not ready` | The input check found a problem in the AnnData. It lists each one: duplicate barcodes or gene names, a missing obs column, counts that are not raw, or no `mt-` genes. Correct the AnnData (see [step 3](#3-make-the-input-anndata)) and run again. The error message has the full list. |
| the run stops at the start with a list of settings | The check of `run.yaml` found a problem. Correct what it names: a spelling, a missing setting, or a path that does not exist. |
| a warning `This run is not from a release tag` | You ran a branch or a commit. That is fine for a test. For results that you keep, run a release: `-r v1.2.0`. |

**The run stops later:**

| message or symptom | cause and correction |
|---|---|
| a task fails with exit status 137, or Slurm reports `OUT_OF_MEMORY` or `TIMEOUT` | The job did not have enough memory or time. Read `.command.log` in the work folder of the task (the error gives the path). Tell the pipeline maintainers the step and the number of nuclei. |
| Nextflow stopped when you logged out | Nextflow was not in `tmux`. Start it again in `tmux`, with `-resume`. |
| `tmux attach` says that there are no sessions | You are on a different login node. Use `ssh` to go to the node that you wrote down. |

The logs are:

- `.nextflow.log` in the folder where you ran the command (newest run)
- `.command.log` and `.command.err` in the work folder of each task
