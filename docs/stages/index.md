# Stage overview

A run is a chain of stages. Each stage reads one AnnData file and writes a new one. You choose where the chain starts and
where it stops.

```
cellbender (optional) → qc → doublets → outliers → clusters → programmes → communication
```

## Start and stop

By default, a run starts at qc and stops after programmes. Two settings change the defaults: `cellbender` (or
`cellbender_h5`) makes the run start at cellbender, and `labels` makes it stop after communication.

| Setting | Default | Meaning |
|---|---|---|
| `start` | `cellbender` if `cellbender` or `cellbender_h5` is set, else `qc` | the first stage to run |
| `stop` | `communication` if `labels` is set, else `programmes` | the last stage to run |

Which start and stop you can combine ("yes" is allowed):

<table class="stage-grid">
<thead><tr><th><strong>start ↓ / stop →</strong></th><th>cellbender</th><th>qc</th><th>doublets</th><th>outliers</th><th>clusters</th><th><strong>programmes (default)</strong></th><th>communication</th></tr></thead><tbody>
<tr><th>cellbender</th><td class="yes">yes</td><td class="no">–</td><td class="no">–</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td></tr>
<tr><th><strong>qc (default)</strong></th><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td></tr>
<tr><th>doublets</th><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td></tr>
<tr><th>outliers</th><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td></tr>
<tr><th>clusters</th><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="yes">yes</td><td class="yes">yes</td><td class="yes">yes</td></tr>
<tr><th>programmes</th><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="yes">yes</td><td class="yes">yes</td></tr>
<tr><th>communication</th><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="no">–</td><td class="yes">yes</td></tr>
</tbody></table>

### Rules

#### Starting at cellbender

- Set `cellbender` (run CellBender) or `cellbender_h5` (read the outputs of an earlier run), not both.

#### Starting at qc

- The run also runs doublets and outliers. The QC report needs all three, so `stop` cannot be `qc` or `doublets`.
  This applies to a start at cellbender too.

#### Starting at doublets

- The stage calls doublets again on a saved QC AnnData. TopOMetry does not run again. Use it, for example, to try
  another doublet method.

#### Starting at outliers

- The stage applies the outlier rule again to a saved QC or doublets AnnData. Use it to try other limits.

#### Running communication

- A run that reaches communication needs `labels` (see [Your own labels](../your-data.md#5-your-own-labels)).

### Examples

#### Run only the QC stages

```yaml
stop: outliers
```

#### Starting from a saved AnnData

To start later in the chain, give the stage's input file with `adata`. You do not need to change the samplesheet.

```yaml
start: clusters
adata: results/outliers/anndatas/adata_outliers.h5ad
```

- `adata` replaces the samplesheet's `adata` column for this run. The log says so in one line.
- The other samplesheet columns (`batch`, `sample`, `replicate`, `gene_symbols`) still apply.
- A relative path is taken from the folder where you start the run, as for every setting.
- The start stage's contract check runs on the file, so a file without the columns that the stage needs stops at
  launch.
- `provenance.json` records the file as `dataset.adata`.

`adata` needs a `start` after the run's first stage (cellbender when `cellbender` or `cellbender_h5` is set, else
qc). Without one, the run stops at launch:

```
The adata setting is only for a run that starts after qc: set start to the stage that reads it (e.g. start:
outliers), or give the AnnData in the samplesheet
```

## The input check (contract)

Each stage has a contract: the list of what its input AnnData must hold. Before any task runs, the pipeline checks the
first stage's input against its contract.

- It lists every problem in one message. It does not stop at the first one.
- It warns about optional parts that are missing, for example no replicate column.
- When the check passes, it writes what it found to `pipeline_info/contract_check_<stage>.txt`.

Every stage checks:

- The AnnData has nuclei, and no barcode (`obs_names`) occurs twice.
- No gene name occurs twice.
- The counts are of the right kind:
    - cellbender, qc, doublets, and outliers: raw counts in X (whole numbers, not negative, finite)
    - clusters: raw counts in `layers['counts']`, `.raw`, or X
    - programmes: raw counts in `layers['counts']` or `.raw`, and log-normalised counts in X
    - communication: log-normalised counts in X
- The obs columns that the stage needs are there and have no empty values.

The QC stages (cellbender, qc) also check that the species gene sets find genes: mitochondrial genes always,
rRNA genes while the rRNA rule is on. Each stage page lists what its contract needs.

An error looks like this:

```
The AnnData data/my_dataset.h5ad is not ready for the qc stage:
  - obs has no column 'mread_count'. Columns present: [...]
  - X has values that are not whole numbers: it looks normalised or log-transformed. The pipeline needs raw counts
```

## One AnnData per stage

Each stage writes its AnnData to `<outdir>/<stage>/anndatas/adata_<stage>.h5ad`. The next stage reads it.

- A stage adds columns. It does not remove nuclei, except the minimal filter in the qc stage.
- The outliers stage flags nuclei (`qc_pass`). It does not remove them. The later stages use only nuclei with
  `qc_pass`. Without a `qc_pass` column, they use every nucleus and warn at launch. A nucleus without a `qc_pass`
  value counts as failed. The stage log gives the count.
- The programmes stage needs the clusters stage's output: the clusters, maps and highly variable genes of each scope.
  It uses the nuclei that pass QC and have a cluster. The communication stage uses the nuclei that pass QC and have
  a label. Each stage logs and records how many nuclei it left out.
- Each stage records its settings, versions and counts in `uns['<stage>']`.

To start a later run from this file, set `start` and give the file as `adata` (see
[Starting from a saved AnnData](#starting-from-a-saved-anndata)).

## Scopes and subsets

From the clusters stage on, the pipeline runs on the whole data and on each subset you name. Each of these is a
scope. Each scope runs side by side and writes its own folder: `clusters/` and `clusters_<subset>/`.

Name subsets in the params file. A subset is a name and either `column` + `values`, or `where`:

```yaml
subsets:
  - {name: neurons, column: cell_class, values: [neuron]}
  - {name: late_glia, where: {cell_class: glia, timepoint: [day14, day21]}}
```

- `where` keeps the nuclei that match every column. A list means any of its values.
- The name goes into column and file names (`cluster_neurons`, `clusters_neurons/`). Use letters, digits and `_`.
  Do not use `all`.
- A subset is clustered again from its own nuclei, with the same rules as the whole data.

## Your own labels

The pipeline stops after the programmes stage, because the next stage needs manual cell type annotation. How to name
the cell types and continue: [Your data](../your-data.md#5-your-own-labels).

## Output layout

```
<outdir>/
├── pipeline_info/        provenance.json, input check, Nextflow trace, timeline and report
├── cellbender/           outputs/ (h5 files), reports/, anndatas/
├── qc/                   anndatas/, topographs/, reports/qc_report.html
├── doublets/             anndatas/, tables/
├── outliers/             anndatas/, tables/
├── clusters/             anndatas/, tables/, reports/, topographs/
├── clusters_<subset>/
├── programmes/           anndatas/, tables/, reports/
├── programmes_<subset>/
├── communication/        anndatas/, tables/, reports/ (only with labels)
└── communication_<subset>/
```

- `anndatas/`: the stage's AnnData.
- `tables/`: long tables as `.csv.gz` and one Excel workbook per scope. Every long table has a `subset` column first.
- `reports/`: one self-contained HTML page per scope. It opens in any browser, offline. Each report has a
  **Download all figures** button (SVG and PNG) and a Provenance tab.

### Running again into the same folder

A run stops at launch if its `outdir` already holds an earlier run, so it cannot write over that run by accident:

```
results holds a run from 2026-12-01 09:30. Use a new outdir, add -resume to continue that run, or set overwrite: true
to write over it.
```

- **To keep both runs:** give the new run its own `outdir`.
- **To continue the earlier run:** add `-resume`. Finished tasks are not repeated. If the pipeline code is not the
  same in every launch into this `outdir` since its last fresh run (another commit, or edited files), the log shows a
  warning at each `-resume`: a cached task keeps the earlier code's result when its script did not change, so the
  results can mix code versions. `provenance.json` lists them (`pipeline.code_history`: the commit, whether files
  were edited, and a label). Launches are compared on the commit, not the label, so a tag moved to another commit
  warns too.
- **To write over it:** set `overwrite: true`. A file that the new run does not make (for example, of a batch or
  subset you left out) stays, so the folder then mixes two runs. The log names the earlier run.
- Each run keeps its own record: `pipeline_info/provenance_<date-time>_<first>-<last>.json` (see
  [Reproducibility and provenance](../concepts/provenance.md)).
