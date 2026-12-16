# Reproducibility and provenance

Every result of the pipeline can be traced to the exact code, settings and software that made it.

## Run a release

1. Pick a release on the [tags page](https://github.com/lipovseklab/scstages/tags), for example `v2.0.0`.
2. Give it with `-r` every time: `nextflow run lipovseklab/scstages -r v2.0.0 ...`.
3. Use the same release for every run of one analysis.

A run that is not from a release tag (for example a branch) gives a warning. Use a release for results you keep.

### Run a local copy

The pipeline stops if its own tracked files have uncommitted changes, so every result has a commit. Untracked files
are not checked. A run from GitHub with
`-r <tag>` always passes. For a test run of a changed local copy, add `--allow_dirty true`. The provenance record
then lists the changed files, and says that the results cannot be tied to a commit.

## The provenance record

Each run writes `pipeline_info/provenance.json`, and its own copy, `provenance_<date-time>_<first>-<last>.json`.
`provenance.json` always describes the newest run into the output folder. The copies keep the record of every run.

| Part | What it holds |
|---|---|
| `pipeline` | name, version, commit, tag, remote, changed files |
| `run` | run name, session ID, start time, command line, profile, folders, resumed or not |
| `nextflow` | version and build |
| `dataset` | the samplesheet row and the stages run |
| `params` | every setting, after defaults |
| at the end | status, duration, error message, the sha256 of each container image ¹, and the path and sha256 of each reference file the run can read (species file, `genes_gtf`, the gene sets and ligand-receptor resource in `resources_dir`, `communication_resource`, `programmes_hvgs`). The stages download nothing while they run |

1. Status is `completed` or `failed`.

The record is written at the start (status `running`) and again at the end.

Each stage also records its own settings and software versions in its AnnData (`uns['<stage>']`). Each report shows
them on its Provenance tab.
The Provenance tab shows no local folders, so a report can be shared. A pipeline script shows as its path in the
pipeline (e.g. `bin/qc_report.py`); any other path shows as its file name. `provenance.json` keeps the full paths.

## One seed

`seed` (default 444) sets every random step: TopOMetry, Leiden, the count splits, the nucleus samples of the cluster
tests, and cNMF. The seed is recorded at each stage.

## Repeatability

| Result | Same settings, seed and images give |
|---|---|
| count splits (halves A and B), nucleus samples of the cluster tests | the same |
| QC graph and QC clusters, dispersion groups, clusters | small differences ¹ |
| cNMF programmes (GEPs) | close; the chosen k can differ ³ |
| 2-D maps (MAP, PaCMAP, UMAP) | small shifts ² |

1. TopOMetry builds its neighbour index on all cores, and the thread order changes it. Two runs of the same data gave
   close clusters (ARI > 0.8) with the default `clusters_min_found` (5). With a higher `clusters_min_found`, the final
   clusters can differ more: compare two runs before you rely on small clusters. With `qc_n_jobs: 1`, the QC graph is
   expected to be the same (not tested). See [Repeatability](count-split.md#repeatability).
2. The maps are for display only. No result depends on them.
3. Two runs of the same data, with the same code, seed and images on the same machine, gave close programmes. The
   clusters of the two runs differed (¹), so cNMF did not get the same input, and the k rule chose a different k.
   Record the chosen k with your results. See [Choosing k](choosing-k.md).

## Documentation

The following files document the provenance of each run and should be kept with your results:

- the params file and the samplesheet
- `pipeline_info/`: the provenance record, the input check, and the Nextflow trace, timeline and report
- the reports

We recommend writing the reason for a choice as a comment next to the setting in the params file, for example
`qc_resolution: 0.6   # 0.4 mixed two cell types in cluster 3`.
