# Troubleshooting

Find the message or symptom, then do what the second column says.

## The run does not start

| Message or symptom | Cause | What to do |
|---|---|---|
| `java: command not found`, or a Java version error | Nextflow needs Java 17 or later | Load or install a newer Java. On a cluster, load it inside each new `tmux` window |
| `The pipeline code has uncommitted changes` | you ran a local copy that you changed | Run from GitHub with `-r <version>`, or commit the change. For a test only: `--allow_dirty true` |
| `container_dir is not set, but apptainer is on` | the run does not know where the images are | Set `container_dir` to the absolute path of your image folder |
| `This run needs these container images, not found in <dir>` | an image is missing | Run the command in the message. It gets only the missing images |
| a list of settings at the start | the params file has a misspelt setting, a wrong type or a missing file | Correct each item it names |
| `Unexpected argument(s)` | a pipeline option with one dash, or a word without `--` | Pipeline options take two dashes (`--outdir x`). Nextflow options take one (`-resume`) |
| `<outdir> holds a run from <date>` | `outdir` holds an earlier run, and this run is not `-resume` | Use a new `outdir`, add `-resume`, or set `overwrite: true` ¹ |
| `stop (X) comes before start (Y)` | `start` and `stop` in the wrong order | Change one of them. See [Stage overview](../stages/index.md) |
| `The communication stage needs cell-type labels` | `stop: communication` without `labels` | Set `labels`, or stop at `programmes` |
| warning: `-resume with different pipeline code` | you resumed a run with another commit, or with edited files | Fine for a test. For results you keep, start a new run in a new `outdir` |
| warning: `This run is not from a release tag` | you ran a branch or a commit | Fine for a test. For results you keep, use `-r <version>` |
| `Missing unknown <commit>` with `-r <commit>` | Nextflow's saved copy of the pipeline does not hold that commit ² | Run `nextflow pull lipovseklab/scstages -r <branch>`, then run again |

1. See [Running again into the same folder](../stages/index.md#running-again-into-the-same-folder).
2. Nextflow cloned the pipeline earlier and updates only the default branch, so a commit on another branch is
   missing. This also happens with `-latest`. A release tag (`-r v2.0.0`) does not have this problem.

## The input check fails

The message starts `The AnnData <file> is not ready for the <stage> stage:` and lists every problem.

| Problem | What to do |
|---|---|
| `barcodes (obs_names) occur more than once` | Make them unique, for example barcode + `_` + batch, or use `adata.obs_names_make_unique()` ¹ |
| `gene names in X occur more than once` | `adata.var_names_make_unique()` |
| `X has values that are not whole numbers` | Make sure you have raw counts in X |
| `X has negative values` or `not finite` | Make sure you have raw counts in X |
| `obs has no column 'x'` | Add the column, or name the right column in the samplesheet or `outliers_metrics` |
| `obs['x'] has N empty values` | Fill them in. Every nucleus needs a value |
| `no mitochondrial genes found` | Check the `species`. If `var_names` are gene IDs, set `gene_symbols` in the samplesheet, or give `genes_gtf` |
| `no rRNA genes found` | Give `genes_gtf`, or set `outliers_rrna_max: 0` to skip the rRNA rule |
| `obsm has no 'X_projection_qc'`, or another key from an earlier stage | The AnnData was not written by the earlier stage. Start at an earlier stage |

1. AnnData's own function. It adds `-1`, `-2`, and so on to the repeated barcodes, so they no longer match the
   barcodes in other files of the same data.

The full report of the check is in `pipeline_info/contract_check_<stage>.txt` when it passes.

## The run stops before completion

| Message or symptom | Cause | What to do |
|---|---|---|
| exit status 137, `OUT_OF_MEMORY` or `TIMEOUT` | the task needed more memory or time than its size, twice | Give the task more in a `-c` config (see [Running on a cluster](../hpc.md#task-sizes)), then `-resume` |
| `programmes_factorize` tasks time out | too many factorisations per task | Lower `programmes_stride`, then `-resume` |
| Nextflow stopped when you logged out | Nextflow ran outside `tmux` | Start it again in `tmux`, with `-resume` |
| `tmux attach` finds no session | you are on another login node ¹ | Log in to the node where you started `tmux`: `ssh <node>` |
| warning `No go_gmt ...` | a resource file is missing | Get it (see [Resource files](resources.md)) and run again with `-resume` |

1. Nothing records the node for you. When you start `tmux`, run `hostname` and write the name down. See
   [Running on a cluster](../hpc.md#run-on-a-slurm-cluster).

## Log file location

- `.nextflow.log` in the folder where you ran the command: the newest run.
- `.command.log` and `.command.err` in each task's work folder. The error message gives the folder.
- `pipeline_info/execution_report_*.html`: memory and time of every task.
