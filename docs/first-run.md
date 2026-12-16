# First run

Run the pipeline on the bundled test data before you use your own. It shows that Nextflow, the profile and the images
work. It takes a few minutes on a workstation.

## Set input file location

Every run needs to know where the images and the resource files are. The setup script wrote both folders into one
params file: `~/scstages/scstages.yaml` (in the folder you gave as `--dest`). Give it to the run with `-params-file`.

- For your own data, Nextflow takes one params file per run. Copy the two lines from `scstages.yaml` into your params
  file (see [Your data](your-data.md)).
- After the [manual setup](install.md#manual-setup), make the file yourself, with both folders as full paths:

    ```yaml
    container_dir: /home/<you>/containers
    resources_dir: /home/<you>/resources
    ```

!!! note
    Use full paths in a params file. Nextflow does not expand `~` in a setting.

## The test data

- 600 nuclei from a public Parse Biosciences mouse lymph node dataset (CC BY 4.0), split into two pseudo-plates and
  four pseudo-samples.
- 3,000 simulated empty droplets, added so that CellBender has something to remove.
- Source: [Parse Biosciences, mouse lymph node nuclei](https://www.parsebiosciences.com/datasets/performance-of-evercode-wt-in-mouse-lymph-node-nuclei/)
  (Evercode WT v2, split-pipe 1.0.5), CC BY 4.0.
- What was changed, and how to rebuild it: [Development and testing](reference/development.md#test-data).

The `test` profile runs the QC stages (qc, doublets, outliers) and writes to `results_test/`.

## Run scstages

1. Make a test folder in the pipeline folder and go to it. The results go here:

    ```bash
    mkdir -p ~/scstages/test && cd ~/scstages/test
    ```

2. Start the run. Replace `<version>` with the newest release (for example `v2.0.0`):

    ```bash
    nextflow run lipovseklab/scstages -r <version> -profile test,local -params-file ~/scstages/scstages.yaml
    ```

    On a Slurm cluster, use `-profile test,slurm` (or your cluster's profile) instead of `test,local`.

3. Wait for the run to end.

**Always give `-r`.** Without it, Nextflow runs the copy it downloaded the first time, which may be old. The releases
are on the [tags page](https://github.com/lipovseklab/scstages/tags).

## Test outputs

The setup works when both are true:

- The command ends without an error: `echo $?` straight after it prints `0`. A run longer than a minute also
  prints a summary with `Succeeded`.
- `results_test/pipeline_info/provenance.json` holds `"status": "completed"`.

Then open `results_test/qc/reports/qc_report.html` in a browser. See [QC report](stages/qc-report.md) for what each
tab shows.

## Test run on all stages

To also test the clusters and programmes images:

```bash
nextflow run lipovseklab/scstages -r <version> -profile test,local -params-file ~/scstages/scstages.yaml --stop programmes -resume
```

`-resume` reuses the QC stages of the first run. The test data are small, so the clusters and programmes results
mean little. The run only shows that the stages work.

## Troubleshooting

See [Troubleshooting](reference/troubleshooting.md). The most common causes:

- Java older than 17.
- `container_dir` not set, or not an absolute path.
- An image missing from the folder. The message names it and gives the command that gets it.

## Next

[Your data](your-data.md): make the input AnnData, the samplesheet and the params file.
