# cNMF: gene expression programs

Start with step `cluster`. Each step is one run of the same command. Between the steps, you look at a plot and
write your choice into `run.yaml`.

These steps use [cNMF](https://github.com/dylkot/cNMF) to find gene expression programs (GEPs) in annotated data.
They work on the whole dataset or on subsets of it, for example one cell type each. This page shows only the settings that
you choose. [cnmf-reference.md](cnmf-reference.md) lists all the other settings. Each has a default.

## The steps

Use the same `run.yaml` and the same `outdir` for all steps. Before each step, change `step` in `run.yaml`:

| step | what it does | then look at | then add to `run.yaml` |
|---|---|---|---|
| `cluster` | makes the subsets, runs TopOMetry, and clusters each subset at several resolutions | `clustering/clustree_*.png`: the resolution that gives stable clusters | `k`: a range that starts near the number of stable clusters |
| `cluster_checks` (optional) | tests the clusters of step `cluster` by count splitting. Needs `replicate`. About 1 hour for 50,000 cells | `cluster_checks/clusters.csv` and `lineage.csv`: which clusters the checks kept and merged | `cluster_labels` and `clusters: clusters_countsplit`, to use these clusters in step `analysis` |
| `cnmf` | runs cNMF for each value of `k`. This is the longest step | `<run_name>/*.k_selection.png`: stability (high is good) against error (low is good). `k_rule/k_rule.png`: the k the [k rule](cnmf-reference.md#choosing-k) suggests | `selected_k` |
| `consensus` | makes the GEPs for `selected_k` | `<run_name>/*.clustering.k_*.png`: the local-density histogram | `clusters`. If the histogram shows outliers, set `threshold` and run `consensus` again first |
| `analysis` | calculates usages, genes and enrichment, and makes the figures and `report.html`. About 10 minutes for 10,000 cells | `analysis/report.html` | nothing. The analysis is complete |

The command for each step:

```bash
nextflow run lipovseklab/qc-pipeline -r <version> -profile ucl_myriad -params-file run.yaml
```

Step `cluster_checks` is optional. It finds the clusters that the data supports, so that you do not choose a
resolution by eye. [clusters.md](clusters.md) tells you how to run it and how it works.

You can start at step `cnmf`. It then runs TopOMetry itself. But step `cluster` shows you which values of `k` to
try. [conventions.md](conventions.md) tells you how to read each plot and which rules the analysis follows.

## `run.yaml`

Start from `examples/cnmf.yaml`. This example has two cell types, after all steps:

```yaml
step: analysis
outdir: /home/<user>/Scratch/my-analysis/results
gmt: /home/<user>/Scratch/resources/MOUSE_GO_bp_no_GO_iea_symbol.gmt      # reference files, see below
collectri: /home/<user>/Scratch/resources/collectri_mouse.parquet
progeny: /home/<user>/Scratch/resources/progeny_mouse_top500.parquet

datasets:
  - name: atlas
    adata: /home/<user>/Scratch/my-analysis/adata_annotated.h5ad   # raw counts in .raw or layers['counts']
    cnmf:
      column: ctype                 # obs column that the subsets come from
      k: [20, 30, 40]
      replicate: animal             # obs column with the biological replicate (optional)
      subsets:
        - value: HC                 # cells with ctype == HC
          selected_k: 30            # added after step cnmf
          clusters: topo_clusters_ms_res0.6    # added after step consensus
        - value: SC
          k: [10, 15, 20]           # a setting in a subset replaces the one above, for this subset only
          selected_k: 15
          clusters: topo_clusters_ms_res0.4
```

A setting directly under `cnmf:` applies to every subset. A setting inside a subset applies only to that subset.

**Choose the subsets before step `cluster`:**

| setting | what |
|---|---|
| `column` and `value` | one subset: the cells with `obs[column] == value`. The output goes to `<outdir>/cnmf/<column>_<value>/` |
| `where` and `name` | one subset, selected by more than one column. Example: `where: {tissue: stroma, timepoint: [day7, day14]}`. The output goes to `<outdir>/cnmf/<name>/` |
| `- {}` | the whole dataset, as one entry under `subsets` |

**Add your choices between the steps:**

| setting | add it before | what |
|---|---|---|
| `k` | `cnmf` | the numbers of GEPs to try |
| `selected_k` | `consensus` | the value of `k` that you chose. The pipeline does not continue with a subset that has no `selected_k` |
| `threshold` | `analysis` | removes outlier components before the consensus. The default `2` removes nothing. Set it only if the histogram from `consensus` shows a clear separate group of high values. Then run `consensus` again, because `analysis` reads the consensus files of this threshold |
| `clusters` | `analysis` | the clustering that the analysis uses to summarise usages, for example `topo_clusters_ms_res0.6` |
| `replicate` | `cluster_checks` or `analysis` | the obs column with the biological replicate (animal, pool or donor). Without it, the analysis shows no per-replicate summaries |

## Reference files for step `analysis`

The enrichment uses three downloaded files: PROGENy, GO biological process and CollecTRI. Download them once, on a
login node, because compute nodes have no internet. Run this in your clone of the pipeline:

```bash
cd ~/Scratch/qc-pipeline
apptainer exec ~/Scratch/containers/cnmf-analysis.sif python bin/fetch_resources.py --outdir ~/Scratch/resources
```

Then write their absolute paths in `run.yaml`, as in the example above.

## The results

Each subset has a folder `<outdir>/cnmf/<subset>/`. The main results are:

- `analysis/report.html`: all the results below in one interactive file. Open it in a browser. It contains values
  for each cell, so share it only as you share the data.
- `analysis/anndatas/adata_cnmf_<subset>.h5ad`: the subset, with the GEP usages in `obs` (`GEP_1`, `GEP_2` and so on).
- `analysis/csvs/` and `analysis/excel/`: the top genes, the genes of each GEP, the enrichment, and the usage per
  cluster and per age.
- `analysis/figures/`: the figures, as PNG and PDF.

[cnmf-reference.md](cnmf-reference.md#outputs) lists all the outputs.

## When a step stops

| message or symptom | cause and correction |
|---|---|
| "the subset or input changed" | Step `cnmf` uses the files of step `cluster` only if the subset and the input did not change. Add `recluster: true` to the subset. A subset with `where` can also get a new `name`. |
| a job ran out of memory or time | The pipeline tries the job again, with more memory and time. If it fails again, the subset is too large for the default resources. See [cnmf-reference.md](cnmf-reference.md#resources). |
| you corrected a problem and want to continue | Run the same command again, from the same folder, with `-resume`. |
