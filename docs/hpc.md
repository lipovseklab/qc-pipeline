# Running on a cluster

A profile holds the settings of one kind of machine: how tasks are started, and with which cores, memory and time.
Your data and analysis choices never go in a profile. They go in the samplesheet and the params file.

| Profile | Use it on | What it sets |
|---|---|---|
| `local` | a workstation | tasks run on this machine ¹ |
| `slurm` | any Slurm cluster with Apptainer | one Slurm job per task, with the cores, memory and time of its size label |
| `ucl_myriad` | UCL's Myriad cluster | `slurm`, plus Myriad's own rules (below) |
| `ucl_myriad_tmpfs` | with `ucl_myriad`: tasks in node-local space (optional) | `scratch`, `--gres=tmpfs` per label |
| `test` | with one of the above | the bundled test data (see [First run](first-run.md)) |

1. Cores and memory are capped at what the machine has. One CellBender task runs at a time on the GPU.

Combine profiles with a comma: `-profile test,slurm`.

## Nextflow on a cluster

- Nextflow itself runs on the login node. It sends each task to Slurm as a job.
- Run Nextflow inside `tmux` or `screen`. Then it keeps running when your connection drops.
- `squeue -u $USER` lists the jobs.
- If a run stops, fix the cause and run the same command again with `-resume`. Nextflow does not repeat finished
  tasks.
- A task that the scheduler stops for memory or time (exit codes 130–145 or 104), or loses, runs once more, with
  twice the memory and time. Any other error stops the run when the running tasks finish.

## Run on a Slurm cluster

1. Log in to a login node.
2. Write down the login node name (`hostname`). `tmux` runs on one node only, and you must come back to it.
3. Start a `tmux` session: `tmux new -s sn`.
4. Load Java 17 or later, for example with `module load`.
5. Go to your analysis folder.
6. Start the run:

    ```bash
    nextflow run lipovseklab/scstages -r <version> -profile slurm -params-file params.yaml
    ```

7. Detach from `tmux` with `Ctrl-b d`. Attach again later, from the same node, with `tmux attach -t sn`.

Load Java inside the `tmux` session. A running `tmux` server keeps the `PATH` it started with.

## Add your cluster's own rules

Many clusters need extra job options: an account, a queue (partition), a QOS or a GPU request. Put them in a small
config file and give it with `-c`. It loads after the profile.

```groovy
// my_cluster.config
process {
    queue          = '<partition>'
    clusterOptions = '--account=<account>'
    withLabel: process_gpu {
        queue          = '<gpu partition>'
        clusterOptions = '--account=<account> --gres=gpu:1'
    }
}
```

```bash
nextflow run lipovseklab/scstages -r <version> -profile slurm -c my_cluster.config -params-file params.yaml
```

A `withLabel` block replaces the profile's block with the same label. Repeat every option that the label needs.

### nf-core institutional configs

The [nf-core configs](https://nf-co.re/configs) repository has profiles for many institutions. They are off by
default, because nf-core's `ucl_myriad` profile and ours have the same name (ours is based on it). To use one:

1. Add `--custom_config_base https://raw.githubusercontent.com/nf-core/configs/master` to the command.
2. Add the institution's profile name to `-profile`, for example `-profile <institution>`.

Use either an nf-core institutional profile or our `slurm` profile, not both.


## Task sizes

Each task has a size label. `conf/base.config` gives each label its cores, memory and time.

| Label | Used by | Cores | Memory | Time |
|---|---|---|---|---|
| `process_single` | small steps | 1 | 6 GB | 1 h |
| `process_low` | AnnData in and out: filter, combine, finish, flags; reports | 2 | 24 GB | 2 h |
| `process_medium` | edgeR fits; cNMF prepare, consensus, finish | 4 | 32 GB | 6 h |
| `process_high` | TopOMetry, vaeda; CellBender split and join; clusters prepare and split | 8 | 64 GB | 12 h |
| `process_high_memory` | scDblFinder | 8 | 150 GB (400 GB on retry) | 4 h |
| `process_gpu` | CellBender | 4, plus 1 GPU ¹ | 32 GB | 12 h |

1. `conf/base.config` requests no GPU. The `local` and `ucl_myriad` profiles add one. With the `slurm` profile, add the
   GPU request to `process_gpu` in your own config (see [Add your cluster's own rules](#add-your-clusters-own-rules)).

The programmes stage sizes its factorisation tasks by name: 1 core, 8 GB, 24 hours each. If these tasks run out of
time, lower `programmes_stride` (fewer factorisations per task).

To change a size, add a `withLabel` or `withName` block to your `-c` config.
A change of size (cores, memory or time) does not make `-resume` run a finished task again: Nextflow does not
include the size in a task's cache key.

## UCL Myriad

The `ucl_myriad` profile is for Myriad's Slurm half (`myriad-ng`).

1. Log in to `myriad-ng.rc.ucl.ac.uk`.
2. Write down the login node name (`hostname`). The address can send you to different nodes, and `tmux` runs on
   one node only.
3. Start `tmux`.
4. Load Java: `module load openjdk/21.0.3_9/gcc-12.3.0-kx7sucd`.
5. Once, on the login node: run `bin/helpers/setup.sh --species <species> --dest ~/Scratch/scstages` from a release
   folder (see [Install](install.md#3-run-the-setup-script)).
6. Run with `-profile ucl_myriad -params-file ~/Scratch/scstages/scstages.yaml`.

What the profile sets:

| Setting | Value | Why |
|---|---|---|
| `container_dir` | `~/Scratch/containers` | for setups made before `setup.sh`. The params file from `setup.sh` replaces it |
| cores per job | at least 2 | Myriad's default QOS refuses 1-core jobs |
| default time | 24 h | Myriad has no default walltime |
| GPU jobs | `gpu` partition, `--gres=gpu:1,tmpfs:20G` | CellBender saves its checkpoint in the job's temporary space |
| Apptainer | home and the launch folder mounted. `/scratch` not mounted. | – |

If your account needs another option (for example a QOS), add it in a `-c` config as above. Repeat the GPU request
in the `process_gpu` block.

### Node-local temporary space (optional)

With `-profile ucl_myriad,ucl_myriad_tmpfs`, each task runs in the job's node-local temporary space (`$TMPDIR`).
Nextflow copies the task's outputs back to the work folder at the end. The tasks then write less to the shared file
system. The profile asks for this space by size label: 10 GB (`process_single`), 50 GB (`process_low`), 30 GB
(`process_medium`) and 60 GB (`process_high`). This profile is not yet tested at full size. If a task fails with
"No space left on device", raise its size in a `-c` config (`clusterOptions = '--gres=tmpfs:100G'`).

References for Myriad:

- Our profile: [`conf/ucl_myriad.config`](https://github.com/lipovseklab/scstages/blob/main/conf/ucl_myriad.config),
  used with [`conf/slurm.config`](https://github.com/lipovseklab/scstages/blob/main/conf/slurm.config).
- Based on nf-core's Myriad profile (MIT licence), adapted for this pipeline:
  [`conf/ucl_myriad.config`](https://github.com/nf-core/configs/blob/master/conf/ucl_myriad.config) and
  [its notes](https://github.com/nf-core/configs/blob/master/docs/ucl_myriad.md) in nf-core/configs.
- UCL Research Computing: [Myriad](https://www.rc.ucl.ac.uk/docs/Clusters/Myriad/) and
  [Slurm on Myriad](https://www.rc.ucl.ac.uk/docs/Supplementary/Slurm/).
