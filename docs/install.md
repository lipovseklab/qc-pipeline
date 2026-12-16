# Install

You install four things once:

1. Nextflow, which runs the pipeline.
2. The setup scripts, from a release of the pipeline.
3. The container images, which hold the analysis software.
4. The resource files, which hold gene sets and the ligand–receptor list.

One command does 3 and 4. In our test it took about 6 minutes. Most of it is the image download.

For the commands only, see [Quickstart](quickstart.md).

### Install locations

This page puts everything in one folder, `~/scstages`:

```text
~/scstages/                 one folder for the pipeline (the --dest of the setup)
├── scstages-2.0.0/         the release: the setup scripts (step 2)
├── containers/             the images (step 3)
├── resources/              the resource files (step 3)
├── scstages.yaml           where the images and the resource files are (step 3)
├── setup.log               what the setup script printed (step 3)
└── test/                   the test run (First run)
```

- You can use another folder: give its path to `--dest` in step 3, and use it in place of `~/scstages` everywhere.
- Your own analyses do not have to be in this folder. Use any folder, for example on your project storage.
- Runs do not use the release folder: Nextflow downloads its own copy of the pipeline from GitHub. Keep the release
  folder if you want to run the setup again, for example for another species.

## Requirements

| Need | Version | Why |
|---|---|---|
| Linux, with a shell | – | Nextflow and Apptainer run on Linux. On Windows, use WSL 2 |
| Java | 17 or later | Nextflow needs it |
| [Nextflow](https://www.nextflow.io/) | 25.10 or later | runs the pipeline |
| [Apptainer](https://apptainer.org/) | any current release | every task runs in an image. The setup and the profiles use the `apptainer` command |
| Internet access | – | for the downloads. On a cluster, use a login node |
| An NVIDIA GPU | – | only for the CellBender stage. CellBender runs with CUDA, which needs an NVIDIA GPU |

## 1. Install Nextflow

1. Check your Java version: `java -version`.
2. If it is older than 17, load or install a newer Java. On a cluster, use its module system, for example
   `module load openjdk`.
3. Go to a folder that is on your `PATH`, for example `~/bin`.
4. Download Nextflow:

    ```bash
    curl -s https://get.nextflow.io | bash
    ```

5. Check the version. It must be 25.10 or later:

    ```bash
    nextflow -version
    ```

If you see `command not found`, the folder is not on your `PATH`. Run `export PATH=$HOME/bin:$PATH`, then check
again. Add the same line to `~/.bashrc` for new shells.

## 2. Download the setup scripts

The setup scripts are in each release of the pipeline. You need them only for the setup. You do not need git.

1. Find the newest release on the [tags page](https://github.com/lipovseklab/scstages/tags), for example `v2.0.0`.
2. Make the pipeline folder, then download and unpack the release in it. Replace `v2.0.0` with that release:

    ```bash
    mkdir -p ~/scstages && cd ~/scstages
    curl -L https://github.com/lipovseklab/scstages/archive/refs/tags/v2.0.0.tar.gz | tar xz
    ```

This makes the folder `~/scstages/scstages-2.0.0`. The folder name has no `v`. Keep the whole folder: the scripts read other files
in it (the species files and shared code).

## 3. Run the setup script

`setup.sh` gets the images and the resource files, and writes a params file that names both folders.

1. Run the script with your species. Give the pipeline folder from step 2 as `--dest`. You can run the script from
   any folder:

    ```bash
    ~/scstages/scstages-2.0.0/bin/helpers/setup.sh --species mouse --dest ~/scstages
    ```

    For another release, change `scstages-2.0.0` to the folder that step 2 made (`scstages-<version>`).

2. The setup uses about 4.5 GB, almost all of it images. The script warns if the folder has less than 15 GB free
   (room for the vaeda image and Apptainer's cache), and goes on.

3. If the script stops, it names the part that failed (images or resources). Run it again. It keeps what it
   already has.
4. At the end, it prints the folders and a command that tests the setup. Keep that command for the
   [first run](first-run.md). The command uses `-profile test,local`. On a cluster, use the cluster's profile in
   place of `local`.

It writes:

| Path | Holds |
|---|---|
| `<folder>/containers/` | the container images |
| `<folder>/resources/` | the resource files. Several species can share the folder |
| `<folder>/scstages.yaml` | two settings, `container_dir` and `resources_dir`, as full paths. Give this file to every run with `-params-file` |
| `<folder>/setup.log` | everything the script printed. Attach it if you report a problem |

### Options

| Option | Effect |
|---|---|
| `--species <name>` | a species with a file in `assets/species/` (`mouse`, `human`). Run the script again with another species to add its resource files |
| `--dest <folder>` | the pipeline folder: the images, the resource files, and `scstages.yaml` go here ¹ |
| `--vaeda` | also get the vaeda image. You need it only with `doublets_method: vaeda` or `both` |
| `--build` | build the lab's images instead of downloading them. Takes an hour or more. If a build fails (for example on WSL), see [Build the images yourself](reference/containers.md#build-the-images-yourself) |
| `--force` | replace images that are already there. Resource files are kept |

1. The path must not hold spaces, quotes, commas, colons or shell characters (`; $ | & < > ( ) * ? [ ] { } ! # ~`).
   The pipeline cannot use such a folder, so the script stops before it downloads anything. A `~` at the start,
   which your shell expands, is fine.

- The test command it prints names the release you downloaded (`nextflow run lipovseklab/scstages -r v<version> …`).
  From a git clone of a development version, the command runs the clone (`nextflow run <clone folder> …`).
- If `scstages.yaml` already exists, it can hold other settings too. The script stops only if `container_dir` or
  `resources_dir` names another folder, or is not a full path (Nextflow reads a relative path from where it starts). Then it does not change the file, and it prints both versions. Edit the
  file to hold the new version, or remove it and run the script again.
- If `scstages.yaml` is not valid YAML, the script stops and prints the YAML error.
- With no options, or with `-h`, the script prints its usage.
- Each run adds to `setup.log`, under a line with the date and the options.
- Each file has its own licence. Read [Resource files](reference/resources.md) before you use the results
  commercially.

## Manual setup

Use these steps instead of step 3 if you want the images and the resource files in separate places, or need to
get one part again. They run the same scripts that `setup.sh` runs. Afterwards, write the params file yourself (see
[First run](first-run.md#set-input-file-location)).

### Get the container images

Every task runs in an Apptainer image (a `.sif` file). They are not included in the git repo. The script
`bin/helpers/setup-containers.sh` gets them.

1. Choose one folder for the images, for example `~/containers`. Use a folder with a few GB of free space.
2. Run the script from the release folder:

    ```bash
    bin/helpers/setup-containers.sh --dest ~/containers
    ```

3. If the script stops, run it again. It keeps the images that it already has.

What the script does:

- It downloads the lab's images from the GitHub container registry (`ghcr.io/lipovseklab/scstages`): `scanpy`,
  `doublets`, `clusters`, `programmes` and `communication`. All have the same tag.
- It compares each image with its recorded sha256 checksum. A wrong checksum stops the script.
- It downloads the CellBender image from the CellBender project.
- It writes a `<image>.sif.sha256` file next to each image. Runs read it, so they do not compute the checksum again.
- It keeps the images that are already there. After an update, it warns if a kept image is not the image of the new
  tag, and prints the command that replaces it: `setup-containers.sh --force --dest <folder> <name>`.

#### Options

| Option | Effect |
|---|---|
| `--dest <folder>` | put the images in this folder |
| `vaeda` (image name) | also get the vaeda image. You need it only with `doublets_method: vaeda` or `both` |
| `--build` | build the lab's images from `containers/` instead of downloading them. Takes an hour or more. If a build fails (for example on WSL), see [Build the images yourself](reference/containers.md#build-the-images-yourself) |
| `--force` | replace images that are already there |

To copy images to another machine, keep their timestamps (`rsync -t` or `scp -p`) and copy the `.sif.sha256` files
too. If you do not, the first run computes each checksum again, which takes a few minutes.

The images and their licences are listed in [Containers](reference/containers.md).

### Get the resource files

The clusters, programmes and communication stages use resource files: gene sets and a ligand–receptor list. They
are not included in the git repo. Without the gene sets, the stages skip the gene-set tests and warn. Without the ligand–receptor list,
the communication stage stops at launch.

You get them once per species, on a machine with internet access (on a cluster, a login node). The commands run
inside the images from step 3. Apptainer makes your home folder and the current folder visible inside the image. If
the resource folder is somewhere else, add `--bind <folder>` after `apptainer exec`.

1. Choose one folder for the resource files, for example `~/resources`.
2. Go to the release folder (step 2).
3. Download the gene sets (GO, PROGENy, CollecTRI) for the clusters and programmes stages:

    ```bash
    apptainer exec ~/containers/programmes.sif python bin/helpers/fetch_resources.py --species mouse --outdir ~/resources
    ```

4. Build the ligand–receptor list for the communication stage. A first build takes about 4 minutes:

    ```bash
    apptainer exec ~/containers/communication.sif python bin/helpers/build_liana_resource.py --species mouse --out ~/resources/cellchat_connectome_mouse.csv.gz
    ```

Notes:

- `--species` is `mouse` or `human`. The species file (`assets/species/<species>.yaml`) names each file, so the
  scripts and the pipeline look for the same names.
- We plan to add more species. Each species needs its own species file and resource files.
- `fetch_resources.py` skips a file that is already there. To get a new release, delete the file first.
- `fetch_resources.py --progeny_top <n>` sets the PROGENy genes per pathway (default 500).
- `build_liana_resource.py` writes its file again each time. It keeps its downloads and a PubMed cache in `--cache-dir`
  (default `assets/resources/build_cache` in the release folder), so a rebuild with the same `--cache-dir` takes about
  15 seconds and needs no internet. `setup.sh` keeps its cache in `<dest>/resources/build_cache`: give that folder as
  `--cache-dir` to reuse it. `--refetch-missing` asks PubMed again for references it did not find before.
- For commercial use, add `--commercial-location-sources` to the build. See
  [Resource files › Ligand–receptor list](reference/resources.md#ligandreceptor-list).

Each file has its own licence. Read [Resource files](reference/resources.md) before you use the results
commercially.

## Next

[First run](first-run.md): tell the pipeline where the images and resource files are, then check the setup on the
test data.
