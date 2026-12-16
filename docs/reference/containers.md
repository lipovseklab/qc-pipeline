# Containers

Every task runs in an Apptainer image. `bin/helpers/setup-containers.sh` gets the images (see
[Install](../install.md#get-the-container-images)). Each run records the sha256 of every image it used in
`provenance.json`.

- The script checks each lab image it downloads against its recorded sha256, and removes an image that does not
  match.
- It pulls the CellBender image from the CellBender project without a checksum.
- It keeps an image that is already in the folder. If that image is not the registry's image for this release, the
  script warns. Add `--force` to replace it.

All lab images of a release have one tag: `v2.0.0` for this release. The setup script gets `cellbender`, `scanpy`,
`clusters`, `doublets`, `programmes`, and `communication`. It gets `vaeda` only when you name it.

The images of v2.0.0, from `ghcr.io/lipovseklab/scstages/<image>:v2.0.0`, as recorded in `setup-containers.sh`:

| Image | sha256 |
|---|---|
| `scanpy` | `a4bc70987ece0936c196d9d0e22f4005c94133b5dd639579aa0e0d091ce6e780` |
| `clusters` | `571aef9fa5bf1d64b2ae64282fd5cbf61a0e1de9446237910c4938e42feffbf3` |
| `doublets` | `bfb545ddfc6fa0170135aa08dfafa38515479724596801c872d17eed08318516` |
| `programmes` | `dcf9c9c0650b2f9bbea0b27641940ad12e30ae9529dde47e8a9d3438dc2a2dfa` |
| `communication` | `02e046f6fea26c4af9815b7a18f1f8d957b1509b4cfed0aedf92b527c49c60ec` |
| `vaeda` | `6b3462738dc879f3dbd21b46dfe529106fdde77ff6027ca65a66858dcc62952e` |

The `cellbender` image comes from the CellBender project (`us.gcr.io/broad-dsde-methods/cellbender:0.3.2`).

## Images

| Image | Used by | Main software | Licence of the contents |
|---|---|---|---|
| `scanpy` | QC stages, outliers, QC report, Python steps of clusters ¹ | scanpy, anndata, TopOMetry, python-igraph, leidenalg, PaCMAP, hnswlib | BSD, MIT, Apache; python-igraph and leidenalg GPL ² |
| `doublets` | scDblFinder | R 4.5, scDblFinder 1.24.10, anndataR 1.0.2 | R and scDblFinder GPL ² |
| `vaeda` (optional) | vaeda | vaeda (repository commit 7b4979c), TensorFlow 2.8.0 | MIT (vaeda), Apache 2.0 (TensorFlow) |
| `clusters` | edgeR tests | R, edgeR, limma | R, edgeR, limma, statmod and Matrix GPL ² |
| `programmes` | cNMF, programme analysis, report | cNMF, decoupler, scanpy | MIT, BSD |
| `communication` | LIANA+, report, resource build | LIANA+, omnipath, scanpy | BSD, MIT |
| `cellbender` | CellBender | CellBender 0.3.2 | BSD-3-Clause |

1. Also the contract check, the CellBender join, and the doublet inputs and combine steps.
2. See [GPL software in the images](#gpl-software-in-the-images).

Sources:

- Lab images: `ghcr.io/lipovseklab/scstages/<image>`.
- `cellbender`: the CellBender project, `us.gcr.io/broad-dsde-methods/cellbender`.

### GPL software in the images

Some images contain GPL software. Each lab image holds its licence information in `/licenses/`:

| File | What it holds |
|---|---|
| `/licenses/README.md` | the image and its tag, its build source, where the package sources are, and an offer of the source ¹ |
| `/licenses/packages.tsv` | every package: name, version, licence and source. `grep GPL` lists the GPL packages |
| `/licenses/texts/<package>/` | each package's own licence files |

1. The GPL asks that anyone who shares GPL software in binary form also makes its source code available. Every
   package in the images is a public release, and `packages.tsv` says where each one comes from. If you cannot get
   the source of a GPL package there, [open an issue](https://github.com/lipovseklab/scstages/issues) and we will
   send it.

To read them: `apptainer exec <image>.sif cat /licenses/README.md`.

The build source of each image is in the repository at the release tag:

- `containers/conda.def`: one recipe for every lab image, vaeda included. It builds from the lock files
  `envs/<image>.lock.txt` (and `envs/<image>.pip.txt` for PyPI packages), so a rebuild gets the same package versions.

Images from v1 releases stay in the registry under `ghcr.io/lipovseklab/qc-pipeline/`, for old runs.

The pipeline code calls this software as separate programs, or imports it as libraries. The code itself stays MIT.

## Build the images yourself

1. Go to the release folder (see [Install](../install.md#2-download-the-setup-scripts)).
2. Run the setup script with `--build`:

    ```bash
    bin/helpers/setup-containers.sh --build --dest ~/containers
    ```

A build takes an hour or more, and `apptainer build` must work on the machine. If a plain build fails (for example on
WSL, with `failed to mount binfmt_misc filesystem`), put `APPTAINER_BUILD_OPTS=--ignore-subuid` before the command:

```bash
APPTAINER_BUILD_OPTS=--ignore-subuid bin/helpers/setup-containers.sh --build --dest ~/containers
```

The setup script does not set this for you.

A self-built image has another sha256 than the published one. `provenance.json` records the sha256 of the image the
run used.

## For maintainers: change an image

1. Change the environment file `envs/<image>.yml`, or the shared recipe `containers/conda.def`.
2. Set a new `TAG` in `bin/helpers/setup-containers.sh`. Every image of a release has the same tag. So build and push
   every lab image under the new tag (vaeda too), not only the image you changed.
3. If you changed a `.yml` file, make new lock files. The published image is built from the lock files, not the `.yml`.
    1. In `setup-containers.sh`, add `from_yml=true` to the image's entry in `how`.
    2. Build the image (step 4), then copy the lock files out of it:

        ```bash
        apptainer exec <folder>/<image>.sif cat /opt/env.lock.txt > envs/<image>.lock.txt
        apptainer exec <folder>/<image>.sif cat /opt/env.pip.txt > envs/<image>.pip.txt
        ```

    3. Remove `from_yml=true`.
4. Build the image from the lock files:

    ```bash
    bin/helpers/setup-containers.sh --build --force --dest <folder> <image>
    ```

    The script knows the build arguments of each image (for example, `scanpy` needs a compiler during the build). The
    plain `apptainer build` command is in the header of `containers/conda.def`. The build writes the licence files into
    `/licenses/` itself.

5. Push each image:

    ```bash
    apptainer push <folder>/<image>.sif oras://ghcr.io/lipovseklab/scstages/<image>:<TAG>
    ```

6. Put the new sha256 of each image (`sha256sum <image>.sif`) in `setup-containers.sh`.

