#!/usr/bin/env bash
# Get the pipeline's container images (run from anywhere in a clone of this repo).
#   setup-containers.sh [--build] [--force] [--dest DIR] [image ...]
# --dest: where the .sif images go (default: the clone's containers/). Use the folder the profile's container_dir
#   points to, e.g. on Myriad: setup-containers.sh --dest ~/Scratch/containers
#   images: cellbender qc clusters programmes communication r-clustering vaeda (default: all but vaeda, which
#   only `doublets: vaeda` or `both` needs: add it by name, e.g. setup-containers.sh --dest ~/Scratch/containers vaeda)
# By default every image is downloaded: ours from the lab's GitHub registry (ghcr.io, a few minutes), each checked
# against its sha256 below, the others from their public registries. --build builds ours from containers/*.def instead
# (an hour or more, and needs `apptainer build` to work on the machine).
# Images that already exist are kept, so a rerun after a failure carries on where it stopped; --force replaces them.
# Extra options for `apptainer build` (not pull) go in APPTAINER_BUILD_OPTS, e.g. on WSL, where builds can stop with
# "failed to mount binfmt_misc filesystem": APPTAINER_BUILD_OPTS=--ignore-subuid setup-containers.sh --build
# The sha256 of the images each run used is recorded in its provenance.json.
#
# Maintainers: after changing a .def (or its env file), build the image, push it with
#   apptainer push <name>.sif oras://ghcr.io/lipovseklab/qc-pipeline/<name>:<new version>
# and update the image's tag and sha256 below (sha256sum <name>.sif).
set -euo pipefail
start=$PWD                          # a relative --dest is taken from where the script was started
cd "$(dirname "$0")/../.."

declare -A how=(
    [cellbender]="pull docker://us.gcr.io/broad-dsde-methods/cellbender:0.3.2"   # cell calling
    [qc]="build containers/qc.def"                                              # cellbender join, qc, doublet inputs, outliers, QC report, clusters (Python)
    [clusters]="build containers/clusters.def"                                  # clusters (edgeR)
    [r-clustering]="build containers/r-clustering.def"                          # scDblFinder (doublets)
    [vaeda]="build containers/vaeda.def"                                        # vaeda (optional doublets)
    [programmes]="build containers/programmes.def"                              # programmes (cNMF, GEP analysis, report)
    [communication]="build containers/communication.def"                        # communication (LIANA+, report)
)
all=(cellbender qc clusters programmes communication r-clustering)    # vaeda: by name only
REGISTRY=oras://ghcr.io/lipovseklab/qc-pipeline
REGISTRY_TAG=v1.1.0                 # the tag of every image not listed in `tag`
declare -A tag=(
    [qc]=v2.0.0-dev.2
    [clusters]=v2.0.0-dev.1
    [programmes]=v2.0.0-dev.1
    [communication]=v2.0.0-dev.2
)
declare -A sha256=(                 # of the images in the registry
    [qc]=a83fe910afb9c191a23a4c4e3610da3ccbc2f86ea5cfa609fd8347d792640c29
    [clusters]=ce4eafbafb1b31f62e9d8e77344885a2217db8a1c9b4e894c436016d5977de56
    [programmes]=4fa466388c62cb0b7c6ec98009fa62ed22ec816ef38d1077030783af9655bc82
    [communication]=909f90b4a57a50786fd6611806154fbf1c0559aa62c09904580469e0e4c060bf
    [r-clustering]=118d1cd6fa57b015fcef871722d888c5680b9c6b46db41d492ece3f9a6eb92ab
    [vaeda]=fd77b5c1918c705a11c3ff793a7431fc5d1616f1c50217574566329d0a04fc6f
)

build=false
force=false
dest=$PWD/containers                # absolute, so the messages below can be pasted from anywhere
images=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --force) force=true ;;
        --build) build=true ;;
        --dest) [[ $# -ge 2 ]] || { echo "--dest needs a folder" >&2; exit 1; }
                dest=$2; [[ $dest == /* ]] || dest=$start/$dest; shift ;;
        *) [[ -n "${how[$1]+x}" ]] || { echo "Unknown image '$1' (choose from: ${all[*]} vaeda)" >&2; exit 1; }
           images+=("$1") ;;
    esac
    shift
done
[[ ${#images[@]} -gt 0 ]] || images=("${all[@]}")
mkdir -p "$dest"

for name in "${images[@]}"; do
    image=$dest/$name.sif
    if [[ -e "$image" && $force == false ]]; then
        echo "keeping $image (exists; --force to replace it)"
        continue
    fi
    read -r verb source <<< "${how[$name]}"
    # an image not yet in the registry (no sha256 below) is built
    [[ $verb == build && $build == false && -z "${sha256[$name]:-}" ]] && echo "$name is not in the registry yet: building it"
    if [[ $verb == build && $build == false && -n "${sha256[$name]:-}" ]]; then
        echo "downloading $name from ${REGISTRY#oras://}"
        # download to a temporary name, so an interrupted download never looks like a finished image on a rerun
        apptainer pull --force "$image.partial" "$REGISTRY/$name:${tag[$name]:-$REGISTRY_TAG}"
        got=$(sha256sum "$image.partial" | cut -d' ' -f1)
        if [[ $got != "${sha256[$name]}" ]]; then
            rm -f "$image.partial"
            echo "$name: the downloaded image has sha256 $got, expected ${sha256[$name]}; removed it." >&2
            echo "Try again, or build it with: $0 --build --dest $dest $name" >&2
            exit 1
        fi
        mv "$image.partial" "$image"
        # the hash cache provenance.json reads (size, modification time in ms, sha256), so no run re-hashes it
        printf '%s %s\n%s\n' "$(stat -c %s "$image")" "$(date -r "$image" +%s%3N)" "$got" > "$image.sha256" ||
            echo "warning: couldn't write $image.sha256; the first run will hash $name itself" >&2
        continue
    fi
    opts=()
    # APPTAINER_BUILD_OPTS may hold several options; `apptainer pull` rejects build-only ones such as --ignore-subuid
    [[ $verb == build ]] && read -r -a opts <<< "${APPTAINER_BUILD_OPTS:-}"
    apptainer "$verb" --force ${opts[@]+"${opts[@]}"} "$image.partial" "$source"     # a failed build stops the script (set -e)
    mv "$image.partial" "$image"
done
