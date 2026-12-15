#!/usr/bin/env bash
# Get the pipeline's container images (run from anywhere in a clone of this repo).
#   setup-containers.sh [--build] [--force] [--dest DIR] [image ...]
# --dest: where the .sif images go (default: the clone's containers/). Use the folder the profile's container_dir
#   points to, e.g. on Myriad: setup-containers.sh --dest ~/Scratch/containers
#   images: cellbender scanpy clusters doublets programmes communication vaeda (default: all but vaeda, which
#   only `doublets: vaeda` or `both` needs: add it by name, e.g. setup-containers.sh --dest ~/Scratch/containers vaeda)
# By default every image is downloaded: ours from the lab's GitHub registry (ghcr.io, a few minutes), each checked
# against its sha256 below, the others from their public registries. --build builds ours instead (an hour or more, and
# needs `apptainer build` to work on the machine): every conda image from containers/conda.def and its lock files in
# envs/, vaeda by adding /licenses/ to the published v1.1.0 image (no rebuild of its software; below).
# Every image of ours holds /licenses/ (the licence of each package, their licence texts, where the sources are).
# Images that already exist are kept, so a rerun after a failure carries on where it stopped; --force replaces them.
# Extra options for `apptainer build` (not pull) go in APPTAINER_BUILD_OPTS, e.g. on WSL, where builds can stop with
# "failed to mount binfmt_misc filesystem": APPTAINER_BUILD_OPTS=--ignore-subuid setup-containers.sh --build
# The sha256 of the images each run used is recorded in its provenance.json.
#
# Maintainers: after changing a recipe or an env file, set a new TAG, build with --build --force, push each image with
#   apptainer push <name>.sif oras://ghcr.io/lipovseklab/scstages/<name>:<TAG>
# and update its sha256 below (sha256sum <name>.sif). A changed envs/<name>.yml: build once with from_yml=true in
# `how`, copy /opt/env.lock.txt (and /opt/env.pip.txt) out of the image into envs/<name>.lock.txt (.pip.txt), remove
# from_yml and build again: the published image is built from the lock files.
set -euo pipefail
start=$PWD                          # a relative --dest is taken from where the script was started
cd "$(dirname "$0")/../.."

# how to get each image: pull <URI>, conda [<build argument>=<value> ...] (containers/conda.def), or vaeda
declare -A how=(
    [cellbender]="pull docker://us.gcr.io/broad-dsde-methods/cellbender:0.3.2"   # cell calling
    [scanpy]="conda build_packages=g++"     # cellbender join, qc, doublet inputs, outliers, QC report, clusters (Python); g++ builds nmslib
    [clusters]="conda"                      # clusters (edgeR)
    [doublets]="conda"                      # scDblFinder (doublets)
    [programmes]="conda"                    # programmes (cNMF, GEP analysis, report)
    [communication]="conda"                 # communication (LIANA+, report)
    [vaeda]="vaeda"                         # vaeda (optional doublets): the v1.1.0 image with /licenses/ added
)
all=(cellbender scanpy clusters doublets programmes communication)    # vaeda: by name only
REGISTRY=oras://ghcr.io/lipovseklab/scstages
TAG=v2.0.0-dev.3                    # every image of ours has this tag
declare -A sha256=(                 # of the images in the registry (tag TAG)
    [scanpy]=c382b8c7bdec37a28403ab2af1eda62be709dc8ab93c249fe54b2fbbac990e05
    [clusters]=b2f683519c013c94fa5048d1978ed05ab1b720eff2622e80e3ea4746ddd53f58
    [doublets]=204565d7dcc9880ab71292e1c00ccb68eb6b231bf1b0245511a7fa3d00e35e01
    [programmes]=cf8ee7f44529cdea34c4d5192d4a738b8b2b4986ca2c5a6e3b3ae2920cd2cbaf
    [communication]=3146479f3571eed668f27f2158b198cccb58554c5eb8db62f84f71042653605e
    [vaeda]=4659b9dccded81b58c4cfa5a49dd7b044f0779fab7f45ee2e17ddb72f159d174
)
# vaeda: the published v1.1.0 image (built from containers/vaeda-base.def; no lock file, so it is not rebuilt), checked
# before use. /licenses/ is added in a sandbox, which needs no fakeroot (the image's files keep their owners).
VAEDA_BASE=oras://ghcr.io/lipovseklab/qc-pipeline/vaeda:v1.1.0
VAEDA_BASE_SHA256=fd77b5c1918c705a11c3ff793a7431fc5d1616f1c50217574566329d0a04fc6f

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

# pull_checked <URI> <file> <sha256>: download to <file>; remove it and fail if its sha256 is not the one given
pull_checked() {
    apptainer pull --force "$2" "$1"
    local got
    got=$(sha256sum "$2" | cut -d' ' -f1)
    if [[ $got != "$3" ]]; then
        rm -f "$2"
        echo "$1: the downloaded image has sha256 $got, expected $3; removed it." >&2
        return 1
    fi
}

for name in "${images[@]}"; do
    image=$dest/$name.sif
    if [[ -e "$image" && $force == false ]]; then
        echo "keeping $image (exists; --force to replace it)"
        continue
    fi
    read -r verb rest <<< "${how[$name]}"
    # an image not yet in the registry (no sha256 below) is built
    [[ $verb != pull && $build == false && -z "${sha256[$name]:-}" ]] && echo "$name is not in the registry yet: building it"
    if [[ $verb != pull && $build == false && -n "${sha256[$name]:-}" ]]; then
        echo "downloading $name from ${REGISTRY#oras://}"
        # download to a temporary name, so an interrupted download never looks like a finished image on a rerun
        pull_checked "$REGISTRY/$name:$TAG" "$image.partial" "${sha256[$name]}" ||
            { echo "Try again, or build it with: $0 --build --dest $dest $name" >&2; exit 1; }
        mv "$image.partial" "$image"
        # the hash cache provenance.json reads (size, modification time in ms, sha256), so no run re-hashes it
        printf '%s %s\n%s\n' "$(stat -c %s "$image")" "$(date -r "$image" +%s%3N)" "${sha256[$name]}" > "$image.sha256" ||
            echo "warning: couldn't write $image.sha256; the first run will hash $name itself" >&2
        continue
    fi
    if [[ $verb == pull ]]; then
        apptainer pull --force "$image.partial" "$rest"
        mv "$image.partial" "$image"
        continue
    fi
    # APPTAINER_BUILD_OPTS may hold several options, e.g. --ignore-subuid
    read -r -a opts <<< "${APPTAINER_BUILD_OPTS:-}"
    args=(--build-arg "tag=$TAG")
    if [[ $verb == conda ]]; then
        args+=(--build-arg "image=$name")
        for a in $rest; do args+=(--build-arg "$a"); done
    else                                # vaeda: the checked v1.1.0 image with /licenses/ added
        base=$dest/vaeda-v1.1.0.sif
        if [[ ! -e $base ]]; then
            pull_checked "$VAEDA_BASE" "$base.partial" "$VAEDA_BASE_SHA256" || exit 1
            mv "$base.partial" "$base"
        elif [[ $(sha256sum "$base" | cut -d' ' -f1) != "$VAEDA_BASE_SHA256" ]]; then
            echo "$base is not the published vaeda v1.1.0 image (sha256 differs): remove it and run again" >&2
            exit 1
        fi
        sandbox=$dest/vaeda.sandbox
        rm -rf "$sandbox"
        apptainer build ${opts[@]+"${opts[@]}"} --sandbox "$sandbox" "$base"
        cp containers/write_licenses.sh "$sandbox/opt/"
        apptainer exec --writable --no-home "$sandbox" sh /opt/write_licenses.sh vaeda "$TAG" /opt/env /nonexistent \
            "containers/vaeda-base.def and envs/vaeda.yml (the v1.1.0 image, sha256 $VAEDA_BASE_SHA256), with /licenses/ added by bin/helpers/setup-containers.sh"
        rm "$sandbox/opt/write_licenses.sh"
        apptainer build --force ${opts[@]+"${opts[@]}"} "$image.partial" "$sandbox"
        rm -rf "$sandbox"
        mv "$image.partial" "$image"
        continue
    fi
    apptainer build --force ${opts[@]+"${opts[@]}"} "${args[@]}" "$image.partial" containers/conda.def   # a failed build stops the script (set -e)
    mv "$image.partial" "$image"
done
