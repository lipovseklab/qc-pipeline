#!/usr/bin/env bash
# Set up everything a run needs, in one folder: the images, the reference files and a params file that names them.
#   setup.sh --species <mouse|human> --dest <dir> [--vaeda] [--build] [--force]
# Writes
#   <dir>/containers     the images (bin/helpers/setup-containers.sh)
#   <dir>/resources      the reference files (fetch_resources.py, build_liana_resource.py, run in the images);
#                        several species can share the folder
#   <dir>/scstages.yaml  container_dir and resources_dir, for -params-file
#   <dir>/setup.log      all the output, to send with an issue
# --vaeda: also get the vaeda image (only `doublets: vaeda` or `both` needs it). --build, --force: as for
# setup-containers.sh (--force replaces images, never reference files).
# Safe to run again: each part keeps what is already there. Needs apptainer and internet; Nextflow is not needed.
set -euo pipefail

usage() { sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'; }

species=''
dest=''
vaeda=false
pass=()                                 # options for setup-containers.sh
while [[ $# -gt 0 ]]; do
    case "$1" in
        --species) [[ $# -ge 2 ]] || { echo "--species needs a name" >&2; exit 1; }; species=$2; shift ;;
        --dest) [[ $# -ge 2 ]] || { echo "--dest needs a folder" >&2; exit 1; }; dest=$2; shift ;;
        --vaeda) vaeda=true ;;
        --build|--force) pass+=("$1") ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option '$1'" >&2; usage >&2; exit 1 ;;
    esac
    shift
done
if [[ -z $species || -z $dest ]]; then
    usage
    exit 1
fi

root=$(cd "$(dirname "$0")/../.." && pwd)       # the pipeline
[[ -f $root/assets/species/$species.yaml ]] ||
    { echo "No species file assets/species/$species.yaml (choose from: $(cd "$root/assets/species" && ls ./*.yaml | sed 's|^\./||; s/\.yaml$//' | xargs))" >&2; exit 1; }
command -v apptainer > /dev/null ||
    { echo "apptainer is not on PATH: install it (https://apptainer.org/docs/admin/main/installation.html) or load its module" >&2; exit 1; }
mkdir -p "$dest"
dest=$(realpath "$dest")
containers=$dest/containers
resources=$dest/resources
params=$dest/scstages.yaml

exec > >(tee -a "$dest/setup.log") 2>&1
options="--species $species --dest $dest${pass[*]:+ ${pass[*]}}$($vaeda && echo ' --vaeda' || true)"
echo "=== setup.sh $(date '+%Y-%m-%d %H:%M:%S'): $options"

free_gb=$(( $(df -Pk "$dest" | awk 'NR == 2 {print $4}') / 1024 / 1024 ))
(( free_gb >= 15 )) ||
    echo "warning: $dest has $free_gb GB free; the images and reference files need up to 15 GB. Free some space if a step fails."

# fail <part> <what>: name the part that failed, and stop
fail() { echo "$1: $2 failed; run setup.sh again to retry" >&2; exit 1; }

# --- images
"$root/bin/helpers/setup-containers.sh" ${pass[@]+"${pass[@]}"} --dest "$containers" ||
    fail images setup-containers.sh
if $vaeda; then
    "$root/bin/helpers/setup-containers.sh" ${pass[@]+"${pass[@]}"} --dest "$containers" vaeda ||
        fail images "setup-containers.sh (vaeda)"
fi

# --- reference files, made in the images (the folders are bound, so they need not be under $HOME)
mkdir -p "$resources"
in_image() { apptainer exec --bind "$root" --bind "$dest" --pwd "$root" "$containers/$1.sif" python "${@:2}"; }
in_image programmes bin/helpers/fetch_resources.py --species "$species" --outdir "$resources" ||
    fail resources fetch_resources.py
liana=$(grep -E '^\s+liana:' "$root/assets/species/$species.yaml" | awk '{print $2}' || true)
if [[ -z $liana ]]; then
    echo "The species file names no ligand-receptor resource: the communication stage has none to use"
elif [[ -e $resources/$liana ]]; then
    echo "$resources/$liana already exists, skipping"
else
    in_image communication bin/helpers/build_liana_resource.py --species "$species" --out "$resources/$liana" \
        --cache-dir "$resources/build_cache" || fail resources build_liana_resource.py
fi

# --- params file
want=$(printf 'container_dir: %s\nresources_dir: %s\n' "$containers" "$resources")
if [[ ! -e $params ]]; then
    printf '%s\n' "$want" > "$params"
elif [[ $(cat "$params") != "$want" ]]; then
    echo "settings: $params exists with other values; it was not changed." >&2
    echo "--- it holds:" >&2
    cat "$params" >&2
    echo "--- this setup needs:" >&2
    printf '%s\n' "$want" >&2
    echo "Edit $params to hold the second version, or remove it and run setup.sh again." >&2
    exit 1
fi

version=$(grep -E "^\s*version\s*=" "$root/nextflow.config" | head -1 | sed -E "s/.*'(.*)'.*/\1/")
cat <<EOF
Setup done.
  Images:         $containers
  Resource files: $resources ($species)
  Settings:       $params
Test the setup:
  nextflow run lipovseklab/scstages -r v$version -profile test,local -params-file $params
For your own data, copy the two lines from scstages.yaml into your params file.
EOF
