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

[[ $species =~ ^[A-Za-z0-9_-]+$ ]] || { echo "--species takes a name from assets/species, e.g. mouse" >&2; exit 1; }
root=$(cd "$(dirname "$0")/../.." && pwd)       # the pipeline
[[ -f $root/assets/species/$species.yaml ]] ||
    { echo "No species file assets/species/$species.yaml (choose from: $(cd "$root/assets/species" && ls ./*.yaml | sed 's|^\./||; s/\.yaml$//' | xargs))" >&2; exit 1; }
command -v apptainer > /dev/null ||
    { echo "apptainer is not on PATH: install it (https://apptainer.org/docs/admin/main/installation.html) or load its module" >&2; exit 1; }
dest=$(realpath -m "$dest")
# the pipeline refuses settings with spaces, quotes or shell characters (checkTextSettings in
# subworkflows/local/utils_pipeline), and apptainer --bind reads ',' and ':' as separators: check before downloading
unsafe='[][[:space:]'\''"`;$\|&<>()*?{}!#~,:]'
if [[ $dest =~ $unsafe ]]; then
    echo "--dest $dest: the folder may not contain spaces, quotes or the characters ; \$ | & < > ( ) * ? [ ] { } ! # ~ , :" >&2
    exit 1
fi
[[ ! $root =~ [,:] ]] || { echo "$root: apptainer cannot bind a path with ',' or ':'; move the pipeline" >&2; exit 1; }
mkdir -p "$dest"
containers=$dest/containers
resources=$dest/resources
params=$dest/scstages.yaml

exec > >(tee -a "$dest/setup.log") 2>&1
tee_pid=${!:-}                          # bash < 4.4 gives no pid for a process substitution
# on exit, let tee write the last lines (to the screen and setup.log) before the prompt comes back; keeps the exit status
trap 'exec >&- 2>&-; [[ -z $tee_pid ]] || wait "$tee_pid" 2> /dev/null || true' EXIT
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
# the file name, as fetch_resources.py reads and checks it
liana=$(in_image programmes -c 'import sys; sys.path.insert(0, "bin/helpers")
from fetch_resources import species_resources
print(species_resources(sys.argv[1]).get("liana") or "")' "$species") || fail resources "reading assets/species/$species.yaml"
if [[ -z $liana ]]; then
    echo "The species file names no ligand-receptor resource: the communication stage has none to use"
elif [[ -e $resources/$liana ]]; then
    echo "$resources/$liana already exists, skipping"
else
    echo "setup.sh builds the ligand-receptor resource $liana now (a few minutes)"
    in_image communication bin/helpers/build_liana_resource.py --species "$species" --out "$resources/$liana" \
        --cache-dir "$resources/build_cache" || fail resources build_liana_resource.py
fi
# after the LIANA build, so fetch_resources.py does not tell the user to build it by hand
in_image programmes bin/helpers/fetch_resources.py --species "$species" --outdir "$resources" ||
    fail resources fetch_resources.py

# --- params file
want=$(printf 'container_dir: %s\nresources_dir: %s\n' "$containers" "$resources")
# same_params: exit 0 if the file sets both settings to this setup's folders (other settings may be there too; the
# same folder written another way counts, but only as an absolute path: Nextflow reads a relative one from where it is
# started), 3 if not, another code if it cannot be read (the error is shown)
same_params() {
    in_image programmes -c 'import os, sys, yaml
d = yaml.safe_load(open(sys.argv[1]))
same = lambda key, folder: (isinstance(d.get(key), str) and os.path.isabs(d[key])
                            and os.path.realpath(d[key]) == os.path.realpath(folder))
sys.exit(0 if isinstance(d, dict) and same("container_dir", sys.argv[2]) and same("resources_dir", sys.argv[3]) else 3)' \
        "$params" "$containers" "$resources"
}
check=0
[[ ! -e $params ]] || same_params || check=$?
if [[ ! -e $params ]]; then
    printf '%s\n' "$want" > "$params"
elif (( check != 0 && check != 3 )); then
    fail settings "reading $params"
elif (( check == 3 )); then
    echo "settings: $params exists with other values; it was not changed." >&2
    echo "--- it holds:" >&2
    cat "$params" >&2
    echo "--- this setup needs:" >&2
    printf '%s\n' "$want" >&2
    echo "Edit $params to hold these two settings, or remove it and run setup.sh again." >&2
    exit 1
fi

version=$(grep -E "^\s*version\s*=" "$root/nextflow.config" | head -1 | sed -E "s/.*'(.*)'.*/\1/")
# a release runs from its tag; a development version (no tag yet) from this clone, whose images setup.sh got
if [[ $version == *dev* ]]; then pipeline=$(printf '%q' "$root"); else pipeline="lipovseklab/scstages -r v$version"; fi
cat <<EOF
Setup done.
  Images:         $containers
  Resource files: $resources ($species)
  Settings:       $params
Test the setup:
  nextflow run $pipeline -profile test,local -params-file $params
  (on a cluster, use its profile in place of local)
For your own data, copy the two lines from scstages.yaml into your params file.
EOF
