#!/bin/sh
# Writes /licenses/ inside an image: the licence of every package, their licence texts, and where the build source
# and the package sources are. Publishing an image distributes GPL software (R, edgeR, igraph, ...), and GPL-3
# section 6 asks for the licence texts and the source with it.
# Run it in %post after the env is made and BEFORE `micromamba clean`: the licence texts of conda packages are only
# in the package cache.
# Usage: write_licenses.sh <image> <tag> <env prefix> <conda package cache> [<recipe files>]
#   recipe files: what the image was built from, as listed in README.md (default: the shared conda recipe and the
#   image's env, lock and pip files)
set -eu
image=$1; tag=$2; env=$3; cache=$4
recipe=${5:-"containers/conda.def, containers/write_licenses.sh, containers/pip_record.py, envs/$image.yml, envs/$image.lock.txt (the exact conda packages) and, where present, envs/$image.pip.txt (the exact PyPI versions)"}
out=${LICENSES_DIR:-/licenses}           # LICENSES_DIR: for testing the script outside a build
mkdir -p "$out/texts"

# one row per package; conda-meta keys sit at a 4-space indent, nested keys deeper
printf 'package\tversion\tlicence\tsource\n' > "$out/packages.tsv"
for meta in "$env"/conda-meta/*.json; do
    awk -F'"' '/^    "(name|version|license|channel)":/ { v[$2] = $4 }
        END { printf "%s\t%s\t%s\t%s\n", v["name"], v["version"], (v["license"] == "" ? "not given" : v["license"]), v["channel"] }' \
        "$meta" >> "$out/packages.tsv"
done

# each conda package's own licence files
if [ -d "$cache" ]; then
    for info in "$cache"/*/info; do
        pkg=$(basename "$(dirname "$info")")
        for f in "$info"/licenses "$info"/LICENSE*; do
            if [ -e "$f" ]; then mkdir -p "$out/texts/$pkg"; cp -r "$f" "$out/texts/$pkg/"; fi
        done
    done
fi

# packages pip installed (conda's own say INSTALLER=conda): list them and copy their licence files
if [ -x "$env/bin/python" ]; then
    "$env/bin/python" - "$out" >> "$out/packages.tsv" <<'PY'
import json, re, shutil, sys
from importlib import metadata
from pathlib import Path
out = Path(sys.argv[1])
for dist in metadata.distributions():
    if (dist.read_text('INSTALLER') or '').strip() != 'pip':
        continue
    m = dist.metadata
    classifiers = [c.split(' :: ')[-1] for c in m.get_all('Classifier') or [] if c.startswith('License ::')]
    licence = m.get('License-Expression') or '; '.join(classifiers) or (m.get('License') or '').splitlines()[0:1]
    licence = licence if isinstance(licence, str) else (licence[0] if licence else 'not given')
    name, version = m['Name'], dist.version
    # installed from a URL (e.g. a source archive at a fixed commit), not from PyPI: name the URL, and the commit
    # in the version column, as the version in the package's own metadata does not name the build
    direct = json.loads(dist.read_text('direct_url.json') or '{}').get('url', '')
    commit = re.search(r'/archive/([0-9a-f]{40})', direct)
    version = f'{version} (commit {commit[1][:12]})' if commit else version
    print(f'{name}\t{version}\t{licence[:80]}\t{direct if direct.startswith("https://") else "PyPI"}')
    for f in dist.files or []:
        source = Path(dist.locate_file(f))
        if not source.is_file():          # RECORD can list files that are no longer there
            continue
        if f.name.upper().startswith(('LICENSE', 'LICENCE', 'COPYING', 'NOTICE')) or 'licenses/' in str(f):
            # keep the path inside the package, so two files both called LICENSE do not overwrite each other
            target = out / 'texts' / f'{name}-{version}' / f
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(source, target)
PY
fi

cat > "$out/README.md" <<README
# Licences of the software in this image

Image \`$image\` $tag of https://github.com/lipovseklab/scstages (the pipeline code is MIT).

- \`packages.tsv\`: every package in the image, with its version, licence and where it came from.
  GPL packages: \`grep GPL /licenses/packages.tsv\`.
- \`texts/<package>/\`: each package's own licence files, as shipped with the package.

Build source, in the repository (the pipeline version whose bin/helpers/setup-containers.sh names image tag $tag):
$recipe.

Source code of the packages: every package is a public release at the version listed, from the conda channel, PyPI
or source archive URL named in packages.tsv (CRAN and Bioconductor packages come through conda-forge and bioconda);
their recipes name the upstream source. We also give the source of any GPL package in this image on request: open an
issue at https://github.com/lipovseklab/scstages/issues.
README
echo "licences: $(($(wc -l < "$out/packages.tsv") - 1)) packages, $(grep -c GPL "$out/packages.tsv" || true) GPL"
