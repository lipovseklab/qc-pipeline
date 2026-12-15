#!/usr/bin/env python3
"""Download the reference files the GEP analysis needs, once per species, on a machine with internet (e.g. a login
node). The species file (assets/species/<species>.yaml, `resources:`) names each file and the GO gene sets' URL, so
this script and the pipeline look for the same names.

    python bin/helpers/fetch_resources.py [--species mouse] [--outdir assets/resources] [--progeny_top 500]

Then run the pipeline with --resources_dir set to the same folder (default: the pipeline's assets/resources).

Writes (names from the species file)
- go_gmt: Bader lab GO biological process gene sets (Gene Ontology, CC BY 4.0), from go_gmt_url.
- progeny: PROGENy pathway footprints (Schubert et al. 2018; from OmniPath via decoupler), the top 500 genes per
  pathway, as recommended for single-cell data (Holland et al. 2020). Licence: Apache 2.0.
- collectri: CollecTRI transcription factor network (Müller-Dott et al. 2023; from OmniPath via decoupler; human
  natively, other species translated). A composite resource: its source databases keep their own licences.

Not this script: the communication stage's ligand-receptor resource (resources: liana). Build it once with
bin/helpers/build_liana_resource.py, in the communication image; the last line it logs gives the command.

The files are not part of the repository; compute nodes may not have internet access, so the analysis reads these
files instead of downloading anything. See docs/programmes.md for how they are used.

References
- Schubert M et al. (2018). Nat Commun 9:20. doi:10.1038/s41467-017-02391-6 (PROGENy)
- Holland CH et al. (2020). Genome Biol 21:36. doi:10.1186/s13059-020-1949-z (PROGENy on single-cell data)
- Müller-Dott S et al. (2023). Nucleic Acids Res 51:10934-10949. doi:10.1093/nar/gkad841 (CollecTRI)
- Badia-i-Mompel P et al. (2022). Bioinform Adv 2:vbac016. doi:10.1093/bioadv/vbac016 (decoupler)
"""
import argparse
import logging
import os
import re
import sys
import tempfile
import urllib.request
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # bin/, for core
from core.log import setup_logging  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]      # the pipeline: assets/species, assets/resources
log = logging.getLogger('fetch_resources')


def species_resources(species: str) -> dict:
    """The species file's `resources:` (file names, and go_gmt_url). `species`: a name in assets/species, or a .yaml."""
    path = Path(species) if species.endswith('.yaml') else ROOT / 'assets' / 'species' / f'{species}.yaml'
    if not path.exists():
        raise SystemExit(f'no species file {path}')
    res = (yaml.safe_load(path.read_text()) or {}).get('resources') or {}
    for k, v in res.items():
        if k != 'go_gmt_url' and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.+-]*', str(v)):
            raise SystemExit(f'{path.name}: resources.{k} must be a file name, got {v!r}')
    return res


def write_atomically(path: Path, write) -> None:
    """Call `write(temporary path)`, then rename the result to `path`, so an interrupted download leaves no partial file
    that looks complete."""
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f'.{path.name}.', suffix='.part')
    os.close(fd)
    try:
        write(tmp)
        # mkstemp creates the file readable by its owner only; give it the usual mode (0666 minus the umask), so other
        # accounts on a shared filesystem can read the resource
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def fetch(path: Path, write) -> None:
    if path.exists():
        log.info(f'{path} already exists, skipping')
        return
    write_atomically(path, write)
    log.info(f'Wrote {path}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--species', default='mouse', help='a species in assets/species, or a species .yaml (default mouse)')
    p.add_argument('--outdir', default=str(ROOT / 'assets' / 'resources'),
                   help='where the files go; the pipeline\'s resources_dir (default: the pipeline\'s assets/resources)')
    p.add_argument('--progeny_top', type=int, default=500, help='PROGENy genes per pathway (default 500)')
    args = p.parse_args()
    res = species_resources(args.species)
    organism = Path(args.species).stem          # decoupler's organism name: human, mouse, ...
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    if res.get('go_gmt'):
        url = res.get('go_gmt_url')
        if not url:
            raise SystemExit(f'the species file names go_gmt ({res["go_gmt"]}) but not go_gmt_url')
        fetch(out / res['go_gmt'], lambda tmp: urllib.request.urlretrieve(url, tmp))
    if res.get('collectri'):
        def collectri(tmp):
            import decoupler as dc
            dc.op.collectri(organism=organism, verbose=True).to_parquet(tmp)
        fetch(out / res['collectri'], collectri)
    if res.get('progeny'):
        top = re.search(r'top(\d+)', res['progeny'])
        if top and int(top.group(1)) != args.progeny_top:
            raise SystemExit(f'--progeny_top {args.progeny_top}, but the species file names {res["progeny"]}')

        def progeny(tmp):
            import decoupler as dc
            dc.op.progeny(organism=organism, top=args.progeny_top, verbose=True).to_parquet(tmp)
        fetch(out / res['progeny'], progeny)

    if res.get('liana'):
        log.info('The communication stage\'s ligand-receptor resource is not downloaded: build it once with\n'
                 f'  apptainer exec <container_dir>/communication.sif python bin/helpers/build_liana_resource.py '
                 f'--species {organism} --out {out / res["liana"]}\n(docs/communication.md)')


if __name__ == '__main__':
    setup_logging()
    main()
