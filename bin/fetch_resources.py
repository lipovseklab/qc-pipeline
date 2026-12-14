#!/usr/bin/env python3
"""Download the reference files the GEP analysis needs, once, on a machine with internet (e.g. a login node).

    python bin/fetch_resources.py [--outdir assets/resources] [--progeny_top 500] [--species mouse]

Writes
- progeny_mouse_top500.parquet: PROGENy pathway footprints (Schubert et al. 2018; mouse, from OmniPath via decoupler),
  the top 500 genes per pathway, as recommended for single-cell data (Holland et al. 2020). Licence: Apache 2.0.
- MOUSE_GO_bp_no_GO_iea_symbol.gmt: Bader lab GO biological process gene sets (Gene Ontology, CC BY 4.0).
- collectri_mouse.parquet: CollecTRI transcription factor network (Müller-Dott et al. 2023; from OmniPath via
  decoupler, translated to mouse). A composite resource: its source databases keep their own licences.
- cellchat_connectome_<species>.csv.gz: the communication stage's ligand-receptor resource (CellChatDB v2 +
  connectomeDB2020), from the pipeline's release files, checked by sha256. GPL-3.0 (a modified copy of CellChatDB).
  bin/helpers/build_liana_resource.py builds it, also for species without a release file.

The files are not part of the repository; compute nodes may not have internet access, so the analysis reads these
files instead of downloading anything. See docs/programmes.md for how they are used.
"""
import argparse
import hashlib
import os
import tempfile
import urllib.request
from pathlib import Path

GMT_URL = 'https://download.baderlab.org/EM_Genesets/current_release/Mouse/symbol/GO/MOUSE_GO_bp_no_GO_iea_symbol.gmt'
# the built LIANA resource per species: (release file URL, sha256). Empty until the files are published.
LIANA_RELEASE = {}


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


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--outdir', default='assets/resources')
    p.add_argument('--progeny_top', type=int, default=500, help='PROGENy genes per pathway (default 500)')
    p.add_argument('--species', default='mouse', help='species of the LIANA resource (default mouse)')
    args = p.parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    gmt = out / GMT_URL.rsplit('/', 1)[1]
    if gmt.exists():
        print(f'{gmt} already exists, skipping')
    else:
        print(f'Downloading {GMT_URL}')
        write_atomically(gmt, lambda tmp: urllib.request.urlretrieve(GMT_URL, tmp))

    tf = out / 'collectri_mouse.parquet'
    if tf.exists():
        print(f'{tf} already exists, skipping')
    else:
        import decoupler as dc
        net = dc.op.collectri(organism='mouse', verbose=True)
        write_atomically(tf, net.to_parquet)
        print(f'Wrote {tf}')

    pathways = out / f'progeny_mouse_top{args.progeny_top}.parquet'
    if pathways.exists():
        print(f'{pathways} already exists, skipping')
    else:
        import decoupler as dc
        net = dc.op.progeny(organism='mouse', top=args.progeny_top, verbose=True)
        write_atomically(pathways, net.to_parquet)
        print(f'Wrote {pathways}')

    fetch_liana(out, args.species)


def fetch_liana(out: Path, species: str) -> None:
    path = out / f'cellchat_connectome_{species}.csv.gz'
    if path.exists():
        print(f'{path} already exists, skipping')
        return
    if species not in LIANA_RELEASE:
        print(f'No release file of the LIANA resource for {species} yet: build it with '
              f'bin/helpers/build_liana_resource.py --species {species}, or set communication_resource')
        return
    url, expected = LIANA_RELEASE[species]

    def get(tmp):
        urllib.request.urlretrieve(url, tmp)
        got = hashlib.sha256(Path(tmp).read_bytes()).hexdigest()
        if got != expected:
            raise SystemExit(f'{url}: sha256 {got}, expected {expected}; not saved')

    print(f'Downloading {url}')
    write_atomically(path, get)


if __name__ == '__main__':
    main()
