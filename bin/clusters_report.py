#!/usr/bin/env python3
"""The clusters report: one self-contained HTML page per scope of the clusters stage. Tabs: Overview, Projection,
TopOMetry, Explore obs, Clusters, Methods, Provenance, References.

Reads the scope's AnnData (bin/clusters.py finish: clusters, support, maps, uns['clusters…']) and the scope's tables
folder (combine and DGE tables). gep_lib/clusters_page.py builds the payload; the page is the cNMF report's page
without the programme tabs.

Writes clusters_report[_<scope>].html in the current directory.
"""
import argparse
import datetime
import logging
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from gep_lib import clusters_page  # noqa: E402

log = logging.getLogger('clusters_report')


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True, help='the scope\'s AnnData from the clusters stage')
    p.add_argument('--tables', required=True, type=Path, help='folder with the scope\'s clusters tables')
    p.add_argument('--scope', default='', help='subset name; empty for the whole data')
    p.add_argument('--replicate', default='', help='obs column of the replicate; empty = none')
    p.add_argument('--max-cells', type=int, default=30000, help='nuclei drawn on maps (a sample; display limit)')
    p.add_argument('--version', default='', help='pipeline version, for Provenance')
    p.add_argument('--command', default='', help='the pipeline command line, for Provenance')
    p.add_argument('--out', default='')
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    record = clusters_page.key('clusters', args.scope)
    out = args.out or f'{record.replace("clusters", "clusters_report", 1)}.html'
    adata = ad.read_h5ad(args.adata)
    if record not in adata.uns:
        raise SystemExit(f'{args.adata} has no uns[{record!r}]: it is not the clusters stage\'s AnnData of this scope')
    payload = clusters_page.build_payload(adata, args.tables, scope=args.scope, replicate=args.replicate,
                                          max_cells=args.max_cells)
    rec = clusters_page.plain(dict(adata.uns[record]))
    versions = {**{k: str(v) for k, v in dict(rec.get('versions', {})).items()},
                **clusters_page.r_versions(rec.get('fit_info', ''))}
    run = {'command': args.command or ' '.join(sys.argv),
           'settings': {**dict(rec.get('settings', {})),
                        **{f'topometry.{k}': v for k, v in dict(rec.get('topometry_settings', {})).items()},
                        'report.nuclei on maps': len(payload['cells']['x'])},
           'versions': {'pipeline': args.version, 'anndata': version('anndata'), 'pandas': pd.__version__, **versions},
           'inputs': {'AnnData': {'path': Path(args.adata).name, 'nuclei': adata.n_obs, 'genes': adata.n_vars},
                      'tables': {'path': args.tables.name}},
           'date': datetime.datetime.now().strftime('%Y-%m-%d %H:%M')}
    title = f'Clusters report: {args.scope}' if args.scope else 'Clusters report'
    html = clusters_page.render(payload, title, run, versions)
    Path(out).write_text(html, encoding='utf-8')
    log.info(f'{out}: {len(html) / 1e6:.1f} MB')


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
