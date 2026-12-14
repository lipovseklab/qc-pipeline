#!/usr/bin/env python3
"""The communication report: one self-contained HTML page per scope of the communication stage. Tabs: Overview,
Network, Heatmaps, Pathways (with a pathway column in the resource), Dot plot, Table, Methods, Provenance, References.
A replicate list chooses the run every tab shows.

Reads the scope's AnnData (bin/communication.py finish: uns['communication…']) and the folder with the scope's tables
(interactions, replicates, groups). gep_lib/communication_page.py builds the payload.

Writes communication_report[_<scope>].html in the current directory.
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
from communication import READ  # noqa: E402
from core.contracts import key  # noqa: E402
from reports import communication_page as page  # noqa: E402
from reports.references import cite  # noqa: E402
from reports.report import render_page  # noqa: E402

log = logging.getLogger('communication_report')
TABLES = ('interactions', 'replicates', 'groups')


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True, help='the scope\'s AnnData from the communication stage')
    p.add_argument('--tables', required=True, type=Path, help='folder with the scope\'s communication tables')
    p.add_argument('--scope', default='', help='subset name; empty for the whole data')
    p.add_argument('--version', default='', help='pipeline version, for Provenance')
    p.add_argument('--command', default='', help='the pipeline command line, for Provenance')
    p.add_argument('--out', default='')
    # display rules: a report made again from the stage's outputs may change them (no LIANA re-run)
    p.add_argument('--top-n', type=int, help='rows per sender-receiver pairing in the table (default: the run\'s '
                                               'communication_top_n; the top_n_in column keeps the run\'s)')
    p.add_argument('--top-share', type=float, default=page.TOP_SHARE,
                   help=f'overall network: each sender\'s strongest share of pairings (default {page.TOP_SHARE})')
    p.add_argument('--min-pathway', type=int, default=page.MIN_PATHWAY,
                   help=f'pathways listed: at least this many edges (default {page.MIN_PATHWAY})')
    p.add_argument('--top-pairs', type=int, default=page.TOP_PAIRS,
                   help=f'ligand-receptor pairs listed under a pathway (default {page.TOP_PAIRS})')
    return p


def references(record: dict) -> list:
    """The tools and databases behind the report. The databases are those the resource names in its 'in' column
    (the pipeline's own resource); any other resource is cited by its file name only."""
    v = record.get('versions', {})
    tools = {'LIANA+': (v.get('liana'), 'used'), 'CellPhoneDB': (None, 'used'), 'Connectome': (None, 'used'),
             'NATMI': (None, 'used'), 'SingleCellSignalR': (None, 'used'), 'robust rank aggregation': (None, 'used'),
             'Scanpy': (v.get('scanpy'), 'used'), 'anndata': (v.get('anndata'), 'used')}
    for db in record.get('databases', []):
        tools[db] = (None, 'used')
    tools['CellChat circle plot'] = (None, 'emulated')
    return cite(tools)


def main(argv=None):
    args = build_parser().parse_args(argv)
    record_key = key('communication', args.scope)
    out = args.out or f'{record_key.replace("communication", "communication_report", 1)}.html'
    adata = ad.read_h5ad(args.adata)
    if record_key not in adata.uns:
        raise SystemExit(f'{args.adata} has no uns[{record_key!r}]: it is not the communication stage\'s AnnData of '
                         'this scope')
    rec = page.plain(dict(adata.uns[record_key]))
    tables = {t: pd.read_csv(args.tables / f'{t}.csv.gz', low_memory=False, **READ)
              for t in TABLES}
    if not 0 < args.top_share <= 1:
        raise SystemExit(f'--top-share must be above 0 and at most 1, got {args.top_share}')
    top_n = args.top_n or int(rec['settings'].get('communication_top_n', 10))
    payload = page.build_payload(adata, tables, rec, top_n, args.top_share, args.min_pathway, args.top_pairs)
    payload['facts'] = page.facts(payload, rec)
    payload['methods'] = page.methods(rec, payload)
    payload['scope'] = args.scope or 'whole data'
    run = {'command': args.command or ' '.join(sys.argv),
           'settings': {k: (', '.join(map(str, val)) if isinstance(val, list) else val)
                        for k, val in rec.get('settings', {}).items()},
           'versions': {'pipeline': args.version, **{k: str(val) for k, val in rec.get('versions', {}).items()},
                        'pandas (report)': version('pandas')},
           'inputs': {'AnnData': {'path': Path(args.adata).name}, 'resource': {'path': rec['resource']},
                      'tables': {'path': args.tables.name}},
           'date': datetime.datetime.now().strftime('%Y-%m-%d %H:%M')}
    title = f'Communication report: {args.scope}' if args.scope else 'Communication report'
    html = render_page('communication_report.html.j2', 'communication_report.js', payload, title, run, references(rec))
    Path(out).write_text(html, encoding='utf-8')
    log.info(f'{out}: {len(html) / 1e6:.1f} MB')


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
