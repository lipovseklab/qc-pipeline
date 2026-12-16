#!/usr/bin/env python3
"""The programmes report: one self-contained HTML page per scope of the programmes stage. Tabs: Overview, Projection,
Explore obs, Programmes (Choosing k, Overview, GEP explorer, Within a cluster, Usage, Heatmaps), Methods, Provenance,
References.

Reads the scope's AnnData (bin/programmes.py finish: usage, uns['programmes…']) and the folder with the scope's
tables (CSV.gz). reports/programmes_page.py builds the payload.

Writes programmes_report[_<scope>].html in the current directory.
"""
import argparse
import datetime
import logging
import sys
from pathlib import Path

import anndata as ad

from core.log import setup_logging
from reports import programmes_page as page
from reports.report import safe_command

log = logging.getLogger('programmes_report')


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True, help='the scope\'s AnnData from the programmes stage')
    p.add_argument('--tables', required=True, type=Path, help='folder with the scope\'s programmes tables')
    p.add_argument('--scope', default='', help='subset name; empty for the whole data')
    p.add_argument('--replicate', default='', help='obs column of the replicate; empty = none')
    p.add_argument('--sample', default='', help='obs column of the sample; empty = none (Projection maps)')
    p.add_argument('--group', default='', help='obs column that splits heatmap rows into blocks; empty = none')
    p.add_argument('--max-cells', type=int, default=30000, help='nuclei drawn on maps (a sample; display limit)')
    p.add_argument('--anti-rho', type=float, default=page.ANTI_RHO,
                   help='two GEPs are anti-correlated in a cluster when Spearman rho of usage < -anti_rho (display)')
    p.add_argument('--version', default='', help='pipeline version, for Provenance')
    p.add_argument('--command', default='', help='the pipeline command line, shown in Provenance')
    p.add_argument('--out', default='')
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    record = page.key('programmes', args.scope)
    out = args.out or f'{record.replace("programmes", "programmes_report", 1)}.html'
    adata = ad.read_h5ad(args.adata)
    if record not in adata.uns:
        raise SystemExit(f'{args.adata} has no uns[{record!r}]: it is not the programmes stage\'s AnnData of this '
                         'scope')
    payload = page.build_payload(adata, args.tables, scope=args.scope, replicate=args.replicate, group=args.group,
                                 sample=args.sample, max_cells=args.max_cells, anti_rho=args.anti_rho)
    rec = page.plain(dict(adata.uns[record]))
    run = page.run_record(adata, rec, payload, adata_path=args.adata, tables=args.tables,
                          command=safe_command(sys.argv), pipeline_command=args.command, pipeline_version=args.version,
                          date=datetime.datetime.now().strftime('%Y-%m-%d %H:%M'))
    title = f'Programmes report: {args.scope}' if args.scope else 'Programmes report'
    html = page.render(payload, title, run, rec.get('versions', {}))
    Path(out).write_text(html, encoding='utf-8')
    log.info(f'{out}: {len(html) / 1e6:.1f} MB')


if __name__ == '__main__':
    setup_logging()
    main()
