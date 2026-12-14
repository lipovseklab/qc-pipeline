#!/usr/bin/env python3
"""Add the doublet calls to the AnnData and write adata_doublets.h5ad.

obs columns:
- doublet_scdblfinder, doublet_vaeda: each method's call, with its score
- doublet: the call the outliers stage uses. With both methods, a nucleus is a doublet if either method calls it.

The script matches calls to nuclei by barcode, not by row order: vaeda writes its nuclei unit by unit.
uns['doublets'] records the methods, the unit, the rate and the number of doublets per method.
The script removes doublet columns from an earlier run first, so a re-run (start: doublets) keeps no old calls.
"""
import argparse
import logging
import sys
from pathlib import Path

import anndata as ad
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from core.obs_table import ObsTableError, match_to_obs, read_obs_table  # noqa: E402
from core.plain_strings import write_plain  # noqa: E402

log = logging.getLogger('doublets')
CALLS = ['singlet', 'doublet']
COLUMNS = ['doublet', 'doublet_scdblfinder', 'doublet_scdblfinder_score', 'doublet_vaeda', 'doublet_vaeda_score']


def add_calls(adata: ad.AnnData, csv: str) -> str:
    """Add one method's call and score columns; returns the call column."""
    table = read_obs_table(csv)
    call, score = table.columns[:2]
    calls = match_to_obs(table[call].astype(str), adata.obs_names, csv)
    odd = sorted(set(calls) - set(CALLS))
    if odd:                         # would otherwise count as singlets
        raise ObsTableError(f'{csv}: calls must be singlet or doublet; found {odd[:5]}')
    adata.obs[call] = pd.Categorical(calls, categories=CALLS)
    adata.obs[score] = match_to_obs(table[score], adata.obs_names, csv).astype(float)
    return call


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True)
    p.add_argument('--scdblfinder-csv')
    p.add_argument('--vaeda-csv')
    p.add_argument('--unit', required=True, help='obs column the calls were made within')
    p.add_argument('--rate', default='', help='expected doublet rate given to scDblFinder (empty: its own)')
    p.add_argument('--versions', nargs='*', default=[], help='version_<tool>.txt files of the callers')
    return p


def main():
    args = build_parser().parse_args()
    csvs = [c for c in (args.scdblfinder_csv, args.vaeda_csv) if c]
    if not csvs:
        raise SystemExit('no doublet calls given (--scdblfinder-csv and/or --vaeda-csv)')
    adata = ad.read_h5ad(args.adata)
    old = [c for c in COLUMNS if c in adata.obs]
    if old:
        log.info(f'calls from an earlier run removed: {old}')
        adata.obs = adata.obs.drop(columns=old)
    calls = [add_calls(adata, c) for c in csvs]
    is_doublet = (adata.obs[calls] == 'doublet').any(axis=1)
    adata.obs['doublet'] = pd.Categorical(is_doublet.map({True: 'doublet', False: 'singlet'}), categories=CALLS)
    counts = {c: int((adata.obs[c] == 'doublet').sum()) for c in calls + ['doublet']}
    versions = {Path(v).stem.removeprefix('version_'): Path(v).read_text().strip() for v in args.versions}
    adata.uns['doublets'] = {'methods': [c.removeprefix('doublet_') for c in calls], 'unit': args.unit,
                             'rate': args.rate, 'counts': counts, 'versions': versions}
    log.info('doublets: ' + ', '.join(f'{c} {n:,}' for c, n in counts.items()))
    write_plain(adata, 'adata_doublets.h5ad')


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
