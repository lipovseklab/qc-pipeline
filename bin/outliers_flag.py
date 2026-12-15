#!/usr/bin/env python3
"""The outliers stage: label every nucleus with the outlier rule's results (bin/core/outliers.py). Nothing is removed.

Writes:
- adata_outliers.h5ad: obs qc_<rule>, qc_pass, qc_first_fail and qc_ambient; uns['outliers'] with the settings, the
  limits per cluster and the counts
- outliers_limits.csv: one row per cluster with its singlets, limits, nuclei that fail each rule and nuclei that pass
"""
import argparse
import json
import logging
import sys
from pathlib import Path

import anndata as ad

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from core import outliers  # noqa: E402
from core.plain_strings import write_plain  # noqa: E402

log = logging.getLogger('outliers')


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True)
    p.add_argument('--clusters', required=True, help='obs column with the QC clusters')
    p.add_argument('--doublet-column', required=True)
    p.add_argument('--metrics', required=True,
                   help='JSON: obs columns of reads, transcripts and genes per nucleus (reads may be null)')
    p.add_argument('--nmads', type=float, default=4)
    p.add_argument('--transform', choices=('log1p', 'none'), default='log1p')
    p.add_argument('--reads-max', type=float, default=75000, help='0 = no cap')
    p.add_argument('--mito-max', type=float, default=1.0)
    p.add_argument('--rrna-max', type=float, default=3.0, help='0 = no rRNA rule')
    p.add_argument('--ambient-column', default='', help='obs column with the ambient estimate; empty = no label')
    p.add_argument('--ambient-max', type=float, default=0.5)
    p.add_argument('--min-nuclei', type=int, default=10,
                   help='fewer singlets than this in a cluster: its MAD rules are not tested')
    p.add_argument('--out', default='adata_outliers.h5ad')
    p.add_argument('--limits', default='outliers_limits.csv')
    return p


def main():
    args = build_parser().parse_args()
    metrics = json.loads(args.metrics)
    adata = ad.read_h5ad(args.adata)
    obs = adata.obs
    rule = outliers.Rule(clusters=args.clusters, doublet=args.doublet_column, reads=metrics.get('reads'),
                         genes=metrics['genes'], nmads=args.nmads, transform=args.transform,
                         reads_max=args.reads_max, mito_max=args.mito_max, rrna_max=args.rrna_max,
                         min_nuclei=args.min_nuclei)
    flags, limits = outliers.flag(obs, rule)
    for col in flags:
        obs[col] = flags[col]

    # the ambient label, when the data has an ambient estimate (CellBender); a re-run drops the old label first
    ambient = None
    obs.drop(columns='qc_ambient', errors='ignore', inplace=True)
    if args.ambient_column and args.ambient_column in obs and obs[args.ambient_column].notna().any():
        obs['qc_ambient'], medians = outliers.ambient(obs, args.clusters, args.ambient_column, flags['qc_pass'],
                                                      args.ambient_max)
        flagged = sorted(medians.index[medians > args.ambient_max])
        ambient = {'column': args.ambient_column, 'max_median': args.ambient_max, 'clusters': flagged,
                   'nuclei_passing': int((obs['qc_ambient'].fillna(False) & obs['qc_pass']).sum())}
        limits['ambient_median'] = medians.reindex(limits.index)
        log.info(f'ambient label: clusters {flagged or "none"}')
    elif args.ambient_column:
        log.warning(f"no ambient estimate in obs ('{args.ambient_column}'): no ambient label")

    # per cluster: nuclei failing each rule (any order) and passing
    lab = obs[args.clusters].astype(str)
    for r in outliers.RULES:
        limits[f'fail_{r}'] = (flags[f'qc_{r}'] == 'fail').groupby(lab).sum().reindex(limits.index).astype(int)
    limits['pass'] = flags['qc_pass'].groupby(lab).sum().reindex(limits.index).astype(int)
    limits.to_csv(args.limits)

    counts = {r: {'fail': int((flags[f'qc_{r}'] == 'fail').sum()),
                  'first_fail': int((flags['qc_first_fail'] == r).sum()),
                  'not_tested': int((flags[f'qc_{r}'] == 'not tested').sum())} for r in outliers.RULES}
    adata.uns['outliers'] = {
        'settings': {'clusters': args.clusters, 'doublet_column': args.doublet_column,
                     'metrics': {k: v for k, v in metrics.items() if v}, 'nmads': args.nmads,
                     'transform': args.transform, 'reads_max': args.reads_max, 'mito_max': args.mito_max,
                     'rrna_max': args.rrna_max, 'min_nuclei': args.min_nuclei,
                     'ambient_column': args.ambient_column, 'ambient_max': args.ambient_max},
        'rules': list(outliers.RULES), 'counts': counts, 'nuclei': int(len(obs)),
        'passed': int(flags['qc_pass'].sum()), 'limits': limits.reset_index(),
        **({'ambient': ambient} if ambient else {}),
    }
    log.info(f"{int(flags['qc_pass'].sum()):,} of {len(obs):,} nuclei pass; first failing rule: "
             + ', '.join(f"{r} {c['first_fail']:,}" for r, c in counts.items()))
    write_plain(adata, args.out)


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
