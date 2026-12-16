#!/usr/bin/env python3
"""The cellbender stage's last step: CellBender's cell calls and ambient estimates onto the raw AnnData.

For each batch, cellbender_<batch>.h5 gives every analysed barcode two values:
- cell_probability: the probability that the barcode holds a nucleus
- background_fraction: the share of its counts that CellBender estimates to be ambient RNA
The script keeps the barcodes with a cell probability above --min-probability. The counts stay raw: CellBender's
corrected counts are not used.

uns['cellbender'] holds the tables of the QC report's CellBender tab, per batch:
- the number of barcodes, analysed barcodes and called nuclei, and their reads
- the knee: a sample of barcodes ranked by transcripts, with their cell probability
- the training curves
- CellBender's own metrics (cellbender_<batch>_metrics.csv)
- run: how CellBender ran, for the QC report's Methods: source 'run' (in this pipeline, with its fpr, epochs,
  learning rate, and expected cells from CellBender's own estimates or the cellbender CSV) or 'files' (cellbender_h5)
"""
import argparse
import json
import logging
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from core.log import setup_logging
from core.plain_strings import write_plain

log = logging.getLogger('cellbender')
CURVES = ('train_epoch', 'train_elbo', 'test_epoch', 'test_elbo')  # CellBender's learning curves, in its h5 metadata
KNEE_RANKS, KNEE_SAMPLE = 3000, 6000      # knee display: log-spaced ranks, plus a sample of the analysed barcodes


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True, help='the raw AnnData (every barcode)')
    p.add_argument('--batch', required=True, help='obs column with the processing batch')
    p.add_argument('--metrics', required=True,
                   help='JSON: obs columns of reads, transcripts and genes per nucleus (reads may be null)')
    p.add_argument('--h5', nargs='+', required=True, help='cellbender_<batch>.h5 files')
    p.add_argument('--cellbender-metrics', nargs='*', default=[], help='cellbender_<batch>_metrics.csv files')
    p.add_argument('--min-probability', type=float, default=0.5)
    p.add_argument('--version', default='', help='CellBender version')
    p.add_argument('--seed', type=int, default=444)
    p.add_argument('--source', choices=['run', 'files'], default=None,
                   help='run: CellBender ran in this pipeline; files: outputs made elsewhere (cellbender_h5)')
    p.add_argument('--fpr', type=float, default=None, help='with --source run: the CellBender fpr')
    p.add_argument('--epochs', type=int, default=None, help='with --source run: the CellBender epochs')
    p.add_argument('--learning-rate', type=float, default=None, help='with --source run: the learning rate')
    p.add_argument('--expected', choices=['own', 'csv'], default=None,
                   help="with --source run: expected cells and droplets from CellBender's own estimates or the CSV")
    return p


def check_run_args(parser, args):
    """--source run needs every run setting: the QC report's Methods quotes them."""
    missing = [f'--{n.replace("_", "-")}' for n in ('fpr', 'epochs', 'learning_rate', 'expected')
               if getattr(args, n) is None]
    if args.source == 'run' and missing:
        parser.error(f'--source run needs {", ".join(missing)}')


def run_record(args) -> dict:
    """How CellBender ran, for Methods. The run settings only when it ran here (uns holds no None)."""
    run = {'source': args.source, 'fpr': args.fpr, 'epochs': args.epochs, 'learning_rate': args.learning_rate,
           'expected': args.expected} if args.source == 'run' else {'source': args.source}
    return {k: v for k, v in run.items() if v is not None}


def read_h5(path: Path) -> tuple[pd.DataFrame, dict]:
    """Cell probability and background fraction per analysed barcode; the training curves."""
    with h5py.File(path, 'r') as f:
        barcodes = pd.Index(f['metadata/barcodes_analyzed'][:].astype(str))
        latents = pd.DataFrame({'cell_probability': f['droplet_latents/cell_probability'][:],
                                'background_fraction': f['droplet_latents/background_fraction'][:]}, index=barcodes)
        curves = {k: np.round(f[f'metadata/learning_curve_{k}'][:], 2).tolist() for k in CURVES
                  if f'metadata/learning_curve_{k}' in f}
    return latents[~latents.index.duplicated()], curves


def knee(obs: pd.DataFrame, transcripts: str, rng) -> pd.DataFrame:
    """Barcodes of one batch ranked by transcripts, with their probability (NaN = not analysed); a display sample."""
    o = obs.sort_values(transcripts, ascending=False)
    n = len(o)
    analysed = np.flatnonzero(o['cell_probability'].notna().to_numpy())
    take = np.unique(np.concatenate([np.unique(np.round(np.logspace(0, np.log10(n), KNEE_RANKS)).astype(int) - 1),
                                     rng.choice(analysed, min(KNEE_SAMPLE, len(analysed)), replace=False)]))
    return pd.DataFrame({'rank': take + 1, 'umis': o[transcripts].to_numpy()[take],
                         'p': o['cell_probability'].to_numpy()[take]})


def main():
    parser = build_parser()
    args = parser.parse_args()
    check_run_args(parser, args)
    metrics = json.loads(args.metrics)
    adata = ad.read_h5ad(args.adata)
    obs = adata.obs
    batch = obs[args.batch].astype(str)
    obs['cell_probability'] = np.nan
    obs['background_fraction'] = np.nan
    rng = np.random.default_rng(args.seed)
    batches, knees, curves = {}, [], {}
    # each batch's cellbender_<batch>.h5; other files (CellBender's own _filtered.h5 and _posterior.h5) are left out
    by_name = {Path(h).name.removeprefix('cellbender_').removesuffix('.h5'): Path(h) for h in args.h5}
    files = {b: by_name[b] for b in set(batch) if b in by_name}
    if set(by_name) - set(files):
        log.info(f'not a batch of the AnnData, not read: {sorted(by_name[b].name for b in set(by_name) - set(files))}')
    missing = sorted(set(batch) - set(files))
    if missing:
        raise SystemExit(f'no CellBender output for batch(es) {missing}; found {sorted(by_name)}')
    for b, path in sorted(files.items()):
        latents, curves[b] = read_h5(path)
        rows = batch == b
        found = latents.reindex(obs.index[rows])                 # matched by barcode, within the batch
        if found['cell_probability'].isna().all():
            raise SystemExit(f'{path.name}: no barcode matches batch {b} of the AnnData '
                             f'(AnnData e.g. {list(obs.index[rows][:2])}, CellBender e.g. {list(latents.index[:2])})')
        obs.loc[rows, ['cell_probability', 'background_fraction']] = found.to_numpy()
        called = rows & (obs['cell_probability'] > args.min_probability)
        batches[b] = {'barcodes': int(rows.sum()), 'analysed': int(found['cell_probability'].notna().sum()),
                      'called': int(called.sum()),
                      'reads_called': int(obs.loc[called, metrics['reads']].sum()) if metrics.get('reads') else np.nan}
        knees.append(knee(obs.loc[rows], metrics['transcripts'], rng).assign(plate=b))
        log.info(f"{b}: {batches[b]['called']:,} of {batches[b]['barcodes']:,} barcodes called")

    cb_metrics = {}
    for m in args.cellbender_metrics:
        b = Path(m).name.removeprefix('cellbender_').removesuffix('_metrics.csv')
        cb_metrics[b] = pd.read_csv(m, header=None, index_col=0).iloc[:, 0]
    keep = (obs['cell_probability'] > args.min_probability).to_numpy()
    adata = adata[keep].copy()
    adata.uns['cellbender'] = {
        'min_probability': args.min_probability, 'version': args.version,
        'batches': pd.DataFrame.from_dict(batches, orient='index').rename_axis('batch').reset_index(),
        'knee': pd.concat(knees, ignore_index=True)[['plate', 'rank', 'umis', 'p']],
        'curves': json.dumps(curves),
        **({'metrics': pd.DataFrame(cb_metrics).T.rename_axis('batch').reset_index().astype(str)}
           if cb_metrics else {}),
        **({'run': run_record(args)} if args.source else {}),
    }
    log.info(f'{adata.n_obs:,} nuclei called in {len(files)} batches')
    write_plain(adata, 'adata_cellbender.h5ad')


if __name__ == '__main__':
    setup_logging()
    main()
