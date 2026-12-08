#!/usr/bin/env python3
import argparse
import anndata as ad
import pandas as pd
import cellbender.remove_background.downstream as cb

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from obs_table import match_to_obs
from plain_strings import write_plain


def build_parser():
    p = argparse.ArgumentParser()
    p.add_argument('--raw-adata', required=True)
    p.add_argument('cellbender_paths', nargs='+')
    return p


def main():
    args = build_parser().parse_args()

    cellbender_paths = sorted(args.cellbender_paths)

    cell_probs_list = []
    for cellbender in cellbender_paths:
        adata_cb = cb.anndata_from_h5(cellbender)
        column = adata_cb.obs.cell_probability
        cell_probs_list.append(column)
    cell_probs_col = pd.concat(cell_probs_list)

    adata = ad.read_h5ad(args.raw_adata)
    # matched by barcode: a barcode in two batches would otherwise duplicate rows. Droplets CellBender did not
    # include get no probability (and are dropped below)
    adata.obs['cell_probability'] = match_to_obs(cell_probs_col, adata.obs_names, 'CellBender cell probabilities',
                                                 allow_missing=True)
    if adata.obs['cell_probability'].isna().all():
        raise SystemExit(f'No CellBender barcode matches the raw AnnData (e.g. raw {list(adata.obs_names[:2])}, '
                         f'CellBender {list(cell_probs_col.index[:2])})')
    write_plain(adata, 'adata_cellbender_unfiltered.h5ad')

    adata = adata[adata.obs.cell_probability > 0.5].copy()
    write_plain(adata, 'adata_cellbender_filtered.h5ad')


if __name__ == '__main__':
    main()
