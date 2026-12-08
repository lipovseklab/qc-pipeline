#!/usr/bin/env python3
"""Add the simple cell types (if given) to the TopOMetry AnnData, plot the clusterings of TopOMetry's chosen latent
space next to them, and write the input for the clustree plot (bin/clustree_series.R).

Writes adata_clusters.h5ad, cluster_comparison_on_embedding.png, cluster_table.csv and clustree_series.txt.
"""
import argparse
import sys
from pathlib import Path

import anndata as ad
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from cluster_series import plot_comparison, series_columns, series_for_basis, write_clustree_input
from obs_table import read_obs_column
from plain_strings import write_plain


def build_parser():
    p = argparse.ArgumentParser()
    p.add_argument('--adata', required=True)
    p.add_argument('--celltype-csv', required=False, help='simple cell types (cell_typing.py); optional')
    p.add_argument('--descriptor', required=False)
    return p


def main():
    args = build_parser().parse_args()

    adata = ad.read_h5ad(args.adata)
    # new simple cell types replace the ones of an earlier run, which are kept under a suffix; without a new
    # celltype_csv the earlier labels stay as they are
    if args.celltype_csv:
        tag = 'qc' if args.descriptor == 'postqc' else f'before_{args.descriptor}'
        for key in ['shc_clusters', 'predicted_celltype']:
            if key in adata.obs:
                adata.obs[f'{key}_{tag}'] = adata.obs[key]
                del adata.obs[key]
        # matched by barcode; the file may cover more nuclei than this AnnData. Nuclei without a row get no type.
        ctype = read_obs_column(args.celltype_csv, 'predicted_celltype', adata.obs_names, allow_extra=True,
                                allow_missing=True)
        if ctype.isna().all():
            raise SystemExit(f'{args.celltype_csv}: no barcode matches the AnnData (e.g. {list(adata.obs_names[:3])})')
        if ctype.isna().any():
            print(f'WARNING: {int(ctype.isna().sum()):,} of {adata.n_obs:,} nuclei have no row in {args.celltype_csv}')
        adata.obs['predicted_celltype'] = ctype.astype('category')

    # the clusterings of the latent space TopOMetry chose (adata.uns['basis'])
    series = series_for_basis(adata.uns['basis'])
    cluster_cols = series_columns(adata.obs, series[1])
    print(f"latent space chosen by topometry: {adata.uns['basis']} -> {series[0]} ({len(cluster_cols)} resolutions)")
    if not cluster_cols:
        raise SystemExit(f"No {series[1]}* columns in {args.adata} for latent space {adata.uns['basis']}")

    colours = ['predicted_celltype'] if 'predicted_celltype' in adata.obs.columns else []
    plot_comparison(adata, colours, cluster_cols, 'projection', 'cluster_comparison_on_embedding.png')
    write_clustree_input(adata, [series])

    write_plain(adata, 'adata_clusters.h5ad')


if __name__ == '__main__':
    main()
