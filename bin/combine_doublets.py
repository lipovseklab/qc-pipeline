#!/usr/bin/env python3
import argparse
import anndata as ad
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from obs_table import ObsTableError, match_to_obs, read_obs_table
from plain_strings import write_plain


def add_doublet_results(adata, results_csv):
    # matched by barcode: a method may write its cells in another order (vaeda writes them batch by batch)
    table = read_obs_table(results_csv)
    colname = table.columns[0]
    calls = match_to_obs(table[colname], adata.obs_names, results_csv)
    odd = sorted(set(calls) - {'singlet', 'doublet'})
    if odd:   # would otherwise become NaN and count as singlets in doublet_union
        raise ObsTableError(f'{results_csv}: calls must be singlet or doublet; found {odd[:5]}')
    adata.obs[colname] = pd.Categorical(calls, ordered=True, categories=['singlet', 'doublet'])
    return colname


def _to_bool(series):
    if series.dtype.name == 'category' or series.dtype == object:
        return series == 'doublet'
    return series.astype(bool)


def find_doublet_union(adata, doublet_columns):
    bool_df = adata.obs[doublet_columns].apply(_to_bool)
    adata.obs['doublet_union'] = pd.Categorical((bool_df.sum(axis=1) >= 1).map({True: 'doublet', False: 'singlet'}),
                                                categories=['singlet', 'doublet'])


def plot_doublets(adata, doublet_columns, basis='projection'):
    sc.pl.embedding(
        adata,
        basis=basis,
        color=doublet_columns,
        palette={'singlet': 'gray', 'doublet': 'red'},
        alpha=0.6,
        frameon=False,
        show=False,
    )
    plt.savefig('doublets_comparison.png')
    plt.close()


def report_doublets(adata, doublet_columns, batch=None):
    for column in doublet_columns:
        is_doublet = _to_bool(adata.obs[column])
        print(f'Total doublets - {column} : {is_doublet.sum():,}')
        if batch:
            print(f'Doublets per {batch} - {column} :')
            for group in adata.obs[batch].unique():
                print(f'  {group} : {is_doublet[adata.obs[batch] == group].sum():,}')


def build_parser():
    p = argparse.ArgumentParser()
    p.add_argument('--adata', required=True)
    p.add_argument('--scdblfinder-csv', required=False)
    p.add_argument('--vaeda-csv', required=False)
    p.add_argument('--batch', required=True)
    return p


def main():
    args = build_parser().parse_args()

    adata = ad.read_h5ad(args.adata)
    arg_csvs = [csv for csv in [args.vaeda_csv, args.scdblfinder_csv] if csv is not None]
    if not arg_csvs:
        raise SystemExit('no doublet calls given (--scdblfinder-csv and/or --vaeda-csv)')

    # the union uses only the calls of this run, not doublet columns an earlier run left in obs
    doublet_columns = [add_doublet_results(adata, csv) for csv in arg_csvs]
    find_doublet_union(adata, doublet_columns)
    doublet_columns = doublet_columns + ['doublet_union']

    plot_doublets(adata, doublet_columns=doublet_columns)
    report_doublets(adata, doublet_columns, batch=args.batch)
    write_plain(adata, 'adata_doublets.h5ad')


if __name__ == '__main__':
    main()
