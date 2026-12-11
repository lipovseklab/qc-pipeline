#!/usr/bin/env python3
import argparse
import anndata as ad

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from plain_strings import write_plain


def build_parser():
    p = argparse.ArgumentParser()
    p.add_argument('--adata', required=True)
    p.add_argument('--batch', required=True)
    p.add_argument('--batch-col', required=True)
    return p


def main():
    args = build_parser().parse_args()
    # the raw counts are in X: the matrix the contract check tested (bin/core/contracts.py, stages cellbender and qc)
    adata = ad.read_h5ad(args.adata)
    bdata = adata[adata.obs[args.batch_col] == args.batch].copy()
    # CellBender reads layers['counts'] before X, so the split file keeps X only
    for layer in list(bdata.layers):
        del bdata.layers[layer]
    write_plain(bdata, f'adata_split_{args.batch}.h5ad')


if __name__ == '__main__':
    main()
