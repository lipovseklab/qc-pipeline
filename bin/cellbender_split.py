#!/usr/bin/env python3
"""One batch of an AnnData, for its CellBender run: writes adata_split_<batch>.h5ad (X only)."""
import argparse
import logging

import anndata as ad

from core.log import setup_logging
from core.plain_strings import write_plain

log = logging.getLogger('cellbender_split')


def build_parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--adata', required=True)
    p.add_argument('--batch', required=True)
    p.add_argument('--batch-col', required=True)
    return p


def main():
    args = build_parser().parse_args()
    # the raw counts are in X: the matrix the contract check tested (bin/core/contracts.py, stages cellbender and qc)
    adata = ad.read_h5ad(args.adata)
    # the split file keeps X only: CellBender reads layers['counts'] before X, and has no use for .raw. Dropped before
    # the batch is copied, so they are never copied
    adata.raw = None
    for layer in list(adata.layers):
        del adata.layers[layer]
    bdata = adata[adata.obs[args.batch_col].astype(str) == args.batch].copy()
    write_plain(bdata, f'adata_split_{args.batch}.h5ad')
    log.info(f'{args.batch}: {bdata.n_obs:,} nuclei')


if __name__ == '__main__':
    setup_logging()
    main()
