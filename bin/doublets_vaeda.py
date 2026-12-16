#!/usr/bin/env python3
"""vaeda doublet calls within each unit (a batch, or a smaller unit such as a barcode well), on the HVGs.

Writes doublets_vaeda.csv (doublet_vaeda: singlet / doublet; doublet_vaeda_score) and version_vaeda.txt.
"""
import argparse
import logging
from importlib.metadata import version

import anndata as ad
import pandas as pd
import vaeda

from core.log import setup_logging

log = logging.getLogger('doublets_vaeda')


def build_parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--adata', required=True)
    p.add_argument('--unit', required=True)
    p.add_argument('--seed', type=int, default=444)
    return p


def main():
    args = build_parser().parse_args()
    adata = ad.read_h5ad(args.adata)
    parts = []
    for unit in adata.obs[args.unit].cat.categories:
        part = vaeda.vaeda(adata[adata.obs[args.unit] == unit].copy(), filter_genes=False, seed=args.seed)
        parts.append(part.obs[['vaeda_calls', 'vaeda_scores']])
        log.info(f'{unit}: {part.n_obs:,} nuclei, {(part.obs["vaeda_calls"] == "doublet").sum():,} doublets')
    pd.concat(parts).set_axis(['doublet_vaeda', 'doublet_vaeda_score'], axis=1).to_csv('doublets_vaeda.csv')
    with open('version_vaeda.txt', 'w') as f:
        f.write(version('vaeda') + '\n')


if __name__ == '__main__':
    setup_logging()
    main()
