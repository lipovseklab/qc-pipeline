#!/usr/bin/env python3
"""Inputs for the doublet callers, cut down to what they read: raw counts, the unit column, and the HVG flag.

scDblFinder gets every gene with var['highly_variable'] marking the HVGs (it uses their number); vaeda gets the HVGs
only. Both run within each unit (--unit: the batch, or a smaller unit such as a barcode well).
"""
import argparse
import logging
import sys
from pathlib import Path

import anndata as ad
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from core.plain_strings import write_plain  # noqa: E402

log = logging.getLogger('prep_doublets')
MIN_UNIT = 500    # a unit smaller than this gives the doublet model little to learn from: warn (it still runs)


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True)
    p.add_argument('--unit', required=True, help='obs column: doublets are called within each of its values')
    p.add_argument('--hvg-column', default='highly_variable_qc', help='var column marking the HVGs (TopOMetry)')
    return p


def main():
    args = build_parser().parse_args()
    adata = ad.read_h5ad(args.adata)
    sizes = adata.obs[args.unit].value_counts()
    small = sizes[sizes < MIN_UNIT]
    if len(small):
        log.warning(f'{len(small)} of {len(sizes)} {args.unit} units have fewer than {MIN_UNIT} nuclei '
                    f'(smallest: {small.idxmin()}, {small.min()}); their doublet calls are less reliable')
    hvg = adata.var[args.hvg_column].to_numpy(bool)
    slim = ad.AnnData(X=adata.X, obs=adata.obs[[args.unit]].astype(str).astype('category'),
                      var=pd.DataFrame({'highly_variable': hvg}, index=adata.var_names))
    slim.layers['counts'] = slim.X
    write_plain(slim, 'adata_scDblFinder_in.h5ad')
    write_plain(ad.AnnData(X=adata.X[:, hvg], obs=slim.obs, var=pd.DataFrame(index=adata.var_names[hvg])),
                'adata_vaeda_in.h5ad')
    log.info(f'{adata.n_obs:,} nuclei in {len(sizes)} units; {int(hvg.sum()):,} HVGs')


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
