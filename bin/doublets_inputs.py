#!/usr/bin/env python3
"""Inputs for the doublet callers, cut down to what they read: raw counts, the unit column, and the HVG flag.

scDblFinder gets every gene with var['highly_variable'] marking the HVGs (it uses their number), one file per unit:
scDblFinder_in_<k>.h5ad, k the unit's place (1-based) in the categories of the unit column, and barcodes.txt (every
nucleus, in order). vaeda gets the HVGs only, in one file. Both run within each unit (--unit: the batch, or a smaller
unit such as a barcode well).
"""
import argparse
import logging

import anndata as ad
import pandas as pd

from core.log import setup_logging
from core.plain_strings import write_plain

log = logging.getLogger('doublets_inputs')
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
    # k: the unit's place among the categories, which is the factor level order R reads (bin/doublets_scdblfinder.R)
    units = slim.obs[args.unit]
    for k, unit in enumerate(units.cat.categories, start=1):
        write_plain(slim[(units == unit).to_numpy()], f'scDblFinder_in_{k:04d}.h5ad')
    with open('barcodes.txt', 'w') as f:
        f.write('\n'.join(slim.obs_names) + '\n')
    write_plain(ad.AnnData(X=adata.X[:, hvg], obs=slim.obs, var=pd.DataFrame(index=adata.var_names[hvg])),
                'adata_vaeda_in.h5ad')
    log.info(f'{adata.n_obs:,} nuclei in {len(sizes)} units; {int(hvg.sum()):,} HVGs')


if __name__ == '__main__':
    setup_logging()
    main()
