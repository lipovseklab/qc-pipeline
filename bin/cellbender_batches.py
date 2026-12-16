#!/usr/bin/env python3
"""The batches of an AnnData, one per line, for CellBender's one run per batch. Reads obs only (the input may hold every
barcode of a run). Batch values name files and go into task commands, so they must be letters, digits, '_', '.', '+'
or '-'."""
import argparse
import re
import sys

import h5py
from anndata.io import read_elem

SAFE = re.compile(r'[A-Za-z0-9_.+-]+')


def build_parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--adata', required=True)
    p.add_argument('--batch-col', required=True)
    return p


def main():
    args = build_parser().parse_args()
    with h5py.File(args.adata, 'r') as f:
        obs = read_elem(f['obs'])
    batches = sorted(obs[args.batch_col].astype(str).unique())
    unsafe = [b for b in batches if not SAFE.fullmatch(b)]
    if unsafe:
        sys.exit(f'{args.batch_col} values may only hold letters, digits, _ . + - (they name files): {unsafe}. '
                 'Rename them in the AnnData first.')
    print('\n'.join(batches))


if __name__ == '__main__':
    main()
