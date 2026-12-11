#!/usr/bin/env python3
"""Check the input AnnData before a run, and list every problem at once (docs/getting-started.md, step 3).

Checks: nuclei present; unique barcodes (obs_names) and gene names (var_names); the obs columns the step needs;
raw counts (finite, non-negative whole numbers) in the matrix the step reads; mitochondrial genes (`mt-`) for the
QC and outlier steps. Writes input_check.txt (what was checked and found); exits with code 1 if anything is wrong.

  check_input.py --adata in.h5ad --step qc --columns plate,sample,tscp_count --mito
"""
import argparse
import sys

import h5py

from core.h5 import counts_matrix, counts_problems, names, read_table


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--adata', required=True)
    p.add_argument('--step', required=True)
    p.add_argument('--columns', default='', help='obs columns the step needs, comma-separated')
    p.add_argument('--counts', choices=['x', 'raw', 'raw_or_layer'], default='x',
                   help="where the step reads counts: X (qc without CellBender); .raw, else X (qc with CellBender, "
                        "outliers); .raw, layers['counts'], else X (cnmf)")
    p.add_argument('--mito', action='store_true', help='needs mitochondrial genes (names starting with mt-)')
    p.add_argument('--out', default='input_check.txt')
    args = p.parse_args()

    f = h5py.File(args.adata, 'r')      # obs and gene names read whole; the count matrix in blocks
    obs = read_table(f, 'obs')
    obs.index = obs.index.astype(str)
    n_obs = len(obs)
    problems, found = [], [f'input: {args.adata}', f'step: {args.step}',
                           f'nuclei: {n_obs:,}, genes: {len(names(f, "var")):,}']

    if n_obs == 0:
        problems.append('the AnnData has no nuclei')
    dup = obs.index[obs.index.duplicated()]
    if len(dup):
        problems.append(f'{len(dup):,} barcodes (obs_names) occur more than once, e.g. {list(dup.unique()[:3])}. The same barcode '
                        f'can occur in two batches: make them unique, e.g. obs_names = barcode + "_" + batch')
    columns = [c for c in args.columns.split(',') if c]
    missing = [c for c in columns if c not in obs.columns]
    if missing:
        have = list(obs.columns)
        problems.append(f'obs has no column {", ".join(repr(c) for c in missing)}. '
                        f'Columns present: {have[:30]}{" ..." if len(have) > 30 else ""}')
    for c in columns:
        if c in obs.columns:
            col = obs[c]
            # empty: NA, or blank text as plain-string writes store it ('', 'nan', 'None')
            blank = col.isna() | col.astype(str).str.strip().isin(['', 'nan', 'NaN', 'None'])
            if blank.any():
                problems.append(f"obs['{c}'] has {int(blank.sum()):,} empty values")
    found.append(f'obs columns needed: {columns or "none"}')

    X, genes, where = counts_matrix(f, args.counts)
    found.append(f'counts read from: {where}')
    if X is None:
        problems.append('the AnnData has no count matrix (X is empty, and there is no .raw or layer to read)')
    elif args.step in ('qc', 'all') and where != 'X' and 'X' not in f:
        # with CellBender the batches are split from .raw, but the later QC steps (minimal filter) read X
        problems.append('X is empty: QC splits the batches from .raw, but its later steps read X. Store the raw counts '
                        'in X as well')
    dup = genes[genes.duplicated()]
    if len(dup):
        problems.append(f'{len(dup):,} gene names in {where} occur more than once, e.g. {list(dup.unique()[:3])}. Make them '
                        f'unique (adata.var_names_make_unique()) or use gene IDs with the symbols in a var column')
    if n_obs and X is not None:
        problems += counts_problems(X, n_obs, where)
    if args.mito:
        n_mt = int(genes.str.startswith('mt-').sum())
        found.append(f'mitochondrial genes (mt-): {n_mt}')
        if n_mt == 0:
            upper = int(genes.str.upper().str.startswith('MT-').sum())
            hint = (f' {upper} names start with MT- in another case: the pipeline looks for lowercase mt- (mouse)'
                    if upper else ' Are the gene names symbols, not IDs?')
            problems.append(f'no gene name in {where} starts with mt-, so the mitochondrial % would be 0 for every '
                            f'nucleus.{hint}')

    status = 'FAILED' if problems else 'passed'
    lines = found + [f'check: {status}'] + [f'problem: {x}' for x in problems]
    with open(args.out, 'w') as out:
        out.write('\n'.join(lines) + '\n')
    if problems:
        print(f'The input AnnData {args.adata} is not ready for step {args.step}:', file=sys.stderr)
        for x in problems:
            print(f'  - {x}', file=sys.stderr)
        sys.exit(1)
    print(f'input check passed: {args.adata} ({n_obs:,} nuclei)')


if __name__ == '__main__':
    main()
