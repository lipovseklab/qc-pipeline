#!/usr/bin/env python3
"""Check the input AnnData before a run, and list every problem at once (docs/getting-started.md, step 3).

Checks: nuclei present; unique barcodes (obs_names) and gene names (var_names); the obs columns the step needs;
raw counts (finite, non-negative whole numbers) in the matrix the step reads; mitochondrial genes (`mt-`) for the
QC and outlier steps. Writes input_check.txt (what was checked and found); exits with code 1 if anything is wrong.

  check_input.py --adata in.h5ad --step qc --columns plate,sample,tscp_count --mito
"""
import argparse
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp

CHUNK = 20_000   # rows read at a time, so a large file is not loaded whole


def value_blocks(X, n_obs):
    """The stored values of X in blocks: a sparse matrix's data array directly (any layout, backed or in memory),
    a dense one by rows."""
    group = getattr(X, 'group', None)                     # backed sparse (anndata): the h5 group with 'data'
    if group is not None and 'data' in group:
        data = group['data']
        for start in range(0, data.shape[0], CHUNK * 100):
            yield data[start:start + CHUNK * 100]
    elif sp.issparse(X):
        for start in range(0, X.data.size, CHUNK * 100):
            yield X.data[start:start + CHUNK * 100]
    else:
        for start in range(0, n_obs, CHUNK):
            yield np.asarray(X[start:start + CHUNK]).ravel()


def counts_problems(X, n_obs, where):
    """What is wrong with the stored values of X (each kind once); empty if all are finite, non-negative whole
    numbers."""
    found = set()
    for values in value_blocks(X, n_obs):
        values = np.asarray(values)
        finite = np.isfinite(values)
        if not finite.all():
            found.add('finite')
        v = values[finite]
        if (v < 0).any():
            found.add('negative')
        if (v != np.round(v)).any():
            found.add('whole')
        if len(found) == 3:
            break
    text = {'finite': f'{where} has values that are not finite (NaN or infinite)',
            'negative': f'{where} has negative values',
            'whole': (f'{where} has values that are not whole numbers: it looks normalised or log-transformed. '
                      f'The pipeline needs raw counts')}
    return [text[k] for k in ('finite', 'negative', 'whole') if k in found]


def counts_matrix(adata, source):
    """The matrix the step reads and its name: X (qc), .raw or else X (outliers), .raw, layers['counts'] or X (cnmf)."""
    if source == 'x':
        return adata.X, adata.var_names, 'X'
    if adata.raw is not None:
        return adata.raw.X, adata.raw.var_names, '.raw.X'
    if source == 'raw_or_layer' and 'counts' in adata.layers:
        return adata.layers['counts'], adata.var_names, "layers['counts']"
    return adata.X, adata.var_names, 'X'


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--adata', required=True)
    p.add_argument('--step', required=True)
    p.add_argument('--columns', default='', help='obs columns the step needs, comma-separated')
    p.add_argument('--counts', choices=['x', 'raw', 'raw_or_layer'], default='x',
                   help="where the step reads counts: X (qc); .raw, else X (outliers); .raw, layers['counts'], else X (cnmf)")
    p.add_argument('--mito', action='store_true', help='needs mitochondrial genes (names starting with mt-)')
    p.add_argument('--out', default='input_check.txt')
    args = p.parse_args()

    adata = ad.read_h5ad(args.adata, backed='r')
    problems, found = [], [f'input: {args.adata}', f'step: {args.step}',
                           f'nuclei: {adata.n_obs:,}, genes: {adata.n_vars:,}']

    if adata.n_obs == 0:
        problems.append('the AnnData has no nuclei')
    dup = adata.obs_names[adata.obs_names.duplicated()]
    if len(dup):
        problems.append(f'{len(dup):,} barcodes (obs_names) occur more than once, e.g. {list(dup.unique()[:3])}. The same barcode '
                        f'can occur in two batches: make them unique, e.g. obs_names = barcode + "_" + batch')
    columns = [c for c in args.columns.split(',') if c]
    missing = [c for c in columns if c not in adata.obs.columns]
    if missing:
        have = list(adata.obs.columns)
        problems.append(f'obs has no column {", ".join(repr(c) for c in missing)}. '
                        f'Columns present: {have[:30]}{" ..." if len(have) > 30 else ""}')
    for c in columns:
        if c in adata.obs.columns:
            col = adata.obs[c]
            # empty: NA, or blank text as plain-string writes store it ('', 'nan', 'None')
            blank = col.isna() | col.astype(str).str.strip().isin(['', 'nan', 'NaN', 'None'])
            if blank.any():
                problems.append(f"obs['{c}'] has {int(blank.sum()):,} empty values")
    found.append(f'obs columns needed: {columns or "none"}')

    X, genes, where = counts_matrix(adata, args.counts)
    found.append(f'counts read from: {where}')
    dup = genes[genes.duplicated()]
    if len(dup):
        problems.append(f'{len(dup):,} gene names in {where} occur more than once, e.g. {list(dup.unique()[:3])}. Make them '
                        f'unique (adata.var_names_make_unique()) or use gene IDs with the symbols in a var column')
    if adata.n_obs:
        problems += counts_problems(X, adata.n_obs, where)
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
    with open(args.out, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    if problems:
        print(f'The input AnnData {args.adata} is not ready for step {args.step}:', file=sys.stderr)
        for x in problems:
            print(f'  - {x}', file=sys.stderr)
        sys.exit(1)
    print(f'input check passed: {args.adata} ({adata.n_obs:,} nuclei)')


if __name__ == '__main__':
    main()
