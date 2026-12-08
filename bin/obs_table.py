"""Per-nucleus tables (one row per barcode) read and matched to an AnnData by barcode, never by row order.

Steps hand results to each other as CSV files. A step that works batch by batch writes its rows in another order than
the AnnData, and pandas reads barcodes that all look like numbers ('001') as numbers. Both silently give nuclei the
wrong values, so every per-nucleus table goes through here:

  table = read_obs_table('calls.csv')                    # barcodes and values as text, as written
  adata.obs['calls'] = match_to_obs(table['calls'], adata.obs_names, 'calls.csv')
"""
from pathlib import Path

import pandas as pd


def read_obs_table(path, sep=',') -> pd.DataFrame:
    """A CSV whose first column holds barcodes, as text: no number or NA parsing, so '001' and 'NA' stay as written.
    Spaces around barcodes are dropped; a byte-order mark is ignored."""
    # index set after reading: with index_col, pandas parses an all-numeric index as numbers even with dtype=str
    table = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding='utf-8-sig')
    if table.shape[1] < 2:
        raise ValueError(f'{path}: expected a barcode column and at least one value column')
    table = table.set_index(table.columns[0])
    table.index = table.index.str.strip()
    return table


def match_to_obs(values, obs_names, what, allow_extra=False, allow_missing=False):
    """`values` (Series or DataFrame indexed by barcode) in the order of `obs_names`.

    Stops if a barcode occurs twice on either side, if a nucleus has no value (unless `allow_missing`: it gets NaN),
    or if the table has barcodes not in `obs_names` (unless `allow_extra`, e.g. a whole-dataset file for a subset).
    `what` names the table in the error."""
    obs_names = pd.Index(obs_names)
    for side, index in (('the table', values.index), ('the AnnData', obs_names)):
        if index.has_duplicates:
            dup = list(index[index.duplicated()].unique()[:3])
            raise ValueError(f'{what}: barcodes occur more than once in {side}, e.g. {dup}')
    missing = obs_names.difference(values.index)
    if len(missing) and not allow_missing:
        raise ValueError(f'{what}: {len(missing):,} of {len(obs_names):,} nuclei have no row, e.g. {list(missing[:3])}')
    extra = values.index.difference(obs_names)
    if len(extra) and not allow_extra:
        raise ValueError(f'{what}: {len(extra):,} barcodes are not in the AnnData, e.g. {list(extra[:3])}')
    return values.reindex(obs_names)


def read_obs_column(path, column, obs_names, **kw) -> pd.Series:
    """One column of a per-nucleus CSV, matched to `obs_names` (see match_to_obs for `allow_extra`/`allow_missing`)."""
    table = read_obs_table(path)
    if column not in table.columns:
        raise ValueError(f'{path}: no column {column!r}; columns: {list(table.columns)}')
    return match_to_obs(table[column], obs_names, Path(path).name, **kw)
