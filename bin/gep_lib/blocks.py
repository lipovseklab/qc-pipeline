"""Split rows by cell type: choose the cell-type column and assign each cluster to one block."""
from __future__ import annotations

from typing import Optional

import anndata as ad
import pandas as pd

CELLTYPE_CANDIDATES = ('tissue', 'ctype', 'predicted_celltype')
UNASSIGNED = 'unassigned'      # the block of cells without a cell type


def block_labels(adata: ad.AnnData, group_col: str) -> pd.Series:
    """The block of every cell as text; cells with a missing value are `UNASSIGNED`."""
    return adata.obs[group_col].astype(object).map(lambda v: UNASSIGNED if pd.isna(v) else str(v))


def celltype_column(adata: ad.AnnData, requested: Optional[str] = None) -> Optional[str]:
    """The obs column that blocks are made from: `requested`, else the first of `CELLTYPE_CANDIDATES` with more than one value.

    'none' switches blocks off. A requested column that is missing gives a warning and no blocks.
    """
    if requested == 'none':
        return None
    if requested:
        if requested in adata.obs:
            return requested
        print(f'WARNING: celltype_group {requested!r} is not in adata.obs; plots are not split by cell type')
        return None
    # a column with a single value (e.g. `tissue` in a subset of one tissue) cannot split anything
    return next((c for c in CELLTYPE_CANDIDATES if c in adata.obs and adata.obs[c].nunique() > 1), None)


def cluster_blocks(adata: ad.AnnData, cluster_col: str, group_col: Optional[str]) -> pd.Series:
    """Block label of each cluster (the cell type most of its cells have), indexed by cluster name.

    Without a `group_col` every cluster is in one unnamed block ('').
    """
    clusters = adata.obs[cluster_col].astype(str)
    names = pd.unique(clusters)
    if group_col is None:
        return pd.Series('', index=names)
    table = pd.crosstab(clusters, block_labels(adata, group_col))
    return table.idxmax(axis=1).reindex(names)


def block_order(adata: ad.AnnData, group_col: Optional[str]) -> list:
    """Block names in the order of the column's categories (or sorted)."""
    if group_col is None:
        return ['']
    values = adata.obs[group_col]
    cats = values.cat.categories if hasattr(values, 'cat') else sorted(values.dropna().unique())
    order = [str(c) for c in cats]
    if values.isna().any() and UNASSIGNED not in order:
        order.append(UNASSIGNED)
    return order
