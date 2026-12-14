"""Split rows by a group column (the `group` setting): assign each cluster to one block."""
from __future__ import annotations

from typing import Optional

import anndata as ad
import pandas as pd

UNASSIGNED = 'unassigned'      # the block of cells without a cell type


def block_labels(adata: ad.AnnData, group_col: str) -> pd.Series:
    """The block of every cell as text; cells with a missing value are `UNASSIGNED`."""
    return adata.obs[group_col].astype(object).map(lambda v: UNASSIGNED if pd.isna(v) else str(v))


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
