"""The numbers behind the cNMF report: usage summaries, group orders, colours and colour limits.

The report draws every figure itself (and offers them all as SVG + PNG), so this module only makes tables.
"""
from __future__ import annotations

import logging
import re
from typing import Dict, List, Optional, Sequence

import anndata as ad
import matplotlib as mpl
import numpy as np
import pandas as pd
import seaborn as sb
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage

from .blocks import block_labels, block_order, cluster_blocks
from .style import age_palette, categorical_palette, projection_palette

log = logging.getLogger(__name__)

MIN_CELLS = 20       # smallest group of cells summarised anywhere (heatmaps, deciles, membership groups)
_AGE = re.compile(r'^([EP])(\d+)$')   # embryonic (E14) before postnatal (P0, P4, P119)


# --- GEP columns ------------------------------------------------------------------------------------------------
def gep_number(gep: str) -> int:
    """'GEP_12' -> 12"""
    return int(str(gep).split('_')[-1])


def gep_columns(adata: ad.AnnData) -> list:
    """GEP usage columns (GEP_<n>) in adata.obs, in numeric order."""
    return sorted([c for c in adata.obs.columns if re.match(r'^GEP_\d+$', c)], key=gep_number)


# --- order and colours ------------------------------------------------------------------------------------------
def _sorted_categories(values: pd.Series, keep_absent: bool = False) -> list:
    """Categories in natural order: numbers as numbers (2 before 10), ages E14 < P0 < P4 < P119 chronologically,
    anything else as stored (or alphabetical). Categories no cell has are dropped (subsets keep the parent's list)
    unless `keep_absent`."""
    cats = list(values.cat.categories) if hasattr(values, 'cat') else sorted(values.unique())
    if not keep_absent:
        present = set(values.astype(str))
        cats = [c for c in cats if str(c) in present] or cats
    try:
        return sorted(cats, key=float)
    except (TypeError, ValueError):
        pass
    matches = [_AGE.match(str(c)) for c in cats]
    if all(matches):
        return [c for _, c in sorted(zip([(m.group(1) == 'P', int(m.group(2))) for m in matches], cats, strict=True))]
    return cats


def stored_palette(adata: ad.AnnData, col: str) -> Optional[Dict[str, str]]:
    """The colours stored for a categorical column in `adata.uns['<col>_colors']` (scanpy's convention, one colour per
    category in category order), or None if there are none or they don't match the categories."""
    colours = adata.uns.get(f'{col}_colors')
    values = adata.obs[col]
    if colours is None or not hasattr(values, 'cat'):
        return None
    colours = [str(c) for c in colours]
    cats = [str(c) for c in values.cat.categories]
    if len(colours) != len(cats) or not all(mpl.colors.is_color_like(c) for c in colours):
        return None
    return dict(zip(cats, colours, strict=True))


def group_palettes(adata: ad.AnnData, order_col: str, cluster_col: str, other_cols: Sequence[str] = (),
                   basis: Optional[str] = None) -> Dict[str, Dict]:
    """Colour dictionaries for the order column, the clusters and other categorical columns, also stored in
    `adata.uns['<column>_colors']`, so every plot shows the same colour for the same group.

    Colours already stored are kept. Otherwise the order column gets seaborn's 'husl' over *all* its categories in
    order, so a value has the same colour in every subset; other columns get UCL colours placed on the projection
    `basis` (if given), so groups that touch there get the most different colours.
    """
    palettes = {}
    for col in [order_col, cluster_col, *other_cols]:
        if col in palettes or col not in adata.obs:
            continue
        cats = [str(c) for c in _sorted_categories(adata.obs[col])]
        palette = stored_palette(adata, col)
        if palette is None or not set(cats) <= set(palette):
            if col == order_col:
                palette = age_palette([str(c) for c in _sorted_categories(adata.obs[col], keep_absent=True)])
            else:
                try:
                    palette = (projection_palette(adata, col, basis)
                               if basis is not None and (basis in adata.obsm or f'X_{basis}' in adata.obsm)
                               else categorical_palette(cats))
                except ValueError as e:                        # more groups than the UCL palette holds
                    log.warning(f'{col}: {e}; using husl colours for its {len(cats)} groups')
                    palette = dict(zip(cats, sb.color_palette('husl', len(cats)).as_hex(), strict=True))
        palettes[col] = {c: palette[c] for c in cats}
        # category order = colour order
        adata.obs[col] = pd.Categorical(adata.obs[col].astype(str), categories=cats)
        adata.uns[f'{col}_colors'] = [palettes[col][c] for c in cats]
    return palettes


def colour_limit(values, q: float = 99) -> float | None:
    """Top of the colour scale for one gene (or usage) on a map.

    The `q`th percentile over all cells; if that is 0 (a gene detected in fewer than 1% of the cells), the `q`th
    percentile among the cells with a value above 0; if no cell has one, None (no limit). Taking the percentile over
    all cells alone would give 0 for rare genes and draw them as unexpressed.
    """
    values = np.asarray(values.toarray() if hasattr(values, 'toarray') else values, dtype=float).ravel()
    values = values[np.isfinite(values)]
    if not len(values):
        return None
    top = np.percentile(values, q)
    if top <= 0:
        positive = values[values > 0]
        if not len(positive):
            return None
        top = np.percentile(positive, q)
    return float(top)


def similarity_order(table: pd.DataFrame) -> List:
    """Row labels ordered by hierarchical clustering (average linkage); as given if there are fewer than three."""
    if len(table) < 3:
        return list(table.index)
    return [table.index[i] for i in leaves_list(linkage(table.to_numpy(), method='average'))]


def diagonal_order(table: pd.DataFrame) -> List:
    """Column labels ordered by the row in which each peaks (then by height), so high values run along a diagonal."""
    values = np.nan_to_num(table.to_numpy())
    peak, height = values.argmax(axis=0), values.max(axis=0)
    return [table.columns[i] for i in np.lexsort((-height, peak))]


# --- usage summaries --------------------------------------------------------------------------------------------
def mean_usage(adata: ad.AnnData, groupby) -> pd.DataFrame:
    """Mean usage of each GEP in each group (groups x GEPs, columns = GEP numbers), on the 0-1 scale of the usages.
    `groupby` is an obs column name or a list of them."""
    cols = gep_columns(adata)
    keys = [groupby] if isinstance(groupby, str) else list(groupby)
    obs = adata.obs
    mean = obs[cols].groupby([obs[k].astype(str) for k in keys], observed=True).mean()
    mean.columns = [gep_number(c) for c in mean.columns]
    return mean


def _group_sizes(adata: ad.AnnData, keys) -> pd.Series:
    keys = [keys] if isinstance(keys, str) else list(keys)
    obs = adata.obs
    return obs.groupby([obs[k].astype(str) for k in keys], observed=True).size()


def _enough(table: pd.DataFrame, sizes: pd.Series, min_cells: int) -> pd.DataFrame:
    """`table` with the rows of groups under `min_cells` cells set to NaN (drawn grey)."""
    small = sizes.reindex(table.index).fillna(0) < min_cells
    return table.mask(np.broadcast_to(small.to_numpy()[:, None], table.shape))


def gep_use(adata, cluster_col, min_cells=MIN_CELLS) -> pd.DataFrame:
    """For each GEP: its mean usage over all cells, its highest mean usage in any cluster of at least `min_cells` cells,
    and that cluster."""
    cols = gep_columns(adata)
    labels = adata.obs[cluster_col].astype(str)
    sizes = labels.value_counts()
    keep = labels.isin(sizes.index[sizes >= min_cells])
    means = adata.obs.loc[keep, cols].groupby(labels[keep]).mean()
    best = means.idxmax() if len(means) else pd.Series('', index=cols)
    table = pd.DataFrame({'mean_usage': adata.obs[cols].mean(),
                          'max_cluster_mean': means.max() if len(means) else np.nan,
                          'cluster': best})
    table.index = pd.Index([gep_number(c) for c in table.index], name='gep')
    return table


def usage_by_cluster(adata, cluster_col, group_col=None, min_cells=MIN_CELLS, tree: bool = False):
    """Mean usage by cluster (rows by similarity within each block of `group_col`, small clusters last as NaN; GEPs
    along the diagonal). Its column order is the one the other usage tables use.
    With tree=True, also the row dendrograms: [[row positions], [heights]] per link, as scipy's dendrogram draws them;
    row positions count the table's rows from 0 (a block of fewer than three clusters has none)."""
    mean = mean_usage(adata, cluster_col)
    mean = mean.loc[[str(c) for c in _sorted_categories(adata.obs[cluster_col]) if str(c) in mean.index]]
    mean = _enough(mean, _group_sizes(adata, cluster_col), min_cells)
    blocks = cluster_blocks(adata, cluster_col, group_col)
    rows, links = [], []
    for b in block_order(adata, group_col):
        members = [c for c in mean.index if blocks[c] == b]
        valid = mean.loc[members].dropna()
        if len(valid) >= 3:        # the leaves of scipy's dendrogram are in leaves_list order (similarity_order)
            dn = dendrogram(linkage(valid.to_numpy(), method='average'), no_plot=True)
            links += [[[len(rows) + (x - 5) / 10 for x in ic], list(dc)]
                      for ic, dc in zip(dn['icoord'], dn['dcoord'], strict=True)]
        rows += similarity_order(valid) + [c for c in members if c not in valid.index]
    mean = mean.loc[rows]
    mean = mean[diagonal_order(mean)]
    return (mean, links) if tree else mean


def usage_by_order(adata, order_col, gep_order, group_col=None, min_cells=MIN_CELLS) -> pd.DataFrame:
    """Mean usage by the order column (e.g. age, in order), within each block of `group_col` ('block | value' rows)."""
    every = [str(c) for c in _sorted_categories(adata.obs[order_col])]
    if group_col:
        tmp = ad.AnnData(obs=adata.obs[[order_col, *gep_columns(adata)]].assign(
            _block=block_labels(adata, group_col).to_numpy()))
        counts = _group_sizes(tmp, ['_block', order_col])
        mean = mean_usage(tmp, ['_block', order_col])
        mean = mean.loc[counts[counts >= min_cells].index.intersection(mean.index)]
        present = [b for b in block_order(adata, group_col) if b in set(block_labels(adata, group_col))]
        mean = mean.reindex(pd.MultiIndex.from_product([present, every]))
        mean = mean.set_axis([f'{b} | {a}' for b, a in mean.index], axis=0)
    else:
        mean = mean_usage(adata, order_col)
        mean = _enough(mean.loc[[a for a in every if a in mean.index]], _group_sizes(adata, order_col), min_cells)
    return mean[list(gep_order)]


def usage_by_cluster_and_order(adata, cluster_col, order_col, gep_order, group_col=None,
                               min_cells=MIN_CELLS, values=None) -> pd.DataFrame:
    """Mean usage per cluster x order group (rows by cluster, clusters by block and similarity, the order within each
    cluster); groups under `min_cells` cells are NaN. Indexed by (cluster, order value). `values`: the order of the
    `order_col` values (default: their natural order)."""
    obs = adata.obs
    mean = _enough(mean_usage(adata, [cluster_col, order_col]), _group_sizes(adata, [cluster_col, order_col]),
                   min_cells)
    blocks = cluster_blocks(adata, cluster_col, group_col)
    profiles = mean.dropna().groupby(level=0).mean()
    names = []
    for b in block_order(adata, group_col):
        members = [str(c) for c in _sorted_categories(obs[cluster_col]) if blocks.get(str(c)) == b]
        ordered = similarity_order(profiles.loc[[c for c in members if c in profiles.index]])
        names += ordered + [c for c in members if c not in ordered]
    rank = {str(c): i for i, c in enumerate(values if values is not None else _sorted_categories(obs[order_col]))}
    cluster_rank = {c: i for i, c in enumerate(names)}
    mean = mean.loc[sorted(mean.index, key=lambda ix: (cluster_rank[ix[0]], rank[ix[1]]))]
    return mean[list(gep_order)]
