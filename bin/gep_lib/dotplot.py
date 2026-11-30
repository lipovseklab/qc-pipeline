"""Marker dot plot: size = % of cells with the gene detected, colour = scaled mean expression, blocked by cell type."""
from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from matplotlib.lines import Line2D

from .style import DOUBLE_COLUMN, MM, expression_cmap

SCALE_MAX = 2.5          # scaled mean expression is clipped to [0, SCALE_MAX]
MIN_CELL, MAX_CELL = 2.2, 3.0       # mm per gene: a panel wraps only when genes would not fit at MIN_CELL
DOT_LOW = '#e4e1ea'                 # pale grey, so dots near zero stay visible on the shading


def pick_markers(dge: pd.DataFrame, rows: Sequence[str], n_per_cluster: int = 5,
                 max_padj: float = 0.05) -> Dict[str, List[str]]:
    """Up to `n_per_cluster` marker genes per cluster from `sc.get.rank_genes_groups_df` output (higher in the cluster,
    adjusted p < `max_padj`). No gene is listed twice: a gene shared by several clusters goes to the one where it ranks highest
    (ties: the higher score), and the other clusters take their next genes instead."""
    table = dge.assign(group=dge['group'].astype(str))
    table = table[table['group'].isin(rows) & (table['logfoldchanges'] > 0) & (table['pvals_adj'] < max_padj)]
    table = table.sort_values('scores', ascending=False, kind='stable')
    table = table.assign(rank=table.groupby('group').cumcount())
    markers: Dict[str, List[str]] = {cluster: [] for cluster in rows}
    taken: set = set()
    # best ranks first, over all clusters together
    for gene, cluster in table.sort_values(['rank', 'scores'], ascending=[True, False])[['names', 'group']].itertuples(index=False):
        if gene not in taken and len(markers[cluster]) < n_per_cluster:
            markers[cluster].append(gene)
            taken.add(gene)
    return markers


def dot_values(logn: ad.AnnData, cluster_col: str, rows: Sequence[str], genes: Sequence[str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """(% of cells expressing, mean log-normalised expression) as clusters x genes tables, from every cell."""
    X = logn[:, list(genes)].X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    labels = logn.obs[cluster_col].astype(str).to_numpy()
    pct = pd.DataFrame([(X[labels == r] > 0).mean(axis=0) * 100 for r in rows], index=list(rows), columns=list(genes))
    mean = pd.DataFrame([X[labels == r].mean(axis=0) for r in rows], index=list(rows), columns=list(genes))
    return pct, mean


def scale_genes(mean: pd.DataFrame) -> pd.DataFrame:
    """z-score each gene across the clusters, clipped to [0, SCALE_MAX] (as Seurat's DotPlot does, floored at 0)."""
    std = mean.std(axis=0, ddof=1).replace(0, np.nan)
    return ((mean - mean.mean(axis=0)) / std).fillna(0).clip(0, SCALE_MAX)


def _panels(blocks: List[str], genes_by_block: Dict[str, List[str]], max_genes: float) -> List[List[str]]:
    """Group whole blocks into panels of at most `max_genes` gene positions (each gap between blocks counts as one)."""
    panels, current, size = [], [], 0
    for block in blocks:
        n = len(genes_by_block[block])
        if not n:
            continue
        if current and size + 1 + n > max_genes:
            panels.append(current)
            current, size = [], 0
        size += n + (1 if current else 0)
        current.append(block)
    return panels + ([current] if current else [])


def _positions(sizes: Sequence[int], gap: float) -> np.ndarray:
    """Positions 0, 1, 2 ... with `gap` extra space between consecutive groups of the given sizes."""
    return np.concatenate([np.arange(n) + sum(sizes[:i]) + i * gap for i, n in enumerate(sizes)])


def draw_dotplot(pct: pd.DataFrame, scaled: pd.DataFrame, markers: Dict[str, List[str]], row_blocks: pd.Series):
    """Rows are clusters (already grouped by block, `row_blocks` gives each row's block); columns are their markers.
    Blocks are separated by white space only."""
    rows = list(pct.index)
    blocks = list(dict.fromkeys(row_blocks[r] for r in rows))
    genes_by_block = {b: [g for r in rows if row_blocks[r] == b for g in markers.get(r, [])] for b in blocks}
    left, right = 20 * MM, 3 * MM
    panels = _panels(blocks, genes_by_block, (DOUBLE_COLUMN - left - right) / (MIN_CELL * MM))
    if not panels:
        return None

    positions = {i: _positions([len(genes_by_block[b]) for b in p], 1.0) for i, p in enumerate(panels)}
    widest = max(x[-1] + 1 for x in positions.values())
    cell = min(MAX_CELL * MM, (DOUBLE_COLUMN - left - right) / widest)
    width = max(widest * cell + left + right, 95 * MM)                 # room for the legends
    y = _positions([sum(row_blocks[r] == b for r in rows) for b in blocks], 0.6)
    body = (y[-1] + 1) * cell
    names = max(len(str(g)) for g in pct.columns) * 0.95 * MM + 2 * MM   # room for the vertical gene names
    panel_h = body + names + 5 * MM                                    # and the block names
    legend_h = 14 * MM
    height = panel_h * len(panels) + legend_h
    fig = plt.figure(figsize=(width, height))
    cmap = expression_cmap(DOT_LOW)
    biggest = (cell / MM * 72 / 25.4 * 0.92) ** 2                      # marker area (pt^2) at 100 %

    for i, panel in enumerate(panels):
        genes = [g for b in panel for g in genes_by_block[b]]
        x = positions[i]
        bottom = legend_h + (len(panels) - 1 - i) * panel_h + names
        ax = fig.add_axes([left / width, bottom / height, (x[-1] + 1) * cell / width, body / height])
        xx, yy = np.meshgrid(x, y)
        size = pct.loc[rows, genes].to_numpy() / 100 * biggest
        ax.scatter(xx.ravel(), yy.ravel(), s=size.ravel(), c=scaled.loc[rows, genes].to_numpy().ravel(),
                   cmap=cmap, vmin=0, vmax=SCALE_MAX, linewidths=0)
        if len(blocks) > 1:
            start = 0
            for block in panel:
                n = len(genes_by_block[block])
                ax.text((x[start] + x[start + n - 1]) / 2, -0.9, block, ha='center', va='bottom', fontsize=6)
                start += n
        ax.set_xlim(-0.5, x[-1] + 0.5)
        ax.set_ylim(y[-1] + 0.5, -0.5)
        ax.set_xticks(x)
        ax.set_xticklabels(genes, rotation=90, fontstyle='italic', fontsize=5.5)
        ax.set_yticks(y)
        ax.set_yticklabels(rows, fontsize=6)
        ax.tick_params(length=0, pad=1)
        for spine in ax.spines.values():
            spine.set_visible(False)

    # shared legends along the bottom
    handles = [Line2D([], [], marker='o', linestyle='', color='#222222', markeredgewidth=0,
                      markersize=np.sqrt(biggest * p / 100), label=str(p)) for p in (25, 50, 75, 100)]
    fig.legend(handles=handles, title='% nuclei detected', ncols=4, frameon=False, loc='lower left',
               bbox_to_anchor=(left / width, 0), handletextpad=0.1, columnspacing=0.8, title_fontsize=6, fontsize=6)
    cax = fig.add_axes([(left + 50 * MM) / width, 6 * MM / height, 22 * MM / width, 2 * MM / height])
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, SCALE_MAX), cmap=cmap), cax=cax, orientation='horizontal')
    bar.outline.set_visible(False)
    bar.set_ticks([0, 1, 2])
    cax.set_title('Mean expression (scaled per gene)', fontsize=6)
    cax.tick_params(labelsize=6, length=2)
    return fig
