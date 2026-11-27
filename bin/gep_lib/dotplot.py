"""Marker dot plot: size = % of cells expressing, colour = scaled mean expression, blocked by cell type."""
from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from matplotlib.lines import Line2D

from .style import BRIGHTPUR, DOUBLE_COLUMN, MM, expression_cmap

SCALE_MAX = 2.5          # scaled mean expression is clipped to [0, SCALE_MAX]
MAX_GENES_PER_PANEL = 60
SHADES = ('#f8f4ff', '#f7f7f8')     # pale shading, alternating between blocks
DOT_LOW = '#e4e1ea'                 # pale grey, so dots near zero stay visible on the shading


def pick_markers(dge: pd.DataFrame, rows: Sequence[str], n_per_cluster: int = 5) -> Dict[str, List[str]]:
    """Up to `n_per_cluster` marker genes per cluster from `sc.get.rank_genes_groups_df` output (higher in the cluster,
    adjusted p < 0.05). No gene is listed twice: a gene shared by several clusters goes to the one where it ranks highest
    (ties: the higher score), and the other clusters take their next genes instead."""
    table = dge.assign(group=dge['group'].astype(str))
    table = table[table['group'].isin(rows) & (table['logfoldchanges'] > 0) & (table['pvals_adj'] < 0.05)]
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


def _panels(blocks: List[str], genes_by_block: Dict[str, List[str]]) -> List[List[str]]:
    """Group whole blocks into panels of at most MAX_GENES_PER_PANEL genes."""
    panels, current, size = [], [], 0
    for block in blocks:
        n = len(genes_by_block[block])
        if not n:
            continue
        if current and size + n > MAX_GENES_PER_PANEL:
            panels.append(current)
            current, size = [], 0
        current.append(block)
        size += n
    return panels + ([current] if current else [])


def draw_dotplot(pct: pd.DataFrame, scaled: pd.DataFrame, markers: Dict[str, List[str]], row_blocks: pd.Series):
    """Rows are clusters (already grouped by block, `row_blocks` gives each row's block); columns are their markers."""
    rows = list(pct.index)
    blocks = list(dict.fromkeys(row_blocks[r] for r in rows))
    genes_by_block = {b: [g for r in rows if row_blocks[r] == b for g in markers.get(r, [])] for b in blocks}
    panels = _panels(blocks, genes_by_block)
    if not panels:
        return None

    cell = 3.0 * MM
    widest = max(sum(len(genes_by_block[b]) for b in p) for p in panels)
    width = min(DOUBLE_COLUMN, widest * cell + 35 * MM)
    panel_h = len(rows) * cell + 18 * MM                      # 18 mm for the vertical gene names
    legend_h = 14 * MM
    fig = plt.figure(figsize=(width, panel_h * len(panels) + legend_h))
    left, cmap = 28 * MM, expression_cmap(DOT_LOW)
    biggest = (cell / MM * 72 / 25.4 * 0.92) ** 2             # marker area (pt^2) at 100 %

    for i, panel in enumerate(panels):
        genes = [g for b in panel for g in genes_by_block[b]]
        bottom = legend_h + (len(panels) - 1 - i) * panel_h + 15 * MM
        ax = fig.add_axes([left / width, bottom / fig.get_figheight(),
                           len(genes) * cell / width, len(rows) * cell / fig.get_figheight()])
        start = 0
        for j, block in enumerate(panel):
            n = len(genes_by_block[block])
            if len(blocks) > 1:
                ax.axvspan(start - 0.5, start + n - 0.5, color=SHADES[blocks.index(block) % len(SHADES)], zorder=0, lw=0)
                ax.text(start + n / 2 - 0.5, -0.9, block, ha='center', va='bottom', fontsize=6)
            if start:
                ax.axvline(start - 0.5, color=BRIGHTPUR, linewidth=0.5, alpha=0.5, zorder=1)
            start += n
        x, y = np.meshgrid(np.arange(len(genes)), np.arange(len(rows)))
        size = pct.loc[rows, genes].to_numpy() / 100 * biggest
        ax.scatter(x.ravel(), y.ravel(), s=size.ravel(), c=scaled.loc[rows, genes].to_numpy().ravel(),
                   cmap=cmap, vmin=0, vmax=SCALE_MAX, linewidths=0, zorder=2)
        for r in range(1, len(rows)):
            if row_blocks[rows[r]] != row_blocks[rows[r - 1]]:
                ax.axhline(r - 0.5, color='#d5d3da', linewidth=0.5, zorder=1)
        ax.set_xlim(-0.5, len(genes) - 0.5)
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_xticks(range(len(genes)))
        ax.set_xticklabels(genes, rotation=90, fontstyle='italic', fontsize=5.5)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(rows, fontsize=6)
        ax.tick_params(length=0, pad=1)
        for spine in ax.spines.values():
            spine.set_visible(False)

    # shared legends along the bottom
    height = fig.get_figheight()
    handles = [Line2D([], [], marker='o', linestyle='', color='#222222', markeredgewidth=0,
                      markersize=np.sqrt(biggest * p / 100), label=str(p)) for p in (25, 50, 75, 100)]
    fig.legend(handles=handles, title='Percent expressed', ncols=4, frameon=False, loc='lower left',
               bbox_to_anchor=(left / width, 0), handletextpad=0.1, columnspacing=0.8, title_fontsize=6, fontsize=6)
    cax = fig.add_axes([(left + 50 * MM) / width, 6 * MM / height, 22 * MM / width, 2.5 * MM / height])
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, SCALE_MAX), cmap=cmap), cax=cax, orientation='horizontal')
    bar.outline.set_visible(False)
    bar.set_ticks([0, 1, 2])
    cax.set_title('Average expression (scaled)', fontsize=6)
    cax.tick_params(labelsize=6, length=2)
    return fig
