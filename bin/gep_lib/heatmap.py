"""A heatmap whose rows are split into labelled blocks, with colour strips and one colour bar."""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from scipy.cluster.hierarchy import leaves_list, linkage

from .style import DOUBLE_COLUMN, MM, expression_cmap


def similarity_order(table: pd.DataFrame) -> List:
    """Row labels ordered by hierarchical clustering (average linkage); as given if there are fewer than three."""
    if len(table) < 3:
        return list(table.index)
    return [table.index[i] for i in leaves_list(linkage(table.to_numpy(), method='average'))]


def block_heatmap(table: pd.DataFrame, row_blocks: Sequence[str], strips: Optional[Dict[str, Sequence[str]]],
                  row_labels: Sequence[str], colourbar: str, row_height_mm: float = 4.0, xlabel: str = 'GEP'):
    """`table` rows are drawn in order; consecutive rows with the same `row_blocks` value form a block.
    `strips` maps a strip name to one colour per row."""
    strips = strips or {}
    n_rows, n_cols = table.shape
    height = max(55 * MM, row_height_mm * MM * n_rows + 22 * MM)
    fig = plt.figure(figsize=(DOUBLE_COLUMN, height))
    label_w, strip_w, right_w = 30 * MM, 3 * MM, 36 * MM
    heat_left = label_w + strip_w * len(strips)
    heat_w = DOUBLE_COLUMN - heat_left - right_w
    bottom, top = 12 * MM / height, 1 - 6 * MM / height
    ax = fig.add_axes([heat_left / DOUBLE_COLUMN, bottom, heat_w / DOUBLE_COLUMN, top - bottom])
    mesh = ax.pcolormesh(table.to_numpy(), cmap=expression_cmap(), vmin=0, rasterized=True)
    ax.set_ylim(n_rows, 0)
    ax.set_xticks(np.arange(n_cols) + 0.5)
    ax.set_xticklabels(table.columns, fontsize=6)
    ax.set_xlabel(xlabel)
    ax.yaxis.tick_right()
    ax.set_yticks(np.arange(n_rows) + 0.5)
    ax.set_yticklabels(row_labels, fontsize=min(6, max(3.5, row_height_mm * 2)))
    ax.tick_params(length=0, pad=1)
    for spine in ax.spines.values():
        spine.set_linewidth(0.4)
        spine.set_visible(True)

    axes = [ax]
    for i, (name, colours) in enumerate(strips.items()):
        sax = fig.add_axes([(label_w + i * strip_w) / DOUBLE_COLUMN, bottom, strip_w * 0.85 / DOUBLE_COLUMN, top - bottom])
        sax.imshow(np.array([[to_rgb(c)] for c in colours]), aspect='auto', interpolation='nearest',
                   extent=(0, 1, n_rows, 0))
        sax.set_xticks([0.5])
        sax.set_xticklabels([name], rotation=90, fontsize=5)
        sax.set_yticks([])
        sax.tick_params(length=0, pad=1)
        for spine in sax.spines.values():
            spine.set_visible(False)
        axes.append(sax)

    starts = [i for i in range(n_rows) if i == 0 or row_blocks[i] != row_blocks[i - 1]] + [n_rows]
    for a, b in zip(starts[:-1], starts[1:]):
        if a:
            for each in axes:
                each.axhline(a, color='white', linewidth=2)
        if row_blocks[a]:
            y = top - (a + b) / 2 / n_rows * (top - bottom)
            fig.text((label_w - 1.5 * MM) / DOUBLE_COLUMN, y, row_blocks[a], ha='right', va='center', fontsize=6)

    cax = fig.add_axes([1 - 9 * MM / DOUBLE_COLUMN, 0.35, 2.5 * MM / DOUBLE_COLUMN, 0.3])
    bar = fig.colorbar(mesh, cax=cax)
    bar.outline.set_visible(False)
    cax.set_title(colourbar, fontsize=6, loc='right')
    cax.tick_params(labelsize=5, length=2)
    return fig
