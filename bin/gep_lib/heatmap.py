"""A heatmap whose rows are split into labelled blocks by white space: no frame, no strips repeating the labels."""
from __future__ import annotations

from typing import List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage

from .style import DOUBLE_COLUMN, MM, expression_cmap

MISSING = '#d9d8dd'          # a group with too few cells
STRIP = 2.2 * MM             # width of the row colour strip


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


def block_heatmap(table: pd.DataFrame, row_blocks: Sequence[str], row_labels: Sequence[str], colourbar: str,
                  row_height_mm: float = 4.0, xlabel: str = 'GEP', vmax: float = 100, missing: str = '',
                  row_colours: Optional[Sequence[str]] = None, groups: Optional[Sequence[str]] = None):
    """`table` rows are drawn in order; consecutive rows with the same `row_blocks` value form a block, separated from
    the next by white space. Row names are on the left. The colour scale always runs from 0 to `vmax`, so figures can be
    compared. Missing values (NaN) are grey; `missing` says what that means. `row_colours` (one per row, e.g. the age
    colours) are drawn as a strip between the row names and the cells. `groups` (one per row, e.g. the cluster) are
    sets of consecutive rows within a block: each is named once, beside a line spanning its rows."""
    n_rows, n_cols = table.shape
    keys = list(zip(row_blocks, groups if groups is not None else [''] * n_rows))
    starts = [i for i in range(n_rows) if i == 0 or keys[i] != keys[i - 1]] + [n_rows]
    blocks = list(zip(starts[:-1], starts[1:]))
    row_h, gap = row_height_mm * MM, 1.6 * MM
    # a wider space between blocks than between the groups inside one
    gaps = [gap if row_blocks[a] != row_blocks[a - 1] else 0.8 * MM for a, _ in blocks[1:]] + [0]
    body = n_rows * row_h + sum(gaps)
    height = max(35 * MM, body + 16 * MM)
    fig = plt.figure(figsize=(DOUBLE_COLUMN, height))
    font = min(6, max(3.5, row_height_mm * 2))
    names_w = max(len(str(x)) for x in row_labels) * font * 0.6 / 72 * 25.4 * MM      # room taken by the row names
    group_w = 0 if groups is None else max(len(str(g)) for g in groups) * 6 * 0.6 / 72 * 25.4 * MM + 3 * MM
    label_w, right_w = max(30 * MM, names_w + group_w + 30 * MM), 36 * MM
    width = DOUBLE_COLUMN - label_w - right_w
    top = height - 4 * MM
    mesh = None
    block_span = {}                       # block name -> (top, bottom) of all its rows, to centre the name
    line_x = label_w - STRIP - names_w - 2.5 * MM
    for k, (a, b) in enumerate(blocks):
        h = (b - a) * row_h
        ax = fig.add_axes([label_w / DOUBLE_COLUMN, (top - h) / height, width / DOUBLE_COLUMN, h / height])
        mesh = ax.pcolormesh(np.ma.masked_invalid(table.iloc[a:b].to_numpy(dtype=float)),
                             cmap=expression_cmap().with_extremes(bad=MISSING), vmin=0, vmax=vmax, rasterized=True)
        ax.set_ylim(b - a, 0)
        ax.set_yticks(np.arange(b - a) + 0.5)
        ax.set_yticklabels(row_labels[a:b], fontsize=font)
        ax.set_xticks(np.arange(n_cols) + 0.5)
        ax.set_xticklabels(table.columns, fontsize=6)
        ax.tick_params(length=0, pad=1, labelbottom=k == len(blocks) - 1)
        if row_colours is not None:
            strip = fig.add_axes([(label_w - STRIP - 0.6 * MM) / DOUBLE_COLUMN, (top - h) / height,
                                  STRIP / DOUBLE_COLUMN, h / height])
            for row, colour in enumerate(row_colours[a:b]):
                strip.add_patch(plt.Rectangle((0, row), 1, 1, color=colour, linewidth=0))
            strip.set_xlim(0, 1)
            strip.set_ylim(b - a, 0)
            strip.axis('off')
            ax.tick_params(axis='y', pad=(STRIP + 1.2 * MM) * 72)      # the names move left of the strip
        for spine in ax.spines.values():
            spine.set_visible(False)
        block_span[row_blocks[a]] = (block_span.get(row_blocks[a], (top, 0))[0], top - h)
        if groups is not None:
            fig.add_artist(plt.Line2D([line_x / DOUBLE_COLUMN] * 2, [(top - 0.2 * MM) / height, (top - h + 0.2 * MM) / height],
                                      color='black', linewidth=0.6, transform=fig.transFigure))
            fig.text((line_x - 1.2 * MM) / DOUBLE_COLUMN, (top - h / 2) / height, groups[a], ha='right', va='center',
                     fontsize=6)
        if k == len(blocks) - 1:
            ax.set_xlabel(xlabel)
        top -= h + gaps[k]

    name_x = (line_x - group_w - 1.5 * MM) if groups is not None else label_w - names_w - STRIP - 4 * MM
    for name, (first, last) in block_span.items():
        if name:
            fig.text(name_x / DOUBLE_COLUMN, (first + last) / 2 / height, name, ha='right', va='center', fontsize=6)

    bar_h = min(24 * MM, body * 0.8)
    cax = fig.add_axes([1 - 10 * MM / DOUBLE_COLUMN, (height - 11 * MM - bar_h) / height, 2 * MM / DOUBLE_COLUMN,
                        bar_h / height])
    bar = fig.colorbar(mesh, cax=cax)
    bar.outline.set_visible(False)
    bar.set_ticks([0, vmax / 2, vmax])
    cax.set_title(colourbar, fontsize=6, loc='right')
    cax.tick_params(labelsize=5, length=2)
    if missing:
        y = (height - 15 * MM - bar_h) / height
        fig.add_artist(plt.Rectangle((1 - 12 * MM / DOUBLE_COLUMN, y), 2 * MM / DOUBLE_COLUMN, 2 * MM / height,
                                     color=MISSING, transform=fig.transFigure))
        fig.text(1 - 9 * MM / DOUBLE_COLUMN, y + 1 * MM / height, missing, fontsize=5, va='center')
    return fig


def grid_heatmap(table: pd.DataFrame, group_blocks: pd.Series, age_colours: Sequence[str], colourbar: str,
                 panel_title: str = 'GEP {}', vmax: float = 100, missing: str = '', ncols: int = 3,
                 row_height_mm: float = 3.0):
    """One small group x age heatmap per column of `table`, all on the same colour scale.

    `table` is indexed by (group, age), in drawing order, with every age present for every group (NaN = grey).
    `group_blocks` names the block of each group; blocks are separated by white space. `age_colours` (one per age) are
    drawn as a strip under every panel, with the age names under the lowest panel of each column.
    """
    groups = list(dict.fromkeys(table.index.get_level_values(0)))
    ages = list(dict.fromkeys(table.index.get_level_values(1)))
    starts = [i for i, g in enumerate(groups) if i == 0 or group_blocks[g] != group_blocks[groups[i - 1]]]
    blocks = [(a, b) for a, b in zip(starts, starts[1:] + [len(groups)])]
    ncols = min(ncols, table.shape[1])
    nrows = -(-table.shape[1] // ncols)

    def text_mm(texts):
        return max((len(str(t)) for t in texts), default=0) * 5 * 0.6 / 72 * 25.4

    group_mm, block_mm = text_mm(groups), text_mm(group_blocks[g] for g in groups)
    left = (group_mm + (block_mm + 3 if block_mm else 0) + 3) * MM
    right, between = 22 * MM, 4 * MM
    width = (DOUBLE_COLUMN - left - right - between * (ncols - 1)) / ncols
    row_h, gap = row_height_mm * MM, 1.0 * MM
    body = len(groups) * row_h + gap * (len(blocks) - 1)
    title_h, strip_h, label_h = 4 * MM, 1.8 * MM, (text_mm(ages) + 2) * MM
    panel_h = title_h + body + 0.6 * MM + strip_h + 3 * MM
    height = nrows * panel_h + label_h + 2 * MM
    fig = plt.figure(figsize=(DOUBLE_COLUMN, height))

    def add_axes(x, y, w, h):
        return fig.add_axes([x / DOUBLE_COLUMN, y / height, w / DOUBLE_COLUMN, h / height])

    mesh = None
    for n, column in enumerate(table.columns):
        row, col = divmod(n, ncols)
        lowest = n + ncols >= table.shape[1]
        x = left + col * (width + between)
        top = height - 1 * MM - row * panel_h - title_h
        fig.text(x / DOUBLE_COLUMN, (top + 1 * MM) / height, panel_title.format(column), fontsize=6, va='bottom')
        values = table[column].unstack().reindex(index=groups, columns=ages).to_numpy(dtype=float)
        y = top
        for a, b in blocks:
            h = (b - a) * row_h
            ax = add_axes(x, y - h, width, h)
            mesh = ax.pcolormesh(np.ma.masked_invalid(values[a:b]), cmap=expression_cmap().with_extremes(bad=MISSING),
                                 vmin=0, vmax=vmax, rasterized=True)
            ax.set_ylim(b - a, 0)
            ax.set_xticks([])
            ax.set_yticks(np.arange(b - a) + 0.5 if col == 0 else [])
            if col == 0:
                ax.set_yticklabels(groups[a:b], fontsize=5)
                if group_blocks[groups[a]]:
                    fig.text((left - (group_mm + 2.5) * MM) / DOUBLE_COLUMN, (y - h / 2) / height,
                             group_blocks[groups[a]], ha='right', va='center', fontsize=5)
            ax.tick_params(length=0, pad=1)
            for spine in ax.spines.values():
                spine.set_visible(False)
            y -= h + gap
        strip = add_axes(x, top - body - 0.6 * MM - strip_h, width, strip_h)
        for i, colour in enumerate(age_colours):
            strip.add_patch(plt.Rectangle((i, 0), 1, 1, color=colour, linewidth=0))
        strip.set_xlim(0, len(ages))
        strip.set_yticks([])
        strip.set_xticks(np.arange(len(ages)) + 0.5 if lowest else [])
        if lowest:
            strip.set_xticklabels(ages, rotation=90, fontsize=5)
        strip.tick_params(length=0, pad=1)
        for spine in strip.spines.values():
            spine.set_visible(False)

    bar_h = min(24 * MM, height * 0.5)
    cax = add_axes(DOUBLE_COLUMN - 10 * MM, height - 11 * MM - bar_h, 2 * MM, bar_h)
    bar = fig.colorbar(mesh, cax=cax)
    bar.outline.set_visible(False)
    bar.set_ticks([0, vmax / 2, vmax])
    cax.set_title(colourbar, fontsize=6, loc='right')
    cax.tick_params(labelsize=5, length=2)
    if missing:
        y = height - 15 * MM - bar_h
        fig.add_artist(plt.Rectangle(((DOUBLE_COLUMN - 14 * MM) / DOUBLE_COLUMN, y / height), 2 * MM / DOUBLE_COLUMN,
                                     2 * MM / height, color=MISSING, transform=fig.transFigure))
        fig.text((DOUBLE_COLUMN - 11 * MM) / DOUBLE_COLUMN, (y + 1 * MM) / height, missing, fontsize=5, va='center')
    return fig
