"""Whole figures: usage summaries, the projection summary, and the per-GEP grids and single-panel elements."""
from __future__ import annotations

import re
import textwrap
from pathlib import Path
from typing import Dict, List, Sequence

import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sb

from .io import gep_columns, gep_number
from .blocks import block_order, cluster_blocks
from .dotplot import dot_values, draw_dotplot, pick_markers, scale_genes
from .heatmap import block_heatmap, similarity_order
from .panels import corner_arrows, plot_enrichment, plot_gene, plot_usage
from . import superplot
from .style import (DOUBLE_COLUMN, MM, SINGLE_COLUMN, age_palette, batch_palette, categorical_palette, point_size, usage_cmap)

COLUMN_KINDS = ('usage', 'gene1', 'gene2', 'gene3', 'gobp', 'collectri')
# Figure layouts: which panels go in which figure
MEGAPLOT = ('usage', 'gene1', 'gene2', 'gene3', 'collectri')    # GOBP is too wide to read here; it has its own figure
USAGE_GENES = ('usage', 'gene1', 'gene2', 'gene3')


# --- helpers ----------------------------------------------------------------------------------------------------
def save_figure(fig, path_base: Path, formats: Sequence[str]) -> List[Path]:
    """Save `fig` as path_base.<format> for each format, then close it."""
    written = []
    for fmt in formats:
        path = Path(f'{path_base}.{fmt}')
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path)
        written.append(path)
    plt.close(fig)
    return written


_AGE = re.compile(r'^([EP])(\d+)$')   # embryonic (E14) before postnatal (P0, P4, P119)


def _sorted_categories(values: pd.Series) -> list:
    """Categories in natural order: numbers as numbers (2 before 10), ages E14 < P0 < P4 < P119 chronologically,
    anything else as stored (or alphabetical)."""
    cats = list(values.cat.categories) if hasattr(values, 'cat') else sorted(values.unique())
    present = set(values.astype(str))          # drop categories that no cell has (subsets keep the parent's list)
    cats = [c for c in cats if str(c) in present] or cats
    try:
        return sorted(cats, key=float)
    except (TypeError, ValueError):
        pass
    matches = [_AGE.match(str(c)) for c in cats]
    if all(matches):
        return [c for _, c in sorted(zip([(m.group(1) == 'P', int(m.group(2))) for m in matches], cats))]
    return cats


def group_palettes(adata: ad.AnnData, age_col: str, cluster_col: str, other_cols: Sequence[str] = ()) -> Dict[str, Dict]:
    """Colour dictionaries for age (the notebook's husl colours, in age order), clusters and any other categorical column
    (all colours different). Each palette is made once and also stored in `adata.uns['<column>_colors']` (scanpy's
    convention), so every figure, and any later notebook, shows the same colour for the same group."""
    palettes = {}
    for col in [age_col, cluster_col, *other_cols]:
        if col in palettes or col not in adata.obs:
            continue
        cats = [str(c) for c in _sorted_categories(adata.obs[col])]
        palettes[col] = age_palette(cats) if col == age_col else categorical_palette(cats)
        adata.obs[col] = pd.Categorical(adata.obs[col].astype(str), categories=cats)      # category order = colour order
        adata.uns[f'{col}_colors'] = [palettes[col][c] for c in cats]
    return palettes


def percent_above(adata: ad.AnnData, groupby, cutoff: float = 0.1) -> pd.DataFrame:
    """% of cells in each group whose usage of each GEP is above `cutoff` (groups x GEPs).

    `groupby` is an obs column name or a list of them.
    """
    cols = gep_columns(adata)
    keys = [groupby] if isinstance(groupby, str) else list(groupby)
    frame = sc.get.obs_df(adata, keys=keys + cols)
    for key in keys:
        frame[key] = frame[key].astype(str)
    pct = (frame[cols] > cutoff).groupby([frame[k] for k in keys], observed=True).mean() * 100
    pct.columns = [gep_number(c) for c in pct.columns]
    return pct


# --- usage summaries --------------------------------------------------------------------------------------------
def _usage_label(cutoff) -> str:
    return f'% cells with\nusage > {cutoff}'


def plot_usage_by_cluster(adata, cluster_col, palettes, cutoff, out_base, formats, group_col=None):
    """Heatmap of % cells with GEP usage above `cutoff`, by cluster, split into cell-type blocks (`group_col`).
    Clusters are ordered by similarity within each block, and GEPs by similarity."""
    pct = percent_above(adata, cluster_col, cutoff)
    pct = pct.loc[[str(c) for c in _sorted_categories(adata.obs[cluster_col]) if str(c) in pct.index]]
    blocks = cluster_blocks(adata, cluster_col, group_col)
    rows = [r for b in block_order(adata, group_col) for r in similarity_order(pct.loc[[c for c in pct.index if blocks[c] == b]])]
    pct = pct.loc[rows, similarity_order(pct.T)]
    strips = {}
    if group_col and group_col in palettes:
        strips['Cell type'] = [palettes[group_col][blocks[r]] for r in rows]
    strips['Cluster'] = [palettes[cluster_col][r] for r in rows]
    fig = block_heatmap(pct, [blocks[r] for r in rows], strips, rows, _usage_label(cutoff))
    return save_figure(fig, out_base, formats), pct


def _group_age_rows(adata, cluster_col, age_col, group_col, cutoff, min_cells):
    """% above cutoff for each (block of `cluster_col`, age) with enough cells."""
    obs = adata.obs
    key = obs[group_col].astype(str) if group_col else pd.Series('', index=obs.index)
    tmp = ad.AnnData(obs=obs[[age_col, *gep_columns(adata)]].assign(_block=key.to_numpy()))
    counts = tmp.obs.groupby(['_block', tmp.obs[age_col].astype(str)], observed=True).size()
    pct = percent_above(tmp, ['_block', age_col], cutoff)
    pct = pct.loc[counts[counts >= min_cells].index.intersection(pct.index)]
    block_rank = {b: i for i, b in enumerate(block_order(adata, group_col))}
    age_rank = {str(c): i for i, c in enumerate(_sorted_categories(obs[age_col]))}
    return pct.loc[sorted(pct.index, key=lambda ix: (block_rank[ix[0]], age_rank[ix[1]]))]


def plot_usage_by_age(adata, age_col, palettes, cutoff, out_base, formats, group_col=None, min_cells=10):
    """Heatmap of % cells with GEP usage above `cutoff`, by age (chronological), within each cell-type block."""
    if group_col:
        pct = _group_age_rows(adata, None, age_col, group_col, cutoff, min_cells)
        blocks, ages = [b for b, _ in pct.index], [a for _, a in pct.index]
        pct = pct.set_axis([f'{b} | {a}' for b, a in pct.index], axis=0)
    else:
        pct = percent_above(adata, age_col, cutoff)
        pct = pct.loc[[str(c) for c in _sorted_categories(adata.obs[age_col]) if str(c) in pct.index]]
        blocks, ages = [''] * len(pct), list(pct.index)
    pct = pct[similarity_order(pct.T)]
    strips = {}
    if group_col and group_col in palettes:
        strips['Cell type'] = [palettes[group_col][b] for b in blocks]
    strips['Age'] = [palettes[age_col][a] for a in ages]
    fig = block_heatmap(pct, blocks, strips, ages, _usage_label(cutoff), row_height_mm=3.2 if group_col else 4.0)
    return save_figure(fig, out_base, formats), pct


def plot_usage_by_cluster_and_age(adata, cluster_col, age_col, palettes, cutoff, out_base, formats, min_cells=10,
                                  group_col=None):
    """One row per cluster x age group, with colour strips for both, split into cell-type blocks.

    Clusters are ordered by the similarity of their (age-averaged) GEP usage within each block and GEPs are clustered too;
    ages stay in chronological order within each cluster. Groups with fewer than `min_cells` cells are left out, since
    percentages from a handful of cells are unreliable.
    """
    obs = adata.obs
    counts = obs.groupby([obs[cluster_col].astype(str), obs[age_col].astype(str)], observed=True).size()
    pct = percent_above(adata, [cluster_col, age_col], cutoff)
    pct = pct.loc[counts[counts >= min_cells].index.intersection(pct.index)]

    blocks = cluster_blocks(adata, cluster_col, group_col)
    profiles = pct.groupby(level=0).mean()
    names = [c for b in block_order(adata, group_col)
             for c in similarity_order(profiles.loc[[c for c in profiles.index if blocks[c] == b]])]
    cluster_rank = {c: i for i, c in enumerate(names)}
    age_rank = {str(c): i for i, c in enumerate(_sorted_categories(obs[age_col]))}
    pct = pct.loc[sorted(pct.index, key=lambda ix: (cluster_rank[ix[0]], age_rank[ix[1]]))]
    pct = pct[similarity_order(pct.T)]

    labels = [f'{c} | {a}' for c, a in pct.index]
    strips = {}
    if group_col and group_col in palettes:
        strips['Cell type'] = [palettes[group_col][blocks[c]] for c, _ in pct.index]
    strips['Cluster'] = [palettes[cluster_col][c] for c, _ in pct.index]
    strips['Age'] = [palettes[age_col][a] for _, a in pct.index]
    flat = pct.set_axis(labels, axis=0)
    fig = block_heatmap(flat, [blocks[c] for c, _ in pct.index], strips, labels, _usage_label(cutoff), row_height_mm=2.2)
    # a thin white line between clusters inside a block
    for i in range(1, len(pct)):
        if pct.index[i][0] != pct.index[i - 1][0]:
            for ax in fig.axes[:-1]:
                ax.axhline(i, color='white', linewidth=0.8)
    return save_figure(fig, out_base, formats), flat


# --- projection summary -----------------------------------------------------------------------------------------
def plot_projection_summary(adata, basis, columns, palettes, cluster_col, out_base, formats, label_cols=()):
    """The projection coloured by each column in `columns` (side by side). Legends sit to the right of each panel,
    except clusters, which are labelled on the data. Columns missing from the adata are skipped with a warning."""
    present = []
    for col in columns:
        if col in adata.obs:
            present.append(col)
        else:
            print(f'WARNING: {col} not in adata.obs; skipped in the projection summary')
    if not present:
        return []

    fig, axs = plt.subplots(1, len(present), figsize=(len(present) * 75 * MM, 65 * MM), squeeze=False, layout='constrained')
    for ax, col in zip(axs[0], present):
        order = [str(c) for c in _sorted_categories(adata.obs[col])]
        adata.obs[col] = pd.Categorical(adata.obs[col].astype(str), categories=order)
        cats = order
        palette = palettes.get(col) or categorical_palette(cats)
        on_data = col == cluster_col or col in label_cols
        sc.pl.embedding(adata, basis=basis, color=col, palette={c: palette[c] for c in cats if c in palette}, ax=ax,
                        frameon=False, title='', show=False, size=point_size(adata.n_obs, 75 * MM),
                        legend_loc='on data' if on_data else 'right margin', legend_fontsize=6 if on_data else 6,
                        legend_fontoutline=1.5 if on_data else None, legend_fontweight='normal')
        ax.set_title(col.replace('_', ' '), loc='left')
    corner_arrows(axs[0][0], basis)
    return save_figure(fig, out_base, formats)


# --- per-GEP grids and elements ---------------------------------------------------------------------------------
def _draw_panel(kind, adata, expr, gep, topgenes, results, basis, cmap, ax, top, size, title=None, arrows=False):
    """Draw panel `kind` for one GEP on `ax`."""
    gep_col = f'GEP_{gep}'
    if kind == 'usage':
        plot_usage(adata, gep_col, basis, ax, cmap, size, arrows)
    elif kind.startswith('gene'):
        genes = list(topgenes[gep_col].iloc[:3])
        plot_gene(expr, genes[int(kind[-1]) - 1], basis, ax, cmap, size, arrows)
    elif kind in ('gobp', 'collectri'):
        plot_enrichment(results[kind], gep, ax, cmap, kind, top, title)
    else:
        raise ValueError(f'unknown panel {kind}')


def plot_gep_grid(adata, expr, geps, columns, topgenes, results, basis, out_base, formats, top=10, note=None):
    """One row per GEP, one column per panel kind in `columns`, on a single page.

    Embedding panels are square and bar-plot panels 1.8x wider. Wide layouts fit a 180 mm page, narrow ones 85 mm.
    """
    cmap = usage_cmap()
    ratios = [1.8 if c in ('gobp', 'collectri') else 1.0 for c in columns]
    width = DOUBLE_COLUMN if len(columns) > 2 else SINGLE_COLUMN
    unit = width / sum(ratios)
    has_embedding = any(c == 'usage' or c.startswith('gene') for c in columns)
    row_height = unit if has_embedding else max(unit, 36 * MM)   # square cells for projections; 10 GO bar labels need ~30 mm
    title = None if has_embedding else 'GEP {}'                  # the usage panel carries the GEP name; bar-only figures need it
    size = point_size(adata.n_obs, unit)
    fig, axs = plt.subplots(len(geps), len(columns), figsize=(width, row_height * len(geps)), squeeze=False,
                            gridspec_kw={'width_ratios': ratios}, layout='constrained')
    for i, gep in enumerate(geps):
        for j, kind in enumerate(columns):
            _draw_panel(kind, adata, expr, gep, topgenes, results, basis, cmap, axs[i, j], top, size,
                        title.format(gep) if title else None, arrows=i == len(geps) - 1 and j == 0)
    if note:
        fig.supxlabel(note, fontsize=5)
    return save_figure(fig, out_base, formats)


def plot_gep_element(adata, expr, gep, kind, topgenes, results, basis, out_base, formats, top=10):
    """A single panel of one GEP as its own figure (e.g. so it can be rearranged in a different layout later)."""
    fig, ax = plt.subplots(figsize=((SINGLE_COLUMN, 50 * MM) if kind in ('gobp', 'collectri') else (50 * MM, 45 * MM)),
                           layout='constrained')
    _draw_panel(kind, adata, expr, gep, topgenes, results, basis, usage_cmap(), ax, top, point_size(adata.n_obs, 50 * MM),
                f'GEP {gep}' if kind in ('gobp', 'collectri') else None, arrows=True)
    return save_figure(fig, out_base, formats)


# --- marker dot plot --------------------------------------------------------------------------------------------
def plot_marker_dotplot(logn, dge, cluster_col, group_col, out_base, formats, n_per_cluster=5):
    """Top markers of each cluster (from the cell-level DGE table), blocked by cell type. Returns (paths, markers)."""
    tested = set(dge['group'].astype(str))
    blocks = cluster_blocks(logn, cluster_col, group_col)
    order = [str(c) for c in _sorted_categories(logn.obs[cluster_col])]
    rows = [c for b in block_order(logn, group_col) for c in order if c in tested and blocks.get(c) == b]
    markers = pick_markers(dge, rows, n_per_cluster)
    genes = [g for r in rows for g in markers[r]]
    if not genes:
        print('WARNING: no cluster has significant markers; dot plot skipped')
        return [], markers
    pct, mean = dot_values(logn, cluster_col, rows, genes)
    fig = draw_dotplot(pct, scale_genes(mean), markers, blocks)
    return save_figure(fig, out_base, formats), markers


# --- superplots -------------------------------------------------------------------------------------------------
def superplot_scopes(adata, group_col, min_cells=10):
    """(label, boolean mask) pairs: all cells, then each cell type with enough cells (if there is more than one)."""
    scopes = [('all cells', np.ones(adata.n_obs, dtype=bool))]
    if group_col:
        values = adata.obs[group_col].astype(str).to_numpy()
        blocks = [b for b in block_order(adata, group_col) if (values == b).sum() >= min_cells]
        if len(blocks) > 1:
            scopes += [(b, values == b) for b in blocks]
    return scopes


def superplot_colours(design) -> Dict[str, str]:
    """Colours for the batches (or replicates, without batches)."""
    key = superplot.colour_by(design)
    return batch_palette(sorted(design[key].dropna().unique()))


def plot_superplot_figure(panels, design, scopes, group_order, replicate, batch, out_base, formats, title,
                          max_points=5000, min_cells=10):
    """One figure: a row per scope, a column per panel.

    `panels` is a list of (heading, values for every cell, y label, draw cells, italic heading). If the figure would hold
    more than `max_points` cells in total, every cell cloud is drawn as violins instead.
    Returns (paths, {(heading, scope): SuperSummary}).
    """
    clouds = sum(1 for p in panels if p[3])
    total = clouds * sum(int(mask.sum()) for _, mask in scopes)
    violins = total > max_points
    colours = superplot_colours(design)
    present = set(design['group'].dropna())
    group_order = [g for g in group_order if g in present]
    width = max(len(panels) * max(55 * MM, len(group_order) * 6 * MM), DOUBLE_COLUMN * 0.6)
    fig, axs = plt.subplots(len(scopes), len(panels), figsize=(width, 42 * MM * len(scopes) + 14 * MM), squeeze=False,
                            layout='constrained')
    summaries = {}
    for i, (scope, mask) in enumerate(scopes):
        for j, (heading, values, ylabel, cells, italic) in enumerate(panels):
            ax = axs[i, j]
            summaries[(heading, scope)] = superplot.draw(ax, np.asarray(values)[mask], design[mask], group_order, colours,
                                                         violins, min_cells, cells)
            if i == 0:
                ax.set_title(heading, fontstyle='italic' if italic else 'normal')
            ax.set_ylabel(f'{scope}\n{ylabel}' if j == 0 else ylabel, fontsize=6)
            ax.set_ylim(bottom=min(0, ax.get_ylim()[0]) if cells else 0)
    fig.legend(handles=superplot.legend_handles(colours), loc='outside upper right', frameon=False,
               ncols=min(len(colours), 6), title=batch if superplot.colour_by(design) == 'batch' else replicate,
               fontsize=6, title_fontsize=6)
    fig.suptitle(title, x=0.01, ha='left', fontsize=8)
    note = superplot.footnote(design, list(summaries.values()), replicate, batch, violins, any(p[3] for p in panels))
    fig.supxlabel(textwrap.fill(note, int(width / MM * 0.8)), fontsize=5)
    return save_figure(fig, out_base, formats), summaries


def plot_gep_superplots(adata, expr, geps, topgenes, age_col, replicate, batch, group_col, cutoff, out_dir, formats,
                        max_points=5000, min_cells=10):
    """For each GEP: usage and fraction of cells above `cutoff` by age, and its top three genes by age."""
    design = superplot.design_table(adata.obs, age_col, replicate, batch)
    order = [str(c) for c in _sorted_categories(adata.obs[age_col])]
    scopes = superplot_scopes(adata, group_col, min_cells)
    dropped = []
    for gep in geps:
        col = f'GEP_{gep}'
        usage = adata.obs[col].to_numpy(dtype=float)
        above = np.where(np.isnan(usage), np.nan, usage > cutoff)
        _, summaries = plot_superplot_figure(
            [('usage per cell', usage, 'usage', True, False),
             (f'fraction of cells with usage > {cutoff}', above, 'fraction', False, False)],
            design, scopes, order, replicate, batch, Path(out_dir) / f'gep_{gep:02d}_usage', formats, f'GEP {gep}',
            max_points, min_cells)
        for (_, scope), summary in summaries.items():
            dropped.extend((scope, *row) for row in summary.dropped[['group', 'replicate', 'batch', 'n_cells']]
                           .itertuples(index=False))
        genes = [g for g in topgenes[col].iloc[:3] if g in expr.var_names]
        if genes:
            panels = [(g, np.asarray(expr[:, g].X.todense() if hasattr(expr.X, 'todense') else expr[:, g].X).ravel(),
                       'log-normalised', True, True) for g in genes]
            plot_superplot_figure(panels, design, scopes, order, replicate, batch, Path(out_dir) / f'gep_{gep:02d}_genes',
                                  formats, f'GEP {gep}: top genes', max_points, min_cells)
    return sorted(set(dropped))


def page_ranges(geps: Sequence[int], per_page: int) -> List[List[int]]:
    """Split GEP numbers into pages of `per_page` (0 or less means a single page)."""
    geps = list(geps)
    if per_page <= 0 or per_page >= len(geps):
        return [geps]
    return [geps[i:i + per_page] for i in range(0, len(geps), per_page)]


def page_label(page: Sequence[int]) -> str:
    """[1, 2, ..., 10] -> 'GEP01-10'"""
    return f'GEP{page[0]:02d}-{page[-1]:02d}'
