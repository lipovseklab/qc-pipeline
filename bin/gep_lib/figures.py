"""Whole figures: usage summaries, the projection summary, and the per-GEP grids and single-panel elements."""
from __future__ import annotations

import re
import textwrap
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sb

from .io import gep_columns, gep_number
from .blocks import block_labels, block_order, cluster_blocks
from .dotplot import dot_values, draw_dotplot, pick_markers, scale_genes
from .heatmap import block_heatmap, diagonal_order, similarity_order
from .panels import corner_arrows, plot_enrichment, plot_gene, plot_usage
from . import superplot
from .style import (DOUBLE_COLUMN, MM, SINGLE_COLUMN, age_palette, batch_palette, categorical_palette,
                    expression_cmap, point_size, projection_palette, usage_cmap)

ENRICHMENT = ('progeny', 'gobp', 'collectri')
COLUMN_KINDS = ('usage', 'gene1', 'gene2', 'gene3', *ENRICHMENT)
# Figure layouts: which panels go in which figure
MEGAPLOT = ('usage', 'gene1', 'gene2', 'gene3', 'progeny', 'collectri')    # GOBP is too wide to read here; it has its own figure
USAGE_GENES = ('usage', 'gene1', 'gene2', 'gene3')
PANEL_WIDTH = {'progeny': 1.2, 'gobp': 1.8, 'collectri': 1.8}            # relative to a square projection panel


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
        return [c for _, c in sorted(zip([(m.group(1) == 'P', int(m.group(2))) for m in matches], cats))]
    return cats


def stored_palette(adata: ad.AnnData, col: str) -> Optional[Dict[str, str]]:
    """The colours already stored for a categorical column in `adata.uns['<col>_colors']` (scanpy's convention, one
    colour per category in category order), or None if there are none or they don't match the categories."""
    colours = adata.uns.get(f'{col}_colors')
    values = adata.obs[col]
    if colours is None or not hasattr(values, 'cat'):
        return None
    colours = [str(c) for c in colours]
    cats = [str(c) for c in values.cat.categories]
    if len(colours) != len(cats) or not all(mpl.colors.is_color_like(c) for c in colours):
        return None
    return dict(zip(cats, colours))


def group_palettes(adata: ad.AnnData, age_col: str, cluster_col: str, other_cols: Sequence[str] = (),
                   basis: Optional[str] = None) -> Dict[str, Dict]:
    """Colour dictionaries for age, clusters and any other categorical column, also stored in
    `adata.uns['<column>_colors']` (scanpy's convention) so every figure, and any later notebook, shows the same colour
    for the same group.

    Colours already stored in the AnnData (e.g. the project's fixed cell type and cluster colours) are kept. Otherwise
    ages get seaborn's 'husl' over *all* age categories in age order, so an age has the same colour in every subset;
    other columns get UCL colours that are all different, placed on the projection `basis` (if given) so that groups
    touching there get the most different colours (style.projection_palette), else in group order.
    """
    palettes = {}
    for col in [age_col, cluster_col, *other_cols]:
        if col in palettes or col not in adata.obs:
            continue
        cats = [str(c) for c in _sorted_categories(adata.obs[col])]
        palette = stored_palette(adata, col)
        if palette is None or not set(cats) <= set(palette):
            if col == age_col:
                palette = age_palette([str(c) for c in _sorted_categories(adata.obs[col], keep_absent=True)])
            else:
                try:
                    palette = (projection_palette(adata, col, basis)
                               if basis is not None and (basis in adata.obsm or f'X_{basis}' in adata.obsm)
                               else categorical_palette(cats))
                except ValueError as e:                        # more groups than the UCL palette holds
                    print(f'WARNING: {col}: {e}; using husl colours for its {len(cats)} groups')
                    palette = dict(zip(cats, sb.color_palette('husl', len(cats)).as_hex(), strict=True))
        palettes[col] = {c: palette[c] for c in cats}
        adata.obs[col] = pd.Categorical(adata.obs[col].astype(str), categories=cats)      # category order = colour order
        adata.uns[f'{col}_colors'] = [palettes[col][c] for c in cats]
    return palettes


MIN_CELLS = 20       # smallest group of cells summarised anywhere (heatmaps, SuperPlot markers, membership groups)
USAGE_LABEL = 'mean usage'


def mean_usage(adata: ad.AnnData, groupby) -> pd.DataFrame:
    """Mean usage of each GEP in each group (groups x GEPs, columns = GEP numbers), on the 0-1 scale of the usages.

    `groupby` is an obs column name or a list of them. Usages add up to 1 in every cell, so a row shows how the group's
    expression is split between GEPs; no cut-off is needed.
    """
    cols = gep_columns(adata)
    keys = [groupby] if isinstance(groupby, str) else list(groupby)
    frame = sc.get.obs_df(adata, keys=keys + cols)
    for key in keys:
        frame[key] = frame[key].astype(str)
    mean = frame[cols].groupby([frame[k] for k in keys], observed=True).mean()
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


# --- a summary of each GEP (no GEP is left out) --------------------------------------------------------------------
def gep_use(adata, cluster_col, min_cells=MIN_CELLS) -> pd.DataFrame:
    """For each GEP: its mean usage over all cells, its highest mean usage in any cluster of at least `min_cells` cells,
    and that cluster. Only a description: every GEP is shown in every figure."""
    cols = gep_columns(adata)
    labels = adata.obs[cluster_col].astype(str)
    sizes = labels.value_counts()
    keep = labels.isin(sizes.index[sizes >= min_cells])
    means = adata.obs.loc[keep, cols].groupby(labels[keep]).mean()
    # no cluster of `min_cells` cells: no cluster to name
    best = means.idxmax() if len(means) else pd.Series('', index=cols)
    table = pd.DataFrame({'mean_usage': adata.obs[cols].mean(), 'max_cluster_mean': means.max() if len(means) else np.nan,
                          'cluster': best})
    table.index = pd.Index([gep_number(c) for c in table.index], name='gep')
    return table


# --- usage summaries --------------------------------------------------------------------------------------------
def plot_usage_by_cluster(adata, cluster_col, palettes, out_base, formats, group_col=None, min_cells=MIN_CELLS):
    """Heatmap of mean GEP usage by cluster (0-1), split into cell-type blocks (`group_col`). Clusters are ordered by
    similarity within each block, clusters under `min_cells` cells last and grey; GEPs run along the diagonal. The column
    order of the returned table is the one the other usage heatmaps use."""
    mean = mean_usage(adata, cluster_col)
    mean = mean.loc[[str(c) for c in _sorted_categories(adata.obs[cluster_col]) if str(c) in mean.index]]
    mean = _enough(mean, _group_sizes(adata, cluster_col), min_cells)
    blocks = cluster_blocks(adata, cluster_col, group_col)
    rows = []
    for b in block_order(adata, group_col):
        members = [c for c in mean.index if blocks[c] == b]
        valid = mean.loc[members].dropna()
        rows += similarity_order(valid) + [c for c in members if c not in valid.index]
    mean = mean.loc[rows]
    mean = mean[diagonal_order(mean)]
    fig = block_heatmap(mean, [blocks[r] for r in rows], rows, USAGE_LABEL, vmax=1, missing=f'< {min_cells} cells')
    return save_figure(fig, out_base, formats), mean


def _group_age_rows(adata, age_col, group_col, min_cells):
    """Mean usage for each (cell type, age) with enough cells."""
    obs = adata.obs
    tmp = ad.AnnData(obs=obs[[age_col, *gep_columns(adata)]].assign(_block=block_labels(adata, group_col).to_numpy()))
    counts = _group_sizes(tmp, ['_block', age_col])
    mean = mean_usage(tmp, ['_block', age_col])
    mean = mean.loc[counts[counts >= min_cells].index.intersection(mean.index)]
    block_rank = {b: i for i, b in enumerate(block_order(adata, group_col))}
    age_rank = {str(c): i for i, c in enumerate(_sorted_categories(obs[age_col]))}
    return mean.loc[sorted(mean.index, key=lambda ix: (block_rank[ix[0]], age_rank[ix[1]]))]


def plot_usage_by_age(adata, age_col, palettes, out_base, formats, group_col=None, min_cells=MIN_CELLS, gep_order=None):
    """Heatmap of mean GEP usage (0-1) by age (chronological), within each cell-type block."""
    if group_col:
        mean = _group_age_rows(adata, age_col, group_col, min_cells)
        every_age = [str(c) for c in _sorted_categories(adata.obs[age_col])]
        observed = set(block_labels(adata, group_col))
        present = [b for b in block_order(adata, group_col) if b in observed]      # all-grey rather than dropped
        mean = mean.reindex(pd.MultiIndex.from_product([present, every_age]))
        blocks, ages = [b for b, _ in mean.index], [a for _, a in mean.index]
        mean = mean.set_axis([f'{b} | {a}' for b, a in mean.index], axis=0)
    else:
        mean = mean_usage(adata, age_col)
        mean = mean.loc[[str(c) for c in _sorted_categories(adata.obs[age_col]) if str(c) in mean.index]]
        mean = _enough(mean, _group_sizes(adata, age_col), min_cells)
        blocks, ages = [''] * len(mean), list(mean.index)
    mean = mean[list(gep_order) if gep_order is not None else diagonal_order(mean)]
    fig = block_heatmap(mean, blocks, ages, USAGE_LABEL, row_height_mm=3.2 if group_col else 4.0, vmax=1,
                        missing=f'< {min_cells} cells', row_colours=[palettes[age_col][a] for a in ages])
    return save_figure(fig, out_base, formats), mean


def plot_usage_by_cluster_and_age(adata, cluster_col, age_col, palettes, out_base, formats, min_cells=MIN_CELLS,
                                  group_col=None, gep_order=None):
    """One heatmap of mean GEP usage (0-1): a row per cluster x age group, a column per GEP.

    Rows form one block per cluster; clusters are grouped by cell type (`group_col`) and ordered by the similarity of
    their GEP use within each cell type; ages run chronologically within each cluster, with the age colours in a strip
    beside the rows. Every cluster x age group that has cells is a row; groups under `min_cells` cells are grey. GEPs
    follow `gep_order` (else the diagonal order of this table). Returns (paths, table indexed by (cluster, age)).
    """
    obs = adata.obs
    sizes = _group_sizes(adata, [cluster_col, age_col])
    mean = _enough(mean_usage(adata, [cluster_col, age_col]), sizes, min_cells)

    blocks = cluster_blocks(adata, cluster_col, group_col)
    profiles = mean.dropna().groupby(level=0).mean()
    names = []
    for b in block_order(adata, group_col):
        members = [str(c) for c in _sorted_categories(obs[cluster_col]) if blocks.get(str(c)) == b]
        ordered = similarity_order(profiles.loc[[c for c in members if c in profiles.index]])
        names += ordered + [c for c in members if c not in ordered]       # clusters with no group large enough go last
    age_rank = {str(c): i for i, c in enumerate(_sorted_categories(obs[age_col]))}
    cluster_rank = {c: i for i, c in enumerate(names)}
    mean = mean.loc[sorted(mean.index, key=lambda ix: (cluster_rank[ix[0]], age_rank[ix[1]]))]
    mean = mean[list(gep_order) if gep_order is not None else diagonal_order(mean)]

    labels = [f'{blocks[c]}  {c}'.strip() if group_col else c for c, _ in mean.index]
    row_mm = float(np.clip(180 / max(len(mean), 1), 1.6, 3.2))
    fig = block_heatmap(mean, labels, [a for _, a in mean.index], USAGE_LABEL, row_height_mm=row_mm, vmax=1,
                        missing=f'< {min_cells} cells', row_colours=[palettes[age_col][a] for _, a in mean.index])
    return save_figure(fig, out_base, formats), mean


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
def panel_genes(genes, gep_col: str, n: int = 3, present=None) -> list:
    """The first `n` genes of a GEP from `genes` (a {'GEP_1': [genes]} mapping, or a table with one column per GEP).
    With `present` (e.g. `expr.var_names`), genes not in it (not in the expression data) are skipped first."""
    names = [g for g in list(genes[gep_col]) if isinstance(g, str)]
    if present is not None:
        present = set(present)
        names = [g for g in names if g in present]
    return names[:n]


def _draw_panel(kind, adata, expr, gep, genes, results, basis, cmap, ax, top, size, title=None, arrows=False):
    """Draw panel `kind` for one GEP on `ax`. `genes` gives each GEP's genes, best first (`membership.gep_gene_lists`)."""
    gep_col = f'GEP_{gep}'
    if kind == 'usage':
        plot_usage(adata, gep_col, basis, ax, cmap, size, arrows)
    elif kind.startswith('gene'):
        names = panel_genes(genes, gep_col, present=expr.var_names)
        i = int(kind[-1]) - 1
        if i < len(names):
            plot_gene(expr, names[i], basis, ax, cmap, size, arrows)
        else:       # the GEP has fewer member genes
            ax.axis('off')
    elif kind in ENRICHMENT:
        if kind in results:
            plot_enrichment(results[kind], gep, ax, cmap, kind, top, title)
        else:
            ax.axis('off')
    else:
        raise ValueError(f'unknown panel {kind}')


def plot_gep_grid(adata, expr, geps, columns, topgenes, results, basis, out_base, formats, top=10):
    """One row per GEP, one column per panel kind in `columns`, on a single page.

    Embedding panels are square and bar-plot panels 1.8x wider. Wide layouts fit a 180 mm page, narrow ones 85 mm.
    """
    cmap = usage_cmap()
    ratios = [PANEL_WIDTH.get(c, 1.0) for c in columns]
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
    return save_figure(fig, out_base, formats)


def plot_gep_element(adata, expr, gep, kind, topgenes, results, basis, out_base, formats, top=10):
    """A single panel of one GEP as its own figure (e.g. so it can be rearranged in a different layout later)."""
    fig, ax = plt.subplots(figsize=((SINGLE_COLUMN, 50 * MM) if kind in ENRICHMENT else (50 * MM, 45 * MM)),
                           layout='constrained')
    _draw_panel(kind, adata, expr, gep, topgenes, results, basis, usage_cmap(), ax, top, point_size(adata.n_obs, 50 * MM),
                f'GEP {gep}' if kind in ENRICHMENT else None, arrows=True)
    return save_figure(fig, out_base, formats)


# --- marker dot plot --------------------------------------------------------------------------------------------
def plot_marker_dotplot(logn, dge, cluster_col, group_col, out_base, formats, n_per_cluster=5, max_padj=0.05):
    """Top markers of each cluster (from the cell-level DGE table), blocked by cell type. Returns (paths, markers)."""
    tested = set(dge['group'].astype(str))
    blocks = cluster_blocks(logn, cluster_col, group_col)
    order = [str(c) for c in _sorted_categories(logn.obs[cluster_col])]
    rows = [c for b in block_order(logn, group_col) for c in order if c in tested and blocks.get(c) == b]
    markers = pick_markers(dge, rows, n_per_cluster, max_padj)
    genes = [g for r in rows for g in markers[r]]
    if not genes:
        print('WARNING: no cluster has significant markers; dot plot skipped')
        return [], markers
    pct, mean = dot_values(logn, cluster_col, rows, genes)
    fig = draw_dotplot(pct, scale_genes(mean), markers, blocks)
    return save_figure(fig, out_base, formats), markers


# --- superplots -------------------------------------------------------------------------------------------------
def superplot_scopes(adata, group_col, min_cells=MIN_CELLS):
    """(label, boolean mask) pairs: all cells, then each cell type with enough cells (if there is more than one)."""
    scopes = [('all cells', np.ones(adata.n_obs, dtype=bool))]
    if group_col:
        values = block_labels(adata, group_col).to_numpy()
        blocks = [b for b in block_order(adata, group_col) if (values == b).sum() >= min_cells]
        if len(blocks) > 1:
            scopes += [(b, values == b) for b in blocks]
    return scopes


def superplot_colours(design, adata=None, column=None) -> Dict[str, str]:
    """Colours for the batches (or replicates, without batches): those stored in `adata.uns['<column>_colors']` if they
    cover every value, else the pipeline's own."""
    key = superplot.colour_by(design)
    levels = sorted(design[key].dropna().unique())
    if adata is not None and column in adata.obs:
        stored = stored_palette(adata, column) if hasattr(adata.obs[column], 'cat') else None
        if stored and set(levels) <= set(stored):
            return {lv: stored[lv] for lv in levels}
    return batch_palette(levels)


def plot_superplot_figure(panels, design, scopes, group_order, replicate, batch, out_base, formats, title,
                          max_points=0, min_cells=MIN_CELLS, colours=None):
    """One figure: a row per scope, a column per panel. Each column has the same y axis, from zero, in every row.

    `panels` is a list of (heading, values for every cell, y label, draw cells, italic heading). Cells are drawn as violin outlines; as points only if the
    figure holds no more than `max_points` cells in total (default 0: always violins).
    Returns (paths, {(heading, scope): SuperSummary}).
    """
    clouds = sum(1 for p in panels if p[3])
    total = clouds * sum(int(mask.sum()) for _, mask in scopes)
    violins = total > max_points
    colours = colours or superplot_colours(design)
    present = set(design['group'].dropna())
    group_order = [g for g in group_order if g in present]
    width = max(len(panels) * max(55 * MM, len(group_order) * 6 * MM), DOUBLE_COLUMN * 0.6)
    fig, axs = plt.subplots(len(scopes), len(panels), figsize=(width, 32 * MM * len(scopes) + 18 * MM), squeeze=False,
                            layout='constrained', sharey='col')
    summaries = {}
    for i, (scope, mask) in enumerate(scopes):
        for j, (heading, values, ylabel, cells, italic) in enumerate(panels):
            ax = axs[i, j]
            summaries[(heading, scope)] = superplot.draw(ax, np.asarray(values)[mask], design[mask], group_order, colours,
                                                         violins, min_cells, cells)
            if i == 0:
                ax.set_title(heading, fontstyle='italic' if italic else 'normal', pad=8)
            ax.set_ylabel(f'{scope}\n{ylabel}' if j == 0 else ylabel, fontsize=6)
    for column in axs.T:                         # shared within a column, so one call sets every row
        top = max((ax.dataLim.y1 for ax in column if np.isfinite(ax.dataLim.y1)), default=1.0)
        column[0].set_ylim(0, top * 1.05 if top > 0 else 1.0)
    fig.legend(handles=superplot.legend_handles(colours), loc='outside upper right', frameon=False,
               ncols=min(len(colours), 6), title=batch if superplot.colour_by(design) == 'batch' else replicate,
               fontsize=6, title_fontsize=6)
    fig.suptitle(title, x=0.01, ha='left', fontsize=8)
    note = superplot.footnote(design, list(summaries.values()), replicate, batch, violins, any(p[3] for p in panels))
    fig.supxlabel(textwrap.fill(note, int(width / MM * 0.8)), fontsize=5)
    return save_figure(fig, out_base, formats), summaries


def _gene_values(expr, gene) -> np.ndarray:
    values = expr[:, gene].X
    return np.asarray(values.todense() if hasattr(values, 'todense') else values).ravel()


def plot_gep_superplots(adata, expr, geps, topgenes, age_col, replicate, batch, group_col, out_dir, formats,
                        max_points=0, min_cells=MIN_CELLS, genes_too=False):
    """For each GEP: usage by age (markers: mean usage of each replicate; bar: mean over replicates); with
    `genes_too`, also its first three genes (`topgenes`: each GEP's genes, best first)."""
    design = superplot.design_table(adata.obs, age_col, replicate, batch)
    order = [str(c) for c in _sorted_categories(adata.obs[age_col])]
    scopes = superplot_scopes(adata, group_col, min_cells)
    colours = superplot_colours(design, adata, batch or replicate)
    dropped = []
    for gep in geps:
        col = f'GEP_{gep}'
        usage = adata.obs[col].to_numpy(dtype=float)
        _, summaries = plot_superplot_figure(
            [('usage (cells; markers: mean usage)', usage, 'usage', True, False)],
            design, scopes, order, replicate, batch, Path(out_dir) / f'gep_{gep:02d}_usage', formats, f'GEP {gep}',
            max_points, min_cells, colours)
        for (_, scope), summary in summaries.items():
            dropped.extend((scope, *row) for row in summary.dropped[['group', 'replicate', 'batch', 'n_cells']]
                           .itertuples(index=False))
        genes = panel_genes(topgenes, col, present=expr.var_names) if genes_too else []
        if genes:
            panels = [(g, _gene_values(expr, g), 'log-normalised', True, True) for g in genes]
            plot_superplot_figure(panels, design, scopes, order, replicate, batch, Path(out_dir) / f'gep_{gep:02d}_genes',
                                  formats, f'GEP {gep}: genes', max_points, min_cells, colours)
    return sorted(set(dropped))


# --- top genes by age -------------------------------------------------------------------------------------------
def gene_age_means(values, design, order, min_cells=MIN_CELLS) -> pd.Series:
    """Mean per age: over replicate means; without replicates over batch means; without either over cells."""
    summary = superplot.summarise(values, design, order, min_cells)
    if (design['replicate'] != '').any():
        return summary.groups['mean'].reindex(order).astype(float)
    return summary.points.groupby('group')['value'].mean().reindex(order)


def plot_gene_heatmap(adata, expr, geps, topgenes, age_col, replicate, batch, group_col, out_base, formats,
                      min_cells=MIN_CELLS, age_colours=None):
    """The first three genes of each GEP (`topgenes`: each GEP's genes, best first; rows) by age (columns), for all cells and each cell type. Each gene is scaled to
    its own maximum over the whole figure; the maximum is written at the end of the row. `age_colours` (age -> colour)
    are shown as a strip under each panel. Returns (paths, values)."""
    genes: Dict[str, List[int]] = {}
    for gep in geps:
        for g in panel_genes(topgenes, f'GEP_{gep}', present=expr.var_names):
            if g in expr.var_names:
                genes.setdefault(g, []).append(gep)
    if not genes:
        return [], None
    design = superplot.design_table(adata.obs, age_col, replicate, batch)
    order = [str(c) for c in _sorted_categories(adata.obs[age_col])]
    scopes = superplot_scopes(adata, group_col, min_cells)
    values = {g: _gene_values(expr, g) for g in genes}
    tables = {scope: pd.DataFrame([gene_age_means(values[g][mask], design[mask], order, min_cells) for g in genes],
                                  index=list(genes), columns=order) for scope, mask in scopes}
    top = pd.concat(tables.values(), axis=1).max(axis=1)
    scale = top.replace(0, np.nan)

    row_h, label_w, right_w, gap = 2.8 * MM, 34 * MM, 12 * MM, 2 * MM
    cell_w = (DOUBLE_COLUMN - label_w - right_w - gap * (len(scopes) - 1)) / (len(order) * len(scopes))
    height = len(genes) * row_h + 34 * MM
    fig = plt.figure(figsize=(DOUBLE_COLUMN, height))
    cmap = expression_cmap().with_extremes(bad='#d9d8dd')
    bottom, left = 20 * MM, label_w
    for i, (scope, table) in enumerate(tables.items()):
        w = len(order) * cell_w
        ax = fig.add_axes([left / DOUBLE_COLUMN, bottom / height, w / DOUBLE_COLUMN, len(genes) * row_h / height])
        mesh = ax.pcolormesh(np.ma.masked_invalid(table.div(scale, axis=0).to_numpy()), cmap=cmap, vmin=0, vmax=1,
                             rasterized=True)
        ax.set_ylim(len(genes), 0)
        ax.set_xticks([])
        strip = fig.add_axes([left / DOUBLE_COLUMN, (bottom - 2.4 * MM) / height, w / DOUBLE_COLUMN, 1.8 * MM / height])
        for k, age in enumerate(order):
            strip.add_patch(plt.Rectangle((k, 0), 1, 1, color=(age_colours or {}).get(age, '#ffffff'), linewidth=0))
        strip.set_xlim(0, len(order))
        strip.set_xticks(np.arange(len(order)) + 0.5)
        strip.set_xticklabels(order, rotation=90, fontsize=min(4.5, cell_w / MM * 2.4))
        strip.set_yticks([])
        strip.tick_params(length=0, pad=1)
        for spine in strip.spines.values():
            spine.set_visible(False)
        ax.set_yticks(np.arange(len(genes)) + 0.5)
        ax.set_yticklabels(list(genes), fontsize=5, fontstyle='italic')
        ax.tick_params(length=0, pad=1, labelleft=i == 0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(textwrap.fill(scope, max(8, int(w / MM / 1.1))), fontsize=5.5)
        if i == 0:
            for row, gene in enumerate(genes):
                ax.text(-17 * MM / w, row + 0.5, 'GEP ' + ', '.join(map(str, genes[gene])),
                        transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=4.5, color='#6b6975')
        if i == len(tables) - 1:
            for row, gene in enumerate(genes):
                ax.text(1.0 + 1 * MM / w, row + 0.5, f'{top[gene]:.2g}',
                        transform=ax.get_yaxis_transform(), ha='left', va='center', fontsize=4.5)
            ax.text(1.0 + 1 * MM / w, -0.3, 'max', transform=ax.get_yaxis_transform(), ha='left', va='bottom',
                    fontsize=4.5, color='#6b6975')
        left += w + gap
    cax = fig.add_axes([label_w / DOUBLE_COLUMN, 8 * MM / height, 25 * MM / DOUBLE_COLUMN, 2 * MM / height])
    bar = fig.colorbar(mesh, cax=cax, orientation='horizontal')
    bar.outline.set_visible(False)
    bar.set_ticks([0, 1])
    bar.set_ticklabels(['0', 'max'])
    cax.tick_params(labelsize=5, length=2)
    level = replicate or batch
    what = f'mean over {level} values' if level else 'mean over cells'
    fig.text((label_w + 30 * MM) / DOUBLE_COLUMN, 8.5 * MM / height,
             f'Log-normalised expression, {what}, scaled to each gene\'s maximum. Grey: too few cells.',
             fontsize=5, va='center')
    return save_figure(fig, out_base, formats), tables


def page_ranges(geps: Sequence[int], per_page: int) -> List[List[int]]:
    """Split GEP numbers into pages of `per_page` (0 or less means a single page)."""
    geps = list(geps)
    if per_page <= 0 or per_page >= len(geps):
        return [geps]
    return [geps[i:i + per_page] for i in range(0, len(geps), per_page)]


def page_label(page: Sequence[int]) -> str:
    """[1, 2, ..., 10] -> 'GEP01-10'"""
    return f'GEP{page[0]:02d}-{page[-1]:02d}'
