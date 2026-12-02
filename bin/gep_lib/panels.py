"""Single plot panels. Each function draws on the `Axes` it is given, so the same code makes the small element figures
and the rows of the big multi-panel figures."""
from __future__ import annotations

import re
import textwrap

import anndata as ad
import matplotlib.axes
import numpy as np
import scanpy as sc

from .enrich import top_terms
from .style import DARKPUR


def colour_limit(values, q: float = 99) -> float | None:
    """Top of the colour scale for one gene (or usage) on a projection.

    The `q`th percentile over all cells; if that is 0 (a gene detected in fewer than 1% of the cells), the `q`th
    percentile among the cells with a value above 0; if no cell has one, None (no limit). Values above the limit get the
    top colour. Taking the percentile over all cells alone would give 0 for rare genes and draw them as unexpressed.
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
    return float(top)        # a plain float: scanpy ignores NumPy float32


def basis_label(basis: str) -> str:
    """'X_umap' -> 'UMAP', 'X_msTopoMAP' -> 'msTopoMAP'."""
    name = basis[2:] if basis.startswith('X_') else basis
    return name.upper() if name.lower() in ('umap', 'tsne', 'pca') else name


def corner_arrows(ax: matplotlib.axes.Axes, basis: str) -> None:
    """Small 'UMAP1 / UMAP2' arrows in the bottom left corner, in place of axes."""
    name = basis_label(basis)
    arrow = dict(arrowstyle='-|>', color='black', linewidth=0.6, mutation_scale=5, shrinkA=0, shrinkB=0)
    for end in ((0.14, -0.04), (-0.04, 0.14)):
        ax.annotate('', xy=end, xytext=(-0.04, -0.04), xycoords='axes fraction', arrowprops=arrow, annotation_clip=False)
    ax.text(-0.04, -0.07, f'{name}1', transform=ax.transAxes, fontsize=4.5, va='top', ha='left')
    ax.text(-0.07, -0.04, f'{name}2', transform=ax.transAxes, fontsize=4.5, va='bottom', ha='right', rotation=90)


def _embedding(adata: ad.AnnData, basis: str, color: str, ax: matplotlib.axes.Axes, cmap, size, title: str, vmin=0,
               italic: bool = False, arrows: bool = False) -> None:
    """One projection panel. Every panel is the same square, whatever the shape of the embedding: the axes are given a
    square box, and the colour bar is a small inset to the right instead of taking space from the axes."""
    values = adata.obs[color].to_numpy(dtype=float) if color in adata.obs else adata[:, color].X
    values = values.toarray() if hasattr(values, 'toarray') else np.asarray(values)
    sc.pl.embedding(adata, basis=basis, color=color, ax=ax, cmap=cmap, vmin=vmin,
                    vmax=colour_limit(values), sort_order=True,
                    size=size, frameon=False, title='', colorbar_loc=None, show=False)
    ax.set_title(title, loc='left', fontsize=7, fontstyle='italic' if italic else 'normal', pad=2)
    ax.set_box_aspect(1)
    cbar = ax.figure.colorbar(ax.collections[0], cax=ax.inset_axes([1.02, 0.06, 0.035, 0.4]))
    cbar.outline.set_visible(False)
    # only the ends are labelled; '≥' says that higher values were clipped to the top colour
    top = ax.collections[0].get_clim()[1]
    clipped = np.nanmax(values) > top * (1 + 1e-6)
    cbar.set_ticks([0, top])
    cbar.set_ticklabels(['0', f"{'≥' if clipped else ''}{top:.2g}"])
    if italic:      # a gene: say how many nuclei had at least one transcript counted
        share = 100 * np.mean(values > 0)
        ax.text(0, 1.07, f'detected in {share:.2g}% of nuclei' if share < 99.5 else 'detected in >99% of nuclei',
                transform=ax.transAxes, va='bottom', ha='left', fontsize=4.2, color='#6b6975')
        ax.set_title(title, loc='left', fontsize=7, fontstyle='italic', pad=13)
    cbar.ax.tick_params(labelsize=4.5, width=0.4, length=1.5, pad=1)
    if arrows:
        corner_arrows(ax, basis)


def plot_usage(adata: ad.AnnData, gep_col: str, basis: str, ax: matplotlib.axes.Axes, cmap, size: float | None = None,
               arrows: bool = False) -> None:
    """GEP usage on the projection (cells with the highest usage drawn on top, colour limit from `colour_limit`)."""
    _embedding(adata, basis, gep_col, ax, cmap, size, gep_col.replace('_', ' '), arrows=arrows)


def plot_gene(expr: ad.AnnData, gene: str, basis: str, ax: matplotlib.axes.Axes, cmap, size: float | None = None,
              arrows: bool = False) -> bool:
    """Log-normalised expression of one gene on the projection. `expr` is a small AnnData of log-normalised counts (see bin/gep_analysis.py).

    Returns False, and leaves a note on the axes, if the gene is not in `expr`.
    """
    if gene not in expr.var_names:
        ax.axis('off')
        ax.text(0.5, 0.5, f'{gene}\nnot in data', ha='center', va='center', transform=ax.transAxes)
        return False
    _embedding(expr, basis, gene, ax, cmap, size, gene, italic=True, arrows=arrows)
    return True


def id_first(term: str, width: int = 42) -> str:
    """'Long-Term Synaptic Depression (0060292)' -> '0060292: Long-Term Synaptic Depression'; only the name is shortened."""
    match = re.match(r'^(.*) \((\d+)\)$', term)
    if not match:
        return textwrap.shorten(term, width=width, placeholder='...')
    name, go_id = match.groups()
    return f'{go_id}: ' + textwrap.shorten(name, width=width - len(go_id) - 2, placeholder='...')


def plot_enrichment(results, gep: int, ax: matplotlib.axes.Axes, cmap, kind: str, top: int = 10,
                    title: str | None = None) -> None:
    """The most enriched gene sets for one GEP: a thin line ending in a dot (length = ULM score), named beside it.

    Only enriched sets are drawn (significant, positive score; `enrich.top_terms`); the tables keep every set.
    `results` is the long table from `run_ulm`; `kind` is 'progeny', 'gobp' or 'collectri'. `title` is written above
    the panel. `cmap` is not used (length alone shows the score).
    """
    wide = top_terms(results, gep, top)
    if wide.empty:
        ax.axis('off')
        ax.text(0.5, 0.5, 'no enriched\ngene sets', ha='center', va='center', transform=ax.transAxes)
        return

    terms = [id_first(t, 58) if kind == 'gobp' else str(t) for t in wide.columns]
    scores = wide.iloc[0].to_numpy(dtype=float)
    y = np.arange(len(scores))
    ax.hlines(y, 0, scores, color=DARKPUR, linewidth=0.6)
    ax.plot(scores, y, 'o', color=DARKPUR, markersize=2.2, markeredgewidth=0)
    ax.set_ylim(len(scores) - 0.5, -0.5)
    ax.set_yticks(y)
    ax.set_yticklabels(terms, fontsize=4.5)
    ax.tick_params(axis='y', length=0, pad=1)
    ax.set_xlim(0, scores.max() * 1.08)
    ax.set_title(title or '', loc='left', fontsize=8)
    ax.grid(False)
    ax.set_xlabel('ULM score', fontsize=6)
    ax.tick_params(axis='x', labelsize=6, width=0.5, length=2)
    for side in ('left', 'right', 'top'):
        ax.spines[side].set_visible(False)
